MODULE TwoMoment_BalancedSolverModule_OrderV

  ! Conserved-variable, roundoff-balanced Order-V neutrino-matter collision solver
  ! (authoritative design sec:couplednative, sec:coupledmaterialresponse,
  ! sec:coupledandersonfinitebalance, sec:limitedincoming).
  !
  ! Plain Thornado-style Fortran: zero derived types, zero POINTER descriptors,
  ! and zero CHARACTER strings inside GPU-callable routines. Per-point solver,
  ! rate, incoming-radiation, Anderson, and piecewise-affine lepton scratch arrays
  ! are allocated and GPU-mapped once via InitializeBalancedSolverStorage.
  !
  ! Independent state coordinates per point:
  !   Balanced_State(1 : 4*nES, iX)          = before-limiting conserved radiation increments (dN_nu, dF_1:3)
  !   Balanced_State(FamilyOffset+1 : +2, iX)        = matter electron/muon losses (decreases Ye, Ym)
  !   Balanced_State(MomOff+1 : +3, iX)        = matter orthonormal momentum losses (decreases beta)
  !
  ! Reuses original Thornado Anderson radiation C2P (RecoverIncoming_TwoMoment),
  ! Minerbo closure, EOS inversion, SolveLS_FP_Scaled_Point, VectorNorm2_Kernel, and the
  ! coefficient/source/acceptance owners. Ordinary REAL(DP) arithmetic only;
  ! zero derivatives, zero hidden fallbacks, zero GOTO statements.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two, Four
  USE UnitsModule, ONLY: &
    BoltzmannConstant
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE ArrayUtilitiesModule, ONLY: &
    IsFiniteDP
  USE LinearAlgebraModule, ONLY: &
    VectorNorm2_Kernel, SolveLS_FP_Scaled_Point
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeFluxNorm_Scalar, ComputeMinerboPressure_Scalar, &
    ComputeMinerboPressureAndRatio_Scalar, ComputeMinerboPressureIncrement_Scalar
  USE TwoMoment_UtilitiesModule, ONLY: &
    InitializeIncomingRadiation, RecoverIncoming_TwoMoment
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    nC, nMaxEnergySpeciesNodes, nCollisionProcesses, &
    iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, &
    nFlavProcesses, FlavorProcessIDOf, iFlav_IMD, &
    iStage_None, iStage_Init, iStage_EvalCoefficients, iStage_BalancedStage, iStage_EOSRecovery, &
    iReason_None, iReason_OK, iReason_InvalidInput, iReason_IncomingRecovery, iReason_EOSRecovery, &
    iReason_InitialResidual, iReason_InitialAccept, iReason_MapFailed, &
    iReason_RestrictFailed, iReason_AndersonFailed, iReason_BudgetExhausted, &
    iReason_PrimitiveRecovery, iReason_ZeroAdvance, iReason_LeptonInvert, &
    iReason_FlavorInvert, iReason_NumberMomentCorrection, iReason_WorkspaceNotReady, &
    iReason_InteractionsDisabled, iReason_Accepted, iReason_CoefficientsFailed, &
    ComputeCollisionSources, ComputeCollisionSources_ProcessDiag, &
    InSterbenzInterval, ComputeReactionCurrent, &
    AccumulateFamilySource, AccumulateEmissionFamilySource, &
    AccumulateIMDFamilySource, FinalizeFamilySource, &
    ComputeInitialRadiationNorm, CheckAcceptance_TwoMoment_OrderV, CheckConservation
  USE TwoMoment_CollisionCoefficientsModule, ONLY: &
    ComputeCollisionStage_EOSAndDnu0_Point, &
    ComputeCollisionStage_EmAbECIso_Point, &
    ComputeCollisionStage_ScatteringAndPairOpacities_Point, &
    ComputeCollisionStage_LeptonicTables_Point, &
    ComputeCollisionStage_LeptonKernels_Pair, &
    ComputeCollisionStage_LeptonKernels_Point, &
    ComputeCollisionStage_MuonEmAb2D_Prep_Point, &
    ComputeCollisionStage_MuonEmAb2D_EnergyNode, &
    ComputeCollisionStage_FinalizeRates_Point

  IMPLICIT NONE
  PRIVATE

  ! Fixed work-counter and host-timer indices (match legacy stream header).
  INTEGER, PARAMETER, PUBLIC :: &
    iWork_Updates                = 1,  &
    iWork_CoefficientEvaluations = 2,  &
    iWork_TargetEvaluations      = 3,  &
    iWork_RecoverySteps          = 4,  &
    iWork_CoefficientCalls       = 5,  &
    iWork_ForwardEOSEvaluations  = 6,  &
    iWork_SourceEvaluations      = 7,  &
    iWork_ConservedMapSolves      = 8,  &
    iWork_AdmissibilityProbes    = 9,  &
    iWork_AdmissibilityRejections= 10, &
    nWorkCounts                  = 10

  INTEGER, PARAMETER, PUBLIC :: &
    iTime_Source        = 1, &
    iTime_ConservedMap   = 2, &
    iTime_Admissibility = 3, &
    iTime_Recovery      = 4, &
    nWorkTimers         = 4

  INTEGER, PARAMETER :: nConservedMoments    = 4
  INTEGER, PARAMETER :: nVectorComponents = 3
  INTEGER, PARAMETER :: nActiveFamilies   = 2
  INTEGER, PARAMETER :: nTotalFamilies    = 3
  INTEGER, PARAMETER :: nMaxSpecies       = 6
  INTEGER, PARAMETER :: nScatteringChannels        = 3
  INTEGER, PARAMETER :: nPairChannels        = 3
  INTEGER, PARAMETER :: nFlavorChannels        = 3

  ! Module-level solver dimensions and read-only node charge sign.
  LOGICAL :: Balanced_Initialized = .FALSE.
  INTEGER :: Balanced_nE_G = 0, Balanced_nSpecies = 0, Balanced_nFamilies = 0, Balanced_nES = 0, Balanced_nVariables = 0
  INTEGER :: Balanced_nHistory = 0, Balanced_nColumns = 0, Balanced_nX_P = 0, Balanced_nMuonPoints = 0
  INTEGER :: Balanced_FamilyOffset = 0, Balanced_MomentumOffset = 0, Balanced_MaxFamilyNodes = 0, Balanced_nBreakpoints = 0
  LOGICAL :: Balanced_HasDiagnostics = .FALSE.

  REAL(DP), ALLOCATABLE :: Balanced_ChargeSign(:)

  ! Per-point stage radiation I/O buffers (trailing dimension = iX).
  REAL(DP), ALLOCATABLE :: Balanced_ConservedIn(:,:,:), Balanced_PrimitiveEstimate(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_NumberWeight(:,:), Balanced_EnergyWeight(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_LimitedConservedOut(:,:,:)

  ! Per-point conserved Anderson state, history, and SolveLS_FP_Scaled_Point scratch.
  REAL(DP), ALLOCATABLE :: Balanced_State(:,:), Balanced_MapValue(:,:), Balanced_MapChange(:,:), Balanced_RowScale(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_HistoryValue(:,:,:), Balanced_HistoryChange(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_AdmissibleState(:,:), Balanced_CandidateStep(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_AndersonA(:,:,:), Balanced_AndersonB(:,:), Balanced_AndersonAlpha(:,:)

  ! Per-point spectral radiation, closure, and map scratch.
  REAL(DP), ALLOCATABLE :: Balanced_ConservedChange(:,:,:), Balanced_Source(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_PrimitiveChange(:,:,:), Balanced_PrimitiveBefore(:,:,:), Balanced_PrimitiveAfter(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_DnuProposal(:,:), Balanced_ProposalConserved(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_DnuStep(:,:), Balanced_ConservedFluxStep(:,:,:), Balanced_ConservedDensityFactor(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_ProposalDeparture(:,:), Balanced_NumberFactor(:,:), Balanced_DnuCorrection(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_ProposalPrimitive(:,:,:), Balanced_CandidateLimitedConserved(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_Production(:,:), Balanced_Relaxation(:,:), Balanced_AngularDamping(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_Damping(:,:,:), Balanced_RadiationResidual(:,:,:)

  ! Per-point incoming radiation state.
  REAL(DP), ALLOCATABLE :: Balanced_IncomingConserved(:,:,:), Balanced_IncomingPrimitive(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_IncomingConservedDefect(:,:,:)

  ! Per-point equilibrium and radiation fields.
  REAL(DP), ALLOCATABLE :: Balanced_Dnu(:,:), Balanced_ActiveVacancy(:,:), Balanced_Dnu_0(:,:), Balanced_Vacancy(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_DnuDeparture(:,:), Balanced_Inu(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_LogFermiDirac(:,:), Balanced_LogFermiDiracVacancy(:,:)
  LOGICAL,  ALLOCATABLE :: Balanced_EquilibriumIsZero(:,:)

  ! Per-point structured collision rate arrays (Scat/Pair per-process gated on CollectProcessSources;
  ! Flavor and TotalFlavorScat gated on nSpecies >= 4).
  REAL(DP), ALLOCATABLE :: Balanced_Chi(:,:), Balanced_Sigma(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_ScatGain(:,:,:,:,:), Balanced_ScatLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_PairGain(:,:,:,:,:), Balanced_PairLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_FlavorGain(:,:,:,:,:), Balanced_FlavorLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_TotalScatGain(:,:,:,:), Balanced_TotalScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_TotalPairGain(:,:,:,:), Balanced_TotalPairLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_TotalFlavorScatGain(:,:,:,:), Balanced_TotalFlavorScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_SigmaByProcess(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_SpectralSourceByProcess(:,:,:,:)

  ! Per-point number-moment and piecewise-affine lepton-exchange scratch.
  INTEGER,  ALLOCATABLE :: Balanced_FamilyNode(:,:,:), Balanced_BreakpointNode(:,:,:)
  LOGICAL,  ALLOCATABLE :: Balanced_BreakpointCap(:,:,:), Balanced_InSterbenz(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_NodeDirection(:,:), Balanced_NodeNumberWeight(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_CapDnu(:,:), Balanced_CapDeparture(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_Direction(:,:), Balanced_DensityBefore(:,:), Balanced_DensityChange(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_DnuRef(:,:), Balanced_DnuNext(:,:), Balanced_DnuDelta(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_FlavorDeparture(:,:), Balanced_FlavorVacancy(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_Dnu_0_Coefficient(:,:,:), Balanced_CoefficientCorrection(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_Breakpoint(:,:,:), Balanced_ChargeValue(:,:,:), Balanced_ChargeSlope(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_FlavorBreakpoints(:,:)

  ! Per-point persistent staged-iteration control, inputs, thermodynamic state, and results.
  INTEGER,  ALLOCATABLE :: Balanced_PointStatus(:), Balanced_NeedEvaluation(:), Balanced_StageError(:), Balanced_IterCount(:)
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
  ! Per-pair and per-node GPU error scratch for COLLAPSE(3)/(2) coefficient kernels,
  ! reduced per point iX at the start of Kernel 2e without atomic writes on ALLOCATABLE arrays.
  INTEGER,  ALLOCATABLE :: Balanced_EnergyPairError(:,:,:), Balanced_EnergyNodeError(:,:)
#endif
  INTEGER,  ALLOCATABLE :: Balanced_nGroups(:), Balanced_SpeciesGroup(:,:), Balanced_GroupSpeciesCount(:,:)
  INTEGER,  ALLOCATABLE :: Balanced_GroupSpecies(:,:,:), Balanced_nHistoryPoint(:)
  INTEGER,  ALLOCATABLE :: Balanced_StatusCode(:), Balanced_StageCode(:), Balanced_ReasonCode(:), Balanced_WorkCounts(:,:)
  INTEGER,  ALLOCATABLE :: Balanced_RadiationTest(:,:,:), Balanced_ConservationTest(:,:), Balanced_SourceTest(:,:)
  LOGICAL,  ALLOCATABLE :: Balanced_ActiveMatter(:,:), Balanced_Enabled(:,:), Balanced_EmAbECIso(:,:), Balanced_BoundMuon(:)
  LOGICAL,  ALLOCATABLE :: Balanced_GroupHasPair(:,:), Balanced_GroupHasFlavor(:,:)
  LOGICAL,  ALLOCATABLE :: Balanced_HasGuessT(:), Balanced_InitialEvaluation(:), Balanced_AcceptReady(:), &
    Balanced_HaveCoefficientState(:)
  LOGICAL,  ALLOCATABLE :: Balanced_HaveMuE(:), Balanced_HaveMuM(:), Balanced_HaveMuNP(:), Balanced_LastHaveMuM(:)
  LOGICAL,  ALLOCATABLE :: Balanced_ReuseNonMuon(:), Balanced_ReuseMuon(:)
  LOGICAL,  ALLOCATABLE :: Balanced_ValuesReady(:), Balanced_Dnu_0_Ready(:), Balanced_RatesReady(:), &
    Balanced_ActualCoefficients(:)
  LOGICAL,  ALLOCATABLE :: Balanced_PreserveIMDProduction(:), Balanced_HasCombined(:)
  LOGICAL,  ALLOCATABLE :: Balanced_HasAnyScat(:), Balanced_HasAnyPair(:), Balanced_HasAnyFlavorScat(:)
  REAL(DP), ALLOCATABLE :: Balanced_D_In(:), Balanced_T_In(:), Balanced_Ye_In(:), Balanced_Ym_In(:), Balanced_E_In(:), &
    Balanced_V_In(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_PhysicalT(:), Balanced_PhysicalYe(:), Balanced_PhysicalYm(:), Balanced_PhysicalE(:), &
    Balanced_PhysicalV(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_GuessT(:), Balanced_LastCoefficientT(:), Balanced_LastCoefficientYe(:), &
    Balanced_LastCoefficientYm(:)
  REAL(DP), ALLOCATABLE :: Balanced_LastCoefficientYp(:), Balanced_LastCoefficientMuM(:)
  REAL(DP), ALLOCATABLE :: Balanced_MuE(:), Balanced_MuM(:), Balanced_MuN(:), Balanced_MuP(:), Balanced_MuonPairCapacity(:)
  REAL(DP), ALLOCATABLE :: Balanced_ElectronChemPot(:), Balanced_MuonChemPot(:), Balanced_ThermalEnergy(:), &
    Balanced_OutMuonPairCapacity(:)
  REAL(DP), ALLOCATABLE :: Balanced_kT(:), Balanced_TMeV(:), Balanced_Log10T(:)
  REAL(DP), ALLOCATABLE :: Balanced_MatterTransfer(:,:), Balanced_LimitingMoments(:,:), Balanced_CandidateLimitingMoments(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_InitialRadiationNorm(:,:), Balanced_FirstRadiationScale(:,:), Balanced_FamilySource(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_SpeciesScale(:,:), Balanced_RadiationNorm(:,:,:)
  REAL(DP), ALLOCATABLE :: Balanced_ConservationResidual(:,:), Balanced_ConservationScale(:,:), &
    Balanced_SourceResidual(:,:), Balanced_SourceScale(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_MuonDestruction(:,:), Balanced_ConservedSource(:,:), Balanced_SourceInventory(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_ResidualConservation(:,:), Balanced_ResidualTauConservation(:), &
    Balanced_ResidualMatterSource(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_ResidualConservationInventory(:,:), Balanced_ResidualMatterSourceInventory(:,:)
  REAL(DP), ALLOCATABLE :: Balanced_SourceByProcess(:,:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( Balanced_Initialized, Balanced_nE_G, Balanced_nSpecies, Balanced_nFamilies, Balanced_nES, Balanced_nVariables, &
  !$OMP   Balanced_nHistory, Balanced_nColumns, Balanced_nX_P, Balanced_nMuonPoints, Balanced_FamilyOffset, &
  !$OMP   Balanced_MomentumOffset, Balanced_MaxFamilyNodes, Balanced_nBreakpoints, Balanced_HasDiagnostics, Balanced_ChargeSign, &
  !$OMP   Balanced_ConservedIn, Balanced_PrimitiveEstimate, Balanced_NumberWeight, Balanced_EnergyWeight, &
  !$OMP   Balanced_LimitedConservedOut, &
  !$OMP   Balanced_State, Balanced_MapValue, Balanced_MapChange, Balanced_RowScale, &
  !$OMP   Balanced_HistoryValue, Balanced_HistoryChange, Balanced_AdmissibleState, Balanced_CandidateStep, &
  !$OMP   Balanced_AndersonA, Balanced_AndersonB, Balanced_AndersonAlpha, &
  !$OMP   Balanced_ConservedChange, Balanced_Source, &
  !$OMP   Balanced_PrimitiveChange, Balanced_PrimitiveBefore, Balanced_PrimitiveAfter, &
  !$OMP   Balanced_DnuProposal, Balanced_ProposalConserved, &
  !$OMP   Balanced_DnuStep, Balanced_ConservedFluxStep, Balanced_ConservedDensityFactor, &
  !$OMP   Balanced_ProposalDeparture, Balanced_NumberFactor, Balanced_DnuCorrection, &
  !$OMP   Balanced_ProposalPrimitive, Balanced_CandidateLimitedConserved, &
  !$OMP   Balanced_Production, Balanced_Relaxation, Balanced_AngularDamping, Balanced_Damping, Balanced_RadiationResidual, &
  !$OMP   Balanced_IncomingConserved, Balanced_IncomingPrimitive, Balanced_IncomingConservedDefect, &
  !$OMP   Balanced_Dnu, Balanced_ActiveVacancy, Balanced_Dnu_0, Balanced_Vacancy, &
  !$OMP   Balanced_DnuDeparture, Balanced_Inu, Balanced_LogFermiDirac, &
  !$OMP   Balanced_LogFermiDiracVacancy, Balanced_EquilibriumIsZero, &
  !$OMP   Balanced_Chi, Balanced_Sigma, Balanced_ScatGain, Balanced_ScatLoss, Balanced_PairGain, Balanced_PairLoss, &
  !$OMP   Balanced_FlavorGain, Balanced_FlavorLoss, Balanced_TotalScatGain, Balanced_TotalScatLoss, &
  !$OMP   Balanced_TotalPairGain, Balanced_TotalPairLoss, Balanced_TotalFlavorScatGain, Balanced_TotalFlavorScatLoss, &
  !$OMP   Balanced_SigmaByProcess, Balanced_SpectralSourceByProcess, &
  !$OMP   Balanced_FamilyNode, Balanced_BreakpointNode, Balanced_BreakpointCap, Balanced_InSterbenz, &
  !$OMP   Balanced_NodeDirection, Balanced_NodeNumberWeight, Balanced_CapDnu, Balanced_CapDeparture, &
  !$OMP   Balanced_Direction, Balanced_DensityBefore, Balanced_DensityChange, &
  !$OMP   Balanced_DnuRef, Balanced_DnuNext, Balanced_DnuDelta, Balanced_FlavorDeparture, &
  !$OMP   Balanced_FlavorVacancy, &
  !$OMP   Balanced_Dnu_0_Coefficient, Balanced_CoefficientCorrection, Balanced_Breakpoint, Balanced_ChargeValue, &
  !$OMP   Balanced_ChargeSlope, Balanced_FlavorBreakpoints, &
  !$OMP   Balanced_PointStatus, Balanced_NeedEvaluation, Balanced_StageError, Balanced_IterCount, &
  !$OMP   Balanced_EnergyPairError, Balanced_EnergyNodeError, &
  !$OMP   Balanced_nGroups, Balanced_SpeciesGroup, Balanced_GroupSpeciesCount, Balanced_GroupSpecies, Balanced_nHistoryPoint, &
  !$OMP   Balanced_StatusCode, Balanced_StageCode, Balanced_ReasonCode, Balanced_WorkCounts, &
  !$OMP   Balanced_RadiationTest, Balanced_ConservationTest, Balanced_SourceTest, &
  !$OMP   Balanced_ActiveMatter, Balanced_Enabled, Balanced_EmAbECIso, Balanced_BoundMuon, &
  !$OMP   Balanced_GroupHasPair, Balanced_GroupHasFlavor, &
  !$OMP   Balanced_HasGuessT, Balanced_InitialEvaluation, Balanced_AcceptReady, Balanced_HaveCoefficientState, &
  !$OMP   Balanced_HaveMuE, Balanced_HaveMuM, Balanced_HaveMuNP, Balanced_LastHaveMuM, Balanced_ReuseNonMuon, Balanced_ReuseMuon, &
  !$OMP   Balanced_ValuesReady, Balanced_Dnu_0_Ready, Balanced_RatesReady, Balanced_ActualCoefficients, &
  !$OMP   Balanced_PreserveIMDProduction, Balanced_HasCombined, Balanced_HasAnyScat, Balanced_HasAnyPair, &
  !$OMP   Balanced_HasAnyFlavorScat, &
  !$OMP   Balanced_D_In, Balanced_T_In, Balanced_Ye_In, Balanced_Ym_In, Balanced_E_In, Balanced_V_In, &
  !$OMP   Balanced_PhysicalT, Balanced_PhysicalYe, Balanced_PhysicalYm, Balanced_PhysicalE, Balanced_PhysicalV, &
  !$OMP   Balanced_GuessT, Balanced_LastCoefficientT, Balanced_LastCoefficientYe, Balanced_LastCoefficientYm, &
  !$OMP   Balanced_LastCoefficientYp, Balanced_LastCoefficientMuM, &
  !$OMP   Balanced_MuE, Balanced_MuM, Balanced_MuN, Balanced_MuP, Balanced_MuonPairCapacity, &
  !$OMP   Balanced_ElectronChemPot, Balanced_MuonChemPot, Balanced_ThermalEnergy, Balanced_OutMuonPairCapacity, &
  !$OMP   Balanced_kT, Balanced_TMeV, Balanced_Log10T, &
  !$OMP   Balanced_MatterTransfer, Balanced_LimitingMoments, Balanced_CandidateLimitingMoments, &
  !$OMP   Balanced_InitialRadiationNorm, Balanced_FirstRadiationScale, Balanced_FamilySource, Balanced_SpeciesScale, &
  !$OMP   Balanced_RadiationNorm, &
  !$OMP   Balanced_ConservationResidual, Balanced_ConservationScale, Balanced_SourceResidual, Balanced_SourceScale, &
  !$OMP   Balanced_MuonDestruction, Balanced_ConservedSource, Balanced_SourceInventory, &
  !$OMP   Balanced_ResidualConservation, Balanced_ResidualTauConservation, Balanced_ResidualMatterSource, &
  !$OMP   Balanced_ResidualConservationInventory, Balanced_ResidualMatterSourceInventory, Balanced_SourceByProcess )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( Balanced_Initialized, Balanced_nE_G, Balanced_nSpecies, Balanced_nFamilies, Balanced_nES, Balanced_nVariables, &
  !$ACC   Balanced_nHistory, Balanced_nColumns, Balanced_nX_P, Balanced_nMuonPoints, Balanced_FamilyOffset, &
  !$ACC   Balanced_MomentumOffset, Balanced_MaxFamilyNodes, Balanced_nBreakpoints, Balanced_HasDiagnostics, Balanced_ChargeSign, &
  !$ACC   Balanced_ConservedIn, Balanced_PrimitiveEstimate, Balanced_NumberWeight, Balanced_EnergyWeight, &
  !$ACC   Balanced_LimitedConservedOut, &
  !$ACC   Balanced_State, Balanced_MapValue, Balanced_MapChange, Balanced_RowScale, &
  !$ACC   Balanced_HistoryValue, Balanced_HistoryChange, Balanced_AdmissibleState, Balanced_CandidateStep, &
  !$ACC   Balanced_AndersonA, Balanced_AndersonB, Balanced_AndersonAlpha, &
  !$ACC   Balanced_ConservedChange, Balanced_Source, &
  !$ACC   Balanced_PrimitiveChange, Balanced_PrimitiveBefore, Balanced_PrimitiveAfter, &
  !$ACC   Balanced_DnuProposal, Balanced_ProposalConserved, &
  !$ACC   Balanced_DnuStep, Balanced_ConservedFluxStep, Balanced_ConservedDensityFactor, &
  !$ACC   Balanced_ProposalDeparture, Balanced_NumberFactor, Balanced_DnuCorrection, &
  !$ACC   Balanced_ProposalPrimitive, Balanced_CandidateLimitedConserved, &
  !$ACC   Balanced_Production, Balanced_Relaxation, Balanced_AngularDamping, Balanced_Damping, Balanced_RadiationResidual, &
  !$ACC   Balanced_IncomingConserved, Balanced_IncomingPrimitive, Balanced_IncomingConservedDefect, &
  !$ACC   Balanced_Dnu, Balanced_ActiveVacancy, Balanced_Dnu_0, Balanced_Vacancy, &
  !$ACC   Balanced_DnuDeparture, Balanced_Inu, Balanced_LogFermiDirac, &
  !$ACC   Balanced_LogFermiDiracVacancy, Balanced_EquilibriumIsZero, &
  !$ACC   Balanced_Chi, Balanced_Sigma, Balanced_ScatGain, Balanced_ScatLoss, Balanced_PairGain, Balanced_PairLoss, &
  !$ACC   Balanced_FlavorGain, Balanced_FlavorLoss, Balanced_TotalScatGain, Balanced_TotalScatLoss, &
  !$ACC   Balanced_TotalPairGain, Balanced_TotalPairLoss, Balanced_TotalFlavorScatGain, Balanced_TotalFlavorScatLoss, &
  !$ACC   Balanced_SigmaByProcess, Balanced_SpectralSourceByProcess, &
  !$ACC   Balanced_FamilyNode, Balanced_BreakpointNode, Balanced_BreakpointCap, Balanced_InSterbenz, &
  !$ACC   Balanced_NodeDirection, Balanced_NodeNumberWeight, Balanced_CapDnu, Balanced_CapDeparture, &
  !$ACC   Balanced_Direction, Balanced_DensityBefore, Balanced_DensityChange, &
  !$ACC   Balanced_DnuRef, Balanced_DnuNext, Balanced_DnuDelta, Balanced_FlavorDeparture, &
  !$ACC   Balanced_FlavorVacancy, &
  !$ACC   Balanced_Dnu_0_Coefficient, Balanced_CoefficientCorrection, Balanced_Breakpoint, Balanced_ChargeValue, &
  !$ACC   Balanced_ChargeSlope, Balanced_FlavorBreakpoints, &
  !$ACC   Balanced_PointStatus, Balanced_NeedEvaluation, Balanced_StageError, Balanced_IterCount, &
  !$ACC   Balanced_EnergyPairError, Balanced_EnergyNodeError, &
  !$ACC   Balanced_nGroups, Balanced_SpeciesGroup, Balanced_GroupSpeciesCount, Balanced_GroupSpecies, Balanced_nHistoryPoint, &
  !$ACC   Balanced_StatusCode, Balanced_StageCode, Balanced_ReasonCode, Balanced_WorkCounts, &
  !$ACC   Balanced_RadiationTest, Balanced_ConservationTest, Balanced_SourceTest, &
  !$ACC   Balanced_ActiveMatter, Balanced_Enabled, Balanced_EmAbECIso, Balanced_BoundMuon, &
  !$ACC   Balanced_GroupHasPair, Balanced_GroupHasFlavor, &
  !$ACC   Balanced_HasGuessT, Balanced_InitialEvaluation, Balanced_AcceptReady, Balanced_HaveCoefficientState, &
  !$ACC   Balanced_HaveMuE, Balanced_HaveMuM, Balanced_HaveMuNP, Balanced_LastHaveMuM, Balanced_ReuseNonMuon, Balanced_ReuseMuon, &
  !$ACC   Balanced_ValuesReady, Balanced_Dnu_0_Ready, Balanced_RatesReady, Balanced_ActualCoefficients, &
  !$ACC   Balanced_PreserveIMDProduction, Balanced_HasCombined, Balanced_HasAnyScat, Balanced_HasAnyPair, &
  !$ACC   Balanced_HasAnyFlavorScat, &
  !$ACC   Balanced_D_In, Balanced_T_In, Balanced_Ye_In, Balanced_Ym_In, Balanced_E_In, Balanced_V_In, &
  !$ACC   Balanced_PhysicalT, Balanced_PhysicalYe, Balanced_PhysicalYm, Balanced_PhysicalE, Balanced_PhysicalV, &
  !$ACC   Balanced_GuessT, Balanced_LastCoefficientT, Balanced_LastCoefficientYe, Balanced_LastCoefficientYm, &
  !$ACC   Balanced_LastCoefficientYp, Balanced_LastCoefficientMuM, &
  !$ACC   Balanced_MuE, Balanced_MuM, Balanced_MuN, Balanced_MuP, Balanced_MuonPairCapacity, &
  !$ACC   Balanced_ElectronChemPot, Balanced_MuonChemPot, Balanced_ThermalEnergy, Balanced_OutMuonPairCapacity, &
  !$ACC   Balanced_kT, Balanced_TMeV, Balanced_Log10T, &
  !$ACC   Balanced_MatterTransfer, Balanced_LimitingMoments, Balanced_CandidateLimitingMoments, &
  !$ACC   Balanced_InitialRadiationNorm, Balanced_FirstRadiationScale, Balanced_FamilySource, Balanced_SpeciesScale, &
  !$ACC   Balanced_RadiationNorm, &
  !$ACC   Balanced_ConservationResidual, Balanced_ConservationScale, Balanced_SourceResidual, Balanced_SourceScale, &
  !$ACC   Balanced_MuonDestruction, Balanced_ConservedSource, Balanced_SourceInventory, &
  !$ACC   Balanced_ResidualConservation, Balanced_ResidualTauConservation, Balanced_ResidualMatterSource, &
  !$ACC   Balanced_ResidualConservationInventory, Balanced_ResidualMatterSourceInventory, Balanced_SourceByProcess )
#endif

  PUBLIC :: EstimateBalancedSolverBytesPerPoint
  PUBLIC :: InitializeBalancedSolverStorage, FinalizeBalancedSolverStorage
  PUBLIC :: SetBalancedPointInput, SetBalancedNodeMoments
  PUBLIC :: GetBalancedPointResult, GetBalancedPointAcceptedResult
  PUBLIC :: GetBalancedPointFailureResult, GetBalancedNodeMoments
  PUBLIC :: GetBalancedPointProcessSource, GetBalancedPointProcessMoments
  PUBLIC :: GetBalancedPointDiagnostics
  PUBLIC :: BalancedBatch_InitializeAll, BalancedBatch_StepIteration
  PUBLIC :: BalancedBatch_FinalizeAll, BalancedBatch_MarkWallExceeded
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced_Batch
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced_Point
  PUBLIC :: ComputeCappedRadiationLoss

CONTAINS



  INTEGER(INT64) FUNCTION EstimateBalancedSolverBytesPerPoint &
    ( nE_G, nSpecies, HistoryLength, CollectProcessSources )
    ! Exact per-point device/host scratch footprint (bytes) of module arrays for
    ! GPU active-pool sizing without hardcoded batch-count limits.
    INTEGER, INTENT(in) :: nE_G, nSpecies, HistoryLength
    LOGICAL, INTENT(in) :: CollectProcessSources

    INTEGER(INT64) :: nE64, nS64, nF64, nES64, nVar64, nHist64, nCol64, nBreak64
    INTEGER(INT64) :: RealCount, IntCount

    nE64     = INT( MAX( 1, nE_G ), INT64 )
    nS64     = INT( MAX( 2, nSpecies ), INT64 )
    nF64     = nS64 / 2_INT64
    nES64    = nE64 * nS64
    nVar64   = 4_INT64 * nES64 + 5_INT64
    nHist64  = INT( MAX( 1, HistoryLength ), INT64 )
    nCol64   = INT( MAX( 1, HistoryLength - 1 ), INT64 )
    nBreak64 = 4_INT64 * nE64 + 1_INT64

    ! State/Anderson vectors: 7*nVar + (2*nHist + nCol)*nVar + nHist
    RealCount = ( 7_INT64 + 2_INT64 * nHist64 + nCol64 ) * nVar64 + nHist64
    ! Spectral 4*nES (13 arrays), 3*nES (2 arrays), 1*nES (21 arrays)
    RealCount = RealCount + ( 13_INT64 * 4_INT64 + 2_INT64 * 3_INT64 + 21_INT64 ) * nES64
    ! Combined rate matrices: TotalScat (2*nE^2*nS) + TotalPair (2*nE^2*nF)
    RealCount = RealCount + 2_INT64 * nE64 * nE64 * ( nS64 + nF64 )
    ! Breakpoint tables (3 families): 3*(3*nBreak + 1) + per-point scalars (~200)
    RealCount = RealCount + 3_INT64 * ( 3_INT64 * nBreak64 + 1_INT64 ) + 200_INT64
    IF ( nSpecies >= 4 ) THEN
      ! FlavorGain/Loss (12*nE^2) + TotalFlavorScat (4*nE^2) + flavor scratch (11*nES + 2*nBreak+2)
      RealCount = RealCount + 16_INT64 * nE64 * nE64 + 11_INT64 * nES64 + 2_INT64 * nBreak64 + 2_INT64
    END IF
    IF ( CollectProcessSources ) THEN
      RealCount = RealCount + 6_INT64 * nE64 * nE64 * ( nS64 + nF64 ) + 5_INT64 * INT( nC, INT64 ) * nES64
    END IF
    ! Integer/logical metadata + GPU error scratch (nE^2 + nE)
    IntCount = nE64 * nE64 + nE64 + 6_INT64 * nBreak64 + 6_INT64 * nE64 + 256_INT64
    EstimateBalancedSolverBytesPerPoint = 8_INT64 * RealCount + 4_INT64 * IntCount
  END FUNCTION EstimateBalancedSolverBytesPerPoint


  SUBROUTINE InitializeBalancedSolverStorage &
    ( nE_G, nSpecies, HistoryLength, nX_P, CollectProcessSources, Error )
    ! Allocate and GPU-map all per-point balanced solver scratch arrays once.
    ! Subsequent calls with matching dimensions and sufficient nX_P are no-ops.
    INTEGER, INTENT(in)  :: nE_G, nSpecies, HistoryLength, nX_P
    LOGICAL, INTENT(in)  :: CollectProcessSources
    INTEGER, INTENT(out) :: Error

    INTEGER :: nES, nVariables, nColumns, nFamilies, MaxFamilyNodes, nBreak
    INTEGER :: nDiagnosticNodes, nDiagnosticPoints, nMuonPoints
    INTEGER :: iStat, iES, iS
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nE_G < 1 .OR. HistoryLength < 1 .OR. nX_P < 1 ) RETURN
    IF ( nSpecies /= 2 .AND. nSpecies /= 6 ) RETURN
    nES = nE_G * nSpecies
    IF ( nES > nMaxEnergySpeciesNodes ) RETURN

    nMuonPoints = MERGE( nX_P, 1, nSpecies >= 4 )
    NeedAlloc = .NOT. Balanced_Initialized &
      .OR. Balanced_nE_G /= nE_G .OR. Balanced_nSpecies /= nSpecies &
      .OR. Balanced_nHistory /= HistoryLength .OR. Balanced_nX_P < nX_P &
      .OR. Balanced_nMuonPoints < nMuonPoints &
      .OR. ( CollectProcessSources .AND. .NOT. Balanced_HasDiagnostics )

    IF ( .NOT. NeedAlloc ) THEN
      Error = 0
      RETURN
    END IF

    CALL FinalizeBalancedSolverStorage()

    nFamilies      = nSpecies / 2
    nVariables     = nConservedMoments * nES + nActiveFamilies + nVectorComponents
    nColumns       = MAX( 1, HistoryLength - 1 )
    MaxFamilyNodes = 2 * nE_G
    nBreak         = 2 * MaxFamilyNodes + 1
    IF ( CollectProcessSources ) THEN
      nDiagnosticNodes  = nES
      nDiagnosticPoints = nX_P
    ELSE
      nDiagnosticNodes  = 1
      nDiagnosticPoints = 1
    END IF

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    ALLOCATE( Balanced_EnergyPairError(nE_G,nE_G,nX_P), Balanced_EnergyNodeError(nE_G,nX_P), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Error = 5
      RETURN
    END IF
#endif

    ALLOCATE( &
      Balanced_ChargeSign(nES), &
      Balanced_ConservedIn(4,nES,nX_P), Balanced_PrimitiveEstimate(4,nES,nX_P), &
      Balanced_NumberWeight(nES,nX_P), Balanced_EnergyWeight(nES,nX_P), Balanced_LimitedConservedOut(4,nES,nX_P), &
      Balanced_State(nVariables,nX_P), Balanced_MapValue(nVariables,nX_P), Balanced_MapChange(nVariables,nX_P), &
        Balanced_RowScale(nVariables,nX_P), &
      Balanced_HistoryValue(nVariables,HistoryLength,nX_P), Balanced_HistoryChange(nVariables,HistoryLength,nX_P), &
      Balanced_AdmissibleState(nVariables,nX_P), Balanced_CandidateStep(nVariables,nX_P), &
      Balanced_AndersonA(nVariables,nColumns,nX_P), Balanced_AndersonB(nVariables,nX_P), &
        Balanced_AndersonAlpha(HistoryLength,nX_P), &
      Balanced_ConservedChange(4,nES,nX_P), Balanced_Source(4,nES,nX_P), &
      Balanced_PrimitiveChange(4,nES,nX_P), Balanced_PrimitiveBefore(4,nES,nX_P), Balanced_PrimitiveAfter(4,nES,nX_P), &
      Balanced_DnuProposal(nES,nX_P), Balanced_ProposalConserved(4,nES,nX_P), &
      Balanced_DnuStep(nES,nX_P), Balanced_ConservedFluxStep(3,nES,nX_P), Balanced_ConservedDensityFactor(4,nES,nX_P), &
      Balanced_ProposalDeparture(nES,nX_P), Balanced_NumberFactor(nES,nX_P), Balanced_DnuCorrection(nES,nX_P), &
      Balanced_ProposalPrimitive(4,nES,nX_P), Balanced_CandidateLimitedConserved(4,nES,nX_P), &
      Balanced_Production(nES,nX_P), Balanced_Relaxation(nES,nX_P), Balanced_AngularDamping(nES,nX_P), &
      Balanced_Damping(4,nES,nX_P), Balanced_RadiationResidual(4,nES,nX_P), &
      Balanced_IncomingConserved(4,nES,nX_P), Balanced_IncomingPrimitive(4,nES,nX_P), &
      Balanced_IncomingConservedDefect(4,nES,nX_P), &
      Balanced_Dnu(nES,nX_P), Balanced_ActiveVacancy(nES,nX_P), Balanced_Dnu_0(nES,nX_P), Balanced_Vacancy(nES,nX_P), &
      Balanced_DnuDeparture(nES,nX_P), Balanced_Inu(3,nES,nX_P), &
      Balanced_LogFermiDirac(nES,nX_P), Balanced_LogFermiDiracVacancy(nES,nX_P), Balanced_EquilibriumIsZero(nES,nX_P), &
      Balanced_Chi(nES,nX_P), Balanced_Sigma(nES,nX_P), &
      Balanced_ScatGain(nE_G,nE_G,nSpecies,nScatteringChannels,nDiagnosticPoints), &
      Balanced_ScatLoss(nE_G,nE_G,nSpecies,nScatteringChannels,nDiagnosticPoints), &
      Balanced_PairGain(nE_G,nE_G,nFamilies,nPairChannels,nDiagnosticPoints), &
      Balanced_PairLoss(nE_G,nE_G,nFamilies,nPairChannels,nDiagnosticPoints), &
      Balanced_FlavorGain(nE_G,nE_G,2,nFlavorChannels,nMuonPoints), &
      Balanced_FlavorLoss(nE_G,nE_G,2,nFlavorChannels,nMuonPoints), &
      Balanced_TotalScatGain(nE_G,nE_G,nSpecies,nX_P), &
      Balanced_TotalScatLoss(nE_G,nE_G,nSpecies,nX_P), &
      Balanced_TotalPairGain(nE_G,nE_G,nFamilies,nX_P), &
      Balanced_TotalPairLoss(nE_G,nE_G,nFamilies,nX_P), &
      Balanced_TotalFlavorScatGain(nE_G,nE_G,2,nMuonPoints), &
      Balanced_TotalFlavorScatLoss(nE_G,nE_G,2,nMuonPoints), &
      Balanced_SigmaByProcess(nDiagnosticNodes,nC,nDiagnosticPoints), &
      Balanced_SpectralSourceByProcess(4,nDiagnosticNodes,nC,nDiagnosticPoints), &
      Balanced_FamilyNode(MaxFamilyNodes,nTotalFamilies,nX_P), Balanced_BreakpointNode(nBreak,nTotalFamilies,nX_P), &
      Balanced_BreakpointCap(nBreak,nTotalFamilies,nX_P), Balanced_InSterbenz(nES,nX_P), &
      Balanced_NodeDirection(nES,nX_P), Balanced_NodeNumberWeight(nES,nX_P), &
      Balanced_CapDnu(nES,nX_P), Balanced_CapDeparture(nES,nX_P), &
      Balanced_Direction(nES,nX_P), Balanced_DensityBefore(nES,nX_P), Balanced_DensityChange(nES,nX_P), &
      Balanced_DnuRef(nES,nMuonPoints), Balanced_DnuNext(nES,nMuonPoints), Balanced_DnuDelta(nES,nMuonPoints), &
      Balanced_FlavorDeparture(nES,nMuonPoints), Balanced_FlavorVacancy(nES,nMuonPoints), &
      Balanced_Dnu_0_Coefficient(3,nES,nMuonPoints), Balanced_CoefficientCorrection(3,nES,nMuonPoints), &
      Balanced_Breakpoint(nBreak,nTotalFamilies,nX_P), Balanced_ChargeValue(nBreak,nTotalFamilies,nX_P), &
      Balanced_ChargeSlope(nBreak+1,nTotalFamilies,nX_P), &
      Balanced_FlavorBreakpoints(2*nBreak+2,nMuonPoints), &
      Balanced_PointStatus(nX_P), Balanced_NeedEvaluation(nX_P), Balanced_StageError(nX_P), Balanced_IterCount(nX_P), &
      Balanced_nGroups(nX_P), Balanced_SpeciesGroup(nMaxSpecies,nX_P), &
      Balanced_GroupSpeciesCount(nMaxSpecies,nX_P), Balanced_GroupSpecies(nMaxSpecies,nMaxSpecies,nX_P), &
      Balanced_nHistoryPoint(nX_P), &
      Balanced_StatusCode(nX_P), Balanced_StageCode(nX_P), Balanced_ReasonCode(nX_P), Balanced_WorkCounts(nWorkCounts,nX_P), &
      Balanced_RadiationTest(4,6,nX_P), Balanced_ConservationTest(7,nX_P), Balanced_SourceTest(7,nX_P), &
      Balanced_ActiveMatter(6,nX_P), Balanced_Enabled(nCollisionProcesses,nX_P), &
      Balanced_EmAbECIso(4,nX_P), Balanced_BoundMuon(nX_P), &
      Balanced_GroupHasPair(nMaxSpecies,nX_P), Balanced_GroupHasFlavor(nMaxSpecies,nX_P), &
      Balanced_HasGuessT(nX_P), Balanced_InitialEvaluation(nX_P), Balanced_AcceptReady(nX_P), &
        Balanced_HaveCoefficientState(nX_P), &
      Balanced_HaveMuE(nX_P), Balanced_HaveMuM(nX_P), Balanced_HaveMuNP(nX_P), Balanced_LastHaveMuM(nX_P), &
      Balanced_ReuseNonMuon(nX_P), Balanced_ReuseMuon(nX_P), &
      Balanced_ValuesReady(nX_P), Balanced_Dnu_0_Ready(nX_P), Balanced_RatesReady(nX_P), Balanced_ActualCoefficients(nX_P), &
      Balanced_PreserveIMDProduction(nX_P), Balanced_HasCombined(nX_P), &
      Balanced_HasAnyScat(nX_P), Balanced_HasAnyPair(nX_P), Balanced_HasAnyFlavorScat(nX_P), &
      Balanced_D_In(nX_P), Balanced_T_In(nX_P), Balanced_Ye_In(nX_P), Balanced_Ym_In(nX_P), Balanced_E_In(nX_P), &
        Balanced_V_In(3,nX_P), &
      Balanced_PhysicalT(nX_P), Balanced_PhysicalYe(nX_P), Balanced_PhysicalYm(nX_P), Balanced_PhysicalE(nX_P), &
        Balanced_PhysicalV(3,nX_P), &
      Balanced_GuessT(nX_P), Balanced_LastCoefficientT(nX_P), Balanced_LastCoefficientYe(nX_P), &
        Balanced_LastCoefficientYm(nX_P), &
      Balanced_LastCoefficientYp(nX_P), Balanced_LastCoefficientMuM(nX_P), &
      Balanced_MuE(nX_P), Balanced_MuM(nX_P), Balanced_MuN(nX_P), Balanced_MuP(nX_P), Balanced_MuonPairCapacity(nX_P), &
      Balanced_ElectronChemPot(nX_P), Balanced_MuonChemPot(nX_P), Balanced_ThermalEnergy(nX_P), Balanced_OutMuonPairCapacity(nX_P), &
      Balanced_kT(nX_P), Balanced_TMeV(nX_P), Balanced_Log10T(nX_P), &
      Balanced_MatterTransfer(6,nX_P), Balanced_LimitingMoments(7,nX_P), Balanced_CandidateLimitingMoments(7,nX_P), &
      Balanced_InitialRadiationNorm(6,nX_P), Balanced_FirstRadiationScale(6,nX_P), Balanced_FamilySource(3,nX_P), &
      Balanced_SpeciesScale(6,nX_P), Balanced_RadiationNorm(4,6,nX_P), &
      Balanced_ConservationResidual(7,nX_P), Balanced_ConservationScale(7,nX_P), Balanced_SourceResidual(7,nX_P), &
        Balanced_SourceScale(7,nX_P), &
      Balanced_MuonDestruction(2,nX_P), Balanced_ConservedSource(7,nX_P), Balanced_SourceInventory(7,nX_P), &
      Balanced_ResidualConservation(6,nX_P), Balanced_ResidualTauConservation(nX_P), Balanced_ResidualMatterSource(6,nX_P), &
      Balanced_ResidualConservationInventory(7,nX_P), Balanced_ResidualMatterSourceInventory(7,nX_P), &
      Balanced_SourceByProcess(7,nC,nDiagnosticPoints), STAT=iStat )
    IF ( iStat /= 0 ) THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      DEALLOCATE( Balanced_EnergyPairError, Balanced_EnergyNodeError )
#endif
      Error = 5
      RETURN
    END IF

    DO iES = 1, nES
      iS = ( iES - 1 ) / nE_G + 1
      Balanced_ChargeSign(iES) = MERGE( One, -One, MOD( iS, 2 ) == 1 )
    END DO

    Balanced_nE_G           = nE_G
    Balanced_nSpecies       = nSpecies
    Balanced_nFamilies      = nFamilies
    Balanced_nES            = nES
    Balanced_nVariables     = nVariables
    Balanced_nHistory       = HistoryLength
    Balanced_nColumns       = nColumns
    Balanced_nX_P           = nX_P
    Balanced_nMuonPoints    = nMuonPoints
    Balanced_FamilyOffset   = nConservedMoments * nES
    Balanced_MomentumOffset = Balanced_FamilyOffset + nActiveFamilies
    Balanced_MaxFamilyNodes = MaxFamilyNodes
    Balanced_nBreakpoints   = nBreak
    Balanced_HasDiagnostics = CollectProcessSources
    Balanced_Initialized    = .TRUE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( Balanced_Initialized, Balanced_nE_G, Balanced_nSpecies, Balanced_nFamilies, Balanced_nES, Balanced_nVariables, &
    !$OMP   Balanced_nHistory, Balanced_nColumns, Balanced_nX_P, Balanced_nMuonPoints, Balanced_FamilyOffset, &
    !$OMP   Balanced_MomentumOffset, Balanced_MaxFamilyNodes, Balanced_nBreakpoints, Balanced_HasDiagnostics )
    !$OMP TARGET ENTER DATA MAP( to: Balanced_ChargeSign )
    !$OMP TARGET ENTER DATA MAP( alloc: &
    !$OMP   Balanced_ConservedIn, Balanced_PrimitiveEstimate, Balanced_NumberWeight, Balanced_EnergyWeight, &
    !$OMP   Balanced_LimitedConservedOut, &
    !$OMP   Balanced_State, Balanced_MapValue, Balanced_MapChange, Balanced_RowScale, &
    !$OMP   Balanced_HistoryValue, Balanced_HistoryChange, Balanced_AdmissibleState, Balanced_CandidateStep, &
    !$OMP   Balanced_AndersonA, Balanced_AndersonB, Balanced_AndersonAlpha, &
    !$OMP   Balanced_ConservedChange, Balanced_Source, &
    !$OMP   Balanced_PrimitiveChange, Balanced_PrimitiveBefore, Balanced_PrimitiveAfter, &
    !$OMP   Balanced_DnuProposal, Balanced_ProposalConserved, &
    !$OMP   Balanced_DnuStep, Balanced_ConservedFluxStep, Balanced_ConservedDensityFactor, &
    !$OMP   Balanced_ProposalDeparture, Balanced_NumberFactor, Balanced_DnuCorrection, &
    !$OMP   Balanced_ProposalPrimitive, Balanced_CandidateLimitedConserved, &
    !$OMP   Balanced_Production, Balanced_Relaxation, Balanced_AngularDamping, Balanced_Damping, Balanced_RadiationResidual, &
    !$OMP   Balanced_IncomingConserved, Balanced_IncomingPrimitive, Balanced_IncomingConservedDefect, &
    !$OMP   Balanced_Dnu, Balanced_ActiveVacancy, Balanced_Dnu_0, Balanced_Vacancy, &
    !$OMP   Balanced_DnuDeparture, Balanced_Inu, &
    !$OMP   Balanced_LogFermiDirac, Balanced_LogFermiDiracVacancy, Balanced_EquilibriumIsZero, &
    !$OMP   Balanced_Chi, Balanced_Sigma, Balanced_ScatGain, Balanced_ScatLoss, Balanced_PairGain, Balanced_PairLoss, &
    !$OMP   Balanced_FlavorGain, Balanced_FlavorLoss, Balanced_TotalScatGain, Balanced_TotalScatLoss, &
    !$OMP   Balanced_TotalPairGain, Balanced_TotalPairLoss, Balanced_TotalFlavorScatGain, Balanced_TotalFlavorScatLoss, &
    !$OMP   Balanced_SigmaByProcess, Balanced_SpectralSourceByProcess, &
    !$OMP   Balanced_FamilyNode, Balanced_BreakpointNode, Balanced_BreakpointCap, Balanced_InSterbenz, &
    !$OMP   Balanced_NodeDirection, Balanced_NodeNumberWeight, Balanced_CapDnu, Balanced_CapDeparture, &
    !$OMP   Balanced_Direction, Balanced_DensityBefore, Balanced_DensityChange, &
    !$OMP   Balanced_DnuRef, Balanced_DnuNext, Balanced_DnuDelta, Balanced_FlavorDeparture, &
    !$OMP   Balanced_FlavorVacancy, &
    !$OMP   Balanced_Dnu_0_Coefficient, Balanced_CoefficientCorrection, Balanced_Breakpoint, Balanced_ChargeValue, &
    !$OMP   Balanced_ChargeSlope, Balanced_FlavorBreakpoints, &
    !$OMP   Balanced_PointStatus, Balanced_NeedEvaluation, Balanced_StageError, Balanced_IterCount, &
    !$OMP   Balanced_EnergyPairError, Balanced_EnergyNodeError, &
    !$OMP   Balanced_nGroups, Balanced_SpeciesGroup, Balanced_GroupSpeciesCount, Balanced_GroupSpecies, Balanced_nHistoryPoint, &
    !$OMP   Balanced_StatusCode, Balanced_StageCode, Balanced_ReasonCode, Balanced_WorkCounts, &
    !$OMP   Balanced_RadiationTest, Balanced_ConservationTest, Balanced_SourceTest, &
    !$OMP   Balanced_ActiveMatter, Balanced_Enabled, Balanced_EmAbECIso, Balanced_BoundMuon, &
    !$OMP   Balanced_GroupHasPair, Balanced_GroupHasFlavor, &
    !$OMP   Balanced_HasGuessT, Balanced_InitialEvaluation, Balanced_AcceptReady, Balanced_HaveCoefficientState, &
    !$OMP   Balanced_HaveMuE, Balanced_HaveMuM, Balanced_HaveMuNP, Balanced_LastHaveMuM, Balanced_ReuseNonMuon, &
    !$OMP   Balanced_ReuseMuon, &
    !$OMP   Balanced_ValuesReady, Balanced_Dnu_0_Ready, Balanced_RatesReady, Balanced_ActualCoefficients, &
    !$OMP   Balanced_PreserveIMDProduction, Balanced_HasCombined, Balanced_HasAnyScat, Balanced_HasAnyPair, &
    !$OMP   Balanced_HasAnyFlavorScat, &
    !$OMP   Balanced_D_In, Balanced_T_In, Balanced_Ye_In, Balanced_Ym_In, Balanced_E_In, Balanced_V_In, &
    !$OMP   Balanced_PhysicalT, Balanced_PhysicalYe, Balanced_PhysicalYm, Balanced_PhysicalE, Balanced_PhysicalV, &
    !$OMP   Balanced_GuessT, Balanced_LastCoefficientT, Balanced_LastCoefficientYe, Balanced_LastCoefficientYm, &
    !$OMP   Balanced_LastCoefficientYp, Balanced_LastCoefficientMuM, &
    !$OMP   Balanced_MuE, Balanced_MuM, Balanced_MuN, Balanced_MuP, Balanced_MuonPairCapacity, &
    !$OMP   Balanced_ElectronChemPot, Balanced_MuonChemPot, Balanced_ThermalEnergy, Balanced_OutMuonPairCapacity, &
    !$OMP   Balanced_kT, Balanced_TMeV, Balanced_Log10T, &
    !$OMP   Balanced_MatterTransfer, Balanced_LimitingMoments, Balanced_CandidateLimitingMoments, &
    !$OMP   Balanced_InitialRadiationNorm, Balanced_FirstRadiationScale, Balanced_FamilySource, Balanced_SpeciesScale, &
    !$OMP   Balanced_RadiationNorm, &
    !$OMP   Balanced_ConservationResidual, Balanced_ConservationScale, Balanced_SourceResidual, Balanced_SourceScale, &
    !$OMP   Balanced_MuonDestruction, Balanced_ConservedSource, Balanced_SourceInventory, &
    !$OMP   Balanced_ResidualConservation, Balanced_ResidualTauConservation, Balanced_ResidualMatterSource, &
    !$OMP   Balanced_ResidualConservationInventory, Balanced_ResidualMatterSourceInventory, Balanced_SourceByProcess )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( Balanced_Initialized, Balanced_nE_G, Balanced_nSpecies, Balanced_nFamilies, Balanced_nES, Balanced_nVariables, &
    !$ACC   Balanced_nHistory, Balanced_nColumns, Balanced_nX_P, Balanced_nMuonPoints, Balanced_FamilyOffset, &
    !$ACC   Balanced_MomentumOffset, Balanced_MaxFamilyNodes, Balanced_nBreakpoints, Balanced_HasDiagnostics )
    !$ACC ENTER DATA COPYIN( Balanced_ChargeSign )
    !$ACC ENTER DATA CREATE( &
    !$ACC   Balanced_ConservedIn, Balanced_PrimitiveEstimate, Balanced_NumberWeight, Balanced_EnergyWeight, &
    !$ACC   Balanced_LimitedConservedOut, &
    !$ACC   Balanced_State, Balanced_MapValue, Balanced_MapChange, Balanced_RowScale, &
    !$ACC   Balanced_HistoryValue, Balanced_HistoryChange, Balanced_AdmissibleState, Balanced_CandidateStep, &
    !$ACC   Balanced_AndersonA, Balanced_AndersonB, Balanced_AndersonAlpha, &
    !$ACC   Balanced_ConservedChange, Balanced_Source, &
    !$ACC   Balanced_PrimitiveChange, Balanced_PrimitiveBefore, Balanced_PrimitiveAfter, &
    !$ACC   Balanced_DnuProposal, Balanced_ProposalConserved, &
    !$ACC   Balanced_DnuStep, Balanced_ConservedFluxStep, Balanced_ConservedDensityFactor, &
    !$ACC   Balanced_ProposalDeparture, Balanced_NumberFactor, Balanced_DnuCorrection, &
    !$ACC   Balanced_ProposalPrimitive, Balanced_CandidateLimitedConserved, &
    !$ACC   Balanced_Production, Balanced_Relaxation, Balanced_AngularDamping, Balanced_Damping, Balanced_RadiationResidual, &
    !$ACC   Balanced_IncomingConserved, Balanced_IncomingPrimitive, Balanced_IncomingConservedDefect, &
    !$ACC   Balanced_Dnu, Balanced_ActiveVacancy, Balanced_Dnu_0, Balanced_Vacancy, &
    !$ACC   Balanced_DnuDeparture, Balanced_Inu, &
    !$ACC   Balanced_LogFermiDirac, Balanced_LogFermiDiracVacancy, Balanced_EquilibriumIsZero, &
    !$ACC   Balanced_Chi, Balanced_Sigma, Balanced_ScatGain, Balanced_ScatLoss, Balanced_PairGain, Balanced_PairLoss, &
    !$ACC   Balanced_FlavorGain, Balanced_FlavorLoss, Balanced_TotalScatGain, Balanced_TotalScatLoss, &
    !$ACC   Balanced_TotalPairGain, Balanced_TotalPairLoss, Balanced_TotalFlavorScatGain, Balanced_TotalFlavorScatLoss, &
    !$ACC   Balanced_SigmaByProcess, Balanced_SpectralSourceByProcess, &
    !$ACC   Balanced_FamilyNode, Balanced_BreakpointNode, Balanced_BreakpointCap, Balanced_InSterbenz, &
    !$ACC   Balanced_NodeDirection, Balanced_NodeNumberWeight, Balanced_CapDnu, Balanced_CapDeparture, &
    !$ACC   Balanced_Direction, Balanced_DensityBefore, Balanced_DensityChange, &
    !$ACC   Balanced_DnuRef, Balanced_DnuNext, Balanced_DnuDelta, Balanced_FlavorDeparture, &
    !$ACC   Balanced_FlavorVacancy, &
    !$ACC   Balanced_Dnu_0_Coefficient, Balanced_CoefficientCorrection, Balanced_Breakpoint, Balanced_ChargeValue, &
    !$ACC   Balanced_ChargeSlope, Balanced_FlavorBreakpoints, &
    !$ACC   Balanced_PointStatus, Balanced_NeedEvaluation, Balanced_StageError, Balanced_IterCount, &
    !$ACC   Balanced_EnergyPairError, Balanced_EnergyNodeError, &
    !$ACC   Balanced_nGroups, Balanced_SpeciesGroup, Balanced_GroupSpeciesCount, Balanced_GroupSpecies, Balanced_nHistoryPoint, &
    !$ACC   Balanced_StatusCode, Balanced_StageCode, Balanced_ReasonCode, Balanced_WorkCounts, &
    !$ACC   Balanced_RadiationTest, Balanced_ConservationTest, Balanced_SourceTest, &
    !$ACC   Balanced_ActiveMatter, Balanced_Enabled, Balanced_EmAbECIso, Balanced_BoundMuon, &
    !$ACC   Balanced_GroupHasPair, Balanced_GroupHasFlavor, &
    !$ACC   Balanced_HasGuessT, Balanced_InitialEvaluation, Balanced_AcceptReady, Balanced_HaveCoefficientState, &
    !$ACC   Balanced_HaveMuE, Balanced_HaveMuM, Balanced_HaveMuNP, Balanced_LastHaveMuM, Balanced_ReuseNonMuon, &
    !$ACC   Balanced_ReuseMuon, &
    !$ACC   Balanced_ValuesReady, Balanced_Dnu_0_Ready, Balanced_RatesReady, Balanced_ActualCoefficients, &
    !$ACC   Balanced_PreserveIMDProduction, Balanced_HasCombined, Balanced_HasAnyScat, Balanced_HasAnyPair, &
    !$ACC   Balanced_HasAnyFlavorScat, &
    !$ACC   Balanced_D_In, Balanced_T_In, Balanced_Ye_In, Balanced_Ym_In, Balanced_E_In, Balanced_V_In, &
    !$ACC   Balanced_PhysicalT, Balanced_PhysicalYe, Balanced_PhysicalYm, Balanced_PhysicalE, Balanced_PhysicalV, &
    !$ACC   Balanced_GuessT, Balanced_LastCoefficientT, Balanced_LastCoefficientYe, Balanced_LastCoefficientYm, &
    !$ACC   Balanced_LastCoefficientYp, Balanced_LastCoefficientMuM, &
    !$ACC   Balanced_MuE, Balanced_MuM, Balanced_MuN, Balanced_MuP, Balanced_MuonPairCapacity, &
    !$ACC   Balanced_ElectronChemPot, Balanced_MuonChemPot, Balanced_ThermalEnergy, Balanced_OutMuonPairCapacity, &
    !$ACC   Balanced_kT, Balanced_TMeV, Balanced_Log10T, &
    !$ACC   Balanced_MatterTransfer, Balanced_LimitingMoments, Balanced_CandidateLimitingMoments, &
    !$ACC   Balanced_InitialRadiationNorm, Balanced_FirstRadiationScale, Balanced_FamilySource, Balanced_SpeciesScale, &
    !$ACC   Balanced_RadiationNorm, &
    !$ACC   Balanced_ConservationResidual, Balanced_ConservationScale, Balanced_SourceResidual, Balanced_SourceScale, &
    !$ACC   Balanced_MuonDestruction, Balanced_ConservedSource, Balanced_SourceInventory, &
    !$ACC   Balanced_ResidualConservation, Balanced_ResidualTauConservation, Balanced_ResidualMatterSource, &
    !$ACC   Balanced_ResidualConservationInventory, Balanced_ResidualMatterSourceInventory, Balanced_SourceByProcess )
#endif

    Error = 0
  END SUBROUTINE InitializeBalancedSolverStorage


  SUBROUTINE FinalizeBalancedSolverStorage()
    ! Release GPU device mappings and host allocations for balanced solver scratch.
    IF ( .NOT. Balanced_Initialized ) RETURN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( release: &
    !$OMP   Balanced_ChargeSign, &
    !$OMP   Balanced_ConservedIn, Balanced_PrimitiveEstimate, Balanced_NumberWeight, Balanced_EnergyWeight, &
    !$OMP   Balanced_LimitedConservedOut, &
    !$OMP   Balanced_State, Balanced_MapValue, Balanced_MapChange, Balanced_RowScale, &
    !$OMP   Balanced_HistoryValue, Balanced_HistoryChange, Balanced_AdmissibleState, Balanced_CandidateStep, &
    !$OMP   Balanced_AndersonA, Balanced_AndersonB, Balanced_AndersonAlpha, &
    !$OMP   Balanced_ConservedChange, Balanced_Source, &
    !$OMP   Balanced_PrimitiveChange, Balanced_PrimitiveBefore, Balanced_PrimitiveAfter, &
    !$OMP   Balanced_DnuProposal, Balanced_ProposalConserved, &
    !$OMP   Balanced_DnuStep, Balanced_ConservedFluxStep, Balanced_ConservedDensityFactor, &
    !$OMP   Balanced_ProposalDeparture, Balanced_NumberFactor, Balanced_DnuCorrection, &
    !$OMP   Balanced_ProposalPrimitive, Balanced_CandidateLimitedConserved, &
    !$OMP   Balanced_Production, Balanced_Relaxation, Balanced_AngularDamping, Balanced_Damping, Balanced_RadiationResidual, &
    !$OMP   Balanced_IncomingConserved, Balanced_IncomingPrimitive, Balanced_IncomingConservedDefect, &
    !$OMP   Balanced_Dnu, Balanced_ActiveVacancy, Balanced_Dnu_0, Balanced_Vacancy, &
    !$OMP   Balanced_DnuDeparture, Balanced_Inu, &
    !$OMP   Balanced_LogFermiDirac, Balanced_LogFermiDiracVacancy, Balanced_EquilibriumIsZero, &
    !$OMP   Balanced_Chi, Balanced_Sigma, Balanced_ScatGain, Balanced_ScatLoss, Balanced_PairGain, Balanced_PairLoss, &
    !$OMP   Balanced_FlavorGain, Balanced_FlavorLoss, Balanced_TotalScatGain, Balanced_TotalScatLoss, &
    !$OMP   Balanced_TotalPairGain, Balanced_TotalPairLoss, Balanced_TotalFlavorScatGain, Balanced_TotalFlavorScatLoss, &
    !$OMP   Balanced_SigmaByProcess, Balanced_SpectralSourceByProcess, &
    !$OMP   Balanced_FamilyNode, Balanced_BreakpointNode, Balanced_BreakpointCap, Balanced_InSterbenz, &
    !$OMP   Balanced_NodeDirection, Balanced_NodeNumberWeight, Balanced_CapDnu, Balanced_CapDeparture, &
    !$OMP   Balanced_Direction, Balanced_DensityBefore, Balanced_DensityChange, &
    !$OMP   Balanced_DnuRef, Balanced_DnuNext, Balanced_DnuDelta, Balanced_FlavorDeparture, &
    !$OMP   Balanced_FlavorVacancy, &
    !$OMP   Balanced_Dnu_0_Coefficient, Balanced_CoefficientCorrection, Balanced_Breakpoint, Balanced_ChargeValue, &
    !$OMP   Balanced_ChargeSlope, Balanced_FlavorBreakpoints, &
    !$OMP   Balanced_PointStatus, Balanced_NeedEvaluation, Balanced_StageError, Balanced_IterCount, &
    !$OMP   Balanced_EnergyPairError, Balanced_EnergyNodeError, &
    !$OMP   Balanced_nGroups, Balanced_SpeciesGroup, Balanced_GroupSpeciesCount, Balanced_GroupSpecies, Balanced_nHistoryPoint, &
    !$OMP   Balanced_StatusCode, Balanced_StageCode, Balanced_ReasonCode, Balanced_WorkCounts, &
    !$OMP   Balanced_RadiationTest, Balanced_ConservationTest, Balanced_SourceTest, &
    !$OMP   Balanced_ActiveMatter, Balanced_Enabled, Balanced_EmAbECIso, Balanced_BoundMuon, &
    !$OMP   Balanced_GroupHasPair, Balanced_GroupHasFlavor, &
    !$OMP   Balanced_HasGuessT, Balanced_InitialEvaluation, Balanced_AcceptReady, Balanced_HaveCoefficientState, &
    !$OMP   Balanced_HaveMuE, Balanced_HaveMuM, Balanced_HaveMuNP, Balanced_LastHaveMuM, Balanced_ReuseNonMuon, &
    !$OMP   Balanced_ReuseMuon, &
    !$OMP   Balanced_ValuesReady, Balanced_Dnu_0_Ready, Balanced_RatesReady, Balanced_ActualCoefficients, &
    !$OMP   Balanced_PreserveIMDProduction, Balanced_HasCombined, Balanced_HasAnyScat, Balanced_HasAnyPair, &
    !$OMP   Balanced_HasAnyFlavorScat, &
    !$OMP   Balanced_D_In, Balanced_T_In, Balanced_Ye_In, Balanced_Ym_In, Balanced_E_In, Balanced_V_In, &
    !$OMP   Balanced_PhysicalT, Balanced_PhysicalYe, Balanced_PhysicalYm, Balanced_PhysicalE, Balanced_PhysicalV, &
    !$OMP   Balanced_GuessT, Balanced_LastCoefficientT, Balanced_LastCoefficientYe, Balanced_LastCoefficientYm, &
    !$OMP   Balanced_LastCoefficientYp, Balanced_LastCoefficientMuM, &
    !$OMP   Balanced_MuE, Balanced_MuM, Balanced_MuN, Balanced_MuP, Balanced_MuonPairCapacity, &
    !$OMP   Balanced_ElectronChemPot, Balanced_MuonChemPot, Balanced_ThermalEnergy, Balanced_OutMuonPairCapacity, &
    !$OMP   Balanced_kT, Balanced_TMeV, Balanced_Log10T, &
    !$OMP   Balanced_MatterTransfer, Balanced_LimitingMoments, Balanced_CandidateLimitingMoments, &
    !$OMP   Balanced_InitialRadiationNorm, Balanced_FirstRadiationScale, Balanced_FamilySource, Balanced_SpeciesScale, &
    !$OMP   Balanced_RadiationNorm, &
    !$OMP   Balanced_ConservationResidual, Balanced_ConservationScale, Balanced_SourceResidual, Balanced_SourceScale, &
    !$OMP   Balanced_MuonDestruction, Balanced_ConservedSource, Balanced_SourceInventory, &
    !$OMP   Balanced_ResidualConservation, Balanced_ResidualTauConservation, Balanced_ResidualMatterSource, &
    !$OMP   Balanced_ResidualConservationInventory, Balanced_ResidualMatterSourceInventory, Balanced_SourceByProcess )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA DELETE( &
    !$ACC   Balanced_ChargeSign, &
    !$ACC   Balanced_ConservedIn, Balanced_PrimitiveEstimate, Balanced_NumberWeight, Balanced_EnergyWeight, &
    !$ACC   Balanced_LimitedConservedOut, &
    !$ACC   Balanced_State, Balanced_MapValue, Balanced_MapChange, Balanced_RowScale, &
    !$ACC   Balanced_HistoryValue, Balanced_HistoryChange, Balanced_AdmissibleState, Balanced_CandidateStep, &
    !$ACC   Balanced_AndersonA, Balanced_AndersonB, Balanced_AndersonAlpha, &
    !$ACC   Balanced_ConservedChange, Balanced_Source, &
    !$ACC   Balanced_PrimitiveChange, Balanced_PrimitiveBefore, Balanced_PrimitiveAfter, &
    !$ACC   Balanced_DnuProposal, Balanced_ProposalConserved, &
    !$ACC   Balanced_DnuStep, Balanced_ConservedFluxStep, Balanced_ConservedDensityFactor, &
    !$ACC   Balanced_ProposalDeparture, Balanced_NumberFactor, Balanced_DnuCorrection, &
    !$ACC   Balanced_ProposalPrimitive, Balanced_CandidateLimitedConserved, &
    !$ACC   Balanced_Production, Balanced_Relaxation, Balanced_AngularDamping, Balanced_Damping, Balanced_RadiationResidual, &
    !$ACC   Balanced_IncomingConserved, Balanced_IncomingPrimitive, Balanced_IncomingConservedDefect, &
    !$ACC   Balanced_Dnu, Balanced_ActiveVacancy, Balanced_Dnu_0, Balanced_Vacancy, &
    !$ACC   Balanced_DnuDeparture, Balanced_Inu, &
    !$ACC   Balanced_LogFermiDirac, Balanced_LogFermiDiracVacancy, Balanced_EquilibriumIsZero, &
    !$ACC   Balanced_Chi, Balanced_Sigma, Balanced_ScatGain, Balanced_ScatLoss, Balanced_PairGain, Balanced_PairLoss, &
    !$ACC   Balanced_FlavorGain, Balanced_FlavorLoss, Balanced_TotalScatGain, Balanced_TotalScatLoss, &
    !$ACC   Balanced_TotalPairGain, Balanced_TotalPairLoss, Balanced_TotalFlavorScatGain, Balanced_TotalFlavorScatLoss, &
    !$ACC   Balanced_SigmaByProcess, Balanced_SpectralSourceByProcess, &
    !$ACC   Balanced_FamilyNode, Balanced_BreakpointNode, Balanced_BreakpointCap, Balanced_InSterbenz, &
    !$ACC   Balanced_NodeDirection, Balanced_NodeNumberWeight, Balanced_CapDnu, Balanced_CapDeparture, &
    !$ACC   Balanced_Direction, Balanced_DensityBefore, Balanced_DensityChange, &
    !$ACC   Balanced_DnuRef, Balanced_DnuNext, Balanced_DnuDelta, Balanced_FlavorDeparture, &
    !$ACC   Balanced_FlavorVacancy, &
    !$ACC   Balanced_Dnu_0_Coefficient, Balanced_CoefficientCorrection, Balanced_Breakpoint, Balanced_ChargeValue, &
    !$ACC   Balanced_ChargeSlope, Balanced_FlavorBreakpoints, &
    !$ACC   Balanced_PointStatus, Balanced_NeedEvaluation, Balanced_StageError, Balanced_IterCount, &
    !$ACC   Balanced_EnergyPairError, Balanced_EnergyNodeError, &
    !$ACC   Balanced_nGroups, Balanced_SpeciesGroup, Balanced_GroupSpeciesCount, Balanced_GroupSpecies, Balanced_nHistoryPoint, &
    !$ACC   Balanced_StatusCode, Balanced_StageCode, Balanced_ReasonCode, Balanced_WorkCounts, &
    !$ACC   Balanced_RadiationTest, Balanced_ConservationTest, Balanced_SourceTest, &
    !$ACC   Balanced_ActiveMatter, Balanced_Enabled, Balanced_EmAbECIso, Balanced_BoundMuon, &
    !$ACC   Balanced_GroupHasPair, Balanced_GroupHasFlavor, &
    !$ACC   Balanced_HasGuessT, Balanced_InitialEvaluation, Balanced_AcceptReady, Balanced_HaveCoefficientState, &
    !$ACC   Balanced_HaveMuE, Balanced_HaveMuM, Balanced_HaveMuNP, Balanced_LastHaveMuM, Balanced_ReuseNonMuon, &
    !$ACC   Balanced_ReuseMuon, &
    !$ACC   Balanced_ValuesReady, Balanced_Dnu_0_Ready, Balanced_RatesReady, Balanced_ActualCoefficients, &
    !$ACC   Balanced_PreserveIMDProduction, Balanced_HasCombined, Balanced_HasAnyScat, Balanced_HasAnyPair, &
    !$ACC   Balanced_HasAnyFlavorScat, &
    !$ACC   Balanced_D_In, Balanced_T_In, Balanced_Ye_In, Balanced_Ym_In, Balanced_E_In, Balanced_V_In, &
    !$ACC   Balanced_PhysicalT, Balanced_PhysicalYe, Balanced_PhysicalYm, Balanced_PhysicalE, Balanced_PhysicalV, &
    !$ACC   Balanced_GuessT, Balanced_LastCoefficientT, Balanced_LastCoefficientYe, Balanced_LastCoefficientYm, &
    !$ACC   Balanced_LastCoefficientYp, Balanced_LastCoefficientMuM, &
    !$ACC   Balanced_MuE, Balanced_MuM, Balanced_MuN, Balanced_MuP, Balanced_MuonPairCapacity, &
    !$ACC   Balanced_ElectronChemPot, Balanced_MuonChemPot, Balanced_ThermalEnergy, Balanced_OutMuonPairCapacity, &
    !$ACC   Balanced_kT, Balanced_TMeV, Balanced_Log10T, &
    !$ACC   Balanced_MatterTransfer, Balanced_LimitingMoments, Balanced_CandidateLimitingMoments, &
    !$ACC   Balanced_InitialRadiationNorm, Balanced_FirstRadiationScale, Balanced_FamilySource, Balanced_SpeciesScale, &
    !$ACC   Balanced_RadiationNorm, &
    !$ACC   Balanced_ConservationResidual, Balanced_ConservationScale, Balanced_SourceResidual, Balanced_SourceScale, &
    !$ACC   Balanced_MuonDestruction, Balanced_ConservedSource, Balanced_SourceInventory, &
    !$ACC   Balanced_ResidualConservation, Balanced_ResidualTauConservation, Balanced_ResidualMatterSource, &
    !$ACC   Balanced_ResidualConservationInventory, Balanced_ResidualMatterSourceInventory, Balanced_SourceByProcess )
#endif

    DEALLOCATE( &
      Balanced_ChargeSign, &
      Balanced_ConservedIn, Balanced_PrimitiveEstimate, Balanced_NumberWeight, Balanced_EnergyWeight, &
        Balanced_LimitedConservedOut, &
      Balanced_State, Balanced_MapValue, Balanced_MapChange, Balanced_RowScale, &
      Balanced_HistoryValue, Balanced_HistoryChange, Balanced_AdmissibleState, Balanced_CandidateStep, &
      Balanced_AndersonA, Balanced_AndersonB, Balanced_AndersonAlpha, &
      Balanced_ConservedChange, Balanced_Source, &
      Balanced_PrimitiveChange, Balanced_PrimitiveBefore, Balanced_PrimitiveAfter, &
      Balanced_DnuProposal, Balanced_ProposalConserved, &
      Balanced_DnuStep, Balanced_ConservedFluxStep, Balanced_ConservedDensityFactor, &
      Balanced_ProposalDeparture, Balanced_NumberFactor, Balanced_DnuCorrection, &
      Balanced_ProposalPrimitive, Balanced_CandidateLimitedConserved, &
      Balanced_Production, Balanced_Relaxation, Balanced_AngularDamping, Balanced_Damping, Balanced_RadiationResidual, &
      Balanced_IncomingConserved, Balanced_IncomingPrimitive, Balanced_IncomingConservedDefect, &
      Balanced_Dnu, Balanced_ActiveVacancy, Balanced_Dnu_0, Balanced_Vacancy, &
      Balanced_DnuDeparture, Balanced_Inu, Balanced_LogFermiDirac, &
        Balanced_LogFermiDiracVacancy, Balanced_EquilibriumIsZero, &
      Balanced_Chi, Balanced_Sigma, Balanced_ScatGain, Balanced_ScatLoss, Balanced_PairGain, Balanced_PairLoss, &
      Balanced_FlavorGain, Balanced_FlavorLoss, Balanced_TotalScatGain, Balanced_TotalScatLoss, &
      Balanced_TotalPairGain, Balanced_TotalPairLoss, Balanced_TotalFlavorScatGain, Balanced_TotalFlavorScatLoss, &
      Balanced_SigmaByProcess, Balanced_SpectralSourceByProcess, &
      Balanced_FamilyNode, Balanced_BreakpointNode, Balanced_BreakpointCap, Balanced_InSterbenz, &
      Balanced_NodeDirection, Balanced_NodeNumberWeight, Balanced_CapDnu, Balanced_CapDeparture, &
      Balanced_Direction, Balanced_DensityBefore, Balanced_DensityChange, &
      Balanced_DnuRef, Balanced_DnuNext, Balanced_DnuDelta, Balanced_FlavorDeparture, Balanced_FlavorVacancy, &
      Balanced_Dnu_0_Coefficient, Balanced_CoefficientCorrection, Balanced_Breakpoint, Balanced_ChargeValue, &
        Balanced_ChargeSlope, Balanced_FlavorBreakpoints, &
      Balanced_PointStatus, Balanced_NeedEvaluation, Balanced_StageError, Balanced_IterCount, &
      Balanced_nGroups, Balanced_SpeciesGroup, Balanced_GroupSpeciesCount, Balanced_GroupSpecies, Balanced_nHistoryPoint, &
      Balanced_StatusCode, Balanced_StageCode, Balanced_ReasonCode, Balanced_WorkCounts, &
      Balanced_RadiationTest, Balanced_ConservationTest, Balanced_SourceTest, &
      Balanced_ActiveMatter, Balanced_Enabled, Balanced_EmAbECIso, Balanced_BoundMuon, &
      Balanced_GroupHasPair, Balanced_GroupHasFlavor, &
      Balanced_HasGuessT, Balanced_InitialEvaluation, Balanced_AcceptReady, Balanced_HaveCoefficientState, &
      Balanced_HaveMuE, Balanced_HaveMuM, Balanced_HaveMuNP, Balanced_LastHaveMuM, Balanced_ReuseNonMuon, Balanced_ReuseMuon, &
      Balanced_ValuesReady, Balanced_Dnu_0_Ready, Balanced_RatesReady, Balanced_ActualCoefficients, &
      Balanced_PreserveIMDProduction, Balanced_HasCombined, Balanced_HasAnyScat, Balanced_HasAnyPair, Balanced_HasAnyFlavorScat, &
      Balanced_D_In, Balanced_T_In, Balanced_Ye_In, Balanced_Ym_In, Balanced_E_In, Balanced_V_In, &
      Balanced_PhysicalT, Balanced_PhysicalYe, Balanced_PhysicalYm, Balanced_PhysicalE, Balanced_PhysicalV, &
      Balanced_GuessT, Balanced_LastCoefficientT, Balanced_LastCoefficientYe, Balanced_LastCoefficientYm, &
      Balanced_LastCoefficientYp, Balanced_LastCoefficientMuM, &
      Balanced_MuE, Balanced_MuM, Balanced_MuN, Balanced_MuP, Balanced_MuonPairCapacity, &
      Balanced_ElectronChemPot, Balanced_MuonChemPot, Balanced_ThermalEnergy, Balanced_OutMuonPairCapacity, &
      Balanced_kT, Balanced_TMeV, Balanced_Log10T, &
      Balanced_MatterTransfer, Balanced_LimitingMoments, Balanced_CandidateLimitingMoments, &
      Balanced_InitialRadiationNorm, Balanced_FirstRadiationScale, Balanced_FamilySource, Balanced_SpeciesScale, &
        Balanced_RadiationNorm, &
      Balanced_ConservationResidual, Balanced_ConservationScale, Balanced_SourceResidual, Balanced_SourceScale, &
      Balanced_MuonDestruction, Balanced_ConservedSource, Balanced_SourceInventory, &
      Balanced_ResidualConservation, Balanced_ResidualTauConservation, Balanced_ResidualMatterSource, &
        Balanced_ResidualConservationInventory, Balanced_ResidualMatterSourceInventory, Balanced_SourceByProcess )
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    DEALLOCATE( Balanced_EnergyPairError, Balanced_EnergyNodeError )
#endif

    Balanced_Initialized    = .FALSE.
    Balanced_nE_G           = 0
    Balanced_nSpecies       = 0
    Balanced_nFamilies      = 0
    Balanced_nES            = 0
    Balanced_nVariables     = 0
    Balanced_nHistory       = 0
    Balanced_nColumns       = 0
    Balanced_nX_P           = 0
    Balanced_nMuonPoints    = 0
    Balanced_HasDiagnostics = .FALSE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO( Balanced_Initialized, Balanced_nE_G, Balanced_nSpecies, Balanced_nES, Balanced_nX_P, &
    !$OMP   Balanced_nMuonPoints, Balanced_HasDiagnostics )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( Balanced_Initialized, Balanced_nE_G, Balanced_nSpecies, Balanced_nES, Balanced_nX_P, &
    !$ACC   Balanced_nMuonPoints, Balanced_HasDiagnostics )
#endif
  END SUBROUTINE FinalizeBalancedSolverStorage


  SUBROUTINE SetBalancedPointInput &
    ( iX, Active, D_In, T_In, Ye_In, Ym_In, E_In, V_In, &
      ActiveMatter, Enabled, EmAbECIso, BoundMuon )
    ! Populate per-point scalar inputs and masks before SolveNeutrinoMatterCoupling_Balanced_Batch.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX
    LOGICAL,  INTENT(in) :: Active
    REAL(DP), INTENT(in) :: D_In, T_In, Ye_In, Ym_In, E_In, V_In(3)
    LOGICAL,  INTENT(in) :: ActiveMatter(6), Enabled(nCollisionProcesses), EmAbECIso(4), BoundMuon

    IF ( .NOT. Active ) THEN
      Balanced_PointStatus(iX) = 0
      Balanced_NeedEvaluation(iX)   = 0
      Balanced_StageError(iX) = 0
      RETURN
    END IF

    Balanced_PointStatus(iX)   = 1
    Balanced_NeedEvaluation(iX)     = 0
    Balanced_StageError(iX)   = 0
    Balanced_D_In(iX)         = D_In
    Balanced_T_In(iX)         = T_In
    Balanced_Ye_In(iX)        = Ye_In
    Balanced_Ym_In(iX)        = Ym_In
    Balanced_E_In(iX)         = E_In
    Balanced_V_In(:,iX)       = V_In
    Balanced_ActiveMatter(:,iX) = ActiveMatter
    Balanced_Enabled(:,iX)    = Enabled
    Balanced_EmAbECIso(:,iX)  = EmAbECIso
    Balanced_BoundMuon(iX)    = BoundMuon
  END SUBROUTINE SetBalancedPointInput


  SUBROUTINE GetBalancedPointResult &
    ( iX, Accepted, StatusCode, StageCode, ReasonCode, WorkCounts, &
      T_Out, Ye_Out, Ym_Out, E_Out, V_Out, MatterTransfer, &
      LimitingMoments, InitialRadiationNorm, FirstRadiationScale, FamilySource, &
      SpeciesScale, RadiationNorm, RadiationTest, &
      ConservationResidual, ConservationScale, ConservationTest, &
      SourceResidual, SourceScale, SourceTest )
    ! Read per-point acceptance status, physical state, transfers, and diagnostics
    ! after SolveNeutrinoMatterCoupling_Balanced_Batch or _Point.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: StatusCode, StageCode, ReasonCode, WorkCounts(nWorkCounts)
    REAL(DP), INTENT(out) :: T_Out, Ye_Out, Ym_Out, E_Out, V_Out(3), MatterTransfer(6)
    REAL(DP), INTENT(out) :: LimitingMoments(7), InitialRadiationNorm(6), FirstRadiationScale(6), FamilySource(3)
    REAL(DP), INTENT(out) :: SpeciesScale(6), RadiationNorm(4,6)
    INTEGER,  INTENT(out) :: RadiationTest(4,6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    INTEGER,  INTENT(out) :: ConservationTest(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScale(7)
    INTEGER,  INTENT(out) :: SourceTest(7)

    Accepted             = ( Balanced_PointStatus(iX) == 2 )
    StatusCode           = Balanced_StatusCode(iX)
    StageCode               = Balanced_StageCode(iX)
    ReasonCode           = Balanced_ReasonCode(iX)
    WorkCounts           = Balanced_WorkCounts(:,iX)
    T_Out                = Balanced_PhysicalT(iX)
    Ye_Out               = Balanced_PhysicalYe(iX)
    Ym_Out               = Balanced_PhysicalYm(iX)
    E_Out                = Balanced_PhysicalE(iX)
    V_Out                = Balanced_PhysicalV(:,iX)
    MatterTransfer       = Balanced_MatterTransfer(:,iX)
    LimitingMoments      = Balanced_LimitingMoments(:,iX)
    InitialRadiationNorm = Balanced_InitialRadiationNorm(:,iX)
    FirstRadiationScale  = Balanced_FirstRadiationScale(:,iX)
    FamilySource         = Balanced_FamilySource(:,iX)
    SpeciesScale         = Balanced_SpeciesScale(:,iX)
    RadiationNorm        = Balanced_RadiationNorm(:,:,iX)
    RadiationTest        = Balanced_RadiationTest(:,:,iX)
    ConservationResidual = Balanced_ConservationResidual(:,iX)
    ConservationScale    = Balanced_ConservationScale(:,iX)
    ConservationTest     = Balanced_ConservationTest(:,iX)
    SourceResidual       = Balanced_SourceResidual(:,iX)
    SourceScale          = Balanced_SourceScale(:,iX)
    SourceTest           = Balanced_SourceTest(:,iX)
  END SUBROUTINE GetBalancedPointResult


  SUBROUTINE GetBalancedPointAcceptedResult &
    ( iX, nSpeciesIn, Accepted, StatusCode, UpdatesCount, &
      T_Out, Ye_Out, Ym_Out, E_Out, V_Out, MatterTransfer, &
      LimitingMoments, FirstResOut, FinalResOut )
    ! Lean GPU-friendly accepted-point result accessor avoiding >130 DP of
    ! private failure-diagnostic arrays in the GPU chunk unpack kernel.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, nSpeciesIn
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: StatusCode, UpdatesCount
    REAL(DP), INTENT(out) :: T_Out, Ye_Out, Ym_Out, E_Out, V_Out(3)
    REAL(DP), INTENT(out) :: MatterTransfer(6), LimitingMoments(7)
    REAL(DP), INTENT(out) :: FirstResOut, FinalResOut

    INTEGER  :: iS, iF
    REAL(DP) :: Denom, MaxRad

    Accepted     = ( Balanced_PointStatus(iX) == 2 )
    StatusCode   = Balanced_StatusCode(iX)
    UpdatesCount = Balanced_WorkCounts(iWork_Updates,iX)
    T_Out        = Balanced_PhysicalT(iX)
    Ye_Out       = Balanced_PhysicalYe(iX)
    Ym_Out       = Balanced_PhysicalYm(iX)
    E_Out        = Balanced_PhysicalE(iX)
    V_Out        = Balanced_PhysicalV(:,iX)
    MatterTransfer  = Balanced_MatterTransfer(:,iX)
    LimitingMoments = Balanced_LimitingMoments(:,iX)

    FirstResOut = Zero
    FinalResOut = Zero
    DO iS = 1, nSpeciesIn
      Denom = Balanced_FirstRadiationScale(iS,iX)
      IF ( Denom > Zero ) FirstResOut = MAX( FirstResOut, Balanced_InitialRadiationNorm(iS,iX) / Denom )
      Denom = Balanced_SpeciesScale(iS,iX)
      IF ( Denom > Zero ) THEN
        MaxRad = Zero
        DO iF = 1, 4
          MaxRad = MAX( MaxRad, Balanced_RadiationNorm(iF,iS,iX) )
        END DO
        FinalResOut = MAX( FinalResOut, MaxRad / Denom )
      END IF
    END DO
  END SUBROUTINE GetBalancedPointAcceptedResult


  SUBROUTINE GetBalancedPointFailureResult &
    ( iX, StatusCode, StageCode, ReasonCode, WorkCounts, &
      RadiationNorm, ConservationResidual, ConservationScale, ConservationTest, &
      SourceResidual, SourceScale, SourceTest )
    ! Cold-path failure-diagnostic accessor invoked only when a point fails.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    INTEGER,  INTENT(out) :: StatusCode, StageCode, ReasonCode, WorkCounts(nWorkCounts)
    REAL(DP), INTENT(out) :: RadiationNorm(4,6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    INTEGER,  INTENT(out) :: ConservationTest(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScale(7)
    INTEGER,  INTENT(out) :: SourceTest(7)

    StatusCode           = Balanced_StatusCode(iX)
    StageCode            = Balanced_StageCode(iX)
    ReasonCode           = Balanced_ReasonCode(iX)
    WorkCounts           = Balanced_WorkCounts(:,iX)
    RadiationNorm        = Balanced_RadiationNorm(:,:,iX)
    ConservationResidual = Balanced_ConservationResidual(:,iX)
    ConservationScale    = Balanced_ConservationScale(:,iX)
    ConservationTest     = Balanced_ConservationTest(:,iX)
    SourceResidual       = Balanced_SourceResidual(:,iX)
    SourceScale          = Balanced_SourceScale(:,iX)
    SourceTest           = Balanced_SourceTest(:,iX)
  END SUBROUTINE GetBalancedPointFailureResult


  SUBROUTINE GetBalancedPointProcessMoments( iX, SourceByProcess )
    ! Host-only accessor for accepted per-process matter-moment source breakdown
    ! (kept out of GetBalancedPointResult to avoid 7x16 private arrays on GPU threads).
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC)

    IF ( Balanced_HasDiagnostics ) THEN
      SourceByProcess = Balanced_SourceByProcess(:,:,iX)
    ELSE
      SourceByProcess = Zero
    END IF
  END SUBROUTINE GetBalancedPointProcessMoments


  SUBROUTINE SetBalancedNodeMoments &
    ( iX, iES, N_In, F1_Ortho, F2_Ortho, F3_Ortho, &
      D_Est, I1_Ortho, I2_Ortho, I3_Ortho, NumWeight, EnergyWeight )
    ! Populate one energy-species node of point iX before calling the balanced solver.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, iES
    REAL(DP), INTENT(in) :: N_In, F1_Ortho, F2_Ortho, F3_Ortho
    REAL(DP), INTENT(in) :: D_Est, I1_Ortho, I2_Ortho, I3_Ortho
    REAL(DP), INTENT(in) :: NumWeight, EnergyWeight

    Balanced_ConservedIn(1,iES,iX) = N_In
    Balanced_ConservedIn(2,iES,iX) = F1_Ortho
    Balanced_ConservedIn(3,iES,iX) = F2_Ortho
    Balanced_ConservedIn(4,iES,iX) = F3_Ortho
    Balanced_PrimitiveEstimate(1,iES,iX)  = D_Est
    Balanced_PrimitiveEstimate(2,iES,iX)  = I1_Ortho
    Balanced_PrimitiveEstimate(3,iES,iX)  = I2_Ortho
    Balanced_PrimitiveEstimate(4,iES,iX)  = I3_Ortho
    Balanced_NumberWeight(iES,iX)       = NumWeight
    Balanced_EnergyWeight(iES,iX)        = EnergyWeight
  END SUBROUTINE SetBalancedNodeMoments


  SUBROUTINE GetBalancedNodeMoments &
    ( iX, iES, OccOut, FluxOut, DepartureOut, TotalConservedIncrement, ConservedInOut )
    ! Read accepted energy-species node outputs for point iX (TotalConservedIncrement includes
    ! collision increment plus separately tallied entry/final limiting increments).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES
    REAL(DP), INTENT(out) :: OccOut, FluxOut(3), DepartureOut, TotalConservedIncrement(4), ConservedInOut(4)

    OccOut         = Balanced_Dnu(iES,iX)
    FluxOut(1)     = Balanced_Inu(1,iES,iX)
    FluxOut(2)     = Balanced_Inu(2,iES,iX)
    FluxOut(3)     = Balanced_Inu(3,iES,iX)
    DepartureOut         = Balanced_DnuDeparture(iES,iX)
    TotalConservedIncrement = Balanced_ConservedChange(:,iES,iX) + Balanced_LimitedConservedOut(:,iES,iX)
    ConservedInOut    = Balanced_ConservedIn(:,iES,iX)
  END SUBROUTINE GetBalancedNodeMoments


  SUBROUTINE GetBalancedPointProcessSource( iX, iES, iProcess, RadiationSource )
    ! Read accepted per-process comoving spectral radiation source (when collected).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES, iProcess
    REAL(DP), INTENT(out) :: RadiationSource(4)

    RadiationSource(1) = Balanced_SpectralSourceByProcess(1,iES,iProcess,iX)
    RadiationSource(2) = Balanced_SpectralSourceByProcess(2,iES,iProcess,iX)
    RadiationSource(3) = Balanced_SpectralSourceByProcess(3,iES,iProcess,iX)
    RadiationSource(4) = Balanced_SpectralSourceByProcess(4,iES,iProcess,iX)
  END SUBROUTINE GetBalancedPointProcessSource


  SUBROUTINE GetBalancedPointDiagnostics &
    ( iX, nES, nHist, nE_G, nFamilies, PrimitiveBefore, PrimitiveChangeLoc, PressBefore, ConservedChange, &
      Production, Relaxation, AngularDamp, RadiationResidual, IncomingConserved, IncomingPrimitive, &
      Dnu_0, Vacancies, Chi, PairGain, PairLoss, AndersonAlpha )
    ! Host-only diagnostic snapshot of point iX for SandBox replay tools.
    INTEGER,  INTENT(in)  :: iX, nES, nHist, nE_G, nFamilies
    REAL(DP), INTENT(out) :: PrimitiveBefore(4,nES), PrimitiveChangeLoc(4,nES), PressBefore(3,3,nES)
    REAL(DP), INTENT(out) :: ConservedChange(4,nES), Production(nES), Relaxation(nES)
    REAL(DP), INTENT(out) :: AngularDamp(nES), RadiationResidual(4,nES)
    REAL(DP), INTENT(out) :: IncomingConserved(4,nES), IncomingPrimitive(4,nES)
    REAL(DP), INTENT(out) :: Dnu_0(nES), Vacancies(nES), Chi(nES)
    REAL(DP), INTENT(out) :: PairGain(nE_G,nE_G,nFamilies,nPairChannels), PairLoss(nE_G,nE_G,nFamilies,nPairChannels)
    REAL(DP), INTENT(out) :: AndersonAlpha(nHist)

    INTEGER :: iES, iDiagnosticPoint, ErrLoc

    iDiagnosticPoint = MERGE( iX, 1, Balanced_HasDiagnostics )
    PrimitiveBefore    = Balanced_PrimitiveBefore(:,:,iX)
    PrimitiveChangeLoc = Balanced_PrimitiveChange(:,:,iX)
    DO iES = 1, nES
      CALL ComputeMinerboPressure_Scalar( Balanced_PrimitiveBefore(1,iES,iX), Balanced_PrimitiveBefore(2:4,iES,iX), &
                                          PressBefore(:,:,iES), ErrLoc )
    END DO
    ConservedChange   = Balanced_ConservedChange(:,:,iX)
    Production        = Balanced_Production(:,iX)
    Relaxation        = Balanced_Relaxation(:,iX)
    AngularDamp       = Balanced_AngularDamping(:,iX)
    RadiationResidual = Balanced_RadiationResidual(:,:,iX)
    IncomingConserved = Balanced_IncomingConserved(:,:,iX)
    IncomingPrimitive = Balanced_IncomingPrimitive(:,:,iX)
    Dnu_0             = Balanced_Dnu_0(:,iX)
    Vacancies         = Balanced_Vacancy(:,iX)
    Chi               = Balanced_Chi(:,iX)
    IF ( Balanced_HasDiagnostics ) THEN
      PairGain = Balanced_PairGain(:,:,:,:,iDiagnosticPoint)
      PairLoss = Balanced_PairLoss(:,:,:,:,iDiagnosticPoint)
    ELSE
      PairGain = Zero
      PairLoss = Zero
    END IF
    AndersonAlpha     = Balanced_AndersonAlpha(:,iX)
  END SUBROUTINE GetBalancedPointDiagnostics


  SUBROUTINE BalancedBatch_InitializeAll &
    ( nActive, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Kernel 0: initialize contiguous active chunk 1:nActive on GPU/CPU.
    INTEGER,  INTENT(in) :: nActive, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    IF ( .NOT. Balanced_Initialized .OR. nActive < 1 .OR. nActive > Balanced_nX_P ) RETURN
    CALL BalancedStage_Initialize_Range &
      ( 1, nActive, Balanced_nE_G, Balanced_nSpecies, dt, Cap, &
        InteractionsEnabled, CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
  END SUBROUTINE BalancedBatch_InitializeAll


  SUBROUTINE BalancedBatch_FinalizeAll( nActive, CollectProcessSources )
    ! Finalize all accepted points in 1:nActive (append within-stage limiting tallies
    ! on device; optional host-only per-process diagnostics on CPU builds).
    INTEGER, INTENT(in) :: nActive
    LOGICAL, INTENT(in) :: CollectProcessSources

    INTEGER :: nE_G, nS, iX, iES, iC

    IF ( .NOT. Balanced_Initialized .OR. nActive < 1 .OR. nActive > Balanced_nX_P ) RETURN
    nE_G = Balanced_nE_G
    nS   = Balanced_nSpecies
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iES, iC ) FIRSTPRIVATE( nActive, nE_G, nS )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iES, iC ) FIRSTPRIVATE( nActive, nE_G, nS )
#endif
    DO iX = 1, nActive
      IF ( Balanced_PointStatus(iX) == 2 ) THEN
        DO iES = 1, nE_G * nS
          DO iC = 1, nConservedMoments
            Balanced_LimitedConservedOut(iC,iES,iX) = Balanced_LimitedConservedOut(iC,iES,iX) &
              + Balanced_CandidateLimitedConserved(iC,iES,iX)
          END DO
        END DO
        DO iC = 1, 7
          Balanced_LimitingMoments(iC,iX) = Balanced_LimitingMoments(iC,iX) + Balanced_CandidateLimitingMoments(iC,iX)
        END DO
      END IF
    END DO
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    IF ( CollectProcessSources .AND. Balanced_HasDiagnostics ) THEN
      DO iX = 1, nActive
        IF ( Balanced_PointStatus(iX) == 0 ) CYCLE
        CALL BalancedStage_CollectProcessDiag_Host( iX, nE_G, nS )
      END DO
    END IF
#endif
  END SUBROUTINE BalancedBatch_FinalizeAll


  SUBROUTINE BalancedBatch_MarkWallExceeded( nActive )
    ! Mark all still-active points in 1:nActive as budget-exhausted on device.
    INTEGER, INTENT(in) :: nActive

    INTEGER :: iX

    IF ( .NOT. Balanced_Initialized .OR. nActive < 1 ) RETURN
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR FIRSTPRIVATE( nActive )
#endif
    DO iX = 1, nActive
      IF ( Balanced_PointStatus(iX) == 1 ) THEN
        Balanced_StatusCode(iX)  = 7
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_BudgetExhausted
        Balanced_PointStatus(iX) = -1
      END IF
    END DO
  END SUBROUTINE BalancedBatch_MarkWallExceeded


  SUBROUTINE BalancedBatch_StepIteration &
    ( nActive, dt, Cap, Rtol, SourceTolerance, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, nStillActive )
    ! Execute one fixed-point iteration over contiguous chunk 1:nActive using
    ! small, flat split GPU kernels (keeping per-kernel CFG compact for AMDGPU/NVHPC
    ! LTO compilation) with ZERO host-device array transfers and a single scalar
    ! reduction on nStillActive.
    INTEGER,  INTENT(in)  :: nActive, MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: dt, Cap, Rtol, SourceTolerance
    REAL(DP), INTENT(in)  :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in)  :: CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,  INTENT(out) :: nStillActive

    INTEGER :: nE_G, nS, iX, iE1, iE3, iN_E, nNeedEval
    INTEGER :: iDiagnosticPoint, iMuonPoint, StageErr

    nStillActive = 0
    IF ( .NOT. Balanced_Initialized .OR. nActive < 1 .OR. nActive > Balanced_nX_P ) RETURN
    nE_G = Balanced_nE_G
    nS   = Balanced_nSpecies

    ! --- Kernel 1: recover primitive state (if needed), EOS T(E) & potentials, discrete Dnu_0 ---
    CALL BalancedStage_RecoverAndDnu0_Range &
      ( 1, nActive, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
        MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval )

    IF ( nNeedEval > 0 ) THEN
      ! --- Kernel 2a: electron EmAb, nuclear EC, and Iso opacities ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, CollectProcessSources )
#endif
      DO iX = 1, nActive
        IF ( Balanced_NeedEvaluation(iX) /= 1 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, Balanced_HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, Balanced_nMuonPoints > 1 )
        CALL ComputeCollisionStage_EmAbECIso_Point &
          ( iX, Balanced_D_In(iX), Balanced_PhysicalT(iX), Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), &
            Balanced_T_In(iX), Balanced_Ye_In(iX), CollectProcessSources, &
            Balanced_ReuseNonMuon(iX), Balanced_ReuseMuon(iX), &
            Balanced_EmAbECIso(:,iX), Balanced_Enabled(:,iX), Balanced_Dnu_0(:,iX), &
            Balanced_Chi(:,iX), Balanced_Sigma(:,iX), &
            Balanced_ScatGain(:,:,:,:,iDiagnosticPoint), Balanced_ScatLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_PairGain(:,:,:,:,iDiagnosticPoint), Balanced_PairLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_FlavorGain(:,:,:,:,iMuonPoint), Balanced_FlavorLoss(:,:,:,:,iMuonPoint), &
            Balanced_TotalScatGain(:,:,:,iX), Balanced_TotalScatLoss(:,:,:,iX), &
            Balanced_TotalPairGain(:,:,:,iX), Balanced_TotalPairLoss(:,:,:,iX), &
            Balanced_SigmaByProcess(:,:,iDiagnosticPoint), StageErr )
        Balanced_StageError(iX) = StageErr
      END DO

      ! --- Kernel 2b: conventional scattering and pair opacities (NNS, NES, Pair, NuPair, Brem) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iDiagnosticPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iDiagnosticPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, CollectProcessSources )
#endif
      DO iX = 1, nActive
        IF ( Balanced_NeedEvaluation(iX) /= 1 .OR. Balanced_StageError(iX) /= 0 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, Balanced_HasDiagnostics )
        CALL ComputeCollisionStage_ScatteringAndPairOpacities_Point &
          ( iX, Balanced_D_In(iX), Balanced_PhysicalT(iX), Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), &
            CollectProcessSources, Balanced_Enabled(:,iX), Balanced_NumberWeight(:,iX), &
            Balanced_Dnu_0(:,iX), Balanced_Vacancy(:,iX), Balanced_EquilibriumIsZero(:,iX), &
            Balanced_kT(iX), Balanced_Log10T(iX), &
            Balanced_HaveMuE(iX), Balanced_HaveMuNP(iX), &
            Balanced_MuE(iX), Balanced_MuN(iX), Balanced_MuP(iX), &
            Balanced_Sigma(:,iX), &
            Balanced_ScatGain(:,:,:,:,iDiagnosticPoint), Balanced_ScatLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_PairGain(:,:,:,:,iDiagnosticPoint), Balanced_PairLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_TotalScatGain(:,:,:,iX), Balanced_TotalScatLoss(:,:,:,iX), &
            Balanced_TotalPairGain(:,:,:,iX), Balanced_TotalPairLoss(:,:,:,iX), &
            Balanced_SigmaByProcess(:,:,iDiagnosticPoint), StageErr )
        IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
      END DO

      ! --- Kernel 2b-ii: table-backed general-lepton kernels (when enabled) ---
      IF ( RunLeptonTables ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#endif
        DO iX = 1, nActive
          IF ( Balanced_NeedEvaluation(iX) /= 1 .OR. Balanced_StageError(iX) /= 0 ) CYCLE
          CALL ComputeCollisionStage_LeptonicTables_Point &
            ( iX, Balanced_Enabled(:,iX), Balanced_ReuseNonMuon(iX), Balanced_ReuseMuon(iX), &
              Balanced_TMeV(iX), Balanced_MuE(iX), Balanced_MuM(iX), &
              Balanced_Dnu_0(:,iX), StageErr )
          IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
        END DO
      END IF

      ! --- Kernel 2c: direct on-the-fly leptonic kernels, COLLAPSE(3) over (iX, iE3, iE1) ---
      IF ( RunLeptonDirect ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) PRIVATE( StageErr ) &
        !$OMP FIRSTPRIVATE( nActive, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE( StageErr ) &
        !$ACC FIRSTPRIVATE( nActive, nE_G )
#endif
        DO iX = 1, nActive
          DO iE3 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( Balanced_NeedEvaluation(iX) /= 1 .OR. Balanced_StageError(iX) /= 0 ) THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
                Balanced_EnergyPairError(iE1,iE3,iX) = 0
#endif
                CYCLE
              END IF
              CALL ComputeCollisionStage_LeptonKernels_Pair &
                ( iX, iE1, iE3, Balanced_Enabled(:,iX), Balanced_ReuseNonMuon(iX), Balanced_ReuseMuon(iX), &
                  Balanced_TMeV(iX), Balanced_MuE(iX), Balanced_MuM(iX), Balanced_Dnu_0(:,iX), StageErr )
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
              Balanced_EnergyPairError(iE1,iE3,iX) = StageErr
#else
              IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
#endif
            END DO
          END DO
        END DO
      END IF

      ! --- Kernel 2d: method-2 2D muon EmAb (Prep per point + COLLAPSE(2) over (iX, iN_E)) ---
      IF ( RunMuonEmAb2D ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#endif
        DO iX = 1, nActive
          IF ( Balanced_NeedEvaluation(iX) /= 1 .OR. Balanced_StageError(iX) /= 0 ) CYCLE
          CALL ComputeCollisionStage_MuonEmAb2D_Prep_Point &
            ( iX, Balanced_EmAbECIso(2,iX), Balanced_ReuseNonMuon(iX), Balanced_D_In(iX), Balanced_PhysicalT(iX), &
              Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), Balanced_TMeV(iX), StageErr )
          IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
        END DO

#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) PRIVATE( StageErr ) &
        !$OMP FIRSTPRIVATE( nActive, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) PRIVATE( StageErr ) &
        !$ACC FIRSTPRIVATE( nActive, nE_G )
#endif
        DO iX = 1, nActive
          DO iN_E = 1, nE_G
            IF ( Balanced_NeedEvaluation(iX) /= 1 .OR. Balanced_StageError(iX) /= 0 ) THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
              Balanced_EnergyNodeError(iN_E,iX) = 0
#endif
              CYCLE
            END IF
            CALL ComputeCollisionStage_MuonEmAb2D_EnergyNode &
              ( iX, iN_E, Balanced_EmAbECIso(2,iX), Balanced_ReuseMuon(iX), Balanced_kT(iX), Balanced_TMeV(iX), &
                Balanced_MuM(iX), Balanced_MuN(iX), Balanced_MuP(iX), StageErr )
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
            Balanced_EnergyNodeError(iN_E,iX) = StageErr
#else
            IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
#endif
          END DO
        END DO
      END IF

      ! --- Kernel 2e: pure-algebra rate finalization ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr, iE1, iE3, iN_E ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, CollectProcessSources, RunLeptonDirect, RunMuonEmAb2D )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr, iE1, iE3, iN_E ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, CollectProcessSources, RunLeptonDirect, RunMuonEmAb2D )
#endif
      DO iX = 1, nActive
        IF ( Balanced_NeedEvaluation(iX) /= 1 ) CYCLE
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
        IF ( RunLeptonDirect .AND. Balanced_StageError(iX) == 0 ) THEN
          DO iE3 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( Balanced_EnergyPairError(iE1,iE3,iX) /= 0 ) THEN
                Balanced_StageError(iX) = Balanced_EnergyPairError(iE1,iE3,iX)
                EXIT
              END IF
            END DO
            IF ( Balanced_StageError(iX) /= 0 ) EXIT
          END DO
        END IF
        IF ( RunMuonEmAb2D .AND. Balanced_StageError(iX) == 0 ) THEN
          DO iN_E = 1, nE_G
            IF ( Balanced_EnergyNodeError(iN_E,iX) /= 0 ) THEN
              Balanced_StageError(iX) = Balanced_EnergyNodeError(iN_E,iX)
              EXIT
            END IF
          END DO
        END IF
#endif
        IF ( Balanced_StageError(iX) /= 0 ) THEN
          Balanced_StatusCode(iX)  = Balanced_StageError(iX)
          Balanced_StageCode(iX)      = iStage_EvalCoefficients
          Balanced_ReasonCode(iX)  = iReason_CoefficientsFailed
          Balanced_PointStatus(iX) = -1
          CYCLE
        END IF
        iDiagnosticPoint = MERGE( iX, 1, Balanced_HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, Balanced_nMuonPoints > 1 )
        CALL ComputeCollisionStage_FinalizeRates_Point &
          ( iX, Balanced_PhysicalT(iX), Balanced_BoundMuon(iX), CollectProcessSources, &
            Balanced_EmAbECIso(:,iX), Balanced_Enabled(:,iX), Balanced_NumberWeight(:,iX), &
            Balanced_Dnu_0(:,iX), Balanced_Vacancy(:,iX), Balanced_LogFermiDirac(:,iX), &
              Balanced_LogFermiDiracVacancy(:,iX), &
            Balanced_EquilibriumIsZero(:,iX), &
            Balanced_ElectronChemPot(iX), Balanced_MuonChemPot(iX), Balanced_ThermalEnergy(iX), &
            Balanced_Chi(:,iX), Balanced_Sigma(:,iX), &
            Balanced_ScatGain(:,:,:,:,iDiagnosticPoint), Balanced_ScatLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_PairGain(:,:,:,:,iDiagnosticPoint), Balanced_PairLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_FlavorGain(:,:,:,:,iMuonPoint), Balanced_FlavorLoss(:,:,:,:,iMuonPoint), &
            Balanced_TotalScatGain(:,:,:,iX), Balanced_TotalScatLoss(:,:,:,iX), &
            Balanced_TotalPairGain(:,:,:,iX), Balanced_TotalPairLoss(:,:,:,iX), &
            Balanced_TotalFlavorScatGain(:,:,:,iMuonPoint), Balanced_TotalFlavorScatLoss(:,:,:,iMuonPoint), &
            Balanced_SigmaByProcess(:,:,iDiagnosticPoint), &
            Balanced_PreserveIMDProduction(iX), Balanced_HasCombined(iX), &
            Balanced_HasAnyScat(iX), Balanced_HasAnyPair(iX), Balanced_HasAnyFlavorScat(iX), &
            Balanced_RatesReady(iX), Balanced_ActualCoefficients(iX), Balanced_ValuesReady(iX), StageErr )
        IF ( StageErr /= 0 ) THEN
          Balanced_StatusCode(iX)  = StageErr
          Balanced_StageCode(iX)      = iStage_EvalCoefficients
          Balanced_ReasonCode(iX)  = iReason_CoefficientsFailed
          Balanced_PointStatus(iX) = -1
        ELSE
          Balanced_LastCoefficientT(iX)     = Balanced_PhysicalT(iX)
          Balanced_LastCoefficientYe(iX)    = Balanced_PhysicalYe(iX)
          Balanced_LastCoefficientYm(iX)    = Balanced_PhysicalYm(iX)
          Balanced_LastCoefficientYp(iX)    = Balanced_PhysicalYe(iX) + Balanced_PhysicalYm(iX)
          Balanced_LastCoefficientMuM(iX)   = Balanced_MuM(iX)
          Balanced_LastHaveMuM(iX)          = Balanced_HaveMuM(iX)
          Balanced_HaveCoefficientState(iX) = .TRUE.
        END IF
      END DO
    END IF

    ! --- Kernel 3a: collision sources, residual, acceptance check + scalar active count ---
    CALL BalancedStage_ResidualAccept_Range &
      ( 1, nActive, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    IF ( nStillActive == 0 ) RETURN

    ! --- Kernel 3b-i: capped radiation loss + species number-moment correction ---
    CALL BalancedStage_UpdateRadiation_Range( 1, nActive, nE_G, nS, dt, Cap )

    ! --- Kernel 3b-ii: piecewise-affine lepton exchange + finite momentum balance ---
    CALL BalancedStage_UpdateLeptonMomentum_Range( 1, nActive, nE_G, nS, dt, Cap )

    ! --- Kernel 4: unified single-C2P constrained Anderson advance ---
    CALL BalancedStage_AdvanceStep_Range &
      ( 1, nActive, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
        V_Max, MaxRecoveryIterations )
  END SUBROUTINE BalancedBatch_StepIteration


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Batch &
    ( nX_B, dt, Cap, Rtol, SourceTolerance, &
      T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      InteractionsEnabled, CollectProcessSources, &
      RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, MaxWallTime )
    ! Standalone batch driver for the conserved-variable balanced Anderson solver
    ! (authoritative design sec:couplednative). Used by SandBox replay harnesses;
    ! production GPU runs call BalancedBatch_* directly in fixed-size chunks.
    INTEGER,  INTENT(in) :: nX_B
    REAL(DP), INTENT(in) :: dt, Cap, Rtol, SourceTolerance
    REAL(DP), INTENT(in) :: T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources
    LOGICAL,  INTENT(in) :: RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,  INTENT(in) :: MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: MaxWallTime

    INTEGER        :: iX, iIter, nStillActive
    INTEGER(INT64) :: StartTick, TickRate, CurTick

    IF ( .NOT. Balanced_Initialized .OR. nX_B < 1 .OR. nX_B > Balanced_nX_P ) RETURN
    CALL SYSTEM_CLOCK( StartTick, TickRate )

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    CALL BalancedBatch_InitializeAll &
      ( nX_B, dt, Cap, InteractionsEnabled, CollectProcessSources, &
        MaxUpdates, MaxRecoveryIterations )

    DO iIter = 0, MaxUpdates
      CALL BalancedBatch_StepIteration &
        ( nX_B, dt, Cap, Rtol, SourceTolerance, &
          Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
          MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, nStillActive )
      IF ( nStillActive == 0 ) EXIT

      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          CALL BalancedBatch_MarkWallExceeded( nX_B )
          EXIT
        END IF
      END IF
    END DO

    CALL BalancedBatch_FinalizeAll( nX_B, CollectProcessSources )
#else
    ! --- CPU cache-resident execution: one OpenMP loop over points calling the exact same stages ---
#if defined(THORNADO_OMP)
    !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)
#endif
    DO iX = 1, nX_B
      CALL SolveNeutrinoMatterCoupling_Balanced_Point &
        ( iX, dt, Cap, Rtol, SourceTolerance, &
          T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          InteractionsEnabled, CollectProcessSources, &
          RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
          MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, &
          MaxWallTime, StartTick, TickRate )
    END DO
#endif
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Batch


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Point &
    ( iX, dt, Cap, Rtol, SourceTolerance, &
      T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      InteractionsEnabled, CollectProcessSources, &
      RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, &
      MaxWallTime, StartTick, TickRate )
    ! Host-CPU cache-resident single-point driver calling the exact same staged
    ! routines as BalancedBatch_StepIteration. Enables thread-local point reuse
    ! (1 point/thread) across a single OpenMP loop over all spatial points
    ! with zero micro-batch barriers and minimal cache footprint.
    INTEGER,        INTENT(in) :: iX
    REAL(DP),       INTENT(in) :: dt, Cap, Rtol, SourceTolerance
    REAL(DP),       INTENT(in) :: T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,        INTENT(in) :: InteractionsEnabled, CollectProcessSources
    LOGICAL,        INTENT(in) :: RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,        INTENT(in) :: MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP),       INTENT(in) :: MaxWallTime
    INTEGER(INT64), INTENT(in) :: StartTick, TickRate

    INTEGER        :: nE_G, nS, iIter, iN_E, iDiagnosticPoint, iMuonPoint, StageErr
    INTEGER        :: nNeedEvalLoc, nStillActiveLoc
    INTEGER(INT64) :: CurTick

    IF ( .NOT. Balanced_Initialized .OR. iX < 1 .OR. iX > Balanced_nX_P ) RETURN
    IF ( Balanced_PointStatus(iX) /= 1 ) RETURN
    nE_G = Balanced_nE_G
    nS   = Balanced_nSpecies

    CALL BalancedStage_Initialize_Range &
      ( iX, iX, nE_G, nS, dt, Cap, InteractionsEnabled, CollectProcessSources, &
        MaxUpdates, MaxRecoveryIterations )

    iDiagnosticPoint = MERGE( iX, 1, Balanced_HasDiagnostics )
    iMuonPoint       = MERGE( iX, 1, Balanced_nMuonPoints > 1 )
    DO iIter = 0, MaxUpdates
      IF ( Balanced_PointStatus(iX) /= 1 ) EXIT

      CALL BalancedStage_RecoverAndDnu0_Range &
        ( iX, iX, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEvalLoc )
      IF ( Balanced_PointStatus(iX) /= 1 ) EXIT

      IF ( Balanced_NeedEvaluation(iX) == 1 ) THEN
        CALL ComputeCollisionStage_EmAbECIso_Point &
          ( iX, Balanced_D_In(iX), Balanced_PhysicalT(iX), Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), &
            Balanced_T_In(iX), Balanced_Ye_In(iX), CollectProcessSources, &
            Balanced_ReuseNonMuon(iX), Balanced_ReuseMuon(iX), &
            Balanced_EmAbECIso(:,iX), Balanced_Enabled(:,iX), Balanced_Dnu_0(:,iX), &
            Balanced_Chi(:,iX), Balanced_Sigma(:,iX), &
            Balanced_ScatGain(:,:,:,:,iDiagnosticPoint), Balanced_ScatLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_PairGain(:,:,:,:,iDiagnosticPoint), Balanced_PairLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_FlavorGain(:,:,:,:,iMuonPoint), Balanced_FlavorLoss(:,:,:,:,iMuonPoint), &
            Balanced_TotalScatGain(:,:,:,iX), Balanced_TotalScatLoss(:,:,:,iX), &
            Balanced_TotalPairGain(:,:,:,iX), Balanced_TotalPairLoss(:,:,:,iX), &
            Balanced_SigmaByProcess(:,:,iDiagnosticPoint), StageErr )
        Balanced_StageError(iX) = StageErr

        IF ( Balanced_StageError(iX) == 0 ) THEN
          CALL ComputeCollisionStage_ScatteringAndPairOpacities_Point &
            ( iX, Balanced_D_In(iX), Balanced_PhysicalT(iX), Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), &
              CollectProcessSources, Balanced_Enabled(:,iX), Balanced_NumberWeight(:,iX), &
              Balanced_Dnu_0(:,iX), Balanced_Vacancy(:,iX), Balanced_EquilibriumIsZero(:,iX), &
              Balanced_kT(iX), Balanced_Log10T(iX), &
              Balanced_HaveMuE(iX), Balanced_HaveMuNP(iX), &
              Balanced_MuE(iX), Balanced_MuN(iX), Balanced_MuP(iX), &
              Balanced_Sigma(:,iX), &
              Balanced_ScatGain(:,:,:,:,iDiagnosticPoint), Balanced_ScatLoss(:,:,:,:,iDiagnosticPoint), &
              Balanced_PairGain(:,:,:,:,iDiagnosticPoint), Balanced_PairLoss(:,:,:,:,iDiagnosticPoint), &
              Balanced_TotalScatGain(:,:,:,iX), Balanced_TotalScatLoss(:,:,:,iX), &
              Balanced_TotalPairGain(:,:,:,iX), Balanced_TotalPairLoss(:,:,:,iX), &
              Balanced_SigmaByProcess(:,:,iDiagnosticPoint), StageErr )
          IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
        END IF

        IF ( RunLeptonTables .AND. Balanced_StageError(iX) == 0 ) THEN
          CALL ComputeCollisionStage_LeptonicTables_Point &
            ( iX, Balanced_Enabled(:,iX), Balanced_ReuseNonMuon(iX), Balanced_ReuseMuon(iX), &
              Balanced_TMeV(iX), Balanced_MuE(iX), Balanced_MuM(iX), &
              Balanced_Dnu_0(:,iX), StageErr )
          IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
        END IF

        IF ( RunLeptonDirect .AND. Balanced_StageError(iX) == 0 ) THEN
          CALL ComputeCollisionStage_LeptonKernels_Point &
            ( iX, Balanced_Enabled(:,iX), Balanced_ReuseNonMuon(iX), Balanced_ReuseMuon(iX), &
              Balanced_TMeV(iX), Balanced_MuE(iX), Balanced_MuM(iX), &
              Balanced_Dnu_0(:,iX), StageErr )
          IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
        END IF

        IF ( RunMuonEmAb2D .AND. Balanced_StageError(iX) == 0 ) THEN
          CALL ComputeCollisionStage_MuonEmAb2D_Prep_Point &
            ( iX, Balanced_EmAbECIso(2,iX), Balanced_ReuseNonMuon(iX), Balanced_D_In(iX), Balanced_PhysicalT(iX), &
              Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), Balanced_TMeV(iX), StageErr )
          IF ( StageErr /= 0 ) Balanced_StageError(iX) = StageErr
          IF ( Balanced_StageError(iX) == 0 .AND. Balanced_EmAbECIso(2,iX) .AND. .NOT. Balanced_ReuseMuon(iX) ) THEN
            DO iN_E = 1, nE_G
              CALL ComputeCollisionStage_MuonEmAb2D_EnergyNode &
                ( iX, iN_E, .TRUE., .FALSE., Balanced_kT(iX), Balanced_TMeV(iX), &
                  Balanced_MuM(iX), Balanced_MuN(iX), Balanced_MuP(iX), StageErr )
              IF ( StageErr /= 0 ) THEN
                Balanced_StageError(iX) = StageErr
                EXIT
              END IF
            END DO
          END IF
        END IF

        IF ( Balanced_StageError(iX) /= 0 ) THEN
          Balanced_StatusCode(iX)  = Balanced_StageError(iX)
          Balanced_StageCode(iX)      = iStage_EvalCoefficients
          Balanced_ReasonCode(iX)  = iReason_CoefficientsFailed
          Balanced_PointStatus(iX) = -1
          EXIT
        END IF

        CALL ComputeCollisionStage_FinalizeRates_Point &
          ( iX, Balanced_PhysicalT(iX), Balanced_BoundMuon(iX), CollectProcessSources, &
            Balanced_EmAbECIso(:,iX), Balanced_Enabled(:,iX), Balanced_NumberWeight(:,iX), &
            Balanced_Dnu_0(:,iX), Balanced_Vacancy(:,iX), Balanced_LogFermiDirac(:,iX), &
              Balanced_LogFermiDiracVacancy(:,iX), &
            Balanced_EquilibriumIsZero(:,iX), &
            Balanced_ElectronChemPot(iX), Balanced_MuonChemPot(iX), Balanced_ThermalEnergy(iX), &
            Balanced_Chi(:,iX), Balanced_Sigma(:,iX), &
            Balanced_ScatGain(:,:,:,:,iDiagnosticPoint), Balanced_ScatLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_PairGain(:,:,:,:,iDiagnosticPoint), Balanced_PairLoss(:,:,:,:,iDiagnosticPoint), &
            Balanced_FlavorGain(:,:,:,:,iMuonPoint), Balanced_FlavorLoss(:,:,:,:,iMuonPoint), &
            Balanced_TotalScatGain(:,:,:,iX), Balanced_TotalScatLoss(:,:,:,iX), &
            Balanced_TotalPairGain(:,:,:,iX), Balanced_TotalPairLoss(:,:,:,iX), &
            Balanced_TotalFlavorScatGain(:,:,:,iMuonPoint), Balanced_TotalFlavorScatLoss(:,:,:,iMuonPoint), &
            Balanced_SigmaByProcess(:,:,iDiagnosticPoint), &
            Balanced_PreserveIMDProduction(iX), Balanced_HasCombined(iX), &
            Balanced_HasAnyScat(iX), Balanced_HasAnyPair(iX), Balanced_HasAnyFlavorScat(iX), &
            Balanced_RatesReady(iX), Balanced_ActualCoefficients(iX), Balanced_ValuesReady(iX), StageErr )
        IF ( StageErr /= 0 ) THEN
          Balanced_StatusCode(iX)  = StageErr
          Balanced_StageCode(iX)      = iStage_EvalCoefficients
          Balanced_ReasonCode(iX)  = iReason_CoefficientsFailed
          Balanced_PointStatus(iX) = -1
          EXIT
        END IF
        Balanced_LastCoefficientT(iX)     = Balanced_PhysicalT(iX)
        Balanced_LastCoefficientYe(iX)    = Balanced_PhysicalYe(iX)
        Balanced_LastCoefficientYm(iX)    = Balanced_PhysicalYm(iX)
        Balanced_LastCoefficientYp(iX)    = Balanced_PhysicalYe(iX) + Balanced_PhysicalYm(iX)
        Balanced_LastCoefficientMuM(iX)   = Balanced_MuM(iX)
        Balanced_LastHaveMuM(iX)          = Balanced_HaveMuM(iX)
        Balanced_HaveCoefficientState(iX) = .TRUE.
      END IF

      CALL BalancedStage_ResidualAccept_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActiveLoc )
      IF ( Balanced_PointStatus(iX) /= 1 ) EXIT

      CALL BalancedStage_UpdateRadiation_Range( iX, iX, nE_G, nS, dt, Cap )
      IF ( Balanced_PointStatus(iX) /= 1 ) EXIT
      CALL BalancedStage_UpdateLeptonMomentum_Range( iX, iX, nE_G, nS, dt, Cap )
      IF ( Balanced_PointStatus(iX) /= 1 ) EXIT

      CALL BalancedStage_AdvanceStep_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
          V_Max, MaxRecoveryIterations )
      IF ( Balanced_PointStatus(iX) /= 1 ) EXIT

      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          Balanced_StatusCode(iX)  = 7
          Balanced_StageCode(iX)      = iStage_BalancedStage
          Balanced_ReasonCode(iX)  = iReason_BudgetExhausted
          Balanced_PointStatus(iX) = -1
          EXIT
        END IF
      END IF
    END DO

    CALL BalancedStage_Finalize_Point( iX, nE_G, nS, CollectProcessSources )
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Point


  SUBROUTINE BalancedStage_Initialize_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Kernel 0 (host launcher): initialize point arrays, build reaction-group topology,
    ! recover incoming radiation via original Anderson C2P, tally entry cone limiting
    ! separately, and compute signed defects for iX = iX_Start..iX_End.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    INTEGER :: iX, nES, iES, iS, iS2, iFamily, RecIters, Error, FailureNode
    INTEGER :: gA, gB, gKeep, gDrop, iGroup, GroupMap(nMaxSpecies)
    LOGICAL :: ExchFromRec, BypassFlag, SpeciesActive(nMaxSpecies)
    LOGICAL :: HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( nES, iES, iS, iS2, iFamily, RecIters, Error, FailureNode, &
    !$OMP          gA, gB, gKeep, gDrop, iGroup, GroupMap, ExchFromRec, BypassFlag, &
    !$OMP          SpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, InteractionsEnabled, &
    !$OMP               CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( nES, iES, iS, iS2, iFamily, RecIters, Error, FailureNode, &
    !$ACC          gA, gB, gKeep, gDrop, iGroup, GroupMap, ExchFromRec, BypassFlag, &
    !$ACC          SpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, InteractionsEnabled, &
    !$ACC               CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
#endif
    DO iX = iX_Start, iX_End
      IF ( Balanced_PointStatus(iX) /= 1 ) CYCLE

      Balanced_StatusCode(iX)                      = 1
      Balanced_StageCode(iX)                          = iStage_BalancedStage
      Balanced_ReasonCode(iX)                      = iReason_WorkspaceNotReady
      Balanced_IterCount(iX)                       = 0
      Balanced_WorkCounts(:,iX)                    = 0
      Balanced_PhysicalT(iX)                       = Balanced_T_In(iX)
      Balanced_PhysicalYe(iX)                      = Balanced_Ye_In(iX)
      Balanced_PhysicalYm(iX)                      = Balanced_Ym_In(iX)
      Balanced_PhysicalE(iX)                       = Balanced_E_In(iX)
      Balanced_PhysicalV(:,iX)                     = Balanced_V_In(:,iX)
      Balanced_GuessT(iX)                       = Balanced_T_In(iX)
      Balanced_MatterTransfer(:,iX)                = Zero
      Balanced_LimitingMoments(:,iX)               = Zero
      Balanced_CandidateLimitingMoments(:,iX)      = Zero
      Balanced_InitialRadiationNorm(:,iX)          = Zero
      Balanced_FirstRadiationScale(:,iX)           = Zero
      Balanced_FamilySource(:,iX)                  = Zero
      Balanced_SpeciesScale(:,iX)                  = Zero
      Balanced_RadiationNorm(:,:,iX)               = Zero
      Balanced_RadiationTest(:,:,iX)               = 0
      Balanced_ConservationResidual(:,iX)          = Zero
      Balanced_ConservationScale(:,iX)             = Zero
      Balanced_ConservationTest(:,iX)              = 0
      Balanced_SourceResidual(:,iX)                = Zero
      Balanced_SourceScale(:,iX)                   = Zero
      Balanced_SourceTest(:,iX)                    = 0
      IF ( Balanced_HasDiagnostics ) Balanced_SourceByProcess(:,:,iX) = Zero

      nES = nE_G * nSpecies
      IF ( .NOT. Balanced_Initialized .OR. iX < 1 .OR. iX > Balanced_nX_P ) THEN
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( Balanced_nE_G /= nE_G .OR. Balanced_nSpecies /= nSpecies .OR. Balanced_nES /= nES ) THEN
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( CollectProcessSources .AND. .NOT. Balanced_HasDiagnostics ) THEN
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( dt < Zero .OR. MaxUpdates < 0 ) THEN
        Balanced_ReasonCode(iX)  = iReason_InvalidInput
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      ! Build connected species reaction-group topology for this point's process mask.
      HasScat    = ( Balanced_Enabled(iProc_NNS,iX) .OR. Balanced_Enabled(iProc_NES,iX) &
                     .OR. Balanced_Enabled(iProc_NMS,iX) ) .AND. ( nE_G > 1 )
      HasPair    = Balanced_Enabled(iProc_Pair,iX) .OR. Balanced_Enabled(iProc_NuPair,iX) &
                   .OR. Balanced_Enabled(iProc_Brem,iX)
      HasLFE_LFC = Balanced_Enabled(iProc_LFE,iX) .OR. Balanced_Enabled(iProc_LFC,iX)
      HasIMD     = Balanced_Enabled(iProc_IMD,iX)
      HasFlavor  = HasLFE_LFC .OR. HasIMD

      SpeciesActive             = .FALSE.
      Balanced_SpeciesGroup(:,iX) = 0
      DO iS = 1, nSpecies
        Balanced_SpeciesGroup(iS,iX) = iS
        IF ( HasScat .OR. HasPair ) SpeciesActive(iS) = .TRUE.
      END DO

      IF ( HasPair ) THEN
        DO iFamily = 1, nSpecies / 2
          gA = Balanced_SpeciesGroup(2*iFamily - 1, iX)
          gB = Balanced_SpeciesGroup(2*iFamily, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( Balanced_SpeciesGroup(iS2,iX) == gDrop ) Balanced_SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasLFE_LFC .AND. nSpecies >= 4 ) THEN
        SpeciesActive(1:4) = .TRUE.
        DO iS = 1, 2
          gA = Balanced_SpeciesGroup(iS, iX)
          gB = Balanced_SpeciesGroup(iS + 2, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( Balanced_SpeciesGroup(iS2,iX) == gDrop ) Balanced_SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasIMD .AND. nSpecies >= 4 ) THEN
        SpeciesActive(1:4) = .TRUE.
        DO iS = 1, 2
          gA = Balanced_SpeciesGroup(iS, iX)
          gB = Balanced_SpeciesGroup(5 - iS, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( Balanced_SpeciesGroup(iS2,iX) == gDrop ) Balanced_SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      GroupMap                         = 0
      Balanced_nGroups(iX)             = 0
      Balanced_GroupSpeciesCount(:,iX) = 0
      Balanced_GroupSpecies(:,:,iX)    = 0
      Balanced_GroupHasPair(:,iX)      = .FALSE.
      Balanced_GroupHasFlavor(:,iX)    = .FALSE.
      DO iS = 1, nSpecies
        IF ( .NOT. SpeciesActive(iS) ) THEN
          Balanced_SpeciesGroup(iS,iX) = 0
          CYCLE
        END IF
        gA = Balanced_SpeciesGroup(iS,iX)
        IF ( GroupMap(gA) == 0 ) THEN
          Balanced_nGroups(iX) = Balanced_nGroups(iX) + 1
          GroupMap(gA)         = Balanced_nGroups(iX)
        END IF
        iGroup                                                    = GroupMap(gA)
        Balanced_SpeciesGroup(iS,iX)                              = iGroup
        Balanced_GroupSpeciesCount(iGroup,iX)                     = Balanced_GroupSpeciesCount(iGroup,iX) + 1
        Balanced_GroupSpecies(Balanced_GroupSpeciesCount(iGroup,iX), iGroup, iX) = iS
        IF ( HasPair )                 Balanced_GroupHasPair(iGroup,iX)   = .TRUE.
        IF ( iS <= 4 .AND. HasFlavor ) Balanced_GroupHasFlavor(iGroup,iX) = .TRUE.
        IF ( iS <= 4 .AND. HasIMD )    Balanced_GroupHasPair(iGroup,iX)   = .TRUE.
      END DO

      Balanced_ConservedChange(:,:,iX)        = Zero
      Balanced_LimitedConservedOut(:,:,iX)    = Zero
      Balanced_PrimitiveChange(:,:,iX)        = Zero
      Balanced_State(:,iX)                    = Zero
      Balanced_MapValue(:,iX)                 = Zero
      Balanced_MapChange(:,iX)                = Zero
      Balanced_AndersonAlpha(:,iX)            = Zero
      Balanced_EquilibriumIsZero(:,iX)           = .FALSE.
      IF ( CollectProcessSources ) Balanced_SpectralSourceByProcess(:,:,:,iX) = Zero

      Balanced_nHistoryPoint(iX)              = 0
      Balanced_InitialEvaluation(iX)          = .TRUE.
      Balanced_HasGuessT(iX)               = .FALSE.
      Balanced_HaveCoefficientState(iX)       = .FALSE.
      Balanced_LastHaveMuM(iX)                = .FALSE.
      Balanced_ReuseNonMuon(iX)               = .FALSE.
      Balanced_ReuseMuon(iX)                  = .FALSE.
      Balanced_LastCoefficientT(iX)           = Zero
      Balanced_LastCoefficientYe(iX)          = Zero
      Balanced_LastCoefficientYm(iX)          = Zero
      Balanced_LastCoefficientYp(iX)          = Zero
      Balanced_LastCoefficientMuM(iX)         = Zero
      Balanced_AcceptReady(iX)                = .FALSE.
      Balanced_ValuesReady(iX)                = .FALSE.
      Balanced_Dnu_0_Ready(iX)                = .FALSE.
      Balanced_RatesReady(iX)                 = .FALSE.
      Balanced_ActualCoefficients(iX)         = .FALSE.
      Balanced_PreserveIMDProduction(iX)      = .FALSE.
      Balanced_HasCombined(iX)                = .FALSE.
      Balanced_HasAnyScat(iX)                 = .FALSE.
      Balanced_HasAnyPair(iX)                 = .FALSE.
      Balanced_HasAnyFlavorScat(iX)           = .FALSE.
      Balanced_HaveMuE(iX)                    = .FALSE.
      Balanced_HaveMuM(iX)                    = .FALSE.
      Balanced_HaveMuNP(iX)                   = .FALSE.
      Balanced_MuE(iX)                        = Zero
      Balanced_MuM(iX)                        = Zero
      Balanced_MuN(iX)                        = Zero
      Balanced_MuP(iX)                        = Zero
      Balanced_MuonPairCapacity(iX)                = Zero
      Balanced_ElectronChemPot(iX)            = Zero
      Balanced_MuonChemPot(iX)                = Zero
      Balanced_ThermalEnergy(iX)              = Zero
      Balanced_OutMuonPairCapacity(iX)             = Zero
      Balanced_MuonDestruction(:,iX)          = Zero
      Balanced_ConservedSource(:,iX)          = Zero
      Balanced_SourceInventory(:,iX)          = Zero
      Balanced_ResidualConservation(:,iX)     = Zero
      Balanced_ResidualTauConservation(iX)    = Zero
      Balanced_ResidualMatterSource(:,iX)     = Zero
      Balanced_ResidualConservationInventory(:,iX) = Zero
      Balanced_ResidualMatterSourceInventory(:,iX) = Zero

      IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
        Balanced_Dnu(:,iX)          = Balanced_PrimitiveEstimate(1,:,iX)
        Balanced_Inu(:,:,iX)        = Balanced_PrimitiveEstimate(2:4,:,iX)
        Balanced_DnuDeparture(:,iX) = Zero
        Balanced_StatusCode(iX)     = 0
        Balanced_StageCode(iX)         = iStage_BalancedStage
        Balanced_ReasonCode(iX)     = iReason_InteractionsDisabled
        Balanced_PointStatus(iX)    = 2
        CYCLE
      END IF

      ! Reuse Balanced_Source(:,:,iX) as temporary incoming exchange-defect buffer during Kernel 0.
      CALL InitializeIncomingRadiation &
        ( nES, Balanced_ConservedIn(:,:,iX), Balanced_PrimitiveEstimate(:,:,iX), Balanced_V_In(:,iX), Cap, &
          InteractionsEnabled, MaxRecoveryIterations, &
          Balanced_IncomingPrimitive(:,:,iX), Balanced_IncomingConservedDefect(:,:,iX), Balanced_Source(:,:,iX), &
          Balanced_LimitedConservedOut(:,:,iX), RecIters, ExchFromRec, BypassFlag, Error, FailureNode )
      IF ( Error /= 0 ) THEN
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_IncomingRecovery
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      Balanced_WorkCounts(iWork_RecoverySteps,iX) = RecIters

      ! sec:limitedincoming: tally entry limiting separately; never transfer to matter.
      DO iES = 1, nES
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        Balanced_LimitingMoments(iFamily,iX) = Balanced_LimitingMoments(iFamily,iX) &
          + Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * Balanced_LimitedConservedOut(1,iES,iX)
        Balanced_LimitingMoments(4:7,iX) = Balanced_LimitingMoments(4:7,iX) &
          + Balanced_EnergyWeight(iES,iX) * Balanced_Source(:,iES,iX)
      END DO
      Balanced_IncomingConserved(:,:,iX)         = Balanced_ConservedIn(:,:,iX) + Balanced_LimitedConservedOut(:,:,iX)
      Balanced_PrimitiveBefore(:,:,iX)           = Balanced_IncomingPrimitive(:,:,iX)
      Balanced_PrimitiveAfter(:,:,iX)            = Balanced_IncomingPrimitive(:,:,iX)
      Balanced_CandidateLimitedConserved(:,:,iX) = Zero

      ! InitializeIncomingRadiation already evaluated Forward - (ConservedIn + LimitedConservedOut)
      ! in Balanced_IncomingConservedDefect(:,:,iX) with a single Minerbo closure pass.
      Balanced_PrimitiveChange(1,:,iX) = -Balanced_IncomingConservedDefect(1,:,iX)
      Balanced_MatterTransfer(3,iX)    = -DOT_PRODUCT( Balanced_EnergyWeight(:,iX), Balanced_IncomingConservedDefect(1,:,iX) )
      Balanced_PhysicalE(iX)           = Balanced_E_In(iX) - Balanced_MatterTransfer(3,iX)
    END DO
  END SUBROUTINE BalancedStage_Initialize_Range


  SUBROUTINE BalancedStage_RecoverAndDnu0_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval )
    ! Kernel 1 (host launcher): recover primitive state when needed, check (T, Ye, Ym)
    ! cache and coefficient budget, evaluate EOS T(E), chemical potentials, and discrete Dnu_0.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    INTEGER,  INTENT(out) :: nNeedEval

    INTEGER :: iX, RecIters, Error, EvalOp, EvalReason
    LOGICAL :: NeedTempInversion, NeedEq, NeedRates, NeedRatesOut
    REAL(DP) :: TempGuess

    nNeedEval = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( RecIters, Error, EvalOp, EvalReason, NeedTempInversion, NeedEq, NeedRates, NeedRatesOut, TempGuess ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
    !$OMP               Yp_Min, Yp_Max, V_Max, MaxCoefficientEvaluations, MaxRecoveryIterations ) &
    !$OMP REDUCTION( +: nNeedEval )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( RecIters, Error, EvalOp, EvalReason, NeedTempInversion, NeedEq, NeedRates, NeedRatesOut, TempGuess ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
    !$ACC               Yp_Min, Yp_Max, V_Max, MaxCoefficientEvaluations, MaxRecoveryIterations ) &
    !$ACC REDUCTION( +: nNeedEval )
#endif
    DO iX = iX_Start, iX_End
      IF ( Balanced_PointStatus(iX) /= 1 ) THEN
        Balanced_NeedEvaluation(iX) = 0
        CYCLE
      END IF

      Balanced_NeedEvaluation(iX) = 0
      Balanced_StageError(iX)     = 0

      NeedTempInversion = .FALSE.
      TempGuess         = Balanced_PhysicalT(iX)
      IF ( Balanced_InitialEvaluation(iX) ) THEN
        Balanced_ConservedChange(:,:,iX) = Zero
        NeedTempInversion                = ( Balanced_PhysicalE(iX) /= Balanced_E_In(iX) )
      ELSE IF ( .NOT. Balanced_HasGuessT(iX) ) THEN
        CALL RecoverPrimitiveState &
          ( iX, nE_G, nSpecies, Cap, Balanced_D_In(iX), Balanced_Ye_In(iX), Balanced_Ym_In(iX), &
            Balanced_E_In(iX), Balanced_V_In(:,iX), &
            Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, .FALSE., &
            Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), Balanced_PhysicalV(:,iX), &
            Balanced_PhysicalE(iX), Balanced_MatterTransfer(:,iX), Balanced_CandidateLimitingMoments(:,iX), RecIters, Error )
        IF ( Error /= 0 ) THEN
          Balanced_StatusCode(iX)  = Error
          Balanced_StageCode(iX)   = iStage_BalancedStage
          Balanced_ReasonCode(iX)  = iReason_PrimitiveRecovery
          Balanced_PointStatus(iX) = -1
          CYCLE
        END IF
        NeedTempInversion = .TRUE.
      ELSE
        Balanced_PhysicalT(iX) = Balanced_GuessT(iX)
      END IF

      ! Single temperature inversion site for Kernel 1 (shared by initial energy-defect
      ! adjustment and non-guess primitive recovery).
      IF ( NeedTempInversion ) THEN
        CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
          ( Balanced_D_In(iX), Balanced_PhysicalE(iX), Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), &
            Balanced_PhysicalT(iX), TempGuess, Error )
        IF ( Error /= 0 ) THEN
          Balanced_StatusCode(iX)  = Error
          Balanced_StageCode(iX)   = MERGE( iStage_EOSRecovery, iStage_BalancedStage, Balanced_InitialEvaluation(iX) )
          Balanced_ReasonCode(iX)  = MERGE( iReason_EOSRecovery, iReason_PrimitiveRecovery, Balanced_InitialEvaluation(iX) )
          Balanced_PointStatus(iX) = -1
          CYCLE
        END IF
        IF ( .NOT. Balanced_InitialEvaluation(iX) ) THEN
          Balanced_State(Balanced_MomentumOffset+1:Balanced_nVariables, iX) = Balanced_MatterTransfer(4:6, iX)
        END IF
      END IF

      NeedEq    = .TRUE.
      NeedRates = .TRUE.
      IF ( Balanced_HaveCoefficientState(iX) ) THEN
        IF ( Balanced_PhysicalT(iX) == Balanced_LastCoefficientT(iX) &
             .AND. Balanced_PhysicalYe(iX) == Balanced_LastCoefficientYe(iX) &
             .AND. Balanced_PhysicalYm(iX) == Balanced_LastCoefficientYm(iX) ) THEN
          NeedEq    = .FALSE.
          NeedRates = .FALSE.
        END IF
      END IF

      IF ( NeedRates .AND. Balanced_WorkCounts(iWork_CoefficientEvaluations,iX) >= MaxCoefficientEvaluations ) THEN
        Balanced_StatusCode(iX)  = 7
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_BudgetExhausted
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      CALL ComputeCollisionStage_EOSAndDnu0_Point &
        ( iX, Balanced_D_In(iX), Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), Balanced_PhysicalV(:,iX), &
          Cap, NeedEq, NeedRates, Balanced_BoundMuon(iX), &
          Balanced_ActiveMatter(1,iX), Balanced_ActiveMatter(2,iX), &
          Balanced_EmAbECIso(:,iX), Balanced_Enabled(:,iX), &
          Balanced_HaveCoefficientState(iX), Balanced_LastCoefficientT(iX), Balanced_LastCoefficientYe(iX), &
          Balanced_LastCoefficientYm(iX), &
          Balanced_LastCoefficientYp(iX), Balanced_LastCoefficientMuM(iX), Balanced_LastHaveMuM(iX), &
          Balanced_PhysicalT(iX), Balanced_HaveMuE(iX), Balanced_HaveMuM(iX), Balanced_HaveMuNP(iX), &
          Balanced_MuE(iX), Balanced_MuM(iX), Balanced_MuN(iX), Balanced_MuP(iX), Balanced_MuonPairCapacity(iX), &
          Balanced_kT(iX), Balanced_TMeV(iX), Balanced_Log10T(iX), &
          Balanced_ElectronChemPot(iX), Balanced_MuonChemPot(iX), Balanced_ThermalEnergy(iX), Balanced_OutMuonPairCapacity(iX), &
          Balanced_Dnu_0(:,iX), Balanced_Vacancy(:,iX), Balanced_LogFermiDirac(:,iX), Balanced_LogFermiDiracVacancy(:,iX), &
          Balanced_EquilibriumIsZero(:,iX), &
          Balanced_ValuesReady(iX), Balanced_Dnu_0_Ready(iX), Balanced_RatesReady(iX), Balanced_ActualCoefficients(iX), &
          Balanced_WorkCounts(iWork_TargetEvaluations,iX), Balanced_WorkCounts(iWork_CoefficientEvaluations,iX), &
          NeedRatesOut, Balanced_ReuseNonMuon(iX), Balanced_ReuseMuon(iX), Error, EvalOp, EvalReason )
      Balanced_WorkCounts(iWork_CoefficientCalls,iX) = Balanced_WorkCounts(iWork_CoefficientCalls,iX) + 1
      IF ( Error /= 0 ) THEN
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = EvalOp
        Balanced_ReasonCode(iX)  = EvalReason
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      Balanced_HasGuessT(iX) = .FALSE.
      IF ( NeedRatesOut ) THEN
        Balanced_NeedEvaluation(iX) = 1
        nNeedEval                   = nNeedEval + 1
      ELSE
        Balanced_LastCoefficientT(iX)     = Balanced_PhysicalT(iX)
        Balanced_LastCoefficientYe(iX)    = Balanced_PhysicalYe(iX)
        Balanced_LastCoefficientYm(iX)    = Balanced_PhysicalYm(iX)
        Balanced_LastCoefficientYp(iX)    = Balanced_PhysicalYe(iX) + Balanced_PhysicalYm(iX)
        Balanced_HaveCoefficientState(iX) = .TRUE.
      END IF
    END DO
  END SUBROUTINE BalancedStage_RecoverAndDnu0_Range


  SUBROUTINE BalancedStage_ResidualAccept_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    ! Kernel 3a (host launcher): assemble actual native R, H, G, physical inventories,
    ! run acceptance test and lazy C2P forward-map check, and count remaining active points.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates
    REAL(DP), INTENT(in)  :: dt, Cap, Rtol, SourceTolerance
    INTEGER,  INTENT(out) :: nStillActive

    INTEGER  :: iX, iES, iS, iComponent, nES, iMuonPoint, iFirst, iLast, Error
    LOGICAL  :: ResidualAccepted, HasBetaChg, C2PPass
    REAL(DP) :: CompOut(2), CompIn(2), Beta(3), BetaChg(3)
    REAL(DP) :: AlphaVal, ExchInc(4), FrameRem(4), IntChg(6), IntFrame(4)
    REAL(DP) :: MovingSrc(6), NumFrameInv, EnergyInv, MomInv(3), FrameInv(4)
    REAL(DP) :: LeptonRes(3), LeptonInv(3), ExchInv(4)
    REAL(DP) :: RecChg(4), MaxDiff(4), SumSq(4), NormVal, Term
    REAL(DP) :: PressureChangeLoc(3,3), PressureRefLoc(3,3)

    nStillActive = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iES, iS, iComponent, nES, iMuonPoint, iFirst, iLast, Error, &
    !$OMP          ResidualAccepted, HasBetaChg, C2PPass, CompOut, CompIn, Beta, BetaChg, &
    !$OMP          AlphaVal, ExchInc, FrameRem, IntChg, IntFrame, MovingSrc, NumFrameInv, &
    !$OMP          EnergyInv, MomInv, FrameInv, LeptonRes, LeptonInv, ExchInv, &
    !$OMP          RecChg, MaxDiff, SumSq, NormVal, Term, PressureChangeLoc, PressureRefLoc ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, Rtol, SourceTolerance, MaxUpdates ) &
    !$OMP REDUCTION( +: nStillActive )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iES, iS, iComponent, nES, iMuonPoint, iFirst, iLast, Error, &
    !$ACC          ResidualAccepted, HasBetaChg, C2PPass, CompOut, CompIn, Beta, BetaChg, &
    !$ACC          AlphaVal, ExchInc, FrameRem, IntChg, IntFrame, MovingSrc, NumFrameInv, &
    !$ACC          EnergyInv, MomInv, FrameInv, LeptonRes, LeptonInv, ExchInv, &
    !$ACC          RecChg, MaxDiff, SumSq, NormVal, Term, PressureChangeLoc, PressureRefLoc ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, Rtol, SourceTolerance, MaxUpdates ) &
    !$ACC REDUCTION( +: nStillActive )
#endif
    DO iX = iX_Start, iX_End
      IF ( Balanced_PointStatus(iX) /= 1 ) CYCLE

      nES        = nE_G * nSpecies
      iMuonPoint = MERGE( iX, 1, Balanced_nMuonPoints > 1 )
      Beta       = Balanced_PhysicalV(:,iX)
      BetaChg    = -Balanced_MatterTransfer(4:6,iX)

      DO iES = 1, nES
        Balanced_Dnu(iES,iX)           = Balanced_PrimitiveAfter(1,iES,iX)
        Balanced_Inu(:,iES,iX)         = Balanced_PrimitiveAfter(2:4,iES,iX)
        Balanced_ActiveVacancy(iES,iX) = One - Balanced_Dnu(iES,iX)
        Balanced_DnuDeparture(iES,iX)  = ( Balanced_IncomingPrimitive(1,iES,iX) - Balanced_Dnu_0(iES,iX) ) &
          + Balanced_PrimitiveChange(1,iES,iX) + ( Balanced_PrimitiveAfter(1,iES,iX) - Balanced_PrimitiveBefore(1,iES,iX) )

        IF ( Balanced_PrimitiveBefore(1,iES,iX) == Zero ) THEN
          Balanced_DnuDeparture(iES,iX) = -Balanced_Dnu_0(iES,iX)
        END IF
        IF ( Balanced_PrimitiveBefore(1,iES,iX) <= Cap ) CYCLE
        Balanced_DnuDeparture(iES,iX) = Cap - Balanced_Dnu_0(iES,iX)
      END DO

      Balanced_MuonDestruction(:,iX) = Zero
      CALL ComputeCollisionSources &
        ( nE_G, nSpecies, Balanced_Enabled(:,iX), Balanced_NumberWeight(:,iX), Balanced_EnergyWeight(:,iX), &
          Balanced_Dnu_0(:,iX), Balanced_Vacancy(:,iX), Balanced_DnuDeparture(:,iX), Balanced_Inu(:,:,iX), &
          Balanced_Dnu(:,iX), Balanced_ActiveVacancy(:,iX), &
          Balanced_Chi(:,iX), Balanced_Sigma(:,iX), &
          Balanced_TotalScatGain(:,:,:,iX), Balanced_TotalScatLoss(:,:,:,iX), &
          Balanced_TotalPairGain(:,:,:,iX), Balanced_TotalPairLoss(:,:,:,iX), &
          Balanced_TotalFlavorScatGain(:,:,:,iMuonPoint), Balanced_TotalFlavorScatLoss(:,:,:,iMuonPoint), &
          Balanced_FlavorGain(:,:,:,:,iMuonPoint), Balanced_FlavorLoss(:,:,:,:,iMuonPoint), &
          Balanced_PreserveIMDProduction(iX), Balanced_HasAnyScat(iX), Balanced_HasAnyPair(iX), &
          Balanced_HasAnyFlavorScat(iX), Balanced_ActiveMatter(2,iX), &
          Balanced_Dnu_0_Coefficient(:,:,iMuonPoint), Balanced_CoefficientCorrection(:,:,iMuonPoint), &
          Balanced_NodeNumberWeight(:,iX), Balanced_NodeDirection(:,iX), Balanced_InSterbenz(:,iX), &
          Balanced_Source(1,:,iX), Balanced_Source(2:4,:,iX), Balanced_FamilySource(:,iX), &
          Balanced_Production(:,iX), Balanced_Relaxation(:,iX), Balanced_AngularDamping(:,iX), &
          Balanced_SourceInventory(:,iX), Balanced_ConservedSource(:,iX), Balanced_MuonDestruction(:,iX), Error )
      Balanced_WorkCounts(iWork_SourceEvaluations,iX) = Balanced_WorkCounts(iWork_SourceEvaluations,iX) + 1
      IF ( Error /= 0 ) THEN
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_InitialResidual
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      Balanced_RadiationResidual(:,:,iX) = Balanced_ConservedChange(:,:,iX) - dt * Balanced_Source(:,:,iX)
      Balanced_Damping(1,:,iX)           = One + dt * Balanced_Relaxation(:,iX)
      DO iComponent = 2, 4
        Balanced_Damping(iComponent,:,iX) = One + dt * Balanced_AngularDamping(:,iX)
      END DO

      IntChg                                       = Zero
      IntFrame                                     = Zero
      Balanced_ResidualConservationInventory(1,iX) = ABS( Balanced_MatterTransfer(1,iX) )
      Balanced_ResidualConservationInventory(2,iX) = ABS( Balanced_MatterTransfer(2,iX) )
      Balanced_ResidualConservationInventory(3,iX) = Zero
      Balanced_ResidualConservationInventory(4:7,iX) = ABS( Balanced_MatterTransfer(3:6,iX) )
      Balanced_ResidualMatterSourceInventory(:,iX) = Balanced_ResidualConservationInventory(:,iX)
      Balanced_ResidualTauConservation(iX)         = Zero

      DO iES = 1, nES
        AlphaVal = DOT_PRODUCT( Beta, Balanced_PrimitiveChange(2:4,iES,iX) ) &
                 + DOT_PRODUCT( BetaChg, Balanced_IncomingPrimitive(2:4,iES,iX) )

        ExchInc(1)   = Balanced_ConservedChange(1,iES,iX) + AlphaVal - Balanced_IncomingConservedDefect(1,iES,iX)
        ExchInc(2:4) = Balanced_ConservedChange(2:4,iES,iX) + Beta * Balanced_PrimitiveChange(1,iES,iX) &
          + BetaChg * Balanced_IncomingPrimitive(1,iES,iX) - Balanced_IncomingConservedDefect(2:4,iES,iX)

        FrameRem(1) = DOT_PRODUCT( BetaChg, Balanced_IncomingPrimitive(2:4,iES,iX) ) &
          + DOT_PRODUCT( Beta, Balanced_PrimitiveChange(2:4,iES,iX) - Balanced_ConservedChange(2:4,iES,iX) ) &
          - Balanced_IncomingConservedDefect(1,iES,iX)
        FrameRem(2:4) = BetaChg * Balanced_IncomingPrimitive(1,iES,iX) &
          + Beta * ( Balanced_PrimitiveChange(1,iES,iX) - Balanced_ConservedChange(1,iES,iX) ) &
          - Balanced_IncomingConservedDefect(2:4,iES,iX)

        IntChg(3:6) = IntChg(3:6) + Balanced_EnergyWeight(iES,iX) * ExchInc
        IntFrame    = IntFrame    + Balanced_EnergyWeight(iES,iX) * FrameRem

        NumFrameInv = DOT_PRODUCT( ABS( Beta ), ABS( Balanced_PrimitiveChange(2:4,iES,iX) ) ) &
          + DOT_PRODUCT( ABS( BetaChg ), ABS( Balanced_IncomingPrimitive(2:4,iES,iX) ) )
        EnergyInv = ABS( Balanced_ConservedChange(1,iES,iX) ) + NumFrameInv &
          + ABS( Balanced_IncomingConservedDefect(1,iES,iX) )
        MomInv = ABS( Balanced_ConservedChange(2:4,iES,iX) ) + ABS( Beta ) * ABS( Balanced_PrimitiveChange(1,iES,iX) ) &
          + ABS( BetaChg ) * ABS( Balanced_IncomingPrimitive(1,iES,iX) ) &
          + ABS( Balanced_IncomingConservedDefect(2:4,iES,iX) )
        ExchInv(1)   = EnergyInv
        ExchInv(2:4) = MomInv
        Balanced_ResidualConservationInventory(4:7,iX) = Balanced_ResidualConservationInventory(4:7,iX) &
          + Balanced_EnergyWeight(iES,iX) * ExchInv

        FrameInv(1) = DOT_PRODUCT( ABS( BetaChg ), ABS( Balanced_IncomingPrimitive(2:4,iES,iX) ) ) &
          + DOT_PRODUCT( ABS( Beta ), ABS( Balanced_PrimitiveChange(2:4,iES,iX) ) ) &
          + DOT_PRODUCT( ABS( Beta ), ABS( Balanced_ConservedChange(2:4,iES,iX) ) ) &
          + ABS( Balanced_IncomingConservedDefect(1,iES,iX) )
        FrameInv(2:4) = ABS( BetaChg ) * ABS( Balanced_IncomingPrimitive(1,iES,iX) ) &
          + ABS( Beta ) * ( ABS( Balanced_PrimitiveChange(1,iES,iX) ) + ABS( Balanced_ConservedChange(1,iES,iX) ) ) &
          + ABS( Balanced_IncomingConservedDefect(2:4,iES,iX) )
        Balanced_ResidualMatterSourceInventory(4:7,iX) = Balanced_ResidualMatterSourceInventory(4:7,iX) &
          + Balanced_EnergyWeight(iES,iX) * FrameInv
      END DO

      Balanced_ResidualConservation(:,iX) = Balanced_MatterTransfer(:,iX) - IntChg
      CALL ComputeLeptonConservation( nE_G, nSpecies, Balanced_NumberWeight(:,iX), Balanced_State(:,iX), LeptonRes, LeptonInv )
      Balanced_ResidualConservation(1:2,iX)          = LeptonRes(1:2)
      Balanced_ResidualTauConservation(iX)           = LeptonRes(3)
      Balanced_ResidualConservationInventory(1:3,iX) = LeptonInv

      MovingSrc(1:2) = Balanced_FamilySource(1:2,iX)
      MovingSrc(3)   = Balanced_ConservedSource(4,iX) + DOT_PRODUCT( Beta, Balanced_ConservedSource(5:7,iX) )
      MovingSrc(4:6) = Balanced_ConservedSource(5:7,iX) + Beta * Balanced_ConservedSource(4,iX)

      Balanced_ResidualMatterSource(:,iX)   = Balanced_MatterTransfer(:,iX) - dt * MovingSrc
      Balanced_ResidualMatterSource(3:6,iX) = Balanced_ResidualMatterSource(3:6,iX) - IntFrame

      Balanced_ResidualMatterSourceInventory(1:3,iX) = Balanced_ResidualMatterSourceInventory(1:3,iX) &
        + dt * Balanced_SourceInventory(1:3,iX)
      Balanced_ResidualMatterSourceInventory(4,iX)   = Balanced_ResidualMatterSourceInventory(4,iX) &
        + dt * ( Balanced_SourceInventory(4,iX) + DOT_PRODUCT( ABS( Beta ), Balanced_SourceInventory(5:7,iX) ) )
      Balanced_ResidualMatterSourceInventory(5:7,iX) = Balanced_ResidualMatterSourceInventory(5:7,iX) &
        + dt * ( Balanced_SourceInventory(5:7,iX) + ABS( Beta ) * Balanced_SourceInventory(4,iX) )

      IF ( .NOT. Balanced_AcceptReady(iX) ) THEN
        CALL ComputeInitialRadiationNorm &
          ( nE_G, nSpecies, Balanced_NumberWeight(:,iX), Balanced_RadiationResidual(:,:,iX), &
            Balanced_Damping(:,:,iX), Balanced_InitialRadiationNorm(:,iX), Error )
        IF ( Error /= 0 ) THEN
          Balanced_StatusCode(iX)  = Error
          Balanced_StageCode(iX)      = iStage_BalancedStage
          Balanced_ReasonCode(iX)  = iReason_InitialAccept
          Balanced_PointStatus(iX) = -1
          CYCLE
        END IF
        Balanced_AcceptReady(iX) = .TRUE.
      END IF

      CompOut(1) = Balanced_PhysicalYe(iX)
      CompOut(2) = Balanced_PhysicalYm(iX)
      CompIn(1)  = Balanced_Ye_In(iX)
      CompIn(2)  = Balanced_Ym_In(iX)
      CALL CheckAcceptance_TwoMoment_OrderV &
        ( nE_G, nSpecies, Cap, Balanced_NumberWeight(:,iX), Balanced_EnergyWeight(:,iX), &
          Balanced_InitialRadiationNorm(:,iX), &
          Balanced_Dnu(:,iX), Balanced_Inu(:,:,iX), Balanced_PhysicalV(:,iX), CompOut, CompIn, &
          Balanced_ActiveMatter(1:2,iX), Balanced_RadiationResidual(:,:,iX), &
          Balanced_ResidualConservation(:,iX), Balanced_ResidualTauConservation(iX), Balanced_ResidualMatterSource(:,iX), &
          Balanced_ResidualConservationInventory(:,iX), Balanced_ResidualMatterSourceInventory(:,iX), Balanced_Damping(:,:,iX), &
          Rtol, SourceTolerance, ResidualAccepted, &
          Balanced_RadiationTest(:,:,iX), Balanced_ConservationTest(:,iX), Balanced_SourceTest(:,iX), &
          Balanced_RadiationNorm(:,:,iX), Balanced_SpeciesScale(:,iX), &
          Balanced_ConservationResidual(:,iX), Balanced_ConservationScale(:,iX), &
          Balanced_SourceResidual(:,iX), Balanced_SourceScale(:,iX), Error )
      IF ( Error /= 0 ) THEN
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_InitialAccept
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      IF ( Balanced_InitialEvaluation(iX) ) Balanced_FirstRadiationScale(:,iX) = Balanced_SpeciesScale(:,iX)
      IF ( ResidualAccepted ) THEN
        ! Lazy forward-map C2P consistency check (invoked only after ResidualAccepted passes).
        C2PPass    = .TRUE.
        HasBetaChg = ANY( BetaChg /= Zero )
        DO iS = 1, nSpecies
          iFirst  = ( iS - 1 ) * nE_G + 1
          iLast   = iS * nE_G
          MaxDiff = Zero
          DO iES = iFirst, iLast
            AlphaVal = DOT_PRODUCT( Beta, Balanced_PrimitiveChange(2:4,iES,iX) ) &
                     + DOT_PRODUCT( BetaChg, Balanced_IncomingPrimitive(2:4,iES,iX) )
            CALL ComputeMinerboPressureIncrement_Scalar &
              ( Balanced_IncomingPrimitive(1,iES,iX), Balanced_IncomingPrimitive(2:4,iES,iX), &
                Balanced_PrimitiveChange(1,iES,iX), Balanced_PrimitiveChange(2:4,iES,iX), PressureChangeLoc, Error, &
                DnuNew_Option=Balanced_PrimitiveBefore(1,iES,iX), InuNew_Ortho_Option=Balanced_PrimitiveBefore(2:4,iES,iX) )
            IF ( Error /= 0 ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
            IF ( HasBetaChg ) THEN
              CALL ComputeMinerboPressure_Scalar( Balanced_IncomingPrimitive(1,iES,iX), &
                                                  Balanced_IncomingPrimitive(2:4,iES,iX), PressureRefLoc, Error )
              IF ( Error /= 0 ) THEN
                C2PPass = .FALSE.
                EXIT
              END IF
            ELSE
              PressureRefLoc = Zero
            END IF
            RecChg(1)   = ( Balanced_PrimitiveBefore(1,iES,iX) - Balanced_IncomingPrimitive(1,iES,iX) ) &
                          + AlphaVal + Balanced_IncomingConservedDefect(1,iES,iX)
            RecChg(2:4) = Balanced_PrimitiveChange(2:4,iES,iX) + MATMUL( PressureChangeLoc, Beta ) &
                          + MATMUL( PressureRefLoc, BetaChg ) + Balanced_IncomingConservedDefect(2:4,iES,iX)
            Balanced_ProposalPrimitive(:,iES,iX) = RecChg - Balanced_ConservedChange(:,iES,iX)
            DO iComponent = 1, nConservedMoments
              Term = ABS( SQRT( Balanced_NumberWeight(iES,iX) ) * Balanced_ProposalPrimitive(iComponent,iES,iX) )
              IF ( Term > MaxDiff(iComponent) ) MaxDiff(iComponent) = Term
            END DO
          END DO
          IF ( .NOT. C2PPass ) EXIT

          SumSq = Zero
          DO iES = iFirst, iLast
            DO iComponent = 1, nConservedMoments
              IF ( MaxDiff(iComponent) == Zero ) CYCLE
              Term = ( SQRT( Balanced_NumberWeight(iES,iX) ) * Balanced_ProposalPrimitive(iComponent,iES,iX) ) / MaxDiff(iComponent)
              SumSq(iComponent) = SumSq(iComponent) + Term * Term
            END DO
          END DO
          DO iComponent = 1, nConservedMoments
            NormVal = MaxDiff(iComponent) * SQRT( SumSq(iComponent) )
            IF ( .NOT. ( NormVal <= Rtol * Balanced_SpeciesScale(iS,iX) ) ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
          END DO
          IF ( .NOT. C2PPass ) EXIT
        END DO

        IF ( C2PPass ) THEN
          Balanced_StatusCode(iX)  = 0
          Balanced_StageCode(iX)      = iStage_BalancedStage
          Balanced_ReasonCode(iX)  = iReason_Accepted
          Balanced_PointStatus(iX) = 2
          CYCLE
        END IF
      END IF
      IF ( Balanced_IterCount(iX) == MaxUpdates ) THEN
        Balanced_StatusCode(iX)  = 7
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_BudgetExhausted
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF
      nStillActive = nStillActive + 1
    END DO
  END SUBROUTINE BalancedStage_ResidualAccept_Range


  SUBROUTINE BalancedStage_UpdateRadiation_Range( iX_Start, iX_End, nE_G, nSpecies, dt, Cap )
    ! Kernel 3b-i (host launcher): capped radiation loss + species number-moment
    ! correction for iX = iX_Start..iX_End with direct module-array indexing.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies
    REAL(DP), INTENT(in) :: dt, Cap

    INTEGER  :: iX, iES, nES, Error, EvalReason
    INTEGER  :: iGroup, iLocal, iS, iChannel, iChiral, iFamily, iSpeciesIndex
    INTEGER  :: iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex(2), LocalIndex
    LOGICAL  :: MovingFrame, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, HasFamPair, StB
    REAL(DP) :: Beta(3), PressureBeforeLoc(3,3), UnitTensorBefore(3,3)
    REAL(DP) :: PressureInc(3,3), UnitP(3,3), RatioBefore(3), NormBefore
    REAL(DP) :: InuProposal(3), PrimitiveStepLoc(4), InuRatioLoc(3), ConservedStepLoc(4)
    REAL(DP) :: ConservedCorrection(4)
    REAL(DP) :: RelWeight(nMaxSpecies), NumConst, NumLin, NumQuad
    REAL(DP) :: StepSign, MaxChg, BoundDist, RootFrac, NextConstr
    REAL(DP) :: Gain, Loss, Curr, LinCurr, QuadCurr, DnuA, DnuB, VacancyA, VacancyB, ChargeA, ChargeB
    REAL(DP) :: TB, VB, DepartureB, ConstV, LinV, QuadV, UpdDens
    REAL(DP) :: FamilyWeight(2), SpeciesResidual(2), ConservedSlope(2), EmAbSlope(2), PairSlope(2), FlavorSlope(2)
    REAL(DP) :: BaseSlope(2), ColScale(2), BaseFrac(2), PairFrac(2), ScaledDet, SpeciesStep(2)

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iES, nES, Error, EvalReason, iGroup, iLocal, iS, iChannel, iChiral, iFamily, &
    !$OMP          iSpeciesIndex, iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex, &
    !$OMP          LocalIndex, MovingFrame, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, &
    !$OMP          HasFamPair, StB, Beta, PressureBeforeLoc, UnitTensorBefore, PressureInc, UnitP, &
    !$OMP          RatioBefore, NormBefore, InuProposal, PrimitiveStepLoc, InuRatioLoc, &
    !$OMP          ConservedStepLoc, ConservedCorrection, RelWeight, NumConst, NumLin, NumQuad, &
    !$OMP          StepSign, MaxChg, BoundDist, RootFrac, NextConstr, Gain, Loss, Curr, LinCurr, &
    !$OMP          QuadCurr, DnuA, DnuB, VacancyA, VacancyB, ChargeA, ChargeB, TB, VB, DepartureB, &
    !$OMP          ConstV, LinV, QuadV, UpdDens, FamilyWeight, SpeciesResidual, ConservedSlope, &
    !$OMP          EmAbSlope, PairSlope, FlavorSlope, BaseSlope, ColScale, BaseFrac, PairFrac, &
    !$OMP          ScaledDet, SpeciesStep ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iES, nES, Error, EvalReason, iGroup, iLocal, iS, iChannel, iChiral, iFamily, &
    !$ACC          iSpeciesIndex, iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex, &
    !$ACC          LocalIndex, MovingFrame, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, &
    !$ACC          HasFamPair, StB, Beta, PressureBeforeLoc, UnitTensorBefore, PressureInc, UnitP, &
    !$ACC          RatioBefore, NormBefore, InuProposal, PrimitiveStepLoc, InuRatioLoc, &
    !$ACC          ConservedStepLoc, ConservedCorrection, RelWeight, NumConst, NumLin, NumQuad, &
    !$ACC          StepSign, MaxChg, BoundDist, RootFrac, NextConstr, Gain, Loss, Curr, LinCurr, &
    !$ACC          QuadCurr, DnuA, DnuB, VacancyA, VacancyB, ChargeA, ChargeB, TB, VB, DepartureB, &
    !$ACC          ConstV, LinV, QuadV, UpdDens, FamilyWeight, SpeciesResidual, ConservedSlope, &
    !$ACC          EmAbSlope, PairSlope, FlavorSlope, BaseSlope, ColScale, BaseFrac, PairFrac, &
    !$ACC          ScaledDet, SpeciesStep ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap )
#endif
    DO iX = iX_Start, iX_End
      IF ( Balanced_PointStatus(iX) /= 1 ) CYCLE

      Balanced_AdmissibleState(:,iX) = Balanced_State(:,iX)
      nES         = nE_G * nSpecies
      Error       = 0
      EvalReason  = iReason_MapFailed
      Beta        = Balanced_PhysicalV(:,iX)
      MovingFrame = ANY( Beta /= Zero )

      DO iES = 1, nES
        IF ( MovingFrame ) THEN
          CALL ComputeMinerboPressureAndRatio_Scalar( Balanced_PrimitiveBefore(1,iES,iX), &
                                                      Balanced_PrimitiveBefore(2:4,iES,iX), &
                                                      PressureBeforeLoc, UnitTensorBefore, &
                                                      RatioBefore, NormBefore, Error )
          IF ( Error /= 0 ) THEN
            EvalReason = iReason_MapFailed
            EXIT
          END IF
        ELSE
          PressureBeforeLoc = Zero
        END IF
        CALL ComputeCappedRadiationLoss &
          ( Balanced_IncomingConserved(:,iES,iX), Balanced_PrimitiveBefore(1,iES,iX), Balanced_PrimitiveBefore(2:4,iES,iX), &
            PressureBeforeLoc, Beta, dt, Cap, Balanced_Production(iES,iX), &
            Balanced_Relaxation(iES,iX), Balanced_AngularDamping(iES,iX), &
            Balanced_RadiationResidual(:,iES,iX), &
            Balanced_DnuProposal(iES,iX), InuProposal, PrimitiveStepLoc, Error )
        IF ( Error /= 0 ) THEN
          EvalReason = iReason_MapFailed
          EXIT
        END IF

        Balanced_DnuStep(iES,iX)           = PrimitiveStepLoc(1)
        Balanced_ProposalDeparture(iES,iX) = ( Balanced_IncomingPrimitive(1,iES,iX) - Balanced_Dnu_0(iES,iX) ) &
                                           + ( Balanced_PrimitiveChange(1,iES,iX) + PrimitiveStepLoc(1) )
        InuRatioLoc = Zero
        IF ( Balanced_DnuProposal(iES,iX) > Zero ) InuRatioLoc = InuProposal / Balanced_DnuProposal(iES,iX)
        Balanced_ProposalPrimitive(2:4,iES,iX) = InuRatioLoc

        IF ( MovingFrame ) THEN
          Balanced_NumberFactor(iES,iX) = One + DOT_PRODUCT( Beta, InuRatioLoc )
          CALL ComputeMinerboPressureIncrement_Scalar &
            ( Balanced_PrimitiveBefore(1,iES,iX), Balanced_PrimitiveBefore(2:4,iES,iX), &
              PrimitiveStepLoc(1), PrimitiveStepLoc(2:4), PressureInc, Error, &
              DnuNew_Option=Balanced_DnuProposal(iES,iX), InuNew_Ortho_Option=InuProposal, &
              TensorNew_Option=UnitP, &
              RatioOld_Option=RatioBefore, NormOld_Option=NormBefore, UnitTensorOld_Option=UnitTensorBefore )
          IF ( Error /= 0 ) EXIT
          Balanced_ConservedDensityFactor(1,iES,iX) = Balanced_NumberFactor(iES,iX)
          Balanced_ConservedDensityFactor(2,iES,iX) = InuRatioLoc(1) &
            + UnitP(1,1) * Beta(1) + UnitP(1,2) * Beta(2) + UnitP(1,3) * Beta(3)
          Balanced_ConservedDensityFactor(3,iES,iX) = InuRatioLoc(2) &
            + UnitP(2,1) * Beta(1) + UnitP(2,2) * Beta(2) + UnitP(2,3) * Beta(3)
          Balanced_ConservedDensityFactor(4,iES,iX) = InuRatioLoc(3) &
            + UnitP(3,1) * Beta(1) + UnitP(3,2) * Beta(2) + UnitP(3,3) * Beta(3)
          ConservedStepLoc(1) = PrimitiveStepLoc(1) + DOT_PRODUCT( Beta, PrimitiveStepLoc(2:4) )
          ConservedStepLoc(2) = PrimitiveStepLoc(2) &
            + PressureInc(1,1) * Beta(1) + PressureInc(1,2) * Beta(2) + PressureInc(1,3) * Beta(3)
          ConservedStepLoc(3) = PrimitiveStepLoc(3) &
            + PressureInc(2,1) * Beta(1) + PressureInc(2,2) * Beta(2) + PressureInc(2,3) * Beta(3)
          ConservedStepLoc(4) = PrimitiveStepLoc(4) &
            + PressureInc(3,1) * Beta(1) + PressureInc(3,2) * Beta(2) + PressureInc(3,3) * Beta(3)
        ELSE
          Balanced_NumberFactor(iES,iX)               = One
          Balanced_ConservedDensityFactor(1,iES,iX)   = One
          Balanced_ConservedDensityFactor(2:4,iES,iX) = InuRatioLoc
          ConservedStepLoc                            = PrimitiveStepLoc
        END IF
        Balanced_ConservedFluxStep(:,iES,iX) = ConservedStepLoc(2:4)
        Balanced_ProposalConserved(:,iES,iX) = Balanced_ConservedChange(:,iES,iX) + ConservedStepLoc
      END DO

      IF ( Error /= 0 ) THEN
        Balanced_WorkCounts(iWork_ConservedMapSolves,iX) = Balanced_WorkCounts(iWork_ConservedMapSolves,iX) + 1
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = EvalReason
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      ! Bounded species-resolved 2x2 / EmAb-free quadratic number-moment correction.
      Balanced_DnuCorrection(:,iX) = Zero
      DO iGroup = 1, Balanced_nGroups(iX)
        IF ( .NOT. Balanced_GroupHasPair(iGroup,iX) ) CYCLE
        StiffLoss = .FALSE.
        HasEmAb   = .FALSE.
        HasFlav   = Balanced_GroupHasFlavor(iGroup,iX)

        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( dt * Balanced_Relaxation(iES,iX) > One ) StiffLoss = .TRUE.
            IF ( Balanced_Chi(iES,iX) > Zero ) HasEmAb = .TRUE.
          END DO
        END DO
        IF ( .NOT. StiffLoss ) CYCLE

        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Balanced_DensityBefore(iES,iX) = Balanced_DnuProposal(iES,iX) + Balanced_DnuCorrection(iES,iX)
            Balanced_CapDnu(iES,iX)        = MIN( Cap, Balanced_DensityBefore(iES,iX) )
            Balanced_CapDeparture(iES,iX)  = Balanced_ProposalDeparture(iES,iX) + Balanced_DnuCorrection(iES,iX)
            IF ( Balanced_DensityBefore(iES,iX) <= Zero ) Balanced_CapDeparture(iES,iX) = -Balanced_Dnu_0(iES,iX)
            IF ( Balanced_DensityBefore(iES,iX) >= Cap )  Balanced_CapDeparture(iES,iX) = Cap - Balanced_Dnu_0(iES,iX)
            Balanced_InSterbenz(iES,iX) = InSterbenzInterval( Balanced_CapDnu(iES,iX), Balanced_Dnu_0(iES,iX) )
          END DO
        END DO

        IF ( HasEmAb .OR. HasFlav ) THEN
          DO iFamily = 1, nSpecies / 2
            SpeciesIndex(1) = 2 * iFamily - 1
            SpeciesIndex(2) = 2 * iFamily
            StiffFam        = .FALSE.
            FamilyWeight    = Zero
            DO iSpeciesIndex = 1, 2
              IF ( Balanced_SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
              DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                IF ( dt * Balanced_Relaxation(iES,iX) > One ) StiffFam = .TRUE.
                Balanced_Direction(iES,iX) = Zero
                IF ( Balanced_DensityBefore(iES,iX) > Zero .AND. Balanced_DensityBefore(iES,iX) < Cap ) &
                  Balanced_Direction(iES,iX) = Balanced_DensityBefore(iES,iX) * ( Cap - Balanced_DensityBefore(iES,iX) )
                FamilyWeight(iSpeciesIndex) = FamilyWeight(iSpeciesIndex) &
                  + Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) * Balanced_Direction(iES,iX)
              END DO
            END DO
            IF ( .NOT. StiffFam .OR. ALL( FamilyWeight <= Zero ) ) CYCLE

            SpeciesResidual = Zero
            ConservedSlope  = Zero
            EmAbSlope       = Zero
            PairSlope       = Zero
            FlavorSlope     = Zero
            DO iSpeciesIndex = 1, 2
              IF ( Balanced_SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
              DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                IF ( FamilyWeight(iSpeciesIndex) > Zero ) THEN
                  Balanced_Direction(iES,iX) = Balanced_Direction(iES,iX) / FamilyWeight(iSpeciesIndex)
                ELSE
                  Balanced_Direction(iES,iX) = Zero
                END IF
                SpeciesResidual(iSpeciesIndex) = SpeciesResidual(iSpeciesIndex) + Balanced_NumberWeight(iES,iX) &
                  * ( Balanced_ProposalConserved(1,iES,iX) &
                      + Balanced_NumberFactor(iES,iX) * Balanced_DnuCorrection(iES,iX) &
                      + dt * Balanced_Chi(iES,iX) * Balanced_CapDeparture(iES,iX) )
                ConservedSlope(iSpeciesIndex) = ConservedSlope(iSpeciesIndex) &
                  + Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) * Balanced_Direction(iES,iX)
                EmAbSlope(iSpeciesIndex) = EmAbSlope(iSpeciesIndex) &
                  + Balanced_NumberWeight(iES,iX) * dt * Balanced_Chi(iES,iX) * Balanced_Direction(iES,iX)
              END DO
            END DO

            HasFamPair = .FALSE.
            IF ( Balanced_SpeciesGroup(SpeciesIndex(1), iX) == iGroup .AND. Balanced_HasAnyPair(iX) ) THEN
              iS1        = SpeciesIndex(1)
              iS2        = SpeciesIndex(2)
              HasFamPair = .TRUE.
              DO iE2 = 1, nE_G
                iES_2      = (iS2 - 1) * nE_G + iE2
                DnuB       = Balanced_CapDnu(iES_2,iX)
                VacancyB   = One - DnuB
                TB         = Balanced_Dnu_0(iES_2,iX)
                VB         = Balanced_Vacancy(iES_2,iX)
                DepartureB = Balanced_CapDeparture(iES_2,iX)
                StB        = Balanced_InSterbenz(iES_2,iX)
                DO iE1 = 1, nE_G
                  Gain = Balanced_TotalPairGain(iE1,iE2,iFamily,iX)
                  Loss = Balanced_TotalPairLoss(iE1,iE2,iFamily,iX)
                  IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                  iES_1    = (iS1 - 1) * nE_G + iE1
                  DnuA     = Balanced_CapDnu(iES_1,iX)
                  VacancyA = One - DnuA
                  IF ( StB .AND. Balanced_InSterbenz(iES_1,iX) ) THEN
                    Curr = ( ( -( Gain * VB * Balanced_CapDeparture(iES_1,iX) ) - ( Loss * TB * Balanced_CapDeparture(iES_1,iX) ) ) &
                           + ( -( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB ) - ( Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) ) ) &
                           + ( Gain * Balanced_CapDeparture(iES_1,iX) * DepartureB - Loss * Balanced_CapDeparture(iES_1,iX) * DepartureB )
                  ELSE
                    Curr = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
                  END IF
                  SpeciesResidual(1) = SpeciesResidual(1) - dt * Curr
                  SpeciesResidual(2) = SpeciesResidual(2) - dt * Curr
                  PairSlope(1) = PairSlope(1) + dt * ( Gain * VacancyB + Loss * DnuB ) * Balanced_Direction(iES_1,iX)
                  PairSlope(2) = PairSlope(2) + dt * ( Gain * VacancyA + Loss * DnuA ) * Balanced_Direction(iES_2,iX)
                END DO
              END DO
            END IF

            IF ( Balanced_Enabled(iProc_IMD,iX) .AND. nSpecies >= 4 .AND. iFamily <= 2 ) THEN
              DO iChiral = 1, 2
                iS1 = iChiral
                iS2 = 5 - iChiral
                IF ( Balanced_SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                HasFamPair = .TRUE.
                LocalIndex = MERGE( iChiral, 3 - iChiral, iFamily == 1 )
                DO iE2 = 1, nE_G
                  iES_2      = (iS2 - 1) * nE_G + iE2
                  DnuB       = Balanced_CapDnu(iES_2,iX)
                  VacancyB   = One - DnuB
                  TB         = Balanced_Dnu_0(iES_2,iX)
                  VB         = Balanced_Vacancy(iES_2,iX)
                  DepartureB = Balanced_CapDeparture(iES_2,iX)
                  StB        = Balanced_InSterbenz(iES_2,iX)
                  DO iE1 = 1, nE_G
                    Gain = Balanced_FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                    Loss = Balanced_FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                    IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                    iES_1    = (iS1 - 1) * nE_G + iE1
                    DnuA     = Balanced_CapDnu(iES_1,iX)
                    VacancyA = One - DnuA
                    IF ( StB .AND. Balanced_InSterbenz(iES_1,iX) ) THEN
                      Curr = ( ( -( Gain * VB * Balanced_CapDeparture(iES_1,iX) ) - ( Loss * TB * Balanced_CapDeparture(iES_1,iX) ) ) &
                             + ( -( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB ) - ( Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) ) ) &
                             + ( Gain * Balanced_CapDeparture(iES_1,iX) * DepartureB - Loss * Balanced_CapDeparture(iES_1,iX) * DepartureB )
                    ELSE
                      Curr = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
                    END IF
                    SpeciesResidual(LocalIndex) = SpeciesResidual(LocalIndex) - dt * Curr
                    IF ( iFamily == 1 ) THEN
                      FlavorSlope(LocalIndex) = FlavorSlope(LocalIndex) &
                        + dt * ( Gain * VacancyB + Loss * DnuB ) * Balanced_Direction(iES_1,iX)
                    ELSE
                      FlavorSlope(LocalIndex) = FlavorSlope(LocalIndex) &
                        + dt * ( Gain * VacancyA + Loss * DnuA ) * Balanced_Direction(iES_2,iX)
                    END IF
                  END DO
                END DO
              END DO
            END IF
            IF ( .NOT. HasFamPair ) CYCLE

            IF ( iFamily <= 2 .AND. Balanced_HasAnyFlavorScat(iX) ) THEN
              DO iChiral = 1, 2
                iS1 = iChiral
                iS2 = iChiral + 2
                IF ( Balanced_SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                DO iE2 = 1, nE_G
                  iES_2      = (iS2 - 1) * nE_G + iE2
                  DnuB       = Balanced_CapDnu(iES_2,iX)
                  VacancyB   = One - DnuB
                  TB         = Balanced_Dnu_0(iES_2,iX)
                  VB         = Balanced_Vacancy(iES_2,iX)
                  DepartureB = Balanced_CapDeparture(iES_2,iX)
                  StB        = Balanced_InSterbenz(iES_2,iX)
                  DO iE1 = 1, nE_G
                    Gain = Balanced_TotalFlavorScatGain(iE1,iE2,iChiral,iX)
                    Loss = Balanced_TotalFlavorScatLoss(iE1,iE2,iChiral,iX)
                    IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                    iES_1    = (iS1 - 1) * nE_G + iE1
                    DnuA     = Balanced_CapDnu(iES_1,iX)
                    VacancyA = One - DnuA
                    IF ( StB .AND. Balanced_InSterbenz(iES_1,iX) ) THEN
                      Curr = ( ( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB + Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) &
                             + ( -( Gain * TB * Balanced_CapDeparture(iES_1,iX) ) - ( Loss * VB * Balanced_CapDeparture(iES_1,iX) ) ) ) &
                             + ( -( Gain * Balanced_CapDeparture(iES_1,iX) * DepartureB ) + Loss * Balanced_CapDeparture(iES_1,iX) * DepartureB )
                    ELSE
                      Curr = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
                    END IF
                    IF ( iFamily == 1 ) THEN
                      SpeciesResidual(iChiral) = SpeciesResidual(iChiral) - dt * Curr
                      FlavorSlope(iChiral) = FlavorSlope(iChiral) + dt * ( Gain * DnuB + Loss * VacancyB ) &
                        * Balanced_Direction(iES_1,iX)
                    ELSE
                      SpeciesResidual(iChiral) = SpeciesResidual(iChiral) + dt * Curr
                      FlavorSlope(iChiral) = FlavorSlope(iChiral) + dt * ( Gain * VacancyA + Loss * DnuA ) &
                        * Balanced_Direction(iES_2,iX)
                    END IF
                  END DO
                END DO
              END DO
            END IF

            DO iSpeciesIndex = 1, 2
              IF ( FamilyWeight(iSpeciesIndex) <= Zero ) THEN
                BaseSlope(iSpeciesIndex)       = One
                PairSlope(iSpeciesIndex)       = Zero
                SpeciesResidual(iSpeciesIndex) = Zero
              ELSE
                BaseSlope(iSpeciesIndex) = ConservedSlope(iSpeciesIndex) + EmAbSlope(iSpeciesIndex) + FlavorSlope(iSpeciesIndex)
              END IF
            END DO

            ColScale = BaseSlope + PairSlope
            IF ( .NOT. ALL( IsFiniteDP( ColScale ) ) .OR. ANY( ColScale <= Zero ) &
                 .OR. .NOT. ALL( IsFiniteDP( SpeciesResidual ) ) ) THEN
              Error = 2
              EXIT
            END IF
            BaseFrac  = BaseSlope / ColScale
            PairFrac  = PairSlope / ColScale
            ScaledDet = BaseFrac(1) * BaseFrac(2) + BaseFrac(1) * PairFrac(2) + BaseFrac(2) * PairFrac(1)
            IF ( .NOT. IsFiniteDP( ScaledDet ) .OR. ScaledDet <= Zero ) THEN
              Error = 2
              EXIT
            END IF
            SpeciesStep(1) = ( ( -SpeciesResidual(1) + PairFrac(2) * SpeciesResidual(2) ) / ScaledDet ) / ColScale(1)
            SpeciesStep(2) = ( ( -SpeciesResidual(2) + PairFrac(1) * SpeciesResidual(1) ) / ScaledDet ) / ColScale(2)
            IF ( .NOT. ALL( IsFiniteDP( SpeciesStep ) ) ) THEN
              Error = 2
              EXIT
            END IF

            DO iSpeciesIndex = 1, 2
              IF ( FamilyWeight(iSpeciesIndex) <= Zero .OR. SpeciesStep(iSpeciesIndex) == Zero ) CYCLE
              StepSign = MERGE( -One, One, SpeciesStep(iSpeciesIndex) < Zero )
              MaxChg   = ABS( SpeciesStep(iSpeciesIndex) )
              iFirst   = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1
              iLast    = SpeciesIndex(iSpeciesIndex) * nE_G
              DO iES = iFirst, iLast
                IF ( Balanced_Direction(iES,iX) > Zero ) THEN
                  BoundDist = MERGE( Balanced_DensityBefore(iES,iX), Cap - Balanced_DensityBefore(iES,iX), StepSign < Zero )
                  IF ( BoundDist / HUGE( One ) <= Balanced_Direction(iES,iX) ) &
                    MaxChg = MIN( MaxChg, BoundDist / Balanced_Direction(iES,iX) )
                END IF
              END DO
              IF ( MaxChg == Zero ) CYCLE
              SpeciesStep(iSpeciesIndex) = StepSign * MaxChg
              DO iES = iFirst, iLast
                IF ( Balanced_Direction(iES,iX) > Zero ) THEN
                  Balanced_DensityChange(iES,iX) = SpeciesStep(iSpeciesIndex) * Balanced_Direction(iES,iX)
                  UpdDens = Balanced_DensityBefore(iES,iX) + Balanced_DensityChange(iES,iX)
                  IF ( UpdDens <= Zero ) Balanced_DensityChange(iES,iX) = -Balanced_DensityBefore(iES,iX)
                  IF ( UpdDens >= Cap )  Balanced_DensityChange(iES,iX) = Cap - Balanced_DensityBefore(iES,iX)
                  Balanced_DnuCorrection(iES,iX) = Balanced_DnuCorrection(iES,iX) + Balanced_DensityChange(iES,iX)
                END IF
              END DO
            END DO
          END DO
          IF ( Error /= 0 ) EXIT
          CYCLE
        END IF

        ! EmAb-free, flavor-isolated group: charge-neutral bounded quadratic.
        RelWeight = Zero
        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Balanced_Direction(iES,iX) = Zero
            IF ( Balanced_DensityBefore(iES,iX) > Zero .AND. Balanced_DensityBefore(iES,iX) < Cap ) &
              Balanced_Direction(iES,iX) = Balanced_DensityBefore(iES,iX) * ( Cap - Balanced_DensityBefore(iES,iX) )
            RelWeight(iS) = RelWeight(iS) &
              + Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) * Balanced_Direction(iES,iX)
          END DO
        END DO

        HaveDir = .FALSE.
        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS       = Balanced_GroupSpecies(iLocal, iGroup, iX)
          iChannel = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( RelWeight(iS) > Zero .AND. RelWeight(iChannel) > Zero ) THEN
              Balanced_Direction(iES,iX) = Balanced_Direction(iES,iX) / RelWeight(iS)
            ELSE
              Balanced_Direction(iES,iX) = Zero
            END IF
            IF ( Balanced_Direction(iES,iX) > Zero ) HaveDir = .TRUE.
          END DO
        END DO
        IF ( .NOT. HaveDir ) CYCLE

        NumConst = Zero
        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            NumConst = NumConst + Balanced_NumberWeight(iES,iX) &
              * ( Balanced_ProposalConserved(1,iES,iX) &
                  + Balanced_NumberFactor(iES,iX) * Balanced_DnuCorrection(iES,iX) &
                  + dt * Balanced_Chi(iES,iX) * Balanced_CapDeparture(iES,iX) )
          END DO
        END DO

        DO iFamily = 1, nSpecies / 2
          iS1 = 2 * iFamily - 1
          iS2 = 2 * iFamily
          IF ( Balanced_SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. Balanced_HasAnyPair(iX) ) CYCLE
          DO iE2 = 1, nE_G
            iES_2      = (iS2 - 1) * nE_G + iE2
            DnuB       = Balanced_CapDnu(iES_2,iX)
            VacancyB   = One - DnuB
            TB         = Balanced_Dnu_0(iES_2,iX)
            VB         = Balanced_Vacancy(iES_2,iX)
            DepartureB = Balanced_CapDeparture(iES_2,iX)
            StB        = Balanced_InSterbenz(iES_2,iX)
            DO iE1 = 1, nE_G
              iES_1    = (iS1 - 1) * nE_G + iE1
              DnuA     = Balanced_CapDnu(iES_1,iX)
              VacancyA = One - DnuA
              Curr = ComputeReactionCurrent( .TRUE., Balanced_InSterbenz(iES_1,iX) .AND. StB, &
                Balanced_TotalPairGain(iE1,iE2,iFamily,iX), Balanced_TotalPairLoss(iE1,iE2,iFamily,iX), &
                Balanced_Dnu_0(iES_1,iX), TB, Balanced_Vacancy(iES_1,iX), VB, DnuA, DnuB, VacancyA, VacancyB, &
                Balanced_CapDeparture(iES_1,iX), DepartureB )
              NumConst = NumConst - Two * dt * Curr
            END DO
          END DO
        END DO
        IF ( NumConst == Zero ) CYCLE

        StepSign = MERGE( -One, One, NumConst > Zero )
        MaxChg   = HUGE( One )
        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( Balanced_Direction(iES,iX) > Zero ) THEN
              BoundDist = MERGE( Balanced_DensityBefore(iES,iX), Cap - Balanced_DensityBefore(iES,iX), StepSign < Zero )
              IF ( BoundDist / HUGE( One ) <= Balanced_Direction(iES,iX) ) &
                MaxChg = MIN( MaxChg, BoundDist / Balanced_Direction(iES,iX) )
            END IF
          END DO
        END DO
        IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) CYCLE

        NumLin = Zero
        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Balanced_DensityChange(iES,iX) = StepSign * MaxChg * Balanced_Direction(iES,iX)
            NumLin = NumLin + Balanced_NumberWeight(iES,iX) * ( Balanced_NumberFactor(iES,iX) + dt * Balanced_Chi(iES,iX) ) &
              * Balanced_DensityChange(iES,iX)
          END DO
        END DO

        NumQuad = Zero
        DO iFamily = 1, nSpecies / 2
          iS1 = 2 * iFamily - 1
          iS2 = 2 * iFamily
          IF ( Balanced_SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. Balanced_HasAnyPair(iX) ) CYCLE
          DO iE2 = 1, nE_G
            iES_2    = (iS2 - 1) * nE_G + iE2
            DnuB     = Balanced_CapDnu(iES_2,iX)
            VacancyB = One - DnuB
            ChargeB  = Balanced_DensityChange(iES_2,iX)
            DO iE1 = 1, nE_G
              iES_1    = (iS1 - 1) * nE_G + iE1
              DnuA     = Balanced_CapDnu(iES_1,iX)
              VacancyA = One - DnuA
              ChargeA  = Balanced_DensityChange(iES_1,iX)
              Gain     = Balanced_TotalPairGain(iE1,iE2,iFamily,iX)
              Loss     = Balanced_TotalPairLoss(iE1,iE2,iFamily,iX)
              LinCurr  = -( Gain * VacancyB + Loss * DnuB ) * ChargeA - ( Gain * VacancyA + Loss * DnuA ) * ChargeB
              QuadCurr = ( Gain - Loss ) * ChargeA * ChargeB
              NumLin   = NumLin  - Two * dt * LinCurr
              NumQuad  = NumQuad - Two * dt * QuadCurr
            END DO
          END DO
        END DO

        ConstV = StepSign * NumConst
        LinV   = StepSign * NumLin
        QuadV  = StepSign * NumQuad
        IF ( .NOT. IsFiniteDP( ConstV ) .OR. .NOT. IsFiniteDP( LinV ) .OR. .NOT. IsFiniteDP( QuadV ) ) THEN
          Error = 2
          EXIT
        END IF
        IF ( ConstV > Zero .OR. LinV <= Zero ) THEN
          Error = 2
          EXIT
        END IF

        NextConstr = ConstV + LinV + QuadV
        RootFrac   = One
        IF ( NextConstr > Zero ) THEN
          CALL SolveMonotoneChargeQuadratic( ConstV, LinV, QuadV, RootFrac, Error )
          IF ( Error /= 0 ) EXIT
        END IF
        DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
          iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Balanced_DensityChange(iES,iX) = RootFrac * Balanced_DensityChange(iES,iX)
            IF ( Balanced_Direction(iES,iX) > Zero ) THEN
              UpdDens = Balanced_DensityBefore(iES,iX) + Balanced_DensityChange(iES,iX)
              IF ( UpdDens <= Zero ) Balanced_DensityChange(iES,iX) = -Balanced_DensityBefore(iES,iX)
              IF ( UpdDens >= Cap )  Balanced_DensityChange(iES,iX) = Cap - Balanced_DensityBefore(iES,iX)
            END IF
            Balanced_DnuCorrection(iES,iX) = Balanced_DnuCorrection(iES,iX) + Balanced_DensityChange(iES,iX)
          END DO
        END DO
      END DO

      IF ( Error /= 0 ) THEN
        Balanced_WorkCounts(iWork_ConservedMapSolves,iX) = Balanced_WorkCounts(iWork_ConservedMapSolves,iX) + 1
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_NumberMomentCorrection
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      DO iES = 1, nES
        IF ( Balanced_DnuCorrection(iES,iX) == Zero ) CYCLE
        Balanced_DnuStep(iES,iX)             = Balanced_DnuStep(iES,iX)           + Balanced_DnuCorrection(iES,iX)
        Balanced_DnuProposal(iES,iX)         = Balanced_DnuProposal(iES,iX)       + Balanced_DnuCorrection(iES,iX)
        Balanced_ProposalDeparture(iES,iX)   = Balanced_ProposalDeparture(iES,iX) + Balanced_DnuCorrection(iES,iX)
        ConservedCorrection                  = Balanced_ConservedDensityFactor(:,iES,iX) * Balanced_DnuCorrection(iES,iX)
        Balanced_ConservedFluxStep(:,iES,iX) = Balanced_ConservedFluxStep(:,iES,iX) + ConservedCorrection(2:4)
        Balanced_ProposalConserved(:,iES,iX) = Balanced_ProposalConserved(:,iES,iX) + ConservedCorrection
        IF ( Balanced_DnuProposal(iES,iX) == Zero ) THEN
          Balanced_DnuStep(iES,iX)             = -Balanced_PrimitiveBefore(1,iES,iX)
          Balanced_ProposalConserved(:,iES,iX) = -Balanced_IncomingConserved(:,iES,iX)
          Balanced_ConservedFluxStep(:,iES,iX) = Balanced_ProposalConserved(2:4,iES,iX) - Balanced_ConservedChange(2:4,iES,iX)
        END IF
      END DO
    END DO
  END SUBROUTINE BalancedStage_UpdateRadiation_Range


  SUBROUTINE BalancedStage_UpdateLeptonMomentum_Range( iX_Start, iX_End, nE_G, nSpecies, dt, Cap )
    ! Kernel 3b-ii (host launcher): piecewise-affine shared lepton exchange + finite
    ! momentum balance for iX = iX_Start..iX_End with direct module-array indexing.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies
    REAL(DP), INTENT(in) :: dt, Cap

    INTEGER  :: iX, iES, iComponent, iFP0, nES, Error, EvalReason
    INTEGER  :: iGroup, iLocal, iS, iFamily, iFlavor, iChiral, iE1, iE2, nBreakpoints, Piece, iPass
    INTEGER  :: iS1, iS2, iES_1, iES_2, iOff1
    INTEGER  :: FamilyCount(nTotalFamilies), SingleBreakpointNode(3), SingleFamilyNode(1)
    INTEGER  :: nB1, nB2, i1, i2, s1, s2, nCandBrk, nFinBrk, iE_Lo, iE_Hi, iMid, ProbeStage
    LOGICAL  :: HasFlav, FoundRoot, FlavorOverflow, SingleBreakCap(3), Have1, Have2, Pick1, UseMatResp
    LOGICAL  :: ProbeRightLimit, WriteToRef, SkipDnuCur, GroupTarget, StB, UseDep
    REAL(DP) :: Beta(3), FamilyChargeChange(3), ConservedMoment(3), DensChg, DensAfter
    REAL(DP) :: ConservedCorrection(4), MuonResp(2), MuonCap, MuonDeg, MuonChange
    REAL(DP) :: TotMuonResp, MuonChgFac, FlavorSourceWeight, MuonSrcW
    REAL(DP) :: MuonSrcRef, MuonSrcNext, MuonDiffStep, MuonCorr, MuonPropChg
    REAL(DP) :: CompSrc(3), Defect(3), ChargeParameter(3), GrpRes, GrpPopMeas, DnuFraction
    REAL(DP) :: InvSlope, FlavorBound, ExchLo, ExchHi, BndTerm, Lambda(2), LambdaSlope(2), RefLambda(2), ProbeLambda(2)
    REAL(DP) :: CurExch, CurVal, NextCur, ExchDir, BreakpointExchange, LinCur, QuadCur, NextConstr, EndExch
    REAL(DP) :: Val1, Val2, MidConstr, ProbeExch, ProbeCur, ProbeMuonSrc, ProbeConstr
    REAL(DP) :: UnbRef, UnbNext, RootFrac, NextExch, ExchW, ConstV, LinV, QuadV, SelExch, BefVal
    REAL(DP) :: SingleBreak(3), SingleVal(3), SingleSlope(4), SingleActiveSlope(1), SingleDeparture
    REAL(DP) :: Val, ChargeSign, DnuA, DnuB, VacancyA, VacancyB, TB, VB, DepartureA, DepartureB
    REAL(DP) :: Gain, Loss, C1, C2, Comb, RowSum, SourceCorrection(3)
    REAL(DP) :: UnboundedDnu, LocalDeparture, Unb, LocalSum, DepA, sGain, sLoss
    REAL(DP) :: ChargeA, ChargeB, LocalLin, LocalQuad

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iES, iComponent, iFP0, nES, Error, EvalReason, iGroup, iLocal, iS, iFamily, &
    !$OMP          iFlavor, iChiral, iE1, iE2, nBreakpoints, Piece, iPass, iS1, iS2, iES_1, iES_2, &
    !$OMP          iOff1, FamilyCount, SingleBreakpointNode, SingleFamilyNode, nB1, nB2, i1, i2, &
    !$OMP          s1, s2, nCandBrk, nFinBrk, iE_Lo, iE_Hi, iMid, ProbeStage, HasFlav, FoundRoot, &
    !$OMP          FlavorOverflow, SingleBreakCap, Have1, Have2, Pick1, UseMatResp, ProbeRightLimit, &
    !$OMP          WriteToRef, SkipDnuCur, GroupTarget, StB, UseDep, Beta, FamilyChargeChange, &
    !$OMP          ConservedMoment, DensChg, DensAfter, ConservedCorrection, MuonResp, MuonCap, &
    !$OMP          MuonDeg, MuonChange, TotMuonResp, MuonChgFac, FlavorSourceWeight, MuonSrcW, &
    !$OMP          MuonSrcRef, MuonSrcNext, MuonDiffStep, MuonCorr, MuonPropChg, CompSrc, Defect, &
    !$OMP          ChargeParameter, GrpRes, GrpPopMeas, DnuFraction, InvSlope, FlavorBound, ExchLo, &
    !$OMP          ExchHi, BndTerm, Lambda, LambdaSlope, RefLambda, ProbeLambda, CurExch, CurVal, &
    !$OMP          NextCur, ExchDir, BreakpointExchange, LinCur, QuadCur, NextConstr, EndExch, &
    !$OMP          Val1, Val2, MidConstr, ProbeExch, ProbeCur, ProbeMuonSrc, ProbeConstr, UnbRef, &
    !$OMP          UnbNext, RootFrac, NextExch, ExchW, ConstV, LinV, QuadV, SelExch, BefVal, &
    !$OMP          SingleBreak, SingleVal, SingleSlope, SingleActiveSlope, SingleDeparture, Val, &
    !$OMP          ChargeSign, DnuA, DnuB, VacancyA, VacancyB, TB, VB, DepartureA, DepartureB, &
    !$OMP          Gain, Loss, C1, C2, Comb, RowSum, SourceCorrection, UnboundedDnu, LocalDeparture, &
    !$OMP          Unb, LocalSum, DepA, sGain, sLoss, ChargeA, ChargeB, LocalLin, LocalQuad ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iES, iComponent, iFP0, nES, Error, EvalReason, iGroup, iLocal, iS, iFamily, &
    !$ACC          iFlavor, iChiral, iE1, iE2, nBreakpoints, Piece, iPass, iS1, iS2, iES_1, iES_2, &
    !$ACC          iOff1, FamilyCount, SingleBreakpointNode, SingleFamilyNode, nB1, nB2, i1, i2, &
    !$ACC          s1, s2, nCandBrk, nFinBrk, iE_Lo, iE_Hi, iMid, ProbeStage, HasFlav, FoundRoot, &
    !$ACC          FlavorOverflow, SingleBreakCap, Have1, Have2, Pick1, UseMatResp, ProbeRightLimit, &
    !$ACC          WriteToRef, SkipDnuCur, GroupTarget, StB, UseDep, Beta, FamilyChargeChange, &
    !$ACC          ConservedMoment, DensChg, DensAfter, ConservedCorrection, MuonResp, MuonCap, &
    !$ACC          MuonDeg, MuonChange, TotMuonResp, MuonChgFac, FlavorSourceWeight, MuonSrcW, &
    !$ACC          MuonSrcRef, MuonSrcNext, MuonDiffStep, MuonCorr, MuonPropChg, CompSrc, Defect, &
    !$ACC          ChargeParameter, GrpRes, GrpPopMeas, DnuFraction, InvSlope, FlavorBound, ExchLo, &
    !$ACC          ExchHi, BndTerm, Lambda, LambdaSlope, RefLambda, ProbeLambda, CurExch, CurVal, &
    !$ACC          NextCur, ExchDir, BreakpointExchange, LinCur, QuadCur, NextConstr, EndExch, &
    !$ACC          Val1, Val2, MidConstr, ProbeExch, ProbeCur, ProbeMuonSrc, ProbeConstr, UnbRef, &
    !$ACC          UnbNext, RootFrac, NextExch, ExchW, ConstV, LinV, QuadV, SelExch, BefVal, &
    !$ACC          SingleBreak, SingleVal, SingleSlope, SingleActiveSlope, SingleDeparture, Val, &
    !$ACC          ChargeSign, DnuA, DnuB, VacancyA, VacancyB, TB, VB, DepartureA, DepartureB, &
    !$ACC          Gain, Loss, C1, C2, Comb, RowSum, SourceCorrection, UnboundedDnu, LocalDeparture, &
    !$ACC          Unb, LocalSum, DepA, sGain, sLoss, ChargeA, ChargeB, LocalLin, LocalQuad ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap )
#endif
    DO iX = iX_Start, iX_End
      IF ( Balanced_PointStatus(iX) /= 1 ) CYCLE

      nES        = nE_G * nSpecies
      Error      = 0
      EvalReason = iReason_MapFailed
      MuonResp   = Zero
      IF ( Balanced_ActiveMatter(2,iX) ) THEN
        MuonCap = Balanced_OutMuonPairCapacity(iX)
        IF ( Balanced_PhysicalYm(iX) /= Zero .AND. Balanced_MuonChemPot(iX) /= Zero ) THEN
          MuonDeg = ABS( Balanced_MuonChemPot(iX) ) / ( BoltzmannConstant * Balanced_PhysicalT(iX) )
          IF ( MuonDeg > Zero ) MuonCap = ABS( Balanced_PhysicalYm(iX) ) / TANH( MuonDeg )
        END IF
        IF ( MuonCap > Zero ) THEN
          MuonResp = dt * Balanced_MuonDestruction(:,iX) / MuonCap
        ELSE IF ( ANY( Balanced_MuonDestruction(:,iX) > Zero ) ) THEN
          Error      = 3
          EvalReason = iReason_MapFailed
        END IF
      END IF

      IF ( Error == 0 ) THEN
        EvalReason = iReason_LeptonInvert
        Val1       = Zero
        Val2       = Zero
        IF ( ANY( MuonResp < Zero ) .OR. .NOT. ALL( IsFiniteDP( MuonResp ) ) .OR. Balanced_nES /= nES ) THEN
          Error = 1
        END IF
      END IF

      IF ( Error == 0 ) THEN
        Beta                   = Balanced_PhysicalV(:,iX)
        MuonChange             = Balanced_State(Balanced_FamilyOffset + 2, iX)
        TotMuonResp            = MuonResp(1) + MuonResp(2)
        MuonChgFac             = One + MuonResp(1)
        FlavorSourceWeight     = MuonChgFac  / ( One + TotMuonResp )
        MuonSrcW               = MuonResp(2) / ( One + TotMuonResp )
        Balanced_DnuCorrection(:,iX) = Zero
        FamilyChargeChange     = Zero

        ! 1. Coupled species groups
        DO iGroup = 1, Balanced_nGroups(iX)
          FamilyCount = 0
          DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
            iS      = Balanced_GroupSpecies(iLocal, iGroup, iX)
            iFamily = ( iS + 1 ) / 2
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              FamilyCount(iFamily)                                 = FamilyCount(iFamily) + 1
              Balanced_FamilyNode(FamilyCount(iFamily),iFamily,iX) = iES
              Balanced_CapDnu(iES,iX)                              = MIN( Cap, Balanced_DnuProposal(iES,iX) )
              Balanced_CapDeparture(iES,iX)                        = Balanced_ProposalDeparture(iES,iX)
              IF ( Balanced_DnuProposal(iES,iX) >= Cap )  Balanced_CapDeparture(iES,iX) = Cap - Balanced_Dnu_0(iES,iX)
              IF ( Balanced_DnuProposal(iES,iX) == Zero ) Balanced_CapDeparture(iES,iX) = -Balanced_Dnu_0(iES,iX)
            END DO
          END DO

          IF ( ANY( MuonResp > Zero ) .AND. FamilyCount(2) > 0 ) THEN
            IF ( FamilyCount(2) /= 2 * nE_G ) THEN
              Error      = 2
              EvalReason = iReason_LeptonInvert
              EXIT
            END IF
          END IF

          DO iPass = 1, 2
            ! Sum EmAb and shared-flavor family sources for iGroup using point scratch.
            CompSrc          = Zero
            SourceCorrection = Zero
            GroupTarget      = Balanced_Enabled(iProc_IMD,iX) .AND. ( Balanced_nSpecies >= 4 )
            IF ( GroupTarget ) THEN
              Balanced_Dnu_0_Coefficient(:,:,iX)     = Zero
              Balanced_CoefficientCorrection(:,:,iX) = Zero
            END IF

            DO iES = 1, nES
              iS = ( iES - 1 ) / nE_G + 1
              IF ( Balanced_SpeciesGroup(iS,iX) /= iGroup ) CYCLE
              iFamily = ( iS + 1 ) / 2
              Balanced_InSterbenz(iES,iX) = InSterbenzInterval( Balanced_CapDnu(iES,iX), Balanced_Dnu_0(iES,iX) )
              IF ( GroupTarget ) THEN
                CALL AccumulateEmissionFamilySource &
                  ( nES, iES, iFamily, Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX), &
                    Balanced_Chi(iES,iX), Balanced_Dnu_0(iES,iX), Balanced_CapDnu(iES,iX), Balanced_CapDeparture(iES,iX), &
                    Balanced_Dnu_0_Coefficient(:,:,iX), Balanced_CoefficientCorrection(:,:,iX), CompSrc, SourceCorrection )
              ELSE
                CompSrc(iFamily) = CompSrc(iFamily) - Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) &
                  * Balanced_Chi(iES,iX) * Balanced_CapDeparture(iES,iX)
              END IF
            END DO

            IF ( Balanced_GroupHasFlavor(iGroup,iX) ) THEN
              IF ( Balanced_HasAnyFlavorScat(iX) ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  IF ( Balanced_SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                  iS2        = iChiral + 2
                  iOff1      = (iS1 - 1) * nE_G
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  DO iE2 = 1, nE_G
                    iES_2      = (iS2 - 1) * nE_G + iE2
                    DnuB       = Balanced_CapDnu(iES_2,iX)
                    VacancyB   = One - DnuB
                    TB         = Balanced_Dnu_0(iES_2,iX)
                    VB         = Balanced_Vacancy(iES_2,iX)
                    DepartureB = Balanced_CapDeparture(iES_2,iX)
                    StB        = Balanced_InSterbenz(iES_2,iX)
                    IF ( .NOT. StB ) THEN
                      RowSum = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                      !$OMP SIMD PRIVATE(iES_1,DnuA,VacancyA) REDUCTION(+:RowSum)
#endif
                      DO iE1 = 1, nE_G
                        iES_1    = iOff1 + iE1
                        DnuA     = Balanced_CapDnu(iES_1,iX)
                        VacancyA = One - DnuA
                        RowSum   = RowSum + ( ( Balanced_TotalFlavorScatGain(iE1,iE2,iChiral,iX) * DnuB ) * VacancyA &
                                            + ( -Balanced_TotalFlavorScatLoss(iE1,iE2,iChiral,iX) * DnuA ) * VacancyB )
                      END DO
                      C1 = ChargeSign * RowSum
                      IF ( GroupTarget ) THEN
                        Comb = CompSrc(1) + C1
                        IF ( ABS( CompSrc(1) ) >= ABS( C1 ) ) THEN
                          SourceCorrection(1) = SourceCorrection(1) + ( ( CompSrc(1) - Comb ) + C1 )
                        ELSE
                          SourceCorrection(1) = SourceCorrection(1) + ( ( C1 - Comb ) + CompSrc(1) )
                        END IF
                        CompSrc(1) = Comb
                        C2   = -C1
                        Comb = CompSrc(2) + C2
                        IF ( ABS( CompSrc(2) ) >= ABS( C2 ) ) THEN
                          SourceCorrection(2) = SourceCorrection(2) + ( ( CompSrc(2) - Comb ) + C2 )
                        ELSE
                          SourceCorrection(2) = SourceCorrection(2) + ( ( C2 - Comb ) + CompSrc(2) )
                        END IF
                        CompSrc(2) = Comb
                      ELSE
                        CompSrc(1) = CompSrc(1) + C1
                        CompSrc(2) = CompSrc(2) - C1
                      END IF
                    ELSE
                      DO iE1 = 1, nE_G
                        Gain = Balanced_TotalFlavorScatGain(iE1,iE2,iChiral,iX)
                        Loss = Balanced_TotalFlavorScatLoss(iE1,iE2,iChiral,iX)
                        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                        iES_1    = iOff1 + iE1
                        DnuA     = Balanced_CapDnu(iES_1,iX)
                        VacancyA = One - DnuA
                        IF ( Balanced_InSterbenz(iES_1,iX) ) THEN
                          DepartureA = Balanced_CapDeparture(iES_1,iX)
                          Val = ( ( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB + Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) &
                                + ( -( Gain * TB * DepartureA ) - ( Loss * VB * DepartureA ) ) ) &
                                + ( -( Gain * DepartureA * DepartureB ) + Loss * DepartureA * DepartureB )
                        ELSE
                          Val = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
                        END IF
                        C1 = ChargeSign * Val
                        IF ( GroupTarget ) THEN
                          Comb = CompSrc(1) + C1
                          IF ( ABS( CompSrc(1) ) >= ABS( C1 ) ) THEN
                            SourceCorrection(1) = SourceCorrection(1) + ( ( CompSrc(1) - Comb ) + C1 )
                          ELSE
                            SourceCorrection(1) = SourceCorrection(1) + ( ( C1 - Comb ) + CompSrc(1) )
                          END IF
                          CompSrc(1) = Comb
                          C2   = -C1
                          Comb = CompSrc(2) + C2
                          IF ( ABS( CompSrc(2) ) >= ABS( C2 ) ) THEN
                            SourceCorrection(2) = SourceCorrection(2) + ( ( CompSrc(2) - Comb ) + C2 )
                          ELSE
                            SourceCorrection(2) = SourceCorrection(2) + ( ( C2 - Comb ) + CompSrc(2) )
                          END IF
                          CompSrc(2) = Comb
                        ELSE
                          CompSrc(1) = CompSrc(1) + C1
                          CompSrc(2) = CompSrc(2) - C1
                        END IF
                      END DO
                    END IF
                  END DO
                END DO
              END IF
              IF ( Balanced_Enabled(iProc_IMD,iX) ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  IF ( Balanced_SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                  iS2        = 5 - iChiral
                  iOff1      = (iS1 - 1) * nE_G
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  DO iE2 = 1, nE_G
                    iES_2      = (iS2 - 1) * nE_G + iE2
                    DnuB       = Balanced_CapDnu(iES_2,iX)
                    VacancyB   = One - DnuB
                    TB         = Balanced_Dnu_0(iES_2,iX)
                    VB         = Balanced_Vacancy(iES_2,iX)
                    DepartureB = Balanced_CapDeparture(iES_2,iX)
                    StB        = Balanced_InSterbenz(iES_2,iX)
                    IF ( Balanced_PreserveIMDProduction(iX) .AND. .NOT. StB ) THEN
                      RowSum = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                      !$OMP SIMD PRIVATE(iES_1,DnuA,VacancyA) REDUCTION(+:RowSum)
#endif
                      DO iE1 = 1, nE_G
                        iES_1    = iOff1 + iE1
                        DnuA     = Balanced_CapDnu(iES_1,iX)
                        VacancyA = One - DnuA
                        RowSum   = RowSum + ( ( Balanced_FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX) * VacancyA ) * VacancyB &
                                            + ( -Balanced_FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX) * DnuA ) * DnuB )
                      END DO
                      C1   = ChargeSign * RowSum
                      Comb = CompSrc(1) + C1
                      IF ( ABS( CompSrc(1) ) >= ABS( C1 ) ) THEN
                        SourceCorrection(1) = SourceCorrection(1) + ( ( CompSrc(1) - Comb ) + C1 )
                      ELSE
                        SourceCorrection(1) = SourceCorrection(1) + ( ( C1 - Comb ) + CompSrc(1) )
                      END IF
                      CompSrc(1) = Comb
                      C2   = -C1
                      Comb = CompSrc(2) + C2
                      IF ( ABS( CompSrc(2) ) >= ABS( C2 ) ) THEN
                        SourceCorrection(2) = SourceCorrection(2) + ( ( CompSrc(2) - Comb ) + C2 )
                      ELSE
                        SourceCorrection(2) = SourceCorrection(2) + ( ( C2 - Comb ) + CompSrc(2) )
                      END IF
                      CompSrc(2) = Comb
                    ELSE IF ( Balanced_PreserveIMDProduction(iX) ) THEN
                      DO iE1 = 1, nE_G
                        Gain = Balanced_FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                        Loss = Balanced_FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                        iES_1    = iOff1 + iE1
                        DnuA     = Balanced_CapDnu(iES_1,iX)
                        VacancyA = One - DnuA
                        IF ( Balanced_InSterbenz(iES_1,iX) ) THEN
                          DepartureA = Balanced_CapDeparture(iES_1,iX)
                          Val = ( ( -( Gain * VB * DepartureA ) - ( Loss * TB * DepartureA ) ) &
                                + ( -( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB ) - ( Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) ) ) &
                                + ( Gain * DepartureA * DepartureB - Loss * DepartureA * DepartureB )
                        ELSE
                          Val = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
                        END IF
                        C1   = ChargeSign * Val
                        Comb = CompSrc(1) + C1
                        IF ( ABS( CompSrc(1) ) >= ABS( C1 ) ) THEN
                          SourceCorrection(1) = SourceCorrection(1) + ( ( CompSrc(1) - Comb ) + C1 )
                        ELSE
                          SourceCorrection(1) = SourceCorrection(1) + ( ( C1 - Comb ) + CompSrc(1) )
                        END IF
                        CompSrc(1) = Comb
                        C2   = -C1
                        Comb = CompSrc(2) + C2
                        IF ( ABS( CompSrc(2) ) >= ABS( C2 ) ) THEN
                          SourceCorrection(2) = SourceCorrection(2) + ( ( CompSrc(2) - Comb ) + C2 )
                        ELSE
                          SourceCorrection(2) = SourceCorrection(2) + ( ( C2 - Comb ) + CompSrc(2) )
                        END IF
                        CompSrc(2) = Comb
                      END DO
                    ELSE
                      DO iE1 = 1, nE_G
                        Gain = Balanced_FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                        Loss = Balanced_FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                        iES_1    = iOff1 + iE1
                        DnuA     = Balanced_CapDnu(iES_1,iX)
                        VacancyA = One - DnuA
                        UseDep   = Balanced_InSterbenz(iES_1,iX) .AND. StB
                        IF ( UseDep ) THEN
                          DepartureA = Balanced_CapDeparture(iES_1,iX)
                          Val = ( ( -( Gain * VB * DepartureA ) - ( Loss * TB * DepartureA ) ) &
                                + ( -( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB ) - ( Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) ) ) &
                                + ( Gain * DepartureA * DepartureB - Loss * DepartureA * DepartureB )
                        ELSE
                          Val = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
                        END IF
                        CALL AccumulateIMDFamilySource( nES, iES_2, ChargeSign, Loss, &
                          Balanced_Dnu_0(iES_1,iX), TB, Balanced_Vacancy(iES_1,iX), VB, DnuA, DnuB, VacancyA, VacancyB, UseDep, &
                          Val, .FALSE., Balanced_Dnu_0_Coefficient(:,:,iX), Balanced_CoefficientCorrection(:,:,iX), &
                          CompSrc, SourceCorrection )
                      END DO
                    END IF
                  END DO
                END DO
              END IF
            END IF

            IF ( GroupTarget ) THEN
              CALL FinalizeFamilySource( nES, Balanced_Dnu_0(:,iX), Balanced_Dnu_0_Coefficient(:,:,iX), &
                                         Balanced_CoefficientCorrection(:,:,iX), CompSrc, SourceCorrection )
            END IF

            IF ( iPass == 2 ) THEN
              IF ( TotMuonResp > Zero .AND. FamilyCount(2) > 0 ) THEN
                MuonCorr              = ( dt * CompSrc(2) - MuonChange ) / ( One + TotMuonResp )
                MuonPropChg           = MuonChange + MuonCorr
                FamilyChargeChange(1) = FamilyChargeChange(1) + dt * CompSrc(1) + MuonResp(2) * MuonCorr
                FamilyChargeChange(2) = FamilyChargeChange(2) + MuonPropChg
                FamilyChargeChange(3) = FamilyChargeChange(3) + dt * CompSrc(3)
              ELSE
                FamilyChargeChange = FamilyChargeChange + dt * CompSrc
              END IF
              EXIT
            END IF

            Defect     = -dt * CompSrc
            GrpRes     = Zero
            GrpPopMeas = Zero
            DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
              iS      = Balanced_GroupSpecies(iLocal, iGroup, iX)
              iFamily = ( iS + 1 ) / 2
              DO iES = (iS - 1) * nE_G + 1, iS * nE_G
                Defect(iFamily) = Defect(iFamily) &
                  + Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * Balanced_ProposalConserved(1,iES,iX)
                GrpRes     = GrpRes     + Balanced_NumberWeight(iES,iX) * ABS( Balanced_RadiationResidual(1,iES,iX) )
                GrpPopMeas = GrpPopMeas + Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) * Balanced_CapDnu(iES,iX)
              END DO
            END DO

            IF ( ALL( Defect == Zero ) .AND. .NOT. ANY( MuonResp > Zero ) ) THEN
              FamilyChargeChange = FamilyChargeChange + dt * CompSrc
              EXIT
            END IF

            GrpRes = MAX( GrpRes, MAXVAL( ABS( Defect ) ) )
            DO iLocal = 1, Balanced_GroupSpeciesCount(iGroup,iX)
              iS = Balanced_GroupSpecies(iLocal, iGroup, iX)
              DO iES = (iS - 1) * nE_G + 1, iS * nE_G
                DnuFraction = Zero
                IF ( GrpPopMeas > Zero ) THEN
                  DnuFraction = Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) * Balanced_CapDnu(iES,iX) / GrpPopMeas
                END IF
                Balanced_NodeNumberWeight(iES,iX) = Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) &
                  * Balanced_Dnu(iES,iX) * ( One - Balanced_Dnu(iES,iX) ) + GrpRes * DnuFraction
                Balanced_NodeDirection(iES,iX) = Balanced_ChargeSign(iES) &
                  * ( Balanced_NodeNumberWeight(iES,iX) / Balanced_NumberWeight(iES,iX) ) / Balanced_NumberFactor(iES,iX)
              END DO
            END DO

            DO iFamily = 1, nTotalFamilies
              iLocal = FamilyCount(iFamily)
              IF ( iLocal == 0 ) CYCLE
              UseMatResp = ( iFamily == 2 .AND. MuonResp(1) > Zero )
              CALL BuildLeptonChargePath &
                ( iX, iLocal, Balanced_FamilyNode(1:iLocal,iFamily,iX), dt, Cap, &
                  UseMatResp, MuonResp(1), MuonChange, Balanced_DensityChange(1:iLocal,iX), &
                  Balanced_Breakpoint(1:2*iLocal+1,iFamily,iX), Balanced_ChargeValue(1:2*iLocal+1,iFamily,iX), &
                  Balanced_ChargeSlope(1:2*iLocal+2,iFamily,iX), Balanced_BreakpointNode(1:2*iLocal+1,iFamily,iX), &
                  Balanced_BreakpointCap(1:2*iLocal+1,iFamily,iX), Error )
              IF ( Error /= 0 ) THEN
                EvalReason = iReason_LeptonInvert
                EXIT
              END IF
            END DO
            IF ( Error /= 0 ) EXIT

            HasFlav        = Balanced_GroupHasFlavor(iGroup,iX)
            FlavorBound    = Zero
            FlavorOverflow = .FALSE.
            IF ( HasFlav .AND. .NOT. ( MuonResp(2) > Zero ) ) THEN
              DO iFlavor = 1, nFlavProcesses
                IF ( .NOT. Balanced_Enabled(FlavorProcessIDOf(iFlavor),iX) .OR. FlavorOverflow ) CYCLE
                DO iChiral = 1, 2
                  IF ( Balanced_SpeciesGroup(iChiral,iX) /= iGroup .OR. FlavorOverflow ) CYCLE
                  DO iE2 = 1, nE_G
                    IF ( FlavorOverflow ) EXIT
                    DO iE1 = 1, nE_G
                      BndTerm = MAX( Balanced_FlavorGain(iE1,iE2,iChiral,iFlavor,iX), &
                                     Balanced_FlavorLoss(iE1,iE2,iChiral,iFlavor,iX) )
                      IF ( BndTerm == Zero ) CYCLE
                      IF ( dt > One ) THEN
                        IF ( BndTerm > HUGE( One ) / dt ) THEN
                          FlavorBound    = HUGE( One )
                          FlavorOverflow = .TRUE.
                          EXIT
                        END IF
                      END IF
                      BndTerm = dt * BndTerm
                      IF ( BndTerm > HUGE( One ) - FlavorBound ) THEN
                        FlavorBound    = HUGE( One )
                        FlavorOverflow = .TRUE.
                        EXIT
                      END IF
                      FlavorBound = FlavorBound + BndTerm
                    END DO
                  END DO
                END DO
              END DO
            END IF

            ChargeParameter = Zero
            IF ( HasFlav ) THEN
              EvalReason = iReason_FlavorInvert
              ExchLo = MERGE( -HUGE( One ), -FlavorBound, MuonResp(2) > Zero )
              ExchHi = MERGE(  HUGE( One ),  FlavorBound, MuonResp(2) > Zero )
              IF ( .NOT. IsFiniteDP( ExchLo ) .OR. .NOT. IsFiniteDP( ExchHi ) ) THEN
                Error = 2
                EXIT
              END IF

              DO iFamily = 1, 2
                nBreakpoints = 2 * FamilyCount(iFamily) + 1
                IF ( FamilyCount(iFamily) == 0 ) THEN
                  Error = 2
                  EXIT
                END IF
                IF ( Balanced_ChargeSlope(1,iFamily,iX) == Zero ) THEN
                  IF ( iFamily == 1 ) ExchLo = MAX( ExchLo, Balanced_ChargeValue(1,iFamily,iX) )
                  IF ( iFamily == 2 ) ExchHi = MIN( ExchHi, -MuonChgFac * Balanced_ChargeValue(1,iFamily,iX) )
                END IF
                IF ( Balanced_ChargeSlope(nBreakpoints+1,iFamily,iX) == Zero ) THEN
                  IF ( iFamily == 1 ) ExchHi = MIN( ExchHi, Balanced_ChargeValue(nBreakpoints,iFamily,iX) )
                  IF ( iFamily == 2 ) ExchLo = MAX( ExchLo, -MuonChgFac * Balanced_ChargeValue(nBreakpoints,iFamily,iX) )
                END IF
              END DO
              IF ( Error /= 0 ) EXIT
              IF ( ExchLo > ExchHi ) THEN
                Error = 2
                EXIT
              END IF

              ! Single-call-site state machine evaluating flavor charge paths, Dnu, and
              ! flavor current across probe stages 0..5.
              CurExch         = MAX( ExchLo, MIN( Zero, ExchHi ) )
              ProbeStage      = 0
              ProbeExch       = CurExch
              ProbeRightLimit = .TRUE.
              WriteToRef      = .TRUE.
              SkipDnuCur      = .FALSE.
              FoundRoot       = .FALSE.
              ConstV          = Zero
              ExchDir         = One
              iE_Lo           = 1
              iE_Hi           = 2
              nCandBrk        = 0
              nFinBrk         = 0

              DO
                CALL InvertFlavorChargePaths &
                  ( FamilyCount, Balanced_Breakpoint(:,:,iX), Balanced_ChargeValue(:,:,iX), Balanced_ChargeSlope(:,:,iX), &
                    MuonChgFac, ProbeExch, ProbeRightLimit, ProbeLambda, LambdaSlope, Error )
                IF ( Error /= 0 ) EXIT

                IF ( .NOT. SkipDnuCur ) THEN
                  ! Evaluate flavor Dnu and optional muon source at ProbeLambda.
                  ProbeMuonSrc            = Zero
                  Balanced_DnuNext(:,iX)  = Zero
                  DO iFamily = 1, 2
                    DO iLocal = 1, FamilyCount(iFamily)
                      iES                   = Balanced_FamilyNode(iLocal, iFamily, iX)
                      UnboundedDnu          = Balanced_DnuProposal(iES,iX) + Balanced_NodeDirection(iES,iX) * ProbeLambda(iFamily)
                      Balanced_DnuNext(iES,iX) = MIN( Cap, MAX( Zero, UnboundedDnu ) )
                      IF ( MuonResp(2) > Zero .AND. iFamily == 2 ) THEN
                        LocalDeparture = Balanced_DnuNext(iES,iX) - Balanced_Dnu_0(iES,iX)
                        IF ( UnboundedDnu > Zero .AND. UnboundedDnu < Cap ) LocalDeparture = &
                          Balanced_ProposalDeparture(iES,iX) + Balanced_NodeDirection(iES,iX) * ProbeLambda(iFamily)
                        ProbeMuonSrc = ProbeMuonSrc &
                          - Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * Balanced_Chi(iES,iX) * LocalDeparture
                      END IF
                    END DO
                  END DO
                  IF ( MuonResp(2) > Zero ) ProbeMuonSrc = dt * ProbeMuonSrc
                  IF ( WriteToRef ) Balanced_DnuRef(:,iX) = Balanced_DnuNext(:,iX)

                  ! Evaluate shared electron-muon flavor current at Balanced_DnuNext(:,iX).
                  ProbeCur = Zero
                  DO iES = 1, MIN( 4 * nE_G, nES )
                    iFamily = ( (iES - 1) / nE_G + 2 ) / 2
                    Unb = Balanced_DnuProposal(iES,iX) + Balanced_NodeDirection(iES,iX) * ProbeLambda(iFamily)
                    IF ( Unb > Zero .AND. Unb < Cap ) THEN
                      Balanced_FlavorDeparture(iES,iX) = Balanced_ProposalDeparture(iES,iX) &
                        + Balanced_NodeDirection(iES,iX) * ProbeLambda(iFamily)
                    ELSE
                      Balanced_FlavorDeparture(iES,iX) = Balanced_DnuNext(iES,iX) - Balanced_Dnu_0(iES,iX)
                    END IF
                    Balanced_FlavorVacancy(iES,iX) = One - Balanced_DnuNext(iES,iX)
                    Balanced_InSterbenz(iES,iX)    = InSterbenzInterval( Balanced_DnuNext(iES,iX), Balanced_Dnu_0(iES,iX) )
                  END DO

                  IF ( Balanced_HasAnyFlavorScat(iX) ) THEN
                    DO iChiral = 1, 2
                      iS1 = iChiral
                      IF ( Balanced_SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                      iS2        = iChiral + 2
                      iOff1      = (iS1 - 1) * nE_G
                      ChargeSign = REAL( 3 - 2 * iChiral, DP )
                      LocalSum   = Zero
                      DO iE2 = 1, nE_G
                        iES_2    = (iS2 - 1) * nE_G + iE2
                        DnuB     = Balanced_DnuNext(iES_2,iX)
                        VacancyB = Balanced_FlavorVacancy(iES_2,iX)
                        StB      = Balanced_InSterbenz(iES_2,iX)
                        IF ( StB ) THEN
                          TB         = Balanced_Dnu_0(iES_2,iX)
                          VB         = Balanced_Vacancy(iES_2,iX)
                          DepartureB = Balanced_FlavorDeparture(iES_2,iX)
                          DO iE1 = 1, nE_G
                            Gain = Balanced_TotalFlavorScatGain(iE1,iE2,iChiral,iX)
                            Loss = Balanced_TotalFlavorScatLoss(iE1,iE2,iChiral,iX)
                            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                            iES_1 = iOff1 + iE1
                            IF ( Balanced_InSterbenz(iES_1,iX) ) THEN
                              DepA = Balanced_FlavorDeparture(iES_1,iX)
                              LocalSum = LocalSum + ( ( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB &
                                                      + Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) &
                                                    + ( -( Gain * TB * DepA ) - ( Loss * VB * DepA ) ) ) &
                                                    + ( -( Gain * DepA * DepartureB ) + Loss * DepA * DepartureB )
                            ELSE
                              LocalSum = LocalSum + ( Gain * DnuB ) * Balanced_FlavorVacancy(iES_1,iX) &
                                                  + ( -Loss * Balanced_DnuNext(iES_1,iX) ) * VacancyB
                            END IF
                          END DO
                        ELSE
                          sGain = Zero
                          sLoss = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                          !$OMP SIMD REDUCTION(+:sGain,sLoss)
#endif
                          DO iE1 = 1, nE_G
                            sGain = sGain + Balanced_TotalFlavorScatGain(iE1,iE2,iChiral,iX) * Balanced_FlavorVacancy(iOff1+iE1,iX)
                            sLoss = sLoss + Balanced_TotalFlavorScatLoss(iE1,iE2,iChiral,iX) * Balanced_DnuNext(iOff1+iE1,iX)
                          END DO
                          LocalSum = LocalSum + sGain * DnuB - sLoss * VacancyB
                        END IF
                      END DO
                      ProbeCur = ProbeCur + ChargeSign * LocalSum
                    END DO
                  END IF
                  IF ( Balanced_Enabled(iProc_IMD,iX) ) THEN
                    DO iChiral = 1, 2
                      iS1 = iChiral
                      IF ( Balanced_SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                      iS2        = 5 - iChiral
                      iOff1      = (iS1 - 1) * nE_G
                      ChargeSign = REAL( 3 - 2 * iChiral, DP )
                      LocalSum   = Zero
                      DO iE2 = 1, nE_G
                        iES_2    = (iS2 - 1) * nE_G + iE2
                        DnuB     = Balanced_DnuNext(iES_2,iX)
                        VacancyB = Balanced_FlavorVacancy(iES_2,iX)
                        StB      = Balanced_InSterbenz(iES_2,iX)
                        IF ( StB ) THEN
                          TB         = Balanced_Dnu_0(iES_2,iX)
                          VB         = Balanced_Vacancy(iES_2,iX)
                          DepartureB = Balanced_FlavorDeparture(iES_2,iX)
                          DO iE1 = 1, nE_G
                            Gain = Balanced_FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                            Loss = Balanced_FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                            iES_1 = iOff1 + iE1
                            IF ( Balanced_InSterbenz(iES_1,iX) ) THEN
                              DepA = Balanced_FlavorDeparture(iES_1,iX)
                              LocalSum = LocalSum + ( ( -( Gain * VB * DepA ) - ( Loss * TB * DepA ) ) &
                                                    + ( -( Gain * Balanced_Vacancy(iES_1,iX) * DepartureB ) &
                                                        - ( Loss * Balanced_Dnu_0(iES_1,iX) * DepartureB ) ) ) &
                                                    + ( Gain * DepA * DepartureB - Loss * DepA * DepartureB )
                            ELSE
                              LocalSum = LocalSum + ( Gain * Balanced_FlavorVacancy(iES_1,iX) ) * VacancyB &
                                                  + ( -Loss * Balanced_DnuNext(iES_1,iX) ) * DnuB
                            END IF
                          END DO
                        ELSE
                          sGain = Zero
                          sLoss = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                          !$OMP SIMD REDUCTION(+:sGain,sLoss)
#endif
                          DO iE1 = 1, nE_G
                            sGain = sGain + Balanced_FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX) * Balanced_FlavorVacancy(iOff1+iE1,iX)
                            sLoss = sLoss + Balanced_FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX) * Balanced_DnuNext(iOff1+iE1,iX)
                          END DO
                          LocalSum = LocalSum + sGain * VacancyB - sLoss * DnuB
                        END IF
                      END DO
                      ProbeCur = ProbeCur + ChargeSign * LocalSum
                    END DO
                  END IF
                END IF

                IF ( ProbeStage == 0 ) THEN
                  RefLambda  = ProbeLambda
                  CurVal     = ProbeCur
                  MuonSrcRef = ProbeMuonSrc
                  IF ( MuonResp(2) > Zero ) THEN
                    ConstV = CurExch - FlavorSourceWeight * dt * CurVal - MuonSrcW * ( MuonSrcRef - MuonChange )
                  ELSE
                    ConstV = CurExch - dt * CurVal
                  END IF
                  FoundRoot = ( ConstV == Zero )
                  IF ( FoundRoot ) THEN
                    ChargeParameter(1:2) = ProbeLambda
                    EXIT
                  END IF
                  ExchDir = MERGE( -One, One, ConstV > Zero )
                  EndExch = MERGE( ExchLo, ExchHi, ExchDir < Zero )
                  nB1     = 2 * FamilyCount(1) + 1
                  nB2     = 2 * FamilyCount(2) + 1
                  IF ( ExchDir > Zero ) THEN
                    i1 = 1
                    s1 = 1
                    i2 = nB2
                    s2 = -1
                  ELSE
                    i1 = nB1
                    s1 = -1
                    i2 = 1
                    s2 = 1
                  END IF

                  ! Merge the two monotone family breakpoint lists in O(nE_G) strictly inside (CurExch, EndExch).
                  nCandBrk                         = 1
                  Balanced_FlavorBreakpoints(1,iX) = CurExch
                  DO
                    Have1 = .FALSE.
                    DO WHILE ( i1 >= 1 .AND. i1 <= nB1 )
                      Val1 = Balanced_ChargeValue(i1,1,iX)
                      IF ( ExchDir > Zero ) THEN
                        IF ( Val1 <= CurExch ) THEN
                          i1 = i1 + s1
                        ELSE IF ( Val1 < EndExch ) THEN
                          Have1 = .TRUE.
                          EXIT
                        ELSE
                          i1 = nB1 + 1
                        END IF
                      ELSE
                        IF ( Val1 >= CurExch ) THEN
                          i1 = i1 + s1
                        ELSE IF ( Val1 > EndExch ) THEN
                          Have1 = .TRUE.
                          EXIT
                        ELSE
                          i1 = 0
                        END IF
                      END IF
                    END DO

                    Have2 = .FALSE.
                    DO WHILE ( i2 >= 1 .AND. i2 <= nB2 )
                      Val2 = -MuonChgFac * Balanced_ChargeValue(i2,2,iX)
                      IF ( ExchDir > Zero ) THEN
                        IF ( Val2 <= CurExch ) THEN
                          i2 = i2 + s2
                        ELSE IF ( Val2 < EndExch ) THEN
                          Have2 = .TRUE.
                          EXIT
                        ELSE
                          i2 = 0
                        END IF
                      ELSE
                        IF ( Val2 >= CurExch ) THEN
                          i2 = i2 + s2
                        ELSE IF ( Val2 > EndExch ) THEN
                          Have2 = .TRUE.
                          EXIT
                        ELSE
                          i2 = nB2 + 1
                        END IF
                      END IF
                    END DO

                    IF ( .NOT. Have1 .AND. .NOT. Have2 ) EXIT
                    IF ( Have1 .AND. Have2 ) THEN
                      Pick1 = MERGE( Val1 <= Val2, Val1 >= Val2, ExchDir > Zero )
                    ELSE
                      Pick1 = Have1
                    END IF
                    IF ( Pick1 ) THEN
                      BreakpointExchange = Val1
                      i1 = i1 + s1
                    ELSE
                      BreakpointExchange = Val2
                      i2 = i2 + s2
                    END IF
                    IF ( ( ExchDir > Zero .AND. BreakpointExchange > Balanced_FlavorBreakpoints(nCandBrk,iX) ) &
                         .OR. ( ExchDir < Zero .AND. BreakpointExchange < Balanced_FlavorBreakpoints(nCandBrk,iX) ) ) THEN
                      nCandBrk                                = nCandBrk + 1
                      Balanced_FlavorBreakpoints(nCandBrk,iX) = BreakpointExchange
                    END IF
                  END DO
                  IF ( ( ExchDir > Zero .AND. EndExch > Balanced_FlavorBreakpoints(nCandBrk,iX) ) &
                       .OR. ( ExchDir < Zero .AND. EndExch < Balanced_FlavorBreakpoints(nCandBrk,iX) ) ) THEN
                    nCandBrk                                = nCandBrk + 1
                    Balanced_FlavorBreakpoints(nCandBrk,iX) = EndExch
                  END IF

                  IF ( nCandBrk < 2 ) THEN
                    Error = 2
                    EXIT
                  END IF

                  iE_Lo           = 1
                  iE_Hi           = 2
                  ProbeStage      = 1
                  ProbeExch       = Balanced_FlavorBreakpoints(2,iX)
                  ProbeRightLimit = ( ExchDir > Zero )
                  WriteToRef      = .FALSE.
                  SkipDnuCur      = .FALSE.
                ELSE IF ( ProbeStage == 1 ) THEN
                  Lambda      = ProbeLambda
                  NextCur     = ProbeCur
                  MuonSrcNext = ProbeMuonSrc
                  IF ( MuonResp(2) > Zero ) THEN
                    ProbeConstr = ExchDir * ( ProbeExch - FlavorSourceWeight * dt * ProbeCur &
                                  - MuonSrcW * ( ProbeMuonSrc - MuonChange ) )
                  ELSE
                    ProbeConstr = ExchDir * ( ProbeExch - dt * ProbeCur )
                  END IF
                  IF ( .NOT. IsFiniteDP( ProbeConstr ) ) THEN
                    Error = 2
                    EXIT
                  END IF
                  NextConstr = ProbeConstr
                  IF ( NextConstr >= Zero ) THEN
                    FoundRoot       = .TRUE.
                    ProbeStage      = 4
                    ProbeExch       = Balanced_FlavorBreakpoints(1,iX)
                    ProbeRightLimit = ( ExchDir > Zero )
                    WriteToRef      = .TRUE.
                    SkipDnuCur      = .TRUE.
                  ELSE IF ( nCandBrk == 2 ) THEN
                    FoundRoot = .FALSE.
                    EXIT
                  ELSE
                    nFinBrk = nCandBrk
                    IF ( ABS( Balanced_FlavorBreakpoints(nCandBrk,iX) ) == HUGE( One ) .AND. nCandBrk >= 3 ) &
                      nFinBrk = nCandBrk - 1
                    IF ( nFinBrk > 2 ) THEN
                      ProbeStage      = 2
                      ProbeExch       = Balanced_FlavorBreakpoints(nFinBrk,iX)
                      ProbeRightLimit = ( ExchDir > Zero )
                      WriteToRef      = .FALSE.
                      SkipDnuCur      = .FALSE.
                    ELSE IF ( nFinBrk < nCandBrk ) THEN
                      iE_Lo           = nFinBrk
                      iE_Hi           = nCandBrk
                      FoundRoot       = .TRUE.
                      ProbeStage      = 4
                      ProbeExch       = Balanced_FlavorBreakpoints(iE_Lo,iX)
                      ProbeRightLimit = ( ExchDir > Zero )
                      WriteToRef      = .TRUE.
                      SkipDnuCur      = .FALSE.
                    ELSE
                      FoundRoot = .FALSE.
                      EXIT
                    END IF
                  END IF
                ELSE IF ( ProbeStage == 2 ) THEN
                  IF ( MuonResp(2) > Zero ) THEN
                    MidConstr = ExchDir * ( ProbeExch - FlavorSourceWeight * dt * ProbeCur &
                                - MuonSrcW * ( ProbeMuonSrc - MuonChange ) )
                  ELSE
                    MidConstr = ExchDir * ( ProbeExch - dt * ProbeCur )
                  END IF
                  IF ( .NOT. IsFiniteDP( MidConstr ) ) THEN
                    Error = 2
                    EXIT
                  END IF
                  IF ( MidConstr >= Zero ) THEN
                    iE_Lo = 2
                    iE_Hi = nFinBrk
                    IF ( iE_Hi - iE_Lo > 1 ) THEN
                      iMid            = ( iE_Lo + iE_Hi ) / 2
                      ProbeStage      = 3
                      ProbeExch       = Balanced_FlavorBreakpoints(iMid,iX)
                      ProbeRightLimit = ( ExchDir > Zero )
                      WriteToRef      = .FALSE.
                      SkipDnuCur      = .FALSE.
                    ELSE
                      FoundRoot       = .TRUE.
                      ProbeStage      = 4
                      ProbeExch       = Balanced_FlavorBreakpoints(iE_Lo,iX)
                      ProbeRightLimit = ( ExchDir > Zero )
                      WriteToRef      = .TRUE.
                      SkipDnuCur      = .FALSE.
                    END IF
                  ELSE IF ( nFinBrk < nCandBrk ) THEN
                    iE_Lo           = nFinBrk
                    iE_Hi           = nCandBrk
                    FoundRoot       = .TRUE.
                    ProbeStage      = 4
                    ProbeExch       = Balanced_FlavorBreakpoints(iE_Lo,iX)
                    ProbeRightLimit = ( ExchDir > Zero )
                    WriteToRef      = .TRUE.
                    SkipDnuCur      = .FALSE.
                  ELSE
                    FoundRoot = .FALSE.
                    EXIT
                  END IF
                ELSE IF ( ProbeStage == 3 ) THEN
                  IF ( MuonResp(2) > Zero ) THEN
                    MidConstr = ExchDir * ( ProbeExch - FlavorSourceWeight * dt * ProbeCur &
                                - MuonSrcW * ( ProbeMuonSrc - MuonChange ) )
                  ELSE
                    MidConstr = ExchDir * ( ProbeExch - dt * ProbeCur )
                  END IF
                  IF ( .NOT. IsFiniteDP( MidConstr ) ) THEN
                    Error = 2
                    EXIT
                  END IF
                  IF ( MidConstr >= Zero ) THEN
                    iE_Hi = iMid
                  ELSE
                    iE_Lo = iMid
                  END IF
                  IF ( iE_Hi - iE_Lo > 1 ) THEN
                    iMid      = ( iE_Lo + iE_Hi ) / 2
                    ProbeExch = Balanced_FlavorBreakpoints(iMid,iX)
                  ELSE
                    FoundRoot       = .TRUE.
                    ProbeStage      = 4
                    ProbeExch       = Balanced_FlavorBreakpoints(iE_Lo,iX)
                    ProbeRightLimit = ( ExchDir > Zero )
                    WriteToRef      = .TRUE.
                    SkipDnuCur      = .FALSE.
                  END IF
                ELSE IF ( ProbeStage == 4 ) THEN
                  RefLambda = ProbeLambda
                  CurExch   = Balanced_FlavorBreakpoints(iE_Lo,iX)
                  NextExch  = Balanced_FlavorBreakpoints(iE_Hi,iX)
                  IF ( SkipDnuCur ) THEN
                    EXIT
                  ELSE
                    CurVal          = ProbeCur
                    MuonSrcRef      = ProbeMuonSrc
                    ProbeStage      = 5
                    ProbeExch       = NextExch
                    ProbeRightLimit = ( ExchDir > Zero )
                    WriteToRef      = .FALSE.
                    SkipDnuCur      = .FALSE.
                  END IF
                ELSE
                  Lambda      = ProbeLambda
                  NextCur     = ProbeCur
                  MuonSrcNext = ProbeMuonSrc
                  EXIT
                END IF
              END DO
              IF ( Error /= 0 ) EXIT

              IF ( FoundRoot .AND. ConstV /= Zero ) THEN
                Balanced_DnuDelta(:,iX) = Zero
                DO iFamily = 1, 2
                  DO iLocal = 1, FamilyCount(iFamily)
                    iES     = Balanced_FamilyNode(iLocal,iFamily,iX)
                    UnbRef  = Balanced_DnuProposal(iES,iX) + Balanced_NodeDirection(iES,iX) * RefLambda(iFamily)
                    UnbNext = Balanced_DnuProposal(iES,iX) + Balanced_NodeDirection(iES,iX) * Lambda(iFamily)
                    Balanced_DnuDelta(iES,iX) = Balanced_DnuNext(iES,iX) - Balanced_DnuRef(iES,iX)
                    IF ( UnbRef >= Zero .AND. UnbRef <= Cap .AND. UnbNext >= Zero .AND. UnbNext <= Cap ) &
                      Balanced_DnuDelta(iES,iX) = Balanced_NodeDirection(iES,iX) * ( Lambda(iFamily) - RefLambda(iFamily) )
                  END DO
                END DO

                ! Exact finite linear and quadratic coefficients of shared flavor current on [0,1].
                LinCur  = Zero
                QuadCur = Zero
                IF ( Balanced_HasAnyFlavorScat(iX) ) THEN
                  DO iChiral = 1, 2
                    iS1 = iChiral
                    IF ( Balanced_SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                    iS2        = iChiral + 2
                    iOff1      = (iS1 - 1) * nE_G
                    ChargeSign = REAL( 3 - 2 * iChiral, DP )
                    LocalLin   = Zero
                    LocalQuad  = Zero
                    DO iE2 = 1, nE_G
                      iES_2    = (iS2 - 1) * nE_G + iE2
                      DnuB     = Balanced_DnuRef(iES_2,iX)
                      VacancyB = One - DnuB
                      ChargeB  = Balanced_DnuDelta(iES_2,iX)
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                      !$OMP SIMD PRIVATE(iES_1, DnuA, VacancyA, ChargeA, Gain, Loss) REDUCTION(+:LocalLin,LocalQuad)
#endif
                      DO iE1 = 1, nE_G
                        iES_1     = iOff1 + iE1
                        DnuA      = Balanced_DnuRef(iES_1,iX)
                        VacancyA  = One - DnuA
                        ChargeA   = Balanced_DnuDelta(iES_1,iX)
                        Gain      = Balanced_TotalFlavorScatGain(iE1,iE2,iChiral,iX)
                        Loss      = Balanced_TotalFlavorScatLoss(iE1,iE2,iChiral,iX)
                        LocalLin  = LocalLin  + ( -Gain * DnuB * ChargeA - Loss * VacancyB * ChargeA ) &
                                              + (  Gain * VacancyA * ChargeB + Loss * DnuA * ChargeB )
                        LocalQuad = LocalQuad + ( Loss - Gain ) * ChargeA * ChargeB
                      END DO
                    END DO
                    LinCur  = LinCur  + ChargeSign * LocalLin
                    QuadCur = QuadCur + ChargeSign * LocalQuad
                  END DO
                END IF
                IF ( Balanced_Enabled(iProc_IMD,iX) ) THEN
                  DO iChiral = 1, 2
                    iS1 = iChiral
                    IF ( Balanced_SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                    iS2        = 5 - iChiral
                    iOff1      = (iS1 - 1) * nE_G
                    ChargeSign = REAL( 3 - 2 * iChiral, DP )
                    LocalLin   = Zero
                    LocalQuad  = Zero
                    DO iE2 = 1, nE_G
                      iES_2    = (iS2 - 1) * nE_G + iE2
                      DnuB     = Balanced_DnuRef(iES_2,iX)
                      VacancyB = One - DnuB
                      ChargeB  = Balanced_DnuDelta(iES_2,iX)
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                      !$OMP SIMD PRIVATE(iES_1, DnuA, VacancyA, ChargeA, Gain, Loss) REDUCTION(+:LocalLin,LocalQuad)
#endif
                      DO iE1 = 1, nE_G
                        iES_1     = iOff1 + iE1
                        DnuA      = Balanced_DnuRef(iES_1,iX)
                        VacancyA  = One - DnuA
                        ChargeA   = Balanced_DnuDelta(iES_1,iX)
                        Gain      = Balanced_FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                        Loss      = Balanced_FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                        LocalLin  = LocalLin  + ( -Gain * VacancyB * ChargeA - Loss * DnuB * ChargeA ) &
                                              + ( -Gain * VacancyA * ChargeB - Loss * DnuA * ChargeB )
                        LocalQuad = LocalQuad + ( Gain - Loss ) * ChargeA * ChargeB
                      END DO
                    END DO
                    LinCur  = LinCur  + ChargeSign * LocalLin
                    QuadCur = QuadCur + ChargeSign * LocalQuad
                  END DO
                END IF

                ExchW        = NextExch - CurExch
                MuonDiffStep = Zero
                IF ( MuonResp(2) > Zero ) THEN
                  DO iLocal = 1, FamilyCount(2)
                    iES     = Balanced_FamilyNode(iLocal,2,iX)
                    UnbRef  = Balanced_DnuProposal(iES,iX) + Balanced_NodeDirection(iES,iX) * RefLambda(2)
                    UnbNext = Balanced_DnuProposal(iES,iX) + Balanced_NodeDirection(iES,iX) * Lambda(2)
                    BefVal  = MAX( Zero, UnbNext ) - MAX( Zero, UnbRef )
                    IF ( UnbRef >= Zero .AND. UnbNext >= Zero ) &
                      BefVal = Balanced_NodeDirection(iES,iX) * ( Lambda(2) - RefLambda(2) )
                    MuonDiffStep = MuonDiffStep &
                      + Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) * BefVal
                  END DO
                  ConstV     = ExchDir * ( CurExch - FlavorSourceWeight * dt * CurVal - MuonSrcW * ( MuonSrcRef - MuonChange ) )
                  LinV       = ExchDir * FlavorSourceWeight * ( ExchW - dt * LinCur ) &
                             - ExchDir * ( FlavorSourceWeight * MuonResp(2) ) * MuonDiffStep
                  QuadV      = -ExchDir * FlavorSourceWeight * dt * QuadCur
                  NextConstr = ExchDir * ( NextExch - FlavorSourceWeight * dt * NextCur - MuonSrcW * ( MuonSrcNext - MuonChange ) )
                ELSE
                  ConstV     = ExchDir * ( CurExch - dt * CurVal )
                  LinV       = ExchDir * ( ExchW - dt * LinCur )
                  QuadV      = -ExchDir * dt * QuadCur
                  NextConstr = ExchDir * ( NextExch - dt * NextCur )
                END IF

                IF ( .NOT. IsFiniteDP( ConstV ) .OR. .NOT. IsFiniteDP( LinV ) &
                     .OR. .NOT. IsFiniteDP( QuadV ) .OR. .NOT. IsFiniteDP( NextConstr ) ) THEN
                  Error = 2
                  EXIT
                END IF
                IF ( ConstV > Zero .OR. LinV <= Zero ) THEN
                  Error = 2
                  EXIT
                END IF
                IF ( NextConstr < Zero ) THEN
                  FoundRoot = .FALSE.
                ELSE
                  IF ( NextConstr == Zero ) THEN
                    RootFrac = One
                  ELSE
                    CALL SolveMonotoneChargeQuadratic( ConstV, LinV, QuadV, RootFrac, Error )
                    IF ( Error /= 0 ) EXIT
                  END IF
                  SelExch = CurExch + RootFrac * ExchW
                  CALL InvertFlavorChargePaths &
                    ( FamilyCount, Balanced_Breakpoint(:,:,iX), Balanced_ChargeValue(:,:,iX), Balanced_ChargeSlope(:,:,iX), &
                      MuonChgFac, SelExch, .TRUE., Lambda, LambdaSlope, Error )
                  IF ( Error /= 0 ) EXIT
                  ChargeParameter(1:2) = Lambda
                END IF
              END IF
              IF ( .NOT. FoundRoot ) THEN
                Error = 2
                EXIT
              END IF
            END IF

            DO iFamily = 1, nTotalFamilies
              nBreakpoints = 2 * FamilyCount(iFamily) + 1
              IF ( FamilyCount(iFamily) == 0 ) CYCLE
              IF ( .NOT. HasFlav .OR. iFamily == 3 ) THEN
                CALL InvertLeptonChargePath &
                  ( nBreakpoints, Balanced_Breakpoint(1:nBreakpoints,iFamily,iX), Balanced_ChargeValue(1:nBreakpoints,iFamily,iX), &
                    Balanced_ChargeSlope(1:nBreakpoints+1,iFamily,iX), Zero, .TRUE., ChargeParameter(iFamily), InvSlope, Piece, Error )
                IF ( Error /= 0 ) THEN
                  EvalReason = iReason_LeptonInvert
                  EXIT
                END IF
              END IF
              DO iLocal = 1, FamilyCount(iFamily)
                iES                            = Balanced_FamilyNode(iLocal,iFamily,iX)
                Balanced_DnuCorrection(iES,iX) = Balanced_NodeDirection(iES,iX) * ChargeParameter(iFamily)
                BefVal                         = Balanced_DnuProposal(iES,iX) + Balanced_DnuCorrection(iES,iX)
                IF ( BefVal < Zero ) THEN
                  Balanced_DnuCorrection(iES,iX) = -Balanced_DnuProposal(iES,iX)
                  BefVal                         = Zero
                END IF
                Balanced_CapDnu(iES,iX)       = MIN( Cap, BefVal )
                Balanced_CapDeparture(iES,iX) = Balanced_ProposalDeparture(iES,iX) + Balanced_DnuCorrection(iES,iX)
                IF ( BefVal >= Cap )  Balanced_CapDeparture(iES,iX) = Cap - Balanced_Dnu_0(iES,iX)
                IF ( BefVal == Zero ) Balanced_CapDeparture(iES,iX) = -Balanced_Dnu_0(iES,iX)
              END DO
            END DO
            IF ( Error /= 0 ) EXIT
          END DO ! iPass = 1, 2
          IF ( Error /= 0 ) EXIT
        END DO ! iGroup = 1, Balanced_nGroups(iX)

        ! 2. Reaction-free (EmAb-only) species node by node
        IF ( Error == 0 ) THEN
          DO iS = 1, nSpecies
            IF ( Balanced_SpeciesGroup(iS,iX) /= 0 ) CYCLE
            iFamily = ( iS + 1 ) / 2
            IF ( iFamily == 2 .AND. ANY( MuonResp > Zero ) ) THEN
              Error      = 2
              EvalReason = iReason_LeptonInvert
              EXIT
            END IF
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              Balanced_CapDnu(iES,iX) = MIN( Cap, Balanced_DnuProposal(iES,iX) )
              SingleDeparture         = Balanced_ProposalDeparture(iES,iX)
              IF ( Balanced_DnuProposal(iES,iX) >= Cap )  SingleDeparture = Cap - Balanced_Dnu_0(iES,iX)
              IF ( Balanced_DnuProposal(iES,iX) == Zero ) SingleDeparture = -Balanced_Dnu_0(iES,iX)
              CompSrc(1) = -Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * Balanced_Chi(iES,iX) * SingleDeparture
              Defect(1)  = Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * Balanced_ProposalConserved(1,iES,iX) &
                           - dt * CompSrc(1)
              IF ( Defect(1) == Zero ) THEN
                FamilyChargeChange(iFamily) = FamilyChargeChange(iFamily) + dt * CompSrc(1)
                CYCLE
              END IF
              GrpRes      = MAX( Balanced_NumberWeight(iES,iX) * ABS( Balanced_RadiationResidual(1,iES,iX) ), ABS( Defect(1) ) )
              DnuFraction = MERGE( One, Zero, Balanced_CapDnu(iES,iX) > Zero )
              Balanced_NodeNumberWeight(iES,iX) = Balanced_NumberWeight(iES,iX) * Balanced_NumberFactor(iES,iX) &
                * Balanced_Dnu(iES,iX) * ( One - Balanced_Dnu(iES,iX) ) + GrpRes * DnuFraction
              Balanced_NodeDirection(iES,iX) = Balanced_ChargeSign(iES) &
                * ( Balanced_NodeNumberWeight(iES,iX) / Balanced_NumberWeight(iES,iX) ) / Balanced_NumberFactor(iES,iX)

              SingleFamilyNode(1) = iES
              CALL BuildLeptonChargePath &
                ( iX, 1, SingleFamilyNode, dt, Cap, .FALSE., Zero, Zero, SingleActiveSlope, &
                  SingleBreak, SingleVal, SingleSlope, SingleBreakpointNode, SingleBreakCap, Error )
              IF ( Error /= 0 ) THEN
                EvalReason = iReason_LeptonInvert
                EXIT
              END IF
              CALL InvertLeptonChargePath( 3, SingleBreak, SingleVal, SingleSlope, Zero, .TRUE., &
                                           ChargeParameter(1), InvSlope, Piece, Error )
              IF ( Error /= 0 ) THEN
                EvalReason = iReason_LeptonInvert
                EXIT
              END IF
              Balanced_DnuCorrection(iES,iX) = Balanced_NodeDirection(iES,iX) * ChargeParameter(1)
              BefVal                         = Balanced_DnuProposal(iES,iX) + Balanced_DnuCorrection(iES,iX)
              IF ( BefVal < Zero ) THEN
                Balanced_DnuCorrection(iES,iX) = -Balanced_DnuProposal(iES,iX)
                BefVal                         = Zero
              END IF
              SingleDeparture = Balanced_ProposalDeparture(iES,iX) + Balanced_DnuCorrection(iES,iX)
              IF ( BefVal >= Cap )  SingleDeparture = Cap - Balanced_Dnu_0(iES,iX)
              IF ( BefVal == Zero ) SingleDeparture = -Balanced_Dnu_0(iES,iX)
              FamilyChargeChange(iFamily) = FamilyChargeChange(iFamily) &
                - dt * Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * Balanced_Chi(iES,iX) * SingleDeparture
            END DO
            IF ( Error /= 0 ) EXIT
          END DO
        END IF

        IF ( Error == 0 ) THEN
          ConservedMoment = Zero
          DensChg         = Zero
          DensAfter       = Zero
          DO iES = 1, nES
            ConservedCorrection                  = Balanced_ConservedDensityFactor(:,iES,iX) * Balanced_DnuCorrection(iES,iX)
            Balanced_ProposalConserved(:,iES,iX) = Balanced_ProposalConserved(:,iES,iX) + ConservedCorrection
            Balanced_ConservedFluxStep(:,iES,iX) = Balanced_ConservedFluxStep(:,iES,iX) + ConservedCorrection(2:4)
            IF ( Balanced_DnuProposal(iES,iX) + Balanced_DnuCorrection(iES,iX) == Zero ) THEN
              Balanced_ProposalConserved(:,iES,iX) = -Balanced_IncomingConserved(:,iES,iX)
              Balanced_ConservedFluxStep(:,iES,iX) = Balanced_ProposalConserved(2:4,iES,iX) - Balanced_ConservedChange(2:4,iES,iX)
            END IF
            Balanced_ProposalPrimitive(1,iES,iX)   = MAX( Zero, Balanced_DnuProposal(iES,iX) + Balanced_DnuCorrection(iES,iX) )
            Balanced_ProposalPrimitive(2:4,iES,iX) = Balanced_ProposalPrimitive(1,iES,iX) * Balanced_ProposalPrimitive(2:4,iES,iX)
            DensChg   = DensChg   + Balanced_EnergyWeight(iES,iX) * ( Balanced_DnuStep(iES,iX) + Balanced_DnuCorrection(iES,iX) )
            DensAfter = DensAfter + Balanced_EnergyWeight(iES,iX) * ( Balanced_DnuProposal(iES,iX) + Balanced_DnuCorrection(iES,iX) )
            ConservedMoment = ConservedMoment + Balanced_EnergyWeight(iES,iX) * Balanced_ConservedFluxStep(:,iES,iX)

            iFP0 = nConservedMoments * ( iES - 1 )
            Balanced_MapValue(iFP0 + 1, iX) = Balanced_ProposalConserved(1,iES,iX)
            Balanced_MapValue(iFP0 + 2, iX) = Balanced_ProposalConserved(2,iES,iX)
            Balanced_MapValue(iFP0 + 3, iX) = Balanced_ProposalConserved(3,iES,iX)
            Balanced_MapValue(iFP0 + 4, iX) = Balanced_ProposalConserved(4,iES,iX)
          END DO

          Balanced_MapValue(Balanced_FamilyOffset+1:Balanced_MomentumOffset, iX) = FamilyChargeChange(1:2)
          Balanced_MapValue(Balanced_MomentumOffset+1:Balanced_nVariables, iX)   = &
            Balanced_State(Balanced_MomentumOffset+1:Balanced_nVariables, iX) &
            + ( ConservedMoment + Beta * DensChg - Balanced_ResidualConservation(4:6,iX) ) / ( One + DensAfter )
          DO iComponent = 1, 3
            IF ( .NOT. Balanced_ActiveMatter(iComponent + 3, iX) ) &
              Balanced_MapValue(Balanced_MomentumOffset + iComponent, iX) = Zero
          END DO
          Balanced_MapChange(:,iX) = Balanced_MapValue(:,iX) - Balanced_State(:,iX)
        END IF
      END IF

      Balanced_WorkCounts(iWork_ConservedMapSolves,iX) = Balanced_WorkCounts(iWork_ConservedMapSolves,iX) + 1
      IF ( Error /= 0 ) THEN
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = EvalReason
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( ALL( Balanced_MapChange(:,iX) == Zero ) ) THEN
        Balanced_StatusCode(iX)  = 7
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = iReason_ZeroAdvance
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      Balanced_CandidateStep(:,iX) = Balanced_MapChange(:,iX)
    END DO
  END SUBROUTINE BalancedStage_UpdateLeptonMomentum_Range


  SUBROUTINE BalancedStage_AdvanceStep_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
      V_Max, MaxRecoveryIterations )
    ! Kernel 4 (host launcher): unified single-C2P constrained Anderson advance for
    ! iX = iX_Start..iX_End with a single RecoverPrimitiveState call site.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max

    INTEGER  :: iX, Error, FailReason, iES, iS, iField, iCol, iFP, iFP0, iFirst, iLast
    INTEGER  :: iStepPhase, HistoryIndex, RecIters, iFamily, iC, TestStatus, CheckErr, RefLeptonTest(3)
    LOGICAL  :: WasInitialHistory, UseFixedPointState
    LOGICAL  :: AllowZeroAcc, UseFixedPointMap, ConsPass
    REAL(DP) :: CandidateT, TempGuess, MapT
    REAL(DP) :: StepFrac, NextFrac, RecT, RefLeptonResidual(3), RefLeptonInventory(3), LeptonRes(3), LeptonInv(3)
    REAL(DP) :: SpeciesDenominator, ImpProdScale, MomScale, MomNorm, CoefficientFraction
    REAL(DP) :: RowMax, RowTerm, RowSumSq, AlphaCol
    REAL(DP) :: NAnchor(4), NStep(4), NEnd(4), ScaleT, FluxNorm, Margin, Outward, Offsets(2), Changes(2)

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( Error, FailReason, iES, iS, iField, iCol, iFP, iFP0, iFirst, iLast, &
    !$OMP          iStepPhase, HistoryIndex, RecIters, iFamily, iC, TestStatus, CheckErr, &
    !$OMP          RefLeptonTest, WasInitialHistory, UseFixedPointState, &
    !$OMP          AllowZeroAcc, UseFixedPointMap, ConsPass, CandidateT, TempGuess, &
    !$OMP          MapT, StepFrac, NextFrac, &
    !$OMP          RecT, RefLeptonResidual, RefLeptonInventory, LeptonRes, LeptonInv, &
    !$OMP          SpeciesDenominator, ImpProdScale, MomScale, MomNorm, CoefficientFraction, &
    !$OMP          RowMax, RowTerm, RowSumSq, AlphaCol, NAnchor, NStep, NEnd, ScaleT, FluxNorm, &
    !$OMP          Margin, Outward, Offsets, Changes ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
    !$OMP               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( Error, FailReason, iES, iS, iField, iCol, iFP, iFP0, iFirst, iLast, &
    !$ACC          iStepPhase, HistoryIndex, RecIters, iFamily, iC, TestStatus, CheckErr, &
    !$ACC          RefLeptonTest, WasInitialHistory, UseFixedPointState, &
    !$ACC          AllowZeroAcc, UseFixedPointMap, ConsPass, CandidateT, TempGuess, &
    !$ACC          MapT, StepFrac, NextFrac, &
    !$ACC          RecT, RefLeptonResidual, RefLeptonInventory, LeptonRes, LeptonInv, &
    !$ACC          SpeciesDenominator, ImpProdScale, MomScale, MomNorm, CoefficientFraction, &
    !$ACC          RowMax, RowTerm, RowSumSq, AlphaCol, NAnchor, NStep, NEnd, ScaleT, FluxNorm, &
    !$ACC          Margin, Outward, Offsets, Changes ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
    !$ACC               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#endif
    DO iX = iX_Start, iX_End
      IF ( Balanced_PointStatus(iX) /= 1 ) CYCLE

      CandidateT        = Balanced_PhysicalT(iX)
      WasInitialHistory = ( Balanced_nHistoryPoint(iX) == 0 )
      Error             = 0
      FailReason        = iReason_None

      ! Two-phase loop sharing one RecoverPrimitiveState call site:
      !   Phase 1 (always): raw-map midpoint admissibility restriction (C2P + EOS) so
      !     Balanced_MapValue is verified admissible before entering Anderson history
      !     or serving as the Phase-2 anchor.
      !   Phase 2 (when .NOT. WasInitialHistory): constrained Anderson acceleration
      !     anchored at the verified Balanced_MapValue.
      DO iStepPhase = 1, 2
        IF ( iStepPhase == 1 ) THEN
          FailReason       = iReason_RestrictFailed
          AllowZeroAcc     = .FALSE.
          UseFixedPointMap = .TRUE.
          TempGuess        = CandidateT
        ELSE
          FailReason         = iReason_AndersonFailed
          UseFixedPointState = .FALSE.

          IF ( Balanced_nHistoryPoint(iX) == Balanced_nHistory ) THEN
            DO iCol = 1, Balanced_nHistory - 1
              DO iFP = 1, Balanced_nVariables
                Balanced_HistoryValue(iFP,iCol,iX)  = Balanced_HistoryValue(iFP,iCol+1,iX)
                Balanced_HistoryChange(iFP,iCol,iX) = Balanced_HistoryChange(iFP,iCol+1,iX)
              END DO
            END DO
            Balanced_nHistoryPoint(iX) = Balanced_nHistoryPoint(iX) - 1
          END IF

          Balanced_nHistoryPoint(iX) = Balanced_nHistoryPoint(iX) + 1
          HistoryIndex               = Balanced_nHistoryPoint(iX)
          DO iFP = 1, Balanced_nVariables
            Balanced_HistoryValue(iFP,HistoryIndex,iX)  = Balanced_MapValue(iFP,iX)
            Balanced_HistoryChange(iFP,HistoryIndex,iX) = Balanced_MapChange(iFP,iX)
          END DO
          IF ( HistoryIndex == 1 ) THEN
            DO iFP = 1, Balanced_nVariables
              Balanced_State(iFP,iX) = Balanced_MapValue(iFP,iX)
            END DO
            UseFixedPointState = .TRUE.
          END IF

          IF ( .NOT. UseFixedPointState ) THEN
            DO iFP = 1, Balanced_nVariables
              Balanced_RowScale(iFP,iX) = Zero
            END DO
            DO iS = 1, nSpecies
              iFirst = ( iS - 1 ) * nE_G + 1
              iLast  = iS * nE_G
              RowMax = Zero
              DO iES = iFirst, iLast
                RowTerm = SQRT( Balanced_NumberWeight(iES,iX) )
                Balanced_RowScale((iES-1)*nConservedMoments + 1, iX) = RowTerm
                RowTerm = RowTerm * dt * Balanced_Production(iES,iX) / ( One + dt * Balanced_Relaxation(iES,iX) )
                Balanced_RowScale((iES-1)*nConservedMoments + 2, iX) = RowTerm
                IF ( ABS( RowTerm ) > RowMax ) RowMax = ABS( RowTerm )
              END DO
              IF ( RowMax == Zero ) THEN
                ImpProdScale = Zero
              ELSE
                RowSumSq = Zero
                DO iES = iFirst, iLast
                  RowTerm  = Balanced_RowScale((iES-1)*nConservedMoments + 2, iX) / RowMax
                  RowSumSq = RowSumSq + RowTerm * RowTerm
                END DO
                ImpProdScale = RowMax * SQRT( RowSumSq )
              END IF
              SpeciesDenominator = MAX( Balanced_SpeciesScale(iS,iX), ImpProdScale )
              DO iES = iFirst, iLast
                RowTerm = SpeciesDenominator / Balanced_RowScale((iES-1)*nConservedMoments + 1, iX)
                Balanced_RowScale((iES-1)*nConservedMoments+1:iES*nConservedMoments, iX) = RowTerm
              END DO
            END DO

            DO iField = 1, nActiveFamilies
              Balanced_RowScale(Balanced_FamilyOffset+iField,iX) = MAX( Balanced_SourceScale(iField,iX), &
                ABS( Balanced_State(Balanced_FamilyOffset+iField,iX) ) )
            END DO

            MomScale = MAXVAL( Balanced_ResidualConservationInventory(5:7,iX) )
            DO iCol = 1, HistoryIndex
              MomNorm  = ComputeFluxNorm_Scalar( Balanced_HistoryValue(Balanced_MomentumOffset+1:Balanced_nVariables,iCol,iX) )
              MomScale = MAX( MomScale, MomNorm )
              MomNorm  = ComputeFluxNorm_Scalar( Balanced_HistoryChange(Balanced_MomentumOffset+1:Balanced_nVariables,iCol,iX) )
              MomScale = MAX( MomScale, MomNorm )
            END DO
            Balanced_RowScale(Balanced_MomentumOffset+1:Balanced_nVariables,iX) = MomScale

            DO iFP = 1, Balanced_nVariables
              IF ( Balanced_RowScale(iFP,iX) == Zero ) THEN
                IF ( ANY( Balanced_HistoryChange(iFP,1:HistoryIndex,iX) /= Zero ) ) THEN
                  Error = 2
                  EXIT
                END IF
              END IF
            END DO
            IF ( Error /= 0 ) EXIT

            CALL SolveLS_FP_Scaled_Point &
              ( Balanced_nVariables, Balanced_nHistory, HistoryIndex, Balanced_RowScale(:,iX), &
                Balanced_HistoryChange(:,:,iX), Balanced_HistoryValue(:,:,iX), Balanced_AndersonA(:,:,iX), &
                Balanced_AndersonB(:,iX), Balanced_AndersonAlpha(:,iX), Balanced_CandidateStep(:,iX), Error )
            IF ( Error /= 0 ) EXIT

            DO iFP = 1, Balanced_nVariables
              Balanced_AdmissibleState(iFP,iX) = Balanced_MapValue(iFP,iX)
              Balanced_CandidateStep(iFP,iX)   = Zero
            END DO
            DO iCol = 1, HistoryIndex - 1
              AlphaCol = Balanced_AndersonAlpha(iCol,iX)
              DO iFP = 1, Balanced_nVariables
                Balanced_CandidateStep(iFP,iX) = Balanced_CandidateStep(iFP,iX) &
                  + AlphaCol * ( Balanced_HistoryValue(iFP,iCol,iX) - Balanced_MapValue(iFP,iX) )
              END DO
            END DO

            ! Clamp common Anderson coefficient ray to the native lower flux cone.
            CoefficientFraction = One
            DO iES = 1, Balanced_nES
              iFP0    = nConservedMoments * ( iES - 1 ) + 1
              NAnchor = Balanced_IncomingConserved(:,iES,iX) + Balanced_AdmissibleState(iFP0:iFP0+3,iX)
              NStep   = Balanced_CandidateStep(iFP0:iFP0+3,iX)
              CALL VectorNorm2_Kernel( 3, NAnchor(2:4), 1, FluxNorm )
              IF ( .NOT. ( NAnchor(1) >= FluxNorm ) ) THEN
                Error = 2
                EXIT
              END IF

              Margin = NAnchor(1) - FluxNorm
              ScaleT = MAX( MAXVAL( ABS( NAnchor ) ), MAXVAL( ABS( NStep ) ) )
              IF ( ScaleT == Zero ) CYCLE
              Margin  = Margin  / ScaleT
              NAnchor = NAnchor / ScaleT
              NStep   = NStep   / ScaleT
              NEnd    = NAnchor + NStep
              CALL VectorNorm2_Kernel( 3, NEnd(2:4), 1, FluxNorm )
              IF ( NEnd(1) >= FluxNorm ) CYCLE

              IF ( ALL( NAnchor(3:4) == Zero ) .AND. ALL( NStep(3:4) == Zero ) ) THEN
                Offsets(1) = NAnchor(1) - NAnchor(2)
                Offsets(2) = NAnchor(1) + NAnchor(2)
                Changes(1) = NStep(1)   - NStep(2)
                Changes(2) = NStep(1)   + NStep(2)
                DO iC = 1, 2
                  IF ( Changes(iC) < Zero ) CoefficientFraction = MIN( CoefficientFraction, Offsets(iC) / ( -Changes(iC) ) )
                END DO
              ELSE
                CALL VectorNorm2_Kernel( 3, NStep(2:4), 1, Outward )
                Outward = Outward - NStep(1)
                IF ( Outward > Zero ) CoefficientFraction = MIN( CoefficientFraction, Margin / Outward )
              END IF
            END DO
            IF ( Error /= 0 ) EXIT
            IF ( CoefficientFraction > Zero .AND. CoefficientFraction < One ) &
              CoefficientFraction = NEAREST( CoefficientFraction, -One )

            IF ( CoefficientFraction == Zero ) THEN
              DO iFP = 1, Balanced_nVariables
                Balanced_State(iFP,iX) = Balanced_MapValue(iFP,iX)
              END DO
              UseFixedPointState = .TRUE.
            ELSE
              DO iFP = 1, Balanced_nVariables
                Balanced_CandidateStep(iFP,iX) = CoefficientFraction * Balanced_CandidateStep(iFP,iX)
              END DO
              IF ( ALL( Balanced_AdmissibleState(:,iX) + Balanced_CandidateStep(:,iX) == Balanced_AdmissibleState(:,iX) ) ) THEN
                DO iFP = 1, Balanced_nVariables
                  Balanced_State(iFP,iX)         = Balanced_MapValue(iFP,iX)
                  Balanced_CandidateStep(iFP,iX) = Zero
                END DO
                UseFixedPointState = .TRUE.
              END IF
            END IF
          END IF

          IF ( UseFixedPointState ) EXIT
          MapT             = Balanced_GuessT(iX)
          AllowZeroAcc     = .TRUE.
          UseFixedPointMap = .FALSE.
          TempGuess        = MapT
        END IF

        ! Shared single-call-site admissibility restriction and RecoverPrimitiveState block.
        Balanced_PhysicalT(iX) = TempGuess
        StepFrac               = One
        RefLeptonTest          = 0
        IF ( AllowZeroAcc ) THEN
          CALL ComputeLeptonConservation( nE_G, nSpecies, Balanced_NumberWeight(:,iX), &
                                          Balanced_AdmissibleState(:,iX), RefLeptonResidual, RefLeptonInventory )
          DO iFamily = 1, nSpecies / 2
            CALL CheckConservation( RefLeptonResidual(iFamily), RefLeptonInventory(iFamily), RefLeptonTest(iFamily), Error )
            IF ( Error /= 0 ) EXIT
          END DO
        END IF

        IF ( Error == 0 ) THEN
          DO
            IF ( UseFixedPointMap .AND. StepFrac == One ) THEN
              DO iFP = 1, Balanced_nVariables
                Balanced_State(iFP,iX) = Balanced_MapValue(iFP,iX)
              END DO
            ELSE
              DO iFP = 1, Balanced_nVariables
                Balanced_State(iFP,iX) = Balanced_AdmissibleState(iFP,iX) + StepFrac * Balanced_CandidateStep(iFP,iX)
              END DO
            END IF
            Balanced_WorkCounts(iWork_AdmissibilityProbes,iX) = Balanced_WorkCounts(iWork_AdmissibilityProbes,iX) + 1
            Balanced_PhysicalT(iX) = TempGuess
            Error                  = 0

            IF ( AllowZeroAcc ) THEN
              CALL ComputeLeptonConservation( nE_G, nSpecies, Balanced_NumberWeight(:,iX), &
                                              Balanced_State(:,iX), LeptonRes, LeptonInv )
              ConsPass = .TRUE.
              DO iFamily = 1, nSpecies / 2
                CALL CheckConservation( LeptonRes(iFamily), LeptonInv(iFamily), TestStatus, CheckErr )
                IF ( CheckErr /= 0 ) THEN
                  ConsPass = .FALSE.
                  EXIT
                END IF
                IF ( TestStatus == 1 ) CYCLE
                IF ( RefLeptonTest(iFamily) == 1 .OR. ABS( LeptonRes(iFamily) ) > ABS( RefLeptonResidual(iFamily) ) ) THEN
                  ConsPass = .FALSE.
                  EXIT
                END IF
              END DO
              IF ( .NOT. ConsPass ) Error = 2
            END IF
            IF ( Error == 0 ) THEN
              TempGuess = Balanced_PhysicalT(iX)
              CALL RecoverPrimitiveState &
                ( iX, nE_G, nSpecies, Cap, Balanced_D_In(iX), Balanced_Ye_In(iX), Balanced_Ym_In(iX), &
                  Balanced_E_In(iX), Balanced_V_In(:,iX), &
                  Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
                  ( UseFixedPointMap .AND. StepFrac == One ), &
                  Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), Balanced_PhysicalV(:,iX), &
                  Balanced_PhysicalE(iX), Balanced_MatterTransfer(:,iX), Balanced_CandidateLimitingMoments(:,iX), &
                  RecIters, Error )
              Balanced_WorkCounts(iWork_RecoverySteps,iX) = Balanced_WorkCounts(iWork_RecoverySteps,iX) + RecIters
              IF ( Error == 0 ) THEN
                CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
                  ( Balanced_D_In(iX), Balanced_PhysicalE(iX), Balanced_PhysicalYe(iX), Balanced_PhysicalYm(iX), &
                    Balanced_PhysicalT(iX), TempGuess, Error )
                IF ( Error == 0 ) THEN
                  Balanced_State(Balanced_MomentumOffset+1:Balanced_nVariables, iX) = Balanced_MatterTransfer(4:6, iX)
                END IF
              ELSE
                Balanced_PhysicalT(iX) = Zero
              END IF
              RecT = Balanced_PhysicalT(iX)
            END IF

            IF ( Error == 0 ) THEN
              IF ( ALL( Balanced_State(:,iX) == Balanced_AdmissibleState(:,iX) ) &
                   .AND. ANY( Balanced_CandidateStep(:,iX) /= Zero ) .AND. .NOT. AllowZeroAcc ) THEN
                Error = 2
              ELSE
                DO iFP = 1, Balanced_nVariables
                  Balanced_CandidateStep(iFP,iX) = Balanced_State(iFP,iX) - Balanced_AdmissibleState(iFP,iX)
                END DO
                IF ( ALL( Balanced_State(:,iX) == Balanced_AdmissibleState(:,iX) ) ) Balanced_CandidateStep(:,iX) = Zero
                Balanced_GuessT(iX)    = RecT
                Balanced_PhysicalT(iX)    = RecT
                Balanced_HasGuessT(iX) = .TRUE.
              END IF
              EXIT
            END IF

            Balanced_WorkCounts(iWork_AdmissibilityRejections,iX) = Balanced_WorkCounts(iWork_AdmissibilityRejections,iX) + 1
            NextFrac = Half * StepFrac
            IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. ALL( Balanced_State(:,iX) == Balanced_AdmissibleState(:,iX) ) ) THEN
              Error = 2
              EXIT
            END IF
            StepFrac = NextFrac
          END DO
        END IF

        IF ( Error /= 0 ) EXIT

        IF ( iStepPhase == 1 ) THEN
          Balanced_MapValue(:,iX)  = Balanced_State(:,iX)
          Balanced_MapChange(:,iX) = Balanced_CandidateStep(:,iX)
          IF ( WasInitialHistory ) THEN
            Balanced_HistoryValue(:,1,iX)  = Balanced_MapValue(:,iX)
            Balanced_HistoryChange(:,1,iX) = Balanced_MapChange(:,iX)
            Balanced_nHistoryPoint(iX)     = 1
            EXIT
          ELSE
            Balanced_State(:,iX) = Balanced_AdmissibleState(:,iX)
          END IF
        ELSE
          EXIT
        END IF
      END DO

      IF ( Error /= 0 ) THEN
        Balanced_StatusCode(iX)  = Error
        Balanced_StageCode(iX)      = iStage_BalancedStage
        Balanced_ReasonCode(iX)  = FailReason
        Balanced_PointStatus(iX) = -1
        CYCLE
      END IF

      Balanced_InitialEvaluation(iX)        = .FALSE.
      Balanced_IterCount(iX)                = Balanced_IterCount(iX) + 1
      Balanced_WorkCounts(iWork_Updates,iX) = Balanced_WorkCounts(iWork_Updates,iX) + 1
    END DO
  END SUBROUTINE BalancedStage_AdvanceStep_Range


  SUBROUTINE BalancedStage_CollectProcessDiag_Host( iX, nE_G, nSpecies )
    ! Host-only optional per-process diagnostic source collection (CollectProcessSources=.TRUE.).
    INTEGER, INTENT(in) :: iX, nE_G, nSpecies

    INTEGER :: iDiagnosticPoint, iMuonPoint, Error

    IF ( .NOT. Balanced_HasDiagnostics ) RETURN
    iDiagnosticPoint = MERGE( iX, 1, Balanced_HasDiagnostics )
    iMuonPoint       = MERGE( iX, 1, Balanced_nMuonPoints > 1 )
    Balanced_SourceByProcess(:,:,iDiagnosticPoint)           = Zero
    Balanced_SpectralSourceByProcess(:,:,:,iDiagnosticPoint) = Zero
    IF ( Balanced_RatesReady(iX) .AND. Balanced_ValuesReady(iX) ) THEN
      CALL ComputeCollisionSources_ProcessDiag &
        ( nE_G, nSpecies, Balanced_Enabled(:,iX), Balanced_NumberWeight(:,iX), Balanced_EnergyWeight(:,iX), &
          Balanced_Dnu_0(:,iX), Balanced_Vacancy(:,iX), Balanced_DnuDeparture(:,iX), Balanced_Inu(:,:,iX), &
          Balanced_Dnu(:,iX), Balanced_ActiveVacancy(:,iX), &
          Balanced_Chi(:,iX), Balanced_Sigma(:,iX), &
          Balanced_ScatGain(:,:,:,:,iDiagnosticPoint), Balanced_ScatLoss(:,:,:,:,iDiagnosticPoint), &
          Balanced_PairGain(:,:,:,:,iDiagnosticPoint), Balanced_PairLoss(:,:,:,:,iDiagnosticPoint), &
          Balanced_FlavorGain(:,:,:,:,iMuonPoint), Balanced_FlavorLoss(:,:,:,:,iMuonPoint), &
          Balanced_SigmaByProcess(:,:,iDiagnosticPoint), &
          Balanced_SourceByProcess(:,:,iDiagnosticPoint), &
          Balanced_SpectralSourceByProcess(:,:,:,iDiagnosticPoint), Error )
    END IF
  END SUBROUTINE BalancedStage_CollectProcessDiag_Host


  SUBROUTINE BalancedStage_Finalize_Point( iX, nE_G, nSpecies, CollectProcessSources )
    ! Finalize a single point: append within-stage radiation limiting increments
    ! and (on host only) collect optional per-process diagnostics.
    INTEGER, INTENT(in) :: iX, nE_G, nSpecies
    LOGICAL, INTENT(in) :: CollectProcessSources

    IF ( CollectProcessSources .AND. Balanced_HasDiagnostics ) THEN
      CALL BalancedStage_CollectProcessDiag_Host( iX, nE_G, nSpecies )
    END IF

    IF ( Balanced_PointStatus(iX) == 2 ) THEN
      Balanced_LimitedConservedOut(:,:,iX) = Balanced_LimitedConservedOut(:,:,iX) + Balanced_CandidateLimitedConserved(:,:,iX)
      Balanced_LimitingMoments(:,iX)       = Balanced_LimitingMoments(:,iX) + Balanced_CandidateLimitingMoments(:,iX)
    END IF
  END SUBROUTINE BalancedStage_Finalize_Point


  SUBROUTINE RecoverPrimitiveState &
    ( iX, nE_G, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, UseProposalHint, &
      PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandidateLimitingMoments, LastRecoverySteps, Error )
    ! Recover primitive radiation and matter state (Ye, Ym, V, E) from Balanced_State(:,iX)
    ! via original Anderson C2P, exact finite momentum-balance projection on active velocity
    ! components, and exact finite energy conservation (sec:couplednative). Temperature
    ! inversion T(D_In, PhysE, PhysYe, PhysYm) is owned by the caller so each stage has a
    ! single EOS inversion site.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in)    :: UseProposalHint
    REAL(DP), INTENT(out)   :: PhysYe, PhysYm, PhysV(3), PhysE, MatterTransfer(6), CandidateLimitingMoments(7)
    INTEGER,  INTENT(out)   :: LastRecoverySteps, Error

    INTEGER  :: iES, iFP0, iS, iFamily, nES, NodeIters, NodeErr, iPass, iPolish, iC, MomTest, MomErr
    LOGICAL  :: NeedMomBalance
    REAL(DP) :: FamilyChangeLoc(2), MomChg(3)
    REAL(DP) :: ConservedCandidate(4), Beta(3), BetaNorm, FluxNorm, CapFrac, EnergyChg, CompSum, ChargeSign
    REAL(DP) :: PBefore(3,3), PLoss(3,3), PrimitiveLoss(4), LimitedExchange(4), PrimitiveGuess(4)
    REAL(DP) :: IntMom(3), MomInv(3), MomRes(3), dMom(3), ExchMom(3), RadDensSum, PrimChgD, MomPass1(3)
    ! Warm-start C2P only when prior D is within [1/4, 4] of ConservedCandidate(1).
    REAL(DP), PARAMETER :: WarmStartLowerRatio = 0.25_DP
    REAL(DP), PARAMETER :: WarmStartUpperRatio = 4.0_DP
    ! Maximum algebraic polish iterations on the fixed-I_after momentum identity
    ! to guarantee exact 128*EPSILON conservation on Iteration 1.
    INTEGER,  PARAMETER :: MaxMomentumPolishIterations = 6

    nES = nE_G * nSpecies
    DO iES = 1, nES
      iFP0 = nConservedMoments * ( iES - 1 )
      Balanced_ConservedChange(1,iES,iX) = Balanced_State(iFP0 + 1, iX)
      Balanced_ConservedChange(2,iES,iX) = Balanced_State(iFP0 + 2, iX)
      Balanced_ConservedChange(3,iES,iX) = Balanced_State(iFP0 + 3, iX)
      Balanced_ConservedChange(4,iES,iX) = Balanced_State(iFP0 + 4, iX)
    END DO

    FamilyChangeLoc(1) = Balanced_State(Balanced_FamilyOffset + 1, iX)
    FamilyChangeLoc(2) = Balanced_State(Balanced_FamilyOffset + 2, iX)
    MomChg(1)          = Balanced_State(Balanced_MomentumOffset + 1, iX)
    MomChg(2)          = Balanced_State(Balanced_MomentumOffset + 2, iX)
    MomChg(3)          = Balanced_State(Balanced_MomentumOffset + 3, iX)

    Error                                      = 1
    LastRecoverySteps                          = 0
    MatterTransfer                             = Zero
    PhysYe                                     = Zero
    PhysYm                                     = Zero
    PhysV                                      = Zero
    PhysE                                      = Zero
    CandidateLimitingMoments                   = Zero
    Balanced_CandidateLimitedConserved(:,:,iX) = Zero

    MatterTransfer(1:2) = FamilyChangeLoc
    PhysYe              = Ye_In - FamilyChangeLoc(1)
    PhysYm              = Ym_In - FamilyChangeLoc(2)

    CompSum = PhysYe + PhysYm
    IF ( PhysYe < Ye_Min .OR. PhysYe > Ye_Max &
         .OR. PhysYm < Ym_Min .OR. PhysYm > Ym_Max &
         .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max ) RETURN

    DO iPass = 1, 2
      Beta     = V_In - MomChg
      BetaNorm = ComputeFluxNorm_Scalar( Beta )
      Error    = 1
      IF ( .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) RETURN
      IF ( iPass == 1 ) MomPass1 = MomChg

      DO iES = 1, nES
        ConservedCandidate = Balanced_IncomingConserved(:,iES,iX) + Balanced_ConservedChange(:,iES,iX)
        IF ( iPass == 1 ) THEN
          FluxNorm = ComputeFluxNorm_Scalar( ConservedCandidate(2:4) )
          Error    = 2
          IF ( .NOT. ( ConservedCandidate(1) >= FluxNorm ) ) RETURN
        END IF

        IF ( BetaNorm == Zero .OR. ConservedCandidate(1) == Zero ) THEN
          Balanced_PrimitiveBefore(:,iES,iX) = ConservedCandidate
          NodeIters = 0
          NodeErr   = 0
        ELSE
          IF ( iPass == 1 .AND. UseProposalHint ) THEN
            PrimitiveGuess = Balanced_ProposalPrimitive(:,iES,iX)
          ELSE
            PrimitiveGuess = Balanced_PrimitiveBefore(:,iES,iX)
          END IF
          IF ( PrimitiveGuess(1) > WarmStartLowerRatio * ConservedCandidate(1) &
               .AND. PrimitiveGuess(1) < WarmStartUpperRatio * ConservedCandidate(1) ) THEN
            CALL RecoverIncoming_TwoMoment( ConservedCandidate, Beta, Cap, MaxRecoveryIterations, &
                                            Balanced_PrimitiveBefore(:,iES,iX), NodeIters, NodeErr, &
                                            Estimate_Option = PrimitiveGuess )
          ELSE
            CALL RecoverIncoming_TwoMoment( ConservedCandidate, Beta, Cap, MaxRecoveryIterations, &
                                            Balanced_PrimitiveBefore(:,iES,iX), NodeIters, NodeErr )
          END IF
        END IF
        LastRecoverySteps = LastRecoverySteps + NodeIters
        Error             = NodeErr
        IF ( Error /= 0 ) RETURN

        FluxNorm = ComputeFluxNorm_Scalar( Balanced_PrimitiveBefore(2:4,iES,iX) )
        Error    = 2
        IF ( .NOT. ( Balanced_PrimitiveBefore(1,iES,iX) >= FluxNorm ) ) RETURN

        Balanced_PrimitiveChange(2:4,iES,iX) = Balanced_PrimitiveBefore(2:4,iES,iX) - Balanced_IncomingPrimitive(2:4,iES,iX)
      END DO

      IF ( .NOT. ANY( Balanced_ActiveMatter(4:6,iX) ) ) EXIT

      ! Algebraic momentum-balance polish at fixed recovered flux I_after until
      ! CheckConservation passes to exact 128*EPSILON roundoff.
      DO iPolish = 1, MaxMomentumPolishIterations
        Beta       = V_In - MomChg
        IntMom     = Zero
        MomInv     = ABS( MomChg )
        RadDensSum = Zero
        DO iES = 1, nES
          PrimChgD = Balanced_ConservedChange(1,iES,iX) - Balanced_IncomingConservedDefect(1,iES,iX) &
            - DOT_PRODUCT( Beta, Balanced_PrimitiveChange(2:4,iES,iX) ) &
            + DOT_PRODUCT( MomChg, Balanced_IncomingPrimitive(2:4,iES,iX) )
          ExchMom  = Balanced_ConservedChange(2:4,iES,iX) + Beta * PrimChgD &
            - MomChg * Balanced_IncomingPrimitive(1,iES,iX) - Balanced_IncomingConservedDefect(2:4,iES,iX)
          IntMom     = IntMom + Balanced_EnergyWeight(iES,iX) * ExchMom
          MomInv     = MomInv + Balanced_EnergyWeight(iES,iX) * ( &
            ABS( Balanced_ConservedChange(2:4,iES,iX) ) + ABS( Beta ) * ABS( PrimChgD ) &
            + ABS( MomChg ) * ABS( Balanced_IncomingPrimitive(1,iES,iX) ) &
            + ABS( Balanced_IncomingConservedDefect(2:4,iES,iX) ) )
          RadDensSum = RadDensSum + Balanced_EnergyWeight(iES,iX) * Balanced_PrimitiveBefore(1,iES,iX)
        END DO

        MomRes         = MomChg - IntMom
        NeedMomBalance = .FALSE.
        dMom           = Zero
        DO iC = 1, 3
          IF ( .NOT. Balanced_ActiveMatter(iC + 3, iX) ) CYCLE
          CALL CheckConservation( MomRes(iC), MomInv(iC), MomTest, MomErr )
          IF ( MomErr == 0 .AND. MomTest == 2 ) THEN
            NeedMomBalance = .TRUE.
            dMom(iC)       = -MomRes(iC) / ( One + RadDensSum )
          END IF
        END DO
        IF ( .NOT. NeedMomBalance .OR. ALL( dMom == Zero ) ) EXIT

        MomChg   = MomChg + dMom
        Beta     = V_In - MomChg
        BetaNorm = ComputeFluxNorm_Scalar( Beta )
        Error    = 1
        IF ( .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) RETURN
      END DO

      IF ( iPass == 2 ) EXIT
      IF ( ALL( MomChg == MomPass1 ) ) EXIT
    END DO

    MatterTransfer(4:6) = MomChg
    PhysV               = Beta

    DO iES = 1, nES
      Balanced_PrimitiveChange(1,iES,iX) = Balanced_ConservedChange(1,iES,iX) - Balanced_IncomingConservedDefect(1,iES,iX) &
        - DOT_PRODUCT( Beta, Balanced_PrimitiveChange(2:4,iES,iX) ) &
        + DOT_PRODUCT( MomChg, Balanced_IncomingPrimitive(2:4,iES,iX) )

      EnergyChg = Balanced_ConservedChange(1,iES,iX) - Balanced_IncomingConservedDefect(1,iES,iX) &
        + DOT_PRODUCT( Beta, Balanced_PrimitiveChange(2:4,iES,iX) ) &
        - DOT_PRODUCT( MomChg, Balanced_IncomingPrimitive(2:4,iES,iX) )
      MatterTransfer(3) = MatterTransfer(3) + Balanced_EnergyWeight(iES,iX) * EnergyChg

      Balanced_PrimitiveAfter(:,iES,iX) = Balanced_PrimitiveBefore(:,iES,iX)
      IF ( Balanced_PrimitiveBefore(1,iES,iX) <= Cap ) CYCLE

      CapFrac                             = Cap / Balanced_PrimitiveBefore(1,iES,iX)
      Balanced_PrimitiveAfter(1,iES,iX)   = Cap
      Balanced_PrimitiveAfter(2:4,iES,iX) = CapFrac * Balanced_PrimitiveBefore(2:4,iES,iX)
      PrimitiveLoss(1)                    = Cap - Balanced_PrimitiveBefore(1,iES,iX)
      PrimitiveLoss(2:4)                  = ( PrimitiveLoss(1) / Balanced_PrimitiveBefore(1,iES,iX) ) &
                                            * Balanced_PrimitiveBefore(2:4,iES,iX)

      CALL ComputeMinerboPressure_Scalar( Balanced_PrimitiveBefore(1,iES,iX), Balanced_PrimitiveBefore(2:4,iES,iX), PBefore, Error )
      IF ( Error /= 0 ) RETURN

      PLoss                                        = ( PrimitiveLoss(1) / Balanced_PrimitiveBefore(1,iES,iX) ) * PBefore
      Balanced_CandidateLimitedConserved(1,iES,iX) = PrimitiveLoss(1) + DOT_PRODUCT( Beta, PrimitiveLoss(2:4) )
      Balanced_CandidateLimitedConserved(2,iES,iX) = PrimitiveLoss(2) &
        + PLoss(1,1) * Beta(1) + PLoss(1,2) * Beta(2) + PLoss(1,3) * Beta(3)
      Balanced_CandidateLimitedConserved(3,iES,iX) = PrimitiveLoss(3) &
        + PLoss(2,1) * Beta(1) + PLoss(2,2) * Beta(2) + PLoss(2,3) * Beta(3)
      Balanced_CandidateLimitedConserved(4,iES,iX) = PrimitiveLoss(4) &
        + PLoss(3,1) * Beta(1) + PLoss(3,2) * Beta(2) + PLoss(3,3) * Beta(3)
      LimitedExchange(1)                           = PrimitiveLoss(1) + Two * DOT_PRODUCT( Beta, PrimitiveLoss(2:4) )
      LimitedExchange(2:4)                         = Balanced_CandidateLimitedConserved(2:4,iES,iX) + Beta * PrimitiveLoss(1)

      iS         = ( iES - 1 ) / nE_G + 1
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = Balanced_ChargeSign(iES)
      CandidateLimitingMoments(iFamily) = CandidateLimitingMoments(iFamily) &
        + ChargeSign * Balanced_NumberWeight(iES,iX) * Balanced_CandidateLimitedConserved(1,iES,iX)
      CandidateLimitingMoments(4:7) = CandidateLimitingMoments(4:7) + Balanced_EnergyWeight(iES,iX) * LimitedExchange
    END DO

    PhysE = E_In - MatterTransfer(3) &
      + DOT_PRODUCT( V_In, MomChg ) - Half * DOT_PRODUCT( MomChg, MomChg )
    Error = 0
  END SUBROUTINE RecoverPrimitiveState


  SUBROUTINE ComputeLeptonConservation( nE_G, nSpecies, NumberWeights, StateVec, LeptonResidual, LeptonInventory )
    ! Native lepton family contraction (sec:coupledandersonfinitebalance).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    REAL(DP), INTENT(in)  :: NumberWeights(nE_G*nSpecies), StateVec(Balanced_nVariables)
    REAL(DP), INTENT(out) :: LeptonResidual(3), LeptonInventory(3)

    INTEGER  :: iES, iS, iFamily, FamilyOffset
    REAL(DP) :: IntChg(2), ChargeSign, dN

    FamilyOffset             = nConservedMoments * nE_G * nSpecies
    IntChg             = Zero
    LeptonResidual     = Zero
    LeptonInventory(1) = ABS( StateVec(FamilyOffset + 1) )
    LeptonInventory(2) = ABS( StateVec(FamilyOffset + 2) )
    LeptonInventory(3) = Zero

    DO iES = 1, nE_G * nSpecies
      iS         = ( iES - 1 ) / nE_G + 1
      iFamily         = ( iS + 1 ) / 2
      ChargeSign = Balanced_ChargeSign(iES)
      dN         = StateVec( nConservedMoments * ( iES - 1 ) + 1 )
      IF ( iFamily <= nActiveFamilies ) THEN
        IntChg(iFamily) = IntChg(iFamily) + ChargeSign * NumberWeights(iES) * dN
      ELSE
        LeptonResidual(3) = LeptonResidual(3) - ChargeSign * NumberWeights(iES) * dN
      END IF
      LeptonInventory(iFamily) = LeptonInventory(iFamily) + NumberWeights(iES) * ABS( dN )
    END DO
    LeptonResidual(1:2) = StateVec(FamilyOffset+1:FamilyOffset+2) - IntChg
  END SUBROUTINE ComputeLeptonConservation


  SUBROUTINE ComputeCappedRadiationLoss &
    ( ConservedIncoming, DnuBefore, InuBefore, PressureBefore, Beta, TimeStep, DnuMax, &
      Production, NumberLoss, FluxLoss, ConservedResidual, &
      DnuProposal, InuProposal, PrimitiveChange, Error )
    ! Frozen-coefficient positive capped-loss update (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: ConservedIncoming(4), DnuBefore, InuBefore(3), PressureBefore(3,3), Beta(3)
    REAL(DP), INTENT(in)  :: TimeStep, DnuMax, Production, NumberLoss, FluxLoss, ConservedResidual(4)
    REAL(DP), INTENT(out) :: DnuProposal, InuProposal(3), PrimitiveChange(4)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iComponent
    REAL(DP) :: BetaNorm, FluxNorm, VelRel, NumRHS, FluxRHS(3), ImpNumLoss, ImpFluxLoss
    REAL(DP) :: CapFrac, CapFracChg, DensChg, NumChgRHS, CapDist

    Error           = 1
    DnuProposal     = Zero
    InuProposal     = Zero
    PrimitiveChange = Zero
    IF ( .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    IF ( .NOT. ( Production >= Zero .AND. NumberLoss >= Zero .AND. FluxLoss >= NumberLoss ) ) RETURN
    BetaNorm = ComputeFluxNorm_Scalar( Beta )
    IF ( .NOT. ( BetaNorm < One ) ) RETURN

    Error    = 2
    FluxNorm = ComputeFluxNorm_Scalar( ConservedIncoming(2:4) )
    IF ( .NOT. ( ConservedIncoming(1) >= FluxNorm ) ) RETURN
    FluxNorm = ComputeFluxNorm_Scalar( InuBefore )
    IF ( .NOT. ( DnuBefore >= FluxNorm ) ) RETURN

    VelRel      = One / ( One + BetaNorm )
    NumRHS      = ( One - VelRel ) * DnuBefore &
                  + VelRel * ( ConservedIncoming(1) - DOT_PRODUCT( Beta, InuBefore ) + TimeStep * Production )
    FluxRHS(1)  = ( One - VelRel ) * InuBefore(1) + VelRel * ( ConservedIncoming(2) &
                  - ( PressureBefore(1,1) * Beta(1) + PressureBefore(1,2) * Beta(2) + PressureBefore(1,3) * Beta(3) ) )
    FluxRHS(2)  = ( One - VelRel ) * InuBefore(2) + VelRel * ( ConservedIncoming(3) &
                  - ( PressureBefore(2,1) * Beta(1) + PressureBefore(2,2) * Beta(2) + PressureBefore(2,3) * Beta(3) ) )
    FluxRHS(3)  = ( One - VelRel ) * InuBefore(3) + VelRel * ( ConservedIncoming(4) &
                  - ( PressureBefore(3,1) * Beta(1) + PressureBefore(3,2) * Beta(2) + PressureBefore(3,3) * Beta(3) ) )
    ImpNumLoss  = VelRel * TimeStep * NumberLoss
    ImpFluxLoss = VelRel * TimeStep * FluxLoss

    Error = 3
    IF ( .NOT. ( NumRHS >= Zero ) ) RETURN
    IF ( NumRHS <= DnuMax * ( One + ImpNumLoss ) ) THEN
      DnuProposal = NumRHS / ( One + ImpNumLoss )
    ELSE
      DnuProposal = DnuMax + ( NumRHS - DnuMax * ( One + ImpNumLoss ) )
    END IF
    IF ( .NOT. IsFiniteDP( DnuProposal ) .OR. .NOT. ( DnuProposal >= Zero ) ) RETURN

    CapFrac     = MERGE( DnuMax / DnuProposal, One, DnuProposal > DnuMax )
    InuProposal = FluxRHS / ( One + ImpFluxLoss * CapFrac )
    DO iComponent = 1, 3
      IF ( .NOT. IsFiniteDP( InuProposal(iComponent) ) ) RETURN
    END DO
    FluxNorm = ComputeFluxNorm_Scalar( InuProposal )
    IF ( .NOT. ( DnuProposal >= FluxNorm ) ) RETURN

    NumChgRHS = -VelRel * ConservedResidual(1)
    CapDist   = DnuMax - DnuBefore
    IF ( DnuBefore <= DnuMax ) THEN
      DensChg = NumChgRHS / ( One + ImpNumLoss )
      IF ( DensChg > CapDist ) DensChg = CapDist + ( NumChgRHS - ( One + ImpNumLoss ) * CapDist )
    ELSE
      DensChg = NumChgRHS
      IF ( DensChg < CapDist ) DensChg = CapDist + ( NumChgRHS - CapDist ) / ( One + ImpNumLoss )
    END IF

    CapFracChg = Zero
    CapFrac    = One
    IF ( DnuBefore > DnuMax ) THEN
      IF ( DensChg >= CapDist ) THEN
        CapFrac    = DnuMax / ( DnuBefore + DensChg )
        CapFracChg = -( DensChg / ( DnuBefore + DensChg ) ) * ( DnuMax / DnuBefore )
      ELSE
        CapFracChg = ( DnuBefore - DnuMax ) / DnuBefore
      END IF
    ELSE IF ( DensChg > CapDist ) THEN
      CapFrac    = DnuMax / ( DnuMax + ( DensChg - CapDist ) )
      CapFracChg = -( DensChg - CapDist ) / ( DnuMax + ( DensChg - CapDist ) )
    END IF

    PrimitiveChange(1)   = DensChg
    PrimitiveChange(2:4) = -VelRel * ( ConservedResidual(2:4) + TimeStep * FluxLoss * CapFracChg * InuBefore ) &
                           / ( One + ImpFluxLoss * CapFrac )
    DO iComponent = 1, 4
      IF ( .NOT. IsFiniteDP( PrimitiveChange(iComponent) ) ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeCappedRadiationLoss


  SUBROUTINE SolveMonotoneChargeQuadratic( ConstantValue, LinearValue, QuadraticValue, RootFraction, Error )
    ! Positive root in [0,1] of ConstantValue + LinearValue*x + QuadraticValue*x^2 = 0
    ! with ConstantValue <= 0 and LinearValue > 0, using HYPOT scaling.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: ConstantValue, LinearValue, QuadraticValue
    REAL(DP), INTENT(out) :: RootFraction
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: LocC, LocL, LocQ, ScaleC, CMag, GMean, RScale, Disc

    RootFraction = Zero
    Error        = 1
    IF ( ConstantValue > Zero .OR. LinearValue <= Zero ) RETURN
    IF ( ConstantValue == Zero ) THEN
      Error = 0
      RETURN
    END IF

    LocC   = ConstantValue
    LocL   = LinearValue
    LocQ   = QuadraticValue
    ScaleC = MAX( ABS( LocC ), ABS( LocL ), ABS( LocQ ) )
    IF ( ScaleC < TINY( One ) ) THEN
      LocC = LocC / ScaleC
      LocL = LocL / ScaleC
      LocQ = LocQ / ScaleC
    END IF

    CMag = -LocC
    IF ( LocQ > Zero ) THEN
      IF ( LocQ <= HUGE( One ) - LocL ) THEN
        IF ( CMag > LocQ + LocL ) RETURN
      END IF
      GMean  = SQRT( LocQ ) * SQRT( CMag )
      RScale = MAX( Half * LocL, GMean )
      RootFraction = ( CMag / RScale ) / ( Half * ( LocL / RScale ) + HYPOT( ( Half * LocL ) / RScale, GMean / RScale ) )
    ELSE IF ( LocQ < Zero ) THEN
      IF ( CMag > LocL .OR. -LocQ > LocL - CMag ) RETURN
      LocC  = LocC / LocL
      LocQ  = LocQ / LocL
      Disc  = One - Four * LocQ * LocC
      Error = 2
      IF ( Disc < Zero ) RETURN
      RootFraction = ( -Two * LocC ) / ( One + SQRT( Disc ) )
    ELSE
      IF ( CMag > LocL ) RETURN
      RootFraction = CMag / LocL
    END IF

    Error = 2
    IF ( .NOT. ( RootFraction >= Zero .AND. RootFraction <= One ) ) RETURN
    Error = 0
  END SUBROUTINE SolveMonotoneChargeQuadratic


  SUBROUTINE BuildLeptonChargePath &
    ( iX, nFamilyNodes, FamilyNodes, TimeStep, DnuMax, &
      UseMaterialResponse, MaterialResponse, MaterialChange, ActiveSlope, &
      Breakpoint, ChargeValue, ChargeSlope, BreakpointNode, BreakpointAtCap, Error )
    ! Build sorted piecewise-affine lepton-charge constraint Q(lambda) for one family
    ! indexed by FamilyNodes(1:nFamilyNodes) using direct module-array indexing (zero
    ! stride-4 temporaries, zero local stack arrays, inlined heapsort).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nFamilyNodes, FamilyNodes(nFamilyNodes)
    REAL(DP), INTENT(in)    :: TimeStep, DnuMax
    LOGICAL,  INTENT(in)    :: UseMaterialResponse
    REAL(DP), INTENT(in)    :: MaterialResponse, MaterialChange
    REAL(DP), INTENT(inout) :: ActiveSlope(nFamilyNodes)
    REAL(DP), INTENT(out)   :: Breakpoint(2*nFamilyNodes+1), ChargeValue(2*nFamilyNodes+1), ChargeSlope(2*nFamilyNodes+2)
    INTEGER,  INTENT(out)   :: BreakpointNode(2*nFamilyNodes+1)
    LOGICAL,  INTENT(out)   :: BreakpointAtCap(2*nFamilyNodes+1)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nBreakpoints, iLocal, iES, iBreak, RefBreak
    INTEGER  :: iStart, iEnd, Parent, Child, SwapNode, PNode
    REAL(DP) :: DnuDirLocal, DnuBefore, DnuAfter, DnuChange, DnuDeparture
    REAL(DP) :: ChargeTerm, LossSlope, MinAbs, MatterResponse, ChargeWeight, MatterWeight, SlopeSum, NewSlope
    REAL(DP) :: SwapVal, PVal
    LOGICAL  :: SwapCap, PCap

    Error        = 1
    nBreakpoints = 2 * nFamilyNodes + 1
    IF ( nFamilyNodes < 1 .OR. .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    DO iLocal = 1, nFamilyNodes
      iES = FamilyNodes(iLocal)
      IF ( ABS( Balanced_ChargeSign(iES) ) /= One .OR. Balanced_NumberWeight(iES,iX) <= Zero &
           .OR. Balanced_NumberFactor(iES,iX) <= Zero ) RETURN
      IF ( Balanced_NodeNumberWeight(iES,iX) < Zero .OR. Balanced_DnuProposal(iES,iX) < Zero &
           .OR. Balanced_Chi(iES,iX) < Zero ) RETURN
    END DO

    MatterResponse = Zero
    ChargeWeight   = One
    MatterWeight   = Zero
    IF ( UseMaterialResponse ) THEN
      IF ( MaterialResponse < Zero ) RETURN
      MatterResponse = MaterialResponse
      ChargeWeight   = One / ( One + MatterResponse )
      MatterWeight   = MatterResponse / ( One + MatterResponse )
    END IF

    Error = 3
    DO iLocal = 1, nFamilyNodes
      iES = FamilyNodes(iLocal)
      IF ( Balanced_NodeNumberWeight(iES,iX) == Zero ) THEN
        Breakpoint(2*iLocal-1:2*iLocal)      = Zero
        BreakpointNode(2*iLocal-1:2*iLocal)  = 0
        BreakpointAtCap(2*iLocal-1:2*iLocal) = .FALSE.
        CYCLE
      END IF
      DnuDirLocal = Balanced_ChargeSign(iES) * ( Balanced_NodeNumberWeight(iES,iX) / Balanced_NumberWeight(iES,iX) ) &
                    / Balanced_NumberFactor(iES,iX)
      IF ( .NOT. IsFiniteDP( DnuDirLocal ) .OR. DnuDirLocal == Zero ) RETURN
      Breakpoint(2*iLocal-1)              = -Balanced_DnuProposal(iES,iX) / DnuDirLocal
      Breakpoint(2*iLocal)                = ( DnuMax - Balanced_DnuProposal(iES,iX) ) / DnuDirLocal
      BreakpointNode(2*iLocal-1:2*iLocal) = iLocal
      BreakpointAtCap(2*iLocal-1)         = .FALSE.
      BreakpointAtCap(2*iLocal)           = .TRUE.
    END DO
    Breakpoint(nBreakpoints)      = Zero
    BreakpointNode(nBreakpoints)  = 0
    BreakpointAtCap(nBreakpoints) = .FALSE.
    DO iBreak = 1, nBreakpoints
      IF ( .NOT. IsFiniteDP( Breakpoint(iBreak) ) ) RETURN
    END DO

    ! In-place device-safe heapsort of Breakpoint(1:nBreakpoints) with parallel tags.
    DO iStart = nBreakpoints / 2, 1, -1
      Parent = iStart
      PVal   = Breakpoint(Parent)
      PNode  = BreakpointNode(Parent)
      PCap   = BreakpointAtCap(Parent)
      DO WHILE ( 2 * Parent <= nBreakpoints )
        Child = 2 * Parent
        IF ( Child < nBreakpoints ) THEN
          IF ( Breakpoint(Child) < Breakpoint(Child+1) ) Child = Child + 1
        END IF
        IF ( PVal >= Breakpoint(Child) ) EXIT
        Breakpoint(Parent)      = Breakpoint(Child)
        BreakpointNode(Parent)  = BreakpointNode(Child)
        BreakpointAtCap(Parent) = BreakpointAtCap(Child)
        Parent = Child
      END DO
      Breakpoint(Parent)      = PVal
      BreakpointNode(Parent)  = PNode
      BreakpointAtCap(Parent) = PCap
    END DO

    DO iEnd = nBreakpoints, 2, -1
      SwapVal                 = Breakpoint(1)
      SwapNode                = BreakpointNode(1)
      SwapCap                 = BreakpointAtCap(1)
      Breakpoint(1)           = Breakpoint(iEnd)
      BreakpointNode(1)       = BreakpointNode(iEnd)
      BreakpointAtCap(1)      = BreakpointAtCap(iEnd)
      Breakpoint(iEnd)        = SwapVal
      BreakpointNode(iEnd)    = SwapNode
      BreakpointAtCap(iEnd)   = SwapCap
      Parent = 1
      PVal   = Breakpoint(1)
      PNode  = BreakpointNode(1)
      PCap   = BreakpointAtCap(1)
      DO WHILE ( 2 * Parent <= iEnd - 1 )
        Child = 2 * Parent
        IF ( Child < iEnd - 1 ) THEN
          IF ( Breakpoint(Child) < Breakpoint(Child+1) ) Child = Child + 1
        END IF
        IF ( PVal >= Breakpoint(Child) ) EXIT
        Breakpoint(Parent)      = Breakpoint(Child)
        BreakpointNode(Parent)  = BreakpointNode(Child)
        BreakpointAtCap(Parent) = BreakpointAtCap(Child)
        Parent = Child
      END DO
      Breakpoint(Parent)      = PVal
      BreakpointNode(Parent)  = PNode
      BreakpointAtCap(Parent) = PCap
    END DO

    SlopeSum = Zero
    DO iLocal = 1, nFamilyNodes
      iES = FamilyNodes(iLocal)
      IF ( Balanced_ChargeSign(iES) < Zero ) THEN
        ActiveSlope(iLocal) = Balanced_NodeNumberWeight(iES,iX)
        SlopeSum            = SlopeSum + Balanced_NodeNumberWeight(iES,iX)
      ELSE
        ActiveSlope(iLocal) = Zero
      END IF
    END DO
    ChargeSlope(1) = SlopeSum
    DO iBreak = 1, nBreakpoints
      iLocal = BreakpointNode(iBreak)
      IF ( iLocal == 0 ) THEN
        ChargeSlope(iBreak+1) = SlopeSum
        CYCLE
      END IF
      iES       = FamilyNodes(iLocal)
      LossSlope = TimeStep * Balanced_Chi(iES,iX) * ( Balanced_NodeNumberWeight(iES,iX) / Balanced_NumberFactor(iES,iX) )
      IF ( MatterResponse > Zero ) LossSlope = ChargeWeight * LossSlope
      IF ( BreakpointAtCap(iBreak) ) THEN
        NewSlope = Balanced_NodeNumberWeight(iES,iX) + MERGE( LossSlope, Zero, Balanced_ChargeSign(iES) < Zero )
      ELSE
        NewSlope = MERGE( Balanced_NodeNumberWeight(iES,iX) + LossSlope, Zero, Balanced_ChargeSign(iES) > Zero )
      END IF
      SlopeSum              = SlopeSum + ( NewSlope - ActiveSlope(iLocal) )
      ActiveSlope(iLocal)   = NewSlope
      ChargeSlope(iBreak+1) = SlopeSum
    END DO

    RefBreak = 1
    MinAbs   = ABS( Breakpoint(1) )
    DO iBreak = 2, nBreakpoints
      IF ( ABS( Breakpoint(iBreak) ) < MinAbs ) THEN
        MinAbs   = ABS( Breakpoint(iBreak) )
        RefBreak = iBreak
      END IF
    END DO

    ChargeValue(RefBreak) = Zero
    DO iLocal = 1, nFamilyNodes
      iES = FamilyNodes(iLocal)
      IF ( Balanced_NodeNumberWeight(iES,iX) == Zero ) THEN
        DnuDirLocal = Zero
      ELSE
        DnuDirLocal = Balanced_ChargeSign(iES) * ( Balanced_NodeNumberWeight(iES,iX) / Balanced_NumberWeight(iES,iX) ) &
                      / Balanced_NumberFactor(iES,iX)
      END IF
      DnuChange    = MAX( -Balanced_DnuProposal(iES,iX), DnuDirLocal * Breakpoint(RefBreak) )
      DnuBefore    = Balanced_DnuProposal(iES,iX) + DnuChange
      DnuAfter     = MIN( DnuMax, DnuBefore )
      DnuDeparture = DnuAfter - Balanced_Dnu_0(iES,iX)
      IF ( DnuBefore > Zero .AND. DnuBefore < DnuMax ) DnuDeparture = Balanced_ProposalDeparture(iES,iX) + DnuChange
      IF ( MatterResponse > Zero ) THEN
        ChargeTerm = Balanced_ProposalConserved(1,iES,iX) + Balanced_NumberFactor(iES,iX) * DnuChange &
                     + ChargeWeight * ( TimeStep * Balanced_Chi(iES,iX) * DnuDeparture )
      ELSE
        ChargeTerm = Balanced_ProposalConserved(1,iES,iX) + Balanced_NumberFactor(iES,iX) * DnuChange &
                     + TimeStep * Balanced_Chi(iES,iX) * DnuDeparture
      END IF
      ChargeValue(RefBreak) = ChargeValue(RefBreak) + Balanced_ChargeSign(iES) * Balanced_NumberWeight(iES,iX) * ChargeTerm
    END DO
    IF ( MatterResponse > Zero ) ChargeValue(RefBreak) = ChargeValue(RefBreak) - MatterWeight * MaterialChange

    DO iBreak = RefBreak + 1, nBreakpoints
      ChargeValue(iBreak) = ChargeValue(iBreak-1) + ChargeSlope(iBreak) * ( Breakpoint(iBreak) - Breakpoint(iBreak-1) )
    END DO
    DO iBreak = RefBreak - 1, 1, -1
      ChargeValue(iBreak) = ChargeValue(iBreak+1) - ChargeSlope(iBreak+1) * ( Breakpoint(iBreak+1) - Breakpoint(iBreak) )
    END DO

    DO iBreak = 1, nBreakpoints
      IF ( .NOT. IsFiniteDP( ChargeValue(iBreak) ) ) RETURN
    END DO
    DO iBreak = 1, nBreakpoints + 1
      IF ( .NOT. IsFiniteDP( ChargeSlope(iBreak) ) .OR. ChargeSlope(iBreak) < Zero ) RETURN
    END DO
    Error = 0
  END SUBROUTINE BuildLeptonChargePath


  SUBROUTINE InvertLeptonChargePath &
    ( nBreakpoints, Breakpoint, ChargeValue, ChargeSlope, RequestedCharge, Increasing, &
      ChargeParameter, InverseSlope, Piece, Error )
    ! Algebraic inversion of monotone piecewise-affine charge path Q(lambda).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nBreakpoints
    REAL(DP), INTENT(in)  :: Breakpoint(nBreakpoints), ChargeValue(nBreakpoints), ChargeSlope(nBreakpoints+1), RequestedCharge
    LOGICAL,  INTENT(in)  :: Increasing
    REAL(DP), INTENT(out) :: ChargeParameter, InverseSlope
    INTEGER,  INTENT(out) :: Piece, Error

    INTEGER :: Lo, Hi, Mid, RefBreak

    Error           = 1
    Piece           = 0
    ChargeParameter = Zero
    InverseSlope    = Zero
    IF ( nBreakpoints < 1 ) RETURN

    Lo = 0
    Hi = nBreakpoints + 1
    DO WHILE ( Hi - Lo > 1 )
      Mid = Lo + ( Hi - Lo ) / 2
      IF ( ChargeValue(Mid) < RequestedCharge .OR. ( Increasing .AND. ChargeValue(Mid) == RequestedCharge ) ) THEN
        Lo = Mid
      ELSE
        Hi = Mid
      END IF
    END DO

    Piece    = Lo
    RefBreak = MAX( 1, Piece )
    IF ( Piece > 0 .AND. Piece < nBreakpoints ) THEN
      IF ( ABS( Breakpoint(Piece+1) ) < ABS( Breakpoint(Piece) ) ) RefBreak = Piece + 1
    END IF

    Error = 2
    IF ( ChargeSlope(Piece+1) == Zero ) THEN
      IF ( RequestedCharge /= ChargeValue(RefBreak) ) RETURN
      ChargeParameter = Breakpoint(RefBreak)
    ELSE
      InverseSlope    = One / ChargeSlope(Piece+1)
      ChargeParameter = Breakpoint(RefBreak) + ( RequestedCharge - ChargeValue(RefBreak) ) * InverseSlope
    END IF
    Error = 3
    IF ( .NOT. IsFiniteDP( ChargeParameter ) .OR. .NOT. IsFiniteDP( InverseSlope ) ) RETURN
    Error = 0
  END SUBROUTINE InvertLeptonChargePath


  SUBROUTINE InvertFlavorChargePaths &
    ( FamilyCount, Breakpoint, ChargeValue, ChargeSlope, MuonChgFac, Exchange, IncrementExchange, Lambda, LambdaSlope, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: FamilyCount(nTotalFamilies)
    REAL(DP), INTENT(in)  :: Breakpoint(Balanced_nBreakpoints,nTotalFamilies)
    REAL(DP), INTENT(in)  :: ChargeValue(Balanced_nBreakpoints,nTotalFamilies)
    REAL(DP), INTENT(in)  :: ChargeSlope(Balanced_nBreakpoints+1,nTotalFamilies), MuonChgFac, Exchange
    LOGICAL,  INTENT(in)  :: IncrementExchange
    REAL(DP), INTENT(out) :: Lambda(2), LambdaSlope(2)
    INTEGER,  INTENT(out) :: Error

    LOGICAL  :: IncrementCharge
    INTEGER  :: iFamily, nBreakpoints, LocPiece
    REAL(DP) :: ReqChg, ChargeDerivative

    DO iFamily = 1, 2
      IncrementCharge = MERGE( .NOT. IncrementExchange, IncrementExchange, iFamily == 2 )
      nBreakpoints = 2 * FamilyCount(iFamily) + 1
      ReqChg  = MERGE( -Exchange / MuonChgFac, Exchange, iFamily == 2 )
      CALL InvertLeptonChargePath &
        ( nBreakpoints, Breakpoint(1:nBreakpoints,iFamily), ChargeValue(1:nBreakpoints,iFamily), &
          ChargeSlope(1:nBreakpoints+1,iFamily), ReqChg, IncrementCharge, Lambda(iFamily), ChargeDerivative, LocPiece, Error )
      IF ( Error /= 0 ) RETURN
      LambdaSlope(iFamily) = MERGE( -ChargeDerivative / MuonChgFac, ChargeDerivative, iFamily == 2 )
    END DO
  END SUBROUTINE InvertFlavorChargePaths

END MODULE TwoMoment_BalancedSolverModule_OrderV
