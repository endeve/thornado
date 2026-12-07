MODULE TwoMoment_BalancedSolverModule_OrderV

  ! Conserved-variable, roundoff-balanced Order-V neutrino-matter collision solver
  ! (authoritative design sec:couplednative, sec:coupledmaterialresponse,
  ! sec:coupledandersonfinitebalance, sec:limitedincoming).
  !
  ! Plain Thornado-style Fortran: zero derived types, zero POINTER descriptors,
  ! and zero CHARACTER strings inside GPU-callable routines. Per-slot solver,
  ! rate, incoming-radiation, Anderson, and piecewise-affine lepton scratch arrays
  ! are allocated and GPU-mapped once via InitializeBalancedSolverStorage.
  !
  ! Independent state coordinates per slot:
  !   Bal_State(1 : 4*nES, iX)          = before-limiting native radiation increments (dN_nu, dF_1:3)
  !   Bal_State(FamOff+1 : +2, iX)        = matter electron/muon losses (decreases Ye, Ym)
  !   Bal_State(MomOff+1 : +3, iX)        = matter orthonormal momentum losses (decreases beta)
  !
  ! Reuses original Thornado Anderson radiation C2P (RecoverIncoming_TwoMoment),
  ! Minerbo closure, EOS inversion, SolveLS_FP_Point, VectorNorm2_Kernel, and the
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
    VectorNorm2_Kernel, SolveLS_FP_Point
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeMinerboPressure_Scalar, ComputeMinerboPressureIncrement_Real
  USE TwoMoment_UtilitiesModule, ONLY: &
    InitializeIncomingRadiation, RecoverIncoming_TwoMoment
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    nC, nMaxStackBins, nCollisionProcesses, &
    iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, &
    nFlavProcesses, FlavorProcessIDOf, iFlav_IMD, &
    iOp_None, iOp_Init, iOp_EvalCoeff, iOp_BalancedStage, &
    iReason_None, iReason_OK, iReason_InvalidInput, iReason_IncomingRecovery, &
    iReason_InitialResidual, iReason_InitialAccept, iReason_MapFailed, &
    iReason_RestrictFailed, iReason_AndersonFailed, iReason_BudgetExhausted, &
    iReason_DecodeFailed, iReason_ZeroAdvance, iReason_LeptonInvert, &
    iReason_FlavorInvert, iReason_NumberBlock, iReason_WorkspaceNotReady, &
    iReason_StageBypass, iReason_Accepted, iReason_CoeffFailed, &
    ComputeCollisionSources, InSterbenzInterval, ComputeReactionCurrent, &
    AccumulateFamilySource, AccumulateEmissionFamilySource, &
    AccumulateIMDFamilySource, FinalizeFamilySource, &
    ComputeInitialRadiationNorm, CheckAcceptance_TwoMoment_OrderV, CheckConservation
  USE TwoMoment_CollisionCoefficientsModule, ONLY: &
    CoeffStage_RecoverEOSAndTarget_Point, &
    CoeffStage_ConventionalOpacities_Point, &
    CoeffStage_LeptonicTables_Point, &
    CoeffStage_DirectLeptonPair, &
    CoeffStage_DirectLeptonGrid_Point, &
    CoeffStage_MuonEmAb2D_Prep_Point, &
    CoeffStage_MuonEmAb2D_Bin, &
    CoeffStage_FinalizeRates_Point

  IMPLICIT NONE
  PRIVATE

  ! Fixed work-counter and host-timer slot indices (match legacy stream header).
  INTEGER, PARAMETER, PUBLIC :: &
    iWork_Updates                = 1,  &
    iWork_CoefficientEvaluations = 2,  &
    iWork_TargetEvaluations      = 3,  &
    iWork_RecoverySteps          = 4,  &
    iWork_CoefficientCalls       = 5,  &
    iWork_ForwardEOSEvaluations  = 6,  &
    iWork_SourceEvaluations      = 7,  &
    iWork_NumberBlockSolves      = 8,  &
    iWork_AdmissibilityProbes    = 9,  &
    iWork_AdmissibilityRejections= 10, &
    nWorkCounts                  = 10

  INTEGER, PARAMETER, PUBLIC :: &
    iTime_Source        = 1, &
    iTime_NumberBlock   = 2, &
    iTime_Admissibility = 3, &
    iTime_Recovery      = 4, &
    nWorkTimers         = 4

  INTEGER, PARAMETER :: nNativeMoments    = 4
  INTEGER, PARAMETER :: nVectorComponents = 3
  INTEGER, PARAMETER :: nActiveFamilies   = 2
  INTEGER, PARAMETER :: nTotalFamilies    = 3
  INTEGER, PARAMETER :: nMaxSpecies       = 6
  INTEGER, PARAMETER :: nScatSlots        = 3
  INTEGER, PARAMETER :: nPairSlots        = 3
  INTEGER, PARAMETER :: nFlavSlots        = 3

  ! Module-level solver dimensions and read-only bin charge sign.
  LOGICAL :: Bal_Initialized = .FALSE.
  INTEGER :: Bal_nE_G = 0, Bal_nS = 0, Bal_nF = 0, Bal_nES = 0, Bal_nVar = 0
  INTEGER :: Bal_nHist = 0, Bal_nCol = 0, Bal_nX_P = 0
  INTEGER :: Bal_FamOff = 0, Bal_MomOff = 0, Bal_MaxFamBins = 0, Bal_nBreak = 0
  LOGICAL :: Bal_HasDiag = .FALSE.

  REAL(DP), ALLOCATABLE :: Bal_ChargeSign(:)

  ! Per-slot stage radiation I/O buffers (trailing dimension = iX).
  REAL(DP), ALLOCATABLE :: Bal_NativeIn(:,:,:), Bal_PrimEst(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_NumW(:,:), Bal_EnW(:,:)
  REAL(DP), ALLOCATABLE :: Bal_LimNativeOut(:,:,:)

  ! Per-slot conserved Anderson state, history, and SolveLS_FP_Point scratch.
  REAL(DP), ALLOCATABLE :: Bal_State(:,:), Bal_MapValue(:,:), Bal_MapChange(:,:), Bal_RowDenom(:,:)
  REAL(DP), ALLOCATABLE :: Bal_HistValue(:,:,:), Bal_HistChange(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_AdmissibleState(:,:), Bal_CandidateStep(:,:)
  REAL(DP), ALLOCATABLE :: Bal_AndersonF(:,:,:), Bal_AndersonG(:,:,:), Bal_AndersonA(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_AndersonFm(:,:), Bal_AndersonGm(:,:), Bal_AndersonB(:,:), Bal_AndersonAlpha(:,:)

  ! Per-slot spectral radiation, closure, and map scratch.
  REAL(DP), ALLOCATABLE :: Bal_NativeChange(:,:,:), Bal_FluxChange(:,:,:), Bal_Source(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_PrimChange(:,:,:), Bal_PrimBefore(:,:,:), Bal_PrimAfter(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_Proposal(:,:,:), Bal_ProposalChange(:,:,:), Bal_ProposalNative(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_PrimStep(:,:,:), Bal_NativeStep(:,:,:), Bal_NativeDensFac(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_ProposalDep(:,:), Bal_NumberFactor(:,:), Bal_PopCorr(:,:)
  REAL(DP), ALLOCATABLE :: Bal_FluxRatio(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_PressRef(:,:,:,:), Bal_PressChg(:,:,:,:), Bal_PressBefore(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_RecovNativeChg(:,:,:), Bal_CandLimNative(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_Production(:,:), Bal_Relaxation(:,:), Bal_AngularDamp(:,:)
  REAL(DP), ALLOCATABLE :: Bal_Damping(:,:,:), Bal_RadResidual(:,:,:)

  ! Per-slot incoming radiation state.
  REAL(DP), ALLOCATABLE :: Bal_IncNative(:,:,:), Bal_IncPrim(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_IncNatDef(:,:,:), Bal_IncExchDef(:,:,:), Bal_IncLimNative(:,:,:)

  ! Per-slot point equilibrium and radiation fields.
  REAL(DP), ALLOCATABLE :: Bal_Occ(:,:), Bal_ActVac(:,:), Bal_Target(:,:), Bal_Vac(:,:)
  REAL(DP), ALLOCATABLE :: Bal_Dep(:,:), Bal_Flux(:,:,:), Bal_OccChg(:,:), Bal_FluxChg(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_LogFD(:,:), Bal_LogFDVac(:,:)
  LOGICAL,  ALLOCATABLE :: Bal_StructZero(:,:)

  ! Per-slot structured collision rate arrays.
  REAL(DP), ALLOCATABLE :: Bal_Chi(:,:), Bal_Sigma(:,:)
  REAL(DP), ALLOCATABLE :: Bal_ScatGain(:,:,:,:,:), Bal_ScatLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_PairGain(:,:,:,:,:), Bal_PairLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_FlavGain(:,:,:,:,:), Bal_FlavLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_TotScatGain(:,:,:,:), Bal_TotScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_TotPairGain(:,:,:,:), Bal_TotPairLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_TotFlavScatGain(:,:,:,:), Bal_TotFlavScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_SigmaByProc(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_SpecSrcByProc(:,:,:,:)

  ! Per-slot number-moment and piecewise-affine lepton-exchange scratch.
  INTEGER,  ALLOCATABLE :: Bal_FamBin(:,:,:), Bal_BrkBin(:,:,:)
  LOGICAL,  ALLOCATABLE :: Bal_BrkCap(:,:,:), Bal_InSterbenz(:,:)
  REAL(DP), ALLOCATABLE :: Bal_BinDir(:,:), Bal_BinNumW(:,:)
  REAL(DP), ALLOCATABLE :: Bal_CapPop(:,:), Bal_CapDep(:,:)
  REAL(DP), ALLOCATABLE :: Bal_Dir(:,:), Bal_DensBefore(:,:), Bal_DensChg(:,:)
  REAL(DP), ALLOCATABLE :: Bal_PopRef(:,:), Bal_PopNext(:,:), Bal_PopDelta(:,:)
  REAL(DP), ALLOCATABLE :: Bal_FlavDep(:,:), Bal_FlavVac(:,:)
  REAL(DP), ALLOCATABLE :: Bal_TgtCoeff(:,:,:), Bal_CoeffCorr(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_Brk(:,:,:), Bal_ChgVal(:,:,:), Bal_ChgSlope(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_FlavBreaks(:,:)

  ! Per-slot persistent staged-iteration control, inputs, thermodynamic state, and results.
  INTEGER,  ALLOCATABLE :: Bal_SlotStatus(:), Bal_NeedEval(:), Bal_StageError(:)
  INTEGER,  ALLOCATABLE :: Bal_ActiveList(:), Bal_EvalList(:)
  INTEGER,  ALLOCATABLE :: Bal_nGroups(:), Bal_SpeciesGroup(:,:), Bal_GroupSpeciesCount(:,:)
  INTEGER,  ALLOCATABLE :: Bal_GroupSpecies(:,:,:), Bal_nHistSlot(:)
  INTEGER,  ALLOCATABLE :: Bal_StatusCode(:), Bal_OpCode(:), Bal_ReasonCode(:), Bal_WorkCounts(:,:)
  INTEGER,  ALLOCATABLE :: Bal_RadTest(:,:,:), Bal_ConsTest(:,:), Bal_SrcTest(:,:)
  LOGICAL,  ALLOCATABLE :: Bal_ActiveMatter(:,:), Bal_Enabled(:,:), Bal_EmAbECIso(:,:), Bal_BoundMuon(:)
  LOGICAL,  ALLOCATABLE :: Bal_GroupHasPair(:,:), Bal_GroupHasFlavor(:,:)
  LOGICAL,  ALLOCATABLE :: Bal_HasSelectedT(:), Bal_InitialEval(:), Bal_AcceptReady(:), Bal_HaveCoeffState(:)
  LOGICAL,  ALLOCATABLE :: Bal_HaveMuE(:), Bal_HaveMuM(:), Bal_HaveMuNP(:), Bal_LastHaveMuM(:)
  LOGICAL,  ALLOCATABLE :: Bal_ReuseNonMuon(:), Bal_ReuseMuon(:)
  LOGICAL,  ALLOCATABLE :: Bal_ValuesReady(:), Bal_EquilibriumReady(:), Bal_RatesReady(:), Bal_ActualCoeffs(:)
  LOGICAL,  ALLOCATABLE :: Bal_PreserveIMDProd(:), Bal_HasCombined(:)
  LOGICAL,  ALLOCATABLE :: Bal_HasAnyScat(:), Bal_HasAnyPair(:), Bal_HasAnyFlavScat(:)
  REAL(DP), ALLOCATABLE :: Bal_D_In(:), Bal_T_In(:), Bal_Ye_In(:), Bal_Ym_In(:), Bal_E_In(:), Bal_V_In(:,:)
  REAL(DP), ALLOCATABLE :: Bal_PhysT(:), Bal_PhysYe(:), Bal_PhysYm(:), Bal_PhysE(:), Bal_PhysV(:,:)
  REAL(DP), ALLOCATABLE :: Bal_SelectedT(:), Bal_LastCoeffT(:), Bal_LastCoeffYe(:), Bal_LastCoeffYm(:)
  REAL(DP), ALLOCATABLE :: Bal_LastCoeffYp(:), Bal_LastCoeffMuM(:)
  REAL(DP), ALLOCATABLE :: Bal_MuE(:), Bal_MuM(:), Bal_MuN(:), Bal_MuP(:), Bal_MuonZeroCap(:)
  REAL(DP), ALLOCATABLE :: Bal_ElecChemPot(:), Bal_MuonChemPot(:), Bal_ThermalE(:), Bal_OutMuonZeroCap(:)
  REAL(DP), ALLOCATABLE :: Bal_kT(:), Bal_TMeV(:), Bal_Log10T(:)
  REAL(DP), ALLOCATABLE :: Bal_MatterTransfer(:,:), Bal_LimitingMoments(:,:), Bal_CandLimMoments(:,:)
  REAL(DP), ALLOCATABLE :: Bal_InitRadNorm(:,:), Bal_FirstRadScale(:,:), Bal_FamSrc(:,:)
  REAL(DP), ALLOCATABLE :: Bal_SpScale(:,:), Bal_RadNorm(:,:,:)
  REAL(DP), ALLOCATABLE :: Bal_ConsRes(:,:), Bal_ConsScale(:,:), Bal_SrcRes(:,:), Bal_SrcScale(:,:)
  REAL(DP), ALLOCATABLE :: Bal_MuonDestruction(:,:), Bal_NativeSource(:,:), Bal_SourceInventory(:,:)
  REAL(DP), ALLOCATABLE :: Bal_ResCons(:,:), Bal_ResTauCons(:), Bal_ResMatSrc(:,:)
  REAL(DP), ALLOCATABLE :: Bal_ResConsInv(:,:), Bal_ResMatSrcInv(:,:)
  REAL(DP), ALLOCATABLE :: Bal_SrcByProc(:,:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( Bal_Initialized, Bal_nE_G, Bal_nS, Bal_nF, Bal_nES, Bal_nVar, &
  !$OMP   Bal_nHist, Bal_nCol, Bal_nX_P, Bal_FamOff, Bal_MomOff, &
  !$OMP   Bal_MaxFamBins, Bal_nBreak, Bal_HasDiag, Bal_ChargeSign, &
  !$OMP   Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW, Bal_LimNativeOut, &
  !$OMP   Bal_State, Bal_MapValue, Bal_MapChange, Bal_RowDenom, &
  !$OMP   Bal_HistValue, Bal_HistChange, Bal_AdmissibleState, Bal_CandidateStep, &
  !$OMP   Bal_AndersonF, Bal_AndersonG, Bal_AndersonA, &
  !$OMP   Bal_AndersonFm, Bal_AndersonGm, Bal_AndersonB, Bal_AndersonAlpha, &
  !$OMP   Bal_NativeChange, Bal_FluxChange, Bal_Source, &
  !$OMP   Bal_PrimChange, Bal_PrimBefore, Bal_PrimAfter, &
  !$OMP   Bal_Proposal, Bal_ProposalChange, Bal_ProposalNative, &
  !$OMP   Bal_PrimStep, Bal_NativeStep, Bal_NativeDensFac, &
  !$OMP   Bal_ProposalDep, Bal_NumberFactor, Bal_PopCorr, Bal_FluxRatio, &
  !$OMP   Bal_PressRef, Bal_PressChg, Bal_PressBefore, &
  !$OMP   Bal_RecovNativeChg, Bal_CandLimNative, &
  !$OMP   Bal_Production, Bal_Relaxation, Bal_AngularDamp, Bal_Damping, Bal_RadResidual, &
  !$OMP   Bal_IncNative, Bal_IncPrim, Bal_IncNatDef, Bal_IncExchDef, Bal_IncLimNative, &
  !$OMP   Bal_Occ, Bal_ActVac, Bal_Target, Bal_Vac, &
  !$OMP   Bal_Dep, Bal_Flux, Bal_OccChg, Bal_FluxChg, Bal_LogFD, Bal_LogFDVac, Bal_StructZero, &
  !$OMP   Bal_Chi, Bal_Sigma, Bal_ScatGain, Bal_ScatLoss, Bal_PairGain, Bal_PairLoss, &
  !$OMP   Bal_FlavGain, Bal_FlavLoss, Bal_TotScatGain, Bal_TotScatLoss, &
  !$OMP   Bal_TotPairGain, Bal_TotPairLoss, Bal_TotFlavScatGain, Bal_TotFlavScatLoss, &
  !$OMP   Bal_SigmaByProc, Bal_SpecSrcByProc, &
  !$OMP   Bal_FamBin, Bal_BrkBin, Bal_BrkCap, Bal_InSterbenz, &
  !$OMP   Bal_BinDir, Bal_BinNumW, Bal_CapPop, Bal_CapDep, &
  !$OMP   Bal_Dir, Bal_DensBefore, Bal_DensChg, &
  !$OMP   Bal_PopRef, Bal_PopNext, Bal_PopDelta, Bal_FlavDep, Bal_FlavVac, &
  !$OMP   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks, &
  !$OMP   Bal_SlotStatus, Bal_NeedEval, Bal_StageError, Bal_ActiveList, Bal_EvalList, &
  !$OMP   Bal_nGroups, Bal_SpeciesGroup, Bal_GroupSpeciesCount, Bal_GroupSpecies, Bal_nHistSlot, &
  !$OMP   Bal_StatusCode, Bal_OpCode, Bal_ReasonCode, Bal_WorkCounts, &
  !$OMP   Bal_RadTest, Bal_ConsTest, Bal_SrcTest, &
  !$OMP   Bal_ActiveMatter, Bal_Enabled, Bal_EmAbECIso, Bal_BoundMuon, &
  !$OMP   Bal_GroupHasPair, Bal_GroupHasFlavor, &
  !$OMP   Bal_HasSelectedT, Bal_InitialEval, Bal_AcceptReady, Bal_HaveCoeffState, &
  !$OMP   Bal_HaveMuE, Bal_HaveMuM, Bal_HaveMuNP, Bal_LastHaveMuM, Bal_ReuseNonMuon, Bal_ReuseMuon, &
  !$OMP   Bal_ValuesReady, Bal_EquilibriumReady, Bal_RatesReady, Bal_ActualCoeffs, &
  !$OMP   Bal_PreserveIMDProd, Bal_HasCombined, Bal_HasAnyScat, Bal_HasAnyPair, Bal_HasAnyFlavScat, &
  !$OMP   Bal_D_In, Bal_T_In, Bal_Ye_In, Bal_Ym_In, Bal_E_In, Bal_V_In, &
  !$OMP   Bal_PhysT, Bal_PhysYe, Bal_PhysYm, Bal_PhysE, Bal_PhysV, &
  !$OMP   Bal_SelectedT, Bal_LastCoeffT, Bal_LastCoeffYe, Bal_LastCoeffYm, &
  !$OMP   Bal_LastCoeffYp, Bal_LastCoeffMuM, &
  !$OMP   Bal_MuE, Bal_MuM, Bal_MuN, Bal_MuP, Bal_MuonZeroCap, &
  !$OMP   Bal_ElecChemPot, Bal_MuonChemPot, Bal_ThermalE, Bal_OutMuonZeroCap, &
  !$OMP   Bal_kT, Bal_TMeV, Bal_Log10T, &
  !$OMP   Bal_MatterTransfer, Bal_LimitingMoments, Bal_CandLimMoments, &
  !$OMP   Bal_InitRadNorm, Bal_FirstRadScale, Bal_FamSrc, Bal_SpScale, Bal_RadNorm, &
  !$OMP   Bal_ConsRes, Bal_ConsScale, Bal_SrcRes, Bal_SrcScale, &
  !$OMP   Bal_MuonDestruction, Bal_NativeSource, Bal_SourceInventory, &
  !$OMP   Bal_ResCons, Bal_ResTauCons, Bal_ResMatSrc, Bal_ResConsInv, Bal_ResMatSrcInv, Bal_SrcByProc )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( Bal_Initialized, Bal_nE_G, Bal_nS, Bal_nF, Bal_nES, Bal_nVar, &
  !$ACC   Bal_nHist, Bal_nCol, Bal_nX_P, Bal_FamOff, Bal_MomOff, &
  !$ACC   Bal_MaxFamBins, Bal_nBreak, Bal_HasDiag, Bal_ChargeSign, &
  !$ACC   Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW, Bal_LimNativeOut, &
  !$ACC   Bal_State, Bal_MapValue, Bal_MapChange, Bal_RowDenom, &
  !$ACC   Bal_HistValue, Bal_HistChange, Bal_AdmissibleState, Bal_CandidateStep, &
  !$ACC   Bal_AndersonF, Bal_AndersonG, Bal_AndersonA, &
  !$ACC   Bal_AndersonFm, Bal_AndersonGm, Bal_AndersonB, Bal_AndersonAlpha, &
  !$ACC   Bal_NativeChange, Bal_FluxChange, Bal_Source, &
  !$ACC   Bal_PrimChange, Bal_PrimBefore, Bal_PrimAfter, &
  !$ACC   Bal_Proposal, Bal_ProposalChange, Bal_ProposalNative, &
  !$ACC   Bal_PrimStep, Bal_NativeStep, Bal_NativeDensFac, &
  !$ACC   Bal_ProposalDep, Bal_NumberFactor, Bal_PopCorr, Bal_FluxRatio, &
  !$ACC   Bal_PressRef, Bal_PressChg, Bal_PressBefore, &
  !$ACC   Bal_RecovNativeChg, Bal_CandLimNative, &
  !$ACC   Bal_Production, Bal_Relaxation, Bal_AngularDamp, Bal_Damping, Bal_RadResidual, &
  !$ACC   Bal_IncNative, Bal_IncPrim, Bal_IncNatDef, Bal_IncExchDef, Bal_IncLimNative, &
  !$ACC   Bal_Occ, Bal_ActVac, Bal_Target, Bal_Vac, &
  !$ACC   Bal_Dep, Bal_Flux, Bal_OccChg, Bal_FluxChg, Bal_LogFD, Bal_LogFDVac, Bal_StructZero, &
  !$ACC   Bal_Chi, Bal_Sigma, Bal_ScatGain, Bal_ScatLoss, Bal_PairGain, Bal_PairLoss, &
  !$ACC   Bal_FlavGain, Bal_FlavLoss, Bal_TotScatGain, Bal_TotScatLoss, &
  !$ACC   Bal_TotPairGain, Bal_TotPairLoss, Bal_TotFlavScatGain, Bal_TotFlavScatLoss, &
  !$ACC   Bal_SigmaByProc, Bal_SpecSrcByProc, &
  !$ACC   Bal_FamBin, Bal_BrkBin, Bal_BrkCap, Bal_InSterbenz, &
  !$ACC   Bal_BinDir, Bal_BinNumW, Bal_CapPop, Bal_CapDep, &
  !$ACC   Bal_Dir, Bal_DensBefore, Bal_DensChg, &
  !$ACC   Bal_PopRef, Bal_PopNext, Bal_PopDelta, Bal_FlavDep, Bal_FlavVac, &
  !$ACC   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks, &
  !$ACC   Bal_SlotStatus, Bal_NeedEval, Bal_StageError, Bal_ActiveList, Bal_EvalList, &
  !$ACC   Bal_nGroups, Bal_SpeciesGroup, Bal_GroupSpeciesCount, Bal_GroupSpecies, Bal_nHistSlot, &
  !$ACC   Bal_StatusCode, Bal_OpCode, Bal_ReasonCode, Bal_WorkCounts, &
  !$ACC   Bal_RadTest, Bal_ConsTest, Bal_SrcTest, &
  !$ACC   Bal_ActiveMatter, Bal_Enabled, Bal_EmAbECIso, Bal_BoundMuon, &
  !$ACC   Bal_GroupHasPair, Bal_GroupHasFlavor, &
  !$ACC   Bal_HasSelectedT, Bal_InitialEval, Bal_AcceptReady, Bal_HaveCoeffState, &
  !$ACC   Bal_HaveMuE, Bal_HaveMuM, Bal_HaveMuNP, Bal_LastHaveMuM, Bal_ReuseNonMuon, Bal_ReuseMuon, &
  !$ACC   Bal_ValuesReady, Bal_EquilibriumReady, Bal_RatesReady, Bal_ActualCoeffs, &
  !$ACC   Bal_PreserveIMDProd, Bal_HasCombined, Bal_HasAnyScat, Bal_HasAnyPair, Bal_HasAnyFlavScat, &
  !$ACC   Bal_D_In, Bal_T_In, Bal_Ye_In, Bal_Ym_In, Bal_E_In, Bal_V_In, &
  !$ACC   Bal_PhysT, Bal_PhysYe, Bal_PhysYm, Bal_PhysE, Bal_PhysV, &
  !$ACC   Bal_SelectedT, Bal_LastCoeffT, Bal_LastCoeffYe, Bal_LastCoeffYm, &
  !$ACC   Bal_LastCoeffYp, Bal_LastCoeffMuM, &
  !$ACC   Bal_MuE, Bal_MuM, Bal_MuN, Bal_MuP, Bal_MuonZeroCap, &
  !$ACC   Bal_ElecChemPot, Bal_MuonChemPot, Bal_ThermalE, Bal_OutMuonZeroCap, &
  !$ACC   Bal_kT, Bal_TMeV, Bal_Log10T, &
  !$ACC   Bal_MatterTransfer, Bal_LimitingMoments, Bal_CandLimMoments, &
  !$ACC   Bal_InitRadNorm, Bal_FirstRadScale, Bal_FamSrc, Bal_SpScale, Bal_RadNorm, &
  !$ACC   Bal_ConsRes, Bal_ConsScale, Bal_SrcRes, Bal_SrcScale, &
  !$ACC   Bal_MuonDestruction, Bal_NativeSource, Bal_SourceInventory, &
  !$ACC   Bal_ResCons, Bal_ResTauCons, Bal_ResMatSrc, Bal_ResConsInv, Bal_ResMatSrcInv, Bal_SrcByProc )
#endif

  PUBLIC :: InitializeBalancedSolverStorage, FinalizeBalancedSolverStorage
  PUBLIC :: SetBalancedSlotInput, SetBalancedSlotBin
  PUBLIC :: GetBalancedSlotResult, GetBalancedSlotBin, GetBalancedSlotProcessSource
  PUBLIC :: GetBalancedSlotDiagnostics, ConfigureReactionGroups
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced_Batch
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced_Slot
  PUBLIC :: ComputeCappedRadiationLoss
  PUBLIC :: CorrectSpeciesNumberMoments, CorrectSharedLeptonExchange

CONTAINS



  SUBROUTINE InitializeBalancedSolverStorage &
    ( nE_G, nSpecies, HistoryLength, nX_P, CollectProcessSources, Error )
    ! Allocate and GPU-map all per-slot balanced solver scratch arrays once.
    ! Subsequent calls with matching dimensions and sufficient nX_P are no-ops.
    INTEGER, INTENT(in)  :: nE_G, nSpecies, HistoryLength, nX_P
    LOGICAL, INTENT(in)  :: CollectProcessSources
    INTEGER, INTENT(out) :: Error

    INTEGER :: nES, nVar, nCol, nF, MaxFamBins, nBreak, nDiagBins, nDiagSlots
    INTEGER :: iStat, iES, iS
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nE_G < 1 .OR. HistoryLength < 1 .OR. nX_P < 1 ) RETURN
    IF ( nSpecies /= 2 .AND. nSpecies /= 6 ) RETURN
    nES = nE_G * nSpecies
    IF ( nES > nMaxStackBins ) RETURN

    NeedAlloc = .NOT. Bal_Initialized &
      .OR. Bal_nE_G /= nE_G .OR. Bal_nS /= nSpecies &
      .OR. Bal_nHist /= HistoryLength .OR. Bal_nX_P < nX_P &
      .OR. ( CollectProcessSources .AND. .NOT. Bal_HasDiag )

    IF ( .NOT. NeedAlloc ) THEN
      Error = 0
      RETURN
    END IF

    CALL FinalizeBalancedSolverStorage()

    nF         = nSpecies / 2
    nVar       = nNativeMoments * nES + nActiveFamilies + nVectorComponents
    nCol       = MAX( 1, HistoryLength - 1 )
    MaxFamBins = 2 * nE_G
    nBreak     = 2 * MaxFamBins + 1
    IF ( CollectProcessSources ) THEN
      nDiagBins  = nES
      nDiagSlots = nX_P
    ELSE
      nDiagBins  = 1
      nDiagSlots = 1
    END IF

    ALLOCATE( &
      Bal_ChargeSign(nES), &
      Bal_NativeIn(4,nES,nX_P), Bal_PrimEst(4,nES,nX_P), &
      Bal_NumW(nES,nX_P), Bal_EnW(nES,nX_P), Bal_LimNativeOut(4,nES,nX_P), &
      Bal_State(nVar,nX_P), Bal_MapValue(nVar,nX_P), Bal_MapChange(nVar,nX_P), Bal_RowDenom(nVar,nX_P), &
      Bal_HistValue(nVar,HistoryLength,nX_P), Bal_HistChange(nVar,HistoryLength,nX_P), &
      Bal_AdmissibleState(nVar,nX_P), Bal_CandidateStep(nVar,nX_P), &
      Bal_AndersonF(nVar,HistoryLength,nX_P), Bal_AndersonG(nVar,HistoryLength,nX_P), &
      Bal_AndersonA(nVar,nCol,nX_P), Bal_AndersonFm(nVar,nX_P), Bal_AndersonGm(nVar,nX_P), &
      Bal_AndersonB(nVar,nX_P), Bal_AndersonAlpha(HistoryLength,nX_P), &
      Bal_NativeChange(4,nES,nX_P), Bal_FluxChange(3,nES,nX_P), Bal_Source(4,nES,nX_P), &
      Bal_PrimChange(4,nES,nX_P), Bal_PrimBefore(4,nES,nX_P), Bal_PrimAfter(4,nES,nX_P), &
      Bal_Proposal(4,nES,nX_P), Bal_ProposalChange(4,nES,nX_P), Bal_ProposalNative(4,nES,nX_P), &
      Bal_PrimStep(4,nES,nX_P), Bal_NativeStep(4,nES,nX_P), Bal_NativeDensFac(4,nES,nX_P), &
      Bal_ProposalDep(nES,nX_P), Bal_NumberFactor(nES,nX_P), Bal_PopCorr(nES,nX_P), &
      Bal_FluxRatio(3,nES,nX_P), &
      Bal_PressRef(3,3,nES,nX_P), Bal_PressChg(3,3,nES,nX_P), Bal_PressBefore(3,3,nES,nX_P), &
      Bal_RecovNativeChg(4,nES,nX_P), Bal_CandLimNative(4,nES,nX_P), &
      Bal_Production(nES,nX_P), Bal_Relaxation(nES,nX_P), Bal_AngularDamp(nES,nX_P), &
      Bal_Damping(4,nES,nX_P), Bal_RadResidual(4,nES,nX_P), &
      Bal_IncNative(4,nES,nX_P), Bal_IncPrim(4,nES,nX_P), &
      Bal_IncNatDef(4,nES,nX_P), Bal_IncExchDef(4,nES,nX_P), Bal_IncLimNative(4,nES,nX_P), &
      Bal_Occ(nES,nX_P), Bal_ActVac(nES,nX_P), Bal_Target(nES,nX_P), Bal_Vac(nES,nX_P), &
      Bal_Dep(nES,nX_P), Bal_Flux(3,nES,nX_P), Bal_OccChg(nES,nX_P), Bal_FluxChg(3,nES,nX_P), &
      Bal_LogFD(nES,nX_P), Bal_LogFDVac(nES,nX_P), Bal_StructZero(nES,nX_P), &
      Bal_Chi(nES,nX_P), Bal_Sigma(nES,nX_P), &
      Bal_ScatGain(nE_G,nE_G,nSpecies,nScatSlots,nX_P), &
      Bal_ScatLoss(nE_G,nE_G,nSpecies,nScatSlots,nX_P), &
      Bal_PairGain(nE_G,nE_G,nF,nPairSlots,nX_P), &
      Bal_PairLoss(nE_G,nE_G,nF,nPairSlots,nX_P), &
      Bal_FlavGain(nE_G,nE_G,2,nFlavSlots,nX_P), &
      Bal_FlavLoss(nE_G,nE_G,2,nFlavSlots,nX_P), &
      Bal_TotScatGain(nE_G,nE_G,nSpecies,nX_P), &
      Bal_TotScatLoss(nE_G,nE_G,nSpecies,nX_P), &
      Bal_TotPairGain(nE_G,nE_G,nF,nX_P), &
      Bal_TotPairLoss(nE_G,nE_G,nF,nX_P), &
      Bal_TotFlavScatGain(nE_G,nE_G,2,nX_P), &
      Bal_TotFlavScatLoss(nE_G,nE_G,2,nX_P), &
      Bal_SigmaByProc(nDiagBins,nC,nDiagSlots), &
      Bal_SpecSrcByProc(4,nDiagBins,nC,nDiagSlots), &
      Bal_FamBin(MaxFamBins,nTotalFamilies,nX_P), Bal_BrkBin(nBreak,nTotalFamilies,nX_P), &
      Bal_BrkCap(nBreak,nTotalFamilies,nX_P), Bal_InSterbenz(nES,nX_P), &
      Bal_BinDir(nES,nX_P), Bal_BinNumW(nES,nX_P), &
      Bal_CapPop(nES,nX_P), Bal_CapDep(nES,nX_P), &
      Bal_Dir(nES,nX_P), Bal_DensBefore(nES,nX_P), Bal_DensChg(nES,nX_P), &
      Bal_PopRef(nES,nX_P), Bal_PopNext(nES,nX_P), Bal_PopDelta(nES,nX_P), &
      Bal_FlavDep(nES,nX_P), Bal_FlavVac(nES,nX_P), &
      Bal_TgtCoeff(3,nES,nX_P), Bal_CoeffCorr(3,nES,nX_P), &
      Bal_Brk(nBreak,nTotalFamilies,nX_P), Bal_ChgVal(nBreak,nTotalFamilies,nX_P), &
      Bal_ChgSlope(nBreak+1,nTotalFamilies,nX_P), &
      Bal_FlavBreaks(2*nBreak+2,nX_P), &
      Bal_SlotStatus(nX_P), Bal_NeedEval(nX_P), Bal_StageError(nX_P), &
      Bal_ActiveList(nX_P), Bal_EvalList(nX_P), &
      Bal_nGroups(nX_P), Bal_SpeciesGroup(nMaxSpecies,nX_P), &
      Bal_GroupSpeciesCount(nMaxSpecies,nX_P), Bal_GroupSpecies(nMaxSpecies,nMaxSpecies,nX_P), &
      Bal_nHistSlot(nX_P), &
      Bal_StatusCode(nX_P), Bal_OpCode(nX_P), Bal_ReasonCode(nX_P), Bal_WorkCounts(nWorkCounts,nX_P), &
      Bal_RadTest(4,6,nX_P), Bal_ConsTest(7,nX_P), Bal_SrcTest(7,nX_P), &
      Bal_ActiveMatter(6,nX_P), Bal_Enabled(nCollisionProcesses,nX_P), &
      Bal_EmAbECIso(4,nX_P), Bal_BoundMuon(nX_P), &
      Bal_GroupHasPair(nMaxSpecies,nX_P), Bal_GroupHasFlavor(nMaxSpecies,nX_P), &
      Bal_HasSelectedT(nX_P), Bal_InitialEval(nX_P), Bal_AcceptReady(nX_P), Bal_HaveCoeffState(nX_P), &
      Bal_HaveMuE(nX_P), Bal_HaveMuM(nX_P), Bal_HaveMuNP(nX_P), Bal_LastHaveMuM(nX_P), &
      Bal_ReuseNonMuon(nX_P), Bal_ReuseMuon(nX_P), &
      Bal_ValuesReady(nX_P), Bal_EquilibriumReady(nX_P), Bal_RatesReady(nX_P), Bal_ActualCoeffs(nX_P), &
      Bal_PreserveIMDProd(nX_P), Bal_HasCombined(nX_P), &
      Bal_HasAnyScat(nX_P), Bal_HasAnyPair(nX_P), Bal_HasAnyFlavScat(nX_P), &
      Bal_D_In(nX_P), Bal_T_In(nX_P), Bal_Ye_In(nX_P), Bal_Ym_In(nX_P), Bal_E_In(nX_P), Bal_V_In(3,nX_P), &
      Bal_PhysT(nX_P), Bal_PhysYe(nX_P), Bal_PhysYm(nX_P), Bal_PhysE(nX_P), Bal_PhysV(3,nX_P), &
      Bal_SelectedT(nX_P), Bal_LastCoeffT(nX_P), Bal_LastCoeffYe(nX_P), Bal_LastCoeffYm(nX_P), &
      Bal_LastCoeffYp(nX_P), Bal_LastCoeffMuM(nX_P), &
      Bal_MuE(nX_P), Bal_MuM(nX_P), Bal_MuN(nX_P), Bal_MuP(nX_P), Bal_MuonZeroCap(nX_P), &
      Bal_ElecChemPot(nX_P), Bal_MuonChemPot(nX_P), Bal_ThermalE(nX_P), Bal_OutMuonZeroCap(nX_P), &
      Bal_kT(nX_P), Bal_TMeV(nX_P), Bal_Log10T(nX_P), &
      Bal_MatterTransfer(6,nX_P), Bal_LimitingMoments(7,nX_P), Bal_CandLimMoments(7,nX_P), &
      Bal_InitRadNorm(6,nX_P), Bal_FirstRadScale(6,nX_P), Bal_FamSrc(3,nX_P), &
      Bal_SpScale(6,nX_P), Bal_RadNorm(4,6,nX_P), &
      Bal_ConsRes(7,nX_P), Bal_ConsScale(7,nX_P), Bal_SrcRes(7,nX_P), Bal_SrcScale(7,nX_P), &
      Bal_MuonDestruction(2,nX_P), Bal_NativeSource(7,nX_P), Bal_SourceInventory(7,nX_P), &
      Bal_ResCons(6,nX_P), Bal_ResTauCons(nX_P), Bal_ResMatSrc(6,nX_P), &
      Bal_ResConsInv(7,nX_P), Bal_ResMatSrcInv(7,nX_P), &
      Bal_SrcByProc(7,nC,nDiagSlots), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Error = 5
      RETURN
    END IF

    DO iES = 1, nES
      iS = ( iES - 1 ) / nE_G + 1
      Bal_ChargeSign(iES) = MERGE( One, -One, MOD( iS, 2 ) == 1 )
    END DO

    Bal_nE_G          = nE_G
    Bal_nS          = nSpecies
    Bal_nF          = nF
    Bal_nES       = nES
    Bal_nVar        = nVar
    Bal_nHist       = HistoryLength
    Bal_nCol        = nCol
    Bal_nX_P      = nX_P
    Bal_FamOff      = nNativeMoments * nES
    Bal_MomOff      = Bal_FamOff + nActiveFamilies
    Bal_MaxFamBins  = MaxFamBins
    Bal_nBreak      = nBreak
    Bal_HasDiag     = CollectProcessSources
    Bal_Initialized = .TRUE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( Bal_Initialized, Bal_nE_G, Bal_nS, Bal_nF, Bal_nES, Bal_nVar, &
    !$OMP   Bal_nHist, Bal_nCol, Bal_nX_P, Bal_FamOff, Bal_MomOff, &
    !$OMP   Bal_MaxFamBins, Bal_nBreak, Bal_HasDiag )
    !$OMP TARGET ENTER DATA MAP( to: Bal_ChargeSign )
    !$OMP TARGET ENTER DATA MAP( alloc: &
    !$OMP   Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW, Bal_LimNativeOut, &
    !$OMP   Bal_State, Bal_MapValue, Bal_MapChange, Bal_RowDenom, &
    !$OMP   Bal_HistValue, Bal_HistChange, Bal_AdmissibleState, Bal_CandidateStep, &
    !$OMP   Bal_AndersonF, Bal_AndersonG, Bal_AndersonA, &
    !$OMP   Bal_AndersonFm, Bal_AndersonGm, Bal_AndersonB, Bal_AndersonAlpha, &
    !$OMP   Bal_NativeChange, Bal_FluxChange, Bal_Source, &
    !$OMP   Bal_PrimChange, Bal_PrimBefore, Bal_PrimAfter, &
    !$OMP   Bal_Proposal, Bal_ProposalChange, Bal_ProposalNative, &
    !$OMP   Bal_PrimStep, Bal_NativeStep, Bal_NativeDensFac, &
    !$OMP   Bal_ProposalDep, Bal_NumberFactor, Bal_PopCorr, Bal_FluxRatio, &
    !$OMP   Bal_PressRef, Bal_PressChg, Bal_PressBefore, &
    !$OMP   Bal_RecovNativeChg, Bal_CandLimNative, &
    !$OMP   Bal_Production, Bal_Relaxation, Bal_AngularDamp, Bal_Damping, Bal_RadResidual, &
    !$OMP   Bal_IncNative, Bal_IncPrim, Bal_IncNatDef, Bal_IncExchDef, Bal_IncLimNative, &
    !$OMP   Bal_Occ, Bal_ActVac, Bal_Target, Bal_Vac, &
    !$OMP   Bal_Dep, Bal_Flux, Bal_OccChg, Bal_FluxChg, Bal_LogFD, Bal_LogFDVac, Bal_StructZero, &
    !$OMP   Bal_Chi, Bal_Sigma, Bal_ScatGain, Bal_ScatLoss, Bal_PairGain, Bal_PairLoss, &
    !$OMP   Bal_FlavGain, Bal_FlavLoss, Bal_TotScatGain, Bal_TotScatLoss, &
    !$OMP   Bal_TotPairGain, Bal_TotPairLoss, Bal_TotFlavScatGain, Bal_TotFlavScatLoss, &
    !$OMP   Bal_SigmaByProc, Bal_SpecSrcByProc, &
    !$OMP   Bal_FamBin, Bal_BrkBin, Bal_BrkCap, Bal_InSterbenz, &
    !$OMP   Bal_BinDir, Bal_BinNumW, Bal_CapPop, Bal_CapDep, &
    !$OMP   Bal_Dir, Bal_DensBefore, Bal_DensChg, &
    !$OMP   Bal_PopRef, Bal_PopNext, Bal_PopDelta, Bal_FlavDep, Bal_FlavVac, &
    !$OMP   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks, &
    !$OMP   Bal_SlotStatus, Bal_NeedEval, Bal_StageError, Bal_ActiveList, Bal_EvalList, &
    !$OMP   Bal_nGroups, Bal_SpeciesGroup, Bal_GroupSpeciesCount, Bal_GroupSpecies, Bal_nHistSlot, &
    !$OMP   Bal_StatusCode, Bal_OpCode, Bal_ReasonCode, Bal_WorkCounts, &
    !$OMP   Bal_RadTest, Bal_ConsTest, Bal_SrcTest, &
    !$OMP   Bal_ActiveMatter, Bal_Enabled, Bal_EmAbECIso, Bal_BoundMuon, &
    !$OMP   Bal_GroupHasPair, Bal_GroupHasFlavor, &
    !$OMP   Bal_HasSelectedT, Bal_InitialEval, Bal_AcceptReady, Bal_HaveCoeffState, &
    !$OMP   Bal_HaveMuE, Bal_HaveMuM, Bal_HaveMuNP, Bal_LastHaveMuM, Bal_ReuseNonMuon, Bal_ReuseMuon, &
    !$OMP   Bal_ValuesReady, Bal_EquilibriumReady, Bal_RatesReady, Bal_ActualCoeffs, &
    !$OMP   Bal_PreserveIMDProd, Bal_HasCombined, Bal_HasAnyScat, Bal_HasAnyPair, Bal_HasAnyFlavScat, &
    !$OMP   Bal_D_In, Bal_T_In, Bal_Ye_In, Bal_Ym_In, Bal_E_In, Bal_V_In, &
    !$OMP   Bal_PhysT, Bal_PhysYe, Bal_PhysYm, Bal_PhysE, Bal_PhysV, &
    !$OMP   Bal_SelectedT, Bal_LastCoeffT, Bal_LastCoeffYe, Bal_LastCoeffYm, &
    !$OMP   Bal_LastCoeffYp, Bal_LastCoeffMuM, &
    !$OMP   Bal_MuE, Bal_MuM, Bal_MuN, Bal_MuP, Bal_MuonZeroCap, &
    !$OMP   Bal_ElecChemPot, Bal_MuonChemPot, Bal_ThermalE, Bal_OutMuonZeroCap, &
    !$OMP   Bal_kT, Bal_TMeV, Bal_Log10T, &
    !$OMP   Bal_MatterTransfer, Bal_LimitingMoments, Bal_CandLimMoments, &
    !$OMP   Bal_InitRadNorm, Bal_FirstRadScale, Bal_FamSrc, Bal_SpScale, Bal_RadNorm, &
    !$OMP   Bal_ConsRes, Bal_ConsScale, Bal_SrcRes, Bal_SrcScale, &
    !$OMP   Bal_MuonDestruction, Bal_NativeSource, Bal_SourceInventory, &
    !$OMP   Bal_ResCons, Bal_ResTauCons, Bal_ResMatSrc, Bal_ResConsInv, Bal_ResMatSrcInv, Bal_SrcByProc )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( Bal_Initialized, Bal_nE_G, Bal_nS, Bal_nF, Bal_nES, Bal_nVar, &
    !$ACC   Bal_nHist, Bal_nCol, Bal_nX_P, Bal_FamOff, Bal_MomOff, &
    !$ACC   Bal_MaxFamBins, Bal_nBreak, Bal_HasDiag )
    !$ACC ENTER DATA COPYIN( Bal_ChargeSign )
    !$ACC ENTER DATA CREATE( &
    !$ACC   Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW, Bal_LimNativeOut, &
    !$ACC   Bal_State, Bal_MapValue, Bal_MapChange, Bal_RowDenom, &
    !$ACC   Bal_HistValue, Bal_HistChange, Bal_AdmissibleState, Bal_CandidateStep, &
    !$ACC   Bal_AndersonF, Bal_AndersonG, Bal_AndersonA, &
    !$ACC   Bal_AndersonFm, Bal_AndersonGm, Bal_AndersonB, Bal_AndersonAlpha, &
    !$ACC   Bal_NativeChange, Bal_FluxChange, Bal_Source, &
    !$ACC   Bal_PrimChange, Bal_PrimBefore, Bal_PrimAfter, &
    !$ACC   Bal_Proposal, Bal_ProposalChange, Bal_ProposalNative, &
    !$ACC   Bal_PrimStep, Bal_NativeStep, Bal_NativeDensFac, &
    !$ACC   Bal_ProposalDep, Bal_NumberFactor, Bal_PopCorr, Bal_FluxRatio, &
    !$ACC   Bal_PressRef, Bal_PressChg, Bal_PressBefore, &
    !$ACC   Bal_RecovNativeChg, Bal_CandLimNative, &
    !$ACC   Bal_Production, Bal_Relaxation, Bal_AngularDamp, Bal_Damping, Bal_RadResidual, &
    !$ACC   Bal_IncNative, Bal_IncPrim, Bal_IncNatDef, Bal_IncExchDef, Bal_IncLimNative, &
    !$ACC   Bal_Occ, Bal_ActVac, Bal_Target, Bal_Vac, &
    !$ACC   Bal_Dep, Bal_Flux, Bal_OccChg, Bal_FluxChg, Bal_LogFD, Bal_LogFDVac, Bal_StructZero, &
    !$ACC   Bal_Chi, Bal_Sigma, Bal_ScatGain, Bal_ScatLoss, Bal_PairGain, Bal_PairLoss, &
    !$ACC   Bal_FlavGain, Bal_FlavLoss, Bal_TotScatGain, Bal_TotScatLoss, &
    !$ACC   Bal_TotPairGain, Bal_TotPairLoss, Bal_TotFlavScatGain, Bal_TotFlavScatLoss, &
    !$ACC   Bal_SigmaByProc, Bal_SpecSrcByProc, &
    !$ACC   Bal_FamBin, Bal_BrkBin, Bal_BrkCap, Bal_InSterbenz, &
    !$ACC   Bal_BinDir, Bal_BinNumW, Bal_CapPop, Bal_CapDep, &
    !$ACC   Bal_Dir, Bal_DensBefore, Bal_DensChg, &
    !$ACC   Bal_PopRef, Bal_PopNext, Bal_PopDelta, Bal_FlavDep, Bal_FlavVac, &
    !$ACC   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks, &
    !$ACC   Bal_SlotStatus, Bal_NeedEval, Bal_StageError, Bal_ActiveList, Bal_EvalList, &
    !$ACC   Bal_nGroups, Bal_SpeciesGroup, Bal_GroupSpeciesCount, Bal_GroupSpecies, Bal_nHistSlot, &
    !$ACC   Bal_StatusCode, Bal_OpCode, Bal_ReasonCode, Bal_WorkCounts, &
    !$ACC   Bal_RadTest, Bal_ConsTest, Bal_SrcTest, &
    !$ACC   Bal_ActiveMatter, Bal_Enabled, Bal_EmAbECIso, Bal_BoundMuon, &
    !$ACC   Bal_GroupHasPair, Bal_GroupHasFlavor, &
    !$ACC   Bal_HasSelectedT, Bal_InitialEval, Bal_AcceptReady, Bal_HaveCoeffState, &
    !$ACC   Bal_HaveMuE, Bal_HaveMuM, Bal_HaveMuNP, Bal_LastHaveMuM, Bal_ReuseNonMuon, Bal_ReuseMuon, &
    !$ACC   Bal_ValuesReady, Bal_EquilibriumReady, Bal_RatesReady, Bal_ActualCoeffs, &
    !$ACC   Bal_PreserveIMDProd, Bal_HasCombined, Bal_HasAnyScat, Bal_HasAnyPair, Bal_HasAnyFlavScat, &
    !$ACC   Bal_D_In, Bal_T_In, Bal_Ye_In, Bal_Ym_In, Bal_E_In, Bal_V_In, &
    !$ACC   Bal_PhysT, Bal_PhysYe, Bal_PhysYm, Bal_PhysE, Bal_PhysV, &
    !$ACC   Bal_SelectedT, Bal_LastCoeffT, Bal_LastCoeffYe, Bal_LastCoeffYm, &
    !$ACC   Bal_LastCoeffYp, Bal_LastCoeffMuM, &
    !$ACC   Bal_MuE, Bal_MuM, Bal_MuN, Bal_MuP, Bal_MuonZeroCap, &
    !$ACC   Bal_ElecChemPot, Bal_MuonChemPot, Bal_ThermalE, Bal_OutMuonZeroCap, &
    !$ACC   Bal_kT, Bal_TMeV, Bal_Log10T, &
    !$ACC   Bal_MatterTransfer, Bal_LimitingMoments, Bal_CandLimMoments, &
    !$ACC   Bal_InitRadNorm, Bal_FirstRadScale, Bal_FamSrc, Bal_SpScale, Bal_RadNorm, &
    !$ACC   Bal_ConsRes, Bal_ConsScale, Bal_SrcRes, Bal_SrcScale, &
    !$ACC   Bal_MuonDestruction, Bal_NativeSource, Bal_SourceInventory, &
    !$ACC   Bal_ResCons, Bal_ResTauCons, Bal_ResMatSrc, Bal_ResConsInv, Bal_ResMatSrcInv, Bal_SrcByProc )
#endif

    Error = 0
  END SUBROUTINE InitializeBalancedSolverStorage


  SUBROUTINE FinalizeBalancedSolverStorage()
    ! Release GPU device mappings and host allocations for balanced solver scratch.
    IF ( .NOT. Bal_Initialized ) RETURN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( release: &
    !$OMP   Bal_ChargeSign, &
    !$OMP   Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW, Bal_LimNativeOut, &
    !$OMP   Bal_State, Bal_MapValue, Bal_MapChange, Bal_RowDenom, &
    !$OMP   Bal_HistValue, Bal_HistChange, Bal_AdmissibleState, Bal_CandidateStep, &
    !$OMP   Bal_AndersonF, Bal_AndersonG, Bal_AndersonA, &
    !$OMP   Bal_AndersonFm, Bal_AndersonGm, Bal_AndersonB, Bal_AndersonAlpha, &
    !$OMP   Bal_NativeChange, Bal_FluxChange, Bal_Source, &
    !$OMP   Bal_PrimChange, Bal_PrimBefore, Bal_PrimAfter, &
    !$OMP   Bal_Proposal, Bal_ProposalChange, Bal_ProposalNative, &
    !$OMP   Bal_PrimStep, Bal_NativeStep, Bal_NativeDensFac, &
    !$OMP   Bal_ProposalDep, Bal_NumberFactor, Bal_PopCorr, Bal_FluxRatio, &
    !$OMP   Bal_PressRef, Bal_PressChg, Bal_PressBefore, &
    !$OMP   Bal_RecovNativeChg, Bal_CandLimNative, &
    !$OMP   Bal_Production, Bal_Relaxation, Bal_AngularDamp, Bal_Damping, Bal_RadResidual, &
    !$OMP   Bal_IncNative, Bal_IncPrim, Bal_IncNatDef, Bal_IncExchDef, Bal_IncLimNative, &
    !$OMP   Bal_Occ, Bal_ActVac, Bal_Target, Bal_Vac, &
    !$OMP   Bal_Dep, Bal_Flux, Bal_OccChg, Bal_FluxChg, Bal_LogFD, Bal_LogFDVac, Bal_StructZero, &
    !$OMP   Bal_Chi, Bal_Sigma, Bal_ScatGain, Bal_ScatLoss, Bal_PairGain, Bal_PairLoss, &
    !$OMP   Bal_FlavGain, Bal_FlavLoss, Bal_TotScatGain, Bal_TotScatLoss, &
    !$OMP   Bal_TotPairGain, Bal_TotPairLoss, Bal_TotFlavScatGain, Bal_TotFlavScatLoss, &
    !$OMP   Bal_SigmaByProc, Bal_SpecSrcByProc, &
    !$OMP   Bal_FamBin, Bal_BrkBin, Bal_BrkCap, Bal_InSterbenz, &
    !$OMP   Bal_BinDir, Bal_BinNumW, Bal_CapPop, Bal_CapDep, &
    !$OMP   Bal_Dir, Bal_DensBefore, Bal_DensChg, &
    !$OMP   Bal_PopRef, Bal_PopNext, Bal_PopDelta, Bal_FlavDep, Bal_FlavVac, &
    !$OMP   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks, &
    !$OMP   Bal_SlotStatus, Bal_NeedEval, Bal_StageError, Bal_ActiveList, Bal_EvalList, &
    !$OMP   Bal_nGroups, Bal_SpeciesGroup, Bal_GroupSpeciesCount, Bal_GroupSpecies, Bal_nHistSlot, &
    !$OMP   Bal_StatusCode, Bal_OpCode, Bal_ReasonCode, Bal_WorkCounts, &
    !$OMP   Bal_RadTest, Bal_ConsTest, Bal_SrcTest, &
    !$OMP   Bal_ActiveMatter, Bal_Enabled, Bal_EmAbECIso, Bal_BoundMuon, &
    !$OMP   Bal_GroupHasPair, Bal_GroupHasFlavor, &
    !$OMP   Bal_HasSelectedT, Bal_InitialEval, Bal_AcceptReady, Bal_HaveCoeffState, &
    !$OMP   Bal_HaveMuE, Bal_HaveMuM, Bal_HaveMuNP, Bal_LastHaveMuM, Bal_ReuseNonMuon, Bal_ReuseMuon, &
    !$OMP   Bal_ValuesReady, Bal_EquilibriumReady, Bal_RatesReady, Bal_ActualCoeffs, &
    !$OMP   Bal_PreserveIMDProd, Bal_HasCombined, Bal_HasAnyScat, Bal_HasAnyPair, Bal_HasAnyFlavScat, &
    !$OMP   Bal_D_In, Bal_T_In, Bal_Ye_In, Bal_Ym_In, Bal_E_In, Bal_V_In, &
    !$OMP   Bal_PhysT, Bal_PhysYe, Bal_PhysYm, Bal_PhysE, Bal_PhysV, &
    !$OMP   Bal_SelectedT, Bal_LastCoeffT, Bal_LastCoeffYe, Bal_LastCoeffYm, &
    !$OMP   Bal_LastCoeffYp, Bal_LastCoeffMuM, &
    !$OMP   Bal_MuE, Bal_MuM, Bal_MuN, Bal_MuP, Bal_MuonZeroCap, &
    !$OMP   Bal_ElecChemPot, Bal_MuonChemPot, Bal_ThermalE, Bal_OutMuonZeroCap, &
    !$OMP   Bal_kT, Bal_TMeV, Bal_Log10T, &
    !$OMP   Bal_MatterTransfer, Bal_LimitingMoments, Bal_CandLimMoments, &
    !$OMP   Bal_InitRadNorm, Bal_FirstRadScale, Bal_FamSrc, Bal_SpScale, Bal_RadNorm, &
    !$OMP   Bal_ConsRes, Bal_ConsScale, Bal_SrcRes, Bal_SrcScale, &
    !$OMP   Bal_MuonDestruction, Bal_NativeSource, Bal_SourceInventory, &
    !$OMP   Bal_ResCons, Bal_ResTauCons, Bal_ResMatSrc, Bal_ResConsInv, Bal_ResMatSrcInv, Bal_SrcByProc )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA DELETE( &
    !$ACC   Bal_ChargeSign, &
    !$ACC   Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW, Bal_LimNativeOut, &
    !$ACC   Bal_State, Bal_MapValue, Bal_MapChange, Bal_RowDenom, &
    !$ACC   Bal_HistValue, Bal_HistChange, Bal_AdmissibleState, Bal_CandidateStep, &
    !$ACC   Bal_AndersonF, Bal_AndersonG, Bal_AndersonA, &
    !$ACC   Bal_AndersonFm, Bal_AndersonGm, Bal_AndersonB, Bal_AndersonAlpha, &
    !$ACC   Bal_NativeChange, Bal_FluxChange, Bal_Source, &
    !$ACC   Bal_PrimChange, Bal_PrimBefore, Bal_PrimAfter, &
    !$ACC   Bal_Proposal, Bal_ProposalChange, Bal_ProposalNative, &
    !$ACC   Bal_PrimStep, Bal_NativeStep, Bal_NativeDensFac, &
    !$ACC   Bal_ProposalDep, Bal_NumberFactor, Bal_PopCorr, Bal_FluxRatio, &
    !$ACC   Bal_PressRef, Bal_PressChg, Bal_PressBefore, &
    !$ACC   Bal_RecovNativeChg, Bal_CandLimNative, &
    !$ACC   Bal_Production, Bal_Relaxation, Bal_AngularDamp, Bal_Damping, Bal_RadResidual, &
    !$ACC   Bal_IncNative, Bal_IncPrim, Bal_IncNatDef, Bal_IncExchDef, Bal_IncLimNative, &
    !$ACC   Bal_Occ, Bal_ActVac, Bal_Target, Bal_Vac, &
    !$ACC   Bal_Dep, Bal_Flux, Bal_OccChg, Bal_FluxChg, Bal_LogFD, Bal_LogFDVac, Bal_StructZero, &
    !$ACC   Bal_Chi, Bal_Sigma, Bal_ScatGain, Bal_ScatLoss, Bal_PairGain, Bal_PairLoss, &
    !$ACC   Bal_FlavGain, Bal_FlavLoss, Bal_TotScatGain, Bal_TotScatLoss, &
    !$ACC   Bal_TotPairGain, Bal_TotPairLoss, Bal_TotFlavScatGain, Bal_TotFlavScatLoss, &
    !$ACC   Bal_SigmaByProc, Bal_SpecSrcByProc, &
    !$ACC   Bal_FamBin, Bal_BrkBin, Bal_BrkCap, Bal_InSterbenz, &
    !$ACC   Bal_BinDir, Bal_BinNumW, Bal_CapPop, Bal_CapDep, &
    !$ACC   Bal_Dir, Bal_DensBefore, Bal_DensChg, &
    !$ACC   Bal_PopRef, Bal_PopNext, Bal_PopDelta, Bal_FlavDep, Bal_FlavVac, &
    !$ACC   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks, &
    !$ACC   Bal_SlotStatus, Bal_NeedEval, Bal_StageError, Bal_ActiveList, Bal_EvalList, &
    !$ACC   Bal_nGroups, Bal_SpeciesGroup, Bal_GroupSpeciesCount, Bal_GroupSpecies, Bal_nHistSlot, &
    !$ACC   Bal_StatusCode, Bal_OpCode, Bal_ReasonCode, Bal_WorkCounts, &
    !$ACC   Bal_RadTest, Bal_ConsTest, Bal_SrcTest, &
    !$ACC   Bal_ActiveMatter, Bal_Enabled, Bal_EmAbECIso, Bal_BoundMuon, &
    !$ACC   Bal_GroupHasPair, Bal_GroupHasFlavor, &
    !$ACC   Bal_HasSelectedT, Bal_InitialEval, Bal_AcceptReady, Bal_HaveCoeffState, &
    !$ACC   Bal_HaveMuE, Bal_HaveMuM, Bal_HaveMuNP, Bal_LastHaveMuM, Bal_ReuseNonMuon, Bal_ReuseMuon, &
    !$ACC   Bal_ValuesReady, Bal_EquilibriumReady, Bal_RatesReady, Bal_ActualCoeffs, &
    !$ACC   Bal_PreserveIMDProd, Bal_HasCombined, Bal_HasAnyScat, Bal_HasAnyPair, Bal_HasAnyFlavScat, &
    !$ACC   Bal_D_In, Bal_T_In, Bal_Ye_In, Bal_Ym_In, Bal_E_In, Bal_V_In, &
    !$ACC   Bal_PhysT, Bal_PhysYe, Bal_PhysYm, Bal_PhysE, Bal_PhysV, &
    !$ACC   Bal_SelectedT, Bal_LastCoeffT, Bal_LastCoeffYe, Bal_LastCoeffYm, &
    !$ACC   Bal_LastCoeffYp, Bal_LastCoeffMuM, &
    !$ACC   Bal_MuE, Bal_MuM, Bal_MuN, Bal_MuP, Bal_MuonZeroCap, &
    !$ACC   Bal_ElecChemPot, Bal_MuonChemPot, Bal_ThermalE, Bal_OutMuonZeroCap, &
    !$ACC   Bal_kT, Bal_TMeV, Bal_Log10T, &
    !$ACC   Bal_MatterTransfer, Bal_LimitingMoments, Bal_CandLimMoments, &
    !$ACC   Bal_InitRadNorm, Bal_FirstRadScale, Bal_FamSrc, Bal_SpScale, Bal_RadNorm, &
    !$ACC   Bal_ConsRes, Bal_ConsScale, Bal_SrcRes, Bal_SrcScale, &
    !$ACC   Bal_MuonDestruction, Bal_NativeSource, Bal_SourceInventory, &
    !$ACC   Bal_ResCons, Bal_ResTauCons, Bal_ResMatSrc, Bal_ResConsInv, Bal_ResMatSrcInv, Bal_SrcByProc )
#endif

    DEALLOCATE( &
      Bal_ChargeSign, &
      Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW, Bal_LimNativeOut, &
      Bal_State, Bal_MapValue, Bal_MapChange, Bal_RowDenom, &
      Bal_HistValue, Bal_HistChange, Bal_AdmissibleState, Bal_CandidateStep, &
      Bal_AndersonF, Bal_AndersonG, Bal_AndersonA, &
      Bal_AndersonFm, Bal_AndersonGm, Bal_AndersonB, Bal_AndersonAlpha, &
      Bal_NativeChange, Bal_FluxChange, Bal_Source, &
      Bal_PrimChange, Bal_PrimBefore, Bal_PrimAfter, &
      Bal_Proposal, Bal_ProposalChange, Bal_ProposalNative, &
      Bal_PrimStep, Bal_NativeStep, Bal_NativeDensFac, &
      Bal_ProposalDep, Bal_NumberFactor, Bal_PopCorr, Bal_FluxRatio, &
      Bal_PressRef, Bal_PressChg, Bal_PressBefore, &
      Bal_RecovNativeChg, Bal_CandLimNative, &
      Bal_Production, Bal_Relaxation, Bal_AngularDamp, Bal_Damping, Bal_RadResidual, &
      Bal_IncNative, Bal_IncPrim, Bal_IncNatDef, Bal_IncExchDef, Bal_IncLimNative, &
      Bal_Occ, Bal_ActVac, Bal_Target, Bal_Vac, &
      Bal_Dep, Bal_Flux, Bal_OccChg, Bal_FluxChg, Bal_LogFD, Bal_LogFDVac, Bal_StructZero, &
      Bal_Chi, Bal_Sigma, Bal_ScatGain, Bal_ScatLoss, Bal_PairGain, Bal_PairLoss, &
      Bal_FlavGain, Bal_FlavLoss, Bal_TotScatGain, Bal_TotScatLoss, &
      Bal_TotPairGain, Bal_TotPairLoss, Bal_TotFlavScatGain, Bal_TotFlavScatLoss, &
      Bal_SigmaByProc, Bal_SpecSrcByProc, &
      Bal_FamBin, Bal_BrkBin, Bal_BrkCap, Bal_InSterbenz, &
      Bal_BinDir, Bal_BinNumW, Bal_CapPop, Bal_CapDep, &
      Bal_Dir, Bal_DensBefore, Bal_DensChg, &
      Bal_PopRef, Bal_PopNext, Bal_PopDelta, Bal_FlavDep, Bal_FlavVac, &
      Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks, &
      Bal_SlotStatus, Bal_NeedEval, Bal_StageError, Bal_ActiveList, Bal_EvalList, &
      Bal_nGroups, Bal_SpeciesGroup, Bal_GroupSpeciesCount, Bal_GroupSpecies, Bal_nHistSlot, &
      Bal_StatusCode, Bal_OpCode, Bal_ReasonCode, Bal_WorkCounts, &
      Bal_RadTest, Bal_ConsTest, Bal_SrcTest, &
      Bal_ActiveMatter, Bal_Enabled, Bal_EmAbECIso, Bal_BoundMuon, &
      Bal_GroupHasPair, Bal_GroupHasFlavor, &
      Bal_HasSelectedT, Bal_InitialEval, Bal_AcceptReady, Bal_HaveCoeffState, &
      Bal_HaveMuE, Bal_HaveMuM, Bal_HaveMuNP, Bal_LastHaveMuM, Bal_ReuseNonMuon, Bal_ReuseMuon, &
      Bal_ValuesReady, Bal_EquilibriumReady, Bal_RatesReady, Bal_ActualCoeffs, &
      Bal_PreserveIMDProd, Bal_HasCombined, Bal_HasAnyScat, Bal_HasAnyPair, Bal_HasAnyFlavScat, &
      Bal_D_In, Bal_T_In, Bal_Ye_In, Bal_Ym_In, Bal_E_In, Bal_V_In, &
      Bal_PhysT, Bal_PhysYe, Bal_PhysYm, Bal_PhysE, Bal_PhysV, &
      Bal_SelectedT, Bal_LastCoeffT, Bal_LastCoeffYe, Bal_LastCoeffYm, &
      Bal_LastCoeffYp, Bal_LastCoeffMuM, &
      Bal_MuE, Bal_MuM, Bal_MuN, Bal_MuP, Bal_MuonZeroCap, &
      Bal_ElecChemPot, Bal_MuonChemPot, Bal_ThermalE, Bal_OutMuonZeroCap, &
      Bal_kT, Bal_TMeV, Bal_Log10T, &
      Bal_MatterTransfer, Bal_LimitingMoments, Bal_CandLimMoments, &
      Bal_InitRadNorm, Bal_FirstRadScale, Bal_FamSrc, Bal_SpScale, Bal_RadNorm, &
      Bal_ConsRes, Bal_ConsScale, Bal_SrcRes, Bal_SrcScale, &
      Bal_MuonDestruction, Bal_NativeSource, Bal_SourceInventory, &
      Bal_ResCons, Bal_ResTauCons, Bal_ResMatSrc, Bal_ResConsInv, Bal_ResMatSrcInv, Bal_SrcByProc )

    Bal_Initialized = .FALSE.
    Bal_nE_G          = 0
    Bal_nS          = 0
    Bal_nF          = 0
    Bal_nES       = 0
    Bal_nVar        = 0
    Bal_nHist       = 0
    Bal_nCol        = 0
    Bal_nX_P      = 0
    Bal_HasDiag     = .FALSE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO( Bal_Initialized, Bal_nE_G, Bal_nS, Bal_nES, Bal_nX_P, Bal_HasDiag )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( Bal_Initialized, Bal_nE_G, Bal_nS, Bal_nES, Bal_nX_P, Bal_HasDiag )
#endif
  END SUBROUTINE FinalizeBalancedSolverStorage


  SUBROUTINE SetBalancedSlotInput &
    ( iX, Active, D_In, T_In, Ye_In, Ym_In, E_In, V_In, &
      ActiveMatter, Enabled, EmAbECIso, BoundMuon )
    ! Populate per-slot scalar inputs and masks before SolveNeutrinoMatterCoupling_Balanced_Batch.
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
      Bal_SlotStatus(iX) = 0
      Bal_NeedEval(iX)   = 0
      Bal_StageError(iX) = 0
      RETURN
    END IF

    Bal_SlotStatus(iX)   = 1
    Bal_NeedEval(iX)     = 0
    Bal_StageError(iX)   = 0
    Bal_D_In(iX)         = D_In
    Bal_T_In(iX)         = T_In
    Bal_Ye_In(iX)        = Ye_In
    Bal_Ym_In(iX)        = Ym_In
    Bal_E_In(iX)         = E_In
    Bal_V_In(:,iX)       = V_In
    Bal_ActiveMatter(:,iX) = ActiveMatter
    Bal_Enabled(:,iX)    = Enabled
    Bal_EmAbECIso(:,iX)  = EmAbECIso
    Bal_BoundMuon(iX)    = BoundMuon
  END SUBROUTINE SetBalancedSlotInput


  SUBROUTINE GetBalancedSlotResult &
    ( iX, Accepted, StatusCode, OpCode, ReasonCode, WorkCounts, &
      T_Out, Ye_Out, Ym_Out, E_Out, V_Out, MatterTransfer, &
      LimitingMoments, InitialRadiationNorm, FirstRadiationScale, FamilySource, &
      SpeciesScale, RadiationNorm, RadiationTest, &
      ConservationResidual, ConservationScale, ConservationTest, &
      SourceResidual, SourceScale, SourceTest, SourceByProcess )
    ! Read per-slot acceptance status, physical state, transfers, and diagnostics
    ! after SolveNeutrinoMatterCoupling_Balanced_Batch.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: StatusCode, OpCode, ReasonCode, WorkCounts(nWorkCounts)
    REAL(DP), INTENT(out) :: T_Out, Ye_Out, Ym_Out, E_Out, V_Out(3), MatterTransfer(6)
    REAL(DP), INTENT(out) :: LimitingMoments(7), InitialRadiationNorm(6), FirstRadiationScale(6), FamilySource(3)
    REAL(DP), INTENT(out) :: SpeciesScale(6), RadiationNorm(4,6)
    INTEGER,  INTENT(out) :: RadiationTest(4,6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    INTEGER,  INTENT(out) :: ConservationTest(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScale(7)
    INTEGER,  INTENT(out) :: SourceTest(7)
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC)

    Accepted             = ( Bal_SlotStatus(iX) == 2 )
    StatusCode           = Bal_StatusCode(iX)
    OpCode               = Bal_OpCode(iX)
    ReasonCode           = Bal_ReasonCode(iX)
    WorkCounts           = Bal_WorkCounts(:,iX)
    T_Out                = Bal_PhysT(iX)
    Ye_Out               = Bal_PhysYe(iX)
    Ym_Out               = Bal_PhysYm(iX)
    E_Out                = Bal_PhysE(iX)
    V_Out                = Bal_PhysV(:,iX)
    MatterTransfer       = Bal_MatterTransfer(:,iX)
    LimitingMoments      = Bal_LimitingMoments(:,iX)
    InitialRadiationNorm = Bal_InitRadNorm(:,iX)
    FirstRadiationScale  = Bal_FirstRadScale(:,iX)
    FamilySource         = Bal_FamSrc(:,iX)
    SpeciesScale         = Bal_SpScale(:,iX)
    RadiationNorm        = Bal_RadNorm(:,:,iX)
    RadiationTest        = Bal_RadTest(:,:,iX)
    ConservationResidual = Bal_ConsRes(:,iX)
    ConservationScale    = Bal_ConsScale(:,iX)
    ConservationTest     = Bal_ConsTest(:,iX)
    SourceResidual       = Bal_SrcRes(:,iX)
    SourceScale          = Bal_SrcScale(:,iX)
    SourceTest           = Bal_SrcTest(:,iX)
    IF ( Bal_HasDiag ) THEN
      SourceByProcess    = Bal_SrcByProc(:,:,iX)
    ELSE
      SourceByProcess    = Zero
    END IF
  END SUBROUTINE GetBalancedSlotResult


  SUBROUTINE SetBalancedSlotBin &
    ( iX, iES, N_In, F1_Ortho, F2_Ortho, F3_Ortho, &
      D_Est, I1_Ortho, I2_Ortho, I3_Ortho, NumWeight, EnergyWeight )
    ! Populate one spectral bin of slot iX before calling the balanced solver.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, iES
    REAL(DP), INTENT(in) :: N_In, F1_Ortho, F2_Ortho, F3_Ortho
    REAL(DP), INTENT(in) :: D_Est, I1_Ortho, I2_Ortho, I3_Ortho
    REAL(DP), INTENT(in) :: NumWeight, EnergyWeight

    Bal_NativeIn(1,iES,iX) = N_In
    Bal_NativeIn(2,iES,iX) = F1_Ortho
    Bal_NativeIn(3,iES,iX) = F2_Ortho
    Bal_NativeIn(4,iES,iX) = F3_Ortho
    Bal_PrimEst(1,iES,iX)  = D_Est
    Bal_PrimEst(2,iES,iX)  = I1_Ortho
    Bal_PrimEst(3,iES,iX)  = I2_Ortho
    Bal_PrimEst(4,iES,iX)  = I3_Ortho
    Bal_NumW(iES,iX)       = NumWeight
    Bal_EnW(iES,iX)        = EnergyWeight
  END SUBROUTINE SetBalancedSlotBin


  SUBROUTINE GetBalancedSlotBin &
    ( iX, iES, OccOut, FluxOut, DepOut, TotalNativeInc, NativeInOut )
    ! Read accepted spectral bin outputs for slot iX (TotalNativeInc includes
    ! collision increment plus separately tallied entry/final limiting increments).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES
    REAL(DP), INTENT(out) :: OccOut, FluxOut(3), DepOut, TotalNativeInc(4), NativeInOut(4)

    OccOut         = Bal_Occ(iES,iX)
    FluxOut(1)     = Bal_Flux(1,iES,iX)
    FluxOut(2)     = Bal_Flux(2,iES,iX)
    FluxOut(3)     = Bal_Flux(3,iES,iX)
    DepOut         = Bal_Dep(iES,iX)
    TotalNativeInc = Bal_NativeChange(:,iES,iX) + Bal_LimNativeOut(:,iES,iX)
    NativeInOut    = Bal_NativeIn(:,iES,iX)
  END SUBROUTINE GetBalancedSlotBin


  SUBROUTINE GetBalancedSlotProcessSource( iX, iES, iProc, RadSrc )
    ! Read accepted per-process comoving spectral radiation source (when collected).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES, iProc
    REAL(DP), INTENT(out) :: RadSrc(4)

    RadSrc(1) = Bal_SpecSrcByProc(1,iES,iProc,iX)
    RadSrc(2) = Bal_SpecSrcByProc(2,iES,iProc,iX)
    RadSrc(3) = Bal_SpecSrcByProc(3,iES,iProc,iX)
    RadSrc(4) = Bal_SpecSrcByProc(4,iES,iProc,iX)
  END SUBROUTINE GetBalancedSlotProcessSource


  SUBROUTINE GetBalancedSlotDiagnostics &
    ( iX, nES, nHist, nE_G, nF, PrimBefore, PrimChange, PressBefore, NativeChange, &
      Production, Relaxation, AngularDamp, RadResidual, IncNative, IncPrim, &
      TargetValues, Vacancies, Chi, PairGain, PairLoss, AndersonAlpha )
    ! Host-only diagnostic snapshot of slot iX for SandBox replay tools.
    INTEGER,  INTENT(in)  :: iX, nES, nHist, nE_G, nF
    REAL(DP), INTENT(out) :: PrimBefore(4,nES), PrimChange(4,nES), PressBefore(3,3,nES)
    REAL(DP), INTENT(out) :: NativeChange(4,nES), Production(nES), Relaxation(nES)
    REAL(DP), INTENT(out) :: AngularDamp(nES), RadResidual(4,nES)
    REAL(DP), INTENT(out) :: IncNative(4,nES), IncPrim(4,nES)
    REAL(DP), INTENT(out) :: TargetValues(nES), Vacancies(nES), Chi(nES)
    REAL(DP), INTENT(out) :: PairGain(nE_G,nE_G,nF,nPairSlots), PairLoss(nE_G,nE_G,nF,nPairSlots)
    REAL(DP), INTENT(out) :: AndersonAlpha(nHist)

    PrimBefore    = Bal_PrimBefore(:,:,iX)
    PrimChange    = Bal_PrimChange(:,:,iX)
    PressBefore   = Bal_PressBefore(:,:,:,iX)
    NativeChange  = Bal_NativeChange(:,:,iX)
    Production    = Bal_Production(:,iX)
    Relaxation    = Bal_Relaxation(:,iX)
    AngularDamp   = Bal_AngularDamp(:,iX)
    RadResidual   = Bal_RadResidual(:,:,iX)
    IncNative     = Bal_IncNative(:,:,iX)
    IncPrim       = Bal_IncPrim(:,:,iX)
    TargetValues  = Bal_Target(:,iX)
    Vacancies     = Bal_Vac(:,iX)
    Chi           = Bal_Chi(:,iX)
    PairGain      = Bal_PairGain(:,:,:,:,iX)
    PairLoss      = Bal_PairLoss(:,:,:,:,iX)
    AndersonAlpha = Bal_AndersonAlpha(:,iX)
  END SUBROUTINE GetBalancedSlotDiagnostics


  SUBROUTINE ConfigureReactionGroups &
    ( nE_G, nS, Enabled, nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, &
      GroupHasPair, GroupHasFlavor )
    ! Build connected species reaction-group topology for one point's process mask.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in)  :: nE_G, nS
    LOGICAL, INTENT(in)  :: Enabled(nCollisionProcesses)
    INTEGER, INTENT(out) :: nGroups
    INTEGER, INTENT(out) :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER, INTENT(out) :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL, INTENT(out) :: GroupHasPair(nMaxSpecies), GroupHasFlavor(nMaxSpecies)

    INTEGER :: iS, iS2, iFamily, gA, gB, gKeep, gDrop, iGrp, GroupMap(nMaxSpecies)
    LOGICAL :: SpActive(nMaxSpecies), HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor

    HasScat    = ( Enabled(iProc_NNS) .OR. Enabled(iProc_NES) .OR. Enabled(iProc_NMS) ) .AND. ( nE_G > 1 )
    HasPair    = Enabled(iProc_Pair) .OR. Enabled(iProc_NuPair) .OR. Enabled(iProc_Brem)
    HasLFE_LFC = Enabled(iProc_LFE) .OR. Enabled(iProc_LFC)
    HasIMD     = Enabled(iProc_IMD)
    HasFlavor  = HasLFE_LFC .OR. HasIMD

    SpActive     = .FALSE.
    SpeciesGroup = 0
    DO iS = 1, nS
      SpeciesGroup(iS) = iS
      IF ( HasScat .OR. HasPair ) SpActive(iS) = .TRUE.
    END DO

    IF ( HasPair ) THEN
      DO iFamily = 1, nS / 2
        gA = SpeciesGroup(2*iFamily - 1)
        gB = SpeciesGroup(2*iFamily)
        IF ( gA /= gB ) THEN
          gKeep = MIN( gA, gB )
          gDrop = MAX( gA, gB )
          DO iS2 = 1, nS
            IF ( SpeciesGroup(iS2) == gDrop ) SpeciesGroup(iS2) = gKeep
          END DO
        END IF
      END DO
    END IF

    IF ( HasLFE_LFC .AND. nS >= 4 ) THEN
      SpActive(1:4) = .TRUE.
      DO iS = 1, 2
        gA = SpeciesGroup(iS)
        gB = SpeciesGroup(iS + 2)
        IF ( gA /= gB ) THEN
          gKeep = MIN( gA, gB )
          gDrop = MAX( gA, gB )
          DO iS2 = 1, nS
            IF ( SpeciesGroup(iS2) == gDrop ) SpeciesGroup(iS2) = gKeep
          END DO
        END IF
      END DO
    END IF

    IF ( HasIMD .AND. nS >= 4 ) THEN
      SpActive(1:4) = .TRUE.
      DO iS = 1, 2
        gA = SpeciesGroup(iS)
        gB = SpeciesGroup(5 - iS)
        IF ( gA /= gB ) THEN
          gKeep = MIN( gA, gB )
          gDrop = MAX( gA, gB )
          DO iS2 = 1, nS
            IF ( SpeciesGroup(iS2) == gDrop ) SpeciesGroup(iS2) = gKeep
          END DO
        END IF
      END DO
    END IF

    GroupMap          = 0
    nGroups           = 0
    GroupSpeciesCount = 0
    GroupSpecies      = 0
    GroupHasPair      = .FALSE.
    GroupHasFlavor    = .FALSE.
    DO iS = 1, nS
      IF ( .NOT. SpActive(iS) ) THEN
        SpeciesGroup(iS) = 0
        CYCLE
      END IF
      gA = SpeciesGroup(iS)
      IF ( GroupMap(gA) == 0 ) THEN
        nGroups      = nGroups + 1
        GroupMap(gA) = nGroups
      END IF
      iGrp = GroupMap(gA)
      SpeciesGroup(iS) = iGrp
      GroupSpeciesCount(iGrp) = GroupSpeciesCount(iGrp) + 1
      GroupSpecies(GroupSpeciesCount(iGrp), iGrp) = iS
      IF ( HasPair )               GroupHasPair(iGrp)   = .TRUE.
      IF ( iS <= 4 .AND. HasFlavor ) GroupHasFlavor(iGrp) = .TRUE.
      IF ( iS <= 4 .AND. HasIMD )    GroupHasPair(iGrp)   = .TRUE.
    END DO
  END SUBROUTINE ConfigureReactionGroups


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Batch &
    ( nX_B, dt, Cap, Rtol, SourceTolerance, &
      T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      InteractionsEnabled, CollectProcessSources, &
      RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, MaxWallTime )
    ! Staged batch driver for the conserved-variable balanced Anderson solver
    ! (authoritative design sec:couplednative). Orchestrates small, disjoint kernels
    ! over active slots (0: incoming C2P, 1: decode+EOS+target, 2a-2e: split opacity
    ! evaluation with COLLAPSE(3) direct leptonic and COLLAPSE(2) 2D muon EmAb,
    ! 3: residual+acceptance+conserved map, 4: restriction+constrained Anderson,
    ! 5: process-source finalization) so GPU link time, VGPR usage, and CPU/GPU
    ! load balancing remain optimal with one unified code path.
    INTEGER,  INTENT(in) :: nX_B
    REAL(DP), INTENT(in) :: dt, Cap, Rtol, SourceTolerance
    REAL(DP), INTENT(in) :: T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources
    LOGICAL,  INTENT(in) :: RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,  INTENT(in) :: MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: MaxWallTime

    INTEGER        :: nE_G, nS, iX, iAct, iEv, iIter, iE1, iE3, iN_E, nActive, nEval
    INTEGER        :: iDiagSlot, StageErr
    INTEGER(INT64) :: StartTick, TickRate, CurTick
    LOGICAL        :: WallExceeded

    IF ( .NOT. Bal_Initialized .OR. nX_B < 1 .OR. nX_B > Bal_nX_P ) RETURN
    nE_G = Bal_nE_G
    nS = Bal_nS
    CALL SYSTEM_CLOCK( StartTick, TickRate )

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    ! --- GPU staged execution: disjoint kernels over active slots with COLLAPSE(3)/(2) ---
    ! --- Kernel 0: initialize active slots, incoming Anderson C2P, entry cone limiting ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP FIRSTPRIVATE( nX_B, nE_G, nS, dt, Cap, InteractionsEnabled, &
    !$OMP               CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( nX_B, nE_G, nS, dt, Cap, InteractionsEnabled, &
    !$ACC               CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
#endif
    DO iX = 1, nX_B
      IF ( Bal_SlotStatus(iX) /= 1 ) CYCLE
      CALL BalancedStage_InitSlot_Point &
        ( iX, nE_G, nS, dt, Cap, InteractionsEnabled, CollectProcessSources, &
          MaxUpdates, MaxRecoveryIterations )
    END DO

    ! --- Outer fixed-point loop over active slots ---
    DO iIter = 0, MaxUpdates
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE FROM( Bal_SlotStatus(1:nX_B) )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE HOST( Bal_SlotStatus(1:nX_B) )
#endif
      nActive = 0
      DO iX = 1, nX_B
        IF ( Bal_SlotStatus(iX) == 1 ) THEN
          nActive = nActive + 1
          Bal_ActiveList(nActive) = iX
        END IF
      END DO
      IF ( nActive == 0 ) EXIT

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO( Bal_ActiveList(1:nActive) )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( Bal_ActiveList(1:nActive) )
#endif

      ! --- Kernel 1: decode conserved state (if needed), EOS T(E) & potentials, discrete F0 ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
      !$OMP               Yp_Min, Yp_Max, V_Max, MaxCoefficientEvaluations, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
      !$ACC               Yp_Min, Yp_Max, V_Max, MaxCoefficientEvaluations, MaxRecoveryIterations )
#endif
      DO iAct = 1, nActive
        iX = Bal_ActiveList(iAct)
        CALL BalancedStage_DecodeTarget_Point &
          ( iX, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
            MaxCoefficientEvaluations, MaxRecoveryIterations )
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE FROM( Bal_SlotStatus(1:nX_B), Bal_NeedEval(1:nX_B) )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE HOST( Bal_SlotStatus(1:nX_B), Bal_NeedEval(1:nX_B) )
#endif
      nActive = 0
      nEval   = 0
      DO iX = 1, nX_B
        IF ( Bal_SlotStatus(iX) == 1 ) THEN
          nActive = nActive + 1
          Bal_ActiveList(nActive) = iX
          IF ( Bal_NeedEval(iX) == 1 ) THEN
            nEval = nEval + 1
            Bal_EvalList(nEval) = iX
          END IF
        END IF
      END DO
      IF ( nActive == 0 ) EXIT

      IF ( nEval > 0 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET UPDATE TO( Bal_EvalList(1:nEval) )
#elif defined(THORNADO_OACC)
        !$ACC UPDATE DEVICE( Bal_EvalList(1:nEval) )
#endif

        ! --- Kernel 2a: conventional opacities (EmAb_e, EC, Iso, NNS, legacy NES, Pair, NuPair, Brem) ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iDiagSlot, StageErr ) &
        !$OMP FIRSTPRIVATE( nEval, CollectProcessSources )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iDiagSlot, StageErr ) &
        !$ACC FIRSTPRIVATE( nEval, CollectProcessSources )
#endif
        DO iEv = 1, nEval
          iX     = Bal_EvalList(iEv)
          iDiagSlot = MERGE( iX, 1, Bal_HasDiag )
          CALL CoeffStage_ConventionalOpacities_Point &
            ( iX, Bal_D_In(iX), Bal_PhysT(iX), Bal_PhysYe(iX), Bal_PhysYm(iX), &
              Bal_T_In(iX), Bal_Ye_In(iX), CollectProcessSources, &
              Bal_ReuseNonMuon(iX), Bal_ReuseMuon(iX), &
              Bal_EmAbECIso(:,iX), Bal_Enabled(:,iX), Bal_NumW(:,iX), &
              Bal_Target(:,iX), Bal_Vac(:,iX), Bal_StructZero(:,iX), &
              Bal_kT(iX), Bal_Log10T(iX), &
              Bal_HaveMuE(iX), Bal_HaveMuM(iX), Bal_HaveMuNP(iX), &
              Bal_MuE(iX), Bal_MuM(iX), Bal_MuN(iX), Bal_MuP(iX), Bal_MuonZeroCap(iX), &
              Bal_Chi(:,iX), Bal_Sigma(:,iX), &
              Bal_ScatGain(:,:,:,:,iX), Bal_ScatLoss(:,:,:,:,iX), &
              Bal_PairGain(:,:,:,:,iX), Bal_PairLoss(:,:,:,:,iX), &
              Bal_FlavGain(:,:,:,:,iX), Bal_FlavLoss(:,:,:,:,iX), &
              Bal_SigmaByProc(:,:,iDiagSlot), StageErr )
          Bal_StageError(iX) = StageErr
        END DO

        ! --- Kernel 2b: table-backed leptonic kernels (NES, NMS, LFE, LFC, IMD) ---
        IF ( RunLeptonTables ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, StageErr ) FIRSTPRIVATE( nEval )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, StageErr ) FIRSTPRIVATE( nEval )
#endif
          DO iEv = 1, nEval
            iX = Bal_EvalList(iEv)
            IF ( Bal_StageError(iX) /= 0 ) CYCLE
            CALL CoeffStage_LeptonicTables_Point &
              ( iX, Bal_Enabled(:,iX), Bal_ReuseNonMuon(iX), Bal_ReuseMuon(iX), &
                Bal_TMeV(iX), Bal_MuE(iX), Bal_MuM(iX), &
                Bal_Target(:,iX), StageErr )
            IF ( StageErr /= 0 ) Bal_StageError(iX) = StageErr
          END DO
        END IF

        ! --- Kernel 2c: direct on-the-fly leptonic kernels, COLLAPSE(3) over (iEv, iE3, iE1) ---
        IF ( RunLeptonDirect ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) PRIVATE( iX, StageErr ) &
          !$OMP FIRSTPRIVATE( nEval, nE_G )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE( iX, StageErr ) &
          !$ACC FIRSTPRIVATE( nEval, nE_G )
#endif
          DO iEv = 1, nEval
            DO iE3 = 1, nE_G
              DO iE1 = 1, nE_G
                iX = Bal_EvalList(iEv)
                IF ( Bal_StageError(iX) /= 0 ) CYCLE
                CALL CoeffStage_DirectLeptonPair &
                  ( iX, iE1, iE3, Bal_Enabled(:,iX), Bal_ReuseNonMuon(iX), Bal_ReuseMuon(iX), &
                    Bal_TMeV(iX), Bal_MuE(iX), Bal_MuM(iX), Bal_Target(:,iX), StageErr )
                IF ( StageErr /= 0 ) THEN
#if defined(THORNADO_OMP_OL)
                  !$OMP ATOMIC WRITE
#elif defined(THORNADO_OACC)
                  !$ACC ATOMIC WRITE
#endif
                  Bal_StageError(iX) = StageErr
                END IF
              END DO
            END DO
          END DO
        END IF

        ! --- Kernel 2d: method-2 2D muon EmAb (Prep per slot + COLLAPSE(2) over (iEv, iN_E)) ---
        IF ( RunMuonEmAb2D ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, StageErr ) FIRSTPRIVATE( nEval )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, StageErr ) FIRSTPRIVATE( nEval )
#endif
          DO iEv = 1, nEval
            iX = Bal_EvalList(iEv)
            IF ( Bal_StageError(iX) /= 0 ) CYCLE
            CALL CoeffStage_MuonEmAb2D_Prep_Point &
              ( iX, Bal_EmAbECIso(2,iX), Bal_ReuseNonMuon(iX), Bal_D_In(iX), Bal_PhysT(iX), &
                Bal_PhysYe(iX), Bal_PhysYm(iX), Bal_TMeV(iX), StageErr )
            IF ( StageErr /= 0 ) Bal_StageError(iX) = StageErr
          END DO

#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) PRIVATE( iX, StageErr ) &
          !$OMP FIRSTPRIVATE( nEval, nE_G )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) PRIVATE( iX, StageErr ) &
          !$ACC FIRSTPRIVATE( nEval, nE_G )
#endif
          DO iEv = 1, nEval
            DO iN_E = 1, nE_G
              iX = Bal_EvalList(iEv)
              IF ( Bal_StageError(iX) /= 0 ) CYCLE
              CALL CoeffStage_MuonEmAb2D_Bin &
                ( iX, iN_E, Bal_EmAbECIso(2,iX), Bal_ReuseMuon(iX), Bal_kT(iX), Bal_TMeV(iX), &
                  Bal_MuM(iX), Bal_MuN(iX), Bal_MuP(iX), StageErr )
              IF ( StageErr /= 0 ) THEN
#if defined(THORNADO_OMP_OL)
                !$OMP ATOMIC WRITE
#elif defined(THORNADO_OACC)
                !$ACC ATOMIC WRITE
#endif
                Bal_StageError(iX) = StageErr
              END IF
            END DO
          END DO
        END IF

        ! --- Kernel 2e: pure-algebra rate finalization (general leptonic assembly, bounding, combining) ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iDiagSlot, StageErr ) &
        !$OMP FIRSTPRIVATE( nEval, CollectProcessSources )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iDiagSlot, StageErr ) &
        !$ACC FIRSTPRIVATE( nEval, CollectProcessSources )
#endif
        DO iEv = 1, nEval
          iX = Bal_EvalList(iEv)
          IF ( Bal_StageError(iX) /= 0 ) THEN
            Bal_StatusCode(iX) = Bal_StageError(iX)
            Bal_OpCode(iX)     = iOp_EvalCoeff
            Bal_ReasonCode(iX) = iReason_CoeffFailed
            Bal_SlotStatus(iX) = -1
            CYCLE
          END IF
          iDiagSlot = MERGE( iX, 1, Bal_HasDiag )
          CALL CoeffStage_FinalizeRates_Point &
            ( iX, Bal_PhysT(iX), Bal_BoundMuon(iX), CollectProcessSources, &
              Bal_EmAbECIso(:,iX), Bal_Enabled(:,iX), Bal_NumW(:,iX), &
              Bal_Target(:,iX), Bal_Vac(:,iX), Bal_LogFD(:,iX), Bal_LogFDVac(:,iX), &
              Bal_StructZero(:,iX), &
              Bal_ElecChemPot(iX), Bal_MuonChemPot(iX), Bal_ThermalE(iX), &
              Bal_Chi(:,iX), Bal_Sigma(:,iX), &
              Bal_ScatGain(:,:,:,:,iX), Bal_ScatLoss(:,:,:,:,iX), &
              Bal_PairGain(:,:,:,:,iX), Bal_PairLoss(:,:,:,:,iX), &
              Bal_FlavGain(:,:,:,:,iX), Bal_FlavLoss(:,:,:,:,iX), &
              Bal_TotScatGain(:,:,:,iX), Bal_TotScatLoss(:,:,:,iX), &
              Bal_TotPairGain(:,:,:,iX), Bal_TotPairLoss(:,:,:,iX), &
              Bal_TotFlavScatGain(:,:,:,iX), Bal_TotFlavScatLoss(:,:,:,iX), &
              Bal_SigmaByProc(:,:,iDiagSlot), &
              Bal_PreserveIMDProd(iX), Bal_HasCombined(iX), &
              Bal_HasAnyScat(iX), Bal_HasAnyPair(iX), Bal_HasAnyFlavScat(iX), &
              Bal_RatesReady(iX), Bal_ActualCoeffs(iX), Bal_ValuesReady(iX), StageErr )
          IF ( StageErr /= 0 ) THEN
            Bal_StatusCode(iX) = StageErr
            Bal_OpCode(iX)     = iOp_EvalCoeff
            Bal_ReasonCode(iX) = iReason_CoeffFailed
            Bal_SlotStatus(iX) = -1
          ELSE
            Bal_LastCoeffT(iX)     = Bal_PhysT(iX)
            Bal_LastCoeffYe(iX)    = Bal_PhysYe(iX)
            Bal_LastCoeffYm(iX)    = Bal_PhysYm(iX)
            Bal_LastCoeffYp(iX)    = Bal_PhysYe(iX) + Bal_PhysYm(iX)
            Bal_LastCoeffMuM(iX)   = Bal_MuM(iX)
            Bal_LastHaveMuM(iX)    = Bal_HaveMuM(iX)
            Bal_HaveCoeffState(iX) = .TRUE.
          END IF
        END DO
      END IF

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO( Bal_ActiveList(1:nActive) )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( Bal_ActiveList(1:nActive) )
#endif

      ! --- Kernel 3: collision sources, residual, acceptance check, frozen-coeff conserved map ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, nS, dt, Cap, Rtol, SourceTolerance, iIter, MaxUpdates )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, nS, dt, Cap, Rtol, SourceTolerance, iIter, MaxUpdates )
#endif
      DO iAct = 1, nActive
        iX = Bal_ActiveList(iAct)
        IF ( Bal_SlotStatus(iX) /= 1 ) CYCLE
        CALL BalancedStage_ResidualMap_Point &
          ( iX, nE_G, nS, dt, Cap, Rtol, SourceTolerance, iIter, MaxUpdates )
      END DO

      ! --- Kernel 4: primary candidate restriction and constrained Anderson update ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
      !$OMP               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
      !$ACC               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#endif
      DO iAct = 1, nActive
        iX = Bal_ActiveList(iAct)
        IF ( Bal_SlotStatus(iX) /= 1 ) CYCLE
        CALL BalancedStage_RestrictAnderson_Point &
          ( iX, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
            V_Max, MaxRecoveryIterations )
      END DO

      WallExceeded = .FALSE.
      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) WallExceeded = .TRUE.
      END IF
      IF ( WallExceeded ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX ) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX ) FIRSTPRIVATE( nActive )
#endif
        DO iAct = 1, nActive
          iX = Bal_ActiveList(iAct)
          IF ( Bal_SlotStatus(iX) == 1 ) THEN
            Bal_StatusCode(iX) = 7
            Bal_OpCode(iX)     = iOp_BalancedStage
            Bal_ReasonCode(iX) = iReason_BudgetExhausted
            Bal_SlotStatus(iX) = -1
          END IF
        END DO
        EXIT
      END IF
    END DO

    ! --- Kernel 5: finalize process-source diagnostics and add within-stage limiting tallies ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO FIRSTPRIVATE( nX_B, nE_G, nS, CollectProcessSources )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR FIRSTPRIVATE( nX_B, nE_G, nS, CollectProcessSources )
#endif
    DO iX = 1, nX_B
      IF ( Bal_SlotStatus(iX) == 0 ) CYCLE
      CALL BalancedStage_FinalizeSlot_Point( iX, nE_G, nS, CollectProcessSources )
    END DO

#else
    ! --- CPU cache-resident execution: one OpenMP loop over slots calling the exact same stages ---
#if defined(THORNADO_OMP)
    !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)
#endif
    DO iX = 1, nX_B
      CALL SolveNeutrinoMatterCoupling_Balanced_Slot &
        ( iX, dt, Cap, Rtol, SourceTolerance, &
          T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          InteractionsEnabled, CollectProcessSources, &
          RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
          MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, &
          MaxWallTime, StartTick, TickRate )
    END DO
#endif
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Batch


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Slot &
    ( iX, dt, Cap, Rtol, SourceTolerance, &
      T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      InteractionsEnabled, CollectProcessSources, &
      RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, &
      MaxWallTime, StartTick, TickRate )
    ! Host-CPU cache-resident single-slot driver calling the exact same staged
    ! routines as SolveNeutrinoMatterCoupling_Balanced_Batch. Enables thread-local
    ! slot reuse (1 slot/thread) across a single OpenMP loop over all spatial points
    ! with zero micro-batch barriers and minimal cache footprint.
    INTEGER,        INTENT(in) :: iX
    REAL(DP),       INTENT(in) :: dt, Cap, Rtol, SourceTolerance
    REAL(DP),       INTENT(in) :: T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,        INTENT(in) :: InteractionsEnabled, CollectProcessSources
    LOGICAL,        INTENT(in) :: RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,        INTENT(in) :: MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP),       INTENT(in) :: MaxWallTime
    INTEGER(INT64), INTENT(in) :: StartTick, TickRate

    INTEGER        :: nE_G, nS, iIter, iN_E, iDiagSlot, StageErr
    INTEGER(INT64) :: CurTick

    IF ( .NOT. Bal_Initialized .OR. iX < 1 .OR. iX > Bal_nX_P ) RETURN
    IF ( Bal_SlotStatus(iX) /= 1 ) RETURN
    nE_G = Bal_nE_G
    nS   = Bal_nS

    CALL BalancedStage_InitSlot_Point &
      ( iX, nE_G, nS, dt, Cap, InteractionsEnabled, CollectProcessSources, &
        MaxUpdates, MaxRecoveryIterations )

    iDiagSlot = MERGE( iX, 1, Bal_HasDiag )
    DO iIter = 0, MaxUpdates
      IF ( Bal_SlotStatus(iX) /= 1 ) EXIT

      CALL BalancedStage_DecodeTarget_Point &
        ( iX, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          MaxCoefficientEvaluations, MaxRecoveryIterations )
      IF ( Bal_SlotStatus(iX) /= 1 ) EXIT

      IF ( Bal_NeedEval(iX) == 1 ) THEN
        CALL CoeffStage_ConventionalOpacities_Point &
          ( iX, Bal_D_In(iX), Bal_PhysT(iX), Bal_PhysYe(iX), Bal_PhysYm(iX), &
            Bal_T_In(iX), Bal_Ye_In(iX), CollectProcessSources, &
            Bal_ReuseNonMuon(iX), Bal_ReuseMuon(iX), &
            Bal_EmAbECIso(:,iX), Bal_Enabled(:,iX), Bal_NumW(:,iX), &
            Bal_Target(:,iX), Bal_Vac(:,iX), Bal_StructZero(:,iX), &
            Bal_kT(iX), Bal_Log10T(iX), &
            Bal_HaveMuE(iX), Bal_HaveMuM(iX), Bal_HaveMuNP(iX), &
            Bal_MuE(iX), Bal_MuM(iX), Bal_MuN(iX), Bal_MuP(iX), Bal_MuonZeroCap(iX), &
            Bal_Chi(:,iX), Bal_Sigma(:,iX), &
            Bal_ScatGain(:,:,:,:,iX), Bal_ScatLoss(:,:,:,:,iX), &
            Bal_PairGain(:,:,:,:,iX), Bal_PairLoss(:,:,:,:,iX), &
            Bal_FlavGain(:,:,:,:,iX), Bal_FlavLoss(:,:,:,:,iX), &
            Bal_SigmaByProc(:,:,iDiagSlot), StageErr )
        Bal_StageError(iX) = StageErr

        IF ( RunLeptonTables .AND. Bal_StageError(iX) == 0 ) THEN
          CALL CoeffStage_LeptonicTables_Point &
            ( iX, Bal_Enabled(:,iX), Bal_ReuseNonMuon(iX), Bal_ReuseMuon(iX), &
              Bal_TMeV(iX), Bal_MuE(iX), Bal_MuM(iX), &
              Bal_Target(:,iX), StageErr )
          IF ( StageErr /= 0 ) Bal_StageError(iX) = StageErr
        END IF

        IF ( RunLeptonDirect .AND. Bal_StageError(iX) == 0 ) THEN
          CALL CoeffStage_DirectLeptonGrid_Point &
            ( iX, Bal_Enabled(:,iX), Bal_ReuseNonMuon(iX), Bal_ReuseMuon(iX), &
              Bal_TMeV(iX), Bal_MuE(iX), Bal_MuM(iX), &
              Bal_Target(:,iX), StageErr )
          IF ( StageErr /= 0 ) Bal_StageError(iX) = StageErr
        END IF

        IF ( RunMuonEmAb2D .AND. Bal_StageError(iX) == 0 ) THEN
          CALL CoeffStage_MuonEmAb2D_Prep_Point &
            ( iX, Bal_EmAbECIso(2,iX), Bal_ReuseNonMuon(iX), Bal_D_In(iX), Bal_PhysT(iX), &
              Bal_PhysYe(iX), Bal_PhysYm(iX), Bal_TMeV(iX), StageErr )
          IF ( StageErr /= 0 ) Bal_StageError(iX) = StageErr
          IF ( Bal_StageError(iX) == 0 .AND. Bal_EmAbECIso(2,iX) .AND. .NOT. Bal_ReuseMuon(iX) ) THEN
            DO iN_E = 1, nE_G
              CALL CoeffStage_MuonEmAb2D_Bin &
                ( iX, iN_E, .TRUE., .FALSE., Bal_kT(iX), Bal_TMeV(iX), &
                  Bal_MuM(iX), Bal_MuN(iX), Bal_MuP(iX), StageErr )
              IF ( StageErr /= 0 ) THEN
                Bal_StageError(iX) = StageErr
                EXIT
              END IF
            END DO
          END IF
        END IF

        IF ( Bal_StageError(iX) /= 0 ) THEN
          Bal_StatusCode(iX) = Bal_StageError(iX)
          Bal_OpCode(iX)     = iOp_EvalCoeff
          Bal_ReasonCode(iX) = iReason_CoeffFailed
          Bal_SlotStatus(iX) = -1
          EXIT
        END IF

        CALL CoeffStage_FinalizeRates_Point &
          ( iX, Bal_PhysT(iX), Bal_BoundMuon(iX), CollectProcessSources, &
            Bal_EmAbECIso(:,iX), Bal_Enabled(:,iX), Bal_NumW(:,iX), &
            Bal_Target(:,iX), Bal_Vac(:,iX), Bal_LogFD(:,iX), Bal_LogFDVac(:,iX), &
            Bal_StructZero(:,iX), &
            Bal_ElecChemPot(iX), Bal_MuonChemPot(iX), Bal_ThermalE(iX), &
            Bal_Chi(:,iX), Bal_Sigma(:,iX), &
            Bal_ScatGain(:,:,:,:,iX), Bal_ScatLoss(:,:,:,:,iX), &
            Bal_PairGain(:,:,:,:,iX), Bal_PairLoss(:,:,:,:,iX), &
            Bal_FlavGain(:,:,:,:,iX), Bal_FlavLoss(:,:,:,:,iX), &
            Bal_TotScatGain(:,:,:,iX), Bal_TotScatLoss(:,:,:,iX), &
            Bal_TotPairGain(:,:,:,iX), Bal_TotPairLoss(:,:,:,iX), &
            Bal_TotFlavScatGain(:,:,:,iX), Bal_TotFlavScatLoss(:,:,:,iX), &
            Bal_SigmaByProc(:,:,iDiagSlot), &
            Bal_PreserveIMDProd(iX), Bal_HasCombined(iX), &
            Bal_HasAnyScat(iX), Bal_HasAnyPair(iX), Bal_HasAnyFlavScat(iX), &
            Bal_RatesReady(iX), Bal_ActualCoeffs(iX), Bal_ValuesReady(iX), StageErr )
        IF ( StageErr /= 0 ) THEN
          Bal_StatusCode(iX) = StageErr
          Bal_OpCode(iX)     = iOp_EvalCoeff
          Bal_ReasonCode(iX) = iReason_CoeffFailed
          Bal_SlotStatus(iX) = -1
          EXIT
        END IF
        Bal_LastCoeffT(iX)     = Bal_PhysT(iX)
        Bal_LastCoeffYe(iX)    = Bal_PhysYe(iX)
        Bal_LastCoeffYm(iX)    = Bal_PhysYm(iX)
        Bal_LastCoeffYp(iX)    = Bal_PhysYe(iX) + Bal_PhysYm(iX)
        Bal_LastCoeffMuM(iX)   = Bal_MuM(iX)
        Bal_LastHaveMuM(iX)    = Bal_HaveMuM(iX)
        Bal_HaveCoeffState(iX) = .TRUE.
      END IF

      CALL BalancedStage_ResidualMap_Point &
        ( iX, nE_G, nS, dt, Cap, Rtol, SourceTolerance, iIter, MaxUpdates )
      IF ( Bal_SlotStatus(iX) /= 1 ) EXIT

      CALL BalancedStage_RestrictAnderson_Point &
        ( iX, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
          V_Max, MaxRecoveryIterations )
      IF ( Bal_SlotStatus(iX) /= 1 ) EXIT

      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          Bal_StatusCode(iX) = 7
          Bal_OpCode(iX)     = iOp_BalancedStage
          Bal_ReasonCode(iX) = iReason_BudgetExhausted
          Bal_SlotStatus(iX) = -1
          EXIT
        END IF
      END IF
    END DO

    CALL BalancedStage_FinalizeSlot_Point( iX, nE_G, nS, CollectProcessSources )
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Slot


  SUBROUTINE BalancedStage_InitSlot_Point &
    ( iX, nE_G, nSpecies, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Kernel 0 body: initialize slot arrays, recover incoming radiation via original
    ! Anderson C2P, tally entry cone limiting separately, and store Minerbo reference.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, nE_G, nSpecies, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    INTEGER  :: nES, iES, iS, iFamily, RecIters, Error, FailureBin
    LOGICAL  :: ExchFromRec, BypassFlag
    REAL(DP) :: ForwardRef(4)

    Bal_StatusCode(iX)          = 1
    Bal_OpCode(iX)              = iOp_BalancedStage
    Bal_ReasonCode(iX)          = iReason_WorkspaceNotReady
    Bal_WorkCounts(:,iX)        = 0
    Bal_PhysT(iX)               = Bal_T_In(iX)
    Bal_PhysYe(iX)              = Bal_Ye_In(iX)
    Bal_PhysYm(iX)              = Bal_Ym_In(iX)
    Bal_PhysE(iX)               = Bal_E_In(iX)
    Bal_PhysV(:,iX)             = Bal_V_In(:,iX)
    Bal_SelectedT(iX)           = Bal_T_In(iX)
    Bal_MatterTransfer(:,iX)    = Zero
    Bal_LimitingMoments(:,iX)   = Zero
    Bal_CandLimMoments(:,iX)    = Zero
    Bal_InitRadNorm(:,iX)       = Zero
    Bal_FirstRadScale(:,iX)     = Zero
    Bal_FamSrc(:,iX)            = Zero
    Bal_SpScale(:,iX)           = Zero
    Bal_RadNorm(:,:,iX)         = Zero
    Bal_RadTest(:,:,iX)         = 0
    Bal_ConsRes(:,iX)           = Zero
    Bal_ConsScale(:,iX)         = Zero
    Bal_ConsTest(:,iX)          = 0
    Bal_SrcRes(:,iX)            = Zero
    Bal_SrcScale(:,iX)          = Zero
    Bal_SrcTest(:,iX)           = 0
    IF ( Bal_HasDiag ) Bal_SrcByProc(:,:,iX) = Zero

    nES = nE_G * nSpecies
    IF ( .NOT. Bal_Initialized .OR. iX < 1 .OR. iX > Bal_nX_P ) THEN
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF
    IF ( Bal_nE_G /= nE_G .OR. Bal_nS /= nSpecies .OR. Bal_nES /= nES ) THEN
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF
    IF ( CollectProcessSources .AND. .NOT. Bal_HasDiag ) THEN
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF
    IF ( dt < Zero .OR. MaxUpdates < 0 ) THEN
      Bal_ReasonCode(iX) = iReason_InvalidInput
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    CALL ConfigureReactionGroups &
      ( nE_G, nSpecies, Bal_Enabled(:,iX), &
        Bal_nGroups(iX), Bal_SpeciesGroup(:,iX), Bal_GroupSpeciesCount(:,iX), &
        Bal_GroupSpecies(:,:,iX), Bal_GroupHasPair(:,iX), Bal_GroupHasFlavor(:,iX) )

    Bal_NativeChange(:,:,iX) = Zero
    Bal_FluxChange(:,:,iX)   = Zero
    Bal_LimNativeOut(:,:,iX) = Zero
    Bal_PrimChange(:,:,iX)   = Zero
    Bal_State(:,iX)          = Zero
    Bal_MapValue(:,iX)       = Zero
    Bal_MapChange(:,iX)      = Zero
    Bal_AndersonAlpha(:,iX)  = Zero
    Bal_StructZero(:,iX)     = .FALSE.
    IF ( CollectProcessSources ) Bal_SpecSrcByProc(:,:,:,iX) = Zero

    Bal_nHistSlot(iX)        = 0
    Bal_InitialEval(iX)      = .TRUE.
    Bal_HasSelectedT(iX)     = .FALSE.
    Bal_HaveCoeffState(iX)   = .FALSE.
    Bal_LastHaveMuM(iX)      = .FALSE.
    Bal_ReuseNonMuon(iX)     = .FALSE.
    Bal_ReuseMuon(iX)        = .FALSE.
    Bal_LastCoeffT(iX)       = Zero
    Bal_LastCoeffYe(iX)      = Zero
    Bal_LastCoeffYm(iX)      = Zero
    Bal_LastCoeffYp(iX)      = Zero
    Bal_LastCoeffMuM(iX)     = Zero
    Bal_AcceptReady(iX)      = .FALSE.
    Bal_ValuesReady(iX)      = .FALSE.
    Bal_EquilibriumReady(iX) = .FALSE.
    Bal_RatesReady(iX)       = .FALSE.
    Bal_ActualCoeffs(iX)     = .FALSE.
    Bal_PreserveIMDProd(iX)  = .FALSE.
    Bal_HasCombined(iX)      = .FALSE.
    Bal_HasAnyScat(iX)       = .FALSE.
    Bal_HasAnyPair(iX)       = .FALSE.
    Bal_HasAnyFlavScat(iX)   = .FALSE.
    Bal_HaveMuE(iX)          = .FALSE.
    Bal_HaveMuM(iX)          = .FALSE.
    Bal_HaveMuNP(iX)         = .FALSE.
    Bal_MuE(iX)              = Zero
    Bal_MuM(iX)              = Zero
    Bal_MuN(iX)              = Zero
    Bal_MuP(iX)              = Zero
    Bal_MuonZeroCap(iX)      = Zero
    Bal_ElecChemPot(iX)      = Zero
    Bal_MuonChemPot(iX)      = Zero
    Bal_ThermalE(iX)         = Zero
    Bal_OutMuonZeroCap(iX)   = Zero
    Bal_LastCoeffT(iX)       = Zero
    Bal_LastCoeffYe(iX)      = Zero
    Bal_LastCoeffYm(iX)      = Zero
    Bal_MuonDestruction(:,iX)= Zero
    Bal_NativeSource(:,iX)   = Zero
    Bal_SourceInventory(:,iX)= Zero
    Bal_ResCons(:,iX)        = Zero
    Bal_ResTauCons(iX)       = Zero
    Bal_ResMatSrc(:,iX)      = Zero
    Bal_ResConsInv(:,iX)     = Zero
    Bal_ResMatSrcInv(:,iX)   = Zero

    IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
      Bal_Occ(:,iX)      = Bal_PrimEst(1,:,iX)
      Bal_Flux(:,:,iX)   = Bal_PrimEst(2:4,:,iX)
      Bal_Dep(:,iX)      = Zero
      Bal_StatusCode(iX) = 0
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_StageBypass
      Bal_SlotStatus(iX) = 2
      RETURN
    END IF

    CALL InitializeIncomingRadiation &
      ( nES, Bal_NativeIn(:,:,iX), Bal_PrimEst(:,:,iX), Bal_V_In(:,iX), Cap, &
        InteractionsEnabled, MaxRecoveryIterations, &
        Bal_IncPrim(:,:,iX), Bal_IncNatDef(:,:,iX), Bal_IncExchDef(:,:,iX), &
        Bal_IncLimNative(:,:,iX), RecIters, ExchFromRec, BypassFlag, Error, FailureBin )
    IF ( Error /= 0 ) THEN
      Bal_StatusCode(iX) = Error
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_IncomingRecovery
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    Bal_WorkCounts(iWork_RecoverySteps,iX) = RecIters

    ! sec:limitedincoming: tally entry limiting separately; never transfer to matter.
    Bal_LimNativeOut(:,:,iX) = Bal_IncLimNative(:,:,iX)
    DO iES = 1, nES
      iS = ( iES - 1 ) / nE_G + 1
      iFamily  = ( iS + 1 ) / 2
      Bal_LimitingMoments(iFamily,iX) = Bal_LimitingMoments(iFamily,iX) &
        + Bal_ChargeSign(iES) * Bal_NumW(iES,iX) * Bal_LimNativeOut(1,iES,iX)
      Bal_LimitingMoments(4:7,iX) = Bal_LimitingMoments(4:7,iX) &
        + Bal_EnW(iES,iX) * Bal_IncExchDef(:,iES,iX)
    END DO
    Bal_IncNative(:,:,iX)     = Bal_NativeIn(:,:,iX) + Bal_IncLimNative(:,:,iX)
    Bal_IncExchDef(:,:,iX)    = Zero
    Bal_PrimBefore(:,:,iX)    = Bal_IncPrim(:,:,iX)
    Bal_PrimAfter(:,:,iX)     = Bal_IncPrim(:,:,iX)
    Bal_CandLimNative(:,:,iX) = Zero

    DO iES = 1, nES
      CALL ComputeMinerboPressure_Scalar( Bal_IncPrim(1,iES,iX), Bal_IncPrim(2:4,iES,iX), &
                                          Bal_PressRef(:,:,iES,iX), Error )
      IF ( Error /= 0 ) THEN
        Bal_StatusCode(iX) = Error
        Bal_OpCode(iX)     = iOp_BalancedStage
        Bal_ReasonCode(iX) = iReason_IncomingRecovery
        Bal_SlotStatus(iX) = -1
        RETURN
      END IF
      ForwardRef(1)   = Bal_IncPrim(1,iES,iX) + DOT_PRODUCT( Bal_V_In(:,iX), Bal_IncPrim(2:4,iES,iX) )
      ForwardRef(2:4) = Bal_IncPrim(2:4,iES,iX) + MATMUL( Bal_PressRef(:,:,iES,iX), Bal_V_In(:,iX) )
      Bal_IncNatDef(:,iES,iX) = ForwardRef - Bal_IncNative(:,iES,iX)
    END DO

    Bal_PrimChange(1,:,iX)   = -Bal_IncNatDef(1,:,iX)
    Bal_MatterTransfer(3,iX) = -DOT_PRODUCT( Bal_EnW(:,iX), Bal_IncNatDef(1,:,iX) )
    Bal_PhysE(iX)            = Bal_E_In(iX) - Bal_MatterTransfer(3,iX)
  END SUBROUTINE BalancedStage_InitSlot_Point


  SUBROUTINE BalancedStage_DecodeTarget_Point &
    ( iX, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      MaxCoefficientEvaluations, MaxRecoveryIterations )
    ! Kernel 1 body: decode conserved state when needed, check (T, Ye, Ym) cache and
    ! coefficient budget, evaluate EOS T(E), chemical potentials, and discrete target F0.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, nE_G, nSpecies, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max

    INTEGER :: RecIters, Error, EvalOp, EvalReason
    LOGICAL :: RecoverT, NeedEq, NeedMicro, NeedMicroOut

    Bal_NeedEval(iX)   = 0
    Bal_StageError(iX) = 0

    IF ( Bal_InitialEval(iX) ) THEN
      Bal_NativeChange(:,:,iX) = Zero
      Bal_FluxChange(:,:,iX)   = Zero
    ELSE IF ( .NOT. Bal_HasSelectedT(iX) ) THEN
      CALL DecodeConservedState &
        ( iX, nE_G, nSpecies, Cap, Bal_D_In(iX), Bal_Ye_In(iX), Bal_Ym_In(iX), &
          Bal_E_In(iX), Bal_V_In(:,iX), &
          Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
          Bal_PhysT(iX), Bal_PhysYe(iX), Bal_PhysYm(iX), Bal_PhysV(:,iX), &
          Bal_PhysE(iX), Bal_MatterTransfer(:,iX), Bal_CandLimMoments(:,iX), RecIters, Error )
      IF ( Error /= 0 ) THEN
        Bal_StatusCode(iX) = Error
        Bal_OpCode(iX)     = iOp_BalancedStage
        Bal_ReasonCode(iX) = iReason_DecodeFailed
        Bal_SlotStatus(iX) = -1
        RETURN
      END IF
    END IF

    NeedEq    = .TRUE.
    NeedMicro = .TRUE.
    RecoverT  = ( .NOT. Bal_InitialEval(iX) ) .AND. ( .NOT. Bal_HasSelectedT(iX) )
    IF ( Bal_InitialEval(iX) ) RecoverT = ( Bal_PhysE(iX) /= Bal_E_In(iX) )
    IF ( Bal_HasSelectedT(iX) ) Bal_PhysT(iX) = Bal_SelectedT(iX)

    IF ( Bal_HaveCoeffState(iX) .AND. .NOT. RecoverT ) THEN
      IF ( Bal_PhysT(iX) == Bal_LastCoeffT(iX) .AND. Bal_PhysYe(iX) == Bal_LastCoeffYe(iX) &
           .AND. Bal_PhysYm(iX) == Bal_LastCoeffYm(iX) ) THEN
        NeedEq    = .FALSE.
        NeedMicro = .FALSE.
      END IF
    END IF

    IF ( NeedMicro .AND. Bal_WorkCounts(iWork_CoefficientEvaluations,iX) >= MaxCoefficientEvaluations ) THEN
      Bal_StatusCode(iX) = 7
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_BudgetExhausted
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    CALL CoeffStage_RecoverEOSAndTarget_Point &
      ( iX, Bal_D_In(iX), Bal_PhysYe(iX), Bal_PhysYm(iX), Bal_PhysV(:,iX), &
        Cap, Bal_PhysE(iX), RecoverT, NeedEq, NeedMicro, Bal_BoundMuon(iX), &
        Bal_ActiveMatter(1,iX), Bal_ActiveMatter(2,iX), &
        Bal_EmAbECIso(:,iX), Bal_Enabled(:,iX), &
        Bal_HaveCoeffState(iX), Bal_LastCoeffT(iX), Bal_LastCoeffYe(iX), Bal_LastCoeffYm(iX), &
        Bal_LastCoeffYp(iX), Bal_LastCoeffMuM(iX), Bal_LastHaveMuM(iX), &
        Bal_PhysT(iX), Bal_HaveMuE(iX), Bal_HaveMuM(iX), Bal_HaveMuNP(iX), &
        Bal_MuE(iX), Bal_MuM(iX), Bal_MuN(iX), Bal_MuP(iX), Bal_MuonZeroCap(iX), &
        Bal_kT(iX), Bal_TMeV(iX), Bal_Log10T(iX), &
        Bal_ElecChemPot(iX), Bal_MuonChemPot(iX), Bal_ThermalE(iX), Bal_OutMuonZeroCap(iX), &
        Bal_Target(:,iX), Bal_Vac(:,iX), Bal_LogFD(:,iX), Bal_LogFDVac(:,iX), &
        Bal_StructZero(:,iX), &
        Bal_ValuesReady(iX), Bal_EquilibriumReady(iX), Bal_RatesReady(iX), Bal_ActualCoeffs(iX), &
        Bal_WorkCounts(iWork_TargetEvaluations,iX), Bal_WorkCounts(iWork_CoefficientEvaluations,iX), &
        NeedMicroOut, Bal_ReuseNonMuon(iX), Bal_ReuseMuon(iX), Error, EvalOp, EvalReason )
    Bal_WorkCounts(iWork_CoefficientCalls,iX) = Bal_WorkCounts(iWork_CoefficientCalls,iX) + 1
    IF ( Error /= 0 ) THEN
      Bal_StatusCode(iX) = Error
      Bal_OpCode(iX)     = EvalOp
      Bal_ReasonCode(iX) = EvalReason
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    Bal_HasSelectedT(iX) = .FALSE.
    IF ( NeedMicroOut ) THEN
      Bal_NeedEval(iX) = 1
    ELSE
      Bal_LastCoeffT(iX)     = Bal_PhysT(iX)
      Bal_LastCoeffYe(iX)    = Bal_PhysYe(iX)
      Bal_LastCoeffYm(iX)    = Bal_PhysYm(iX)
      Bal_LastCoeffYp(iX)    = Bal_PhysYe(iX) + Bal_PhysYm(iX)
      Bal_HaveCoeffState(iX) = .TRUE.
    END IF
  END SUBROUTINE BalancedStage_DecodeTarget_Point


  SUBROUTINE BalancedStage_ResidualMap_Point &
    ( iX, nE_G, nSpecies, dt, Cap, Rtol, SourceTolerance, iIter, MaxUpdates )
    ! Kernel 3 body: pure-algebra collision residual, conservation/acceptance test,
    ! and frozen-coefficient conservative map + piecewise-affine lepton correction.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, nE_G, nSpecies, iIter, MaxUpdates
    REAL(DP), INTENT(in) :: dt, Cap, Rtol, SourceTolerance

    INTEGER  :: Error, EvalReason
    LOGICAL  :: MetricAccepted
    REAL(DP) :: CompOut(2), CompIn(2)

    CALL EvaluateConservedResidual &
      ( iX, nE_G, nSpecies, dt, Cap, Bal_Enabled(:,iX), Bal_ActiveMatter(:,iX), &
        Bal_PreserveIMDProd(iX), Bal_HasCombined(iX), &
        Bal_HasAnyScat(iX), Bal_HasAnyPair(iX), Bal_HasAnyFlavScat(iX), &
        Bal_PhysV(:,iX), Bal_MatterTransfer(:,iX), Bal_FamSrc(:,iX), &
        Bal_NativeSource(:,iX), Bal_SourceInventory(:,iX), Bal_MuonDestruction(:,iX), &
        Bal_ResCons(:,iX), Bal_ResTauCons(iX), Bal_ResMatSrc(:,iX), &
        Bal_ResConsInv(:,iX), Bal_ResMatSrcInv(:,iX), Error )
    Bal_WorkCounts(iWork_SourceEvaluations,iX) = Bal_WorkCounts(iWork_SourceEvaluations,iX) + 1
    IF ( Error /= 0 ) THEN
      Bal_StatusCode(iX) = Error
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_InitialResidual
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    IF ( .NOT. Bal_AcceptReady(iX) ) THEN
      CALL ComputeInitialRadiationNorm &
        ( nE_G, nSpecies, Bal_NumW(:,iX), Bal_RadResidual(:,:,iX), &
          Bal_Damping(:,:,iX), Bal_InitRadNorm(:,iX), Error )
      IF ( Error /= 0 ) THEN
        Bal_StatusCode(iX) = Error
        Bal_OpCode(iX)     = iOp_BalancedStage
        Bal_ReasonCode(iX) = iReason_InitialAccept
        Bal_SlotStatus(iX) = -1
        RETURN
      END IF
      Bal_AcceptReady(iX) = .TRUE.
    END IF

    CompOut(1) = Bal_PhysYe(iX)
    CompOut(2) = Bal_PhysYm(iX)
    CompIn(1)  = Bal_Ye_In(iX)
    CompIn(2)  = Bal_Ym_In(iX)
    CALL CheckAcceptance_TwoMoment_OrderV &
      ( nE_G, nSpecies, Cap, Bal_NumW(:,iX), Bal_InitRadNorm(:,iX), &
        Bal_Occ(:,iX), Bal_Flux(:,:,iX), Bal_PhysV(:,iX), CompOut, CompIn, &
        Bal_ActiveMatter(1:2,iX), Bal_RadResidual(:,:,iX), &
        Bal_ResCons(:,iX), Bal_ResTauCons(iX), Bal_ResMatSrc(:,iX), &
        Bal_ResConsInv(:,iX), Bal_ResMatSrcInv(:,iX), Bal_Damping(:,:,iX), &
        Rtol, SourceTolerance, MetricAccepted, &
        Bal_RadTest(:,:,iX), Bal_ConsTest(:,iX), Bal_SrcTest(:,iX), &
        Bal_RadNorm(:,:,iX), Bal_SpScale(:,iX), &
        Bal_ConsRes(:,iX), Bal_ConsScale(:,iX), &
        Bal_SrcRes(:,iX), Bal_SrcScale(:,iX), Error )
    IF ( Error /= 0 ) THEN
      Bal_StatusCode(iX) = Error
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_InitialAccept
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    IF ( Bal_InitialEval(iX) ) Bal_FirstRadScale(:,iX) = Bal_SpScale(:,iX)
    IF ( MetricAccepted .AND. NativeConsistencyPasses( iX, nE_G, nSpecies, Rtol, Bal_SpScale(:,iX) ) ) THEN
      Bal_StatusCode(iX) = 0
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_Accepted
      Bal_SlotStatus(iX) = 2
      RETURN
    END IF
    IF ( iIter == MaxUpdates ) THEN
      Bal_StatusCode(iX) = 7
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_BudgetExhausted
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    Bal_AdmissibleState(:,iX) = Bal_State(:,iX)
    CALL FormConservedMap &
      ( iX, nE_G, nSpecies, dt, Cap, Bal_Enabled(:,iX), Bal_ActiveMatter(:,iX), &
        Bal_nGroups(iX), Bal_SpeciesGroup(:,iX), Bal_GroupSpeciesCount(:,iX), &
        Bal_GroupSpecies(:,:,iX), Bal_GroupHasPair(:,iX), Bal_GroupHasFlavor(:,iX), &
        Bal_PreserveIMDProd(iX), Bal_HasAnyPair(iX), Bal_HasAnyFlavScat(iX), &
        Bal_PhysT(iX), Bal_PhysYm(iX), Bal_PhysV(:,iX), &
        Bal_MuonChemPot(iX), Bal_OutMuonZeroCap(iX), &
        Bal_MuonDestruction(:,iX), Bal_ResCons(:,iX), Error, EvalReason )
    Bal_WorkCounts(iWork_NumberBlockSolves,iX) = Bal_WorkCounts(iWork_NumberBlockSolves,iX) + 1
    IF ( Error /= 0 ) THEN
      Bal_StatusCode(iX) = Error
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = EvalReason
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF
    IF ( ALL( Bal_MapChange(:,iX) == Zero ) ) THEN
      Bal_StatusCode(iX) = 7
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_ZeroAdvance
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    Bal_CandidateStep(:,iX) = Bal_MapChange(:,iX)
  END SUBROUTINE BalancedStage_ResidualMap_Point


  SUBROUTINE BalancedStage_RestrictAnderson_Point &
    ( iX, nE_G, nSpecies, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
      V_Max, MaxRecoveryIterations )
    ! Kernel 4 body: primary step admissibility restriction and constrained Anderson
    ! acceleration (uses Anderson C2P, SolveLS_FP_Point, and EOS T(E); zero opacities).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max

    INTEGER  :: Error
    REAL(DP) :: CandidateT, WorkSeconds(nWorkTimers)

    WorkSeconds = Zero
    CandidateT  = Bal_PhysT(iX)
    CALL RestrictPrimaryCandidate &
      ( iX, nE_G, nSpecies, Cap, Bal_D_In(iX), Bal_Ye_In(iX), Bal_Ym_In(iX), &
        Bal_E_In(iX), Bal_V_In(:,iX), &
        Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
        CandidateT, .FALSE., .TRUE., &
        Bal_PhysT(iX), Bal_PhysYe(iX), Bal_PhysYm(iX), Bal_PhysV(:,iX), &
        Bal_PhysE(iX), Bal_MatterTransfer(:,iX), Bal_CandLimMoments(:,iX), &
        Bal_SelectedT(iX), Bal_HasSelectedT(iX), Bal_WorkCounts(:,iX), WorkSeconds, Error )
    IF ( Error /= 0 ) THEN
      Bal_StatusCode(iX) = Error
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_RestrictFailed
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    Bal_MapValue(:,iX)  = Bal_State(:,iX)
    Bal_MapChange(:,iX) = Bal_CandidateStep(:,iX)
    Bal_State(:,iX)     = Bal_AdmissibleState(:,iX)

    CALL AdvanceConstrainedAnderson &
      ( iX, nE_G, nSpecies, dt, Cap, Bal_D_In(iX), Bal_Ye_In(iX), Bal_Ym_In(iX), &
        Bal_E_In(iX), Bal_V_In(:,iX), &
        Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
        Bal_nHistSlot(iX), Bal_SpScale(:,iX), Bal_SrcScale(:,iX), Bal_ResConsInv(:,iX), &
        Bal_PhysT(iX), Bal_PhysYe(iX), Bal_PhysYm(iX), Bal_PhysV(:,iX), &
        Bal_PhysE(iX), Bal_MatterTransfer(:,iX), Bal_CandLimMoments(:,iX), &
        Bal_SelectedT(iX), Bal_HasSelectedT(iX), Bal_WorkCounts(:,iX), WorkSeconds, Error )
    IF ( Error /= 0 ) THEN
      Bal_StatusCode(iX) = Error
      Bal_OpCode(iX)     = iOp_BalancedStage
      Bal_ReasonCode(iX) = iReason_AndersonFailed
      Bal_SlotStatus(iX) = -1
      RETURN
    END IF

    Bal_InitialEval(iX)              = .FALSE.
    Bal_WorkCounts(iWork_Updates,iX) = Bal_WorkCounts(iWork_Updates,iX) + 1
  END SUBROUTINE BalancedStage_RestrictAnderson_Point


  SUBROUTINE BalancedStage_FinalizeSlot_Point( iX, nE_G, nSpecies, CollectProcessSources )
    ! Kernel 5 body: collect optional per-process sources and append within-stage
    ! radiation limiting increments to accepted slots.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iX, nE_G, nSpecies
    LOGICAL, INTENT(in) :: CollectProcessSources

    INTEGER :: Error

    IF ( CollectProcessSources .AND. Bal_HasDiag ) THEN
      Bal_SrcByProc(:,:,iX)       = Zero
      Bal_SpecSrcByProc(:,:,:,iX) = Zero
      IF ( Bal_RatesReady(iX) .AND. Bal_ValuesReady(iX) ) THEN
        CALL ComputeCollisionSources &
          ( nE_G, nSpecies, Bal_Enabled(:,iX), Bal_NumW(:,iX), Bal_EnW(:,iX), &
            Bal_Target(:,iX), Bal_Vac(:,iX), Bal_Dep(:,iX), Bal_Flux(:,:,iX), &
            Bal_Occ(:,iX), Bal_ActVac(:,iX), &
            Bal_Chi(:,iX), Bal_Sigma(:,iX), &
            Bal_ScatGain(:,:,:,:,iX), Bal_ScatLoss(:,:,:,:,iX), &
            Bal_PairGain(:,:,:,:,iX), Bal_PairLoss(:,:,:,:,iX), &
            Bal_FlavGain(:,:,:,:,iX), Bal_FlavLoss(:,:,:,:,iX), &
            Bal_TotScatGain(:,:,:,iX), Bal_TotScatLoss(:,:,:,iX), &
            Bal_TotPairGain(:,:,:,iX), Bal_TotPairLoss(:,:,:,iX), &
            Bal_TotFlavScatGain(:,:,:,iX), Bal_TotFlavScatLoss(:,:,:,iX), &
            Bal_SigmaByProc(:,:,iX), &
            Bal_PreserveIMDProd(iX), Bal_HasCombined(iX), &
            Bal_HasAnyScat(iX), Bal_HasAnyPair(iX), Bal_HasAnyFlavScat(iX), &
            .TRUE., .FALSE., .FALSE., .FALSE., .FALSE., .TRUE., &
            Bal_Source(1,:,iX), Bal_Source(2:4,:,iX), Bal_FamSrc(:,iX), &
            Bal_Production(:,iX), Bal_Relaxation(:,iX), Bal_AngularDamp(:,iX), &
            Bal_SourceInventory(:,iX), Bal_NativeSource(:,iX), Bal_MuonDestruction(:,iX), &
            Bal_SrcByProc(:,:,iX), Bal_SpecSrcByProc(:,:,:,iX), Error )
      END IF
    END IF

    IF ( Bal_SlotStatus(iX) == 2 ) THEN
      Bal_LimNativeOut(:,:,iX)   = Bal_LimNativeOut(:,:,iX) + Bal_CandLimNative(:,:,iX)
      Bal_LimitingMoments(:,iX)  = Bal_LimitingMoments(:,iX) + Bal_CandLimMoments(:,iX)
    END IF
  END SUBROUTINE BalancedStage_FinalizeSlot_Point


  SUBROUTINE DecodeConservedCandidate &
    ( iX, nE_G, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      FamilyChange, MomentumChange, T_Guess, &
      MatterChange, T_Out, Ye_Out, Ym_Out, V_Out, E_Out, &
      LimitingMoments, RecoveryIterations, Error )
    ! Decode independent conserved increments via original Anderson C2P, finite
    ! energy conservation, and EOS temperature inversion (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)  :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(in)  :: FamilyChange(2), MomentumChange(3), T_Guess
    REAL(DP), INTENT(out) :: MatterChange(6), T_Out, Ye_Out, Ym_Out, V_Out(3), E_Out
    REAL(DP), INTENT(out) :: LimitingMoments(7)
    INTEGER,  INTENT(out) :: RecoveryIterations, Error

    INTEGER  :: iES, iS, iFamily, nES, BinIters, BinErr
    REAL(DP) :: NativeCand(4), Beta(3), BetaNorm, FluxNorm, CapFrac, EnergyChg, CompSum, ChargeSign
    REAL(DP) :: PBefore(3,3), PLoss(3,3), PrimLoss(4), LimExch(4), PrimGuess(4)
    REAL(DP), PARAMETER :: WarmStartLowerRatio = 0.25_DP ! warm-start C2P only when prior D is within [1/4, 4] of NativeCand(1)
    REAL(DP), PARAMETER :: WarmStartUpperRatio = 4.0_DP

    Error                        = 1
    RecoveryIterations           = 0
    MatterChange                 = Zero
    T_Out                        = Zero
    Ye_Out                       = Zero
    Ym_Out                       = Zero
    V_Out                        = Zero
    E_Out                        = Zero
    LimitingMoments              = Zero
    Bal_CandLimNative(:,:,iX) = Zero
    nES                        = nE_G * nSpecies

    MatterChange(1:2) = FamilyChange
    MatterChange(4:6) = MomentumChange
    Ye_Out            = Ye_In - FamilyChange(1)
    Ym_Out            = Ym_In - FamilyChange(2)
    Beta              = V_In  - MomentumChange
    V_Out             = Beta

    CompSum = Ye_Out + Ym_Out
    IF ( Ye_Out < Ye_Min .OR. Ye_Out > Ye_Max &
         .OR. Ym_Out < Ym_Min .OR. Ym_Out > Ym_Max &
         .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max ) RETURN

    CALL VectorNorm2_Kernel( 3, Beta, 1, BetaNorm )
    IF ( .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) RETURN

    DO iES = 1, nES
      NativeCand = Bal_IncNative(:,iES,iX) + Bal_NativeChange(:,iES,iX)
      CALL VectorNorm2_Kernel( 3, NativeCand(2:4), 1, FluxNorm )
      Error = 2
      IF ( .NOT. ( NativeCand(1) >= FluxNorm ) ) RETURN

      PrimGuess = Bal_PrimBefore(:,iES,iX)
      IF ( PrimGuess(1) > WarmStartLowerRatio * NativeCand(1) &
           .AND. PrimGuess(1) < WarmStartUpperRatio * NativeCand(1) ) THEN
        CALL RecoverIncoming_TwoMoment( NativeCand, Beta, Cap, MaxRecoveryIterations, &
                                        Bal_PrimBefore(:,iES,iX), BinIters, BinErr, &
                                        Estimate_Option = PrimGuess )
      ELSE
        CALL RecoverIncoming_TwoMoment( NativeCand, Beta, Cap, MaxRecoveryIterations, &
                                        Bal_PrimBefore(:,iES,iX), BinIters, BinErr )
      END IF
      RecoveryIterations = RecoveryIterations + BinIters
      Error = BinErr
      IF ( Error /= 0 ) RETURN

      CALL VectorNorm2_Kernel( 3, Bal_PrimBefore(2:4,iES,iX), 1, FluxNorm )
      Error = 2
      IF ( .NOT. ( Bal_PrimBefore(1,iES,iX) >= FluxNorm ) ) RETURN

      Bal_PrimChange(2:4,iES,iX) = Bal_PrimBefore(2:4,iES,iX) - Bal_IncPrim(2:4,iES,iX)
      Bal_PrimChange(1,iES,iX)   = Bal_NativeChange(1,iES,iX) - Bal_IncNatDef(1,iES,iX) &
        - DOT_PRODUCT( Beta, Bal_PrimChange(2:4,iES,iX) ) &
        + DOT_PRODUCT( MomentumChange, Bal_IncPrim(2:4,iES,iX) )

      EnergyChg = Bal_NativeChange(1,iES,iX) - Bal_IncNatDef(1,iES,iX) &
        + DOT_PRODUCT( Beta, Bal_PrimChange(2:4,iES,iX) ) &
        - DOT_PRODUCT( MomentumChange, Bal_IncPrim(2:4,iES,iX) ) &
        + Bal_IncExchDef(1,iES,iX)
      MatterChange(3) = MatterChange(3) + Bal_EnW(iES,iX) * EnergyChg

      Bal_PrimAfter(:,iES,iX) = Bal_PrimBefore(:,iES,iX)
      IF ( Bal_PrimBefore(1,iES,iX) <= Cap ) CYCLE

      CapFrac                        = Cap / Bal_PrimBefore(1,iES,iX)
      Bal_PrimAfter(1,iES,iX)    = Cap
      Bal_PrimAfter(2:4,iES,iX)  = CapFrac * Bal_PrimBefore(2:4,iES,iX)
      PrimLoss(1)                    = Cap - Bal_PrimBefore(1,iES,iX)
      PrimLoss(2:4)                  = ( PrimLoss(1) / Bal_PrimBefore(1,iES,iX) ) * Bal_PrimBefore(2:4,iES,iX)

      CALL ComputeMinerboPressure_Scalar( Bal_PrimBefore(1,iES,iX), Bal_PrimBefore(2:4,iES,iX), PBefore, Error )
      IF ( Error /= 0 ) RETURN

      PLoss                              = ( PrimLoss(1) / Bal_PrimBefore(1,iES,iX) ) * PBefore
      Bal_CandLimNative(1,iES,iX)    = PrimLoss(1) + DOT_PRODUCT( Beta, PrimLoss(2:4) )
      Bal_CandLimNative(2:4,iES,iX)  = PrimLoss(2:4) + MATMUL( PLoss, Beta )
      LimExch(1)                         = PrimLoss(1) + Two * DOT_PRODUCT( Beta, PrimLoss(2:4) )
      LimExch(2:4)                       = PrimLoss(2:4) + Beta * PrimLoss(1) + MATMUL( PLoss, Beta )

      iS   = ( iES - 1 ) / nE_G + 1
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = Bal_ChargeSign(iES)
      LimitingMoments(iFamily) = LimitingMoments(iFamily) &
        + ChargeSign * Bal_NumW(iES,iX) * Bal_CandLimNative(1,iES,iX)
      LimitingMoments(4:7) = LimitingMoments(4:7) + Bal_EnW(iES,iX) * LimExch
    END DO

    E_Out = E_In - MatterChange(3) &
      + DOT_PRODUCT( V_In, MomentumChange ) - Half * DOT_PRODUCT( MomentumChange, MomentumChange )
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
      ( D_In, E_Out, Ye_Out, Ym_Out, T_Out, T_Guess, Error )
  END SUBROUTINE DecodeConservedCandidate


  SUBROUTINE DecodeConservedState &
    ( iX, nE_G, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, LastRecoverySteps, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(inout) :: PhysT
    REAL(DP), INTENT(out)   :: PhysYe, PhysYm, PhysV(3), PhysE, MatterTransfer(6), CandLimMoments(7)
    INTEGER,  INTENT(out)   :: LastRecoverySteps, Error

    INTEGER  :: iES, iFP0, nES
    REAL(DP) :: T_Guess, FamChg(2), MomChg(3)

    nES = nE_G * nSpecies
    DO iES = 1, nES
      iFP0 = nNativeMoments * ( iES - 1 )
      Bal_NativeChange(1,iES,iX) = Bal_State(iFP0 + 1, iX)
      Bal_NativeChange(2,iES,iX) = Bal_State(iFP0 + 2, iX)
      Bal_NativeChange(3,iES,iX) = Bal_State(iFP0 + 3, iX)
      Bal_NativeChange(4,iES,iX) = Bal_State(iFP0 + 4, iX)
    END DO

    FamChg(1) = Bal_State(Bal_FamOff + 1, iX)
    FamChg(2) = Bal_State(Bal_FamOff + 2, iX)
    MomChg(1) = Bal_State(Bal_MomOff + 1, iX)
    MomChg(2) = Bal_State(Bal_MomOff + 2, iX)
    MomChg(3) = Bal_State(Bal_MomOff + 3, iX)
    T_Guess   = PhysT

    CALL DecodeConservedCandidate &
      ( iX, nE_G, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
        Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
        FamChg, MomChg, T_Guess, &
        MatterTransfer, PhysT, PhysYe, PhysYm, PhysV, PhysE, &
        CandLimMoments, LastRecoverySteps, Error )
    IF ( Error == 0 ) Bal_FluxChange(:,:,iX) = Bal_PrimChange(2:4,:,iX)
  END SUBROUTINE DecodeConservedState


  SUBROUTINE EvaluateConservedResidual &
    ( iX, nE_G, nSpecies, dt, Cap, Enabled, ActiveMatter, &
      PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      PhysV, MatterTransfer, FamilySource, NativeSource, SourceInventory, MuonDestruction, &
      ResConservation, ResTauCons, ResMatterSource, ResConsInv, ResMatSrcInv, Error )
    ! Assemble actual native R, H, G, physical inventories, and closure consistency.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, nE_G, nSpecies
    REAL(DP), INTENT(in)  :: dt, Cap
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), ActiveMatter(6)
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: PhysV(3), MatterTransfer(6)
    REAL(DP), INTENT(out) :: FamilySource(3), NativeSource(7), SourceInventory(7), MuonDestruction(2)
    REAL(DP), INTENT(out) :: ResConservation(6), ResTauCons, ResMatterSource(6)
    REAL(DP), INTENT(out) :: ResConsInv(7), ResMatSrcInv(7)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iES, iComp, nES, iDiagSlot
    REAL(DP) :: Beta(3), BetaChg(3), AlphaVal, ExchInc(4), FrameRem(4), IntChg(6), IntFrame(4)
    REAL(DP) :: MovingSrc(6), NumFrameInv, EnergyInv, MomInv(3), FrameInv(4), LimChg, LimFlux(3)
    REAL(DP) :: LeptonRes(3), LeptonInv(3), DummySrcByProc(7,nC), ExchInv(4)

    nES     = nE_G * nSpecies
    iDiagSlot = MERGE( iX, 1, Bal_HasDiag )
    Beta      = PhysV
    BetaChg   = -MatterTransfer(4:6)

    DO iES = 1, nES
      Bal_Occ(iES,iX)       = Bal_PrimAfter(1,iES,iX)
      Bal_Flux(:,iES,iX)    = Bal_PrimAfter(2:4,iES,iX)
      Bal_ActVac(iES,iX)    = One - Bal_Occ(iES,iX)
      Bal_Dep(iES,iX)       = ( Bal_IncPrim(1,iES,iX) - Bal_Target(iES,iX) ) &
        + Bal_PrimChange(1,iES,iX) + ( Bal_PrimAfter(1,iES,iX) - Bal_PrimBefore(1,iES,iX) )
      Bal_OccChg(iES,iX)    = Bal_PrimChange(1,iES,iX) &
        + ( Bal_PrimAfter(1,iES,iX) - Bal_PrimBefore(1,iES,iX) )
      Bal_FluxChg(:,iES,iX) = Bal_PrimChange(2:4,iES,iX) &
        + ( Bal_PrimAfter(2:4,iES,iX) - Bal_PrimBefore(2:4,iES,iX) )

      IF ( Bal_PrimBefore(1,iES,iX) == Zero ) THEN
        Bal_Dep(iES,iX)    = -Bal_Target(iES,iX)
        Bal_OccChg(iES,iX) = -Bal_IncPrim(1,iES,iX)
      END IF
      IF ( Bal_PrimBefore(1,iES,iX) <= Cap ) CYCLE
      Bal_Dep(iES,iX)       = Cap - Bal_Target(iES,iX)
      Bal_OccChg(iES,iX)    = Cap - Bal_IncPrim(1,iES,iX)
      LimChg                    = Cap - Bal_PrimBefore(1,iES,iX)
      LimFlux                   = ( LimChg / Bal_PrimBefore(1,iES,iX) ) * Bal_PrimBefore(2:4,iES,iX)
      Bal_FluxChg(:,iES,iX) = Bal_PrimChange(2:4,iES,iX) + LimFlux
    END DO

    MuonDestruction = Zero
    CALL ComputeCollisionSources &
      ( nE_G, nSpecies, Enabled, Bal_NumW(:,iX), Bal_EnW(:,iX), &
        Bal_Target(:,iX), Bal_Vac(:,iX), Bal_Dep(:,iX), Bal_Flux(:,:,iX), &
        Bal_Occ(:,iX), Bal_ActVac(:,iX), &
        Bal_Chi(:,iX), Bal_Sigma(:,iX), &
        Bal_ScatGain(:,:,:,:,iX), Bal_ScatLoss(:,:,:,:,iX), &
        Bal_PairGain(:,:,:,:,iX), Bal_PairLoss(:,:,:,:,iX), &
        Bal_FlavGain(:,:,:,:,iX), Bal_FlavLoss(:,:,:,:,iX), &
        Bal_TotScatGain(:,:,:,iX), Bal_TotScatLoss(:,:,:,iX), &
        Bal_TotPairGain(:,:,:,iX), Bal_TotPairLoss(:,:,:,iX), &
        Bal_TotFlavScatGain(:,:,:,iX), Bal_TotFlavScatLoss(:,:,:,iX), &
        Bal_SigmaByProc(:,:,iDiagSlot), &
        PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
        .TRUE., .TRUE., .TRUE., .TRUE., ActiveMatter(2), .FALSE., &
        Bal_Source(1,:,iX), Bal_Source(2:4,:,iX), FamilySource, &
        Bal_Production(:,iX), Bal_Relaxation(:,iX), Bal_AngularDamp(:,iX), &
        SourceInventory, NativeSource, MuonDestruction, DummySrcByProc, &
        Bal_SpecSrcByProc(:,:,:,iDiagSlot), Error )
    IF ( Error /= 0 ) RETURN

    Bal_RadResidual(:,:,iX) = Bal_NativeChange(:,:,iX) - dt * Bal_Source(:,:,iX)
    Bal_Damping(1,:,iX)     = One + dt * Bal_Relaxation(:,iX)
    DO iComp = 2, 4
      Bal_Damping(iComp,:,iX) = One + dt * Bal_AngularDamp(:,iX)
    END DO

    IntChg          = Zero
    IntFrame        = Zero
    ResConsInv(1)   = ABS( MatterTransfer(1) )
    ResConsInv(2)   = ABS( MatterTransfer(2) )
    ResConsInv(3)   = Zero
    ResConsInv(4:7) = ABS( MatterTransfer(3:6) )
    ResMatSrcInv    = ResConsInv
    ResTauCons      = Zero

    DO iES = 1, nES
      AlphaVal = DOT_PRODUCT( Beta, Bal_FluxChange(:,iES,iX) ) &
               + DOT_PRODUCT( BetaChg, Bal_IncPrim(2:4,iES,iX) )
      CALL ComputeMinerboPressureIncrement_Real &
        ( Bal_IncPrim(1,iES,iX), Bal_IncPrim(2:4,iES,iX), &
          Bal_PrimChange(1,iES,iX), Bal_FluxChange(:,iES,iX), Bal_PressChg(:,:,iES,iX), Error, &
          DnuNew_Option=Bal_PrimBefore(1,iES,iX), InuNew_Ortho_Option=Bal_PrimBefore(2:4,iES,iX), &
          PressureNew_Option=Bal_PressBefore(:,:,iES,iX) )
      IF ( Error /= 0 ) RETURN

      Bal_RecovNativeChg(1,iES,iX) = ( Bal_PrimBefore(1,iES,iX) - Bal_IncPrim(1,iES,iX) ) &
        + AlphaVal + Bal_IncNatDef(1,iES,iX)
      Bal_RecovNativeChg(2:4,iES,iX) = Bal_FluxChange(:,iES,iX) &
        + MATMUL( Bal_PressChg(:,:,iES,iX), Beta ) &
        + MATMUL( Bal_PressRef(:,:,iES,iX), BetaChg ) + Bal_IncNatDef(2:4,iES,iX)

      ExchInc(1)   = Bal_NativeChange(1,iES,iX) + AlphaVal &
        + Bal_IncExchDef(1,iES,iX) - Bal_IncNatDef(1,iES,iX)
      ExchInc(2:4) = Bal_NativeChange(2:4,iES,iX) + Beta * Bal_PrimChange(1,iES,iX) &
        + BetaChg * Bal_IncPrim(1,iES,iX) &
        + Bal_IncExchDef(2:4,iES,iX) - Bal_IncNatDef(2:4,iES,iX)

      FrameRem(1) = DOT_PRODUCT( BetaChg, Bal_IncPrim(2:4,iES,iX) ) &
        + DOT_PRODUCT( Beta, Bal_FluxChange(:,iES,iX) - Bal_NativeChange(2:4,iES,iX) ) &
        + Bal_IncExchDef(1,iES,iX) - Bal_IncNatDef(1,iES,iX)
      FrameRem(2:4) = BetaChg * Bal_IncPrim(1,iES,iX) &
        + Beta * ( Bal_PrimChange(1,iES,iX) - Bal_NativeChange(1,iES,iX) ) &
        + Bal_IncExchDef(2:4,iES,iX) - Bal_IncNatDef(2:4,iES,iX)

      IntChg(3:6) = IntChg(3:6) + Bal_EnW(iES,iX) * ExchInc
      IntFrame    = IntFrame    + Bal_EnW(iES,iX) * FrameRem

      NumFrameInv = DOT_PRODUCT( ABS( Beta ), ABS( Bal_FluxChange(:,iES,iX) ) ) &
        + DOT_PRODUCT( ABS( BetaChg ), ABS( Bal_IncPrim(2:4,iES,iX) ) )
      EnergyInv = ABS( Bal_NativeChange(1,iES,iX) ) + NumFrameInv &
        + ABS( Bal_IncExchDef(1,iES,iX) ) + ABS( Bal_IncNatDef(1,iES,iX) )
      MomInv = ABS( Bal_NativeChange(2:4,iES,iX) ) + ABS( Beta ) * ABS( Bal_PrimChange(1,iES,iX) ) &
        + ABS( BetaChg ) * ABS( Bal_IncPrim(1,iES,iX) ) &
        + ABS( Bal_IncExchDef(2:4,iES,iX) ) + ABS( Bal_IncNatDef(2:4,iES,iX) )
      ExchInv(1)   = EnergyInv
      ExchInv(2:4) = MomInv
      ResConsInv(4:7) = ResConsInv(4:7) + Bal_EnW(iES,iX) * ExchInv

      FrameInv(1) = DOT_PRODUCT( ABS( BetaChg ), ABS( Bal_IncPrim(2:4,iES,iX) ) ) &
        + DOT_PRODUCT( ABS( Beta ), ABS( Bal_FluxChange(:,iES,iX) ) ) &
        + DOT_PRODUCT( ABS( Beta ), ABS( Bal_NativeChange(2:4,iES,iX) ) ) &
        + ABS( Bal_IncExchDef(1,iES,iX) ) + ABS( Bal_IncNatDef(1,iES,iX) )
      FrameInv(2:4) = ABS( BetaChg ) * ABS( Bal_IncPrim(1,iES,iX) ) &
        + ABS( Beta ) * ( ABS( Bal_PrimChange(1,iES,iX) ) + ABS( Bal_NativeChange(1,iES,iX) ) ) &
        + ABS( Bal_IncExchDef(2:4,iES,iX) ) + ABS( Bal_IncNatDef(2:4,iES,iX) )
      ResMatSrcInv(4:7) = ResMatSrcInv(4:7) + Bal_EnW(iES,iX) * FrameInv
    END DO

    ResConservation = MatterTransfer - IntChg
    CALL ComputeLeptonConservation( nE_G, nSpecies, Bal_NumW(:,iX), Bal_State(:,iX), LeptonRes, LeptonInv )
    ResConservation(1:2) = LeptonRes(1:2)
    ResTauCons           = LeptonRes(3)
    ResConsInv(1:3)      = LeptonInv

    MovingSrc(1:2) = FamilySource(1:2)
    MovingSrc(3)   = NativeSource(4) + DOT_PRODUCT( Beta, NativeSource(5:7) )
    MovingSrc(4:6) = NativeSource(5:7) + Beta * NativeSource(4)

    ResMatterSource      = MatterTransfer - dt * MovingSrc
    ResMatterSource(3:6) = ResMatterSource(3:6) - IntFrame

    ResMatSrcInv(1:3) = ResMatSrcInv(1:3) + dt * SourceInventory(1:3)
    ResMatSrcInv(4)   = ResMatSrcInv(4) &
      + dt * ( SourceInventory(4) + DOT_PRODUCT( ABS( Beta ), SourceInventory(5:7) ) )
    ResMatSrcInv(5:7) = ResMatSrcInv(5:7) &
      + dt * ( SourceInventory(5:7) + ABS( Beta ) * SourceInventory(4) )
    Error = 0
  END SUBROUTINE EvaluateConservedResidual


  LOGICAL FUNCTION NativeConsistencyPasses( iX, nE_G, nSpecies, Rtol, SpeciesScale )
    ! Verify recovered vs independent native moments with species scale and Rtol.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, nE_G, nSpecies
    REAL(DP), INTENT(in) :: Rtol, SpeciesScale(6)

    INTEGER  :: iS, iComp, iFirst, iLast
    REAL(DP) :: WeightedDiff(nMaxStackBins), NormVal

    NativeConsistencyPasses = .FALSE.
    IF ( nE_G > nMaxStackBins ) RETURN
    DO iS = 1, nSpecies
      iFirst = ( iS - 1 ) * nE_G + 1
      iLast  = iS * nE_G
      DO iComp = 1, nNativeMoments
        WeightedDiff(1:nE_G) = SQRT( Bal_NumW(iFirst:iLast,iX) ) &
          * ( Bal_RecovNativeChg(iComp,iFirst:iLast,iX) - Bal_NativeChange(iComp,iFirst:iLast,iX) )
        CALL VectorNorm2_Kernel( nE_G, WeightedDiff(1:nE_G), 1, NormVal )
        IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS) ) ) RETURN
      END DO
    END DO
    NativeConsistencyPasses = .TRUE.
  END FUNCTION NativeConsistencyPasses


  SUBROUTINE ComputeLeptonConservation( nE_G, nSpecies, NumberWeights, StateVec, LeptonResidual, LeptonInventory )
    ! Native lepton family contraction (sec:coupledandersonfinitebalance).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    REAL(DP), INTENT(in)  :: NumberWeights(:), StateVec(:)
    REAL(DP), INTENT(out) :: LeptonResidual(3), LeptonInventory(3)

    INTEGER  :: iES, iS, iFamily, FamOff
    REAL(DP) :: IntChg(2), ChargeSign, dN

    FamOff             = nNativeMoments * nE_G * nSpecies
    IntChg             = Zero
    LeptonResidual     = Zero
    LeptonInventory(1) = ABS( StateVec(FamOff + 1) )
    LeptonInventory(2) = ABS( StateVec(FamOff + 2) )
    LeptonInventory(3) = Zero

    DO iES = 1, nE_G * nSpecies
      iS         = ( iES - 1 ) / nE_G + 1
      iFamily         = ( iS + 1 ) / 2
      ChargeSign = Bal_ChargeSign(iES)
      dN         = StateVec( nNativeMoments * ( iES - 1 ) + 1 )
      IF ( iFamily <= nActiveFamilies ) THEN
        IntChg(iFamily) = IntChg(iFamily) + ChargeSign * NumberWeights(iES) * dN
      ELSE
        LeptonResidual(3) = LeptonResidual(3) - ChargeSign * NumberWeights(iES) * dN
      END IF
      LeptonInventory(iFamily) = LeptonInventory(iFamily) + NumberWeights(iES) * ABS( dN )
    END DO
    LeptonResidual(1:2) = StateVec(FamOff+1:FamOff+2) - IntChg
  END SUBROUTINE ComputeLeptonConservation


  SUBROUTINE FormConservedMap &
    ( iX, nE_G, nSpecies, dt, Cap, Enabled, ActiveMatter, &
      nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasPair, GroupHasFlavor, &
      PreserveIMDProd, HasAnyPair, HasAnyFlavScat, &
      PhysT, PhysYm, PhysV, MuM, MuonZeroCap, MuonDestruction, ResConservation, Error, ReasonCode )
    ! Frozen-coefficient single coupled map: capped loss -> number-moment ->
    ! piecewise-affine lepton exchange -> finite momentum balance.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, nE_G, nSpecies, nGroups
    INTEGER,  INTENT(in)  :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER,  INTENT(in)  :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), ActiveMatter(6)
    LOGICAL,  INTENT(in)  :: GroupHasPair(nMaxSpecies), GroupHasFlavor(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasAnyPair, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: dt, Cap, PhysT, PhysYm, PhysV(3), MuM, MuonZeroCap
    REAL(DP), INTENT(in)  :: MuonDestruction(2), ResConservation(6)
    INTEGER,  INTENT(out) :: Error, ReasonCode

    INTEGER  :: iES, iComp, iFP0, nES
    LOGICAL  :: MovingFrame
    REAL(DP) :: Beta(3), FamilyChg(3), PressureInc(3,3), UnitP(3,3), NativeMom(3), DensChg, DensAfter
    REAL(DP) :: NativeCorr(4), MuonResp(2), MuonCap, MuonDeg

    nES      = nE_G * nSpecies
    ReasonCode = iReason_MapFailed
    MuonResp   = Zero
    IF ( ActiveMatter(2) ) THEN
      MuonCap = MuonZeroCap
      IF ( PhysYm /= Zero .AND. MuM /= Zero ) THEN
        MuonDeg = ABS( MuM ) / ( BoltzmannConstant * PhysT )
        IF ( MuonDeg > Zero ) MuonCap = ABS( PhysYm ) / TANH( MuonDeg )
      END IF
      IF ( MuonCap > Zero ) THEN
        MuonResp = dt * MuonDestruction / MuonCap
      ELSE IF ( ANY( MuonDestruction > Zero ) ) THEN
        Error      = 3
        ReasonCode = iReason_MapFailed
        RETURN
      END IF
    END IF

    Beta        = PhysV
    MovingFrame = ANY( Beta /= Zero )

    DO iES = 1, nES
      CALL ComputeCappedRadiationLoss &
        ( Bal_IncNative(:,iES,iX), Bal_PrimBefore(1,iES,iX), Bal_PrimBefore(2:4,iES,iX), &
          Bal_PressBefore(:,:,iES,iX), Beta, dt, Cap, Bal_Production(iES,iX), &
          Bal_Relaxation(iES,iX), Bal_AngularDamp(iES,iX), &
          Bal_RadResidual(:,iES,iX), &
          Bal_Proposal(1,iES,iX), Bal_Proposal(2:4,iES,iX), Bal_PrimStep(:,iES,iX), Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_MapFailed
        RETURN
      END IF

      Bal_ProposalChange(:,iES,iX) = Bal_PrimChange(:,iES,iX) + Bal_PrimStep(:,iES,iX)
      Bal_ProposalDep(iES,iX)      = ( Bal_IncPrim(1,iES,iX) - Bal_Target(iES,iX) ) &
                                         + Bal_ProposalChange(1,iES,iX)
      Bal_FluxRatio(:,iES,iX)      = Zero
      IF ( Bal_Proposal(1,iES,iX) > Zero ) &
        Bal_FluxRatio(:,iES,iX) = Bal_Proposal(2:4,iES,iX) / Bal_Proposal(1,iES,iX)

      IF ( MovingFrame ) THEN
        Bal_NumberFactor(iES,iX) = One + DOT_PRODUCT( Beta, Bal_FluxRatio(:,iES,iX) )
        CALL ComputeMinerboPressure_Scalar( One, Bal_FluxRatio(:,iES,iX), UnitP, Error )
        IF ( Error /= 0 ) RETURN
        Bal_NativeDensFac(1,iES,iX)   = Bal_NumberFactor(iES,iX)
        Bal_NativeDensFac(2:4,iES,iX) = Bal_FluxRatio(:,iES,iX) + MATMUL( UnitP, Beta )
        CALL ComputeMinerboPressureIncrement_Real &
          ( Bal_PrimBefore(1,iES,iX), Bal_PrimBefore(2:4,iES,iX), &
            Bal_PrimStep(1,iES,iX), Bal_PrimStep(2:4,iES,iX), PressureInc, Error, &
            DnuNew_Option=Bal_Proposal(1,iES,iX), InuNew_Ortho_Option=Bal_Proposal(2:4,iES,iX) )
        IF ( Error /= 0 ) RETURN
        Bal_NativeStep(1,iES,iX)   = Bal_PrimStep(1,iES,iX) + DOT_PRODUCT( Beta, Bal_PrimStep(2:4,iES,iX) )
        Bal_NativeStep(2:4,iES,iX) = Bal_PrimStep(2:4,iES,iX) + MATMUL( PressureInc, Beta )
      ELSE
        Bal_NumberFactor(iES,iX)      = One
        Bal_NativeDensFac(1,iES,iX)   = One
        Bal_NativeDensFac(2:4,iES,iX) = Bal_FluxRatio(:,iES,iX)
        Bal_NativeStep(:,iES,iX)      = Bal_PrimStep(:,iES,iX)
      END IF
      Bal_ProposalNative(:,iES,iX) = Bal_NativeChange(:,iES,iX) + Bal_NativeStep(:,iES,iX)
    END DO

    Bal_PopCorr(:,iX) = Zero
    CALL CorrectSpeciesNumberMoments &
      ( iX, nE_G, nSpecies, Enabled, dt, Cap, &
        nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasPair, GroupHasFlavor, &
        HasAnyPair, HasAnyFlavScat, &
        Bal_NumW(:,iX), Bal_NumberFactor(:,iX), Bal_Relaxation(:,iX), &
        Bal_Proposal(1,:,iX), Bal_ProposalNative(1,:,iX), Bal_ProposalDep(:,iX), &
        Bal_PopCorr(:,iX), Error )
    IF ( Error /= 0 ) THEN
      ReasonCode = iReason_NumberBlock
      RETURN
    END IF

    DO iES = 1, nES
      IF ( Bal_PopCorr(iES,iX) == Zero ) CYCLE
      Bal_PrimStep(1,iES,iX)      = Bal_PrimStep(1,iES,iX)      + Bal_PopCorr(iES,iX)
      Bal_PrimStep(2:4,iES,iX)    = Bal_PrimStep(2:4,iES,iX)    + Bal_FluxRatio(:,iES,iX) * Bal_PopCorr(iES,iX)
      Bal_Proposal(1,iES,iX)      = Bal_Proposal(1,iES,iX)      + Bal_PopCorr(iES,iX)
      Bal_Proposal(2:4,iES,iX)    = Bal_Proposal(2:4,iES,iX)    + Bal_FluxRatio(:,iES,iX) * Bal_PopCorr(iES,iX)
      Bal_ProposalDep(iES,iX)     = Bal_ProposalDep(iES,iX)     + Bal_PopCorr(iES,iX)
      NativeCorr                      = Bal_NativeDensFac(:,iES,iX) * Bal_PopCorr(iES,iX)
      Bal_NativeStep(:,iES,iX)    = Bal_NativeStep(:,iES,iX)    + NativeCorr
      Bal_ProposalNative(:,iES,iX)= Bal_ProposalNative(:,iES,iX)+ NativeCorr
      IF ( Bal_Proposal(1,iES,iX) == Zero ) THEN
        Bal_Proposal(2:4,iES,iX)     = Zero
        Bal_PrimStep(:,iES,iX)       = -Bal_PrimBefore(:,iES,iX)
        Bal_ProposalNative(:,iES,iX) = -Bal_IncNative(:,iES,iX)
        Bal_NativeStep(:,iES,iX)     = Bal_ProposalNative(:,iES,iX) - Bal_NativeChange(:,iES,iX)
      END IF
      Bal_ProposalChange(:,iES,iX) = Bal_PrimChange(:,iES,iX) + Bal_PrimStep(:,iES,iX)
    END DO

    CALL CorrectSharedLeptonExchange &
      ( iX, nE_G, nSpecies, Enabled, dt, Cap, &
        nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasFlavor, &
        PreserveIMDProd, HasAnyFlavScat, &
        Bal_NumW(:,iX), Bal_NumberFactor(:,iX), Bal_RadResidual(1,:,iX), &
        Bal_Proposal(1,:,iX), Bal_ProposalNative(1,:,iX), Bal_ProposalDep(:,iX), &
        MuonResp, Bal_State(Bal_FamOff + 2, iX), &
        Bal_PopCorr(:,iX), FamilyChg, Error, ReasonCode )
    IF ( Error /= 0 ) RETURN

    NativeMom = Zero
    DensChg   = Zero
    DensAfter = Zero
    DO iES = 1, nES
      NativeCorr                       = Bal_NativeDensFac(:,iES,iX) * Bal_PopCorr(iES,iX)
      Bal_ProposalNative(:,iES,iX) = Bal_ProposalNative(:,iES,iX) + NativeCorr
      Bal_NativeStep(:,iES,iX)     = Bal_NativeStep(:,iES,iX)     + NativeCorr
      IF ( Bal_Proposal(1,iES,iX) + Bal_PopCorr(iES,iX) == Zero ) THEN
        Bal_ProposalNative(:,iES,iX) = -Bal_IncNative(:,iES,iX)
        Bal_NativeStep(2:4,iES,iX)   = Bal_ProposalNative(2:4,iES,iX) - Bal_NativeChange(2:4,iES,iX)
      END IF
      DensChg   = DensChg   + Bal_EnW(iES,iX) * ( Bal_PrimStep(1,iES,iX) + Bal_PopCorr(iES,iX) )
      DensAfter = DensAfter + Bal_EnW(iES,iX) * ( Bal_Proposal(1,iES,iX) + Bal_PopCorr(iES,iX) )
      NativeMom = NativeMom + Bal_EnW(iES,iX) * Bal_NativeStep(2:4,iES,iX)

      iFP0 = nNativeMoments * ( iES - 1 )
      Bal_MapValue(iFP0 + 1, iX) = Bal_ProposalNative(1,iES,iX)
      Bal_MapValue(iFP0 + 2, iX) = Bal_ProposalNative(2,iES,iX)
      Bal_MapValue(iFP0 + 3, iX) = Bal_ProposalNative(3,iES,iX)
      Bal_MapValue(iFP0 + 4, iX) = Bal_ProposalNative(4,iES,iX)
    END DO

    Bal_MapValue(Bal_FamOff+1:Bal_MomOff, iX) = FamilyChg(1:2)
    Bal_MapValue(Bal_MomOff+1:Bal_nVar, iX)   = Bal_State(Bal_MomOff+1:Bal_nVar, iX) &
      + ( NativeMom + Beta * DensChg - ResConservation(4:6) ) / ( One + DensAfter )
    DO iComp = 1, 3
      IF ( .NOT. ActiveMatter(iComp + 3) ) Bal_MapValue(Bal_MomOff + iComp, iX) = Zero
    END DO
    Bal_MapChange(:,iX) = Bal_MapValue(:,iX) - Bal_State(:,iX)
    Error      = 0
    ReasonCode = iReason_OK
  END SUBROUTINE FormConservedMap


  SUBROUTINE ComputeCappedRadiationLoss &
    ( NativeIncoming, DnuBefore, InuBefore, PressureBefore, Beta, TimeStep, DnuMax, &
      Production, NumberLoss, FluxLoss, NativeResidual, &
      DnuProposal, InuProposal, PrimitiveChange, Error )
    ! Frozen-coefficient positive capped-loss update (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: NativeIncoming(4), DnuBefore, InuBefore(3), PressureBefore(3,3), Beta(3)
    REAL(DP), INTENT(in)  :: TimeStep, DnuMax, Production, NumberLoss, FluxLoss, NativeResidual(4)
    REAL(DP), INTENT(out) :: DnuProposal, InuProposal(3), PrimitiveChange(4)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iComp
    REAL(DP) :: BetaNorm, FluxNorm, VelRel, NumRHS, FluxRHS(3), ImpNumLoss, ImpFluxLoss
    REAL(DP) :: CapFrac, CapFracChg, DensChg, NumChgRHS, CapDist

    Error           = 1
    DnuProposal     = Zero
    InuProposal     = Zero
    PrimitiveChange = Zero
    IF ( .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    IF ( .NOT. ( Production >= Zero .AND. NumberLoss >= Zero .AND. FluxLoss >= NumberLoss ) ) RETURN
    CALL VectorNorm2_Kernel( 3, Beta, 1, BetaNorm )
    IF ( .NOT. ( BetaNorm < One ) ) RETURN

    Error = 2
    CALL VectorNorm2_Kernel( 3, NativeIncoming(2:4), 1, FluxNorm )
    IF ( .NOT. ( NativeIncoming(1) >= FluxNorm ) ) RETURN
    CALL VectorNorm2_Kernel( 3, InuBefore, 1, FluxNorm )
    IF ( .NOT. ( DnuBefore >= FluxNorm ) ) RETURN

    VelRel      = One / ( One + BetaNorm )
    NumRHS      = ( One - VelRel ) * DnuBefore &
                  + VelRel * ( NativeIncoming(1) - DOT_PRODUCT( Beta, InuBefore ) + TimeStep * Production )
    FluxRHS     = ( One - VelRel ) * InuBefore &
                  + VelRel * ( NativeIncoming(2:4) - MATMUL( PressureBefore, Beta ) )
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
    DO iComp = 1, 3
      IF ( .NOT. IsFiniteDP( InuProposal(iComp) ) ) RETURN
    END DO
    CALL VectorNorm2_Kernel( 3, InuProposal, 1, FluxNorm )
    IF ( .NOT. ( DnuProposal >= FluxNorm ) ) RETURN

    NumChgRHS = -VelRel * NativeResidual(1)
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
    PrimitiveChange(2:4) = -VelRel * ( NativeResidual(2:4) + TimeStep * FluxLoss * CapFracChg * InuBefore ) &
                           / ( One + ImpFluxLoss * CapFrac )
    DO iComp = 1, 4
      IF ( .NOT. IsFiniteDP( PrimitiveChange(iComp) ) ) RETURN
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
    ( nFamBins, FamBins, ChargeSign, NumberWeights, NumberFactor, DnuProposal, NativeNumberChange, &
      Chi, TargetValues, BinNumberWeight, ProposalDeparture, TimeStep, DnuMax, &
      UseMaterialResponse, MaterialResponse, MaterialChange, &
      Breakpoint, ChargeValue, ChargeSlope, BreakpointBin, BreakpointAtCap, Error )
    ! Build sorted piecewise-affine lepton-charge constraint Q(lambda) for one family
    ! indexed by FamBins(1:nFamBins) with zero vector-subscript temporaries.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nFamBins, FamBins(nFamBins)
    REAL(DP), INTENT(in)  :: ChargeSign(:), NumberWeights(:), NumberFactor(:)
    REAL(DP), INTENT(in)  :: DnuProposal(:), NativeNumberChange(:), Chi(:), TargetValues(:)
    REAL(DP), INTENT(in)  :: BinNumberWeight(:), ProposalDeparture(:), TimeStep, DnuMax
    LOGICAL,  INTENT(in)  :: UseMaterialResponse
    REAL(DP), INTENT(in)  :: MaterialResponse, MaterialChange
    REAL(DP), INTENT(out) :: Breakpoint(2*nFamBins+1), ChargeValue(2*nFamBins+1), ChargeSlope(2*nFamBins+2)
    INTEGER,  INTENT(out) :: BreakpointBin(2*nFamBins+1)
    LOGICAL,  INTENT(out) :: BreakpointAtCap(2*nFamBins+1)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: nBreaks, iLoc, iES, iBreak, RefBreak
    REAL(DP) :: PopDir(nMaxStackBins), ActiveSlope(nMaxStackBins), PopBefore, PopAfter, PopChg, PopDep
    REAL(DP) :: ChgTerm, LossSlope, MinAbs, MatResp, ChgW, MatW

    Error   = 1
    nBreaks = 2 * nFamBins + 1
    IF ( nFamBins < 1 .OR. nFamBins > nMaxStackBins .OR. .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    DO iLoc = 1, nFamBins
      iES = FamBins(iLoc)
      IF ( ABS( ChargeSign(iES) ) /= One .OR. NumberWeights(iES) <= Zero .OR. NumberFactor(iES) <= Zero ) RETURN
      IF ( BinNumberWeight(iES) < Zero .OR. DnuProposal(iES) < Zero .OR. Chi(iES) < Zero ) RETURN
    END DO

    MatResp = Zero
    ChgW    = One
    MatW    = Zero
    IF ( UseMaterialResponse ) THEN
      IF ( MaterialResponse < Zero ) RETURN
      MatResp = MaterialResponse
      ChgW    = One / ( One + MatResp )
      MatW    = MatResp / ( One + MatResp )
    END IF

    Error = 3
    DO iLoc = 1, nFamBins
      iES = FamBins(iLoc)
      IF ( BinNumberWeight(iES) == Zero ) THEN
        PopDir(iLoc)                     = Zero
        Breakpoint(2*iLoc-1:2*iLoc)      = Zero
        BreakpointBin(2*iLoc-1:2*iLoc)   = 0
        BreakpointAtCap(2*iLoc-1:2*iLoc) = .FALSE.
        CYCLE
      END IF
      PopDir(iLoc) = ChargeSign(iES) * ( BinNumberWeight(iES) / NumberWeights(iES) ) / NumberFactor(iES)
      IF ( .NOT. IsFiniteDP( PopDir(iLoc) ) .OR. PopDir(iLoc) == Zero ) RETURN
      Breakpoint(2*iLoc-1)             = -DnuProposal(iES) / PopDir(iLoc)
      Breakpoint(2*iLoc)               = ( DnuMax - DnuProposal(iES) ) / PopDir(iLoc)
      BreakpointBin(2*iLoc-1:2*iLoc)   = iLoc
      BreakpointAtCap(2*iLoc-1)        = .FALSE.
      BreakpointAtCap(2*iLoc)          = .TRUE.
    END DO
    Breakpoint(nBreaks)      = Zero
    BreakpointBin(nBreaks)   = 0
    BreakpointAtCap(nBreaks) = .FALSE.
    DO iBreak = 1, nBreaks
      IF ( .NOT. IsFiniteDP( Breakpoint(iBreak) ) ) RETURN
    END DO

    CALL SortBreakpoints( nBreaks, Breakpoint, BreakpointBin, BreakpointAtCap )

    ActiveSlope(1:nFamBins) = Zero
    DO iLoc = 1, nFamBins
      iES = FamBins(iLoc)
      IF ( ChargeSign(iES) < Zero ) ActiveSlope(iLoc) = BinNumberWeight(iES)
    END DO
    ChargeSlope(1) = SUM( ActiveSlope(1:nFamBins) )
    DO iBreak = 1, nBreaks
      iLoc = BreakpointBin(iBreak)
      IF ( iLoc == 0 ) THEN
        ChargeSlope(iBreak+1) = ChargeSlope(iBreak)
        CYCLE
      END IF
      iES      = FamBins(iLoc)
      LossSlope = TimeStep * Chi(iES) * ( BinNumberWeight(iES) / NumberFactor(iES) )
      IF ( MatResp > Zero ) LossSlope = ChgW * LossSlope
      IF ( BreakpointAtCap(iBreak) ) THEN
        ActiveSlope(iLoc) = BinNumberWeight(iES) + MERGE( LossSlope, Zero, ChargeSign(iES) < Zero )
      ELSE
        ActiveSlope(iLoc) = MERGE( BinNumberWeight(iES) + LossSlope, Zero, ChargeSign(iES) > Zero )
      END IF
      ChargeSlope(iBreak+1) = SUM( ActiveSlope(1:nFamBins) )
    END DO

    RefBreak = 1
    MinAbs   = ABS( Breakpoint(1) )
    DO iBreak = 2, nBreaks
      IF ( ABS( Breakpoint(iBreak) ) < MinAbs ) THEN
        MinAbs   = ABS( Breakpoint(iBreak) )
        RefBreak = iBreak
      END IF
    END DO

    ChargeValue(RefBreak) = Zero
    DO iLoc = 1, nFamBins
      iES      = FamBins(iLoc)
      PopChg    = MAX( -DnuProposal(iES), PopDir(iLoc) * Breakpoint(RefBreak) )
      PopBefore = DnuProposal(iES) + PopChg
      PopAfter  = MIN( DnuMax, PopBefore )
      PopDep    = PopAfter - TargetValues(iES)
      IF ( PopBefore > Zero .AND. PopBefore < DnuMax ) PopDep = ProposalDeparture(iES) + PopChg
      IF ( MatResp > Zero ) THEN
        ChgTerm = NativeNumberChange(iES) + NumberFactor(iES) * PopChg + ChgW * ( TimeStep * Chi(iES) * PopDep )
      ELSE
        ChgTerm = NativeNumberChange(iES) + NumberFactor(iES) * PopChg + TimeStep * Chi(iES) * PopDep
      END IF
      ChargeValue(RefBreak) = ChargeValue(RefBreak) + ChargeSign(iES) * NumberWeights(iES) * ChgTerm
    END DO
    IF ( MatResp > Zero ) ChargeValue(RefBreak) = ChargeValue(RefBreak) - MatW * MaterialChange

    DO iBreak = RefBreak + 1, nBreaks
      ChargeValue(iBreak) = ChargeValue(iBreak-1) + ChargeSlope(iBreak) * ( Breakpoint(iBreak) - Breakpoint(iBreak-1) )
    END DO
    DO iBreak = RefBreak - 1, 1, -1
      ChargeValue(iBreak) = ChargeValue(iBreak+1) - ChargeSlope(iBreak+1) * ( Breakpoint(iBreak+1) - Breakpoint(iBreak) )
    END DO

    DO iBreak = 1, nBreaks
      IF ( .NOT. IsFiniteDP( ChargeValue(iBreak) ) ) RETURN
    END DO
    DO iBreak = 1, nBreaks + 1
      IF ( .NOT. IsFiniteDP( ChargeSlope(iBreak) ) .OR. ChargeSlope(iBreak) < Zero ) RETURN
    END DO
    Error = 0
  END SUBROUTINE BuildLeptonChargePath


  SUBROUTINE SortBreakpoints( nBreaks, Breakpoint, BreakpointBin, BreakpointAtCap )
    ! In-place device-safe heapsort of Breakpoint(1:nBreaks) with parallel tags.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nBreaks
    REAL(DP), INTENT(inout) :: Breakpoint(nBreaks)
    INTEGER,  INTENT(inout) :: BreakpointBin(nBreaks)
    LOGICAL,  INTENT(inout) :: BreakpointAtCap(nBreaks)

    INTEGER  :: iStart, iEnd, Parent, Child, SwapBin, PBin
    REAL(DP) :: SwapVal, PVal
    LOGICAL  :: SwapCap, PCap

    DO iStart = nBreaks / 2, 1, -1
      Parent = iStart
      PVal   = Breakpoint(Parent)
      PBin   = BreakpointBin(Parent)
      PCap   = BreakpointAtCap(Parent)
      DO WHILE ( 2 * Parent <= nBreaks )
        Child = 2 * Parent
        IF ( Child < nBreaks ) THEN
          IF ( Breakpoint(Child) < Breakpoint(Child+1) ) Child = Child + 1
        END IF
        IF ( PVal >= Breakpoint(Child) ) EXIT
        Breakpoint(Parent)      = Breakpoint(Child)
        BreakpointBin(Parent)   = BreakpointBin(Child)
        BreakpointAtCap(Parent) = BreakpointAtCap(Child)
        Parent = Child
      END DO
      Breakpoint(Parent)      = PVal
      BreakpointBin(Parent)   = PBin
      BreakpointAtCap(Parent) = PCap
    END DO

    DO iEnd = nBreaks, 2, -1
      SwapVal                 = Breakpoint(1)
      SwapBin                 = BreakpointBin(1)
      SwapCap                 = BreakpointAtCap(1)
      Breakpoint(1)           = Breakpoint(iEnd)
      BreakpointBin(1)        = BreakpointBin(iEnd)
      BreakpointAtCap(1)      = BreakpointAtCap(iEnd)
      Breakpoint(iEnd)        = SwapVal
      BreakpointBin(iEnd)     = SwapBin
      BreakpointAtCap(iEnd)   = SwapCap
      Parent = 1
      PVal   = Breakpoint(1)
      PBin   = BreakpointBin(1)
      PCap   = BreakpointAtCap(1)
      DO WHILE ( 2 * Parent <= iEnd - 1 )
        Child = 2 * Parent
        IF ( Child < iEnd - 1 ) THEN
          IF ( Breakpoint(Child) < Breakpoint(Child+1) ) Child = Child + 1
        END IF
        IF ( PVal >= Breakpoint(Child) ) EXIT
        Breakpoint(Parent)      = Breakpoint(Child)
        BreakpointBin(Parent)   = BreakpointBin(Child)
        BreakpointAtCap(Parent) = BreakpointAtCap(Child)
        Parent = Child
      END DO
      Breakpoint(Parent)      = PVal
      BreakpointBin(Parent)   = PBin
      BreakpointAtCap(Parent) = PCap
    END DO
  END SUBROUTINE SortBreakpoints


  SUBROUTINE InvertLeptonChargePath &
    ( nBreaks, Breakpoint, ChargeValue, ChargeSlope, RequestedCharge, Increasing, &
      ChargeParameter, InverseSlope, Piece, Error )
    ! Algebraic inversion of monotone piecewise-affine charge path Q(lambda).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nBreaks
    REAL(DP), INTENT(in)  :: Breakpoint(nBreaks), ChargeValue(nBreaks), ChargeSlope(nBreaks+1), RequestedCharge
    LOGICAL,  INTENT(in)  :: Increasing
    REAL(DP), INTENT(out) :: ChargeParameter, InverseSlope
    INTEGER,  INTENT(out) :: Piece, Error

    INTEGER :: Lo, Hi, Mid, RefBreak

    Error           = 1
    Piece           = 0
    ChargeParameter = Zero
    InverseSlope    = Zero
    IF ( nBreaks < 1 ) RETURN

    Lo = 0
    Hi = nBreaks + 1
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
    IF ( Piece > 0 .AND. Piece < nBreaks ) THEN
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


  SUBROUTINE CorrectSpeciesNumberMoments &
    ( iX, nE_G, nSpecies, Enabled, TimeStep, DnuMax, &
      nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasPair, GroupHasFlavor, &
      HasAnyPair, HasAnyFlavScat, &
      NumberWeights, NumberFactor, NumberLoss, DnuProposal, NativeNumberChange, ProposalDeparture, &
      PopulationCorrection, Error )
    ! Bounded species-resolved 2x2 / EmAb-free quadratic number-moment correction.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies, nGroups
    INTEGER,  INTENT(in)    :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER,  INTENT(in)    :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    LOGICAL,  INTENT(in)    :: GroupHasPair(nMaxSpecies), GroupHasFlavor(nMaxSpecies)
    LOGICAL,  INTENT(in)    :: HasAnyPair, HasAnyFlavScat
    REAL(DP), INTENT(in)    :: TimeStep, DnuMax
    REAL(DP), INTENT(in)    :: NumberWeights(:), NumberFactor(:), NumberLoss(:)
    REAL(DP), INTENT(in)    :: DnuProposal(:), NativeNumberChange(:), ProposalDeparture(:)
    REAL(DP), INTENT(inout) :: PopulationCorrection(:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: iGrp, iLoc, iES, iS, iPart, iChiral, iFamily, iSpSlot
    INTEGER  :: nS, iFirst, iLast, iE1, iE2, iS1, iS2, iA, iB, SpIdx(2), LocSlot
    LOGICAL  :: StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, HasFamPair, StB
    REAL(DP) :: RelWeight(nMaxSpecies), NumConst, NumLin, NumQuad
    REAL(DP) :: StepSign, MaxChg, BoundDist, RootFrac, NextConstr
    REAL(DP) :: Gain, Loss, Curr, LinCurr, QuadCurr, PopA, PopB, VacA, VacB, ChgA, ChgB
    REAL(DP) :: TB, VB, DepB, ConstV, LinV, QuadV, UpdDens
    REAL(DP) :: FamW(2), SpRes(2), NatSlope(2), EmAbSlope(2), PairSlope(2), FlavSlope(2)
    REAL(DP) :: BaseSlope(2), ColScale(2), BaseFrac(2), PairFrac(2), ScaledDet, SpStep(2)

    Error = 0
    nS    = nSpecies

    DO iGrp = 1, nGroups
      IF ( .NOT. GroupHasPair(iGrp) ) CYCLE
      StiffLoss = .FALSE.
      HasEmAb   = .FALSE.
      HasFlav   = GroupHasFlavor(iGrp)

      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          IF ( TimeStep * NumberLoss(iES) > One ) StiffLoss = .TRUE.
          IF ( Bal_Chi(iES,iX) > Zero ) HasEmAb = .TRUE.
        END DO
      END DO
      IF ( .NOT. StiffLoss ) CYCLE

      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          Bal_DensBefore(iES,iX) = DnuProposal(iES) + PopulationCorrection(iES)
          Bal_CapPop(iES,iX)     = MIN( DnuMax, Bal_DensBefore(iES,iX) )
          Bal_CapDep(iES,iX)     = ProposalDeparture(iES) + PopulationCorrection(iES)
          IF ( Bal_DensBefore(iES,iX) <= Zero )   Bal_CapDep(iES,iX) = -Bal_Target(iES,iX)
          IF ( Bal_DensBefore(iES,iX) >= DnuMax ) Bal_CapDep(iES,iX) = DnuMax - Bal_Target(iES,iX)
          Bal_InSterbenz(iES,iX) = InSterbenzInterval( Bal_CapPop(iES,iX), Bal_Target(iES,iX) )
        END DO
      END DO

      IF ( HasEmAb .OR. HasFlav ) THEN
        DO iFamily = 1, nS / 2
          SpIdx(1) = 2 * iFamily - 1
          SpIdx(2) = 2 * iFamily
          StiffFam = .FALSE.
          FamW     = Zero
          DO iSpSlot = 1, 2
            IF ( SpeciesGroup(SpIdx(iSpSlot)) /= iGrp ) CYCLE
            DO iES = (SpIdx(iSpSlot) - 1) * nE_G + 1, SpIdx(iSpSlot) * nE_G
              IF ( TimeStep * NumberLoss(iES) > One ) StiffFam = .TRUE.
              Bal_Dir(iES,iX) = Zero
              IF ( Bal_DensBefore(iES,iX) > Zero .AND. Bal_DensBefore(iES,iX) < DnuMax ) &
                Bal_Dir(iES,iX) = Bal_DensBefore(iES,iX) * ( DnuMax - Bal_DensBefore(iES,iX) )
              FamW(iSpSlot) = FamW(iSpSlot) + NumberWeights(iES) * NumberFactor(iES) * Bal_Dir(iES,iX)
            END DO
          END DO
          IF ( .NOT. StiffFam .OR. ALL( FamW <= Zero ) ) CYCLE

          SpRes     = Zero
          NatSlope  = Zero
          EmAbSlope = Zero
          PairSlope = Zero
          FlavSlope = Zero
          DO iSpSlot = 1, 2
            IF ( SpeciesGroup(SpIdx(iSpSlot)) /= iGrp ) CYCLE
            DO iES = (SpIdx(iSpSlot) - 1) * nE_G + 1, SpIdx(iSpSlot) * nE_G
              IF ( FamW(iSpSlot) > Zero ) THEN
                Bal_Dir(iES,iX) = Bal_Dir(iES,iX) / FamW(iSpSlot)
              ELSE
                Bal_Dir(iES,iX) = Zero
              END IF
              SpRes(iSpSlot) = SpRes(iSpSlot) + NumberWeights(iES) * ( NativeNumberChange(iES) &
                + NumberFactor(iES) * PopulationCorrection(iES) + TimeStep * Bal_Chi(iES,iX) * Bal_CapDep(iES,iX) )
              NatSlope(iSpSlot)  = NatSlope(iSpSlot)  + NumberWeights(iES) * NumberFactor(iES) * Bal_Dir(iES,iX)
              EmAbSlope(iSpSlot) = EmAbSlope(iSpSlot) + NumberWeights(iES) * TimeStep * Bal_Chi(iES,iX) * Bal_Dir(iES,iX)
            END DO
          END DO

          HasFamPair = .FALSE.
          IF ( SpeciesGroup(SpIdx(1)) == iGrp .AND. HasAnyPair ) THEN
            iS1        = SpIdx(1)
            iS2        = SpIdx(2)
            HasFamPair = .TRUE.
            DO iE2 = 1, nE_G
              iB   = (iS2 - 1) * nE_G + iE2
              PopB = Bal_CapPop(iB,iX)
              VacB = One - PopB
              TB   = Bal_Target(iB,iX)
              VB   = Bal_Vac(iB,iX)
              DepB = Bal_CapDep(iB,iX)
              StB  = Bal_InSterbenz(iB,iX)
              DO iE1 = 1, nE_G
                iA   = (iS1 - 1) * nE_G + iE1
                PopA = Bal_CapPop(iA,iX)
                VacA = One - PopA
                Gain = Bal_TotPairGain(iE1,iE2,iFamily,iX)
                Loss = Bal_TotPairLoss(iE1,iE2,iFamily,iX)
                Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iX) .AND. StB, Gain, Loss, &
                  Bal_Target(iA,iX), TB, Bal_Vac(iA,iX), VB, PopA, PopB, VacA, VacB, &
                  Bal_CapDep(iA,iX), DepB )
                SpRes(1)     = SpRes(1)     - TimeStep * Curr
                SpRes(2)     = SpRes(2)     - TimeStep * Curr
                PairSlope(1) = PairSlope(1) + TimeStep * ( Gain * VacB + Loss * PopB ) * Bal_Dir(iA,iX)
                PairSlope(2) = PairSlope(2) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iX)
              END DO
            END DO
          END IF

          IF ( Enabled(iProc_IMD) .AND. iFamily <= 2 ) THEN
            DO iChiral = 1, 2
              iS1 = iChiral
              iS2 = 5 - iChiral
              IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
              HasFamPair = .TRUE.
              LocSlot    = MERGE( iChiral, 3 - iChiral, iFamily == 1 )
              DO iE2 = 1, nE_G
                iB   = (iS2 - 1) * nE_G + iE2
                PopB = Bal_CapPop(iB,iX)
                VacB = One - PopB
                TB   = Bal_Target(iB,iX)
                VB   = Bal_Vac(iB,iX)
                DepB = Bal_CapDep(iB,iX)
                StB  = Bal_InSterbenz(iB,iX)
                DO iE1 = 1, nE_G
                  iA   = (iS1 - 1) * nE_G + iE1
                  PopA = Bal_CapPop(iA,iX)
                  VacA = One - PopA
                  Gain = Bal_FlavGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                  Loss = Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                  Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iX) .AND. StB, Gain, Loss, &
                    Bal_Target(iA,iX), TB, Bal_Vac(iA,iX), VB, PopA, PopB, VacA, VacB, &
                    Bal_CapDep(iA,iX), DepB )
                  SpRes(LocSlot) = SpRes(LocSlot) - TimeStep * Curr
                  IF ( iFamily == 1 ) THEN
                    FlavSlope(LocSlot) = FlavSlope(LocSlot) + TimeStep * ( Gain * VacB + Loss * PopB ) * Bal_Dir(iA,iX)
                  ELSE
                    FlavSlope(LocSlot) = FlavSlope(LocSlot) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iX)
                  END IF
                END DO
              END DO
            END DO
          END IF
          IF ( .NOT. HasFamPair ) CYCLE

          IF ( iFamily <= 2 .AND. HasAnyFlavScat ) THEN
            DO iChiral = 1, 2
              iS1 = iChiral
              iS2 = iChiral + 2
              IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
              DO iE2 = 1, nE_G
                iB   = (iS2 - 1) * nE_G + iE2
                PopB = Bal_CapPop(iB,iX)
                VacB = One - PopB
                TB   = Bal_Target(iB,iX)
                VB   = Bal_Vac(iB,iX)
                DepB = Bal_CapDep(iB,iX)
                StB  = Bal_InSterbenz(iB,iX)
                DO iE1 = 1, nE_G
                  iA   = (iS1 - 1) * nE_G + iE1
                  PopA = Bal_CapPop(iA,iX)
                  VacA = One - PopA
                  Gain = Bal_TotFlavScatGain(iE1,iE2,iChiral,iX)
                  Loss = Bal_TotFlavScatLoss(iE1,iE2,iChiral,iX)
                  Curr = ComputeReactionCurrent( .FALSE., Bal_InSterbenz(iA,iX) .AND. StB, Gain, Loss, &
                    Bal_Target(iA,iX), TB, Bal_Vac(iA,iX), VB, PopA, PopB, VacA, VacB, &
                    Bal_CapDep(iA,iX), DepB )
                  IF ( iFamily == 1 ) THEN
                    SpRes(iChiral)     = SpRes(iChiral)     - TimeStep * Curr
                    FlavSlope(iChiral) = FlavSlope(iChiral) + TimeStep * ( Gain * PopB + Loss * VacB ) * Bal_Dir(iA,iX)
                  ELSE
                    SpRes(iChiral)     = SpRes(iChiral)     + TimeStep * Curr
                    FlavSlope(iChiral) = FlavSlope(iChiral) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iX)
                  END IF
                END DO
              END DO
            END DO
          END IF

          DO iSpSlot = 1, 2
            IF ( FamW(iSpSlot) <= Zero ) THEN
              BaseSlope(iSpSlot) = One
              PairSlope(iSpSlot) = Zero
              SpRes(iSpSlot)     = Zero
            ELSE
              BaseSlope(iSpSlot) = NatSlope(iSpSlot) + EmAbSlope(iSpSlot) + FlavSlope(iSpSlot)
            END IF
          END DO

          ColScale = BaseSlope + PairSlope
          Error    = 2
          IF ( .NOT. ALL( IsFiniteDP( ColScale ) ) .OR. ANY( ColScale <= Zero ) &
               .OR. .NOT. ALL( IsFiniteDP( SpRes ) ) ) RETURN
          BaseFrac  = BaseSlope / ColScale
          PairFrac  = PairSlope / ColScale
          ScaledDet = BaseFrac(1) * BaseFrac(2) + BaseFrac(1) * PairFrac(2) + BaseFrac(2) * PairFrac(1)
          IF ( .NOT. IsFiniteDP( ScaledDet ) .OR. ScaledDet <= Zero ) RETURN
          SpStep(1) = ( ( -SpRes(1) + PairFrac(2) * SpRes(2) ) / ScaledDet ) / ColScale(1)
          SpStep(2) = ( ( -SpRes(2) + PairFrac(1) * SpRes(1) ) / ScaledDet ) / ColScale(2)
          IF ( .NOT. ALL( IsFiniteDP( SpStep ) ) ) RETURN

          DO iSpSlot = 1, 2
            IF ( FamW(iSpSlot) <= Zero .OR. SpStep(iSpSlot) == Zero ) CYCLE
            StepSign = MERGE( -One, One, SpStep(iSpSlot) < Zero )
            MaxChg   = ABS( SpStep(iSpSlot) )
            iFirst   = (SpIdx(iSpSlot) - 1) * nE_G + 1
            iLast    = SpIdx(iSpSlot) * nE_G
            DO iES = iFirst, iLast
              IF ( Bal_Dir(iES,iX) > Zero ) THEN
                BoundDist = MERGE( Bal_DensBefore(iES,iX), DnuMax - Bal_DensBefore(iES,iX), StepSign < Zero )
                IF ( BoundDist / HUGE( One ) <= Bal_Dir(iES,iX) ) &
                  MaxChg = MIN( MaxChg, BoundDist / Bal_Dir(iES,iX) )
              END IF
            END DO
            IF ( MaxChg == Zero ) CYCLE
            SpStep(iSpSlot) = StepSign * MaxChg
            DO iES = iFirst, iLast
              IF ( Bal_Dir(iES,iX) > Zero ) THEN
                Bal_DensChg(iES,iX) = SpStep(iSpSlot) * Bal_Dir(iES,iX)
                UpdDens                 = Bal_DensBefore(iES,iX) + Bal_DensChg(iES,iX)
                IF ( UpdDens <= Zero )   Bal_DensChg(iES,iX) = -Bal_DensBefore(iES,iX)
                IF ( UpdDens >= DnuMax ) Bal_DensChg(iES,iX) = DnuMax - Bal_DensBefore(iES,iX)
                PopulationCorrection(iES) = PopulationCorrection(iES) + Bal_DensChg(iES,iX)
              END IF
            END DO
          END DO
          Error = 0
        END DO
        CYCLE
      END IF

      ! EmAb-free, flavor-isolated group: charge-neutral bounded quadratic.
      RelWeight = Zero
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          Bal_Dir(iES,iX) = Zero
          IF ( Bal_DensBefore(iES,iX) > Zero .AND. Bal_DensBefore(iES,iX) < DnuMax ) &
            Bal_Dir(iES,iX) = Bal_DensBefore(iES,iX) * ( DnuMax - Bal_DensBefore(iES,iX) )
          RelWeight(iS) = RelWeight(iS) + NumberWeights(iES) * NumberFactor(iES) * Bal_Dir(iES,iX)
        END DO
      END DO

      HaveDir = .FALSE.
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS    = GroupSpecies(iLoc, iGrp)
        iPart = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          IF ( RelWeight(iS) > Zero .AND. RelWeight(iPart) > Zero ) THEN
            Bal_Dir(iES,iX) = Bal_Dir(iES,iX) / RelWeight(iS)
          ELSE
            Bal_Dir(iES,iX) = Zero
          END IF
          IF ( Bal_Dir(iES,iX) > Zero ) HaveDir = .TRUE.
        END DO
      END DO
      IF ( .NOT. HaveDir ) CYCLE

      NumConst = Zero
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          NumConst = NumConst + NumberWeights(iES) * ( NativeNumberChange(iES) &
            + NumberFactor(iES) * PopulationCorrection(iES) + TimeStep * Bal_Chi(iES,iX) * Bal_CapDep(iES,iX) )
        END DO
      END DO

      DO iFamily = 1, nS / 2
        iS1 = 2 * iFamily - 1
        iS2 = 2 * iFamily
        IF ( SpeciesGroup(iS1) /= iGrp .OR. .NOT. HasAnyPair ) CYCLE
        DO iE2 = 1, nE_G
          iB   = (iS2 - 1) * nE_G + iE2
          PopB = Bal_CapPop(iB,iX)
          VacB = One - PopB
          TB   = Bal_Target(iB,iX)
          VB   = Bal_Vac(iB,iX)
          DepB = Bal_CapDep(iB,iX)
          StB  = Bal_InSterbenz(iB,iX)
          DO iE1 = 1, nE_G
            iA   = (iS1 - 1) * nE_G + iE1
            PopA = Bal_CapPop(iA,iX)
            VacA = One - PopA
            Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iX) .AND. StB, &
              Bal_TotPairGain(iE1,iE2,iFamily,iX), Bal_TotPairLoss(iE1,iE2,iFamily,iX), &
              Bal_Target(iA,iX), TB, Bal_Vac(iA,iX), VB, PopA, PopB, VacA, VacB, &
              Bal_CapDep(iA,iX), DepB )
            NumConst = NumConst - Two * TimeStep * Curr
          END DO
        END DO
      END DO
      IF ( NumConst == Zero ) CYCLE

      StepSign = MERGE( -One, One, NumConst > Zero )
      MaxChg   = HUGE( One )
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          IF ( Bal_Dir(iES,iX) > Zero ) THEN
            BoundDist = MERGE( Bal_DensBefore(iES,iX), DnuMax - Bal_DensBefore(iES,iX), StepSign < Zero )
            IF ( BoundDist / HUGE( One ) <= Bal_Dir(iES,iX) ) &
              MaxChg = MIN( MaxChg, BoundDist / Bal_Dir(iES,iX) )
          END IF
        END DO
      END DO
      IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) CYCLE

      NumLin = Zero
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          Bal_DensChg(iES,iX) = StepSign * MaxChg * Bal_Dir(iES,iX)
          NumLin = NumLin + NumberWeights(iES) * ( NumberFactor(iES) + TimeStep * Bal_Chi(iES,iX) ) &
            * Bal_DensChg(iES,iX)
        END DO
      END DO

      NumQuad = Zero
      DO iFamily = 1, nS / 2
        iS1 = 2 * iFamily - 1
        iS2 = 2 * iFamily
        IF ( SpeciesGroup(iS1) /= iGrp .OR. .NOT. HasAnyPair ) CYCLE
        DO iE2 = 1, nE_G
          iB   = (iS2 - 1) * nE_G + iE2
          PopB = Bal_CapPop(iB,iX)
          VacB = One - PopB
          ChgB = Bal_DensChg(iB,iX)
          DO iE1 = 1, nE_G
            iA       = (iS1 - 1) * nE_G + iE1
            PopA     = Bal_CapPop(iA,iX)
            VacA     = One - PopA
            ChgA     = Bal_DensChg(iA,iX)
            Gain     = Bal_TotPairGain(iE1,iE2,iFamily,iX)
            Loss     = Bal_TotPairLoss(iE1,iE2,iFamily,iX)
            LinCurr  = -( Gain * VacB + Loss * PopB ) * ChgA - ( Gain * VacA + Loss * PopA ) * ChgB
            QuadCurr = ( Gain - Loss ) * ChgA * ChgB
            NumLin   = NumLin  - Two * TimeStep * LinCurr
            NumQuad  = NumQuad - Two * TimeStep * QuadCurr
          END DO
        END DO
      END DO

      ConstV = StepSign * NumConst
      LinV   = StepSign * NumLin
      QuadV  = StepSign * NumQuad
      Error  = 2
      IF ( .NOT. IsFiniteDP( ConstV ) .OR. .NOT. IsFiniteDP( LinV ) .OR. .NOT. IsFiniteDP( QuadV ) ) RETURN
      IF ( ConstV > Zero .OR. LinV <= Zero ) RETURN

      NextConstr = ConstV + LinV + QuadV
      RootFrac   = One
      IF ( NextConstr > Zero ) THEN
        CALL SolveMonotoneChargeQuadratic( ConstV, LinV, QuadV, RootFrac, Error )
        IF ( Error /= 0 ) RETURN
      END IF
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          Bal_DensChg(iES,iX) = RootFrac * Bal_DensChg(iES,iX)
          IF ( Bal_Dir(iES,iX) > Zero ) THEN
            UpdDens = Bal_DensBefore(iES,iX) + Bal_DensChg(iES,iX)
            IF ( UpdDens <= Zero )   Bal_DensChg(iES,iX) = -Bal_DensBefore(iES,iX)
            IF ( UpdDens >= DnuMax ) Bal_DensChg(iES,iX) = DnuMax - Bal_DensBefore(iES,iX)
          END IF
          PopulationCorrection(iES) = PopulationCorrection(iES) + Bal_DensChg(iES,iX)
        END DO
      END DO
      Error = 0
    END DO
  END SUBROUTINE CorrectSpeciesNumberMoments


  SUBROUTINE CorrectSharedLeptonExchange &
    ( iX, nE_G, nSpecies, Enabled, TimeStep, DnuMax, &
      nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasFlavor, &
      PreserveIMDProd, HasAnyFlavScat, &
      NumberWeights, NumberFactor, NumberResidual, DnuProposal, NativeNumberChange, ProposalDeparture, &
      MuonResponse, MuonChange, PopulationCorrection, FamilyChange, Error, ReasonCode )
    ! Enforce frozen family lepton-charge balance across all reaction groups and
    ! uncoupled EmAb-only bins via piecewise-affine/quadratic algebraic inversion.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, nE_G, nSpecies, nGroups
    INTEGER,  INTENT(in)  :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER,  INTENT(in)  :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), GroupHasFlavor(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: TimeStep, DnuMax
    REAL(DP), INTENT(in)  :: NumberWeights(:), NumberFactor(:), NumberResidual(:)
    REAL(DP), INTENT(in)  :: DnuProposal(:), NativeNumberChange(:), ProposalDeparture(:)
    REAL(DP), INTENT(in)  :: MuonResponse(2), MuonChange
    REAL(DP), INTENT(out) :: PopulationCorrection(:), FamilyChange(3)
    INTEGER,  INTENT(out) :: Error, ReasonCode

    INTEGER  :: nES, iGrp, iLoc, iS, iES, iFamily, iFlav, iChiral, iE1, iE2, nBreaks, Piece
    INTEGER  :: FamCnt(nTotalFamilies), SingleBreakBin(3), SingleFamBin(1)
    INTEGER  :: nB1, nB2, i1, i2, s1, s2, nCandBrk, nFinBrk, iLo, iHi, iMid
    LOGICAL  :: HasFlav, FoundRoot, FlavOvfl, SingleBreakCap(3), Have1, Have2, Pick1, UseMatResp
    REAL(DP) :: TotMuonResp, MuonChgFac, FlavSrcW, MuonSrcW
    REAL(DP) :: MuonSrcRef, MuonSrcNext, MuonDiffStep, MuonCorr, MuonPropChg
    REAL(DP) :: CompSrc(3), Defect(3), ChgParam(3), GrpRes, GrpPopMeas, PopFrac
    REAL(DP) :: InvSlope, FlavBound, ExchLo, ExchHi, BndTerm, Lambda(2), LambdaSlope(2), RefLambda(2)
    REAL(DP) :: CurExch, CurVal, NextCur, ExchDir, BrkExch, LinCur, QuadCur, NextConstr, EndExch
    REAL(DP) :: Val1, Val2, MidExch, MidCur, MuonSrcMid, MidConstr
    REAL(DP) :: UnbRef, UnbNext, RootFrac, NextExch, ExchW, ConstV, LinV, QuadV, SelExch, BefVal
    REAL(DP) :: SingleBreak(3), SingleVal(3), SingleSlope(4), SingleDep

    Error      = 1
    ReasonCode = iReason_LeptonInvert
    IF ( ANY( MuonResponse < Zero ) .OR. .NOT. ALL( IsFiniteDP( MuonResponse ) ) ) RETURN

    nES = nE_G * nSpecies
    IF ( Bal_nES /= nES ) RETURN

    TotMuonResp          = MuonResponse(1) + MuonResponse(2)
    MuonChgFac           = One + MuonResponse(1)
    FlavSrcW             = MuonChgFac      / ( One + TotMuonResp )
    MuonSrcW             = MuonResponse(2) / ( One + TotMuonResp )
    PopulationCorrection = Zero
    FamilyChange         = Zero

    ! 1. Coupled species groups
    DO iGrp = 1, nGroups
      FamCnt = 0
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        iFamily = ( iS + 1 ) / 2
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          FamCnt(iFamily)                     = FamCnt(iFamily) + 1
          Bal_FamBin(FamCnt(iFamily),iFamily,iX)= iES
          Bal_CapPop(iES,iX)         = MIN( DnuMax, DnuProposal(iES) )
          Bal_CapDep(iES,iX)         = ProposalDeparture(iES)
          IF ( DnuProposal(iES) >= DnuMax ) Bal_CapDep(iES,iX) = DnuMax - Bal_Target(iES,iX)
          IF ( DnuProposal(iES) == Zero )   Bal_CapDep(iES,iX) = -Bal_Target(iES,iX)
        END DO
      END DO

      IF ( ANY( MuonResponse > Zero ) .AND. FamCnt(2) > 0 ) THEN
        Error = 2
        IF ( FamCnt(2) /= 2 * nE_G ) RETURN
      END IF

      CALL ComputeSharedFamilySources &
        ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, GroupHasFlavor(iGrp), &
          PreserveIMDProd, HasAnyFlavScat, NumberWeights, CompSrc )

      Defect     = -TimeStep * CompSrc
      GrpRes     = Zero
      GrpPopMeas = Zero
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        iFamily = ( iS + 1 ) / 2
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          Defect(iFamily) = Defect(iFamily) + Bal_ChargeSign(iES) * NumberWeights(iES) * NativeNumberChange(iES)
          GrpRes     = GrpRes     + NumberWeights(iES) * ABS( NumberResidual(iES) )
          GrpPopMeas = GrpPopMeas + NumberWeights(iES) * NumberFactor(iES) * Bal_CapPop(iES,iX)
        END DO
      END DO

      IF ( ALL( Defect == Zero ) .AND. .NOT. ANY( MuonResponse > Zero ) ) THEN
        FamilyChange = FamilyChange + TimeStep * CompSrc
        CYCLE
      END IF

      GrpRes = MAX( GrpRes, MAXVAL( ABS( Defect ) ) )
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          PopFrac = Zero
          IF ( GrpPopMeas > Zero ) THEN
            PopFrac = NumberWeights(iES) * NumberFactor(iES) * Bal_CapPop(iES,iX) / GrpPopMeas
          END IF
          Bal_BinNumW(iES,iX) = NumberWeights(iES) * NumberFactor(iES) &
            * Bal_Occ(iES,iX) * ( One - Bal_Occ(iES,iX) ) + GrpRes * PopFrac
          Bal_BinDir(iES,iX)  = Bal_ChargeSign(iES) &
            * ( Bal_BinNumW(iES,iX) / NumberWeights(iES) ) / NumberFactor(iES)
        END DO
      END DO

      DO iFamily = 1, nTotalFamilies
        iLoc = FamCnt(iFamily)
        IF ( iLoc == 0 ) CYCLE
        UseMatResp = ( iFamily == 2 .AND. MuonResponse(1) > Zero )
        CALL BuildLeptonChargePath &
          ( iLoc, Bal_FamBin(1:iLoc,iFamily,iX), Bal_ChargeSign, NumberWeights, NumberFactor, &
            DnuProposal, NativeNumberChange, Bal_Chi(:,iX), Bal_Target(:,iX), &
            Bal_BinNumW(:,iX), ProposalDeparture, TimeStep, DnuMax, &
            UseMatResp, MuonResponse(1), MuonChange, &
            Bal_Brk(1:2*iLoc+1,iFamily,iX), Bal_ChgVal(1:2*iLoc+1,iFamily,iX), &
            Bal_ChgSlope(1:2*iLoc+2,iFamily,iX), Bal_BrkBin(1:2*iLoc+1,iFamily,iX), &
            Bal_BrkCap(1:2*iLoc+1,iFamily,iX), Error )
        IF ( Error /= 0 ) THEN
          ReasonCode = iReason_LeptonInvert
          RETURN
        END IF
      END DO

      HasFlav   = GroupHasFlavor(iGrp)
      FlavBound = Zero
      FlavOvfl  = .FALSE.
      IF ( HasFlav ) THEN
        DO iFlav = 1, nFlavProcesses
          IF ( .NOT. Enabled(FlavorProcessIDOf(iFlav)) .OR. FlavOvfl ) CYCLE
          DO iChiral = 1, 2
            IF ( SpeciesGroup(iChiral) /= iGrp .OR. FlavOvfl ) CYCLE
            DO iE2 = 1, nE_G
              IF ( FlavOvfl ) EXIT
              DO iE1 = 1, nE_G
                BndTerm = MAX( Bal_FlavGain(iE1,iE2,iChiral,iFlav,iX), Bal_FlavLoss(iE1,iE2,iChiral,iFlav,iX) )
                IF ( TimeStep > One ) THEN
                  IF ( BndTerm > HUGE( One ) / TimeStep ) THEN
                    FlavBound = HUGE( One )
                    FlavOvfl  = .TRUE.
                    EXIT
                  END IF
                END IF
                BndTerm = TimeStep * BndTerm
                IF ( BndTerm > HUGE( One ) - FlavBound ) THEN
                  FlavBound = HUGE( One )
                  FlavOvfl  = .TRUE.
                  EXIT
                END IF
                FlavBound = FlavBound + BndTerm
              END DO
            END DO
          END DO
        END DO
      END IF

      ChgParam = Zero
      IF ( HasFlav ) THEN
        ReasonCode = iReason_FlavorInvert
        ExchLo = MERGE( -HUGE( One ), -FlavBound, MuonResponse(2) > Zero )
        ExchHi = MERGE(  HUGE( One ),  FlavBound, MuonResponse(2) > Zero )
        Error  = 2
        IF ( .NOT. IsFiniteDP( ExchLo ) .OR. .NOT. IsFiniteDP( ExchHi ) ) RETURN

        DO iFamily = 1, 2
          nBreaks = 2 * FamCnt(iFamily) + 1
          IF ( FamCnt(iFamily) == 0 ) RETURN
          IF ( Bal_ChgSlope(1,iFamily,iX) == Zero ) THEN
            IF ( iFamily == 1 ) ExchLo = MAX( ExchLo, Bal_ChgVal(1,iFamily,iX) )
            IF ( iFamily == 2 ) ExchHi = MIN( ExchHi, -MuonChgFac * Bal_ChgVal(1,iFamily,iX) )
          END IF
          IF ( Bal_ChgSlope(nBreaks+1,iFamily,iX) == Zero ) THEN
            IF ( iFamily == 1 ) ExchHi = MIN( ExchHi, Bal_ChgVal(nBreaks,iFamily,iX) )
            IF ( iFamily == 2 ) ExchLo = MAX( ExchLo, -MuonChgFac * Bal_ChgVal(nBreaks,iFamily,iX) )
          END IF
        END DO
        IF ( ExchLo > ExchHi ) RETURN

        CurExch = MAX( ExchLo, MIN( Zero, ExchHi ) )
        CALL InvertFlavorChargePaths &
          ( FamCnt, Bal_Brk(:,:,iX), Bal_ChgVal(:,:,iX), Bal_ChgSlope(:,:,iX), &
            MuonChgFac, CurExch, .TRUE., Lambda, LambdaSlope, Error )
        IF ( Error /= 0 ) RETURN
        CALL EvaluateFlavorPopulations &
          ( nES, FamCnt, Bal_FamBin(:,:,iX), DnuProposal, ProposalDeparture, &
            Bal_BinDir(:,iX), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iX), Bal_Target(:,iX), &
            TimeStep, DnuMax, Lambda, Bal_PopRef(:,iX), MuonResponse(2) > Zero, MuonSrcRef )
        CALL EvaluateFlavorCurrent &
          ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, HasAnyFlavScat, &
            DnuProposal, ProposalDeparture, DnuMax, Bal_PopRef(:,iX), Lambda, CurVal )

        IF ( MuonResponse(2) > Zero ) THEN
          ConstV = CurExch - FlavSrcW * TimeStep * CurVal - MuonSrcW * ( MuonSrcRef - MuonChange )
        ELSE
          ConstV = CurExch - TimeStep * CurVal
        END IF
        FoundRoot = ( ConstV == Zero )
        IF ( FoundRoot ) ChgParam(1:2) = Lambda
        ExchDir = MERGE( -One, One, ConstV > Zero )

        IF ( .NOT. FoundRoot ) THEN
          EndExch = MERGE( ExchLo, ExchHi, ExchDir < Zero )
          nB1     = 2 * FamCnt(1) + 1
          nB2     = 2 * FamCnt(2) + 1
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
          nCandBrk                  = 1
          Bal_FlavBreaks(1,iX)   = CurExch
          DO
            Have1 = .FALSE.
            DO WHILE ( i1 >= 1 .AND. i1 <= nB1 )
              Val1 = Bal_ChgVal(i1,1,iX)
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
              Val2 = -MuonChgFac * Bal_ChgVal(i2,2,iX)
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
              BrkExch = Val1
              i1      = i1 + s1
            ELSE
              BrkExch = Val2
              i2      = i2 + s2
            END IF
            IF ( ( ExchDir > Zero .AND. BrkExch > Bal_FlavBreaks(nCandBrk,iX) ) &
                 .OR. ( ExchDir < Zero .AND. BrkExch < Bal_FlavBreaks(nCandBrk,iX) ) ) THEN
              nCandBrk                      = nCandBrk + 1
              Bal_FlavBreaks(nCandBrk,iX) = BrkExch
            END IF
          END DO
          IF ( ( ExchDir > Zero .AND. EndExch > Bal_FlavBreaks(nCandBrk,iX) ) &
               .OR. ( ExchDir < Zero .AND. EndExch < Bal_FlavBreaks(nCandBrk,iX) ) ) THEN
            nCandBrk                      = nCandBrk + 1
            Bal_FlavBreaks(nCandBrk,iX) = EndExch
          END IF

          Error = 2
          IF ( nCandBrk < 2 ) RETURN

          ! Locate the unique bracketed piece [iLo, iHi] using fast-path piece 1
          ! followed by O(log nE_G) monotone binary search.
          iLo      = 1
          iHi      = 2
          NextExch = Bal_FlavBreaks(2,iX)
          CALL InvertFlavorChargePaths &
            ( FamCnt, Bal_Brk(:,:,iX), Bal_ChgVal(:,:,iX), Bal_ChgSlope(:,:,iX), &
              MuonChgFac, NextExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
          IF ( Error /= 0 ) RETURN
          CALL EvaluateFlavorPopulations &
            ( nES, FamCnt, Bal_FamBin(:,:,iX), DnuProposal, ProposalDeparture, &
              Bal_BinDir(:,iX), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iX), Bal_Target(:,iX), &
              TimeStep, DnuMax, Lambda, Bal_PopNext(:,iX), MuonResponse(2) > Zero, MuonSrcNext )
          CALL EvaluateFlavorCurrent &
            ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, HasAnyFlavScat, &
              DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iX), Lambda, NextCur )
          IF ( MuonResponse(2) > Zero ) THEN
            NextConstr = ExchDir * ( NextExch - FlavSrcW * TimeStep * NextCur - MuonSrcW * ( MuonSrcNext - MuonChange ) )
          ELSE
            NextConstr = ExchDir * ( NextExch - TimeStep * NextCur )
          END IF
          Error = 2
          IF ( .NOT. IsFiniteDP( NextConstr ) ) RETURN

          IF ( NextConstr < Zero ) THEN
            IF ( nCandBrk == 2 ) THEN
              FoundRoot = .FALSE.
            ELSE
              nFinBrk = nCandBrk
              IF ( ABS( Bal_FlavBreaks(nCandBrk,iX) ) == HUGE( One ) .AND. nCandBrk >= 3 ) nFinBrk = nCandBrk - 1

              IF ( nFinBrk > 2 ) THEN
                MidExch = Bal_FlavBreaks(nFinBrk,iX)
                CALL InvertFlavorChargePaths &
                  ( FamCnt, Bal_Brk(:,:,iX), Bal_ChgVal(:,:,iX), Bal_ChgSlope(:,:,iX), &
                    MuonChgFac, MidExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
                IF ( Error /= 0 ) RETURN
                CALL EvaluateFlavorPopulations &
                  ( nES, FamCnt, Bal_FamBin(:,:,iX), DnuProposal, ProposalDeparture, &
                    Bal_BinDir(:,iX), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iX), Bal_Target(:,iX), &
                    TimeStep, DnuMax, Lambda, Bal_PopNext(:,iX), MuonResponse(2) > Zero, MuonSrcMid )
                CALL EvaluateFlavorCurrent &
                  ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, HasAnyFlavScat, &
                    DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iX), Lambda, MidCur )
                IF ( MuonResponse(2) > Zero ) THEN
                  MidConstr = ExchDir * ( MidExch - FlavSrcW * TimeStep * MidCur - MuonSrcW * ( MuonSrcMid - MuonChange ) )
                ELSE
                  MidConstr = ExchDir * ( MidExch - TimeStep * MidCur )
                END IF
                Error = 2
                IF ( .NOT. IsFiniteDP( MidConstr ) ) RETURN
              ELSE
                MidConstr = NextConstr
              END IF

              IF ( MidConstr >= Zero ) THEN
                iLo = 2
                iHi = nFinBrk
                DO WHILE ( iHi - iLo > 1 )
                  iMid    = ( iLo + iHi ) / 2
                  MidExch = Bal_FlavBreaks(iMid,iX)
                  CALL InvertFlavorChargePaths &
                    ( FamCnt, Bal_Brk(:,:,iX), Bal_ChgVal(:,:,iX), Bal_ChgSlope(:,:,iX), &
                      MuonChgFac, MidExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
                  IF ( Error /= 0 ) RETURN
                  CALL EvaluateFlavorPopulations &
                    ( nES, FamCnt, Bal_FamBin(:,:,iX), DnuProposal, ProposalDeparture, &
                      Bal_BinDir(:,iX), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iX), Bal_Target(:,iX), &
                      TimeStep, DnuMax, Lambda, Bal_PopNext(:,iX), MuonResponse(2) > Zero, MuonSrcMid )
                  CALL EvaluateFlavorCurrent &
                    ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, HasAnyFlavScat, &
                      DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iX), Lambda, MidCur )
                  IF ( MuonResponse(2) > Zero ) THEN
                    MidConstr = ExchDir * ( MidExch - FlavSrcW * TimeStep * MidCur - MuonSrcW * ( MuonSrcMid - MuonChange ) )
                  ELSE
                    MidConstr = ExchDir * ( MidExch - TimeStep * MidCur )
                  END IF
                  Error = 2
                  IF ( .NOT. IsFiniteDP( MidConstr ) ) RETURN
                  IF ( MidConstr >= Zero ) THEN
                    iHi = iMid
                  ELSE
                    iLo = iMid
                  END IF
                END DO
                FoundRoot = .TRUE.
              ELSE IF ( nFinBrk < nCandBrk ) THEN
                iLo       = nFinBrk
                iHi       = nCandBrk
                FoundRoot = .TRUE.
              ELSE
                FoundRoot = .FALSE.
              END IF
            END IF
          ELSE
            FoundRoot = .TRUE.
          END IF

          IF ( FoundRoot ) THEN
            CurExch  = Bal_FlavBreaks(iLo,iX)
            NextExch = Bal_FlavBreaks(iHi,iX)
            CALL InvertFlavorChargePaths &
              ( FamCnt, Bal_Brk(:,:,iX), Bal_ChgVal(:,:,iX), Bal_ChgSlope(:,:,iX), &
                MuonChgFac, CurExch, ( ExchDir > Zero ), RefLambda, LambdaSlope, Error )
            IF ( Error /= 0 ) RETURN
            IF ( iLo > 1 ) THEN
              CALL EvaluateFlavorPopulations &
                ( nES, FamCnt, Bal_FamBin(:,:,iX), DnuProposal, ProposalDeparture, &
                  Bal_BinDir(:,iX), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iX), Bal_Target(:,iX), &
                  TimeStep, DnuMax, RefLambda, Bal_PopRef(:,iX), MuonResponse(2) > Zero, MuonSrcRef )
              CALL EvaluateFlavorCurrent &
                ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, HasAnyFlavScat, &
                  DnuProposal, ProposalDeparture, DnuMax, Bal_PopRef(:,iX), RefLambda, CurVal )
              CALL InvertFlavorChargePaths &
                ( FamCnt, Bal_Brk(:,:,iX), Bal_ChgVal(:,:,iX), Bal_ChgSlope(:,:,iX), &
                  MuonChgFac, NextExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
              IF ( Error /= 0 ) RETURN
              CALL EvaluateFlavorPopulations &
                ( nES, FamCnt, Bal_FamBin(:,:,iX), DnuProposal, ProposalDeparture, &
                  Bal_BinDir(:,iX), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iX), Bal_Target(:,iX), &
                  TimeStep, DnuMax, Lambda, Bal_PopNext(:,iX), MuonResponse(2) > Zero, MuonSrcNext )
              CALL EvaluateFlavorCurrent &
                ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, HasAnyFlavScat, &
                  DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iX), Lambda, NextCur )
            END IF

            Bal_PopDelta(:,iX) = Zero
            DO iFamily = 1, 2
              DO iLoc = 1, FamCnt(iFamily)
                iES    = Bal_FamBin(iLoc,iFamily,iX)
                UnbRef  = DnuProposal(iES) + Bal_BinDir(iES,iX) * RefLambda(iFamily)
                UnbNext = DnuProposal(iES) + Bal_BinDir(iES,iX) * Lambda(iFamily)
                Bal_PopDelta(iES,iX) = Bal_PopNext(iES,iX) - Bal_PopRef(iES,iX)
                IF ( UnbRef >= Zero .AND. UnbRef <= DnuMax .AND. UnbNext >= Zero .AND. UnbNext <= DnuMax ) &
                  Bal_PopDelta(iES,iX) = Bal_BinDir(iES,iX) * ( Lambda(iFamily) - RefLambda(iFamily) )
              END DO
            END DO

            CALL EvaluateFlavorFinitePolynomial &
              ( iX, iGrp, nE_G, Enabled, SpeciesGroup, HasAnyFlavScat, &
                Bal_PopRef(:,iX), Bal_PopDelta(:,iX), LinCur, QuadCur )

            ExchW        = NextExch - CurExch
            MuonDiffStep = Zero
            IF ( MuonResponse(2) > Zero ) THEN
              DO iLoc = 1, FamCnt(2)
                iES    = Bal_FamBin(iLoc,2,iX)
                UnbRef  = DnuProposal(iES) + Bal_BinDir(iES,iX) * RefLambda(2)
                UnbNext = DnuProposal(iES) + Bal_BinDir(iES,iX) * Lambda(2)
                BefVal  = MAX( Zero, UnbNext ) - MAX( Zero, UnbRef )
                IF ( UnbRef >= Zero .AND. UnbNext >= Zero ) &
                  BefVal = Bal_BinDir(iES,iX) * ( Lambda(2) - RefLambda(2) )
                MuonDiffStep = MuonDiffStep + Bal_ChargeSign(iES) * NumberWeights(iES) * NumberFactor(iES) * BefVal
              END DO
              ConstV     = ExchDir * ( CurExch - FlavSrcW * TimeStep * CurVal - MuonSrcW * ( MuonSrcRef - MuonChange ) )
              LinV       = ExchDir * FlavSrcW * ( ExchW - TimeStep * LinCur ) &
                         - ExchDir * ( FlavSrcW * MuonResponse(2) ) * MuonDiffStep
              QuadV      = -ExchDir * FlavSrcW * TimeStep * QuadCur
              NextConstr = ExchDir * ( NextExch - FlavSrcW * TimeStep * NextCur - MuonSrcW * ( MuonSrcNext - MuonChange ) )
            ELSE
              ConstV     = ExchDir * ( CurExch - TimeStep * CurVal )
              LinV       = ExchDir * ( ExchW - TimeStep * LinCur )
              QuadV      = -ExchDir * TimeStep * QuadCur
              NextConstr = ExchDir * ( NextExch - TimeStep * NextCur )
            END IF

            Error = 2
            IF ( .NOT. IsFiniteDP( ConstV ) .OR. .NOT. IsFiniteDP( LinV ) &
                 .OR. .NOT. IsFiniteDP( QuadV ) .OR. .NOT. IsFiniteDP( NextConstr ) ) RETURN
            IF ( ConstV > Zero .OR. LinV <= Zero ) RETURN
            IF ( NextConstr < Zero ) THEN
              FoundRoot = .FALSE.
            ELSE
              IF ( NextConstr == Zero ) THEN
                RootFrac = One
              ELSE
                CALL SolveMonotoneChargeQuadratic( ConstV, LinV, QuadV, RootFrac, Error )
                IF ( Error /= 0 ) RETURN
              END IF
              SelExch = CurExch + RootFrac * ExchW
              CALL InvertFlavorChargePaths &
                ( FamCnt, Bal_Brk(:,:,iX), Bal_ChgVal(:,:,iX), Bal_ChgSlope(:,:,iX), &
                  MuonChgFac, SelExch, .TRUE., Lambda, LambdaSlope, Error )
              IF ( Error /= 0 ) RETURN
              ChgParam(1:2) = Lambda
            END IF
          END IF
        END IF
        Error = 2
        IF ( .NOT. FoundRoot ) RETURN
      END IF

      DO iFamily = 1, nTotalFamilies
        nBreaks = 2 * FamCnt(iFamily) + 1
        IF ( FamCnt(iFamily) == 0 ) CYCLE
        IF ( .NOT. HasFlav .OR. iFamily == 3 ) THEN
          CALL InvertLeptonChargePath &
            ( nBreaks, Bal_Brk(1:nBreaks,iFamily,iX), Bal_ChgVal(1:nBreaks,iFamily,iX), &
              Bal_ChgSlope(1:nBreaks+1,iFamily,iX), Zero, .TRUE., ChgParam(iFamily), InvSlope, Piece, Error )
          IF ( Error /= 0 ) THEN
            ReasonCode = iReason_LeptonInvert
            RETURN
          END IF
        END IF
        DO iLoc = 1, FamCnt(iFamily)
          iES                       = Bal_FamBin(iLoc,iFamily,iX)
          PopulationCorrection(iES) = Bal_BinDir(iES,iX) * ChgParam(iFamily)
          BefVal                     = DnuProposal(iES) + PopulationCorrection(iES)
          IF ( BefVal < Zero ) THEN
            PopulationCorrection(iES) = -DnuProposal(iES)
            BefVal                     = Zero
          END IF
          Bal_CapPop(iES,iX) = MIN( DnuMax, BefVal )
          Bal_CapDep(iES,iX) = ProposalDeparture(iES) + PopulationCorrection(iES)
          IF ( BefVal >= DnuMax ) Bal_CapDep(iES,iX) = DnuMax - Bal_Target(iES,iX)
          IF ( BefVal == Zero )   Bal_CapDep(iES,iX) = -Bal_Target(iES,iX)
        END DO
      END DO

      CALL ComputeSharedFamilySources &
        ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, GroupHasFlavor(iGrp), &
          PreserveIMDProd, HasAnyFlavScat, NumberWeights, CompSrc )
      IF ( TotMuonResp > Zero .AND. FamCnt(2) > 0 ) THEN
        MuonCorr        = ( TimeStep * CompSrc(2) - MuonChange ) / ( One + TotMuonResp )
        MuonPropChg     = MuonChange + MuonCorr
        FamilyChange(1) = FamilyChange(1) + TimeStep * CompSrc(1) + MuonResponse(2) * MuonCorr
        FamilyChange(2) = FamilyChange(2) + MuonPropChg
        FamilyChange(3) = FamilyChange(3) + TimeStep * CompSrc(3)
      ELSE
        FamilyChange = FamilyChange + TimeStep * CompSrc
      END IF
    END DO

    ! 2. Reaction-free (EmAb-only) species bin by bin
    DO iS = 1, nSpecies
      IF ( SpeciesGroup(iS) /= 0 ) CYCLE
      iFamily = ( iS + 1 ) / 2
      IF ( iFamily == 2 .AND. ANY( MuonResponse > Zero ) ) THEN
        Error      = 2
        ReasonCode = iReason_LeptonInvert
        RETURN
      END IF
      DO iES = (iS - 1) * nE_G + 1, iS * nE_G
        Bal_CapPop(iES,iX) = MIN( DnuMax, DnuProposal(iES) )
        SingleDep              = ProposalDeparture(iES)
        IF ( DnuProposal(iES) >= DnuMax ) SingleDep = DnuMax - Bal_Target(iES,iX)
        IF ( DnuProposal(iES) == Zero )   SingleDep = -Bal_Target(iES,iX)
        CompSrc(1) = -Bal_ChargeSign(iES) * NumberWeights(iES) * Bal_Chi(iES,iX) * SingleDep
        Defect(1)  = Bal_ChargeSign(iES) * NumberWeights(iES) * NativeNumberChange(iES) - TimeStep * CompSrc(1)
        IF ( Defect(1) == Zero ) THEN
          FamilyChange(iFamily) = FamilyChange(iFamily) + TimeStep * CompSrc(1)
          CYCLE
        END IF
        GrpRes  = MAX( NumberWeights(iES) * ABS( NumberResidual(iES) ), ABS( Defect(1) ) )
        PopFrac = MERGE( One, Zero, Bal_CapPop(iES,iX) > Zero )
        Bal_BinNumW(iES,iX) = NumberWeights(iES) * NumberFactor(iES) &
          * Bal_Occ(iES,iX) * ( One - Bal_Occ(iES,iX) ) + GrpRes * PopFrac
        Bal_BinDir(iES,iX)  = Bal_ChargeSign(iES) &
          * ( Bal_BinNumW(iES,iX) / NumberWeights(iES) ) / NumberFactor(iES)

        SingleFamBin(1) = iES
        CALL BuildLeptonChargePath &
          ( 1, SingleFamBin, Bal_ChargeSign, NumberWeights, NumberFactor, &
            DnuProposal, NativeNumberChange, Bal_Chi(:,iX), Bal_Target(:,iX), &
            Bal_BinNumW(:,iX), ProposalDeparture, TimeStep, DnuMax, &
            .FALSE., Zero, Zero, &
            SingleBreak, SingleVal, SingleSlope, SingleBreakBin, SingleBreakCap, Error )
        IF ( Error /= 0 ) THEN
          ReasonCode = iReason_LeptonInvert
          RETURN
        END IF
        CALL InvertLeptonChargePath( 3, SingleBreak, SingleVal, SingleSlope, Zero, .TRUE., &
                                     ChgParam(1), InvSlope, Piece, Error )
        IF ( Error /= 0 ) THEN
          ReasonCode = iReason_LeptonInvert
          RETURN
        END IF
        PopulationCorrection(iES) = Bal_BinDir(iES,iX) * ChgParam(1)
        BefVal                     = DnuProposal(iES) + PopulationCorrection(iES)
        IF ( BefVal < Zero ) THEN
          PopulationCorrection(iES) = -DnuProposal(iES)
          BefVal                     = Zero
        END IF
        SingleDep = ProposalDeparture(iES) + PopulationCorrection(iES)
        IF ( BefVal >= DnuMax ) SingleDep = DnuMax - Bal_Target(iES,iX)
        IF ( BefVal == Zero )   SingleDep = -Bal_Target(iES,iX)
        FamilyChange(iFamily) = FamilyChange(iFamily) &
          - TimeStep * Bal_ChargeSign(iES) * NumberWeights(iES) * Bal_Chi(iES,iX) * SingleDep
      END DO
    END DO

    Error      = 0
    ReasonCode = iReason_OK
  END SUBROUTINE CorrectSharedLeptonExchange


  SUBROUTINE ComputeSharedFamilySources &
    ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, GrpHasFlavor, &
      PreserveIMDProd, HasAnyFlavScat, NumberWeights, FamilySource )
    ! Sum EmAb and shared-flavor family sources for iGrp using slot scratch.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iGrp, nE_G, nES, SpeciesGroup(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), GrpHasFlavor
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: NumberWeights(:)
    REAL(DP), INTENT(out) :: FamilySource(3)

    INTEGER  :: iES, iS, iFamily, iChiral, iS1, iS2, iE1, iE2, iA, iB
    REAL(DP) :: Val, ChargeSign, PopA, PopB, VacA, VacB, TB, VB, DepB, SrcCorr(3)
    LOGICAL  :: GroupTarget, StB, UseDep

    FamilySource = Zero
    SrcCorr      = Zero
    GroupTarget  = Enabled(iProc_IMD)
    IF ( GroupTarget ) THEN
      Bal_TgtCoeff(:,:,iX)  = Zero
      Bal_CoeffCorr(:,:,iX) = Zero
    END IF

    DO iES = 1, nES
      iS = ( iES - 1 ) / nE_G + 1
      IF ( SpeciesGroup(iS) /= iGrp ) CYCLE
      iFamily = ( iS + 1 ) / 2
      Bal_InSterbenz(iES,iX) = InSterbenzInterval( Bal_CapPop(iES,iX), Bal_Target(iES,iX) )
      IF ( GroupTarget ) THEN
        CALL AccumulateEmissionFamilySource &
          ( iES, iFamily, Bal_ChargeSign(iES) * NumberWeights(iES), &
            Bal_Chi(iES,iX), Bal_Target(iES,iX), Bal_CapPop(iES,iX), Bal_CapDep(iES,iX), &
            Bal_TgtCoeff(:,:,iX), Bal_CoeffCorr(:,:,iX), FamilySource, SrcCorr )
      ELSE
        FamilySource(iFamily) = FamilySource(iFamily) - Bal_ChargeSign(iES) * NumberWeights(iES) &
          * Bal_Chi(iES,iX) * Bal_CapDep(iES,iX)
      END IF
    END DO

    IF ( GrpHasFlavor ) THEN
      IF ( HasAnyFlavScat ) THEN
        DO iChiral = 1, 2
          iS1 = iChiral
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = iChiral + 2
          ChargeSign = REAL( 3 - 2 * iChiral, DP )
          DO iE2 = 1, nE_G
            iB   = (iS2 - 1) * nE_G + iE2
            PopB = Bal_CapPop(iB,iX)
            VacB = One - PopB
            TB   = Bal_Target(iB,iX)
            VB   = Bal_Vac(iB,iX)
            DepB = Bal_CapDep(iB,iX)
            StB  = Bal_InSterbenz(iB,iX)
            DO iE1 = 1, nE_G
              iA   = (iS1 - 1) * nE_G + iE1
              PopA = Bal_CapPop(iA,iX)
              VacA = One - PopA
              Val  = ComputeReactionCurrent( .FALSE., Bal_InSterbenz(iA,iX) .AND. StB, &
                Bal_TotFlavScatGain(iE1,iE2,iChiral,iX), Bal_TotFlavScatLoss(iE1,iE2,iChiral,iX), &
                Bal_Target(iA,iX), TB, Bal_Vac(iA,iX), VB, PopA, PopB, VacA, VacB, &
                Bal_CapDep(iA,iX), DepB )
              IF ( GroupTarget ) THEN
                CALL AccumulateFamilySource(  ChargeSign * Val, FamilySource(1), SrcCorr(1) )
                CALL AccumulateFamilySource( -ChargeSign * Val, FamilySource(2), SrcCorr(2) )
              ELSE
                FamilySource(1) = FamilySource(1) + ChargeSign * Val
                FamilySource(2) = FamilySource(2) - ChargeSign * Val
              END IF
            END DO
          END DO
        END DO
      END IF
      IF ( Enabled(iProc_IMD) ) THEN
        DO iChiral = 1, 2
          iS1 = iChiral
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = 5 - iChiral
          ChargeSign = REAL( 3 - 2 * iChiral, DP )
          DO iE2 = 1, nE_G
            iB   = (iS2 - 1) * nE_G + iE2
            PopB = Bal_CapPop(iB,iX)
            VacB = One - PopB
            TB   = Bal_Target(iB,iX)
            VB   = Bal_Vac(iB,iX)
            DepB = Bal_CapDep(iB,iX)
            StB  = Bal_InSterbenz(iB,iX)
            DO iE1 = 1, nE_G
              iA     = (iS1 - 1) * nE_G + iE1
              PopA   = Bal_CapPop(iA,iX)
              VacA   = One - PopA
              UseDep = Bal_InSterbenz(iA,iX) .AND. StB
              Val    = ComputeReactionCurrent( .TRUE., UseDep, &
                Bal_FlavGain(iE1,iE2,iChiral,iFlav_IMD,iX), Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX), &
                Bal_Target(iA,iX), TB, Bal_Vac(iA,iX), VB, PopA, PopB, VacA, VacB, &
                Bal_CapDep(iA,iX), DepB )
              CALL AccumulateIMDFamilySource( iB, ChargeSign, Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX), &
                Bal_Target(iA,iX), TB, Bal_Vac(iA,iX), VB, PopA, PopB, VacA, VacB, UseDep, &
                Val, PreserveIMDProd, Bal_TgtCoeff(:,:,iX), Bal_CoeffCorr(:,:,iX), &
                FamilySource, SrcCorr )
            END DO
          END DO
        END DO
      END IF
    END IF

    IF ( GroupTarget ) THEN
      CALL FinalizeFamilySource( Bal_Target(:,iX), Bal_TgtCoeff(:,:,iX), &
                                 Bal_CoeffCorr(:,:,iX), FamilySource, SrcCorr )
    END IF
  END SUBROUTINE ComputeSharedFamilySources


  SUBROUTINE InvertFlavorChargePaths &
    ( FamCnt, Breakpoint, ChargeValue, ChargeSlope, MuonChgFac, Exchange, IncrExch, Lambda, LambdaSlope, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: FamCnt(nTotalFamilies)
    REAL(DP), INTENT(in)  :: Breakpoint(:,:), ChargeValue(:,:), ChargeSlope(:,:), MuonChgFac, Exchange
    LOGICAL,  INTENT(in)  :: IncrExch
    REAL(DP), INTENT(out) :: Lambda(2), LambdaSlope(2)
    INTEGER,  INTENT(out) :: Error

    LOGICAL  :: IncrChg
    INTEGER  :: iFamily, nBreaks, LocPiece
    REAL(DP) :: ReqChg, ChgDeriv

    DO iFamily = 1, 2
      IncrChg = MERGE( .NOT. IncrExch, IncrExch, iFamily == 2 )
      nBreaks = 2 * FamCnt(iFamily) + 1
      ReqChg  = MERGE( -Exchange / MuonChgFac, Exchange, iFamily == 2 )
      CALL InvertLeptonChargePath &
        ( nBreaks, Breakpoint(1:nBreaks,iFamily), ChargeValue(1:nBreaks,iFamily), &
          ChargeSlope(1:nBreaks+1,iFamily), ReqChg, IncrChg, Lambda(iFamily), ChgDeriv, LocPiece, Error )
      IF ( Error /= 0 ) RETURN
      LambdaSlope(iFamily) = MERGE( -ChgDeriv / MuonChgFac, ChgDeriv, iFamily == 2 )
    END DO
  END SUBROUTINE InvertFlavorChargePaths


  SUBROUTINE EvaluateFlavorPopulations &
    ( nES, FamCnt, FamilyBin, DnuProposal, ProposalDeparture, BinDirection, ChargeSign, &
      NumberWeights, Chi, TargetValues, TimeStep, DnuMax, Parameters, PopulationValues, &
      ComputeMuonSource, MuonSource )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nES, FamCnt(nTotalFamilies), FamilyBin(:,:)
    REAL(DP), INTENT(in)  :: DnuProposal(nES), ProposalDeparture(nES), BinDirection(nES), ChargeSign(nES)
    REAL(DP), INTENT(in)  :: NumberWeights(nES), Chi(nES), TargetValues(nES), TimeStep, DnuMax, Parameters(2)
    LOGICAL,  INTENT(in)  :: ComputeMuonSource
    REAL(DP), INTENT(out) :: PopulationValues(nES), MuonSource

    INTEGER  :: iFamily, iLoc, iES
    REAL(DP) :: UnbPop, LocDep

    MuonSource       = Zero
    PopulationValues = Zero
    DO iFamily = 1, 2
      DO iLoc = 1, FamCnt(iFamily)
        iES                   = FamilyBin(iLoc, iFamily)
        UnbPop                 = DnuProposal(iES) + BinDirection(iES) * Parameters(iFamily)
        PopulationValues(iES) = MIN( DnuMax, MAX( Zero, UnbPop ) )
        IF ( ComputeMuonSource .AND. iFamily == 2 ) THEN
          LocDep = PopulationValues(iES) - TargetValues(iES)
          IF ( UnbPop > Zero .AND. UnbPop < DnuMax ) LocDep = ProposalDeparture(iES) + BinDirection(iES) * Parameters(iFamily)
          MuonSource = MuonSource - ChargeSign(iES) * NumberWeights(iES) * Chi(iES) * LocDep
        END IF
      END DO
    END DO
    IF ( ComputeMuonSource ) MuonSource = TimeStep * MuonSource
  END SUBROUTINE EvaluateFlavorPopulations


  SUBROUTINE EvaluateFlavorCurrent &
    ( iX, iGrp, nE_G, nES, Enabled, SpeciesGroup, HasAnyFlavScat, &
      DnuProposal, ProposalDeparture, DnuMax, PopulationValues, Parameters, ExchangeValue )
    ! Evaluate shared electron-muon flavor current; hoists per-bin departures,
    ! vacancies, and Sterbenz flags once across the 4*nE_G bins.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iGrp, nE_G, nES, SpeciesGroup(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), HasAnyFlavScat
    REAL(DP), INTENT(in)  :: DnuProposal(:), ProposalDeparture(:), DnuMax
    REAL(DP), INTENT(in)  :: PopulationValues(:), Parameters(2)
    REAL(DP), INTENT(out) :: ExchangeValue

    INTEGER  :: iES, iFamily, iChiral, iS1, iS2, iE1, iE2, iA, iB
    LOGICAL  :: StB
    REAL(DP) :: Unb, ChargeSign, LocalSum, PopB, VacB, TB, VB, DepB

    ExchangeValue = Zero

    DO iES = 1, MIN( 4 * nE_G, nES )
      iFamily  = ( (iES - 1) / nE_G + 2 ) / 2
      Unb = DnuProposal(iES) + Bal_BinDir(iES,iX) * Parameters(iFamily)
      IF ( Unb > Zero .AND. Unb < DnuMax ) THEN
        Bal_FlavDep(iES,iX) = ProposalDeparture(iES) + Bal_BinDir(iES,iX) * Parameters(iFamily)
      ELSE
        Bal_FlavDep(iES,iX) = PopulationValues(iES) - Bal_Target(iES,iX)
      END IF
      Bal_FlavVac(iES,iX)    = One - PopulationValues(iES)
      Bal_InSterbenz(iES,iX) = InSterbenzInterval( PopulationValues(iES), Bal_Target(iES,iX) )
    END DO

    IF ( HasAnyFlavScat ) THEN
      DO iChiral = 1, 2
        iS1 = iChiral
        IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
        iS2        = iChiral + 2
        ChargeSign = REAL( 3 - 2 * iChiral, DP )
        LocalSum   = Zero
        DO iE2 = 1, nE_G
          iB   = (iS2 - 1) * nE_G + iE2
          PopB = PopulationValues(iB)
          VacB = Bal_FlavVac(iB,iX)
          TB   = Bal_Target(iB,iX)
          VB   = Bal_Vac(iB,iX)
          DepB = Bal_FlavDep(iB,iX)
          StB  = Bal_InSterbenz(iB,iX)
          DO iE1 = 1, nE_G
            iA = (iS1 - 1) * nE_G + iE1
            IF ( Bal_InSterbenz(iA,iX) .AND. StB ) THEN
              LocalSum = LocalSum + ( ( Bal_TotFlavScatGain(iE1,iE2,iChiral,iX) * Bal_Vac(iA,iX) * DepB &
                                      + Bal_TotFlavScatLoss(iE1,iE2,iChiral,iX) * Bal_Target(iA,iX) * DepB ) &
                                    + ( -( Bal_TotFlavScatGain(iE1,iE2,iChiral,iX) * TB * Bal_FlavDep(iA,iX) ) &
                                      - ( Bal_TotFlavScatLoss(iE1,iE2,iChiral,iX) * VB * Bal_FlavDep(iA,iX) ) ) ) &
                                    + ( -( Bal_TotFlavScatGain(iE1,iE2,iChiral,iX) * Bal_FlavDep(iA,iX) * DepB ) &
                                      + Bal_TotFlavScatLoss(iE1,iE2,iChiral,iX) * Bal_FlavDep(iA,iX) * DepB )
            ELSE
              LocalSum = LocalSum + ( Bal_TotFlavScatGain(iE1,iE2,iChiral,iX) * PopB ) * Bal_FlavVac(iA,iX) &
                                  + ( -Bal_TotFlavScatLoss(iE1,iE2,iChiral,iX) * PopulationValues(iA) ) * VacB
            END IF
          END DO
        END DO
        ExchangeValue = ExchangeValue + ChargeSign * LocalSum
      END DO
    END IF
    IF ( Enabled(iProc_IMD) ) THEN
      DO iChiral = 1, 2
        iS1 = iChiral
        IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
        iS2        = 5 - iChiral
        ChargeSign = REAL( 3 - 2 * iChiral, DP )
        LocalSum   = Zero
        DO iE2 = 1, nE_G
          iB   = (iS2 - 1) * nE_G + iE2
          PopB = PopulationValues(iB)
          VacB = Bal_FlavVac(iB,iX)
          TB   = Bal_Target(iB,iX)
          VB   = Bal_Vac(iB,iX)
          DepB = Bal_FlavDep(iB,iX)
          StB  = Bal_InSterbenz(iB,iX)
          DO iE1 = 1, nE_G
            iA = (iS1 - 1) * nE_G + iE1
            IF ( Bal_InSterbenz(iA,iX) .AND. StB ) THEN
              LocalSum = LocalSum + ( ( -( Bal_FlavGain(iE1,iE2,iChiral,iFlav_IMD,iX) * VB * Bal_FlavDep(iA,iX) ) &
                                      - ( Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX) * TB * Bal_FlavDep(iA,iX) ) ) &
                                    + ( -( Bal_FlavGain(iE1,iE2,iChiral,iFlav_IMD,iX) * Bal_Vac(iA,iX) * DepB ) &
                                      - ( Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX) * Bal_Target(iA,iX) * DepB ) ) ) &
                                    + ( Bal_FlavGain(iE1,iE2,iChiral,iFlav_IMD,iX) * Bal_FlavDep(iA,iX) * DepB &
                                      - Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX) * Bal_FlavDep(iA,iX) * DepB )
            ELSE
              LocalSum = LocalSum + ( Bal_FlavGain(iE1,iE2,iChiral,iFlav_IMD,iX) * Bal_FlavVac(iA,iX) ) * VacB &
                                  + ( -Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX) * PopulationValues(iA) ) * PopB
            END IF
          END DO
        END DO
        ExchangeValue = ExchangeValue + ChargeSign * LocalSum
      END DO
    END IF
  END SUBROUTINE EvaluateFlavorCurrent


  SUBROUTINE EvaluateFlavorFinitePolynomial &
    ( iX, iGrp, nE_G, Enabled, SpeciesGroup, HasAnyFlavScat, &
      PopulationValues, PopulationChanges, LinearCurrent, QuadraticCurrent )
    ! Exact finite linear and quadratic coefficients of shared flavor current on [0,1].
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iGrp, nE_G, SpeciesGroup(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), HasAnyFlavScat
    REAL(DP), INTENT(in)  :: PopulationValues(:), PopulationChanges(:)
    REAL(DP), INTENT(out) :: LinearCurrent, QuadraticCurrent

    INTEGER  :: iChiral, iS1, iS2, iE1, iE2, iA, iB
    REAL(DP) :: Gain, Loss, PopA, PopB, VacA, VacB, ChgA, ChgB, LocalLin, LocalQuad, ChargeSign

    LinearCurrent    = Zero
    QuadraticCurrent = Zero
    IF ( HasAnyFlavScat ) THEN
      DO iChiral = 1, 2
        iS1 = iChiral
        IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
        iS2        = iChiral + 2
        ChargeSign = REAL( 3 - 2 * iChiral, DP )
        LocalLin   = Zero
        LocalQuad  = Zero
        DO iE2 = 1, nE_G
          iB   = (iS2 - 1) * nE_G + iE2
          PopB = PopulationValues(iB)
          VacB = One - PopB
          ChgB = PopulationChanges(iB)
          DO iE1 = 1, nE_G
            iA        = (iS1 - 1) * nE_G + iE1
            PopA      = PopulationValues(iA)
            VacA      = One - PopA
            ChgA      = PopulationChanges(iA)
            Gain      = Bal_TotFlavScatGain(iE1,iE2,iChiral,iX)
            Loss      = Bal_TotFlavScatLoss(iE1,iE2,iChiral,iX)
            LocalLin  = LocalLin  + ( -Gain * PopB * ChgA - Loss * VacB * ChgA ) &
                                  + (  Gain * VacA * ChgB + Loss * PopA * ChgB )
            LocalQuad = LocalQuad + ( Loss - Gain ) * ChgA * ChgB
          END DO
        END DO
        LinearCurrent    = LinearCurrent    + ChargeSign * LocalLin
        QuadraticCurrent = QuadraticCurrent + ChargeSign * LocalQuad
      END DO
    END IF
    IF ( Enabled(iProc_IMD) ) THEN
      DO iChiral = 1, 2
        iS1 = iChiral
        IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
        iS2        = 5 - iChiral
        ChargeSign = REAL( 3 - 2 * iChiral, DP )
        LocalLin   = Zero
        LocalQuad  = Zero
        DO iE2 = 1, nE_G
          iB   = (iS2 - 1) * nE_G + iE2
          PopB = PopulationValues(iB)
          VacB = One - PopB
          ChgB = PopulationChanges(iB)
          DO iE1 = 1, nE_G
            iA        = (iS1 - 1) * nE_G + iE1
            PopA      = PopulationValues(iA)
            VacA      = One - PopA
            ChgA      = PopulationChanges(iA)
            Gain      = Bal_FlavGain(iE1,iE2,iChiral,iFlav_IMD,iX)
            Loss      = Bal_FlavLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
            LocalLin  = LocalLin  + ( -Gain * VacB * ChgA - Loss * PopB * ChgA ) &
                                  + ( -Gain * VacA * ChgB - Loss * PopA * ChgB )
            LocalQuad = LocalQuad + ( Gain - Loss ) * ChgA * ChgB
          END DO
        END DO
        LinearCurrent    = LinearCurrent    + ChargeSign * LocalLin
        QuadraticCurrent = QuadraticCurrent + ChargeSign * LocalQuad
      END DO
    END IF
  END SUBROUTINE EvaluateFlavorFinitePolynomial


  LOGICAL FUNCTION AndersonConservationPasses( nE_G, nSpecies, NumberWeights, StateVec, AnchorResidual, AnchorTest )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: nE_G, nSpecies, AnchorTest(3)
    REAL(DP), INTENT(in) :: NumberWeights(:), StateVec(:), AnchorResidual(3)

    INTEGER  :: iFamily, TestStatus, Error
    REAL(DP) :: LeptonRes(3), LeptonInv(3)

    CALL ComputeLeptonConservation( nE_G, nSpecies, NumberWeights, StateVec, LeptonRes, LeptonInv )
    AndersonConservationPasses = .FALSE.
    DO iFamily = 1, nSpecies / 2
      CALL CheckConservation( LeptonRes(iFamily), LeptonInv(iFamily), TestStatus, Error )
      IF ( Error /= 0 ) RETURN
      IF ( TestStatus == 1 ) CYCLE
      IF ( AnchorTest(iFamily) == 1 .OR. ABS( LeptonRes(iFamily) ) > ABS( AnchorResidual(iFamily) ) ) RETURN
    END DO
    AndersonConservationPasses = .TRUE.
  END FUNCTION AndersonConservationPasses


  SUBROUTINE RestrictPrimaryCandidate &
    ( iX, nE_G, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      TemperatureGuess, AllowZeroAcc, UseRawMap, &
      PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, &
      SelectedT, HasSelectedT, WorkCounts, WorkSeconds, Error )
    ! Primary value-only admissibility restriction (sec:coupledimplicitblock).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, TemperatureGuess
    LOGICAL,  INTENT(in)    :: AllowZeroAcc, UseRawMap
    REAL(DP), INTENT(inout) :: PhysT, PhysYe, PhysYm, PhysV(3), PhysE, MatterTransfer(6), CandLimMoments(7)
    REAL(DP), INTENT(inout) :: SelectedT, WorkSeconds(nWorkTimers)
    LOGICAL,  INTENT(inout) :: HasSelectedT
    INTEGER,  INTENT(inout) :: WorkCounts(nWorkCounts)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: AnchorTest(3), iFamily, RecIters
    REAL(DP) :: StepFrac, NextFrac, RecT, AnchorRes(3), AnchorInv(3)
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    INTEGER(INT64) :: StartTick, TickRate, EndTick
#endif

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( StartTick, TickRate )
#endif
    PhysT      = TemperatureGuess
    StepFrac   = One
    AnchorTest = 0

    IF ( AllowZeroAcc ) THEN
      CALL ComputeLeptonConservation( nE_G, nSpecies, Bal_NumW(:,iX), &
                                      Bal_AdmissibleState(:,iX), AnchorRes, AnchorInv )
      DO iFamily = 1, nSpecies / 2
        CALL CheckConservation( AnchorRes(iFamily), AnchorInv(iFamily), AnchorTest(iFamily), Error )
        IF ( Error /= 0 ) RETURN
      END DO
    END IF

    DO
      Bal_State(:,iX) = Bal_AdmissibleState(:,iX) + StepFrac * Bal_CandidateStep(:,iX)
      IF ( UseRawMap .AND. StepFrac == One ) Bal_State(:,iX) = Bal_MapValue(:,iX)
      WorkCounts(iWork_AdmissibilityProbes) = WorkCounts(iWork_AdmissibilityProbes) + 1
      PhysT = TemperatureGuess
      Error = 0

      IF ( AllowZeroAcc ) THEN
        IF ( .NOT. AndersonConservationPasses( nE_G, nSpecies, Bal_NumW(:,iX), &
                                               Bal_State(:,iX), AnchorRes, AnchorTest ) ) THEN
          Error = 2
        END IF
      END IF
      IF ( Error == 0 ) THEN
        CALL DecodeConservedState &
          ( iX, nE_G, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
            Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
            PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, RecIters, Error )
        WorkCounts(iWork_RecoverySteps) = WorkCounts(iWork_RecoverySteps) + RecIters
        RecT                            = PhysT
      END IF

      IF ( Error == 0 ) THEN
        IF ( ALL( Bal_State(:,iX) == Bal_AdmissibleState(:,iX) ) &
             .AND. ANY( Bal_CandidateStep(:,iX) /= Zero ) .AND. .NOT. AllowZeroAcc ) THEN
          Error = 2
        ELSE
          Bal_CandidateStep(:,iX) = StepFrac * Bal_CandidateStep(:,iX)
          IF ( ALL( Bal_State(:,iX) == Bal_AdmissibleState(:,iX) ) ) Bal_CandidateStep(:,iX) = Zero
          SelectedT    = RecT
          PhysT        = RecT
          HasSelectedT = .TRUE.
        END IF
        EXIT
      END IF

      WorkCounts(iWork_AdmissibilityRejections) = WorkCounts(iWork_AdmissibilityRejections) + 1
      NextFrac = Half * StepFrac
      IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. ALL( Bal_State(:,iX) == Bal_AdmissibleState(:,iX) ) ) THEN
        Error = 2
        EXIT
      END IF
      StepFrac = NextFrac
    END DO

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( EndTick )
    IF ( TickRate > 0_INT64 ) &
      WorkSeconds(iTime_Admissibility) = WorkSeconds(iTime_Admissibility) &
        + REAL( EndTick - StartTick, DP ) / REAL( TickRate, DP )
#endif
  END SUBROUTINE RestrictPrimaryCandidate


  SUBROUTINE BoundAndersonCoefficientFraction( iX, StepFraction, Error )
    ! Clamp common Anderson coefficient ray to the native lower flux cone.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(out) :: StepFraction
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iES, iFP0, iC
    REAL(DP) :: NAnchor(4), NStep(4), NEnd(4), ScaleT, FluxNorm, Margin, Outward, Offsets(2), Changes(2)

    StepFraction = One
    Error        = 2
    DO iES = 1, Bal_nES
      iFP0   = nNativeMoments * ( iES - 1 ) + 1
      NAnchor = Bal_IncNative(:,iES,iX) + Bal_AdmissibleState(iFP0:iFP0+3,iX)
      NStep   = Bal_CandidateStep(iFP0:iFP0+3,iX)
      CALL VectorNorm2_Kernel( 3, NAnchor(2:4), 1, FluxNorm )
      IF ( .NOT. ( NAnchor(1) >= FluxNorm ) ) RETURN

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
          IF ( Changes(iC) < Zero ) StepFraction = MIN( StepFraction, Offsets(iC) / ( -Changes(iC) ) )
        END DO
      ELSE
        CALL VectorNorm2_Kernel( 3, NStep(2:4), 1, Outward )
        Outward = Outward - NStep(1)
        IF ( Outward > Zero ) StepFraction = MIN( StepFraction, Margin / Outward )
      END IF
    END DO
    IF ( StepFraction > Zero .AND. StepFraction < One ) StepFraction = NEAREST( StepFraction, -One )
    Error = 0
  END SUBROUTINE BoundAndersonCoefficientFraction


  SUBROUTINE AdvanceConstrainedAnderson &
    ( iX, nE_G, nSpecies, dt, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      nHistory, SpeciesScale, SourceScale, ConsInventory, &
      PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, &
      SelectedT, HasSelectedT, WorkCounts, WorkSeconds, Error )
    ! Update Anderson history with physical scaling, call SolveLS_FP_Point, and clamp ray.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: dt, Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(in)    :: SpeciesScale(6), SourceScale(7), ConsInventory(7)
    INTEGER,  INTENT(inout) :: nHistory, WorkCounts(nWorkCounts)
    REAL(DP), INTENT(inout) :: PhysT, PhysYe, PhysYm, PhysV(3), PhysE, MatterTransfer(6), CandLimMoments(7)
    REAL(DP), INTENT(inout) :: SelectedT, WorkSeconds(nWorkTimers)
    LOGICAL,  INTENT(inout) :: HasSelectedT
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: iES, iS, iField, iCol, iFP, iFirst, iLast, HistSlot
    REAL(DP) :: SpDenom, ImpProdScale, MomScale, MomNorm, CoeffFrac, RowNorm(nMaxStackBins), MapT

    Error = 0
    IF ( nE_G > nMaxStackBins ) THEN
      Error = 1
      RETURN
    END IF

    IF ( nHistory == Bal_nHist ) THEN
      Bal_HistValue(:,1:Bal_nHist-1,iX)  = Bal_HistValue(:,2:Bal_nHist,iX)
      Bal_HistChange(:,1:Bal_nHist-1,iX) = Bal_HistChange(:,2:Bal_nHist,iX)
      nHistory = nHistory - 1
    END IF

    nHistory = nHistory + 1
    HistSlot = nHistory
    Bal_HistValue(:,HistSlot,iX)  = Bal_MapValue(:,iX)
    Bal_HistChange(:,HistSlot,iX) = Bal_MapChange(:,iX)
    IF ( HistSlot == 1 ) THEN
      Bal_State(:,iX) = Bal_MapValue(:,iX)
      RETURN
    END IF

    Bal_RowDenom(:,iX) = Zero
    DO iS = 1, nSpecies
      iFirst = ( iS - 1 ) * nE_G + 1
      iLast  = iS * nE_G
      RowNorm(1:nE_G) = SQRT( Bal_NumW(iFirst:iLast,iX) ) * dt * Bal_Production(iFirst:iLast,iX) &
                           / ( One + dt * Bal_Relaxation(iFirst:iLast,iX) )
      CALL VectorNorm2_Kernel( nE_G, RowNorm(1:nE_G), 1, ImpProdScale )
      SpDenom = MAX( SpeciesScale(iS), ImpProdScale )
      DO iES = iFirst, iLast
        Bal_RowDenom((iES-1)*nNativeMoments+1:iES*nNativeMoments,iX) = SpDenom / SQRT( Bal_NumW(iES,iX) )
      END DO
    END DO

    DO iField = 1, nActiveFamilies
      Bal_RowDenom(Bal_FamOff+iField,iX) = MAX( SourceScale(iField), ABS( Bal_State(Bal_FamOff+iField,iX) ) )
    END DO

    MomScale = MAXVAL( ConsInventory(5:7) )
    DO iCol = 1, HistSlot
      CALL VectorNorm2_Kernel( 3, Bal_HistValue(Bal_MomOff+1:Bal_nVar,iCol,iX), 1, MomNorm )
      MomScale = MAX( MomScale, MomNorm )
      CALL VectorNorm2_Kernel( 3, Bal_HistChange(Bal_MomOff+1:Bal_nVar,iCol,iX), 1, MomNorm )
      MomScale = MAX( MomScale, MomNorm )
    END DO
    Bal_RowDenom(Bal_MomOff+1:Bal_nVar,iX) = MomScale

    Bal_AndersonF(:,:,iX)          = Zero
    Bal_AndersonG(:,:,iX)          = Zero
    Bal_AndersonG(:,1:HistSlot,iX) = Bal_HistValue(:,1:HistSlot,iX)
    DO iFP = 1, Bal_nVar
      IF ( Bal_RowDenom(iFP,iX) == Zero ) THEN
        IF ( ANY( Bal_HistChange(iFP,1:HistSlot,iX) /= Zero ) ) THEN
          Error = 2
          RETURN
        END IF
        CYCLE
      END IF
      Bal_AndersonF(iFP,1:HistSlot,iX) = Bal_HistChange(iFP,1:HistSlot,iX) / Bal_RowDenom(iFP,iX)
    END DO

    Bal_AndersonFm(:,iX) = Bal_AndersonF(:,HistSlot,iX)
    Bal_AndersonGm(:,iX) = Bal_MapValue(:,iX)
    CALL SolveLS_FP_Point &
      ( Bal_nVar, Bal_nHist, HistSlot, Bal_AndersonFm(:,iX), Bal_AndersonGm(:,iX), &
        Bal_AndersonF(:,:,iX), Bal_AndersonG(:,:,iX), Bal_AndersonA(:,:,iX), &
        Bal_AndersonB(:,iX), Bal_AndersonAlpha(:,iX), Error )
    IF ( Error /= 0 ) RETURN

    Bal_AdmissibleState(:,iX) = Bal_MapValue(:,iX)
    Bal_CandidateStep(:,iX)   = Zero
    DO iCol = 1, HistSlot - 1
      Bal_CandidateStep(:,iX) = Bal_CandidateStep(:,iX) &
        + Bal_AndersonAlpha(iCol,iX) * ( Bal_HistValue(:,iCol,iX) - Bal_MapValue(:,iX) )
    END DO

    CALL BoundAndersonCoefficientFraction( iX, CoeffFrac, Error )
    IF ( Error /= 0 ) RETURN
    IF ( CoeffFrac == Zero ) THEN
      Bal_State(:,iX) = Bal_MapValue(:,iX)
      RETURN
    END IF
    Bal_CandidateStep(:,iX) = CoeffFrac * Bal_CandidateStep(:,iX)
    IF ( ALL( Bal_AdmissibleState(:,iX) + Bal_CandidateStep(:,iX) == Bal_AdmissibleState(:,iX) ) ) THEN
      Bal_State(:,iX)         = Bal_MapValue(:,iX)
      Bal_CandidateStep(:,iX) = Zero
      RETURN
    END IF

    MapT = SelectedT
    CALL RestrictPrimaryCandidate &
      ( iX, nE_G, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
        Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
        MapT, .TRUE., .FALSE., &
        PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, &
        SelectedT, HasSelectedT, WorkCounts, WorkSeconds, Error )
  END SUBROUTINE AdvanceConstrainedAnderson

END MODULE TwoMoment_BalancedSolverModule_OrderV
