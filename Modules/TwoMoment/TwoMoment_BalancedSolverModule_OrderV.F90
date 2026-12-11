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
  !   U_FP(1 : 4*nES, iX)          = before-limiting conserved radiation increments (dN_nu, dF_1:3)
  !   U_FP(FamilyOffset+1 : +2, iX)        = matter electron/muon losses (decreases Ye, Ym)
  !   U_FP(MomentumOffset+1 : +3, iX)        = matter orthonormal momentum losses (decreases beta)
  !
  ! Reuses original Thornado Anderson radiation C2P (RecoverIncoming_TwoMoment),
  ! Minerbo closure, EOS inversion, SolveLS_FP_Scaled_Point, VectorNorm2_Kernel, and the
  ! coefficient/source/acceptance owners. Ordinary REAL(DP) arithmetic only;
  ! zero derivatives, zero hidden fallbacks, zero GOTO statements.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two, Four, SqrtTiny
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
    InitializeIncomingRadiation, InitializeIncomingRadiation_Node, RecoverIncoming_TwoMoment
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
    ComputeCollisionSources, ComputeCollisionSources_Node, ComputeCollisionSources_ProcessDiag, &
    InSterbenzInterval, ComputeReactionCurrent, &
    AccumulateFamilySource, AccumulateEmissionFamilySource, &
    AccumulateIMDFamilySource, FinalizeFamilySource, &
    ComputeInitialRadiationNorm, CheckAcceptance_TwoMoment_OrderV, CheckConservation, &
    CompareAcceptance, InitialNormScaleFraction
  USE TwoMoment_CollisionCoefficientsModule, ONLY: &
    ComputeEquilibriumAndPotentials_Point, &
    ComputeEmAbECIsoOpacities_Point, &
    ZeroCollisionMatrix_Pair, &
    PrepareConventionalRates_Point, &
    ComputeEquilibriumRatios_Node, &
    EvaluateConventionalScat_UpperPair, &
    EvaluateConventionalPair_Pair, &
    ComputeScatteringAndPairRates_Point, &
    ComputeLeptonicTableKernels_Point, &
    PrepareLeptonicTableCells_Point, &
    EvaluateLeptonicTableScat_UpperPair, &
    ComputeLeptonicDirectKernels_Pair, &
    ComputeLeptonicDirectScatIMD_UpperPair, &
    ComputeLeptonicDirectLFELFC_Pair, &
    ComputeLeptonicDirectKernels_Point, &
    PrepareMuonEmAb2D_Point, &
    ComputeMuonEmAb2DOpacity_Node, &
    ComputeMuonEmAb2DReaction_Node, &
    CombineMuonEmAb2D_Point, &
    AssembleLeptonScat_UpperPair, &
    AssembleFlavorRates_Pair, &
    FinalizeNodeOpacities_Node, &
    AssembleCollisionRates_Point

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
  LOGICAL :: SolverInitialized = .FALSE.
  INTEGER :: nE_G_Mod = 0, nSpecies_Mod = 0, nFamilies_Mod = 0, nES_Mod = 0, nVar_FP = 0
  INTEGER :: nHist_FP = 0, nCol_FP = 0, nX_P_Mod = 0, nMuonPts = 0
  INTEGER :: FamilyOffset = 0, MomentumOffset = 0, MaxFamilyNodes = 0, nBreakpoints_Max = 0
  LOGICAL :: HasDiagnostics = .FALSE.

  REAL(DP), ALLOCATABLE :: ChargeSign_ES(:)

  ! Per-point stage radiation I/O buffers (trailing dimension = iX).
  REAL(DP), ALLOCATABLE :: NF_RawIn(:,:,:), DI_Est(:,:,:)
  REAL(DP), ALLOCATABLE :: W2_Node(:,:), W3_Node(:,:)
  REAL(DP), ALLOCATABLE :: dNF_Lim(:,:,:)

  ! Per-point conserved Anderson state, history, and SolveLS_FP_Scaled_Point scratch.
  REAL(DP), ALLOCATABLE :: U_FP(:,:), G_FP(:,:), F_FP(:,:), Scale_FP(:,:)
  REAL(DP), ALLOCATABLE :: GVEC(:,:,:), FVEC(:,:,:)
  REAL(DP), ALLOCATABLE :: U_Base(:,:), dU_Try(:,:)
  REAL(DP), ALLOCATABLE :: LS_A(:,:,:), LS_B(:,:), Alpha_FP(:,:)

  ! Per-point spectral radiation, closure, and map scratch.
  REAL(DP), ALLOCATABLE :: dNF(:,:,:), Source(:,:,:)
  REAL(DP), ALLOCATABLE :: dDI(:,:,:), DI_Uncapped(:,:,:), DI_Capped(:,:,:)
  REAL(DP), ALLOCATABLE :: Dnu_Map(:,:), dNF_Map(:,:,:)
  REAL(DP), ALLOCATABLE :: dDnu_Map(:,:), dF_Map(:,:,:), dNF_dDnu(:,:,:)
  REAL(DP), ALLOCATABLE :: dDnu_Eq_Map(:,:), dN_dDnu(:,:), dDnu_Corr(:,:)
  REAL(DP), ALLOCATABLE :: dNF_Cap(:,:,:)
  REAL(DP), ALLOCATABLE :: Prod(:,:), Relax(:,:), AngDamp(:,:)
  REAL(DP), ALLOCATABLE :: Damp(:,:,:), RadRes(:,:,:)

  ! Per-point incoming radiation state.
  REAL(DP), ALLOCATABLE :: NF_In(:,:,:), DI_In(:,:,:)
  REAL(DP), ALLOCATABLE :: InitC2P_Res(:,:,:)

  ! Per-point equilibrium and radiation fields.
  REAL(DP), ALLOCATABLE :: Dnu(:,:), OneMinusDnu(:,:), Dnu_0_Node(:,:), OneMinusDnu_0(:,:)
  REAL(DP), ALLOCATABLE :: dDnu_Eq(:,:), Inu(:,:,:)
  REAL(DP), ALLOCATABLE :: Log_F0(:,:), Log_OneMinusF0(:,:)
  LOGICAL,  ALLOCATABLE :: EqIsZero(:,:)

  ! Per-point structured collision rate arrays (Scat/Pair per-process gated on CollectProcessSources;
  ! Flavor and TotalFlavorScat gated on nSpecies >= 4).
  REAL(DP), ALLOCATABLE :: Chi(:,:), Sigma(:,:)
  REAL(DP), ALLOCATABLE :: ScatGain(:,:,:,:,:), ScatLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: PairGain(:,:,:,:,:), PairLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: FlavorGain(:,:,:,:,:), FlavorLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: TotalScatGain(:,:,:,:), TotalScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: TotalPairGain(:,:,:,:), TotalPairLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: TotalFlavScatGain(:,:,:,:), TotalFlavScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: SigmaByProc(:,:,:)
  REAL(DP), ALLOCATABLE :: SpecSrcByProc(:,:,:,:)

  ! Per-point number-moment and piecewise-affine lepton-exchange scratch.
  INTEGER,  ALLOCATABLE :: FamilyNode(:,:,:), BreakNode(:,:,:)
  LOGICAL,  ALLOCATABLE :: BreakAtCap(:,:,:), InSterbenz(:,:)
  REAL(DP), ALLOCATABLE :: NodeDir(:,:), NodeWeight(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_Cap(:,:), dDnu_Eq_Cap(:,:)
  REAL(DP), ALLOCATABLE :: PairWeight(:,:), Dnu_Work(:,:), dDnu_Work(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_Lo(:,:), Dnu_Hi(:,:), dDnu_Seg(:,:)
  REAL(DP), ALLOCATABLE :: dDnu_Eq_Flav(:,:), OneMinusDnu_Flav(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_0_Coeff(:,:,:), CoeffCorr(:,:,:)
  REAL(DP), ALLOCATABLE :: BreakPt(:,:,:), ChargeVal(:,:,:), ChargeSlope(:,:,:)
  REAL(DP), ALLOCATABLE :: FlavBreakPt(:,:)

  ! Per-point persistent staged-iteration control, inputs, thermodynamic state, and results.
  INTEGER,  ALLOCATABLE :: PointStatus(:), NeedEval(:), StageError(:), IterCount(:)
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
  ! Per-pair, per-node, and per-point GPU scratch for pure-SPMD split kernels,
  ! reduced per point iX in deterministic ascending order without atomic writes.
  INTEGER,  ALLOCATABLE :: EnergyPairError(:,:,:), EnergyNodeError(:,:,:), NodeError(:,:)
  INTEGER,  ALLOCATABLE :: NodeIterCount(:,:)
  INTEGER,  ALLOCATABLE :: NeedPrimitiveRecovery(:), NeedC2PCheck(:), NeedPairCorrection(:)
  INTEGER,  ALLOCATABLE :: StepPhaseActive(:), StepFailReason(:), StepPointError(:)
  INTEGER,  ALLOCATABLE :: StepRefLeptonTest(:,:)
  INTEGER,  ALLOCATABLE :: LepErr(:), LepReason(:), LepFamilyCount(:,:)
  INTEGER,  ALLOCATABLE :: LepGroupState(:), LepProbeStage(:), LepProbeIdx(:,:), LepBreakFin(:)
  LOGICAL,  ALLOCATABLE :: StepWasInitialHistory(:), StepKeepMapState(:)
  LOGICAL,  ALLOCATABLE :: LepProbeFlags(:,:), FlavorOverflow_Cached(:,:,:)
  REAL(DP), ALLOCATABLE :: NodePartial(:,:,:)
  REAL(DP), ALLOCATABLE :: StepFraction(:), StepTempGuess(:), StepBetaNorm(:), StepCoeffFraction(:)
  REAL(DP), ALLOCATABLE :: StepRefLeptonRes(:,:), StepRefLeptonInv(:,:)
  REAL(DP), ALLOCATABLE :: FlavRowSum(:,:,:,:), FlavorBound_Cached(:,:,:)
  REAL(DP), ALLOCATABLE :: LepMuonWeights(:,:), LepScaledFlavorW(:), LepFamilyCharge(:,:)
  REAL(DP), ALLOCATABLE :: LepSFamily(:,:), LepSrcCorr(:,:), LepChargeParam(:,:)
  REAL(DP), ALLOCATABLE :: LepProbeScalars(:,:), LepSMuTry(:), LepLambda(:,:,:)
#endif
  INTEGER,  ALLOCATABLE :: nGroups(:), SpeciesGroup(:,:), GroupSpeciesCount(:,:)
  INTEGER,  ALLOCATABLE :: GroupSpecies(:,:,:), nHistPt(:)
  INTEGER,  ALLOCATABLE :: StatusCode(:), StageCode(:), ReasonCode(:), WorkCounts(:,:)
  INTEGER,  ALLOCATABLE :: RadiationTest(:,:,:), ConservationTest(:,:), SourceTest(:,:)
  LOGICAL,  ALLOCATABLE :: ActiveMatter(:,:), Enabled(:,:), EmAbECIso(:,:), BoundMuon(:)
  LOGICAL,  ALLOCATABLE :: GroupHasPair(:,:), GroupHasFlavor(:,:)
  LOGICAL,  ALLOCATABLE :: HasGuessT(:), InitEval(:), AcceptReady(:), &
    HaveCoeffState(:)
  LOGICAL,  ALLOCATABLE :: HaveMuE(:), HaveMuM(:), HaveMuNP(:), LastHaveMuM(:)
  LOGICAL,  ALLOCATABLE :: ReuseNonMuon(:), ReuseMuon(:)
  LOGICAL,  ALLOCATABLE :: ValuesReady(:), Dnu_0_Ready(:), RatesReady(:), &
    ActualCoeffs(:)
  LOGICAL,  ALLOCATABLE :: PreserveIMDProd(:), HasCombined(:)
  LOGICAL,  ALLOCATABLE :: HasAnyScat(:), HasAnyPair(:), HasAnyFlavScat(:)
  REAL(DP), ALLOCATABLE :: D_old(:), T_old(:), Ye_old(:), Ym_old(:), E_old(:), &
    V_old(:,:)
  REAL(DP), ALLOCATABLE :: T(:), Ye(:), Ym(:), E(:), &
    V(:,:)
  REAL(DP), ALLOCATABLE :: T_Guess(:), LastCoeffT(:), LastCoeffYe(:), &
    LastCoeffYm(:)
  REAL(DP), ALLOCATABLE :: LastCoeffYp(:), LastCoeffMuM(:)
  REAL(DP), ALLOCATABLE :: MuE(:), MuM(:), MuN(:), MuP(:), MuonPairCap(:)
  REAL(DP), ALLOCATABLE :: kT(:), T_MeV(:), Log10T(:)
  REAL(DP), ALLOCATABLE :: dMatter(:,:), dLim_Moments(:,:), dLim_Cap(:,:)
  REAL(DP), ALLOCATABLE :: InitRadNorm(:,:), FirstRadScale(:,:), FamilySource(:,:)
  REAL(DP), ALLOCATABLE :: SpeciesScale(:,:), RadResNorm(:,:,:)
  REAL(DP), ALLOCATABLE :: H_Res(:,:), H_Scale(:,:), &
    G_Res(:,:), G_Scale(:,:)
  REAL(DP), ALLOCATABLE :: MuonDestr(:,:), ConservedSrc(:,:), SourceInv(:,:)
  REAL(DP), ALLOCATABLE :: SourceByProc(:,:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
  !$OMP   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
  !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics, ChargeSign_ES, &
  !$OMP   NF_RawIn, DI_Est, W2_Node, W3_Node, &
  !$OMP   dNF_Lim, &
  !$OMP   U_FP, G_FP, F_FP, Scale_FP, &
  !$OMP   GVEC, FVEC, U_Base, dU_Try, &
  !$OMP   LS_A, LS_B, Alpha_FP, &
  !$OMP   dNF, Source, &
  !$OMP   dDI, DI_Uncapped, DI_Capped, &
  !$OMP   Dnu_Map, dNF_Map, &
  !$OMP   dDnu_Map, dF_Map, dNF_dDnu, &
  !$OMP   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, &
  !$OMP   dNF_Cap, &
  !$OMP   Prod, Relax, AngDamp, Damp, RadRes, &
  !$OMP   NF_In, DI_In, InitC2P_Res, &
  !$OMP   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
  !$OMP   dDnu_Eq, Inu, Log_F0, &
  !$OMP   Log_OneMinusF0, EqIsZero, &
  !$OMP   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
  !$OMP   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
  !$OMP   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
  !$OMP   SigmaByProc, SpecSrcByProc, &
  !$OMP   FamilyNode, BreakNode, BreakAtCap, InSterbenz, &
  !$OMP   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
  !$OMP   PairWeight, Dnu_Work, dDnu_Work, &
  !$OMP   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, &
  !$OMP   OneMinusDnu_Flav, &
  !$OMP   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, &
  !$OMP   ChargeSlope, FlavBreakPt, &
  !$OMP   PointStatus, NeedEval, StageError, IterCount, &
  !$OMP   EnergyPairError, EnergyNodeError, NodeError, NodePartial, &
  !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
  !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
  !$OMP   StepWasInitialHistory, StepKeepMapState, &
  !$OMP   StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
  !$OMP   StepRefLeptonRes, StepRefLeptonInv, &
  !$OMP   LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
  !$OMP   LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
  !$OMP   LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
  !$OMP   LepProbeScalars, LepSMuTry, LepLambda, &
  !$OMP   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
  !$OMP   StatusCode, StageCode, ReasonCode, WorkCounts, &
  !$OMP   RadiationTest, ConservationTest, SourceTest, &
  !$OMP   ActiveMatter, Enabled, EmAbECIso, BoundMuon, &
  !$OMP   GroupHasPair, GroupHasFlavor, &
  !$OMP   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
  !$OMP   HaveMuE, HaveMuM, HaveMuNP, LastHaveMuM, ReuseNonMuon, ReuseMuon, &
  !$OMP   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
  !$OMP   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, &
  !$OMP   HasAnyFlavScat, &
  !$OMP   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
  !$OMP   T, Ye, Ym, E, V, &
  !$OMP   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, &
  !$OMP   LastCoeffYp, LastCoeffMuM, &
  !$OMP   MuE, MuM, MuN, MuP, MuonPairCap, &
  !$OMP   kT, T_MeV, Log10T, &
  !$OMP   dMatter, dLim_Moments, dLim_Cap, &
  !$OMP   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, &
  !$OMP   RadResNorm, &
  !$OMP   H_Res, H_Scale, G_Res, G_Scale, &
  !$OMP   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
  !$ACC   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
  !$ACC   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics, ChargeSign_ES, &
  !$ACC   NF_RawIn, DI_Est, W2_Node, W3_Node, &
  !$ACC   dNF_Lim, &
  !$ACC   U_FP, G_FP, F_FP, Scale_FP, &
  !$ACC   GVEC, FVEC, U_Base, dU_Try, &
  !$ACC   LS_A, LS_B, Alpha_FP, &
  !$ACC   dNF, Source, &
  !$ACC   dDI, DI_Uncapped, DI_Capped, &
  !$ACC   Dnu_Map, dNF_Map, &
  !$ACC   dDnu_Map, dF_Map, dNF_dDnu, &
  !$ACC   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, &
  !$ACC   dNF_Cap, &
  !$ACC   Prod, Relax, AngDamp, Damp, RadRes, &
  !$ACC   NF_In, DI_In, InitC2P_Res, &
  !$ACC   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
  !$ACC   dDnu_Eq, Inu, Log_F0, &
  !$ACC   Log_OneMinusF0, EqIsZero, &
  !$ACC   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
  !$ACC   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
  !$ACC   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
  !$ACC   SigmaByProc, SpecSrcByProc, &
  !$ACC   FamilyNode, BreakNode, BreakAtCap, InSterbenz, &
  !$ACC   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
  !$ACC   PairWeight, Dnu_Work, dDnu_Work, &
  !$ACC   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, &
  !$ACC   OneMinusDnu_Flav, &
  !$ACC   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, &
  !$ACC   ChargeSlope, FlavBreakPt, &
  !$ACC   PointStatus, NeedEval, StageError, IterCount, &
  !$ACC   EnergyPairError, EnergyNodeError, NodeError, NodePartial, &
  !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
  !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
  !$ACC   StepWasInitialHistory, StepKeepMapState, &
  !$ACC   StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
  !$ACC   StepRefLeptonRes, StepRefLeptonInv, &
  !$ACC   LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
  !$ACC   LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
  !$ACC   LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
  !$ACC   LepProbeScalars, LepSMuTry, LepLambda, &
  !$ACC   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
  !$ACC   StatusCode, StageCode, ReasonCode, WorkCounts, &
  !$ACC   RadiationTest, ConservationTest, SourceTest, &
  !$ACC   ActiveMatter, Enabled, EmAbECIso, BoundMuon, &
  !$ACC   GroupHasPair, GroupHasFlavor, &
  !$ACC   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
  !$ACC   HaveMuE, HaveMuM, HaveMuNP, LastHaveMuM, ReuseNonMuon, ReuseMuon, &
  !$ACC   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
  !$ACC   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, &
  !$ACC   HasAnyFlavScat, &
  !$ACC   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
  !$ACC   T, Ye, Ym, E, V, &
  !$ACC   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, &
  !$ACC   LastCoeffYp, LastCoeffMuM, &
  !$ACC   MuE, MuM, MuN, MuP, MuonPairCap, &
  !$ACC   kT, T_MeV, Log10T, &
  !$ACC   dMatter, dLim_Moments, dLim_Cap, &
  !$ACC   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, &
  !$ACC   RadResNorm, &
  !$ACC   H_Res, H_Scale, G_Res, G_Scale, &
  !$ACC   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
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
    ! Spectral 4*nES (12 arrays), 3*nES (2 arrays), 1*nES (21 arrays)
    RealCount = RealCount + ( 12_INT64 * 4_INT64 + 2_INT64 * 3_INT64 + 21_INT64 ) * nES64
    ! Combined rate matrices: TotalScat (2*nE^2*nS) + TotalPair (2*nE^2*nF)
    RealCount = RealCount + 2_INT64 * nE64 * nE64 * ( nS64 + nF64 )
    ! Breakpoint tables (3 families): 3*(3*nBreak + 1) + per-point scalars (~169)
    RealCount = RealCount + 3_INT64 * ( 3_INT64 * nBreak64 + 1_INT64 ) + 169_INT64
    IF ( nSpecies >= 4 ) THEN
      ! FlavorGain/Loss (12*nE^2) + TotalFlavorScat (4*nE^2) + flavor scratch (11*nES + 2*nBreak+2)
      RealCount = RealCount + 16_INT64 * nE64 * nE64 + 11_INT64 * nES64 + 2_INT64 * nBreak64 + 2_INT64
    END IF
    IF ( CollectProcessSources ) THEN
      RealCount = RealCount + 6_INT64 * nE64 * nE64 * ( nS64 + nF64 ) + 5_INT64 * INT( nC, INT64 ) * nES64
    END IF
    ! Integer/logical metadata + GPU error and node-partial reduction scratch (35*nES + 8*nE reals)
    RealCount = RealCount + 35_INT64 * nES64 + 8_INT64 * nE64 + 64_INT64
    IntCount  = nE64 * nE64 + 3_INT64 * nE64 + 2_INT64 * nES64 + 6_INT64 * nBreak64 + 6_INT64 * nE64 + 320_INT64
    EstimateBalancedSolverBytesPerPoint = 8_INT64 * RealCount + 4_INT64 * IntCount
  END FUNCTION EstimateBalancedSolverBytesPerPoint


  SUBROUTINE InitializeBalancedSolverStorage &
    ( nE_G, nSpecies, HistoryLength, nX_P, CollectProcessSources, Error )
    ! Allocate and GPU-map all per-point balanced solver scratch arrays once.
    ! Subsequent calls with matching dimensions and sufficient nX_P are no-ops.
    INTEGER, INTENT(in)  :: nE_G, nSpecies, HistoryLength, nX_P
    LOGICAL, INTENT(in)  :: CollectProcessSources
    INTEGER, INTENT(out) :: Error

    INTEGER :: nES, nVariables, nColumns, nFamilies, MaxFamNodes_Loc, nBreak
    INTEGER :: nDiagnosticNodes, nDiagnosticPoints, nMuonPoints
    INTEGER :: iStat, iES, iS
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nE_G < 1 .OR. HistoryLength < 1 .OR. nX_P < 1 ) RETURN
    IF ( nSpecies /= 2 .AND. nSpecies /= 6 ) RETURN
    nES = nE_G * nSpecies
    IF ( nES > nMaxEnergySpeciesNodes ) RETURN

    nMuonPoints = MERGE( nX_P, 1, nSpecies >= 4 )
    NeedAlloc = .NOT. SolverInitialized &
      .OR. nE_G_Mod /= nE_G .OR. nSpecies_Mod /= nSpecies &
      .OR. nHist_FP /= HistoryLength .OR. nX_P_Mod < nX_P &
      .OR. nMuonPts < nMuonPoints &
      .OR. ( CollectProcessSources .AND. .NOT. HasDiagnostics )

    IF ( .NOT. NeedAlloc ) THEN
      Error = 0
      RETURN
    END IF

    CALL FinalizeBalancedSolverStorage()

    nFamilies      = nSpecies / 2
    nVariables     = nConservedMoments * nES + nActiveFamilies + nVectorComponents
    nColumns       = MAX( 1, HistoryLength - 1 )
    MaxFamNodes_Loc = 2 * nE_G
    nBreak         = 2 * MaxFamNodes_Loc + 1
    IF ( CollectProcessSources ) THEN
      nDiagnosticNodes  = nES
      nDiagnosticPoints = nX_P
    ELSE
      nDiagnosticNodes  = 1
      nDiagnosticPoints = 1
    END IF

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    ALLOCATE( EnergyPairError(nE_G,nE_G,nX_P), EnergyNodeError(3,nE_G,nX_P), &
              NodeError(nES,nX_P), NodeIterCount(nES,nX_P), NodePartial(35,nES,nX_P), &
              NeedPrimitiveRecovery(nX_P), NeedC2PCheck(nX_P), NeedPairCorrection(nX_P), &
              StepPhaseActive(nX_P), StepFailReason(nX_P), StepPointError(nX_P), &
              StepRefLeptonTest(nTotalFamilies,nX_P), &
              StepWasInitialHistory(nX_P), StepKeepMapState(nX_P), &
              StepFraction(nX_P), StepTempGuess(nX_P), StepBetaNorm(nX_P), StepCoeffFraction(nX_P), &
              StepRefLeptonRes(nTotalFamilies,nX_P), StepRefLeptonInv(nTotalFamilies,nX_P), &
              LepErr(nX_P), LepReason(nX_P), LepFamilyCount(nTotalFamilies,nX_P), &
              LepGroupState(nX_P), LepProbeStage(nX_P), LepProbeIdx(4,nX_P), LepBreakFin(nX_P), &
              LepProbeFlags(4,nX_P), FlavorOverflow_Cached(2,nFlavorChannels,nMuonPoints), &
              FlavRowSum(nE_G,2,4,nMuonPoints), FlavorBound_Cached(2,nFlavorChannels,nMuonPoints), &
              LepMuonWeights(8,nX_P), LepScaledFlavorW(nX_P), LepFamilyCharge(nTotalFamilies,nX_P), &
              LepSFamily(nTotalFamilies,nX_P), LepSrcCorr(nTotalFamilies,nX_P), &
              LepChargeParam(nTotalFamilies,nX_P), &
              LepProbeScalars(15,nX_P), LepSMuTry(nX_P), LepLambda(2,3,nX_P), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Error = 5
      RETURN
    END IF
#endif

    ALLOCATE( &
      ChargeSign_ES(nES), &
      NF_RawIn(4,nES,nX_P), DI_Est(4,nES,nX_P), &
      W2_Node(nES,nX_P), W3_Node(nES,nX_P), dNF_Lim(4,nES,nX_P), &
      U_FP(nVariables,nX_P), G_FP(nVariables,nX_P), F_FP(nVariables,nX_P), &
        Scale_FP(nVariables,nX_P), &
      GVEC(nVariables,HistoryLength,nX_P), FVEC(nVariables,HistoryLength,nX_P), &
      U_Base(nVariables,nX_P), dU_Try(nVariables,nX_P), &
      LS_A(nVariables,nColumns,nX_P), LS_B(nVariables,nX_P), &
        Alpha_FP(HistoryLength,nX_P), &
      dNF(4,nES,nX_P), Source(4,nES,nX_P), &
      dDI(4,nES,nX_P), DI_Uncapped(4,nES,nX_P), DI_Capped(4,nES,nX_P), &
      Dnu_Map(nES,nX_P), dNF_Map(4,nES,nX_P), &
      dDnu_Map(nES,nX_P), dF_Map(3,nES,nX_P), dNF_dDnu(4,nES,nX_P), &
      dDnu_Eq_Map(nES,nX_P), dN_dDnu(nES,nX_P), dDnu_Corr(nES,nX_P), &
      dNF_Cap(4,nES,nX_P), &
      Prod(nES,nX_P), Relax(nES,nX_P), AngDamp(nES,nX_P), &
      Damp(4,nES,nX_P), RadRes(4,nES,nX_P), &
      NF_In(4,nES,nX_P), DI_In(4,nES,nX_P), &
      InitC2P_Res(4,nES,nX_P), &
      Dnu(nES,nX_P), OneMinusDnu(nES,nX_P), Dnu_0_Node(nES,nX_P), OneMinusDnu_0(nES,nX_P), &
      dDnu_Eq(nES,nX_P), Inu(3,nES,nX_P), &
      Log_F0(nES,nX_P), Log_OneMinusF0(nES,nX_P), EqIsZero(nES,nX_P), &
      Chi(nES,nX_P), Sigma(nES,nX_P), &
      ScatGain(nE_G,nE_G,nSpecies,nScatteringChannels,nDiagnosticPoints), &
      ScatLoss(nE_G,nE_G,nSpecies,nScatteringChannels,nDiagnosticPoints), &
      PairGain(nE_G,nE_G,nFamilies,nPairChannels,nDiagnosticPoints), &
      PairLoss(nE_G,nE_G,nFamilies,nPairChannels,nDiagnosticPoints), &
      FlavorGain(nE_G,nE_G,2,nFlavorChannels,nMuonPoints), &
      FlavorLoss(nE_G,nE_G,2,nFlavorChannels,nMuonPoints), &
      TotalScatGain(nE_G,nE_G,nSpecies,nX_P), &
      TotalScatLoss(nE_G,nE_G,nSpecies,nX_P), &
      TotalPairGain(nE_G,nE_G,nFamilies,nX_P), &
      TotalPairLoss(nE_G,nE_G,nFamilies,nX_P), &
      TotalFlavScatGain(nE_G,nE_G,2,nMuonPoints), &
      TotalFlavScatLoss(nE_G,nE_G,2,nMuonPoints), &
      SigmaByProc(nDiagnosticNodes,nC,nDiagnosticPoints), &
      SpecSrcByProc(4,nDiagnosticNodes,nC,nDiagnosticPoints), &
      FamilyNode(MaxFamNodes_Loc,nTotalFamilies,nX_P), BreakNode(nBreak,nTotalFamilies,nX_P), &
      BreakAtCap(nBreak,nTotalFamilies,nX_P), InSterbenz(nES,nX_P), &
      NodeDir(nES,nX_P), NodeWeight(nES,nX_P), &
      Dnu_Cap(nES,nX_P), dDnu_Eq_Cap(nES,nX_P), &
      PairWeight(nES,nX_P), Dnu_Work(nES,nX_P), dDnu_Work(nES,nX_P), &
      Dnu_Lo(nES,nMuonPoints), Dnu_Hi(nES,nMuonPoints), dDnu_Seg(nES,nMuonPoints), &
      dDnu_Eq_Flav(nES,nMuonPoints), OneMinusDnu_Flav(nES,nMuonPoints), &
      Dnu_0_Coeff(3,nES,nMuonPoints), CoeffCorr(3,nES,nMuonPoints), &
      BreakPt(nBreak,nTotalFamilies,nX_P), ChargeVal(nBreak,nTotalFamilies,nX_P), &
      ChargeSlope(nBreak+1,nTotalFamilies,nX_P), &
      FlavBreakPt(2*nBreak+2,nMuonPoints), &
      PointStatus(nX_P), NeedEval(nX_P), StageError(nX_P), IterCount(nX_P), &
      nGroups(nX_P), SpeciesGroup(nMaxSpecies,nX_P), &
      GroupSpeciesCount(nMaxSpecies,nX_P), GroupSpecies(nMaxSpecies,nMaxSpecies,nX_P), &
      nHistPt(nX_P), &
      StatusCode(nX_P), StageCode(nX_P), ReasonCode(nX_P), WorkCounts(nWorkCounts,nX_P), &
      RadiationTest(4,6,nX_P), ConservationTest(7,nX_P), SourceTest(7,nX_P), &
      ActiveMatter(6,nX_P), Enabled(nCollisionProcesses,nX_P), &
      EmAbECIso(4,nX_P), BoundMuon(nX_P), &
      GroupHasPair(nMaxSpecies,nX_P), GroupHasFlavor(nMaxSpecies,nX_P), &
      HasGuessT(nX_P), InitEval(nX_P), AcceptReady(nX_P), &
        HaveCoeffState(nX_P), &
      HaveMuE(nX_P), HaveMuM(nX_P), HaveMuNP(nX_P), LastHaveMuM(nX_P), &
      ReuseNonMuon(nX_P), ReuseMuon(nX_P), &
      ValuesReady(nX_P), Dnu_0_Ready(nX_P), RatesReady(nX_P), ActualCoeffs(nX_P), &
      PreserveIMDProd(nX_P), HasCombined(nX_P), &
      HasAnyScat(nX_P), HasAnyPair(nX_P), HasAnyFlavScat(nX_P), &
      D_old(nX_P), T_old(nX_P), Ye_old(nX_P), Ym_old(nX_P), E_old(nX_P), &
        V_old(3,nX_P), &
      T(nX_P), Ye(nX_P), Ym(nX_P), E(nX_P), &
        V(3,nX_P), &
      T_Guess(nX_P), LastCoeffT(nX_P), LastCoeffYe(nX_P), &
        LastCoeffYm(nX_P), &
      LastCoeffYp(nX_P), LastCoeffMuM(nX_P), &
      MuE(nX_P), MuM(nX_P), MuN(nX_P), MuP(nX_P), MuonPairCap(nX_P), &
      kT(nX_P), T_MeV(nX_P), Log10T(nX_P), &
      dMatter(6,nX_P), dLim_Moments(7,nX_P), dLim_Cap(7,nX_P), &
      InitRadNorm(6,nX_P), FirstRadScale(6,nX_P), FamilySource(3,nX_P), &
      SpeciesScale(6,nX_P), RadResNorm(4,6,nX_P), &
      H_Res(7,nX_P), H_Scale(7,nX_P), G_Res(7,nX_P), &
        G_Scale(7,nX_P), &
      MuonDestr(2,nX_P), ConservedSrc(7,nX_P), SourceInv(7,nX_P), &
      SourceByProc(7,nC,nDiagnosticPoints), STAT=iStat )
    IF ( iStat /= 0 ) THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      DEALLOCATE( EnergyPairError, EnergyNodeError, NodeError, NodeIterCount, NodePartial, &
                  NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
                  StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
                  StepWasInitialHistory, StepKeepMapState, &
                  StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
                  StepRefLeptonRes, StepRefLeptonInv, &
                  LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
                  LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
                  LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
                  LepProbeScalars, LepSMuTry, LepLambda )
#endif
      Error = 5
      RETURN
    END IF

    DO iES = 1, nES
      iS = ( iES - 1 ) / nE_G + 1
      ChargeSign_ES(iES) = MERGE( One, -One, MOD( iS, 2 ) == 1 )
    END DO

    nE_G_Mod           = nE_G
    nSpecies_Mod       = nSpecies
    nFamilies_Mod      = nFamilies
    nES_Mod            = nES
    nVar_FP     = nVariables
    nHist_FP       = HistoryLength
    nCol_FP       = nColumns
    nX_P_Mod           = nX_P
    nMuonPts    = nMuonPoints
    FamilyOffset   = nConservedMoments * nES
    MomentumOffset = FamilyOffset + nActiveFamilies
    MaxFamilyNodes = MaxFamNodes_Loc
    nBreakpoints_Max   = nBreak
    HasDiagnostics = CollectProcessSources
    SolverInitialized    = .TRUE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
    !$OMP   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
    !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
    !$OMP TARGET ENTER DATA MAP( to: ChargeSign_ES )
    !$OMP TARGET ENTER DATA MAP( alloc: &
    !$OMP   NF_RawIn, DI_Est, W2_Node, W3_Node, &
    !$OMP   dNF_Lim, &
    !$OMP   U_FP, G_FP, F_FP, Scale_FP, &
    !$OMP   GVEC, FVEC, U_Base, dU_Try, &
    !$OMP   LS_A, LS_B, Alpha_FP, &
    !$OMP   dNF, Source, &
    !$OMP   dDI, DI_Uncapped, DI_Capped, &
    !$OMP   Dnu_Map, dNF_Map, &
    !$OMP   dDnu_Map, dF_Map, dNF_dDnu, &
    !$OMP   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, &
    !$OMP   dNF_Cap, &
    !$OMP   Prod, Relax, AngDamp, Damp, RadRes, &
    !$OMP   NF_In, DI_In, InitC2P_Res, &
    !$OMP   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$OMP   dDnu_Eq, Inu, &
    !$OMP   Log_F0, Log_OneMinusF0, EqIsZero, &
    !$OMP   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
    !$OMP   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
    !$OMP   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
    !$OMP   SigmaByProc, SpecSrcByProc, &
    !$OMP   FamilyNode, BreakNode, BreakAtCap, InSterbenz, &
    !$OMP   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$OMP   PairWeight, Dnu_Work, dDnu_Work, &
    !$OMP   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, &
    !$OMP   OneMinusDnu_Flav, &
    !$OMP   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, &
    !$OMP   ChargeSlope, FlavBreakPt, &
    !$OMP   PointStatus, NeedEval, StageError, IterCount, &
    !$OMP   EnergyPairError, EnergyNodeError, NodeError, NodePartial, &
    !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$OMP   StepWasInitialHistory, StepKeepMapState, &
    !$OMP   StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
    !$OMP   StepRefLeptonRes, StepRefLeptonInv, &
    !$OMP   LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
    !$OMP   LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
    !$OMP   LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
    !$OMP   LepProbeScalars, LepSMuTry, LepLambda, &
    !$OMP   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
    !$OMP   StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$OMP   RadiationTest, ConservationTest, SourceTest, &
    !$OMP   ActiveMatter, Enabled, EmAbECIso, BoundMuon, &
    !$OMP   GroupHasPair, GroupHasFlavor, &
    !$OMP   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$OMP   HaveMuE, HaveMuM, HaveMuNP, LastHaveMuM, ReuseNonMuon, &
    !$OMP   ReuseMuon, &
    !$OMP   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$OMP   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, &
    !$OMP   HasAnyFlavScat, &
    !$OMP   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$OMP   T, Ye, Ym, E, V, &
    !$OMP   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, &
    !$OMP   LastCoeffYp, LastCoeffMuM, &
    !$OMP   MuE, MuM, MuN, MuP, MuonPairCap, &
    !$OMP   kT, T_MeV, Log10T, &
    !$OMP   dMatter, dLim_Moments, dLim_Cap, &
    !$OMP   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, &
    !$OMP   RadResNorm, &
    !$OMP   H_Res, H_Scale, G_Res, G_Scale, &
    !$OMP   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
    !$ACC   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
    !$ACC   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
    !$ACC ENTER DATA COPYIN( ChargeSign_ES )
    !$ACC ENTER DATA CREATE( &
    !$ACC   NF_RawIn, DI_Est, W2_Node, W3_Node, &
    !$ACC   dNF_Lim, &
    !$ACC   U_FP, G_FP, F_FP, Scale_FP, &
    !$ACC   GVEC, FVEC, U_Base, dU_Try, &
    !$ACC   LS_A, LS_B, Alpha_FP, &
    !$ACC   dNF, Source, &
    !$ACC   dDI, DI_Uncapped, DI_Capped, &
    !$ACC   Dnu_Map, dNF_Map, &
    !$ACC   dDnu_Map, dF_Map, dNF_dDnu, &
    !$ACC   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, &
    !$ACC   dNF_Cap, &
    !$ACC   Prod, Relax, AngDamp, Damp, RadRes, &
    !$ACC   NF_In, DI_In, InitC2P_Res, &
    !$ACC   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$ACC   dDnu_Eq, Inu, &
    !$ACC   Log_F0, Log_OneMinusF0, EqIsZero, &
    !$ACC   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
    !$ACC   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
    !$ACC   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
    !$ACC   SigmaByProc, SpecSrcByProc, &
    !$ACC   FamilyNode, BreakNode, BreakAtCap, InSterbenz, &
    !$ACC   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$ACC   PairWeight, Dnu_Work, dDnu_Work, &
    !$ACC   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, &
    !$ACC   OneMinusDnu_Flav, &
    !$ACC   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, &
    !$ACC   ChargeSlope, FlavBreakPt, &
    !$ACC   PointStatus, NeedEval, StageError, IterCount, &
    !$ACC   EnergyPairError, EnergyNodeError, NodeError, NodePartial, &
    !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$ACC   StepWasInitialHistory, StepKeepMapState, &
    !$ACC   StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
    !$ACC   StepRefLeptonRes, StepRefLeptonInv, &
    !$ACC   LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
    !$ACC   LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
    !$ACC   LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
    !$ACC   LepProbeScalars, LepSMuTry, LepLambda, &
    !$ACC   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
    !$ACC   StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$ACC   RadiationTest, ConservationTest, SourceTest, &
    !$ACC   ActiveMatter, Enabled, EmAbECIso, BoundMuon, &
    !$ACC   GroupHasPair, GroupHasFlavor, &
    !$ACC   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$ACC   HaveMuE, HaveMuM, HaveMuNP, LastHaveMuM, ReuseNonMuon, &
    !$ACC   ReuseMuon, &
    !$ACC   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$ACC   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, &
    !$ACC   HasAnyFlavScat, &
    !$ACC   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$ACC   T, Ye, Ym, E, V, &
    !$ACC   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, &
    !$ACC   LastCoeffYp, LastCoeffMuM, &
    !$ACC   MuE, MuM, MuN, MuP, MuonPairCap, &
    !$ACC   kT, T_MeV, Log10T, &
    !$ACC   dMatter, dLim_Moments, dLim_Cap, &
    !$ACC   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, &
    !$ACC   RadResNorm, &
    !$ACC   H_Res, H_Scale, G_Res, G_Scale, &
    !$ACC   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#endif

    Error = 0
  END SUBROUTINE InitializeBalancedSolverStorage


  SUBROUTINE FinalizeBalancedSolverStorage()
    ! Release GPU device mappings and host allocations for balanced solver scratch.
    IF ( .NOT. SolverInitialized ) RETURN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( release: &
    !$OMP   ChargeSign_ES, &
    !$OMP   NF_RawIn, DI_Est, W2_Node, W3_Node, &
    !$OMP   dNF_Lim, &
    !$OMP   U_FP, G_FP, F_FP, Scale_FP, &
    !$OMP   GVEC, FVEC, U_Base, dU_Try, &
    !$OMP   LS_A, LS_B, Alpha_FP, &
    !$OMP   dNF, Source, &
    !$OMP   dDI, DI_Uncapped, DI_Capped, &
    !$OMP   Dnu_Map, dNF_Map, &
    !$OMP   dDnu_Map, dF_Map, dNF_dDnu, &
    !$OMP   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, &
    !$OMP   dNF_Cap, &
    !$OMP   Prod, Relax, AngDamp, Damp, RadRes, &
    !$OMP   NF_In, DI_In, InitC2P_Res, &
    !$OMP   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$OMP   dDnu_Eq, Inu, &
    !$OMP   Log_F0, Log_OneMinusF0, EqIsZero, &
    !$OMP   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
    !$OMP   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
    !$OMP   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
    !$OMP   SigmaByProc, SpecSrcByProc, &
    !$OMP   FamilyNode, BreakNode, BreakAtCap, InSterbenz, &
    !$OMP   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$OMP   PairWeight, Dnu_Work, dDnu_Work, &
    !$OMP   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, &
    !$OMP   OneMinusDnu_Flav, &
    !$OMP   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, &
    !$OMP   ChargeSlope, FlavBreakPt, &
    !$OMP   PointStatus, NeedEval, StageError, IterCount, &
    !$OMP   EnergyPairError, EnergyNodeError, NodeError, NodePartial, &
    !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$OMP   StepWasInitialHistory, StepKeepMapState, &
    !$OMP   StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
    !$OMP   StepRefLeptonRes, StepRefLeptonInv, &
    !$OMP   LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
    !$OMP   LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
    !$OMP   LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
    !$OMP   LepProbeScalars, LepSMuTry, LepLambda, &
    !$OMP   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
    !$OMP   StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$OMP   RadiationTest, ConservationTest, SourceTest, &
    !$OMP   ActiveMatter, Enabled, EmAbECIso, BoundMuon, &
    !$OMP   GroupHasPair, GroupHasFlavor, &
    !$OMP   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$OMP   HaveMuE, HaveMuM, HaveMuNP, LastHaveMuM, ReuseNonMuon, &
    !$OMP   ReuseMuon, &
    !$OMP   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$OMP   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, &
    !$OMP   HasAnyFlavScat, &
    !$OMP   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$OMP   T, Ye, Ym, E, V, &
    !$OMP   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, &
    !$OMP   LastCoeffYp, LastCoeffMuM, &
    !$OMP   MuE, MuM, MuN, MuP, MuonPairCap, &
    !$OMP   kT, T_MeV, Log10T, &
    !$OMP   dMatter, dLim_Moments, dLim_Cap, &
    !$OMP   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, &
    !$OMP   RadResNorm, &
    !$OMP   H_Res, H_Scale, G_Res, G_Scale, &
    !$OMP   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA DELETE( &
    !$ACC   ChargeSign_ES, &
    !$ACC   NF_RawIn, DI_Est, W2_Node, W3_Node, &
    !$ACC   dNF_Lim, &
    !$ACC   U_FP, G_FP, F_FP, Scale_FP, &
    !$ACC   GVEC, FVEC, U_Base, dU_Try, &
    !$ACC   LS_A, LS_B, Alpha_FP, &
    !$ACC   dNF, Source, &
    !$ACC   dDI, DI_Uncapped, DI_Capped, &
    !$ACC   Dnu_Map, dNF_Map, &
    !$ACC   dDnu_Map, dF_Map, dNF_dDnu, &
    !$ACC   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, &
    !$ACC   dNF_Cap, &
    !$ACC   Prod, Relax, AngDamp, Damp, RadRes, &
    !$ACC   NF_In, DI_In, InitC2P_Res, &
    !$ACC   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$ACC   dDnu_Eq, Inu, &
    !$ACC   Log_F0, Log_OneMinusF0, EqIsZero, &
    !$ACC   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
    !$ACC   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
    !$ACC   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
    !$ACC   SigmaByProc, SpecSrcByProc, &
    !$ACC   FamilyNode, BreakNode, BreakAtCap, InSterbenz, &
    !$ACC   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$ACC   PairWeight, Dnu_Work, dDnu_Work, &
    !$ACC   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, &
    !$ACC   OneMinusDnu_Flav, &
    !$ACC   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, &
    !$ACC   ChargeSlope, FlavBreakPt, &
    !$ACC   PointStatus, NeedEval, StageError, IterCount, &
    !$ACC   EnergyPairError, EnergyNodeError, NodeError, NodePartial, &
    !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$ACC   StepWasInitialHistory, StepKeepMapState, &
    !$ACC   StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
    !$ACC   StepRefLeptonRes, StepRefLeptonInv, &
    !$ACC   LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
    !$ACC   LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
    !$ACC   LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
    !$ACC   LepProbeScalars, LepSMuTry, LepLambda, &
    !$ACC   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
    !$ACC   StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$ACC   RadiationTest, ConservationTest, SourceTest, &
    !$ACC   ActiveMatter, Enabled, EmAbECIso, BoundMuon, &
    !$ACC   GroupHasPair, GroupHasFlavor, &
    !$ACC   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$ACC   HaveMuE, HaveMuM, HaveMuNP, LastHaveMuM, ReuseNonMuon, &
    !$ACC   ReuseMuon, &
    !$ACC   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$ACC   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, &
    !$ACC   HasAnyFlavScat, &
    !$ACC   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$ACC   T, Ye, Ym, E, V, &
    !$ACC   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, &
    !$ACC   LastCoeffYp, LastCoeffMuM, &
    !$ACC   MuE, MuM, MuN, MuP, MuonPairCap, &
    !$ACC   kT, T_MeV, Log10T, &
    !$ACC   dMatter, dLim_Moments, dLim_Cap, &
    !$ACC   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, &
    !$ACC   RadResNorm, &
    !$ACC   H_Res, H_Scale, G_Res, G_Scale, &
    !$ACC   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#endif

    DEALLOCATE( &
      ChargeSign_ES, &
      NF_RawIn, DI_Est, W2_Node, W3_Node, &
        dNF_Lim, &
      U_FP, G_FP, F_FP, Scale_FP, &
      GVEC, FVEC, U_Base, dU_Try, &
      LS_A, LS_B, Alpha_FP, &
      dNF, Source, &
      dDI, DI_Uncapped, DI_Capped, &
      Dnu_Map, dNF_Map, &
      dDnu_Map, dF_Map, dNF_dDnu, &
      dDnu_Eq_Map, dN_dDnu, dDnu_Corr, &
      dNF_Cap, &
      Prod, Relax, AngDamp, Damp, RadRes, &
      NF_In, DI_In, InitC2P_Res, &
      Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
      dDnu_Eq, Inu, Log_F0, &
        Log_OneMinusF0, EqIsZero, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
      FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
      TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
      SigmaByProc, SpecSrcByProc, &
      FamilyNode, BreakNode, BreakAtCap, InSterbenz, &
      NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
      PairWeight, Dnu_Work, dDnu_Work, &
      Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, OneMinusDnu_Flav, &
      Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, &
        ChargeSlope, FlavBreakPt, &
      PointStatus, NeedEval, StageError, IterCount, &
      nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
      StatusCode, StageCode, ReasonCode, WorkCounts, &
      RadiationTest, ConservationTest, SourceTest, &
      ActiveMatter, Enabled, EmAbECIso, BoundMuon, &
      GroupHasPair, GroupHasFlavor, &
      HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
      HaveMuE, HaveMuM, HaveMuNP, LastHaveMuM, ReuseNonMuon, ReuseMuon, &
      ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
      PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
      T, Ye, Ym, E, V, &
      T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, &
      LastCoeffYp, LastCoeffMuM, &
      MuE, MuM, MuN, MuP, MuonPairCap, &
      kT, T_MeV, Log10T, &
      dMatter, dLim_Moments, dLim_Cap, &
      InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, &
        RadResNorm, &
      H_Res, H_Scale, G_Res, G_Scale, &
      MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    DEALLOCATE( EnergyPairError, EnergyNodeError, NodeError, NodeIterCount, NodePartial, &
                NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
                StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
                StepWasInitialHistory, StepKeepMapState, &
                StepFraction, StepTempGuess, StepBetaNorm, StepCoeffFraction, &
                StepRefLeptonRes, StepRefLeptonInv, &
                LepErr, LepReason, LepFamilyCount, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
                LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
                LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
                LepProbeScalars, LepSMuTry, LepLambda )
#endif

    SolverInitialized    = .FALSE.
    nE_G_Mod           = 0
    nSpecies_Mod       = 0
    nFamilies_Mod      = 0
    nES_Mod            = 0
    nVar_FP     = 0
    nHist_FP       = 0
    nCol_FP       = 0
    nX_P_Mod           = 0
    nMuonPts    = 0
    HasDiagnostics = .FALSE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO( SolverInitialized, nE_G_Mod, nSpecies_Mod, nES_Mod, nX_P_Mod, &
    !$OMP   nMuonPts, HasDiagnostics )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( SolverInitialized, nE_G_Mod, nSpecies_Mod, nES_Mod, nX_P_Mod, &
    !$ACC   nMuonPts, HasDiagnostics )
#endif
  END SUBROUTINE FinalizeBalancedSolverStorage


  SUBROUTINE SetBalancedPointInput &
    ( iX, Active, D_In, T_In, Ye_In, Ym_In, E_In, V_In, &
      ActiveMatter_In, Enabled_In, EmAbECIso_In, BoundMuon_In )
    ! Populate per-point scalar inputs and masks before SolveNeutrinoMatterCoupling_Balanced_Batch.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX
    LOGICAL,  INTENT(in) :: Active
    REAL(DP), INTENT(in) :: D_In, T_In, Ye_In, Ym_In, E_In, V_In(3)
    LOGICAL,  INTENT(in) :: ActiveMatter_In(6), Enabled_In(nCollisionProcesses), EmAbECIso_In(4), BoundMuon_In

    IF ( .NOT. Active ) THEN
      PointStatus(iX) = 0
      NeedEval(iX)   = 0
      StageError(iX) = 0
      RETURN
    END IF

    PointStatus(iX)   = 1
    NeedEval(iX)     = 0
    StageError(iX)   = 0
    D_old(iX)         = D_In
    T_old(iX)         = T_In
    Ye_old(iX)        = Ye_In
    Ym_old(iX)        = Ym_In
    E_old(iX)         = E_In
    V_old(:,iX)       = V_In
    ActiveMatter(:,iX) = ActiveMatter_In
    Enabled(:,iX)    = Enabled_In
    EmAbECIso(:,iX)  = EmAbECIso_In
    BoundMuon(iX)    = BoundMuon_In
  END SUBROUTINE SetBalancedPointInput


  SUBROUTINE GetBalancedPointResult &
    ( iX, Accepted, StatusCode_Out, StageCode_Out, ReasonCode_Out, WorkCounts_Out, &
      T_Out, Ye_Out, Ym_Out, E_Out, V_Out, MatterTransfer, &
      LimitingMoments, InitialRadiationNorm, FirstRadiationScale, FamilySource_Out, &
      SpeciesScale_Out, RadiationNorm, RadiationTest_Out, &
      ConservationResidual, ConservationScale, ConservationTest_Out, &
      SourceResidual, SourceScale, SourceTest_Out )
    ! Read per-point acceptance status, physical state, transfers, and diagnostics
    ! after SolveNeutrinoMatterCoupling_Balanced_Batch or _Point.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: StatusCode_Out, StageCode_Out, ReasonCode_Out, WorkCounts_Out(nWorkCounts)
    REAL(DP), INTENT(out) :: T_Out, Ye_Out, Ym_Out, E_Out, V_Out(3), MatterTransfer(6)
    REAL(DP), INTENT(out) :: LimitingMoments(7), InitialRadiationNorm(6), FirstRadiationScale(6), FamilySource_Out(3)
    REAL(DP), INTENT(out) :: SpeciesScale_Out(6), RadiationNorm(4,6)
    INTEGER,  INTENT(out) :: RadiationTest_Out(4,6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    INTEGER,  INTENT(out) :: ConservationTest_Out(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScale(7)
    INTEGER,  INTENT(out) :: SourceTest_Out(7)

    Accepted             = ( PointStatus(iX) == 2 )
    StatusCode_Out           = StatusCode(iX)
    StageCode_Out               = StageCode(iX)
    ReasonCode_Out           = ReasonCode(iX)
    WorkCounts_Out           = WorkCounts(:,iX)
    T_Out                = T(iX)
    Ye_Out               = Ye(iX)
    Ym_Out               = Ym(iX)
    E_Out                = E(iX)
    V_Out                = V(:,iX)
    MatterTransfer       = dMatter(:,iX)
    LimitingMoments      = dLim_Moments(:,iX)
    InitialRadiationNorm = InitRadNorm(:,iX)
    FirstRadiationScale  = FirstRadScale(:,iX)
    FamilySource_Out         = FamilySource(:,iX)
    SpeciesScale_Out         = SpeciesScale(:,iX)
    RadiationNorm        = RadResNorm(:,:,iX)
    RadiationTest_Out        = RadiationTest(:,:,iX)
    ConservationResidual = H_Res(:,iX)
    ConservationScale    = H_Scale(:,iX)
    ConservationTest_Out     = ConservationTest(:,iX)
    SourceResidual       = G_Res(:,iX)
    SourceScale          = G_Scale(:,iX)
    SourceTest_Out           = SourceTest(:,iX)
  END SUBROUTINE GetBalancedPointResult


  SUBROUTINE GetBalancedPointAcceptedResult &
    ( iX, nSpeciesIn, Accepted, StatusCode_Out, UpdatesCount, &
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
    INTEGER,  INTENT(out) :: StatusCode_Out, UpdatesCount
    REAL(DP), INTENT(out) :: T_Out, Ye_Out, Ym_Out, E_Out, V_Out(3)
    REAL(DP), INTENT(out) :: MatterTransfer(6), LimitingMoments(7)
    REAL(DP), INTENT(out) :: FirstResOut, FinalResOut

    INTEGER  :: iS, iF
    REAL(DP) :: Denom, MaxRad

    Accepted     = ( PointStatus(iX) == 2 )
    StatusCode_Out   = StatusCode(iX)
    UpdatesCount = WorkCounts(iWork_Updates,iX)
    T_Out        = T(iX)
    Ye_Out       = Ye(iX)
    Ym_Out       = Ym(iX)
    E_Out        = E(iX)
    V_Out        = V(:,iX)
    MatterTransfer  = dMatter(:,iX)
    LimitingMoments = dLim_Moments(:,iX)

    FirstResOut = Zero
    FinalResOut = Zero
    DO iS = 1, nSpeciesIn
      Denom = FirstRadScale(iS,iX)
      IF ( Denom > Zero ) FirstResOut = MAX( FirstResOut, InitRadNorm(iS,iX) / Denom )
      Denom = SpeciesScale(iS,iX)
      IF ( Denom > Zero ) THEN
        MaxRad = Zero
        DO iF = 1, 4
          MaxRad = MAX( MaxRad, RadResNorm(iF,iS,iX) )
        END DO
        FinalResOut = MAX( FinalResOut, MaxRad / Denom )
      END IF
    END DO
  END SUBROUTINE GetBalancedPointAcceptedResult


  SUBROUTINE GetBalancedPointFailureResult &
    ( iX, StatusCode_Out, StageCode_Out, ReasonCode_Out, WorkCounts_Out, &
      RadiationNorm, ConservationResidual, ConservationScale, ConservationTest_Out, &
      SourceResidual, SourceScale, SourceTest_Out )
    ! Cold-path failure-diagnostic accessor invoked only when a point fails.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    INTEGER,  INTENT(out) :: StatusCode_Out, StageCode_Out, ReasonCode_Out, WorkCounts_Out(nWorkCounts)
    REAL(DP), INTENT(out) :: RadiationNorm(4,6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    INTEGER,  INTENT(out) :: ConservationTest_Out(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScale(7)
    INTEGER,  INTENT(out) :: SourceTest_Out(7)

    StatusCode_Out           = StatusCode(iX)
    StageCode_Out            = StageCode(iX)
    ReasonCode_Out           = ReasonCode(iX)
    WorkCounts_Out           = WorkCounts(:,iX)
    RadiationNorm        = RadResNorm(:,:,iX)
    ConservationResidual = H_Res(:,iX)
    ConservationScale    = H_Scale(:,iX)
    ConservationTest_Out     = ConservationTest(:,iX)
    SourceResidual       = G_Res(:,iX)
    SourceScale          = G_Scale(:,iX)
    SourceTest_Out           = SourceTest(:,iX)
  END SUBROUTINE GetBalancedPointFailureResult


  SUBROUTINE GetBalancedPointProcessMoments( iX, SourceByProcess )
    ! Host-only accessor for accepted per-process matter-moment source breakdown
    ! (kept out of GetBalancedPointResult to avoid 7x16 private arrays on GPU threads).
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC)

    IF ( HasDiagnostics ) THEN
      SourceByProcess = SourceByProc(:,:,iX)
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

    NF_RawIn(1,iES,iX) = N_In
    NF_RawIn(2,iES,iX) = F1_Ortho
    NF_RawIn(3,iES,iX) = F2_Ortho
    NF_RawIn(4,iES,iX) = F3_Ortho
    DI_Est(1,iES,iX)  = D_Est
    DI_Est(2,iES,iX)  = I1_Ortho
    DI_Est(3,iES,iX)  = I2_Ortho
    DI_Est(4,iES,iX)  = I3_Ortho
    W2_Node(iES,iX)       = NumWeight
    W3_Node(iES,iX)        = EnergyWeight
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

    OccOut         = Dnu(iES,iX)
    FluxOut(1)     = Inu(1,iES,iX)
    FluxOut(2)     = Inu(2,iES,iX)
    FluxOut(3)     = Inu(3,iES,iX)
    DepartureOut         = dDnu_Eq(iES,iX)
    TotalConservedIncrement = dNF(:,iES,iX) + dNF_Lim(:,iES,iX)
    ConservedInOut    = NF_RawIn(:,iES,iX)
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

    RadiationSource(1) = SpecSrcByProc(1,iES,iProcess,iX)
    RadiationSource(2) = SpecSrcByProc(2,iES,iProcess,iX)
    RadiationSource(3) = SpecSrcByProc(3,iES,iProcess,iX)
    RadiationSource(4) = SpecSrcByProc(4,iES,iProcess,iX)
  END SUBROUTINE GetBalancedPointProcessSource


  SUBROUTINE GetBalancedPointDiagnostics &
    ( iX, nES, nHist, nE_G, nFamilies, PrimitiveBefore, PrimitiveChangeLoc, PressBefore, ConservedChange, &
      Production, Relaxation, AngularDamp, RadiationResidual, IncomingConserved, IncomingPrimitive, &
      Dnu_0_Out, Vacancies, Chi_Out, PairGain_Out, PairLoss_Out, AndersonAlpha )
    ! Host-only diagnostic snapshot of point iX for SandBox replay tools.
    INTEGER,  INTENT(in)  :: iX, nES, nHist, nE_G, nFamilies
    REAL(DP), INTENT(out) :: PrimitiveBefore(4,nES), PrimitiveChangeLoc(4,nES), PressBefore(3,3,nES)
    REAL(DP), INTENT(out) :: ConservedChange(4,nES), Production(nES), Relaxation(nES)
    REAL(DP), INTENT(out) :: AngularDamp(nES), RadiationResidual(4,nES)
    REAL(DP), INTENT(out) :: IncomingConserved(4,nES), IncomingPrimitive(4,nES)
    REAL(DP), INTENT(out) :: Dnu_0_Out(nES), Vacancies(nES), Chi_Out(nES)
    REAL(DP), INTENT(out) :: PairGain_Out(nE_G,nE_G,nFamilies,nPairChannels), PairLoss_Out(nE_G,nE_G,nFamilies,nPairChannels)
    REAL(DP), INTENT(out) :: AndersonAlpha(nHist)

    INTEGER :: iES, iDiagnosticPoint, ErrLoc

    iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
    PrimitiveBefore    = DI_Uncapped(:,:,iX)
    PrimitiveChangeLoc = dDI(:,:,iX)
    DO iES = 1, nES
      CALL ComputeMinerboPressure_Scalar( DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), &
                                          PressBefore(:,:,iES), ErrLoc )
    END DO
    ConservedChange   = dNF(:,:,iX)
    Production        = Prod(:,iX)
    Relaxation        = Relax(:,iX)
    AngularDamp       = AngDamp(:,iX)
    RadiationResidual = RadRes(:,:,iX)
    IncomingConserved = NF_In(:,:,iX)
    IncomingPrimitive = DI_In(:,:,iX)
    Dnu_0_Out             = Dnu_0_Node(:,iX)
    Vacancies         = OneMinusDnu_0(:,iX)
    Chi_Out               = Chi(:,iX)
    IF ( HasDiagnostics ) THEN
      PairGain_Out = PairGain(:,:,:,:,iDiagnosticPoint)
      PairLoss_Out = PairLoss(:,:,:,:,iDiagnosticPoint)
    ELSE
      PairGain_Out = Zero
      PairLoss_Out = Zero
    END IF
    AndersonAlpha     = Alpha_FP(:,iX)
  END SUBROUTINE GetBalancedPointDiagnostics


  SUBROUTINE BalancedBatch_InitializeAll &
    ( nActive, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Initialize contiguous active chunk 1:nActive on GPU/CPU.
    INTEGER,  INTENT(in) :: nActive, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > nX_P_Mod ) RETURN
    CALL InitializeBalancedPoints_Range &
      ( 1, nActive, nE_G_Mod, nSpecies_Mod, dt, Cap, &
        InteractionsEnabled, CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
  END SUBROUTINE BalancedBatch_InitializeAll


  SUBROUTINE BalancedBatch_FinalizeAll( nActive, CollectProcessSources )
    ! Finalize all accepted points in 1:nActive (append within-stage limiting tallies
    ! on device; optional host-only per-process diagnostics on CPU builds).
    INTEGER, INTENT(in) :: nActive
    LOGICAL, INTENT(in) :: CollectProcessSources

    INTEGER :: nE_G, nS, nES, iX, iES, iC

    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > nX_P_Mod ) RETURN
    nE_G = nE_G_Mod
    nS   = nSpecies_Mod
    nES  = nE_G * nS
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) PRIVATE( iC ) FIRSTPRIVATE( nActive, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) PRIVATE( iC ) FIRSTPRIVATE( nActive, nES )
#endif
    DO iX = 1, nActive
      DO iES = 1, nES
        IF ( PointStatus(iX) /= 2 ) CYCLE
        DO iC = 1, nConservedMoments
          dNF_Lim(iC,iES,iX) = dNF_Lim(iC,iES,iX) + dNF_Cap(iC,iES,iX)
        END DO
        IF ( iES == 1 ) THEN
          DO iC = 1, 7
            dLim_Moments(iC,iX) = dLim_Moments(iC,iX) + dLim_Cap(iC,iX)
          END DO
        END IF
      END DO
    END DO
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    IF ( CollectProcessSources .AND. HasDiagnostics ) THEN
      DO iX = 1, nActive
        IF ( PointStatus(iX) == 0 ) CYCLE
        CALL CollectProcessDiagnostics_Host( iX, nE_G, nS )
      END DO
    END IF
#endif
  END SUBROUTINE BalancedBatch_FinalizeAll


  SUBROUTINE BalancedBatch_MarkWallExceeded( nActive )
    ! Mark all still-active points in 1:nActive as budget-exhausted on device.
    INTEGER, INTENT(in) :: nActive

    INTEGER :: iX

    IF ( .NOT. SolverInitialized .OR. nActive < 1 ) RETURN
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR FIRSTPRIVATE( nActive )
#endif
    DO iX = 1, nActive
      IF ( PointStatus(iX) == 1 ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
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

    INTEGER  :: nE_G, nS, nES, nUpperPairs, iX, iPair, iE1, iE2, iE3, iES, iN_E, iReaction, nNeedEval
    INTEGER  :: iDiagnosticPoint, iMuonPoint, StageErr, iRow, iCol, ErrReduce
    INTEGER  :: nPointPairs, iPointPair, nPointFlavors, iPointFlavor, iFlavor, iChiral
    INTEGER  :: nPairsFull, iPairFlat, nOverflow
    LOGICAL  :: NeedLogRatio, RowOverflow
    REAL(DP) :: BndScale, BndTerm, FlavorBoundLoc

    nStillActive = 0
    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > nX_P_Mod ) RETURN
    nE_G        = nE_G_Mod
    nS          = nSpecies_Mod
    nES         = nES_Mod
    nUpperPairs = ( nE_G * ( nE_G + 1 ) ) / 2
    nPairsFull  = nE_G * nE_G

    ! --- Recover primitive state (if needed), EOS T(E) & potentials, discrete Dnu_0_Node ---
    CALL RecoverStateAndEquilibrium_Range &
      ( 1, nActive, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
        MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval )

    IF ( nNeedEval > 0 ) THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      ! --- GPU Stage 1A: Zero 2D collision rate matrices and error scratch across all CUs ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) PRIVATE( iDiagnosticPoint, iMuonPoint ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE( iDiagnosticPoint, iMuonPoint ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iE2 = 1, nE_G
          DO iE1 = 1, nE_G
            EnergyPairError(iE1,iE2,iX) = 0
            IF ( NeedEval(iX) /= 1 ) CYCLE
            iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
            iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
            CALL ZeroCollisionMatrix_Pair &
              ( iX, iE1, iE2, CollectProcessSources, ReuseMuon(iX), Enabled(:,iX), &
                ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
                PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
                FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
                TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
                TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX) )
          END DO
        END DO
      END DO

      ! --- GPU Stage 1B: EmAb/EC/Iso lookups + conventional aligned-table cell setup (SPMD per point) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, CollectProcessSources )
#endif
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        CALL ComputeEmAbECIsoOpacities_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            T_old(iX), Ye_old(iX), CollectProcessSources, &
            ReuseNonMuon(iX), ReuseMuon(iX), &
            EmAbECIso(:,iX), Enabled(:,iX), Dnu_0_Node(:,iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr, SkipMatrixZero_Option=.TRUE. )
        IF ( StageErr == 0 ) THEN
          CALL PrepareConventionalRates_Point &
            ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), Log10T(iX), kT(iX), &
              HaveMuE(iX), HaveMuNP(iX), MuE(iX), MuN(iX), MuP(iX), Enabled(:,iX), StageErr )
        END IF
        StageError(iX) = StageErr
      END DO

      ! --- GPU Stage 1C: Per-node interior detailed-balance ratios across (iX, iES) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) PRIVATE( NeedLogRatio, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, nES, nS )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) PRIVATE( NeedLogRatio, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, nES, nS )
#endif
      DO iX = 1, nActive
        DO iES = 1, nES
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) THEN
            NodeError(iES,iX) = 0
            CYCLE
          END IF
          NeedLogRatio = BoundMuon(iX) .AND. ( nS >= 4 ) .AND. Enabled(iProc_IMD,iX)
          CALL ComputeEquilibriumRatios_Node &
            ( iX, iES, Dnu_0_Node(iES,iX), OneMinusDnu_0(iES,iX), EqIsZero(iES,iX), &
              NeedLogRatio, StageErr )
          NodeError(iES,iX) = StageErr
        END DO
      END DO

      ! --- GPU Stage 1D: NNS and legacy NES upper-triangle evaluation & assembly ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$OMP FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$ACC FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iPair = 1, nUpperPairs
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          CALL EvaluateConventionalScat_UpperPair &
            ( iX, iPair, CollectProcessSources, Enabled(:,iX), T(iX), W2_Node(:,iX), &
              Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), Sigma(:,iX), &
              ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
              TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
              SigmaByProc(:,:,iDiagnosticPoint), StageErr )
          IF ( StageErr /= 0 ) THEN
            iRow = MOD( iPair - 1, nE_G ) + 1
            iCol = ( iPair - 1 ) / nE_G + 1
            EnergyPairError(iRow,iCol,iX) = StageErr
          END IF
        END DO
      END DO

      ! --- GPU Stage 1E: Pair, NuPair, and Brem full-grid evaluation & assembly ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iE2 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
            CALL EvaluateConventionalPair_Pair &
              ( iX, iE1, iE2, CollectProcessSources, Enabled(:,iX), W2_Node(:,iX), &
                Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
                PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
                TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), StageErr )
            IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE2,iX) == 0 ) THEN
              EnergyPairError(iE1,iE2,iX) = StageErr
            END IF
          END DO
        END DO
      END DO

      ! --- GPU Stage 1F: Table-backed general-lepton kernels (cell prep + 1D pair interpolation) ---
      IF ( RunLeptonTables ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#endif
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL PrepareLeptonicTableCells_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO

        ! Explicit 1D loop over (iX, iPair) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
        nPointPairs = nActive * nUpperPairs
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iPair ) &
        !$OMP FIRSTPRIVATE( nPointPairs, nUpperPairs )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iPair ) &
        !$ACC FIRSTPRIVATE( nPointPairs, nUpperPairs )
#endif
        DO iPointPair = 1, nPointPairs
          iX    = ( iPointPair - 1 ) / nUpperPairs + 1
          iPair = iPointPair - ( iX - 1 ) * nUpperPairs
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL EvaluateLeptonicTableScat_UpperPair( iX, iPair )
        END DO
      END IF

      ! --- GPU Stage 1G: Direct on-the-fly leptonic kernels (upper-triangle NES/NMS/IMD + full-grid LFE/LFC) ---
      IF ( RunLeptonDirect ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
        !$OMP FIRSTPRIVATE( nActive, nUpperPairs )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
        !$ACC FIRSTPRIVATE( nActive, nUpperPairs )
#endif
        DO iX = 1, nActive
          DO iPair = 1, nUpperPairs
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            CALL ComputeLeptonicDirectScatIMD_UpperPair &
              ( iX, iPair, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
                T_MeV(iX), MuE(iX), MuM(iX) )
          END DO
        END DO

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
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
              CALL ComputeLeptonicDirectLFELFC_Pair &
                ( iX, iE1, iE3, Enabled(:,iX), ReuseMuon(iX), &
                  T_MeV(iX), MuE(iX), MuM(iX), Dnu_0_Node(:,iX), StageErr )
              IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE3,iX) == 0 ) THEN
                EnergyPairError(iE1,iE3,iX) = StageErr
              END IF
            END DO
          END DO
        END DO
      END IF

      ! --- GPU Stage 1H: Method-2 2D muon EmAb (SPMD per-point prep + COLLAPSE(3) quadrature) ---
      IF ( RunMuonEmAb2D ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#endif
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL PrepareMuonEmAb2D_Point &
            ( iX, EmAbECIso(2,iX), ReuseNonMuon(iX), D_old(iX), T(iX), &
              Ye(iX), Ym(iX), T_MeV(iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO

#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) PRIVATE( StageErr ) &
        !$OMP FIRSTPRIVATE( nActive, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE( StageErr ) &
        !$ACC FIRSTPRIVATE( nActive, nE_G )
#endif
        DO iX = 1, nActive
          DO iN_E = 1, nE_G
            DO iReaction = 1, 3
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) THEN
                EnergyNodeError(iReaction,iN_E,iX) = 0
                CYCLE
              END IF
              CALL ComputeMuonEmAb2DReaction_Node &
                ( iX, iN_E, iReaction, EmAbECIso(2,iX), ReuseMuon(iX), &
                  T_MeV(iX), MuM(iX), MuN(iX), MuP(iX), StageErr )
              EnergyNodeError(iReaction,iN_E,iX) = StageErr
            END DO
          END DO
        END DO
      END IF

      ! --- GPU Stage 1I: Team-parallel pre-assembly error reduction, CombineMuonEmAb2D, and reset ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PRIVATE( StageErr, ErrReduce ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, nPairsFull, nES, RunMuonEmAb2D )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG PRIVATE( StageErr, ErrReduce ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, nPairsFull, nES, RunMuonEmAb2D )
#endif
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        ErrReduce = 0
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iPairFlat, iE1, iE3 ) REDUCTION( MAX: ErrReduce )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iPairFlat, iE1, iE3 ) REDUCTION( MAX: ErrReduce )
#endif
        DO iPairFlat = 1, nPairsFull
          iE1 = MOD( iPairFlat - 1, nE_G ) + 1
          iE3 = ( iPairFlat - 1 ) / nE_G + 1
          IF ( EnergyPairError(iE1,iE3,iX) /= 0 ) ErrReduce = MAX( ErrReduce, EnergyPairError(iE1,iE3,iX) )
          EnergyPairError(iE1,iE3,iX) = 0
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        ErrReduce = 0
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iES ) REDUCTION( MAX: ErrReduce )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iES ) REDUCTION( MAX: ErrReduce )
#endif
        DO iES = 1, nES
          IF ( NodeError(iES,iX) /= 0 ) ErrReduce = MAX( ErrReduce, NodeError(iES,iX) )
          NodeError(iES,iX) = 0
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        IF ( RunMuonEmAb2D .AND. StageError(iX) == 0 ) THEN
          ErrReduce = 0
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iN_E, iReaction ) REDUCTION( MAX: ErrReduce )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iN_E, iReaction ) REDUCTION( MAX: ErrReduce )
#endif
          DO iN_E = 1, nE_G
            DO iReaction = 1, 3
              IF ( EnergyNodeError(iReaction,iN_E,iX) /= 0 ) &
                ErrReduce = MAX( ErrReduce, EnergyNodeError(iReaction,iN_E,iX) )
            END DO
          END DO
          IF ( ErrReduce /= 0 ) THEN
            StageError(iX) = ErrReduce
          ELSE
            CALL CombineMuonEmAb2D_Point &
              ( iX, EmAbECIso(2,iX), ReuseMuon(iX), kT(iX), MuM(iX), MuN(iX), MuP(iX), StageErr )
            IF ( StageErr /= 0 ) StageError(iX) = StageErr
          END IF
        END IF
      END DO

      ! --- GPU Stage 1J: General NES and NMS scattering assembly across (iX, iPair) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$OMP FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$ACC FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iPair = 1, nUpperPairs
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          CALL AssembleLeptonScat_UpperPair &
            ( iX, iPair, CollectProcessSources, Enabled(:,iX), T(iX), W2_Node(:,iX), &
              Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
              ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
              TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), StageErr )
          IF ( StageErr /= 0 ) THEN
            iRow = MOD( iPair - 1, nE_G ) + 1
            iCol = ( iPair - 1 ) / nE_G + 1
            EnergyPairError(iRow,iCol,iX) = StageErr
          END IF
        END DO
      END DO

      ! --- GPU Stage 1K: LFE, LFC, IMD (standard/bounded) & TotalFlavScat assembly across (iX, iE2, iE1) ---
      IF ( nS >= 4 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
        !$OMP PRIVATE( iMuonPoint, StageErr ) &
        !$OMP FIRSTPRIVATE( nActive, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
        !$ACC PRIVATE( iMuonPoint, StageErr ) &
        !$ACC FIRSTPRIVATE( nActive, nE_G )
#endif
        DO iX = 1, nActive
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
              iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
              CALL AssembleFlavorRates_Pair &
                ( iX, iE1, iE2, D_old(iX), BoundMuon(iX), ActiveMatter(1,iX), ActiveMatter(2,iX), &
                  Enabled(:,iX), W2_Node(:,iX), Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
                  MuE(iX), MuM(iX), kT(iX), &
                  FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
                  TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), StageErr )
              IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE2,iX) == 0 ) THEN
                EnergyPairError(iE1,iE2,iX) = StageErr
              END IF
            END DO
          END DO
        END DO

        ! Precompute per-(iChiral, iFlavor, iX) flavor exchange upper bound once per
        ! coefficient evaluation using team-parallel reduction over (iE1, iE2).
        ! Explicit 1D outer loop over (iX, iFlavor, iChiral) works around Cray CCE 20
        ! not collapsing multi-dimensional OpenMP offload loops under THORNADO_OMP_OL.
        nPointFlavors = nActive * nFlavorChannels * 2
        BndScale      = MERGE( HUGE( One ) / dt, HUGE( One ), dt > One )
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( iX, iFlavor, iChiral, iMuonPoint, FlavorBoundLoc, nOverflow, RowOverflow ) &
        !$OMP FIRSTPRIVATE( nPointFlavors, nE_G, nPairsFull, dt, BndScale )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( iX, iFlavor, iChiral, iMuonPoint, FlavorBoundLoc, nOverflow, RowOverflow ) &
        !$ACC FIRSTPRIVATE( nPointFlavors, nE_G, nPairsFull, dt, BndScale )
#endif
        DO iPointFlavor = 1, nPointFlavors
          iX      = ( iPointFlavor - 1 ) / ( nFlavorChannels * 2 ) + 1
          iFlavor = MOD( ( iPointFlavor - 1 ) / 2, nFlavorChannels ) + 1
          iChiral = MOD( iPointFlavor - 1, 2 ) + 1
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iMuonPoint     = MERGE( iX, 1, nMuonPts > 1 )
          FlavorBoundLoc = Zero
          nOverflow      = 0
          IF ( Enabled(FlavorProcessIDOf(iFlavor),iX) ) THEN
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iPairFlat, iE1, iE2, BndTerm ) &
            !$OMP REDUCTION( +: FlavorBoundLoc, nOverflow )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iPairFlat, iE1, iE2, BndTerm ) &
            !$ACC REDUCTION( +: FlavorBoundLoc, nOverflow )
#endif
            DO iPairFlat = 1, nPairsFull
              iE1 = MOD( iPairFlat - 1, nE_G ) + 1
              iE2 = ( iPairFlat - 1 ) / nE_G + 1
              BndTerm = MAX( FlavorGain(iE1,iE2,iChiral,iFlavor,iMuonPoint), &
                             FlavorLoss(iE1,iE2,iChiral,iFlavor,iMuonPoint) )
              IF ( BndTerm == Zero ) CYCLE
              IF ( BndTerm > BndScale ) THEN
                nOverflow = nOverflow + 1
              ELSE
                FlavorBoundLoc = FlavorBoundLoc + dt * BndTerm
              END IF
            END DO
          END IF
          RowOverflow = ( nOverflow > 0 )
          FlavorBound_Cached(iChiral,iFlavor,iMuonPoint)    = FlavorBoundLoc
          FlavorOverflow_Cached(iChiral,iFlavor,iMuonPoint) = RowOverflow
        END DO
      END IF

      ! --- GPU Stage 1L: Per-node muon EmAb copy/bounding and NES/NMS diagonal Sigma ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, nES, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, nES, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iES = 1, nES
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          CALL FinalizeNodeOpacities_Node &
            ( iX, iES, BoundMuon(iX), CollectProcessSources, &
              EmAbECIso(:,iX), Enabled(:,iX), &
              Dnu_0_Node(iES,iX), OneMinusDnu_0(iES,iX), Log_F0(iES,iX), Log_OneMinusF0(iES,iX), &
              Chi(iES,iX), Sigma(iES,iX), SigmaByProc(:,:,iDiagnosticPoint), StageErr )
          NodeError(iES,iX) = StageErr
        END DO
      END DO

      ! --- GPU Stage 1M: Team-parallel finalize of rate-assembly status and metadata per point ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PRIVATE( ErrReduce ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, nPairsFull, nES, nS )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG PRIVATE( ErrReduce ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, nPairsFull, nES, nS )
#endif
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        ErrReduce = 0
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iPairFlat, iE1, iE3 ) REDUCTION( MAX: ErrReduce )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iPairFlat, iE1, iE3 ) REDUCTION( MAX: ErrReduce )
#endif
        DO iPairFlat = 1, nPairsFull
          iE1 = MOD( iPairFlat - 1, nE_G ) + 1
          iE3 = ( iPairFlat - 1 ) / nE_G + 1
          IF ( EnergyPairError(iE1,iE3,iX) /= 0 ) ErrReduce = MAX( ErrReduce, EnergyPairError(iE1,iE3,iX) )
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        ErrReduce = 0
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iES ) REDUCTION( MAX: ErrReduce )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iES ) REDUCTION( MAX: ErrReduce )
#endif
        DO iES = 1, nES
          IF ( NodeError(iES,iX) /= 0 ) ErrReduce = MAX( ErrReduce, NodeError(iES,iX) )
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        IF ( StageError(iX) == 0 .AND. BoundMuon(iX) .AND. nS >= 4 .AND. kT(iX) <= Zero ) THEN
          StageError(iX) = 1
        END IF

        IF ( StageError(iX) /= 0 ) THEN
          StatusCode(iX)  = StageError(iX)
          StageCode(iX)   = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
        ELSE
          PreserveIMDProd(iX) = BoundMuon(iX)
          HasAnyScat(iX)      = Enabled(iProc_NNS,iX) .OR. Enabled(iProc_NES,iX) .OR. Enabled(iProc_NMS,iX)
          HasAnyPair(iX)      = Enabled(iProc_Pair,iX) .OR. Enabled(iProc_NuPair,iX) .OR. Enabled(iProc_Brem,iX)
          HasAnyFlavScat(iX)  = ( nS >= 4 ) .AND. ( Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) )
          HasCombined(iX)     = .TRUE.
          RatesReady(iX)      = .TRUE.
          ActualCoeffs(iX)    = .TRUE.
          ValuesReady(iX)     = .TRUE.
          LastCoeffT(iX)      = T(iX)
          LastCoeffYe(iX)     = Ye(iX)
          LastCoeffYm(iX)     = Ym(iX)
          LastCoeffYp(iX)     = Ye(iX) + Ym(iX)
          LastCoeffMuM(iX)    = MuM(iX)
          LastHaveMuM(iX)     = HaveMuM(iX)
          HaveCoeffState(iX)  = .TRUE.
        END IF
      END DO
#else
      ! --- CPU path: direct point-local evaluation ---
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        CALL ComputeEmAbECIsoOpacities_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            T_old(iX), Ye_old(iX), CollectProcessSources, &
            ReuseNonMuon(iX), ReuseMuon(iX), &
            EmAbECIso(:,iX), Enabled(:,iX), Dnu_0_Node(:,iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr )
        StageError(iX) = StageErr
      END DO

      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        CALL ComputeScatteringAndPairRates_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            CollectProcessSources, Enabled(:,iX), W2_Node(:,iX), &
            Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
            kT(iX), Log10T(iX), &
            HaveMuE(iX), HaveMuNP(iX), &
            MuE(iX), MuN(iX), MuP(iX), &
            Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr )
        IF ( StageErr /= 0 ) StageError(iX) = StageErr
      END DO

      IF ( RunLeptonTables ) THEN
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL ComputeLeptonicTableKernels_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO
      END IF

      IF ( RunLeptonDirect ) THEN
        DO iX = 1, nActive
          DO iPair = 1, nUpperPairs
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            CALL ComputeLeptonicDirectScatIMD_UpperPair &
              ( iX, iPair, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
                T_MeV(iX), MuE(iX), MuM(iX) )
          END DO
        END DO

        DO iX = 1, nActive
          DO iE3 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
              CALL ComputeLeptonicDirectLFELFC_Pair &
                ( iX, iE1, iE3, Enabled(:,iX), ReuseMuon(iX), &
                  T_MeV(iX), MuE(iX), MuM(iX), Dnu_0_Node(:,iX), StageErr )
              IF ( StageErr /= 0 ) StageError(iX) = StageErr
            END DO
          END DO
        END DO
      END IF

      IF ( RunMuonEmAb2D ) THEN
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL PrepareMuonEmAb2D_Point &
            ( iX, EmAbECIso(2,iX), ReuseNonMuon(iX), D_old(iX), T(iX), &
              Ye(iX), Ym(iX), T_MeV(iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO

        DO iX = 1, nActive
          DO iN_E = 1, nE_G
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            CALL ComputeMuonEmAb2DOpacity_Node &
              ( iX, iN_E, EmAbECIso(2,iX), ReuseMuon(iX), kT(iX), T_MeV(iX), &
                MuM(iX), MuN(iX), MuP(iX), StageErr )
            IF ( StageErr /= 0 ) StageError(iX) = StageErr
          END DO
        END DO
      END IF

      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        IF ( StageError(iX) /= 0 ) THEN
          StatusCode(iX)  = StageError(iX)
          StageCode(iX)   = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
          CYCLE
        END IF
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        CALL AssembleCollisionRates_Point &
          ( iX, D_old(iX), T(iX), BoundMuon(iX), CollectProcessSources, &
            ActiveMatter(1,iX), ActiveMatter(2,iX), &
            EmAbECIso(:,iX), Enabled(:,iX), W2_Node(:,iX), &
            Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), Log_F0(:,iX), &
              Log_OneMinusF0(:,iX), &
            EqIsZero(:,iX), &
            MuE(iX), MuM(iX), kT(iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), &
            SigmaByProc(:,:,iDiagnosticPoint), &
            PreserveIMDProd(iX), HasCombined(iX), &
            HasAnyScat(iX), HasAnyPair(iX), HasAnyFlavScat(iX), &
            RatesReady(iX), ActualCoeffs(iX), ValuesReady(iX), StageErr )
        IF ( StageErr /= 0 ) THEN
          StatusCode(iX)  = StageErr
          StageCode(iX)   = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
        ELSE
          LastCoeffT(iX)     = T(iX)
          LastCoeffYe(iX)    = Ye(iX)
          LastCoeffYm(iX)    = Ym(iX)
          LastCoeffYp(iX)    = Ye(iX) + Ym(iX)
          LastCoeffMuM(iX)   = MuM(iX)
          LastHaveMuM(iX)    = HaveMuM(iX)
          HaveCoeffState(iX) = .TRUE.
        END IF
      END DO
#endif
    END IF

    ! --- Collision sources, residual, acceptance check + scalar active count ---
    CALL EvaluateResidualAndAcceptance_Range &
      ( 1, nActive, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    IF ( nStillActive == 0 ) RETURN

    ! --- Capped radiation loss + species number-moment correction ---
    CALL UpdateRadiationMoments_Range( 1, nActive, nE_G, nS, dt, Cap )

    ! --- Piecewise-affine lepton exchange + finite momentum balance ---
    CALL UpdateLeptonAndMomentum_Range( 1, nActive, nE_G, nS, dt, Cap )

    ! --- Unified single-C2P constrained Anderson advance ---
    CALL AdvanceCoupledAnderson_Range &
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

    IF ( .NOT. SolverInitialized .OR. nX_B < 1 .OR. nX_B > nX_P_Mod ) RETURN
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

    IF ( .NOT. SolverInitialized .OR. iX < 1 .OR. iX > nX_P_Mod ) RETURN
    IF ( PointStatus(iX) /= 1 ) RETURN
    nE_G = nE_G_Mod
    nS   = nSpecies_Mod

    CALL InitializeBalancedPoints_Range &
      ( iX, iX, nE_G, nS, dt, Cap, InteractionsEnabled, CollectProcessSources, &
        MaxUpdates, MaxRecoveryIterations )

    iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
    iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
    DO iIter = 0, MaxUpdates
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL RecoverStateAndEquilibrium_Range &
        ( iX, iX, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEvalLoc )
      IF ( PointStatus(iX) /= 1 ) EXIT

      IF ( NeedEval(iX) == 1 ) THEN
        CALL ComputeEmAbECIsoOpacities_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            T_old(iX), Ye_old(iX), CollectProcessSources, &
            ReuseNonMuon(iX), ReuseMuon(iX), &
            EmAbECIso(:,iX), Enabled(:,iX), Dnu_0_Node(:,iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr )
        StageError(iX) = StageErr

        IF ( StageError(iX) == 0 ) THEN
          CALL ComputeScatteringAndPairRates_Point &
            ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
              CollectProcessSources, Enabled(:,iX), W2_Node(:,iX), &
              Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
              kT(iX), Log10T(iX), &
              HaveMuE(iX), HaveMuNP(iX), &
              MuE(iX), MuN(iX), MuP(iX), &
              Sigma(:,iX), &
              ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
              PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
              TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
              TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
              SigmaByProc(:,:,iDiagnosticPoint), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END IF

        IF ( RunLeptonTables .AND. StageError(iX) == 0 ) THEN
          CALL ComputeLeptonicTableKernels_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END IF

        IF ( RunLeptonDirect .AND. StageError(iX) == 0 ) THEN
          CALL ComputeLeptonicDirectKernels_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END IF

        IF ( RunMuonEmAb2D .AND. StageError(iX) == 0 ) THEN
          CALL PrepareMuonEmAb2D_Point &
            ( iX, EmAbECIso(2,iX), ReuseNonMuon(iX), D_old(iX), T(iX), &
              Ye(iX), Ym(iX), T_MeV(iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
          IF ( StageError(iX) == 0 .AND. EmAbECIso(2,iX) .AND. .NOT. ReuseMuon(iX) ) THEN
            DO iN_E = 1, nE_G
              CALL ComputeMuonEmAb2DOpacity_Node &
                ( iX, iN_E, .TRUE., .FALSE., kT(iX), T_MeV(iX), &
                  MuM(iX), MuN(iX), MuP(iX), StageErr )
              IF ( StageErr /= 0 ) THEN
                StageError(iX) = StageErr
                EXIT
              END IF
            END DO
          END IF
        END IF

        IF ( StageError(iX) /= 0 ) THEN
          StatusCode(iX)  = StageError(iX)
          StageCode(iX)      = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
          EXIT
        END IF

        CALL AssembleCollisionRates_Point &
          ( iX, D_old(iX), T(iX), BoundMuon(iX), CollectProcessSources, &
            ActiveMatter(1,iX), ActiveMatter(2,iX), &
            EmAbECIso(:,iX), Enabled(:,iX), W2_Node(:,iX), &
            Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), Log_F0(:,iX), &
              Log_OneMinusF0(:,iX), &
            EqIsZero(:,iX), &
            MuE(iX), MuM(iX), kT(iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), &
            SigmaByProc(:,:,iDiagnosticPoint), &
            PreserveIMDProd(iX), HasCombined(iX), &
            HasAnyScat(iX), HasAnyPair(iX), HasAnyFlavScat(iX), &
            RatesReady(iX), ActualCoeffs(iX), ValuesReady(iX), StageErr )
        IF ( StageErr /= 0 ) THEN
          StatusCode(iX)  = StageErr
          StageCode(iX)      = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
          EXIT
        END IF
        LastCoeffT(iX)     = T(iX)
        LastCoeffYe(iX)    = Ye(iX)
        LastCoeffYm(iX)    = Ym(iX)
        LastCoeffYp(iX)    = Ye(iX) + Ym(iX)
        LastCoeffMuM(iX)   = MuM(iX)
        LastHaveMuM(iX)          = HaveMuM(iX)
        HaveCoeffState(iX) = .TRUE.
      END IF

      CALL EvaluateResidualAndAcceptance_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActiveLoc )
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL UpdateRadiationMoments_Range( iX, iX, nE_G, nS, dt, Cap )
      IF ( PointStatus(iX) /= 1 ) EXIT
      CALL UpdateLeptonAndMomentum_Range( iX, iX, nE_G, nS, dt, Cap )
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL AdvanceCoupledAnderson_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
          V_Max, MaxRecoveryIterations )
      IF ( PointStatus(iX) /= 1 ) EXIT

      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          StatusCode(iX)  = 7
          StageCode(iX)      = iStage_BalancedStage
          ReasonCode(iX)  = iReason_BudgetExhausted
          PointStatus(iX) = -1
          EXIT
        END IF
      END IF
    END DO

    CALL FinalizeBalancedPoint( iX, nE_G, nS, CollectProcessSources )
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Point


  SUBROUTINE InitializeBalancedPoints_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Host launcher: initialize point arrays, build reaction-group topology,
    ! recover incoming radiation via original Anderson C2P, tally entry cone limiting
    ! separately, and compute signed defects for iX = iX_Start..iX_End.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    INTEGER :: iX, nES, iES, iS, iS2, iFamily, iFP, RecIters, Error, FailureNode
    INTEGER :: gA, gB, gKeep, gDrop, iGroup, GroupMap(nMaxSpecies)
    LOGICAL :: ExchFromRec, BypassFlag, SpeciesActive(nMaxSpecies)
    LOGICAL :: HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor
    REAL(DP) :: LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyDef
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    INTEGER :: nRangePoints, nPointNodes, iPointNode, nActiveInit, NodeErrLoc, NodeIterLoc
    LOGICAL :: HasInvalidNode

    nES          = nE_G * nSpecies
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    nActiveInit  = 0

    ! --- GPU Kernel 0A: Per-point metadata, reaction-group topology, and bypass check ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iS, iS2, iFamily, iFP, gA, gB, gKeep, gDrop, iGroup, GroupMap, &
    !$OMP          SpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Cap, InteractionsEnabled, &
    !$OMP               CollectProcessSources, MaxUpdates ) &
    !$OMP REDUCTION( +: nActiveInit )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iS, iS2, iFamily, iFP, gA, gB, gKeep, gDrop, iGroup, GroupMap, &
    !$ACC          SpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Cap, InteractionsEnabled, &
    !$ACC               CollectProcessSources, MaxUpdates ) &
    !$ACC REDUCTION( +: nActiveInit )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      StatusCode(iX)        = 1
      StageCode(iX)         = iStage_BalancedStage
      ReasonCode(iX)        = iReason_WorkspaceNotReady
      IterCount(iX)         = 0
      WorkCounts(:,iX)      = 0
      T(iX)                 = T_old(iX)
      Ye(iX)                = Ye_old(iX)
      Ym(iX)                = Ym_old(iX)
      E(iX)                 = E_old(iX)
      V(:,iX)               = V_old(:,iX)
      T_Guess(iX)           = T_old(iX)
      dMatter(:,iX)         = Zero
      dLim_Moments(:,iX)    = Zero
      dLim_Cap(:,iX)        = Zero
      InitRadNorm(:,iX)     = Zero
      FirstRadScale(:,iX)   = Zero
      FamilySource(:,iX)    = Zero
      SpeciesScale(:,iX)    = Zero
      RadResNorm(:,:,iX)    = Zero
      RadiationTest(:,:,iX) = 0
      H_Res(:,iX)           = Zero
      H_Scale(:,iX)         = Zero
      ConservationTest(:,iX)= 0
      G_Res(:,iX)           = Zero
      G_Scale(:,iX)         = Zero
      SourceTest(:,iX)      = 0
      IF ( HasDiagnostics ) SourceByProc(:,:,iX) = Zero

      IF ( .NOT. SolverInitialized .OR. iX < 1 .OR. iX > nX_P_Mod ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( nE_G_Mod /= nE_G .OR. nSpecies_Mod /= nSpecies .OR. nES_Mod /= nES ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( CollectProcessSources .AND. .NOT. HasDiagnostics ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( dt < Zero .OR. MaxUpdates < 0 ) THEN
        ReasonCode(iX)  = iReason_InvalidInput
        PointStatus(iX) = -1
        CYCLE
      END IF

      HasScat    = ( Enabled(iProc_NNS,iX) .OR. Enabled(iProc_NES,iX) &
                     .OR. Enabled(iProc_NMS,iX) ) .AND. ( nE_G > 1 )
      HasPair    = Enabled(iProc_Pair,iX) .OR. Enabled(iProc_NuPair,iX) &
                   .OR. Enabled(iProc_Brem,iX)
      HasLFE_LFC = Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX)
      HasIMD     = Enabled(iProc_IMD,iX)
      HasFlavor  = HasLFE_LFC .OR. HasIMD

      SpeciesActive      = .FALSE.
      SpeciesGroup(:,iX) = 0
      DO iS = 1, nSpecies
        SpeciesGroup(iS,iX) = iS
        IF ( HasScat .OR. HasPair ) SpeciesActive(iS) = .TRUE.
      END DO

      IF ( HasPair ) THEN
        DO iFamily = 1, nSpecies / 2
          gA = SpeciesGroup(2*iFamily - 1, iX)
          gB = SpeciesGroup(2*iFamily, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasLFE_LFC .AND. nSpecies >= 4 ) THEN
        SpeciesActive(1:4) = .TRUE.
        DO iS = 1, 2
          gA = SpeciesGroup(iS, iX)
          gB = SpeciesGroup(iS + 2, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasIMD .AND. nSpecies >= 4 ) THEN
        SpeciesActive(1:4) = .TRUE.
        DO iS = 1, 2
          gA = SpeciesGroup(iS, iX)
          gB = SpeciesGroup(5 - iS, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      GroupMap                = 0
      nGroups(iX)             = 0
      GroupSpeciesCount(:,iX) = 0
      GroupSpecies(:,:,iX)    = 0
      GroupHasPair(:,iX)      = .FALSE.
      GroupHasFlavor(:,iX)    = .FALSE.
      DO iS = 1, nSpecies
        IF ( .NOT. SpeciesActive(iS) ) THEN
          SpeciesGroup(iS,iX) = 0
          CYCLE
        END IF
        gA = SpeciesGroup(iS,iX)
        IF ( GroupMap(gA) == 0 ) THEN
          nGroups(iX)  = nGroups(iX) + 1
          GroupMap(gA) = nGroups(iX)
        END IF
        iGroup                                                 = GroupMap(gA)
        SpeciesGroup(iS,iX)                                    = iGroup
        GroupSpeciesCount(iGroup,iX)                           = GroupSpeciesCount(iGroup,iX) + 1
        GroupSpecies(GroupSpeciesCount(iGroup,iX), iGroup, iX) = iS
        IF ( HasPair )                 GroupHasPair(iGroup,iX)   = .TRUE.
        IF ( iS <= 4 .AND. HasFlavor ) GroupHasFlavor(iGroup,iX) = .TRUE.
        IF ( iS <= 4 .AND. HasIMD )    GroupHasPair(iGroup,iX)   = .TRUE.
      END DO

      DO iFP = 1, nVar_FP
        U_FP(iFP,iX) = Zero
        G_FP(iFP,iX) = Zero
        F_FP(iFP,iX) = Zero
      END DO
      Alpha_FP(:,iX) = Zero
      IF ( CollectProcessSources ) SpecSrcByProc(:,:,:,iX) = Zero

      nHistPt(iX)         = 0
      InitEval(iX)        = .TRUE.
      HasGuessT(iX)       = .FALSE.
      HaveCoeffState(iX)  = .FALSE.
      LastHaveMuM(iX)     = .FALSE.
      ReuseNonMuon(iX)    = .FALSE.
      ReuseMuon(iX)       = .FALSE.
      LastCoeffT(iX)      = Zero
      LastCoeffYe(iX)     = Zero
      LastCoeffYm(iX)     = Zero
      LastCoeffYp(iX)     = Zero
      LastCoeffMuM(iX)    = Zero
      AcceptReady(iX)     = .FALSE.
      ValuesReady(iX)     = .FALSE.
      Dnu_0_Ready(iX)     = .FALSE.
      RatesReady(iX)      = .FALSE.
      ActualCoeffs(iX)    = .FALSE.
      PreserveIMDProd(iX) = .FALSE.
      HasCombined(iX)     = .FALSE.
      HasAnyScat(iX)      = .FALSE.
      HasAnyPair(iX)      = .FALSE.
      HasAnyFlavScat(iX)  = .FALSE.
      HaveMuE(iX)         = .FALSE.
      HaveMuM(iX)         = .FALSE.
      HaveMuNP(iX)        = .FALSE.
      MuE(iX)             = Zero
      MuM(iX)             = Zero
      MuN(iX)             = Zero
      MuP(iX)             = Zero
      MuonPairCap(iX)     = Zero
      MuonDestr(:,iX)     = Zero
      ConservedSrc(:,iX)  = Zero
      SourceInv(:,iX)     = Zero

      IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
        Dnu(:,iX)         = DI_Est(1,:,iX)
        Inu(:,:,iX)       = DI_Est(2:4,:,iX)
        dDnu_Eq(:,iX)     = Zero
        dNF(:,:,iX)       = Zero
        dNF_Lim(:,:,iX)   = Zero
        dDI(:,:,iX)       = Zero
        EqIsZero(:,iX)    = .FALSE.
        StatusCode(iX)    = 0
        StageCode(iX)     = iStage_BalancedStage
        ReasonCode(iX)    = iReason_InteractionsDisabled
        PointStatus(iX)   = 2
        CYCLE
      END IF
      nActiveInit = nActiveInit + 1
    END DO

    IF ( nActiveInit == 0 ) RETURN

    ! --- GPU Kernel 0B: Parallel per-(iX,iES) incoming radiation C2P recovery across all CUs ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
    nPointNodes = nRangePoints * nES
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, NodeIterLoc, NodeErrLoc ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, Cap, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, NodeIterLoc, NodeErrLoc ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, Cap, MaxRecoveryIterations )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 ) THEN
        NodeError(iES,iX)     = 0
        NodeIterCount(iES,iX) = 0
        CYCLE
      END IF
      dNF(:,iES,iX)     = Zero
      dDI(:,iES,iX)     = Zero
      EqIsZero(iES,iX)  = .FALSE.
      dNF_Cap(:,iES,iX) = Zero
      CALL InitializeIncomingRadiation_Node &
        ( NF_RawIn(:,iES,iX), DI_Est(:,iES,iX), V_old(:,iX), Cap, MaxRecoveryIterations, &
          DI_In(:,iES,iX), InitC2P_Res(:,iES,iX), Source(:,iES,iX), dNF_Lim(:,iES,iX), &
          NodeIterLoc, NodeErrLoc )
      NodeIterCount(iES,iX) = NodeIterLoc
      NodeError(iES,iX)     = NodeErrLoc
      IF ( NodeErrLoc == 0 ) THEN
        NF_In(:,iES,iX)       = NF_RawIn(:,iES,iX) + dNF_Lim(:,iES,iX)
        DI_Uncapped(:,iES,iX) = DI_In(:,iES,iX)
        DI_Capped(:,iES,iX)   = DI_In(:,iES,iX)
        dDI(1,iES,iX)         = -InitC2P_Res(1,iES,iX)
      END IF
    END DO

    ! --- GPU Kernel 0C: Per-point deterministic ascending-order tally of entry limiting & energy defect ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iES, iS, iFamily, RecIters, Error, HasInvalidNode, &
    !$OMP          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyDef ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iES, iS, iFamily, RecIters, Error, HasInvalidNode, &
    !$ACC          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyDef ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE
      Error          = 0
      HasInvalidNode = .FALSE.
      RecIters       = 0
      DO iES = 1, nES
        IF ( NodeError(iES,iX) == 1 ) HasInvalidNode = .TRUE.
        IF ( Error == 0 .AND. NodeError(iES,iX) /= 0 ) Error = NodeError(iES,iX)
        RecIters = RecIters + NodeIterCount(iES,iX)
      END DO
      IF ( HasInvalidNode ) Error = 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_IncomingRecovery
        PointStatus(iX) = -1
        CYCLE
      END IF

      WorkCounts(iWork_RecoverySteps,iX) = RecIters
      LimF1     = Zero
      LimF2     = Zero
      LimF3     = Zero
      LimM4     = Zero
      LimM5     = Zero
      LimM6     = Zero
      LimM7     = Zero
      EnergyDef = Zero
      DO iES = 1, nES
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        IF ( iFamily == 1 ) THEN
          LimF1 = LimF1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
        ELSE IF ( iFamily == 2 ) THEN
          LimF2 = LimF2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
        ELSE
          LimF3 = LimF3 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
        END IF
        LimM4     = LimM4     + W3_Node(iES,iX) * Source(1,iES,iX)
        LimM5     = LimM5     + W3_Node(iES,iX) * Source(2,iES,iX)
        LimM6     = LimM6     + W3_Node(iES,iX) * Source(3,iES,iX)
        LimM7     = LimM7     + W3_Node(iES,iX) * Source(4,iES,iX)
        EnergyDef = EnergyDef + W3_Node(iES,iX) * InitC2P_Res(1,iES,iX)
      END DO
      dLim_Moments(1,iX) = dLim_Moments(1,iX) + LimF1
      dLim_Moments(2,iX) = dLim_Moments(2,iX) + LimF2
      dLim_Moments(3,iX) = dLim_Moments(3,iX) + LimF3
      dLim_Moments(4,iX) = dLim_Moments(4,iX) + LimM4
      dLim_Moments(5,iX) = dLim_Moments(5,iX) + LimM5
      dLim_Moments(6,iX) = dLim_Moments(6,iX) + LimM6
      dLim_Moments(7,iX) = dLim_Moments(7,iX) + LimM7

      dMatter(3,iX) = -EnergyDef
      E(iX)         = E_old(iX) - dMatter(3,iX)
    END DO
#else
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      StatusCode(iX)                      = 1
      StageCode(iX)                          = iStage_BalancedStage
      ReasonCode(iX)                      = iReason_WorkspaceNotReady
      IterCount(iX)                       = 0
      WorkCounts(:,iX)                    = 0
      T(iX)                       = T_old(iX)
      Ye(iX)                      = Ye_old(iX)
      Ym(iX)                      = Ym_old(iX)
      E(iX)                       = E_old(iX)
      V(:,iX)                     = V_old(:,iX)
      T_Guess(iX)                       = T_old(iX)
      dMatter(:,iX)                = Zero
      dLim_Moments(:,iX)               = Zero
      dLim_Cap(:,iX)      = Zero
      InitRadNorm(:,iX)          = Zero
      FirstRadScale(:,iX)           = Zero
      FamilySource(:,iX)                  = Zero
      SpeciesScale(:,iX)                  = Zero
      RadResNorm(:,:,iX)               = Zero
      RadiationTest(:,:,iX)               = 0
      H_Res(:,iX)          = Zero
      H_Scale(:,iX)             = Zero
      ConservationTest(:,iX)              = 0
      G_Res(:,iX)                = Zero
      G_Scale(:,iX)                   = Zero
      SourceTest(:,iX)                    = 0
      IF ( HasDiagnostics ) SourceByProc(:,:,iX) = Zero

      nES = nE_G * nSpecies
      IF ( .NOT. SolverInitialized .OR. iX < 1 .OR. iX > nX_P_Mod ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( nE_G_Mod /= nE_G .OR. nSpecies_Mod /= nSpecies .OR. nES_Mod /= nES ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( CollectProcessSources .AND. .NOT. HasDiagnostics ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( dt < Zero .OR. MaxUpdates < 0 ) THEN
        ReasonCode(iX)  = iReason_InvalidInput
        PointStatus(iX) = -1
        CYCLE
      END IF

      ! Build connected species reaction-group topology for this point's process mask.
      HasScat    = ( Enabled(iProc_NNS,iX) .OR. Enabled(iProc_NES,iX) &
                     .OR. Enabled(iProc_NMS,iX) ) .AND. ( nE_G > 1 )
      HasPair    = Enabled(iProc_Pair,iX) .OR. Enabled(iProc_NuPair,iX) &
                   .OR. Enabled(iProc_Brem,iX)
      HasLFE_LFC = Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX)
      HasIMD     = Enabled(iProc_IMD,iX)
      HasFlavor  = HasLFE_LFC .OR. HasIMD

      SpeciesActive             = .FALSE.
      SpeciesGroup(:,iX) = 0
      DO iS = 1, nSpecies
        SpeciesGroup(iS,iX) = iS
        IF ( HasScat .OR. HasPair ) SpeciesActive(iS) = .TRUE.
      END DO

      IF ( HasPair ) THEN
        DO iFamily = 1, nSpecies / 2
          gA = SpeciesGroup(2*iFamily - 1, iX)
          gB = SpeciesGroup(2*iFamily, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasLFE_LFC .AND. nSpecies >= 4 ) THEN
        SpeciesActive(1:4) = .TRUE.
        DO iS = 1, 2
          gA = SpeciesGroup(iS, iX)
          gB = SpeciesGroup(iS + 2, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasIMD .AND. nSpecies >= 4 ) THEN
        SpeciesActive(1:4) = .TRUE.
        DO iS = 1, 2
          gA = SpeciesGroup(iS, iX)
          gB = SpeciesGroup(5 - iS, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      GroupMap                         = 0
      nGroups(iX)             = 0
      GroupSpeciesCount(:,iX) = 0
      GroupSpecies(:,:,iX)    = 0
      GroupHasPair(:,iX)      = .FALSE.
      GroupHasFlavor(:,iX)    = .FALSE.
      DO iS = 1, nSpecies
        IF ( .NOT. SpeciesActive(iS) ) THEN
          SpeciesGroup(iS,iX) = 0
          CYCLE
        END IF
        gA = SpeciesGroup(iS,iX)
        IF ( GroupMap(gA) == 0 ) THEN
          nGroups(iX) = nGroups(iX) + 1
          GroupMap(gA)         = nGroups(iX)
        END IF
        iGroup                                                    = GroupMap(gA)
        SpeciesGroup(iS,iX)                              = iGroup
        GroupSpeciesCount(iGroup,iX)                     = GroupSpeciesCount(iGroup,iX) + 1
        GroupSpecies(GroupSpeciesCount(iGroup,iX), iGroup, iX) = iS
        IF ( HasPair )                 GroupHasPair(iGroup,iX)   = .TRUE.
        IF ( iS <= 4 .AND. HasFlavor ) GroupHasFlavor(iGroup,iX) = .TRUE.
        IF ( iS <= 4 .AND. HasIMD )    GroupHasPair(iGroup,iX)   = .TRUE.
      END DO

      DO iES = 1, nES
        dNF(:,iES,iX)     = Zero
        dNF_Lim(:,iES,iX) = Zero
        dDI(:,iES,iX)     = Zero
        EqIsZero(iES,iX)  = .FALSE.
      END DO
      DO iFP = 1, nVar_FP
        U_FP(iFP,iX) = Zero
        G_FP(iFP,iX) = Zero
        F_FP(iFP,iX) = Zero
      END DO
      Alpha_FP(:,iX) = Zero
      IF ( CollectProcessSources ) SpecSrcByProc(:,:,:,iX) = Zero

      nHistPt(iX)              = 0
      InitEval(iX)          = .TRUE.
      HasGuessT(iX)               = .FALSE.
      HaveCoeffState(iX)       = .FALSE.
      LastHaveMuM(iX)                = .FALSE.
      ReuseNonMuon(iX)               = .FALSE.
      ReuseMuon(iX)                  = .FALSE.
      LastCoeffT(iX)           = Zero
      LastCoeffYe(iX)          = Zero
      LastCoeffYm(iX)          = Zero
      LastCoeffYp(iX)          = Zero
      LastCoeffMuM(iX)         = Zero
      AcceptReady(iX)                = .FALSE.
      ValuesReady(iX)                = .FALSE.
      Dnu_0_Ready(iX)                = .FALSE.
      RatesReady(iX)                 = .FALSE.
      ActualCoeffs(iX)         = .FALSE.
      PreserveIMDProd(iX)      = .FALSE.
      HasCombined(iX)                = .FALSE.
      HasAnyScat(iX)                 = .FALSE.
      HasAnyPair(iX)                 = .FALSE.
      HasAnyFlavScat(iX)           = .FALSE.
      HaveMuE(iX)                    = .FALSE.
      HaveMuM(iX)                    = .FALSE.
      HaveMuNP(iX)                   = .FALSE.
      MuE(iX)                        = Zero
      MuM(iX)                        = Zero
      MuN(iX)                        = Zero
      MuP(iX)                        = Zero
      MuonPairCap(iX)           = Zero
      MuonDestr(:,iX)          = Zero
      ConservedSrc(:,iX)          = Zero
      SourceInv(:,iX)          = Zero

      IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
        Dnu(:,iX)          = DI_Est(1,:,iX)
        Inu(:,:,iX)        = DI_Est(2:4,:,iX)
        dDnu_Eq(:,iX) = Zero
        StatusCode(iX)     = 0
        StageCode(iX)         = iStage_BalancedStage
        ReasonCode(iX)     = iReason_InteractionsDisabled
        PointStatus(iX)    = 2
        CYCLE
      END IF

      ! Reuse Source(:,:,iX) as temporary incoming exchange-defect buffer during point initialization.
      CALL InitializeIncomingRadiation &
        ( nES, NF_RawIn(:,:,iX), DI_Est(:,:,iX), V_old(:,iX), Cap, &
          InteractionsEnabled, MaxRecoveryIterations, &
          DI_In(:,:,iX), InitC2P_Res(:,:,iX), Source(:,:,iX), &
          dNF_Lim(:,:,iX), RecIters, ExchFromRec, BypassFlag, Error, FailureNode )
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_IncomingRecovery
        PointStatus(iX) = -1
        CYCLE
      END IF

      WorkCounts(iWork_RecoverySteps,iX) = RecIters

      ! sec:limitedincoming: tally entry limiting separately; never transfer to matter.
      LimF1     = Zero
      LimF2     = Zero
      LimF3     = Zero
      LimM4     = Zero
      LimM5     = Zero
      LimM6     = Zero
      LimM7     = Zero
      EnergyDef = Zero
      DO iES = 1, nES
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        IF ( iFamily == 1 ) THEN
          LimF1 = LimF1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
        ELSE IF ( iFamily == 2 ) THEN
          LimF2 = LimF2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
        ELSE
          LimF3 = LimF3 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
        END IF
        LimM4 = LimM4 + W3_Node(iES,iX) * Source(1,iES,iX)
        LimM5 = LimM5 + W3_Node(iES,iX) * Source(2,iES,iX)
        LimM6 = LimM6 + W3_Node(iES,iX) * Source(3,iES,iX)
        LimM7 = LimM7 + W3_Node(iES,iX) * Source(4,iES,iX)

        NF_In(:,iES,iX)       = NF_RawIn(:,iES,iX) + dNF_Lim(:,iES,iX)
        DI_Uncapped(:,iES,iX) = DI_In(:,iES,iX)
        DI_Capped(:,iES,iX)   = DI_In(:,iES,iX)
        dNF_Cap(:,iES,iX)     = Zero
        dDI(1,iES,iX)         = -InitC2P_Res(1,iES,iX)
        EnergyDef             = EnergyDef + W3_Node(iES,iX) * InitC2P_Res(1,iES,iX)
      END DO
      dLim_Moments(1,iX) = dLim_Moments(1,iX) + LimF1
      dLim_Moments(2,iX) = dLim_Moments(2,iX) + LimF2
      dLim_Moments(3,iX) = dLim_Moments(3,iX) + LimF3
      dLim_Moments(4,iX) = dLim_Moments(4,iX) + LimM4
      dLim_Moments(5,iX) = dLim_Moments(5,iX) + LimM5
      dLim_Moments(6,iX) = dLim_Moments(6,iX) + LimM6
      dLim_Moments(7,iX) = dLim_Moments(7,iX) + LimM7

      ! InitializeIncomingRadiation already evaluated Forward - (ConservedIn + LimitedConservedOut)
      ! in InitC2P_Res(:,:,iX) with a single Minerbo closure pass.
      dMatter(3,iX) = -EnergyDef
      E(iX)         = E_old(iX) - dMatter(3,iX)
    END DO
#endif
  END SUBROUTINE InitializeBalancedPoints_Range


  SUBROUTINE RecoverStateAndEquilibrium_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval )
    ! Host launcher: recover primitive state when needed, check (T, Ye, Ym)
    ! cache and coefficient budget, evaluate EOS T(E), chemical potentials, and discrete Dnu_0_Node.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    INTEGER,  INTENT(out) :: nNeedEval

    INTEGER :: iX, RecIters, Error, EvalOp, EvalReason
    LOGICAL :: NeedTempInversion, NeedEq, NeedRates, NeedRatesOut
    REAL(DP) :: TempGuess
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    INTEGER :: nNeedRec

    nNeedEval = 0
    nNeedRec  = 0

    ! --- GPU Kernel 1R-a: Identify cold-path primitive-recovery points (rare; keeps hot kernel spill-free) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedRec )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedRec )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) == 1 .AND. ( .NOT. InitEval(iX) ) .AND. ( .NOT. HasGuessT(iX) ) ) THEN
        NeedPrimitiveRecovery(iX) = 1
        nNeedRec                  = nNeedRec + 1
      ELSE
        NeedPrimitiveRecovery(iX) = 0
      END IF
    END DO

    ! --- GPU Kernel 1R-b: Cold-path RecoverPrimitiveState isolated from hot equilibrium kernel ---
    IF ( nNeedRec > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( RecIters, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
      !$OMP               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( RecIters, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
      !$ACC               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#endif
      DO iX = iX_Start, iX_End
        IF ( NeedPrimitiveRecovery(iX) /= 1 ) CYCLE
        CALL RecoverPrimitiveState &
          ( iX, nE_G, nSpecies, Cap, D_old(iX), Ye_old(iX), Ym_old(iX), &
            E_old(iX), V_old(:,iX), &
            Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
            Ye(iX), Ym(iX), V(:,iX), &
            E(iX), dMatter(:,iX), dLim_Cap(:,iX), RecIters, Error )
        IF ( Error /= 0 ) THEN
          StatusCode(iX)  = Error
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_PrimitiveRecovery
          PointStatus(iX) = -1
        END IF
      END DO
    END IF

    ! --- GPU Kernel 1R-c: Hot EOS T(E) (when needed), chemical potentials, and discrete Dnu_0_Node ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( Error, EvalOp, EvalReason, NeedTempInversion, NeedEq, NeedRates, NeedRatesOut, TempGuess ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, Cap, MaxCoefficientEvaluations ) &
    !$OMP REDUCTION( +: nNeedEval )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( Error, EvalOp, EvalReason, NeedTempInversion, NeedEq, NeedRates, NeedRatesOut, TempGuess ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, Cap, MaxCoefficientEvaluations ) &
    !$ACC REDUCTION( +: nNeedEval )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) THEN
        NeedEval(iX) = 0
        CYCLE
      END IF

      NeedEval(iX)   = 0
      StageError(iX) = 0

      NeedTempInversion = .FALSE.
      TempGuess         = T(iX)
      IF ( InitEval(iX) ) THEN
        dNF(:,:,iX)       = Zero
        NeedTempInversion = ( E(iX) /= E_old(iX) )
      ELSE IF ( NeedPrimitiveRecovery(iX) == 1 ) THEN
        NeedTempInversion = .TRUE.
      ELSE
        T(iX) = T_Guess(iX)
      END IF

      IF ( NeedTempInversion ) THEN
        CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
          ( D_old(iX), E(iX), Ye(iX), Ym(iX), &
            T(iX), TempGuess, Error )
        IF ( Error /= 0 ) THEN
          StatusCode(iX)  = Error
          StageCode(iX)   = MERGE( iStage_EOSRecovery, iStage_BalancedStage, InitEval(iX) )
          ReasonCode(iX)  = MERGE( iReason_EOSRecovery, iReason_PrimitiveRecovery, InitEval(iX) )
          PointStatus(iX) = -1
          CYCLE
        END IF
      END IF

      NeedEq    = .TRUE.
      NeedRates = .TRUE.
      IF ( HaveCoeffState(iX) ) THEN
        IF ( T(iX) == LastCoeffT(iX) &
             .AND. Ye(iX) == LastCoeffYe(iX) &
             .AND. Ym(iX) == LastCoeffYm(iX) ) THEN
          NeedEq    = .FALSE.
          NeedRates = .FALSE.
        END IF
      END IF

      IF ( NeedRates .AND. WorkCounts(iWork_CoefficientEvaluations,iX) >= MaxCoefficientEvaluations ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
        CYCLE
      END IF

      CALL ComputeEquilibriumAndPotentials_Point &
        ( iX, D_old(iX), Ye(iX), Ym(iX), V(:,iX), &
          Cap, NeedEq, NeedRates, BoundMuon(iX), &
          ActiveMatter(1,iX), ActiveMatter(2,iX), &
          EmAbECIso(:,iX), Enabled(:,iX), &
          HaveCoeffState(iX), LastCoeffT(iX), LastCoeffYe(iX), &
          LastCoeffYm(iX), &
          LastCoeffYp(iX), LastCoeffMuM(iX), LastHaveMuM(iX), &
          T(iX), HaveMuE(iX), HaveMuM(iX), HaveMuNP(iX), &
          MuE(iX), MuM(iX), MuN(iX), MuP(iX), MuonPairCap(iX), &
          kT(iX), T_MeV(iX), Log10T(iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), Log_F0(:,iX), Log_OneMinusF0(:,iX), &
          EqIsZero(:,iX), &
          ValuesReady(iX), Dnu_0_Ready(iX), RatesReady(iX), ActualCoeffs(iX), &
          WorkCounts(iWork_TargetEvaluations,iX), WorkCounts(iWork_CoefficientEvaluations,iX), &
          NeedRatesOut, ReuseNonMuon(iX), ReuseMuon(iX), Error, EvalOp, EvalReason )
      WorkCounts(iWork_CoefficientCalls,iX) = WorkCounts(iWork_CoefficientCalls,iX) + 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = EvalOp
        ReasonCode(iX)  = EvalReason
        PointStatus(iX) = -1
        CYCLE
      END IF

      HasGuessT(iX) = .FALSE.
      IF ( NeedRatesOut ) THEN
        NeedEval(iX) = 1
        nNeedEval    = nNeedEval + 1
      ELSE
        LastCoeffT(iX)     = T(iX)
        LastCoeffYe(iX)    = Ye(iX)
        LastCoeffYm(iX)    = Ym(iX)
        LastCoeffYp(iX)    = Ye(iX) + Ym(iX)
        HaveCoeffState(iX) = .TRUE.
      END IF
    END DO
#else
    nNeedEval = 0
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) THEN
        NeedEval(iX) = 0
        CYCLE
      END IF

      NeedEval(iX) = 0
      StageError(iX)     = 0

      NeedTempInversion = .FALSE.
      TempGuess         = T(iX)
      IF ( InitEval(iX) ) THEN
        dNF(:,:,iX) = Zero
        NeedTempInversion                = ( E(iX) /= E_old(iX) )
      ELSE IF ( .NOT. HasGuessT(iX) ) THEN
        CALL RecoverPrimitiveState &
          ( iX, nE_G, nSpecies, Cap, D_old(iX), Ye_old(iX), Ym_old(iX), &
            E_old(iX), V_old(:,iX), &
            Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
            Ye(iX), Ym(iX), V(:,iX), &
            E(iX), dMatter(:,iX), dLim_Cap(:,iX), RecIters, Error )
        IF ( Error /= 0 ) THEN
          StatusCode(iX)  = Error
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_PrimitiveRecovery
          PointStatus(iX) = -1
          CYCLE
        END IF
        NeedTempInversion = .TRUE.
      ELSE
        T(iX) = T_Guess(iX)
      END IF

      ! Single temperature inversion site for state recovery (shared by initial energy-defect
      ! adjustment and non-guess primitive recovery).
      IF ( NeedTempInversion ) THEN
        CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
          ( D_old(iX), E(iX), Ye(iX), Ym(iX), &
            T(iX), TempGuess, Error )
        IF ( Error /= 0 ) THEN
          StatusCode(iX)  = Error
          StageCode(iX)   = MERGE( iStage_EOSRecovery, iStage_BalancedStage, InitEval(iX) )
          ReasonCode(iX)  = MERGE( iReason_EOSRecovery, iReason_PrimitiveRecovery, InitEval(iX) )
          PointStatus(iX) = -1
          CYCLE
        END IF
      END IF

      NeedEq    = .TRUE.
      NeedRates = .TRUE.
      IF ( HaveCoeffState(iX) ) THEN
        IF ( T(iX) == LastCoeffT(iX) &
             .AND. Ye(iX) == LastCoeffYe(iX) &
             .AND. Ym(iX) == LastCoeffYm(iX) ) THEN
          NeedEq    = .FALSE.
          NeedRates = .FALSE.
        END IF
      END IF

      IF ( NeedRates .AND. WorkCounts(iWork_CoefficientEvaluations,iX) >= MaxCoefficientEvaluations ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
        CYCLE
      END IF

      CALL ComputeEquilibriumAndPotentials_Point &
        ( iX, D_old(iX), Ye(iX), Ym(iX), V(:,iX), &
          Cap, NeedEq, NeedRates, BoundMuon(iX), &
          ActiveMatter(1,iX), ActiveMatter(2,iX), &
          EmAbECIso(:,iX), Enabled(:,iX), &
          HaveCoeffState(iX), LastCoeffT(iX), LastCoeffYe(iX), &
          LastCoeffYm(iX), &
          LastCoeffYp(iX), LastCoeffMuM(iX), LastHaveMuM(iX), &
          T(iX), HaveMuE(iX), HaveMuM(iX), HaveMuNP(iX), &
          MuE(iX), MuM(iX), MuN(iX), MuP(iX), MuonPairCap(iX), &
          kT(iX), T_MeV(iX), Log10T(iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), Log_F0(:,iX), Log_OneMinusF0(:,iX), &
          EqIsZero(:,iX), &
          ValuesReady(iX), Dnu_0_Ready(iX), RatesReady(iX), ActualCoeffs(iX), &
          WorkCounts(iWork_TargetEvaluations,iX), WorkCounts(iWork_CoefficientEvaluations,iX), &
          NeedRatesOut, ReuseNonMuon(iX), ReuseMuon(iX), Error, EvalOp, EvalReason )
      WorkCounts(iWork_CoefficientCalls,iX) = WorkCounts(iWork_CoefficientCalls,iX) + 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)      = EvalOp
        ReasonCode(iX)  = EvalReason
        PointStatus(iX) = -1
        CYCLE
      END IF

      HasGuessT(iX) = .FALSE.
      IF ( NeedRatesOut ) THEN
        NeedEval(iX) = 1
        nNeedEval                   = nNeedEval + 1
      ELSE
        LastCoeffT(iX)     = T(iX)
        LastCoeffYe(iX)    = Ye(iX)
        LastCoeffYm(iX)    = Ym(iX)
        LastCoeffYp(iX)    = Ye(iX) + Ym(iX)
        HaveCoeffState(iX) = .TRUE.
      END IF
    END DO
#endif
  END SUBROUTINE RecoverStateAndEquilibrium_Range


  SUBROUTINE EvaluateResidualAndAcceptance_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    ! Host launcher: assemble actual native R, H, G, physical inventories,
    ! run acceptance test and lazy C2P forward-map check, and count remaining active points.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates
    REAL(DP), INTENT(in)  :: dt, DnuMax, Rtol, SourceTolerance
    INTEGER,  INTENT(out) :: nStillActive

    INTEGER  :: iX, iES, iS, iComponent, nES, iMuonPoint, iFirst, iLast, Error, ErrReduce
    LOGICAL  :: ResidualAccepted, HasBetaChg, C2PPass, AnyEnabled, BadNode
    REAL(DP) :: Y_Cur(2), Y_Old(2), Beta(3), dBeta(3)
    REAL(DP) :: BetaDotdI, dExch_Node(4), dFrame_Node(4), dExch_Sum(6), dFrame_Sum(4)
    REAL(DP) :: MovingSrc(6), NumFrameInv, EnergyInv, MomInv(3), FrameInv(4)
    REAL(DP) :: LeptonRes(3), LeptonInv(3), ExchInv(4)
    REAL(DP) :: H_In(6), TauCons_In, G_In(6), H_Inv(7), G_Inv(7)
    REAL(DP) :: dNF_Fwd(4), C2P_Diff(4), MaxDiff(4), SumSq(4), ScaleRatio, NormVal, Term
    REAL(DP) :: PressureChangeLoc(3,3), PressureRefLoc(3,3)
    REAL(DP) :: Dnu_0_Coeff_Loc(3), CoeffCorr_Loc(3), FamCorr_Loc(3)
    REAL(DP) :: FamS1, FamS2, FamS3, SrcI1, SrcI2, SrcI3, SrcI4, SrcI5, SrcI6, SrcI7
    REAL(DP) :: ConsS4, ConsS5, ConsS6, ConsS7, MuonD1, MuonD2
    REAL(DP) :: ExchS3, ExchS4, ExchS5, ExchS6, FrS1, FrS2, FrS3, FrS4
    REAL(DP) :: HI4, HI5, HI6, HI7, GI4, GI5, GI6, GI7
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    INTEGER  :: nRangePoints, nPointNodes, iPointNode, nNeedC2P
    INTEGER  :: iFamily, iField, iRow, nFamilies, nMoments, nAcceptBad, RowIndex(7)
    REAL(DP) :: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, dN_Loc
    REAL(DP) :: MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4
    REAL(DP) :: SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, SqrtW, DnuNorm, MomentumScale, VecNormTmp

    nStillActive = 0
    nNeedC2P     = 0
    nES          = nE_G * nSpecies
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    nPointNodes  = nRangePoints * nES

    ! --- GPU Kernel 2A: Prepare per-node Dnu, Inu, dDnu_Eq, InvW2, NodeEnergy, InSterbenz ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, AnyEnabled, BadNode, iComponent ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, AnyEnabled, BadNode, iComponent ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 ) THEN
        NodeError(iES,iX) = 0
        CYCLE
      END IF
      Dnu(iES,iX)         = DI_Capped(1,iES,iX)
      Inu(1,iES,iX)       = DI_Capped(2,iES,iX)
      Inu(2,iES,iX)       = DI_Capped(3,iES,iX)
      Inu(3,iES,iX)       = DI_Capped(4,iES,iX)
      OneMinusDnu(iES,iX) = One - Dnu(iES,iX)
      dDnu_Eq(iES,iX)     = ( DI_In(1,iES,iX) - Dnu_0_Node(iES,iX) ) &
                          + dDI(1,iES,iX) + ( DI_Capped(1,iES,iX) - DI_Uncapped(1,iES,iX) )
      IF ( DI_Uncapped(1,iES,iX) == Zero ) THEN
        dDnu_Eq(iES,iX) = -Dnu_0_Node(iES,iX)
      ELSE IF ( DI_Uncapped(1,iES,iX) > DnuMax ) THEN
        dDnu_Eq(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
      END IF

      AnyEnabled = .FALSE.
      DO iComponent = 1, nCollisionProcesses
        IF ( Enabled(iComponent,iX) ) AnyEnabled = .TRUE.
      END DO
      BadNode = ( W2_Node(iES,iX) <= Zero .OR. W3_Node(iES,iX) <= Zero &
                  .OR. Chi(iES,iX) < Zero .OR. Sigma(iES,iX) < Zero &
                  .OR. Dnu_0_Node(iES,iX) < Zero .OR. Dnu_0_Node(iES,iX) > One &
                  .OR. OneMinusDnu_0(iES,iX) < Zero .OR. OneMinusDnu_0(iES,iX) > One )
      IF ( AnyEnabled ) THEN
        BadNode = BadNode .OR. ( Dnu(iES,iX) < Zero .OR. Dnu(iES,iX) > One &
                                 .OR. OneMinusDnu(iES,iX) < Zero .OR. OneMinusDnu(iES,iX) > One )
      END IF
      IF ( BadNode ) THEN
        NodeError(iES,iX) = 1
      ELSE
        NodeError(iES,iX)  = 0
        NodeWeight(iES,iX) = One / W2_Node(iES,iX)
        NodeDir(iES,iX)    = W3_Node(iES,iX) * NodeWeight(iES,iX)
        InSterbenz(iES,iX) = InSterbenzInterval( Dnu(iES,iX), Dnu_0_Node(iES,iX) )
      END IF
    END DO

    ! --- GPU Kernel 2B: Race-free per-(iX,iES) collision source + exchange/frame/inventory terms ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, iMuonPoint, Dnu_0_Coeff_Loc, CoeffCorr_Loc, Error, &
    !$OMP          Beta, dBeta, BetaDotdI, dExch_Node, dFrame_Node, NumFrameInv, EnergyInv, MomInv, FrameInv ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES, dt )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, iMuonPoint, Dnu_0_Coeff_Loc, CoeffCorr_Loc, Error, &
    !$ACC          Beta, dBeta, BetaDotdI, dExch_Node, dFrame_Node, NumFrameInv, EnergyInv, MomInv, FrameInv ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES, dt )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE
      iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
      CALL ComputeCollisionSources_Node &
        ( iES, nE_G, nSpecies, Enabled(:,iX), W2_Node(:,iX), W3_Node(:,iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), dDnu_Eq(:,iX), Inu(:,iES,iX), &
          Dnu(:,iX), OneMinusDnu(:,iX), Chi(iES,iX), Sigma(iES,iX), &
          TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
          TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
          TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), &
          FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
          PreserveIMDProd(iX), HasAnyScat(iX), HasAnyPair(iX), &
          HasAnyFlavScat(iX), ActiveMatter(2,iX), &
          NodeWeight(:,iX), NodeDir(:,iX), InSterbenz(:,iX), &
          Dnu_0_Coeff_Loc, CoeffCorr_Loc, &
          Source(1,iES,iX), Source(2:4,iES,iX), Prod(iES,iX), Relax(iES,iX), AngDamp(iES,iX), &
          NodePartial(1:13,iES,iX), Error )
      IF ( Error /= 0 ) THEN
        NodeError(iES,iX) = Error
        CYCLE
      END IF
      IF ( Enabled(iProc_IMD,iX) ) THEN
        Dnu_0_Coeff(1:3,iES,iMuonPoint) = Dnu_0_Coeff_Loc(1:3)
        CoeffCorr(1:3,iES,iMuonPoint)   = CoeffCorr_Loc(1:3)
      END IF
      RadRes(1,iES,iX) = dNF(1,iES,iX) - dt * Source(1,iES,iX)
      RadRes(2,iES,iX) = dNF(2,iES,iX) - dt * Source(2,iES,iX)
      RadRes(3,iES,iX) = dNF(3,iES,iX) - dt * Source(3,iES,iX)
      RadRes(4,iES,iX) = dNF(4,iES,iX) - dt * Source(4,iES,iX)
      Damp(1,iES,iX)   = One + dt * Relax(iES,iX)
      Damp(2,iES,iX)   = One + dt * AngDamp(iES,iX)
      Damp(3,iES,iX)   = One + dt * AngDamp(iES,iX)
      Damp(4,iES,iX)   = One + dt * AngDamp(iES,iX)

      Beta  = V(:,iX)
      dBeta = -dMatter(4:6,iX)

      NodePartial(14,iES,iX) = W3_Node(iES,iX) * Source(2,iES,iX)
      NodePartial(15,iES,iX) = W3_Node(iES,iX) * Source(3,iES,iX)
      NodePartial(16,iES,iX) = W3_Node(iES,iX) * Source(4,iES,iX)
      NodePartial(17,iES,iX) = W3_Node(iES,iX) * AngDamp(iES,iX) * ABS( Inu(1,iES,iX) )
      NodePartial(18,iES,iX) = W3_Node(iES,iX) * AngDamp(iES,iX) * ABS( Inu(2,iES,iX) )
      NodePartial(19,iES,iX) = W3_Node(iES,iX) * AngDamp(iES,iX) * ABS( Inu(3,iES,iX) )

      BetaDotdI = Beta(1) * dDI(2,iES,iX) + Beta(2) * dDI(3,iES,iX) + Beta(3) * dDI(4,iES,iX) &
                + dBeta(1) * DI_In(2,iES,iX) + dBeta(2) * DI_In(3,iES,iX) + dBeta(3) * DI_In(4,iES,iX)

      dExch_Node(1)   = dNF(1,iES,iX) + BetaDotdI - InitC2P_Res(1,iES,iX)
      dExch_Node(2:4) = dNF(2:4,iES,iX) + Beta * dDI(1,iES,iX) &
                      + dBeta * DI_In(1,iES,iX) - InitC2P_Res(2:4,iES,iX)

      dFrame_Node(1)   = dBeta(1) * DI_In(2,iES,iX) + dBeta(2) * DI_In(3,iES,iX) + dBeta(3) * DI_In(4,iES,iX) &
                       + Beta(1) * ( dDI(2,iES,iX) - dNF(2,iES,iX) ) &
                       + Beta(2) * ( dDI(3,iES,iX) - dNF(3,iES,iX) ) &
                       + Beta(3) * ( dDI(4,iES,iX) - dNF(4,iES,iX) ) - InitC2P_Res(1,iES,iX)
      dFrame_Node(2:4) = dBeta * DI_In(1,iES,iX) &
                       + Beta * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(2:4,iES,iX)

      NodePartial(20:23,iES,iX) = W3_Node(iES,iX) * dExch_Node(1:4)
      NodePartial(24:27,iES,iX) = W3_Node(iES,iX) * dFrame_Node(1:4)

      NumFrameInv = ABS( Beta(1) ) * ABS( dDI(2,iES,iX) ) + ABS( Beta(2) ) * ABS( dDI(3,iES,iX) ) &
                  + ABS( Beta(3) ) * ABS( dDI(4,iES,iX) ) &
                  + ABS( dBeta(1) ) * ABS( DI_In(2,iES,iX) ) + ABS( dBeta(2) ) * ABS( DI_In(3,iES,iX) ) &
                  + ABS( dBeta(3) ) * ABS( DI_In(4,iES,iX) )
      EnergyInv   = ABS( dNF(1,iES,iX) ) + NumFrameInv + ABS( InitC2P_Res(1,iES,iX) )
      MomInv      = ABS( dNF(2:4,iES,iX) ) + ABS( Beta ) * ABS( dDI(1,iES,iX) ) &
                  + ABS( dBeta ) * ABS( DI_In(1,iES,iX) ) + ABS( InitC2P_Res(2:4,iES,iX) )
      NodePartial(28,iES,iX)    = W3_Node(iES,iX) * EnergyInv
      NodePartial(29:31,iES,iX) = W3_Node(iES,iX) * MomInv(1:3)

      FrameInv(1)   = ABS( dBeta(1) ) * ABS( DI_In(2,iES,iX) ) + ABS( dBeta(2) ) * ABS( DI_In(3,iES,iX) ) &
                    + ABS( dBeta(3) ) * ABS( DI_In(4,iES,iX) ) &
                    + ABS( Beta(1) ) * ( ABS( dDI(2,iES,iX) ) + ABS( dNF(2,iES,iX) ) ) &
                    + ABS( Beta(2) ) * ( ABS( dDI(3,iES,iX) ) + ABS( dNF(3,iES,iX) ) ) &
                    + ABS( Beta(3) ) * ( ABS( dDI(4,iES,iX) ) + ABS( dNF(4,iES,iX) ) ) &
                    + ABS( InitC2P_Res(1,iES,iX) )
      FrameInv(2:4) = ABS( dBeta ) * ABS( DI_In(1,iES,iX) ) &
                    + ABS( Beta ) * ( ABS( dDI(1,iES,iX) ) + ABS( dNF(1,iES,iX) ) ) &
                    + ABS( InitC2P_Res(2:4,iES,iX) )
      NodePartial(32:35,iES,iX) = W3_Node(iES,iX) * FrameInv(1:4)
    END DO

    ! --- GPU Kernel 2C: Team-parallel per-point reductions & acceptance (zero hardcoded GPU params) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE &
    !$OMP PRIVATE( iS, iFirst, iLast, iComponent, iField, iRow, iMuonPoint, nFamilies, nMoments, &
    !$OMP          RowIndex, Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$OMP          Y_Cur, Y_Old, Beta, dExch_Sum, dFrame_Sum, MovingSrc, &
    !$OMP          LeptonRes, LeptonInv, H_In, TauCons_In, G_In, H_Inv, G_Inv, FamCorr_Loc, &
    !$OMP          FamS1, FamS2, FamS3, SrcI1, SrcI2, SrcI3, SrcI4, SrcI5, SrcI6, SrcI7, &
    !$OMP          ConsS4, ConsS5, ConsS6, ConsS7, MuonD1, MuonD2, &
    !$OMP          ExchS3, ExchS4, ExchS5, ExchS6, FrS1, FrS2, FrS3, FrS4, &
    !$OMP          HI4, HI5, HI6, HI7, GI4, GI5, GI6, GI7, &
    !$OMP          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
    !$OMP          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$OMP          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, MomentumScale, VecNormTmp ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax, Rtol, SourceTolerance, MaxUpdates ) &
    !$OMP REDUCTION( +: nStillActive, nNeedC2P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG &
    !$ACC PRIVATE( iS, iFirst, iLast, iComponent, iField, iRow, iMuonPoint, nFamilies, nMoments, &
    !$ACC          RowIndex, Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$ACC          Y_Cur, Y_Old, Beta, dExch_Sum, dFrame_Sum, MovingSrc, &
    !$ACC          LeptonRes, LeptonInv, H_In, TauCons_In, G_In, H_Inv, G_Inv, FamCorr_Loc, &
    !$ACC          FamS1, FamS2, FamS3, SrcI1, SrcI2, SrcI3, SrcI4, SrcI5, SrcI6, SrcI7, &
    !$ACC          ConsS4, ConsS5, ConsS6, ConsS7, MuonD1, MuonD2, &
    !$ACC          ExchS3, ExchS4, ExchS5, ExchS6, FrS1, FrS2, FrS3, FrS4, &
    !$ACC          HI4, HI5, HI6, HI7, GI4, GI5, GI6, GI7, &
    !$ACC          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
    !$ACC          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$ACC          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, MomentumScale, VecNormTmp ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax, Rtol, SourceTolerance, MaxUpdates ) &
    !$ACC REDUCTION( +: nStillActive, nNeedC2P )
#endif
    DO iX = iX_Start, iX_End
      NeedC2PCheck(iX) = 0
      IF ( PointStatus(iX) /= 1 ) CYCLE

      iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
      ErrReduce  = 0
      IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) ErrReduce = 1
      IF ( ( Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) .OR. Enabled(iProc_IMD,iX) ) &
           .AND. nSpecies < 4 ) ErrReduce = 1

      FamS1  = Zero; FamS2  = Zero; FamS3  = Zero
      SrcI1  = Zero; SrcI2  = Zero; SrcI3  = Zero; SrcI4 = Zero
      SrcI5  = Zero; SrcI6  = Zero; SrcI7  = Zero
      ConsS4 = Zero; ConsS5 = Zero; ConsS6 = Zero; ConsS7 = Zero
      MuonD1 = Zero; MuonD2 = Zero
      ExchS3 = Zero; ExchS4 = Zero; ExchS5 = Zero; ExchS6 = Zero
      FrS1   = Zero; FrS2   = Zero; FrS3   = Zero; FrS4   = Zero
      HI4    = Zero; HI5    = Zero; HI6    = Zero; HI7    = Zero
      GI4    = Zero; GI5    = Zero; GI6    = Zero; GI7    = Zero
      IntChg1 = Zero; IntChg2 = Zero; LepRes3 = Zero
      LepInv1 = Zero; LepInv2 = Zero; LepInv3 = Zero
      nAcceptBad = 0

#if defined(THORNADO_OMP_OL)
      !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, dN_Loc ) &
      !$OMP REDUCTION( MAX: ErrReduce ) &
      !$OMP REDUCTION( +: FamS1, FamS2, FamS3, SrcI1, SrcI2, SrcI3, ConsS4, SrcI4, MuonD1, MuonD2, &
      !$OMP               ConsS5, ConsS6, ConsS7, SrcI5, SrcI6, SrcI7, ExchS3, ExchS4, ExchS5, ExchS6, &
      !$OMP               FrS1, FrS2, FrS3, FrS4, HI4, HI5, HI6, HI7, GI4, GI5, GI6, GI7, &
      !$OMP               IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, nAcceptBad )
#elif defined(THORNADO_OACC)
      !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, dN_Loc ) &
      !$ACC REDUCTION( MAX: ErrReduce ) &
      !$ACC REDUCTION( +: FamS1, FamS2, FamS3, SrcI1, SrcI2, SrcI3, ConsS4, SrcI4, MuonD1, MuonD2, &
      !$ACC               ConsS5, ConsS6, ConsS7, SrcI5, SrcI6, SrcI7, ExchS3, ExchS4, ExchS5, ExchS6, &
      !$ACC               FrS1, FrS2, FrS3, FrS4, HI4, HI5, HI6, HI7, GI4, GI5, GI6, GI7, &
      !$ACC               IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, nAcceptBad )
#endif
      DO iES = 1, nES
        IF ( NodeError(iES,iX) /= 0 ) ErrReduce = MAX( ErrReduce, NodeError(iES,iX) )
        FamS1  = FamS1  + NodePartial(1,iES,iX)
        FamS2  = FamS2  + NodePartial(2,iES,iX)
        FamS3  = FamS3  + NodePartial(3,iES,iX)
        SrcI1  = SrcI1  + NodePartial(4,iES,iX)
        SrcI2  = SrcI2  + NodePartial(5,iES,iX)
        SrcI3  = SrcI3  + NodePartial(6,iES,iX)
        ConsS4 = ConsS4 + NodePartial(7,iES,iX)
        SrcI4  = SrcI4  + NodePartial(8,iES,iX)
        MuonD1 = MuonD1 + NodePartial(9,iES,iX)
        MuonD2 = MuonD2 + NodePartial(10,iES,iX)
        ConsS5 = ConsS5 + NodePartial(14,iES,iX)
        ConsS6 = ConsS6 + NodePartial(15,iES,iX)
        ConsS7 = ConsS7 + NodePartial(16,iES,iX)
        SrcI5  = SrcI5  + NodePartial(17,iES,iX)
        SrcI6  = SrcI6  + NodePartial(18,iES,iX)
        SrcI7  = SrcI7  + NodePartial(19,iES,iX)
        ExchS3 = ExchS3 + NodePartial(20,iES,iX)
        ExchS4 = ExchS4 + NodePartial(21,iES,iX)
        ExchS5 = ExchS5 + NodePartial(22,iES,iX)
        ExchS6 = ExchS6 + NodePartial(23,iES,iX)
        FrS1   = FrS1   + NodePartial(24,iES,iX)
        FrS2   = FrS2   + NodePartial(25,iES,iX)
        FrS3   = FrS3   + NodePartial(26,iES,iX)
        FrS4   = FrS4   + NodePartial(27,iES,iX)
        HI4    = HI4    + NodePartial(28,iES,iX)
        HI5    = HI5    + NodePartial(29,iES,iX)
        HI6    = HI6    + NodePartial(30,iES,iX)
        HI7    = HI7    + NodePartial(31,iES,iX)
        GI4    = GI4    + NodePartial(32,iES,iX)
        GI5    = GI5    + NodePartial(33,iES,iX)
        GI6    = GI6    + NodePartial(34,iES,iX)
        GI7    = GI7    + NodePartial(35,iES,iX)

        ! Native lepton conservation contraction (ComputeLeptonConservation).
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        dN_Loc  = U_FP( nConservedMoments * ( iES - 1 ) + 1, iX )
        IF ( iFamily == 1 ) THEN
          IntChg1 = IntChg1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
          LepInv1 = LepInv1 + W2_Node(iES,iX) * ABS( dN_Loc )
        ELSE IF ( iFamily == 2 ) THEN
          IntChg2 = IntChg2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
          LepInv2 = LepInv2 + W2_Node(iES,iX) * ABS( dN_Loc )
        ELSE
          LepRes3 = LepRes3 - ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
          LepInv3 = LepInv3 + W2_Node(iES,iX) * ABS( dN_Loc )
        END IF

        ! Admissibility input validation for CheckAcceptance_TwoMoment_OrderV.
        IF ( W2_Node(iES,iX) <= Zero &
             .OR. Dnu(iES,iX) < Zero .OR. Dnu(iES,iX) > DnuMax &
             .OR. ANY( ABS( Inu(:,iES,iX) ) > Dnu(iES,iX) ) &
             .OR. .NOT. ( ComputeFluxNorm_Scalar( Inu(:,iES,iX) ) <= Dnu(iES,iX) ) &
             .OR. ANY( Damp(:,iES,iX) < One ) ) THEN
          nAcceptBad = nAcceptBad + 1
        END IF
      END DO

      WorkCounts(iWork_SourceEvaluations,iX) = WorkCounts(iWork_SourceEvaluations,iX) + 1
      IF ( ErrReduce /= 0 ) THEN
        StatusCode(iX)  = ErrReduce
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_InitialResidual
        PointStatus(iX) = -1
        CYCLE
      END IF

      Beta = V(:,iX)
      IF ( Enabled(iProc_IMD,iX) ) THEN
        FamilySource(:,iX) = Zero
        FamCorr_Loc        = Zero
        DO iES = 1, nES
          DO iComponent = 1, 3
            CALL AccumulateFamilySource( NodePartial(iComponent,iES,iX), &
              FamilySource(iComponent,iX), FamCorr_Loc(iComponent) )
            CALL AccumulateFamilySource( NodePartial(10+iComponent,iES,iX), &
              FamilySource(iComponent,iX), FamCorr_Loc(iComponent) )
          END DO
        END DO
        CALL FinalizeFamilySource &
          ( nES, Dnu_0_Node(:,iX), Dnu_0_Coeff(:,:,iMuonPoint), CoeffCorr(:,:,iMuonPoint), &
            FamilySource(:,iX), FamCorr_Loc )
      ELSE
        FamilySource(1,iX) = FamS1
        FamilySource(2,iX) = FamS2
        FamilySource(3,iX) = FamS3
      END IF
      ConservedSrc(1:3,iX) = FamilySource(1:3,iX)
      ConservedSrc(4,iX)   = ConsS4
      ConservedSrc(5,iX)   = ConsS5
      ConservedSrc(6,iX)   = ConsS6
      ConservedSrc(7,iX)   = ConsS7
      SourceInv(1,iX)      = SrcI1
      SourceInv(2,iX)      = SrcI2
      SourceInv(3,iX)      = SrcI3
      SourceInv(4,iX)      = SrcI4
      SourceInv(5,iX)      = SrcI5
      SourceInv(6,iX)      = SrcI6
      SourceInv(7,iX)      = SrcI7
      MuonDestr(1,iX)      = MuonD1
      MuonDestr(2,iX)      = MuonD2

      dExch_Sum(1:2) = Zero
      dExch_Sum(3)   = ExchS3
      dExch_Sum(4)   = ExchS4
      dExch_Sum(5)   = ExchS5
      dExch_Sum(6)   = ExchS6
      dFrame_Sum(1)  = FrS1
      dFrame_Sum(2)  = FrS2
      dFrame_Sum(3)  = FrS3
      dFrame_Sum(4)  = FrS4
      H_Inv(1)       = ABS( dMatter(1,iX) )
      H_Inv(2)       = ABS( dMatter(2,iX) )
      H_Inv(3)       = Zero
      H_Inv(4)       = ABS( dMatter(3,iX) ) + HI4
      H_Inv(5)       = ABS( dMatter(4,iX) ) + HI5
      H_Inv(6)       = ABS( dMatter(5,iX) ) + HI6
      H_Inv(7)       = ABS( dMatter(6,iX) ) + HI7
      G_Inv(1:3)     = H_Inv(1:3)
      G_Inv(4)       = ABS( dMatter(3,iX) ) + GI4
      G_Inv(5)       = ABS( dMatter(4,iX) ) + GI5
      G_Inv(6)       = ABS( dMatter(5,iX) ) + GI6
      G_Inv(7)       = ABS( dMatter(6,iX) ) + GI7

      H_In         = dMatter(:,iX) - dExch_Sum
      LeptonRes(1) = U_FP(FamilyOffset + 1, iX) - IntChg1
      LeptonRes(2) = U_FP(FamilyOffset + 2, iX) - IntChg2
      LeptonRes(3) = LepRes3
      LeptonInv(1) = ABS( U_FP(FamilyOffset + 1, iX) ) + LepInv1
      LeptonInv(2) = ABS( U_FP(FamilyOffset + 2, iX) ) + LepInv2
      LeptonInv(3) = LepInv3
      H_In(1:2)    = LeptonRes(1:2)
      TauCons_In   = LeptonRes(3)
      H_Inv(1:3)   = LeptonInv

      MovingSrc(1:2) = FamilySource(1:2,iX)
      MovingSrc(3)   = ConservedSrc(4,iX) + DOT_PRODUCT( Beta, ConservedSrc(5:7,iX) )
      MovingSrc(4:6) = ConservedSrc(5:7,iX) + Beta * ConservedSrc(4,iX)

      G_In      = dMatter(:,iX) - dt * MovingSrc
      G_In(3:6) = G_In(3:6) - dFrame_Sum

      G_Inv(1:3) = G_Inv(1:3) + dt * SourceInv(1:3,iX)
      G_Inv(4)   = G_Inv(4) &
        + dt * ( SourceInv(4,iX) + DOT_PRODUCT( ABS( Beta ), SourceInv(5:7,iX) ) )
      G_Inv(5:7) = G_Inv(5:7) &
        + dt * ( SourceInv(5:7,iX) + ABS( Beta ) * SourceInv(4,iX) )

      IF ( .NOT. AcceptReady(iX) ) THEN
        CALL ComputeInitialRadiationNorm &
          ( nE_G, nSpecies, W2_Node(:,iX), RadRes(:,:,iX), &
            Damp(:,:,iX), InitRadNorm(:,iX), Error )
        IF ( Error /= 0 ) THEN
          StatusCode(iX)  = Error
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_InitialAccept
          PointStatus(iX) = -1
          CYCLE
        END IF
        AcceptReady(iX) = .TRUE.
      END IF

      Y_Cur(1) = Ye(iX)
      Y_Cur(2) = Ym(iX)
      Y_Old(1) = Ye_old(iX)
      Y_Old(2) = Ym_old(iX)

      ! Team-parallel CheckAcceptance_TwoMoment_OrderV (sec:acceptanceexact).
      ResidualAccepted       = .FALSE.
      RadiationTest(:,:,iX)  = 0
      ConservationTest(:,iX) = 0
      SourceTest(:,iX)       = 0
      RadResNorm(:,:,iX)     = Zero
      SpeciesScale(:,iX)     = Zero
      H_Res(:,iX)            = Zero
      H_Scale(:,iX)          = Zero
      G_Res(:,iX)            = Zero
      G_Scale(:,iX)          = Zero
      nFamilies              = nSpecies / 2
      nMoments               = nFamilies + 4
      Error                  = 0
      IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 &
           .OR. Rtol <= Zero .OR. SourceTolerance <= Zero &
           .OR. .NOT. ( ComputeFluxNorm_Scalar( Beta ) < One ) &
           .OR. ( ActiveMatter(2,iX) .AND. nFamilies < 2 ) &
           .OR. nAcceptBad > 0 &
           .OR. ANY( H_Inv < Zero ) .OR. ANY( G_Inv < Zero ) ) THEN
        Error = 1
      END IF

      IF ( Error == 0 ) THEN
        H_Res(1:2,iX) = H_In(1:2)
        H_Res(3,iX)   = TauCons_In
        H_Res(4:7,iX) = H_In(3:6)
        H_Scale(:,iX) = H_Inv
        G_Res(1:2,iX) = G_In(1:2)
        G_Res(3,iX)   = Zero
        G_Res(4:7,iX) = G_In(3:6)

        DO iRow = 1, nFamilies
          RowIndex(iRow) = iRow
        END DO
        RowIndex(nFamilies+1) = 4
        RowIndex(nFamilies+2) = 5
        RowIndex(nFamilies+3) = 6
        RowIndex(nFamilies+4) = 7

        DO iS = 1, nSpecies
          iFirst  = ( iS - 1 ) * nE_G + 1
          iLast   = iS * nE_G
          MaxDnu  = Zero
          MaxRes1 = Zero; MaxRes2 = Zero; MaxRes3 = Zero; MaxRes4 = Zero
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iES, SqrtW, Term ) &
          !$OMP REDUCTION( MAX: MaxDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4 )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iES, SqrtW, Term ) &
          !$ACC REDUCTION( MAX: MaxDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4 )
#endif
          DO iES = iFirst, iLast
            SqrtW   = SQRT( W2_Node(iES,iX) )
            Term    = ABS( SqrtW * Dnu(iES,iX) )
            MaxDnu  = MAX( MaxDnu, Term )
            Term    = ABS( ( SqrtW * RadRes(1,iES,iX) ) / Damp(1,iES,iX) )
            MaxRes1 = MAX( MaxRes1, Term )
            Term    = ABS( ( SqrtW * RadRes(2,iES,iX) ) / Damp(2,iES,iX) )
            MaxRes2 = MAX( MaxRes2, Term )
            Term    = ABS( ( SqrtW * RadRes(3,iES,iX) ) / Damp(3,iES,iX) )
            MaxRes3 = MAX( MaxRes3, Term )
            Term    = ABS( ( SqrtW * RadRes(4,iES,iX) ) / Damp(4,iES,iX) )
            MaxRes4 = MAX( MaxRes4, Term )
          END DO

          SumSqDnu  = Zero
          SumSqRes1 = Zero; SumSqRes2 = Zero; SumSqRes3 = Zero; SumSqRes4 = Zero
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iES, SqrtW, Term ) &
          !$OMP REDUCTION( +: SumSqDnu, SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4 )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iES, SqrtW, Term ) &
          !$ACC REDUCTION( +: SumSqDnu, SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4 )
#endif
          DO iES = iFirst, iLast
            SqrtW = SQRT( W2_Node(iES,iX) )
            IF ( MaxDnu > Zero ) THEN
              Term     = ( SqrtW * Dnu(iES,iX) ) / MaxDnu
              SumSqDnu = SumSqDnu + Term * Term
            END IF
            IF ( MaxRes1 > Zero ) THEN
              Term      = ( ( SqrtW * RadRes(1,iES,iX) ) / Damp(1,iES,iX) ) / MaxRes1
              SumSqRes1 = SumSqRes1 + Term * Term
            END IF
            IF ( MaxRes2 > Zero ) THEN
              Term      = ( ( SqrtW * RadRes(2,iES,iX) ) / Damp(2,iES,iX) ) / MaxRes2
              SumSqRes2 = SumSqRes2 + Term * Term
            END IF
            IF ( MaxRes3 > Zero ) THEN
              Term      = ( ( SqrtW * RadRes(3,iES,iX) ) / Damp(3,iES,iX) ) / MaxRes3
              SumSqRes3 = SumSqRes3 + Term * Term
            END IF
            IF ( MaxRes4 > Zero ) THEN
              Term      = ( ( SqrtW * RadRes(4,iES,iX) ) / Damp(4,iES,iX) ) / MaxRes4
              SumSqRes4 = SumSqRes4 + Term * Term
            END IF
          END DO

          DnuNorm            = MaxDnu * SQRT( SumSqDnu )
          SpeciesScale(iS,iX) = MAX( DnuNorm, InitialNormScaleFraction * InitRadNorm(iS,iX) )
          RadResNorm(1,iS,iX) = MaxRes1 * SQRT( SumSqRes1 )
          RadResNorm(2,iS,iX) = MaxRes2 * SQRT( SumSqRes2 )
          RadResNorm(3,iS,iX) = MaxRes3 * SQRT( SumSqRes3 )
          RadResNorm(4,iS,iX) = MaxRes4 * SQRT( SumSqRes4 )
          DO iField = 1, 4
            CALL CompareAcceptance( RadResNorm(iField,iS,iX), SpeciesScale(iS,iX), &
                                    Rtol, Zero, Zero, RadiationTest(iField,iS,iX), Error )
            IF ( Error /= 0 ) EXIT
          END DO
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        DO iRow = 1, nMoments
          iField = RowIndex(iRow)
          CALL CheckConservation( H_Res(iField,iX), H_Scale(iField,iX), ConservationTest(iField,iX), Error )
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        G_Scale(:,iX) = G_Inv
        DO iRow = 1, MIN( 2, nFamilies )
          G_Scale(iRow,iX) = ABS( Y_Cur(iRow) ) + ABS( Y_Cur(iRow) + G_Res(iRow,iX) ) &
                           + ABS( Y_Old(iRow) )
        END DO
        MomentumScale = MAXVAL( G_Scale(5:7,iX) )
        IF ( MomentumScale > Zero ) THEN
          CALL VectorNorm2_Kernel( 3, G_Scale(5:7,iX) / MomentumScale, 1, VecNormTmp )
          MomentumScale = MomentumScale * VecNormTmp
        END IF
        G_Scale(5:7,iX) = MomentumScale
        DO iRow = 1, 7
          IF ( iRow == 3 ) CYCLE
          IF ( iRow <= 2 ) THEN
            IF ( iRow > nFamilies .OR. .NOT. ActiveMatter(iRow,iX) ) CYCLE
          END IF
          CALL CompareAcceptance( G_Res(iRow,iX), G_Scale(iRow,iX), SourceTolerance, SQRT( TINY( One ) ), &
                                  Zero, SourceTest(iRow,iX), Error )
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        ResidualAccepted = .NOT. ( ANY( RadiationTest(:,:,iX) == 2 ) &
          .OR. ANY( ConservationTest(:,iX) == 2 ) .OR. ANY( SourceTest(:,iX) == 2 ) )
      END IF
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_InitialAccept
        PointStatus(iX) = -1
        CYCLE
      END IF

      IF ( InitEval(iX) ) FirstRadScale(:,iX) = SpeciesScale(:,iX)
      IF ( ResidualAccepted ) THEN
        NeedC2PCheck(iX) = 1
        nNeedC2P         = nNeedC2P + 1
        CYCLE
      END IF
      IF ( IterCount(iX) == MaxUpdates ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
        CYCLE
      END IF
      nStillActive = nStillActive + 1
    END DO

    ! --- GPU Kernel 2D: Lazy forward-map C2P compatibility check (parallel per node, only when nNeedC2P > 0) ---
    IF ( nNeedC2P > 0 ) THEN
      ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
      ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iX, iES, Beta, dBeta, HasBetaChg, BetaDotdI, PressureChangeLoc, PressureRefLoc, &
      !$OMP          dNF_Fwd, C2P_Diff, iComponent, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iES, Beta, dBeta, HasBetaChg, BetaDotdI, PressureChangeLoc, PressureRefLoc, &
      !$ACC          dNF_Fwd, C2P_Diff, iComponent, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#endif
      DO iPointNode = 1, nPointNodes
        iX  = iX_Start + ( iPointNode - 1 ) / nES
        iES = iPointNode - ( iX - iX_Start ) * nES
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        Beta       = V(:,iX)
        dBeta      = -dMatter(4:6,iX)
        HasBetaChg = ANY( dBeta /= Zero )
        BetaDotdI  = DOT_PRODUCT( Beta, dDI(2:4,iES,iX) ) + DOT_PRODUCT( dBeta, DI_In(2:4,iES,iX) )
        CALL ComputeMinerboPressureIncrement_Scalar &
          ( DI_In(1,iES,iX), DI_In(2:4,iES,iX), &
            dDI(1,iES,iX), dDI(2:4,iES,iX), PressureChangeLoc, Error, &
            DnuNew_Option=DI_Uncapped(1,iES,iX), InuNew_Ortho_Option=DI_Uncapped(2:4,iES,iX) )
        IF ( Error /= 0 ) THEN
          NodeError(iES,iX) = Error
          CYCLE
        END IF
        IF ( HasBetaChg ) THEN
          CALL ComputeMinerboPressure_Scalar( DI_In(1,iES,iX), DI_In(2:4,iES,iX), PressureRefLoc, Error )
          IF ( Error /= 0 ) THEN
            NodeError(iES,iX) = Error
            CYCLE
          END IF
        ELSE
          PressureRefLoc = Zero
        END IF
        dNF_Fwd(1)   = ( DI_Uncapped(1,iES,iX) - DI_In(1,iES,iX) ) &
                     + BetaDotdI + InitC2P_Res(1,iES,iX)
        dNF_Fwd(2:4) = dDI(2:4,iES,iX) + MATMUL( PressureChangeLoc, Beta ) &
                     + MATMUL( PressureRefLoc, dBeta ) + InitC2P_Res(2:4,iES,iX)
        C2P_Diff     = dNF_Fwd - dNF(:,iES,iX)
        DO iComponent = 1, nConservedMoments
          NodePartial(iComponent,iES,iX) = ABS( SQRT( W2_Node(iES,iX) ) * C2P_Diff(iComponent) )
        END DO
        NodeError(iES,iX) = 0
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iS, iFirst, iLast, iES, iComponent, C2PPass, MaxDiff, SumSq, Term, ScaleRatio, NormVal ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Rtol, MaxUpdates ) &
      !$OMP REDUCTION( +: nStillActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iS, iFirst, iLast, iES, iComponent, C2PPass, MaxDiff, SumSq, Term, ScaleRatio, NormVal ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Rtol, MaxUpdates ) &
      !$ACC REDUCTION( +: nStillActive )
#endif
      DO iX = iX_Start, iX_End
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        C2PPass = .TRUE.
        DO iS = 1, nSpecies
          iFirst  = ( iS - 1 ) * nE_G + 1
          iLast   = iS * nE_G
          MaxDiff = Zero
          SumSq   = Zero
          DO iES = iFirst, iLast
            IF ( NodeError(iES,iX) /= 0 ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
            DO iComponent = 1, nConservedMoments
              Term = NodePartial(iComponent,iES,iX)
              IF ( Term > Zero ) THEN
                IF ( Term > MaxDiff(iComponent) ) THEN
                  ScaleRatio          = MaxDiff(iComponent) / Term
                  SumSq(iComponent)   = One + SumSq(iComponent) * ( ScaleRatio * ScaleRatio )
                  MaxDiff(iComponent) = Term
                ELSE
                  ScaleRatio        = Term / MaxDiff(iComponent)
                  SumSq(iComponent) = SumSq(iComponent) + ScaleRatio * ScaleRatio
                END IF
              END IF
            END DO
          END DO
          IF ( .NOT. C2PPass ) EXIT
          DO iComponent = 1, nConservedMoments
            NormVal = MaxDiff(iComponent) * SQRT( SumSq(iComponent) )
            IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS,iX) ) ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
          END DO
          IF ( .NOT. C2PPass ) EXIT
        END DO

        IF ( C2PPass ) THEN
          StatusCode(iX)  = 0
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_Accepted
          PointStatus(iX) = 2
          CYCLE
        END IF
        IF ( IterCount(iX) == MaxUpdates ) THEN
          StatusCode(iX)  = 7
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_BudgetExhausted
          PointStatus(iX) = -1
          CYCLE
        END IF
        nStillActive = nStillActive + 1
      END DO
    END IF
#else
    nStillActive = 0
    nES          = nE_G * nSpecies
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      nES        = nE_G * nSpecies
      iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
      Beta       = V(:,iX)
      dBeta    = -dMatter(4:6,iX)

      DO iES = 1, nES
        Dnu(iES,iX)           = DI_Capped(1,iES,iX)
        Inu(:,iES,iX)         = DI_Capped(2:4,iES,iX)
        OneMinusDnu(iES,iX) = One - Dnu(iES,iX)
        dDnu_Eq(iES,iX)  = ( DI_In(1,iES,iX) - Dnu_0_Node(iES,iX) ) &
          + dDI(1,iES,iX) + ( DI_Capped(1,iES,iX) - DI_Uncapped(1,iES,iX) )

        IF ( DI_Uncapped(1,iES,iX) == Zero ) THEN
          dDnu_Eq(iES,iX) = -Dnu_0_Node(iES,iX)
        END IF
        IF ( DI_Uncapped(1,iES,iX) <= DnuMax ) CYCLE
        dDnu_Eq(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
      END DO

      MuonDestr(:,iX) = Zero
      CALL ComputeCollisionSources &
        ( nE_G, nSpecies, Enabled(:,iX), W2_Node(:,iX), W3_Node(:,iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), dDnu_Eq(:,iX), Inu(:,:,iX), &
          Dnu(:,iX), OneMinusDnu(:,iX), &
          Chi(:,iX), Sigma(:,iX), &
          TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
          TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
          TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), &
          FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
          PreserveIMDProd(iX), HasAnyScat(iX), HasAnyPair(iX), &
          HasAnyFlavScat(iX), ActiveMatter(2,iX), &
          Dnu_0_Coeff(:,:,iMuonPoint), CoeffCorr(:,:,iMuonPoint), &
          NodeWeight(:,iX), NodeDir(:,iX), InSterbenz(:,iX), &
          Source(1,:,iX), Source(2:4,:,iX), FamilySource(:,iX), &
          Prod(:,iX), Relax(:,iX), AngDamp(:,iX), &
          SourceInv(:,iX), ConservedSrc(:,iX), MuonDestr(:,iX), Error )
      WorkCounts(iWork_SourceEvaluations,iX) = WorkCounts(iWork_SourceEvaluations,iX) + 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_InitialResidual
        PointStatus(iX) = -1
        CYCLE
      END IF

      RadRes(:,:,iX) = dNF(:,:,iX) - dt * Source(:,:,iX)
      Damp(1,:,iX)           = One + dt * Relax(:,iX)
      DO iComponent = 2, 4
        Damp(iComponent,:,iX) = One + dt * AngDamp(:,iX)
      END DO

      dExch_Sum      = Zero
      dFrame_Sum    = Zero
      H_Inv(1)    = ABS( dMatter(1,iX) )
      H_Inv(2)    = ABS( dMatter(2,iX) )
      H_Inv(3)    = Zero
      H_Inv(4:7)  = ABS( dMatter(3:6,iX) )
      G_Inv       = H_Inv
      TauCons_In  = Zero

      DO iES = 1, nES
        BetaDotdI = DOT_PRODUCT( Beta, dDI(2:4,iES,iX) ) &
                 + DOT_PRODUCT( dBeta, DI_In(2:4,iES,iX) )

        dExch_Node(1)   = dNF(1,iES,iX) + BetaDotdI - InitC2P_Res(1,iES,iX)
        dExch_Node(2:4) = dNF(2:4,iES,iX) + Beta * dDI(1,iES,iX) &
          + dBeta * DI_In(1,iES,iX) - InitC2P_Res(2:4,iES,iX)

        dFrame_Node(1) = DOT_PRODUCT( dBeta, DI_In(2:4,iES,iX) ) &
          + DOT_PRODUCT( Beta, dDI(2:4,iES,iX) - dNF(2:4,iES,iX) ) &
          - InitC2P_Res(1,iES,iX)
        dFrame_Node(2:4) = dBeta * DI_In(1,iES,iX) &
          + Beta * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) &
          - InitC2P_Res(2:4,iES,iX)

        dExch_Sum(3:6) = dExch_Sum(3:6) + W3_Node(iES,iX) * dExch_Node
        dFrame_Sum    = dFrame_Sum    + W3_Node(iES,iX) * dFrame_Node

        NumFrameInv = DOT_PRODUCT( ABS( Beta ), ABS( dDI(2:4,iES,iX) ) ) &
          + DOT_PRODUCT( ABS( dBeta ), ABS( DI_In(2:4,iES,iX) ) )
        EnergyInv = ABS( dNF(1,iES,iX) ) + NumFrameInv &
          + ABS( InitC2P_Res(1,iES,iX) )
        MomInv = ABS( dNF(2:4,iES,iX) ) + ABS( Beta ) * ABS( dDI(1,iES,iX) ) &
          + ABS( dBeta ) * ABS( DI_In(1,iES,iX) ) &
          + ABS( InitC2P_Res(2:4,iES,iX) )
        ExchInv(1)   = EnergyInv
        ExchInv(2:4) = MomInv
        H_Inv(4:7)   = H_Inv(4:7) + W3_Node(iES,iX) * ExchInv

        FrameInv(1) = DOT_PRODUCT( ABS( dBeta ), ABS( DI_In(2:4,iES,iX) ) ) &
          + DOT_PRODUCT( ABS( Beta ), ABS( dDI(2:4,iES,iX) ) ) &
          + DOT_PRODUCT( ABS( Beta ), ABS( dNF(2:4,iES,iX) ) ) &
          + ABS( InitC2P_Res(1,iES,iX) )
        FrameInv(2:4) = ABS( dBeta ) * ABS( DI_In(1,iES,iX) ) &
          + ABS( Beta ) * ( ABS( dDI(1,iES,iX) ) + ABS( dNF(1,iES,iX) ) ) &
          + ABS( InitC2P_Res(2:4,iES,iX) )
        G_Inv(4:7) = G_Inv(4:7) + W3_Node(iES,iX) * FrameInv
      END DO

      H_In = dMatter(:,iX) - dExch_Sum
      CALL ComputeLeptonConservation( nE_G, nSpecies, W2_Node(:,iX), U_FP(:,iX), LeptonRes, LeptonInv )
      H_In(1:2)  = LeptonRes(1:2)
      TauCons_In = LeptonRes(3)
      H_Inv(1:3) = LeptonInv

      MovingSrc(1:2) = FamilySource(1:2,iX)
      MovingSrc(3)   = ConservedSrc(4,iX) + DOT_PRODUCT( Beta, ConservedSrc(5:7,iX) )
      MovingSrc(4:6) = ConservedSrc(5:7,iX) + Beta * ConservedSrc(4,iX)

      G_In      = dMatter(:,iX) - dt * MovingSrc
      G_In(3:6) = G_In(3:6) - dFrame_Sum

      G_Inv(1:3) = G_Inv(1:3) + dt * SourceInv(1:3,iX)
      G_Inv(4)   = G_Inv(4) &
        + dt * ( SourceInv(4,iX) + DOT_PRODUCT( ABS( Beta ), SourceInv(5:7,iX) ) )
      G_Inv(5:7) = G_Inv(5:7) &
        + dt * ( SourceInv(5:7,iX) + ABS( Beta ) * SourceInv(4,iX) )

      IF ( .NOT. AcceptReady(iX) ) THEN
        CALL ComputeInitialRadiationNorm &
          ( nE_G, nSpecies, W2_Node(:,iX), RadRes(:,:,iX), &
            Damp(:,:,iX), InitRadNorm(:,iX), Error )
        IF ( Error /= 0 ) THEN
          StatusCode(iX)  = Error
          StageCode(iX)      = iStage_BalancedStage
          ReasonCode(iX)  = iReason_InitialAccept
          PointStatus(iX) = -1
          CYCLE
        END IF
        AcceptReady(iX) = .TRUE.
      END IF

      Y_Cur(1) = Ye(iX)
      Y_Cur(2) = Ym(iX)
      Y_Old(1)  = Ye_old(iX)
      Y_Old(2)  = Ym_old(iX)
      CALL CheckAcceptance_TwoMoment_OrderV &
        ( nE_G, nSpecies, DnuMax, W2_Node(:,iX), &
          InitRadNorm(:,iX), &
          Dnu(:,iX), Inu(:,:,iX), V(:,iX), Y_Cur, Y_Old, &
          ActiveMatter(1:2,iX), RadRes(:,:,iX), &
          H_In, TauCons_In, G_In, &
          H_Inv, G_Inv, Damp(:,:,iX), &
          Rtol, SourceTolerance, ResidualAccepted, &
          RadiationTest(:,:,iX), ConservationTest(:,iX), SourceTest(:,iX), &
          RadResNorm(:,:,iX), SpeciesScale(:,iX), &
          H_Res(:,iX), H_Scale(:,iX), &
          G_Res(:,iX), G_Scale(:,iX), Error )
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_InitialAccept
        PointStatus(iX) = -1
        CYCLE
      END IF

      IF ( InitEval(iX) ) FirstRadScale(:,iX) = SpeciesScale(:,iX)
      IF ( ResidualAccepted ) THEN
        ! Lazy forward-map C2P consistency check (invoked only after ResidualAccepted passes).
        C2PPass    = .TRUE.
        HasBetaChg = ANY( dBeta /= Zero )
        DO iS = 1, nSpecies
          iFirst  = ( iS - 1 ) * nE_G + 1
          iLast   = iS * nE_G
          MaxDiff = Zero
          SumSq   = Zero
          DO iES = iFirst, iLast
            BetaDotdI = DOT_PRODUCT( Beta, dDI(2:4,iES,iX) ) &
                     + DOT_PRODUCT( dBeta, DI_In(2:4,iES,iX) )
            CALL ComputeMinerboPressureIncrement_Scalar &
              ( DI_In(1,iES,iX), DI_In(2:4,iES,iX), &
                dDI(1,iES,iX), dDI(2:4,iES,iX), PressureChangeLoc, Error, &
                DnuNew_Option=DI_Uncapped(1,iES,iX), InuNew_Ortho_Option=DI_Uncapped(2:4,iES,iX) )
            IF ( Error /= 0 ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
            IF ( HasBetaChg ) THEN
              CALL ComputeMinerboPressure_Scalar( DI_In(1,iES,iX), &
                                                  DI_In(2:4,iES,iX), PressureRefLoc, Error )
              IF ( Error /= 0 ) THEN
                C2PPass = .FALSE.
                EXIT
              END IF
            ELSE
              PressureRefLoc = Zero
            END IF
            dNF_Fwd(1)   = ( DI_Uncapped(1,iES,iX) - DI_In(1,iES,iX) ) &
                          + BetaDotdI + InitC2P_Res(1,iES,iX)
            dNF_Fwd(2:4) = dDI(2:4,iES,iX) + MATMUL( PressureChangeLoc, Beta ) &
                          + MATMUL( PressureRefLoc, dBeta ) + InitC2P_Res(2:4,iES,iX)
            C2P_Diff    = dNF_Fwd - dNF(:,iES,iX)
            DO iComponent = 1, nConservedMoments
              Term = ABS( SQRT( W2_Node(iES,iX) ) * C2P_Diff(iComponent) )
              IF ( Term > Zero ) THEN
                IF ( Term > MaxDiff(iComponent) ) THEN
                  ScaleRatio          = MaxDiff(iComponent) / Term
                  SumSq(iComponent)   = One + SumSq(iComponent) * ( ScaleRatio * ScaleRatio )
                  MaxDiff(iComponent) = Term
                ELSE
                  ScaleRatio        = Term / MaxDiff(iComponent)
                  SumSq(iComponent) = SumSq(iComponent) + ScaleRatio * ScaleRatio
                END IF
              END IF
            END DO
          END DO
          IF ( .NOT. C2PPass ) EXIT

          DO iComponent = 1, nConservedMoments
            NormVal = MaxDiff(iComponent) * SQRT( SumSq(iComponent) )
            IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS,iX) ) ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
          END DO
          IF ( .NOT. C2PPass ) EXIT
        END DO

        IF ( C2PPass ) THEN
          StatusCode(iX)  = 0
          StageCode(iX)      = iStage_BalancedStage
          ReasonCode(iX)  = iReason_Accepted
          PointStatus(iX) = 2
          CYCLE
        END IF
      END IF
      IF ( IterCount(iX) == MaxUpdates ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
        CYCLE
      END IF
      nStillActive = nStillActive + 1
    END DO
#endif
  END SUBROUTINE EvaluateResidualAndAcceptance_Range


  SUBROUTINE UpdateRadiationMoments_Range( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax )
    ! Host launcher: capped radiation loss + species number-moment
    ! correction for iX = iX_Start..iX_End with direct module-array indexing.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies
    REAL(DP), INTENT(in) :: dt, DnuMax

    INTEGER  :: iX, iES, iFP, nES, Error, NodeErrLoc, EvalReason
    INTEGER  :: iGroup, iLocal, iS, iChannel, iChiral, iFamily, iSpeciesIndex
    INTEGER  :: iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex(2), LocalIndex
    LOGICAL  :: MovingFrame, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, HasFamPair, InSterbenz_2
    REAL(DP) :: Beta(3), PressureBeforeLoc(3,3), UnitTensorBefore(3,3)
    REAL(DP) :: PressureInc(3,3), UnitP(3,3), RatioBefore(3), NormBefore
    REAL(DP) :: Inu_Map(3), dDI_Map(4), FluxRatio_Map(3), dNF_Map_Step(4)
    REAL(DP) :: ConservedCorrection(4)
    REAL(DP) :: RelWeight(nMaxSpecies), NumConst, NumLin, NumQuad
    REAL(DP) :: StepSign, MaxChg, BoundDist, RootFrac, Poly_End
    REAL(DP) :: Gain, Loss, Curr, LinCurr, QuadCurr, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2
    REAL(DP) :: Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2, Poly_C0, Poly_C1, Poly_C2, Dnu_New
    REAL(DP) :: FamilyWeight(2), SpeciesResidual(2), ConservedSlope(2), EmAbSlope(2), PairSlope(2), FlavorSlope(2)
    REAL(DP) :: BaseSlope(2), ColScale(2), BaseFrac(2), PairFrac(2), ScaledDet, SpeciesStep(2)
    REAL(DP) :: SumCurr, SumPair1, SumPair2, SumFlav
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    INTEGER  :: nRangePoints, nPointCoords, iPointCoord, nPointNodes, iPointNode, nNeedPairCorr

    nES          = nE_G * nSpecies
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    nPointCoords = nRangePoints * nVar_FP
    nPointNodes  = nRangePoints * nES

    ! --- GPU Kernel 3A: Copy U_Base = U_FP across all (iX, iFP) ---
    ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
    DO iPointCoord = 1, nPointCoords
      iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
      iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
      IF ( PointStatus(iX) /= 1 ) CYCLE
      U_Base(iFP,iX) = U_FP(iFP,iX)
    END DO

    ! --- GPU Kernel 3B: Parallel per-(iX,iES) capped radiation loss & Minerbo pressure increment ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, NodeErrLoc, MovingFrame, Beta, PressureBeforeLoc, UnitTensorBefore, &
    !$OMP          PressureInc, UnitP, RatioBefore, NormBefore, Inu_Map, dDI_Map, &
    !$OMP          FluxRatio_Map, dNF_Map_Step ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, NodeErrLoc, MovingFrame, Beta, PressureBeforeLoc, UnitTensorBefore, &
    !$ACC          PressureInc, UnitP, RatioBefore, NormBefore, Inu_Map, dDI_Map, &
    !$ACC          FluxRatio_Map, dNF_Map_Step ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, dt, DnuMax )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 ) THEN
        NodeError(iES,iX) = 0
        CYCLE
      END IF
      dDnu_Corr(iES,iX) = Zero
      Beta              = V(:,iX)
      MovingFrame       = ANY( Beta /= Zero )
      NodeErrLoc        = 0
      IF ( MovingFrame ) THEN
        CALL ComputeMinerboPressureAndRatio_Scalar( DI_Uncapped(1,iES,iX), &
                                                    DI_Uncapped(2:4,iES,iX), &
                                                    PressureBeforeLoc, UnitTensorBefore, &
                                                    RatioBefore, NormBefore, NodeErrLoc )
        IF ( NodeErrLoc /= 0 ) THEN
          NodeError(iES,iX) = NodeErrLoc
          CYCLE
        END IF
      ELSE
        PressureBeforeLoc = Zero
      END IF
      CALL ComputeCappedRadiationLoss &
        ( NF_In(:,iES,iX), DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), &
          PressureBeforeLoc, Beta, dt, DnuMax, Prod(iES,iX), &
          Relax(iES,iX), AngDamp(iES,iX), &
          RadRes(:,iES,iX), &
          Dnu_Map(iES,iX), Inu_Map, dDI_Map, NodeErrLoc )
      IF ( NodeErrLoc /= 0 ) THEN
        NodeError(iES,iX) = NodeErrLoc
        CYCLE
      END IF

      dDnu_Map(iES,iX)    = dDI_Map(1)
      dDnu_Eq_Map(iES,iX) = ( DI_In(1,iES,iX) - Dnu_0_Node(iES,iX) ) &
                          + ( dDI(1,iES,iX) + dDI_Map(1) )
      FluxRatio_Map = Zero
      IF ( Dnu_Map(iES,iX) > Zero ) FluxRatio_Map = Inu_Map / Dnu_Map(iES,iX)

      IF ( MovingFrame ) THEN
        dN_dDnu(iES,iX) = One + DOT_PRODUCT( Beta, FluxRatio_Map )
        CALL ComputeMinerboPressureIncrement_Scalar &
          ( DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), &
            dDI_Map(1), dDI_Map(2:4), PressureInc, NodeErrLoc, &
            DnuNew_Option=Dnu_Map(iES,iX), InuNew_Ortho_Option=Inu_Map, &
            TensorNew_Option=UnitP, &
            RatioOld_Option=RatioBefore, NormOld_Option=NormBefore, UnitTensorOld_Option=UnitTensorBefore )
        IF ( NodeErrLoc /= 0 ) THEN
          NodeError(iES,iX) = NodeErrLoc
          CYCLE
        END IF
        dNF_dDnu(1,iES,iX) = dN_dDnu(iES,iX)
        dNF_dDnu(2,iES,iX) = FluxRatio_Map(1) &
          + UnitP(1,1) * Beta(1) + UnitP(1,2) * Beta(2) + UnitP(1,3) * Beta(3)
        dNF_dDnu(3,iES,iX) = FluxRatio_Map(2) &
          + UnitP(2,1) * Beta(1) + UnitP(2,2) * Beta(2) + UnitP(2,3) * Beta(3)
        dNF_dDnu(4,iES,iX) = FluxRatio_Map(3) &
          + UnitP(3,1) * Beta(1) + UnitP(3,2) * Beta(2) + UnitP(3,3) * Beta(3)
        dNF_Map_Step(1) = dDI_Map(1) + DOT_PRODUCT( Beta, dDI_Map(2:4) )
        dNF_Map_Step(2) = dDI_Map(2) &
          + PressureInc(1,1) * Beta(1) + PressureInc(1,2) * Beta(2) + PressureInc(1,3) * Beta(3)
        dNF_Map_Step(3) = dDI_Map(3) &
          + PressureInc(2,1) * Beta(1) + PressureInc(2,2) * Beta(2) + PressureInc(2,3) * Beta(3)
        dNF_Map_Step(4) = dDI_Map(4) &
          + PressureInc(3,1) * Beta(1) + PressureInc(3,2) * Beta(2) + PressureInc(3,3) * Beta(3)
      ELSE
        dN_dDnu(iES,iX)      = One
        dNF_dDnu(1,iES,iX)   = One
        dNF_dDnu(2:4,iES,iX) = FluxRatio_Map
        dNF_Map_Step         = dDI_Map
      END IF
      dF_Map(:,iES,iX)  = dNF_Map_Step(2:4)
      dNF_Map(:,iES,iX) = dNF(:,iES,iX) + dNF_Map_Step
      NodeError(iES,iX) = 0
    END DO

    ! --- GPU Kernel 3C: Reduce node errors & check which points need stiff-pair correction ---
    nNeedPairCorr = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iES, Error, iGroup, iLocal, iS, StiffLoss ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, dt ) &
    !$OMP REDUCTION( +: nNeedPairCorr )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iES, Error, iGroup, iLocal, iS, StiffLoss ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, dt ) &
    !$ACC REDUCTION( +: nNeedPairCorr )
#endif
    DO iX = iX_Start, iX_End
      NeedPairCorrection(iX) = 0
      IF ( PointStatus(iX) /= 1 ) CYCLE
      Error = 0
      DO iES = 1, nES
        IF ( NodeError(iES,iX) /= 0 ) Error = MAX( Error, NodeError(iES,iX) )
      END DO
      IF ( Error /= 0 ) THEN
        WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_MapFailed
        PointStatus(iX) = -1
        CYCLE
      END IF
      StiffLoss = .FALSE.
      DO iGroup = 1, nGroups(iX)
        IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( dt * Relax(iES,iX) > One ) THEN
              StiffLoss = .TRUE.
              EXIT
            END IF
          END DO
          IF ( StiffLoss ) EXIT
        END DO
        IF ( StiffLoss ) EXIT
      END DO
      IF ( StiffLoss ) THEN
        NeedPairCorrection(iX) = 1
        nNeedPairCorr          = nNeedPairCorr + 1
      END IF
    END DO

    ! --- GPU Kernel 3D: Bounded stiff-pair 2x2 / EmAb-free quadratic correction (only if nNeedPairCorr > 0) ---
    IF ( nNeedPairCorr > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iES, Error, iGroup, iLocal, iS, iChannel, iChiral, iFamily, &
      !$OMP          iSpeciesIndex, iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex, &
      !$OMP          LocalIndex, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, &
      !$OMP          HasFamPair, InSterbenz_2, ConservedCorrection, RelWeight, NumConst, NumLin, NumQuad, &
      !$OMP          StepSign, MaxChg, BoundDist, RootFrac, Poly_End, Gain, Loss, Curr, LinCurr, &
      !$OMP          QuadCurr, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
      !$OMP          dDnu_Eq_2, Poly_C0, Poly_C1, Poly_C2, Dnu_New, FamilyWeight, SpeciesResidual, ConservedSlope, &
      !$OMP          EmAbSlope, PairSlope, FlavorSlope, BaseSlope, ColScale, BaseFrac, PairFrac, &
      !$OMP          ScaledDet, SpeciesStep, SumCurr, SumPair1, SumPair2, SumFlav ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iES, Error, iGroup, iLocal, iS, iChannel, iChiral, iFamily, &
      !$ACC          iSpeciesIndex, iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex, &
      !$ACC          LocalIndex, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, &
      !$ACC          HasFamPair, InSterbenz_2, ConservedCorrection, RelWeight, NumConst, NumLin, NumQuad, &
      !$ACC          StepSign, MaxChg, BoundDist, RootFrac, Poly_End, Gain, Loss, Curr, LinCurr, &
      !$ACC          QuadCurr, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
      !$ACC          dDnu_Eq_2, Poly_C0, Poly_C1, Poly_C2, Dnu_New, FamilyWeight, SpeciesResidual, ConservedSlope, &
      !$ACC          EmAbSlope, PairSlope, FlavorSlope, BaseSlope, ColScale, BaseFrac, PairFrac, &
      !$ACC          ScaledDet, SpeciesStep, SumCurr, SumPair1, SumPair2, SumFlav ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#endif
      DO iX = iX_Start, iX_End
        IF ( NeedPairCorrection(iX) /= 1 ) CYCLE
        Error = 0
        DO iGroup = 1, nGroups(iX)
          IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
          StiffLoss = .FALSE.
          HasEmAb   = .FALSE.
          HasFlav   = GroupHasFlavor(iGroup,iX)

          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              IF ( dt * Relax(iES,iX) > One ) StiffLoss = .TRUE.
              IF ( Chi(iES,iX) > Zero ) HasEmAb = .TRUE.
            END DO
          END DO
          IF ( .NOT. StiffLoss ) CYCLE

          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              Dnu_Work(iES,iX)    = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
              Dnu_Cap(iES,iX)     = MIN( DnuMax, Dnu_Work(iES,iX) )
              dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
              IF ( Dnu_Work(iES,iX) <= Zero ) dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
              IF ( Dnu_Work(iES,iX) >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
              InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
            END DO
          END DO

          IF ( HasEmAb .OR. HasFlav ) THEN
            DO iFamily = 1, nSpecies / 2
              SpeciesIndex(1) = 2 * iFamily - 1
              SpeciesIndex(2) = 2 * iFamily
              StiffFam        = .FALSE.
              FamilyWeight    = Zero
              DO iSpeciesIndex = 1, 2
                IF ( SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
                DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                  IF ( dt * Relax(iES,iX) > One ) StiffFam = .TRUE.
                  PairWeight(iES,iX) = Zero
                  IF ( Dnu_Work(iES,iX) > Zero .AND. Dnu_Work(iES,iX) < DnuMax ) &
                    PairWeight(iES,iX) = Dnu_Work(iES,iX) * ( DnuMax - Dnu_Work(iES,iX) )
                  FamilyWeight(iSpeciesIndex) = FamilyWeight(iSpeciesIndex) &
                    + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
                END DO
              END DO
              IF ( .NOT. StiffFam .OR. ALL( FamilyWeight <= Zero ) ) CYCLE

              SpeciesResidual = Zero
              ConservedSlope  = Zero
              EmAbSlope       = Zero
              PairSlope       = Zero
              FlavorSlope     = Zero
              DO iSpeciesIndex = 1, 2
                IF ( SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
                DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                  IF ( FamilyWeight(iSpeciesIndex) > Zero ) THEN
                    PairWeight(iES,iX) = PairWeight(iES,iX) / FamilyWeight(iSpeciesIndex)
                  ELSE
                    PairWeight(iES,iX) = Zero
                  END IF
                  SpeciesResidual(iSpeciesIndex) = SpeciesResidual(iSpeciesIndex) + W2_Node(iES,iX) &
                    * ( dNF_Map(1,iES,iX) &
                        + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                        + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
                  ConservedSlope(iSpeciesIndex) = ConservedSlope(iSpeciesIndex) &
                    + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
                  EmAbSlope(iSpeciesIndex) = EmAbSlope(iSpeciesIndex) &
                    + W2_Node(iES,iX) * dt * Chi(iES,iX) * PairWeight(iES,iX)
                END DO
              END DO

              HasFamPair = .FALSE.
              IF ( SpeciesGroup(SpeciesIndex(1), iX) == iGroup .AND. HasAnyPair(iX) ) THEN
                iS1        = SpeciesIndex(1)
                iS2        = SpeciesIndex(2)
                HasFamPair = .TRUE.
                SumCurr    = Zero
                SumPair1   = Zero
                SumPair2   = Zero
                DO iE2 = 1, nE_G
                  DO iE1 = 1, nE_G
                    Gain = TotalPairGain(iE1,iE2,iFamily,iX)
                    Loss = TotalPairLoss(iE1,iE2,iFamily,iX)
                    IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                    iES_2           = (iS2 - 1) * nE_G + iE2
                    Dnu_2           = Dnu_Cap(iES_2,iX)
                    OneMinusDnu_2   = One - Dnu_2
                    Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                    OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                    dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                    InSterbenz_2    = InSterbenz(iES_2,iX)
                    iES_1           = (iS1 - 1) * nE_G + iE1
                    Dnu_1           = Dnu_Cap(iES_1,iX)
                    OneMinusDnu_1   = One - Dnu_1
                    IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                      Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                 - ( Loss * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) &
                             + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 ) &
                                 - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) ) ) &
                             + ( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 &
                                 - Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                    ELSE
                      Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                    END IF
                    SumCurr  = SumCurr  + Curr
                    SumPair1 = SumPair1 + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PairWeight(iES_1,iX)
                    SumPair2 = SumPair2 + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                  END DO
                END DO
                SpeciesResidual(1) = SpeciesResidual(1) - dt * SumCurr
                SpeciesResidual(2) = SpeciesResidual(2) - dt * SumCurr
                PairSlope(1)       = PairSlope(1)       + dt * SumPair1
                PairSlope(2)       = PairSlope(2)       + dt * SumPair2
              END IF

              IF ( Enabled(iProc_IMD,iX) .AND. nSpecies >= 4 .AND. iFamily <= 2 ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  iS2 = 5 - iChiral
                  IF ( SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                  HasFamPair = .TRUE.
                  LocalIndex = MERGE( iChiral, 3 - iChiral, iFamily == 1 )
                  SumCurr    = Zero
                  SumFlav    = Zero
                  DO iE2 = 1, nE_G
                    DO iE1 = 1, nE_G
                      Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                      Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                      IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                      iES_2           = (iS2 - 1) * nE_G + iE2
                      Dnu_2           = Dnu_Cap(iES_2,iX)
                      OneMinusDnu_2   = One - Dnu_2
                      Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                      OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                      dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                      InSterbenz_2    = InSterbenz(iES_2,iX)
                      iES_1           = (iS1 - 1) * nE_G + iE1
                      Dnu_1           = Dnu_Cap(iES_1,iX)
                      OneMinusDnu_1   = One - Dnu_1
                      IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                        Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                    - ( Loss * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) &
                               + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 ) &
                                   - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) ) ) &
                               + ( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 &
                                 - Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                      ELSE
                        Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                      END IF
                      SumCurr = SumCurr + Curr
                      IF ( iFamily == 1 ) THEN
                        SumFlav = SumFlav + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PairWeight(iES_1,iX)
                      ELSE
                        SumFlav = SumFlav + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                      END IF
                    END DO
                  END DO
                  SpeciesResidual(LocalIndex) = SpeciesResidual(LocalIndex) - dt * SumCurr
                  FlavorSlope(LocalIndex)     = FlavorSlope(LocalIndex)     + dt * SumFlav
                END DO
              END IF
              IF ( .NOT. HasFamPair ) CYCLE

              IF ( iFamily <= 2 .AND. HasAnyFlavScat(iX) ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  iS2 = iChiral + 2
                  IF ( SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                  SumCurr = Zero
                  SumFlav = Zero
                  DO iE2 = 1, nE_G
                    DO iE1 = 1, nE_G
                      Gain = TotalFlavScatGain(iE1,iE2,iChiral,iX)
                      Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iX)
                      IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                      iES_2           = (iS2 - 1) * nE_G + iE2
                      Dnu_2           = Dnu_Cap(iES_2,iX)
                      OneMinusDnu_2   = One - Dnu_2
                      Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                      OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                      dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                      InSterbenz_2    = InSterbenz(iES_2,iX)
                      iES_1           = (iS1 - 1) * nE_G + iE1
                      Dnu_1           = Dnu_Cap(iES_1,iX)
                      OneMinusDnu_1   = One - Dnu_1
                      IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                        Curr = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 &
                                 + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) &
                               + ( -( Gain * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                   - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) ) &
                               + ( -( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 ) &
                                 + Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                      ELSE
                        Curr = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                      END IF
                      SumCurr = SumCurr + Curr
                      IF ( iFamily == 1 ) THEN
                        SumFlav = SumFlav + ( Gain * Dnu_2 + Loss * OneMinusDnu_2 ) * PairWeight(iES_1,iX)
                      ELSE
                        SumFlav = SumFlav + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                      END IF
                    END DO
                  END DO
                  IF ( iFamily == 1 ) THEN
                    SpeciesResidual(iChiral) = SpeciesResidual(iChiral) - dt * SumCurr
                  ELSE
                    SpeciesResidual(iChiral) = SpeciesResidual(iChiral) + dt * SumCurr
                  END IF
                  FlavorSlope(iChiral) = FlavorSlope(iChiral) + dt * SumFlav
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
                  IF ( PairWeight(iES,iX) > Zero ) THEN
                    BoundDist = MERGE( Dnu_Work(iES,iX), DnuMax - Dnu_Work(iES,iX), StepSign < Zero )
                    IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                      MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
                  END IF
                END DO
                IF ( MaxChg == Zero ) CYCLE
                SpeciesStep(iSpeciesIndex) = StepSign * MaxChg
                DO iES = iFirst, iLast
                  IF ( PairWeight(iES,iX) > Zero ) THEN
                    dDnu_Work(iES,iX) = SpeciesStep(iSpeciesIndex) * PairWeight(iES,iX)
                    Dnu_New = Dnu_Work(iES,iX) + dDnu_Work(iES,iX)
                    IF ( Dnu_New <= Zero ) dDnu_Work(iES,iX) = -Dnu_Work(iES,iX)
                    IF ( Dnu_New >= DnuMax ) dDnu_Work(iES,iX) = DnuMax - Dnu_Work(iES,iX)
                    dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Work(iES,iX)
                  END IF
                END DO
              END DO
            END DO
            IF ( Error /= 0 ) EXIT
            CYCLE
          END IF

          RelWeight = Zero
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              PairWeight(iES,iX) = Zero
              IF ( Dnu_Work(iES,iX) > Zero .AND. Dnu_Work(iES,iX) < DnuMax ) &
                PairWeight(iES,iX) = Dnu_Work(iES,iX) * ( DnuMax - Dnu_Work(iES,iX) )
              RelWeight(iS) = RelWeight(iS) &
                + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
            END DO
          END DO

          HaveDir = .FALSE.
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS       = GroupSpecies(iLocal, iGroup, iX)
            iChannel = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              IF ( RelWeight(iS) > Zero .AND. RelWeight(iChannel) > Zero ) THEN
                PairWeight(iES,iX) = PairWeight(iES,iX) / RelWeight(iS)
              ELSE
                PairWeight(iES,iX) = Zero
              END IF
              IF ( PairWeight(iES,iX) > Zero ) HaveDir = .TRUE.
            END DO
          END DO
          IF ( .NOT. HaveDir ) CYCLE

          NumConst = Zero
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              NumConst = NumConst + W2_Node(iES,iX) &
                * ( dNF_Map(1,iES,iX) &
                    + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                    + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
            END DO
          END DO

          DO iFamily = 1, nSpecies / 2
            iS1 = 2 * iFamily - 1
            iS2 = 2 * iFamily
            IF ( SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
            SumCurr = Zero
            DO iE2 = 1, nE_G
              DO iE1 = 1, nE_G
                iES_2           = (iS2 - 1) * nE_G + iE2
                Dnu_2           = Dnu_Cap(iES_2,iX)
                OneMinusDnu_2   = One - Dnu_2
                Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                InSterbenz_2    = InSterbenz(iES_2,iX)
                iES_1           = (iS1 - 1) * nE_G + iE1
                Dnu_1           = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1   = One - Dnu_1
                Curr = ComputeReactionCurrent( .TRUE., InSterbenz(iES_1,iX) .AND. InSterbenz_2, &
                  TotalPairGain(iE1,iE2,iFamily,iX), TotalPairLoss(iE1,iE2,iFamily,iX), &
                  Dnu_0_Node(iES_1,iX), Dnu_0_2, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_2, &
                  Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
                  dDnu_Eq_Cap(iES_1,iX), dDnu_Eq_2 )
                SumCurr = SumCurr + Curr
              END DO
            END DO
            NumConst = NumConst - Two * dt * SumCurr
          END DO
          IF ( NumConst == Zero ) CYCLE

          StepSign = MERGE( -One, One, NumConst > Zero )
          MaxChg   = HUGE( One )
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              IF ( PairWeight(iES,iX) > Zero ) THEN
                BoundDist = MERGE( Dnu_Work(iES,iX), DnuMax - Dnu_Work(iES,iX), StepSign < Zero )
                IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                  MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
              END IF
            END DO
          END DO
          IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) CYCLE

          NumLin = Zero
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              dDnu_Work(iES,iX) = StepSign * MaxChg * PairWeight(iES,iX)
              NumLin = NumLin + W2_Node(iES,iX) * ( dN_dDnu(iES,iX) + dt * Chi(iES,iX) ) &
                * dDnu_Work(iES,iX)
            END DO
          END DO

          NumQuad = Zero
          DO iFamily = 1, nSpecies / 2
            iS1 = 2 * iFamily - 1
            iS2 = 2 * iFamily
            IF ( SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
            SumPair1 = Zero
            SumPair2 = Zero
            DO iE2 = 1, nE_G
              DO iE1 = 1, nE_G
                iES_2         = (iS2 - 1) * nE_G + iE2
                Dnu_2         = Dnu_Cap(iES_2,iX)
                OneMinusDnu_2 = One - Dnu_2
                dDnu_2        = dDnu_Work(iES_2,iX)
                iES_1         = (iS1 - 1) * nE_G + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                dDnu_1        = dDnu_Work(iES_1,iX)
                Gain          = TotalPairGain(iE1,iE2,iFamily,iX)
                Loss          = TotalPairLoss(iE1,iE2,iFamily,iX)
                LinCurr       = -( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * dDnu_1 &
                                - ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * dDnu_2
                QuadCurr      = ( Gain - Loss ) * dDnu_1 * dDnu_2
                SumPair1      = SumPair1 + LinCurr
                SumPair2      = SumPair2 + QuadCurr
              END DO
            END DO
            NumLin  = NumLin  - Two * dt * SumPair1
            NumQuad = NumQuad - Two * dt * SumPair2
          END DO

          Poly_C0 = StepSign * NumConst
          Poly_C1 = StepSign * NumLin
          Poly_C2 = StepSign * NumQuad
          IF ( .NOT. IsFiniteDP( Poly_C0 ) .OR. .NOT. IsFiniteDP( Poly_C1 ) .OR. .NOT. IsFiniteDP( Poly_C2 ) ) THEN
            Error = 2
            EXIT
          END IF
          IF ( Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
            Error = 2
            EXIT
          END IF

          Poly_End = Poly_C0 + Poly_C1 + Poly_C2
          RootFrac = One
          IF ( Poly_End > Zero ) THEN
            CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
            IF ( Error /= 0 ) EXIT
          END IF
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              dDnu_Work(iES,iX) = RootFrac * dDnu_Work(iES,iX)
              IF ( PairWeight(iES,iX) > Zero ) THEN
                Dnu_New = Dnu_Work(iES,iX) + dDnu_Work(iES,iX)
                IF ( Dnu_New <= Zero ) dDnu_Work(iES,iX) = -Dnu_Work(iES,iX)
                IF ( Dnu_New >= DnuMax ) dDnu_Work(iES,iX) = DnuMax - Dnu_Work(iES,iX)
              END IF
              dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Work(iES,iX)
            END DO
          END DO
        END DO

        IF ( Error /= 0 ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)  = Error
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_NumberMomentCorrection
          PointStatus(iX) = -1
          CYCLE
        END IF

        DO iES = 1, nES
          IF ( dDnu_Corr(iES,iX) == Zero ) CYCLE
          dDnu_Map(iES,iX)    = dDnu_Map(iES,iX)    + dDnu_Corr(iES,iX)
          Dnu_Map(iES,iX)     = Dnu_Map(iES,iX)     + dDnu_Corr(iES,iX)
          dDnu_Eq_Map(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
          ConservedCorrection = dNF_dDnu(:,iES,iX) * dDnu_Corr(iES,iX)
          dF_Map(:,iES,iX)    = dF_Map(:,iES,iX)  + ConservedCorrection(2:4)
          dNF_Map(:,iES,iX)   = dNF_Map(:,iES,iX) + ConservedCorrection
          IF ( Dnu_Map(iES,iX) == Zero ) THEN
            dDnu_Map(iES,iX)  = -DI_Uncapped(1,iES,iX)
            dNF_Map(:,iES,iX) = -NF_In(:,iES,iX)
            dF_Map(:,iES,iX)  = dNF_Map(2:4,iES,iX) - dNF(2:4,iES,iX)
          END IF
        END DO
      END DO
    END IF
#else
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      DO iFP = 1, nVar_FP
        U_Base(iFP,iX) = U_FP(iFP,iX)
      END DO
      nES         = nE_G * nSpecies
      Error       = 0
      EvalReason  = iReason_MapFailed
      Beta        = V(:,iX)
      MovingFrame = ANY( Beta /= Zero )

      DO iES = 1, nES
        NodeErrLoc = 0
        IF ( MovingFrame ) THEN
          CALL ComputeMinerboPressureAndRatio_Scalar( DI_Uncapped(1,iES,iX), &
                                                      DI_Uncapped(2:4,iES,iX), &
                                                      PressureBeforeLoc, UnitTensorBefore, &
                                                      RatioBefore, NormBefore, NodeErrLoc )
          IF ( NodeErrLoc /= 0 ) THEN
            Error = MAX( Error, NodeErrLoc )
            CYCLE
          END IF
        ELSE
          PressureBeforeLoc = Zero
        END IF
        CALL ComputeCappedRadiationLoss &
          ( NF_In(:,iES,iX), DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), &
            PressureBeforeLoc, Beta, dt, DnuMax, Prod(iES,iX), &
            Relax(iES,iX), AngDamp(iES,iX), &
            RadRes(:,iES,iX), &
            Dnu_Map(iES,iX), Inu_Map, dDI_Map, NodeErrLoc )
        IF ( NodeErrLoc /= 0 ) THEN
          Error = MAX( Error, NodeErrLoc )
          CYCLE
        END IF

        dDnu_Map(iES,iX)    = dDI_Map(1)
        dDnu_Eq_Map(iES,iX) = ( DI_In(1,iES,iX) - Dnu_0_Node(iES,iX) ) &
                            + ( dDI(1,iES,iX) + dDI_Map(1) )
        FluxRatio_Map = Zero
        IF ( Dnu_Map(iES,iX) > Zero ) FluxRatio_Map = Inu_Map / Dnu_Map(iES,iX)

        IF ( MovingFrame ) THEN
          dN_dDnu(iES,iX) = One + DOT_PRODUCT( Beta, FluxRatio_Map )
          CALL ComputeMinerboPressureIncrement_Scalar &
            ( DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), &
              dDI_Map(1), dDI_Map(2:4), PressureInc, NodeErrLoc, &
              DnuNew_Option=Dnu_Map(iES,iX), InuNew_Ortho_Option=Inu_Map, &
              TensorNew_Option=UnitP, &
              RatioOld_Option=RatioBefore, NormOld_Option=NormBefore, UnitTensorOld_Option=UnitTensorBefore )
          IF ( NodeErrLoc /= 0 ) THEN
            Error = MAX( Error, NodeErrLoc )
            CYCLE
          END IF
          dNF_dDnu(1,iES,iX) = dN_dDnu(iES,iX)
          dNF_dDnu(2,iES,iX) = FluxRatio_Map(1) &
            + UnitP(1,1) * Beta(1) + UnitP(1,2) * Beta(2) + UnitP(1,3) * Beta(3)
          dNF_dDnu(3,iES,iX) = FluxRatio_Map(2) &
            + UnitP(2,1) * Beta(1) + UnitP(2,2) * Beta(2) + UnitP(2,3) * Beta(3)
          dNF_dDnu(4,iES,iX) = FluxRatio_Map(3) &
            + UnitP(3,1) * Beta(1) + UnitP(3,2) * Beta(2) + UnitP(3,3) * Beta(3)
          dNF_Map_Step(1) = dDI_Map(1) + DOT_PRODUCT( Beta, dDI_Map(2:4) )
          dNF_Map_Step(2) = dDI_Map(2) &
            + PressureInc(1,1) * Beta(1) + PressureInc(1,2) * Beta(2) + PressureInc(1,3) * Beta(3)
          dNF_Map_Step(3) = dDI_Map(3) &
            + PressureInc(2,1) * Beta(1) + PressureInc(2,2) * Beta(2) + PressureInc(2,3) * Beta(3)
          dNF_Map_Step(4) = dDI_Map(4) &
            + PressureInc(3,1) * Beta(1) + PressureInc(3,2) * Beta(2) + PressureInc(3,3) * Beta(3)
        ELSE
          dN_dDnu(iES,iX)      = One
          dNF_dDnu(1,iES,iX)   = One
          dNF_dDnu(2:4,iES,iX) = FluxRatio_Map
          dNF_Map_Step         = dDI_Map
        END IF
        dF_Map(:,iES,iX)  = dNF_Map_Step(2:4)
        dNF_Map(:,iES,iX) = dNF(:,iES,iX) + dNF_Map_Step
      END DO

      IF ( Error /= 0 ) THEN
        WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
        StatusCode(iX)  = Error
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = EvalReason
        PointStatus(iX) = -1
        CYCLE
      END IF

      ! Bounded species-resolved 2x2 / EmAb-free quadratic number-moment correction.
      dDnu_Corr(:,iX) = Zero
      DO iGroup = 1, nGroups(iX)
        IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
        StiffLoss = .FALSE.
        HasEmAb   = .FALSE.
        HasFlav   = GroupHasFlavor(iGroup,iX)

        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( dt * Relax(iES,iX) > One ) StiffLoss = .TRUE.
            IF ( Chi(iES,iX) > Zero ) HasEmAb = .TRUE.
          END DO
        END DO
        IF ( .NOT. StiffLoss ) CYCLE

        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Dnu_Work(iES,iX) = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
            Dnu_Cap(iES,iX)        = MIN( DnuMax, Dnu_Work(iES,iX) )
            dDnu_Eq_Cap(iES,iX)  = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_Work(iES,iX) <= Zero ) dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
            IF ( Dnu_Work(iES,iX) >= DnuMax )  dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
            InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
          END DO
        END DO

        IF ( HasEmAb .OR. HasFlav ) THEN
          DO iFamily = 1, nSpecies / 2
            SpeciesIndex(1) = 2 * iFamily - 1
            SpeciesIndex(2) = 2 * iFamily
            StiffFam        = .FALSE.
            FamilyWeight    = Zero
            DO iSpeciesIndex = 1, 2
              IF ( SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
              DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                IF ( dt * Relax(iES,iX) > One ) StiffFam = .TRUE.
                PairWeight(iES,iX) = Zero
                IF ( Dnu_Work(iES,iX) > Zero .AND. Dnu_Work(iES,iX) < DnuMax ) &
                  PairWeight(iES,iX) = Dnu_Work(iES,iX) * ( DnuMax - Dnu_Work(iES,iX) )
                FamilyWeight(iSpeciesIndex) = FamilyWeight(iSpeciesIndex) &
                  + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
              END DO
            END DO
            IF ( .NOT. StiffFam .OR. ALL( FamilyWeight <= Zero ) ) CYCLE

            SpeciesResidual = Zero
            ConservedSlope  = Zero
            EmAbSlope       = Zero
            PairSlope       = Zero
            FlavorSlope     = Zero
            DO iSpeciesIndex = 1, 2
              IF ( SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
              DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                IF ( FamilyWeight(iSpeciesIndex) > Zero ) THEN
                  PairWeight(iES,iX) = PairWeight(iES,iX) / FamilyWeight(iSpeciesIndex)
                ELSE
                  PairWeight(iES,iX) = Zero
                END IF
                SpeciesResidual(iSpeciesIndex) = SpeciesResidual(iSpeciesIndex) + W2_Node(iES,iX) &
                  * ( dNF_Map(1,iES,iX) &
                      + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                      + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
                ConservedSlope(iSpeciesIndex) = ConservedSlope(iSpeciesIndex) &
                  + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
                EmAbSlope(iSpeciesIndex) = EmAbSlope(iSpeciesIndex) &
                  + W2_Node(iES,iX) * dt * Chi(iES,iX) * PairWeight(iES,iX)
              END DO
            END DO

            HasFamPair = .FALSE.
            IF ( SpeciesGroup(SpeciesIndex(1), iX) == iGroup .AND. HasAnyPair(iX) ) THEN
              iS1        = SpeciesIndex(1)
              iS2        = SpeciesIndex(2)
              HasFamPair = .TRUE.
              SumCurr    = Zero
              SumPair1   = Zero
              SumPair2   = Zero
              DO iE2 = 1, nE_G
                DO iE1 = 1, nE_G
                  Gain = TotalPairGain(iE1,iE2,iFamily,iX)
                  Loss = TotalPairLoss(iE1,iE2,iFamily,iX)
                  IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                  iES_2           = (iS2 - 1) * nE_G + iE2
                  Dnu_2           = Dnu_Cap(iES_2,iX)
                  OneMinusDnu_2   = One - Dnu_2
                  Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                  OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                  dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                  InSterbenz_2    = InSterbenz(iES_2,iX)
                  iES_1           = (iS1 - 1) * nE_G + iE1
                  Dnu_1           = Dnu_Cap(iES_1,iX)
                  OneMinusDnu_1   = One - Dnu_1
                  IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                    Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) - ( Loss * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) &
                           + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 ) - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) ) ) &
                           + ( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 - Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                  ELSE
                    Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                  END IF
                  SumCurr  = SumCurr  + Curr
                  SumPair1 = SumPair1 + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PairWeight(iES_1,iX)
                  SumPair2 = SumPair2 + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                END DO
              END DO
              SpeciesResidual(1) = SpeciesResidual(1) - dt * SumCurr
              SpeciesResidual(2) = SpeciesResidual(2) - dt * SumCurr
              PairSlope(1)       = PairSlope(1)       + dt * SumPair1
              PairSlope(2)       = PairSlope(2)       + dt * SumPair2
            END IF

            IF ( Enabled(iProc_IMD,iX) .AND. nSpecies >= 4 .AND. iFamily <= 2 ) THEN
              DO iChiral = 1, 2
                iS1 = iChiral
                iS2 = 5 - iChiral
                IF ( SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                HasFamPair = .TRUE.
                LocalIndex = MERGE( iChiral, 3 - iChiral, iFamily == 1 )
                SumCurr    = Zero
                SumFlav    = Zero
                DO iE2 = 1, nE_G
                  DO iE1 = 1, nE_G
                    Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                    Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                    IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                    iES_2           = (iS2 - 1) * nE_G + iE2
                    Dnu_2           = Dnu_Cap(iES_2,iX)
                    OneMinusDnu_2   = One - Dnu_2
                    Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                    OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                    dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                    InSterbenz_2    = InSterbenz(iES_2,iX)
                    iES_1           = (iS1 - 1) * nE_G + iE1
                    Dnu_1           = Dnu_Cap(iES_1,iX)
                    OneMinusDnu_1   = One - Dnu_1
                    IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                      Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                  - ( Loss * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) &
                             + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 ) &
                                 - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) ) ) &
                             + ( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 &
                               - Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                    ELSE
                      Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                    END IF
                    SumCurr = SumCurr + Curr
                    IF ( iFamily == 1 ) THEN
                      SumFlav = SumFlav + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PairWeight(iES_1,iX)
                    ELSE
                      SumFlav = SumFlav + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                    END IF
                  END DO
                END DO
                SpeciesResidual(LocalIndex) = SpeciesResidual(LocalIndex) - dt * SumCurr
                FlavorSlope(LocalIndex)     = FlavorSlope(LocalIndex)     + dt * SumFlav
              END DO
            END IF
            IF ( .NOT. HasFamPair ) CYCLE

            IF ( iFamily <= 2 .AND. HasAnyFlavScat(iX) ) THEN
              DO iChiral = 1, 2
                iS1 = iChiral
                iS2 = iChiral + 2
                IF ( SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                SumCurr = Zero
                SumFlav = Zero
                DO iE2 = 1, nE_G
                  DO iE1 = 1, nE_G
                    Gain = TotalFlavScatGain(iE1,iE2,iChiral,iX)
                    Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iX)
                    IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                    iES_2           = (iS2 - 1) * nE_G + iE2
                    Dnu_2           = Dnu_Cap(iES_2,iX)
                    OneMinusDnu_2   = One - Dnu_2
                    Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                    OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                    dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                    InSterbenz_2    = InSterbenz(iES_2,iX)
                    iES_1           = (iS1 - 1) * nE_G + iE1
                    Dnu_1           = Dnu_Cap(iES_1,iX)
                    OneMinusDnu_1   = One - Dnu_1
                    IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                      Curr = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 &
                               + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) &
                             + ( -( Gain * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                 - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) ) &
                             + ( -( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 ) &
                               + Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                    ELSE
                      Curr = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                    END IF
                    SumCurr = SumCurr + Curr
                    IF ( iFamily == 1 ) THEN
                      SumFlav = SumFlav + ( Gain * Dnu_2 + Loss * OneMinusDnu_2 ) * PairWeight(iES_1,iX)
                    ELSE
                      SumFlav = SumFlav + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                    END IF
                  END DO
                END DO
                IF ( iFamily == 1 ) THEN
                  SpeciesResidual(iChiral) = SpeciesResidual(iChiral) - dt * SumCurr
                ELSE
                  SpeciesResidual(iChiral) = SpeciesResidual(iChiral) + dt * SumCurr
                END IF
                FlavorSlope(iChiral) = FlavorSlope(iChiral) + dt * SumFlav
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
                IF ( PairWeight(iES,iX) > Zero ) THEN
                  BoundDist = MERGE( Dnu_Work(iES,iX), DnuMax - Dnu_Work(iES,iX), StepSign < Zero )
                  IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                    MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
                END IF
              END DO
              IF ( MaxChg == Zero ) CYCLE
              SpeciesStep(iSpeciesIndex) = StepSign * MaxChg
              DO iES = iFirst, iLast
                IF ( PairWeight(iES,iX) > Zero ) THEN
                  dDnu_Work(iES,iX) = SpeciesStep(iSpeciesIndex) * PairWeight(iES,iX)
                  Dnu_New = Dnu_Work(iES,iX) + dDnu_Work(iES,iX)
                  IF ( Dnu_New <= Zero ) dDnu_Work(iES,iX) = -Dnu_Work(iES,iX)
                  IF ( Dnu_New >= DnuMax )  dDnu_Work(iES,iX) = DnuMax - Dnu_Work(iES,iX)
                  dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Work(iES,iX)
                END IF
              END DO
            END DO
          END DO
          IF ( Error /= 0 ) EXIT
          CYCLE
        END IF

        ! EmAb-free, flavor-isolated group: charge-neutral bounded quadratic.
        RelWeight = Zero
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            PairWeight(iES,iX) = Zero
            IF ( Dnu_Work(iES,iX) > Zero .AND. Dnu_Work(iES,iX) < DnuMax ) &
              PairWeight(iES,iX) = Dnu_Work(iES,iX) * ( DnuMax - Dnu_Work(iES,iX) )
            RelWeight(iS) = RelWeight(iS) &
              + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
          END DO
        END DO

        HaveDir = .FALSE.
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS       = GroupSpecies(iLocal, iGroup, iX)
          iChannel = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( RelWeight(iS) > Zero .AND. RelWeight(iChannel) > Zero ) THEN
              PairWeight(iES,iX) = PairWeight(iES,iX) / RelWeight(iS)
            ELSE
              PairWeight(iES,iX) = Zero
            END IF
            IF ( PairWeight(iES,iX) > Zero ) HaveDir = .TRUE.
          END DO
        END DO
        IF ( .NOT. HaveDir ) CYCLE

        NumConst = Zero
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            NumConst = NumConst + W2_Node(iES,iX) &
              * ( dNF_Map(1,iES,iX) &
                  + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                  + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
          END DO
        END DO

        DO iFamily = 1, nSpecies / 2
          iS1 = 2 * iFamily - 1
          iS2 = 2 * iFamily
          IF ( SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
          SumCurr = Zero
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              iES_2           = (iS2 - 1) * nE_G + iE2
              Dnu_2           = Dnu_Cap(iES_2,iX)
              OneMinusDnu_2   = One - Dnu_2
              Dnu_0_2         = Dnu_0_Node(iES_2,iX)
              OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
              dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
              InSterbenz_2    = InSterbenz(iES_2,iX)
              iES_1           = (iS1 - 1) * nE_G + iE1
              Dnu_1           = Dnu_Cap(iES_1,iX)
              OneMinusDnu_1   = One - Dnu_1
              Curr = ComputeReactionCurrent( .TRUE., InSterbenz(iES_1,iX) .AND. InSterbenz_2, &
                TotalPairGain(iE1,iE2,iFamily,iX), TotalPairLoss(iE1,iE2,iFamily,iX), &
                Dnu_0_Node(iES_1,iX), Dnu_0_2, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_2, &
                Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
                dDnu_Eq_Cap(iES_1,iX), dDnu_Eq_2 )
              SumCurr = SumCurr + Curr
            END DO
          END DO
          NumConst = NumConst - Two * dt * SumCurr
        END DO
        IF ( NumConst == Zero ) CYCLE

        StepSign = MERGE( -One, One, NumConst > Zero )
        MaxChg   = HUGE( One )
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( PairWeight(iES,iX) > Zero ) THEN
              BoundDist = MERGE( Dnu_Work(iES,iX), DnuMax - Dnu_Work(iES,iX), StepSign < Zero )
              IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
            END IF
          END DO
        END DO
        IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) CYCLE

        NumLin = Zero
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            dDnu_Work(iES,iX) = StepSign * MaxChg * PairWeight(iES,iX)
            NumLin = NumLin + W2_Node(iES,iX) * ( dN_dDnu(iES,iX) + dt * Chi(iES,iX) ) &
              * dDnu_Work(iES,iX)
          END DO
        END DO

        NumQuad = Zero
        DO iFamily = 1, nSpecies / 2
          iS1 = 2 * iFamily - 1
          iS2 = 2 * iFamily
          IF ( SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
          SumPair1 = Zero
          SumPair2 = Zero
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              iES_2         = (iS2 - 1) * nE_G + iE2
              Dnu_2         = Dnu_Cap(iES_2,iX)
              OneMinusDnu_2 = One - Dnu_2
              dDnu_2        = dDnu_Work(iES_2,iX)
              iES_1         = (iS1 - 1) * nE_G + iE1
              Dnu_1         = Dnu_Cap(iES_1,iX)
              OneMinusDnu_1 = One - Dnu_1
              dDnu_1        = dDnu_Work(iES_1,iX)
              Gain          = TotalPairGain(iE1,iE2,iFamily,iX)
              Loss          = TotalPairLoss(iE1,iE2,iFamily,iX)
              LinCurr       = -( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * dDnu_1 &
                              - ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * dDnu_2
              QuadCurr      = ( Gain - Loss ) * dDnu_1 * dDnu_2
              SumPair1      = SumPair1 + LinCurr
              SumPair2      = SumPair2 + QuadCurr
            END DO
          END DO
          NumLin  = NumLin  - Two * dt * SumPair1
          NumQuad = NumQuad - Two * dt * SumPair2
        END DO

        Poly_C0 = StepSign * NumConst
        Poly_C1   = StepSign * NumLin
        Poly_C2  = StepSign * NumQuad
        IF ( .NOT. IsFiniteDP( Poly_C0 ) .OR. .NOT. IsFiniteDP( Poly_C1 ) .OR. .NOT. IsFiniteDP( Poly_C2 ) ) THEN
          Error = 2
          EXIT
        END IF
        IF ( Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
          Error = 2
          EXIT
        END IF

        Poly_End = Poly_C0 + Poly_C1 + Poly_C2
        RootFrac   = One
        IF ( Poly_End > Zero ) THEN
          CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
          IF ( Error /= 0 ) EXIT
        END IF
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            dDnu_Work(iES,iX) = RootFrac * dDnu_Work(iES,iX)
            IF ( PairWeight(iES,iX) > Zero ) THEN
              Dnu_New = Dnu_Work(iES,iX) + dDnu_Work(iES,iX)
              IF ( Dnu_New <= Zero ) dDnu_Work(iES,iX) = -Dnu_Work(iES,iX)
              IF ( Dnu_New >= DnuMax )  dDnu_Work(iES,iX) = DnuMax - Dnu_Work(iES,iX)
            END IF
            dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Work(iES,iX)
          END DO
        END DO
      END DO

      IF ( Error /= 0 ) THEN
        WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
        StatusCode(iX)  = Error
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_NumberMomentCorrection
        PointStatus(iX) = -1
        CYCLE
      END IF

      DO iES = 1, nES
        IF ( dDnu_Corr(iES,iX) == Zero ) CYCLE
        dDnu_Map(iES,iX)    = dDnu_Map(iES,iX)    + dDnu_Corr(iES,iX)
        Dnu_Map(iES,iX)     = Dnu_Map(iES,iX)     + dDnu_Corr(iES,iX)
        dDnu_Eq_Map(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
        ConservedCorrection = dNF_dDnu(:,iES,iX) * dDnu_Corr(iES,iX)
        dF_Map(:,iES,iX)    = dF_Map(:,iES,iX)  + ConservedCorrection(2:4)
        dNF_Map(:,iES,iX)   = dNF_Map(:,iES,iX) + ConservedCorrection
        IF ( Dnu_Map(iES,iX) == Zero ) THEN
          dDnu_Map(iES,iX)  = -DI_Uncapped(1,iES,iX)
          dNF_Map(:,iES,iX) = -NF_In(:,iES,iX)
          dF_Map(:,iES,iX)  = dNF_Map(2:4,iES,iX) - dNF(2:4,iES,iX)
        END IF
      END DO
    END DO
#endif
  END SUBROUTINE UpdateRadiationMoments_Range


  SUBROUTINE UpdateLeptonAndMomentum_Range( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax )
    ! Host launcher: piecewise-affine shared lepton exchange + finite
    ! momentum balance for iX = iX_Start..iX_End with direct module-array indexing.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies
    REAL(DP), INTENT(in) :: dt, DnuMax

    INTEGER  :: iX, iES, iComponent, iFP, iFP0, nES, Error, EvalReason
    INTEGER  :: iGroup, iLocal, iS, iFamily, iFlavor, iChiral, iE1, iE2, nBreakpoints, Piece, iPass
    INTEGER  :: iS1, iS2, iES_1, iES_2, iOff1
    INTEGER  :: FamilyCount(nTotalFamilies), SingleBreakpointNode(3), SingleFamilyNode(1)
    INTEGER  :: nBreak_e, nBreak_m, iBreak_e, iBreak_m, Step_e, Step_m, nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, ProbeStage
    LOGICAL  :: HasFlav, FoundRoot, FlavorOverflow, SingleBreakCap(3), HasBreak_e, HasBreak_m, PickElec, UseMatResp
    LOGICAL  :: ProbeRightLimit, WriteToRef, SkipDnuCur, GroupTarget, InSterbenz_2, UseSterbenz, FactorProd, AnyNonZero
    REAL(DP) :: Beta(3), FamilyChargeChange(3), ConservedMoment(3), DensChg, DensAfter, Mom1, Mom2, Mom3
    REAL(DP) :: ConservedCorrection(4), MuonDestrStep(2), MuonCap, MuonDeg, TanhDeg, MuonChange
    REAL(DP) :: MaxMuonScale, CapNorm, DestrNorm1, DestrNorm2, Denom1, DenomAll
    REAL(DP) :: MuonChargeWeight, MuonMatterWeight, FlavorSourceWeight, MuonSourceWeight, ScaledFlavorWeight
    REAL(DP) :: S_Mu_Lo, S_Mu_Hi, MuonSrcDiff, MuonCorr, dYm_Map, RawExch, MappedExch
    REAL(DP) :: ConsSlope2, SrcSlope2, DenomSlope, ConsFrac, EndPoly, EndScale
    REAL(DP) :: S_Family(3), Defect(3), ChargeParameter(3), GroupResNorm, GroupDnuSum, DnuFraction
    REAL(DP) :: InvSlope, FlavorBound, FlavorBoundLoc, E_Min, E_Max, BndTerm, BndScale
    REAL(DP) :: Lambda_Hi(2), LambdaSlope(2), Lambda_Lo(2), Lambda_Try(2)
    REAL(DP) :: E_Lo, I_Flav_Lo, I_Flav_Hi, Dir_E, BreakpointExchange, dI_Flav_Lin, dI_Flav_Quad, Q_Hi, E_End
    REAL(DP) :: E_Break_e, E_Break_m, Q_Mid, E_Try, I_Flav_Try, S_Mu_Try, Q_Try, E_Last, RayStep
    REAL(DP) :: Dnu_Raw_Lo, Dnu_Raw_Hi, RootFrac, E_Hi, dE_Seg, Poly_C0, Poly_C1, Poly_C2, E_Root, Dnu_New
    REAL(DP) :: SingleBreak(3), SingleVal(3), SingleSlope(4), SingleActiveSlope(1), SingleDeparture
    REAL(DP) :: Val, ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_A, dDnu_Eq_B
    REAL(DP) :: Gain, Loss, dS_e, dS_m, Sum_Tmp, RowSum, RowCorr, SourceCorrection(3), ProdCoeff, AbsCurr
    REAL(DP) :: Dnu_Raw_Node, LocalDeparture, Dnu_Raw, LocalSum, dDnu_Eq_1, sGain, sLoss
    REAL(DP) :: dDnu_1, dDnu_2, LocalLin, LocalQuad
    ! Roundoff tolerance for checking whether Poly_C0 + Poly_C1 + Poly_C2 < 0 is pure
    ! cancellation when direct Q_Hi > 0 on the bracketed segment [0, 1].
    REAL(DP), PARAMETER :: QuadraticEndpointRoundoffFactor = 64.0_DP
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    INTEGER  :: nRangePoints, nPointChiralE2, iPointChiralE2, iMuonPoint
    INTEGER  :: MaxGroups, nGroupFlavorActive, nProbing, nNeedFlavEval, nNeedSegment
    INTEGER  :: nFamNodes, nBad, SortP, SortK, jStart, Idx0, Idx1, iBreak, RefBreak
    INTEGER  :: NodeA, NodeB, nNonZero, nFlavNodes
    LOGICAL  :: CapA, CapB, SwapPair
    REAL(DP) :: SFam1, SFam2, SFam3, Def1, Def2, Def3, ChargeWeight_Loc, MatterWeight_Loc
    REAL(DP) :: DnuDirLocal, ValA, ValB, SlopeSum, LossSlope, NewSlope, MinAbs, ChargeRef
    REAL(DP) :: DnuChange, DnuBefore, DnuAfter, DnuDeparture, ChargeTerm

    nES            = nE_G * nSpecies
    nRangePoints   = MAX( 0, iX_End - iX_Start + 1 )
    nPointChiralE2 = nRangePoints * 2 * nE_G

    ! --- GPU Kernel L0: Muon material-response weights & max reaction-group count ---
    MaxGroups = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( MuonCap, MuonDestrStep, MuonDeg, TanhDeg, MuonChange, MaxMuonScale, &
    !$OMP          CapNorm, DestrNorm1, DestrNorm2, Denom1, DenomAll, &
    !$OMP          MuonChargeWeight, MuonMatterWeight, FlavorSourceWeight, MuonSourceWeight, &
    !$OMP          ScaledFlavorWeight ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nES, dt ) &
    !$OMP REDUCTION( MAX: MaxGroups )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( MuonCap, MuonDestrStep, MuonDeg, TanhDeg, MuonChange, MaxMuonScale, &
    !$ACC          CapNorm, DestrNorm1, DestrNorm2, Denom1, DenomAll, &
    !$ACC          MuonChargeWeight, MuonMatterWeight, FlavorSourceWeight, MuonSourceWeight, &
    !$ACC          ScaledFlavorWeight ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nES, dt ) &
    !$ACC REDUCTION( MAX: MaxGroups )
#endif
    DO iX = iX_Start, iX_End
      LepErr(iX)        = 0
      LepReason(iX)     = iReason_MapFailed
      LepGroupState(iX) = 0
      LepProbeStage(iX) = -1
      IF ( PointStatus(iX) /= 1 ) CYCLE

      MuonCap       = Zero
      MuonDestrStep = Zero
      IF ( ActiveMatter(2,iX) ) THEN
        MuonCap = MuonPairCap(iX)
        IF ( Ym(iX) /= Zero .AND. MuM(iX) /= Zero .AND. T(iX) > Zero ) THEN
          MuonDeg = ABS( MuM(iX) ) / ( BoltzmannConstant * T(iX) )
          TanhDeg = TANH( MuonDeg )
          IF ( TanhDeg > Zero ) THEN
            IF ( ABS( Ym(iX) ) < HUGE( One ) * TanhDeg ) MuonCap = ABS( Ym(iX) ) / TanhDeg
          END IF
        END IF
        MuonDestrStep = dt * MuonDestr(:,iX)
      END IF

      LepReason(iX) = iReason_LeptonInvert
      IF ( MuonCap < Zero .OR. .NOT. IsFiniteDP( MuonCap ) &
           .OR. ANY( MuonDestrStep < Zero ) .OR. .NOT. ALL( IsFiniteDP( MuonDestrStep ) ) &
           .OR. nES_Mod /= nES ) THEN
        LepErr(iX) = 1
        CYCLE
      END IF

      MuonChange   = U_FP(FamilyOffset + 2, iX)
      MaxMuonScale = MAX( MuonCap, MuonDestrStep(1), MuonDestrStep(2) )
      IF ( MaxMuonScale > Zero ) THEN
        CapNorm            = MuonCap          / MaxMuonScale
        DestrNorm1         = MuonDestrStep(1) / MaxMuonScale
        DestrNorm2         = MuonDestrStep(2) / MaxMuonScale
        Denom1             = CapNorm + DestrNorm1
        DenomAll           = Denom1  + DestrNorm2
        MuonChargeWeight   = MERGE( CapNorm    / Denom1, One,  Denom1 > Zero )
        MuonMatterWeight   = MERGE( DestrNorm1 / Denom1, Zero, Denom1 > Zero )
        FlavorSourceWeight = Denom1     / DenomAll
        MuonSourceWeight   = DestrNorm2 / DenomAll
        ScaledFlavorWeight = CapNorm    / DenomAll
      ELSE
        MuonChargeWeight   = One
        MuonMatterWeight   = Zero
        FlavorSourceWeight = One
        MuonSourceWeight   = Zero
        ScaledFlavorWeight = One
      END IF

      LepMuonWeights(1,iX)   = MuonCap
      LepMuonWeights(2,iX)   = MuonDestrStep(1)
      LepMuonWeights(3,iX)   = MuonDestrStep(2)
      LepMuonWeights(4,iX)   = MuonChange
      LepMuonWeights(5,iX)   = MuonChargeWeight
      LepMuonWeights(6,iX)   = MuonMatterWeight
      LepMuonWeights(7,iX)   = FlavorSourceWeight
      LepMuonWeights(8,iX)   = MuonSourceWeight
      LepScaledFlavorW(iX)   = ScaledFlavorWeight
      dDnu_Corr(:,iX)        = Zero
      LepFamilyCharge(:,iX)  = Zero
      MaxGroups              = MAX( MaxGroups, nGroups(iX) )
    END DO

    ! --- 1. Coupled species groups (O(nE^2) flavor kernels parallelized across all CUs) ---
    DO iGroup = 1, MaxGroups
      ! --- GPU Kernel L1-a: Team-parallel group node list & Pass-1 EmAb family source ---
      nGroupFlavorActive = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE &
      !$OMP PRIVATE( iLocal, iS, iFamily, iMuonPoint, nFamNodes, FamilyCount, S_Family, SourceCorrection, &
      !$OMP          GroupTarget, SFam1, SFam2, SFam3 ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, DnuMax ) &
      !$OMP REDUCTION( +: nGroupFlavorActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG &
      !$ACC PRIVATE( iLocal, iS, iFamily, iMuonPoint, nFamNodes, FamilyCount, S_Family, SourceCorrection, &
      !$ACC          GroupTarget, SFam1, SFam2, SFam3 ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, DnuMax ) &
      !$ACC REDUCTION( +: nGroupFlavorActive )
#endif
      DO iX = iX_Start, iX_End
        LepGroupState(iX) = 0
        LepProbeStage(iX) = -1
        IF ( PointStatus(iX) /= 1 .OR. LepErr(iX) /= 0 ) CYCLE
        IF ( iGroup > nGroups(iX) ) CYCLE

        FamilyCount = 0
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS      = GroupSpecies(iLocal, iGroup, iX)
          iFamily = ( iS + 1 ) / 2
          nFamNodes = FamilyCount(iFamily)
          FamilyCount(iFamily) = nFamNodes + nE_G
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iE1, iES )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iE1, iES )
#endif
          DO iE1 = 1, nE_G
            iES = ( iS - 1 ) * nE_G + iE1
            FamilyNode(nFamNodes + iE1, iFamily, iX) = iES
            Dnu_Cap(iES,iX)                          = MIN( DnuMax, Dnu_Map(iES,iX) )
            dDnu_Eq_Cap(iES,iX)                      = dDnu_Eq_Map(iES,iX)
            IF ( Dnu_Map(iES,iX) >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_Map(iES,iX) == Zero )   dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
          END DO
        END DO
        LepFamilyCount(:,iX) = FamilyCount

        IF ( ( LepMuonWeights(2,iX) > Zero .OR. LepMuonWeights(3,iX) > Zero ) .AND. FamilyCount(2) > 0 ) THEN
          IF ( FamilyCount(2) /= 2 * nE_G ) THEN
            LepErr(iX)    = 2
            LepReason(iX) = iReason_LeptonInvert
            CYCLE
          END IF
        END IF

        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        S_Family         = Zero
        SourceCorrection = Zero
        GroupTarget      = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        IF ( GroupTarget ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iES )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iES )
#endif
          DO iES = 1, nES
            Dnu_0_Coeff(:,iES,iMuonPoint) = Zero
            CoeffCorr(:,iES,iMuonPoint)   = Zero
            iS = ( iES - 1 ) / nE_G + 1
            IF ( SpeciesGroup(iS,iX) == iGroup ) &
              InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
          END DO
          DO iES = 1, nES
            iS = ( iES - 1 ) / nE_G + 1
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily = ( iS + 1 ) / 2
            CALL AccumulateEmissionFamilySource &
              ( nES, iES, iFamily, ChargeSign_ES(iES) * W2_Node(iES,iX), &
                Chi(iES,iX), Dnu_0_Node(iES,iX), Dnu_Cap(iES,iX), dDnu_Eq_Cap(iES,iX), &
                Dnu_0_Coeff(:,:,iMuonPoint), CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
          END DO
        ELSE
          SFam1 = Zero; SFam2 = Zero; SFam3 = Zero
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, Val ) REDUCTION( +: SFam1, SFam2, SFam3 )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, Val ) REDUCTION( +: SFam1, SFam2, SFam3 )
#endif
          DO iES = 1, nES
            iS = ( iES - 1 ) / nE_G + 1
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily            = ( iS + 1 ) / 2
            InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
            Val = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX)
            IF ( iFamily == 1 ) THEN
              SFam1 = SFam1 + Val
            ELSE IF ( iFamily == 2 ) THEN
              SFam2 = SFam2 + Val
            ELSE
              SFam3 = SFam3 + Val
            END IF
          END DO
          S_Family(1) = SFam1
          S_Family(2) = SFam2
          S_Family(3) = SFam3
        END IF
        LepSFamily(:,iX)  = S_Family
        LepSrcCorr(:,iX)  = SourceCorrection
        LepGroupState(iX) = 1
        IF ( GroupHasFlavor(iGroup,iX) .AND. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
          nGroupFlavorActive = nGroupFlavorActive + 1
        END IF
      END DO

      ! --- GPU Kernel L1-b: Pass-1 parallel O(nE^2) flavor-scattering & IMD row sums ---
      IF ( nGroupFlavorActive > 0 ) THEN
        ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$OMP          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$OMP          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$OMP          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$ACC          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$ACC          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$ACC          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
        DO iPointChiralE2 = 1, nPointChiralE2
          iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
          iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
          iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
          IF ( LepGroupState(iX) /= 1 ) CYCLE
          IF ( .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
          iS1 = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE

          iMuonPoint  = MERGE( iX, 1, nMuonPts > 1 )
          iOff1       = ( iS1 - 1 ) * nE_G
          ChargeSign  = REAL( 3 - 2 * iChiral, DP )
          GroupTarget = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )

          IF ( HasAnyFlavScat(iX) ) THEN
            iS2             = iChiral + 2
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint) * Dnu_2 ) * OneMinusDnu_1 &
                                         + ( -TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint) * Dnu_1 ) * OneMinusDnu_2 )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                        + ( -( Gain * Dnu_0_2 * dDnu_Eq_A ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_A ) ) ) &
                        + ( -( Gain * dDnu_Eq_A * dDnu_Eq_B ) + Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                END IF
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                ELSE
                  RowSum = RowSum + Val
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,1,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,2,iMuonPoint) = RowCorr
          END IF

          IF ( Enabled(iProc_IMD,iX) ) THEN
            iS2             = 5 - iChiral
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( PreserveIMDProd(iX) .AND. .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * OneMinusDnu_1 ) * OneMinusDnu_2 &
                                         + ( -FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * Dnu_1 ) * Dnu_2 )
              END DO
            ELSE IF ( PreserveIMDProd(iX) ) THEN
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                CALL AccumulateFamilySource( Val, RowSum, RowCorr )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                UseSterbenz   = InSterbenz(iES_1,iX) .AND. InSterbenz_2
                IF ( UseSterbenz ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                FactorProd = .FALSE.
                IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                     .AND. ( Dnu_0_Node(iES_1,iX) > Zero ) .AND. ( Dnu_0_2 > Zero ) &
                     .AND. ( OneMinusDnu_0(iES_1,iX) > Zero ) .AND. ( OneMinusDnu_0_2 > Zero ) ) THEN
                  IF ( Loss >= TINY( Loss ) / Dnu_0_Node(iES_1,iX) ) THEN
                    ProdCoeff = Loss * Dnu_0_Node(iES_1,iX)
                    IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1,iX) ) THEN
                      ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1,iX)
                      IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_2 ) THEN
                        ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_2 ) * OneMinusDnu_1 ) * OneMinusDnu_2
                        FactorProd = .TRUE.
                      END IF
                    END IF
                  END IF
                END IF
                IF ( FactorProd ) THEN
                  AbsCurr = ( -Loss * Dnu_1 ) * Dnu_2
                  CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(1,iES_2,iMuonPoint), CoeffCorr(1,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(2,iES_2,iMuonPoint), CoeffCorr(2,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( AbsCurr, RowSum, RowCorr )
                ELSE
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,3,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,4,iMuonPoint) = RowCorr
          END IF
        END DO
      END IF

      ! --- GPU Kernel L1-c: Team-parallel Pass-1 finalize, Batcher-sorted charge paths & probe init ---
      nProbing = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE &
      !$OMP PRIVATE( iMuonPoint, iChiral, iE2, iFamily, iFlavor, nFamNodes, nBreakpoints, Error, nBad, &
      !$OMP          SortP, SortK, jStart, iBreak, RefBreak, &
      !$OMP          GroupTarget, HasFlav, UseMatResp, FlavorOverflow, ChargeSign, dS_e, dS_m, &
      !$OMP          S_Family, SourceCorrection, Defect, Def1, Def2, Def3, GroupResNorm, GroupDnuSum, &
      !$OMP          FamilyCount, MuonDestrStep, MuonChange, MuonChargeWeight, MuonMatterWeight, &
      !$OMP          ChargeWeight_Loc, MatterWeight_Loc, SlopeSum, LossSlope, NewSlope, MinAbs, ChargeRef, &
      !$OMP          FlavorBound, FlavorBoundLoc, E_Min, E_Max, E_Lo, RawExch, MappedExch ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt, DnuMax ) &
      !$OMP REDUCTION( +: nProbing )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG &
      !$ACC PRIVATE( iMuonPoint, iChiral, iE2, iFamily, iFlavor, nFamNodes, nBreakpoints, Error, nBad, &
      !$ACC          SortP, SortK, jStart, iBreak, RefBreak, &
      !$ACC          GroupTarget, HasFlav, UseMatResp, FlavorOverflow, ChargeSign, dS_e, dS_m, &
      !$ACC          S_Family, SourceCorrection, Defect, Def1, Def2, Def3, GroupResNorm, GroupDnuSum, &
      !$ACC          FamilyCount, MuonDestrStep, MuonChange, MuonChargeWeight, MuonMatterWeight, &
      !$ACC          ChargeWeight_Loc, MatterWeight_Loc, SlopeSum, LossSlope, NewSlope, MinAbs, ChargeRef, &
      !$ACC          FlavorBound, FlavorBoundLoc, E_Min, E_Max, E_Lo, RawExch, MappedExch ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt, DnuMax ) &
      !$ACC REDUCTION( +: nProbing )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        GroupTarget      = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        S_Family         = LepSFamily(:,iX)
        SourceCorrection = LepSrcCorr(:,iX)
        FamilyCount      = LepFamilyCount(:,iX)
        MuonDestrStep(1) = LepMuonWeights(2,iX)
        MuonDestrStep(2) = LepMuonWeights(3,iX)
        MuonChange       = LepMuonWeights(4,iX)
        MuonChargeWeight = LepMuonWeights(5,iX)
        MuonMatterWeight = LepMuonWeights(6,iX)

        IF ( GroupHasFlavor(iGroup,iX) ) THEN
          IF ( HasAnyFlavScat(iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,1,iMuonPoint)
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                  IF ( FlavRowSum(iE2,iChiral,2,iMuonPoint) /= Zero ) THEN
                    dS_m = ChargeSign * FlavRowSum(iE2,iChiral,2,iMuonPoint)
                    CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                    CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                  END IF
                ELSE
                  S_Family(1) = S_Family(1) + dS_e
                  S_Family(2) = S_Family(2) - dS_e
                END IF
              END DO
            END DO
          END IF
          IF ( Enabled(iProc_IMD,iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,3,iMuonPoint)
                CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                IF ( FlavRowSum(iE2,iChiral,4,iMuonPoint) /= Zero ) THEN
                  dS_m = ChargeSign * FlavRowSum(iE2,iChiral,4,iMuonPoint)
                  CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                END IF
              END DO
            END DO
          END IF
        END IF

        IF ( GroupTarget ) THEN
          CALL FinalizeFamilySource( nES, Dnu_0_Node(:,iX), Dnu_0_Coeff(:,:,iMuonPoint), &
                                     CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
        END IF

        Def1         = -dt * S_Family(1)
        Def2         = -dt * S_Family(2)
        Def3         = -dt * S_Family(3)
        GroupResNorm = Zero
        GroupDnuSum  = Zero
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, Val ) &
        !$OMP REDUCTION( +: Def1, Def2, Def3, GroupResNorm, GroupDnuSum )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, Val ) &
        !$ACC REDUCTION( +: Def1, Def2, Def3, GroupResNorm, GroupDnuSum )
#endif
        DO iES = 1, nES
          iS = ( iES - 1 ) / nE_G + 1
          IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
          iFamily = ( iS + 1 ) / 2
          Val     = ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX)
          IF ( iFamily == 1 ) THEN
            Def1 = Def1 + Val
          ELSE IF ( iFamily == 2 ) THEN
            Def2 = Def2 + Val
          ELSE
            Def3 = Def3 + Val
          END IF
          GroupResNorm = GroupResNorm + W2_Node(iES,iX) * ABS( RadRes(1,iES,iX) )
          GroupDnuSum  = GroupDnuSum  + W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX)
        END DO
        Defect(1) = Def1
        Defect(2) = Def2
        Defect(3) = Def3

        IF ( ALL( Defect == Zero ) .AND. .NOT. ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) ) THEN
          LepFamilyCharge(:,iX) = LepFamilyCharge(:,iX) + dt * S_Family
          LepGroupState(iX)     = 0
          CYCLE
        END IF

        GroupResNorm = MAX( GroupResNorm, MAXVAL( ABS( Defect ) ) )
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iES, iS, DnuFraction )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iES, iS, DnuFraction )
#endif
        DO iES = 1, nES
          iS = ( iES - 1 ) / nE_G + 1
          IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
          DnuFraction = Zero
          IF ( GroupDnuSum > Zero ) THEN
            DnuFraction = W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX) / GroupDnuSum
          END IF
          NodeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
            * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction
          NodeDir(iES,iX) = ChargeSign_ES(iES) &
            * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)
        END DO

        ! Team-parallel BuildLeptonChargePath using Batcher's Odd-Even Mergesort (Knuth 5.2.2M).
        Error = 0
        DO iFamily = 1, nTotalFamilies
          nFamNodes = FamilyCount(iFamily)
          IF ( nFamNodes == 0 ) CYCLE
          nBreakpoints = 2 * nFamNodes + 1
          UseMatResp   = ( iFamily == 2 .AND. MuonDestrStep(1) > Zero )
          IF ( .NOT. ( dt >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) THEN
            Error = 1
            EXIT
          END IF

          nBad = 0
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iLocal, iES ) REDUCTION( +: nBad )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iLocal, iES ) REDUCTION( +: nBad )
#endif
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( ABS( ChargeSign_ES(iES) ) /= One .OR. W2_Node(iES,iX) <= Zero &
                 .OR. dN_dDnu(iES,iX) <= Zero .OR. NodeWeight(iES,iX) < Zero &
                 .OR. Dnu_Map(iES,iX) < Zero .OR. Chi(iES,iX) < Zero ) THEN
              nBad = nBad + 1
            END IF
          END DO
          IF ( nBad > 0 ) THEN
            Error = 1
            EXIT
          END IF

          ChargeWeight_Loc = One
          MatterWeight_Loc = Zero
          IF ( UseMatResp ) THEN
            IF ( MuonChargeWeight < Zero .OR. MuonChargeWeight > One &
                 .OR. MuonMatterWeight < Zero .OR. MuonMatterWeight > One ) THEN
              Error = 1
              EXIT
            END IF
            ChargeWeight_Loc = MuonChargeWeight
            MatterWeight_Loc = MuonMatterWeight
          END IF

          nBad = 0
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iLocal, iES, DnuDirLocal ) REDUCTION( +: nBad )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iLocal, iES, DnuDirLocal ) REDUCTION( +: nBad )
#endif
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( NodeWeight(iES,iX) == Zero ) THEN
              BreakPt(2*iLocal-1,iFamily,iX)    = Zero
              BreakPt(2*iLocal,  iFamily,iX)    = Zero
              BreakNode(2*iLocal-1,iFamily,iX)  = 0
              BreakNode(2*iLocal,  iFamily,iX)  = 0
              BreakAtCap(2*iLocal-1,iFamily,iX) = .FALSE.
              BreakAtCap(2*iLocal,  iFamily,iX) = .FALSE.
            ELSE
              DnuDirLocal = ChargeSign_ES(iES) * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) &
                            / dN_dDnu(iES,iX)
              IF ( .NOT. IsFiniteDP( DnuDirLocal ) .OR. DnuDirLocal == Zero ) THEN
                nBad = nBad + 1
              ELSE
                BreakPt(2*iLocal-1,iFamily,iX)    = -Dnu_Map(iES,iX) / DnuDirLocal
                BreakPt(2*iLocal,  iFamily,iX)    = ( DnuMax - Dnu_Map(iES,iX) ) / DnuDirLocal
                BreakNode(2*iLocal-1,iFamily,iX)  = iLocal
                BreakNode(2*iLocal,  iFamily,iX)  = iLocal
                BreakAtCap(2*iLocal-1,iFamily,iX) = .FALSE.
                BreakAtCap(2*iLocal,  iFamily,iX) = .TRUE.
              END IF
            END IF
          END DO
          BreakPt(nBreakpoints,iFamily,iX)    = Zero
          BreakNode(nBreakpoints,iFamily,iX)  = 0
          BreakAtCap(nBreakpoints,iFamily,iX) = .FALSE.
          IF ( nBad == 0 ) THEN
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iBreak ) REDUCTION( +: nBad )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iBreak ) REDUCTION( +: nBad )
#endif
            DO iBreak = 1, nBreakpoints
              IF ( .NOT. IsFiniteDP( BreakPt(iBreak,iFamily,iX) ) ) nBad = nBad + 1
            END DO
          END IF
          IF ( nBad > 0 ) THEN
            Error = 3
            EXIT
          END IF

          ! Batcher's Odd-Even Mergesort (Knuth 5.2.2M): works for any nBreakpoints
          ! with zero padding and strictly disjoint parallel compare-exchange pairs.
          SortP = 1
          DO WHILE ( SortP < nBreakpoints )
            SortK = SortP
            DO WHILE ( SortK >= 1 )
              jStart = MOD( SortK, SortP )
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( Idx0, Idx1, ValA, ValB, NodeA, NodeB, CapA, CapB, SwapPair )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( Idx0, Idx1, ValA, ValB, NodeA, NodeB, CapA, CapB, SwapPair )
#endif
              DO Idx0 = jStart, nBreakpoints - 1 - SortK
                IF ( MOD( Idx0 - jStart, 2 * SortK ) < SortK &
                     .AND. ( Idx0 / ( 2 * SortP ) ) == ( ( Idx0 + SortK ) / ( 2 * SortP ) ) ) THEN
                  Idx1  = Idx0 + SortK + 1
                  ValA  = BreakPt(Idx0+1,iFamily,iX)
                  ValB  = BreakPt(Idx1,  iFamily,iX)
                  NodeA = BreakNode(Idx0+1,iFamily,iX)
                  NodeB = BreakNode(Idx1,  iFamily,iX)
                  CapA  = BreakAtCap(Idx0+1,iFamily,iX)
                  CapB  = BreakAtCap(Idx1,  iFamily,iX)
                  SwapPair = ( ValA > ValB ) .OR. ( ValA == ValB .AND. &
                    ( NodeA > NodeB .OR. ( NodeA == NodeB .AND. ( CapA .AND. .NOT. CapB ) ) ) )
                  IF ( SwapPair ) THEN
                    BreakPt(Idx0+1,iFamily,iX)    = ValB
                    BreakPt(Idx1,  iFamily,iX)    = ValA
                    BreakNode(Idx0+1,iFamily,iX)  = NodeB
                    BreakNode(Idx1,  iFamily,iX)  = NodeA
                    BreakAtCap(Idx0+1,iFamily,iX) = CapB
                    BreakAtCap(Idx1,  iFamily,iX) = CapA
                  END IF
                END IF
              END DO
              SortK = SortK / 2
            END DO
            SortP = 2 * SortP
          END DO

          SlopeSum = Zero
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iLocal, iES ) REDUCTION( +: SlopeSum )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iLocal, iES ) REDUCTION( +: SlopeSum )
#endif
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( ChargeSign_ES(iES) < Zero ) THEN
              dDnu_Work(iLocal,iX) = NodeWeight(iES,iX)
              SlopeSum             = SlopeSum + NodeWeight(iES,iX)
            ELSE
              dDnu_Work(iLocal,iX) = Zero
            END IF
          END DO
          ChargeSlope(1,iFamily,iX) = SlopeSum
          DO iBreak = 1, nBreakpoints
            iLocal = BreakNode(iBreak,iFamily,iX)
            IF ( iLocal == 0 ) THEN
              ChargeSlope(iBreak+1,iFamily,iX) = SlopeSum
              CYCLE
            END IF
            iES       = FamilyNode(iLocal,iFamily,iX)
            LossSlope = dt * Chi(iES,iX) * ( NodeWeight(iES,iX) / dN_dDnu(iES,iX) )
            IF ( UseMatResp ) LossSlope = ChargeWeight_Loc * LossSlope
            IF ( BreakAtCap(iBreak,iFamily,iX) ) THEN
              NewSlope = NodeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
            ELSE
              NewSlope = MERGE( NodeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
            END IF
            SlopeSum                         = SlopeSum + ( NewSlope - dDnu_Work(iLocal,iX) )
            dDnu_Work(iLocal,iX)             = NewSlope
            ChargeSlope(iBreak+1,iFamily,iX) = SlopeSum
          END DO

          RefBreak = 1
          MinAbs   = ABS( BreakPt(1,iFamily,iX) )
          DO iBreak = 2, nBreakpoints
            IF ( ABS( BreakPt(iBreak,iFamily,iX) ) < MinAbs ) THEN
              MinAbs   = ABS( BreakPt(iBreak,iFamily,iX) )
              RefBreak = iBreak
            END IF
          END DO

          ChargeRef = Zero
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iLocal, iES, DnuDirLocal, DnuChange, DnuBefore, DnuAfter, &
          !$OMP                      DnuDeparture, ChargeTerm ) REDUCTION( +: ChargeRef )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iLocal, iES, DnuDirLocal, DnuChange, DnuBefore, DnuAfter, &
          !$ACC                      DnuDeparture, ChargeTerm ) REDUCTION( +: ChargeRef )
#endif
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( NodeWeight(iES,iX) == Zero ) THEN
              DnuDirLocal = Zero
            ELSE
              DnuDirLocal = ChargeSign_ES(iES) * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) &
                            / dN_dDnu(iES,iX)
            END IF
            DnuChange    = MAX( -Dnu_Map(iES,iX), DnuDirLocal * BreakPt(RefBreak,iFamily,iX) )
            DnuBefore    = Dnu_Map(iES,iX) + DnuChange
            DnuAfter     = MIN( DnuMax, DnuBefore )
            DnuDeparture = DnuAfter - Dnu_0_Node(iES,iX)
            IF ( DnuBefore > Zero .AND. DnuBefore < DnuMax ) DnuDeparture = dDnu_Eq_Map(iES,iX) + DnuChange
            IF ( UseMatResp ) THEN
              ChargeTerm = dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * DnuChange &
                           + ChargeWeight_Loc * ( dt * Chi(iES,iX) * DnuDeparture )
            ELSE
              ChargeTerm = dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * DnuChange &
                           + dt * Chi(iES,iX) * DnuDeparture
            END IF
            ChargeRef = ChargeRef + ChargeSign_ES(iES) * W2_Node(iES,iX) * ChargeTerm
          END DO
          IF ( UseMatResp ) ChargeRef = ChargeRef - MatterWeight_Loc * MuonChange
          ChargeVal(RefBreak,iFamily,iX) = ChargeRef

          DO iBreak = RefBreak + 1, nBreakpoints
            ChargeVal(iBreak,iFamily,iX) = ChargeVal(iBreak-1,iFamily,iX) &
              + ChargeSlope(iBreak,iFamily,iX) * ( BreakPt(iBreak,iFamily,iX) - BreakPt(iBreak-1,iFamily,iX) )
          END DO
          DO iBreak = RefBreak - 1, 1, -1
            ChargeVal(iBreak,iFamily,iX) = ChargeVal(iBreak+1,iFamily,iX) &
              - ChargeSlope(iBreak+1,iFamily,iX) * ( BreakPt(iBreak+1,iFamily,iX) - BreakPt(iBreak,iFamily,iX) )
          END DO

          nBad = 0
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iBreak ) REDUCTION( +: nBad )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iBreak ) REDUCTION( +: nBad )
#endif
          DO iBreak = 1, nBreakpoints
            IF ( .NOT. IsFiniteDP( ChargeVal(iBreak,iFamily,iX) ) ) nBad = nBad + 1
            IF ( .NOT. IsFiniteDP( ChargeSlope(iBreak,iFamily,iX) ) &
                 .OR. ChargeSlope(iBreak,iFamily,iX) < Zero ) nBad = nBad + 1
          END DO
          IF ( .NOT. IsFiniteDP( ChargeSlope(nBreakpoints+1,iFamily,iX) ) &
               .OR. ChargeSlope(nBreakpoints+1,iFamily,iX) < Zero ) nBad = nBad + 1
          IF ( nBad > 0 ) THEN
            Error = 3
            EXIT
          END IF
        END DO
        IF ( Error /= 0 ) THEN
          LepErr(iX)        = Error
          LepReason(iX)     = iReason_LeptonInvert
          LepGroupState(iX) = 0
          CYCLE
        END IF

        LepChargeParam(:,iX) = Zero
        HasFlav              = GroupHasFlavor(iGroup,iX)
        IF ( .NOT. HasFlav ) CYCLE

        ! Assemble FlavorBound from per-coefficient cached sums (zero O(nE^2) work per iteration).
        FlavorBound    = Zero
        FlavorOverflow = .FALSE.
        IF ( .NOT. ( MuonDestrStep(2) > Zero ) ) THEN
          DO iFlavor = 1, nFlavProcesses
            IF ( .NOT. Enabled(FlavorProcessIDOf(iFlavor),iX) .OR. FlavorOverflow ) CYCLE
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup .OR. FlavorOverflow ) CYCLE
              FlavorBoundLoc = FlavorBound_Cached(iChiral,iFlavor,iMuonPoint)
              IF ( FlavorOverflow_Cached(iChiral,iFlavor,iMuonPoint) .OR. .NOT. IsFiniteDP( FlavorBoundLoc ) ) THEN
                FlavorBound    = HUGE( One )
                FlavorOverflow = .TRUE.
              ELSE IF ( FlavorBoundLoc > HUGE( One ) - FlavorBound ) THEN
                FlavorBound    = HUGE( One )
                FlavorOverflow = .TRUE.
              ELSE
                FlavorBound = FlavorBound + FlavorBoundLoc
              END IF
            END DO
          END DO
        END IF

        E_Min = MERGE( -HUGE( One ), -FlavorBound, MuonDestrStep(2) > Zero )
        E_Max = MERGE(  HUGE( One ),  FlavorBound, MuonDestrStep(2) > Zero )
        IF ( .NOT. IsFiniteDP( E_Min ) .OR. .NOT. IsFiniteDP( E_Max ) ) THEN
          LepErr(iX)        = 2
          LepReason(iX)     = iReason_FlavorInvert
          LepGroupState(iX) = 0
          CYCLE
        END IF

        DO iFamily = 1, 2
          nBreakpoints = 2 * FamilyCount(iFamily) + 1
          IF ( FamilyCount(iFamily) == 0 ) THEN
            Error = 2
            EXIT
          END IF
          IF ( ChargeSlope(1,iFamily,iX) == Zero ) THEN
            IF ( iFamily == 1 ) THEN
              E_Min = MAX( E_Min, ChargeVal(1,iFamily,iX) )
            ELSE IF ( MuonChargeWeight > Zero ) THEN
              RawExch = -ChargeVal(1,iFamily,iX)
              IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                MappedExch = SIGN( HUGE( One ), RawExch )
              ELSE
                MappedExch = RawExch / MuonChargeWeight
              END IF
              E_Max = MIN( E_Max, MappedExch )
            ELSE IF ( ChargeVal(1,iFamily,iX) > Zero ) THEN
              Error = 2
              EXIT
            END IF
          END IF
          IF ( ChargeSlope(nBreakpoints+1,iFamily,iX) == Zero ) THEN
            IF ( iFamily == 1 ) THEN
              E_Max = MIN( E_Max, ChargeVal(nBreakpoints,iFamily,iX) )
            ELSE IF ( MuonChargeWeight > Zero ) THEN
              RawExch = -ChargeVal(nBreakpoints,iFamily,iX)
              IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                MappedExch = SIGN( HUGE( One ), RawExch )
              ELSE
                MappedExch = RawExch / MuonChargeWeight
              END IF
              E_Min = MAX( E_Min, MappedExch )
            ELSE IF ( ChargeVal(nBreakpoints,iFamily,iX) < Zero ) THEN
              Error = 2
              EXIT
            END IF
          END IF
        END DO
        IF ( Error /= 0 .OR. E_Min > E_Max ) THEN
          LepErr(iX)        = 2
          LepReason(iX)     = iReason_FlavorInvert
          LepGroupState(iX) = 0
          CYCLE
        END IF

        E_Lo                  = MAX( E_Min, MIN( Zero, E_Max ) )
        LepProbeStage(iX)     = 0
        LepProbeFlags(1,iX)   = .FALSE.
        LepProbeFlags(2,iX)   = .TRUE.
        LepProbeFlags(3,iX)   = .TRUE.
        LepProbeFlags(4,iX)   = .FALSE.
        LepProbeIdx(1,iX)     = 1
        LepProbeIdx(2,iX)     = 2
        LepProbeIdx(3,iX)     = 0
        LepProbeIdx(4,iX)     = 0
        LepBreakFin(iX)       = 0
        LepProbeScalars(1,iX) = E_Min
        LepProbeScalars(2,iX) = E_Max
        LepProbeScalars(3,iX) = E_Lo
        LepProbeScalars(4,iX) = Zero
        LepProbeScalars(5,iX) = Zero
        LepProbeScalars(6,iX) = E_Lo
        LepProbeScalars(7,iX) = Zero
        LepProbeScalars(8,iX) = One
        LepProbeScalars(9,iX) = Zero
        LepProbeScalars(10,iX)= Zero
        LepProbeScalars(11:15,iX) = Zero
        LepSMuTry(iX)         = Zero
        nProbing              = nProbing + 1
      END DO

      ! --- GPU Probe State Machine (stages 0..6): Team-parallel probe prep + parallel I_Flav_Try ---
      DO WHILE ( nProbing > 0 )
        nNeedFlavEval = 0
        nFlavNodes    = MIN( 4 * nE_G, nES )
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( iMuonPoint, iFamily, nFamNodes, Error, FamilyCount, &
        !$OMP          MuonChargeWeight, MuonDestrStep, E_Try, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$OMP          Lambda_Try, LambdaSlope, S_Mu_Try ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, nFlavNodes, dt, DnuMax ) &
        !$OMP REDUCTION( +: nNeedFlavEval )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( iMuonPoint, iFamily, nFamNodes, Error, FamilyCount, &
        !$ACC          MuonChargeWeight, MuonDestrStep, E_Try, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$ACC          Lambda_Try, LambdaSlope, S_Mu_Try ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, nFlavNodes, dt, DnuMax ) &
        !$ACC REDUCTION( +: nNeedFlavEval )
#endif
        DO iX = iX_Start, iX_End
          IF ( LepProbeStage(iX) < 0 ) CYCLE
          iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
          FamilyCount      = LepFamilyCount(:,iX)
          MuonDestrStep(2) = LepMuonWeights(3,iX)
          MuonChargeWeight = LepMuonWeights(5,iX)
          E_Try            = LepProbeScalars(6,iX)
          ProbeRightLimit  = LepProbeFlags(2,iX)
          WriteToRef       = LepProbeFlags(3,iX)
          SkipDnuCur       = LepProbeFlags(4,iX)

          CALL InvertFlavorChargePaths &
            ( FamilyCount, BreakPt(:,:,iX), ChargeVal(:,:,iX), ChargeSlope(:,:,iX), &
              MuonChargeWeight, E_Try, ProbeRightLimit, Lambda_Try, LambdaSlope, Error )
          IF ( Error /= 0 ) THEN
            LepErr(iX)        = Error
            LepReason(iX)     = iReason_FlavorInvert
            LepGroupState(iX) = 0
            LepProbeStage(iX) = -1
            CYCLE
          END IF
          LepLambda(:,3,iX) = Lambda_Try

          IF ( .NOT. SkipDnuCur ) THEN
            S_Mu_Try = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES )
#endif
            DO iES = 1, nES
              Dnu_Hi(iES,iMuonPoint) = Zero
            END DO
            DO iFamily = 1, 2
              nFamNodes = FamilyCount(iFamily)
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iLocal, iES, Dnu_Raw_Node, LocalDeparture ) &
              !$OMP REDUCTION( +: S_Mu_Try )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iLocal, iES, Dnu_Raw_Node, LocalDeparture ) &
              !$ACC REDUCTION( +: S_Mu_Try )
#endif
              DO iLocal = 1, nFamNodes
                iES                    = FamilyNode(iLocal, iFamily, iX)
                Dnu_Raw_Node           = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                Dnu_Hi(iES,iMuonPoint) = MIN( DnuMax, MAX( Zero, Dnu_Raw_Node ) )
                IF ( MuonDestrStep(2) > Zero .AND. iFamily == 2 ) THEN
                  LocalDeparture = Dnu_Hi(iES,iMuonPoint) - Dnu_0_Node(iES,iX)
                  IF ( Dnu_Raw_Node > Zero .AND. Dnu_Raw_Node < DnuMax ) LocalDeparture = &
                    dDnu_Eq_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                  S_Mu_Try = S_Mu_Try - ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * LocalDeparture
                END IF
              END DO
            END DO
            IF ( MuonDestrStep(2) > Zero ) S_Mu_Try = dt * S_Mu_Try
            LepSMuTry(iX) = S_Mu_Try
            IF ( WriteToRef ) THEN
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iES )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iES )
#endif
              DO iES = 1, nES
                Dnu_Lo(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint)
              END DO
            END IF

#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, iFamily, Dnu_Raw )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, iFamily, Dnu_Raw )
#endif
            DO iES = 1, nFlavNodes
              iFamily = ( (iES - 1) / nE_G + 2 ) / 2
              Dnu_Raw = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
              IF ( Dnu_Raw > Zero .AND. Dnu_Raw < DnuMax ) THEN
                dDnu_Eq_Flav(iES,iMuonPoint) = dDnu_Eq_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
              ELSE
                dDnu_Eq_Flav(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint) - Dnu_0_Node(iES,iX)
              END IF
              OneMinusDnu_Flav(iES,iMuonPoint) = One - Dnu_Hi(iES,iMuonPoint)
              InSterbenz(iES,iX)               = InSterbenzInterval( Dnu_Hi(iES,iMuonPoint), Dnu_0_Node(iES,iX) )
            END DO
            nNeedFlavEval = nNeedFlavEval + 1
          END IF
        END DO

        IF ( nNeedFlavEval > 0 ) THEN
          ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
          !$OMP          Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_B, dDnu_Eq_1, &
          !$OMP          Gain, Loss, LocalSum ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
          !$ACC          Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_B, dDnu_Eq_1, &
          !$ACC          Gain, Loss, LocalSum ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
          DO iPointChiralE2 = 1, nPointChiralE2
            iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
            iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
            iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
            IF ( LepProbeStage(iX) < 0 .OR. LepProbeFlags(4,iX) ) CYCLE
            iS1 = iChiral
            IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
            iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
            iOff1      = ( iS1 - 1 ) * nE_G

            IF ( HasAnyFlavScat(iX) ) THEN
              iS2           = iChiral + 2
              iES_2         = ( iS2 - 1 ) * nE_G + iE2
              Dnu_2         = Dnu_Hi(iES_2,iMuonPoint)
              OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iMuonPoint)
              LocalSum      = Zero
              DO iE1 = 1, nE_G
                Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1 = iOff1 + iE1
                IF ( InSterbenz(iES_2,iX) .AND. InSterbenz(iES_1,iX) ) THEN
                  Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                  OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                  dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iMuonPoint)
                  dDnu_Eq_1       = dDnu_Eq_Flav(iES_1,iMuonPoint)
                  LocalSum = LocalSum + ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B &
                                          + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                                        + ( -( Gain * Dnu_0_2 * dDnu_Eq_1 ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_1 ) ) ) &
                                        + ( -( Gain * dDnu_Eq_1 * dDnu_Eq_B ) + Loss * dDnu_Eq_1 * dDnu_Eq_B )
                ELSE
                  LocalSum = LocalSum + ( Gain * Dnu_2 ) * OneMinusDnu_Flav(iES_1,iMuonPoint) &
                                      + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * OneMinusDnu_2
                END IF
              END DO
              FlavRowSum(iE2,iChiral,1,iMuonPoint) = LocalSum
            END IF

            IF ( Enabled(iProc_IMD,iX) ) THEN
              iS2           = 5 - iChiral
              iES_2         = ( iS2 - 1 ) * nE_G + iE2
              Dnu_2         = Dnu_Hi(iES_2,iMuonPoint)
              OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iMuonPoint)
              LocalSum      = Zero
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1 = iOff1 + iE1
                IF ( InSterbenz(iES_2,iX) .AND. InSterbenz(iES_1,iX) ) THEN
                  Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                  OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                  dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iMuonPoint)
                  dDnu_Eq_1       = dDnu_Eq_Flav(iES_1,iMuonPoint)
                  LocalSum = LocalSum + ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                                        + ( Gain * dDnu_Eq_1 * dDnu_Eq_B - Loss * dDnu_Eq_1 * dDnu_Eq_B )
                ELSE
                  LocalSum = LocalSum + ( Gain * OneMinusDnu_Flav(iES_1,iMuonPoint) ) * OneMinusDnu_2 &
                                      + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * Dnu_2
                END IF
              END DO
              FlavRowSum(iE2,iChiral,3,iMuonPoint) = LocalSum
            END IF
          END DO
        END IF

        ! --- GPU Kernel L2-c: Advance flavor probe state machine per point ---
        nProbing = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iMuonPoint, iChiral, iE2, ProbeStage, FamilyCount, nBreak_e, nBreak_m, &
        !$OMP          iBreak_e, iBreak_m, Step_e, Step_m, nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, &
        !$OMP          HasBreak_e, HasBreak_m, PickElec, FoundRoot, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$OMP          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
        !$OMP          E_Min, E_Max, E_Lo, E_Hi, E_End, E_Try, E_Last, Dir_E, RayStep, Poly_C0, &
        !$OMP          I_Flav_Try, S_Mu_Try, Q_Try, Q_Hi, Q_Mid, ChargeSign, LocalSum, &
        !$OMP          E_Break_e, E_Break_m, RawExch, BreakpointExchange ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, dt ) &
        !$OMP REDUCTION( +: nProbing )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iMuonPoint, iChiral, iE2, ProbeStage, FamilyCount, nBreak_e, nBreak_m, &
        !$ACC          iBreak_e, iBreak_m, Step_e, Step_m, nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, &
        !$ACC          HasBreak_e, HasBreak_m, PickElec, FoundRoot, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$ACC          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
        !$ACC          E_Min, E_Max, E_Lo, E_Hi, E_End, E_Try, E_Last, Dir_E, RayStep, Poly_C0, &
        !$ACC          I_Flav_Try, S_Mu_Try, Q_Try, Q_Hi, Q_Mid, ChargeSign, LocalSum, &
        !$ACC          E_Break_e, E_Break_m, RawExch, BreakpointExchange ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, dt ) &
        !$ACC REDUCTION( +: nProbing )
#endif
        DO iX = iX_Start, iX_End
          IF ( LepProbeStage(iX) < 0 ) CYCLE
          iMuonPoint         = MERGE( iX, 1, nMuonPts > 1 )
          ProbeStage         = LepProbeStage(iX)
          FamilyCount        = LepFamilyCount(:,iX)
          MuonDestrStep(2)   = LepMuonWeights(3,iX)
          MuonChange         = LepMuonWeights(4,iX)
          MuonChargeWeight   = LepMuonWeights(5,iX)
          FlavorSourceWeight = LepMuonWeights(7,iX)
          MuonSourceWeight   = LepMuonWeights(8,iX)
          E_Min              = LepProbeScalars(1,iX)
          E_Max              = LepProbeScalars(2,iX)
          E_Lo               = LepProbeScalars(3,iX)
          E_End              = LepProbeScalars(5,iX)
          E_Try              = LepProbeScalars(6,iX)
          E_Last             = LepProbeScalars(7,iX)
          Dir_E              = LepProbeScalars(8,iX)
          RayStep            = LepProbeScalars(9,iX)
          Poly_C0            = LepProbeScalars(10,iX)
          iE_Lo              = LepProbeIdx(1,iX)
          iE_Hi              = LepProbeIdx(2,iX)
          iMid               = LepProbeIdx(3,iX)
          nBreakAll          = LepProbeIdx(4,iX)
          nBreakFin          = LepBreakFin(iX)
          FoundRoot          = LepProbeFlags(1,iX)
          ProbeRightLimit    = LepProbeFlags(2,iX)
          WriteToRef         = LepProbeFlags(3,iX)
          SkipDnuCur         = LepProbeFlags(4,iX)
          S_Mu_Try           = LepSMuTry(iX)

          IF ( .NOT. SkipDnuCur ) THEN
            I_Flav_Try = Zero
            IF ( HasAnyFlavScat(iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalSum   = Zero
                DO iE2 = 1, nE_G
                  LocalSum = LocalSum + FlavRowSum(iE2,iChiral,1,iMuonPoint)
                END DO
                I_Flav_Try = I_Flav_Try + ChargeSign * LocalSum
              END DO
            END IF
            IF ( Enabled(iProc_IMD,iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalSum   = Zero
                DO iE2 = 1, nE_G
                  LocalSum = LocalSum + FlavRowSum(iE2,iChiral,3,iMuonPoint)
                END DO
                I_Flav_Try = I_Flav_Try + ChargeSign * LocalSum
              END DO
            END IF
            LepProbeScalars(13,iX) = I_Flav_Try
          ELSE
            I_Flav_Try = LepProbeScalars(13,iX)
          END IF

          IF ( ProbeStage == 0 ) THEN
            LepLambda(:,1,iX)      = LepLambda(:,3,iX)
            LepProbeScalars(11,iX) = I_Flav_Try
            LepProbeScalars(14,iX) = S_Mu_Try
            IF ( MuonDestrStep(2) > Zero ) THEN
              Poly_C0 = E_Lo - FlavorSourceWeight * dt * I_Flav_Try - MuonSourceWeight * ( S_Mu_Try - MuonChange )
            ELSE
              Poly_C0 = E_Lo - dt * I_Flav_Try
            END IF
            LepProbeScalars(10,iX) = Poly_C0
            FoundRoot              = ( Poly_C0 == Zero )
            IF ( FoundRoot ) THEN
              LepChargeParam(1:2,iX) = LepLambda(:,3,iX)
              LepProbeFlags(1,iX)    = .TRUE.
              LepProbeStage(iX)      = -1
              CYCLE
            END IF
            Dir_E    = MERGE( -One, One, Poly_C0 > Zero )
            E_End    = MERGE( E_Min, E_Max, Dir_E < Zero )
            nBreak_e = 2 * FamilyCount(1) + 1
            nBreak_m = 2 * FamilyCount(2) + 1
            IF ( Dir_E > Zero ) THEN
              iBreak_e = 1;        Step_e = 1
              iBreak_m = nBreak_m; Step_m = -1
            ELSE
              iBreak_e = nBreak_e; Step_e = -1
              iBreak_m = 1;        Step_m = 1
            END IF

            nBreakAll                     = 1
            FlavBreakPt(1,iMuonPoint)     = E_Lo
            E_Break_e                     = Zero
            E_Break_m                     = Zero
            DO
              HasBreak_e = .FALSE.
              DO WHILE ( iBreak_e >= 1 .AND. iBreak_e <= nBreak_e )
                E_Break_e = ChargeVal(iBreak_e,1,iX)
                IF ( Dir_E > Zero ) THEN
                  IF ( E_Break_e <= E_Lo ) THEN
                    iBreak_e = iBreak_e + Step_e
                  ELSE IF ( E_Break_e < E_End ) THEN
                    HasBreak_e = .TRUE.
                    EXIT
                  ELSE
                    iBreak_e = nBreak_e + 1
                  END IF
                ELSE
                  IF ( E_Break_e >= E_Lo ) THEN
                    iBreak_e = iBreak_e + Step_e
                  ELSE IF ( E_Break_e > E_End ) THEN
                    HasBreak_e = .TRUE.
                    EXIT
                  ELSE
                    iBreak_e = 0
                  END IF
                END IF
              END DO

              HasBreak_m = .FALSE.
              IF ( MuonChargeWeight > Zero ) THEN
                DO WHILE ( iBreak_m >= 1 .AND. iBreak_m <= nBreak_m )
                  RawExch = -ChargeVal(iBreak_m,2,iX)
                  IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                    E_Break_m = SIGN( HUGE( One ), RawExch )
                  ELSE
                    E_Break_m = RawExch / MuonChargeWeight
                  END IF
                  IF ( Dir_E > Zero ) THEN
                    IF ( E_Break_m <= E_Lo ) THEN
                      iBreak_m = iBreak_m + Step_m
                    ELSE IF ( E_Break_m < E_End ) THEN
                      HasBreak_m = .TRUE.
                      EXIT
                    ELSE
                      iBreak_m = 0
                    END IF
                  ELSE
                    IF ( E_Break_m >= E_Lo ) THEN
                      iBreak_m = iBreak_m + Step_m
                    ELSE IF ( E_Break_m > E_End ) THEN
                      HasBreak_m = .TRUE.
                      EXIT
                    ELSE
                      iBreak_m = nBreak_m + 1
                    END IF
                  END IF
                END DO
              END IF

              IF ( .NOT. HasBreak_e .AND. .NOT. HasBreak_m ) EXIT
              IF ( HasBreak_e .AND. HasBreak_m ) THEN
                PickElec = MERGE( E_Break_e <= E_Break_m, E_Break_e >= E_Break_m, Dir_E > Zero )
              ELSE
                PickElec = HasBreak_e
              END IF
              IF ( PickElec ) THEN
                BreakpointExchange = E_Break_e
                iBreak_e           = iBreak_e + Step_e
              ELSE
                BreakpointExchange = E_Break_m
                iBreak_m           = iBreak_m + Step_m
              END IF
              IF ( ( Dir_E > Zero .AND. BreakpointExchange > FlavBreakPt(nBreakAll,iMuonPoint) ) &
                   .OR. ( Dir_E < Zero .AND. BreakpointExchange < FlavBreakPt(nBreakAll,iMuonPoint) ) ) THEN
                nBreakAll                        = nBreakAll + 1
                FlavBreakPt(nBreakAll,iMuonPoint)= BreakpointExchange
              END IF
            END DO
            IF ( ( Dir_E > Zero .AND. E_End > FlavBreakPt(nBreakAll,iMuonPoint) ) &
                 .OR. ( Dir_E < Zero .AND. E_End < FlavBreakPt(nBreakAll,iMuonPoint) ) ) THEN
              nBreakAll                        = nBreakAll + 1
              FlavBreakPt(nBreakAll,iMuonPoint)= E_End
            END IF

            IF ( nBreakAll < 2 ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF

            IF ( nBreakAll == 2 .AND. ABS( FlavBreakPt(2,iMuonPoint) ) == HUGE( One ) ) THEN
              nBreakFin       = 1
              E_Last          = FlavBreakPt(1,iMuonPoint)
              RayStep         = MAX( One, ABS( E_Last ), ABS( Poly_C0 ) )
              E_Try           = E_Last + Dir_E * RayStep
              IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
              ProbeStage      = 6
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .FALSE.
              SkipDnuCur      = .FALSE.
            ELSE
              iE_Lo           = 1
              iE_Hi           = 2
              ProbeStage      = 1
              E_Try           = FlavBreakPt(2,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .FALSE.
              SkipDnuCur      = .FALSE.
            END IF
          ELSE IF ( ProbeStage == 1 ) THEN
            LepLambda(:,2,iX)      = LepLambda(:,3,iX)
            LepProbeScalars(12,iX) = I_Flav_Try
            LepProbeScalars(15,iX) = S_Mu_Try
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Try = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Try = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Try ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            Q_Hi = Q_Try
            IF ( Q_Hi >= Zero ) THEN
              FoundRoot       = .TRUE.
              ProbeStage      = 4
              E_Try           = FlavBreakPt(1,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .TRUE.
              SkipDnuCur      = .TRUE.
            ELSE IF ( nBreakAll == 2 ) THEN
              LepProbeFlags(1,iX) = .FALSE.
              LepProbeStage(iX)   = -1
              CYCLE
            ELSE
              nBreakFin = nBreakAll
              IF ( ABS( FlavBreakPt(nBreakAll,iMuonPoint) ) == HUGE( One ) .AND. nBreakAll >= 3 ) &
                nBreakFin = nBreakAll - 1
              IF ( nBreakFin > 2 ) THEN
                ProbeStage      = 2
                E_Try           = FlavBreakPt(nBreakFin,iMuonPoint)
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .FALSE.
                SkipDnuCur      = .FALSE.
              ELSE IF ( nBreakFin < nBreakAll ) THEN
                E_Last  = FlavBreakPt(nBreakFin,iMuonPoint)
                RayStep = MAX( One, ABS( E_Last ), -Q_Hi )
                E_Try   = E_Last + Dir_E * RayStep
                IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                  LepErr(iX)        = 2
                  LepReason(iX)     = iReason_FlavorInvert
                  LepGroupState(iX) = 0
                  LepProbeStage(iX) = -1
                  CYCLE
                END IF
                ProbeStage      = 6
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .FALSE.
                SkipDnuCur      = .FALSE.
              ELSE
                LepProbeFlags(1,iX) = .FALSE.
                LepProbeStage(iX)   = -1
                CYCLE
              END IF
            END IF
          ELSE IF ( ProbeStage == 2 ) THEN
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Mid = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Mid = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Mid ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            IF ( Q_Mid >= Zero ) THEN
              iE_Lo = 2
              iE_Hi = nBreakFin
              IF ( iE_Hi - iE_Lo > 1 ) THEN
                iMid            = ( iE_Lo + iE_Hi ) / 2
                ProbeStage      = 3
                E_Try           = FlavBreakPt(iMid,iMuonPoint)
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .FALSE.
                SkipDnuCur      = .FALSE.
              ELSE
                FoundRoot       = .TRUE.
                ProbeStage      = 4
                E_Try           = FlavBreakPt(iE_Lo,iMuonPoint)
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .TRUE.
                SkipDnuCur      = .FALSE.
              END IF
            ELSE IF ( nBreakFin < nBreakAll ) THEN
              E_Last  = FlavBreakPt(nBreakFin,iMuonPoint)
              RayStep = MAX( One, ABS( E_Last ), -Q_Mid )
              E_Try   = E_Last + Dir_E * RayStep
              IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
              ProbeStage      = 6
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .FALSE.
              SkipDnuCur      = .FALSE.
            ELSE
              LepProbeFlags(1,iX) = .FALSE.
              LepProbeStage(iX)   = -1
              CYCLE
            END IF
          ELSE IF ( ProbeStage == 6 ) THEN
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Try = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Try = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Try ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            IF ( Q_Try >= Zero ) THEN
              FlavBreakPt(nBreakAll,iMuonPoint) = E_Try
              iE_Lo           = nBreakFin
              iE_Hi           = nBreakAll
              FoundRoot       = .TRUE.
              ProbeStage      = 4
              E_Try           = FlavBreakPt(iE_Lo,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .TRUE.
              SkipDnuCur      = .FALSE.
            ELSE
              IF ( RayStep >= HUGE( One ) * 0.25_DP ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
              RayStep = Two * RayStep
              E_Try   = E_Last + Dir_E * RayStep
              IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
            END IF
          ELSE IF ( ProbeStage == 3 ) THEN
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Mid = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Mid = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Mid ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            IF ( Q_Mid >= Zero ) THEN
              iE_Hi = iMid
            ELSE
              iE_Lo = iMid
            END IF
            IF ( iE_Hi - iE_Lo > 1 ) THEN
              iMid  = ( iE_Lo + iE_Hi ) / 2
              E_Try = FlavBreakPt(iMid,iMuonPoint)
            ELSE
              FoundRoot       = .TRUE.
              ProbeStage      = 4
              E_Try           = FlavBreakPt(iE_Lo,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .TRUE.
              SkipDnuCur      = .FALSE.
            END IF
          ELSE IF ( ProbeStage == 4 ) THEN
            LepLambda(:,1,iX)     = LepLambda(:,3,iX)
            E_Lo                  = FlavBreakPt(iE_Lo,iMuonPoint)
            E_Hi                  = FlavBreakPt(iE_Hi,iMuonPoint)
            LepProbeScalars(3,iX) = E_Lo
            LepProbeScalars(4,iX) = E_Hi
            IF ( SkipDnuCur ) THEN
              LepProbeFlags(1,iX) = FoundRoot
              LepProbeStage(iX)   = -1
              CYCLE
            ELSE
              LepProbeScalars(11,iX) = I_Flav_Try
              LepProbeScalars(14,iX) = S_Mu_Try
              ProbeStage             = 5
              E_Try                  = E_Hi
              ProbeRightLimit        = ( Dir_E > Zero )
              WriteToRef             = .FALSE.
              SkipDnuCur             = .FALSE.
            END IF
          ELSE
            LepLambda(:,2,iX)      = LepLambda(:,3,iX)
            LepProbeScalars(12,iX) = I_Flav_Try
            LepProbeScalars(15,iX) = S_Mu_Try
            LepProbeFlags(1,iX)    = FoundRoot
            LepProbeStage(iX)      = -1
            CYCLE
          END IF

          LepProbeStage(iX)     = ProbeStage
          LepProbeIdx(1,iX)     = iE_Lo
          LepProbeIdx(2,iX)     = iE_Hi
          LepProbeIdx(3,iX)     = iMid
          LepProbeIdx(4,iX)     = nBreakAll
          LepBreakFin(iX)       = nBreakFin
          LepProbeFlags(1,iX)   = FoundRoot
          LepProbeFlags(2,iX)   = ProbeRightLimit
          LepProbeFlags(3,iX)   = WriteToRef
          LepProbeFlags(4,iX)   = SkipDnuCur
          LepProbeScalars(5,iX) = E_End
          LepProbeScalars(6,iX) = E_Try
          LepProbeScalars(7,iX) = E_Last
          LepProbeScalars(8,iX) = Dir_E
          LepProbeScalars(9,iX) = RayStep
          nProbing              = nProbing + 1
        END DO
      END DO

      ! --- GPU Kernel L3-a: Team-parallel segment dDnu_Seg for flavor quadratic ---
      nNeedSegment = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE &
      !$OMP PRIVATE( iMuonPoint, iFamily, nFamNodes, FamilyCount, Lambda_Lo, Lambda_Hi ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nES, DnuMax ) &
      !$OMP REDUCTION( +: nNeedSegment )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG &
      !$ACC PRIVATE( iMuonPoint, iFamily, nFamNodes, FamilyCount, Lambda_Lo, Lambda_Hi ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nES, DnuMax ) &
      !$ACC REDUCTION( +: nNeedSegment )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        IF ( .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
        IF ( .NOT. ( LepProbeFlags(1,iX) .AND. LepProbeScalars(10,iX) /= Zero ) ) CYCLE
        iMuonPoint  = MERGE( iX, 1, nMuonPts > 1 )
        FamilyCount = LepFamilyCount(:,iX)
        Lambda_Lo   = LepLambda(:,1,iX)
        Lambda_Hi   = LepLambda(:,2,iX)
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iES )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iES )
#endif
        DO iES = 1, nES
          dDnu_Seg(iES,iMuonPoint) = Zero
        END DO
        DO iFamily = 1, 2
          nFamNodes = FamilyCount(iFamily)
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iLocal, iES, Dnu_Raw_Lo, Dnu_Raw_Hi )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iLocal, iES, Dnu_Raw_Lo, Dnu_Raw_Hi )
#endif
          DO iLocal = 1, nFamNodes
            iES        = FamilyNode(iLocal,iFamily,iX)
            Dnu_Raw_Lo = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Lo(iFamily)
            Dnu_Raw_Hi = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Hi(iFamily)
            dDnu_Seg(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint) - Dnu_Lo(iES,iMuonPoint)
            IF ( Dnu_Raw_Lo >= Zero .AND. Dnu_Raw_Lo <= DnuMax .AND. Dnu_Raw_Hi >= Zero .AND. Dnu_Raw_Hi <= DnuMax ) &
              dDnu_Seg(iES,iMuonPoint) = NodeDir(iES,iX) * ( Lambda_Hi(iFamily) - Lambda_Lo(iFamily) )
          END DO
        END DO
        nNeedSegment = nNeedSegment + 1
      END DO

      ! --- GPU Kernel L3-b: Parallel O(nE^2) linear & quadratic flavor-current coefficients on [0,1] ---
      IF ( nNeedSegment > 0 ) THEN
        ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$OMP          Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Gain, Loss, LocalLin, LocalQuad ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$ACC          Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Gain, Loss, LocalLin, LocalQuad ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
        DO iPointChiralE2 = 1, nPointChiralE2
          iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
          iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
          iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
          IF ( LepGroupState(iX) /= 1 .OR. .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
          IF ( .NOT. ( LepProbeFlags(1,iX) .AND. LepProbeScalars(10,iX) /= Zero ) ) CYCLE
          iS1 = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
          iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
          iOff1      = ( iS1 - 1 ) * nE_G

          IF ( HasAnyFlavScat(iX) ) THEN
            iS2           = iChiral + 2
            iES_2         = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2         = Dnu_Lo(iES_2,iMuonPoint)
            OneMinusDnu_2 = One - Dnu_2
            dDnu_2        = dDnu_Seg(iES_2,iMuonPoint)
            LocalLin      = Zero
            LocalQuad     = Zero
            DO iE1 = 1, nE_G
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu_Lo(iES_1,iMuonPoint)
              OneMinusDnu_1 = One - Dnu_1
              dDnu_1        = dDnu_Seg(iES_1,iMuonPoint)
              Gain          = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
              Loss          = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
              LocalLin      = LocalLin  + ( -Gain * Dnu_2 * dDnu_1 - Loss * OneMinusDnu_2 * dDnu_1 ) &
                                        + (  Gain * OneMinusDnu_1 * dDnu_2 + Loss * Dnu_1 * dDnu_2 )
              LocalQuad     = LocalQuad + ( Loss - Gain ) * dDnu_1 * dDnu_2
            END DO
            FlavRowSum(iE2,iChiral,1,iMuonPoint) = LocalLin
            FlavRowSum(iE2,iChiral,2,iMuonPoint) = LocalQuad
          END IF

          IF ( Enabled(iProc_IMD,iX) ) THEN
            iS2           = 5 - iChiral
            iES_2         = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2         = Dnu_Lo(iES_2,iMuonPoint)
            OneMinusDnu_2 = One - Dnu_2
            dDnu_2        = dDnu_Seg(iES_2,iMuonPoint)
            LocalLin      = Zero
            LocalQuad     = Zero
            DO iE1 = 1, nE_G
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu_Lo(iES_1,iMuonPoint)
              OneMinusDnu_1 = One - Dnu_1
              dDnu_1        = dDnu_Seg(iES_1,iMuonPoint)
              Gain          = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
              Loss          = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
              LocalLin      = LocalLin  + ( -Gain * OneMinusDnu_2 * dDnu_1 - Loss * Dnu_2 * dDnu_1 ) &
                                        + ( -Gain * OneMinusDnu_1 * dDnu_2 - Loss * Dnu_1 * dDnu_2 )
              LocalQuad     = LocalQuad + ( Gain - Loss ) * dDnu_1 * dDnu_2
            END DO
            FlavRowSum(iE2,iChiral,3,iMuonPoint) = LocalLin
            FlavRowSum(iE2,iChiral,4,iMuonPoint) = LocalQuad
          END IF
        END DO
      END IF

      ! --- GPU Kernel L3-c: Team-parallel quadratic solve, lepton update & Pass-2 EmAb ---
      nGroupFlavorActive = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE &
      !$OMP PRIVATE( iMuonPoint, iChiral, iE2, iFamily, nFamNodes, nBreakpoints, Piece, Error, &
      !$OMP          HasFlav, FoundRoot, GroupTarget, FamilyCount, ChargeParameter, &
      !$OMP          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
      !$OMP          E_Lo, E_Hi, Dir_E, Poly_C0, Poly_C1, Poly_C2, Q_Hi, dE_Seg, RootFrac, E_Root, &
      !$OMP          I_Flav_Lo, I_Flav_Hi, S_Mu_Lo, S_Mu_Hi, dI_Flav_Lin, dI_Flav_Quad, &
      !$OMP          ChargeSign, LocalLin, LocalQuad, ConsSlope2, SrcSlope2, DenomSlope, ConsFrac, &
      !$OMP          EndPoly, EndScale, Lambda_Lo, Lambda_Hi, LambdaSlope, &
      !$OMP          InvSlope, S_Family, SourceCorrection, SFam1, SFam2, SFam3 ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt, DnuMax ) &
      !$OMP REDUCTION( +: nGroupFlavorActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG &
      !$ACC PRIVATE( iMuonPoint, iChiral, iE2, iFamily, nFamNodes, nBreakpoints, Piece, Error, &
      !$ACC          HasFlav, FoundRoot, GroupTarget, FamilyCount, ChargeParameter, &
      !$ACC          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
      !$ACC          E_Lo, E_Hi, Dir_E, Poly_C0, Poly_C1, Poly_C2, Q_Hi, dE_Seg, RootFrac, E_Root, &
      !$ACC          I_Flav_Lo, I_Flav_Hi, S_Mu_Lo, S_Mu_Hi, dI_Flav_Lin, dI_Flav_Quad, &
      !$ACC          ChargeSign, LocalLin, LocalQuad, ConsSlope2, SrcSlope2, DenomSlope, ConsFrac, &
      !$ACC          EndPoly, EndScale, Lambda_Lo, Lambda_Hi, LambdaSlope, &
      !$ACC          InvSlope, S_Family, SourceCorrection, SFam1, SFam2, SFam3 ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt, DnuMax ) &
      !$ACC REDUCTION( +: nGroupFlavorActive )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        iMuonPoint         = MERGE( iX, 1, nMuonPts > 1 )
        FamilyCount        = LepFamilyCount(:,iX)
        ChargeParameter    = LepChargeParam(:,iX)
        HasFlav            = GroupHasFlavor(iGroup,iX)
        MuonDestrStep(2)   = LepMuonWeights(3,iX)
        MuonChange         = LepMuonWeights(4,iX)
        MuonChargeWeight   = LepMuonWeights(5,iX)
        FlavorSourceWeight = LepMuonWeights(7,iX)
        MuonSourceWeight   = LepMuonWeights(8,iX)
        Error              = 0

        IF ( HasFlav ) THEN
          FoundRoot = LepProbeFlags(1,iX)
          Poly_C0   = LepProbeScalars(10,iX)
          IF ( FoundRoot .AND. Poly_C0 /= Zero ) THEN
            dI_Flav_Lin  = Zero
            dI_Flav_Quad = Zero
            IF ( HasAnyFlavScat(iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalLin   = Zero
                LocalQuad  = Zero
                DO iE2 = 1, nE_G
                  LocalLin  = LocalLin  + FlavRowSum(iE2,iChiral,1,iMuonPoint)
                  LocalQuad = LocalQuad + FlavRowSum(iE2,iChiral,2,iMuonPoint)
                END DO
                dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
              END DO
            END IF
            IF ( Enabled(iProc_IMD,iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalLin   = Zero
                LocalQuad  = Zero
                DO iE2 = 1, nE_G
                  LocalLin  = LocalLin  + FlavRowSum(iE2,iChiral,3,iMuonPoint)
                  LocalQuad = LocalQuad + FlavRowSum(iE2,iChiral,4,iMuonPoint)
                END DO
                dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
              END DO
            END IF

            E_Lo      = LepProbeScalars(3,iX)
            E_Hi      = LepProbeScalars(4,iX)
            Dir_E     = LepProbeScalars(8,iX)
            I_Flav_Lo = LepProbeScalars(11,iX)
            I_Flav_Hi = LepProbeScalars(12,iX)
            S_Mu_Lo   = LepProbeScalars(14,iX)
            S_Mu_Hi   = LepProbeScalars(15,iX)
            Lambda_Lo = LepLambda(:,1,iX)
            Lambda_Hi = LepLambda(:,2,iX)
            dE_Seg    = E_Hi - E_Lo

            IF ( MuonDestrStep(2) > Zero ) THEN
              ConsSlope2 = Zero
              SrcSlope2  = Zero
              nFamNodes  = FamilyCount(2)
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iLocal, iES, Dnu_Raw_Lo, Dnu_Raw_Hi ) &
              !$OMP REDUCTION( +: ConsSlope2, SrcSlope2 )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iLocal, iES, Dnu_Raw_Lo, Dnu_Raw_Hi ) &
              !$ACC REDUCTION( +: ConsSlope2, SrcSlope2 )
#endif
              DO iLocal = 1, nFamNodes
                iES        = FamilyNode(iLocal,2,iX)
                Dnu_Raw_Lo = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Lo(2)
                Dnu_Raw_Hi = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Hi(2)
                IF ( MAX( Dnu_Raw_Lo, Dnu_Raw_Hi ) > Zero ) THEN
                  ConsSlope2 = ConsSlope2 + NodeWeight(iES,iX)
                  IF ( MIN( Dnu_Raw_Lo, Dnu_Raw_Hi ) < DnuMax ) THEN
                    SrcSlope2 = SrcSlope2 + dt * Chi(iES,iX) * ( NodeWeight(iES,iX) / dN_dDnu(iES,iX) )
                  END IF
                END IF
              END DO
              DenomSlope = ConsSlope2 + MuonChargeWeight * SrcSlope2
              ConsFrac   = MERGE( ConsSlope2 / DenomSlope, One, DenomSlope > Zero )
              Poly_C0    = Dir_E * ( E_Lo - FlavorSourceWeight * dt * I_Flav_Lo - MuonSourceWeight * ( S_Mu_Lo - MuonChange ) )
              Poly_C1    = Dir_E * ( ( FlavorSourceWeight + MuonSourceWeight * ConsFrac ) * dE_Seg &
                                   - FlavorSourceWeight * dt * dI_Flav_Lin )
              Poly_C2    = -Dir_E * FlavorSourceWeight * dt * dI_Flav_Quad
              Q_Hi       = Dir_E * ( E_Hi - FlavorSourceWeight * dt * I_Flav_Hi - MuonSourceWeight * ( S_Mu_Hi - MuonChange ) )
            ELSE
              Poly_C0 = Dir_E * ( E_Lo - dt * I_Flav_Lo )
              Poly_C1 = Dir_E * ( dE_Seg - dt * dI_Flav_Lin )
              Poly_C2 = -Dir_E * dt * dI_Flav_Quad
              Q_Hi    = Dir_E * ( E_Hi - dt * I_Flav_Hi )
            END IF

            IF ( .NOT. IsFiniteDP( Poly_C0 ) .OR. .NOT. IsFiniteDP( Poly_C1 ) &
                 .OR. .NOT. IsFiniteDP( Poly_C2 ) .OR. .NOT. IsFiniteDP( Q_Hi ) &
                 .OR. Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              CYCLE
            END IF
            IF ( Q_Hi < Zero ) THEN
              FoundRoot = .FALSE.
            ELSE
              IF ( Q_Hi == Zero ) THEN
                RootFrac = One
              ELSE
                CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
                IF ( Error /= 0 ) THEN
                  EndPoly  = ( Poly_C0 + Poly_C1 ) + Poly_C2
                  EndScale = ABS( Poly_C0 ) + ABS( Poly_C1 ) + ABS( Poly_C2 )
                  IF ( EndPoly < Zero .AND. -EndPoly <= QuadraticEndpointRoundoffFactor * EPSILON( One ) * EndScale ) THEN
                    RootFrac = One
                    Error    = 0
                  ELSE
                    LepErr(iX)        = Error
                    LepReason(iX)     = iReason_FlavorInvert
                    LepGroupState(iX) = 0
                    CYCLE
                  END IF
                END IF
              END IF
              E_Root = E_Lo + RootFrac * dE_Seg
              CALL InvertFlavorChargePaths &
                ( FamilyCount, BreakPt(:,:,iX), ChargeVal(:,:,iX), ChargeSlope(:,:,iX), &
                  MuonChargeWeight, E_Root, .TRUE., Lambda_Hi, LambdaSlope, Error )
              IF ( Error /= 0 ) THEN
                LepErr(iX)        = Error
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                CYCLE
              END IF
              ChargeParameter(1:2) = Lambda_Hi
            END IF
          END IF
          IF ( .NOT. FoundRoot ) THEN
            LepErr(iX)        = 2
            LepReason(iX)     = iReason_FlavorInvert
            LepGroupState(iX) = 0
            CYCLE
          END IF
        END IF

        DO iFamily = 1, nTotalFamilies
          nBreakpoints = 2 * FamilyCount(iFamily) + 1
          IF ( FamilyCount(iFamily) == 0 ) CYCLE
          IF ( .NOT. HasFlav .OR. iFamily == 3 ) THEN
            CALL InvertLeptonChargePath &
              ( nBreakpoints, BreakPt(1:nBreakpoints,iFamily,iX), ChargeVal(1:nBreakpoints,iFamily,iX), &
                ChargeSlope(1:nBreakpoints+1,iFamily,iX), Zero, .TRUE., ChargeParameter(iFamily), InvSlope, Piece, Error )
            IF ( Error /= 0 ) THEN
              LepErr(iX)        = Error
              LepReason(iX)     = iReason_LeptonInvert
              LepGroupState(iX) = 0
              EXIT
            END IF
          END IF
          nFamNodes = FamilyCount(iFamily)
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iLocal, iES, Dnu_New )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iLocal, iES, Dnu_New )
#endif
          DO iLocal = 1, nFamNodes
            iES               = FamilyNode(iLocal,iFamily,iX)
            dDnu_Corr(iES,iX) = NodeDir(iES,iX) * ChargeParameter(iFamily)
            Dnu_New           = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New < Zero ) THEN
              dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
              Dnu_New           = Zero
            END IF
            Dnu_Cap(iES,iX)     = MIN( DnuMax, Dnu_New )
            dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_New == Zero )   dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
          END DO
        END DO
        IF ( LepGroupState(iX) /= 1 ) CYCLE

        ! Prepare Pass-2 EmAb family source immediately.
        S_Family         = Zero
        SourceCorrection = Zero
        GroupTarget      = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        IF ( GroupTarget ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iES, iS )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iES, iS )
#endif
          DO iES = 1, nES
            Dnu_0_Coeff(:,iES,iMuonPoint) = Zero
            CoeffCorr(:,iES,iMuonPoint)   = Zero
            iS = ( iES - 1 ) / nE_G + 1
            IF ( SpeciesGroup(iS,iX) == iGroup ) &
              InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
          END DO
          DO iES = 1, nES
            iS = ( iES - 1 ) / nE_G + 1
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily = ( iS + 1 ) / 2
            CALL AccumulateEmissionFamilySource &
              ( nES, iES, iFamily, ChargeSign_ES(iES) * W2_Node(iES,iX), &
                Chi(iES,iX), Dnu_0_Node(iES,iX), Dnu_Cap(iES,iX), dDnu_Eq_Cap(iES,iX), &
                Dnu_0_Coeff(:,:,iMuonPoint), CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
          END DO
        ELSE
          SFam1 = Zero; SFam2 = Zero; SFam3 = Zero
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, Val ) REDUCTION( +: SFam1, SFam2, SFam3 )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, Val ) REDUCTION( +: SFam1, SFam2, SFam3 )
#endif
          DO iES = 1, nES
            iS = ( iES - 1 ) / nE_G + 1
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily            = ( iS + 1 ) / 2
            InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
            Val = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX)
            IF ( iFamily == 1 ) THEN
              SFam1 = SFam1 + Val
            ELSE IF ( iFamily == 2 ) THEN
              SFam2 = SFam2 + Val
            ELSE
              SFam3 = SFam3 + Val
            END IF
          END DO
          S_Family(1) = SFam1
          S_Family(2) = SFam2
          S_Family(3) = SFam3
        END IF
        LepSFamily(:,iX) = S_Family
        LepSrcCorr(:,iX) = SourceCorrection
        IF ( GroupHasFlavor(iGroup,iX) .AND. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
          nGroupFlavorActive = nGroupFlavorActive + 1
        END IF
      END DO

      ! --- GPU Kernel L4-a: Pass-2 parallel O(nE^2) flavor-scattering & IMD row sums ---
      IF ( nGroupFlavorActive > 0 ) THEN
        ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$OMP          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$OMP          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$OMP          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$ACC          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$ACC          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$ACC          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
        DO iPointChiralE2 = 1, nPointChiralE2
          iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
          iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
          iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
          IF ( LepGroupState(iX) /= 1 ) CYCLE
          IF ( .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
          iS1 = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE

          iMuonPoint  = MERGE( iX, 1, nMuonPts > 1 )
          iOff1       = ( iS1 - 1 ) * nE_G
          ChargeSign  = REAL( 3 - 2 * iChiral, DP )
          GroupTarget = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )

          IF ( HasAnyFlavScat(iX) ) THEN
            iS2             = iChiral + 2
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint) * Dnu_2 ) * OneMinusDnu_1 &
                                         + ( -TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint) * Dnu_1 ) * OneMinusDnu_2 )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                        + ( -( Gain * Dnu_0_2 * dDnu_Eq_A ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_A ) ) ) &
                        + ( -( Gain * dDnu_Eq_A * dDnu_Eq_B ) + Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                END IF
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                ELSE
                  RowSum = RowSum + Val
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,1,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,2,iMuonPoint) = RowCorr
          END IF

          IF ( Enabled(iProc_IMD,iX) ) THEN
            iS2             = 5 - iChiral
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( PreserveIMDProd(iX) .AND. .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * OneMinusDnu_1 ) * OneMinusDnu_2 &
                                         + ( -FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * Dnu_1 ) * Dnu_2 )
              END DO
            ELSE IF ( PreserveIMDProd(iX) ) THEN
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                CALL AccumulateFamilySource( Val, RowSum, RowCorr )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                UseSterbenz   = InSterbenz(iES_1,iX) .AND. InSterbenz_2
                IF ( UseSterbenz ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                FactorProd = .FALSE.
                IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                     .AND. ( Dnu_0_Node(iES_1,iX) > Zero ) .AND. ( Dnu_0_2 > Zero ) &
                     .AND. ( OneMinusDnu_0(iES_1,iX) > Zero ) .AND. ( OneMinusDnu_0_2 > Zero ) ) THEN
                  IF ( Loss >= TINY( Loss ) / Dnu_0_Node(iES_1,iX) ) THEN
                    ProdCoeff = Loss * Dnu_0_Node(iES_1,iX)
                    IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1,iX) ) THEN
                      ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1,iX)
                      IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_2 ) THEN
                        ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_2 ) * OneMinusDnu_1 ) * OneMinusDnu_2
                        FactorProd = .TRUE.
                      END IF
                    END IF
                  END IF
                END IF
                IF ( FactorProd ) THEN
                  AbsCurr = ( -Loss * Dnu_1 ) * Dnu_2
                  CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(1,iES_2,iMuonPoint), CoeffCorr(1,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(2,iES_2,iMuonPoint), CoeffCorr(2,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( AbsCurr, RowSum, RowCorr )
                ELSE
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,3,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,4,iMuonPoint) = RowCorr
          END IF
        END DO
      END IF

      ! --- GPU Kernel L4-b: Pass-2 FinalizeFamilySource & accumulate FamilyChargeChange ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iMuonPoint, iChiral, iE2, GroupTarget, ChargeSign, dS_e, dS_m, &
      !$OMP          S_Family, SourceCorrection, MuonDestrStep, MuonChange, MuonSourceWeight, &
      !$OMP          ScaledFlavorWeight, MuonSrcDiff, MuonCorr, dYm_Map ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iMuonPoint, iChiral, iE2, GroupTarget, ChargeSign, dS_e, dS_m, &
      !$ACC          S_Family, SourceCorrection, MuonDestrStep, MuonChange, MuonSourceWeight, &
      !$ACC          ScaledFlavorWeight, MuonSrcDiff, MuonCorr, dYm_Map ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        iMuonPoint         = MERGE( iX, 1, nMuonPts > 1 )
        GroupTarget        = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        S_Family           = LepSFamily(:,iX)
        SourceCorrection   = LepSrcCorr(:,iX)
        MuonDestrStep(1)   = LepMuonWeights(2,iX)
        MuonDestrStep(2)   = LepMuonWeights(3,iX)
        MuonChange         = LepMuonWeights(4,iX)
        MuonSourceWeight   = LepMuonWeights(8,iX)
        ScaledFlavorWeight = LepScaledFlavorW(iX)

        IF ( GroupHasFlavor(iGroup,iX) ) THEN
          IF ( HasAnyFlavScat(iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,1,iMuonPoint)
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                  IF ( FlavRowSum(iE2,iChiral,2,iMuonPoint) /= Zero ) THEN
                    dS_m = ChargeSign * FlavRowSum(iE2,iChiral,2,iMuonPoint)
                    CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                    CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                  END IF
                ELSE
                  S_Family(1) = S_Family(1) + dS_e
                  S_Family(2) = S_Family(2) - dS_e
                END IF
              END DO
            END DO
          END IF
          IF ( Enabled(iProc_IMD,iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,3,iMuonPoint)
                CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                IF ( FlavRowSum(iE2,iChiral,4,iMuonPoint) /= Zero ) THEN
                  dS_m = ChargeSign * FlavRowSum(iE2,iChiral,4,iMuonPoint)
                  CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                END IF
              END DO
            END DO
          END IF
        END IF

        IF ( GroupTarget ) THEN
          CALL FinalizeFamilySource( nES, Dnu_0_Node(:,iX), Dnu_0_Coeff(:,:,iMuonPoint), &
                                     CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
        END IF

        IF ( ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) .AND. LepFamilyCount(2,iX) > 0 ) THEN
          MuonSrcDiff           = dt * S_Family(2) - MuonChange
          MuonCorr              = ScaledFlavorWeight * MuonSrcDiff
          dYm_Map               = MuonChange + MuonCorr
          LepFamilyCharge(1,iX) = LepFamilyCharge(1,iX) + dt * S_Family(1) + MuonSourceWeight * MuonSrcDiff
          LepFamilyCharge(2,iX) = LepFamilyCharge(2,iX) + dYm_Map
          LepFamilyCharge(3,iX) = LepFamilyCharge(3,iX) + dt * S_Family(3)
        ELSE
          LepFamilyCharge(:,iX) = LepFamilyCharge(:,iX) + dt * S_Family
        END IF
      END DO
    END DO ! iGroup = 1, MaxGroups

    ! --- GPU Kernel L5: Team-parallel reaction-free EmAb, momentum balance, G_FP/F_FP/dU_Try ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE &
    !$OMP PRIVATE( iS, iFamily, iES, iComponent, Piece, Error, EvalReason, nNonZero, AnyNonZero, &
    !$OMP          SingleBreakpointNode, SingleFamilyNode, SingleBreakCap, &
    !$OMP          SingleBreak, SingleVal, SingleSlope, SingleActiveSlope, SingleDeparture, &
    !$OMP          MuonDestrStep, FamilyChargeChange, Beta, S_Family, Defect, GroupResNorm, DnuFraction, &
    !$OMP          ChargeParameter, InvSlope, Dnu_New, ConservedMoment, &
    !$OMP          DensChg, DensAfter, Mom1, Mom2, Mom3 ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG &
    !$ACC PRIVATE( iS, iFamily, iES, iComponent, Piece, Error, EvalReason, nNonZero, AnyNonZero, &
    !$ACC          SingleBreakpointNode, SingleFamilyNode, SingleBreakCap, &
    !$ACC          SingleBreak, SingleVal, SingleSlope, SingleActiveSlope, SingleDeparture, &
    !$ACC          MuonDestrStep, FamilyChargeChange, Beta, S_Family, Defect, GroupResNorm, DnuFraction, &
    !$ACC          ChargeParameter, InvSlope, Dnu_New, ConservedMoment, &
    !$ACC          DensChg, DensAfter, Mom1, Mom2, Mom3 ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE
      Error              = LepErr(iX)
      EvalReason         = LepReason(iX)
      MuonDestrStep(1)   = LepMuonWeights(2,iX)
      MuonDestrStep(2)   = LepMuonWeights(3,iX)
      FamilyChargeChange = LepFamilyCharge(:,iX)
      Beta               = V(:,iX)
      AnyNonZero         = .FALSE.

      IF ( Error == 0 ) THEN
        DO iS = 1, nSpecies
          IF ( SpeciesGroup(iS,iX) /= 0 ) CYCLE
          iFamily = ( iS + 1 ) / 2
          IF ( iFamily == 2 .AND. ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) ) THEN
            Error      = 2
            EvalReason = iReason_LeptonInvert
            EXIT
          END IF
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Dnu_Cap(iES,iX) = MIN( DnuMax, Dnu_Map(iES,iX) )
            SingleDeparture = dDnu_Eq_Map(iES,iX)
            IF ( Dnu_Map(iES,iX) >= DnuMax ) SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_Map(iES,iX) == Zero )   SingleDeparture = -Dnu_0_Node(iES,iX)
            S_Family(1) = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            Defect(1)   = ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX) - dt * S_Family(1)
            IF ( Defect(1) == Zero ) THEN
              FamilyChargeChange(iFamily) = FamilyChargeChange(iFamily) + dt * S_Family(1)
              CYCLE
            END IF
            GroupResNorm       = MAX( W2_Node(iES,iX) * ABS( RadRes(1,iES,iX) ), ABS( Defect(1) ) )
            DnuFraction        = MERGE( One, Zero, Dnu_Cap(iES,iX) > Zero )
            NodeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
              * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction
            NodeDir(iES,iX)    = ChargeSign_ES(iES) &
              * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)

            SingleFamilyNode(1) = iES
            CALL BuildLeptonChargePath &
              ( iX, 1, SingleFamilyNode, dt, DnuMax, .FALSE., One, Zero, Zero, SingleActiveSlope, &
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
            dDnu_Corr(iES,iX) = NodeDir(iES,iX) * ChargeParameter(1)
            Dnu_New           = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New < Zero ) THEN
              dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
              Dnu_New           = Zero
            END IF
            SingleDeparture = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New >= DnuMax ) SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_New == Zero )   SingleDeparture = -Dnu_0_Node(iES,iX)
            FamilyChargeChange(iFamily) = FamilyChargeChange(iFamily) &
              - dt * ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
          END DO
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        Mom1      = Zero
        Mom2      = Zero
        Mom3      = Zero
        DensChg   = Zero
        DensAfter = Zero
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iES, iFP0, ConservedCorrection ) &
        !$OMP REDUCTION( +: DensChg, DensAfter, Mom1, Mom2, Mom3 )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iES, iFP0, ConservedCorrection ) &
        !$ACC REDUCTION( +: DensChg, DensAfter, Mom1, Mom2, Mom3 )
#endif
        DO iES = 1, nES
          ConservedCorrection = dNF_dDnu(:,iES,iX) * dDnu_Corr(iES,iX)
          dNF_Map(:,iES,iX)   = dNF_Map(:,iES,iX) + ConservedCorrection
          dF_Map(:,iES,iX)    = dF_Map(:,iES,iX)  + ConservedCorrection(2:4)
          IF ( Dnu_Map(iES,iX) + dDnu_Corr(iES,iX) == Zero ) THEN
            dNF_Map(:,iES,iX) = -NF_In(:,iES,iX)
            dF_Map(:,iES,iX)  = dNF_Map(2:4,iES,iX) - dNF(2:4,iES,iX)
          END IF
          DensChg   = DensChg   + W3_Node(iES,iX) * ( dDnu_Map(iES,iX) + dDnu_Corr(iES,iX) )
          DensAfter = DensAfter + W3_Node(iES,iX) * ( Dnu_Map(iES,iX) + dDnu_Corr(iES,iX) )
          Mom1      = Mom1      + W3_Node(iES,iX) * dF_Map(1,iES,iX)
          Mom2      = Mom2      + W3_Node(iES,iX) * dF_Map(2,iES,iX)
          Mom3      = Mom3      + W3_Node(iES,iX) * dF_Map(3,iES,iX)

          iFP0               = nConservedMoments * ( iES - 1 )
          G_FP(iFP0 + 1, iX) = dNF_Map(1,iES,iX)
          G_FP(iFP0 + 2, iX) = dNF_Map(2,iES,iX)
          G_FP(iFP0 + 3, iX) = dNF_Map(3,iES,iX)
          G_FP(iFP0 + 4, iX) = dNF_Map(4,iES,iX)
        END DO
        ConservedMoment(1) = Mom1
        ConservedMoment(2) = Mom2
        ConservedMoment(3) = Mom3

        G_FP(FamilyOffset+1:MomentumOffset, iX) = FamilyChargeChange(1:2)
        G_FP(MomentumOffset+1:nVar_FP, iX)      = &
          U_FP(MomentumOffset+1:nVar_FP, iX) &
          + ( ConservedMoment + Beta * DensChg - H_Res(5:7,iX) ) / ( One + DensAfter )
        DO iComponent = 1, 3
          IF ( .NOT. ActiveMatter(iComponent + 3, iX) ) &
            G_FP(MomentumOffset + iComponent, iX) = Zero
        END DO
        nNonZero = 0
#if defined(THORNADO_OMP_OL)
        !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: nNonZero )
#elif defined(THORNADO_OACC)
        !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: nNonZero )
#endif
        DO iFP = 1, nVar_FP
          F_FP(iFP,iX)   = G_FP(iFP,iX) - U_FP(iFP,iX)
          dU_Try(iFP,iX) = F_FP(iFP,iX)
          IF ( F_FP(iFP,iX) /= Zero ) nNonZero = nNonZero + 1
        END DO
        AnyNonZero = ( nNonZero > 0 )
      END IF

      WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = EvalReason
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( .NOT. AnyNonZero ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_ZeroAdvance
        PointStatus(iX) = -1
        CYCLE
      END IF
    END DO
#else
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      nES           = nE_G * nSpecies
      Error         = 0
      EvalReason    = iReason_MapFailed
      MuonCap       = Zero
      MuonDestrStep = Zero
      IF ( ActiveMatter(2,iX) ) THEN
        MuonCap = MuonPairCap(iX)
        IF ( Ym(iX) /= Zero .AND. MuM(iX) /= Zero .AND. T(iX) > Zero ) THEN
          MuonDeg = ABS( MuM(iX) ) / ( BoltzmannConstant * T(iX) )
          TanhDeg = TANH( MuonDeg )
          IF ( TanhDeg > Zero ) THEN
            IF ( ABS( Ym(iX) ) < HUGE( One ) * TanhDeg ) MuonCap = ABS( Ym(iX) ) / TanhDeg
          END IF
        END IF
        MuonDestrStep = dt * MuonDestr(:,iX)
      END IF

      IF ( Error == 0 ) THEN
        EvalReason = iReason_LeptonInvert
        E_Break_e       = Zero
        E_Break_m       = Zero
        IF ( MuonCap < Zero .OR. .NOT. IsFiniteDP( MuonCap ) &
             .OR. ANY( MuonDestrStep < Zero ) .OR. .NOT. ALL( IsFiniteDP( MuonDestrStep ) ) &
             .OR. nES_Mod /= nES ) THEN
          Error = 1
        END IF
      END IF

      IF ( Error == 0 ) THEN
        Beta         = V(:,iX)
        MuonChange   = U_FP(FamilyOffset + 2, iX)
        MaxMuonScale = MAX( MuonCap, MuonDestrStep(1), MuonDestrStep(2) )
        IF ( MaxMuonScale > Zero ) THEN
          CapNorm            = MuonCap          / MaxMuonScale
          DestrNorm1         = MuonDestrStep(1) / MaxMuonScale
          DestrNorm2         = MuonDestrStep(2) / MaxMuonScale
          Denom1             = CapNorm + DestrNorm1
          DenomAll           = Denom1  + DestrNorm2
          MuonChargeWeight   = MERGE( CapNorm    / Denom1, One,  Denom1 > Zero )
          MuonMatterWeight   = MERGE( DestrNorm1 / Denom1, Zero, Denom1 > Zero )
          FlavorSourceWeight = Denom1     / DenomAll
          MuonSourceWeight   = DestrNorm2 / DenomAll
          ScaledFlavorWeight = CapNorm    / DenomAll
        ELSE
          MuonChargeWeight   = One
          MuonMatterWeight   = Zero
          FlavorSourceWeight = One
          MuonSourceWeight   = Zero
          ScaledFlavorWeight = One
        END IF
        dDnu_Corr(:,iX) = Zero
        FamilyChargeChange           = Zero

        ! 1. Coupled species groups
        DO iGroup = 1, nGroups(iX)
          FamilyCount = 0
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS      = GroupSpecies(iLocal, iGroup, iX)
            iFamily = ( iS + 1 ) / 2
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              FamilyCount(iFamily)                                 = FamilyCount(iFamily) + 1
              FamilyNode(FamilyCount(iFamily),iFamily,iX) = iES
              Dnu_Cap(iES,iX)                              = MIN( DnuMax, Dnu_Map(iES,iX) )
              dDnu_Eq_Cap(iES,iX)                        = dDnu_Eq_Map(iES,iX)
              IF ( Dnu_Map(iES,iX) >= DnuMax )  dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
              IF ( Dnu_Map(iES,iX) == Zero ) dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
            END DO
          END DO

          IF ( ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) .AND. FamilyCount(2) > 0 ) THEN
            IF ( FamilyCount(2) /= 2 * nE_G ) THEN
              Error      = 2
              EvalReason = iReason_LeptonInvert
              EXIT
            END IF
          END IF

          DO iPass = 1, 2
            ! Sum EmAb and shared-flavor family sources for iGroup using point scratch.
            S_Family          = Zero
            SourceCorrection = Zero
            GroupTarget      = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
            IF ( GroupTarget ) THEN
              Dnu_0_Coeff(:,:,iX)     = Zero
              CoeffCorr(:,:,iX) = Zero
            END IF

            DO iES = 1, nES
              iS = ( iES - 1 ) / nE_G + 1
              IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
              iFamily = ( iS + 1 ) / 2
              InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
              IF ( GroupTarget ) THEN
                CALL AccumulateEmissionFamilySource &
                  ( nES, iES, iFamily, ChargeSign_ES(iES) * W2_Node(iES,iX), &
                    Chi(iES,iX), Dnu_0_Node(iES,iX), Dnu_Cap(iES,iX), dDnu_Eq_Cap(iES,iX), &
                    Dnu_0_Coeff(:,:,iX), CoeffCorr(:,:,iX), S_Family, SourceCorrection )
              ELSE
                S_Family(iFamily) = S_Family(iFamily) - ChargeSign_ES(iES) * W2_Node(iES,iX) &
                  * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX)
              END IF
            END DO

            IF ( GroupHasFlavor(iGroup,iX) ) THEN
              IF ( HasAnyFlavScat(iX) ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                  iS2        = iChiral + 2
                  iOff1      = (iS1 - 1) * nE_G
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  DO iE2 = 1, nE_G
                    iES_2           = (iS2 - 1) * nE_G + iE2
                    Dnu_2           = Dnu_Cap(iES_2,iX)
                    OneMinusDnu_2   = One - Dnu_2
                    Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                    OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                    dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
                    InSterbenz_2    = InSterbenz(iES_2,iX)
                    RowSum          = Zero
                    RowCorr         = Zero
                    IF ( .NOT. InSterbenz_2 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                      !$OMP SIMD PRIVATE(iES_1,Dnu_1,OneMinusDnu_1) REDUCTION(+:RowSum)
#endif
                      DO iE1 = 1, nE_G
                        iES_1         = iOff1 + iE1
                        Dnu_1         = Dnu_Cap(iES_1,iX)
                        OneMinusDnu_1 = One - Dnu_1
                        RowSum        = RowSum + ( ( TotalFlavScatGain(iE1,iE2,iChiral,iX) * Dnu_2 ) * OneMinusDnu_1 &
                                                 + ( -TotalFlavScatLoss(iE1,iE2,iChiral,iX) * Dnu_1 ) * OneMinusDnu_2 )
                      END DO
                    ELSE
                      DO iE1 = 1, nE_G
                        Gain = TotalFlavScatGain(iE1,iE2,iChiral,iX)
                        Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iX)
                        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                        iES_1         = iOff1 + iE1
                        Dnu_1         = Dnu_Cap(iES_1,iX)
                        OneMinusDnu_1 = One - Dnu_1
                        IF ( InSterbenz(iES_1,iX) ) THEN
                          dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                          Val = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                                + ( -( Gain * Dnu_0_2 * dDnu_Eq_A ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_A ) ) ) &
                                + ( -( Gain * dDnu_Eq_A * dDnu_Eq_B ) + Loss * dDnu_Eq_A * dDnu_Eq_B )
                        ELSE
                          Val = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                        END IF
                        IF ( GroupTarget ) THEN
                          CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                        ELSE
                          RowSum = RowSum + Val
                        END IF
                      END DO
                    END IF
                    Dnu_Work(iE2,iX)  = RowSum
                    dDnu_Work(iE2,iX) = RowCorr
                  END DO

                  DO iE2 = 1, nE_G
                    dS_e = ChargeSign * Dnu_Work(iE2,iX)
                    IF ( GroupTarget ) THEN
                      CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                      CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                      IF ( dDnu_Work(iE2,iX) /= Zero ) THEN
                        dS_m = ChargeSign * dDnu_Work(iE2,iX)
                        CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                        CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                      END IF
                    ELSE
                      S_Family(1) = S_Family(1) + dS_e
                      S_Family(2) = S_Family(2) - dS_e
                    END IF
                  END DO
                END DO
              END IF
              IF ( Enabled(iProc_IMD,iX) ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                  iS2        = 5 - iChiral
                  iOff1      = (iS1 - 1) * nE_G
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  DO iE2 = 1, nE_G
                    iES_2           = (iS2 - 1) * nE_G + iE2
                    Dnu_2           = Dnu_Cap(iES_2,iX)
                    OneMinusDnu_2   = One - Dnu_2
                    Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                    OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                    dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
                    InSterbenz_2    = InSterbenz(iES_2,iX)
                    RowSum          = Zero
                    RowCorr         = Zero
                    IF ( PreserveIMDProd(iX) .AND. .NOT. InSterbenz_2 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
                      !$OMP SIMD PRIVATE(iES_1,Dnu_1,OneMinusDnu_1) REDUCTION(+:RowSum)
#endif
                      DO iE1 = 1, nE_G
                        iES_1         = iOff1 + iE1
                        Dnu_1         = Dnu_Cap(iES_1,iX)
                        OneMinusDnu_1 = One - Dnu_1
                        RowSum        = RowSum + ( ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX) * OneMinusDnu_1 ) * OneMinusDnu_2 &
                                                 + ( -FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX) * Dnu_1 ) * Dnu_2 )
                      END DO
                    ELSE IF ( PreserveIMDProd(iX) ) THEN
                      DO iE1 = 1, nE_G
                        Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                        Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                        iES_1         = iOff1 + iE1
                        Dnu_1         = Dnu_Cap(iES_1,iX)
                        OneMinusDnu_1 = One - Dnu_1
                        IF ( InSterbenz(iES_1,iX) ) THEN
                          dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                          Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                                + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                                    - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                                + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                        ELSE
                          Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                        END IF
                        CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                      END DO
                    ELSE
                      DO iE1 = 1, nE_G
                        Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                        Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                        iES_1         = iOff1 + iE1
                        Dnu_1         = Dnu_Cap(iES_1,iX)
                        OneMinusDnu_1 = One - Dnu_1
                        UseSterbenz   = InSterbenz(iES_1,iX) .AND. InSterbenz_2
                        IF ( UseSterbenz ) THEN
                          dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                          Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                                + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                                    - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                                + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                        ELSE
                          Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                        END IF
                        FactorProd = .FALSE.
                        IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                             .AND. ( Dnu_0_Node(iES_1,iX) > Zero ) .AND. ( Dnu_0_2 > Zero ) &
                             .AND. ( OneMinusDnu_0(iES_1,iX) > Zero ) .AND. ( OneMinusDnu_0_2 > Zero ) ) THEN
                          IF ( Loss >= TINY( Loss ) / Dnu_0_Node(iES_1,iX) ) THEN
                            ProdCoeff = Loss * Dnu_0_Node(iES_1,iX)
                            IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1,iX) ) THEN
                              ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1,iX)
                              IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_2 ) THEN
                                ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_2 ) * OneMinusDnu_1 ) * OneMinusDnu_2
                                FactorProd = .TRUE.
                              END IF
                            END IF
                          END IF
                        END IF
                        IF ( FactorProd ) THEN
                          AbsCurr = ( -Loss * Dnu_1 ) * Dnu_2
                          CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, &
                            Dnu_0_Coeff(1,iES_2,iX), CoeffCorr(1,iES_2,iX) )
                          CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, &
                            Dnu_0_Coeff(2,iES_2,iX), CoeffCorr(2,iES_2,iX) )
                          CALL AccumulateFamilySource( AbsCurr, RowSum, RowCorr )
                        ELSE
                          CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                        END IF
                      END DO
                    END IF
                    Dnu_Work(iE2,iX)  = RowSum
                    dDnu_Work(iE2,iX) = RowCorr
                  END DO

                  DO iE2 = 1, nE_G
                    dS_e = ChargeSign * Dnu_Work(iE2,iX)
                    CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                    CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                    IF ( dDnu_Work(iE2,iX) /= Zero ) THEN
                      dS_m = ChargeSign * dDnu_Work(iE2,iX)
                      CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                      CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                    END IF
                  END DO
                END DO
              END IF
            END IF

            IF ( GroupTarget ) THEN
              CALL FinalizeFamilySource( nES, Dnu_0_Node(:,iX), Dnu_0_Coeff(:,:,iX), &
                                         CoeffCorr(:,:,iX), S_Family, SourceCorrection )
            END IF

            IF ( iPass == 2 ) THEN
              IF ( ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) .AND. FamilyCount(2) > 0 ) THEN
                MuonSrcDiff           = dt * S_Family(2) - MuonChange
                MuonCorr              = ScaledFlavorWeight * MuonSrcDiff
                dYm_Map           = MuonChange + MuonCorr
                FamilyChargeChange(1) = FamilyChargeChange(1) + dt * S_Family(1) + MuonSourceWeight * MuonSrcDiff
                FamilyChargeChange(2) = FamilyChargeChange(2) + dYm_Map
                FamilyChargeChange(3) = FamilyChargeChange(3) + dt * S_Family(3)
              ELSE
                FamilyChargeChange = FamilyChargeChange + dt * S_Family
              END IF
              EXIT
            END IF

            Defect     = -dt * S_Family
            GroupResNorm     = Zero
            GroupDnuSum = Zero
            DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
              iS      = GroupSpecies(iLocal, iGroup, iX)
              iFamily = ( iS + 1 ) / 2
              DO iES = (iS - 1) * nE_G + 1, iS * nE_G
                Defect(iFamily) = Defect(iFamily) &
                  + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX)
                GroupResNorm     = GroupResNorm     + W2_Node(iES,iX) * ABS( RadRes(1,iES,iX) )
                GroupDnuSum = GroupDnuSum + W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX)
              END DO
            END DO

            IF ( ALL( Defect == Zero ) .AND. .NOT. ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) ) THEN
              FamilyChargeChange = FamilyChargeChange + dt * S_Family
              EXIT
            END IF

            GroupResNorm = MAX( GroupResNorm, MAXVAL( ABS( Defect ) ) )
            DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
              iS = GroupSpecies(iLocal, iGroup, iX)
              DO iES = (iS - 1) * nE_G + 1, iS * nE_G
                DnuFraction = Zero
                IF ( GroupDnuSum > Zero ) THEN
                  DnuFraction = W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX) / GroupDnuSum
                END IF
                NodeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
                  * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction
                NodeDir(iES,iX) = ChargeSign_ES(iES) &
                  * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)
              END DO
            END DO

            DO iFamily = 1, nTotalFamilies
              iLocal = FamilyCount(iFamily)
              IF ( iLocal == 0 ) CYCLE
              UseMatResp = ( iFamily == 2 .AND. MuonDestrStep(1) > Zero )
              CALL BuildLeptonChargePath &
                ( iX, iLocal, FamilyNode(1:iLocal,iFamily,iX), dt, DnuMax, &
                  UseMatResp, MuonChargeWeight, MuonMatterWeight, MuonChange, dDnu_Work(1:iLocal,iX), &
                  BreakPt(1:2*iLocal+1,iFamily,iX), ChargeVal(1:2*iLocal+1,iFamily,iX), &
                  ChargeSlope(1:2*iLocal+2,iFamily,iX), BreakNode(1:2*iLocal+1,iFamily,iX), &
                  BreakAtCap(1:2*iLocal+1,iFamily,iX), Error )
              IF ( Error /= 0 ) THEN
                EvalReason = iReason_LeptonInvert
                EXIT
              END IF
            END DO
            IF ( Error /= 0 ) EXIT

            HasFlav        = GroupHasFlavor(iGroup,iX)
            FlavorBound    = Zero
            FlavorOverflow = .FALSE.
            IF ( HasFlav .AND. .NOT. ( MuonDestrStep(2) > Zero ) ) THEN
              BndScale = MERGE( HUGE( One ) / dt, HUGE( One ), dt > One )
              DO iFlavor = 1, nFlavProcesses
                IF ( .NOT. Enabled(FlavorProcessIDOf(iFlavor),iX) .OR. FlavorOverflow ) CYCLE
                DO iChiral = 1, 2
                  IF ( SpeciesGroup(iChiral,iX) /= iGroup .OR. FlavorOverflow ) CYCLE
                  FlavorBoundLoc = Zero
                  DO iE2 = 1, nE_G
                    DO iE1 = 1, nE_G
                      BndTerm = MAX( FlavorGain(iE1,iE2,iChiral,iFlavor,iX), &
                                     FlavorLoss(iE1,iE2,iChiral,iFlavor,iX) )
                      IF ( BndTerm == Zero ) CYCLE
                      IF ( BndTerm > BndScale ) THEN
                        FlavorOverflow = .TRUE.
                      ELSE
                        FlavorBoundLoc = FlavorBoundLoc + dt * BndTerm
                      END IF
                    END DO
                  END DO
                  IF ( FlavorOverflow .OR. .NOT. IsFiniteDP( FlavorBoundLoc ) ) THEN
                    FlavorBound    = HUGE( One )
                    FlavorOverflow = .TRUE.
                  ELSE IF ( FlavorBoundLoc > HUGE( One ) - FlavorBound ) THEN
                    FlavorBound    = HUGE( One )
                    FlavorOverflow = .TRUE.
                  ELSE
                    FlavorBound = FlavorBound + FlavorBoundLoc
                  END IF
                END DO
              END DO
            END IF

            ChargeParameter = Zero
            IF ( HasFlav ) THEN
              EvalReason = iReason_FlavorInvert
              E_Min = MERGE( -HUGE( One ), -FlavorBound, MuonDestrStep(2) > Zero )
              E_Max = MERGE(  HUGE( One ),  FlavorBound, MuonDestrStep(2) > Zero )
              IF ( .NOT. IsFiniteDP( E_Min ) .OR. .NOT. IsFiniteDP( E_Max ) ) THEN
                Error = 2
                EXIT
              END IF

              DO iFamily = 1, 2
                nBreakpoints = 2 * FamilyCount(iFamily) + 1
                IF ( FamilyCount(iFamily) == 0 ) THEN
                  Error = 2
                  EXIT
                END IF
                IF ( ChargeSlope(1,iFamily,iX) == Zero ) THEN
                  IF ( iFamily == 1 ) THEN
                    E_Min = MAX( E_Min, ChargeVal(1,iFamily,iX) )
                  ELSE IF ( MuonChargeWeight > Zero ) THEN
                    RawExch = -ChargeVal(1,iFamily,iX)
                    IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                      MappedExch = SIGN( HUGE( One ), RawExch )
                    ELSE
                      MappedExch = RawExch / MuonChargeWeight
                    END IF
                    E_Max = MIN( E_Max, MappedExch )
                  ELSE IF ( ChargeVal(1,iFamily,iX) > Zero ) THEN
                    Error = 2
                    EXIT
                  END IF
                END IF
                IF ( ChargeSlope(nBreakpoints+1,iFamily,iX) == Zero ) THEN
                  IF ( iFamily == 1 ) THEN
                    E_Max = MIN( E_Max, ChargeVal(nBreakpoints,iFamily,iX) )
                  ELSE IF ( MuonChargeWeight > Zero ) THEN
                    RawExch = -ChargeVal(nBreakpoints,iFamily,iX)
                    IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                      MappedExch = SIGN( HUGE( One ), RawExch )
                    ELSE
                      MappedExch = RawExch / MuonChargeWeight
                    END IF
                    E_Min = MAX( E_Min, MappedExch )
                  ELSE IF ( ChargeVal(nBreakpoints,iFamily,iX) < Zero ) THEN
                    Error = 2
                    EXIT
                  END IF
                END IF
              END DO
              IF ( Error /= 0 ) EXIT
              IF ( E_Min > E_Max ) THEN
                Error = 2
                EXIT
              END IF

              ! Single-call-site state machine evaluating flavor charge paths, Dnu, and
              ! flavor current across probe stages 0..6 (with stage 6 expanding along a semi-infinite ray).
              E_Lo         = MAX( E_Min, MIN( Zero, E_Max ) )
              ProbeStage      = 0
              E_Try       = E_Lo
              ProbeRightLimit = .TRUE.
              WriteToRef      = .TRUE.
              SkipDnuCur      = .FALSE.
              FoundRoot       = .FALSE.
              Poly_C0          = Zero
              Dir_E         = One
              iE_Lo           = 1
              iE_Hi           = 2
              nBreakAll        = 0
              nBreakFin         = 0

              DO
                CALL InvertFlavorChargePaths &
                  ( FamilyCount, BreakPt(:,:,iX), ChargeVal(:,:,iX), ChargeSlope(:,:,iX), &
                    MuonChargeWeight, E_Try, ProbeRightLimit, Lambda_Try, LambdaSlope, Error )
                IF ( Error /= 0 ) EXIT

                IF ( .NOT. SkipDnuCur ) THEN
                  ! Evaluate flavor Dnu and optional muon source at Lambda_Try.
                  S_Mu_Try            = Zero
                  Dnu_Hi(:,iX)  = Zero
                  DO iFamily = 1, 2
                    DO iLocal = 1, FamilyCount(iFamily)
                      iES                   = FamilyNode(iLocal, iFamily, iX)
                      Dnu_Raw_Node          = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                      Dnu_Hi(iES,iX) = MIN( DnuMax, MAX( Zero, Dnu_Raw_Node ) )
                      IF ( MuonDestrStep(2) > Zero .AND. iFamily == 2 ) THEN
                        LocalDeparture = Dnu_Hi(iES,iX) - Dnu_0_Node(iES,iX)
                        IF ( Dnu_Raw_Node > Zero .AND. Dnu_Raw_Node < DnuMax ) LocalDeparture = &
                          dDnu_Eq_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                        S_Mu_Try = S_Mu_Try &
                          - ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * LocalDeparture
                      END IF
                    END DO
                  END DO
                  IF ( MuonDestrStep(2) > Zero ) S_Mu_Try = dt * S_Mu_Try
                  IF ( WriteToRef ) Dnu_Lo(:,iX) = Dnu_Hi(:,iX)

                  ! Evaluate shared electron-muon flavor current at Dnu_Hi(:,iX).
                  I_Flav_Try = Zero
                  DO iES = 1, MIN( 4 * nE_G, nES )
                    iFamily = ( (iES - 1) / nE_G + 2 ) / 2
                    Dnu_Raw = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                    IF ( Dnu_Raw > Zero .AND. Dnu_Raw < DnuMax ) THEN
                      dDnu_Eq_Flav(iES,iX) = dDnu_Eq_Map(iES,iX) &
                        + NodeDir(iES,iX) * Lambda_Try(iFamily)
                    ELSE
                      dDnu_Eq_Flav(iES,iX) = Dnu_Hi(iES,iX) - Dnu_0_Node(iES,iX)
                    END IF
                    OneMinusDnu_Flav(iES,iX) = One - Dnu_Hi(iES,iX)
                    InSterbenz(iES,iX)       = InSterbenzInterval( Dnu_Hi(iES,iX), Dnu_0_Node(iES,iX) )
                  END DO

                  IF ( HasAnyFlavScat(iX) ) THEN
                    DO iChiral = 1, 2
                      iS1 = iChiral
                      IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                      iS2        = iChiral + 2
                      iOff1      = (iS1 - 1) * nE_G
                      ChargeSign = REAL( 3 - 2 * iChiral, DP )
                      LocalSum   = Zero
                      DO iE2 = 1, nE_G
                        DO iE1 = 1, nE_G
                          Gain = TotalFlavScatGain(iE1,iE2,iChiral,iX)
                          Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iX)
                          IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                          iES_2         = (iS2 - 1) * nE_G + iE2
                          Dnu_2         = Dnu_Hi(iES_2,iX)
                          OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iX)
                          iES_1         = iOff1 + iE1
                          IF ( InSterbenz(iES_2,iX) .AND. InSterbenz(iES_1,iX) ) THEN
                            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                            dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iX)
                            dDnu_Eq_1       = dDnu_Eq_Flav(iES_1,iX)
                            LocalSum = LocalSum + ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B &
                                                    + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                                                  + ( -( Gain * Dnu_0_2 * dDnu_Eq_1 ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_1 ) ) ) &
                                                  + ( -( Gain * dDnu_Eq_1 * dDnu_Eq_B ) + Loss * dDnu_Eq_1 * dDnu_Eq_B )
                          ELSE
                            LocalSum = LocalSum + ( Gain * Dnu_2 ) * OneMinusDnu_Flav(iES_1,iX) &
                                                + ( -Loss * Dnu_Hi(iES_1,iX) ) * OneMinusDnu_2
                          END IF
                        END DO
                      END DO
                      I_Flav_Try = I_Flav_Try + ChargeSign * LocalSum
                    END DO
                  END IF
                  IF ( Enabled(iProc_IMD,iX) ) THEN
                    DO iChiral = 1, 2
                      iS1 = iChiral
                      IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                      iS2        = 5 - iChiral
                      iOff1      = (iS1 - 1) * nE_G
                      ChargeSign = REAL( 3 - 2 * iChiral, DP )
                      LocalSum   = Zero
                      DO iE2 = 1, nE_G
                        DO iE1 = 1, nE_G
                          Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                          Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                          IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                          iES_2         = (iS2 - 1) * nE_G + iE2
                          Dnu_2         = Dnu_Hi(iES_2,iX)
                          OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iX)
                          iES_1         = iOff1 + iE1
                          IF ( InSterbenz(iES_2,iX) .AND. InSterbenz(iES_1,iX) ) THEN
                            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                            dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iX)
                            dDnu_Eq_1       = dDnu_Eq_Flav(iES_1,iX)
                            LocalSum = LocalSum + ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                                                  + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                                                      - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                                                  + ( Gain * dDnu_Eq_1 * dDnu_Eq_B - Loss * dDnu_Eq_1 * dDnu_Eq_B )
                          ELSE
                            LocalSum = LocalSum + ( Gain * OneMinusDnu_Flav(iES_1,iX) ) * OneMinusDnu_2 &
                                                + ( -Loss * Dnu_Hi(iES_1,iX) ) * Dnu_2
                          END IF
                        END DO
                      END DO
                      I_Flav_Try = I_Flav_Try + ChargeSign * LocalSum
                    END DO
                  END IF
                END IF

                IF ( ProbeStage == 0 ) THEN
                  Lambda_Lo  = Lambda_Try
                  I_Flav_Lo     = I_Flav_Try
                  S_Mu_Lo = S_Mu_Try
                  IF ( MuonDestrStep(2) > Zero ) THEN
                    Poly_C0 = E_Lo - FlavorSourceWeight * dt * I_Flav_Lo - MuonSourceWeight * ( S_Mu_Lo - MuonChange )
                  ELSE
                    Poly_C0 = E_Lo - dt * I_Flav_Lo
                  END IF
                  FoundRoot = ( Poly_C0 == Zero )
                  IF ( FoundRoot ) THEN
                    ChargeParameter(1:2) = Lambda_Try
                    EXIT
                  END IF
                  Dir_E = MERGE( -One, One, Poly_C0 > Zero )
                  E_End = MERGE( E_Min, E_Max, Dir_E < Zero )
                  nBreak_e     = 2 * FamilyCount(1) + 1
                  nBreak_m     = 2 * FamilyCount(2) + 1
                  IF ( Dir_E > Zero ) THEN
                    iBreak_e = 1
                    Step_e = 1
                    iBreak_m = nBreak_m
                    Step_m = -1
                  ELSE
                    iBreak_e = nBreak_e
                    Step_e = -1
                    iBreak_m = 1
                    Step_m = 1
                  END IF

                  ! Merge the two monotone family breakpoint lists in O(nE_G) strictly inside (E_Lo, E_End).
                  nBreakAll                         = 1
                  FlavBreakPt(1,iX) = E_Lo
                  DO
                    HasBreak_e = .FALSE.
                    DO WHILE ( iBreak_e >= 1 .AND. iBreak_e <= nBreak_e )
                      E_Break_e = ChargeVal(iBreak_e,1,iX)
                      IF ( Dir_E > Zero ) THEN
                        IF ( E_Break_e <= E_Lo ) THEN
                          iBreak_e = iBreak_e + Step_e
                        ELSE IF ( E_Break_e < E_End ) THEN
                          HasBreak_e = .TRUE.
                          EXIT
                        ELSE
                          iBreak_e = nBreak_e + 1
                        END IF
                      ELSE
                        IF ( E_Break_e >= E_Lo ) THEN
                          iBreak_e = iBreak_e + Step_e
                        ELSE IF ( E_Break_e > E_End ) THEN
                          HasBreak_e = .TRUE.
                          EXIT
                        ELSE
                          iBreak_e = 0
                        END IF
                      END IF
                    END DO

                    HasBreak_m = .FALSE.
                    IF ( MuonChargeWeight > Zero ) THEN
                      DO WHILE ( iBreak_m >= 1 .AND. iBreak_m <= nBreak_m )
                        RawExch = -ChargeVal(iBreak_m,2,iX)
                        IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                          E_Break_m = SIGN( HUGE( One ), RawExch )
                        ELSE
                          E_Break_m = RawExch / MuonChargeWeight
                        END IF
                        IF ( Dir_E > Zero ) THEN
                          IF ( E_Break_m <= E_Lo ) THEN
                            iBreak_m = iBreak_m + Step_m
                          ELSE IF ( E_Break_m < E_End ) THEN
                            HasBreak_m = .TRUE.
                            EXIT
                          ELSE
                            iBreak_m = 0
                          END IF
                        ELSE
                          IF ( E_Break_m >= E_Lo ) THEN
                            iBreak_m = iBreak_m + Step_m
                          ELSE IF ( E_Break_m > E_End ) THEN
                            HasBreak_m = .TRUE.
                            EXIT
                          ELSE
                            iBreak_m = nBreak_m + 1
                          END IF
                        END IF
                      END DO
                    END IF

                    IF ( .NOT. HasBreak_e .AND. .NOT. HasBreak_m ) EXIT
                    IF ( HasBreak_e .AND. HasBreak_m ) THEN
                      PickElec = MERGE( E_Break_e <= E_Break_m, E_Break_e >= E_Break_m, Dir_E > Zero )
                    ELSE
                      PickElec = HasBreak_e
                    END IF
                    IF ( PickElec ) THEN
                      BreakpointExchange = E_Break_e
                      iBreak_e = iBreak_e + Step_e
                    ELSE
                      BreakpointExchange = E_Break_m
                      iBreak_m = iBreak_m + Step_m
                    END IF
                    IF ( ( Dir_E > Zero .AND. BreakpointExchange > FlavBreakPt(nBreakAll,iX) ) &
                         .OR. ( Dir_E < Zero .AND. BreakpointExchange < FlavBreakPt(nBreakAll,iX) ) ) THEN
                      nBreakAll                                = nBreakAll + 1
                      FlavBreakPt(nBreakAll,iX) = BreakpointExchange
                    END IF
                  END DO
                  IF ( ( Dir_E > Zero .AND. E_End > FlavBreakPt(nBreakAll,iX) ) &
                       .OR. ( Dir_E < Zero .AND. E_End < FlavBreakPt(nBreakAll,iX) ) ) THEN
                    nBreakAll                                = nBreakAll + 1
                    FlavBreakPt(nBreakAll,iX) = E_End
                  END IF

                  IF ( nBreakAll < 2 ) THEN
                    Error = 2
                    EXIT
                  END IF

                  IF ( nBreakAll == 2 .AND. ABS( FlavBreakPt(2,iX) ) == HUGE( One ) ) THEN
                    ! Root lies on the semi-infinite affine ray beyond E_Lo; expand geometrically
                    ! to find a finite bracket without evaluating InvertFlavorChargePaths at +-HUGE(One).
                    nBreakFin       = 1
                    E_Last          = FlavBreakPt(1,iX)
                    RayStep         = MAX( One, ABS( E_Last ), ABS( Poly_C0 ) )
                    E_Try           = E_Last + Dir_E * RayStep
                    IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                      Error = 2
                      EXIT
                    END IF
                    ProbeStage      = 6
                    ProbeRightLimit = ( Dir_E > Zero )
                    WriteToRef      = .FALSE.
                    SkipDnuCur      = .FALSE.
                  ELSE
                    iE_Lo           = 1
                    iE_Hi           = 2
                    ProbeStage      = 1
                    E_Try           = FlavBreakPt(2,iX)
                    ProbeRightLimit = ( Dir_E > Zero )
                    WriteToRef      = .FALSE.
                    SkipDnuCur      = .FALSE.
                  END IF
                ELSE IF ( ProbeStage == 1 ) THEN
                  Lambda_Hi      = Lambda_Try
                  I_Flav_Hi     = I_Flav_Try
                  S_Mu_Hi = S_Mu_Try
                  IF ( MuonDestrStep(2) > Zero ) THEN
                    Q_Try = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                                  - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
                  ELSE
                    Q_Try = Dir_E * ( E_Try - dt * I_Flav_Try )
                  END IF
                  IF ( .NOT. IsFiniteDP( Q_Try ) ) THEN
                    Error = 2
                    EXIT
                  END IF
                  Q_Hi = Q_Try
                  IF ( Q_Hi >= Zero ) THEN
                    FoundRoot       = .TRUE.
                    ProbeStage      = 4
                    E_Try       = FlavBreakPt(1,iX)
                    ProbeRightLimit = ( Dir_E > Zero )
                    WriteToRef      = .TRUE.
                    SkipDnuCur      = .TRUE.
                  ELSE IF ( nBreakAll == 2 ) THEN
                    FoundRoot = .FALSE.
                    EXIT
                  ELSE
                    nBreakFin = nBreakAll
                    IF ( ABS( FlavBreakPt(nBreakAll,iX) ) == HUGE( One ) .AND. nBreakAll >= 3 ) &
                      nBreakFin = nBreakAll - 1
                    IF ( nBreakFin > 2 ) THEN
                      ProbeStage      = 2
                      E_Try       = FlavBreakPt(nBreakFin,iX)
                      ProbeRightLimit = ( Dir_E > Zero )
                      WriteToRef      = .FALSE.
                      SkipDnuCur      = .FALSE.
                    ELSE IF ( nBreakFin < nBreakAll ) THEN
                      ! Root lies on the semi-infinite ray beyond FlavBreakPt(nBreakFin,iX).
                      E_Last          = FlavBreakPt(nBreakFin,iX)
                      RayStep         = MAX( One, ABS( E_Last ), -Q_Hi )
                      E_Try           = E_Last + Dir_E * RayStep
                      IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                        Error = 2
                        EXIT
                      END IF
                      ProbeStage      = 6
                      ProbeRightLimit = ( Dir_E > Zero )
                      WriteToRef      = .FALSE.
                      SkipDnuCur      = .FALSE.
                    ELSE
                      FoundRoot = .FALSE.
                      EXIT
                    END IF
                  END IF
                ELSE IF ( ProbeStage == 2 ) THEN
                  IF ( MuonDestrStep(2) > Zero ) THEN
                    Q_Mid = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                                - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
                  ELSE
                    Q_Mid = Dir_E * ( E_Try - dt * I_Flav_Try )
                  END IF
                  IF ( .NOT. IsFiniteDP( Q_Mid ) ) THEN
                    Error = 2
                    EXIT
                  END IF
                  IF ( Q_Mid >= Zero ) THEN
                    iE_Lo = 2
                    iE_Hi = nBreakFin
                    IF ( iE_Hi - iE_Lo > 1 ) THEN
                      iMid            = ( iE_Lo + iE_Hi ) / 2
                      ProbeStage      = 3
                      E_Try       = FlavBreakPt(iMid,iX)
                      ProbeRightLimit = ( Dir_E > Zero )
                      WriteToRef      = .FALSE.
                      SkipDnuCur      = .FALSE.
                    ELSE
                      FoundRoot       = .TRUE.
                      ProbeStage      = 4
                      E_Try       = FlavBreakPt(iE_Lo,iX)
                      ProbeRightLimit = ( Dir_E > Zero )
                      WriteToRef      = .TRUE.
                      SkipDnuCur      = .FALSE.
                    END IF
                  ELSE IF ( nBreakFin < nBreakAll ) THEN
                    ! Root lies on the semi-infinite ray beyond FlavBreakPt(nBreakFin,iX).
                    E_Last          = FlavBreakPt(nBreakFin,iX)
                    RayStep         = MAX( One, ABS( E_Last ), -Q_Mid )
                    E_Try           = E_Last + Dir_E * RayStep
                    IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                      Error = 2
                      EXIT
                    END IF
                    ProbeStage      = 6
                    ProbeRightLimit = ( Dir_E > Zero )
                    WriteToRef      = .FALSE.
                    SkipDnuCur      = .FALSE.
                  ELSE
                    FoundRoot = .FALSE.
                    EXIT
                  END IF
                ELSE IF ( ProbeStage == 6 ) THEN
                  IF ( MuonDestrStep(2) > Zero ) THEN
                    Q_Try = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                                  - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
                  ELSE
                    Q_Try = Dir_E * ( E_Try - dt * I_Flav_Try )
                  END IF
                  IF ( .NOT. IsFiniteDP( Q_Try ) ) THEN
                    Error = 2
                    EXIT
                  END IF
                  IF ( Q_Try >= Zero ) THEN
                    FlavBreakPt(nBreakAll,iX) = E_Try
                    iE_Lo                     = nBreakFin
                    iE_Hi                     = nBreakAll
                    FoundRoot                 = .TRUE.
                    ProbeStage                = 4
                    E_Try                     = FlavBreakPt(iE_Lo,iX)
                    ProbeRightLimit           = ( Dir_E > Zero )
                    WriteToRef                = .TRUE.
                    SkipDnuCur                = .FALSE.
                  ELSE
                    IF ( RayStep >= HUGE( One ) * 0.25_DP ) THEN
                      Error = 2
                      EXIT
                    END IF
                    RayStep = Two * RayStep
                    E_Try   = E_Last + Dir_E * RayStep
                    IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                      Error = 2
                      EXIT
                    END IF
                  END IF
                ELSE IF ( ProbeStage == 3 ) THEN
                  IF ( MuonDestrStep(2) > Zero ) THEN
                    Q_Mid = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                                - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
                  ELSE
                    Q_Mid = Dir_E * ( E_Try - dt * I_Flav_Try )
                  END IF
                  IF ( .NOT. IsFiniteDP( Q_Mid ) ) THEN
                    Error = 2
                    EXIT
                  END IF
                  IF ( Q_Mid >= Zero ) THEN
                    iE_Hi = iMid
                  ELSE
                    iE_Lo = iMid
                  END IF
                  IF ( iE_Hi - iE_Lo > 1 ) THEN
                    iMid      = ( iE_Lo + iE_Hi ) / 2
                    E_Try = FlavBreakPt(iMid,iX)
                  ELSE
                    FoundRoot       = .TRUE.
                    ProbeStage      = 4
                    E_Try       = FlavBreakPt(iE_Lo,iX)
                    ProbeRightLimit = ( Dir_E > Zero )
                    WriteToRef      = .TRUE.
                    SkipDnuCur      = .FALSE.
                  END IF
                ELSE IF ( ProbeStage == 4 ) THEN
                  Lambda_Lo = Lambda_Try
                  E_Lo   = FlavBreakPt(iE_Lo,iX)
                  E_Hi  = FlavBreakPt(iE_Hi,iX)
                  IF ( SkipDnuCur ) THEN
                    EXIT
                  ELSE
                    I_Flav_Lo          = I_Flav_Try
                    S_Mu_Lo      = S_Mu_Try
                    ProbeStage      = 5
                    E_Try       = E_Hi
                    ProbeRightLimit = ( Dir_E > Zero )
                    WriteToRef      = .FALSE.
                    SkipDnuCur      = .FALSE.
                  END IF
                ELSE
                  Lambda_Hi      = Lambda_Try
                  I_Flav_Hi     = I_Flav_Try
                  S_Mu_Hi = S_Mu_Try
                  EXIT
                END IF
              END DO
              IF ( Error /= 0 ) EXIT

              IF ( FoundRoot .AND. Poly_C0 /= Zero ) THEN
                dDnu_Seg(:,iX) = Zero
                DO iFamily = 1, 2
                  DO iLocal = 1, FamilyCount(iFamily)
                    iES     = FamilyNode(iLocal,iFamily,iX)
                    Dnu_Raw_Lo  = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Lo(iFamily)
                    Dnu_Raw_Hi = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Hi(iFamily)
                    dDnu_Seg(iES,iX) = Dnu_Hi(iES,iX) - Dnu_Lo(iES,iX)
                    IF ( Dnu_Raw_Lo >= Zero .AND. Dnu_Raw_Lo <= DnuMax .AND. Dnu_Raw_Hi >= Zero .AND. Dnu_Raw_Hi <= DnuMax ) &
                      dDnu_Seg(iES,iX) = NodeDir(iES,iX) * ( Lambda_Hi(iFamily) - Lambda_Lo(iFamily) )
                  END DO
                END DO

                ! Exact finite linear and quadratic coefficients of shared flavor current on [0,1].
                dI_Flav_Lin  = Zero
                dI_Flav_Quad = Zero
                IF ( HasAnyFlavScat(iX) ) THEN
                  DO iChiral = 1, 2
                    iS1 = iChiral
                    IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                    iS2        = iChiral + 2
                    iOff1      = (iS1 - 1) * nE_G
                    ChargeSign = REAL( 3 - 2 * iChiral, DP )
                    LocalLin   = Zero
                    LocalQuad  = Zero
                    DO iE2 = 1, nE_G
                      DO iE1 = 1, nE_G
                        iES_2         = (iS2 - 1) * nE_G + iE2
                        Dnu_2         = Dnu_Lo(iES_2,iX)
                        OneMinusDnu_2 = One - Dnu_2
                        dDnu_2        = dDnu_Seg(iES_2,iX)
                        iES_1         = iOff1 + iE1
                        Dnu_1         = Dnu_Lo(iES_1,iX)
                        OneMinusDnu_1 = One - Dnu_1
                        dDnu_1        = dDnu_Seg(iES_1,iX)
                        Gain          = TotalFlavScatGain(iE1,iE2,iChiral,iX)
                        Loss          = TotalFlavScatLoss(iE1,iE2,iChiral,iX)
                        LocalLin      = LocalLin  + ( -Gain * Dnu_2 * dDnu_1 - Loss * OneMinusDnu_2 * dDnu_1 ) &
                                                  + (  Gain * OneMinusDnu_1 * dDnu_2 + Loss * Dnu_1 * dDnu_2 )
                        LocalQuad     = LocalQuad + ( Loss - Gain ) * dDnu_1 * dDnu_2
                      END DO
                    END DO
                    dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                    dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
                  END DO
                END IF
                IF ( Enabled(iProc_IMD,iX) ) THEN
                  DO iChiral = 1, 2
                    iS1 = iChiral
                    IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
                    iS2        = 5 - iChiral
                    iOff1      = (iS1 - 1) * nE_G
                    ChargeSign = REAL( 3 - 2 * iChiral, DP )
                    LocalLin   = Zero
                    LocalQuad  = Zero
                    DO iE2 = 1, nE_G
                      DO iE1 = 1, nE_G
                        iES_2         = (iS2 - 1) * nE_G + iE2
                        Dnu_2         = Dnu_Lo(iES_2,iX)
                        OneMinusDnu_2 = One - Dnu_2
                        dDnu_2        = dDnu_Seg(iES_2,iX)
                        iES_1         = iOff1 + iE1
                        Dnu_1         = Dnu_Lo(iES_1,iX)
                        OneMinusDnu_1 = One - Dnu_1
                        dDnu_1        = dDnu_Seg(iES_1,iX)
                        Gain          = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                        Loss          = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                        LocalLin      = LocalLin  + ( -Gain * OneMinusDnu_2 * dDnu_1 - Loss * Dnu_2 * dDnu_1 ) &
                                                  + ( -Gain * OneMinusDnu_1 * dDnu_2 - Loss * Dnu_1 * dDnu_2 )
                        LocalQuad     = LocalQuad + ( Gain - Loss ) * dDnu_1 * dDnu_2
                      END DO
                    END DO
                    dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                    dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
                  END DO
                END IF

                dE_Seg = E_Hi - E_Lo
                IF ( MuonDestrStep(2) > Zero ) THEN
                  ! Express the linear exchange-constraint coefficient using strictly non-negative
                  ! family-2 active slopes so MuonCap -> 0 produces zero division or overflow:
                  ! dG/dE = FlavorSourceWeight + MuonSourceWeight * ConsSlope2 / (ConsSlope2 + MuonChargeWeight * SrcSlope2)
                  !       - FlavorSourceWeight * dt * dI/dE.
                  ConsSlope2 = Zero
                  SrcSlope2  = Zero
                  DO iLocal = 1, FamilyCount(2)
                    iES     = FamilyNode(iLocal,2,iX)
                    Dnu_Raw_Lo  = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Lo(2)
                    Dnu_Raw_Hi = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Hi(2)
                    IF ( MAX( Dnu_Raw_Lo, Dnu_Raw_Hi ) > Zero ) THEN
                      ConsSlope2 = ConsSlope2 + NodeWeight(iES,iX)
                      IF ( MIN( Dnu_Raw_Lo, Dnu_Raw_Hi ) < DnuMax ) THEN
                        SrcSlope2 = SrcSlope2 &
                          + dt * Chi(iES,iX) * ( NodeWeight(iES,iX) / dN_dDnu(iES,iX) )
                      END IF
                    END IF
                  END DO
                  DenomSlope = ConsSlope2 + MuonChargeWeight * SrcSlope2
                  ConsFrac   = MERGE( ConsSlope2 / DenomSlope, One, DenomSlope > Zero )
                  Poly_C0     = Dir_E * ( E_Lo - FlavorSourceWeight * dt * I_Flav_Lo - MuonSourceWeight * ( S_Mu_Lo - MuonChange ) )
                  Poly_C1       = Dir_E * ( ( FlavorSourceWeight + MuonSourceWeight * ConsFrac ) * dE_Seg &
                                           - FlavorSourceWeight * dt * dI_Flav_Lin )
                  Poly_C2      = -Dir_E * FlavorSourceWeight * dt * dI_Flav_Quad
                  Q_Hi = Dir_E * ( E_Hi - FlavorSourceWeight * dt * I_Flav_Hi - MuonSourceWeight * ( S_Mu_Hi - MuonChange ) )
                ELSE
                  Poly_C0     = Dir_E * ( E_Lo - dt * I_Flav_Lo )
                  Poly_C1       = Dir_E * ( dE_Seg - dt * dI_Flav_Lin )
                  Poly_C2      = -Dir_E * dt * dI_Flav_Quad
                  Q_Hi = Dir_E * ( E_Hi - dt * I_Flav_Hi )
                END IF

                IF ( .NOT. IsFiniteDP( Poly_C0 ) .OR. .NOT. IsFiniteDP( Poly_C1 ) &
                     .OR. .NOT. IsFiniteDP( Poly_C2 ) .OR. .NOT. IsFiniteDP( Q_Hi ) ) THEN
                  Error = 2
                  EXIT
                END IF
                IF ( Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
                  Error = 2
                  EXIT
                END IF
                IF ( Q_Hi < Zero ) THEN
                  FoundRoot = .FALSE.
                ELSE
                  IF ( Q_Hi == Zero ) THEN
                    RootFrac = One
                  ELSE
                    CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
                    IF ( Error /= 0 ) THEN
                      EndPoly  = ( Poly_C0 + Poly_C1 ) + Poly_C2
                      EndScale = ABS( Poly_C0 ) + ABS( Poly_C1 ) + ABS( Poly_C2 )
                      IF ( EndPoly < Zero .AND. -EndPoly <= QuadraticEndpointRoundoffFactor * EPSILON( One ) * EndScale ) THEN
                        RootFrac = One
                        Error    = 0
                      ELSE
                        EXIT
                      END IF
                    END IF
                  END IF
                  E_Root = E_Lo + RootFrac * dE_Seg
                  CALL InvertFlavorChargePaths &
                    ( FamilyCount, BreakPt(:,:,iX), ChargeVal(:,:,iX), ChargeSlope(:,:,iX), &
                      MuonChargeWeight, E_Root, .TRUE., Lambda_Hi, LambdaSlope, Error )
                  IF ( Error /= 0 ) EXIT
                  ChargeParameter(1:2) = Lambda_Hi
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
                  ( nBreakpoints, BreakPt(1:nBreakpoints,iFamily,iX), ChargeVal(1:nBreakpoints,iFamily,iX), &
                    ChargeSlope(1:nBreakpoints+1,iFamily,iX), Zero, .TRUE., ChargeParameter(iFamily), InvSlope, Piece, Error )
                IF ( Error /= 0 ) THEN
                  EvalReason = iReason_LeptonInvert
                  EXIT
                END IF
              END IF
              DO iLocal = 1, FamilyCount(iFamily)
                iES                            = FamilyNode(iLocal,iFamily,iX)
                dDnu_Corr(iES,iX) = NodeDir(iES,iX) * ChargeParameter(iFamily)
                Dnu_New                         = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
                IF ( Dnu_New < Zero ) THEN
                  dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
                  Dnu_New                         = Zero
                END IF
                Dnu_Cap(iES,iX)       = MIN( DnuMax, Dnu_New )
                dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
                IF ( Dnu_New >= DnuMax )  dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
                IF ( Dnu_New == Zero ) dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
              END DO
            END DO
            IF ( Error /= 0 ) EXIT
          END DO ! iPass = 1, 2
          IF ( Error /= 0 ) EXIT
        END DO ! iGroup = 1, nGroups(iX)

        ! 2. Reaction-free (EmAb-only) species node by node
        IF ( Error == 0 ) THEN
          DO iS = 1, nSpecies
            IF ( SpeciesGroup(iS,iX) /= 0 ) CYCLE
            iFamily = ( iS + 1 ) / 2
            IF ( iFamily == 2 .AND. ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) ) THEN
              Error      = 2
              EvalReason = iReason_LeptonInvert
              EXIT
            END IF
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              Dnu_Cap(iES,iX) = MIN( DnuMax, Dnu_Map(iES,iX) )
              SingleDeparture         = dDnu_Eq_Map(iES,iX)
              IF ( Dnu_Map(iES,iX) >= DnuMax )  SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
              IF ( Dnu_Map(iES,iX) == Zero ) SingleDeparture = -Dnu_0_Node(iES,iX)
              S_Family(1) = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
              Defect(1)  = ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX) &
                           - dt * S_Family(1)
              IF ( Defect(1) == Zero ) THEN
                FamilyChargeChange(iFamily) = FamilyChargeChange(iFamily) + dt * S_Family(1)
                CYCLE
              END IF
              GroupResNorm      = MAX( W2_Node(iES,iX) * ABS( RadRes(1,iES,iX) ), ABS( Defect(1) ) )
              DnuFraction = MERGE( One, Zero, Dnu_Cap(iES,iX) > Zero )
              NodeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
                * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction
              NodeDir(iES,iX) = ChargeSign_ES(iES) &
                * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)

              SingleFamilyNode(1) = iES
              CALL BuildLeptonChargePath &
                ( iX, 1, SingleFamilyNode, dt, DnuMax, .FALSE., One, Zero, Zero, SingleActiveSlope, &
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
              dDnu_Corr(iES,iX) = NodeDir(iES,iX) * ChargeParameter(1)
              Dnu_New                         = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
              IF ( Dnu_New < Zero ) THEN
                dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
                Dnu_New                         = Zero
              END IF
              SingleDeparture = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
              IF ( Dnu_New >= DnuMax )  SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
              IF ( Dnu_New == Zero ) SingleDeparture = -Dnu_0_Node(iES,iX)
              FamilyChargeChange(iFamily) = FamilyChargeChange(iFamily) &
                - dt * ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            END DO
            IF ( Error /= 0 ) EXIT
          END DO
        END IF

        IF ( Error == 0 ) THEN
          Mom1      = Zero
          Mom2      = Zero
          Mom3      = Zero
          DensChg   = Zero
          DensAfter = Zero
          DO iES = 1, nES
            ConservedCorrection = dNF_dDnu(:,iES,iX) * dDnu_Corr(iES,iX)
            dNF_Map(:,iES,iX)   = dNF_Map(:,iES,iX) + ConservedCorrection
            dF_Map(:,iES,iX)    = dF_Map(:,iES,iX)  + ConservedCorrection(2:4)
            IF ( Dnu_Map(iES,iX) + dDnu_Corr(iES,iX) == Zero ) THEN
              dNF_Map(:,iES,iX) = -NF_In(:,iES,iX)
              dF_Map(:,iES,iX)  = dNF_Map(2:4,iES,iX) - dNF(2:4,iES,iX)
            END IF
            DensChg   = DensChg   + W3_Node(iES,iX) * ( dDnu_Map(iES,iX) + dDnu_Corr(iES,iX) )
            DensAfter = DensAfter + W3_Node(iES,iX) * ( Dnu_Map(iES,iX) + dDnu_Corr(iES,iX) )
            Mom1      = Mom1      + W3_Node(iES,iX) * dF_Map(1,iES,iX)
            Mom2      = Mom2      + W3_Node(iES,iX) * dF_Map(2,iES,iX)
            Mom3      = Mom3      + W3_Node(iES,iX) * dF_Map(3,iES,iX)

            iFP0 = nConservedMoments * ( iES - 1 )
            G_FP(iFP0 + 1, iX) = dNF_Map(1,iES,iX)
            G_FP(iFP0 + 2, iX) = dNF_Map(2,iES,iX)
            G_FP(iFP0 + 3, iX) = dNF_Map(3,iES,iX)
            G_FP(iFP0 + 4, iX) = dNF_Map(4,iES,iX)
          END DO
          ConservedMoment(1) = Mom1
          ConservedMoment(2) = Mom2
          ConservedMoment(3) = Mom3

          G_FP(FamilyOffset+1:MomentumOffset, iX) = FamilyChargeChange(1:2)
          G_FP(MomentumOffset+1:nVar_FP, iX)      = &
            U_FP(MomentumOffset+1:nVar_FP, iX) &
            + ( ConservedMoment + Beta * DensChg - H_Res(5:7,iX) ) / ( One + DensAfter )
          DO iComponent = 1, 3
            IF ( .NOT. ActiveMatter(iComponent + 3, iX) ) &
              G_FP(MomentumOffset + iComponent, iX) = Zero
          END DO
          AnyNonZero = .FALSE.
          DO iFP = 1, nVar_FP
            F_FP(iFP,iX)   = G_FP(iFP,iX) - U_FP(iFP,iX)
            dU_Try(iFP,iX) = F_FP(iFP,iX)
            IF ( F_FP(iFP,iX) /= Zero ) AnyNonZero = .TRUE.
          END DO
        END IF
      END IF

      WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = EvalReason
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( .NOT. AnyNonZero ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_ZeroAdvance
        PointStatus(iX) = -1
        CYCLE
      END IF
    END DO
#endif
  END SUBROUTINE UpdateLeptonAndMomentum_Range


  SUBROUTINE AdvanceCoupledAnderson_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
      V_Max, MaxRecoveryIterations )
    ! Host launcher: unified single-C2P constrained Anderson advance for
    ! iX = iX_Start..iX_End with team-parallel vector loops over iFP and iES.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, DnuMax, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max

    INTEGER  :: iX, Error, ConeErr, NodeErr, NodeIters, FailReason, iES, iS, iField, iCol, iFP, iFP0, iFirst, iLast
    INTEGER  :: iStepPhase, HistoryIndex, RecIters, iFamily, iC, TestStatus, CheckErr, RefLeptonTest(3), nES
    LOGICAL  :: WasInitialHistory, KeepMapState, AnyChanged, AnyStepNonZero
    LOGICAL  :: AllowZeroStep, UseRawMap, ConsPass
    REAL(DP) :: CandidateT, TempGuess, MapT
    REAL(DP) :: StepFrac, NextFrac, RecT, RefLeptonResidual(3), RefLeptonInventory(3), LeptonRes(3), LeptonInv(3)
    REAL(DP) :: SpScale, ProdNorm, MomScale, MomNorm, CoefficientFraction
    REAL(DP) :: RowMax, RowTerm, RowSumSq, AlphaCol
    REAL(DP) :: NF_Base(4), dNF_Try(4), NF_End(4), ScaleT, FluxNorm, Margin, Outward, Offsets(2), Changes(2)
    REAL(DP) :: dY_Matter(2), dBeta_Matter(3), Beta_Loc(3), CompSum, BetaNorm
    REAL(DP) :: EnergyTransfer, NodeEnergyChg, NodeLimFam, NodeLimExch(4)
    REAL(DP) :: LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    INTEGER  :: nRangePoints, nPointCoords, iPointCoord, nPointNodes, iPointNode
    INTEGER  :: nPhaseActive, nNeedAnderson, nNeedRay, nNeedNodeC2P
    INTEGER  :: iM, jM, kM, nCol, nChanged, nStepNonZero
    REAL(DP) :: LocalCoeffFrac, FmVal, AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1
    REAL(DP) :: NormSq, NormCol, DiagVal, BetaVal, DotVal
    REAL(DP) :: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, dN_Loc

    nES          = nE_G * nSpecies
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    nPointCoords = nRangePoints * nVar_FP
    nPointNodes  = nRangePoints * nES

    ! --- GPU Kernel A0: Initialize Phase-1 raw-map admissibility state per point ---
    nPhaseActive = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nPhaseActive )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nPhaseActive )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) THEN
        StepPhaseActive(iX) = 0
        CYCLE
      END IF
      StepWasInitialHistory(iX) = ( nHistPt(iX) == 0 )
      StepPointError(iX)        = 0
      StepFailReason(iX)        = iReason_RestrictFailed
      StepTempGuess(iX)         = T(iX)
      StepFraction(iX)          = One
      StepKeepMapState(iX)      = .FALSE.
      StepPhaseActive(iX)       = 1
      nPhaseActive              = nPhaseActive + 1
    END DO
    IF ( nPhaseActive == 0 ) RETURN

    DO iStepPhase = 1, 2
      UseRawMap     = ( iStepPhase == 1 )
      AllowZeroStep = ( iStepPhase == 2 )

      IF ( iStepPhase == 2 ) THEN
        ! --- GPU Kernel A2-a: Shift/append Anderson history across all (iX, iFP) ---
        ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP, iCol, HistoryIndex ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP, iCol, HistoryIndex ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
        DO iPointCoord = 1, nPointCoords
          iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
          iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          IF ( nHistPt(iX) == nHist_FP ) THEN
            DO iCol = 1, nHist_FP - 1
              GVEC(iFP,iCol,iX) = GVEC(iFP,iCol+1,iX)
              FVEC(iFP,iCol,iX) = FVEC(iFP,iCol+1,iX)
            END DO
            HistoryIndex = nHist_FP
          ELSE
            HistoryIndex = nHistPt(iX) + 1
          END IF
          GVEC(iFP,HistoryIndex,iX) = G_FP(iFP,iX)
          FVEC(iFP,HistoryIndex,iX) = F_FP(iFP,iX)
          IF ( HistoryIndex == 1 ) U_FP(iFP,iX) = G_FP(iFP,iX)
        END DO

        ! --- GPU Kernel A2-b: Team-parallel Scale_FP & row-scaled Anderson LS solve (Alpha_FP only) ---
        nNeedRay = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( HistoryIndex, nCol, iS, iFirst, iLast, iField, iCol, iM, jM, kM, &
        !$OMP          RowMax, RowSumSq, ProdNorm, SpScale, MomScale, MomNorm, &
        !$OMP          AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, NormSq, NormCol, DiagVal, BetaVal, DotVal ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt ) &
        !$OMP REDUCTION( +: nNeedRay )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( HistoryIndex, nCol, iS, iFirst, iLast, iField, iCol, iM, jM, kM, &
        !$ACC          RowMax, RowSumSq, ProdNorm, SpScale, MomScale, MomNorm, &
        !$ACC          AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, NormSq, NormCol, DiagVal, BetaVal, DotVal ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt ) &
        !$ACC REDUCTION( +: nNeedRay )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          IF ( nHistPt(iX) == nHist_FP ) nHistPt(iX) = nHistPt(iX) - 1
          nHistPt(iX)  = nHistPt(iX) + 1
          HistoryIndex = nHistPt(iX)
          IF ( HistoryIndex == 1 ) THEN
            StepKeepMapState(iX) = .TRUE.
            StepPhaseActive(iX)  = 2
            CYCLE
          END IF

#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
          DO iFP = 1, nVar_FP
            Scale_FP(iFP,iX) = Zero
          END DO
          DO iS = 1, nSpecies
            iFirst = ( iS - 1 ) * nE_G + 1
            iLast  = iS * nE_G
            RowMax = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, RowTerm ) REDUCTION( MAX: RowMax )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, RowTerm ) REDUCTION( MAX: RowMax )
#endif
            DO iES = iFirst, iLast
              RowTerm = SQRT( W2_Node(iES,iX) )
              Scale_FP((iES-1)*nConservedMoments + 1, iX) = RowTerm
              RowTerm = RowTerm * dt * Prod(iES,iX) / ( One + dt * Relax(iES,iX) )
              Scale_FP((iES-1)*nConservedMoments + 2, iX) = RowTerm
              RowMax = MAX( RowMax, ABS( RowTerm ) )
            END DO
            IF ( RowMax == Zero ) THEN
              ProdNorm = Zero
            ELSE
              RowSumSq = Zero
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iES, RowTerm ) REDUCTION( +: RowSumSq )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iES, RowTerm ) REDUCTION( +: RowSumSq )
#endif
              DO iES = iFirst, iLast
                RowTerm  = Scale_FP((iES-1)*nConservedMoments + 2, iX) / RowMax
                RowSumSq = RowSumSq + RowTerm * RowTerm
              END DO
              ProdNorm = RowMax * SQRT( RowSumSq )
            END IF
            SpScale = MAX( SpeciesScale(iS,iX), ProdNorm )
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, RowTerm )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, RowTerm )
#endif
            DO iES = iFirst, iLast
              RowTerm = SpScale / Scale_FP((iES-1)*nConservedMoments + 1, iX)
              Scale_FP((iES-1)*nConservedMoments+1:iES*nConservedMoments, iX) = RowTerm
            END DO
          END DO

          DO iField = 1, nActiveFamilies
            Scale_FP(FamilyOffset+iField,iX) = MAX( G_Scale(iField,iX), &
              ABS( U_FP(FamilyOffset+iField,iX) ) )
          END DO

          MomScale = MAXVAL( H_Scale(5:7,iX) )
          DO iCol = 1, HistoryIndex
            MomNorm  = ComputeFluxNorm_Scalar( GVEC(MomentumOffset+1:nVar_FP,iCol,iX) )
            MomScale = MAX( MomScale, MomNorm )
            MomNorm  = ComputeFluxNorm_Scalar( FVEC(MomentumOffset+1:nVar_FP,iCol,iX) )
            MomScale = MAX( MomScale, MomNorm )
          END DO
          Scale_FP(MomentumOffset+1:nVar_FP,iX) = MomScale

#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP, iCol, RowMax )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP, iCol, RowMax )
#endif
          DO iFP = 1, nVar_FP
            IF ( Scale_FP(iFP,iX) == Zero ) THEN
              RowMax = Zero
              DO iCol = 1, HistoryIndex
                IF ( ABS( FVEC(iFP,iCol,iX) ) > RowMax ) RowMax = ABS( FVEC(iFP,iCol,iX) )
              END DO
              IF ( RowMax > Zero ) Scale_FP(iFP,iX) = RowMax
            END IF
          END DO

          ! Team-parallel equivalent of SolveLS_FP_Scaled_Point computing Alpha_FP(:,iX)
          ! directly (Kernel A2-c builds the Anderson ray dU_Try from Alpha_FP).
          nCol = HistoryIndex - 1
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP, iM, FmVal )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP, iM, FmVal )
#endif
          DO iFP = 1, nVar_FP
            IF ( Scale_FP(iFP,iX) == Zero ) THEN
              LS_B(iFP,iX) = Zero
              DO iM = 1, nCol
                LS_A(iFP,iM,iX) = Zero
              END DO
            ELSE
              FmVal        = FVEC(iFP,HistoryIndex,iX) / Scale_FP(iFP,iX)
              LS_B(iFP,iX) = -FmVal
              DO iM = 1, nCol
                LS_A(iFP,iM,iX) = ( FVEC(iFP,iM,iX) / Scale_FP(iFP,iX) ) - FmVal
              END DO
            END IF
          END DO

          IF ( HistoryIndex == 2 ) THEN
            AA11 = Zero
            AB1  = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: AA11, AB1 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: AA11, AB1 )
#endif
            DO iFP = 1, nVar_FP
              AA11 = AA11 + LS_A(iFP,1,iX) * LS_A(iFP,1,iX)
              AB1  = AB1  + LS_A(iFP,1,iX) * LS_B(iFP,iX)
            END DO
            IF ( ABS( AA11 ) < SqrtTiny ) THEN
              LS_B(1,iX) = Zero
            ELSE
              LS_B(1,iX) = AB1 / AA11
            END IF
          ELSE IF ( HistoryIndex == 3 ) THEN
            AA11 = Zero; AA12 = Zero; AA22 = Zero
            AB1  = Zero; AB2  = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: AA11, AA12, AA22, AB1, AB2 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: AA11, AA12, AA22, AB1, AB2 )
#endif
            DO iFP = 1, nVar_FP
              AA11 = AA11 + LS_A(iFP,1,iX) * LS_A(iFP,1,iX)
              AA12 = AA12 + LS_A(iFP,1,iX) * LS_A(iFP,2,iX)
              AA22 = AA22 + LS_A(iFP,2,iX) * LS_A(iFP,2,iX)
              AB1  = AB1  + LS_A(iFP,1,iX) * LS_B(iFP,iX)
              AB2  = AB2  + LS_A(iFP,2,iX) * LS_B(iFP,iX)
            END DO
            DET_AA = AA11 * AA22 - AA12 * AA12
            IF ( ABS( DET_AA ) < SqrtTiny ) THEN
              LS_B(1,iX) = Zero
              LS_B(2,iX) = Zero
            ELSE
              LS_B(1,iX) = ( +AA22 * AB1 - AA12 * AB2 ) / DET_AA
              LS_B(2,iX) = ( -AA12 * AB1 + AA11 * AB2 ) / DET_AA
            END IF
          ELSE
            DO kM = 1, nCol
              NormSq = Zero
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: NormSq )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: NormSq )
#endif
              DO iFP = kM, nVar_FP
                NormSq = NormSq + LS_A(iFP,kM,iX) * LS_A(iFP,kM,iX)
              END DO
              NormCol = SQRT( NormSq )
              IF ( NormCol < SqrtTiny ) THEN
                LS_B(1:nCol,iX) = Zero
                EXIT
              END IF
              DiagVal         = MERGE( -NormCol, NormCol, LS_A(kM,kM,iX) >= Zero )
              LS_A(kM,kM,iX)  = LS_A(kM,kM,iX) - DiagVal
              BetaVal         = -One / ( DiagVal * LS_A(kM,kM,iX) )
              DO jM = kM + 1, nCol
                DotVal = Zero
#if defined(THORNADO_OMP_OL)
                !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: DotVal )
#elif defined(THORNADO_OACC)
                !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: DotVal )
#endif
                DO iFP = kM, nVar_FP
                  DotVal = DotVal + LS_A(iFP,kM,iX) * LS_A(iFP,jM,iX)
                END DO
                DotVal = BetaVal * DotVal
#if defined(THORNADO_OMP_OL)
                !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
                !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
                DO iFP = kM, nVar_FP
                  LS_A(iFP,jM,iX) = LS_A(iFP,jM,iX) - DotVal * LS_A(iFP,kM,iX)
                END DO
              END DO
              DotVal = Zero
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: DotVal )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: DotVal )
#endif
              DO iFP = kM, nVar_FP
                DotVal = DotVal + LS_A(iFP,kM,iX) * LS_B(iFP,iX)
              END DO
              DotVal = BetaVal * DotVal
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
              DO iFP = kM, nVar_FP
                LS_B(iFP,iX) = LS_B(iFP,iX) - DotVal * LS_A(iFP,kM,iX)
              END DO
              LS_A(kM,kM,iX) = DiagVal
            END DO
            IF ( kM > nCol ) THEN
              DO kM = nCol, 1, -1
                SUM1 = LS_B(kM,iX)
                DO jM = kM + 1, nCol
                  SUM1 = SUM1 - LS_A(kM,jM,iX) * LS_B(jM,iX)
                END DO
                IF ( ABS( LS_A(kM,kM,iX) ) < SqrtTiny ) THEN
                  LS_B(1:nCol,iX) = Zero
                  EXIT
                END IF
                LS_B(kM,iX) = SUM1 / LS_A(kM,kM,iX)
              END DO
            END IF
          END IF

          SUM1 = Zero
          DO iM = 1, nCol
            Alpha_FP(iM,iX) = LS_B(iM,iX)
            SUM1            = SUM1 + LS_B(iM,iX)
          END DO
          Alpha_FP(HistoryIndex,iX) = One - SUM1
          nNeedRay = nNeedRay + 1
        END DO

        nPhaseActive = 0
        IF ( nNeedRay > 0 ) THEN
          ! --- GPU Kernel A2-c: Build U_Base and Anderson trial ray dU_Try across (iX, iFP) ---
          ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP, iCol, HistoryIndex, AlphaCol ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP, iCol, HistoryIndex, AlphaCol ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
          DO iPointCoord = 1, nPointCoords
            iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
            iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
            IF ( StepPhaseActive(iX) /= 1 ) CYCLE
            HistoryIndex   = nHistPt(iX)
            U_Base(iFP,iX) = G_FP(iFP,iX)
            dU_Try(iFP,iX) = Zero
            DO iCol = 1, HistoryIndex - 1
              AlphaCol       = Alpha_FP(iCol,iX)
              dU_Try(iFP,iX) = dU_Try(iFP,iX) + AlphaCol * ( GVEC(iFP,iCol,iX) - G_FP(iFP,iX) )
            END DO
          END DO

          ! --- GPU Kernel A2-d: Parallel per-(iX,iES) native lower flux-cone ray bound ---
          ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iX, iES, iFP0, iC, NF_Base, dNF_Try, NF_End, ScaleT, FluxNorm, &
          !$OMP          Margin, Outward, Offsets, Changes, LocalCoeffFrac, ConeErr ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iES, iFP0, iC, NF_Base, dNF_Try, NF_End, ScaleT, FluxNorm, &
          !$ACC          Margin, Outward, Offsets, Changes, LocalCoeffFrac, ConeErr ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#endif
          DO iPointNode = 1, nPointNodes
            iX  = iX_Start + ( iPointNode - 1 ) / nES
            iES = iPointNode - ( iX - iX_Start ) * nES
            IF ( StepPhaseActive(iX) /= 1 ) CYCLE
            LocalCoeffFrac = One
            ConeErr        = 0
            iFP0    = nConservedMoments * ( iES - 1 ) + 1
            NF_Base = NF_In(:,iES,iX) + U_Base(iFP0:iFP0+3,iX)
            dNF_Try = dU_Try(iFP0:iFP0+3,iX)
            CALL VectorNorm2_Kernel( 3, NF_Base(2:4), 1, FluxNorm )
            IF ( .NOT. ( NF_Base(1) >= FluxNorm ) ) THEN
              ConeErr = 2
            ELSE
              Margin = NF_Base(1) - FluxNorm
              ScaleT = MAX( MAX( ABS( NF_Base(1) ), ABS( NF_Base(2) ), ABS( NF_Base(3) ), ABS( NF_Base(4) ) ), &
                            MAX( ABS( dNF_Try(1) ), ABS( dNF_Try(2) ), ABS( dNF_Try(3) ), ABS( dNF_Try(4) ) ) )
              IF ( ScaleT > Zero ) THEN
                Margin  = Margin  / ScaleT
                NF_Base = NF_Base / ScaleT
                dNF_Try = dNF_Try / ScaleT
                NF_End  = NF_Base + dNF_Try
                CALL VectorNorm2_Kernel( 3, NF_End(2:4), 1, FluxNorm )
                IF ( .NOT. ( NF_End(1) >= FluxNorm ) ) THEN
                  IF ( NF_Base(3) == Zero .AND. NF_Base(4) == Zero &
                       .AND. dNF_Try(3) == Zero .AND. dNF_Try(4) == Zero ) THEN
                    Offsets(1) = NF_Base(1) - NF_Base(2)
                    Offsets(2) = NF_Base(1) + NF_Base(2)
                    Changes(1) = dNF_Try(1) - dNF_Try(2)
                    Changes(2) = dNF_Try(1) + dNF_Try(2)
                    DO iC = 1, 2
                      IF ( Changes(iC) < Zero ) &
                        LocalCoeffFrac = MIN( LocalCoeffFrac, Offsets(iC) / ( -Changes(iC) ) )
                    END DO
                  ELSE
                    CALL VectorNorm2_Kernel( 3, dNF_Try(2:4), 1, Outward )
                    Outward = Outward - dNF_Try(1)
                    IF ( Outward > Zero ) LocalCoeffFrac = MIN( LocalCoeffFrac, Margin / Outward )
                  END IF
                END IF
              END IF
            END IF
            NodePartial(1,iES,iX) = LocalCoeffFrac
            NodeError(iES,iX)     = ConeErr
          END DO

          ! --- GPU Kernel A2-e: Team-parallel common flux-cone ray bound & lepton reference ---
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE &
          !$OMP PRIVATE( iFamily, ConeErr, Error, nChanged, CoefficientFraction, AnyChanged, &
          !$OMP          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
          !$OMP          RefLeptonResidual, RefLeptonInventory, RefLeptonTest ) &
          !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES ) &
          !$OMP REDUCTION( +: nPhaseActive )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG &
          !$ACC PRIVATE( iFamily, ConeErr, Error, nChanged, CoefficientFraction, AnyChanged, &
          !$ACC          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
          !$ACC          RefLeptonResidual, RefLeptonInventory, RefLeptonTest ) &
          !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES ) &
          !$ACC REDUCTION( +: nPhaseActive )
#endif
          DO iX = iX_Start, iX_End
            IF ( StepPhaseActive(iX) /= 1 ) CYCLE
            CoefficientFraction = One
            ConeErr             = 0
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES ) REDUCTION( MAX: ConeErr ) REDUCTION( MIN: CoefficientFraction )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES ) REDUCTION( MAX: ConeErr ) REDUCTION( MIN: CoefficientFraction )
#endif
            DO iES = 1, nES
              IF ( NodeError(iES,iX) /= 0 ) THEN
                ConeErr = MAX( ConeErr, NodeError(iES,iX) )
              ELSE
                CoefficientFraction = MIN( CoefficientFraction, NodePartial(1,iES,iX) )
              END IF
            END DO
            IF ( ConeErr /= 0 ) THEN
              StepPointError(iX)  = ConeErr
              StepPhaseActive(iX) = -1
              CYCLE
            END IF
            IF ( CoefficientFraction > Zero .AND. CoefficientFraction < One ) &
              CoefficientFraction = NEAREST( CoefficientFraction, -One )

            IF ( CoefficientFraction == Zero ) THEN
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
              DO iFP = 1, nVar_FP
                U_FP(iFP,iX) = G_FP(iFP,iX)
              END DO
              StepKeepMapState(iX) = .TRUE.
              StepPhaseActive(iX)  = 2
              CYCLE
            END IF

            nChanged = 0
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: nChanged )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: nChanged )
#endif
            DO iFP = 1, nVar_FP
              dU_Try(iFP,iX) = CoefficientFraction * dU_Try(iFP,iX)
              IF ( U_Base(iFP,iX) + dU_Try(iFP,iX) /= U_Base(iFP,iX) ) nChanged = nChanged + 1
            END DO
            AnyChanged = ( nChanged > 0 )
            IF ( .NOT. AnyChanged ) THEN
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
              DO iFP = 1, nVar_FP
                U_FP(iFP,iX)   = G_FP(iFP,iX)
                dU_Try(iFP,iX) = Zero
              END DO
              StepKeepMapState(iX) = .TRUE.
              StepPhaseActive(iX)  = 2
              CYCLE
            END IF

            StepTempGuess(iX) = T_Guess(iX)
            StepFraction(iX)  = One
            RefLeptonTest     = 0
            Error             = 0
            IntChg1 = Zero; IntChg2 = Zero; LepRes3 = Zero
            LepInv1 = Zero; LepInv2 = Zero; LepInv3 = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$OMP REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$ACC REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#endif
            DO iES = 1, nES
              iS      = ( iES - 1 ) / nE_G + 1
              iFamily = ( iS + 1 ) / 2
              dN_Loc  = U_Base( nConservedMoments * ( iES - 1 ) + 1, iX )
              IF ( iFamily == 1 ) THEN
                IntChg1 = IntChg1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv1 = LepInv1 + W2_Node(iES,iX) * ABS( dN_Loc )
              ELSE IF ( iFamily == 2 ) THEN
                IntChg2 = IntChg2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv2 = LepInv2 + W2_Node(iES,iX) * ABS( dN_Loc )
              ELSE
                LepRes3 = LepRes3 - ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv3 = LepInv3 + W2_Node(iES,iX) * ABS( dN_Loc )
              END IF
            END DO
            RefLeptonResidual(1)  = U_Base(FamilyOffset + 1, iX) - IntChg1
            RefLeptonResidual(2)  = U_Base(FamilyOffset + 2, iX) - IntChg2
            RefLeptonResidual(3)  = LepRes3
            RefLeptonInventory(1) = ABS( U_Base(FamilyOffset + 1, iX) ) + LepInv1
            RefLeptonInventory(2) = ABS( U_Base(FamilyOffset + 2, iX) ) + LepInv2
            RefLeptonInventory(3) = LepInv3
            DO iFamily = 1, nSpecies / 2
              CALL CheckConservation( RefLeptonResidual(iFamily), RefLeptonInventory(iFamily), &
                                      RefLeptonTest(iFamily), Error )
              IF ( Error /= 0 ) EXIT
            END DO
            IF ( Error /= 0 ) THEN
              StepPointError(iX)  = Error
              StepPhaseActive(iX) = -1
              CYCLE
            END IF
            StepRefLeptonRes(:,iX)  = RefLeptonResidual
            StepRefLeptonInv(:,iX)  = RefLeptonInventory
            StepRefLeptonTest(:,iX) = RefLeptonTest
            nPhaseActive            = nPhaseActive + 1
          END DO
        END IF
      END IF

      ! --- Shared admissibility restriction loop (Phase 1 raw map & Phase 2 Anderson candidate) ---
      DO WHILE ( nPhaseActive > 0 )
        ! --- GPU Kernel A-U: Form candidate U_FP across all (iX, iFP) ---
        ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseRawMap )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseRawMap )
#endif
        DO iPointCoord = 1, nPointCoords
          iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
          iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          IF ( UseRawMap .AND. StepFraction(iX) == One ) THEN
            U_FP(iFP,iX) = G_FP(iFP,iX)
          ELSE
            U_FP(iFP,iX) = U_Base(iFP,iX) + StepFraction(iX) * dU_Try(iFP,iX)
          END IF
        END DO

        ! --- GPU Kernel A-Pre: Team-parallel lepton conservation & matter admissibility check ---
        nNeedNodeC2P = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( Error, iFamily, TestStatus, CheckErr, ConsPass, LeptonRes, LeptonInv, &
        !$OMP          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
        !$OMP          dY_Matter, dBeta_Matter, Beta_Loc, CompSum, BetaNorm ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, AllowZeroStep, &
        !$OMP               Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max ) &
        !$OMP REDUCTION( +: nNeedNodeC2P )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( Error, iFamily, TestStatus, CheckErr, ConsPass, LeptonRes, LeptonInv, &
        !$ACC          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
        !$ACC          dY_Matter, dBeta_Matter, Beta_Loc, CompSum, BetaNorm ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, AllowZeroStep, &
        !$ACC               Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max ) &
        !$ACC REDUCTION( +: nNeedNodeC2P )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          WorkCounts(iWork_AdmissibilityProbes,iX) = WorkCounts(iWork_AdmissibilityProbes,iX) + 1
          T(iX) = StepTempGuess(iX)
          Error = 0
          IF ( AllowZeroStep ) THEN
            IntChg1 = Zero; IntChg2 = Zero; LepRes3 = Zero
            LepInv1 = Zero; LepInv2 = Zero; LepInv3 = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$OMP REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$ACC REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#endif
            DO iES = 1, nES
              iS      = ( iES - 1 ) / nE_G + 1
              iFamily = ( iS + 1 ) / 2
              dN_Loc  = U_FP( nConservedMoments * ( iES - 1 ) + 1, iX )
              IF ( iFamily == 1 ) THEN
                IntChg1 = IntChg1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv1 = LepInv1 + W2_Node(iES,iX) * ABS( dN_Loc )
              ELSE IF ( iFamily == 2 ) THEN
                IntChg2 = IntChg2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv2 = LepInv2 + W2_Node(iES,iX) * ABS( dN_Loc )
              ELSE
                LepRes3 = LepRes3 - ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv3 = LepInv3 + W2_Node(iES,iX) * ABS( dN_Loc )
              END IF
            END DO
            LeptonRes(1) = U_FP(FamilyOffset + 1, iX) - IntChg1
            LeptonRes(2) = U_FP(FamilyOffset + 2, iX) - IntChg2
            LeptonRes(3) = LepRes3
            LeptonInv(1) = ABS( U_FP(FamilyOffset + 1, iX) ) + LepInv1
            LeptonInv(2) = ABS( U_FP(FamilyOffset + 2, iX) ) + LepInv2
            LeptonInv(3) = LepInv3
            ConsPass = .TRUE.
            DO iFamily = 1, nSpecies / 2
              CALL CheckConservation( LeptonRes(iFamily), LeptonInv(iFamily), TestStatus, CheckErr )
              IF ( CheckErr /= 0 ) THEN
                ConsPass = .FALSE.
                EXIT
              END IF
              IF ( TestStatus == 1 ) CYCLE
              IF ( StepRefLeptonTest(iFamily,iX) == 1 &
                   .OR. ABS( LeptonRes(iFamily) ) > ABS( StepRefLeptonRes(iFamily,iX) ) ) THEN
                ConsPass = .FALSE.
                EXIT
              END IF
            END DO
            IF ( .NOT. ConsPass ) Error = 2
          END IF
          IF ( Error == 0 ) THEN
            dY_Matter(1)    = U_FP(FamilyOffset + 1, iX)
            dY_Matter(2)    = U_FP(FamilyOffset + 2, iX)
            dBeta_Matter(1) = U_FP(MomentumOffset + 1, iX)
            dBeta_Matter(2) = U_FP(MomentumOffset + 2, iX)
            dBeta_Matter(3) = U_FP(MomentumOffset + 3, iX)

            dMatter(:,iX)   = Zero
            dLim_Cap(:,iX)  = Zero
            dMatter(1:2,iX) = dY_Matter
            dMatter(4:6,iX) = dBeta_Matter
            Ye(iX)          = Ye_old(iX) - dY_Matter(1)
            Ym(iX)          = Ym_old(iX) - dY_Matter(2)
            Beta_Loc        = V_old(:,iX) - dBeta_Matter
            V(:,iX)         = Beta_Loc
            E(iX)           = Zero

            CompSum  = Ye(iX) + Ym(iX)
            BetaNorm = ComputeFluxNorm_Scalar( Beta_Loc )
            IF ( Ye(iX) < Ye_Min .OR. Ye(iX) > Ye_Max &
                 .OR. Ym(iX) < Ym_Min .OR. Ym(iX) > Ym_Max &
                 .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max &
                 .OR. .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) THEN
              Error = 1
            ELSE
              StepBetaNorm(iX) = BetaNorm
              nNeedNodeC2P     = nNeedNodeC2P + 1
            END IF
          END IF
          StepPointError(iX) = Error
        END DO

        ! --- GPU Kernel A-C2P: Parallel per-(iX,iES) RecoverPrimitiveNode across all CUs ---
        IF ( nNeedNodeC2P > 0 ) THEN
          ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iX, iES, NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, CheckErr ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, DnuMax, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iES, NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, CheckErr ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, DnuMax, MaxRecoveryIterations )
#endif
          DO iPointNode = 1, nPointNodes
            iX  = iX_Start + ( iPointNode - 1 ) / nES
            iES = iPointNode - ( iX - iX_Start ) * nES
            IF ( StepPhaseActive(iX) /= 1 .OR. StepPointError(iX) /= 0 ) CYCLE
            CALL RecoverPrimitiveNode &
              ( iX, iES, nE_G, DnuMax, V(:,iX), StepBetaNorm(iX), dMatter(4:6,iX), MaxRecoveryIterations, &
                NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, CheckErr )
            NodeIterCount(iES,iX) = NodeIters
            NodeError(iES,iX)     = CheckErr
            NodePartial(1,iES,iX) = NodeEnergyChg
            NodePartial(2,iES,iX) = NodeLimFam
            NodePartial(3,iES,iX) = NodeLimExch(1)
            NodePartial(4,iES,iX) = NodeLimExch(2)
            NodePartial(5,iES,iX) = NodeLimExch(3)
            NodePartial(6,iES,iX) = NodeLimExch(4)
          END DO
        END IF

        ! --- GPU Kernel A-Post: Team-parallel energy/limiting reduction, EOS T(E), midpoint halving ---
        nPhaseActive = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( Error, NodeErr, RecIters, nChanged, nStepNonZero, EnergyTransfer, &
        !$OMP          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, &
        !$OMP          dBeta_Matter, TempGuess, RecT, AnyChanged, AnyStepNonZero, StepFrac, NextFrac ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, AllowZeroStep ) &
        !$OMP REDUCTION( +: nPhaseActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( Error, NodeErr, RecIters, nChanged, nStepNonZero, EnergyTransfer, &
        !$ACC          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, &
        !$ACC          dBeta_Matter, TempGuess, RecT, AnyChanged, AnyStepNonZero, StepFrac, NextFrac ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, AllowZeroStep ) &
        !$ACC REDUCTION( +: nPhaseActive )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          Error     = StepPointError(iX)
          TempGuess = StepTempGuess(iX)
          IF ( Error == 0 ) THEN
            EnergyTransfer = Zero
            LimF1 = Zero; LimF2 = Zero; LimF3 = Zero
            LimM4 = Zero; LimM5 = Zero; LimM6 = Zero; LimM7 = Zero
            RecIters = 0
            NodeErr  = 0
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, NodeLimFam ) &
            !$OMP REDUCTION( MAX: NodeErr ) &
            !$OMP REDUCTION( +: RecIters, EnergyTransfer, LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, NodeLimFam ) &
            !$ACC REDUCTION( MAX: NodeErr ) &
            !$ACC REDUCTION( +: RecIters, EnergyTransfer, LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7 )
#endif
            DO iES = 1, nES
              RecIters = RecIters + NodeIterCount(iES,iX)
              IF ( NodeError(iES,iX) /= 0 ) THEN
                NodeErr = MAX( NodeErr, NodeError(iES,iX) )
                CYCLE
              END IF
              EnergyTransfer = EnergyTransfer + NodePartial(1,iES,iX)
              NodeLimFam     = NodePartial(2,iES,iX)
              IF ( NodeLimFam /= Zero ) THEN
                iS      = ( iES - 1 ) / nE_G + 1
                iFamily = ( iS + 1 ) / 2
                IF ( iFamily == 1 ) THEN
                  LimF1 = LimF1 + NodeLimFam
                ELSE IF ( iFamily == 2 ) THEN
                  LimF2 = LimF2 + NodeLimFam
                ELSE
                  LimF3 = LimF3 + NodeLimFam
                END IF
                LimM4 = LimM4 + NodePartial(3,iES,iX)
                LimM5 = LimM5 + NodePartial(4,iES,iX)
                LimM6 = LimM6 + NodePartial(5,iES,iX)
                LimM7 = LimM7 + NodePartial(6,iES,iX)
              END IF
            END DO
            WorkCounts(iWork_RecoverySteps,iX) = WorkCounts(iWork_RecoverySteps,iX) + RecIters
            Error = NodeErr
            IF ( Error == 0 ) THEN
              dBeta_Matter   = dMatter(4:6,iX)
              dMatter(3,iX)  = EnergyTransfer
              dLim_Cap(1,iX) = LimF1
              dLim_Cap(2,iX) = LimF2
              dLim_Cap(3,iX) = LimF3
              dLim_Cap(4,iX) = LimM4
              dLim_Cap(5,iX) = LimM5
              dLim_Cap(6,iX) = LimM6
              dLim_Cap(7,iX) = LimM7
              E(iX)          = E_old(iX) - EnergyTransfer &
                             + DOT_PRODUCT( V_old(:,iX), dBeta_Matter ) &
                             - Half * DOT_PRODUCT( dBeta_Matter, dBeta_Matter )
              CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
                ( D_old(iX), E(iX), Ye(iX), Ym(iX), &
                  T(iX), TempGuess, Error )
            ELSE
              T(iX) = Zero
            END IF
          END IF
          RecT = T(iX)

          nChanged     = 0
          nStepNonZero = 0
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: nChanged, nStepNonZero )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: nChanged, nStepNonZero )
#endif
          DO iFP = 1, nVar_FP
            IF ( U_FP(iFP,iX) /= U_Base(iFP,iX) ) nChanged     = nChanged + 1
            IF ( dU_Try(iFP,iX) /= Zero )         nStepNonZero = nStepNonZero + 1
          END DO
          AnyChanged     = ( nChanged > 0 )
          AnyStepNonZero = ( nStepNonZero > 0 )

          IF ( Error == 0 ) THEN
            IF ( ( .NOT. AnyChanged ) .AND. AnyStepNonZero .AND. .NOT. AllowZeroStep ) THEN
              StepPointError(iX)  = 2
              StepPhaseActive(iX) = -1
            ELSE
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
              DO iFP = 1, nVar_FP
                IF ( AnyChanged ) THEN
                  dU_Try(iFP,iX) = U_FP(iFP,iX) - U_Base(iFP,iX)
                ELSE
                  dU_Try(iFP,iX) = Zero
                END IF
              END DO
              T_Guess(iX)         = RecT
              T(iX)               = RecT
              HasGuessT(iX)       = .TRUE.
              StepPointError(iX)  = 0
              StepPhaseActive(iX) = 2
            END IF
            CYCLE
          END IF

          WorkCounts(iWork_AdmissibilityRejections,iX) = WorkCounts(iWork_AdmissibilityRejections,iX) + 1
          StepFrac = StepFraction(iX)
          NextFrac = Half * StepFrac
          IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. .NOT. AnyChanged ) THEN
            StepPointError(iX)  = 2
            StepPhaseActive(iX) = -1
          ELSE
            StepFraction(iX)   = NextFrac
            StepPointError(iX) = 0
            nPhaseActive       = nPhaseActive + 1
          END IF
        END DO
      END DO

      IF ( iStepPhase == 1 ) THEN
        ! --- GPU Kernel A1-End: Store verified G_FP/F_FP across (iX, iFP) and prepare Phase 2 ---
        ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
        DO iPointCoord = 1, nPointCoords
          iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
          iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
          IF ( StepPhaseActive(iX) /= 2 ) CYCLE
          G_FP(iFP,iX) = U_FP(iFP,iX)
          F_FP(iFP,iX) = dU_Try(iFP,iX)
          IF ( StepWasInitialHistory(iX) ) THEN
            GVEC(iFP,1,iX) = G_FP(iFP,iX)
            FVEC(iFP,1,iX) = F_FP(iFP,iX)
          ELSE
            U_FP(iFP,iX) = U_Base(iFP,iX)
          END IF
        END DO

        nNeedAnderson = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedAnderson )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedAnderson )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 2 ) CYCLE
          IF ( StepWasInitialHistory(iX) ) THEN
            nHistPt(iX)         = 1
            StepPhaseActive(iX) = 0
          ELSE
            StepFailReason(iX)   = iReason_AndersonFailed
            StepKeepMapState(iX) = .FALSE.
            StepPhaseActive(iX)  = 1
            nNeedAnderson        = nNeedAnderson + 1
          END IF
        END DO
        IF ( nNeedAnderson == 0 ) EXIT
      END IF
    END DO

    ! --- GPU Kernel A-Fin: Commit accepted iteration or failure status per point ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE
      IF ( StepPointError(iX) /= 0 ) THEN
        StatusCode(iX)  = StepPointError(iX)
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = StepFailReason(iX)
        PointStatus(iX) = -1
        CYCLE
      END IF
      InitEval(iX)                 = .FALSE.
      IterCount(iX)                = IterCount(iX) + 1
      WorkCounts(iWork_Updates,iX) = WorkCounts(iWork_Updates,iX) + 1
    END DO
#else
    nES = nE_G * nSpecies
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      CandidateT        = T(iX)
      WasInitialHistory = ( nHistPt(iX) == 0 )
      Error             = 0
      FailReason        = iReason_None

      ! Two-phase loop sharing one RecoverPrimitiveNode team-parallel site:
      !   Phase 1 (always): raw-map midpoint admissibility restriction (C2P + EOS) so
      !     G_FP is verified admissible before entering Anderson history
      !     or serving as the Phase-2 anchor.
      !   Phase 2 (when .NOT. WasInitialHistory): constrained Anderson acceleration
      !     anchored at the verified G_FP.
      DO iStepPhase = 1, 2
        IF ( iStepPhase == 1 ) THEN
          FailReason    = iReason_RestrictFailed
          AllowZeroStep = .FALSE.
          UseRawMap     = .TRUE.
          TempGuess     = CandidateT
        ELSE
          FailReason   = iReason_AndersonFailed
          KeepMapState = .FALSE.

          IF ( nHistPt(iX) == nHist_FP ) THEN
            DO iCol = 1, nHist_FP - 1
              DO iFP = 1, nVar_FP
                GVEC(iFP,iCol,iX) = GVEC(iFP,iCol+1,iX)
                FVEC(iFP,iCol,iX) = FVEC(iFP,iCol+1,iX)
              END DO
            END DO
            nHistPt(iX) = nHistPt(iX) - 1
          END IF

          nHistPt(iX)  = nHistPt(iX) + 1
          HistoryIndex = nHistPt(iX)
          DO iFP = 1, nVar_FP
            GVEC(iFP,HistoryIndex,iX) = G_FP(iFP,iX)
            FVEC(iFP,HistoryIndex,iX) = F_FP(iFP,iX)
          END DO
          IF ( HistoryIndex == 1 ) THEN
            DO iFP = 1, nVar_FP
              U_FP(iFP,iX) = G_FP(iFP,iX)
            END DO
            KeepMapState = .TRUE.
          END IF

          IF ( .NOT. KeepMapState ) THEN
            DO iFP = 1, nVar_FP
              Scale_FP(iFP,iX) = Zero
            END DO
            DO iS = 1, nSpecies
              iFirst = ( iS - 1 ) * nE_G + 1
              iLast  = iS * nE_G
              RowMax = Zero
              DO iES = iFirst, iLast
                RowTerm = SQRT( W2_Node(iES,iX) )
                Scale_FP((iES-1)*nConservedMoments + 1, iX) = RowTerm
                RowTerm = RowTerm * dt * Prod(iES,iX) / ( One + dt * Relax(iES,iX) )
                Scale_FP((iES-1)*nConservedMoments + 2, iX) = RowTerm
                IF ( ABS( RowTerm ) > RowMax ) RowMax = ABS( RowTerm )
              END DO
              IF ( RowMax == Zero ) THEN
                ProdNorm = Zero
              ELSE
                RowSumSq = Zero
                DO iES = iFirst, iLast
                  RowTerm  = Scale_FP((iES-1)*nConservedMoments + 2, iX) / RowMax
                  RowSumSq = RowSumSq + RowTerm * RowTerm
                END DO
                ProdNorm = RowMax * SQRT( RowSumSq )
              END IF
              SpScale = MAX( SpeciesScale(iS,iX), ProdNorm )
              DO iES = iFirst, iLast
                RowTerm = SpScale / Scale_FP((iES-1)*nConservedMoments + 1, iX)
                Scale_FP((iES-1)*nConservedMoments+1:iES*nConservedMoments, iX) = RowTerm
              END DO
            END DO

            DO iField = 1, nActiveFamilies
              Scale_FP(FamilyOffset+iField,iX) = MAX( G_Scale(iField,iX), &
                ABS( U_FP(FamilyOffset+iField,iX) ) )
            END DO

            MomScale = MAXVAL( H_Scale(5:7,iX) )
            DO iCol = 1, HistoryIndex
              MomNorm  = ComputeFluxNorm_Scalar( GVEC(MomentumOffset+1:nVar_FP,iCol,iX) )
              MomScale = MAX( MomScale, MomNorm )
              MomNorm  = ComputeFluxNorm_Scalar( FVEC(MomentumOffset+1:nVar_FP,iCol,iX) )
              MomScale = MAX( MomScale, MomNorm )
            END DO
            Scale_FP(MomentumOffset+1:nVar_FP,iX) = MomScale

            DO iFP = 1, nVar_FP
              IF ( Scale_FP(iFP,iX) == Zero ) THEN
                RowMax = Zero
                DO iCol = 1, HistoryIndex
                  IF ( ABS( FVEC(iFP,iCol,iX) ) > RowMax ) RowMax = ABS( FVEC(iFP,iCol,iX) )
                END DO
                IF ( RowMax > Zero ) Scale_FP(iFP,iX) = RowMax
              END IF
            END DO

            CALL SolveLS_FP_Scaled_Point &
              ( nVar_FP, nHist_FP, HistoryIndex, Scale_FP(:,iX), &
                FVEC(:,:,iX), GVEC(:,:,iX), LS_A(:,:,iX), &
                LS_B(:,iX), Alpha_FP(:,iX), dU_Try(:,iX), Error )
            IF ( Error /= 0 ) EXIT

            DO iFP = 1, nVar_FP
              U_Base(iFP,iX) = G_FP(iFP,iX)
              dU_Try(iFP,iX) = Zero
              DO iCol = 1, HistoryIndex - 1
                AlphaCol       = Alpha_FP(iCol,iX)
                dU_Try(iFP,iX) = dU_Try(iFP,iX) &
                               + AlphaCol * ( GVEC(iFP,iCol,iX) - G_FP(iFP,iX) )
              END DO
            END DO

            ! Clamp common Anderson coefficient ray to the native lower flux cone.
            CoefficientFraction = One
            ConeErr             = 0
            DO iES = 1, nES
              iFP0    = nConservedMoments * ( iES - 1 ) + 1
              NF_Base = NF_In(:,iES,iX) + U_Base(iFP0:iFP0+3,iX)
              dNF_Try = dU_Try(iFP0:iFP0+3,iX)
              CALL VectorNorm2_Kernel( 3, NF_Base(2:4), 1, FluxNorm )
              IF ( .NOT. ( NF_Base(1) >= FluxNorm ) ) THEN
                ConeErr = 2
                CYCLE
              END IF

              Margin = NF_Base(1) - FluxNorm
              ScaleT = MAX( MAX( ABS( NF_Base(1) ), ABS( NF_Base(2) ), ABS( NF_Base(3) ), ABS( NF_Base(4) ) ), &
                            MAX( ABS( dNF_Try(1) ), ABS( dNF_Try(2) ), ABS( dNF_Try(3) ), ABS( dNF_Try(4) ) ) )
              IF ( ScaleT == Zero ) CYCLE
              Margin  = Margin  / ScaleT
              NF_Base = NF_Base / ScaleT
              dNF_Try = dNF_Try / ScaleT
              NF_End  = NF_Base + dNF_Try
              CALL VectorNorm2_Kernel( 3, NF_End(2:4), 1, FluxNorm )
              IF ( NF_End(1) >= FluxNorm ) CYCLE

              IF ( NF_Base(3) == Zero .AND. NF_Base(4) == Zero &
                   .AND. dNF_Try(3) == Zero .AND. dNF_Try(4) == Zero ) THEN
                Offsets(1) = NF_Base(1) - NF_Base(2)
                Offsets(2) = NF_Base(1) + NF_Base(2)
                Changes(1) = dNF_Try(1) - dNF_Try(2)
                Changes(2) = dNF_Try(1) + dNF_Try(2)
                DO iC = 1, 2
                  IF ( Changes(iC) < Zero ) &
                    CoefficientFraction = MIN( CoefficientFraction, Offsets(iC) / ( -Changes(iC) ) )
                END DO
              ELSE
                CALL VectorNorm2_Kernel( 3, dNF_Try(2:4), 1, Outward )
                Outward = Outward - dNF_Try(1)
                IF ( Outward > Zero ) CoefficientFraction = MIN( CoefficientFraction, Margin / Outward )
              END IF
            END DO
            IF ( ConeErr /= 0 ) THEN
              Error = ConeErr
              EXIT
            END IF
            IF ( CoefficientFraction > Zero .AND. CoefficientFraction < One ) &
              CoefficientFraction = NEAREST( CoefficientFraction, -One )

            IF ( CoefficientFraction == Zero ) THEN
              DO iFP = 1, nVar_FP
                U_FP(iFP,iX) = G_FP(iFP,iX)
              END DO
              KeepMapState = .TRUE.
            ELSE
              AnyChanged = .FALSE.
              DO iFP = 1, nVar_FP
                dU_Try(iFP,iX) = CoefficientFraction * dU_Try(iFP,iX)
                IF ( U_Base(iFP,iX) + dU_Try(iFP,iX) /= U_Base(iFP,iX) ) AnyChanged = .TRUE.
              END DO
              IF ( .NOT. AnyChanged ) THEN
                DO iFP = 1, nVar_FP
                  U_FP(iFP,iX)   = G_FP(iFP,iX)
                  dU_Try(iFP,iX) = Zero
                END DO
                KeepMapState = .TRUE.
              END IF
            END IF
          END IF

          IF ( KeepMapState ) EXIT
          MapT          = T_Guess(iX)
          AllowZeroStep = .TRUE.
          UseRawMap     = .FALSE.
          TempGuess     = MapT
        END IF

        ! Shared single-call-site admissibility restriction and team-parallel C2P recovery.
        T(iX)         = TempGuess
        StepFrac      = One
        RefLeptonTest = 0
        IF ( AllowZeroStep ) THEN
          CALL ComputeLeptonConservation( nE_G, nSpecies, W2_Node(:,iX), &
                                          U_Base(:,iX), RefLeptonResidual, RefLeptonInventory )
          DO iFamily = 1, nSpecies / 2
            CALL CheckConservation( RefLeptonResidual(iFamily), RefLeptonInventory(iFamily), RefLeptonTest(iFamily), Error )
            IF ( Error /= 0 ) EXIT
          END DO
        END IF

        IF ( Error == 0 ) THEN
          DO
            IF ( UseRawMap .AND. StepFrac == One ) THEN
              DO iFP = 1, nVar_FP
                U_FP(iFP,iX) = G_FP(iFP,iX)
              END DO
            ELSE
              DO iFP = 1, nVar_FP
                U_FP(iFP,iX) = U_Base(iFP,iX) + StepFrac * dU_Try(iFP,iX)
              END DO
            END IF
            WorkCounts(iWork_AdmissibilityProbes,iX) = WorkCounts(iWork_AdmissibilityProbes,iX) + 1
            T(iX) = TempGuess
            Error = 0

            IF ( AllowZeroStep ) THEN
              CALL ComputeLeptonConservation( nE_G, nSpecies, W2_Node(:,iX), &
                                              U_FP(:,iX), LeptonRes, LeptonInv )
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
              TempGuess       = T(iX)
              dY_Matter(1)    = U_FP(FamilyOffset + 1, iX)
              dY_Matter(2)    = U_FP(FamilyOffset + 2, iX)
              dBeta_Matter(1) = U_FP(MomentumOffset + 1, iX)
              dBeta_Matter(2) = U_FP(MomentumOffset + 2, iX)
              dBeta_Matter(3) = U_FP(MomentumOffset + 3, iX)

              dMatter(:,iX)   = Zero
              dLim_Cap(:,iX)  = Zero
              dMatter(1:2,iX) = dY_Matter
              dMatter(4:6,iX) = dBeta_Matter
              Ye(iX)          = Ye_old(iX) - dY_Matter(1)
              Ym(iX)          = Ym_old(iX) - dY_Matter(2)
              Beta_Loc        = V_old(:,iX) - dBeta_Matter
              V(:,iX)         = Beta_Loc
              E(iX)           = Zero
              RecIters        = 0

              CompSum  = Ye(iX) + Ym(iX)
              BetaNorm = ComputeFluxNorm_Scalar( Beta_Loc )
              IF ( Ye(iX) < Ye_Min .OR. Ye(iX) > Ye_Max &
                   .OR. Ym(iX) < Ym_Min .OR. Ym(iX) > Ym_Max &
                   .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max &
                   .OR. .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) THEN
                Error = 1
              ELSE
                EnergyTransfer = Zero
                LimF1 = Zero; LimF2 = Zero; LimF3 = Zero
                LimM4 = Zero; LimM5 = Zero; LimM6 = Zero; LimM7 = Zero
                NodeErr = 0
                DO iES = 1, nES
                  CALL RecoverPrimitiveNode &
                    ( iX, iES, nE_G, DnuMax, Beta_Loc, BetaNorm, dBeta_Matter, MaxRecoveryIterations, &
                      NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, CheckErr )
                  RecIters = RecIters + NodeIters
                  IF ( CheckErr /= 0 ) THEN
                    NodeErr = MAX( NodeErr, CheckErr )
                    CYCLE
                  END IF
                  EnergyTransfer = EnergyTransfer + NodeEnergyChg
                  IF ( NodeLimFam /= Zero ) THEN
                    iS      = ( iES - 1 ) / nE_G + 1
                    iFamily = ( iS + 1 ) / 2
                    IF ( iFamily == 1 ) THEN
                      LimF1 = LimF1 + NodeLimFam
                    ELSE IF ( iFamily == 2 ) THEN
                      LimF2 = LimF2 + NodeLimFam
                    ELSE
                      LimF3 = LimF3 + NodeLimFam
                    END IF
                    LimM4 = LimM4 + NodeLimExch(1)
                    LimM5 = LimM5 + NodeLimExch(2)
                    LimM6 = LimM6 + NodeLimExch(3)
                    LimM7 = LimM7 + NodeLimExch(4)
                  END IF
                END DO
                WorkCounts(iWork_RecoverySteps,iX) = WorkCounts(iWork_RecoverySteps,iX) + RecIters
                Error = NodeErr
                IF ( Error == 0 ) THEN
                  dMatter(3,iX)  = EnergyTransfer
                  dLim_Cap(1,iX) = LimF1
                  dLim_Cap(2,iX) = LimF2
                  dLim_Cap(3,iX) = LimF3
                  dLim_Cap(4,iX) = LimM4
                  dLim_Cap(5,iX) = LimM5
                  dLim_Cap(6,iX) = LimM6
                  dLim_Cap(7,iX) = LimM7
                  E(iX)          = E_old(iX) - EnergyTransfer &
                                 + DOT_PRODUCT( V_old(:,iX), dBeta_Matter ) &
                                 - Half * DOT_PRODUCT( dBeta_Matter, dBeta_Matter )
                  CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
                    ( D_old(iX), E(iX), Ye(iX), Ym(iX), &
                      T(iX), TempGuess, Error )
                ELSE
                  T(iX) = Zero
                END IF
              END IF
              RecT = T(iX)
            END IF

            AnyChanged     = .FALSE.
            AnyStepNonZero = .FALSE.
            DO iFP = 1, nVar_FP
              IF ( U_FP(iFP,iX) /= U_Base(iFP,iX) ) AnyChanged     = .TRUE.
              IF ( dU_Try(iFP,iX) /= Zero )         AnyStepNonZero = .TRUE.
            END DO

            IF ( Error == 0 ) THEN
              IF ( ( .NOT. AnyChanged ) .AND. AnyStepNonZero .AND. .NOT. AllowZeroStep ) THEN
                Error = 2
              ELSE
                DO iFP = 1, nVar_FP
                  IF ( AnyChanged ) THEN
                    dU_Try(iFP,iX) = U_FP(iFP,iX) - U_Base(iFP,iX)
                  ELSE
                    dU_Try(iFP,iX) = Zero
                  END IF
                END DO
                T_Guess(iX)   = RecT
                T(iX)         = RecT
                HasGuessT(iX) = .TRUE.
              END IF
              EXIT
            END IF

            WorkCounts(iWork_AdmissibilityRejections,iX) = WorkCounts(iWork_AdmissibilityRejections,iX) + 1
            NextFrac = Half * StepFrac
            IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. .NOT. AnyChanged ) THEN
              Error = 2
              EXIT
            END IF
            StepFrac = NextFrac
          END DO
        END IF

        IF ( Error /= 0 ) EXIT

        IF ( iStepPhase == 1 ) THEN
          DO iFP = 1, nVar_FP
            G_FP(iFP,iX) = U_FP(iFP,iX)
            F_FP(iFP,iX) = dU_Try(iFP,iX)
            IF ( WasInitialHistory ) THEN
              GVEC(iFP,1,iX) = G_FP(iFP,iX)
              FVEC(iFP,1,iX) = F_FP(iFP,iX)
            ELSE
              U_FP(iFP,iX) = U_Base(iFP,iX)
            END IF
          END DO
          IF ( WasInitialHistory ) THEN
            nHistPt(iX) = 1
            EXIT
          END IF
        ELSE
          EXIT
        END IF
      END DO

      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = FailReason
        PointStatus(iX) = -1
        CYCLE
      END IF

      InitEval(iX)                 = .FALSE.
      IterCount(iX)                = IterCount(iX) + 1
      WorkCounts(iWork_Updates,iX) = WorkCounts(iWork_Updates,iX) + 1
    END DO
#endif
  END SUBROUTINE AdvanceCoupledAnderson_Range


  SUBROUTINE CollectProcessDiagnostics_Host( iX, nE_G, nSpecies )
    ! Host-only optional per-process diagnostic source collection (CollectProcessSources=.TRUE.).
    INTEGER, INTENT(in) :: iX, nE_G, nSpecies

    INTEGER :: iDiagnosticPoint, iMuonPoint, Error

    IF ( .NOT. HasDiagnostics ) RETURN
    iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
    iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
    SourceByProc(:,:,iDiagnosticPoint)           = Zero
    SpecSrcByProc(:,:,:,iDiagnosticPoint) = Zero
    IF ( RatesReady(iX) .AND. ValuesReady(iX) ) THEN
      CALL ComputeCollisionSources_ProcessDiag &
        ( nE_G, nSpecies, Enabled(:,iX), W2_Node(:,iX), W3_Node(:,iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), dDnu_Eq(:,iX), Inu(:,:,iX), &
          Dnu(:,iX), OneMinusDnu(:,iX), &
          Chi(:,iX), Sigma(:,iX), &
          ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
          PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
          FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
          SigmaByProc(:,:,iDiagnosticPoint), &
          SourceByProc(:,:,iDiagnosticPoint), &
          SpecSrcByProc(:,:,:,iDiagnosticPoint), Error )
    END IF
  END SUBROUTINE CollectProcessDiagnostics_Host


  SUBROUTINE FinalizeBalancedPoint( iX, nE_G, nSpecies, CollectProcessSources )
    ! Finalize a single point: append within-stage radiation limiting increments
    ! and (on host only) collect optional per-process diagnostics.
    INTEGER, INTENT(in) :: iX, nE_G, nSpecies
    LOGICAL, INTENT(in) :: CollectProcessSources

    IF ( CollectProcessSources .AND. HasDiagnostics ) THEN
      CALL CollectProcessDiagnostics_Host( iX, nE_G, nSpecies )
    END IF

    IF ( PointStatus(iX) == 2 ) THEN
      dNF_Lim(:,:,iX) = dNF_Lim(:,:,iX) + dNF_Cap(:,:,iX)
      dLim_Moments(:,iX)       = dLim_Moments(:,iX) + dLim_Cap(:,iX)
    END IF
  END SUBROUTINE FinalizeBalancedPoint


  SUBROUTINE RecoverPrimitiveNode &
    ( iX, iES, nE_G, DnuMax, Beta, BetaNorm, dBeta_Matter, MaxRecoveryIterations, &
      NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, Error )
    ! Single energy-species node C2P recovery, energy exchange, and upper-cap
    ! limiting tally shared by RecoverPrimitiveState and team-parallel GPU loops.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES, nE_G, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: DnuMax, Beta(3), BetaNorm, dBeta_Matter(3)
    INTEGER,  INTENT(out) :: NodeIters, Error
    REAL(DP), INTENT(out) :: NodeEnergyChg, NodeLimFam, NodeLimExch(4)

    INTEGER  :: iFP0, NodeErr
    REAL(DP) :: NF_Try(4), FluxNorm, CapFrac, EnergyChg, ChargeSign
    REAL(DP) :: PBefore(3,3), dP_Cap(3,3), dDI_Cap(4), dExch_Cap(4)

    NodeIters     = 0
    NodeEnergyChg = Zero
    NodeLimFam    = Zero
    NodeLimExch   = Zero

    iFP0          = nConservedMoments * ( iES - 1 )
    dNF(1,iES,iX) = U_FP(iFP0 + 1, iX)
    dNF(2,iES,iX) = U_FP(iFP0 + 2, iX)
    dNF(3,iES,iX) = U_FP(iFP0 + 3, iX)
    dNF(4,iES,iX) = U_FP(iFP0 + 4, iX)
    dNF_Cap(:,iES,iX) = Zero

    NF_Try   = NF_In(:,iES,iX) + dNF(:,iES,iX)
    FluxNorm = ComputeFluxNorm_Scalar( NF_Try(2:4) )
    Error    = 2
    IF ( .NOT. ( NF_Try(1) >= FluxNorm ) ) RETURN

    IF ( BetaNorm == Zero .OR. NF_Try(1) == Zero ) THEN
      DI_Uncapped(:,iES,iX) = NF_Try
      NodeIters = 0
      NodeErr   = 0
    ELSE
      CALL RecoverIncoming_TwoMoment( NF_Try, Beta, DnuMax, MaxRecoveryIterations, &
                                      DI_Uncapped(:,iES,iX), NodeIters, NodeErr )
    END IF
    Error = NodeErr
    IF ( Error /= 0 ) RETURN

    FluxNorm = ComputeFluxNorm_Scalar( DI_Uncapped(2:4,iES,iX) )
    Error    = 2
    IF ( .NOT. ( DI_Uncapped(1,iES,iX) >= FluxNorm ) ) RETURN

    dDI(2:4,iES,iX) = DI_Uncapped(2:4,iES,iX) - DI_In(2:4,iES,iX)
    dDI(1,iES,iX)   = dNF(1,iES,iX) - InitC2P_Res(1,iES,iX) &
                    - DOT_PRODUCT( Beta, dDI(2:4,iES,iX) ) &
                    + DOT_PRODUCT( dBeta_Matter, DI_In(2:4,iES,iX) )

    EnergyChg     = dNF(1,iES,iX) - InitC2P_Res(1,iES,iX) &
                  + DOT_PRODUCT( Beta, dDI(2:4,iES,iX) ) &
                  - DOT_PRODUCT( dBeta_Matter, DI_In(2:4,iES,iX) )
    NodeEnergyChg = W3_Node(iES,iX) * EnergyChg

    DI_Capped(:,iES,iX) = DI_Uncapped(:,iES,iX)
    IF ( DI_Uncapped(1,iES,iX) <= DnuMax ) THEN
      Error = 0
      RETURN
    END IF

    CapFrac               = DnuMax / DI_Uncapped(1,iES,iX)
    DI_Capped(1,iES,iX)   = DnuMax
    DI_Capped(2:4,iES,iX) = CapFrac * DI_Uncapped(2:4,iES,iX)
    dDI_Cap(1)            = DnuMax - DI_Uncapped(1,iES,iX)
    dDI_Cap(2:4)          = ( dDI_Cap(1) / DI_Uncapped(1,iES,iX) ) * DI_Uncapped(2:4,iES,iX)

    CALL ComputeMinerboPressure_Scalar( DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), PBefore, Error )
    IF ( Error /= 0 ) RETURN

    dP_Cap            = ( dDI_Cap(1) / DI_Uncapped(1,iES,iX) ) * PBefore
    dNF_Cap(1,iES,iX) = dDI_Cap(1) + DOT_PRODUCT( Beta, dDI_Cap(2:4) )
    dNF_Cap(2,iES,iX) = dDI_Cap(2) &
      + dP_Cap(1,1) * Beta(1) + dP_Cap(1,2) * Beta(2) + dP_Cap(1,3) * Beta(3)
    dNF_Cap(3,iES,iX) = dDI_Cap(3) &
      + dP_Cap(2,1) * Beta(1) + dP_Cap(2,2) * Beta(2) + dP_Cap(2,3) * Beta(3)
    dNF_Cap(4,iES,iX) = dDI_Cap(4) &
      + dP_Cap(3,1) * Beta(1) + dP_Cap(3,2) * Beta(2) + dP_Cap(3,3) * Beta(3)
    dExch_Cap(1)   = dDI_Cap(1) + Two * DOT_PRODUCT( Beta, dDI_Cap(2:4) )
    dExch_Cap(2:4) = dNF_Cap(2:4,iES,iX) + Beta * dDI_Cap(1)

    ChargeSign  = ChargeSign_ES(iES)
    NodeLimFam  = ChargeSign * W2_Node(iES,iX) * dNF_Cap(1,iES,iX)
    NodeLimExch = W3_Node(iES,iX) * dExch_Cap
    Error       = 0
  END SUBROUTINE RecoverPrimitiveNode


  SUBROUTINE RecoverPrimitiveState &
    ( iX, nE_G, nSpecies, DnuMax, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      Ye_Out, Ym_Out, Beta_Out, E_Out, MatterTransfer, CandidateLimitingMoments, LastRecoverySteps, Error )
    ! Recover primitive radiation and matter state (Ye, Ym, V, E) from U_FP(:,iX)
    ! via cold-start original Anderson C2P and exact finite energy conservation
    ! (sec:couplednative). Temperature inversion T(D_In, E_Out, Ye_Out, Ym_Out) is owned
    ! by the caller so each stage has a single EOS inversion site.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: DnuMax, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(out)   :: Ye_Out, Ym_Out, Beta_Out(3), E_Out, MatterTransfer(6), CandidateLimitingMoments(7)
    INTEGER,  INTENT(out)   :: LastRecoverySteps, Error

    INTEGER  :: iES, iS, iFamily, nES, NodeIters, NodeErr
    REAL(DP) :: dY_Matter(2), dBeta_Matter(3), Beta(3), BetaNorm, CompSum
    REAL(DP) :: NodeEnergyChg, NodeLimFam, NodeLimExch(4)

    nES             = nE_G * nSpecies
    dY_Matter(1)    = U_FP(FamilyOffset + 1, iX)
    dY_Matter(2)    = U_FP(FamilyOffset + 2, iX)
    dBeta_Matter(1) = U_FP(MomentumOffset + 1, iX)
    dBeta_Matter(2) = U_FP(MomentumOffset + 2, iX)
    dBeta_Matter(3) = U_FP(MomentumOffset + 3, iX)

    Error                    = 1
    LastRecoverySteps        = 0
    MatterTransfer           = Zero
    Ye_Out                   = Zero
    Ym_Out                   = Zero
    Beta_Out                 = Zero
    E_Out                    = Zero
    CandidateLimitingMoments = Zero

    MatterTransfer(1:2) = dY_Matter
    MatterTransfer(4:6) = dBeta_Matter
    Ye_Out              = Ye_In - dY_Matter(1)
    Ym_Out              = Ym_In - dY_Matter(2)
    Beta                = V_In - dBeta_Matter
    Beta_Out            = Beta

    CompSum  = Ye_Out + Ym_Out
    BetaNorm = ComputeFluxNorm_Scalar( Beta )
    IF ( Ye_Out < Ye_Min .OR. Ye_Out > Ye_Max &
         .OR. Ym_Out < Ym_Min .OR. Ym_Out > Ym_Max &
         .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max ) RETURN
    IF ( .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) RETURN

    DO iES = 1, nES
      CALL RecoverPrimitiveNode &
        ( iX, iES, nE_G, DnuMax, Beta, BetaNorm, dBeta_Matter, MaxRecoveryIterations, &
          NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, NodeErr )
      LastRecoverySteps = LastRecoverySteps + NodeIters
      Error             = NodeErr
      IF ( Error /= 0 ) RETURN
      MatterTransfer(3) = MatterTransfer(3) + NodeEnergyChg
      IF ( NodeLimFam /= Zero ) THEN
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        CandidateLimitingMoments(iFamily) = CandidateLimitingMoments(iFamily) + NodeLimFam
        CandidateLimitingMoments(4:7)     = CandidateLimitingMoments(4:7)     + NodeLimExch
      END IF
    END DO

    E_Out = E_In - MatterTransfer(3) &
      + DOT_PRODUCT( V_In, dBeta_Matter ) - Half * DOT_PRODUCT( dBeta_Matter, dBeta_Matter )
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
    REAL(DP), INTENT(in)  :: NumberWeights(nE_G*nSpecies), StateVec(nVar_FP)
    REAL(DP), INTENT(out) :: LeptonResidual(3), LeptonInventory(3)

    INTEGER  :: iES, iS, iFamily, FamOffset_Loc
    REAL(DP) :: IntChg(2), ChargeSign, dN

    FamOffset_Loc             = nConservedMoments * nE_G * nSpecies
    IntChg             = Zero
    LeptonResidual     = Zero
    LeptonInventory(1) = ABS( StateVec(FamOffset_Loc + 1) )
    LeptonInventory(2) = ABS( StateVec(FamOffset_Loc + 2) )
    LeptonInventory(3) = Zero

    DO iES = 1, nE_G * nSpecies
      iS         = ( iES - 1 ) / nE_G + 1
      iFamily         = ( iS + 1 ) / 2
      ChargeSign = ChargeSign_ES(iES)
      dN         = StateVec( nConservedMoments * ( iES - 1 ) + 1 )
      IF ( iFamily <= nActiveFamilies ) THEN
        IntChg(iFamily) = IntChg(iFamily) + ChargeSign * NumberWeights(iES) * dN
      ELSE
        LeptonResidual(3) = LeptonResidual(3) - ChargeSign * NumberWeights(iES) * dN
      END IF
      LeptonInventory(iFamily) = LeptonInventory(iFamily) + NumberWeights(iES) * ABS( dN )
    END DO
    LeptonResidual(1:2) = StateVec(FamOffset_Loc+1:FamOffset_Loc+2) - IntChg
  END SUBROUTINE ComputeLeptonConservation


  SUBROUTINE ComputeCappedRadiationLoss &
    ( NF_In_Loc, Dnu_Cur, Inu_Cur, P_Cur, Beta, TimeStep, DnuMax, &
      Production, NumberLoss, FluxLoss, ConservedResidual, &
      Dnu_Map_Out, Inu_Map_Out, dDI_Map_Out, Error )
    ! Frozen-coefficient positive capped-loss update (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: NF_In_Loc(4), Dnu_Cur, Inu_Cur(3), P_Cur(3,3), Beta(3)
    REAL(DP), INTENT(in)  :: TimeStep, DnuMax, Production, NumberLoss, FluxLoss, ConservedResidual(4)
    REAL(DP), INTENT(out) :: Dnu_Map_Out, Inu_Map_Out(3), dDI_Map_Out(4)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iComponent
    REAL(DP) :: BetaNorm, FluxNorm, VelRel, NumRHS, NumScale, FluxRHS(3), ImpNumLoss, ImpFluxLoss
    REAL(DP) :: CapFrac, CapFracChg, dDnu, dN_RHS, Margin_Cap
    ! Roundoff tolerance for exact non-negativity of NumRHS at the free-streaming boundary
    ! (|Beta.Inu_Cur| <= |Beta| * Dnu_Cur) and radial lightcone clamping of Inu_Map_Out.
    REAL(DP), PARAMETER :: NumRHSRoundoffFactor       = 16.0_DP
    REAL(DP), PARAMETER :: LightconeRoundoffTolerance = 8.0_DP * EPSILON( One )

    Error           = 1
    Dnu_Map_Out     = Zero
    Inu_Map_Out     = Zero
    dDI_Map_Out = Zero
    IF ( .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    IF ( .NOT. ( Production >= Zero .AND. NumberLoss >= Zero .AND. FluxLoss >= NumberLoss ) ) RETURN
    BetaNorm = ComputeFluxNorm_Scalar( Beta )
    IF ( .NOT. ( BetaNorm < One ) ) RETURN

    Error    = 2
    FluxNorm = ComputeFluxNorm_Scalar( NF_In_Loc(2:4) )
    IF ( .NOT. ( NF_In_Loc(1) >= FluxNorm ) ) RETURN
    FluxNorm = ComputeFluxNorm_Scalar( Inu_Cur )
    IF ( .NOT. ( Dnu_Cur >= FluxNorm ) ) RETURN

    VelRel      = One / ( One + BetaNorm )
    NumRHS      = ( One - VelRel ) * Dnu_Cur &
                  + VelRel * ( NF_In_Loc(1) - DOT_PRODUCT( Beta, Inu_Cur ) + TimeStep * Production )
    NumScale    = Dnu_Cur + NF_In_Loc(1) + TimeStep * Production
    IF ( NumRHS < Zero .AND. -NumRHS <= NumRHSRoundoffFactor * EPSILON( One ) * NumScale ) NumRHS = Zero
    FluxRHS(1)  = ( One - VelRel ) * Inu_Cur(1) + VelRel * ( NF_In_Loc(2) &
                  - ( P_Cur(1,1) * Beta(1) + P_Cur(1,2) * Beta(2) + P_Cur(1,3) * Beta(3) ) )
    FluxRHS(2)  = ( One - VelRel ) * Inu_Cur(2) + VelRel * ( NF_In_Loc(3) &
                  - ( P_Cur(2,1) * Beta(1) + P_Cur(2,2) * Beta(2) + P_Cur(2,3) * Beta(3) ) )
    FluxRHS(3)  = ( One - VelRel ) * Inu_Cur(3) + VelRel * ( NF_In_Loc(4) &
                  - ( P_Cur(3,1) * Beta(1) + P_Cur(3,2) * Beta(2) + P_Cur(3,3) * Beta(3) ) )
    ImpNumLoss  = VelRel * TimeStep * NumberLoss
    ImpFluxLoss = VelRel * TimeStep * FluxLoss

    Error = 3
    IF ( .NOT. ( NumRHS >= Zero ) ) RETURN
    IF ( NumRHS <= DnuMax * ( One + ImpNumLoss ) ) THEN
      Dnu_Map_Out = NumRHS / ( One + ImpNumLoss )
    ELSE
      Dnu_Map_Out = DnuMax + ( NumRHS - DnuMax * ( One + ImpNumLoss ) )
    END IF
    IF ( .NOT. IsFiniteDP( Dnu_Map_Out ) .OR. .NOT. ( Dnu_Map_Out >= Zero ) ) RETURN

    CapFrac     = MERGE( DnuMax / Dnu_Map_Out, One, Dnu_Map_Out > DnuMax )
    Inu_Map_Out = FluxRHS / ( One + ImpFluxLoss * CapFrac )
    DO iComponent = 1, 3
      IF ( .NOT. IsFiniteDP( Inu_Map_Out(iComponent) ) ) RETURN
    END DO
    FluxNorm = ComputeFluxNorm_Scalar( Inu_Map_Out )
    IF ( FluxNorm > Dnu_Map_Out ) THEN
      IF ( Dnu_Map_Out > Zero .AND. FluxNorm <= Dnu_Map_Out * ( One + LightconeRoundoffTolerance ) ) THEN
        Inu_Map_Out = ( Dnu_Map_Out / FluxNorm ) * Inu_Map_Out
        FluxNorm    = ComputeFluxNorm_Scalar( Inu_Map_Out )
        IF ( FluxNorm > Dnu_Map_Out ) Inu_Map_Out = NEAREST( Dnu_Map_Out / FluxNorm, -One ) * Inu_Map_Out
        FluxNorm    = ComputeFluxNorm_Scalar( Inu_Map_Out )
      END IF
    END IF
    IF ( .NOT. ( Dnu_Map_Out >= FluxNorm ) ) RETURN

    dN_RHS = -VelRel * ConservedResidual(1)
    Margin_Cap   = DnuMax - Dnu_Cur
    IF ( Dnu_Cur <= DnuMax ) THEN
      dDnu = dN_RHS / ( One + ImpNumLoss )
      IF ( dDnu > Margin_Cap ) dDnu = Margin_Cap + ( dN_RHS - ( One + ImpNumLoss ) * Margin_Cap )
    ELSE
      dDnu = dN_RHS
      IF ( dDnu < Margin_Cap ) dDnu = Margin_Cap + ( dN_RHS - Margin_Cap ) / ( One + ImpNumLoss )
    END IF

    CapFracChg = Zero
    CapFrac    = One
    IF ( Dnu_Cur > DnuMax ) THEN
      IF ( dDnu >= Margin_Cap ) THEN
        CapFrac    = DnuMax / ( Dnu_Cur + dDnu )
        CapFracChg = -( dDnu / ( Dnu_Cur + dDnu ) ) * ( DnuMax / Dnu_Cur )
      ELSE
        CapFracChg = ( Dnu_Cur - DnuMax ) / Dnu_Cur
      END IF
    ELSE IF ( dDnu > Margin_Cap ) THEN
      CapFrac    = DnuMax / ( DnuMax + ( dDnu - Margin_Cap ) )
      CapFracChg = -( dDnu - Margin_Cap ) / ( DnuMax + ( dDnu - Margin_Cap ) )
    END IF

    dDI_Map_Out(1)   = dDnu
    dDI_Map_Out(2:4) = -VelRel * ( ConservedResidual(2:4) + TimeStep * FluxLoss * CapFracChg * Inu_Cur ) &
                           / ( One + ImpFluxLoss * CapFrac )
    DO iComponent = 1, 4
      IF ( .NOT. IsFiniteDP( dDI_Map_Out(iComponent) ) ) RETURN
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
      ! Since CMag <= LocL and -LocQ <= LocL - CMag imply Disc >= (1 - 2*CMag/LocL)^2 >= 0,
      ! a tiny negative Disc is pure floating-point roundoff at the double root.
      IF ( Disc < Zero .AND. Disc >= -16.0_DP * EPSILON( One ) ) Disc = Zero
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
      UseMaterialResponse, ChargeWeightIn, MatterWeightIn, MaterialChange, ActiveSlope, &
      Breakpoint, ChargeValue, ChargeSlope_Out, BreakpointNode, BreakpointAtCap, Error )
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
    REAL(DP), INTENT(in)    :: ChargeWeightIn, MatterWeightIn, MaterialChange
    REAL(DP), INTENT(inout) :: ActiveSlope(nFamilyNodes)
    REAL(DP), INTENT(out)   :: Breakpoint(2*nFamilyNodes+1), ChargeValue(2*nFamilyNodes+1), ChargeSlope_Out(2*nFamilyNodes+2)
    INTEGER,  INTENT(out)   :: BreakpointNode(2*nFamilyNodes+1)
    LOGICAL,  INTENT(out)   :: BreakpointAtCap(2*nFamilyNodes+1)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nBreakpoints, iLocal, iES, iBreak, RefBreak
    INTEGER  :: iStart, iEnd, Parent, Child, SwapNode, PNode
    REAL(DP) :: DnuDirLocal, DnuBefore, DnuAfter, DnuChange, DnuDeparture
    REAL(DP) :: ChargeTerm, LossSlope, MinAbs, ChargeWeight, MatterWeight, SlopeSum, NewSlope
    REAL(DP) :: SwapVal, PVal
    LOGICAL  :: SwapCap, PCap

    Error        = 1
    nBreakpoints = 2 * nFamilyNodes + 1
    IF ( nFamilyNodes < 1 .OR. .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    DO iLocal = 1, nFamilyNodes
      iES = FamilyNodes(iLocal)
      IF ( ABS( ChargeSign_ES(iES) ) /= One .OR. W2_Node(iES,iX) <= Zero &
           .OR. dN_dDnu(iES,iX) <= Zero ) RETURN
      IF ( NodeWeight(iES,iX) < Zero .OR. Dnu_Map(iES,iX) < Zero &
           .OR. Chi(iES,iX) < Zero ) RETURN
    END DO

    ChargeWeight = One
    MatterWeight = Zero
    IF ( UseMaterialResponse ) THEN
      IF ( ChargeWeightIn < Zero .OR. ChargeWeightIn > One &
           .OR. MatterWeightIn < Zero .OR. MatterWeightIn > One ) RETURN
      ChargeWeight = ChargeWeightIn
      MatterWeight = MatterWeightIn
    END IF

    Error = 3
    DO iLocal = 1, nFamilyNodes
      iES = FamilyNodes(iLocal)
      IF ( NodeWeight(iES,iX) == Zero ) THEN
        Breakpoint(2*iLocal-1:2*iLocal)      = Zero
        BreakpointNode(2*iLocal-1:2*iLocal)  = 0
        BreakpointAtCap(2*iLocal-1:2*iLocal) = .FALSE.
        CYCLE
      END IF
      DnuDirLocal = ChargeSign_ES(iES) * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) &
                    / dN_dDnu(iES,iX)
      IF ( .NOT. IsFiniteDP( DnuDirLocal ) .OR. DnuDirLocal == Zero ) RETURN
      Breakpoint(2*iLocal-1)              = -Dnu_Map(iES,iX) / DnuDirLocal
      Breakpoint(2*iLocal)                = ( DnuMax - Dnu_Map(iES,iX) ) / DnuDirLocal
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
      IF ( ChargeSign_ES(iES) < Zero ) THEN
        ActiveSlope(iLocal) = NodeWeight(iES,iX)
        SlopeSum            = SlopeSum + NodeWeight(iES,iX)
      ELSE
        ActiveSlope(iLocal) = Zero
      END IF
    END DO
    ChargeSlope_Out(1) = SlopeSum
    DO iBreak = 1, nBreakpoints
      iLocal = BreakpointNode(iBreak)
      IF ( iLocal == 0 ) THEN
        ChargeSlope_Out(iBreak+1) = SlopeSum
        CYCLE
      END IF
      iES       = FamilyNodes(iLocal)
      LossSlope = TimeStep * Chi(iES,iX) * ( NodeWeight(iES,iX) / dN_dDnu(iES,iX) )
      IF ( UseMaterialResponse ) LossSlope = ChargeWeight * LossSlope
      IF ( BreakpointAtCap(iBreak) ) THEN
        NewSlope = NodeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
      ELSE
        NewSlope = MERGE( NodeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
      END IF
      SlopeSum              = SlopeSum + ( NewSlope - ActiveSlope(iLocal) )
      ActiveSlope(iLocal)   = NewSlope
      ChargeSlope_Out(iBreak+1) = SlopeSum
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
      IF ( NodeWeight(iES,iX) == Zero ) THEN
        DnuDirLocal = Zero
      ELSE
        DnuDirLocal = ChargeSign_ES(iES) * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) &
                      / dN_dDnu(iES,iX)
      END IF
      DnuChange    = MAX( -Dnu_Map(iES,iX), DnuDirLocal * Breakpoint(RefBreak) )
      DnuBefore    = Dnu_Map(iES,iX) + DnuChange
      DnuAfter     = MIN( DnuMax, DnuBefore )
      DnuDeparture = DnuAfter - Dnu_0_Node(iES,iX)
      IF ( DnuBefore > Zero .AND. DnuBefore < DnuMax ) DnuDeparture = dDnu_Eq_Map(iES,iX) + DnuChange
      IF ( UseMaterialResponse ) THEN
        ChargeTerm = dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * DnuChange &
                     + ChargeWeight * ( TimeStep * Chi(iES,iX) * DnuDeparture )
      ELSE
        ChargeTerm = dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * DnuChange &
                     + TimeStep * Chi(iES,iX) * DnuDeparture
      END IF
      ChargeValue(RefBreak) = ChargeValue(RefBreak) + ChargeSign_ES(iES) * W2_Node(iES,iX) * ChargeTerm
    END DO
    IF ( UseMaterialResponse ) ChargeValue(RefBreak) = ChargeValue(RefBreak) - MatterWeight * MaterialChange

    DO iBreak = RefBreak + 1, nBreakpoints
      ChargeValue(iBreak) = ChargeValue(iBreak-1) + ChargeSlope_Out(iBreak) * ( Breakpoint(iBreak) - Breakpoint(iBreak-1) )
    END DO
    DO iBreak = RefBreak - 1, 1, -1
      ChargeValue(iBreak) = ChargeValue(iBreak+1) - ChargeSlope_Out(iBreak+1) * ( Breakpoint(iBreak+1) - Breakpoint(iBreak) )
    END DO

    DO iBreak = 1, nBreakpoints
      IF ( .NOT. IsFiniteDP( ChargeValue(iBreak) ) ) RETURN
    END DO
    DO iBreak = 1, nBreakpoints + 1
      IF ( .NOT. IsFiniteDP( ChargeSlope_Out(iBreak) ) .OR. ChargeSlope_Out(iBreak) < Zero ) RETURN
    END DO
    Error = 0
  END SUBROUTINE BuildLeptonChargePath


  SUBROUTINE InvertLeptonChargePath &
    ( nBreakpoints, Breakpoint, ChargeValue, ChargeSlope_In, RequestedCharge, Increasing, &
      ChargeParameter, InverseSlope, Piece, Error )
    ! Algebraic inversion of monotone piecewise-affine charge path Q(lambda).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nBreakpoints
    REAL(DP), INTENT(in)  :: Breakpoint(nBreakpoints), ChargeValue(nBreakpoints), ChargeSlope_In(nBreakpoints+1), RequestedCharge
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
    IF ( ChargeSlope_In(Piece+1) == Zero ) THEN
      IF ( RequestedCharge /= ChargeValue(RefBreak) ) RETURN
      ChargeParameter = Breakpoint(RefBreak)
    ELSE
      InverseSlope    = One / ChargeSlope_In(Piece+1)
      ChargeParameter = Breakpoint(RefBreak) + ( RequestedCharge - ChargeValue(RefBreak) ) * InverseSlope
    END IF
    Error = 3
    IF ( .NOT. IsFiniteDP( ChargeParameter ) .OR. .NOT. IsFiniteDP( InverseSlope ) ) RETURN
    Error = 0
  END SUBROUTINE InvertLeptonChargePath


  SUBROUTINE InvertFlavorChargePaths &
    ( FamilyCount, Breakpoint, ChargeValue, ChargeSlope_In, MuonChargeWeight, &
      Exchange, IncrementExchange, Lambda, LambdaSlope, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: FamilyCount(nTotalFamilies)
    REAL(DP), INTENT(in)  :: Breakpoint(nBreakpoints_Max,nTotalFamilies)
    REAL(DP), INTENT(in)  :: ChargeValue(nBreakpoints_Max,nTotalFamilies)
    REAL(DP), INTENT(in)  :: ChargeSlope_In(nBreakpoints_Max+1,nTotalFamilies), MuonChargeWeight, Exchange
    LOGICAL,  INTENT(in)  :: IncrementExchange
    REAL(DP), INTENT(out) :: Lambda(2), LambdaSlope(2)
    INTEGER,  INTENT(out) :: Error

    LOGICAL  :: IncrementCharge
    INTEGER  :: iFamily, nBreakpoints, LocPiece
    REAL(DP) :: ReqChg, ChargeDerivative

    DO iFamily = 1, 2
      IncrementCharge = MERGE( .NOT. IncrementExchange, IncrementExchange, iFamily == 2 )
      nBreakpoints = 2 * FamilyCount(iFamily) + 1
      ReqChg  = MERGE( -MuonChargeWeight * Exchange, Exchange, iFamily == 2 )
      CALL InvertLeptonChargePath &
        ( nBreakpoints, Breakpoint(1:nBreakpoints,iFamily), ChargeValue(1:nBreakpoints,iFamily), &
          ChargeSlope_In(1:nBreakpoints+1,iFamily), ReqChg, IncrementCharge, Lambda(iFamily), ChargeDerivative, LocPiece, Error )
      IF ( Error /= 0 ) RETURN
      LambdaSlope(iFamily) = MERGE( -MuonChargeWeight * ChargeDerivative, ChargeDerivative, iFamily == 2 )
    END DO
  END SUBROUTINE InvertFlavorChargePaths

END MODULE TwoMoment_BalancedSolverModule_OrderV
