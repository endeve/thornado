MODULE TwoMoment_BalancedStorageModule_OrderV

  ! Persistent per-point workspace storage, constants, and point I/O accessors
  ! for the conserved-variable Order-V balanced neutrino-matter collision solver
  ! (authoritative design sec:couplednative, sec:coupledmaterialresponse,
  ! sec:coupledandersonfinitebalance, sec:limitedincoming).
  !
  ! Ownership: owns all module-level solver dimensions, public work-counter and
  ! timer indices, host/device allocatable scratch arrays, and point setup /
  ! result-extraction routines. All workspace arrays are allocated unconditionally
  ! with trailing spatial-point index iX so CPU and GPU share one unified
  ! thread-safe solver path.
  !
  ! Dependencies: KindModule, ISO_FORTRAN_ENV, TwoMoment_BalancedCollisionModule_OrderV.

  USE KindModule, ONLY: &
    DP, Zero, One
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeMinerboPressure_Scalar
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    nC, nMaxEnergySpeciesNodes, nCollisionProcesses

  IMPLICIT NONE
  PUBLIC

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
  ! Per-pair, per-node, and per-point unified scratch for SPMD/team-parallel
  ! kernels, reduced per point iX in deterministic ascending order without atomics.
  INTEGER,  ALLOCATABLE :: EnergyPairError(:,:,:), EnergyNodeError(:,:,:), NodeError(:,:)
  INTEGER,  ALLOCATABLE :: NodeIterCount(:,:)
  INTEGER,  ALLOCATABLE :: NeedPrimitiveRecovery(:), NeedC2PCheck(:), NeedPairCorrection(:)
  INTEGER,  ALLOCATABLE :: StepPhaseActive(:), StepFailReason(:), StepPointError(:)
  INTEGER,  ALLOCATABLE :: StepRefLeptonTest(:,:)
  INTEGER,  ALLOCATABLE :: LepErr(:), LepReason(:), LepFamilyCount(:,:), LepFamErr(:,:)
  INTEGER,  ALLOCATABLE :: LepGroupState(:), LepProbeStage(:), LepProbeIdx(:,:), LepBreakFin(:)
  LOGICAL,  ALLOCATABLE :: StepWasInitialHistory(:), StepKeepMapState(:)
  LOGICAL,  ALLOCATABLE :: LepProbeFlags(:,:), FlavorOverflow_Cached(:,:,:)
  REAL(DP), ALLOCATABLE :: NodePartial(:,:,:), NodePartialSum(:,:)
  REAL(DP), ALLOCATABLE :: StepFraction(:), StepTempGuess(:), StepBetaNorm(:)
  REAL(DP), ALLOCATABLE :: StepRefLeptonRes(:,:), StepRefLeptonInv(:,:)
  REAL(DP), ALLOCATABLE :: FlavRowSum(:,:,:,:), FlavorBound_Cached(:,:,:)
  REAL(DP), ALLOCATABLE :: LepMuonWeights(:,:), LepScaledFlavorW(:), LepFamilyCharge(:,:)
  REAL(DP), ALLOCATABLE :: LepSFamily(:,:), LepSrcCorr(:,:), LepChargeParam(:,:)
  REAL(DP), ALLOCATABLE :: LepProbeScalars(:,:), LepSMuTry(:), LepLambda(:,:,:)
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
  !$OMP   EnergyPairError, EnergyNodeError, NodeError, NodePartial, NodePartialSum, &
  !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
  !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
  !$OMP   StepWasInitialHistory, StepKeepMapState, &
  !$OMP   StepFraction, StepTempGuess, StepBetaNorm, &
  !$OMP   StepRefLeptonRes, StepRefLeptonInv, &
  !$OMP   LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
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
  !$ACC   EnergyPairError, EnergyNodeError, NodeError, NodePartial, NodePartialSum, &
  !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
  !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
  !$ACC   StepWasInitialHistory, StepKeepMapState, &
  !$ACC   StepFraction, StepTempGuess, StepBetaNorm, &
  !$ACC   StepRefLeptonRes, StepRefLeptonInv, &
  !$ACC   LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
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

CONTAINS

  PURE SUBROUTINE ComputeOffloadLaunchGeometry( nWork, nTeams, nThreads )
    ! Choose portable (nTeams, nThreads) for flat OpenMP TARGET TEAMS DISTRIBUTE
    ! PARALLEL DO kernels from total work items nWork. Small work sizes (such as
    ! 1D per-point batches with nWork <= 256) use fewer threads per team so work
    ! spreads across compute units instead of collapsing onto a single team, while
    ! large work sizes saturate full 64-lane wavefronts / 32-lane warps.
    INTEGER, INTENT(in)  :: nWork
    INTEGER, INTENT(out) :: nTeams, nThreads

    INTEGER :: nWorkPos

    nWorkPos = MAX( 1, nWork )
    IF ( nWorkPos <= 256 ) THEN
      nThreads = 1
    ELSE IF ( nWorkPos <= 512 ) THEN
      nThreads = 2
    ELSE IF ( nWorkPos <= 1024 ) THEN
      nThreads = 4
    ELSE IF ( nWorkPos <= 2048 ) THEN
      nThreads = 8
    ELSE IF ( nWorkPos <= 4096 ) THEN
      nThreads = 16
    ELSE IF ( nWorkPos <= 8192 ) THEN
      nThreads = 32
    ELSE
      nThreads = 64
    END IF
    nTeams = ( nWorkPos + nThreads - 1 ) / nThreads
  END SUBROUTINE ComputeOffloadLaunchGeometry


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
    ! Integer/logical metadata + unified error and node-partial reduction scratch (41*nES + 8*nE reals)
    RealCount = RealCount + 41_INT64 * nES64 + 8_INT64 * nE64 + 105_INT64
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

    ALLOCATE( EnergyPairError(nE_G,nE_G,nX_P), EnergyNodeError(3,nE_G,nX_P), &
              NodeError(nES,nX_P), NodeIterCount(nES,nX_P), &
              NodePartial(41,nES,nX_P), NodePartialSum(41,nX_P), &
              NeedPrimitiveRecovery(nX_P), NeedC2PCheck(nX_P), NeedPairCorrection(nX_P), &
              StepPhaseActive(nX_P), StepFailReason(nX_P), StepPointError(nX_P), &
              StepRefLeptonTest(nTotalFamilies,nX_P), &
              StepWasInitialHistory(nX_P), StepKeepMapState(nX_P), &
              StepFraction(nX_P), StepTempGuess(nX_P), StepBetaNorm(nX_P), &
              StepRefLeptonRes(nTotalFamilies,nX_P), StepRefLeptonInv(nTotalFamilies,nX_P), &
              LepErr(nX_P), LepReason(nX_P), LepFamilyCount(nTotalFamilies,nX_P), &
              LepFamErr(nTotalFamilies,nX_P), &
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
      DEALLOCATE( EnergyPairError, EnergyNodeError, NodeError, NodeIterCount, &
                  NodePartial, NodePartialSum, &
                  NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
                  StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
                  StepWasInitialHistory, StepKeepMapState, &
                  StepFraction, StepTempGuess, StepBetaNorm, &
                  StepRefLeptonRes, StepRefLeptonInv, &
                  LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
                  LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
                  LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
                  LepProbeScalars, LepSMuTry, LepLambda )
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
    !$OMP   EnergyPairError, EnergyNodeError, NodeError, NodePartial, NodePartialSum, &
    !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$OMP   StepWasInitialHistory, StepKeepMapState, &
    !$OMP   StepFraction, StepTempGuess, StepBetaNorm, &
    !$OMP   StepRefLeptonRes, StepRefLeptonInv, &
    !$OMP   LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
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
    !$ACC   EnergyPairError, EnergyNodeError, NodeError, NodePartial, NodePartialSum, &
    !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$ACC   StepWasInitialHistory, StepKeepMapState, &
    !$ACC   StepFraction, StepTempGuess, StepBetaNorm, &
    !$ACC   StepRefLeptonRes, StepRefLeptonInv, &
    !$ACC   LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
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
    !$OMP   EnergyPairError, EnergyNodeError, NodeError, NodePartial, NodePartialSum, &
    !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$OMP   StepWasInitialHistory, StepKeepMapState, &
    !$OMP   StepFraction, StepTempGuess, StepBetaNorm, &
    !$OMP   StepRefLeptonRes, StepRefLeptonInv, &
    !$OMP   LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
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
    !$ACC   EnergyPairError, EnergyNodeError, NodeError, NodePartial, NodePartialSum, &
    !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
    !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$ACC   StepWasInitialHistory, StepKeepMapState, &
    !$ACC   StepFraction, StepTempGuess, StepBetaNorm, &
    !$ACC   StepRefLeptonRes, StepRefLeptonInv, &
    !$ACC   LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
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
    DEALLOCATE( EnergyPairError, EnergyNodeError, NodeError, NodeIterCount, &
                NodePartial, NodePartialSum, &
                NeedPrimitiveRecovery, NeedC2PCheck, NeedPairCorrection, &
                StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
                StepWasInitialHistory, StepKeepMapState, &
                StepFraction, StepTempGuess, StepBetaNorm, &
                StepRefLeptonRes, StepRefLeptonInv, &
                LepErr, LepReason, LepFamilyCount, LepFamErr, LepGroupState, LepProbeStage, LepProbeIdx, LepBreakFin, &
                LepProbeFlags, FlavorOverflow_Cached, FlavRowSum, FlavorBound_Cached, &
                LepMuonWeights, LepScaledFlavorW, LepFamilyCharge, LepSFamily, LepSrcCorr, LepChargeParam, &
                LepProbeScalars, LepSMuTry, LepLambda )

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


END MODULE TwoMoment_BalancedStorageModule_OrderV
