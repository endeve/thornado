MODULE TwoMoment_BalancedWorkspaceModule_OrderV

  ! Persistent flat device-resident workspace arrays, constants, launch helpers,
  ! and point I/O accessors for the conserved-variable Order-V balanced
  ! neutrino-matter collision solver (authoritative design sec:couplednative,
  ! sec:coupledmaterialresponse, sec:coupledandersonfinitebalance,
  ! sec:limitedincoming).
  !
  ! Ownership: owns all solver dimensions, public work-counter/timer indices,
  ! persistent host/device allocatable scratch arrays (trailing spatial index iX),
  ! and point setup / result-extraction routines. Uses flat module-level arrays
  ! matching TwoMoment_NeutrinoMatterSolverModule (zero derived-type allocatables).
  !
  ! Dependencies: KindModule, ISO_FORTRAN_ENV, TwoMoment_ClosureModule.

  USE KindModule, ONLY: &
    DP, Zero, One
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeMinerboPressure_Scalar

  IMPLICIT NONE
  PUBLIC

  ! Diagnostic process ordering (shared with FLASH-X Config interface).
  INTEGER, PARAMETER :: iC_EmAb = 1, iC_Iso = 2, iC_NNS = 3, iC_NES = 4, &
    iC_Pair = 5, iC_NuPair = 6, iC_Brem = 7, iC_NMS = 8, iC_LFE = 9, iC_LFC = 10, &
    iC_IMD = 11, nC = 11

  ! Physical binary collision process indices (Enabled(1:9)).
  INTEGER, PARAMETER :: iProc_NNS = 1, iProc_NES = 2, iProc_Pair = 3, &
    iProc_NuPair = 4, iProc_Brem = 5, iProc_NMS = 6, iProc_LFE = 7, iProc_LFC = 8, &
    iProc_IMD = 9, nCollisionProcesses = 9
  INTEGER, PARAMETER :: CollisionProcessIndex(nCollisionProcesses) = &
    [ iC_NNS, iC_NES, iC_Pair, iC_NuPair, iC_Brem, iC_NMS, iC_LFE, iC_LFC, iC_IMD ]

  ! Structured rate-array channels.
  INTEGER, PARAMETER :: iScat_NNS = 1, iScat_NES = 2, iScat_NMS = 3, nScatProcesses = 3
  INTEGER, PARAMETER :: ScatProcessID(nScatProcesses) = [ iProc_NNS, iProc_NES, iProc_NMS ]
  INTEGER, PARAMETER :: iPair_Pair = 1, iPair_NuPair = 2, iPair_Brem = 3, nPairProcesses = 3
  INTEGER, PARAMETER :: PairProcessID(nPairProcesses) = [ iProc_Pair, iProc_NuPair, iProc_Brem ]
  INTEGER, PARAMETER :: iFlav_LFE = 1, iFlav_LFC = 2, iFlav_IMD = 3, nFlavProcesses = 3
  INTEGER, PARAMETER :: FlavorProcessID(nFlavProcesses) = [ iProc_LFE, iProc_LFC, iProc_IMD ]

  ! Radiation recovery, matter-transfer, and thermal state indices.
  INTEGER, PARAMETER :: RadiationRecoveryAnderson = 2
  INTEGER, PARAMETER :: iMatterYe = 1, iMatterYm = 2, iMatterEnergy = 3, &
    iMatterV1 = 4, iMatterV2 = 5, iMatterV3 = 6
  INTEGER, PARAMETER :: iThermalT = 1, iThermalYe = 2, iThermalYm = 3

  ! Integer operation and reason codes returned by GPU/CPU solver routines and
  ! decoded to diagnostic strings on the host only via DescribeBalancedStatus.
  INTEGER, PARAMETER :: &
    iStage_None             = 0, &
    iStage_Config           = 1, &
    iStage_MuonMethod       = 2, &
    iStage_Init             = 3, &
    iStage_EOSRecovery      = 4, &
    iStage_EvalCoefficients = 5, &
    iStage_BalancedStage    = 6

  INTEGER, PARAMETER :: &
    iReason_None                   = 0,  &
    iReason_OK                     = 1,  &
    iReason_InvalidInput           = 2,  &
    iReason_EOSRecovery            = 3,  &
    iReason_OutOfDomain            = 4,  &
    iReason_Dnu0Failed             = 5,  &
    iReason_CoefficientsFailed     = 6,  &
    iReason_MuonMethod             = 7,  &
    iReason_IncomingRecovery       = 8,  &
    iReason_InitialRecovery        = 9,  &
    iReason_InitialResidual        = 10, &
    iReason_InitialAccept          = 11, &
    iReason_MapFailed              = 12, &
    iReason_RestrictFailed         = 13, &
    iReason_AndersonFailed         = 14, &
    iReason_BudgetExhausted        = 15, &
    iReason_FinalDiagFailed        = 16, &
    iReason_PrimitiveRecovery      = 17, &
    iReason_ConservationFailed     = 18, &
    iReason_SourceFailed           = 19, &
    iReason_ZeroAdvance            = 20, &
    iReason_LeptonInvert           = 21, &
    iReason_FlavorInvert           = 22, &
    iReason_NumberMomentCorrection = 23, &
    iReason_WorkspaceNotReady      = 24, &
    iReason_InteractionsDisabled   = 25, &
    iReason_Accepted               = 26

  ! sec:acceptanceexact binary64 conservation roundoff allowance (128 * EPSILON(1))
  ! and exact-zero inventory floor in native residual units.
  REAL(DP), PARAMETER :: ConservationRoundoffFactor = 128.0_DP
  REAL(DP), PARAMETER :: ConservationAbsoluteFloor  = 1.0e-300_DP
  ! Minimum relative species norm floor (1% of incoming species norm) for radiation
  ! residual acceptance (design sec:coupledanderson).
  REAL(DP), PARAMETER :: InitialNormScaleFraction   = 0.01_DP

  ! Maximum (nE_G * nSpecies) nodes supported by balanced workspace initialization
  ! (2048 supports up to nE=160, nDOFE=2, nSpecies=6 for spectral convergence tests).
  INTEGER, PARAMETER :: nMaxEnergySpeciesNodes = 2048

  ! Fixed work-counter and host-timer indices.
  INTEGER, PARAMETER, PUBLIC :: &
    iWork_Updates                 = 1,  &
    iWork_CoefficientEvaluations  = 2,  &
    iWork_TargetEvaluations       = 3,  &
    iWork_RecoverySteps           = 4,  &
    iWork_CoefficientCalls        = 5,  &
    iWork_ForwardEOSEvaluations   = 6,  &
    iWork_SourceEvaluations       = 7,  &
    iWork_ConservedMapSolves      = 8,  &
    iWork_AdmissibilityProbes     = 9,  &
    iWork_AdmissibilityRejections = 10, &
    nWorkCounts                   = 10

  INTEGER, PARAMETER, PUBLIC :: &
    iTime_Source        = 1, &
    iTime_ConservedMap  = 2, &
    iTime_Admissibility = 3, &
    iTime_Recovery      = 4, &
    nWorkTimers         = 4

  INTEGER, PARAMETER :: nConservedMoments   = 4
  INTEGER, PARAMETER :: nVectorComponents   = 3
  INTEGER, PARAMETER :: nActiveFamilies     = 2
  INTEGER, PARAMETER :: nTotalFamilies      = 3
  INTEGER, PARAMETER :: nMaxSpecies         = 6
  INTEGER, PARAMETER :: nScatteringChannels = 3
  INTEGER, PARAMETER :: nPairChannels       = 3
  INTEGER, PARAMETER :: nFlavorChannels     = 3

  ! Target GPU team count matching one full CU/SM wave on MI250X (110 CUs) and
  ! A100 (108 SMs), and default OpenMP team width used as the upper bound on
  ! DIST_SCHEDULE chunk sizes (avoiding runtime THREAD_LIMIT, which caps VGPRs
  ! on CCE 21). Sizing nMinFullGPUTeams to ~1 CU wave prevents small/medium
  ! batches (e.g. 200-500 active points) from launching 2-4 serialized waves of
  ! 1-active-lane workgroups and multiplies HBM spill scratch by the wave count.
  INTEGER, PARAMETER :: nMinFullGPUTeams         = 108
  INTEGER, PARAMETER :: nDefaultTeamThreads      = 256

  ! Module-level solver dimensions and read-only node charge sign.
  LOGICAL :: SolverInitialized = .FALSE.
  INTEGER :: nE_G_Mod = 0, nSpecies_Mod = 0, nFamilies_Mod = 0, nES_Mod = 0, nVar_FP = 0
  INTEGER :: nHist_FP = 0, nCol_FP = 0, nX_P_Mod = 0, nMuonPts = 0
  INTEGER :: FamilyOffset = 0, MomentumOffset = 0, MaxFamilyNodes = 0, nBreakpoints_Max = 0
  LOGICAL :: HasDiagnostics = .FALSE.
  ! Host-only chunk-level launch gates set once per chunk in InitializeBalancedPoints_Range
  ! under GPU offload (default conservative values on CPU so OpenMP per-point threads stay race-free).
  LOGICAL :: ChunkHasMuonEmAb = .TRUE., ChunkHasFlavor = .TRUE.
  LOGICAL :: ChunkHasSingleEmAb = .TRUE.
  INTEGER :: ChunkMaxGroupPasses = 2

  REAL(DP), ALLOCATABLE :: ChargeSign_ES(:)

  ! Per-point stage radiation I/O buffers (trailing dimension = iX).
  REAL(DP), ALLOCATABLE :: NF_RawIn(:,:,:), DI_Est(:,:,:)
  REAL(DP), ALLOCATABLE :: W2_Node(:,:), W3_Node(:,:)
  REAL(DP), ALLOCATABLE :: dNF_Lim(:,:,:)

  ! Per-point conserved Anderson state, history, and SolveLS_FP scratch.
  REAL(DP), ALLOCATABLE :: U_FP(:,:), G_FP(:,:), F_FP(:,:), Scale_FP(:,:)
  REAL(DP), ALLOCATABLE :: GVEC(:,:,:), FVEC(:,:,:)
  REAL(DP), ALLOCATABLE :: U_Base(:,:), dU_Try(:,:)
  REAL(DP), ALLOCATABLE :: LS_A(:,:,:), LS_B(:,:), Alpha_FP(:,:)

  ! Per-point spectral radiation, closure, and fixed-point map scratch.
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

  ! Per-point structured collision rate arrays (per-process Scat/Pair gated on
  ! CollectProcessSources; Flavor and TotalFlavScat gated on nSpecies >= 4).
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
  ! BreakMeta packs 2 * BreakNode + MERGE(1, 0, BreakAtCap) so the Shell sort
  ! compares and swaps one integer per breakpoint instead of two arrays.
  INTEGER,  ALLOCATABLE :: FamilyNode(:,:,:), BreakMeta(:,:,:)
  LOGICAL,  ALLOCATABLE :: InSterbenz(:,:)
  REAL(DP), ALLOCATABLE :: NodeDir(:,:), NodeWeight(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_Cap(:,:), dDnu_Eq_Cap(:,:)
  REAL(DP), ALLOCATABLE :: PairWeight(:,:), Dnu_Work(:,:), dDnu_Work(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_Lo(:,:), Dnu_Hi(:,:), dDnu_Seg(:,:)
  REAL(DP), ALLOCATABLE :: dDnu_Eq_Flav(:,:), OneMinusDnu_Flav(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_0_Coeff(:,:,:), CoeffCorr(:,:,:)
  REAL(DP), ALLOCATABLE :: BreakPt(:,:,:), ChargeVal(:,:,:), ChargeSlope(:,:,:)
  REAL(DP), ALLOCATABLE :: FlavBreakPt(:,:)

  ! Per-point iteration control, error reduction, and thermodynamic/result state.
  INTEGER,  ALLOCATABLE :: PointStatus(:), NeedEval(:), StageError(:), IterCount(:)
  INTEGER,  ALLOCATABLE :: EnergyPairError(:,:,:), EnergyNodeError(:,:,:), NodeError(:,:)
  INTEGER,  ALLOCATABLE :: PairErrorCount(:), NodeErrorCount(:)
  INTEGER,  ALLOCATABLE :: NodeIterCount(:,:)
  INTEGER,  ALLOCATABLE :: NeedPrimitiveRecovery(:), NeedC2PCheck(:)
  INTEGER,  ALLOCATABLE :: StepPhaseActive(:), StepFailReason(:), StepPointError(:)
  INTEGER,  ALLOCATABLE :: StepRefLeptonTest(:,:), StepGroupActive(:), StepGroupFamCount(:,:)
  INTEGER,  ALLOCATABLE :: StepFamilyActive(:,:), StepFamilyError(:,:)
  INTEGER,  ALLOCATABLE :: StepRadChanged(:), StepRadNonZero(:)
  REAL(DP), ALLOCATABLE :: StepFamilyResNorm(:,:), StepFamilyDnuSum(:,:)
  LOGICAL,  ALLOCATABLE :: StepWasInitialHistory(:), FlavorOverflow_Cached(:,:,:)
  INTEGER,  ALLOCATABLE :: FlavorProbeMode(:), FlavorBreakAll(:), FlavorBreakFin(:)
  INTEGER,  ALLOCATABLE :: FlavorIdxLo(:), FlavorIdxHi(:), FlavorErr(:)
  LOGICAL,  ALLOCATABLE :: FlavorProbeRight(:), FlavorProbeRightLoc(:)
  LOGICAL,  ALLOCATABLE :: FlavorWriteRef(:), FlavorFoundRoot(:), FlavorEarlyExact(:)
  REAL(DP), ALLOCATABLE :: FlavorE_Min(:), FlavorE_Max(:), FlavorE_Lo(:), FlavorE_Hi(:)
  REAL(DP), ALLOCATABLE :: FlavorE_Try(:), FlavorE_Last(:), FlavorDir(:), FlavorRayStep(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMultLo_e(:), FlavorLeptonMultLo_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMultHi_e(:), FlavorLeptonMultHi_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMultTry_e(:), FlavorLeptonMultTry_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMult_e(:), FlavorLeptonMult_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorCurrLo(:), FlavorCurrHi(:), FlavorCurrTry(:)
  REAL(DP), ALLOCATABLE :: FlavorMuonSrcLo(:), FlavorMuonSrcHi(:), FlavorMuonSrcTry(:)
  REAL(DP), ALLOCATABLE :: NodePartial(:,:,:), NodePartialSum(:,:)
  REAL(DP), ALLOCATABLE :: StepFraction(:), StepTempGuess(:), StepBetaNorm(:)
  REAL(DP), ALLOCATABLE :: StepRefLeptonRes(:,:), StepRefLeptonInv(:,:)
  REAL(DP), ALLOCATABLE :: StepFamChg(:,:), FamilyLeptonMultiplier(:,:)
  REAL(DP), ALLOCATABLE :: StepMuonDestr1(:), StepMuonDestr2(:), StepMuonChgW(:), StepMuonMatW(:)
  REAL(DP), ALLOCATABLE :: StepFlavSrcW(:), StepMuonSrcW(:), StepScaledFlavW(:)
  REAL(DP), ALLOCATABLE :: FlavorBound_Cached(:,:,:)
  INTEGER,  ALLOCATABLE :: nGroups(:), SpeciesGroup(:,:), GroupSpeciesCount(:,:)
  INTEGER,  ALLOCATABLE :: GroupSpecies(:,:,:), nHistPt(:)
  INTEGER,  ALLOCATABLE :: nGroupPasses(:), GroupPass(:,:), PassFamilyGroup(:,:,:), PassFlavorGroup(:,:)
  INTEGER,  ALLOCATABLE :: StatusCode(:), StageCode(:), ReasonCode(:), WorkCounts(:,:)
  INTEGER,  ALLOCATABLE :: RadiationTest(:,:,:), ConservationTest(:,:), SourceTest(:,:)
  LOGICAL,  ALLOCATABLE :: ActiveMatter(:,:), Enabled(:,:), EmAbECIso(:,:), BoundMuon(:)
  LOGICAL,  ALLOCATABLE :: GroupHasPair(:,:), GroupHasFlavor(:,:)
  LOGICAL,  ALLOCATABLE :: HasGuessT(:), InitEval(:), AcceptReady(:), HaveCoeffState(:)
  LOGICAL,  ALLOCATABLE :: HaveMu_e(:), HaveMu_mu(:), HaveMu_np(:), LastHaveMu_mu(:)
  LOGICAL,  ALLOCATABLE :: ReuseNonMuon(:), ReuseMuon(:)
  LOGICAL,  ALLOCATABLE :: ValuesReady(:), Dnu_0_Ready(:), RatesReady(:), ActualCoeffs(:)
  LOGICAL,  ALLOCATABLE :: PreserveIMDProd(:), HasCombined(:)
  LOGICAL,  ALLOCATABLE :: HasAnyScat(:), HasAnyPair(:), HasAnyFlavScat(:)
  REAL(DP), ALLOCATABLE :: D_old(:), T_old(:), Ye_old(:), Ym_old(:), E_old(:), V_old(:,:)
  REAL(DP), ALLOCATABLE :: T(:), Ye(:), Ym(:), E(:), V(:,:)
  REAL(DP), ALLOCATABLE :: T_Guess(:), LastCoeffT(:), LastCoeffYe(:), LastCoeffYm(:)
  REAL(DP), ALLOCATABLE :: LastCoeffYp(:), LastCoeffMu_mu(:)
  REAL(DP), ALLOCATABLE :: Mu_e(:), Mu_mu(:), Mu_n(:), Mu_p(:), MuonPairCap(:)
  REAL(DP), ALLOCATABLE :: kT(:), T_MeV(:), Log10T(:)
  REAL(DP), ALLOCATABLE :: dMatter(:,:), dLim_Moments(:,:), dLim_Cap(:,:)
  REAL(DP), ALLOCATABLE :: InitRadNorm(:,:), FirstRadScale(:,:), FamilySource(:,:)
  REAL(DP), ALLOCATABLE :: SpeciesScale(:,:), RadResNorm(:,:,:)
  REAL(DP), ALLOCATABLE :: H_Res(:,:), H_Scale(:,:), G_Res(:,:), G_Scale(:,:)
  REAL(DP), ALLOCATABLE :: MuonDestr(:,:), ConservedSrc(:,:), SourceInv(:,:)
  REAL(DP), ALLOCATABLE :: SourceByProc(:,:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
  !$OMP   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
  !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics, ChargeSign_ES, &
  !$OMP   NF_RawIn, DI_Est, W2_Node, W3_Node, dNF_Lim, &
  !$OMP   U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
  !$OMP   LS_A, LS_B, Alpha_FP, &
  !$OMP   dNF, Source, dDI, DI_Uncapped, DI_Capped, &
  !$OMP   Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
  !$OMP   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
  !$OMP   Prod, Relax, AngDamp, Damp, RadRes, &
  !$OMP   NF_In, DI_In, InitC2P_Res, &
  !$OMP   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
  !$OMP   dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EqIsZero, &
  !$OMP   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
  !$OMP   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
  !$OMP   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
  !$OMP   SigmaByProc, SpecSrcByProc, &
  !$OMP   FamilyNode, BreakMeta, InSterbenz, &
  !$OMP   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
  !$OMP   PairWeight, Dnu_Work, dDnu_Work, &
  !$OMP   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, OneMinusDnu_Flav, &
  !$OMP   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, ChargeSlope, FlavBreakPt, &
  !$OMP   PointStatus, NeedEval, StageError, IterCount, &
  !$OMP   EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
  !$OMP   NodePartial, NodePartialSum, &
  !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
  !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
  !$OMP   StepGroupActive, StepGroupFamCount, &
  !$OMP   StepFamilyActive, StepFamilyError, StepRadChanged, StepRadNonZero, &
  !$OMP   StepFamilyResNorm, StepFamilyDnuSum, &
  !$OMP   StepWasInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
  !$OMP   FlavorProbeMode, FlavorBreakAll, FlavorBreakFin, FlavorIdxLo, FlavorIdxHi, FlavorErr, &
  !$OMP   FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
  !$OMP   FlavorE_Min, FlavorE_Max, FlavorE_Lo, FlavorE_Hi, FlavorE_Try, FlavorE_Last, &
  !$OMP   FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
  !$OMP   FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
  !$OMP   FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrLo, FlavorCurrHi, FlavorCurrTry, &
  !$OMP   FlavorMuonSrcLo, FlavorMuonSrcHi, FlavorMuonSrcTry, &
  !$OMP   StepFraction, StepTempGuess, StepBetaNorm, StepRefLeptonRes, StepRefLeptonInv, &
  !$OMP   StepFamChg, FamilyLeptonMultiplier, StepMuonDestr1, StepMuonDestr2, &
  !$OMP   StepMuonChgW, StepMuonMatW, StepFlavSrcW, StepMuonSrcW, StepScaledFlavW, &
  !$OMP   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
  !$OMP   nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
  !$OMP   StatusCode, StageCode, ReasonCode, WorkCounts, &
  !$OMP   RadiationTest, ConservationTest, SourceTest, &
  !$OMP   ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
  !$OMP   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
  !$OMP   HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
  !$OMP   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
  !$OMP   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
  !$OMP   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
  !$OMP   T, Ye, Ym, E, V, &
  !$OMP   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
  !$OMP   Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
  !$OMP   kT, T_MeV, Log10T, &
  !$OMP   dMatter, dLim_Moments, dLim_Cap, &
  !$OMP   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
  !$OMP   H_Res, H_Scale, G_Res, G_Scale, &
  !$OMP   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
  !$ACC   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
  !$ACC   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics, ChargeSign_ES, &
  !$ACC   NF_RawIn, DI_Est, W2_Node, W3_Node, dNF_Lim, &
  !$ACC   U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
  !$ACC   LS_A, LS_B, Alpha_FP, &
  !$ACC   dNF, Source, dDI, DI_Uncapped, DI_Capped, &
  !$ACC   Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
  !$ACC   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
  !$ACC   Prod, Relax, AngDamp, Damp, RadRes, &
  !$ACC   NF_In, DI_In, InitC2P_Res, &
  !$ACC   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
  !$ACC   dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EqIsZero, &
  !$ACC   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
  !$ACC   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
  !$ACC   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
  !$ACC   SigmaByProc, SpecSrcByProc, &
  !$ACC   FamilyNode, BreakMeta, InSterbenz, &
  !$ACC   NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
  !$ACC   PairWeight, Dnu_Work, dDnu_Work, &
  !$ACC   Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, OneMinusDnu_Flav, &
  !$ACC   Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, ChargeSlope, FlavBreakPt, &
  !$ACC   PointStatus, NeedEval, StageError, IterCount, &
  !$ACC   EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
  !$ACC   NodePartial, NodePartialSum, &
  !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
  !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
  !$ACC   StepGroupActive, StepGroupFamCount, &
  !$ACC   StepFamilyActive, StepFamilyError, StepRadChanged, StepRadNonZero, &
  !$ACC   StepFamilyResNorm, StepFamilyDnuSum, &
  !$ACC   StepWasInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
  !$ACC   FlavorProbeMode, FlavorBreakAll, FlavorBreakFin, FlavorIdxLo, FlavorIdxHi, FlavorErr, &
  !$ACC   FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
  !$ACC   FlavorE_Min, FlavorE_Max, FlavorE_Lo, FlavorE_Hi, FlavorE_Try, FlavorE_Last, &
  !$ACC   FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
  !$ACC   FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
  !$ACC   FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrLo, FlavorCurrHi, FlavorCurrTry, &
  !$ACC   FlavorMuonSrcLo, FlavorMuonSrcHi, FlavorMuonSrcTry, &
  !$ACC   StepFraction, StepTempGuess, StepBetaNorm, StepRefLeptonRes, StepRefLeptonInv, &
  !$ACC   StepFamChg, FamilyLeptonMultiplier, StepMuonDestr1, StepMuonDestr2, &
  !$ACC   StepMuonChgW, StepMuonMatW, StepFlavSrcW, StepMuonSrcW, StepScaledFlavW, &
  !$ACC   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
  !$ACC   nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
  !$ACC   StatusCode, StageCode, ReasonCode, WorkCounts, &
  !$ACC   RadiationTest, ConservationTest, SourceTest, &
  !$ACC   ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
  !$ACC   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
  !$ACC   HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
  !$ACC   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
  !$ACC   PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
  !$ACC   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
  !$ACC   T, Ye, Ym, E, V, &
  !$ACC   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
  !$ACC   Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
  !$ACC   kT, T_MeV, Log10T, &
  !$ACC   dMatter, dLim_Moments, dLim_Cap, &
  !$ACC   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
  !$ACC   H_Res, H_Scale, G_Res, G_Scale, &
  !$ACC   MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#endif

CONTAINS

  PURE INTEGER FUNCTION ComputeDistChunkSize( nItems )
    ! Choose the OpenMP DIST_SCHEDULE(STATIC, nChunk) chunk size for flat
    ! TARGET TEAMS DISTRIBUTE PARALLEL DO loops WITHOUT runtime THREAD_LIMIT.
    ! For small 1D batches (nItems <= nMinFullGPUTeams = 108), nChunk = 1 puts
    ! one item per team across compute units instead of collapsing onto team 0;
    ! for medium batches, nChunk keeps <= nMinFullGPUTeams teams in a single
    ! CU/SM wave; for large 3D batches, nChunk caps at nDefaultTeamThreads = 256.
    INTEGER, INTENT(in) :: nItems

    INTEGER :: nPos

    nPos = MAX( 1, nItems )
    ComputeDistChunkSize = MIN( nDefaultTeamThreads, &
      MAX( 1, ( nPos + nMinFullGPUTeams - 1 ) / nMinFullGPUTeams ) )
  END FUNCTION ComputeDistChunkSize


  PURE INTEGER FUNCTION ComputeDistTeamCount( nItems, nChunk )
    ! Choose the OpenMP NUM_TEAMS count matching DIST_SCHEDULE(STATIC, nChunk).
    INTEGER, INTENT(in) :: nItems, nChunk

    INTEGER :: nPos, nChunkPos

    nPos      = MAX( 1, nItems )
    nChunkPos = MAX( 1, nChunk )
    ComputeDistTeamCount = ( nPos + nChunkPos - 1 ) / nChunkPos
  END FUNCTION ComputeDistTeamCount


  INTEGER(INT64) FUNCTION EstimateBalancedWorkspaceBytesPerPoint &
    ( nE_G, nSpecies, HistoryLength, CollectProcessSources )
    ! Exact per-point device/host scratch footprint (bytes) of workspace module
    ! arrays for GPU active-pool sizing without hardcoded batch-count limits.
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

    RealCount = ( 7_INT64 + 2_INT64 * nHist64 + nCol64 ) * nVar64 + nHist64
    RealCount = RealCount + ( 12_INT64 * 4_INT64 + 2_INT64 * 3_INT64 + 21_INT64 ) * nES64
    RealCount = RealCount + 2_INT64 * nE64 * nE64 * ( nS64 + nF64 )
    RealCount = RealCount + 3_INT64 * ( 3_INT64 * nBreak64 + 1_INT64 ) + 169_INT64
    IF ( nSpecies >= 4 ) THEN
      RealCount = RealCount + 16_INT64 * nE64 * nE64 + 11_INT64 * nES64 + 2_INT64 * nBreak64 + 2_INT64
    END IF
    IF ( CollectProcessSources ) THEN
      RealCount = RealCount + 6_INT64 * nE64 * nE64 * ( nS64 + nF64 ) + 5_INT64 * INT( nC, INT64 ) * nES64
    END IF
    RealCount = RealCount + 41_INT64 * nES64 + 91_INT64
    IntCount  = nE64 * nE64 + 3_INT64 * nE64 + 2_INT64 * nES64 + 3_INT64 * nBreak64 + 6_INT64 * nE64 + 315_INT64
    EstimateBalancedWorkspaceBytesPerPoint = 8_INT64 * RealCount + 4_INT64 * IntCount
  END FUNCTION EstimateBalancedWorkspaceBytesPerPoint


  SUBROUTINE InitializeBalancedWorkspace &
    ( nE_G, nSpecies, HistoryLength, nX_P, CollectProcessSources, Error )
    ! Allocate and GPU-map all per-point balanced solver workspace arrays once.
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

    CALL FinalizeBalancedWorkspace()

    nFamilies       = nSpecies / 2
    nVariables      = nConservedMoments * nES + nActiveFamilies + nVectorComponents
    nColumns        = MAX( 1, HistoryLength - 1 )
    MaxFamNodes_Loc = 2 * nE_G
    nBreak          = 2 * MaxFamNodes_Loc + 1
    IF ( CollectProcessSources ) THEN
      nDiagnosticNodes  = nES
      nDiagnosticPoints = nX_P
    ELSE
      nDiagnosticNodes  = 1
      nDiagnosticPoints = 1
    END IF

    ALLOCATE( EnergyPairError(nE_G,nE_G,nX_P), EnergyNodeError(3,nE_G,nX_P), &
              NodeError(nES,nX_P), PairErrorCount(nX_P), NodeErrorCount(nX_P), &
              NodeIterCount(nES,nX_P), &
              NodePartial(nES,41,nX_P), NodePartialSum(41,nX_P), &
              NeedPrimitiveRecovery(nX_P), NeedC2PCheck(nX_P), &
              StepPhaseActive(nX_P), StepFailReason(nX_P), StepPointError(nX_P), &
              StepRefLeptonTest(nTotalFamilies,nX_P), StepGroupActive(nX_P), &
              StepGroupFamCount(nTotalFamilies,nX_P), &
              StepFamilyActive(nTotalFamilies,nX_P), StepFamilyError(nTotalFamilies,nX_P), &
              StepRadChanged(nX_P), StepRadNonZero(nX_P), &
              StepFamilyResNorm(nTotalFamilies,nX_P), StepFamilyDnuSum(nTotalFamilies,nX_P), &
              nGroupPasses(nX_P), GroupPass(nMaxSpecies,nX_P), &
              PassFamilyGroup(nTotalFamilies,2,nX_P), PassFlavorGroup(2,nX_P), &
              StepWasInitialHistory(nX_P), FlavorOverflow_Cached(2,nFlavorChannels,nMuonPoints), &
              FlavorProbeMode(nX_P), FlavorBreakAll(nX_P), FlavorBreakFin(nX_P), &
              FlavorIdxLo(nX_P), FlavorIdxHi(nX_P), FlavorErr(nX_P), &
              FlavorProbeRight(nX_P), FlavorProbeRightLoc(nX_P), FlavorWriteRef(nX_P), &
              FlavorFoundRoot(nX_P), FlavorEarlyExact(nX_P), &
              FlavorE_Min(nX_P), FlavorE_Max(nX_P), FlavorE_Lo(nX_P), FlavorE_Hi(nX_P), &
              FlavorE_Try(nX_P), FlavorE_Last(nX_P), FlavorDir(nX_P), FlavorRayStep(nX_P), &
              FlavorLeptonMultLo_e(nX_P), FlavorLeptonMultLo_mu(nX_P), &
              FlavorLeptonMultHi_e(nX_P), FlavorLeptonMultHi_mu(nX_P), &
              FlavorLeptonMultTry_e(nX_P), FlavorLeptonMultTry_mu(nX_P), &
              FlavorLeptonMult_e(nX_P), FlavorLeptonMult_mu(nX_P), &
              FlavorCurrLo(nX_P), FlavorCurrHi(nX_P), FlavorCurrTry(nX_P), &
              FlavorMuonSrcLo(nX_P), FlavorMuonSrcHi(nX_P), FlavorMuonSrcTry(nX_P), &
              StepFraction(nX_P), StepTempGuess(nX_P), StepBetaNorm(nX_P), &
              StepRefLeptonRes(nTotalFamilies,nX_P), StepRefLeptonInv(nTotalFamilies,nX_P), &
              StepFamChg(nTotalFamilies,nX_P), FamilyLeptonMultiplier(nTotalFamilies,nX_P), &
              StepMuonDestr1(nX_P), StepMuonDestr2(nX_P), StepMuonChgW(nX_P), StepMuonMatW(nX_P), &
              StepFlavSrcW(nX_P), StepMuonSrcW(nX_P), StepScaledFlavW(nX_P), &
              FlavorBound_Cached(2,nFlavorChannels,nMuonPoints), STAT=iStat )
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
      LS_A(nVariables,nColumns,nX_P), LS_B(nVariables,nX_P), Alpha_FP(HistoryLength,nX_P), &
      dNF(4,nES,nX_P), Source(4,nES,nX_P), &
      dDI(4,nES,nX_P), DI_Uncapped(4,nES,nX_P), DI_Capped(4,nES,nX_P), &
      Dnu_Map(nES,nX_P), dNF_Map(4,nES,nX_P), &
      dDnu_Map(nES,nX_P), dF_Map(3,nES,nX_P), dNF_dDnu(4,nES,nX_P), &
      dDnu_Eq_Map(nES,nX_P), dN_dDnu(nES,nX_P), dDnu_Corr(nES,nX_P), &
      dNF_Cap(4,nES,nX_P), &
      Prod(nES,nX_P), Relax(nES,nX_P), AngDamp(nES,nX_P), &
      Damp(4,nES,nX_P), RadRes(4,nES,nX_P), &
      NF_In(4,nES,nX_P), DI_In(4,nES,nX_P), InitC2P_Res(4,nES,nX_P), &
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
      TotalScatGain(nE_G,nE_G,nSpecies,nX_P), TotalScatLoss(nE_G,nE_G,nSpecies,nX_P), &
      TotalPairGain(nE_G,nE_G,nFamilies,nX_P), TotalPairLoss(nE_G,nE_G,nFamilies,nX_P), &
      TotalFlavScatGain(nE_G,nE_G,2,nMuonPoints), TotalFlavScatLoss(nE_G,nE_G,2,nMuonPoints), &
      SigmaByProc(nDiagnosticNodes,nC,nDiagnosticPoints), &
      SpecSrcByProc(4,nDiagnosticNodes,nC,nDiagnosticPoints), &
      ! Trailing spatial index (AoS) on per-point piecewise-affine scratch
      ! arrays so each per-point/per-family sort and binary search walks
      ! contiguous stride-1 cache lines.
      FamilyNode(MaxFamNodes_Loc,nTotalFamilies,nX_P), BreakMeta(nBreak,nTotalFamilies,nX_P), &
      InSterbenz(nES,nX_P), &
      NodeDir(nES,nX_P), NodeWeight(nES,nX_P), Dnu_Cap(nES,nX_P), dDnu_Eq_Cap(nES,nX_P), &
      PairWeight(nES,nX_P), Dnu_Work(nES,nX_P), dDnu_Work(nES,nX_P), &
      Dnu_Lo(nES,nMuonPoints), Dnu_Hi(nES,nMuonPoints), dDnu_Seg(nES,nMuonPoints), &
      dDnu_Eq_Flav(nES,nMuonPoints), OneMinusDnu_Flav(nES,nMuonPoints), &
      Dnu_0_Coeff(3,nES,nMuonPoints), CoeffCorr(3,nES,nMuonPoints), &
      BreakPt(nBreak,nTotalFamilies,nX_P), ChargeVal(nBreak,nTotalFamilies,nX_P), &
      ChargeSlope(nBreak+1,nTotalFamilies,nX_P), FlavBreakPt(2*nBreak+2,nMuonPoints), &
      PointStatus(nX_P), NeedEval(nX_P), StageError(nX_P), IterCount(nX_P), &
      nGroups(nX_P), SpeciesGroup(nMaxSpecies,nX_P), &
      GroupSpeciesCount(nMaxSpecies,nX_P), GroupSpecies(nMaxSpecies,nMaxSpecies,nX_P), &
      nHistPt(nX_P), &
      StatusCode(nX_P), StageCode(nX_P), ReasonCode(nX_P), WorkCounts(nWorkCounts,nX_P), &
      RadiationTest(4,6,nX_P), ConservationTest(7,nX_P), SourceTest(7,nX_P), &
      ActiveMatter(6,nX_P), Enabled(nCollisionProcesses,nX_P), &
      EmAbECIso(4,nX_P), BoundMuon(nX_P), &
      GroupHasPair(nMaxSpecies,nX_P), GroupHasFlavor(nMaxSpecies,nX_P), &
      HasGuessT(nX_P), InitEval(nX_P), AcceptReady(nX_P), HaveCoeffState(nX_P), &
      HaveMu_e(nX_P), HaveMu_mu(nX_P), HaveMu_np(nX_P), LastHaveMu_mu(nX_P), &
      ReuseNonMuon(nX_P), ReuseMuon(nX_P), &
      ValuesReady(nX_P), Dnu_0_Ready(nX_P), RatesReady(nX_P), ActualCoeffs(nX_P), &
      PreserveIMDProd(nX_P), HasCombined(nX_P), &
      HasAnyScat(nX_P), HasAnyPair(nX_P), HasAnyFlavScat(nX_P), &
      D_old(nX_P), T_old(nX_P), Ye_old(nX_P), Ym_old(nX_P), E_old(nX_P), V_old(3,nX_P), &
      T(nX_P), Ye(nX_P), Ym(nX_P), E(nX_P), V(3,nX_P), &
      T_Guess(nX_P), LastCoeffT(nX_P), LastCoeffYe(nX_P), LastCoeffYm(nX_P), &
      LastCoeffYp(nX_P), LastCoeffMu_mu(nX_P), &
      Mu_e(nX_P), Mu_mu(nX_P), Mu_n(nX_P), Mu_p(nX_P), MuonPairCap(nX_P), &
      kT(nX_P), T_MeV(nX_P), Log10T(nX_P), &
      dMatter(6,nX_P), dLim_Moments(7,nX_P), dLim_Cap(7,nX_P), &
      InitRadNorm(6,nX_P), FirstRadScale(6,nX_P), FamilySource(3,nX_P), &
      SpeciesScale(6,nX_P), RadResNorm(4,6,nX_P), &
      H_Res(7,nX_P), H_Scale(7,nX_P), G_Res(7,nX_P), G_Scale(7,nX_P), &
      MuonDestr(2,nX_P), ConservedSrc(7,nX_P), SourceInv(7,nX_P), &
      SourceByProc(7,nC,nDiagnosticPoints), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      DEALLOCATE( EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
                  NodeIterCount, &
                  NodePartial, NodePartialSum, &
                  NeedPrimitiveRecovery, NeedC2PCheck, &
                  StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
                  StepGroupActive, StepGroupFamCount, &
                  StepFamilyActive, StepFamilyError, StepRadChanged, StepRadNonZero, &
                  StepFamilyResNorm, StepFamilyDnuSum, &
                  nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
                  StepWasInitialHistory, FlavorOverflow_Cached, &
                  FlavorProbeMode, FlavorBreakAll, FlavorBreakFin, FlavorIdxLo, FlavorIdxHi, FlavorErr, &
                  FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
                  FlavorE_Min, FlavorE_Max, FlavorE_Lo, FlavorE_Hi, FlavorE_Try, FlavorE_Last, &
                  FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
                  FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
                  FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrLo, FlavorCurrHi, FlavorCurrTry, &
                  FlavorMuonSrcLo, FlavorMuonSrcHi, FlavorMuonSrcTry, &
                  StepFraction, StepTempGuess, StepBetaNorm, StepRefLeptonRes, StepRefLeptonInv, &
                  StepFamChg, FamilyLeptonMultiplier, StepMuonDestr1, StepMuonDestr2, &
                  StepMuonChgW, StepMuonMatW, StepFlavSrcW, StepMuonSrcW, StepScaledFlavW, &
                  FlavorBound_Cached )
      Error = 5
      RETURN
    END IF

    ! Initialize persistent error/matrix scratch once so per-evaluation kernels
    ! never rely on a separate ZeroCollisionMatrix launch.
    EnergyPairError = 0
    EnergyNodeError = 0
    NodeError       = 0
    PairErrorCount  = 0
    NodeErrorCount  = 0
    ScatGain        = Zero
    ScatLoss        = Zero
    PairGain        = Zero
    PairLoss        = Zero
    FlavorGain      = Zero
    FlavorLoss      = Zero
    TotalScatGain   = Zero
    TotalScatLoss   = Zero
    TotalPairGain   = Zero
    TotalPairLoss   = Zero
    TotalFlavScatGain = Zero
    TotalFlavScatLoss = Zero

    DO iES = 1, nES
      iS = ( iES - 1 ) / nE_G + 1
      ChargeSign_ES(iES) = MERGE( One, -One, MOD( iS, 2 ) == 1 )
    END DO

    nE_G_Mod          = nE_G
    nSpecies_Mod      = nSpecies
    nFamilies_Mod     = nFamilies
    nES_Mod           = nES
    nVar_FP           = nVariables
    nHist_FP          = HistoryLength
    nCol_FP           = nColumns
    nX_P_Mod          = nX_P
    nMuonPts          = nMuonPoints
    FamilyOffset      = nConservedMoments * nES
    MomentumOffset    = FamilyOffset + nActiveFamilies
    MaxFamilyNodes    = MaxFamNodes_Loc
    nBreakpoints_Max  = nBreak
    HasDiagnostics    = CollectProcessSources
    SolverInitialized = .TRUE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
    !$OMP   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
    !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: ChargeSign_ES, EnergyPairError, EnergyNodeError, NodeError, &
    !$OMP          PairErrorCount, NodeErrorCount, &
    !$OMP          ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
    !$OMP          TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
    !$OMP          TotalFlavScatGain, TotalFlavScatLoss ) &
    !$OMP MAP( alloc: NF_RawIn, DI_Est, W2_Node, W3_Node, dNF_Lim, &
    !$OMP             U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
    !$OMP             LS_A, LS_B, Alpha_FP, &
    !$OMP             dNF, Source, dDI, DI_Uncapped, DI_Capped, &
    !$OMP             Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
    !$OMP             dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
    !$OMP             Prod, Relax, AngDamp, Damp, RadRes, &
    !$OMP             NF_In, DI_In, InitC2P_Res, &
    !$OMP             Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$OMP             dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EqIsZero, &
    !$OMP             Chi, Sigma, SigmaByProc, SpecSrcByProc, &
    !$OMP             FamilyNode, BreakMeta, InSterbenz, &
    !$OMP             NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$OMP             PairWeight, Dnu_Work, dDnu_Work, &
    !$OMP             Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, OneMinusDnu_Flav, &
    !$OMP             Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, ChargeSlope, FlavBreakPt, &
    !$OMP             PointStatus, NeedEval, StageError, IterCount, &
    !$OMP             NodePartial, NodePartialSum, NodeIterCount, &
    !$OMP             NeedPrimitiveRecovery, NeedC2PCheck, &
    !$OMP             StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$OMP             StepGroupActive, StepGroupFamCount, &
    !$OMP             StepFamilyActive, StepFamilyError, StepRadChanged, StepRadNonZero, &
    !$OMP             StepFamilyResNorm, StepFamilyDnuSum, &
    !$OMP             nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
    !$OMP             StepWasInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
    !$OMP             FlavorProbeMode, FlavorBreakAll, FlavorBreakFin, FlavorIdxLo, FlavorIdxHi, FlavorErr, &
    !$OMP             FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
    !$OMP             FlavorE_Min, FlavorE_Max, FlavorE_Lo, FlavorE_Hi, FlavorE_Try, FlavorE_Last, &
    !$OMP             FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
    !$OMP             FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
    !$OMP             FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrLo, FlavorCurrHi, FlavorCurrTry, &
    !$OMP             FlavorMuonSrcLo, FlavorMuonSrcHi, FlavorMuonSrcTry, &
    !$OMP             StepFraction, StepTempGuess, StepBetaNorm, StepRefLeptonRes, StepRefLeptonInv, &
    !$OMP             StepFamChg, FamilyLeptonMultiplier, StepMuonDestr1, StepMuonDestr2, &
    !$OMP             StepMuonChgW, StepMuonMatW, StepFlavSrcW, StepMuonSrcW, StepScaledFlavW, &
    !$OMP             nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
    !$OMP             StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$OMP             RadiationTest, ConservationTest, SourceTest, &
    !$OMP             ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
    !$OMP             HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$OMP             HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
    !$OMP             ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$OMP             PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
    !$OMP             D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$OMP             T, Ye, Ym, E, V, &
    !$OMP             T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
    !$OMP             Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
    !$OMP             kT, T_MeV, Log10T, &
    !$OMP             dMatter, dLim_Moments, dLim_Cap, &
    !$OMP             InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
    !$OMP             H_Res, H_Scale, G_Res, G_Scale, &
    !$OMP             MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
    !$ACC                nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
    !$ACC                MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
    !$ACC ENTER DATA &
    !$ACC COPYIN( ChargeSign_ES, EnergyPairError, EnergyNodeError, NodeError, &
    !$ACC         PairErrorCount, NodeErrorCount, &
    !$ACC         ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
    !$ACC         TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
    !$ACC         TotalFlavScatGain, TotalFlavScatLoss ) &
    !$ACC CREATE( NF_RawIn, DI_Est, W2_Node, W3_Node, dNF_Lim, &
    !$ACC         U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
    !$ACC         LS_A, LS_B, Alpha_FP, &
    !$ACC         dNF, Source, dDI, DI_Uncapped, DI_Capped, &
    !$ACC         Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
    !$ACC         dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
    !$ACC         Prod, Relax, AngDamp, Damp, RadRes, &
    !$ACC         NF_In, DI_In, InitC2P_Res, &
    !$ACC         Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$ACC         dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EqIsZero, &
    !$ACC         Chi, Sigma, SigmaByProc, SpecSrcByProc, &
    !$ACC         FamilyNode, BreakMeta, InSterbenz, &
    !$ACC         NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$ACC         PairWeight, Dnu_Work, dDnu_Work, &
    !$ACC         Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, OneMinusDnu_Flav, &
    !$ACC         Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, ChargeSlope, FlavBreakPt, &
    !$ACC         PointStatus, NeedEval, StageError, IterCount, &
    !$ACC         NodePartial, NodePartialSum, NodeIterCount, &
    !$ACC         NeedPrimitiveRecovery, NeedC2PCheck, &
    !$ACC         StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
    !$ACC         StepGroupActive, StepGroupFamCount, &
    !$ACC         StepFamilyActive, StepFamilyError, StepRadChanged, StepRadNonZero, &
    !$ACC         StepFamilyResNorm, StepFamilyDnuSum, &
    !$ACC         nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
    !$ACC         StepWasInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
    !$ACC         FlavorProbeMode, FlavorBreakAll, FlavorBreakFin, FlavorIdxLo, FlavorIdxHi, FlavorErr, &
    !$ACC         FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
    !$ACC         FlavorE_Min, FlavorE_Max, FlavorE_Lo, FlavorE_Hi, FlavorE_Try, FlavorE_Last, &
    !$ACC         FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
    !$ACC         FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
    !$ACC         FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrLo, FlavorCurrHi, FlavorCurrTry, &
    !$ACC         FlavorMuonSrcLo, FlavorMuonSrcHi, FlavorMuonSrcTry, &
    !$ACC         StepFraction, StepTempGuess, StepBetaNorm, StepRefLeptonRes, StepRefLeptonInv, &
    !$ACC         StepFamChg, FamilyLeptonMultiplier, StepMuonDestr1, StepMuonDestr2, &
    !$ACC         StepMuonChgW, StepMuonMatW, StepFlavSrcW, StepMuonSrcW, StepScaledFlavW, &
    !$ACC         nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
    !$ACC         StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$ACC         RadiationTest, ConservationTest, SourceTest, &
    !$ACC         ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
    !$ACC         HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$ACC         HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
    !$ACC         ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$ACC         PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
    !$ACC         D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$ACC         T, Ye, Ym, E, V, &
    !$ACC         T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
    !$ACC         Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
    !$ACC         kT, T_MeV, Log10T, &
    !$ACC         dMatter, dLim_Moments, dLim_Cap, &
    !$ACC         InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
    !$ACC         H_Res, H_Scale, G_Res, G_Scale, &
    !$ACC         MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#endif

    Error = 0
  END SUBROUTINE InitializeBalancedWorkspace


  SUBROUTINE FinalizeBalancedWorkspace()
    ! Release all workspace GPU maps and host allocations.
    IF ( SolverInitialized ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: ChargeSign_ES, NF_RawIn, DI_Est, W2_Node, W3_Node, dNF_Lim, &
      !$OMP               U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
      !$OMP               LS_A, LS_B, Alpha_FP, &
      !$OMP               dNF, Source, dDI, DI_Uncapped, DI_Capped, &
      !$OMP               Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
      !$OMP               dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
      !$OMP               Prod, Relax, AngDamp, Damp, RadRes, &
      !$OMP               NF_In, DI_In, InitC2P_Res, &
      !$OMP               Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
      !$OMP               dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EqIsZero, &
      !$OMP               Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
      !$OMP               FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
      !$OMP               TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
      !$OMP               SigmaByProc, SpecSrcByProc, &
      !$OMP               FamilyNode, BreakMeta, InSterbenz, &
      !$OMP               NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
      !$OMP               PairWeight, Dnu_Work, dDnu_Work, &
      !$OMP               Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, OneMinusDnu_Flav, &
      !$OMP               Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, ChargeSlope, FlavBreakPt, &
      !$OMP               PointStatus, NeedEval, StageError, IterCount, &
      !$OMP               EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
      !$OMP               NodePartial, NodePartialSum, &
      !$OMP               NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
      !$OMP               StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
      !$OMP               StepGroupActive, StepGroupFamCount, &
      !$OMP               StepFamilyActive, StepFamilyError, StepRadChanged, StepRadNonZero, &
      !$OMP               StepFamilyResNorm, StepFamilyDnuSum, &
      !$OMP               nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
      !$OMP               StepWasInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
      !$OMP               FlavorProbeMode, FlavorBreakAll, FlavorBreakFin, FlavorIdxLo, FlavorIdxHi, FlavorErr, &
      !$OMP               FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
      !$OMP               FlavorE_Min, FlavorE_Max, FlavorE_Lo, FlavorE_Hi, FlavorE_Try, FlavorE_Last, &
      !$OMP               FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
      !$OMP               FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
      !$OMP               FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrLo, FlavorCurrHi, FlavorCurrTry, &
      !$OMP               FlavorMuonSrcLo, FlavorMuonSrcHi, FlavorMuonSrcTry, &
      !$OMP               StepFraction, StepTempGuess, StepBetaNorm, StepRefLeptonRes, StepRefLeptonInv, &
      !$OMP               StepFamChg, FamilyLeptonMultiplier, StepMuonDestr1, StepMuonDestr2, &
      !$OMP               StepMuonChgW, StepMuonMatW, StepFlavSrcW, StepMuonSrcW, StepScaledFlavW, &
      !$OMP               nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
      !$OMP               StatusCode, StageCode, ReasonCode, WorkCounts, &
      !$OMP               RadiationTest, ConservationTest, SourceTest, &
      !$OMP               ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
      !$OMP               HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
      !$OMP               HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
      !$OMP               ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
      !$OMP               PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      !$OMP               D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
      !$OMP               T, Ye, Ym, E, V, &
      !$OMP               T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
      !$OMP               Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
      !$OMP               kT, T_MeV, Log10T, &
      !$OMP               dMatter, dLim_Moments, dLim_Cap, &
      !$OMP               InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
      !$OMP               H_Res, H_Scale, G_Res, G_Scale, &
      !$OMP               MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA &
      !$ACC DELETE( ChargeSign_ES, NF_RawIn, DI_Est, W2_Node, W3_Node, dNF_Lim, &
      !$ACC         U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
      !$ACC         LS_A, LS_B, Alpha_FP, &
      !$ACC         dNF, Source, dDI, DI_Uncapped, DI_Capped, &
      !$ACC         Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
      !$ACC         dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
      !$ACC         Prod, Relax, AngDamp, Damp, RadRes, &
      !$ACC         NF_In, DI_In, InitC2P_Res, &
      !$ACC         Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
      !$ACC         dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EqIsZero, &
      !$ACC         Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
      !$ACC         FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
      !$ACC         TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
      !$ACC         SigmaByProc, SpecSrcByProc, &
      !$ACC         FamilyNode, BreakMeta, InSterbenz, &
      !$ACC         NodeDir, NodeWeight, Dnu_Cap, dDnu_Eq_Cap, &
      !$ACC         PairWeight, Dnu_Work, dDnu_Work, &
      !$ACC         Dnu_Lo, Dnu_Hi, dDnu_Seg, dDnu_Eq_Flav, OneMinusDnu_Flav, &
      !$ACC         Dnu_0_Coeff, CoeffCorr, BreakPt, ChargeVal, ChargeSlope, FlavBreakPt, &
      !$ACC         PointStatus, NeedEval, StageError, IterCount, &
      !$ACC         EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
      !$ACC         NodePartial, NodePartialSum, &
      !$ACC         NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
      !$ACC         StepPhaseActive, StepFailReason, StepPointError, StepRefLeptonTest, &
      !$ACC         StepGroupActive, StepGroupFamCount, &
      !$ACC         StepFamilyActive, StepFamilyError, StepRadChanged, StepRadNonZero, &
      !$ACC         StepFamilyResNorm, StepFamilyDnuSum, &
      !$ACC         nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
      !$ACC         StepWasInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
      !$ACC         FlavorProbeMode, FlavorBreakAll, FlavorBreakFin, FlavorIdxLo, FlavorIdxHi, FlavorErr, &
      !$ACC         FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
      !$ACC         FlavorE_Min, FlavorE_Max, FlavorE_Lo, FlavorE_Hi, FlavorE_Try, FlavorE_Last, &
      !$ACC         FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
      !$ACC         FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
      !$ACC         FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrLo, FlavorCurrHi, FlavorCurrTry, &
      !$ACC         FlavorMuonSrcLo, FlavorMuonSrcHi, FlavorMuonSrcTry, &
      !$ACC         StepFraction, StepTempGuess, StepBetaNorm, StepRefLeptonRes, StepRefLeptonInv, &
      !$ACC         StepFamChg, FamilyLeptonMultiplier, StepMuonDestr1, StepMuonDestr2, &
      !$ACC         StepMuonChgW, StepMuonMatW, StepFlavSrcW, StepMuonSrcW, StepScaledFlavW, &
      !$ACC         nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, nHistPt, &
      !$ACC         StatusCode, StageCode, ReasonCode, WorkCounts, &
      !$ACC         RadiationTest, ConservationTest, SourceTest, &
      !$ACC         ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
      !$ACC         HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
      !$ACC         HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
      !$ACC         ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
      !$ACC         PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      !$ACC         D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
      !$ACC         T, Ye, Ym, E, V, &
      !$ACC         T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
      !$ACC         Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
      !$ACC         kT, T_MeV, Log10T, &
      !$ACC         dMatter, dLim_Moments, dLim_Cap, &
      !$ACC         InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
      !$ACC         H_Res, H_Scale, G_Res, G_Scale, &
      !$ACC         MuonDestr, ConservedSrc, SourceInv, SourceByProc )
#endif
    END IF

    IF ( ALLOCATED(EnergyPairError) )        DEALLOCATE( EnergyPairError )
    IF ( ALLOCATED(EnergyNodeError) )        DEALLOCATE( EnergyNodeError )
    IF ( ALLOCATED(NodeError) )              DEALLOCATE( NodeError )
    IF ( ALLOCATED(PairErrorCount) )         DEALLOCATE( PairErrorCount )
    IF ( ALLOCATED(NodeErrorCount) )         DEALLOCATE( NodeErrorCount )
    IF ( ALLOCATED(NodeIterCount) )          DEALLOCATE( NodeIterCount )
    IF ( ALLOCATED(NodePartial) )            DEALLOCATE( NodePartial )
    IF ( ALLOCATED(NodePartialSum) )         DEALLOCATE( NodePartialSum )
    IF ( ALLOCATED(NeedPrimitiveRecovery) )  DEALLOCATE( NeedPrimitiveRecovery )
    IF ( ALLOCATED(NeedC2PCheck) )           DEALLOCATE( NeedC2PCheck )
    IF ( ALLOCATED(StepPhaseActive) )        DEALLOCATE( StepPhaseActive )
    IF ( ALLOCATED(StepFailReason) )         DEALLOCATE( StepFailReason )
    IF ( ALLOCATED(StepPointError) )         DEALLOCATE( StepPointError )
    IF ( ALLOCATED(StepRefLeptonTest) )      DEALLOCATE( StepRefLeptonTest )
    IF ( ALLOCATED(StepGroupActive) )        DEALLOCATE( StepGroupActive )
    IF ( ALLOCATED(StepGroupFamCount) )      DEALLOCATE( StepGroupFamCount )
    IF ( ALLOCATED(StepFamilyActive) )       DEALLOCATE( StepFamilyActive )
    IF ( ALLOCATED(StepFamilyError) )        DEALLOCATE( StepFamilyError )
    IF ( ALLOCATED(StepRadChanged) )         DEALLOCATE( StepRadChanged )
    IF ( ALLOCATED(StepRadNonZero) )         DEALLOCATE( StepRadNonZero )
    IF ( ALLOCATED(StepFamilyResNorm) )      DEALLOCATE( StepFamilyResNorm )
    IF ( ALLOCATED(StepFamilyDnuSum) )       DEALLOCATE( StepFamilyDnuSum )
    IF ( ALLOCATED(nGroupPasses) )           DEALLOCATE( nGroupPasses )
    IF ( ALLOCATED(GroupPass) )              DEALLOCATE( GroupPass )
    IF ( ALLOCATED(PassFamilyGroup) )        DEALLOCATE( PassFamilyGroup )
    IF ( ALLOCATED(PassFlavorGroup) )        DEALLOCATE( PassFlavorGroup )
    IF ( ALLOCATED(StepWasInitialHistory) )  DEALLOCATE( StepWasInitialHistory )
    IF ( ALLOCATED(FlavorOverflow_Cached) )  DEALLOCATE( FlavorOverflow_Cached )
    IF ( ALLOCATED(FlavorProbeMode) )        DEALLOCATE( FlavorProbeMode )
    IF ( ALLOCATED(FlavorBreakAll) )         DEALLOCATE( FlavorBreakAll )
    IF ( ALLOCATED(FlavorBreakFin) )         DEALLOCATE( FlavorBreakFin )
    IF ( ALLOCATED(FlavorIdxLo) )            DEALLOCATE( FlavorIdxLo )
    IF ( ALLOCATED(FlavorIdxHi) )            DEALLOCATE( FlavorIdxHi )
    IF ( ALLOCATED(FlavorErr) )              DEALLOCATE( FlavorErr )
    IF ( ALLOCATED(FlavorProbeRight) )       DEALLOCATE( FlavorProbeRight )
    IF ( ALLOCATED(FlavorProbeRightLoc) )    DEALLOCATE( FlavorProbeRightLoc )
    IF ( ALLOCATED(FlavorWriteRef) )         DEALLOCATE( FlavorWriteRef )
    IF ( ALLOCATED(FlavorFoundRoot) )        DEALLOCATE( FlavorFoundRoot )
    IF ( ALLOCATED(FlavorEarlyExact) )       DEALLOCATE( FlavorEarlyExact )
    IF ( ALLOCATED(FlavorE_Min) )            DEALLOCATE( FlavorE_Min )
    IF ( ALLOCATED(FlavorE_Max) )            DEALLOCATE( FlavorE_Max )
    IF ( ALLOCATED(FlavorE_Lo) )             DEALLOCATE( FlavorE_Lo )
    IF ( ALLOCATED(FlavorE_Hi) )             DEALLOCATE( FlavorE_Hi )
    IF ( ALLOCATED(FlavorE_Try) )            DEALLOCATE( FlavorE_Try )
    IF ( ALLOCATED(FlavorE_Last) )           DEALLOCATE( FlavorE_Last )
    IF ( ALLOCATED(FlavorDir) )              DEALLOCATE( FlavorDir )
    IF ( ALLOCATED(FlavorRayStep) )          DEALLOCATE( FlavorRayStep )
    IF ( ALLOCATED(FlavorLeptonMultLo_e) )   DEALLOCATE( FlavorLeptonMultLo_e )
    IF ( ALLOCATED(FlavorLeptonMultLo_mu) )  DEALLOCATE( FlavorLeptonMultLo_mu )
    IF ( ALLOCATED(FlavorLeptonMultHi_e) )   DEALLOCATE( FlavorLeptonMultHi_e )
    IF ( ALLOCATED(FlavorLeptonMultHi_mu) )  DEALLOCATE( FlavorLeptonMultHi_mu )
    IF ( ALLOCATED(FlavorLeptonMultTry_e) )  DEALLOCATE( FlavorLeptonMultTry_e )
    IF ( ALLOCATED(FlavorLeptonMultTry_mu) ) DEALLOCATE( FlavorLeptonMultTry_mu )
    IF ( ALLOCATED(FlavorLeptonMult_e) )     DEALLOCATE( FlavorLeptonMult_e )
    IF ( ALLOCATED(FlavorLeptonMult_mu) )    DEALLOCATE( FlavorLeptonMult_mu )
    IF ( ALLOCATED(FlavorCurrLo) )           DEALLOCATE( FlavorCurrLo )
    IF ( ALLOCATED(FlavorCurrHi) )           DEALLOCATE( FlavorCurrHi )
    IF ( ALLOCATED(FlavorCurrTry) )          DEALLOCATE( FlavorCurrTry )
    IF ( ALLOCATED(FlavorMuonSrcLo) )        DEALLOCATE( FlavorMuonSrcLo )
    IF ( ALLOCATED(FlavorMuonSrcHi) )        DEALLOCATE( FlavorMuonSrcHi )
    IF ( ALLOCATED(FlavorMuonSrcTry) )       DEALLOCATE( FlavorMuonSrcTry )
    IF ( ALLOCATED(StepFraction) )           DEALLOCATE( StepFraction )
    IF ( ALLOCATED(StepTempGuess) )          DEALLOCATE( StepTempGuess )
    IF ( ALLOCATED(StepBetaNorm) )           DEALLOCATE( StepBetaNorm )
    IF ( ALLOCATED(StepRefLeptonRes) )       DEALLOCATE( StepRefLeptonRes )
    IF ( ALLOCATED(StepRefLeptonInv) )       DEALLOCATE( StepRefLeptonInv )
    IF ( ALLOCATED(StepFamChg) )             DEALLOCATE( StepFamChg )
    IF ( ALLOCATED(FamilyLeptonMultiplier) )           DEALLOCATE( FamilyLeptonMultiplier )
    IF ( ALLOCATED(StepMuonDestr1) )         DEALLOCATE( StepMuonDestr1 )
    IF ( ALLOCATED(StepMuonDestr2) )         DEALLOCATE( StepMuonDestr2 )
    IF ( ALLOCATED(StepMuonChgW) )           DEALLOCATE( StepMuonChgW )
    IF ( ALLOCATED(StepMuonMatW) )           DEALLOCATE( StepMuonMatW )
    IF ( ALLOCATED(StepFlavSrcW) )           DEALLOCATE( StepFlavSrcW )
    IF ( ALLOCATED(StepMuonSrcW) )           DEALLOCATE( StepMuonSrcW )
    IF ( ALLOCATED(StepScaledFlavW) )        DEALLOCATE( StepScaledFlavW )
    IF ( ALLOCATED(FlavorBound_Cached) )     DEALLOCATE( FlavorBound_Cached )
    IF ( ALLOCATED(ChargeSign_ES) )          DEALLOCATE( ChargeSign_ES )
    IF ( ALLOCATED(NF_RawIn) )               DEALLOCATE( NF_RawIn )
    IF ( ALLOCATED(DI_Est) )                 DEALLOCATE( DI_Est )
    IF ( ALLOCATED(W2_Node) )                DEALLOCATE( W2_Node )
    IF ( ALLOCATED(W3_Node) )                DEALLOCATE( W3_Node )
    IF ( ALLOCATED(dNF_Lim) )                DEALLOCATE( dNF_Lim )
    IF ( ALLOCATED(U_FP) )                   DEALLOCATE( U_FP )
    IF ( ALLOCATED(G_FP) )                   DEALLOCATE( G_FP )
    IF ( ALLOCATED(F_FP) )                   DEALLOCATE( F_FP )
    IF ( ALLOCATED(Scale_FP) )               DEALLOCATE( Scale_FP )
    IF ( ALLOCATED(GVEC) )                   DEALLOCATE( GVEC )
    IF ( ALLOCATED(FVEC) )                   DEALLOCATE( FVEC )
    IF ( ALLOCATED(U_Base) )                 DEALLOCATE( U_Base )
    IF ( ALLOCATED(dU_Try) )                 DEALLOCATE( dU_Try )
    IF ( ALLOCATED(LS_A) )                   DEALLOCATE( LS_A )
    IF ( ALLOCATED(LS_B) )                   DEALLOCATE( LS_B )
    IF ( ALLOCATED(Alpha_FP) )               DEALLOCATE( Alpha_FP )
    IF ( ALLOCATED(dNF) )                    DEALLOCATE( dNF )
    IF ( ALLOCATED(Source) )                 DEALLOCATE( Source )
    IF ( ALLOCATED(dDI) )                    DEALLOCATE( dDI )
    IF ( ALLOCATED(DI_Uncapped) )            DEALLOCATE( DI_Uncapped )
    IF ( ALLOCATED(DI_Capped) )              DEALLOCATE( DI_Capped )
    IF ( ALLOCATED(Dnu_Map) )                DEALLOCATE( Dnu_Map )
    IF ( ALLOCATED(dNF_Map) )                DEALLOCATE( dNF_Map )
    IF ( ALLOCATED(dDnu_Map) )               DEALLOCATE( dDnu_Map )
    IF ( ALLOCATED(dF_Map) )                 DEALLOCATE( dF_Map )
    IF ( ALLOCATED(dNF_dDnu) )               DEALLOCATE( dNF_dDnu )
    IF ( ALLOCATED(dDnu_Eq_Map) )            DEALLOCATE( dDnu_Eq_Map )
    IF ( ALLOCATED(dN_dDnu) )                DEALLOCATE( dN_dDnu )
    IF ( ALLOCATED(dDnu_Corr) )              DEALLOCATE( dDnu_Corr )
    IF ( ALLOCATED(dNF_Cap) )                DEALLOCATE( dNF_Cap )
    IF ( ALLOCATED(Prod) )                   DEALLOCATE( Prod )
    IF ( ALLOCATED(Relax) )                  DEALLOCATE( Relax )
    IF ( ALLOCATED(AngDamp) )                DEALLOCATE( AngDamp )
    IF ( ALLOCATED(Damp) )                   DEALLOCATE( Damp )
    IF ( ALLOCATED(RadRes) )                 DEALLOCATE( RadRes )
    IF ( ALLOCATED(NF_In) )                  DEALLOCATE( NF_In )
    IF ( ALLOCATED(DI_In) )                  DEALLOCATE( DI_In )
    IF ( ALLOCATED(InitC2P_Res) )            DEALLOCATE( InitC2P_Res )
    IF ( ALLOCATED(Dnu) )                    DEALLOCATE( Dnu )
    IF ( ALLOCATED(OneMinusDnu) )            DEALLOCATE( OneMinusDnu )
    IF ( ALLOCATED(Dnu_0_Node) )             DEALLOCATE( Dnu_0_Node )
    IF ( ALLOCATED(OneMinusDnu_0) )          DEALLOCATE( OneMinusDnu_0 )
    IF ( ALLOCATED(dDnu_Eq) )                DEALLOCATE( dDnu_Eq )
    IF ( ALLOCATED(Inu) )                    DEALLOCATE( Inu )
    IF ( ALLOCATED(Log_F0) )                 DEALLOCATE( Log_F0 )
    IF ( ALLOCATED(Log_OneMinusF0) )         DEALLOCATE( Log_OneMinusF0 )
    IF ( ALLOCATED(EqIsZero) )               DEALLOCATE( EqIsZero )
    IF ( ALLOCATED(Chi) )                    DEALLOCATE( Chi )
    IF ( ALLOCATED(Sigma) )                  DEALLOCATE( Sigma )
    IF ( ALLOCATED(ScatGain) )               DEALLOCATE( ScatGain )
    IF ( ALLOCATED(ScatLoss) )               DEALLOCATE( ScatLoss )
    IF ( ALLOCATED(PairGain) )               DEALLOCATE( PairGain )
    IF ( ALLOCATED(PairLoss) )               DEALLOCATE( PairLoss )
    IF ( ALLOCATED(FlavorGain) )             DEALLOCATE( FlavorGain )
    IF ( ALLOCATED(FlavorLoss) )             DEALLOCATE( FlavorLoss )
    IF ( ALLOCATED(TotalScatGain) )          DEALLOCATE( TotalScatGain )
    IF ( ALLOCATED(TotalScatLoss) )          DEALLOCATE( TotalScatLoss )
    IF ( ALLOCATED(TotalPairGain) )          DEALLOCATE( TotalPairGain )
    IF ( ALLOCATED(TotalPairLoss) )          DEALLOCATE( TotalPairLoss )
    IF ( ALLOCATED(TotalFlavScatGain) )      DEALLOCATE( TotalFlavScatGain )
    IF ( ALLOCATED(TotalFlavScatLoss) )      DEALLOCATE( TotalFlavScatLoss )
    IF ( ALLOCATED(SigmaByProc) )            DEALLOCATE( SigmaByProc )
    IF ( ALLOCATED(SpecSrcByProc) )          DEALLOCATE( SpecSrcByProc )
    IF ( ALLOCATED(FamilyNode) )             DEALLOCATE( FamilyNode )
    IF ( ALLOCATED(BreakMeta) )              DEALLOCATE( BreakMeta )
    IF ( ALLOCATED(InSterbenz) )             DEALLOCATE( InSterbenz )
    IF ( ALLOCATED(NodeDir) )                DEALLOCATE( NodeDir )
    IF ( ALLOCATED(NodeWeight) )             DEALLOCATE( NodeWeight )
    IF ( ALLOCATED(Dnu_Cap) )                DEALLOCATE( Dnu_Cap )
    IF ( ALLOCATED(dDnu_Eq_Cap) )            DEALLOCATE( dDnu_Eq_Cap )
    IF ( ALLOCATED(PairWeight) )             DEALLOCATE( PairWeight )
    IF ( ALLOCATED(Dnu_Work) )               DEALLOCATE( Dnu_Work )
    IF ( ALLOCATED(dDnu_Work) )              DEALLOCATE( dDnu_Work )
    IF ( ALLOCATED(Dnu_Lo) )                 DEALLOCATE( Dnu_Lo )
    IF ( ALLOCATED(Dnu_Hi) )                 DEALLOCATE( Dnu_Hi )
    IF ( ALLOCATED(dDnu_Seg) )               DEALLOCATE( dDnu_Seg )
    IF ( ALLOCATED(dDnu_Eq_Flav) )           DEALLOCATE( dDnu_Eq_Flav )
    IF ( ALLOCATED(OneMinusDnu_Flav) )       DEALLOCATE( OneMinusDnu_Flav )
    IF ( ALLOCATED(Dnu_0_Coeff) )            DEALLOCATE( Dnu_0_Coeff )
    IF ( ALLOCATED(CoeffCorr) )              DEALLOCATE( CoeffCorr )
    IF ( ALLOCATED(BreakPt) )                DEALLOCATE( BreakPt )
    IF ( ALLOCATED(ChargeVal) )              DEALLOCATE( ChargeVal )
    IF ( ALLOCATED(ChargeSlope) )            DEALLOCATE( ChargeSlope )
    IF ( ALLOCATED(FlavBreakPt) )            DEALLOCATE( FlavBreakPt )
    IF ( ALLOCATED(PointStatus) )            DEALLOCATE( PointStatus )
    IF ( ALLOCATED(NeedEval) )               DEALLOCATE( NeedEval )
    IF ( ALLOCATED(StageError) )             DEALLOCATE( StageError )
    IF ( ALLOCATED(IterCount) )              DEALLOCATE( IterCount )
    IF ( ALLOCATED(nGroups) )                DEALLOCATE( nGroups )
    IF ( ALLOCATED(SpeciesGroup) )           DEALLOCATE( SpeciesGroup )
    IF ( ALLOCATED(GroupSpeciesCount) )      DEALLOCATE( GroupSpeciesCount )
    IF ( ALLOCATED(GroupSpecies) )           DEALLOCATE( GroupSpecies )
    IF ( ALLOCATED(nHistPt) )                DEALLOCATE( nHistPt )
    IF ( ALLOCATED(StatusCode) )             DEALLOCATE( StatusCode )
    IF ( ALLOCATED(StageCode) )              DEALLOCATE( StageCode )
    IF ( ALLOCATED(ReasonCode) )             DEALLOCATE( ReasonCode )
    IF ( ALLOCATED(WorkCounts) )             DEALLOCATE( WorkCounts )
    IF ( ALLOCATED(RadiationTest) )          DEALLOCATE( RadiationTest )
    IF ( ALLOCATED(ConservationTest) )       DEALLOCATE( ConservationTest )
    IF ( ALLOCATED(SourceTest) )             DEALLOCATE( SourceTest )
    IF ( ALLOCATED(ActiveMatter) )           DEALLOCATE( ActiveMatter )
    IF ( ALLOCATED(Enabled) )                DEALLOCATE( Enabled )
    IF ( ALLOCATED(EmAbECIso) )              DEALLOCATE( EmAbECIso )
    IF ( ALLOCATED(BoundMuon) )              DEALLOCATE( BoundMuon )
    IF ( ALLOCATED(GroupHasPair) )           DEALLOCATE( GroupHasPair )
    IF ( ALLOCATED(GroupHasFlavor) )         DEALLOCATE( GroupHasFlavor )
    IF ( ALLOCATED(HasGuessT) )              DEALLOCATE( HasGuessT )
    IF ( ALLOCATED(InitEval) )               DEALLOCATE( InitEval )
    IF ( ALLOCATED(AcceptReady) )            DEALLOCATE( AcceptReady )
    IF ( ALLOCATED(HaveCoeffState) )         DEALLOCATE( HaveCoeffState )
    IF ( ALLOCATED(HaveMu_e) )               DEALLOCATE( HaveMu_e )
    IF ( ALLOCATED(HaveMu_mu) )              DEALLOCATE( HaveMu_mu )
    IF ( ALLOCATED(HaveMu_np) )              DEALLOCATE( HaveMu_np )
    IF ( ALLOCATED(LastHaveMu_mu) )          DEALLOCATE( LastHaveMu_mu )
    IF ( ALLOCATED(ReuseNonMuon) )           DEALLOCATE( ReuseNonMuon )
    IF ( ALLOCATED(ReuseMuon) )              DEALLOCATE( ReuseMuon )
    IF ( ALLOCATED(ValuesReady) )            DEALLOCATE( ValuesReady )
    IF ( ALLOCATED(Dnu_0_Ready) )            DEALLOCATE( Dnu_0_Ready )
    IF ( ALLOCATED(RatesReady) )             DEALLOCATE( RatesReady )
    IF ( ALLOCATED(ActualCoeffs) )           DEALLOCATE( ActualCoeffs )
    IF ( ALLOCATED(PreserveIMDProd) )        DEALLOCATE( PreserveIMDProd )
    IF ( ALLOCATED(HasCombined) )            DEALLOCATE( HasCombined )
    IF ( ALLOCATED(HasAnyScat) )             DEALLOCATE( HasAnyScat )
    IF ( ALLOCATED(HasAnyPair) )             DEALLOCATE( HasAnyPair )
    IF ( ALLOCATED(HasAnyFlavScat) )         DEALLOCATE( HasAnyFlavScat )
    IF ( ALLOCATED(D_old) )                  DEALLOCATE( D_old )
    IF ( ALLOCATED(T_old) )                  DEALLOCATE( T_old )
    IF ( ALLOCATED(Ye_old) )                 DEALLOCATE( Ye_old )
    IF ( ALLOCATED(Ym_old) )                 DEALLOCATE( Ym_old )
    IF ( ALLOCATED(E_old) )                  DEALLOCATE( E_old )
    IF ( ALLOCATED(V_old) )                  DEALLOCATE( V_old )
    IF ( ALLOCATED(T) )                      DEALLOCATE( T )
    IF ( ALLOCATED(Ye) )                     DEALLOCATE( Ye )
    IF ( ALLOCATED(Ym) )                     DEALLOCATE( Ym )
    IF ( ALLOCATED(E) )                      DEALLOCATE( E )
    IF ( ALLOCATED(V) )                      DEALLOCATE( V )
    IF ( ALLOCATED(T_Guess) )                DEALLOCATE( T_Guess )
    IF ( ALLOCATED(LastCoeffT) )             DEALLOCATE( LastCoeffT )
    IF ( ALLOCATED(LastCoeffYe) )            DEALLOCATE( LastCoeffYe )
    IF ( ALLOCATED(LastCoeffYm) )            DEALLOCATE( LastCoeffYm )
    IF ( ALLOCATED(LastCoeffYp) )            DEALLOCATE( LastCoeffYp )
    IF ( ALLOCATED(LastCoeffMu_mu) )         DEALLOCATE( LastCoeffMu_mu )
    IF ( ALLOCATED(Mu_e) )                   DEALLOCATE( Mu_e )
    IF ( ALLOCATED(Mu_mu) )                  DEALLOCATE( Mu_mu )
    IF ( ALLOCATED(Mu_n) )                   DEALLOCATE( Mu_n )
    IF ( ALLOCATED(Mu_p) )                   DEALLOCATE( Mu_p )
    IF ( ALLOCATED(MuonPairCap) )            DEALLOCATE( MuonPairCap )
    IF ( ALLOCATED(kT) )                     DEALLOCATE( kT )
    IF ( ALLOCATED(T_MeV) )                  DEALLOCATE( T_MeV )
    IF ( ALLOCATED(Log10T) )                 DEALLOCATE( Log10T )
    IF ( ALLOCATED(dMatter) )                DEALLOCATE( dMatter )
    IF ( ALLOCATED(dLim_Moments) )           DEALLOCATE( dLim_Moments )
    IF ( ALLOCATED(dLim_Cap) )               DEALLOCATE( dLim_Cap )
    IF ( ALLOCATED(InitRadNorm) )            DEALLOCATE( InitRadNorm )
    IF ( ALLOCATED(FirstRadScale) )          DEALLOCATE( FirstRadScale )
    IF ( ALLOCATED(FamilySource) )           DEALLOCATE( FamilySource )
    IF ( ALLOCATED(SpeciesScale) )           DEALLOCATE( SpeciesScale )
    IF ( ALLOCATED(RadResNorm) )             DEALLOCATE( RadResNorm )
    IF ( ALLOCATED(H_Res) )                  DEALLOCATE( H_Res )
    IF ( ALLOCATED(H_Scale) )                DEALLOCATE( H_Scale )
    IF ( ALLOCATED(G_Res) )                  DEALLOCATE( G_Res )
    IF ( ALLOCATED(G_Scale) )                DEALLOCATE( G_Scale )
    IF ( ALLOCATED(MuonDestr) )              DEALLOCATE( MuonDestr )
    IF ( ALLOCATED(ConservedSrc) )           DEALLOCATE( ConservedSrc )
    IF ( ALLOCATED(SourceInv) )              DEALLOCATE( SourceInv )
    IF ( ALLOCATED(SourceByProc) )           DEALLOCATE( SourceByProc )

    SolverInitialized = .FALSE.
    nE_G_Mod          = 0
    nSpecies_Mod      = 0
    nFamilies_Mod     = 0
    nES_Mod           = 0
    nVar_FP           = 0
    nHist_FP          = 0
    nCol_FP           = 0
    nX_P_Mod          = 0
    nMuonPts          = 0
    FamilyOffset      = 0
    MomentumOffset    = 0
    MaxFamilyNodes    = 0
    nBreakpoints_Max  = 0
    HasDiagnostics    = .FALSE.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
    !$OMP   nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
    !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( SolverInitialized, nE_G_Mod, nSpecies_Mod, nFamilies_Mod, nES_Mod, nVar_FP, &
    !$ACC                nHist_FP, nCol_FP, nX_P_Mod, nMuonPts, FamilyOffset, &
    !$ACC                MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
#endif
  END SUBROUTINE FinalizeBalancedWorkspace


  SUBROUTINE SetBalancedPointInput &
    ( iX, Active, D_In, T_In, Ye_In, Ym_In, E_In, V_In, &
      ActiveMatter_In, Enabled_In, EmAbECIso_In, BoundMuon_In )
    ! Populate per-point scalar inputs and masks before solving a batch.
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
      NeedEval(iX)    = 0
      StageError(iX)  = 0
      RETURN
    END IF

    PointStatus(iX)    = 1
    NeedEval(iX)       = 0
    StageError(iX)     = 0
    D_old(iX)          = D_In
    T_old(iX)          = T_In
    Ye_old(iX)         = Ye_In
    Ym_old(iX)         = Ym_In
    E_old(iX)          = E_In
    V_old(:,iX)        = V_In
    ActiveMatter(:,iX) = ActiveMatter_In
    Enabled(:,iX)      = Enabled_In
    EmAbECIso(:,iX)    = EmAbECIso_In
    BoundMuon(iX)      = BoundMuon_In
  END SUBROUTINE SetBalancedPointInput


  SUBROUTINE GetBalancedPointResult &
    ( iX, Accepted, StatusCode_Out, StageCode_Out, ReasonCode_Out, WorkCounts_Out, &
      T_Out, Ye_Out, Ym_Out, E_Out, V_Out, MatterTransfer, &
      LimitingMoments, InitialRadiationNorm, FirstRadiationScale, FamilySource_Out, &
      SpeciesScale_Out, RadiationNorm, RadiationTest_Out, &
      ConservationResidual, ConservationScale, ConservationTest_Out, &
      SourceResidual, SourceScale, SourceTest_Out )
    ! Read full per-point acceptance status, physical state, transfers, and diagnostics.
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
    StatusCode_Out       = StatusCode(iX)
    StageCode_Out        = StageCode(iX)
    ReasonCode_Out       = ReasonCode(iX)
    WorkCounts_Out       = WorkCounts(:,iX)
    T_Out                = T(iX)
    Ye_Out               = Ye(iX)
    Ym_Out               = Ym(iX)
    E_Out                = E(iX)
    V_Out                = V(:,iX)
    MatterTransfer       = dMatter(:,iX)
    LimitingMoments      = dLim_Moments(:,iX)
    InitialRadiationNorm = InitRadNorm(:,iX)
    FirstRadiationScale  = FirstRadScale(:,iX)
    FamilySource_Out     = FamilySource(:,iX)
    SpeciesScale_Out     = SpeciesScale(:,iX)
    RadiationNorm        = RadResNorm(:,:,iX)
    RadiationTest_Out    = RadiationTest(:,:,iX)
    ConservationResidual = H_Res(:,iX)
    ConservationScale    = H_Scale(:,iX)
    ConservationTest_Out = ConservationTest(:,iX)
    SourceResidual       = G_Res(:,iX)
    SourceScale          = G_Scale(:,iX)
    SourceTest_Out       = SourceTest(:,iX)
  END SUBROUTINE GetBalancedPointResult


  SUBROUTINE GetBalancedPointAcceptedResult &
    ( iX, nSpeciesIn, Accepted, StatusCode_Out, UpdatesCount, &
      T_Out, Ye_Out, Ym_Out, E_Out, V_Out, MatterTransfer, &
      LimitingMoments, FirstResOut, FinalResOut )
    ! Lean accepted-point result accessor avoiding failure-diagnostic stack arrays on GPU.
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

    Accepted        = ( PointStatus(iX) == 2 )
    StatusCode_Out  = StatusCode(iX)
    UpdatesCount    = WorkCounts(iWork_Updates,iX)
    T_Out           = T(iX)
    Ye_Out          = Ye(iX)
    Ym_Out          = Ym(iX)
    E_Out           = E(iX)
    V_Out           = V(:,iX)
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

    StatusCode_Out       = StatusCode(iX)
    StageCode_Out        = StageCode(iX)
    ReasonCode_Out       = ReasonCode(iX)
    WorkCounts_Out       = WorkCounts(:,iX)
    RadiationNorm        = RadResNorm(:,:,iX)
    ConservationResidual = H_Res(:,iX)
    ConservationScale    = H_Scale(:,iX)
    ConservationTest_Out = ConservationTest(:,iX)
    SourceResidual       = G_Res(:,iX)
    SourceScale          = G_Scale(:,iX)
    SourceTest_Out       = SourceTest(:,iX)
  END SUBROUTINE GetBalancedPointFailureResult


  SUBROUTINE GetBalancedPointProcessMoments( iX, SourceByProcess )
    ! Host-only accessor for accepted per-process matter-moment source breakdown.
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
    ! Populate one energy-species node of point iX before solving.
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
    DI_Est(1,iES,iX)   = D_Est
    DI_Est(2,iES,iX)   = I1_Ortho
    DI_Est(3,iES,iX)   = I2_Ortho
    DI_Est(4,iES,iX)   = I3_Ortho
    W2_Node(iES,iX)    = NumWeight
    W3_Node(iES,iX)    = EnergyWeight
  END SUBROUTINE SetBalancedNodeMoments


  SUBROUTINE GetBalancedNodeMoments &
    ( iX, iES, OccOut, FluxOut, DepartureOut, TotalConservedIncrement, ConservedInOut )
    ! Read accepted energy-species node outputs (TotalConservedIncrement includes
    ! collision increment plus separately tallied entry/final limiting increments).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES
    REAL(DP), INTENT(out) :: OccOut, FluxOut(3), DepartureOut, TotalConservedIncrement(4), ConservedInOut(4)

    OccOut                  = Dnu(iES,iX)
    FluxOut(1)              = Inu(1,iES,iX)
    FluxOut(2)              = Inu(2,iES,iX)
    FluxOut(3)              = Inu(3,iES,iX)
    DepartureOut            = dDnu_Eq(iES,iX)
    TotalConservedIncrement = dNF(:,iES,iX) + dNF_Lim(:,iES,iX)
    ConservedInOut          = NF_RawIn(:,iES,iX)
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

    iDiagnosticPoint   = MERGE( iX, 1, HasDiagnostics )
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
    Dnu_0_Out         = Dnu_0_Node(:,iX)
    Vacancies         = OneMinusDnu_0(:,iX)
    Chi_Out           = Chi(:,iX)
    IF ( HasDiagnostics ) THEN
      PairGain_Out = PairGain(:,:,:,:,iDiagnosticPoint)
      PairLoss_Out = PairLoss(:,:,:,:,iDiagnosticPoint)
    ELSE
      PairGain_Out = Zero
      PairLoss_Out = Zero
    END IF
    AndersonAlpha = Alpha_FP(:,iX)
  END SUBROUTINE GetBalancedPointDiagnostics


  PURE INTEGER FUNCTION FlavorProcessIDOf( iFlavor ) RESULT( iProcess )
    ! Map structured flavor channel (1..3) to physical binary collision process ID.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iFlavor

    SELECT CASE ( iFlavor )
    CASE ( iFlav_LFE )
      iProcess = iProc_LFE
    CASE ( iFlav_LFC )
      iProcess = iProc_LFC
    CASE ( iFlav_IMD )
      iProcess = iProc_IMD
    CASE DEFAULT
      iProcess = 0
    END SELECT
  END FUNCTION FlavorProcessIDOf


  SUBROUTINE DescribeBalancedStatus( StageCode, ReasonCode, Operation, Reason )
    ! Host-only routine mapping integer StageCode and ReasonCode returned by GPU/CPU
    ! solver procedures to human-readable diagnostic strings for failure reports.
    INTEGER,          INTENT(in)  :: StageCode, ReasonCode
    CHARACTER(LEN=*), INTENT(out) :: Operation, Reason

    SELECT CASE ( StageCode )
    CASE ( iStage_Config )
      Operation = 'configuration'
    CASE ( iStage_MuonMethod )
      Operation = 'method-2 muon EmAb'
    CASE ( iStage_Init )
      Operation = 'balanced solver initialization'
    CASE ( iStage_EOSRecovery )
      Operation = 'existing EOS temperature recovery'
    CASE ( iStage_EvalCoefficients )
      Operation = 'physical EOS, limited target and coefficient evaluation'
    CASE ( iStage_BalancedStage )
      Operation = 'balanced coupled Anderson stage'
    CASE DEFAULT
      Operation = 'balanced coupled Anderson solver'
    END SELECT

    SELECT CASE ( ReasonCode )
    CASE ( iReason_OK )
      Reason = 'Physical equilibrium and collision coefficients evaluated.'
    CASE ( iReason_Accepted )
      Reason = 'Conserved coupled Anderson stage accepted.'
    CASE ( iReason_InteractionsDisabled )
      Reason = 'Interactions disabled; incoming radiation preserved.'
    CASE ( iReason_InvalidInput )
      Reason = 'Invalid or out-of-range stage or workspace extent.'
    CASE ( iReason_EOSRecovery )
      Reason = 'The conserved fluid candidate could not be inverted by the existing EOS routine.'
    CASE ( iReason_OutOfDomain )
      Reason = 'Fluid state is outside the EOS or velocity domain.'
    CASE ( iReason_Dnu0Failed )
      Reason = 'Limited equilibrium evaluation failed.'
    CASE ( iReason_CoefficientsFailed )
      Reason = 'Physical coefficient evaluation failed.'
    CASE ( iReason_MuonMethod )
      Reason = 'The configured muon EmAb method is unsupported by this backend.'
    CASE ( iReason_IncomingRecovery )
      Reason = 'Incoming radiation recovery failed.'
    CASE ( iReason_InitialRecovery )
      Reason = 'Initial primitive radiation and EOS recovery failed.'
    CASE ( iReason_InitialResidual )
      Reason = 'Initial conserved residual evaluation failed.'
    CASE ( iReason_InitialAccept )
      Reason = 'Initial acceptance check failed.'
    CASE ( iReason_MapFailed )
      Reason = 'Conserved fixed-point map evaluation failed.'
    CASE ( iReason_RestrictFailed )
      Reason = 'Primary admissibility restriction failed.'
    CASE ( iReason_AndersonFailed )
      Reason = 'Constrained Anderson update failed.'
    CASE ( iReason_BudgetExhausted )
      Reason = 'Coupled Anderson update or coefficient evaluation budget exhausted.'
    CASE ( iReason_FinalDiagFailed )
      Reason = 'Final per-process collision source diagnostic evaluation failed.'
    CASE ( iReason_PrimitiveRecovery )
      Reason = 'Candidate primitive radiation and EOS recovery failed.'
    CASE ( iReason_ConservationFailed )
      Reason = 'Matter-radiation conservation check failed.'
    CASE ( iReason_SourceFailed )
      Reason = 'Collision source evaluation failed.'
    CASE ( iReason_ZeroAdvance )
      Reason = 'Primary admissibility restriction returned zero advance.'
    CASE ( iReason_LeptonInvert )
      Reason = 'Piecewise-affine lepton charge inversion failed.'
    CASE ( iReason_FlavorInvert )
      Reason = 'Coupled flavor charge inversion failed.'
    CASE ( iReason_NumberMomentCorrection )
      Reason = 'Frozen-coefficient number-moment correction failed.'
    CASE ( iReason_WorkspaceNotReady )
      Reason = 'Balanced solver storage is not initialized for the requested grid.'
    CASE DEFAULT
      Reason = 'Conserved coupled Anderson stage failed.'
    END SELECT
  END SUBROUTINE DescribeBalancedStatus

END MODULE TwoMoment_BalancedWorkspaceModule_OrderV
