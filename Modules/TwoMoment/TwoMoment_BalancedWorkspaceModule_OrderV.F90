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
  ! Moment-naming conventions:
  !   - NF_* : lab-frame conserved radiation moments (N, F1, F2, F3) per (iE,iS) node.
  !   - DI_* : comoving-frame radiation moments (Dnu, Inu1, Inu2, Inu3) per (iE,iS) node.
  !   - dMatterExchange(1:6) : matter exchange increments in radiation-gain sign
  !     (iMatterYe, iMatterYm, iMatterEnergy, iMatterBeta1..3 where iMatterBeta* = V_old - V).
  !
  ! Dependencies: KindModule, ISO_FORTRAN_ENV, TwoMoment_ClosureModule.

  USE KindModule, ONLY: &
    DP, Zero, One
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeMinerboPressure_Scalar, ComputeVectorNorm3_Scalar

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

  ! Radiation recovery, matter-transfer, conserved-balance, reduction-slot,
  ! breakpoint-bound, and thermal state indices.
  INTEGER, PARAMETER :: RadiationRecoveryAnderson = 2
  ! Matter exchange slots in dMatterExchange(1:6,iX) (radiation-gain sign;
  ! iMatterBeta1..3 store V_old - V = momentum transfer per baryon mass).
  INTEGER, PARAMETER :: iMatterYe = 1, iMatterYm = 2, iMatterEnergy = 3, &
    iMatterBeta1 = 4, iMatterBeta2 = 5, iMatterBeta3 = 6
  INTEGER, PARAMETER :: iThermalT = 1, iThermalYe = 2, iThermalYm = 3

  ! 7-component conserved balance vector ordering (differs from Flash-X iQ_* ordering):
  ! (electron lepton, muon lepton, tau lepton, energy, momentum 1..3).
  INTEGER, PARAMETER :: &
    iCons_LeptonE      = 1, &
    iCons_LeptonMu     = 2, &
    iCons_LeptonTau    = 3, &
    iCons_Energy       = 4, &
    iCons_Momentum1    = 5, &
    iCons_Momentum2    = 6, &
    iCons_Momentum3    = 7, &
    nConservedBalances = 7

  ! Per-node reduction slots stored in NodeReductionTerms(iES, 1:nNodePartialSlots, iX)
  ! and summed deterministically into PointReductionSums(1:nNodePartialSlots, iX).
  INTEGER, PARAMETER :: &
    iPart_FamilySrcOffset     = 0,  &
    iPart_FamilySrc_e         = 1,  &
    iPart_FamilySrc_mu        = 2,  &
    iPart_FamilySrc_tau       = 3,  &
    iPart_FamilyInvOffset     = 3,  &
    iPart_FamilyInv_e         = 4,  &
    iPart_FamilyInv_mu        = 5,  &
    iPart_FamilyInv_tau       = 6,  &
    iPart_EnergySrc           = 7,  &
    iPart_EnergyInv           = 8,  &
    iPart_MuonDestr_1         = 9,  &
    iPart_MuonDestr_2         = 10, &
    iPart_FamilyCorrOffset    = 10, &
    iPart_FamilyCorr_e        = 11, &
    iPart_FamilyCorr_mu       = 12, &
    iPart_FamilyCorr_tau      = 13, &
    iPart_MomSrc_1            = 14, &
    iPart_MomSrc_2            = 15, &
    iPart_MomSrc_3            = 16, &
    iPart_MomInv_1            = 17, &
    iPart_MomInv_2            = 18, &
    iPart_MomInv_3            = 19, &
    iPart_dN_Energy           = 20, &
    iPart_dN_Mom1             = 21, &
    iPart_dN_Mom2             = 22, &
    iPart_dN_Mom3             = 23, &
    iPart_dN_FrameEnergy      = 24, &
    iPart_dN_FrameMom1        = 25, &
    iPart_dN_FrameMom2        = 26, &
    iPart_dN_FrameMom3        = 27, &
    iPart_dN_EnergyInv        = 28, &
    iPart_dN_MomInv1          = 29, &
    iPart_dN_MomInv2          = 30, &
    iPart_dN_MomInv3          = 31, &
    iPart_dN_FrameEnergyInv   = 32, &
    iPart_dN_FrameMomInv1     = 33, &
    iPart_dN_FrameMomInv2     = 34, &
    iPart_dN_FrameMomInv3     = 35, &
    iPart_dN_Lepton_e         = 36, &
    iPart_dN_Lepton_mu        = 37, &
    iPart_dN_Lepton_tau       = 38, &
    iPart_dN_LeptonInv_e      = 39, &
    iPart_dN_LeptonInv_mu     = 40, &
    iPart_dN_LeptonInv_tau    = 41, &
    nNodePartialSlots         = 41

  ! Piecewise-affine lepton-charge breakpoint bound type:
  ! iBound_LowerZero = Dnu hits 0 (or zero-anchor sentinel when node index is 0),
  ! iBound_UpperCap  = Dnu hits DnuMax.
  INTEGER, PARAMETER :: &
    iBound_LowerZero = 0, &
    iBound_UpperCap  = 1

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
    iReason_Accepted               = 26, &
    iReason_AcceptCheck            = 27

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
  INTEGER :: Workspace_nE_G = 0, Workspace_nSpecies = 0, Workspace_nFamilies = 0, Workspace_nES = 0, nVar_FP = 0
  INTEGER :: nHist_FP = 0, nCol_FP = 0, Workspace_nX_P = 0, Workspace_nMuonPoints = 0
  INTEGER :: FamilyOffset = 0, MomentumOffset = 0, MaxFamilyNodes = 0, nBreakpoints_Max = 0
  LOGICAL :: HasDiagnostics = .FALSE.
  ! Host-only chunk-level launch gates set once per chunk in InitializeBalancedPoints_Range
  ! under GPU offload (default conservative values on CPU so OpenMP per-point threads stay race-free).
  LOGICAL :: ChunkHasMuonEmAb = .TRUE., ChunkHasFlavor = .TRUE.
  LOGICAL :: ChunkHasSingleEmAb = .TRUE., ChunkHasEC = .TRUE.
  INTEGER :: ChunkMaxGroupPasses = 2
  LOGICAL :: ChunkUseActiveCompact = .FALSE.
  INTEGER :: ChunkActiveCount = 0

  REAL(DP), ALLOCATABLE :: ChargeSign_ES(:)

  ! Per-point stage radiation I/O buffers (trailing dimension = iX).
  REAL(DP), ALLOCATABLE :: NF_RawIn(:,:,:), DI_InitialGuess(:,:,:)
  REAL(DP), ALLOCATABLE :: W2_Node(:,:), W3_Node(:,:)
  REAL(DP), ALLOCATABLE :: dNF_EntryLimit(:,:,:)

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
  REAL(DP), ALLOCATABLE :: NumberProduction(:,:), NumberRelaxation(:,:), FluxDamping(:,:)
  REAL(DP), ALLOCATABLE :: MomentDamping(:,:,:), RadResidual(:,:,:)

  ! Per-point incoming radiation state.
  REAL(DP), ALLOCATABLE :: NF_In(:,:,:), DI_In(:,:,:)
  REAL(DP), ALLOCATABLE :: InitC2P_Res(:,:,:)

  ! Per-point equilibrium and radiation fields.
  REAL(DP), ALLOCATABLE :: Dnu(:,:), OneMinusDnu(:,:), Dnu_0_Node(:,:), OneMinusDnu_0(:,:)
  REAL(DP), ALLOCATABLE :: dDnu_Eq(:,:), Inu(:,:,:)
  REAL(DP), ALLOCATABLE :: Log_F0(:,:), Log_OneMinusF0(:,:)
  LOGICAL,  ALLOCATABLE :: EquilibriumIsZero(:,:)

  ! Per-point structured collision rate arrays (per-process Scat/Pair gated on
  ! CollectProcessSources; Flavor and TotalFlavScat gated on nSpecies >= 4).
  REAL(DP), ALLOCATABLE :: Chi(:,:), Sigma(:,:)
  REAL(DP), ALLOCATABLE :: ScatGain(:,:,:,:,:), ScatLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: PairGain(:,:,:,:,:), PairLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: FlavorGain(:,:,:,:,:), FlavorLoss(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: TotalScatGain(:,:,:,:), TotalScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: TotalPairGain(:,:,:,:), TotalPairLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: TotalFlavScatGain(:,:,:,:), TotalFlavScatLoss(:,:,:,:)
  REAL(DP), ALLOCATABLE :: OpacityByProcess(:,:,:)
  REAL(DP), ALLOCATABLE :: SpeciesSourceByProcess(:,:,:,:)

  ! Per-point number-moment and piecewise-affine lepton-exchange scratch.
  ! Explicit node index and bound type (iBound_LowerZero / iBound_UpperCap).
  INTEGER,  ALLOCATABLE :: FamilyNodeIndex(:,:,:), BreakpointNodeIndex(:,:,:), BreakpointBoundType(:,:,:)
  LOGICAL,  ALLOCATABLE :: InSterbenz(:,:)
  REAL(DP), ALLOCATABLE :: LeptonNodeDirection(:,:), LeptonNodeChargeWeight(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_Cap(:,:), dDnu_Eq_Cap(:,:)
  REAL(DP), ALLOCATABLE :: PairWeight(:,:), Dnu_Trial(:,:), dDnu_Trial(:,:)
  REAL(DP), ALLOCATABLE :: Dnu_Lo(:,:), Dnu_Hi(:,:), dDnu_Segment(:,:)
  REAL(DP), ALLOCATABLE :: dDnu_Eq_Flav(:,:), OneMinusDnu_Flav(:,:)
  REAL(DP), ALLOCATABLE :: EquilibriumCoeffSum(:,:,:), EquilibriumCoeffCorr(:,:,:)
  REAL(DP), ALLOCATABLE :: LeptonMultiplierBreakpoint(:,:,:), FamilyChargeAtBreakpoint(:,:,:), FamilyChargeSegmentSlope(:,:,:)
  REAL(DP), ALLOCATABLE :: FlavorExchangeBreakpoint(:,:)

  ! Per-point iteration control, error reduction, and thermodynamic/result state.
  INTEGER,  ALLOCATABLE :: PointStatus(:), NeedEval(:), StageError(:), IterCount(:)
  INTEGER,  ALLOCATABLE :: ActivePoints(:), StiffPairPoints(:), DeviceCounter(:)
  LOGICAL,  ALLOCATABLE :: StiffGroupFlag(:,:), StiffGroupHasEmAbFlav(:,:), StiffGroupHaveDir(:,:)
  LOGICAL,  ALLOCATABLE :: StiffFamilyActive(:,:)
  REAL(DP), ALLOCATABLE :: StiffGroupNumConst(:,:), StiffGroupNumLin(:,:), StiffGroupStepSign(:,:)
  INTEGER,  ALLOCATABLE :: EnergyPairError(:,:,:), EnergyNodeError(:,:,:), NodeError(:,:)
  INTEGER,  ALLOCATABLE :: PairErrorCount(:), NodeErrorCount(:)
  INTEGER,  ALLOCATABLE :: NodeIterCount(:,:)
  INTEGER,  ALLOCATABLE :: NeedPrimitiveRecovery(:), NeedC2PCheck(:)
  INTEGER,  ALLOCATABLE :: StepPhaseActive(:), StepFailReason(:), StepPointError(:)
  INTEGER,  ALLOCATABLE :: StepLeptonConsTest(:,:), StepGroupActive(:), StepGroupFamilyCount(:,:)
  INTEGER,  ALLOCATABLE :: StepFamilyActive(:,:), StepFamilyError(:,:)
  INTEGER,  ALLOCATABLE :: StepRadiationChanged(:), StepRadiationNonZero(:)
  REAL(DP), ALLOCATABLE :: StepFamilyResNorm(:,:), StepFamilyDnuSum(:,:)
  LOGICAL,  ALLOCATABLE :: StepIsInitialHistory(:), FlavorOverflow_Cached(:,:,:)
  INTEGER,  ALLOCATABLE :: FlavorBracketState(:), FlavorBreakpointCountAll(:), FlavorBreakpointCountFinite(:)
  INTEGER,  ALLOCATABLE :: FlavorBracketIdxLo(:), FlavorBracketIdxHi(:), FlavorInversionError(:)
  LOGICAL,  ALLOCATABLE :: FlavorProbeRight(:), FlavorProbeRightLoc(:)
  LOGICAL,  ALLOCATABLE :: FlavorWriteRef(:), FlavorFoundRoot(:), FlavorEarlyExact(:)
  REAL(DP), ALLOCATABLE :: FlavorExch_Min(:), FlavorExch_Max(:), FlavorExch_Lo(:), FlavorExch_Hi(:)
  REAL(DP), ALLOCATABLE :: FlavorExch_Try(:), FlavorExch_Last(:), FlavorDir(:), FlavorRayStep(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMultLo_e(:), FlavorLeptonMultLo_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMultHi_e(:), FlavorLeptonMultHi_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMultTry_e(:), FlavorLeptonMultTry_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorLeptonMult_e(:), FlavorLeptonMult_mu(:)
  REAL(DP), ALLOCATABLE :: FlavorCurrent_Lo(:), FlavorCurrent_Hi(:), FlavorCurrent_Try(:)
  REAL(DP), ALLOCATABLE :: FlavorMuonSource_Lo(:), FlavorMuonSource_Hi(:), FlavorMuonSource_Try(:)
  REAL(DP), ALLOCATABLE :: NodeReductionTerms(:,:,:), PointReductionSums(:,:)
  REAL(DP), ALLOCATABLE :: StepFraction(:), StepTempGuess(:), StepBetaNorm(:)
  REAL(DP), ALLOCATABLE :: StepLeptonConsResidual(:,:), StepLeptonConsInventory(:,:)
  REAL(DP), ALLOCATABLE :: StepFamilyChargeChange(:,:), FamilyLeptonMultiplier(:,:)
  REAL(DP), ALLOCATABLE :: StepMuonDestruction1(:), StepMuonDestruction2(:), StepMuonChargeWeight(:), StepMuonMatterWeight(:)
  REAL(DP), ALLOCATABLE :: StepFlavorSourceWeight(:), StepMuonSourceWeight(:), StepScaledFlavorWeight(:)
  REAL(DP), ALLOCATABLE :: FlavorBound_Cached(:,:,:)
  INTEGER,  ALLOCATABLE :: nGroups(:), SpeciesGroup(:,:), GroupSpeciesCount(:,:)
  INTEGER,  ALLOCATABLE :: GroupSpecies(:,:,:), AndersonHistoryCount(:)
  INTEGER,  ALLOCATABLE :: nGroupPasses(:), GroupPass(:,:), PassFamilyGroup(:,:,:), PassFlavorGroup(:,:)
  INTEGER,  ALLOCATABLE :: StatusCode(:), StageCode(:), ReasonCode(:), WorkCounts(:,:)
  INTEGER,  ALLOCATABLE :: RadiationTest(:,:,:), ConservationTest(:,:), SourceTest(:,:)
  LOGICAL,  ALLOCATABLE :: ActiveMatter(:,:), Enabled(:,:), EmAbECIso(:,:), BoundMuon(:)
  LOGICAL,  ALLOCATABLE :: GroupHasPair(:,:), GroupHasFlavor(:,:)
  LOGICAL,  ALLOCATABLE :: HasGuessT(:), InitEval(:), AcceptReady(:), HaveCoeffState(:)
  LOGICAL,  ALLOCATABLE :: HaveMu_e(:), HaveMu_mu(:), HaveMu_np(:), LastHaveMu_mu(:)
  LOGICAL,  ALLOCATABLE :: ReuseNonMuon(:), ReuseMuon(:)
  LOGICAL,  ALLOCATABLE :: ValuesReady(:), Dnu_0_Ready(:), RatesReady(:), ActualCoeffs(:)
  LOGICAL,  ALLOCATABLE :: PreserveIMDProduction(:), HasCombinedReactions(:)
  LOGICAL,  ALLOCATABLE :: HasAnyScat(:), HasAnyPair(:), HasAnyFlavScat(:)
  REAL(DP), ALLOCATABLE :: D_old(:), T_old(:), Ye_old(:), Ym_old(:), E_old(:), V_old(:,:)
  REAL(DP), ALLOCATABLE :: T(:), Ye(:), Ym(:), E(:), V(:,:)
  REAL(DP), ALLOCATABLE :: T_Guess(:), LastCoeffT(:), LastCoeffYe(:), LastCoeffYm(:)
  REAL(DP), ALLOCATABLE :: LastCoeffYp(:), LastCoeffMu_mu(:)
  REAL(DP), ALLOCATABLE :: Mu_e(:), Mu_mu(:), Mu_n(:), Mu_p(:), MuonPairCap(:)
  REAL(DP), ALLOCATABLE :: kT(:), T_MeV(:), Log10T(:)
  REAL(DP), ALLOCATABLE :: dMatterExchange(:,:), dLim_Moments(:,:), dLim_Cap(:,:)
  REAL(DP), ALLOCATABLE :: InitRadNorm(:,:), FirstRadScale(:,:), FamilySource(:,:)
  REAL(DP), ALLOCATABLE :: SpeciesScale(:,:), RadResNorm(:,:,:)
  REAL(DP), ALLOCATABLE :: ConservationRes(:,:), ConservationInv(:,:), SourceRes(:,:), SourceResScale(:,:)
  REAL(DP), ALLOCATABLE :: MuonDestructionRate(:,:), ConservedSource(:,:), SourceInventory(:,:)
  REAL(DP), ALLOCATABLE :: MomentSourceByProcess(:,:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( SolverInitialized, Workspace_nE_G, Workspace_nSpecies, Workspace_nFamilies, Workspace_nES, nVar_FP, &
  !$OMP   nHist_FP, nCol_FP, Workspace_nX_P, Workspace_nMuonPoints, FamilyOffset, &
  !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics, ChargeSign_ES, &
  !$OMP   NF_RawIn, DI_InitialGuess, W2_Node, W3_Node, dNF_EntryLimit, &
  !$OMP   U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
  !$OMP   LS_A, LS_B, Alpha_FP, &
  !$OMP   dNF, Source, dDI, DI_Uncapped, DI_Capped, &
  !$OMP   Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
  !$OMP   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
  !$OMP   NumberProduction, NumberRelaxation, FluxDamping, MomentDamping, RadResidual, &
  !$OMP   NF_In, DI_In, InitC2P_Res, &
  !$OMP   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
  !$OMP   dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EquilibriumIsZero, &
  !$OMP   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
  !$OMP   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
  !$OMP   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
  !$OMP   OpacityByProcess, SpeciesSourceByProcess, &
  !$OMP   FamilyNodeIndex, BreakpointNodeIndex, BreakpointBoundType, InSterbenz, &
  !$OMP   LeptonNodeDirection, LeptonNodeChargeWeight, Dnu_Cap, dDnu_Eq_Cap, &
  !$OMP   PairWeight, Dnu_Trial, dDnu_Trial, &
  !$OMP   Dnu_Lo, Dnu_Hi, dDnu_Segment, dDnu_Eq_Flav, OneMinusDnu_Flav, &
  !$OMP   EquilibriumCoeffSum, EquilibriumCoeffCorr, LeptonMultiplierBreakpoint, FamilyChargeAtBreakpoint, &
  !$OMP   FamilyChargeSegmentSlope, FlavorExchangeBreakpoint, &
  !$OMP   PointStatus, NeedEval, StageError, IterCount, &
  !$OMP   ActivePoints, StiffPairPoints, DeviceCounter, &
  !$OMP   StiffGroupFlag, StiffGroupHasEmAbFlav, StiffGroupHaveDir, StiffFamilyActive, &
  !$OMP   StiffGroupNumConst, StiffGroupNumLin, StiffGroupStepSign, &
  !$OMP   EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
  !$OMP   NodeReductionTerms, PointReductionSums, &
  !$OMP   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
  !$OMP   StepPhaseActive, StepFailReason, StepPointError, StepLeptonConsTest, &
  !$OMP   StepGroupActive, StepGroupFamilyCount, &
  !$OMP   StepFamilyActive, StepFamilyError, StepRadiationChanged, StepRadiationNonZero, &
  !$OMP   StepFamilyResNorm, StepFamilyDnuSum, &
  !$OMP   StepIsInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
  !$OMP   FlavorBracketState, FlavorBreakpointCountAll, FlavorBreakpointCountFinite, FlavorBracketIdxLo, FlavorBracketIdxHi, &
  !$OMP   FlavorInversionError, &
  !$OMP   FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
  !$OMP   FlavorExch_Min, FlavorExch_Max, FlavorExch_Lo, FlavorExch_Hi, FlavorExch_Try, FlavorExch_Last, &
  !$OMP   FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
  !$OMP   FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
  !$OMP   FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrent_Lo, FlavorCurrent_Hi, FlavorCurrent_Try, &
  !$OMP   FlavorMuonSource_Lo, FlavorMuonSource_Hi, FlavorMuonSource_Try, &
  !$OMP   StepFraction, StepTempGuess, StepBetaNorm, StepLeptonConsResidual, StepLeptonConsInventory, &
  !$OMP   StepFamilyChargeChange, FamilyLeptonMultiplier, StepMuonDestruction1, StepMuonDestruction2, &
  !$OMP   StepMuonChargeWeight, StepMuonMatterWeight, StepFlavorSourceWeight, StepMuonSourceWeight, StepScaledFlavorWeight, &
  !$OMP   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, AndersonHistoryCount, &
  !$OMP   nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
  !$OMP   StatusCode, StageCode, ReasonCode, WorkCounts, &
  !$OMP   RadiationTest, ConservationTest, SourceTest, &
  !$OMP   ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
  !$OMP   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
  !$OMP   HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
  !$OMP   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
  !$OMP   PreserveIMDProduction, HasCombinedReactions, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
  !$OMP   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
  !$OMP   T, Ye, Ym, E, V, &
  !$OMP   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
  !$OMP   Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
  !$OMP   kT, T_MeV, Log10T, &
  !$OMP   dMatterExchange, dLim_Moments, dLim_Cap, &
  !$OMP   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
  !$OMP   ConservationRes, ConservationInv, SourceRes, SourceResScale, &
  !$OMP   MuonDestructionRate, ConservedSource, SourceInventory, MomentSourceByProcess )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( SolverInitialized, Workspace_nE_G, Workspace_nSpecies, Workspace_nFamilies, Workspace_nES, nVar_FP, &
  !$ACC   nHist_FP, nCol_FP, Workspace_nX_P, Workspace_nMuonPoints, FamilyOffset, &
  !$ACC   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics, ChargeSign_ES, &
  !$ACC   NF_RawIn, DI_InitialGuess, W2_Node, W3_Node, dNF_EntryLimit, &
  !$ACC   U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
  !$ACC   LS_A, LS_B, Alpha_FP, &
  !$ACC   dNF, Source, dDI, DI_Uncapped, DI_Capped, &
  !$ACC   Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
  !$ACC   dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
  !$ACC   NumberProduction, NumberRelaxation, FluxDamping, MomentDamping, RadResidual, &
  !$ACC   NF_In, DI_In, InitC2P_Res, &
  !$ACC   Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
  !$ACC   dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EquilibriumIsZero, &
  !$ACC   Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
  !$ACC   FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
  !$ACC   TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
  !$ACC   OpacityByProcess, SpeciesSourceByProcess, &
  !$ACC   FamilyNodeIndex, BreakpointNodeIndex, BreakpointBoundType, InSterbenz, &
  !$ACC   LeptonNodeDirection, LeptonNodeChargeWeight, Dnu_Cap, dDnu_Eq_Cap, &
  !$ACC   PairWeight, Dnu_Trial, dDnu_Trial, &
  !$ACC   Dnu_Lo, Dnu_Hi, dDnu_Segment, dDnu_Eq_Flav, OneMinusDnu_Flav, &
  !$ACC   EquilibriumCoeffSum, EquilibriumCoeffCorr, LeptonMultiplierBreakpoint, FamilyChargeAtBreakpoint, &
  !$ACC   FamilyChargeSegmentSlope, FlavorExchangeBreakpoint, &
  !$ACC   PointStatus, NeedEval, StageError, IterCount, &
  !$ACC   ActivePoints, StiffPairPoints, DeviceCounter, &
  !$ACC   StiffGroupFlag, StiffGroupHasEmAbFlav, StiffGroupHaveDir, StiffFamilyActive, &
  !$ACC   StiffGroupNumConst, StiffGroupNumLin, StiffGroupStepSign, &
  !$ACC   EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
  !$ACC   NodeReductionTerms, PointReductionSums, &
  !$ACC   NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
  !$ACC   StepPhaseActive, StepFailReason, StepPointError, StepLeptonConsTest, &
  !$ACC   StepGroupActive, StepGroupFamilyCount, &
  !$ACC   StepFamilyActive, StepFamilyError, StepRadiationChanged, StepRadiationNonZero, &
  !$ACC   StepFamilyResNorm, StepFamilyDnuSum, &
  !$ACC   StepIsInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
  !$ACC   FlavorBracketState, FlavorBreakpointCountAll, FlavorBreakpointCountFinite, FlavorBracketIdxLo, FlavorBracketIdxHi, &
  !$ACC   FlavorInversionError, &
  !$ACC   FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
  !$ACC   FlavorExch_Min, FlavorExch_Max, FlavorExch_Lo, FlavorExch_Hi, FlavorExch_Try, FlavorExch_Last, &
  !$ACC   FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
  !$ACC   FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
  !$ACC   FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrent_Lo, FlavorCurrent_Hi, FlavorCurrent_Try, &
  !$ACC   FlavorMuonSource_Lo, FlavorMuonSource_Hi, FlavorMuonSource_Try, &
  !$ACC   StepFraction, StepTempGuess, StepBetaNorm, StepLeptonConsResidual, StepLeptonConsInventory, &
  !$ACC   StepFamilyChargeChange, FamilyLeptonMultiplier, StepMuonDestruction1, StepMuonDestruction2, &
  !$ACC   StepMuonChargeWeight, StepMuonMatterWeight, StepFlavorSourceWeight, StepMuonSourceWeight, StepScaledFlavorWeight, &
  !$ACC   nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, AndersonHistoryCount, &
  !$ACC   nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
  !$ACC   StatusCode, StageCode, ReasonCode, WorkCounts, &
  !$ACC   RadiationTest, ConservationTest, SourceTest, &
  !$ACC   ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
  !$ACC   HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
  !$ACC   HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
  !$ACC   ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
  !$ACC   PreserveIMDProduction, HasCombinedReactions, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
  !$ACC   D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
  !$ACC   T, Ye, Ym, E, V, &
  !$ACC   T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
  !$ACC   Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
  !$ACC   kT, T_MeV, Log10T, &
  !$ACC   dMatterExchange, dLim_Moments, dLim_Cap, &
  !$ACC   InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
  !$ACC   ConservationRes, ConservationInv, SourceRes, SourceResScale, &
  !$ACC   MuonDestructionRate, ConservedSource, SourceInventory, MomentSourceByProcess )
#endif

CONTAINS

  PURE INTEGER FUNCTION ComputeOMPTeamChunkSize( nItems )
    ! Choose the OpenMP DIST_SCHEDULE(STATIC, nChunk) chunk size for flat
    ! TARGET TEAMS DISTRIBUTE PARALLEL DO loops WITHOUT runtime THREAD_LIMIT.
    ! For small 1D batches (nItems <= nMinFullGPUTeams = 108), nChunk = 1 puts
    ! one item per team across compute units instead of collapsing onto team 0;
    ! for medium batches, nChunk keeps <= nMinFullGPUTeams teams in a single
    ! CU/SM wave; for large 3D batches, nChunk caps at nDefaultTeamThreads = 256.
    INTEGER, INTENT(in) :: nItems

    INTEGER :: nPos

    nPos = MAX( 1, nItems )
    ComputeOMPTeamChunkSize = MIN( nDefaultTeamThreads, &
      MAX( 1, ( nPos + nMinFullGPUTeams - 1 ) / nMinFullGPUTeams ) )
  END FUNCTION ComputeOMPTeamChunkSize


  PURE INTEGER FUNCTION ComputeOMPTeamCount( nItems, nChunk )
    ! Choose the OpenMP NUM_TEAMS count matching DIST_SCHEDULE(STATIC, nChunk).
    INTEGER, INTENT(in) :: nItems, nChunk

    INTEGER :: nPos, nChunkPos

    nPos      = MAX( 1, nItems )
    nChunkPos = MAX( 1, nChunk )
    ComputeOMPTeamCount = ( nPos + nChunkPos - 1 ) / nChunkPos
  END FUNCTION ComputeOMPTeamCount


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
    RealCount = RealCount + INT( nNodePartialSlots, INT64 ) * nES64 + 109_INT64
    IntCount  = nE64 * nE64 + 3_INT64 * nE64 + 2_INT64 * nES64 + 6_INT64 * nBreak64 + 6_INT64 * nE64 + 338_INT64
    EstimateBalancedWorkspaceBytesPerPoint = 8_INT64 * RealCount + 4_INT64 * IntCount
  END FUNCTION EstimateBalancedWorkspaceBytesPerPoint


  SUBROUTINE BuildActivePointList_Range( iX_Start, iX_End, nActiveExpected )
    ! Compact all PointStatus(iX) == 1 indices in iX_Start..iX_End into
    ! ActivePoints(1:nActiveExpected) on device using parallel atomic capture
    ! (deterministic because every downstream balanced-solver kernel operates
    ! independently per point iX with only exact integer count reductions).
    INTEGER, INTENT(in) :: iX_Start, iX_End, nActiveExpected

    INTEGER :: iX, iSlot, nRangePoints
#if defined(THORNADO_OMP_OL)
    INTEGER :: nChunkPt, nTeamsPt
#endif

    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    IF ( nRangePoints <= 1 .OR. nActiveExpected <= 0 .OR. nActiveExpected >= nRangePoints ) THEN
      ChunkUseActiveCompact = .FALSE.
      ChunkActiveCount      = nRangePoints
      RETURN
    END IF

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET
    DeviceCounter(1) = 0
    !$OMP END TARGET
    nChunkPt = ComputeOMPTeamChunkSize( nRangePoints )
    nTeamsPt = ComputeOMPTeamCount( nRangePoints, nChunkPt )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) PRIVATE( iSlot ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nActiveExpected )
#elif defined(THORNADO_OACC)
    !$ACC SERIAL
    DeviceCounter(1) = 0
    !$ACC END SERIAL
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iSlot ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nActiveExpected )
#else
    DeviceCounter(1) = 0
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE
#if defined(THORNADO_OMP_OL)
      !$OMP ATOMIC CAPTURE
      DeviceCounter(1) = DeviceCounter(1) + 1
      iSlot            = DeviceCounter(1)
      !$OMP END ATOMIC
#elif defined(THORNADO_OACC)
      !$ACC ATOMIC CAPTURE
      DeviceCounter(1) = DeviceCounter(1) + 1
      iSlot            = DeviceCounter(1)
      !$ACC END ATOMIC
#else
      DeviceCounter(1) = DeviceCounter(1) + 1
      iSlot            = DeviceCounter(1)
#endif
      IF ( iSlot <= nActiveExpected ) ActivePoints(iSlot) = iX
    END DO

    ChunkUseActiveCompact = .TRUE.
    ChunkActiveCount      = nActiveExpected
  END SUBROUTINE BuildActivePointList_Range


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
      .OR. Workspace_nE_G /= nE_G .OR. Workspace_nSpecies /= nSpecies &
      .OR. nHist_FP /= HistoryLength .OR. Workspace_nX_P < nX_P &
      .OR. Workspace_nMuonPoints < nMuonPoints &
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
              NodeReductionTerms(nES,nNodePartialSlots,nX_P), PointReductionSums(nNodePartialSlots,nX_P), &
              NeedPrimitiveRecovery(nX_P), NeedC2PCheck(nX_P), &
              StepPhaseActive(nX_P), StepFailReason(nX_P), StepPointError(nX_P), &
              StepLeptonConsTest(nTotalFamilies,nX_P), StepGroupActive(nX_P), &
              StepGroupFamilyCount(nTotalFamilies,nX_P), &
              StepFamilyActive(nTotalFamilies,nX_P), StepFamilyError(nTotalFamilies,nX_P), &
              StepRadiationChanged(nX_P), StepRadiationNonZero(nX_P), &
              StepFamilyResNorm(nTotalFamilies,nX_P), StepFamilyDnuSum(nTotalFamilies,nX_P), &
              nGroupPasses(nX_P), GroupPass(nMaxSpecies,nX_P), &
              PassFamilyGroup(nTotalFamilies,2,nX_P), PassFlavorGroup(2,nX_P), &
              StepIsInitialHistory(nX_P), FlavorOverflow_Cached(2,nFlavorChannels,nMuonPoints), &
              FlavorBracketState(nX_P), FlavorBreakpointCountAll(nX_P), FlavorBreakpointCountFinite(nX_P), &
              FlavorBracketIdxLo(nX_P), FlavorBracketIdxHi(nX_P), FlavorInversionError(nX_P), &
              FlavorProbeRight(nX_P), FlavorProbeRightLoc(nX_P), FlavorWriteRef(nX_P), &
              FlavorFoundRoot(nX_P), FlavorEarlyExact(nX_P), &
              FlavorExch_Min(nX_P), FlavorExch_Max(nX_P), FlavorExch_Lo(nX_P), FlavorExch_Hi(nX_P), &
              FlavorExch_Try(nX_P), FlavorExch_Last(nX_P), FlavorDir(nX_P), FlavorRayStep(nX_P), &
              FlavorLeptonMultLo_e(nX_P), FlavorLeptonMultLo_mu(nX_P), &
              FlavorLeptonMultHi_e(nX_P), FlavorLeptonMultHi_mu(nX_P), &
              FlavorLeptonMultTry_e(nX_P), FlavorLeptonMultTry_mu(nX_P), &
              FlavorLeptonMult_e(nX_P), FlavorLeptonMult_mu(nX_P), &
              FlavorCurrent_Lo(nX_P), FlavorCurrent_Hi(nX_P), FlavorCurrent_Try(nX_P), &
              FlavorMuonSource_Lo(nX_P), FlavorMuonSource_Hi(nX_P), FlavorMuonSource_Try(nX_P), &
              StepFraction(nX_P), StepTempGuess(nX_P), StepBetaNorm(nX_P), &
              StepLeptonConsResidual(nTotalFamilies,nX_P), StepLeptonConsInventory(nTotalFamilies,nX_P), &
              StepFamilyChargeChange(nTotalFamilies,nX_P), FamilyLeptonMultiplier(nTotalFamilies,nX_P), &
              StepMuonDestruction1(nX_P), StepMuonDestruction2(nX_P), StepMuonChargeWeight(nX_P), StepMuonMatterWeight(nX_P), &
              StepFlavorSourceWeight(nX_P), StepMuonSourceWeight(nX_P), StepScaledFlavorWeight(nX_P), &
              FlavorBound_Cached(2,nFlavorChannels,nMuonPoints), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Error = 5
      RETURN
    END IF

    ALLOCATE( &
      ChargeSign_ES(nES), &
      NF_RawIn(4,nES,nX_P), DI_InitialGuess(4,nES,nX_P), &
      W2_Node(nES,nX_P), W3_Node(nES,nX_P), dNF_EntryLimit(4,nES,nX_P), &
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
      NumberProduction(nES,nX_P), NumberRelaxation(nES,nX_P), FluxDamping(nES,nX_P), &
      MomentDamping(4,nES,nX_P), RadResidual(4,nES,nX_P), &
      NF_In(4,nES,nX_P), DI_In(4,nES,nX_P), InitC2P_Res(4,nES,nX_P), &
      Dnu(nES,nX_P), OneMinusDnu(nES,nX_P), Dnu_0_Node(nES,nX_P), OneMinusDnu_0(nES,nX_P), &
      dDnu_Eq(nES,nX_P), Inu(3,nES,nX_P), &
      Log_F0(nES,nX_P), Log_OneMinusF0(nES,nX_P), EquilibriumIsZero(nES,nX_P), &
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
      OpacityByProcess(nDiagnosticNodes,nC,nDiagnosticPoints), &
      SpeciesSourceByProcess(4,nDiagnosticNodes,nC,nDiagnosticPoints), &
      ! Contiguous (iBreak/iLocal, iFamily, iX) layout on piecewise-affine lepton
      ! scratch arrays so per-(iFamily, iX) Shell sort, slope/charge build, and
      ! binary searches stay stride-1 L1-resident (~2 KB per thread) instead of
      ! striding across 3*nX_P elements and thrashing the 16 KB L1 cache.
      FamilyNodeIndex(MaxFamNodes_Loc,nTotalFamilies,nX_P), &
      BreakpointNodeIndex(nBreak,nTotalFamilies,nX_P), &
      BreakpointBoundType(nBreak,nTotalFamilies,nX_P), &
      InSterbenz(nES,nX_P), &
      LeptonNodeDirection(nES,nX_P), LeptonNodeChargeWeight(nES,nX_P), Dnu_Cap(nES,nX_P), dDnu_Eq_Cap(nES,nX_P), &
      PairWeight(nES,nX_P), Dnu_Trial(nES,nX_P), dDnu_Trial(nES,nX_P), &
      Dnu_Lo(nES,nMuonPoints), Dnu_Hi(nES,nMuonPoints), dDnu_Segment(nES,nMuonPoints), &
      dDnu_Eq_Flav(nES,nMuonPoints), OneMinusDnu_Flav(nES,nMuonPoints), &
      EquilibriumCoeffSum(3,nES,nMuonPoints), EquilibriumCoeffCorr(3,nES,nMuonPoints), &
      LeptonMultiplierBreakpoint(nBreak,nTotalFamilies,nX_P), FamilyChargeAtBreakpoint(nBreak,nTotalFamilies,nX_P), &
      FamilyChargeSegmentSlope(nBreak+1,nTotalFamilies,nX_P), FlavorExchangeBreakpoint(2*nBreak+2,nMuonPoints), &
      PointStatus(nX_P), NeedEval(nX_P), StageError(nX_P), IterCount(nX_P), &
      ActivePoints(nX_P), StiffPairPoints(nX_P), DeviceCounter(4), &
      StiffGroupFlag(nMaxSpecies,nX_P), StiffGroupHasEmAbFlav(nMaxSpecies,nX_P), &
      StiffGroupHaveDir(nMaxSpecies,nX_P), StiffFamilyActive(nTotalFamilies,nX_P), &
      StiffGroupNumConst(nMaxSpecies,nX_P), StiffGroupNumLin(nMaxSpecies,nX_P), &
      StiffGroupStepSign(nMaxSpecies,nX_P), &
      nGroups(nX_P), SpeciesGroup(nMaxSpecies,nX_P), &
      GroupSpeciesCount(nMaxSpecies,nX_P), GroupSpecies(nMaxSpecies,nMaxSpecies,nX_P), &
      AndersonHistoryCount(nX_P), &
      StatusCode(nX_P), StageCode(nX_P), ReasonCode(nX_P), WorkCounts(nWorkCounts,nX_P), &
      RadiationTest(nConservedMoments,nMaxSpecies,nX_P), &
      ConservationTest(nConservedBalances,nX_P), SourceTest(nConservedBalances,nX_P), &
      ActiveMatter(6,nX_P), Enabled(nCollisionProcesses,nX_P), &
      EmAbECIso(4,nX_P), BoundMuon(nX_P), &
      GroupHasPair(nMaxSpecies,nX_P), GroupHasFlavor(nMaxSpecies,nX_P), &
      HasGuessT(nX_P), InitEval(nX_P), AcceptReady(nX_P), HaveCoeffState(nX_P), &
      HaveMu_e(nX_P), HaveMu_mu(nX_P), HaveMu_np(nX_P), LastHaveMu_mu(nX_P), &
      ReuseNonMuon(nX_P), ReuseMuon(nX_P), &
      ValuesReady(nX_P), Dnu_0_Ready(nX_P), RatesReady(nX_P), ActualCoeffs(nX_P), &
      PreserveIMDProduction(nX_P), HasCombinedReactions(nX_P), &
      HasAnyScat(nX_P), HasAnyPair(nX_P), HasAnyFlavScat(nX_P), &
      D_old(nX_P), T_old(nX_P), Ye_old(nX_P), Ym_old(nX_P), E_old(nX_P), V_old(3,nX_P), &
      T(nX_P), Ye(nX_P), Ym(nX_P), E(nX_P), V(3,nX_P), &
      T_Guess(nX_P), LastCoeffT(nX_P), LastCoeffYe(nX_P), LastCoeffYm(nX_P), &
      LastCoeffYp(nX_P), LastCoeffMu_mu(nX_P), &
      Mu_e(nX_P), Mu_mu(nX_P), Mu_n(nX_P), Mu_p(nX_P), MuonPairCap(nX_P), &
      kT(nX_P), T_MeV(nX_P), Log10T(nX_P), &
      dMatterExchange(6,nX_P), dLim_Moments(nConservedBalances,nX_P), dLim_Cap(nConservedBalances,nX_P), &
      InitRadNorm(nMaxSpecies,nX_P), FirstRadScale(nMaxSpecies,nX_P), FamilySource(nTotalFamilies,nX_P), &
      SpeciesScale(nMaxSpecies,nX_P), RadResNorm(nConservedMoments,nMaxSpecies,nX_P), &
      ConservationRes(nConservedBalances,nX_P), ConservationInv(nConservedBalances,nX_P), &
      SourceRes(nConservedBalances,nX_P), SourceResScale(nConservedBalances,nX_P), &
      MuonDestructionRate(2,nX_P), ConservedSource(nConservedBalances,nX_P), SourceInventory(nConservedBalances,nX_P), &
      MomentSourceByProcess(nConservedBalances,nC,nDiagnosticPoints), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      DEALLOCATE( EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
                  NodeIterCount, &
                  NodeReductionTerms, PointReductionSums, &
                  NeedPrimitiveRecovery, NeedC2PCheck, &
                  StepPhaseActive, StepFailReason, StepPointError, StepLeptonConsTest, &
                  StepGroupActive, StepGroupFamilyCount, &
                  StepFamilyActive, StepFamilyError, StepRadiationChanged, StepRadiationNonZero, &
                  StepFamilyResNorm, StepFamilyDnuSum, &
                  nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
                  StepIsInitialHistory, FlavorOverflow_Cached, &
                  FlavorBracketState, FlavorBreakpointCountAll, FlavorBreakpointCountFinite, FlavorBracketIdxLo, &
                    FlavorBracketIdxHi, FlavorInversionError, &
                  FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
                  FlavorExch_Min, FlavorExch_Max, FlavorExch_Lo, FlavorExch_Hi, FlavorExch_Try, FlavorExch_Last, &
                  FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
                  FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
                  FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrent_Lo, FlavorCurrent_Hi, FlavorCurrent_Try, &
                  FlavorMuonSource_Lo, FlavorMuonSource_Hi, FlavorMuonSource_Try, &
                  StepFraction, StepTempGuess, StepBetaNorm, StepLeptonConsResidual, StepLeptonConsInventory, &
                  StepFamilyChargeChange, FamilyLeptonMultiplier, StepMuonDestruction1, StepMuonDestruction2, &
                  StepMuonChargeWeight, StepMuonMatterWeight, StepFlavorSourceWeight, StepMuonSourceWeight, &
                    StepScaledFlavorWeight, &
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
    DeviceCounter   = 0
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

    Workspace_nE_G          = nE_G
    Workspace_nSpecies      = nSpecies
    Workspace_nFamilies     = nFamilies
    Workspace_nES           = nES
    nVar_FP           = nVariables
    nHist_FP          = HistoryLength
    nCol_FP           = nColumns
    Workspace_nX_P          = nX_P
    Workspace_nMuonPoints          = nMuonPoints
    FamilyOffset      = nConservedMoments * nES
    MomentumOffset    = FamilyOffset + nActiveFamilies
    MaxFamilyNodes    = MaxFamNodes_Loc
    nBreakpoints_Max  = nBreak
    HasDiagnostics    = CollectProcessSources
    SolverInitialized = .TRUE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( SolverInitialized, Workspace_nE_G, Workspace_nSpecies, Workspace_nFamilies, Workspace_nES, nVar_FP, &
    !$OMP   nHist_FP, nCol_FP, Workspace_nX_P, Workspace_nMuonPoints, FamilyOffset, &
    !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: ChargeSign_ES, EnergyPairError, EnergyNodeError, NodeError, &
    !$OMP          PairErrorCount, NodeErrorCount, &
    !$OMP          ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
    !$OMP          TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
    !$OMP          TotalFlavScatGain, TotalFlavScatLoss ) &
    !$OMP MAP( alloc: NF_RawIn, DI_InitialGuess, W2_Node, W3_Node, dNF_EntryLimit, &
    !$OMP             U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
    !$OMP             LS_A, LS_B, Alpha_FP, &
    !$OMP             dNF, Source, dDI, DI_Uncapped, DI_Capped, &
    !$OMP             Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
    !$OMP             dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
    !$OMP             NumberProduction, NumberRelaxation, FluxDamping, MomentDamping, RadResidual, &
    !$OMP             NF_In, DI_In, InitC2P_Res, &
    !$OMP             Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$OMP             dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EquilibriumIsZero, &
    !$OMP             Chi, Sigma, OpacityByProcess, SpeciesSourceByProcess, &
    !$OMP             FamilyNodeIndex, BreakpointNodeIndex, BreakpointBoundType, InSterbenz, &
    !$OMP             LeptonNodeDirection, LeptonNodeChargeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$OMP             PairWeight, Dnu_Trial, dDnu_Trial, &
    !$OMP             Dnu_Lo, Dnu_Hi, dDnu_Segment, dDnu_Eq_Flav, OneMinusDnu_Flav, &
    !$OMP             EquilibriumCoeffSum, EquilibriumCoeffCorr, LeptonMultiplierBreakpoint, FamilyChargeAtBreakpoint, &
    !$OMP   FamilyChargeSegmentSlope, FlavorExchangeBreakpoint, &
    !$OMP             PointStatus, NeedEval, StageError, IterCount, &
    !$OMP             ActivePoints, StiffPairPoints, DeviceCounter, &
    !$OMP             StiffGroupFlag, StiffGroupHasEmAbFlav, StiffGroupHaveDir, StiffFamilyActive, &
    !$OMP             StiffGroupNumConst, StiffGroupNumLin, StiffGroupStepSign, &
    !$OMP             NodeReductionTerms, PointReductionSums, NodeIterCount, &
    !$OMP             NeedPrimitiveRecovery, NeedC2PCheck, &
    !$OMP             StepPhaseActive, StepFailReason, StepPointError, StepLeptonConsTest, &
    !$OMP             StepGroupActive, StepGroupFamilyCount, &
    !$OMP             StepFamilyActive, StepFamilyError, StepRadiationChanged, StepRadiationNonZero, &
    !$OMP             StepFamilyResNorm, StepFamilyDnuSum, &
    !$OMP             nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
    !$OMP             StepIsInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
    !$OMP             FlavorBracketState, FlavorBreakpointCountAll, FlavorBreakpointCountFinite, FlavorBracketIdxLo, &
    !$OMP   FlavorBracketIdxHi, FlavorInversionError, &
    !$OMP             FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
    !$OMP             FlavorExch_Min, FlavorExch_Max, FlavorExch_Lo, FlavorExch_Hi, FlavorExch_Try, FlavorExch_Last, &
    !$OMP             FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
    !$OMP             FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
    !$OMP             FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrent_Lo, FlavorCurrent_Hi, FlavorCurrent_Try, &
    !$OMP             FlavorMuonSource_Lo, FlavorMuonSource_Hi, FlavorMuonSource_Try, &
    !$OMP             StepFraction, StepTempGuess, StepBetaNorm, StepLeptonConsResidual, StepLeptonConsInventory, &
    !$OMP             StepFamilyChargeChange, FamilyLeptonMultiplier, StepMuonDestruction1, StepMuonDestruction2, &
    !$OMP             StepMuonChargeWeight, StepMuonMatterWeight, StepFlavorSourceWeight, StepMuonSourceWeight, &
    !$OMP   StepScaledFlavorWeight, &
    !$OMP             nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, AndersonHistoryCount, &
    !$OMP             StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$OMP             RadiationTest, ConservationTest, SourceTest, &
    !$OMP             ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
    !$OMP             HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$OMP             HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
    !$OMP             ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$OMP             PreserveIMDProduction, HasCombinedReactions, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
    !$OMP             D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$OMP             T, Ye, Ym, E, V, &
    !$OMP             T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
    !$OMP             Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
    !$OMP             kT, T_MeV, Log10T, &
    !$OMP             dMatterExchange, dLim_Moments, dLim_Cap, &
    !$OMP             InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
    !$OMP             ConservationRes, ConservationInv, SourceRes, SourceResScale, &
    !$OMP             MuonDestructionRate, ConservedSource, SourceInventory, MomentSourceByProcess )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( SolverInitialized, Workspace_nE_G, Workspace_nSpecies, Workspace_nFamilies, Workspace_nES, nVar_FP, &
    !$ACC                nHist_FP, nCol_FP, Workspace_nX_P, Workspace_nMuonPoints, FamilyOffset, &
    !$ACC                MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
    !$ACC ENTER DATA &
    !$ACC COPYIN( ChargeSign_ES, EnergyPairError, EnergyNodeError, NodeError, &
    !$ACC         PairErrorCount, NodeErrorCount, &
    !$ACC         ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
    !$ACC         TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
    !$ACC         TotalFlavScatGain, TotalFlavScatLoss ) &
    !$ACC CREATE( NF_RawIn, DI_InitialGuess, W2_Node, W3_Node, dNF_EntryLimit, &
    !$ACC         U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
    !$ACC         LS_A, LS_B, Alpha_FP, &
    !$ACC         dNF, Source, dDI, DI_Uncapped, DI_Capped, &
    !$ACC         Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
    !$ACC         dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
    !$ACC         NumberProduction, NumberRelaxation, FluxDamping, MomentDamping, RadResidual, &
    !$ACC         NF_In, DI_In, InitC2P_Res, &
    !$ACC         Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
    !$ACC         dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EquilibriumIsZero, &
    !$ACC         Chi, Sigma, OpacityByProcess, SpeciesSourceByProcess, &
    !$ACC         FamilyNodeIndex, BreakpointNodeIndex, BreakpointBoundType, InSterbenz, &
    !$ACC         LeptonNodeDirection, LeptonNodeChargeWeight, Dnu_Cap, dDnu_Eq_Cap, &
    !$ACC         PairWeight, Dnu_Trial, dDnu_Trial, &
    !$ACC         Dnu_Lo, Dnu_Hi, dDnu_Segment, dDnu_Eq_Flav, OneMinusDnu_Flav, &
    !$ACC         EquilibriumCoeffSum, EquilibriumCoeffCorr, LeptonMultiplierBreakpoint, FamilyChargeAtBreakpoint, &
    !$ACC   FamilyChargeSegmentSlope, FlavorExchangeBreakpoint, &
    !$ACC         PointStatus, NeedEval, StageError, IterCount, &
    !$ACC         ActivePoints, StiffPairPoints, DeviceCounter, &
    !$ACC         StiffGroupFlag, StiffGroupHasEmAbFlav, StiffGroupHaveDir, StiffFamilyActive, &
    !$ACC         StiffGroupNumConst, StiffGroupNumLin, StiffGroupStepSign, &
    !$ACC         NodeReductionTerms, PointReductionSums, NodeIterCount, &
    !$ACC         NeedPrimitiveRecovery, NeedC2PCheck, &
    !$ACC         StepPhaseActive, StepFailReason, StepPointError, StepLeptonConsTest, &
    !$ACC         StepGroupActive, StepGroupFamilyCount, &
    !$ACC         StepFamilyActive, StepFamilyError, StepRadiationChanged, StepRadiationNonZero, &
    !$ACC         StepFamilyResNorm, StepFamilyDnuSum, &
    !$ACC         nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
    !$ACC         StepIsInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
    !$ACC         FlavorBracketState, FlavorBreakpointCountAll, FlavorBreakpointCountFinite, FlavorBracketIdxLo, &
    !$ACC   FlavorBracketIdxHi, FlavorInversionError, &
    !$ACC         FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
    !$ACC         FlavorExch_Min, FlavorExch_Max, FlavorExch_Lo, FlavorExch_Hi, FlavorExch_Try, FlavorExch_Last, &
    !$ACC         FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
    !$ACC         FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
    !$ACC         FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrent_Lo, FlavorCurrent_Hi, FlavorCurrent_Try, &
    !$ACC         FlavorMuonSource_Lo, FlavorMuonSource_Hi, FlavorMuonSource_Try, &
    !$ACC         StepFraction, StepTempGuess, StepBetaNorm, StepLeptonConsResidual, StepLeptonConsInventory, &
    !$ACC         StepFamilyChargeChange, FamilyLeptonMultiplier, StepMuonDestruction1, StepMuonDestruction2, &
    !$ACC         StepMuonChargeWeight, StepMuonMatterWeight, StepFlavorSourceWeight, StepMuonSourceWeight, &
    !$ACC   StepScaledFlavorWeight, &
    !$ACC         nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, AndersonHistoryCount, &
    !$ACC         StatusCode, StageCode, ReasonCode, WorkCounts, &
    !$ACC         RadiationTest, ConservationTest, SourceTest, &
    !$ACC         ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
    !$ACC         HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
    !$ACC         HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
    !$ACC         ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
    !$ACC         PreserveIMDProduction, HasCombinedReactions, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
    !$ACC         D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
    !$ACC         T, Ye, Ym, E, V, &
    !$ACC         T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
    !$ACC         Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
    !$ACC         kT, T_MeV, Log10T, &
    !$ACC         dMatterExchange, dLim_Moments, dLim_Cap, &
    !$ACC         InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
    !$ACC         ConservationRes, ConservationInv, SourceRes, SourceResScale, &
    !$ACC         MuonDestructionRate, ConservedSource, SourceInventory, MomentSourceByProcess )
#endif

    Error = 0
  END SUBROUTINE InitializeBalancedWorkspace


  SUBROUTINE FinalizeBalancedWorkspace()
    ! Release all workspace GPU maps and host allocations.
    IF ( SolverInitialized ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: ChargeSign_ES, NF_RawIn, DI_InitialGuess, W2_Node, W3_Node, dNF_EntryLimit, &
      !$OMP               U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
      !$OMP               LS_A, LS_B, Alpha_FP, &
      !$OMP               dNF, Source, dDI, DI_Uncapped, DI_Capped, &
      !$OMP               Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
      !$OMP               dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
      !$OMP               NumberProduction, NumberRelaxation, FluxDamping, MomentDamping, RadResidual, &
      !$OMP               NF_In, DI_In, InitC2P_Res, &
      !$OMP               Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
      !$OMP               dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EquilibriumIsZero, &
      !$OMP               Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
      !$OMP               FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
      !$OMP               TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
      !$OMP               OpacityByProcess, SpeciesSourceByProcess, &
      !$OMP               FamilyNodeIndex, BreakpointNodeIndex, BreakpointBoundType, InSterbenz, &
      !$OMP               LeptonNodeDirection, LeptonNodeChargeWeight, Dnu_Cap, dDnu_Eq_Cap, &
      !$OMP               PairWeight, Dnu_Trial, dDnu_Trial, &
      !$OMP               Dnu_Lo, Dnu_Hi, dDnu_Segment, dDnu_Eq_Flav, OneMinusDnu_Flav, &
      !$OMP               EquilibriumCoeffSum, EquilibriumCoeffCorr, LeptonMultiplierBreakpoint, FamilyChargeAtBreakpoint, &
      !$OMP   FamilyChargeSegmentSlope, FlavorExchangeBreakpoint, &
      !$OMP               PointStatus, NeedEval, StageError, IterCount, &
      !$OMP               ActivePoints, StiffPairPoints, DeviceCounter, &
      !$OMP               StiffGroupFlag, StiffGroupHasEmAbFlav, StiffGroupHaveDir, StiffFamilyActive, &
      !$OMP               StiffGroupNumConst, StiffGroupNumLin, StiffGroupStepSign, &
      !$OMP               EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
      !$OMP               NodeReductionTerms, PointReductionSums, &
      !$OMP               NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
      !$OMP               StepPhaseActive, StepFailReason, StepPointError, StepLeptonConsTest, &
      !$OMP               StepGroupActive, StepGroupFamilyCount, &
      !$OMP               StepFamilyActive, StepFamilyError, StepRadiationChanged, StepRadiationNonZero, &
      !$OMP               StepFamilyResNorm, StepFamilyDnuSum, &
      !$OMP               nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
      !$OMP               StepIsInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
      !$OMP               FlavorBracketState, FlavorBreakpointCountAll, FlavorBreakpointCountFinite, FlavorBracketIdxLo, &
      !$OMP   FlavorBracketIdxHi, FlavorInversionError, &
      !$OMP               FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
      !$OMP               FlavorExch_Min, FlavorExch_Max, FlavorExch_Lo, FlavorExch_Hi, FlavorExch_Try, FlavorExch_Last, &
      !$OMP               FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
      !$OMP               FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
      !$OMP               FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrent_Lo, FlavorCurrent_Hi, FlavorCurrent_Try, &
      !$OMP               FlavorMuonSource_Lo, FlavorMuonSource_Hi, FlavorMuonSource_Try, &
      !$OMP               StepFraction, StepTempGuess, StepBetaNorm, StepLeptonConsResidual, StepLeptonConsInventory, &
      !$OMP               StepFamilyChargeChange, FamilyLeptonMultiplier, StepMuonDestruction1, StepMuonDestruction2, &
      !$OMP               StepMuonChargeWeight, StepMuonMatterWeight, StepFlavorSourceWeight, StepMuonSourceWeight, &
      !$OMP   StepScaledFlavorWeight, &
      !$OMP               nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, AndersonHistoryCount, &
      !$OMP               StatusCode, StageCode, ReasonCode, WorkCounts, &
      !$OMP               RadiationTest, ConservationTest, SourceTest, &
      !$OMP               ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
      !$OMP               HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
      !$OMP               HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
      !$OMP               ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
      !$OMP               PreserveIMDProduction, HasCombinedReactions, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      !$OMP               D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
      !$OMP               T, Ye, Ym, E, V, &
      !$OMP               T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
      !$OMP               Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
      !$OMP               kT, T_MeV, Log10T, &
      !$OMP               dMatterExchange, dLim_Moments, dLim_Cap, &
      !$OMP               InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
      !$OMP               ConservationRes, ConservationInv, SourceRes, SourceResScale, &
      !$OMP               MuonDestructionRate, ConservedSource, SourceInventory, MomentSourceByProcess )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA &
      !$ACC DELETE( ChargeSign_ES, NF_RawIn, DI_InitialGuess, W2_Node, W3_Node, dNF_EntryLimit, &
      !$ACC         U_FP, G_FP, F_FP, Scale_FP, GVEC, FVEC, U_Base, dU_Try, &
      !$ACC         LS_A, LS_B, Alpha_FP, &
      !$ACC         dNF, Source, dDI, DI_Uncapped, DI_Capped, &
      !$ACC         Dnu_Map, dNF_Map, dDnu_Map, dF_Map, dNF_dDnu, &
      !$ACC         dDnu_Eq_Map, dN_dDnu, dDnu_Corr, dNF_Cap, &
      !$ACC         NumberProduction, NumberRelaxation, FluxDamping, MomentDamping, RadResidual, &
      !$ACC         NF_In, DI_In, InitC2P_Res, &
      !$ACC         Dnu, OneMinusDnu, Dnu_0_Node, OneMinusDnu_0, &
      !$ACC         dDnu_Eq, Inu, Log_F0, Log_OneMinusF0, EquilibriumIsZero, &
      !$ACC         Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
      !$ACC         FlavorGain, FlavorLoss, TotalScatGain, TotalScatLoss, &
      !$ACC         TotalPairGain, TotalPairLoss, TotalFlavScatGain, TotalFlavScatLoss, &
      !$ACC         OpacityByProcess, SpeciesSourceByProcess, &
      !$ACC         FamilyNodeIndex, BreakpointNodeIndex, BreakpointBoundType, InSterbenz, &
      !$ACC         LeptonNodeDirection, LeptonNodeChargeWeight, Dnu_Cap, dDnu_Eq_Cap, &
      !$ACC         PairWeight, Dnu_Trial, dDnu_Trial, &
      !$ACC         Dnu_Lo, Dnu_Hi, dDnu_Segment, dDnu_Eq_Flav, OneMinusDnu_Flav, &
      !$ACC         EquilibriumCoeffSum, EquilibriumCoeffCorr, LeptonMultiplierBreakpoint, FamilyChargeAtBreakpoint, &
      !$ACC   FamilyChargeSegmentSlope, FlavorExchangeBreakpoint, &
      !$ACC         PointStatus, NeedEval, StageError, IterCount, &
      !$ACC         ActivePoints, StiffPairPoints, DeviceCounter, &
      !$ACC         StiffGroupFlag, StiffGroupHasEmAbFlav, StiffGroupHaveDir, StiffFamilyActive, &
      !$ACC         StiffGroupNumConst, StiffGroupNumLin, StiffGroupStepSign, &
      !$ACC         EnergyPairError, EnergyNodeError, NodeError, PairErrorCount, NodeErrorCount, &
      !$ACC         NodeReductionTerms, PointReductionSums, &
      !$ACC         NodeIterCount, NeedPrimitiveRecovery, NeedC2PCheck, &
      !$ACC         StepPhaseActive, StepFailReason, StepPointError, StepLeptonConsTest, &
      !$ACC         StepGroupActive, StepGroupFamilyCount, &
      !$ACC         StepFamilyActive, StepFamilyError, StepRadiationChanged, StepRadiationNonZero, &
      !$ACC         StepFamilyResNorm, StepFamilyDnuSum, &
      !$ACC         nGroupPasses, GroupPass, PassFamilyGroup, PassFlavorGroup, &
      !$ACC         StepIsInitialHistory, FlavorOverflow_Cached, FlavorBound_Cached, &
      !$ACC         FlavorBracketState, FlavorBreakpointCountAll, FlavorBreakpointCountFinite, FlavorBracketIdxLo, &
      !$ACC   FlavorBracketIdxHi, FlavorInversionError, &
      !$ACC         FlavorProbeRight, FlavorProbeRightLoc, FlavorWriteRef, FlavorFoundRoot, FlavorEarlyExact, &
      !$ACC         FlavorExch_Min, FlavorExch_Max, FlavorExch_Lo, FlavorExch_Hi, FlavorExch_Try, FlavorExch_Last, &
      !$ACC         FlavorDir, FlavorRayStep, FlavorLeptonMultLo_e, FlavorLeptonMultLo_mu, &
      !$ACC         FlavorLeptonMultHi_e, FlavorLeptonMultHi_mu, FlavorLeptonMultTry_e, FlavorLeptonMultTry_mu, &
      !$ACC         FlavorLeptonMult_e, FlavorLeptonMult_mu, FlavorCurrent_Lo, FlavorCurrent_Hi, FlavorCurrent_Try, &
      !$ACC         FlavorMuonSource_Lo, FlavorMuonSource_Hi, FlavorMuonSource_Try, &
      !$ACC         StepFraction, StepTempGuess, StepBetaNorm, StepLeptonConsResidual, StepLeptonConsInventory, &
      !$ACC         StepFamilyChargeChange, FamilyLeptonMultiplier, StepMuonDestruction1, StepMuonDestruction2, &
      !$ACC         StepMuonChargeWeight, StepMuonMatterWeight, StepFlavorSourceWeight, StepMuonSourceWeight, &
      !$ACC   StepScaledFlavorWeight, &
      !$ACC         nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, AndersonHistoryCount, &
      !$ACC         StatusCode, StageCode, ReasonCode, WorkCounts, &
      !$ACC         RadiationTest, ConservationTest, SourceTest, &
      !$ACC         ActiveMatter, Enabled, EmAbECIso, BoundMuon, GroupHasPair, GroupHasFlavor, &
      !$ACC         HasGuessT, InitEval, AcceptReady, HaveCoeffState, &
      !$ACC         HaveMu_e, HaveMu_mu, HaveMu_np, LastHaveMu_mu, ReuseNonMuon, ReuseMuon, &
      !$ACC         ValuesReady, Dnu_0_Ready, RatesReady, ActualCoeffs, &
      !$ACC         PreserveIMDProduction, HasCombinedReactions, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      !$ACC         D_old, T_old, Ye_old, Ym_old, E_old, V_old, &
      !$ACC         T, Ye, Ym, E, V, &
      !$ACC         T_Guess, LastCoeffT, LastCoeffYe, LastCoeffYm, LastCoeffYp, LastCoeffMu_mu, &
      !$ACC         Mu_e, Mu_mu, Mu_n, Mu_p, MuonPairCap, &
      !$ACC         kT, T_MeV, Log10T, &
      !$ACC         dMatterExchange, dLim_Moments, dLim_Cap, &
      !$ACC         InitRadNorm, FirstRadScale, FamilySource, SpeciesScale, RadResNorm, &
      !$ACC         ConservationRes, ConservationInv, SourceRes, SourceResScale, &
      !$ACC         MuonDestructionRate, ConservedSource, SourceInventory, MomentSourceByProcess )
#endif
    END IF

    IF ( ALLOCATED(EnergyPairError) )        DEALLOCATE( EnergyPairError )
    IF ( ALLOCATED(EnergyNodeError) )        DEALLOCATE( EnergyNodeError )
    IF ( ALLOCATED(NodeError) )              DEALLOCATE( NodeError )
    IF ( ALLOCATED(PairErrorCount) )         DEALLOCATE( PairErrorCount )
    IF ( ALLOCATED(NodeErrorCount) )         DEALLOCATE( NodeErrorCount )
    IF ( ALLOCATED(NodeIterCount) )          DEALLOCATE( NodeIterCount )
    IF ( ALLOCATED(NodeReductionTerms) )            DEALLOCATE( NodeReductionTerms )
    IF ( ALLOCATED(PointReductionSums) )         DEALLOCATE( PointReductionSums )
    IF ( ALLOCATED(NeedPrimitiveRecovery) )  DEALLOCATE( NeedPrimitiveRecovery )
    IF ( ALLOCATED(NeedC2PCheck) )           DEALLOCATE( NeedC2PCheck )
    IF ( ALLOCATED(StepPhaseActive) )        DEALLOCATE( StepPhaseActive )
    IF ( ALLOCATED(StepFailReason) )         DEALLOCATE( StepFailReason )
    IF ( ALLOCATED(StepPointError) )         DEALLOCATE( StepPointError )
    IF ( ALLOCATED(StepLeptonConsTest) )      DEALLOCATE( StepLeptonConsTest )
    IF ( ALLOCATED(StepGroupActive) )        DEALLOCATE( StepGroupActive )
    IF ( ALLOCATED(StepGroupFamilyCount) )      DEALLOCATE( StepGroupFamilyCount )
    IF ( ALLOCATED(StepFamilyActive) )       DEALLOCATE( StepFamilyActive )
    IF ( ALLOCATED(StepFamilyError) )        DEALLOCATE( StepFamilyError )
    IF ( ALLOCATED(StepRadiationChanged) )         DEALLOCATE( StepRadiationChanged )
    IF ( ALLOCATED(StepRadiationNonZero) )         DEALLOCATE( StepRadiationNonZero )
    IF ( ALLOCATED(StepFamilyResNorm) )      DEALLOCATE( StepFamilyResNorm )
    IF ( ALLOCATED(StepFamilyDnuSum) )       DEALLOCATE( StepFamilyDnuSum )
    IF ( ALLOCATED(nGroupPasses) )           DEALLOCATE( nGroupPasses )
    IF ( ALLOCATED(GroupPass) )              DEALLOCATE( GroupPass )
    IF ( ALLOCATED(PassFamilyGroup) )        DEALLOCATE( PassFamilyGroup )
    IF ( ALLOCATED(PassFlavorGroup) )        DEALLOCATE( PassFlavorGroup )
    IF ( ALLOCATED(StepIsInitialHistory) )  DEALLOCATE( StepIsInitialHistory )
    IF ( ALLOCATED(FlavorOverflow_Cached) )  DEALLOCATE( FlavorOverflow_Cached )
    IF ( ALLOCATED(FlavorBracketState) )        DEALLOCATE( FlavorBracketState )
    IF ( ALLOCATED(FlavorBreakpointCountAll) )         DEALLOCATE( FlavorBreakpointCountAll )
    IF ( ALLOCATED(FlavorBreakpointCountFinite) )         DEALLOCATE( FlavorBreakpointCountFinite )
    IF ( ALLOCATED(FlavorBracketIdxLo) )            DEALLOCATE( FlavorBracketIdxLo )
    IF ( ALLOCATED(FlavorBracketIdxHi) )            DEALLOCATE( FlavorBracketIdxHi )
    IF ( ALLOCATED(FlavorInversionError) )              DEALLOCATE( FlavorInversionError )
    IF ( ALLOCATED(FlavorProbeRight) )       DEALLOCATE( FlavorProbeRight )
    IF ( ALLOCATED(FlavorProbeRightLoc) )    DEALLOCATE( FlavorProbeRightLoc )
    IF ( ALLOCATED(FlavorWriteRef) )         DEALLOCATE( FlavorWriteRef )
    IF ( ALLOCATED(FlavorFoundRoot) )        DEALLOCATE( FlavorFoundRoot )
    IF ( ALLOCATED(FlavorEarlyExact) )       DEALLOCATE( FlavorEarlyExact )
    IF ( ALLOCATED(FlavorExch_Min) )            DEALLOCATE( FlavorExch_Min )
    IF ( ALLOCATED(FlavorExch_Max) )            DEALLOCATE( FlavorExch_Max )
    IF ( ALLOCATED(FlavorExch_Lo) )             DEALLOCATE( FlavorExch_Lo )
    IF ( ALLOCATED(FlavorExch_Hi) )             DEALLOCATE( FlavorExch_Hi )
    IF ( ALLOCATED(FlavorExch_Try) )            DEALLOCATE( FlavorExch_Try )
    IF ( ALLOCATED(FlavorExch_Last) )           DEALLOCATE( FlavorExch_Last )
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
    IF ( ALLOCATED(FlavorCurrent_Lo) )           DEALLOCATE( FlavorCurrent_Lo )
    IF ( ALLOCATED(FlavorCurrent_Hi) )           DEALLOCATE( FlavorCurrent_Hi )
    IF ( ALLOCATED(FlavorCurrent_Try) )          DEALLOCATE( FlavorCurrent_Try )
    IF ( ALLOCATED(FlavorMuonSource_Lo) )        DEALLOCATE( FlavorMuonSource_Lo )
    IF ( ALLOCATED(FlavorMuonSource_Hi) )        DEALLOCATE( FlavorMuonSource_Hi )
    IF ( ALLOCATED(FlavorMuonSource_Try) )       DEALLOCATE( FlavorMuonSource_Try )
    IF ( ALLOCATED(StepFraction) )           DEALLOCATE( StepFraction )
    IF ( ALLOCATED(StepTempGuess) )          DEALLOCATE( StepTempGuess )
    IF ( ALLOCATED(StepBetaNorm) )           DEALLOCATE( StepBetaNorm )
    IF ( ALLOCATED(StepLeptonConsResidual) )       DEALLOCATE( StepLeptonConsResidual )
    IF ( ALLOCATED(StepLeptonConsInventory) )       DEALLOCATE( StepLeptonConsInventory )
    IF ( ALLOCATED(StepFamilyChargeChange) )             DEALLOCATE( StepFamilyChargeChange )
    IF ( ALLOCATED(FamilyLeptonMultiplier) )           DEALLOCATE( FamilyLeptonMultiplier )
    IF ( ALLOCATED(StepMuonDestruction1) )         DEALLOCATE( StepMuonDestruction1 )
    IF ( ALLOCATED(StepMuonDestruction2) )         DEALLOCATE( StepMuonDestruction2 )
    IF ( ALLOCATED(StepMuonChargeWeight) )           DEALLOCATE( StepMuonChargeWeight )
    IF ( ALLOCATED(StepMuonMatterWeight) )           DEALLOCATE( StepMuonMatterWeight )
    IF ( ALLOCATED(StepFlavorSourceWeight) )           DEALLOCATE( StepFlavorSourceWeight )
    IF ( ALLOCATED(StepMuonSourceWeight) )           DEALLOCATE( StepMuonSourceWeight )
    IF ( ALLOCATED(StepScaledFlavorWeight) )        DEALLOCATE( StepScaledFlavorWeight )
    IF ( ALLOCATED(FlavorBound_Cached) )     DEALLOCATE( FlavorBound_Cached )
    IF ( ALLOCATED(ChargeSign_ES) )          DEALLOCATE( ChargeSign_ES )
    IF ( ALLOCATED(NF_RawIn) )               DEALLOCATE( NF_RawIn )
    IF ( ALLOCATED(DI_InitialGuess) )                 DEALLOCATE( DI_InitialGuess )
    IF ( ALLOCATED(W2_Node) )                DEALLOCATE( W2_Node )
    IF ( ALLOCATED(W3_Node) )                DEALLOCATE( W3_Node )
    IF ( ALLOCATED(dNF_EntryLimit) )                DEALLOCATE( dNF_EntryLimit )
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
    IF ( ALLOCATED(NumberProduction) )                   DEALLOCATE( NumberProduction )
    IF ( ALLOCATED(NumberRelaxation) )                  DEALLOCATE( NumberRelaxation )
    IF ( ALLOCATED(FluxDamping) )                DEALLOCATE( FluxDamping )
    IF ( ALLOCATED(MomentDamping) )                   DEALLOCATE( MomentDamping )
    IF ( ALLOCATED(RadResidual) )                 DEALLOCATE( RadResidual )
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
    IF ( ALLOCATED(EquilibriumIsZero) )               DEALLOCATE( EquilibriumIsZero )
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
    IF ( ALLOCATED(OpacityByProcess) )            DEALLOCATE( OpacityByProcess )
    IF ( ALLOCATED(SpeciesSourceByProcess) )          DEALLOCATE( SpeciesSourceByProcess )
    IF ( ALLOCATED(FamilyNodeIndex) )             DEALLOCATE( FamilyNodeIndex )
    IF ( ALLOCATED(BreakpointNodeIndex) )    DEALLOCATE( BreakpointNodeIndex )
    IF ( ALLOCATED(BreakpointBoundType) )    DEALLOCATE( BreakpointBoundType )
    IF ( ALLOCATED(InSterbenz) )             DEALLOCATE( InSterbenz )
    IF ( ALLOCATED(LeptonNodeDirection) )                DEALLOCATE( LeptonNodeDirection )
    IF ( ALLOCATED(LeptonNodeChargeWeight) )             DEALLOCATE( LeptonNodeChargeWeight )
    IF ( ALLOCATED(Dnu_Cap) )                DEALLOCATE( Dnu_Cap )
    IF ( ALLOCATED(dDnu_Eq_Cap) )            DEALLOCATE( dDnu_Eq_Cap )
    IF ( ALLOCATED(PairWeight) )             DEALLOCATE( PairWeight )
    IF ( ALLOCATED(Dnu_Trial) )               DEALLOCATE( Dnu_Trial )
    IF ( ALLOCATED(dDnu_Trial) )              DEALLOCATE( dDnu_Trial )
    IF ( ALLOCATED(Dnu_Lo) )                 DEALLOCATE( Dnu_Lo )
    IF ( ALLOCATED(Dnu_Hi) )                 DEALLOCATE( Dnu_Hi )
    IF ( ALLOCATED(dDnu_Segment) )               DEALLOCATE( dDnu_Segment )
    IF ( ALLOCATED(dDnu_Eq_Flav) )           DEALLOCATE( dDnu_Eq_Flav )
    IF ( ALLOCATED(OneMinusDnu_Flav) )       DEALLOCATE( OneMinusDnu_Flav )
    IF ( ALLOCATED(EquilibriumCoeffSum) )            DEALLOCATE( EquilibriumCoeffSum )
    IF ( ALLOCATED(EquilibriumCoeffCorr) )              DEALLOCATE( EquilibriumCoeffCorr )
    IF ( ALLOCATED(LeptonMultiplierBreakpoint) )                DEALLOCATE( LeptonMultiplierBreakpoint )
    IF ( ALLOCATED(FamilyChargeAtBreakpoint) )              DEALLOCATE( FamilyChargeAtBreakpoint )
    IF ( ALLOCATED(FamilyChargeSegmentSlope) )            DEALLOCATE( FamilyChargeSegmentSlope )
    IF ( ALLOCATED(FlavorExchangeBreakpoint) )            DEALLOCATE( FlavorExchangeBreakpoint )
    IF ( ALLOCATED(PointStatus) )            DEALLOCATE( PointStatus )
    IF ( ALLOCATED(NeedEval) )               DEALLOCATE( NeedEval )
    IF ( ALLOCATED(StageError) )             DEALLOCATE( StageError )
    IF ( ALLOCATED(IterCount) )              DEALLOCATE( IterCount )
    IF ( ALLOCATED(ActivePoints) )           DEALLOCATE( ActivePoints )
    IF ( ALLOCATED(StiffPairPoints) )        DEALLOCATE( StiffPairPoints )
    IF ( ALLOCATED(DeviceCounter) )          DEALLOCATE( DeviceCounter )
    IF ( ALLOCATED(StiffGroupFlag) )         DEALLOCATE( StiffGroupFlag )
    IF ( ALLOCATED(StiffGroupHasEmAbFlav) )  DEALLOCATE( StiffGroupHasEmAbFlav )
    IF ( ALLOCATED(StiffGroupHaveDir) )      DEALLOCATE( StiffGroupHaveDir )
    IF ( ALLOCATED(StiffFamilyActive) )      DEALLOCATE( StiffFamilyActive )
    IF ( ALLOCATED(StiffGroupNumConst) )     DEALLOCATE( StiffGroupNumConst )
    IF ( ALLOCATED(StiffGroupNumLin) )       DEALLOCATE( StiffGroupNumLin )
    IF ( ALLOCATED(StiffGroupStepSign) )     DEALLOCATE( StiffGroupStepSign )
    ChunkUseActiveCompact = .FALSE.
    ChunkActiveCount      = 0
    IF ( ALLOCATED(nGroups) )                DEALLOCATE( nGroups )
    IF ( ALLOCATED(SpeciesGroup) )           DEALLOCATE( SpeciesGroup )
    IF ( ALLOCATED(GroupSpeciesCount) )      DEALLOCATE( GroupSpeciesCount )
    IF ( ALLOCATED(GroupSpecies) )           DEALLOCATE( GroupSpecies )
    IF ( ALLOCATED(AndersonHistoryCount) )                DEALLOCATE( AndersonHistoryCount )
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
    IF ( ALLOCATED(PreserveIMDProduction) )        DEALLOCATE( PreserveIMDProduction )
    IF ( ALLOCATED(HasCombinedReactions) )            DEALLOCATE( HasCombinedReactions )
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
    IF ( ALLOCATED(dMatterExchange) )                DEALLOCATE( dMatterExchange )
    IF ( ALLOCATED(dLim_Moments) )           DEALLOCATE( dLim_Moments )
    IF ( ALLOCATED(dLim_Cap) )               DEALLOCATE( dLim_Cap )
    IF ( ALLOCATED(InitRadNorm) )            DEALLOCATE( InitRadNorm )
    IF ( ALLOCATED(FirstRadScale) )          DEALLOCATE( FirstRadScale )
    IF ( ALLOCATED(FamilySource) )           DEALLOCATE( FamilySource )
    IF ( ALLOCATED(SpeciesScale) )           DEALLOCATE( SpeciesScale )
    IF ( ALLOCATED(RadResNorm) )             DEALLOCATE( RadResNorm )
    IF ( ALLOCATED(ConservationRes) )                  DEALLOCATE( ConservationRes )
    IF ( ALLOCATED(ConservationInv) )                DEALLOCATE( ConservationInv )
    IF ( ALLOCATED(SourceRes) )                  DEALLOCATE( SourceRes )
    IF ( ALLOCATED(SourceResScale) )                DEALLOCATE( SourceResScale )
    IF ( ALLOCATED(MuonDestructionRate) )              DEALLOCATE( MuonDestructionRate )
    IF ( ALLOCATED(ConservedSource) )           DEALLOCATE( ConservedSource )
    IF ( ALLOCATED(SourceInventory) )              DEALLOCATE( SourceInventory )
    IF ( ALLOCATED(MomentSourceByProcess) )           DEALLOCATE( MomentSourceByProcess )

    SolverInitialized = .FALSE.
    Workspace_nE_G          = 0
    Workspace_nSpecies      = 0
    Workspace_nFamilies     = 0
    Workspace_nES           = 0
    nVar_FP           = 0
    nHist_FP          = 0
    nCol_FP           = 0
    Workspace_nX_P          = 0
    Workspace_nMuonPoints          = 0
    FamilyOffset      = 0
    MomentumOffset    = 0
    MaxFamilyNodes    = 0
    nBreakpoints_Max  = 0
    HasDiagnostics    = .FALSE.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( SolverInitialized, Workspace_nE_G, Workspace_nSpecies, Workspace_nFamilies, Workspace_nES, nVar_FP, &
    !$OMP   nHist_FP, nCol_FP, Workspace_nX_P, Workspace_nMuonPoints, FamilyOffset, &
    !$OMP   MomentumOffset, MaxFamilyNodes, nBreakpoints_Max, HasDiagnostics )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( SolverInitialized, Workspace_nE_G, Workspace_nSpecies, Workspace_nFamilies, Workspace_nES, nVar_FP, &
    !$ACC                nHist_FP, nCol_FP, Workspace_nX_P, Workspace_nMuonPoints, FamilyOffset, &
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
    MatterTransfer       = dMatterExchange(:,iX)
    LimitingMoments      = dLim_Moments(:,iX)
    InitialRadiationNorm = InitRadNorm(:,iX)
    FirstRadiationScale  = FirstRadScale(:,iX)
    FamilySource_Out     = FamilySource(:,iX)
    SpeciesScale_Out     = SpeciesScale(:,iX)
    RadiationNorm        = RadResNorm(:,:,iX)
    RadiationTest_Out    = RadiationTest(:,:,iX)
    ConservationResidual = ConservationRes(:,iX)
    ConservationScale    = ConservationInv(:,iX)
    ConservationTest_Out = ConservationTest(:,iX)
    SourceResidual       = SourceRes(:,iX)
    SourceScale          = SourceResScale(:,iX)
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
    MatterTransfer  = dMatterExchange(:,iX)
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
    ConservationResidual = ConservationRes(:,iX)
    ConservationScale    = ConservationInv(:,iX)
    ConservationTest_Out = ConservationTest(:,iX)
    SourceResidual       = SourceRes(:,iX)
    SourceScale          = SourceResScale(:,iX)
    SourceTest_Out       = SourceTest(:,iX)
  END SUBROUTINE GetBalancedPointFailureResult


  SUBROUTINE GetBalancedPointProcessMoments( iX, SourceByProcess )
    ! Host-only accessor for accepted per-process matter-moment source breakdown.
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC)

    IF ( HasDiagnostics ) THEN
      SourceByProcess = MomentSourceByProcess(:,:,iX)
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
    DI_InitialGuess(1,iES,iX)   = D_Est
    DI_InitialGuess(2,iES,iX)   = I1_Ortho
    DI_InitialGuess(3,iES,iX)   = I2_Ortho
    DI_InitialGuess(4,iES,iX)   = I3_Ortho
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
    TotalConservedIncrement = dNF(:,iES,iX) + dNF_EntryLimit(:,iES,iX)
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

    RadiationSource(1) = SpeciesSourceByProcess(1,iES,iProcess,iX)
    RadiationSource(2) = SpeciesSourceByProcess(2,iES,iProcess,iX)
    RadiationSource(3) = SpeciesSourceByProcess(3,iES,iProcess,iX)
    RadiationSource(4) = SpeciesSourceByProcess(4,iES,iProcess,iX)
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
    Production        = NumberProduction(:,iX)
    Relaxation        = NumberRelaxation(:,iX)
    AngularDamp       = FluxDamping(:,iX)
    RadiationResidual = RadResidual(:,:,iX)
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


  PURE INTEGER FUNCTION GetFlavorProcessID( iFlavor ) RESULT( iProcess )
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
  END FUNCTION GetFlavorProcessID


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
    CASE ( iReason_AcceptCheck )
      Reason = 'Candidate acceptance check failed.'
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
