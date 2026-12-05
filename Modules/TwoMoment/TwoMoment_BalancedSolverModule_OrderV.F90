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
  !   Bal_State(1 : 4*nBins, iSlot)          = before-limiting native radiation increments (dN_nu, dF_1:3)
  !   Bal_State(FamOff+1 : +2, iSlot)        = matter electron/muon losses (decreases Ye, Ym)
  !   Bal_State(MomOff+1 : +3, iSlot)        = matter orthonormal momentum losses (decreases beta)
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
    nPairProcesses, PairProcessIDOf, nFlavProcesses, FlavorProcessIDOf, iFlav_IMD, &
    iOp_None, iOp_Init, iOp_BalancedStage, &
    iReason_None, iReason_OK, iReason_InvalidInput, iReason_IncomingRecovery, &
    iReason_InitialResidual, iReason_InitialAccept, iReason_MapFailed, &
    iReason_RestrictFailed, iReason_AndersonFailed, iReason_BudgetExhausted, &
    iReason_DecodeFailed, iReason_ZeroAdvance, iReason_LeptonInvert, &
    iReason_FlavorInvert, iReason_NumberBlock, iReason_WorkspaceNotReady, &
    iReason_StageBypass, iReason_Accepted, &
    ComputeCollisionSources, InSterbenzInterval, ComputeReactionCurrent, &
    AccumulateFamilySource, AccumulateEmissionFamilySource, &
    AccumulateIMDFamilySource, FinalizeFamilySource, &
    ComputeInitialRadiationNorm, CheckAcceptance_TwoMoment_OrderV, CheckConservation
  USE TwoMoment_CollisionCoefficientsModule, ONLY: &
    EvaluateCoefficients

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
  INTEGER :: Bal_nE = 0, Bal_nS = 0, Bal_nF = 0, Bal_nBins = 0, Bal_nVar = 0
  INTEGER :: Bal_nHist = 0, Bal_nCol = 0, Bal_nSlots = 0
  INTEGER :: Bal_FamOff = 0, Bal_MomOff = 0, Bal_MaxFamBins = 0, Bal_nBreak = 0
  LOGICAL :: Bal_HasDiag = .FALSE.

  REAL(DP), ALLOCATABLE :: Bal_ChargeSign(:)

  ! Per-slot stage radiation I/O buffers (trailing dimension = iSlot).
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

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( Bal_Initialized, Bal_nE, Bal_nS, Bal_nF, Bal_nBins, Bal_nVar, &
  !$OMP   Bal_nHist, Bal_nCol, Bal_nSlots, Bal_FamOff, Bal_MomOff, &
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
  !$OMP   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( Bal_Initialized, Bal_nE, Bal_nS, Bal_nF, Bal_nBins, Bal_nVar, &
  !$ACC   Bal_nHist, Bal_nCol, Bal_nSlots, Bal_FamOff, Bal_MomOff, &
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
  !$ACC   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks )
#endif

  PUBLIC :: InitializeBalancedSolverStorage, FinalizeBalancedSolverStorage
  PUBLIC :: SetBalancedSlotBin, GetBalancedSlotBin, GetBalancedSlotProcessSource
  PUBLIC :: GetBalancedSlotDiagnostics, ConfigureReactionGroups
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced_Point
  PUBLIC :: ComputeCappedRadiationLoss
  PUBLIC :: CorrectSpeciesNumberMoments, CorrectSharedLeptonExchange

CONTAINS



  SUBROUTINE InitializeBalancedSolverStorage &
    ( nEnergy, nSpecies, HistoryLength, nSlots, CollectProcessSources, Error )
    ! Allocate and GPU-map all per-slot balanced solver scratch arrays once.
    ! Subsequent calls with matching dimensions and sufficient nSlots are no-ops.
    INTEGER, INTENT(in)  :: nEnergy, nSpecies, HistoryLength, nSlots
    LOGICAL, INTENT(in)  :: CollectProcessSources
    INTEGER, INTENT(out) :: Error

    INTEGER :: nBins, nVar, nCol, nF, MaxFamBins, nBreak, nDiagBins, nDiagSlots
    INTEGER :: iStat, iBin, iS
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nEnergy < 1 .OR. HistoryLength < 1 .OR. nSlots < 1 ) RETURN
    IF ( nSpecies /= 2 .AND. nSpecies /= 6 ) RETURN
    nBins = nEnergy * nSpecies
    IF ( nBins > nMaxStackBins ) RETURN

    NeedAlloc = .NOT. Bal_Initialized &
      .OR. Bal_nE /= nEnergy .OR. Bal_nS /= nSpecies &
      .OR. Bal_nHist /= HistoryLength .OR. Bal_nSlots < nSlots &
      .OR. ( CollectProcessSources .AND. .NOT. Bal_HasDiag )

    IF ( .NOT. NeedAlloc ) THEN
      Error = 0
      RETURN
    END IF

    CALL FinalizeBalancedSolverStorage()

    nF         = nSpecies / 2
    nVar       = nNativeMoments * nBins + nActiveFamilies + nVectorComponents
    nCol       = MAX( 1, HistoryLength - 1 )
    MaxFamBins = 2 * nEnergy
    nBreak     = 2 * MaxFamBins + 1
    IF ( CollectProcessSources ) THEN
      nDiagBins  = nBins
      nDiagSlots = nSlots
    ELSE
      nDiagBins  = 1
      nDiagSlots = 1
    END IF

    ALLOCATE( &
      Bal_ChargeSign(nBins), &
      Bal_NativeIn(4,nBins,nSlots), Bal_PrimEst(4,nBins,nSlots), &
      Bal_NumW(nBins,nSlots), Bal_EnW(nBins,nSlots), Bal_LimNativeOut(4,nBins,nSlots), &
      Bal_State(nVar,nSlots), Bal_MapValue(nVar,nSlots), Bal_MapChange(nVar,nSlots), Bal_RowDenom(nVar,nSlots), &
      Bal_HistValue(nVar,HistoryLength,nSlots), Bal_HistChange(nVar,HistoryLength,nSlots), &
      Bal_AdmissibleState(nVar,nSlots), Bal_CandidateStep(nVar,nSlots), &
      Bal_AndersonF(nVar,HistoryLength,nSlots), Bal_AndersonG(nVar,HistoryLength,nSlots), &
      Bal_AndersonA(nVar,nCol,nSlots), Bal_AndersonFm(nVar,nSlots), Bal_AndersonGm(nVar,nSlots), &
      Bal_AndersonB(nVar,nSlots), Bal_AndersonAlpha(HistoryLength,nSlots), &
      Bal_NativeChange(4,nBins,nSlots), Bal_FluxChange(3,nBins,nSlots), Bal_Source(4,nBins,nSlots), &
      Bal_PrimChange(4,nBins,nSlots), Bal_PrimBefore(4,nBins,nSlots), Bal_PrimAfter(4,nBins,nSlots), &
      Bal_Proposal(4,nBins,nSlots), Bal_ProposalChange(4,nBins,nSlots), Bal_ProposalNative(4,nBins,nSlots), &
      Bal_PrimStep(4,nBins,nSlots), Bal_NativeStep(4,nBins,nSlots), Bal_NativeDensFac(4,nBins,nSlots), &
      Bal_ProposalDep(nBins,nSlots), Bal_NumberFactor(nBins,nSlots), Bal_PopCorr(nBins,nSlots), &
      Bal_FluxRatio(3,nBins,nSlots), &
      Bal_PressRef(3,3,nBins,nSlots), Bal_PressChg(3,3,nBins,nSlots), Bal_PressBefore(3,3,nBins,nSlots), &
      Bal_RecovNativeChg(4,nBins,nSlots), Bal_CandLimNative(4,nBins,nSlots), &
      Bal_Production(nBins,nSlots), Bal_Relaxation(nBins,nSlots), Bal_AngularDamp(nBins,nSlots), &
      Bal_Damping(4,nBins,nSlots), Bal_RadResidual(4,nBins,nSlots), &
      Bal_IncNative(4,nBins,nSlots), Bal_IncPrim(4,nBins,nSlots), &
      Bal_IncNatDef(4,nBins,nSlots), Bal_IncExchDef(4,nBins,nSlots), Bal_IncLimNative(4,nBins,nSlots), &
      Bal_Occ(nBins,nSlots), Bal_ActVac(nBins,nSlots), Bal_Target(nBins,nSlots), Bal_Vac(nBins,nSlots), &
      Bal_Dep(nBins,nSlots), Bal_Flux(3,nBins,nSlots), Bal_OccChg(nBins,nSlots), Bal_FluxChg(3,nBins,nSlots), &
      Bal_LogFD(nBins,nSlots), Bal_LogFDVac(nBins,nSlots), Bal_StructZero(nBins,nSlots), &
      Bal_Chi(nBins,nSlots), Bal_Sigma(nBins,nSlots), &
      Bal_ScatGain(nEnergy,nEnergy,nSpecies,nScatSlots,nSlots), &
      Bal_ScatLoss(nEnergy,nEnergy,nSpecies,nScatSlots,nSlots), &
      Bal_PairGain(nEnergy,nEnergy,nF,nPairSlots,nSlots), &
      Bal_PairLoss(nEnergy,nEnergy,nF,nPairSlots,nSlots), &
      Bal_FlavGain(nEnergy,nEnergy,2,nFlavSlots,nSlots), &
      Bal_FlavLoss(nEnergy,nEnergy,2,nFlavSlots,nSlots), &
      Bal_TotScatGain(nEnergy,nEnergy,nSpecies,nSlots), &
      Bal_TotScatLoss(nEnergy,nEnergy,nSpecies,nSlots), &
      Bal_TotPairGain(nEnergy,nEnergy,nF,nSlots), &
      Bal_TotPairLoss(nEnergy,nEnergy,nF,nSlots), &
      Bal_TotFlavScatGain(nEnergy,nEnergy,2,nSlots), &
      Bal_TotFlavScatLoss(nEnergy,nEnergy,2,nSlots), &
      Bal_SigmaByProc(nDiagBins,nC,nDiagSlots), &
      Bal_SpecSrcByProc(4,nDiagBins,nC,nDiagSlots), &
      Bal_FamBin(MaxFamBins,nTotalFamilies,nSlots), Bal_BrkBin(nBreak,nTotalFamilies,nSlots), &
      Bal_BrkCap(nBreak,nTotalFamilies,nSlots), Bal_InSterbenz(nBins,nSlots), &
      Bal_BinDir(nBins,nSlots), Bal_BinNumW(nBins,nSlots), &
      Bal_CapPop(nBins,nSlots), Bal_CapDep(nBins,nSlots), &
      Bal_Dir(nBins,nSlots), Bal_DensBefore(nBins,nSlots), Bal_DensChg(nBins,nSlots), &
      Bal_PopRef(nBins,nSlots), Bal_PopNext(nBins,nSlots), Bal_PopDelta(nBins,nSlots), &
      Bal_FlavDep(nBins,nSlots), Bal_FlavVac(nBins,nSlots), &
      Bal_TgtCoeff(3,nBins,nSlots), Bal_CoeffCorr(3,nBins,nSlots), &
      Bal_Brk(nBreak,nTotalFamilies,nSlots), Bal_ChgVal(nBreak,nTotalFamilies,nSlots), &
      Bal_ChgSlope(nBreak+1,nTotalFamilies,nSlots), &
      Bal_FlavBreaks(2*nBreak+2,nSlots), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Error = 5
      RETURN
    END IF

    DO iBin = 1, nBins
      iS = ( iBin - 1 ) / nEnergy + 1
      Bal_ChargeSign(iBin) = MERGE( One, -One, MOD( iS, 2 ) == 1 )
    END DO

    Bal_nE          = nEnergy
    Bal_nS          = nSpecies
    Bal_nF          = nF
    Bal_nBins       = nBins
    Bal_nVar        = nVar
    Bal_nHist       = HistoryLength
    Bal_nCol        = nCol
    Bal_nSlots      = nSlots
    Bal_FamOff      = nNativeMoments * nBins
    Bal_MomOff      = Bal_FamOff + nActiveFamilies
    Bal_MaxFamBins  = MaxFamBins
    Bal_nBreak      = nBreak
    Bal_HasDiag     = CollectProcessSources
    Bal_Initialized = .TRUE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO &
    !$OMP ( Bal_Initialized, Bal_nE, Bal_nS, Bal_nF, Bal_nBins, Bal_nVar, &
    !$OMP   Bal_nHist, Bal_nCol, Bal_nSlots, Bal_FamOff, Bal_MomOff, &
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
    !$OMP   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( Bal_Initialized, Bal_nE, Bal_nS, Bal_nF, Bal_nBins, Bal_nVar, &
    !$ACC   Bal_nHist, Bal_nCol, Bal_nSlots, Bal_FamOff, Bal_MomOff, &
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
    !$ACC   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks )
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
    !$OMP   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks )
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
    !$ACC   Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks )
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
      Bal_TgtCoeff, Bal_CoeffCorr, Bal_Brk, Bal_ChgVal, Bal_ChgSlope, Bal_FlavBreaks )

    Bal_Initialized = .FALSE.
    Bal_nE          = 0
    Bal_nS          = 0
    Bal_nF          = 0
    Bal_nBins       = 0
    Bal_nVar        = 0
    Bal_nHist       = 0
    Bal_nCol        = 0
    Bal_nSlots      = 0
    Bal_HasDiag     = .FALSE.

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO( Bal_Initialized, Bal_nE, Bal_nS, Bal_nBins, Bal_nSlots, Bal_HasDiag )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( Bal_Initialized, Bal_nE, Bal_nS, Bal_nBins, Bal_nSlots, Bal_HasDiag )
#endif
  END SUBROUTINE FinalizeBalancedSolverStorage


  SUBROUTINE SetBalancedSlotBin &
    ( iSlot, iBin, N_In, F1_Ortho, F2_Ortho, F3_Ortho, &
      D_Est, I1_Ortho, I2_Ortho, I3_Ortho, NumWeight, EnergyWeight )
    ! Populate one spectral bin of slot iSlot before calling the balanced solver.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iSlot, iBin
    REAL(DP), INTENT(in) :: N_In, F1_Ortho, F2_Ortho, F3_Ortho
    REAL(DP), INTENT(in) :: D_Est, I1_Ortho, I2_Ortho, I3_Ortho
    REAL(DP), INTENT(in) :: NumWeight, EnergyWeight

    Bal_NativeIn(1,iBin,iSlot) = N_In
    Bal_NativeIn(2,iBin,iSlot) = F1_Ortho
    Bal_NativeIn(3,iBin,iSlot) = F2_Ortho
    Bal_NativeIn(4,iBin,iSlot) = F3_Ortho
    Bal_PrimEst(1,iBin,iSlot)  = D_Est
    Bal_PrimEst(2,iBin,iSlot)  = I1_Ortho
    Bal_PrimEst(3,iBin,iSlot)  = I2_Ortho
    Bal_PrimEst(4,iBin,iSlot)  = I3_Ortho
    Bal_NumW(iBin,iSlot)       = NumWeight
    Bal_EnW(iBin,iSlot)        = EnergyWeight
  END SUBROUTINE SetBalancedSlotBin


  SUBROUTINE GetBalancedSlotBin &
    ( iSlot, iBin, OccOut, FluxOut, DepOut, TotalNativeInc, NativeInOut )
    ! Read accepted spectral bin outputs for slot iSlot (TotalNativeInc includes
    ! collision increment plus separately tallied entry/final limiting increments).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, iBin
    REAL(DP), INTENT(out) :: OccOut, FluxOut(3), DepOut, TotalNativeInc(4), NativeInOut(4)

    OccOut         = Bal_Occ(iBin,iSlot)
    FluxOut(1)     = Bal_Flux(1,iBin,iSlot)
    FluxOut(2)     = Bal_Flux(2,iBin,iSlot)
    FluxOut(3)     = Bal_Flux(3,iBin,iSlot)
    DepOut         = Bal_Dep(iBin,iSlot)
    TotalNativeInc = Bal_NativeChange(:,iBin,iSlot) + Bal_LimNativeOut(:,iBin,iSlot)
    NativeInOut    = Bal_NativeIn(:,iBin,iSlot)
  END SUBROUTINE GetBalancedSlotBin


  SUBROUTINE GetBalancedSlotProcessSource( iSlot, iBin, iProc, RadSrc )
    ! Read accepted per-process comoving spectral radiation source (when collected).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, iBin, iProc
    REAL(DP), INTENT(out) :: RadSrc(4)

    RadSrc(1) = Bal_SpecSrcByProc(1,iBin,iProc,iSlot)
    RadSrc(2) = Bal_SpecSrcByProc(2,iBin,iProc,iSlot)
    RadSrc(3) = Bal_SpecSrcByProc(3,iBin,iProc,iSlot)
    RadSrc(4) = Bal_SpecSrcByProc(4,iBin,iProc,iSlot)
  END SUBROUTINE GetBalancedSlotProcessSource


  SUBROUTINE GetBalancedSlotDiagnostics &
    ( iSlot, nBins, nHist, nE, nF, PrimBefore, PrimChange, PressBefore, NativeChange, &
      Production, Relaxation, AngularDamp, RadResidual, IncNative, IncPrim, &
      TargetValues, Vacancies, Chi, PairGain, PairLoss, AndersonAlpha )
    ! Host-only diagnostic snapshot of slot iSlot for SandBox replay tools.
    INTEGER,  INTENT(in)  :: iSlot, nBins, nHist, nE, nF
    REAL(DP), INTENT(out) :: PrimBefore(4,nBins), PrimChange(4,nBins), PressBefore(3,3,nBins)
    REAL(DP), INTENT(out) :: NativeChange(4,nBins), Production(nBins), Relaxation(nBins)
    REAL(DP), INTENT(out) :: AngularDamp(nBins), RadResidual(4,nBins)
    REAL(DP), INTENT(out) :: IncNative(4,nBins), IncPrim(4,nBins)
    REAL(DP), INTENT(out) :: TargetValues(nBins), Vacancies(nBins), Chi(nBins)
    REAL(DP), INTENT(out) :: PairGain(nE,nE,nF,nPairSlots), PairLoss(nE,nE,nF,nPairSlots)
    REAL(DP), INTENT(out) :: AndersonAlpha(nHist)

    PrimBefore    = Bal_PrimBefore(:,:,iSlot)
    PrimChange    = Bal_PrimChange(:,:,iSlot)
    PressBefore   = Bal_PressBefore(:,:,:,iSlot)
    NativeChange  = Bal_NativeChange(:,:,iSlot)
    Production    = Bal_Production(:,iSlot)
    Relaxation    = Bal_Relaxation(:,iSlot)
    AngularDamp   = Bal_AngularDamp(:,iSlot)
    RadResidual   = Bal_RadResidual(:,:,iSlot)
    IncNative     = Bal_IncNative(:,:,iSlot)
    IncPrim       = Bal_IncPrim(:,:,iSlot)
    TargetValues  = Bal_Target(:,iSlot)
    Vacancies     = Bal_Vac(:,iSlot)
    Chi           = Bal_Chi(:,iSlot)
    PairGain      = Bal_PairGain(:,:,:,:,iSlot)
    PairLoss      = Bal_PairLoss(:,:,:,:,iSlot)
    AndersonAlpha = Bal_AndersonAlpha(:,iSlot)
  END SUBROUTINE GetBalancedSlotDiagnostics


  SUBROUTINE ConfigureReactionGroups &
    ( nE, nS, Enabled, nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, &
      GroupHasPair, GroupHasFlavor )
    ! Build connected species reaction-group topology for one point's process mask.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in)  :: nE, nS
    LOGICAL, INTENT(in)  :: Enabled(nCollisionProcesses)
    INTEGER, INTENT(out) :: nGroups
    INTEGER, INTENT(out) :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER, INTENT(out) :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL, INTENT(out) :: GroupHasPair(nMaxSpecies), GroupHasFlavor(nMaxSpecies)

    INTEGER :: iS, iS2, iF, gA, gB, gKeep, gDrop, iGrp, GroupMap(nMaxSpecies)
    LOGICAL :: SpActive(nMaxSpecies), HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor

    HasScat    = ( Enabled(iProc_NNS) .OR. Enabled(iProc_NES) .OR. Enabled(iProc_NMS) ) .AND. ( nE > 1 )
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
      DO iF = 1, nS / 2
        gA = SpeciesGroup(2*iF - 1)
        gB = SpeciesGroup(2*iF)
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


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Point &
    ( iSlot, nEnergy, nSpecies, dt, Cap, Rtol, SourceTolerance, &
      D_In, T_In, Ye_In, Ym_In, E_In, V_In, &
      T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      ActiveMatter, Enabled, EmAbECIso, InteractionsEnabled, &
      BoundMuonCoefficients, CollectProcessSources, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, MaxWallTime, &
      Accepted, StatusCode, OpCode, ReasonCode, WorkCounts, WorkSeconds, &
      T_Out, Ye_Out, Ym_Out, E_Out, V_Out, MatterTransfer, &
      LimitingMoments, InitialRadiationNorm, FirstRadiationScale, FamilySource, &
      SpeciesScale, RadiationNorm, RadiationTest, &
      ConservationResidual, ConservationScale, ConservationTest, &
      SourceResidual, SourceScale, SourceTest, SourceByProcess )
    ! Single conserved-variable Anderson loop (sec:couplednative) on slot iSlot.
    ! Caller populates Bal_NativeIn, Bal_PrimEst, Bal_NumW, Bal_EnW via SetBalancedSlotBin
    ! before entry and reads accepted spectral moments via GetBalancedSlotBin after exit.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, nEnergy, nSpecies
    REAL(DP), INTENT(in)  :: dt, Cap, Rtol, SourceTolerance
    REAL(DP), INTENT(in)  :: D_In, T_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)  :: T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in)  :: ActiveMatter(6), Enabled(nCollisionProcesses), EmAbECIso(4)
    LOGICAL,  INTENT(in)  :: InteractionsEnabled, BoundMuonCoefficients, CollectProcessSources
    INTEGER,  INTENT(in)  :: MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: MaxWallTime
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: StatusCode, OpCode, ReasonCode, WorkCounts(nWorkCounts)
    REAL(DP), INTENT(out) :: WorkSeconds(nWorkTimers)
    REAL(DP), INTENT(out) :: T_Out, Ye_Out, Ym_Out, E_Out, V_Out(3), MatterTransfer(6)
    REAL(DP), INTENT(out) :: LimitingMoments(7), InitialRadiationNorm(6), FirstRadiationScale(6), FamilySource(3)
    REAL(DP), INTENT(out) :: SpeciesScale(6), RadiationNorm(4,6)
    INTEGER,  INTENT(out) :: RadiationTest(4,6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    INTEGER,  INTENT(out) :: ConservationTest(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScale(7)
    INTEGER,  INTENT(out) :: SourceTest(7)
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC)

    INTEGER  :: Error, FailureBin, iBin, iIter, iSpecies, iFamily, RecIters, iDiagSlot
    INTEGER  :: nBins, nHist, nGroups, EvalOp, EvalReason
    INTEGER  :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER  :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL  :: GroupHasPair(nMaxSpecies), GroupHasFlavor(nMaxSpecies)
    LOGICAL  :: InitialEval, HasSelectedT, HaveCoeffState, AcceptReady, BypassFlag, ExchFromRec
    LOGICAL  :: RecoverT, NeedEq, NeedMicro
    LOGICAL  :: PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL  :: ValuesReady, EquilibriumReady, RatesReady, ActualCoeffs, MetricAccepted
    REAL(DP) :: PhysT, PhysYe, PhysYm, PhysE, PhysV(3), SelectedT, CandidateT
    REAL(DP) :: RecoveredT, MuE, MuM, ThermalE, MuonZeroCap
    REAL(DP) :: LastCoeffT, LastCoeffYe, LastCoeffYm, ForwardRef(4)
    REAL(DP) :: CandLimMoments(7), MuonDestruction(2), NativeSource(7), SourceInventory(7)
    REAL(DP) :: ResConservation(6), ResTauCons, ResMatterSource(6)
    REAL(DP) :: ResConsInv(7), ResMatSrcInv(7), CompOut(2), CompIn(2)
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    INTEGER(INT64) :: StartTick, TickRate, CurTick, SecTick
#endif

    Accepted             = .FALSE.
    StatusCode           = 1
    OpCode               = iOp_BalancedStage
    ReasonCode           = iReason_WorkspaceNotReady
    WorkCounts           = 0
    WorkSeconds          = Zero
    T_Out                = T_In
    Ye_Out               = Ye_In
    Ym_Out               = Ym_In
    E_Out                = E_In
    V_Out                = V_In
    MatterTransfer       = Zero
    LimitingMoments      = Zero
    InitialRadiationNorm = Zero
    FirstRadiationScale  = Zero
    FamilySource         = Zero
    SpeciesScale         = Zero
    RadiationNorm        = Zero
    RadiationTest        = 0
    ConservationResidual = Zero
    ConservationScale    = Zero
    ConservationTest     = 0
    SourceResidual       = Zero
    SourceScale          = Zero
    SourceTest           = 0
    SourceByProcess      = Zero

    nBins = nEnergy * nSpecies
    IF ( .NOT. Bal_Initialized .OR. iSlot < 1 .OR. iSlot > Bal_nSlots ) RETURN
    IF ( Bal_nE /= nEnergy .OR. Bal_nS /= nSpecies .OR. Bal_nBins /= nBins ) RETURN
    IF ( CollectProcessSources .AND. .NOT. Bal_HasDiag ) RETURN
    IF ( dt < Zero .OR. MaxUpdates < 0 ) THEN
      ReasonCode = iReason_InvalidInput
      RETURN
    END IF

    CALL ConfigureReactionGroups &
      ( nEnergy, nSpecies, Enabled, nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, &
        GroupHasPair, GroupHasFlavor )

    Bal_NativeChange(:,:,iSlot)   = Zero
    Bal_FluxChange(:,:,iSlot)     = Zero
    Bal_LimNativeOut(:,:,iSlot)   = Zero
    Bal_PrimChange(:,:,iSlot)     = Zero
    Bal_State(:,iSlot)            = Zero
    Bal_MapValue(:,iSlot)         = Zero
    Bal_MapChange(:,iSlot)        = Zero
    Bal_AndersonAlpha(:,iSlot)    = Zero
    Bal_StructZero(:,iSlot)       = .FALSE.
    IF ( CollectProcessSources ) Bal_SpecSrcByProc(:,:,:,iSlot) = Zero

    nHist            = 0
    InitialEval      = .TRUE.
    HasSelectedT     = .FALSE.
    HaveCoeffState   = .FALSE.
    AcceptReady      = .FALSE.
    ValuesReady      = .FALSE.
    EquilibriumReady = .FALSE.
    RatesReady       = .FALSE.
    ActualCoeffs     = .FALSE.
    PreserveIMDProd  = .FALSE.
    HasCombined      = .FALSE.
    HasAnyScat       = .FALSE.
    HasAnyPair       = .FALSE.
    HasAnyFlavScat   = .FALSE.
    PhysT            = T_In
    PhysYe           = Ye_In
    PhysYm           = Ym_In
    PhysE            = E_In
    PhysV            = V_In
    SelectedT        = T_In
    RecoveredT       = T_In
    MuE              = Zero
    MuM              = Zero
    ThermalE         = Zero
    MuonZeroCap      = Zero
    LastCoeffT       = Zero
    LastCoeffYe      = Zero
    LastCoeffYm      = Zero
    CandLimMoments   = Zero
    MuonDestruction  = Zero
    NativeSource     = Zero
    SourceInventory  = Zero
    ResConservation  = Zero
    ResTauCons       = Zero
    ResMatterSource  = Zero
    ResConsInv       = Zero
    ResMatSrcInv     = Zero

    IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
      Bal_Occ(:,iSlot)    = Bal_PrimEst(1,:,iSlot)
      Bal_Flux(:,:,iSlot) = Bal_PrimEst(2:4,:,iSlot)
      Bal_Dep(:,iSlot)    = Zero
      Accepted            = .TRUE.
      StatusCode          = 0
      OpCode              = iOp_BalancedStage
      ReasonCode          = iReason_StageBypass
      RETURN
    END IF

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( StartTick, TickRate )
    SecTick = StartTick
#endif
    CALL InitializeIncomingRadiation &
      ( nBins, Bal_NativeIn(:,:,iSlot), Bal_PrimEst(:,:,iSlot), V_In, Cap, &
        InteractionsEnabled, MaxRecoveryIterations, &
        Bal_IncPrim(:,:,iSlot), Bal_IncNatDef(:,:,iSlot), Bal_IncExchDef(:,:,iSlot), &
        Bal_IncLimNative(:,:,iSlot), RecIters, ExchFromRec, BypassFlag, Error, FailureBin )
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( CurTick )
    IF ( TickRate > 0_INT64 ) WorkSeconds(iTime_Recovery) = REAL( CurTick - SecTick, DP ) / REAL( TickRate, DP )
#endif
    IF ( Error /= 0 ) THEN
      StatusCode = Error
      OpCode     = iOp_BalancedStage
      ReasonCode = iReason_IncomingRecovery
      RETURN
    END IF

    WorkCounts(iWork_RecoverySteps) = RecIters

    ! sec:limitedincoming: tally entry limiting separately; never transfer to matter.
    Bal_LimNativeOut(:,:,iSlot) = Bal_IncLimNative(:,:,iSlot)
    DO iBin = 1, nBins
      iSpecies = ( iBin - 1 ) / nEnergy + 1
      iFamily  = ( iSpecies + 1 ) / 2
      LimitingMoments(iFamily) = LimitingMoments(iFamily) &
        + Bal_ChargeSign(iBin) * Bal_NumW(iBin,iSlot) * Bal_LimNativeOut(1,iBin,iSlot)
      LimitingMoments(4:7) = LimitingMoments(4:7) &
        + Bal_EnW(iBin,iSlot) * Bal_IncExchDef(:,iBin,iSlot)
    END DO
    Bal_IncNative(:,:,iSlot)   = Bal_NativeIn(:,:,iSlot) + Bal_IncLimNative(:,:,iSlot)
    Bal_IncExchDef(:,:,iSlot)  = Zero
    Bal_PrimBefore(:,:,iSlot)  = Bal_IncPrim(:,:,iSlot)
    Bal_PrimAfter(:,:,iSlot)   = Bal_IncPrim(:,:,iSlot)
    Bal_CandLimNative(:,:,iSlot) = Zero
    CandLimMoments             = Zero

    DO iBin = 1, nBins
      CALL ComputeMinerboPressure_Scalar( Bal_IncPrim(1,iBin,iSlot), Bal_IncPrim(2:4,iBin,iSlot), &
                                          Bal_PressRef(:,:,iBin,iSlot), Error )
      IF ( Error /= 0 ) THEN
        StatusCode = Error
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_IncomingRecovery
        RETURN
      END IF
      ForwardRef(1)   = Bal_IncPrim(1,iBin,iSlot) + DOT_PRODUCT( V_In, Bal_IncPrim(2:4,iBin,iSlot) )
      ForwardRef(2:4) = Bal_IncPrim(2:4,iBin,iSlot) + MATMUL( Bal_PressRef(:,:,iBin,iSlot), V_In )
      Bal_IncNatDef(:,iBin,iSlot) = ForwardRef - Bal_IncNative(:,iBin,iSlot)
    END DO

    Bal_PrimChange(1,:,iSlot) = -Bal_IncNatDef(1,:,iSlot)
    MatterTransfer(3)         = -DOT_PRODUCT( Bal_EnW(:,iSlot), Bal_IncNatDef(1,:,iSlot) )
    PhysE                     = E_In - MatterTransfer(3)

    DO iIter = 0, MaxUpdates
      IF ( InitialEval ) THEN
        Bal_NativeChange(:,:,iSlot) = Zero
        Bal_FluxChange(:,:,iSlot)   = Zero
      ELSE IF ( .NOT. HasSelectedT ) THEN
        CALL DecodeConservedState &
          ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
            Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
            PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, RecIters, Error )
        IF ( Error /= 0 ) THEN
          StatusCode = Error
          OpCode     = iOp_BalancedStage
          ReasonCode = iReason_DecodeFailed
          EXIT
        END IF
      END IF

      NeedEq    = .TRUE.
      NeedMicro = .TRUE.
      RecoverT  = ( .NOT. InitialEval ) .AND. ( .NOT. HasSelectedT )
      IF ( InitialEval ) RecoverT = ( PhysE /= E_In )
      IF ( HasSelectedT ) PhysT = SelectedT

      IF ( HaveCoeffState .AND. .NOT. RecoverT ) THEN
        IF ( PhysT == LastCoeffT .AND. PhysYe == LastCoeffYe .AND. PhysYm == LastCoeffYm ) THEN
          NeedEq    = .FALSE.
          NeedMicro = .FALSE.
        END IF
      END IF

      IF ( NeedMicro .AND. WorkCounts(iWork_CoefficientEvaluations) >= MaxCoefficientEvaluations ) THEN
        StatusCode = 7
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_BudgetExhausted
        EXIT
      END IF

      iDiagSlot = MERGE( iSlot, 1, Bal_HasDiag )
      CALL EvaluateCoefficients &
        ( iSlot, D_In, T_In, Ye_In, PhysT, PhysYe, PhysYm, PhysV, Cap, PhysE, &
          RecoverT, NeedEq, NeedMicro, BoundMuonCoefficients, CollectProcessSources, &
          ActiveMatter(1), ActiveMatter(2), EmAbECIso, Enabled, Bal_NumW(:,iSlot), &
          HaveCoeffState, LastCoeffT, LastCoeffYe, LastCoeffYm, &
          RecoveredT, MuE, MuM, ThermalE, MuonZeroCap, &
          Bal_Target(:,iSlot), Bal_Vac(:,iSlot), Bal_LogFD(:,iSlot), Bal_LogFDVac(:,iSlot), &
          Bal_StructZero(:,iSlot), Bal_Chi(:,iSlot), Bal_Sigma(:,iSlot), &
          Bal_ScatGain(:,:,:,:,iSlot), Bal_ScatLoss(:,:,:,:,iSlot), &
          Bal_PairGain(:,:,:,:,iSlot), Bal_PairLoss(:,:,:,:,iSlot), &
          Bal_FlavGain(:,:,:,:,iSlot), Bal_FlavLoss(:,:,:,:,iSlot), &
          Bal_TotScatGain(:,:,:,iSlot), Bal_TotScatLoss(:,:,:,iSlot), &
          Bal_TotPairGain(:,:,:,iSlot), Bal_TotPairLoss(:,:,:,iSlot), &
          Bal_TotFlavScatGain(:,:,:,iSlot), Bal_TotFlavScatLoss(:,:,:,iSlot), &
          Bal_SigmaByProc(:,:,iDiagSlot), &
          PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
          ValuesReady, EquilibriumReady, RatesReady, ActualCoeffs, &
          WorkCounts(iWork_TargetEvaluations), WorkCounts(iWork_CoefficientEvaluations), &
          Error, EvalOp, EvalReason )
      WorkCounts(iWork_CoefficientCalls) = WorkCounts(iWork_CoefficientCalls) + 1
      IF ( Error /= 0 ) THEN
        StatusCode = Error
        OpCode     = EvalOp
        ReasonCode = EvalReason
        EXIT
      END IF

      PhysT          = RecoveredT
      LastCoeffT     = PhysT
      LastCoeffYe    = PhysYe
      LastCoeffYm    = PhysYm
      HaveCoeffState = .TRUE.
      HasSelectedT   = .FALSE.

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( SecTick )
#endif
      CALL EvaluateConservedResidual &
        ( iSlot, nEnergy, nSpecies, dt, Cap, Enabled, ActiveMatter, &
          PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
          PhysV, MatterTransfer, FamilySource, NativeSource, SourceInventory, MuonDestruction, &
          ResConservation, ResTauCons, ResMatterSource, ResConsInv, ResMatSrcInv, Error )
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( CurTick )
      IF ( TickRate > 0_INT64 ) &
        WorkSeconds(iTime_Source) = WorkSeconds(iTime_Source) + REAL( CurTick - SecTick, DP ) / REAL( TickRate, DP )
#endif
      WorkCounts(iWork_SourceEvaluations) = WorkCounts(iWork_SourceEvaluations) + 1
      IF ( Error /= 0 ) THEN
        StatusCode = Error
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_InitialResidual
        EXIT
      END IF

      IF ( .NOT. AcceptReady ) THEN
        CALL ComputeInitialRadiationNorm &
          ( nEnergy, nSpecies, Bal_NumW(:,iSlot), Bal_RadResidual(:,:,iSlot), &
            Bal_Damping(:,:,iSlot), InitialRadiationNorm, Error )
        IF ( Error /= 0 ) THEN
          StatusCode = Error
          OpCode     = iOp_BalancedStage
          ReasonCode = iReason_InitialAccept
          EXIT
        END IF
        AcceptReady = .TRUE.
      END IF

      CompOut(1) = PhysYe
      CompOut(2) = PhysYm
      CompIn(1)  = Ye_In
      CompIn(2)  = Ym_In
      CALL CheckAcceptance_TwoMoment_OrderV &
        ( nEnergy, nSpecies, Cap, Bal_NumW(:,iSlot), InitialRadiationNorm, &
          Bal_Occ(:,iSlot), Bal_Flux(:,:,iSlot), PhysV, CompOut, CompIn, ActiveMatter(1:2), &
          Bal_RadResidual(:,:,iSlot), ResConservation, ResTauCons, ResMatterSource, &
          ResConsInv, ResMatSrcInv, Bal_Damping(:,:,iSlot), Rtol, SourceTolerance, &
          MetricAccepted, RadiationTest, ConservationTest, SourceTest, &
          RadiationNorm, SpeciesScale, ConservationResidual, ConservationScale, &
          SourceResidual, SourceScale, Error )
      IF ( Error /= 0 ) THEN
        StatusCode = Error
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_InitialAccept
        EXIT
      END IF

      IF ( InitialEval ) FirstRadiationScale = SpeciesScale
      IF ( MetricAccepted .AND. NativeConsistencyPasses( iSlot, nEnergy, nSpecies, Rtol, SpeciesScale ) ) THEN
        Accepted   = .TRUE.
        StatusCode = 0
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_Accepted
        EXIT
      END IF
      IF ( iIter == MaxUpdates ) THEN
        StatusCode = 7
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_BudgetExhausted
        EXIT
      END IF

      Bal_AdmissibleState(:,iSlot) = Bal_State(:,iSlot)
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( SecTick )
#endif
      CALL FormConservedMap &
        ( iSlot, nEnergy, nSpecies, dt, Cap, Enabled, ActiveMatter, &
          nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasPair, GroupHasFlavor, &
          PreserveIMDProd, HasCombined, HasAnyPair, HasAnyFlavScat, &
          PhysT, PhysYm, PhysV, MuM, MuonZeroCap, MuonDestruction, ResConservation, Error, EvalReason )
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( CurTick )
      IF ( TickRate > 0_INT64 ) &
        WorkSeconds(iTime_NumberBlock) = WorkSeconds(iTime_NumberBlock) + REAL( CurTick - SecTick, DP ) / REAL( TickRate, DP )
#endif
      WorkCounts(iWork_NumberBlockSolves) = WorkCounts(iWork_NumberBlockSolves) + 1
      IF ( Error /= 0 ) THEN
        StatusCode = Error
        OpCode     = iOp_BalancedStage
        ReasonCode = EvalReason
        EXIT
      END IF
      IF ( ALL( Bal_MapChange(:,iSlot) == Zero ) ) THEN
        StatusCode = 7
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_ZeroAdvance
        EXIT
      END IF

      Bal_CandidateStep(:,iSlot) = Bal_MapChange(:,iSlot)
      CandidateT                 = PhysT
      CALL RestrictPrimaryCandidate &
        ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
          Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
          CandidateT, .FALSE., .TRUE., &
          PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, &
          SelectedT, HasSelectedT, WorkCounts, WorkSeconds, Error )
      IF ( Error /= 0 ) THEN
        StatusCode = Error
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_RestrictFailed
        EXIT
      END IF

      Bal_MapValue(:,iSlot)  = Bal_State(:,iSlot)
      Bal_MapChange(:,iSlot) = Bal_CandidateStep(:,iSlot)
      Bal_State(:,iSlot)     = Bal_AdmissibleState(:,iSlot)

      CALL AdvanceConstrainedAnderson &
        ( iSlot, nEnergy, nSpecies, dt, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
          Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
          nHist, SpeciesScale, SourceScale, ResConsInv, &
          PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, &
          SelectedT, HasSelectedT, WorkCounts, WorkSeconds, Error )
      IF ( Error /= 0 ) THEN
        StatusCode = Error
        OpCode     = iOp_BalancedStage
        ReasonCode = iReason_AndersonFailed
        EXIT
      END IF

      InitialEval                 = .FALSE.
      WorkCounts(iWork_Updates)   = WorkCounts(iWork_Updates) + 1
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( CurTick )
      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          StatusCode = 7
          OpCode     = iOp_BalancedStage
          ReasonCode = iReason_BudgetExhausted
          EXIT
        END IF
      END IF
#endif
    END DO

    T_Out  = PhysT
    Ye_Out = PhysYe
    Ym_Out = PhysYm
    E_Out  = PhysE
    V_Out  = PhysV

    IF ( CollectProcessSources ) THEN
      SourceByProcess              = Zero
      Bal_SpecSrcByProc(:,:,:,iSlot) = Zero
      IF ( RatesReady .AND. ValuesReady ) THEN
        CALL ComputeCollisionSources &
          ( nEnergy, nSpecies, Enabled, Bal_NumW(:,iSlot), Bal_EnW(:,iSlot), &
            Bal_Target(:,iSlot), Bal_Vac(:,iSlot), Bal_Dep(:,iSlot), Bal_Flux(:,:,iSlot), &
            Bal_Occ(:,iSlot), Bal_ActVac(:,iSlot), &
            Bal_Chi(:,iSlot), Bal_Sigma(:,iSlot), &
            Bal_ScatGain(:,:,:,:,iSlot), Bal_ScatLoss(:,:,:,:,iSlot), &
            Bal_PairGain(:,:,:,:,iSlot), Bal_PairLoss(:,:,:,:,iSlot), &
            Bal_FlavGain(:,:,:,:,iSlot), Bal_FlavLoss(:,:,:,:,iSlot), &
            Bal_TotScatGain(:,:,:,iSlot), Bal_TotScatLoss(:,:,:,iSlot), &
            Bal_TotPairGain(:,:,:,iSlot), Bal_TotPairLoss(:,:,:,iSlot), &
            Bal_TotFlavScatGain(:,:,:,iSlot), Bal_TotFlavScatLoss(:,:,:,iSlot), &
            Bal_SigmaByProc(:,:,iSlot), &
            PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
            .TRUE., .FALSE., .FALSE., .FALSE., .FALSE., .TRUE., &
            Bal_Source(1,:,iSlot), Bal_Source(2:4,:,iSlot), FamilySource, &
            Bal_Production(:,iSlot), Bal_Relaxation(:,iSlot), Bal_AngularDamp(:,iSlot), &
            SourceInventory, NativeSource, MuonDestruction, SourceByProcess, &
            Bal_SpecSrcByProc(:,:,:,iSlot), Error )
      END IF
    END IF

    IF ( Accepted ) THEN
      Bal_LimNativeOut(:,:,iSlot) = Bal_LimNativeOut(:,:,iSlot) + Bal_CandLimNative(:,:,iSlot)
      LimitingMoments             = LimitingMoments + CandLimMoments
    END IF
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Point


  SUBROUTINE DecodeConservedCandidate &
    ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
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
    INTEGER,  INTENT(in)  :: iSlot, nEnergy, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)  :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(in)  :: FamilyChange(2), MomentumChange(3), T_Guess
    REAL(DP), INTENT(out) :: MatterChange(6), T_Out, Ye_Out, Ym_Out, V_Out(3), E_Out
    REAL(DP), INTENT(out) :: LimitingMoments(7)
    INTEGER,  INTENT(out) :: RecoveryIterations, Error

    INTEGER  :: iBin, iSpecies, iFamily, nBins, BinIters, BinErr
    REAL(DP) :: NativeCand(4), Beta(3), BetaNorm, FluxNorm, CapFrac, EnergyChg, CompSum, ChargeSign
    REAL(DP) :: PBefore(3,3), PLoss(3,3), PrimLoss(4), LimExch(4)

    Error                        = 1
    RecoveryIterations           = 0
    MatterChange                 = Zero
    T_Out                        = Zero
    Ye_Out                       = Zero
    Ym_Out                       = Zero
    V_Out                        = Zero
    E_Out                        = Zero
    LimitingMoments              = Zero
    Bal_CandLimNative(:,:,iSlot) = Zero
    nBins                        = nEnergy * nSpecies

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

    DO iBin = 1, nBins
      NativeCand = Bal_IncNative(:,iBin,iSlot) + Bal_NativeChange(:,iBin,iSlot)
      CALL VectorNorm2_Kernel( 3, NativeCand(2:4), 1, FluxNorm )
      Error = 2
      IF ( .NOT. ( NativeCand(1) >= FluxNorm ) ) RETURN

      CALL RecoverIncoming_TwoMoment( NativeCand, Beta, Cap, MaxRecoveryIterations, &
                                      Bal_PrimBefore(:,iBin,iSlot), BinIters, BinErr )
      RecoveryIterations = RecoveryIterations + BinIters
      Error = BinErr
      IF ( Error /= 0 ) RETURN

      CALL VectorNorm2_Kernel( 3, Bal_PrimBefore(2:4,iBin,iSlot), 1, FluxNorm )
      Error = 2
      IF ( .NOT. ( Bal_PrimBefore(1,iBin,iSlot) >= FluxNorm ) ) RETURN

      Bal_PrimChange(2:4,iBin,iSlot) = Bal_PrimBefore(2:4,iBin,iSlot) - Bal_IncPrim(2:4,iBin,iSlot)
      Bal_PrimChange(1,iBin,iSlot)   = Bal_NativeChange(1,iBin,iSlot) - Bal_IncNatDef(1,iBin,iSlot) &
        - DOT_PRODUCT( Beta, Bal_PrimChange(2:4,iBin,iSlot) ) &
        + DOT_PRODUCT( MomentumChange, Bal_IncPrim(2:4,iBin,iSlot) )

      EnergyChg = Bal_NativeChange(1,iBin,iSlot) - Bal_IncNatDef(1,iBin,iSlot) &
        + DOT_PRODUCT( Beta, Bal_PrimChange(2:4,iBin,iSlot) ) &
        - DOT_PRODUCT( MomentumChange, Bal_IncPrim(2:4,iBin,iSlot) ) &
        + Bal_IncExchDef(1,iBin,iSlot)
      MatterChange(3) = MatterChange(3) + Bal_EnW(iBin,iSlot) * EnergyChg

      Bal_PrimAfter(:,iBin,iSlot) = Bal_PrimBefore(:,iBin,iSlot)
      IF ( Bal_PrimBefore(1,iBin,iSlot) <= Cap ) CYCLE

      CapFrac                        = Cap / Bal_PrimBefore(1,iBin,iSlot)
      Bal_PrimAfter(1,iBin,iSlot)    = Cap
      Bal_PrimAfter(2:4,iBin,iSlot)  = CapFrac * Bal_PrimBefore(2:4,iBin,iSlot)
      PrimLoss(1)                    = Cap - Bal_PrimBefore(1,iBin,iSlot)
      PrimLoss(2:4)                  = ( PrimLoss(1) / Bal_PrimBefore(1,iBin,iSlot) ) * Bal_PrimBefore(2:4,iBin,iSlot)

      CALL ComputeMinerboPressure_Scalar( Bal_PrimBefore(1,iBin,iSlot), Bal_PrimBefore(2:4,iBin,iSlot), PBefore, Error )
      IF ( Error /= 0 ) RETURN

      PLoss                              = ( PrimLoss(1) / Bal_PrimBefore(1,iBin,iSlot) ) * PBefore
      Bal_CandLimNative(1,iBin,iSlot)    = PrimLoss(1) + DOT_PRODUCT( Beta, PrimLoss(2:4) )
      Bal_CandLimNative(2:4,iBin,iSlot)  = PrimLoss(2:4) + MATMUL( PLoss, Beta )
      LimExch(1)                         = PrimLoss(1) + Two * DOT_PRODUCT( Beta, PrimLoss(2:4) )
      LimExch(2:4)                       = PrimLoss(2:4) + Beta * PrimLoss(1) + MATMUL( PLoss, Beta )

      iSpecies   = ( iBin - 1 ) / nEnergy + 1
      iFamily    = ( iSpecies + 1 ) / 2
      ChargeSign = Bal_ChargeSign(iBin)
      LimitingMoments(iFamily) = LimitingMoments(iFamily) &
        + ChargeSign * Bal_NumW(iBin,iSlot) * Bal_CandLimNative(1,iBin,iSlot)
      LimitingMoments(4:7) = LimitingMoments(4:7) + Bal_EnW(iBin,iSlot) * LimExch
    END DO

    E_Out = E_In - MatterChange(3) &
      + DOT_PRODUCT( V_In, MomentumChange ) - Half * DOT_PRODUCT( MomentumChange, MomentumChange )
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
      ( D_In, E_Out, Ye_Out, Ym_Out, T_Out, T_Guess, Error )
  END SUBROUTINE DecodeConservedCandidate


  SUBROUTINE DecodeConservedState &
    ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, LastRecoverySteps, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot, nEnergy, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(inout) :: PhysT
    REAL(DP), INTENT(out)   :: PhysYe, PhysYm, PhysV(3), PhysE, MatterTransfer(6), CandLimMoments(7)
    INTEGER,  INTENT(out)   :: LastRecoverySteps, Error

    INTEGER  :: iBin, iRow0, nBins
    REAL(DP) :: T_Guess, FamChg(2), MomChg(3)

    nBins = nEnergy * nSpecies
    DO iBin = 1, nBins
      iRow0 = nNativeMoments * ( iBin - 1 )
      Bal_NativeChange(1,iBin,iSlot) = Bal_State(iRow0 + 1, iSlot)
      Bal_NativeChange(2,iBin,iSlot) = Bal_State(iRow0 + 2, iSlot)
      Bal_NativeChange(3,iBin,iSlot) = Bal_State(iRow0 + 3, iSlot)
      Bal_NativeChange(4,iBin,iSlot) = Bal_State(iRow0 + 4, iSlot)
    END DO

    FamChg(1) = Bal_State(Bal_FamOff + 1, iSlot)
    FamChg(2) = Bal_State(Bal_FamOff + 2, iSlot)
    MomChg(1) = Bal_State(Bal_MomOff + 1, iSlot)
    MomChg(2) = Bal_State(Bal_MomOff + 2, iSlot)
    MomChg(3) = Bal_State(Bal_MomOff + 3, iSlot)
    T_Guess   = PhysT

    CALL DecodeConservedCandidate &
      ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
        Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
        FamChg, MomChg, T_Guess, &
        MatterTransfer, PhysT, PhysYe, PhysYm, PhysV, PhysE, &
        CandLimMoments, LastRecoverySteps, Error )
    IF ( Error == 0 ) Bal_FluxChange(:,:,iSlot) = Bal_PrimChange(2:4,:,iSlot)
  END SUBROUTINE DecodeConservedState


  SUBROUTINE EvaluateConservedResidual &
    ( iSlot, nEnergy, nSpecies, dt, Cap, Enabled, ActiveMatter, &
      PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      PhysV, MatterTransfer, FamilySource, NativeSource, SourceInventory, MuonDestruction, &
      ResConservation, ResTauCons, ResMatterSource, ResConsInv, ResMatSrcInv, Error )
    ! Assemble actual native R, H, G, physical inventories, and closure consistency.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, nEnergy, nSpecies
    REAL(DP), INTENT(in)  :: dt, Cap
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), ActiveMatter(6)
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: PhysV(3), MatterTransfer(6)
    REAL(DP), INTENT(out) :: FamilySource(3), NativeSource(7), SourceInventory(7), MuonDestruction(2)
    REAL(DP), INTENT(out) :: ResConservation(6), ResTauCons, ResMatterSource(6)
    REAL(DP), INTENT(out) :: ResConsInv(7), ResMatSrcInv(7)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iBin, iComp, nBins, iDiagSlot
    REAL(DP) :: Beta(3), BetaChg(3), AlphaVal, ExchInc(4), FrameRem(4), IntChg(6), IntFrame(4)
    REAL(DP) :: MovingSrc(6), NumFrameInv, EnergyInv, MomInv(3), FrameInv(4), LimChg, LimFlux(3)
    REAL(DP) :: LeptonRes(3), LeptonInv(3), DummySrcByProc(7,nC), ExchInv(4)

    nBins     = nEnergy * nSpecies
    iDiagSlot = MERGE( iSlot, 1, Bal_HasDiag )
    Beta      = PhysV
    BetaChg   = -MatterTransfer(4:6)

    DO iBin = 1, nBins
      Bal_Occ(iBin,iSlot)       = Bal_PrimAfter(1,iBin,iSlot)
      Bal_Flux(:,iBin,iSlot)    = Bal_PrimAfter(2:4,iBin,iSlot)
      Bal_ActVac(iBin,iSlot)    = One - Bal_Occ(iBin,iSlot)
      Bal_Dep(iBin,iSlot)       = ( Bal_IncPrim(1,iBin,iSlot) - Bal_Target(iBin,iSlot) ) &
        + Bal_PrimChange(1,iBin,iSlot) + ( Bal_PrimAfter(1,iBin,iSlot) - Bal_PrimBefore(1,iBin,iSlot) )
      Bal_OccChg(iBin,iSlot)    = Bal_PrimChange(1,iBin,iSlot) &
        + ( Bal_PrimAfter(1,iBin,iSlot) - Bal_PrimBefore(1,iBin,iSlot) )
      Bal_FluxChg(:,iBin,iSlot) = Bal_PrimChange(2:4,iBin,iSlot) &
        + ( Bal_PrimAfter(2:4,iBin,iSlot) - Bal_PrimBefore(2:4,iBin,iSlot) )

      IF ( Bal_PrimBefore(1,iBin,iSlot) == Zero ) THEN
        Bal_Dep(iBin,iSlot)    = -Bal_Target(iBin,iSlot)
        Bal_OccChg(iBin,iSlot) = -Bal_IncPrim(1,iBin,iSlot)
      END IF
      IF ( Bal_PrimBefore(1,iBin,iSlot) <= Cap ) CYCLE
      Bal_Dep(iBin,iSlot)       = Cap - Bal_Target(iBin,iSlot)
      Bal_OccChg(iBin,iSlot)    = Cap - Bal_IncPrim(1,iBin,iSlot)
      LimChg                    = Cap - Bal_PrimBefore(1,iBin,iSlot)
      LimFlux                   = ( LimChg / Bal_PrimBefore(1,iBin,iSlot) ) * Bal_PrimBefore(2:4,iBin,iSlot)
      Bal_FluxChg(:,iBin,iSlot) = Bal_PrimChange(2:4,iBin,iSlot) + LimFlux
    END DO

    MuonDestruction = Zero
    CALL ComputeCollisionSources &
      ( nEnergy, nSpecies, Enabled, Bal_NumW(:,iSlot), Bal_EnW(:,iSlot), &
        Bal_Target(:,iSlot), Bal_Vac(:,iSlot), Bal_Dep(:,iSlot), Bal_Flux(:,:,iSlot), &
        Bal_Occ(:,iSlot), Bal_ActVac(:,iSlot), &
        Bal_Chi(:,iSlot), Bal_Sigma(:,iSlot), &
        Bal_ScatGain(:,:,:,:,iSlot), Bal_ScatLoss(:,:,:,:,iSlot), &
        Bal_PairGain(:,:,:,:,iSlot), Bal_PairLoss(:,:,:,:,iSlot), &
        Bal_FlavGain(:,:,:,:,iSlot), Bal_FlavLoss(:,:,:,:,iSlot), &
        Bal_TotScatGain(:,:,:,iSlot), Bal_TotScatLoss(:,:,:,iSlot), &
        Bal_TotPairGain(:,:,:,iSlot), Bal_TotPairLoss(:,:,:,iSlot), &
        Bal_TotFlavScatGain(:,:,:,iSlot), Bal_TotFlavScatLoss(:,:,:,iSlot), &
        Bal_SigmaByProc(:,:,iDiagSlot), &
        PreserveIMDProd, HasCombined, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
        .TRUE., .TRUE., .TRUE., .TRUE., ActiveMatter(2), .FALSE., &
        Bal_Source(1,:,iSlot), Bal_Source(2:4,:,iSlot), FamilySource, &
        Bal_Production(:,iSlot), Bal_Relaxation(:,iSlot), Bal_AngularDamp(:,iSlot), &
        SourceInventory, NativeSource, MuonDestruction, DummySrcByProc, &
        Bal_SpecSrcByProc(:,:,:,iDiagSlot), Error )
    IF ( Error /= 0 ) RETURN

    Bal_RadResidual(:,:,iSlot) = Bal_NativeChange(:,:,iSlot) - dt * Bal_Source(:,:,iSlot)
    Bal_Damping(1,:,iSlot)     = One + dt * Bal_Relaxation(:,iSlot)
    DO iComp = 2, 4
      Bal_Damping(iComp,:,iSlot) = One + dt * Bal_AngularDamp(:,iSlot)
    END DO

    IntChg          = Zero
    IntFrame        = Zero
    ResConsInv(1)   = ABS( MatterTransfer(1) )
    ResConsInv(2)   = ABS( MatterTransfer(2) )
    ResConsInv(3)   = Zero
    ResConsInv(4:7) = ABS( MatterTransfer(3:6) )
    ResMatSrcInv    = ResConsInv
    ResTauCons      = Zero

    DO iBin = 1, nBins
      AlphaVal = DOT_PRODUCT( Beta, Bal_FluxChange(:,iBin,iSlot) ) &
               + DOT_PRODUCT( BetaChg, Bal_IncPrim(2:4,iBin,iSlot) )
      CALL ComputeMinerboPressureIncrement_Real &
        ( Bal_IncPrim(1,iBin,iSlot), Bal_IncPrim(2:4,iBin,iSlot), &
          Bal_PrimChange(1,iBin,iSlot), Bal_FluxChange(:,iBin,iSlot), Bal_PressChg(:,:,iBin,iSlot), Error, &
          DnuNew_Option=Bal_PrimBefore(1,iBin,iSlot), InuNew_Ortho_Option=Bal_PrimBefore(2:4,iBin,iSlot) )
      IF ( Error /= 0 ) RETURN
      CALL ComputeMinerboPressure_Scalar &
        ( Bal_PrimBefore(1,iBin,iSlot), Bal_PrimBefore(2:4,iBin,iSlot), Bal_PressBefore(:,:,iBin,iSlot), Error )
      IF ( Error /= 0 ) RETURN

      Bal_RecovNativeChg(1,iBin,iSlot) = ( Bal_PrimBefore(1,iBin,iSlot) - Bal_IncPrim(1,iBin,iSlot) ) &
        + AlphaVal + Bal_IncNatDef(1,iBin,iSlot)
      Bal_RecovNativeChg(2:4,iBin,iSlot) = Bal_FluxChange(:,iBin,iSlot) &
        + MATMUL( Bal_PressChg(:,:,iBin,iSlot), Beta ) &
        + MATMUL( Bal_PressRef(:,:,iBin,iSlot), BetaChg ) + Bal_IncNatDef(2:4,iBin,iSlot)

      ExchInc(1)   = Bal_NativeChange(1,iBin,iSlot) + AlphaVal &
        + Bal_IncExchDef(1,iBin,iSlot) - Bal_IncNatDef(1,iBin,iSlot)
      ExchInc(2:4) = Bal_NativeChange(2:4,iBin,iSlot) + Beta * Bal_PrimChange(1,iBin,iSlot) &
        + BetaChg * Bal_IncPrim(1,iBin,iSlot) &
        + Bal_IncExchDef(2:4,iBin,iSlot) - Bal_IncNatDef(2:4,iBin,iSlot)

      FrameRem(1) = DOT_PRODUCT( BetaChg, Bal_IncPrim(2:4,iBin,iSlot) ) &
        + DOT_PRODUCT( Beta, Bal_FluxChange(:,iBin,iSlot) - Bal_NativeChange(2:4,iBin,iSlot) ) &
        + Bal_IncExchDef(1,iBin,iSlot) - Bal_IncNatDef(1,iBin,iSlot)
      FrameRem(2:4) = BetaChg * Bal_IncPrim(1,iBin,iSlot) &
        + Beta * ( Bal_PrimChange(1,iBin,iSlot) - Bal_NativeChange(1,iBin,iSlot) ) &
        + Bal_IncExchDef(2:4,iBin,iSlot) - Bal_IncNatDef(2:4,iBin,iSlot)

      IntChg(3:6) = IntChg(3:6) + Bal_EnW(iBin,iSlot) * ExchInc
      IntFrame    = IntFrame    + Bal_EnW(iBin,iSlot) * FrameRem

      NumFrameInv = DOT_PRODUCT( ABS( Beta ), ABS( Bal_FluxChange(:,iBin,iSlot) ) ) &
        + DOT_PRODUCT( ABS( BetaChg ), ABS( Bal_IncPrim(2:4,iBin,iSlot) ) )
      EnergyInv = ABS( Bal_NativeChange(1,iBin,iSlot) ) + NumFrameInv &
        + ABS( Bal_IncExchDef(1,iBin,iSlot) ) + ABS( Bal_IncNatDef(1,iBin,iSlot) )
      MomInv = ABS( Bal_NativeChange(2:4,iBin,iSlot) ) + ABS( Beta ) * ABS( Bal_PrimChange(1,iBin,iSlot) ) &
        + ABS( BetaChg ) * ABS( Bal_IncPrim(1,iBin,iSlot) ) &
        + ABS( Bal_IncExchDef(2:4,iBin,iSlot) ) + ABS( Bal_IncNatDef(2:4,iBin,iSlot) )
      ExchInv(1)   = EnergyInv
      ExchInv(2:4) = MomInv
      ResConsInv(4:7) = ResConsInv(4:7) + Bal_EnW(iBin,iSlot) * ExchInv

      FrameInv(1) = DOT_PRODUCT( ABS( BetaChg ), ABS( Bal_IncPrim(2:4,iBin,iSlot) ) ) &
        + DOT_PRODUCT( ABS( Beta ), ABS( Bal_FluxChange(:,iBin,iSlot) ) ) &
        + DOT_PRODUCT( ABS( Beta ), ABS( Bal_NativeChange(2:4,iBin,iSlot) ) ) &
        + ABS( Bal_IncExchDef(1,iBin,iSlot) ) + ABS( Bal_IncNatDef(1,iBin,iSlot) )
      FrameInv(2:4) = ABS( BetaChg ) * ABS( Bal_IncPrim(1,iBin,iSlot) ) &
        + ABS( Beta ) * ( ABS( Bal_PrimChange(1,iBin,iSlot) ) + ABS( Bal_NativeChange(1,iBin,iSlot) ) ) &
        + ABS( Bal_IncExchDef(2:4,iBin,iSlot) ) + ABS( Bal_IncNatDef(2:4,iBin,iSlot) )
      ResMatSrcInv(4:7) = ResMatSrcInv(4:7) + Bal_EnW(iBin,iSlot) * FrameInv
    END DO

    ResConservation = MatterTransfer - IntChg
    CALL ComputeLeptonConservation( nEnergy, nSpecies, Bal_NumW(:,iSlot), Bal_State(:,iSlot), LeptonRes, LeptonInv )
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


  LOGICAL FUNCTION NativeConsistencyPasses( iSlot, nEnergy, nSpecies, Rtol, SpeciesScale )
    ! Verify recovered vs independent native moments with species scale and Rtol.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iSlot, nEnergy, nSpecies
    REAL(DP), INTENT(in) :: Rtol, SpeciesScale(6)

    INTEGER  :: iS, iComp, iFirst, iLast
    REAL(DP) :: WeightedDiff(nMaxStackBins), NormVal

    NativeConsistencyPasses = .FALSE.
    IF ( nEnergy > nMaxStackBins ) RETURN
    DO iS = 1, nSpecies
      iFirst = ( iS - 1 ) * nEnergy + 1
      iLast  = iS * nEnergy
      DO iComp = 1, nNativeMoments
        WeightedDiff(1:nEnergy) = SQRT( Bal_NumW(iFirst:iLast,iSlot) ) &
          * ( Bal_RecovNativeChg(iComp,iFirst:iLast,iSlot) - Bal_NativeChange(iComp,iFirst:iLast,iSlot) )
        CALL VectorNorm2_Kernel( nEnergy, WeightedDiff(1:nEnergy), 1, NormVal )
        IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS) ) ) RETURN
      END DO
    END DO
    NativeConsistencyPasses = .TRUE.
  END FUNCTION NativeConsistencyPasses


  SUBROUTINE ComputeLeptonConservation( nEnergy, nSpecies, NumberWeights, StateVec, LeptonResidual, LeptonInventory )
    ! Native lepton family contraction (sec:coupledandersonfinitebalance).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nEnergy, nSpecies
    REAL(DP), INTENT(in)  :: NumberWeights(:), StateVec(:)
    REAL(DP), INTENT(out) :: LeptonResidual(3), LeptonInventory(3)

    INTEGER  :: iBin, iS, iF, FamOff
    REAL(DP) :: IntChg(2), ChargeSign, dN

    FamOff             = nNativeMoments * nEnergy * nSpecies
    IntChg             = Zero
    LeptonResidual     = Zero
    LeptonInventory(1) = ABS( StateVec(FamOff + 1) )
    LeptonInventory(2) = ABS( StateVec(FamOff + 2) )
    LeptonInventory(3) = Zero

    DO iBin = 1, nEnergy * nSpecies
      iS         = ( iBin - 1 ) / nEnergy + 1
      iF         = ( iS + 1 ) / 2
      ChargeSign = Bal_ChargeSign(iBin)
      dN         = StateVec( nNativeMoments * ( iBin - 1 ) + 1 )
      IF ( iF <= nActiveFamilies ) THEN
        IntChg(iF) = IntChg(iF) + ChargeSign * NumberWeights(iBin) * dN
      ELSE
        LeptonResidual(3) = LeptonResidual(3) - ChargeSign * NumberWeights(iBin) * dN
      END IF
      LeptonInventory(iF) = LeptonInventory(iF) + NumberWeights(iBin) * ABS( dN )
    END DO
    LeptonResidual(1:2) = StateVec(FamOff+1:FamOff+2) - IntChg
  END SUBROUTINE ComputeLeptonConservation


  SUBROUTINE FormConservedMap &
    ( iSlot, nEnergy, nSpecies, dt, Cap, Enabled, ActiveMatter, &
      nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasPair, GroupHasFlavor, &
      PreserveIMDProd, HasCombined, HasAnyPair, HasAnyFlavScat, &
      PhysT, PhysYm, PhysV, MuM, MuonZeroCap, MuonDestruction, ResConservation, Error, ReasonCode )
    ! Frozen-coefficient single coupled map: capped loss -> number-moment ->
    ! piecewise-affine lepton exchange -> finite momentum balance.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, nEnergy, nSpecies, nGroups
    INTEGER,  INTENT(in)  :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER,  INTENT(in)  :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), ActiveMatter(6)
    LOGICAL,  INTENT(in)  :: GroupHasPair(nMaxSpecies), GroupHasFlavor(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasCombined, HasAnyPair, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: dt, Cap, PhysT, PhysYm, PhysV(3), MuM, MuonZeroCap
    REAL(DP), INTENT(in)  :: MuonDestruction(2), ResConservation(6)
    INTEGER,  INTENT(out) :: Error, ReasonCode

    INTEGER  :: iBin, iComp, iRow0, nBins
    LOGICAL  :: MovingFrame
    REAL(DP) :: Beta(3), FamilyChg(3), PressureInc(3,3), UnitP(3,3), NativeMom(3), DensChg, DensAfter
    REAL(DP) :: NativeCorr(4), MuonResp(2), MuonCap, MuonDeg

    nBins      = nEnergy * nSpecies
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

    DO iBin = 1, nBins
      CALL ComputeCappedRadiationLoss &
        ( Bal_IncNative(:,iBin,iSlot), Bal_PrimBefore(1,iBin,iSlot), Bal_PrimBefore(2:4,iBin,iSlot), &
          Bal_PressBefore(:,:,iBin,iSlot), Beta, dt, Cap, Bal_Production(iBin,iSlot), &
          Bal_Relaxation(iBin,iSlot), Bal_AngularDamp(iBin,iSlot), &
          Bal_RadResidual(:,iBin,iSlot), &
          Bal_Proposal(1,iBin,iSlot), Bal_Proposal(2:4,iBin,iSlot), Bal_PrimStep(:,iBin,iSlot), Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_MapFailed
        RETURN
      END IF

      Bal_ProposalChange(:,iBin,iSlot) = Bal_PrimChange(:,iBin,iSlot) + Bal_PrimStep(:,iBin,iSlot)
      Bal_ProposalDep(iBin,iSlot)      = ( Bal_IncPrim(1,iBin,iSlot) - Bal_Target(iBin,iSlot) ) &
                                         + Bal_ProposalChange(1,iBin,iSlot)
      Bal_FluxRatio(:,iBin,iSlot)      = Zero
      IF ( Bal_Proposal(1,iBin,iSlot) > Zero ) &
        Bal_FluxRatio(:,iBin,iSlot) = Bal_Proposal(2:4,iBin,iSlot) / Bal_Proposal(1,iBin,iSlot)

      IF ( MovingFrame ) THEN
        Bal_NumberFactor(iBin,iSlot) = One + DOT_PRODUCT( Beta, Bal_FluxRatio(:,iBin,iSlot) )
        CALL ComputeMinerboPressure_Scalar( One, Bal_FluxRatio(:,iBin,iSlot), UnitP, Error )
        IF ( Error /= 0 ) RETURN
        Bal_NativeDensFac(1,iBin,iSlot)   = Bal_NumberFactor(iBin,iSlot)
        Bal_NativeDensFac(2:4,iBin,iSlot) = Bal_FluxRatio(:,iBin,iSlot) + MATMUL( UnitP, Beta )
        CALL ComputeMinerboPressureIncrement_Real &
          ( Bal_PrimBefore(1,iBin,iSlot), Bal_PrimBefore(2:4,iBin,iSlot), &
            Bal_PrimStep(1,iBin,iSlot), Bal_PrimStep(2:4,iBin,iSlot), PressureInc, Error, &
            DnuNew_Option=Bal_Proposal(1,iBin,iSlot), InuNew_Ortho_Option=Bal_Proposal(2:4,iBin,iSlot) )
        IF ( Error /= 0 ) RETURN
        Bal_NativeStep(1,iBin,iSlot)   = Bal_PrimStep(1,iBin,iSlot) + DOT_PRODUCT( Beta, Bal_PrimStep(2:4,iBin,iSlot) )
        Bal_NativeStep(2:4,iBin,iSlot) = Bal_PrimStep(2:4,iBin,iSlot) + MATMUL( PressureInc, Beta )
      ELSE
        Bal_NumberFactor(iBin,iSlot)      = One
        Bal_NativeDensFac(1,iBin,iSlot)   = One
        Bal_NativeDensFac(2:4,iBin,iSlot) = Bal_FluxRatio(:,iBin,iSlot)
        Bal_NativeStep(:,iBin,iSlot)      = Bal_PrimStep(:,iBin,iSlot)
      END IF
      Bal_ProposalNative(:,iBin,iSlot) = Bal_NativeChange(:,iBin,iSlot) + Bal_NativeStep(:,iBin,iSlot)
    END DO

    Bal_PopCorr(:,iSlot) = Zero
    CALL CorrectSpeciesNumberMoments &
      ( iSlot, nEnergy, nSpecies, Enabled, dt, Cap, &
        nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasPair, GroupHasFlavor, &
        HasCombined, HasAnyPair, HasAnyFlavScat, &
        Bal_NumW(:,iSlot), Bal_NumberFactor(:,iSlot), Bal_Relaxation(:,iSlot), &
        Bal_Proposal(1,:,iSlot), Bal_ProposalNative(1,:,iSlot), Bal_ProposalDep(:,iSlot), &
        Bal_PopCorr(:,iSlot), Error )
    IF ( Error /= 0 ) THEN
      ReasonCode = iReason_NumberBlock
      RETURN
    END IF

    DO iBin = 1, nBins
      IF ( Bal_PopCorr(iBin,iSlot) == Zero ) CYCLE
      Bal_PrimStep(1,iBin,iSlot)      = Bal_PrimStep(1,iBin,iSlot)      + Bal_PopCorr(iBin,iSlot)
      Bal_PrimStep(2:4,iBin,iSlot)    = Bal_PrimStep(2:4,iBin,iSlot)    + Bal_FluxRatio(:,iBin,iSlot) * Bal_PopCorr(iBin,iSlot)
      Bal_Proposal(1,iBin,iSlot)      = Bal_Proposal(1,iBin,iSlot)      + Bal_PopCorr(iBin,iSlot)
      Bal_Proposal(2:4,iBin,iSlot)    = Bal_Proposal(2:4,iBin,iSlot)    + Bal_FluxRatio(:,iBin,iSlot) * Bal_PopCorr(iBin,iSlot)
      Bal_ProposalDep(iBin,iSlot)     = Bal_ProposalDep(iBin,iSlot)     + Bal_PopCorr(iBin,iSlot)
      NativeCorr                      = Bal_NativeDensFac(:,iBin,iSlot) * Bal_PopCorr(iBin,iSlot)
      Bal_NativeStep(:,iBin,iSlot)    = Bal_NativeStep(:,iBin,iSlot)    + NativeCorr
      Bal_ProposalNative(:,iBin,iSlot)= Bal_ProposalNative(:,iBin,iSlot)+ NativeCorr
      IF ( Bal_Proposal(1,iBin,iSlot) == Zero ) THEN
        Bal_Proposal(2:4,iBin,iSlot)     = Zero
        Bal_PrimStep(:,iBin,iSlot)       = -Bal_PrimBefore(:,iBin,iSlot)
        Bal_ProposalNative(:,iBin,iSlot) = -Bal_IncNative(:,iBin,iSlot)
        Bal_NativeStep(:,iBin,iSlot)     = Bal_ProposalNative(:,iBin,iSlot) - Bal_NativeChange(:,iBin,iSlot)
      END IF
      Bal_ProposalChange(:,iBin,iSlot) = Bal_PrimChange(:,iBin,iSlot) + Bal_PrimStep(:,iBin,iSlot)
    END DO

    CALL CorrectSharedLeptonExchange &
      ( iSlot, nEnergy, nSpecies, Enabled, dt, Cap, &
        nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasFlavor, &
        PreserveIMDProd, HasCombined, HasAnyFlavScat, &
        Bal_NumW(:,iSlot), Bal_NumberFactor(:,iSlot), Bal_RadResidual(1,:,iSlot), &
        Bal_Proposal(1,:,iSlot), Bal_ProposalNative(1,:,iSlot), Bal_ProposalDep(:,iSlot), &
        MuonResp, Bal_State(Bal_FamOff + 2, iSlot), &
        Bal_PopCorr(:,iSlot), FamilyChg, Error, ReasonCode )
    IF ( Error /= 0 ) RETURN

    NativeMom = Zero
    DensChg   = Zero
    DensAfter = Zero
    DO iBin = 1, nBins
      NativeCorr                       = Bal_NativeDensFac(:,iBin,iSlot) * Bal_PopCorr(iBin,iSlot)
      Bal_ProposalNative(:,iBin,iSlot) = Bal_ProposalNative(:,iBin,iSlot) + NativeCorr
      Bal_NativeStep(:,iBin,iSlot)     = Bal_NativeStep(:,iBin,iSlot)     + NativeCorr
      IF ( Bal_Proposal(1,iBin,iSlot) + Bal_PopCorr(iBin,iSlot) == Zero ) THEN
        Bal_ProposalNative(:,iBin,iSlot) = -Bal_IncNative(:,iBin,iSlot)
        Bal_NativeStep(2:4,iBin,iSlot)   = Bal_ProposalNative(2:4,iBin,iSlot) - Bal_NativeChange(2:4,iBin,iSlot)
      END IF
      DensChg   = DensChg   + Bal_EnW(iBin,iSlot) * ( Bal_PrimStep(1,iBin,iSlot) + Bal_PopCorr(iBin,iSlot) )
      DensAfter = DensAfter + Bal_EnW(iBin,iSlot) * ( Bal_Proposal(1,iBin,iSlot) + Bal_PopCorr(iBin,iSlot) )
      NativeMom = NativeMom + Bal_EnW(iBin,iSlot) * Bal_NativeStep(2:4,iBin,iSlot)

      iRow0 = nNativeMoments * ( iBin - 1 )
      Bal_MapValue(iRow0 + 1, iSlot) = Bal_ProposalNative(1,iBin,iSlot)
      Bal_MapValue(iRow0 + 2, iSlot) = Bal_ProposalNative(2,iBin,iSlot)
      Bal_MapValue(iRow0 + 3, iSlot) = Bal_ProposalNative(3,iBin,iSlot)
      Bal_MapValue(iRow0 + 4, iSlot) = Bal_ProposalNative(4,iBin,iSlot)
    END DO

    Bal_MapValue(Bal_FamOff+1:Bal_MomOff, iSlot) = FamilyChg(1:2)
    Bal_MapValue(Bal_MomOff+1:Bal_nVar, iSlot)   = Bal_State(Bal_MomOff+1:Bal_nVar, iSlot) &
      + ( NativeMom + Beta * DensChg - ResConservation(4:6) ) / ( One + DensAfter )
    DO iComp = 1, 3
      IF ( .NOT. ActiveMatter(iComp + 3) ) Bal_MapValue(Bal_MomOff + iComp, iSlot) = Zero
    END DO
    Bal_MapChange(:,iSlot) = Bal_MapValue(:,iSlot) - Bal_State(:,iSlot)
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

    INTEGER  :: nBreaks, iLoc, iBin, iBreak, RefBreak
    REAL(DP) :: PopDir(nMaxStackBins), ActiveSlope(nMaxStackBins), PopBefore, PopAfter, PopChg, PopDep
    REAL(DP) :: ChgTerm, LossSlope, MinAbs, MatResp, ChgW, MatW

    Error   = 1
    nBreaks = 2 * nFamBins + 1
    IF ( nFamBins < 1 .OR. nFamBins > nMaxStackBins .OR. .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    DO iLoc = 1, nFamBins
      iBin = FamBins(iLoc)
      IF ( ABS( ChargeSign(iBin) ) /= One .OR. NumberWeights(iBin) <= Zero .OR. NumberFactor(iBin) <= Zero ) RETURN
      IF ( BinNumberWeight(iBin) < Zero .OR. DnuProposal(iBin) < Zero .OR. Chi(iBin) < Zero ) RETURN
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
      iBin = FamBins(iLoc)
      IF ( BinNumberWeight(iBin) == Zero ) THEN
        PopDir(iLoc)                     = Zero
        Breakpoint(2*iLoc-1:2*iLoc)      = Zero
        BreakpointBin(2*iLoc-1:2*iLoc)   = 0
        BreakpointAtCap(2*iLoc-1:2*iLoc) = .FALSE.
        CYCLE
      END IF
      PopDir(iLoc) = ChargeSign(iBin) * ( BinNumberWeight(iBin) / NumberWeights(iBin) ) / NumberFactor(iBin)
      IF ( .NOT. IsFiniteDP( PopDir(iLoc) ) .OR. PopDir(iLoc) == Zero ) RETURN
      Breakpoint(2*iLoc-1)             = -DnuProposal(iBin) / PopDir(iLoc)
      Breakpoint(2*iLoc)               = ( DnuMax - DnuProposal(iBin) ) / PopDir(iLoc)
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
      iBin = FamBins(iLoc)
      IF ( ChargeSign(iBin) < Zero ) ActiveSlope(iLoc) = BinNumberWeight(iBin)
    END DO
    ChargeSlope(1) = SUM( ActiveSlope(1:nFamBins) )
    DO iBreak = 1, nBreaks
      iLoc = BreakpointBin(iBreak)
      IF ( iLoc == 0 ) THEN
        ChargeSlope(iBreak+1) = ChargeSlope(iBreak)
        CYCLE
      END IF
      iBin      = FamBins(iLoc)
      LossSlope = TimeStep * Chi(iBin) * ( BinNumberWeight(iBin) / NumberFactor(iBin) )
      IF ( MatResp > Zero ) LossSlope = ChgW * LossSlope
      IF ( BreakpointAtCap(iBreak) ) THEN
        ActiveSlope(iLoc) = BinNumberWeight(iBin) + MERGE( LossSlope, Zero, ChargeSign(iBin) < Zero )
      ELSE
        ActiveSlope(iLoc) = MERGE( BinNumberWeight(iBin) + LossSlope, Zero, ChargeSign(iBin) > Zero )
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
      iBin      = FamBins(iLoc)
      PopChg    = MAX( -DnuProposal(iBin), PopDir(iLoc) * Breakpoint(RefBreak) )
      PopBefore = DnuProposal(iBin) + PopChg
      PopAfter  = MIN( DnuMax, PopBefore )
      PopDep    = PopAfter - TargetValues(iBin)
      IF ( PopBefore > Zero .AND. PopBefore < DnuMax ) PopDep = ProposalDeparture(iBin) + PopChg
      IF ( MatResp > Zero ) THEN
        ChgTerm = NativeNumberChange(iBin) + NumberFactor(iBin) * PopChg + ChgW * ( TimeStep * Chi(iBin) * PopDep )
      ELSE
        ChgTerm = NativeNumberChange(iBin) + NumberFactor(iBin) * PopChg + TimeStep * Chi(iBin) * PopDep
      END IF
      ChargeValue(RefBreak) = ChargeValue(RefBreak) + ChargeSign(iBin) * NumberWeights(iBin) * ChgTerm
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
    ( iSlot, nEnergy, nSpecies, Enabled, TimeStep, DnuMax, &
      nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasPair, GroupHasFlavor, &
      HasCombined, HasAnyPair, HasAnyFlavScat, &
      NumberWeights, NumberFactor, NumberLoss, DnuProposal, NativeNumberChange, ProposalDeparture, &
      PopulationCorrection, Error )
    ! Bounded species-resolved 2x2 / EmAb-free quadratic number-moment correction.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot, nEnergy, nSpecies, nGroups
    INTEGER,  INTENT(in)    :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER,  INTENT(in)    :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    LOGICAL,  INTENT(in)    :: GroupHasPair(nMaxSpecies), GroupHasFlavor(nMaxSpecies)
    LOGICAL,  INTENT(in)    :: HasCombined, HasAnyPair, HasAnyFlavScat
    REAL(DP), INTENT(in)    :: TimeStep, DnuMax
    REAL(DP), INTENT(in)    :: NumberWeights(:), NumberFactor(:), NumberLoss(:)
    REAL(DP), INTENT(in)    :: DnuProposal(:), NativeNumberChange(:), ProposalDeparture(:)
    REAL(DP), INTENT(inout) :: PopulationCorrection(:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: iGrp, iLoc, iBin, iS, iPart, iPair, iFlav, iCh, iF, iSpSlot
    INTEGER  :: nE, nS, iFirst, iLast, iE1, iE2, iS1, iS2, iA, iB, SpIdx(2), LocSlot
    LOGICAL  :: StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, HasFamPair, StB
    REAL(DP) :: RelWeight(nMaxSpecies), NumConst, NumLin, NumQuad
    REAL(DP) :: StepSign, MaxChg, BoundDist, RootFrac, NextConstr
    REAL(DP) :: Gain, Loss, Curr, LinCurr, QuadCurr, PopA, PopB, VacA, VacB, ChgA, ChgB
    REAL(DP) :: TB, VB, DepB, ConstV, LinV, QuadV, UpdDens
    REAL(DP) :: FamW(2), SpRes(2), NatSlope(2), EmAbSlope(2), PairSlope(2), FlavSlope(2)
    REAL(DP) :: BaseSlope(2), ColScale(2), BaseFrac(2), PairFrac(2), ScaledDet, SpStep(2)

    Error = 0
    nE    = nEnergy
    nS    = nSpecies

    DO iGrp = 1, nGroups
      IF ( .NOT. GroupHasPair(iGrp) ) CYCLE
      StiffLoss = .FALSE.
      HasEmAb   = .FALSE.
      HasFlav   = GroupHasFlavor(iGrp)

      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          IF ( TimeStep * NumberLoss(iBin) > One ) StiffLoss = .TRUE.
          IF ( Bal_Chi(iBin,iSlot) > Zero ) HasEmAb = .TRUE.
        END DO
      END DO
      IF ( .NOT. StiffLoss ) CYCLE

      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Bal_DensBefore(iBin,iSlot) = DnuProposal(iBin) + PopulationCorrection(iBin)
          Bal_CapPop(iBin,iSlot)     = MIN( DnuMax, Bal_DensBefore(iBin,iSlot) )
          Bal_CapDep(iBin,iSlot)     = ProposalDeparture(iBin) + PopulationCorrection(iBin)
          IF ( Bal_DensBefore(iBin,iSlot) <= Zero )   Bal_CapDep(iBin,iSlot) = -Bal_Target(iBin,iSlot)
          IF ( Bal_DensBefore(iBin,iSlot) >= DnuMax ) Bal_CapDep(iBin,iSlot) = DnuMax - Bal_Target(iBin,iSlot)
          Bal_InSterbenz(iBin,iSlot) = InSterbenzInterval( Bal_CapPop(iBin,iSlot), Bal_Target(iBin,iSlot) )
        END DO
      END DO

      IF ( HasEmAb .OR. HasFlav ) THEN
        DO iF = 1, nS / 2
          SpIdx(1) = 2 * iF - 1
          SpIdx(2) = 2 * iF
          StiffFam = .FALSE.
          FamW     = Zero
          DO iSpSlot = 1, 2
            IF ( SpeciesGroup(SpIdx(iSpSlot)) /= iGrp ) CYCLE
            DO iBin = (SpIdx(iSpSlot) - 1) * nE + 1, SpIdx(iSpSlot) * nE
              IF ( TimeStep * NumberLoss(iBin) > One ) StiffFam = .TRUE.
              Bal_Dir(iBin,iSlot) = Zero
              IF ( Bal_DensBefore(iBin,iSlot) > Zero .AND. Bal_DensBefore(iBin,iSlot) < DnuMax ) &
                Bal_Dir(iBin,iSlot) = Bal_DensBefore(iBin,iSlot) * ( DnuMax - Bal_DensBefore(iBin,iSlot) )
              FamW(iSpSlot) = FamW(iSpSlot) + NumberWeights(iBin) * NumberFactor(iBin) * Bal_Dir(iBin,iSlot)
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
            DO iBin = (SpIdx(iSpSlot) - 1) * nE + 1, SpIdx(iSpSlot) * nE
              IF ( FamW(iSpSlot) > Zero ) THEN
                Bal_Dir(iBin,iSlot) = Bal_Dir(iBin,iSlot) / FamW(iSpSlot)
              ELSE
                Bal_Dir(iBin,iSlot) = Zero
              END IF
              SpRes(iSpSlot) = SpRes(iSpSlot) + NumberWeights(iBin) * ( NativeNumberChange(iBin) &
                + NumberFactor(iBin) * PopulationCorrection(iBin) + TimeStep * Bal_Chi(iBin,iSlot) * Bal_CapDep(iBin,iSlot) )
              NatSlope(iSpSlot)  = NatSlope(iSpSlot)  + NumberWeights(iBin) * NumberFactor(iBin) * Bal_Dir(iBin,iSlot)
              EmAbSlope(iSpSlot) = EmAbSlope(iSpSlot) + NumberWeights(iBin) * TimeStep * Bal_Chi(iBin,iSlot) * Bal_Dir(iBin,iSlot)
            END DO
          END DO

          HasFamPair = .FALSE.
          IF ( SpeciesGroup(SpIdx(1)) == iGrp ) THEN
            iS1 = SpIdx(1)
            iS2 = SpIdx(2)
            IF ( HasCombined ) THEN
              IF ( HasAnyPair ) THEN
                HasFamPair = .TRUE.
                DO iE2 = 1, nE
                  iB   = (iS2 - 1) * nE + iE2
                  PopB = Bal_CapPop(iB,iSlot)
                  VacB = One - PopB
                  TB   = Bal_Target(iB,iSlot)
                  VB   = Bal_Vac(iB,iSlot)
                  DepB = Bal_CapDep(iB,iSlot)
                  StB  = Bal_InSterbenz(iB,iSlot)
                  DO iE1 = 1, nE
                    iA   = (iS1 - 1) * nE + iE1
                    PopA = Bal_CapPop(iA,iSlot)
                    VacA = One - PopA
                    Gain = Bal_TotPairGain(iE1,iE2,iF,iSlot)
                    Loss = Bal_TotPairLoss(iE1,iE2,iF,iSlot)
                    Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iSlot) .AND. StB, Gain, Loss, &
                      Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                      Bal_CapDep(iA,iSlot), DepB )
                    SpRes(1)     = SpRes(1)     - TimeStep * Curr
                    SpRes(2)     = SpRes(2)     - TimeStep * Curr
                    PairSlope(1) = PairSlope(1) + TimeStep * ( Gain * VacB + Loss * PopB ) * Bal_Dir(iA,iSlot)
                    PairSlope(2) = PairSlope(2) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iSlot)
                  END DO
                END DO
              END IF
            ELSE
              DO iPair = 1, nPairProcesses
                IF ( .NOT. Enabled(PairProcessIDOf(iPair)) ) CYCLE
                HasFamPair = .TRUE.
                DO iE2 = 1, nE
                  iB   = (iS2 - 1) * nE + iE2
                  PopB = Bal_CapPop(iB,iSlot)
                  VacB = One - PopB
                  TB   = Bal_Target(iB,iSlot)
                  VB   = Bal_Vac(iB,iSlot)
                  DepB = Bal_CapDep(iB,iSlot)
                  StB  = Bal_InSterbenz(iB,iSlot)
                  DO iE1 = 1, nE
                    iA   = (iS1 - 1) * nE + iE1
                    PopA = Bal_CapPop(iA,iSlot)
                    VacA = One - PopA
                    Gain = Bal_PairGain(iE1,iE2,iF,iPair,iSlot)
                    Loss = Bal_PairLoss(iE1,iE2,iF,iPair,iSlot)
                    Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iSlot) .AND. StB, Gain, Loss, &
                      Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                      Bal_CapDep(iA,iSlot), DepB )
                    SpRes(1)     = SpRes(1)     - TimeStep * Curr
                    SpRes(2)     = SpRes(2)     - TimeStep * Curr
                    PairSlope(1) = PairSlope(1) + TimeStep * ( Gain * VacB + Loss * PopB ) * Bal_Dir(iA,iSlot)
                    PairSlope(2) = PairSlope(2) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iSlot)
                  END DO
                END DO
              END DO
            END IF
          END IF

          IF ( Enabled(iProc_IMD) .AND. iF <= 2 ) THEN
            DO iCh = 1, 2
              iS1 = iCh
              iS2 = 5 - iCh
              IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
              HasFamPair = .TRUE.
              LocSlot    = MERGE( iCh, 3 - iCh, iF == 1 )
              DO iE2 = 1, nE
                iB   = (iS2 - 1) * nE + iE2
                PopB = Bal_CapPop(iB,iSlot)
                VacB = One - PopB
                TB   = Bal_Target(iB,iSlot)
                VB   = Bal_Vac(iB,iSlot)
                DepB = Bal_CapDep(iB,iSlot)
                StB  = Bal_InSterbenz(iB,iSlot)
                DO iE1 = 1, nE
                  iA   = (iS1 - 1) * nE + iE1
                  PopA = Bal_CapPop(iA,iSlot)
                  VacA = One - PopA
                  Gain = Bal_FlavGain(iE1,iE2,iCh,iFlav_IMD,iSlot)
                  Loss = Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot)
                  Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iSlot) .AND. StB, Gain, Loss, &
                    Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                    Bal_CapDep(iA,iSlot), DepB )
                  SpRes(LocSlot) = SpRes(LocSlot) - TimeStep * Curr
                  IF ( iF == 1 ) THEN
                    FlavSlope(LocSlot) = FlavSlope(LocSlot) + TimeStep * ( Gain * VacB + Loss * PopB ) * Bal_Dir(iA,iSlot)
                  ELSE
                    FlavSlope(LocSlot) = FlavSlope(LocSlot) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iSlot)
                  END IF
                END DO
              END DO
            END DO
          END IF
          IF ( .NOT. HasFamPair ) CYCLE

          IF ( iF <= 2 ) THEN
            IF ( HasCombined ) THEN
              IF ( HasAnyFlavScat ) THEN
                DO iCh = 1, 2
                  iS1 = iCh
                  iS2 = iCh + 2
                  IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
                  DO iE2 = 1, nE
                    iB   = (iS2 - 1) * nE + iE2
                    PopB = Bal_CapPop(iB,iSlot)
                    VacB = One - PopB
                    TB   = Bal_Target(iB,iSlot)
                    VB   = Bal_Vac(iB,iSlot)
                    DepB = Bal_CapDep(iB,iSlot)
                    StB  = Bal_InSterbenz(iB,iSlot)
                    DO iE1 = 1, nE
                      iA   = (iS1 - 1) * nE + iE1
                      PopA = Bal_CapPop(iA,iSlot)
                      VacA = One - PopA
                      Gain = Bal_TotFlavScatGain(iE1,iE2,iCh,iSlot)
                      Loss = Bal_TotFlavScatLoss(iE1,iE2,iCh,iSlot)
                      Curr = ComputeReactionCurrent( .FALSE., Bal_InSterbenz(iA,iSlot) .AND. StB, Gain, Loss, &
                        Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                        Bal_CapDep(iA,iSlot), DepB )
                      IF ( iF == 1 ) THEN
                        SpRes(iCh)     = SpRes(iCh)     - TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * PopB + Loss * VacB ) * Bal_Dir(iA,iSlot)
                      ELSE
                        SpRes(iCh)     = SpRes(iCh)     + TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iSlot)
                      END IF
                    END DO
                  END DO
                END DO
              END IF
            ELSE
              DO iFlav = 1, 2
                IF ( .NOT. Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
                DO iCh = 1, 2
                  iS1 = iCh
                  iS2 = iCh + 2
                  IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
                  DO iE2 = 1, nE
                    iB   = (iS2 - 1) * nE + iE2
                    PopB = Bal_CapPop(iB,iSlot)
                    VacB = One - PopB
                    TB   = Bal_Target(iB,iSlot)
                    VB   = Bal_Vac(iB,iSlot)
                    DepB = Bal_CapDep(iB,iSlot)
                    StB  = Bal_InSterbenz(iB,iSlot)
                    DO iE1 = 1, nE
                      iA   = (iS1 - 1) * nE + iE1
                      PopA = Bal_CapPop(iA,iSlot)
                      VacA = One - PopA
                      Gain = Bal_FlavGain(iE1,iE2,iCh,iFlav,iSlot)
                      Loss = Bal_FlavLoss(iE1,iE2,iCh,iFlav,iSlot)
                      Curr = ComputeReactionCurrent( .FALSE., Bal_InSterbenz(iA,iSlot) .AND. StB, Gain, Loss, &
                        Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                        Bal_CapDep(iA,iSlot), DepB )
                      IF ( iF == 1 ) THEN
                        SpRes(iCh)     = SpRes(iCh)     - TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * PopB + Loss * VacB ) * Bal_Dir(iA,iSlot)
                      ELSE
                        SpRes(iCh)     = SpRes(iCh)     + TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * VacA + Loss * PopA ) * Bal_Dir(iB,iSlot)
                      END IF
                    END DO
                  END DO
                END DO
              END DO
            END IF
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
            iFirst   = (SpIdx(iSpSlot) - 1) * nE + 1
            iLast    = SpIdx(iSpSlot) * nE
            DO iBin = iFirst, iLast
              IF ( Bal_Dir(iBin,iSlot) > Zero ) THEN
                BoundDist = MERGE( Bal_DensBefore(iBin,iSlot), DnuMax - Bal_DensBefore(iBin,iSlot), StepSign < Zero )
                IF ( BoundDist / HUGE( One ) <= Bal_Dir(iBin,iSlot) ) &
                  MaxChg = MIN( MaxChg, BoundDist / Bal_Dir(iBin,iSlot) )
              END IF
            END DO
            IF ( MaxChg == Zero ) CYCLE
            SpStep(iSpSlot) = StepSign * MaxChg
            DO iBin = iFirst, iLast
              IF ( Bal_Dir(iBin,iSlot) > Zero ) THEN
                Bal_DensChg(iBin,iSlot) = SpStep(iSpSlot) * Bal_Dir(iBin,iSlot)
                UpdDens                 = Bal_DensBefore(iBin,iSlot) + Bal_DensChg(iBin,iSlot)
                IF ( UpdDens <= Zero )   Bal_DensChg(iBin,iSlot) = -Bal_DensBefore(iBin,iSlot)
                IF ( UpdDens >= DnuMax ) Bal_DensChg(iBin,iSlot) = DnuMax - Bal_DensBefore(iBin,iSlot)
                PopulationCorrection(iBin) = PopulationCorrection(iBin) + Bal_DensChg(iBin,iSlot)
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
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Bal_Dir(iBin,iSlot) = Zero
          IF ( Bal_DensBefore(iBin,iSlot) > Zero .AND. Bal_DensBefore(iBin,iSlot) < DnuMax ) &
            Bal_Dir(iBin,iSlot) = Bal_DensBefore(iBin,iSlot) * ( DnuMax - Bal_DensBefore(iBin,iSlot) )
          RelWeight(iS) = RelWeight(iS) + NumberWeights(iBin) * NumberFactor(iBin) * Bal_Dir(iBin,iSlot)
        END DO
      END DO

      HaveDir = .FALSE.
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS    = GroupSpecies(iLoc, iGrp)
        iPart = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
        DO iBin = (iS - 1) * nE + 1, iS * nE
          IF ( RelWeight(iS) > Zero .AND. RelWeight(iPart) > Zero ) THEN
            Bal_Dir(iBin,iSlot) = Bal_Dir(iBin,iSlot) / RelWeight(iS)
          ELSE
            Bal_Dir(iBin,iSlot) = Zero
          END IF
          IF ( Bal_Dir(iBin,iSlot) > Zero ) HaveDir = .TRUE.
        END DO
      END DO
      IF ( .NOT. HaveDir ) CYCLE

      NumConst = Zero
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          NumConst = NumConst + NumberWeights(iBin) * ( NativeNumberChange(iBin) &
            + NumberFactor(iBin) * PopulationCorrection(iBin) + TimeStep * Bal_Chi(iBin,iSlot) * Bal_CapDep(iBin,iSlot) )
        END DO
      END DO

      DO iF = 1, nS / 2
        iS1 = 2 * iF - 1
        iS2 = 2 * iF
        IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
        IF ( HasCombined ) THEN
          IF ( .NOT. HasAnyPair ) CYCLE
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = Bal_CapPop(iB,iSlot)
            VacB = One - PopB
            TB   = Bal_Target(iB,iSlot)
            VB   = Bal_Vac(iB,iSlot)
            DepB = Bal_CapDep(iB,iSlot)
            StB  = Bal_InSterbenz(iB,iSlot)
            DO iE1 = 1, nE
              iA   = (iS1 - 1) * nE + iE1
              PopA = Bal_CapPop(iA,iSlot)
              VacA = One - PopA
              Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iSlot) .AND. StB, &
                Bal_TotPairGain(iE1,iE2,iF,iSlot), Bal_TotPairLoss(iE1,iE2,iF,iSlot), &
                Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                Bal_CapDep(iA,iSlot), DepB )
              NumConst = NumConst - Two * TimeStep * Curr
            END DO
          END DO
        ELSE
          DO iPair = 1, nPairProcesses
            IF ( .NOT. Enabled(PairProcessIDOf(iPair)) ) CYCLE
            DO iE2 = 1, nE
              iB   = (iS2 - 1) * nE + iE2
              PopB = Bal_CapPop(iB,iSlot)
              VacB = One - PopB
              TB   = Bal_Target(iB,iSlot)
              VB   = Bal_Vac(iB,iSlot)
              DepB = Bal_CapDep(iB,iSlot)
              StB  = Bal_InSterbenz(iB,iSlot)
              DO iE1 = 1, nE
                iA   = (iS1 - 1) * nE + iE1
                PopA = Bal_CapPop(iA,iSlot)
                VacA = One - PopA
                Curr = ComputeReactionCurrent( .TRUE., Bal_InSterbenz(iA,iSlot) .AND. StB, &
                  Bal_PairGain(iE1,iE2,iF,iPair,iSlot), Bal_PairLoss(iE1,iE2,iF,iPair,iSlot), &
                  Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                  Bal_CapDep(iA,iSlot), DepB )
                NumConst = NumConst - Two * TimeStep * Curr
              END DO
            END DO
          END DO
        END IF
      END DO
      IF ( NumConst == Zero ) CYCLE

      StepSign = MERGE( -One, One, NumConst > Zero )
      MaxChg   = HUGE( One )
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          IF ( Bal_Dir(iBin,iSlot) > Zero ) THEN
            BoundDist = MERGE( Bal_DensBefore(iBin,iSlot), DnuMax - Bal_DensBefore(iBin,iSlot), StepSign < Zero )
            IF ( BoundDist / HUGE( One ) <= Bal_Dir(iBin,iSlot) ) &
              MaxChg = MIN( MaxChg, BoundDist / Bal_Dir(iBin,iSlot) )
          END IF
        END DO
      END DO
      IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) CYCLE

      NumLin = Zero
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Bal_DensChg(iBin,iSlot) = StepSign * MaxChg * Bal_Dir(iBin,iSlot)
          NumLin = NumLin + NumberWeights(iBin) * ( NumberFactor(iBin) + TimeStep * Bal_Chi(iBin,iSlot) ) &
            * Bal_DensChg(iBin,iSlot)
        END DO
      END DO

      NumQuad = Zero
      DO iF = 1, nS / 2
        iS1 = 2 * iF - 1
        iS2 = 2 * iF
        IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
        IF ( HasCombined ) THEN
          IF ( .NOT. HasAnyPair ) CYCLE
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = Bal_CapPop(iB,iSlot)
            VacB = One - PopB
            ChgB = Bal_DensChg(iB,iSlot)
            DO iE1 = 1, nE
              iA       = (iS1 - 1) * nE + iE1
              PopA     = Bal_CapPop(iA,iSlot)
              VacA     = One - PopA
              ChgA     = Bal_DensChg(iA,iSlot)
              Gain     = Bal_TotPairGain(iE1,iE2,iF,iSlot)
              Loss     = Bal_TotPairLoss(iE1,iE2,iF,iSlot)
              LinCurr  = -( Gain * VacB + Loss * PopB ) * ChgA - ( Gain * VacA + Loss * PopA ) * ChgB
              QuadCurr = ( Gain - Loss ) * ChgA * ChgB
              NumLin   = NumLin  - Two * TimeStep * LinCurr
              NumQuad  = NumQuad - Two * TimeStep * QuadCurr
            END DO
          END DO
        ELSE
          DO iPair = 1, nPairProcesses
            IF ( .NOT. Enabled(PairProcessIDOf(iPair)) ) CYCLE
            DO iE2 = 1, nE
              iB   = (iS2 - 1) * nE + iE2
              PopB = Bal_CapPop(iB,iSlot)
              VacB = One - PopB
              ChgB = Bal_DensChg(iB,iSlot)
              DO iE1 = 1, nE
                iA       = (iS1 - 1) * nE + iE1
                PopA     = Bal_CapPop(iA,iSlot)
                VacA     = One - PopA
                ChgA     = Bal_DensChg(iA,iSlot)
                Gain     = Bal_PairGain(iE1,iE2,iF,iPair,iSlot)
                Loss     = Bal_PairLoss(iE1,iE2,iF,iPair,iSlot)
                LinCurr  = -( Gain * VacB + Loss * PopB ) * ChgA - ( Gain * VacA + Loss * PopA ) * ChgB
                QuadCurr = ( Gain - Loss ) * ChgA * ChgB
                NumLin   = NumLin  - Two * TimeStep * LinCurr
                NumQuad  = NumQuad - Two * TimeStep * QuadCurr
              END DO
            END DO
          END DO
        END IF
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
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Bal_DensChg(iBin,iSlot) = RootFrac * Bal_DensChg(iBin,iSlot)
          IF ( Bal_Dir(iBin,iSlot) > Zero ) THEN
            UpdDens = Bal_DensBefore(iBin,iSlot) + Bal_DensChg(iBin,iSlot)
            IF ( UpdDens <= Zero )   Bal_DensChg(iBin,iSlot) = -Bal_DensBefore(iBin,iSlot)
            IF ( UpdDens >= DnuMax ) Bal_DensChg(iBin,iSlot) = DnuMax - Bal_DensBefore(iBin,iSlot)
          END IF
          PopulationCorrection(iBin) = PopulationCorrection(iBin) + Bal_DensChg(iBin,iSlot)
        END DO
      END DO
      Error = 0
    END DO
  END SUBROUTINE CorrectSpeciesNumberMoments


  SUBROUTINE CorrectSharedLeptonExchange &
    ( iSlot, nEnergy, nSpecies, Enabled, TimeStep, DnuMax, &
      nGroups, SpeciesGroup, GroupSpeciesCount, GroupSpecies, GroupHasFlavor, &
      PreserveIMDProd, HasCombined, HasAnyFlavScat, &
      NumberWeights, NumberFactor, NumberResidual, DnuProposal, NativeNumberChange, ProposalDeparture, &
      MuonResponse, MuonChange, PopulationCorrection, FamilyChange, Error, ReasonCode )
    ! Enforce frozen family lepton-charge balance across all reaction groups and
    ! uncoupled EmAb-only bins via piecewise-affine/quadratic algebraic inversion.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, nEnergy, nSpecies, nGroups
    INTEGER,  INTENT(in)  :: SpeciesGroup(nMaxSpecies), GroupSpeciesCount(nMaxSpecies)
    INTEGER,  INTENT(in)  :: GroupSpecies(nMaxSpecies,nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), GroupHasFlavor(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasCombined, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: TimeStep, DnuMax
    REAL(DP), INTENT(in)  :: NumberWeights(:), NumberFactor(:), NumberResidual(:)
    REAL(DP), INTENT(in)  :: DnuProposal(:), NativeNumberChange(:), ProposalDeparture(:)
    REAL(DP), INTENT(in)  :: MuonResponse(2), MuonChange
    REAL(DP), INTENT(out) :: PopulationCorrection(:), FamilyChange(3)
    INTEGER,  INTENT(out) :: Error, ReasonCode

    INTEGER  :: nE, nBins, iGrp, iLoc, iS, iBin, iF, iFlav, iCh, iE1, iE2, nBreaks, Piece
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

    nE    = nEnergy
    nBins = nE * nSpecies
    IF ( Bal_nBins /= nBins ) RETURN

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
        iF = ( iS + 1 ) / 2
        DO iBin = (iS - 1) * nE + 1, iS * nE
          FamCnt(iF)                     = FamCnt(iF) + 1
          Bal_FamBin(FamCnt(iF),iF,iSlot)= iBin
          Bal_CapPop(iBin,iSlot)         = MIN( DnuMax, DnuProposal(iBin) )
          Bal_CapDep(iBin,iSlot)         = ProposalDeparture(iBin)
          IF ( DnuProposal(iBin) >= DnuMax ) Bal_CapDep(iBin,iSlot) = DnuMax - Bal_Target(iBin,iSlot)
          IF ( DnuProposal(iBin) == Zero )   Bal_CapDep(iBin,iSlot) = -Bal_Target(iBin,iSlot)
        END DO
      END DO

      IF ( ANY( MuonResponse > Zero ) .AND. FamCnt(2) > 0 ) THEN
        Error = 2
        IF ( FamCnt(2) /= 2 * nE ) RETURN
      END IF

      CALL ComputeSharedFamilySources &
        ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, GroupHasFlavor(iGrp), &
          PreserveIMDProd, HasCombined, HasAnyFlavScat, NumberWeights, CompSrc )

      Defect     = -TimeStep * CompSrc
      GrpRes     = Zero
      GrpPopMeas = Zero
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        iF = ( iS + 1 ) / 2
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Defect(iF) = Defect(iF) + Bal_ChargeSign(iBin) * NumberWeights(iBin) * NativeNumberChange(iBin)
          GrpRes     = GrpRes     + NumberWeights(iBin) * ABS( NumberResidual(iBin) )
          GrpPopMeas = GrpPopMeas + NumberWeights(iBin) * NumberFactor(iBin) * Bal_CapPop(iBin,iSlot)
        END DO
      END DO

      IF ( ALL( Defect == Zero ) .AND. .NOT. ANY( MuonResponse > Zero ) ) THEN
        FamilyChange = FamilyChange + TimeStep * CompSrc
        CYCLE
      END IF

      GrpRes = MAX( GrpRes, MAXVAL( ABS( Defect ) ) )
      DO iLoc = 1, GroupSpeciesCount(iGrp)
        iS = GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          PopFrac = Zero
          IF ( GrpPopMeas > Zero ) THEN
            PopFrac = NumberWeights(iBin) * NumberFactor(iBin) * Bal_CapPop(iBin,iSlot) / GrpPopMeas
          END IF
          Bal_BinNumW(iBin,iSlot) = NumberWeights(iBin) * NumberFactor(iBin) &
            * Bal_Occ(iBin,iSlot) * ( One - Bal_Occ(iBin,iSlot) ) + GrpRes * PopFrac
          Bal_BinDir(iBin,iSlot)  = Bal_ChargeSign(iBin) &
            * ( Bal_BinNumW(iBin,iSlot) / NumberWeights(iBin) ) / NumberFactor(iBin)
        END DO
      END DO

      DO iF = 1, nTotalFamilies
        iLoc = FamCnt(iF)
        IF ( iLoc == 0 ) CYCLE
        UseMatResp = ( iF == 2 .AND. MuonResponse(1) > Zero )
        CALL BuildLeptonChargePath &
          ( iLoc, Bal_FamBin(1:iLoc,iF,iSlot), Bal_ChargeSign, NumberWeights, NumberFactor, &
            DnuProposal, NativeNumberChange, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
            Bal_BinNumW(:,iSlot), ProposalDeparture, TimeStep, DnuMax, &
            UseMatResp, MuonResponse(1), MuonChange, &
            Bal_Brk(1:2*iLoc+1,iF,iSlot), Bal_ChgVal(1:2*iLoc+1,iF,iSlot), &
            Bal_ChgSlope(1:2*iLoc+2,iF,iSlot), Bal_BrkBin(1:2*iLoc+1,iF,iSlot), &
            Bal_BrkCap(1:2*iLoc+1,iF,iSlot), Error )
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
          DO iCh = 1, 2
            IF ( SpeciesGroup(iCh) /= iGrp .OR. FlavOvfl ) CYCLE
            DO iE2 = 1, nE
              IF ( FlavOvfl ) EXIT
              DO iE1 = 1, nE
                BndTerm = MAX( Bal_FlavGain(iE1,iE2,iCh,iFlav,iSlot), Bal_FlavLoss(iE1,iE2,iCh,iFlav,iSlot) )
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

        DO iF = 1, 2
          nBreaks = 2 * FamCnt(iF) + 1
          IF ( FamCnt(iF) == 0 ) RETURN
          IF ( Bal_ChgSlope(1,iF,iSlot) == Zero ) THEN
            IF ( iF == 1 ) ExchLo = MAX( ExchLo, Bal_ChgVal(1,iF,iSlot) )
            IF ( iF == 2 ) ExchHi = MIN( ExchHi, -MuonChgFac * Bal_ChgVal(1,iF,iSlot) )
          END IF
          IF ( Bal_ChgSlope(nBreaks+1,iF,iSlot) == Zero ) THEN
            IF ( iF == 1 ) ExchHi = MIN( ExchHi, Bal_ChgVal(nBreaks,iF,iSlot) )
            IF ( iF == 2 ) ExchLo = MAX( ExchLo, -MuonChgFac * Bal_ChgVal(nBreaks,iF,iSlot) )
          END IF
        END DO
        IF ( ExchLo > ExchHi ) RETURN

        CurExch = MAX( ExchLo, MIN( Zero, ExchHi ) )
        CALL InvertFlavorChargePaths &
          ( FamCnt, Bal_Brk(:,:,iSlot), Bal_ChgVal(:,:,iSlot), Bal_ChgSlope(:,:,iSlot), &
            MuonChgFac, CurExch, .TRUE., Lambda, LambdaSlope, Error )
        IF ( Error /= 0 ) RETURN
        CALL EvaluateFlavorPopulations &
          ( nBins, FamCnt, Bal_FamBin(:,:,iSlot), DnuProposal, ProposalDeparture, &
            Bal_BinDir(:,iSlot), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
            TimeStep, DnuMax, Lambda, Bal_PopRef(:,iSlot), MuonResponse(2) > Zero, MuonSrcRef )
        CALL EvaluateFlavorCurrent &
          ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
            DnuProposal, ProposalDeparture, DnuMax, Bal_PopRef(:,iSlot), Lambda, CurVal )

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

          ! Merge the two monotone family breakpoint lists in O(nE) strictly inside (CurExch, EndExch).
          nCandBrk                  = 1
          Bal_FlavBreaks(1,iSlot)   = CurExch
          DO
            Have1 = .FALSE.
            DO WHILE ( i1 >= 1 .AND. i1 <= nB1 )
              Val1 = Bal_ChgVal(i1,1,iSlot)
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
              Val2 = -MuonChgFac * Bal_ChgVal(i2,2,iSlot)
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
            IF ( ( ExchDir > Zero .AND. BrkExch > Bal_FlavBreaks(nCandBrk,iSlot) ) &
                 .OR. ( ExchDir < Zero .AND. BrkExch < Bal_FlavBreaks(nCandBrk,iSlot) ) ) THEN
              nCandBrk                      = nCandBrk + 1
              Bal_FlavBreaks(nCandBrk,iSlot) = BrkExch
            END IF
          END DO
          IF ( ( ExchDir > Zero .AND. EndExch > Bal_FlavBreaks(nCandBrk,iSlot) ) &
               .OR. ( ExchDir < Zero .AND. EndExch < Bal_FlavBreaks(nCandBrk,iSlot) ) ) THEN
            nCandBrk                      = nCandBrk + 1
            Bal_FlavBreaks(nCandBrk,iSlot) = EndExch
          END IF

          Error = 2
          IF ( nCandBrk < 2 ) RETURN

          ! Locate the unique bracketed piece [iLo, iHi] using fast-path piece 1
          ! followed by O(log nE) monotone binary search.
          iLo      = 1
          iHi      = 2
          NextExch = Bal_FlavBreaks(2,iSlot)
          CALL InvertFlavorChargePaths &
            ( FamCnt, Bal_Brk(:,:,iSlot), Bal_ChgVal(:,:,iSlot), Bal_ChgSlope(:,:,iSlot), &
              MuonChgFac, NextExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
          IF ( Error /= 0 ) RETURN
          CALL EvaluateFlavorPopulations &
            ( nBins, FamCnt, Bal_FamBin(:,:,iSlot), DnuProposal, ProposalDeparture, &
              Bal_BinDir(:,iSlot), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
              TimeStep, DnuMax, Lambda, Bal_PopNext(:,iSlot), MuonResponse(2) > Zero, MuonSrcNext )
          CALL EvaluateFlavorCurrent &
            ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
              DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iSlot), Lambda, NextCur )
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
              IF ( ABS( Bal_FlavBreaks(nCandBrk,iSlot) ) == HUGE( One ) .AND. nCandBrk >= 3 ) nFinBrk = nCandBrk - 1

              IF ( nFinBrk > 2 ) THEN
                MidExch = Bal_FlavBreaks(nFinBrk,iSlot)
                CALL InvertFlavorChargePaths &
                  ( FamCnt, Bal_Brk(:,:,iSlot), Bal_ChgVal(:,:,iSlot), Bal_ChgSlope(:,:,iSlot), &
                    MuonChgFac, MidExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
                IF ( Error /= 0 ) RETURN
                CALL EvaluateFlavorPopulations &
                  ( nBins, FamCnt, Bal_FamBin(:,:,iSlot), DnuProposal, ProposalDeparture, &
                    Bal_BinDir(:,iSlot), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
                    TimeStep, DnuMax, Lambda, Bal_PopNext(:,iSlot), MuonResponse(2) > Zero, MuonSrcMid )
                CALL EvaluateFlavorCurrent &
                  ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
                    DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iSlot), Lambda, MidCur )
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
                  MidExch = Bal_FlavBreaks(iMid,iSlot)
                  CALL InvertFlavorChargePaths &
                    ( FamCnt, Bal_Brk(:,:,iSlot), Bal_ChgVal(:,:,iSlot), Bal_ChgSlope(:,:,iSlot), &
                      MuonChgFac, MidExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
                  IF ( Error /= 0 ) RETURN
                  CALL EvaluateFlavorPopulations &
                    ( nBins, FamCnt, Bal_FamBin(:,:,iSlot), DnuProposal, ProposalDeparture, &
                      Bal_BinDir(:,iSlot), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
                      TimeStep, DnuMax, Lambda, Bal_PopNext(:,iSlot), MuonResponse(2) > Zero, MuonSrcMid )
                  CALL EvaluateFlavorCurrent &
                    ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
                      DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iSlot), Lambda, MidCur )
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
            CurExch  = Bal_FlavBreaks(iLo,iSlot)
            NextExch = Bal_FlavBreaks(iHi,iSlot)
            CALL InvertFlavorChargePaths &
              ( FamCnt, Bal_Brk(:,:,iSlot), Bal_ChgVal(:,:,iSlot), Bal_ChgSlope(:,:,iSlot), &
                MuonChgFac, CurExch, ( ExchDir > Zero ), RefLambda, LambdaSlope, Error )
            IF ( Error /= 0 ) RETURN
            IF ( iLo > 1 ) THEN
              CALL EvaluateFlavorPopulations &
                ( nBins, FamCnt, Bal_FamBin(:,:,iSlot), DnuProposal, ProposalDeparture, &
                  Bal_BinDir(:,iSlot), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
                  TimeStep, DnuMax, RefLambda, Bal_PopRef(:,iSlot), MuonResponse(2) > Zero, MuonSrcRef )
              CALL EvaluateFlavorCurrent &
                ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
                  DnuProposal, ProposalDeparture, DnuMax, Bal_PopRef(:,iSlot), RefLambda, CurVal )
              CALL InvertFlavorChargePaths &
                ( FamCnt, Bal_Brk(:,:,iSlot), Bal_ChgVal(:,:,iSlot), Bal_ChgSlope(:,:,iSlot), &
                  MuonChgFac, NextExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error )
              IF ( Error /= 0 ) RETURN
              CALL EvaluateFlavorPopulations &
                ( nBins, FamCnt, Bal_FamBin(:,:,iSlot), DnuProposal, ProposalDeparture, &
                  Bal_BinDir(:,iSlot), Bal_ChargeSign, NumberWeights, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
                  TimeStep, DnuMax, Lambda, Bal_PopNext(:,iSlot), MuonResponse(2) > Zero, MuonSrcNext )
              CALL EvaluateFlavorCurrent &
                ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
                  DnuProposal, ProposalDeparture, DnuMax, Bal_PopNext(:,iSlot), Lambda, NextCur )
            END IF

            Bal_PopDelta(:,iSlot) = Zero
            DO iF = 1, 2
              DO iLoc = 1, FamCnt(iF)
                iBin    = Bal_FamBin(iLoc,iF,iSlot)
                UnbRef  = DnuProposal(iBin) + Bal_BinDir(iBin,iSlot) * RefLambda(iF)
                UnbNext = DnuProposal(iBin) + Bal_BinDir(iBin,iSlot) * Lambda(iF)
                Bal_PopDelta(iBin,iSlot) = Bal_PopNext(iBin,iSlot) - Bal_PopRef(iBin,iSlot)
                IF ( UnbRef >= Zero .AND. UnbRef <= DnuMax .AND. UnbNext >= Zero .AND. UnbNext <= DnuMax ) &
                  Bal_PopDelta(iBin,iSlot) = Bal_BinDir(iBin,iSlot) * ( Lambda(iF) - RefLambda(iF) )
              END DO
            END DO

            CALL EvaluateFlavorFinitePolynomial &
              ( iSlot, iGrp, nEnergy, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
                Bal_PopRef(:,iSlot), Bal_PopDelta(:,iSlot), LinCur, QuadCur )

            ExchW        = NextExch - CurExch
            MuonDiffStep = Zero
            IF ( MuonResponse(2) > Zero ) THEN
              DO iLoc = 1, FamCnt(2)
                iBin    = Bal_FamBin(iLoc,2,iSlot)
                UnbRef  = DnuProposal(iBin) + Bal_BinDir(iBin,iSlot) * RefLambda(2)
                UnbNext = DnuProposal(iBin) + Bal_BinDir(iBin,iSlot) * Lambda(2)
                BefVal  = MAX( Zero, UnbNext ) - MAX( Zero, UnbRef )
                IF ( UnbRef >= Zero .AND. UnbNext >= Zero ) &
                  BefVal = Bal_BinDir(iBin,iSlot) * ( Lambda(2) - RefLambda(2) )
                MuonDiffStep = MuonDiffStep + Bal_ChargeSign(iBin) * NumberWeights(iBin) * NumberFactor(iBin) * BefVal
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
                ( FamCnt, Bal_Brk(:,:,iSlot), Bal_ChgVal(:,:,iSlot), Bal_ChgSlope(:,:,iSlot), &
                  MuonChgFac, SelExch, .TRUE., Lambda, LambdaSlope, Error )
              IF ( Error /= 0 ) RETURN
              ChgParam(1:2) = Lambda
            END IF
          END IF
        END IF
        Error = 2
        IF ( .NOT. FoundRoot ) RETURN
      END IF

      DO iF = 1, nTotalFamilies
        nBreaks = 2 * FamCnt(iF) + 1
        IF ( FamCnt(iF) == 0 ) CYCLE
        IF ( .NOT. HasFlav .OR. iF == 3 ) THEN
          CALL InvertLeptonChargePath &
            ( nBreaks, Bal_Brk(1:nBreaks,iF,iSlot), Bal_ChgVal(1:nBreaks,iF,iSlot), &
              Bal_ChgSlope(1:nBreaks+1,iF,iSlot), Zero, .TRUE., ChgParam(iF), InvSlope, Piece, Error )
          IF ( Error /= 0 ) THEN
            ReasonCode = iReason_LeptonInvert
            RETURN
          END IF
        END IF
        DO iLoc = 1, FamCnt(iF)
          iBin                       = Bal_FamBin(iLoc,iF,iSlot)
          PopulationCorrection(iBin) = Bal_BinDir(iBin,iSlot) * ChgParam(iF)
          BefVal                     = DnuProposal(iBin) + PopulationCorrection(iBin)
          IF ( BefVal < Zero ) THEN
            PopulationCorrection(iBin) = -DnuProposal(iBin)
            BefVal                     = Zero
          END IF
          Bal_CapPop(iBin,iSlot) = MIN( DnuMax, BefVal )
          Bal_CapDep(iBin,iSlot) = ProposalDeparture(iBin) + PopulationCorrection(iBin)
          IF ( BefVal >= DnuMax ) Bal_CapDep(iBin,iSlot) = DnuMax - Bal_Target(iBin,iSlot)
          IF ( BefVal == Zero )   Bal_CapDep(iBin,iSlot) = -Bal_Target(iBin,iSlot)
        END DO
      END DO

      CALL ComputeSharedFamilySources &
        ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, GroupHasFlavor(iGrp), &
          PreserveIMDProd, HasCombined, HasAnyFlavScat, NumberWeights, CompSrc )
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
      iF = ( iS + 1 ) / 2
      IF ( iF == 2 .AND. ANY( MuonResponse > Zero ) ) THEN
        Error      = 2
        ReasonCode = iReason_LeptonInvert
        RETURN
      END IF
      DO iBin = (iS - 1) * nE + 1, iS * nE
        Bal_CapPop(iBin,iSlot) = MIN( DnuMax, DnuProposal(iBin) )
        SingleDep              = ProposalDeparture(iBin)
        IF ( DnuProposal(iBin) >= DnuMax ) SingleDep = DnuMax - Bal_Target(iBin,iSlot)
        IF ( DnuProposal(iBin) == Zero )   SingleDep = -Bal_Target(iBin,iSlot)
        CompSrc(1) = -Bal_ChargeSign(iBin) * NumberWeights(iBin) * Bal_Chi(iBin,iSlot) * SingleDep
        Defect(1)  = Bal_ChargeSign(iBin) * NumberWeights(iBin) * NativeNumberChange(iBin) - TimeStep * CompSrc(1)
        IF ( Defect(1) == Zero ) THEN
          FamilyChange(iF) = FamilyChange(iF) + TimeStep * CompSrc(1)
          CYCLE
        END IF
        GrpRes  = MAX( NumberWeights(iBin) * ABS( NumberResidual(iBin) ), ABS( Defect(1) ) )
        PopFrac = MERGE( One, Zero, Bal_CapPop(iBin,iSlot) > Zero )
        Bal_BinNumW(iBin,iSlot) = NumberWeights(iBin) * NumberFactor(iBin) &
          * Bal_Occ(iBin,iSlot) * ( One - Bal_Occ(iBin,iSlot) ) + GrpRes * PopFrac
        Bal_BinDir(iBin,iSlot)  = Bal_ChargeSign(iBin) &
          * ( Bal_BinNumW(iBin,iSlot) / NumberWeights(iBin) ) / NumberFactor(iBin)

        SingleFamBin(1) = iBin
        CALL BuildLeptonChargePath &
          ( 1, SingleFamBin, Bal_ChargeSign, NumberWeights, NumberFactor, &
            DnuProposal, NativeNumberChange, Bal_Chi(:,iSlot), Bal_Target(:,iSlot), &
            Bal_BinNumW(:,iSlot), ProposalDeparture, TimeStep, DnuMax, &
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
        PopulationCorrection(iBin) = Bal_BinDir(iBin,iSlot) * ChgParam(1)
        BefVal                     = DnuProposal(iBin) + PopulationCorrection(iBin)
        IF ( BefVal < Zero ) THEN
          PopulationCorrection(iBin) = -DnuProposal(iBin)
          BefVal                     = Zero
        END IF
        SingleDep = ProposalDeparture(iBin) + PopulationCorrection(iBin)
        IF ( BefVal >= DnuMax ) SingleDep = DnuMax - Bal_Target(iBin,iSlot)
        IF ( BefVal == Zero )   SingleDep = -Bal_Target(iBin,iSlot)
        FamilyChange(iF) = FamilyChange(iF) &
          - TimeStep * Bal_ChargeSign(iBin) * NumberWeights(iBin) * Bal_Chi(iBin,iSlot) * SingleDep
      END DO
    END DO

    Error      = 0
    ReasonCode = iReason_OK
  END SUBROUTINE CorrectSharedLeptonExchange


  SUBROUTINE ComputeSharedFamilySources &
    ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, GrpHasFlavor, &
      PreserveIMDProd, HasCombined, HasAnyFlavScat, NumberWeights, FamilySource )
    ! Sum EmAb and shared-flavor family sources for iGrp using slot scratch.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, iGrp, nEnergy, nBins, SpeciesGroup(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), GrpHasFlavor
    LOGICAL,  INTENT(in)  :: PreserveIMDProd, HasCombined, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: NumberWeights(:)
    REAL(DP), INTENT(out) :: FamilySource(3)

    INTEGER  :: nE, iBin, iS, iF, iFlav, iCh, iS1, iS2, iE1, iE2, iA, iB
    REAL(DP) :: Val, ChargeSign, PopA, PopB, VacA, VacB, TB, VB, DepB, SrcCorr(3)
    LOGICAL  :: GroupTarget, IsPair, StB, UseDep

    nE           = nEnergy
    FamilySource = Zero
    SrcCorr      = Zero
    GroupTarget  = Enabled(iProc_IMD)
    IF ( GroupTarget ) THEN
      Bal_TgtCoeff(:,:,iSlot)  = Zero
      Bal_CoeffCorr(:,:,iSlot) = Zero
    END IF

    DO iBin = 1, nBins
      iS = ( iBin - 1 ) / nE + 1
      IF ( SpeciesGroup(iS) /= iGrp ) CYCLE
      iF = ( iS + 1 ) / 2
      Bal_InSterbenz(iBin,iSlot) = InSterbenzInterval( Bal_CapPop(iBin,iSlot), Bal_Target(iBin,iSlot) )
      IF ( GroupTarget ) THEN
        CALL AccumulateEmissionFamilySource &
          ( iBin, iF, Bal_ChargeSign(iBin) * NumberWeights(iBin), &
            Bal_Chi(iBin,iSlot), Bal_Target(iBin,iSlot), Bal_CapPop(iBin,iSlot), Bal_CapDep(iBin,iSlot), &
            Bal_TgtCoeff(:,:,iSlot), Bal_CoeffCorr(:,:,iSlot), FamilySource, SrcCorr )
      ELSE
        FamilySource(iF) = FamilySource(iF) - Bal_ChargeSign(iBin) * NumberWeights(iBin) &
          * Bal_Chi(iBin,iSlot) * Bal_CapDep(iBin,iSlot)
      END IF
    END DO

    IF ( GrpHasFlavor ) THEN
      IF ( HasCombined ) THEN
        IF ( HasAnyFlavScat ) THEN
          DO iCh = 1, 2
            iS1 = iCh
            IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
            iS2        = iCh + 2
            ChargeSign = REAL( 3 - 2 * iCh, DP )
            DO iE2 = 1, nE
              iB   = (iS2 - 1) * nE + iE2
              PopB = Bal_CapPop(iB,iSlot)
              VacB = One - PopB
              TB   = Bal_Target(iB,iSlot)
              VB   = Bal_Vac(iB,iSlot)
              DepB = Bal_CapDep(iB,iSlot)
              StB  = Bal_InSterbenz(iB,iSlot)
              DO iE1 = 1, nE
                iA   = (iS1 - 1) * nE + iE1
                PopA = Bal_CapPop(iA,iSlot)
                VacA = One - PopA
                Val  = ComputeReactionCurrent( .FALSE., Bal_InSterbenz(iA,iSlot) .AND. StB, &
                  Bal_TotFlavScatGain(iE1,iE2,iCh,iSlot), Bal_TotFlavScatLoss(iE1,iE2,iCh,iSlot), &
                  Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                  Bal_CapDep(iA,iSlot), DepB )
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
          DO iCh = 1, 2
            iS1 = iCh
            IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
            iS2        = 5 - iCh
            ChargeSign = REAL( 3 - 2 * iCh, DP )
            DO iE2 = 1, nE
              iB   = (iS2 - 1) * nE + iE2
              PopB = Bal_CapPop(iB,iSlot)
              VacB = One - PopB
              TB   = Bal_Target(iB,iSlot)
              VB   = Bal_Vac(iB,iSlot)
              DepB = Bal_CapDep(iB,iSlot)
              StB  = Bal_InSterbenz(iB,iSlot)
              DO iE1 = 1, nE
                iA     = (iS1 - 1) * nE + iE1
                PopA   = Bal_CapPop(iA,iSlot)
                VacA   = One - PopA
                UseDep = Bal_InSterbenz(iA,iSlot) .AND. StB
                Val    = ComputeReactionCurrent( .TRUE., UseDep, &
                  Bal_FlavGain(iE1,iE2,iCh,iFlav_IMD,iSlot), Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot), &
                  Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, &
                  Bal_CapDep(iA,iSlot), DepB )
                CALL AccumulateIMDFamilySource( iB, ChargeSign, Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot), &
                  Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, UseDep, &
                  Val, PreserveIMDProd, Bal_TgtCoeff(:,:,iSlot), Bal_CoeffCorr(:,:,iSlot), &
                  FamilySource, SrcCorr )
              END DO
            END DO
          END DO
        END IF
      ELSE
        DO iFlav = 1, nFlavProcesses
          IF ( .NOT. Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
          IsPair = ( iFlav == iFlav_IMD )
          DO iCh = 1, 2
            iS1 = iCh
            IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
            iS2        = MERGE( 5 - iCh, iCh + 2, IsPair )
            ChargeSign = REAL( 3 - 2 * iCh, DP )
            DO iE2 = 1, nE
              iB   = (iS2 - 1) * nE + iE2
              PopB = Bal_CapPop(iB,iSlot)
              VacB = One - PopB
              TB   = Bal_Target(iB,iSlot)
              VB   = Bal_Vac(iB,iSlot)
              DepB = Bal_CapDep(iB,iSlot)
              StB  = Bal_InSterbenz(iB,iSlot)
              DO iE1 = 1, nE
                iA     = (iS1 - 1) * nE + iE1
                PopA   = Bal_CapPop(iA,iSlot)
                VacA   = One - PopA
                UseDep = Bal_InSterbenz(iA,iSlot) .AND. StB
                Val    = ComputeReactionCurrent( IsPair, UseDep, Bal_FlavGain(iE1,iE2,iCh,iFlav,iSlot), &
                  Bal_FlavLoss(iE1,iE2,iCh,iFlav,iSlot), Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, &
                  PopA, PopB, VacA, VacB, Bal_CapDep(iA,iSlot), DepB )
                IF ( GroupTarget ) THEN
                  IF ( IsPair ) THEN
                    CALL AccumulateIMDFamilySource( iB, ChargeSign, Bal_FlavLoss(iE1,iE2,iCh,iFlav,iSlot), &
                      Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, PopA, PopB, VacA, VacB, UseDep, &
                      Val, PreserveIMDProd, Bal_TgtCoeff(:,:,iSlot), Bal_CoeffCorr(:,:,iSlot), &
                      FamilySource, SrcCorr )
                  ELSE
                    CALL AccumulateFamilySource(  ChargeSign * Val, FamilySource(1), SrcCorr(1) )
                    CALL AccumulateFamilySource( -ChargeSign * Val, FamilySource(2), SrcCorr(2) )
                  END IF
                ELSE
                  FamilySource(1) = FamilySource(1) + ChargeSign * Val
                  FamilySource(2) = FamilySource(2) - ChargeSign * Val
                END IF
              END DO
            END DO
          END DO
        END DO
      END IF
    END IF

    IF ( GroupTarget ) THEN
      CALL FinalizeFamilySource( Bal_Target(:,iSlot), Bal_TgtCoeff(:,:,iSlot), &
                                 Bal_CoeffCorr(:,:,iSlot), FamilySource, SrcCorr )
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
    INTEGER  :: iF, nBreaks, LocPiece
    REAL(DP) :: ReqChg, ChgDeriv

    DO iF = 1, 2
      IncrChg = MERGE( .NOT. IncrExch, IncrExch, iF == 2 )
      nBreaks = 2 * FamCnt(iF) + 1
      ReqChg  = MERGE( -Exchange / MuonChgFac, Exchange, iF == 2 )
      CALL InvertLeptonChargePath &
        ( nBreaks, Breakpoint(1:nBreaks,iF), ChargeValue(1:nBreaks,iF), &
          ChargeSlope(1:nBreaks+1,iF), ReqChg, IncrChg, Lambda(iF), ChgDeriv, LocPiece, Error )
      IF ( Error /= 0 ) RETURN
      LambdaSlope(iF) = MERGE( -ChgDeriv / MuonChgFac, ChgDeriv, iF == 2 )
    END DO
  END SUBROUTINE InvertFlavorChargePaths


  SUBROUTINE EvaluateFlavorPopulations &
    ( nBins, FamCnt, FamilyBin, DnuProposal, ProposalDeparture, BinDirection, ChargeSign, &
      NumberWeights, Chi, TargetValues, TimeStep, DnuMax, Parameters, PopulationValues, &
      ComputeMuonSource, MuonSource )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nBins, FamCnt(nTotalFamilies), FamilyBin(:,:)
    REAL(DP), INTENT(in)  :: DnuProposal(nBins), ProposalDeparture(nBins), BinDirection(nBins), ChargeSign(nBins)
    REAL(DP), INTENT(in)  :: NumberWeights(nBins), Chi(nBins), TargetValues(nBins), TimeStep, DnuMax, Parameters(2)
    LOGICAL,  INTENT(in)  :: ComputeMuonSource
    REAL(DP), INTENT(out) :: PopulationValues(nBins), MuonSource

    INTEGER  :: iF, iLoc, iBin
    REAL(DP) :: UnbPop, LocDep

    MuonSource       = Zero
    PopulationValues = Zero
    DO iF = 1, 2
      DO iLoc = 1, FamCnt(iF)
        iBin                   = FamilyBin(iLoc, iF)
        UnbPop                 = DnuProposal(iBin) + BinDirection(iBin) * Parameters(iF)
        PopulationValues(iBin) = MIN( DnuMax, MAX( Zero, UnbPop ) )
        IF ( ComputeMuonSource .AND. iF == 2 ) THEN
          LocDep = PopulationValues(iBin) - TargetValues(iBin)
          IF ( UnbPop > Zero .AND. UnbPop < DnuMax ) LocDep = ProposalDeparture(iBin) + BinDirection(iBin) * Parameters(iF)
          MuonSource = MuonSource - ChargeSign(iBin) * NumberWeights(iBin) * Chi(iBin) * LocDep
        END IF
      END DO
    END DO
    IF ( ComputeMuonSource ) MuonSource = TimeStep * MuonSource
  END SUBROUTINE EvaluateFlavorPopulations


  SUBROUTINE EvaluateFlavorCurrent &
    ( iSlot, iGrp, nEnergy, nBins, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
      DnuProposal, ProposalDeparture, DnuMax, PopulationValues, Parameters, ExchangeValue )
    ! Evaluate shared electron-muon flavor current; hoists per-bin departures,
    ! vacancies, and Sterbenz flags once across the 4*nE bins.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, iGrp, nEnergy, nBins, SpeciesGroup(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), HasCombined, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: DnuProposal(:), ProposalDeparture(:), DnuMax
    REAL(DP), INTENT(in)  :: PopulationValues(:), Parameters(2)
    REAL(DP), INTENT(out) :: ExchangeValue

    INTEGER  :: nE, iBin, iF, iFlav, iCh, iS1, iS2, iE1, iE2, iA, iB
    LOGICAL  :: IsPair, StB
    REAL(DP) :: Unb, ChargeSign, LocalSum, PopB, VacB, TB, VB, DepB

    ExchangeValue = Zero
    nE            = nEnergy

    DO iBin = 1, MIN( 4 * nE, nBins )
      iF  = ( (iBin - 1) / nE + 2 ) / 2
      Unb = DnuProposal(iBin) + Bal_BinDir(iBin,iSlot) * Parameters(iF)
      IF ( Unb > Zero .AND. Unb < DnuMax ) THEN
        Bal_FlavDep(iBin,iSlot) = ProposalDeparture(iBin) + Bal_BinDir(iBin,iSlot) * Parameters(iF)
      ELSE
        Bal_FlavDep(iBin,iSlot) = PopulationValues(iBin) - Bal_Target(iBin,iSlot)
      END IF
      Bal_FlavVac(iBin,iSlot)    = One - PopulationValues(iBin)
      Bal_InSterbenz(iBin,iSlot) = InSterbenzInterval( PopulationValues(iBin), Bal_Target(iBin,iSlot) )
    END DO

    IF ( HasCombined ) THEN
      IF ( HasAnyFlavScat ) THEN
        DO iCh = 1, 2
          iS1 = iCh
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = iCh + 2
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalSum   = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = Bal_FlavVac(iB,iSlot)
            TB   = Bal_Target(iB,iSlot)
            VB   = Bal_Vac(iB,iSlot)
            DepB = Bal_FlavDep(iB,iSlot)
            StB  = Bal_InSterbenz(iB,iSlot)
            DO iE1 = 1, nE
              iA = (iS1 - 1) * nE + iE1
              IF ( Bal_InSterbenz(iA,iSlot) .AND. StB ) THEN
                LocalSum = LocalSum + ( ( Bal_TotFlavScatGain(iE1,iE2,iCh,iSlot) * Bal_Vac(iA,iSlot) * DepB &
                                        + Bal_TotFlavScatLoss(iE1,iE2,iCh,iSlot) * Bal_Target(iA,iSlot) * DepB ) &
                                      + ( -( Bal_TotFlavScatGain(iE1,iE2,iCh,iSlot) * TB * Bal_FlavDep(iA,iSlot) ) &
                                        - ( Bal_TotFlavScatLoss(iE1,iE2,iCh,iSlot) * VB * Bal_FlavDep(iA,iSlot) ) ) ) &
                                      + ( -( Bal_TotFlavScatGain(iE1,iE2,iCh,iSlot) * Bal_FlavDep(iA,iSlot) * DepB ) &
                                        + Bal_TotFlavScatLoss(iE1,iE2,iCh,iSlot) * Bal_FlavDep(iA,iSlot) * DepB )
              ELSE
                LocalSum = LocalSum + ( Bal_TotFlavScatGain(iE1,iE2,iCh,iSlot) * PopB ) * Bal_FlavVac(iA,iSlot) &
                                    + ( -Bal_TotFlavScatLoss(iE1,iE2,iCh,iSlot) * PopulationValues(iA) ) * VacB
              END IF
            END DO
          END DO
          ExchangeValue = ExchangeValue + ChargeSign * LocalSum
        END DO
      END IF
      IF ( Enabled(iProc_IMD) ) THEN
        DO iCh = 1, 2
          iS1 = iCh
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = 5 - iCh
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalSum   = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = Bal_FlavVac(iB,iSlot)
            TB   = Bal_Target(iB,iSlot)
            VB   = Bal_Vac(iB,iSlot)
            DepB = Bal_FlavDep(iB,iSlot)
            StB  = Bal_InSterbenz(iB,iSlot)
            DO iE1 = 1, nE
              iA = (iS1 - 1) * nE + iE1
              IF ( Bal_InSterbenz(iA,iSlot) .AND. StB ) THEN
                LocalSum = LocalSum + ( ( -( Bal_FlavGain(iE1,iE2,iCh,iFlav_IMD,iSlot) * VB * Bal_FlavDep(iA,iSlot) ) &
                                        - ( Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot) * TB * Bal_FlavDep(iA,iSlot) ) ) &
                                      + ( -( Bal_FlavGain(iE1,iE2,iCh,iFlav_IMD,iSlot) * Bal_Vac(iA,iSlot) * DepB ) &
                                        - ( Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot) * Bal_Target(iA,iSlot) * DepB ) ) ) &
                                      + ( Bal_FlavGain(iE1,iE2,iCh,iFlav_IMD,iSlot) * Bal_FlavDep(iA,iSlot) * DepB &
                                        - Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot) * Bal_FlavDep(iA,iSlot) * DepB )
              ELSE
                LocalSum = LocalSum + ( Bal_FlavGain(iE1,iE2,iCh,iFlav_IMD,iSlot) * Bal_FlavVac(iA,iSlot) ) * VacB &
                                    + ( -Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot) * PopulationValues(iA) ) * PopB
              END IF
            END DO
          END DO
          ExchangeValue = ExchangeValue + ChargeSign * LocalSum
        END DO
      END IF
    ELSE
      DO iFlav = 1, nFlavProcesses
        IF ( .NOT. Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
        IsPair = ( iFlav == iFlav_IMD )
        DO iCh = 1, 2
          iS1 = iCh
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = MERGE( 5 - iCh, iCh + 2, IsPair )
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalSum   = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = Bal_FlavVac(iB,iSlot)
            TB   = Bal_Target(iB,iSlot)
            VB   = Bal_Vac(iB,iSlot)
            DepB = Bal_FlavDep(iB,iSlot)
            StB  = Bal_InSterbenz(iB,iSlot)
            DO iE1 = 1, nE
              iA       = (iS1 - 1) * nE + iE1
              LocalSum = LocalSum + ComputeReactionCurrent &
                ( IsPair, Bal_InSterbenz(iA,iSlot) .AND. StB, &
                  Bal_FlavGain(iE1,iE2,iCh,iFlav,iSlot), Bal_FlavLoss(iE1,iE2,iCh,iFlav,iSlot), &
                  Bal_Target(iA,iSlot), TB, Bal_Vac(iA,iSlot), VB, &
                  PopulationValues(iA), PopB, Bal_FlavVac(iA,iSlot), VacB, Bal_FlavDep(iA,iSlot), DepB )
            END DO
          END DO
          ExchangeValue = ExchangeValue + ChargeSign * LocalSum
        END DO
      END DO
    END IF
  END SUBROUTINE EvaluateFlavorCurrent


  SUBROUTINE EvaluateFlavorFinitePolynomial &
    ( iSlot, iGrp, nEnergy, Enabled, SpeciesGroup, HasCombined, HasAnyFlavScat, &
      PopulationValues, PopulationChanges, LinearCurrent, QuadraticCurrent )
    ! Exact finite linear and quadratic coefficients of shared flavor current on [0,1].
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot, iGrp, nEnergy, SpeciesGroup(nMaxSpecies)
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses), HasCombined, HasAnyFlavScat
    REAL(DP), INTENT(in)  :: PopulationValues(:), PopulationChanges(:)
    REAL(DP), INTENT(out) :: LinearCurrent, QuadraticCurrent

    INTEGER  :: nE, iFlav, iCh, iS1, iS2, iE1, iE2, iA, iB
    LOGICAL  :: IsPair
    REAL(DP) :: Gain, Loss, PopA, PopB, VacA, VacB, ChgA, ChgB, LocalLin, LocalQuad, ChargeSign

    LinearCurrent    = Zero
    QuadraticCurrent = Zero
    nE               = nEnergy
    IF ( HasCombined ) THEN
      IF ( HasAnyFlavScat ) THEN
        DO iCh = 1, 2
          iS1 = iCh
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = iCh + 2
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalLin   = Zero
          LocalQuad  = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = One - PopB
            ChgB = PopulationChanges(iB)
            DO iE1 = 1, nE
              iA        = (iS1 - 1) * nE + iE1
              PopA      = PopulationValues(iA)
              VacA      = One - PopA
              ChgA      = PopulationChanges(iA)
              Gain      = Bal_TotFlavScatGain(iE1,iE2,iCh,iSlot)
              Loss      = Bal_TotFlavScatLoss(iE1,iE2,iCh,iSlot)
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
        DO iCh = 1, 2
          iS1 = iCh
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = 5 - iCh
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalLin   = Zero
          LocalQuad  = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = One - PopB
            ChgB = PopulationChanges(iB)
            DO iE1 = 1, nE
              iA        = (iS1 - 1) * nE + iE1
              PopA      = PopulationValues(iA)
              VacA      = One - PopA
              ChgA      = PopulationChanges(iA)
              Gain      = Bal_FlavGain(iE1,iE2,iCh,iFlav_IMD,iSlot)
              Loss      = Bal_FlavLoss(iE1,iE2,iCh,iFlav_IMD,iSlot)
              LocalLin  = LocalLin  + ( -Gain * VacB * ChgA - Loss * PopB * ChgA ) &
                                    + ( -Gain * VacA * ChgB - Loss * PopA * ChgB )
              LocalQuad = LocalQuad + ( Gain - Loss ) * ChgA * ChgB
            END DO
          END DO
          LinearCurrent    = LinearCurrent    + ChargeSign * LocalLin
          QuadraticCurrent = QuadraticCurrent + ChargeSign * LocalQuad
        END DO
      END IF
    ELSE
      DO iFlav = 1, nFlavProcesses
        IF ( .NOT. Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
        IsPair = ( iFlav == iFlav_IMD )
        DO iCh = 1, 2
          iS1 = iCh
          IF ( SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = MERGE( 5 - iCh, iCh + 2, IsPair )
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalLin   = Zero
          LocalQuad  = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = One - PopB
            ChgB = PopulationChanges(iB)
            IF ( IsPair ) THEN
              DO iE1 = 1, nE
                iA        = (iS1 - 1) * nE + iE1
                PopA      = PopulationValues(iA)
                VacA      = One - PopA
                ChgA      = PopulationChanges(iA)
                Gain      = Bal_FlavGain(iE1,iE2,iCh,iFlav,iSlot)
                Loss      = Bal_FlavLoss(iE1,iE2,iCh,iFlav,iSlot)
                LocalLin  = LocalLin  + ( -Gain * VacB * ChgA - Loss * PopB * ChgA ) &
                                      + ( -Gain * VacA * ChgB - Loss * PopA * ChgB )
                LocalQuad = LocalQuad + ( Gain - Loss ) * ChgA * ChgB
              END DO
            ELSE
              DO iE1 = 1, nE
                iA        = (iS1 - 1) * nE + iE1
                PopA      = PopulationValues(iA)
                VacA      = One - PopA
                ChgA      = PopulationChanges(iA)
                Gain      = Bal_FlavGain(iE1,iE2,iCh,iFlav,iSlot)
                Loss      = Bal_FlavLoss(iE1,iE2,iCh,iFlav,iSlot)
                LocalLin  = LocalLin  + ( -Gain * PopB * ChgA - Loss * VacB * ChgA ) &
                                      + (  Gain * VacA * ChgB + Loss * PopA * ChgB )
                LocalQuad = LocalQuad + ( Loss - Gain ) * ChgA * ChgB
              END DO
            END IF
          END DO
          LinearCurrent    = LinearCurrent    + ChargeSign * LocalLin
          QuadraticCurrent = QuadraticCurrent + ChargeSign * LocalQuad
        END DO
      END DO
    END IF
  END SUBROUTINE EvaluateFlavorFinitePolynomial


  LOGICAL FUNCTION AndersonConservationPasses( nEnergy, nSpecies, NumberWeights, StateVec, AnchorResidual, AnchorTest )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: nEnergy, nSpecies, AnchorTest(3)
    REAL(DP), INTENT(in) :: NumberWeights(:), StateVec(:), AnchorResidual(3)

    INTEGER  :: iF, TestStatus, Error
    REAL(DP) :: LeptonRes(3), LeptonInv(3)

    CALL ComputeLeptonConservation( nEnergy, nSpecies, NumberWeights, StateVec, LeptonRes, LeptonInv )
    AndersonConservationPasses = .FALSE.
    DO iF = 1, nSpecies / 2
      CALL CheckConservation( LeptonRes(iF), LeptonInv(iF), TestStatus, Error )
      IF ( Error /= 0 ) RETURN
      IF ( TestStatus == 1 ) CYCLE
      IF ( AnchorTest(iF) == 1 .OR. ABS( LeptonRes(iF) ) > ABS( AnchorResidual(iF) ) ) RETURN
    END DO
    AndersonConservationPasses = .TRUE.
  END FUNCTION AndersonConservationPasses


  SUBROUTINE RestrictPrimaryCandidate &
    ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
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
    INTEGER,  INTENT(in)    :: iSlot, nEnergy, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, TemperatureGuess
    LOGICAL,  INTENT(in)    :: AllowZeroAcc, UseRawMap
    REAL(DP), INTENT(inout) :: PhysT, PhysYe, PhysYm, PhysV(3), PhysE, MatterTransfer(6), CandLimMoments(7)
    REAL(DP), INTENT(inout) :: SelectedT, WorkSeconds(nWorkTimers)
    LOGICAL,  INTENT(inout) :: HasSelectedT
    INTEGER,  INTENT(inout) :: WorkCounts(nWorkCounts)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: AnchorTest(3), iF, RecIters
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
      CALL ComputeLeptonConservation( nEnergy, nSpecies, Bal_NumW(:,iSlot), &
                                      Bal_AdmissibleState(:,iSlot), AnchorRes, AnchorInv )
      DO iF = 1, nSpecies / 2
        CALL CheckConservation( AnchorRes(iF), AnchorInv(iF), AnchorTest(iF), Error )
        IF ( Error /= 0 ) RETURN
      END DO
    END IF

    DO
      Bal_State(:,iSlot) = Bal_AdmissibleState(:,iSlot) + StepFrac * Bal_CandidateStep(:,iSlot)
      IF ( UseRawMap .AND. StepFrac == One ) Bal_State(:,iSlot) = Bal_MapValue(:,iSlot)
      WorkCounts(iWork_AdmissibilityProbes) = WorkCounts(iWork_AdmissibilityProbes) + 1
      PhysT = TemperatureGuess
      Error = 0

      IF ( AllowZeroAcc ) THEN
        IF ( .NOT. AndersonConservationPasses( nEnergy, nSpecies, Bal_NumW(:,iSlot), &
                                               Bal_State(:,iSlot), AnchorRes, AnchorTest ) ) THEN
          Error = 2
        END IF
      END IF
      IF ( Error == 0 ) THEN
        CALL DecodeConservedState &
          ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
            Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
            PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, RecIters, Error )
        WorkCounts(iWork_RecoverySteps) = WorkCounts(iWork_RecoverySteps) + RecIters
        RecT                            = PhysT
      END IF

      IF ( Error == 0 ) THEN
        IF ( ALL( Bal_State(:,iSlot) == Bal_AdmissibleState(:,iSlot) ) &
             .AND. ANY( Bal_CandidateStep(:,iSlot) /= Zero ) .AND. .NOT. AllowZeroAcc ) THEN
          Error = 2
        ELSE
          Bal_CandidateStep(:,iSlot) = StepFrac * Bal_CandidateStep(:,iSlot)
          IF ( ALL( Bal_State(:,iSlot) == Bal_AdmissibleState(:,iSlot) ) ) Bal_CandidateStep(:,iSlot) = Zero
          SelectedT    = RecT
          PhysT        = RecT
          HasSelectedT = .TRUE.
        END IF
        EXIT
      END IF

      WorkCounts(iWork_AdmissibilityRejections) = WorkCounts(iWork_AdmissibilityRejections) + 1
      NextFrac = Half * StepFrac
      IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. ALL( Bal_State(:,iSlot) == Bal_AdmissibleState(:,iSlot) ) ) THEN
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


  SUBROUTINE BoundAndersonCoefficientFraction( iSlot, StepFraction, Error )
    ! Clamp common Anderson coefficient ray to the native lower flux cone.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot
    REAL(DP), INTENT(out) :: StepFraction
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iBin, iRow0, iC
    REAL(DP) :: NAnchor(4), NStep(4), NEnd(4), ScaleT, FluxNorm, Margin, Outward, Offsets(2), Changes(2)

    StepFraction = One
    Error        = 2
    DO iBin = 1, Bal_nBins
      iRow0   = nNativeMoments * ( iBin - 1 ) + 1
      NAnchor = Bal_IncNative(:,iBin,iSlot) + Bal_AdmissibleState(iRow0:iRow0+3,iSlot)
      NStep   = Bal_CandidateStep(iRow0:iRow0+3,iSlot)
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
    ( iSlot, nEnergy, nSpecies, dt, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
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
    INTEGER,  INTENT(in)    :: iSlot, nEnergy, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: dt, Cap, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(in)    :: SpeciesScale(6), SourceScale(7), ConsInventory(7)
    INTEGER,  INTENT(inout) :: nHistory, WorkCounts(nWorkCounts)
    REAL(DP), INTENT(inout) :: PhysT, PhysYe, PhysYm, PhysV(3), PhysE, MatterTransfer(6), CandLimMoments(7)
    REAL(DP), INTENT(inout) :: SelectedT, WorkSeconds(nWorkTimers)
    LOGICAL,  INTENT(inout) :: HasSelectedT
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: iBin, iS, iField, iCol, iRow, iFirst, iLast, HistSlot
    REAL(DP) :: SpDenom, ImpProdScale, MomScale, MomNorm, CoeffFrac, RowNorm(nMaxStackBins), MapT

    Error = 0
    IF ( nEnergy > nMaxStackBins ) THEN
      Error = 1
      RETURN
    END IF

    IF ( nHistory == Bal_nHist ) THEN
      Bal_HistValue(:,1:Bal_nHist-1,iSlot)  = Bal_HistValue(:,2:Bal_nHist,iSlot)
      Bal_HistChange(:,1:Bal_nHist-1,iSlot) = Bal_HistChange(:,2:Bal_nHist,iSlot)
      nHistory = nHistory - 1
    END IF

    nHistory = nHistory + 1
    HistSlot = nHistory
    Bal_HistValue(:,HistSlot,iSlot)  = Bal_MapValue(:,iSlot)
    Bal_HistChange(:,HistSlot,iSlot) = Bal_MapChange(:,iSlot)
    IF ( HistSlot == 1 ) THEN
      Bal_State(:,iSlot) = Bal_MapValue(:,iSlot)
      RETURN
    END IF

    Bal_RowDenom(:,iSlot) = Zero
    DO iS = 1, nSpecies
      iFirst = ( iS - 1 ) * nEnergy + 1
      iLast  = iS * nEnergy
      RowNorm(1:nEnergy) = SQRT( Bal_NumW(iFirst:iLast,iSlot) ) * dt * Bal_Production(iFirst:iLast,iSlot) &
                           / ( One + dt * Bal_Relaxation(iFirst:iLast,iSlot) )
      CALL VectorNorm2_Kernel( nEnergy, RowNorm(1:nEnergy), 1, ImpProdScale )
      SpDenom = MAX( SpeciesScale(iS), ImpProdScale )
      DO iBin = iFirst, iLast
        Bal_RowDenom((iBin-1)*nNativeMoments+1:iBin*nNativeMoments,iSlot) = SpDenom / SQRT( Bal_NumW(iBin,iSlot) )
      END DO
    END DO

    DO iField = 1, nActiveFamilies
      Bal_RowDenom(Bal_FamOff+iField,iSlot) = MAX( SourceScale(iField), ABS( Bal_State(Bal_FamOff+iField,iSlot) ) )
    END DO

    MomScale = MAXVAL( ConsInventory(5:7) )
    DO iCol = 1, HistSlot
      CALL VectorNorm2_Kernel( 3, Bal_HistValue(Bal_MomOff+1:Bal_nVar,iCol,iSlot), 1, MomNorm )
      MomScale = MAX( MomScale, MomNorm )
      CALL VectorNorm2_Kernel( 3, Bal_HistChange(Bal_MomOff+1:Bal_nVar,iCol,iSlot), 1, MomNorm )
      MomScale = MAX( MomScale, MomNorm )
    END DO
    Bal_RowDenom(Bal_MomOff+1:Bal_nVar,iSlot) = MomScale

    Bal_AndersonF(:,:,iSlot)          = Zero
    Bal_AndersonG(:,:,iSlot)          = Zero
    Bal_AndersonG(:,1:HistSlot,iSlot) = Bal_HistValue(:,1:HistSlot,iSlot)
    DO iRow = 1, Bal_nVar
      IF ( Bal_RowDenom(iRow,iSlot) == Zero ) THEN
        IF ( ANY( Bal_HistChange(iRow,1:HistSlot,iSlot) /= Zero ) ) THEN
          Error = 2
          RETURN
        END IF
        CYCLE
      END IF
      Bal_AndersonF(iRow,1:HistSlot,iSlot) = Bal_HistChange(iRow,1:HistSlot,iSlot) / Bal_RowDenom(iRow,iSlot)
    END DO

    Bal_AndersonFm(:,iSlot) = Bal_AndersonF(:,HistSlot,iSlot)
    Bal_AndersonGm(:,iSlot) = Bal_MapValue(:,iSlot)
    CALL SolveLS_FP_Point &
      ( Bal_nVar, Bal_nHist, HistSlot, Bal_AndersonFm(:,iSlot), Bal_AndersonGm(:,iSlot), &
        Bal_AndersonF(:,:,iSlot), Bal_AndersonG(:,:,iSlot), Bal_AndersonA(:,:,iSlot), &
        Bal_AndersonB(:,iSlot), Bal_AndersonAlpha(:,iSlot), Error )
    IF ( Error /= 0 ) RETURN

    Bal_AdmissibleState(:,iSlot) = Bal_MapValue(:,iSlot)
    Bal_CandidateStep(:,iSlot)   = Zero
    DO iCol = 1, HistSlot - 1
      Bal_CandidateStep(:,iSlot) = Bal_CandidateStep(:,iSlot) &
        + Bal_AndersonAlpha(iCol,iSlot) * ( Bal_HistValue(:,iCol,iSlot) - Bal_MapValue(:,iSlot) )
    END DO

    CALL BoundAndersonCoefficientFraction( iSlot, CoeffFrac, Error )
    IF ( Error /= 0 ) RETURN
    IF ( CoeffFrac == Zero ) THEN
      Bal_State(:,iSlot) = Bal_MapValue(:,iSlot)
      RETURN
    END IF
    Bal_CandidateStep(:,iSlot) = CoeffFrac * Bal_CandidateStep(:,iSlot)
    IF ( ALL( Bal_AdmissibleState(:,iSlot) + Bal_CandidateStep(:,iSlot) == Bal_AdmissibleState(:,iSlot) ) ) THEN
      Bal_State(:,iSlot)         = Bal_MapValue(:,iSlot)
      Bal_CandidateStep(:,iSlot) = Zero
      RETURN
    END IF

    MapT = SelectedT
    CALL RestrictPrimaryCandidate &
      ( iSlot, nEnergy, nSpecies, Cap, D_In, Ye_In, Ym_In, E_In, V_In, &
        Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
        MapT, .TRUE., .FALSE., &
        PhysT, PhysYe, PhysYm, PhysV, PhysE, MatterTransfer, CandLimMoments, &
        SelectedT, HasSelectedT, WorkCounts, WorkSeconds, Error )
  END SUBROUTINE AdvanceConstrainedAnderson

END MODULE TwoMoment_BalancedSolverModule_OrderV
