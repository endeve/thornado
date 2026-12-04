MODULE TwoMoment_BalancedSolverModule_OrderV

  ! Conserved-variable, roundoff-balanced Order-V neutrino-matter collision solver
  ! (authoritative design sec:couplednative, sec:coupledmaterialresponse,
  ! sec:coupledandersonfinitebalance, sec:limitedincoming).
  !
  ! Independent state coordinates:
  !   State(1 : 4*nBins)           = before-limiting native radiation increments (dN_nu, dF_1:3)
  !   State(FamilyOffset+1 : +2)   = matter electron/muon losses (decreases Ye, Ym)
  !   State(MomentumOffset+1 : +3) = matter orthonormal momentum losses (decreases beta)
  !
  ! Reuses original Thornado Anderson radiation C2P (RecoverIncoming_TwoMoment),
  ! Minerbo closure, EOS inversion, SolveLS_FP, VectorNorm2_Kernel, and the
  ! coefficient/source/acceptance owners. Ordinary REAL(DP) arithmetic only;
  ! zero derivatives, zero hidden fallbacks, zero GOTO statements.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two, Four
  USE UnitsModule, ONLY: &
    BoltzmannConstant
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: &
    IEEE_IS_FINITE
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE LinearAlgebraModule, ONLY: &
    VectorNorm2_Kernel, SolveLS_FP_Point
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeMinerboPressure_Scalar, ComputeMinerboPressureIncrement_Real
  USE TwoMoment_UtilitiesModule, ONLY: &
    InitializeIncomingRadiation, FinalizeIncomingRadiation, RecoverIncoming_TwoMoment
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    nC, nMaxStackBins, iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, nPairProcesses, PairProcessIDOf, &
    nFlavProcesses, FlavorProcessIDOf, iFlav_IMD, &
    CollisionStageType, CollisionOptionsType, CollisionStageResultType, &
    CollisionStatusType, CollisionRequestType, CollisionEvaluationType, &
    CollisionStateType, CollisionPointType, CollisionRatesType, &
    IncomingRadiationType, RadiationRecoveryInfoType, CollisionResidualType, &
    CollisionAcceptanceType, CollisionAcceptanceWorkspaceType, CollisionAcceptanceResultType, &
    InitializeCollisionRates, FinalizeCollisionRates, CollisionRatesArenaSize, BindCollisionRates, &
    InitializeCollisionStageResult, ComputeCollisionSources, InSterbenzInterval, &
    ComputeReactionCurrent, AccumulateFamilySource, AccumulateEmissionFamilySource, &
    AccumulateIMDFamilySource, FinalizeFamilySource, &
    InitializeAcceptanceWork, FinalizeAcceptanceWork, &
    InitializeAcceptance_TwoMoment_OrderV, FinalizeAcceptance_TwoMoment_OrderV, &
    CheckAcceptance_TwoMoment_OrderV, CheckConservation
  USE TwoMoment_CollisionCoefficientsModule, ONLY: &
    CollisionRateWorkspaceType, EvaluateCoefficients

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: BalancedSolverWorkspaceType
  PUBLIC :: InitializeBalancedSolver, FinalizeBalancedSolver
  PUBLIC :: BalancedSolverArenaSizes, BindBalancedSolverWorkspace
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced
  PUBLIC :: ComputeCappedRadiationLoss
  PUBLIC :: CorrectSpeciesNumberMoments, CorrectSharedLeptonExchange

  INTEGER, PARAMETER :: nNativeMoments = 4, nVectorComponents = 3
  INTEGER, PARAMETER :: nActiveFamilies = 2, nTotalFamilies = 3, nMaxSpecies = 6

  TYPE :: BalancedSolverWorkspaceType
    LOGICAL :: OwnsStorage = .FALSE.
    LOGICAL :: Ready = .FALSE., InitialEvaluation = .TRUE., HasSelectedTemperature = .FALSE.
    INTEGER :: nEnergy = 0, nSpecies = 0, nBins = 0, nVariables = 0
    INTEGER :: HistoryCapacity = 0, nHistory = 0, FamilyOffset = 0, MomentumOffset = 0
    INTEGER :: LastRecoverySteps = 0, nGroups = 0
    INTEGER :: SpeciesGroup(nMaxSpecies) = 0, GroupSpeciesCount(nMaxSpecies) = 0
    INTEGER :: GroupSpecies(nMaxSpecies,nMaxSpecies) = 0
    LOGICAL :: GroupHasPair(nMaxSpecies) = .FALSE., GroupHasFlavor(nMaxSpecies) = .FALSE.

    TYPE(IncomingRadiationType)            :: Incoming
    TYPE(CollisionOptionsType)             :: Options
    TYPE(CollisionEvaluationType)          :: Evaluation
    TYPE(CollisionStateType)               :: PhysicalState
    TYPE(CollisionResidualType)            :: Residual
    TYPE(CollisionAcceptanceType)          :: Acceptance
    TYPE(CollisionAcceptanceWorkspaceType) :: AcceptanceWork
    TYPE(CollisionAcceptanceResultType)    :: Metrics

    ! Conserved Anderson state, history, and SolveLS_FP_Point scratch
    REAL(DP), POINTER, CONTIGUOUS :: State(:) => NULL(), MapValue(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: MapChange(:) => NULL(), RowDenominator(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: HistoryValue(:,:) => NULL(), HistoryChange(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: AdmissibleState(:) => NULL(), CandidateStep(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: AndersonF(:,:) => NULL(), AndersonG(:,:) => NULL(), AndersonA(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: AndersonFm(:) => NULL(), AndersonGm(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: AndersonB(:) => NULL(), AndersonAlpha(:) => NULL()

    ! Spectral radiation/closure/map scratch (allocated once; zero per-call heap malloc)
    REAL(DP), POINTER, CONTIGUOUS :: NativeChange(:,:) => NULL(), FluxChange(:,:) => NULL(), Source(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: PrimitiveBefore(:,:) => NULL(), PrimitiveAfter(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Proposal(:,:) => NULL(), ProposalChange(:,:) => NULL(), ProposalNative(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: PrimitiveStep(:,:) => NULL(), NativeStep(:,:) => NULL(), NativeDensityFactor(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: ProposalDeparture(:) => NULL(), NumberFactor(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: PopulationCorrection(:) => NULL(), FluxRatio(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: PressureReference(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: PressureChange(:,:,:) => NULL(), PressureBefore(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: RecoveredNativeChange(:,:) => NULL(), CandidateLimitingNative(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Production(:) => NULL(), Relaxation(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: AngularDamping(:) => NULL(), Damping(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: SpectralSourceByProcess(:,:,:) => NULL()

    ! Number-moment and piecewise-affine lepton-exchange scratch
    INTEGER,  POINTER, CONTIGUOUS :: FamilyBin(:,:) => NULL(), BreakpointBin(:,:) => NULL()
    LOGICAL,  POINTER, CONTIGUOUS :: BreakpointAtCap(:,:) => NULL(), InSterbenz(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: ChargeSign(:) => NULL(), BinDirection(:) => NULL(), BinNumberWeight(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: CappedPopulation(:) => NULL(), CappedDeparture(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Direction(:) => NULL(), DensityBefore(:) => NULL(), DensityChange(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: PopulationReference(:) => NULL(), PopulationNext(:) => NULL(), PopulationDelta(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: FlavorDep(:) => NULL(), FlavorVac(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: TargetCoefficients(:,:) => NULL(), CoefficientCorrections(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Breakpoint(:,:) => NULL(), ChargeValue(:,:) => NULL(), ChargeSlope(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: FlavorBreaks(:) => NULL()

    REAL(DP) :: SelectedTemperature = Zero, CandidateLimitingMoments(7) = Zero
    REAL(DP) :: SourceByProcess(7,nC) = Zero, MuonDestruction(2) = Zero
    REAL(DP) :: FamilySource(3) = Zero, NativeSource(7) = Zero
    REAL(DP) :: SourceInventory(7) = Zero, InitialRadiationNorm(6) = Zero
  END TYPE BalancedSolverWorkspaceType

CONTAINS


  SUBROUTINE InitializeBalancedSolver( Stage, HistoryLength, Work, Status )
    ! Allocate solver, acceptance, lepton-exchange, and SolveLS_FP scratch once per
    ! mask/extent configuration and build the species reaction-group connectivity.
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    INTEGER,                           INTENT(in)    :: HistoryLength
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    TYPE(CollisionStatusType),         INTENT(out)   :: Status

    INTEGER  :: nE, nS, nBins, nVar, nCol, MaxFamBins, iStat, Error
    INTEGER  :: iBin, iS, iF, gA, gB, gKeep, gDrop, iGrp, GroupMap(nMaxSpecies)
    LOGICAL  :: SpActive(nMaxSpecies), HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor

    CALL FinalizeBalancedSolver( Work )
    Status           = CollisionStatusType()
    Status%Operation = 'balanced solver initialization'
    Status%Reason    = 'Invalid energy, species, or history extent.'

    nE    = Stage%nEnergy
    nS    = Stage%nSpecies
    nBins = nE * nS
    IF ( nE < 1 .OR. HistoryLength < 1 .OR. ( nS /= 2 .AND. nS /= 6 ) ) RETURN

    nVar       = nNativeMoments * nBins + nActiveFamilies + nVectorComponents
    nCol       = MAX( 1, HistoryLength - 1 )
    MaxFamBins = 2 * nE

    ALLOCATE( &
      Work%State(nVar), Work%MapValue(nVar), Work%MapChange(nVar), Work%RowDenominator(nVar), &
      Work%HistoryValue(nVar,HistoryLength), Work%HistoryChange(nVar,HistoryLength), &
      Work%AdmissibleState(nVar), Work%CandidateStep(nVar), &
      Work%AndersonF(nVar,HistoryLength), Work%AndersonG(nVar,HistoryLength), &
      Work%AndersonA(nVar,nCol), Work%AndersonFm(nVar), Work%AndersonGm(nVar), &
      Work%AndersonB(nVar), Work%AndersonAlpha(HistoryLength), &
      Work%NativeChange(4,nBins), Work%FluxChange(3,nBins), Work%Source(4,nBins), &
      Work%PhysicalState%Change(4,nBins), Work%PrimitiveBefore(4,nBins), Work%PrimitiveAfter(4,nBins), &
      Work%Proposal(4,nBins), Work%ProposalChange(4,nBins), Work%ProposalNative(4,nBins), &
      Work%PrimitiveStep(4,nBins), Work%NativeStep(4,nBins), Work%NativeDensityFactor(4,nBins), &
      Work%ProposalDeparture(nBins), Work%NumberFactor(nBins), Work%PopulationCorrection(nBins), &
      Work%FluxRatio(3,nBins), Work%PressureReference(3,3,nBins), Work%PressureChange(3,3,nBins), &
      Work%PressureBefore(3,3,nBins), Work%RecoveredNativeChange(4,nBins), Work%CandidateLimitingNative(4,nBins), &
      Work%Production(nBins), Work%Relaxation(nBins), Work%AngularDamping(nBins), &
      Work%Damping(4,nBins), Work%Residual%Radiation(4,nBins), &
      Work%FamilyBin(MaxFamBins,nTotalFamilies), Work%BreakpointBin(2*MaxFamBins+1,nTotalFamilies), &
      Work%BreakpointAtCap(2*MaxFamBins+1,nTotalFamilies), Work%InSterbenz(nBins), &
      Work%ChargeSign(nBins), Work%BinDirection(nBins), Work%BinNumberWeight(nBins), &
      Work%CappedPopulation(nBins), Work%CappedDeparture(nBins), &
      Work%Direction(nBins), Work%DensityBefore(nBins), Work%DensityChange(nBins), &
      Work%PopulationReference(nBins), Work%PopulationNext(nBins), Work%PopulationDelta(nBins), &
      Work%FlavorDep(nBins), Work%FlavorVac(nBins), &
      Work%TargetCoefficients(3,nBins), Work%CoefficientCorrections(3,nBins), &
      Work%Breakpoint(2*MaxFamBins+1,nTotalFamilies), Work%ChargeValue(2*MaxFamBins+1,nTotalFamilies), &
      Work%ChargeSlope(2*MaxFamBins+2,nTotalFamilies), &
      Work%FlavorBreaks(2*(2*MaxFamBins+1)+2), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Status%Code   = 5
      Status%Reason = 'Could not allocate balanced solver workspace arrays.'
      RETURN
    END IF

    ASSOCIATE ( Point => Work%Evaluation%Point )
      Point%BoundMuonCoefficients = Stage%BoundMuonCoefficients
      ALLOCATE( Point%Occupations(nBins), Point%ActualVacancies(nBins), &
                Point%TargetValues(nBins), Point%Vacancies(nBins), Point%Departures(nBins), &
                Point%Flux(3,nBins), Point%OccupationChanges(nBins), Point%FluxChanges(3,nBins), &
                Work%Evaluation%StructuralTargetZero(nBins), STAT=iStat )
    END ASSOCIATE
    IF ( iStat /= 0 ) THEN
      Status%Code   = 5
      Status%Reason = 'Could not allocate physical collision point arrays.'
      RETURN
    END IF
    Work%Evaluation%StructuralTargetZero = .FALSE.

    CALL InitializeCollisionRates( nE, nS, Work%Evaluation%Rates, Error, &
                                   AllocateDiagnostics_Option=Stage%CollectProcessSources )
    IF ( Error /= 0 ) THEN
      Status%Code   = Error
      Status%Reason = 'Could not allocate structured collision rate arrays.'
      RETURN
    END IF

    IF ( Stage%CollectProcessSources ) THEN
      ALLOCATE( Work%SpectralSourceByProcess(4,nBins,nC), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        Status%Code   = 5
        Status%Reason = 'Could not allocate process-source diagnostics.'
        RETURN
      END IF
    END IF
    IF ( Stage%BoundMuonCoefficients ) THEN
      ALLOCATE( Work%Evaluation%Point%LogFermiDirac(nBins), &
                Work%Evaluation%Point%LogFermiDiracVacancy(nBins), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        Status%Code   = 5
        Status%Reason = 'Could not allocate bounded muon normalization arrays.'
        RETURN
      END IF
    END IF

    CALL InitializeAcceptanceWork( nE, nS, Work%AcceptanceWork, Error )
    IF ( Error /= 0 ) THEN
      Status%Code   = Error
      Status%Reason = 'Acceptance scratch initialization failed.'
      RETURN
    END IF

    ! Pre-allocate per-point incoming-radiation and acceptance storage once here
    ! so SolveNeutrinoMatterCoupling_Balanced executes zero dynamic allocations.
    ALLOCATE( Work%Incoming%Native(4,nBins), Work%Incoming%Primitive(4,nBins), &
              Work%Incoming%Recovery(nBins), Work%Incoming%NativeDefect(4,nBins), &
              Work%Incoming%ExchangeDefect(4,nBins), Work%Incoming%LimitingNativeIncrement(4,nBins), &
              Work%Acceptance%InitialRadiationNorm(nS), Work%Acceptance%NumberWeights(nBins), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Status%Code   = 5
      Status%Reason = 'Could not allocate incoming/acceptance workspace arrays.'
      RETURN
    END IF

    Work%OwnsStorage                 = .TRUE.
    Work%Incoming%OwnsStorage        = .TRUE.
    Work%Acceptance%OwnsStorage      = .TRUE.
    Work%Evaluation%Point%OwnsStorage = .TRUE.

    CALL ConfigureReactionGroups( Stage, HistoryLength, Work )

    Work%Ready    = .TRUE.
    Status%Code   = 0
    Status%Reason = ''
  END SUBROUTINE InitializeBalancedSolver


  SUBROUTINE ConfigureReactionGroups( Stage, HistoryLength, Work )
    ! Populate ChargeSign and reaction-group connectivity for one point workspace.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    INTEGER,                           INTENT(in)    :: HistoryLength
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work

    INTEGER :: nE, nS, nBins, nVar, iBin, iS, iF, gA, gB, gKeep, gDrop, iGrp, GroupMap(nMaxSpecies)
    LOGICAL :: SpActive(nMaxSpecies), HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor

    nE    = Stage%nEnergy
    nS    = Stage%nSpecies
    nBins = nE * nS
    nVar  = nNativeMoments * nBins + nActiveFamilies + nVectorComponents

    DO iBin = 1, nBins
      iS = ( iBin - 1 ) / nE + 1
      Work%ChargeSign(iBin) = MERGE( One, -One, MOD( iS, 2 ) == 1 )
    END DO

    HasScat    = ( Stage%Enabled(iProc_NNS) .OR. Stage%Enabled(iProc_NES) &
                   .OR. Stage%Enabled(iProc_NMS) ) .AND. ( nE > 1 )
    HasPair    = ANY( Stage%Enabled(iProc_Pair:iProc_Brem) )
    HasLFE_LFC = Stage%Enabled(iProc_LFE) .OR. Stage%Enabled(iProc_LFC)
    HasIMD     = Stage%Enabled(iProc_IMD)
    HasFlavor  = HasLFE_LFC .OR. HasIMD

    SpActive = .FALSE.
    DO iS = 1, nS
      Work%SpeciesGroup(iS) = iS
      IF ( HasScat .OR. HasPair ) SpActive(iS) = .TRUE.
    END DO
    IF ( HasPair ) THEN
      DO iF = 1, nS / 2
        gA = Work%SpeciesGroup(2*iF - 1)
        gB = Work%SpeciesGroup(2*iF)
        IF ( gA /= gB ) THEN
          gKeep = MIN( gA, gB )
          gDrop = MAX( gA, gB )
          WHERE ( Work%SpeciesGroup(1:nS) == gDrop ) Work%SpeciesGroup(1:nS) = gKeep
        END IF
      END DO
    END IF
    IF ( HasLFE_LFC .AND. nS >= 4 ) THEN
      SpActive(1:4) = .TRUE.
      DO iS = 1, 2
        gA = Work%SpeciesGroup(iS)
        gB = Work%SpeciesGroup(iS + 2)
        IF ( gA /= gB ) THEN
          gKeep = MIN( gA, gB )
          gDrop = MAX( gA, gB )
          WHERE ( Work%SpeciesGroup(1:nS) == gDrop ) Work%SpeciesGroup(1:nS) = gKeep
        END IF
      END DO
    END IF
    IF ( HasIMD .AND. nS >= 4 ) THEN
      SpActive(1:4) = .TRUE.
      DO iS = 1, 2
        gA = Work%SpeciesGroup(iS)
        gB = Work%SpeciesGroup(5 - iS)
        IF ( gA /= gB ) THEN
          gKeep = MIN( gA, gB )
          gDrop = MAX( gA, gB )
          WHERE ( Work%SpeciesGroup(1:nS) == gDrop ) Work%SpeciesGroup(1:nS) = gKeep
        END IF
      END DO
    END IF

    GroupMap = 0
    Work%nGroups = 0
    Work%GroupSpeciesCount = 0
    Work%GroupSpecies = 0
    Work%GroupHasPair = .FALSE.
    Work%GroupHasFlavor = .FALSE.
    DO iS = 1, nS
      IF ( .NOT. SpActive(iS) ) THEN
        Work%SpeciesGroup(iS) = 0
        CYCLE
      END IF
      gA = Work%SpeciesGroup(iS)
      IF ( GroupMap(gA) == 0 ) THEN
        Work%nGroups = Work%nGroups + 1
        GroupMap(gA) = Work%nGroups
      END IF
      iGrp = GroupMap(gA)
      Work%SpeciesGroup(iS) = iGrp
      Work%GroupSpeciesCount(iGrp) = Work%GroupSpeciesCount(iGrp) + 1
      Work%GroupSpecies(Work%GroupSpeciesCount(iGrp), iGrp) = iS
      IF ( HasPair ) Work%GroupHasPair(iGrp) = .TRUE.
      IF ( iS <= 4 .AND. HasFlavor ) Work%GroupHasFlavor(iGrp) = .TRUE.
      IF ( iS <= 4 .AND. HasIMD )    Work%GroupHasPair(iGrp)   = .TRUE.
    END DO

    Work%nEnergy         = nE
    Work%nSpecies        = nS
    Work%nBins           = nBins
    Work%nVariables      = nVar
    Work%FamilyOffset    = nNativeMoments * nBins
    Work%MomentumOffset  = Work%FamilyOffset + nActiveFamilies
    Work%HistoryCapacity = HistoryLength
  END SUBROUTINE ConfigureReactionGroups


  PURE SUBROUTINE BalancedSolverArenaSizes &
    ( nE, nS, HistoryLength, CollectProcessSources, BoundMuon, nReal, nInt, nLog )
    INTEGER, INTENT(in)  :: nE, nS, HistoryLength
    LOGICAL, INTENT(in)  :: CollectProcessSources, BoundMuon
    INTEGER, INTENT(out) :: nReal, nInt, nLog

    INTEGER :: nBins, nVar, nCol, MaxFamBins, nBreak

    nBins      = nE * nS
    nVar       = nNativeMoments * nBins + nActiveFamilies + nVectorComponents
    nCol       = MAX( 1, HistoryLength - 1 )
    MaxFamBins = 2 * nE
    nBreak     = 2 * MaxFamBins + 1

    nInt = MaxFamBins * nTotalFamilies + nBreak * nTotalFamilies
    nLog = nBreak * nTotalFamilies + 2 * nBins

    nReal = ( 9 + 4 * HistoryLength + nCol ) * nVar + HistoryLength &
          + 151 * nBins + 2 * nE + nS &
          + ( 3 * nBreak + 1 ) * nTotalFamilies + ( 2 * nBreak + 2 ) &
          + CollisionRatesArenaSize( nE, nS, CollectProcessSources )
    IF ( CollectProcessSources ) nReal = nReal + 4 * nBins * nC
    IF ( BoundMuon )             nReal = nReal + 2 * nBins
  END SUBROUTINE BalancedSolverArenaSizes


  SUBROUTINE BindReal1D( Arena, Pos, nLen, Ptr )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(inout), TARGET :: Arena(:)
    INTEGER,  INTENT(inout) :: Pos
    INTEGER,  INTENT(in)    :: nLen
    REAL(DP), POINTER, CONTIGUOUS, INTENT(out) :: Ptr(:)
    Ptr(1:nLen) => Arena(Pos : Pos + nLen - 1)
    Pos = Pos + nLen
  END SUBROUTINE BindReal1D


  SUBROUTINE BindReal2D( Arena, Pos, n1, n2, Ptr )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(inout), TARGET :: Arena(:)
    INTEGER,  INTENT(inout) :: Pos
    INTEGER,  INTENT(in)    :: n1, n2
    REAL(DP), POINTER, CONTIGUOUS, INTENT(out) :: Ptr(:,:)
    INTEGER :: nSz
    nSz = n1 * n2
    Ptr(1:n1,1:n2) => Arena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
  END SUBROUTINE BindReal2D


  SUBROUTINE BindReal3D( Arena, Pos, n1, n2, n3, Ptr )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(inout), TARGET :: Arena(:)
    INTEGER,  INTENT(inout) :: Pos
    INTEGER,  INTENT(in)    :: n1, n2, n3
    REAL(DP), POINTER, CONTIGUOUS, INTENT(out) :: Ptr(:,:,:)
    INTEGER :: nSz
    nSz = n1 * n2 * n3
    Ptr(1:n1,1:n2,1:n3) => Arena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
  END SUBROUTINE BindReal3D


  SUBROUTINE BindBalancedSolverWorkspace &
    ( Stage, HistoryLength, RealArena, RealPos, IntArena, IntPos, LogArena, LogPos, RecoveryBuf, Work )
    ! Bind all array pointers of BalancedSolverWorkspaceType into caller-owned flat
    ! arenas on GPU/CPU (zero dynamic allocations; OwnsStorage = .FALSE.).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    INTEGER,                           INTENT(in)    :: HistoryLength
    REAL(DP),                          INTENT(inout), TARGET :: RealArena(:)
    INTEGER,                           INTENT(inout) :: RealPos
    INTEGER,                           INTENT(inout), TARGET :: IntArena(:)
    INTEGER,                           INTENT(inout) :: IntPos
    LOGICAL,                           INTENT(inout), TARGET :: LogArena(:)
    INTEGER,                           INTENT(inout) :: LogPos
    TYPE(RadiationRecoveryInfoType),   INTENT(inout), TARGET :: RecoveryBuf(:)
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work

    INTEGER :: nE, nS, nBins, nVar, nCol, MaxFamBins, nBreak, nSz

    nE         = Stage%nEnergy
    nS         = Stage%nSpecies
    nBins      = nE * nS
    nVar       = nNativeMoments * nBins + nActiveFamilies + nVectorComponents
    nCol       = MAX( 1, HistoryLength - 1 )
    MaxFamBins = 2 * nE
    nBreak     = 2 * MaxFamBins + 1

    Work%OwnsStorage                  = .FALSE.
    Work%Incoming%OwnsStorage         = .FALSE.
    Work%Acceptance%OwnsStorage       = .FALSE.
    Work%AcceptanceWork%OwnsStorage   = .FALSE.
    Work%Evaluation%Point%OwnsStorage = .FALSE.
    Work%Evaluation%Point%BoundMuonCoefficients = Stage%BoundMuonCoefficients
    NULLIFY( Work%SpectralSourceByProcess, Work%Evaluation%Point%LogFermiDirac, &
             Work%Evaluation%Point%LogFermiDiracVacancy )

    CALL BindReal1D( RealArena, RealPos, nVar, Work%State )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%MapValue )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%MapChange )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%RowDenominator )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%AdmissibleState )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%CandidateStep )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%AndersonFm )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%AndersonGm )
    CALL BindReal1D( RealArena, RealPos, nVar, Work%AndersonB )
    CALL BindReal2D( RealArena, RealPos, nVar, HistoryLength, Work%HistoryValue )
    CALL BindReal2D( RealArena, RealPos, nVar, HistoryLength, Work%HistoryChange )
    CALL BindReal2D( RealArena, RealPos, nVar, HistoryLength, Work%AndersonF )
    CALL BindReal2D( RealArena, RealPos, nVar, HistoryLength, Work%AndersonG )
    CALL BindReal2D( RealArena, RealPos, nVar, nCol,          Work%AndersonA )
    CALL BindReal1D( RealArena, RealPos, HistoryLength,       Work%AndersonAlpha )

    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%NativeChange )
    CALL BindReal2D( RealArena, RealPos, 3, nBins, Work%FluxChange )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Source )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%PhysicalState%Change )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%PrimitiveBefore )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%PrimitiveAfter )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Proposal )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%ProposalChange )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%ProposalNative )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%PrimitiveStep )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%NativeStep )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%NativeDensityFactor )
    CALL BindReal2D( RealArena, RealPos, 3, nBins, Work%FluxRatio )
    CALL BindReal3D( RealArena, RealPos, 3, 3, nBins, Work%PressureReference )
    CALL BindReal3D( RealArena, RealPos, 3, 3, nBins, Work%PressureChange )
    CALL BindReal3D( RealArena, RealPos, 3, 3, nBins, Work%PressureBefore )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%RecoveredNativeChange )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%CandidateLimitingNative )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Damping )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Residual%Radiation )

    CALL BindReal1D( RealArena, RealPos, nBins, Work%ProposalDeparture )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%NumberFactor )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%PopulationCorrection )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Production )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Relaxation )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%AngularDamping )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%ChargeSign )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%BinDirection )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%BinNumberWeight )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%CappedPopulation )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%CappedDeparture )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Direction )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%DensityBefore )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%DensityChange )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%PopulationReference )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%PopulationNext )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%PopulationDelta )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%FlavorDep )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%FlavorVac )
    CALL BindReal2D( RealArena, RealPos, 3, nBins, Work%TargetCoefficients )
    CALL BindReal2D( RealArena, RealPos, 3, nBins, Work%CoefficientCorrections )

    CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%Occupations )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%ActualVacancies )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%TargetValues )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%Vacancies )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%Departures )
    CALL BindReal2D( RealArena, RealPos, 3, nBins, Work%Evaluation%Point%Flux )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%OccupationChanges )
    CALL BindReal2D( RealArena, RealPos, 3, nBins, Work%Evaluation%Point%FluxChanges )

    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Incoming%Native )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Incoming%Primitive )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Incoming%NativeDefect )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Incoming%ExchangeDefect )
    CALL BindReal2D( RealArena, RealPos, 4, nBins, Work%Incoming%LimitingNativeIncrement )
    Work%Incoming%Recovery(1:nBins) => RecoveryBuf(1:nBins)

    CALL BindReal1D( RealArena, RealPos, nS,    Work%Acceptance%InitialRadiationNorm )
    CALL BindReal1D( RealArena, RealPos, nBins, Work%Acceptance%NumberWeights )
    CALL BindReal1D( RealArena, RealPos, nE,    Work%AcceptanceWork%Weighted )
    CALL BindReal1D( RealArena, RealPos, nE,    Work%AcceptanceWork%UnitValues )
    Work%AcceptanceWork%UnitValues(:) = One

    CALL BindReal2D( RealArena, RealPos, nBreak,     nTotalFamilies, Work%Breakpoint )
    CALL BindReal2D( RealArena, RealPos, nBreak,     nTotalFamilies, Work%ChargeValue )
    CALL BindReal2D( RealArena, RealPos, nBreak + 1, nTotalFamilies, Work%ChargeSlope )
    CALL BindReal1D( RealArena, RealPos, 2 * nBreak + 2,             Work%FlavorBreaks )

    CALL BindCollisionRates( nE, nS, Stage%CollectProcessSources, RealArena, RealPos, Work%Evaluation%Rates )

    IF ( Stage%CollectProcessSources ) THEN
      CALL BindReal3D( RealArena, RealPos, 4, nBins, nC, Work%SpectralSourceByProcess )
    END IF
    IF ( Stage%BoundMuonCoefficients ) THEN
      CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%LogFermiDirac )
      CALL BindReal1D( RealArena, RealPos, nBins, Work%Evaluation%Point%LogFermiDiracVacancy )
    END IF

    nSz = MaxFamBins * nTotalFamilies
    Work%FamilyBin(1:MaxFamBins,1:nTotalFamilies) => IntArena(IntPos : IntPos + nSz - 1)
    IntPos = IntPos + nSz
    nSz = nBreak * nTotalFamilies
    Work%BreakpointBin(1:nBreak,1:nTotalFamilies) => IntArena(IntPos : IntPos + nSz - 1)
    IntPos = IntPos + nSz

    Work%BreakpointAtCap(1:nBreak,1:nTotalFamilies) => LogArena(LogPos : LogPos + nSz - 1)
    LogPos = LogPos + nSz
    Work%InSterbenz(1:nBins) => LogArena(LogPos : LogPos + nBins - 1)
    LogPos = LogPos + nBins
    Work%Evaluation%StructuralTargetZero(1:nBins) => LogArena(LogPos : LogPos + nBins - 1)
    LogPos = LogPos + nBins
    Work%Evaluation%StructuralTargetZero(:) = .FALSE.

    CALL ConfigureReactionGroups( Stage, HistoryLength, Work )
    Work%Ready = .TRUE.
  END SUBROUTINE BindBalancedSolverWorkspace


  SUBROUTINE FinalizeBalancedSolver( Work )
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work

    CALL FinalizeIncomingRadiation( Work%Incoming )
    CALL FinalizeCollisionRates( Work%Evaluation%Rates )
    CALL FinalizeAcceptanceWork( Work%AcceptanceWork )
    CALL FinalizeAcceptance_TwoMoment_OrderV( Work%Acceptance )

    IF ( Work%OwnsStorage ) THEN
      IF ( ASSOCIATED( Work%State ) )                   DEALLOCATE( Work%State )
      IF ( ASSOCIATED( Work%MapValue ) )                DEALLOCATE( Work%MapValue )
      IF ( ASSOCIATED( Work%MapChange ) )               DEALLOCATE( Work%MapChange )
      IF ( ASSOCIATED( Work%RowDenominator ) )          DEALLOCATE( Work%RowDenominator )
      IF ( ASSOCIATED( Work%HistoryValue ) )            DEALLOCATE( Work%HistoryValue )
      IF ( ASSOCIATED( Work%HistoryChange ) )           DEALLOCATE( Work%HistoryChange )
      IF ( ASSOCIATED( Work%AdmissibleState ) )         DEALLOCATE( Work%AdmissibleState )
      IF ( ASSOCIATED( Work%CandidateStep ) )           DEALLOCATE( Work%CandidateStep )
      IF ( ASSOCIATED( Work%AndersonF ) )               DEALLOCATE( Work%AndersonF )
      IF ( ASSOCIATED( Work%AndersonG ) )               DEALLOCATE( Work%AndersonG )
      IF ( ASSOCIATED( Work%AndersonA ) )               DEALLOCATE( Work%AndersonA )
      IF ( ASSOCIATED( Work%AndersonFm ) )              DEALLOCATE( Work%AndersonFm )
      IF ( ASSOCIATED( Work%AndersonGm ) )              DEALLOCATE( Work%AndersonGm )
      IF ( ASSOCIATED( Work%AndersonB ) )               DEALLOCATE( Work%AndersonB )
      IF ( ASSOCIATED( Work%AndersonAlpha ) )           DEALLOCATE( Work%AndersonAlpha )
      IF ( ASSOCIATED( Work%NativeChange ) )            DEALLOCATE( Work%NativeChange )
      IF ( ASSOCIATED( Work%FluxChange ) )              DEALLOCATE( Work%FluxChange )
      IF ( ASSOCIATED( Work%Source ) )                  DEALLOCATE( Work%Source )
      IF ( ASSOCIATED( Work%PhysicalState%Change ) )    DEALLOCATE( Work%PhysicalState%Change )
      IF ( ASSOCIATED( Work%PrimitiveBefore ) )         DEALLOCATE( Work%PrimitiveBefore )
      IF ( ASSOCIATED( Work%PrimitiveAfter ) )          DEALLOCATE( Work%PrimitiveAfter )
      IF ( ASSOCIATED( Work%Proposal ) )                DEALLOCATE( Work%Proposal )
      IF ( ASSOCIATED( Work%ProposalChange ) )          DEALLOCATE( Work%ProposalChange )
      IF ( ASSOCIATED( Work%ProposalNative ) )          DEALLOCATE( Work%ProposalNative )
      IF ( ASSOCIATED( Work%PrimitiveStep ) )           DEALLOCATE( Work%PrimitiveStep )
      IF ( ASSOCIATED( Work%NativeStep ) )              DEALLOCATE( Work%NativeStep )
      IF ( ASSOCIATED( Work%NativeDensityFactor ) )     DEALLOCATE( Work%NativeDensityFactor )
      IF ( ASSOCIATED( Work%ProposalDeparture ) )       DEALLOCATE( Work%ProposalDeparture )
      IF ( ASSOCIATED( Work%NumberFactor ) )            DEALLOCATE( Work%NumberFactor )
      IF ( ASSOCIATED( Work%PopulationCorrection ) )    DEALLOCATE( Work%PopulationCorrection )
      IF ( ASSOCIATED( Work%FluxRatio ) )               DEALLOCATE( Work%FluxRatio )
      IF ( ASSOCIATED( Work%PressureReference ) )       DEALLOCATE( Work%PressureReference )
      IF ( ASSOCIATED( Work%PressureChange ) )          DEALLOCATE( Work%PressureChange )
      IF ( ASSOCIATED( Work%PressureBefore ) )          DEALLOCATE( Work%PressureBefore )
      IF ( ASSOCIATED( Work%RecoveredNativeChange ) )   DEALLOCATE( Work%RecoveredNativeChange )
      IF ( ASSOCIATED( Work%CandidateLimitingNative ) ) DEALLOCATE( Work%CandidateLimitingNative )
      IF ( ASSOCIATED( Work%Production ) )              DEALLOCATE( Work%Production )
      IF ( ASSOCIATED( Work%Relaxation ) )              DEALLOCATE( Work%Relaxation )
      IF ( ASSOCIATED( Work%AngularDamping ) )          DEALLOCATE( Work%AngularDamping )
      IF ( ASSOCIATED( Work%Damping ) )                 DEALLOCATE( Work%Damping )
      IF ( ASSOCIATED( Work%Residual%Radiation ) )      DEALLOCATE( Work%Residual%Radiation )
      IF ( ASSOCIATED( Work%SpectralSourceByProcess ) ) DEALLOCATE( Work%SpectralSourceByProcess )
      IF ( ASSOCIATED( Work%FamilyBin ) )               DEALLOCATE( Work%FamilyBin )
      IF ( ASSOCIATED( Work%BreakpointBin ) )           DEALLOCATE( Work%BreakpointBin )
      IF ( ASSOCIATED( Work%BreakpointAtCap ) )         DEALLOCATE( Work%BreakpointAtCap )
      IF ( ASSOCIATED( Work%InSterbenz ) )              DEALLOCATE( Work%InSterbenz )
      IF ( ASSOCIATED( Work%ChargeSign ) )              DEALLOCATE( Work%ChargeSign )
      IF ( ASSOCIATED( Work%BinDirection ) )            DEALLOCATE( Work%BinDirection )
      IF ( ASSOCIATED( Work%BinNumberWeight ) )         DEALLOCATE( Work%BinNumberWeight )
      IF ( ASSOCIATED( Work%CappedPopulation ) )        DEALLOCATE( Work%CappedPopulation )
      IF ( ASSOCIATED( Work%CappedDeparture ) )         DEALLOCATE( Work%CappedDeparture )
      IF ( ASSOCIATED( Work%Direction ) )               DEALLOCATE( Work%Direction )
      IF ( ASSOCIATED( Work%DensityBefore ) )           DEALLOCATE( Work%DensityBefore )
      IF ( ASSOCIATED( Work%DensityChange ) )           DEALLOCATE( Work%DensityChange )
      IF ( ASSOCIATED( Work%PopulationReference ) )     DEALLOCATE( Work%PopulationReference )
      IF ( ASSOCIATED( Work%PopulationNext ) )          DEALLOCATE( Work%PopulationNext )
      IF ( ASSOCIATED( Work%PopulationDelta ) )         DEALLOCATE( Work%PopulationDelta )
      IF ( ASSOCIATED( Work%FlavorDep ) )               DEALLOCATE( Work%FlavorDep )
      IF ( ASSOCIATED( Work%FlavorVac ) )               DEALLOCATE( Work%FlavorVac )
      IF ( ASSOCIATED( Work%TargetCoefficients ) )      DEALLOCATE( Work%TargetCoefficients )
      IF ( ASSOCIATED( Work%CoefficientCorrections ) )  DEALLOCATE( Work%CoefficientCorrections )
      IF ( ASSOCIATED( Work%Breakpoint ) )              DEALLOCATE( Work%Breakpoint )
      IF ( ASSOCIATED( Work%ChargeValue ) )             DEALLOCATE( Work%ChargeValue )
      IF ( ASSOCIATED( Work%ChargeSlope ) )             DEALLOCATE( Work%ChargeSlope )
      IF ( ASSOCIATED( Work%FlavorBreaks ) )            DEALLOCATE( Work%FlavorBreaks )
      IF ( ASSOCIATED( Work%Evaluation%Point%Occupations ) )          DEALLOCATE( Work%Evaluation%Point%Occupations )
      IF ( ASSOCIATED( Work%Evaluation%Point%ActualVacancies ) )      DEALLOCATE( Work%Evaluation%Point%ActualVacancies )
      IF ( ASSOCIATED( Work%Evaluation%Point%TargetValues ) )         DEALLOCATE( Work%Evaluation%Point%TargetValues )
      IF ( ASSOCIATED( Work%Evaluation%Point%Vacancies ) )            DEALLOCATE( Work%Evaluation%Point%Vacancies )
      IF ( ASSOCIATED( Work%Evaluation%Point%Departures ) )           DEALLOCATE( Work%Evaluation%Point%Departures )
      IF ( ASSOCIATED( Work%Evaluation%Point%Flux ) )                 DEALLOCATE( Work%Evaluation%Point%Flux )
      IF ( ASSOCIATED( Work%Evaluation%Point%OccupationChanges ) )    DEALLOCATE( Work%Evaluation%Point%OccupationChanges )
      IF ( ASSOCIATED( Work%Evaluation%Point%FluxChanges ) )          DEALLOCATE( Work%Evaluation%Point%FluxChanges )
      IF ( ASSOCIATED( Work%Evaluation%Point%LogFermiDirac ) )        DEALLOCATE( Work%Evaluation%Point%LogFermiDirac )
      IF ( ASSOCIATED( Work%Evaluation%Point%LogFermiDiracVacancy ) ) DEALLOCATE( Work%Evaluation%Point%LogFermiDiracVacancy )
      IF ( ASSOCIATED( Work%Evaluation%StructuralTargetZero ) )       DEALLOCATE( Work%Evaluation%StructuralTargetZero )
    END IF

    NULLIFY( Work%State, Work%MapValue, Work%MapChange, Work%RowDenominator, &
             Work%HistoryValue, Work%HistoryChange, Work%AdmissibleState, Work%CandidateStep, &
             Work%AndersonF, Work%AndersonG, Work%AndersonA, Work%AndersonFm, Work%AndersonGm, &
             Work%AndersonB, Work%AndersonAlpha, Work%NativeChange, Work%FluxChange, Work%Source, &
             Work%PhysicalState%Change, Work%PrimitiveBefore, Work%PrimitiveAfter, Work%Proposal, &
             Work%ProposalChange, Work%ProposalNative, Work%PrimitiveStep, Work%NativeStep, &
             Work%NativeDensityFactor, Work%ProposalDeparture, Work%NumberFactor, &
             Work%PopulationCorrection, Work%FluxRatio, Work%PressureReference, Work%PressureChange, &
             Work%PressureBefore, Work%RecoveredNativeChange, Work%CandidateLimitingNative, &
             Work%Production, Work%Relaxation, Work%AngularDamping, Work%Damping, &
             Work%Residual%Radiation, Work%SpectralSourceByProcess, Work%FamilyBin, &
             Work%BreakpointBin, Work%BreakpointAtCap, Work%InSterbenz, Work%ChargeSign, &
             Work%BinDirection, Work%BinNumberWeight, Work%CappedPopulation, Work%CappedDeparture, &
             Work%Direction, Work%DensityBefore, Work%DensityChange, Work%PopulationReference, &
             Work%PopulationNext, Work%PopulationDelta, Work%FlavorDep, Work%FlavorVac, &
             Work%TargetCoefficients, Work%CoefficientCorrections, Work%Breakpoint, &
             Work%ChargeValue, Work%ChargeSlope, Work%FlavorBreaks, Work%Evaluation%Point%Occupations, &
             Work%Evaluation%Point%ActualVacancies, Work%Evaluation%Point%TargetValues, &
             Work%Evaluation%Point%Vacancies, Work%Evaluation%Point%Departures, &
             Work%Evaluation%Point%Flux, Work%Evaluation%Point%OccupationChanges, &
             Work%Evaluation%Point%FluxChanges, Work%Evaluation%Point%LogFermiDirac, &
             Work%Evaluation%Point%LogFermiDiracVacancy, Work%Evaluation%StructuralTargetZero )
    Work%OwnsStorage = .FALSE.
    Work%Ready       = .FALSE.
    Work%nEnergy     = 0
    Work%nSpecies    = 0
    Work%nBins       = 0
    Work%nVariables  = 0
  END SUBROUTINE FinalizeBalancedSolver


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced( Stage, Options, RateWork, Work, Result, Status )
    ! Single conserved-variable Anderson loop (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(CollisionOptionsType),        INTENT(in)    :: Options
    TYPE(CollisionRateWorkspaceType),  INTENT(inout) :: RateWork
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    TYPE(CollisionStageResultType),    INTENT(inout) :: Result
    TYPE(CollisionStatusType),         INTENT(out)   :: Status

    TYPE(CollisionRequestType) :: Request
    TYPE(CollisionStatusType)  :: EvalStatus
    INTEGER        :: Error, FailureBin, iBin, iIter, iSpecies, iFamily
    REAL(DP)       :: CandidateT, ForwardRef(4), LastCoeffT, LastCoeffYe, LastCoeffYm
    LOGICAL        :: HaveCoeffState, HaveResultStorage
    CHARACTER(192) :: DecodeReason, UpdateReason
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    INTEGER(INT64) :: StartTick, TickRate, CurTick, SecTick
#endif

    Status            = CollisionStatusType()
    Status%PointIndex = Stage%PointIndex
    Status%Operation  = 'balanced coupled Anderson stage'
    Status%Reason     = 'A matching initialized balanced solver workspace is required.'
    Result%Accepted                     = .FALSE.
    Result%IncomingExchangeFromRecovery = .FALSE.
    Result%LimitingMoments              = Zero
    Result%InitialRadiationNorm         = Zero
    Result%FirstRadiationScale          = Zero
    Result%FamilySource                 = Zero
    Result%SourceByProcess              = Zero
    Result%Metrics                      = CollisionAcceptanceResultType()
    IF ( .NOT. Work%Ready .OR. Work%nBins /= Stage%nEnergy * Stage%nSpecies ) RETURN
    IF ( Stage%dt < Zero .OR. Options%MaxUpdates < 0 ) RETURN

    HaveResultStorage = ASSOCIATED( Result%NativeIncrement ) .AND. ASSOCIATED( Result%LimitingNativeIncrement ) &
                        .AND. ASSOCIATED( Result%State%Change ) .AND. ASSOCIATED( Result%Radiation%Occupations ) &
                        .AND. ASSOCIATED( Result%Radiation%Flux ) .AND. ASSOCIATED( Result%Radiation%Departures )
    IF ( HaveResultStorage ) THEN
      HaveResultStorage = ALL( SHAPE( Result%NativeIncrement ) == [ 4, Work%nBins ] ) &
                          .AND. ALL( SHAPE( Result%LimitingNativeIncrement ) == [ 4, Work%nBins ] ) &
                          .AND. ( .NOT. Stage%CollectProcessSources .OR. ASSOCIATED( Result%SpectralSourceByProcess ) )
    END IF
    IF ( .NOT. HaveResultStorage ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL InitializeCollisionStageResult( Stage%nEnergy, Stage%nSpecies, Stage%CollectProcessSources, Result, Error )
      IF ( Error /= 0 ) THEN
        Status%Code   = Error
        Status%Reason = 'Could not allocate balanced solver result buffers.'
        RETURN
      END IF
#else
      Status%Code   = 5
      Status%Reason = 'Pre-allocated result buffers are required on device.'
      RETURN
#endif
    END IF
    Result%NativeIncrement         = Zero
    Result%LimitingNativeIncrement = Zero
    Result%IncomingNativeDefect    = Zero
    Result%State%Change            = Zero
    IF ( Stage%CollectProcessSources ) Result%SpectralSourceByProcess = Zero

    Work%Options = Options
    HaveCoeffState = .FALSE.
    Work%State = Zero
    Work%MapValue = Zero
    Work%MapChange = Zero
    Work%nHistory = 0
    Work%InitialEvaluation = .TRUE.
    Work%HasSelectedTemperature = .FALSE.

    Work%Acceptance%Ready             = .FALSE.
    Work%Metrics                      = CollisionAcceptanceResultType()
    Work%InitialRadiationNorm         = Zero
    Work%PhysicalState%T              = Stage%T_In
    Work%PhysicalState%Ye             = Stage%Ye_In
    Work%PhysicalState%Ym             = Stage%Ym_In
    Work%PhysicalState%V              = Stage%V_In
    Work%PhysicalState%E              = Stage%E_In
    Work%PhysicalState%MatterTransfer = Zero
    Work%PhysicalState%Change         = Zero

    IF ( Stage%dt == Zero .OR. .NOT. Stage%InteractionsEnabled ) THEN
      Result%State%T                = Work%PhysicalState%T
      Result%State%Ye               = Work%PhysicalState%Ye
      Result%State%Ym               = Work%PhysicalState%Ym
      Result%State%E                = Work%PhysicalState%E
      Result%State%V                = Work%PhysicalState%V
      Result%State%MatterTransfer   = Zero
      Result%State%NativeChange     = Zero
      Result%State%FrameMoment      = Zero
      Result%State%Change(:,:)      = Zero
      Result%NativeIncrement(:,:)   = Zero
      Result%Radiation%Occupations(:) = Stage%PrimitiveEstimate(1,:)
      Result%Radiation%Flux(:,:)      = Stage%PrimitiveEstimate(2:4,:)
      Result%Accepted               = .TRUE.
      Status%Code                   = 0
      Status%Reason                 = 'Exact zero conserved collision increment.'
      RETURN
    END IF

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( StartTick, TickRate )
    SecTick = StartTick
#endif
    CALL InitializeIncomingRadiation( Stage%Native, Stage%PrimitiveEstimate, Stage%V_In, Stage%Cap, &
                                      Stage%InteractionsEnabled, Options%MaxRecoveryIterations, Work%Incoming, &
                                      Error, FailureBin )
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( CurTick )
    IF ( TickRate > 0_INT64 ) Status%RecoverySeconds = REAL( CurTick - SecTick, DP ) / REAL( TickRate, DP )
#endif
    IF ( Error /= 0 ) THEN
      Status%Code      = Error
      Status%Operation = 'incoming Anderson recovery'
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      WRITE(Status%Reason,'(A,I0)') 'Incoming Anderson C2P failed in energy/species bin ', FailureBin
#else
      Status%Reason = 'Incoming Anderson C2P failed.'
#endif
      RETURN
    END IF

    Status%RecoverySteps = SUM( Work%Incoming%Recovery%Iterations )

    ! sec:limitedincoming: tally entry limiting separately; never transfer to matter.
    Result%LimitingNativeIncrement(:,:) = Work%Incoming%LimitingNativeIncrement(:,:)
    DO iBin = 1, Work%nBins
      iSpecies = ( iBin - 1 ) / Stage%nEnergy + 1
      iFamily  = ( iSpecies + 1 ) / 2
      Result%LimitingMoments(iFamily) = Result%LimitingMoments(iFamily) &
        + Work%ChargeSign(iBin) * Stage%NumberWeights(iBin) * Result%LimitingNativeIncrement(1,iBin)
      Result%LimitingMoments(4:7) = Result%LimitingMoments(4:7) &
        + Stage%EnergyWeights(iBin) * Work%Incoming%ExchangeDefect(:,iBin)
    END DO
    Work%Incoming%Native                = Work%Incoming%Native + Work%Incoming%LimitingNativeIncrement
    Work%Incoming%ExchangeDefect        = Zero
    Work%Incoming%ExchangeFromRecovery  = .FALSE.
    Work%PrimitiveBefore                = Work%Incoming%Primitive
    Work%PrimitiveAfter                 = Work%Incoming%Primitive
    Work%CandidateLimitingNative        = Zero
    Work%CandidateLimitingMoments       = Zero
    Result%IncomingExchangeFromRecovery = .FALSE.

    DO iBin = 1, Work%nBins
      CALL ComputeMinerboPressure_Scalar( Work%Incoming%Primitive(1,iBin), Work%Incoming%Primitive(2:4,iBin), &
                                          Work%PressureReference(:,:,iBin), Error )
      IF ( Error /= 0 ) THEN
        Status%Code = Error
        Status%Operation = 'incoming closure'
        Status%Reason = 'Reference Minerbo pressure calculation failed.'
        RETURN
      END IF
      ForwardRef(1)   = Work%Incoming%Primitive(1,iBin) + DOT_PRODUCT( Stage%V_In, Work%Incoming%Primitive(2:4,iBin) )
      ForwardRef(2:4) = Work%Incoming%Primitive(2:4,iBin) + MATMUL( Work%PressureReference(:,:,iBin), Stage%V_In )
      Work%Incoming%NativeDefect(:,iBin) = ForwardRef - Work%Incoming%Native(:,iBin)
    END DO
    Result%IncomingNativeDefect = Work%Incoming%NativeDefect

    Work%PhysicalState%Change(1,:)       = -Work%Incoming%NativeDefect(1,:)
    Work%PhysicalState%MatterTransfer(3) = -DOT_PRODUCT( Stage%EnergyWeights, Work%Incoming%NativeDefect(1,:) )
    Work%PhysicalState%E                 = Stage%E_In - Work%PhysicalState%MatterTransfer(3)

    DO iIter = 0, Options%MaxUpdates
      IF ( Work%InitialEvaluation ) THEN
        Work%NativeChange = Zero
        Work%FluxChange   = Zero
      ELSE IF ( .NOT. Work%HasSelectedTemperature ) THEN
        CALL DecodeConservedState( Stage, Work, Error, DecodeReason )
        IF ( Error /= 0 ) THEN
          Status%Code = Error
          Status%Operation = 'conserved momentum/energy conversion'
          Status%Reason = DecodeReason
          EXIT
        END IF
      END IF

      Request                    = CollisionRequestType()
      Request%RecoverTemperature = ( .NOT. Work%InitialEvaluation ) .AND. ( .NOT. Work%HasSelectedTemperature )
      IF ( Work%InitialEvaluation ) Request%RecoverTemperature = ( Work%PhysicalState%E /= Stage%E_In )
      IF ( Work%HasSelectedTemperature ) Work%PhysicalState%T = Work%SelectedTemperature
      Request%SpecificEnergy = Work%PhysicalState%E

      IF ( HaveCoeffState .AND. .NOT. Request%RecoverTemperature ) THEN
        IF ( Work%PhysicalState%T == LastCoeffT .AND. Work%PhysicalState%Ye == LastCoeffYe &
             .AND. Work%PhysicalState%Ym == LastCoeffYm ) THEN
          Request%NeedEquilibrium  = .FALSE.
          Request%NeedMicrophysics = .FALSE.
        END IF
      END IF

      IF ( Request%NeedMicrophysics .AND. Status%CoefficientEvaluations >= Options%MaxCoefficientEvaluations ) THEN
        Status%Code = 7
        Status%Operation = 'opacity evaluation limit'
        Status%Reason = 'The supplied opacity-call limit was reached.'
        EXIT
      END IF

      CALL EvaluateCoefficients( Stage, Work%PhysicalState%T, Work%PhysicalState%Ye, Work%PhysicalState%Ym, &
                                 Work%PhysicalState%V, Request, RateWork, Work%Evaluation, EvalStatus, &
                                 HaveCachedState_Option=HaveCoeffState, LastT_Option=LastCoeffT, &
                                 LastYe_Option=LastCoeffYe, LastYm_Option=LastCoeffYm )
      Status%CoefficientCalls       = Status%CoefficientCalls + 1
      Status%CoefficientEvaluations = Status%CoefficientEvaluations + EvalStatus%CoefficientEvaluations
      Status%TargetEvaluations      = Status%TargetEvaluations + EvalStatus%TargetEvaluations
      Status%ForwardEOSEvaluations  = Status%ForwardEOSEvaluations + EvalStatus%ForwardEOSEvaluations
      IF ( EvalStatus%Code /= 0 ) THEN
        Status%Code = EvalStatus%Code
        Status%Operation = EvalStatus%Operation
        Status%Reason = EvalStatus%Reason
        EXIT
      END IF

      Work%PhysicalState%T        = Work%Evaluation%RecoveredTemperature
      LastCoeffT                  = Work%PhysicalState%T
      LastCoeffYe                 = Work%PhysicalState%Ye
      LastCoeffYm                 = Work%PhysicalState%Ym
      HaveCoeffState              = .TRUE.
      Work%HasSelectedTemperature = .FALSE.

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( SecTick )
#endif
      CALL EvaluateConservedResidual( Stage, Work, Error )
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( CurTick )
      IF ( TickRate > 0_INT64 ) &
        Status%SourceSeconds = Status%SourceSeconds + REAL( CurTick - SecTick, DP ) / REAL( TickRate, DP )
#endif
      Status%SourceEvaluations = Status%SourceEvaluations + 1
      IF ( Error /= 0 ) THEN
        Status%Code = Error
        Status%Operation = 'physical collision residual'
        Status%Reason = 'Current, closure, or residual calculation failed.'
        EXIT
      END IF

      IF ( .NOT. Work%Acceptance%Ready ) THEN
        CALL InitializeAcceptance_TwoMoment_OrderV( Stage%nEnergy, Stage%nSpecies, Stage%NumberWeights, Stage%Cap, &
                                                    Work%Residual%Radiation, Work%Damping, Work%Acceptance, Error )
        IF ( Error /= 0 ) THEN
          Status%Code = Error
          Status%Operation = 'physical acceptance initialization'
          Status%Reason = 'Initial radiation norm calculation failed.'
          EXIT
        END IF
        Work%InitialRadiationNorm = Zero
        Work%InitialRadiationNorm(1:Stage%nSpecies) = Work%Acceptance%InitialRadiationNorm
      END IF

      CALL CheckAcceptance_TwoMoment_OrderV &
        ( Work%Acceptance, Work%Evaluation%Point, Work%PhysicalState%V, &
          [Work%PhysicalState%Ye, Work%PhysicalState%Ym], [Stage%Ye_In, Stage%Ym_In], Stage%ActiveMatter(1:2), &
          Work%Residual, Work%Damping, Stage%Rtol, Stage%SourceTolerance, Work%AcceptanceWork, Work%Metrics, Error )
      IF ( Error /= 0 ) THEN
        Status%Code = Error
        Status%Operation = 'physical acceptance'
        Status%Reason = 'Physical acceptance calculation failed.'
        EXIT
      END IF

      IF ( Work%InitialEvaluation ) Result%FirstRadiationScale = Work%Metrics%SpeciesScale
      IF ( Work%Metrics%Accepted .AND. NativeConsistencyPasses( Stage, Work ) ) THEN
        Result%Accepted  = .TRUE.
        Status%Code      = 0
        Status%Operation = 'balanced coupled Anderson accepted'
        Status%Reason    = 'Conserved radiation, closure, roundoff balance and direct source tests pass.'
        EXIT
      END IF
      IF ( iIter == Options%MaxUpdates ) THEN
        Status%Code = 7
        Status%Operation = 'balanced coupled Anderson iteration limit'
        Status%Reason = 'Actual physical tests have not converged.'
        EXIT
      END IF

      Work%AdmissibleState = Work%State
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( SecTick )
#endif
      CALL FormConservedMap( Stage, Work, Error, UpdateReason )
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( CurTick )
      IF ( TickRate > 0_INT64 ) &
        Status%NumberBlockSeconds = Status%NumberBlockSeconds + REAL( CurTick - SecTick, DP ) / REAL( TickRate, DP )
#endif
      Status%NumberBlockSolves = Status%NumberBlockSolves + 1
      IF ( Error /= 0 ) THEN
        Status%Code = Error
        Status%Operation = 'capped loss and shared lepton correction'
        Status%Reason = UpdateReason
        EXIT
      END IF
      IF ( ALL( Work%MapChange == Zero ) ) THEN
        Status%Code = 7
        Status%Operation = 'primary collision-map stagnation'
        Status%Reason = 'Zero map change with failed physical acceptance.'
        EXIT
      END IF

      Work%CandidateStep = Work%MapChange
      CandidateT         = Work%PhysicalState%T
      CALL RestrictPrimaryCandidate( Stage, Work, CandidateT, Status, Error, UpdateReason, UseRawMap_Option=.TRUE. )
      IF ( Error /= 0 ) THEN
        Status%Code = Error
        Status%Operation = 'primary collision-map admissibility'
        Status%Reason = UpdateReason
        EXIT
      END IF

      Work%MapValue  = Work%State
      Work%MapChange = Work%CandidateStep
      Work%State     = Work%AdmissibleState

      CALL AdvanceConstrainedAnderson( Stage, Work, Status, Error, UpdateReason )
      IF ( Error /= 0 ) THEN
        Status%Code = Error
        Status%Operation = 'Anderson history update'
        Status%Reason = UpdateReason
        EXIT
      END IF

      Work%InitialEvaluation = .FALSE.
      Status%Updates         = Status%Updates + 1
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL SYSTEM_CLOCK( CurTick )
      IF ( TickRate > 0_INT64 .AND. Options%MaxWallTime > Zero ) THEN
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > Options%MaxWallTime ) THEN
          Status%Code = 7
          Status%Operation = 'balanced coupled Anderson time limit'
          Status%Reason = 'The supplied stage time limit was reached.'
          EXIT
        END IF
      END IF
#endif
    END DO

    Result%State%T                    = Work%PhysicalState%T
    Result%State%Ye                   = Work%PhysicalState%Ye
    Result%State%Ym                   = Work%PhysicalState%Ym
    Result%State%E                    = Work%PhysicalState%E
    Result%State%V                    = Work%PhysicalState%V
    Result%State%MatterTransfer       = Work%PhysicalState%MatterTransfer
    Result%State%NativeChange         = Work%PhysicalState%NativeChange
    Result%State%FrameMoment          = Work%PhysicalState%FrameMoment
    Result%State%Change(:,:)          = Work%PhysicalState%Change(:,:)
    Result%Radiation%Occupations(:)     = Work%Evaluation%Point%Occupations(:)
    Result%Radiation%ActualVacancies(:) = Work%Evaluation%Point%ActualVacancies(:)
    Result%Radiation%TargetValues(:)    = Work%Evaluation%Point%TargetValues(:)
    Result%Radiation%Vacancies(:)       = Work%Evaluation%Point%Vacancies(:)
    Result%Radiation%Departures(:)      = Work%Evaluation%Point%Departures(:)
    Result%Radiation%Flux(:,:)          = Work%Evaluation%Point%Flux(:,:)
    Result%NativeIncrement(:,:)       = Work%NativeChange(:,:)
    Result%Metrics                    = Work%Metrics
    Result%InitialRadiationNorm       = Work%InitialRadiationNorm
    Result%FamilySource               = Work%FamilySource
    IF ( Stage%CollectProcessSources ) THEN
      Work%SourceByProcess = Zero
      Work%SpectralSourceByProcess = Zero
      IF ( Work%Evaluation%RatesReady .AND. Work%Evaluation%ValuesReady ) THEN
        CALL ComputeCollisionSources( Stage%nEnergy, Stage%nSpecies, Stage%Enabled, Stage%NumberWeights, &
          Work%Evaluation%Point, Work%Evaluation%Rates, Work%Source(1,:), Work%Source(2:4,:), Error, &
          FamilySource_Option=Work%FamilySource, EnergyWeights_Option=Stage%EnergyWeights, &
          SourceByProcess_Option=Work%SourceByProcess, SpectralSourceByProcess_Option=Work%SpectralSourceByProcess )
      END IF
      Result%SourceByProcess(:,:)            = Work%SourceByProcess(:,:)
      Result%SpectralSourceByProcess(:,:,:)  = Work%SpectralSourceByProcess(:,:,:)
    END IF
    IF ( Result%Accepted ) THEN
      Result%LimitingNativeIncrement(:,:) = Result%LimitingNativeIncrement(:,:) + Work%CandidateLimitingNative(:,:)
      Result%LimitingMoments              = Result%LimitingMoments + Work%CandidateLimitingMoments
    END IF
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced


  SUBROUTINE DecodeConservedCandidate &
    ( Stage, Options, Incoming, NativeChange, FamilyChange, MomentumChange, T_Guess, &
      PrimitiveBefore, PrimitiveAfter, PrimitiveChange, MatterChange, T_Out, Ye_Out, Ym_Out, V_Out, E_Out, &
      LimitingNativeChange, LimitingMoments, RecoveryIterations, Error, FailureBin, Reason )
    ! Decode independent conserved increments via original Anderson C2P, finite
    ! energy conservation, and EOS temperature inversion (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),    INTENT(in)  :: Stage
    TYPE(CollisionOptionsType),  INTENT(in)  :: Options
    TYPE(IncomingRadiationType), INTENT(in)  :: Incoming
    REAL(DP),                    INTENT(in)  :: NativeChange(:,:), FamilyChange(2), MomentumChange(3), T_Guess
    REAL(DP),                    INTENT(out) :: PrimitiveBefore(:,:), PrimitiveAfter(:,:), PrimitiveChange(:,:)
    REAL(DP),                    INTENT(out) :: MatterChange(6), T_Out, Ye_Out, Ym_Out, V_Out(3), E_Out
    REAL(DP),                    INTENT(out) :: LimitingNativeChange(:,:), LimitingMoments(7)
    INTEGER,                     INTENT(out) :: RecoveryIterations, Error, FailureBin
    CHARACTER(*),                INTENT(out) :: Reason

    TYPE(RadiationRecoveryInfoType) :: Recovery
    INTEGER  :: iBin, iSpecies, iFamily, nBins
    REAL(DP) :: NativeCand(4), Beta(3), BetaNorm, FluxNorm, CapFrac, EnergyChg, CompSum, ChargeSign
    REAL(DP) :: PBefore(3,3), PLoss(3,3), PrimLoss(4), LimExch(4)

    Error = 1
    FailureBin = 0
    RecoveryIterations = 0
    MatterChange = Zero
    T_Out = Zero
    Ye_Out = Zero
    Ym_Out = Zero
    V_Out = Zero
    E_Out = Zero
    LimitingMoments = Zero
    LimitingNativeChange = Zero
    Reason = 'Invalid coupled native candidate extent.'
    nBins  = Stage%nEnergy * Stage%nSpecies
    IF ( SIZE( NativeChange, 1 ) /= 4 .OR. SIZE( NativeChange, 2 ) /= nBins ) RETURN
    IF ( ANY( SHAPE( PrimitiveBefore ) /= [4, nBins] ) .OR. ANY( SHAPE( PrimitiveAfter ) /= [4, nBins] ) &
         .OR. ANY( SHAPE( PrimitiveChange ) /= [4, nBins] ) .OR. ANY( SHAPE( LimitingNativeChange ) /= [4, nBins] ) ) RETURN

    MatterChange(1:2) = FamilyChange
    MatterChange(4:6) = MomentumChange
    Ye_Out            = Stage%Ye_In - FamilyChange(1)
    Ym_Out            = Stage%Ym_In - FamilyChange(2)
    Beta              = Stage%V_In  - MomentumChange
    V_Out             = Beta

    CompSum = Ye_Out + Ym_Out
    Reason  = 'Coupled candidate composition is outside the supplied EOS domain.'
    IF ( Ye_Out < Stage%Ye_Min .OR. Ye_Out > Stage%Ye_Max &
         .OR. Ym_Out < Stage%Ym_Min .OR. Ym_Out > Stage%Ym_Max &
         .OR. CompSum < Stage%Yp_Min .OR. CompSum > Stage%Yp_Max ) RETURN

    CALL VectorNorm2_Kernel( 3, Beta, 1, BetaNorm )
    Reason = 'Coupled candidate velocity is outside the supplied physical domain.'
    IF ( .NOT. ( BetaNorm <= Stage%V_Max .AND. BetaNorm < One ) ) RETURN

    DO iBin = 1, nBins
      FailureBin = iBin
      NativeCand = Incoming%Native(:,iBin) + NativeChange(:,iBin)
      CALL VectorNorm2_Kernel( 3, NativeCand(2:4), 1, FluxNorm )
      Error  = 2
      Reason = 'Coupled candidate native radiation is outside the lower cone.'
      IF ( .NOT. ( NativeCand(1) >= FluxNorm ) ) RETURN

      CALL RecoverIncoming_TwoMoment( NativeCand, Beta, Stage%Cap, Options%MaxRecoveryIterations, &
                                      PrimitiveBefore(:,iBin), Recovery )
      RecoveryIterations = RecoveryIterations + Recovery%Iterations
      Error  = Recovery%Error
      Reason = 'Existing Anderson radiation C2P rejected the coupled native candidate.'
      IF ( Error /= 0 ) RETURN

      CALL VectorNorm2_Kernel( 3, PrimitiveBefore(2:4,iBin), 1, FluxNorm )
      Error  = 2
      Reason = 'Recovered coupled candidate radiation is outside the lower cone.'
      IF ( .NOT. ( PrimitiveBefore(1,iBin) >= FluxNorm ) ) RETURN

      PrimitiveChange(2:4,iBin) = PrimitiveBefore(2:4,iBin) - Incoming%Primitive(2:4,iBin)
      PrimitiveChange(1,iBin)   = NativeChange(1,iBin) - Incoming%NativeDefect(1,iBin) &
        - DOT_PRODUCT( Beta, PrimitiveChange(2:4,iBin) ) + DOT_PRODUCT( MomentumChange, Incoming%Primitive(2:4,iBin) )

      EnergyChg = NativeChange(1,iBin) - Incoming%NativeDefect(1,iBin) &
        + DOT_PRODUCT( Beta, PrimitiveChange(2:4,iBin) ) - DOT_PRODUCT( MomentumChange, Incoming%Primitive(2:4,iBin) ) &
        + Incoming%ExchangeDefect(1,iBin)
      MatterChange(3) = MatterChange(3) + Stage%EnergyWeights(iBin) * EnergyChg

      PrimitiveAfter(:,iBin) = PrimitiveBefore(:,iBin)
      IF ( PrimitiveBefore(1,iBin) <= Stage%Cap ) CYCLE

      CapFrac                  = Stage%Cap / PrimitiveBefore(1,iBin)
      PrimitiveAfter(1,iBin)   = Stage%Cap
      PrimitiveAfter(2:4,iBin) = CapFrac * PrimitiveBefore(2:4,iBin)
      PrimLoss(1)              = Stage%Cap - PrimitiveBefore(1,iBin)
      PrimLoss(2:4)            = ( PrimLoss(1) / PrimitiveBefore(1,iBin) ) * PrimitiveBefore(2:4,iBin)

      CALL ComputeMinerboPressure_Scalar( PrimitiveBefore(1,iBin), PrimitiveBefore(2:4,iBin), PBefore, Error )
      Reason = 'Existing Minerbo pressure calculation failed for a capped candidate.'
      IF ( Error /= 0 ) RETURN

      PLoss                        = ( PrimLoss(1) / PrimitiveBefore(1,iBin) ) * PBefore
      LimitingNativeChange(1,iBin)   = PrimLoss(1) + DOT_PRODUCT( Beta, PrimLoss(2:4) )
      LimitingNativeChange(2:4,iBin) = PrimLoss(2:4) + MATMUL( PLoss, Beta )
      LimExch(1)                     = PrimLoss(1) + Two * DOT_PRODUCT( Beta, PrimLoss(2:4) )
      LimExch(2:4)                   = PrimLoss(2:4) + Beta * PrimLoss(1) + MATMUL( PLoss, Beta )

      iSpecies   = ( iBin - 1 ) / Stage%nEnergy + 1
      iFamily    = ( iSpecies + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iSpecies, 2 ) == 1 )
      LimitingMoments(iFamily) = LimitingMoments(iFamily) &
        + ChargeSign * Stage%NumberWeights(iBin) * LimitingNativeChange(1,iBin)
      LimitingMoments(4:7) = LimitingMoments(4:7) + Stage%EnergyWeights(iBin) * LimExch
    END DO

    FailureBin = 0
    E_Out      = Stage%E_In - MatterChange(3) &
      + DOT_PRODUCT( Stage%V_In, MomentumChange ) - Half * DOT_PRODUCT( MomentumChange, MomentumChange )
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
      ( Stage%D_In, E_Out, Ye_Out, Ym_Out, T_Out, T_Guess, Error )
    Reason = 'Existing EOS inversion rejected the coupled native candidate.'
    IF ( Error /= 0 ) RETURN
    Reason = ''
  END SUBROUTINE DecodeConservedCandidate


  SUBROUTINE DecodeConservedState( Stage, Work, Error, Reason )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason

    INTEGER        :: FailureBin
    REAL(DP)       :: T_Guess
    CHARACTER(192) :: LocalReason

    Work%NativeChange = RESHAPE( Work%State(1:Work%FamilyOffset), [4, Work%nBins] )
    T_Guess           = Work%PhysicalState%T
    CALL DecodeConservedCandidate &
      ( Stage, Work%Options, Work%Incoming, Work%NativeChange, &
        Work%State(Work%FamilyOffset+1:Work%MomentumOffset), &
        Work%State(Work%MomentumOffset+1:Work%nVariables), &
        T_Guess, Work%PrimitiveBefore, Work%PrimitiveAfter, &
        Work%PhysicalState%Change, Work%PhysicalState%MatterTransfer, &
        Work%PhysicalState%T, Work%PhysicalState%Ye, Work%PhysicalState%Ym, &
        Work%PhysicalState%V, Work%PhysicalState%E, &
        Work%CandidateLimitingNative, Work%CandidateLimitingMoments, &
        Work%LastRecoverySteps, Error, FailureBin, LocalReason )
    Reason = LocalReason
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    IF ( Error /= 0 .AND. FailureBin /= 0 ) WRITE(Reason,'(A,A,I0)') TRIM(LocalReason), ' Bin ', FailureBin
#endif
    IF ( Error == 0 ) Work%FluxChange = Work%PhysicalState%Change(2:4,:)
  END SUBROUTINE DecodeConservedState


  SUBROUTINE EvaluateConservedResidual( Stage, Work, Error )
    ! Assemble actual native R, H, G, physical inventories, and closure consistency.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    INTEGER,                           INTENT(out)   :: Error

    INTEGER  :: iBin, iComp
    REAL(DP) :: Beta(3), BetaChg(3), AlphaVal, ExchInc(4), FrameRem(4), IntChg(6), IntFrame(4)
    REAL(DP) :: MovingSrc(6), NumFrameInv, EnergyInv, MomInv(3), FrameInv(4), LimChg, LimFlux(3)
    REAL(DP) :: LeptonRes(3), LeptonInv(3)

    Beta    = Work%PhysicalState%V
    BetaChg = -Work%PhysicalState%MatterTransfer(4:6)

    ASSOCIATE ( Point => Work%Evaluation%Point )
      Point%Occupations       = Work%PrimitiveAfter(1,:)
      Point%Flux              = Work%PrimitiveAfter(2:4,:)
      Point%ActualVacancies   = One - Point%Occupations
      Point%Departures        = ( Work%Incoming%Primitive(1,:) - Point%TargetValues ) &
        + Work%PhysicalState%Change(1,:) + ( Work%PrimitiveAfter(1,:) - Work%PrimitiveBefore(1,:) )
      Point%OccupationChanges = Work%PhysicalState%Change(1,:) + ( Work%PrimitiveAfter(1,:) - Work%PrimitiveBefore(1,:) )
      Point%FluxChanges       = Work%PhysicalState%Change(2:4,:) + ( Work%PrimitiveAfter(2:4,:) - Work%PrimitiveBefore(2:4,:) )

      DO iBin = 1, Work%nBins
        IF ( Work%PrimitiveBefore(1,iBin) == Zero ) THEN
          Point%Departures(iBin)        = -Point%TargetValues(iBin)
          Point%OccupationChanges(iBin) = -Work%Incoming%Primitive(1,iBin)
        END IF
        IF ( Work%PrimitiveBefore(1,iBin) <= Stage%Cap ) CYCLE
        Point%Departures(iBin)        = Stage%Cap - Point%TargetValues(iBin)
        Point%OccupationChanges(iBin) = Stage%Cap - Work%Incoming%Primitive(1,iBin)
        LimChg                        = Stage%Cap - Work%PrimitiveBefore(1,iBin)
        LimFlux                       = ( LimChg / Work%PrimitiveBefore(1,iBin) ) * Work%PrimitiveBefore(2:4,iBin)
        Point%FluxChanges(:,iBin)     = Work%PhysicalState%Change(2:4,iBin) + LimFlux
      END DO

      Work%MuonDestruction = Zero
      IF ( Stage%ActiveMatter(2) ) THEN
        CALL ComputeCollisionSources( Stage%nEnergy, Stage%nSpecies, Stage%Enabled, Stage%NumberWeights, &
          Point, Work%Evaluation%Rates, Work%Source(1,:), Work%Source(2:4,:), Error, &
          FamilySource_Option=Work%FamilySource, Production_Option=Work%Production, &
          Relaxation_Option=Work%Relaxation, AngularDamping_Option=Work%AngularDamping, &
          EnergyWeights_Option=Stage%EnergyWeights, SourceInventory_Option=Work%SourceInventory, &
          NativeSource_Option=Work%NativeSource, MuonDestruction_Option=Work%MuonDestruction )
      ELSE
        CALL ComputeCollisionSources( Stage%nEnergy, Stage%nSpecies, Stage%Enabled, Stage%NumberWeights, &
          Point, Work%Evaluation%Rates, Work%Source(1,:), Work%Source(2:4,:), Error, &
          FamilySource_Option=Work%FamilySource, Production_Option=Work%Production, &
          Relaxation_Option=Work%Relaxation, AngularDamping_Option=Work%AngularDamping, &
          EnergyWeights_Option=Stage%EnergyWeights, SourceInventory_Option=Work%SourceInventory, &
          NativeSource_Option=Work%NativeSource )
      END IF
      IF ( Error /= 0 ) RETURN

      Work%Residual%Radiation = Work%NativeChange - Stage%dt * Work%Source
      Work%Damping(1,:)       = One + Stage%dt * Work%Relaxation
      DO iComp = 2, 4
        Work%Damping(iComp,:) = One + Stage%dt * Work%AngularDamping
      END DO

      IntChg = Zero
      IntFrame = Zero
      Work%Residual%ConservationInventory = [ ABS( Work%PhysicalState%MatterTransfer(1:2) ), Zero, &
                                              ABS( Work%PhysicalState%MatterTransfer(3:6) ) ]
      Work%Residual%MatterSourceInventory = Work%Residual%ConservationInventory
      Work%Residual%TauConservation       = Zero

      DO iBin = 1, Work%nBins
        AlphaVal = DOT_PRODUCT( Beta, Work%FluxChange(:,iBin) ) + DOT_PRODUCT( BetaChg, Work%Incoming%Primitive(2:4,iBin) )
        CALL ComputeMinerboPressureIncrement_Real( Work%Incoming%Primitive(1,iBin), Work%Incoming%Primitive(2:4,iBin), &
          Work%PhysicalState%Change(1,iBin), Work%FluxChange(:,iBin), Work%PressureChange(:,:,iBin), Error, &
          DnuNew_Option=Work%PrimitiveBefore(1,iBin), InuNew_Ortho_Option=Work%PrimitiveBefore(2:4,iBin) )
        IF ( Error /= 0 ) RETURN
        CALL ComputeMinerboPressure_Scalar( Work%PrimitiveBefore(1,iBin), Work%PrimitiveBefore(2:4,iBin), &
                                            Work%PressureBefore(:,:,iBin), Error )
        IF ( Error /= 0 ) RETURN

        Work%RecoveredNativeChange(1,iBin) = ( Work%PrimitiveBefore(1,iBin) - Work%Incoming%Primitive(1,iBin) ) &
          + AlphaVal + Work%Incoming%NativeDefect(1,iBin)
        Work%RecoveredNativeChange(2:4,iBin) = Work%FluxChange(:,iBin) + MATMUL( Work%PressureChange(:,:,iBin), Beta ) &
          + MATMUL( Work%PressureReference(:,:,iBin), BetaChg ) + Work%Incoming%NativeDefect(2:4,iBin)

        ExchInc(1)   = Work%NativeChange(1,iBin) + AlphaVal &
          + Work%Incoming%ExchangeDefect(1,iBin) - Work%Incoming%NativeDefect(1,iBin)
        ExchInc(2:4) = Work%NativeChange(2:4,iBin) + Beta * Work%PhysicalState%Change(1,iBin) &
          + BetaChg * Work%Incoming%Primitive(1,iBin) &
          + Work%Incoming%ExchangeDefect(2:4,iBin) - Work%Incoming%NativeDefect(2:4,iBin)

        FrameRem(1) = DOT_PRODUCT( BetaChg, Work%Incoming%Primitive(2:4,iBin) ) &
          + DOT_PRODUCT( Beta, Work%FluxChange(:,iBin) - Work%NativeChange(2:4,iBin) ) &
          + Work%Incoming%ExchangeDefect(1,iBin) - Work%Incoming%NativeDefect(1,iBin)
        FrameRem(2:4) = BetaChg * Work%Incoming%Primitive(1,iBin) &
          + Beta * ( Work%PhysicalState%Change(1,iBin) - Work%NativeChange(1,iBin) ) &
          + Work%Incoming%ExchangeDefect(2:4,iBin) - Work%Incoming%NativeDefect(2:4,iBin)

        IntChg(3:6) = IntChg(3:6) + Stage%EnergyWeights(iBin) * ExchInc
        IntFrame    = IntFrame    + Stage%EnergyWeights(iBin) * FrameRem

        NumFrameInv = DOT_PRODUCT( ABS( Beta ), ABS( Work%FluxChange(:,iBin) ) ) &
          + DOT_PRODUCT( ABS( BetaChg ), ABS( Work%Incoming%Primitive(2:4,iBin) ) )
        EnergyInv = ABS( Work%NativeChange(1,iBin) ) + NumFrameInv &
          + ABS( Work%Incoming%ExchangeDefect(1,iBin) ) + ABS( Work%Incoming%NativeDefect(1,iBin) )
        MomInv = ABS( Work%NativeChange(2:4,iBin) ) + ABS( Beta ) * ABS( Work%PhysicalState%Change(1,iBin) ) &
          + ABS( BetaChg ) * ABS( Work%Incoming%Primitive(1,iBin) ) &
          + ABS( Work%Incoming%ExchangeDefect(2:4,iBin) ) + ABS( Work%Incoming%NativeDefect(2:4,iBin) )
        Work%Residual%ConservationInventory(4:7) = Work%Residual%ConservationInventory(4:7) &
          + Stage%EnergyWeights(iBin) * [ EnergyInv, MomInv ]

        FrameInv(1) = DOT_PRODUCT( ABS( BetaChg ), ABS( Work%Incoming%Primitive(2:4,iBin) ) ) &
          + DOT_PRODUCT( ABS( Beta ), ABS( Work%FluxChange(:,iBin) ) ) &
          + DOT_PRODUCT( ABS( Beta ), ABS( Work%NativeChange(2:4,iBin) ) ) &
          + ABS( Work%Incoming%ExchangeDefect(1,iBin) ) + ABS( Work%Incoming%NativeDefect(1,iBin) )
        FrameInv(2:4) = ABS( BetaChg ) * ABS( Work%Incoming%Primitive(1,iBin) ) &
          + ABS( Beta ) * ( ABS( Work%PhysicalState%Change(1,iBin) ) + ABS( Work%NativeChange(1,iBin) ) ) &
          + ABS( Work%Incoming%ExchangeDefect(2:4,iBin) ) + ABS( Work%Incoming%NativeDefect(2:4,iBin) )
        Work%Residual%MatterSourceInventory(4:7) = Work%Residual%MatterSourceInventory(4:7) &
          + Stage%EnergyWeights(iBin) * FrameInv
      END DO
    END ASSOCIATE

    Work%Residual%Conservation = Work%PhysicalState%MatterTransfer - IntChg
    CALL ComputeLeptonConservation( Stage, Work%State, LeptonRes, LeptonInv )
    Work%Residual%Conservation(1:2)          = LeptonRes(1:2)
    Work%Residual%TauConservation            = LeptonRes(3)
    Work%Residual%ConservationInventory(1:3) = LeptonInv

    MovingSrc(1:2) = Work%FamilySource(1:2)
    MovingSrc(3)   = Work%NativeSource(4) + DOT_PRODUCT( Beta, Work%NativeSource(5:7) )
    MovingSrc(4:6) = Work%NativeSource(5:7) + Beta * Work%NativeSource(4)

    Work%Residual%MatterSource      = Work%PhysicalState%MatterTransfer - Stage%dt * MovingSrc
    Work%Residual%MatterSource(3:6) = Work%Residual%MatterSource(3:6) - IntFrame

    Work%Residual%MatterSourceInventory(1:3) = Work%Residual%MatterSourceInventory(1:3) + Stage%dt * Work%SourceInventory(1:3)
    Work%Residual%MatterSourceInventory(4)   = Work%Residual%MatterSourceInventory(4) &
      + Stage%dt * ( Work%SourceInventory(4) + DOT_PRODUCT( ABS( Beta ), Work%SourceInventory(5:7) ) )
    Work%Residual%MatterSourceInventory(5:7) = Work%Residual%MatterSourceInventory(5:7) &
      + Stage%dt * ( Work%SourceInventory(5:7) + ABS( Beta ) * Work%SourceInventory(4) )

    Work%Residual%FamilySource             = Work%FamilySource
    Work%Residual%NativeSource             = Work%NativeSource
    Work%Residual%SourceInventory          = Work%SourceInventory
    Work%Residual%HasNativeSource          = .TRUE.
    Work%Residual%HasSourceInventory       = .TRUE.
    Work%Residual%HasConservationInventory = .TRUE.
    Error = 0
  END SUBROUTINE EvaluateConservedResidual


  LOGICAL FUNCTION NativeConsistencyPasses( Stage, Work )
    ! Verify recovered vs independent native moments with species scale and Stage%Rtol.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in) :: Stage
    TYPE(BalancedSolverWorkspaceType), INTENT(in) :: Work
    INTEGER  :: iS, iComp, iFirst, iLast
    REAL(DP) :: Values(nMaxStackBins), NormVal

    NativeConsistencyPasses = .FALSE.
    IF ( Stage%nEnergy > nMaxStackBins ) RETURN
    DO iS = 1, Stage%nSpecies
      iFirst = ( iS - 1 ) * Stage%nEnergy + 1
      iLast  = iS * Stage%nEnergy
      DO iComp = 1, nNativeMoments
        Values(1:Stage%nEnergy) = SQRT( Stage%NumberWeights(iFirst:iLast) ) &
          * ( Work%RecoveredNativeChange(iComp,iFirst:iLast) - Work%NativeChange(iComp,iFirst:iLast) )
        CALL VectorNorm2_Kernel( Stage%nEnergy, Values(1:Stage%nEnergy), 1, NormVal )
        IF ( .NOT. ( NormVal <= Stage%Rtol * Work%Metrics%SpeciesScale(iS) ) ) RETURN
      END DO
    END DO
    NativeConsistencyPasses = .TRUE.
  END FUNCTION NativeConsistencyPasses


  SUBROUTINE ComputeLeptonConservation( Stage, State, LeptonResidual, LeptonInventory )
    ! Native lepton family contraction (sec:coupledandersonfinitebalance).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType), INTENT(in)  :: Stage
    REAL(DP),                 INTENT(in)  :: State(:)
    REAL(DP),                 INTENT(out) :: LeptonResidual(3), LeptonInventory(3)
    INTEGER  :: iBin, iS, iF, FamOff
    REAL(DP) :: IntChg(2), ChargeSign, dN

    FamOff          = nNativeMoments * Stage%nEnergy * Stage%nSpecies
    IntChg          = Zero
    LeptonResidual  = Zero
    LeptonInventory = [ ABS( State(FamOff+1) ), ABS( State(FamOff+2) ), Zero ]

    DO iBin = 1, Stage%nEnergy * Stage%nSpecies
      iS         = ( iBin - 1 ) / Stage%nEnergy + 1
      iF         = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      dN         = State( nNativeMoments * ( iBin - 1 ) + 1 )
      IF ( iF <= nActiveFamilies ) THEN
        IntChg(iF) = IntChg(iF) + ChargeSign * Stage%NumberWeights(iBin) * dN
      ELSE
        LeptonResidual(3) = LeptonResidual(3) - ChargeSign * Stage%NumberWeights(iBin) * dN
      END IF
      LeptonInventory(iF) = LeptonInventory(iF) + Stage%NumberWeights(iBin) * ABS( dN )
    END DO
    LeptonResidual(1:2) = State(FamOff+1:FamOff+2) - IntChg
  END SUBROUTINE ComputeLeptonConservation


  SUBROUTINE FormConservedMap( Stage, Work, Error, Reason )
    ! Frozen-coefficient single coupled map: capped loss -> number-moment ->
    ! piecewise-affine lepton exchange -> finite momentum balance.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason

    INTEGER  :: iBin, iComp
    LOGICAL  :: MovingFrame
    REAL(DP) :: Beta(3), FamilyChg(3), PressureInc(3,3), UnitP(3,3), NativeMom(3), DensChg, DensAfter
    REAL(DP) :: NativeCorr(4), MuonResp(2), MuonCap, MuonDeg

    MuonResp = Zero
    IF ( Stage%ActiveMatter(2) ) THEN
      MuonCap = Work%Evaluation%MuonZeroCapacity
      IF ( Work%PhysicalState%Ym /= Zero .AND. Work%Evaluation%MuonChemicalPotential /= Zero ) THEN
        MuonDeg = ABS( Work%Evaluation%MuonChemicalPotential ) / ( BoltzmannConstant * Work%PhysicalState%T )
        IF ( MuonDeg > Zero ) MuonCap = ABS( Work%PhysicalState%Ym ) / TANH( MuonDeg )
      END IF
      IF ( MuonCap > Zero ) THEN
        MuonResp = Stage%dt * Work%MuonDestruction / MuonCap
      ELSE IF ( ANY( Work%MuonDestruction > Zero ) ) THEN
        Error  = 3
        Reason = 'Muon fluid response has positive destruction but unresolved zero capacity.'
        RETURN
      END IF
    END IF

    Beta        = Work%PhysicalState%V
    MovingFrame = ANY( Beta /= Zero )

    DO iBin = 1, Work%nBins
      CALL ComputeCappedRadiationLoss &
        ( Work%Incoming%Native(:,iBin), Work%PrimitiveBefore(1,iBin), Work%PrimitiveBefore(2:4,iBin), &
          Work%PressureBefore(:,:,iBin), Beta, Stage%dt, Stage%Cap, Work%Production(iBin), &
          Work%Relaxation(iBin), Work%AngularDamping(iBin), Work%Proposal(1,iBin), Work%Proposal(2:4,iBin), &
          Error, NativeResidual_Option=Work%Residual%Radiation(:,iBin), PrimitiveChange_Option=Work%PrimitiveStep(:,iBin) )
      IF ( Error /= 0 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
        WRITE(Reason,'(A,I0)') 'Capped moving radiation loss update failed in bin ', iBin
#else
        Reason = 'Capped moving radiation loss update failed.'
#endif
        RETURN
      END IF

      Work%ProposalChange(:,iBin)  = Work%PhysicalState%Change(:,iBin) + Work%PrimitiveStep(:,iBin)
      Work%ProposalDeparture(iBin) = ( Work%Incoming%Primitive(1,iBin) - Work%Evaluation%Point%TargetValues(iBin) ) &
                                     + Work%ProposalChange(1,iBin)
      Work%FluxRatio(:,iBin)       = Zero
      IF ( Work%Proposal(1,iBin) > Zero ) Work%FluxRatio(:,iBin) = Work%Proposal(2:4,iBin) / Work%Proposal(1,iBin)

      IF ( MovingFrame ) THEN
        Work%NumberFactor(iBin) = One + DOT_PRODUCT( Beta, Work%FluxRatio(:,iBin) )
        CALL ComputeMinerboPressure_Scalar( One, Work%FluxRatio(:,iBin), UnitP, Error )
        IF ( Error /= 0 ) THEN
          Reason = 'Unit-occupation proposal Minerbo pressure failed.'
          RETURN
        END IF
        Work%NativeDensityFactor(1,iBin)   = Work%NumberFactor(iBin)
        Work%NativeDensityFactor(2:4,iBin) = Work%FluxRatio(:,iBin) + MATMUL( UnitP, Beta )
        CALL ComputeMinerboPressureIncrement_Real &
          ( Work%PrimitiveBefore(1,iBin), Work%PrimitiveBefore(2:4,iBin), &
            Work%PrimitiveStep(1,iBin), Work%PrimitiveStep(2:4,iBin), PressureInc, Error, &
            DnuNew_Option=Work%Proposal(1,iBin), InuNew_Ortho_Option=Work%Proposal(2:4,iBin) )
        IF ( Error /= 0 ) THEN
          Reason = 'Proposal Minerbo pressure-increment calculation failed.'
          RETURN
        END IF
        Work%NativeStep(1,iBin)   = Work%PrimitiveStep(1,iBin) + DOT_PRODUCT( Beta, Work%PrimitiveStep(2:4,iBin) )
        Work%NativeStep(2:4,iBin) = Work%PrimitiveStep(2:4,iBin) + MATMUL( PressureInc, Beta )
      ELSE
        Work%NumberFactor(iBin)            = One
        Work%NativeDensityFactor(1,iBin)   = One
        Work%NativeDensityFactor(2:4,iBin) = Work%FluxRatio(:,iBin)
        Work%NativeStep(:,iBin)            = Work%PrimitiveStep(:,iBin)
      END IF
      Work%ProposalNative(:,iBin) = Work%NativeChange(:,iBin) + Work%NativeStep(:,iBin)
    END DO

    Work%PopulationCorrection = Zero
    CALL CorrectSpeciesNumberMoments &
      ( Stage, Work%Evaluation%Rates, Work%Evaluation%Point, Stage%dt, Stage%Cap, Work%NumberFactor, &
        Work%Relaxation, Work%Proposal(1,:), Work%ProposalNative(1,:), Work%ProposalDeparture, &
        Work, Work%PopulationCorrection, Error, Reason )
    IF ( Error /= 0 ) RETURN

    DO iBin = 1, Work%nBins
      IF ( Work%PopulationCorrection(iBin) == Zero ) CYCLE
      Work%PrimitiveStep(1,iBin)   = Work%PrimitiveStep(1,iBin)   + Work%PopulationCorrection(iBin)
      Work%PrimitiveStep(2:4,iBin) = Work%PrimitiveStep(2:4,iBin) + Work%FluxRatio(:,iBin) * Work%PopulationCorrection(iBin)
      Work%Proposal(1,iBin)        = Work%Proposal(1,iBin)        + Work%PopulationCorrection(iBin)
      Work%Proposal(2:4,iBin)      = Work%Proposal(2:4,iBin)      + Work%FluxRatio(:,iBin) * Work%PopulationCorrection(iBin)
      Work%ProposalDeparture(iBin) = Work%ProposalDeparture(iBin) + Work%PopulationCorrection(iBin)
      NativeCorr                   = Work%NativeDensityFactor(:,iBin) * Work%PopulationCorrection(iBin)
      Work%NativeStep(:,iBin)      = Work%NativeStep(:,iBin)      + NativeCorr
      Work%ProposalNative(:,iBin)  = Work%ProposalNative(:,iBin)  + NativeCorr
      IF ( Work%Proposal(1,iBin) == Zero ) THEN
        Work%Proposal(2:4,iBin)     = Zero
        Work%PrimitiveStep(:,iBin)  = -Work%PrimitiveBefore(:,iBin)
        Work%ProposalNative(:,iBin) = -Work%Incoming%Native(:,iBin)
        Work%NativeStep(:,iBin)     = Work%ProposalNative(:,iBin) - Work%NativeChange(:,iBin)
      END IF
      Work%ProposalChange(:,iBin) = Work%PhysicalState%Change(:,iBin) + Work%PrimitiveStep(:,iBin)
    END DO

    CALL CorrectSharedLeptonExchange &
      ( Stage, Work%Evaluation%Rates, Work%Evaluation%Point, Stage%dt, Stage%Cap, Work%NumberFactor, &
        Work%Residual%Radiation(1,:), Work%Proposal(1,:), Work%ProposalNative(1,:), Work%ProposalDeparture, &
        Work, Work%PopulationCorrection, FamilyChg, Error, Reason, &
        MuonResponse_Option=MuonResp, MuonChange_Option=Work%State(Work%FamilyOffset+2) )
    IF ( Error /= 0 ) RETURN

    NativeMom = Zero
    DensChg = Zero
    DensAfter = Zero
    DO iBin = 1, Work%nBins
      NativeCorr                  = Work%NativeDensityFactor(:,iBin) * Work%PopulationCorrection(iBin)
      Work%ProposalNative(:,iBin) = Work%ProposalNative(:,iBin) + NativeCorr
      Work%NativeStep(:,iBin)     = Work%NativeStep(:,iBin)     + NativeCorr
      IF ( Work%Proposal(1,iBin) + Work%PopulationCorrection(iBin) == Zero ) THEN
        Work%ProposalNative(:,iBin) = -Work%Incoming%Native(:,iBin)
        Work%NativeStep(2:4,iBin)   = Work%ProposalNative(2:4,iBin) - Work%NativeChange(2:4,iBin)
      END IF
      DensChg   = DensChg   + Stage%EnergyWeights(iBin) * ( Work%PrimitiveStep(1,iBin) + Work%PopulationCorrection(iBin) )
      DensAfter = DensAfter + Stage%EnergyWeights(iBin) * ( Work%Proposal(1,iBin)      + Work%PopulationCorrection(iBin) )
      NativeMom = NativeMom + Stage%EnergyWeights(iBin) * Work%NativeStep(2:4,iBin)
    END DO

    Work%MapValue(1:Work%FamilyOffset)                    = RESHAPE( Work%ProposalNative, [Work%FamilyOffset] )
    Work%MapValue(Work%FamilyOffset+1:Work%MomentumOffset)= FamilyChg(1:2)
    Work%MapValue(Work%MomentumOffset+1:Work%nVariables)  = Work%State(Work%MomentumOffset+1:Work%nVariables) &
      + ( NativeMom + Beta * DensChg - Work%Residual%Conservation(4:6) ) / ( One + DensAfter )
    DO iComp = 1, 3
      IF ( .NOT. Stage%ActiveMatter(iComp+3) ) Work%MapValue(Work%MomentumOffset+iComp) = Zero
    END DO
    Work%MapChange = Work%MapValue - Work%State
    Error = 0
    Reason = ''
  END SUBROUTINE FormConservedMap


  SUBROUTINE ComputeCappedRadiationLoss &
    ( NativeIncoming, DnuBefore, InuBefore, PressureBefore, Beta, TimeStep, DnuMax, &
      Production, NumberLoss, FluxLoss, DnuProposal, InuProposal, Error, &
      NativeResidual_Option, PrimitiveChange_Option )
    ! Frozen-coefficient positive capped-loss update (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)            :: NativeIncoming(4), DnuBefore, InuBefore(3), PressureBefore(3,3), Beta(3)
    REAL(DP), INTENT(in)            :: TimeStep, DnuMax, Production, NumberLoss, FluxLoss
    REAL(DP), INTENT(out)           :: DnuProposal, InuProposal(3)
    INTEGER,  INTENT(out)           :: Error
    REAL(DP), INTENT(in),  OPTIONAL :: NativeResidual_Option(4)
    REAL(DP), INTENT(out), OPTIONAL :: PrimitiveChange_Option(4)

    INTEGER  :: iComp
    REAL(DP) :: BetaNorm, FluxNorm, VelRel, NumRHS, FluxRHS(3), ImpNumLoss, ImpFluxLoss
    REAL(DP) :: CapFrac, CapFracChg, DensChg, NumChgRHS, CapDist

    Error = 1
    DnuProposal = Zero
    InuProposal = Zero
    IF ( PRESENT( NativeResidual_Option ) .NEQV. PRESENT( PrimitiveChange_Option ) ) RETURN
    IF ( .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    IF ( .NOT. ( Production >= Zero .AND. NumberLoss >= Zero .AND. FluxLoss >= NumberLoss ) ) RETURN
    CALL VectorNorm2_Kernel( 3, Beta, 1, BetaNorm )
    IF ( .NOT. ( BetaNorm < One ) ) RETURN

    Error = 2
    CALL VectorNorm2_Kernel( 3, NativeIncoming(2:4), 1, FluxNorm )
    IF ( .NOT. ( NativeIncoming(1) >= FluxNorm ) ) RETURN
    CALL VectorNorm2_Kernel( 3, InuBefore, 1, FluxNorm )
    IF ( .NOT. ( DnuBefore >= FluxNorm ) ) RETURN

    VelRel  = One / ( One + BetaNorm )
    NumRHS  = ( One - VelRel ) * DnuBefore + VelRel * ( NativeIncoming(1) - DOT_PRODUCT( Beta, InuBefore ) + TimeStep * Production )
    FluxRHS = ( One - VelRel ) * InuBefore + VelRel * ( NativeIncoming(2:4) - MATMUL( PressureBefore, Beta ) )
    ImpNumLoss  = VelRel * TimeStep * NumberLoss
    ImpFluxLoss = VelRel * TimeStep * FluxLoss

    Error = 3
    IF ( .NOT. ( NumRHS >= Zero ) ) RETURN
    IF ( NumRHS <= DnuMax * ( One + ImpNumLoss ) ) THEN
      DnuProposal = NumRHS / ( One + ImpNumLoss )
    ELSE
      DnuProposal = DnuMax + ( NumRHS - DnuMax * ( One + ImpNumLoss ) )
    END IF
    IF ( .NOT. IEEE_IS_FINITE( DnuProposal ) .OR. .NOT. ( DnuProposal >= Zero ) ) RETURN

    CapFrac     = MERGE( DnuMax / DnuProposal, One, DnuProposal > DnuMax )
    InuProposal = FluxRHS / ( One + ImpFluxLoss * CapFrac )
    DO iComp = 1, 3
      IF ( .NOT. IEEE_IS_FINITE( InuProposal(iComp) ) ) RETURN
    END DO
    CALL VectorNorm2_Kernel( 3, InuProposal, 1, FluxNorm )
    IF ( .NOT. ( DnuProposal >= FluxNorm ) ) RETURN

    IF ( PRESENT( NativeResidual_Option ) ) THEN
      NumChgRHS = -VelRel * NativeResidual_Option(1)
      CapDist   = DnuMax - DnuBefore
      IF ( DnuBefore <= DnuMax ) THEN
        DensChg = NumChgRHS / ( One + ImpNumLoss )
        IF ( DensChg > CapDist ) DensChg = CapDist + ( NumChgRHS - ( One + ImpNumLoss ) * CapDist )
      ELSE
        DensChg = NumChgRHS
        IF ( DensChg < CapDist ) DensChg = CapDist + ( NumChgRHS - CapDist ) / ( One + ImpNumLoss )
      END IF

      CapFracChg = Zero
      CapFrac = One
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

      PrimitiveChange_Option(1)   = DensChg
      PrimitiveChange_Option(2:4) = -VelRel * ( NativeResidual_Option(2:4) + TimeStep * FluxLoss * CapFracChg * InuBefore ) &
                                    / ( One + ImpFluxLoss * CapFrac )
      DO iComp = 1, 4
        IF ( .NOT. IEEE_IS_FINITE( PrimitiveChange_Option(iComp) ) ) RETURN
      END DO
    END IF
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

    LocC = ConstantValue
    LocL = LinearValue
    LocQ = QuadraticValue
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
      LocC = LocC / LocL
      LocQ = LocQ / LocL
      Disc = One - Four * LocQ * LocC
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
    ( nBins, ChargeSign, NumberWeights, NumberFactor, DnuProposal, NativeNumberChange, &
      Chi, Dnu_0, BinNumberWeight, TimeStep, DnuMax, Breakpoint, ChargeValue, ChargeSlope, &
      BreakpointBin, BreakpointAtCap, Error, Departure_Option, MaterialResponse_Option, MaterialChange_Option )
    ! Build sorted piecewise-affine lepton-charge constraint Q(lambda) for one family.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)           :: nBins
    REAL(DP), INTENT(in)           :: ChargeSign(nBins), NumberWeights(nBins), NumberFactor(nBins)
    REAL(DP), INTENT(in)           :: DnuProposal(nBins), NativeNumberChange(nBins), Chi(nBins), Dnu_0(nBins)
    REAL(DP), INTENT(in)           :: BinNumberWeight(nBins), TimeStep, DnuMax
    REAL(DP), INTENT(out)          :: Breakpoint(2*nBins+1), ChargeValue(2*nBins+1), ChargeSlope(2*nBins+2)
    INTEGER,  INTENT(out)          :: BreakpointBin(2*nBins+1)
    LOGICAL,  INTENT(out)          :: BreakpointAtCap(2*nBins+1)
    INTEGER,  INTENT(out)          :: Error
    REAL(DP), INTENT(in), OPTIONAL :: Departure_Option(nBins), MaterialResponse_Option, MaterialChange_Option

    INTEGER  :: nBreaks, iBin, iBreak, RefBreak
    REAL(DP) :: PopDir(nMaxStackBins), ActiveSlope(nMaxStackBins), PopBefore, PopAfter, PopChg, PopDep
    REAL(DP) :: ChgTerm, LossSlope, MinAbs, MatResp, ChgW, MatW

    Error   = 1
    nBreaks = 2 * nBins + 1
    IF ( nBins < 1 .OR. nBins > nMaxStackBins .OR. .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    DO iBin = 1, nBins
      IF ( ABS( ChargeSign(iBin) ) /= One .OR. NumberWeights(iBin) <= Zero .OR. NumberFactor(iBin) <= Zero ) RETURN
      IF ( BinNumberWeight(iBin) < Zero .OR. DnuProposal(iBin) < Zero .OR. Chi(iBin) < Zero ) RETURN
    END DO

    MatResp = Zero
    ChgW = One
    MatW = Zero
    IF ( PRESENT( MaterialResponse_Option ) .NEQV. PRESENT( MaterialChange_Option ) ) RETURN
    IF ( PRESENT( MaterialResponse_Option ) ) THEN
      IF ( MaterialResponse_Option < Zero ) RETURN
      MatResp = MaterialResponse_Option
      ChgW    = One / ( One + MatResp )
      MatW    = MatResp / ( One + MatResp )
    END IF

    Error = 3
    DO iBin = 1, nBins
      IF ( BinNumberWeight(iBin) == Zero ) THEN
        PopDir(iBin) = Zero
        Breakpoint(2*iBin-1:2*iBin) = Zero
        BreakpointBin(2*iBin-1:2*iBin) = 0
        BreakpointAtCap(2*iBin-1:2*iBin) = .FALSE.
        CYCLE
      END IF
      PopDir(iBin) = ChargeSign(iBin) * ( BinNumberWeight(iBin) / NumberWeights(iBin) ) / NumberFactor(iBin)
      IF ( .NOT. IEEE_IS_FINITE( PopDir(iBin) ) .OR. PopDir(iBin) == Zero ) RETURN
      Breakpoint(2*iBin-1) = -DnuProposal(iBin) / PopDir(iBin)
      Breakpoint(2*iBin)   = ( DnuMax - DnuProposal(iBin) ) / PopDir(iBin)
      BreakpointBin(2*iBin-1:2*iBin) = iBin
      BreakpointAtCap(2*iBin-1) = .FALSE.
      BreakpointAtCap(2*iBin) = .TRUE.
    END DO
    Breakpoint(nBreaks) = Zero
    BreakpointBin(nBreaks) = 0
    BreakpointAtCap(nBreaks) = .FALSE.
    DO iBreak = 1, nBreaks
      IF ( .NOT. IEEE_IS_FINITE( Breakpoint(iBreak) ) ) RETURN
    END DO

    CALL SortBreakpoints( nBreaks, Breakpoint, BreakpointBin, BreakpointAtCap )

    ActiveSlope(1:nBins) = Zero
    DO iBin = 1, nBins
      IF ( ChargeSign(iBin) < Zero ) ActiveSlope(iBin) = BinNumberWeight(iBin)
    END DO
    ChargeSlope(1) = SUM( ActiveSlope(1:nBins) )
    DO iBreak = 1, nBreaks
      iBin = BreakpointBin(iBreak)
      IF ( iBin == 0 ) THEN
        ChargeSlope(iBreak+1) = ChargeSlope(iBreak)
        CYCLE
      END IF
      LossSlope = TimeStep * Chi(iBin) * ( BinNumberWeight(iBin) / NumberFactor(iBin) )
      IF ( MatResp > Zero ) LossSlope = ChgW * LossSlope
      IF ( BreakpointAtCap(iBreak) ) THEN
        ActiveSlope(iBin) = BinNumberWeight(iBin) + MERGE( LossSlope, Zero, ChargeSign(iBin) < Zero )
      ELSE
        ActiveSlope(iBin) = MERGE( BinNumberWeight(iBin) + LossSlope, Zero, ChargeSign(iBin) > Zero )
      END IF
      ChargeSlope(iBreak+1) = SUM( ActiveSlope(1:nBins) )
    END DO

    RefBreak = 1
    MinAbs = ABS( Breakpoint(1) )
    DO iBreak = 2, nBreaks
      IF ( ABS( Breakpoint(iBreak) ) < MinAbs ) THEN
        MinAbs = ABS( Breakpoint(iBreak) )
        RefBreak = iBreak
      END IF
    END DO

    ChargeValue(RefBreak) = Zero
    DO iBin = 1, nBins
      PopChg    = MAX( -DnuProposal(iBin), PopDir(iBin) * Breakpoint(RefBreak) )
      PopBefore = DnuProposal(iBin) + PopChg
      PopAfter  = MIN( DnuMax, PopBefore )
      PopDep    = PopAfter - Dnu_0(iBin)
      IF ( PRESENT( Departure_Option ) ) THEN
        IF ( PopBefore > Zero .AND. PopBefore < DnuMax ) PopDep = Departure_Option(iBin) + PopChg
      END IF
      IF ( MatResp > Zero ) THEN
        ChgTerm = NativeNumberChange(iBin) + NumberFactor(iBin) * PopChg + ChgW * ( TimeStep * Chi(iBin) * PopDep )
      ELSE
        ChgTerm = NativeNumberChange(iBin) + NumberFactor(iBin) * PopChg + TimeStep * Chi(iBin) * PopDep
      END IF
      ChargeValue(RefBreak) = ChargeValue(RefBreak) + ChargeSign(iBin) * NumberWeights(iBin) * ChgTerm
    END DO
    IF ( MatResp > Zero ) ChargeValue(RefBreak) = ChargeValue(RefBreak) - MatW * MaterialChange_Option

    DO iBreak = RefBreak + 1, nBreaks
      ChargeValue(iBreak) = ChargeValue(iBreak-1) + ChargeSlope(iBreak) * ( Breakpoint(iBreak) - Breakpoint(iBreak-1) )
    END DO
    DO iBreak = RefBreak - 1, 1, -1
      ChargeValue(iBreak) = ChargeValue(iBreak+1) - ChargeSlope(iBreak+1) * ( Breakpoint(iBreak+1) - Breakpoint(iBreak) )
    END DO

    DO iBreak = 1, nBreaks
      IF ( .NOT. IEEE_IS_FINITE( ChargeValue(iBreak) ) ) RETURN
    END DO
    DO iBreak = 1, nBreaks + 1
      IF ( .NOT. IEEE_IS_FINITE( ChargeSlope(iBreak) ) .OR. ChargeSlope(iBreak) < Zero ) RETURN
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
      PVal = Breakpoint(Parent)
      PBin = BreakpointBin(Parent)
      PCap = BreakpointAtCap(Parent)
      DO WHILE ( 2 * Parent <= nBreaks )
        Child = 2 * Parent
        IF ( Child < nBreaks ) THEN
          IF ( Breakpoint(Child) < Breakpoint(Child+1) ) Child = Child + 1
        END IF
        IF ( PVal >= Breakpoint(Child) ) EXIT
        Breakpoint(Parent) = Breakpoint(Child)
        BreakpointBin(Parent) = BreakpointBin(Child)
        BreakpointAtCap(Parent) = BreakpointAtCap(Child)
        Parent = Child
      END DO
      Breakpoint(Parent) = PVal
      BreakpointBin(Parent) = PBin
      BreakpointAtCap(Parent) = PCap
    END DO

    DO iEnd = nBreaks, 2, -1
      SwapVal = Breakpoint(1)
      SwapBin = BreakpointBin(1)
      SwapCap = BreakpointAtCap(1)
      Breakpoint(1) = Breakpoint(iEnd)
      BreakpointBin(1) = BreakpointBin(iEnd)
      BreakpointAtCap(1) = BreakpointAtCap(iEnd)
      Breakpoint(iEnd) = SwapVal
      BreakpointBin(iEnd) = SwapBin
      BreakpointAtCap(iEnd) = SwapCap
      Parent = 1
      PVal = Breakpoint(1)
      PBin = BreakpointBin(1)
      PCap = BreakpointAtCap(1)
      DO WHILE ( 2 * Parent <= iEnd - 1 )
        Child = 2 * Parent
        IF ( Child < iEnd - 1 ) THEN
          IF ( Breakpoint(Child) < Breakpoint(Child+1) ) Child = Child + 1
        END IF
        IF ( PVal >= Breakpoint(Child) ) EXIT
        Breakpoint(Parent) = Breakpoint(Child)
        BreakpointBin(Parent) = BreakpointBin(Child)
        BreakpointAtCap(Parent) = BreakpointAtCap(Child)
        Parent = Child
      END DO
      Breakpoint(Parent) = PVal
      BreakpointBin(Parent) = PBin
      BreakpointAtCap(Parent) = PCap
    END DO
  END SUBROUTINE SortBreakpoints


  SUBROUTINE InvertLeptonChargePath &
    ( nBreaks, Breakpoint, ChargeValue, ChargeSlope, RequestedCharge, &
      ChargeParameter, InverseSlope, Piece, Error, Increasing_Option )
    ! Algebraic inversion of monotone piecewise-affine charge path Q(lambda).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)           :: nBreaks
    REAL(DP), INTENT(in)           :: Breakpoint(nBreaks), ChargeValue(nBreaks), ChargeSlope(nBreaks+1), RequestedCharge
    REAL(DP), INTENT(out)          :: ChargeParameter, InverseSlope
    INTEGER,  INTENT(out)          :: Piece, Error
    LOGICAL,  INTENT(in), OPTIONAL :: Increasing_Option

    LOGICAL :: Incr
    INTEGER :: Lo, Hi, Mid, RefBreak

    Error = 1
    Piece = 0
    ChargeParameter = Zero
    InverseSlope = Zero
    IF ( nBreaks < 1 ) RETURN
    Incr = .TRUE.
    IF ( PRESENT( Increasing_Option ) ) Incr = Increasing_Option

    Lo = 0
    Hi = nBreaks + 1
    DO WHILE ( Hi - Lo > 1 )
      Mid = Lo + ( Hi - Lo ) / 2
      IF ( ChargeValue(Mid) < RequestedCharge .OR. ( Incr .AND. ChargeValue(Mid) == RequestedCharge ) ) THEN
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
    IF ( .NOT. IEEE_IS_FINITE( ChargeParameter ) .OR. .NOT. IEEE_IS_FINITE( InverseSlope ) ) RETURN
    Error = 0
  END SUBROUTINE InvertLeptonChargePath


  SUBROUTINE CorrectSpeciesNumberMoments &
    ( Stage, Rates, Point, TimeStep, DnuMax, NumberFactor, NumberLoss, &
      DnuProposal, NativeNumberChange, ProposalDeparture, Work, PopulationCorrection, Error, Reason )
    ! Bounded species-resolved 2x2 / EmAb-free quadratic number-moment correction.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(CollisionRatesType),          INTENT(in)    :: Rates
    TYPE(CollisionPointType),          INTENT(in)    :: Point
    REAL(DP),                          INTENT(in)    :: TimeStep, DnuMax
    REAL(DP),                          INTENT(in)    :: NumberFactor(:), NumberLoss(:), DnuProposal(:)
    REAL(DP),                          INTENT(in)    :: NativeNumberChange(:), ProposalDeparture(:)
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    REAL(DP),                          INTENT(inout) :: PopulationCorrection(:)
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason

    INTEGER  :: iGrp, iLoc, iBin, iS, iPart, iPair, iFlav, iCh, iF, iSlot
    INTEGER  :: nE, nS, iFirst, iLast, iE1, iE2, iS1, iS2, iA, iB, SpIdx(2), LocSlot
    LOGICAL  :: StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, HasFamPair, StB
    REAL(DP) :: RelWeight(nMaxSpecies), NumConst, NumLin, NumQuad
    REAL(DP) :: StepSign, MaxChg, BoundDist, RootFrac, NextConstr
    REAL(DP) :: Gain, Loss, Curr, LinCurr, QuadCurr, PopA, PopB, VacA, VacB, ChgA, ChgB
    REAL(DP) :: TB, VB, DepB, ConstV, LinV, QuadV, UpdDens
    REAL(DP) :: FamW(2), SpRes(2), NatSlope(2), EmAbSlope(2), PairSlope(2), FlavSlope(2)
    REAL(DP) :: BaseSlope(2), ColScale(2), BaseFrac(2), PairFrac(2), ScaledDet, SpStep(2)

    Error = 0
    Reason = ''
    nE = Stage%nEnergy
    nS = Stage%nSpecies

    DO iGrp = 1, Work%nGroups
      IF ( .NOT. Work%GroupHasPair(iGrp) ) CYCLE
      StiffLoss = .FALSE.
      HasEmAb = .FALSE.
      HasFlav = Work%GroupHasFlavor(iGrp)

      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          IF ( TimeStep * NumberLoss(iBin) > One ) StiffLoss = .TRUE.
          IF ( Rates%Chi(iBin) > Zero ) HasEmAb = .TRUE.
        END DO
      END DO
      IF ( .NOT. StiffLoss ) CYCLE

      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Work%DensityBefore(iBin)    = DnuProposal(iBin) + PopulationCorrection(iBin)
          Work%CappedPopulation(iBin) = MIN( DnuMax, Work%DensityBefore(iBin) )
          Work%CappedDeparture(iBin)  = ProposalDeparture(iBin) + PopulationCorrection(iBin)
          IF ( Work%DensityBefore(iBin) <= Zero )   Work%CappedDeparture(iBin) = -Point%TargetValues(iBin)
          IF ( Work%DensityBefore(iBin) >= DnuMax ) Work%CappedDeparture(iBin) = DnuMax - Point%TargetValues(iBin)
          Work%InSterbenz(iBin) = InSterbenzInterval( Work%CappedPopulation(iBin), Point%TargetValues(iBin) )
        END DO
      END DO

      IF ( HasEmAb .OR. HasFlav ) THEN
        DO iF = 1, nS / 2
          SpIdx = [ 2 * iF - 1, 2 * iF ]
          StiffFam = .FALSE.
          FamW = Zero
          DO iSlot = 1, 2
            IF ( Work%SpeciesGroup(SpIdx(iSlot)) /= iGrp ) CYCLE
            DO iBin = (SpIdx(iSlot) - 1) * nE + 1, SpIdx(iSlot) * nE
              IF ( TimeStep * NumberLoss(iBin) > One ) StiffFam = .TRUE.
              Work%Direction(iBin) = Zero
              IF ( Work%DensityBefore(iBin) > Zero .AND. Work%DensityBefore(iBin) < DnuMax ) &
                Work%Direction(iBin) = Work%DensityBefore(iBin) * ( DnuMax - Work%DensityBefore(iBin) )
              FamW(iSlot) = FamW(iSlot) + Stage%NumberWeights(iBin) * NumberFactor(iBin) * Work%Direction(iBin)
            END DO
          END DO
          IF ( .NOT. StiffFam .OR. ALL( FamW <= Zero ) ) CYCLE

          SpRes = Zero
          NatSlope = Zero
          EmAbSlope = Zero
          PairSlope = Zero
          FlavSlope = Zero
          DO iSlot = 1, 2
            IF ( Work%SpeciesGroup(SpIdx(iSlot)) /= iGrp ) CYCLE
            DO iBin = (SpIdx(iSlot) - 1) * nE + 1, SpIdx(iSlot) * nE
              IF ( FamW(iSlot) > Zero ) THEN
                Work%Direction(iBin) = Work%Direction(iBin) / FamW(iSlot)
              ELSE
                Work%Direction(iBin) = Zero
              END IF
              SpRes(iSlot) = SpRes(iSlot) + Stage%NumberWeights(iBin) * ( NativeNumberChange(iBin) &
                + NumberFactor(iBin) * PopulationCorrection(iBin) + TimeStep * Rates%Chi(iBin) * Work%CappedDeparture(iBin) )
              NatSlope(iSlot)  = NatSlope(iSlot)  + Stage%NumberWeights(iBin) * NumberFactor(iBin) * Work%Direction(iBin)
              EmAbSlope(iSlot) = EmAbSlope(iSlot) + Stage%NumberWeights(iBin) * TimeStep * Rates%Chi(iBin) * Work%Direction(iBin)
            END DO
          END DO

          HasFamPair = .FALSE.
          IF ( Work%SpeciesGroup(SpIdx(1)) == iGrp ) THEN
            iS1 = SpIdx(1)
            iS2 = SpIdx(2)
            IF ( Rates%HasCombinedRates ) THEN
              IF ( Rates%HasAnyPair ) THEN
                HasFamPair = .TRUE.
                DO iE2 = 1, nE
                  iB = (iS2 - 1) * nE + iE2
                  PopB = Work%CappedPopulation(iB)
                  VacB = One - PopB
                  TB = Point%TargetValues(iB)
                  VB = Point%Vacancies(iB)
                  DepB = Work%CappedDeparture(iB)
                  StB = Work%InSterbenz(iB)
                  DO iE1 = 1, nE
                    iA = (iS1 - 1) * nE + iE1
                    PopA = Work%CappedPopulation(iA)
                    VacA = One - PopA
                    Gain = Rates%TotalPairGain(iE1,iE2,iF)
                    Loss = Rates%TotalPairLoss(iE1,iE2,iF)
                    Curr = ComputeReactionCurrent( .TRUE., Work%InSterbenz(iA) .AND. StB, Gain, Loss, &
                      Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                      Work%CappedDeparture(iA), DepB )
                    SpRes(1)     = SpRes(1)     - TimeStep * Curr
                    SpRes(2)     = SpRes(2)     - TimeStep * Curr
                    PairSlope(1) = PairSlope(1) + TimeStep * ( Gain * VacB + Loss * PopB ) * Work%Direction(iA)
                    PairSlope(2) = PairSlope(2) + TimeStep * ( Gain * VacA + Loss * PopA ) * Work%Direction(iB)
                  END DO
                END DO
              END IF
            ELSE
              DO iPair = 1, nPairProcesses
                IF ( .NOT. Stage%Enabled(PairProcessIDOf(iPair)) ) CYCLE
                HasFamPair = .TRUE.
                DO iE2 = 1, nE
                  iB = (iS2 - 1) * nE + iE2
                  PopB = Work%CappedPopulation(iB)
                  VacB = One - PopB
                  TB = Point%TargetValues(iB)
                  VB = Point%Vacancies(iB)
                  DepB = Work%CappedDeparture(iB)
                  StB = Work%InSterbenz(iB)
                  DO iE1 = 1, nE
                    iA = (iS1 - 1) * nE + iE1
                    PopA = Work%CappedPopulation(iA)
                    VacA = One - PopA
                    Gain = Rates%PairGain(iE1,iE2,iF,iPair)
                    Loss = Rates%PairLoss(iE1,iE2,iF,iPair)
                    Curr = ComputeReactionCurrent( .TRUE., Work%InSterbenz(iA) .AND. StB, Gain, Loss, &
                      Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                      Work%CappedDeparture(iA), DepB )
                    SpRes(1)     = SpRes(1)     - TimeStep * Curr
                    SpRes(2)     = SpRes(2)     - TimeStep * Curr
                    PairSlope(1) = PairSlope(1) + TimeStep * ( Gain * VacB + Loss * PopB ) * Work%Direction(iA)
                    PairSlope(2) = PairSlope(2) + TimeStep * ( Gain * VacA + Loss * PopA ) * Work%Direction(iB)
                  END DO
                END DO
              END DO
            END IF
          END IF

          IF ( Stage%Enabled(iProc_IMD) .AND. iF <= 2 ) THEN
            DO iCh = 1, 2
              iS1 = iCh
              iS2 = 5 - iCh
              IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
              HasFamPair = .TRUE.
              LocSlot    = MERGE( iCh, 3 - iCh, iF == 1 )
              DO iE2 = 1, nE
                iB = (iS2 - 1) * nE + iE2
                PopB = Work%CappedPopulation(iB)
                VacB = One - PopB
                TB = Point%TargetValues(iB)
                VB = Point%Vacancies(iB)
                DepB = Work%CappedDeparture(iB)
                StB = Work%InSterbenz(iB)
                DO iE1 = 1, nE
                  iA = (iS1 - 1) * nE + iE1
                  PopA = Work%CappedPopulation(iA)
                  VacA = One - PopA
                  Gain = Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD)
                  Loss = Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD)
                  Curr = ComputeReactionCurrent( .TRUE., Work%InSterbenz(iA) .AND. StB, Gain, Loss, &
                    Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, Work%CappedDeparture(iA), DepB )
                  SpRes(LocSlot) = SpRes(LocSlot) - TimeStep * Curr
                  IF ( iF == 1 ) THEN
                    FlavSlope(LocSlot) = FlavSlope(LocSlot) + TimeStep * ( Gain * VacB + Loss * PopB ) * Work%Direction(iA)
                  ELSE
                    FlavSlope(LocSlot) = FlavSlope(LocSlot) + TimeStep * ( Gain * VacA + Loss * PopA ) * Work%Direction(iB)
                  END IF
                END DO
              END DO
            END DO
          END IF
          IF ( .NOT. HasFamPair ) CYCLE

          IF ( iF <= 2 ) THEN
            IF ( Rates%HasCombinedRates ) THEN
              IF ( Rates%HasAnyFlavScat ) THEN
                DO iCh = 1, 2
                  iS1 = iCh
                  iS2 = iCh + 2
                  IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
                  DO iE2 = 1, nE
                    iB = (iS2 - 1) * nE + iE2
                    PopB = Work%CappedPopulation(iB)
                    VacB = One - PopB
                    TB = Point%TargetValues(iB)
                    VB = Point%Vacancies(iB)
                    DepB = Work%CappedDeparture(iB)
                    StB = Work%InSterbenz(iB)
                    DO iE1 = 1, nE
                      iA = (iS1 - 1) * nE + iE1
                      PopA = Work%CappedPopulation(iA)
                      VacA = One - PopA
                      Gain = Rates%TotalFlavScatGain(iE1,iE2,iCh)
                      Loss = Rates%TotalFlavScatLoss(iE1,iE2,iCh)
                      Curr = ComputeReactionCurrent( .FALSE., Work%InSterbenz(iA) .AND. StB, Gain, Loss, &
                        Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                        Work%CappedDeparture(iA), DepB )
                      IF ( iF == 1 ) THEN
                        SpRes(iCh)     = SpRes(iCh)     - TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * PopB + Loss * VacB ) * Work%Direction(iA)
                      ELSE
                        SpRes(iCh)     = SpRes(iCh)     + TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * VacA + Loss * PopA ) * Work%Direction(iB)
                      END IF
                    END DO
                  END DO
                END DO
              END IF
            ELSE
              DO iFlav = 1, 2
                IF ( .NOT. Stage%Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
                DO iCh = 1, 2
                  iS1 = iCh
                  iS2 = iCh + 2
                  IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
                  DO iE2 = 1, nE
                    iB = (iS2 - 1) * nE + iE2
                    PopB = Work%CappedPopulation(iB)
                    VacB = One - PopB
                    TB = Point%TargetValues(iB)
                    VB = Point%Vacancies(iB)
                    DepB = Work%CappedDeparture(iB)
                    StB = Work%InSterbenz(iB)
                    DO iE1 = 1, nE
                      iA = (iS1 - 1) * nE + iE1
                      PopA = Work%CappedPopulation(iA)
                      VacA = One - PopA
                      Gain = Rates%FlavorGain(iE1,iE2,iCh,iFlav)
                      Loss = Rates%FlavorLoss(iE1,iE2,iCh,iFlav)
                      Curr = ComputeReactionCurrent( .FALSE., Work%InSterbenz(iA) .AND. StB, Gain, Loss, &
                        Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                        Work%CappedDeparture(iA), DepB )
                      IF ( iF == 1 ) THEN
                        SpRes(iCh)     = SpRes(iCh)     - TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * PopB + Loss * VacB ) * Work%Direction(iA)
                      ELSE
                        SpRes(iCh)     = SpRes(iCh)     + TimeStep * Curr
                        FlavSlope(iCh) = FlavSlope(iCh) + TimeStep * ( Gain * VacA + Loss * PopA ) * Work%Direction(iB)
                      END IF
                    END DO
                  END DO
                END DO
              END DO
            END IF
          END IF

          DO iSlot = 1, 2
            IF ( FamW(iSlot) <= Zero ) THEN
              BaseSlope(iSlot) = One
              PairSlope(iSlot) = Zero
              SpRes(iSlot) = Zero
            ELSE
              BaseSlope(iSlot) = NatSlope(iSlot) + EmAbSlope(iSlot) + FlavSlope(iSlot)
            END IF
          END DO

          ColScale = BaseSlope + PairSlope
          Error = 2
          Reason = 'Invalid species-resolved number moment system.'
          IF ( .NOT. ALL( IEEE_IS_FINITE( ColScale ) ) .OR. ANY( ColScale <= Zero ) &
               .OR. .NOT. ALL( IEEE_IS_FINITE( SpRes ) ) ) RETURN
          BaseFrac  = BaseSlope / ColScale
          PairFrac = PairSlope / ColScale
          ScaledDet = BaseFrac(1) * BaseFrac(2) + BaseFrac(1) * PairFrac(2) + BaseFrac(2) * PairFrac(1)
          IF ( .NOT. IEEE_IS_FINITE( ScaledDet ) .OR. ScaledDet <= Zero ) RETURN
          SpStep(1) = ( ( -SpRes(1) + PairFrac(2) * SpRes(2) ) / ScaledDet ) / ColScale(1)
          SpStep(2) = ( ( -SpRes(2) + PairFrac(1) * SpRes(1) ) / ScaledDet ) / ColScale(2)
          IF ( .NOT. ALL( IEEE_IS_FINITE( SpStep ) ) ) RETURN

          DO iSlot = 1, 2
            IF ( FamW(iSlot) <= Zero .OR. SpStep(iSlot) == Zero ) CYCLE
            StepSign = MERGE( -One, One, SpStep(iSlot) < Zero )
            MaxChg   = ABS( SpStep(iSlot) )
            iFirst   = (SpIdx(iSlot) - 1) * nE + 1
            iLast = SpIdx(iSlot) * nE
            DO iBin = iFirst, iLast
              IF ( Work%Direction(iBin) > Zero ) THEN
                BoundDist = MERGE( Work%DensityBefore(iBin), DnuMax - Work%DensityBefore(iBin), StepSign < Zero )
                IF ( BoundDist / HUGE( One ) <= Work%Direction(iBin) ) MaxChg = MIN( MaxChg, BoundDist / Work%Direction(iBin) )
              END IF
            END DO
            IF ( MaxChg == Zero ) CYCLE
            SpStep(iSlot) = StepSign * MaxChg
            DO iBin = iFirst, iLast
              IF ( Work%Direction(iBin) > Zero ) THEN
                Work%DensityChange(iBin) = SpStep(iSlot) * Work%Direction(iBin)
                UpdDens                  = Work%DensityBefore(iBin) + Work%DensityChange(iBin)
                IF ( UpdDens <= Zero )   Work%DensityChange(iBin) = -Work%DensityBefore(iBin)
                IF ( UpdDens >= DnuMax ) Work%DensityChange(iBin) = DnuMax - Work%DensityBefore(iBin)
                PopulationCorrection(iBin) = PopulationCorrection(iBin) + Work%DensityChange(iBin)
              END IF
            END DO
          END DO
          Error = 0
        END DO
        CYCLE
      END IF

      ! EmAb-free, flavor-isolated group: charge-neutral bounded quadratic.
      RelWeight = Zero
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Work%Direction(iBin) = Zero
          IF ( Work%DensityBefore(iBin) > Zero .AND. Work%DensityBefore(iBin) < DnuMax ) &
            Work%Direction(iBin) = Work%DensityBefore(iBin) * ( DnuMax - Work%DensityBefore(iBin) )
          RelWeight(iS) = RelWeight(iS) + Stage%NumberWeights(iBin) * NumberFactor(iBin) * Work%Direction(iBin)
        END DO
      END DO

      HaveDir = .FALSE.
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS    = Work%GroupSpecies(iLoc, iGrp)
        iPart = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
        DO iBin = (iS - 1) * nE + 1, iS * nE
          IF ( RelWeight(iS) > Zero .AND. RelWeight(iPart) > Zero ) THEN
            Work%Direction(iBin) = Work%Direction(iBin) / RelWeight(iS)
          ELSE
            Work%Direction(iBin) = Zero
          END IF
          IF ( Work%Direction(iBin) > Zero ) HaveDir = .TRUE.
        END DO
      END DO
      IF ( .NOT. HaveDir ) CYCLE

      NumConst = Zero
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          NumConst = NumConst + Stage%NumberWeights(iBin) * ( NativeNumberChange(iBin) &
            + NumberFactor(iBin) * PopulationCorrection(iBin) + TimeStep * Rates%Chi(iBin) * Work%CappedDeparture(iBin) )
        END DO
      END DO

      DO iF = 1, nS / 2
        iS1 = 2 * iF - 1
        iS2 = 2 * iF
        IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
        IF ( Rates%HasCombinedRates ) THEN
          IF ( .NOT. Rates%HasAnyPair ) CYCLE
          DO iE2 = 1, nE
            iB = (iS2 - 1) * nE + iE2
            PopB = Work%CappedPopulation(iB)
            VacB = One - PopB
            TB = Point%TargetValues(iB)
            VB = Point%Vacancies(iB)
            DepB = Work%CappedDeparture(iB)
            StB = Work%InSterbenz(iB)
            DO iE1 = 1, nE
              iA = (iS1 - 1) * nE + iE1
              PopA = Work%CappedPopulation(iA)
              VacA = One - PopA
              Curr = ComputeReactionCurrent( .TRUE., Work%InSterbenz(iA) .AND. StB, &
                Rates%TotalPairGain(iE1,iE2,iF), Rates%TotalPairLoss(iE1,iE2,iF), &
                Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                Work%CappedDeparture(iA), DepB )
              NumConst = NumConst - Two * TimeStep * Curr
            END DO
          END DO
        ELSE
          DO iPair = 1, nPairProcesses
            IF ( .NOT. Stage%Enabled(PairProcessIDOf(iPair)) ) CYCLE
            DO iE2 = 1, nE
              iB = (iS2 - 1) * nE + iE2
              PopB = Work%CappedPopulation(iB)
              VacB = One - PopB
              TB = Point%TargetValues(iB)
              VB = Point%Vacancies(iB)
              DepB = Work%CappedDeparture(iB)
              StB = Work%InSterbenz(iB)
              DO iE1 = 1, nE
                iA = (iS1 - 1) * nE + iE1
                PopA = Work%CappedPopulation(iA)
                VacA = One - PopA
                Curr = ComputeReactionCurrent( .TRUE., Work%InSterbenz(iA) .AND. StB, &
                  Rates%PairGain(iE1,iE2,iF,iPair), Rates%PairLoss(iE1,iE2,iF,iPair), &
                  Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                  Work%CappedDeparture(iA), DepB )
                NumConst = NumConst - Two * TimeStep * Curr
              END DO
            END DO
          END DO
        END IF
      END DO
      IF ( NumConst == Zero ) CYCLE

      StepSign = MERGE( -One, One, NumConst > Zero )
      MaxChg   = HUGE( One )
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          IF ( Work%Direction(iBin) > Zero ) THEN
            BoundDist = MERGE( Work%DensityBefore(iBin), DnuMax - Work%DensityBefore(iBin), StepSign < Zero )
            IF ( BoundDist / HUGE( One ) <= Work%Direction(iBin) ) MaxChg = MIN( MaxChg, BoundDist / Work%Direction(iBin) )
          END IF
        END DO
      END DO
      IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) CYCLE

      NumLin = Zero
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Work%DensityChange(iBin) = StepSign * MaxChg * Work%Direction(iBin)
          NumLin = NumLin + Stage%NumberWeights(iBin) * ( NumberFactor(iBin) + TimeStep * Rates%Chi(iBin) ) &
            * Work%DensityChange(iBin)
        END DO
      END DO

      NumQuad = Zero
      DO iF = 1, nS / 2
        iS1 = 2 * iF - 1
        iS2 = 2 * iF
        IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
        IF ( Rates%HasCombinedRates ) THEN
          IF ( .NOT. Rates%HasAnyPair ) CYCLE
          DO iE2 = 1, nE
            iB = (iS2 - 1) * nE + iE2
            PopB = Work%CappedPopulation(iB)
            VacB = One - PopB
            ChgB = Work%DensityChange(iB)
            DO iE1 = 1, nE
              iA = (iS1 - 1) * nE + iE1
              PopA = Work%CappedPopulation(iA)
              VacA = One - PopA
              ChgA = Work%DensityChange(iA)
              Gain = Rates%TotalPairGain(iE1,iE2,iF)
              Loss = Rates%TotalPairLoss(iE1,iE2,iF)
              LinCurr  = -( Gain * VacB + Loss * PopB ) * ChgA - ( Gain * VacA + Loss * PopA ) * ChgB
              QuadCurr = ( Gain - Loss ) * ChgA * ChgB
              NumLin   = NumLin  - Two * TimeStep * LinCurr
              NumQuad  = NumQuad - Two * TimeStep * QuadCurr
            END DO
          END DO
        ELSE
          DO iPair = 1, nPairProcesses
            IF ( .NOT. Stage%Enabled(PairProcessIDOf(iPair)) ) CYCLE
            DO iE2 = 1, nE
              iB = (iS2 - 1) * nE + iE2
              PopB = Work%CappedPopulation(iB)
              VacB = One - PopB
              ChgB = Work%DensityChange(iB)
              DO iE1 = 1, nE
                iA = (iS1 - 1) * nE + iE1
                PopA = Work%CappedPopulation(iA)
                VacA = One - PopA
                ChgA = Work%DensityChange(iA)
                Gain = Rates%PairGain(iE1,iE2,iF,iPair)
                Loss = Rates%PairLoss(iE1,iE2,iF,iPair)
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
      LinV = StepSign * NumLin
      QuadV = StepSign * NumQuad
      Error = 2
      Reason = 'Invalid bounded total-number moment polynomial.'
      IF ( .NOT. IEEE_IS_FINITE( ConstV ) .OR. .NOT. IEEE_IS_FINITE( LinV ) .OR. .NOT. IEEE_IS_FINITE( QuadV ) ) RETURN
      IF ( ConstV > Zero .OR. LinV <= Zero ) RETURN

      NextConstr = ConstV + LinV + QuadV
      RootFrac = One
      IF ( NextConstr > Zero ) THEN
        CALL SolveMonotoneChargeQuadratic( ConstV, LinV, QuadV, RootFrac, Error )
        IF ( Error /= 0 ) THEN
          Reason = 'Total-number quadratic failed its bounded physical interval.'
          RETURN
        END IF
      END IF
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Work%DensityChange(iBin) = RootFrac * Work%DensityChange(iBin)
          IF ( Work%Direction(iBin) > Zero ) THEN
            UpdDens = Work%DensityBefore(iBin) + Work%DensityChange(iBin)
            IF ( UpdDens <= Zero )   Work%DensityChange(iBin) = -Work%DensityBefore(iBin)
            IF ( UpdDens >= DnuMax ) Work%DensityChange(iBin) = DnuMax - Work%DensityBefore(iBin)
          END IF
          PopulationCorrection(iBin) = PopulationCorrection(iBin) + Work%DensityChange(iBin)
        END DO
      END DO
      Error = 0
    END DO
    Reason = ''
  END SUBROUTINE CorrectSpeciesNumberMoments


  SUBROUTINE CorrectSharedLeptonExchange &
    ( Stage, Rates, Point, TimeStep, DnuMax, NumberFactor, NumberResidual, &
      DnuProposal, NativeNumberChange, ProposalDeparture, Work, PopulationCorrection, &
      FamilyChange, Error, Reason, MuonResponse_Option, MuonChange_Option )
    ! Enforce frozen family lepton-charge balance across all reaction groups and
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! uncoupled EmAb-only bins via piecewise-affine/quadratic algebraic inversion.
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(CollisionRatesType),          INTENT(in)    :: Rates
    TYPE(CollisionPointType),          INTENT(in)    :: Point
    REAL(DP),                          INTENT(in)    :: TimeStep, DnuMax
    REAL(DP),                          INTENT(in)    :: NumberFactor(:), NumberResidual(:), DnuProposal(:)
    REAL(DP),                          INTENT(in)    :: NativeNumberChange(:), ProposalDeparture(:)
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    REAL(DP),                          INTENT(out)   :: PopulationCorrection(:), FamilyChange(3)
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason
    REAL(DP), OPTIONAL,                INTENT(in)    :: MuonResponse_Option(2), MuonChange_Option

    INTEGER  :: nE, nBins, iGrp, iLoc, iS, iBin, iF, iFlav, iCh, iE1, iE2, nBreaks, Piece
    INTEGER  :: FamCnt(nTotalFamilies), SingleBreakBin(3)
    INTEGER  :: nB1, nB2, i1, i2, s1, s2, nCandBrk, nFinBrk, iLo, iHi, iMid
    LOGICAL  :: HasFlav, FoundRoot, FlavOvfl, SingleBreakCap(3), Have1, Have2, Pick1
    REAL(DP) :: MuonResp(2), MuonChg, TotMuonResp, MuonChgFac, FlavSrcW, MuonSrcW
    REAL(DP) :: MuonSrcRef, MuonSrcNext, MuonDiffStep, MuonCorr, MuonPropChg
    REAL(DP) :: CompSrc(3), Defect(3), ChgParam(3), GrpRes, GrpPopMeas, PopFrac
    REAL(DP) :: InvSlope, FlavBound, ExchLo, ExchHi, BndTerm, Lambda(2), LambdaSlope(2), RefLambda(2)
    REAL(DP) :: CurExch, CurVal, NextCur, ExchDir, BrkExch, LinCur, QuadCur, NextConstr, EndExch
    REAL(DP) :: Val1, Val2, MidExch, MidCur, MuonSrcMid, MidConstr
    REAL(DP) :: UnbRef, UnbNext, RootFrac, NextExch, ExchW, ConstV, LinV, QuadV, SelExch, BefVal
    REAL(DP) :: SingleBreak(3), SingleVal(3), SingleSlope(4), SingleDep

    Error = 1
    Reason = 'Balanced lepton exchange requires matching initialized workspace.'
    MuonResp = Zero
    MuonChg = Zero
    IF ( PRESENT( MuonResponse_Option ) .NEQV. PRESENT( MuonChange_Option ) ) RETURN
    IF ( PRESENT( MuonResponse_Option ) ) THEN
      IF ( ANY( MuonResponse_Option < Zero ) .OR. .NOT. ALL( IEEE_IS_FINITE( MuonResponse_Option ) ) ) RETURN
      MuonResp = MuonResponse_Option
      MuonChg = MuonChange_Option
    END IF

    nE = Stage%nEnergy
    nBins = nE * Stage%nSpecies
    IF ( Work%nBins /= nBins ) RETURN

    TotMuonResp = MuonResp(1) + MuonResp(2)
    MuonChgFac  = One + MuonResp(1)
    FlavSrcW    = MuonChgFac  / ( One + TotMuonResp )
    MuonSrcW    = MuonResp(2) / ( One + TotMuonResp )
    PopulationCorrection = Zero
    FamilyChange = Zero

    ! 1. Coupled species groups
    DO iGrp = 1, Work%nGroups
      FamCnt = 0
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        iF = ( iS + 1 ) / 2
        DO iBin = (iS - 1) * nE + 1, iS * nE
          FamCnt(iF) = FamCnt(iF) + 1
          Work%FamilyBin(FamCnt(iF), iF) = iBin
          Work%CappedPopulation(iBin)    = MIN( DnuMax, DnuProposal(iBin) )
          Work%CappedDeparture(iBin)     = ProposalDeparture(iBin)
          IF ( DnuProposal(iBin) >= DnuMax ) Work%CappedDeparture(iBin) = DnuMax - Point%TargetValues(iBin)
          IF ( DnuProposal(iBin) == Zero )   Work%CappedDeparture(iBin) = -Point%TargetValues(iBin)
        END DO
      END DO

      IF ( ANY( MuonResp > Zero ) .AND. FamCnt(2) > 0 ) THEN
        Error = 2
        Reason = 'Matter response requires a complete muon family in one reaction group.'
        IF ( FamCnt(2) /= 2 * nE ) RETURN
      END IF

      CALL ComputeSharedFamilySources( iGrp, Stage, Rates, Point, Work, CompSrc, Error, Reason )
      IF ( Error /= 0 ) RETURN

      Defect = -TimeStep * CompSrc
      GrpRes = Zero
      GrpPopMeas = Zero
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        iF = ( iS + 1 ) / 2
        DO iBin = (iS - 1) * nE + 1, iS * nE
          Defect(iF) = Defect(iF) + Work%ChargeSign(iBin) * Stage%NumberWeights(iBin) * NativeNumberChange(iBin)
          GrpRes     = GrpRes     + Stage%NumberWeights(iBin) * ABS( NumberResidual(iBin) )
          GrpPopMeas = GrpPopMeas + Stage%NumberWeights(iBin) * NumberFactor(iBin) * Work%CappedPopulation(iBin)
        END DO
      END DO

      IF ( ALL( Defect == Zero ) .AND. .NOT. ANY( MuonResp > Zero ) ) THEN
        FamilyChange = FamilyChange + TimeStep * CompSrc
        CYCLE
      END IF

      GrpRes = MAX( GrpRes, MAXVAL( ABS( Defect ) ) )
      DO iLoc = 1, Work%GroupSpeciesCount(iGrp)
        iS = Work%GroupSpecies(iLoc, iGrp)
        DO iBin = (iS - 1) * nE + 1, iS * nE
          PopFrac = Zero
          IF ( GrpPopMeas > Zero ) THEN
            PopFrac = Stage%NumberWeights(iBin) * NumberFactor(iBin) * Work%CappedPopulation(iBin) / GrpPopMeas
          END IF
          Work%BinNumberWeight(iBin) = Stage%NumberWeights(iBin) * NumberFactor(iBin) &
            * Point%Occupations(iBin) * ( One - Point%Occupations(iBin) ) + GrpRes * PopFrac
          Work%BinDirection(iBin) = Work%ChargeSign(iBin) &
            * ( Work%BinNumberWeight(iBin) / Stage%NumberWeights(iBin) ) / NumberFactor(iBin)
        END DO
      END DO

      DO iF = 1, nTotalFamilies
        iLoc = FamCnt(iF)
        IF ( iLoc == 0 ) CYCLE
        ASSOCIATE ( Bins => Work%FamilyBin(1:iLoc, iF) )
          IF ( iF == 2 .AND. MuonResp(1) > Zero ) THEN
            CALL BuildLeptonChargePath( iLoc, Work%ChargeSign(Bins), Stage%NumberWeights(Bins), NumberFactor(Bins), &
              DnuProposal(Bins), NativeNumberChange(Bins), Rates%Chi(Bins), Point%TargetValues(Bins), &
              Work%BinNumberWeight(Bins), TimeStep, DnuMax, Work%Breakpoint(1:2*iLoc+1,iF), &
              Work%ChargeValue(1:2*iLoc+1,iF), Work%ChargeSlope(1:2*iLoc+2,iF), Work%BreakpointBin(1:2*iLoc+1,iF), &
              Work%BreakpointAtCap(1:2*iLoc+1,iF), Error, Departure_Option=ProposalDeparture(Bins), &
              MaterialResponse_Option=MuonResp(1), MaterialChange_Option=MuonChg )
          ELSE
            CALL BuildLeptonChargePath( iLoc, Work%ChargeSign(Bins), Stage%NumberWeights(Bins), NumberFactor(Bins), &
              DnuProposal(Bins), NativeNumberChange(Bins), Rates%Chi(Bins), Point%TargetValues(Bins), &
              Work%BinNumberWeight(Bins), TimeStep, DnuMax, Work%Breakpoint(1:2*iLoc+1,iF), &
              Work%ChargeValue(1:2*iLoc+1,iF), Work%ChargeSlope(1:2*iLoc+2,iF), Work%BreakpointBin(1:2*iLoc+1,iF), &
              Work%BreakpointAtCap(1:2*iLoc+1,iF), Error, Departure_Option=ProposalDeparture(Bins) )
          END IF
        END ASSOCIATE
        IF ( Error /= 0 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
          WRITE(Reason,'(A,I0,A,I0)') 'Charge-path construction failed in group ', iGrp, ', family ', iF
#else
          Reason = 'Charge-path construction failed.'
#endif
          RETURN
        END IF
      END DO

      HasFlav = Work%GroupHasFlavor(iGrp)
      FlavBound = Zero
      FlavOvfl = .FALSE.
      IF ( HasFlav ) THEN
        DO iFlav = 1, nFlavProcesses
          IF ( .NOT. Stage%Enabled(FlavorProcessIDOf(iFlav)) .OR. FlavOvfl ) CYCLE
          DO iCh = 1, 2
            IF ( Work%SpeciesGroup(iCh) /= iGrp .OR. FlavOvfl ) CYCLE
            DO iE2 = 1, nE
              IF ( FlavOvfl ) EXIT
              DO iE1 = 1, nE
                BndTerm = MAX( Rates%FlavorGain(iE1,iE2,iCh,iFlav), Rates%FlavorLoss(iE1,iE2,iCh,iFlav) )
                IF ( TimeStep > One ) THEN
                  IF ( BndTerm > HUGE( One ) / TimeStep ) THEN
                    FlavBound = HUGE( One )
                    FlavOvfl = .TRUE.
                    EXIT
                  END IF
                END IF
                BndTerm = TimeStep * BndTerm
                IF ( BndTerm > HUGE( One ) - FlavBound ) THEN
                  FlavBound = HUGE( One )
                  FlavOvfl = .TRUE.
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
        ExchLo = MERGE( -HUGE( One ), -FlavBound, MuonResp(2) > Zero )
        ExchHi = MERGE(  HUGE( One ),  FlavBound, MuonResp(2) > Zero )
        Error = 2
        Reason = 'Nonrepresentable shared flavor-current interval.'
        IF ( .NOT. IEEE_IS_FINITE( ExchLo ) .OR. .NOT. IEEE_IS_FINITE( ExchHi ) ) RETURN

        DO iF = 1, 2
          nBreaks = 2 * FamCnt(iF) + 1
          IF ( FamCnt(iF) == 0 ) RETURN
          IF ( Work%ChargeSlope(1,iF) == Zero ) THEN
            IF ( iF == 1 ) ExchLo = MAX( ExchLo, Work%ChargeValue(1,iF) )
            IF ( iF == 2 ) ExchHi = MIN( ExchHi, -MuonChgFac * Work%ChargeValue(1,iF) )
          END IF
          IF ( Work%ChargeSlope(nBreaks+1,iF) == Zero ) THEN
            IF ( iF == 1 ) ExchHi = MIN( ExchHi, Work%ChargeValue(nBreaks,iF) )
            IF ( iF == 2 ) ExchLo = MAX( ExchLo, -MuonChgFac * Work%ChargeValue(nBreaks,iF) )
          END IF
        END DO
        Reason = 'Empty feasible shared flavor-current interval.'
        IF ( ExchLo > ExchHi ) RETURN

        CurExch = MAX( ExchLo, MIN( Zero, ExchHi ) )
        CALL InvertFlavorChargePaths( FamCnt, Work%Breakpoint, Work%ChargeValue, Work%ChargeSlope, &
                                      MuonChgFac, CurExch, .TRUE., Lambda, LambdaSlope, Error, Reason )
        IF ( Error /= 0 ) RETURN
        CALL EvaluateFlavorPopulations( nBins, FamCnt, Work%FamilyBin, DnuProposal, ProposalDeparture, &
          Work%BinDirection, Work%ChargeSign, Stage%NumberWeights, Rates%Chi, Point%TargetValues, &
          TimeStep, DnuMax, Lambda, Work%PopulationReference, MuonResp(2) > Zero, MuonSrcRef )
        CALL EvaluateFlavorCurrent( iGrp, Stage, Rates, Point, DnuProposal, ProposalDeparture, DnuMax, &
                                    Work, Work%PopulationReference, Lambda, CurVal, Error, Reason )
        IF ( Error /= 0 ) RETURN

        IF ( MuonResp(2) > Zero ) THEN
          ConstV = CurExch - FlavSrcW * TimeStep * CurVal - MuonSrcW * ( MuonSrcRef - MuonChg )
        ELSE
          ConstV = CurExch - TimeStep * CurVal
        END IF
        FoundRoot = ( ConstV == Zero )
        IF ( FoundRoot ) ChgParam(1:2) = Lambda
        ExchDir = MERGE( -One, One, ConstV > Zero )

        IF ( .NOT. FoundRoot ) THEN
          EndExch = MERGE( ExchLo, ExchHi, ExchDir < Zero )
          nB1 = 2 * FamCnt(1) + 1
          nB2 = 2 * FamCnt(2) + 1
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
          nCandBrk = 1
          Work%FlavorBreaks(1) = CurExch
          DO
            Have1 = .FALSE.
            DO WHILE ( i1 >= 1 .AND. i1 <= nB1 )
              Val1 = Work%ChargeValue(i1, 1)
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
              Val2 = -MuonChgFac * Work%ChargeValue(i2, 2)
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
              i1 = i1 + s1
            ELSE
              BrkExch = Val2
              i2 = i2 + s2
            END IF
            IF ( ( ExchDir > Zero .AND. BrkExch > Work%FlavorBreaks(nCandBrk) ) &
                 .OR. ( ExchDir < Zero .AND. BrkExch < Work%FlavorBreaks(nCandBrk) ) ) THEN
              nCandBrk = nCandBrk + 1
              Work%FlavorBreaks(nCandBrk) = BrkExch
            END IF
          END DO
          IF ( ( ExchDir > Zero .AND. EndExch > Work%FlavorBreaks(nCandBrk) ) &
               .OR. ( ExchDir < Zero .AND. EndExch < Work%FlavorBreaks(nCandBrk) ) ) THEN
            nCandBrk = nCandBrk + 1
            Work%FlavorBreaks(nCandBrk) = EndExch
          END IF

          Error  = 2
          Reason = 'No distinct interval in shared flavor constraint.'
          IF ( nCandBrk < 2 ) RETURN

          ! Locate the unique bracketed piece [iLo, iHi] using fast-path piece 1
          ! followed by O(log nE) monotone binary search (EvaluateFlavorCurrent only).
          iLo = 1
          iHi = 2
          NextExch = Work%FlavorBreaks(2)
          CALL InvertFlavorChargePaths( FamCnt, Work%Breakpoint, Work%ChargeValue, Work%ChargeSlope, &
                                        MuonChgFac, NextExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error, Reason )
          IF ( Error /= 0 ) RETURN
          CALL EvaluateFlavorPopulations( nBins, FamCnt, Work%FamilyBin, DnuProposal, ProposalDeparture, &
            Work%BinDirection, Work%ChargeSign, Stage%NumberWeights, Rates%Chi, Point%TargetValues, &
            TimeStep, DnuMax, Lambda, Work%PopulationNext, MuonResp(2) > Zero, MuonSrcNext )
          CALL EvaluateFlavorCurrent( iGrp, Stage, Rates, Point, DnuProposal, ProposalDeparture, DnuMax, &
                                      Work, Work%PopulationNext, Lambda, NextCur, Error, Reason )
          IF ( Error /= 0 ) RETURN
          IF ( MuonResp(2) > Zero ) THEN
            NextConstr = ExchDir * ( NextExch - FlavSrcW * TimeStep * NextCur - MuonSrcW * ( MuonSrcNext - MuonChg ) )
          ELSE
            NextConstr = ExchDir * ( NextExch - TimeStep * NextCur )
          END IF
          Error  = 2
          Reason = 'Invalid local shared flavor polynomial.'
          IF ( .NOT. IEEE_IS_FINITE( NextConstr ) ) RETURN

          IF ( NextConstr < Zero ) THEN
            IF ( nCandBrk == 2 ) THEN
              FoundRoot = .FALSE.
            ELSE
              nFinBrk = nCandBrk
              IF ( ABS( Work%FlavorBreaks(nCandBrk) ) == HUGE( One ) .AND. nCandBrk >= 3 ) nFinBrk = nCandBrk - 1

              ! Check upper finite endpoint before binary searching [2, nFinBrk].
              IF ( nFinBrk > 2 ) THEN
                MidExch = Work%FlavorBreaks(nFinBrk)
                CALL InvertFlavorChargePaths( FamCnt, Work%Breakpoint, Work%ChargeValue, Work%ChargeSlope, &
                                              MuonChgFac, MidExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error, Reason )
                IF ( Error /= 0 ) RETURN
                CALL EvaluateFlavorPopulations( nBins, FamCnt, Work%FamilyBin, DnuProposal, ProposalDeparture, &
                  Work%BinDirection, Work%ChargeSign, Stage%NumberWeights, Rates%Chi, Point%TargetValues, &
                  TimeStep, DnuMax, Lambda, Work%PopulationNext, MuonResp(2) > Zero, MuonSrcMid )
                CALL EvaluateFlavorCurrent( iGrp, Stage, Rates, Point, DnuProposal, ProposalDeparture, DnuMax, &
                                            Work, Work%PopulationNext, Lambda, MidCur, Error, Reason )
                IF ( Error /= 0 ) RETURN
                IF ( MuonResp(2) > Zero ) THEN
                  MidConstr = ExchDir * ( MidExch - FlavSrcW * TimeStep * MidCur - MuonSrcW * ( MuonSrcMid - MuonChg ) )
                ELSE
                  MidConstr = ExchDir * ( MidExch - TimeStep * MidCur )
                END IF
                Error  = 2
                Reason = 'Invalid local shared flavor polynomial.'
                IF ( .NOT. IEEE_IS_FINITE( MidConstr ) ) RETURN
              ELSE
                MidConstr = NextConstr
              END IF

              IF ( MidConstr >= Zero ) THEN
                iLo = 2
                iHi = nFinBrk
                DO WHILE ( iHi - iLo > 1 )
                  iMid    = ( iLo + iHi ) / 2
                  MidExch = Work%FlavorBreaks(iMid)
                  CALL InvertFlavorChargePaths( FamCnt, Work%Breakpoint, Work%ChargeValue, Work%ChargeSlope, &
                                                MuonChgFac, MidExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error, Reason )
                  IF ( Error /= 0 ) RETURN
                  CALL EvaluateFlavorPopulations( nBins, FamCnt, Work%FamilyBin, DnuProposal, ProposalDeparture, &
                    Work%BinDirection, Work%ChargeSign, Stage%NumberWeights, Rates%Chi, Point%TargetValues, &
                    TimeStep, DnuMax, Lambda, Work%PopulationNext, MuonResp(2) > Zero, MuonSrcMid )
                  CALL EvaluateFlavorCurrent( iGrp, Stage, Rates, Point, DnuProposal, ProposalDeparture, DnuMax, &
                                              Work, Work%PopulationNext, Lambda, MidCur, Error, Reason )
                  IF ( Error /= 0 ) RETURN
                  IF ( MuonResp(2) > Zero ) THEN
                    MidConstr = ExchDir * ( MidExch - FlavSrcW * TimeStep * MidCur - MuonSrcW * ( MuonSrcMid - MuonChg ) )
                  ELSE
                    MidConstr = ExchDir * ( MidExch - TimeStep * MidCur )
                  END IF
                  Error  = 2
                  Reason = 'Invalid local shared flavor polynomial.'
                  IF ( .NOT. IEEE_IS_FINITE( MidConstr ) ) RETURN
                  IF ( MidConstr >= Zero ) THEN
                    iHi = iMid
                  ELSE
                    iLo = iMid
                  END IF
                END DO
                FoundRoot = .TRUE.
              ELSE IF ( nFinBrk < nCandBrk ) THEN
                ! Root lies on the outer unbounded ray [nFinBrk, nCandBrk].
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
            CurExch  = Work%FlavorBreaks(iLo)
            NextExch = Work%FlavorBreaks(iHi)
            CALL InvertFlavorChargePaths( FamCnt, Work%Breakpoint, Work%ChargeValue, Work%ChargeSlope, &
                                          MuonChgFac, CurExch, ( ExchDir > Zero ), RefLambda, LambdaSlope, Error, Reason )
            IF ( Error /= 0 ) RETURN
            IF ( iLo > 1 ) THEN
              CALL EvaluateFlavorPopulations( nBins, FamCnt, Work%FamilyBin, DnuProposal, ProposalDeparture, &
                Work%BinDirection, Work%ChargeSign, Stage%NumberWeights, Rates%Chi, Point%TargetValues, &
                TimeStep, DnuMax, RefLambda, Work%PopulationReference, MuonResp(2) > Zero, MuonSrcRef )
              CALL EvaluateFlavorCurrent( iGrp, Stage, Rates, Point, DnuProposal, ProposalDeparture, DnuMax, &
                                          Work, Work%PopulationReference, RefLambda, CurVal, Error, Reason )
              IF ( Error /= 0 ) RETURN
              CALL InvertFlavorChargePaths( FamCnt, Work%Breakpoint, Work%ChargeValue, Work%ChargeSlope, &
                                            MuonChgFac, NextExch, ( ExchDir > Zero ), Lambda, LambdaSlope, Error, Reason )
              IF ( Error /= 0 ) RETURN
              CALL EvaluateFlavorPopulations( nBins, FamCnt, Work%FamilyBin, DnuProposal, ProposalDeparture, &
                Work%BinDirection, Work%ChargeSign, Stage%NumberWeights, Rates%Chi, Point%TargetValues, &
                TimeStep, DnuMax, Lambda, Work%PopulationNext, MuonResp(2) > Zero, MuonSrcNext )
              CALL EvaluateFlavorCurrent( iGrp, Stage, Rates, Point, DnuProposal, ProposalDeparture, DnuMax, &
                                          Work, Work%PopulationNext, Lambda, NextCur, Error, Reason )
              IF ( Error /= 0 ) RETURN
            END IF

            Work%PopulationDelta = Zero
            DO iF = 1, 2
              DO iLoc = 1, FamCnt(iF)
                iBin    = Work%FamilyBin(iLoc, iF)
                UnbRef  = DnuProposal(iBin) + Work%BinDirection(iBin) * RefLambda(iF)
                UnbNext = DnuProposal(iBin) + Work%BinDirection(iBin) * Lambda(iF)
                Work%PopulationDelta(iBin) = Work%PopulationNext(iBin) - Work%PopulationReference(iBin)
                IF ( UnbRef >= Zero .AND. UnbRef <= DnuMax .AND. UnbNext >= Zero .AND. UnbNext <= DnuMax ) &
                  Work%PopulationDelta(iBin) = Work%BinDirection(iBin) * ( Lambda(iF) - RefLambda(iF) )
              END DO
            END DO

            CALL EvaluateFlavorFinitePolynomial( iGrp, Stage, Rates, Work, Work%PopulationReference, &
                                                 Work%PopulationDelta, LinCur, QuadCur )

            ExchW = NextExch - CurExch
            MuonDiffStep = Zero
            IF ( MuonResp(2) > Zero ) THEN
              DO iLoc = 1, FamCnt(2)
                iBin    = Work%FamilyBin(iLoc, 2)
                UnbRef  = DnuProposal(iBin) + Work%BinDirection(iBin) * RefLambda(2)
                UnbNext = DnuProposal(iBin) + Work%BinDirection(iBin) * Lambda(2)
                BefVal  = MAX( Zero, UnbNext ) - MAX( Zero, UnbRef )
                IF ( UnbRef >= Zero .AND. UnbNext >= Zero ) BefVal = Work%BinDirection(iBin) * ( Lambda(2) - RefLambda(2) )
                MuonDiffStep = MuonDiffStep + Work%ChargeSign(iBin) * Stage%NumberWeights(iBin) * NumberFactor(iBin) * BefVal
              END DO
              ConstV     = ExchDir * ( CurExch - FlavSrcW * TimeStep * CurVal - MuonSrcW * ( MuonSrcRef - MuonChg ) )
              LinV       = ExchDir * FlavSrcW * ( ExchW - TimeStep * LinCur ) - ExchDir * ( FlavSrcW * MuonResp(2) ) * MuonDiffStep
              QuadV      = -ExchDir * FlavSrcW * TimeStep * QuadCur
              NextConstr = ExchDir * ( NextExch - FlavSrcW * TimeStep * NextCur - MuonSrcW * ( MuonSrcNext - MuonChg ) )
            ELSE
              ConstV     = ExchDir * ( CurExch - TimeStep * CurVal )
              LinV       = ExchDir * ( ExchW - TimeStep * LinCur )
              QuadV      = -ExchDir * TimeStep * QuadCur
              NextConstr = ExchDir * ( NextExch - TimeStep * NextCur )
            END IF

            Error  = 2
            Reason = 'Invalid local shared flavor polynomial.'
            IF ( .NOT. IEEE_IS_FINITE( ConstV ) .OR. .NOT. IEEE_IS_FINITE( LinV ) &
                 .OR. .NOT. IEEE_IS_FINITE( QuadV ) .OR. .NOT. IEEE_IS_FINITE( NextConstr ) ) RETURN
            IF ( ConstV > Zero .OR. LinV <= Zero ) RETURN
            IF ( NextConstr < Zero ) THEN
              FoundRoot = .FALSE.
            ELSE
              IF ( NextConstr == Zero ) THEN
                RootFrac = One
              ELSE
                CALL SolveMonotoneChargeQuadratic( ConstV, LinV, QuadV, RootFrac, Error )
                IF ( Error /= 0 ) THEN
                  Reason = 'Local shared flavor quadratic failed its unit-interval contract.'
                  RETURN
                END IF
              END IF
              SelExch = CurExch + RootFrac * ExchW
              CALL InvertFlavorChargePaths( FamCnt, Work%Breakpoint, Work%ChargeValue, Work%ChargeSlope, &
                                            MuonChgFac, SelExch, .TRUE., Lambda, LambdaSlope, Error, Reason )
              IF ( Error /= 0 ) RETURN
              ChgParam(1:2) = Lambda
            END IF
          END IF
        END IF
        Error = 2
        Reason = 'Shared flavor constraint has no bracketed polynomial root.'
        IF ( .NOT. FoundRoot ) RETURN
      END IF

      DO iF = 1, nTotalFamilies
        nBreaks = 2 * FamCnt(iF) + 1
        IF ( FamCnt(iF) == 0 ) CYCLE
        IF ( .NOT. HasFlav .OR. iF == 3 ) THEN
          CALL InvertLeptonChargePath( nBreaks, Work%Breakpoint(1:nBreaks,iF), Work%ChargeValue(1:nBreaks,iF), &
                                       Work%ChargeSlope(1:nBreaks+1,iF), Zero, ChgParam(iF), InvSlope, Piece, Error )
          IF ( Error /= 0 ) THEN
            Reason = 'Neutral/charged-current family constraint cannot be inverted.'
            RETURN
          END IF
        END IF
        DO iLoc = 1, FamCnt(iF)
          iBin                       = Work%FamilyBin(iLoc, iF)
          PopulationCorrection(iBin) = Work%BinDirection(iBin) * ChgParam(iF)
          BefVal                     = DnuProposal(iBin) + PopulationCorrection(iBin)
          IF ( BefVal < Zero ) THEN
            PopulationCorrection(iBin) = -DnuProposal(iBin)
            BefVal = Zero
          END IF
          Work%CappedPopulation(iBin) = MIN( DnuMax, BefVal )
          Work%CappedDeparture(iBin)  = ProposalDeparture(iBin) + PopulationCorrection(iBin)
          IF ( BefVal >= DnuMax ) Work%CappedDeparture(iBin) = DnuMax - Point%TargetValues(iBin)
          IF ( BefVal == Zero )   Work%CappedDeparture(iBin) = -Point%TargetValues(iBin)
        END DO
      END DO

      CALL ComputeSharedFamilySources( iGrp, Stage, Rates, Point, Work, CompSrc, Error, Reason )
      IF ( Error /= 0 ) RETURN
      IF ( TotMuonResp > Zero .AND. FamCnt(2) > 0 ) THEN
        MuonCorr        = ( TimeStep * CompSrc(2) - MuonChg ) / ( One + TotMuonResp )
        MuonPropChg     = MuonChg + MuonCorr
        FamilyChange(1) = FamilyChange(1) + TimeStep * CompSrc(1) + MuonResp(2) * MuonCorr
        FamilyChange(2) = FamilyChange(2) + MuonPropChg
        FamilyChange(3) = FamilyChange(3) + TimeStep * CompSrc(3)
      ELSE
        FamilyChange = FamilyChange + TimeStep * CompSrc
      END IF
    END DO

    ! 2. Reaction-free (EmAb-only) species bin by bin
    DO iS = 1, Stage%nSpecies
      IF ( Work%SpeciesGroup(iS) /= 0 ) CYCLE
      iF = ( iS + 1 ) / 2
      IF ( iF == 2 .AND. ANY( MuonResp > Zero ) ) THEN
        Error = 2
        Reason = 'Matter response requires a complete muon family in one reaction group.'
        RETURN
      END IF
      DO iBin = (iS - 1) * nE + 1, iS * nE
        Work%CappedPopulation(iBin) = MIN( DnuMax, DnuProposal(iBin) )
        SingleDep = ProposalDeparture(iBin)
        IF ( DnuProposal(iBin) >= DnuMax ) SingleDep = DnuMax - Point%TargetValues(iBin)
        IF ( DnuProposal(iBin) == Zero )   SingleDep = -Point%TargetValues(iBin)
        CompSrc(1) = -Work%ChargeSign(iBin) * Stage%NumberWeights(iBin) * Rates%Chi(iBin) * SingleDep
        Defect(1)  = Work%ChargeSign(iBin) * Stage%NumberWeights(iBin) * NativeNumberChange(iBin) - TimeStep * CompSrc(1)
        IF ( Defect(1) == Zero ) THEN
          FamilyChange(iF) = FamilyChange(iF) + TimeStep * CompSrc(1)
          CYCLE
        END IF
        GrpRes  = MAX( Stage%NumberWeights(iBin) * ABS( NumberResidual(iBin) ), ABS( Defect(1) ) )
        PopFrac = MERGE( One, Zero, Work%CappedPopulation(iBin) > Zero )
        Work%BinNumberWeight(iBin) = Stage%NumberWeights(iBin) * NumberFactor(iBin) &
          * Point%Occupations(iBin) * ( One - Point%Occupations(iBin) ) + GrpRes * PopFrac
        Work%BinDirection(iBin) = Work%ChargeSign(iBin) &
          * ( Work%BinNumberWeight(iBin) / Stage%NumberWeights(iBin) ) / NumberFactor(iBin)

        CALL BuildLeptonChargePath( 1, Work%ChargeSign(iBin:iBin), Stage%NumberWeights(iBin:iBin), &
          NumberFactor(iBin:iBin), DnuProposal(iBin:iBin), NativeNumberChange(iBin:iBin), &
          Rates%Chi(iBin:iBin), Point%TargetValues(iBin:iBin), Work%BinNumberWeight(iBin:iBin), &
          TimeStep, DnuMax, SingleBreak, SingleVal, SingleSlope, SingleBreakBin, SingleBreakCap, &
          Error, Departure_Option=ProposalDeparture(iBin:iBin) )
        IF ( Error /= 0 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
          WRITE(Reason,'(A,I0)') 'Single-bin charge path failed in bin ', iBin
#else
          Reason = 'Single-bin charge path failed.'
#endif
          RETURN
        END IF
        CALL InvertLeptonChargePath( 3, SingleBreak, SingleVal, SingleSlope, Zero, ChgParam(1), InvSlope, Piece, Error )
        IF ( Error /= 0 ) THEN
          Reason = 'Single-bin EmAb family constraint cannot be inverted.'
          RETURN
        END IF
        PopulationCorrection(iBin) = Work%BinDirection(iBin) * ChgParam(1)
        BefVal = DnuProposal(iBin) + PopulationCorrection(iBin)
        IF ( BefVal < Zero ) THEN
          PopulationCorrection(iBin) = -DnuProposal(iBin)
          BefVal = Zero
        END IF
        SingleDep = ProposalDeparture(iBin) + PopulationCorrection(iBin)
        IF ( BefVal >= DnuMax ) SingleDep = DnuMax - Point%TargetValues(iBin)
        IF ( BefVal == Zero )   SingleDep = -Point%TargetValues(iBin)
        FamilyChange(iF) = FamilyChange(iF) &
          - TimeStep * Work%ChargeSign(iBin) * Stage%NumberWeights(iBin) * Rates%Chi(iBin) * SingleDep
      END DO
    END DO
    Error = 0
    Reason = ''
  END SUBROUTINE CorrectSharedLeptonExchange


  SUBROUTINE ComputeSharedFamilySources( iGrp, Stage, Rates, Point, Work, FamilySource, Error, Reason )
    ! Sum EmAb and shared-flavor family sources for iGrp using Work scratch (zero malloc).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                           INTENT(in)    :: iGrp
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(CollisionRatesType),          INTENT(in)    :: Rates
    TYPE(CollisionPointType),          INTENT(in)    :: Point
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    REAL(DP),                          INTENT(out)   :: FamilySource(3)
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason

    INTEGER  :: nE, iBin, iS, iF, iFlav, iCh, iS1, iS2, iE1, iE2, iA, iB
    REAL(DP) :: Val, ChargeSign, PopA, PopB, VacA, VacB, TB, VB, DepB, SrcCorr(3)
    LOGICAL  :: GroupTarget, IsPair, StB, UseDep

    Error = 0
    Reason = ''
    nE = Stage%nEnergy
    FamilySource = Zero
    SrcCorr = Zero
    GroupTarget  = Stage%Enabled(iProc_IMD)
    IF ( GroupTarget ) THEN
      Work%TargetCoefficients     = Zero
      Work%CoefficientCorrections = Zero
    END IF

    DO iBin = 1, Work%nBins
      iS = ( iBin - 1 ) / nE + 1
      IF ( Work%SpeciesGroup(iS) /= iGrp ) CYCLE
      iF = ( iS + 1 ) / 2
      Work%InSterbenz(iBin) = InSterbenzInterval( Work%CappedPopulation(iBin), Point%TargetValues(iBin) )
      IF ( GroupTarget ) THEN
        CALL AccumulateEmissionFamilySource( iBin, iF, Work%ChargeSign(iBin) * Stage%NumberWeights(iBin), &
          Rates%Chi(iBin), Point%TargetValues(iBin), Work%CappedPopulation(iBin), Work%CappedDeparture(iBin), &
          Work%TargetCoefficients, Work%CoefficientCorrections, FamilySource, SrcCorr )
      ELSE
        FamilySource(iF) = FamilySource(iF) - Work%ChargeSign(iBin) * Stage%NumberWeights(iBin) &
          * Rates%Chi(iBin) * Work%CappedDeparture(iBin)
      END IF
    END DO

    IF ( Work%GroupHasFlavor(iGrp) ) THEN
      IF ( Rates%HasCombinedRates ) THEN
        IF ( Rates%HasAnyFlavScat ) THEN
          DO iCh = 1, 2
            iS1 = iCh
            IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
            iS2        = iCh + 2
            ChargeSign = REAL( 3 - 2 * iCh, DP )
            DO iE2 = 1, nE
              iB = (iS2 - 1) * nE + iE2
              PopB = Work%CappedPopulation(iB)
              VacB = One - PopB
              TB = Point%TargetValues(iB)
              VB = Point%Vacancies(iB)
              DepB = Work%CappedDeparture(iB)
              StB = Work%InSterbenz(iB)
              DO iE1 = 1, nE
                iA = (iS1 - 1) * nE + iE1
                PopA = Work%CappedPopulation(iA)
                VacA = One - PopA
                Val = ComputeReactionCurrent( .FALSE., Work%InSterbenz(iA) .AND. StB, &
                  Rates%TotalFlavScatGain(iE1,iE2,iCh), Rates%TotalFlavScatLoss(iE1,iE2,iCh), &
                  Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                  Work%CappedDeparture(iA), DepB )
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
        IF ( Stage%Enabled(iProc_IMD) ) THEN
          DO iCh = 1, 2
            iS1 = iCh
            IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
            iS2        = 5 - iCh
            ChargeSign = REAL( 3 - 2 * iCh, DP )
            DO iE2 = 1, nE
              iB = (iS2 - 1) * nE + iE2
              PopB = Work%CappedPopulation(iB)
              VacB = One - PopB
              TB = Point%TargetValues(iB)
              VB = Point%Vacancies(iB)
              DepB = Work%CappedDeparture(iB)
              StB = Work%InSterbenz(iB)
              DO iE1 = 1, nE
                iA = (iS1 - 1) * nE + iE1
                PopA = Work%CappedPopulation(iA)
                VacA = One - PopA
                UseDep = Work%InSterbenz(iA) .AND. StB
                Val = ComputeReactionCurrent( .TRUE., UseDep, &
                  Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD), Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD), &
                  Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, &
                  Work%CappedDeparture(iA), DepB )
                CALL AccumulateIMDFamilySource( iB, ChargeSign, Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD), &
                  Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, UseDep, &
                  Val, Rates%PreserveIMDProduction, Work%TargetCoefficients, Work%CoefficientCorrections, &
                  FamilySource, SrcCorr )
              END DO
            END DO
          END DO
        END IF
      ELSE
        DO iFlav = 1, nFlavProcesses
          IF ( .NOT. Stage%Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
          IsPair = ( iFlav == iFlav_IMD )
          DO iCh = 1, 2
            iS1 = iCh
            IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
            iS2        = MERGE( 5 - iCh, iCh + 2, IsPair )
            ChargeSign = REAL( 3 - 2 * iCh, DP )
            DO iE2 = 1, nE
              iB = (iS2 - 1) * nE + iE2
              PopB = Work%CappedPopulation(iB)
              VacB = One - PopB
              TB = Point%TargetValues(iB)
              VB = Point%Vacancies(iB)
              DepB = Work%CappedDeparture(iB)
              StB = Work%InSterbenz(iB)
              DO iE1 = 1, nE
                iA = (iS1 - 1) * nE + iE1
                PopA = Work%CappedPopulation(iA)
                VacA = One - PopA
                UseDep = Work%InSterbenz(iA) .AND. StB
                Val = ComputeReactionCurrent( IsPair, UseDep, Rates%FlavorGain(iE1,iE2,iCh,iFlav), &
                  Rates%FlavorLoss(iE1,iE2,iCh,iFlav), Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, &
                  PopA, PopB, VacA, VacB, Work%CappedDeparture(iA), DepB )
                IF ( GroupTarget ) THEN
                  IF ( IsPair ) THEN
                    CALL AccumulateIMDFamilySource( iB, ChargeSign, Rates%FlavorLoss(iE1,iE2,iCh,iFlav), &
                      Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, PopA, PopB, VacA, VacB, UseDep, &
                      Val, Rates%PreserveIMDProduction, Work%TargetCoefficients, Work%CoefficientCorrections, &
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
      CALL FinalizeFamilySource( Point%TargetValues, Work%TargetCoefficients, Work%CoefficientCorrections, FamilySource, SrcCorr )
    END IF
  END SUBROUTINE ComputeSharedFamilySources


  SUBROUTINE InvertFlavorChargePaths &
    ( FamCnt, Breakpoint, ChargeValue, ChargeSlope, MuonChgFac, Exchange, IncrExch, Lambda, LambdaSlope, Error, Reason )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,      INTENT(in)  :: FamCnt(nTotalFamilies)
    REAL(DP),     INTENT(in)  :: Breakpoint(:,:), ChargeValue(:,:), ChargeSlope(:,:), MuonChgFac, Exchange
    LOGICAL,      INTENT(in)  :: IncrExch
    REAL(DP),     INTENT(out) :: Lambda(2), LambdaSlope(2)
    INTEGER,      INTENT(out) :: Error
    CHARACTER(*), INTENT(out) :: Reason

    LOGICAL  :: IncrChg
    INTEGER  :: iF, nBreaks, LocPiece
    REAL(DP) :: ReqChg, ChgDeriv

    DO iF = 1, 2
      IncrChg = MERGE( .NOT. IncrExch, IncrExch, iF == 2 )
      nBreaks = 2 * FamCnt(iF) + 1
      ReqChg  = MERGE( -Exchange / MuonChgFac, Exchange, iF == 2 )
      CALL InvertLeptonChargePath( nBreaks, Breakpoint(1:nBreaks,iF), ChargeValue(1:nBreaks,iF), &
                                   ChargeSlope(1:nBreaks+1,iF), ReqChg, Lambda(iF), ChgDeriv, LocPiece, Error, &
                                   Increasing_Option=IncrChg )
      IF ( Error /= 0 ) THEN
        Reason = 'Shared flavor charge lies outside its family path.'
        RETURN
      END IF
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
    ( iGrp, Stage, Rates, Point, DnuProposal, ProposalDeparture, DnuMax, &
      Work, PopulationValues, Parameters, ExchangeValue, Error, Reason )
    ! Evaluate shared electron-muon flavor current; hoists per-bin departures,
    ! vacancies, and Sterbenz flags ONCE across the 4*nE bins.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                           INTENT(in)    :: iGrp
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(CollisionRatesType),          INTENT(in)    :: Rates
    TYPE(CollisionPointType),          INTENT(in)    :: Point
    REAL(DP),                          INTENT(in)    :: DnuProposal(:), ProposalDeparture(:), DnuMax
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    REAL(DP),                          INTENT(in)    :: PopulationValues(:), Parameters(2)
    REAL(DP),                          INTENT(out)   :: ExchangeValue
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason

    INTEGER  :: nE, iBin, iF, iFlav, iCh, iS1, iS2, iE1, iE2, iA, iB
    LOGICAL  :: IsPair, StB
    REAL(DP) :: Unb, ChargeSign, LocalSum, PopB, VacB, TB, VB, DepB

    Error = 0
    Reason = ''
    ExchangeValue = Zero
    nE = Stage%nEnergy

    DO iBin = 1, MIN( 4 * nE, Work%nBins )
      iF  = ( (iBin - 1) / nE + 2 ) / 2
      Unb = DnuProposal(iBin) + Work%BinDirection(iBin) * Parameters(iF)
      IF ( Unb > Zero .AND. Unb < DnuMax ) THEN
        Work%FlavorDep(iBin) = ProposalDeparture(iBin) + Work%BinDirection(iBin) * Parameters(iF)
      ELSE
        Work%FlavorDep(iBin) = PopulationValues(iBin) - Point%TargetValues(iBin)
      END IF
      Work%FlavorVac(iBin)  = One - PopulationValues(iBin)
      Work%InSterbenz(iBin) = InSterbenzInterval( PopulationValues(iBin), Point%TargetValues(iBin) )
    END DO

    IF ( Rates%HasCombinedRates ) THEN
      IF ( Rates%HasAnyFlavScat ) THEN
        DO iCh = 1, 2
          iS1 = iCh
          IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = iCh + 2
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalSum   = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = Work%FlavorVac(iB)
            TB   = Point%TargetValues(iB)
            VB   = Point%Vacancies(iB)
            DepB = Work%FlavorDep(iB)
            StB  = Work%InSterbenz(iB)
            DO iE1 = 1, nE
              iA = (iS1 - 1) * nE + iE1
              IF ( Work%InSterbenz(iA) .AND. StB ) THEN
                LocalSum = LocalSum + ( ( Rates%TotalFlavScatGain(iE1,iE2,iCh) * Point%Vacancies(iA) * DepB &
                                        + Rates%TotalFlavScatLoss(iE1,iE2,iCh) * Point%TargetValues(iA) * DepB ) &
                                      + ( -( Rates%TotalFlavScatGain(iE1,iE2,iCh) * TB * Work%FlavorDep(iA) ) &
                                        - ( Rates%TotalFlavScatLoss(iE1,iE2,iCh) * VB * Work%FlavorDep(iA) ) ) ) &
                                      + ( -( Rates%TotalFlavScatGain(iE1,iE2,iCh) * Work%FlavorDep(iA) * DepB ) &
                                        + Rates%TotalFlavScatLoss(iE1,iE2,iCh) * Work%FlavorDep(iA) * DepB )
              ELSE
                LocalSum = LocalSum + ( Rates%TotalFlavScatGain(iE1,iE2,iCh) * PopB ) * Work%FlavorVac(iA) &
                                    + ( -Rates%TotalFlavScatLoss(iE1,iE2,iCh) * PopulationValues(iA) ) * VacB
              END IF
            END DO
          END DO
          ExchangeValue = ExchangeValue + ChargeSign * LocalSum
        END DO
      END IF
      IF ( Stage%Enabled(iProc_IMD) ) THEN
        DO iCh = 1, 2
          iS1 = iCh
          IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = 5 - iCh
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalSum   = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = Work%FlavorVac(iB)
            TB   = Point%TargetValues(iB)
            VB   = Point%Vacancies(iB)
            DepB = Work%FlavorDep(iB)
            StB  = Work%InSterbenz(iB)
            DO iE1 = 1, nE
              iA = (iS1 - 1) * nE + iE1
              IF ( Work%InSterbenz(iA) .AND. StB ) THEN
                LocalSum = LocalSum + ( ( -( Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) * VB * Work%FlavorDep(iA) ) &
                                        - ( Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) * TB * Work%FlavorDep(iA) ) ) &
                                      + ( -( Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) * Point%Vacancies(iA) * DepB ) &
                                        - ( Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) * Point%TargetValues(iA) * DepB ) ) ) &
                                      + ( Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) * Work%FlavorDep(iA) * DepB &
                                        - Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) * Work%FlavorDep(iA) * DepB )
              ELSE
                LocalSum = LocalSum + ( Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) * Work%FlavorVac(iA) ) * VacB &
                                    + ( -Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) * PopulationValues(iA) ) * PopB
              END IF
            END DO
          END DO
          ExchangeValue = ExchangeValue + ChargeSign * LocalSum
        END DO
      END IF
    ELSE
      DO iFlav = 1, nFlavProcesses
        IF ( .NOT. Stage%Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
        IsPair = ( iFlav == iFlav_IMD )
        DO iCh = 1, 2
          iS1 = iCh
          IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = MERGE( 5 - iCh, iCh + 2, IsPair )
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalSum   = Zero
          DO iE2 = 1, nE
            iB   = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = Work%FlavorVac(iB)
            TB   = Point%TargetValues(iB)
            VB   = Point%Vacancies(iB)
            DepB = Work%FlavorDep(iB)
            StB  = Work%InSterbenz(iB)
            DO iE1 = 1, nE
              iA       = (iS1 - 1) * nE + iE1
              LocalSum = LocalSum + ComputeReactionCurrent &
                ( IsPair, Work%InSterbenz(iA) .AND. StB, &
                  Rates%FlavorGain(iE1,iE2,iCh,iFlav), Rates%FlavorLoss(iE1,iE2,iCh,iFlav), &
                  Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, &
                  PopulationValues(iA), PopB, Work%FlavorVac(iA), VacB, Work%FlavorDep(iA), DepB )
            END DO
          END DO
          ExchangeValue = ExchangeValue + ChargeSign * LocalSum
        END DO
      END DO
    END IF
  END SUBROUTINE EvaluateFlavorCurrent


  SUBROUTINE EvaluateFlavorFinitePolynomial &
    ( iGrp, Stage, Rates, Work, PopulationValues, PopulationChanges, LinearCurrent, QuadraticCurrent )
    ! Exact finite linear and quadratic coefficients of shared flavor current on [0,1].
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                           INTENT(in)  :: iGrp
    TYPE(CollisionStageType),          INTENT(in)  :: Stage
    TYPE(CollisionRatesType),          INTENT(in)  :: Rates
    TYPE(BalancedSolverWorkspaceType), INTENT(in)  :: Work
    REAL(DP),                          INTENT(in)  :: PopulationValues(:), PopulationChanges(:)
    REAL(DP),                          INTENT(out) :: LinearCurrent, QuadraticCurrent

    INTEGER  :: nE, iFlav, iCh, iS1, iS2, iE1, iE2, iA, iB
    LOGICAL  :: IsPair
    REAL(DP) :: Gain, Loss, PopA, PopB, VacA, VacB, ChgA, ChgB, LocalLin, LocalQuad, ChargeSign

    LinearCurrent = Zero
    QuadraticCurrent = Zero
    nE = Stage%nEnergy
    IF ( Rates%HasCombinedRates ) THEN
      IF ( Rates%HasAnyFlavScat ) THEN
        DO iCh = 1, 2
          iS1 = iCh
          IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = iCh + 2
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalLin   = Zero
          LocalQuad  = Zero
          DO iE2 = 1, nE
            iB = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = One - PopB
            ChgB = PopulationChanges(iB)
            DO iE1 = 1, nE
              iA   = (iS1 - 1) * nE + iE1
              PopA = PopulationValues(iA)
              VacA = One - PopA
              ChgA = PopulationChanges(iA)
              Gain = Rates%TotalFlavScatGain(iE1,iE2,iCh)
              Loss = Rates%TotalFlavScatLoss(iE1,iE2,iCh)
              LocalLin  = LocalLin  + ( -Gain * PopB * ChgA - Loss * VacB * ChgA ) + ( Gain * VacA * ChgB + Loss * PopA * ChgB )
              LocalQuad = LocalQuad + ( Loss - Gain ) * ChgA * ChgB
            END DO
          END DO
          LinearCurrent    = LinearCurrent    + ChargeSign * LocalLin
          QuadraticCurrent = QuadraticCurrent + ChargeSign * LocalQuad
        END DO
      END IF
      IF ( Stage%Enabled(iProc_IMD) ) THEN
        DO iCh = 1, 2
          iS1 = iCh
          IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = 5 - iCh
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalLin   = Zero
          LocalQuad  = Zero
          DO iE2 = 1, nE
            iB = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = One - PopB
            ChgB = PopulationChanges(iB)
            DO iE1 = 1, nE
              iA   = (iS1 - 1) * nE + iE1
              PopA = PopulationValues(iA)
              VacA = One - PopA
              ChgA = PopulationChanges(iA)
              Gain = Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD)
              Loss = Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD)
              LocalLin  = LocalLin  + ( -Gain * VacB * ChgA - Loss * PopB * ChgA ) + ( -Gain * VacA * ChgB - Loss * PopA * ChgB )
              LocalQuad = LocalQuad + ( Gain - Loss ) * ChgA * ChgB
            END DO
          END DO
          LinearCurrent    = LinearCurrent    + ChargeSign * LocalLin
          QuadraticCurrent = QuadraticCurrent + ChargeSign * LocalQuad
        END DO
      END IF
    ELSE
      DO iFlav = 1, nFlavProcesses
        IF ( .NOT. Stage%Enabled(FlavorProcessIDOf(iFlav)) ) CYCLE
        IsPair = ( iFlav == iFlav_IMD )
        DO iCh = 1, 2
          iS1 = iCh
          IF ( Work%SpeciesGroup(iS1) /= iGrp ) CYCLE
          iS2        = MERGE( 5 - iCh, iCh + 2, IsPair )
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          LocalLin   = Zero
          LocalQuad  = Zero
          DO iE2 = 1, nE
            iB = (iS2 - 1) * nE + iE2
            PopB = PopulationValues(iB)
            VacB = One - PopB
            ChgB = PopulationChanges(iB)
            IF ( IsPair ) THEN
              DO iE1 = 1, nE
                iA   = (iS1 - 1) * nE + iE1
                PopA = PopulationValues(iA)
                VacA = One - PopA
                ChgA = PopulationChanges(iA)
                Gain = Rates%FlavorGain(iE1,iE2,iCh,iFlav)
                Loss = Rates%FlavorLoss(iE1,iE2,iCh,iFlav)
                LocalLin  = LocalLin  + ( -Gain * VacB * ChgA - Loss * PopB * ChgA ) + ( -Gain * VacA * ChgB - Loss * PopA * ChgB )
                LocalQuad = LocalQuad + ( Gain - Loss ) * ChgA * ChgB
              END DO
            ELSE
              DO iE1 = 1, nE
                iA   = (iS1 - 1) * nE + iE1
                PopA = PopulationValues(iA)
                VacA = One - PopA
                ChgA = PopulationChanges(iA)
                Gain = Rates%FlavorGain(iE1,iE2,iCh,iFlav)
                Loss = Rates%FlavorLoss(iE1,iE2,iCh,iFlav)
                LocalLin  = LocalLin  + ( -Gain * PopB * ChgA - Loss * VacB * ChgA ) + ( Gain * VacA * ChgB + Loss * PopA * ChgB )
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


  LOGICAL FUNCTION AndersonConservationPasses( Stage, State, AnchorResidual, AnchorTest )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType), INTENT(in) :: Stage
    REAL(DP),                 INTENT(in) :: State(:), AnchorResidual(3)
    INTEGER,                  INTENT(in) :: AnchorTest(3)
    INTEGER  :: iF, TestStatus, Error
    REAL(DP) :: LeptonRes(3), LeptonInv(3)

    CALL ComputeLeptonConservation( Stage, State, LeptonRes, LeptonInv )
    AndersonConservationPasses = .FALSE.
    DO iF = 1, Stage%nSpecies / 2
      CALL CheckConservation( LeptonRes(iF), LeptonInv(iF), TestStatus, Error )
      IF ( Error /= 0 ) RETURN
      IF ( TestStatus == 1 ) CYCLE
      IF ( AnchorTest(iF) == 1 .OR. ABS( LeptonRes(iF) ) > ABS( AnchorResidual(iF) ) ) RETURN
    END DO
    AndersonConservationPasses = .TRUE.
  END FUNCTION AndersonConservationPasses


  SUBROUTINE RestrictPrimaryCandidate &
    ( Stage, Work, TemperatureGuess, Status, Error, Reason, AllowZeroAcceleration_Option, UseRawMap_Option )
    ! Primary value-only admissibility restriction (sec:coupledimplicitblock).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    REAL(DP),                          INTENT(in)    :: TemperatureGuess
    TYPE(CollisionStatusType),         INTENT(inout) :: Status
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason
    LOGICAL, OPTIONAL,                 INTENT(in)    :: AllowZeroAcceleration_Option, UseRawMap_Option

    LOGICAL        :: AllowZeroAcc, UseRawMap
    INTEGER        :: AnchorTest(3), iF
    REAL(DP)       :: StepFrac, NextFrac, RecT, AnchorRes(3), AnchorInv(3)
    CHARACTER(192) :: LastReason
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    INTEGER(INT64) :: StartTick, TickRate, EndTick
#endif

    AllowZeroAcc = .FALSE.
    UseRawMap = .FALSE.
    IF ( PRESENT( AllowZeroAcceleration_Option ) ) AllowZeroAcc = AllowZeroAcceleration_Option
    IF ( PRESENT( UseRawMap_Option ) )             UseRawMap    = UseRawMap_Option
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( StartTick, TickRate )
#endif
    Work%PhysicalState%T = TemperatureGuess
    StepFrac = One
    LastReason = 'No prior rejected probe.'
    AnchorTest = 0

    IF ( AllowZeroAcc ) THEN
      CALL ComputeLeptonConservation( Stage, Work%AdmissibleState, AnchorRes, AnchorInv )
      DO iF = 1, Stage%nSpecies / 2
        CALL CheckConservation( AnchorRes(iF), AnchorInv(iF), AnchorTest(iF), Error )
        IF ( Error /= 0 ) THEN
          Reason = 'Invalid native lepton conservation comparison at the Anderson anchor.'
          RETURN
        END IF
      END DO
    END IF

    DO
      Work%State = Work%AdmissibleState + StepFrac * Work%CandidateStep
      IF ( UseRawMap .AND. StepFrac == One ) Work%State = Work%MapValue
      Status%AdmissibilityProbes = Status%AdmissibilityProbes + 1
      Work%PhysicalState%T       = TemperatureGuess
      Error = 0

      IF ( AllowZeroAcc ) THEN
        IF ( .NOT. AndersonConservationPasses( Stage, Work%State, AnchorRes, AnchorTest ) ) THEN
          Error = 2
          Reason = 'Anderson coefficients amplify the native lepton conservation defect.'
        END IF
      END IF
      IF ( Error == 0 ) THEN
        CALL DecodeConservedState( Stage, Work, Error, Reason )
        Status%RecoverySteps = Status%RecoverySteps + Work%LastRecoverySteps
        RecT                 = Work%PhysicalState%T
      END IF

      IF ( Error == 0 ) THEN
        IF ( ALL( Work%State == Work%AdmissibleState ) .AND. ANY( Work%CandidateStep /= Zero ) .AND. .NOT. AllowZeroAcc ) THEN
          Error = 2
          Reason = 'No representable admissible advance; last rejection: ' // TRIM( LastReason )
        ELSE
          Work%CandidateStep = StepFrac * Work%CandidateStep
          IF ( ALL( Work%State == Work%AdmissibleState ) ) Work%CandidateStep = Zero
          Work%SelectedTemperature    = RecT
          Work%PhysicalState%T        = RecT
          Work%HasSelectedTemperature = .TRUE.
        END IF
        EXIT
      END IF

      Status%AdmissibilityRejections = Status%AdmissibilityRejections + 1
      LastReason = Reason
      NextFrac   = Half * StepFrac
      IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. ALL( Work%State == Work%AdmissibleState ) ) THEN
        Error = 2
        Reason = 'No representable admissible advance: ' // TRIM( LastReason )
        EXIT
      END IF
      StepFrac = NextFrac
    END DO

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    CALL SYSTEM_CLOCK( EndTick )
    IF ( TickRate > 0_INT64 ) &
      Status%AdmissibilitySeconds = Status%AdmissibilitySeconds + REAL( EndTick - StartTick, DP ) / REAL( TickRate, DP )
#endif
  END SUBROUTINE RestrictPrimaryCandidate


  SUBROUTINE BoundAndersonCoefficientFraction( Work, StepFraction, Error )
    ! Clamp common Anderson coefficient ray to the native lower flux cone.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(BalancedSolverWorkspaceType), INTENT(in)  :: Work
    REAL(DP),                          INTENT(out) :: StepFraction
    INTEGER,                           INTENT(out) :: Error

    INTEGER  :: iBin, iRow0, iC
    REAL(DP) :: NAnchor(4), NStep(4), NEnd(4), ScaleT, FluxNorm, Margin, Outward, Offsets(2), Changes(2)

    StepFraction = One
    Error = 2
    DO iBin = 1, Work%nBins
      iRow0   = nNativeMoments * ( iBin - 1 ) + 1
      NAnchor = Work%Incoming%Native(:,iBin) + Work%AdmissibleState(iRow0:iRow0+3)
      NStep   = Work%CandidateStep(iRow0:iRow0+3)
      CALL VectorNorm2_Kernel( 3, NAnchor(2:4), 1, FluxNorm )
      IF ( .NOT. ( NAnchor(1) >= FluxNorm ) ) RETURN

      Margin = NAnchor(1) - FluxNorm
      ScaleT = MAX( MAXVAL( ABS( NAnchor ) ), MAXVAL( ABS( NStep ) ) )
      IF ( ScaleT == Zero ) CYCLE
      Margin = Margin / ScaleT
      NAnchor = NAnchor / ScaleT
      NStep = NStep / ScaleT
      NEnd   = NAnchor + NStep
      CALL VectorNorm2_Kernel( 3, NEnd(2:4), 1, FluxNorm )
      IF ( NEnd(1) >= FluxNorm ) CYCLE

      IF ( ALL( NAnchor(3:4) == Zero ) .AND. ALL( NStep(3:4) == Zero ) ) THEN
        Offsets = [ NAnchor(1) - NAnchor(2), NAnchor(1) + NAnchor(2) ]
        Changes = [ NStep(1)   - NStep(2),   NStep(1)   + NStep(2) ]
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


  SUBROUTINE AdvanceConstrainedAnderson( Stage, Work, Status, Error, Reason )
    ! Update Anderson history with physical scaling, call SolveLS_FP_Point, and clamp ray.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),          INTENT(in)    :: Stage
    TYPE(BalancedSolverWorkspaceType), INTENT(inout) :: Work
    TYPE(CollisionStatusType),         INTENT(inout) :: Status
    INTEGER,                           INTENT(out)   :: Error
    CHARACTER(*),                      INTENT(out)   :: Reason

    INTEGER  :: iBin, iS, iField, iCol, iRow, iFirst, iLast, HistSlot
    REAL(DP) :: SpDenom, ImpProdScale, MomScale, MomNorm, CoeffFrac, RowNorm(nMaxStackBins), MapT

    Error = 0
    Reason = 'SolveLS_FP_Point least-squares solve failed.'
    IF ( Stage%nEnergy > nMaxStackBins ) THEN
      Error = 1
      RETURN
    END IF
    IF ( Work%nHistory == Work%HistoryCapacity ) THEN
      Work%HistoryValue(:,1:Work%HistoryCapacity-1)  = Work%HistoryValue(:,2:Work%HistoryCapacity)
      Work%HistoryChange(:,1:Work%HistoryCapacity-1) = Work%HistoryChange(:,2:Work%HistoryCapacity)
      Work%nHistory = Work%nHistory - 1
    END IF

    Work%nHistory = Work%nHistory + 1
    HistSlot      = Work%nHistory
    Work%HistoryValue(:,HistSlot)  = Work%MapValue
    Work%HistoryChange(:,HistSlot) = Work%MapChange
    IF ( HistSlot == 1 ) THEN
      Work%State = Work%MapValue
      RETURN
    END IF

    Work%RowDenominator = Zero
    DO iS = 1, Stage%nSpecies
      iFirst  = ( iS - 1 ) * Stage%nEnergy + 1
      iLast = iS * Stage%nEnergy
      RowNorm(1:Stage%nEnergy) = SQRT( Stage%NumberWeights(iFirst:iLast) ) * Stage%dt * Work%Production(iFirst:iLast) &
                / ( One + Stage%dt * Work%Relaxation(iFirst:iLast) )
      CALL VectorNorm2_Kernel( Stage%nEnergy, RowNorm(1:Stage%nEnergy), 1, ImpProdScale )
      SpDenom = MAX( Work%Metrics%SpeciesScale(iS), ImpProdScale )
      DO iBin = iFirst, iLast
        Work%RowDenominator((iBin-1)*nNativeMoments+1:iBin*nNativeMoments) = SpDenom / SQRT( Stage%NumberWeights(iBin) )
      END DO
    END DO

    DO iField = 1, nActiveFamilies
      Work%RowDenominator(Work%FamilyOffset+iField) = MAX( Work%Metrics%SourceScale(iField), &
                                                           ABS( Work%State(Work%FamilyOffset+iField) ) )
    END DO

    MomScale = MAXVAL( Work%Residual%ConservationInventory(5:7) )
    DO iCol = 1, HistSlot
      CALL VectorNorm2_Kernel( 3, Work%HistoryValue(Work%MomentumOffset+1:Work%nVariables, iCol), 1, MomNorm )
      MomScale = MAX( MomScale, MomNorm )
      CALL VectorNorm2_Kernel( 3, Work%HistoryChange(Work%MomentumOffset+1:Work%nVariables, iCol), 1, MomNorm )
      MomScale = MAX( MomScale, MomNorm )
    END DO
    Work%RowDenominator(Work%MomentumOffset+1:Work%nVariables) = MomScale

    Work%AndersonF = Zero
    Work%AndersonG = Zero
    Work%AndersonG(:,1:HistSlot) = Work%HistoryValue(:,1:HistSlot)
    DO iRow = 1, Work%nVariables
      IF ( Work%RowDenominator(iRow) == Zero ) THEN
        IF ( ANY( Work%HistoryChange(iRow,1:HistSlot) /= Zero ) ) THEN
          Error = 2
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
          WRITE(Reason,'(A,I0)') 'Nonzero map change has zero physical history scale in row ', iRow
#else
          Reason = 'Nonzero map change has zero physical history scale.'
#endif
          RETURN
        END IF
        CYCLE
      END IF
      Work%AndersonF(iRow,1:HistSlot) = Work%HistoryChange(iRow,1:HistSlot) / Work%RowDenominator(iRow)
    END DO

    Work%AndersonFm = Work%AndersonF(:,HistSlot)
    Work%AndersonGm = Work%MapValue
    CALL SolveLS_FP_Point( Work%nVariables, Work%HistoryCapacity, HistSlot, Work%AndersonFm, Work%AndersonGm, &
                           Work%AndersonF, Work%AndersonG, Work%AndersonA, Work%AndersonB, Work%AndersonAlpha, Error )
    IF ( Error /= 0 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      WRITE(Reason,'(A,I0)') 'SolveLS_FP_Point returned status ', Error
#else
      Reason = 'SolveLS_FP_Point least-squares solve failed.'
#endif
      RETURN
    END IF

    Work%AdmissibleState = Work%MapValue
    Work%CandidateStep   = Zero
    DO iCol = 1, HistSlot - 1
      Work%CandidateStep = Work%CandidateStep + Work%AndersonAlpha(iCol) * ( Work%HistoryValue(:,iCol) - Work%MapValue )
    END DO

    CALL BoundAndersonCoefficientFraction( Work, CoeffFrac, Error )
    IF ( Error /= 0 ) THEN
      Reason = 'Invalid native anchor in Anderson coefficient constraint.'
      RETURN
    END IF
    IF ( CoeffFrac == Zero ) THEN
      Work%State = Work%MapValue
      RETURN
    END IF
    Work%CandidateStep = CoeffFrac * Work%CandidateStep
    IF ( ALL( Work%AdmissibleState + Work%CandidateStep == Work%AdmissibleState ) ) THEN
      Work%State = Work%MapValue
      Work%CandidateStep = Zero
      RETURN
    END IF

    MapT = Work%SelectedTemperature
    CALL RestrictPrimaryCandidate( Stage, Work, MapT, Status, Error, Reason, AllowZeroAcceleration_Option=.TRUE. )
  END SUBROUTINE AdvanceConstrainedAnderson

END MODULE TwoMoment_BalancedSolverModule_OrderV
