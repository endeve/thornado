#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
! Initial CPU implementation. Offload support follows CPU qualification;
! this exclusion is a build restriction, not a physical model restriction.
#error "The experimental coupled Anderson solver uses the existing CPU  physics build"
#endif
MODULE TwoMoment_CoupledAndersonSolverModule_OrderV

  ! Conserved-variable, balanced Order-V collision iteration.
  ! Controlling contract: sec:couplednative in authoritative design v2.
  ! Physical state: native radiation increments and matter lepton increments.
  ! Momentum increments are independent coordinates in the SAME Anderson loop.
  ! Matter energy follows finite conservation; final momentum balance is tested.
  ! Dependencies own EOS/opacities, canonical currents, closure, incoming C2P
  ! and least squares. No Newton search, retained arithmetic or fallback runs.
  USE KindModule, ONLY: DP
  USE UnitsModule, ONLY: BoltzmannConstant
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE LinearAlgebraModule, ONLY: VectorNorm2, SolveLS_FP, LinearLeastSquares_LWORK
  USE TwoMoment_CappedLossModule_OrderV, ONLY: ComputeCappedRadiationLoss_OrderV
  USE TwoMoment_CoupledNativeStateModule_OrderV, ONLY: RecoverCoupledNativeState_OrderV
  USE TwoMoment_CoupledLeptonExchangeModule_OrderV, ONLY: &
    CoupledLeptonExchangeWorkType, InitializeCoupledLeptonExchange, CorrectCoupledLeptonExchange, CorrectCoupledNumberMoment
  USE TwoMoment_ClosureModule, ONLY: ComputeMinerboPressure_Scalar, ComputeMinerboPressureIncrement_Real
  USE TwoMoment_UtilitiesModule, ONLY: InitializeIncomingRadiation, FinalizeIncomingRadiation
  USE TwoMoment_CollisionTypesModule, ONLY: &
    CollisionStageType, CollisionOptionsType, CollisionStageResultType, &
    CollisionStatusType, CollisionRequestType, CollisionEvaluationType, &
    ComputeCollisionCoefficientsInterface, CollisionStateType, &
    IncomingRadiationType, &
    CollisionResidualType, CollisionAcceptanceType, &
    CollisionAcceptanceWorkspaceType, CollisionAcceptanceResultType
  USE TwoMoment_DiscreteCollisionModule_OrderV, ONLY: &
    ComputeCollisionSources, InitializeAcceptanceWork, &
    InitializeAcceptance_TwoMoment_OrderV, CheckAcceptance_TwoMoment_OrderV, CheckConservation
  USE TwoMoment_CollisionTypesModule, ONLY: nC
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: CoupledAndersonWorkspaceType
  PUBLIC :: InitializeCoupledAnderson, FinalizeCoupledAnderson, SolveNeutrinoMatterCoupling_Anderson

  ! Native moment order is number, then three orthonormal flux components.
  INTEGER, PARAMETER :: nNativeMoments = 4, nVectorComponents = 3, nLeptonFamilies = 2

  TYPE :: CoupledAndersonWorkspaceType
    ! Point-private, reused only with identical spectral extents/process masks.
    ! State=(native radiation increments, electron/muon losses, momentum loss).
    ! Native rows have occupation units; family rows change Ye/Ym; momentum
    ! rows change orthonormal beta. Energy is decoded, not independently mixed.
    LOGICAL :: Ready = .FALSE., InitialEvaluation = .TRUE.
    INTEGER :: nBins = 0, nVariables = 0, HistoryCapacity = 0, nHistory = 0
    INTEGER :: FamilyOffset = 0, MomentumOffset = 0, LastRecoverySteps = 0
    TYPE(IncomingRadiationType) :: Incoming
    TYPE(CollisionOptionsType) :: Options
    TYPE(CoupledLeptonExchangeWorkType) :: LeptonWork
    TYPE(CollisionEvaluationType) :: Evaluation
    TYPE(CollisionStateType) :: PhysicalState
    TYPE(CollisionResidualType) :: Residual
    TYPE(CollisionAcceptanceType) :: Acceptance
    TYPE(CollisionAcceptanceWorkspaceType) :: AcceptanceWork
    TYPE(CollisionAcceptanceResultType) :: Metrics
    REAL(DP), ALLOCATABLE :: State(:), MapValue(:), MapChange(:), RowDenominator(:)
    REAL(DP), ALLOCATABLE :: HistoryValue(:,:), HistoryChange(:,:)
    ! Existing SolveLS_FP storage uses a singleton point dimension. F holds
    ! weighted histories, G unweighted map outputs; weights are refreshed for
    ! all columns before each call. The original owner determines coefficients.
    REAL(DP), ALLOCATABLE :: AndersonF(:,:,:), AndersonG(:,:,:), AndersonA(:,:,:)
    REAL(DP), ALLOCATABLE :: AndersonFm(:,:), AndersonGm(:,:), AndersonB(:,:)
    REAL(DP), ALLOCATABLE :: AndersonAlpha(:,:), AndersonTau(:,:), AndersonWork(:,:)
    REAL(DP), ALLOCATABLE :: NativeChange(:,:), FluxChange(:,:), Source(:,:)
    REAL(DP), ALLOCATABLE :: PrimitiveBefore(:,:), PrimitiveAfter(:,:), RecoveryEstimate(:,:)
    REAL(DP), ALLOCATABLE :: Proposal(:,:), ProposalChange(:,:), ProposalNative(:,:)
    REAL(DP), ALLOCATABLE :: NumberFactor(:), PopulationCorrection(:), FluxRatio(:,:)
    REAL(DP), ALLOCATABLE :: PressureReference(:,:,:), PressureChange(:,:,:), PressureBefore(:,:,:)
    REAL(DP), ALLOCATABLE :: RecoveredNativeChange(:,:), CandidateLimitingNative(:,:)
    REAL(DP) :: CandidateLimitingMoments(7) = 0.0_DP
    REAL(DP), ALLOCATABLE :: Anchor(:), CandidateStep(:)
    LOGICAL :: HasSelectedTemperature = .FALSE.
    REAL(DP) :: SelectedTemperature = 0.0_DP
    REAL(DP), ALLOCATABLE :: Production(:), Relaxation(:), AngularDamping(:), Damping(:,:)
    ! sec:coupledmaterialresponse: physical destruction rates per baryon
    ! and native time, EmAb then LFE/LFC/IMD. Replaced by each source query;
    ! never added to physical FamilySource or final acceptance inventories.
    REAL(DP) :: SourceByProcess(7,nC)=0.0_DP
    REAL(DP),ALLOCATABLE :: SpectralSourceByProcess(:,:,:)
    REAL(DP) :: MuonDestruction(2) = 0.0_DP
    REAL(DP) :: FamilySource(3) = 0.0_DP
    REAL(DP) :: NativeSource(7) = 0.0_DP, SourceInventory(7) = 0.0_DP
    REAL(DP) :: InitialRadiationNorm(6) = 0.0_DP
  END TYPE CoupledAndersonWorkspaceType

CONTAINS

  SUBROUTINE InitializeCoupledAnderson(Stage, HistoryLength, Work, Status)
    ! Allocate values/finite-map/original-Anderson storage, sec:couplednative.
    ! Stage is immutable; HistoryLength counts stored map outputs including
    ! the newest. Work owns disjoint arrays and structural reaction adjacency.
    ! Status propagates allocation/library setup errors. No EOS/opacities here.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    INTEGER, INTENT(in) :: HistoryLength
    TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    TYPE(CollisionStatusType), INTENT(out) :: Status
    INTEGER :: nBins, nReactions, nVariables, nColumns, AllocationError, Error, LeastWorkLength
    REAL(DP) :: QueryWork(1)
    CALL FinalizeCoupledAnderson(Work)
    Status = CollisionStatusType()
    Status%Operation = 'coupled Anderson initialization'
    Status%Reason = 'Invalid energy/species/history extent.'
    nBins = Stage%nEnergy*Stage%nSpecies
    IF ( nBins < 1 .OR. HistoryLength < 1 ) RETURN
    IF ( Stage%nSpecies /= 2 .AND. Stage%nSpecies /= 6 ) RETURN
    nReactions = SIZE(Stage%Reactions%IsPair)
    nVariables = nNativeMoments*nBins+nLeptonFamilies+nVectorComponents
    nColumns = MAX(1,HistoryLength-1)
    ALLOCATE(Work%State(nVariables),Work%MapValue(nVariables),Work%MapChange(nVariables), &
             Work%RowDenominator(nVariables),Work%HistoryValue(nVariables,HistoryLength), &
             Work%HistoryChange(nVariables,HistoryLength),Work%AndersonF(nVariables,HistoryLength,1), &
             Work%AndersonG(nVariables,HistoryLength,1),Work%AndersonA(nVariables,nColumns,1), &
             Work%AndersonFm(nVariables,1),Work%AndersonGm(nVariables,1),Work%AndersonB(nVariables,1), &
             Work%AndersonAlpha(HistoryLength,1),Work%AndersonTau(nColumns,1), &
             Work%NativeChange(4,nBins),Work%FluxChange(3,nBins),Work%Source(4,nBins), &
             Work%PhysicalState%Change(4,nBins), &
             Work%PrimitiveBefore(4,nBins),Work%PrimitiveAfter(4,nBins),Work%RecoveryEstimate(4,nBins), &
             Work%Proposal(4,nBins),Work%ProposalChange(4,nBins),Work%ProposalNative(4,nBins), &
             Work%NumberFactor(nBins),Work%PopulationCorrection(nBins),Work%FluxRatio(3,nBins), &
             Work%PressureReference(3,3,nBins),Work%PressureChange(3,3,nBins),Work%PressureBefore(3,3,nBins), &
             Work%RecoveredNativeChange(4,nBins),Work%CandidateLimitingNative(4,nBins), &
             Work%Anchor(nVariables),Work%CandidateStep(nVariables),Work%Production(nBins), &
             Work%Relaxation(nBins),Work%AngularDamping(nBins),Work%Damping(4,nBins), &
             Work%Residual%Radiation(4,nBins),STAT=AllocationError)
    IF ( AllocationError /= 0 ) THEN
      Status%Code = 5
      Status%Reason = 'Could not allocate native coupled state/history.'
      RETURN
    END IF
    ASSOCIATE ( Point => Work%Evaluation%Point, Rates => Work%Evaluation%Rates )
      Point%BoundMuonCoefficients=Stage%BoundMuonCoefficients
      ALLOCATE(Point%Occupations(nBins),Point%ActualVacancies(nBins),Point%TargetValues(nBins), &
               Point%Vacancies(nBins),Point%Departures(nBins),Point%Flux(3,nBins), &
               Point%OccupationChanges(nBins),Point%FluxChanges(3,nBins), &
               Rates%Chi(nBins),Rates%Sigma(nBins),Rates%Gain(nReactions),Rates%Loss(nReactions), &
               Work%Evaluation%StructuralTargetZero(nBins),STAT=AllocationError)
    END ASSOCIATE
    IF ( AllocationError /= 0 ) THEN
      Status%Code = 5
      Status%Reason = 'Could not allocate value-only physical rate storage.'
      RETURN
    END IF
    Work%Evaluation%StructuralTargetZero = .FALSE.
    IF(Stage%CollectProcessSources)THEN
      ALLOCATE(Work%Evaluation%Rates%SigmaByProcess(nBins,nC), &
               Work%SpectralSourceByProcess(4,nBins,nC),STAT=AllocationError)
      IF(AllocationError/=0)THEN
        Status%Code=5
        Status%Reason='Could not allocate requested process-source diagnostics.'
        RETURN
      END IF
    END IF
    IF(Stage%BoundMuonCoefficients)THEN
      ALLOCATE(Work%Evaluation%Point%LogFermiDirac(nBins), &
               Work%Evaluation%Point%LogFermiDiracVacancy(nBins),STAT=AllocationError)
      IF(AllocationError/=0)THEN
        Status%Code=5
        Status%Reason='Could not allocate the selected C normalization data.'
        RETURN
      END IF
    END IF
    CALL InitializeAcceptanceWork(Stage%nEnergy,Stage%nSpecies,Work%AcceptanceWork,Error)
    IF ( Error == 0 ) CALL InitializeCoupledLeptonExchange(Stage%Reactions,Work%LeptonWork,Error)
    IF ( Error /= 0 ) THEN
      Status%Code = Error
      Status%Reason = 'Acceptance or structural lepton workspace initialization failed.'
      RETURN
    END IF
    CALL LinearLeastSquares_LWORK('N',nVariables,nColumns,1,Work%AndersonA(:,:,1), &
                                  nVariables,Work%AndersonB,nVariables,QueryWork,LeastWorkLength)
    ALLOCATE(Work%AndersonWork(LeastWorkLength,1),STAT=AllocationError)
    IF ( AllocationError /= 0 ) THEN
      Status%Code = 5
      Status%Reason = 'Could not allocate original Anderson least-squares scratch.'
      RETURN
    END IF
    Work%nBins = nBins
    Work%nVariables = nVariables
    Work%FamilyOffset = nNativeMoments*nBins
    Work%MomentumOffset = Work%FamilyOffset+nLeptonFamilies
    Work%HistoryCapacity = HistoryLength
    Work%Ready = .TRUE.
    Status%Code = 0
  END SUBROUTINE InitializeCoupledAnderson

  SUBROUTINE FinalizeCoupledAnderson(Work)
    ! Release caller-owned values/history by intrinsic allocatable assignment.
    ! No physical state, library setting or solver selection is changed.
    ! Work may be uninitialized or partially allocated after a failed setup;
    ! default assignment releases every allocatable component. Called by the
    ! initializer and the application adapter after the spatial-node loop.
    TYPE(CoupledAndersonWorkspaceType), INTENT(out) :: Work
    !TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    !Work = CoupledAndersonWorkspaceType()
  END SUBROUTINE FinalizeCoupledAnderson

  SUBROUTINE SolveNeutrinoMatterCoupling_Anderson(Stage, Options, ComputeCoefficients, Work, Result, Status)
    ! Execute the single conserved-variable Anderson loop of sec:couplednative.
    ! Stage/Options are immutable; ComputeCoefficients is the existing values
    ! routine, called once per evaluated iterate with NeedDerivative false.
    ! Work is private initialized storage; Result/Status must not alias it.
    ! Only Result%Accepted authorizes application output. Numerical failures
    ! return their operation/state; there is no fallback or process-local abort.
    ! Result%NativeIncrement(4,nEnergy*nSpecies) has the same bin-major order
    ! as Stage%Native. Result%State%MatterTransfer=(electron family,muon family,
    ! energy,momentum1:3) is independent finite exchange with the radiation.
    ! The application owns metric factors, units and MPI abort. Coefficient
    ! and iteration budgets are taken from Options without hidden ceilings.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CollisionOptionsType), INTENT(in) :: Options
    PROCEDURE(ComputeCollisionCoefficientsInterface) :: ComputeCoefficients
    TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    TYPE(CollisionStageResultType), INTENT(out) :: Result
    TYPE(CollisionStatusType), INTENT(out) :: Status
    TYPE(CollisionRequestType) :: Request
    TYPE(CollisionStatusType) :: EvaluationStatus
    INTEGER :: Error, FailureBin, iBin, iIteration, iSpecies, iFamily
    REAL(DP) :: ChargeSign, CandidateTemperature, ForwardReference(4), CoefficientMaterial(3)
    LOGICAL :: HaveCoefficientMaterial
    INTEGER(INT64) :: StartTick, TickRate, CurrentTick, RecoveryTick
    CHARACTER(192) :: DecodeReason, UpdateReason

    Status = CollisionStatusType()
    Status%PointIndex = Stage%PointIndex
    Status%Operation = 'coupled Anderson stage'
    Status%Reason = 'A matching initialized coupled Anderson workspace is required.'
    Result%Accepted = .FALSE.
    IF ( .NOT.Work%Ready ) RETURN
    IF ( Work%nBins /= Stage%nEnergy*Stage%nSpecies ) RETURN
    IF ( Stage%dt < 0.0_DP .OR. Options%MaxUpdates < 0 ) RETURN
    Work%Options = Options
    HaveCoefficientMaterial = .FALSE.
    Work%State = 0.0_DP
    Work%MapValue = 0.0_DP
    Work%MapChange = 0.0_DP
    Work%nHistory = 0
    Work%InitialEvaluation = .TRUE.
    Work%HasSelectedTemperature = .FALSE.
    Work%Acceptance = CollisionAcceptanceType()
    Work%Metrics = CollisionAcceptanceResultType()
    Work%InitialRadiationNorm = 0.0_DP
    Work%PhysicalState%Material = [Stage%IncomingMaterial(2:4),Stage%IncomingBeta]
    Work%PhysicalState%SpecificEnergy = Stage%IncomingEnergy
    Work%PhysicalState%MatterTransfer = 0.0_DP
    Work%PhysicalState%Change = 0.0_DP
    IF ( Stage%dt == 0.0_DP .OR. .NOT.Stage%InteractionsEnabled ) THEN
      Result%State = Work%PhysicalState
      Result%NativeIncrement = RESHAPE(Work%State(:4*Work%nBins),[4,Work%nBins])
      Result%Radiation%Occupations = Stage%PrimitiveEstimate(1,:)
      Result%Radiation%Flux = Stage%PrimitiveEstimate(2:4,:)
      Result%Accepted = .TRUE.
      Status%Code = 0
      Status%Reason = 'Exact zero conserved collision increment.'
      RETURN
    END IF
    CALL SYSTEM_CLOCK(StartTick,TickRate)
    RecoveryTick = StartTick
    CALL InitializeIncomingRadiation(Stage%Native, &
      Stage%PrimitiveEstimate, &
      Stage%IncomingBeta, &
      Stage%Cap, &
      Stage%InteractionsEnabled, &
      Options%MaxRecoveryIterations, &
      Work%Incoming, &
      Error, &
      FailureBin)
    CALL SYSTEM_CLOCK(CurrentTick)
    IF ( TickRate > 0_INT64 ) Status%RecoverySeconds = REAL(CurrentTick-RecoveryTick,DP)/REAL(TickRate,DP)
    IF ( Error /= 0 ) THEN
      Status%Code = Error
      Status%Operation = 'incoming Anderson recovery'
      WRITE(Status%Reason,'(A,I0)') 'Existing incoming conversion failed in energy/species bin ',FailureBin
      RETURN
    END IF
    Status%RecoverySteps = SUM(Work%Incoming%Recovery%Iterations)
    ! sec:limitedincoming: the collision problem starts AFTER entry limiting.
    ! Preserve only C2P roundoff as NativeDefect. Record physical limiting in
    ! Result; the application adds it to radiation output, never to the fluid.
    Result%LimitingNativeIncrement=Work%Incoming%LimitingNativeIncrement
    DO iBin=1,Work%nBins
      iSpecies=(iBin-1)/Stage%nEnergy+1
      iFamily=(iSpecies+1)/2
      ChargeSign=1.0_DP
      IF(MOD(iSpecies,2)==0)ChargeSign=-1.0_DP
      Result%LimitingMoments(iFamily)=Result%LimitingMoments(iFamily) &
        +ChargeSign*Stage%NumberWeights(iBin)*Result%LimitingNativeIncrement(1,iBin)
      Result%LimitingMoments(4:7)=Result%LimitingMoments(4:7) &
        +Stage%EnergyWeights(iBin)*Work%Incoming%ExchangeDefect(:,iBin)
    END DO
    Work%Incoming%Native=Work%Incoming%Native+Work%Incoming%LimitingNativeIncrement
    Work%Incoming%ExchangeDefect=0.0_DP
    Work%Incoming%ExchangeFromRecovery=.FALSE.

    Work%PrimitiveBefore = Work%Incoming%Primitive
    Work%PrimitiveAfter = Work%Incoming%Primitive
    Work%RecoveryEstimate = Work%Incoming%Primitive
    Work%CandidateLimitingNative = 0.0_DP
    Work%CandidateLimitingMoments = 0.0_DP
    Result%IncomingNativeDefect = Work%Incoming%NativeDefect
    Result%IncomingExchangeFromRecovery = Work%Incoming%ExchangeFromRecovery
    DO iBin = 1, Work%nBins
      CALL ComputeMinerboPressure_Scalar(Work%Incoming%Primitive(1,iBin),Work%Incoming%Primitive(2:4,iBin), &
        Work%PressureReference(:,:,iBin),Error)
      IF ( Error /= 0 ) THEN
        CALL SetFailure(Error,'incoming closure','Existing reference pressure calculation failed.')
        RETURN
      END IF
      ! Freeze the actual forward defect against the limited native reference.
      ! Subtracting a limiter change from the old defect can erase a smaller
      ! C2P discrepancy when that old defect includes substantial limiting.
      ForwardReference(1) = Work%Incoming%Primitive(1,iBin) &
        +DOT_PRODUCT(Stage%IncomingBeta,Work%Incoming%Primitive(2:4,iBin))
      ForwardReference(2:4) = Work%Incoming%Primitive(2:4,iBin) &
        +MATMUL(Work%PressureReference(:,:,iBin),Stage%IncomingBeta)
      Work%Incoming%NativeDefect(:,iBin) = ForwardReference-Work%Incoming%Native(:,iBin)
    END DO
    Result%IncomingNativeDefect = Work%Incoming%NativeDefect
    ! The initial zero-increment state uses the same finite identities as
    ! every later candidate. Reuse its already recovered absolute primitives;
    ! do not define a different residual by dropping the signed input defect.
    Work%PhysicalState%Change(1,:) = -Work%Incoming%NativeDefect(1,:)
    Work%PhysicalState%MatterTransfer(3) = &
      -DOT_PRODUCT(Stage%EnergyWeights,Work%Incoming%NativeDefect(1,:))
    Work%PhysicalState%SpecificEnergy = Stage%IncomingEnergy-Work%PhysicalState%MatterTransfer(3)

    DO iIteration = 0, Options%MaxUpdates
      IF ( .NOT.Work%InitialEvaluation ) THEN
        IF ( .NOT.Work%HasSelectedTemperature ) THEN
          CALL DecodeConservedState(Stage,Work,Error,DecodeReason)
          IF ( Error /= 0 ) THEN
            CALL SetFailure(Error,'conserved momentum/energy conversion',DecodeReason)
            EXIT
          END IF
        END IF
      ELSE
        Work%NativeChange = 0.0_DP
        Work%FluxChange = 0.0_DP
      END IF
      Request = CollisionRequestType()
      Request%RecoverTemperature = .NOT.Work%InitialEvaluation.AND..NOT.Work%HasSelectedTemperature
      IF ( Work%InitialEvaluation ) Request%RecoverTemperature = &
        Work%PhysicalState%SpecificEnergy /= Stage%IncomingEnergy
      IF ( Work%HasSelectedTemperature ) Work%PhysicalState%Material(1) = Work%SelectedTemperature
      Request%SpecificEnergy = Work%PhysicalState%SpecificEnergy
      IF ( HaveCoefficientMaterial .AND. .NOT.Request%RecoverTemperature ) THEN
        IF ( ALL(Work%PhysicalState%Material(1:3) == CoefficientMaterial) ) THEN
          ! At this fixed point-stage density, grid, masks and cap are
          ! immutable. Existing target/kernel owners depend on T,Ye,Ym,
          ! not Beta or the changing neutrino moments. Reuse only exactly
          ! identical material inputs through the existing request interface.
          ! Collision currents below still use the new radiation every time.
          Request%NeedEquilibrium = .FALSE.
          Request%NeedMicrophysics = .FALSE.
        END IF
      END IF
      IF ( Request%NeedMicrophysics .AND. Status%CoefficientEvaluations >= Options%MaxCoefficientEvaluations ) THEN
        CALL SetFailure(7,'opacity evaluation limit','The supplied opacity-call limit was reached.')
        EXIT
      END IF
      CALL ComputeCoefficients(Stage,Work%PhysicalState%Material,Request,Work%Evaluation,EvaluationStatus)
      Status%CoefficientCalls = Status%CoefficientCalls + 1
      Status%CoefficientEvaluations = Status%CoefficientEvaluations + EvaluationStatus%CoefficientEvaluations
      Status%TargetEvaluations = Status%TargetEvaluations + EvaluationStatus%TargetEvaluations
      Status%ForwardEOSEvaluations = Status%ForwardEOSEvaluations + EvaluationStatus%ForwardEOSEvaluations
      IF ( EvaluationStatus%Code /= 0 ) THEN
        CALL SetFailure(EvaluationStatus%Code,EvaluationStatus%Operation,EvaluationStatus%Reason)
        EXIT
      END IF
      Work%PhysicalState%Material(1) = Work%Evaluation%RecoveredTemperature
      CoefficientMaterial = Work%PhysicalState%Material(1:3)
      HaveCoefficientMaterial = .TRUE.
      Work%HasSelectedTemperature = .FALSE.
      CALL SYSTEM_CLOCK(RecoveryTick)
      CALL EvaluateConservedResidual(Stage,Work,Error)
      CALL SYSTEM_CLOCK(CurrentTick)
      Status%SourceEvaluations = Status%SourceEvaluations+1
      IF ( TickRate > 0_INT64 ) Status%SourceSeconds = Status%SourceSeconds &
        +REAL(CurrentTick-RecoveryTick,DP)/REAL(TickRate,DP)
      IF ( Error /= 0 ) THEN
        CALL SetFailure(Error,'physical collision residual','Current/closure/acceptance calculation failed.')
        EXIT
      END IF
      IF ( .NOT.Work%Acceptance%Ready ) THEN
        CALL InitializeAcceptance_TwoMoment_OrderV(Stage%nEnergy,Stage%nSpecies,Stage%NumberWeights, &
          Stage%EnergyWeights,Work%Incoming%Primitive,Stage%Cap,Work%Residual%Radiation,Work%Damping, &
          Options%MaxCorrections,Work%Acceptance,Error)
        IF ( Error /= 0 ) THEN
          CALL SetFailure(Error,'physical acceptance initialization','Existing normalization calculation failed.')
          EXIT
        END IF
        Work%InitialRadiationNorm = 0.0_DP
        Work%InitialRadiationNorm(:Stage%nSpecies) = Work%Acceptance%InitialRadiationNorm
      END IF
      CALL CheckAcceptance_TwoMoment_OrderV(Work%Acceptance,Work%Evaluation%Point, &
        Work%PhysicalState%Material(4:6),Work%PhysicalState%Material(2:3), &
        Stage%IncomingMaterial(3:4),Stage%ActiveMatter(1:2),Work%Residual,Work%Damping,Stage%Rtol,Stage%SourceTolerance, &
        Work%AcceptanceWork,Work%Metrics,Error)
      IF ( Error /= 0 ) THEN
        CALL SetFailure(Error,'physical acceptance','Existing physical acceptance calculation failed.')
        EXIT
      END IF
      IF ( Work%InitialEvaluation ) Result%FirstRadiationScale = Work%Metrics%SpeciesScale
      IF ( Work%Metrics%Accepted .AND. NativeConsistencyPasses(Stage,Work) ) THEN
        Result%Accepted = .TRUE.
        Status%Code = 0
        Status%Operation = 'balanced coupled Anderson accepted'
        Status%Reason = 'Conserved radiation, closure, roundoff balance and direct source tests pass.'
        EXIT
      END IF
      IF ( iIteration == Options%MaxUpdates ) THEN
        CALL SetFailure(7,'coupled Anderson iteration limit','Actual physical tests have not converged.')
        EXIT
      END IF
      Work%Anchor = Work%State
      CALL SYSTEM_CLOCK(RecoveryTick)
      CALL FormConservedMap(Stage,Work,Error,UpdateReason)
      CALL SYSTEM_CLOCK(CurrentTick)
      ! Existing application counters retain their fields: for this map they
      ! count/time capped loss plus shared lepton correction, not a dense solve.
      Status%NumberBlockSolves = Status%NumberBlockSolves+1
      IF ( TickRate > 0_INT64 ) Status%NumberBlockSeconds = Status%NumberBlockSeconds &
        +REAL(CurrentTick-RecoveryTick,DP)/REAL(TickRate,DP)
      IF ( Error /= 0 ) THEN
        CALL SetFailure(Error,'capped loss and shared lepton correction',UpdateReason)
        EXIT
      END IF
      IF ( ALL(Work%MapChange==0.0_DP) ) THEN
        CALL SetFailure(7,'primary collision-map stagnation','Zero map change with failed physical acceptance.')
        EXIT
      END IF
      Work%CandidateStep = Work%MapChange
      CandidateTemperature = Work%PhysicalState%Material(1)
      CALL RestrictPrimaryCandidate(Stage,Work,CandidateTemperature,Status,Error,UpdateReason, &
        UseRawMap_Option=.TRUE.)
      IF ( Error /= 0 ) THEN
        CALL SetFailure(Error,'primary collision-map admissibility',UpdateReason)
        EXIT
      END IF
      Work%MapValue = Work%State
      Work%MapChange = Work%CandidateStep
      Work%State = Work%Anchor
      CALL AdvanceAnderson(Stage,Work,Status,Error,UpdateReason)
      IF ( Error /= 0 ) THEN
        CALL SetFailure(Error,'Anderson history update',UpdateReason)
        EXIT
      END IF
      Work%InitialEvaluation = .FALSE.
      Status%Updates = Status%Updates + 1
      CALL SYSTEM_CLOCK(CurrentTick)
      IF ( TickRate > 0_INT64 .AND. Options%MaxWallTime > 0.0_DP ) THEN
        IF ( REAL(CurrentTick-StartTick,DP)/REAL(TickRate,DP) > Options%MaxWallTime ) THEN
          CALL SetFailure(7,'coupled Anderson time limit','The supplied stage time limit was reached.')
          EXIT
        END IF
      END IF
    END DO
    Result%State = Work%PhysicalState
    Result%Radiation = Work%Evaluation%Point
    Result%NativeIncrement = Work%NativeChange
    Result%Metrics = Work%Metrics
    Result%InitialRadiationNorm = Work%InitialRadiationNorm
    Result%FamilySource = Work%FamilySource
    IF(Stage%CollectProcessSources)THEN
      Result%SourceByProcess=Work%SourceByProcess
      Result%SpectralSourceByProcess=Work%SpectralSourceByProcess
    END IF
    IF ( Result%Accepted ) THEN
      Result%LimitingNativeIncrement = Result%LimitingNativeIncrement+Work%CandidateLimitingNative
      Result%LimitingMoments = Result%LimitingMoments+Work%CandidateLimitingMoments
    END IF

  CONTAINS
    SUBROUTINE SetFailure(Code,Operation,Reason)
      ! Preserve the actual failed operation; no additional numerical work.
      INTEGER, INTENT(in) :: Code
      CHARACTER(*), INTENT(in) :: Operation, Reason
      Status%Code = Code
      Status%Operation = Operation
      Status%Reason = Reason
    END SUBROUTINE SetFailure
  END SUBROUTINE SolveNeutrinoMatterCoupling_Anderson

  SUBROUTINE DecodeConservedState(Stage,Work,Error,Reason)
    ! Evaluate a native-increment candidate through the existing C2P/EOS
    ! owners (sec:couplednative). Independent State is unchanged. Outputs
    ! are before/after radiation, finite matter energy, and one candidate's
    ! final limiter tally. RecoveryEstimate is a disjoint fixed guess for
    ! the current probe sequence. LastRecoverySteps counts actual C2P work.
    ! No rate/target query; failures are returned, not repaired or switched.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    INTEGER, INTENT(out) :: Error
    CHARACTER(*), INTENT(out) :: Reason
    INTEGER :: FailureBin
    REAL(DP) :: TemperatureGuess
    CHARACTER(192) :: LocalReason
    Work%NativeChange = RESHAPE(Work%State(:Work%FamilyOffset),[4,Work%nBins])
    TemperatureGuess = Work%PhysicalState%Material(1)
    CALL RecoverCoupledNativeState_OrderV(Stage, &
      Work%Options, &
      Work%Incoming, &
      Work%NativeChange, &
      Work%State(Work%FamilyOffset+1:Work%MomentumOffset), &
      Work%State(Work%MomentumOffset+1:), &
      Work%RecoveryEstimate, &
      TemperatureGuess, &
      Work%PrimitiveBefore, &
      Work%PrimitiveAfter, &
      Work%PhysicalState%Change, &
      Work%PhysicalState%MatterTransfer, &
      Work%PhysicalState%Material, &
      Work%PhysicalState%SpecificEnergy, &
      Work%CandidateLimitingNative, &
      Work%CandidateLimitingMoments, &
      Work%LastRecoverySteps, &
      Error, &
      FailureBin, &
      LocalReason)
    Reason = LocalReason
    IF ( Error /= 0 .AND. FailureBin /= 0 ) &
      WRITE(Reason,'(A,A,I0)') TRIM(LocalReason),' Bin ',FailureBin
    IF ( Error == 0 ) Work%FluxChange = Work%PhysicalState%Change(2:4,:)
  END SUBROUTINE DecodeConservedState

  SUBROUTINE EvaluateConservedResidual(Stage,Work,Error)
    ! Build actual native R/H/G and finite closure consistency at one state.
    ! Single canonical source traversal supplies values, physical inventories
    ! and frozen production/loss values. No coefficient derivative is requested.
    ! Only values are requested; no directional records or scratch are passed.
    ! Radiation has (4,nBins) native moment units; Conservation and MatterSource
    ! have the six MatterTransfer units/order. Their seven-entry inventories
    ! insert the tau-family row between the muon and energy rows. SourceInventory
    ! is a physical absolute-current sum, never an arithmetic-error estimate.
    ! Error propagates the first source/pressure status. The caller alone
    ! applies the unchanged acceptance equations to these computed values.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: Beta(3),BetaChange(3),AlphaValue
    REAL(DP) :: ExchangeIncrement(4),FrameRemainder(4),IntegratedChange(6),IntegratedFrame(4)
    REAL(DP) :: MovingSource(6),NumberInventory,EnergyInventory,MomentumInventory(3),FrameInventory(4)
    REAL(DP) :: NumberFrameInventory,LimiterDensityChange,LimiterFluxChange(3)
    REAL(DP) :: LeptonResidual(3),LeptonInventory(3)
    INTEGER :: iBin,iComponent

    Beta = Work%PhysicalState%Material(4:6)
    BetaChange = -Work%PhysicalState%MatterTransfer(4:6)
    ASSOCIATE ( Point => Work%Evaluation%Point )
      Point%Occupations = Work%PrimitiveAfter(1,:)
      Point%Flux = Work%PrimitiveAfter(2:4,:)
      Point%ActualVacancies = 1.0_DP-Point%Occupations
      Point%Departures = (Work%Incoming%Primitive(1,:)-Point%TargetValues)+Work%PhysicalState%Change(1,:) &
                         +(Work%PrimitiveAfter(1,:)-Work%PrimitiveBefore(1,:))
      Point%OccupationChanges = Work%PhysicalState%Change(1,:) &
                                +(Work%PrimitiveAfter(1,:)-Work%PrimitiveBefore(1,:))
      Point%FluxChanges = Work%PhysicalState%Change(2:4,:) &
                          +(Work%PrimitiveAfter(2:4,:)-Work%PrimitiveBefore(2:4,:))
      DO iBin = 1, Work%nBins
        IF ( Work%PrimitiveBefore(1,iBin) == 0.0_DP ) THEN
          Point%Departures(iBin) = -Point%TargetValues(iBin)
          Point%OccupationChanges(iBin) = -Work%Incoming%Primitive(1,iBin)
        END IF
        IF ( Work%PrimitiveBefore(1,iBin) <= Stage%Cap ) CYCLE
        ! On the capped branch the rate density is exactly Stage%Cap. Its
        ! departure must not inherit cancellation from the unlimited state.
        Point%Departures(iBin) = Stage%Cap-Point%TargetValues(iBin)
        Point%OccupationChanges(iBin) = Stage%Cap-Work%Incoming%Primitive(1,iBin)
        LimiterDensityChange = Stage%Cap-Work%PrimitiveBefore(1,iBin)
        LimiterFluxChange = (LimiterDensityChange/Work%PrimitiveBefore(1,iBin)) &
                            *Work%PrimitiveBefore(2:4,iBin)
        Point%FluxChanges(:,iBin) = Work%PhysicalState%Change(2:4,iBin)+LimiterFluxChange
      END DO
      Work%MuonDestruction=0.0_DP
      IF(Stage%CollectProcessSources)THEN
        CALL ComputeCollisionSources(Stage%Reactions,Point,Work%Evaluation%Rates, &
          SourceNumber=Work%Source(1,:),SourceFlux=Work%Source(2:4,:),Error=Error, &
          FamilySource_Option=Work%FamilySource,Production_Option=Work%Production, &
          Relaxation_Option=Work%Relaxation,AngularDamping_Option=Work%AngularDamping, &
          EnergyWeights_Option=Stage%EnergyWeights,SourceInventory_Option=Work%SourceInventory, &
          NativeSource_Option=Work%NativeSource,MuonDestruction_Option=Work%MuonDestruction, &
          SourceByProcess_Option=Work%SourceByProcess, &
          SpectralSourceByProcess_Option=Work%SpectralSourceByProcess)
      ELSE
      IF(Stage%ActiveMatter(2))THEN
        CALL ComputeCollisionSources(Stage%Reactions,Point,Work%Evaluation%Rates, &
                                        SourceNumber=Work%Source(1,:),SourceFlux=Work%Source(2:4,:),Error=Error, &
                                        FamilySource_Option=Work%FamilySource, &
                                        Production_Option=Work%Production,Relaxation_Option=Work%Relaxation,AngularDamping_Option=Work%AngularDamping, &
                                        EnergyWeights_Option=Stage%EnergyWeights,SourceInventory_Option=Work%SourceInventory, &
                                        NativeSource_Option=Work%NativeSource, &
                                        MuonDestruction_Option=Work%MuonDestruction)
      ELSE
        CALL ComputeCollisionSources(Stage%Reactions,Point,Work%Evaluation%Rates, &
                                        SourceNumber=Work%Source(1,:),SourceFlux=Work%Source(2:4,:),Error=Error, &
                                        FamilySource_Option=Work%FamilySource, &
                                        Production_Option=Work%Production,Relaxation_Option=Work%Relaxation,AngularDamping_Option=Work%AngularDamping, &
                                        EnergyWeights_Option=Stage%EnergyWeights,SourceInventory_Option=Work%SourceInventory, &
                                        NativeSource_Option=Work%NativeSource)
      END IF
      END IF
      IF ( Error /= 0 ) RETURN
      Work%Residual%Radiation = Work%NativeChange-Stage%dt*Work%Source
      Work%Damping(1,:) = 1.0_DP+Stage%dt*Work%Relaxation
      DO iComponent = 2, 4
        Work%Damping(iComponent,:) = 1.0_DP+Stage%dt*Work%AngularDamping
      END DO
      IntegratedChange = 0.0_DP
      IntegratedFrame = 0.0_DP
      Work%Residual%ConservationInventory = [ABS(Work%PhysicalState%MatterTransfer(1:2)),0.0_DP, &
                                             ABS(Work%PhysicalState%MatterTransfer(3:6))]
      Work%Residual%MatterSourceInventory = Work%Residual%ConservationInventory
      Work%Residual%TauConservation = 0.0_DP
      DO iBin = 1, Work%nBins
        AlphaValue = DOT_PRODUCT(Beta,Work%FluxChange(:,iBin)) &
                     +DOT_PRODUCT(BetaChange,Work%Incoming%Primitive(2:4,iBin))
        CALL ComputeMinerboPressureIncrement_Real(Work%Incoming%Primitive(1,iBin), &
                                                  Work%Incoming%Primitive(2:4,iBin),Work%PhysicalState%Change(1,iBin),Work%FluxChange(:,iBin), &
                                                  Work%PressureChange(:,:,iBin),Error,DnuNew_Option=Work%PrimitiveBefore(1,iBin), &
                                                  InuNew_Ortho_Option=Work%PrimitiveBefore(2:4,iBin))
        IF ( Error /= 0 ) RETURN
        ! PressureBefore belongs to the actual absolute recovered state.
        ! PressureReference+PressureChange loses an emptied spectral tail
        ! through cancellation. Keep PressureChange independently for the
        ! finite exchange identities below (design sec:closurebinding).
        CALL ComputeMinerboPressure_Scalar(Work%PrimitiveBefore(1,iBin), &
                                           Work%PrimitiveBefore(2:4,iBin),Work%PressureBefore(:,:,iBin),Error)
        IF ( Error /= 0 ) RETURN
        ! Check the actual absolute C2P density independently of the finite
        ! density change used by rates; do not make this check an identity.
        Work%RecoveredNativeChange(1,iBin) = &
          (Work%PrimitiveBefore(1,iBin)-Work%Incoming%Primitive(1,iBin))+AlphaValue &
          +Work%Incoming%NativeDefect(1,iBin)
        Work%RecoveredNativeChange(2:4,iBin) = Work%FluxChange(:,iBin)+MATMUL(Work%PressureChange(:,:,iBin),Beta) &
                                               +MATMUL(Work%PressureReference(:,:,iBin),BetaChange)+Work%Incoming%NativeDefect(2:4,iBin)
        ExchangeIncrement(1) = Work%NativeChange(1,iBin)+AlphaValue &
                               +Work%Incoming%ExchangeDefect(1,iBin)-Work%Incoming%NativeDefect(1,iBin)
        ExchangeIncrement(2:4) = Work%NativeChange(2:4,iBin)+Beta*Work%PhysicalState%Change(1,iBin) &
                                 +BetaChange*Work%Incoming%Primitive(1,iBin)+Work%Incoming%ExchangeDefect(2:4,iBin) &
                                 -Work%Incoming%NativeDefect(2:4,iBin)
        FrameRemainder(1) = DOT_PRODUCT(BetaChange,Work%Incoming%Primitive(2:4,iBin)) &
                            +DOT_PRODUCT(Beta,Work%FluxChange(:,iBin)-Work%NativeChange(2:4,iBin)) &
                            +Work%Incoming%ExchangeDefect(1,iBin)-Work%Incoming%NativeDefect(1,iBin)
        FrameRemainder(2:4) = BetaChange*Work%Incoming%Primitive(1,iBin) &
                              +Beta*(Work%PhysicalState%Change(1,iBin)-Work%NativeChange(1,iBin)) &
                              +Work%Incoming%ExchangeDefect(2:4,iBin)-Work%Incoming%NativeDefect(2:4,iBin)
        IntegratedChange(3:6) = IntegratedChange(3:6)+Stage%EnergyWeights(iBin)*ExchangeIncrement
        IntegratedFrame = IntegratedFrame+Stage%EnergyWeights(iBin)*FrameRemainder
        NumberFrameInventory = DOT_PRODUCT(ABS(Beta),ABS(Work%FluxChange(:,iBin))) &
                               +DOT_PRODUCT(ABS(BetaChange),ABS(Work%Incoming%Primitive(2:4,iBin)))
        NumberInventory = ABS(Work%NativeChange(1,iBin))
        EnergyInventory = NumberInventory+NumberFrameInventory &
                          +ABS(Work%Incoming%ExchangeDefect(1,iBin))+ABS(Work%Incoming%NativeDefect(1,iBin))
        MomentumInventory = ABS(Work%NativeChange(2:4,iBin))+ABS(Beta)*ABS(Work%PhysicalState%Change(1,iBin)) &
                            +ABS(BetaChange)*ABS(Work%Incoming%Primitive(1,iBin)) &
                            +ABS(Work%Incoming%ExchangeDefect(2:4,iBin))+ABS(Work%Incoming%NativeDefect(2:4,iBin))
        Work%Residual%ConservationInventory(4:7) = Work%Residual%ConservationInventory(4:7) &
                                                   +Stage%EnergyWeights(iBin)*[EnergyInventory,MomentumInventory]
        FrameInventory(1) = DOT_PRODUCT(ABS(BetaChange),ABS(Work%Incoming%Primitive(2:4,iBin))) &
                            +DOT_PRODUCT(ABS(Beta),ABS(Work%FluxChange(:,iBin))) &
                            +DOT_PRODUCT(ABS(Beta),ABS(Work%NativeChange(2:4,iBin))) &
                            +ABS(Work%Incoming%ExchangeDefect(1,iBin))+ABS(Work%Incoming%NativeDefect(1,iBin))
        FrameInventory(2:4) = ABS(BetaChange)*ABS(Work%Incoming%Primitive(1,iBin)) &
                              +ABS(Beta)*(ABS(Work%PhysicalState%Change(1,iBin))+ABS(Work%NativeChange(1,iBin))) &
                              +ABS(Work%Incoming%ExchangeDefect(2:4,iBin))+ABS(Work%Incoming%NativeDefect(2:4,iBin))
        Work%Residual%MatterSourceInventory(4:7) = Work%Residual%MatterSourceInventory(4:7) &
                                                   +Stage%EnergyWeights(iBin)*FrameInventory
      END DO
    END ASSOCIATE
    Work%Residual%Conservation = Work%PhysicalState%MatterTransfer-IntegratedChange
    CALL ComputeLeptonConservation(Stage,Work%State,LeptonResidual,LeptonInventory)
    Work%Residual%Conservation(1:2) = LeptonResidual(1:2)
    Work%Residual%TauConservation = LeptonResidual(3)
    Work%Residual%ConservationInventory(1:3) = LeptonInventory
    MovingSource(1:2) = Work%FamilySource(1:2)
    MovingSource(3) = Work%NativeSource(4)+DOT_PRODUCT(Beta,Work%NativeSource(5:7))
    MovingSource(4:6) = Work%NativeSource(5:7)+Beta*Work%NativeSource(4)
    Work%Residual%MatterSource = Work%PhysicalState%MatterTransfer-Stage%dt*MovingSource
    Work%Residual%MatterSource(3:6) = Work%Residual%MatterSource(3:6)-IntegratedFrame
    Work%Residual%MatterSourceInventory(1:3) = Work%Residual%MatterSourceInventory(1:3) &
                                               +Stage%dt*Work%SourceInventory(1:3)
    Work%Residual%MatterSourceInventory(4) = Work%Residual%MatterSourceInventory(4) &
                                             +Stage%dt*(Work%SourceInventory(4)+DOT_PRODUCT(ABS(Beta),Work%SourceInventory(5:7)))
    Work%Residual%MatterSourceInventory(5:7) = Work%Residual%MatterSourceInventory(5:7) &
                                               +Stage%dt*(Work%SourceInventory(5:7)+ABS(Beta)*Work%SourceInventory(4))
    Work%Residual%FamilySource = Work%FamilySource
    Work%Residual%NativeSource = Work%NativeSource
    Work%Residual%SourceInventory = Work%SourceInventory
    Work%Residual%HasNativeSource = .TRUE.
    Work%Residual%HasSourceInventory = .TRUE.
    Work%Residual%HasConservationInventory = .TRUE.
    Error = 0
  END SUBROUTINE EvaluateConservedResidual

  LOGICAL FUNCTION NativeConsistencyPasses(Stage,Work)
    ! Check all recovered native moments with the same physical species
    ! scale/Rtol, WITHOUT collision damping. This is a stage equation, not an
    ! incoming-recovery accuracy budget. Work is read-only; no rates are called.
    ! Called after physical residual evaluation. Return false for any component
    ! whose number-weighted species norm exceeds Stage%Rtol*SpeciesScale.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CoupledAndersonWorkspaceType), INTENT(in) :: Work
    REAL(DP) :: Values(Stage%nEnergy),NormValue,SpeciesDenominator
    INTEGER :: iSpecies,iComponent,FirstBin,LastBin
    NativeConsistencyPasses = .FALSE.
    DO iSpecies = 1, Stage%nSpecies
      FirstBin = (iSpecies-1)*Stage%nEnergy+1
      LastBin = iSpecies*Stage%nEnergy
      SpeciesDenominator = Work%Metrics%SpeciesScale(iSpecies)
      DO iComponent = 1, 4
        Values = SQRT(Stage%NumberWeights(FirstBin:LastBin)) &
          *(Work%RecoveredNativeChange(iComponent,FirstBin:LastBin)-Work%NativeChange(iComponent,FirstBin:LastBin))
        CALL VectorNorm2(Stage%nEnergy,Values,1,NormValue)
        IF ( .NOT.(NormValue <= Stage%Rtol*SpeciesDenominator) ) RETURN
      END DO
    END DO
    NativeConsistencyPasses = .TRUE.
  END FUNCTION NativeConsistencyPasses

  SUBROUTINE FormConservedMap(Stage,Work,Error,Reason)
    ! Single native coupled map, authoritative sec:couplednative. Reuse
    ! current actual production/loss and microscopic coefficients. The
    ! family correction has finite piecewise algebra, no inner iteration.
    ! MapValue/MapChange store independent conserved increments. Arrays
    ! are private/disjoint; no EOS, recovery, coefficient or target query.
    ! Error returns the failing capped-loss, closure or family operation.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    INTEGER, INTENT(out) :: Error
    CHARACTER(*), INTENT(out) :: Reason
    REAL(DP) :: Beta(3), FamilyChange(3), PrimitiveStep(4,Work%nBins), NativeStep(4,Work%nBins)
    REAL(DP) :: PressureIncrement(3,3), UnitPressure(3,3), NativeMomentum(3), DensityChange, DensityAfter
    INTEGER :: iBin, iComponent
    REAL(DP) :: ProposalDeparture(Work%nBins)
    REAL(DP) :: NativeDensityFactor(4,Work%nBins),NativeCorrection(4)
    REAL(DP) :: MuonResponse(2),MuonCapacity,MuonDegeneracy
    MuonResponse=0.0_DP
    IF(Stage%ActiveMatter(2))THEN
      ! sec:coupledmaterialresponse: MuonCapacity estimates the classical
      ! charged-particle plus antiparticle fraction at fixed temperature.
      ! MuonZeroCapacity supplies its finite pair-symmetric estimate when
      ! Material(3) or MuonChemicalPotential is zero. Both values come from
      ! this candidate's common EOS/target query; physical rates are unchanged.
      MuonCapacity=Work%Evaluation%MuonZeroCapacity
      IF(Work%PhysicalState%Material(3)/=0.0_DP &
        .AND.Work%Evaluation%MuonChemicalPotential/=0.0_DP)THEN
        MuonDegeneracy=ABS(Work%Evaluation%MuonChemicalPotential) &
          /(BoltzmannConstant*Work%PhysicalState%Material(1))
        IF(MuonDegeneracy>0.0_DP) &
          MuonCapacity=ABS(Work%PhysicalState%Material(3))/TANH(MuonDegeneracy)
      END IF
      IF(MuonCapacity>0.0_DP)THEN
        MuonResponse=Stage%dt*Work%MuonDestruction/MuonCapacity
      ELSE IF(ANY(Work%MuonDestruction>0.0_DP))THEN
        Error=3
        Reason='Muon material response has positive destruction but unresolved zero capacity.'
        RETURN
      END IF
    END IF
    Beta = Work%PhysicalState%Material(4:6)
    DO iBin = 1, Work%nBins
      CALL ComputeCappedRadiationLoss_OrderV(Work%Incoming%Native(:,iBin), &
        Work%PrimitiveBefore(1,iBin),Work%PrimitiveBefore(2:4,iBin),Work%PressureBefore(:,:,iBin), &
        Beta,Stage%dt,Stage%Cap,Work%Production(iBin),Work%Relaxation(iBin),Work%AngularDamping(iBin), &
        Work%Proposal(1,iBin),Work%Proposal(2:4,iBin),Error, &
        NativeResidual_Option=Work%Residual%Radiation(:,iBin),PrimitiveChange_Option=PrimitiveStep(:,iBin))
      IF ( Error /= 0 ) THEN
        WRITE(Reason,'(A,I0)') 'Capped moving radiation loss update failed in bin ',iBin
        RETURN
      END IF
      Work%ProposalChange(:,iBin) = Work%PhysicalState%Change(:,iBin)+PrimitiveStep(:,iBin)
      ProposalDeparture(iBin) = (Work%Incoming%Primitive(1,iBin)-Work%Evaluation%Point%TargetValues(iBin)) &
        +Work%ProposalChange(1,iBin)
      Work%FluxRatio(:,iBin) = 0.0_DP
      IF ( Work%Proposal(1,iBin) > 0.0_DP ) &
        Work%FluxRatio(:,iBin) = Work%Proposal(2:4,iBin)/Work%Proposal(1,iBin)
      Work%NumberFactor(iBin) = 1.0_DP+DOT_PRODUCT(Beta,Work%FluxRatio(:,iBin))
      ! Both algebraic corrections keep FluxRatio fixed. Evaluate this same
      ! unit pressure once and reuse it in both finite native conversions.
      CALL ComputeMinerboPressure_Scalar(1.0_DP,Work%FluxRatio(:,iBin),UnitPressure,Error)
      IF ( Error/=0 ) THEN
        Reason='Existing unit-occupation proposal pressure failed.'
        RETURN
      END IF
      ! Exact native number/flux factors per unit density change at this
      ! fixed FluxRatio. Reuse both the unit pressure and its Beta product.
      NativeDensityFactor(1,iBin)=Work%NumberFactor(iBin)
      NativeDensityFactor(2:4,iBin)=Work%FluxRatio(:,iBin)+MATMUL(UnitPressure,Beta)
      CALL ComputeMinerboPressureIncrement_Real(Work%PrimitiveBefore(1,iBin), &
        Work%PrimitiveBefore(2:4,iBin),PrimitiveStep(1,iBin),PrimitiveStep(2:4,iBin), &
        PressureIncrement,Error,DnuNew_Option=Work%Proposal(1,iBin),InuNew_Ortho_Option=Work%Proposal(2:4,iBin))
      IF ( Error /= 0 ) THEN
        Reason = 'Existing proposal pressure-increment calculation failed.'
        RETURN
      END IF
      ! Advance the independent native increments by the finite loss step.
      ! Do not reconstruct them through absolute C2P; its forward discrepancy
      ! is checked separately and is not part of Residual%Radiation.
      NativeStep(1,iBin) = PrimitiveStep(1,iBin)+DOT_PRODUCT(Beta,PrimitiveStep(2:4,iBin))
      NativeStep(2:4,iBin) = PrimitiveStep(2:4,iBin)+MATMUL(PressureIncrement,Beta)
      Work%ProposalNative(:,iBin) = Work%NativeChange(:,iBin)+NativeStep(:,iBin)
    END DO
    ! Total-number preconditioning precedes the shared family-source solve.
    ! A neutral number change can change CC/flavor currents; those physical
    ! source constraints must be imposed on the final proposal, not undone.
    Work%PopulationCorrection=0.0_DP
    CALL CorrectCoupledNumberMoment(Stage%Reactions,Work%Evaluation%Rates,Work%Evaluation%Point, &
      Stage%dt,Stage%Cap,Work%NumberFactor,Work%Relaxation,Work%Proposal(1,:), &
      Work%ProposalNative(1,:),ProposalDeparture,Work%LeptonWork,Work%PopulationCorrection,Error,Reason)
    IF ( Error/=0 ) RETURN
    DO iBin=1,Work%nBins
      IF ( Work%PopulationCorrection(iBin)==0.0_DP ) CYCLE
      PrimitiveStep(1,iBin)=PrimitiveStep(1,iBin)+Work%PopulationCorrection(iBin)
      PrimitiveStep(2:4,iBin)=PrimitiveStep(2:4,iBin) &
        +Work%FluxRatio(:,iBin)*Work%PopulationCorrection(iBin)
      Work%Proposal(1,iBin)=Work%Proposal(1,iBin)+Work%PopulationCorrection(iBin)
      Work%Proposal(2:4,iBin)=Work%Proposal(2:4,iBin) &
        +Work%FluxRatio(:,iBin)*Work%PopulationCorrection(iBin)
      ProposalDeparture(iBin)=ProposalDeparture(iBin)+Work%PopulationCorrection(iBin)
      NativeCorrection=NativeDensityFactor(:,iBin)*Work%PopulationCorrection(iBin)
      NativeStep(:,iBin)=NativeStep(:,iBin)+NativeCorrection
      Work%ProposalNative(:,iBin)=Work%ProposalNative(:,iBin)+NativeCorrection
      IF ( Work%Proposal(1,iBin)==0.0_DP ) THEN
        ! Preserve the exact physical vacuum before the following family
        ! correction: no cancellation of two large corrections may leave
        ! a negative native density or nonzero flux at this boundary.
        Work%Proposal(2:4,iBin)=0.0_DP
        PrimitiveStep(:,iBin)=-Work%PrimitiveBefore(:,iBin)
        Work%ProposalNative(:,iBin)=-Work%Incoming%Native(:,iBin)
        NativeStep(:,iBin)=Work%ProposalNative(:,iBin)-Work%NativeChange(:,iBin)
      END IF
      Work%ProposalChange(:,iBin)=Work%PhysicalState%Change(:,iBin)+PrimitiveStep(:,iBin)
    END DO
    CALL CorrectCoupledLeptonExchange(Stage%Reactions,Work%Evaluation%Rates,Work%Evaluation%Point, &
      Stage%dt,Stage%Cap,Work%NumberFactor,Work%Residual%Radiation(1,:),Work%Proposal(1,:), &
      Work%ProposalNative(1,:),ProposalDeparture,Work%LeptonWork,Work%PopulationCorrection,FamilyChange,Error,Reason, &
      MuonResponse_Option=MuonResponse,MuonChange_Option=Work%State(Work%FamilyOffset+2))
    IF ( Error/=0 ) RETURN
    NativeMomentum = 0.0_DP
    DensityChange = 0.0_DP
    DensityAfter = 0.0_DP
    DO iBin = 1, Work%nBins
      NativeCorrection=NativeDensityFactor(:,iBin)*Work%PopulationCorrection(iBin)
      Work%ProposalNative(:,iBin)=Work%ProposalNative(:,iBin)+NativeCorrection
      NativeStep(:,iBin)=NativeStep(:,iBin)+NativeCorrection
      IF ( Work%Proposal(1,iBin)+Work%PopulationCorrection(iBin) == 0.0_DP ) THEN
        ! The max(0,...) branch is exact vacuum in every moment. Form its
        ! native increment directly; cancelling separately rounded primitive
        ! and pressure changes can leave negative density and nonzero flux.
        Work%ProposalNative(:,iBin) = -Work%Incoming%Native(:,iBin)
        NativeStep(2:4,iBin) = Work%ProposalNative(2:4,iBin)-Work%NativeChange(2:4,iBin)
      END IF
      DensityChange = DensityChange+Stage%EnergyWeights(iBin) &
        *(PrimitiveStep(1,iBin)+Work%PopulationCorrection(iBin))
      DensityAfter = DensityAfter+Stage%EnergyWeights(iBin)*(Work%Proposal(1,iBin)+Work%PopulationCorrection(iBin))
      NativeMomentum = NativeMomentum+Stage%EnergyWeights(iBin) &
        *NativeStep(2:4,iBin)
    END DO
    Work%MapValue(:Work%FamilyOffset) = RESHAPE(Work%ProposalNative,[Work%FamilyOffset])
    ! sec:coupledmaterialresponse: FamilyChange contains the independent
    ! modeled source proposal; zero response gives the physical frozen source.
    ! Actual FamilySource and final R/H/G are unchanged. Keep it independent
    ! of the much larger signed radiation inventory. The frozen
    ! family correction and unchanged final conservation/source tests enforce
    ! their agreement to the prescribed roundoff and source tolerances.
    ! CorrectCoupledLeptonExchange leaves source-free families exactly zero.
    Work%MapValue(Work%FamilyOffset+1:Work%MomentumOffset) = FamilyChange(1:2)
    ! Solve the same finite momentum relation relative to its actual current
    ! defect. NativeMomentum and DensityChange contain this map's changes,
    ! not total changes from incoming radiation. Thus a vanished radiation
    ! step cannot conceal a nonzero Residual%Conservation(4:6).
    Work%MapValue(Work%MomentumOffset+1:) = Work%State(Work%MomentumOffset+1:) &
      +(NativeMomentum+Beta*DensityChange-Work%Residual%Conservation(4:6))/(1.0_DP+DensityAfter)
    DO iComponent = 1, 3
      IF ( .NOT.Stage%ActiveMatter(iComponent+3) ) Work%MapValue(Work%MomentumOffset+iComponent) = 0.0_DP
    END DO
    Work%MapChange = Work%MapValue-Work%State
    Error = 0
    Reason = ''
  END SUBROUTINE FormConservedMap

  SUBROUTINE ComputeLeptonConservation(Stage,State,LeptonResidual,LeptonInventory)
    ! Native family contraction, sec:coupledandersonfinitebalance.
    ! Stage(read-only) supplies nEnergy,nSpecies and NumberWeights(nBins),
    ! in its existing energy-within-species order. State(,in) has
    ! 4*nBins native radiation increments, electron/muon matter losses, then
    ! three matter momentum losses. Native density is every fourth entry.
    ! LeptonResidual/LeptonInventory(,out,3) are electron,muon,tau
    ! per-baryon changes and absolute sums; tau has no matter coordinate.
    ! Arrays are disjoint, extents validated by InitializeCoupledAnderson.
    ! Preserve the actual residual's summation order, including tau's sign.
    ! No recovery, rates, allocation or mutation of conserved inputs occurs.
    ! Callers: EvaluateConservedResidual and RestrictPrimaryCandidate.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    REAL(DP), INTENT(in) :: State(:)
    REAL(DP), INTENT(out) :: LeptonResidual(3),LeptonInventory(3)
    REAL(DP) :: IntegratedChange(2),ChargeSign,NativeDensityChange
    INTEGER :: iBin,iSpecies,iFamily,FamilyOffset
    FamilyOffset = nNativeMoments*Stage%nEnergy*Stage%nSpecies
    IntegratedChange = 0.0_DP
    LeptonResidual = 0.0_DP
    LeptonInventory = [ABS(State(FamilyOffset+1:FamilyOffset+2)),0.0_DP]
    DO iBin = 1, Stage%nEnergy*Stage%nSpecies
      iSpecies = (iBin-1)/Stage%nEnergy+1
      iFamily = (iSpecies+1)/2
      ChargeSign = 1.0_DP
      IF ( MOD(iSpecies,2)==0 ) ChargeSign = -1.0_DP
      NativeDensityChange = State(nNativeMoments*(iBin-1)+1)
      IF ( iFamily<=nLeptonFamilies ) THEN
        IntegratedChange(iFamily) = IntegratedChange(iFamily) &
          +ChargeSign*Stage%NumberWeights(iBin)*NativeDensityChange
      ELSE
        LeptonResidual(3) = LeptonResidual(3)-ChargeSign*Stage%NumberWeights(iBin)*NativeDensityChange
      END IF
      LeptonInventory(iFamily) = LeptonInventory(iFamily)+Stage%NumberWeights(iBin)*ABS(NativeDensityChange)
    END DO
    LeptonResidual(1:2) = State(FamilyOffset+1:FamilyOffset+2)-IntegratedChange
  END SUBROUTINE ComputeLeptonConservation

  LOGICAL FUNCTION AndersonConservationPasses(Stage,State,AnchorResidual,AnchorTest)
    ! Primary coefficient-ray constraint, sec:coupledandersonfinitebalance.
    ! State(,in,nVariables) is the actual rounded candidate. Stage and
    ! AnchorResidual(,in,3)/AnchorTest(integer,in,3) are immutable.
    ! AnchorTest uses the SAME scalar owner as final acceptance. Families
    ! passing there must still pass; unfinished anchors permit only passing
    ! or non-increasing absolute defects. Final acceptance is never changed.
    ! Return false for any invalid comparison. No physical state adjustment,
    ! allocation, EOS, C2P, opacity or collision-source evaluation is made.
    ! Called only by RestrictPrimaryCandidate for Anderson extrapolation.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    REAL(DP), INTENT(in) :: State(:),AnchorResidual(3)
    INTEGER, INTENT(in) :: AnchorTest(3)
    REAL(DP) :: LeptonResidual(3),LeptonInventory(3)
    INTEGER :: iFamily,TestStatus,Error
    CALL ComputeLeptonConservation(Stage,State,LeptonResidual,LeptonInventory)
    AndersonConservationPasses = .FALSE.
    DO iFamily = 1, Stage%nSpecies/2
      CALL CheckConservation(LeptonResidual(iFamily),LeptonInventory(iFamily),TestStatus,Error)
      IF ( Error/=0 ) RETURN
      IF ( TestStatus==1 ) CYCLE
      IF ( AnchorTest(iFamily)==1 ) RETURN
      IF ( ABS(LeptonResidual(iFamily))>ABS(AnchorResidual(iFamily)) ) RETURN
    END DO
    AndersonConservationPasses = .TRUE.
  END FUNCTION AndersonConservationPasses

  SUBROUTINE RestrictPrimaryCandidate &
    (Stage,Work,TemperatureGuess,Status,Error,Reason,AllowZeroAcceleration_Option,UseRawMap_Option)
    ! sec:coupledimplicitblock primary admissibility, explicitly approved.
    ! Work%Anchor(nVariables) is a known admissible independent conserved state;
    ! Work%CandidateStep(nVariables) is its proposed independent finite change.
    ! These arrays are disjoint from Work%State and accessed only through
    ! Work; do not pass Work together with writable subobjects as aliases. On success Work contains the EXACT
    ! tested state/decoder result/T, and Work%CandidateStep is the same fraction of
    ! its original value. One fraction applies to all independent components.
    ! Test full change first, then bracket midpoints toward Work%Anchor; one
    ! half is the midpoint construction, not a physical/tunable damping rate.
    ! No opacity/target/source call, alternate direction or rescue occurs.
    ! Anderson probes first check the native linear family identities; an
    ! excessive defect shrinks the SAME coefficient ray before C2P/EOS work.
    ! Other probes call the original Anderson radiation C2P and EOS inversion.
    ! Existing EOS receives native density/energy/composition/temperature.
    ! Error2 means no representable admissible advance; Reason retains the
    ! last physical rejection. Status counts all actual probes and elapsed
    ! decoder/EOS time. Called for raw map and accelerated primary proposal.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    REAL(DP), INTENT(in) :: TemperatureGuess
    ! Only the Anderson coefficient restriction permits zero extra movement:
    ! the primary map has already advanced and its output is the anchor.
    LOGICAL, OPTIONAL, INTENT(in) :: AllowZeroAcceleration_Option,UseRawMap_Option
    LOGICAL :: AllowZeroAcceleration,UseRawMap
    TYPE(CollisionStatusType), INTENT(inout) :: Status
    INTEGER, INTENT(out) :: Error
    CHARACTER(*), INTENT(out) :: Reason
    REAL(DP) :: StepFraction, NextFraction, RecoveredTemperature
    REAL(DP) :: AnchorResidual(3),AnchorInventory(3)
    INTEGER :: AnchorTest(3),iFamily
    INTEGER(INT64) :: StartTick,TickRate,EndTick
    CHARACTER(192) :: LastReason
    AllowZeroAcceleration = .FALSE.
    UseRawMap = .FALSE.
    IF ( PRESENT(AllowZeroAcceleration_Option) ) AllowZeroAcceleration = AllowZeroAcceleration_Option
    IF ( PRESENT(UseRawMap_Option) ) UseRawMap = UseRawMap_Option
    CALL SYSTEM_CLOCK(StartTick,TickRate)
    Work%RecoveryEstimate = Work%PrimitiveBefore
    Work%PhysicalState%Material(1) = TemperatureGuess
    StepFraction = 1.0_DP
    LastReason = 'No prior rejected probe.'
    AnchorTest = 0
    IF ( AllowZeroAcceleration ) THEN
      CALL ComputeLeptonConservation(Stage,Work%Anchor,AnchorResidual,AnchorInventory)
      DO iFamily = 1, Stage%nSpecies/2
        CALL CheckConservation(AnchorResidual(iFamily),AnchorInventory(iFamily),AnchorTest(iFamily),Error)
        IF ( Error/=0 ) THEN
          Reason = 'Invalid native lepton conservation comparison at the Anderson anchor.'
          RETURN
        END IF
      END DO
    END IF
    DO
      Work%State = Work%Anchor+StepFraction*Work%CandidateStep
      ! The full primary output is already an independently stored value.
      ! Do not round-trip it through Anchor+(MapValue-Anchor), which can
      ! destroy an exact native zero at a population boundary.
      IF ( UseRawMap .AND. StepFraction == 1.0_DP ) Work%State = Work%MapValue
      Status%AdmissibilityProbes = Status%AdmissibilityProbes+1
      Work%PhysicalState%Material(1) = TemperatureGuess
      Error = 0
      IF ( AllowZeroAcceleration ) THEN
        IF ( .NOT.AndersonConservationPasses(Stage,Work%State,AnchorResidual,AnchorTest) ) THEN
          Error = 2
          Reason = 'Anderson coefficients amplify the native lepton conservation defect.'
        END IF
      END IF
      IF ( Error==0 ) THEN
        CALL DecodeConservedState(Stage,Work,Error,Reason)
        Status%RecoverySteps = Status%RecoverySteps+Work%LastRecoverySteps
        RecoveredTemperature = Work%PhysicalState%Material(1)
      END IF
      IF ( Error==0 ) THEN
        IF ( ALL(Work%State==Work%Anchor).AND.ANY(Work%CandidateStep/=0.0_DP) &
          .AND..NOT.AllowZeroAcceleration ) THEN
          Error = 2
          Reason = 'No representable admissible advance; last rejection: '//TRIM(LastReason)
        ELSE
          Work%CandidateStep = StepFraction*Work%CandidateStep
          IF ( ALL(Work%State == Work%Anchor) ) Work%CandidateStep = 0.0_DP
          Work%SelectedTemperature = RecoveredTemperature
          Work%PhysicalState%Material(1) = RecoveredTemperature
          Work%HasSelectedTemperature = .TRUE.
        END IF
        EXIT
      END IF
      Status%AdmissibilityRejections = Status%AdmissibilityRejections+1
      LastReason = Reason
      NextFraction = StepFraction*0.5_DP
      IF ( NextFraction<=0.0_DP.OR.NextFraction==StepFraction.OR.ALL(Work%State==Work%Anchor) ) THEN
        Error = 2
        Reason = 'No representable admissible advance: '//TRIM(LastReason)
        EXIT
      END IF
      StepFraction = NextFraction
    END DO
    CALL SYSTEM_CLOCK(EndTick)
    IF ( TickRate>0_INT64 ) Status%AdmissibilitySeconds = Status%AdmissibilitySeconds &
      +REAL(EndTick-StartTick,DP)/REAL(TickRate,DP)
  END SUBROUTINE RestrictPrimaryCandidate

  SUBROUTINE BoundAndersonCoefficientFraction(Work,StepFraction,Error)
    ! Native lower-cone constraint along the ORIGINAL common Anderson
    ! coefficient ray, sec:couplednative. Work is immutable; StepFraction in [0,1]
    ! multiplies every history coefficient and every conserved coordinate.
    ! Radial flux has exact affine inequalities N-M1>=0 and N+M1>=0.
    ! General flux uses N-|M| >= fraction*(|deltaM|-deltaN), the norm triangle
    ! inequality: sufficient, not the maximal nonradial conic interval.
    ! Normalize each tuple by its largest component before sums/norms; this
    ! is ordinary dimensionless geometry, not exponent/range machinery.
    ! Error0 valid (including zero acceleration),2 invalid incoming anchor.
    TYPE(CoupledAndersonWorkspaceType), INTENT(in) :: Work
    REAL(DP), INTENT(out) :: StepFraction
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: NativeAnchor(4),NativeStep(4),NativeEnd(4),TupleScale,FluxNorm
    REAL(DP) :: Offsets(2),Changes(2),OutwardChange,LocalFraction,AnchorMargin
    INTEGER :: iBin,FirstRow,iConstraint
    StepFraction = 1.0_DP
    Error = 2
    DO iBin = 1, Work%nBins
      FirstRow = 4*(iBin-1)+1
      NativeAnchor = Work%Incoming%Native(:,iBin)+Work%Anchor(FirstRow:FirstRow+3)
      NativeStep = Work%CandidateStep(FirstRow:FirstRow+3)
      CALL VectorNorm2(3,NativeAnchor(2:4),1,FluxNorm)
      IF ( .NOT.(NativeAnchor(1) >= FluxNorm) ) RETURN
      AnchorMargin = NativeAnchor(1)-FluxNorm
      TupleScale = MAX(MAXVAL(ABS(NativeAnchor)),MAXVAL(ABS(NativeStep)))
      IF ( TupleScale == 0.0_DP ) CYCLE
      AnchorMargin = AnchorMargin/TupleScale
      NativeAnchor = NativeAnchor/TupleScale
      NativeStep = NativeStep/TupleScale
      NativeEnd = NativeAnchor+NativeStep
      CALL VectorNorm2(3,NativeEnd(2:4),1,FluxNorm)
      IF ( NativeEnd(1) >= FluxNorm ) CYCLE
      IF ( ALL(NativeAnchor(3:4)==0.0_DP).AND.ALL(NativeStep(3:4)==0.0_DP) ) THEN
        Offsets = [NativeAnchor(1)-NativeAnchor(2),NativeAnchor(1)+NativeAnchor(2)]
        Changes = [NativeStep(1)-NativeStep(2),NativeStep(1)+NativeStep(2)]
        DO iConstraint = 1, 2
          IF ( Changes(iConstraint) >= 0.0_DP ) CYCLE
          LocalFraction = Offsets(iConstraint)/(-Changes(iConstraint))
          StepFraction = MIN(StepFraction,LocalFraction)
        END DO
      ELSE
        LocalFraction = AnchorMargin
        CALL VectorNorm2(3,NativeStep(2:4),1,OutwardChange)
        OutwardChange = OutwardChange-NativeStep(1)
        IF ( OutwardChange > 0.0_DP ) StepFraction = MIN(StepFraction,LocalFraction/OutwardChange)
      END IF
    END DO
    ! Inward rounding applies only at an actual active constraint, with no
    ! empirical safety multiplier. Exact zero is a valid constrained result.
    IF ( StepFraction > 0.0_DP .AND. StepFraction < 1.0_DP ) StepFraction = NEAREST(StepFraction,-1.0_DP)
    Error = 0
  END SUBROUTINE BoundAndersonCoefficientFraction

  SUBROUTINE AdvanceAnderson(Stage,Work,Status,Error,Reason)
    ! Existing affine Anderson history formula with one coefficient vector
    ! for every independent conserved increment. Reweight all raw history with
    ! current physical species/family scales. No normal-equation squaring of
    ! tiny populations, no history reset or alternate solver on failure.
    ! Work arrays are mutated; Stage is read-only. Error is the existing
    ! least-squares status, 2 for a nonzero row with zero physical scale,
    ! or 0 for a completed primary update. Reason identifies the failed operation.
    ! HistoryValue/HistoryChange have (nVariables,HistoryCapacity) entries.
    ! Original SolveLS_FP supplies one coefficient vector for all independent
    ! conserved coordinates. A reported library failure returns directly.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CoupledAndersonWorkspaceType), INTENT(inout) :: Work
    TYPE(CollisionStatusType), INTENT(inout) :: Status
    INTEGER, INTENT(out) :: Error
    CHARACTER(*), INTENT(out) :: Reason
    REAL(DP) :: SpeciesDenominator,BirthNorm,FamilyDenominator,RowNorm(Stage%nEnergy),MapTemperature
    INTEGER :: iBin,iSpecies,iField,iColumn,iRow,FirstBin,LastBin,HistorySlot

    INTEGER :: AndersonInfo(1)
    REAL(DP) :: MomentumScale, MomentumNorm, CoefficientFraction

    Error = 0
    Reason = 'Existing least-squares solve failed; no restart or fallback.'
    IF ( Work%nHistory == Work%HistoryCapacity ) THEN
      Work%HistoryValue(:,:Work%HistoryCapacity-1) = Work%HistoryValue(:,2:Work%HistoryCapacity)
      Work%HistoryChange(:,:Work%HistoryCapacity-1) = Work%HistoryChange(:,2:Work%HistoryCapacity)
      Work%nHistory = Work%nHistory-1
    END IF
    Work%nHistory = Work%nHistory+1
    HistorySlot = Work%nHistory
    Work%HistoryValue(:,HistorySlot) = Work%MapValue
    Work%HistoryChange(:,HistorySlot) = Work%MapChange
    IF ( HistorySlot == 1 ) THEN
      Work%State = Work%MapValue
      RETURN
    END IF
    Work%RowDenominator = 0.0_DP
    DO iSpecies = 1, Stage%nSpecies
      FirstBin = (iSpecies-1)*Stage%nEnergy+1
      LastBin = iSpecies*Stage%nEnergy
      ! Physical implicit birth scale activates an initially empty species.
      ! It is used only for history weighting, never to relax acceptance.
      RowNorm = SQRT(Stage%NumberWeights(FirstBin:LastBin))*Stage%dt*Work%Production(FirstBin:LastBin) &
        /(1.0_DP+Stage%dt*Work%Relaxation(FirstBin:LastBin))
      CALL VectorNorm2(Stage%nEnergy,RowNorm,1,BirthNorm)
      SpeciesDenominator = MAX(Work%Metrics%SpeciesScale(iSpecies),BirthNorm)
      DO iBin = FirstBin, LastBin
        DO iField = 1, nNativeMoments
          Work%RowDenominator((iBin-1)*4+iField) = SpeciesDenominator/SQRT(Stage%NumberWeights(iBin))
        END DO

      END DO
    END DO
    DO iField = 1, nLeptonFamilies
      FamilyDenominator = MAX(Work%Metrics%SourceScale(iField),ABS(Work%State(Work%FamilyOffset+iField)))
      Work%RowDenominator(Work%FamilyOffset+iField) = FamilyDenominator
    END DO
    MomentumScale = MAXVAL(Work%Residual%ConservationInventory(5:7))
    DO iColumn = 1, HistorySlot
      CALL VectorNorm2(3,Work%HistoryValue(Work%MomentumOffset+1:,iColumn),1,MomentumNorm)
      MomentumScale = MAX(MomentumScale,MomentumNorm)
      CALL VectorNorm2(3,Work%HistoryChange(Work%MomentumOffset+1:,iColumn),1,MomentumNorm)
      MomentumScale = MAX(MomentumScale,MomentumNorm)
    END DO
    Work%RowDenominator(Work%MomentumOffset+1:) = MomentumScale
    Work%AndersonF = 0.0_DP
    Work%AndersonG = 0.0_DP
    Work%AndersonG(:,:HistorySlot,1) = Work%HistoryValue(:,:HistorySlot)
    DO iRow = 1, Work%nVariables
      IF ( Work%RowDenominator(iRow) == 0.0_DP ) THEN
        IF ( ANY(Work%HistoryChange(iRow,:HistorySlot) /= 0.0_DP) ) THEN
          Error = 2
          WRITE(Reason,'(A,I0)') 'Nonzero map change has zero physical history scale in row ',iRow
          RETURN
        END IF
        CYCLE
      END IF
      Work%AndersonF(iRow,:HistorySlot,1) = Work%HistoryChange(iRow,:HistorySlot)/Work%RowDenominator(iRow)
    END DO
    Work%AndersonFm(:,1) = Work%AndersonF(:,HistorySlot,1)
    Work%AndersonGm(:,1) = Work%MapValue
    CALL SolveLS_FP([.TRUE.],Work%nVariables,Work%HistoryCapacity,HistorySlot, &
      Work%AndersonFm,Work%AndersonGm,Work%AndersonF,Work%AndersonG,Work%AndersonA,Work%AndersonB, &
      Work%AndersonAlpha,Work%AndersonTau,SIZE(Work%AndersonWork,1),Work%AndersonWork,Info_Option=AndersonInfo)
    Error = AndersonInfo(1)
    IF ( Error /= 0 ) THEN
      WRITE(Reason,'(A,I0)') 'Original SolveLS_FP status ',Error
      RETURN
    END IF
    Work%Anchor = Work%MapValue
    Work%CandidateStep = 0.0_DP
    DO iColumn = 1, HistorySlot-1
      Work%CandidateStep = Work%CandidateStep+Work%AndersonAlpha(iColumn,1) &
        *(Work%HistoryValue(:,iColumn)-Work%MapValue)
    END DO
    CALL BoundAndersonCoefficientFraction(Work,CoefficientFraction,Error)
    IF ( Error /= 0 ) THEN
      Reason = 'Invalid native anchor in Anderson coefficient constraint.'
      RETURN
    END IF
    IF ( CoefficientFraction == 0.0_DP ) THEN
      ! The feasible coefficient interval ends at zero acceleration. Keep
      ! the already decoded primary output; its full map change is nonzero.
      Work%State = Work%MapValue
      RETURN
    END IF
    Work%CandidateStep = CoefficientFraction*Work%CandidateStep
    IF(ALL(Work%Anchor+Work%CandidateStep==Work%Anchor))THEN
      ! This is the already decoded raw candidate in every conserved entry.
      ! Retain its C2P/EOS result and selected temperature, including when
      ! a nonzero increment rounds away. No second inverse is needed.
      Work%State=Work%MapValue
      Work%CandidateStep=0.0_DP
      RETURN
    END IF
    MapTemperature = Work%SelectedTemperature
    CALL RestrictPrimaryCandidate(Stage,Work,MapTemperature,Status,Error,Reason, &
      AllowZeroAcceleration_Option=.TRUE.)
  END SUBROUTINE AdvanceAnderson

END MODULE TwoMoment_CoupledAndersonSolverModule_OrderV
