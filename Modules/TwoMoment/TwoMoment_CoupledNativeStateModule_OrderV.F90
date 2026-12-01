MODULE TwoMoment_CoupledNativeStateModule_OrderV

  ! Candidate conversion for authoritative sec:couplednative. Owns no
  ! collision iteration, coefficients, equilibrium target or acceptance.
  ! Reuses original Anderson C2P, Minerbo closure and existing EOS inversion.
  ! Inputs are independent conserved increments from a fixed limited input.
  USE KindModule, ONLY: DP
  USE LinearAlgebraModule, ONLY: VectorNorm2
  USE TwoMoment_UtilitiesModule, ONLY: RecoverIncoming_TwoMoment
  USE TwoMoment_ClosureModule, ONLY: ComputeMinerboPressure_Scalar
  USE EquationOfStateModule_TABLE, ONLY: ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_CollisionTypesModule, ONLY: &
    CollisionStageType, CollisionOptionsType, IncomingRadiationType, &
    RadiationRecoveryInfoType
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: RecoverCoupledNativeState_OrderV

CONTAINS

  SUBROUTINE RecoverCoupledNativeState_OrderV (Stage, &
      Options, &
      Incoming, &
      NativeChange, &
      FamilyChange, &
      MomentumChange, &
      PrimitiveEstimate, &
      TemperatureEstimate, &
      PrimitiveBefore, &
      PrimitiveAfter, &
      PrimitiveChange, &
      MatterChange, &
      Material, &
      SpecificEnergy, &
      LimitingNativeChange, &
      LimitingMoments, &
      RecoveryIterations, &
      Error, &
      FailureBin, &
      Reason)
    ! Decode ONE candidate, sec:couplednative. No source/F0/opacity calls.
    ! Stage/Options/Incoming are immutable. NativeChange(4,nBins) is the
    ! authoritative BEFORE-limiting native radiation increment. FamilyChange(2)
    ! and MomentumChange(3) are independent matter losses in normalized
    ! conserved units. Positive FamilyChange decreases Ye/Ym. MomentumChange
    ! decreases orthonormal v/c. All radiation arrays use Stage's flattened
    ! energy/species order, dimensionless number and orthonormal flux moments.
    ! PrimitiveEstimate(4,nBins) and TemperatureEstimate seed existing owners;
    ! they cannot alias outputs. QR is caller-owned compatibility storage for
    ! the existing recovery interface, not a new inverse or accuracy request.
    ! PrimitiveBefore/After(4,nBins), PrimitiveChange(4,nBins),
    ! LimitingNativeChange(4,nBins) must be allocated disjoint output arrays.
    ! MatterChange(6)=(electron,muon,energy,momentum1:3); Material(6)=(T,Ye,Ym,
    ! beta1:3); SpecificEnergy and temperature use the existing EOS native
    ! units. LimitingMoments(7)=(electron,muon,tau,energy,momentum1:3) are ONLY
    ! this candidate's final limiter tally; do not accumulate them over trials.
    ! RecoveryIterations counts actual existing C2P iterations in this call.
    ! Error=0 success; 1 input/layout/domain; 2 native or recovered cone;
    ! otherwise existing recovery/closure/EOS status. FailureBin identifies
    ! radiation failures (zero for material failures). Reason names the owner.
    ! Partial outputs on failure are not physical candidates. There is no
    ! clipping of matter, extra recovery budget, Newton inverse or fallback.
    TYPE(CollisionStageType), INTENT(in) :: Stage
    TYPE(CollisionOptionsType), INTENT(in) :: Options
    TYPE(IncomingRadiationType), INTENT(in) :: Incoming
    REAL(DP), INTENT(in) :: NativeChange(:,:), FamilyChange(2), MomentumChange(3)
    REAL(DP), INTENT(in) :: PrimitiveEstimate(:,:), TemperatureEstimate
    REAL(DP), INTENT(out) :: PrimitiveBefore(:,:), PrimitiveAfter(:,:), PrimitiveChange(:,:)
    REAL(DP), INTENT(out) :: MatterChange(6), Material(6), SpecificEnergy
    REAL(DP), INTENT(out) :: LimitingNativeChange(:,:), LimitingMoments(7)
    INTEGER, INTENT(out) :: RecoveryIterations, Error, FailureBin
    CHARACTER(*), INTENT(out) :: Reason
    TYPE(RadiationRecoveryInfoType) :: Recovery
    REAL(DP) :: NativeCandidate(4), Beta(3), BetaNorm, NativeFluxNorm, PrimitiveFluxNorm
    REAL(DP) :: PressureBefore(3,3), PressureLoss(3,3), PrimitiveLoss(4), CapFraction
    REAL(DP) :: EnergyChange, CompositionSum, ChargeSign, LimitingExchange(4)
    INTEGER :: iBin, iSpecies, iFamily, nBins

    Error = 1
    FailureBin = 0
    RecoveryIterations = 0
    MatterChange = 0.0_DP
    Material = 0.0_DP
    SpecificEnergy = 0.0_DP
    LimitingMoments = 0.0_DP
    LimitingNativeChange = 0.0_DP
    Reason = 'Invalid coupled native candidate extent.'
    nBins = Stage%nEnergy*Stage%nSpecies
    IF ( SIZE(NativeChange,1) /= 4 .OR. SIZE(NativeChange,2) /= nBins ) RETURN
    IF ( SIZE(PrimitiveBefore,1) /= 4 .OR. SIZE(PrimitiveBefore,2) /= nBins ) RETURN
    IF ( ANY(SHAPE(PrimitiveAfter) /= SHAPE(PrimitiveBefore)) ) RETURN
    IF ( ANY(SHAPE(PrimitiveChange) /= SHAPE(PrimitiveBefore)) ) RETURN
    IF ( ANY(SHAPE(PrimitiveEstimate) /= SHAPE(PrimitiveBefore)) ) RETURN
    IF ( ANY(SHAPE(LimitingNativeChange) /= SHAPE(PrimitiveBefore)) ) RETURN

    MatterChange(1:2) = FamilyChange
    MatterChange(4:6) = MomentumChange
    Material(2:3) = Stage%IncomingMaterial(3:4)-FamilyChange
    Beta = Stage%IncomingBeta-MomentumChange
    Material(4:6) = Beta
    CompositionSum = SUM(Material(2:3))
    Reason = 'Coupled candidate composition is outside the supplied EOS domain.'
    IF ( ANY(Material(2:3) < Stage%MaterialLower(2:3)) &
      .OR. ANY(Material(2:3) > Stage%MaterialUpper(2:3)) &
      .OR. CompositionSum < Stage%ProtonBounds(1) .OR. CompositionSum > Stage%ProtonBounds(2) ) RETURN
    CALL VectorNorm2(3,Beta,1,BetaNorm)
    Reason = 'Coupled candidate velocity is outside the supplied physical domain.'
    IF ( .NOT.(BetaNorm <= Stage%VelocityBound .AND. BetaNorm < 1.0_DP) ) RETURN

    DO iBin = 1, nBins
      FailureBin = iBin
      NativeCandidate = Incoming%Native(:,iBin)+NativeChange(:,iBin)
      CALL VectorNorm2(3,NativeCandidate(2:4),1,NativeFluxNorm)
      Error = 2
      Reason = 'Coupled candidate native radiation is outside the lower cone.'
      IF ( .NOT.(NativeCandidate(1) >= NativeFluxNorm) ) RETURN
      CALL RecoverIncoming_TwoMoment(NativeCandidate, &
      Beta, &
      Stage%Cap, &
      Options%MaxRecoveryIterations, &
      PrimitiveBefore(:,iBin), &
      Recovery)
      RecoveryIterations = RecoveryIterations+Recovery%Iterations
      Error = Recovery%Error
      Reason = 'Existing Anderson radiation C2P rejected the coupled native candidate.'
      IF ( Error /= 0 ) RETURN
      CALL VectorNorm2(3,PrimitiveBefore(2:4,iBin),1,PrimitiveFluxNorm)
      Error = 2
      Reason = 'Recovered coupled candidate radiation is outside the lower cone.'
      IF ( .NOT.(PrimitiveBefore(1,iBin) >= PrimitiveFluxNorm) ) RETURN
      PrimitiveChange(2:4,iBin) = PrimitiveBefore(2:4,iBin)-Incoming%Primitive(2:4,iBin)
      ! Recover the finite density change from its independent native number
      ! increment. Subtraction of the rounded absolute C2P densities discards
      ! small exchanges before the equilibrium-departure rates see them.
      ! Incoming%NativeDefect is forward(incoming primitive)-incoming native.
      PrimitiveChange(1,iBin) = NativeChange(1,iBin)-Incoming%NativeDefect(1,iBin) &
        -DOT_PRODUCT(Beta,PrimitiveChange(2:4,iBin)) &
        +DOT_PRODUCT(MomentumChange,Incoming%Primitive(2:4,iBin))

      ! Matter energy uses the authoritative native increment and finite
      ! flux change, not a subtraction of absolute radiation energies. The
      ! fixed input conversion defect retains its established signed meaning.
      EnergyChange = NativeChange(1,iBin)-Incoming%NativeDefect(1,iBin) &
        +DOT_PRODUCT(Beta,PrimitiveChange(2:4,iBin)) &
        -DOT_PRODUCT(MomentumChange,Incoming%Primitive(2:4,iBin)) &
        +Incoming%ExchangeDefect(1,iBin)
      MatterChange(3) = MatterChange(3)+Stage%EnergyWeights(iBin)*EnergyChange

      PrimitiveAfter(:,iBin) = PrimitiveBefore(:,iBin)
      IF ( PrimitiveBefore(1,iBin) <= Stage%Cap ) CYCLE
      CapFraction = Stage%Cap/PrimitiveBefore(1,iBin)
      PrimitiveAfter(1,iBin) = Stage%Cap
      PrimitiveAfter(2:4,iBin) = CapFraction*PrimitiveBefore(2:4,iBin)
      PrimitiveLoss(1) = Stage%Cap-PrimitiveBefore(1,iBin)
      ! Common scaling preserves angular ratio. Use the density loss fraction
      ! for flux/pressure changes rather than subtracting two forward maps.
      PrimitiveLoss(2:4) = (PrimitiveLoss(1)/PrimitiveBefore(1,iBin))*PrimitiveBefore(2:4,iBin)
      CALL ComputeMinerboPressure_Scalar(PrimitiveBefore(1,iBin),PrimitiveBefore(2:4,iBin), &
        PressureBefore,Error)
      Reason = 'Existing Minerbo pressure calculation failed for a capped candidate.'
      IF ( Error /= 0 ) RETURN
      PressureLoss = (PrimitiveLoss(1)/PrimitiveBefore(1,iBin))*PressureBefore
      LimitingNativeChange(1,iBin) = PrimitiveLoss(1)+DOT_PRODUCT(Beta,PrimitiveLoss(2:4))
      LimitingNativeChange(2:4,iBin) = PrimitiveLoss(2:4)+MATMUL(PressureLoss,Beta)
      ! The factor two is the established Order-V energy transformation;
      ! LimitingExchange(1) is its finite change at the same Beta.
      LimitingExchange(1) = PrimitiveLoss(1)+2.0_DP*DOT_PRODUCT(Beta,PrimitiveLoss(2:4))
      LimitingExchange(2:4) = PrimitiveLoss(2:4)+Beta*PrimitiveLoss(1)+MATMUL(PressureLoss,Beta)
      iSpecies = (iBin-1)/Stage%nEnergy+1
      iFamily = (iSpecies+1)/2
      ChargeSign = 1.0_DP
      IF ( MOD(iSpecies,2) == 0 ) ChargeSign = -1.0_DP
      LimitingMoments(iFamily) = LimitingMoments(iFamily) &
        +ChargeSign*Stage%NumberWeights(iBin)*LimitingNativeChange(1,iBin)
      LimitingMoments(4:7) = LimitingMoments(4:7)+Stage%EnergyWeights(iBin)*LimitingExchange
    END DO
    FailureBin = 0
    SpecificEnergy = Stage%IncomingEnergy-MatterChange(3) &
      +DOT_PRODUCT(Stage%IncomingBeta,MomentumChange)-0.5_DP*DOT_PRODUCT(MomentumChange,MomentumChange)
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE(Stage%IncomingMaterial(1), &
      SpecificEnergy,Material(2),Material(3),Material(1),TemperatureEstimate,Error)
    Reason = 'Existing EOS inversion rejected the coupled native candidate.'
    IF ( Error /= 0 ) RETURN
    Reason = ''
  END SUBROUTINE RecoverCoupledNativeState_OrderV

END MODULE TwoMoment_CoupledNativeStateModule_OrderV
