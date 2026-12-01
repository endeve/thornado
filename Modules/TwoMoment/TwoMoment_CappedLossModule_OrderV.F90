MODULE TwoMoment_CappedLossModule_OrderV

  ! Capped, positive radiation loss update for sec:couplednative.
  ! This module owns the capped loss step and piecewise-affine charge paths,
  ! not opacities, equilibrium limiting, recovery, the shared flavor-current
  ! root, Anderson acceleration or physical acceptance.
  ! All arithmetic is ordinary . No arrays or persistent caches are
  ! allocated. The caller owns the fixed incoming state and current closure.
  USE KindModule, ONLY: DP
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE LinearAlgebraModule, ONLY: VectorNorm2
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: ComputeCappedRadiationLoss_OrderV, SolveMonotoneChargeQuadratic
  PUBLIC :: BuildLeptonChargePath_OrderV, InvertLeptonChargePath_OrderV

CONTAINS

  SUBROUTINE ComputeCappedRadiationLoss_OrderV &
    ( NativeIncoming, DnuBefore, InuBefore, PressureBefore, Beta, TimeStep, &
      DnuMax, Production, NumberLoss, FluxLoss, DnuProposal, InuProposal, Error, &
      NativeResidual_Option, PrimitiveChange_Option )
    ! One frozen-coefficient update, authoritative sec:couplednative.
    ! NativeIncoming(4) contains number and three orthonormal native fluxes.
    ! DnuBefore/InuBefore(3) are current BEFORE-limiting primitive moments;
    ! PressureBefore(3,3) is the occupation-weighted Minerbo pressure tensor.
    ! All radiation moments are dimensionless; Beta(3) is orthonormal v/c.
    ! TimeStep and the inverse-time Production/NumberLoss/FluxLoss use the
    ! same native units. These coefficients were evaluated at bounded rate
    ! populations. DnuMax is the existing evolved occupation cap, not F0.
    ! Inputs must not alias DnuProposal/InuProposal. No input is modified.
    ! Error=0: proposal computed; 1: invalid scalar/domain/loss ordering;
    ! 2: incoming/current cone violation; 3: invalid proposal arithmetic.
    ! At vacuum use unit cap fraction. Before-limiting proposals can exceed
    ! DnuMax; the caller must limit the RATE state, never feed this excess
    ! into blocking factors. Error returns do not authorize using outputs.
    REAL(DP), INTENT(in) :: NativeIncoming(4), DnuBefore, InuBefore(3)
    REAL(DP), INTENT(in) :: PressureBefore(3,3), Beta(3), TimeStep, DnuMax
    REAL(DP), INTENT(in) :: Production, NumberLoss, FluxLoss
    REAL(DP), INTENT(out) :: DnuProposal, InuProposal(3)
    ! The optional pair supplies the actual current native residual and
    ! returns the algebraically equivalent finite primitive change. Keeping
    ! that change avoids subtracting rounded absolute proposal/current values.
    ! Both arrays have order (density,orthonormal flux1:3), dimensionless.
    REAL(DP), OPTIONAL, INTENT(in) :: NativeResidual_Option(4)
    REAL(DP), OPTIONAL, INTENT(out) :: PrimitiveChange_Option(4)
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: BetaNorm, FluxNorm, VelocityRelaxation, NumberRHS, FluxRHS(3)
    REAL(DP) :: ImplicitNumberLoss, ImplicitFluxLoss, CapFraction
    REAL(DP) :: CapFractionChange, DensityChange, NumberChangeRHS, CapDistance

    Error = 1
    IF ( PRESENT(NativeResidual_Option) .NEQV. PRESENT(PrimitiveChange_Option) ) RETURN
    DnuProposal = 0.0_DP
    InuProposal = 0.0_DP
    IF ( .NOT.(TimeStep >= 0.0_DP .AND. DnuMax > 0.0_DP .AND. DnuMax <= 1.0_DP) ) RETURN
    IF ( .NOT.(Production >= 0.0_DP .AND. NumberLoss >= 0.0_DP .AND. FluxLoss >= NumberLoss) ) RETURN
    CALL VectorNorm2(3,Beta,1,BetaNorm)
    IF ( .NOT.(BetaNorm < 1.0_DP) ) RETURN
    Error = 2
    CALL VectorNorm2(3,NativeIncoming(2:4),1,FluxNorm)
    IF ( .NOT.(NativeIncoming(1) >= FluxNorm) ) RETURN
    CALL VectorNorm2(3,InuBefore,1,FluxNorm)
    IF ( .NOT.(DnuBefore >= FluxNorm) ) RETURN

    ! VelocityRelaxation is Thornado's moving-moment loss-iteration factor,
    ! derived from the nonnegative angular weighting of its moment equations.
    VelocityRelaxation = 1.0_DP/(1.0_DP+BetaNorm)
    NumberRHS = (1.0_DP-VelocityRelaxation)*DnuBefore &
      +VelocityRelaxation*(NativeIncoming(1)-DOT_PRODUCT(Beta,InuBefore)+TimeStep*Production)
    FluxRHS = (1.0_DP-VelocityRelaxation)*InuBefore &
      +VelocityRelaxation*(NativeIncoming(2:4)-MATMUL(PressureBefore,Beta))
    ImplicitNumberLoss = VelocityRelaxation*TimeStep*NumberLoss
    ImplicitFluxLoss = VelocityRelaxation*TimeStep*FluxLoss
    Error = 3
    IF ( .NOT.(NumberRHS >= 0.0_DP) ) RETURN
    IF ( NumberRHS <= DnuMax*(1.0_DP+ImplicitNumberLoss) ) THEN
      DnuProposal = NumberRHS/(1.0_DP+ImplicitNumberLoss)
    ELSE
      ! This branch solves DnuProposal+ImplicitNumberLoss*DnuMax=NumberRHS.
      ! It must not divide by the unsaturated implicit denominator.
      ! The branch comparison already supplies a nonnegative excess over
      ! the cap threshold. Keep that excess explicit rather than subtracting
      ! a large absorption term to recover a cap-sized population.
      DnuProposal = DnuMax+(NumberRHS-DnuMax*(1.0_DP+ImplicitNumberLoss))
    END IF
    IF ( .NOT.IEEE_IS_FINITE(DnuProposal) ) RETURN
    IF ( .NOT.(DnuProposal >= 0.0_DP) ) RETURN
    CapFraction = 1.0_DP
    IF ( DnuProposal > DnuMax ) CapFraction = DnuMax/DnuProposal
    InuProposal = FluxRHS/(1.0_DP+ImplicitFluxLoss*CapFraction)
    IF ( .NOT.ALL(IEEE_IS_FINITE(InuProposal)) ) RETURN
    CALL VectorNorm2(3,InuProposal,1,FluxNorm)
    IF ( .NOT.(DnuProposal >= FluxNorm) ) RETURN
    IF ( PRESENT(NativeResidual_Option) .AND. PRESENT(PrimitiveChange_Option) ) THEN
      ! Solve the finite capped-loss equation from NativeResidual_Option,
      ! not a secant between two separately rounded absolute populations.
      ! CapDistance is the signed distance from DnuBefore to DnuMax.
      ! A zero residual therefore gives exactly zero PrimitiveChange_Option.
      NumberChangeRHS = -VelocityRelaxation*NativeResidual_Option(1)
      CapDistance = DnuMax-DnuBefore
      IF ( DnuBefore <= DnuMax ) THEN
        DensityChange = NumberChangeRHS/(1.0_DP+ImplicitNumberLoss)
        IF ( DensityChange > CapDistance ) &
          DensityChange = CapDistance+(NumberChangeRHS-(1.0_DP+ImplicitNumberLoss)*CapDistance)
      ELSE
        DensityChange = NumberChangeRHS
        IF ( DensityChange < CapDistance ) &
          DensityChange = CapDistance+(NumberChangeRHS-CapDistance)/(1.0_DP+ImplicitNumberLoss)
      END IF
      CapFractionChange = 0.0_DP
      CapFraction = 1.0_DP
      IF ( DnuBefore > DnuMax ) THEN
        IF ( DensityChange >= CapDistance ) THEN
          CapFraction = DnuMax/(DnuBefore+DensityChange)
          CapFractionChange = -(DensityChange/(DnuBefore+DensityChange))*(DnuMax/DnuBefore)
        ELSE
          CapFractionChange = (DnuBefore-DnuMax)/DnuBefore
        END IF
      ELSE IF ( DensityChange > CapDistance ) THEN
        CapFraction = DnuMax/(DnuMax+(DensityChange-CapDistance))
        CapFractionChange = -(DensityChange-CapDistance)/(DnuMax+(DensityChange-CapDistance))
      END IF
      PrimitiveChange_Option(1) = DensityChange
      PrimitiveChange_Option(2:4) = -VelocityRelaxation &
        *(NativeResidual_Option(2:4)+TimeStep*FluxLoss*CapFractionChange*InuBefore) &
        /(1.0_DP+ImplicitFluxLoss*CapFraction)
      IF ( .NOT.ALL(IEEE_IS_FINITE(PrimitiveChange_Option)) ) RETURN
    END IF
    Error = 0
  END SUBROUTINE ComputeCappedRadiationLoss_OrderV

  SUBROUTINE SolveMonotoneChargeQuadratic &
    ( ConstantValue,LinearValue,QuadraticValue,RootFraction,Error )
    ! Positive root of a monotone, bracketed local charge polynomial on [0,1].
    ! All three immutable coefficients have the same charge units. The
    ! output RootFraction is dimensionless and must not alias an input.
    ! Error0: root;1: invalid signs/bracket;2: unrepresentable/invalid root.
    ! Caller: finite flavor interval in CorrectCoupledLeptonExchange.
    ! For positive curvature use sqrt(QuadraticValue)*sqrt(-ConstantValue)
    ! and a dimensionless two-component norm, never b*b or a*c. Thus a tiny
    ! constant is not lost by dividing it by a vastly larger quadratic term.
    ! Negative curvature on a bracketed unit interval has LinearValue as its
    ! dominant coefficient; normalization by it preserves the small root.
    REAL(DP), INTENT(in) :: ConstantValue,LinearValue,QuadraticValue
    REAL(DP), INTENT(out) :: RootFraction
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: LocalConstant,LocalLinear,LocalQuadratic,CoefficientScale
    REAL(DP) :: ConstantMagnitude,GeometricMean,RootScale,Discriminant
    RootFraction = 0.0_DP
    Error = 1
    IF ( ConstantValue > 0.0_DP .OR. LinearValue <= 0.0_DP ) RETURN
    IF ( ConstantValue == 0.0_DP ) THEN
      Error = 0
      RETURN
    END IF
    LocalConstant = ConstantValue
    LocalLinear = LinearValue
    LocalQuadratic = QuadraticValue
    CoefficientScale = MAX(ABS(LocalConstant),ABS(LocalLinear),ABS(LocalQuadratic))
    IF ( CoefficientScale < TINY(1.0_DP) ) THEN
      ! Common unit conversion only when every coefficient is subnormal.
      ! Their representable ratios are then at least machine epsilon.
      LocalConstant = LocalConstant/CoefficientScale
      LocalLinear = LocalLinear/CoefficientScale
      LocalQuadratic = LocalQuadratic/CoefficientScale
    END IF
    ConstantMagnitude = -LocalConstant
    IF ( LocalQuadratic > 0.0_DP ) THEN
      IF ( LocalQuadratic <= HUGE(1.0_DP)-LocalLinear ) THEN
        IF ( ConstantMagnitude > LocalQuadratic+LocalLinear ) RETURN
      END IF
      GeometricMean = SQRT(LocalQuadratic)*SQRT(ConstantMagnitude)
      RootScale = MAX(0.5_DP*LocalLinear,GeometricMean)
      RootFraction = (ConstantMagnitude/RootScale) &
        /(0.5_DP*(LocalLinear/RootScale) &
          +HYPOT((0.5_DP*LocalLinear)/RootScale,GeometricMean/RootScale))
    ELSE IF ( LocalQuadratic < 0.0_DP ) THEN
      IF ( ConstantMagnitude > LocalLinear ) RETURN
      IF ( -LocalQuadratic > LocalLinear-ConstantMagnitude ) RETURN
      LocalConstant = LocalConstant/LocalLinear
      LocalQuadratic = LocalQuadratic/LocalLinear
      Discriminant = 1.0_DP-4.0_DP*LocalQuadratic*LocalConstant
      Error = 2
      IF ( Discriminant < 0.0_DP ) RETURN
      RootFraction = (-2.0_DP*LocalConstant)/(1.0_DP+SQRT(Discriminant))
    ELSE
      IF ( ConstantMagnitude > LocalLinear ) RETURN
      RootFraction = ConstantMagnitude/LocalLinear
    END IF
    Error = 2
    IF ( .NOT.(RootFraction >= 0.0_DP .AND. RootFraction <= 1.0_DP) ) RETURN
    Error = 0
  END SUBROUTINE SolveMonotoneChargeQuadratic

  SUBROUTINE BuildLeptonChargePath_OrderV &
    ( nBins, ChargeSign, NumberWeights, NumberFactor, DnuProposal, NativeNumberChange, &
      Chi, Dnu_0, DirectionWeights, TimeStep, DnuMax, Crossing, ChargeValue, &
      ChargeSlope, CrossingBin, CrossingAtCap, Error, Departure_Option, &
      MaterialResponse_Option, MaterialChange_Option )
    ! Piecewise-affine family constraint in sec:couplednative, equations
    ! (129),(142),(143). Inputs contain ONE family in ONE connected component.
    ! ChargeSign(nBins)=+/-1, NumberWeights>0, NumberFactor=1+Beta.flux ratio>0,
    ! DnuProposal>=0, and DirectionWeights>=0 are frozen for this construction.
    ! A zero DirectionWeights entry is a constant population contribution;
    ! its two zero-tagged crossings do not change any charge slope.
    ! NativeNumberChange is the independent proposed native number increment;
    ! it is not formed by subtracting absolute incoming and outgoing moments.
    ! Chi is ONLY EmAb/EC loss, inverse native time; Dnu_0 is limited equilibrium.
    ! TimeStep uses native time, DnuMax the evolved occupation cap. Remaining
    ! inputs have dimensionless occupation or integrated-number units.
    ! Caller-owned outputs Crossing/ChargeValue(2*nBins+1),
    ! ChargeSlope(2*nBins+2), CrossingBin/CrossingAtCap(2*nBins+1) describe the
    ! ordered affine pieces. ChargeSlope(1) precedes the first crossing;
    ! ChargeSlope(j+1) follows crossing j. Simultaneous crossings have equal
    ! ChargeValue and are retained for incident-reaction updates. Bin indices
    ! refer to the supplied component arrays, not global spectral indices.
    ! Inputs/outputs must not alias. No allocation, opacity evaluation or
    ! nonlinear iteration occurs. Error 0 success, 1 input/extent, 3 invalid
    ! representable crossing/constraint arithmetic. A caller must not use
    ! partially constructed arrays on failure.
    INTEGER, INTENT(in) :: nBins
    REAL(DP), INTENT(in) :: ChargeSign(nBins), NumberWeights(nBins), NumberFactor(nBins)
    REAL(DP), INTENT(in) :: DnuProposal(nBins), NativeNumberChange(nBins), Chi(nBins), Dnu_0(nBins)
    REAL(DP), INTENT(in) :: DirectionWeights(nBins), TimeStep, DnuMax
    ! Optional independent BEFORE-limiting proposal-minus-F0 departure.
    ! Preserves sub-ulp CC exchanges without reconstructing them from Dnu.
    REAL(DP), OPTIONAL, INTENT(in) :: Departure_Option(nBins)
    ! sec:coupledmaterialresponse: optional nonnegative dimensionless frozen
    ! EmAb muon response and current independent muon loss. Both occur
    ! together. sec:coupledresponsesource assembles the normalized constraint
    ! directly: native family increment minus its EmAb source divided by
    ! 1+MaterialResponse_Option, minus MaterialChange_Option weighted by
    ! MaterialResponse_Option/(1+MaterialResponse_Option). Population directions
    ! and crossings are unchanged; the caller uses the matching charge units.
    REAL(DP), OPTIONAL, INTENT(in) :: MaterialResponse_Option,MaterialChange_Option
    REAL(DP), INTENT(out) :: Crossing(2*nBins+1), ChargeValue(2*nBins+1), ChargeSlope(2*nBins+2)
    INTEGER, INTENT(out) :: CrossingBin(2*nBins+1)
    LOGICAL, INTENT(out) :: CrossingAtCap(2*nBins+1)
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: PopulationDirection(nBins), PopulationBefore, PopulationAfter, PopulationChange, ChargeTerm
    REAL(DP) :: ChargedLossSlope, SwapCrossing, SlopeTree(4*nBins),PopulationDeparture
    INTEGER :: iBin, iCrossing, HeapEnd, HeapStart, SwapBin, LeafCount, TreePosition, ReferenceCrossing
    REAL(DP) :: MaterialResponse,ChargedSourceWeight,MaterialSourceWeight
    LOGICAL :: SwapAtCap

    Error = 1
    IF ( nBins < 1 ) RETURN
    IF ( .NOT.(TimeStep >= 0.0_DP .AND. DnuMax > 0.0_DP .AND. DnuMax <= 1.0_DP) ) RETURN
    IF ( ANY(ABS(ChargeSign) /= 1.0_DP) ) RETURN
    IF ( ANY(NumberWeights <= 0.0_DP) .OR. ANY(NumberFactor <= 0.0_DP) ) RETURN
    IF ( ANY(DirectionWeights < 0.0_DP) .OR. ANY(DnuProposal < 0.0_DP) .OR. ANY(Chi < 0.0_DP) ) RETURN
    MaterialResponse=0.0_DP
    ChargedSourceWeight=1.0_DP
    MaterialSourceWeight=0.0_DP
    IF(PRESENT(MaterialResponse_Option).NEQV.PRESENT(MaterialChange_Option))RETURN
    IF(PRESENT(MaterialResponse_Option))THEN
      IF(MaterialResponse_Option<0.0_DP)RETURN
      MaterialResponse=MaterialResponse_Option
      ChargedSourceWeight=1.0_DP/(1.0_DP+MaterialResponse)
      MaterialSourceWeight=MaterialResponse/(1.0_DP+MaterialResponse)
    END IF
    Error = 3
    DO iBin = 1, nBins
      IF ( DirectionWeights(iBin) == 0.0_DP ) THEN
        PopulationDirection(iBin) = 0.0_DP
        Crossing(2*iBin-1:2*iBin) = 0.0_DP
        CrossingBin(2*iBin-1:2*iBin) = 0
        CrossingAtCap(2*iBin-1:2*iBin) = .FALSE.
        CYCLE
      END IF
      PopulationDirection(iBin) = ChargeSign(iBin)*(DirectionWeights(iBin)/NumberWeights(iBin))/NumberFactor(iBin)
      IF ( .NOT.IEEE_IS_FINITE(PopulationDirection(iBin)) .OR. PopulationDirection(iBin) == 0.0_DP ) RETURN
      Crossing(2*iBin-1) = -DnuProposal(iBin)/PopulationDirection(iBin)
      Crossing(2*iBin) = (DnuMax-DnuProposal(iBin))/PopulationDirection(iBin)
      CrossingBin(2*iBin-1:2*iBin) = iBin
      CrossingAtCap(2*iBin-1) = .FALSE.
      CrossingAtCap(2*iBin) = .TRUE.
    END DO
    ! Include zero correction explicitly. Without this reference an inverse
    ! can recover a tiny correction by cancelling two order-one parameters.
    ! CrossingBin=0 tags this reference; it changes no population branch.
    Crossing(2*nBins+1) = 0.0_DP
    CrossingBin(2*nBins+1) = 0
    CrossingAtCap(2*nBins+1) = .FALSE.
    IF ( .NOT.ALL(IEEE_IS_FINITE(Crossing)) ) RETURN

    ! Indexed heap ordering is local to this finite constraint construction.
    ! There is no existing production indexed crossing sort in the inspected
    ! owners. Moving each bin/bound tag with its value preserves adjacency.
    DO HeapStart = nBins, 1, -1
      CALL SiftCrossing(HeapStart,2*nBins+1)
    END DO
    DO HeapEnd = 2*nBins+1, 2, -1
      SwapCrossing = Crossing(1)
      SwapBin = CrossingBin(1)
      SwapAtCap = CrossingAtCap(1)
      Crossing(1) = Crossing(HeapEnd)
      CrossingBin(1) = CrossingBin(HeapEnd)
      CrossingAtCap(1) = CrossingAtCap(HeapEnd)
      Crossing(HeapEnd) = SwapCrossing
      CrossingBin(HeapEnd) = SwapBin
      CrossingAtCap(HeapEnd) = SwapAtCap
      CALL SiftCrossing(1,HeapEnd-1)
    END DO

    ! Nonnegative leaf sums avoid subtracting two large slopes to uncover a
    ! small remaining family response. Updating one leaf and its ancestors
    ! preserves O(log(nBins)) crossing work in ordinary  arithmetic.
    LeafCount = 1
    DO WHILE ( LeafCount < nBins )
      LeafCount = 2*LeafCount
    END DO
    SlopeTree = 0.0_DP
    DO iBin = 1, nBins
      ! To the left of all crossings only the negative-charge before
      ! populations vary; their bounded rate populations sit at DnuMax.
      IF ( ChargeSign(iBin) < 0.0_DP ) SlopeTree(LeafCount+iBin-1) = DirectionWeights(iBin)
    END DO
    DO TreePosition = LeafCount-1, 1, -1
      SlopeTree(TreePosition) = SlopeTree(2*TreePosition)+SlopeTree(2*TreePosition+1)
    END DO
    ChargeSlope(1) = SlopeTree(1)
    DO iCrossing = 1, 2*nBins+1
      iBin = CrossingBin(iCrossing)
      IF ( iBin == 0 ) THEN
        ChargeSlope(iCrossing+1) = SlopeTree(1)
        CYCLE
      END IF
      ChargedLossSlope = TimeStep*Chi(iBin)*(DirectionWeights(iBin)/NumberFactor(iBin))
      IF(MaterialResponse>0.0_DP) ChargedLossSlope=ChargedSourceWeight*ChargedLossSlope
      TreePosition = LeafCount+iBin-1
      IF ( CrossingAtCap(iCrossing) ) THEN
        SlopeTree(TreePosition) = DirectionWeights(iBin)
        IF ( ChargeSign(iBin) < 0.0_DP ) &
          SlopeTree(TreePosition) = SlopeTree(TreePosition)+ChargedLossSlope
      ELSE
        SlopeTree(TreePosition) = 0.0_DP
        IF ( ChargeSign(iBin) > 0.0_DP ) &
          SlopeTree(TreePosition) = DirectionWeights(iBin)+ChargedLossSlope
      END IF
      DO WHILE ( TreePosition > 1 )
        TreePosition = TreePosition/2
        SlopeTree(TreePosition) = SlopeTree(2*TreePosition)+SlopeTree(2*TreePosition+1)
      END DO
      ChargeSlope(iCrossing+1) = SlopeTree(1)
    END DO
    ! Anchor the same affine constraint at the explicit zero-change node.
    ! Integrating from the most negative crossing loses small finite exchanges
    ! when large, opposite family inventories cancel near the physical root.
    ! PopulationChange stays independent even if PopulationBefore rounds back
    ! to DnuProposal. Outward sweeps preserve the O(n log n) construction.
    ReferenceCrossing = MINLOC(ABS(Crossing),DIM=1)
    ChargeValue(ReferenceCrossing) = 0.0_DP
    DO iBin = 1, nBins
      PopulationChange = MAX(-DnuProposal(iBin),PopulationDirection(iBin)*Crossing(ReferenceCrossing))
      PopulationBefore = DnuProposal(iBin)+PopulationChange
      PopulationAfter = MIN(DnuMax,PopulationBefore)
      PopulationDeparture = PopulationAfter-Dnu_0(iBin)
      IF ( PRESENT(Departure_Option) ) THEN
        IF ( PopulationBefore > 0.0_DP .AND. PopulationBefore < DnuMax ) &
          PopulationDeparture = Departure_Option(iBin)+PopulationChange
      END IF
      IF(MaterialResponse>0.0_DP)THEN
        ChargeTerm=NativeNumberChange(iBin)+NumberFactor(iBin)*PopulationChange &
          +ChargedSourceWeight*(TimeStep*Chi(iBin)*PopulationDeparture)
      ELSE
        ChargeTerm=NativeNumberChange(iBin)+NumberFactor(iBin)*PopulationChange &
          +TimeStep*Chi(iBin)*PopulationDeparture
      END IF
      ChargeValue(ReferenceCrossing) = ChargeValue(ReferenceCrossing) &
        +ChargeSign(iBin)*NumberWeights(iBin)*ChargeTerm
    END DO
    IF(MaterialResponse>0.0_DP)THEN
      ChargeValue(ReferenceCrossing)=ChargeValue(ReferenceCrossing)-MaterialSourceWeight*MaterialChange_Option
    END IF
    DO iCrossing = ReferenceCrossing+1, 2*nBins+1
      ChargeValue(iCrossing) = ChargeValue(iCrossing-1) &
        +ChargeSlope(iCrossing)*(Crossing(iCrossing)-Crossing(iCrossing-1))
    END DO
    DO iCrossing = ReferenceCrossing-1, 1, -1
      ChargeValue(iCrossing) = ChargeValue(iCrossing+1) &
        -ChargeSlope(iCrossing+1)*(Crossing(iCrossing+1)-Crossing(iCrossing))
    END DO
    IF ( .NOT.ALL(IEEE_IS_FINITE(ChargeValue)) .OR. .NOT.ALL(IEEE_IS_FINITE(ChargeSlope)) ) RETURN
    ! A negative slope is an arithmetic failure, not a value to clip or a
    ! reason to reinterpret the physical constraint as nonmonotone.
    IF ( ANY(ChargeSlope < 0.0_DP) ) RETURN
    Error = 0

  CONTAINS

    SUBROUTINE SiftCrossing(First,Last)
      ! Restore a max heap in parent-owned Crossing and its bin/bound tags.
      ! First/Last are inclusive integer positions; no caller data beyond
      ! these output buffers is touched. This is finite indexed ordering,
      ! not an opacity locator, interpolation or nonlinear search.
      INTEGER, INTENT(in) :: First,Last
      INTEGER :: ParentPosition,ChildPosition,ParentBin
      REAL(DP) :: ParentValue
      LOGICAL :: ParentAtCap
      ParentPosition = First
      ParentValue = Crossing(First)
      ParentBin = CrossingBin(First)
      ParentAtCap = CrossingAtCap(First)
      DO WHILE ( 2*ParentPosition <= Last )
        ChildPosition = 2*ParentPosition
        IF ( ChildPosition < Last ) THEN
          IF ( Crossing(ChildPosition) < Crossing(ChildPosition+1) ) ChildPosition = ChildPosition+1
        END IF
        IF ( ParentValue >= Crossing(ChildPosition) ) EXIT
        Crossing(ParentPosition) = Crossing(ChildPosition)
        CrossingBin(ParentPosition) = CrossingBin(ChildPosition)
        CrossingAtCap(ParentPosition) = CrossingAtCap(ChildPosition)
        ParentPosition = ChildPosition
      END DO
      Crossing(ParentPosition) = ParentValue
      CrossingBin(ParentPosition) = ParentBin
      CrossingAtCap(ParentPosition) = ParentAtCap
    END SUBROUTINE SiftCrossing

  END SUBROUTINE BuildLeptonChargePath_OrderV

  SUBROUTINE InvertLeptonChargePath_OrderV &
    ( nCrossings, Crossing, ChargeValue, ChargeSlope, RequestedCharge, &
      ChargeParameter, InverseSlope, Piece, Error, Increasing_Option )
    ! Invert one monotone piecewise-affine charge constraint, without a
    ! nonlinear iteration. Arrays are the immutable outputs of
    ! BuildLeptonChargePath_OrderV. RequestedCharge has integrated-number
    ! units; ChargeParameter is its correction parameter. Piece=0 denotes
    ! the left unbounded piece, nCrossings the right one. InverseSlope is
    ! the affine slope of ChargeParameter with respect to RequestedCharge.
    ! An exact flat-boundary charge selects the corresponding crossing with
    ! InverseSlope=0; this represents a unique vacuum population state.
    ! Error 0 success, 1 invalid extent, 2 charge outside a flat boundary,
    ! 3 nonrepresentable parameter/slope. Outputs never alias inputs.
    INTEGER, INTENT(in) :: nCrossings
    REAL(DP), INTENT(in) :: Crossing(nCrossings), ChargeValue(nCrossings)
    REAL(DP), INTENT(in) :: ChargeSlope(nCrossings+1), RequestedCharge
    REAL(DP), INTENT(out) :: ChargeParameter, InverseSlope
    INTEGER, INTENT(out) :: Piece, Error
    LOGICAL, OPTIONAL, INTENT(in) :: Increasing_Option
    LOGICAL :: IncreasingCharge
    INTEGER :: LowerPiece,UpperPiece,MiddlePiece,ReferenceCrossing

    Error = 1
    Piece = 0
    ChargeParameter = 0.0_DP
    InverseSlope = 0.0_DP
    IF ( nCrossings < 1 ) RETURN
    IncreasingCharge = .TRUE.
    IF ( PRESENT(Increasing_Option) ) IncreasingCharge = Increasing_Option
    ! Increasing_Option selects the side at a crossing; muon charge decreases
    ! as the common electron-to-muon exchange parameter increases.
    ! Select the rightmost crossing not greater than RequestedCharge.
    ! Equal charge crossings are deliberately traversed together, unlike
    ! a generic table interpolation cell with strictly increasing abscissae.
    LowerPiece = 0
    UpperPiece = nCrossings+1
    DO WHILE ( UpperPiece-LowerPiece > 1 )
      MiddlePiece = LowerPiece+(UpperPiece-LowerPiece)/2
      IF ( ChargeValue(MiddlePiece) < RequestedCharge &
        .OR. (IncreasingCharge .AND. ChargeValue(MiddlePiece) == RequestedCharge) ) THEN
        LowerPiece = MiddlePiece
      ELSE
        UpperPiece = MiddlePiece
      END IF
    END DO
    Piece = LowerPiece
    ReferenceCrossing = MAX(1,Piece)
    IF ( Piece > 0 .AND. Piece < nCrossings ) THEN
      IF ( ABS(Crossing(Piece+1)) < ABS(Crossing(Piece)) ) ReferenceCrossing = Piece+1
    END IF
    ! Pick the piece boundary closest to zero, including the explicit zero
    ! node: do not cancel an order-one boundary against its order-one offset
    ! to recover a representably tiny parameter near equilibrium.
    Error = 2
    IF ( ChargeSlope(Piece+1) == 0.0_DP ) THEN
      IF ( RequestedCharge /= ChargeValue(ReferenceCrossing) ) RETURN
      ChargeParameter = Crossing(ReferenceCrossing)
    ELSE
      InverseSlope = 1.0_DP/ChargeSlope(Piece+1)
      ChargeParameter = Crossing(ReferenceCrossing) &
        +(RequestedCharge-ChargeValue(ReferenceCrossing))*InverseSlope
    END IF
    Error = 3
    IF ( .NOT.IEEE_IS_FINITE(ChargeParameter) .OR. .NOT.IEEE_IS_FINITE(InverseSlope) ) RETURN
    Error = 0
  END SUBROUTINE InvertLeptonChargePath_OrderV

END MODULE TwoMoment_CappedLossModule_OrderV
