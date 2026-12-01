MODULE DiscreteEquilibriumModule

  ! Shared value-only energy-DG equilibrium limiter, design sec:limiterrepair.
  ! The existing energy grid, E**2-weighted means, reconstruction and cap are
  ! supplied by callers. This module owns no EOS, opacity, solver iteration,
  ! directional derivative, branch cache or arithmetic-error record.
  USE KindModule, ONLY: DP
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: LimitEquilibriumValues

CONTAINS

  SUBROUTINE LimitEquilibriumValues &
    ( Energy, QuadratureWeights, Reconstruction, Occupied, UpperCap, CellMeans, Error )

    ! Limit one species at one independent spatial DG node. Energy(nNodes,
    ! nCells) uses the caller's common energy units. QuadratureWeights(nNodes)
    ! are positive reference-element weights. Reconstruction(nFaces,nNodes)
    ! includes the constrained energy faces/nodes. Occupied(nNodes,nCells)
    ! is the disjoint inout dimensionless target; CellMeans(nCells) receives
    ! the frozen E**2-weighted means, capped only by the existing UpperCap.
    ! All other arguments are read-only and must not alias Occupied/CellMeans.
    ! UpperCap retains the existing ordinary-arithmetic vacancy requirement.
    ! There are no optional arguments, allocations, EOS or coefficient calls.
    ! Error=0 means every represented reconstruction satisfies its bounds;
    ! Error=1 invalid interface/domain, 2 infeasible neighboring mean, and
    ! 4 a reconstruction still outside its bounds after the prescribed
    ! roundoff correction. Failure never selects a different limiter.
    ! Callers are the common equilibrium/opacity owners and their DG adapters.
    REAL(DP), INTENT(in) :: Energy(:,:), QuadratureWeights(:), Reconstruction(:,:), UpperCap
    REAL(DP), INTENT(inout) :: Occupied(:,:)
    REAL(DP), INTENT(out) :: CellMeans(:)
    INTEGER, INTENT(out) :: Error

    ! One ordinary contraction followed, only if necessary, by its existing
    ! reconstruction-roundoff correction and a second verification. This is
    ! not a nonlinear iteration limit or an added convergence tolerance.
    INTEGER, PARAMETER :: nLimiterChecks = 2
    INTEGER :: nNodes, nCells, iCell, iNode, iFace, iCheck, nReconstructionOperations
    REAL(DP) :: EnergyScale, TotalWeight, MeanCorrection, LocalWeight, LowerBound
    REAL(DP) :: MinimumValue, MaximumValue, FaceValue, Theta, Denominator, RatioValue
    REAL(DP) :: Original(SIZE(Occupied,1)), UnitRoundoff, GammaValue
    REAL(DP) :: ReconstructionMagnitude, FaceRoundoff, SafeNumerator, UnderflowMargin

    CellMeans = 0.0_DP
    Error = 1
    nNodes = SIZE(Energy,1)
    nCells = SIZE(Energy,2)
    IF( MIN(nNodes,nCells) < 1 ) RETURN
    IF( ANY(SHAPE(Occupied) /= [nNodes,nCells]) .OR. SIZE(QuadratureWeights) /= nNodes &
        .OR. SIZE(Reconstruction,2) /= nNodes .OR. SIZE(Reconstruction,1) < nNodes &
        .OR. SIZE(CellMeans) /= nCells ) RETURN
    IF( .NOT.ALL(IEEE_IS_FINITE(Energy)) .OR. .NOT.ALL(IEEE_IS_FINITE(QuadratureWeights)) &
        .OR. .NOT.ALL(IEEE_IS_FINITE(Reconstruction)) .OR. .NOT.ALL(IEEE_IS_FINITE(Occupied)) &
        .OR. .NOT.IEEE_IS_FINITE(UpperCap) ) RETURN
    IF( ANY(Energy <= 0.0_DP) .OR. ANY(QuadratureWeights <= 0.0_DP) &
        .OR. UpperCap <= 0.0_DP .OR. UpperCap > 1.0_DP-EPSILON(1.0_DP) ) RETURN

    ! Difference-form means preserve a constant target exactly. Freeze every
    ! mean before using neighboring elements to construct lower bounds.
    DO iCell = 1, nCells
      EnergyScale = MAXVAL(Energy(:,iCell))
      TotalWeight = 0.0_DP
      MeanCorrection = 0.0_DP
      DO iNode = 1, nNodes
        LocalWeight = QuadratureWeights(iNode)*(Energy(iNode,iCell)/EnergyScale)**2
        TotalWeight = TotalWeight+LocalWeight
        IF( iNode > 1 ) MeanCorrection = MeanCorrection &
          +LocalWeight*(Occupied(iNode,iCell)-Occupied(1,iCell))
      END DO
      IF( TotalWeight <= 0.0_DP ) RETURN
      CellMeans(iCell) = Occupied(1,iCell)+MeanCorrection/TotalWeight
      IF( CellMeans(iCell) > UpperCap ) THEN
        CellMeans(iCell) = UpperCap
        Occupied(:,iCell) = UpperCap
      END IF
    END DO

    DO iCell = 1, nCells
      LowerBound = 0.0_DP
      IF( iCell < nCells ) THEN
        LowerBound = CellMeans(iCell+1)
      ELSE IF( nCells > 1 ) THEN
        IF( CellMeans(nCells-1) > 0.0_DP ) &
          LowerBound = CellMeans(nCells)*(CellMeans(nCells)/CellMeans(nCells-1))
      END IF
      Error = 2
      IF( CellMeans(iCell) < LowerBound .OR. CellMeans(iCell) > UpperCap ) RETURN
      MinimumValue = LowerBound
      MaximumValue = UpperCap
      Original = Occupied(:,iCell)
      DO iFace = 1, SIZE(Reconstruction,1)
        FaceValue = Original(1)
        DO iNode = 2, nNodes
          FaceValue = FaceValue+Reconstruction(iFace,iNode)*(Original(iNode)-Original(1))
        END DO
        MinimumValue = MIN(MinimumValue,FaceValue)
        MaximumValue = MAX(MaximumValue,FaceValue)
      END DO
      Theta = 1.0_DP
      IF( MinimumValue < LowerBound ) THEN
        Denominator = CellMeans(iCell)-MinimumValue
        IF( Denominator > 0.0_DP ) Theta = MIN(Theta,(CellMeans(iCell)-LowerBound)/Denominator)
      END IF
      IF( MaximumValue > UpperCap ) THEN
        Denominator = MaximumValue-CellMeans(iCell)
        IF( Denominator > 0.0_DP ) Theta = MIN(Theta,(UpperCap-CellMeans(iCell))/Denominator)
      END IF

      DO iCheck = 1, nLimiterChecks
        IF( Theta < 1.0_DP ) Occupied(:,iCell) = CellMeans(iCell)+Theta*(Original-CellMeans(iCell))
        Error = 0
        DO iFace = 1, SIZE(Reconstruction,1)
          FaceValue = Occupied(1,iCell)
          DO iNode = 2, nNodes
            FaceValue = FaceValue+Reconstruction(iFace,iNode)*(Occupied(iNode,iCell)-Occupied(1,iCell))
          END DO
          IF( FaceValue < LowerBound .OR. FaceValue > UpperCap ) Error = 4
        END DO
        IF( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

        ! sec:limiterrepair: the existing operation count covers slope
        ! contraction and face reconstruction. GammaValue is used directly
        ! to round Theta inward. The subnormal term allows one representable
        ! subnormal ulp per operation; a half-ulp cannot itself be represented.
        nReconstructionOperations = 4*nNodes+8
        UnitRoundoff = 0.5_DP*EPSILON(1.0_DP)
        GammaValue = REAL(nReconstructionOperations,DP)*UnitRoundoff
        GammaValue = GammaValue/(1.0_DP-GammaValue)
        UnderflowMargin = REAL(nReconstructionOperations,DP)*NEAREST(0.0_DP,1.0_DP)
        FaceRoundoff = 0.0_DP
        DO iFace = 1, SIZE(Reconstruction,1)
          ReconstructionMagnitude = ABS(CellMeans(iCell))+ABS(Original(1))
          DO iNode = 2, nNodes
            ReconstructionMagnitude = ReconstructionMagnitude &
              +ABS(Reconstruction(iFace,iNode))*(ABS(Original(iNode))+ABS(Original(1)))
          END DO
          FaceRoundoff = MAX(FaceRoundoff,GammaValue*ReconstructionMagnitude+UnderflowMargin)
        END DO
        IF( MinimumValue < LowerBound ) THEN
          SafeNumerator = MAX(0.0_DP,(CellMeans(iCell)-LowerBound)-FaceRoundoff)
          Denominator = CellMeans(iCell)-MinimumValue
          RatioValue = SafeNumerator/Denominator
          Theta = MIN(Theta,RatioValue)
        END IF
        IF( MaximumValue > UpperCap ) THEN
          SafeNumerator = MAX(0.0_DP,(UpperCap-CellMeans(iCell))-FaceRoundoff)
          Denominator = MaximumValue-CellMeans(iCell)
          RatioValue = SafeNumerator/Denominator
          Theta = MIN(Theta,RatioValue)
        END IF
      END DO
      IF( Error /= 0 ) RETURN
    END DO
    Error = 0

  END SUBROUTINE LimitEquilibriumValues

END MODULE DiscreteEquilibriumModule
