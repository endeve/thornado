MODULE DiscreteEquilibriumModule

  ! Shared value-only energy-DG equilibrium limiter, design sec:limiterrepair.
  ! The existing energy grid, E**2-weighted means, reconstruction and cap are
  ! supplied by callers. This module owns no EOS, opacity, solver iteration,
  ! directional derivative, branch cache or arithmetic-error record.

  USE KindModule, ONLY: &
    DP, Zero, Half, One
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: &
    IEEE_IS_FINITE

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: LimitEquilibriumValues

CONTAINS


  SUBROUTINE LimitEquilibriumValues &
    ( Energy, QuadratureWeights, Reconstruction, Occupied, UpperCap, CellMeans, Error )

    ! Limit one species at one independent spatial DG node.
    ! Energy(nNodes,nCells) uses the caller's common energy units.
    ! QuadratureWeights(nNodes) are positive reference-element weights.
    ! Reconstruction(nFaces,nNodes) maps nodal values to constrained energy
    ! faces/nodes. Occupied(nNodes,nCells) is the disjoint inout dimensionless
    ! target; CellMeans(nCells) receives the frozen E**2-weighted means, capped
    ! only by UpperCap. All other arguments are read-only and must not alias
    ! Occupied/CellMeans. There are no allocations, EOS or coefficient calls.
    ! Error = 0: every represented reconstruction satisfies its bounds;
    ! Error = 1: invalid interface/domain;
    ! Error = 2: infeasible neighboring mean;
    ! Error = 4: reconstruction still outside its bounds after the prescribed
    !            roundoff correction. Failure never selects a different limiter.

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)    :: Energy(:,:)
    REAL(DP), INTENT(in)    :: QuadratureWeights(:)
    REAL(DP), INTENT(in)    :: Reconstruction(:,:)
    REAL(DP), INTENT(inout) :: Occupied(:,:)
    REAL(DP), INTENT(in)    :: UpperCap
    REAL(DP), INTENT(out)   :: CellMeans(:)
    INTEGER,  INTENT(out)   :: Error

    ! One ordinary contraction followed, only if necessary, by its existing
    ! reconstruction-roundoff correction and a second verification.
    INTEGER, PARAMETER :: nLimiterChecks = 2

    INTEGER  :: nNodes, nCells, nFaces, iCell, iNode, iFace, iCheck
    INTEGER  :: nReconstructionOperations
    REAL(DP) :: EnergyScale, TotalWeight, MeanCorrection, LocalWeight, LowerBound
    REAL(DP) :: MinimumValue, MaximumValue, FaceValue, Theta, Denominator, RatioValue
    REAL(DP) :: Original(SIZE( Occupied, 1 ))
    REAL(DP) :: UnitRoundoff, GammaValue, ReconstructionMagnitude, FaceRoundoff
    REAL(DP) :: SafeNumerator, UnderflowMargin

    CellMeans = Zero
    Error     = 1
    nNodes    = SIZE( Energy, 1 )
    nCells    = SIZE( Energy, 2 )
    nFaces    = SIZE( Reconstruction, 1 )

    IF ( MIN( nNodes, nCells ) < 1 ) RETURN
    IF ( SIZE( Occupied, 1 ) /= nNodes .OR. SIZE( Occupied, 2 ) /= nCells &
         .OR. SIZE( QuadratureWeights ) /= nNodes &
         .OR. SIZE( Reconstruction, 2 ) /= nNodes &
         .OR. nFaces < nNodes &
         .OR. SIZE( CellMeans ) /= nCells ) RETURN

    IF ( .NOT. IEEE_IS_FINITE( UpperCap ) ) RETURN
    IF ( UpperCap <= Zero .OR. UpperCap > One - EPSILON( One ) ) RETURN

    DO iNode = 1, nNodes
      IF ( .NOT. IEEE_IS_FINITE( QuadratureWeights(iNode) ) ) RETURN
      IF ( QuadratureWeights(iNode) <= Zero ) RETURN
      DO iFace = 1, nFaces
        IF ( .NOT. IEEE_IS_FINITE( Reconstruction(iFace,iNode) ) ) RETURN
      END DO
    END DO

    DO iCell = 1, nCells
      DO iNode = 1, nNodes
        IF ( .NOT. IEEE_IS_FINITE( Energy(iNode,iCell) ) ) RETURN
        IF ( Energy(iNode,iCell) <= Zero ) RETURN
        IF ( .NOT. IEEE_IS_FINITE( Occupied(iNode,iCell) ) ) RETURN
      END DO
    END DO

    ! Difference-form means preserve a constant target exactly. Freeze every
    ! mean before using neighboring elements to construct lower bounds.
    DO iCell = 1, nCells
      EnergyScale = Zero
      DO iNode = 1, nNodes
        EnergyScale = MAX( EnergyScale, Energy(iNode,iCell) )
      END DO
      TotalWeight    = Zero
      MeanCorrection = Zero
      DO iNode = 1, nNodes
        LocalWeight = QuadratureWeights(iNode) * ( Energy(iNode,iCell) / EnergyScale )**2
        TotalWeight = TotalWeight + LocalWeight
        IF ( iNode > 1 ) &
          MeanCorrection = MeanCorrection + LocalWeight * ( Occupied(iNode,iCell) - Occupied(1,iCell) )
      END DO
      IF ( TotalWeight <= Zero ) RETURN
      CellMeans(iCell) = Occupied(1,iCell) + MeanCorrection / TotalWeight
      IF ( CellMeans(iCell) > UpperCap ) THEN
        CellMeans(iCell)  = UpperCap
        Occupied(:,iCell) = UpperCap
      END IF
    END DO

    nReconstructionOperations = 4 * nNodes + 8
    UnitRoundoff              = Half * EPSILON( One )
    GammaValue                = REAL( nReconstructionOperations, DP ) * UnitRoundoff
    GammaValue                = GammaValue / ( One - GammaValue )
    ! Use smallest positive normal TINY(One) rather than a subnormal so
    ! Flush-To-Zero (FTZ) modes under aggressive -O3 never collapse the margin to 0.
    UnderflowMargin           = REAL( nReconstructionOperations, DP ) * TINY( One )

    DO iCell = 1, nCells
      LowerBound = Zero
      IF ( iCell < nCells ) THEN
        LowerBound = CellMeans(iCell+1)
      ELSE IF ( nCells > 1 ) THEN
        IF ( CellMeans(nCells-1) > Zero ) &
          LowerBound = CellMeans(nCells) * ( CellMeans(nCells) / CellMeans(nCells-1) )
      END IF

      Error = 2
      IF ( CellMeans(iCell) < LowerBound .OR. CellMeans(iCell) > UpperCap ) RETURN

      MinimumValue = LowerBound
      MaximumValue = UpperCap
      DO iNode = 1, nNodes
        Original(iNode) = Occupied(iNode,iCell)
      END DO

      DO iFace = 1, nFaces
        FaceValue = Original(1)
        DO iNode = 2, nNodes
          FaceValue = FaceValue + Reconstruction(iFace,iNode) * ( Original(iNode) - Original(1) )
        END DO
        MinimumValue = MIN( MinimumValue, FaceValue )
        MaximumValue = MAX( MaximumValue, FaceValue )
      END DO

      Theta = One
      IF ( MinimumValue < LowerBound ) THEN
        Denominator = CellMeans(iCell) - MinimumValue
        IF ( Denominator > Zero ) &
          Theta = MIN( Theta, ( CellMeans(iCell) - LowerBound ) / Denominator )
      END IF
      IF ( MaximumValue > UpperCap ) THEN
        Denominator = MaximumValue - CellMeans(iCell)
        IF ( Denominator > Zero ) &
          Theta = MIN( Theta, ( UpperCap - CellMeans(iCell) ) / Denominator )
      END IF

      DO iCheck = 1, nLimiterChecks
        IF ( Theta < One ) THEN
          DO iNode = 1, nNodes
            Occupied(iNode,iCell) = CellMeans(iCell) + Theta * ( Original(iNode) - CellMeans(iCell) )
          END DO
        END IF

        Error = 0
        DO iFace = 1, nFaces
          FaceValue = Occupied(1,iCell)
          DO iNode = 2, nNodes
            FaceValue = FaceValue &
              + Reconstruction(iFace,iNode) * ( Occupied(iNode,iCell) - Occupied(1,iCell) )
          END DO
          IF ( FaceValue < LowerBound .OR. FaceValue > UpperCap ) Error = 4
        END DO
        IF ( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

        ! sec:limiterrepair: round Theta inward by the reconstruction-roundoff
        ! bound so every represented face satisfies [LowerBound, UpperCap].
        FaceRoundoff = Zero
        DO iFace = 1, nFaces
          ReconstructionMagnitude = ABS( CellMeans(iCell) ) + ABS( Original(1) )
          DO iNode = 2, nNodes
            ReconstructionMagnitude = ReconstructionMagnitude &
              + ABS( Reconstruction(iFace,iNode) ) * ( ABS( Original(iNode) ) + ABS( Original(1) ) )
          END DO
          FaceRoundoff = MAX( FaceRoundoff, GammaValue * ReconstructionMagnitude + UnderflowMargin )
        END DO

        IF ( MinimumValue < LowerBound ) THEN
          SafeNumerator = MAX( Zero, ( CellMeans(iCell) - LowerBound ) - FaceRoundoff )
          Denominator   = CellMeans(iCell) - MinimumValue
          RatioValue    = SafeNumerator / Denominator
          Theta         = MIN( Theta, RatioValue )
        END IF
        IF ( MaximumValue > UpperCap ) THEN
          SafeNumerator = MAX( Zero, ( UpperCap - CellMeans(iCell) ) - FaceRoundoff )
          Denominator   = MaximumValue - CellMeans(iCell)
          RatioValue    = SafeNumerator / Denominator
          Theta         = MIN( Theta, RatioValue )
        END IF
      END DO

      IF ( Error /= 0 ) RETURN
    END DO

    Error = 0

  END SUBROUTINE LimitEquilibriumValues


END MODULE DiscreteEquilibriumModule
