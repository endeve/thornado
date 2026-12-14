MODULE DiscreteEquilibriumModule

  ! Shared value-only energy-DG equilibrium limiter, design sec:limiterrepair.
  ! The existing energy grid, E**2-weighted means, reconstruction and cap are
  ! supplied by callers. This module owns no EOS, opacity, solver iteration,
  ! directional derivative, branch cache or arithmetic-error record.

  USE KindModule, ONLY: &
    DP, Zero, Half, One
  USE ArrayUtilitiesModule, ONLY: IsFiniteDP

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ComputeEquilibriumElementMean
  PUBLIC :: LimitEquilibriumElement

CONTAINS


  SUBROUTINE ComputeEquilibriumElementMean &
    ( nDOFE, Energy, QuadratureWeights, DnuMax, Dnu_0, OneMinusDnu_0, &
      ElementMean, OneMinusMean, Error )

    ! Pass 1 of the shared value-only energy-DG equilibrium limiter (design
    ! sec:limiterrepair) for a single energy element. Computes the difference-
    ! form E**2-weighted element mean and complement mean, enforces the DnuMax
    ! cap identically to LimitEquilibriumValues, and stores the post-Pass-1
    ! complement mean OneMinusMean so Pass 2 never recomputes element means.
    ! All array arguments use explicit contiguous shape (nDOFE) with zero local
    ! stack arrays.
    ! Error = 0: element valid and capped; Error = 1: non-finite/invalid input.

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in)    :: nDOFE
    REAL(DP), INTENT(in)    :: Energy(nDOFE)
    REAL(DP), INTENT(in)    :: QuadratureWeights(nDOFE)
    REAL(DP), INTENT(in)    :: DnuMax
    REAL(DP), INTENT(inout) :: Dnu_0(nDOFE)
    REAL(DP), INTENT(inout) :: OneMinusDnu_0(nDOFE)
    REAL(DP), INTENT(out)   :: ElementMean
    REAL(DP), INTENT(out)   :: OneMinusMean
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: iNodeE
    REAL(DP) :: EnergyScale, TotalWeight, MeanCorrection, OneMinusMeanCorr, LocalWeight
    REAL(DP) :: MinOneMinusDnu, RawOneMinusMean

    ElementMean  = Zero
    OneMinusMean = One
    Error        = 1

    DO iNodeE = 1, nDOFE
      IF ( .NOT. IsFiniteDP( Dnu_0(iNodeE) ) .OR. .NOT. IsFiniteDP( OneMinusDnu_0(iNodeE) ) ) RETURN
    END DO

    EnergyScale = Zero
    DO iNodeE = 1, nDOFE
      EnergyScale = MAX( EnergyScale, Energy(iNodeE) )
    END DO

    TotalWeight      = Zero
    MeanCorrection   = Zero
    OneMinusMeanCorr = Zero
    DO iNodeE = 1, nDOFE
      LocalWeight = QuadratureWeights(iNodeE) * ( Energy(iNodeE) / EnergyScale )**2
      TotalWeight = TotalWeight + LocalWeight
      IF ( iNodeE > 1 ) THEN
        MeanCorrection   = MeanCorrection   + LocalWeight * ( Dnu_0(iNodeE) - Dnu_0(1) )
        OneMinusMeanCorr = OneMinusMeanCorr + LocalWeight * ( OneMinusDnu_0(iNodeE) - OneMinusDnu_0(1) )
      END IF
    END DO
    IF ( TotalWeight <= Zero ) RETURN

    MinOneMinusDnu  = One - DnuMax
    ElementMean     = MAX( Zero, Dnu_0(1) + MeanCorrection / TotalWeight )
    RawOneMinusMean = MAX( Zero, OneMinusDnu_0(1) + OneMinusMeanCorr / TotalWeight )

    IF ( RawOneMinusMean < Half ) THEN
      IF ( RawOneMinusMean < MinOneMinusDnu ) THEN
        DO iNodeE = 1, nDOFE
          OneMinusDnu_0(iNodeE) = MinOneMinusDnu
          Dnu_0(iNodeE)         = DnuMax
        END DO
        ElementMean  = DnuMax
        OneMinusMean = MinOneMinusDnu
      ELSE
        ElementMean = One - RawOneMinusMean
        IF ( ElementMean > Half ) THEN
          OneMinusMean = RawOneMinusMean
        ELSE
          OneMinusMean = One - ElementMean
        END IF
      END IF
    ELSE
      IF ( ElementMean > DnuMax ) THEN
        ElementMean  = DnuMax
        OneMinusMean = MinOneMinusDnu
        DO iNodeE = 1, nDOFE
          Dnu_0(iNodeE)         = DnuMax
          OneMinusDnu_0(iNodeE) = MinOneMinusDnu
        END DO
      ELSE
        OneMinusMean = One - ElementMean
      END IF
    END IF

    Error = 0

  END SUBROUTINE ComputeEquilibriumElementMean


  SUBROUTINE LimitEquilibriumElement &
    ( nDOFE, nFaces, Reconstruction, DnuMax, ElementMean, LowerBound, &
      CurrOneMinusMean, UpperOneMinusDnu, Dnu_0_In, OneMinusDnu_0_In, &
      Dnu_0_Out, OneMinusDnu_0_Out, Error )

    ! Pass 2 of the shared value-only energy-DG equilibrium limiter (design
    ! sec:limiterrepair) for a single energy element. Reads unmodified post-
    ! Pass-1 nodal values from Dnu_0_In / OneMinusDnu_0_In and writes limited
    ! nodal values to disjoint outputs Dnu_0_Out / OneMinusDnu_0_Out so no
    ! local stack array is required. Exact bit-for-bit match to Pass 2 of
    ! LimitEquilibriumValues.
    ! Error = 0: bounds satisfied; Error = 2: infeasible neighboring mean;
    ! Error = 4: face reconstruction outside bounds after roundoff repair.

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in)  :: nDOFE, nFaces
    REAL(DP), INTENT(in)  :: Reconstruction(nFaces,nDOFE)
    REAL(DP), INTENT(in)  :: DnuMax, ElementMean, LowerBound
    REAL(DP), INTENT(in)  :: CurrOneMinusMean, UpperOneMinusDnu
    REAL(DP), INTENT(in)  :: Dnu_0_In(nDOFE), OneMinusDnu_0_In(nDOFE)
    REAL(DP), INTENT(out) :: Dnu_0_Out(nDOFE), OneMinusDnu_0_Out(nDOFE)
    INTEGER,  INTENT(out) :: Error

    INTEGER,  PARAMETER :: nLimiterChecks = 2
    ! Power-of-two factor (2**64 = 1.8446744e19) that rescales any nonzero
    ! binary64 subnormal (>= 4.94e-324) into strictly normal range (>= 9.1e-305)
    ! without rounding error in mantissa bits, preventing 1/Denominator overflow
    ! under reciprocal-multiply optimizations while preserving exact IEEE quotients.
    REAL(DP), PARAMETER :: SubnormalScale = 18446744073709551616.0_DP
    REAL(DP), PARAMETER :: NormalThreshold = TINY( One )

    INTEGER  :: iNodeE, iFace, iCheck, nReconstructionOperations
    REAL(DP) :: MinOneMinusDnu, MinimumValue, MaximumValue, FaceValue
    REAL(DP) :: Theta, Numerator, Denominator, RatioValue
    REAL(DP) :: UnitRoundoff, GammaValue, ReconstructionMagnitude, FaceRoundoff
    REAL(DP) :: SafeNumerator, UnderflowMargin

    nReconstructionOperations = 4 * nDOFE + 8
    UnitRoundoff              = Half * EPSILON( One )
    GammaValue                = REAL( nReconstructionOperations, DP ) * UnitRoundoff
    GammaValue                = GammaValue / ( One - GammaValue )
    UnderflowMargin           = REAL( nReconstructionOperations, DP ) * TINY( One )
    MinOneMinusDnu            = One - DnuMax

    IF ( CurrOneMinusMean < Half ) THEN
      Error = 2
      IF ( .NOT. ( CurrOneMinusMean >= MinOneMinusDnu .AND. CurrOneMinusMean <= UpperOneMinusDnu ) ) RETURN

      MinimumValue = MinOneMinusDnu
      MaximumValue = UpperOneMinusDnu
      DO iNodeE = 1, nDOFE
        OneMinusDnu_0_Out(iNodeE) = OneMinusDnu_0_In(iNodeE)
      END DO

      DO iFace = 1, nFaces
        FaceValue = OneMinusDnu_0_In(1)
        DO iNodeE = 2, nDOFE
          FaceValue = FaceValue + Reconstruction(iFace,iNodeE) * ( OneMinusDnu_0_In(iNodeE) - OneMinusDnu_0_In(1) )
        END DO
        MinimumValue = MIN( MinimumValue, FaceValue )
        MaximumValue = MAX( MaximumValue, FaceValue )
      END DO

      Theta = One
      IF ( MinimumValue < MinOneMinusDnu ) THEN
        Numerator   = CurrOneMinusMean - MinOneMinusDnu
        Denominator = CurrOneMinusMean - MinimumValue
        IF ( Numerator <= Zero ) THEN
          Theta = Zero
        ELSE IF ( Denominator > Zero ) THEN
          IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( Numerator * SubnormalScale ) / ( Denominator * SubnormalScale )
          ELSE
            RatioValue = Numerator / Denominator
          END IF
          Theta = MIN( Theta, RatioValue )
        END IF
      END IF
      IF ( MaximumValue > UpperOneMinusDnu ) THEN
        Numerator   = UpperOneMinusDnu - CurrOneMinusMean
        Denominator = MaximumValue - CurrOneMinusMean
        IF ( Numerator <= Zero ) THEN
          Theta = Zero
        ELSE IF ( Denominator > Zero ) THEN
          IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( Numerator * SubnormalScale ) / ( Denominator * SubnormalScale )
          ELSE
            RatioValue = Numerator / Denominator
          END IF
          Theta = MIN( Theta, RatioValue )
        END IF
      END IF

      DO iCheck = 1, nLimiterChecks
        IF ( Theta < One ) THEN
          DO iNodeE = 1, nDOFE
            OneMinusDnu_0_Out(iNodeE) = CurrOneMinusMean + Theta * ( OneMinusDnu_0_In(iNodeE) - CurrOneMinusMean )
          END DO
        END IF

        Error = 0
        DO iFace = 1, nFaces
          FaceValue = OneMinusDnu_0_Out(1)
          DO iNodeE = 2, nDOFE
            FaceValue = FaceValue &
              + Reconstruction(iFace,iNodeE) * ( OneMinusDnu_0_Out(iNodeE) - OneMinusDnu_0_Out(1) )
          END DO
          IF ( .NOT. ( FaceValue >= MinOneMinusDnu .AND. FaceValue <= UpperOneMinusDnu ) ) Error = 4
        END DO
        IF ( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

        FaceRoundoff = Zero
        DO iFace = 1, nFaces
          ReconstructionMagnitude = ABS( CurrOneMinusMean ) + ABS( OneMinusDnu_0_In(1) )
          DO iNodeE = 2, nDOFE
            ReconstructionMagnitude = ReconstructionMagnitude &
              + ABS( Reconstruction(iFace,iNodeE) ) * ( ABS( OneMinusDnu_0_In(iNodeE) ) + ABS( OneMinusDnu_0_In(1) ) )
          END DO
          FaceRoundoff = MAX( FaceRoundoff, GammaValue * ReconstructionMagnitude + UnderflowMargin )
        END DO

        IF ( MinimumValue < MinOneMinusDnu ) THEN
          SafeNumerator = MAX( Zero, ( CurrOneMinusMean - MinOneMinusDnu ) - FaceRoundoff )
          Denominator   = CurrOneMinusMean - MinimumValue
          IF ( SafeNumerator <= Zero .OR. Denominator <= Zero ) THEN
            Theta = Zero
          ELSE IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( SafeNumerator * SubnormalScale ) / ( Denominator * SubnormalScale )
            Theta      = MIN( Theta, RatioValue )
          ELSE
            RatioValue = SafeNumerator / Denominator
            Theta      = MIN( Theta, RatioValue )
          END IF
        END IF
        IF ( MaximumValue > UpperOneMinusDnu ) THEN
          SafeNumerator = MAX( Zero, ( UpperOneMinusDnu - CurrOneMinusMean ) - FaceRoundoff )
          Denominator   = MaximumValue - CurrOneMinusMean
          IF ( SafeNumerator <= Zero .OR. Denominator <= Zero ) THEN
            Theta = Zero
          ELSE IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( SafeNumerator * SubnormalScale ) / ( Denominator * SubnormalScale )
            Theta      = MIN( Theta, RatioValue )
          ELSE
            RatioValue = SafeNumerator / Denominator
            Theta      = MIN( Theta, RatioValue )
          END IF
        END IF
      END DO

      IF ( Error /= 0 ) RETURN
      DO iNodeE = 1, nDOFE
        Dnu_0_Out(iNodeE) = MIN( DnuMax, One - OneMinusDnu_0_Out(iNodeE) )
      END DO
    ELSE
      Error = 2
      IF ( .NOT. ( ElementMean >= LowerBound .AND. ElementMean <= DnuMax ) ) RETURN

      MinimumValue = LowerBound
      MaximumValue = DnuMax
      DO iNodeE = 1, nDOFE
        Dnu_0_Out(iNodeE) = Dnu_0_In(iNodeE)
      END DO

      DO iFace = 1, nFaces
        FaceValue = Dnu_0_In(1)
        DO iNodeE = 2, nDOFE
          FaceValue = FaceValue + Reconstruction(iFace,iNodeE) * ( Dnu_0_In(iNodeE) - Dnu_0_In(1) )
        END DO
        MinimumValue = MIN( MinimumValue, FaceValue )
        MaximumValue = MAX( MaximumValue, FaceValue )
      END DO

      Theta = One
      IF ( MinimumValue < LowerBound ) THEN
        Numerator   = ElementMean - LowerBound
        Denominator = ElementMean - MinimumValue
        IF ( Numerator <= Zero ) THEN
          Theta = Zero
        ELSE IF ( Denominator > Zero ) THEN
          IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( Numerator * SubnormalScale ) / ( Denominator * SubnormalScale )
          ELSE
            RatioValue = Numerator / Denominator
          END IF
          Theta = MIN( Theta, RatioValue )
        END IF
      END IF
      IF ( MaximumValue > DnuMax ) THEN
        Numerator   = DnuMax - ElementMean
        Denominator = MaximumValue - ElementMean
        IF ( Numerator <= Zero ) THEN
          Theta = Zero
        ELSE IF ( Denominator > Zero ) THEN
          IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( Numerator * SubnormalScale ) / ( Denominator * SubnormalScale )
          ELSE
            RatioValue = Numerator / Denominator
          END IF
          Theta = MIN( Theta, RatioValue )
        END IF
      END IF

      DO iCheck = 1, nLimiterChecks
        IF ( Theta < One ) THEN
          DO iNodeE = 1, nDOFE
            Dnu_0_Out(iNodeE) = ElementMean + Theta * ( Dnu_0_In(iNodeE) - ElementMean )
          END DO
        END IF

        Error = 0
        DO iFace = 1, nFaces
          FaceValue = Dnu_0_Out(1)
          DO iNodeE = 2, nDOFE
            FaceValue = FaceValue &
              + Reconstruction(iFace,iNodeE) * ( Dnu_0_Out(iNodeE) - Dnu_0_Out(1) )
          END DO
          IF ( .NOT. ( FaceValue >= LowerBound .AND. FaceValue <= DnuMax ) ) Error = 4
        END DO
        IF ( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

        FaceRoundoff = Zero
        DO iFace = 1, nFaces
          ReconstructionMagnitude = ABS( ElementMean ) + ABS( Dnu_0_In(1) )
          DO iNodeE = 2, nDOFE
            ReconstructionMagnitude = ReconstructionMagnitude &
              + ABS( Reconstruction(iFace,iNodeE) ) * ( ABS( Dnu_0_In(iNodeE) ) + ABS( Dnu_0_In(1) ) )
          END DO
          FaceRoundoff = MAX( FaceRoundoff, GammaValue * ReconstructionMagnitude + UnderflowMargin )
        END DO

        IF ( MinimumValue < LowerBound ) THEN
          SafeNumerator = MAX( Zero, ( ElementMean - LowerBound ) - FaceRoundoff )
          Denominator   = ElementMean - MinimumValue
          IF ( SafeNumerator <= Zero .OR. Denominator <= Zero ) THEN
            Theta = Zero
          ELSE IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( SafeNumerator * SubnormalScale ) / ( Denominator * SubnormalScale )
            Theta      = MIN( Theta, RatioValue )
          ELSE
            RatioValue = SafeNumerator / Denominator
            Theta      = MIN( Theta, RatioValue )
          END IF
        END IF
        IF ( MaximumValue > DnuMax ) THEN
          SafeNumerator = MAX( Zero, ( DnuMax - ElementMean ) - FaceRoundoff )
          Denominator   = MaximumValue - ElementMean
          IF ( SafeNumerator <= Zero .OR. Denominator <= Zero ) THEN
            Theta = Zero
          ELSE IF ( Denominator < NormalThreshold ) THEN
            RatioValue = ( SafeNumerator * SubnormalScale ) / ( Denominator * SubnormalScale )
            Theta      = MIN( Theta, RatioValue )
          ELSE
            RatioValue = SafeNumerator / Denominator
            Theta      = MIN( Theta, RatioValue )
          END IF
        END IF
      END DO

      IF ( Error /= 0 ) RETURN
      DO iNodeE = 1, nDOFE
        OneMinusDnu_0_Out(iNodeE) = One - Dnu_0_Out(iNodeE)
      END DO
    END IF

    Error = 0

  END SUBROUTINE LimitEquilibriumElement


END MODULE DiscreteEquilibriumModule
