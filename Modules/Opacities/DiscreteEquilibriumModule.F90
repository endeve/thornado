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

  PUBLIC :: LimitEquilibriumValues

CONTAINS



  SUBROUTINE LimitEquilibriumValues &
    ( Energy, QuadratureWeights, Reconstruction, Dnu_0, DnuMax, ElementMeans, Error, &
      OneMinusDnu_0_Option )

    ! Limit one species at one independent spatial DG node.
    ! Energy(nDOFE,nE) uses the caller's common energy units.
    ! QuadratureWeights(nDOFE) are positive reference-element weights.
    ! Reconstruction(nFaces,nDOFE) maps nodal values to constrained energy
    ! faces/nodes. Dnu_0(nDOFE,nE) is the disjoint inout dimensionless
    ! target; ElementMeans(nE) receives the frozen E**2-weighted means, capped
    ! only by DnuMax. When OneMinusDnu_0_Option(nDOFE,nE) is supplied with
    ! the exact Fermi-Dirac complement 1 - Dnu_0, degenerate cells (mean
    ! complement below 1/2) are limited identically in 1 - Dnu_0 space
    ! [1 - DnuMax, UpperOneMinusDnu] to prevent catastrophic cancellation and
    ! roundoff-margin discontinuities near Dnu_0 -> 1. All other arguments are
    ! read-only and must not alias Dnu_0/ElementMeans/OneMinusDnu_0_Option.
    ! There are no allocations, EOS or coefficient calls.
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

    REAL(DP), INTENT(in)              :: Energy(:,:)
    REAL(DP), INTENT(in)              :: QuadratureWeights(:)
    REAL(DP), INTENT(in)              :: Reconstruction(:,:)
    REAL(DP), INTENT(inout)           :: Dnu_0(:,:)
    REAL(DP), INTENT(in)              :: DnuMax
    REAL(DP), INTENT(out)             :: ElementMeans(:)
    INTEGER,  INTENT(out)             :: Error
    REAL(DP), INTENT(inout), OPTIONAL :: OneMinusDnu_0_Option(:,:)

    ! One ordinary contraction followed, only if necessary, by its existing
    ! reconstruction-roundoff correction and a second verification.
    INTEGER, PARAMETER :: nLimiterChecks = 2
    INTEGER, PARAMETER :: nDOFEMax       = 16

    INTEGER  :: nDOFE, nE, nFaces, iE, iNodeE, iFace, iCheck
    INTEGER  :: nReconstructionOperations
    LOGICAL  :: HaveOneMinusDnu_0
    REAL(DP) :: EnergyScale, TotalWeight, MeanCorrection, OneMinusMeanCorr, LocalWeight
    REAL(DP) :: LowerBound, MinOneMinusDnu, UpperOneMinusDnu, CurrOneMinusMean, NextOneMinusMean
    REAL(DP) :: MinimumValue, MaximumValue, FaceValue, Theta, Denominator, RatioValue
    REAL(DP) :: Original(nDOFEMax)
    REAL(DP) :: UnitRoundoff, GammaValue, ReconstructionMagnitude, FaceRoundoff
    REAL(DP) :: SafeNumerator, UnderflowMargin

    ElementMeans      = Zero
    Error             = 1
    nDOFE             = SIZE( Energy, 1 )
    nE                = SIZE( Energy, 2 )
    nFaces            = SIZE( Reconstruction, 1 )
    HaveOneMinusDnu_0 = PRESENT( OneMinusDnu_0_Option )

    IF ( MIN( nDOFE, nE ) < 1 .OR. nDOFE > nDOFEMax ) RETURN
    IF ( SIZE( Dnu_0, 1 ) /= nDOFE .OR. SIZE( Dnu_0, 2 ) /= nE &
         .OR. SIZE( QuadratureWeights ) /= nDOFE &
         .OR. SIZE( Reconstruction, 2 ) /= nDOFE &
         .OR. nFaces < nDOFE &
         .OR. SIZE( ElementMeans ) /= nE ) RETURN
    IF ( HaveOneMinusDnu_0 ) THEN
      IF ( SIZE( OneMinusDnu_0_Option, 1 ) /= nDOFE &
           .OR. SIZE( OneMinusDnu_0_Option, 2 ) /= nE ) RETURN
    END IF

    IF ( .NOT. IsFiniteDP( DnuMax ) ) RETURN
    IF ( DnuMax <= Zero .OR. DnuMax > One - EPSILON( One ) ) RETURN
    MinOneMinusDnu = One - DnuMax

    DO iNodeE = 1, nDOFE
      IF ( .NOT. IsFiniteDP( QuadratureWeights(iNodeE) ) ) RETURN
      IF ( QuadratureWeights(iNodeE) <= Zero ) RETURN
      DO iFace = 1, nFaces
        IF ( .NOT. IsFiniteDP( Reconstruction(iFace,iNodeE) ) ) RETURN
      END DO
    END DO

    DO iE = 1, nE
      DO iNodeE = 1, nDOFE
        IF ( .NOT. IsFiniteDP( Energy(iNodeE,iE) ) ) RETURN
        IF ( Energy(iNodeE,iE) <= Zero ) RETURN
        IF ( .NOT. IsFiniteDP( Dnu_0(iNodeE,iE) ) ) RETURN
        IF ( HaveOneMinusDnu_0 ) THEN
          IF ( .NOT. IsFiniteDP( OneMinusDnu_0_Option(iNodeE,iE) ) ) RETURN
        END IF
      END DO
    END DO

    ! Difference-form means preserve a constant target exactly. Freeze every
    ! mean before using neighboring elements to construct lower/upper bounds.
    DO iE = 1, nE
      EnergyScale = Zero
      DO iNodeE = 1, nDOFE
        EnergyScale = MAX( EnergyScale, Energy(iNodeE,iE) )
      END DO
      TotalWeight      = Zero
      MeanCorrection   = Zero
      OneMinusMeanCorr = Zero
      DO iNodeE = 1, nDOFE
        LocalWeight = QuadratureWeights(iNodeE) * ( Energy(iNodeE,iE) / EnergyScale )**2
        TotalWeight = TotalWeight + LocalWeight
        IF ( iNodeE > 1 ) THEN
          MeanCorrection = MeanCorrection + LocalWeight * ( Dnu_0(iNodeE,iE) - Dnu_0(1,iE) )
          IF ( HaveOneMinusDnu_0 ) &
            OneMinusMeanCorr = OneMinusMeanCorr &
              + LocalWeight * ( OneMinusDnu_0_Option(iNodeE,iE) - OneMinusDnu_0_Option(1,iE) )
        END IF
      END DO
      IF ( TotalWeight <= Zero ) RETURN
      ElementMeans(iE) = Dnu_0(1,iE) + MeanCorrection / TotalWeight
      IF ( HaveOneMinusDnu_0 ) THEN
        CurrOneMinusMean = OneMinusDnu_0_Option(1,iE) + OneMinusMeanCorr / TotalWeight
        IF ( CurrOneMinusMean < Half ) THEN
          IF ( CurrOneMinusMean < MinOneMinusDnu ) THEN
            OneMinusDnu_0_Option(:,iE) = MinOneMinusDnu
            ElementMeans(iE)           = DnuMax
            Dnu_0(:,iE)                = DnuMax
          ELSE
            ElementMeans(iE) = One - CurrOneMinusMean
          END IF
        ELSE
          IF ( ElementMeans(iE) > DnuMax ) THEN
            ElementMeans(iE)           = DnuMax
            Dnu_0(:,iE)                = DnuMax
            OneMinusDnu_0_Option(:,iE) = MinOneMinusDnu
          END IF
        END IF
      ELSE
        IF ( ElementMeans(iE) > DnuMax ) THEN
          ElementMeans(iE) = DnuMax
          Dnu_0(:,iE)      = DnuMax
        END IF
      END IF
    END DO

    nReconstructionOperations = 4 * nDOFE + 8
    UnitRoundoff              = Half * EPSILON( One )
    GammaValue                = REAL( nReconstructionOperations, DP ) * UnitRoundoff
    GammaValue                = GammaValue / ( One - GammaValue )
    ! Use smallest positive normal TINY(One) rather than a subnormal so
    ! Flush-To-Zero (FTZ) modes under aggressive -O3 never collapse the margin to 0.
    UnderflowMargin           = REAL( nReconstructionOperations, DP ) * TINY( One )

    ! Stream CurrOneMinusMean / NextOneMinusMean over ascending iE without a
    ! 512-element per-thread GPU stack buffer; OneMinusDnu_0_Option(:,iE) and
    ! OneMinusDnu_0_Option(:,iE+1) are still untouched post-Pass-1 values when read.
    CurrOneMinusMean = One - ElementMeans(1)
    IF ( HaveOneMinusDnu_0 .AND. ElementMeans(1) > Half ) THEN
      EnergyScale = Zero
      DO iNodeE = 1, nDOFE
        EnergyScale = MAX( EnergyScale, Energy(iNodeE,1) )
      END DO
      TotalWeight      = Zero
      OneMinusMeanCorr = Zero
      DO iNodeE = 1, nDOFE
        LocalWeight = QuadratureWeights(iNodeE) * ( Energy(iNodeE,1) / EnergyScale )**2
        TotalWeight = TotalWeight + LocalWeight
        IF ( iNodeE > 1 ) &
          OneMinusMeanCorr = OneMinusMeanCorr &
            + LocalWeight * ( OneMinusDnu_0_Option(iNodeE,1) - OneMinusDnu_0_Option(1,1) )
      END DO
      CurrOneMinusMean = OneMinusDnu_0_Option(1,1) + OneMinusMeanCorr / TotalWeight
      IF ( CurrOneMinusMean >= Half ) CurrOneMinusMean = One - ElementMeans(1)
    END IF

    DO iE = 1, nE
      LowerBound       = Zero
      NextOneMinusMean = One
      IF ( iE < nE ) THEN
        LowerBound       = ElementMeans(iE+1)
        NextOneMinusMean = One - ElementMeans(iE+1)
        IF ( HaveOneMinusDnu_0 .AND. ElementMeans(iE+1) > Half ) THEN
          EnergyScale = Zero
          DO iNodeE = 1, nDOFE
            EnergyScale = MAX( EnergyScale, Energy(iNodeE,iE+1) )
          END DO
          TotalWeight      = Zero
          OneMinusMeanCorr = Zero
          DO iNodeE = 1, nDOFE
            LocalWeight = QuadratureWeights(iNodeE) * ( Energy(iNodeE,iE+1) / EnergyScale )**2
            TotalWeight = TotalWeight + LocalWeight
            IF ( iNodeE > 1 ) &
              OneMinusMeanCorr = OneMinusMeanCorr &
                + LocalWeight * ( OneMinusDnu_0_Option(iNodeE,iE+1) - OneMinusDnu_0_Option(1,iE+1) )
          END DO
          NextOneMinusMean = OneMinusDnu_0_Option(1,iE+1) + OneMinusMeanCorr / TotalWeight
          IF ( NextOneMinusMean >= Half ) NextOneMinusMean = One - ElementMeans(iE+1)
        END IF
        UpperOneMinusDnu = NextOneMinusMean
      ELSE IF ( nE > 1 ) THEN
        IF ( ElementMeans(nE-1) > Zero ) &
          LowerBound = ElementMeans(nE) * ( ElementMeans(nE) / ElementMeans(nE-1) )
        UpperOneMinusDnu = One - LowerBound
      ELSE
        UpperOneMinusDnu = One
      END IF

      IF ( HaveOneMinusDnu_0 .AND. CurrOneMinusMean < Half ) THEN
        ! Degenerate cell (mean Dnu_0 > 1/2): limit identically in 1 - Dnu_0
        ! space [MinOneMinusDnu, UpperOneMinusDnu] so all face reconstructions
        ! and roundoff margins retain full relative precision near Dnu_0 -> 1.
        Error = 2
        IF ( CurrOneMinusMean < MinOneMinusDnu .OR. CurrOneMinusMean > UpperOneMinusDnu ) RETURN

        MinimumValue = MinOneMinusDnu
        MaximumValue = UpperOneMinusDnu
        DO iNodeE = 1, nDOFE
          Original(iNodeE) = OneMinusDnu_0_Option(iNodeE,iE)
        END DO

        DO iFace = 1, nFaces
          FaceValue = Original(1)
          DO iNodeE = 2, nDOFE
            FaceValue = FaceValue + Reconstruction(iFace,iNodeE) * ( Original(iNodeE) - Original(1) )
          END DO
          MinimumValue = MIN( MinimumValue, FaceValue )
          MaximumValue = MAX( MaximumValue, FaceValue )
        END DO

        Theta = One
        IF ( MinimumValue < MinOneMinusDnu ) THEN
          Denominator = CurrOneMinusMean - MinimumValue
          IF ( Denominator > Zero ) &
            Theta = MIN( Theta, ( CurrOneMinusMean - MinOneMinusDnu ) / Denominator )
        END IF
        IF ( MaximumValue > UpperOneMinusDnu ) THEN
          Denominator = MaximumValue - CurrOneMinusMean
          IF ( Denominator > Zero ) &
            Theta = MIN( Theta, ( UpperOneMinusDnu - CurrOneMinusMean ) / Denominator )
        END IF

        DO iCheck = 1, nLimiterChecks
          IF ( Theta < One ) THEN
            DO iNodeE = 1, nDOFE
              OneMinusDnu_0_Option(iNodeE,iE) = CurrOneMinusMean + Theta * ( Original(iNodeE) - CurrOneMinusMean )
            END DO
          END IF

          Error = 0
          DO iFace = 1, nFaces
            FaceValue = OneMinusDnu_0_Option(1,iE)
            DO iNodeE = 2, nDOFE
              FaceValue = FaceValue &
                + Reconstruction(iFace,iNodeE) * ( OneMinusDnu_0_Option(iNodeE,iE) - OneMinusDnu_0_Option(1,iE) )
            END DO
            IF ( FaceValue < MinOneMinusDnu .OR. FaceValue > UpperOneMinusDnu ) Error = 4
          END DO
          IF ( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

          FaceRoundoff = Zero
          DO iFace = 1, nFaces
            ReconstructionMagnitude = ABS( CurrOneMinusMean ) + ABS( Original(1) )
            DO iNodeE = 2, nDOFE
              ReconstructionMagnitude = ReconstructionMagnitude &
                + ABS( Reconstruction(iFace,iNodeE) ) * ( ABS( Original(iNodeE) ) + ABS( Original(1) ) )
            END DO
            FaceRoundoff = MAX( FaceRoundoff, GammaValue * ReconstructionMagnitude + UnderflowMargin )
          END DO

          IF ( MinimumValue < MinOneMinusDnu ) THEN
            SafeNumerator = MAX( Zero, ( CurrOneMinusMean - MinOneMinusDnu ) - FaceRoundoff )
            Denominator   = CurrOneMinusMean - MinimumValue
            IF ( Denominator > Zero ) THEN
              RatioValue = SafeNumerator / Denominator
              Theta      = MIN( Theta, RatioValue )
            ELSE
              Theta      = Zero
            END IF
          END IF
          IF ( MaximumValue > UpperOneMinusDnu ) THEN
            SafeNumerator = MAX( Zero, ( UpperOneMinusDnu - CurrOneMinusMean ) - FaceRoundoff )
            Denominator   = MaximumValue - CurrOneMinusMean
            IF ( Denominator > Zero ) THEN
              RatioValue = SafeNumerator / Denominator
              Theta      = MIN( Theta, RatioValue )
            ELSE
              Theta      = Zero
            END IF
          END IF
        END DO

        IF ( Error /= 0 ) RETURN
        DO iNodeE = 1, nDOFE
          Dnu_0(iNodeE,iE) = MIN( DnuMax, One - OneMinusDnu_0_Option(iNodeE,iE) )
        END DO
      ELSE
        Error = 2
        IF ( ElementMeans(iE) < LowerBound .OR. ElementMeans(iE) > DnuMax ) RETURN

        MinimumValue = LowerBound
        MaximumValue = DnuMax
        DO iNodeE = 1, nDOFE
          Original(iNodeE) = Dnu_0(iNodeE,iE)
        END DO

        DO iFace = 1, nFaces
          FaceValue = Original(1)
          DO iNodeE = 2, nDOFE
            FaceValue = FaceValue + Reconstruction(iFace,iNodeE) * ( Original(iNodeE) - Original(1) )
          END DO
          MinimumValue = MIN( MinimumValue, FaceValue )
          MaximumValue = MAX( MaximumValue, FaceValue )
        END DO

        Theta = One
        IF ( MinimumValue < LowerBound ) THEN
          Denominator = ElementMeans(iE) - MinimumValue
          IF ( Denominator > Zero ) &
            Theta = MIN( Theta, ( ElementMeans(iE) - LowerBound ) / Denominator )
        END IF
        IF ( MaximumValue > DnuMax ) THEN
          Denominator = MaximumValue - ElementMeans(iE)
          IF ( Denominator > Zero ) &
            Theta = MIN( Theta, ( DnuMax - ElementMeans(iE) ) / Denominator )
        END IF

        DO iCheck = 1, nLimiterChecks
          IF ( Theta < One ) THEN
            DO iNodeE = 1, nDOFE
              Dnu_0(iNodeE,iE) = ElementMeans(iE) + Theta * ( Original(iNodeE) - ElementMeans(iE) )
            END DO
          END IF

          Error = 0
          DO iFace = 1, nFaces
            FaceValue = Dnu_0(1,iE)
            DO iNodeE = 2, nDOFE
              FaceValue = FaceValue &
                + Reconstruction(iFace,iNodeE) * ( Dnu_0(iNodeE,iE) - Dnu_0(1,iE) )
            END DO
            IF ( FaceValue < LowerBound .OR. FaceValue > DnuMax ) Error = 4
          END DO
          IF ( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

          ! sec:limiterrepair: round Theta inward by the reconstruction-roundoff
          ! bound so every represented face satisfies [LowerBound, DnuMax].
          FaceRoundoff = Zero
          DO iFace = 1, nFaces
            ReconstructionMagnitude = ABS( ElementMeans(iE) ) + ABS( Original(1) )
            DO iNodeE = 2, nDOFE
              ReconstructionMagnitude = ReconstructionMagnitude &
                + ABS( Reconstruction(iFace,iNodeE) ) * ( ABS( Original(iNodeE) ) + ABS( Original(1) ) )
            END DO
            FaceRoundoff = MAX( FaceRoundoff, GammaValue * ReconstructionMagnitude + UnderflowMargin )
          END DO

          IF ( MinimumValue < LowerBound ) THEN
            SafeNumerator = MAX( Zero, ( ElementMeans(iE) - LowerBound ) - FaceRoundoff )
            Denominator   = ElementMeans(iE) - MinimumValue
            IF ( Denominator > Zero ) THEN
              RatioValue = SafeNumerator / Denominator
              Theta      = MIN( Theta, RatioValue )
            ELSE
              Theta      = Zero
            END IF
          END IF
          IF ( MaximumValue > DnuMax ) THEN
            SafeNumerator = MAX( Zero, ( DnuMax - ElementMeans(iE) ) - FaceRoundoff )
            Denominator   = MaximumValue - ElementMeans(iE)
            IF ( Denominator > Zero ) THEN
              RatioValue = SafeNumerator / Denominator
              Theta      = MIN( Theta, RatioValue )
            ELSE
              Theta      = Zero
            END IF
          END IF
        END DO

        IF ( Error /= 0 ) RETURN
        IF ( HaveOneMinusDnu_0 ) THEN
          DO iNodeE = 1, nDOFE
            OneMinusDnu_0_Option(iNodeE,iE) = One - Dnu_0(iNodeE,iE)
          END DO
        END IF
      END IF
      CurrOneMinusMean = NextOneMinusMean
    END DO

    Error = 0

  END SUBROUTINE LimitEquilibriumValues


END MODULE DiscreteEquilibriumModule
