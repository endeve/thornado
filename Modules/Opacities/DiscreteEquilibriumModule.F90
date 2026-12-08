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
    ( Energy, QuadratureWeights, Reconstruction, Dnu_0, UpperCap, ElementMeans, Error, &
      Vacancies_Option )

    ! Limit one species at one independent spatial DG node.
    ! Energy(nDOFE,nE) uses the caller's common energy units.
    ! QuadratureWeights(nDOFE) are positive reference-element weights.
    ! Reconstruction(nFaces,nDOFE) maps nodal values to constrained energy
    ! faces/nodes. Dnu_0(nDOFE,nE) is the disjoint inout dimensionless
    ! target; ElementMeans(nE) receives the frozen E**2-weighted means, capped
    ! only by UpperCap. When Vacancies_Option(nDOFE,nE) is supplied with
    ! the exact Fermi-Dirac vacancy 1 - Dnu_0, degenerate cells (mean vacancy
    ! below 1/2) are limited identically in vacancy space [1 - UpperCap,
    ! UpperVacancy] to prevent catastrophic cancellation and roundoff-margin
    ! discontinuities near Dnu_0 -> 1. All other arguments are read-only and
    ! must not alias Dnu_0/ElementMeans/Vacancies_Option. There are no
    ! allocations, EOS or coefficient calls.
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
    REAL(DP), INTENT(in)              :: UpperCap
    REAL(DP), INTENT(out)             :: ElementMeans(:)
    INTEGER,  INTENT(out)             :: Error
    REAL(DP), INTENT(inout), OPTIONAL :: Vacancies_Option(:,:)

    ! One ordinary contraction followed, only if necessary, by its existing
    ! reconstruction-roundoff correction and a second verification.
    INTEGER, PARAMETER :: nLimiterChecks = 2
    INTEGER, PARAMETER :: nDOFEMax       = 16

    INTEGER  :: nDOFE, nE, nFaces, iE, iNodeE, iFace, iCheck
    INTEGER  :: nReconstructionOperations
    LOGICAL  :: HaveVacancies
    REAL(DP) :: EnergyScale, TotalWeight, MeanCorrection, VacancyMeanCorrection, LocalWeight
    REAL(DP) :: LowerBound, MinVacancy, UpperVacancy, CurrVacancyMean, NextVacancyMean
    REAL(DP) :: MinimumValue, MaximumValue, FaceValue, Theta, Denominator, RatioValue
    REAL(DP) :: Original(nDOFEMax)
    REAL(DP) :: UnitRoundoff, GammaValue, ReconstructionMagnitude, FaceRoundoff
    REAL(DP) :: SafeNumerator, UnderflowMargin

    ElementMeans     = Zero
    Error         = 1
    nDOFE        = SIZE( Energy, 1 )
    nE        = SIZE( Energy, 2 )
    nFaces        = SIZE( Reconstruction, 1 )
    HaveVacancies = PRESENT( Vacancies_Option )

    IF ( MIN( nDOFE, nE ) < 1 .OR. nDOFE > nDOFEMax ) RETURN
    IF ( SIZE( Dnu_0, 1 ) /= nDOFE .OR. SIZE( Dnu_0, 2 ) /= nE &
         .OR. SIZE( QuadratureWeights ) /= nDOFE &
         .OR. SIZE( Reconstruction, 2 ) /= nDOFE &
         .OR. nFaces < nDOFE &
         .OR. SIZE( ElementMeans ) /= nE ) RETURN
    IF ( HaveVacancies ) THEN
      IF ( SIZE( Vacancies_Option, 1 ) /= nDOFE .OR. SIZE( Vacancies_Option, 2 ) /= nE ) RETURN
    END IF

    IF ( .NOT. IsFiniteDP( UpperCap ) ) RETURN
    IF ( UpperCap <= Zero .OR. UpperCap > One - EPSILON( One ) ) RETURN
    MinVacancy = One - UpperCap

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
        IF ( HaveVacancies ) THEN
          IF ( .NOT. IsFiniteDP( Vacancies_Option(iNodeE,iE) ) ) RETURN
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
      TotalWeight       = Zero
      MeanCorrection    = Zero
      VacancyMeanCorrection = Zero
      DO iNodeE = 1, nDOFE
        LocalWeight = QuadratureWeights(iNodeE) * ( Energy(iNodeE,iE) / EnergyScale )**2
        TotalWeight = TotalWeight + LocalWeight
        IF ( iNodeE > 1 ) THEN
          MeanCorrection = MeanCorrection + LocalWeight * ( Dnu_0(iNodeE,iE) - Dnu_0(1,iE) )
          IF ( HaveVacancies ) &
            VacancyMeanCorrection = VacancyMeanCorrection &
              + LocalWeight * ( Vacancies_Option(iNodeE,iE) - Vacancies_Option(1,iE) )
        END IF
      END DO
      IF ( TotalWeight <= Zero ) RETURN
      ElementMeans(iE) = Dnu_0(1,iE) + MeanCorrection / TotalWeight
      IF ( HaveVacancies ) THEN
        CurrVacancyMean = Vacancies_Option(1,iE) + VacancyMeanCorrection / TotalWeight
        IF ( CurrVacancyMean < Half ) THEN
          IF ( CurrVacancyMean < MinVacancy ) THEN
            Vacancies_Option(:,iE) = MinVacancy
            ElementMeans(iE)       = UpperCap
            Dnu_0(:,iE)            = UpperCap
          ELSE
            ElementMeans(iE) = One - CurrVacancyMean
          END IF
        ELSE
          IF ( ElementMeans(iE) > UpperCap ) THEN
            ElementMeans(iE)       = UpperCap
            Dnu_0(:,iE)            = UpperCap
            Vacancies_Option(:,iE) = MinVacancy
          END IF
        END IF
      ELSE
        IF ( ElementMeans(iE) > UpperCap ) THEN
          ElementMeans(iE) = UpperCap
          Dnu_0(:,iE)      = UpperCap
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

    ! Stream CurrVacancyMean / NextVacancyMean over ascending iE without a
    ! 512-element per-thread GPU stack buffer; Vacancies_Option(:,iE) and
    ! Vacancies_Option(:,iE+1) are still untouched post-Pass-1 values when read.
    CurrVacancyMean = One - ElementMeans(1)
    IF ( HaveVacancies .AND. ElementMeans(1) > Half ) THEN
      EnergyScale = Zero
      DO iNodeE = 1, nDOFE
        EnergyScale = MAX( EnergyScale, Energy(iNodeE,1) )
      END DO
      TotalWeight           = Zero
      VacancyMeanCorrection = Zero
      DO iNodeE = 1, nDOFE
        LocalWeight = QuadratureWeights(iNodeE) * ( Energy(iNodeE,1) / EnergyScale )**2
        TotalWeight = TotalWeight + LocalWeight
        IF ( iNodeE > 1 ) &
          VacancyMeanCorrection = VacancyMeanCorrection &
            + LocalWeight * ( Vacancies_Option(iNodeE,1) - Vacancies_Option(1,1) )
      END DO
      CurrVacancyMean = Vacancies_Option(1,1) + VacancyMeanCorrection / TotalWeight
      IF ( CurrVacancyMean >= Half ) CurrVacancyMean = One - ElementMeans(1)
    END IF

    DO iE = 1, nE
      LowerBound      = Zero
      NextVacancyMean = One
      IF ( iE < nE ) THEN
        LowerBound      = ElementMeans(iE+1)
        NextVacancyMean = One - ElementMeans(iE+1)
        IF ( HaveVacancies .AND. ElementMeans(iE+1) > Half ) THEN
          EnergyScale = Zero
          DO iNodeE = 1, nDOFE
            EnergyScale = MAX( EnergyScale, Energy(iNodeE,iE+1) )
          END DO
          TotalWeight           = Zero
          VacancyMeanCorrection = Zero
          DO iNodeE = 1, nDOFE
            LocalWeight = QuadratureWeights(iNodeE) * ( Energy(iNodeE,iE+1) / EnergyScale )**2
            TotalWeight = TotalWeight + LocalWeight
            IF ( iNodeE > 1 ) &
              VacancyMeanCorrection = VacancyMeanCorrection &
                + LocalWeight * ( Vacancies_Option(iNodeE,iE+1) - Vacancies_Option(1,iE+1) )
          END DO
          NextVacancyMean = Vacancies_Option(1,iE+1) + VacancyMeanCorrection / TotalWeight
          IF ( NextVacancyMean >= Half ) NextVacancyMean = One - ElementMeans(iE+1)
        END IF
        UpperVacancy = NextVacancyMean
      ELSE IF ( nE > 1 ) THEN
        IF ( ElementMeans(nE-1) > Zero ) &
          LowerBound = ElementMeans(nE) * ( ElementMeans(nE) / ElementMeans(nE-1) )
        UpperVacancy = One - LowerBound
      ELSE
        UpperVacancy = One
      END IF

      IF ( HaveVacancies .AND. CurrVacancyMean < Half ) THEN
        ! Degenerate cell (mean F0 > 1/2): limit identically in vacancy space
        ! V = 1 - F0 in [MinVacancy, UpperVacancy] so all face reconstructions
        ! and roundoff margins retain full relative precision near F0 -> 1.
        Error = 2
        IF ( CurrVacancyMean < MinVacancy .OR. CurrVacancyMean > UpperVacancy ) RETURN

        MinimumValue = MinVacancy
        MaximumValue = UpperVacancy
        DO iNodeE = 1, nDOFE
          Original(iNodeE) = Vacancies_Option(iNodeE,iE)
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
        IF ( MinimumValue < MinVacancy ) THEN
          Denominator = CurrVacancyMean - MinimumValue
          IF ( Denominator > Zero ) &
            Theta = MIN( Theta, ( CurrVacancyMean - MinVacancy ) / Denominator )
        END IF
        IF ( MaximumValue > UpperVacancy ) THEN
          Denominator = MaximumValue - CurrVacancyMean
          IF ( Denominator > Zero ) &
            Theta = MIN( Theta, ( UpperVacancy - CurrVacancyMean ) / Denominator )
        END IF

        DO iCheck = 1, nLimiterChecks
          IF ( Theta < One ) THEN
            DO iNodeE = 1, nDOFE
              Vacancies_Option(iNodeE,iE) = CurrVacancyMean + Theta * ( Original(iNodeE) - CurrVacancyMean )
            END DO
          END IF

          Error = 0
          DO iFace = 1, nFaces
            FaceValue = Vacancies_Option(1,iE)
            DO iNodeE = 2, nDOFE
              FaceValue = FaceValue &
                + Reconstruction(iFace,iNodeE) * ( Vacancies_Option(iNodeE,iE) - Vacancies_Option(1,iE) )
            END DO
            IF ( FaceValue < MinVacancy .OR. FaceValue > UpperVacancy ) Error = 4
          END DO
          IF ( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

          FaceRoundoff = Zero
          DO iFace = 1, nFaces
            ReconstructionMagnitude = ABS( CurrVacancyMean ) + ABS( Original(1) )
            DO iNodeE = 2, nDOFE
              ReconstructionMagnitude = ReconstructionMagnitude &
                + ABS( Reconstruction(iFace,iNodeE) ) * ( ABS( Original(iNodeE) ) + ABS( Original(1) ) )
            END DO
            FaceRoundoff = MAX( FaceRoundoff, GammaValue * ReconstructionMagnitude + UnderflowMargin )
          END DO

          IF ( MinimumValue < MinVacancy ) THEN
            SafeNumerator = MAX( Zero, ( CurrVacancyMean - MinVacancy ) - FaceRoundoff )
            Denominator   = CurrVacancyMean - MinimumValue
            RatioValue    = SafeNumerator / Denominator
            Theta         = MIN( Theta, RatioValue )
          END IF
          IF ( MaximumValue > UpperVacancy ) THEN
            SafeNumerator = MAX( Zero, ( UpperVacancy - CurrVacancyMean ) - FaceRoundoff )
            Denominator   = MaximumValue - CurrVacancyMean
            RatioValue    = SafeNumerator / Denominator
            Theta         = MIN( Theta, RatioValue )
          END IF
        END DO

        IF ( Error /= 0 ) RETURN
        DO iNodeE = 1, nDOFE
          Dnu_0(iNodeE,iE) = MIN( UpperCap, One - Vacancies_Option(iNodeE,iE) )
        END DO
      ELSE
        Error = 2
        IF ( ElementMeans(iE) < LowerBound .OR. ElementMeans(iE) > UpperCap ) RETURN

        MinimumValue = LowerBound
        MaximumValue = UpperCap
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
        IF ( MaximumValue > UpperCap ) THEN
          Denominator = MaximumValue - ElementMeans(iE)
          IF ( Denominator > Zero ) &
            Theta = MIN( Theta, ( UpperCap - ElementMeans(iE) ) / Denominator )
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
            IF ( FaceValue < LowerBound .OR. FaceValue > UpperCap ) Error = 4
          END DO
          IF ( Error == 0 .OR. iCheck == nLimiterChecks ) EXIT

          ! sec:limiterrepair: round Theta inward by the reconstruction-roundoff
          ! bound so every represented face satisfies [LowerBound, UpperCap].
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
            RatioValue    = SafeNumerator / Denominator
            Theta         = MIN( Theta, RatioValue )
          END IF
          IF ( MaximumValue > UpperCap ) THEN
            SafeNumerator = MAX( Zero, ( UpperCap - ElementMeans(iE) ) - FaceRoundoff )
            Denominator   = MaximumValue - ElementMeans(iE)
            RatioValue    = SafeNumerator / Denominator
            Theta         = MIN( Theta, RatioValue )
          END IF
        END DO

        IF ( Error /= 0 ) RETURN
        IF ( HaveVacancies ) THEN
          DO iNodeE = 1, nDOFE
            Vacancies_Option(iNodeE,iE) = One - Dnu_0(iNodeE,iE)
          END DO
        END IF
      END IF
      CurrVacancyMean = NextVacancyMean
    END DO

    Error = 0

  END SUBROUTINE LimitEquilibriumValues


END MODULE DiscreteEquilibriumModule
