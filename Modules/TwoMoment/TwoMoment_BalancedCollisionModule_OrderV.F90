MODULE TwoMoment_BalancedCollisionModule_OrderV

  ! Structured-loop discrete collision constants, source evaluation, detailed-balance
  ! kernels, moving-frame moment identities, and physical acceptance checks for
  ! the balanced-AA neutrino-matter solver (design sec:interfaces, sec:processmap,
  ! sec:processbalance, sec:netexchangegrouping, sec:acceptanceexact).
  !
  ! Plain Thornado-style Fortran: zero derived types, zero POINTER descriptors,
  ! and zero CHARACTER string manipulation inside GPU-callable routines.
  ! Uses contiguous per-process rate arrays without an indirection list:
  !   - Within-species scattering (NNS, NES, NMS): ScatGain/ScatLoss(nE_G,nE_G,nS,3)
  !   - Within-family pair (Pair, NuPair, Brem):   PairGain/PairLoss(nE_G,nE_G,nFamilies,3)
  !   - Cross-family flavor (LFE, LFC, IMD):       FlavorGain/FlavorLoss(nE_G,nE_G,2,3)
  ! Ordinary REAL(DP) arithmetic throughout; flattened energy-species node iES = (iS-1)*nE_G + iN_E.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two
  USE LinearAlgebraModule, ONLY: &
    VectorNorm2_Kernel
  USE ArrayUtilitiesModule, ONLY: IsFiniteDP
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeFluxNorm_Scalar, ComputeMinerboPressure_Scalar, &
    ComputeMinerboPressureIncrement_Real

  IMPLICIT NONE
  PRIVATE

  ! Diagnostic process ordering (shared with FLASH-X Config interface).
  INTEGER, PARAMETER, PUBLIC :: iC_EmAb = 1, iC_Iso = 2, iC_NNS = 3, iC_NES = 4, &
    iC_Pair = 5, iC_NuPair = 6, iC_Brem = 7, iC_NMS = 8, iC_LFE = 9, iC_LFC = 10, &
    iC_IMD = 11, nC = 11

  ! Physical binary collision process indices (Enabled(1:9)).
  INTEGER, PARAMETER, PUBLIC :: iProc_NNS = 1, iProc_NES = 2, iProc_Pair = 3, &
    iProc_NuPair = 4, iProc_Brem = 5, iProc_NMS = 6, iProc_LFE = 7, iProc_LFC = 8, &
    iProc_IMD = 9, nCollisionProcesses = 9
  INTEGER, PARAMETER, PUBLIC :: CollisionProcessIndex(nCollisionProcesses) = &
    [ iC_NNS, iC_NES, iC_Pair, iC_NuPair, iC_Brem, iC_NMS, iC_LFE, iC_LFC, iC_IMD ]

  ! Structured rate-array channels.
  INTEGER, PARAMETER, PUBLIC :: iScat_NNS = 1, iScat_NES = 2, iScat_NMS = 3, nScatProcesses = 3
  INTEGER, PARAMETER, PUBLIC :: ScatProcessID(nScatProcesses) = [ iProc_NNS, iProc_NES, iProc_NMS ]
  INTEGER, PARAMETER, PUBLIC :: iPair_Pair = 1, iPair_NuPair = 2, iPair_Brem = 3, nPairProcesses = 3
  INTEGER, PARAMETER, PUBLIC :: PairProcessID(nPairProcesses) = [ iProc_Pair, iProc_NuPair, iProc_Brem ]
  INTEGER, PARAMETER, PUBLIC :: iFlav_LFE = 1, iFlav_LFC = 2, iFlav_IMD = 3, nFlavProcesses = 3
  INTEGER, PARAMETER, PUBLIC :: FlavorProcessID(nFlavProcesses) = [ iProc_LFE, iProc_LFC, iProc_IMD ]

  ! Radiation recovery, matter-transfer, and thermal state indices.
  INTEGER, PARAMETER, PUBLIC :: RadiationRecoveryAnderson = 2
  INTEGER, PARAMETER, PUBLIC :: iMatterYe = 1, iMatterYm = 2, iMatterEnergy = 3, &
    iMatterS1 = 4, iMatterS2 = 5, iMatterS3 = 6
  INTEGER, PARAMETER, PUBLIC :: iThermalT = 1, iThermalYe = 2, iThermalYm = 3

  ! Integer operation and reason codes returned by GPU/CPU solver routines and
  ! decoded to diagnostic strings on the host only via DescribeBalancedStatus.
  INTEGER, PARAMETER, PUBLIC :: &
    iOp_None          = 0, &
    iOp_Config        = 1, &
    iOp_MuonMethod    = 2, &
    iOp_Init          = 3, &
    iOp_EOSRecovery   = 4, &
    iOp_EvalCoefficients     = 5, &
    iOp_BalancedStage = 6

  INTEGER, PARAMETER, PUBLIC :: &
    iReason_None               = 0,  &
    iReason_OK                 = 1,  &
    iReason_InvalidInput       = 2,  &
    iReason_EOSRecovery        = 3,  &
    iReason_OutOfDomain        = 4,  &
    iReason_Dnu0Failed       = 5,  &
    iReason_CoefficientsFailed        = 6,  &
    iReason_MuonMethod         = 7,  &
    iReason_IncomingRecovery   = 8,  &
    iReason_InitialDecode      = 9,  &
    iReason_InitialResidual    = 10, &
    iReason_InitialAccept      = 11, &
    iReason_MapFailed          = 12, &
    iReason_RestrictFailed     = 13, &
    iReason_AndersonFailed     = 14, &
    iReason_BudgetExhausted    = 15, &
    iReason_FinalDiagFailed    = 16, &
    iReason_DecodeFailed       = 17, &
    iReason_ConservationFailed = 18, &
    iReason_SourceFailed       = 19, &
    iReason_ZeroAdvance        = 20, &
    iReason_LeptonInvert       = 21, &
    iReason_FlavorInvert       = 22, &
    iReason_NumberBlock        = 23, &
    iReason_WorkspaceNotReady  = 24, &
    iReason_StageBypass        = 25, &
    iReason_Accepted           = 26

  ! sec:acceptanceexact binary64 conservation roundoff allowance (128 * EPSILON(1))
  ! and exact-zero inventory floor in native residual units.
  REAL(DP), PARAMETER :: ConservationRoundoffFactor = 128.0_DP
  REAL(DP), PARAMETER :: ConservationAbsoluteFloor  = 1.0e-300_DP

  ! Stack-buffer node limit to eliminate per-call heap allocations on standard grids.
  INTEGER, PARAMETER, PUBLIC :: nMaxEnergySpeciesNodes = 512

  PUBLIC :: CollisionProcessIndexOf, ScatProcessIDOf, PairProcessIDOf, FlavorProcessIDOf
  PUBLIC :: DescribeBalancedStatus
  PUBLIC :: CombineCollisionRates
  PUBLIC :: BalanceReactionPair, BalanceEmissionCoefficient
  PUBLIC :: InSterbenzInterval, ComputeReactionCurrent
  PUBLIC :: AccumulateFamilySource, AccumulateEmissionFamilySource
  PUBLIC :: AccumulateIMDFamilySource, FinalizeFamilySource
  PUBLIC :: ComputeCollisionSources
  PUBLIC :: ComputeMovingIncrement, ComputeMovingMoments
  PUBLIC :: CheckConservation, ComputeAcceptanceNorm, CompareAcceptance
  PUBLIC :: ComputeInitialRadiationNorm, CheckAcceptance_TwoMoment_OrderV

CONTAINS



  SUBROUTINE DescribeBalancedStatus( OpCode, ReasonCode, Operation, Reason )
    ! Host-only decoder mapping integer OpCode and ReasonCode returned by GPU/CPU
    ! solver procedures to human-readable diagnostic strings for failure reports.
    INTEGER,          INTENT(in)  :: OpCode, ReasonCode
    CHARACTER(LEN=*), INTENT(out) :: Operation, Reason

    SELECT CASE ( OpCode )
    CASE ( iOp_Config )
      Operation = 'configuration'
    CASE ( iOp_MuonMethod )
      Operation = 'method-2 muon EmAb'
    CASE ( iOp_Init )
      Operation = 'balanced solver initialization'
    CASE ( iOp_EOSRecovery )
      Operation = 'existing EOS temperature recovery'
    CASE ( iOp_EvalCoefficients )
      Operation = 'physical EOS, limited target and coefficient evaluation'
    CASE ( iOp_BalancedStage )
      Operation = 'balanced coupled Anderson stage'
    CASE DEFAULT
      Operation = 'balanced coupled Anderson solver'
    END SELECT

    SELECT CASE ( ReasonCode )
    CASE ( iReason_OK )
      Reason = 'Physical equilibrium and collision coefficients evaluated.'
    CASE ( iReason_Accepted )
      Reason = 'Conserved coupled Anderson stage accepted.'
    CASE ( iReason_StageBypass )
      Reason = 'Interactions disabled; incoming radiation preserved.'
    CASE ( iReason_InvalidInput )
      Reason = 'Invalid or out-of-range stage or workspace extent.'
    CASE ( iReason_EOSRecovery )
      Reason = 'The conserved fluid candidate could not be inverted by the existing EOS routine.'
    CASE ( iReason_OutOfDomain )
      Reason = 'Fluid state is outside the EOS or velocity domain.'
    CASE ( iReason_Dnu0Failed )
      Reason = 'Limited equilibrium evaluation failed.'
    CASE ( iReason_CoefficientsFailed )
      Reason = 'Physical coefficient evaluation failed.'
    CASE ( iReason_MuonMethod )
      Reason = 'The configured muon EmAb method is unsupported by this backend.'
    CASE ( iReason_IncomingRecovery )
      Reason = 'Incoming radiation recovery failed.'
    CASE ( iReason_InitialDecode )
      Reason = 'Initial conserved candidate decode failed.'
    CASE ( iReason_InitialResidual )
      Reason = 'Initial conserved residual evaluation failed.'
    CASE ( iReason_InitialAccept )
      Reason = 'Initial acceptance check failed.'
    CASE ( iReason_MapFailed )
      Reason = 'Conserved fixed-point map evaluation failed.'
    CASE ( iReason_RestrictFailed )
      Reason = 'Primary admissibility restriction failed.'
    CASE ( iReason_AndersonFailed )
      Reason = 'Constrained Anderson update failed.'
    CASE ( iReason_BudgetExhausted )
      Reason = 'Coupled Anderson update or coefficient evaluation budget exhausted.'
    CASE ( iReason_FinalDiagFailed )
      Reason = 'Final per-process collision source diagnostic evaluation failed.'
    CASE ( iReason_DecodeFailed )
      Reason = 'Candidate conserved state decode or radiation C2P recovery failed.'
    CASE ( iReason_ConservationFailed )
      Reason = 'Matter-radiation conservation check failed.'
    CASE ( iReason_SourceFailed )
      Reason = 'Collision source evaluation failed.'
    CASE ( iReason_ZeroAdvance )
      Reason = 'Primary admissibility restriction returned zero advance.'
    CASE ( iReason_LeptonInvert )
      Reason = 'Piecewise-affine lepton charge inversion failed.'
    CASE ( iReason_FlavorInvert )
      Reason = 'Coupled flavor charge inversion failed.'
    CASE ( iReason_NumberBlock )
      Reason = 'Frozen-coefficient number-moment correction failed.'
    CASE ( iReason_WorkspaceNotReady )
      Reason = 'Balanced solver storage is not initialized for the requested grid.'
    CASE DEFAULT
      Reason = 'Conserved coupled Anderson stage failed.'
    END SELECT
  END SUBROUTINE DescribeBalancedStatus


  PURE INTEGER FUNCTION CollisionProcessIndexOf( iProcess ) RESULT( iDiag )
    ! Map physical binary collision process ID (1..9) to diagnostic column iC_*
    ! without referencing a module PARAMETER array inside DECLARE TARGET code.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iProcess

    SELECT CASE ( iProcess )
    CASE ( iProc_NNS )
      iDiag = iC_NNS
    CASE ( iProc_NES )
      iDiag = iC_NES
    CASE ( iProc_Pair )
      iDiag = iC_Pair
    CASE ( iProc_NuPair )
      iDiag = iC_NuPair
    CASE ( iProc_Brem )
      iDiag = iC_Brem
    CASE ( iProc_NMS )
      iDiag = iC_NMS
    CASE ( iProc_LFE )
      iDiag = iC_LFE
    CASE ( iProc_LFC )
      iDiag = iC_LFC
    CASE ( iProc_IMD )
      iDiag = iC_IMD
    CASE DEFAULT
      iDiag = 0
    END SELECT
  END FUNCTION CollisionProcessIndexOf


  PURE INTEGER FUNCTION ScatProcessIDOf( iScattering ) RESULT( iProcess )
    ! Map scattering channel (1..3) to physical process ID iProc_{NNS,NES,NMS}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iScattering

    SELECT CASE ( iScattering )
    CASE ( iScat_NNS )
      iProcess = iProc_NNS
    CASE ( iScat_NES )
      iProcess = iProc_NES
    CASE ( iScat_NMS )
      iProcess = iProc_NMS
    CASE DEFAULT
      iProcess = 0
    END SELECT
  END FUNCTION ScatProcessIDOf


  PURE INTEGER FUNCTION PairProcessIDOf( iPairChannel ) RESULT( iProcess )
    ! Map pair-reaction channel (1..3) to physical process ID iProc_{Pair,NuPair,Brem}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iPairChannel

    SELECT CASE ( iPairChannel )
    CASE ( iPair_Pair )
      iProcess = iProc_Pair
    CASE ( iPair_NuPair )
      iProcess = iProc_NuPair
    CASE ( iPair_Brem )
      iProcess = iProc_Brem
    CASE DEFAULT
      iProcess = 0
    END SELECT
  END FUNCTION PairProcessIDOf


  PURE INTEGER FUNCTION FlavorProcessIDOf( iFlavor ) RESULT( iProcess )
    ! Map flavor-exchange channel (1..3) to physical process ID iProc_{LFE,LFC,IMD}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iFlavor

    SELECT CASE ( iFlavor )
    CASE ( iFlav_LFE )
      iProcess = iProc_LFE
    CASE ( iFlav_LFC )
      iProcess = iProc_LFC
    CASE ( iFlav_IMD )
      iProcess = iProc_IMD
    CASE DEFAULT
      iProcess = 0
    END SELECT
  END FUNCTION FlavorProcessIDOf


  SUBROUTINE CombineCollisionRates &
    ( nE_G, nSpecies, Enabled, &
      ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, &
      HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat )
    ! Pre-sum frozen scattering (NNS+NES+NMS), pair (Pair+NuPair+Brem), and
    ! cross-family scattering (LFE+LFC) rate matrices once per opacity evaluation
    ! so every fixed-point iteration sweeps combined matrices instead of per-process
    ! slices (exact by linearity of bilinear collision currents in Gain and Loss).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE_G, nSpecies
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: TotalScatGain(:,:,:), TotalScatLoss(:,:,:)
    REAL(DP), INTENT(inout) :: TotalPairGain(:,:,:), TotalPairLoss(:,:,:)
    REAL(DP), INTENT(inout) :: TotalFlavScatGain(:,:,:), TotalFlavScatLoss(:,:,:)
    LOGICAL,  INTENT(out)   :: HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat

    INTEGER :: nFamilies, iS, iFamily, iChiral, iE1, iE2, iScattering, iPairChannel
    LOGICAL :: FirstScat, FirstPair, HaveLFE, HaveLFC

    HasCombinedRates = .FALSE.
    HasAnyScat       = .FALSE.
    HasAnyPair       = .FALSE.
    HasAnyFlavScat   = .FALSE.
    nFamilies        = nSpecies / 2

    ! 1. Combined within-species scattering (upper triangle iE1 > iE2)
    FirstScat = .TRUE.
    DO iScattering = 1, nScatProcesses
      IF ( .NOT. Enabled(ScatProcessIDOf(iScattering)) ) CYCLE
      HasAnyScat = .TRUE.
      IF ( FirstScat ) THEN
        DO iS = 1, nSpecies
          DO iE2 = 1, nE_G - 1
            DO iE1 = iE2 + 1, nE_G
              TotalScatGain(iE1,iE2,iS) = ScatGain(iE1,iE2,iS,iScattering)
              TotalScatLoss(iE1,iE2,iS) = ScatLoss(iE1,iE2,iS,iScattering)
            END DO
          END DO
        END DO
        FirstScat = .FALSE.
      ELSE
        DO iS = 1, nSpecies
          DO iE2 = 1, nE_G - 1
            DO iE1 = iE2 + 1, nE_G
              TotalScatGain(iE1,iE2,iS) = TotalScatGain(iE1,iE2,iS) + ScatGain(iE1,iE2,iS,iScattering)
              TotalScatLoss(iE1,iE2,iS) = TotalScatLoss(iE1,iE2,iS) + ScatLoss(iE1,iE2,iS,iScattering)
            END DO
          END DO
        END DO
      END IF
    END DO

    ! 2. Combined within-family pair reactions
    FirstPair = .TRUE.
    DO iPairChannel = 1, nPairProcesses
      IF ( .NOT. Enabled(PairProcessIDOf(iPairChannel)) ) CYCLE
      HasAnyPair = .TRUE.
      IF ( FirstPair ) THEN
        DO iFamily = 1, nFamilies
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              TotalPairGain(iE1,iE2,iFamily) = PairGain(iE1,iE2,iFamily,iPairChannel)
              TotalPairLoss(iE1,iE2,iFamily) = PairLoss(iE1,iE2,iFamily,iPairChannel)
            END DO
          END DO
        END DO
        FirstPair = .FALSE.
      ELSE
        DO iFamily = 1, nFamilies
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              TotalPairGain(iE1,iE2,iFamily) = TotalPairGain(iE1,iE2,iFamily) + PairGain(iE1,iE2,iFamily,iPairChannel)
              TotalPairLoss(iE1,iE2,iFamily) = TotalPairLoss(iE1,iE2,iFamily) + PairLoss(iE1,iE2,iFamily,iPairChannel)
            END DO
          END DO
        END DO
      END IF
    END DO

    ! 3. Combined cross-family flavor scattering (LFE + LFC; IMD kept separate as pair channel)
    HaveLFE = ( nSpecies >= 4 ) .AND. Enabled(iProc_LFE)
    HaveLFC = ( nSpecies >= 4 ) .AND. Enabled(iProc_LFC)
    IF ( HaveLFE .OR. HaveLFC ) THEN
      HasAnyFlavScat = .TRUE.
      IF ( HaveLFE .AND. HaveLFC ) THEN
        DO iChiral = 1, 2
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              TotalFlavScatGain(iE1,iE2,iChiral) = &
                FlavorGain(iE1,iE2,iChiral,iFlav_LFE) + FlavorGain(iE1,iE2,iChiral,iFlav_LFC)
              TotalFlavScatLoss(iE1,iE2,iChiral) = &
                FlavorLoss(iE1,iE2,iChiral,iFlav_LFE) + FlavorLoss(iE1,iE2,iChiral,iFlav_LFC)
            END DO
          END DO
        END DO
      ELSE IF ( HaveLFE ) THEN
        DO iChiral = 1, 2
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              TotalFlavScatGain(iE1,iE2,iChiral) = FlavorGain(iE1,iE2,iChiral,iFlav_LFE)
              TotalFlavScatLoss(iE1,iE2,iChiral) = FlavorLoss(iE1,iE2,iChiral,iFlav_LFE)
            END DO
          END DO
        END DO
      ELSE
        DO iChiral = 1, 2
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              TotalFlavScatGain(iE1,iE2,iChiral) = FlavorGain(iE1,iE2,iChiral,iFlav_LFC)
              TotalFlavScatLoss(iE1,iE2,iChiral) = FlavorLoss(iE1,iE2,iChiral,iFlav_LFC)
            END DO
          END DO
        END DO
      END IF
    END IF

    HasCombinedRates = .TRUE.
  END SUBROUTINE CombineCollisionRates


  PURE SUBROUTINE BalanceReactionPair &
    ( IsPair, PreserveGain, StructuralZero, RawGain, RawLoss, &
      Dnu_0, Vacancies, Gain, Loss, Error )
    ! Design eq:processbalance: preserve one canonical microscopic rate and
    ! compute the opposite rate from Dnu_0/Vacancies without overflow.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)  :: IsPair, PreserveGain, StructuralZero(2)
    REAL(DP), INTENT(in)  :: RawGain, RawLoss, Dnu_0(2), Vacancies(2)
    REAL(DP), INTENT(out) :: Gain, Loss
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: RawCoeff, F1, F2, LargeF, SmallF, Num, Den, VacancyRatio, Prod, Val

    Gain  = Zero
    Loss  = Zero
    Error = 1
    IF ( MIN( RawGain, RawLoss, MINVAL( Dnu_0 ), MINVAL( Vacancies ) ) < Zero ) RETURN
    IF ( MAXVAL( Dnu_0 ) > One .OR. MAXVAL( Vacancies ) > One ) RETURN
    IF ( IsPair .AND. PreserveGain ) RETURN
    IF ( ANY( StructuralZero .AND. Dnu_0 /= Zero ) ) RETURN

    Error = 4
    IF ( ANY( Vacancies <= Zero ) ) RETURN
    Gain = RawGain
    Loss = RawLoss

    IF ( ( .NOT. IsPair ) .AND. ALL( Dnu_0 == Zero ) ) THEN
      Error = 0
      RETURN
    END IF
    IF ( ( .NOT. IsPair ) .AND. PreserveGain .AND. Dnu_0(1) == Zero ) THEN
      Gain  = Zero
      Error = 0
      RETURN
    END IF
    IF ( ANY( StructuralZero ) ) THEN
      IF ( IsPair .OR. ( StructuralZero(1) .AND. .NOT. StructuralZero(2) ) ) Gain = Zero
      IF ( ( .NOT. IsPair ) .AND. StructuralZero(2) .AND. .NOT. StructuralZero(1) ) Loss = Zero
      Error = 0
      RETURN
    END IF

    IF ( IsPair ) THEN
      RawCoeff = RawLoss
      IF ( Dnu_0(1) == Zero .OR. Dnu_0(2) == Zero .OR. RawCoeff == Zero ) THEN
        Gain  = Zero
        Error = 0
        RETURN
      END IF
      F1     = Dnu_0(1) / Vacancies(1)
      F2     = Dnu_0(2) / Vacancies(2)
      LargeF = MAX( F1, F2 )
      SmallF = MIN( F1, F2 )
      IF ( LargeF > One ) THEN
        IF ( RawCoeff > HUGE( One ) / LargeF ) THEN
          IF ( SmallF >= One ) RETURN
          Prod = RawCoeff * SmallF
          IF ( Prod > HUGE( One ) / LargeF ) RETURN
          Val = Prod * LargeF
        ELSE
          Prod = RawCoeff * LargeF
          IF ( SmallF > One ) THEN
            IF ( Prod > HUGE( One ) / SmallF ) RETURN
          END IF
          Val = Prod * SmallF
        END IF
      ELSE
        Val = ( RawCoeff * LargeF ) * SmallF
      END IF
      Gain  = Val
      Error = 0
      RETURN
    END IF

    IF ( PreserveGain ) THEN
      RawCoeff = RawGain
      Num      = Dnu_0(2)
      Den      = Dnu_0(1)
      VacancyRatio = Vacancies(1) / Vacancies(2)
    ELSE
      RawCoeff = RawLoss
      Num      = Dnu_0(1)
      Den      = Dnu_0(2)
      VacancyRatio = Vacancies(2) / Vacancies(1)
    END IF
    IF ( Den <= Zero ) RETURN
    IF ( Num == Zero .OR. RawCoeff == Zero ) THEN
      IF ( PreserveGain ) THEN
        Loss = Zero
      ELSE
        Gain = Zero
      END IF
      Error = 0
      RETURN
    END IF

    IF ( RawCoeff >= TINY( One ) / Num ) THEN
      Prod = RawCoeff * Num
      IF ( Prod > HUGE( One ) * Den ) RETURN
      Val = Prod / Den
    ELSE
      Val = ( MIN( RawCoeff, Num ) / Den ) * MAX( RawCoeff, Num )
    END IF
    IF ( VacancyRatio > One ) THEN
      IF ( Val > HUGE( One ) / VacancyRatio ) RETURN
    END IF
    Val = Val * VacancyRatio
    IF ( PreserveGain ) THEN
      Loss = Val
    ELSE
      Gain = Val
    END IF
    Error = 0
  END SUBROUTINE BalanceReactionPair


  PURE SUBROUTINE BalanceEmissionCoefficient( EmissionFactors, TargetValue, StructuralZero, Chi, Error )
    ! Canonical EmAb/EC normalization: Chi = PRODUCT(EmissionFactors) / TargetValue.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: EmissionFactors(:), TargetValue
    LOGICAL,  INTENT(in)  :: StructuralZero
    REAL(DP), INTENT(out) :: Chi
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Emissivity
    INTEGER  :: iFactor

    Chi   = Zero
    Error = 1
    IF ( SIZE( EmissionFactors ) < 1 ) RETURN
    IF ( .NOT. ALL( IsFiniteDP( EmissionFactors ) ) .OR. .NOT. IsFiniteDP( TargetValue ) ) RETURN
    IF ( ANY( EmissionFactors < Zero ) .OR. TargetValue < Zero .OR. TargetValue > One ) RETURN

    Error = 4
    IF ( StructuralZero ) THEN
      IF ( TargetValue /= Zero .OR. .NOT. ANY( EmissionFactors == Zero ) ) RETURN
      Error = 0
      RETURN
    END IF
    IF ( TargetValue == Zero ) RETURN

    Emissivity = One
    DO iFactor = 1, SIZE( EmissionFactors )
      Emissivity = Emissivity * EmissionFactors(iFactor)
    END DO
    Chi   = Emissivity / TargetValue
    Error = 0
  END SUBROUTINE BalanceEmissionCoefficient


  PURE LOGICAL FUNCTION InSterbenzInterval( DnuLoc, TargetVal )
    ! Exact Sterbenz factor-2 neighborhood around TargetVal where f - F0 is exact.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: DnuLoc, TargetVal
    InSterbenzInterval = ( DnuLoc > Zero ) .AND. ( TargetVal > Zero ) &
      .AND. ( DnuLoc >= Half * TargetVal ) .AND. ( TargetVal >= Half * DnuLoc )
  END FUNCTION InSterbenzInterval


  PURE REAL(DP) FUNCTION ComputeReactionCurrent &
    ( IsPair, UseDeparture, Gain, Loss, Dnu_0_A, Dnu_0_B, VacancyA, VacancyB, &
      DnuA, DnuB, ActualVacA, ActualVacB, DepartureA, DepartureB ) RESULT( CurrentValue )
    ! Scalar two-node collision current in ordinary REAL(DP) (zero temporary arrays):
    ! uses the exact-zero six-term departure polynomial inside Sterbenz's factor-2
    ! interval, and the cancellation-free physical population form outside it.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in) :: IsPair, UseDeparture
    REAL(DP), INTENT(in) :: Gain, Loss, Dnu_0_A, Dnu_0_B, VacancyA, VacancyB
    REAL(DP), INTENT(in) :: DnuA, DnuB, ActualVacA, ActualVacB, DepartureA, DepartureB

    IF ( UseDeparture ) THEN
      IF ( IsPair ) THEN
        CurrentValue = ( ( -( Gain * VacancyB * DepartureA ) - ( Loss * Dnu_0_B * DepartureA ) ) &
                       + ( -( Gain * VacancyA * DepartureB ) - ( Loss * Dnu_0_A * DepartureB ) ) ) &
                       + ( Gain * DepartureA * DepartureB - Loss * DepartureA * DepartureB )
      ELSE
        CurrentValue = ( ( Gain * VacancyA * DepartureB + Loss * Dnu_0_A * DepartureB ) &
                       + ( -( Gain * Dnu_0_B * DepartureA ) - ( Loss * VacancyB * DepartureA ) ) ) &
                       + ( -( Gain * DepartureA * DepartureB ) + Loss * DepartureA * DepartureB )
      END IF
    ELSE
      IF ( IsPair ) THEN
        CurrentValue = ( Gain * ActualVacA ) * ActualVacB + ( -Loss * DnuA ) * DnuB
      ELSE
        CurrentValue = ( Gain * DnuB ) * ActualVacA + ( -Loss * DnuA ) * ActualVacB
      END IF
    END IF
  END FUNCTION ComputeReactionCurrent


  PURE SUBROUTINE AccumulateFamilySource( Contribution, SourceSum, SourceCorrection )
    ! Neumaier compensated addition in ordinary REAL(DP) for family lepton sums.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: Contribution
    REAL(DP), INTENT(inout) :: SourceSum, SourceCorrection
    REAL(DP) :: Combined

    Combined = SourceSum + Contribution
    IF ( ABS( SourceSum ) >= ABS( Contribution ) ) THEN
      SourceCorrection = SourceCorrection + ( ( SourceSum - Combined ) + Contribution )
    ELSE
      SourceCorrection = SourceCorrection + ( ( Contribution - Combined ) + SourceSum )
    END IF
    SourceSum = Combined
  END SUBROUTINE AccumulateFamilySource


  PURE SUBROUTINE AccumulateEmissionFamilySource &
    ( iES, iFamily, Weight, Chi, TargetValue, DnuValue, Departure, &
      Dnu_0_Coefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for EmAb/EC.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iES, iFamily
    REAL(DP), INTENT(in)    :: Weight, Chi, TargetValue, DnuValue, Departure
    REAL(DP), INTENT(inout) :: Dnu_0_Coefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    IF ( InSterbenzInterval( DnuValue, TargetValue ) ) THEN
      CALL AccumulateFamilySource( ( -Weight * Chi ) * Departure, FamilySource(iFamily), SourceCorrections(iFamily) )
    ELSE
      CALL AccumulateFamilySource( Weight * Chi, Dnu_0_Coefficients(iFamily,iES), CoefficientCorrections(iFamily,iES) )
      CALL AccumulateFamilySource( ( -Weight * Chi ) * DnuValue, FamilySource(iFamily), SourceCorrections(iFamily) )
    END IF
  END SUBROUTINE AccumulateEmissionFamilySource


  PURE SUBROUTINE AccumulateIMDFamilySource &
    ( SecondNode, ChargeSign, Loss, Dnu_0_A, Dnu_0_B, VacancyA, VacancyB, &
      DnuA, DnuB, ActualVacA, ActualVacB, UseDepPair, CurrentValue, PreserveProduction, &
      Dnu_0_Coefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for IMD: factors Dnu_0_B into Dnu_0_Coefficients
    ! under standard normalization when outside Sterbenz's interval and in range.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: SecondNode
    REAL(DP), INTENT(in)    :: ChargeSign, Loss, Dnu_0_A, Dnu_0_B, VacancyA, VacancyB
    REAL(DP), INTENT(in)    :: DnuA, DnuB, ActualVacA, ActualVacB, CurrentValue
    LOGICAL,  INTENT(in)    :: UseDepPair, PreserveProduction
    REAL(DP), INTENT(inout) :: Dnu_0_Coefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    REAL(DP) :: ProdCoeff, AbsCurr
    LOGICAL  :: FactorProd

    FactorProd = .FALSE.
    IF ( ( .NOT. PreserveProduction ) .AND. ( .NOT. UseDepPair ) .AND. ( Loss > Zero ) &
         .AND. ( Dnu_0_A > Zero ) .AND. ( Dnu_0_B > Zero ) &
         .AND. ( VacancyA > Zero ) .AND. ( VacancyB > Zero ) ) THEN
      IF ( Loss >= TINY( Loss ) / Dnu_0_A ) THEN
        ProdCoeff = Loss * Dnu_0_A
        IF ( ProdCoeff <= HUGE( Loss ) * VacancyA ) THEN
          ProdCoeff = ProdCoeff / VacancyA
          IF ( ProdCoeff <= HUGE( Loss ) * VacancyB ) THEN
            ProdCoeff  = ( ( ProdCoeff / VacancyB ) * ActualVacA ) * ActualVacB
            FactorProd = .TRUE.
          END IF
        END IF
      END IF
    END IF

    IF ( FactorProd ) THEN
      AbsCurr = ( -Loss * DnuA ) * DnuB
      CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, Dnu_0_Coefficients(1,SecondNode), CoefficientCorrections(1,SecondNode) )
      CALL AccumulateFamilySource(  ChargeSign * AbsCurr,   FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, Dnu_0_Coefficients(2,SecondNode), CoefficientCorrections(2,SecondNode) )
      CALL AccumulateFamilySource( -ChargeSign * AbsCurr,   FamilySource(2), SourceCorrections(2) )
    ELSE
      CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource(2), SourceCorrections(2) )
    END IF
  END SUBROUTINE AccumulateIMDFamilySource


  PURE SUBROUTINE FinalizeFamilySource &
    ( Dnu_0, Dnu_0_Coefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Complete per-node Dnu_0_Coefficients sums before multiplying by Dnu_0(iES).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: Dnu_0(:), Dnu_0_Coefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)
    INTEGER :: iES, iFamily

    DO iES = 1, SIZE( Dnu_0 )
      DO iFamily = 1, 3
        CALL AccumulateFamilySource &
          ( Dnu_0(iES) * ( Dnu_0_Coefficients(iFamily,iES) + CoefficientCorrections(iFamily,iES) ), &
            FamilySource(iFamily), SourceCorrections(iFamily) )
      END DO
    END DO
    FamilySource      = FamilySource + SourceCorrections
    SourceCorrections = Zero
  END SUBROUTINE FinalizeFamilySource



  SUBROUTINE ComputeCollisionSources &
    ( nE_G, nSpecies, Enabled, NumberWeights, EnergyWeights, &
      Dnu_0, Vacancies, Departures, Flux, Occupations, ActualVacancies, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      NeedFamily, NeedDamping, NeedInventory, NeedNative, NeedMuonDestruction, NeedProcessDiag, &
      SourceNumber, SourceFlux, FamilySource, Production, Relaxation, AngularDamping, &
      SourceInventory, ConservedSource, MuonDestruction, SourceByProcess, SpectralSourceByProcess, Error )
    ! Assemble spectral number and orthonormal flux collision sources from plain
    ! structured rate arrays using stack scratch for nES <= nMaxEnergySpeciesNodes
    ! (zero per-call heap allocations, zero derived types, zero OPTIONAL arrays).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE_G, nSpecies
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(:), EnergyWeights(:)
    REAL(DP), INTENT(in)    :: Dnu_0(:), Vacancies(:), Departures(:)
    REAL(DP), INTENT(in)    :: Flux(:,:), Occupations(:), ActualVacancies(:)
    REAL(DP), INTENT(in)    :: Chi(:), Sigma(:)
    REAL(DP), INTENT(in)    :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: TotalScatGain(:,:,:), TotalScatLoss(:,:,:)
    REAL(DP), INTENT(in)    :: TotalPairGain(:,:,:), TotalPairLoss(:,:,:)
    REAL(DP), INTENT(in)    :: TotalFlavScatGain(:,:,:), TotalFlavScatLoss(:,:,:)
    REAL(DP), INTENT(in)    :: SigmaByProcess(:,:)
    LOGICAL,  INTENT(in)    :: PreserveIMDProduction, HasCombinedRates
    LOGICAL,  INTENT(in)    :: HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(in)    :: NeedFamily, NeedDamping, NeedInventory, NeedNative
    LOGICAL,  INTENT(in)    :: NeedMuonDestruction, NeedProcessDiag
    REAL(DP), INTENT(inout) :: SourceNumber(:), SourceFlux(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), ConservedSource(7)
    REAL(DP), INTENT(out)   :: Production(:), Relaxation(:), AngularDamping(:)
    REAL(DP), INTENT(out)   :: SourceInventory(7), MuonDestruction(2)
    REAL(DP), INTENT(out)   :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: TotalDampingS(nMaxEnergySpeciesNodes), InvWS(nMaxEnergySpeciesNodes), EnergyPerNodeS(nMaxEnergySpeciesNodes)
    REAL(DP) :: Dnu_0_CoefficientLocal(3,nMaxEnergySpeciesNodes), CorrectionCoefficientLocal(3,nMaxEnergySpeciesNodes)
    LOGICAL  :: InSterbenzS(nMaxEnergySpeciesNodes)
    INTEGER  :: nES

    SourceNumber = Zero
    SourceFlux   = Zero
    Error        = 1
    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES = nE_G * nSpecies
    IF ( nES > nMaxEnergySpeciesNodes ) RETURN

    CALL ComputeCollisionSources_Core &
      ( nE_G, nSpecies, nES, Enabled, NumberWeights, EnergyWeights, &
        Dnu_0, Vacancies, Departures, Flux, Occupations, ActualVacancies, &
        Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
        TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
        TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
        PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
        NeedFamily, NeedDamping, NeedInventory, NeedNative, NeedMuonDestruction, NeedProcessDiag, &
        TotalDampingS(1:nES), InvWS(1:nES), EnergyPerNodeS(1:nES), &
        Dnu_0_CoefficientLocal(:,1:nES), CorrectionCoefficientLocal(:,1:nES), InSterbenzS(1:nES), &
        SourceNumber, SourceFlux, FamilySource, Production, Relaxation, AngularDamping, &
        SourceInventory, ConservedSource, MuonDestruction, SourceByProcess, SpectralSourceByProcess, Error )
  END SUBROUTINE ComputeCollisionSources


  SUBROUTINE ComputeCollisionSources_Core &
    ( nE_G, nSpecies, nES, Enabled, NumberWeights, EnergyWeights, &
      Dnu_0, Vacancies, Departures, Flux, Occupations, ActualVacancies, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      NeedFamily, NeedDamping, NeedInventory, NeedNative, NeedMuonDestruction, NeedProcessDiag, &
      TotalDamping, InvW, EnergyPerNode, Dnu_0_Coefficients, CoefficientCorrections, InSterbenz, &
      SourceNumber, SourceFlux, FamilySource, Production, Relaxation, AngularDamping, &
      SourceInventory, ConservedSource, MuonDestruction, SourceByProcess, SpectralSourceByProcess, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
#if defined(_CRAYFTN)
    !DIR$ NOINLINE
#endif
    INTEGER,  INTENT(in)    :: nE_G, nSpecies, nES
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(:), EnergyWeights(:)
    REAL(DP), INTENT(in)    :: Dnu_0(:), Vacancies(:), Departures(:)
    REAL(DP), INTENT(in)    :: Flux(:,:), Occupations(:), ActualVacancies(:)
    REAL(DP), INTENT(in)    :: Chi(:), Sigma(:)
    REAL(DP), INTENT(in)    :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(in)    :: TotalScatGain(:,:,:), TotalScatLoss(:,:,:)
    REAL(DP), INTENT(in)    :: TotalPairGain(:,:,:), TotalPairLoss(:,:,:)
    REAL(DP), INTENT(in)    :: TotalFlavScatGain(:,:,:), TotalFlavScatLoss(:,:,:)
    REAL(DP), INTENT(in)    :: SigmaByProcess(:,:)
    LOGICAL,  INTENT(in)    :: PreserveIMDProduction, HasCombinedRates
    LOGICAL,  INTENT(in)    :: HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(in)    :: NeedFamily, NeedDamping, NeedInventory, NeedNative
    LOGICAL,  INTENT(in)    :: NeedMuonDestruction, NeedProcessDiag
    REAL(DP), INTENT(out)   :: TotalDamping(nES), InvW(nES), EnergyPerNode(nES)
    REAL(DP), INTENT(out)   :: Dnu_0_Coefficients(3,nES), CoefficientCorrections(3,nES)
    LOGICAL,  INTENT(out)   :: InSterbenz(nES)
    REAL(DP), INTENT(inout) :: SourceNumber(:), SourceFlux(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), ConservedSource(7)
    REAL(DP), INTENT(out)   :: Production(:), Relaxation(:), AngularDamping(:)
    REAL(DP), INTENT(out)   :: SourceInventory(7), MuonDestruction(2)
    REAL(DP), INTENT(out)   :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: FamilyCorrection(3), Gain, Loss, CurrentValue, IntegratedValue
    REAL(DP) :: ProdA, ProdB, DampA, DampB, DampValA, DampValB, InvWA, InvWB
    REAL(DP) :: EnergyFactor, ChargeSign, ProcessAngularOpacity, EpB
    REAL(DP) :: DnuA, DnuB, VacancyA, VacancyB, TB, VB, DepartureB
    REAL(DP) :: AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE
    INTEGER  :: nFamilies, iES, iE1, iE2, iS, iS1, iS2, iChiral, iOff1
    INTEGER  :: iScattering, iPairChannel, iFlavor, iProcess, iDiag, iES_1, iES_2, iFamily, iComponent
    LOGICAL  :: GroupFamilyValues, IsPair, StB, UseDep, FastPath, BadRate, AllSt1, AnySt1

    Error     = 1
    nFamilies = nSpecies / 2

    IF ( NeedFamily )          FamilySource    = Zero
    IF ( NeedInventory )       SourceInventory = Zero
    IF ( NeedNative )          ConservedSource    = Zero
    IF ( NeedMuonDestruction ) MuonDestruction = Zero
    IF ( NeedDamping ) THEN
      IF ( SIZE( Production ) /= nES .OR. SIZE( Relaxation ) /= nES &
           .OR. SIZE( AngularDamping ) /= nES ) RETURN
      Production     = Zero
      Relaxation     = Zero
      AngularDamping = Zero
    END IF
    IF ( NeedInventory .OR. NeedNative ) THEN
      IF ( .NOT. NeedFamily .OR. SIZE( EnergyWeights ) /= nES ) RETURN
      IF ( NeedInventory ) THEN
        IF ( ANY( EnergyWeights <= Zero ) ) RETURN
      END IF
    END IF
    IF ( NeedProcessDiag ) THEN
      IF ( SIZE( EnergyWeights ) /= nES ) RETURN
      IF ( SIZE( SpectralSourceByProcess, 1 ) /= 4 .OR. SIZE( SpectralSourceByProcess, 2 ) /= nES &
           .OR. SIZE( SpectralSourceByProcess, 3 ) /= nC ) RETURN
      SourceByProcess         = Zero
      SpectralSourceByProcess = Zero
    END IF

    IF ( SIZE( NumberWeights ) /= nES .OR. SIZE( SourceNumber ) /= nES &
         .OR. SIZE( SourceFlux, 1 ) /= 3 .OR. SIZE( SourceFlux, 2 ) /= nES ) RETURN
    IF ( ANY( NumberWeights <= Zero ) ) RETURN
    IF ( SIZE( Dnu_0 ) /= nES .OR. SIZE( Vacancies ) /= nES &
         .OR. SIZE( Departures ) /= nES .OR. SIZE( Flux, 1 ) /= 3 .OR. SIZE( Flux, 2 ) /= nES &
         .OR. SIZE( Occupations ) /= nES .OR. SIZE( ActualVacancies ) /= nES ) RETURN
    IF ( SIZE( Chi ) /= nES .OR. SIZE( Sigma ) /= nES ) RETURN
    IF ( ANY( Chi < Zero ) .OR. ANY( Sigma < Zero ) ) RETURN
    IF ( ANY( Enabled(iProc_LFE:iProc_IMD) ) .AND. nSpecies < 4 ) RETURN

    IF ( ANY( Dnu_0 < Zero ) .OR. ANY( Dnu_0 > One ) &
         .OR. ANY( Vacancies < Zero ) .OR. ANY( Vacancies > One ) ) RETURN
    IF ( NeedDamping .AND. ANY( Enabled ) ) THEN
      IF ( ANY( Occupations < Zero ) .OR. ANY( Occupations > One ) &
           .OR. ANY( ActualVacancies < Zero ) .OR. ANY( ActualVacancies > One ) ) RETURN
    END IF

    GroupFamilyValues = NeedFamily .AND. Enabled(iProc_IMD)
    IF ( GroupFamilyValues ) THEN
      Dnu_0_Coefficients     = Zero
      CoefficientCorrections = Zero
      FamilyCorrection       = Zero
    END IF

    DO iES = 1, nES
      TotalDamping(iES) = Chi(iES) + Sigma(iES)
      InvW(iES)         = One / NumberWeights(iES)
      InSterbenz(iES)   = InSterbenzInterval( Occupations(iES), Dnu_0(iES) )
    END DO
    IF ( NeedNative .OR. NeedInventory .OR. NeedProcessDiag ) THEN
      EnergyPerNode = EnergyWeights * InvW
    END IF

    ! 1. EmAb / EC number relaxation and initial damping
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nE_G
        iES = ( iS - 1 ) * nE_G + iE1
        IF ( NeedMuonDestruction .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
          MuonDestruction(1) = MuonDestruction(1) &
            + NumberWeights(iES) * ( Chi(iES) * Dnu_0(iES) ) * ActualVacancies(iES)
        END IF
        IF ( NeedDamping ) THEN
          Production(iES) = Chi(iES) * Dnu_0(iES)
          Relaxation(iES) = Chi(iES)
        END IF
        SourceNumber(iES) = -Chi(iES) * Departures(iES)

        IF ( NeedFamily ) THEN
          IntegratedValue = -ChargeSign * NumberWeights(iES) * Chi(iES) * Departures(iES)
          IF ( GroupFamilyValues ) THEN
            CALL AccumulateEmissionFamilySource &
              ( iES, iFamily, ChargeSign * NumberWeights(iES), Chi(iES), &
                Dnu_0(iES), Occupations(iES), Departures(iES), &
                Dnu_0_Coefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
          ELSE
            FamilySource(iFamily) = FamilySource(iFamily) + IntegratedValue
          END IF
          IF ( NeedInventory ) SourceInventory(iFamily) = SourceInventory(iFamily) + ABS( IntegratedValue )
        END IF

        IF ( NeedProcessDiag ) THEN
          SpectralSourceByProcess(1,iES,iC_EmAb) = SourceNumber(iES)
          IF ( NeedFamily ) SourceByProcess(iFamily,iC_EmAb) = SourceByProcess(iFamily,iC_EmAb) + IntegratedValue
          SourceByProcess(4,iC_EmAb) = SourceByProcess(4,iC_EmAb) &
            + EnergyWeights(iES) * SourceNumber(iES)
        END IF
        IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + EnergyWeights(iES) * SourceNumber(iES)
        IF ( NeedInventory ) THEN
          SourceInventory(4) = SourceInventory(4) &
            + EnergyWeights(iES) * Chi(iES) * ABS( Departures(iES) )
        END IF
      END DO
    END DO

    ! 2. Within-species scattering: NNS, NES, NMS (iE1 > iE2; zero lepton exchange)
    FastPath = NeedDamping .AND. NeedNative .AND. NeedInventory
    IF ( HasCombinedRates .AND. .NOT. NeedProcessDiag ) THEN
      IF ( HasAnyScat ) THEN
        BadRate = .FALSE.
        DO iS = 1, nSpecies
          DO iE2 = 1, nE_G - 1
            DO iE1 = iE2 + 1, nE_G
              IF ( TotalScatGain(iE1,iE2,iS) < Zero .OR. TotalScatLoss(iE1,iE2,iS) < Zero ) BadRate = .TRUE.
            END DO
          END DO
        END DO
        IF ( BadRate ) RETURN
        DO iS = 1, nSpecies
          iOff1  = ( iS - 1 ) * nE_G
          AllSt1 = ALL( InSterbenz(iOff1+1:iOff1+nE_G) )
          AnySt1 = ANY( InSterbenz(iOff1+1:iOff1+nE_G) )
          DO iE2 = 1, nE_G - 1
            iES_2       = iOff1 + iE2
            DnuB     = Occupations(iES_2)
            VacancyB     = ActualVacancies(iES_2)
            TB       = Dnu_0(iES_2)
            VB       = Vacancies(iES_2)
            DepartureB     = Departures(iES_2)
            StB      = InSterbenz(iES_2)
            InvWB    = InvW(iES_2)
            EpB      = EnergyPerNode(iES_2)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero
            AccNatE  = Zero
            AccInvE  = Zero

            IF ( FastPath .AND. ( .NOT. StB .OR. .NOT. AnySt1 ) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iES_1, Gain, Loss, DnuA, VacancyA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = iE2 + 1, nE_G
                iES_1               = iOff1 + iE1
                Gain             = TotalScatGain(iE1,iE2,iS)
                Loss             = TotalScatLoss(iE1,iE2,iS)
                DnuA             = Occupations(iES_1)
                VacancyA             = ActualVacancies(iES_1)
                InvWA            = InvW(iES_1)
                CurrentValue     = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
                SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          - CurrentValue
                ProdA            = Gain * DnuB
                ProdB            = Loss * DnuA
                DampA            = ProdA + Loss * VacancyB
                DampB            = Gain * VacancyA + ProdB
                DampValA         = DampA * InvWA
                TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
                Relaxation(iES_1)   = Relaxation(iES_1)   + DampValA
                Production(iES_1)   = Production(iES_1)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerNode(iES_1) - EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END DO
              ConservedSource(4)    = ConservedSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE IF ( FastPath .AND. AllSt1 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iES_1, Gain, Loss, DnuA, VacancyA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = iE2 + 1, nE_G
                iES_1               = iOff1 + iE1
                Gain             = TotalScatGain(iE1,iE2,iS)
                Loss             = TotalScatLoss(iE1,iE2,iS)
                DnuA             = Occupations(iES_1)
                VacancyA             = ActualVacancies(iES_1)
                InvWA            = InvW(iES_1)
                CurrentValue     = ( ( Gain * Vacancies(iES_1) * DepartureB + Loss * Dnu_0(iES_1) * DepartureB ) &
                                   + ( -( Gain * TB * Departures(iES_1) ) - ( Loss * VB * Departures(iES_1) ) ) ) &
                                   + ( -( Gain * Departures(iES_1) * DepartureB ) + Loss * Departures(iES_1) * DepartureB )
                SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          - CurrentValue
                ProdA            = Gain * DnuB
                ProdB            = Loss * DnuA
                DampA            = ProdA + Loss * VacancyB
                DampB            = Gain * VacancyA + ProdB
                DampValA         = DampA * InvWA
                TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
                Relaxation(iES_1)   = Relaxation(iES_1)   + DampValA
                Production(iES_1)   = Production(iES_1)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerNode(iES_1) - EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END DO
              ConservedSource(4)    = ConservedSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE
              DO iE1 = iE2 + 1, nE_G
                iES_1    = iOff1 + iE1
                Gain  = TotalScatGain(iE1,iE2,iS)
                Loss  = TotalScatLoss(iE1,iE2,iS)
                DnuA  = Occupations(iES_1)
                VacancyA  = ActualVacancies(iES_1)
                InvWA = InvW(iES_1)
                IF ( InSterbenz(iES_1) .AND. StB ) THEN
                  CurrentValue = ( ( Gain * Vacancies(iES_1) * DepartureB + Loss * Dnu_0(iES_1) * DepartureB ) &
                                 + ( -( Gain * TB * Departures(iES_1) ) - ( Loss * VB * Departures(iES_1) ) ) ) &
                                 + ( -( Gain * Departures(iES_1) * DepartureB ) + Loss * Departures(iES_1) * DepartureB )
                ELSE
                  CurrentValue = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
                END IF
                SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          - CurrentValue
                ProdA            = Gain * DnuB
                ProdB            = Loss * DnuA
                DampA            = ProdA + Loss * VacancyB
                DampB            = Gain * VacancyA + ProdB
                DampValA         = DampA * InvWA
                TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
                AccDampB         = AccDampB         + DampB
                IF ( NeedDamping ) THEN
                  Relaxation(iES_1) = Relaxation(iES_1) + DampValA
                  Production(iES_1) = Production(iES_1) + ProdA * InvWA
                  AccProdB       = AccProdB       + ProdB
                END IF
                IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + ( EnergyPerNode(iES_1) - EpB ) * CurrentValue
                IF ( NeedInventory ) THEN
                  SourceInventory(4) = SourceInventory(4) &
                    + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
                END IF
              END DO
            END IF

            SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
            TotalDamping(iES_2) = TotalDamping(iES_2) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iES_2) = Relaxation(iES_2) + AccDampB * InvWB
              Production(iES_2) = Production(iES_2) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iScattering = 1, nScatProcesses
        iProcess = ScatProcessIDOf(iScattering)
        IF ( .NOT. Enabled(iProcess) ) CYCLE
        iDiag = CollisionProcessIndexOf(iProcess)
        DO iS = 1, nSpecies
          DO iE2 = 1, nE_G - 1
            iES_2       = ( iS - 1 ) * nE_G + iE2
            DnuB     = Occupations(iES_2)
            VacancyB     = ActualVacancies(iES_2)
            TB       = Dnu_0(iES_2)
            VB       = Vacancies(iES_2)
            DepartureB     = Departures(iES_2)
            StB      = InSterbenz(iES_2)
            InvWB    = InvW(iES_2)
            EpB      = EnergyPerNode(iES_2)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = iE2 + 1, nE_G
              iES_1   = ( iS - 1 ) * nE_G + iE1
              Gain = ScatGain(iE1,iE2,iS,iScattering)
              Loss = ScatLoss(iE1,iE2,iS,iScattering)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              DnuA   = Occupations(iES_1)
              VacancyA   = ActualVacancies(iES_1)
              InvWA  = InvW(iES_1)
              UseDep = InSterbenz(iES_1) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( .FALSE., UseDep, Gain, Loss, Dnu_0(iES_1), TB, Vacancies(iES_1), VB, &
                  DnuA, DnuB, VacancyA, VacancyB, Departures(iES_1), DepartureB )

              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          - CurrentValue

              ProdA    = Gain * DnuB
              ProdB    = Loss * DnuA
              DampA    = ProdA + Loss * VacancyB
              DampB    = Gain * VacancyA + ProdB
              DampValA = DampA * InvWA

              TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iES_1) = Relaxation(iES_1) + DampValA
                Production(iES_1) = Production(iES_1) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + ( EnergyPerNode(iES_1) - EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( .FALSE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, InvWA, InvWB, &
                    EnergyPerNode(iES_1) - EpB, DampValA, DampValB, EnergyWeights, Flux, &
                    SourceByProcess, SpectralSourceByProcess )
              END IF
            END DO

            SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
            TotalDamping(iES_2) = TotalDamping(iES_2) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iES_2) = Relaxation(iES_2) + AccDampB * InvWB
              Production(iES_2) = Production(iES_2) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END DO
    END IF

    ! 3. Within-family pair processes: Pair, NuPair, Brem (zero lepton exchange)
    IF ( HasCombinedRates .AND. .NOT. NeedProcessDiag ) THEN
      IF ( HasAnyPair ) THEN
        BadRate = .FALSE.
        DO iFamily = 1, nFamilies
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( TotalPairGain(iE1,iE2,iFamily) < Zero .OR. TotalPairLoss(iE1,iE2,iFamily) < Zero ) BadRate = .TRUE.
            END DO
          END DO
        END DO
        IF ( BadRate ) RETURN
        DO iFamily = 1, nFamilies
          iS1    = 2 * iFamily - 1
          iS2    = 2 * iFamily
          iOff1  = ( iS1 - 1 ) * nE_G
          AllSt1 = ALL( InSterbenz(iOff1+1:iOff1+nE_G) )
          AnySt1 = ANY( InSterbenz(iOff1+1:iOff1+nE_G) )
          DO iE2 = 1, nE_G
            iES_2       = ( iS2 - 1 ) * nE_G + iE2
            DnuB     = Occupations(iES_2)
            VacancyB     = ActualVacancies(iES_2)
            TB       = Dnu_0(iES_2)
            VB       = Vacancies(iES_2)
            DepartureB     = Departures(iES_2)
            StB      = InSterbenz(iES_2)
            InvWB    = InvW(iES_2)
            EpB      = EnergyPerNode(iES_2)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero
            AccNatE  = Zero
            AccInvE  = Zero

            IF ( FastPath .AND. ( .NOT. StB .OR. .NOT. AnySt1 ) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iES_1, Gain, Loss, DnuA, VacancyA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = 1, nE_G
                iES_1               = iOff1 + iE1
                Gain             = TotalPairGain(iE1,iE2,iFamily)
                Loss             = TotalPairLoss(iE1,iE2,iFamily)
                DnuA             = Occupations(iES_1)
                VacancyA             = ActualVacancies(iES_1)
                InvWA            = InvW(iES_1)
                CurrentValue     = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
                SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          + CurrentValue
                ProdA            = Gain * VacancyB
                ProdB            = Gain * VacancyA
                DampA            = ProdA + Loss * DnuB
                DampB            = ProdB + Loss * DnuA
                DampValA         = DampA * InvWA
                TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
                Relaxation(iES_1)   = Relaxation(iES_1)   + DampValA
                Production(iES_1)   = Production(iES_1)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerNode(iES_1) + EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END DO
              ConservedSource(4)    = ConservedSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE IF ( FastPath .AND. AllSt1 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iES_1, Gain, Loss, DnuA, VacancyA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = 1, nE_G
                iES_1               = iOff1 + iE1
                Gain             = TotalPairGain(iE1,iE2,iFamily)
                Loss             = TotalPairLoss(iE1,iE2,iFamily)
                DnuA             = Occupations(iES_1)
                VacancyA             = ActualVacancies(iES_1)
                InvWA            = InvW(iES_1)
                CurrentValue     = ( ( -( Gain * VB * Departures(iES_1) ) - ( Loss * TB * Departures(iES_1) ) ) &
                                   + ( -( Gain * Vacancies(iES_1) * DepartureB ) - ( Loss * Dnu_0(iES_1) * DepartureB ) ) ) &
                                   + ( Gain * Departures(iES_1) * DepartureB - Loss * Departures(iES_1) * DepartureB )
                SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          + CurrentValue
                ProdA            = Gain * VacancyB
                ProdB            = Gain * VacancyA
                DampA            = ProdA + Loss * DnuB
                DampB            = ProdB + Loss * DnuA
                DampValA         = DampA * InvWA
                TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
                Relaxation(iES_1)   = Relaxation(iES_1)   + DampValA
                Production(iES_1)   = Production(iES_1)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerNode(iES_1) + EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END DO
              ConservedSource(4)    = ConservedSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE
              DO iE1 = 1, nE_G
                iES_1    = iOff1 + iE1
                Gain  = TotalPairGain(iE1,iE2,iFamily)
                Loss  = TotalPairLoss(iE1,iE2,iFamily)
                DnuA  = Occupations(iES_1)
                VacancyA  = ActualVacancies(iES_1)
                InvWA = InvW(iES_1)
                IF ( InSterbenz(iES_1) .AND. StB ) THEN
                  CurrentValue = ( ( -( Gain * VB * Departures(iES_1) ) - ( Loss * TB * Departures(iES_1) ) ) &
                                 + ( -( Gain * Vacancies(iES_1) * DepartureB ) - ( Loss * Dnu_0(iES_1) * DepartureB ) ) ) &
                                 + ( Gain * Departures(iES_1) * DepartureB - Loss * Departures(iES_1) * DepartureB )
                ELSE
                  CurrentValue = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
                END IF
                SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          + CurrentValue
                ProdA            = Gain * VacancyB
                ProdB            = Gain * VacancyA
                DampA            = ProdA + Loss * DnuB
                DampB            = ProdB + Loss * DnuA
                DampValA         = DampA * InvWA
                TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
                AccDampB         = AccDampB         + DampB
                IF ( NeedDamping ) THEN
                  Relaxation(iES_1) = Relaxation(iES_1) + DampValA
                  Production(iES_1) = Production(iES_1) + ProdA * InvWA
                  AccProdB       = AccProdB       + ProdB
                END IF
                IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + ( EnergyPerNode(iES_1) + EpB ) * CurrentValue
                IF ( NeedInventory ) THEN
                  SourceInventory(4) = SourceInventory(4) &
                    + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
                END IF
              END DO
            END IF

            SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
            TotalDamping(iES_2) = TotalDamping(iES_2) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iES_2) = Relaxation(iES_2) + AccDampB * InvWB
              Production(iES_2) = Production(iES_2) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iPairChannel = 1, nPairProcesses
        iProcess = PairProcessIDOf(iPairChannel)
        IF ( .NOT. Enabled(iProcess) ) CYCLE
        iDiag = CollisionProcessIndexOf(iProcess)
        DO iFamily = 1, nFamilies
          iS1 = 2 * iFamily - 1
          iS2 = 2 * iFamily
          DO iE2 = 1, nE_G
            iES_2       = ( iS2 - 1 ) * nE_G + iE2
            DnuB     = Occupations(iES_2)
            VacancyB     = ActualVacancies(iES_2)
            TB       = Dnu_0(iES_2)
            VB       = Vacancies(iES_2)
            DepartureB     = Departures(iES_2)
            StB      = InSterbenz(iES_2)
            InvWB    = InvW(iES_2)
            EpB      = EnergyPerNode(iES_2)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iES_1   = ( iS1 - 1 ) * nE_G + iE1
              Gain = PairGain(iE1,iE2,iFamily,iPairChannel)
              Loss = PairLoss(iE1,iE2,iFamily,iPairChannel)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              DnuA   = Occupations(iES_1)
              VacancyA   = ActualVacancies(iES_1)
              InvWA  = InvW(iES_1)
              UseDep = InSterbenz(iES_1) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( .TRUE., UseDep, Gain, Loss, Dnu_0(iES_1), TB, Vacancies(iES_1), VB, &
                  DnuA, DnuB, VacancyA, VacancyB, Departures(iES_1), DepartureB )

              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          + CurrentValue

              ProdA    = Gain * VacancyB
              ProdB    = Gain * VacancyA
              DampA    = ProdA + Loss * DnuB
              DampB    = ProdB + Loss * DnuA
              DampValA = DampA * InvWA

              TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iES_1) = Relaxation(iES_1) + DampValA
                Production(iES_1) = Production(iES_1) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + ( EnergyPerNode(iES_1) + EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( .TRUE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, InvWA, InvWB, &
                    EnergyPerNode(iES_1) + EpB, DampValA, DampValB, EnergyWeights, Flux, &
                    SourceByProcess, SpectralSourceByProcess )
              END IF
            END DO

            SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
            TotalDamping(iES_2) = TotalDamping(iES_2) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iES_2) = Relaxation(iES_2) + AccDampB * InvWB
              Production(iES_2) = Production(iES_2) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END DO
    END IF

    ! 4. Cross-family electron-muon flavor processes: LFE, LFC, IMD
    IF ( HasCombinedRates .AND. .NOT. NeedProcessDiag ) THEN
      IF ( NeedMuonDestruction ) THEN
        IF ( Enabled(iProc_LFE) ) THEN
          DO iChiral = 1, 2
            iS1   = iChiral
            iS2   = iChiral + 2
            iOff1 = ( iS1 - 1 ) * nE_G
            DO iE2 = 1, nE_G
              VacancyB     = ActualVacancies(( iS2 - 1 ) * nE_G + iE2)
              AccProdB = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iES_1) REDUCTION(+:AccProdB)
#endif
              DO iE1 = 1, nE_G
                iES_1       = iOff1 + iE1
                AccProdB = AccProdB + ( FlavorLoss(iE1,iE2,iChiral,iFlav_LFE) * Occupations(iES_1) ) * VacancyB
              END DO
              MuonDestruction(2) = MuonDestruction(2) + AccProdB
            END DO
          END DO
        END IF
        IF ( Enabled(iProc_LFC) ) THEN
          DO iChiral = 1, 2
            iS1   = iChiral
            iS2   = iChiral + 2
            iOff1 = ( iS1 - 1 ) * nE_G
            DO iE2 = 1, nE_G
              DnuB     = Occupations(( iS2 - 1 ) * nE_G + iE2)
              AccProdB = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iES_1) REDUCTION(+:AccProdB)
#endif
              DO iE1 = 1, nE_G
                iES_1       = iOff1 + iE1
                AccProdB = AccProdB + ( FlavorGain(iE1,iE2,iChiral,iFlav_LFC) * DnuB ) * ActualVacancies(iES_1)
              END DO
              MuonDestruction(2) = MuonDestruction(2) + AccProdB
            END DO
          END DO
        END IF
      END IF
      IF ( HasAnyFlavScat ) THEN
        BadRate = .FALSE.
        DO iChiral = 1, 2
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( TotalFlavScatGain(iE1,iE2,iChiral) < Zero .OR. TotalFlavScatLoss(iE1,iE2,iChiral) < Zero ) BadRate = .TRUE.
            END DO
          END DO
        END DO
        IF ( BadRate ) RETURN
        DO iChiral = 1, 2
          iS1        = iChiral
          iS2        = iChiral + 2
          ChargeSign = REAL( 3 - 2 * iChiral, DP )
          iOff1      = ( iS1 - 1 ) * nE_G
          DO iE2 = 1, nE_G
            iES_2       = ( iS2 - 1 ) * nE_G + iE2
            DnuB     = Occupations(iES_2)
            VacancyB     = ActualVacancies(iES_2)
            TB       = Dnu_0(iES_2)
            VB       = Vacancies(iES_2)
            DepartureB     = Departures(iES_2)
            StB      = InSterbenz(iES_2)
            InvWB    = InvW(iES_2)
            EpB      = EnergyPerNode(iES_2)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iES_1    = iOff1 + iE1
              Gain  = TotalFlavScatGain(iE1,iE2,iChiral)
              Loss  = TotalFlavScatLoss(iE1,iE2,iChiral)
              DnuA  = Occupations(iES_1)
              VacancyA  = ActualVacancies(iES_1)
              InvWA = InvW(iES_1)
              IF ( InSterbenz(iES_1) .AND. StB ) THEN
                CurrentValue = ( ( Gain * Vacancies(iES_1) * DepartureB + Loss * Dnu_0(iES_1) * DepartureB ) &
                               + ( -( Gain * TB * Departures(iES_1) ) - ( Loss * VB * Departures(iES_1) ) ) ) &
                               + ( -( Gain * Departures(iES_1) * DepartureB ) + Loss * Departures(iES_1) * DepartureB )
              ELSE
                CurrentValue = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
              END IF

              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          - CurrentValue
              ProdA            = Gain * DnuB
              ProdB            = Loss * DnuA
              DampA            = ProdA + Loss * VacancyB
              DampB            = Gain * VacancyA + ProdB

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource(1), FamilyCorrection(1) )
                  CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource(2), FamilyCorrection(2) )
                ELSE
                  FamilySource(1) = FamilySource(1) + ChargeSign * CurrentValue
                  FamilySource(2) = FamilySource(2) - ChargeSign * CurrentValue
                END IF
                IF ( NeedInventory ) THEN
                  SourceInventory(1) = SourceInventory(1) + ABS( CurrentValue )
                  SourceInventory(2) = SourceInventory(2) + ABS( CurrentValue )
                END IF
              END IF

              DampValA         = DampA * InvWA
              TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iES_1) = Relaxation(iES_1) + DampValA
                Production(iES_1) = Production(iES_1) + ProdA * InvWA
                AccProdB       = AccProdB       + ProdB
              END IF
              IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + ( EnergyPerNode(iES_1) - EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
            TotalDamping(iES_2) = TotalDamping(iES_2) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iES_2) = Relaxation(iES_2) + AccDampB * InvWB
              Production(iES_2) = Production(iES_2) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF

      IF ( Enabled(iProc_IMD) ) THEN
        BadRate = .FALSE.
        DO iChiral = 1, 2
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD) < Zero .OR. FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) < Zero ) BadRate = .TRUE.
            END DO
          END DO
        END DO
        IF ( BadRate ) RETURN
        DO iChiral = 1, 2
          iS1        = iChiral
          iS2        = 5 - iChiral
          ChargeSign = REAL( 3 - 2 * iChiral, DP )
          iOff1      = ( iS1 - 1 ) * nE_G
          DO iE2 = 1, nE_G
            iES_2       = ( iS2 - 1 ) * nE_G + iE2
            DnuB     = Occupations(iES_2)
            VacancyB     = ActualVacancies(iES_2)
            TB       = Dnu_0(iES_2)
            VB       = Vacancies(iES_2)
            DepartureB     = Departures(iES_2)
            StB      = InSterbenz(iES_2)
            InvWB    = InvW(iES_2)
            EpB      = EnergyPerNode(iES_2)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iES_1     = iOff1 + iE1
              Gain   = FlavorGain(iE1,iE2,iChiral,iFlav_IMD)
              Loss   = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD)
              DnuA   = Occupations(iES_1)
              VacancyA   = ActualVacancies(iES_1)
              InvWA  = InvW(iES_1)
              UseDep = InSterbenz(iES_1) .AND. StB
              IF ( UseDep ) THEN
                CurrentValue = ( ( -( Gain * VB * Departures(iES_1) ) - ( Loss * TB * Departures(iES_1) ) ) &
                               + ( -( Gain * Vacancies(iES_1) * DepartureB ) - ( Loss * Dnu_0(iES_1) * DepartureB ) ) ) &
                               + ( Gain * Departures(iES_1) * DepartureB - Loss * Departures(iES_1) * DepartureB )
              ELSE
                CurrentValue = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
              END IF

              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          + CurrentValue
              ProdA            = Gain * VacancyB
              ProdB            = Gain * VacancyA
              DampA            = ProdA + Loss * DnuB
              DampB            = ProdB + Loss * DnuA
              IF ( NeedMuonDestruction ) MuonDestruction(2) = MuonDestruction(2) + ProdA * VacancyA

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  CALL AccumulateIMDFamilySource &
                    ( iES_2, ChargeSign, Loss, Dnu_0(iES_1), TB, Vacancies(iES_1), VB, &
                      DnuA, DnuB, VacancyA, VacancyB, UseDep, CurrentValue, PreserveIMDProduction, &
                      Dnu_0_Coefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
                ELSE
                  FamilySource(1) = FamilySource(1) + ChargeSign * CurrentValue
                  FamilySource(2) = FamilySource(2) - ChargeSign * CurrentValue
                END IF
                IF ( NeedInventory ) THEN
                  SourceInventory(1) = SourceInventory(1) + ABS( CurrentValue )
                  SourceInventory(2) = SourceInventory(2) + ABS( CurrentValue )
                END IF
              END IF

              DampValA         = DampA * InvWA
              TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iES_1) = Relaxation(iES_1) + DampValA
                Production(iES_1) = Production(iES_1) + ProdA * InvWA
                AccProdB       = AccProdB       + ProdB
              END IF
              IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + ( EnergyPerNode(iES_1) + EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
            TotalDamping(iES_2) = TotalDamping(iES_2) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iES_2) = Relaxation(iES_2) + AccDampB * InvWB
              Production(iES_2) = Production(iES_2) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iFlavor = 1, nFlavProcesses
        iProcess = FlavorProcessIDOf(iFlavor)
        IF ( .NOT. Enabled(iProcess) ) CYCLE
        iDiag  = CollisionProcessIndexOf(iProcess)
        IsPair = ( iFlavor == iFlav_IMD )
        DO iChiral = 1, 2
          iS1        = iChiral
          iS2        = MERGE( 5 - iChiral, iChiral + 2, IsPair )
          ChargeSign = REAL( 3 - 2 * iChiral, DP )
          DO iE2 = 1, nE_G
            iES_2       = ( iS2 - 1 ) * nE_G + iE2
            DnuB     = Occupations(iES_2)
            VacancyB     = ActualVacancies(iES_2)
            TB       = Dnu_0(iES_2)
            VB       = Vacancies(iES_2)
            DepartureB     = Departures(iES_2)
            StB      = InSterbenz(iES_2)
            InvWB    = InvW(iES_2)
            EpB      = EnergyPerNode(iES_2)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iES_1   = ( iS1 - 1 ) * nE_G + iE1
              Gain = FlavorGain(iE1,iE2,iChiral,iFlavor)
              Loss = FlavorLoss(iE1,iE2,iChiral,iFlavor)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              DnuA   = Occupations(iES_1)
              VacancyA   = ActualVacancies(iES_1)
              InvWA  = InvW(iES_1)
              UseDep = InSterbenz(iES_1) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( IsPair, UseDep, Gain, Loss, Dnu_0(iES_1), TB, Vacancies(iES_1), VB, &
                  DnuA, DnuB, VacancyA, VacancyB, Departures(iES_1), DepartureB )

              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              IF ( IsPair ) THEN
                AccSrcB      = AccSrcB + CurrentValue
                ProdA        = Gain * VacancyB
                ProdB        = Gain * VacancyA
                DampA        = ProdA + Loss * DnuB
                DampB        = ProdB + Loss * DnuA
                EnergyFactor = EnergyPerNode(iES_1) + EpB
              ELSE
                AccSrcB      = AccSrcB - CurrentValue
                ProdA        = Gain * DnuB
                ProdB        = Loss * DnuA
                DampA        = ProdA + Loss * VacancyB
                DampB        = Gain * VacancyA + ProdB
                EnergyFactor = EnergyPerNode(iES_1) - EpB
              END IF

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  IF ( IsPair ) THEN
                    CALL AccumulateIMDFamilySource &
                      ( iES_2, ChargeSign, Loss, Dnu_0(iES_1), TB, Vacancies(iES_1), VB, &
                        DnuA, DnuB, VacancyA, VacancyB, UseDep, CurrentValue, PreserveIMDProduction, &
                        Dnu_0_Coefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
                  ELSE
                    CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource(1), FamilyCorrection(1) )
                    CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource(2), FamilyCorrection(2) )
                  END IF
                ELSE
                  FamilySource(1) = FamilySource(1) + ChargeSign * CurrentValue
                  FamilySource(2) = FamilySource(2) - ChargeSign * CurrentValue
                END IF
                IF ( NeedInventory ) THEN
                  SourceInventory(1) = SourceInventory(1) + ABS( CurrentValue )
                  SourceInventory(2) = SourceInventory(2) + ABS( CurrentValue )
                END IF
              END IF

              IF ( NeedMuonDestruction ) THEN
                IF ( iFlavor == iFlav_LFE ) THEN
                  MuonDestruction(2) = MuonDestruction(2) + ProdB * VacancyB
                ELSE
                  MuonDestruction(2) = MuonDestruction(2) + ProdA * VacancyA
                END IF
              END IF

              DampValA         = DampA * InvWA
              TotalDamping(iES_1) = TotalDamping(iES_1) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iES_1) = Relaxation(iES_1) + DampValA
                Production(iES_1) = Production(iES_1) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) ConservedSource(4) = ConservedSource(4) + EnergyFactor * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerNode(iES_1) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( IsPair, .TRUE., iDiag, iES_1, iES_2, ChargeSign, CurrentValue, InvWA, InvWB, &
                    EnergyFactor, DampValA, DampValB, EnergyWeights, Flux, &
                    SourceByProcess, SpectralSourceByProcess )
              END IF
            END DO

            SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
            TotalDamping(iES_2) = TotalDamping(iES_2) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iES_2) = Relaxation(iES_2) + AccDampB * InvWB
              Production(iES_2) = Production(iES_2) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END DO
    END IF

    ! 5. Zeroth-angular-kernel flux damping and final family contraction
    IF ( NeedDamping ) AngularDamping = TotalDamping
    DO iES = 1, nES
      SourceFlux(:,iES) = -TotalDamping(iES) * Flux(:,iES)
      IF ( NeedProcessDiag ) THEN
        DO iDiag = 1, nC
          ProcessAngularOpacity = SigmaByProcess(iES,iDiag)
          IF ( iDiag == iC_EmAb ) ProcessAngularOpacity = ProcessAngularOpacity + Chi(iES)
          SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
            - EnergyWeights(iES) * ProcessAngularOpacity * Flux(:,iES)
          SpectralSourceByProcess(2:4,iES,iDiag) = &
            SpectralSourceByProcess(2:4,iES,iDiag) - ProcessAngularOpacity * Flux(:,iES)
        END DO
      END IF
      DO iComponent = 1, 3
        IF ( NeedNative ) THEN
          ConservedSource(4+iComponent) = ConservedSource(4+iComponent) &
            + EnergyWeights(iES) * SourceFlux(iComponent,iES)
        END IF
        IF ( NeedInventory ) THEN
          SourceInventory(4+iComponent) = SourceInventory(4+iComponent) &
            + EnergyWeights(iES) * TotalDamping(iES) * ABS( Flux(iComponent,iES) )
        END IF
      END DO
    END DO

    IF ( GroupFamilyValues ) THEN
      CALL FinalizeFamilySource &
        ( Dnu_0, Dnu_0_Coefficients, CoefficientCorrections, &
          FamilySource, FamilyCorrection )
    END IF
    IF ( NeedNative ) ConservedSource(1:3) = FamilySource
    Error = 0
  END SUBROUTINE ComputeCollisionSources_Core


  PURE SUBROUTINE RecordPairDiagnostics &
    ( IsPair, IsFlavor, iDiag, iES_1, iES_2, ChargeSign, CurrentValue, InvWA, InvWB, &
      EnergyFactor, DampValA, DampValB, EnergyWeights, Flux, &
      SourceByProcess, SpectralSourceByProcess )
    ! Shared per-process diagnostic accumulation (only executed on accepted stage).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)    :: IsPair, IsFlavor
    INTEGER,  INTENT(in)    :: iDiag, iES_1, iES_2
    REAL(DP), INTENT(in)    :: ChargeSign, CurrentValue, InvWA, InvWB, EnergyFactor
    REAL(DP), INTENT(in)    :: DampValA, DampValB, EnergyWeights(:), Flux(:,:)
    REAL(DP), INTENT(inout) :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)

    SpectralSourceByProcess(1,iES_1,iDiag) = SpectralSourceByProcess(1,iES_1,iDiag) + CurrentValue * InvWA
    IF ( IsPair ) THEN
      SpectralSourceByProcess(1,iES_2,iDiag) = SpectralSourceByProcess(1,iES_2,iDiag) + CurrentValue * InvWB
    ELSE
      SpectralSourceByProcess(1,iES_2,iDiag) = SpectralSourceByProcess(1,iES_2,iDiag) - CurrentValue * InvWB
    END IF
    IF ( IsFlavor ) THEN
      SourceByProcess(1,iDiag) = SourceByProcess(1,iDiag) + ChargeSign * CurrentValue
      SourceByProcess(2,iDiag) = SourceByProcess(2,iDiag) - ChargeSign * CurrentValue
    END IF
    SourceByProcess(4,iDiag)   = SourceByProcess(4,iDiag) + EnergyFactor * CurrentValue
    SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
      - EnergyWeights(iES_1) * DampValA * Flux(:,iES_1) - EnergyWeights(iES_2) * DampValB * Flux(:,iES_2)
    SpectralSourceByProcess(2:4,iES_1,iDiag) = SpectralSourceByProcess(2:4,iES_1,iDiag) - DampValA * Flux(:,iES_1)
    SpectralSourceByProcess(2:4,iES_2,iDiag) = SpectralSourceByProcess(2:4,iES_2,iDiag) - DampValB * Flux(:,iES_2)
  END SUBROUTINE RecordPairDiagnostics


  SUBROUTINE ComputeMovingIncrement &
    ( DnuOld, InuOld_Ortho, BetaOld, dDnu, dInu_Ortho, dBeta, &
      ConservedIncrement, ExchangeIncrement, FrameRemainder, Error, Dnu_Option, Inu_Ortho_Option )
    ! Exact finite O(v) frame-moment increments in orthonormal coordinates (c = 1).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: DnuOld, InuOld_Ortho(3), BetaOld(3), dDnu, dInu_Ortho(3), dBeta(3)
    REAL(DP), INTENT(out) :: ConservedIncrement(4), ExchangeIncrement(4), FrameRemainder(4)
    INTEGER,  INTENT(out) :: Error
    REAL(DP), INTENT(in), OPTIONAL :: Dnu_Option, Inu_Ortho_Option(3)

    REAL(DP) :: OldP(3,3), PressureInc(3,3), Beta(3), AlphaVal, KappaVal(3)

    ConservedIncrement   = Zero
    ExchangeIncrement = Zero
    FrameRemainder    = Zero
    CALL ComputeMinerboPressure_Scalar( DnuOld, InuOld_Ortho, OldP, Error )
    IF ( Error /= 0 ) RETURN
    CALL ComputeMinerboPressureIncrement_Real( DnuOld, InuOld_Ortho, dDnu, dInu_Ortho, PressureInc, Error, &
                                               DnuNew_Option=Dnu_Option, InuNew_Ortho_Option=Inu_Ortho_Option )
    IF ( Error /= 0 ) RETURN

    Beta                   = BetaOld + dBeta
    AlphaVal               = DOT_PRODUCT( Beta, dInu_Ortho ) + DOT_PRODUCT( dBeta, InuOld_Ortho )
    KappaVal               = MATMUL( PressureInc, Beta ) + MATMUL( OldP, dBeta )
    ConservedIncrement(1)     = dDnu + AlphaVal
    ConservedIncrement(2:4)   = dInu_Ortho + KappaVal
    ExchangeIncrement(1)   = dDnu + Two * AlphaVal
    ExchangeIncrement(2:4) = ConservedIncrement(2:4) + Beta * dDnu + dBeta * DnuOld
    FrameRemainder(1)      = DOT_PRODUCT( dBeta, InuOld_Ortho ) - DOT_PRODUCT( Beta, KappaVal )
    FrameRemainder(2:4)    = dBeta * DnuOld - Beta * AlphaVal
    Error = 0
  END SUBROUTINE ComputeMovingIncrement


  SUBROUTINE ComputeMovingMoments( Dnu, Inu_Ortho, Beta, ConservedMoments, ExchangeMoments, Error )
    ! First-order moving-frame native and exchange moments in orthonormal coordinates (c = 1).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Dnu, Inu_Ortho(3), Beta(3)
    REAL(DP), INTENT(out) :: ConservedMoments(4), ExchangeMoments(4)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Pressure(3,3), FluxDot

    ConservedMoments   = Zero
    ExchangeMoments = Zero
    CALL ComputeMinerboPressure_Scalar( Dnu, Inu_Ortho, Pressure, Error )
    IF ( Error /= 0 ) RETURN
    FluxDot              = DOT_PRODUCT( Beta, Inu_Ortho )
    ConservedMoments(1)     = Dnu + FluxDot
    ConservedMoments(2:4)   = Inu_Ortho + MATMUL( Pressure, Beta )
    ExchangeMoments(1)   = Dnu + Two * FluxDot
    ExchangeMoments(2:4) = ConservedMoments(2:4) + Beta * Dnu
    Error = 0
  END SUBROUTINE ComputeMovingMoments


  SUBROUTINE CheckConservation( Value, Inventory, TestStatus, Error )
    ! Scalar conservation check against binary64 roundoff (sec:acceptanceexact).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Value, Inventory
    INTEGER,  INTENT(out) :: TestStatus, Error
    CALL CompareAcceptance( Value, Inventory, ConservationRoundoffFactor * EPSILON( One ), Zero, &
                            TestStatus, Error, AbsoluteFloor_Option=ConservationAbsoluteFloor )
  END SUBROUTINE CheckConservation



  SUBROUTINE ComputeAcceptanceNorm( Weights, Values, Divisors, Weighted, NormValue, Error )
    ! sec:acceptanceexact: sqrt(sum_i Weights(i)*(Values(i)/Divisors(i))^2) via VectorNorm2_Kernel.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: Weights(:), Values(:), Divisors(:)
    REAL(DP), INTENT(inout) :: Weighted(:)
    REAL(DP), INTENT(out)   :: NormValue
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: LargestEntry, UnitNorm
    INTEGER  :: nVal, iVal

    Error     = 1
    NormValue = Zero
    nVal      = SIZE( Values )
    IF ( nVal < 1 .OR. SIZE( Weights ) /= nVal .OR. SIZE( Divisors ) /= nVal .OR. SIZE( Weighted ) /= nVal ) RETURN
    IF ( ANY( Weights <= Zero ) .OR. ANY( Divisors <= Zero ) ) RETURN

    DO iVal = 1, nVal
      Weighted(iVal) = ( SQRT( Weights(iVal) ) * Values(iVal) ) / Divisors(iVal)
    END DO
    LargestEntry = MAXVAL( ABS( Weighted ) )
    IF ( LargestEntry == Zero ) THEN
      Error = 0
      RETURN
    END IF
    Weighted = Weighted / LargestEntry
    CALL VectorNorm2_Kernel( nVal, Weighted, 1, UnitNorm )
    NormValue = LargestEntry * UnitNorm
    Error     = 0
  END SUBROUTINE ComputeAcceptanceNorm


  SUBROUTINE CompareAcceptance( Val, ScaleValue, Tolerance, FloorValue, TestStatus, Error, AbsoluteFloor_Option )
    ! sec:acceptanceexact: |Val| < MAX(Tolerance * MAX(ScaleValue, FloorValue), AbsoluteFloor).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Val, ScaleValue, Tolerance, FloorValue
    REAL(DP), INTENT(in), OPTIONAL :: AbsoluteFloor_Option
    INTEGER,  INTENT(out) :: TestStatus, Error

    REAL(DP) :: Denom, AbsFloor

    Error      = 1
    TestStatus = 0
    AbsFloor   = Zero
    IF ( PRESENT( AbsoluteFloor_Option ) ) AbsFloor = AbsoluteFloor_Option
    IF ( .NOT. IsFiniteDP( Val ) .OR. .NOT. IsFiniteDP( ScaleValue ) &
         .OR. .NOT. IsFiniteDP( Tolerance ) .OR. .NOT. IsFiniteDP( FloorValue ) &
         .OR. .NOT. IsFiniteDP( AbsFloor ) ) RETURN
    IF ( MIN( ScaleValue, FloorValue, AbsFloor ) < Zero .OR. Tolerance <= Zero ) RETURN

    TestStatus = 2
    Error      = 0
    IF ( Val == Zero ) THEN
      TestStatus = 1
      RETURN
    END IF
    Denom = MAX( ScaleValue, FloorValue )
    IF ( Denom == Zero .AND. AbsFloor == Zero ) RETURN
    IF ( ABS( Val ) < MAX( Tolerance * Denom, AbsFloor ) ) TestStatus = 1
  END SUBROUTINE CompareAcceptance


  SUBROUTINE ComputeInitialRadiationNorm &
    ( nE_G, nSpecies, NumberWeights, InitialResidual, InitialDamping, InitialRadiationNorm, Error )
    ! sec:acceptanceexact: freeze N_s^in = max_j || sqrt(W)*R_j/d_j || per species.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    REAL(DP), INTENT(in)  :: NumberWeights(:), InitialResidual(:,:), InitialDamping(:,:)
    REAL(DP), INTENT(out) :: InitialRadiationNorm(6)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Weighted(nMaxEnergySpeciesNodes), NormValue
    INTEGER  :: nES, iS, iField, iFirst, iLast

    Error                = 1
    InitialRadiationNorm = Zero
    IF ( nE_G < 1 .OR. nE_G > nMaxEnergySpeciesNodes .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES = nE_G * nSpecies
    IF ( SIZE( NumberWeights ) /= nES .OR. SIZE( InitialResidual, 1 ) /= 4 .OR. SIZE( InitialResidual, 2 ) /= nES &
         .OR. SIZE( InitialDamping, 1 ) /= 4 .OR. SIZE( InitialDamping, 2 ) /= nES ) RETURN
    IF ( .NOT. ALL( IsFiniteDP( NumberWeights ) ) .OR. .NOT. ALL( IsFiniteDP( InitialDamping ) ) ) RETURN
    IF ( ANY( NumberWeights <= Zero ) .OR. ANY( InitialDamping < One ) ) RETURN

    DO iS = 1, nSpecies
      iFirst = ( iS - 1 ) * nE_G + 1
      iLast  = iS * nE_G
      DO iField = 1, 4
        CALL ComputeAcceptanceNorm( NumberWeights(iFirst:iLast), InitialResidual(iField,iFirst:iLast), &
                                    InitialDamping(iField,iFirst:iLast), Weighted(1:nE_G), NormValue, Error )
        IF ( Error /= 0 ) RETURN
        InitialRadiationNorm(iS) = MAX( InitialRadiationNorm(iS), NormValue )
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeInitialRadiationNorm


  SUBROUTINE CheckAcceptance_TwoMoment_OrderV &
    ( nE_G, nSpecies, Cap, NumberWeights, InitialRadiationNorm, &
      Occupations, Flux, Beta, Composition, IncomingComposition, ActiveComposition, &
      RadiationResidual, Conservation, TauConservation, MatterSource, &
      ConservationInventory, MatterSourceInventory, Damping, Rtol, SourceTolerance, &
      Accepted, RadiationTest, ConservationTest, SourceTest, &
      RadiationNorm, SpeciesScale, ConservationResidual, ConservationScale, &
      SourceResidual, SourceScaleOut, Error )
    ! sec:acceptanceexact: check radiation R (Rtol), conservation H (roundoff), matter G (SourceTolerance).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    REAL(DP), INTENT(in)  :: Cap, NumberWeights(:), InitialRadiationNorm(6)
    REAL(DP), INTENT(in)  :: Occupations(:), Flux(:,:), Beta(3), Composition(2), IncomingComposition(2)
    LOGICAL,  INTENT(in)  :: ActiveComposition(2)
    REAL(DP), INTENT(in)  :: RadiationResidual(:,:), Conservation(6), TauConservation, MatterSource(6)
    REAL(DP), INTENT(in)  :: ConservationInventory(7), MatterSourceInventory(7)
    REAL(DP), INTENT(in)  :: Damping(:,:), Rtol, SourceTolerance
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: RadiationTest(4,6), ConservationTest(7), SourceTest(7), Error
    REAL(DP), INTENT(out) :: RadiationNorm(4,6), SpeciesScale(6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScaleOut(7)

    REAL(DP) :: HFull(7), GFull(7), SourceScale(7), DnuNorm, MomentumScale
    REAL(DP) :: Weighted(nMaxEnergySpeciesNodes), UnitValues(nMaxEnergySpeciesNodes)
    INTEGER  :: nES, nFamilies, nMoments, iRow, iES, iField, iS, iFirst, iLast, RowIndex(7)

    Accepted             = .FALSE.
    RadiationTest        = 0
    ConservationTest     = 0
    SourceTest           = 0
    RadiationNorm        = Zero
    SpeciesScale         = Zero
    ConservationResidual = Zero
    ConservationScale    = Zero
    SourceResidual       = Zero
    SourceScaleOut       = Zero
    Error                = 1

    IF ( nE_G < 1 .OR. nE_G > nMaxEnergySpeciesNodes .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES     = nE_G * nSpecies
    nFamilies = nSpecies / 2
    nMoments  = nFamilies + 4

    IF ( SIZE( NumberWeights ) /= nES .OR. SIZE( Occupations ) /= nES &
         .OR. SIZE( Flux, 1 ) /= 3 .OR. SIZE( Flux, 2 ) /= nES &
         .OR. SIZE( RadiationResidual, 1 ) /= 4 .OR. SIZE( RadiationResidual, 2 ) /= nES &
         .OR. SIZE( Damping, 1 ) /= 4 .OR. SIZE( Damping, 2 ) /= nES ) RETURN
    IF ( Rtol <= Zero .OR. SourceTolerance <= Zero .OR. .NOT. ( ComputeFluxNorm_Scalar( Beta ) < One ) ) RETURN
    IF ( ActiveComposition(2) .AND. nFamilies < 2 ) RETURN
    IF ( .NOT. ALL( Occupations >= Zero .AND. Occupations <= Cap ) .OR. .NOT. ALL( Damping >= One ) ) RETURN

    DO iES = 1, nES
      IF ( ANY( ABS( Flux(:,iES) ) > Occupations(iES) ) ) RETURN
      IF ( .NOT. ( ComputeFluxNorm_Scalar( Flux(:,iES) ) <= Occupations(iES) ) ) RETURN
    END DO
    IF ( ANY( ConservationInventory < Zero ) .OR. ANY( MatterSourceInventory < Zero ) ) RETURN

    HFull(1:2) = Conservation(1:2)
    HFull(3)   = TauConservation
    HFull(4:7) = Conservation(3:6)
    GFull(1:2) = MatterSource(1:2)
    GFull(3)   = Zero
    GFull(4:7) = MatterSource(3:6)
    ConservationResidual = HFull
    ConservationScale    = ConservationInventory
    SourceResidual       = GFull

    DO iRow = 1, nFamilies
      RowIndex(iRow) = iRow
    END DO
    RowIndex(nFamilies+1) = 4
    RowIndex(nFamilies+2) = 5
    RowIndex(nFamilies+3) = 6
    RowIndex(nFamilies+4) = 7

    UnitValues(1:nE_G) = One
    DO iS = 1, nSpecies
      iFirst = ( iS - 1 ) * nE_G + 1
      iLast  = iS * nE_G
      CALL ComputeAcceptanceNorm( NumberWeights(iFirst:iLast), Occupations(iFirst:iLast), &
                                  UnitValues(1:nE_G), Weighted(1:nE_G), DnuNorm, Error )
      IF ( Error /= 0 ) RETURN
      SpeciesScale(iS) = MAX( DnuNorm, 0.01_DP * InitialRadiationNorm(iS) )
      DO iField = 1, 4
        CALL ComputeAcceptanceNorm( NumberWeights(iFirst:iLast), RadiationResidual(iField,iFirst:iLast), &
                                    Damping(iField,iFirst:iLast), Weighted(1:nE_G), &
                                    RadiationNorm(iField,iS), Error )
        IF ( Error /= 0 ) RETURN
        CALL CompareAcceptance( RadiationNorm(iField,iS), SpeciesScale(iS), &
                                Rtol, Zero, RadiationTest(iField,iS), Error )
        IF ( Error /= 0 ) RETURN
      END DO
    END DO

    DO iRow = 1, nMoments
      iES = RowIndex(iRow)
      CALL CheckConservation( HFull(iES), ConservationInventory(iES), ConservationTest(iES), Error )
      IF ( Error /= 0 ) RETURN
    END DO

    SourceScale = MatterSourceInventory
    DO iRow = 1, MIN( 2, nFamilies )
      SourceScale(iRow) = ABS( Composition(iRow) ) + ABS( Composition(iRow) + GFull(iRow) ) &
                        + ABS( IncomingComposition(iRow) )
    END DO
    MomentumScale = MAXVAL( SourceScale(5:7) )
    IF ( MomentumScale > Zero ) THEN
      CALL VectorNorm2_Kernel( 3, SourceScale(5:7) / MomentumScale, 1, DnuNorm )
      MomentumScale = MomentumScale * DnuNorm
    END IF
    SourceScale(5:7) = MomentumScale
    SourceScaleOut   = SourceScale

    DO iRow = 1, 7
      IF ( iRow == 3 ) CYCLE
      IF ( iRow <= 2 ) THEN
        IF ( iRow > nFamilies .OR. .NOT. ActiveComposition(iRow) ) CYCLE
      END IF
      CALL CompareAcceptance( GFull(iRow), SourceScale(iRow), SourceTolerance, SQRT( TINY( One ) ), &
                              SourceTest(iRow), Error )
      IF ( Error /= 0 ) RETURN
    END DO

    Error    = 0
    Accepted = .NOT. ( ANY( RadiationTest == 2 ) &
      .OR. ANY( ConservationTest == 2 ) .OR. ANY( SourceTest == 2 ) )
  END SUBROUTINE CheckAcceptance_TwoMoment_OrderV

END MODULE TwoMoment_BalancedCollisionModule_OrderV
