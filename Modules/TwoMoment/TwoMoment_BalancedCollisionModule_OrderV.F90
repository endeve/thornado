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
    ComputeMinerboPressureIncrement_Scalar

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
    iStage_None          = 0, &
    iStage_Config        = 1, &
    iStage_MuonMethod    = 2, &
    iStage_Init          = 3, &
    iStage_EOSRecovery   = 4, &
    iStage_EvalCoefficients     = 5, &
    iStage_BalancedStage = 6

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
    iReason_InitialRecovery    = 9,  &
    iReason_InitialResidual    = 10, &
    iReason_InitialAccept      = 11, &
    iReason_MapFailed          = 12, &
    iReason_RestrictFailed     = 13, &
    iReason_AndersonFailed     = 14, &
    iReason_BudgetExhausted    = 15, &
    iReason_FinalDiagFailed    = 16, &
    iReason_PrimitiveRecovery  = 17, &
    iReason_ConservationFailed = 18, &
    iReason_SourceFailed       = 19, &
    iReason_ZeroAdvance        = 20, &
    iReason_LeptonInvert       = 21, &
    iReason_FlavorInvert       = 22, &
    iReason_NumberMomentCorrection = 23, &
    iReason_WorkspaceNotReady      = 24, &
    iReason_InteractionsDisabled   = 25, &
    iReason_Accepted               = 26

  ! sec:acceptanceexact binary64 conservation roundoff allowance (16 * EPSILON(1),
  ! matching ~sqrt(192)*eps for 192-term energy-species contractions) and
  ! exact-zero inventory floor in native residual units.
  REAL(DP), PARAMETER :: ConservationRoundoffFactor = 16.0_DP
  REAL(DP), PARAMETER :: ConservationAbsoluteFloor  = 1.0e-300_DP
  ! Minimum relative species norm floor (1% of incoming species norm) for radiation
  ! residual acceptance in CheckAcceptance_TwoMoment_OrderV (design sec:coupledanderson).
  REAL(DP), PARAMETER :: InitialNormScaleFraction   = 0.01_DP

  ! Stack-buffer node limit to eliminate per-call heap allocations on standard grids.
  INTEGER, PARAMETER, PUBLIC :: nMaxEnergySpeciesNodes = 512

  PUBLIC :: CollisionProcessIndexOf, ScatProcessIDOf, PairProcessIDOf, FlavorProcessIDOf
  PUBLIC :: DescribeBalancedStatus
  PUBLIC :: CombineCollisionRates
  PUBLIC :: BalanceReactionPair, BalanceEmissionCoefficient
  PUBLIC :: InSterbenzInterval, ComputeReactionCurrent
  PUBLIC :: AccumulateFamilySource, AccumulateEmissionFamilySource
  PUBLIC :: AccumulateIMDFamilySource, FinalizeFamilySource
  PUBLIC :: ComputeCollisionSources, ComputeCollisionSources_ProcessDiag
  PUBLIC :: ComputeMovingIncrement, ComputeMovingMoments
  PUBLIC :: CheckConservation, ComputeAcceptanceNorm, CompareAcceptance
  PUBLIC :: ComputeInitialRadiationNorm, CheckAcceptance_TwoMoment_OrderV

CONTAINS



  SUBROUTINE DescribeBalancedStatus( StageCode, ReasonCode, Operation, Reason )
    ! Host-only routine mapping integer StageCode and ReasonCode returned by GPU/CPU
    ! solver procedures to human-readable diagnostic strings for failure reports.
    INTEGER,          INTENT(in)  :: StageCode, ReasonCode
    CHARACTER(LEN=*), INTENT(out) :: Operation, Reason

    SELECT CASE ( StageCode )
    CASE ( iStage_Config )
      Operation = 'configuration'
    CASE ( iStage_MuonMethod )
      Operation = 'method-2 muon EmAb'
    CASE ( iStage_Init )
      Operation = 'balanced solver initialization'
    CASE ( iStage_EOSRecovery )
      Operation = 'existing EOS temperature recovery'
    CASE ( iStage_EvalCoefficients )
      Operation = 'physical EOS, limited target and coefficient evaluation'
    CASE ( iStage_BalancedStage )
      Operation = 'balanced coupled Anderson stage'
    CASE DEFAULT
      Operation = 'balanced coupled Anderson solver'
    END SELECT

    SELECT CASE ( ReasonCode )
    CASE ( iReason_OK )
      Reason = 'Physical equilibrium and collision coefficients evaluated.'
    CASE ( iReason_Accepted )
      Reason = 'Conserved coupled Anderson stage accepted.'
    CASE ( iReason_InteractionsDisabled )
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
    CASE ( iReason_InitialRecovery )
      Reason = 'Initial primitive radiation and EOS recovery failed.'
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
    CASE ( iReason_PrimitiveRecovery )
      Reason = 'Candidate primitive radiation and EOS recovery failed.'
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
    CASE ( iReason_NumberMomentCorrection )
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
    REAL(DP), INTENT(in)    :: ScatGain(nE_G,nE_G,nSpecies,nScatProcesses)
    REAL(DP), INTENT(in)    :: ScatLoss(nE_G,nE_G,nSpecies,nScatProcesses)
    REAL(DP), INTENT(in)    :: PairGain(nE_G,nE_G,nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(in)    :: PairLoss(nE_G,nE_G,nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(in)    :: FlavorGain(nE_G,nE_G,2,nFlavProcesses)
    REAL(DP), INTENT(in)    :: FlavorLoss(nE_G,nE_G,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G,nE_G,nSpecies), TotalScatLoss(nE_G,nE_G,nSpecies)
    REAL(DP), INTENT(inout) :: TotalPairGain(nE_G,nE_G,nSpecies/2), TotalPairLoss(nE_G,nE_G,nSpecies/2)
    REAL(DP), INTENT(inout) :: TotalFlavScatGain(nE_G,nE_G,2), TotalFlavScatLoss(nE_G,nE_G,2)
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
    ( IsPair, PreserveGain, EquilibriumIsZero, InputGain, InputLoss, &
      Dnu_0, Vacancies, Gain, Loss, Error )
    ! Design eq:processbalance: preserve one canonical microscopic rate and
    ! compute the opposite rate from Dnu_0/Vacancies without overflow.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)  :: IsPair, PreserveGain, EquilibriumIsZero(2)
    REAL(DP), INTENT(in)  :: InputGain, InputLoss, Dnu_0(2), Vacancies(2)
    REAL(DP), INTENT(out) :: Gain, Loss
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: InputRate, F1, F2, LargeF, SmallF, Num, Den, VacancyRatio, Prod, Val

    Gain  = Zero
    Loss  = Zero
    Error = 1
    IF ( MIN( InputGain, InputLoss, MINVAL( Dnu_0 ), MINVAL( Vacancies ) ) < Zero ) RETURN
    IF ( MAXVAL( Dnu_0 ) > One .OR. MAXVAL( Vacancies ) > One ) RETURN
    IF ( IsPair .AND. PreserveGain ) RETURN
    IF ( ANY( EquilibriumIsZero .AND. Dnu_0 /= Zero ) ) RETURN

    Error = 4
    IF ( ANY( Vacancies <= Zero ) ) RETURN
    Gain = InputGain
    Loss = InputLoss

    IF ( ( .NOT. IsPair ) .AND. ALL( Dnu_0 == Zero ) ) THEN
      Error = 0
      RETURN
    END IF
    IF ( ( .NOT. IsPair ) .AND. PreserveGain .AND. Dnu_0(1) == Zero ) THEN
      Gain  = Zero
      Error = 0
      RETURN
    END IF
    IF ( ANY( EquilibriumIsZero ) ) THEN
      IF ( IsPair .OR. ( EquilibriumIsZero(1) .AND. .NOT. EquilibriumIsZero(2) ) ) Gain = Zero
      IF ( ( .NOT. IsPair ) .AND. EquilibriumIsZero(2) .AND. .NOT. EquilibriumIsZero(1) ) Loss = Zero
      Error = 0
      RETURN
    END IF

    IF ( IsPair ) THEN
      InputRate = InputLoss
      IF ( Dnu_0(1) == Zero .OR. Dnu_0(2) == Zero .OR. InputRate == Zero ) THEN
        Gain  = Zero
        Error = 0
        RETURN
      END IF
      F1     = Dnu_0(1) / Vacancies(1)
      F2     = Dnu_0(2) / Vacancies(2)
      LargeF = MAX( F1, F2 )
      SmallF = MIN( F1, F2 )
      IF ( LargeF > One ) THEN
        IF ( InputRate > HUGE( One ) / LargeF ) THEN
          IF ( SmallF >= One ) RETURN
          Prod = InputRate * SmallF
          IF ( Prod > HUGE( One ) / LargeF ) RETURN
          Val = Prod * LargeF
        ELSE
          Prod = InputRate * LargeF
          IF ( SmallF > One ) THEN
            IF ( Prod > HUGE( One ) / SmallF ) RETURN
          END IF
          Val = Prod * SmallF
        END IF
      ELSE
        Val = ( InputRate * LargeF ) * SmallF
      END IF
      Gain  = Val
      Error = 0
      RETURN
    END IF

    IF ( PreserveGain ) THEN
      InputRate = InputGain
      Num      = Dnu_0(2)
      Den      = Dnu_0(1)
      VacancyRatio = Vacancies(1) / Vacancies(2)
    ELSE
      InputRate = InputLoss
      Num      = Dnu_0(1)
      Den      = Dnu_0(2)
      VacancyRatio = Vacancies(2) / Vacancies(1)
    END IF
    IF ( Den <= Zero ) RETURN
    IF ( Num == Zero .OR. InputRate == Zero ) THEN
      IF ( PreserveGain ) THEN
        Loss = Zero
      ELSE
        Gain = Zero
      END IF
      Error = 0
      RETURN
    END IF

    IF ( InputRate >= TINY( One ) / Num ) THEN
      Prod = InputRate * Num
      IF ( Prod > HUGE( One ) * Den ) RETURN
      Val = Prod / Den
    ELSE
      Val = ( MIN( InputRate, Num ) / Den ) * MAX( InputRate, Num )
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


  PURE SUBROUTINE BalanceEmissionCoefficient( nFactors, EmissionFactors, TargetValue, EquilibriumIsZero, Chi, Error )
    ! Canonical EmAb/EC normalization: Chi = PRODUCT(EmissionFactors) / TargetValue.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nFactors
    REAL(DP), INTENT(in)  :: EmissionFactors(nFactors), TargetValue
    LOGICAL,  INTENT(in)  :: EquilibriumIsZero
    REAL(DP), INTENT(out) :: Chi
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Emissivity
    INTEGER  :: iFactor

    Chi   = Zero
    Error = 1
    IF ( nFactors < 1 ) RETURN
    IF ( .NOT. IsFiniteDP( TargetValue ) ) RETURN
    IF ( TargetValue < Zero .OR. TargetValue > One ) RETURN
    DO iFactor = 1, nFactors
      IF ( .NOT. IsFiniteDP( EmissionFactors(iFactor) ) .OR. EmissionFactors(iFactor) < Zero ) RETURN
    END DO

    Error = 4
    IF ( EquilibriumIsZero ) THEN
      IF ( TargetValue /= Zero ) RETURN
      DO iFactor = 1, nFactors
        IF ( EmissionFactors(iFactor) == Zero ) THEN
          Error = 0
          RETURN
        END IF
      END DO
      RETURN
    END IF
    IF ( TargetValue == Zero ) RETURN

    Emissivity = One
    DO iFactor = 1, nFactors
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
    ( nES, iES, iFamily, Weight, Chi, TargetValue, DnuValue, Departure, &
      Dnu_0_Coefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for EmAb/EC.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nES, iES, iFamily
    REAL(DP), INTENT(in)    :: Weight, Chi, TargetValue, DnuValue, Departure
    REAL(DP), INTENT(inout) :: Dnu_0_Coefficients(3,nES), CoefficientCorrections(3,nES)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    IF ( InSterbenzInterval( DnuValue, TargetValue ) ) THEN
      CALL AccumulateFamilySource( ( -Weight * Chi ) * Departure, FamilySource(iFamily), SourceCorrections(iFamily) )
    ELSE
      CALL AccumulateFamilySource( Weight * Chi, Dnu_0_Coefficients(iFamily,iES), CoefficientCorrections(iFamily,iES) )
      CALL AccumulateFamilySource( ( -Weight * Chi ) * DnuValue, FamilySource(iFamily), SourceCorrections(iFamily) )
    END IF
  END SUBROUTINE AccumulateEmissionFamilySource


  PURE SUBROUTINE AccumulateIMDFamilySource &
    ( nES, SecondNode, ChargeSign, Loss, Dnu_0_A, Dnu_0_B, VacancyA, VacancyB, &
      DnuA, DnuB, ActualVacA, ActualVacB, UseDepPair, CurrentValue, PreserveProduction, &
      Dnu_0_Coefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for IMD: factors Dnu_0_B into Dnu_0_Coefficients
    ! under standard normalization when outside Sterbenz's interval and in range.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nES, SecondNode
    REAL(DP), INTENT(in)    :: ChargeSign, Loss, Dnu_0_A, Dnu_0_B, VacancyA, VacancyB
    REAL(DP), INTENT(in)    :: DnuA, DnuB, ActualVacA, ActualVacB, CurrentValue
    LOGICAL,  INTENT(in)    :: UseDepPair, PreserveProduction
    REAL(DP), INTENT(inout) :: Dnu_0_Coefficients(3,nES), CoefficientCorrections(3,nES)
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
    ( nES, Dnu_0, Dnu_0_Coefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Complete per-node Dnu_0_Coefficients sums before multiplying by Dnu_0(iES).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nES
    REAL(DP), INTENT(in)    :: Dnu_0(nES), Dnu_0_Coefficients(3,nES), CoefficientCorrections(3,nES)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)
    INTEGER :: iES, iFamily

    DO iES = 1, nES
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
      Chi, Sigma, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, FlavorGain, FlavorLoss, &
      PreserveIMDProduction, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      NeedMuonDestruction, &
      Dnu_0_Coefficients, CoefficientCorrections, &
      InvNumberWeights, NodeEnergy, InSterbenz, &
      SourceNumber, SourceFlux, FamilySource, Production, Relaxation, AngularDamping, &
      SourceInventory, ConservedSource, MuonDestruction, Error )
    ! Assemble spectral number and orthonormal flux collision sources, family
    ! exchange, damping, and inventories from combined rate tables with explicit-shape
    ! arguments, zero local stack arrays, and hoisted per-node reciprocals/Sterbenz
    ! flags outside O(nE_G^2) loops (design sec:processbalance, sec:netexchangegrouping).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE_G, nSpecies
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(nE_G*nSpecies), EnergyWeights(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G*nSpecies), Vacancies(nE_G*nSpecies), Departures(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: Flux(3,nE_G*nSpecies), Occupations(nE_G*nSpecies), ActualVacancies(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: Chi(nE_G*nSpecies), Sigma(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: TotalScatGain(nE_G,nE_G,nSpecies), TotalScatLoss(nE_G,nE_G,nSpecies)
    REAL(DP), INTENT(in)    :: TotalPairGain(nE_G,nE_G,nSpecies/2), TotalPairLoss(nE_G,nE_G,nSpecies/2)
    REAL(DP), INTENT(in)    :: TotalFlavScatGain(nE_G,nE_G,2), TotalFlavScatLoss(nE_G,nE_G,2)
    REAL(DP), INTENT(in)    :: FlavorGain(nE_G,nE_G,2,nFlavProcesses), FlavorLoss(nE_G,nE_G,2,nFlavProcesses)
    LOGICAL,  INTENT(in)    :: PreserveIMDProduction, HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(in)    :: NeedMuonDestruction
    REAL(DP), INTENT(inout) :: Dnu_0_Coefficients(3,nE_G*nSpecies), CoefficientCorrections(3,nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: InvNumberWeights(nE_G*nSpecies), NodeEnergy(nE_G*nSpecies)
    LOGICAL,  INTENT(out)   :: InSterbenz(nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: SourceNumber(nE_G*nSpecies), SourceFlux(3,nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: FamilySource(3), ConservedSource(7)
    REAL(DP), INTENT(out)   :: Production(nE_G*nSpecies), Relaxation(nE_G*nSpecies), AngularDamping(nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: SourceInventory(7), MuonDestruction(2)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: FamilyCorrection(3), Gain, Loss, CurrentValue, IntegratedValue
    REAL(DP) :: ProdA, ProdB, DampA, DampB, DampValA, InvWA, InvWB, EpA, EpB
    REAL(DP) :: ChargeSign, DnuA, DnuB, VacancyA, VacancyB, TA, TB, VA, VB, DepartureA, DepartureB
    REAL(DP) :: AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE, AccFam, AccInvFam, C1, C2, Comb
    REAL(DP) :: AccLFE, AccLFC, RowCurr
    INTEGER  :: nES, nFamilies, iES, iE1, iE2, iS, iS1, iS2, iChiral, iOff1
    INTEGER  :: iES_1, iES_2, iFamily, iComponent
    LOGICAL  :: GroupFamilyValues, AnyEnabled, StB, UseDep, BadCoeff

    FamilySource    = Zero
    SourceInventory = Zero
    ConservedSource = Zero
    MuonDestruction = Zero
    Error           = 1

    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES       = nE_G * nSpecies
    nFamilies = nSpecies / 2

    IF ( ( Enabled(iProc_LFE) .OR. Enabled(iProc_LFC) .OR. Enabled(iProc_IMD) ) .AND. nSpecies < 4 ) RETURN
    AnyEnabled = .FALSE.
    DO iComponent = 1, nCollisionProcesses
      IF ( Enabled(iComponent) ) AnyEnabled = .TRUE.
    END DO

    DO iES = 1, nES
      IF ( NumberWeights(iES) <= Zero .OR. EnergyWeights(iES) <= Zero ) RETURN
      IF ( Chi(iES) < Zero .OR. Sigma(iES) < Zero ) RETURN
      IF ( Dnu_0(iES) < Zero .OR. Dnu_0(iES) > One .OR. Vacancies(iES) < Zero .OR. Vacancies(iES) > One ) RETURN
      IF ( AnyEnabled ) THEN
        IF ( Occupations(iES) < Zero .OR. Occupations(iES) > One &
             .OR. ActualVacancies(iES) < Zero .OR. ActualVacancies(iES) > One ) RETURN
      END IF
      InvNumberWeights(iES) = One / NumberWeights(iES)
      NodeEnergy(iES)       = EnergyWeights(iES) * InvNumberWeights(iES)
      InSterbenz(iES)       = InSterbenzInterval( Occupations(iES), Dnu_0(iES) )
    END DO

    GroupFamilyValues = Enabled(iProc_IMD)
    IF ( GroupFamilyValues ) THEN
      DO iES = 1, nES
        Dnu_0_Coefficients(:,iES)     = Zero
        CoefficientCorrections(:,iES) = Zero
      END DO
      FamilyCorrection = Zero
    END IF

    ! 1. EmAb / EC number relaxation and initial damping
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nE_G
        iES = ( iS - 1 ) * nE_G + iE1
        Production(iES)     = Chi(iES) * Dnu_0(iES)
        Relaxation(iES)     = Chi(iES)
        SourceNumber(iES)   = -Chi(iES) * Departures(iES)

        IF ( NeedMuonDestruction .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
          MuonDestruction(1) = MuonDestruction(1) &
            + NumberWeights(iES) * ( Chi(iES) * Dnu_0(iES) ) * ActualVacancies(iES)
        END IF

        IntegratedValue = -ChargeSign * NumberWeights(iES) * Chi(iES) * Departures(iES)
        IF ( GroupFamilyValues ) THEN
          CALL AccumulateEmissionFamilySource &
            ( nES, iES, iFamily, ChargeSign * NumberWeights(iES), Chi(iES), &
              Dnu_0(iES), Occupations(iES), Departures(iES), &
              Dnu_0_Coefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
        ELSE
          FamilySource(iFamily) = FamilySource(iFamily) + IntegratedValue
        END IF
        SourceInventory(iFamily) = SourceInventory(iFamily) + ABS( IntegratedValue )
        ConservedSource(4)       = ConservedSource(4) + EnergyWeights(iES) * SourceNumber(iES)
        SourceInventory(4)       = SourceInventory(4) + EnergyWeights(iES) * Chi(iES) * ABS( Departures(iES) )
      END DO
    END DO

    ! 2. Within-species scattering: combined NNS + NES + NMS (iE1 > iE2)
    IF ( HasAnyScat ) THEN
      BadCoeff = .FALSE.
      DO iS = 1, nSpecies
        iOff1 = ( iS - 1 ) * nE_G
        DO iE2 = 1, nE_G - 1
          iES_2      = iOff1 + iE2
          DnuB       = Occupations(iES_2)
          VacancyB   = ActualVacancies(iES_2)
          TB         = Dnu_0(iES_2)
          VB         = Vacancies(iES_2)
          DepartureB = Departures(iES_2)
          StB        = InSterbenz(iES_2)
          InvWB      = InvNumberWeights(iES_2)
          EpB        = NodeEnergy(iES_2)
          AccSrcB    = Zero
          AccDampB   = Zero
          AccProdB   = Zero
          AccNatE    = Zero
          AccInvE    = Zero
          IF ( .NOT. StB ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,DnuA,VacancyA,InvWA,EpA,CurrentValue,ProdA,ProdB,DampA,DampB) &
            !$OMP REDUCTION(+:AccSrcB,AccDampB,AccProdB,AccNatE,AccInvE) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = iE2 + 1, nE_G
              Gain         = TotalScatGain(iE1,iE2,iS)
              Loss         = TotalScatLoss(iE1,iE2,iS)
              BadCoeff     = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1        = iOff1 + iE1
              DnuA         = Occupations(iES_1)
              VacancyA     = ActualVacancies(iES_1)
              InvWA        = InvNumberWeights(iES_1)
              EpA          = NodeEnergy(iES_1)
              CurrentValue = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB             = AccSrcB - CurrentValue
              ProdA               = Gain * DnuB
              ProdB               = Loss * DnuA
              DampA               = ProdA + Loss * VacancyB
              DampB               = Gain * VacancyA + ProdB
              Relaxation(iES_1)   = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1)   = Production(iES_1) + ProdA * InvWA
              AccDampB            = AccDampB + DampB
              AccProdB            = AccProdB + ProdB
              AccNatE             = AccNatE  + ( EpA - EpB ) * CurrentValue
              AccInvE             = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
          ELSE
            DO iE1 = iE2 + 1, nE_G
              Gain  = TotalScatGain(iE1,iE2,iS)
              Loss  = TotalScatLoss(iE1,iE2,iS)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1    = iOff1 + iE1
              DnuA     = Occupations(iES_1)
              VacancyA = ActualVacancies(iES_1)
              InvWA    = InvNumberWeights(iES_1)
              EpA      = NodeEnergy(iES_1)
              IF ( InSterbenz(iES_1) ) THEN
                TA           = Dnu_0(iES_1)
                VA           = Vacancies(iES_1)
                DepartureA   = Departures(iES_1)
                CurrentValue = ( ( Gain * VA * DepartureB + Loss * TA * DepartureB ) &
                               + ( -( Gain * TB * DepartureA ) - ( Loss * VB * DepartureA ) ) ) &
                               + ( -( Gain * DepartureA * DepartureB ) + Loss * DepartureA * DepartureB )
              ELSE
                CurrentValue = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB             = AccSrcB - CurrentValue
              ProdA               = Gain * DnuB
              ProdB               = Loss * DnuA
              DampA               = ProdA + Loss * VacancyB
              DampB               = Gain * VacancyA + ProdB
              Relaxation(iES_1)   = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1)   = Production(iES_1) + ProdA * InvWA
              AccDampB            = AccDampB + DampB
              AccProdB            = AccProdB + ProdB
              AccNatE             = AccNatE  + ( EpA - EpB ) * CurrentValue
              AccInvE             = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
          END IF
          IF ( BadCoeff ) RETURN
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
          Relaxation(iES_2)   = Relaxation(iES_2)   + AccDampB * InvWB
          Production(iES_2)   = Production(iES_2)   + AccProdB * InvWB
          ConservedSource(4)  = ConservedSource(4)  + AccNatE
          SourceInventory(4)  = SourceInventory(4)  + AccInvE
        END DO
      END DO
    END IF

    ! 3. Within-family pair processes: combined Pair + NuPair + Brem
    IF ( HasAnyPair ) THEN
      BadCoeff = .FALSE.
      DO iFamily = 1, nFamilies
        iS1   = 2 * iFamily - 1
        iS2   = 2 * iFamily
        iOff1 = ( iS1 - 1 ) * nE_G
        DO iE2 = 1, nE_G
          iES_2      = ( iS2 - 1 ) * nE_G + iE2
          DnuB       = Occupations(iES_2)
          VacancyB   = ActualVacancies(iES_2)
          TB         = Dnu_0(iES_2)
          VB         = Vacancies(iES_2)
          DepartureB = Departures(iES_2)
          StB        = InSterbenz(iES_2)
          InvWB      = InvNumberWeights(iES_2)
          EpB        = NodeEnergy(iES_2)
          AccSrcB    = Zero
          AccDampB   = Zero
          AccProdB   = Zero
          AccNatE    = Zero
          AccInvE    = Zero
          IF ( .NOT. StB ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,DnuA,VacancyA,InvWA,EpA,CurrentValue,ProdA,ProdB,DampA,DampB) &
            !$OMP REDUCTION(+:AccSrcB,AccDampB,AccProdB,AccNatE,AccInvE) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = 1, nE_G
              Gain         = TotalPairGain(iE1,iE2,iFamily)
              Loss         = TotalPairLoss(iE1,iE2,iFamily)
              BadCoeff     = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1        = iOff1 + iE1
              DnuA         = Occupations(iES_1)
              VacancyA     = ActualVacancies(iES_1)
              InvWA        = InvNumberWeights(iES_1)
              EpA          = NodeEnergy(iES_1)
              CurrentValue = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB             = AccSrcB + CurrentValue
              ProdA               = Gain * VacancyB
              ProdB               = Gain * VacancyA
              DampA               = ProdA + Loss * DnuB
              DampB               = ProdB + Loss * DnuA
              Relaxation(iES_1)   = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1)   = Production(iES_1) + ProdA * InvWA
              AccDampB            = AccDampB + DampB
              AccProdB            = AccProdB + ProdB
              AccNatE             = AccNatE  + ( EpA + EpB ) * CurrentValue
              AccInvE             = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
          ELSE
            DO iE1 = 1, nE_G
              Gain  = TotalPairGain(iE1,iE2,iFamily)
              Loss  = TotalPairLoss(iE1,iE2,iFamily)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1    = iOff1 + iE1
              DnuA     = Occupations(iES_1)
              VacancyA = ActualVacancies(iES_1)
              InvWA    = InvNumberWeights(iES_1)
              EpA      = NodeEnergy(iES_1)
              IF ( InSterbenz(iES_1) ) THEN
                TA           = Dnu_0(iES_1)
                VA           = Vacancies(iES_1)
                DepartureA   = Departures(iES_1)
                CurrentValue = ( ( -( Gain * VB * DepartureA ) - ( Loss * TB * DepartureA ) ) &
                               + ( -( Gain * VA * DepartureB ) - ( Loss * TA * DepartureB ) ) ) &
                               + ( Gain * DepartureA * DepartureB - Loss * DepartureA * DepartureB )
              ELSE
                CurrentValue = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB             = AccSrcB + CurrentValue
              ProdA               = Gain * VacancyB
              ProdB               = Gain * VacancyA
              DampA               = ProdA + Loss * DnuB
              DampB               = ProdB + Loss * DnuA
              Relaxation(iES_1)   = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1)   = Production(iES_1) + ProdA * InvWA
              AccDampB            = AccDampB + DampB
              AccProdB            = AccProdB + ProdB
              AccNatE             = AccNatE  + ( EpA + EpB ) * CurrentValue
              AccInvE             = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
          END IF
          IF ( BadCoeff ) RETURN
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
          Relaxation(iES_2)   = Relaxation(iES_2)   + AccDampB * InvWB
          Production(iES_2)   = Production(iES_2)   + AccProdB * InvWB
          ConservedSource(4)  = ConservedSource(4)  + AccNatE
          SourceInventory(4)  = SourceInventory(4)  + AccInvE
        END DO
      END DO
    END IF

    ! 4. Cross-family electron-muon flavor processes: LFE, LFC, IMD
    IF ( NeedMuonDestruction .AND. ( Enabled(iProc_LFE) .OR. Enabled(iProc_LFC) ) ) THEN
      DO iChiral = 1, 2
        iS1   = iChiral
        iS2   = iChiral + 2
        iOff1 = ( iS1 - 1 ) * nE_G
        DO iE2 = 1, nE_G
          iES_2    = ( iS2 - 1 ) * nE_G + iE2
          DnuB     = Occupations(iES_2)
          VacancyB = ActualVacancies(iES_2)
          AccLFE   = Zero
          AccLFC   = Zero
          IF ( Enabled(iProc_LFE) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD REDUCTION(+:AccLFE)
#endif
            DO iE1 = 1, nE_G
              AccLFE = AccLFE + FlavorLoss(iE1,iE2,iChiral,iFlav_LFE) * Occupations(iOff1+iE1)
            END DO
          END IF
          IF ( Enabled(iProc_LFC) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD REDUCTION(+:AccLFC)
#endif
            DO iE1 = 1, nE_G
              AccLFC = AccLFC + FlavorGain(iE1,iE2,iChiral,iFlav_LFC) * ActualVacancies(iOff1+iE1)
            END DO
          END IF
          MuonDestruction(2) = MuonDestruction(2) + AccLFE * VacancyB + AccLFC * DnuB
        END DO
      END DO
    END IF

    IF ( HasAnyFlavScat ) THEN
      BadCoeff = .FALSE.
      DO iChiral = 1, 2
        iS1        = iChiral
        iS2        = iChiral + 2
        ChargeSign = REAL( 3 - 2 * iChiral, DP )
        iOff1      = ( iS1 - 1 ) * nE_G
        DO iE2 = 1, nE_G
          iES_2      = ( iS2 - 1 ) * nE_G + iE2
          DnuB       = Occupations(iES_2)
          VacancyB   = ActualVacancies(iES_2)
          TB         = Dnu_0(iES_2)
          VB         = Vacancies(iES_2)
          DepartureB = Departures(iES_2)
          StB        = InSterbenz(iES_2)
          InvWB      = InvNumberWeights(iES_2)
          EpB        = NodeEnergy(iES_2)
          AccSrcB    = Zero
          AccDampB   = Zero
          AccProdB   = Zero
          AccNatE    = Zero
          AccInvE    = Zero
          AccInvFam  = Zero
          RowCurr    = Zero
          IF ( .NOT. StB ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,DnuA,VacancyA,InvWA,EpA,CurrentValue,ProdA,ProdB,DampA,DampB) &
            !$OMP REDUCTION(+:RowCurr,AccDampB,AccProdB,AccNatE,AccInvE,AccInvFam) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = 1, nE_G
              Gain         = TotalFlavScatGain(iE1,iE2,iChiral)
              Loss         = TotalFlavScatLoss(iE1,iE2,iChiral)
              BadCoeff     = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1        = iOff1 + iE1
              DnuA         = Occupations(iES_1)
              VacancyA     = ActualVacancies(iES_1)
              InvWA        = InvNumberWeights(iES_1)
              EpA          = NodeEnergy(iES_1)
              CurrentValue = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              RowCurr             = RowCurr + CurrentValue
              ProdA               = Gain * DnuB
              ProdB               = Loss * DnuA
              DampA               = ProdA + Loss * VacancyB
              DampB               = Gain * VacancyA + ProdB
              AccInvFam           = AccInvFam + ABS( CurrentValue )
              Relaxation(iES_1)   = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1)   = Production(iES_1) + ProdA * InvWA
              AccDampB            = AccDampB + DampB
              AccProdB            = AccProdB + ProdB
              AccNatE             = AccNatE  + ( EpA - EpB ) * CurrentValue
              AccInvE             = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
            IF ( BadCoeff ) RETURN
            AccSrcB = -RowCurr
            C1      = ChargeSign * RowCurr
            IF ( GroupFamilyValues ) THEN
              Comb = FamilySource(1) + C1
              IF ( ABS( FamilySource(1) ) >= ABS( C1 ) ) THEN
                FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Comb ) + C1 )
              ELSE
                FamilyCorrection(1) = FamilyCorrection(1) + ( ( C1 - Comb ) + FamilySource(1) )
              END IF
              FamilySource(1) = Comb
              C2   = -C1
              Comb = FamilySource(2) + C2
              IF ( ABS( FamilySource(2) ) >= ABS( C2 ) ) THEN
                FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Comb ) + C2 )
              ELSE
                FamilyCorrection(2) = FamilyCorrection(2) + ( ( C2 - Comb ) + FamilySource(2) )
              END IF
              FamilySource(2) = Comb
            ELSE
              FamilySource(1) = FamilySource(1) + C1
              FamilySource(2) = FamilySource(2) - C1
            END IF
          ELSE
            DO iE1 = 1, nE_G
              Gain  = TotalFlavScatGain(iE1,iE2,iChiral)
              Loss  = TotalFlavScatLoss(iE1,iE2,iChiral)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1    = iOff1 + iE1
              DnuA     = Occupations(iES_1)
              VacancyA = ActualVacancies(iES_1)
              InvWA    = InvNumberWeights(iES_1)
              EpA      = NodeEnergy(iES_1)
              IF ( InSterbenz(iES_1) ) THEN
                TA           = Dnu_0(iES_1)
                VA           = Vacancies(iES_1)
                DepartureA   = Departures(iES_1)
                CurrentValue = ( ( Gain * VA * DepartureB + Loss * TA * DepartureB ) &
                               + ( -( Gain * TB * DepartureA ) - ( Loss * VB * DepartureA ) ) ) &
                               + ( -( Gain * DepartureA * DepartureB ) + Loss * DepartureA * DepartureB )
              ELSE
                CurrentValue = ( Gain * DnuB ) * VacancyA + ( -Loss * DnuA ) * VacancyB
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB             = AccSrcB - CurrentValue
              ProdA               = Gain * DnuB
              ProdB               = Loss * DnuA
              DampA               = ProdA + Loss * VacancyB
              DampB               = Gain * VacancyA + ProdB
              C1 = ChargeSign * CurrentValue
              IF ( GroupFamilyValues ) THEN
                Comb = FamilySource(1) + C1
                IF ( ABS( FamilySource(1) ) >= ABS( C1 ) ) THEN
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Comb ) + C1 )
                ELSE
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( C1 - Comb ) + FamilySource(1) )
                END IF
                FamilySource(1) = Comb
                C2   = -C1
                Comb = FamilySource(2) + C2
                IF ( ABS( FamilySource(2) ) >= ABS( C2 ) ) THEN
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Comb ) + C2 )
                ELSE
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( C2 - Comb ) + FamilySource(2) )
                END IF
                FamilySource(2) = Comb
              ELSE
                FamilySource(1) = FamilySource(1) + C1
                FamilySource(2) = FamilySource(2) - C1
              END IF
              AccInvFam         = AccInvFam + ABS( CurrentValue )
              Relaxation(iES_1) = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1) = Production(iES_1) + ProdA * InvWA
              AccDampB          = AccDampB + DampB
              AccProdB          = AccProdB + ProdB
              AccNatE           = AccNatE  + ( EpA - EpB ) * CurrentValue
              AccInvE           = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
          END IF
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
          Relaxation(iES_2)   = Relaxation(iES_2)   + AccDampB * InvWB
          Production(iES_2)   = Production(iES_2)   + AccProdB * InvWB
          SourceInventory(1)  = SourceInventory(1)  + AccInvFam
          SourceInventory(2)  = SourceInventory(2)  + AccInvFam
          ConservedSource(4)  = ConservedSource(4)  + AccNatE
          SourceInventory(4)  = SourceInventory(4)  + AccInvE
        END DO
      END DO
    END IF

    IF ( Enabled(iProc_IMD) ) THEN
      BadCoeff = .FALSE.
      DO iChiral = 1, 2
        iS1        = iChiral
        iS2        = 5 - iChiral
        ChargeSign = REAL( 3 - 2 * iChiral, DP )
        iOff1      = ( iS1 - 1 ) * nE_G
        DO iE2 = 1, nE_G
          iES_2      = ( iS2 - 1 ) * nE_G + iE2
          DnuB       = Occupations(iES_2)
          VacancyB   = ActualVacancies(iES_2)
          TB         = Dnu_0(iES_2)
          VB         = Vacancies(iES_2)
          DepartureB = Departures(iES_2)
          StB        = InSterbenz(iES_2)
          InvWB      = InvNumberWeights(iES_2)
          EpB        = NodeEnergy(iES_2)
          AccSrcB    = Zero
          AccDampB   = Zero
          AccProdB   = Zero
          AccNatE    = Zero
          AccInvE    = Zero
          AccInvFam  = Zero
          AccFam     = Zero
          IF ( PreserveIMDProduction .AND. .NOT. StB ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,DnuA,VacancyA,InvWA,EpA,CurrentValue,ProdA,ProdB,DampA,DampB) &
            !$OMP REDUCTION(+:AccSrcB,AccDampB,AccProdB,AccNatE,AccInvE,AccInvFam,AccFam) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = 1, nE_G
              Gain         = FlavorGain(iE1,iE2,iChiral,iFlav_IMD)
              Loss         = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD)
              BadCoeff     = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1        = iOff1 + iE1
              DnuA         = Occupations(iES_1)
              VacancyA     = ActualVacancies(iES_1)
              InvWA        = InvNumberWeights(iES_1)
              EpA          = NodeEnergy(iES_1)
              CurrentValue = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB             = AccSrcB + CurrentValue
              ProdA               = Gain * VacancyB
              ProdB               = Gain * VacancyA
              DampA               = ProdA + Loss * DnuB
              DampB               = ProdB + Loss * DnuA
              IF ( NeedMuonDestruction ) AccFam = AccFam + ProdA * VacancyA
              AccInvFam         = AccInvFam + ABS( CurrentValue )
              Relaxation(iES_1) = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1) = Production(iES_1) + ProdA * InvWA
              AccDampB          = AccDampB + DampB
              AccProdB          = AccProdB + ProdB
              AccNatE           = AccNatE  + ( EpA + EpB ) * CurrentValue
              AccInvE           = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
            IF ( BadCoeff ) RETURN
            C1   = ChargeSign * AccSrcB
            Comb = FamilySource(1) + C1
            IF ( ABS( FamilySource(1) ) >= ABS( C1 ) ) THEN
              FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Comb ) + C1 )
            ELSE
              FamilyCorrection(1) = FamilyCorrection(1) + ( ( C1 - Comb ) + FamilySource(1) )
            END IF
            FamilySource(1) = Comb
            C2   = -C1
            Comb = FamilySource(2) + C2
            IF ( ABS( FamilySource(2) ) >= ABS( C2 ) ) THEN
              FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Comb ) + C2 )
            ELSE
              FamilyCorrection(2) = FamilyCorrection(2) + ( ( C2 - Comb ) + FamilySource(2) )
            END IF
            FamilySource(2) = Comb
          ELSE
            DO iE1 = 1, nE_G
              Gain  = FlavorGain(iE1,iE2,iChiral,iFlav_IMD)
              Loss  = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1    = iOff1 + iE1
              DnuA     = Occupations(iES_1)
              VacancyA = ActualVacancies(iES_1)
              InvWA    = InvNumberWeights(iES_1)
              EpA      = NodeEnergy(iES_1)
              UseDep   = StB .AND. InSterbenz(iES_1)
              IF ( UseDep ) THEN
                TA           = Dnu_0(iES_1)
                VA           = Vacancies(iES_1)
                DepartureA   = Departures(iES_1)
                CurrentValue = ( ( -( Gain * VB * DepartureA ) - ( Loss * TB * DepartureA ) ) &
                               + ( -( Gain * VA * DepartureB ) - ( Loss * TA * DepartureB ) ) ) &
                               + ( Gain * DepartureA * DepartureB - Loss * DepartureA * DepartureB )
              ELSE
                CurrentValue = ( Gain * VacancyA ) * VacancyB + ( -Loss * DnuA ) * DnuB
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvWA
              AccSrcB             = AccSrcB + CurrentValue
              ProdA               = Gain * VacancyB
              ProdB               = Gain * VacancyA
              DampA               = ProdA + Loss * DnuB
              DampB               = ProdB + Loss * DnuA
              IF ( NeedMuonDestruction ) AccFam = AccFam + ProdA * VacancyA
              IF ( PreserveIMDProduction ) THEN
                C1   = ChargeSign * CurrentValue
                Comb = FamilySource(1) + C1
                IF ( ABS( FamilySource(1) ) >= ABS( C1 ) ) THEN
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Comb ) + C1 )
                ELSE
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( C1 - Comb ) + FamilySource(1) )
                END IF
                FamilySource(1) = Comb
                C2   = -C1
                Comb = FamilySource(2) + C2
                IF ( ABS( FamilySource(2) ) >= ABS( C2 ) ) THEN
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Comb ) + C2 )
                ELSE
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( C2 - Comb ) + FamilySource(2) )
                END IF
                FamilySource(2) = Comb
              ELSE
                CALL AccumulateIMDFamilySource &
                  ( nES, iES_2, ChargeSign, Loss, Dnu_0(iES_1), TB, Vacancies(iES_1), VB, &
                    DnuA, DnuB, VacancyA, VacancyB, UseDep, CurrentValue, .FALSE., &
                    Dnu_0_Coefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
              END IF
              AccInvFam         = AccInvFam + ABS( CurrentValue )
              Relaxation(iES_1) = Relaxation(iES_1) + DampA * InvWA
              Production(iES_1) = Production(iES_1) + ProdA * InvWA
              AccDampB          = AccDampB + DampB
              AccProdB          = AccProdB + ProdB
              AccNatE           = AccNatE  + ( EpA + EpB ) * CurrentValue
              AccInvE           = AccInvE  + ( EpA + EpB ) * ABS( CurrentValue )
            END DO
          END IF
          IF ( NeedMuonDestruction ) MuonDestruction(2) = MuonDestruction(2) + AccFam
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrcB  * InvWB
          Relaxation(iES_2)   = Relaxation(iES_2)   + AccDampB * InvWB
          Production(iES_2)   = Production(iES_2)   + AccProdB * InvWB
          SourceInventory(1)  = SourceInventory(1)  + AccInvFam
          SourceInventory(2)  = SourceInventory(2)  + AccInvFam
          ConservedSource(4)  = ConservedSource(4)  + AccNatE
          SourceInventory(4)  = SourceInventory(4)  + AccInvE
        END DO
      END DO
    END IF

    ! 5. Zeroth-angular-kernel flux damping and final family contraction
    DO iES = 1, nES
      AngularDamping(iES) = Relaxation(iES) + Sigma(iES)
      SourceFlux(:,iES)   = -AngularDamping(iES) * Flux(:,iES)
      DO iComponent = 1, 3
        ConservedSource(4+iComponent) = ConservedSource(4+iComponent) &
          + EnergyWeights(iES) * SourceFlux(iComponent,iES)
        SourceInventory(4+iComponent) = SourceInventory(4+iComponent) &
          + EnergyWeights(iES) * AngularDamping(iES) * ABS( Flux(iComponent,iES) )
      END DO
    END DO

    IF ( GroupFamilyValues ) THEN
      CALL FinalizeFamilySource &
        ( nES, Dnu_0, Dnu_0_Coefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
    END IF
    ConservedSource(1:3) = FamilySource
    Error = 0
  END SUBROUTINE ComputeCollisionSources


  SUBROUTINE ComputeCollisionSources_ProcessDiag &
    ( nE_G, nSpecies, Enabled, NumberWeights, EnergyWeights, &
      Dnu_0, Vacancies, Departures, Flux, Occupations, ActualVacancies, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      SigmaByProcess, SourceByProcess, SpectralSourceByProcess, Error )
    ! Host-only per-process diagnostic source breakdown for optional SandBox
    ! diagnostics (CollectProcessSources = .TRUE.). Excluded from GPU device code.
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)  :: NumberWeights(:), EnergyWeights(:)
    REAL(DP), INTENT(in)  :: Dnu_0(:), Vacancies(:), Departures(:)
    REAL(DP), INTENT(in)  :: Flux(:,:), Occupations(:), ActualVacancies(:)
    REAL(DP), INTENT(in)  :: Chi(:), Sigma(:)
    REAL(DP), INTENT(in)  :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(in)  :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(in)  :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(in)  :: SigmaByProcess(:,:)
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Gain, Loss, CurrentValue, IntegratedValue, DampValA, DampValB
    REAL(DP) :: InvWA, InvWB, EpA, EpB, EnergyFactor, ChargeSign, ProcessAngularOpacity
    REAL(DP) :: DnuA, DnuB, VacancyA, VacancyB, TB, VB, DepartureB
    INTEGER  :: nES, nFamilies, iES, iE1, iE2, iS, iS1, iS2, iChiral
    INTEGER  :: iScattering, iPairChannel, iFlavor, iProcess, iDiag, iES_1, iES_2, iFamily
    LOGICAL  :: IsPair, StB, UseDep

    SourceByProcess         = Zero
    SpectralSourceByProcess = Zero
    Error                   = 1
    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES       = nE_G * nSpecies
    nFamilies = nSpecies / 2
    IF ( SIZE( SpectralSourceByProcess, 1 ) /= 4 .OR. SIZE( SpectralSourceByProcess, 2 ) /= nES &
         .OR. SIZE( SpectralSourceByProcess, 3 ) /= nC ) RETURN

    ! 1. EmAb / EC
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nE_G
        iES = ( iS - 1 ) * nE_G + iE1
        SpectralSourceByProcess(1,iES,iC_EmAb) = -Chi(iES) * Departures(iES)
        IntegratedValue = -ChargeSign * NumberWeights(iES) * Chi(iES) * Departures(iES)
        SourceByProcess(iFamily,iC_EmAb) = SourceByProcess(iFamily,iC_EmAb) + IntegratedValue
        SourceByProcess(4,iC_EmAb)       = SourceByProcess(4,iC_EmAb) &
          + EnergyWeights(iES) * SpectralSourceByProcess(1,iES,iC_EmAb)
      END DO
    END DO

    ! 2. Within-species scattering
    DO iScattering = 1, nScatProcesses
      iProcess = ScatProcessIDOf(iScattering)
      IF ( .NOT. Enabled(iProcess) ) CYCLE
      iDiag = CollisionProcessIndexOf(iProcess)
      DO iS = 1, nSpecies
        DO iE2 = 1, nE_G - 1
          iES_2      = ( iS - 1 ) * nE_G + iE2
          DnuB       = Occupations(iES_2)
          VacancyB   = ActualVacancies(iES_2)
          TB         = Dnu_0(iES_2)
          VB         = Vacancies(iES_2)
          DepartureB = Departures(iES_2)
          StB        = InSterbenzInterval( DnuB, TB )
          InvWB      = One / NumberWeights(iES_2)
          EpB        = EnergyWeights(iES_2) * InvWB
          DO iE1 = iE2 + 1, nE_G
            iES_1    = ( iS - 1 ) * nE_G + iE1
            Gain     = ScatGain(iE1,iE2,iS,iScattering)
            Loss     = ScatLoss(iE1,iE2,iS,iScattering)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            DnuA     = Occupations(iES_1)
            VacancyA = ActualVacancies(iES_1)
            InvWA    = One / NumberWeights(iES_1)
            EpA      = EnergyWeights(iES_1) * InvWA
            UseDep   = StB .AND. InSterbenzInterval( DnuA, Dnu_0(iES_1) )
            CurrentValue = ComputeReactionCurrent( .FALSE., UseDep, Gain, Loss, Dnu_0(iES_1), TB, &
              Vacancies(iES_1), VB, DnuA, DnuB, VacancyA, VacancyB, Departures(iES_1), DepartureB )
            DampValA = ( Gain * DnuB + Loss * VacancyB ) * InvWA
            DampValB = ( Gain * VacancyA + Loss * DnuA ) * InvWB
            CALL RecordPairDiagnostics( .FALSE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, &
              InvWA, InvWB, EpA - EpB, DampValA, DampValB, EnergyWeights, Flux, &
              SourceByProcess, SpectralSourceByProcess )
          END DO
        END DO
      END DO
    END DO

    ! 3. Within-family pair
    DO iPairChannel = 1, nPairProcesses
      iProcess = PairProcessIDOf(iPairChannel)
      IF ( .NOT. Enabled(iProcess) ) CYCLE
      iDiag = CollisionProcessIndexOf(iProcess)
      DO iFamily = 1, nFamilies
        iS1 = 2 * iFamily - 1
        iS2 = 2 * iFamily
        DO iE2 = 1, nE_G
          iES_2      = ( iS2 - 1 ) * nE_G + iE2
          DnuB       = Occupations(iES_2)
          VacancyB   = ActualVacancies(iES_2)
          TB         = Dnu_0(iES_2)
          VB         = Vacancies(iES_2)
          DepartureB = Departures(iES_2)
          StB        = InSterbenzInterval( DnuB, TB )
          InvWB      = One / NumberWeights(iES_2)
          EpB        = EnergyWeights(iES_2) * InvWB
          DO iE1 = 1, nE_G
            iES_1    = ( iS1 - 1 ) * nE_G + iE1
            Gain     = PairGain(iE1,iE2,iFamily,iPairChannel)
            Loss     = PairLoss(iE1,iE2,iFamily,iPairChannel)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            DnuA     = Occupations(iES_1)
            VacancyA = ActualVacancies(iES_1)
            InvWA    = One / NumberWeights(iES_1)
            EpA      = EnergyWeights(iES_1) * InvWA
            UseDep   = StB .AND. InSterbenzInterval( DnuA, Dnu_0(iES_1) )
            CurrentValue = ComputeReactionCurrent( .TRUE., UseDep, Gain, Loss, Dnu_0(iES_1), TB, &
              Vacancies(iES_1), VB, DnuA, DnuB, VacancyA, VacancyB, Departures(iES_1), DepartureB )
            DampValA = ( Gain * VacancyB + Loss * DnuB ) * InvWA
            DampValB = ( Gain * VacancyA + Loss * DnuA ) * InvWB
            CALL RecordPairDiagnostics( .TRUE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, &
              InvWA, InvWB, EpA + EpB, DampValA, DampValB, EnergyWeights, Flux, &
              SourceByProcess, SpectralSourceByProcess )
          END DO
        END DO
      END DO
    END DO

    ! 4. Cross-family flavor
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
          iES_2      = ( iS2 - 1 ) * nE_G + iE2
          DnuB       = Occupations(iES_2)
          VacancyB   = ActualVacancies(iES_2)
          TB         = Dnu_0(iES_2)
          VB         = Vacancies(iES_2)
          DepartureB = Departures(iES_2)
          StB        = InSterbenzInterval( DnuB, TB )
          InvWB      = One / NumberWeights(iES_2)
          EpB        = EnergyWeights(iES_2) * InvWB
          DO iE1 = 1, nE_G
            iES_1    = ( iS1 - 1 ) * nE_G + iE1
            Gain     = FlavorGain(iE1,iE2,iChiral,iFlavor)
            Loss     = FlavorLoss(iE1,iE2,iChiral,iFlavor)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            DnuA     = Occupations(iES_1)
            VacancyA = ActualVacancies(iES_1)
            InvWA    = One / NumberWeights(iES_1)
            EpA      = EnergyWeights(iES_1) * InvWA
            UseDep = StB .AND. InSterbenzInterval( DnuA, Dnu_0(iES_1) )
            CurrentValue = ComputeReactionCurrent( IsPair, UseDep, Gain, Loss, Dnu_0(iES_1), TB, &
              Vacancies(iES_1), VB, DnuA, DnuB, VacancyA, VacancyB, Departures(iES_1), DepartureB )
            IF ( IsPair ) THEN
              DampValA = ( Gain * VacancyB + Loss * DnuB ) * InvWA
              DampValB = ( Gain * VacancyA + Loss * DnuA ) * InvWB
              EnergyFactor = EpA + EpB
            ELSE
              DampValA = ( Gain * DnuB + Loss * VacancyB ) * InvWA
              DampValB = ( Gain * VacancyA + Loss * DnuA ) * InvWB
              EnergyFactor = EpA - EpB
            END IF
            CALL RecordPairDiagnostics( IsPair, .TRUE., iDiag, iES_1, iES_2, ChargeSign, CurrentValue, &
              InvWA, InvWB, EnergyFactor, DampValA, DampValB, EnergyWeights, Flux, &
              SourceByProcess, SpectralSourceByProcess )
          END DO
        END DO
      END DO
    END DO

    ! 5. Flux damping by process
    DO iES = 1, nES
      DO iDiag = 1, nC
        ProcessAngularOpacity = SigmaByProcess(iES,iDiag)
        IF ( iDiag == iC_EmAb ) ProcessAngularOpacity = ProcessAngularOpacity + Chi(iES)
        SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
          - EnergyWeights(iES) * ProcessAngularOpacity * Flux(:,iES)
        SpectralSourceByProcess(2:4,iES,iDiag) = &
          SpectralSourceByProcess(2:4,iES,iDiag) - ProcessAngularOpacity * Flux(:,iES)
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeCollisionSources_ProcessDiag


  PURE SUBROUTINE RecordPairDiagnostics &
    ( IsPair, IsFlavor, iDiag, iES_1, iES_2, ChargeSign, CurrentValue, InvWA, InvWB, &
      EnergyFactor, DampValA, DampValB, EnergyWeights, Flux, &
      SourceByProcess, SpectralSourceByProcess )
    ! Host-only per-process diagnostic accumulation (only executed on accepted stage).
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
    CALL ComputeMinerboPressureIncrement_Scalar( DnuOld, InuOld_Ortho, dDnu, dInu_Ortho, PressureInc, Error, &
                                               DnuNew_Option=Dnu_Option, InuNew_Ortho_Option=Inu_Ortho_Option )
    IF ( Error /= 0 ) RETURN

    Beta                   = BetaOld + dBeta
    AlphaVal               = Beta(1) * dInu_Ortho(1) + Beta(2) * dInu_Ortho(2) + Beta(3) * dInu_Ortho(3) &
                           + dBeta(1) * InuOld_Ortho(1) + dBeta(2) * InuOld_Ortho(2) + dBeta(3) * InuOld_Ortho(3)
    KappaVal(1) = PressureInc(1,1) * Beta(1) + PressureInc(1,2) * Beta(2) + PressureInc(1,3) * Beta(3) &
                + OldP(1,1) * dBeta(1) + OldP(1,2) * dBeta(2) + OldP(1,3) * dBeta(3)
    KappaVal(2) = PressureInc(2,1) * Beta(1) + PressureInc(2,2) * Beta(2) + PressureInc(2,3) * Beta(3) &
                + OldP(2,1) * dBeta(1) + OldP(2,2) * dBeta(2) + OldP(2,3) * dBeta(3)
    KappaVal(3) = PressureInc(3,1) * Beta(1) + PressureInc(3,2) * Beta(2) + PressureInc(3,3) * Beta(3) &
                + OldP(3,1) * dBeta(1) + OldP(3,2) * dBeta(2) + OldP(3,3) * dBeta(3)
    ConservedIncrement(1)     = dDnu + AlphaVal
    ConservedIncrement(2:4)   = dInu_Ortho + KappaVal
    ExchangeIncrement(1)   = dDnu + Two * AlphaVal
    ExchangeIncrement(2:4) = ConservedIncrement(2:4) + Beta * dDnu + dBeta * DnuOld
    FrameRemainder(1)      = ( dBeta(1) * InuOld_Ortho(1) + dBeta(2) * InuOld_Ortho(2) + dBeta(3) * InuOld_Ortho(3) ) &
                           - ( Beta(1) * KappaVal(1) + Beta(2) * KappaVal(2) + Beta(3) * KappaVal(3) )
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
    FluxDot              = Beta(1) * Inu_Ortho(1) + Beta(2) * Inu_Ortho(2) + Beta(3) * Inu_Ortho(3)
    ConservedMoments(1)  = Dnu + FluxDot
    ConservedMoments(2)  = Inu_Ortho(1) + Pressure(1,1) * Beta(1) + Pressure(1,2) * Beta(2) + Pressure(1,3) * Beta(3)
    ConservedMoments(3)  = Inu_Ortho(2) + Pressure(2,1) * Beta(1) + Pressure(2,2) * Beta(2) + Pressure(2,3) * Beta(3)
    ConservedMoments(4)  = Inu_Ortho(3) + Pressure(3,1) * Beta(1) + Pressure(3,2) * Beta(2) + Pressure(3,3) * Beta(3)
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
                            ConservationAbsoluteFloor, TestStatus, Error )
  END SUBROUTINE CheckConservation



  SUBROUTINE ComputeAcceptanceNorm( nVal, Weights, Values, Divisors, UseUnitDivisors, NormValue, Error )
    ! sec:acceptanceexact: streaming scaled-L2 norm sqrt(sum_i W_i*(Val_i/Div_i)^2)
    ! with explicit-shape arrays and zero local stack arrays.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nVal
    REAL(DP), INTENT(in)  :: Weights(nVal), Values(nVal), Divisors(nVal)
    LOGICAL,  INTENT(in)  :: UseUnitDivisors
    REAL(DP), INTENT(out) :: NormValue
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: LargestEntry, Term, SumSq
    INTEGER  :: iVal

    Error     = 1
    NormValue = Zero
    IF ( nVal < 1 ) RETURN

    LargestEntry = Zero
    DO iVal = 1, nVal
      IF ( Weights(iVal) <= Zero ) RETURN
      IF ( UseUnitDivisors ) THEN
        Term = ABS( SQRT( Weights(iVal) ) * Values(iVal) )
      ELSE
        IF ( Divisors(iVal) <= Zero ) RETURN
        Term = ABS( ( SQRT( Weights(iVal) ) * Values(iVal) ) / Divisors(iVal) )
      END IF
      IF ( Term > LargestEntry ) LargestEntry = Term
    END DO
    IF ( LargestEntry == Zero ) THEN
      Error = 0
      RETURN
    END IF

    SumSq = Zero
    DO iVal = 1, nVal
      IF ( UseUnitDivisors ) THEN
        Term = ( SQRT( Weights(iVal) ) * Values(iVal) ) / LargestEntry
      ELSE
        Term = ( ( SQRT( Weights(iVal) ) * Values(iVal) ) / Divisors(iVal) ) / LargestEntry
      END IF
      SumSq = SumSq + Term * Term
    END DO
    NormValue = LargestEntry * SQRT( SumSq )
    Error     = 0
  END SUBROUTINE ComputeAcceptanceNorm


  SUBROUTINE CompareAcceptance( Val, ScaleValue, Tolerance, FloorValue, AbsoluteFloor, TestStatus, Error )
    ! sec:acceptanceexact: |Val| < MAX(Tolerance * MAX(ScaleValue, FloorValue), AbsoluteFloor).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Val, ScaleValue, Tolerance, FloorValue, AbsoluteFloor
    INTEGER,  INTENT(out) :: TestStatus, Error

    REAL(DP) :: Denom

    Error      = 1
    TestStatus = 0
    IF ( .NOT. IsFiniteDP( Val ) .OR. .NOT. IsFiniteDP( ScaleValue ) &
         .OR. .NOT. IsFiniteDP( Tolerance ) .OR. .NOT. IsFiniteDP( FloorValue ) &
         .OR. .NOT. IsFiniteDP( AbsoluteFloor ) ) RETURN
    IF ( MIN( ScaleValue, FloorValue, AbsoluteFloor ) < Zero .OR. Tolerance <= Zero ) RETURN

    TestStatus = 2
    Error      = 0
    IF ( Val == Zero ) THEN
      TestStatus = 1
      RETURN
    END IF
    Denom = MAX( ScaleValue, FloorValue )
    IF ( Denom == Zero .AND. AbsoluteFloor == Zero ) RETURN
    IF ( ABS( Val ) < MAX( Tolerance * Denom, AbsoluteFloor ) ) TestStatus = 1
  END SUBROUTINE CompareAcceptance


  SUBROUTINE ComputeInitialRadiationNorm &
    ( nE_G, nSpecies, NumberWeights, InitialResidual, InitialDamping, InitialRadiationNorm, Error )
    ! sec:acceptanceexact: freeze N_s^in = max_j || sqrt(W)*R_j/d_j || per species
    ! in contiguous node passes (computing sqrt(W) once per pass, zero stride-4 slices).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    REAL(DP), INTENT(in)  :: NumberWeights(nE_G*nSpecies)
    REAL(DP), INTENT(in)  :: InitialResidual(4,nE_G*nSpecies), InitialDamping(4,nE_G*nSpecies)
    REAL(DP), INTENT(out) :: InitialRadiationNorm(6)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: MaxVal(4), SumSq(4), SqrtW, Term, NormValue
    INTEGER  :: nES, iS, iField, iFirst, iLast, iES

    Error                = 1
    InitialRadiationNorm = Zero
    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES = nE_G * nSpecies

    DO iS = 1, nSpecies
      iFirst = ( iS - 1 ) * nE_G + 1
      iLast  = iS * nE_G
      MaxVal = Zero
      DO iES = iFirst, iLast
        IF ( .NOT. IsFiniteDP( NumberWeights(iES) ) .OR. NumberWeights(iES) <= Zero ) RETURN
        SqrtW = SQRT( NumberWeights(iES) )
        DO iField = 1, 4
          IF ( .NOT. IsFiniteDP( InitialDamping(iField,iES) ) .OR. InitialDamping(iField,iES) < One ) RETURN
          Term = ABS( ( SqrtW * InitialResidual(iField,iES) ) / InitialDamping(iField,iES) )
          IF ( Term > MaxVal(iField) ) MaxVal(iField) = Term
        END DO
      END DO
      SumSq = Zero
      DO iES = iFirst, iLast
        SqrtW = SQRT( NumberWeights(iES) )
        DO iField = 1, 4
          IF ( MaxVal(iField) == Zero ) CYCLE
          Term = ( ( SqrtW * InitialResidual(iField,iES) ) / InitialDamping(iField,iES) ) / MaxVal(iField)
          SumSq(iField) = SumSq(iField) + Term * Term
        END DO
      END DO
      DO iField = 1, 4
        NormValue = MaxVal(iField) * SQRT( SumSq(iField) )
        IF ( NormValue > InitialRadiationNorm(iS) ) InitialRadiationNorm(iS) = NormValue
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeInitialRadiationNorm


  SUBROUTINE CheckAcceptance_TwoMoment_OrderV &
    ( nE_G, nSpecies, Cap, NumberWeights, EnergyWeights, InitialRadiationNorm, &
      Occupations, Flux, Beta, Composition, IncomingComposition, ActiveComposition, &
      RadiationResidual, Conservation, TauConservation, MatterSource, &
      ConservationInventory, MatterSourceInventory, Damping, Rtol, SourceTolerance, &
      Accepted, RadiationTest, ConservationTest, SourceTest, &
      RadiationNorm, SpeciesScale, ConservationResidual, ConservationScale, &
      SourceResidual, SourceScaleOut, Error )
    ! sec:acceptanceexact: check radiation R (Rtol), conservation H (128*eps roundoff),
    ! and matter G (SourceTolerance). Uses contiguous explicit-shape sweeps and scales
    ! matter energy/momentum source residuals consistently with both the incremental
    ! exchange inventory and the local radiation energy density scale sum_i W3_i Dnu_i
    ! (matching composition scaling and RadiationTest; conservation H remains exact roundoff).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    REAL(DP), INTENT(in)  :: Cap, NumberWeights(nE_G*nSpecies), EnergyWeights(nE_G*nSpecies), InitialRadiationNorm(6)
    REAL(DP), INTENT(in)  :: Occupations(nE_G*nSpecies), Flux(3,nE_G*nSpecies), Beta(3), Composition(2), IncomingComposition(2)
    LOGICAL,  INTENT(in)  :: ActiveComposition(2)
    REAL(DP), INTENT(in)  :: RadiationResidual(4,nE_G*nSpecies), Conservation(6), TauConservation, MatterSource(6)
    REAL(DP), INTENT(in)  :: ConservationInventory(7), MatterSourceInventory(7)
    REAL(DP), INTENT(in)  :: Damping(4,nE_G*nSpecies), Rtol, SourceTolerance
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: RadiationTest(4,6), ConservationTest(7), SourceTest(7), Error
    REAL(DP), INTENT(out) :: RadiationNorm(4,6), SpeciesScale(6)
    REAL(DP), INTENT(out) :: ConservationResidual(7), ConservationScale(7)
    REAL(DP), INTENT(out) :: SourceResidual(7), SourceScaleOut(7)

    REAL(DP) :: HFull(7), GFull(7), SourceScale(7), DnuNorm, MomentumScale, RadEnergyScale
    REAL(DP) :: MaxDnu, SumSqDnu, MaxRes(4), SumSqRes(4), SqrtW, Term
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

    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES       = nE_G * nSpecies
    nFamilies = nSpecies / 2
    nMoments  = nFamilies + 4

    IF ( Rtol <= Zero .OR. SourceTolerance <= Zero .OR. .NOT. ( ComputeFluxNorm_Scalar( Beta ) < One ) ) RETURN
    IF ( ActiveComposition(2) .AND. nFamilies < 2 ) RETURN

    RadEnergyScale = Zero
    DO iES = 1, nES
      IF ( NumberWeights(iES) <= Zero ) RETURN
      IF ( Occupations(iES) < Zero .OR. Occupations(iES) > Cap ) RETURN
      IF ( ANY( ABS( Flux(:,iES) ) > Occupations(iES) ) ) RETURN
      IF ( .NOT. ( ComputeFluxNorm_Scalar( Flux(:,iES) ) <= Occupations(iES) ) ) RETURN
      IF ( ANY( Damping(:,iES) < One ) ) RETURN
      RadEnergyScale = RadEnergyScale + EnergyWeights(iES) * Occupations(iES)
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

    DO iS = 1, nSpecies
      iFirst   = ( iS - 1 ) * nE_G + 1
      iLast    = iS * nE_G
      MaxDnu   = Zero
      MaxRes   = Zero
      DO iES = iFirst, iLast
        SqrtW = SQRT( NumberWeights(iES) )
        Term  = ABS( SqrtW * Occupations(iES) )
        IF ( Term > MaxDnu ) MaxDnu = Term
        DO iField = 1, 4
          Term = ABS( ( SqrtW * RadiationResidual(iField,iES) ) / Damping(iField,iES) )
          IF ( Term > MaxRes(iField) ) MaxRes(iField) = Term
        END DO
      END DO
      SumSqDnu = Zero
      SumSqRes = Zero
      DO iES = iFirst, iLast
        SqrtW = SQRT( NumberWeights(iES) )
        IF ( MaxDnu > Zero ) THEN
          Term     = ( SqrtW * Occupations(iES) ) / MaxDnu
          SumSqDnu = SumSqDnu + Term * Term
        END IF
        DO iField = 1, 4
          IF ( MaxRes(iField) == Zero ) CYCLE
          Term = ( ( SqrtW * RadiationResidual(iField,iES) ) / Damping(iField,iES) ) / MaxRes(iField)
          SumSqRes(iField) = SumSqRes(iField) + Term * Term
        END DO
      END DO
      DnuNorm          = MaxDnu * SQRT( SumSqDnu )
      SpeciesScale(iS) = MAX( DnuNorm, InitialNormScaleFraction * InitialRadiationNorm(iS) )
      DO iField = 1, 4
        RadiationNorm(iField,iS) = MaxRes(iField) * SQRT( SumSqRes(iField) )
        CALL CompareAcceptance( RadiationNorm(iField,iS), SpeciesScale(iS), &
                                Rtol, Zero, Zero, RadiationTest(iField,iS), Error )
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
    SourceScale(4) = MAX( SourceScale(4), RadEnergyScale )
    MomentumScale  = MAXVAL( SourceScale(5:7) )
    IF ( MomentumScale > Zero ) THEN
      CALL VectorNorm2_Kernel( 3, SourceScale(5:7) / MomentumScale, 1, DnuNorm )
      MomentumScale = MomentumScale * DnuNorm
    END IF
    SourceScale(5:7) = MAX( MomentumScale, RadEnergyScale )
    SourceScaleOut   = SourceScale

    DO iRow = 1, 7
      IF ( iRow == 3 ) CYCLE
      IF ( iRow <= 2 ) THEN
        IF ( iRow > nFamilies .OR. .NOT. ActiveComposition(iRow) ) CYCLE
      END IF
      CALL CompareAcceptance( GFull(iRow), SourceScale(iRow), SourceTolerance, SQRT( TINY( One ) ), &
                              Zero, SourceTest(iRow), Error )
      IF ( Error /= 0 ) RETURN
    END DO

    Error    = 0
    Accepted = .NOT. ( ANY( RadiationTest == 2 ) &
      .OR. ANY( ConservationTest == 2 ) .OR. ANY( SourceTest == 2 ) )
  END SUBROUTINE CheckAcceptance_TwoMoment_OrderV

END MODULE TwoMoment_BalancedCollisionModule_OrderV
