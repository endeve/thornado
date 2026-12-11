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
    iMatterV1 = 4, iMatterV2 = 5, iMatterV3 = 6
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

  ! sec:acceptanceexact binary64 conservation roundoff allowance (128 * EPSILON(1))
  ! and exact-zero inventory floor in native residual units.
  REAL(DP), PARAMETER :: ConservationRoundoffFactor = 128.0_DP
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
  PUBLIC :: ComputeCollisionSources, ComputeCollisionSources_Node, ComputeCollisionSources_ProcessDiag
  PUBLIC :: ComputeMovingIncrement, ComputeMovingMoments
  PUBLIC :: CheckConservation, ComputeAcceptanceNorm, CompareAcceptance, InitialNormScaleFraction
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
    ( IsPair, PreserveGain, EqIsZero, InputGain, InputLoss, &
      Dnu_0, OneMinusDnu_0, Gain, Loss, Error )
    ! Design eq:processbalance: preserve one canonical microscopic rate and
    ! compute the opposite rate from Dnu_0/OneMinusDnu_0 without overflow.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)  :: IsPair, PreserveGain, EqIsZero(2)
    REAL(DP), INTENT(in)  :: InputGain, InputLoss, Dnu_0(2), OneMinusDnu_0(2)
    REAL(DP), INTENT(out) :: Gain, Loss
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: InputRate, F1, F2, LargeF, SmallF, Num, Den, OneMinusRatio, Prod, Val

    Gain  = Zero
    Loss  = Zero
    Error = 1
    IF ( MIN( InputGain, InputLoss, MINVAL( Dnu_0 ), MINVAL( OneMinusDnu_0 ) ) < Zero ) RETURN
    IF ( MAXVAL( Dnu_0 ) > One .OR. MAXVAL( OneMinusDnu_0 ) > One ) RETURN
    IF ( IsPair .AND. PreserveGain ) RETURN
    IF ( ANY( EqIsZero .AND. Dnu_0 /= Zero ) ) RETURN

    Error = 4
    IF ( ANY( OneMinusDnu_0 <= Zero ) ) RETURN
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
    IF ( ANY( EqIsZero ) ) THEN
      IF ( IsPair .OR. ( EqIsZero(1) .AND. .NOT. EqIsZero(2) ) ) Gain = Zero
      IF ( ( .NOT. IsPair ) .AND. EqIsZero(2) .AND. .NOT. EqIsZero(1) ) Loss = Zero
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
      F1     = Dnu_0(1) / OneMinusDnu_0(1)
      F2     = Dnu_0(2) / OneMinusDnu_0(2)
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
      InputRate     = InputGain
      Num           = Dnu_0(2)
      Den           = Dnu_0(1)
      OneMinusRatio = OneMinusDnu_0(1) / OneMinusDnu_0(2)
    ELSE
      InputRate     = InputLoss
      Num           = Dnu_0(1)
      Den           = Dnu_0(2)
      OneMinusRatio = OneMinusDnu_0(2) / OneMinusDnu_0(1)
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
    IF ( OneMinusRatio > One ) THEN
      IF ( Val > HUGE( One ) / OneMinusRatio ) RETURN
    END IF
    Val = Val * OneMinusRatio
    IF ( PreserveGain ) THEN
      Loss = Val
    ELSE
      Gain = Val
    END IF
    Error = 0
  END SUBROUTINE BalanceReactionPair


  PURE SUBROUTINE BalanceEmissionCoefficient( nFactors, EmissionFactors, Dnu_0_Val, EqIsZero, Chi, Error )
    ! Canonical EmAb/EC normalization: Chi = PRODUCT(EmissionFactors) / Dnu_0_Val.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nFactors
    REAL(DP), INTENT(in)  :: EmissionFactors(nFactors), Dnu_0_Val
    LOGICAL,  INTENT(in)  :: EqIsZero
    REAL(DP), INTENT(out) :: Chi
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Emissivity
    INTEGER  :: iFactor

    Chi   = Zero
    Error = 1
    IF ( nFactors < 1 ) RETURN
    IF ( .NOT. IsFiniteDP( Dnu_0_Val ) ) RETURN
    IF ( Dnu_0_Val < Zero .OR. Dnu_0_Val > One ) RETURN
    DO iFactor = 1, nFactors
      IF ( .NOT. IsFiniteDP( EmissionFactors(iFactor) ) .OR. EmissionFactors(iFactor) < Zero ) RETURN
    END DO

    Error = 4
    IF ( EqIsZero ) THEN
      IF ( Dnu_0_Val /= Zero ) RETURN
      DO iFactor = 1, nFactors
        IF ( EmissionFactors(iFactor) == Zero ) THEN
          Error = 0
          RETURN
        END IF
      END DO
      RETURN
    END IF
    IF ( Dnu_0_Val == Zero ) RETURN

    Emissivity = One
    DO iFactor = 1, nFactors
      Emissivity = Emissivity * EmissionFactors(iFactor)
    END DO
    Chi   = Emissivity / Dnu_0_Val
    Error = 0
  END SUBROUTINE BalanceEmissionCoefficient


  PURE LOGICAL FUNCTION InSterbenzInterval( Dnu_Val, Dnu_0_Val )
    ! Exact Sterbenz factor-2 neighborhood around Dnu_0_Val where Dnu_Val - Dnu_0_Val is exact.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Dnu_Val, Dnu_0_Val
    InSterbenzInterval = ( Dnu_Val > Zero ) .AND. ( Dnu_0_Val > Zero ) &
      .AND. ( Dnu_Val >= Half * Dnu_0_Val ) .AND. ( Dnu_0_Val >= Half * Dnu_Val )
  END FUNCTION InSterbenzInterval


  PURE REAL(DP) FUNCTION ComputeReactionCurrent &
    ( IsPair, UseSterbenz, Gain, Loss, Dnu_0_1, Dnu_0_2, OneMinusDnu_0_1, OneMinusDnu_0_2, &
      Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_Eq_1, dDnu_Eq_2 ) RESULT( CurrentValue )
    ! Scalar two-node collision current in ordinary REAL(DP) (zero temporary arrays):
    ! uses the exact-zero six-term dDnu_Eq polynomial inside Sterbenz's factor-2
    ! interval, and the cancellation-free physical population form outside it.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in) :: IsPair, UseSterbenz
    REAL(DP), INTENT(in) :: Gain, Loss, Dnu_0_1, Dnu_0_2, OneMinusDnu_0_1, OneMinusDnu_0_2
    REAL(DP), INTENT(in) :: Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_Eq_1, dDnu_Eq_2

    IF ( UseSterbenz ) THEN
      IF ( IsPair ) THEN
        CurrentValue = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                       + ( -( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 ) - ( Loss * Dnu_0_1 * dDnu_Eq_2 ) ) ) &
                       + ( Gain * dDnu_Eq_1 * dDnu_Eq_2 - Loss * dDnu_Eq_1 * dDnu_Eq_2 )
      ELSE
        CurrentValue = ( ( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 + Loss * Dnu_0_1 * dDnu_Eq_2 ) &
                       + ( -( Gain * Dnu_0_2 * dDnu_Eq_1 ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_1 ) ) ) &
                       + ( -( Gain * dDnu_Eq_1 * dDnu_Eq_2 ) + Loss * dDnu_Eq_1 * dDnu_Eq_2 )
      END IF
    ELSE
      IF ( IsPair ) THEN
        CurrentValue = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
      ELSE
        CurrentValue = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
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
    REAL(DP) :: Sum_Tmp

    Sum_Tmp = SourceSum + Contribution
    IF ( ABS( SourceSum ) >= ABS( Contribution ) ) THEN
      SourceCorrection = SourceCorrection + ( ( SourceSum - Sum_Tmp ) + Contribution )
    ELSE
      SourceCorrection = SourceCorrection + ( ( Contribution - Sum_Tmp ) + SourceSum )
    END IF
    SourceSum = Sum_Tmp
  END SUBROUTINE AccumulateFamilySource


  PURE SUBROUTINE AccumulateEmissionFamilySource &
    ( nES, iES, iFamily, Weight, Chi, Dnu_0_Val, Dnu_Val, dDnu_Eq_Val, &
      Dnu_0_Coeff, CoeffCorr, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for EmAb/EC.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nES, iES, iFamily
    REAL(DP), INTENT(in)    :: Weight, Chi, Dnu_0_Val, Dnu_Val, dDnu_Eq_Val
    REAL(DP), INTENT(inout) :: Dnu_0_Coeff(3,nES), CoeffCorr(3,nES)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    ! Use explicit literal family indices (1, 2, 3) rather than dynamic
    ! FamilySource(iFamily) indexing to avoid CCE 21.0.4 AMDGPU PromoteAlloca
    ! unsigned-shift offset miscompilation on small local arrays.
    IF ( InSterbenzInterval( Dnu_Val, Dnu_0_Val ) ) THEN
      IF ( iFamily == 1 ) THEN
        CALL AccumulateFamilySource( ( -Weight * Chi ) * dDnu_Eq_Val, FamilySource(1), SourceCorrections(1) )
      ELSE IF ( iFamily == 2 ) THEN
        CALL AccumulateFamilySource( ( -Weight * Chi ) * dDnu_Eq_Val, FamilySource(2), SourceCorrections(2) )
      ELSE
        CALL AccumulateFamilySource( ( -Weight * Chi ) * dDnu_Eq_Val, FamilySource(3), SourceCorrections(3) )
      END IF
    ELSE
      IF ( iFamily == 1 ) THEN
        CALL AccumulateFamilySource( Weight * Chi, Dnu_0_Coeff(1,iES), CoeffCorr(1,iES) )
        CALL AccumulateFamilySource( ( -Weight * Chi ) * Dnu_Val, FamilySource(1), SourceCorrections(1) )
      ELSE IF ( iFamily == 2 ) THEN
        CALL AccumulateFamilySource( Weight * Chi, Dnu_0_Coeff(2,iES), CoeffCorr(2,iES) )
        CALL AccumulateFamilySource( ( -Weight * Chi ) * Dnu_Val, FamilySource(2), SourceCorrections(2) )
      ELSE
        CALL AccumulateFamilySource( Weight * Chi, Dnu_0_Coeff(3,iES), CoeffCorr(3,iES) )
        CALL AccumulateFamilySource( ( -Weight * Chi ) * Dnu_Val, FamilySource(3), SourceCorrections(3) )
      END IF
    END IF
  END SUBROUTINE AccumulateEmissionFamilySource


  PURE SUBROUTINE AccumulateIMDFamilySource &
    ( nES, SecondNode, ChargeSign, Loss, Dnu_0_1, Dnu_0_2, OneMinusDnu_0_1, OneMinusDnu_0_2, &
      Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, UseSterbenz, CurrentValue, PreserveProduction, &
      Dnu_0_Coeff, CoeffCorr, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for IMD: factors Dnu_0_2 into Dnu_0_Coeff
    ! under standard normalization when outside Sterbenz's interval and in range.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nES, SecondNode
    REAL(DP), INTENT(in)    :: ChargeSign, Loss, Dnu_0_1, Dnu_0_2, OneMinusDnu_0_1, OneMinusDnu_0_2
    REAL(DP), INTENT(in)    :: Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, CurrentValue
    LOGICAL,  INTENT(in)    :: UseSterbenz, PreserveProduction
    REAL(DP), INTENT(inout) :: Dnu_0_Coeff(3,nES), CoeffCorr(3,nES)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    REAL(DP) :: ProdCoeff, AbsCurr
    LOGICAL  :: FactorProd

    FactorProd = .FALSE.
    IF ( ( .NOT. PreserveProduction ) .AND. ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
         .AND. ( Dnu_0_1 > Zero ) .AND. ( Dnu_0_2 > Zero ) &
         .AND. ( OneMinusDnu_0_1 > Zero ) .AND. ( OneMinusDnu_0_2 > Zero ) ) THEN
      IF ( Loss >= TINY( Loss ) / Dnu_0_1 ) THEN
        ProdCoeff = Loss * Dnu_0_1
        IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_1 ) THEN
          ProdCoeff = ProdCoeff / OneMinusDnu_0_1
          IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_2 ) THEN
            ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_2 ) * OneMinusDnu_1 ) * OneMinusDnu_2
            FactorProd = .TRUE.
          END IF
        END IF
      END IF
    END IF

    IF ( FactorProd ) THEN
      AbsCurr = ( -Loss * Dnu_1 ) * Dnu_2
      CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, Dnu_0_Coeff(1,SecondNode), CoeffCorr(1,SecondNode) )
      CALL AccumulateFamilySource(  ChargeSign * AbsCurr,   FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, Dnu_0_Coeff(2,SecondNode), CoeffCorr(2,SecondNode) )
      CALL AccumulateFamilySource( -ChargeSign * AbsCurr,   FamilySource(2), SourceCorrections(2) )
    ELSE
      CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource(2), SourceCorrections(2) )
    END IF
  END SUBROUTINE AccumulateIMDFamilySource


  PURE SUBROUTINE FinalizeFamilySource &
    ( nES, Dnu_0, Dnu_0_Coeff, CoeffCorr, FamilySource, SourceCorrections )
    ! Complete per-node Dnu_0_Coeff sums before multiplying by Dnu_0(iES).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nES
    REAL(DP), INTENT(in)    :: Dnu_0(nES), Dnu_0_Coeff(3,nES), CoeffCorr(3,nES)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)
    INTEGER :: iES, iFamily

    DO iES = 1, nES
      DO iFamily = 1, 3
        CALL AccumulateFamilySource &
          ( Dnu_0(iES) * ( Dnu_0_Coeff(iFamily,iES) + CoeffCorr(iFamily,iES) ), &
            FamilySource(iFamily), SourceCorrections(iFamily) )
      END DO
    END DO
    FamilySource      = FamilySource + SourceCorrections
    SourceCorrections = Zero
  END SUBROUTINE FinalizeFamilySource



  SUBROUTINE ComputeCollisionSources &
    ( nE_G, nSpecies, Enabled, W2_Node, W3_Node, &
      Dnu_0, OneMinusDnu_0, dDnu_Eq, Inu, Dnu, OneMinusDnu, &
      Chi, Sigma, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, FlavorGain, FlavorLoss, &
      PreserveIMDProduction, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      NeedMuonDestruction, &
      Dnu_0_Coeff, CoeffCorr, &
      InvW2_Node, NodeEnergy, InSterbenz, &
      SourceNumber, SourceFlux, FamilySource, Prod, Relax, AngDamp, &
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
    REAL(DP), INTENT(in)    :: W2_Node(nE_G*nSpecies), W3_Node(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G*nSpecies), OneMinusDnu_0(nE_G*nSpecies), dDnu_Eq(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: Inu(3,nE_G*nSpecies), Dnu(nE_G*nSpecies), OneMinusDnu(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: Chi(nE_G*nSpecies), Sigma(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: TotalScatGain(nE_G,nE_G,nSpecies), TotalScatLoss(nE_G,nE_G,nSpecies)
    REAL(DP), INTENT(in)    :: TotalPairGain(nE_G,nE_G,nSpecies/2), TotalPairLoss(nE_G,nE_G,nSpecies/2)
    REAL(DP), INTENT(in)    :: TotalFlavScatGain(nE_G,nE_G,2), TotalFlavScatLoss(nE_G,nE_G,2)
    REAL(DP), INTENT(in)    :: FlavorGain(nE_G,nE_G,2,nFlavProcesses), FlavorLoss(nE_G,nE_G,2,nFlavProcesses)
    LOGICAL,  INTENT(in)    :: PreserveIMDProduction, HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(in)    :: NeedMuonDestruction
    REAL(DP), INTENT(inout) :: Dnu_0_Coeff(3,nE_G*nSpecies), CoeffCorr(3,nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: InvW2_Node(nE_G*nSpecies), NodeEnergy(nE_G*nSpecies)
    LOGICAL,  INTENT(out)   :: InSterbenz(nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: SourceNumber(nE_G*nSpecies), SourceFlux(3,nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: FamilySource(3), ConservedSource(7)
    REAL(DP), INTENT(out)   :: Prod(nE_G*nSpecies), Relax(nE_G*nSpecies), AngDamp(nE_G*nSpecies)
    REAL(DP), INTENT(out)   :: SourceInventory(7), MuonDestruction(2)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: FamilyCorrection(3), Gain, Loss, CurrentValue, IntegratedValue
    REAL(DP) :: Prod_1, Prod_2, Damp_1, Damp_2, InvW_1, InvW_2, E_1, E_2
    REAL(DP) :: ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2
    REAL(DP) :: Dnu_0_1, Dnu_0_2, OneMinusDnu_0_1, OneMinusDnu_0_2, dDnu_Eq_1, dDnu_Eq_2
    REAL(DP) :: AccSrc_2, AccDamp_2, AccProd_2, AccNatE, AccInvE, AccMuonDest, AccInvFam
    REAL(DP) :: dS_e, dS_m, Sum_Tmp, AccLFE, AccLFC, RowCurr
    INTEGER  :: nES, nFamilies, iES, iE1, iE2, iS, iS1, iS2, iChiral, iOff1
    INTEGER  :: iES_1, iES_2, iFamily, iComponent
    LOGICAL  :: GroupFamilyValues, AnyEnabled, InSterbenz_2, UseSterbenz, BadCoeff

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
      IF ( W2_Node(iES) <= Zero .OR. W3_Node(iES) <= Zero ) RETURN
      IF ( Chi(iES) < Zero .OR. Sigma(iES) < Zero ) RETURN
      IF ( Dnu_0(iES) < Zero .OR. Dnu_0(iES) > One &
           .OR. OneMinusDnu_0(iES) < Zero .OR. OneMinusDnu_0(iES) > One ) RETURN
      IF ( AnyEnabled ) THEN
        IF ( Dnu(iES) < Zero .OR. Dnu(iES) > One &
             .OR. OneMinusDnu(iES) < Zero .OR. OneMinusDnu(iES) > One ) RETURN
      END IF
      InvW2_Node(iES) = One / W2_Node(iES)
      NodeEnergy(iES) = W3_Node(iES) * InvW2_Node(iES)
      InSterbenz(iES) = InSterbenzInterval( Dnu(iES), Dnu_0(iES) )
    END DO

    GroupFamilyValues = Enabled(iProc_IMD)
    IF ( GroupFamilyValues ) THEN
      DO iES = 1, nES
        Dnu_0_Coeff(:,iES) = Zero
        CoeffCorr(:,iES)   = Zero
      END DO
      FamilyCorrection = Zero
    END IF

    ! 1. EmAb / EC number relaxation and initial damping
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nE_G
        iES               = ( iS - 1 ) * nE_G + iE1
        Prod(iES)         = Chi(iES) * Dnu_0(iES)
        Relax(iES)        = Chi(iES)
        SourceNumber(iES) = -Chi(iES) * dDnu_Eq(iES)

        IF ( NeedMuonDestruction .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
          MuonDestruction(1) = MuonDestruction(1) &
            + W2_Node(iES) * ( Chi(iES) * Dnu_0(iES) ) * OneMinusDnu(iES)
        END IF

        IntegratedValue = -ChargeSign * W2_Node(iES) * Chi(iES) * dDnu_Eq(iES)
        IF ( GroupFamilyValues ) THEN
          CALL AccumulateEmissionFamilySource &
            ( nES, iES, iFamily, ChargeSign * W2_Node(iES), Chi(iES), &
              Dnu_0(iES), Dnu(iES), dDnu_Eq(iES), &
              Dnu_0_Coeff, CoeffCorr, FamilySource, FamilyCorrection )
        ELSE
          FamilySource(iFamily) = FamilySource(iFamily) + IntegratedValue
        END IF
        SourceInventory(iFamily) = SourceInventory(iFamily) + ABS( IntegratedValue )
        ConservedSource(4)       = ConservedSource(4) + W3_Node(iES) * SourceNumber(iES)
        SourceInventory(4)       = SourceInventory(4) + W3_Node(iES) * Chi(iES) * ABS( dDnu_Eq(iES) )
      END DO
    END DO

    ! 2. Within-species scattering: combined NNS + NES + NMS (iE1 > iE2)
    IF ( HasAnyScat ) THEN
      BadCoeff = .FALSE.
      DO iS = 1, nSpecies
        iOff1 = ( iS - 1 ) * nE_G
        DO iE2 = 1, nE_G - 1
          iES_2           = iOff1 + iE2
          Dnu_2           = Dnu(iES_2)
          OneMinusDnu_2   = OneMinusDnu(iES_2)
          Dnu_0_2         = Dnu_0(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2)
          dDnu_Eq_2       = dDnu_Eq(iES_2)
          InSterbenz_2    = InSterbenz(iES_2)
          InvW_2          = InvW2_Node(iES_2)
          E_2             = NodeEnergy(iES_2)
          AccSrc_2        = Zero
          AccDamp_2       = Zero
          AccProd_2       = Zero
          AccNatE         = Zero
          AccInvE         = Zero
          IF ( .NOT. InSterbenz_2 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,Dnu_1,OneMinusDnu_1,InvW_1,E_1,CurrentValue,Prod_1,Prod_2,Damp_1,Damp_2) &
            !$OMP REDUCTION(+:AccSrc_2,AccDamp_2,AccProd_2,AccNatE,AccInvE) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = iE2 + 1, nE_G
              Gain         = TotalScatGain(iE1,iE2,iS)
              Loss         = TotalScatLoss(iE1,iE2,iS)
              BadCoeff     = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1        = iOff1 + iE1
              Dnu_1        = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1       = InvW2_Node(iES_1)
              E_1          = NodeEnergy(iES_1)
              CurrentValue = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              AccSrc_2            = AccSrc_2 - CurrentValue
              Prod_1              = Gain * Dnu_2
              Prod_2              = Loss * Dnu_1
              Damp_1              = Prod_1 + Loss * OneMinusDnu_2
              Damp_2              = Gain * OneMinusDnu_1 + Prod_2
              Relax(iES_1)        = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)         = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2           = AccDamp_2 + Damp_2
              AccProd_2           = AccProd_2 + Prod_2
              AccNatE             = AccNatE   + ( E_1 - E_2 ) * CurrentValue
              AccInvE             = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
          ELSE
            DO iE1 = iE2 + 1, nE_G
              Gain  = TotalScatGain(iE1,iE2,iS)
              Loss  = TotalScatLoss(iE1,iE2,iS)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1        = InvW2_Node(iES_1)
              E_1           = NodeEnergy(iES_1)
              IF ( InSterbenz(iES_1) ) THEN
                Dnu_0_1         = Dnu_0(iES_1)
                OneMinusDnu_0_1 = OneMinusDnu_0(iES_1)
                dDnu_Eq_1       = dDnu_Eq(iES_1)
                CurrentValue    = ( ( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 + Loss * Dnu_0_1 * dDnu_Eq_2 ) &
                                  + ( -( Gain * Dnu_0_2 * dDnu_Eq_1 ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_1 ) ) ) &
                                  + ( -( Gain * dDnu_Eq_1 * dDnu_Eq_2 ) + Loss * dDnu_Eq_1 * dDnu_Eq_2 )
              ELSE
                CurrentValue    = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              AccSrc_2            = AccSrc_2 - CurrentValue
              Prod_1              = Gain * Dnu_2
              Prod_2              = Loss * Dnu_1
              Damp_1              = Prod_1 + Loss * OneMinusDnu_2
              Damp_2              = Gain * OneMinusDnu_1 + Prod_2
              Relax(iES_1)        = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)         = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2           = AccDamp_2 + Damp_2
              AccProd_2           = AccProd_2 + Prod_2
              AccNatE             = AccNatE   + ( E_1 - E_2 ) * CurrentValue
              AccInvE             = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
          END IF
          IF ( BadCoeff ) RETURN
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrc_2  * InvW_2
          Relax(iES_2)        = Relax(iES_2)        + AccDamp_2 * InvW_2
          Prod(iES_2)         = Prod(iES_2)         + AccProd_2 * InvW_2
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
          iES_2           = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2           = Dnu(iES_2)
          OneMinusDnu_2   = OneMinusDnu(iES_2)
          Dnu_0_2         = Dnu_0(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2)
          dDnu_Eq_2       = dDnu_Eq(iES_2)
          InSterbenz_2    = InSterbenz(iES_2)
          InvW_2          = InvW2_Node(iES_2)
          E_2             = NodeEnergy(iES_2)
          AccSrc_2        = Zero
          AccDamp_2       = Zero
          AccProd_2       = Zero
          AccNatE         = Zero
          AccInvE         = Zero
          IF ( .NOT. InSterbenz_2 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,Dnu_1,OneMinusDnu_1,InvW_1,E_1,CurrentValue,Prod_1,Prod_2,Damp_1,Damp_2) &
            !$OMP REDUCTION(+:AccSrc_2,AccDamp_2,AccProd_2,AccNatE,AccInvE) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = 1, nE_G
              Gain          = TotalPairGain(iE1,iE2,iFamily)
              Loss          = TotalPairLoss(iE1,iE2,iFamily)
              BadCoeff      = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1        = InvW2_Node(iES_1)
              E_1           = NodeEnergy(iES_1)
              CurrentValue  = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              AccSrc_2            = AccSrc_2 + CurrentValue
              Prod_1              = Gain * OneMinusDnu_2
              Prod_2              = Gain * OneMinusDnu_1
              Damp_1              = Prod_1 + Loss * Dnu_2
              Damp_2              = Prod_2 + Loss * Dnu_1
              Relax(iES_1)        = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)         = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2           = AccDamp_2 + Damp_2
              AccProd_2           = AccProd_2 + Prod_2
              AccNatE             = AccNatE   + ( E_1 + E_2 ) * CurrentValue
              AccInvE             = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
          ELSE
            DO iE1 = 1, nE_G
              Gain  = TotalPairGain(iE1,iE2,iFamily)
              Loss  = TotalPairLoss(iE1,iE2,iFamily)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1        = InvW2_Node(iES_1)
              E_1           = NodeEnergy(iES_1)
              IF ( InSterbenz(iES_1) ) THEN
                Dnu_0_1         = Dnu_0(iES_1)
                OneMinusDnu_0_1 = OneMinusDnu_0(iES_1)
                dDnu_Eq_1       = dDnu_Eq(iES_1)
                CurrentValue    = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                                  + ( -( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 ) - ( Loss * Dnu_0_1 * dDnu_Eq_2 ) ) ) &
                                  + ( Gain * dDnu_Eq_1 * dDnu_Eq_2 - Loss * dDnu_Eq_1 * dDnu_Eq_2 )
              ELSE
                CurrentValue    = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              AccSrc_2            = AccSrc_2 + CurrentValue
              Prod_1              = Gain * OneMinusDnu_2
              Prod_2              = Gain * OneMinusDnu_1
              Damp_1              = Prod_1 + Loss * Dnu_2
              Damp_2              = Prod_2 + Loss * Dnu_1
              Relax(iES_1)        = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)         = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2           = AccDamp_2 + Damp_2
              AccProd_2           = AccProd_2 + Prod_2
              AccNatE             = AccNatE   + ( E_1 + E_2 ) * CurrentValue
              AccInvE             = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
          END IF
          IF ( BadCoeff ) RETURN
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrc_2  * InvW_2
          Relax(iES_2)        = Relax(iES_2)        + AccDamp_2 * InvW_2
          Prod(iES_2)         = Prod(iES_2)         + AccProd_2 * InvW_2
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
          iES_2         = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2         = Dnu(iES_2)
          OneMinusDnu_2 = OneMinusDnu(iES_2)
          AccLFE        = Zero
          AccLFC        = Zero
          IF ( Enabled(iProc_LFE) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD REDUCTION(+:AccLFE)
#endif
            DO iE1 = 1, nE_G
              AccLFE = AccLFE + FlavorLoss(iE1,iE2,iChiral,iFlav_LFE) * Dnu(iOff1+iE1)
            END DO
          END IF
          IF ( Enabled(iProc_LFC) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD REDUCTION(+:AccLFC)
#endif
            DO iE1 = 1, nE_G
              AccLFC = AccLFC + FlavorGain(iE1,iE2,iChiral,iFlav_LFC) * OneMinusDnu(iOff1+iE1)
            END DO
          END IF
          MuonDestruction(2) = MuonDestruction(2) + AccLFE * OneMinusDnu_2 + AccLFC * Dnu_2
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
          iES_2           = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2           = Dnu(iES_2)
          OneMinusDnu_2   = OneMinusDnu(iES_2)
          Dnu_0_2         = Dnu_0(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2)
          dDnu_Eq_2       = dDnu_Eq(iES_2)
          InSterbenz_2    = InSterbenz(iES_2)
          InvW_2          = InvW2_Node(iES_2)
          E_2             = NodeEnergy(iES_2)
          AccSrc_2        = Zero
          AccDamp_2       = Zero
          AccProd_2       = Zero
          AccNatE         = Zero
          AccInvE         = Zero
          AccInvFam       = Zero
          RowCurr         = Zero
          IF ( .NOT. InSterbenz_2 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,Dnu_1,OneMinusDnu_1,InvW_1,E_1,CurrentValue,Prod_1,Prod_2,Damp_1,Damp_2) &
            !$OMP REDUCTION(+:RowCurr,AccDamp_2,AccProd_2,AccNatE,AccInvE,AccInvFam) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = 1, nE_G
              Gain          = TotalFlavScatGain(iE1,iE2,iChiral)
              Loss          = TotalFlavScatLoss(iE1,iE2,iChiral)
              BadCoeff      = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1        = InvW2_Node(iES_1)
              E_1           = NodeEnergy(iES_1)
              CurrentValue  = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              RowCurr             = RowCurr + CurrentValue
              Prod_1              = Gain * Dnu_2
              Prod_2              = Loss * Dnu_1
              Damp_1              = Prod_1 + Loss * OneMinusDnu_2
              Damp_2              = Gain * OneMinusDnu_1 + Prod_2
              AccInvFam           = AccInvFam + ABS( CurrentValue )
              Relax(iES_1)        = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)         = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2           = AccDamp_2 + Damp_2
              AccProd_2           = AccProd_2 + Prod_2
              AccNatE             = AccNatE   + ( E_1 - E_2 ) * CurrentValue
              AccInvE             = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
            IF ( BadCoeff ) RETURN
            AccSrc_2 = -RowCurr
            dS_e     = ChargeSign * RowCurr
            IF ( GroupFamilyValues ) THEN
              Sum_Tmp = FamilySource(1) + dS_e
              IF ( ABS( FamilySource(1) ) >= ABS( dS_e ) ) THEN
                FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Sum_Tmp ) + dS_e )
              ELSE
                FamilyCorrection(1) = FamilyCorrection(1) + ( ( dS_e - Sum_Tmp ) + FamilySource(1) )
              END IF
              FamilySource(1) = Sum_Tmp
              dS_m    = -dS_e
              Sum_Tmp = FamilySource(2) + dS_m
              IF ( ABS( FamilySource(2) ) >= ABS( dS_m ) ) THEN
                FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Sum_Tmp ) + dS_m )
              ELSE
                FamilyCorrection(2) = FamilyCorrection(2) + ( ( dS_m - Sum_Tmp ) + FamilySource(2) )
              END IF
              FamilySource(2) = Sum_Tmp
            ELSE
              FamilySource(1) = FamilySource(1) + dS_e
              FamilySource(2) = FamilySource(2) - dS_e
            END IF
          ELSE
            DO iE1 = 1, nE_G
              Gain  = TotalFlavScatGain(iE1,iE2,iChiral)
              Loss  = TotalFlavScatLoss(iE1,iE2,iChiral)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1        = InvW2_Node(iES_1)
              E_1           = NodeEnergy(iES_1)
              IF ( InSterbenz(iES_1) ) THEN
                Dnu_0_1         = Dnu_0(iES_1)
                OneMinusDnu_0_1 = OneMinusDnu_0(iES_1)
                dDnu_Eq_1       = dDnu_Eq(iES_1)
                CurrentValue    = ( ( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 + Loss * Dnu_0_1 * dDnu_Eq_2 ) &
                                  + ( -( Gain * Dnu_0_2 * dDnu_Eq_1 ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_1 ) ) ) &
                                  + ( -( Gain * dDnu_Eq_1 * dDnu_Eq_2 ) + Loss * dDnu_Eq_1 * dDnu_Eq_2 )
              ELSE
                CurrentValue    = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              AccSrc_2            = AccSrc_2 - CurrentValue
              Prod_1              = Gain * Dnu_2
              Prod_2              = Loss * Dnu_1
              Damp_1              = Prod_1 + Loss * OneMinusDnu_2
              Damp_2              = Gain * OneMinusDnu_1 + Prod_2
              dS_e = ChargeSign * CurrentValue
              IF ( GroupFamilyValues ) THEN
                Sum_Tmp = FamilySource(1) + dS_e
                IF ( ABS( FamilySource(1) ) >= ABS( dS_e ) ) THEN
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Sum_Tmp ) + dS_e )
                ELSE
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( dS_e - Sum_Tmp ) + FamilySource(1) )
                END IF
                FamilySource(1) = Sum_Tmp
                dS_m    = -dS_e
                Sum_Tmp = FamilySource(2) + dS_m
                IF ( ABS( FamilySource(2) ) >= ABS( dS_m ) ) THEN
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Sum_Tmp ) + dS_m )
                ELSE
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( dS_m - Sum_Tmp ) + FamilySource(2) )
                END IF
                FamilySource(2) = Sum_Tmp
              ELSE
                FamilySource(1) = FamilySource(1) + dS_e
                FamilySource(2) = FamilySource(2) - dS_e
              END IF
              AccInvFam    = AccInvFam + ABS( CurrentValue )
              Relax(iES_1) = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)  = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2    = AccDamp_2 + Damp_2
              AccProd_2    = AccProd_2 + Prod_2
              AccNatE      = AccNatE   + ( E_1 - E_2 ) * CurrentValue
              AccInvE      = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
          END IF
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrc_2  * InvW_2
          Relax(iES_2)        = Relax(iES_2)        + AccDamp_2 * InvW_2
          Prod(iES_2)         = Prod(iES_2)         + AccProd_2 * InvW_2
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
          iES_2           = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2           = Dnu(iES_2)
          OneMinusDnu_2   = OneMinusDnu(iES_2)
          Dnu_0_2         = Dnu_0(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2)
          dDnu_Eq_2       = dDnu_Eq(iES_2)
          InSterbenz_2    = InSterbenz(iES_2)
          InvW_2          = InvW2_Node(iES_2)
          E_2             = NodeEnergy(iES_2)
          AccSrc_2        = Zero
          AccDamp_2       = Zero
          AccProd_2       = Zero
          AccNatE         = Zero
          AccInvE         = Zero
          AccInvFam       = Zero
          AccMuonDest     = Zero
          IF ( PreserveIMDProduction .AND. .NOT. InSterbenz_2 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
            !$OMP SIMD PRIVATE(Gain,Loss,iES_1,Dnu_1,OneMinusDnu_1,InvW_1,E_1,CurrentValue,Prod_1,Prod_2,Damp_1,Damp_2) &
            !$OMP REDUCTION(+:AccSrc_2,AccDamp_2,AccProd_2,AccNatE,AccInvE,AccInvFam,AccMuonDest) REDUCTION(.OR.:BadCoeff)
#endif
            DO iE1 = 1, nE_G
              Gain          = FlavorGain(iE1,iE2,iChiral,iFlav_IMD)
              Loss          = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD)
              BadCoeff      = BadCoeff .OR. ( Gain < Zero ) .OR. ( Loss < Zero )
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1        = InvW2_Node(iES_1)
              E_1           = NodeEnergy(iES_1)
              CurrentValue  = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              AccSrc_2            = AccSrc_2 + CurrentValue
              Prod_1              = Gain * OneMinusDnu_2
              Prod_2              = Gain * OneMinusDnu_1
              Damp_1              = Prod_1 + Loss * Dnu_2
              Damp_2              = Prod_2 + Loss * Dnu_1
              IF ( NeedMuonDestruction ) AccMuonDest = AccMuonDest + Prod_1 * OneMinusDnu_1
              AccInvFam    = AccInvFam + ABS( CurrentValue )
              Relax(iES_1) = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)  = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2    = AccDamp_2 + Damp_2
              AccProd_2    = AccProd_2 + Prod_2
              AccNatE      = AccNatE   + ( E_1 + E_2 ) * CurrentValue
              AccInvE      = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
            IF ( BadCoeff ) RETURN
            dS_e    = ChargeSign * AccSrc_2
            Sum_Tmp = FamilySource(1) + dS_e
            IF ( ABS( FamilySource(1) ) >= ABS( dS_e ) ) THEN
              FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Sum_Tmp ) + dS_e )
            ELSE
              FamilyCorrection(1) = FamilyCorrection(1) + ( ( dS_e - Sum_Tmp ) + FamilySource(1) )
            END IF
            FamilySource(1) = Sum_Tmp
            dS_m    = -dS_e
            Sum_Tmp = FamilySource(2) + dS_m
            IF ( ABS( FamilySource(2) ) >= ABS( dS_m ) ) THEN
              FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Sum_Tmp ) + dS_m )
            ELSE
              FamilyCorrection(2) = FamilyCorrection(2) + ( ( dS_m - Sum_Tmp ) + FamilySource(2) )
            END IF
            FamilySource(2) = Sum_Tmp
          ELSE
            DO iE1 = 1, nE_G
              Gain  = FlavorGain(iE1,iE2,iChiral,iFlav_IMD)
              Loss  = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu(iES_1)
              OneMinusDnu_1 = OneMinusDnu(iES_1)
              InvW_1        = InvW2_Node(iES_1)
              E_1           = NodeEnergy(iES_1)
              UseSterbenz   = InSterbenz_2 .AND. InSterbenz(iES_1)
              IF ( UseSterbenz ) THEN
                Dnu_0_1         = Dnu_0(iES_1)
                OneMinusDnu_0_1 = OneMinusDnu_0(iES_1)
                dDnu_Eq_1       = dDnu_Eq(iES_1)
                CurrentValue    = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                                  + ( -( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 ) - ( Loss * Dnu_0_1 * dDnu_Eq_2 ) ) ) &
                                  + ( Gain * dDnu_Eq_1 * dDnu_Eq_2 - Loss * dDnu_Eq_1 * dDnu_Eq_2 )
              ELSE
                CurrentValue    = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
              END IF
              SourceNumber(iES_1) = SourceNumber(iES_1) + CurrentValue * InvW_1
              AccSrc_2            = AccSrc_2 + CurrentValue
              Prod_1              = Gain * OneMinusDnu_2
              Prod_2              = Gain * OneMinusDnu_1
              Damp_1              = Prod_1 + Loss * Dnu_2
              Damp_2              = Prod_2 + Loss * Dnu_1
              IF ( NeedMuonDestruction ) AccMuonDest = AccMuonDest + Prod_1 * OneMinusDnu_1
              IF ( PreserveIMDProduction ) THEN
                dS_e    = ChargeSign * CurrentValue
                Sum_Tmp = FamilySource(1) + dS_e
                IF ( ABS( FamilySource(1) ) >= ABS( dS_e ) ) THEN
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( FamilySource(1) - Sum_Tmp ) + dS_e )
                ELSE
                  FamilyCorrection(1) = FamilyCorrection(1) + ( ( dS_e - Sum_Tmp ) + FamilySource(1) )
                END IF
                FamilySource(1) = Sum_Tmp
                dS_m    = -dS_e
                Sum_Tmp = FamilySource(2) + dS_m
                IF ( ABS( FamilySource(2) ) >= ABS( dS_m ) ) THEN
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( FamilySource(2) - Sum_Tmp ) + dS_m )
                ELSE
                  FamilyCorrection(2) = FamilyCorrection(2) + ( ( dS_m - Sum_Tmp ) + FamilySource(2) )
                END IF
                FamilySource(2) = Sum_Tmp
              ELSE
                CALL AccumulateIMDFamilySource &
                  ( nES, iES_2, ChargeSign, Loss, Dnu_0(iES_1), Dnu_0_2, OneMinusDnu_0(iES_1), OneMinusDnu_0_2, &
                    Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, UseSterbenz, CurrentValue, .FALSE., &
                    Dnu_0_Coeff, CoeffCorr, FamilySource, FamilyCorrection )
              END IF
              AccInvFam    = AccInvFam + ABS( CurrentValue )
              Relax(iES_1) = Relax(iES_1) + Damp_1 * InvW_1
              Prod(iES_1)  = Prod(iES_1)  + Prod_1 * InvW_1
              AccDamp_2    = AccDamp_2 + Damp_2
              AccProd_2    = AccProd_2 + Prod_2
              AccNatE      = AccNatE   + ( E_1 + E_2 ) * CurrentValue
              AccInvE      = AccInvE   + ( E_1 + E_2 ) * ABS( CurrentValue )
            END DO
          END IF
          IF ( NeedMuonDestruction ) MuonDestruction(2) = MuonDestruction(2) + AccMuonDest
          SourceNumber(iES_2) = SourceNumber(iES_2) + AccSrc_2  * InvW_2
          Relax(iES_2)        = Relax(iES_2)        + AccDamp_2 * InvW_2
          Prod(iES_2)         = Prod(iES_2)         + AccProd_2 * InvW_2
          SourceInventory(1)  = SourceInventory(1)  + AccInvFam
          SourceInventory(2)  = SourceInventory(2)  + AccInvFam
          ConservedSource(4)  = ConservedSource(4)  + AccNatE
          SourceInventory(4)  = SourceInventory(4)  + AccInvE
        END DO
      END DO
    END IF

    ! 5. Zeroth-angular-kernel flux damping and final family contraction
    DO iES = 1, nES
      AngDamp(iES)      = Relax(iES) + Sigma(iES)
      SourceFlux(:,iES) = -AngDamp(iES) * Inu(:,iES)
      DO iComponent = 1, 3
        ConservedSource(4+iComponent) = ConservedSource(4+iComponent) &
          + W3_Node(iES) * SourceFlux(iComponent,iES)
        SourceInventory(4+iComponent) = SourceInventory(4+iComponent) &
          + W3_Node(iES) * AngDamp(iES) * ABS( Inu(iComponent,iES) )
      END DO
    END DO

    IF ( GroupFamilyValues ) THEN
      CALL FinalizeFamilySource &
        ( nES, Dnu_0, Dnu_0_Coeff, CoeffCorr, FamilySource, FamilyCorrection )
    END IF
    ConservedSource(1:3) = FamilySource
    Error = 0
  END SUBROUTINE ComputeCollisionSources


  SUBROUTINE ComputeCollisionSources_Node &
    ( iES, nE_G, nSpecies, Enabled, W2_Node, W3_Node, &
      Dnu_0, OneMinusDnu_0, dDnu_Eq, Inu_Node, Dnu, OneMinusDnu, &
      Chi_Val, Sigma_Val, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, FlavorGain, FlavorLoss, &
      PreserveIMDProduction, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      NeedMuonDestruction, InvW2_Node, NodeEnergy, InSterbenz, &
      Dnu_0_Coeff_Node, CoeffCorr_Node, &
      SourceNum_Out, SourceFlux_Out, Prod_Out, Relax_Out, AngDamp_Out, &
      NodePartial, Error )
    ! Race-free per-node collision source evaluation for COLLAPSE(2) GPU launch
    ! over (iX, iES). Computes SourceNum/Flux, Prod, Relax, AngDamp, per-node
    ! Dnu_0_Coeff/CoeffCorr (exclusively owned by iES), and 13 partial reduction
    ! scalars in NodePartial(1:13):
    !   1..3: FamSrc(1:3), 4..6: FamInv(1:3), 7: NatE, 8: InvE,
    !   9..10: MuonDestruction(1:2), 11..13: FamCorr(1:3).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iES, nE_G, nSpecies
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)  :: W2_Node(nE_G*nSpecies), W3_Node(nE_G*nSpecies)
    REAL(DP), INTENT(in)  :: Dnu_0(nE_G*nSpecies), OneMinusDnu_0(nE_G*nSpecies), dDnu_Eq(nE_G*nSpecies)
    REAL(DP), INTENT(in)  :: Inu_Node(3), Dnu(nE_G*nSpecies), OneMinusDnu(nE_G*nSpecies)
    REAL(DP), INTENT(in)  :: Chi_Val, Sigma_Val
    REAL(DP), INTENT(in)  :: TotalScatGain(nE_G,nE_G,nSpecies), TotalScatLoss(nE_G,nE_G,nSpecies)
    REAL(DP), INTENT(in)  :: TotalPairGain(nE_G,nE_G,nSpecies/2), TotalPairLoss(nE_G,nE_G,nSpecies/2)
    REAL(DP), INTENT(in)  :: TotalFlavScatGain(nE_G,nE_G,2), TotalFlavScatLoss(nE_G,nE_G,2)
    REAL(DP), INTENT(in)  :: FlavorGain(nE_G,nE_G,2,nFlavProcesses), FlavorLoss(nE_G,nE_G,2,nFlavProcesses)
    LOGICAL,  INTENT(in)  :: PreserveIMDProduction, HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(in)  :: NeedMuonDestruction
    REAL(DP), INTENT(in)  :: InvW2_Node(nE_G*nSpecies), NodeEnergy(nE_G*nSpecies)
    LOGICAL,  INTENT(in)  :: InSterbenz(nE_G*nSpecies)
    REAL(DP), INTENT(out) :: Dnu_0_Coeff_Node(3), CoeffCorr_Node(3)
    REAL(DP), INTENT(out) :: SourceNum_Out, SourceFlux_Out(3), Prod_Out, Relax_Out, AngDamp_Out
    REAL(DP), INTENT(out) :: NodePartial(13)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iS, iE, iFamily, iOff, iOffOther, iE1, iE2, iES_1, iES_2, iChiral, iS1, iS2
    LOGICAL  :: GroupFamilyValues, InSterbenz_My, UseSterbenz, FactorProd
    REAL(DP) :: ChargeSign, ChSign, InvW_My, E_My, Dnu_My, OneMinusDnu_My
    REAL(DP) :: Dnu_0_My, OneMinusDnu_0_My, dDnu_Eq_My
    REAL(DP) :: SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd
    REAL(DP) :: FamSrc_Loc(3), FamCorr_Loc(3), FamInv_Loc(3)
    REAL(DP) :: NatE_Loc, InvE_Loc, MuonDest1_Loc, MuonDest2_Loc
    REAL(DP) :: Gain, Loss, CurrentValue, IntegratedValue, Prod_1, Prod_2, Damp_1, Damp_2
    REAL(DP) :: AccLFE, AccLFC, dS_e, ProdCoeff, AbsCurr

    Error            = 0
    Dnu_0_Coeff_Node = Zero
    CoeffCorr_Node   = Zero
    FamSrc_Loc       = Zero
    FamCorr_Loc      = Zero
    FamInv_Loc       = Zero
    NatE_Loc         = Zero
    InvE_Loc         = Zero
    MuonDest1_Loc    = Zero
    MuonDest2_Loc    = Zero

    iS               = ( iES - 1 ) / nE_G + 1
    iE               = iES - ( iS - 1 ) * nE_G
    iFamily          = ( iS + 1 ) / 2
    ChargeSign       = MERGE( One, -One, MOD( iS, 2 ) == 1 )
    InvW_My          = InvW2_Node(iES)
    E_My             = NodeEnergy(iES)
    Dnu_My           = Dnu(iES)
    OneMinusDnu_My   = OneMinusDnu(iES)
    Dnu_0_My         = Dnu_0(iES)
    OneMinusDnu_0_My = OneMinusDnu_0(iES)
    dDnu_Eq_My       = dDnu_Eq(iES)
    InSterbenz_My    = InSterbenz(iES)
    GroupFamilyValues = Enabled(iProc_IMD)

    ! 1. EmAb / EC
    Prod_Loc   = Chi_Val * Dnu_0_My
    Relax_Loc  = Chi_Val
    SrcNum_Loc = -Chi_Val * dDnu_Eq_My
    IF ( NeedMuonDestruction .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
      MuonDest1_Loc = W2_Node(iES) * Prod_Loc * OneMinusDnu_My
    END IF
    IntegratedValue = -ChargeSign * W2_Node(iES) * Chi_Val * dDnu_Eq_My
    ! Use explicit literal family indices (1, 2, 3) on small local arrays
    ! FamSrc_Loc, FamCorr_Loc, FamInv_Loc, Dnu_0_Coeff_Node, and CoeffCorr_Node
    ! to avoid CCE 21.0.4 AMDGPU PromoteAlloca unsigned-shift miscompilation.
    IF ( GroupFamilyValues ) THEN
      IF ( InSterbenz_My ) THEN
        IF ( iFamily == 1 ) THEN
          CALL AccumulateFamilySource &
            ( ( -ChargeSign * W2_Node(iES) * Chi_Val ) * dDnu_Eq_My, &
              FamSrc_Loc(1), FamCorr_Loc(1) )
        ELSE IF ( iFamily == 2 ) THEN
          CALL AccumulateFamilySource &
            ( ( -ChargeSign * W2_Node(iES) * Chi_Val ) * dDnu_Eq_My, &
              FamSrc_Loc(2), FamCorr_Loc(2) )
        ELSE
          CALL AccumulateFamilySource &
            ( ( -ChargeSign * W2_Node(iES) * Chi_Val ) * dDnu_Eq_My, &
              FamSrc_Loc(3), FamCorr_Loc(3) )
        END IF
      ELSE
        IF ( iFamily == 1 ) THEN
          CALL AccumulateFamilySource &
            ( ChargeSign * W2_Node(iES) * Chi_Val, &
              Dnu_0_Coeff_Node(1), CoeffCorr_Node(1) )
          CALL AccumulateFamilySource &
            ( ( -ChargeSign * W2_Node(iES) * Chi_Val ) * Dnu_My, &
              FamSrc_Loc(1), FamCorr_Loc(1) )
        ELSE IF ( iFamily == 2 ) THEN
          CALL AccumulateFamilySource &
            ( ChargeSign * W2_Node(iES) * Chi_Val, &
              Dnu_0_Coeff_Node(2), CoeffCorr_Node(2) )
          CALL AccumulateFamilySource &
            ( ( -ChargeSign * W2_Node(iES) * Chi_Val ) * Dnu_My, &
              FamSrc_Loc(2), FamCorr_Loc(2) )
        ELSE
          CALL AccumulateFamilySource &
            ( ChargeSign * W2_Node(iES) * Chi_Val, &
              Dnu_0_Coeff_Node(3), CoeffCorr_Node(3) )
          CALL AccumulateFamilySource &
            ( ( -ChargeSign * W2_Node(iES) * Chi_Val ) * Dnu_My, &
              FamSrc_Loc(3), FamCorr_Loc(3) )
        END IF
      END IF
    ELSE
      IF ( iFamily == 1 ) THEN
        FamSrc_Loc(1) = IntegratedValue
      ELSE IF ( iFamily == 2 ) THEN
        FamSrc_Loc(2) = IntegratedValue
      ELSE
        FamSrc_Loc(3) = IntegratedValue
      END IF
    END IF
    IF ( iFamily == 1 ) THEN
      FamInv_Loc(1) = ABS( IntegratedValue )
    ELSE IF ( iFamily == 2 ) THEN
      FamInv_Loc(2) = ABS( IntegratedValue )
    ELSE
      FamInv_Loc(3) = ABS( IntegratedValue )
    END IF
    NatE_Loc            = W3_Node(iES) * SrcNum_Loc
    InvE_Loc            = W3_Node(iES) * Chi_Val * ABS( dDnu_Eq_My )

    ! 2. Within-species scattering: combined NNS + NES + NMS (iE1 > iE2)
    IF ( HasAnyScat ) THEN
      iOff = ( iS - 1 ) * nE_G
      ! 2a. This node as iE1 > iE2 (unit-stride iE across lanes; owns pair energy sum)
      DO iE2 = 1, iE - 1
        Gain = TotalScatGain(iE,iE2,iS)
        Loss = TotalScatLoss(iE,iE2,iS)
        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
        IF ( Gain < Zero .OR. Loss < Zero ) THEN
          Error = 1
          RETURN
        END IF
        iES_2        = iOff + iE2
        UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2)
        CurrentValue = ComputeReactionCurrent &
          ( .FALSE., UseSterbenz, Gain, Loss, &
            Dnu_0_My, Dnu_0(iES_2), OneMinusDnu_0_My, OneMinusDnu_0(iES_2), &
            Dnu_My, Dnu(iES_2), OneMinusDnu_My, OneMinusDnu(iES_2), &
            dDnu_Eq_My, dDnu_Eq(iES_2) )
        SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
        Prod_1     = Gain * Dnu(iES_2)
        Damp_1     = Prod_1 + Loss * OneMinusDnu(iES_2)
        Relax_Loc  = Relax_Loc + Damp_1 * InvW_My
        Prod_Loc   = Prod_Loc  + Prod_1 * InvW_My
        NatE_Loc   = NatE_Loc  + ( E_My - NodeEnergy(iES_2) ) * CurrentValue
        InvE_Loc   = InvE_Loc  + ( E_My + NodeEnergy(iES_2) ) * ABS( CurrentValue )
      END DO
      ! 2b. This node as iE2 < iE1
      AccSrc  = Zero
      AccDamp = Zero
      AccProd = Zero
      DO iE1 = iE + 1, nE_G
        Gain = TotalScatGain(iE1,iE,iS)
        Loss = TotalScatLoss(iE1,iE,iS)
        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
        IF ( Gain < Zero .OR. Loss < Zero ) THEN
          Error = 1
          RETURN
        END IF
        iES_1        = iOff + iE1
        UseSterbenz  = InSterbenz(iES_1) .AND. InSterbenz_My
        CurrentValue = ComputeReactionCurrent &
          ( .FALSE., UseSterbenz, Gain, Loss, &
            Dnu_0(iES_1), Dnu_0_My, OneMinusDnu_0(iES_1), OneMinusDnu_0_My, &
            Dnu(iES_1), Dnu_My, OneMinusDnu(iES_1), OneMinusDnu_My, &
            dDnu_Eq(iES_1), dDnu_Eq_My )
        AccSrc  = AccSrc  - CurrentValue
        Prod_2  = Loss * Dnu(iES_1)
        Damp_2  = Gain * OneMinusDnu(iES_1) + Prod_2
        AccDamp = AccDamp + Damp_2
        AccProd = AccProd + Prod_2
      END DO
      SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
      Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
      Prod_Loc   = Prod_Loc   + AccProd * InvW_My
    END IF

    ! 3. Within-family pair processes: combined Pair + NuPair + Brem
    IF ( HasAnyPair ) THEN
      IF ( MOD( iS, 2 ) == 1 ) THEN
        ! Odd species (iS1, iE1 = iE; unit-stride iE across lanes)
        iOffOther = iS * nE_G
        DO iE2 = 1, nE_G
          Gain = TotalPairGain(iE,iE2,iFamily)
          Loss = TotalPairLoss(iE,iE2,iFamily)
          IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
          IF ( Gain < Zero .OR. Loss < Zero ) THEN
            Error = 1
            RETURN
          END IF
          iES_2        = iOffOther + iE2
          UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2)
          CurrentValue = ComputeReactionCurrent &
            ( .TRUE., UseSterbenz, Gain, Loss, &
              Dnu_0_My, Dnu_0(iES_2), OneMinusDnu_0_My, OneMinusDnu_0(iES_2), &
              Dnu_My, Dnu(iES_2), OneMinusDnu_My, OneMinusDnu(iES_2), &
              dDnu_Eq_My, dDnu_Eq(iES_2) )
          SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
          Prod_1     = Gain * OneMinusDnu(iES_2)
          Damp_1     = Prod_1 + Loss * Dnu(iES_2)
          Relax_Loc  = Relax_Loc + Damp_1 * InvW_My
          Prod_Loc   = Prod_Loc  + Prod_1 * InvW_My
        END DO
      ELSE
        ! Even species (iS2, iE2 = iE; owns pair energy sum)
        iOffOther = ( iS - 2 ) * nE_G
        AccSrc    = Zero
        AccDamp   = Zero
        AccProd   = Zero
        DO iE1 = 1, nE_G
          Gain = TotalPairGain(iE1,iE,iFamily)
          Loss = TotalPairLoss(iE1,iE,iFamily)
          IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
          IF ( Gain < Zero .OR. Loss < Zero ) THEN
            Error = 1
            RETURN
          END IF
          iES_1        = iOffOther + iE1
          UseSterbenz  = InSterbenz(iES_1) .AND. InSterbenz_My
          CurrentValue = ComputeReactionCurrent &
            ( .TRUE., UseSterbenz, Gain, Loss, &
              Dnu_0(iES_1), Dnu_0_My, OneMinusDnu_0(iES_1), OneMinusDnu_0_My, &
              Dnu(iES_1), Dnu_My, OneMinusDnu(iES_1), OneMinusDnu_My, &
              dDnu_Eq(iES_1), dDnu_Eq_My )
          AccSrc   = AccSrc  + CurrentValue
          Prod_2   = Gain * OneMinusDnu(iES_1)
          Damp_2   = Prod_2 + Loss * Dnu(iES_1)
          AccDamp  = AccDamp + Damp_2
          AccProd  = AccProd + Prod_2
          NatE_Loc = NatE_Loc + ( NodeEnergy(iES_1) + E_My ) * CurrentValue
          InvE_Loc = InvE_Loc + ( NodeEnergy(iES_1) + E_My ) * ABS( CurrentValue )
        END DO
        SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
        Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
        Prod_Loc   = Prod_Loc   + AccProd * InvW_My
      END IF
    END IF

    ! 4. Cross-family electron-muon flavor processes: LFE, LFC, IMD (species 1..4)
    IF ( iS <= 4 .AND. nSpecies >= 4 ) THEN
      IF ( NeedMuonDestruction .AND. ( Enabled(iProc_LFE) .OR. Enabled(iProc_LFC) ) &
           .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
        iChiral   = iS - 2
        iOffOther = ( iChiral - 1 ) * nE_G
        AccLFE    = Zero
        AccLFC    = Zero
        IF ( Enabled(iProc_LFE) ) THEN
          DO iE1 = 1, nE_G
            AccLFE = AccLFE + FlavorLoss(iE1,iE,iChiral,iFlav_LFE) * Dnu(iOffOther+iE1)
          END DO
        END IF
        IF ( Enabled(iProc_LFC) ) THEN
          DO iE1 = 1, nE_G
            AccLFC = AccLFC + FlavorGain(iE1,iE,iChiral,iFlav_LFC) * OneMinusDnu(iOffOther+iE1)
          END DO
        END IF
        MuonDest2_Loc = MuonDest2_Loc + AccLFE * OneMinusDnu_My + AccLFC * Dnu_My
      END IF

      IF ( HasAnyFlavScat ) THEN
        IF ( iS <= 2 ) THEN
          iChiral   = iS
          iS2       = iS + 2
          iOffOther = ( iS2 - 1 ) * nE_G
          DO iE2 = 1, nE_G
            Gain = TotalFlavScatGain(iE,iE2,iChiral)
            Loss = TotalFlavScatLoss(iE,iE2,iChiral)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            IF ( Gain < Zero .OR. Loss < Zero ) THEN
              Error = 1
              RETURN
            END IF
            iES_2        = iOffOther + iE2
            UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2)
            CurrentValue = ComputeReactionCurrent &
              ( .FALSE., UseSterbenz, Gain, Loss, &
                Dnu_0_My, Dnu_0(iES_2), OneMinusDnu_0_My, OneMinusDnu_0(iES_2), &
                Dnu_My, Dnu(iES_2), OneMinusDnu_My, OneMinusDnu(iES_2), &
                dDnu_Eq_My, dDnu_Eq(iES_2) )
            SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
            Prod_1     = Gain * Dnu(iES_2)
            Damp_1     = Prod_1 + Loss * OneMinusDnu(iES_2)
            Relax_Loc  = Relax_Loc + Damp_1 * InvW_My
            Prod_Loc   = Prod_Loc  + Prod_1 * InvW_My
          END DO
        ELSE
          iChiral   = iS - 2
          iS1       = iChiral
          ChSign    = REAL( 3 - 2 * iChiral, DP )
          iOffOther = ( iS1 - 1 ) * nE_G
          AccSrc    = Zero
          AccDamp   = Zero
          AccProd   = Zero
          DO iE1 = 1, nE_G
            Gain = TotalFlavScatGain(iE1,iE,iChiral)
            Loss = TotalFlavScatLoss(iE1,iE,iChiral)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            IF ( Gain < Zero .OR. Loss < Zero ) THEN
              Error = 1
              RETURN
            END IF
            iES_1        = iOffOther + iE1
            UseSterbenz  = InSterbenz(iES_1) .AND. InSterbenz_My
            CurrentValue = ComputeReactionCurrent &
              ( .FALSE., UseSterbenz, Gain, Loss, &
                Dnu_0(iES_1), Dnu_0_My, OneMinusDnu_0(iES_1), OneMinusDnu_0_My, &
                Dnu(iES_1), Dnu_My, OneMinusDnu(iES_1), OneMinusDnu_My, &
                dDnu_Eq(iES_1), dDnu_Eq_My )
            AccSrc        = AccSrc - CurrentValue
            Prod_2        = Loss * Dnu(iES_1)
            Damp_2        = Gain * OneMinusDnu(iES_1) + Prod_2
            AccDamp       = AccDamp + Damp_2
            AccProd       = AccProd + Prod_2
            dS_e          = ChSign * CurrentValue
            IF ( GroupFamilyValues ) THEN
              CALL AccumulateFamilySource(  dS_e, FamSrc_Loc(1), FamCorr_Loc(1) )
              CALL AccumulateFamilySource( -dS_e, FamSrc_Loc(2), FamCorr_Loc(2) )
            ELSE
              FamSrc_Loc(1) = FamSrc_Loc(1) + dS_e
              FamSrc_Loc(2) = FamSrc_Loc(2) - dS_e
            END IF
            FamInv_Loc(1) = FamInv_Loc(1) + ABS( CurrentValue )
            FamInv_Loc(2) = FamInv_Loc(2) + ABS( CurrentValue )
            NatE_Loc      = NatE_Loc + ( NodeEnergy(iES_1) - E_My ) * CurrentValue
            InvE_Loc      = InvE_Loc + ( NodeEnergy(iES_1) + E_My ) * ABS( CurrentValue )
          END DO
          SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
          Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
          Prod_Loc   = Prod_Loc   + AccProd * InvW_My
        END IF
      END IF

      IF ( Enabled(iProc_IMD) ) THEN
        IF ( iS <= 2 ) THEN
          iChiral   = iS
          iS2       = 5 - iS
          iOffOther = ( iS2 - 1 ) * nE_G
          DO iE2 = 1, nE_G
            Gain = FlavorGain(iE,iE2,iChiral,iFlav_IMD)
            Loss = FlavorLoss(iE,iE2,iChiral,iFlav_IMD)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            IF ( Gain < Zero .OR. Loss < Zero ) THEN
              Error = 1
              RETURN
            END IF
            iES_2        = iOffOther + iE2
            UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2)
            CurrentValue = ComputeReactionCurrent &
              ( .TRUE., UseSterbenz, Gain, Loss, &
                Dnu_0_My, Dnu_0(iES_2), OneMinusDnu_0_My, OneMinusDnu_0(iES_2), &
                Dnu_My, Dnu(iES_2), OneMinusDnu_My, OneMinusDnu(iES_2), &
                dDnu_Eq_My, dDnu_Eq(iES_2) )
            SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
            Prod_1     = Gain * OneMinusDnu(iES_2)
            Damp_1     = Prod_1 + Loss * Dnu(iES_2)
            Relax_Loc  = Relax_Loc + Damp_1 * InvW_My
            Prod_Loc   = Prod_Loc  + Prod_1 * InvW_My
          END DO
        ELSE
          iChiral   = 5 - iS
          iS1       = iChiral
          ChSign    = REAL( 3 - 2 * iChiral, DP )
          iOffOther = ( iS1 - 1 ) * nE_G
          AccSrc    = Zero
          AccDamp   = Zero
          AccProd   = Zero
          DO iE1 = 1, nE_G
            Gain = FlavorGain(iE1,iE,iChiral,iFlav_IMD)
            Loss = FlavorLoss(iE1,iE,iChiral,iFlav_IMD)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            IF ( Gain < Zero .OR. Loss < Zero ) THEN
              Error = 1
              RETURN
            END IF
            iES_1        = iOffOther + iE1
            UseSterbenz  = InSterbenz(iES_1) .AND. InSterbenz_My
            CurrentValue = ComputeReactionCurrent &
              ( .TRUE., UseSterbenz, Gain, Loss, &
                Dnu_0(iES_1), Dnu_0_My, OneMinusDnu_0(iES_1), OneMinusDnu_0_My, &
                Dnu(iES_1), Dnu_My, OneMinusDnu(iES_1), OneMinusDnu_My, &
                dDnu_Eq(iES_1), dDnu_Eq_My )
            AccSrc  = AccSrc + CurrentValue
            Prod_1  = Gain * OneMinusDnu_My
            Prod_2  = Gain * OneMinusDnu(iES_1)
            Damp_2  = Prod_2 + Loss * Dnu(iES_1)
            AccDamp = AccDamp + Damp_2
            AccProd = AccProd + Prod_2
            IF ( NeedMuonDestruction ) MuonDest2_Loc = MuonDest2_Loc + Prod_1 * OneMinusDnu(iES_1)
            IF ( PreserveIMDProduction ) THEN
              dS_e = ChSign * CurrentValue
              CALL AccumulateFamilySource(  dS_e, FamSrc_Loc(1), FamCorr_Loc(1) )
              CALL AccumulateFamilySource( -dS_e, FamSrc_Loc(2), FamCorr_Loc(2) )
            ELSE
              FactorProd = .FALSE.
              IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                   .AND. ( Dnu_0(iES_1) > Zero ) .AND. ( Dnu_0_My > Zero ) &
                   .AND. ( OneMinusDnu_0(iES_1) > Zero ) .AND. ( OneMinusDnu_0_My > Zero ) ) THEN
                IF ( Loss >= TINY( Loss ) / Dnu_0(iES_1) ) THEN
                  ProdCoeff = Loss * Dnu_0(iES_1)
                  IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1) ) THEN
                    ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1)
                    IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_My ) THEN
                      ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_My ) * OneMinusDnu(iES_1) ) * OneMinusDnu_My
                      FactorProd = .TRUE.
                    END IF
                  END IF
                END IF
              END IF
              IF ( FactorProd ) THEN
                AbsCurr = ( -Loss * Dnu(iES_1) ) * Dnu_My
                CALL AccumulateFamilySource(  ChSign * ProdCoeff, Dnu_0_Coeff_Node(1), CoeffCorr_Node(1) )
                CALL AccumulateFamilySource(  ChSign * AbsCurr,   FamSrc_Loc(1),       FamCorr_Loc(1) )
                CALL AccumulateFamilySource( -ChSign * ProdCoeff, Dnu_0_Coeff_Node(2), CoeffCorr_Node(2) )
                CALL AccumulateFamilySource( -ChSign * AbsCurr,   FamSrc_Loc(2),       FamCorr_Loc(2) )
              ELSE
                CALL AccumulateFamilySource(  ChSign * CurrentValue, FamSrc_Loc(1), FamCorr_Loc(1) )
                CALL AccumulateFamilySource( -ChSign * CurrentValue, FamSrc_Loc(2), FamCorr_Loc(2) )
              END IF
            END IF
            FamInv_Loc(1) = FamInv_Loc(1) + ABS( CurrentValue )
            FamInv_Loc(2) = FamInv_Loc(2) + ABS( CurrentValue )
            NatE_Loc      = NatE_Loc + ( NodeEnergy(iES_1) + E_My ) * CurrentValue
            InvE_Loc      = InvE_Loc + ( NodeEnergy(iES_1) + E_My ) * ABS( CurrentValue )
          END DO
          SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
          Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
          Prod_Loc   = Prod_Loc   + AccProd * InvW_My
        END IF
      END IF
    END IF

    ! 5. Zeroth-angular-kernel flux damping
    AngDamp_Out    = Relax_Loc + Sigma_Val
    SourceFlux_Out = -AngDamp_Out * Inu_Node
    SourceNum_Out  = SrcNum_Loc
    Prod_Out       = Prod_Loc
    Relax_Out      = Relax_Loc

    NodePartial(1:3)   = FamSrc_Loc
    NodePartial(4:6)   = FamInv_Loc
    NodePartial(7)     = NatE_Loc
    NodePartial(8)     = InvE_Loc
    NodePartial(9)     = MuonDest1_Loc
    NodePartial(10)    = MuonDest2_Loc
    NodePartial(11:13) = FamCorr_Loc
  END SUBROUTINE ComputeCollisionSources_Node


  SUBROUTINE ComputeCollisionSources_ProcessDiag &
    ( nE_G, nSpecies, Enabled, W2_Node, W3_Node, &
      Dnu_0, OneMinusDnu_0, dDnu_Eq, Inu, Dnu, OneMinusDnu, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      SigmaByProc, SourceByProcess, SpecSrcByProc, Error )
    ! Host-only per-process diagnostic source breakdown for optional SandBox
    ! diagnostics (CollectProcessSources = .TRUE.). Excluded from GPU device code.
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    LOGICAL,  INTENT(in)  :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)  :: W2_Node(:), W3_Node(:)
    REAL(DP), INTENT(in)  :: Dnu_0(:), OneMinusDnu_0(:), dDnu_Eq(:)
    REAL(DP), INTENT(in)  :: Inu(:,:), Dnu(:), OneMinusDnu(:)
    REAL(DP), INTENT(in)  :: Chi(:), Sigma(:)
    REAL(DP), INTENT(in)  :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(in)  :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(in)  :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(in)  :: SigmaByProc(:,:)
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC), SpecSrcByProc(:,:,:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Gain, Loss, CurrentValue, IntegratedValue, Damp_1, Damp_2
    REAL(DP) :: InvW_1, InvW_2, E_1, E_2, EnergyFactor, ChargeSign, ProcessAngularOpacity
    REAL(DP) :: Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2
    INTEGER  :: nES, nFamilies, iES, iE1, iE2, iS, iS1, iS2, iChiral
    INTEGER  :: iScattering, iPairChannel, iFlavor, iProcess, iDiag, iES_1, iES_2, iFamily
    LOGICAL  :: IsPair, InSterbenz_2, UseSterbenz

    SourceByProcess = Zero
    SpecSrcByProc   = Zero
    Error           = 1
    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES       = nE_G * nSpecies
    nFamilies = nSpecies / 2
    IF ( SIZE( SpecSrcByProc, 1 ) /= 4 .OR. SIZE( SpecSrcByProc, 2 ) /= nES &
         .OR. SIZE( SpecSrcByProc, 3 ) /= nC ) RETURN

    ! 1. EmAb / EC
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nE_G
        iES = ( iS - 1 ) * nE_G + iE1
        SpecSrcByProc(1,iES,iC_EmAb)     = -Chi(iES) * dDnu_Eq(iES)
        IntegratedValue                  = -ChargeSign * W2_Node(iES) * Chi(iES) * dDnu_Eq(iES)
        SourceByProcess(iFamily,iC_EmAb) = SourceByProcess(iFamily,iC_EmAb) + IntegratedValue
        SourceByProcess(4,iC_EmAb)       = SourceByProcess(4,iC_EmAb) &
          + W3_Node(iES) * SpecSrcByProc(1,iES,iC_EmAb)
      END DO
    END DO

    ! 2. Within-species scattering
    DO iScattering = 1, nScatProcesses
      iProcess = ScatProcessIDOf(iScattering)
      IF ( .NOT. Enabled(iProcess) ) CYCLE
      iDiag = CollisionProcessIndexOf(iProcess)
      DO iS = 1, nSpecies
        DO iE2 = 1, nE_G - 1
          iES_2           = ( iS - 1 ) * nE_G + iE2
          Dnu_2           = Dnu(iES_2)
          OneMinusDnu_2   = OneMinusDnu(iES_2)
          Dnu_0_2         = Dnu_0(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2)
          dDnu_Eq_2       = dDnu_Eq(iES_2)
          InSterbenz_2    = InSterbenzInterval( Dnu_2, Dnu_0_2 )
          InvW_2          = One / W2_Node(iES_2)
          E_2             = W3_Node(iES_2) * InvW_2
          DO iE1 = iE2 + 1, nE_G
            iES_1 = ( iS - 1 ) * nE_G + iE1
            Gain  = ScatGain(iE1,iE2,iS,iScattering)
            Loss  = ScatLoss(iE1,iE2,iS,iScattering)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            Dnu_1         = Dnu(iES_1)
            OneMinusDnu_1 = OneMinusDnu(iES_1)
            InvW_1        = One / W2_Node(iES_1)
            E_1           = W3_Node(iES_1) * InvW_1
            UseSterbenz   = InSterbenz_2 .AND. InSterbenzInterval( Dnu_1, Dnu_0(iES_1) )
            CurrentValue  = ComputeReactionCurrent( .FALSE., UseSterbenz, Gain, Loss, Dnu_0(iES_1), Dnu_0_2, &
              OneMinusDnu_0(iES_1), OneMinusDnu_0_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
              dDnu_Eq(iES_1), dDnu_Eq_2 )
            Damp_1 = ( Gain * Dnu_2 + Loss * OneMinusDnu_2 ) * InvW_1
            Damp_2 = ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * InvW_2
            CALL RecordPairDiagnostics( .FALSE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, &
              InvW_1, InvW_2, E_1 - E_2, Damp_1, Damp_2, W3_Node, Inu, &
              SourceByProcess, SpecSrcByProc )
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
          iES_2           = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2           = Dnu(iES_2)
          OneMinusDnu_2   = OneMinusDnu(iES_2)
          Dnu_0_2         = Dnu_0(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2)
          dDnu_Eq_2       = dDnu_Eq(iES_2)
          InSterbenz_2    = InSterbenzInterval( Dnu_2, Dnu_0_2 )
          InvW_2          = One / W2_Node(iES_2)
          E_2             = W3_Node(iES_2) * InvW_2
          DO iE1 = 1, nE_G
            iES_1 = ( iS1 - 1 ) * nE_G + iE1
            Gain  = PairGain(iE1,iE2,iFamily,iPairChannel)
            Loss  = PairLoss(iE1,iE2,iFamily,iPairChannel)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            Dnu_1         = Dnu(iES_1)
            OneMinusDnu_1 = OneMinusDnu(iES_1)
            InvW_1        = One / W2_Node(iES_1)
            E_1           = W3_Node(iES_1) * InvW_1
            UseSterbenz   = InSterbenz_2 .AND. InSterbenzInterval( Dnu_1, Dnu_0(iES_1) )
            CurrentValue  = ComputeReactionCurrent( .TRUE., UseSterbenz, Gain, Loss, Dnu_0(iES_1), Dnu_0_2, &
              OneMinusDnu_0(iES_1), OneMinusDnu_0_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
              dDnu_Eq(iES_1), dDnu_Eq_2 )
            Damp_1 = ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * InvW_1
            Damp_2 = ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * InvW_2
            CALL RecordPairDiagnostics( .TRUE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, &
              InvW_1, InvW_2, E_1 + E_2, Damp_1, Damp_2, W3_Node, Inu, &
              SourceByProcess, SpecSrcByProc )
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
          iES_2           = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2           = Dnu(iES_2)
          OneMinusDnu_2   = OneMinusDnu(iES_2)
          Dnu_0_2         = Dnu_0(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2)
          dDnu_Eq_2       = dDnu_Eq(iES_2)
          InSterbenz_2    = InSterbenzInterval( Dnu_2, Dnu_0_2 )
          InvW_2          = One / W2_Node(iES_2)
          E_2             = W3_Node(iES_2) * InvW_2
          DO iE1 = 1, nE_G
            iES_1 = ( iS1 - 1 ) * nE_G + iE1
            Gain  = FlavorGain(iE1,iE2,iChiral,iFlavor)
            Loss  = FlavorLoss(iE1,iE2,iChiral,iFlavor)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            Dnu_1         = Dnu(iES_1)
            OneMinusDnu_1 = OneMinusDnu(iES_1)
            InvW_1        = One / W2_Node(iES_1)
            E_1           = W3_Node(iES_1) * InvW_1
            UseSterbenz   = InSterbenz_2 .AND. InSterbenzInterval( Dnu_1, Dnu_0(iES_1) )
            CurrentValue  = ComputeReactionCurrent( IsPair, UseSterbenz, Gain, Loss, Dnu_0(iES_1), Dnu_0_2, &
              OneMinusDnu_0(iES_1), OneMinusDnu_0_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
              dDnu_Eq(iES_1), dDnu_Eq_2 )
            IF ( IsPair ) THEN
              Damp_1       = ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * InvW_1
              Damp_2       = ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * InvW_2
              EnergyFactor = E_1 + E_2
            ELSE
              Damp_1       = ( Gain * Dnu_2 + Loss * OneMinusDnu_2 ) * InvW_1
              Damp_2       = ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * InvW_2
              EnergyFactor = E_1 - E_2
            END IF
            CALL RecordPairDiagnostics( IsPair, .TRUE., iDiag, iES_1, iES_2, ChargeSign, CurrentValue, &
              InvW_1, InvW_2, EnergyFactor, Damp_1, Damp_2, W3_Node, Inu, &
              SourceByProcess, SpecSrcByProc )
          END DO
        END DO
      END DO
    END DO

    ! 5. Flux damping by process
    DO iES = 1, nES
      DO iDiag = 1, nC
        ProcessAngularOpacity = SigmaByProc(iES,iDiag)
        IF ( iDiag == iC_EmAb ) ProcessAngularOpacity = ProcessAngularOpacity + Chi(iES)
        SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
          - W3_Node(iES) * ProcessAngularOpacity * Inu(:,iES)
        SpecSrcByProc(2:4,iES,iDiag) = &
          SpecSrcByProc(2:4,iES,iDiag) - ProcessAngularOpacity * Inu(:,iES)
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeCollisionSources_ProcessDiag


  PURE SUBROUTINE RecordPairDiagnostics &
    ( IsPair, IsFlavor, iDiag, iES_1, iES_2, ChargeSign, CurrentValue, InvW_1, InvW_2, &
      EnergyFactor, Damp_1, Damp_2, W3_Node, Inu, &
      SourceByProcess, SpecSrcByProc )
    ! Host-only per-process diagnostic accumulation (only executed on accepted stage).
    LOGICAL,  INTENT(in)    :: IsPair, IsFlavor
    INTEGER,  INTENT(in)    :: iDiag, iES_1, iES_2
    REAL(DP), INTENT(in)    :: ChargeSign, CurrentValue, InvW_1, InvW_2, EnergyFactor
    REAL(DP), INTENT(in)    :: Damp_1, Damp_2, W3_Node(:), Inu(:,:)
    REAL(DP), INTENT(inout) :: SourceByProcess(7,nC), SpecSrcByProc(:,:,:)

    SpecSrcByProc(1,iES_1,iDiag) = SpecSrcByProc(1,iES_1,iDiag) + CurrentValue * InvW_1
    IF ( IsPair ) THEN
      SpecSrcByProc(1,iES_2,iDiag) = SpecSrcByProc(1,iES_2,iDiag) + CurrentValue * InvW_2
    ELSE
      SpecSrcByProc(1,iES_2,iDiag) = SpecSrcByProc(1,iES_2,iDiag) - CurrentValue * InvW_2
    END IF
    IF ( IsFlavor ) THEN
      SourceByProcess(1,iDiag) = SourceByProcess(1,iDiag) + ChargeSign * CurrentValue
      SourceByProcess(2,iDiag) = SourceByProcess(2,iDiag) - ChargeSign * CurrentValue
    END IF
    SourceByProcess(4,iDiag)   = SourceByProcess(4,iDiag) + EnergyFactor * CurrentValue
    SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
      - W3_Node(iES_1) * Damp_1 * Inu(:,iES_1) - W3_Node(iES_2) * Damp_2 * Inu(:,iES_2)
    SpecSrcByProc(2:4,iES_1,iDiag) = SpecSrcByProc(2:4,iES_1,iDiag) - Damp_1 * Inu(:,iES_1)
    SpecSrcByProc(2:4,iES_2,iDiag) = SpecSrcByProc(2:4,iES_2,iDiag) - Damp_2 * Inu(:,iES_2)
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
    ( nE_G, nSpecies, DnuMax, W2_Node, InitRadNorm, &
      Dnu, Inu, Beta, Y_Cur, Y_Old, ActiveComposition, &
      RadRes, Conservation, TauConservation, MatterSource, &
      ConservationInventory, MatterSourceInventory, Damp, Rtol, SourceTolerance, &
      Accepted, RadiationTest, ConservationTest, SourceTest, &
      RadResNorm, SpeciesScale, H_Res, H_Scale, &
      G_Res, G_Scale, Error )
    ! sec:acceptanceexact: check radiation R (Rtol), conservation H (128*eps roundoff),
    ! and matter G (SourceTolerance) using contiguous explicit-shape sweeps.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    REAL(DP), INTENT(in)  :: DnuMax, W2_Node(nE_G*nSpecies), InitRadNorm(6)
    REAL(DP), INTENT(in)  :: Dnu(nE_G*nSpecies), Inu(3,nE_G*nSpecies), Beta(3), Y_Cur(2), Y_Old(2)
    LOGICAL,  INTENT(in)  :: ActiveComposition(2)
    REAL(DP), INTENT(in)  :: RadRes(4,nE_G*nSpecies), Conservation(6), TauConservation, MatterSource(6)
    REAL(DP), INTENT(in)  :: ConservationInventory(7), MatterSourceInventory(7)
    REAL(DP), INTENT(in)  :: Damp(4,nE_G*nSpecies), Rtol, SourceTolerance
    LOGICAL,  INTENT(out) :: Accepted
    INTEGER,  INTENT(out) :: RadiationTest(4,6), ConservationTest(7), SourceTest(7), Error
    REAL(DP), INTENT(out) :: RadResNorm(4,6), SpeciesScale(6)
    REAL(DP), INTENT(out) :: H_Res(7), H_Scale(7)
    REAL(DP), INTENT(out) :: G_Res(7), G_Scale(7)

    REAL(DP) :: DnuNorm, MomentumScale, VecNormTmp
    REAL(DP) :: MaxDnu, SumSqDnu, MaxRes(4), SumSqRes(4), SqrtW, Term
    INTEGER  :: nES, nFamilies, nMoments, iRow, iES, iField, iS, iFirst, iLast, RowIndex(7)

    Accepted         = .FALSE.
    RadiationTest    = 0
    ConservationTest = 0
    SourceTest       = 0
    RadResNorm       = Zero
    SpeciesScale     = Zero
    H_Res            = Zero
    H_Scale          = Zero
    G_Res            = Zero
    G_Scale          = Zero
    Error            = 1

    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES       = nE_G * nSpecies
    nFamilies = nSpecies / 2
    nMoments  = nFamilies + 4

    IF ( Rtol <= Zero .OR. SourceTolerance <= Zero .OR. .NOT. ( ComputeFluxNorm_Scalar( Beta ) < One ) ) RETURN
    IF ( ActiveComposition(2) .AND. nFamilies < 2 ) RETURN

    DO iES = 1, nES
      IF ( W2_Node(iES) <= Zero ) RETURN
      IF ( Dnu(iES) < Zero .OR. Dnu(iES) > DnuMax ) RETURN
      IF ( ANY( ABS( Inu(:,iES) ) > Dnu(iES) ) ) RETURN
      IF ( .NOT. ( ComputeFluxNorm_Scalar( Inu(:,iES) ) <= Dnu(iES) ) ) RETURN
      IF ( ANY( Damp(:,iES) < One ) ) RETURN
    END DO
    IF ( ANY( ConservationInventory < Zero ) .OR. ANY( MatterSourceInventory < Zero ) ) RETURN

    H_Res(1:2) = Conservation(1:2)
    H_Res(3)   = TauConservation
    H_Res(4:7) = Conservation(3:6)
    H_Scale    = ConservationInventory
    G_Res(1:2) = MatterSource(1:2)
    G_Res(3)   = Zero
    G_Res(4:7) = MatterSource(3:6)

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
        SqrtW = SQRT( W2_Node(iES) )
        Term  = ABS( SqrtW * Dnu(iES) )
        IF ( Term > MaxDnu ) MaxDnu = Term
        DO iField = 1, 4
          Term = ABS( ( SqrtW * RadRes(iField,iES) ) / Damp(iField,iES) )
          IF ( Term > MaxRes(iField) ) MaxRes(iField) = Term
        END DO
      END DO
      SumSqDnu = Zero
      SumSqRes = Zero
      DO iES = iFirst, iLast
        SqrtW = SQRT( W2_Node(iES) )
        IF ( MaxDnu > Zero ) THEN
          Term     = ( SqrtW * Dnu(iES) ) / MaxDnu
          SumSqDnu = SumSqDnu + Term * Term
        END IF
        DO iField = 1, 4
          IF ( MaxRes(iField) == Zero ) CYCLE
          Term = ( ( SqrtW * RadRes(iField,iES) ) / Damp(iField,iES) ) / MaxRes(iField)
          SumSqRes(iField) = SumSqRes(iField) + Term * Term
        END DO
      END DO
      DnuNorm          = MaxDnu * SQRT( SumSqDnu )
      SpeciesScale(iS) = MAX( DnuNorm, InitialNormScaleFraction * InitRadNorm(iS) )
      DO iField = 1, 4
        RadResNorm(iField,iS) = MaxRes(iField) * SQRT( SumSqRes(iField) )
        CALL CompareAcceptance( RadResNorm(iField,iS), SpeciesScale(iS), &
                                Rtol, Zero, Zero, RadiationTest(iField,iS), Error )
        IF ( Error /= 0 ) RETURN
      END DO
    END DO

    DO iRow = 1, nMoments
      iES = RowIndex(iRow)
      CALL CheckConservation( H_Res(iES), H_Scale(iES), ConservationTest(iES), Error )
      IF ( Error /= 0 ) RETURN
    END DO

    G_Scale = MatterSourceInventory
    DO iRow = 1, MIN( 2, nFamilies )
      G_Scale(iRow) = ABS( Y_Cur(iRow) ) + ABS( Y_Cur(iRow) + G_Res(iRow) ) &
                    + ABS( Y_Old(iRow) )
    END DO
    MomentumScale = MAXVAL( G_Scale(5:7) )
    IF ( MomentumScale > Zero ) THEN
      CALL VectorNorm2_Kernel( 3, G_Scale(5:7) / MomentumScale, 1, VecNormTmp )
      MomentumScale = MomentumScale * VecNormTmp
    END IF
    G_Scale(5:7) = MomentumScale

    DO iRow = 1, 7
      IF ( iRow == 3 ) CYCLE
      IF ( iRow <= 2 ) THEN
        IF ( iRow > nFamilies .OR. .NOT. ActiveComposition(iRow) ) CYCLE
      END IF
      CALL CompareAcceptance( G_Res(iRow), G_Scale(iRow), SourceTolerance, SQRT( TINY( One ) ), &
                              Zero, SourceTest(iRow), Error )
      IF ( Error /= 0 ) RETURN
    END DO

    Error    = 0
    Accepted = .NOT. ( ANY( RadiationTest == 2 ) &
      .OR. ANY( ConservationTest == 2 ) .OR. ANY( SourceTest == 2 ) )
  END SUBROUTINE CheckAcceptance_TwoMoment_OrderV

END MODULE TwoMoment_BalancedCollisionModule_OrderV
