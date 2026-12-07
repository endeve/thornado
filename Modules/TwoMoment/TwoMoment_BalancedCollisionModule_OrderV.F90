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
  !   - Within-family pair (Pair, NuPair, Brem):   PairGain/PairLoss(nE_G,nE_G,nF,3)
  !   - Cross-family flavor (LFE, LFC, IMD):       FlavorGain/FlavorLoss(nE_G,nE_G,2,3)
  ! Ordinary REAL(DP) arithmetic throughout; flattened bin iES = (iS-1)*nE_G + iN_E.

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

  ! Structured rate-array slots.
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
    iOp_EvalCoeff     = 5, &
    iOp_BalancedStage = 6

  INTEGER, PARAMETER, PUBLIC :: &
    iReason_None               = 0,  &
    iReason_OK                 = 1,  &
    iReason_InvalidInput       = 2,  &
    iReason_EOSRecovery        = 3,  &
    iReason_OutOfDomain        = 4,  &
    iReason_TargetFailed       = 5,  &
    iReason_CoeffFailed        = 6,  &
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

  ! Stack-buffer bin limit to eliminate per-call heap allocations on standard grids.
  INTEGER, PARAMETER, PUBLIC :: nMaxStackBins = 512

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
    CASE ( iOp_EvalCoeff )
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
    CASE ( iReason_TargetFailed )
      Reason = 'Limited equilibrium evaluation failed.'
    CASE ( iReason_CoeffFailed )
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


  PURE INTEGER FUNCTION CollisionProcessIndexOf( iProc ) RESULT( iDiag )
    ! Map physical binary collision process ID (1..9) to diagnostic column iC_*
    ! without referencing a module PARAMETER array inside DECLARE TARGET code.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iProc

    SELECT CASE ( iProc )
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


  PURE INTEGER FUNCTION ScatProcessIDOf( iScat ) RESULT( iProc )
    ! Map scattering slot (1..3) to physical process ID iProc_{NNS,NES,NMS}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iScat

    SELECT CASE ( iScat )
    CASE ( iScat_NNS )
      iProc = iProc_NNS
    CASE ( iScat_NES )
      iProc = iProc_NES
    CASE ( iScat_NMS )
      iProc = iProc_NMS
    CASE DEFAULT
      iProc = 0
    END SELECT
  END FUNCTION ScatProcessIDOf


  PURE INTEGER FUNCTION PairProcessIDOf( iPair ) RESULT( iProc )
    ! Map pair-reaction slot (1..3) to physical process ID iProc_{Pair,NuPair,Brem}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iPair

    SELECT CASE ( iPair )
    CASE ( iPair_Pair )
      iProc = iProc_Pair
    CASE ( iPair_NuPair )
      iProc = iProc_NuPair
    CASE ( iPair_Brem )
      iProc = iProc_Brem
    CASE DEFAULT
      iProc = 0
    END SELECT
  END FUNCTION PairProcessIDOf


  PURE INTEGER FUNCTION FlavorProcessIDOf( iFlav ) RESULT( iProc )
    ! Map flavor-exchange slot (1..3) to physical process ID iProc_{LFE,LFC,IMD}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iFlav

    SELECT CASE ( iFlav )
    CASE ( iFlav_LFE )
      iProc = iProc_LFE
    CASE ( iFlav_LFC )
      iProc = iProc_LFC
    CASE ( iFlav_IMD )
      iProc = iProc_IMD
    CASE DEFAULT
      iProc = 0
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

    INTEGER :: nFamilies, iS, iFamily, iChiral, iE1, iE2, iScat, iPair
    LOGICAL :: FirstScat, FirstPair, HaveLFE, HaveLFC

    HasCombinedRates = .FALSE.
    HasAnyScat       = .FALSE.
    HasAnyPair       = .FALSE.
    HasAnyFlavScat   = .FALSE.
    nFamilies        = nSpecies / 2

    ! 1. Combined within-species scattering (upper triangle iE1 > iE2)
    FirstScat = .TRUE.
    DO iScat = 1, nScatProcesses
      IF ( .NOT. Enabled(ScatProcessIDOf(iScat)) ) CYCLE
      HasAnyScat = .TRUE.
      IF ( FirstScat ) THEN
        DO iS = 1, nSpecies
          DO iE2 = 1, nE_G - 1
            DO iE1 = iE2 + 1, nE_G
              TotalScatGain(iE1,iE2,iS) = ScatGain(iE1,iE2,iS,iScat)
              TotalScatLoss(iE1,iE2,iS) = ScatLoss(iE1,iE2,iS,iScat)
            END DO
          END DO
        END DO
        FirstScat = .FALSE.
      ELSE
        DO iS = 1, nSpecies
          DO iE2 = 1, nE_G - 1
            DO iE1 = iE2 + 1, nE_G
              TotalScatGain(iE1,iE2,iS) = TotalScatGain(iE1,iE2,iS) + ScatGain(iE1,iE2,iS,iScat)
              TotalScatLoss(iE1,iE2,iS) = TotalScatLoss(iE1,iE2,iS) + ScatLoss(iE1,iE2,iS,iScat)
            END DO
          END DO
        END DO
      END IF
    END DO

    ! 2. Combined within-family pair reactions
    FirstPair = .TRUE.
    DO iPair = 1, nPairProcesses
      IF ( .NOT. Enabled(PairProcessIDOf(iPair)) ) CYCLE
      HasAnyPair = .TRUE.
      IF ( FirstPair ) THEN
        DO iFamily = 1, nFamilies
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              TotalPairGain(iE1,iE2,iFamily) = PairGain(iE1,iE2,iFamily,iPair)
              TotalPairLoss(iE1,iE2,iFamily) = PairLoss(iE1,iE2,iFamily,iPair)
            END DO
          END DO
        END DO
        FirstPair = .FALSE.
      ELSE
        DO iFamily = 1, nFamilies
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              TotalPairGain(iE1,iE2,iFamily) = TotalPairGain(iE1,iE2,iFamily) + PairGain(iE1,iE2,iFamily,iPair)
              TotalPairLoss(iE1,iE2,iFamily) = TotalPairLoss(iE1,iE2,iFamily) + PairLoss(iE1,iE2,iFamily,iPair)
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
      TargetValues, Vacancies, Gain, Loss, Error )
    ! Design eq:processbalance: preserve one canonical microscopic rate and
    ! compute the opposite rate from TargetValues/Vacancies without overflow.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)  :: IsPair, PreserveGain, StructuralZero(2)
    REAL(DP), INTENT(in)  :: RawGain, RawLoss, TargetValues(2), Vacancies(2)
    REAL(DP), INTENT(out) :: Gain, Loss
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: RawCoeff, F1, F2, LargeF, SmallF, Num, Den, VacRatio, Prod, Val

    Gain  = Zero
    Loss  = Zero
    Error = 1
    IF ( MIN( RawGain, RawLoss, MINVAL( TargetValues ), MINVAL( Vacancies ) ) < Zero ) RETURN
    IF ( MAXVAL( TargetValues ) > One .OR. MAXVAL( Vacancies ) > One ) RETURN
    IF ( IsPair .AND. PreserveGain ) RETURN
    IF ( ANY( StructuralZero .AND. TargetValues /= Zero ) ) RETURN

    Error = 4
    IF ( ANY( Vacancies <= Zero ) ) RETURN
    Gain = RawGain
    Loss = RawLoss

    IF ( ( .NOT. IsPair ) .AND. ALL( TargetValues == Zero ) ) THEN
      Error = 0
      RETURN
    END IF
    IF ( ( .NOT. IsPair ) .AND. PreserveGain .AND. TargetValues(1) == Zero ) THEN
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
      IF ( TargetValues(1) == Zero .OR. TargetValues(2) == Zero .OR. RawCoeff == Zero ) THEN
        Gain  = Zero
        Error = 0
        RETURN
      END IF
      F1     = TargetValues(1) / Vacancies(1)
      F2     = TargetValues(2) / Vacancies(2)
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
      Num      = TargetValues(2)
      Den      = TargetValues(1)
      VacRatio = Vacancies(1) / Vacancies(2)
    ELSE
      RawCoeff = RawLoss
      Num      = TargetValues(1)
      Den      = TargetValues(2)
      VacRatio = Vacancies(2) / Vacancies(1)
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
    IF ( VacRatio > One ) THEN
      IF ( Val > HUGE( One ) / VacRatio ) RETURN
    END IF
    Val = Val * VacRatio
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


  PURE LOGICAL FUNCTION InSterbenzInterval( Pop, TargetVal )
    ! Exact Sterbenz factor-2 neighborhood around TargetVal where f - F0 is exact.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Pop, TargetVal
    InSterbenzInterval = ( Pop > Zero ) .AND. ( TargetVal > Zero ) &
      .AND. ( Pop >= Half * TargetVal ) .AND. ( TargetVal >= Half * Pop )
  END FUNCTION InSterbenzInterval


  PURE REAL(DP) FUNCTION ComputeReactionCurrent &
    ( IsPair, UseDeparture, Gain, Loss, TargetA, TargetB, VacancyA, VacancyB, &
      PopA, PopB, ActualVacA, ActualVacB, DepA, DepB ) RESULT( CurrentValue )
    ! Scalar two-bin collision current in ordinary REAL(DP) (zero temporary arrays):
    ! uses the exact-zero six-term departure polynomial inside Sterbenz's factor-2
    ! interval, and the cancellation-free physical population form outside it.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in) :: IsPair, UseDeparture
    REAL(DP), INTENT(in) :: Gain, Loss, TargetA, TargetB, VacancyA, VacancyB
    REAL(DP), INTENT(in) :: PopA, PopB, ActualVacA, ActualVacB, DepA, DepB

    IF ( UseDeparture ) THEN
      IF ( IsPair ) THEN
        CurrentValue = ( ( -( Gain * VacancyB * DepA ) - ( Loss * TargetB * DepA ) ) &
                       + ( -( Gain * VacancyA * DepB ) - ( Loss * TargetA * DepB ) ) ) &
                       + ( Gain * DepA * DepB - Loss * DepA * DepB )
      ELSE
        CurrentValue = ( ( Gain * VacancyA * DepB + Loss * TargetA * DepB ) &
                       + ( -( Gain * TargetB * DepA ) - ( Loss * VacancyB * DepA ) ) ) &
                       + ( -( Gain * DepA * DepB ) + Loss * DepA * DepB )
      END IF
    ELSE
      IF ( IsPair ) THEN
        CurrentValue = ( Gain * ActualVacA ) * ActualVacB + ( -Loss * PopA ) * PopB
      ELSE
        CurrentValue = ( Gain * PopB ) * ActualVacA + ( -Loss * PopA ) * ActualVacB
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
    ( iES, iFamily, Weight, Chi, TargetValue, Population, Departure, &
      TargetCoefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for EmAb/EC.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iES, iFamily
    REAL(DP), INTENT(in)    :: Weight, Chi, TargetValue, Population, Departure
    REAL(DP), INTENT(inout) :: TargetCoefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    IF ( InSterbenzInterval( Population, TargetValue ) ) THEN
      CALL AccumulateFamilySource( ( -Weight * Chi ) * Departure, FamilySource(iFamily), SourceCorrections(iFamily) )
    ELSE
      CALL AccumulateFamilySource( Weight * Chi, TargetCoefficients(iFamily,iES), CoefficientCorrections(iFamily,iES) )
      CALL AccumulateFamilySource( ( -Weight * Chi ) * Population, FamilySource(iFamily), SourceCorrections(iFamily) )
    END IF
  END SUBROUTINE AccumulateEmissionFamilySource


  PURE SUBROUTINE AccumulateIMDFamilySource &
    ( SecondBin, ChargeSign, Loss, TargetA, TargetB, VacancyA, VacancyB, &
      PopA, PopB, ActualVacA, ActualVacB, UseDepPair, CurrentValue, PreserveProduction, &
      TargetCoefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for IMD: factors TargetB into TargetCoefficients
    ! under standard normalization when outside Sterbenz's interval and in range.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: SecondBin
    REAL(DP), INTENT(in)    :: ChargeSign, Loss, TargetA, TargetB, VacancyA, VacancyB
    REAL(DP), INTENT(in)    :: PopA, PopB, ActualVacA, ActualVacB, CurrentValue
    LOGICAL,  INTENT(in)    :: UseDepPair, PreserveProduction
    REAL(DP), INTENT(inout) :: TargetCoefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    REAL(DP) :: ProdCoeff, AbsCurr
    LOGICAL  :: FactorProd

    FactorProd = .FALSE.
    IF ( ( .NOT. PreserveProduction ) .AND. ( .NOT. UseDepPair ) .AND. ( Loss > Zero ) &
         .AND. ( TargetA > Zero ) .AND. ( TargetB > Zero ) &
         .AND. ( VacancyA > Zero ) .AND. ( VacancyB > Zero ) ) THEN
      IF ( Loss >= TINY( Loss ) / TargetA ) THEN
        ProdCoeff = Loss * TargetA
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
      AbsCurr = ( -Loss * PopA ) * PopB
      CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, TargetCoefficients(1,SecondBin), CoefficientCorrections(1,SecondBin) )
      CALL AccumulateFamilySource(  ChargeSign * AbsCurr,   FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, TargetCoefficients(2,SecondBin), CoefficientCorrections(2,SecondBin) )
      CALL AccumulateFamilySource( -ChargeSign * AbsCurr,   FamilySource(2), SourceCorrections(2) )
    ELSE
      CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource(2), SourceCorrections(2) )
    END IF
  END SUBROUTINE AccumulateIMDFamilySource


  PURE SUBROUTINE FinalizeFamilySource &
    ( TargetValues, TargetCoefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Complete per-bin TargetCoefficients sums before multiplying by TargetValues(iES).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: TargetValues(:), TargetCoefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)
    INTEGER :: iES, iFamily

    DO iES = 1, SIZE( TargetValues )
      DO iFamily = 1, 3
        CALL AccumulateFamilySource &
          ( TargetValues(iES) * ( TargetCoefficients(iFamily,iES) + CoefficientCorrections(iFamily,iES) ), &
            FamilySource(iFamily), SourceCorrections(iFamily) )
      END DO
    END DO
    FamilySource      = FamilySource + SourceCorrections
    SourceCorrections = Zero
  END SUBROUTINE FinalizeFamilySource



  SUBROUTINE ComputeCollisionSources &
    ( nE_G, nSpecies, Enabled, NumberWeights, EnergyWeights, &
      TargetValues, Vacancies, Departures, Flux, Occupations, ActualVacancies, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      NeedFamily, NeedDamping, NeedInventory, NeedNative, NeedMuonDestruction, NeedProcessDiag, &
      SourceNumber, SourceFlux, FamilySource, Production, Relaxation, AngularDamping, &
      SourceInventory, NativeSource, MuonDestruction, SourceByProcess, SpectralSourceByProcess, Error )
    ! Assemble spectral number and orthonormal flux collision sources from plain
    ! structured rate arrays using stack scratch for nES <= nMaxStackBins
    ! (zero per-call heap allocations, zero derived types, zero OPTIONAL arrays).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE_G, nSpecies
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(:), EnergyWeights(:)
    REAL(DP), INTENT(in)    :: TargetValues(:), Vacancies(:), Departures(:)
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
    REAL(DP), INTENT(inout) :: FamilySource(3), NativeSource(7)
    REAL(DP), INTENT(out)   :: Production(:), Relaxation(:), AngularDamping(:)
    REAL(DP), INTENT(out)   :: SourceInventory(7), MuonDestruction(2)
    REAL(DP), INTENT(out)   :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: TotalDampingS(nMaxStackBins), InvWS(nMaxStackBins), EnergyPerBinS(nMaxStackBins)
    REAL(DP) :: TargetCoeffS(3,nMaxStackBins), CoeffCorrS(3,nMaxStackBins)
    LOGICAL  :: InSterbenzS(nMaxStackBins)
    INTEGER  :: nES

    SourceNumber = Zero
    SourceFlux   = Zero
    Error        = 1
    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES = nE_G * nSpecies
    IF ( nES > nMaxStackBins ) RETURN

    CALL ComputeCollisionSources_Core &
      ( nE_G, nSpecies, nES, Enabled, NumberWeights, EnergyWeights, &
        TargetValues, Vacancies, Departures, Flux, Occupations, ActualVacancies, &
        Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
        TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
        TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
        PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
        NeedFamily, NeedDamping, NeedInventory, NeedNative, NeedMuonDestruction, NeedProcessDiag, &
        TotalDampingS(1:nES), InvWS(1:nES), EnergyPerBinS(1:nES), &
        TargetCoeffS(:,1:nES), CoeffCorrS(:,1:nES), InSterbenzS(1:nES), &
        SourceNumber, SourceFlux, FamilySource, Production, Relaxation, AngularDamping, &
        SourceInventory, NativeSource, MuonDestruction, SourceByProcess, SpectralSourceByProcess, Error )
  END SUBROUTINE ComputeCollisionSources


  SUBROUTINE ComputeCollisionSources_Core &
    ( nE_G, nSpecies, nES, Enabled, NumberWeights, EnergyWeights, &
      TargetValues, Vacancies, Departures, Flux, Occupations, ActualVacancies, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      NeedFamily, NeedDamping, NeedInventory, NeedNative, NeedMuonDestruction, NeedProcessDiag, &
      TotalDamping, InvW, EnergyPerBin, TargetCoefficients, CoefficientCorrections, InSterbenz, &
      SourceNumber, SourceFlux, FamilySource, Production, Relaxation, AngularDamping, &
      SourceInventory, NativeSource, MuonDestruction, SourceByProcess, SpectralSourceByProcess, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE_G, nSpecies, nES
    LOGICAL,  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(:), EnergyWeights(:)
    REAL(DP), INTENT(in)    :: TargetValues(:), Vacancies(:), Departures(:)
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
    REAL(DP), INTENT(out)   :: TotalDamping(nES), InvW(nES), EnergyPerBin(nES)
    REAL(DP), INTENT(out)   :: TargetCoefficients(3,nES), CoefficientCorrections(3,nES)
    LOGICAL,  INTENT(out)   :: InSterbenz(nES)
    REAL(DP), INTENT(inout) :: SourceNumber(:), SourceFlux(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), NativeSource(7)
    REAL(DP), INTENT(out)   :: Production(:), Relaxation(:), AngularDamping(:)
    REAL(DP), INTENT(out)   :: SourceInventory(7), MuonDestruction(2)
    REAL(DP), INTENT(out)   :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: FamilyCorrection(3), Gain, Loss, CurrentValue, IntegratedValue
    REAL(DP) :: ProdA, ProdB, DampA, DampB, DampValA, DampValB, InvWA, InvWB
    REAL(DP) :: EnergyFactor, ChargeSign, ProcessAngularOpacity, EpB
    REAL(DP) :: PopA, PopB, VacA, VacB, TB, VB, DepB
    REAL(DP) :: AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE
    INTEGER  :: nFamilies, iES, iE1, iE2, iS, iS1, iS2, iChiral, iOff1
    INTEGER  :: iScat, iPair, iFlav, iProc, iDiag, iA, iB, iFamily, iComp
    LOGICAL  :: GroupFamilyValues, IsPair, StB, UseDep, FastPath, BadRate, AllSt1, AnySt1

    Error     = 1
    nFamilies = nSpecies / 2

    IF ( NeedFamily )          FamilySource    = Zero
    IF ( NeedInventory )       SourceInventory = Zero
    IF ( NeedNative )          NativeSource    = Zero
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
    IF ( SIZE( TargetValues ) /= nES .OR. SIZE( Vacancies ) /= nES &
         .OR. SIZE( Departures ) /= nES .OR. SIZE( Flux, 1 ) /= 3 .OR. SIZE( Flux, 2 ) /= nES &
         .OR. SIZE( Occupations ) /= nES .OR. SIZE( ActualVacancies ) /= nES ) RETURN
    IF ( SIZE( Chi ) /= nES .OR. SIZE( Sigma ) /= nES ) RETURN
    IF ( ANY( Chi < Zero ) .OR. ANY( Sigma < Zero ) ) RETURN
    IF ( ANY( Enabled(iProc_LFE:iProc_IMD) ) .AND. nSpecies < 4 ) RETURN

    IF ( ANY( TargetValues < Zero ) .OR. ANY( TargetValues > One ) &
         .OR. ANY( Vacancies < Zero ) .OR. ANY( Vacancies > One ) ) RETURN
    IF ( NeedDamping .AND. ANY( Enabled ) ) THEN
      IF ( ANY( Occupations < Zero ) .OR. ANY( Occupations > One ) &
           .OR. ANY( ActualVacancies < Zero ) .OR. ANY( ActualVacancies > One ) ) RETURN
    END IF

    GroupFamilyValues = NeedFamily .AND. Enabled(iProc_IMD)
    IF ( GroupFamilyValues ) THEN
      TargetCoefficients     = Zero
      CoefficientCorrections = Zero
      FamilyCorrection       = Zero
    END IF

    DO iES = 1, nES
      TotalDamping(iES) = Chi(iES) + Sigma(iES)
      InvW(iES)         = One / NumberWeights(iES)
      InSterbenz(iES)   = InSterbenzInterval( Occupations(iES), TargetValues(iES) )
    END DO
    IF ( NeedNative .OR. NeedInventory .OR. NeedProcessDiag ) THEN
      EnergyPerBin = EnergyWeights * InvW
    END IF

    ! 1. EmAb / EC number relaxation and initial damping
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nE_G
        iES = ( iS - 1 ) * nE_G + iE1
        IF ( NeedMuonDestruction .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
          MuonDestruction(1) = MuonDestruction(1) &
            + NumberWeights(iES) * ( Chi(iES) * TargetValues(iES) ) * ActualVacancies(iES)
        END IF
        IF ( NeedDamping ) THEN
          Production(iES) = Chi(iES) * TargetValues(iES)
          Relaxation(iES) = Chi(iES)
        END IF
        SourceNumber(iES) = -Chi(iES) * Departures(iES)

        IF ( NeedFamily ) THEN
          IntegratedValue = -ChargeSign * NumberWeights(iES) * Chi(iES) * Departures(iES)
          IF ( GroupFamilyValues ) THEN
            CALL AccumulateEmissionFamilySource &
              ( iES, iFamily, ChargeSign * NumberWeights(iES), Chi(iES), &
                TargetValues(iES), Occupations(iES), Departures(iES), &
                TargetCoefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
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
        IF ( NeedNative ) NativeSource(4) = NativeSource(4) + EnergyWeights(iES) * SourceNumber(iES)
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
            iB       = iOff1 + iE2
            PopB     = Occupations(iB)
            VacB     = ActualVacancies(iB)
            TB       = TargetValues(iB)
            VB       = Vacancies(iB)
            DepB     = Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero
            AccNatE  = Zero
            AccInvE  = Zero

            IF ( FastPath .AND. ( .NOT. StB .OR. .NOT. AnySt1 ) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iA, Gain, Loss, PopA, VacA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = iE2 + 1, nE_G
                iA               = iOff1 + iE1
                Gain             = TotalScatGain(iE1,iE2,iS)
                Loss             = TotalScatLoss(iE1,iE2,iS)
                PopA             = Occupations(iA)
                VacA             = ActualVacancies(iA)
                InvWA            = InvW(iA)
                CurrentValue     = ( Gain * PopB ) * VacA + ( -Loss * PopA ) * VacB
                SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          - CurrentValue
                ProdA            = Gain * PopB
                ProdB            = Loss * PopA
                DampA            = ProdA + Loss * VacB
                DampB            = Gain * VacA + ProdB
                DampValA         = DampA * InvWA
                TotalDamping(iA) = TotalDamping(iA) + DampValA
                Relaxation(iA)   = Relaxation(iA)   + DampValA
                Production(iA)   = Production(iA)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerBin(iA) - EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END DO
              NativeSource(4)    = NativeSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE IF ( FastPath .AND. AllSt1 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iA, Gain, Loss, PopA, VacA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = iE2 + 1, nE_G
                iA               = iOff1 + iE1
                Gain             = TotalScatGain(iE1,iE2,iS)
                Loss             = TotalScatLoss(iE1,iE2,iS)
                PopA             = Occupations(iA)
                VacA             = ActualVacancies(iA)
                InvWA            = InvW(iA)
                CurrentValue     = ( ( Gain * Vacancies(iA) * DepB + Loss * TargetValues(iA) * DepB ) &
                                   + ( -( Gain * TB * Departures(iA) ) - ( Loss * VB * Departures(iA) ) ) ) &
                                   + ( -( Gain * Departures(iA) * DepB ) + Loss * Departures(iA) * DepB )
                SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          - CurrentValue
                ProdA            = Gain * PopB
                ProdB            = Loss * PopA
                DampA            = ProdA + Loss * VacB
                DampB            = Gain * VacA + ProdB
                DampValA         = DampA * InvWA
                TotalDamping(iA) = TotalDamping(iA) + DampValA
                Relaxation(iA)   = Relaxation(iA)   + DampValA
                Production(iA)   = Production(iA)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerBin(iA) - EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END DO
              NativeSource(4)    = NativeSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE
              DO iE1 = iE2 + 1, nE_G
                iA    = iOff1 + iE1
                Gain  = TotalScatGain(iE1,iE2,iS)
                Loss  = TotalScatLoss(iE1,iE2,iS)
                PopA  = Occupations(iA)
                VacA  = ActualVacancies(iA)
                InvWA = InvW(iA)
                IF ( InSterbenz(iA) .AND. StB ) THEN
                  CurrentValue = ( ( Gain * Vacancies(iA) * DepB + Loss * TargetValues(iA) * DepB ) &
                                 + ( -( Gain * TB * Departures(iA) ) - ( Loss * VB * Departures(iA) ) ) ) &
                                 + ( -( Gain * Departures(iA) * DepB ) + Loss * Departures(iA) * DepB )
                ELSE
                  CurrentValue = ( Gain * PopB ) * VacA + ( -Loss * PopA ) * VacB
                END IF
                SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          - CurrentValue
                ProdA            = Gain * PopB
                ProdB            = Loss * PopA
                DampA            = ProdA + Loss * VacB
                DampB            = Gain * VacA + ProdB
                DampValA         = DampA * InvWA
                TotalDamping(iA) = TotalDamping(iA) + DampValA
                AccDampB         = AccDampB         + DampB
                IF ( NeedDamping ) THEN
                  Relaxation(iA) = Relaxation(iA) + DampValA
                  Production(iA) = Production(iA) + ProdA * InvWA
                  AccProdB       = AccProdB       + ProdB
                END IF
                IF ( NeedNative ) NativeSource(4) = NativeSource(4) + ( EnergyPerBin(iA) - EpB ) * CurrentValue
                IF ( NeedInventory ) THEN
                  SourceInventory(4) = SourceInventory(4) &
                    + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
                END IF
              END DO
            END IF

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iB) = Relaxation(iB) + AccDampB * InvWB
              Production(iB) = Production(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iScat = 1, nScatProcesses
        iProc = ScatProcessIDOf(iScat)
        IF ( .NOT. Enabled(iProc) ) CYCLE
        iDiag = CollisionProcessIndexOf(iProc)
        DO iS = 1, nSpecies
          DO iE2 = 1, nE_G - 1
            iB       = ( iS - 1 ) * nE_G + iE2
            PopB     = Occupations(iB)
            VacB     = ActualVacancies(iB)
            TB       = TargetValues(iB)
            VB       = Vacancies(iB)
            DepB     = Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = iE2 + 1, nE_G
              iA   = ( iS - 1 ) * nE_G + iE1
              Gain = ScatGain(iE1,iE2,iS,iScat)
              Loss = ScatLoss(iE1,iE2,iS,iScat)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA   = Occupations(iA)
              VacA   = ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( .FALSE., UseDep, Gain, Loss, TargetValues(iA), TB, Vacancies(iA), VB, &
                  PopA, PopB, VacA, VacB, Departures(iA), DepB )

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          - CurrentValue

              ProdA    = Gain * PopB
              ProdB    = Loss * PopA
              DampA    = ProdA + Loss * VacB
              DampB    = Gain * VacA + ProdB
              DampValA = DampA * InvWA

              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iA) = Relaxation(iA) + DampValA
                Production(iA) = Production(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource(4) = NativeSource(4) + ( EnergyPerBin(iA) - EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( .FALSE., .FALSE., iDiag, iA, iB, Zero, CurrentValue, InvWA, InvWB, &
                    EnergyPerBin(iA) - EpB, DampValA, DampValB, EnergyWeights, Flux, &
                    SourceByProcess, SpectralSourceByProcess )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iB) = Relaxation(iB) + AccDampB * InvWB
              Production(iB) = Production(iB) + AccProdB * InvWB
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
            iB       = ( iS2 - 1 ) * nE_G + iE2
            PopB     = Occupations(iB)
            VacB     = ActualVacancies(iB)
            TB       = TargetValues(iB)
            VB       = Vacancies(iB)
            DepB     = Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero
            AccNatE  = Zero
            AccInvE  = Zero

            IF ( FastPath .AND. ( .NOT. StB .OR. .NOT. AnySt1 ) ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iA, Gain, Loss, PopA, VacA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = 1, nE_G
                iA               = iOff1 + iE1
                Gain             = TotalPairGain(iE1,iE2,iFamily)
                Loss             = TotalPairLoss(iE1,iE2,iFamily)
                PopA             = Occupations(iA)
                VacA             = ActualVacancies(iA)
                InvWA            = InvW(iA)
                CurrentValue     = ( Gain * VacA ) * VacB + ( -Loss * PopA ) * PopB
                SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          + CurrentValue
                ProdA            = Gain * VacB
                ProdB            = Gain * VacA
                DampA            = ProdA + Loss * PopB
                DampB            = ProdB + Loss * PopA
                DampValA         = DampA * InvWA
                TotalDamping(iA) = TotalDamping(iA) + DampValA
                Relaxation(iA)   = Relaxation(iA)   + DampValA
                Production(iA)   = Production(iA)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerBin(iA) + EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END DO
              NativeSource(4)    = NativeSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE IF ( FastPath .AND. AllSt1 ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iA, Gain, Loss, PopA, VacA, InvWA, CurrentValue, ProdA, ProdB, DampA, DampB, DampValA) &
              !$OMP      REDUCTION(+:AccSrcB, AccDampB, AccProdB, AccNatE, AccInvE)
#endif
              DO iE1 = 1, nE_G
                iA               = iOff1 + iE1
                Gain             = TotalPairGain(iE1,iE2,iFamily)
                Loss             = TotalPairLoss(iE1,iE2,iFamily)
                PopA             = Occupations(iA)
                VacA             = ActualVacancies(iA)
                InvWA            = InvW(iA)
                CurrentValue     = ( ( -( Gain * VB * Departures(iA) ) - ( Loss * TB * Departures(iA) ) ) &
                                   + ( -( Gain * Vacancies(iA) * DepB ) - ( Loss * TargetValues(iA) * DepB ) ) ) &
                                   + ( Gain * Departures(iA) * DepB - Loss * Departures(iA) * DepB )
                SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          + CurrentValue
                ProdA            = Gain * VacB
                ProdB            = Gain * VacA
                DampA            = ProdA + Loss * PopB
                DampB            = ProdB + Loss * PopA
                DampValA         = DampA * InvWA
                TotalDamping(iA) = TotalDamping(iA) + DampValA
                Relaxation(iA)   = Relaxation(iA)   + DampValA
                Production(iA)   = Production(iA)   + ProdA * InvWA
                AccDampB         = AccDampB         + DampB
                AccProdB         = AccProdB         + ProdB
                AccNatE          = AccNatE          + ( EnergyPerBin(iA) + EpB ) * CurrentValue
                AccInvE          = AccInvE          + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END DO
              NativeSource(4)    = NativeSource(4)    + AccNatE
              SourceInventory(4) = SourceInventory(4) + AccInvE
            ELSE
              DO iE1 = 1, nE_G
                iA    = iOff1 + iE1
                Gain  = TotalPairGain(iE1,iE2,iFamily)
                Loss  = TotalPairLoss(iE1,iE2,iFamily)
                PopA  = Occupations(iA)
                VacA  = ActualVacancies(iA)
                InvWA = InvW(iA)
                IF ( InSterbenz(iA) .AND. StB ) THEN
                  CurrentValue = ( ( -( Gain * VB * Departures(iA) ) - ( Loss * TB * Departures(iA) ) ) &
                                 + ( -( Gain * Vacancies(iA) * DepB ) - ( Loss * TargetValues(iA) * DepB ) ) ) &
                                 + ( Gain * Departures(iA) * DepB - Loss * Departures(iA) * DepB )
                ELSE
                  CurrentValue = ( Gain * VacA ) * VacB + ( -Loss * PopA ) * PopB
                END IF
                SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
                AccSrcB          = AccSrcB          + CurrentValue
                ProdA            = Gain * VacB
                ProdB            = Gain * VacA
                DampA            = ProdA + Loss * PopB
                DampB            = ProdB + Loss * PopA
                DampValA         = DampA * InvWA
                TotalDamping(iA) = TotalDamping(iA) + DampValA
                AccDampB         = AccDampB         + DampB
                IF ( NeedDamping ) THEN
                  Relaxation(iA) = Relaxation(iA) + DampValA
                  Production(iA) = Production(iA) + ProdA * InvWA
                  AccProdB       = AccProdB       + ProdB
                END IF
                IF ( NeedNative ) NativeSource(4) = NativeSource(4) + ( EnergyPerBin(iA) + EpB ) * CurrentValue
                IF ( NeedInventory ) THEN
                  SourceInventory(4) = SourceInventory(4) &
                    + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
                END IF
              END DO
            END IF

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iB) = Relaxation(iB) + AccDampB * InvWB
              Production(iB) = Production(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iPair = 1, nPairProcesses
        iProc = PairProcessIDOf(iPair)
        IF ( .NOT. Enabled(iProc) ) CYCLE
        iDiag = CollisionProcessIndexOf(iProc)
        DO iFamily = 1, nFamilies
          iS1 = 2 * iFamily - 1
          iS2 = 2 * iFamily
          DO iE2 = 1, nE_G
            iB       = ( iS2 - 1 ) * nE_G + iE2
            PopB     = Occupations(iB)
            VacB     = ActualVacancies(iB)
            TB       = TargetValues(iB)
            VB       = Vacancies(iB)
            DepB     = Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iA   = ( iS1 - 1 ) * nE_G + iE1
              Gain = PairGain(iE1,iE2,iFamily,iPair)
              Loss = PairLoss(iE1,iE2,iFamily,iPair)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA   = Occupations(iA)
              VacA   = ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( .TRUE., UseDep, Gain, Loss, TargetValues(iA), TB, Vacancies(iA), VB, &
                  PopA, PopB, VacA, VacB, Departures(iA), DepB )

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          + CurrentValue

              ProdA    = Gain * VacB
              ProdB    = Gain * VacA
              DampA    = ProdA + Loss * PopB
              DampB    = ProdB + Loss * PopA
              DampValA = DampA * InvWA

              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iA) = Relaxation(iA) + DampValA
                Production(iA) = Production(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource(4) = NativeSource(4) + ( EnergyPerBin(iA) + EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( .TRUE., .FALSE., iDiag, iA, iB, Zero, CurrentValue, InvWA, InvWB, &
                    EnergyPerBin(iA) + EpB, DampValA, DampValB, EnergyWeights, Flux, &
                    SourceByProcess, SpectralSourceByProcess )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iB) = Relaxation(iB) + AccDampB * InvWB
              Production(iB) = Production(iB) + AccProdB * InvWB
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
              VacB     = ActualVacancies(( iS2 - 1 ) * nE_G + iE2)
              AccProdB = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iA) REDUCTION(+:AccProdB)
#endif
              DO iE1 = 1, nE_G
                iA       = iOff1 + iE1
                AccProdB = AccProdB + ( FlavorLoss(iE1,iE2,iChiral,iFlav_LFE) * Occupations(iA) ) * VacB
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
              PopB     = Occupations(( iS2 - 1 ) * nE_G + iE2)
              AccProdB = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
              !$OMP SIMD PRIVATE(iA) REDUCTION(+:AccProdB)
#endif
              DO iE1 = 1, nE_G
                iA       = iOff1 + iE1
                AccProdB = AccProdB + ( FlavorGain(iE1,iE2,iChiral,iFlav_LFC) * PopB ) * ActualVacancies(iA)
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
            iB       = ( iS2 - 1 ) * nE_G + iE2
            PopB     = Occupations(iB)
            VacB     = ActualVacancies(iB)
            TB       = TargetValues(iB)
            VB       = Vacancies(iB)
            DepB     = Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iA    = iOff1 + iE1
              Gain  = TotalFlavScatGain(iE1,iE2,iChiral)
              Loss  = TotalFlavScatLoss(iE1,iE2,iChiral)
              PopA  = Occupations(iA)
              VacA  = ActualVacancies(iA)
              InvWA = InvW(iA)
              IF ( InSterbenz(iA) .AND. StB ) THEN
                CurrentValue = ( ( Gain * Vacancies(iA) * DepB + Loss * TargetValues(iA) * DepB ) &
                               + ( -( Gain * TB * Departures(iA) ) - ( Loss * VB * Departures(iA) ) ) ) &
                               + ( -( Gain * Departures(iA) * DepB ) + Loss * Departures(iA) * DepB )
              ELSE
                CurrentValue = ( Gain * PopB ) * VacA + ( -Loss * PopA ) * VacB
              END IF

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          - CurrentValue
              ProdA            = Gain * PopB
              ProdB            = Loss * PopA
              DampA            = ProdA + Loss * VacB
              DampB            = Gain * VacA + ProdB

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
              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iA) = Relaxation(iA) + DampValA
                Production(iA) = Production(iA) + ProdA * InvWA
                AccProdB       = AccProdB       + ProdB
              END IF
              IF ( NeedNative ) NativeSource(4) = NativeSource(4) + ( EnergyPerBin(iA) - EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iB) = Relaxation(iB) + AccDampB * InvWB
              Production(iB) = Production(iB) + AccProdB * InvWB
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
            iB       = ( iS2 - 1 ) * nE_G + iE2
            PopB     = Occupations(iB)
            VacB     = ActualVacancies(iB)
            TB       = TargetValues(iB)
            VB       = Vacancies(iB)
            DepB     = Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iA     = iOff1 + iE1
              Gain   = FlavorGain(iE1,iE2,iChiral,iFlav_IMD)
              Loss   = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD)
              PopA   = Occupations(iA)
              VacA   = ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              IF ( UseDep ) THEN
                CurrentValue = ( ( -( Gain * VB * Departures(iA) ) - ( Loss * TB * Departures(iA) ) ) &
                               + ( -( Gain * Vacancies(iA) * DepB ) - ( Loss * TargetValues(iA) * DepB ) ) ) &
                               + ( Gain * Departures(iA) * DepB - Loss * Departures(iA) * DepB )
              ELSE
                CurrentValue = ( Gain * VacA ) * VacB + ( -Loss * PopA ) * PopB
              END IF

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          + CurrentValue
              ProdA            = Gain * VacB
              ProdB            = Gain * VacA
              DampA            = ProdA + Loss * PopB
              DampB            = ProdB + Loss * PopA
              IF ( NeedMuonDestruction ) MuonDestruction(2) = MuonDestruction(2) + ProdA * VacA

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  CALL AccumulateIMDFamilySource &
                    ( iB, ChargeSign, Loss, TargetValues(iA), TB, Vacancies(iA), VB, &
                      PopA, PopB, VacA, VacB, UseDep, CurrentValue, PreserveIMDProduction, &
                      TargetCoefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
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
              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iA) = Relaxation(iA) + DampValA
                Production(iA) = Production(iA) + ProdA * InvWA
                AccProdB       = AccProdB       + ProdB
              END IF
              IF ( NeedNative ) NativeSource(4) = NativeSource(4) + ( EnergyPerBin(iA) + EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iB) = Relaxation(iB) + AccDampB * InvWB
              Production(iB) = Production(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iFlav = 1, nFlavProcesses
        iProc = FlavorProcessIDOf(iFlav)
        IF ( .NOT. Enabled(iProc) ) CYCLE
        iDiag  = CollisionProcessIndexOf(iProc)
        IsPair = ( iFlav == iFlav_IMD )
        DO iChiral = 1, 2
          iS1        = iChiral
          iS2        = MERGE( 5 - iChiral, iChiral + 2, IsPair )
          ChargeSign = REAL( 3 - 2 * iChiral, DP )
          DO iE2 = 1, nE_G
            iB       = ( iS2 - 1 ) * nE_G + iE2
            PopB     = Occupations(iB)
            VacB     = ActualVacancies(iB)
            TB       = TargetValues(iB)
            VB       = Vacancies(iB)
            DepB     = Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nE_G
              iA   = ( iS1 - 1 ) * nE_G + iE1
              Gain = FlavorGain(iE1,iE2,iChiral,iFlav)
              Loss = FlavorLoss(iE1,iE2,iChiral,iFlav)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA   = Occupations(iA)
              VacA   = ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( IsPair, UseDep, Gain, Loss, TargetValues(iA), TB, Vacancies(iA), VB, &
                  PopA, PopB, VacA, VacB, Departures(iA), DepB )

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              IF ( IsPair ) THEN
                AccSrcB      = AccSrcB + CurrentValue
                ProdA        = Gain * VacB
                ProdB        = Gain * VacA
                DampA        = ProdA + Loss * PopB
                DampB        = ProdB + Loss * PopA
                EnergyFactor = EnergyPerBin(iA) + EpB
              ELSE
                AccSrcB      = AccSrcB - CurrentValue
                ProdA        = Gain * PopB
                ProdB        = Loss * PopA
                DampA        = ProdA + Loss * VacB
                DampB        = Gain * VacA + ProdB
                EnergyFactor = EnergyPerBin(iA) - EpB
              END IF

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  IF ( IsPair ) THEN
                    CALL AccumulateIMDFamilySource &
                      ( iB, ChargeSign, Loss, TargetValues(iA), TB, Vacancies(iA), VB, &
                        PopA, PopB, VacA, VacB, UseDep, CurrentValue, PreserveIMDProduction, &
                        TargetCoefficients, CoefficientCorrections, FamilySource, FamilyCorrection )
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
                IF ( iFlav == iFlav_LFE ) THEN
                  MuonDestruction(2) = MuonDestruction(2) + ProdB * VacB
                ELSE
                  MuonDestruction(2) = MuonDestruction(2) + ProdA * VacA
                END IF
              END IF

              DampValA         = DampA * InvWA
              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation(iA) = Relaxation(iA) + DampValA
                Production(iA) = Production(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource(4) = NativeSource(4) + EnergyFactor * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory(4) = SourceInventory(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( IsPair, .TRUE., iDiag, iA, iB, ChargeSign, CurrentValue, InvWA, InvWB, &
                    EnergyFactor, DampValA, DampValB, EnergyWeights, Flux, &
                    SourceByProcess, SpectralSourceByProcess )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation(iB) = Relaxation(iB) + AccDampB * InvWB
              Production(iB) = Production(iB) + AccProdB * InvWB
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
      DO iComp = 1, 3
        IF ( NeedNative ) THEN
          NativeSource(4+iComp) = NativeSource(4+iComp) &
            + EnergyWeights(iES) * SourceFlux(iComp,iES)
        END IF
        IF ( NeedInventory ) THEN
          SourceInventory(4+iComp) = SourceInventory(4+iComp) &
            + EnergyWeights(iES) * TotalDamping(iES) * ABS( Flux(iComp,iES) )
        END IF
      END DO
    END DO

    IF ( GroupFamilyValues ) THEN
      CALL FinalizeFamilySource &
        ( TargetValues, TargetCoefficients, CoefficientCorrections, &
          FamilySource, FamilyCorrection )
    END IF
    IF ( NeedNative ) NativeSource(1:3) = FamilySource
    Error = 0
  END SUBROUTINE ComputeCollisionSources_Core


  PURE SUBROUTINE RecordPairDiagnostics &
    ( IsPair, IsFlavor, iDiag, iA, iB, ChargeSign, CurrentValue, InvWA, InvWB, &
      EnergyFactor, DampValA, DampValB, EnergyWeights, Flux, &
      SourceByProcess, SpectralSourceByProcess )
    ! Shared per-process diagnostic accumulation (only executed on accepted stage).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)    :: IsPair, IsFlavor
    INTEGER,  INTENT(in)    :: iDiag, iA, iB
    REAL(DP), INTENT(in)    :: ChargeSign, CurrentValue, InvWA, InvWB, EnergyFactor
    REAL(DP), INTENT(in)    :: DampValA, DampValB, EnergyWeights(:), Flux(:,:)
    REAL(DP), INTENT(inout) :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)

    SpectralSourceByProcess(1,iA,iDiag) = SpectralSourceByProcess(1,iA,iDiag) + CurrentValue * InvWA
    IF ( IsPair ) THEN
      SpectralSourceByProcess(1,iB,iDiag) = SpectralSourceByProcess(1,iB,iDiag) + CurrentValue * InvWB
    ELSE
      SpectralSourceByProcess(1,iB,iDiag) = SpectralSourceByProcess(1,iB,iDiag) - CurrentValue * InvWB
    END IF
    IF ( IsFlavor ) THEN
      SourceByProcess(1,iDiag) = SourceByProcess(1,iDiag) + ChargeSign * CurrentValue
      SourceByProcess(2,iDiag) = SourceByProcess(2,iDiag) - ChargeSign * CurrentValue
    END IF
    SourceByProcess(4,iDiag)   = SourceByProcess(4,iDiag) + EnergyFactor * CurrentValue
    SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
      - EnergyWeights(iA) * DampValA * Flux(:,iA) - EnergyWeights(iB) * DampValB * Flux(:,iB)
    SpectralSourceByProcess(2:4,iA,iDiag) = SpectralSourceByProcess(2:4,iA,iDiag) - DampValA * Flux(:,iA)
    SpectralSourceByProcess(2:4,iB,iDiag) = SpectralSourceByProcess(2:4,iB,iDiag) - DampValB * Flux(:,iB)
  END SUBROUTINE RecordPairDiagnostics


  SUBROUTINE ComputeMovingIncrement &
    ( DnuOld, InuOld_Ortho, BetaOld, dDnu, dInu_Ortho, dBeta, &
      NativeIncrement, ExchangeIncrement, FrameRemainder, Error, Dnu_Option, Inu_Ortho_Option )
    ! Exact finite O(v) frame-moment increments in orthonormal coordinates (c = 1).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: DnuOld, InuOld_Ortho(3), BetaOld(3), dDnu, dInu_Ortho(3), dBeta(3)
    REAL(DP), INTENT(out) :: NativeIncrement(4), ExchangeIncrement(4), FrameRemainder(4)
    INTEGER,  INTENT(out) :: Error
    REAL(DP), INTENT(in), OPTIONAL :: Dnu_Option, Inu_Ortho_Option(3)

    REAL(DP) :: OldP(3,3), PressureInc(3,3), Beta(3), AlphaVal, KappaVal(3)

    NativeIncrement   = Zero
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
    NativeIncrement(1)     = dDnu + AlphaVal
    NativeIncrement(2:4)   = dInu_Ortho + KappaVal
    ExchangeIncrement(1)   = dDnu + Two * AlphaVal
    ExchangeIncrement(2:4) = NativeIncrement(2:4) + Beta * dDnu + dBeta * DnuOld
    FrameRemainder(1)      = DOT_PRODUCT( dBeta, InuOld_Ortho ) - DOT_PRODUCT( Beta, KappaVal )
    FrameRemainder(2:4)    = dBeta * DnuOld - Beta * AlphaVal
    Error = 0
  END SUBROUTINE ComputeMovingIncrement


  SUBROUTINE ComputeMovingMoments( Dnu, Inu_Ortho, Beta, NativeMoments, ExchangeMoments, Error )
    ! First-order moving-frame native and exchange moments in orthonormal coordinates (c = 1).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Dnu, Inu_Ortho(3), Beta(3)
    REAL(DP), INTENT(out) :: NativeMoments(4), ExchangeMoments(4)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Pressure(3,3), FluxDot

    NativeMoments   = Zero
    ExchangeMoments = Zero
    CALL ComputeMinerboPressure_Scalar( Dnu, Inu_Ortho, Pressure, Error )
    IF ( Error /= 0 ) RETURN
    FluxDot              = DOT_PRODUCT( Beta, Inu_Ortho )
    NativeMoments(1)     = Dnu + FluxDot
    NativeMoments(2:4)   = Inu_Ortho + MATMUL( Pressure, Beta )
    ExchangeMoments(1)   = Dnu + Two * FluxDot
    ExchangeMoments(2:4) = NativeMoments(2:4) + Beta * Dnu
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

    REAL(DP) :: Weighted(nMaxStackBins), NormValue
    INTEGER  :: nES, iS, iField, iFirst, iLast

    Error                = 1
    InitialRadiationNorm = Zero
    IF ( nE_G < 1 .OR. nE_G > nMaxStackBins .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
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

    REAL(DP) :: HFull(7), GFull(7), SourceScale(7), PopNorm, MomentumScale
    REAL(DP) :: Weighted(nMaxStackBins), UnitValues(nMaxStackBins)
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

    IF ( nE_G < 1 .OR. nE_G > nMaxStackBins .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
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
                                  UnitValues(1:nE_G), Weighted(1:nE_G), PopNorm, Error )
      IF ( Error /= 0 ) RETURN
      SpeciesScale(iS) = MAX( PopNorm, 0.01_DP * InitialRadiationNorm(iS) )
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
      CALL VectorNorm2_Kernel( 3, SourceScale(5:7) / MomentumScale, 1, PopNorm )
      MomentumScale = MomentumScale * PopNorm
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
