MODULE TwoMoment_BalancedCollisionModule_OrderV

  ! Consolidated GPU-native collision-stage module for the conserved-variable,
  ! roundoff-balanced Order-V neutrino-matter solver (authoritative design
  ! sec:couplednative, sec:limitedincoming, sec:netexchangegrouping,
  ! sec:coupledandersonfinitebalance, sec:acceptanceexact).
  !
  ! Ownership:
  !   - InitializeBalancedPoints_Range: point setup, reaction-group topology,
  !     pure-scalar incoming Anderson C2P recovery, entry cone limiting tallies,
  !     and signed input energy defect.
  !   - RecoverStateAndEquilibrium_Range: cold-path primitive/EOS T(E) recovery
  !     and delegation to ComputeMatterEquilibrium_Range.
  !   - EvaluateResidualAndAcceptance_Range: per-node collision sources (inlined
  !     directly against BalancedWorkspace arrays, zero cross-TU local arrays),
  !     deterministic ascending sums, scaled L2 species norms, physical
  !     conservation/source/radiation acceptance checks, and lazy C2P check.
  !   - RecoverPrimitiveNode / RecoverPrimitiveState: pure-scalar node/point
  !     Anderson C2P recovery and finite energy conservation.
  !   - Shared scalar collision helpers (InSterbenzInterval, ComputeReactionCurrent,
  !     AccumulateFamilySource, CheckConservation, CompareAcceptance) and
  !     host-only ComputeCollisionSources_ProcessDiag.
  !
  ! Ordinary REAL(DP) arithmetic only; zero local stack arrays passed across
  ! DECLARE TARGET boundaries; zero dynamic indexing of small local arrays;
  ! zero runtime THREAD_LIMIT clauses; zero GOTO/STOP statements.

  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeFluxNorm_Scalar, ComputeVectorNorm3_Scalar, &
    ComputeMinerboPressureDotBeta_Scalar, ComputeMinerboPressureIncDotBeta_Scalar
  USE TwoMoment_UtilitiesModule, ONLY: &
    InitializeIncomingRadiation_Scalar, RecoverIncoming_TwoMoment_Scalar
  USE TwoMoment_BalancedWorkspaceModule_OrderV
  USE TwoMoment_BalancedOpacitiesModule_OrderV, ONLY: &
    ComputeMatterEquilibrium_Range

  IMPLICIT NONE
  PRIVATE

  ! Re-export shared constants and status formatter from BalancedWorkspace.
  PUBLIC :: iC_EmAb, iC_Iso, iC_NNS, iC_NES, iC_Pair, iC_NuPair, iC_Brem, &
            iC_NMS, iC_LFE, iC_LFC, iC_IMD, nC
  PUBLIC :: iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, &
            iProc_NMS, iProc_LFE, iProc_LFC, iProc_IMD, nCollisionProcesses
  PUBLIC :: iScat_NNS, iScat_NES, iScat_NMS, nScatProcesses
  PUBLIC :: iPair_Pair, iPair_NuPair, iPair_Brem, nPairProcesses
  PUBLIC :: iFlav_LFE, iFlav_LFC, iFlav_IMD, nFlavProcesses
  PUBLIC :: nMaxEnergySpeciesNodes, InitialNormScaleFraction
  PUBLIC :: iStage_None, iStage_Config, iStage_MuonMethod, iStage_Init, &
            iStage_EOSRecovery, iStage_EvalCoefficients, iStage_BalancedStage
  PUBLIC :: iReason_None, iReason_OK, iReason_InvalidInput, iReason_EOSRecovery, &
            iReason_OutOfDomain, iReason_Dnu0Failed, iReason_CoefficientsFailed, &
            iReason_MuonMethod, iReason_IncomingRecovery, iReason_InitialRecovery, &
            iReason_InitialResidual, iReason_InitialAccept, iReason_AcceptCheck, iReason_MapFailed, &
            iReason_RestrictFailed, iReason_AndersonFailed, iReason_BudgetExhausted, &
            iReason_FinalDiagFailed, iReason_PrimitiveRecovery, iReason_ConservationFailed, &
            iReason_SourceFailed, iReason_ZeroAdvance, iReason_LeptonInvert, &
            iReason_FlavorInvert, iReason_NumberMomentCorrection, &
            iReason_WorkspaceNotReady, iReason_InteractionsDisabled, iReason_Accepted
  PUBLIC :: GetFlavorProcessID, DescribeBalancedStatus

  ! Public collision-stage procedures and shared scalar helpers.
  PUBLIC :: InitializeBalancedPoints_Range
  PUBLIC :: RecoverStateAndEquilibrium_Range
  PUBLIC :: EvaluateResidualAndAcceptance_Range
  PUBLIC :: RecoverPrimitiveNode
  PUBLIC :: RecoverPrimitiveState
  PUBLIC :: InSterbenzInterval, ComputeReactionCurrent
  PUBLIC :: AccumulateFamilySource
  PUBLIC :: CheckConservation, CompareAcceptance
  PUBLIC :: ComputeCollisionSources_ProcessDiag

CONTAINS

  ! ===========================================================================
  ! Shared scalar reaction, compensated-summation, and acceptance helpers
  ! ===========================================================================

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


  PURE REAL(DP) FUNCTION SafeDivDP( Num, Den ) RESULT( Quotient )
    ! Subnormal-safe binary64 quotient Num / Den (2**64 power-of-two rescaling
    ! when |Den| < TINY(1) prevents rcp(subnormal) = Inf under -h fp2=approx).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Num, Den
    REAL(DP), PARAMETER  :: SubnormalScale = 18446744073709551616.0_DP

    IF ( ABS( Den ) < TINY( One ) ) THEN
      Quotient = ( Num * SubnormalScale ) / ( Den * SubnormalScale )
    ELSE
      Quotient = Num / Den
    END IF
  END FUNCTION SafeDivDP


  PURE ELEMENTAL LOGICAL FUNCTION IsFiniteDP( X )
    ! Module-local IEEE-754 binary64 finiteness bitmask (identical to
    ! ArrayUtilitiesModule%IsFiniteDP) so CCE 21 inlines it in device kernels
    ! without cross-module call/spill overhead.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: X
    INTEGER(INT64), PARAMETER :: ExponentMask = ISHFT( 2047_INT64, 52 )

    IsFiniteDP = ( IAND( TRANSFER( X, 0_INT64 ), ExponentMask ) /= ExponentMask )
  END FUNCTION IsFiniteDP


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


  ! ===========================================================================
  ! Stage 0: Point initialization, reaction-group topology, incoming Anderson C2P
  ! ===========================================================================

  SUBROUTINE InitializeBalancedPoints_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Initialize point arrays, build reaction-group topology, recover incoming
    ! radiation via pure-scalar Anderson C2P, tally entry cone limiting separately,
    ! and compute signed energy defects for iX = iX_Start..iX_End.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    INTEGER  :: iX, nES, iES, iS, iS2, iE, iFamily, iFP, iFP0, iRow, iProc, RecIters, Error
    INTEGER  :: gA, gB, gKeep, gDrop, iGroup, iPass
    LOGICAL  :: IsSpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor
    REAL(DP) :: LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyDef
    REAL(DP) :: DI1, DI2, DI3, DI4, Res1, Res2, Res3, Res4
    REAL(DP) :: LimExch1, LimExch2, LimExch3, LimExch4
    REAL(DP) :: dLim1, dLim2, dLim3, dLim4
    INTEGER  :: nRangePoints, nPointNodes, iPointNode, nActiveInit, NodeErrLoc, NodeIterLoc
    INTEGER  :: nChunkMuonEmAb, nChunkFlavor, nSingleEmAb, nPass1, nPass2, nChunkEC
    INTEGER(INT64) :: PackedInit1, PackedInit2
    LOGICAL  :: HasInvalidNode, HasSingleEmAb
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkPt, nTeamsPt
#endif

    nES            = nE_G * nSpecies
    nRangePoints   = MAX( 0, iX_End - iX_Start + 1 )
    PackedInit1    = 0_INT64
    PackedInit2    = 0_INT64

    ! --- Kernel 0A: Per-point metadata, reaction-group topology, and bypass check ---
#if defined(THORNADO_OMP_OL)
    nChunkPt = ComputeOMPTeamChunkSize( nRangePoints )
    nTeamsPt = ComputeOMPTeamCount( nRangePoints, nChunkPt )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iS, iS2, iES, iFamily, iFP, iRow, iProc, gA, gB, gKeep, gDrop, iGroup, iPass, &
    !$OMP          IsSpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor, HasSingleEmAb ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Cap, InteractionsEnabled, &
    !$OMP               CollectProcessSources, MaxUpdates ) &
    !$OMP REDUCTION( +: PackedInit1, PackedInit2 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iS, iS2, iES, iFamily, iFP, iRow, iProc, gA, gB, gKeep, gDrop, iGroup, iPass, &
    !$ACC          IsSpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor, HasSingleEmAb ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Cap, InteractionsEnabled, &
    !$ACC               CollectProcessSources, MaxUpdates ) &
    !$ACC REDUCTION( +: PackedInit1, PackedInit2 )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      StatusCode(iX)         = 1
      StageCode(iX)          = iStage_BalancedStage
      ReasonCode(iX)         = iReason_WorkspaceNotReady
      IterCount(iX)          = 0
      DO iRow = 1, nWorkCounts
        WorkCounts(iRow,iX)  = 0
      END DO
      T(iX)                  = T_old(iX)
      Ye(iX)                 = Ye_old(iX)
      Ym(iX)                 = Ym_old(iX)
      E(iX)                  = E_old(iX)
      V(1,iX)                = V_old(1,iX)
      V(2,iX)                = V_old(2,iX)
      V(3,iX)                = V_old(3,iX)
      T_Guess(iX)            = T_old(iX)
      DO iRow = 1, 6
        dMatterExchange(iRow,iX)     = Zero
      END DO
      DO iRow = 1, 7
        dLim_Moments(iRow,iX)     = Zero
        dLim_Cap(iRow,iX)         = Zero
        ConservationRes(iRow,iX)            = Zero
        ConservationInv(iRow,iX)          = Zero
        ConservationTest(iRow,iX) = 0
        SourceRes(iRow,iX)            = Zero
        SourceResScale(iRow,iX)          = Zero
        SourceTest(iRow,iX)       = 0
        ConservedSource(iRow,iX)     = Zero
        SourceInventory(iRow,iX)        = Zero
      END DO
      DO iS = 1, nMaxSpecies
        InitRadNorm(iS,iX)   = Zero
        FirstRadScale(iS,iX) = Zero
        SpeciesScale(iS,iX)  = Zero
        DO iRow = 1, nConservedMoments
          RadResNorm(iRow,iS,iX)    = Zero
          RadiationTest(iRow,iS,iX) = 0
        END DO
      END DO
      FamilySource(1,iX)     = Zero
      FamilySource(2,iX)     = Zero
      FamilySource(3,iX)     = Zero
      IF ( HasDiagnostics ) THEN
        DO iProc = 1, nC
          DO iRow = 1, 7
            MomentSourceByProcess(iRow,iProc,iX) = Zero
          END DO
        END DO
      END IF

      IF ( .NOT. SolverInitialized .OR. iX < 1 .OR. iX > Workspace_nX_P ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( Workspace_nE_G /= nE_G .OR. Workspace_nSpecies /= nSpecies .OR. Workspace_nES /= nES ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( CollectProcessSources .AND. .NOT. HasDiagnostics ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( dt < Zero .OR. MaxUpdates < 0 ) THEN
        ReasonCode(iX)  = iReason_InvalidInput
        PointStatus(iX) = -1
        CYCLE
      END IF

      HasScat    = ( Enabled(iProc_NNS,iX) .OR. Enabled(iProc_NES,iX) &
                     .OR. Enabled(iProc_NMS,iX) ) .AND. ( nE_G > 1 )
      HasPair    = Enabled(iProc_Pair,iX) .OR. Enabled(iProc_NuPair,iX) &
                   .OR. Enabled(iProc_Brem,iX)
      HasLFE_LFC = Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX)
      HasIMD     = Enabled(iProc_IMD,iX)
      HasFlavor  = HasLFE_LFC .OR. HasIMD

      DO iS = 1, nMaxSpecies
        SpeciesGroup(iS,iX) = 0
      END DO
      DO iS = 1, nSpecies
        SpeciesGroup(iS,iX) = iS
      END DO

      IF ( HasPair ) THEN
        DO iFamily = 1, nSpecies / 2
          gA = SpeciesGroup(2*iFamily - 1, iX)
          gB = SpeciesGroup(2*iFamily, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasLFE_LFC .AND. nSpecies >= 4 ) THEN
        DO iS = 1, 2
          gA = SpeciesGroup(iS, iX)
          gB = SpeciesGroup(iS + 2, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( HasIMD .AND. nSpecies >= 4 ) THEN
        DO iS = 1, 2
          gA = SpeciesGroup(iS, iX)
          gB = SpeciesGroup(5 - iS, iX)
          IF ( gA /= gB ) THEN
            gKeep = MIN( gA, gB )
            gDrop = MAX( gA, gB )
            DO iS2 = 1, nSpecies
              IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
            END DO
          END IF
        END DO
      END IF

      IF ( ActiveMatter(2,iX) .AND. ( EmAbECIso(2,iX) .OR. HasFlavor ) .AND. nSpecies >= 4 ) THEN
        ! Muon matter-lepton destruction couples nu_mu (3) and nubar_mu (4)
        ! through Ym even when Pair/NuPair/Brem are disabled.
        gA = SpeciesGroup(3, iX)
        gB = SpeciesGroup(4, iX)
        IF ( gA /= gB ) THEN
          gKeep = MIN( gA, gB )
          gDrop = MAX( gA, gB )
          DO iS2 = 1, nSpecies
            IF ( SpeciesGroup(iS2,iX) == gDrop ) SpeciesGroup(iS2,iX) = gKeep
          END DO
        END IF
      END IF

      nGroups(iX)             = 0
      DO iGroup = 1, nMaxSpecies
        GroupSpeciesCount(iGroup,iX) = 0
        GroupHasPair(iGroup,iX)      = .FALSE.
        GroupHasFlavor(iGroup,iX)    = .FALSE.
        DO iS = 1, nMaxSpecies
          GroupSpecies(iS,iGroup,iX) = 0
        END DO
      END DO
      DO iS = 1, nSpecies
        IsSpeciesActive = HasScat .OR. HasPair .OR. ( HasFlavor .AND. nSpecies >= 4 .AND. iS <= 4 ) &
          .OR. ( ActiveMatter(2,iX) .AND. EmAbECIso(2,iX) .AND. nSpecies >= 4 .AND. ( iS == 3 .OR. iS == 4 ) )
        IF ( .NOT. IsSpeciesActive ) THEN
          SpeciesGroup(iS,iX) = 0
          CYCLE
        END IF
        gA = SpeciesGroup(iS,iX)
        IF ( gA == iS ) THEN
          nGroups(iX) = nGroups(iX) + 1
          iGroup      = nGroups(iX)
        ELSE
          iGroup      = SpeciesGroup(gA,iX)
        END IF
        SpeciesGroup(iS,iX)                                    = iGroup
        GroupSpeciesCount(iGroup,iX)                           = GroupSpeciesCount(iGroup,iX) + 1
        GroupSpecies(GroupSpeciesCount(iGroup,iX), iGroup, iX) = iS
        IF ( HasPair )                 GroupHasPair(iGroup,iX)   = .TRUE.
        IF ( iS <= 4 .AND. HasFlavor ) GroupHasFlavor(iGroup,iX) = .TRUE.
        IF ( iS <= 4 .AND. HasIMD )    GroupHasPair(iGroup,iX)   = .TRUE.
      END DO

      ! Partition reaction groups into family-disjoint passes (1 pass whenever
      ! neutrino and antineutrino of every family belong to the same group,
      ! e.g. whenever Pair/NuPair/Brem is active; at most 2 passes otherwise).
      nGroupPasses(iX)        = 0
      DO iGroup = 1, nMaxSpecies
        GroupPass(iGroup,iX) = 0
      END DO
      DO iPass = 1, 2
        PassFlavorGroup(iPass,iX) = 0
        DO iFamily = 1, nTotalFamilies
          PassFamilyGroup(iFamily,iPass,iX) = 0
        END DO
      END DO
      DO iGroup = 1, nGroups(iX)
        iPass = 1
        DO iS2 = 1, GroupSpeciesCount(iGroup,iX)
          iFamily = ( GroupSpecies(iS2, iGroup, iX) + 1 ) / 2
          IF ( PassFamilyGroup(iFamily, 1, iX) /= 0 ) iPass = 2
        END DO
        GroupPass(iGroup,iX) = iPass
        IF ( iPass > nGroupPasses(iX) ) nGroupPasses(iX) = iPass
        DO iS2 = 1, GroupSpeciesCount(iGroup,iX)
          iFamily = ( GroupSpecies(iS2, iGroup, iX) + 1 ) / 2
          PassFamilyGroup(iFamily, iPass, iX) = iGroup
        END DO
        IF ( GroupHasFlavor(iGroup,iX) ) PassFlavorGroup(iPass,iX) = iGroup
      END DO

      ! Matter Anderson slots (FamilyOffset+1..nVar_FP) are zeroed here;
      ! radiation slots (1..FamilyOffset) are zeroed in parallel per-(iX,iES) in Kernel 0B.
      DO iFP = FamilyOffset + 1, nVar_FP
        U_FP(iFP,iX) = Zero
        G_FP(iFP,iX) = Zero
        F_FP(iFP,iX) = Zero
      END DO
      DO iRow = 1, nHist_FP
        Alpha_FP(iRow,iX) = Zero
      END DO
      IF ( CollectProcessSources ) THEN
        DO iProc = 1, nC
          DO iES = 1, nES
            SpeciesSourceByProcess(1,iES,iProc,iX) = Zero
            SpeciesSourceByProcess(2,iES,iProc,iX) = Zero
            SpeciesSourceByProcess(3,iES,iProc,iX) = Zero
            SpeciesSourceByProcess(4,iES,iProc,iX) = Zero
          END DO
        END DO
      END IF

      AndersonHistoryCount(iX)         = 0
      InitEval(iX)        = .TRUE.
      HasGuessT(iX)       = .FALSE.
      HaveCoeffState(iX)  = .FALSE.
      LastHaveMu_mu(iX)   = .FALSE.
      ReuseNonMuon(iX)    = .FALSE.
      ReuseMuon(iX)       = .FALSE.
      LastCoeffT(iX)      = Zero
      LastCoeffYe(iX)     = Zero
      LastCoeffYm(iX)     = Zero
      LastCoeffYp(iX)     = Zero
      LastCoeffMu_mu(iX)  = Zero
      AcceptReady(iX)     = .FALSE.
      ValuesReady(iX)     = .FALSE.
      Dnu_0_Ready(iX)     = .FALSE.
      RatesReady(iX)      = .FALSE.
      ActualCoeffs(iX)    = .FALSE.
      PreserveIMDProduction(iX) = .FALSE.
      HasCombinedReactions(iX)     = .FALSE.
      HasAnyScat(iX)      = .FALSE.
      HasAnyPair(iX)      = .FALSE.
      HasAnyFlavScat(iX)  = .FALSE.
      HaveMu_e(iX)        = .FALSE.
      HaveMu_mu(iX)       = .FALSE.
      HaveMu_np(iX)       = .FALSE.
      Mu_e(iX)            = Zero
      Mu_mu(iX)           = Zero
      Mu_n(iX)            = Zero
      Mu_p(iX)            = Zero
      MuonPairCap(iX)     = Zero
      MuonDestructionRate(1,iX)     = Zero
      MuonDestructionRate(2,iX)     = Zero

      IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
        DO iES = 1, nES
          Dnu(iES,iX)       = DI_InitialGuess(1,iES,iX)
          Inu(1,iES,iX)     = DI_InitialGuess(2,iES,iX)
          Inu(2,iES,iX)     = DI_InitialGuess(3,iES,iX)
          Inu(3,iES,iX)     = DI_InitialGuess(4,iES,iX)
          dDnu_Eq(iES,iX)   = Zero
          EquilibriumIsZero(iES,iX)  = .FALSE.
          dNF(1,iES,iX)     = Zero; dNF(2,iES,iX)     = Zero; dNF(3,iES,iX)     = Zero; dNF(4,iES,iX)     = Zero
          dNF_EntryLimit(1,iES,iX) = Zero
          dNF_EntryLimit(2,iES,iX) = Zero
          dNF_EntryLimit(3,iES,iX) = Zero
          dNF_EntryLimit(4,iES,iX) = Zero
          dDI(1,iES,iX)     = Zero; dDI(2,iES,iX)     = Zero; dDI(3,iES,iX)     = Zero; dDI(4,iES,iX)     = Zero
        END DO
        StatusCode(iX)  = 0
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_InteractionsDisabled
        PointStatus(iX) = 2
        CYCLE
      END IF
      PackedInit1 = PackedInit1 + 1_INT64
      IF ( EmAbECIso(2,iX) ) PackedInit1 = PackedInit1 + ISHFT( 1_INT64, 20 )
      IF ( HasFlavor )       PackedInit1 = PackedInit1 + ISHFT( 1_INT64, 40 )
      HasSingleEmAb = .FALSE.
      DO iS = 1, nSpecies
        IF ( SpeciesGroup(iS,iX) == 0 ) HasSingleEmAb = .TRUE.
      END DO
      IF ( HasSingleEmAb )         PackedInit2 = PackedInit2 + 1_INT64
      IF ( nGroupPasses(iX) >= 1 ) PackedInit2 = PackedInit2 + ISHFT( 1_INT64, 15 )
      IF ( nGroupPasses(iX) >= 2 ) PackedInit2 = PackedInit2 + ISHFT( 1_INT64, 30 )
      IF ( EmAbECIso(3,iX) )       PackedInit2 = PackedInit2 + ISHFT( 1_INT64, 45 )
    END DO

    nActiveInit    = INT( IAND( PackedInit1, 1048575_INT64 ) )
    nChunkMuonEmAb = INT( IAND( ISHFT( PackedInit1, -20 ), 1048575_INT64 ) )
    nChunkFlavor   = INT( ISHFT( PackedInit1, -40 ) )
    nSingleEmAb    = INT( IAND( PackedInit2, 32767_INT64 ) )
    nPass1         = INT( IAND( ISHFT( PackedInit2, -15 ), 32767_INT64 ) )
    nPass2         = INT( IAND( ISHFT( PackedInit2, -30 ), 32767_INT64 ) )
    nChunkEC       = INT( ISHFT( PackedInit2, -45 ) )

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    ChunkHasMuonEmAb    = ( nChunkMuonEmAb > 0 )
    ChunkHasFlavor      = ( nChunkFlavor   > 0 )
    ChunkHasSingleEmAb  = ( nSingleEmAb    > 0 )
    ChunkHasEC          = ( nChunkEC       > 0 )
    ChunkMaxGroupPasses = MERGE( 2, MERGE( 1, 0, nPass1 > 0 ), nPass2 > 0 )
#endif

    IF ( nActiveInit == 0 ) RETURN

    ! --- Kernel 0B: Parallel per-(iX,iES) pure-scalar incoming radiation C2P recovery ---
    nPointNodes = nRangePoints * nES
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, iFP0, NodeIterLoc, NodeErrLoc, &
    !$OMP          DI1, DI2, DI3, DI4, Res1, Res2, Res3, Res4, &
    !$OMP          LimExch1, LimExch2, LimExch3, LimExch4, dLim1, dLim2, dLim3, dLim4 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, Cap, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, iFP0, NodeIterLoc, NodeErrLoc, &
    !$ACC          DI1, DI2, DI3, DI4, Res1, Res2, Res3, Res4, &
    !$ACC          LimExch1, LimExch2, LimExch3, LimExch4, dLim1, dLim2, dLim3, dLim4 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, Cap, MaxRecoveryIterations )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 ) THEN
        NodeError(iES,iX)     = 0
        NodeIterCount(iES,iX) = 0
        CYCLE
      END IF
      iFP0 = nConservedMoments * ( iES - 1 )
      U_FP(iFP0+1,iX)   = Zero; U_FP(iFP0+2,iX) = Zero; U_FP(iFP0+3,iX) = Zero; U_FP(iFP0+4,iX) = Zero
      G_FP(iFP0+1,iX)   = Zero; G_FP(iFP0+2,iX) = Zero; G_FP(iFP0+3,iX) = Zero; G_FP(iFP0+4,iX) = Zero
      F_FP(iFP0+1,iX)   = Zero; F_FP(iFP0+2,iX) = Zero; F_FP(iFP0+3,iX) = Zero; F_FP(iFP0+4,iX) = Zero
      dNF(1,iES,iX)     = Zero; dNF(2,iES,iX) = Zero; dNF(3,iES,iX) = Zero; dNF(4,iES,iX) = Zero
      dDI(1,iES,iX)     = Zero; dDI(2,iES,iX) = Zero; dDI(3,iES,iX) = Zero; dDI(4,iES,iX) = Zero
      EquilibriumIsZero(iES,iX)  = .FALSE.
      dNF_Cap(1,iES,iX) = Zero; dNF_Cap(2,iES,iX) = Zero; dNF_Cap(3,iES,iX) = Zero; dNF_Cap(4,iES,iX) = Zero
      CALL InitializeIncomingRadiation_Scalar &
        ( NF_RawIn(1,iES,iX), NF_RawIn(2,iES,iX), NF_RawIn(3,iES,iX), NF_RawIn(4,iES,iX), &
          DI_InitialGuess(1,iES,iX), DI_InitialGuess(2,iES,iX), DI_InitialGuess(3,iES,iX), DI_InitialGuess(4,iES,iX), &
          V_old(1,iX), V_old(2,iX), V_old(3,iX), Cap, MaxRecoveryIterations, &
          DI1, DI2, DI3, DI4, Res1, Res2, Res3, Res4, &
          LimExch1, LimExch2, LimExch3, LimExch4, dLim1, dLim2, dLim3, dLim4, &
          NodeIterLoc, NodeErrLoc )
      DI_In(1,iES,iX)       = DI1;      DI_In(2,iES,iX)       = DI2
      DI_In(3,iES,iX)       = DI3;      DI_In(4,iES,iX)       = DI4
      InitC2P_Res(1,iES,iX) = Res1;     InitC2P_Res(2,iES,iX) = Res2
      InitC2P_Res(3,iES,iX) = Res3;     InitC2P_Res(4,iES,iX) = Res4
      Source(1,iES,iX)      = LimExch1; Source(2,iES,iX)      = LimExch2
      Source(3,iES,iX)      = LimExch3; Source(4,iES,iX)      = LimExch4
      dNF_EntryLimit(1,iES,iX)     = dLim1;    dNF_EntryLimit(2,iES,iX)     = dLim2
      dNF_EntryLimit(3,iES,iX)     = dLim3;    dNF_EntryLimit(4,iES,iX)     = dLim4
      NodeIterCount(iES,iX) = NodeIterLoc
      NodeError(iES,iX)     = NodeErrLoc
      IF ( NodeErrLoc == 0 ) THEN
        NF_In(1,iES,iX)       = NF_RawIn(1,iES,iX) + dLim1
        NF_In(2,iES,iX)       = NF_RawIn(2,iES,iX) + dLim2
        NF_In(3,iES,iX)       = NF_RawIn(3,iES,iX) + dLim3
        NF_In(4,iES,iX)       = NF_RawIn(4,iES,iX) + dLim4
        DI_Uncapped(1,iES,iX) = DI1; DI_Uncapped(2,iES,iX) = DI2
        DI_Uncapped(3,iES,iX) = DI3; DI_Uncapped(4,iES,iX) = DI4
        DI_Capped(1,iES,iX)   = DI1; DI_Capped(2,iES,iX)   = DI2
        DI_Capped(3,iES,iX)   = DI3; DI_Capped(4,iES,iX)   = DI4
        dDI(1,iES,iX)         = -Res1
      END IF
    END DO

    ! --- Kernel 0C: Deterministic ascending-order tally of entry limiting & energy defect ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iES, iS, iE, iFamily, RecIters, Error, HasInvalidNode, &
    !$OMP          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyDef ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iES, iS, iE, iFamily, RecIters, Error, HasInvalidNode, &
    !$ACC          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyDef ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE
      Error          = 0
      HasInvalidNode = .FALSE.
      RecIters       = 0
      DO iES = 1, nES
        IF ( NodeError(iES,iX) == 1 ) HasInvalidNode = .TRUE.
        IF ( Error == 0 .AND. NodeError(iES,iX) /= 0 ) Error = NodeError(iES,iX)
        RecIters = RecIters + NodeIterCount(iES,iX)
      END DO
      IF ( HasInvalidNode ) Error = 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_IncomingRecovery
        PointStatus(iX) = -1
        CYCLE
      END IF

      WorkCounts(iWork_RecoverySteps,iX) = RecIters
      LimF1     = Zero; LimF2 = Zero; LimF3 = Zero
      LimM4     = Zero; LimM5 = Zero; LimM6 = Zero; LimM7 = Zero
      EnergyDef = Zero
      DO iS = 1, nSpecies
        iFamily = ( iS + 1 ) / 2
        DO iE = 1, nE_G
          iES = ( iS - 1 ) * nE_G + iE
          IF ( iFamily == 1 ) THEN
            LimF1 = LimF1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_EntryLimit(1,iES,iX)
          ELSE IF ( iFamily == 2 ) THEN
            LimF2 = LimF2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_EntryLimit(1,iES,iX)
          ELSE
            LimF3 = LimF3 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_EntryLimit(1,iES,iX)
          END IF
          LimM4     = LimM4     + W3_Node(iES,iX) * Source(1,iES,iX)
          LimM5     = LimM5     + W3_Node(iES,iX) * Source(2,iES,iX)
          LimM6     = LimM6     + W3_Node(iES,iX) * Source(3,iES,iX)
          LimM7     = LimM7     + W3_Node(iES,iX) * Source(4,iES,iX)
          EnergyDef = EnergyDef + W3_Node(iES,iX) * InitC2P_Res(1,iES,iX)
        END DO
      END DO
      dLim_Moments(iCons_LeptonE,iX)   = dLim_Moments(iCons_LeptonE,iX)   + LimF1
      dLim_Moments(iCons_LeptonMu,iX)  = dLim_Moments(iCons_LeptonMu,iX)  + LimF2
      dLim_Moments(iCons_LeptonTau,iX) = dLim_Moments(iCons_LeptonTau,iX) + LimF3
      dLim_Moments(iCons_Energy,iX)    = dLim_Moments(iCons_Energy,iX)    + LimM4
      dLim_Moments(iCons_Momentum1,iX) = dLim_Moments(iCons_Momentum1,iX) + LimM5
      dLim_Moments(iCons_Momentum2,iX) = dLim_Moments(iCons_Momentum2,iX) + LimM6
      dLim_Moments(iCons_Momentum3,iX) = dLim_Moments(iCons_Momentum3,iX) + LimM7

      dMatterExchange(iMatterEnergy,iX) = -EnergyDef
      E(iX)                     = E_old(iX) - dMatterExchange(iMatterEnergy,iX)
    END DO
  END SUBROUTINE InitializeBalancedPoints_Range


  ! ===========================================================================
  ! Stage 1: Cold primitive/EOS recovery + chemical potentials & Dnu_0
  ! ===========================================================================

  SUBROUTINE RecoverStateAndEquilibrium_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval, SkipColdRecovery_Option, &
      nNeedMuonEval_Option )
    ! Recover primitive state and EOS T(E) on the cold path (if needed), then
    ! evaluate chemical potentials and discrete Fermi-Dirac equilibrium Dnu_0_Node.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    INTEGER,  INTENT(out) :: nNeedEval
    LOGICAL,  INTENT(in),  OPTIONAL :: SkipColdRecovery_Option
    INTEGER,  INTENT(out), OPTIONAL :: nNeedMuonEval_Option

    INTEGER        :: iX, iAct, RecIters, Error, nRangePoints, nLoopPoints, nNeedRec, nNeedTemp, nNeedMuonEval_Loc
    INTEGER(INT64) :: PackedCounts
    LOGICAL        :: SkipColdRecovery, UseActiveCompact
    REAL(DP)       :: TempGuess, dBeta1, dBeta2, dBeta3, dE_Step
#if defined(THORNADO_OMP_OL)
    INTEGER        :: nChunkPt, nTeamsPt
#endif

    nNeedEval        = 0
    SkipColdRecovery = .FALSE.
    IF ( PRESENT( SkipColdRecovery_Option ) ) SkipColdRecovery = SkipColdRecovery_Option

    IF ( .NOT. SkipColdRecovery ) THEN
      PackedCounts     = 0_INT64
      nRangePoints     = MAX( 0, iX_End - iX_Start + 1 )
      UseActiveCompact = ( nRangePoints > 1 ) .AND. ChunkUseActiveCompact &
                         .AND. ( ChunkActiveCount > 0 ) .AND. ( ChunkActiveCount < nRangePoints )
      nLoopPoints      = MERGE( ChunkActiveCount, nRangePoints, UseActiveCompact )
#if defined(THORNADO_OMP_OL)
      nChunkPt = ComputeOMPTeamChunkSize( nLoopPoints )
      nTeamsPt = ComputeOMPTeamCount( nLoopPoints, nChunkPt )
#endif

      ! --- Kernel 1R-a: Identify cold-path primitive-recovery and EOS T(E) points ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) PRIVATE( iX ) &
      !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact ) REDUCTION( +: PackedCounts )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX ) &
      !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact ) REDUCTION( +: PackedCounts )
#endif
      DO iAct = 1, nLoopPoints
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( PointStatus(iX) /= 1 ) THEN
          NeedPrimitiveRecovery(iX) = 0
        ELSE IF ( ( .NOT. InitEval(iX) ) .AND. ( .NOT. HasGuessT(iX) ) ) THEN
          NeedPrimitiveRecovery(iX) = 1
          PackedCounts              = PackedCounts + 1_INT64 + ISHFT( 1_INT64, 30 )
        ELSE IF ( InitEval(iX) .AND. dMatterExchange(iMatterEnergy,iX) /= Zero ) THEN
          NeedPrimitiveRecovery(iX) = 2
          PackedCounts              = PackedCounts + ISHFT( 1_INT64, 30 )
        ELSE
          NeedPrimitiveRecovery(iX) = 0
        END IF
      END DO

      nNeedRec  = INT( IAND( PackedCounts, 1073741823_INT64 ) )
      nNeedTemp = INT( ISHFT( PackedCounts, -30 ) )

      ! --- Kernel 1R-b: Cold-path RecoverPrimitiveState ---
      IF ( nNeedRec > 0 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
        !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, RecIters, Error ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
        !$OMP               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, RecIters, Error ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
        !$ACC               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( NeedPrimitiveRecovery(iX) /= 1 ) CYCLE
          CALL RecoverPrimitiveState &
            ( iX, nE_G, nSpecies, Cap, D_old(iX), Ye_old(iX), Ym_old(iX), &
              E_old(iX), V_old(:,iX), &
              Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
              Ye(iX), Ym(iX), V(:,iX), &
              E(iX), dMatterExchange(:,iX), dLim_Cap(:,iX), RecIters, Error )
          IF ( Error /= 0 ) THEN
            StatusCode(iX)  = Error
            StageCode(iX)   = iStage_BalancedStage
            ReasonCode(iX)  = iReason_PrimitiveRecovery
            PointStatus(iX) = -1
          END IF
        END DO
      END IF

      ! --- Kernel 1R-b2: Cold-path EOS T(E_old + dE_Step) inversion ---
      IF ( nNeedTemp > 0 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
        !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, TempGuess, Error, dBeta1, dBeta2, dBeta3, dE_Step ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, TempGuess, Error, dBeta1, dBeta2, dBeta3, dE_Step ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( PointStatus(iX) /= 1 .OR. NeedPrimitiveRecovery(iX) == 0 ) CYCLE
          dBeta1  = dMatterExchange(4,iX)
          dBeta2  = dMatterExchange(5,iX)
          dBeta3  = dMatterExchange(6,iX)
          dE_Step = -dMatterExchange(3,iX) &
                  + ( V_old(1,iX) * dBeta1 + V_old(2,iX) * dBeta2 + V_old(3,iX) * dBeta3 ) &
                  - Half * ( dBeta1 * dBeta1 + dBeta2 * dBeta2 + dBeta3 * dBeta3 )
          TempGuess = T(iX)
          CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
            ( D_old(iX), E_old(iX), dE_Step, Ye(iX), Ym(iX), T(iX), TempGuess, Error )
          IF ( Error /= 0 ) THEN
            StatusCode(iX)  = Error
            StageCode(iX)   = MERGE( iStage_EOSRecovery, iStage_BalancedStage, InitEval(iX) )
            ReasonCode(iX)  = MERGE( iReason_EOSRecovery, iReason_PrimitiveRecovery, InitEval(iX) )
            PointStatus(iX) = -1
          END IF
        END DO
      END IF
    END IF

    ! --- Chemical potentials + parallel per-(iX,iS) discrete Fermi-Dirac equilibrium ---
    CALL ComputeMatterEquilibrium_Range &
      ( iX_Start, iX_End, Cap, MaxCoefficientEvaluations, nNeedEval, &
        nNeedMuonEval_Option = nNeedMuonEval_Loc )
    IF ( PRESENT( nNeedMuonEval_Option ) ) nNeedMuonEval_Option = nNeedMuonEval_Loc
  END SUBROUTINE RecoverStateAndEquilibrium_Range


  ! ===========================================================================
  ! Stage 2: Collision sources, residuals, physical acceptance, and lazy C2P check
  ! ===========================================================================

  SUBROUTINE EvaluateResidualAndAcceptance_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    ! Assemble actual native R, H, G, physical inventories, run acceptance test
    ! and lazy C2P forward-map check, and count remaining active points.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates
    REAL(DP), INTENT(in)  :: dt, DnuMax, Rtol, SourceTolerance
    INTEGER,  INTENT(out) :: nStillActive

    INTEGER  :: iX, iES, iS, iE, iFamily, iChiral, iS1, iS2, iOff, iOffOther, iE1, iE2, iES_1, iES_2
    INTEGER  :: iComponent, iField, iRow, nES, nFamilies, iMuonPoint, iFirst, iLast
    INTEGER  :: Error, ErrReduce, ErrLoc, nAcceptBad
    INTEGER  :: nRangePoints, nLoopPoints, iAct, nPointNodes, iPointNode, nPointComps, iPointComp
    INTEGER  :: nPointFlavNodes, iPointFlavNode
    INTEGER        :: nPointSpecies, iPointSpecies, nNeedC2P, nBadNorm
    INTEGER(INT64) :: PackedActiveC2P
    LOGICAL  :: ResidualAccepted, C2PPass, AnyEnabled, BadNode, UseActiveCompact
    LOGICAL  :: GroupFamilyValues, InSterbenz_Loc, UseSterbenz, FactorProd
    REAL(DP) :: ChargeSign, PartnerChargeSign, InvW_Loc, W2_Loc, W3_Loc, Energy_Loc, Dnu_Loc, OneMinusDnu_Loc
    REAL(DP) :: Dnu_0_Loc, OneMinusDnu_0_Loc, dDnu_Eq_Loc, Chi_Loc
    REAL(DP) :: SrcNum_Loc, Prod_Loc, Relax_Loc, AngDamp_Loc, AccSrc, AccDamp, AccProd
    REAL(DP) :: FamSrc1, FamSrc2, FamSrc3, FamCorr1, FamCorr2, FamCorr3
    REAL(DP) :: FamInv1, FamInv2, FamInv3, EqCoeff1, EqCoeff2, EqCoeff3, EqCoeffCorr1, EqCoeffCorr2, EqCoeffCorr3
    REAL(DP) :: EnergySrc_Loc, EnergyInv_Loc, MuonDest1_Loc, MuonDest2_Loc
    REAL(DP) :: Gain, Loss, CurrentValue, IntegratedValue, Prod_1, Prod_2, Damp_1, Damp_2
    REAL(DP) :: AccLFE, AccLFC, dS_e, ProdCoeff, AbsCurr
    REAL(DP) :: B1, B2, B3, dB1, dB2, dB3, BetaDotdI, Kappa1, Kappa2, Kappa3
    REAL(DP) :: dMomentExch1, dMomentExch2, dMomentExch3, dMomentExch4, dMomentFrame1, dMomentFrame2, dMomentFrame3, dMomentFrame4
    REAL(DP) :: NumFrameInv, EnergyInv, MomInv1, MomInv2, MomInv3
    REAL(DP) :: FrameInv1, FrameInv2, FrameInv3, FrameInv4
    REAL(DP) :: dN_Loc, CompSum, Y_Cur_Row, Y_Old_Row, InitNormLoc
    REAL(DP) :: MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4
    REAL(DP) :: InvMaxDnu, InvMaxRes1, InvMaxRes2, InvMaxRes3, InvMaxRes4
    REAL(DP) :: R1, R2, R3, R4, M1, M2, M3, M4, T0, T1, T2, T3, T4
    REAL(DP) :: SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, SqrtW, DnuNorm, MomentumScale
    REAL(DP) :: Beta1, Beta2, Beta3, MovingFrameEnergySrc, MovingFrameMomSrc1, MovingFrameMomSrc2, MovingFrameMomSrc3
    REAL(DP) :: dNF_Fwd1, dNF_Fwd2, dNF_Fwd3, dNF_Fwd4
    REAL(DP) :: MaxDiff1, MaxDiff2, MaxDiff3, MaxDiff4, InvMax1, InvMax2, InvMax3, InvMax4
    REAL(DP) :: SumSq1, SumSq2, SumSq3, SumSq4
    REAL(DP) :: ScaleRatio, NormVal, Term, TolScale
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkPt, nTeamsPt, nChunkSp, nTeamsSp
#endif

    nStillActive     = 0
    nNeedC2P         = 0
    nES              = nE_G * nSpecies
    nRangePoints     = MAX( 0, iX_End - iX_Start + 1 )
    IF ( nRangePoints == 0 ) RETURN
    UseActiveCompact = ( nRangePoints > 1 ) .AND. ChunkUseActiveCompact &
                       .AND. ( ChunkActiveCount > 0 ) .AND. ( ChunkActiveCount < nRangePoints )
    nLoopPoints      = MERGE( ChunkActiveCount, nRangePoints, UseActiveCompact )
    nPointNodes      = nLoopPoints * nES
    nPointFlavNodes  = nLoopPoints * MIN( 4, nSpecies ) * nE_G
    nPointComps      = nLoopPoints * nNodePartialSlots
    nPointSpecies    = nLoopPoints * nSpecies
#if defined(THORNADO_OMP_OL)
    nChunkPt = ComputeOMPTeamChunkSize( nLoopPoints )
    nTeamsPt = ComputeOMPTeamCount( nLoopPoints, nChunkPt )
    nChunkSp = ComputeOMPTeamChunkSize( nPointSpecies )
    nTeamsSp = ComputeOMPTeamCount( nPointSpecies, nChunkSp )
#endif

    ! --- Kernel 2A: Prepare per-node Dnu, Inu, dDnu_Eq, InvW2, NodeEnergy, InSterbenz ---
    ! Must finish before Kernel 2B reads partner-bin (iES_2 /= iES) values.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iAct, iX, iES, AnyEnabled, BadNode, iComponent ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iAct, iX, iES, AnyEnabled, BadNode, iComponent ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax, UseActiveCompact )
#endif
    DO iPointNode = 1, nPointNodes
      iAct = ( iPointNode - 1 ) / nES + 1
      iES  = iPointNode - ( iAct - 1 ) * nES
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( PointStatus(iX) /= 1 ) THEN
        NodeError(iES,iX) = 0
        CYCLE
      END IF
      Dnu(iES,iX)         = DI_Capped(1,iES,iX)
      Inu(1,iES,iX)       = DI_Capped(2,iES,iX)
      Inu(2,iES,iX)       = DI_Capped(3,iES,iX)
      Inu(3,iES,iX)       = DI_Capped(4,iES,iX)
      OneMinusDnu(iES,iX) = One - Dnu(iES,iX)
      dDnu_Eq(iES,iX)     = Dnu(iES,iX) - Dnu_0_Node(iES,iX)
      IF ( W2_Node(iES,iX) > Zero ) THEN
        LeptonNodeChargeWeight(iES,iX) = One / W2_Node(iES,iX)
        LeptonNodeDirection(iES,iX)    = W3_Node(iES,iX) * LeptonNodeChargeWeight(iES,iX)
      ELSE
        LeptonNodeChargeWeight(iES,iX) = Zero
        LeptonNodeDirection(iES,iX)    = Zero
      END IF
      InSterbenz(iES,iX) = InSterbenzInterval( Dnu(iES,iX), Dnu_0_Node(iES,iX) )

      AnyEnabled = .FALSE.
      DO iComponent = 1, nCollisionProcesses
        IF ( Enabled(iComponent,iX) ) AnyEnabled = .TRUE.
      END DO
      BadNode = ( .NOT. RatesReady(iX) ) .OR. ( .NOT. ValuesReady(iX) ) .OR. ( .NOT. Dnu_0_Ready(iX) ) &
                .OR. ( AnyEnabled .AND. .NOT. HasCombinedReactions(iX) ) &
                .OR. ( .NOT. IsFiniteDP( W2_Node(iES,iX) ) ) .OR. ( W2_Node(iES,iX) <= Zero ) &
                .OR. ( .NOT. IsFiniteDP( W3_Node(iES,iX) ) ) .OR. ( W3_Node(iES,iX) <= Zero ) &
                .OR. ( .NOT. IsFiniteDP( Dnu_0_Node(iES,iX) ) ) &
                .OR. ( Dnu_0_Node(iES,iX) < Zero ) .OR. ( Dnu_0_Node(iES,iX) > One ) &
                .OR. ( .NOT. IsFiniteDP( OneMinusDnu_0(iES,iX) ) ) &
                .OR. ( OneMinusDnu_0(iES,iX) < Zero ) .OR. ( OneMinusDnu_0(iES,iX) > One ) &
                .OR. ( .NOT. IsFiniteDP( Dnu(iES,iX) ) ) &
                .OR. ( Dnu(iES,iX) < Zero ) .OR. ( Dnu(iES,iX) > One ) &
                .OR. ( .NOT. IsFiniteDP( OneMinusDnu(iES,iX) ) ) &
                .OR. ( OneMinusDnu(iES,iX) < Zero ) .OR. ( OneMinusDnu(iES,iX) > One ) &
                .OR. ( .NOT. IsFiniteDP( Chi(iES,iX) ) ) .OR. ( Chi(iES,iX) < Zero ) &
                .OR. ( .NOT. IsFiniteDP( Sigma(iES,iX) ) ) .OR. ( Sigma(iES,iX) < Zero )
      IF ( BadNode ) THEN
        NodeError(iES,iX) = 1
      ELSE
        NodeError(iES,iX) = 0
      END IF
    END DO

    ! --- Kernel 2B-1: Per-(iX,iES) EmAb, scattering, and pair collision sources ---
    ! Isolated from cross-family muon flavor processes (Kernel 2B-2) and residual/
    ! frame assembly (Kernel 2B-3). EmAb family/coefficient outputs are written
    ! immediately before the scattering/pair loops so only 1 family scalar set
    ! (instead of 15 live FamSrc/FamCorr/FamInv/Dnu0C/CoeffC scalars) is needed.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iAct, iX, iES, iS, iE, iFamily, iOff, iOffOther, &
    !$OMP          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
    !$OMP          GroupFamilyValues, InSterbenz_Loc, UseSterbenz, &
    !$OMP          ChargeSign, InvW_Loc, W2_Loc, W3_Loc, Energy_Loc, Dnu_Loc, OneMinusDnu_Loc, &
    !$OMP          Dnu_0_Loc, OneMinusDnu_0_Loc, dDnu_Eq_Loc, Chi_Loc, &
    !$OMP          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
    !$OMP          FamSrc1, FamCorr1, EqCoeff1, EqCoeffCorr1, &
    !$OMP          EnergySrc_Loc, EnergyInv_Loc, MuonDest1_Loc, &
    !$OMP          Gain, Loss, CurrentValue, IntegratedValue, Prod_1, Prod_2, Damp_1, Damp_2 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iAct, iX, iES, iS, iE, iFamily, iOff, iOffOther, &
    !$ACC          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
    !$ACC          GroupFamilyValues, InSterbenz_Loc, UseSterbenz, &
    !$ACC          ChargeSign, InvW_Loc, W2_Loc, W3_Loc, Energy_Loc, Dnu_Loc, OneMinusDnu_Loc, &
    !$ACC          Dnu_0_Loc, OneMinusDnu_0_Loc, dDnu_Eq_Loc, Chi_Loc, &
    !$ACC          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
    !$ACC          FamSrc1, FamCorr1, EqCoeff1, EqCoeffCorr1, &
    !$ACC          EnergySrc_Loc, EnergyInv_Loc, MuonDest1_Loc, &
    !$ACC          Gain, Loss, CurrentValue, IntegratedValue, Prod_1, Prod_2, Damp_1, Damp_2 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES, UseActiveCompact )
#endif
    DO iPointNode = 1, nPointNodes
      iAct = ( iPointNode - 1 ) / nES + 1
      iES  = iPointNode - ( iAct - 1 ) * nES
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE

      iMuonPoint       = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
      Error            = 0
      iS                = ( iES - 1 ) / nE_G + 1
      iE                = iES - ( iS - 1 ) * nE_G
      iFamily           = ( iS + 1 ) / 2
      ChargeSign        = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      InvW_Loc           = LeptonNodeChargeWeight(iES,iX)
      W2_Loc             = W2_Node(iES,iX)
      W3_Loc             = W3_Node(iES,iX)
      Energy_Loc              = LeptonNodeDirection(iES,iX)
      Dnu_Loc            = Dnu(iES,iX)
      OneMinusDnu_Loc    = OneMinusDnu(iES,iX)
      Dnu_0_Loc          = Dnu_0_Node(iES,iX)
      OneMinusDnu_0_Loc  = OneMinusDnu_0(iES,iX)
      dDnu_Eq_Loc        = dDnu_Eq(iES,iX)
      InSterbenz_Loc     = InSterbenz(iES,iX)
      Chi_Loc            = Chi(iES,iX)
      GroupFamilyValues = Enabled(iProc_IMD,iX)

      ! 1. EmAb / EC — store family partial slots immediately to minimize live VGPRs
      Prod_Loc      = Chi_Loc * Dnu_0_Loc
      Relax_Loc     = Chi_Loc
      SrcNum_Loc    = -Chi_Loc * dDnu_Eq_Loc
      MuonDest1_Loc = Zero
      IF ( ActiveMatter(2,iX) .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
        MuonDest1_Loc = W2_Loc * Prod_Loc * OneMinusDnu_Loc
      END IF
      IntegratedValue = -ChargeSign * W2_Loc * Chi_Loc * dDnu_Eq_Loc
      FamSrc1  = Zero
      FamCorr1 = Zero
      EqCoeff1   = Zero
      EqCoeffCorr1  = Zero
      IF ( GroupFamilyValues ) THEN
        IF ( InSterbenz_Loc ) THEN
          CALL AccumulateFamilySource( ( -ChargeSign * W2_Loc * Chi_Loc ) * dDnu_Eq_Loc, FamSrc1, FamCorr1 )
        ELSE
          CALL AccumulateFamilySource( ChargeSign * W2_Loc * Chi_Loc, EqCoeff1, EqCoeffCorr1 )
          CALL AccumulateFamilySource( ( -ChargeSign * W2_Loc * Chi_Loc ) * Dnu_Loc, FamSrc1, FamCorr1 )
        END IF
        EquilibriumCoeffSum(1,iES,iMuonPoint) = Zero
        EquilibriumCoeffSum(2,iES,iMuonPoint) = Zero
        EquilibriumCoeffSum(3,iES,iMuonPoint) = Zero
        EquilibriumCoeffCorr(1,iES,iMuonPoint)   = Zero
        EquilibriumCoeffCorr(2,iES,iMuonPoint)   = Zero
        EquilibriumCoeffCorr(3,iES,iMuonPoint)   = Zero
        EquilibriumCoeffSum(iFamily,iES,iMuonPoint) = EqCoeff1
        EquilibriumCoeffCorr(iFamily,iES,iMuonPoint)   = EqCoeffCorr1
      ELSE
        FamSrc1 = IntegratedValue
      END IF
      NodeReductionTerms(iES,iPart_FamilySrc_e,iX)    = Zero
      NodeReductionTerms(iES,iPart_FamilySrc_mu,iX)   = Zero
      NodeReductionTerms(iES,iPart_FamilySrc_tau,iX)  = Zero
      NodeReductionTerms(iES,iPart_FamilyInv_e,iX)    = Zero
      NodeReductionTerms(iES,iPart_FamilyInv_mu,iX)   = Zero
      NodeReductionTerms(iES,iPart_FamilyInv_tau,iX)  = Zero
      NodeReductionTerms(iES,iPart_MuonDestr_1,iX)    = MuonDest1_Loc
      NodeReductionTerms(iES,iPart_MuonDestr_2,iX)    = Zero
      NodeReductionTerms(iES,iPart_FamilyCorr_e,iX)   = Zero
      NodeReductionTerms(iES,iPart_FamilyCorr_mu,iX)  = Zero
      NodeReductionTerms(iES,iPart_FamilyCorr_tau,iX) = Zero
      NodeReductionTerms(iES,iPart_FamilySrcOffset + iFamily,iX)  = FamSrc1
      NodeReductionTerms(iES,iPart_FamilyInvOffset + iFamily,iX)  = ABS( IntegratedValue )
      NodeReductionTerms(iES,iPart_FamilyCorrOffset + iFamily,iX) = FamCorr1
      EnergySrc_Loc = W3_Loc * SrcNum_Loc
      EnergyInv_Loc = W3_Loc * Chi_Loc * ABS( dDnu_Eq_Loc )

      ! 2. Within-species scattering: combined NNS + NES + NMS (iE1 > iE2)
      IF ( HasAnyScat(iX) ) THEN
        iOff = ( iS - 1 ) * nE_G
        DO iE2 = 1, iE - 1
          Gain = TotalScatGain(iE,iE2,iS,iX)
          Loss = TotalScatLoss(iE,iE2,iS,iX)
          IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
          IF ( Gain < Zero .OR. Loss < Zero ) THEN
            Error = 1
            EXIT
          END IF
          iES_2        = iOff + iE2
          UseSterbenz  = InSterbenz_Loc .AND. InSterbenz(iES_2,iX)
          CurrentValue = ComputeReactionCurrent &
            ( .FALSE., UseSterbenz, Gain, Loss, &
              Dnu_0_Loc, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_Loc, OneMinusDnu_0(iES_2,iX), &
              Dnu_Loc, Dnu(iES_2,iX), OneMinusDnu_Loc, OneMinusDnu(iES_2,iX), &
              dDnu_Eq_Loc, dDnu_Eq(iES_2,iX) )
          SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_Loc
          Prod_1     = Gain * Dnu(iES_2,iX)
          Damp_1     = Prod_1 + Loss * OneMinusDnu(iES_2,iX)
          Relax_Loc  = Relax_Loc + Damp_1 * InvW_Loc
          Prod_Loc   = Prod_Loc  + Prod_1 * InvW_Loc
          EnergySrc_Loc   = EnergySrc_Loc  + ( Energy_Loc - LeptonNodeDirection(iES_2,iX) ) * CurrentValue
          EnergyInv_Loc   = EnergyInv_Loc  + ( Energy_Loc + LeptonNodeDirection(iES_2,iX) ) * ABS( CurrentValue )
        END DO
        IF ( Error == 0 ) THEN
          AccSrc  = Zero
          AccDamp = Zero
          AccProd = Zero
          DO iE1 = iE + 1, nE_G
            Gain = TotalScatGain(iE1,iE,iS,iX)
            Loss = TotalScatLoss(iE1,iE,iS,iX)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            IF ( Gain < Zero .OR. Loss < Zero ) THEN
              Error = 1
              EXIT
            END IF
            iES_1        = iOff + iE1
            UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_Loc
            CurrentValue = ComputeReactionCurrent &
              ( .FALSE., UseSterbenz, Gain, Loss, &
                Dnu_0_Node(iES_1,iX), Dnu_0_Loc, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_Loc, &
                Dnu(iES_1,iX), Dnu_Loc, OneMinusDnu(iES_1,iX), OneMinusDnu_Loc, &
                dDnu_Eq(iES_1,iX), dDnu_Eq_Loc )
            AccSrc  = AccSrc  - CurrentValue
            Prod_2  = Loss * Dnu(iES_1,iX)
            Damp_2  = Gain * OneMinusDnu(iES_1,iX) + Prod_2
            AccDamp = AccDamp + Damp_2
            AccProd = AccProd + Prod_2
          END DO
          SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_Loc
          Relax_Loc  = Relax_Loc  + AccDamp * InvW_Loc
          Prod_Loc   = Prod_Loc   + AccProd * InvW_Loc
        END IF
      END IF

      ! 3. Within-family pair processes: combined Pair + NuPair + Brem
      IF ( Error == 0 .AND. HasAnyPair(iX) ) THEN
        IF ( MOD( iS, 2 ) == 1 ) THEN
          iOffOther = iS * nE_G
          DO iE2 = 1, nE_G
            Gain = TotalPairGain(iE,iE2,iFamily,iX)
            Loss = TotalPairLoss(iE,iE2,iFamily,iX)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            IF ( Gain < Zero .OR. Loss < Zero ) THEN
              Error = 1
              EXIT
            END IF
            iES_2        = iOffOther + iE2
            UseSterbenz  = InSterbenz_Loc .AND. InSterbenz(iES_2,iX)
            CurrentValue = ComputeReactionCurrent &
              ( .TRUE., UseSterbenz, Gain, Loss, &
                Dnu_0_Loc, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_Loc, OneMinusDnu_0(iES_2,iX), &
                Dnu_Loc, Dnu(iES_2,iX), OneMinusDnu_Loc, OneMinusDnu(iES_2,iX), &
                dDnu_Eq_Loc, dDnu_Eq(iES_2,iX) )
            SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_Loc
            Prod_1     = Gain * OneMinusDnu(iES_2,iX)
            Damp_1     = Prod_1 + Loss * Dnu(iES_2,iX)
            Relax_Loc  = Relax_Loc + Damp_1 * InvW_Loc
            Prod_Loc   = Prod_Loc  + Prod_1 * InvW_Loc
          END DO
        ELSE
          iOffOther = ( iS - 2 ) * nE_G
          AccSrc    = Zero
          AccDamp   = Zero
          AccProd   = Zero
          DO iE1 = 1, nE_G
            Gain = TotalPairGain(iE1,iE,iFamily,iX)
            Loss = TotalPairLoss(iE1,iE,iFamily,iX)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            IF ( Gain < Zero .OR. Loss < Zero ) THEN
              Error = 1
              EXIT
            END IF
            iES_1        = iOffOther + iE1
            UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_Loc
            CurrentValue = ComputeReactionCurrent &
              ( .TRUE., UseSterbenz, Gain, Loss, &
                Dnu_0_Node(iES_1,iX), Dnu_0_Loc, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_Loc, &
                Dnu(iES_1,iX), Dnu_Loc, OneMinusDnu(iES_1,iX), OneMinusDnu_Loc, &
                dDnu_Eq(iES_1,iX), dDnu_Eq_Loc )
            AccSrc   = AccSrc  + CurrentValue
            Prod_2   = Gain * OneMinusDnu(iES_1,iX)
            Damp_2   = Prod_2 + Loss * Dnu(iES_1,iX)
            AccDamp  = AccDamp + Damp_2
            AccProd  = AccProd + Prod_2
            EnergySrc_Loc = EnergySrc_Loc + ( LeptonNodeDirection(iES_1,iX) + Energy_Loc ) * CurrentValue
            EnergyInv_Loc = EnergyInv_Loc + ( LeptonNodeDirection(iES_1,iX) + Energy_Loc ) * ABS( CurrentValue )
          END DO
          SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_Loc
          Relax_Loc  = Relax_Loc  + AccDamp * InvW_Loc
          Prod_Loc   = Prod_Loc   + AccProd * InvW_Loc
        END IF
      END IF

      IF ( Error /= 0 ) THEN
        NodeError(iES,iX) = Error
        CYCLE
      END IF

      Source(1,iES,iX)      = SrcNum_Loc
      NumberProduction(iES,iX)          = Prod_Loc
      NumberRelaxation(iES,iX)         = Relax_Loc
      NodeReductionTerms(iES,iPart_EnergySrc,iX) = EnergySrc_Loc
      NodeReductionTerms(iES,iPart_EnergyInv,iX) = EnergyInv_Loc
    END DO

    ! --- Kernel 2B-2 (optional): Cross-family electron-muon flavor processes (LFE, LFC, IMD) ---
    IF ( nSpecies >= 4 .AND. ChunkHasFlavor ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iAct, iX, iES, iS, iE, iChiral, iS1, iS2, iOffOther, &
      !$OMP          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
      !$OMP          GroupFamilyValues, InSterbenz_Loc, UseSterbenz, FactorProd, &
      !$OMP          PartnerChargeSign, InvW_Loc, Energy_Loc, Dnu_Loc, OneMinusDnu_Loc, &
      !$OMP          Dnu_0_Loc, OneMinusDnu_0_Loc, dDnu_Eq_Loc, &
      !$OMP          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
      !$OMP          FamSrc1, FamSrc2, FamCorr1, FamCorr2, FamInv1, FamInv2, &
      !$OMP          EqCoeff1, EqCoeff2, EqCoeffCorr1, EqCoeffCorr2, EnergySrc_Loc, EnergyInv_Loc, MuonDest2_Loc, &
      !$OMP          Gain, Loss, CurrentValue, Prod_1, Prod_2, Damp_1, Damp_2, &
      !$OMP          AccLFE, AccLFC, dS_e, ProdCoeff, AbsCurr ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointFlavNodes, nE_G, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iAct, iX, iES, iS, iE, iChiral, iS1, iS2, iOffOther, &
      !$ACC          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
      !$ACC          GroupFamilyValues, InSterbenz_Loc, UseSterbenz, FactorProd, &
      !$ACC          PartnerChargeSign, InvW_Loc, Energy_Loc, Dnu_Loc, OneMinusDnu_Loc, &
      !$ACC          Dnu_0_Loc, OneMinusDnu_0_Loc, dDnu_Eq_Loc, &
      !$ACC          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
      !$ACC          FamSrc1, FamSrc2, FamCorr1, FamCorr2, FamInv1, FamInv2, &
      !$ACC          EqCoeff1, EqCoeff2, EqCoeffCorr1, EqCoeffCorr2, EnergySrc_Loc, EnergyInv_Loc, MuonDest2_Loc, &
      !$ACC          Gain, Loss, CurrentValue, Prod_1, Prod_2, Damp_1, Damp_2, &
      !$ACC          AccLFE, AccLFC, dS_e, ProdCoeff, AbsCurr ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointFlavNodes, nE_G, UseActiveCompact )
#endif
      DO iPointFlavNode = 1, nPointFlavNodes
        iAct = ( iPointFlavNode - 1 ) / ( 4 * nE_G ) + 1
        iES  = iPointFlavNode - ( iAct - 1 ) * ( 4 * nE_G )
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE
        IF ( .NOT. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) &
                     .OR. Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) ) ) CYCLE

        iMuonPoint        = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        iS                = ( iES - 1 ) / nE_G + 1
        iE                = iES - ( iS - 1 ) * nE_G
        InvW_Loc           = LeptonNodeChargeWeight(iES,iX)
        Energy_Loc              = LeptonNodeDirection(iES,iX)
        Dnu_Loc            = Dnu(iES,iX)
        OneMinusDnu_Loc    = OneMinusDnu(iES,iX)
        Dnu_0_Loc          = Dnu_0_Node(iES,iX)
        OneMinusDnu_0_Loc  = OneMinusDnu_0(iES,iX)
        dDnu_Eq_Loc        = dDnu_Eq(iES,iX)
        InSterbenz_Loc     = InSterbenz(iES,iX)
        GroupFamilyValues = Enabled(iProc_IMD,iX)
        Error             = 0

        SrcNum_Loc    = Source(1,iES,iX)
        Prod_Loc      = NumberProduction(iES,iX)
        Relax_Loc     = NumberRelaxation(iES,iX)
        FamSrc1       = NodeReductionTerms(iES,iPart_FamilySrc_e,iX)
        FamSrc2       = NodeReductionTerms(iES,iPart_FamilySrc_mu,iX)
        FamInv1       = NodeReductionTerms(iES,iPart_FamilyInv_e,iX)
        FamInv2       = NodeReductionTerms(iES,iPart_FamilyInv_mu,iX)
        EnergySrc_Loc      = NodeReductionTerms(iES,iPart_EnergySrc,iX)
        EnergyInv_Loc      = NodeReductionTerms(iES,iPart_EnergyInv,iX)
        MuonDest2_Loc = NodeReductionTerms(iES,iPart_MuonDestr_2,iX)
        FamCorr1      = NodeReductionTerms(iES,iPart_FamilyCorr_e,iX)
        FamCorr2      = NodeReductionTerms(iES,iPart_FamilyCorr_mu,iX)
        IF ( GroupFamilyValues ) THEN
          EqCoeff1  = EquilibriumCoeffSum(1,iES,iMuonPoint)
          EqCoeff2  = EquilibriumCoeffSum(2,iES,iMuonPoint)
          EqCoeffCorr1 = EquilibriumCoeffCorr(1,iES,iMuonPoint)
          EqCoeffCorr2 = EquilibriumCoeffCorr(2,iES,iMuonPoint)
        ELSE
          EqCoeff1  = Zero
          EqCoeff2  = Zero
          EqCoeffCorr1 = Zero
          EqCoeffCorr2 = Zero
        END IF

        IF ( ActiveMatter(2,iX) .AND. ( Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) ) &
             .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
          iChiral   = iS - 2
          iOffOther = ( iChiral - 1 ) * nE_G
          AccLFE    = Zero
          AccLFC    = Zero
          IF ( Enabled(iProc_LFE,iX) ) THEN
            DO iE1 = 1, nE_G
              AccLFE = AccLFE + FlavorLoss(iE1,iE,iChiral,iFlav_LFE,iMuonPoint) * Dnu(iOffOther+iE1,iX)
            END DO
          END IF
          IF ( Enabled(iProc_LFC,iX) ) THEN
            DO iE1 = 1, nE_G
              AccLFC = AccLFC + FlavorGain(iE1,iE,iChiral,iFlav_LFC,iMuonPoint) * OneMinusDnu(iOffOther+iE1,iX)
            END DO
          END IF
          MuonDest2_Loc = MuonDest2_Loc + AccLFE * OneMinusDnu_Loc + AccLFC * Dnu_Loc
        END IF

        IF ( HasAnyFlavScat(iX) ) THEN
          IF ( iS <= 2 ) THEN
            iChiral   = iS
            iS2       = iS + 2
            iOffOther = ( iS2 - 1 ) * nE_G
            DO iE2 = 1, nE_G
              Gain = TotalFlavScatGain(iE,iE2,iChiral,iMuonPoint)
              Loss = TotalFlavScatLoss(iE,iE2,iChiral,iMuonPoint)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) THEN
                Error = 1
                EXIT
              END IF
              iES_2        = iOffOther + iE2
              UseSterbenz  = InSterbenz_Loc .AND. InSterbenz(iES_2,iX)
              CurrentValue = ComputeReactionCurrent &
                ( .FALSE., UseSterbenz, Gain, Loss, &
                  Dnu_0_Loc, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_Loc, OneMinusDnu_0(iES_2,iX), &
                  Dnu_Loc, Dnu(iES_2,iX), OneMinusDnu_Loc, OneMinusDnu(iES_2,iX), &
                  dDnu_Eq_Loc, dDnu_Eq(iES_2,iX) )
              SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_Loc
              Prod_1     = Gain * Dnu(iES_2,iX)
              Damp_1     = Prod_1 + Loss * OneMinusDnu(iES_2,iX)
              Relax_Loc  = Relax_Loc + Damp_1 * InvW_Loc
              Prod_Loc   = Prod_Loc  + Prod_1 * InvW_Loc
            END DO
          ELSE
            iChiral   = iS - 2
            iS1       = iChiral
            PartnerChargeSign    = REAL( 3 - 2 * iChiral, DP )
            iOffOther = ( iS1 - 1 ) * nE_G
            AccSrc    = Zero
            AccDamp   = Zero
            AccProd   = Zero
            DO iE1 = 1, nE_G
              Gain = TotalFlavScatGain(iE1,iE,iChiral,iMuonPoint)
              Loss = TotalFlavScatLoss(iE1,iE,iChiral,iMuonPoint)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) THEN
                Error = 1
                EXIT
              END IF
              iES_1        = iOffOther + iE1
              UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_Loc
              CurrentValue = ComputeReactionCurrent &
                ( .FALSE., UseSterbenz, Gain, Loss, &
                  Dnu_0_Node(iES_1,iX), Dnu_0_Loc, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_Loc, &
                  Dnu(iES_1,iX), Dnu_Loc, OneMinusDnu(iES_1,iX), OneMinusDnu_Loc, &
                  dDnu_Eq(iES_1,iX), dDnu_Eq_Loc )
              AccSrc  = AccSrc - CurrentValue
              Prod_2  = Loss * Dnu(iES_1,iX)
              Damp_2  = Gain * OneMinusDnu(iES_1,iX) + Prod_2
              AccDamp = AccDamp + Damp_2
              AccProd = AccProd + Prod_2
              dS_e    = PartnerChargeSign * CurrentValue
              IF ( GroupFamilyValues ) THEN
                CALL AccumulateFamilySource(  dS_e, FamSrc1, FamCorr1 )
                CALL AccumulateFamilySource( -dS_e, FamSrc2, FamCorr2 )
              ELSE
                FamSrc1 = FamSrc1 + dS_e
                FamSrc2 = FamSrc2 - dS_e
              END IF
              FamInv1  = FamInv1  + ABS( CurrentValue )
              FamInv2  = FamInv2  + ABS( CurrentValue )
              EnergySrc_Loc = EnergySrc_Loc + ( LeptonNodeDirection(iES_1,iX) - Energy_Loc ) * CurrentValue
              EnergyInv_Loc = EnergyInv_Loc + ( LeptonNodeDirection(iES_1,iX) + Energy_Loc ) * ABS( CurrentValue )
            END DO
            SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_Loc
            Relax_Loc  = Relax_Loc  + AccDamp * InvW_Loc
            Prod_Loc   = Prod_Loc   + AccProd * InvW_Loc
          END IF
        END IF

        IF ( Error == 0 .AND. Enabled(iProc_IMD,iX) ) THEN
          IF ( iS <= 2 ) THEN
            iChiral   = iS
            iS2       = 5 - iS
            iOffOther = ( iS2 - 1 ) * nE_G
            DO iE2 = 1, nE_G
              Gain = FlavorGain(iE,iE2,iChiral,iFlav_IMD,iMuonPoint)
              Loss = FlavorLoss(iE,iE2,iChiral,iFlav_IMD,iMuonPoint)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) THEN
                Error = 1
                EXIT
              END IF
              iES_2        = iOffOther + iE2
              UseSterbenz  = InSterbenz_Loc .AND. InSterbenz(iES_2,iX)
              CurrentValue = ComputeReactionCurrent &
                ( .TRUE., UseSterbenz, Gain, Loss, &
                  Dnu_0_Loc, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_Loc, OneMinusDnu_0(iES_2,iX), &
                  Dnu_Loc, Dnu(iES_2,iX), OneMinusDnu_Loc, OneMinusDnu(iES_2,iX), &
                  dDnu_Eq_Loc, dDnu_Eq(iES_2,iX) )
              SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_Loc
              Prod_1     = Gain * OneMinusDnu(iES_2,iX)
              Damp_1     = Prod_1 + Loss * Dnu(iES_2,iX)
              Relax_Loc  = Relax_Loc + Damp_1 * InvW_Loc
              Prod_Loc   = Prod_Loc  + Prod_1 * InvW_Loc
            END DO
          ELSE
            iChiral   = 5 - iS
            iS1       = iChiral
            PartnerChargeSign    = REAL( 3 - 2 * iChiral, DP )
            iOffOther = ( iS1 - 1 ) * nE_G
            AccSrc    = Zero
            AccDamp   = Zero
            AccProd   = Zero
            DO iE1 = 1, nE_G
              Gain = FlavorGain(iE1,iE,iChiral,iFlav_IMD,iMuonPoint)
              Loss = FlavorLoss(iE1,iE,iChiral,iFlav_IMD,iMuonPoint)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) THEN
                Error = 1
                EXIT
              END IF
              iES_1        = iOffOther + iE1
              UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_Loc
              CurrentValue = ComputeReactionCurrent &
                ( .TRUE., UseSterbenz, Gain, Loss, &
                  Dnu_0_Node(iES_1,iX), Dnu_0_Loc, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_Loc, &
                  Dnu(iES_1,iX), Dnu_Loc, OneMinusDnu(iES_1,iX), OneMinusDnu_Loc, &
                  dDnu_Eq(iES_1,iX), dDnu_Eq_Loc )
              AccSrc  = AccSrc + CurrentValue
              Prod_1  = Gain * OneMinusDnu_Loc
              Prod_2  = Gain * OneMinusDnu(iES_1,iX)
              Damp_2  = Prod_2 + Loss * Dnu(iES_1,iX)
              AccDamp = AccDamp + Damp_2
              AccProd = AccProd + Prod_2
              IF ( ActiveMatter(2,iX) ) MuonDest2_Loc = MuonDest2_Loc + Prod_1 * OneMinusDnu(iES_1,iX)
              IF ( PreserveIMDProduction(iX) ) THEN
                dS_e = PartnerChargeSign * CurrentValue
                CALL AccumulateFamilySource(  dS_e, FamSrc1, FamCorr1 )
                CALL AccumulateFamilySource( -dS_e, FamSrc2, FamCorr2 )
              ELSE
                FactorProd = .FALSE.
                IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                     .AND. ( Dnu_0_Node(iES_1,iX) > Zero ) .AND. ( Dnu_0_Loc > Zero ) &
                     .AND. ( OneMinusDnu_0(iES_1,iX) > Zero ) .AND. ( OneMinusDnu_0_Loc > Zero ) ) THEN
                  IF ( Loss >= TINY( Loss ) / Dnu_0_Node(iES_1,iX) ) THEN
                    ProdCoeff = Loss * Dnu_0_Node(iES_1,iX)
                    IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1,iX) ) THEN
                      ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1,iX)
                      IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_Loc ) THEN
                        ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_Loc ) * OneMinusDnu(iES_1,iX) ) * OneMinusDnu_Loc
                        FactorProd = .TRUE.
                      END IF
                    END IF
                  END IF
                END IF
                IF ( FactorProd ) THEN
                  AbsCurr = ( -Loss * Dnu(iES_1,iX) ) * Dnu_Loc
                  CALL AccumulateFamilySource(  PartnerChargeSign * ProdCoeff, EqCoeff1,  EqCoeffCorr1 )
                  CALL AccumulateFamilySource(  PartnerChargeSign * AbsCurr,   FamSrc1, FamCorr1 )
                  CALL AccumulateFamilySource( -PartnerChargeSign * ProdCoeff, EqCoeff2,  EqCoeffCorr2 )
                  CALL AccumulateFamilySource( -PartnerChargeSign * AbsCurr,   FamSrc2, FamCorr2 )
                ELSE
                  CALL AccumulateFamilySource(  PartnerChargeSign * CurrentValue, FamSrc1, FamCorr1 )
                  CALL AccumulateFamilySource( -PartnerChargeSign * CurrentValue, FamSrc2, FamCorr2 )
                END IF
              END IF
              FamInv1  = FamInv1  + ABS( CurrentValue )
              FamInv2  = FamInv2  + ABS( CurrentValue )
              EnergySrc_Loc = EnergySrc_Loc + ( LeptonNodeDirection(iES_1,iX) + Energy_Loc ) * CurrentValue
              EnergyInv_Loc = EnergyInv_Loc + ( LeptonNodeDirection(iES_1,iX) + Energy_Loc ) * ABS( CurrentValue )
            END DO
            SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_Loc
            Relax_Loc  = Relax_Loc  + AccDamp * InvW_Loc
            Prod_Loc   = Prod_Loc   + AccProd * InvW_Loc
          END IF
        END IF

        IF ( Error /= 0 ) THEN
          NodeError(iES,iX) = Error
          CYCLE
        END IF

        Source(1,iES,iX)       = SrcNum_Loc
        NumberProduction(iES,iX)           = Prod_Loc
        NumberRelaxation(iES,iX)          = Relax_Loc
        NodeReductionTerms(iES,iPart_FamilySrc_e,iX)   = FamSrc1
        NodeReductionTerms(iES,iPart_FamilySrc_mu,iX)  = FamSrc2
        NodeReductionTerms(iES,iPart_FamilyInv_e,iX)   = FamInv1
        NodeReductionTerms(iES,iPart_FamilyInv_mu,iX)  = FamInv2
        NodeReductionTerms(iES,iPart_EnergySrc,iX)     = EnergySrc_Loc
        NodeReductionTerms(iES,iPart_EnergyInv,iX)     = EnergyInv_Loc
        NodeReductionTerms(iES,iPart_MuonDestr_2,iX)   = MuonDest2_Loc
        NodeReductionTerms(iES,iPart_FamilyCorr_e,iX)  = FamCorr1
        NodeReductionTerms(iES,iPart_FamilyCorr_mu,iX) = FamCorr2
        IF ( GroupFamilyValues ) THEN
          EquilibriumCoeffSum(1,iES,iMuonPoint) = EqCoeff1
          EquilibriumCoeffSum(2,iES,iMuonPoint) = EqCoeff2
          EquilibriumCoeffCorr(1,iES,iMuonPoint)   = EqCoeffCorr1
          EquilibriumCoeffCorr(2,iES,iMuonPoint)   = EqCoeffCorr2
        END IF
      END DO
    END IF

    ! --- Kernel 2B-3: Flux damping, native residual, and exchange/frame NodeReductionTerms(iES,14:41,iX) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iAct, iX, iES, iS, iFamily, Dnu_Loc, Relax_Loc, AngDamp_Loc, &
    !$OMP          B1, B2, B3, dB1, dB2, dB3, BetaDotdI, dN_Loc, &
    !$OMP          dMomentExch1, dMomentExch2, dMomentExch3, dMomentExch4, dMomentFrame1, dMomentFrame2, dMomentFrame3, &
    !$OMP   dMomentFrame4, &
    !$OMP          NumFrameInv, EnergyInv, MomInv1, MomInv2, MomInv3, &
    !$OMP          FrameInv1, FrameInv2, FrameInv3, FrameInv4 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, dt, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iAct, iX, iES, iS, iFamily, Dnu_Loc, Relax_Loc, AngDamp_Loc, &
    !$ACC          B1, B2, B3, dB1, dB2, dB3, BetaDotdI, dN_Loc, &
    !$ACC          dMomentExch1, dMomentExch2, dMomentExch3, dMomentExch4, dMomentFrame1, dMomentFrame2, dMomentFrame3, &
    !$ACC   dMomentFrame4, &
    !$ACC          NumFrameInv, EnergyInv, MomInv1, MomInv2, MomInv3, &
    !$ACC          FrameInv1, FrameInv2, FrameInv3, FrameInv4 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, dt, DnuMax, UseActiveCompact )
#endif
    DO iPointNode = 1, nPointNodes
      iAct = ( iPointNode - 1 ) / nES + 1
      iES  = iPointNode - ( iAct - 1 ) * nES
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE

      iS          = ( iES - 1 ) / nE_G + 1
      iFamily     = ( iS + 1 ) / 2
      Dnu_Loc      = Dnu(iES,iX)
      Relax_Loc   = NumberRelaxation(iES,iX)
      AngDamp_Loc = Relax_Loc + Sigma(iES,iX)

      Source(2,iES,iX) = -AngDamp_Loc * Inu(1,iES,iX)
      Source(3,iES,iX) = -AngDamp_Loc * Inu(2,iES,iX)
      Source(4,iES,iX) = -AngDamp_Loc * Inu(3,iES,iX)
      FluxDamping(iES,iX)  = AngDamp_Loc

      RadResidual(1,iES,iX) = dNF(1,iES,iX) - dt * Source(1,iES,iX)
      RadResidual(2,iES,iX) = dNF(2,iES,iX) - dt * Source(2,iES,iX)
      RadResidual(3,iES,iX) = dNF(3,iES,iX) - dt * Source(3,iES,iX)
      RadResidual(4,iES,iX) = dNF(4,iES,iX) - dt * Source(4,iES,iX)
      MomentDamping(1,iES,iX)   = One + dt * Relax_Loc
      MomentDamping(2,iES,iX)   = One + dt * AngDamp_Loc
      MomentDamping(3,iES,iX)   = One + dt * AngDamp_Loc
      MomentDamping(4,iES,iX)   = One + dt * AngDamp_Loc

      B1  = V(1,iX)
      B2  = V(2,iX)
      B3  = V(3,iX)
      dB1 = -dMatterExchange(iMatterBeta1,iX)
      dB2 = -dMatterExchange(iMatterBeta2,iX)
      dB3 = -dMatterExchange(iMatterBeta3,iX)

      NodeReductionTerms(iES,iPart_MomSrc_1,iX) = W3_Node(iES,iX) * Source(2,iES,iX)
      NodeReductionTerms(iES,iPart_MomSrc_2,iX) = W3_Node(iES,iX) * Source(3,iES,iX)
      NodeReductionTerms(iES,iPart_MomSrc_3,iX) = W3_Node(iES,iX) * Source(4,iES,iX)
      NodeReductionTerms(iES,iPart_MomInv_1,iX) = W3_Node(iES,iX) * AngDamp_Loc * ABS( Inu(1,iES,iX) )
      NodeReductionTerms(iES,iPart_MomInv_2,iX) = W3_Node(iES,iX) * AngDamp_Loc * ABS( Inu(2,iES,iX) )
      NodeReductionTerms(iES,iPart_MomInv_3,iX) = W3_Node(iES,iX) * AngDamp_Loc * ABS( Inu(3,iES,iX) )

      BetaDotdI = B1  * dDI(2,iES,iX)   + B2  * dDI(3,iES,iX)   + B3  * dDI(4,iES,iX) &
                + dB1 * DI_In(2,iES,iX) + dB2 * DI_In(3,iES,iX) + dB3 * DI_In(4,iES,iX)

      dMomentExch1 = dNF(1,iES,iX) + BetaDotdI - InitC2P_Res(1,iES,iX)
      dMomentExch2 = dNF(2,iES,iX) + B1 * dDI(1,iES,iX) + dB1 * DI_In(1,iES,iX) - InitC2P_Res(2,iES,iX)
      dMomentExch3 = dNF(3,iES,iX) + B2 * dDI(1,iES,iX) + dB2 * DI_In(1,iES,iX) - InitC2P_Res(3,iES,iX)
      dMomentExch4 = dNF(4,iES,iX) + B3 * dDI(1,iES,iX) + dB3 * DI_In(1,iES,iX) - InitC2P_Res(4,iES,iX)

      dMomentFrame1 = dB1 * DI_In(2,iES,iX) + dB2 * DI_In(3,iES,iX) + dB3 * DI_In(4,iES,iX) &
              + B1 * ( dDI(2,iES,iX) - dNF(2,iES,iX) ) &
              + B2 * ( dDI(3,iES,iX) - dNF(3,iES,iX) ) &
              + B3 * ( dDI(4,iES,iX) - dNF(4,iES,iX) ) - InitC2P_Res(1,iES,iX)
      dMomentFrame2 = dB1 * DI_In(1,iES,iX) + B1 * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(2,iES,iX)
      dMomentFrame3 = dB2 * DI_In(1,iES,iX) + B2 * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(3,iES,iX)
      dMomentFrame4 = dB3 * DI_In(1,iES,iX) + B3 * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(4,iES,iX)

      NodeReductionTerms(iES,iPart_dN_Energy,iX)      = W3_Node(iES,iX) * dMomentExch1
      NodeReductionTerms(iES,iPart_dN_Mom1,iX)        = W3_Node(iES,iX) * dMomentExch2
      NodeReductionTerms(iES,iPart_dN_Mom2,iX)        = W3_Node(iES,iX) * dMomentExch3
      NodeReductionTerms(iES,iPart_dN_Mom3,iX)        = W3_Node(iES,iX) * dMomentExch4
      NodeReductionTerms(iES,iPart_dN_FrameEnergy,iX) = W3_Node(iES,iX) * dMomentFrame1
      NodeReductionTerms(iES,iPart_dN_FrameMom1,iX)   = W3_Node(iES,iX) * dMomentFrame2
      NodeReductionTerms(iES,iPart_dN_FrameMom2,iX)   = W3_Node(iES,iX) * dMomentFrame3
      NodeReductionTerms(iES,iPart_dN_FrameMom3,iX)   = W3_Node(iES,iX) * dMomentFrame4

      NumFrameInv = ABS( B1 )  * ABS( dDI(2,iES,iX) )   + ABS( B2 )  * ABS( dDI(3,iES,iX) )   &
                  + ABS( B3 )  * ABS( dDI(4,iES,iX) )   + ABS( dB1 ) * ABS( DI_In(2,iES,iX) ) &
                  + ABS( dB2 ) * ABS( DI_In(3,iES,iX) ) + ABS( dB3 ) * ABS( DI_In(4,iES,iX) )
      EnergyInv = ABS( dNF(1,iES,iX) ) + NumFrameInv + ABS( InitC2P_Res(1,iES,iX) )
      MomInv1   = ABS( dNF(2,iES,iX) ) + ABS( B1 ) * ABS( dDI(1,iES,iX) ) &
                + ABS( dB1 ) * ABS( DI_In(1,iES,iX) ) + ABS( InitC2P_Res(2,iES,iX) )
      MomInv2   = ABS( dNF(3,iES,iX) ) + ABS( B2 ) * ABS( dDI(1,iES,iX) ) &
                + ABS( dB2 ) * ABS( DI_In(1,iES,iX) ) + ABS( InitC2P_Res(3,iES,iX) )
      MomInv3   = ABS( dNF(4,iES,iX) ) + ABS( B3 ) * ABS( dDI(1,iES,iX) ) &
                + ABS( dB3 ) * ABS( DI_In(1,iES,iX) ) + ABS( InitC2P_Res(4,iES,iX) )
      NodeReductionTerms(iES,iPart_dN_EnergyInv,iX) = W3_Node(iES,iX) * EnergyInv
      NodeReductionTerms(iES,iPart_dN_MomInv1,iX)   = W3_Node(iES,iX) * MomInv1
      NodeReductionTerms(iES,iPart_dN_MomInv2,iX)   = W3_Node(iES,iX) * MomInv2
      NodeReductionTerms(iES,iPart_dN_MomInv3,iX)   = W3_Node(iES,iX) * MomInv3

      FrameInv1 = ABS( dB1 ) * ABS( DI_In(2,iES,iX) ) + ABS( dB2 ) * ABS( DI_In(3,iES,iX) ) &
                + ABS( dB3 ) * ABS( DI_In(4,iES,iX) ) &
                + ABS( B1 ) * ( ABS( dDI(2,iES,iX) ) + ABS( dNF(2,iES,iX) ) ) &
                + ABS( B2 ) * ( ABS( dDI(3,iES,iX) ) + ABS( dNF(3,iES,iX) ) ) &
                + ABS( B3 ) * ( ABS( dDI(4,iES,iX) ) + ABS( dNF(4,iES,iX) ) ) &
                + ABS( InitC2P_Res(1,iES,iX) )
      FrameInv2 = ABS( dB1 ) * ABS( DI_In(1,iES,iX) ) &
                + ABS( B1 ) * ( ABS( dDI(1,iES,iX) ) + ABS( dNF(1,iES,iX) ) ) &
                + ABS( InitC2P_Res(2,iES,iX) )
      FrameInv3 = ABS( dB2 ) * ABS( DI_In(1,iES,iX) ) &
                + ABS( B2 ) * ( ABS( dDI(1,iES,iX) ) + ABS( dNF(1,iES,iX) ) ) &
                + ABS( InitC2P_Res(3,iES,iX) )
      FrameInv4 = ABS( dB3 ) * ABS( DI_In(1,iES,iX) ) &
                + ABS( B3 ) * ( ABS( dDI(1,iES,iX) ) + ABS( dNF(1,iES,iX) ) ) &
                + ABS( InitC2P_Res(4,iES,iX) )
      NodeReductionTerms(iES,iPart_dN_FrameEnergyInv,iX) = W3_Node(iES,iX) * FrameInv1
      NodeReductionTerms(iES,iPart_dN_FrameMomInv1,iX)   = W3_Node(iES,iX) * FrameInv2
      NodeReductionTerms(iES,iPart_dN_FrameMomInv2,iX)   = W3_Node(iES,iX) * FrameInv3
      NodeReductionTerms(iES,iPart_dN_FrameMomInv3,iX)   = W3_Node(iES,iX) * FrameInv4

      dN_Loc = U_FP( nConservedMoments * ( iES - 1 ) + 1, iX )
      NodeReductionTerms(iES,iPart_dN_Lepton_e,iX)      = Zero
      NodeReductionTerms(iES,iPart_dN_Lepton_mu,iX)     = Zero
      NodeReductionTerms(iES,iPart_dN_Lepton_tau,iX)    = Zero
      NodeReductionTerms(iES,iPart_dN_LeptonInv_e,iX)   = Zero
      NodeReductionTerms(iES,iPart_dN_LeptonInv_mu,iX)  = Zero
      NodeReductionTerms(iES,iPart_dN_LeptonInv_tau,iX) = Zero
      IF ( iFamily == 1 ) THEN
        NodeReductionTerms(iES,iPart_dN_Lepton_e,iX)      = ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodeReductionTerms(iES,iPart_dN_LeptonInv_e,iX)   = W2_Node(iES,iX) * ABS( dN_Loc )
      ELSE IF ( iFamily == 2 ) THEN
        NodeReductionTerms(iES,iPart_dN_Lepton_mu,iX)     = ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodeReductionTerms(iES,iPart_dN_LeptonInv_mu,iX)  = W2_Node(iES,iX) * ABS( dN_Loc )
      ELSE
        NodeReductionTerms(iES,iPart_dN_Lepton_tau,iX)    = -ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodeReductionTerms(iES,iPart_dN_LeptonInv_tau,iX) = W2_Node(iES,iX) * ABS( dN_Loc )
      END IF

      IF ( .NOT. ( W2_Node(iES,iX) > Zero ) &
           .OR. .NOT. ( Dnu_Loc >= Zero .AND. Dnu_Loc <= DnuMax ) &
           .OR. ABS( Inu(1,iES,iX) ) > Dnu_Loc &
           .OR. ABS( Inu(2,iES,iX) ) > Dnu_Loc &
           .OR. ABS( Inu(3,iES,iX) ) > Dnu_Loc &
           .OR. .NOT. ( ComputeVectorNorm3_Scalar( Inu(1,iES,iX), Inu(2,iES,iX), Inu(3,iES,iX) ) <= Dnu_Loc ) &
           .OR. .NOT. ( MomentDamping(1,iES,iX) >= One ) .OR. .NOT. ( MomentDamping(2,iES,iX) >= One ) &
           .OR. .NOT. ( MomentDamping(3,iES,iX) >= One ) .OR. .NOT. ( MomentDamping(4,iES,iX) >= One ) ) THEN
        NodeError(iES,iX) = -1
      END IF
    END DO

    ! --- Kernel 2C-a: Deterministic ascending stride-1 sums over iES = 1..nES ---
    ! When IMD is active, components 1..3 perform the exact compensated family
    ! source sum (NodeReductionTerms(:,1..3), NodeReductionTerms(:,11..13), and Dnu_0_Node *
    ! (EquilibriumCoeffSum + EquilibriumCoeffCorr)) in parallel across the 3 family threads instead
    ! of serially inside Kernel 2C-b.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iAct, iX, iComponent, iES, iMuonPoint, CompSum, FamCorr1 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointComps, nES, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iAct, iX, iComponent, iES, iMuonPoint, CompSum, FamCorr1 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointComps, nES, UseActiveCompact )
#endif
    DO iPointComp = 1, nPointComps
      iAct       = ( iPointComp - 1 ) / nNodePartialSlots + 1
      iComponent = iPointComp - ( iAct - 1 ) * nNodePartialSlots
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( PointStatus(iX) /= 1 ) CYCLE
      IF ( iComponent >= iPart_FamilyCorr_e .AND. iComponent <= iPart_FamilyCorr_tau ) CYCLE
      IF ( iComponent <= iPart_FamilySrc_tau .AND. Enabled(iProc_IMD,iX) ) THEN
        iMuonPoint = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        CompSum    = Zero
        FamCorr1   = Zero
        DO iES = 1, nES
          CALL AccumulateFamilySource( NodeReductionTerms(iES,iComponent,iX),                        CompSum, FamCorr1 )
          CALL AccumulateFamilySource( NodeReductionTerms(iES,iPart_FamilyCorrOffset+iComponent,iX), CompSum, FamCorr1 )
        END DO
        DO iES = 1, nES
          CALL AccumulateFamilySource &
            ( Dnu_0_Node(iES,iX) * ( EquilibriumCoeffSum(iComponent,iES,iMuonPoint) + &
              EquilibriumCoeffCorr(iComponent,iES,iMuonPoint) ), &
              CompSum, FamCorr1 )
        END DO
        PointReductionSums(iComponent,iX) = CompSum + FamCorr1
      ELSE
        CompSum = Zero
        DO iES = 1, nES
          CompSum = CompSum + NodeReductionTerms(iES,iComponent,iX)
        END DO
        PointReductionSums(iComponent,iX) = CompSum
      END IF
    END DO

    ! --- Kernel 2C-s: Flat per-(iX, iS) scaled L2 radiation norms (0 barriers, 0 LDS) ---
    ! Pass 1 batches all bin loads upfront (avoiding serialized short-circuit waits)
    ! and caches SqrtW * Dnu and (SqrtW * RadResidual) / MomentDamping in the
    ! already-consumed NodeReductionTerms(iES, 1:5, iX) slots so Pass 2 avoids
    ! recomputing SQRT(W2_Node) and the four MomentDamping divisions.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsSp) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkSp) &
    !$OMP PRIVATE( iAct, iX, iS, iFirst, iLast, iES, ErrLoc, nBadNorm, &
    !$OMP          W2_Loc, Dnu_Loc, R1, R2, R3, R4, M1, M2, M3, M4, &
    !$OMP          SqrtW, T0, T1, T2, T3, T4, Term, &
    !$OMP          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$OMP          InvMaxDnu, InvMaxRes1, InvMaxRes2, InvMaxRes3, InvMaxRes4, &
    !$OMP          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, InitNormLoc ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iAct, iX, iS, iFirst, iLast, iES, ErrLoc, nBadNorm, &
    !$ACC          W2_Loc, Dnu_Loc, R1, R2, R3, R4, M1, M2, M3, M4, &
    !$ACC          SqrtW, T0, T1, T2, T3, T4, Term, &
    !$ACC          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$ACC          InvMaxDnu, InvMaxRes1, InvMaxRes2, InvMaxRes3, InvMaxRes4, &
    !$ACC          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, InitNormLoc ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, UseActiveCompact )
#endif
    DO iPointSpecies = 1, nPointSpecies
      iAct = ( iPointSpecies - 1 ) / nSpecies + 1
      iS   = iPointSpecies - ( iAct - 1 ) * nSpecies
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( PointStatus(iX) /= 1 ) CYCLE

      iFirst   = ( iS - 1 ) * nE_G + 1
      iLast    = iS * nE_G
      nBadNorm = 0
      MaxDnu   = Zero
      MaxRes1  = Zero
      MaxRes2  = Zero
      MaxRes3  = Zero
      MaxRes4  = Zero
      DO iES = iFirst, iLast
        ErrLoc  = NodeError(iES,iX)
        W2_Loc  = W2_Node(iES,iX)
        Dnu_Loc = Dnu(iES,iX)
        R1      = RadResidual(1,iES,iX)
        R2      = RadResidual(2,iES,iX)
        R3      = RadResidual(3,iES,iX)
        R4      = RadResidual(4,iES,iX)
        M1      = MomentDamping(1,iES,iX)
        M2      = MomentDamping(2,iES,iX)
        M3      = MomentDamping(3,iES,iX)
        M4      = MomentDamping(4,iES,iX)
        IF ( ErrLoc > 0 ) THEN
          nBadNorm = 2
          EXIT
        END IF
        IF ( .NOT. IsFiniteDP( W2_Loc ) .OR. W2_Loc <= Zero &
             .OR. .NOT. IsFiniteDP( Dnu_Loc ) &
             .OR. .NOT. IsFiniteDP( R1 ) .OR. .NOT. IsFiniteDP( R2 ) &
             .OR. .NOT. IsFiniteDP( R3 ) .OR. .NOT. IsFiniteDP( R4 ) &
             .OR. .NOT. IsFiniteDP( M1 ) .OR. M1 < One &
             .OR. .NOT. IsFiniteDP( M2 ) .OR. M2 < One &
             .OR. .NOT. IsFiniteDP( M3 ) .OR. M3 < One &
             .OR. .NOT. IsFiniteDP( M4 ) .OR. M4 < One ) THEN
          nBadNorm = 1
          EXIT
        ELSE
          SqrtW = SQRT( W2_Loc )
          T0    = SqrtW * Dnu_Loc
          T1    = ( SqrtW * R1 ) / M1
          T2    = ( SqrtW * R2 ) / M2
          T3    = ( SqrtW * R3 ) / M3
          T4    = ( SqrtW * R4 ) / M4
          NodeReductionTerms(iES,1,iX) = T0
          NodeReductionTerms(iES,2,iX) = T1
          NodeReductionTerms(iES,3,iX) = T2
          NodeReductionTerms(iES,4,iX) = T3
          NodeReductionTerms(iES,5,iX) = T4
          MaxDnu  = MAX( MaxDnu,  ABS( T0 ) )
          MaxRes1 = MAX( MaxRes1, ABS( T1 ) )
          MaxRes2 = MAX( MaxRes2, ABS( T2 ) )
          MaxRes3 = MAX( MaxRes3, ABS( T3 ) )
          MaxRes4 = MAX( MaxRes4, ABS( T4 ) )
        END IF
      END DO
      IF ( nBadNorm == 2 ) CYCLE
      IF ( nBadNorm == 1 ) THEN
        SpeciesScale(iS,iX) = -One
        CYCLE
      END IF

      InvMaxDnu  = Zero
      InvMaxRes1 = Zero
      InvMaxRes2 = Zero
      InvMaxRes3 = Zero
      InvMaxRes4 = Zero
      IF ( MaxDnu  >= TINY( One ) ) InvMaxDnu  = One / MaxDnu
      IF ( MaxRes1 >= TINY( One ) ) InvMaxRes1 = One / MaxRes1
      IF ( MaxRes2 >= TINY( One ) ) InvMaxRes2 = One / MaxRes2
      IF ( MaxRes3 >= TINY( One ) ) InvMaxRes3 = One / MaxRes3
      IF ( MaxRes4 >= TINY( One ) ) InvMaxRes4 = One / MaxRes4

      SumSqDnu  = Zero
      SumSqRes1 = Zero
      SumSqRes2 = Zero
      SumSqRes3 = Zero
      SumSqRes4 = Zero
      DO iES = iFirst, iLast
        T0 = NodeReductionTerms(iES,1,iX)
        T1 = NodeReductionTerms(iES,2,iX)
        T2 = NodeReductionTerms(iES,3,iX)
        T3 = NodeReductionTerms(iES,4,iX)
        T4 = NodeReductionTerms(iES,5,iX)
        IF ( MaxDnu > Zero ) THEN
          IF ( InvMaxDnu > Zero ) THEN
            Term = T0 * InvMaxDnu
          ELSE
            Term = SafeDivDP( T0, MaxDnu )
          END IF
          SumSqDnu = SumSqDnu + Term * Term
        END IF
        IF ( MaxRes1 > Zero ) THEN
          IF ( InvMaxRes1 > Zero ) THEN
            Term = T1 * InvMaxRes1
          ELSE
            Term = SafeDivDP( T1, MaxRes1 )
          END IF
          SumSqRes1 = SumSqRes1 + Term * Term
        END IF
        IF ( MaxRes2 > Zero ) THEN
          IF ( InvMaxRes2 > Zero ) THEN
            Term = T2 * InvMaxRes2
          ELSE
            Term = SafeDivDP( T2, MaxRes2 )
          END IF
          SumSqRes2 = SumSqRes2 + Term * Term
        END IF
        IF ( MaxRes3 > Zero ) THEN
          IF ( InvMaxRes3 > Zero ) THEN
            Term = T3 * InvMaxRes3
          ELSE
            Term = SafeDivDP( T3, MaxRes3 )
          END IF
          SumSqRes3 = SumSqRes3 + Term * Term
        END IF
        IF ( MaxRes4 > Zero ) THEN
          IF ( InvMaxRes4 > Zero ) THEN
            Term = T4 * InvMaxRes4
          ELSE
            Term = SafeDivDP( T4, MaxRes4 )
          END IF
          SumSqRes4 = SumSqRes4 + Term * Term
        END IF
      END DO

      DnuNorm             = MaxDnu  * SQRT( SumSqDnu )
      RadResNorm(1,iS,iX) = MaxRes1 * SQRT( SumSqRes1 )
      RadResNorm(2,iS,iX) = MaxRes2 * SQRT( SumSqRes2 )
      RadResNorm(3,iS,iX) = MaxRes3 * SQRT( SumSqRes3 )
      RadResNorm(4,iS,iX) = MaxRes4 * SQRT( SumSqRes4 )
      IF ( .NOT. AcceptReady(iX) ) THEN
        InitNormLoc        = MAX( RadResNorm(1,iS,iX), RadResNorm(2,iS,iX), &
                                  RadResNorm(3,iS,iX), RadResNorm(4,iS,iX) )
        InitRadNorm(iS,iX) = InitNormLoc
      END IF
      SpeciesScale(iS,iX) = MAX( DnuNorm, InitialNormScaleFraction * InitRadNorm(iS,iX) )
    END DO

    ! --- Kernel 2C-b: Per-point matter/source algebra and acceptance check ---
    PackedActiveC2P = 0_INT64
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX, iS, iES, iField, iRow, nFamilies, &
    !$OMP          Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$OMP          Beta1, Beta2, Beta3, MovingFrameEnergySrc, MovingFrameMomSrc1, MovingFrameMomSrc2, MovingFrameMomSrc3, &
    !$OMP          Y_Cur_Row, Y_Old_Row, MomentumScale ) &
    !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, nES, dt, Rtol, SourceTolerance, MaxUpdates, UseActiveCompact ) &
    !$OMP REDUCTION( +: PackedActiveC2P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iS, iES, iField, iRow, nFamilies, &
    !$ACC          Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$ACC          Beta1, Beta2, Beta3, MovingFrameEnergySrc, MovingFrameMomSrc1, MovingFrameMomSrc2, MovingFrameMomSrc3, &
    !$ACC          Y_Cur_Row, Y_Old_Row, MomentumScale ) &
    !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, nES, dt, Rtol, SourceTolerance, MaxUpdates, UseActiveCompact ) &
    !$ACC REDUCTION( +: PackedActiveC2P )
#endif
    DO iAct = 1, nLoopPoints
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      NeedC2PCheck(iX) = 0
      IF ( PointStatus(iX) /= 1 ) CYCLE

      ErrReduce  = 0
      IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) ErrReduce = 1
      IF ( ( Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) .OR. Enabled(iProc_IMD,iX) ) &
           .AND. nSpecies < 4 ) ErrReduce = 1

      nAcceptBad = 0
      DO iES = 1, nES
        IF ( NodeError(iES,iX) > 0 ) THEN
          ErrReduce = MAX( ErrReduce, NodeError(iES,iX) )
        ELSE IF ( NodeError(iES,iX) < 0 ) THEN
          nAcceptBad = nAcceptBad + 1
        END IF
      END DO

      WorkCounts(iWork_SourceEvaluations,iX) = WorkCounts(iWork_SourceEvaluations,iX) + 1
      IF ( ErrReduce /= 0 ) THEN
        StatusCode(iX)  = ErrReduce
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = MERGE( iReason_InitialResidual, iReason_SourceFailed, InitEval(iX) )
        PointStatus(iX) = -1
        CYCLE
      END IF

      Beta1 = V(1,iX)
      Beta2 = V(2,iX)
      Beta3 = V(3,iX)
      FamilySource(1:3,iX)                      = PointReductionSums(iPart_FamilySrc_e:iPart_FamilySrc_tau,iX)
      ConservedSource(iCons_LeptonE:iCons_LeptonTau,iX) = FamilySource(1:3,iX)
      ConservedSource(iCons_Energy,iX)             = PointReductionSums(iPart_EnergySrc,iX)
      ConservedSource(iCons_Momentum1:iCons_Momentum3,iX) = PointReductionSums(iPart_MomSrc_1:iPart_MomSrc_3,iX)
      SourceInventory(iCons_LeptonE:iCons_LeptonTau,iX)    = PointReductionSums(iPart_FamilyInv_e:iPart_FamilyInv_tau,iX)
      SourceInventory(iCons_Energy,iX)                = PointReductionSums(iPart_EnergyInv,iX)
      SourceInventory(iCons_Momentum1:iCons_Momentum3,iX)  = PointReductionSums(iPart_MomInv_1:iPart_MomInv_3,iX)
      MuonDestructionRate(1:2,iX)                         = PointReductionSums(iPart_MuonDestr_1:iPart_MuonDestr_2,iX)

      IF ( .NOT. AcceptReady(iX) ) THEN
        Error = 0
        IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) Error = 1
        DO iS = 1, nSpecies
          IF ( SpeciesScale(iS,iX) < Zero ) Error = 1
        END DO
        IF ( Error /= 0 ) THEN
          InitRadNorm(:,iX) = Zero
          StatusCode(iX)    = Error
          StageCode(iX)     = iStage_BalancedStage
          ReasonCode(iX)    = iReason_InitialAccept
          PointStatus(iX)   = -1
          CYCLE
        END IF
        DO iS = nSpecies + 1, 6
          InitRadNorm(iS,iX) = Zero
        END DO
        AcceptReady(iX) = .TRUE.
      END IF

      ResidualAccepted       = .FALSE.
      RadiationTest(:,:,iX)  = 0
      ConservationTest(:,iX) = 0
      SourceTest(:,iX)       = 0
      nFamilies              = nSpecies / 2

      ! Store conservation and source residuals/scales directly into the per-point
      ! workspace arrays ConservationRes, ConservationInv, SourceRes, SourceResScale (no live scalar temporaries
      ! across acceptance checks, preventing compiler shared-global temporary synthesis).
      ConservationRes(iCons_LeptonE,iX)   = U_FP(FamilyOffset + 1, iX) - PointReductionSums(iPart_dN_Lepton_e,iX)
      ConservationRes(iCons_LeptonMu,iX)  = U_FP(FamilyOffset + 2, iX) - PointReductionSums(iPart_dN_Lepton_mu,iX)
      ConservationRes(iCons_LeptonTau,iX) = PointReductionSums(iPart_dN_Lepton_tau,iX)
      ConservationRes(iCons_Energy,iX)    = dMatterExchange(iMatterEnergy,iX) - PointReductionSums(iPart_dN_Energy,iX)
      ConservationRes(iCons_Momentum1,iX) = dMatterExchange(iMatterBeta1,iX)  - PointReductionSums(iPart_dN_Mom1,iX)
      ConservationRes(iCons_Momentum2,iX) = dMatterExchange(iMatterBeta2,iX)  - PointReductionSums(iPart_dN_Mom2,iX)
      ConservationRes(iCons_Momentum3,iX) = dMatterExchange(iMatterBeta3,iX)  - PointReductionSums(iPart_dN_Mom3,iX)

      ConservationInv(iCons_LeptonE,iX)   = ABS( U_FP(FamilyOffset + 1, iX) ) + PointReductionSums(iPart_dN_LeptonInv_e,iX)
      ConservationInv(iCons_LeptonMu,iX)  = ABS( U_FP(FamilyOffset + 2, iX) ) + PointReductionSums(iPart_dN_LeptonInv_mu,iX)
      ConservationInv(iCons_LeptonTau,iX) = PointReductionSums(iPart_dN_LeptonInv_tau,iX)
      ConservationInv(iCons_Energy,iX)    = ABS( dMatterExchange(iMatterEnergy,iX) ) + PointReductionSums(iPart_dN_EnergyInv,iX)
      ConservationInv(iCons_Momentum1,iX) = ABS( dMatterExchange(iMatterBeta1,iX) )  + PointReductionSums(iPart_dN_MomInv1,iX)
      ConservationInv(iCons_Momentum2,iX) = ABS( dMatterExchange(iMatterBeta2,iX) )  + PointReductionSums(iPart_dN_MomInv2,iX)
      ConservationInv(iCons_Momentum3,iX) = ABS( dMatterExchange(iMatterBeta3,iX) )  + PointReductionSums(iPart_dN_MomInv3,iX)

      MovingFrameEnergySrc  = ConservedSource(iCons_Energy,iX) &
               + ( Beta1 * ConservedSource(iCons_Momentum1,iX) &
                   + Beta2 * ConservedSource(iCons_Momentum2,iX) &
                   + Beta3 * ConservedSource(iCons_Momentum3,iX) )
      MovingFrameMomSrc1 = ConservedSource(iCons_Momentum1,iX) + Beta1 * ConservedSource(iCons_Energy,iX)
      MovingFrameMomSrc2 = ConservedSource(iCons_Momentum2,iX) + Beta2 * ConservedSource(iCons_Energy,iX)
      MovingFrameMomSrc3 = ConservedSource(iCons_Momentum3,iX) + Beta3 * ConservedSource(iCons_Energy,iX)

      SourceRes(iCons_LeptonE,iX)   = dMatterExchange(iMatterYe,iX) - dt * FamilySource(1,iX)
      SourceRes(iCons_LeptonMu,iX)  = dMatterExchange(iMatterYm,iX) - dt * FamilySource(2,iX)
      SourceRes(iCons_LeptonTau,iX) = Zero
      SourceRes(iCons_Energy,iX)    = ( dMatterExchange(iMatterEnergy,iX) - dt * MovingFrameEnergySrc  ) - &
        PointReductionSums(iPart_dN_FrameEnergy,iX)
      SourceRes(iCons_Momentum1,iX) = ( dMatterExchange(iMatterBeta1,iX)  - dt * MovingFrameMomSrc1 ) - &
        PointReductionSums(iPart_dN_FrameMom1,iX)
      SourceRes(iCons_Momentum2,iX) = ( dMatterExchange(iMatterBeta2,iX)  - dt * MovingFrameMomSrc2 ) - &
        PointReductionSums(iPart_dN_FrameMom2,iX)
      SourceRes(iCons_Momentum3,iX) = ( dMatterExchange(iMatterBeta3,iX)  - dt * MovingFrameMomSrc3 ) - &
        PointReductionSums(iPart_dN_FrameMom3,iX)

      SourceResScale(iCons_LeptonE,iX)   = ABS( dMatterExchange(iMatterYe,iX) ) + dt * SourceInventory(iCons_LeptonE,iX)
      SourceResScale(iCons_LeptonMu,iX)  = ABS( dMatterExchange(iMatterYm,iX) ) + dt * SourceInventory(iCons_LeptonMu,iX)
      SourceResScale(iCons_LeptonTau,iX) = Zero + dt * SourceInventory(iCons_LeptonTau,iX)
      SourceResScale(iCons_Energy,iX)    = ( ABS( dMatterExchange(iMatterEnergy,iX) ) + &
        PointReductionSums(iPart_dN_FrameEnergyInv,iX) ) &
                                    + dt * ( SourceInventory(iCons_Energy,iX) &
                                             + ( ABS( Beta1 ) * SourceInventory(iCons_Momentum1,iX) &
                                                 + ABS( Beta2 ) * SourceInventory(iCons_Momentum2,iX) &
                                                 + ABS( Beta3 ) * SourceInventory(iCons_Momentum3,iX) ) )
      SourceResScale(iCons_Momentum1,iX) = ( ABS( dMatterExchange(iMatterBeta1,iX) ) + &
        PointReductionSums(iPart_dN_FrameMomInv1,iX) ) &
                                    + dt * ( SourceInventory(iCons_Momentum1,iX) + &
                                      ABS( Beta1 ) * SourceInventory(iCons_Energy,iX) )
      SourceResScale(iCons_Momentum2,iX) = ( ABS( dMatterExchange(iMatterBeta2,iX) ) + &
        PointReductionSums(iPart_dN_FrameMomInv2,iX) ) &
                                    + dt * ( SourceInventory(iCons_Momentum2,iX) + &
                                      ABS( Beta2 ) * SourceInventory(iCons_Energy,iX) )
      SourceResScale(iCons_Momentum3,iX) = ( ABS( dMatterExchange(iMatterBeta3,iX) ) + &
        PointReductionSums(iPart_dN_FrameMomInv3,iX) ) &
                                    + dt * ( SourceInventory(iCons_Momentum3,iX) + &
                                      ABS( Beta3 ) * SourceInventory(iCons_Energy,iX) )

      Error = 0
      IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 &
           .OR. Rtol <= Zero .OR. SourceTolerance <= Zero &
           .OR. .NOT. ( ComputeVectorNorm3_Scalar( Beta1, Beta2, Beta3 ) < One ) &
           .OR. ( ActiveMatter(2,iX) .AND. nFamilies < 2 ) &
           .OR. nAcceptBad > 0 ) THEN
        Error = 1
      END IF
      DO iS = 1, nSpecies
        IF ( .NOT. ( SpeciesScale(iS,iX) >= Zero ) ) Error = 1
      END DO
      DO iField = 1, 7
        IF ( .NOT. ( ConservationInv(iField,iX) >= Zero .AND. SourceResScale(iField,iX) >= Zero ) ) Error = 1
      END DO

      IF ( Error == 0 ) THEN
        DO iS = nSpecies + 1, 6
          RadResNorm(:,iS,iX) = Zero
          SpeciesScale(iS,iX) = Zero
        END DO
        DO iS = 1, nSpecies
          DO iField = 1, 4
            CALL CompareAcceptance( RadResNorm(iField,iS,iX), SpeciesScale(iS,iX), &
                                    Rtol, Zero, Zero, RadiationTest(iField,iS,iX), Error )
            IF ( Error /= 0 ) EXIT
          END DO
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        DO iField = 1, 7
          IF ( iField <= 3 .AND. iField > nFamilies ) CYCLE
          CALL CheckConservation( ConservationRes(iField,iX), ConservationInv(iField,iX), ConservationTest(iField,iX), Error )
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        DO iRow = 1, MIN( 2, nFamilies )
          IF ( iRow == 1 ) THEN
            Y_Cur_Row = Ye(iX)
            Y_Old_Row = Ye_old(iX)
          ELSE
            Y_Cur_Row = Ym(iX)
            Y_Old_Row = Ym_old(iX)
          END IF
          SourceResScale(iRow,iX) = ABS( Y_Cur_Row ) + ABS( Y_Cur_Row + SourceRes(iRow,iX) ) + ABS( Y_Old_Row )
        END DO
        MomentumScale   = ComputeVectorNorm3_Scalar( SourceResScale(5,iX), SourceResScale(6,iX), SourceResScale(7,iX) )
        SourceResScale(5:7,iX) = MomentumScale
        DO iRow = 1, 7
          IF ( iRow == 3 ) CYCLE
          IF ( iRow <= 2 ) THEN
            IF ( iRow > nFamilies .OR. .NOT. ActiveMatter(iRow,iX) ) CYCLE
          END IF
          CALL CompareAcceptance( SourceRes(iRow,iX), SourceResScale(iRow,iX), SourceTolerance, SQRT( TINY( One ) ), &
                                  Zero, SourceTest(iRow,iX), Error )
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        ResidualAccepted = .NOT. ( ANY( RadiationTest(:,:,iX) == 2 ) &
          .OR. ANY( ConservationTest(:,iX) == 2 ) .OR. ANY( SourceTest(:,iX) == 2 ) )
      END IF
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = MERGE( iReason_InitialAccept, iReason_AcceptCheck, InitEval(iX) )
        PointStatus(iX) = -1
        CYCLE
      END IF

      IF ( InitEval(iX) ) FirstRadScale(:,iX) = SpeciesScale(:,iX)
      IF ( ResidualAccepted ) THEN
        NeedC2PCheck(iX) = 1
        PackedActiveC2P  = PackedActiveC2P + ISHFT( 1_INT64, 30 )
        CYCLE
      END IF
      IF ( IterCount(iX) == MaxUpdates ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
        CYCLE
      END IF
      PackedActiveC2P = PackedActiveC2P + 1_INT64
    END DO

    nStillActive = INT( IAND( PackedActiveC2P, 1073741823_INT64 ) )
    nNeedC2P     = INT( ISHFT( PackedActiveC2P, -30 ) )

    ! --- Kernel 2D: Lazy pure-scalar forward-map C2P compatibility check ---
    IF ( nNeedC2P > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iAct, iX, iES, B1, B2, B3, dB1, dB2, dB3, BetaDotdI, Kappa1, Kappa2, Kappa3, &
      !$OMP          dNF_Fwd1, dNF_Fwd2, dNF_Fwd3, dNF_Fwd4, SqrtW, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iAct, iX, iES, B1, B2, B3, dB1, dB2, dB3, BetaDotdI, Kappa1, Kappa2, Kappa3, &
      !$ACC          dNF_Fwd1, dNF_Fwd2, dNF_Fwd3, dNF_Fwd4, SqrtW, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, UseActiveCompact )
#endif
      DO iPointNode = 1, nPointNodes
        iAct = ( iPointNode - 1 ) / nES + 1
        iES  = iPointNode - ( iAct - 1 ) * nES
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        B1  = V(1,iX)
        B2  = V(2,iX)
        B3  = V(3,iX)
        dB1 = -dMatterExchange(iMatterBeta1,iX)
        dB2 = -dMatterExchange(iMatterBeta2,iX)
        dB3 = -dMatterExchange(iMatterBeta3,iX)
        CALL ComputeMinerboPressureIncDotBeta_Scalar &
          ( DI_In(1,iES,iX), DI_In(2,iES,iX), DI_In(3,iES,iX), DI_In(4,iES,iX), &
            dDI(1,iES,iX), dDI(2,iES,iX), dDI(3,iES,iX), dDI(4,iES,iX), &
            DI_Uncapped(1,iES,iX), DI_Uncapped(2,iES,iX), DI_Uncapped(3,iES,iX), DI_Uncapped(4,iES,iX), &
            B1, B2, B3, dB1, dB2, dB3, Kappa1, Kappa2, Kappa3, Error )
        IF ( Error /= 0 ) THEN
          NodeError(iES,iX) = Error
          CYCLE
        END IF
        BetaDotdI = B1  * dDI(2,iES,iX)   + B2  * dDI(3,iES,iX)   + B3  * dDI(4,iES,iX) &
                  + dB1 * DI_In(2,iES,iX) + dB2 * DI_In(3,iES,iX) + dB3 * DI_In(4,iES,iX)
        dNF_Fwd1  = ( DI_Uncapped(1,iES,iX) - DI_In(1,iES,iX) ) + BetaDotdI + InitC2P_Res(1,iES,iX)
        dNF_Fwd2  = dDI(2,iES,iX) + Kappa1 + InitC2P_Res(2,iES,iX)
        dNF_Fwd3  = dDI(3,iES,iX) + Kappa2 + InitC2P_Res(3,iES,iX)
        dNF_Fwd4  = dDI(4,iES,iX) + Kappa3 + InitC2P_Res(4,iES,iX)
        SqrtW     = SQRT( W2_Node(iES,iX) )
        NodeReductionTerms(iES,1,iX) = ABS( SqrtW * ( dNF_Fwd1 - dNF(1,iES,iX) ) )
        NodeReductionTerms(iES,2,iX) = ABS( SqrtW * ( dNF_Fwd2 - dNF(2,iES,iX) ) )
        NodeReductionTerms(iES,3,iX) = ABS( SqrtW * ( dNF_Fwd3 - dNF(3,iES,iX) ) )
        NodeReductionTerms(iES,4,iX) = ABS( SqrtW * ( dNF_Fwd4 - dNF(4,iES,iX) ) )
        NodeError(iES,iX)     = 0
      END DO

      ! --- Kernel 2D-s: Parallel per-(iX, iS) scaled L2 forward-map C2P compatibility norm ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsSp) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkSp) &
      !$OMP PRIVATE( iAct, iX, iS, iFirst, iLast, iES, C2PPass, &
      !$OMP          MaxDiff1, MaxDiff2, MaxDiff3, MaxDiff4, InvMax1, InvMax2, InvMax3, InvMax4, &
      !$OMP          SumSq1, SumSq2, SumSq3, SumSq4, Term, ScaleRatio, NormVal, TolScale ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, Rtol, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iAct, iX, iS, iFirst, iLast, iES, C2PPass, &
      !$ACC          MaxDiff1, MaxDiff2, MaxDiff3, MaxDiff4, InvMax1, InvMax2, InvMax3, InvMax4, &
      !$ACC          SumSq1, SumSq2, SumSq3, SumSq4, Term, ScaleRatio, NormVal, TolScale ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, Rtol, UseActiveCompact )
#endif
      DO iPointSpecies = 1, nPointSpecies
        iAct = ( iPointSpecies - 1 ) / nSpecies + 1
        iS   = iPointSpecies - ( iAct - 1 ) * nSpecies
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE

        iFirst   = ( iS - 1 ) * nE_G + 1
        iLast    = iS * nE_G
        C2PPass  = .TRUE.
        MaxDiff1 = Zero
        MaxDiff2 = Zero
        MaxDiff3 = Zero
        MaxDiff4 = Zero
        DO iES = iFirst, iLast
          IF ( NodeError(iES,iX) /= 0 ) THEN
            C2PPass = .FALSE.
            EXIT
          END IF
          Term = NodeReductionTerms(iES,1,iX)
          IF ( .NOT. IsFiniteDP( Term ) ) THEN
            C2PPass = .FALSE.
            EXIT
          END IF
          IF ( Term > MaxDiff1 ) MaxDiff1 = Term
          Term = NodeReductionTerms(iES,2,iX)
          IF ( .NOT. IsFiniteDP( Term ) ) THEN
            C2PPass = .FALSE.
            EXIT
          END IF
          IF ( Term > MaxDiff2 ) MaxDiff2 = Term
          Term = NodeReductionTerms(iES,3,iX)
          IF ( .NOT. IsFiniteDP( Term ) ) THEN
            C2PPass = .FALSE.
            EXIT
          END IF
          IF ( Term > MaxDiff3 ) MaxDiff3 = Term
          Term = NodeReductionTerms(iES,4,iX)
          IF ( .NOT. IsFiniteDP( Term ) ) THEN
            C2PPass = .FALSE.
            EXIT
          END IF
          IF ( Term > MaxDiff4 ) MaxDiff4 = Term
        END DO

        IF ( C2PPass ) THEN
          InvMax1 = Zero
          InvMax2 = Zero
          InvMax3 = Zero
          InvMax4 = Zero
          IF ( MaxDiff1 >= TINY( One ) ) InvMax1 = One / MaxDiff1
          IF ( MaxDiff2 >= TINY( One ) ) InvMax2 = One / MaxDiff2
          IF ( MaxDiff3 >= TINY( One ) ) InvMax3 = One / MaxDiff3
          IF ( MaxDiff4 >= TINY( One ) ) InvMax4 = One / MaxDiff4
          SumSq1  = Zero
          SumSq2  = Zero
          SumSq3  = Zero
          SumSq4  = Zero
          DO iES = iFirst, iLast
            IF ( MaxDiff1 > Zero ) THEN
              Term = NodeReductionTerms(iES,1,iX)
              IF ( InvMax1 > Zero ) THEN
                ScaleRatio = Term * InvMax1
              ELSE
                ScaleRatio = SafeDivDP( Term, MaxDiff1 )
              END IF
              SumSq1 = SumSq1 + ScaleRatio * ScaleRatio
            END IF
            IF ( MaxDiff2 > Zero ) THEN
              Term = NodeReductionTerms(iES,2,iX)
              IF ( InvMax2 > Zero ) THEN
                ScaleRatio = Term * InvMax2
              ELSE
                ScaleRatio = SafeDivDP( Term, MaxDiff2 )
              END IF
              SumSq2 = SumSq2 + ScaleRatio * ScaleRatio
            END IF
            IF ( MaxDiff3 > Zero ) THEN
              Term = NodeReductionTerms(iES,3,iX)
              IF ( InvMax3 > Zero ) THEN
                ScaleRatio = Term * InvMax3
              ELSE
                ScaleRatio = SafeDivDP( Term, MaxDiff3 )
              END IF
              SumSq3 = SumSq3 + ScaleRatio * ScaleRatio
            END IF
            IF ( MaxDiff4 > Zero ) THEN
              Term = NodeReductionTerms(iES,4,iX)
              IF ( InvMax4 > Zero ) THEN
                ScaleRatio = Term * InvMax4
              ELSE
                ScaleRatio = SafeDivDP( Term, MaxDiff4 )
              END IF
              SumSq4 = SumSq4 + ScaleRatio * ScaleRatio
            END IF
          END DO
          TolScale = Rtol * SpeciesScale(iS,iX)
          NormVal  = MaxDiff1 * SQRT( SumSq1 )
          IF ( .NOT. ( NormVal <= TolScale ) ) C2PPass = .FALSE.
          NormVal  = MaxDiff2 * SQRT( SumSq2 )
          IF ( .NOT. ( NormVal <= TolScale ) ) C2PPass = .FALSE.
          NormVal  = MaxDiff3 * SQRT( SumSq3 )
          IF ( .NOT. ( NormVal <= TolScale ) ) C2PPass = .FALSE.
          NormVal  = MaxDiff4 * SQRT( SumSq4 )
          IF ( .NOT. ( NormVal <= TolScale ) ) C2PPass = .FALSE.
        END IF

        PointReductionSums(iS,iX) = MERGE( One, Zero, C2PPass )
      END DO

      ! --- Kernel 2D-b: Lean per-point species-pass fold & acceptance commit ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, iS, C2PPass ) &
      !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nSpecies, MaxUpdates, UseActiveCompact ) &
      !$OMP REDUCTION( +: nStillActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iS, C2PPass ) &
      !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nSpecies, MaxUpdates, UseActiveCompact ) &
      !$ACC REDUCTION( +: nStillActive )
#endif
      DO iAct = 1, nLoopPoints
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        C2PPass = .TRUE.
        DO iS = 1, nSpecies
          IF ( PointReductionSums(iS,iX) /= One ) THEN
            C2PPass = .FALSE.
            EXIT
          END IF
        END DO

        IF ( C2PPass ) THEN
          StatusCode(iX)  = 0
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_Accepted
          PointStatus(iX) = 2
          CYCLE
        END IF
        IF ( IterCount(iX) == MaxUpdates ) THEN
          StatusCode(iX)  = 7
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_BudgetExhausted
          PointStatus(iX) = -1
          CYCLE
        END IF
        nStillActive = nStillActive + 1
      END DO
    END IF
  END SUBROUTINE EvaluateResidualAndAcceptance_Range


  ! ===========================================================================
  ! Pure-scalar candidate primitive C2P recovery (node and point)
  ! ===========================================================================

  SUBROUTINE RecoverPrimitiveNode &
    ( iX, iES, DnuMax, B1, B2, B3, BetaNorm, dB1, dB2, dB3, MaxRecoveryIterations, &
      NodeIters, NodeEnergyChg, NodeLimFam, &
      NodeLimExch1, NodeLimExch2, NodeLimExch3, NodeLimExch4, Error )
    ! Pure-scalar single energy-species node C2P recovery, energy exchange, and
    ! upper-cap limiting tally (zero local stack arrays passed across DECLARE TARGET).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: DnuMax, B1, B2, B3, BetaNorm, dB1, dB2, dB3
    INTEGER,  INTENT(out) :: NodeIters, Error
    REAL(DP), INTENT(out) :: NodeEnergyChg, NodeLimFam
    REAL(DP), INTENT(out) :: NodeLimExch1, NodeLimExch2, NodeLimExch3, NodeLimExch4

    INTEGER  :: iFP0, NodeErr, iAdjust
    REAL(DP) :: NF1, NF2, NF3, NF4, DI1, DI2, DI3, DI4, FluxNorm
    REAL(DP) :: CapFrac, ConeScale, EnergyChg, ChargeSign, PB1, PB2, PB3
    REAL(DP) :: CapScale, dDI_Cap1, dDI_Cap2, dDI_Cap3, dDI_Cap4, BetaDotCapI
    REAL(DP) :: dNF_C1, dNF_C2, dNF_C3, dNF_C4

    NodeIters     = 0
    NodeEnergyChg = Zero
    NodeLimFam    = Zero
    NodeLimExch1  = Zero
    NodeLimExch2  = Zero
    NodeLimExch3  = Zero
    NodeLimExch4  = Zero

    iFP0              = nConservedMoments * ( iES - 1 )
    dNF(1,iES,iX)     = U_FP(iFP0 + 1, iX)
    dNF(2,iES,iX)     = U_FP(iFP0 + 2, iX)
    dNF(3,iES,iX)     = U_FP(iFP0 + 3, iX)
    dNF(4,iES,iX)     = U_FP(iFP0 + 4, iX)
    dNF_Cap(1,iES,iX) = Zero
    dNF_Cap(2,iES,iX) = Zero
    dNF_Cap(3,iES,iX) = Zero
    dNF_Cap(4,iES,iX) = Zero

    NF1      = NF_In(1,iES,iX) + dNF(1,iES,iX)
    NF2      = NF_In(2,iES,iX) + dNF(2,iES,iX)
    NF3      = NF_In(3,iES,iX) + dNF(3,iES,iX)
    NF4      = NF_In(4,iES,iX) + dNF(4,iES,iX)
    FluxNorm = ComputeVectorNorm3_Scalar( NF2, NF3, NF4 )
    Error    = 2
    IF ( .NOT. ( NF1 >= FluxNorm ) ) RETURN

    IF ( BetaNorm == Zero .OR. NF1 == Zero ) THEN
      DI1       = NF1; DI2 = NF2; DI3 = NF3; DI4 = NF4
      NodeIters = 0
      NodeErr   = 0
    ELSE
      CALL RecoverIncoming_TwoMoment_Scalar &
        ( NF1, NF2, NF3, NF4, B1, B2, B3, DnuMax, MaxRecoveryIterations, &
          .FALSE., Zero, Zero, Zero, Zero, DI1, DI2, DI3, DI4, NodeIters, NodeErr )
    END IF
    DI_Uncapped(1,iES,iX) = DI1
    DI_Uncapped(2,iES,iX) = DI2
    DI_Uncapped(3,iES,iX) = DI3
    DI_Uncapped(4,iES,iX) = DI4
    Error = NodeErr
    IF ( Error /= 0 ) RETURN

    FluxNorm = ComputeVectorNorm3_Scalar( DI2, DI3, DI4 )
    Error    = 2
    IF ( .NOT. ( DI1 >= Zero &
                 .AND. ABS( DI2 ) <= DI1 .AND. ABS( DI3 ) <= DI1 .AND. ABS( DI4 ) <= DI1 &
                 .AND. FluxNorm <= DI1 ) ) RETURN

    dDI(2,iES,iX) = DI2 - DI_In(2,iES,iX)
    dDI(3,iES,iX) = DI3 - DI_In(3,iES,iX)
    dDI(4,iES,iX) = DI4 - DI_In(4,iES,iX)
    dDI(1,iES,iX) = dNF(1,iES,iX) - InitC2P_Res(1,iES,iX) &
                  - ( B1  * dDI(2,iES,iX)   + B2  * dDI(3,iES,iX)   + B3  * dDI(4,iES,iX) ) &
                  + ( dB1 * DI_In(2,iES,iX) + dB2 * DI_In(3,iES,iX) + dB3 * DI_In(4,iES,iX) )

    EnergyChg     = dNF(1,iES,iX) - InitC2P_Res(1,iES,iX) &
                  + ( B1  * dDI(2,iES,iX)   + B2  * dDI(3,iES,iX)   + B3  * dDI(4,iES,iX) ) &
                  - ( dB1 * DI_In(2,iES,iX) + dB2 * DI_In(3,iES,iX) + dB3 * DI_In(4,iES,iX) )
    NodeEnergyChg = W3_Node(iES,iX) * EnergyChg

    DI_Capped(1,iES,iX) = DI1
    DI_Capped(2,iES,iX) = DI2
    DI_Capped(3,iES,iX) = DI3
    DI_Capped(4,iES,iX) = DI4
    IF ( DI1 <= DnuMax ) THEN
      Error = 0
      RETURN
    END IF

    CapFrac             = DnuMax / DI1
    DI_Capped(1,iES,iX) = DnuMax
    DI_Capped(2,iES,iX) = CapFrac * DI2
    DI_Capped(3,iES,iX) = CapFrac * DI3
    DI_Capped(4,iES,iX) = CapFrac * DI4
    FluxNorm = ComputeVectorNorm3_Scalar( DI_Capped(2,iES,iX), DI_Capped(3,iES,iX), DI_Capped(4,iES,iX) )
    IF ( FluxNorm > DnuMax ) THEN
      DO iAdjust = 1, 3
        IF ( ABS( DI_Capped(2,iES,iX) ) > DnuMax ) DI_Capped(2,iES,iX) = SIGN( DnuMax, DI_Capped(2,iES,iX) )
        IF ( ABS( DI_Capped(3,iES,iX) ) > DnuMax ) DI_Capped(3,iES,iX) = SIGN( DnuMax, DI_Capped(3,iES,iX) )
        IF ( ABS( DI_Capped(4,iES,iX) ) > DnuMax ) DI_Capped(4,iES,iX) = SIGN( DnuMax, DI_Capped(4,iES,iX) )
        FluxNorm = ComputeVectorNorm3_Scalar( DI_Capped(2,iES,iX), DI_Capped(3,iES,iX), DI_Capped(4,iES,iX) )
        IF ( FluxNorm <= DnuMax ) EXIT
        ConeScale = NEAREST( SafeDivDP( DnuMax, FluxNorm ), -One )
        IF ( iAdjust >= 2 ) ConeScale = MIN( ConeScale, One - 4.0_DP * EPSILON( One ) )
        IF ( ConeScale >= One ) ConeScale = NEAREST( One, -One )
        DI_Capped(2,iES,iX) = ConeScale * DI_Capped(2,iES,iX)
        DI_Capped(3,iES,iX) = ConeScale * DI_Capped(3,iES,iX)
        DI_Capped(4,iES,iX) = ConeScale * DI_Capped(4,iES,iX)
        FluxNorm = ComputeVectorNorm3_Scalar( DI_Capped(2,iES,iX), DI_Capped(3,iES,iX), DI_Capped(4,iES,iX) )
        IF ( FluxNorm <= DnuMax ) EXIT
      END DO
      IF ( .NOT. ( FluxNorm <= DnuMax ) ) THEN
        Error = 2
        RETURN
      END IF
    END IF
    dDI_Cap1            = DnuMax - DI1
    CapScale            = dDI_Cap1 / DI1
    dDI_Cap2            = CapScale * DI2
    dDI_Cap3            = CapScale * DI3
    dDI_Cap4            = CapScale * DI4

    CALL ComputeMinerboPressureDotBeta_Scalar( DI1, DI2, DI3, DI4, B1, B2, B3, PB1, PB2, PB3, Error )
    IF ( Error /= 0 ) RETURN

    BetaDotCapI       = B1 * dDI_Cap2 + B2 * dDI_Cap3 + B3 * dDI_Cap4
    dNF_C1            = dDI_Cap1 + BetaDotCapI
    dNF_C2            = dDI_Cap2 + CapScale * PB1
    dNF_C3            = dDI_Cap3 + CapScale * PB2
    dNF_C4            = dDI_Cap4 + CapScale * PB3
    dNF_Cap(1,iES,iX) = dNF_C1
    dNF_Cap(2,iES,iX) = dNF_C2
    dNF_Cap(3,iES,iX) = dNF_C3
    dNF_Cap(4,iES,iX) = dNF_C4

    ChargeSign   = ChargeSign_ES(iES)
    NodeLimFam   = ChargeSign * W2_Node(iES,iX) * dNF_C1
    NodeLimExch1 = W3_Node(iES,iX) * ( dDI_Cap1 + Two * BetaDotCapI )
    NodeLimExch2 = W3_Node(iES,iX) * ( dNF_C2 + B1 * dDI_Cap1 )
    NodeLimExch3 = W3_Node(iES,iX) * ( dNF_C3 + B2 * dDI_Cap1 )
    NodeLimExch4 = W3_Node(iES,iX) * ( dNF_C4 + B3 * dDI_Cap1 )
    Error        = 0
  END SUBROUTINE RecoverPrimitiveNode


  SUBROUTINE RecoverPrimitiveState &
    ( iX, nE_G, nSpecies, DnuMax, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      Ye_Out, Ym_Out, Beta_Out, E_Out, MatterTransfer, CandidateLimitingMoments, LastRecoverySteps, Error )
    ! Cold-path per-point primitive recovery from U_FP(:,iX) via pure-scalar
    ! RecoverPrimitiveNode and exact finite energy conservation (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: DnuMax, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)  :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(out) :: Ye_Out, Ym_Out, Beta_Out(3), E_Out, MatterTransfer(6), CandidateLimitingMoments(7)
    INTEGER,  INTENT(out) :: LastRecoverySteps, Error

    INTEGER  :: iES, iS, iFamily, nES, NodeIters, NodeErr
    REAL(DP) :: dY1, dY2, dB1, dB2, dB3, B1, B2, B3, BetaNorm, CompSum
    REAL(DP) :: NodeEnergyChg, NodeLimFam, LimE1, LimE2, LimE3, LimE4
    REAL(DP) :: LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyChgSum

    nES = nE_G * nSpecies
    dY1 = U_FP(FamilyOffset + 1, iX)
    dY2 = U_FP(FamilyOffset + 2, iX)
    dB1 = U_FP(MomentumOffset + 1, iX)
    dB2 = U_FP(MomentumOffset + 2, iX)
    dB3 = U_FP(MomentumOffset + 3, iX)

    Error                    = 1
    LastRecoverySteps        = 0
    MatterTransfer           = Zero
    Ye_Out                   = Zero
    Ym_Out                   = Zero
    Beta_Out                 = Zero
    E_Out                    = Zero
    CandidateLimitingMoments = Zero

    MatterTransfer(1) = dY1
    MatterTransfer(2) = dY2
    MatterTransfer(4) = dB1
    MatterTransfer(5) = dB2
    MatterTransfer(6) = dB3
    Ye_Out            = Ye_In - dY1
    Ym_Out            = Ym_In - dY2
    B1                = V_In(1) - dB1
    B2                = V_In(2) - dB2
    B3                = V_In(3) - dB3
    Beta_Out(1)       = B1
    Beta_Out(2)       = B2
    Beta_Out(3)       = B3

    CompSum  = Ye_Out + Ym_Out
    BetaNorm = ComputeVectorNorm3_Scalar( B1, B2, B3 )
    IF ( .NOT. ( Ye_Out >= Ye_Min .AND. Ye_Out <= Ye_Max &
                 .AND. Ym_Out >= Ym_Min .AND. Ym_Out <= Ym_Max &
                 .AND. CompSum >= Yp_Min .AND. CompSum <= Yp_Max ) ) RETURN
    IF ( .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) RETURN

    EnergyChgSum = Zero
    LimF1 = Zero; LimF2 = Zero; LimF3 = Zero
    LimM4 = Zero; LimM5 = Zero; LimM6 = Zero; LimM7 = Zero
    DO iES = 1, nES
      CALL RecoverPrimitiveNode &
        ( iX, iES, DnuMax, B1, B2, B3, BetaNorm, dB1, dB2, dB3, MaxRecoveryIterations, &
          NodeIters, NodeEnergyChg, NodeLimFam, LimE1, LimE2, LimE3, LimE4, NodeErr )
      LastRecoverySteps = LastRecoverySteps + NodeIters
      Error             = NodeErr
      IF ( Error /= 0 ) RETURN
      EnergyChgSum = EnergyChgSum + NodeEnergyChg
      IF ( NodeLimFam /= Zero ) THEN
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        IF ( iFamily == 1 ) THEN
          LimF1 = LimF1 + NodeLimFam
        ELSE IF ( iFamily == 2 ) THEN
          LimF2 = LimF2 + NodeLimFam
        ELSE
          LimF3 = LimF3 + NodeLimFam
        END IF
        LimM4 = LimM4 + LimE1
        LimM5 = LimM5 + LimE2
        LimM6 = LimM6 + LimE3
        LimM7 = LimM7 + LimE4
      END IF
    END DO

    MatterTransfer(3)           = EnergyChgSum
    CandidateLimitingMoments(1) = LimF1
    CandidateLimitingMoments(2) = LimF2
    CandidateLimitingMoments(3) = LimF3
    CandidateLimitingMoments(4) = LimM4
    CandidateLimitingMoments(5) = LimM5
    CandidateLimitingMoments(6) = LimM6
    CandidateLimitingMoments(7) = LimM7
    E_Out = E_In - EnergyChgSum &
          + ( V_In(1) * dB1 + V_In(2) * dB2 + V_In(3) * dB3 ) &
          - Half * ( dB1 * dB1 + dB2 * dB2 + dB3 * dB3 )
    Error = 0
  END SUBROUTINE RecoverPrimitiveState


  ! ===========================================================================
  ! Host-only per-process diagnostic source breakdown
  ! ===========================================================================

  SUBROUTINE ComputeCollisionSources_ProcessDiag &
    ( nE_G, nSpecies, Enabled_Arr, W2_Arr, W3_Arr, &
      Dnu_0_Arr, OneMinusDnu_0_Arr, dDnu_Eq_Arr, Inu_Arr, Dnu_Arr, OneMinusDnu_Arr, &
      Chi_Arr, Sigma_Arr, ScatGain_Arr, ScatLoss_Arr, PairGain_Arr, PairLoss_Arr, &
      FlavorGain_Arr, FlavorLoss_Arr, SigmaByProc_Arr, SourceByProcess, SpecSrcOut, Error )
    ! Host-only per-process diagnostic source breakdown for optional SandBox
    ! diagnostics (CollectProcessSources = .TRUE.). Excluded from GPU device code.
    INTEGER,  INTENT(in)  :: nE_G, nSpecies
    LOGICAL,  INTENT(in)  :: Enabled_Arr(nCollisionProcesses)
    REAL(DP), INTENT(in)  :: W2_Arr(:), W3_Arr(:)
    REAL(DP), INTENT(in)  :: Dnu_0_Arr(:), OneMinusDnu_0_Arr(:), dDnu_Eq_Arr(:)
    REAL(DP), INTENT(in)  :: Inu_Arr(:,:), Dnu_Arr(:), OneMinusDnu_Arr(:)
    REAL(DP), INTENT(in)  :: Chi_Arr(:), Sigma_Arr(:)
    REAL(DP), INTENT(in)  :: ScatGain_Arr(:,:,:,:), ScatLoss_Arr(:,:,:,:)
    REAL(DP), INTENT(in)  :: PairGain_Arr(:,:,:,:), PairLoss_Arr(:,:,:,:)
    REAL(DP), INTENT(in)  :: FlavorGain_Arr(:,:,:,:), FlavorLoss_Arr(:,:,:,:)
    REAL(DP), INTENT(in)  :: SigmaByProc_Arr(:,:)
    REAL(DP), INTENT(out) :: SourceByProcess(nConservedBalances,nC), SpecSrcOut(:,:,:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Gain, Loss, CurrentValue, IntegratedValue, Damp_1, Damp_2
    REAL(DP) :: InvW_1, InvW_2, E_1, E_2, EnergyFactor, ChargeSign, ProcessAngularOpacity
    REAL(DP) :: Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2
    INTEGER  :: nES, nFamilies, iES, iE1, iE2, iS, iS1, iS2, iChiral
    INTEGER  :: iScattering, iPairChannel, iFlavor, iProcess, iDiag, iES_1, iES_2, iFamily
    LOGICAL  :: IsPair, InSterbenz_2, UseSterbenz

    SourceByProcess = Zero
    SpecSrcOut      = Zero
    Error           = 1
    IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nES       = nE_G * nSpecies
    nFamilies = nSpecies / 2
    IF ( SIZE( SpecSrcOut, 1 ) /= 4 .OR. SIZE( SpecSrcOut, 2 ) /= nES &
         .OR. SIZE( SpecSrcOut, 3 ) /= nC ) RETURN

    ! 1. EmAb / EC
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nE_G
        iES = ( iS - 1 ) * nE_G + iE1
        SpecSrcOut(1,iES,iC_EmAb)        = -Chi_Arr(iES) * dDnu_Eq_Arr(iES)
        IntegratedValue                  = -ChargeSign * W2_Arr(iES) * Chi_Arr(iES) * dDnu_Eq_Arr(iES)
        SourceByProcess(iFamily,iC_EmAb)      = SourceByProcess(iFamily,iC_EmAb) + IntegratedValue
        SourceByProcess(iCons_Energy,iC_EmAb) = SourceByProcess(iCons_Energy,iC_EmAb) + W3_Arr(iES) * SpecSrcOut(1,iES,iC_EmAb)
      END DO
    END DO

    ! 2. Within-species scattering
    DO iScattering = 1, nScatProcesses
      iProcess = ScatProcessID(iScattering)
      IF ( .NOT. Enabled_Arr(iProcess) ) CYCLE
      iDiag = CollisionProcessIndex(iProcess)
      DO iS = 1, nSpecies
        DO iE2 = 1, nE_G - 1
          iES_2           = ( iS - 1 ) * nE_G + iE2
          Dnu_2           = Dnu_Arr(iES_2)
          OneMinusDnu_2   = OneMinusDnu_Arr(iES_2)
          Dnu_0_2         = Dnu_0_Arr(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0_Arr(iES_2)
          dDnu_Eq_2       = dDnu_Eq_Arr(iES_2)
          InSterbenz_2    = InSterbenzInterval( Dnu_2, Dnu_0_2 )
          InvW_2          = One / W2_Arr(iES_2)
          E_2             = W3_Arr(iES_2) * InvW_2
          DO iE1 = iE2 + 1, nE_G
            iES_1 = ( iS - 1 ) * nE_G + iE1
            Gain  = ScatGain_Arr(iE1,iE2,iS,iScattering)
            Loss  = ScatLoss_Arr(iE1,iE2,iS,iScattering)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            Dnu_1         = Dnu_Arr(iES_1)
            OneMinusDnu_1 = OneMinusDnu_Arr(iES_1)
            InvW_1        = One / W2_Arr(iES_1)
            E_1           = W3_Arr(iES_1) * InvW_1
            UseSterbenz   = InSterbenz_2 .AND. InSterbenzInterval( Dnu_1, Dnu_0_Arr(iES_1) )
            CurrentValue  = ComputeReactionCurrent( .FALSE., UseSterbenz, Gain, Loss, Dnu_0_Arr(iES_1), Dnu_0_2, &
              OneMinusDnu_0_Arr(iES_1), OneMinusDnu_0_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
              dDnu_Eq_Arr(iES_1), dDnu_Eq_2 )
            Damp_1 = ( Gain * Dnu_2 + Loss * OneMinusDnu_2 ) * InvW_1
            Damp_2 = ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * InvW_2
            CALL RecordPairDiagnostics( .FALSE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, &
              InvW_1, InvW_2, E_1 - E_2, Damp_1, Damp_2, W3_Arr, Inu_Arr, SourceByProcess, SpecSrcOut )
          END DO
        END DO
      END DO
    END DO

    ! 3. Within-family pair
    DO iPairChannel = 1, nPairProcesses
      iProcess = PairProcessID(iPairChannel)
      IF ( .NOT. Enabled_Arr(iProcess) ) CYCLE
      iDiag = CollisionProcessIndex(iProcess)
      DO iFamily = 1, nFamilies
        iS1 = 2 * iFamily - 1
        iS2 = 2 * iFamily
        DO iE2 = 1, nE_G
          iES_2           = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2           = Dnu_Arr(iES_2)
          OneMinusDnu_2   = OneMinusDnu_Arr(iES_2)
          Dnu_0_2         = Dnu_0_Arr(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0_Arr(iES_2)
          dDnu_Eq_2       = dDnu_Eq_Arr(iES_2)
          InSterbenz_2    = InSterbenzInterval( Dnu_2, Dnu_0_2 )
          InvW_2          = One / W2_Arr(iES_2)
          E_2             = W3_Arr(iES_2) * InvW_2
          DO iE1 = 1, nE_G
            iES_1 = ( iS1 - 1 ) * nE_G + iE1
            Gain  = PairGain_Arr(iE1,iE2,iFamily,iPairChannel)
            Loss  = PairLoss_Arr(iE1,iE2,iFamily,iPairChannel)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            Dnu_1         = Dnu_Arr(iES_1)
            OneMinusDnu_1 = OneMinusDnu_Arr(iES_1)
            InvW_1        = One / W2_Arr(iES_1)
            E_1           = W3_Arr(iES_1) * InvW_1
            UseSterbenz   = InSterbenz_2 .AND. InSterbenzInterval( Dnu_1, Dnu_0_Arr(iES_1) )
            CurrentValue  = ComputeReactionCurrent( .TRUE., UseSterbenz, Gain, Loss, Dnu_0_Arr(iES_1), Dnu_0_2, &
              OneMinusDnu_0_Arr(iES_1), OneMinusDnu_0_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
              dDnu_Eq_Arr(iES_1), dDnu_Eq_2 )
            Damp_1 = ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * InvW_1
            Damp_2 = ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * InvW_2
            CALL RecordPairDiagnostics( .TRUE., .FALSE., iDiag, iES_1, iES_2, Zero, CurrentValue, &
              InvW_1, InvW_2, E_1 + E_2, Damp_1, Damp_2, W3_Arr, Inu_Arr, SourceByProcess, SpecSrcOut )
          END DO
        END DO
      END DO
    END DO

    ! 4. Cross-family flavor
    DO iFlavor = 1, nFlavProcesses
      iProcess = FlavorProcessID(iFlavor)
      IF ( .NOT. Enabled_Arr(iProcess) ) CYCLE
      iDiag  = CollisionProcessIndex(iProcess)
      IsPair = ( iFlavor == iFlav_IMD )
      DO iChiral = 1, 2
        iS1        = iChiral
        iS2        = MERGE( 5 - iChiral, iChiral + 2, IsPair )
        ChargeSign = REAL( 3 - 2 * iChiral, DP )
        DO iE2 = 1, nE_G
          iES_2           = ( iS2 - 1 ) * nE_G + iE2
          Dnu_2           = Dnu_Arr(iES_2)
          OneMinusDnu_2   = OneMinusDnu_Arr(iES_2)
          Dnu_0_2         = Dnu_0_Arr(iES_2)
          OneMinusDnu_0_2 = OneMinusDnu_0_Arr(iES_2)
          dDnu_Eq_2       = dDnu_Eq_Arr(iES_2)
          InSterbenz_2    = InSterbenzInterval( Dnu_2, Dnu_0_2 )
          InvW_2          = One / W2_Arr(iES_2)
          E_2             = W3_Arr(iES_2) * InvW_2
          DO iE1 = 1, nE_G
            iES_1 = ( iS1 - 1 ) * nE_G + iE1
            Gain  = FlavorGain_Arr(iE1,iE2,iChiral,iFlavor)
            Loss  = FlavorLoss_Arr(iE1,iE2,iChiral,iFlavor)
            IF ( Gain < Zero .OR. Loss < Zero ) RETURN
            Dnu_1         = Dnu_Arr(iES_1)
            OneMinusDnu_1 = OneMinusDnu_Arr(iES_1)
            InvW_1        = One / W2_Arr(iES_1)
            E_1           = W3_Arr(iES_1) * InvW_1
            UseSterbenz   = InSterbenz_2 .AND. InSterbenzInterval( Dnu_1, Dnu_0_Arr(iES_1) )
            CurrentValue  = ComputeReactionCurrent( IsPair, UseSterbenz, Gain, Loss, Dnu_0_Arr(iES_1), Dnu_0_2, &
              OneMinusDnu_0_Arr(iES_1), OneMinusDnu_0_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
              dDnu_Eq_Arr(iES_1), dDnu_Eq_2 )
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
              InvW_1, InvW_2, EnergyFactor, Damp_1, Damp_2, W3_Arr, Inu_Arr, SourceByProcess, SpecSrcOut )
          END DO
        END DO
      END DO
    END DO

    ! 5. Flux damping by process
    DO iES = 1, nES
      DO iDiag = 1, nC
        ProcessAngularOpacity = SigmaByProc_Arr(iES,iDiag)
        IF ( iDiag == iC_EmAb ) ProcessAngularOpacity = ProcessAngularOpacity + Chi_Arr(iES)
        SourceByProcess(iCons_Momentum1:iCons_Momentum3,iDiag) = &
          SourceByProcess(iCons_Momentum1:iCons_Momentum3,iDiag) &
          - W3_Arr(iES) * ProcessAngularOpacity * Inu_Arr(:,iES)
        SpecSrcOut(2:4,iES,iDiag) = &
          SpecSrcOut(2:4,iES,iDiag) - ProcessAngularOpacity * Inu_Arr(:,iES)
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeCollisionSources_ProcessDiag


  PURE SUBROUTINE RecordPairDiagnostics &
    ( IsPair, IsFlavor, iDiag, iES_1, iES_2, ChargeSign, CurrentValue, InvW_1, InvW_2, &
      EnergyFactor, Damp_1, Damp_2, W3_Arr, Inu_Arr, SourceByProcess, SpecSrcOut )
    ! Host-only per-process diagnostic accumulator shared by ComputeCollisionSources_ProcessDiag.
    LOGICAL,  INTENT(in)    :: IsPair, IsFlavor
    INTEGER,  INTENT(in)    :: iDiag, iES_1, iES_2
    REAL(DP), INTENT(in)    :: ChargeSign, CurrentValue, InvW_1, InvW_2, EnergyFactor, Damp_1, Damp_2
    REAL(DP), INTENT(in)    :: W3_Arr(:), Inu_Arr(:,:)
    REAL(DP), INTENT(inout) :: SourceByProcess(nConservedBalances,nC), SpecSrcOut(:,:,:)

    SpecSrcOut(1,iES_1,iDiag)   = SpecSrcOut(1,iES_1,iDiag) + CurrentValue * InvW_1
    SpecSrcOut(1,iES_2,iDiag)   = SpecSrcOut(1,iES_2,iDiag) + MERGE( CurrentValue, -CurrentValue, IsPair ) * InvW_2
    SpecSrcOut(2:4,iES_1,iDiag) = SpecSrcOut(2:4,iES_1,iDiag) - Damp_1 * Inu_Arr(:,iES_1)
    SpecSrcOut(2:4,iES_2,iDiag) = SpecSrcOut(2:4,iES_2,iDiag) - Damp_2 * Inu_Arr(:,iES_2)
    SourceByProcess(iCons_Energy,iDiag) = SourceByProcess(iCons_Energy,iDiag) + EnergyFactor * CurrentValue
    SourceByProcess(iCons_Momentum1:iCons_Momentum3,iDiag) = &
      SourceByProcess(iCons_Momentum1:iCons_Momentum3,iDiag) &
      - W3_Arr(iES_1) * Damp_1 * Inu_Arr(:,iES_1) - W3_Arr(iES_2) * Damp_2 * Inu_Arr(:,iES_2)
    IF ( IsFlavor ) THEN
      SourceByProcess(iCons_LeptonE,iDiag)  = SourceByProcess(iCons_LeptonE,iDiag)  + ChargeSign * CurrentValue
      SourceByProcess(iCons_LeptonMu,iDiag) = SourceByProcess(iCons_LeptonMu,iDiag) - ChargeSign * CurrentValue
    END IF
  END SUBROUTINE RecordPairDiagnostics

END MODULE TwoMoment_BalancedCollisionModule_OrderV
