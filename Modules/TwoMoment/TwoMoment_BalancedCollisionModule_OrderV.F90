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
  USE ArrayUtilitiesModule, ONLY: &
    IsFiniteDP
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
            iReason_InitialResidual, iReason_InitialAccept, iReason_MapFailed, &
            iReason_RestrictFailed, iReason_AndersonFailed, iReason_BudgetExhausted, &
            iReason_FinalDiagFailed, iReason_PrimitiveRecovery, iReason_ConservationFailed, &
            iReason_SourceFailed, iReason_ZeroAdvance, iReason_LeptonInvert, &
            iReason_FlavorInvert, iReason_NumberMomentCorrection, &
            iReason_WorkspaceNotReady, iReason_InteractionsDisabled, iReason_Accepted
  PUBLIC :: FlavorProcessIDOf, DescribeBalancedStatus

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
    INTEGER  :: nChunkMuonEmAb, nChunkFlavor, nSingleEmAb, nPass1, nPass2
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
    nChunkPt = ComputeDistChunkSize( nRangePoints )
    nTeamsPt = ComputeDistTeamCount( nRangePoints, nChunkPt )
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
        dMatter(iRow,iX)     = Zero
      END DO
      DO iRow = 1, 7
        dLim_Moments(iRow,iX)     = Zero
        dLim_Cap(iRow,iX)         = Zero
        H_Res(iRow,iX)            = Zero
        H_Scale(iRow,iX)          = Zero
        ConservationTest(iRow,iX) = 0
        G_Res(iRow,iX)            = Zero
        G_Scale(iRow,iX)          = Zero
        SourceTest(iRow,iX)       = 0
        ConservedSrc(iRow,iX)     = Zero
        SourceInv(iRow,iX)        = Zero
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
            SourceByProc(iRow,iProc,iX) = Zero
          END DO
        END DO
      END IF

      IF ( .NOT. SolverInitialized .OR. iX < 1 .OR. iX > nX_P_Mod ) THEN
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( nE_G_Mod /= nE_G .OR. nSpecies_Mod /= nSpecies .OR. nES_Mod /= nES ) THEN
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
            SpecSrcByProc(1,iES,iProc,iX) = Zero
            SpecSrcByProc(2,iES,iProc,iX) = Zero
            SpecSrcByProc(3,iES,iProc,iX) = Zero
            SpecSrcByProc(4,iES,iProc,iX) = Zero
          END DO
        END DO
      END IF

      nHistPt(iX)         = 0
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
      PreserveIMDProd(iX) = .FALSE.
      HasCombined(iX)     = .FALSE.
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
      MuonDestr(1,iX)     = Zero
      MuonDestr(2,iX)     = Zero

      IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
        DO iES = 1, nES
          Dnu(iES,iX)       = DI_Est(1,iES,iX)
          Inu(1,iES,iX)     = DI_Est(2,iES,iX)
          Inu(2,iES,iX)     = DI_Est(3,iES,iX)
          Inu(3,iES,iX)     = DI_Est(4,iES,iX)
          dDnu_Eq(iES,iX)   = Zero
          EqIsZero(iES,iX)  = .FALSE.
          dNF(1,iES,iX)     = Zero; dNF(2,iES,iX)     = Zero; dNF(3,iES,iX)     = Zero; dNF(4,iES,iX)     = Zero
          dNF_Lim(1,iES,iX) = Zero; dNF_Lim(2,iES,iX) = Zero; dNF_Lim(3,iES,iX) = Zero; dNF_Lim(4,iES,iX) = Zero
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
      IF ( HasSingleEmAb )        PackedInit2 = PackedInit2 + 1_INT64
      IF ( nGroupPasses(iX) >= 1 ) PackedInit2 = PackedInit2 + ISHFT( 1_INT64, 20 )
      IF ( nGroupPasses(iX) >= 2 ) PackedInit2 = PackedInit2 + ISHFT( 1_INT64, 40 )
    END DO

    nActiveInit    = INT( IAND( PackedInit1, 1048575_INT64 ) )
    nChunkMuonEmAb = INT( IAND( ISHFT( PackedInit1, -20 ), 1048575_INT64 ) )
    nChunkFlavor   = INT( ISHFT( PackedInit1, -40 ) )
    nSingleEmAb    = INT( IAND( PackedInit2, 1048575_INT64 ) )
    nPass1         = INT( IAND( ISHFT( PackedInit2, -20 ), 1048575_INT64 ) )
    nPass2         = INT( ISHFT( PackedInit2, -40 ) )

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    ChunkHasMuonEmAb    = ( nChunkMuonEmAb > 0 )
    ChunkHasFlavor      = ( nChunkFlavor   > 0 )
    ChunkHasSingleEmAb  = ( nSingleEmAb    > 0 )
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
      EqIsZero(iES,iX)  = .FALSE.
      dNF_Cap(1,iES,iX) = Zero; dNF_Cap(2,iES,iX) = Zero; dNF_Cap(3,iES,iX) = Zero; dNF_Cap(4,iES,iX) = Zero
      CALL InitializeIncomingRadiation_Scalar &
        ( NF_RawIn(1,iES,iX), NF_RawIn(2,iES,iX), NF_RawIn(3,iES,iX), NF_RawIn(4,iES,iX), &
          DI_Est(1,iES,iX), DI_Est(2,iES,iX), DI_Est(3,iES,iX), DI_Est(4,iES,iX), &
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
      dNF_Lim(1,iES,iX)     = dLim1;    dNF_Lim(2,iES,iX)     = dLim2
      dNF_Lim(3,iES,iX)     = dLim3;    dNF_Lim(4,iES,iX)     = dLim4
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
            LimF1 = LimF1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
          ELSE IF ( iFamily == 2 ) THEN
            LimF2 = LimF2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
          ELSE
            LimF3 = LimF3 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Lim(1,iES,iX)
          END IF
          LimM4     = LimM4     + W3_Node(iES,iX) * Source(1,iES,iX)
          LimM5     = LimM5     + W3_Node(iES,iX) * Source(2,iES,iX)
          LimM6     = LimM6     + W3_Node(iES,iX) * Source(3,iES,iX)
          LimM7     = LimM7     + W3_Node(iES,iX) * Source(4,iES,iX)
          EnergyDef = EnergyDef + W3_Node(iES,iX) * InitC2P_Res(1,iES,iX)
        END DO
      END DO
      dLim_Moments(1,iX) = dLim_Moments(1,iX) + LimF1
      dLim_Moments(2,iX) = dLim_Moments(2,iX) + LimF2
      dLim_Moments(3,iX) = dLim_Moments(3,iX) + LimF3
      dLim_Moments(4,iX) = dLim_Moments(4,iX) + LimM4
      dLim_Moments(5,iX) = dLim_Moments(5,iX) + LimM5
      dLim_Moments(6,iX) = dLim_Moments(6,iX) + LimM6
      dLim_Moments(7,iX) = dLim_Moments(7,iX) + LimM7

      dMatter(3,iX) = -EnergyDef
      E(iX)         = E_old(iX) - dMatter(3,iX)
    END DO
  END SUBROUTINE InitializeBalancedPoints_Range


  ! ===========================================================================
  ! Stage 1: Cold primitive/EOS recovery + chemical potentials & Dnu_0
  ! ===========================================================================

  SUBROUTINE RecoverStateAndEquilibrium_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval, SkipColdRecovery_Option )
    ! Recover primitive state and EOS T(E) on the cold path (if needed), then
    ! evaluate chemical potentials and discrete Fermi-Dirac equilibrium Dnu_0_Node.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    INTEGER,  INTENT(out) :: nNeedEval
    LOGICAL,  INTENT(in), OPTIONAL :: SkipColdRecovery_Option

    INTEGER        :: iX, RecIters, Error, nRangePoints, nNeedRec, nNeedTemp
    INTEGER(INT64) :: PackedCounts
    LOGICAL        :: SkipColdRecovery
    REAL(DP)       :: TempGuess
#if defined(THORNADO_OMP_OL)
    INTEGER        :: nChunkPt, nTeamsPt
#endif

    nNeedEval        = 0
    SkipColdRecovery = .FALSE.
    IF ( PRESENT( SkipColdRecovery_Option ) ) SkipColdRecovery = SkipColdRecovery_Option

    IF ( .NOT. SkipColdRecovery ) THEN
      PackedCounts = 0_INT64
      nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
#if defined(THORNADO_OMP_OL)
      nChunkPt = ComputeDistChunkSize( nRangePoints )
      nTeamsPt = ComputeDistTeamCount( nRangePoints, nChunkPt )
#endif

      ! --- Kernel 1R-a: Identify cold-path primitive-recovery and EOS T(E) points ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: PackedCounts )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: PackedCounts )
#endif
      DO iX = iX_Start, iX_End
        IF ( PointStatus(iX) /= 1 ) THEN
          NeedPrimitiveRecovery(iX) = 0
        ELSE IF ( ( .NOT. InitEval(iX) ) .AND. ( .NOT. HasGuessT(iX) ) ) THEN
          NeedPrimitiveRecovery(iX) = 1
          PackedCounts              = PackedCounts + 1_INT64 + ISHFT( 1_INT64, 30 )
        ELSE IF ( InitEval(iX) .AND. E(iX) /= E_old(iX) ) THEN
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
        !$OMP PRIVATE( RecIters, Error ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
        !$OMP               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( RecIters, Error ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, &
        !$ACC               Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations )
#endif
        DO iX = iX_Start, iX_End
          IF ( NeedPrimitiveRecovery(iX) /= 1 ) CYCLE
          CALL RecoverPrimitiveState &
            ( iX, nE_G, nSpecies, Cap, D_old(iX), Ye_old(iX), Ym_old(iX), &
              E_old(iX), V_old(:,iX), &
              Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
              Ye(iX), Ym(iX), V(:,iX), &
              E(iX), dMatter(:,iX), dLim_Cap(:,iX), RecIters, Error )
          IF ( Error /= 0 ) THEN
            StatusCode(iX)  = Error
            StageCode(iX)   = iStage_BalancedStage
            ReasonCode(iX)  = iReason_PrimitiveRecovery
            PointStatus(iX) = -1
          END IF
        END DO
      END IF

      ! --- Kernel 1R-b2: Cold-path EOS T(E) inversion ---
      IF ( nNeedTemp > 0 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
        !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( TempGuess, Error ) FIRSTPRIVATE( iX_Start, iX_End )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( TempGuess, Error ) FIRSTPRIVATE( iX_Start, iX_End )
#endif
        DO iX = iX_Start, iX_End
          IF ( PointStatus(iX) /= 1 .OR. NeedPrimitiveRecovery(iX) == 0 ) CYCLE
          TempGuess = T(iX)
          CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
            ( D_old(iX), E(iX), Ye(iX), Ym(iX), T(iX), TempGuess, Error )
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
      ( iX_Start, iX_End, Cap, MaxCoefficientEvaluations, nNeedEval )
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

    INTEGER, PARAMETER :: nPartialComponents = 41

    INTEGER  :: iX, iES, iS, iE, iFamily, iChiral, iS1, iS2, iOff, iOffOther, iE1, iE2, iES_1, iES_2
    INTEGER  :: iComponent, iField, iRow, nES, nFamilies, iMuonPoint, iFirst, iLast
    INTEGER  :: Error, ErrReduce, nAcceptBad
    INTEGER  :: nRangePoints, nPointNodes, iPointNode, nPointComps, iPointComp
    INTEGER  :: nPointFlavNodes, iPointFlavNode
    INTEGER        :: nPointSpecies, iPointSpecies, nNeedC2P, nBadNorm
    INTEGER(INT64) :: PackedActiveC2P
    LOGICAL  :: ResidualAccepted, C2PPass, AnyEnabled, BadNode
    LOGICAL  :: GroupFamilyValues, InSterbenz_My, UseSterbenz, FactorProd
    REAL(DP) :: ChargeSign, ChSign, InvW_My, E_My, Dnu_My, OneMinusDnu_My
    REAL(DP) :: Dnu_0_My, OneMinusDnu_0_My, dDnu_Eq_My, Chi_My
    REAL(DP) :: SrcNum_Loc, Prod_Loc, Relax_Loc, AngDamp_Loc, AccSrc, AccDamp, AccProd
    REAL(DP) :: FamSrc1, FamSrc2, FamSrc3, FamCorr1, FamCorr2, FamCorr3
    REAL(DP) :: FamInv1, FamInv2, FamInv3, Dnu0C1, Dnu0C2, Dnu0C3, CoeffC1, CoeffC2, CoeffC3
    REAL(DP) :: NatE_Loc, InvE_Loc, MuonDest1_Loc, MuonDest2_Loc
    REAL(DP) :: Gain, Loss, CurrentValue, IntegratedValue, Prod_1, Prod_2, Damp_1, Damp_2
    REAL(DP) :: AccLFE, AccLFC, dS_e, ProdCoeff, AbsCurr
    REAL(DP) :: B1, B2, B3, dB1, dB2, dB3, BetaDotdI, Kappa1, Kappa2, Kappa3
    REAL(DP) :: dExch1, dExch2, dExch3, dExch4, dFrame1, dFrame2, dFrame3, dFrame4
    REAL(DP) :: NumFrameInv, EnergyInv, MomInv1, MomInv2, MomInv3
    REAL(DP) :: FrameInv1, FrameInv2, FrameInv3, FrameInv4
    REAL(DP) :: dN_Loc, CompSum, Y_Cur_Row, Y_Old_Row, InitNormLoc
    REAL(DP) :: MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4
    REAL(DP) :: SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, SqrtW, DnuNorm, MomentumScale
    REAL(DP) :: Beta1, Beta2, Beta3, MoveE, MoveP1, MoveP2, MoveP3
    REAL(DP) :: dNF_Fwd1, dNF_Fwd2, dNF_Fwd3, dNF_Fwd4
    REAL(DP) :: MaxDiff1, MaxDiff2, MaxDiff3, MaxDiff4, SumSq1, SumSq2, SumSq3, SumSq4
    REAL(DP) :: ScaleRatio, NormVal, Term
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkPt, nTeamsPt, nChunkSp, nTeamsSp
#endif

    nStillActive  = 0
    nNeedC2P      = 0
    nES           = nE_G * nSpecies
    nRangePoints    = MAX( 0, iX_End - iX_Start + 1 )
    nPointNodes     = nRangePoints * nES
    nPointFlavNodes = nRangePoints * MIN( 4, nSpecies ) * nE_G
    nPointComps     = nRangePoints * nPartialComponents
    nPointSpecies = nRangePoints * nSpecies
#if defined(THORNADO_OMP_OL)
    nChunkPt = ComputeDistChunkSize( nRangePoints )
    nTeamsPt = ComputeDistTeamCount( nRangePoints, nChunkPt )
    nChunkSp = ComputeDistChunkSize( nPointSpecies )
    nTeamsSp = ComputeDistTeamCount( nPointSpecies, nChunkSp )
#endif

    ! --- Kernel 2A: Prepare per-node Dnu, Inu, dDnu_Eq, InvW2, NodeEnergy, InSterbenz ---
    ! Must finish before Kernel 2B reads partner-bin (iES_2 /= iES) values.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, AnyEnabled, BadNode, iComponent ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, AnyEnabled, BadNode, iComponent ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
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
        NodeWeight(iES,iX) = One / W2_Node(iES,iX)
        NodeDir(iES,iX)    = W3_Node(iES,iX) * NodeWeight(iES,iX)
      ELSE
        NodeWeight(iES,iX) = Zero
        NodeDir(iES,iX)    = Zero
      END IF
      InSterbenz(iES,iX) = InSterbenzInterval( Dnu(iES,iX), Dnu_0_Node(iES,iX) )

      AnyEnabled = .FALSE.
      DO iComponent = 1, nCollisionProcesses
        IF ( Enabled(iComponent,iX) ) AnyEnabled = .TRUE.
      END DO
      BadNode = ( .NOT. RatesReady(iX) ) .OR. ( .NOT. ValuesReady(iX) ) .OR. ( .NOT. Dnu_0_Ready(iX) ) &
                .OR. ( AnyEnabled .AND. .NOT. HasCombined(iX) ) &
                .OR. ( W2_Node(iES,iX) <= Zero ) .OR. ( W3_Node(iES,iX) <= Zero ) &
                .OR. ( Dnu_0_Node(iES,iX) < Zero ) .OR. ( Dnu_0_Node(iES,iX) > One ) &
                .OR. ( OneMinusDnu_0(iES,iX) < Zero ) .OR. ( OneMinusDnu_0(iES,iX) > One ) &
                .OR. ( Dnu(iES,iX) < Zero ) .OR. ( Dnu(iES,iX) > One ) &
                .OR. ( OneMinusDnu(iES,iX) < Zero ) .OR. ( OneMinusDnu(iES,iX) > One ) &
                .OR. ( Chi(iES,iX) < Zero ) .OR. ( Sigma(iES,iX) < Zero )
      IF ( BadNode ) THEN
        NodeError(iES,iX) = 1
      ELSE
        NodeError(iES,iX) = 0
      END IF
    END DO

    ! --- Kernel 2B-1: Per-(iX,iES) EmAb, scattering, and pair collision sources ---
    ! Isolated from cross-family muon flavor processes (Kernel 2B-2) and residual/
    ! frame assembly (Kernel 2B-3) to keep VGPR pressure low and zero spilling.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, iS, iE, iFamily, iChiral, iS1, iS2, iOff, iOffOther, &
    !$OMP          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
    !$OMP          GroupFamilyValues, InSterbenz_My, UseSterbenz, &
    !$OMP          ChargeSign, InvW_My, E_My, Dnu_My, OneMinusDnu_My, &
    !$OMP          Dnu_0_My, OneMinusDnu_0_My, dDnu_Eq_My, Chi_My, &
    !$OMP          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
    !$OMP          FamSrc1, FamSrc2, FamSrc3, FamCorr1, FamCorr2, FamCorr3, &
    !$OMP          FamInv1, FamInv2, FamInv3, Dnu0C1, Dnu0C2, Dnu0C3, CoeffC1, CoeffC2, CoeffC3, &
    !$OMP          NatE_Loc, InvE_Loc, MuonDest1_Loc, MuonDest2_Loc, &
    !$OMP          Gain, Loss, CurrentValue, IntegratedValue, Prod_1, Prod_2, Damp_1, Damp_2 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, iS, iE, iFamily, iChiral, iS1, iS2, iOff, iOffOther, &
    !$ACC          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
    !$ACC          GroupFamilyValues, InSterbenz_My, UseSterbenz, &
    !$ACC          ChargeSign, InvW_My, E_My, Dnu_My, OneMinusDnu_My, &
    !$ACC          Dnu_0_My, OneMinusDnu_0_My, dDnu_Eq_My, Chi_My, &
    !$ACC          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
    !$ACC          FamSrc1, FamSrc2, FamSrc3, FamCorr1, FamCorr2, FamCorr3, &
    !$ACC          FamInv1, FamInv2, FamInv3, Dnu0C1, Dnu0C2, Dnu0C3, CoeffC1, CoeffC2, CoeffC3, &
    !$ACC          NatE_Loc, InvE_Loc, MuonDest1_Loc, MuonDest2_Loc, &
    !$ACC          Gain, Loss, CurrentValue, IntegratedValue, Prod_1, Prod_2, Damp_1, Damp_2 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE

      iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
      Error            = 0
      Dnu0C1 = Zero;  Dnu0C2 = Zero;  Dnu0C3 = Zero
      CoeffC1 = Zero; CoeffC2 = Zero; CoeffC3 = Zero
      FamSrc1 = Zero; FamSrc2 = Zero; FamSrc3 = Zero
      FamCorr1 = Zero; FamCorr2 = Zero; FamCorr3 = Zero
      FamInv1 = Zero; FamInv2 = Zero; FamInv3 = Zero
      NatE_Loc      = Zero
      InvE_Loc      = Zero
      MuonDest1_Loc = Zero
      MuonDest2_Loc = Zero

      iS                = ( iES - 1 ) / nE_G + 1
      iE                = iES - ( iS - 1 ) * nE_G
      iFamily           = ( iS + 1 ) / 2
      ChargeSign        = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      InvW_My           = NodeWeight(iES,iX)
      E_My              = NodeDir(iES,iX)
      Dnu_My            = Dnu(iES,iX)
      OneMinusDnu_My    = OneMinusDnu(iES,iX)
      Dnu_0_My          = Dnu_0_Node(iES,iX)
      OneMinusDnu_0_My  = OneMinusDnu_0(iES,iX)
      dDnu_Eq_My        = dDnu_Eq(iES,iX)
      InSterbenz_My     = InSterbenz(iES,iX)
      Chi_My            = Chi(iES,iX)
      GroupFamilyValues = Enabled(iProc_IMD,iX)

      ! 1. EmAb / EC
      Prod_Loc   = Chi_My * Dnu_0_My
      Relax_Loc  = Chi_My
      SrcNum_Loc = -Chi_My * dDnu_Eq_My
      IF ( ActiveMatter(2,iX) .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
        MuonDest1_Loc = W2_Node(iES,iX) * Prod_Loc * OneMinusDnu_My
      END IF
      IntegratedValue = -ChargeSign * W2_Node(iES,iX) * Chi_My * dDnu_Eq_My
      IF ( GroupFamilyValues ) THEN
        IF ( InSterbenz_My ) THEN
          IF ( iFamily == 1 ) THEN
            CALL AccumulateFamilySource( ( -ChargeSign * W2_Node(iES,iX) * Chi_My ) * dDnu_Eq_My, FamSrc1, FamCorr1 )
          ELSE IF ( iFamily == 2 ) THEN
            CALL AccumulateFamilySource( ( -ChargeSign * W2_Node(iES,iX) * Chi_My ) * dDnu_Eq_My, FamSrc2, FamCorr2 )
          ELSE
            CALL AccumulateFamilySource( ( -ChargeSign * W2_Node(iES,iX) * Chi_My ) * dDnu_Eq_My, FamSrc3, FamCorr3 )
          END IF
        ELSE
          IF ( iFamily == 1 ) THEN
            CALL AccumulateFamilySource( ChargeSign * W2_Node(iES,iX) * Chi_My, Dnu0C1, CoeffC1 )
            CALL AccumulateFamilySource( ( -ChargeSign * W2_Node(iES,iX) * Chi_My ) * Dnu_My, FamSrc1, FamCorr1 )
          ELSE IF ( iFamily == 2 ) THEN
            CALL AccumulateFamilySource( ChargeSign * W2_Node(iES,iX) * Chi_My, Dnu0C2, CoeffC2 )
            CALL AccumulateFamilySource( ( -ChargeSign * W2_Node(iES,iX) * Chi_My ) * Dnu_My, FamSrc2, FamCorr2 )
          ELSE
            CALL AccumulateFamilySource( ChargeSign * W2_Node(iES,iX) * Chi_My, Dnu0C3, CoeffC3 )
            CALL AccumulateFamilySource( ( -ChargeSign * W2_Node(iES,iX) * Chi_My ) * Dnu_My, FamSrc3, FamCorr3 )
          END IF
        END IF
      ELSE
        IF ( iFamily == 1 ) THEN
          FamSrc1 = IntegratedValue
        ELSE IF ( iFamily == 2 ) THEN
          FamSrc2 = IntegratedValue
        ELSE
          FamSrc3 = IntegratedValue
        END IF
      END IF
      IF ( iFamily == 1 ) THEN
        FamInv1 = ABS( IntegratedValue )
      ELSE IF ( iFamily == 2 ) THEN
        FamInv2 = ABS( IntegratedValue )
      ELSE
        FamInv3 = ABS( IntegratedValue )
      END IF
      NatE_Loc = W3_Node(iES,iX) * SrcNum_Loc
      InvE_Loc = W3_Node(iES,iX) * Chi_My * ABS( dDnu_Eq_My )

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
          UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2,iX)
          CurrentValue = ComputeReactionCurrent &
            ( .FALSE., UseSterbenz, Gain, Loss, &
              Dnu_0_My, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_My, OneMinusDnu_0(iES_2,iX), &
              Dnu_My, Dnu(iES_2,iX), OneMinusDnu_My, OneMinusDnu(iES_2,iX), &
              dDnu_Eq_My, dDnu_Eq(iES_2,iX) )
          SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
          Prod_1     = Gain * Dnu(iES_2,iX)
          Damp_1     = Prod_1 + Loss * OneMinusDnu(iES_2,iX)
          Relax_Loc  = Relax_Loc + Damp_1 * InvW_My
          Prod_Loc   = Prod_Loc  + Prod_1 * InvW_My
          NatE_Loc   = NatE_Loc  + ( E_My - NodeDir(iES_2,iX) ) * CurrentValue
          InvE_Loc   = InvE_Loc  + ( E_My + NodeDir(iES_2,iX) ) * ABS( CurrentValue )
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
            UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_My
            CurrentValue = ComputeReactionCurrent &
              ( .FALSE., UseSterbenz, Gain, Loss, &
                Dnu_0_Node(iES_1,iX), Dnu_0_My, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_My, &
                Dnu(iES_1,iX), Dnu_My, OneMinusDnu(iES_1,iX), OneMinusDnu_My, &
                dDnu_Eq(iES_1,iX), dDnu_Eq_My )
            AccSrc  = AccSrc  - CurrentValue
            Prod_2  = Loss * Dnu(iES_1,iX)
            Damp_2  = Gain * OneMinusDnu(iES_1,iX) + Prod_2
            AccDamp = AccDamp + Damp_2
            AccProd = AccProd + Prod_2
          END DO
          SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
          Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
          Prod_Loc   = Prod_Loc   + AccProd * InvW_My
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
            UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2,iX)
            CurrentValue = ComputeReactionCurrent &
              ( .TRUE., UseSterbenz, Gain, Loss, &
                Dnu_0_My, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_My, OneMinusDnu_0(iES_2,iX), &
                Dnu_My, Dnu(iES_2,iX), OneMinusDnu_My, OneMinusDnu(iES_2,iX), &
                dDnu_Eq_My, dDnu_Eq(iES_2,iX) )
            SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
            Prod_1     = Gain * OneMinusDnu(iES_2,iX)
            Damp_1     = Prod_1 + Loss * Dnu(iES_2,iX)
            Relax_Loc  = Relax_Loc + Damp_1 * InvW_My
            Prod_Loc   = Prod_Loc  + Prod_1 * InvW_My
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
            UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_My
            CurrentValue = ComputeReactionCurrent &
              ( .TRUE., UseSterbenz, Gain, Loss, &
                Dnu_0_Node(iES_1,iX), Dnu_0_My, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_My, &
                Dnu(iES_1,iX), Dnu_My, OneMinusDnu(iES_1,iX), OneMinusDnu_My, &
                dDnu_Eq(iES_1,iX), dDnu_Eq_My )
            AccSrc   = AccSrc  + CurrentValue
            Prod_2   = Gain * OneMinusDnu(iES_1,iX)
            Damp_2   = Prod_2 + Loss * Dnu(iES_1,iX)
            AccDamp  = AccDamp + Damp_2
            AccProd  = AccProd + Prod_2
            NatE_Loc = NatE_Loc + ( NodeDir(iES_1,iX) + E_My ) * CurrentValue
            InvE_Loc = InvE_Loc + ( NodeDir(iES_1,iX) + E_My ) * ABS( CurrentValue )
          END DO
          SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
          Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
          Prod_Loc   = Prod_Loc   + AccProd * InvW_My
        END IF
      END IF

      IF ( Error /= 0 ) THEN
        NodeError(iES,iX) = Error
        CYCLE
      END IF

      Source(1,iES,iX) = SrcNum_Loc
      Prod(iES,iX)     = Prod_Loc
      Relax(iES,iX)    = Relax_Loc
      IF ( GroupFamilyValues ) THEN
        Dnu_0_Coeff(1,iES,iMuonPoint) = Dnu0C1
        Dnu_0_Coeff(2,iES,iMuonPoint) = Dnu0C2
        Dnu_0_Coeff(3,iES,iMuonPoint) = Dnu0C3
        CoeffCorr(1,iES,iMuonPoint)   = CoeffC1
        CoeffCorr(2,iES,iMuonPoint)   = CoeffC2
        CoeffCorr(3,iES,iMuonPoint)   = CoeffC3
      END IF
      NodePartial(iES,1,iX)  = FamSrc1
      NodePartial(iES,2,iX)  = FamSrc2
      NodePartial(iES,3,iX)  = FamSrc3
      NodePartial(iES,4,iX)  = FamInv1
      NodePartial(iES,5,iX)  = FamInv2
      NodePartial(iES,6,iX)  = FamInv3
      NodePartial(iES,7,iX)  = NatE_Loc
      NodePartial(iES,8,iX)  = InvE_Loc
      NodePartial(iES,9,iX)  = MuonDest1_Loc
      NodePartial(iES,10,iX) = MuonDest2_Loc
      NodePartial(iES,11,iX) = FamCorr1
      NodePartial(iES,12,iX) = FamCorr2
      NodePartial(iES,13,iX) = FamCorr3
    END DO

    ! --- Kernel 2B-2 (optional): Cross-family electron-muon flavor processes (LFE, LFC, IMD) ---
    IF ( nSpecies >= 4 .AND. ChunkHasFlavor ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iX, iES, iS, iE, iChiral, iS1, iS2, iOffOther, &
      !$OMP          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
      !$OMP          GroupFamilyValues, InSterbenz_My, UseSterbenz, FactorProd, &
      !$OMP          ChSign, InvW_My, E_My, Dnu_My, OneMinusDnu_My, &
      !$OMP          Dnu_0_My, OneMinusDnu_0_My, dDnu_Eq_My, &
      !$OMP          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
      !$OMP          FamSrc1, FamSrc2, FamCorr1, FamCorr2, FamInv1, FamInv2, &
      !$OMP          Dnu0C1, Dnu0C2, CoeffC1, CoeffC2, NatE_Loc, InvE_Loc, MuonDest2_Loc, &
      !$OMP          Gain, Loss, CurrentValue, Prod_1, Prod_2, Damp_1, Damp_2, &
      !$OMP          AccLFE, AccLFC, dS_e, ProdCoeff, AbsCurr ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointFlavNodes, nE_G )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iES, iS, iE, iChiral, iS1, iS2, iOffOther, &
      !$ACC          iE1, iE2, iES_1, iES_2, iMuonPoint, Error, &
      !$ACC          GroupFamilyValues, InSterbenz_My, UseSterbenz, FactorProd, &
      !$ACC          ChSign, InvW_My, E_My, Dnu_My, OneMinusDnu_My, &
      !$ACC          Dnu_0_My, OneMinusDnu_0_My, dDnu_Eq_My, &
      !$ACC          SrcNum_Loc, Prod_Loc, Relax_Loc, AccSrc, AccDamp, AccProd, &
      !$ACC          FamSrc1, FamSrc2, FamCorr1, FamCorr2, FamInv1, FamInv2, &
      !$ACC          Dnu0C1, Dnu0C2, CoeffC1, CoeffC2, NatE_Loc, InvE_Loc, MuonDest2_Loc, &
      !$ACC          Gain, Loss, CurrentValue, Prod_1, Prod_2, Damp_1, Damp_2, &
      !$ACC          AccLFE, AccLFC, dS_e, ProdCoeff, AbsCurr ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointFlavNodes, nE_G )
#endif
      DO iPointFlavNode = 1, nPointFlavNodes
        iX  = iX_Start + ( iPointFlavNode - 1 ) / ( 4 * nE_G )
        iES = iPointFlavNode - ( iX - iX_Start ) * ( 4 * nE_G )
        IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE
        IF ( .NOT. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) &
                     .OR. Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) ) ) CYCLE

        iMuonPoint        = MERGE( iX, 1, nMuonPts > 1 )
        iS                = ( iES - 1 ) / nE_G + 1
        iE                = iES - ( iS - 1 ) * nE_G
        InvW_My           = NodeWeight(iES,iX)
        E_My              = NodeDir(iES,iX)
        Dnu_My            = Dnu(iES,iX)
        OneMinusDnu_My    = OneMinusDnu(iES,iX)
        Dnu_0_My          = Dnu_0_Node(iES,iX)
        OneMinusDnu_0_My  = OneMinusDnu_0(iES,iX)
        dDnu_Eq_My        = dDnu_Eq(iES,iX)
        InSterbenz_My     = InSterbenz(iES,iX)
        GroupFamilyValues = Enabled(iProc_IMD,iX)
        Error             = 0

        SrcNum_Loc    = Source(1,iES,iX)
        Prod_Loc      = Prod(iES,iX)
        Relax_Loc     = Relax(iES,iX)
        FamSrc1       = NodePartial(iES,1,iX)
        FamSrc2       = NodePartial(iES,2,iX)
        FamInv1       = NodePartial(iES,4,iX)
        FamInv2       = NodePartial(iES,5,iX)
        NatE_Loc      = NodePartial(iES,7,iX)
        InvE_Loc      = NodePartial(iES,8,iX)
        MuonDest2_Loc = NodePartial(iES,10,iX)
        FamCorr1      = NodePartial(iES,11,iX)
        FamCorr2      = NodePartial(iES,12,iX)
        IF ( GroupFamilyValues ) THEN
          Dnu0C1  = Dnu_0_Coeff(1,iES,iMuonPoint)
          Dnu0C2  = Dnu_0_Coeff(2,iES,iMuonPoint)
          CoeffC1 = CoeffCorr(1,iES,iMuonPoint)
          CoeffC2 = CoeffCorr(2,iES,iMuonPoint)
        ELSE
          Dnu0C1  = Zero; Dnu0C2  = Zero
          CoeffC1 = Zero; CoeffC2 = Zero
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
          MuonDest2_Loc = MuonDest2_Loc + AccLFE * OneMinusDnu_My + AccLFC * Dnu_My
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
              UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2,iX)
              CurrentValue = ComputeReactionCurrent &
                ( .FALSE., UseSterbenz, Gain, Loss, &
                  Dnu_0_My, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_My, OneMinusDnu_0(iES_2,iX), &
                  Dnu_My, Dnu(iES_2,iX), OneMinusDnu_My, OneMinusDnu(iES_2,iX), &
                  dDnu_Eq_My, dDnu_Eq(iES_2,iX) )
              SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
              Prod_1     = Gain * Dnu(iES_2,iX)
              Damp_1     = Prod_1 + Loss * OneMinusDnu(iES_2,iX)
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
              Gain = TotalFlavScatGain(iE1,iE,iChiral,iMuonPoint)
              Loss = TotalFlavScatLoss(iE1,iE,iChiral,iMuonPoint)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) THEN
                Error = 1
                EXIT
              END IF
              iES_1        = iOffOther + iE1
              UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_My
              CurrentValue = ComputeReactionCurrent &
                ( .FALSE., UseSterbenz, Gain, Loss, &
                  Dnu_0_Node(iES_1,iX), Dnu_0_My, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_My, &
                  Dnu(iES_1,iX), Dnu_My, OneMinusDnu(iES_1,iX), OneMinusDnu_My, &
                  dDnu_Eq(iES_1,iX), dDnu_Eq_My )
              AccSrc  = AccSrc - CurrentValue
              Prod_2  = Loss * Dnu(iES_1,iX)
              Damp_2  = Gain * OneMinusDnu(iES_1,iX) + Prod_2
              AccDamp = AccDamp + Damp_2
              AccProd = AccProd + Prod_2
              dS_e    = ChSign * CurrentValue
              IF ( GroupFamilyValues ) THEN
                CALL AccumulateFamilySource(  dS_e, FamSrc1, FamCorr1 )
                CALL AccumulateFamilySource( -dS_e, FamSrc2, FamCorr2 )
              ELSE
                FamSrc1 = FamSrc1 + dS_e
                FamSrc2 = FamSrc2 - dS_e
              END IF
              FamInv1  = FamInv1  + ABS( CurrentValue )
              FamInv2  = FamInv2  + ABS( CurrentValue )
              NatE_Loc = NatE_Loc + ( NodeDir(iES_1,iX) - E_My ) * CurrentValue
              InvE_Loc = InvE_Loc + ( NodeDir(iES_1,iX) + E_My ) * ABS( CurrentValue )
            END DO
            SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
            Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
            Prod_Loc   = Prod_Loc   + AccProd * InvW_My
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
              UseSterbenz  = InSterbenz_My .AND. InSterbenz(iES_2,iX)
              CurrentValue = ComputeReactionCurrent &
                ( .TRUE., UseSterbenz, Gain, Loss, &
                  Dnu_0_My, Dnu_0_Node(iES_2,iX), OneMinusDnu_0_My, OneMinusDnu_0(iES_2,iX), &
                  Dnu_My, Dnu(iES_2,iX), OneMinusDnu_My, OneMinusDnu(iES_2,iX), &
                  dDnu_Eq_My, dDnu_Eq(iES_2,iX) )
              SrcNum_Loc = SrcNum_Loc + CurrentValue * InvW_My
              Prod_1     = Gain * OneMinusDnu(iES_2,iX)
              Damp_1     = Prod_1 + Loss * Dnu(iES_2,iX)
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
              Gain = FlavorGain(iE1,iE,iChiral,iFlav_IMD,iMuonPoint)
              Loss = FlavorLoss(iE1,iE,iChiral,iFlav_IMD,iMuonPoint)
              IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
              IF ( Gain < Zero .OR. Loss < Zero ) THEN
                Error = 1
                EXIT
              END IF
              iES_1        = iOffOther + iE1
              UseSterbenz  = InSterbenz(iES_1,iX) .AND. InSterbenz_My
              CurrentValue = ComputeReactionCurrent &
                ( .TRUE., UseSterbenz, Gain, Loss, &
                  Dnu_0_Node(iES_1,iX), Dnu_0_My, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_My, &
                  Dnu(iES_1,iX), Dnu_My, OneMinusDnu(iES_1,iX), OneMinusDnu_My, &
                  dDnu_Eq(iES_1,iX), dDnu_Eq_My )
              AccSrc  = AccSrc + CurrentValue
              Prod_1  = Gain * OneMinusDnu_My
              Prod_2  = Gain * OneMinusDnu(iES_1,iX)
              Damp_2  = Prod_2 + Loss * Dnu(iES_1,iX)
              AccDamp = AccDamp + Damp_2
              AccProd = AccProd + Prod_2
              IF ( ActiveMatter(2,iX) ) MuonDest2_Loc = MuonDest2_Loc + Prod_1 * OneMinusDnu(iES_1,iX)
              IF ( PreserveIMDProd(iX) ) THEN
                dS_e = ChSign * CurrentValue
                CALL AccumulateFamilySource(  dS_e, FamSrc1, FamCorr1 )
                CALL AccumulateFamilySource( -dS_e, FamSrc2, FamCorr2 )
              ELSE
                FactorProd = .FALSE.
                IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                     .AND. ( Dnu_0_Node(iES_1,iX) > Zero ) .AND. ( Dnu_0_My > Zero ) &
                     .AND. ( OneMinusDnu_0(iES_1,iX) > Zero ) .AND. ( OneMinusDnu_0_My > Zero ) ) THEN
                  IF ( Loss >= TINY( Loss ) / Dnu_0_Node(iES_1,iX) ) THEN
                    ProdCoeff = Loss * Dnu_0_Node(iES_1,iX)
                    IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1,iX) ) THEN
                      ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1,iX)
                      IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_My ) THEN
                        ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_My ) * OneMinusDnu(iES_1,iX) ) * OneMinusDnu_My
                        FactorProd = .TRUE.
                      END IF
                    END IF
                  END IF
                END IF
                IF ( FactorProd ) THEN
                  AbsCurr = ( -Loss * Dnu(iES_1,iX) ) * Dnu_My
                  CALL AccumulateFamilySource(  ChSign * ProdCoeff, Dnu0C1,  CoeffC1 )
                  CALL AccumulateFamilySource(  ChSign * AbsCurr,   FamSrc1, FamCorr1 )
                  CALL AccumulateFamilySource( -ChSign * ProdCoeff, Dnu0C2,  CoeffC2 )
                  CALL AccumulateFamilySource( -ChSign * AbsCurr,   FamSrc2, FamCorr2 )
                ELSE
                  CALL AccumulateFamilySource(  ChSign * CurrentValue, FamSrc1, FamCorr1 )
                  CALL AccumulateFamilySource( -ChSign * CurrentValue, FamSrc2, FamCorr2 )
                END IF
              END IF
              FamInv1  = FamInv1  + ABS( CurrentValue )
              FamInv2  = FamInv2  + ABS( CurrentValue )
              NatE_Loc = NatE_Loc + ( NodeDir(iES_1,iX) + E_My ) * CurrentValue
              InvE_Loc = InvE_Loc + ( NodeDir(iES_1,iX) + E_My ) * ABS( CurrentValue )
            END DO
            SrcNum_Loc = SrcNum_Loc + AccSrc  * InvW_My
            Relax_Loc  = Relax_Loc  + AccDamp * InvW_My
            Prod_Loc   = Prod_Loc   + AccProd * InvW_My
          END IF
        END IF

        IF ( Error /= 0 ) THEN
          NodeError(iES,iX) = Error
          CYCLE
        END IF

        Source(1,iES,iX)       = SrcNum_Loc
        Prod(iES,iX)           = Prod_Loc
        Relax(iES,iX)          = Relax_Loc
        NodePartial(iES,1,iX)  = FamSrc1
        NodePartial(iES,2,iX)  = FamSrc2
        NodePartial(iES,4,iX)  = FamInv1
        NodePartial(iES,5,iX)  = FamInv2
        NodePartial(iES,7,iX)  = NatE_Loc
        NodePartial(iES,8,iX)  = InvE_Loc
        NodePartial(iES,10,iX) = MuonDest2_Loc
        NodePartial(iES,11,iX) = FamCorr1
        NodePartial(iES,12,iX) = FamCorr2
        IF ( GroupFamilyValues ) THEN
          Dnu_0_Coeff(1,iES,iMuonPoint) = Dnu0C1
          Dnu_0_Coeff(2,iES,iMuonPoint) = Dnu0C2
          CoeffCorr(1,iES,iMuonPoint)   = CoeffC1
          CoeffCorr(2,iES,iMuonPoint)   = CoeffC2
        END IF
      END DO
    END IF

    ! --- Kernel 2B-3: Flux damping, native residual, and exchange/frame NodePartial(iES,14:41,iX) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iES, iS, iFamily, Dnu_My, Relax_Loc, AngDamp_Loc, &
    !$OMP          B1, B2, B3, dB1, dB2, dB3, BetaDotdI, dN_Loc, &
    !$OMP          dExch1, dExch2, dExch3, dExch4, dFrame1, dFrame2, dFrame3, dFrame4, &
    !$OMP          NumFrameInv, EnergyInv, MomInv1, MomInv2, MomInv3, &
    !$OMP          FrameInv1, FrameInv2, FrameInv3, FrameInv4 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, iS, iFamily, Dnu_My, Relax_Loc, AngDamp_Loc, &
    !$ACC          B1, B2, B3, dB1, dB2, dB3, BetaDotdI, dN_Loc, &
    !$ACC          dExch1, dExch2, dExch3, dExch4, dFrame1, dFrame2, dFrame3, dFrame4, &
    !$ACC          NumFrameInv, EnergyInv, MomInv1, MomInv2, MomInv3, &
    !$ACC          FrameInv1, FrameInv2, FrameInv3, FrameInv4 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, dt, DnuMax )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE

      iS          = ( iES - 1 ) / nE_G + 1
      iFamily     = ( iS + 1 ) / 2
      Dnu_My      = Dnu(iES,iX)
      Relax_Loc   = Relax(iES,iX)
      AngDamp_Loc = Relax_Loc + Sigma(iES,iX)

      Source(2,iES,iX) = -AngDamp_Loc * Inu(1,iES,iX)
      Source(3,iES,iX) = -AngDamp_Loc * Inu(2,iES,iX)
      Source(4,iES,iX) = -AngDamp_Loc * Inu(3,iES,iX)
      AngDamp(iES,iX)  = AngDamp_Loc

      RadRes(1,iES,iX) = dNF(1,iES,iX) - dt * Source(1,iES,iX)
      RadRes(2,iES,iX) = dNF(2,iES,iX) - dt * Source(2,iES,iX)
      RadRes(3,iES,iX) = dNF(3,iES,iX) - dt * Source(3,iES,iX)
      RadRes(4,iES,iX) = dNF(4,iES,iX) - dt * Source(4,iES,iX)
      Damp(1,iES,iX)   = One + dt * Relax_Loc
      Damp(2,iES,iX)   = One + dt * AngDamp_Loc
      Damp(3,iES,iX)   = One + dt * AngDamp_Loc
      Damp(4,iES,iX)   = One + dt * AngDamp_Loc

      B1  = V(1,iX);        B2  = V(2,iX);        B3  = V(3,iX)
      dB1 = -dMatter(4,iX); dB2 = -dMatter(5,iX); dB3 = -dMatter(6,iX)

      NodePartial(iES,14,iX) = W3_Node(iES,iX) * Source(2,iES,iX)
      NodePartial(iES,15,iX) = W3_Node(iES,iX) * Source(3,iES,iX)
      NodePartial(iES,16,iX) = W3_Node(iES,iX) * Source(4,iES,iX)
      NodePartial(iES,17,iX) = W3_Node(iES,iX) * AngDamp_Loc * ABS( Inu(1,iES,iX) )
      NodePartial(iES,18,iX) = W3_Node(iES,iX) * AngDamp_Loc * ABS( Inu(2,iES,iX) )
      NodePartial(iES,19,iX) = W3_Node(iES,iX) * AngDamp_Loc * ABS( Inu(3,iES,iX) )

      BetaDotdI = B1  * dDI(2,iES,iX)   + B2  * dDI(3,iES,iX)   + B3  * dDI(4,iES,iX) &
                + dB1 * DI_In(2,iES,iX) + dB2 * DI_In(3,iES,iX) + dB3 * DI_In(4,iES,iX)

      dExch1 = dNF(1,iES,iX) + BetaDotdI - InitC2P_Res(1,iES,iX)
      dExch2 = dNF(2,iES,iX) + B1 * dDI(1,iES,iX) + dB1 * DI_In(1,iES,iX) - InitC2P_Res(2,iES,iX)
      dExch3 = dNF(3,iES,iX) + B2 * dDI(1,iES,iX) + dB2 * DI_In(1,iES,iX) - InitC2P_Res(3,iES,iX)
      dExch4 = dNF(4,iES,iX) + B3 * dDI(1,iES,iX) + dB3 * DI_In(1,iES,iX) - InitC2P_Res(4,iES,iX)

      dFrame1 = dB1 * DI_In(2,iES,iX) + dB2 * DI_In(3,iES,iX) + dB3 * DI_In(4,iES,iX) &
              + B1 * ( dDI(2,iES,iX) - dNF(2,iES,iX) ) &
              + B2 * ( dDI(3,iES,iX) - dNF(3,iES,iX) ) &
              + B3 * ( dDI(4,iES,iX) - dNF(4,iES,iX) ) - InitC2P_Res(1,iES,iX)
      dFrame2 = dB1 * DI_In(1,iES,iX) + B1 * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(2,iES,iX)
      dFrame3 = dB2 * DI_In(1,iES,iX) + B2 * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(3,iES,iX)
      dFrame4 = dB3 * DI_In(1,iES,iX) + B3 * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(4,iES,iX)

      NodePartial(iES,20,iX) = W3_Node(iES,iX) * dExch1
      NodePartial(iES,21,iX) = W3_Node(iES,iX) * dExch2
      NodePartial(iES,22,iX) = W3_Node(iES,iX) * dExch3
      NodePartial(iES,23,iX) = W3_Node(iES,iX) * dExch4
      NodePartial(iES,24,iX) = W3_Node(iES,iX) * dFrame1
      NodePartial(iES,25,iX) = W3_Node(iES,iX) * dFrame2
      NodePartial(iES,26,iX) = W3_Node(iES,iX) * dFrame3
      NodePartial(iES,27,iX) = W3_Node(iES,iX) * dFrame4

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
      NodePartial(iES,28,iX) = W3_Node(iES,iX) * EnergyInv
      NodePartial(iES,29,iX) = W3_Node(iES,iX) * MomInv1
      NodePartial(iES,30,iX) = W3_Node(iES,iX) * MomInv2
      NodePartial(iES,31,iX) = W3_Node(iES,iX) * MomInv3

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
      NodePartial(iES,32,iX) = W3_Node(iES,iX) * FrameInv1
      NodePartial(iES,33,iX) = W3_Node(iES,iX) * FrameInv2
      NodePartial(iES,34,iX) = W3_Node(iES,iX) * FrameInv3
      NodePartial(iES,35,iX) = W3_Node(iES,iX) * FrameInv4

      dN_Loc = U_FP( nConservedMoments * ( iES - 1 ) + 1, iX )
      NodePartial(iES,36,iX) = Zero; NodePartial(iES,37,iX) = Zero; NodePartial(iES,38,iX) = Zero
      NodePartial(iES,39,iX) = Zero; NodePartial(iES,40,iX) = Zero; NodePartial(iES,41,iX) = Zero
      IF ( iFamily == 1 ) THEN
        NodePartial(iES,36,iX) = ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodePartial(iES,39,iX) = W2_Node(iES,iX) * ABS( dN_Loc )
      ELSE IF ( iFamily == 2 ) THEN
        NodePartial(iES,37,iX) = ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodePartial(iES,40,iX) = W2_Node(iES,iX) * ABS( dN_Loc )
      ELSE
        NodePartial(iES,38,iX) = -ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodePartial(iES,41,iX) = W2_Node(iES,iX) * ABS( dN_Loc )
      END IF

      IF ( W2_Node(iES,iX) <= Zero &
           .OR. Dnu_My < Zero .OR. Dnu_My > DnuMax &
           .OR. ABS( Inu(1,iES,iX) ) > Dnu_My &
           .OR. ABS( Inu(2,iES,iX) ) > Dnu_My &
           .OR. ABS( Inu(3,iES,iX) ) > Dnu_My &
           .OR. .NOT. ( ComputeVectorNorm3_Scalar( Inu(1,iES,iX), Inu(2,iES,iX), Inu(3,iES,iX) ) <= Dnu_My ) &
           .OR. Damp(1,iES,iX) < One .OR. Damp(2,iES,iX) < One &
           .OR. Damp(3,iES,iX) < One .OR. Damp(4,iES,iX) < One ) THEN
        NodeError(iES,iX) = -1
      END IF
    END DO

    ! --- Kernel 2C-a: Deterministic ascending stride-1 sums over iES = 1..nES ---
    ! When IMD is active, components 1..3 perform the exact compensated family
    ! source sum (NodePartial(:,1..3), NodePartial(:,11..13), and Dnu_0_Node *
    ! (Dnu_0_Coeff + CoeffCorr)) in parallel across the 3 family threads instead
    ! of serially inside Kernel 2C-b.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, iComponent, iES, iMuonPoint, CompSum, FamCorr1 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointComps, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iComponent, iES, iMuonPoint, CompSum, FamCorr1 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointComps, nES )
#endif
    DO iPointComp = 1, nPointComps
      iX         = iX_Start + ( iPointComp - 1 ) / nPartialComponents
      iComponent = iPointComp - ( iX - iX_Start ) * nPartialComponents
      IF ( PointStatus(iX) /= 1 ) CYCLE
      IF ( iComponent >= 11 .AND. iComponent <= 13 ) CYCLE
      IF ( iComponent <= 3 .AND. Enabled(iProc_IMD,iX) ) THEN
        iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
        CompSum    = Zero
        FamCorr1   = Zero
        DO iES = 1, nES
          CALL AccumulateFamilySource( NodePartial(iES,iComponent,iX),      CompSum, FamCorr1 )
          CALL AccumulateFamilySource( NodePartial(iES,10+iComponent,iX),   CompSum, FamCorr1 )
        END DO
        DO iES = 1, nES
          CALL AccumulateFamilySource &
            ( Dnu_0_Node(iES,iX) * ( Dnu_0_Coeff(iComponent,iES,iMuonPoint) + CoeffCorr(iComponent,iES,iMuonPoint) ), &
              CompSum, FamCorr1 )
        END DO
        NodePartialSum(iComponent,iX) = CompSum + FamCorr1
      ELSE
        CompSum = Zero
        DO iES = 1, nES
          CompSum = CompSum + NodePartial(iES,iComponent,iX)
        END DO
        NodePartialSum(iComponent,iX) = CompSum
      END IF
    END DO

    ! --- Kernel 2C-s: Flat per-(iX, iS) scaled L2 radiation norms (0 barriers, 0 LDS) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsSp) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkSp) &
    !$OMP PRIVATE( iX, iS, iFirst, iLast, iES, nBadNorm, SqrtW, Term, &
    !$OMP          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$OMP          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, InitNormLoc ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iS, iFirst, iLast, iES, nBadNorm, SqrtW, Term, &
    !$ACC          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$ACC          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, InitNormLoc ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies )
#endif
    DO iPointSpecies = 1, nPointSpecies
      iX = iX_Start + ( iPointSpecies - 1 ) / nSpecies
      iS = iPointSpecies - ( iX - iX_Start ) * nSpecies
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
        IF ( NodeError(iES,iX) > 0 ) THEN
          nBadNorm = 2
          EXIT
        END IF
        IF ( .NOT. IsFiniteDP( W2_Node(iES,iX) ) .OR. W2_Node(iES,iX) <= Zero &
             .OR. .NOT. IsFiniteDP( Damp(1,iES,iX) ) .OR. Damp(1,iES,iX) < One &
             .OR. .NOT. IsFiniteDP( Damp(2,iES,iX) ) .OR. Damp(2,iES,iX) < One &
             .OR. .NOT. IsFiniteDP( Damp(3,iES,iX) ) .OR. Damp(3,iES,iX) < One &
             .OR. .NOT. IsFiniteDP( Damp(4,iES,iX) ) .OR. Damp(4,iES,iX) < One ) THEN
          nBadNorm = 1
          EXIT
        ELSE
          SqrtW   = SQRT( W2_Node(iES,iX) )
          MaxDnu  = MAX( MaxDnu,  ABS( SqrtW * Dnu(iES,iX) ) )
          MaxRes1 = MAX( MaxRes1, ABS( ( SqrtW * RadRes(1,iES,iX) ) / Damp(1,iES,iX) ) )
          MaxRes2 = MAX( MaxRes2, ABS( ( SqrtW * RadRes(2,iES,iX) ) / Damp(2,iES,iX) ) )
          MaxRes3 = MAX( MaxRes3, ABS( ( SqrtW * RadRes(3,iES,iX) ) / Damp(3,iES,iX) ) )
          MaxRes4 = MAX( MaxRes4, ABS( ( SqrtW * RadRes(4,iES,iX) ) / Damp(4,iES,iX) ) )
        END IF
      END DO
      IF ( nBadNorm == 2 ) CYCLE
      IF ( nBadNorm == 1 ) THEN
        SpeciesScale(iS,iX) = -One
        CYCLE
      END IF

      SumSqDnu  = Zero
      SumSqRes1 = Zero
      SumSqRes2 = Zero
      SumSqRes3 = Zero
      SumSqRes4 = Zero
      DO iES = iFirst, iLast
        SqrtW = SQRT( W2_Node(iES,iX) )
        IF ( MaxDnu > Zero ) THEN
          Term     = ( SqrtW * Dnu(iES,iX) ) / MaxDnu
          SumSqDnu = SumSqDnu + Term * Term
        END IF
        IF ( MaxRes1 > Zero ) THEN
          Term      = ( ( SqrtW * RadRes(1,iES,iX) ) / Damp(1,iES,iX) ) / MaxRes1
          SumSqRes1 = SumSqRes1 + Term * Term
        END IF
        IF ( MaxRes2 > Zero ) THEN
          Term      = ( ( SqrtW * RadRes(2,iES,iX) ) / Damp(2,iES,iX) ) / MaxRes2
          SumSqRes2 = SumSqRes2 + Term * Term
        END IF
        IF ( MaxRes3 > Zero ) THEN
          Term      = ( ( SqrtW * RadRes(3,iES,iX) ) / Damp(3,iES,iX) ) / MaxRes3
          SumSqRes3 = SumSqRes3 + Term * Term
        END IF
        IF ( MaxRes4 > Zero ) THEN
          Term      = ( ( SqrtW * RadRes(4,iES,iX) ) / Damp(4,iES,iX) ) / MaxRes4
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
    !$OMP PRIVATE( iS, iES, iField, iRow, nFamilies, &
    !$OMP          Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$OMP          Beta1, Beta2, Beta3, MoveE, MoveP1, MoveP2, MoveP3, &
    !$OMP          Y_Cur_Row, Y_Old_Row, MomentumScale ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Rtol, SourceTolerance, MaxUpdates ) &
    !$OMP REDUCTION( +: PackedActiveC2P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iS, iES, iField, iRow, nFamilies, &
    !$ACC          Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$ACC          Beta1, Beta2, Beta3, MoveE, MoveP1, MoveP2, MoveP3, &
    !$ACC          Y_Cur_Row, Y_Old_Row, MomentumScale ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Rtol, SourceTolerance, MaxUpdates ) &
    !$ACC REDUCTION( +: PackedActiveC2P )
#endif
    DO iX = iX_Start, iX_End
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
        ReasonCode(iX)  = iReason_InitialResidual
        PointStatus(iX) = -1
        CYCLE
      END IF

      Beta1 = V(1,iX)
      Beta2 = V(2,iX)
      Beta3 = V(3,iX)
      FamilySource(1:3,iX) = NodePartialSum(1:3,iX)
      ConservedSrc(1:3,iX) = FamilySource(1:3,iX)
      ConservedSrc(4,iX)   = NodePartialSum(7,iX)
      ConservedSrc(5:7,iX) = NodePartialSum(14:16,iX)
      SourceInv(1:3,iX)    = NodePartialSum(4:6,iX)
      SourceInv(4,iX)      = NodePartialSum(8,iX)
      SourceInv(5:7,iX)    = NodePartialSum(17:19,iX)
      MuonDestr(1:2,iX)    = NodePartialSum(9:10,iX)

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
      ! workspace arrays H_Res, H_Scale, G_Res, G_Scale (no live scalar temporaries
      ! across acceptance checks, preventing compiler shared-global temporary synthesis).
      H_Res(1,iX)   = U_FP(FamilyOffset + 1, iX) - NodePartialSum(36,iX)
      H_Res(2,iX)   = U_FP(FamilyOffset + 2, iX) - NodePartialSum(37,iX)
      H_Res(3,iX)   = NodePartialSum(38,iX)
      H_Res(4,iX)   = dMatter(3,iX) - NodePartialSum(20,iX)
      H_Res(5,iX)   = dMatter(4,iX) - NodePartialSum(21,iX)
      H_Res(6,iX)   = dMatter(5,iX) - NodePartialSum(22,iX)
      H_Res(7,iX)   = dMatter(6,iX) - NodePartialSum(23,iX)

      H_Scale(1,iX) = ABS( U_FP(FamilyOffset + 1, iX) ) + NodePartialSum(39,iX)
      H_Scale(2,iX) = ABS( U_FP(FamilyOffset + 2, iX) ) + NodePartialSum(40,iX)
      H_Scale(3,iX) = NodePartialSum(41,iX)
      H_Scale(4,iX) = ABS( dMatter(3,iX) ) + NodePartialSum(28,iX)
      H_Scale(5,iX) = ABS( dMatter(4,iX) ) + NodePartialSum(29,iX)
      H_Scale(6,iX) = ABS( dMatter(5,iX) ) + NodePartialSum(30,iX)
      H_Scale(7,iX) = ABS( dMatter(6,iX) ) + NodePartialSum(31,iX)

      MoveE  = ConservedSrc(4,iX) + ( Beta1 * ConservedSrc(5,iX) + Beta2 * ConservedSrc(6,iX) + Beta3 * ConservedSrc(7,iX) )
      MoveP1 = ConservedSrc(5,iX) + Beta1 * ConservedSrc(4,iX)
      MoveP2 = ConservedSrc(6,iX) + Beta2 * ConservedSrc(4,iX)
      MoveP3 = ConservedSrc(7,iX) + Beta3 * ConservedSrc(4,iX)

      G_Res(1,iX)   = dMatter(1,iX) - dt * FamilySource(1,iX)
      G_Res(2,iX)   = dMatter(2,iX) - dt * FamilySource(2,iX)
      G_Res(3,iX)   = Zero
      G_Res(4,iX)   = ( dMatter(3,iX) - dt * MoveE  ) - NodePartialSum(24,iX)
      G_Res(5,iX)   = ( dMatter(4,iX) - dt * MoveP1 ) - NodePartialSum(25,iX)
      G_Res(6,iX)   = ( dMatter(5,iX) - dt * MoveP2 ) - NodePartialSum(26,iX)
      G_Res(7,iX)   = ( dMatter(6,iX) - dt * MoveP3 ) - NodePartialSum(27,iX)

      G_Scale(1,iX) = ABS( dMatter(1,iX) ) + dt * SourceInv(1,iX)
      G_Scale(2,iX) = ABS( dMatter(2,iX) ) + dt * SourceInv(2,iX)
      G_Scale(3,iX) = Zero + dt * SourceInv(3,iX)
      G_Scale(4,iX) = ( ABS( dMatter(3,iX) ) + NodePartialSum(32,iX) ) &
                    + dt * ( SourceInv(4,iX) &
                             + ( ABS( Beta1 ) * SourceInv(5,iX) + ABS( Beta2 ) * SourceInv(6,iX) &
                                 + ABS( Beta3 ) * SourceInv(7,iX) ) )
      G_Scale(5,iX) = ( ABS( dMatter(4,iX) ) + NodePartialSum(33,iX) ) + dt * ( SourceInv(5,iX) + ABS( Beta1 ) * SourceInv(4,iX) )
      G_Scale(6,iX) = ( ABS( dMatter(5,iX) ) + NodePartialSum(34,iX) ) + dt * ( SourceInv(6,iX) + ABS( Beta2 ) * SourceInv(4,iX) )
      G_Scale(7,iX) = ( ABS( dMatter(6,iX) ) + NodePartialSum(35,iX) ) + dt * ( SourceInv(7,iX) + ABS( Beta3 ) * SourceInv(4,iX) )

      Error = 0
      IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 &
           .OR. Rtol <= Zero .OR. SourceTolerance <= Zero &
           .OR. .NOT. ( ComputeVectorNorm3_Scalar( Beta1, Beta2, Beta3 ) < One ) &
           .OR. ( ActiveMatter(2,iX) .AND. nFamilies < 2 ) &
           .OR. nAcceptBad > 0 ) THEN
        Error = 1
      END IF
      DO iS = 1, nSpecies
        IF ( SpeciesScale(iS,iX) < Zero ) Error = 1
      END DO
      DO iField = 1, 7
        IF ( H_Scale(iField,iX) < Zero .OR. G_Scale(iField,iX) < Zero ) Error = 1
      END DO
      IF ( Error /= 0 ) THEN
        H_Res(:,iX)        = Zero
        H_Scale(:,iX)      = Zero
        G_Res(:,iX)        = Zero
        G_Scale(:,iX)      = Zero
        RadResNorm(:,:,iX) = Zero
        SpeciesScale(:,iX) = Zero
      END IF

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
          CALL CheckConservation( H_Res(iField,iX), H_Scale(iField,iX), ConservationTest(iField,iX), Error )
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
          G_Scale(iRow,iX) = ABS( Y_Cur_Row ) + ABS( Y_Cur_Row + G_Res(iRow,iX) ) + ABS( Y_Old_Row )
        END DO
        MomentumScale   = ComputeVectorNorm3_Scalar( G_Scale(5,iX), G_Scale(6,iX), G_Scale(7,iX) )
        G_Scale(5:7,iX) = MomentumScale
        DO iRow = 1, 7
          IF ( iRow == 3 ) CYCLE
          IF ( iRow <= 2 ) THEN
            IF ( iRow > nFamilies .OR. .NOT. ActiveMatter(iRow,iX) ) CYCLE
          END IF
          CALL CompareAcceptance( G_Res(iRow,iX), G_Scale(iRow,iX), SourceTolerance, SQRT( TINY( One ) ), &
                                  Zero, SourceTest(iRow,iX), Error )
          IF ( Error /= 0 ) EXIT
        END DO
      ELSE
        G_Scale(:,iX) = Zero
      END IF

      IF ( Error == 0 ) THEN
        ResidualAccepted = .NOT. ( ANY( RadiationTest(:,:,iX) == 2 ) &
          .OR. ANY( ConservationTest(:,iX) == 2 ) .OR. ANY( SourceTest(:,iX) == 2 ) )
      END IF
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_InitialAccept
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
      !$OMP PRIVATE( iX, iES, B1, B2, B3, dB1, dB2, dB3, BetaDotdI, Kappa1, Kappa2, Kappa3, &
      !$OMP          dNF_Fwd1, dNF_Fwd2, dNF_Fwd3, dNF_Fwd4, SqrtW, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iES, B1, B2, B3, dB1, dB2, dB3, BetaDotdI, Kappa1, Kappa2, Kappa3, &
      !$ACC          dNF_Fwd1, dNF_Fwd2, dNF_Fwd3, dNF_Fwd4, SqrtW, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#endif
      DO iPointNode = 1, nPointNodes
        iX  = iX_Start + ( iPointNode - 1 ) / nES
        iES = iPointNode - ( iX - iX_Start ) * nES
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        B1  = V(1,iX);        B2  = V(2,iX);        B3  = V(3,iX)
        dB1 = -dMatter(4,iX); dB2 = -dMatter(5,iX); dB3 = -dMatter(6,iX)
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
        NodePartial(iES,1,iX) = ABS( SqrtW * ( dNF_Fwd1 - dNF(1,iES,iX) ) )
        NodePartial(iES,2,iX) = ABS( SqrtW * ( dNF_Fwd2 - dNF(2,iES,iX) ) )
        NodePartial(iES,3,iX) = ABS( SqrtW * ( dNF_Fwd3 - dNF(3,iES,iX) ) )
        NodePartial(iES,4,iX) = ABS( SqrtW * ( dNF_Fwd4 - dNF(4,iES,iX) ) )
        NodeError(iES,iX)     = 0
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iS, iFirst, iLast, iES, C2PPass, &
      !$OMP          MaxDiff1, MaxDiff2, MaxDiff3, MaxDiff4, &
      !$OMP          SumSq1, SumSq2, SumSq3, SumSq4, Term, ScaleRatio, NormVal ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Rtol, MaxUpdates ) &
      !$OMP REDUCTION( +: nStillActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iS, iFirst, iLast, iES, C2PPass, &
      !$ACC          MaxDiff1, MaxDiff2, MaxDiff3, MaxDiff4, &
      !$ACC          SumSq1, SumSq2, SumSq3, SumSq4, Term, ScaleRatio, NormVal ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Rtol, MaxUpdates ) &
      !$ACC REDUCTION( +: nStillActive )
#endif
      DO iX = iX_Start, iX_End
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        C2PPass = .TRUE.
        DO iS = 1, nSpecies
          iFirst   = ( iS - 1 ) * nE_G + 1
          iLast    = iS * nE_G
          MaxDiff1 = Zero; MaxDiff2 = Zero; MaxDiff3 = Zero; MaxDiff4 = Zero
          SumSq1   = Zero; SumSq2   = Zero; SumSq3   = Zero; SumSq4   = Zero
          DO iES = iFirst, iLast
            IF ( NodeError(iES,iX) /= 0 ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
            Term = NodePartial(iES,1,iX)
            IF ( Term > Zero ) THEN
              IF ( Term > MaxDiff1 ) THEN
                ScaleRatio = MaxDiff1 / Term
                SumSq1     = One + SumSq1 * ( ScaleRatio * ScaleRatio )
                MaxDiff1   = Term
              ELSE
                ScaleRatio = Term / MaxDiff1
                SumSq1     = SumSq1 + ScaleRatio * ScaleRatio
              END IF
            END IF
            Term = NodePartial(iES,2,iX)
            IF ( Term > Zero ) THEN
              IF ( Term > MaxDiff2 ) THEN
                ScaleRatio = MaxDiff2 / Term
                SumSq2     = One + SumSq2 * ( ScaleRatio * ScaleRatio )
                MaxDiff2   = Term
              ELSE
                ScaleRatio = Term / MaxDiff2
                SumSq2     = SumSq2 + ScaleRatio * ScaleRatio
              END IF
            END IF
            Term = NodePartial(iES,3,iX)
            IF ( Term > Zero ) THEN
              IF ( Term > MaxDiff3 ) THEN
                ScaleRatio = MaxDiff3 / Term
                SumSq3     = One + SumSq3 * ( ScaleRatio * ScaleRatio )
                MaxDiff3   = Term
              ELSE
                ScaleRatio = Term / MaxDiff3
                SumSq3     = SumSq3 + ScaleRatio * ScaleRatio
              END IF
            END IF
            Term = NodePartial(iES,4,iX)
            IF ( Term > Zero ) THEN
              IF ( Term > MaxDiff4 ) THEN
                ScaleRatio = MaxDiff4 / Term
                SumSq4     = One + SumSq4 * ( ScaleRatio * ScaleRatio )
                MaxDiff4   = Term
              ELSE
                ScaleRatio = Term / MaxDiff4
                SumSq4     = SumSq4 + ScaleRatio * ScaleRatio
              END IF
            END IF
          END DO
          IF ( .NOT. C2PPass ) EXIT
          NormVal = MaxDiff1 * SQRT( SumSq1 )
          IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS,iX) ) ) C2PPass = .FALSE.
          NormVal = MaxDiff2 * SQRT( SumSq2 )
          IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS,iX) ) ) C2PPass = .FALSE.
          NormVal = MaxDiff3 * SQRT( SumSq3 )
          IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS,iX) ) ) C2PPass = .FALSE.
          NormVal = MaxDiff4 * SQRT( SumSq4 )
          IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS,iX) ) ) C2PPass = .FALSE.
          IF ( .NOT. C2PPass ) EXIT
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

    INTEGER  :: iFP0, NodeErr
    REAL(DP) :: NF1, NF2, NF3, NF4, DI1, DI2, DI3, DI4, FluxNorm
    REAL(DP) :: CapFrac, EnergyChg, ChargeSign, PB1, PB2, PB3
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
    IF ( .NOT. ( DI1 >= FluxNorm ) ) RETURN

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
    IF ( Ye_Out < Ye_Min .OR. Ye_Out > Ye_Max &
         .OR. Ym_Out < Ym_Min .OR. Ym_Out > Ym_Max &
         .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max ) RETURN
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
    REAL(DP), INTENT(out) :: SourceByProcess(7,nC), SpecSrcOut(:,:,:)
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
        SourceByProcess(iFamily,iC_EmAb) = SourceByProcess(iFamily,iC_EmAb) + IntegratedValue
        SourceByProcess(4,iC_EmAb)       = SourceByProcess(4,iC_EmAb) + W3_Arr(iES) * SpecSrcOut(1,iES,iC_EmAb)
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
        SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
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
    REAL(DP), INTENT(inout) :: SourceByProcess(7,nC), SpecSrcOut(:,:,:)

    SpecSrcOut(1,iES_1,iDiag)   = SpecSrcOut(1,iES_1,iDiag) + CurrentValue * InvW_1
    SpecSrcOut(1,iES_2,iDiag)   = SpecSrcOut(1,iES_2,iDiag) + MERGE( CurrentValue, -CurrentValue, IsPair ) * InvW_2
    SpecSrcOut(2:4,iES_1,iDiag) = SpecSrcOut(2:4,iES_1,iDiag) - Damp_1 * Inu_Arr(:,iES_1)
    SpecSrcOut(2:4,iES_2,iDiag) = SpecSrcOut(2:4,iES_2,iDiag) - Damp_2 * Inu_Arr(:,iES_2)
    SourceByProcess(4,iDiag)    = SourceByProcess(4,iDiag) + EnergyFactor * CurrentValue
    SourceByProcess(5:7,iDiag)  = SourceByProcess(5:7,iDiag) &
      - W3_Arr(iES_1) * Damp_1 * Inu_Arr(:,iES_1) - W3_Arr(iES_2) * Damp_2 * Inu_Arr(:,iES_2)
    IF ( IsFlavor ) THEN
      SourceByProcess(1,iDiag) = SourceByProcess(1,iDiag) + ChargeSign * CurrentValue
      SourceByProcess(2,iDiag) = SourceByProcess(2,iDiag) - ChargeSign * CurrentValue
    END IF
  END SUBROUTINE RecordPairDiagnostics

END MODULE TwoMoment_BalancedCollisionModule_OrderV
