MODULE TwoMoment_BalancedRecoveryModule_OrderV

  ! Initialization, primitive/EOS/equilibrium recovery, residual assembly, and
  ! physical acceptance checks for the conserved-variable Order-V balanced
  ! neutrino-matter collision solver (authoritative design sec:couplednative,
  ! sec:limitedincoming, sec:coupledandersonfinitebalance, sec:acceptanceexact).
  !
  ! Ownership: owns InitializeBalancedPoints_Range, RecoverStateAndEquilibrium_Range,
  ! EvaluateResidualAndAcceptance_Range, RecoverPrimitiveNode, and
  ! RecoverPrimitiveState. Uses one unified CPU/GPU execution path and deterministic
  ! ascending node summations via NodePartial/NodePartialSum.
  !
  ! Dependencies: KindModule, LinearAlgebraModule, EquationOfStateModule_TABLE,
  ! TwoMoment_ClosureModule, TwoMoment_UtilitiesModule,
  ! TwoMoment_BalancedCollisionModule_OrderV, TwoMoment_CollisionCoefficientsModule,
  ! TwoMoment_BalancedStorageModule_OrderV.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two
  USE ArrayUtilitiesModule, ONLY: &
    IsFiniteDP
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeFluxNorm_Scalar, ComputeMinerboPressure_Scalar, &
    ComputeMinerboPressureIncrement_Scalar
  USE TwoMoment_UtilitiesModule, ONLY: &
    InitializeIncomingRadiation_Node, RecoverIncoming_TwoMoment
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    nCollisionProcesses, &
    iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, &
    iStage_Init, iStage_BalancedStage, iStage_EOSRecovery, &
    iReason_OK, iReason_InvalidInput, iReason_IncomingRecovery, iReason_EOSRecovery, &
    iReason_InitialResidual, iReason_InitialAccept, iReason_BudgetExhausted, &
    iReason_PrimitiveRecovery, iReason_WorkspaceNotReady, &
    iReason_InteractionsDisabled, iReason_Accepted, &
    ComputeCollisionSources_Node, InSterbenzInterval, &
    AccumulateFamilySource, FinalizeFamilySource, &
    CheckConservation, &
    CompareAcceptance, InitialNormScaleFraction
  USE TwoMoment_CollisionCoefficientsModule, ONLY: &
    ComputeEquilibriumAndPotentials_Point
  USE TwoMoment_BalancedStorageModule_OrderV

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: InitializeBalancedPoints_Range
  PUBLIC :: RecoverStateAndEquilibrium_Range
  PUBLIC :: EvaluateResidualAndAcceptance_Range
  PUBLIC :: RecoverPrimitiveNode
  PUBLIC :: RecoverPrimitiveState

CONTAINS

  SUBROUTINE InitializeBalancedPoints_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Host launcher: initialize point arrays, build reaction-group topology,
    ! recover incoming radiation via original Anderson C2P, tally entry cone limiting
    ! separately, and compute signed defects for iX = iX_Start..iX_End.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    INTEGER :: iX, nES, iES, iS, iS2, iE, iFamily, iFP, RecIters, Error
    INTEGER :: gA, gB, gKeep, gDrop, iGroup
    LOGICAL :: IsSpeciesActive
    LOGICAL :: HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor
    REAL(DP) :: LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, EnergyDef
    INTEGER :: nRangePoints, nPointNodes, iPointNode, nActiveInit, NodeErrLoc, NodeIterLoc
    LOGICAL :: HasInvalidNode
#if defined(THORNADO_OMP_OL)
    INTEGER :: nTeams, nThreads
#endif

    nES          = nE_G * nSpecies
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    nActiveInit  = 0

    ! --- GPU Kernel 0A: Per-point metadata, reaction-group topology, and bypass check ---
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nRangePoints, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP PRIVATE( iS, iS2, iFamily, iFP, gA, gB, gKeep, gDrop, iGroup, &
    !$OMP          IsSpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Cap, InteractionsEnabled, &
    !$OMP               CollectProcessSources, MaxUpdates ) &
    !$OMP REDUCTION( +: nActiveInit )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iS, iS2, iFamily, iFP, gA, gB, gKeep, gDrop, iGroup, &
    !$ACC          IsSpeciesActive, HasScat, HasPair, HasLFE_LFC, HasIMD, HasFlavor ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Cap, InteractionsEnabled, &
    !$ACC               CollectProcessSources, MaxUpdates ) &
    !$ACC REDUCTION( +: nActiveInit )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE

      StatusCode(iX)        = 1
      StageCode(iX)         = iStage_BalancedStage
      ReasonCode(iX)        = iReason_WorkspaceNotReady
      IterCount(iX)         = 0
      WorkCounts(:,iX)      = 0
      T(iX)                 = T_old(iX)
      Ye(iX)                = Ye_old(iX)
      Ym(iX)                = Ym_old(iX)
      E(iX)                 = E_old(iX)
      V(:,iX)               = V_old(:,iX)
      T_Guess(iX)           = T_old(iX)
      dMatter(:,iX)         = Zero
      dLim_Moments(:,iX)    = Zero
      dLim_Cap(:,iX)        = Zero
      InitRadNorm(:,iX)     = Zero
      FirstRadScale(:,iX)   = Zero
      FamilySource(:,iX)    = Zero
      SpeciesScale(:,iX)    = Zero
      RadResNorm(:,:,iX)    = Zero
      RadiationTest(:,:,iX) = 0
      H_Res(:,iX)           = Zero
      H_Scale(:,iX)         = Zero
      ConservationTest(:,iX)= 0
      G_Res(:,iX)           = Zero
      G_Scale(:,iX)         = Zero
      SourceTest(:,iX)      = 0
      IF ( HasDiagnostics ) SourceByProc(:,:,iX) = Zero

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

      SpeciesGroup(:,iX) = 0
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

      ! Compress connected-component roots (always gA <= iS with gA == iS at
      ! each component's first active species) into contiguous group IDs without
      ! local dynamic-indexed arrays (avoids CCE 21.0.4 PromoteAlloca offset bug).
      nGroups(iX)             = 0
      GroupSpeciesCount(:,iX) = 0
      GroupSpecies(:,:,iX)    = 0
      GroupHasPair(:,iX)      = .FALSE.
      GroupHasFlavor(:,iX)    = .FALSE.
      DO iS = 1, nSpecies
        IsSpeciesActive = HasScat .OR. HasPair .OR. ( HasFlavor .AND. nSpecies >= 4 .AND. iS <= 4 )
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

      DO iFP = 1, nVar_FP
        U_FP(iFP,iX) = Zero
        G_FP(iFP,iX) = Zero
        F_FP(iFP,iX) = Zero
      END DO
      Alpha_FP(:,iX) = Zero
      IF ( CollectProcessSources ) SpecSrcByProc(:,:,:,iX) = Zero

      nHistPt(iX)         = 0
      InitEval(iX)        = .TRUE.
      HasGuessT(iX)       = .FALSE.
      HaveCoeffState(iX)  = .FALSE.
      LastHaveMuM(iX)     = .FALSE.
      ReuseNonMuon(iX)    = .FALSE.
      ReuseMuon(iX)       = .FALSE.
      LastCoeffT(iX)      = Zero
      LastCoeffYe(iX)     = Zero
      LastCoeffYm(iX)     = Zero
      LastCoeffYp(iX)     = Zero
      LastCoeffMuM(iX)    = Zero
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
      HaveMuE(iX)         = .FALSE.
      HaveMuM(iX)         = .FALSE.
      HaveMuNP(iX)        = .FALSE.
      MuE(iX)             = Zero
      MuM(iX)             = Zero
      MuN(iX)             = Zero
      MuP(iX)             = Zero
      MuonPairCap(iX)     = Zero
      MuonDestr(:,iX)     = Zero
      ConservedSrc(:,iX)  = Zero
      SourceInv(:,iX)     = Zero

      IF ( dt == Zero .OR. .NOT. InteractionsEnabled ) THEN
        Dnu(:,iX)         = DI_Est(1,:,iX)
        Inu(:,:,iX)       = DI_Est(2:4,:,iX)
        dDnu_Eq(:,iX)     = Zero
        dNF(:,:,iX)       = Zero
        dNF_Lim(:,:,iX)   = Zero
        dDI(:,:,iX)       = Zero
        EqIsZero(:,iX)    = .FALSE.
        StatusCode(iX)    = 0
        StageCode(iX)     = iStage_BalancedStage
        ReasonCode(iX)    = iReason_InteractionsDisabled
        PointStatus(iX)   = 2
        CYCLE
      END IF
      nActiveInit = nActiveInit + 1
    END DO

    IF ( nActiveInit == 0 ) RETURN

    ! --- GPU Kernel 0B: Parallel per-(iX,iES) incoming radiation C2P recovery across all CUs ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
    nPointNodes = nRangePoints * nES
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nPointNodes, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP PRIVATE( iX, iES, NodeIterLoc, NodeErrLoc ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, Cap, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, NodeIterLoc, NodeErrLoc ) &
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
      dNF(:,iES,iX)     = Zero
      dDI(:,iES,iX)     = Zero
      EqIsZero(iES,iX)  = .FALSE.
      dNF_Cap(:,iES,iX) = Zero
      CALL InitializeIncomingRadiation_Node &
        ( NF_RawIn(:,iES,iX), DI_Est(:,iES,iX), V_old(:,iX), Cap, MaxRecoveryIterations, &
          DI_In(:,iES,iX), InitC2P_Res(:,iES,iX), Source(:,iES,iX), dNF_Lim(:,iES,iX), &
          NodeIterLoc, NodeErrLoc )
      NodeIterCount(iES,iX) = NodeIterLoc
      NodeError(iES,iX)     = NodeErrLoc
      IF ( NodeErrLoc == 0 ) THEN
        NF_In(:,iES,iX)       = NF_RawIn(:,iES,iX) + dNF_Lim(:,iES,iX)
        DI_Uncapped(:,iES,iX) = DI_In(:,iES,iX)
        DI_Capped(:,iES,iX)   = DI_In(:,iES,iX)
        dDI(1,iES,iX)         = -InitC2P_Res(1,iES,iX)
      END IF
    END DO

    ! --- GPU Kernel 0C: Per-point deterministic ascending-order tally of entry limiting & energy defect ---
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nRangePoints, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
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
      LimF1     = Zero
      LimF2     = Zero
      LimF3     = Zero
      LimM4     = Zero
      LimM5     = Zero
      LimM6     = Zero
      LimM7     = Zero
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


  SUBROUTINE RecoverStateAndEquilibrium_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval )
    ! Host launcher: recover primitive state when needed, check (T, Ye, Ym)
    ! cache and coefficient budget, evaluate EOS T(E), chemical potentials, and discrete Dnu_0_Node.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    INTEGER,  INTENT(out) :: nNeedEval

    INTEGER :: iX, RecIters, Error, EvalOp, EvalReason
    LOGICAL :: NeedEq, NeedRates, NeedRatesOut
    REAL(DP) :: TempGuess
    INTEGER :: nRangePoints, nNeedRec, nNeedTemp
#if defined(THORNADO_OMP_OL)
    INTEGER :: nTeams, nThreads
#endif

    nNeedEval    = 0
    nNeedRec     = 0
    nNeedTemp    = 0
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nRangePoints, nTeams, nThreads )
#endif

    ! --- GPU Kernel 1R-a: Identify cold-path primitive-recovery and EOS T(E) inversion points ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedRec, nNeedTemp )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedRec, nNeedTemp )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) THEN
        NeedPrimitiveRecovery(iX) = 0
      ELSE IF ( ( .NOT. InitEval(iX) ) .AND. ( .NOT. HasGuessT(iX) ) ) THEN
        NeedPrimitiveRecovery(iX) = 1
        nNeedRec                  = nNeedRec + 1
        nNeedTemp                 = nNeedTemp + 1
      ELSE IF ( InitEval(iX) .AND. E(iX) /= E_old(iX) ) THEN
        NeedPrimitiveRecovery(iX) = 2
        nNeedTemp                 = nNeedTemp + 1
      ELSE
        NeedPrimitiveRecovery(iX) = 0
      END IF
    END DO

    ! --- GPU Kernel 1R-b: Cold-path RecoverPrimitiveState isolated from hot equilibrium kernel ---
    IF ( nNeedRec > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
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

    ! --- GPU Kernel 1R-b2: Cold-path EOS T(E) inversion isolated from hot equilibrium kernel ---
    IF ( nNeedTemp > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
      !$OMP PRIVATE( TempGuess, Error ) FIRSTPRIVATE( iX_Start, iX_End )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( TempGuess, Error ) FIRSTPRIVATE( iX_Start, iX_End )
#endif
      DO iX = iX_Start, iX_End
        IF ( PointStatus(iX) /= 1 .OR. NeedPrimitiveRecovery(iX) == 0 ) CYCLE
        TempGuess = T(iX)
        CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
          ( D_old(iX), E(iX), Ye(iX), Ym(iX), &
            T(iX), TempGuess, Error )
        IF ( Error /= 0 ) THEN
          StatusCode(iX)  = Error
          StageCode(iX)   = MERGE( iStage_EOSRecovery, iStage_BalancedStage, InitEval(iX) )
          ReasonCode(iX)  = MERGE( iReason_EOSRecovery, iReason_PrimitiveRecovery, InitEval(iX) )
          PointStatus(iX) = -1
        END IF
      END DO
    END IF

    ! --- GPU Kernel 1R-c: Hot chemical potentials and discrete Dnu_0_Node (no cold EOS T(E)) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP PRIVATE( Error, EvalOp, EvalReason, NeedEq, NeedRates, NeedRatesOut ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, Cap, MaxCoefficientEvaluations ) &
    !$OMP REDUCTION( +: nNeedEval )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( Error, EvalOp, EvalReason, NeedEq, NeedRates, NeedRatesOut ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, Cap, MaxCoefficientEvaluations ) &
    !$ACC REDUCTION( +: nNeedEval )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) THEN
        NeedEval(iX) = 0
        CYCLE
      END IF

      NeedEval(iX)   = 0
      StageError(iX) = 0

      IF ( InitEval(iX) ) THEN
        dNF(:,:,iX) = Zero
      ELSE IF ( NeedPrimitiveRecovery(iX) == 0 ) THEN
        T(iX) = T_Guess(iX)
      END IF

      NeedEq    = .TRUE.
      NeedRates = .TRUE.
      IF ( HaveCoeffState(iX) ) THEN
        IF ( T(iX) == LastCoeffT(iX) &
             .AND. Ye(iX) == LastCoeffYe(iX) &
             .AND. Ym(iX) == LastCoeffYm(iX) ) THEN
          NeedEq    = .FALSE.
          NeedRates = .FALSE.
        END IF
      END IF

      IF ( NeedRates .AND. WorkCounts(iWork_CoefficientEvaluations,iX) >= MaxCoefficientEvaluations ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
        CYCLE
      END IF

      CALL ComputeEquilibriumAndPotentials_Point &
        ( iX, D_old(iX), Ye(iX), Ym(iX), V(:,iX), &
          Cap, NeedEq, NeedRates, BoundMuon(iX), &
          ActiveMatter(1,iX), ActiveMatter(2,iX), &
          EmAbECIso(:,iX), Enabled(:,iX), &
          HaveCoeffState(iX), LastCoeffT(iX), LastCoeffYe(iX), &
          LastCoeffYm(iX), &
          LastCoeffYp(iX), LastCoeffMuM(iX), LastHaveMuM(iX), &
          T(iX), HaveMuE(iX), HaveMuM(iX), HaveMuNP(iX), &
          MuE(iX), MuM(iX), MuN(iX), MuP(iX), MuonPairCap(iX), &
          kT(iX), T_MeV(iX), Log10T(iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), Log_F0(:,iX), Log_OneMinusF0(:,iX), &
          EqIsZero(:,iX), &
          ValuesReady(iX), Dnu_0_Ready(iX), RatesReady(iX), ActualCoeffs(iX), &
          WorkCounts(iWork_TargetEvaluations,iX), WorkCounts(iWork_CoefficientEvaluations,iX), &
          NeedRatesOut, ReuseNonMuon(iX), ReuseMuon(iX), Error, EvalOp, EvalReason )
      WorkCounts(iWork_CoefficientCalls,iX) = WorkCounts(iWork_CoefficientCalls,iX) + 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = EvalOp
        ReasonCode(iX)  = EvalReason
        PointStatus(iX) = -1
        CYCLE
      END IF

      HasGuessT(iX) = .FALSE.
      IF ( NeedRatesOut ) THEN
        NeedEval(iX) = 1
        nNeedEval    = nNeedEval + 1
      ELSE
        LastCoeffT(iX)     = T(iX)
        LastCoeffYe(iX)    = Ye(iX)
        LastCoeffYm(iX)    = Ym(iX)
        LastCoeffYp(iX)    = Ye(iX) + Ym(iX)
        HaveCoeffState(iX) = .TRUE.
      END IF
    END DO
  END SUBROUTINE RecoverStateAndEquilibrium_Range


  SUBROUTINE EvaluateResidualAndAcceptance_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    ! Host launcher: assemble actual native R, H, G, physical inventories,
    ! run acceptance test and lazy C2P forward-map check, and count remaining active points.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, nE_G, nSpecies, MaxUpdates
    REAL(DP), INTENT(in)  :: dt, DnuMax, Rtol, SourceTolerance
    INTEGER,  INTENT(out) :: nStillActive

    INTEGER  :: iX, iES, iS, iComponent, nES, iMuonPoint, iFirst, iLast, Error, ErrReduce
    LOGICAL  :: ResidualAccepted, HasBetaChg, C2PPass, AnyEnabled, BadNode
    REAL(DP) :: Beta(3), dBeta(3)
    REAL(DP) :: BetaDotdI, dExch_Node(4), dFrame_Node(4), dExch_Sum(6), dFrame_Sum(4)
    REAL(DP) :: MovingSrc(6), NumFrameInv, EnergyInv, MomInv(3), FrameInv(4)
    REAL(DP) :: LeptonRes(3), LeptonInv(3)
    REAL(DP) :: H_In(6), TauCons_In, G_In(6), H_Inv(7), G_Inv(7)
    REAL(DP) :: dNF_Fwd(4), C2P_Diff(4), MaxDiff(4), SumSq(4), ScaleRatio, NormVal, Term
    REAL(DP) :: PressureChangeLoc(3,3), PressureRefLoc(3,3)
    REAL(DP) :: Dnu_0_Coeff_Loc(3), CoeffCorr_Loc(3), FamCorr_Loc(3)
    INTEGER  :: nRangePoints, nPointNodes, iPointNode, nPointComps, iPointComp, nNeedC2P
    INTEGER  :: nPointSpecies, iPointSpecies
    INTEGER  :: iFamily, iField, iRow, nFamilies, nAcceptBad
    LOGICAL  :: HasFatalNode, BadSpeciesNorm
    REAL(DP) :: dN_Loc, CompSum, Y_Cur_Row, Y_Old_Row, InitNormLoc
    REAL(DP) :: MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4
    REAL(DP) :: SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, SqrtW, DnuNorm, MomentumScale
    INTEGER, PARAMETER :: nPartialComponents = 41
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nTeamsPt, nThreadsPt, nTeamsNode, nThreadsNode
    INTEGER  :: nTeamsComp, nThreadsComp, nTeamsSp, nThreadsSp
#endif

    nStillActive  = 0
    nNeedC2P      = 0
    nES           = nE_G * nSpecies
    nRangePoints  = MAX( 0, iX_End - iX_Start + 1 )
    nPointNodes   = nRangePoints * nES
    nPointComps   = nRangePoints * nPartialComponents
    nPointSpecies = nRangePoints * nSpecies
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nRangePoints,  nTeamsPt,   nThreadsPt )
    CALL ComputeOffloadLaunchGeometry( nPointNodes,   nTeamsNode, nThreadsNode )
    CALL ComputeOffloadLaunchGeometry( nPointComps,   nTeamsComp, nThreadsComp )
    CALL ComputeOffloadLaunchGeometry( nPointSpecies, nTeamsSp,   nThreadsSp )
#endif

    ! --- GPU Kernel 2A: Prepare per-node Dnu, Inu, dDnu_Eq, InvW2, NodeEnergy, InSterbenz ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsNode) THREAD_LIMIT(nThreadsNode) &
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
      dDnu_Eq(iES,iX)     = ( DI_In(1,iES,iX) - Dnu_0_Node(iES,iX) ) &
                          + dDI(1,iES,iX) + ( DI_Capped(1,iES,iX) - DI_Uncapped(1,iES,iX) )
      IF ( DI_Uncapped(1,iES,iX) == Zero ) THEN
        dDnu_Eq(iES,iX) = -Dnu_0_Node(iES,iX)
      ELSE IF ( DI_Uncapped(1,iES,iX) > DnuMax ) THEN
        dDnu_Eq(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
      END IF

      AnyEnabled = .FALSE.
      DO iComponent = 1, nCollisionProcesses
        IF ( Enabled(iComponent,iX) ) AnyEnabled = .TRUE.
      END DO
      BadNode = ( W2_Node(iES,iX) <= Zero .OR. W3_Node(iES,iX) <= Zero &
                  .OR. Chi(iES,iX) < Zero .OR. Sigma(iES,iX) < Zero &
                  .OR. Dnu_0_Node(iES,iX) < Zero .OR. Dnu_0_Node(iES,iX) > One &
                  .OR. OneMinusDnu_0(iES,iX) < Zero .OR. OneMinusDnu_0(iES,iX) > One )
      IF ( AnyEnabled ) THEN
        BadNode = BadNode .OR. ( Dnu(iES,iX) < Zero .OR. Dnu(iES,iX) > One &
                                 .OR. OneMinusDnu(iES,iX) < Zero .OR. OneMinusDnu(iES,iX) > One )
      END IF
      IF ( BadNode ) THEN
        NodeError(iES,iX) = 1
      ELSE
        NodeError(iES,iX)  = 0
        NodeWeight(iES,iX) = One / W2_Node(iES,iX)
        NodeDir(iES,iX)    = W3_Node(iES,iX) * NodeWeight(iES,iX)
        InSterbenz(iES,iX) = InSterbenzInterval( Dnu(iES,iX), Dnu_0_Node(iES,iX) )
      END IF
    END DO

    ! --- GPU Kernel 2B: Race-free per-(iX,iES) collision source + exchange/frame/inventory terms ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsNode) THREAD_LIMIT(nThreadsNode) &
    !$OMP PRIVATE( iX, iES, iS, iFamily, iMuonPoint, Dnu_0_Coeff_Loc, CoeffCorr_Loc, Error, dN_Loc, &
    !$OMP          Beta, dBeta, BetaDotdI, dExch_Node, dFrame_Node, NumFrameInv, EnergyInv, MomInv, FrameInv ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, iS, iFamily, iMuonPoint, Dnu_0_Coeff_Loc, CoeffCorr_Loc, Error, dN_Loc, &
    !$ACC          Beta, dBeta, BetaDotdI, dExch_Node, dFrame_Node, NumFrameInv, EnergyInv, MomInv, FrameInv ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nSpecies, nES, dt, DnuMax )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 .OR. NodeError(iES,iX) /= 0 ) CYCLE
      iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
      CALL ComputeCollisionSources_Node &
        ( iES, nE_G, nSpecies, Enabled(:,iX), W2_Node(:,iX), W3_Node(:,iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), dDnu_Eq(:,iX), Inu(:,iES,iX), &
          Dnu(:,iX), OneMinusDnu(:,iX), Chi(iES,iX), Sigma(iES,iX), &
          TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
          TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
          TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), &
          FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
          PreserveIMDProd(iX), HasAnyScat(iX), HasAnyPair(iX), &
          HasAnyFlavScat(iX), ActiveMatter(2,iX), &
          NodeWeight(:,iX), NodeDir(:,iX), InSterbenz(:,iX), &
          Dnu_0_Coeff_Loc, CoeffCorr_Loc, &
          Source(1,iES,iX), Source(2:4,iES,iX), Prod(iES,iX), Relax(iES,iX), AngDamp(iES,iX), &
          NodePartial(1:13,iES,iX), Error )
      IF ( Error /= 0 ) THEN
        NodeError(iES,iX) = Error
        CYCLE
      END IF
      IF ( Enabled(iProc_IMD,iX) ) THEN
        Dnu_0_Coeff(1:3,iES,iMuonPoint) = Dnu_0_Coeff_Loc(1:3)
        CoeffCorr(1:3,iES,iMuonPoint)   = CoeffCorr_Loc(1:3)
      END IF
      RadRes(1,iES,iX) = dNF(1,iES,iX) - dt * Source(1,iES,iX)
      RadRes(2,iES,iX) = dNF(2,iES,iX) - dt * Source(2,iES,iX)
      RadRes(3,iES,iX) = dNF(3,iES,iX) - dt * Source(3,iES,iX)
      RadRes(4,iES,iX) = dNF(4,iES,iX) - dt * Source(4,iES,iX)
      Damp(1,iES,iX)   = One + dt * Relax(iES,iX)
      Damp(2,iES,iX)   = One + dt * AngDamp(iES,iX)
      Damp(3,iES,iX)   = One + dt * AngDamp(iES,iX)
      Damp(4,iES,iX)   = One + dt * AngDamp(iES,iX)

      Beta  = V(:,iX)
      dBeta = -dMatter(4:6,iX)

      NodePartial(14,iES,iX) = W3_Node(iES,iX) * Source(2,iES,iX)
      NodePartial(15,iES,iX) = W3_Node(iES,iX) * Source(3,iES,iX)
      NodePartial(16,iES,iX) = W3_Node(iES,iX) * Source(4,iES,iX)
      NodePartial(17,iES,iX) = W3_Node(iES,iX) * AngDamp(iES,iX) * ABS( Inu(1,iES,iX) )
      NodePartial(18,iES,iX) = W3_Node(iES,iX) * AngDamp(iES,iX) * ABS( Inu(2,iES,iX) )
      NodePartial(19,iES,iX) = W3_Node(iES,iX) * AngDamp(iES,iX) * ABS( Inu(3,iES,iX) )

      BetaDotdI = Beta(1) * dDI(2,iES,iX) + Beta(2) * dDI(3,iES,iX) + Beta(3) * dDI(4,iES,iX) &
                + dBeta(1) * DI_In(2,iES,iX) + dBeta(2) * DI_In(3,iES,iX) + dBeta(3) * DI_In(4,iES,iX)

      dExch_Node(1)   = dNF(1,iES,iX) + BetaDotdI - InitC2P_Res(1,iES,iX)
      dExch_Node(2:4) = dNF(2:4,iES,iX) + Beta * dDI(1,iES,iX) &
                      + dBeta * DI_In(1,iES,iX) - InitC2P_Res(2:4,iES,iX)

      dFrame_Node(1)   = dBeta(1) * DI_In(2,iES,iX) + dBeta(2) * DI_In(3,iES,iX) + dBeta(3) * DI_In(4,iES,iX) &
                       + Beta(1) * ( dDI(2,iES,iX) - dNF(2,iES,iX) ) &
                       + Beta(2) * ( dDI(3,iES,iX) - dNF(3,iES,iX) ) &
                       + Beta(3) * ( dDI(4,iES,iX) - dNF(4,iES,iX) ) - InitC2P_Res(1,iES,iX)
      dFrame_Node(2:4) = dBeta * DI_In(1,iES,iX) &
                       + Beta * ( dDI(1,iES,iX) - dNF(1,iES,iX) ) - InitC2P_Res(2:4,iES,iX)

      NodePartial(20:23,iES,iX) = W3_Node(iES,iX) * dExch_Node(1:4)
      NodePartial(24:27,iES,iX) = W3_Node(iES,iX) * dFrame_Node(1:4)

      NumFrameInv = ABS( Beta(1) ) * ABS( dDI(2,iES,iX) ) + ABS( Beta(2) ) * ABS( dDI(3,iES,iX) ) &
                  + ABS( Beta(3) ) * ABS( dDI(4,iES,iX) ) &
                  + ABS( dBeta(1) ) * ABS( DI_In(2,iES,iX) ) + ABS( dBeta(2) ) * ABS( DI_In(3,iES,iX) ) &
                  + ABS( dBeta(3) ) * ABS( DI_In(4,iES,iX) )
      EnergyInv   = ABS( dNF(1,iES,iX) ) + NumFrameInv + ABS( InitC2P_Res(1,iES,iX) )
      MomInv      = ABS( dNF(2:4,iES,iX) ) + ABS( Beta ) * ABS( dDI(1,iES,iX) ) &
                  + ABS( dBeta ) * ABS( DI_In(1,iES,iX) ) + ABS( InitC2P_Res(2:4,iES,iX) )
      NodePartial(28,iES,iX)    = W3_Node(iES,iX) * EnergyInv
      NodePartial(29:31,iES,iX) = W3_Node(iES,iX) * MomInv(1:3)

      FrameInv(1)   = ABS( dBeta(1) ) * ABS( DI_In(2,iES,iX) ) + ABS( dBeta(2) ) * ABS( DI_In(3,iES,iX) ) &
                    + ABS( dBeta(3) ) * ABS( DI_In(4,iES,iX) ) &
                    + ABS( Beta(1) ) * ( ABS( dDI(2,iES,iX) ) + ABS( dNF(2,iES,iX) ) ) &
                    + ABS( Beta(2) ) * ( ABS( dDI(3,iES,iX) ) + ABS( dNF(3,iES,iX) ) ) &
                    + ABS( Beta(3) ) * ( ABS( dDI(4,iES,iX) ) + ABS( dNF(4,iES,iX) ) ) &
                    + ABS( InitC2P_Res(1,iES,iX) )
      FrameInv(2:4) = ABS( dBeta ) * ABS( DI_In(1,iES,iX) ) &
                    + ABS( Beta ) * ( ABS( dDI(1,iES,iX) ) + ABS( dNF(1,iES,iX) ) ) &
                    + ABS( InitC2P_Res(2:4,iES,iX) )
      NodePartial(32:35,iES,iX) = W3_Node(iES,iX) * FrameInv(1:4)

      ! Native lepton-number family contraction terms (sec:coupledandersonfinitebalance).
      iS      = ( iES - 1 ) / nE_G + 1
      iFamily = ( iS + 1 ) / 2
      dN_Loc  = U_FP( nConservedMoments * ( iES - 1 ) + 1, iX )
      NodePartial(36:41,iES,iX) = Zero
      IF ( iFamily == 1 ) THEN
        NodePartial(36,iES,iX) = ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodePartial(39,iES,iX) = W2_Node(iES,iX) * ABS( dN_Loc )
      ELSE IF ( iFamily == 2 ) THEN
        NodePartial(37,iES,iX) = ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodePartial(40,iES,iX) = W2_Node(iES,iX) * ABS( dN_Loc )
      ELSE
        NodePartial(38,iES,iX) = -ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
        NodePartial(41,iES,iX) = W2_Node(iES,iX) * ABS( dN_Loc )
      END IF

      ! Flag per-node acceptance domain violations in NodeError = -1 (parallel across CUs).
      IF ( W2_Node(iES,iX) <= Zero &
           .OR. Dnu(iES,iX) < Zero .OR. Dnu(iES,iX) > DnuMax &
           .OR. ABS( Inu(1,iES,iX) ) > Dnu(iES,iX) &
           .OR. ABS( Inu(2,iES,iX) ) > Dnu(iES,iX) &
           .OR. ABS( Inu(3,iES,iX) ) > Dnu(iES,iX) &
           .OR. .NOT. ( ComputeFluxNorm_Scalar( Inu(:,iES,iX) ) <= Dnu(iES,iX) ) &
           .OR. Damp(1,iES,iX) < One .OR. Damp(2,iES,iX) < One &
           .OR. Damp(3,iES,iX) < One .OR. Damp(4,iES,iX) < One ) THEN
        NodeError(iES,iX) = -1
      END IF
    END DO

    ! --- Kernel 2C-a: Flat deterministic ascending sums over iES = 1..nES for all (iX, iComponent) ---
    ! Explicit 1D loop over (iX, iComponent) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsComp) THREAD_LIMIT(nThreadsComp) &
    !$OMP PRIVATE( iX, iComponent, iES, CompSum ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointComps, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iComponent, iES, CompSum ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointComps, nES )
#endif
    DO iPointComp = 1, nPointComps
      iX         = iX_Start + ( iPointComp - 1 ) / nPartialComponents
      iComponent = iPointComp - ( iX - iX_Start ) * nPartialComponents
      IF ( PointStatus(iX) /= 1 ) CYCLE
      IF ( iComponent >= 11 .AND. iComponent <= 13 ) CYCLE
      CompSum = Zero
      DO iES = 1, nES
        CompSum = CompSum + NodePartial(iComponent,iES,iX)
      END DO
      NodePartialSum(iComponent,iX) = CompSum
    END DO

    ! --- Kernel 2C-s: Parallel per-(iX, iS) scaled L2 radiation norms (RadResNorm, InitRadNorm, SpeciesScale) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsSp) THREAD_LIMIT(nThreadsSp) &
    !$OMP PRIVATE( iX, iS, iFirst, iLast, iES, HasFatalNode, BadSpeciesNorm, SqrtW, Term, &
    !$OMP          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$OMP          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, InitNormLoc ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iS, iFirst, iLast, iES, HasFatalNode, BadSpeciesNorm, SqrtW, Term, &
    !$ACC          MaxDnu, SumSqDnu, MaxRes1, MaxRes2, MaxRes3, MaxRes4, &
    !$ACC          SumSqRes1, SumSqRes2, SumSqRes3, SumSqRes4, DnuNorm, InitNormLoc ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, nES )
#endif
    DO iPointSpecies = 1, nPointSpecies
      iX = iX_Start + ( iPointSpecies - 1 ) / nSpecies
      iS = iPointSpecies - ( iX - iX_Start ) * nSpecies
      IF ( PointStatus(iX) /= 1 ) CYCLE

      HasFatalNode = .FALSE.
      DO iES = 1, nES
        IF ( NodeError(iES,iX) > 0 ) THEN
          HasFatalNode = .TRUE.
          EXIT
        END IF
      END DO
      IF ( HasFatalNode ) CYCLE

      iFirst         = ( iS - 1 ) * nE_G + 1
      iLast          = iS * nE_G
      BadSpeciesNorm = .FALSE.
      MaxDnu         = Zero
      MaxRes1        = Zero
      MaxRes2        = Zero
      MaxRes3        = Zero
      MaxRes4        = Zero
      DO iES = iFirst, iLast
        IF ( .NOT. IsFiniteDP( W2_Node(iES,iX) ) .OR. W2_Node(iES,iX) <= Zero &
             .OR. .NOT. IsFiniteDP( Damp(1,iES,iX) ) .OR. Damp(1,iES,iX) < One &
             .OR. .NOT. IsFiniteDP( Damp(2,iES,iX) ) .OR. Damp(2,iES,iX) < One &
             .OR. .NOT. IsFiniteDP( Damp(3,iES,iX) ) .OR. Damp(3,iES,iX) < One &
             .OR. .NOT. IsFiniteDP( Damp(4,iES,iX) ) .OR. Damp(4,iES,iX) < One ) THEN
          BadSpeciesNorm = .TRUE.
          EXIT
        END IF
        SqrtW   = SQRT( W2_Node(iES,iX) )
        Term    = ABS( SqrtW * Dnu(iES,iX) )
        MaxDnu  = MAX( MaxDnu, Term )
        Term    = ABS( ( SqrtW * RadRes(1,iES,iX) ) / Damp(1,iES,iX) )
        MaxRes1 = MAX( MaxRes1, Term )
        Term    = ABS( ( SqrtW * RadRes(2,iES,iX) ) / Damp(2,iES,iX) )
        MaxRes2 = MAX( MaxRes2, Term )
        Term    = ABS( ( SqrtW * RadRes(3,iES,iX) ) / Damp(3,iES,iX) )
        MaxRes3 = MAX( MaxRes3, Term )
        Term    = ABS( ( SqrtW * RadRes(4,iES,iX) ) / Damp(4,iES,iX) )
        MaxRes4 = MAX( MaxRes4, Term )
      END DO
      IF ( BadSpeciesNorm ) THEN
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

      DnuNorm             = MaxDnu * SQRT( SumSqDnu )
      RadResNorm(1,iS,iX) = MaxRes1 * SQRT( SumSqRes1 )
      RadResNorm(2,iS,iX) = MaxRes2 * SQRT( SumSqRes2 )
      RadResNorm(3,iS,iX) = MaxRes3 * SQRT( SumSqRes3 )
      RadResNorm(4,iS,iX) = MaxRes4 * SQRT( SumSqRes4 )
      IF ( .NOT. AcceptReady(iX) ) THEN
        InitNormLoc = Zero
        IF ( RadResNorm(1,iS,iX) > InitNormLoc ) InitNormLoc = RadResNorm(1,iS,iX)
        IF ( RadResNorm(2,iS,iX) > InitNormLoc ) InitNormLoc = RadResNorm(2,iS,iX)
        IF ( RadResNorm(3,iS,iX) > InitNormLoc ) InitNormLoc = RadResNorm(3,iS,iX)
        IF ( RadResNorm(4,iS,iX) > InitNormLoc ) InitNormLoc = RadResNorm(4,iS,iX)
        InitRadNorm(iS,iX) = InitNormLoc
      END IF
      SpeciesScale(iS,iX) = MAX( DnuNorm, InitialNormScaleFraction * InitRadNorm(iS,iX) )
    END DO

    ! --- Kernel 2C-b: Flat per-point matter/source algebra and acceptance check (zero LDS/barriers) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
    !$OMP PRIVATE( iS, iES, iComponent, iField, iRow, iMuonPoint, nFamilies, &
    !$OMP          Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$OMP          Beta, dExch_Sum, dFrame_Sum, MovingSrc, &
    !$OMP          LeptonRes, LeptonInv, H_In, TauCons_In, G_In, H_Inv, G_Inv, FamCorr_Loc, &
    !$OMP          Y_Cur_Row, Y_Old_Row, MomentumScale ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Rtol, SourceTolerance, MaxUpdates ) &
    !$OMP REDUCTION( +: nStillActive, nNeedC2P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iS, iES, iComponent, iField, iRow, iMuonPoint, nFamilies, &
    !$ACC          Error, ErrReduce, nAcceptBad, ResidualAccepted, &
    !$ACC          Beta, dExch_Sum, dFrame_Sum, MovingSrc, &
    !$ACC          LeptonRes, LeptonInv, H_In, TauCons_In, G_In, H_Inv, G_Inv, FamCorr_Loc, &
    !$ACC          Y_Cur_Row, Y_Old_Row, MomentumScale ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, Rtol, SourceTolerance, MaxUpdates ) &
    !$ACC REDUCTION( +: nStillActive, nNeedC2P )
#endif
    DO iX = iX_Start, iX_End
      NeedC2PCheck(iX) = 0
      IF ( PointStatus(iX) /= 1 ) CYCLE

      iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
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

      Beta = V(:,iX)
      IF ( Enabled(iProc_IMD,iX) ) THEN
        FamilySource(:,iX) = Zero
        FamCorr_Loc        = Zero
        DO iES = 1, nES
          DO iComponent = 1, 3
            CALL AccumulateFamilySource( NodePartial(iComponent,iES,iX), &
              FamilySource(iComponent,iX), FamCorr_Loc(iComponent) )
            CALL AccumulateFamilySource( NodePartial(10+iComponent,iES,iX), &
              FamilySource(iComponent,iX), FamCorr_Loc(iComponent) )
          END DO
        END DO
        CALL FinalizeFamilySource &
          ( nES, Dnu_0_Node(:,iX), Dnu_0_Coeff(:,:,iMuonPoint), CoeffCorr(:,:,iMuonPoint), &
            FamilySource(:,iX), FamCorr_Loc )
      ELSE
        FamilySource(1:3,iX) = NodePartialSum(1:3,iX)
      END IF
      ConservedSrc(1:3,iX) = FamilySource(1:3,iX)
      ConservedSrc(4,iX)   = NodePartialSum(7,iX)
      ConservedSrc(5:7,iX) = NodePartialSum(14:16,iX)
      SourceInv(1:3,iX)    = NodePartialSum(4:6,iX)
      SourceInv(4,iX)      = NodePartialSum(8,iX)
      SourceInv(5:7,iX)    = NodePartialSum(17:19,iX)
      MuonDestr(1:2,iX)    = NodePartialSum(9:10,iX)

      dExch_Sum(1:2) = Zero
      dExch_Sum(3:6) = NodePartialSum(20:23,iX)
      dFrame_Sum(1:4)= NodePartialSum(24:27,iX)
      H_Inv(1)       = ABS( dMatter(1,iX) )
      H_Inv(2)       = ABS( dMatter(2,iX) )
      H_Inv(3)       = Zero
      H_Inv(4:7)     = ABS( dMatter(3:6,iX) ) + NodePartialSum(28:31,iX)
      G_Inv(1:3)     = H_Inv(1:3)
      G_Inv(4:7)     = ABS( dMatter(3:6,iX) ) + NodePartialSum(32:35,iX)

      H_In         = dMatter(:,iX) - dExch_Sum
      LeptonRes(1) = U_FP(FamilyOffset + 1, iX) - NodePartialSum(36,iX)
      LeptonRes(2) = U_FP(FamilyOffset + 2, iX) - NodePartialSum(37,iX)
      LeptonRes(3) = NodePartialSum(38,iX)
      LeptonInv(1) = ABS( U_FP(FamilyOffset + 1, iX) ) + NodePartialSum(39,iX)
      LeptonInv(2) = ABS( U_FP(FamilyOffset + 2, iX) ) + NodePartialSum(40,iX)
      LeptonInv(3) = NodePartialSum(41,iX)
      H_In(1:2)    = LeptonRes(1:2)
      TauCons_In   = LeptonRes(3)
      H_Inv(1:3)   = LeptonInv

      MovingSrc(1:2) = FamilySource(1:2,iX)
      MovingSrc(3)   = ConservedSrc(4,iX) + DOT_PRODUCT( Beta, ConservedSrc(5:7,iX) )
      MovingSrc(4:6) = ConservedSrc(5:7,iX) + Beta * ConservedSrc(4,iX)

      G_In      = dMatter(:,iX) - dt * MovingSrc
      G_In(3:6) = G_In(3:6) - dFrame_Sum

      G_Inv(1:3) = G_Inv(1:3) + dt * SourceInv(1:3,iX)
      G_Inv(4)   = G_Inv(4) &
        + dt * ( SourceInv(4,iX) + DOT_PRODUCT( ABS( Beta ), SourceInv(5:7,iX) ) )
      G_Inv(5:7) = G_Inv(5:7) &
        + dt * ( SourceInv(5:7,iX) + ABS( Beta ) * SourceInv(4,iX) )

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

      ! CheckAcceptance_TwoMoment_OrderV (sec:acceptanceexact).
      ResidualAccepted       = .FALSE.
      RadiationTest(:,:,iX)  = 0
      ConservationTest(:,iX) = 0
      SourceTest(:,iX)       = 0
      H_Res(:,iX)            = Zero
      H_Scale(:,iX)          = Zero
      G_Res(:,iX)            = Zero
      G_Scale(:,iX)          = Zero
      nFamilies              = nSpecies / 2
      Error                  = 0
      IF ( nE_G < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 &
           .OR. Rtol <= Zero .OR. SourceTolerance <= Zero &
           .OR. .NOT. ( ComputeFluxNorm_Scalar( Beta ) < One ) &
           .OR. ( ActiveMatter(2,iX) .AND. nFamilies < 2 ) &
           .OR. nAcceptBad > 0 &
           .OR. ANY( SpeciesScale(1:nSpecies,iX) < Zero ) &
           .OR. ANY( H_Inv < Zero ) .OR. ANY( G_Inv < Zero ) ) THEN
        Error                = 1
        RadResNorm(:,:,iX)   = Zero
        SpeciesScale(:,iX)   = Zero
      END IF

      IF ( Error == 0 ) THEN
        H_Res(1:2,iX) = H_In(1:2)
        H_Res(3,iX)   = TauCons_In
        H_Res(4:7,iX) = H_In(3:6)
        H_Scale(:,iX) = H_Inv
        G_Res(1:2,iX) = G_In(1:2)
        G_Res(3,iX)   = Zero
        G_Res(4:7,iX) = G_In(3:6)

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
        G_Scale(:,iX) = G_Inv
        DO iRow = 1, MIN( 2, nFamilies )
          IF ( iRow == 1 ) THEN
            Y_Cur_Row = Ye(iX)
            Y_Old_Row = Ye_old(iX)
          ELSE
            Y_Cur_Row = Ym(iX)
            Y_Old_Row = Ym_old(iX)
          END IF
          G_Scale(iRow,iX) = ABS( Y_Cur_Row ) + ABS( Y_Cur_Row + G_Res(iRow,iX) ) &
                           + ABS( Y_Old_Row )
        END DO
        MomentumScale   = ComputeFluxNorm_Scalar( G_Scale(5:7,iX) )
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
        nNeedC2P         = nNeedC2P + 1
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

    ! --- GPU Kernel 2D: Lazy forward-map C2P compatibility check (parallel per node, only when nNeedC2P > 0) ---
    IF ( nNeedC2P > 0 ) THEN
      ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
      ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsNode) THREAD_LIMIT(nThreadsNode) &
      !$OMP PRIVATE( iX, iES, Beta, dBeta, HasBetaChg, BetaDotdI, PressureChangeLoc, PressureRefLoc, &
      !$OMP          dNF_Fwd, C2P_Diff, iComponent, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iES, Beta, dBeta, HasBetaChg, BetaDotdI, PressureChangeLoc, PressureRefLoc, &
      !$ACC          dNF_Fwd, C2P_Diff, iComponent, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#endif
      DO iPointNode = 1, nPointNodes
        iX  = iX_Start + ( iPointNode - 1 ) / nES
        iES = iPointNode - ( iX - iX_Start ) * nES
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        Beta       = V(:,iX)
        dBeta      = -dMatter(4:6,iX)
        HasBetaChg = ANY( dBeta /= Zero )
        BetaDotdI  = DOT_PRODUCT( Beta, dDI(2:4,iES,iX) ) + DOT_PRODUCT( dBeta, DI_In(2:4,iES,iX) )
        CALL ComputeMinerboPressureIncrement_Scalar &
          ( DI_In(1,iES,iX), DI_In(2:4,iES,iX), &
            dDI(1,iES,iX), dDI(2:4,iES,iX), PressureChangeLoc, Error, &
            DnuNew_Option=DI_Uncapped(1,iES,iX), InuNew_Ortho_Option=DI_Uncapped(2:4,iES,iX) )
        IF ( Error /= 0 ) THEN
          NodeError(iES,iX) = Error
          CYCLE
        END IF
        IF ( HasBetaChg ) THEN
          CALL ComputeMinerboPressure_Scalar( DI_In(1,iES,iX), DI_In(2:4,iES,iX), PressureRefLoc, Error )
          IF ( Error /= 0 ) THEN
            NodeError(iES,iX) = Error
            CYCLE
          END IF
        ELSE
          PressureRefLoc = Zero
        END IF
        dNF_Fwd(1)   = ( DI_Uncapped(1,iES,iX) - DI_In(1,iES,iX) ) &
                     + BetaDotdI + InitC2P_Res(1,iES,iX)
        dNF_Fwd(2:4) = dDI(2:4,iES,iX) + MATMUL( PressureChangeLoc, Beta ) &
                     + MATMUL( PressureRefLoc, dBeta ) + InitC2P_Res(2:4,iES,iX)
        C2P_Diff     = dNF_Fwd - dNF(:,iES,iX)
        DO iComponent = 1, nConservedMoments
          NodePartial(iComponent,iES,iX) = ABS( SQRT( W2_Node(iES,iX) ) * C2P_Diff(iComponent) )
        END DO
        NodeError(iES,iX) = 0
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( iS, iFirst, iLast, iES, iComponent, C2PPass, MaxDiff, SumSq, Term, ScaleRatio, NormVal ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Rtol, MaxUpdates ) &
      !$OMP REDUCTION( +: nStillActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iS, iFirst, iLast, iES, iComponent, C2PPass, MaxDiff, SumSq, Term, ScaleRatio, NormVal ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, Rtol, MaxUpdates ) &
      !$ACC REDUCTION( +: nStillActive )
#endif
      DO iX = iX_Start, iX_End
        IF ( NeedC2PCheck(iX) /= 1 ) CYCLE
        C2PPass = .TRUE.
        DO iS = 1, nSpecies
          iFirst  = ( iS - 1 ) * nE_G + 1
          iLast   = iS * nE_G
          MaxDiff = Zero
          SumSq   = Zero
          DO iES = iFirst, iLast
            IF ( NodeError(iES,iX) /= 0 ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
            DO iComponent = 1, nConservedMoments
              Term = NodePartial(iComponent,iES,iX)
              IF ( Term > Zero ) THEN
                IF ( Term > MaxDiff(iComponent) ) THEN
                  ScaleRatio          = MaxDiff(iComponent) / Term
                  SumSq(iComponent)   = One + SumSq(iComponent) * ( ScaleRatio * ScaleRatio )
                  MaxDiff(iComponent) = Term
                ELSE
                  ScaleRatio        = Term / MaxDiff(iComponent)
                  SumSq(iComponent) = SumSq(iComponent) + ScaleRatio * ScaleRatio
                END IF
              END IF
            END DO
          END DO
          IF ( .NOT. C2PPass ) EXIT
          DO iComponent = 1, nConservedMoments
            NormVal = MaxDiff(iComponent) * SQRT( SumSq(iComponent) )
            IF ( .NOT. ( NormVal <= Rtol * SpeciesScale(iS,iX) ) ) THEN
              C2PPass = .FALSE.
              EXIT
            END IF
          END DO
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


  SUBROUTINE RecoverPrimitiveNode &
    ( iX, iES, nE_G, DnuMax, Beta, BetaNorm, dBeta_Matter, MaxRecoveryIterations, &
      NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, Error )
    ! Single energy-species node C2P recovery, energy exchange, and upper-cap
    ! limiting tally shared by RecoverPrimitiveState and team-parallel loops.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES, nE_G, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: DnuMax, Beta(3), BetaNorm, dBeta_Matter(3)
    INTEGER,  INTENT(out) :: NodeIters, Error
    REAL(DP), INTENT(out) :: NodeEnergyChg, NodeLimFam, NodeLimExch(4)

    INTEGER  :: iFP0, NodeErr
    REAL(DP) :: NF_Try(4), FluxNorm, CapFrac, EnergyChg, ChargeSign
    REAL(DP) :: PBefore(3,3), CapScale, dDI_Cap1, dDI_Cap2, dDI_Cap3, dDI_Cap4, BetaDotCapI
    REAL(DP) :: dNF_C1, dNF_C2, dNF_C3, dNF_C4

    NodeIters     = 0
    NodeEnergyChg = Zero
    NodeLimFam    = Zero
    NodeLimExch   = Zero

    iFP0          = nConservedMoments * ( iES - 1 )
    dNF(1,iES,iX) = U_FP(iFP0 + 1, iX)
    dNF(2,iES,iX) = U_FP(iFP0 + 2, iX)
    dNF(3,iES,iX) = U_FP(iFP0 + 3, iX)
    dNF(4,iES,iX) = U_FP(iFP0 + 4, iX)
    dNF_Cap(1,iES,iX) = Zero
    dNF_Cap(2,iES,iX) = Zero
    dNF_Cap(3,iES,iX) = Zero
    dNF_Cap(4,iES,iX) = Zero

    NF_Try(1) = NF_In(1,iES,iX) + dNF(1,iES,iX)
    NF_Try(2) = NF_In(2,iES,iX) + dNF(2,iES,iX)
    NF_Try(3) = NF_In(3,iES,iX) + dNF(3,iES,iX)
    NF_Try(4) = NF_In(4,iES,iX) + dNF(4,iES,iX)
    FluxNorm  = ComputeFluxNorm_Scalar( NF_Try(2:4) )
    Error     = 2
    IF ( .NOT. ( NF_Try(1) >= FluxNorm ) ) RETURN

    IF ( BetaNorm == Zero .OR. NF_Try(1) == Zero ) THEN
      DI_Uncapped(1,iES,iX) = NF_Try(1)
      DI_Uncapped(2,iES,iX) = NF_Try(2)
      DI_Uncapped(3,iES,iX) = NF_Try(3)
      DI_Uncapped(4,iES,iX) = NF_Try(4)
      NodeIters = 0
      NodeErr   = 0
    ELSE
      CALL RecoverIncoming_TwoMoment( NF_Try, Beta, DnuMax, MaxRecoveryIterations, &
                                      DI_Uncapped(:,iES,iX), NodeIters, NodeErr )
    END IF
    Error = NodeErr
    IF ( Error /= 0 ) RETURN

    FluxNorm = ComputeFluxNorm_Scalar( DI_Uncapped(2:4,iES,iX) )
    Error    = 2
    IF ( .NOT. ( DI_Uncapped(1,iES,iX) >= FluxNorm ) ) RETURN

    dDI(2,iES,iX) = DI_Uncapped(2,iES,iX) - DI_In(2,iES,iX)
    dDI(3,iES,iX) = DI_Uncapped(3,iES,iX) - DI_In(3,iES,iX)
    dDI(4,iES,iX) = DI_Uncapped(4,iES,iX) - DI_In(4,iES,iX)
    dDI(1,iES,iX) = dNF(1,iES,iX) - InitC2P_Res(1,iES,iX) &
                  - ( Beta(1) * dDI(2,iES,iX) + Beta(2) * dDI(3,iES,iX) + Beta(3) * dDI(4,iES,iX) ) &
                  + ( dBeta_Matter(1) * DI_In(2,iES,iX) + dBeta_Matter(2) * DI_In(3,iES,iX) &
                    + dBeta_Matter(3) * DI_In(4,iES,iX) )

    EnergyChg     = dNF(1,iES,iX) - InitC2P_Res(1,iES,iX) &
                  + ( Beta(1) * dDI(2,iES,iX) + Beta(2) * dDI(3,iES,iX) + Beta(3) * dDI(4,iES,iX) ) &
                  - ( dBeta_Matter(1) * DI_In(2,iES,iX) + dBeta_Matter(2) * DI_In(3,iES,iX) &
                    + dBeta_Matter(3) * DI_In(4,iES,iX) )
    NodeEnergyChg = W3_Node(iES,iX) * EnergyChg

    DI_Capped(1,iES,iX) = DI_Uncapped(1,iES,iX)
    DI_Capped(2,iES,iX) = DI_Uncapped(2,iES,iX)
    DI_Capped(3,iES,iX) = DI_Uncapped(3,iES,iX)
    DI_Capped(4,iES,iX) = DI_Uncapped(4,iES,iX)
    IF ( DI_Uncapped(1,iES,iX) <= DnuMax ) THEN
      Error = 0
      RETURN
    END IF

    CapFrac             = DnuMax / DI_Uncapped(1,iES,iX)
    DI_Capped(1,iES,iX) = DnuMax
    DI_Capped(2,iES,iX) = CapFrac * DI_Uncapped(2,iES,iX)
    DI_Capped(3,iES,iX) = CapFrac * DI_Uncapped(3,iES,iX)
    DI_Capped(4,iES,iX) = CapFrac * DI_Uncapped(4,iES,iX)
    dDI_Cap1            = DnuMax - DI_Uncapped(1,iES,iX)
    CapScale            = dDI_Cap1 / DI_Uncapped(1,iES,iX)
    dDI_Cap2            = CapScale * DI_Uncapped(2,iES,iX)
    dDI_Cap3            = CapScale * DI_Uncapped(3,iES,iX)
    dDI_Cap4            = CapScale * DI_Uncapped(4,iES,iX)

    CALL ComputeMinerboPressure_Scalar( DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), PBefore, Error )
    IF ( Error /= 0 ) RETURN

    BetaDotCapI       = Beta(1) * dDI_Cap2 + Beta(2) * dDI_Cap3 + Beta(3) * dDI_Cap4
    dNF_C1            = dDI_Cap1 + BetaDotCapI
    dNF_C2            = dDI_Cap2 &
      + CapScale * ( PBefore(1,1) * Beta(1) + PBefore(1,2) * Beta(2) + PBefore(1,3) * Beta(3) )
    dNF_C3            = dDI_Cap3 &
      + CapScale * ( PBefore(2,1) * Beta(1) + PBefore(2,2) * Beta(2) + PBefore(2,3) * Beta(3) )
    dNF_C4            = dDI_Cap4 &
      + CapScale * ( PBefore(3,1) * Beta(1) + PBefore(3,2) * Beta(2) + PBefore(3,3) * Beta(3) )
    dNF_Cap(1,iES,iX) = dNF_C1
    dNF_Cap(2,iES,iX) = dNF_C2
    dNF_Cap(3,iES,iX) = dNF_C3
    dNF_Cap(4,iES,iX) = dNF_C4

    ChargeSign     = ChargeSign_ES(iES)
    NodeLimFam     = ChargeSign * W2_Node(iES,iX) * dNF_C1
    NodeLimExch(1) = W3_Node(iES,iX) * ( dDI_Cap1 + Two * BetaDotCapI )
    NodeLimExch(2) = W3_Node(iES,iX) * ( dNF_C2 + Beta(1) * dDI_Cap1 )
    NodeLimExch(3) = W3_Node(iES,iX) * ( dNF_C3 + Beta(2) * dDI_Cap1 )
    NodeLimExch(4) = W3_Node(iES,iX) * ( dNF_C4 + Beta(3) * dDI_Cap1 )
    Error          = 0
  END SUBROUTINE RecoverPrimitiveNode


  SUBROUTINE RecoverPrimitiveState &
    ( iX, nE_G, nSpecies, DnuMax, D_In, Ye_In, Ym_In, E_In, V_In, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, MaxRecoveryIterations, &
      Ye_Out, Ym_Out, Beta_Out, E_Out, MatterTransfer, CandidateLimitingMoments, LastRecoverySteps, Error )
    ! Recover primitive radiation and matter state (Ye, Ym, V, E) from U_FP(:,iX)
    ! via cold-start original Anderson C2P and exact finite energy conservation
    ! (sec:couplednative). Temperature inversion T(D_In, E_Out, Ye_Out, Ym_Out) is owned
    ! by the caller so each stage has a single EOS inversion site.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in)    :: DnuMax, D_In, Ye_In, Ym_In, E_In, V_In(3)
    REAL(DP), INTENT(in)    :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    REAL(DP), INTENT(out)   :: Ye_Out, Ym_Out, Beta_Out(3), E_Out, MatterTransfer(6), CandidateLimitingMoments(7)
    INTEGER,  INTENT(out)   :: LastRecoverySteps, Error

    INTEGER  :: iES, iS, iFamily, nES, NodeIters, NodeErr
    REAL(DP) :: dY_Matter(2), dBeta_Matter(3), Beta(3), BetaNorm, CompSum
    REAL(DP) :: NodeEnergyChg, NodeLimFam, NodeLimExch(4)

    nES             = nE_G * nSpecies
    dY_Matter(1)    = U_FP(FamilyOffset + 1, iX)
    dY_Matter(2)    = U_FP(FamilyOffset + 2, iX)
    dBeta_Matter(1) = U_FP(MomentumOffset + 1, iX)
    dBeta_Matter(2) = U_FP(MomentumOffset + 2, iX)
    dBeta_Matter(3) = U_FP(MomentumOffset + 3, iX)

    Error                    = 1
    LastRecoverySteps        = 0
    MatterTransfer           = Zero
    Ye_Out                   = Zero
    Ym_Out                   = Zero
    Beta_Out                 = Zero
    E_Out                    = Zero
    CandidateLimitingMoments = Zero

    MatterTransfer(1:2) = dY_Matter
    MatterTransfer(4:6) = dBeta_Matter
    Ye_Out              = Ye_In - dY_Matter(1)
    Ym_Out              = Ym_In - dY_Matter(2)
    Beta                = V_In - dBeta_Matter
    Beta_Out            = Beta

    CompSum  = Ye_Out + Ym_Out
    BetaNorm = ComputeFluxNorm_Scalar( Beta )
    IF ( Ye_Out < Ye_Min .OR. Ye_Out > Ye_Max &
         .OR. Ym_Out < Ym_Min .OR. Ym_Out > Ym_Max &
         .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max ) RETURN
    IF ( .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) RETURN

    DO iES = 1, nES
      CALL RecoverPrimitiveNode &
        ( iX, iES, nE_G, DnuMax, Beta, BetaNorm, dBeta_Matter, MaxRecoveryIterations, &
          NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, NodeErr )
      LastRecoverySteps = LastRecoverySteps + NodeIters
      Error             = NodeErr
      IF ( Error /= 0 ) RETURN
      MatterTransfer(3) = MatterTransfer(3) + NodeEnergyChg
      IF ( NodeLimFam /= Zero ) THEN
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        CandidateLimitingMoments(iFamily) = CandidateLimitingMoments(iFamily) + NodeLimFam
        CandidateLimitingMoments(4:7)     = CandidateLimitingMoments(4:7)     + NodeLimExch
      END IF
    END DO

    E_Out = E_In - MatterTransfer(3) &
      + DOT_PRODUCT( V_In, dBeta_Matter ) - Half * DOT_PRODUCT( dBeta_Matter, dBeta_Matter )
    Error = 0
  END SUBROUTINE RecoverPrimitiveState

END MODULE TwoMoment_BalancedRecoveryModule_OrderV
