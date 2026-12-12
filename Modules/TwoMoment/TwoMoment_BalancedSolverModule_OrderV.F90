MODULE TwoMoment_BalancedSolverModule_OrderV

  ! Public facade and batch/point drivers for the conserved-variable,
  ! roundoff-balanced Order-V neutrino-matter collision solver
  ! (authoritative design sec:couplednative, sec:coupledmaterialresponse,
  ! sec:coupledandersonfinitebalance, sec:limitedincoming).
  !
  ! Ownership: re-exports the complete public balanced-solver interface and
  ! orchestrates BalancedBatch_* (GPU/CPU chunked iteration) and
  ! SolveNeutrinoMatterCoupling_Balanced_{Batch,Point}. Numerical stages are
  ! modularized across:
  !   - TwoMoment_BalancedStorageModule_OrderV   (workspace & point I/O)
  !   - TwoMoment_BalancedRecoveryModule_OrderV  (init, EOS/C2P, residual/accept)
  !   - TwoMoment_BalancedLeptonMapModule_OrderV (capped loss, lepton/momentum map)
  !   - TwoMoment_BalancedAndersonModule_OrderV  (constrained coupled Anderson)
  !
  ! Ordinary REAL(DP) arithmetic only; zero derivatives, zero hidden fallbacks,
  ! zero GOTO statements.

  USE KindModule, ONLY: &
    DP, Zero, One
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, &
    FlavorProcessIDOf, &
    iStage_EvalCoefficients, iStage_BalancedStage, &
    iReason_BudgetExhausted, iReason_CoefficientsFailed, &
    ComputeCollisionSources_ProcessDiag
  USE TwoMoment_CollisionCoefficientsModule, ONLY: &
    ComputeEmAbECIsoOpacities_Point, &
    ZeroCollisionMatrix_Pair, &
    PrepareConventionalRates_Point, &
    ComputeEquilibriumRatios_Node, &
    EvaluateConventionalScat_UpperPair, &
    EvaluateConventionalPair_Pair, &
    ComputeScatteringAndPairRates_Point, &
    ComputeLeptonicTableKernels_Point, &
    PrepareLeptonicTableCells_Point, &
    EvaluateLeptonicTableScat_UpperPair, &
    ComputeLeptonicDirectScatIMD_UpperPair, &
    ComputeLeptonicDirectLFELFC_Pair, &
    ComputeLeptonicDirectKernels_Point, &
    PrepareMuonEmAb2D_Point, &
    ComputeMuonEmAb2DOpacity_Node, &
    ComputeMuonEmAb2DReaction_Node, &
    CombineMuonEmAb2D_Point, &
    AssembleLeptonScat_UpperPair, &
    AssembleFlavorRates_Pair, &
    FinalizeNodeOpacities_Node, &
    AssembleCollisionRates_Point
  USE TwoMoment_BalancedStorageModule_OrderV
  USE TwoMoment_BalancedRecoveryModule_OrderV, ONLY: &
    InitializeBalancedPoints_Range, &
    RecoverStateAndEquilibrium_Range, &
    EvaluateResidualAndAcceptance_Range
  USE TwoMoment_BalancedLeptonMapModule_OrderV, ONLY: &
    UpdateRadiationMoments_Range, &
    UpdateLeptonAndMomentum_Range, &
    ComputeCappedRadiationLoss, &
    ComputeFlavorBounds_Point
  USE TwoMoment_BalancedAndersonModule_OrderV, ONLY: &
    AdvanceCoupledAnderson_Range

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: iWork_Updates, iWork_CoefficientEvaluations, iWork_TargetEvaluations
  PUBLIC :: iWork_RecoverySteps, iWork_CoefficientCalls, iWork_ForwardEOSEvaluations
  PUBLIC :: iWork_SourceEvaluations, iWork_ConservedMapSolves
  PUBLIC :: iWork_AdmissibilityProbes, iWork_AdmissibilityRejections, nWorkCounts
  PUBLIC :: iTime_Source, iTime_ConservedMap, iTime_Admissibility, iTime_Recovery, nWorkTimers
  PUBLIC :: EstimateBalancedSolverBytesPerPoint
  PUBLIC :: InitializeBalancedSolverStorage, FinalizeBalancedSolverStorage
  PUBLIC :: SetBalancedPointInput, SetBalancedNodeMoments
  PUBLIC :: GetBalancedPointResult, GetBalancedPointAcceptedResult
  PUBLIC :: GetBalancedPointFailureResult, GetBalancedNodeMoments
  PUBLIC :: GetBalancedPointProcessSource, GetBalancedPointProcessMoments
  PUBLIC :: GetBalancedPointDiagnostics
  PUBLIC :: BalancedBatch_InitializeAll, BalancedBatch_StepIteration
  PUBLIC :: BalancedBatch_FinalizeAll, BalancedBatch_MarkWallExceeded
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced_Batch
  PUBLIC :: SolveNeutrinoMatterCoupling_Balanced_Point
  PUBLIC :: ComputeCappedRadiationLoss

CONTAINS

  SUBROUTINE BalancedBatch_InitializeAll &
    ( nActive, dt, Cap, InteractionsEnabled, CollectProcessSources, &
      MaxUpdates, MaxRecoveryIterations )
    ! Initialize contiguous active chunk 1:nActive on GPU/CPU.
    INTEGER,  INTENT(in) :: nActive, MaxUpdates, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, Cap
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources

    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > nX_P_Mod ) RETURN
    CALL InitializeBalancedPoints_Range &
      ( 1, nActive, nE_G_Mod, nSpecies_Mod, dt, Cap, &
        InteractionsEnabled, CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
  END SUBROUTINE BalancedBatch_InitializeAll


  SUBROUTINE BalancedBatch_FinalizeAll( nActive, CollectProcessSources )
    ! Finalize all accepted points in 1:nActive (append within-stage limiting tallies
    ! on device; optional host-only per-process diagnostics on CPU builds).
    INTEGER, INTENT(in) :: nActive
    LOGICAL, INTENT(in) :: CollectProcessSources

    INTEGER :: nE_G, nS, nES, iX, iES, iC
#if defined(THORNADO_OMP_OL)
    INTEGER :: nTeams, nThreads
#endif

    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > nX_P_Mod ) RETURN
    nE_G = nE_G_Mod
    nS   = nSpecies_Mod
    nES  = nE_G * nS
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nActive * nES, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP PRIVATE( iC ) FIRSTPRIVATE( nActive, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) PRIVATE( iC ) FIRSTPRIVATE( nActive, nES )
#endif
    DO iX = 1, nActive
      DO iES = 1, nES
        IF ( PointStatus(iX) /= 2 ) CYCLE
        DO iC = 1, nConservedMoments
          dNF_Lim(iC,iES,iX) = dNF_Lim(iC,iES,iX) + dNF_Cap(iC,iES,iX)
        END DO
        IF ( iES == 1 ) THEN
          DO iC = 1, 7
            dLim_Moments(iC,iX) = dLim_Moments(iC,iX) + dLim_Cap(iC,iX)
          END DO
        END IF
      END DO
    END DO
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    IF ( CollectProcessSources .AND. HasDiagnostics ) THEN
      DO iX = 1, nActive
        IF ( PointStatus(iX) == 0 ) CYCLE
        CALL CollectProcessDiagnostics_Host( iX, nE_G, nS )
      END DO
    END IF
#endif
  END SUBROUTINE BalancedBatch_FinalizeAll


  SUBROUTINE BalancedBatch_MarkWallExceeded( nActive )
    ! Mark all still-active points in 1:nActive as budget-exhausted on device.
    INTEGER, INTENT(in) :: nActive

    INTEGER :: iX
#if defined(THORNADO_OMP_OL)
    INTEGER :: nTeams, nThreads
#endif

    IF ( .NOT. SolverInitialized .OR. nActive < 1 ) RETURN
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nActive, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR FIRSTPRIVATE( nActive )
#endif
    DO iX = 1, nActive
      IF ( PointStatus(iX) == 1 ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)      = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
      END IF
    END DO
  END SUBROUTINE BalancedBatch_MarkWallExceeded


  SUBROUTINE BalancedBatch_StepIteration &
    ( nActive, dt, Cap, Rtol, SourceTolerance, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, nStillActive )
    ! Execute one fixed-point iteration over contiguous chunk 1:nActive using
    ! small, flat split GPU kernels (keeping per-kernel CFG compact for AMDGPU/NVHPC
    ! LTO compilation) with ZERO host-device array transfers and a single scalar
    ! reduction on nStillActive.
    INTEGER,  INTENT(in)  :: nActive, MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: dt, Cap, Rtol, SourceTolerance
    REAL(DP), INTENT(in)  :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in)  :: CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,  INTENT(out) :: nStillActive

    INTEGER  :: nE_G, nS, nES, nUpperPairs, iX, iPair, iE1, iE2, iE3, iES, iN_E, iReaction, nNeedEval
    INTEGER  :: iDiagnosticPoint, iMuonPoint, StageErr, iRow, iCol, ErrReduce
    INTEGER  :: nPointPairs, iPointPair, nPointFlavors, iPointFlavor, iFlavor, iChiral
    INTEGER  :: nOverflow
    LOGICAL  :: NeedLogRatio, RowOverflow
    REAL(DP) :: BndScale, BndTerm, FlavorBoundLoc
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nTeamsPt, nThreadsPt, nTeamsNode, nThreadsNode, nTeamsPair, nThreadsPair
    INTEGER  :: nTeamsFull, nThreadsFull, nTeamsMuon, nThreadsMuon, nTeamsFlav, nThreadsFlav
#endif

    nStillActive = 0
    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > nX_P_Mod ) RETURN
    nE_G        = nE_G_Mod
    nS          = nSpecies_Mod
    nES         = nES_Mod
    nUpperPairs = ( nE_G * ( nE_G + 1 ) ) / 2

    ! --- Recover primitive state (if needed), EOS T(E) & potentials, discrete Dnu_0_Node ---
    CALL RecoverStateAndEquilibrium_Range &
      ( 1, nActive, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
        MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval )

    IF ( nNeedEval > 0 ) THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
#if defined(THORNADO_OMP_OL)
      CALL ComputeOffloadLaunchGeometry( nActive,                       nTeamsPt,   nThreadsPt )
      CALL ComputeOffloadLaunchGeometry( nActive * nES,                 nTeamsNode, nThreadsNode )
      CALL ComputeOffloadLaunchGeometry( nActive * nUpperPairs,         nTeamsPair, nThreadsPair )
      CALL ComputeOffloadLaunchGeometry( nActive * nE_G * nE_G,         nTeamsFull, nThreadsFull )
      CALL ComputeOffloadLaunchGeometry( nActive * nE_G * 3,            nTeamsMuon, nThreadsMuon )
      CALL ComputeOffloadLaunchGeometry( nActive * nFlavorChannels * 2, nTeamsFlav, nThreadsFlav )
#endif
      ! --- GPU Stage 1A: Zero 2D collision rate matrices and error scratch across all CUs ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) NUM_TEAMS(nTeamsFull) THREAD_LIMIT(nThreadsFull) &
      !$OMP PRIVATE( iDiagnosticPoint, iMuonPoint ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE( iDiagnosticPoint, iMuonPoint ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iE2 = 1, nE_G
          DO iE1 = 1, nE_G
            EnergyPairError(iE1,iE2,iX) = 0
            IF ( NeedEval(iX) /= 1 ) CYCLE
            iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
            iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
            CALL ZeroCollisionMatrix_Pair &
              ( iX, iE1, iE2, CollectProcessSources, ReuseMuon(iX), Enabled(:,iX), &
                ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
                PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
                FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
                TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
                TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX) )
          END DO
        END DO
      END DO

      ! --- GPU Stage 1B: EmAb/EC/Iso lookups + conventional aligned-table cell setup (SPMD per point) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iDiagnosticPoint, iMuonPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, CollectProcessSources )
#endif
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        CALL ComputeEmAbECIsoOpacities_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            T_old(iX), Ye_old(iX), CollectProcessSources, &
            ReuseNonMuon(iX), ReuseMuon(iX), &
            EmAbECIso(:,iX), Enabled(:,iX), Dnu_0_Node(:,iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr, SkipMatrixZero_Option=.TRUE. )
        IF ( StageErr == 0 ) THEN
          CALL PrepareConventionalRates_Point &
            ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), Log10T(iX), kT(iX), &
              HaveMuE(iX), HaveMuNP(iX), MuE(iX), MuN(iX), MuP(iX), Enabled(:,iX), StageErr )
        END IF
        StageError(iX) = StageErr
      END DO

      ! --- GPU Stage 1C: Per-node interior detailed-balance ratios across (iX, iES) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) NUM_TEAMS(nTeamsNode) THREAD_LIMIT(nThreadsNode) &
      !$OMP PRIVATE( NeedLogRatio, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, nES, nS )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) PRIVATE( NeedLogRatio, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, nES, nS )
#endif
      DO iX = 1, nActive
        DO iES = 1, nES
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) THEN
            NodeError(iES,iX) = 0
            CYCLE
          END IF
          NeedLogRatio = BoundMuon(iX) .AND. ( nS >= 4 ) .AND. Enabled(iProc_IMD,iX)
          CALL ComputeEquilibriumRatios_Node &
            ( iX, iES, Dnu_0_Node(iES,iX), OneMinusDnu_0(iES,iX), EqIsZero(iES,iX), &
              NeedLogRatio, StageErr )
          NodeError(iES,iX) = StageErr
        END DO
      END DO

      ! --- GPU Stage 1D: NNS and legacy NES upper-triangle evaluation & assembly ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) NUM_TEAMS(nTeamsPair) THREAD_LIMIT(nThreadsPair) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$OMP FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$ACC FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iPair = 1, nUpperPairs
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          CALL EvaluateConventionalScat_UpperPair &
            ( iX, iPair, CollectProcessSources, Enabled(:,iX), T(iX), W2_Node(:,iX), &
              Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), Sigma(:,iX), &
              ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
              TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
              SigmaByProc(:,:,iDiagnosticPoint), StageErr )
          IF ( StageErr /= 0 ) THEN
            iRow = MOD( iPair - 1, nE_G ) + 1
            iCol = ( iPair - 1 ) / nE_G + 1
            EnergyPairError(iRow,iCol,iX) = StageErr
          END IF
        END DO
      END DO

      ! --- GPU Stage 1E: Pair, NuPair, and Brem full-grid evaluation & assembly ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) NUM_TEAMS(nTeamsFull) THREAD_LIMIT(nThreadsFull) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iE2 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
            CALL EvaluateConventionalPair_Pair &
              ( iX, iE1, iE2, CollectProcessSources, Enabled(:,iX), W2_Node(:,iX), &
                Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
                PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
                TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), StageErr )
            IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE2,iX) == 0 ) THEN
              EnergyPairError(iE1,iE2,iX) = StageErr
            END IF
          END DO
        END DO
      END DO

      ! --- GPU Stage 1F: Table-backed general-lepton kernels (cell prep + 1D pair interpolation) ---
      IF ( RunLeptonTables ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
        !$OMP PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#endif
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL PrepareLeptonicTableCells_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO

        ! Explicit 1D loop over (iX, iPair) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
        nPointPairs = nActive * nUpperPairs
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPair) THREAD_LIMIT(nThreadsPair) &
        !$OMP PRIVATE( iX, iPair ) &
        !$OMP FIRSTPRIVATE( nPointPairs, nUpperPairs )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iPair ) &
        !$ACC FIRSTPRIVATE( nPointPairs, nUpperPairs )
#endif
        DO iPointPair = 1, nPointPairs
          iX    = ( iPointPair - 1 ) / nUpperPairs + 1
          iPair = iPointPair - ( iX - 1 ) * nUpperPairs
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL EvaluateLeptonicTableScat_UpperPair( iX, iPair )
        END DO
      END IF

      ! --- GPU Stage 1G: Direct on-the-fly leptonic kernels (upper-triangle NES/NMS/IMD + full-grid LFE/LFC) ---
      IF ( RunLeptonDirect ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) NUM_TEAMS(nTeamsPair) THREAD_LIMIT(nThreadsPair) &
        !$OMP FIRSTPRIVATE( nActive, nUpperPairs )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
        !$ACC FIRSTPRIVATE( nActive, nUpperPairs )
#endif
        DO iX = 1, nActive
          DO iPair = 1, nUpperPairs
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            CALL ComputeLeptonicDirectScatIMD_UpperPair &
              ( iX, iPair, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
                T_MeV(iX), MuE(iX), MuM(iX) )
          END DO
        END DO

#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) NUM_TEAMS(nTeamsFull) THREAD_LIMIT(nThreadsFull) &
        !$OMP PRIVATE( StageErr ) &
        !$OMP FIRSTPRIVATE( nActive, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE( StageErr ) &
        !$ACC FIRSTPRIVATE( nActive, nE_G )
#endif
        DO iX = 1, nActive
          DO iE3 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
              CALL ComputeLeptonicDirectLFELFC_Pair &
                ( iX, iE1, iE3, Enabled(:,iX), ReuseMuon(iX), &
                  T_MeV(iX), MuE(iX), MuM(iX), Dnu_0_Node(:,iX), StageErr )
              IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE3,iX) == 0 ) THEN
                EnergyPairError(iE1,iE3,iX) = StageErr
              END IF
            END DO
          END DO
        END DO
      END IF

      ! --- GPU Stage 1H: Method-2 2D muon EmAb (SPMD per-point prep + COLLAPSE(3) quadrature) ---
      IF ( RunMuonEmAb2D ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
        !$OMP PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( StageErr ) FIRSTPRIVATE( nActive )
#endif
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL PrepareMuonEmAb2D_Point &
            ( iX, EmAbECIso(2,iX), ReuseNonMuon(iX), D_old(iX), T(iX), &
              Ye(iX), Ym(iX), T_MeV(iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO

#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) NUM_TEAMS(nTeamsMuon) THREAD_LIMIT(nThreadsMuon) &
        !$OMP PRIVATE( StageErr ) &
        !$OMP FIRSTPRIVATE( nActive, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) PRIVATE( StageErr ) &
        !$ACC FIRSTPRIVATE( nActive, nE_G )
#endif
        DO iX = 1, nActive
          DO iN_E = 1, nE_G
            DO iReaction = 1, 3
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) THEN
                EnergyNodeError(iReaction,iN_E,iX) = 0
                CYCLE
              END IF
              CALL ComputeMuonEmAb2DReaction_Node &
                ( iX, iN_E, iReaction, EmAbECIso(2,iX), ReuseMuon(iX), &
                  T_MeV(iX), MuM(iX), MuN(iX), MuP(iX), StageErr )
              EnergyNodeError(iReaction,iN_E,iX) = StageErr
            END DO
          END DO
        END DO
      END IF

      ! --- GPU Stage 1I: Flat per-point pre-assembly error check, CombineMuonEmAb2D, and reset ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( StageErr, ErrReduce, iE1, iE3, iES, iN_E, iReaction ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, nES, RunMuonEmAb2D )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( StageErr, ErrReduce, iE1, iE3, iES, iN_E, iReaction ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, nES, RunMuonEmAb2D )
#endif
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        ErrReduce = 0
        DO iE3 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( EnergyPairError(iE1,iE3,iX) /= 0 ) ErrReduce = MAX( ErrReduce, EnergyPairError(iE1,iE3,iX) )
            EnergyPairError(iE1,iE3,iX) = 0
          END DO
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        ErrReduce = 0
        DO iES = 1, nES
          IF ( NodeError(iES,iX) /= 0 ) ErrReduce = MAX( ErrReduce, NodeError(iES,iX) )
          NodeError(iES,iX) = 0
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        IF ( RunMuonEmAb2D .AND. StageError(iX) == 0 ) THEN
          ErrReduce = 0
          DO iN_E = 1, nE_G
            DO iReaction = 1, 3
              IF ( EnergyNodeError(iReaction,iN_E,iX) /= 0 ) &
                ErrReduce = MAX( ErrReduce, EnergyNodeError(iReaction,iN_E,iX) )
            END DO
          END DO
          IF ( ErrReduce /= 0 ) THEN
            StageError(iX) = ErrReduce
          ELSE
            CALL CombineMuonEmAb2D_Point &
              ( iX, EmAbECIso(2,iX), ReuseMuon(iX), kT(iX), MuM(iX), MuN(iX), MuP(iX), StageErr )
            IF ( StageErr /= 0 ) StageError(iX) = StageErr
          END IF
        END IF
      END DO

      ! --- GPU Stage 1J: General NES and NMS scattering assembly across (iX, iPair) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) NUM_TEAMS(nTeamsPair) THREAD_LIMIT(nThreadsPair) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$OMP FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr, iRow, iCol ) &
      !$ACC FIRSTPRIVATE( nActive, nUpperPairs, nE_G, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iPair = 1, nUpperPairs
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          CALL AssembleLeptonScat_UpperPair &
            ( iX, iPair, CollectProcessSources, Enabled(:,iX), T(iX), W2_Node(:,iX), &
              Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
              ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
              TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), StageErr )
          IF ( StageErr /= 0 ) THEN
            iRow = MOD( iPair - 1, nE_G ) + 1
            iCol = ( iPair - 1 ) / nE_G + 1
            EnergyPairError(iRow,iCol,iX) = StageErr
          END IF
        END DO
      END DO

      ! --- GPU Stage 1K: LFE, LFC, IMD (standard/bounded) & TotalFlavScat assembly across (iX, iE2, iE1) ---
      IF ( nS >= 4 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) NUM_TEAMS(nTeamsFull) THREAD_LIMIT(nThreadsFull) &
        !$OMP PRIVATE( iMuonPoint, StageErr ) &
        !$OMP FIRSTPRIVATE( nActive, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
        !$ACC PRIVATE( iMuonPoint, StageErr ) &
        !$ACC FIRSTPRIVATE( nActive, nE_G )
#endif
        DO iX = 1, nActive
          DO iE2 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
              iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
              CALL AssembleFlavorRates_Pair &
                ( iX, iE1, iE2, D_old(iX), BoundMuon(iX), ActiveMatter(1,iX), ActiveMatter(2,iX), &
                  Enabled(:,iX), W2_Node(:,iX), Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
                  MuE(iX), MuM(iX), kT(iX), &
                  FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
                  TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), StageErr )
              IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE2,iX) == 0 ) THEN
                EnergyPairError(iE1,iE2,iX) = StageErr
              END IF
            END DO
          END DO
        END DO

        ! Precompute per-(iChiral, iFlavor, iX) flavor exchange upper bound once per
        ! coefficient evaluation using a flat deterministic loop over (iE1, iE2).
        ! Explicit 1D outer loop over (iX, iFlavor, iChiral) works around Cray CCE 20
        ! not collapsing multi-dimensional OpenMP offload loops under THORNADO_OMP_OL.
        nPointFlavors = nActive * nFlavorChannels * 2
        BndScale      = MERGE( HUGE( One ) / dt, HUGE( One ), dt > One )
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsFlav) THREAD_LIMIT(nThreadsFlav) &
        !$OMP PRIVATE( iX, iFlavor, iChiral, iMuonPoint, iE1, iE2, BndTerm, &
        !$OMP          FlavorBoundLoc, nOverflow, RowOverflow ) &
        !$OMP FIRSTPRIVATE( nPointFlavors, nE_G, dt, BndScale )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iFlavor, iChiral, iMuonPoint, iE1, iE2, BndTerm, &
        !$ACC          FlavorBoundLoc, nOverflow, RowOverflow ) &
        !$ACC FIRSTPRIVATE( nPointFlavors, nE_G, dt, BndScale )
#endif
        DO iPointFlavor = 1, nPointFlavors
          iX      = ( iPointFlavor - 1 ) / ( nFlavorChannels * 2 ) + 1
          iFlavor = MOD( ( iPointFlavor - 1 ) / 2, nFlavorChannels ) + 1
          iChiral = MOD( iPointFlavor - 1, 2 ) + 1
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iMuonPoint     = MERGE( iX, 1, nMuonPts > 1 )
          FlavorBoundLoc = Zero
          nOverflow      = 0
          IF ( Enabled(FlavorProcessIDOf(iFlavor),iX) ) THEN
            DO iE2 = 1, nE_G
              DO iE1 = 1, nE_G
                BndTerm = MAX( FlavorGain(iE1,iE2,iChiral,iFlavor,iMuonPoint), &
                               FlavorLoss(iE1,iE2,iChiral,iFlavor,iMuonPoint) )
                IF ( BndTerm == Zero ) CYCLE
                IF ( BndTerm > BndScale ) THEN
                  nOverflow = nOverflow + 1
                ELSE
                  FlavorBoundLoc = FlavorBoundLoc + dt * BndTerm
                END IF
              END DO
            END DO
          END IF
          RowOverflow = ( nOverflow > 0 )
          FlavorBound_Cached(iChiral,iFlavor,iMuonPoint)    = FlavorBoundLoc
          FlavorOverflow_Cached(iChiral,iFlavor,iMuonPoint) = RowOverflow
        END DO
      END IF

      ! --- GPU Stage 1L: Per-node muon EmAb copy/bounding and NES/NMS diagonal Sigma ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) NUM_TEAMS(nTeamsNode) THREAD_LIMIT(nThreadsNode) &
      !$OMP PRIVATE( iDiagnosticPoint, StageErr ) &
      !$OMP FIRSTPRIVATE( nActive, nES, CollectProcessSources )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iDiagnosticPoint, StageErr ) &
      !$ACC FIRSTPRIVATE( nActive, nES, CollectProcessSources )
#endif
      DO iX = 1, nActive
        DO iES = 1, nES
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          CALL FinalizeNodeOpacities_Node &
            ( iX, iES, BoundMuon(iX), CollectProcessSources, &
              EmAbECIso(:,iX), Enabled(:,iX), &
              Dnu_0_Node(iES,iX), OneMinusDnu_0(iES,iX), Log_F0(iES,iX), Log_OneMinusF0(iES,iX), &
              Chi(iES,iX), Sigma(iES,iX), SigmaByProc(:,:,iDiagnosticPoint), StageErr )
          NodeError(iES,iX) = StageErr
        END DO
      END DO

      ! --- GPU Stage 1M: Flat per-point finalize of rate-assembly status and metadata ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( ErrReduce, iE1, iE3, iES ) &
      !$OMP FIRSTPRIVATE( nActive, nE_G, nES, nS )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( ErrReduce, iE1, iE3, iES ) &
      !$ACC FIRSTPRIVATE( nActive, nE_G, nES, nS )
#endif
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        ErrReduce = 0
        DO iE3 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( EnergyPairError(iE1,iE3,iX) /= 0 ) ErrReduce = MAX( ErrReduce, EnergyPairError(iE1,iE3,iX) )
          END DO
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        ErrReduce = 0
        DO iES = 1, nES
          IF ( NodeError(iES,iX) /= 0 ) ErrReduce = MAX( ErrReduce, NodeError(iES,iX) )
        END DO
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce

        IF ( StageError(iX) == 0 .AND. BoundMuon(iX) .AND. nS >= 4 .AND. kT(iX) <= Zero ) THEN
          StageError(iX) = 1
        END IF

        IF ( StageError(iX) /= 0 ) THEN
          StatusCode(iX)  = StageError(iX)
          StageCode(iX)   = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
        ELSE
          PreserveIMDProd(iX) = BoundMuon(iX)
          HasAnyScat(iX)      = Enabled(iProc_NNS,iX) .OR. Enabled(iProc_NES,iX) .OR. Enabled(iProc_NMS,iX)
          HasAnyPair(iX)      = Enabled(iProc_Pair,iX) .OR. Enabled(iProc_NuPair,iX) .OR. Enabled(iProc_Brem,iX)
          HasAnyFlavScat(iX)  = ( nS >= 4 ) .AND. ( Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) )
          HasCombined(iX)     = .TRUE.
          RatesReady(iX)      = .TRUE.
          ActualCoeffs(iX)    = .TRUE.
          ValuesReady(iX)     = .TRUE.
          LastCoeffT(iX)      = T(iX)
          LastCoeffYe(iX)     = Ye(iX)
          LastCoeffYm(iX)     = Ym(iX)
          LastCoeffYp(iX)     = Ye(iX) + Ym(iX)
          LastCoeffMuM(iX)    = MuM(iX)
          LastHaveMuM(iX)     = HaveMuM(iX)
          HaveCoeffState(iX)  = .TRUE.
        END IF
      END DO
#else
      ! --- CPU path: direct point-local evaluation ---
      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        CALL ComputeEmAbECIsoOpacities_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            T_old(iX), Ye_old(iX), CollectProcessSources, &
            ReuseNonMuon(iX), ReuseMuon(iX), &
            EmAbECIso(:,iX), Enabled(:,iX), Dnu_0_Node(:,iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr )
        StageError(iX) = StageErr
      END DO

      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        CALL ComputeScatteringAndPairRates_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            CollectProcessSources, Enabled(:,iX), W2_Node(:,iX), &
            Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
            kT(iX), Log10T(iX), &
            HaveMuE(iX), HaveMuNP(iX), &
            MuE(iX), MuN(iX), MuP(iX), &
            Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr )
        IF ( StageErr /= 0 ) StageError(iX) = StageErr
      END DO

      IF ( RunLeptonTables ) THEN
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL ComputeLeptonicTableKernels_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO
      END IF

      IF ( RunLeptonDirect ) THEN
        DO iX = 1, nActive
          DO iPair = 1, nUpperPairs
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            CALL ComputeLeptonicDirectScatIMD_UpperPair &
              ( iX, iPair, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
                T_MeV(iX), MuE(iX), MuM(iX) )
          END DO
        END DO

        DO iX = 1, nActive
          DO iE3 = 1, nE_G
            DO iE1 = 1, nE_G
              IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
              CALL ComputeLeptonicDirectLFELFC_Pair &
                ( iX, iE1, iE3, Enabled(:,iX), ReuseMuon(iX), &
                  T_MeV(iX), MuE(iX), MuM(iX), Dnu_0_Node(:,iX), StageErr )
              IF ( StageErr /= 0 ) StageError(iX) = StageErr
            END DO
          END DO
        END DO
      END IF

      IF ( RunMuonEmAb2D ) THEN
        DO iX = 1, nActive
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          CALL PrepareMuonEmAb2D_Point &
            ( iX, EmAbECIso(2,iX), ReuseNonMuon(iX), D_old(iX), T(iX), &
              Ye(iX), Ym(iX), T_MeV(iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END DO

        DO iX = 1, nActive
          DO iN_E = 1, nE_G
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            CALL ComputeMuonEmAb2DOpacity_Node &
              ( iX, iN_E, EmAbECIso(2,iX), ReuseMuon(iX), kT(iX), T_MeV(iX), &
                MuM(iX), MuN(iX), MuP(iX), StageErr )
            IF ( StageErr /= 0 ) StageError(iX) = StageErr
          END DO
        END DO
      END IF

      DO iX = 1, nActive
        IF ( NeedEval(iX) /= 1 ) CYCLE
        IF ( StageError(iX) /= 0 ) THEN
          StatusCode(iX)  = StageError(iX)
          StageCode(iX)   = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
          CYCLE
        END IF
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        CALL AssembleCollisionRates_Point &
          ( iX, D_old(iX), T(iX), BoundMuon(iX), CollectProcessSources, &
            ActiveMatter(1,iX), ActiveMatter(2,iX), &
            EmAbECIso(:,iX), Enabled(:,iX), W2_Node(:,iX), &
            Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), Log_F0(:,iX), &
              Log_OneMinusF0(:,iX), &
            EqIsZero(:,iX), &
            MuE(iX), MuM(iX), kT(iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), &
            SigmaByProc(:,:,iDiagnosticPoint), &
            PreserveIMDProd(iX), HasCombined(iX), &
            HasAnyScat(iX), HasAnyPair(iX), HasAnyFlavScat(iX), &
            RatesReady(iX), ActualCoeffs(iX), ValuesReady(iX), StageErr )
        IF ( StageErr /= 0 ) THEN
          StatusCode(iX)  = StageErr
          StageCode(iX)   = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
        ELSE
          IF ( nS >= 4 ) CALL ComputeFlavorBounds_Point( iX, nE_G, dt )
          LastCoeffT(iX)     = T(iX)
          LastCoeffYe(iX)    = Ye(iX)
          LastCoeffYm(iX)    = Ym(iX)
          LastCoeffYp(iX)    = Ye(iX) + Ym(iX)
          LastCoeffMuM(iX)   = MuM(iX)
          LastHaveMuM(iX)    = HaveMuM(iX)
          HaveCoeffState(iX) = .TRUE.
        END IF
      END DO
#endif
    END IF

    ! --- Collision sources, residual, acceptance check + scalar active count ---
    CALL EvaluateResidualAndAcceptance_Range &
      ( 1, nActive, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    IF ( nStillActive == 0 ) RETURN

    ! --- Capped radiation loss + species number-moment correction ---
    CALL UpdateRadiationMoments_Range( 1, nActive, nE_G, nS, dt, Cap )

    ! --- Piecewise-affine lepton exchange + finite momentum balance ---
    CALL UpdateLeptonAndMomentum_Range( 1, nActive, nE_G, nS, dt, Cap )

    ! --- Unified single-C2P constrained Anderson advance ---
    CALL AdvanceCoupledAnderson_Range &
      ( 1, nActive, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
        V_Max, MaxRecoveryIterations )
  END SUBROUTINE BalancedBatch_StepIteration


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Batch &
    ( nX_B, dt, Cap, Rtol, SourceTolerance, &
      T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      InteractionsEnabled, CollectProcessSources, &
      RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, MaxWallTime )
    ! Standalone batch driver for the conserved-variable balanced Anderson solver
    ! (authoritative design sec:couplednative). Used by SandBox replay harnesses;
    ! production GPU runs call BalancedBatch_* directly in fixed-size chunks.
    INTEGER,  INTENT(in) :: nX_B
    REAL(DP), INTENT(in) :: dt, Cap, Rtol, SourceTolerance
    REAL(DP), INTENT(in) :: T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in) :: InteractionsEnabled, CollectProcessSources
    LOGICAL,  INTENT(in) :: RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,  INTENT(in) :: MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: MaxWallTime

    INTEGER        :: iX, iIter, nStillActive
    INTEGER(INT64) :: StartTick, TickRate, CurTick

    IF ( .NOT. SolverInitialized .OR. nX_B < 1 .OR. nX_B > nX_P_Mod ) RETURN
    CALL SYSTEM_CLOCK( StartTick, TickRate )

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    CALL BalancedBatch_InitializeAll &
      ( nX_B, dt, Cap, InteractionsEnabled, CollectProcessSources, &
        MaxUpdates, MaxRecoveryIterations )

    DO iIter = 0, MaxUpdates
      CALL BalancedBatch_StepIteration &
        ( nX_B, dt, Cap, Rtol, SourceTolerance, &
          Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
          MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, nStillActive )
      IF ( nStillActive == 0 ) EXIT

      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          CALL BalancedBatch_MarkWallExceeded( nX_B )
          EXIT
        END IF
      END IF
    END DO

    CALL BalancedBatch_FinalizeAll( nX_B, CollectProcessSources )
#else
    ! --- CPU cache-resident execution: one OpenMP loop over points calling the exact same stages ---
#if defined(THORNADO_OMP)
    !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)
#endif
    DO iX = 1, nX_B
      CALL SolveNeutrinoMatterCoupling_Balanced_Point &
        ( iX, dt, Cap, Rtol, SourceTolerance, &
          T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          InteractionsEnabled, CollectProcessSources, &
          RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
          MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, &
          MaxWallTime, StartTick, TickRate )
    END DO
#endif
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Batch


  SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Point &
    ( iX, dt, Cap, Rtol, SourceTolerance, &
      T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      InteractionsEnabled, CollectProcessSources, &
      RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, &
      MaxWallTime, StartTick, TickRate )
    ! Host-CPU cache-resident single-point driver calling the exact same staged
    ! routines as BalancedBatch_StepIteration. Enables thread-local point reuse
    ! (1 point/thread) across a single OpenMP loop over all spatial points
    ! with zero micro-batch barriers and minimal cache footprint.
    INTEGER,        INTENT(in) :: iX
    REAL(DP),       INTENT(in) :: dt, Cap, Rtol, SourceTolerance
    REAL(DP),       INTENT(in) :: T_Min, T_Max, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,        INTENT(in) :: InteractionsEnabled, CollectProcessSources
    LOGICAL,        INTENT(in) :: RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,        INTENT(in) :: MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP),       INTENT(in) :: MaxWallTime
    INTEGER(INT64), INTENT(in) :: StartTick, TickRate

    INTEGER        :: nE_G, nS, iIter, iN_E, iDiagnosticPoint, iMuonPoint, StageErr
    INTEGER        :: nNeedEvalLoc, nStillActiveLoc
    INTEGER(INT64) :: CurTick

    IF ( .NOT. SolverInitialized .OR. iX < 1 .OR. iX > nX_P_Mod ) RETURN
    IF ( PointStatus(iX) /= 1 ) RETURN
    nE_G = nE_G_Mod
    nS   = nSpecies_Mod

    CALL InitializeBalancedPoints_Range &
      ( iX, iX, nE_G, nS, dt, Cap, InteractionsEnabled, CollectProcessSources, &
        MaxUpdates, MaxRecoveryIterations )

    iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
    iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
    DO iIter = 0, MaxUpdates
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL RecoverStateAndEquilibrium_Range &
        ( iX, iX, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEvalLoc )
      IF ( PointStatus(iX) /= 1 ) EXIT

      IF ( NeedEval(iX) == 1 ) THEN
        CALL ComputeEmAbECIsoOpacities_Point &
          ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
            T_old(iX), Ye_old(iX), CollectProcessSources, &
            ReuseNonMuon(iX), ReuseMuon(iX), &
            EmAbECIso(:,iX), Enabled(:,iX), Dnu_0_Node(:,iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            SigmaByProc(:,:,iDiagnosticPoint), StageErr )
        StageError(iX) = StageErr

        IF ( StageError(iX) == 0 ) THEN
          CALL ComputeScatteringAndPairRates_Point &
            ( iX, D_old(iX), T(iX), Ye(iX), Ym(iX), &
              CollectProcessSources, Enabled(:,iX), W2_Node(:,iX), &
              Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), EqIsZero(:,iX), &
              kT(iX), Log10T(iX), &
              HaveMuE(iX), HaveMuNP(iX), &
              MuE(iX), MuN(iX), MuP(iX), &
              Sigma(:,iX), &
              ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
              PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
              TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
              TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
              SigmaByProc(:,:,iDiagnosticPoint), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END IF

        IF ( RunLeptonTables .AND. StageError(iX) == 0 ) THEN
          CALL ComputeLeptonicTableKernels_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END IF

        IF ( RunLeptonDirect .AND. StageError(iX) == 0 ) THEN
          CALL ComputeLeptonicDirectKernels_Point &
            ( iX, Enabled(:,iX), ReuseNonMuon(iX), ReuseMuon(iX), &
              T_MeV(iX), MuE(iX), MuM(iX), &
              Dnu_0_Node(:,iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
        END IF

        IF ( RunMuonEmAb2D .AND. StageError(iX) == 0 ) THEN
          CALL PrepareMuonEmAb2D_Point &
            ( iX, EmAbECIso(2,iX), ReuseNonMuon(iX), D_old(iX), T(iX), &
              Ye(iX), Ym(iX), T_MeV(iX), StageErr )
          IF ( StageErr /= 0 ) StageError(iX) = StageErr
          IF ( StageError(iX) == 0 .AND. EmAbECIso(2,iX) .AND. .NOT. ReuseMuon(iX) ) THEN
            DO iN_E = 1, nE_G
              CALL ComputeMuonEmAb2DOpacity_Node &
                ( iX, iN_E, .TRUE., .FALSE., kT(iX), T_MeV(iX), &
                  MuM(iX), MuN(iX), MuP(iX), StageErr )
              IF ( StageErr /= 0 ) THEN
                StageError(iX) = StageErr
                EXIT
              END IF
            END DO
          END IF
        END IF

        IF ( StageError(iX) /= 0 ) THEN
          StatusCode(iX)  = StageError(iX)
          StageCode(iX)      = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
          EXIT
        END IF

        CALL AssembleCollisionRates_Point &
          ( iX, D_old(iX), T(iX), BoundMuon(iX), CollectProcessSources, &
            ActiveMatter(1,iX), ActiveMatter(2,iX), &
            EmAbECIso(:,iX), Enabled(:,iX), W2_Node(:,iX), &
            Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), Log_F0(:,iX), &
              Log_OneMinusF0(:,iX), &
            EqIsZero(:,iX), &
            MuE(iX), MuM(iX), kT(iX), &
            Chi(:,iX), Sigma(:,iX), &
            ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
            PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
            FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
            TotalScatGain(:,:,:,iX), TotalScatLoss(:,:,:,iX), &
            TotalPairGain(:,:,:,iX), TotalPairLoss(:,:,:,iX), &
            TotalFlavScatGain(:,:,:,iMuonPoint), TotalFlavScatLoss(:,:,:,iMuonPoint), &
            SigmaByProc(:,:,iDiagnosticPoint), &
            PreserveIMDProd(iX), HasCombined(iX), &
            HasAnyScat(iX), HasAnyPair(iX), HasAnyFlavScat(iX), &
            RatesReady(iX), ActualCoeffs(iX), ValuesReady(iX), StageErr )
        IF ( StageErr /= 0 ) THEN
          StatusCode(iX)  = StageErr
          StageCode(iX)      = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_CoefficientsFailed
          PointStatus(iX) = -1
          EXIT
        END IF
        IF ( nS >= 4 ) CALL ComputeFlavorBounds_Point( iX, nE_G, dt )
        LastCoeffT(iX)     = T(iX)
        LastCoeffYe(iX)    = Ye(iX)
        LastCoeffYm(iX)    = Ym(iX)
        LastCoeffYp(iX)    = Ye(iX) + Ym(iX)
        LastCoeffMuM(iX)   = MuM(iX)
        LastHaveMuM(iX)    = HaveMuM(iX)
        HaveCoeffState(iX) = .TRUE.
      END IF

      CALL EvaluateResidualAndAcceptance_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActiveLoc )
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL UpdateRadiationMoments_Range( iX, iX, nE_G, nS, dt, Cap )
      IF ( PointStatus(iX) /= 1 ) EXIT
      CALL UpdateLeptonAndMomentum_Range( iX, iX, nE_G, nS, dt, Cap )
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL AdvanceCoupledAnderson_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
          V_Max, MaxRecoveryIterations )
      IF ( PointStatus(iX) /= 1 ) EXIT

      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          StatusCode(iX)  = 7
          StageCode(iX)      = iStage_BalancedStage
          ReasonCode(iX)  = iReason_BudgetExhausted
          PointStatus(iX) = -1
          EXIT
        END IF
      END IF
    END DO

    CALL FinalizeBalancedPoint( iX, nE_G, nS, CollectProcessSources )
  END SUBROUTINE SolveNeutrinoMatterCoupling_Balanced_Point


  SUBROUTINE CollectProcessDiagnostics_Host( iX, nE_G, nSpecies )
    ! Host-only optional per-process diagnostic source collection (CollectProcessSources=.TRUE.).
    INTEGER, INTENT(in) :: iX, nE_G, nSpecies

    INTEGER :: iDiagnosticPoint, iMuonPoint, Error

    IF ( .NOT. HasDiagnostics ) RETURN
    iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
    iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
    SourceByProc(:,:,iDiagnosticPoint)           = Zero
    SpecSrcByProc(:,:,:,iDiagnosticPoint) = Zero
    IF ( RatesReady(iX) .AND. ValuesReady(iX) ) THEN
      CALL ComputeCollisionSources_ProcessDiag &
        ( nE_G, nSpecies, Enabled(:,iX), W2_Node(:,iX), W3_Node(:,iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), dDnu_Eq(:,iX), Inu(:,:,iX), &
          Dnu(:,iX), OneMinusDnu(:,iX), &
          Chi(:,iX), Sigma(:,iX), &
          ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
          PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
          FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
          SigmaByProc(:,:,iDiagnosticPoint), &
          SourceByProc(:,:,iDiagnosticPoint), &
          SpecSrcByProc(:,:,:,iDiagnosticPoint), Error )
    END IF
  END SUBROUTINE CollectProcessDiagnostics_Host


  SUBROUTINE FinalizeBalancedPoint( iX, nE_G, nSpecies, CollectProcessSources )
    ! Finalize a single point: append within-stage radiation limiting increments
    ! and (on host only) collect optional per-process diagnostics.
    INTEGER, INTENT(in) :: iX, nE_G, nSpecies
    LOGICAL, INTENT(in) :: CollectProcessSources

    IF ( CollectProcessSources .AND. HasDiagnostics ) THEN
      CALL CollectProcessDiagnostics_Host( iX, nE_G, nSpecies )
    END IF

    IF ( PointStatus(iX) == 2 ) THEN
      dNF_Lim(:,:,iX) = dNF_Lim(:,:,iX) + dNF_Cap(:,:,iX)
      dLim_Moments(:,iX)       = dLim_Moments(:,iX) + dLim_Cap(:,iX)
    END IF
  END SUBROUTINE FinalizeBalancedPoint

END MODULE TwoMoment_BalancedSolverModule_OrderV
