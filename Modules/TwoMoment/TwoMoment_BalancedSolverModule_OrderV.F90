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
  !   - TwoMoment_BalancedWorkspaceModule_OrderV  (workspace & point I/O)
  !   - TwoMoment_BalancedOpacitiesModule_OrderV  (potentials, Dnu_0, opacities)
  !   - TwoMoment_BalancedCollisionModule_OrderV  (init, EOS/C2P, sources/accept)
  !   - TwoMoment_BalancedStepModule_OrderV       (radiation/lepton map & Anderson)
  !
  ! Ordinary REAL(DP) arithmetic only; zero derivatives, zero hidden fallbacks,
  ! zero GOTO statements.

  USE KindModule, ONLY: &
    DP, Zero, One
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    InitializeBalancedPoints_Range, &
    RecoverStateAndEquilibrium_Range, &
    EvaluateResidualAndAcceptance_Range, &
    ComputeCollisionSources_ProcessDiag
  USE TwoMoment_BalancedWorkspaceModule_OrderV
  USE TwoMoment_BalancedOpacitiesModule_OrderV, ONLY: &
    ComputeCollisionOpacities_Range
  USE TwoMoment_BalancedStepModule_OrderV, ONLY: &
    AdvanceBalancedStep_Range, &
    ComputeCappedRadiationLoss

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: iWork_Updates, iWork_CoefficientEvaluations, iWork_TargetEvaluations
  PUBLIC :: iWork_RecoverySteps, iWork_CoefficientCalls, iWork_ForwardEOSEvaluations
  PUBLIC :: iWork_SourceEvaluations, iWork_ConservedMapSolves
  PUBLIC :: iWork_AdmissibilityProbes, iWork_AdmissibilityRejections, nWorkCounts
  PUBLIC :: iTime_Source, iTime_ConservedMap, iTime_Admissibility, iTime_Recovery, nWorkTimers
  PUBLIC :: EstimateBalancedWorkspaceBytesPerPoint
  PUBLIC :: InitializeBalancedWorkspace, FinalizeBalancedWorkspace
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

    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > Workspace_nX_P ) RETURN
    ChunkUseActiveCompact = .FALSE.
    ChunkActiveCount      = nActive
    CALL InitializeBalancedPoints_Range &
      ( 1, nActive, Workspace_nE_G, Workspace_nSpecies, dt, Cap, &
        InteractionsEnabled, CollectProcessSources, MaxUpdates, MaxRecoveryIterations )
  END SUBROUTINE BalancedBatch_InitializeAll


  SUBROUTINE BalancedBatch_FinalizeAll( nActive, CollectProcessSources )
    ! Finalize all accepted points in 1:nActive (append within-stage limiting tallies
    ! on device; optional host-only per-process diagnostics on CPU builds).
    INTEGER, INTENT(in) :: nActive
    LOGICAL, INTENT(in) :: CollectProcessSources

    INTEGER :: nE_G, nS, nES, iX, iES, iC

    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > Workspace_nX_P ) RETURN
    nE_G = Workspace_nE_G
    nS   = Workspace_nSpecies
    nES  = nE_G * nS
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( iC ) FIRSTPRIVATE( nActive, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) PRIVATE( iC ) FIRSTPRIVATE( nActive, nES )
#endif
    DO iX = 1, nActive
      DO iES = 1, nES
        IF ( PointStatus(iX) /= 2 ) CYCLE
        DO iC = 1, nConservedMoments
          dNF_EntryLimit(iC,iES,iX) = dNF_EntryLimit(iC,iES,iX) + dNF_Cap(iC,iES,iX)
        END DO
        IF ( iES == 1 ) THEN
          DO iC = 1, 7
            dLim_Moments(iC,iX) = dLim_Moments(iC,iX) + dLim_Cap(iC,iX)
          END DO
        END IF
      END DO
    END DO
    IF ( CollectProcessSources .AND. HasDiagnostics ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE FROM( PointStatus(1:nActive), StatusCode(1:nActive), StageCode(1:nActive), &
      !$OMP                     ReasonCode(1:nActive), WorkCounts(:,1:nActive), &
      !$OMP                     RatesReady(1:nActive), ValuesReady(1:nActive), &
      !$OMP                     Enabled(:,1:nActive), W2_Node(:,1:nActive), W3_Node(:,1:nActive), &
      !$OMP                     Dnu_0_Node(:,1:nActive), OneMinusDnu_0(:,1:nActive), dDnu_Eq(:,1:nActive), &
      !$OMP                     Inu(:,:,1:nActive), Dnu(:,1:nActive), OneMinusDnu(:,1:nActive), &
      !$OMP                     Chi(:,1:nActive), Sigma(:,1:nActive), &
      !$OMP                     ScatGain(:,:,:,:,1:nActive), ScatLoss(:,:,:,:,1:nActive), &
      !$OMP                     PairGain(:,:,:,:,1:nActive), PairLoss(:,:,:,:,1:nActive), &
      !$OMP                     FlavorGain, FlavorLoss, OpacityByProcess(:,:,1:nActive), &
      !$OMP                     T(1:nActive), Ye(1:nActive), Ym(1:nActive), E(1:nActive), &
      !$OMP                     V(:,1:nActive), dMatterExchange(:,1:nActive), dLim_Moments(:,1:nActive), &
      !$OMP                     InitRadNorm(:,1:nActive), FirstRadScale(:,1:nActive), &
      !$OMP                     FamilySource(:,1:nActive), SpeciesScale(:,1:nActive), &
      !$OMP                     RadResNorm(:,:,1:nActive), RadiationTest(:,:,1:nActive), &
      !$OMP                     ConservationRes(:,1:nActive), ConservationInv(:,1:nActive), ConservationTest(:,1:nActive), &
      !$OMP                     SourceRes(:,1:nActive), SourceResScale(:,1:nActive), SourceTest(:,1:nActive) )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE HOST( PointStatus(1:nActive), StatusCode(1:nActive), StageCode(1:nActive), &
      !$ACC              ReasonCode(1:nActive), WorkCounts(:,1:nActive), &
      !$ACC              RatesReady(1:nActive), ValuesReady(1:nActive), &
      !$ACC              Enabled(:,1:nActive), W2_Node(:,1:nActive), W3_Node(:,1:nActive), &
      !$ACC              Dnu_0_Node(:,1:nActive), OneMinusDnu_0(:,1:nActive), dDnu_Eq(:,1:nActive), &
      !$ACC              Inu(:,:,1:nActive), Dnu(:,1:nActive), OneMinusDnu(:,1:nActive), &
      !$ACC              Chi(:,1:nActive), Sigma(:,1:nActive), &
      !$ACC              ScatGain(:,:,:,:,1:nActive), ScatLoss(:,:,:,:,1:nActive), &
      !$ACC              PairGain(:,:,:,:,1:nActive), PairLoss(:,:,:,:,1:nActive), &
      !$ACC              FlavorGain, FlavorLoss, OpacityByProcess(:,:,1:nActive), &
      !$ACC              T(1:nActive), Ye(1:nActive), Ym(1:nActive), E(1:nActive), &
      !$ACC              V(:,1:nActive), dMatterExchange(:,1:nActive), dLim_Moments(:,1:nActive), &
      !$ACC              InitRadNorm(:,1:nActive), FirstRadScale(:,1:nActive), &
      !$ACC              FamilySource(:,1:nActive), SpeciesScale(:,1:nActive), &
      !$ACC              RadResNorm(:,:,1:nActive), RadiationTest(:,:,1:nActive), &
      !$ACC              ConservationRes(:,1:nActive), ConservationInv(:,1:nActive), ConservationTest(:,1:nActive), &
      !$ACC              SourceRes(:,1:nActive), SourceResScale(:,1:nActive), SourceTest(:,1:nActive) )
#endif
      DO iX = 1, nActive
        IF ( PointStatus(iX) == 0 ) CYCLE
        CALL CollectProcessDiagnostics_Host( iX, nE_G, nS )
      END DO
    END IF
  END SUBROUTINE BalancedBatch_FinalizeAll


  SUBROUTINE BalancedBatch_MarkWallExceeded( nActive )
    ! Mark all still-active points in 1:nActive as budget-exhausted on device.
    INTEGER, INTENT(in) :: nActive

    INTEGER :: iX
#if defined(THORNADO_OMP_OL)
    INTEGER :: nChunkPt, nTeamsPt
#endif

    IF ( .NOT. SolverInitialized .OR. nActive < 1 ) RETURN
#if defined(THORNADO_OMP_OL)
    nChunkPt = ComputeOMPTeamChunkSize( nActive )
    nTeamsPt = ComputeOMPTeamCount( nActive, nChunkPt )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) FIRSTPRIVATE( nActive )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR FIRSTPRIVATE( nActive )
#endif
    DO iX = 1, nActive
      IF ( PointStatus(iX) == 1 ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
      END IF
    END DO
  END SUBROUTINE BalancedBatch_MarkWallExceeded


  SUBROUTINE BalancedBatch_StepIteration &
    ( nActive, dt, Cap, Rtol, SourceTolerance, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, nStillActive, &
      SkipColdRecovery_Option, IsFirstIteration_Option )
    ! Execute one fixed-point iteration over contiguous chunk 1:nActive using
    ! flat GPU/CPU kernels with ZERO host-device array transfers and minimal
    ! scalar reductions.
    INTEGER,  INTENT(in)  :: nActive, MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations
    REAL(DP), INTENT(in)  :: dt, Cap, Rtol, SourceTolerance
    REAL(DP), INTENT(in)  :: Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in)  :: CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,  INTENT(out) :: nStillActive
    LOGICAL,  INTENT(in), OPTIONAL :: SkipColdRecovery_Option, IsFirstIteration_Option

    INTEGER :: nE_G, nS, nNeedEval, nNeedMuonEval
    LOGICAL :: SkipColdRecovery, IsFirstIteration

    nStillActive     = 0
    SkipColdRecovery = .FALSE.
    IsFirstIteration = .FALSE.
    IF ( PRESENT( SkipColdRecovery_Option ) ) SkipColdRecovery = SkipColdRecovery_Option
    IF ( PRESENT( IsFirstIteration_Option ) ) IsFirstIteration = IsFirstIteration_Option
    IF ( .NOT. SolverInitialized .OR. nActive < 1 .OR. nActive > Workspace_nX_P ) RETURN
    nE_G = Workspace_nE_G
    nS   = Workspace_nSpecies

    ! --- Recover primitive state (if needed), EOS T(E) & potentials, discrete Dnu_0_Node ---
    CALL RecoverStateAndEquilibrium_Range &
      ( 1, nActive, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
        MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEval, &
        SkipColdRecovery_Option = SkipColdRecovery, nNeedMuonEval_Option = nNeedMuonEval )

    ! --- Evaluate EmAb/EC/Iso, scattering, pair, leptonic, muon-2D, and flavor rates ---
    IF ( nNeedEval > 0 ) THEN
      CALL ComputeCollisionOpacities_Range &
        ( 1, nActive, dt, CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
          nNeedEval_Option = nNeedEval, nNeedMuonEval_Option = nNeedMuonEval )
    END IF

    ! --- Collision sources, residual, acceptance check + scalar active count ---
    CALL EvaluateResidualAndAcceptance_Range &
      ( 1, nActive, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActive )
    IF ( nStillActive == 0 ) RETURN

    ! Compact remaining active spatial indices on device whenever the active
    ! count drops so straggler-tail iterations launch only over live points.
    IF ( nActive > 1 .AND. nStillActive < ChunkActiveCount ) THEN
      CALL BuildActivePointList_Range( 1, nActive, nStillActive )
    END IF

    ! --- Capped radiation loss, lepton/momentum map & constrained Anderson advance ---
    CALL AdvanceBalancedStep_Range &
      ( 1, nActive, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
        V_Max, MaxRecoveryIterations, SkipAnderson_Option = IsFirstIteration )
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

    INTEGER(INT64) :: StartTick, TickRate
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    INTEGER        :: iIter, nStillActive
    INTEGER(INT64) :: CurTick
#else
    INTEGER        :: iX
#endif

    IF ( .NOT. SolverInitialized .OR. nX_B < 1 .OR. nX_B > Workspace_nX_P ) RETURN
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
          MaxUpdates, MaxCoefficientEvaluations, MaxRecoveryIterations, nStillActive, &
          SkipColdRecovery_Option = ( iIter >= 1 ), IsFirstIteration_Option = ( iIter == 0 ) )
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

    INTEGER        :: nE_G, nS, iIter, nNeedEvalLoc, nStillActiveLoc
    INTEGER(INT64) :: CurTick

    IF ( .NOT. SolverInitialized .OR. iX < 1 .OR. iX > Workspace_nX_P ) RETURN
    IF ( PointStatus(iX) /= 1 ) RETURN
    nE_G = Workspace_nE_G
    nS   = Workspace_nSpecies

    CALL InitializeBalancedPoints_Range &
      ( iX, iX, nE_G, nS, dt, Cap, InteractionsEnabled, CollectProcessSources, &
        MaxUpdates, MaxRecoveryIterations )

    DO iIter = 0, MaxUpdates
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL RecoverStateAndEquilibrium_Range &
        ( iX, iX, nE_G, nS, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
          MaxCoefficientEvaluations, MaxRecoveryIterations, nNeedEvalLoc, &
          SkipColdRecovery_Option = ( iIter >= 1 ) )
      IF ( PointStatus(iX) /= 1 ) EXIT

      IF ( NeedEval(iX) == 1 ) THEN
        CALL ComputeCollisionOpacities_Range &
          ( iX, iX, dt, CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D )
        IF ( PointStatus(iX) /= 1 ) EXIT
      END IF

      CALL EvaluateResidualAndAcceptance_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Rtol, SourceTolerance, MaxUpdates, nStillActiveLoc )
      IF ( PointStatus(iX) /= 1 ) EXIT

      CALL AdvanceBalancedStep_Range &
        ( iX, iX, nE_G, nS, dt, Cap, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
          V_Max, MaxRecoveryIterations, SkipAnderson_Option = ( iIter == 0 ) )
      IF ( PointStatus(iX) /= 1 ) EXIT

      IF ( TickRate > 0_INT64 .AND. MaxWallTime > Zero ) THEN
        CALL SYSTEM_CLOCK( CurTick )
        IF ( REAL( CurTick - StartTick, DP ) / REAL( TickRate, DP ) > MaxWallTime ) THEN
          StatusCode(iX)  = 7
          StageCode(iX)   = iStage_BalancedStage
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
    iMuonPoint       = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
    MomentSourceByProcess(:,:,iDiagnosticPoint)    = Zero
    SpeciesSourceByProcess(:,:,:,iDiagnosticPoint) = Zero
    IF ( RatesReady(iX) .AND. ValuesReady(iX) ) THEN
      CALL ComputeCollisionSources_ProcessDiag &
        ( nE_G, nSpecies, Enabled(:,iX), W2_Node(:,iX), W3_Node(:,iX), &
          Dnu_0_Node(:,iX), OneMinusDnu_0(:,iX), dDnu_Eq(:,iX), Inu(:,:,iX), &
          Dnu(:,iX), OneMinusDnu(:,iX), &
          Chi(:,iX), Sigma(:,iX), &
          ScatGain(:,:,:,:,iDiagnosticPoint), ScatLoss(:,:,:,:,iDiagnosticPoint), &
          PairGain(:,:,:,:,iDiagnosticPoint), PairLoss(:,:,:,:,iDiagnosticPoint), &
          FlavorGain(:,:,:,:,iMuonPoint), FlavorLoss(:,:,:,:,iMuonPoint), &
          OpacityByProcess(:,:,iDiagnosticPoint), &
          MomentSourceByProcess(:,:,iDiagnosticPoint), &
          SpeciesSourceByProcess(:,:,:,iDiagnosticPoint), Error )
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
      dNF_EntryLimit(:,:,iX)    = dNF_EntryLimit(:,:,iX) + dNF_Cap(:,:,iX)
      dLim_Moments(:,iX) = dLim_Moments(:,iX) + dLim_Cap(:,iX)
    END IF
  END SUBROUTINE FinalizeBalancedPoint

END MODULE TwoMoment_BalancedSolverModule_OrderV
