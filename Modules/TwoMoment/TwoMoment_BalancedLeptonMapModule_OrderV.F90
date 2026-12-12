MODULE TwoMoment_BalancedLeptonMapModule_OrderV

  ! Frozen-coefficient radiation-moment update, species number-moment
  ! correction, piecewise-affine lepton-charge exchange inversion, and finite
  ! momentum balance for the conserved-variable Order-V balanced collision solver
  ! (authoritative design sec:couplednative, sec:coupledmaterialresponse,
  ! sec:coupledandersonfinitebalance).
  !
  ! Ownership: owns UpdateRadiationMoments_Range, UpdateLeptonAndMomentum_Range,
  ! ComputeCappedRadiationLoss, ComputeFlavorBounds_Point, and private algebraic
  ! charge-path helpers. Uses one unified CPU/GPU execution path.
  !
  ! Dependencies: KindModule, ArrayUtilitiesModule, TwoMoment_ClosureModule,
  ! TwoMoment_BalancedCollisionModule_OrderV, TwoMoment_BalancedStorageModule_OrderV.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two, Four
  USE UnitsModule, ONLY: &
    BoltzmannConstant
  USE ArrayUtilitiesModule, ONLY: &
    IsFiniteDP
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeFluxNorm_Scalar, ComputeMinerboPressureAndRatio_Scalar, &
    ComputeMinerboPressureIncrement_Scalar
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    iProc_LFE, iProc_LFC, iProc_IMD, &
    nFlavProcesses, FlavorProcessIDOf, iFlav_IMD, &
    iStage_BalancedStage, &
    iReason_MapFailed, iReason_ZeroAdvance, iReason_LeptonInvert, &
    iReason_FlavorInvert, iReason_NumberMomentCorrection, &
    InSterbenzInterval, ComputeReactionCurrent, &
    AccumulateFamilySource, AccumulateEmissionFamilySource, &
    AccumulateIMDFamilySource, FinalizeFamilySource
  USE TwoMoment_BalancedStorageModule_OrderV

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: UpdateRadiationMoments_Range
  PUBLIC :: UpdateLeptonAndMomentum_Range
  PUBLIC :: ComputeCappedRadiationLoss
  PUBLIC :: ComputeFlavorBounds_Point

CONTAINS

  SUBROUTINE UpdateRadiationMoments_Range( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax )
    ! Host launcher: capped radiation loss + species number-moment
    ! correction for iX = iX_Start..iX_End with direct module-array indexing.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies
    REAL(DP), INTENT(in) :: dt, DnuMax

    INTEGER  :: iX, iES, iFP, nES, Error, NodeErrLoc
    INTEGER  :: iGroup, iLocal, iS, iChannel, iChiral, iFamily, iSpeciesIndex
    INTEGER  :: iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex(2), LocalIndex
    LOGICAL  :: MovingFrame, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, HasFamPair, InSterbenz_2
    REAL(DP) :: Beta(3), PressureBeforeLoc(3,3), UnitTensorBefore(3,3)
    REAL(DP) :: PressureInc(3,3), UnitP(3,3), RatioBefore(3), NormBefore
    REAL(DP) :: Inu_Map(3), dDI_Map(4), FluxRatio_Map(3), dNF_Map_Step(4)
    REAL(DP) :: ConservedCorrection(4)
    REAL(DP) :: RelWeight(nMaxSpecies), NumConst, NumLin, NumQuad
    REAL(DP) :: StepSign, MaxChg, BoundDist, RootFrac, Poly_End
    REAL(DP) :: Gain, Loss, Curr, LinCurr, QuadCurr, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2
    REAL(DP) :: Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2, Poly_C0, Poly_C1, Poly_C2, Dnu_New
    REAL(DP) :: FamilyWeight(2), SpeciesResidual(2), ConservedSlope(2), EmAbSlope(2), PairSlope(2), FlavorSlope(2)
    REAL(DP) :: BaseSlope(2), ColScale(2), BaseFrac(2), PairFrac(2), ScaledDet, SpeciesStep(2)
    REAL(DP) :: SumCurr, SumPair1, SumPair2, SumFlav
    INTEGER  :: nRangePoints, nPointCoords, iPointCoord, nPointNodes, iPointNode, nNeedPairCorr
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nTeams, nThreads
#endif

    nES          = nE_G * nSpecies
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    nPointCoords = nRangePoints * nVar_FP
    nPointNodes  = nRangePoints * nES

    ! --- GPU Kernel 3A: Copy U_Base = U_FP across all (iX, iFP) ---
    ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nPointCoords, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP PRIVATE( iX, iFP ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
    DO iPointCoord = 1, nPointCoords
      iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
      iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
      IF ( PointStatus(iX) /= 1 ) CYCLE
      U_Base(iFP,iX) = U_FP(iFP,iX)
    END DO

    ! --- GPU Kernel 3B: Parallel per-(iX,iES) capped radiation loss & Minerbo pressure increment ---
    ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
    ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nPointNodes, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP PRIVATE( iX, iES, NodeErrLoc, MovingFrame, Beta, PressureBeforeLoc, UnitTensorBefore, &
    !$OMP          PressureInc, UnitP, RatioBefore, NormBefore, Inu_Map, dDI_Map, &
    !$OMP          FluxRatio_Map, dNF_Map_Step ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, NodeErrLoc, MovingFrame, Beta, PressureBeforeLoc, UnitTensorBefore, &
    !$ACC          PressureInc, UnitP, RatioBefore, NormBefore, Inu_Map, dDI_Map, &
    !$ACC          FluxRatio_Map, dNF_Map_Step ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, dt, DnuMax )
#endif
    DO iPointNode = 1, nPointNodes
      iX  = iX_Start + ( iPointNode - 1 ) / nES
      iES = iPointNode - ( iX - iX_Start ) * nES
      IF ( PointStatus(iX) /= 1 ) THEN
        NodeError(iES,iX) = 0
        CYCLE
      END IF
      dDnu_Corr(iES,iX) = Zero
      Beta              = V(:,iX)
      MovingFrame       = ANY( Beta /= Zero )
      NodeErrLoc        = 0
      IF ( MovingFrame ) THEN
        CALL ComputeMinerboPressureAndRatio_Scalar( DI_Uncapped(1,iES,iX), &
                                                    DI_Uncapped(2:4,iES,iX), &
                                                    PressureBeforeLoc, UnitTensorBefore, &
                                                    RatioBefore, NormBefore, NodeErrLoc )
        IF ( NodeErrLoc /= 0 ) THEN
          NodeError(iES,iX) = NodeErrLoc
          CYCLE
        END IF
      ELSE
        PressureBeforeLoc = Zero
      END IF
      CALL ComputeCappedRadiationLoss &
        ( NF_In(:,iES,iX), DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), &
          PressureBeforeLoc, Beta, dt, DnuMax, Prod(iES,iX), &
          Relax(iES,iX), AngDamp(iES,iX), &
          RadRes(:,iES,iX), &
          Dnu_Map(iES,iX), Inu_Map, dDI_Map, NodeErrLoc )
      IF ( NodeErrLoc /= 0 ) THEN
        NodeError(iES,iX) = NodeErrLoc
        CYCLE
      END IF

      dDnu_Map(iES,iX)    = dDI_Map(1)
      dDnu_Eq_Map(iES,iX) = ( DI_In(1,iES,iX) - Dnu_0_Node(iES,iX) ) &
                          + ( dDI(1,iES,iX) + dDI_Map(1) )
      FluxRatio_Map = Zero
      IF ( Dnu_Map(iES,iX) > Zero ) FluxRatio_Map = Inu_Map / Dnu_Map(iES,iX)

      IF ( MovingFrame ) THEN
        dN_dDnu(iES,iX) = One + DOT_PRODUCT( Beta, FluxRatio_Map )
        CALL ComputeMinerboPressureIncrement_Scalar &
          ( DI_Uncapped(1,iES,iX), DI_Uncapped(2:4,iES,iX), &
            dDI_Map(1), dDI_Map(2:4), PressureInc, NodeErrLoc, &
            DnuNew_Option=Dnu_Map(iES,iX), InuNew_Ortho_Option=Inu_Map, &
            TensorNew_Option=UnitP, &
            RatioOld_Option=RatioBefore, NormOld_Option=NormBefore, UnitTensorOld_Option=UnitTensorBefore )
        IF ( NodeErrLoc /= 0 ) THEN
          NodeError(iES,iX) = NodeErrLoc
          CYCLE
        END IF
        dNF_dDnu(1,iES,iX) = dN_dDnu(iES,iX)
        dNF_dDnu(2,iES,iX) = FluxRatio_Map(1) &
          + UnitP(1,1) * Beta(1) + UnitP(1,2) * Beta(2) + UnitP(1,3) * Beta(3)
        dNF_dDnu(3,iES,iX) = FluxRatio_Map(2) &
          + UnitP(2,1) * Beta(1) + UnitP(2,2) * Beta(2) + UnitP(2,3) * Beta(3)
        dNF_dDnu(4,iES,iX) = FluxRatio_Map(3) &
          + UnitP(3,1) * Beta(1) + UnitP(3,2) * Beta(2) + UnitP(3,3) * Beta(3)
        dNF_Map_Step(1) = dDI_Map(1) + DOT_PRODUCT( Beta, dDI_Map(2:4) )
        dNF_Map_Step(2) = dDI_Map(2) &
          + PressureInc(1,1) * Beta(1) + PressureInc(1,2) * Beta(2) + PressureInc(1,3) * Beta(3)
        dNF_Map_Step(3) = dDI_Map(3) &
          + PressureInc(2,1) * Beta(1) + PressureInc(2,2) * Beta(2) + PressureInc(2,3) * Beta(3)
        dNF_Map_Step(4) = dDI_Map(4) &
          + PressureInc(3,1) * Beta(1) + PressureInc(3,2) * Beta(2) + PressureInc(3,3) * Beta(3)
      ELSE
        dN_dDnu(iES,iX)      = One
        dNF_dDnu(1,iES,iX)   = One
        dNF_dDnu(2:4,iES,iX) = FluxRatio_Map
        dNF_Map_Step         = dDI_Map
      END IF
      dF_Map(:,iES,iX)  = dNF_Map_Step(2:4)
      dNF_Map(:,iES,iX) = dNF(:,iES,iX) + dNF_Map_Step
      NodeError(iES,iX) = 0
    END DO

    ! --- GPU Kernel 3C: Reduce node errors & check which points need stiff-pair correction ---
    nNeedPairCorr = 0
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nRangePoints, nTeams, nThreads )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
    !$OMP PRIVATE( iES, Error, iGroup, iLocal, iS, StiffLoss ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, dt ) &
    !$OMP REDUCTION( +: nNeedPairCorr )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iES, Error, iGroup, iLocal, iS, StiffLoss ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, dt ) &
    !$ACC REDUCTION( +: nNeedPairCorr )
#endif
    DO iX = iX_Start, iX_End
      NeedPairCorrection(iX) = 0
      IF ( PointStatus(iX) /= 1 ) CYCLE
      Error = 0
      DO iES = 1, nES
        IF ( NodeError(iES,iX) /= 0 ) Error = MAX( Error, NodeError(iES,iX) )
      END DO
      IF ( Error /= 0 ) THEN
        WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_MapFailed
        PointStatus(iX) = -1
        CYCLE
      END IF
      StiffLoss = .FALSE.
      DO iGroup = 1, nGroups(iX)
        IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            IF ( dt * Relax(iES,iX) > One ) THEN
              StiffLoss = .TRUE.
              EXIT
            END IF
          END DO
          IF ( StiffLoss ) EXIT
        END DO
        IF ( StiffLoss ) EXIT
      END DO
      IF ( StiffLoss ) THEN
        NeedPairCorrection(iX) = 1
        nNeedPairCorr          = nNeedPairCorr + 1
      END IF
    END DO

    ! --- GPU Kernel 3D: Bounded stiff-pair 2x2 / EmAb-free quadratic correction (only if nNeedPairCorr > 0) ---
    IF ( nNeedPairCorr > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) THREAD_LIMIT(nThreads) &
      !$OMP PRIVATE( iES, Error, iGroup, iLocal, iS, iChannel, iChiral, iFamily, &
      !$OMP          iSpeciesIndex, iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex, &
      !$OMP          LocalIndex, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, &
      !$OMP          HasFamPair, InSterbenz_2, ConservedCorrection, RelWeight, NumConst, NumLin, NumQuad, &
      !$OMP          StepSign, MaxChg, BoundDist, RootFrac, Poly_End, Gain, Loss, Curr, LinCurr, &
      !$OMP          QuadCurr, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
      !$OMP          dDnu_Eq_2, Poly_C0, Poly_C1, Poly_C2, Dnu_New, FamilyWeight, SpeciesResidual, ConservedSlope, &
      !$OMP          EmAbSlope, PairSlope, FlavorSlope, BaseSlope, ColScale, BaseFrac, PairFrac, &
      !$OMP          ScaledDet, SpeciesStep, SumCurr, SumPair1, SumPair2, SumFlav ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iES, Error, iGroup, iLocal, iS, iChannel, iChiral, iFamily, &
      !$ACC          iSpeciesIndex, iFirst, iLast, iE1, iE2, iS1, iS2, iES_1, iES_2, SpeciesIndex, &
      !$ACC          LocalIndex, StiffLoss, HaveDir, HasEmAb, HasFlav, StiffFam, &
      !$ACC          HasFamPair, InSterbenz_2, ConservedCorrection, RelWeight, NumConst, NumLin, NumQuad, &
      !$ACC          StepSign, MaxChg, BoundDist, RootFrac, Poly_End, Gain, Loss, Curr, LinCurr, &
      !$ACC          QuadCurr, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
      !$ACC          dDnu_Eq_2, Poly_C0, Poly_C1, Poly_C2, Dnu_New, FamilyWeight, SpeciesResidual, ConservedSlope, &
      !$ACC          EmAbSlope, PairSlope, FlavorSlope, BaseSlope, ColScale, BaseFrac, PairFrac, &
      !$ACC          ScaledDet, SpeciesStep, SumCurr, SumPair1, SumPair2, SumFlav ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#endif
      DO iX = iX_Start, iX_End
        IF ( NeedPairCorrection(iX) /= 1 ) CYCLE
        Error = 0
        DO iGroup = 1, nGroups(iX)
          IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
          StiffLoss = .FALSE.
          HasEmAb   = .FALSE.
          HasFlav   = GroupHasFlavor(iGroup,iX)

          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              IF ( dt * Relax(iES,iX) > One ) StiffLoss = .TRUE.
              IF ( Chi(iES,iX) > Zero ) HasEmAb = .TRUE.
            END DO
          END DO
          IF ( .NOT. StiffLoss ) CYCLE

          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              Dnu_Work(iES,iX)    = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
              Dnu_Cap(iES,iX)     = MIN( DnuMax, Dnu_Work(iES,iX) )
              dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
              IF ( Dnu_Work(iES,iX) <= Zero ) dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
              IF ( Dnu_Work(iES,iX) >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
              InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
            END DO
          END DO

          IF ( HasEmAb .OR. HasFlav ) THEN
            DO iFamily = 1, nSpecies / 2
              SpeciesIndex(1) = 2 * iFamily - 1
              SpeciesIndex(2) = 2 * iFamily
              StiffFam        = .FALSE.
              FamilyWeight    = Zero
              DO iSpeciesIndex = 1, 2
                IF ( SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
                DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                  IF ( dt * Relax(iES,iX) > One ) StiffFam = .TRUE.
                  PairWeight(iES,iX) = Zero
                  IF ( Dnu_Work(iES,iX) > Zero .AND. Dnu_Work(iES,iX) < DnuMax ) &
                    PairWeight(iES,iX) = Dnu_Work(iES,iX) * ( DnuMax - Dnu_Work(iES,iX) )
                  FamilyWeight(iSpeciesIndex) = FamilyWeight(iSpeciesIndex) &
                    + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
                END DO
              END DO
              IF ( .NOT. StiffFam .OR. ALL( FamilyWeight <= Zero ) ) CYCLE

              SpeciesResidual = Zero
              ConservedSlope  = Zero
              EmAbSlope       = Zero
              PairSlope       = Zero
              FlavorSlope     = Zero
              DO iSpeciesIndex = 1, 2
                IF ( SpeciesGroup(SpeciesIndex(iSpeciesIndex), iX) /= iGroup ) CYCLE
                DO iES = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1, SpeciesIndex(iSpeciesIndex) * nE_G
                  IF ( FamilyWeight(iSpeciesIndex) > Zero ) THEN
                    PairWeight(iES,iX) = PairWeight(iES,iX) / FamilyWeight(iSpeciesIndex)
                  ELSE
                    PairWeight(iES,iX) = Zero
                  END IF
                  SpeciesResidual(iSpeciesIndex) = SpeciesResidual(iSpeciesIndex) + W2_Node(iES,iX) &
                    * ( dNF_Map(1,iES,iX) &
                        + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                        + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
                  ConservedSlope(iSpeciesIndex) = ConservedSlope(iSpeciesIndex) &
                    + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
                  EmAbSlope(iSpeciesIndex) = EmAbSlope(iSpeciesIndex) &
                    + W2_Node(iES,iX) * dt * Chi(iES,iX) * PairWeight(iES,iX)
                END DO
              END DO

              HasFamPair = .FALSE.
              IF ( SpeciesGroup(SpeciesIndex(1), iX) == iGroup .AND. HasAnyPair(iX) ) THEN
                iS1        = SpeciesIndex(1)
                iS2        = SpeciesIndex(2)
                HasFamPair = .TRUE.
                SumCurr    = Zero
                SumPair1   = Zero
                SumPair2   = Zero
                DO iE2 = 1, nE_G
                  DO iE1 = 1, nE_G
                    Gain = TotalPairGain(iE1,iE2,iFamily,iX)
                    Loss = TotalPairLoss(iE1,iE2,iFamily,iX)
                    IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                    iES_2           = (iS2 - 1) * nE_G + iE2
                    Dnu_2           = Dnu_Cap(iES_2,iX)
                    OneMinusDnu_2   = One - Dnu_2
                    Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                    OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                    dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                    InSterbenz_2    = InSterbenz(iES_2,iX)
                    iES_1           = (iS1 - 1) * nE_G + iE1
                    Dnu_1           = Dnu_Cap(iES_1,iX)
                    OneMinusDnu_1   = One - Dnu_1
                    IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                      Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                 - ( Loss * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) &
                             + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 ) &
                                 - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) ) ) &
                             + ( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 &
                                 - Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                    ELSE
                      Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                    END IF
                    SumCurr  = SumCurr  + Curr
                    SumPair1 = SumPair1 + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PairWeight(iES_1,iX)
                    SumPair2 = SumPair2 + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                  END DO
                END DO
                SpeciesResidual(1) = SpeciesResidual(1) - dt * SumCurr
                SpeciesResidual(2) = SpeciesResidual(2) - dt * SumCurr
                PairSlope(1)       = PairSlope(1)       + dt * SumPair1
                PairSlope(2)       = PairSlope(2)       + dt * SumPair2
              END IF

              IF ( Enabled(iProc_IMD,iX) .AND. nSpecies >= 4 .AND. iFamily <= 2 ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  iS2 = 5 - iChiral
                  IF ( SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                  HasFamPair = .TRUE.
                  LocalIndex = MERGE( iChiral, 3 - iChiral, iFamily == 1 )
                  SumCurr    = Zero
                  SumFlav    = Zero
                  DO iE2 = 1, nE_G
                    DO iE1 = 1, nE_G
                      Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iX)
                      Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iX)
                      IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                      iES_2           = (iS2 - 1) * nE_G + iE2
                      Dnu_2           = Dnu_Cap(iES_2,iX)
                      OneMinusDnu_2   = One - Dnu_2
                      Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                      OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                      dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                      InSterbenz_2    = InSterbenz(iES_2,iX)
                      iES_1           = (iS1 - 1) * nE_G + iE1
                      Dnu_1           = Dnu_Cap(iES_1,iX)
                      OneMinusDnu_1   = One - Dnu_1
                      IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                        Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                    - ( Loss * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) &
                               + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 ) &
                                   - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) ) ) &
                               + ( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 &
                                 - Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                      ELSE
                        Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                      END IF
                      SumCurr = SumCurr + Curr
                      IF ( iFamily == 1 ) THEN
                        SumFlav = SumFlav + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PairWeight(iES_1,iX)
                      ELSE
                        SumFlav = SumFlav + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                      END IF
                    END DO
                  END DO
                  SpeciesResidual(LocalIndex) = SpeciesResidual(LocalIndex) - dt * SumCurr
                  FlavorSlope(LocalIndex)     = FlavorSlope(LocalIndex)     + dt * SumFlav
                END DO
              END IF
              IF ( .NOT. HasFamPair ) CYCLE

              IF ( iFamily <= 2 .AND. HasAnyFlavScat(iX) ) THEN
                DO iChiral = 1, 2
                  iS1 = iChiral
                  iS2 = iChiral + 2
                  IF ( SpeciesGroup(iS1, iX) /= iGroup ) CYCLE
                  SumCurr = Zero
                  SumFlav = Zero
                  DO iE2 = 1, nE_G
                    DO iE1 = 1, nE_G
                      Gain = TotalFlavScatGain(iE1,iE2,iChiral,iX)
                      Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iX)
                      IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                      iES_2           = (iS2 - 1) * nE_G + iE2
                      Dnu_2           = Dnu_Cap(iES_2,iX)
                      OneMinusDnu_2   = One - Dnu_2
                      Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                      OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                      dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                      InSterbenz_2    = InSterbenz(iES_2,iX)
                      iES_1           = (iS1 - 1) * nE_G + iE1
                      Dnu_1           = Dnu_Cap(iES_1,iX)
                      OneMinusDnu_1   = One - Dnu_1
                      IF ( InSterbenz_2 .AND. InSterbenz(iES_1,iX) ) THEN
                        Curr = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_2 &
                                 + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_2 ) &
                               + ( -( Gain * Dnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) &
                                   - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_Cap(iES_1,iX) ) ) ) &
                               + ( -( Gain * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 ) &
                                 + Loss * dDnu_Eq_Cap(iES_1,iX) * dDnu_Eq_2 )
                      ELSE
                        Curr = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                      END IF
                      SumCurr = SumCurr + Curr
                      IF ( iFamily == 1 ) THEN
                        SumFlav = SumFlav + ( Gain * Dnu_2 + Loss * OneMinusDnu_2 ) * PairWeight(iES_1,iX)
                      ELSE
                        SumFlav = SumFlav + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
                      END IF
                    END DO
                  END DO
                  IF ( iFamily == 1 ) THEN
                    SpeciesResidual(iChiral) = SpeciesResidual(iChiral) - dt * SumCurr
                  ELSE
                    SpeciesResidual(iChiral) = SpeciesResidual(iChiral) + dt * SumCurr
                  END IF
                  FlavorSlope(iChiral) = FlavorSlope(iChiral) + dt * SumFlav
                END DO
              END IF

              DO iSpeciesIndex = 1, 2
                IF ( FamilyWeight(iSpeciesIndex) <= Zero ) THEN
                  BaseSlope(iSpeciesIndex)       = One
                  PairSlope(iSpeciesIndex)       = Zero
                  SpeciesResidual(iSpeciesIndex) = Zero
                ELSE
                  BaseSlope(iSpeciesIndex) = ConservedSlope(iSpeciesIndex) + EmAbSlope(iSpeciesIndex) + FlavorSlope(iSpeciesIndex)
                END IF
              END DO

              ColScale = BaseSlope + PairSlope
              IF ( .NOT. ALL( IsFiniteDP( ColScale ) ) .OR. ANY( ColScale <= Zero ) &
                   .OR. .NOT. ALL( IsFiniteDP( SpeciesResidual ) ) ) THEN
                Error = 2
                EXIT
              END IF
              BaseFrac  = BaseSlope / ColScale
              PairFrac  = PairSlope / ColScale
              ScaledDet = BaseFrac(1) * BaseFrac(2) + BaseFrac(1) * PairFrac(2) + BaseFrac(2) * PairFrac(1)
              IF ( .NOT. IsFiniteDP( ScaledDet ) .OR. ScaledDet <= Zero ) THEN
                Error = 2
                EXIT
              END IF
              SpeciesStep(1) = ( ( -SpeciesResidual(1) + PairFrac(2) * SpeciesResidual(2) ) / ScaledDet ) / ColScale(1)
              SpeciesStep(2) = ( ( -SpeciesResidual(2) + PairFrac(1) * SpeciesResidual(1) ) / ScaledDet ) / ColScale(2)
              IF ( .NOT. ALL( IsFiniteDP( SpeciesStep ) ) ) THEN
                Error = 2
                EXIT
              END IF

              DO iSpeciesIndex = 1, 2
                IF ( FamilyWeight(iSpeciesIndex) <= Zero .OR. SpeciesStep(iSpeciesIndex) == Zero ) CYCLE
                StepSign = MERGE( -One, One, SpeciesStep(iSpeciesIndex) < Zero )
                MaxChg   = ABS( SpeciesStep(iSpeciesIndex) )
                iFirst   = (SpeciesIndex(iSpeciesIndex) - 1) * nE_G + 1
                iLast    = SpeciesIndex(iSpeciesIndex) * nE_G
                DO iES = iFirst, iLast
                  IF ( PairWeight(iES,iX) > Zero ) THEN
                    BoundDist = MERGE( Dnu_Work(iES,iX), DnuMax - Dnu_Work(iES,iX), StepSign < Zero )
                    IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                      MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
                  END IF
                END DO
                IF ( MaxChg == Zero ) CYCLE
                SpeciesStep(iSpeciesIndex) = StepSign * MaxChg
                DO iES = iFirst, iLast
                  IF ( PairWeight(iES,iX) > Zero ) THEN
                    dDnu_Work(iES,iX) = SpeciesStep(iSpeciesIndex) * PairWeight(iES,iX)
                    Dnu_New = Dnu_Work(iES,iX) + dDnu_Work(iES,iX)
                    IF ( Dnu_New <= Zero ) dDnu_Work(iES,iX) = -Dnu_Work(iES,iX)
                    IF ( Dnu_New >= DnuMax ) dDnu_Work(iES,iX) = DnuMax - Dnu_Work(iES,iX)
                    dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Work(iES,iX)
                  END IF
                END DO
              END DO
            END DO
            IF ( Error /= 0 ) EXIT
            CYCLE
          END IF

          RelWeight = Zero
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              PairWeight(iES,iX) = Zero
              IF ( Dnu_Work(iES,iX) > Zero .AND. Dnu_Work(iES,iX) < DnuMax ) &
                PairWeight(iES,iX) = Dnu_Work(iES,iX) * ( DnuMax - Dnu_Work(iES,iX) )
              RelWeight(iS) = RelWeight(iS) &
                + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
            END DO
          END DO

          HaveDir = .FALSE.
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS       = GroupSpecies(iLocal, iGroup, iX)
            iChannel = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              IF ( RelWeight(iS) > Zero .AND. RelWeight(iChannel) > Zero ) THEN
                PairWeight(iES,iX) = PairWeight(iES,iX) / RelWeight(iS)
              ELSE
                PairWeight(iES,iX) = Zero
              END IF
              IF ( PairWeight(iES,iX) > Zero ) HaveDir = .TRUE.
            END DO
          END DO
          IF ( .NOT. HaveDir ) CYCLE

          NumConst = Zero
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              NumConst = NumConst + W2_Node(iES,iX) &
                * ( dNF_Map(1,iES,iX) &
                    + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                    + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
            END DO
          END DO

          DO iFamily = 1, nSpecies / 2
            iS1 = 2 * iFamily - 1
            iS2 = 2 * iFamily
            IF ( SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
            SumCurr = Zero
            DO iE2 = 1, nE_G
              DO iE1 = 1, nE_G
                iES_2           = (iS2 - 1) * nE_G + iE2
                Dnu_2           = Dnu_Cap(iES_2,iX)
                OneMinusDnu_2   = One - Dnu_2
                Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
                InSterbenz_2    = InSterbenz(iES_2,iX)
                iES_1           = (iS1 - 1) * nE_G + iE1
                Dnu_1           = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1   = One - Dnu_1
                Curr = ComputeReactionCurrent( .TRUE., InSterbenz(iES_1,iX) .AND. InSterbenz_2, &
                  TotalPairGain(iE1,iE2,iFamily,iX), TotalPairLoss(iE1,iE2,iFamily,iX), &
                  Dnu_0_Node(iES_1,iX), Dnu_0_2, OneMinusDnu_0(iES_1,iX), OneMinusDnu_0_2, &
                  Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
                  dDnu_Eq_Cap(iES_1,iX), dDnu_Eq_2 )
                SumCurr = SumCurr + Curr
              END DO
            END DO
            NumConst = NumConst - Two * dt * SumCurr
          END DO
          IF ( NumConst == Zero ) CYCLE

          StepSign = MERGE( -One, One, NumConst > Zero )
          MaxChg   = HUGE( One )
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              IF ( PairWeight(iES,iX) > Zero ) THEN
                BoundDist = MERGE( Dnu_Work(iES,iX), DnuMax - Dnu_Work(iES,iX), StepSign < Zero )
                IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                  MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
              END IF
            END DO
          END DO
          IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) CYCLE

          NumLin = Zero
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              dDnu_Work(iES,iX) = StepSign * MaxChg * PairWeight(iES,iX)
              NumLin = NumLin + W2_Node(iES,iX) * ( dN_dDnu(iES,iX) + dt * Chi(iES,iX) ) &
                * dDnu_Work(iES,iX)
            END DO
          END DO

          NumQuad = Zero
          DO iFamily = 1, nSpecies / 2
            iS1 = 2 * iFamily - 1
            iS2 = 2 * iFamily
            IF ( SpeciesGroup(iS1, iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
            SumPair1 = Zero
            SumPair2 = Zero
            DO iE2 = 1, nE_G
              DO iE1 = 1, nE_G
                iES_2         = (iS2 - 1) * nE_G + iE2
                Dnu_2         = Dnu_Cap(iES_2,iX)
                OneMinusDnu_2 = One - Dnu_2
                dDnu_2        = dDnu_Work(iES_2,iX)
                iES_1         = (iS1 - 1) * nE_G + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                dDnu_1        = dDnu_Work(iES_1,iX)
                Gain          = TotalPairGain(iE1,iE2,iFamily,iX)
                Loss          = TotalPairLoss(iE1,iE2,iFamily,iX)
                LinCurr       = -( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * dDnu_1 &
                                - ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * dDnu_2
                QuadCurr      = ( Gain - Loss ) * dDnu_1 * dDnu_2
                SumPair1      = SumPair1 + LinCurr
                SumPair2      = SumPair2 + QuadCurr
              END DO
            END DO
            NumLin  = NumLin  - Two * dt * SumPair1
            NumQuad = NumQuad - Two * dt * SumPair2
          END DO

          Poly_C0 = StepSign * NumConst
          Poly_C1 = StepSign * NumLin
          Poly_C2 = StepSign * NumQuad
          IF ( .NOT. IsFiniteDP( Poly_C0 ) .OR. .NOT. IsFiniteDP( Poly_C1 ) .OR. .NOT. IsFiniteDP( Poly_C2 ) ) THEN
            Error = 2
            EXIT
          END IF
          IF ( Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
            Error = 2
            EXIT
          END IF

          Poly_End = Poly_C0 + Poly_C1 + Poly_C2
          RootFrac = One
          IF ( Poly_End > Zero ) THEN
            CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
            IF ( Error /= 0 ) EXIT
          END IF
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              dDnu_Work(iES,iX) = RootFrac * dDnu_Work(iES,iX)
              IF ( PairWeight(iES,iX) > Zero ) THEN
                Dnu_New = Dnu_Work(iES,iX) + dDnu_Work(iES,iX)
                IF ( Dnu_New <= Zero ) dDnu_Work(iES,iX) = -Dnu_Work(iES,iX)
                IF ( Dnu_New >= DnuMax ) dDnu_Work(iES,iX) = DnuMax - Dnu_Work(iES,iX)
              END IF
              dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Work(iES,iX)
            END DO
          END DO
        END DO

        IF ( Error /= 0 ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)  = Error
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_NumberMomentCorrection
          PointStatus(iX) = -1
          CYCLE
        END IF

        DO iES = 1, nES
          IF ( dDnu_Corr(iES,iX) == Zero ) CYCLE
          dDnu_Map(iES,iX)    = dDnu_Map(iES,iX)    + dDnu_Corr(iES,iX)
          Dnu_Map(iES,iX)     = Dnu_Map(iES,iX)     + dDnu_Corr(iES,iX)
          dDnu_Eq_Map(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
          ConservedCorrection = dNF_dDnu(:,iES,iX) * dDnu_Corr(iES,iX)
          dF_Map(:,iES,iX)    = dF_Map(:,iES,iX)  + ConservedCorrection(2:4)
          dNF_Map(:,iES,iX)   = dNF_Map(:,iES,iX) + ConservedCorrection
          IF ( Dnu_Map(iES,iX) == Zero ) THEN
            dDnu_Map(iES,iX)  = -DI_Uncapped(1,iES,iX)
            dNF_Map(:,iES,iX) = -NF_In(:,iES,iX)
            dF_Map(:,iES,iX)  = dNF_Map(2:4,iES,iX) - dNF(2:4,iES,iX)
          END IF
        END DO
      END DO
    END IF
  END SUBROUTINE UpdateRadiationMoments_Range


  SUBROUTINE UpdateLeptonAndMomentum_Range( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax )
    ! Host launcher: piecewise-affine shared lepton exchange + finite
    ! momentum balance for iX = iX_Start..iX_End with direct module-array indexing.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies
    REAL(DP), INTENT(in) :: dt, DnuMax

    INTEGER  :: iX, iES, iComponent, iFP, iFP0, nES, Error, EvalReason
    INTEGER  :: iGroup, iLocal, iS, iFamily, iFlavor, iChiral, iE1, iE2, nBreakpoints, Piece
    INTEGER  :: iS1, iS2, iES_1, iES_2, iOff1
    INTEGER  :: FamilyCount(nTotalFamilies), FamCnt1, FamCnt2, FamCnt3, SN1, SN2, SN3
    INTEGER  :: nBreak_e, nBreak_m, iBreak_e, iBreak_m, Step_e, Step_m, nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, ProbeStage
    LOGICAL  :: HasFlav, FoundRoot, FlavorOverflow, SC1, SC2, SC3, HasBreak_e, HasBreak_m, PickElec, UseMatResp
    LOGICAL  :: ProbeRightLimit, WriteToRef, SkipDnuCur, GroupTarget, InSterbenz_2, UseSterbenz, FactorProd, AnyNonZero
    REAL(DP) :: Beta(3), FamilyChargeChange(3), ConservedMoment(3), DensChg, DensAfter, Mom1, Mom2, Mom3
    REAL(DP) :: ConservedCorrection(4), MuonDestrStep(2), MuonCap, MuonDeg, TanhDeg, MuonChange
    REAL(DP) :: MaxMuonScale, CapNorm, DestrNorm1, DestrNorm2, Denom1, DenomAll
    REAL(DP) :: MuonChargeWeight, MuonMatterWeight, FlavorSourceWeight, MuonSourceWeight, ScaledFlavorWeight
    REAL(DP) :: S_Mu_Lo, S_Mu_Hi, MuonSrcDiff, MuonCorr, dYm_Map, RawExch, MappedExch
    REAL(DP) :: ConsSlope2, SrcSlope2, DenomSlope, ConsFrac, EndPoly, EndScale
    REAL(DP) :: S_Family(3), Defect(3), ChargeParameter(3), GroupResNorm, GroupDnuSum, DnuFraction
    REAL(DP) :: InvSlope, FlavorBound, FlavorBoundLoc, E_Min, E_Max
    REAL(DP) :: Lambda_Hi(2), LambdaSlope(2), Lambda_Lo(2), Lambda_Try(2)
    REAL(DP) :: E_Lo, I_Flav_Lo, I_Flav_Hi, Dir_E, BreakpointExchange, dI_Flav_Lin, dI_Flav_Quad, Q_Hi, E_End
    REAL(DP) :: E_Break_e, E_Break_m, Q_Mid, E_Try, I_Flav_Try, S_Mu_Try, Q_Try, E_Last, RayStep
    REAL(DP) :: Dnu_Raw_Lo, Dnu_Raw_Hi, RootFrac, E_Hi, dE_Seg, Poly_C0, Poly_C1, Poly_C2, E_Root, Dnu_New
    REAL(DP) :: SingleDeparture, SB1, SB2, SB3, SV1, SV2, SV3, SSl1, SSl2, SSl3, SSl4
    REAL(DP) :: SB_Ref, SV_Ref, SSl_Piece, SChargeParam, SActiveSl
    REAL(DP) :: Val, ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_A, dDnu_Eq_B
    REAL(DP) :: Gain, Loss, dS_e, dS_m, RowSum, RowCorr, SourceCorrection(3), ProdCoeff, AbsCurr
    REAL(DP) :: Dnu_Raw_Node, LocalDeparture, Dnu_Raw, LocalSum, dDnu_Eq_1
    REAL(DP) :: dDnu_1, dDnu_2, LocalLin, LocalQuad
    ! Roundoff tolerance for checking whether Poly_C0 + Poly_C1 + Poly_C2 < 0 is pure
    ! cancellation when direct Q_Hi > 0 on the bracketed segment [0, 1].
    REAL(DP), PARAMETER :: QuadraticEndpointRoundoffFactor = 64.0_DP
    INTEGER  :: nRangePoints, nPointChiralE2, iPointChiralE2, nPointFamilies, iPointFamily, iMuonPoint
    INTEGER  :: MaxGroups, nGroupFlavorActive, nNeedPath, nProbing, nNeedFlavEval, nNeedSegment
    INTEGER  :: nFamNodes, nBad, SortP, SortK, TwoP, TwoP_m1, TwoK, jStart, IdxBlock, IdxEnd, Idx0, Idx1
    INTEGER  :: iBreak, RefBreak, NodeA, NodeB, nNonZero, nFlavSpecies
    LOGICAL  :: CapA, CapB, SwapPair
    REAL(DP) :: SFam1, SFam2, SFam3, Def1, Def2, Def3, ChargeWeight_Loc, MatterWeight_Loc
    REAL(DP) :: DnuDirLocal, ValA, ValB, SlopeSum, LossSlope, NewSlope, MinAbs, ChargeRef
    REAL(DP) :: DnuChange, DnuBefore, DnuAfter, DnuDeparture, ChargeTerm
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nTeamsPt, nThreadsPt, nTeamsFam, nThreadsFam, nTeamsFlav, nThreadsFlav
#endif

    nES            = nE_G * nSpecies
    nRangePoints   = MAX( 0, iX_End - iX_Start + 1 )
    nPointFamilies = nRangePoints * nTotalFamilies
    nPointChiralE2 = nRangePoints * 2 * nE_G
#if defined(THORNADO_OMP_OL)
    CALL ComputeOffloadLaunchGeometry( nRangePoints,   nTeamsPt,   nThreadsPt )
    CALL ComputeOffloadLaunchGeometry( nPointFamilies, nTeamsFam,  nThreadsFam )
    CALL ComputeOffloadLaunchGeometry( nPointChiralE2, nTeamsFlav, nThreadsFlav )
#endif

    ! --- GPU Kernel L0: Muon material-response weights & max reaction-group count ---
    MaxGroups = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
    !$OMP PRIVATE( MuonCap, MuonDestrStep, MuonDeg, TanhDeg, MuonChange, MaxMuonScale, &
    !$OMP          CapNorm, DestrNorm1, DestrNorm2, Denom1, DenomAll, &
    !$OMP          MuonChargeWeight, MuonMatterWeight, FlavorSourceWeight, MuonSourceWeight, &
    !$OMP          ScaledFlavorWeight ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nES, dt ) &
    !$OMP REDUCTION( MAX: MaxGroups )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( MuonCap, MuonDestrStep, MuonDeg, TanhDeg, MuonChange, MaxMuonScale, &
    !$ACC          CapNorm, DestrNorm1, DestrNorm2, Denom1, DenomAll, &
    !$ACC          MuonChargeWeight, MuonMatterWeight, FlavorSourceWeight, MuonSourceWeight, &
    !$ACC          ScaledFlavorWeight ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nES, dt ) &
    !$ACC REDUCTION( MAX: MaxGroups )
#endif
    DO iX = iX_Start, iX_End
      LepErr(iX)        = 0
      LepReason(iX)     = iReason_MapFailed
      LepGroupState(iX) = 0
      LepProbeStage(iX) = -1
      IF ( PointStatus(iX) /= 1 ) CYCLE

      MuonCap       = Zero
      MuonDestrStep = Zero
      IF ( ActiveMatter(2,iX) ) THEN
        MuonCap = MuonPairCap(iX)
        IF ( Ym(iX) /= Zero .AND. MuM(iX) /= Zero .AND. T(iX) > Zero ) THEN
          MuonDeg = ABS( MuM(iX) ) / ( BoltzmannConstant * T(iX) )
          TanhDeg = TANH( MuonDeg )
          IF ( TanhDeg > Zero ) THEN
            IF ( ABS( Ym(iX) ) < HUGE( One ) * TanhDeg ) MuonCap = ABS( Ym(iX) ) / TanhDeg
          END IF
        END IF
        MuonDestrStep = dt * MuonDestr(:,iX)
      END IF

      LepReason(iX) = iReason_LeptonInvert
      IF ( MuonCap < Zero .OR. .NOT. IsFiniteDP( MuonCap ) &
           .OR. ANY( MuonDestrStep < Zero ) .OR. .NOT. ALL( IsFiniteDP( MuonDestrStep ) ) &
           .OR. nES_Mod /= nES ) THEN
        LepErr(iX) = 1
        CYCLE
      END IF

      MuonChange   = U_FP(FamilyOffset + 2, iX)
      MaxMuonScale = MAX( MuonCap, MuonDestrStep(1), MuonDestrStep(2) )
      IF ( MaxMuonScale > Zero ) THEN
        CapNorm            = MuonCap          / MaxMuonScale
        DestrNorm1         = MuonDestrStep(1) / MaxMuonScale
        DestrNorm2         = MuonDestrStep(2) / MaxMuonScale
        Denom1             = CapNorm + DestrNorm1
        DenomAll           = Denom1  + DestrNorm2
        MuonChargeWeight   = MERGE( CapNorm    / Denom1, One,  Denom1 > Zero )
        MuonMatterWeight   = MERGE( DestrNorm1 / Denom1, Zero, Denom1 > Zero )
        FlavorSourceWeight = Denom1     / DenomAll
        MuonSourceWeight   = DestrNorm2 / DenomAll
        ScaledFlavorWeight = CapNorm    / DenomAll
      ELSE
        MuonChargeWeight   = One
        MuonMatterWeight   = Zero
        FlavorSourceWeight = One
        MuonSourceWeight   = Zero
        ScaledFlavorWeight = One
      END IF

      LepMuonWeights(1,iX)   = MuonCap
      LepMuonWeights(2,iX)   = MuonDestrStep(1)
      LepMuonWeights(3,iX)   = MuonDestrStep(2)
      LepMuonWeights(4,iX)   = MuonChange
      LepMuonWeights(5,iX)   = MuonChargeWeight
      LepMuonWeights(6,iX)   = MuonMatterWeight
      LepMuonWeights(7,iX)   = FlavorSourceWeight
      LepMuonWeights(8,iX)   = MuonSourceWeight
      LepScaledFlavorW(iX)   = ScaledFlavorWeight
      dDnu_Corr(:,iX)        = Zero
      LepFamilyCharge(:,iX)  = Zero
      MaxGroups              = MAX( MaxGroups, nGroups(iX) )
    END DO

    ! --- 1. Coupled species groups (O(nE^2) flavor kernels parallelized across all CUs) ---
    DO iGroup = 1, MaxGroups
      ! --- GPU Kernel L1-a: Flat per-point group node list & Pass-1 EmAb family source ---
      nGroupFlavorActive = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( iLocal, iE1, iES, iS, iFamily, iMuonPoint, nFamNodes, FamCnt1, FamCnt2, FamCnt3, &
      !$OMP          S_Family, SourceCorrection, GroupTarget, Val, SFam1, SFam2, SFam3 ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nSpecies, nES, DnuMax ) &
      !$OMP REDUCTION( +: nGroupFlavorActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iLocal, iE1, iES, iS, iFamily, iMuonPoint, nFamNodes, FamCnt1, FamCnt2, FamCnt3, &
      !$ACC          S_Family, SourceCorrection, GroupTarget, Val, SFam1, SFam2, SFam3 ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nSpecies, nES, DnuMax ) &
      !$ACC REDUCTION( +: nGroupFlavorActive )
#endif
      DO iX = iX_Start, iX_End
        LepGroupState(iX) = 0
        LepProbeStage(iX) = -1
        IF ( PointStatus(iX) /= 1 .OR. LepErr(iX) /= 0 ) CYCLE
        IF ( iGroup > nGroups(iX) ) CYCLE

        FamCnt1 = 0
        FamCnt2 = 0
        FamCnt3 = 0
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS      = GroupSpecies(iLocal, iGroup, iX)
          iFamily = ( iS + 1 ) / 2
          IF ( iFamily == 1 ) THEN
            nFamNodes = FamCnt1
            FamCnt1   = nFamNodes + nE_G
          ELSE IF ( iFamily == 2 ) THEN
            nFamNodes = FamCnt2
            FamCnt2   = nFamNodes + nE_G
          ELSE
            nFamNodes = FamCnt3
            FamCnt3   = nFamNodes + nE_G
          END IF
          DO iE1 = 1, nE_G
            iES = ( iS - 1 ) * nE_G + iE1
            FamilyNode(nFamNodes + iE1, iFamily, iX) = iES
            Dnu_Cap(iES,iX)                          = MIN( DnuMax, Dnu_Map(iES,iX) )
            dDnu_Eq_Cap(iES,iX)                      = dDnu_Eq_Map(iES,iX)
            IF ( Dnu_Map(iES,iX) >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_Map(iES,iX) == Zero )   dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
          END DO
        END DO
        LepFamilyCount(1,iX) = FamCnt1
        LepFamilyCount(2,iX) = FamCnt2
        LepFamilyCount(3,iX) = FamCnt3

        IF ( ( LepMuonWeights(2,iX) > Zero .OR. LepMuonWeights(3,iX) > Zero ) .AND. FamCnt2 > 0 ) THEN
          IF ( FamCnt2 /= 2 * nE_G ) THEN
            LepErr(iX)    = 2
            LepReason(iX) = iReason_LeptonInvert
            CYCLE
          END IF
        END IF

        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        S_Family         = Zero
        SourceCorrection = Zero
        GroupTarget      = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        IF ( GroupTarget ) THEN
          DO iS = 1, nSpecies
            DO iE1 = 1, nE_G
              iES = ( iS - 1 ) * nE_G + iE1
              Dnu_0_Coeff(:,iES,iMuonPoint) = Zero
              CoeffCorr(:,iES,iMuonPoint)   = Zero
              IF ( SpeciesGroup(iS,iX) == iGroup ) &
                InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
            END DO
          END DO
          DO iS = 1, nSpecies
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily = ( iS + 1 ) / 2
            DO iE1 = 1, nE_G
              iES = ( iS - 1 ) * nE_G + iE1
              CALL AccumulateEmissionFamilySource &
                ( nES, iES, iFamily, ChargeSign_ES(iES) * W2_Node(iES,iX), &
                  Chi(iES,iX), Dnu_0_Node(iES,iX), Dnu_Cap(iES,iX), dDnu_Eq_Cap(iES,iX), &
                  Dnu_0_Coeff(:,:,iMuonPoint), CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
            END DO
          END DO
        ELSE
          SFam1 = Zero
          SFam2 = Zero
          SFam3 = Zero
          DO iS = 1, nSpecies
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily = ( iS + 1 ) / 2
            DO iE1 = 1, nE_G
              iES                = ( iS - 1 ) * nE_G + iE1
              InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
              Val = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX)
              IF ( iFamily == 1 ) THEN
                SFam1 = SFam1 + Val
              ELSE IF ( iFamily == 2 ) THEN
                SFam2 = SFam2 + Val
              ELSE
                SFam3 = SFam3 + Val
              END IF
            END DO
          END DO
          S_Family(1) = SFam1
          S_Family(2) = SFam2
          S_Family(3) = SFam3
        END IF
        LepSFamily(:,iX)  = S_Family
        LepSrcCorr(:,iX)  = SourceCorrection
        LepGroupState(iX) = 1
        IF ( GroupHasFlavor(iGroup,iX) .AND. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
          nGroupFlavorActive = nGroupFlavorActive + 1
        END IF
      END DO

      ! --- GPU Kernel L1-b: Pass-1 parallel O(nE^2) flavor-scattering & IMD row sums ---
      IF ( nGroupFlavorActive > 0 ) THEN
        ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsFlav) THREAD_LIMIT(nThreadsFlav) &
        !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$OMP          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$OMP          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$OMP          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$ACC          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$ACC          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$ACC          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
        DO iPointChiralE2 = 1, nPointChiralE2
          iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
          iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
          iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
          IF ( LepGroupState(iX) /= 1 ) CYCLE
          IF ( .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
          iS1 = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE

          iMuonPoint  = MERGE( iX, 1, nMuonPts > 1 )
          iOff1       = ( iS1 - 1 ) * nE_G
          ChargeSign  = REAL( 3 - 2 * iChiral, DP )
          GroupTarget = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )

          IF ( HasAnyFlavScat(iX) ) THEN
            iS2             = iChiral + 2
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint) * Dnu_2 ) * OneMinusDnu_1 &
                                         + ( -TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint) * Dnu_1 ) * OneMinusDnu_2 )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                        + ( -( Gain * Dnu_0_2 * dDnu_Eq_A ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_A ) ) ) &
                        + ( -( Gain * dDnu_Eq_A * dDnu_Eq_B ) + Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                END IF
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                ELSE
                  RowSum = RowSum + Val
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,1,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,2,iMuonPoint) = RowCorr
          END IF

          IF ( Enabled(iProc_IMD,iX) ) THEN
            iS2             = 5 - iChiral
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( PreserveIMDProd(iX) .AND. .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * OneMinusDnu_1 ) * OneMinusDnu_2 &
                                         + ( -FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * Dnu_1 ) * Dnu_2 )
              END DO
            ELSE IF ( PreserveIMDProd(iX) ) THEN
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                CALL AccumulateFamilySource( Val, RowSum, RowCorr )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                UseSterbenz   = InSterbenz(iES_1,iX) .AND. InSterbenz_2
                IF ( UseSterbenz ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                FactorProd = .FALSE.
                IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                     .AND. ( Dnu_0_Node(iES_1,iX) > Zero ) .AND. ( Dnu_0_2 > Zero ) &
                     .AND. ( OneMinusDnu_0(iES_1,iX) > Zero ) .AND. ( OneMinusDnu_0_2 > Zero ) ) THEN
                  IF ( Loss >= TINY( Loss ) / Dnu_0_Node(iES_1,iX) ) THEN
                    ProdCoeff = Loss * Dnu_0_Node(iES_1,iX)
                    IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1,iX) ) THEN
                      ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1,iX)
                      IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_2 ) THEN
                        ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_2 ) * OneMinusDnu_1 ) * OneMinusDnu_2
                        FactorProd = .TRUE.
                      END IF
                    END IF
                  END IF
                END IF
                IF ( FactorProd ) THEN
                  AbsCurr = ( -Loss * Dnu_1 ) * Dnu_2
                  CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(1,iES_2,iMuonPoint), CoeffCorr(1,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(2,iES_2,iMuonPoint), CoeffCorr(2,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( AbsCurr, RowSum, RowCorr )
                ELSE
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,3,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,4,iMuonPoint) = RowCorr
          END IF
        END DO
      END IF

      ! --- GPU Kernel L1-c1: Flat per-point Pass-1 finalize, Defect & NodeWeight ---
      nNeedPath = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( iMuonPoint, iChiral, iE1, iE2, iES, iS, iFamily, &
      !$OMP          GroupTarget, ChargeSign, dS_e, dS_m, Val, DnuFraction, &
      !$OMP          S_Family, SourceCorrection, Defect, Def1, Def2, Def3, GroupResNorm, GroupDnuSum, &
      !$OMP          MuonDestrStep ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nSpecies, nES, dt ) &
      !$OMP REDUCTION( +: nNeedPath )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iMuonPoint, iChiral, iE1, iE2, iES, iS, iFamily, &
      !$ACC          GroupTarget, ChargeSign, dS_e, dS_m, Val, DnuFraction, &
      !$ACC          S_Family, SourceCorrection, Defect, Def1, Def2, Def3, GroupResNorm, GroupDnuSum, &
      !$ACC          MuonDestrStep ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nSpecies, nES, dt ) &
      !$ACC REDUCTION( +: nNeedPath )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
        GroupTarget      = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        S_Family         = LepSFamily(:,iX)
        SourceCorrection = LepSrcCorr(:,iX)
        MuonDestrStep(1) = LepMuonWeights(2,iX)
        MuonDestrStep(2) = LepMuonWeights(3,iX)

        IF ( GroupHasFlavor(iGroup,iX) ) THEN
          IF ( HasAnyFlavScat(iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,1,iMuonPoint)
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                  IF ( FlavRowSum(iE2,iChiral,2,iMuonPoint) /= Zero ) THEN
                    dS_m = ChargeSign * FlavRowSum(iE2,iChiral,2,iMuonPoint)
                    CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                    CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                  END IF
                ELSE
                  S_Family(1) = S_Family(1) + dS_e
                  S_Family(2) = S_Family(2) - dS_e
                END IF
              END DO
            END DO
          END IF
          IF ( Enabled(iProc_IMD,iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,3,iMuonPoint)
                CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                IF ( FlavRowSum(iE2,iChiral,4,iMuonPoint) /= Zero ) THEN
                  dS_m = ChargeSign * FlavRowSum(iE2,iChiral,4,iMuonPoint)
                  CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                END IF
              END DO
            END DO
          END IF
        END IF

        IF ( GroupTarget ) THEN
          CALL FinalizeFamilySource( nES, Dnu_0_Node(:,iX), Dnu_0_Coeff(:,:,iMuonPoint), &
                                     CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
        END IF

        Def1         = -dt * S_Family(1)
        Def2         = -dt * S_Family(2)
        Def3         = -dt * S_Family(3)
        GroupResNorm = Zero
        GroupDnuSum  = Zero
        DO iS = 1, nSpecies
          IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
          iFamily = ( iS + 1 ) / 2
          DO iE1 = 1, nE_G
            iES = ( iS - 1 ) * nE_G + iE1
            Val = ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX)
            IF ( iFamily == 1 ) THEN
              Def1 = Def1 + Val
            ELSE IF ( iFamily == 2 ) THEN
              Def2 = Def2 + Val
            ELSE
              Def3 = Def3 + Val
            END IF
            GroupResNorm = GroupResNorm + W2_Node(iES,iX) * ABS( RadRes(1,iES,iX) )
            GroupDnuSum  = GroupDnuSum  + W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX)
          END DO
        END DO
        Defect(1) = Def1
        Defect(2) = Def2
        Defect(3) = Def3

        IF ( ALL( Defect == Zero ) .AND. .NOT. ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) ) THEN
          LepFamilyCharge(:,iX) = LepFamilyCharge(:,iX) + dt * S_Family
          LepGroupState(iX)     = 0
          CYCLE
        END IF

        GroupResNorm = MAX( GroupResNorm, MAXVAL( ABS( Defect ) ) )
        DO iS = 1, nSpecies
          IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
          DO iE1 = 1, nE_G
            iES         = ( iS - 1 ) * nE_G + iE1
            DnuFraction = Zero
            IF ( GroupDnuSum > Zero ) THEN
              DnuFraction = W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX) / GroupDnuSum
            END IF
            NodeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
              * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction
            NodeDir(iES,iX) = ChargeSign_ES(iES) &
              * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)
          END DO
        END DO
        nNeedPath = nNeedPath + 1
      END DO

      ! --- GPU Kernel L1-c2: Parallel per-(iX,iFamily) sorted charge path (zero-division Batcher sort) ---
      nProbing = 0
      IF ( nNeedPath > 0 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsFam) THREAD_LIMIT(nThreadsFam) &
        !$OMP PRIVATE( iX, iFamily, iLocal, iES, nFamNodes, nBreakpoints, Error, nBad, &
        !$OMP          SortP, SortK, TwoP, TwoP_m1, TwoK, jStart, IdxBlock, IdxEnd, Idx0, Idx1, &
        !$OMP          iBreak, RefBreak, NodeA, NodeB, CapA, CapB, SwapPair, UseMatResp, &
        !$OMP          MuonDestrStep, MuonChange, MuonChargeWeight, MuonMatterWeight, &
        !$OMP          ChargeWeight_Loc, MatterWeight_Loc, DnuDirLocal, ValA, ValB, &
        !$OMP          SlopeSum, LossSlope, NewSlope, MinAbs, ChargeRef, &
        !$OMP          DnuChange, DnuBefore, DnuAfter, DnuDeparture, ChargeTerm ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointFamilies, dt, DnuMax )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iFamily, iLocal, iES, nFamNodes, nBreakpoints, Error, nBad, &
        !$ACC          SortP, SortK, TwoP, TwoP_m1, TwoK, jStart, IdxBlock, IdxEnd, Idx0, Idx1, &
        !$ACC          iBreak, RefBreak, NodeA, NodeB, CapA, CapB, SwapPair, UseMatResp, &
        !$ACC          MuonDestrStep, MuonChange, MuonChargeWeight, MuonMatterWeight, &
        !$ACC          ChargeWeight_Loc, MatterWeight_Loc, DnuDirLocal, ValA, ValB, &
        !$ACC          SlopeSum, LossSlope, NewSlope, MinAbs, ChargeRef, &
        !$ACC          DnuChange, DnuBefore, DnuAfter, DnuDeparture, ChargeTerm ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointFamilies, dt, DnuMax )
#endif
        DO iPointFamily = 1, nPointFamilies
          iX      = iX_Start + ( iPointFamily - 1 ) / nTotalFamilies
          iFamily = iPointFamily - ( iX - iX_Start ) * nTotalFamilies
          LepFamErr(iFamily,iX) = 0
          IF ( LepGroupState(iX) /= 1 ) CYCLE
          nFamNodes = LepFamilyCount(iFamily,iX)
          IF ( nFamNodes == 0 ) CYCLE

          nBreakpoints     = 2 * nFamNodes + 1
          MuonDestrStep(1) = LepMuonWeights(2,iX)
          MuonChange       = LepMuonWeights(4,iX)
          MuonChargeWeight = LepMuonWeights(5,iX)
          MuonMatterWeight = LepMuonWeights(6,iX)
          UseMatResp       = ( iFamily == 2 .AND. MuonDestrStep(1) > Zero )
          IF ( .NOT. ( dt >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) THEN
            LepFamErr(iFamily,iX) = 1
            CYCLE
          END IF

          nBad = 0
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( ABS( ChargeSign_ES(iES) ) /= One .OR. W2_Node(iES,iX) <= Zero &
                 .OR. dN_dDnu(iES,iX) <= Zero .OR. NodeWeight(iES,iX) < Zero &
                 .OR. Dnu_Map(iES,iX) < Zero .OR. Chi(iES,iX) < Zero ) THEN
              nBad = nBad + 1
            END IF
          END DO
          IF ( nBad > 0 ) THEN
            LepFamErr(iFamily,iX) = 1
            CYCLE
          END IF

          ChargeWeight_Loc = One
          MatterWeight_Loc = Zero
          IF ( UseMatResp ) THEN
            IF ( MuonChargeWeight < Zero .OR. MuonChargeWeight > One &
                 .OR. MuonMatterWeight < Zero .OR. MuonMatterWeight > One ) THEN
              LepFamErr(iFamily,iX) = 1
              CYCLE
            END IF
            ChargeWeight_Loc = MuonChargeWeight
            MatterWeight_Loc = MuonMatterWeight
          END IF

          nBad = 0
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( NodeWeight(iES,iX) == Zero ) THEN
              BreakPt(2*iLocal-1,iFamily,iX)    = Zero
              BreakPt(2*iLocal,  iFamily,iX)    = Zero
              BreakNode(2*iLocal-1,iFamily,iX)  = 0
              BreakNode(2*iLocal,  iFamily,iX)  = 0
              BreakAtCap(2*iLocal-1,iFamily,iX) = .FALSE.
              BreakAtCap(2*iLocal,  iFamily,iX) = .FALSE.
            ELSE
              DnuDirLocal = ChargeSign_ES(iES) * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) &
                            / dN_dDnu(iES,iX)
              IF ( .NOT. IsFiniteDP( DnuDirLocal ) .OR. DnuDirLocal == Zero ) THEN
                nBad = nBad + 1
              ELSE
                BreakPt(2*iLocal-1,iFamily,iX)    = -Dnu_Map(iES,iX) / DnuDirLocal
                BreakPt(2*iLocal,  iFamily,iX)    = ( DnuMax - Dnu_Map(iES,iX) ) / DnuDirLocal
                BreakNode(2*iLocal-1,iFamily,iX)  = iLocal
                BreakNode(2*iLocal,  iFamily,iX)  = iLocal
                BreakAtCap(2*iLocal-1,iFamily,iX) = .FALSE.
                BreakAtCap(2*iLocal,  iFamily,iX) = .TRUE.
              END IF
            END IF
          END DO
          BreakPt(nBreakpoints,iFamily,iX)    = Zero
          BreakNode(nBreakpoints,iFamily,iX)  = 0
          BreakAtCap(nBreakpoints,iFamily,iX) = .FALSE.
          IF ( nBad == 0 ) THEN
            DO iBreak = 1, nBreakpoints
              IF ( .NOT. IsFiniteDP( BreakPt(iBreak,iFamily,iX) ) ) nBad = nBad + 1
            END DO
          END IF
          IF ( nBad > 0 ) THEN
            LepFamErr(iFamily,iX) = 3
            CYCLE
          END IF

          ! Batcher's Odd-Even Mergesort (Knuth 5.2.2M) using power-of-2 bit masks
          ! and direct 2*SortK block stepping (zero integer division; bit-exact tie order).
          SortP = 1
          DO WHILE ( SortP < nBreakpoints )
            TwoP    = 2 * SortP
            TwoP_m1 = TwoP - 1
            SortK   = SortP
            DO WHILE ( SortK >= 1 )
              jStart = MERGE( 0, SortK, SortK == SortP )
              TwoK   = 2 * SortK
              DO IdxBlock = jStart, nBreakpoints - 1 - SortK, TwoK
                IF ( IAND( IdxBlock, TwoP_m1 ) + SortK >= TwoP ) CYCLE
                IdxEnd = MIN( IdxBlock + SortK - 1, nBreakpoints - 1 - SortK )
                DO Idx0 = IdxBlock, IdxEnd
                  Idx1  = Idx0 + SortK + 1
                  ValA  = BreakPt(Idx0+1,iFamily,iX)
                  ValB  = BreakPt(Idx1,  iFamily,iX)
                  NodeA = BreakNode(Idx0+1,iFamily,iX)
                  NodeB = BreakNode(Idx1,  iFamily,iX)
                  CapA  = BreakAtCap(Idx0+1,iFamily,iX)
                  CapB  = BreakAtCap(Idx1,  iFamily,iX)
                  SwapPair = ( ValA > ValB ) .OR. ( ValA == ValB .AND. &
                    ( NodeA > NodeB .OR. ( NodeA == NodeB .AND. ( CapA .AND. .NOT. CapB ) ) ) )
                  IF ( SwapPair ) THEN
                    BreakPt(Idx0+1,iFamily,iX)    = ValB
                    BreakPt(Idx1,  iFamily,iX)    = ValA
                    BreakNode(Idx0+1,iFamily,iX)  = NodeB
                    BreakNode(Idx1,  iFamily,iX)  = NodeA
                    BreakAtCap(Idx0+1,iFamily,iX) = CapB
                    BreakAtCap(Idx1,  iFamily,iX) = CapA
                  END IF
                END DO
              END DO
              SortK = ISHFT( SortK, -1 )
            END DO
            SortP = TwoP
          END DO

          ! Use node index iES in dDnu_Work(iES,iX) so families 1..3 write disjoint slots.
          SlopeSum = Zero
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( ChargeSign_ES(iES) < Zero ) THEN
              dDnu_Work(iES,iX) = NodeWeight(iES,iX)
              SlopeSum          = SlopeSum + NodeWeight(iES,iX)
            ELSE
              dDnu_Work(iES,iX) = Zero
            END IF
          END DO
          ChargeSlope(1,iFamily,iX) = SlopeSum
          DO iBreak = 1, nBreakpoints
            iLocal = BreakNode(iBreak,iFamily,iX)
            IF ( iLocal == 0 ) THEN
              ChargeSlope(iBreak+1,iFamily,iX) = SlopeSum
              CYCLE
            END IF
            iES       = FamilyNode(iLocal,iFamily,iX)
            LossSlope = dt * Chi(iES,iX) * ( NodeWeight(iES,iX) / dN_dDnu(iES,iX) )
            IF ( UseMatResp ) LossSlope = ChargeWeight_Loc * LossSlope
            IF ( BreakAtCap(iBreak,iFamily,iX) ) THEN
              NewSlope = NodeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
            ELSE
              NewSlope = MERGE( NodeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
            END IF
            SlopeSum                         = SlopeSum + ( NewSlope - dDnu_Work(iES,iX) )
            dDnu_Work(iES,iX)                = NewSlope
            ChargeSlope(iBreak+1,iFamily,iX) = SlopeSum
          END DO

          RefBreak = 1
          MinAbs   = ABS( BreakPt(1,iFamily,iX) )
          DO iBreak = 2, nBreakpoints
            IF ( ABS( BreakPt(iBreak,iFamily,iX) ) < MinAbs ) THEN
              MinAbs   = ABS( BreakPt(iBreak,iFamily,iX) )
              RefBreak = iBreak
            END IF
          END DO

          ChargeRef = Zero
          DO iLocal = 1, nFamNodes
            iES = FamilyNode(iLocal,iFamily,iX)
            IF ( NodeWeight(iES,iX) == Zero ) THEN
              DnuDirLocal = Zero
            ELSE
              DnuDirLocal = ChargeSign_ES(iES) * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) &
                            / dN_dDnu(iES,iX)
            END IF
            DnuChange    = MAX( -Dnu_Map(iES,iX), DnuDirLocal * BreakPt(RefBreak,iFamily,iX) )
            DnuBefore    = Dnu_Map(iES,iX) + DnuChange
            DnuAfter     = MIN( DnuMax, DnuBefore )
            DnuDeparture = DnuAfter - Dnu_0_Node(iES,iX)
            IF ( DnuBefore > Zero .AND. DnuBefore < DnuMax ) DnuDeparture = dDnu_Eq_Map(iES,iX) + DnuChange
            IF ( UseMatResp ) THEN
              ChargeTerm = dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * DnuChange &
                           + ChargeWeight_Loc * ( dt * Chi(iES,iX) * DnuDeparture )
            ELSE
              ChargeTerm = dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * DnuChange &
                           + dt * Chi(iES,iX) * DnuDeparture
            END IF
            ChargeRef = ChargeRef + ChargeSign_ES(iES) * W2_Node(iES,iX) * ChargeTerm
          END DO
          IF ( UseMatResp ) ChargeRef = ChargeRef - MatterWeight_Loc * MuonChange
          ChargeVal(RefBreak,iFamily,iX) = ChargeRef

          DO iBreak = RefBreak + 1, nBreakpoints
            ChargeVal(iBreak,iFamily,iX) = ChargeVal(iBreak-1,iFamily,iX) &
              + ChargeSlope(iBreak,iFamily,iX) * ( BreakPt(iBreak,iFamily,iX) - BreakPt(iBreak-1,iFamily,iX) )
          END DO
          DO iBreak = RefBreak - 1, 1, -1
            ChargeVal(iBreak,iFamily,iX) = ChargeVal(iBreak+1,iFamily,iX) &
              - ChargeSlope(iBreak+1,iFamily,iX) * ( BreakPt(iBreak+1,iFamily,iX) - BreakPt(iBreak,iFamily,iX) )
          END DO

          nBad = 0
          DO iBreak = 1, nBreakpoints
            IF ( .NOT. IsFiniteDP( ChargeVal(iBreak,iFamily,iX) ) ) nBad = nBad + 1
            IF ( .NOT. IsFiniteDP( ChargeSlope(iBreak,iFamily,iX) ) &
                 .OR. ChargeSlope(iBreak,iFamily,iX) < Zero ) nBad = nBad + 1
          END DO
          IF ( .NOT. IsFiniteDP( ChargeSlope(nBreakpoints+1,iFamily,iX) ) &
               .OR. ChargeSlope(nBreakpoints+1,iFamily,iX) < Zero ) nBad = nBad + 1
          IF ( nBad > 0 ) THEN
            LepFamErr(iFamily,iX) = 3
            CYCLE
          END IF
        END DO

        ! --- GPU Kernel L1-c3: Check family path errors, FlavorBound & initialize flavor probe ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
        !$OMP PRIVATE( iMuonPoint, iChiral, iFamily, iFlavor, nBreakpoints, Error, &
        !$OMP          HasFlav, FlavorOverflow, FamilyCount, MuonDestrStep, MuonChargeWeight, &
        !$OMP          FlavorBound, FlavorBoundLoc, E_Min, E_Max, E_Lo, RawExch, MappedExch ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup ) &
        !$OMP REDUCTION( +: nProbing )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iMuonPoint, iChiral, iFamily, iFlavor, nBreakpoints, Error, &
        !$ACC          HasFlav, FlavorOverflow, FamilyCount, MuonDestrStep, MuonChargeWeight, &
        !$ACC          FlavorBound, FlavorBoundLoc, E_Min, E_Max, E_Lo, RawExch, MappedExch ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup ) &
        !$ACC REDUCTION( +: nProbing )
#endif
        DO iX = iX_Start, iX_End
          IF ( LepGroupState(iX) /= 1 ) CYCLE
          Error = 0
          DO iFamily = 1, nTotalFamilies
            IF ( LepFamErr(iFamily,iX) /= 0 ) THEN
              Error = LepFamErr(iFamily,iX)
              EXIT
            END IF
          END DO
          IF ( Error /= 0 ) THEN
            LepErr(iX)        = Error
            LepReason(iX)     = iReason_LeptonInvert
            LepGroupState(iX) = 0
            CYCLE
          END IF

          iMuonPoint           = MERGE( iX, 1, nMuonPts > 1 )
          FamilyCount          = LepFamilyCount(:,iX)
          MuonDestrStep(2)     = LepMuonWeights(3,iX)
          MuonChargeWeight     = LepMuonWeights(5,iX)
          LepChargeParam(:,iX) = Zero
          HasFlav              = GroupHasFlavor(iGroup,iX)
          IF ( .NOT. HasFlav ) CYCLE

          ! Assemble FlavorBound from per-coefficient cached sums (zero O(nE^2) work per iteration).
          FlavorBound    = Zero
          FlavorOverflow = .FALSE.
          IF ( .NOT. ( MuonDestrStep(2) > Zero ) ) THEN
            DO iFlavor = 1, nFlavProcesses
              IF ( .NOT. Enabled(FlavorProcessIDOf(iFlavor),iX) .OR. FlavorOverflow ) CYCLE
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup .OR. FlavorOverflow ) CYCLE
                FlavorBoundLoc = FlavorBound_Cached(iChiral,iFlavor,iMuonPoint)
                IF ( FlavorOverflow_Cached(iChiral,iFlavor,iMuonPoint) .OR. .NOT. IsFiniteDP( FlavorBoundLoc ) ) THEN
                  FlavorBound    = HUGE( One )
                  FlavorOverflow = .TRUE.
                ELSE IF ( FlavorBoundLoc > HUGE( One ) - FlavorBound ) THEN
                  FlavorBound    = HUGE( One )
                  FlavorOverflow = .TRUE.
                ELSE
                  FlavorBound = FlavorBound + FlavorBoundLoc
                END IF
              END DO
            END DO
          END IF

          E_Min = MERGE( -HUGE( One ), -FlavorBound, MuonDestrStep(2) > Zero )
          E_Max = MERGE(  HUGE( One ),  FlavorBound, MuonDestrStep(2) > Zero )
          IF ( .NOT. IsFiniteDP( E_Min ) .OR. .NOT. IsFiniteDP( E_Max ) ) THEN
            LepErr(iX)        = 2
            LepReason(iX)     = iReason_FlavorInvert
            LepGroupState(iX) = 0
            CYCLE
          END IF

          DO iFamily = 1, 2
            nBreakpoints = 2 * FamilyCount(iFamily) + 1
            IF ( FamilyCount(iFamily) == 0 ) THEN
              Error = 2
              EXIT
            END IF
            IF ( ChargeSlope(1,iFamily,iX) == Zero ) THEN
              IF ( iFamily == 1 ) THEN
                E_Min = MAX( E_Min, ChargeVal(1,iFamily,iX) )
              ELSE IF ( MuonChargeWeight > Zero ) THEN
                RawExch = -ChargeVal(1,iFamily,iX)
                IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                  MappedExch = SIGN( HUGE( One ), RawExch )
                ELSE
                  MappedExch = RawExch / MuonChargeWeight
                END IF
                E_Max = MIN( E_Max, MappedExch )
              ELSE IF ( ChargeVal(1,iFamily,iX) > Zero ) THEN
                Error = 2
                EXIT
              END IF
            END IF
            IF ( ChargeSlope(nBreakpoints+1,iFamily,iX) == Zero ) THEN
              IF ( iFamily == 1 ) THEN
                E_Max = MIN( E_Max, ChargeVal(nBreakpoints,iFamily,iX) )
              ELSE IF ( MuonChargeWeight > Zero ) THEN
                RawExch = -ChargeVal(nBreakpoints,iFamily,iX)
                IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                  MappedExch = SIGN( HUGE( One ), RawExch )
                ELSE
                  MappedExch = RawExch / MuonChargeWeight
                END IF
                E_Min = MAX( E_Min, MappedExch )
              ELSE IF ( ChargeVal(nBreakpoints,iFamily,iX) < Zero ) THEN
                Error = 2
                EXIT
              END IF
            END IF
          END DO
          IF ( Error /= 0 .OR. E_Min > E_Max ) THEN
            LepErr(iX)        = 2
            LepReason(iX)     = iReason_FlavorInvert
            LepGroupState(iX) = 0
            CYCLE
          END IF

          E_Lo                  = MAX( E_Min, MIN( Zero, E_Max ) )
          LepProbeStage(iX)     = 0
          LepProbeFlags(1,iX)   = .FALSE.
          LepProbeFlags(2,iX)   = .TRUE.
          LepProbeFlags(3,iX)   = .TRUE.
          LepProbeFlags(4,iX)   = .FALSE.
          LepProbeIdx(1,iX)     = 1
          LepProbeIdx(2,iX)     = 2
          LepProbeIdx(3,iX)     = 0
          LepProbeIdx(4,iX)     = 0
          LepBreakFin(iX)       = 0
          LepProbeScalars(1,iX) = E_Min
          LepProbeScalars(2,iX) = E_Max
          LepProbeScalars(3,iX) = E_Lo
          LepProbeScalars(4,iX) = Zero
          LepProbeScalars(5,iX) = Zero
          LepProbeScalars(6,iX) = E_Lo
          LepProbeScalars(7,iX) = Zero
          LepProbeScalars(8,iX) = One
          LepProbeScalars(9,iX) = Zero
          LepProbeScalars(10,iX)= Zero
          LepProbeScalars(11:15,iX) = Zero
          LepSMuTry(iX)         = Zero
          nProbing              = nProbing + 1
        END DO
      END IF

      ! --- GPU Probe State Machine (stages 0..6): Flat per-point probe prep + parallel I_Flav_Try ---
      DO WHILE ( nProbing > 0 )
        nNeedFlavEval = 0
        nFlavSpecies  = MIN( 4, nSpecies )
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
        !$OMP PRIVATE( iMuonPoint, iFamily, iLocal, iS, iE1, iES, nFamNodes, Error, FamilyCount, &
        !$OMP          MuonChargeWeight, MuonDestrStep, E_Try, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$OMP          Lambda_Try, LambdaSlope, S_Mu_Try, Dnu_Raw_Node, LocalDeparture, Dnu_Raw ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, nFlavSpecies, dt, DnuMax ) &
        !$OMP REDUCTION( +: nNeedFlavEval )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iMuonPoint, iFamily, iLocal, iS, iE1, iES, nFamNodes, Error, FamilyCount, &
        !$ACC          MuonChargeWeight, MuonDestrStep, E_Try, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$ACC          Lambda_Try, LambdaSlope, S_Mu_Try, Dnu_Raw_Node, LocalDeparture, Dnu_Raw ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, nFlavSpecies, dt, DnuMax ) &
        !$ACC REDUCTION( +: nNeedFlavEval )
#endif
        DO iX = iX_Start, iX_End
          IF ( LepProbeStage(iX) < 0 ) CYCLE
          iMuonPoint       = MERGE( iX, 1, nMuonPts > 1 )
          FamilyCount      = LepFamilyCount(:,iX)
          MuonDestrStep(2) = LepMuonWeights(3,iX)
          MuonChargeWeight = LepMuonWeights(5,iX)
          E_Try            = LepProbeScalars(6,iX)
          ProbeRightLimit  = LepProbeFlags(2,iX)
          WriteToRef       = LepProbeFlags(3,iX)
          SkipDnuCur       = LepProbeFlags(4,iX)

          CALL InvertFlavorChargePaths &
            ( FamilyCount, BreakPt(:,:,iX), ChargeVal(:,:,iX), ChargeSlope(:,:,iX), &
              MuonChargeWeight, E_Try, ProbeRightLimit, Lambda_Try, LambdaSlope, Error )
          IF ( Error /= 0 ) THEN
            LepErr(iX)        = Error
            LepReason(iX)     = iReason_FlavorInvert
            LepGroupState(iX) = 0
            LepProbeStage(iX) = -1
            CYCLE
          END IF
          LepLambda(:,3,iX) = Lambda_Try

          IF ( .NOT. SkipDnuCur ) THEN
            S_Mu_Try = Zero
            DO iES = 1, nES
              Dnu_Hi(iES,iMuonPoint) = Zero
            END DO
            DO iFamily = 1, 2
              nFamNodes = FamilyCount(iFamily)
              DO iLocal = 1, nFamNodes
                iES                    = FamilyNode(iLocal, iFamily, iX)
                Dnu_Raw_Node           = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                Dnu_Hi(iES,iMuonPoint) = MIN( DnuMax, MAX( Zero, Dnu_Raw_Node ) )
                IF ( MuonDestrStep(2) > Zero .AND. iFamily == 2 ) THEN
                  LocalDeparture = Dnu_Hi(iES,iMuonPoint) - Dnu_0_Node(iES,iX)
                  IF ( Dnu_Raw_Node > Zero .AND. Dnu_Raw_Node < DnuMax ) LocalDeparture = &
                    dDnu_Eq_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                  S_Mu_Try = S_Mu_Try - ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * LocalDeparture
                END IF
              END DO
            END DO
            IF ( MuonDestrStep(2) > Zero ) S_Mu_Try = dt * S_Mu_Try
            LepSMuTry(iX) = S_Mu_Try
            IF ( WriteToRef ) THEN
              DO iES = 1, nES
                Dnu_Lo(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint)
              END DO
            END IF

            DO iS = 1, nFlavSpecies
              iFamily = ( iS + 1 ) / 2
              DO iE1 = 1, nE_G
                iES     = ( iS - 1 ) * nE_G + iE1
                Dnu_Raw = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                IF ( Dnu_Raw > Zero .AND. Dnu_Raw < DnuMax ) THEN
                  dDnu_Eq_Flav(iES,iMuonPoint) = dDnu_Eq_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Try(iFamily)
                ELSE
                  dDnu_Eq_Flav(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint) - Dnu_0_Node(iES,iX)
                END IF
                OneMinusDnu_Flav(iES,iMuonPoint) = One - Dnu_Hi(iES,iMuonPoint)
                InSterbenz(iES,iX)               = InSterbenzInterval( Dnu_Hi(iES,iMuonPoint), Dnu_0_Node(iES,iX) )
              END DO
            END DO
            nNeedFlavEval = nNeedFlavEval + 1
          END IF
        END DO

        IF ( nNeedFlavEval > 0 ) THEN
          ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsFlav) THREAD_LIMIT(nThreadsFlav) &
          !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
          !$OMP          Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_B, dDnu_Eq_1, &
          !$OMP          Gain, Loss, LocalSum ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
          !$ACC          Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_B, dDnu_Eq_1, &
          !$ACC          Gain, Loss, LocalSum ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
          DO iPointChiralE2 = 1, nPointChiralE2
            iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
            iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
            iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
            IF ( LepProbeStage(iX) < 0 .OR. LepProbeFlags(4,iX) ) CYCLE
            iS1 = iChiral
            IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
            iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
            iOff1      = ( iS1 - 1 ) * nE_G

            IF ( HasAnyFlavScat(iX) ) THEN
              iS2           = iChiral + 2
              iES_2         = ( iS2 - 1 ) * nE_G + iE2
              Dnu_2         = Dnu_Hi(iES_2,iMuonPoint)
              OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iMuonPoint)
              LocalSum      = Zero
              DO iE1 = 1, nE_G
                Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1 = iOff1 + iE1
                IF ( InSterbenz(iES_2,iX) .AND. InSterbenz(iES_1,iX) ) THEN
                  Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                  OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                  dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iMuonPoint)
                  dDnu_Eq_1       = dDnu_Eq_Flav(iES_1,iMuonPoint)
                  LocalSum = LocalSum + ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B &
                                          + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                                        + ( -( Gain * Dnu_0_2 * dDnu_Eq_1 ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_1 ) ) ) &
                                        + ( -( Gain * dDnu_Eq_1 * dDnu_Eq_B ) + Loss * dDnu_Eq_1 * dDnu_Eq_B )
                ELSE
                  LocalSum = LocalSum + ( Gain * Dnu_2 ) * OneMinusDnu_Flav(iES_1,iMuonPoint) &
                                      + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * OneMinusDnu_2
                END IF
              END DO
              FlavRowSum(iE2,iChiral,1,iMuonPoint) = LocalSum
            END IF

            IF ( Enabled(iProc_IMD,iX) ) THEN
              iS2           = 5 - iChiral
              iES_2         = ( iS2 - 1 ) * nE_G + iE2
              Dnu_2         = Dnu_Hi(iES_2,iMuonPoint)
              OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iMuonPoint)
              LocalSum      = Zero
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1 = iOff1 + iE1
                IF ( InSterbenz(iES_2,iX) .AND. InSterbenz(iES_1,iX) ) THEN
                  Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                  OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                  dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iMuonPoint)
                  dDnu_Eq_1       = dDnu_Eq_Flav(iES_1,iMuonPoint)
                  LocalSum = LocalSum + ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                                        + ( Gain * dDnu_Eq_1 * dDnu_Eq_B - Loss * dDnu_Eq_1 * dDnu_Eq_B )
                ELSE
                  LocalSum = LocalSum + ( Gain * OneMinusDnu_Flav(iES_1,iMuonPoint) ) * OneMinusDnu_2 &
                                      + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * Dnu_2
                END IF
              END DO
              FlavRowSum(iE2,iChiral,3,iMuonPoint) = LocalSum
            END IF
          END DO
        END IF

        ! --- GPU Kernel L2-c: Advance flavor probe state machine per point ---
        nProbing = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
        !$OMP PRIVATE( iMuonPoint, iChiral, iE2, ProbeStage, FamilyCount, nBreak_e, nBreak_m, &
        !$OMP          iBreak_e, iBreak_m, Step_e, Step_m, nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, &
        !$OMP          HasBreak_e, HasBreak_m, PickElec, FoundRoot, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$OMP          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
        !$OMP          E_Min, E_Max, E_Lo, E_Hi, E_End, E_Try, E_Last, Dir_E, RayStep, Poly_C0, &
        !$OMP          I_Flav_Try, S_Mu_Try, Q_Try, Q_Hi, Q_Mid, ChargeSign, LocalSum, &
        !$OMP          E_Break_e, E_Break_m, RawExch, BreakpointExchange ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, dt ) &
        !$OMP REDUCTION( +: nProbing )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iMuonPoint, iChiral, iE2, ProbeStage, FamilyCount, nBreak_e, nBreak_m, &
        !$ACC          iBreak_e, iBreak_m, Step_e, Step_m, nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, &
        !$ACC          HasBreak_e, HasBreak_m, PickElec, FoundRoot, ProbeRightLimit, WriteToRef, SkipDnuCur, &
        !$ACC          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
        !$ACC          E_Min, E_Max, E_Lo, E_Hi, E_End, E_Try, E_Last, Dir_E, RayStep, Poly_C0, &
        !$ACC          I_Flav_Try, S_Mu_Try, Q_Try, Q_Hi, Q_Mid, ChargeSign, LocalSum, &
        !$ACC          E_Break_e, E_Break_m, RawExch, BreakpointExchange ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, dt ) &
        !$ACC REDUCTION( +: nProbing )
#endif
        DO iX = iX_Start, iX_End
          IF ( LepProbeStage(iX) < 0 ) CYCLE
          iMuonPoint         = MERGE( iX, 1, nMuonPts > 1 )
          ProbeStage         = LepProbeStage(iX)
          FamilyCount        = LepFamilyCount(:,iX)
          MuonDestrStep(2)   = LepMuonWeights(3,iX)
          MuonChange         = LepMuonWeights(4,iX)
          MuonChargeWeight   = LepMuonWeights(5,iX)
          FlavorSourceWeight = LepMuonWeights(7,iX)
          MuonSourceWeight   = LepMuonWeights(8,iX)
          E_Min              = LepProbeScalars(1,iX)
          E_Max              = LepProbeScalars(2,iX)
          E_Lo               = LepProbeScalars(3,iX)
          E_End              = LepProbeScalars(5,iX)
          E_Try              = LepProbeScalars(6,iX)
          E_Last             = LepProbeScalars(7,iX)
          Dir_E              = LepProbeScalars(8,iX)
          RayStep            = LepProbeScalars(9,iX)
          Poly_C0            = LepProbeScalars(10,iX)
          iE_Lo              = LepProbeIdx(1,iX)
          iE_Hi              = LepProbeIdx(2,iX)
          iMid               = LepProbeIdx(3,iX)
          nBreakAll          = LepProbeIdx(4,iX)
          nBreakFin          = LepBreakFin(iX)
          FoundRoot          = LepProbeFlags(1,iX)
          ProbeRightLimit    = LepProbeFlags(2,iX)
          WriteToRef         = LepProbeFlags(3,iX)
          SkipDnuCur         = LepProbeFlags(4,iX)
          S_Mu_Try           = LepSMuTry(iX)

          IF ( .NOT. SkipDnuCur ) THEN
            I_Flav_Try = Zero
            IF ( HasAnyFlavScat(iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalSum   = Zero
                DO iE2 = 1, nE_G
                  LocalSum = LocalSum + FlavRowSum(iE2,iChiral,1,iMuonPoint)
                END DO
                I_Flav_Try = I_Flav_Try + ChargeSign * LocalSum
              END DO
            END IF
            IF ( Enabled(iProc_IMD,iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalSum   = Zero
                DO iE2 = 1, nE_G
                  LocalSum = LocalSum + FlavRowSum(iE2,iChiral,3,iMuonPoint)
                END DO
                I_Flav_Try = I_Flav_Try + ChargeSign * LocalSum
              END DO
            END IF
            LepProbeScalars(13,iX) = I_Flav_Try
          ELSE
            I_Flav_Try = LepProbeScalars(13,iX)
          END IF

          IF ( ProbeStage == 0 ) THEN
            LepLambda(:,1,iX)      = LepLambda(:,3,iX)
            LepProbeScalars(11,iX) = I_Flav_Try
            LepProbeScalars(14,iX) = S_Mu_Try
            IF ( MuonDestrStep(2) > Zero ) THEN
              Poly_C0 = E_Lo - FlavorSourceWeight * dt * I_Flav_Try - MuonSourceWeight * ( S_Mu_Try - MuonChange )
            ELSE
              Poly_C0 = E_Lo - dt * I_Flav_Try
            END IF
            LepProbeScalars(10,iX) = Poly_C0
            FoundRoot              = ( Poly_C0 == Zero )
            IF ( FoundRoot ) THEN
              LepChargeParam(1:2,iX) = LepLambda(:,3,iX)
              LepProbeFlags(1,iX)    = .TRUE.
              LepProbeStage(iX)      = -1
              CYCLE
            END IF
            Dir_E    = MERGE( -One, One, Poly_C0 > Zero )
            E_End    = MERGE( E_Min, E_Max, Dir_E < Zero )
            nBreak_e = 2 * FamilyCount(1) + 1
            nBreak_m = 2 * FamilyCount(2) + 1
            IF ( Dir_E > Zero ) THEN
              iBreak_e = 1;        Step_e = 1
              iBreak_m = nBreak_m; Step_m = -1
            ELSE
              iBreak_e = nBreak_e; Step_e = -1
              iBreak_m = 1;        Step_m = 1
            END IF

            nBreakAll                     = 1
            FlavBreakPt(1,iMuonPoint)     = E_Lo
            E_Break_e                     = Zero
            E_Break_m                     = Zero
            DO
              HasBreak_e = .FALSE.
              DO WHILE ( iBreak_e >= 1 .AND. iBreak_e <= nBreak_e )
                E_Break_e = ChargeVal(iBreak_e,1,iX)
                IF ( Dir_E > Zero ) THEN
                  IF ( E_Break_e <= E_Lo ) THEN
                    iBreak_e = iBreak_e + Step_e
                  ELSE IF ( E_Break_e < E_End ) THEN
                    HasBreak_e = .TRUE.
                    EXIT
                  ELSE
                    iBreak_e = nBreak_e + 1
                  END IF
                ELSE
                  IF ( E_Break_e >= E_Lo ) THEN
                    iBreak_e = iBreak_e + Step_e
                  ELSE IF ( E_Break_e > E_End ) THEN
                    HasBreak_e = .TRUE.
                    EXIT
                  ELSE
                    iBreak_e = 0
                  END IF
                END IF
              END DO

              HasBreak_m = .FALSE.
              IF ( MuonChargeWeight > Zero ) THEN
                DO WHILE ( iBreak_m >= 1 .AND. iBreak_m <= nBreak_m )
                  RawExch = -ChargeVal(iBreak_m,2,iX)
                  IF ( ABS( RawExch ) >= HUGE( One ) * MuonChargeWeight ) THEN
                    E_Break_m = SIGN( HUGE( One ), RawExch )
                  ELSE
                    E_Break_m = RawExch / MuonChargeWeight
                  END IF
                  IF ( Dir_E > Zero ) THEN
                    IF ( E_Break_m <= E_Lo ) THEN
                      iBreak_m = iBreak_m + Step_m
                    ELSE IF ( E_Break_m < E_End ) THEN
                      HasBreak_m = .TRUE.
                      EXIT
                    ELSE
                      iBreak_m = 0
                    END IF
                  ELSE
                    IF ( E_Break_m >= E_Lo ) THEN
                      iBreak_m = iBreak_m + Step_m
                    ELSE IF ( E_Break_m > E_End ) THEN
                      HasBreak_m = .TRUE.
                      EXIT
                    ELSE
                      iBreak_m = nBreak_m + 1
                    END IF
                  END IF
                END DO
              END IF

              IF ( .NOT. HasBreak_e .AND. .NOT. HasBreak_m ) EXIT
              IF ( HasBreak_e .AND. HasBreak_m ) THEN
                PickElec = MERGE( E_Break_e <= E_Break_m, E_Break_e >= E_Break_m, Dir_E > Zero )
              ELSE
                PickElec = HasBreak_e
              END IF
              IF ( PickElec ) THEN
                BreakpointExchange = E_Break_e
                iBreak_e           = iBreak_e + Step_e
              ELSE
                BreakpointExchange = E_Break_m
                iBreak_m           = iBreak_m + Step_m
              END IF
              IF ( ( Dir_E > Zero .AND. BreakpointExchange > FlavBreakPt(nBreakAll,iMuonPoint) ) &
                   .OR. ( Dir_E < Zero .AND. BreakpointExchange < FlavBreakPt(nBreakAll,iMuonPoint) ) ) THEN
                nBreakAll                        = nBreakAll + 1
                FlavBreakPt(nBreakAll,iMuonPoint)= BreakpointExchange
              END IF
            END DO
            IF ( ( Dir_E > Zero .AND. E_End > FlavBreakPt(nBreakAll,iMuonPoint) ) &
                 .OR. ( Dir_E < Zero .AND. E_End < FlavBreakPt(nBreakAll,iMuonPoint) ) ) THEN
              nBreakAll                        = nBreakAll + 1
              FlavBreakPt(nBreakAll,iMuonPoint)= E_End
            END IF

            IF ( nBreakAll < 2 ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF

            IF ( nBreakAll == 2 .AND. ABS( FlavBreakPt(2,iMuonPoint) ) == HUGE( One ) ) THEN
              nBreakFin       = 1
              E_Last          = FlavBreakPt(1,iMuonPoint)
              RayStep         = MAX( One, ABS( E_Last ), ABS( Poly_C0 ) )
              E_Try           = E_Last + Dir_E * RayStep
              IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
              ProbeStage      = 6
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .FALSE.
              SkipDnuCur      = .FALSE.
            ELSE
              iE_Lo           = 1
              iE_Hi           = 2
              ProbeStage      = 1
              E_Try           = FlavBreakPt(2,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .FALSE.
              SkipDnuCur      = .FALSE.
            END IF
          ELSE IF ( ProbeStage == 1 ) THEN
            LepLambda(:,2,iX)      = LepLambda(:,3,iX)
            LepProbeScalars(12,iX) = I_Flav_Try
            LepProbeScalars(15,iX) = S_Mu_Try
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Try = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Try = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Try ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            Q_Hi = Q_Try
            IF ( Q_Hi >= Zero ) THEN
              FoundRoot       = .TRUE.
              ProbeStage      = 4
              E_Try           = FlavBreakPt(1,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .TRUE.
              SkipDnuCur      = .TRUE.
            ELSE IF ( nBreakAll == 2 ) THEN
              LepProbeFlags(1,iX) = .FALSE.
              LepProbeStage(iX)   = -1
              CYCLE
            ELSE
              nBreakFin = nBreakAll
              IF ( ABS( FlavBreakPt(nBreakAll,iMuonPoint) ) == HUGE( One ) .AND. nBreakAll >= 3 ) &
                nBreakFin = nBreakAll - 1
              IF ( nBreakFin > 2 ) THEN
                ProbeStage      = 2
                E_Try           = FlavBreakPt(nBreakFin,iMuonPoint)
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .FALSE.
                SkipDnuCur      = .FALSE.
              ELSE IF ( nBreakFin < nBreakAll ) THEN
                E_Last  = FlavBreakPt(nBreakFin,iMuonPoint)
                RayStep = MAX( One, ABS( E_Last ), -Q_Hi )
                E_Try   = E_Last + Dir_E * RayStep
                IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                  LepErr(iX)        = 2
                  LepReason(iX)     = iReason_FlavorInvert
                  LepGroupState(iX) = 0
                  LepProbeStage(iX) = -1
                  CYCLE
                END IF
                ProbeStage      = 6
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .FALSE.
                SkipDnuCur      = .FALSE.
              ELSE
                LepProbeFlags(1,iX) = .FALSE.
                LepProbeStage(iX)   = -1
                CYCLE
              END IF
            END IF
          ELSE IF ( ProbeStage == 2 ) THEN
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Mid = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Mid = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Mid ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            IF ( Q_Mid >= Zero ) THEN
              iE_Lo = 2
              iE_Hi = nBreakFin
              IF ( iE_Hi - iE_Lo > 1 ) THEN
                iMid            = ( iE_Lo + iE_Hi ) / 2
                ProbeStage      = 3
                E_Try           = FlavBreakPt(iMid,iMuonPoint)
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .FALSE.
                SkipDnuCur      = .FALSE.
              ELSE
                FoundRoot       = .TRUE.
                ProbeStage      = 4
                E_Try           = FlavBreakPt(iE_Lo,iMuonPoint)
                ProbeRightLimit = ( Dir_E > Zero )
                WriteToRef      = .TRUE.
                SkipDnuCur      = .FALSE.
              END IF
            ELSE IF ( nBreakFin < nBreakAll ) THEN
              E_Last  = FlavBreakPt(nBreakFin,iMuonPoint)
              RayStep = MAX( One, ABS( E_Last ), -Q_Mid )
              E_Try   = E_Last + Dir_E * RayStep
              IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
              ProbeStage      = 6
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .FALSE.
              SkipDnuCur      = .FALSE.
            ELSE
              LepProbeFlags(1,iX) = .FALSE.
              LepProbeStage(iX)   = -1
              CYCLE
            END IF
          ELSE IF ( ProbeStage == 6 ) THEN
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Try = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Try = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Try ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            IF ( Q_Try >= Zero ) THEN
              FlavBreakPt(nBreakAll,iMuonPoint) = E_Try
              iE_Lo           = nBreakFin
              iE_Hi           = nBreakAll
              FoundRoot       = .TRUE.
              ProbeStage      = 4
              E_Try           = FlavBreakPt(iE_Lo,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .TRUE.
              SkipDnuCur      = .FALSE.
            ELSE
              IF ( RayStep >= HUGE( One ) * 0.25_DP ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
              RayStep = Two * RayStep
              E_Try   = E_Last + Dir_E * RayStep
              IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                LepErr(iX)        = 2
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                LepProbeStage(iX) = -1
                CYCLE
              END IF
            END IF
          ELSE IF ( ProbeStage == 3 ) THEN
            IF ( MuonDestrStep(2) > Zero ) THEN
              Q_Mid = Dir_E * ( E_Try - FlavorSourceWeight * dt * I_Flav_Try &
                              - MuonSourceWeight * ( S_Mu_Try - MuonChange ) )
            ELSE
              Q_Mid = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Mid ) ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              LepProbeStage(iX) = -1
              CYCLE
            END IF
            IF ( Q_Mid >= Zero ) THEN
              iE_Hi = iMid
            ELSE
              iE_Lo = iMid
            END IF
            IF ( iE_Hi - iE_Lo > 1 ) THEN
              iMid  = ( iE_Lo + iE_Hi ) / 2
              E_Try = FlavBreakPt(iMid,iMuonPoint)
            ELSE
              FoundRoot       = .TRUE.
              ProbeStage      = 4
              E_Try           = FlavBreakPt(iE_Lo,iMuonPoint)
              ProbeRightLimit = ( Dir_E > Zero )
              WriteToRef      = .TRUE.
              SkipDnuCur      = .FALSE.
            END IF
          ELSE IF ( ProbeStage == 4 ) THEN
            LepLambda(:,1,iX)     = LepLambda(:,3,iX)
            E_Lo                  = FlavBreakPt(iE_Lo,iMuonPoint)
            E_Hi                  = FlavBreakPt(iE_Hi,iMuonPoint)
            LepProbeScalars(3,iX) = E_Lo
            LepProbeScalars(4,iX) = E_Hi
            IF ( SkipDnuCur ) THEN
              LepProbeFlags(1,iX) = FoundRoot
              LepProbeStage(iX)   = -1
              CYCLE
            ELSE
              LepProbeScalars(11,iX) = I_Flav_Try
              LepProbeScalars(14,iX) = S_Mu_Try
              ProbeStage             = 5
              E_Try                  = E_Hi
              ProbeRightLimit        = ( Dir_E > Zero )
              WriteToRef             = .FALSE.
              SkipDnuCur             = .FALSE.
            END IF
          ELSE
            LepLambda(:,2,iX)      = LepLambda(:,3,iX)
            LepProbeScalars(12,iX) = I_Flav_Try
            LepProbeScalars(15,iX) = S_Mu_Try
            LepProbeFlags(1,iX)    = FoundRoot
            LepProbeStage(iX)      = -1
            CYCLE
          END IF

          LepProbeStage(iX)     = ProbeStage
          LepProbeIdx(1,iX)     = iE_Lo
          LepProbeIdx(2,iX)     = iE_Hi
          LepProbeIdx(3,iX)     = iMid
          LepProbeIdx(4,iX)     = nBreakAll
          LepBreakFin(iX)       = nBreakFin
          LepProbeFlags(1,iX)   = FoundRoot
          LepProbeFlags(2,iX)   = ProbeRightLimit
          LepProbeFlags(3,iX)   = WriteToRef
          LepProbeFlags(4,iX)   = SkipDnuCur
          LepProbeScalars(5,iX) = E_End
          LepProbeScalars(6,iX) = E_Try
          LepProbeScalars(7,iX) = E_Last
          LepProbeScalars(8,iX) = Dir_E
          LepProbeScalars(9,iX) = RayStep
          nProbing              = nProbing + 1
        END DO
      END DO

      ! --- GPU Kernel L3-a: Flat per-point segment dDnu_Seg for flavor quadratic ---
      nNeedSegment = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( iMuonPoint, iFamily, iLocal, iES, nFamNodes, FamilyCount, Lambda_Lo, Lambda_Hi, &
      !$OMP          Dnu_Raw_Lo, Dnu_Raw_Hi ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nES, DnuMax ) &
      !$OMP REDUCTION( +: nNeedSegment )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iMuonPoint, iFamily, iLocal, iES, nFamNodes, FamilyCount, Lambda_Lo, Lambda_Hi, &
      !$ACC          Dnu_Raw_Lo, Dnu_Raw_Hi ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nES, DnuMax ) &
      !$ACC REDUCTION( +: nNeedSegment )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        IF ( .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
        IF ( .NOT. ( LepProbeFlags(1,iX) .AND. LepProbeScalars(10,iX) /= Zero ) ) CYCLE
        iMuonPoint  = MERGE( iX, 1, nMuonPts > 1 )
        FamilyCount = LepFamilyCount(:,iX)
        Lambda_Lo   = LepLambda(:,1,iX)
        Lambda_Hi   = LepLambda(:,2,iX)
        DO iES = 1, nES
          dDnu_Seg(iES,iMuonPoint) = Zero
        END DO
        DO iFamily = 1, 2
          nFamNodes = FamilyCount(iFamily)
          DO iLocal = 1, nFamNodes
            iES        = FamilyNode(iLocal,iFamily,iX)
            Dnu_Raw_Lo = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Lo(iFamily)
            Dnu_Raw_Hi = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Hi(iFamily)
            dDnu_Seg(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint) - Dnu_Lo(iES,iMuonPoint)
            IF ( Dnu_Raw_Lo >= Zero .AND. Dnu_Raw_Lo <= DnuMax .AND. Dnu_Raw_Hi >= Zero .AND. Dnu_Raw_Hi <= DnuMax ) &
              dDnu_Seg(iES,iMuonPoint) = NodeDir(iES,iX) * ( Lambda_Hi(iFamily) - Lambda_Lo(iFamily) )
          END DO
        END DO
        nNeedSegment = nNeedSegment + 1
      END DO

      ! --- GPU Kernel L3-b: Parallel O(nE^2) linear & quadratic flavor-current coefficients on [0,1] ---
      IF ( nNeedSegment > 0 ) THEN
        ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsFlav) THREAD_LIMIT(nThreadsFlav) &
        !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$OMP          Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Gain, Loss, LocalLin, LocalQuad ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$ACC          Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, dDnu_1, dDnu_2, Gain, Loss, LocalLin, LocalQuad ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
        DO iPointChiralE2 = 1, nPointChiralE2
          iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
          iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
          iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
          IF ( LepGroupState(iX) /= 1 .OR. .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
          IF ( .NOT. ( LepProbeFlags(1,iX) .AND. LepProbeScalars(10,iX) /= Zero ) ) CYCLE
          iS1 = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
          iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
          iOff1      = ( iS1 - 1 ) * nE_G

          IF ( HasAnyFlavScat(iX) ) THEN
            iS2           = iChiral + 2
            iES_2         = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2         = Dnu_Lo(iES_2,iMuonPoint)
            OneMinusDnu_2 = One - Dnu_2
            dDnu_2        = dDnu_Seg(iES_2,iMuonPoint)
            LocalLin      = Zero
            LocalQuad     = Zero
            DO iE1 = 1, nE_G
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu_Lo(iES_1,iMuonPoint)
              OneMinusDnu_1 = One - Dnu_1
              dDnu_1        = dDnu_Seg(iES_1,iMuonPoint)
              Gain          = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
              Loss          = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
              LocalLin      = LocalLin  + ( -Gain * Dnu_2 * dDnu_1 - Loss * OneMinusDnu_2 * dDnu_1 ) &
                                        + (  Gain * OneMinusDnu_1 * dDnu_2 + Loss * Dnu_1 * dDnu_2 )
              LocalQuad     = LocalQuad + ( Loss - Gain ) * dDnu_1 * dDnu_2
            END DO
            FlavRowSum(iE2,iChiral,1,iMuonPoint) = LocalLin
            FlavRowSum(iE2,iChiral,2,iMuonPoint) = LocalQuad
          END IF

          IF ( Enabled(iProc_IMD,iX) ) THEN
            iS2           = 5 - iChiral
            iES_2         = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2         = Dnu_Lo(iES_2,iMuonPoint)
            OneMinusDnu_2 = One - Dnu_2
            dDnu_2        = dDnu_Seg(iES_2,iMuonPoint)
            LocalLin      = Zero
            LocalQuad     = Zero
            DO iE1 = 1, nE_G
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu_Lo(iES_1,iMuonPoint)
              OneMinusDnu_1 = One - Dnu_1
              dDnu_1        = dDnu_Seg(iES_1,iMuonPoint)
              Gain          = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
              Loss          = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
              LocalLin      = LocalLin  + ( -Gain * OneMinusDnu_2 * dDnu_1 - Loss * Dnu_2 * dDnu_1 ) &
                                        + ( -Gain * OneMinusDnu_1 * dDnu_2 - Loss * Dnu_1 * dDnu_2 )
              LocalQuad     = LocalQuad + ( Gain - Loss ) * dDnu_1 * dDnu_2
            END DO
            FlavRowSum(iE2,iChiral,3,iMuonPoint) = LocalLin
            FlavRowSum(iE2,iChiral,4,iMuonPoint) = LocalQuad
          END IF
        END DO
      END IF

      ! --- GPU Kernel L3-c: Flat per-point quadratic solve, lepton update & Pass-2 EmAb ---
      nGroupFlavorActive = 0
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( iMuonPoint, iChiral, iE1, iE2, iFamily, iLocal, iES, iS, nFamNodes, nBreakpoints, Piece, Error, &
      !$OMP          HasFlav, FoundRoot, GroupTarget, FamilyCount, ChargeParameter, &
      !$OMP          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
      !$OMP          E_Lo, E_Hi, Dir_E, Poly_C0, Poly_C1, Poly_C2, Q_Hi, dE_Seg, RootFrac, E_Root, &
      !$OMP          I_Flav_Lo, I_Flav_Hi, S_Mu_Lo, S_Mu_Hi, dI_Flav_Lin, dI_Flav_Quad, &
      !$OMP          ChargeSign, LocalLin, LocalQuad, ConsSlope2, SrcSlope2, DenomSlope, ConsFrac, &
      !$OMP          Dnu_Raw_Lo, Dnu_Raw_Hi, Dnu_New, Val, &
      !$OMP          EndPoly, EndScale, Lambda_Lo, Lambda_Hi, LambdaSlope, &
      !$OMP          InvSlope, S_Family, SourceCorrection, SFam1, SFam2, SFam3 ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nSpecies, nES, dt, DnuMax ) &
      !$OMP REDUCTION( +: nGroupFlavorActive )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iMuonPoint, iChiral, iE1, iE2, iFamily, iLocal, iES, iS, nFamNodes, nBreakpoints, Piece, Error, &
      !$ACC          HasFlav, FoundRoot, GroupTarget, FamilyCount, ChargeParameter, &
      !$ACC          MuonDestrStep, MuonChange, MuonChargeWeight, FlavorSourceWeight, MuonSourceWeight, &
      !$ACC          E_Lo, E_Hi, Dir_E, Poly_C0, Poly_C1, Poly_C2, Q_Hi, dE_Seg, RootFrac, E_Root, &
      !$ACC          I_Flav_Lo, I_Flav_Hi, S_Mu_Lo, S_Mu_Hi, dI_Flav_Lin, dI_Flav_Quad, &
      !$ACC          ChargeSign, LocalLin, LocalQuad, ConsSlope2, SrcSlope2, DenomSlope, ConsFrac, &
      !$ACC          Dnu_Raw_Lo, Dnu_Raw_Hi, Dnu_New, Val, &
      !$ACC          EndPoly, EndScale, Lambda_Lo, Lambda_Hi, LambdaSlope, &
      !$ACC          InvSlope, S_Family, SourceCorrection, SFam1, SFam2, SFam3 ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nSpecies, nES, dt, DnuMax ) &
      !$ACC REDUCTION( +: nGroupFlavorActive )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        iMuonPoint         = MERGE( iX, 1, nMuonPts > 1 )
        FamilyCount        = LepFamilyCount(:,iX)
        ChargeParameter    = LepChargeParam(:,iX)
        HasFlav            = GroupHasFlavor(iGroup,iX)
        MuonDestrStep(2)   = LepMuonWeights(3,iX)
        MuonChange         = LepMuonWeights(4,iX)
        MuonChargeWeight   = LepMuonWeights(5,iX)
        FlavorSourceWeight = LepMuonWeights(7,iX)
        MuonSourceWeight   = LepMuonWeights(8,iX)
        Error              = 0

        IF ( HasFlav ) THEN
          FoundRoot = LepProbeFlags(1,iX)
          Poly_C0   = LepProbeScalars(10,iX)
          IF ( FoundRoot .AND. Poly_C0 /= Zero ) THEN
            dI_Flav_Lin  = Zero
            dI_Flav_Quad = Zero
            IF ( HasAnyFlavScat(iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalLin   = Zero
                LocalQuad  = Zero
                DO iE2 = 1, nE_G
                  LocalLin  = LocalLin  + FlavRowSum(iE2,iChiral,1,iMuonPoint)
                  LocalQuad = LocalQuad + FlavRowSum(iE2,iChiral,2,iMuonPoint)
                END DO
                dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
              END DO
            END IF
            IF ( Enabled(iProc_IMD,iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                ChargeSign = REAL( 3 - 2 * iChiral, DP )
                LocalLin   = Zero
                LocalQuad  = Zero
                DO iE2 = 1, nE_G
                  LocalLin  = LocalLin  + FlavRowSum(iE2,iChiral,3,iMuonPoint)
                  LocalQuad = LocalQuad + FlavRowSum(iE2,iChiral,4,iMuonPoint)
                END DO
                dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
              END DO
            END IF

            E_Lo      = LepProbeScalars(3,iX)
            E_Hi      = LepProbeScalars(4,iX)
            Dir_E     = LepProbeScalars(8,iX)
            I_Flav_Lo = LepProbeScalars(11,iX)
            I_Flav_Hi = LepProbeScalars(12,iX)
            S_Mu_Lo   = LepProbeScalars(14,iX)
            S_Mu_Hi   = LepProbeScalars(15,iX)
            Lambda_Lo = LepLambda(:,1,iX)
            Lambda_Hi = LepLambda(:,2,iX)
            dE_Seg    = E_Hi - E_Lo

            IF ( MuonDestrStep(2) > Zero ) THEN
              ConsSlope2 = Zero
              SrcSlope2  = Zero
              nFamNodes  = FamilyCount(2)
              DO iLocal = 1, nFamNodes
                iES        = FamilyNode(iLocal,2,iX)
                Dnu_Raw_Lo = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Lo(2)
                Dnu_Raw_Hi = Dnu_Map(iES,iX) + NodeDir(iES,iX) * Lambda_Hi(2)
                IF ( MAX( Dnu_Raw_Lo, Dnu_Raw_Hi ) > Zero ) THEN
                  ConsSlope2 = ConsSlope2 + NodeWeight(iES,iX)
                  IF ( MIN( Dnu_Raw_Lo, Dnu_Raw_Hi ) < DnuMax ) THEN
                    SrcSlope2 = SrcSlope2 + dt * Chi(iES,iX) * ( NodeWeight(iES,iX) / dN_dDnu(iES,iX) )
                  END IF
                END IF
              END DO
              DenomSlope = ConsSlope2 + MuonChargeWeight * SrcSlope2
              ConsFrac   = MERGE( ConsSlope2 / DenomSlope, One, DenomSlope > Zero )
              Poly_C0    = Dir_E * ( E_Lo - FlavorSourceWeight * dt * I_Flav_Lo - MuonSourceWeight * ( S_Mu_Lo - MuonChange ) )
              Poly_C1    = Dir_E * ( ( FlavorSourceWeight + MuonSourceWeight * ConsFrac ) * dE_Seg &
                                   - FlavorSourceWeight * dt * dI_Flav_Lin )
              Poly_C2    = -Dir_E * FlavorSourceWeight * dt * dI_Flav_Quad
              Q_Hi       = Dir_E * ( E_Hi - FlavorSourceWeight * dt * I_Flav_Hi - MuonSourceWeight * ( S_Mu_Hi - MuonChange ) )
            ELSE
              Poly_C0 = Dir_E * ( E_Lo - dt * I_Flav_Lo )
              Poly_C1 = Dir_E * ( dE_Seg - dt * dI_Flav_Lin )
              Poly_C2 = -Dir_E * dt * dI_Flav_Quad
              Q_Hi    = Dir_E * ( E_Hi - dt * I_Flav_Hi )
            END IF

            IF ( .NOT. IsFiniteDP( Poly_C0 ) .OR. .NOT. IsFiniteDP( Poly_C1 ) &
                 .OR. .NOT. IsFiniteDP( Poly_C2 ) .OR. .NOT. IsFiniteDP( Q_Hi ) &
                 .OR. Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
              LepErr(iX)        = 2
              LepReason(iX)     = iReason_FlavorInvert
              LepGroupState(iX) = 0
              CYCLE
            END IF
            IF ( Q_Hi < Zero ) THEN
              FoundRoot = .FALSE.
            ELSE
              IF ( Q_Hi == Zero ) THEN
                RootFrac = One
              ELSE
                CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
                IF ( Error /= 0 ) THEN
                  EndPoly  = ( Poly_C0 + Poly_C1 ) + Poly_C2
                  EndScale = ABS( Poly_C0 ) + ABS( Poly_C1 ) + ABS( Poly_C2 )
                  IF ( EndPoly < Zero .AND. -EndPoly <= QuadraticEndpointRoundoffFactor * EPSILON( One ) * EndScale ) THEN
                    RootFrac = One
                    Error    = 0
                  ELSE
                    LepErr(iX)        = Error
                    LepReason(iX)     = iReason_FlavorInvert
                    LepGroupState(iX) = 0
                    CYCLE
                  END IF
                END IF
              END IF
              E_Root = E_Lo + RootFrac * dE_Seg
              CALL InvertFlavorChargePaths &
                ( FamilyCount, BreakPt(:,:,iX), ChargeVal(:,:,iX), ChargeSlope(:,:,iX), &
                  MuonChargeWeight, E_Root, .TRUE., Lambda_Hi, LambdaSlope, Error )
              IF ( Error /= 0 ) THEN
                LepErr(iX)        = Error
                LepReason(iX)     = iReason_FlavorInvert
                LepGroupState(iX) = 0
                CYCLE
              END IF
              ChargeParameter(1:2) = Lambda_Hi
            END IF
          END IF
          IF ( .NOT. FoundRoot ) THEN
            LepErr(iX)        = 2
            LepReason(iX)     = iReason_FlavorInvert
            LepGroupState(iX) = 0
            CYCLE
          END IF
        END IF

        DO iFamily = 1, nTotalFamilies
          nBreakpoints = 2 * FamilyCount(iFamily) + 1
          IF ( FamilyCount(iFamily) == 0 ) CYCLE
          IF ( .NOT. HasFlav .OR. iFamily == 3 ) THEN
            CALL InvertLeptonChargePath &
              ( nBreakpoints, BreakPt(1:nBreakpoints,iFamily,iX), ChargeVal(1:nBreakpoints,iFamily,iX), &
                ChargeSlope(1:nBreakpoints+1,iFamily,iX), Zero, .TRUE., ChargeParameter(iFamily), InvSlope, Piece, Error )
            IF ( Error /= 0 ) THEN
              LepErr(iX)        = Error
              LepReason(iX)     = iReason_LeptonInvert
              LepGroupState(iX) = 0
              EXIT
            END IF
          END IF
          nFamNodes = FamilyCount(iFamily)
          DO iLocal = 1, nFamNodes
            iES               = FamilyNode(iLocal,iFamily,iX)
            dDnu_Corr(iES,iX) = NodeDir(iES,iX) * ChargeParameter(iFamily)
            Dnu_New           = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New < Zero ) THEN
              dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
              Dnu_New           = Zero
            END IF
            Dnu_Cap(iES,iX)     = MIN( DnuMax, Dnu_New )
            dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_New == Zero )   dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
          END DO
        END DO
        IF ( LepGroupState(iX) /= 1 ) CYCLE

        ! Prepare Pass-2 EmAb family source immediately.
        S_Family         = Zero
        SourceCorrection = Zero
        GroupTarget      = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        IF ( GroupTarget ) THEN
          DO iS = 1, nSpecies
            DO iE1 = 1, nE_G
              iES = ( iS - 1 ) * nE_G + iE1
              Dnu_0_Coeff(:,iES,iMuonPoint) = Zero
              CoeffCorr(:,iES,iMuonPoint)   = Zero
              IF ( SpeciesGroup(iS,iX) == iGroup ) &
                InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
            END DO
          END DO
          DO iS = 1, nSpecies
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily = ( iS + 1 ) / 2
            DO iE1 = 1, nE_G
              iES = ( iS - 1 ) * nE_G + iE1
              CALL AccumulateEmissionFamilySource &
                ( nES, iES, iFamily, ChargeSign_ES(iES) * W2_Node(iES,iX), &
                  Chi(iES,iX), Dnu_0_Node(iES,iX), Dnu_Cap(iES,iX), dDnu_Eq_Cap(iES,iX), &
                  Dnu_0_Coeff(:,:,iMuonPoint), CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
            END DO
          END DO
        ELSE
          SFam1 = Zero
          SFam2 = Zero
          SFam3 = Zero
          DO iS = 1, nSpecies
            IF ( SpeciesGroup(iS,iX) /= iGroup ) CYCLE
            iFamily = ( iS + 1 ) / 2
            DO iE1 = 1, nE_G
              iES                = ( iS - 1 ) * nE_G + iE1
              InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
              Val = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX)
              IF ( iFamily == 1 ) THEN
                SFam1 = SFam1 + Val
              ELSE IF ( iFamily == 2 ) THEN
                SFam2 = SFam2 + Val
              ELSE
                SFam3 = SFam3 + Val
              END IF
            END DO
          END DO
          S_Family(1) = SFam1
          S_Family(2) = SFam2
          S_Family(3) = SFam3
        END IF
        LepSFamily(:,iX) = S_Family
        LepSrcCorr(:,iX) = SourceCorrection
        IF ( GroupHasFlavor(iGroup,iX) .AND. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
          nGroupFlavorActive = nGroupFlavorActive + 1
        END IF
      END DO

      ! --- GPU Kernel L4-a: Pass-2 parallel O(nE^2) flavor-scattering & IMD row sums ---
      IF ( nGroupFlavorActive > 0 ) THEN
        ! Explicit 1D loop over (iX, iChiral, iE2) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsFlav) THREAD_LIMIT(nThreadsFlav) &
        !$OMP PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$OMP          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$OMP          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$OMP          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iChiral, iE2, iMuonPoint, iS1, iS2, iOff1, iE1, iES_1, iES_2, &
        !$ACC          ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
        !$ACC          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, FactorProd, GroupTarget, &
        !$ACC          Gain, Loss, Val, RowSum, RowCorr, ProdCoeff, AbsCurr ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointChiralE2, iGroup, nE_G )
#endif
        DO iPointChiralE2 = 1, nPointChiralE2
          iX      = iX_Start + ( iPointChiralE2 - 1 ) / ( 2 * nE_G )
          iChiral = MOD( ( iPointChiralE2 - 1 ) / nE_G, 2 ) + 1
          iE2     = MOD( iPointChiralE2 - 1, nE_G ) + 1
          IF ( LepGroupState(iX) /= 1 ) CYCLE
          IF ( .NOT. GroupHasFlavor(iGroup,iX) ) CYCLE
          iS1 = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE

          iMuonPoint  = MERGE( iX, 1, nMuonPts > 1 )
          iOff1       = ( iS1 - 1 ) * nE_G
          ChargeSign  = REAL( 3 - 2 * iChiral, DP )
          GroupTarget = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )

          IF ( HasAnyFlavScat(iX) ) THEN
            iS2             = iChiral + 2
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint) * Dnu_2 ) * OneMinusDnu_1 &
                                         + ( -TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint) * Dnu_1 ) * OneMinusDnu_2 )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                        + ( -( Gain * Dnu_0_2 * dDnu_Eq_A ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_A ) ) ) &
                        + ( -( Gain * dDnu_Eq_A * dDnu_Eq_B ) + Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
                END IF
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                ELSE
                  RowSum = RowSum + Val
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,1,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,2,iMuonPoint) = RowCorr
          END IF

          IF ( Enabled(iProc_IMD,iX) ) THEN
            iS2             = 5 - iChiral
            iES_2           = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2           = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2   = One - Dnu_2
            Dnu_0_2         = Dnu_0_Node(iES_2,iX)
            OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
            dDnu_Eq_B       = dDnu_Eq_Cap(iES_2,iX)
            InSterbenz_2    = InSterbenz(iES_2,iX)
            RowSum          = Zero
            RowCorr         = Zero
            IF ( PreserveIMDProd(iX) .AND. .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * OneMinusDnu_1 ) * OneMinusDnu_2 &
                                         + ( -FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * Dnu_1 ) * Dnu_2 )
              END DO
            ELSE IF ( PreserveIMDProd(iX) ) THEN
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                IF ( InSterbenz(iES_1,iX) ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                CALL AccumulateFamilySource( Val, RowSum, RowCorr )
              END DO
            ELSE
              DO iE1 = 1, nE_G
                Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                UseSterbenz   = InSterbenz(iES_1,iX) .AND. InSterbenz_2
                IF ( UseSterbenz ) THEN
                  dDnu_Eq_A = dDnu_Eq_Cap(iES_1,iX)
                  Val = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                        + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                            - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                        + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                ELSE
                  Val = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
                END IF
                FactorProd = .FALSE.
                IF ( ( .NOT. UseSterbenz ) .AND. ( Loss > Zero ) &
                     .AND. ( Dnu_0_Node(iES_1,iX) > Zero ) .AND. ( Dnu_0_2 > Zero ) &
                     .AND. ( OneMinusDnu_0(iES_1,iX) > Zero ) .AND. ( OneMinusDnu_0_2 > Zero ) ) THEN
                  IF ( Loss >= TINY( Loss ) / Dnu_0_Node(iES_1,iX) ) THEN
                    ProdCoeff = Loss * Dnu_0_Node(iES_1,iX)
                    IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0(iES_1,iX) ) THEN
                      ProdCoeff = ProdCoeff / OneMinusDnu_0(iES_1,iX)
                      IF ( ProdCoeff <= HUGE( Loss ) * OneMinusDnu_0_2 ) THEN
                        ProdCoeff  = ( ( ProdCoeff / OneMinusDnu_0_2 ) * OneMinusDnu_1 ) * OneMinusDnu_2
                        FactorProd = .TRUE.
                      END IF
                    END IF
                  END IF
                END IF
                IF ( FactorProd ) THEN
                  AbsCurr = ( -Loss * Dnu_1 ) * Dnu_2
                  CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(1,iES_2,iMuonPoint), CoeffCorr(1,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, &
                    Dnu_0_Coeff(2,iES_2,iMuonPoint), CoeffCorr(2,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( AbsCurr, RowSum, RowCorr )
                ELSE
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                END IF
              END DO
            END IF
            FlavRowSum(iE2,iChiral,3,iMuonPoint) = RowSum
            FlavRowSum(iE2,iChiral,4,iMuonPoint) = RowCorr
          END IF
        END DO
      END IF

      ! --- GPU Kernel L4-b: Pass-2 FinalizeFamilySource & accumulate FamilyChargeChange ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
      !$OMP PRIVATE( iMuonPoint, iChiral, iE2, GroupTarget, ChargeSign, dS_e, dS_m, &
      !$OMP          S_Family, SourceCorrection, MuonDestrStep, MuonChange, MuonSourceWeight, &
      !$OMP          ScaledFlavorWeight, MuonSrcDiff, MuonCorr, dYm_Map ) &
      !$OMP FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iMuonPoint, iChiral, iE2, GroupTarget, ChargeSign, dS_e, dS_m, &
      !$ACC          S_Family, SourceCorrection, MuonDestrStep, MuonChange, MuonSourceWeight, &
      !$ACC          ScaledFlavorWeight, MuonSrcDiff, MuonCorr, dYm_Map ) &
      !$ACC FIRSTPRIVATE( iX_Start, iX_End, iGroup, nE_G, nES, dt )
#endif
      DO iX = iX_Start, iX_End
        IF ( LepGroupState(iX) /= 1 ) CYCLE
        iMuonPoint         = MERGE( iX, 1, nMuonPts > 1 )
        GroupTarget        = Enabled(iProc_IMD,iX) .AND. ( nSpecies_Mod >= 4 )
        S_Family           = LepSFamily(:,iX)
        SourceCorrection   = LepSrcCorr(:,iX)
        MuonDestrStep(1)   = LepMuonWeights(2,iX)
        MuonDestrStep(2)   = LepMuonWeights(3,iX)
        MuonChange         = LepMuonWeights(4,iX)
        MuonSourceWeight   = LepMuonWeights(8,iX)
        ScaledFlavorWeight = LepScaledFlavorW(iX)

        IF ( GroupHasFlavor(iGroup,iX) ) THEN
          IF ( HasAnyFlavScat(iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,1,iMuonPoint)
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                  IF ( FlavRowSum(iE2,iChiral,2,iMuonPoint) /= Zero ) THEN
                    dS_m = ChargeSign * FlavRowSum(iE2,iChiral,2,iMuonPoint)
                    CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                    CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                  END IF
                ELSE
                  S_Family(1) = S_Family(1) + dS_e
                  S_Family(2) = S_Family(2) - dS_e
                END IF
              END DO
            END DO
          END IF
          IF ( Enabled(iProc_IMD,iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                dS_e = ChargeSign * FlavRowSum(iE2,iChiral,3,iMuonPoint)
                CALL AccumulateFamilySource(  dS_e, S_Family(1), SourceCorrection(1) )
                CALL AccumulateFamilySource( -dS_e, S_Family(2), SourceCorrection(2) )
                IF ( FlavRowSum(iE2,iChiral,4,iMuonPoint) /= Zero ) THEN
                  dS_m = ChargeSign * FlavRowSum(iE2,iChiral,4,iMuonPoint)
                  CALL AccumulateFamilySource(  dS_m, S_Family(1), SourceCorrection(1) )
                  CALL AccumulateFamilySource( -dS_m, S_Family(2), SourceCorrection(2) )
                END IF
              END DO
            END DO
          END IF
        END IF

        IF ( GroupTarget ) THEN
          CALL FinalizeFamilySource( nES, Dnu_0_Node(:,iX), Dnu_0_Coeff(:,:,iMuonPoint), &
                                     CoeffCorr(:,:,iMuonPoint), S_Family, SourceCorrection )
        END IF

        IF ( ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) .AND. LepFamilyCount(2,iX) > 0 ) THEN
          MuonSrcDiff           = dt * S_Family(2) - MuonChange
          MuonCorr              = ScaledFlavorWeight * MuonSrcDiff
          dYm_Map               = MuonChange + MuonCorr
          LepFamilyCharge(1,iX) = LepFamilyCharge(1,iX) + dt * S_Family(1) + MuonSourceWeight * MuonSrcDiff
          LepFamilyCharge(2,iX) = LepFamilyCharge(2,iX) + dYm_Map
          LepFamilyCharge(3,iX) = LepFamilyCharge(3,iX) + dt * S_Family(3)
        ELSE
          LepFamilyCharge(:,iX) = LepFamilyCharge(:,iX) + dt * S_Family
        END IF
      END DO
    END DO ! iGroup = 1, MaxGroups

    ! --- GPU Kernel L5: Flat per-point reaction-free EmAb, momentum balance, G_FP/F_FP/dU_Try ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) THREAD_LIMIT(nThreadsPt) &
    !$OMP PRIVATE( iS, iFamily, iES, iFP, iFP0, iComponent, Piece, RefBreak, Error, EvalReason, nNonZero, AnyNonZero, &
    !$OMP          SN1, SN2, SN3, NodeA, SC1, SC2, SC3, CapA, &
    !$OMP          SB1, SB2, SB3, SV1, SV2, SV3, SSl1, SSl2, SSl3, SSl4, SB_Ref, SV_Ref, SSl_Piece, &
    !$OMP          SChargeParam, SActiveSl, SingleDeparture, &
    !$OMP          DnuDirLocal, ValA, LossSlope, MinAbs, ChargeRef, DnuChange, DnuBefore, DnuAfter, DnuDeparture, &
    !$OMP          MuonDestrStep, FamilyChargeChange, Beta, S_Family, Defect, GroupResNorm, DnuFraction, &
    !$OMP          InvSlope, Dnu_New, ConservedMoment, ConservedCorrection, &
    !$OMP          DensChg, DensAfter, Mom1, Mom2, Mom3 ) &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iS, iFamily, iES, iFP, iFP0, iComponent, Piece, RefBreak, Error, EvalReason, nNonZero, AnyNonZero, &
    !$ACC          SN1, SN2, SN3, NodeA, SC1, SC2, SC3, CapA, &
    !$ACC          SB1, SB2, SB3, SV1, SV2, SV3, SSl1, SSl2, SSl3, SSl4, SB_Ref, SV_Ref, SSl_Piece, &
    !$ACC          SChargeParam, SActiveSl, SingleDeparture, &
    !$ACC          DnuDirLocal, ValA, LossSlope, MinAbs, ChargeRef, DnuChange, DnuBefore, DnuAfter, DnuDeparture, &
    !$ACC          MuonDestrStep, FamilyChargeChange, Beta, S_Family, Defect, GroupResNorm, DnuFraction, &
    !$ACC          InvSlope, Dnu_New, ConservedMoment, ConservedCorrection, &
    !$ACC          DensChg, DensAfter, Mom1, Mom2, Mom3 ) &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, dt, DnuMax )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE
      Error              = LepErr(iX)
      EvalReason         = LepReason(iX)
      MuonDestrStep(1)   = LepMuonWeights(2,iX)
      MuonDestrStep(2)   = LepMuonWeights(3,iX)
      FamilyChargeChange = LepFamilyCharge(:,iX)
      Beta               = V(:,iX)
      AnyNonZero         = .FALSE.

      IF ( Error == 0 ) THEN
        DO iS = 1, nSpecies
          IF ( SpeciesGroup(iS,iX) /= 0 ) CYCLE
          iFamily = ( iS + 1 ) / 2
          IF ( iFamily == 2 .AND. ( MuonDestrStep(1) > Zero .OR. MuonDestrStep(2) > Zero ) ) THEN
            Error      = 2
            EvalReason = iReason_LeptonInvert
            EXIT
          END IF
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Dnu_Cap(iES,iX) = MIN( DnuMax, Dnu_Map(iES,iX) )
            SingleDeparture = dDnu_Eq_Map(iES,iX)
            IF ( Dnu_Map(iES,iX) >= DnuMax ) SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_Map(iES,iX) == Zero )   SingleDeparture = -Dnu_0_Node(iES,iX)
            S_Family(1) = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            Defect(1)   = ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX) - dt * S_Family(1)
            IF ( Defect(1) == Zero ) THEN
              IF ( iFamily == 1 ) THEN
                FamilyChargeChange(1) = FamilyChargeChange(1) + dt * S_Family(1)
              ELSE IF ( iFamily == 2 ) THEN
                FamilyChargeChange(2) = FamilyChargeChange(2) + dt * S_Family(1)
              ELSE
                FamilyChargeChange(3) = FamilyChargeChange(3) + dt * S_Family(1)
              END IF
              CYCLE
            END IF
            GroupResNorm       = MAX( W2_Node(iES,iX) * ABS( RadRes(1,iES,iX) ), ABS( Defect(1) ) )
            DnuFraction        = MERGE( One, Zero, Dnu_Cap(iES,iX) > Zero )
            NodeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
              * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction
            NodeDir(iES,iX)    = ChargeSign_ES(iES) &
              * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)

            ! Direct scalar 3-breakpoint path & inversion for a single uncoupled node iES
            ! (algebraically identical to BuildLeptonChargePath(nFamilyNodes=1) + InvertLeptonChargePath).
            IF ( .NOT. ( dt >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) &
                 .OR. ABS( ChargeSign_ES(iES) ) /= One .OR. W2_Node(iES,iX) <= Zero &
                 .OR. dN_dDnu(iES,iX) <= Zero .OR. NodeWeight(iES,iX) < Zero &
                 .OR. Dnu_Map(iES,iX) < Zero .OR. Chi(iES,iX) < Zero ) THEN
              Error      = 1
              EvalReason = iReason_LeptonInvert
              EXIT
            END IF

            IF ( NodeWeight(iES,iX) == Zero ) THEN
              DnuDirLocal = Zero
              SB1 = Zero
              SN1 = 0
              SC1 = .FALSE.
              SB2 = Zero
              SN2 = 0
              SC2 = .FALSE.
            ELSE
              DnuDirLocal = ChargeSign_ES(iES) * ( NodeWeight(iES,iX) / W2_Node(iES,iX) ) &
                            / dN_dDnu(iES,iX)
              IF ( .NOT. IsFiniteDP( DnuDirLocal ) .OR. DnuDirLocal == Zero ) THEN
                Error      = 3
                EvalReason = iReason_LeptonInvert
                EXIT
              END IF
              SB1 = -Dnu_Map(iES,iX) / DnuDirLocal
              SB2 = ( DnuMax - Dnu_Map(iES,iX) ) / DnuDirLocal
              SN1 = 1
              SC1 = .FALSE.
              SN2 = 1
              SC2 = .TRUE.
              IF ( .NOT. IsFiniteDP( SB1 ) .OR. .NOT. IsFiniteDP( SB2 ) ) THEN
                Error      = 3
                EvalReason = iReason_LeptonInvert
                EXIT
              END IF
            END IF
            SB3 = Zero
            SN3 = 0
            SC3 = .FALSE.

            ! 3-element sorting network for (SB1,SN1,SC1), (SB2,SN2,SC2), (SB3,SN3,SC3).
            IF ( SB1 > SB2 .OR. ( SB1 == SB2 .AND. ( SN1 > SN2 .OR. ( SN1 == SN2 .AND. SC1 .AND. .NOT. SC2 ) ) ) ) THEN
              ValA  = SB1
              SB1   = SB2
              SB2   = ValA
              NodeA = SN1
              SN1   = SN2
              SN2   = NodeA
              CapA  = SC1
              SC1   = SC2
              SC2   = CapA
            END IF
            IF ( SB2 > SB3 .OR. ( SB2 == SB3 .AND. ( SN2 > SN3 .OR. ( SN2 == SN3 .AND. SC2 .AND. .NOT. SC3 ) ) ) ) THEN
              ValA  = SB2
              SB2   = SB3
              SB3   = ValA
              NodeA = SN2
              SN2   = SN3
              SN3   = NodeA
              CapA  = SC2
              SC2   = SC3
              SC3   = CapA
            END IF
            IF ( SB1 > SB2 .OR. ( SB1 == SB2 .AND. ( SN1 > SN2 .OR. ( SN1 == SN2 .AND. SC1 .AND. .NOT. SC2 ) ) ) ) THEN
              ValA  = SB1
              SB1   = SB2
              SB2   = ValA
              NodeA = SN1
              SN1   = SN2
              SN2   = NodeA
              CapA  = SC1
              SC1   = SC2
              SC2   = CapA
            END IF

            SActiveSl = MERGE( NodeWeight(iES,iX), Zero, ChargeSign_ES(iES) < Zero )
            SSl1      = SActiveSl
            LossSlope = dt * Chi(iES,iX) * ( NodeWeight(iES,iX) / dN_dDnu(iES,iX) )
            IF ( SN1 /= 0 ) THEN
              IF ( SC1 ) THEN
                SActiveSl = NodeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
              ELSE
                SActiveSl = MERGE( NodeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
              END IF
            END IF
            SSl2 = SActiveSl
            IF ( SN2 /= 0 ) THEN
              IF ( SC2 ) THEN
                SActiveSl = NodeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
              ELSE
                SActiveSl = MERGE( NodeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
              END IF
            END IF
            SSl3 = SActiveSl
            IF ( SN3 /= 0 ) THEN
              IF ( SC3 ) THEN
                SActiveSl = NodeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
              ELSE
                SActiveSl = MERGE( NodeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
              END IF
            END IF
            SSl4 = SActiveSl

            RefBreak = 1
            MinAbs   = ABS( SB1 )
            SB_Ref   = SB1
            IF ( ABS( SB2 ) < MinAbs ) THEN
              MinAbs   = ABS( SB2 )
              RefBreak = 2
              SB_Ref   = SB2
            END IF
            IF ( ABS( SB3 ) < MinAbs ) THEN
              RefBreak = 3
              SB_Ref   = SB3
            END IF

            DnuChange    = MAX( -Dnu_Map(iES,iX), DnuDirLocal * SB_Ref )
            DnuBefore    = Dnu_Map(iES,iX) + DnuChange
            DnuAfter     = MIN( DnuMax, DnuBefore )
            DnuDeparture = DnuAfter - Dnu_0_Node(iES,iX)
            IF ( DnuBefore > Zero .AND. DnuBefore < DnuMax ) DnuDeparture = dDnu_Eq_Map(iES,iX) + DnuChange
            ChargeRef = ChargeSign_ES(iES) * W2_Node(iES,iX) &
                        * ( dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * DnuChange + dt * Chi(iES,iX) * DnuDeparture )

            IF ( RefBreak == 1 ) THEN
              SV1 = ChargeRef
              SV2 = SV1 + SSl2 * ( SB2 - SB1 )
              SV3 = SV2 + SSl3 * ( SB3 - SB2 )
            ELSE IF ( RefBreak == 2 ) THEN
              SV2 = ChargeRef
              SV3 = SV2 + SSl3 * ( SB3 - SB2 )
              SV1 = SV2 - SSl2 * ( SB2 - SB1 )
            ELSE
              SV3 = ChargeRef
              SV2 = SV3 - SSl3 * ( SB3 - SB2 )
              SV1 = SV2 - SSl2 * ( SB2 - SB1 )
            END IF

            IF ( .NOT. IsFiniteDP( SV1 ) .OR. .NOT. IsFiniteDP( SV2 ) .OR. .NOT. IsFiniteDP( SV3 ) &
                 .OR. .NOT. IsFiniteDP( SSl1 ) .OR. SSl1 < Zero &
                 .OR. .NOT. IsFiniteDP( SSl2 ) .OR. SSl2 < Zero &
                 .OR. .NOT. IsFiniteDP( SSl3 ) .OR. SSl3 < Zero &
                 .OR. .NOT. IsFiniteDP( SSl4 ) .OR. SSl4 < Zero ) THEN
              Error      = 3
              EvalReason = iReason_LeptonInvert
              EXIT
            END IF

            IF ( SV3 <= Zero ) THEN
              Piece     = 3
              SSl_Piece = SSl4
            ELSE IF ( SV2 <= Zero ) THEN
              Piece     = 2
              SSl_Piece = SSl3
            ELSE IF ( SV1 <= Zero ) THEN
              Piece     = 1
              SSl_Piece = SSl2
            ELSE
              Piece     = 0
              SSl_Piece = SSl1
            END IF
            RefBreak = MAX( 1, Piece )
            IF ( Piece == 1 .AND. ABS( SB2 ) < ABS( SB1 ) ) RefBreak = 2
            IF ( Piece == 2 .AND. ABS( SB3 ) < ABS( SB2 ) ) RefBreak = 3
            IF ( RefBreak == 1 ) THEN
              SB_Ref = SB1
              SV_Ref = SV1
            ELSE IF ( RefBreak == 2 ) THEN
              SB_Ref = SB2
              SV_Ref = SV2
            ELSE
              SB_Ref = SB3
              SV_Ref = SV3
            END IF

            InvSlope = Zero
            IF ( SSl_Piece == Zero ) THEN
              IF ( SV_Ref /= Zero ) THEN
                Error      = 2
                EvalReason = iReason_LeptonInvert
                EXIT
              END IF
              SChargeParam = SB_Ref
            ELSE
              InvSlope     = One / SSl_Piece
              SChargeParam = SB_Ref + ( Zero - SV_Ref ) * InvSlope
            END IF
            IF ( .NOT. IsFiniteDP( SChargeParam ) .OR. .NOT. IsFiniteDP( InvSlope ) ) THEN
              Error      = 3
              EvalReason = iReason_LeptonInvert
              EXIT
            END IF

            dDnu_Corr(iES,iX) = NodeDir(iES,iX) * SChargeParam
            Dnu_New           = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New < Zero ) THEN
              dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
              Dnu_New           = Zero
            END IF
            SingleDeparture = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New >= DnuMax ) SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_New == Zero )   SingleDeparture = -Dnu_0_Node(iES,iX)
            IF ( iFamily == 1 ) THEN
              FamilyChargeChange(1) = FamilyChargeChange(1) &
                - dt * ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            ELSE IF ( iFamily == 2 ) THEN
              FamilyChargeChange(2) = FamilyChargeChange(2) &
                - dt * ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            ELSE
              FamilyChargeChange(3) = FamilyChargeChange(3) &
                - dt * ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            END IF
          END DO
          IF ( Error /= 0 ) EXIT
        END DO
      END IF

      IF ( Error == 0 ) THEN
        Mom1      = Zero
        Mom2      = Zero
        Mom3      = Zero
        DensChg   = Zero
        DensAfter = Zero
        DO iES = 1, nES
          ConservedCorrection = dNF_dDnu(:,iES,iX) * dDnu_Corr(iES,iX)
          dNF_Map(:,iES,iX)   = dNF_Map(:,iES,iX) + ConservedCorrection
          dF_Map(:,iES,iX)    = dF_Map(:,iES,iX)  + ConservedCorrection(2:4)
          IF ( Dnu_Map(iES,iX) + dDnu_Corr(iES,iX) == Zero ) THEN
            dNF_Map(:,iES,iX) = -NF_In(:,iES,iX)
            dF_Map(:,iES,iX)  = dNF_Map(2:4,iES,iX) - dNF(2:4,iES,iX)
          END IF
          DensChg   = DensChg   + W3_Node(iES,iX) * ( dDnu_Map(iES,iX) + dDnu_Corr(iES,iX) )
          DensAfter = DensAfter + W3_Node(iES,iX) * ( Dnu_Map(iES,iX) + dDnu_Corr(iES,iX) )
          Mom1      = Mom1      + W3_Node(iES,iX) * dF_Map(1,iES,iX)
          Mom2      = Mom2      + W3_Node(iES,iX) * dF_Map(2,iES,iX)
          Mom3      = Mom3      + W3_Node(iES,iX) * dF_Map(3,iES,iX)

          iFP0               = nConservedMoments * ( iES - 1 )
          G_FP(iFP0 + 1, iX) = dNF_Map(1,iES,iX)
          G_FP(iFP0 + 2, iX) = dNF_Map(2,iES,iX)
          G_FP(iFP0 + 3, iX) = dNF_Map(3,iES,iX)
          G_FP(iFP0 + 4, iX) = dNF_Map(4,iES,iX)
        END DO
        ConservedMoment(1) = Mom1
        ConservedMoment(2) = Mom2
        ConservedMoment(3) = Mom3

        G_FP(FamilyOffset+1:MomentumOffset, iX) = FamilyChargeChange(1:2)
        G_FP(MomentumOffset+1:nVar_FP, iX)      = &
          U_FP(MomentumOffset+1:nVar_FP, iX) &
          + ( ConservedMoment + Beta * DensChg - H_Res(5:7,iX) ) / ( One + DensAfter )
        DO iComponent = 1, 3
          IF ( .NOT. ActiveMatter(iComponent + 3, iX) ) &
            G_FP(MomentumOffset + iComponent, iX) = Zero
        END DO
        nNonZero = 0
        DO iFP = 1, nVar_FP
          F_FP(iFP,iX)   = G_FP(iFP,iX) - U_FP(iFP,iX)
          dU_Try(iFP,iX) = F_FP(iFP,iX)
          IF ( F_FP(iFP,iX) /= Zero ) nNonZero = nNonZero + 1
        END DO
        AnyNonZero = ( nNonZero > 0 )
      END IF

      WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
      IF ( Error /= 0 ) THEN
        StatusCode(iX)  = Error
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = EvalReason
        PointStatus(iX) = -1
        CYCLE
      END IF
      IF ( .NOT. AnyNonZero ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_ZeroAdvance
        PointStatus(iX) = -1
        CYCLE
      END IF
    END DO
  END SUBROUTINE UpdateLeptonAndMomentum_Range


  SUBROUTINE ComputeFlavorBounds_Point( iX, nE_G, dt )
    ! Precompute per-(iChiral, iFlavor, iMuonPoint) flavor exchange upper bound
    ! for a single spatial point on CPU, matching GPU Stage 1K identically.
    INTEGER,  INTENT(in) :: iX, nE_G
    REAL(DP), INTENT(in) :: dt

    INTEGER  :: iMuonPoint, iFlavor, iChiral, iE1, iE2, nOverflow
    REAL(DP) :: BndScale, BndTerm, FlavorBoundLoc

    iMuonPoint = MERGE( iX, 1, nMuonPts > 1 )
    BndScale   = MERGE( HUGE( One ) / dt, HUGE( One ), dt > One )
    DO iFlavor = 1, nFlavorChannels
      DO iChiral = 1, 2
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
        FlavorBound_Cached(iChiral,iFlavor,iMuonPoint)    = FlavorBoundLoc
        FlavorOverflow_Cached(iChiral,iFlavor,iMuonPoint) = ( nOverflow > 0 )
      END DO
    END DO
  END SUBROUTINE ComputeFlavorBounds_Point


  SUBROUTINE ComputeCappedRadiationLoss &
    ( NF_In_Loc, Dnu_Cur, Inu_Cur, P_Cur, Beta, TimeStep, DnuMax, &
      Production, NumberLoss, FluxLoss, ConservedResidual, &
      Dnu_Map_Out, Inu_Map_Out, dDI_Map_Out, Error )
    ! Frozen-coefficient positive capped-loss update (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: NF_In_Loc(4), Dnu_Cur, Inu_Cur(3), P_Cur(3,3), Beta(3)
    REAL(DP), INTENT(in)  :: TimeStep, DnuMax, Production, NumberLoss, FluxLoss, ConservedResidual(4)
    REAL(DP), INTENT(out) :: Dnu_Map_Out, Inu_Map_Out(3), dDI_Map_Out(4)
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iComponent
    REAL(DP) :: BetaNorm, FluxNorm, VelRel, NumRHS, NumScale, FluxRHS1, FluxRHS2, FluxRHS3, ImpNumLoss, ImpFluxLoss
    REAL(DP) :: CapFrac, CapFracChg, dDnu, dN_RHS, Margin_Cap
    ! Roundoff tolerance for exact non-negativity of NumRHS at the free-streaming boundary
    ! (|Beta.Inu_Cur| <= |Beta| * Dnu_Cur) and radial lightcone clamping of Inu_Map_Out.
    REAL(DP), PARAMETER :: NumRHSRoundoffFactor       = 16.0_DP
    REAL(DP), PARAMETER :: LightconeRoundoffTolerance = 8.0_DP * EPSILON( One )

    Error           = 1
    Dnu_Map_Out     = Zero
    Inu_Map_Out     = Zero
    dDI_Map_Out = Zero
    IF ( .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    IF ( .NOT. ( Production >= Zero .AND. NumberLoss >= Zero .AND. FluxLoss >= NumberLoss ) ) RETURN
    BetaNorm = ComputeFluxNorm_Scalar( Beta )
    IF ( .NOT. ( BetaNorm < One ) ) RETURN

    Error    = 2
    FluxNorm = ComputeFluxNorm_Scalar( NF_In_Loc(2:4) )
    IF ( .NOT. ( NF_In_Loc(1) >= FluxNorm ) ) RETURN
    FluxNorm = ComputeFluxNorm_Scalar( Inu_Cur )
    IF ( .NOT. ( Dnu_Cur >= FluxNorm ) ) RETURN

    VelRel      = One / ( One + BetaNorm )
    NumRHS      = ( One - VelRel ) * Dnu_Cur &
                  + VelRel * ( NF_In_Loc(1) - ( Beta(1) * Inu_Cur(1) + Beta(2) * Inu_Cur(2) + Beta(3) * Inu_Cur(3) ) &
                               + TimeStep * Production )
    NumScale    = Dnu_Cur + NF_In_Loc(1) + TimeStep * Production
    IF ( NumRHS < Zero .AND. -NumRHS <= NumRHSRoundoffFactor * EPSILON( One ) * NumScale ) NumRHS = Zero
    FluxRHS1  = ( One - VelRel ) * Inu_Cur(1) + VelRel * ( NF_In_Loc(2) &
                  - ( P_Cur(1,1) * Beta(1) + P_Cur(1,2) * Beta(2) + P_Cur(1,3) * Beta(3) ) )
    FluxRHS2  = ( One - VelRel ) * Inu_Cur(2) + VelRel * ( NF_In_Loc(3) &
                  - ( P_Cur(2,1) * Beta(1) + P_Cur(2,2) * Beta(2) + P_Cur(2,3) * Beta(3) ) )
    FluxRHS3  = ( One - VelRel ) * Inu_Cur(3) + VelRel * ( NF_In_Loc(4) &
                  - ( P_Cur(3,1) * Beta(1) + P_Cur(3,2) * Beta(2) + P_Cur(3,3) * Beta(3) ) )
    ImpNumLoss  = VelRel * TimeStep * NumberLoss
    ImpFluxLoss = VelRel * TimeStep * FluxLoss

    Error = 3
    IF ( .NOT. ( NumRHS >= Zero ) ) RETURN
    IF ( NumRHS <= DnuMax * ( One + ImpNumLoss ) ) THEN
      Dnu_Map_Out = NumRHS / ( One + ImpNumLoss )
    ELSE
      Dnu_Map_Out = DnuMax + ( NumRHS - DnuMax * ( One + ImpNumLoss ) )
    END IF
    IF ( .NOT. IsFiniteDP( Dnu_Map_Out ) .OR. .NOT. ( Dnu_Map_Out >= Zero ) ) RETURN

    CapFrac     = MERGE( DnuMax / Dnu_Map_Out, One, Dnu_Map_Out > DnuMax )
    Inu_Map_Out(1) = FluxRHS1 / ( One + ImpFluxLoss * CapFrac )
    Inu_Map_Out(2) = FluxRHS2 / ( One + ImpFluxLoss * CapFrac )
    Inu_Map_Out(3) = FluxRHS3 / ( One + ImpFluxLoss * CapFrac )
    DO iComponent = 1, 3
      IF ( .NOT. IsFiniteDP( Inu_Map_Out(iComponent) ) ) RETURN
    END DO
    FluxNorm = ComputeFluxNorm_Scalar( Inu_Map_Out )
    IF ( FluxNorm > Dnu_Map_Out ) THEN
      IF ( Dnu_Map_Out > Zero .AND. FluxNorm <= Dnu_Map_Out * ( One + LightconeRoundoffTolerance ) ) THEN
        Inu_Map_Out = ( Dnu_Map_Out / FluxNorm ) * Inu_Map_Out
        FluxNorm    = ComputeFluxNorm_Scalar( Inu_Map_Out )
        IF ( FluxNorm > Dnu_Map_Out ) Inu_Map_Out = NEAREST( Dnu_Map_Out / FluxNorm, -One ) * Inu_Map_Out
        FluxNorm    = ComputeFluxNorm_Scalar( Inu_Map_Out )
      END IF
    END IF
    IF ( .NOT. ( Dnu_Map_Out >= FluxNorm ) ) RETURN

    dN_RHS = -VelRel * ConservedResidual(1)
    Margin_Cap   = DnuMax - Dnu_Cur
    IF ( Dnu_Cur <= DnuMax ) THEN
      dDnu = dN_RHS / ( One + ImpNumLoss )
      IF ( dDnu > Margin_Cap ) dDnu = Margin_Cap + ( dN_RHS - ( One + ImpNumLoss ) * Margin_Cap )
    ELSE
      dDnu = dN_RHS
      IF ( dDnu < Margin_Cap ) dDnu = Margin_Cap + ( dN_RHS - Margin_Cap ) / ( One + ImpNumLoss )
    END IF

    CapFracChg = Zero
    CapFrac    = One
    IF ( Dnu_Cur > DnuMax ) THEN
      IF ( dDnu >= Margin_Cap ) THEN
        CapFrac    = DnuMax / ( Dnu_Cur + dDnu )
        CapFracChg = -( dDnu / ( Dnu_Cur + dDnu ) ) * ( DnuMax / Dnu_Cur )
      ELSE
        CapFracChg = ( Dnu_Cur - DnuMax ) / Dnu_Cur
      END IF
    ELSE IF ( dDnu > Margin_Cap ) THEN
      CapFrac    = DnuMax / ( DnuMax + ( dDnu - Margin_Cap ) )
      CapFracChg = -( dDnu - Margin_Cap ) / ( DnuMax + ( dDnu - Margin_Cap ) )
    END IF

    dDI_Map_Out(1)   = dDnu
    dDI_Map_Out(2:4) = -VelRel * ( ConservedResidual(2:4) + TimeStep * FluxLoss * CapFracChg * Inu_Cur ) &
                           / ( One + ImpFluxLoss * CapFrac )
    DO iComponent = 1, 4
      IF ( .NOT. IsFiniteDP( dDI_Map_Out(iComponent) ) ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeCappedRadiationLoss


  SUBROUTINE SolveMonotoneChargeQuadratic( ConstantValue, LinearValue, QuadraticValue, RootFraction, Error )
    ! Positive root in [0,1] of ConstantValue + LinearValue*x + QuadraticValue*x^2 = 0
    ! with ConstantValue <= 0 and LinearValue > 0, using HYPOT scaling.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: ConstantValue, LinearValue, QuadraticValue
    REAL(DP), INTENT(out) :: RootFraction
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: LocC, LocL, LocQ, ScaleC, CMag, GMean, RScale, Disc

    RootFraction = Zero
    Error        = 1
    IF ( ConstantValue > Zero .OR. LinearValue <= Zero ) RETURN
    IF ( ConstantValue == Zero ) THEN
      Error = 0
      RETURN
    END IF

    LocC   = ConstantValue
    LocL   = LinearValue
    LocQ   = QuadraticValue
    ScaleC = MAX( ABS( LocC ), ABS( LocL ), ABS( LocQ ) )
    IF ( ScaleC < TINY( One ) ) THEN
      LocC = LocC / ScaleC
      LocL = LocL / ScaleC
      LocQ = LocQ / ScaleC
    END IF

    CMag = -LocC
    IF ( LocQ > Zero ) THEN
      IF ( LocQ <= HUGE( One ) - LocL ) THEN
        IF ( CMag > LocQ + LocL ) RETURN
      END IF
      GMean  = SQRT( LocQ ) * SQRT( CMag )
      RScale = MAX( Half * LocL, GMean )
      RootFraction = ( CMag / RScale ) / ( Half * ( LocL / RScale ) + HYPOT( ( Half * LocL ) / RScale, GMean / RScale ) )
    ELSE IF ( LocQ < Zero ) THEN
      IF ( CMag > LocL .OR. -LocQ > LocL - CMag ) RETURN
      LocC  = LocC / LocL
      LocQ  = LocQ / LocL
      Disc  = One - Four * LocQ * LocC
      ! Since CMag <= LocL and -LocQ <= LocL - CMag imply Disc >= (1 - 2*CMag/LocL)^2 >= 0,
      ! a tiny negative Disc is pure floating-point roundoff at the double root.
      IF ( Disc < Zero .AND. Disc >= -16.0_DP * EPSILON( One ) ) Disc = Zero
      Error = 2
      IF ( Disc < Zero ) RETURN
      RootFraction = ( -Two * LocC ) / ( One + SQRT( Disc ) )
    ELSE
      IF ( CMag > LocL ) RETURN
      RootFraction = CMag / LocL
    END IF

    Error = 2
    IF ( .NOT. ( RootFraction >= Zero .AND. RootFraction <= One ) ) RETURN
    Error = 0
  END SUBROUTINE SolveMonotoneChargeQuadratic


  SUBROUTINE InvertLeptonChargePath &
    ( nBreakpoints, Breakpoint, ChargeValue, ChargeSlope_In, RequestedCharge, Increasing, &
      ChargeParameter, InverseSlope, Piece, Error )
    ! Algebraic inversion of monotone piecewise-affine charge path Q(lambda).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: nBreakpoints
    REAL(DP), INTENT(in)  :: Breakpoint(nBreakpoints), ChargeValue(nBreakpoints), ChargeSlope_In(nBreakpoints+1), RequestedCharge
    LOGICAL,  INTENT(in)  :: Increasing
    REAL(DP), INTENT(out) :: ChargeParameter, InverseSlope
    INTEGER,  INTENT(out) :: Piece, Error

    INTEGER :: Lo, Hi, Mid, RefBreak

    Error           = 1
    Piece           = 0
    ChargeParameter = Zero
    InverseSlope    = Zero
    IF ( nBreakpoints < 1 ) RETURN

    Lo = 0
    Hi = nBreakpoints + 1
    DO WHILE ( Hi - Lo > 1 )
      Mid = Lo + ( Hi - Lo ) / 2
      IF ( ChargeValue(Mid) < RequestedCharge .OR. ( Increasing .AND. ChargeValue(Mid) == RequestedCharge ) ) THEN
        Lo = Mid
      ELSE
        Hi = Mid
      END IF
    END DO

    Piece    = Lo
    RefBreak = MAX( 1, Piece )
    IF ( Piece > 0 .AND. Piece < nBreakpoints ) THEN
      IF ( ABS( Breakpoint(Piece+1) ) < ABS( Breakpoint(Piece) ) ) RefBreak = Piece + 1
    END IF

    Error = 2
    IF ( ChargeSlope_In(Piece+1) == Zero ) THEN
      IF ( RequestedCharge /= ChargeValue(RefBreak) ) RETURN
      ChargeParameter = Breakpoint(RefBreak)
    ELSE
      InverseSlope    = One / ChargeSlope_In(Piece+1)
      ChargeParameter = Breakpoint(RefBreak) + ( RequestedCharge - ChargeValue(RefBreak) ) * InverseSlope
    END IF
    Error = 3
    IF ( .NOT. IsFiniteDP( ChargeParameter ) .OR. .NOT. IsFiniteDP( InverseSlope ) ) RETURN
    Error = 0
  END SUBROUTINE InvertLeptonChargePath


  SUBROUTINE InvertFlavorChargePaths &
    ( FamilyCount, Breakpoint, ChargeValue, ChargeSlope_In, MuonChargeWeight, &
      Exchange, IncrementExchange, Lambda, LambdaSlope, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: FamilyCount(nTotalFamilies)
    REAL(DP), INTENT(in)  :: Breakpoint(nBreakpoints_Max,nTotalFamilies)
    REAL(DP), INTENT(in)  :: ChargeValue(nBreakpoints_Max,nTotalFamilies)
    REAL(DP), INTENT(in)  :: ChargeSlope_In(nBreakpoints_Max+1,nTotalFamilies), MuonChargeWeight, Exchange
    LOGICAL,  INTENT(in)  :: IncrementExchange
    REAL(DP), INTENT(out) :: Lambda(2), LambdaSlope(2)
    INTEGER,  INTENT(out) :: Error

    LOGICAL  :: IncrementCharge
    INTEGER  :: iFamily, nBreakpoints, LocPiece
    REAL(DP) :: ReqChg, ChargeDerivative

    DO iFamily = 1, 2
      IncrementCharge = MERGE( .NOT. IncrementExchange, IncrementExchange, iFamily == 2 )
      nBreakpoints = 2 * FamilyCount(iFamily) + 1
      ReqChg  = MERGE( -MuonChargeWeight * Exchange, Exchange, iFamily == 2 )
      CALL InvertLeptonChargePath &
        ( nBreakpoints, Breakpoint(1:nBreakpoints,iFamily), ChargeValue(1:nBreakpoints,iFamily), &
          ChargeSlope_In(1:nBreakpoints+1,iFamily), ReqChg, IncrementCharge, Lambda(iFamily), ChargeDerivative, LocPiece, Error )
      IF ( Error /= 0 ) RETURN
      LambdaSlope(iFamily) = MERGE( -MuonChargeWeight * ChargeDerivative, ChargeDerivative, iFamily == 2 )
    END DO
  END SUBROUTINE InvertFlavorChargePaths

END MODULE TwoMoment_BalancedLeptonMapModule_OrderV
