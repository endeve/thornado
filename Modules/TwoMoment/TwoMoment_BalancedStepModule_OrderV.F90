MODULE TwoMoment_BalancedStepModule_OrderV

  ! Coupled fixed-point step for the conserved-variable Order-V balanced
  ! neutrino-matter collision solver (authoritative design sec:couplednative,
  ! sec:coupledmaterialresponse, sec:coupledandersonfinitebalance,
  ! sec:coupledimplicitblock):
  !   1. Pure-scalar capped radiation loss and Minerbo pressure increment
  !   2. Bounded stiff-pair number-moment correction
  !   3. Sorted piecewise-affine lepton-charge exchange inversion & momentum balance
  !   4. Row-scaled constrained coupled Anderson acceleration & single-C2P
  !      candidate admissibility restriction
  !
  ! Ownership: owns AdvanceBalancedStep_Range and ComputeCappedRadiationLoss
  ! using one unified flat GPU/CPU execution path with zero local stack arrays
  ! passed across device routine boundaries and zero runtime-indexed small local
  ! arrays.
  !
  ! Dependencies: KindModule, UnitsModule, ArrayUtilitiesModule,
  ! EquationOfStateModule_TABLE, TwoMoment_ClosureModule,
  ! TwoMoment_BalancedWorkspaceModule_OrderV,
  ! TwoMoment_BalancedCollisionModule_OrderV.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two, Four, SqrtTiny
  USE UnitsModule, ONLY: &
    BoltzmannConstant
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeVectorNorm3_Scalar, &
    ComputeMinerboPressureDotBeta_Scalar, &
    ComputeMinerboPressureIncDotBeta_Scalar
  USE TwoMoment_BalancedWorkspaceModule_OrderV
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    InSterbenzInterval, &
    ComputeReactionCurrent, &
    AccumulateFamilySource, &
    RecoverPrimitiveNode

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: AdvanceBalancedStep_Range
  PUBLIC :: ComputeCappedRadiationLoss

  ! Roundoff tolerance for exact non-negativity of NumRHS at the free-streaming
  ! boundary (|Beta.Inu_Cur| <= |Beta| * Dnu_Cur), radial lightcone clamping of
  ! Inu_Map_Out, quadratic boundary-cancellation checking on [0, 1], and
  ! zero-slope charge-path boundary matching after weight divide/multiply round-trips.
  REAL(DP),       PARAMETER :: NumRHSRoundoffFactor            = 16.0_DP
  REAL(DP),       PARAMETER :: LightconeRoundoffTolerance      = 8.0_DP * EPSILON( One )
  REAL(DP),       PARAMETER :: QuadraticBoundaryRoundoffFactor = 64.0_DP
  REAL(DP),       PARAMETER :: ZeroSlopeChargeRoundoffFactor   = 16.0_DP
  ! Exact power-of-two subnormal rescale factor (One / TINY(One) = 2**1022 in
  ! IEEE binary64) used in SolveMonotoneChargeQuadratic to lift subnormal
  ! coefficients into normal range with zero rounding error and zero divisions.
  REAL(DP),       PARAMETER :: SubnormalRescale                = One / TINY( One )
  ! Bit-packing stride (2**20) for combining nPhaseActive (low 20 bits) and
  ! nDeferredFallback (high bits) into one scalar INT64 reduction in Kernel 5c.
  INTEGER(INT64), PARAMETER :: DeferredFallbackStride          = 1048576_INT64

CONTAINS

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


  PURE LOGICAL FUNCTION IsFiniteDP( X )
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
    ! Module-local scalar conservation check against binary64 roundoff
    ! (identical to TwoMoment_BalancedCollisionModule_OrderV%CheckConservation)
    ! so CCE 21 inlines it in device kernels without cross-module call overhead.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Value, Inventory
    INTEGER,  INTENT(out) :: TestStatus, Error

    REAL(DP) :: Tolerance

    Error      = 1
    TestStatus = 0
    Tolerance  = ConservationRoundoffFactor * EPSILON( One )
    IF ( .NOT. IsFiniteDP( Value ) .OR. .NOT. IsFiniteDP( Inventory ) ) RETURN
    IF ( Inventory < Zero ) RETURN

    TestStatus = 2
    Error      = 0
    IF ( Value == Zero ) THEN
      TestStatus = 1
      RETURN
    END IF
    IF ( ABS( Value ) < MAX( Tolerance * Inventory, ConservationAbsoluteFloor ) ) TestStatus = 1
  END SUBROUTINE CheckConservation


  SUBROUTINE AdvanceBalancedStep_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax, &
      Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max, &
      MaxRecoveryIterations, SkipAnderson_Option )
    ! Advance all active points in iX_Start..iX_End by one conserved coupled
    ! fixed-point iteration:
    !   (1) capped radiation loss & Minerbo pressure increment
    !   (2) stiff-pair correction, piecewise-affine lepton inversion & momentum
    !       balance
    !   (3) raw-map admissibility restriction, constrained Anderson acceleration,
    !       and candidate admissibility restriction.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, DnuMax, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max
    LOGICAL,  INTENT(in), OPTIONAL :: SkipAnderson_Option

    INTEGER, PARAMETER :: iFlavorBracket_Init = 0, iFlavorBracket_SecondBreak = 1, iFlavorBracket_FinalBreak = 2, &
                          iFlavorBracket_Bisect = 3, iFlavorBracket_ExpandRay = 4, iFlavorBracket_ReEvalLo = 5, &
                          iFlavorBracket_ReEvalHi = 6, iFlavorBracket_Done = 7

    INTEGER  :: iX, iES, iS, iE, iE1, iE2, iFP, iFP0, iField, iCol, iFamily, iComponent
    INTEGER  :: iM, jM, kM, nCol, HistoryIndex, iStepPhase, iPass, iGrp, iFlavGrp, iLocal
    INTEGER  :: nES, nRangePoints, nLoopPoints, iAct, nStiffPoints, iSlot, iGroup
    INTEGER  :: nPointCoords, iPointCoord, nPointNodes, iPointNode
    INTEGER  :: nPointSpecies, iPointSpecies, nPointRows, iPointRow, nPointFamilies, iPointFamily
    INTEGER  :: nFamNodes, FamCnt1, FamCnt2, FamCnt3, nBreakpoints
    INTEGER  :: KeyA, KeyB
    REAL(DP) :: PrevCharge, PrevBreak, ValRef, F1_Loc, F2_Loc, F3_Loc, F4_Loc
    INTEGER  :: MaxGroupPasses, nNeedFlavor, nNeedSingleEmAb, nNonZero, Piece
    INTEGER  :: nPhaseActive, nPhase1NeedProbe, nDeferredFallback
    INTEGER(INT64) :: PackedPhase
    LOGICAL  :: SkipAndersonLoc, UseActiveCompact, AnyStiffPair, StiffLoss, HasEmAb
    REAL(DP) :: CandYe, CandYm
    INTEGER  :: Error, NodeErrLoc, ConeErr, CheckErr, TestStatus, NodeIters, RecIters
    INTEGER  :: RefTest1, RefTest2, RefTest3
    INTEGER  :: iMuonPoint, iChiral, iS1, iS2, iES_1, iES_2, iOff1, iRow, iRowLoc, nRowsFlav
    INTEGER  :: nBad, iBreak, RefBreak, BoundA, iGap, Gap
    INTEGER  :: iFlavor, nBreak_e, nBreak_m, iBreak_e, iBreak_m, Step_e, Step_m
    INTEGER  :: nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, ProbeMode, nFlavSpecies, nProbeActive
    LOGICAL  :: MovingFrame, UseRawMap, AllowZeroStep, ConsPass, AnyChanged, AnyStepNonZero
    LOGICAL  :: HasSingleEmAb, GroupTarget, InSterbenz_2, UseSterbenz, FactorProd, HasMuonDestr
    LOGICAL  :: UseMatResp
    LOGICAL  :: FlavorOverflow, HasBreak_e, HasBreak_m, PickElec, ProbeRight
    LOGICAL  :: ProbeRightLoc, WriteRef
    REAL(DP) :: CurBeta1, CurBeta2, CurBeta3, PressDotBeta1, PressDotBeta2, PressDotBeta3, UB1, UB2, UB3, dPressDotBeta1, &
      dPressDotBeta2, dPressDotBeta3
    REAL(DP) :: DnuMapLoc, IMap1, IMap2, IMap3, dDnuMapLoc, dIMap1, dIMap2, dIMap3
    REAL(DP) :: FluxResidual1, FluxResidual2, FluxResidual3, dNFStep1, dNFStep2, dNFStep3, dNFStep4
    REAL(DP) :: MuonCap, MuonDestr1, MuonDestr2, MuonDeg, TanhDeg, MaxMuonScale
    REAL(DP) :: CapNorm, DestrNorm1, DestrNorm2, Denom1, DenomAll
    REAL(DP) :: FamilySrc1, FamilySrc2, FamilySrc3, FamilySrcCorr1, FamilySrcCorr2, FamilySrcCorr3, FamilyDefect1, &
      FamilyDefect2, FamilyDefect3
    REAL(DP) :: GroupResNorm, GroupDnuSum, DnuFraction, Val, Weight, ChargeSign
    REAL(DP) :: ResNorm1, ResNorm2, ResNorm3, DnuSum1, DnuSum2, DnuSum3, DefLoc, SFamLoc
    REAL(DP) :: Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2
    REAL(DP) :: dDnu_Eq_A, dDnu_Eq_B, Gain, Loss, RowSum, RowCorr, dS_e, dS_m, ProdCoeff, AbsCurr
    REAL(DP) :: ChargeWeight_Loc, MatterWeight_Loc, DnuDirLocal, ValA
    REAL(DP) :: SlopeSum, LossSlope, NewSlope, MinAbs, ChargeRef
    REAL(DP) :: DnuChange, DnuBefore, DnuAfter, DnuDeparture, ChargeTerm
    REAL(DP) :: FlavorBound, FlavorBoundLoc, E_Min, E_Max, E_Lo, E_Hi, E_End, E_Try, E_Last
    REAL(DP) :: Dir_E, RayStep, RawExch, MappedExch, E_Break_e, E_Break_m, BreakpointExchange
    REAL(DP) :: LeptonMultiplierLo_e, LeptonMultiplierLo_mu
    REAL(DP) :: LeptonMultiplierTry_e, LeptonMultiplierTry_mu
    REAL(DP) :: I_Flav_Lo, I_Flav_Hi, I_Flav_Try, S_Mu_Lo, S_Mu_Hi, S_Mu_Try
    REAL(DP) :: Poly_C0, Poly_C1, Poly_C2, Q_Try, Q_Try_Scale, Q_Hi, dE_Seg, RootFrac, E_Root, E_SegMin, E_SegMax
    REAL(DP) :: Dnu_Raw, Dnu_Raw_Lo, Dnu_Raw_Hi, Dnu_Raw_Mid, dDnu_1, dDnu_2, LocalDeparture
    REAL(DP) :: LocalLin, LocalQuad, dI_Flav_Lin, dI_Flav_Quad
    REAL(DP) :: ConsSlope2, SrcSlope2, DenomSlope, ConsFrac, BoundaryPolyVal, BoundaryPolyScale, UncancScale, BoundaryRoundoffTol
    REAL(DP) :: LeptonMultiplier_e, LeptonMultiplier_mu, LeptonMultiplier
    REAL(DP) :: InvSlope, Dnu_New, MuonSrcDiff, MuonCorr, dYm_Map
    REAL(DP) :: SingleDeparture, SingleSrc, SingleDef, TargetChargeParam
    REAL(DP) :: CorrLoc, DensChg, DensAfter, Mom1, Mom2, Mom3
    REAL(DP) :: dYe_Step, dYm_Step, dBeta1, dBeta2, dBeta3, dE_Step, Beta1, Beta2, Beta3, CompSum, BetaNorm
    REAL(DP) :: dN_Loc, IntChg1, IntChg2, LepRes1, LepRes2, LepRes3, LepInv1, LepInv2, LepInv3
    REAL(DP) :: NodeEnergyChg, NodeLimFam, NodeLimExch1, NodeLimExch2, NodeLimExch3, NodeLimExch4
    REAL(DP) :: EnergyTransfer, LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7
    REAL(DP) :: TempGuess, RecT, StepFrac, NextFrac, CandVal
    REAL(DP) :: RowMax, RowTerm, RowSumSq, ProdNorm, SpScale, MomScale, MomNorm, FmVal
    REAL(DP) :: AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, NormSq, NormCol, DiagVal, BetaVal, DotVal
    REAL(DP) :: AlphaCol, U_Base1, U_Base2, U_Base3, U_Base4, dU_Step1, dU_Step2, dU_Step3, dU_Step4
    REAL(DP) :: NF_Base1, NF_Base2, NF_Base3, NF_Base4, NF_End1, NF_End2, NF_End3, NF_End4
    REAL(DP) :: FluxNorm, NF_Scale, NF_Tol, ScaleCone, Margin, ScaleT, Off1, Off2, ConeSlope1, ConeSlope2, Outward
    REAL(DP) :: LocalCoeffFrac, CoefficientFraction, ValB
    INTEGER  :: iFirst, iLast, iAdjust
    LOGICAL  :: RanKernel4
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkPt, nTeamsPt, nChunkSp, nTeamsSp, nChunkFam, nTeamsFam
#endif

    nES              = nE_G * nSpecies
    nRangePoints     = MAX( 0, iX_End - iX_Start + 1 )
    IF ( nRangePoints == 0 ) RETURN
    UseActiveCompact = ( nRangePoints > 1 ) .AND. ChunkUseActiveCompact &
                       .AND. ( ChunkActiveCount > 0 ) .AND. ( ChunkActiveCount < nRangePoints )
    nLoopPoints      = MERGE( ChunkActiveCount, nRangePoints, UseActiveCompact )
    nPointCoords     = nLoopPoints * nVar_FP
    nPointNodes      = nLoopPoints * nES
    nPointSpecies    = nLoopPoints * nSpecies
    nPointFamilies   = nLoopPoints * nTotalFamilies
#if defined(THORNADO_OMP_OL)
    nChunkPt  = ComputeOMPTeamChunkSize( nLoopPoints )
    nTeamsPt  = ComputeOMPTeamCount( nLoopPoints, nChunkPt )
    nChunkSp  = ComputeOMPTeamChunkSize( nPointSpecies )
    nTeamsSp  = ComputeOMPTeamCount( nPointSpecies, nChunkSp )
    nChunkFam = ComputeOMPTeamChunkSize( nPointFamilies )
    nTeamsFam = ComputeOMPTeamCount( nPointFamilies, nChunkFam )
#endif

    ! --- Kernel 1: Parallel per-(iX,iES) radiation U_Base copy, capped loss & Minerbo pressure ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iAct, iX, iES, iFP0, NodeErrLoc, MovingFrame, CurBeta1, CurBeta2, CurBeta3, PressDotBeta1, PressDotBeta2, &
    !$OMP   PressDotBeta3, &
    !$OMP          UB1, UB2, UB3, dPressDotBeta1, dPressDotBeta2, dPressDotBeta3, DnuMapLoc, IMap1, IMap2, IMap3, &
    !$OMP          dDnuMapLoc, dIMap1, dIMap2, dIMap3, FluxResidual1, FluxResidual2, FluxResidual3, &
    !$OMP          dNFStep1, dNFStep2, dNFStep3, dNFStep4 ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, dt, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iAct, iX, iES, iFP0, NodeErrLoc, MovingFrame, CurBeta1, CurBeta2, CurBeta3, PressDotBeta1, PressDotBeta2, &
    !$ACC   PressDotBeta3, &
    !$ACC          UB1, UB2, UB3, dPressDotBeta1, dPressDotBeta2, dPressDotBeta3, DnuMapLoc, IMap1, IMap2, IMap3, &
    !$ACC          dDnuMapLoc, dIMap1, dIMap2, dIMap3, FluxResidual1, FluxResidual2, FluxResidual3, &
    !$ACC          dNFStep1, dNFStep2, dNFStep3, dNFStep4 ) &
    !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, dt, DnuMax, UseActiveCompact )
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

      iFP0 = nConservedMoments * ( iES - 1 )
      U_Base(iFP0 + 1, iX) = U_FP(iFP0 + 1, iX)
      U_Base(iFP0 + 2, iX) = U_FP(iFP0 + 2, iX)
      U_Base(iFP0 + 3, iX) = U_FP(iFP0 + 3, iX)
      U_Base(iFP0 + 4, iX) = U_FP(iFP0 + 4, iX)

      dDnu_Corr(iES,iX) = Zero
      CurBeta1 = V(1,iX)
      CurBeta2 = V(2,iX)
      CurBeta3 = V(3,iX)
      MovingFrame = ( CurBeta1 /= Zero .OR. CurBeta2 /= Zero .OR. CurBeta3 /= Zero )
      NodeErrLoc  = 0
      IF ( MovingFrame ) THEN
        CALL ComputeMinerboPressureDotBeta_Scalar &
          ( DI_Uncapped(1,iES,iX), DI_Uncapped(2,iES,iX), &
            DI_Uncapped(3,iES,iX), DI_Uncapped(4,iES,iX), &
            CurBeta1, CurBeta2, CurBeta3, PressDotBeta1, PressDotBeta2, PressDotBeta3, NodeErrLoc )
        IF ( NodeErrLoc /= 0 ) THEN
          NodeError(iES,iX) = NodeErrLoc
          CYCLE
        END IF
      ELSE
        PressDotBeta1 = Zero
        PressDotBeta2 = Zero
        PressDotBeta3 = Zero
      END IF

      CALL ComputeCappedRadiationLoss_Scalar &
        ( NF_In(1,iES,iX), NF_In(2,iES,iX), NF_In(3,iES,iX), NF_In(4,iES,iX), &
          DI_Uncapped(1,iES,iX), DI_Uncapped(2,iES,iX), DI_Uncapped(3,iES,iX), DI_Uncapped(4,iES,iX), &
          PressDotBeta1, PressDotBeta2, PressDotBeta3, CurBeta1, CurBeta2, CurBeta3, dt, DnuMax, NumberProduction(iES,iX), &
            NumberRelaxation(iES,iX), FluxDamping(iES,iX), &
          RadResidual(1,iES,iX), RadResidual(2,iES,iX), RadResidual(3,iES,iX), RadResidual(4,iES,iX), &
          DnuMapLoc, IMap1, IMap2, IMap3, dDnuMapLoc, dIMap1, dIMap2, dIMap3, NodeErrLoc )
      IF ( NodeErrLoc /= 0 ) THEN
        NodeError(iES,iX) = NodeErrLoc
        CYCLE
      END IF

      Dnu_Map(iES,iX)     = DnuMapLoc
      dDnu_Map(iES,iX)    = dDnuMapLoc
      dDnu_Eq_Map(iES,iX) = ( DI_In(1,iES,iX) - Dnu_0_Node(iES,iX) ) &
                          + ( dDI(1,iES,iX) + dDnuMapLoc )
      IF ( DnuMapLoc > Zero ) THEN
        FluxResidual1 = IMap1 / DnuMapLoc
        FluxResidual2 = IMap2 / DnuMapLoc
        FluxResidual3 = IMap3 / DnuMapLoc
      ELSE
        FluxResidual1 = Zero
        FluxResidual2 = Zero
        FluxResidual3 = Zero
      END IF

      IF ( MovingFrame ) THEN
        dN_dDnu(iES,iX) = One + ( CurBeta1 * FluxResidual1 + CurBeta2 * FluxResidual2 + CurBeta3 * FluxResidual3 )
        CALL ComputeMinerboPressureIncDotBeta_Scalar &
          ( DI_Uncapped(1,iES,iX), DI_Uncapped(2,iES,iX), &
            DI_Uncapped(3,iES,iX), DI_Uncapped(4,iES,iX), &
            dDnuMapLoc, dIMap1, dIMap2, dIMap3, &
            DnuMapLoc, IMap1, IMap2, IMap3, &
            CurBeta1, CurBeta2, CurBeta3, Zero, Zero, Zero, &
            dPressDotBeta1, dPressDotBeta2, dPressDotBeta3, NodeErrLoc, &
            UnitPB1_Option=UB1, UnitPB2_Option=UB2, UnitPB3_Option=UB3 )
        IF ( NodeErrLoc /= 0 ) THEN
          NodeError(iES,iX) = NodeErrLoc
          CYCLE
        END IF
        dNF_dDnu(1,iES,iX) = dN_dDnu(iES,iX)
        dNF_dDnu(2,iES,iX) = FluxResidual1 + UB1
        dNF_dDnu(3,iES,iX) = FluxResidual2 + UB2
        dNF_dDnu(4,iES,iX) = FluxResidual3 + UB3
        dNFStep1           = dDnuMapLoc + ( CurBeta1 * dIMap1 + CurBeta2 * dIMap2 + CurBeta3 * dIMap3 )
        dNFStep2           = dIMap1 + dPressDotBeta1
        dNFStep3           = dIMap2 + dPressDotBeta2
        dNFStep4           = dIMap3 + dPressDotBeta3
      ELSE
        dN_dDnu(iES,iX)    = One
        dNF_dDnu(1,iES,iX) = One
        dNF_dDnu(2,iES,iX) = FluxResidual1
        dNF_dDnu(3,iES,iX) = FluxResidual2
        dNF_dDnu(4,iES,iX) = FluxResidual3
        dNFStep1           = dDnuMapLoc
        dNFStep2           = dIMap1
        dNFStep3           = dIMap2
        dNFStep4           = dIMap3
      END IF

      dF_Map(1,iES,iX)  = dNFStep2
      dF_Map(2,iES,iX)  = dNFStep3
      dF_Map(3,iES,iX)  = dNFStep4
      dNF_Map(1,iES,iX) = dNF(1,iES,iX) + dNFStep1
      dNF_Map(2,iES,iX) = dNF(2,iES,iX) + dNFStep2
      dNF_Map(3,iES,iX) = dNF(3,iES,iX) + dNFStep3
      dNF_Map(4,iES,iX) = dNF(4,iES,iX) + dNFStep4
      NodeError(iES,iX) = 0
    END DO

    ! --- Kernel 2a: Per-point stiff-pair detection & muon-weight setup ---
    ! Single-point CPU execution (nRangePoints == 1) calls ApplyStiffPairCorrection_Point
    ! inline; GPU offload builds and batched CPU execution collect stiff points into
    ! StiffPairPoints(1:nStiffPoints) and delegate to ApplyStiffPairCorrection_Range
    ! so the GPU compiler never inlines ApplyStiffPairCorrection_Point into Kernel 2a.
    SkipAndersonLoc = ( nHist_FP <= 1 )
    IF ( PRESENT( SkipAnderson_Option ) ) SkipAndersonLoc = SkipAndersonLoc .OR. SkipAnderson_Option
    nStiffPoints = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET
    DeviceCounter(2) = 0
    !$OMP END TARGET
#elif defined(THORNADO_OACC)
    !$ACC SERIAL
    DeviceCounter(2) = 0
    !$ACC END SERIAL
#else
    IF ( nRangePoints > 1 ) DeviceCounter(2) = 0
#endif
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX, iES, iS, iFP, iGroup, iLocal, iSlot, Error, AnyStiffPair, StiffLoss, HasEmAb, &
    !$OMP          MuonCap, MuonDestr1, MuonDestr2, &
    !$OMP          MuonDeg, TanhDeg, MaxMuonScale, CapNorm, DestrNorm1, DestrNorm2, &
    !$OMP          Denom1, DenomAll ) &
    !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nRangePoints, nE_G, nSpecies, nES, dt, DnuMax, UseActiveCompact ) &
    !$OMP REDUCTION( +: nStiffPoints )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, iS, iFP, iGroup, iLocal, iSlot, Error, AnyStiffPair, StiffLoss, HasEmAb, &
    !$ACC          MuonCap, MuonDestr1, MuonDestr2, &
    !$ACC          MuonDeg, TanhDeg, MaxMuonScale, CapNorm, DestrNorm1, DestrNorm2, &
    !$ACC          Denom1, DenomAll ) &
    !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nRangePoints, nE_G, nSpecies, nES, dt, DnuMax, UseActiveCompact ) &
    !$ACC REDUCTION( +: nStiffPoints )
#endif
    DO iAct = 1, nLoopPoints
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      StepPhaseActive(iX)      = 0
      StepRadiationChanged(iX) = 0
      StepRadiationNonZero(iX) = 0
      IF ( PointStatus(iX) /= 1 ) CYCLE

      DO iFP = FamilyOffset + 1, nVar_FP
        U_Base(iFP,iX) = U_FP(iFP,iX)
      END DO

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

#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      IF ( nRangePoints == 1 ) THEN
        CALL ApplyStiffPairCorrection_Point( iX, nE_G, nSpecies, nES, dt, DnuMax, Error )
        IF ( Error /= 0 ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)  = Error
          StageCode(iX)   = iStage_BalancedStage
          ReasonCode(iX)  = iReason_NumberMomentCorrection
          PointStatus(iX) = -1
          CYCLE
        END IF
      END IF
#endif

      MuonCap    = Zero
      MuonDestr1 = Zero
      MuonDestr2 = Zero
      IF ( ActiveMatter(2,iX) ) THEN
        MuonCap = MuonPairCap(iX)
        IF ( Ym(iX) /= Zero .AND. Mu_mu(iX) /= Zero .AND. T(iX) > Zero ) THEN
          MuonDeg = ABS( Mu_mu(iX) ) / ( BoltzmannConstant * T(iX) )
          TanhDeg = TANH( MuonDeg )
          IF ( TanhDeg > Zero ) THEN
            IF ( ABS( Ym(iX) ) < HUGE( One ) * TanhDeg ) MuonCap = SafeDivDP( ABS( Ym(iX) ), TanhDeg )
          END IF
        END IF
        MuonDestr1 = dt * MuonDestructionRate(1,iX)
        MuonDestr2 = dt * MuonDestructionRate(2,iX)
      END IF

      IF ( MuonCap < Zero .OR. .NOT. IsFiniteDP( MuonCap ) &
           .OR. MuonDestr1 < Zero .OR. MuonDestr2 < Zero &
           .OR. .NOT. ( IsFiniteDP( MuonDestr1 ) .AND. IsFiniteDP( MuonDestr2 ) ) &
           .OR. Workspace_nES /= nES ) THEN
        WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
        StatusCode(iX)  = 1
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_LeptonInvert
        PointStatus(iX) = -1
        CYCLE
      END IF

      StepMuonDestruction1(iX) = MuonDestr1
      StepMuonDestruction2(iX) = MuonDestr2
      MaxMuonScale       = MAX( MuonCap, MuonDestr1, MuonDestr2 )
      IF ( MaxMuonScale > Zero ) THEN
        CapNorm             = MuonCap    / MaxMuonScale
        DestrNorm1          = MuonDestr1 / MaxMuonScale
        DestrNorm2          = MuonDestr2 / MaxMuonScale
        Denom1              = CapNorm + DestrNorm1
        DenomAll            = Denom1  + DestrNorm2
        IF ( Denom1 > Zero ) THEN
          StepMuonChargeWeight(iX)  = CapNorm    / Denom1
          StepMuonMatterWeight(iX)  = DestrNorm1 / Denom1
        ELSE
          StepMuonChargeWeight(iX)  = One
          StepMuonMatterWeight(iX)  = Zero
        END IF
        StepFlavorSourceWeight(iX)    = Denom1     / DenomAll
        StepMuonSourceWeight(iX)    = DestrNorm2 / DenomAll
        StepScaledFlavorWeight(iX) = CapNorm    / DenomAll
      ELSE
        StepMuonChargeWeight(iX)    = One
        StepMuonMatterWeight(iX)    = Zero
        StepFlavorSourceWeight(iX)    = One
        StepMuonSourceWeight(iX)    = Zero
        StepScaledFlavorWeight(iX) = One
      END IF

      DO iES = 1, nES
        dDnu_Corr(iES,iX) = Zero
      END DO
      StepFamilyChargeChange(1,iX) = Zero
      StepFamilyChargeChange(2,iX) = Zero
      StepFamilyChargeChange(3,iX) = Zero

      StepPhaseActive(iX) = 1

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      IF ( .TRUE. ) THEN
#else
      IF ( nRangePoints > 1 ) THEN
#endif
        AnyStiffPair = .FALSE.
        DO iGroup = 1, nGroups(iX)
          StiffGroupFlag(iGroup,iX)        = .FALSE.
          StiffGroupHasEmAbFlav(iGroup,iX) = .FALSE.
          StiffGroupHaveDir(iGroup,iX)     = .FALSE.
          IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
          StiffLoss = .FALSE.
          HasEmAb   = .FALSE.
          DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
            iS = GroupSpecies(iLocal, iGroup, iX)
            DO iES = (iS - 1) * nE_G + 1, iS * nE_G
              IF ( dt * NumberRelaxation(iES,iX) > One ) StiffLoss = .TRUE.
              IF ( Chi(iES,iX) > Zero ) HasEmAb = .TRUE.
            END DO
          END DO
          IF ( StiffLoss ) THEN
            AnyStiffPair                     = .TRUE.
            StiffGroupFlag(iGroup,iX)        = .TRUE.
            StiffGroupHasEmAbFlav(iGroup,iX) = HasEmAb .OR. GroupHasFlavor(iGroup,iX)
          END IF
        END DO
        IF ( AnyStiffPair ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP ATOMIC CAPTURE
          DeviceCounter(2) = DeviceCounter(2) + 1
          iSlot            = DeviceCounter(2)
          !$OMP END ATOMIC
#elif defined(THORNADO_OACC)
          !$ACC ATOMIC CAPTURE
          DeviceCounter(2) = DeviceCounter(2) + 1
          iSlot            = DeviceCounter(2)
          !$ACC END ATOMIC
#else
          DeviceCounter(2) = DeviceCounter(2) + 1
          iSlot            = DeviceCounter(2)
#endif
          StiffPairPoints(iSlot) = iX
          nStiffPoints           = nStiffPoints + 1
        END IF
      END IF
    END DO

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    IF ( nStiffPoints > 0 ) THEN
      CALL ApplyStiffPairCorrection_Range( nStiffPoints, nE_G, nSpecies, nES, dt, DnuMax )
    END IF
#else
    IF ( nRangePoints > 1 .AND. nStiffPoints > 0 ) THEN
      CALL ApplyStiffPairCorrection_Range( nStiffPoints, nE_G, nSpecies, nES, dt, DnuMax )
    END IF
#endif

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
    MaxGroupPasses  = ChunkMaxGroupPasses
    nNeedSingleEmAb = MERGE( 1, 0, ChunkHasSingleEmAb )
#else
    IF ( iX_Start == iX_End ) THEN
      MaxGroupPasses  = nGroupPasses(iX_Start)
      HasSingleEmAb   = ANY( SpeciesGroup(1:nSpecies,iX_Start) == 0 )
      nNeedSingleEmAb = MERGE( 1, 0, HasSingleEmAb )
    ELSE
      MaxGroupPasses  = MAXVAL( nGroupPasses(iX_Start:iX_End) )
      nNeedSingleEmAb = MERGE( 1, 0, ANY( SpeciesGroup(1:nSpecies,iX_Start:iX_End) == 0 ) )
    END IF
#endif

    ! --- Coupled species groups: family-disjoint pass loop (1 pass for all Pair/NuPair/Brem runs) ---
    nRowsFlav      = 4 * nE_G
    nFlavSpecies   = MIN( 4, nSpecies )
    nPointRows     = nLoopPoints * nRowsFlav

    DO iPass = 1, MaxGroupPasses
      ! --- Kernel 2b-0: Flat per-(iX, iES) Pass-1 cap, Sterbenz flags & EmAb EquilibriumCoeffSum init ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iAct, iX, iES, iS, iFamily, iGrp, iMuonPoint, GroupTarget, Weight ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, iPass, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iAct, iX, iES, iS, iFamily, iGrp, iMuonPoint, GroupTarget, Weight ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, iPass, DnuMax, UseActiveCompact )
#endif
      DO iPointNode = 1, nPointNodes
        iAct = ( iPointNode - 1 ) / nES + 1
        iES  = iPointNode - ( iAct - 1 ) * nES
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepPhaseActive(iX) /= 1 .OR. iPass > nGroupPasses(iX) ) CYCLE
        iS          = ( iES - 1 ) / nE_G + 1
        iFamily     = ( iS + 1 ) / 2
        iGrp        = PassFamilyGroup(iFamily, iPass, iX)
        iMuonPoint  = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        GroupTarget = Enabled(iProc_IMD,iX) .AND. ( Workspace_nSpecies >= 4 )
        IF ( GroupTarget ) THEN
          EquilibriumCoeffSum(1,iES,iMuonPoint) = Zero
          EquilibriumCoeffSum(2,iES,iMuonPoint) = Zero
          EquilibriumCoeffSum(3,iES,iMuonPoint) = Zero
          EquilibriumCoeffCorr(1,iES,iMuonPoint)   = Zero
          EquilibriumCoeffCorr(2,iES,iMuonPoint)   = Zero
          EquilibriumCoeffCorr(3,iES,iMuonPoint)   = Zero
        END IF
        IF ( iGrp > 0 .AND. SpeciesGroup(iS,iX) == iGrp ) THEN
          Dnu_Cap(iES,iX)     = MIN( DnuMax, Dnu_Map(iES,iX) )
          dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX)
          IF ( Dnu_Map(iES,iX) >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
          IF ( Dnu_Map(iES,iX) == Zero )   dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
          InSterbenz(iES,iX)  = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
          IF ( GroupTarget .AND. .NOT. InSterbenz(iES,iX) ) THEN
            Weight = ChargeSign_ES(iES) * W2_Node(iES,iX)
            EquilibriumCoeffSum(iFamily,iES,iMuonPoint) = Weight * Chi(iES,iX)
          END IF
        END IF
      END DO

      ! --- Kernel 2b-1: Flat per-(iX, iRow) Pass-1 FlavScat & IMD row sums (0 barriers, 0 LDS) ---
      IF ( nSpecies >= 4 .AND. ChunkHasFlavor ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, GroupTarget, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
        !$OMP          iES_1, iES_2, ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
        !$OMP          Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, &
        !$OMP          FactorProd, Gain, Loss, Val, ProdCoeff, AbsCurr, RowSum, RowCorr, iE1 ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, GroupTarget, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
        !$ACC          iES_1, iES_2, ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
        !$ACC          Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, &
        !$ACC          FactorProd, Gain, Loss, Val, ProdCoeff, AbsCurr, RowSum, RowCorr, iE1 ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#endif
        DO iPointRow = 1, nPointRows
        iAct = ( iPointRow - 1 ) / nRowsFlav + 1
        iRow = iPointRow - ( iAct - 1 ) * nRowsFlav
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepPhaseActive(iX) /= 1 .OR. iPass > nGroupPasses(iX) ) CYCLE
        iFlavGrp = PassFlavorGroup(iPass,iX)
        IF ( iFlavGrp == 0 .OR. .NOT. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) CYCLE
        iMuonPoint         = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        GroupTarget        = Enabled(iProc_IMD,iX) .AND. ( Workspace_nSpecies >= 4 )
        Dnu_Trial(iRow,iX)  = Zero
        dDnu_Trial(iRow,iX) = Zero
        IF ( iRow <= 2 * nE_G ) THEN
          IF ( .NOT. HasAnyFlavScat(iX) ) CYCLE
          iChiral = ( iRow - 1 ) / nE_G + 1
          iE2     = iRow - ( iChiral - 1 ) * nE_G
          iS1     = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
          iOff1           = ( iS1 - 1 ) * nE_G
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
          Dnu_Trial(iRow,iX)  = RowSum
          dDnu_Trial(iRow,iX) = RowCorr
        ELSE
          IF ( .NOT. Enabled(iProc_IMD,iX) ) CYCLE
          iRowLoc = iRow - 2 * nE_G
          iChiral = ( iRowLoc - 1 ) / nE_G + 1
          iE2     = iRowLoc - ( iChiral - 1 ) * nE_G
          iS1     = iChiral
          IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
          iOff1           = ( iS1 - 1 ) * nE_G
          ChargeSign      = REAL( 3 - 2 * iChiral, DP )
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
          IF ( PreserveIMDProduction(iX) .AND. .NOT. InSterbenz_2 ) THEN
            DO iE1 = 1, nE_G
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu_Cap(iES_1,iX)
              OneMinusDnu_1 = One - Dnu_1
              RowSum        = RowSum + ( ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * OneMinusDnu_1 ) * OneMinusDnu_2 &
                                       + ( -FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * Dnu_1 ) * Dnu_2 )
            END DO
          ELSE IF ( PreserveIMDProduction(iX) ) THEN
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
                  EquilibriumCoeffSum(1,iES_2,iMuonPoint), EquilibriumCoeffCorr(1,iES_2,iMuonPoint) )
                CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, &
                  EquilibriumCoeffSum(2,iES_2,iMuonPoint), EquilibriumCoeffCorr(2,iES_2,iMuonPoint) )
                CALL AccumulateFamilySource( AbsCurr, RowSum, RowCorr )
              ELSE
                CALL AccumulateFamilySource( Val, RowSum, RowCorr )
              END IF
            END DO
          END IF
          Dnu_Trial(iRow,iX)  = RowSum
          dDnu_Trial(iRow,iX) = RowCorr
        END IF
        END DO
      END IF

      ! --- Kernel 2b-2a: Per-point Pass-1 exact fold, FamilyNodeIndex & per-group activation ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, iMuonPoint, GroupTarget, HasMuonDestr, iGrp, iFlavGrp, iS, iE1, iES, iFamily, &
      !$OMP          nFamNodes, FamCnt1, FamCnt2, FamCnt3, FamilySrc1, FamilySrc2, FamilySrc3, FamilySrcCorr1, FamilySrcCorr2, &
      !$OMP          FamilySrcCorr3, Weight, Val, ChargeSign, iRow, iChiral, iE2, dS_e, dS_m, &
      !$OMP          FamilyDefect1, FamilyDefect2, FamilyDefect3, ResNorm1, ResNorm2, ResNorm3, DnuSum1, DnuSum2, DnuSum3, &
      !$OMP          GroupResNorm, GroupDnuSum, DefLoc, SFamLoc, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, nSpecies, nES, dt, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iMuonPoint, GroupTarget, HasMuonDestr, iGrp, iFlavGrp, iS, iE1, iES, iFamily, &
      !$ACC          nFamNodes, FamCnt1, FamCnt2, FamCnt3, FamilySrc1, FamilySrc2, FamilySrc3, FamilySrcCorr1, FamilySrcCorr2, &
      !$ACC          FamilySrcCorr3, Weight, Val, ChargeSign, iRow, iChiral, iE2, dS_e, dS_m, &
      !$ACC          FamilyDefect1, FamilyDefect2, FamilyDefect3, ResNorm1, ResNorm2, ResNorm3, DnuSum1, DnuSum2, DnuSum3, &
      !$ACC          GroupResNorm, GroupDnuSum, DefLoc, SFamLoc, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, nSpecies, nES, dt, DnuMax, UseActiveCompact )
#endif
      DO iAct = 1, nLoopPoints
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        StepGroupActive(iX)     = 0
        StepFamilyActive(1,iX)  = 0
        StepFamilyActive(2,iX)  = 0
        StepFamilyActive(3,iX)  = 0
        StepFamilyError(1,iX)   = 0
        StepFamilyError(2,iX)   = 0
        StepFamilyError(3,iX)   = 0
        IF ( StepPhaseActive(iX) /= 1 ) CYCLE
        IF ( iPass > nGroupPasses(iX) ) CYCLE

        iMuonPoint   = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        GroupTarget  = Enabled(iProc_IMD,iX) .AND. ( Workspace_nSpecies >= 4 )
        HasMuonDestr = ( StepMuonDestruction1(iX) > Zero .OR. StepMuonDestruction2(iX) > Zero )
        iFlavGrp     = PassFlavorGroup(iPass,iX)

        FamCnt1 = 0
        FamCnt2 = 0
        FamCnt3 = 0
        DO iS = 1, nSpecies
          iFamily = ( iS + 1 ) / 2
          iGrp    = PassFamilyGroup(iFamily, iPass, iX)
          IF ( iGrp == 0 .OR. SpeciesGroup(iS,iX) /= iGrp ) CYCLE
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
            FamilyNodeIndex(nFamNodes + iE1,iFamily,iX) = ( iS - 1 ) * nE_G + iE1
          END DO
        END DO
        StepGroupFamilyCount(1,iX) = FamCnt1
        StepGroupFamilyCount(2,iX) = FamCnt2
        StepGroupFamilyCount(3,iX) = FamCnt3

        IF ( HasMuonDestr .AND. FamCnt2 > 0 .AND. FamCnt2 /= 2 * nE_G ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)      = 2
          StageCode(iX)       = iStage_BalancedStage
          ReasonCode(iX)      = iReason_LeptonInvert
          PointStatus(iX)     = -1
          StepPhaseActive(iX) = 0
          CYCLE
        END IF

        FamilySrc1     = Zero
        FamilySrc2     = Zero
        FamilySrc3     = Zero
        FamilySrcCorr1 = Zero
        FamilySrcCorr2 = Zero
        FamilySrcCorr3 = Zero
        IF ( GroupTarget ) THEN
          DO iS = 1, nSpecies
            iFamily = ( iS + 1 ) / 2
            iGrp    = PassFamilyGroup(iFamily, iPass, iX)
            IF ( iGrp == 0 .OR. SpeciesGroup(iS,iX) /= iGrp ) CYCLE
            DO iE1 = 1, nE_G
              iES    = ( iS - 1 ) * nE_G + iE1
              Weight = ChargeSign_ES(iES) * W2_Node(iES,iX)
              IF ( InSterbenz(iES,iX) ) THEN
                Val = ( -Weight * Chi(iES,iX) ) * dDnu_Eq_Cap(iES,iX)
              ELSE
                Val = ( -Weight * Chi(iES,iX) ) * Dnu_Cap(iES,iX)
              END IF
              IF ( iFamily == 1 ) THEN
                CALL AccumulateFamilySource( Val, FamilySrc1, FamilySrcCorr1 )
              ELSE IF ( iFamily == 2 ) THEN
                CALL AccumulateFamilySource( Val, FamilySrc2, FamilySrcCorr2 )
              ELSE
                CALL AccumulateFamilySource( Val, FamilySrc3, FamilySrcCorr3 )
              END IF
            END DO
          END DO
        ELSE
          DO iS = 1, nSpecies
            iFamily = ( iS + 1 ) / 2
            iGrp    = PassFamilyGroup(iFamily, iPass, iX)
            IF ( iGrp == 0 .OR. SpeciesGroup(iS,iX) /= iGrp ) CYCLE
            DO iE1 = 1, nE_G
              iES = ( iS - 1 ) * nE_G + iE1
              Val = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX)
              IF ( iFamily == 1 ) THEN
                FamilySrc1 = FamilySrc1 + Val
              ELSE IF ( iFamily == 2 ) THEN
                FamilySrc2 = FamilySrc2 + Val
              ELSE
                FamilySrc3 = FamilySrc3 + Val
              END IF
            END DO
          END DO
        END IF

        IF ( iFlavGrp > 0 .AND. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
          IF ( HasAnyFlavScat(iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                iRow = ( iChiral - 1 ) * nE_G + iE2
                dS_e = ChargeSign * Dnu_Trial(iRow,iX)
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource(  dS_e, FamilySrc1, FamilySrcCorr1 )
                  CALL AccumulateFamilySource( -dS_e, FamilySrc2, FamilySrcCorr2 )
                  IF ( dDnu_Trial(iRow,iX) /= Zero ) THEN
                    dS_m = ChargeSign * dDnu_Trial(iRow,iX)
                    CALL AccumulateFamilySource(  dS_m, FamilySrc1, FamilySrcCorr1 )
                    CALL AccumulateFamilySource( -dS_m, FamilySrc2, FamilySrcCorr2 )
                  END IF
                ELSE
                  FamilySrc1 = FamilySrc1 + dS_e
                  FamilySrc2 = FamilySrc2 - dS_e
                END IF
              END DO
            END DO
          END IF
          IF ( Enabled(iProc_IMD,iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                iRow = 2 * nE_G + ( iChiral - 1 ) * nE_G + iE2
                dS_e = ChargeSign * Dnu_Trial(iRow,iX)
                CALL AccumulateFamilySource(  dS_e, FamilySrc1, FamilySrcCorr1 )
                CALL AccumulateFamilySource( -dS_e, FamilySrc2, FamilySrcCorr2 )
                IF ( dDnu_Trial(iRow,iX) /= Zero ) THEN
                  dS_m = ChargeSign * dDnu_Trial(iRow,iX)
                  CALL AccumulateFamilySource(  dS_m, FamilySrc1, FamilySrcCorr1 )
                  CALL AccumulateFamilySource( -dS_m, FamilySrc2, FamilySrcCorr2 )
                END IF
              END DO
            END DO
          END IF
        END IF

        IF ( GroupTarget ) THEN
          DO iES = 1, nES
            CALL AccumulateFamilySource &
              ( Dnu_0_Node(iES,iX) * ( EquilibriumCoeffSum(1,iES,iMuonPoint) + EquilibriumCoeffCorr(1,iES,iMuonPoint) ), &
                FamilySrc1, FamilySrcCorr1 )
            CALL AccumulateFamilySource &
              ( Dnu_0_Node(iES,iX) * ( EquilibriumCoeffSum(2,iES,iMuonPoint) + EquilibriumCoeffCorr(2,iES,iMuonPoint) ), &
                FamilySrc2, FamilySrcCorr2 )
            CALL AccumulateFamilySource &
              ( Dnu_0_Node(iES,iX) * ( EquilibriumCoeffSum(3,iES,iMuonPoint) + EquilibriumCoeffCorr(3,iES,iMuonPoint) ), &
                FamilySrc3, FamilySrcCorr3 )
          END DO
          FamilySrc1 = FamilySrc1 + FamilySrcCorr1
          FamilySrc2 = FamilySrc2 + FamilySrcCorr2
          FamilySrc3 = FamilySrc3 + FamilySrcCorr3
        END IF

        FamilyDefect1 = -dt * FamilySrc1
        FamilyDefect2 = -dt * FamilySrc2
        FamilyDefect3 = -dt * FamilySrc3
        ResNorm1      = Zero
        ResNorm2      = Zero
        ResNorm3      = Zero
        DnuSum1       = Zero
        DnuSum2       = Zero
        DnuSum3       = Zero
        DO iS = 1, nSpecies
          iFamily = ( iS + 1 ) / 2
          iGrp    = PassFamilyGroup(iFamily, iPass, iX)
          IF ( iGrp == 0 .OR. SpeciesGroup(iS,iX) /= iGrp ) CYCLE
          DO iE1 = 1, nE_G
            iES = ( iS - 1 ) * nE_G + iE1
            Val = ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX)
            IF ( iFamily == 1 ) THEN
              FamilyDefect1 = FamilyDefect1 + Val
              ResNorm1      = ResNorm1 + W2_Node(iES,iX) * ABS( RadResidual(1,iES,iX) )
              DnuSum1       = DnuSum1  + W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX)
            ELSE IF ( iFamily == 2 ) THEN
              FamilyDefect2 = FamilyDefect2 + Val
              ResNorm2      = ResNorm2 + W2_Node(iES,iX) * ABS( RadResidual(1,iES,iX) )
              DnuSum2       = DnuSum2  + W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX)
            ELSE
              FamilyDefect3 = FamilyDefect3 + Val
              ResNorm3      = ResNorm3 + W2_Node(iES,iX) * ABS( RadResidual(1,iES,iX) )
              DnuSum3       = DnuSum3  + W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX)
            END IF
          END DO
        END DO

        ! Per-group early exit and exact per-group GroupResNorm / GroupDnuSum
        IF ( iFlavGrp > 0 ) THEN
          IF ( FamilyDefect1 == Zero .AND. FamilyDefect2 == Zero .AND. .NOT. HasMuonDestr ) THEN
            StepFamilyChargeChange(1,iX) = StepFamilyChargeChange(1,iX) + dt * FamilySrc1
            StepFamilyChargeChange(2,iX) = StepFamilyChargeChange(2,iX) + dt * FamilySrc2
          ELSE
            GroupResNorm = MAX( ResNorm1 + ResNorm2, ABS( FamilyDefect1 ), ABS( FamilyDefect2 ) )
            GroupDnuSum  = DnuSum1 + DnuSum2
            IF ( FamCnt1 > 0 ) THEN
              StepFamilyActive(1,iX)  = 2
              StepFamilyResNorm(1,iX) = GroupResNorm
              StepFamilyDnuSum(1,iX)  = GroupDnuSum
            END IF
            IF ( FamCnt2 > 0 ) THEN
              StepFamilyActive(2,iX)  = 2
              StepFamilyResNorm(2,iX) = GroupResNorm
              StepFamilyDnuSum(2,iX)  = GroupDnuSum
            END IF
          END IF
        END IF

        DO iFamily = 1, nTotalFamilies
          iGrp = PassFamilyGroup(iFamily, iPass, iX)
          IF ( iGrp == 0 .OR. iGrp == iFlavGrp ) CYCLE
          IF ( iFamily == 1 ) THEN
            DefLoc       = FamilyDefect1
            SFamLoc      = FamilySrc1
            GroupResNorm = MAX( ResNorm1, ABS( FamilyDefect1 ) )
            GroupDnuSum  = DnuSum1
          ELSE IF ( iFamily == 2 ) THEN
            DefLoc       = FamilyDefect2
            SFamLoc      = FamilySrc2
            GroupResNorm = MAX( ResNorm2, ABS( FamilyDefect2 ) )
            GroupDnuSum  = DnuSum2
          ELSE
            DefLoc       = FamilyDefect3
            SFamLoc      = FamilySrc3
            GroupResNorm = MAX( ResNorm3, ABS( FamilyDefect3 ) )
            GroupDnuSum  = DnuSum3
          END IF
          IF ( DefLoc == Zero .AND. .NOT. HasMuonDestr ) THEN
            StepFamilyChargeChange(iFamily,iX) = StepFamilyChargeChange(iFamily,iX) + dt * SFamLoc
          ELSE
            StepFamilyActive(iFamily,iX)  = 1
            StepFamilyResNorm(iFamily,iX) = GroupResNorm
            StepFamilyDnuSum(iFamily,iX)  = GroupDnuSum
          END IF
        END DO

        IF ( StepFamilyActive(1,iX) == 0 .AND. StepFamilyActive(2,iX) == 0 &
             .AND. StepFamilyActive(3,iX) == 0 ) CYCLE

        Error = 0
        IF ( .NOT. ( dt >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) Error = 1
        IF ( Error == 0 .AND. StepFamilyActive(2,iX) /= 0 .AND. StepMuonDestruction1(iX) > Zero ) THEN
          IF ( StepMuonChargeWeight(iX) < Zero .OR. StepMuonChargeWeight(iX) > One &
               .OR. StepMuonMatterWeight(iX) < Zero .OR. StepMuonMatterWeight(iX) > One ) Error = 1
        END IF
        IF ( Error /= 0 ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)         = Error
          StageCode(iX)          = iStage_BalancedStage
          ReasonCode(iX)         = iReason_LeptonInvert
          PointStatus(iX)        = -1
          StepPhaseActive(iX)    = 0
          StepFamilyActive(:,iX) = 0
          CYCLE
        END IF

        StepGroupActive(iX) = 1
      END DO

      ! --- Kernel 2b-2b: Parallel per-(iX, iES) LeptonNodeChargeWeight,
      !     LeptonNodeDirection, precomputed loss slope & packed breakpoints ---
      ! Stores packed key (2 * iES + iBound_LowerZero / iBound_UpperCap, or 0 for
      ! sentinels) in BreakpointNodeIndex (preserving exact FamilyNodeIndex order
      ! because iES is strictly increasing in iLocal) and stores the per-node
      ! slope term dt * Chi * (LeptonNodeChargeWeight / dN_dDnu) (scaled by
      ! StepMuonChargeWeight when muon matter response is active) in the unused
      ! NodeReductionTerms(iES,1,iX) slot so Kernel 2b-34 needs zero divisions.
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iAct, iX, iES, iS, iE1, iFamily, iGrp, iLocal, nFamNodes, nBreakpoints, &
      !$OMP          GroupResNorm, GroupDnuSum, DnuFraction, DnuDirLocal, LossSlope, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, iPass, dt, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iAct, iX, iES, iS, iE1, iFamily, iGrp, iLocal, nFamNodes, nBreakpoints, &
      !$ACC          GroupResNorm, GroupDnuSum, DnuFraction, DnuDirLocal, LossSlope, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, iPass, dt, DnuMax, UseActiveCompact )
#endif
      DO iPointNode = 1, nPointNodes
        iAct = ( iPointNode - 1 ) / nES + 1
        iES  = iPointNode - ( iAct - 1 ) * nES
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepGroupActive(iX) /= 1 ) CYCLE
        iS      = ( iES - 1 ) / nE_G + 1
        iFamily = ( iS + 1 ) / 2
        IF ( StepFamilyActive(iFamily,iX) == 0 ) CYCLE
        iGrp = PassFamilyGroup(iFamily, iPass, iX)
        IF ( iGrp == 0 .OR. SpeciesGroup(iS,iX) /= iGrp ) CYCLE

        GroupResNorm = StepFamilyResNorm(iFamily,iX)
        GroupDnuSum  = StepFamilyDnuSum(iFamily,iX)
        DnuFraction  = Zero
        IF ( GroupDnuSum > Zero ) THEN
          DnuFraction = SafeDivDP( W2_Node(iES,iX) * dN_dDnu(iES,iX) * Dnu_Cap(iES,iX), GroupDnuSum )
        END IF
        LeptonNodeChargeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
          * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction

        iE1       = iES - ( iS - 1 ) * nE_G
        nFamNodes = StepGroupFamilyCount(iFamily,iX)
        IF ( nFamNodes == 2 * nE_G ) THEN
          iLocal = MOD( iS - 1, 2 ) * nE_G + iE1
        ELSE
          iLocal = iE1
        END IF
        Error = 0
        IF ( ABS( ChargeSign_ES(iES) ) /= One .OR. W2_Node(iES,iX) <= Zero &
             .OR. dN_dDnu(iES,iX) <= Zero .OR. LeptonNodeChargeWeight(iES,iX) < Zero &
             .OR. Dnu_Map(iES,iX) < Zero .OR. Chi(iES,iX) < Zero ) THEN
          Error = 1
        ELSE IF ( LeptonNodeChargeWeight(iES,iX) == Zero ) THEN
          LeptonNodeDirection(iES,iX)                       = Zero
          NodeReductionTerms(iES,1,iX)                      = Zero
          LeptonMultiplierBreakpoint(2*iLocal-1,iFamily,iX) = Zero
          LeptonMultiplierBreakpoint(2*iLocal  ,iFamily,iX) = Zero
          BreakpointNodeIndex(2*iLocal-1,iFamily,iX)        = 0
          BreakpointNodeIndex(2*iLocal  ,iFamily,iX)        = 0
        ELSE
          DnuDirLocal = ChargeSign_ES(iES) * ( LeptonNodeChargeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)
          LeptonNodeDirection(iES,iX) = DnuDirLocal
          LossSlope   = dt * Chi(iES,iX) * ( LeptonNodeChargeWeight(iES,iX) / dN_dDnu(iES,iX) )
          IF ( iFamily == 2 .AND. StepMuonDestruction1(iX) > Zero ) LossSlope = StepMuonChargeWeight(iX) * LossSlope
          NodeReductionTerms(iES,1,iX) = LossSlope
          IF ( .NOT. IsFiniteDP( DnuDirLocal ) .OR. DnuDirLocal == Zero ) THEN
            Error = 3
          ELSE
            LeptonMultiplierBreakpoint(2*iLocal-1,iFamily,iX) = SafeDivDP( -Dnu_Map(iES,iX), DnuDirLocal )
            LeptonMultiplierBreakpoint(2*iLocal  ,iFamily,iX) = SafeDivDP( DnuMax - Dnu_Map(iES,iX), DnuDirLocal )
            BreakpointNodeIndex(2*iLocal-1,iFamily,iX)        = 2 * iES + iBound_LowerZero
            BreakpointNodeIndex(2*iLocal  ,iFamily,iX)        = 2 * iES + iBound_UpperCap
            IF ( .NOT. IsFiniteDP( LeptonMultiplierBreakpoint(2*iLocal-1,iFamily,iX) ) &
                 .OR. .NOT. IsFiniteDP( LeptonMultiplierBreakpoint(2*iLocal,iFamily,iX) ) ) THEN
              Error = 3
            END IF
          END IF
        END IF
        IF ( iLocal == 1 ) THEN
          nBreakpoints = 2 * nFamNodes + 1
          LeptonMultiplierBreakpoint(nBreakpoints,iFamily,iX) = Zero
          BreakpointNodeIndex(nBreakpoints,iFamily,iX)        = 0
        END IF
        NodeError(iES,iX) = Error
        IF ( Error /= 0 ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
          !$ACC ATOMIC UPDATE
#endif
          StepFamilyError(iFamily,iX) = StepFamilyError(iFamily,iX) + 1
        END IF
      END DO

      ! --- Kernel 2b-34: Per-(iX, iFamily) 2-array Ciura Shell sort & charge curve build ---
      ! Uses zero local stack arrays (preventing GPU scratch-memory thrash), sorts
      ! LeptonMultiplierBreakpoint with packed (2*iES + BoundType) keys in
      ! BreakpointNodeIndex, reads precomputed LossSlope from NodeReductionTerms(:,1,iX)
      ! and LeptonNodeDirection directly (zero inner divisions), and carries PrevCharge
      ! and PrevBreak in registers with inline finiteness validation.
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsFam) DIST_SCHEDULE(STATIC, nChunkFam) &
      !$OMP PRIVATE( iAct, iX, iFamily, nFamNodes, nBreakpoints, iGap, Gap, iBreak, iLocal, &
      !$OMP          ValA, ValB, ValRef, BoundA, KeyA, KeyB, &
      !$OMP          UseMatResp, ChargeWeight_Loc, MatterWeight_Loc, SlopeSum, iES, LossSlope, NewSlope, &
      !$OMP          RefBreak, MinAbs, ChargeRef, PrevCharge, PrevBreak, DnuDirLocal, DnuChange, DnuBefore, &
      !$OMP          DnuAfter, DnuDeparture, ChargeTerm, nBad ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointFamilies, dt, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iAct, iX, iFamily, nFamNodes, nBreakpoints, iGap, Gap, iBreak, iLocal, &
      !$ACC          ValA, ValB, ValRef, BoundA, KeyA, KeyB, &
      !$ACC          UseMatResp, ChargeWeight_Loc, MatterWeight_Loc, SlopeSum, iES, LossSlope, NewSlope, &
      !$ACC          RefBreak, MinAbs, ChargeRef, PrevCharge, PrevBreak, DnuDirLocal, DnuChange, DnuBefore, &
      !$ACC          DnuAfter, DnuDeparture, ChargeTerm, nBad ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointFamilies, dt, DnuMax, UseActiveCompact )
#endif
      DO iPointFamily = 1, nPointFamilies
        iAct    = ( iPointFamily - 1 ) / nTotalFamilies + 1
        iFamily = iPointFamily - ( iAct - 1 ) * nTotalFamilies
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepGroupActive(iX) /= 1 ) CYCLE
        IF ( StepFamilyActive(iFamily,iX) == 0 .OR. StepFamilyError(iFamily,iX) /= 0 ) CYCLE
        nFamNodes = StepGroupFamilyCount(iFamily,iX)
        IF ( nFamNodes == 0 ) CYCLE
        nBreakpoints     = 2 * nFamNodes + 1
        UseMatResp       = ( iFamily == 2 .AND. StepMuonDestruction1(iX) > Zero )
        ChargeWeight_Loc = MERGE( StepMuonChargeWeight(iX), One,  UseMatResp )
        MatterWeight_Loc = MERGE( StepMuonMatterWeight(iX), Zero, UseMatResp )

        DO iGap = 1, 6
          SELECT CASE ( iGap )
          CASE ( 1 )
            Gap = 132
          CASE ( 2 )
            Gap = 57
          CASE ( 3 )
            Gap = 23
          CASE ( 4 )
            Gap = 10
          CASE ( 5 )
            Gap = 4
          CASE DEFAULT
            Gap = 1
          END SELECT
          IF ( Gap >= nBreakpoints ) CYCLE
          DO iBreak = Gap + 1, nBreakpoints
            ValA   = LeptonMultiplierBreakpoint(iBreak,iFamily,iX)
            iLocal = iBreak - Gap
            ValB   = LeptonMultiplierBreakpoint(iLocal,iFamily,iX)
            IF ( ValB < ValA ) CYCLE
            KeyA = BreakpointNodeIndex(iBreak,iFamily,iX)
            KeyB = BreakpointNodeIndex(iLocal,iFamily,iX)
            IF ( ValB == ValA .AND. KeyB <= KeyA ) CYCLE
            LeptonMultiplierBreakpoint(iLocal + Gap,iFamily,iX) = ValB
            BreakpointNodeIndex(iLocal + Gap,iFamily,iX)        = KeyB
            iLocal = iLocal - Gap
            DO WHILE ( iLocal >= 1 )
              ValB = LeptonMultiplierBreakpoint(iLocal,iFamily,iX)
              IF ( ValB < ValA ) EXIT
              KeyB = BreakpointNodeIndex(iLocal,iFamily,iX)
              IF ( ValB == ValA .AND. KeyB <= KeyA ) EXIT
              LeptonMultiplierBreakpoint(iLocal + Gap,iFamily,iX) = ValB
              BreakpointNodeIndex(iLocal + Gap,iFamily,iX)        = KeyB
              iLocal = iLocal - Gap
            END DO
            LeptonMultiplierBreakpoint(iLocal + Gap,iFamily,iX) = ValA
            BreakpointNodeIndex(iLocal + Gap,iFamily,iX)        = KeyA
          END DO
        END DO

        SlopeSum = Zero
        DO iLocal = 1, nFamNodes
          iES = FamilyNodeIndex(iLocal,iFamily,iX)
          IF ( ChargeSign_ES(iES) < Zero ) THEN
            dDnu_Trial(iES,iX) = LeptonNodeChargeWeight(iES,iX)
            SlopeSum           = SlopeSum + LeptonNodeChargeWeight(iES,iX)
          ELSE
            dDnu_Trial(iES,iX) = Zero
          END IF
        END DO

        nBad     = 0
        FamilyChargeSegmentSlope(1,iFamily,iX) = SlopeSum
        IF ( .NOT. IsFiniteDP( SlopeSum ) .OR. SlopeSum < Zero ) nBad = nBad + 1
        RefBreak = 1
        ValRef   = LeptonMultiplierBreakpoint(1,iFamily,iX)
        MinAbs   = ABS( ValRef )
        DO iBreak = 1, nBreakpoints
          IF ( iBreak > 1 ) THEN
            ValA = LeptonMultiplierBreakpoint(iBreak,iFamily,iX)
            IF ( ABS( ValA ) < MinAbs ) THEN
              MinAbs   = ABS( ValA )
              RefBreak = iBreak
              ValRef   = ValA
            END IF
          END IF
          KeyA   = BreakpointNodeIndex(iBreak,iFamily,iX)
          iES    = KeyA / 2
          BoundA = KeyA - 2 * iES
          IF ( iES == 0 ) THEN
            FamilyChargeSegmentSlope(iBreak + 1,iFamily,iX) = SlopeSum
            IF ( .NOT. IsFiniteDP( SlopeSum ) .OR. SlopeSum < Zero ) nBad = nBad + 1
            CYCLE
          END IF
          LossSlope = NodeReductionTerms(iES,1,iX)
          IF ( BoundA == iBound_UpperCap ) THEN
            NewSlope = LeptonNodeChargeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
          ELSE
            NewSlope = MERGE( LeptonNodeChargeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
          END IF
          SlopeSum           = SlopeSum + ( NewSlope - dDnu_Trial(iES,iX) )
          dDnu_Trial(iES,iX) = NewSlope
          IF ( SlopeSum < Zero ) THEN
            SlopeSum = Zero
            DO iLocal = 1, nFamNodes
              SlopeSum = SlopeSum + dDnu_Trial(FamilyNodeIndex(iLocal,iFamily,iX),iX)
            END DO
          END IF
          FamilyChargeSegmentSlope(iBreak + 1,iFamily,iX) = SlopeSum
          IF ( .NOT. IsFiniteDP( SlopeSum ) .OR. SlopeSum < Zero ) nBad = nBad + 1
        END DO

        ChargeRef = Zero
        DO iLocal = 1, nFamNodes
          iES          = FamilyNodeIndex(iLocal,iFamily,iX)
          DnuDirLocal  = LeptonNodeDirection(iES,iX)
          DnuChange    = MAX( -Dnu_Map(iES,iX), DnuDirLocal * ValRef )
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
        IF ( UseMatResp ) ChargeRef = ChargeRef - MatterWeight_Loc * U_FP(FamilyOffset + 2, iX)
        FamilyChargeAtBreakpoint(RefBreak,iFamily,iX) = ChargeRef
        IF ( .NOT. IsFiniteDP( ChargeRef ) ) nBad = nBad + 1

        PrevCharge = ChargeRef
        PrevBreak  = ValRef
        DO iBreak = RefBreak + 1, nBreakpoints
          ValA       = LeptonMultiplierBreakpoint(iBreak,iFamily,iX)
          PrevCharge = PrevCharge + FamilyChargeSegmentSlope(iBreak,iFamily,iX) * ( ValA - PrevBreak )
          FamilyChargeAtBreakpoint(iBreak,iFamily,iX) = PrevCharge
          IF ( .NOT. IsFiniteDP( PrevCharge ) ) nBad = nBad + 1
          PrevBreak  = ValA
        END DO
        PrevCharge = ChargeRef
        PrevBreak  = ValRef
        DO iBreak = RefBreak - 1, 1, -1
          ValA       = LeptonMultiplierBreakpoint(iBreak,iFamily,iX)
          PrevCharge = PrevCharge - FamilyChargeSegmentSlope(iBreak + 1,iFamily,iX) * ( PrevBreak - ValA )
          FamilyChargeAtBreakpoint(iBreak,iFamily,iX) = PrevCharge
          IF ( .NOT. IsFiniteDP( PrevCharge ) ) nBad = nBad + 1
          PrevBreak  = ValA
        END DO

        IF ( nBad > 0 ) StepFamilyError(iFamily,iX) = 3
      END DO

      ! --- Kernel 2b-4b: Per-point family error check & flavor/non-flavor dispatch ---
      nNeedFlavor = 0
      IF ( nSpecies >= 4 .AND. ChunkHasFlavor ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, iFamily, iLocal, iES, Error ) FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact ) &
        !$OMP REDUCTION( +: nNeedFlavor )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFamily, iLocal, iES, Error ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact ) REDUCTION( +: nNeedFlavor )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepGroupActive(iX) /= 1 ) CYCLE
          Error = 0
          DO iFamily = 1, nTotalFamilies
            IF ( StepFamilyError(iFamily,iX) /= 0 .AND. Error == 0 ) THEN
              DO iLocal = 1, StepGroupFamilyCount(iFamily,iX)
                iES = FamilyNodeIndex(iLocal,iFamily,iX)
                IF ( NodeError(iES,iX) /= 0 ) THEN
                  Error = NodeError(iES,iX)
                  EXIT
                END IF
              END DO
              IF ( Error == 0 ) Error = StepFamilyError(iFamily,iX)
            END IF
          END DO
          IF ( Error /= 0 ) THEN
            WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
            StatusCode(iX)         = Error
            StageCode(iX)          = iStage_BalancedStage
            ReasonCode(iX)         = iReason_LeptonInvert
            PointStatus(iX)        = -1
            StepPhaseActive(iX)    = 0
            StepGroupActive(iX)    = 0
            StepFamilyActive(:,iX) = 0
            CYCLE
          END IF

          FamilyLeptonMultiplier(1,iX) = Zero
          FamilyLeptonMultiplier(2,iX) = Zero
          FamilyLeptonMultiplier(3,iX) = Zero
          IF ( StepFamilyActive(1,iX) == 2 .OR. StepFamilyActive(2,iX) == 2 ) THEN
            StepGroupActive(iX) = 2
            nNeedFlavor         = nNeedFlavor + 1
          ELSE
            StepGroupActive(iX) = 1
          END IF
        END DO
      ELSE
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, iFamily, iLocal, iES, Error ) FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFamily, iLocal, iES, Error ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepGroupActive(iX) /= 1 ) CYCLE
          Error = 0
          DO iFamily = 1, nTotalFamilies
            IF ( StepFamilyError(iFamily,iX) /= 0 .AND. Error == 0 ) THEN
              DO iLocal = 1, StepGroupFamilyCount(iFamily,iX)
                iES = FamilyNodeIndex(iLocal,iFamily,iX)
                IF ( NodeError(iES,iX) /= 0 ) THEN
                  Error = NodeError(iES,iX)
                  EXIT
                END IF
              END DO
              IF ( Error == 0 ) Error = StepFamilyError(iFamily,iX)
            END IF
          END DO
          IF ( Error /= 0 ) THEN
            WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
            StatusCode(iX)         = Error
            StageCode(iX)          = iStage_BalancedStage
            ReasonCode(iX)         = iReason_LeptonInvert
            PointStatus(iX)        = -1
            StepPhaseActive(iX)    = 0
            StepGroupActive(iX)    = 0
            StepFamilyActive(:,iX) = 0
            CYCLE
          END IF

          FamilyLeptonMultiplier(1,iX) = Zero
          FamilyLeptonMultiplier(2,iX) = Zero
          FamilyLeptonMultiplier(3,iX) = Zero
          StepGroupActive(iX)          = 1
        END DO
      END IF

      ! --- Kernels 2c-0..2c-7: Flat zero-barrier coupled electron-muon flavor-exchange root find ---
      ! Splits the 64-row FlavScat + IMD matrix contractions into separate flat
      ! per-(iX,iES) and per-(iX,iRow) kernels (zero nested PARALLEL DO, zero
      ! s_barrier races) driven by a host DO WHILE over the ~6..12 bisection probes.
      IF ( nNeedFlavor > 0 ) THEN
        ! --- Kernel 2c-0: Per-point search bounds [E_Min, E_Max] & probe state init ---
        ! Skip redundant host REDUCTION on nProbeActive: nNeedFlavor > 0 guarantees
        ! flavor-active points exist and Kernel 2c-4 performs the loop-exit reduction.
        nProbeActive = nNeedFlavor
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, iMuonPoint, iFlavGrp, FamCnt1, FamCnt2, MuonDestr2, FlavorBound, FlavorOverflow, &
        !$OMP          iFlavor, iChiral, FlavorBoundLoc, E_Min, E_Max, nBreak_e, nBreak_m, &
        !$OMP          RawExch, MappedExch, Error ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iMuonPoint, iFlavGrp, FamCnt1, FamCnt2, MuonDestr2, FlavorBound, FlavorOverflow, &
        !$ACC          iFlavor, iChiral, FlavorBoundLoc, E_Min, E_Max, nBreak_e, nBreak_m, &
        !$ACC          RawExch, MappedExch, Error ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepGroupActive(iX) /= 2 ) CYCLE

          iMuonPoint = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
          iFlavGrp   = PassFlavorGroup(iPass,iX)
          FamCnt1    = StepGroupFamilyCount(1,iX)
          FamCnt2    = StepGroupFamilyCount(2,iX)
          MuonDestr2 = StepMuonDestruction2(iX)
          Error      = 0

          FlavorBound    = Zero
          FlavorOverflow = .FALSE.
          IF ( .NOT. ( MuonDestr2 > Zero ) ) THEN
            DO iFlavor = 1, nFlavProcesses
              IF ( .NOT. Enabled(GetFlavorProcessID(iFlavor),iX) .OR. FlavorOverflow ) CYCLE
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp .OR. FlavorOverflow ) CYCLE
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

          E_Min = MERGE( -HUGE( One ), -FlavorBound, MuonDestr2 > Zero )
          E_Max = MERGE(  HUGE( One ),  FlavorBound, MuonDestr2 > Zero )
          IF ( .NOT. ( IsFiniteDP( E_Min ) .AND. IsFiniteDP( E_Max ) ) .OR. FamCnt1 == 0 .OR. FamCnt2 == 0 ) THEN
            Error = 2
          END IF

          nBreak_e = 2 * FamCnt1 + 1
          nBreak_m = 2 * FamCnt2 + 1
          IF ( Error == 0 ) THEN
            IF ( FamilyChargeSegmentSlope(1,1,iX) == Zero ) E_Min = MAX( E_Min, FamilyChargeAtBreakpoint(1,1,iX) )
            IF ( FamilyChargeSegmentSlope(nBreak_e+1,1,iX) == Zero ) E_Max = MIN( E_Max, FamilyChargeAtBreakpoint(nBreak_e,1,iX) )
            IF ( FamilyChargeSegmentSlope(1,2,iX) == Zero ) THEN
              IF ( StepMuonChargeWeight(iX) > Zero ) THEN
                RawExch = -FamilyChargeAtBreakpoint(1,2,iX)
                IF ( ABS( RawExch ) >= HUGE( One ) * StepMuonChargeWeight(iX) ) THEN
                  MappedExch = SIGN( HUGE( One ), RawExch )
                ELSE
                  MappedExch = SafeDivDP( RawExch, StepMuonChargeWeight(iX) )
                END IF
                E_Max = MIN( E_Max, MappedExch )
              ELSE IF ( FamilyChargeAtBreakpoint(1,2,iX) > Zero ) THEN
                Error = 2
              END IF
            END IF
            IF ( Error == 0 .AND. FamilyChargeSegmentSlope(nBreak_m+1,2,iX) == Zero ) THEN
              IF ( StepMuonChargeWeight(iX) > Zero ) THEN
                RawExch = -FamilyChargeAtBreakpoint(nBreak_m,2,iX)
                IF ( ABS( RawExch ) >= HUGE( One ) * StepMuonChargeWeight(iX) ) THEN
                  MappedExch = SIGN( HUGE( One ), RawExch )
                ELSE
                  MappedExch = SafeDivDP( RawExch, StepMuonChargeWeight(iX) )
                END IF
                E_Min = MAX( E_Min, MappedExch )
              ELSE IF ( FamilyChargeAtBreakpoint(nBreak_m,2,iX) < Zero ) THEN
                Error = 2
              END IF
            END IF
            IF ( Error == 0 .AND. E_Min > E_Max ) Error = 2
          END IF

          IF ( Error /= 0 ) THEN
            WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
            StatusCode(iX)         = Error
            StageCode(iX)          = iStage_BalancedStage
            ReasonCode(iX)         = iReason_FlavorInvert
            PointStatus(iX)        = -1
            StepPhaseActive(iX)    = 0
            StepGroupActive(iX)    = 0
            StepFamilyActive(:,iX) = 0
            FlavorInversionError(iX)          = Error
            FlavorBracketState(iX)    = iFlavorBracket_Done
            CYCLE
          END IF

          FlavorInversionError(iX)             = 0
          FlavorExch_Min(iX)           = E_Min
          FlavorExch_Max(iX)           = E_Max
          FlavorExch_Lo(iX)            = MAX( E_Min, MIN( Zero, E_Max ) )
          FlavorExch_Hi(iX)            = FlavorExch_Lo(iX)
          FlavorDir(iX)             = One
          FlavorProbeRight(iX)      = .TRUE.
          FlavorFoundRoot(iX)       = .FALSE.
          FlavorEarlyExact(iX)      = .FALSE.
          FlavorBracketState(iX)       = iFlavorBracket_Init
          FlavorBreakpointCountAll(iX)        = 0
          FlavorBreakpointCountFinite(iX)        = 0
          FlavorBracketIdxLo(iX)           = 1
          FlavorBracketIdxHi(iX)           = 2
          FlavorLeptonMult_e(iX)    = Zero
          FlavorLeptonMult_mu(iX)   = Zero
          FlavorLeptonMultLo_e(iX)  = Zero
          FlavorLeptonMultLo_mu(iX) = Zero
          FlavorLeptonMultHi_e(iX)  = Zero
          FlavorLeptonMultHi_mu(iX) = Zero
          FlavorCurrent_Lo(iX)          = Zero
          FlavorCurrent_Hi(iX)          = Zero
          FlavorMuonSource_Lo(iX)       = Zero
          FlavorMuonSource_Hi(iX)       = Zero
          FlavorExch_Last(iX)          = Zero
          FlavorRayStep(iX)         = One
        END DO

        ! --- Host-driven probe loop: flat 2c-1 -> 2c-2 -> 2c-3 -> 2c-4 ---
        DO WHILE ( nProbeActive > 0 )
          ! --- Kernel 2c-1: Per-point probe E_Try select & flavor charge-path inversion ---
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
          !$OMP PRIVATE( iX, iMuonPoint, ProbeMode, WriteRef, ProbeRightLoc, E_Try, iMid, &
          !$OMP          LeptonMultiplierTry_e, LeptonMultiplierTry_mu, Error ) &
          !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iMuonPoint, ProbeMode, WriteRef, ProbeRightLoc, E_Try, iMid, &
          !$ACC          LeptonMultiplierTry_e, LeptonMultiplierTry_mu, Error ) &
          !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#endif
          DO iAct = 1, nLoopPoints
            IF ( UseActiveCompact ) THEN
              iX = ActivePoints(iAct)
            ELSE
              iX = iX_Start + iAct - 1
            END IF
            IF ( StepGroupActive(iX) /= 2 .OR. FlavorBracketState(iX) == iFlavorBracket_Done ) CYCLE

            iMuonPoint    = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
            ProbeMode     = FlavorBracketState(iX)
            WriteRef      = .FALSE.
            ProbeRightLoc = FlavorProbeRight(iX)
            Error         = 0

            IF ( ProbeMode == iFlavorBracket_Init ) THEN
              E_Try         = FlavorExch_Lo(iX)
              ProbeRightLoc = .TRUE.
              WriteRef      = .TRUE.
            ELSE IF ( ProbeMode == iFlavorBracket_SecondBreak ) THEN
              E_Try = FlavorExchangeBreakpoint(2,iMuonPoint)
            ELSE IF ( ProbeMode == iFlavorBracket_FinalBreak ) THEN
              E_Try = FlavorExchangeBreakpoint(FlavorBreakpointCountFinite(iX),iMuonPoint)
            ELSE IF ( ProbeMode == iFlavorBracket_Bisect ) THEN
              iMid  = ( FlavorBracketIdxLo(iX) + FlavorBracketIdxHi(iX) ) / 2
              E_Try = FlavorExchangeBreakpoint(iMid,iMuonPoint)
            ELSE IF ( ProbeMode == iFlavorBracket_ExpandRay ) THEN
              E_Try = FlavorExch_Last(iX) + FlavorDir(iX) * FlavorRayStep(iX)
              IF ( .NOT. IsFiniteDP( E_Try ) ) THEN
                FlavorInversionError(iX)       = 2
                FlavorBracketState(iX) = iFlavorBracket_Done
                CYCLE
              END IF
            ELSE IF ( ProbeMode == iFlavorBracket_ReEvalLo ) THEN
              FlavorExch_Lo(iX) = FlavorExchangeBreakpoint(FlavorBracketIdxLo(iX),iMuonPoint)
              E_Try          = FlavorExch_Lo(iX)
              WriteRef       = .TRUE.
            ELSE
              FlavorExch_Hi(iX) = FlavorExchangeBreakpoint(FlavorBracketIdxHi(iX),iMuonPoint)
              E_Try          = FlavorExch_Hi(iX)
            END IF

            FlavorExch_Try(iX)         = E_Try
            FlavorWriteRef(iX)      = WriteRef
            FlavorProbeRightLoc(iX) = ProbeRightLoc

            CALL InvertFlavorChargePaths_Point &
              ( iX, StepGroupFamilyCount(1,iX), StepGroupFamilyCount(2,iX), StepMuonChargeWeight(iX), &
                E_Try, ProbeRightLoc, LeptonMultiplierTry_e, LeptonMultiplierTry_mu, Error )
            IF ( Error /= 0 ) THEN
              FlavorInversionError(iX)       = Error
              FlavorBracketState(iX) = iFlavorBracket_Done
              CYCLE
            END IF
            FlavorLeptonMultTry_e(iX)  = LeptonMultiplierTry_e
            FlavorLeptonMultTry_mu(iX) = LeptonMultiplierTry_mu
          END DO

          ! --- Kernel 2c-2: Flat per-(iX, iES) probe node prep (256-thread cce$noloop$form) ---
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iAct, iX, iES, iS, iFlavGrp, iMuonPoint, LeptonMultiplier, Dnu_Raw ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, nFlavSpecies, iPass, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iAct, iX, iES, iS, iFlavGrp, iMuonPoint, LeptonMultiplier, Dnu_Raw ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, nFlavSpecies, iPass, DnuMax, UseActiveCompact )
#endif
          DO iPointNode = 1, nPointNodes
            iAct = ( iPointNode - 1 ) / nES + 1
            iES  = iPointNode - ( iAct - 1 ) * nES
            IF ( UseActiveCompact ) THEN
              iX = ActivePoints(iAct)
            ELSE
              iX = iX_Start + iAct - 1
            END IF
            IF ( StepGroupActive(iX) /= 2 .OR. FlavorBracketState(iX) == iFlavorBracket_Done ) CYCLE

            iMuonPoint = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
            iFlavGrp   = PassFlavorGroup(iPass,iX)
            iS         = ( iES - 1 ) / nE_G + 1
            IF ( iS <= nFlavSpecies .AND. SpeciesGroup(iS,iX) == iFlavGrp ) THEN
              LeptonMultiplier       = MERGE( FlavorLeptonMultTry_e(iX), FlavorLeptonMultTry_mu(iX), iS <= 2 )
              Dnu_Raw                = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * LeptonMultiplier
              Dnu_Hi(iES,iMuonPoint) = MIN( DnuMax, MAX( Zero, Dnu_Raw ) )
            ELSE
              Dnu_Hi(iES,iMuonPoint) = Zero
            END IF
            IF ( FlavorWriteRef(iX) ) Dnu_Lo(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint)
            IF ( iS <= nFlavSpecies ) THEN
              LeptonMultiplier = MERGE( FlavorLeptonMultTry_e(iX), FlavorLeptonMultTry_mu(iX), iS <= 2 )
              Dnu_Raw          = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * LeptonMultiplier
              IF ( Dnu_Raw > Zero .AND. Dnu_Raw < DnuMax ) THEN
                dDnu_Eq_Flav(iES,iMuonPoint) = dDnu_Eq_Map(iES,iX) + LeptonNodeDirection(iES,iX) * LeptonMultiplier
              ELSE
                dDnu_Eq_Flav(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint) - Dnu_0_Node(iES,iX)
              END IF
              OneMinusDnu_Flav(iES,iMuonPoint) = One - Dnu_Hi(iES,iMuonPoint)
              InSterbenz(iES,iX)               = InSterbenzInterval( Dnu_Hi(iES,iMuonPoint), Dnu_0_Node(iES,iX) )
            END IF
          END DO

          ! --- Kernel 2c-3: Flat per-(iX, iRow) 64-row probe FlavScat + IMD contraction ---
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
          !$OMP          iES_1, iES_2, Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
          !$OMP          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, Gain, Loss, RowSum, iE1 ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
          !$ACC          iES_1, iES_2, Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, &
          !$ACC          dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, Gain, Loss, RowSum, iE1 ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#endif
          DO iPointRow = 1, nPointRows
            iAct = ( iPointRow - 1 ) / nRowsFlav + 1
            iRow = iPointRow - ( iAct - 1 ) * nRowsFlav
            IF ( UseActiveCompact ) THEN
              iX = ActivePoints(iAct)
            ELSE
              iX = iX_Start + iAct - 1
            END IF
            IF ( StepGroupActive(iX) /= 2 .OR. FlavorBracketState(iX) == iFlavorBracket_Done ) CYCLE
            IF ( .NOT. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) CYCLE

            iMuonPoint        = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
            iFlavGrp          = PassFlavorGroup(iPass,iX)
            Dnu_Trial(iRow,iX) = Zero
            IF ( iRow <= 2 * nE_G ) THEN
              IF ( .NOT. HasAnyFlavScat(iX) ) CYCLE
              iChiral = ( iRow - 1 ) / nE_G + 1
              iE2     = iRow - ( iChiral - 1 ) * nE_G
              iS1     = iChiral
              IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
              iOff1         = ( iS1 - 1 ) * nE_G
              iS2           = iChiral + 2
              iES_2         = ( iS2 - 1 ) * nE_G + iE2
              Dnu_2         = Dnu_Hi(iES_2,iMuonPoint)
              OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iMuonPoint)
              InSterbenz_2  = InSterbenz(iES_2,iX)
              RowSum        = Zero
              IF ( .NOT. InSterbenz_2 ) THEN
                DO iE1 = 1, nE_G
                  Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                  Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                  IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                  iES_1  = iOff1 + iE1
                  RowSum = RowSum + ( Gain * Dnu_2 ) * OneMinusDnu_Flav(iES_1,iMuonPoint) &
                                  + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * OneMinusDnu_2
                END DO
              ELSE
                Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iMuonPoint)
                DO iE1 = 1, nE_G
                  Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                  Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
                  IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                  iES_1 = iOff1 + iE1
                  IF ( InSterbenz(iES_1,iX) ) THEN
                    dDnu_Eq_A = dDnu_Eq_Flav(iES_1,iMuonPoint)
                    RowSum = RowSum + ( ( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B &
                                        + Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) &
                                      + ( -( Gain * Dnu_0_2 * dDnu_Eq_A ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_A ) ) ) &
                                      + ( -( Gain * dDnu_Eq_A * dDnu_Eq_B ) + Loss * dDnu_Eq_A * dDnu_Eq_B )
                  ELSE
                    RowSum = RowSum + ( Gain * Dnu_2 ) * OneMinusDnu_Flav(iES_1,iMuonPoint) &
                                    + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * OneMinusDnu_2
                  END IF
                END DO
              END IF
              Dnu_Trial(iRow,iX) = RowSum
            ELSE
              IF ( .NOT. Enabled(iProc_IMD,iX) ) CYCLE
              iRowLoc = iRow - 2 * nE_G
              iChiral = ( iRowLoc - 1 ) / nE_G + 1
              iE2     = iRowLoc - ( iChiral - 1 ) * nE_G
              iS1     = iChiral
              IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
              iOff1         = ( iS1 - 1 ) * nE_G
              iS2           = 5 - iChiral
              iES_2         = ( iS2 - 1 ) * nE_G + iE2
              Dnu_2         = Dnu_Hi(iES_2,iMuonPoint)
              OneMinusDnu_2 = OneMinusDnu_Flav(iES_2,iMuonPoint)
              InSterbenz_2  = InSterbenz(iES_2,iX)
              RowSum        = Zero
              IF ( .NOT. InSterbenz_2 ) THEN
                DO iE1 = 1, nE_G
                  Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                  Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                  IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                  iES_1  = iOff1 + iE1
                  RowSum = RowSum + ( Gain * OneMinusDnu_Flav(iES_1,iMuonPoint) ) * OneMinusDnu_2 &
                                  + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * Dnu_2
                END DO
              ELSE
                Dnu_0_2         = Dnu_0_Node(iES_2,iX)
                OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
                dDnu_Eq_B       = dDnu_Eq_Flav(iES_2,iMuonPoint)
                DO iE1 = 1, nE_G
                  Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                  Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                  IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
                  iES_1 = iOff1 + iE1
                  IF ( InSterbenz(iES_1,iX) ) THEN
                    dDnu_Eq_A = dDnu_Eq_Flav(iES_1,iMuonPoint)
                    RowSum = RowSum + ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_A ) - ( Loss * Dnu_0_2 * dDnu_Eq_A ) ) &
                                      + ( -( Gain * OneMinusDnu_0(iES_1,iX) * dDnu_Eq_B ) &
                                          - ( Loss * Dnu_0_Node(iES_1,iX) * dDnu_Eq_B ) ) ) &
                                      + ( Gain * dDnu_Eq_A * dDnu_Eq_B - Loss * dDnu_Eq_A * dDnu_Eq_B )
                  ELSE
                    RowSum = RowSum + ( Gain * OneMinusDnu_Flav(iES_1,iMuonPoint) ) * OneMinusDnu_2 &
                                    + ( -Loss * Dnu_Hi(iES_1,iMuonPoint) ) * Dnu_2
                  END IF
                END DO
              END IF
              Dnu_Trial(iRow,iX) = RowSum
            END IF
          END DO

          ! --- Kernel 2c-4: Per-point probe fold, S_Mu_Try, state-machine advance & active count ---
          nProbeActive = 0
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
          !$OMP PRIVATE( iX, iMuonPoint, iFlavGrp, FamCnt1, FamCnt2, MuonDestr2, ProbeMode, nBreak_e, nBreak_m, &
          !$OMP          LeptonMultiplierTry_e, LeptonMultiplierTry_mu, LeptonMultiplierLo_e, LeptonMultiplierLo_mu, &
          !$OMP          S_Mu_Try, I_Flav_Try, iLocal, iES, Dnu_Raw, LocalDeparture, &
          !$OMP          iChiral, ChargeSign, RowSum, iE2, Poly_C0, Dir_E, ProbeRight, E_Lo, E_Hi, &
          !$OMP          E_End, E_Try, E_Last, RayStep, iBreak_e, iBreak_m, Step_e, Step_m, &
          !$OMP          nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, HasBreak_e, HasBreak_m, &
          !$OMP          PickElec, E_Break_e, E_Break_m, RawExch, BreakpointExchange, &
          !$OMP          Q_Try, Q_Try_Scale, Q_Hi, Error ) &
          !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, dt, DnuMax, UseActiveCompact ) &
          !$OMP REDUCTION( +: nProbeActive )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iMuonPoint, iFlavGrp, FamCnt1, FamCnt2, MuonDestr2, ProbeMode, nBreak_e, nBreak_m, &
          !$ACC          LeptonMultiplierTry_e, LeptonMultiplierTry_mu, LeptonMultiplierLo_e, LeptonMultiplierLo_mu, &
          !$ACC          S_Mu_Try, I_Flav_Try, iLocal, iES, Dnu_Raw, LocalDeparture, &
          !$ACC          iChiral, ChargeSign, RowSum, iE2, Poly_C0, Dir_E, ProbeRight, E_Lo, E_Hi, &
          !$ACC          E_End, E_Try, E_Last, RayStep, iBreak_e, iBreak_m, Step_e, Step_m, &
          !$ACC          nBreakAll, nBreakFin, iE_Lo, iE_Hi, iMid, HasBreak_e, HasBreak_m, &
          !$ACC          PickElec, E_Break_e, E_Break_m, RawExch, BreakpointExchange, &
          !$ACC          Q_Try, Q_Try_Scale, Q_Hi, Error ) &
          !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, dt, DnuMax, UseActiveCompact ) &
          !$ACC REDUCTION( +: nProbeActive )
#endif
          DO iAct = 1, nLoopPoints
            IF ( UseActiveCompact ) THEN
              iX = ActivePoints(iAct)
            ELSE
              iX = iX_Start + iAct - 1
            END IF
            IF ( StepGroupActive(iX) /= 2 .OR. FlavorBracketState(iX) == iFlavorBracket_Done ) CYCLE

            iMuonPoint             = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
            iFlavGrp               = PassFlavorGroup(iPass,iX)
            FamCnt1                = StepGroupFamilyCount(1,iX)
            FamCnt2                = StepGroupFamilyCount(2,iX)
            nBreak_e               = 2 * FamCnt1 + 1
            nBreak_m               = 2 * FamCnt2 + 1
            MuonDestr2             = StepMuonDestruction2(iX)
            ProbeMode              = FlavorBracketState(iX)
            LeptonMultiplierTry_e  = FlavorLeptonMultTry_e(iX)
            LeptonMultiplierTry_mu = FlavorLeptonMultTry_mu(iX)
            E_Try                  = FlavorExch_Try(iX)
            Error                  = 0

            S_Mu_Try = Zero
            IF ( MuonDestr2 > Zero ) THEN
              DO iLocal = 1, FamCnt2
                iES            = FamilyNodeIndex(iLocal,2,iX)
                Dnu_Raw        = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * LeptonMultiplierTry_mu
                LocalDeparture = Dnu_Hi(iES,iMuonPoint) - Dnu_0_Node(iES,iX)
                IF ( Dnu_Raw > Zero .AND. Dnu_Raw < DnuMax ) LocalDeparture = &
                  dDnu_Eq_Map(iES,iX) + LeptonNodeDirection(iES,iX) * LeptonMultiplierTry_mu
                S_Mu_Try = S_Mu_Try - ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * LocalDeparture
              END DO
              S_Mu_Try = dt * S_Mu_Try
            END IF
            FlavorMuonSource_Try(iX) = S_Mu_Try

            I_Flav_Try = Zero
            IF ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) THEN
              IF ( HasAnyFlavScat(iX) ) THEN
                DO iChiral = 1, 2
                  IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  RowSum     = Zero
                  DO iE2 = 1, nE_G
                    RowSum = RowSum + Dnu_Trial(( iChiral - 1 ) * nE_G + iE2, iX)
                  END DO
                  I_Flav_Try = I_Flav_Try + ChargeSign * RowSum
                END DO
              END IF
              IF ( Enabled(iProc_IMD,iX) ) THEN
                DO iChiral = 1, 2
                  IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  RowSum     = Zero
                  DO iE2 = 1, nE_G
                    RowSum = RowSum + Dnu_Trial(2 * nE_G + ( iChiral - 1 ) * nE_G + iE2, iX)
                  END DO
                  I_Flav_Try = I_Flav_Try + ChargeSign * RowSum
                END DO
              END IF
            END IF
            FlavorCurrent_Try(iX) = I_Flav_Try

            IF ( ProbeMode == iFlavorBracket_Init ) THEN
              E_Lo                      = FlavorExch_Lo(iX)
              FlavorLeptonMultLo_e(iX)  = LeptonMultiplierTry_e
              FlavorLeptonMultLo_mu(iX) = LeptonMultiplierTry_mu
              FlavorCurrent_Lo(iX)          = I_Flav_Try
              FlavorMuonSource_Lo(iX)       = S_Mu_Try
              IF ( MuonDestr2 > Zero ) THEN
                Poly_C0 = E_Lo - StepFlavorSourceWeight(iX) * dt * I_Flav_Try - StepMuonSourceWeight(iX) * ( S_Mu_Try - &
                  U_FP(FamilyOffset + 2, iX) )
              ELSE
                Poly_C0 = E_Lo - dt * I_Flav_Try
              END IF
              IF ( Poly_C0 == Zero ) THEN
                FlavorLeptonMult_e(iX)  = LeptonMultiplierTry_e
                FlavorLeptonMult_mu(iX) = LeptonMultiplierTry_mu
                FlavorFoundRoot(iX)     = .TRUE.
                FlavorEarlyExact(iX)    = .TRUE.
                FlavorBracketState(iX)     = iFlavorBracket_Done
                CYCLE
              END IF

              Dir_E                = MERGE( -One, One, Poly_C0 > Zero )
              ProbeRight           = ( Dir_E > Zero )
              FlavorDir(iX)        = Dir_E
              FlavorProbeRight(iX) = ProbeRight
              E_End                = MERGE( FlavorExch_Min(iX), FlavorExch_Max(iX), Dir_E < Zero )
              IF ( Dir_E > Zero ) THEN
                iBreak_e = 1
                Step_e   = 1
                iBreak_m = nBreak_m
                Step_m   = -1
              ELSE
                iBreak_e = nBreak_e
                Step_e   = -1
                iBreak_m = 1
                Step_m   = 1
              END IF
              nBreakAll                 = 1
              FlavorExchangeBreakpoint(1,iMuonPoint) = E_Lo
              E_Break_e                 = Zero
              E_Break_m                 = Zero
              DO
                HasBreak_e = .FALSE.
                DO WHILE ( iBreak_e >= 1 .AND. iBreak_e <= nBreak_e )
                  E_Break_e = FamilyChargeAtBreakpoint(iBreak_e,1,iX)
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
                IF ( StepMuonChargeWeight(iX) > Zero ) THEN
                  DO WHILE ( iBreak_m >= 1 .AND. iBreak_m <= nBreak_m )
                    RawExch = -FamilyChargeAtBreakpoint(iBreak_m,2,iX)
                    IF ( ABS( RawExch ) >= HUGE( One ) * StepMuonChargeWeight(iX) ) THEN
                      E_Break_m = SIGN( HUGE( One ), RawExch )
                    ELSE
                      E_Break_m = SafeDivDP( RawExch, StepMuonChargeWeight(iX) )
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
                IF ( ( Dir_E > Zero .AND. BreakpointExchange > FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) ) &
                     .OR. ( Dir_E < Zero .AND. BreakpointExchange < FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) ) ) THEN
                  nBreakAll                         = nBreakAll + 1
                  FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) = BreakpointExchange
                END IF
              END DO
              IF ( ( Dir_E > Zero .AND. E_End > FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) ) &
                   .OR. ( Dir_E < Zero .AND. E_End < FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) ) ) THEN
                nBreakAll                         = nBreakAll + 1
                FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) = E_End
              END IF
              IF ( nBreakAll < 2 ) THEN
                FlavorInversionError(iX)       = 2
                FlavorBracketState(iX) = iFlavorBracket_Done
                CYCLE
              END IF

              FlavorBreakpointCountAll(iX) = nBreakAll
              FlavorBracketIdxLo(iX)    = 1
              FlavorBracketIdxHi(iX)    = 2
              nBreakFin          = nBreakAll
              IF ( nBreakAll == 2 .AND. ABS( FlavorExchangeBreakpoint(2,iMuonPoint) ) == HUGE( One ) ) THEN
                nBreakFin           = 1
                E_Last              = FlavorExchangeBreakpoint(1,iMuonPoint)
                RayStep             = MAX( One, ABS( E_Last ), ABS( Poly_C0 ) )
                FlavorBreakpointCountFinite(iX)  = nBreakFin
                FlavorExch_Last(iX)    = E_Last
                FlavorRayStep(iX)   = RayStep
                FlavorBracketState(iX) = iFlavorBracket_ExpandRay
              ELSE
                IF ( ABS( FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) ) == HUGE( One ) .AND. nBreakAll >= 3 ) &
                  nBreakFin = nBreakAll - 1
                FlavorBreakpointCountFinite(iX)  = nBreakFin
                FlavorBracketState(iX) = iFlavorBracket_SecondBreak
              END IF
              nProbeActive = nProbeActive + 1
              CYCLE
            ELSE IF ( ProbeMode == iFlavorBracket_ReEvalLo ) THEN
              FlavorLeptonMultLo_e(iX)  = LeptonMultiplierTry_e
              FlavorLeptonMultLo_mu(iX) = LeptonMultiplierTry_mu
              FlavorCurrent_Lo(iX)          = I_Flav_Try
              FlavorMuonSource_Lo(iX)       = S_Mu_Try
              FlavorBracketState(iX)       = iFlavorBracket_ReEvalHi
              nProbeActive              = nProbeActive + 1
              CYCLE
            ELSE IF ( ProbeMode == iFlavorBracket_ReEvalHi ) THEN
              FlavorLeptonMultHi_e(iX)  = LeptonMultiplierTry_e
              FlavorLeptonMultHi_mu(iX) = LeptonMultiplierTry_mu
              FlavorCurrent_Hi(iX)          = I_Flav_Try
              FlavorMuonSource_Hi(iX)       = S_Mu_Try
              FlavorBracketState(iX)       = iFlavorBracket_Done
              CYCLE
            END IF

            Dir_E = FlavorDir(iX)
            IF ( MuonDestr2 > Zero ) THEN
              Q_Try = Dir_E * ( E_Try - StepFlavorSourceWeight(iX) * dt * I_Flav_Try - StepMuonSourceWeight(iX) * ( S_Mu_Try - &
                U_FP(FamilyOffset + 2, iX) ) )
            ELSE
              Q_Try = Dir_E * ( E_Try - dt * I_Flav_Try )
            END IF
            IF ( .NOT. IsFiniteDP( Q_Try ) ) THEN
              FlavorInversionError(iX)       = 2
              FlavorBracketState(iX) = iFlavorBracket_Done
              CYCLE
            END IF

            nBreakAll = FlavorBreakpointCountAll(iX)
            nBreakFin = FlavorBreakpointCountFinite(iX)
            IF ( ProbeMode == iFlavorBracket_SecondBreak ) THEN
              Q_Hi = Q_Try
              IF ( Q_Hi >= Zero ) THEN
                FlavorFoundRoot(iX)       = .TRUE.
                E_Lo                      = FlavorExchangeBreakpoint(1,iMuonPoint)
                E_Hi                      = FlavorExchangeBreakpoint(2,iMuonPoint)
                FlavorExch_Lo(iX)            = E_Lo
                FlavorExch_Hi(iX)            = E_Hi
                FlavorLeptonMultHi_e(iX)  = LeptonMultiplierTry_e
                FlavorLeptonMultHi_mu(iX) = LeptonMultiplierTry_mu
                FlavorCurrent_Hi(iX)          = I_Flav_Try
                FlavorMuonSource_Hi(iX)       = S_Mu_Try
                CALL InvertFlavorChargePaths_Point &
                  ( iX, FamCnt1, FamCnt2, StepMuonChargeWeight(iX), E_Lo, FlavorProbeRight(iX), &
                    LeptonMultiplierLo_e, LeptonMultiplierLo_mu, Error )
                IF ( Error /= 0 ) THEN
                  FlavorInversionError(iX) = Error
                ELSE
                  FlavorLeptonMultLo_e(iX)  = LeptonMultiplierLo_e
                  FlavorLeptonMultLo_mu(iX) = LeptonMultiplierLo_mu
                END IF
                FlavorBracketState(iX) = iFlavorBracket_Done
              ELSE IF ( nBreakAll > 2 ) THEN
                IF ( nBreakFin > 2 ) THEN
                  FlavorBracketState(iX) = iFlavorBracket_FinalBreak
                ELSE IF ( nBreakFin < nBreakAll ) THEN
                  E_Last              = FlavorExchangeBreakpoint(nBreakFin,iMuonPoint)
                  FlavorExch_Last(iX)    = E_Last
                  FlavorRayStep(iX)   = MAX( One, ABS( E_Last ), -Q_Hi )
                  FlavorBracketIdxLo(iX)     = nBreakFin
                  FlavorBracketIdxHi(iX)     = nBreakAll
                  FlavorBracketState(iX) = iFlavorBracket_ExpandRay
                ELSE
                  FlavorBracketState(iX) = iFlavorBracket_Done
                END IF
              ELSE
                IF ( MuonDestr2 > Zero ) THEN
                  Q_Try_Scale = MAX( ABS( E_Try ), StepFlavorSourceWeight(iX) * dt * ABS( I_Flav_Try ), &
                                     StepMuonSourceWeight(iX) * MAX( ABS( S_Mu_Try ), ABS( U_FP(FamilyOffset + 2, iX) ) ) )
                ELSE
                  Q_Try_Scale = MAX( ABS( E_Try ), dt * ABS( I_Flav_Try ) )
                END IF
                IF ( -Q_Hi <= QuadraticBoundaryRoundoffFactor * EPSILON( One ) * Q_Try_Scale ) THEN
                  FlavorLeptonMult_e(iX)  = LeptonMultiplierTry_e
                  FlavorLeptonMult_mu(iX) = LeptonMultiplierTry_mu
                  FlavorFoundRoot(iX)     = .TRUE.
                  FlavorEarlyExact(iX)    = .TRUE.
                END IF
                FlavorBracketState(iX) = iFlavorBracket_Done
              END IF
            ELSE IF ( ProbeMode == iFlavorBracket_FinalBreak ) THEN
              IF ( Q_Try >= Zero ) THEN
                iE_Lo           = 2
                iE_Hi           = nBreakFin
                FlavorBracketIdxLo(iX) = iE_Lo
                FlavorBracketIdxHi(iX) = iE_Hi
                IF ( iE_Hi - iE_Lo > 1 ) THEN
                  FlavorBracketState(iX) = iFlavorBracket_Bisect
                ELSE
                  FlavorFoundRoot(iX) = .TRUE.
                  FlavorBracketState(iX) = iFlavorBracket_ReEvalLo
                END IF
              ELSE IF ( nBreakFin < nBreakAll ) THEN
                E_Last              = FlavorExchangeBreakpoint(nBreakFin,iMuonPoint)
                FlavorExch_Last(iX)    = E_Last
                FlavorRayStep(iX)   = MAX( One, ABS( E_Last ), -Q_Try )
                FlavorBracketIdxLo(iX)     = nBreakFin
                FlavorBracketIdxHi(iX)     = nBreakAll
                FlavorBracketState(iX) = iFlavorBracket_ExpandRay
              ELSE
                IF ( MuonDestr2 > Zero ) THEN
                  Q_Try_Scale = MAX( ABS( E_Try ), StepFlavorSourceWeight(iX) * dt * ABS( I_Flav_Try ), &
                                     StepMuonSourceWeight(iX) * MAX( ABS( S_Mu_Try ), ABS( U_FP(FamilyOffset + 2, iX) ) ) )
                ELSE
                  Q_Try_Scale = MAX( ABS( E_Try ), dt * ABS( I_Flav_Try ) )
                END IF
                IF ( -Q_Try <= QuadraticBoundaryRoundoffFactor * EPSILON( One ) * Q_Try_Scale ) THEN
                  FlavorLeptonMult_e(iX)  = LeptonMultiplierTry_e
                  FlavorLeptonMult_mu(iX) = LeptonMultiplierTry_mu
                  FlavorFoundRoot(iX)     = .TRUE.
                  FlavorEarlyExact(iX)    = .TRUE.
                END IF
                FlavorBracketState(iX) = iFlavorBracket_Done
              END IF
            ELSE IF ( ProbeMode == iFlavorBracket_Bisect ) THEN
              iE_Lo = FlavorBracketIdxLo(iX)
              iE_Hi = FlavorBracketIdxHi(iX)
              iMid  = ( iE_Lo + iE_Hi ) / 2
              IF ( Q_Try >= Zero ) THEN
                iE_Hi           = iMid
                FlavorBracketIdxHi(iX) = iE_Hi
              ELSE
                iE_Lo           = iMid
                FlavorBracketIdxLo(iX) = iE_Lo
              END IF
              IF ( iE_Hi - iE_Lo <= 1 ) THEN
                FlavorFoundRoot(iX) = .TRUE.
                FlavorBracketState(iX) = iFlavorBracket_ReEvalLo
              END IF
            ELSE
              IF ( Q_Try >= Zero ) THEN
                FlavorExchangeBreakpoint(nBreakAll,iMuonPoint) = E_Try
                FlavorFoundRoot(iX)               = .TRUE.
                FlavorBracketState(iX)               = iFlavorBracket_ReEvalLo
              ELSE
                RayStep = FlavorRayStep(iX)
                IF ( RayStep >= HUGE( One ) * 0.25_DP ) THEN
                  FlavorInversionError(iX)       = 2
                  FlavorBracketState(iX) = iFlavorBracket_Done
                  CYCLE
                END IF
                FlavorRayStep(iX) = Two * RayStep
              END IF
            END IF

            IF ( FlavorBracketState(iX) /= iFlavorBracket_Done ) nProbeActive = nProbeActive + 1
          END DO
        END DO

        ! --- Kernel 2c-5: Flat per-(iX, iES) affine segment dDnu_Segment (256-thread cce$noloop$form) ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iES, iS, iFlavGrp, iMuonPoint, Dnu_Raw_Lo, Dnu_Raw_Hi, LeptonMultiplier ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, nFlavSpecies, iPass, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iES, iS, iFlavGrp, iMuonPoint, Dnu_Raw_Lo, Dnu_Raw_Hi, LeptonMultiplier ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, nFlavSpecies, iPass, DnuMax, UseActiveCompact )
#endif
        DO iPointNode = 1, nPointNodes
          iAct = ( iPointNode - 1 ) / nES + 1
          iES  = iPointNode - ( iAct - 1 ) * nES
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepGroupActive(iX) /= 2 .OR. FlavorInversionError(iX) /= 0 &
               .OR. .NOT. FlavorFoundRoot(iX) .OR. FlavorEarlyExact(iX) ) CYCLE

          iMuonPoint = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
          iFlavGrp   = PassFlavorGroup(iPass,iX)
          iS         = ( iES - 1 ) / nE_G + 1
          IF ( iS <= nFlavSpecies .AND. SpeciesGroup(iS,iX) == iFlavGrp ) THEN
            IF ( iS <= 2 ) THEN
              Dnu_Raw_Lo       = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * FlavorLeptonMultLo_e(iX)
              Dnu_Raw_Hi       = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * FlavorLeptonMultHi_e(iX)
              LeptonMultiplier = FlavorLeptonMultHi_e(iX) - FlavorLeptonMultLo_e(iX)
            ELSE
              Dnu_Raw_Lo       = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * FlavorLeptonMultLo_mu(iX)
              Dnu_Raw_Hi       = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * FlavorLeptonMultHi_mu(iX)
              LeptonMultiplier = FlavorLeptonMultHi_mu(iX) - FlavorLeptonMultLo_mu(iX)
            END IF
            dDnu_Segment(iES,iMuonPoint) = Dnu_Hi(iES,iMuonPoint) - Dnu_Lo(iES,iMuonPoint)
            IF ( Dnu_Raw_Lo >= Zero .AND. Dnu_Raw_Lo <= DnuMax &
                 .AND. Dnu_Raw_Hi >= Zero .AND. Dnu_Raw_Hi <= DnuMax ) THEN
              dDnu_Segment(iES,iMuonPoint) = LeptonNodeDirection(iES,iX) * LeptonMultiplier
            END IF
          ELSE
            dDnu_Segment(iES,iMuonPoint) = Zero
          END IF
        END DO

        ! --- Kernel 2c-6: Flat per-(iX, iRow) 64-row linear/quadratic flavor contraction ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
        !$OMP          iES_1, iES_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
        !$OMP          dDnu_1, dDnu_2, Gain, Loss, LocalLin, LocalQuad, iE1 ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
        !$ACC          iES_1, iES_2, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
        !$ACC          dDnu_1, dDnu_2, Gain, Loss, LocalLin, LocalQuad, iE1 ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#endif
        DO iPointRow = 1, nPointRows
          iAct = ( iPointRow - 1 ) / nRowsFlav + 1
          iRow = iPointRow - ( iAct - 1 ) * nRowsFlav
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepGroupActive(iX) /= 2 .OR. FlavorInversionError(iX) /= 0 &
               .OR. .NOT. FlavorFoundRoot(iX) .OR. FlavorEarlyExact(iX) ) CYCLE
          IF ( .NOT. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) CYCLE

          iMuonPoint         = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
          iFlavGrp           = PassFlavorGroup(iPass,iX)
          Dnu_Trial(iRow,iX)  = Zero
          dDnu_Trial(iRow,iX) = Zero
          IF ( iRow <= 2 * nE_G ) THEN
            IF ( .NOT. HasAnyFlavScat(iX) ) CYCLE
            iChiral = ( iRow - 1 ) / nE_G + 1
            iE2     = iRow - ( iChiral - 1 ) * nE_G
            iS1     = iChiral
            IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
            iOff1         = ( iS1 - 1 ) * nE_G
            iS2           = iChiral + 2
            iES_2         = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2         = Dnu_Lo(iES_2,iMuonPoint)
            OneMinusDnu_2 = One - Dnu_2
            dDnu_2        = dDnu_Segment(iES_2,iMuonPoint)
            LocalLin      = Zero
            LocalQuad     = Zero
            DO iE1 = 1, nE_G
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu_Lo(iES_1,iMuonPoint)
              OneMinusDnu_1 = One - Dnu_1
              dDnu_1        = dDnu_Segment(iES_1,iMuonPoint)
              Gain          = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
              Loss          = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
              LocalLin      = LocalLin  + ( -Gain * Dnu_2 * dDnu_1 - Loss * OneMinusDnu_2 * dDnu_1 ) &
                                        + (  Gain * OneMinusDnu_1 * dDnu_2 + Loss * Dnu_1 * dDnu_2 )
              LocalQuad     = LocalQuad + ( Loss - Gain ) * dDnu_1 * dDnu_2
            END DO
            Dnu_Trial(iRow,iX)  = LocalLin
            dDnu_Trial(iRow,iX) = LocalQuad
          ELSE
            IF ( .NOT. Enabled(iProc_IMD,iX) ) CYCLE
            iRowLoc = iRow - 2 * nE_G
            iChiral = ( iRowLoc - 1 ) / nE_G + 1
            iE2     = iRowLoc - ( iChiral - 1 ) * nE_G
            iS1     = iChiral
            IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
            iOff1         = ( iS1 - 1 ) * nE_G
            iS2           = 5 - iChiral
            iES_2         = ( iS2 - 1 ) * nE_G + iE2
            Dnu_2         = Dnu_Lo(iES_2,iMuonPoint)
            OneMinusDnu_2 = One - Dnu_2
            dDnu_2        = dDnu_Segment(iES_2,iMuonPoint)
            LocalLin      = Zero
            LocalQuad     = Zero
            DO iE1 = 1, nE_G
              iES_1         = iOff1 + iE1
              Dnu_1         = Dnu_Lo(iES_1,iMuonPoint)
              OneMinusDnu_1 = One - Dnu_1
              dDnu_1        = dDnu_Segment(iES_1,iMuonPoint)
              Gain          = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
              Loss          = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
              LocalLin      = LocalLin  + ( -Gain * OneMinusDnu_2 * dDnu_1 - Loss * Dnu_2 * dDnu_1 ) &
                                        + ( -Gain * OneMinusDnu_1 * dDnu_2 - Loss * Dnu_1 * dDnu_2 )
              LocalQuad     = LocalQuad + ( Gain - Loss ) * dDnu_1 * dDnu_2
            END DO
            Dnu_Trial(iRow,iX)  = LocalLin
            dDnu_Trial(iRow,iX) = LocalQuad
          END IF
        END DO

        ! --- Kernel 2c-7: Per-point quadratic root solve & final flavor multiplier write ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, iFlavGrp, FamCnt1, FamCnt2, MuonDestr2, Error, LeptonMultiplier_e, LeptonMultiplier_mu, &
        !$OMP          dI_Flav_Lin, dI_Flav_Quad, iChiral, ChargeSign, LocalLin, LocalQuad, iE2, iRow, &
        !$OMP          E_Lo, E_Hi, Dir_E, I_Flav_Lo, I_Flav_Hi, S_Mu_Lo, S_Mu_Hi, dE_Seg, &
        !$OMP          ConsSlope2, SrcSlope2, iLocal, iES, Dnu_Raw_Lo, Dnu_Raw_Hi, Dnu_Raw_Mid, DenomSlope, &
        !$OMP          ConsFrac, Poly_C0, Poly_C1, Poly_C2, Q_Hi, RootFrac, BoundaryPolyVal, BoundaryPolyScale, &
        !$OMP          UncancScale, BoundaryRoundoffTol, E_SegMin, E_SegMax, E_Root ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, dt, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iFlavGrp, FamCnt1, FamCnt2, MuonDestr2, Error, LeptonMultiplier_e, LeptonMultiplier_mu, &
        !$ACC          dI_Flav_Lin, dI_Flav_Quad, iChiral, ChargeSign, LocalLin, LocalQuad, iE2, iRow, &
        !$ACC          E_Lo, E_Hi, Dir_E, I_Flav_Lo, I_Flav_Hi, S_Mu_Lo, S_Mu_Hi, dE_Seg, &
        !$ACC          ConsSlope2, SrcSlope2, iLocal, iES, Dnu_Raw_Lo, Dnu_Raw_Hi, Dnu_Raw_Mid, DenomSlope, &
        !$ACC          ConsFrac, Poly_C0, Poly_C1, Poly_C2, Q_Hi, RootFrac, BoundaryPolyVal, BoundaryPolyScale, &
        !$ACC          UncancScale, BoundaryRoundoffTol, E_SegMin, E_SegMax, E_Root ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, dt, DnuMax, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepGroupActive(iX) /= 2 ) CYCLE

          iFlavGrp            = PassFlavorGroup(iPass,iX)
          FamCnt1             = StepGroupFamilyCount(1,iX)
          FamCnt2             = StepGroupFamilyCount(2,iX)
          MuonDestr2          = StepMuonDestruction2(iX)
          Error               = FlavorInversionError(iX)
          LeptonMultiplier_e  = FlavorLeptonMult_e(iX)
          LeptonMultiplier_mu = FlavorLeptonMult_mu(iX)
          IF ( Error == 0 .AND. .NOT. FlavorFoundRoot(iX) ) Error = 2

          IF ( Error == 0 .AND. .NOT. FlavorEarlyExact(iX) ) THEN
            dI_Flav_Lin  = Zero
            dI_Flav_Quad = Zero
            IF ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) THEN
              IF ( HasAnyFlavScat(iX) ) THEN
                DO iChiral = 1, 2
                  IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  LocalLin   = Zero
                  LocalQuad  = Zero
                  DO iE2 = 1, nE_G
                    iRow      = ( iChiral - 1 ) * nE_G + iE2
                    LocalLin  = LocalLin  + Dnu_Trial(iRow,iX)
                    LocalQuad = LocalQuad + dDnu_Trial(iRow,iX)
                  END DO
                  dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                  dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
                END DO
              END IF
              IF ( Enabled(iProc_IMD,iX) ) THEN
                DO iChiral = 1, 2
                  IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
                  ChargeSign = REAL( 3 - 2 * iChiral, DP )
                  LocalLin   = Zero
                  LocalQuad  = Zero
                  DO iE2 = 1, nE_G
                    iRow      = 2 * nE_G + ( iChiral - 1 ) * nE_G + iE2
                    LocalLin  = LocalLin  + Dnu_Trial(iRow,iX)
                    LocalQuad = LocalQuad + dDnu_Trial(iRow,iX)
                  END DO
                  dI_Flav_Lin  = dI_Flav_Lin  + ChargeSign * LocalLin
                  dI_Flav_Quad = dI_Flav_Quad + ChargeSign * LocalQuad
                END DO
              END IF
            END IF

            E_Lo      = FlavorExch_Lo(iX)
            E_Hi      = FlavorExch_Hi(iX)
            Dir_E     = FlavorDir(iX)
            I_Flav_Lo = FlavorCurrent_Lo(iX)
            I_Flav_Hi = FlavorCurrent_Hi(iX)
            S_Mu_Lo   = FlavorMuonSource_Lo(iX)
            S_Mu_Hi   = FlavorMuonSource_Hi(iX)
            dE_Seg    = E_Hi - E_Lo
            IF ( MuonDestr2 > Zero ) THEN
              ConsSlope2 = Zero
              SrcSlope2  = Zero
              DO iLocal = 1, FamCnt2
                iES         = FamilyNodeIndex(iLocal,2,iX)
                Dnu_Raw_Lo  = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * FlavorLeptonMultLo_mu(iX)
                Dnu_Raw_Hi  = Dnu_Map(iES,iX) + LeptonNodeDirection(iES,iX) * FlavorLeptonMultHi_mu(iX)
                Dnu_Raw_Mid = Half * ( Dnu_Raw_Lo + Dnu_Raw_Hi )
                IF ( Dnu_Raw_Mid > Zero ) THEN
                  ConsSlope2 = ConsSlope2 + LeptonNodeChargeWeight(iES,iX)
                  IF ( Dnu_Raw_Mid < DnuMax ) THEN
                    SrcSlope2 = SrcSlope2 + dt * Chi(iES,iX) * ( LeptonNodeChargeWeight(iES,iX) / dN_dDnu(iES,iX) )
                  END IF
                END IF
              END DO
              DenomSlope = ConsSlope2 + StepMuonChargeWeight(iX) * SrcSlope2
              IF ( DenomSlope > Zero ) THEN
                ConsFrac = ConsSlope2 / DenomSlope
              ELSE
                ConsFrac = One
              END IF
              Poly_C0     = Dir_E * ( E_Lo - StepFlavorSourceWeight(iX) * dt * I_Flav_Lo - &
                StepMuonSourceWeight(iX) * ( S_Mu_Lo - U_FP(FamilyOffset + 2, iX) ) )
              Poly_C1     = Dir_E * ( ( StepFlavorSourceWeight(iX) + &
                StepMuonSourceWeight(iX) * ConsFrac ) * dE_Seg - StepFlavorSourceWeight(iX) * dt * dI_Flav_Lin )
              Poly_C2     = -Dir_E * StepFlavorSourceWeight(iX) * dt * dI_Flav_Quad
              Q_Hi        = Dir_E * ( E_Hi - StepFlavorSourceWeight(iX) * dt * I_Flav_Hi - &
                StepMuonSourceWeight(iX) * ( S_Mu_Hi - U_FP(FamilyOffset + 2, iX) ) )
              UncancScale = MAX( ABS( E_Lo ), ABS( E_Hi ), &
                                 StepFlavorSourceWeight(iX) * dt * MAX( ABS( I_Flav_Lo ), ABS( I_Flav_Hi ) ), &
                                 StepMuonSourceWeight(iX) * MAX( ABS( S_Mu_Lo ), ABS( S_Mu_Hi ), &
                                                                 ABS( U_FP(FamilyOffset + 2, iX) ) ) )
            ELSE
              Poly_C0     = Dir_E * ( E_Lo - dt * I_Flav_Lo )
              Poly_C1     = Dir_E * ( dE_Seg - dt * dI_Flav_Lin )
              Poly_C2     = -Dir_E * dt * dI_Flav_Quad
              Q_Hi        = Dir_E * ( E_Hi - dt * I_Flav_Hi )
              UncancScale = MAX( ABS( E_Lo ), ABS( E_Hi ), dt * MAX( ABS( I_Flav_Lo ), ABS( I_Flav_Hi ) ) )
            END IF

            IF ( .NOT. ( IsFiniteDP( Poly_C0 ) .AND. IsFiniteDP( Poly_C1 ) &
                         .AND. IsFiniteDP( Poly_C2 ) .AND. IsFiniteDP( Q_Hi ) &
                         .AND. IsFiniteDP( UncancScale ) ) ) THEN
              Error = 2
            ELSE
              BoundaryPolyScale   = MAX( ABS( Poly_C0 ), ABS( Poly_C1 ), ABS( Poly_C2 ), UncancScale )
              BoundaryRoundoffTol = QuadraticBoundaryRoundoffFactor * EPSILON( One ) * BoundaryPolyScale
              IF ( Poly_C0 > Zero .AND. Poly_C0 <= BoundaryRoundoffTol ) Poly_C0 = Zero
              IF ( Q_Hi    < Zero .AND. -Q_Hi   <= BoundaryRoundoffTol ) Q_Hi    = Zero
              IF ( Poly_C0 > Zero .OR. Poly_C1 <= Zero .OR. Q_Hi < Zero ) THEN
                Error = 2
              ELSE
                IF ( Poly_C0 == Zero ) THEN
                  RootFrac = Zero
                ELSE IF ( Q_Hi == Zero ) THEN
                  RootFrac = One
                ELSE
                  CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
                  IF ( Error /= 0 ) THEN
                    BoundaryPolyVal = ( Poly_C0 + Poly_C1 ) + Poly_C2
                    IF ( BoundaryPolyVal <= BoundaryRoundoffTol &
                         .AND. ABS( BoundaryPolyVal - Q_Hi ) <= BoundaryRoundoffTol ) THEN
                      RootFrac = One
                      Error    = 0
                    END IF
                  END IF
                END IF
                IF ( Error == 0 ) THEN
                  IF ( RootFrac == Zero ) THEN
                    E_Root = E_Lo
                  ELSE IF ( RootFrac == One ) THEN
                    E_Root = E_Hi
                  ELSE
                    E_SegMin = MIN( E_Lo, E_Hi )
                    E_SegMax = MAX( E_Lo, E_Hi )
                    E_Root   = MIN( E_SegMax, MAX( E_SegMin, E_Lo + RootFrac * dE_Seg ) )
                  END IF
                  CALL InvertFlavorChargePaths_Point &
                    ( iX, FamCnt1, FamCnt2, StepMuonChargeWeight(iX), E_Root, .TRUE., LeptonMultiplier_e, LeptonMultiplier_mu, &
                      Error )
                END IF
              END IF
            END IF
          END IF

          IF ( Error /= 0 ) THEN
            WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
            StatusCode(iX)         = Error
            StageCode(iX)          = iStage_BalancedStage
            ReasonCode(iX)         = iReason_FlavorInvert
            PointStatus(iX)        = -1
            StepPhaseActive(iX)    = 0
            StepGroupActive(iX)    = 0
            StepFamilyActive(:,iX) = 0
            CYCLE
          END IF
          FamilyLeptonMultiplier(1,iX) = LeptonMultiplier_e
          FamilyLeptonMultiplier(2,iX) = LeptonMultiplier_mu
        END DO
      END IF

      ! --- Kernel 2d-1: Flat per-point non-flavor & tau path inversion (0 barriers, 0 LDS) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, Error, iFamily, nFamNodes, nBreakpoints, &
      !$OMP          LeptonMultiplier, InvSlope, Piece ) &
      !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, Error, iFamily, nFamNodes, nBreakpoints, &
      !$ACC          LeptonMultiplier, InvSlope, Piece ) &
      !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#endif
      DO iAct = 1, nLoopPoints
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepGroupActive(iX) == 0 ) CYCLE
        Error = 0
        DO iFamily = 1, nTotalFamilies
          IF ( StepFamilyActive(iFamily,iX) /= 1 ) CYCLE
          nFamNodes = StepGroupFamilyCount(iFamily,iX)
          IF ( nFamNodes == 0 ) CYCLE
          nBreakpoints = 2 * nFamNodes + 1
          CALL InvertLeptonChargePath_Point &
            ( iX, iFamily, nBreakpoints, Zero, .TRUE., LeptonMultiplier, InvSlope, Piece, Error )
          IF ( Error /= 0 ) EXIT
          FamilyLeptonMultiplier(iFamily,iX) = LeptonMultiplier
        END DO
        IF ( Error /= 0 ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)         = Error
          StageCode(iX)          = iStage_BalancedStage
          ReasonCode(iX)         = iReason_LeptonInvert
          PointStatus(iX)        = -1
          StepPhaseActive(iX)    = 0
          StepGroupActive(iX)    = 0
          StepFamilyActive(:,iX) = 0
        END IF
      END DO

      ! --- Kernel 2d-2: Flat per-(iX, iES) dDnu_Corr, Dnu_Cap, Sterbenz & EmAb EquilibriumCoeffSum ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iAct, iX, iES, iS, iFamily, iGrp, iMuonPoint, GroupTarget, &
      !$OMP          LeptonMultiplier, Dnu_New, Weight ) &
      !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, iPass, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iAct, iX, iES, iS, iFamily, iGrp, iMuonPoint, GroupTarget, &
      !$ACC          LeptonMultiplier, Dnu_New, Weight ) &
      !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, nE_G, iPass, DnuMax, UseActiveCompact )
#endif
      DO iPointNode = 1, nPointNodes
        iAct = ( iPointNode - 1 ) / nES + 1
        iES  = iPointNode - ( iAct - 1 ) * nES
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepGroupActive(iX) == 0 ) CYCLE
        iS          = ( iES - 1 ) / nE_G + 1
        iFamily     = ( iS + 1 ) / 2
        iGrp        = PassFamilyGroup(iFamily, iPass, iX)
        iMuonPoint  = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        GroupTarget = Enabled(iProc_IMD,iX) .AND. ( Workspace_nSpecies >= 4 )
        IF ( GroupTarget ) THEN
          EquilibriumCoeffSum(1,iES,iMuonPoint) = Zero
          EquilibriumCoeffSum(2,iES,iMuonPoint) = Zero
          EquilibriumCoeffSum(3,iES,iMuonPoint) = Zero
          EquilibriumCoeffCorr(1,iES,iMuonPoint)   = Zero
          EquilibriumCoeffCorr(2,iES,iMuonPoint)   = Zero
          EquilibriumCoeffCorr(3,iES,iMuonPoint)   = Zero
        END IF
        IF ( StepFamilyActive(iFamily,iX) /= 0 .AND. iGrp > 0 .AND. SpeciesGroup(iS,iX) == iGrp ) THEN
          LeptonMultiplier  = FamilyLeptonMultiplier(iFamily,iX)
          dDnu_Corr(iES,iX) = LeptonNodeDirection(iES,iX) * LeptonMultiplier
          Dnu_New           = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
          IF ( Dnu_New < Zero ) THEN
            dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
            Dnu_New           = Zero
          END IF
          Dnu_Cap(iES,iX)     = MIN( DnuMax, Dnu_New )
          dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
          IF ( Dnu_New >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
          IF ( Dnu_New == Zero )   dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
          InSterbenz(iES,iX)  = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
          IF ( GroupTarget .AND. .NOT. InSterbenz(iES,iX) ) THEN
            Weight = ChargeSign_ES(iES) * W2_Node(iES,iX)
            EquilibriumCoeffSum(iFamily,iES,iMuonPoint) = Weight * Chi(iES,iX)
          END IF
        END IF
      END DO

      ! --- Kernel 2d-3: Flat per-(iX, iRow) Pass-2 FlavScat & IMD row sums (0 barriers, 0 LDS) ---
      IF ( nNeedFlavor > 0 ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, GroupTarget, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
        !$OMP          iES_1, iES_2, ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
        !$OMP          Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, &
        !$OMP          FactorProd, Gain, Loss, Val, ProdCoeff, AbsCurr, RowSum, RowCorr, iE1 ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iRow, iFlavGrp, iMuonPoint, GroupTarget, iRowLoc, iChiral, iE2, iS1, iS2, iOff1, &
        !$ACC          iES_1, iES_2, ChargeSign, Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, &
        !$ACC          Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_A, dDnu_Eq_B, InSterbenz_2, UseSterbenz, &
        !$ACC          FactorProd, Gain, Loss, Val, ProdCoeff, AbsCurr, RowSum, RowCorr, iE1 ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointRows, nRowsFlav, nE_G, iPass, UseActiveCompact )
#endif
        DO iPointRow = 1, nPointRows
          iAct = ( iPointRow - 1 ) / nRowsFlav + 1
          iRow = iPointRow - ( iAct - 1 ) * nRowsFlav
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepGroupActive(iX) /= 2 ) CYCLE
          IF ( .NOT. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) CYCLE
          iFlavGrp           = PassFlavorGroup(iPass,iX)
          iMuonPoint         = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
          GroupTarget        = Enabled(iProc_IMD,iX) .AND. ( Workspace_nSpecies >= 4 )
          Dnu_Trial(iRow,iX)  = Zero
          dDnu_Trial(iRow,iX) = Zero
          IF ( iRow <= 2 * nE_G ) THEN
            IF ( .NOT. HasAnyFlavScat(iX) ) CYCLE
            iChiral = ( iRow - 1 ) / nE_G + 1
            iE2     = iRow - ( iChiral - 1 ) * nE_G
            iS1     = iChiral
            IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
            iOff1           = ( iS1 - 1 ) * nE_G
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
            Dnu_Trial(iRow,iX)  = RowSum
            dDnu_Trial(iRow,iX) = RowCorr
          ELSE
            IF ( .NOT. Enabled(iProc_IMD,iX) ) CYCLE
            iRowLoc = iRow - 2 * nE_G
            iChiral = ( iRowLoc - 1 ) / nE_G + 1
            iE2     = iRowLoc - ( iChiral - 1 ) * nE_G
            iS1     = iChiral
            IF ( SpeciesGroup(iS1,iX) /= iFlavGrp ) CYCLE
            iOff1           = ( iS1 - 1 ) * nE_G
            ChargeSign      = REAL( 3 - 2 * iChiral, DP )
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
            IF ( PreserveIMDProduction(iX) .AND. .NOT. InSterbenz_2 ) THEN
              DO iE1 = 1, nE_G
                iES_1         = iOff1 + iE1
                Dnu_1         = Dnu_Cap(iES_1,iX)
                OneMinusDnu_1 = One - Dnu_1
                RowSum        = RowSum + ( ( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * OneMinusDnu_1 ) * OneMinusDnu_2 &
                                         + ( -FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) * Dnu_1 ) * Dnu_2 )
              END DO
            ELSE IF ( PreserveIMDProduction(iX) ) THEN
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
                    EquilibriumCoeffSum(1,iES_2,iMuonPoint), EquilibriumCoeffCorr(1,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, &
                    EquilibriumCoeffSum(2,iES_2,iMuonPoint), EquilibriumCoeffCorr(2,iES_2,iMuonPoint) )
                  CALL AccumulateFamilySource( AbsCurr, RowSum, RowCorr )
                ELSE
                  CALL AccumulateFamilySource( Val, RowSum, RowCorr )
                END IF
              END DO
            END IF
            Dnu_Trial(iRow,iX)  = RowSum
            dDnu_Trial(iRow,iX) = RowCorr
          END IF
        END DO
      END IF

      ! --- Kernel 2d-4: Flat per-point Pass-2 exact-order fold into StepFamilyChargeChange (0 barriers) ---
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, iMuonPoint, GroupTarget, iGrp, iFlavGrp, iS, iFamily, iE1, iES, iChiral, iE2, iRow, &
      !$OMP          FamilySrc1, FamilySrc2, FamilySrc3, FamilySrcCorr1, FamilySrcCorr2, FamilySrcCorr3, Weight, Val, &
      !$OMP   ChargeSign, &
      !$OMP          dS_e, dS_m, MuonSrcDiff, MuonCorr, dYm_Map ) &
      !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, nSpecies, nES, dt, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iMuonPoint, GroupTarget, iGrp, iFlavGrp, iS, iFamily, iE1, iES, iChiral, iE2, iRow, &
      !$ACC          FamilySrc1, FamilySrc2, FamilySrc3, FamilySrcCorr1, FamilySrcCorr2, FamilySrcCorr3, Weight, Val, &
      !$ACC   ChargeSign, &
      !$ACC          dS_e, dS_m, MuonSrcDiff, MuonCorr, dYm_Map ) &
      !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, iPass, nE_G, nSpecies, nES, dt, UseActiveCompact )
#endif
      DO iAct = 1, nLoopPoints
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepGroupActive(iX) == 0 ) CYCLE
        iMuonPoint  = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        iFlavGrp    = PassFlavorGroup(iPass,iX)
        GroupTarget = Enabled(iProc_IMD,iX) .AND. ( Workspace_nSpecies >= 4 )
        FamilySrc1       = Zero
        FamilySrc2       = Zero
        FamilySrc3       = Zero
        FamilySrcCorr1      = Zero
        FamilySrcCorr2      = Zero
        FamilySrcCorr3      = Zero
        IF ( GroupTarget ) THEN
          DO iS = 1, nSpecies
            iFamily = ( iS + 1 ) / 2
            IF ( StepFamilyActive(iFamily,iX) == 0 ) CYCLE
            iGrp = PassFamilyGroup(iFamily, iPass, iX)
            IF ( iGrp == 0 .OR. SpeciesGroup(iS,iX) /= iGrp ) CYCLE
            DO iE1 = 1, nE_G
              iES    = ( iS - 1 ) * nE_G + iE1
              Weight = ChargeSign_ES(iES) * W2_Node(iES,iX)
              IF ( InSterbenz(iES,iX) ) THEN
                Val = ( -Weight * Chi(iES,iX) ) * dDnu_Eq_Cap(iES,iX)
              ELSE
                Val = ( -Weight * Chi(iES,iX) ) * Dnu_Cap(iES,iX)
              END IF
              IF ( iFamily == 1 ) THEN
                CALL AccumulateFamilySource( Val, FamilySrc1, FamilySrcCorr1 )
              ELSE IF ( iFamily == 2 ) THEN
                CALL AccumulateFamilySource( Val, FamilySrc2, FamilySrcCorr2 )
              ELSE
                CALL AccumulateFamilySource( Val, FamilySrc3, FamilySrcCorr3 )
              END IF
            END DO
          END DO
        ELSE
          DO iS = 1, nSpecies
            iFamily = ( iS + 1 ) / 2
            IF ( StepFamilyActive(iFamily,iX) == 0 ) CYCLE
            iGrp = PassFamilyGroup(iFamily, iPass, iX)
            IF ( iGrp == 0 .OR. SpeciesGroup(iS,iX) /= iGrp ) CYCLE
            DO iE1 = 1, nE_G
              iES = ( iS - 1 ) * nE_G + iE1
              Val = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX)
              IF ( iFamily == 1 ) THEN
                FamilySrc1 = FamilySrc1 + Val
              ELSE IF ( iFamily == 2 ) THEN
                FamilySrc2 = FamilySrc2 + Val
              ELSE
                FamilySrc3 = FamilySrc3 + Val
              END IF
            END DO
          END DO
        END IF

        IF ( StepGroupActive(iX) == 2 .AND. ( HasAnyFlavScat(iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
          IF ( HasAnyFlavScat(iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                iRow = ( iChiral - 1 ) * nE_G + iE2
                dS_e = ChargeSign * Dnu_Trial(iRow,iX)
                IF ( GroupTarget ) THEN
                  CALL AccumulateFamilySource(  dS_e, FamilySrc1, FamilySrcCorr1 )
                  CALL AccumulateFamilySource( -dS_e, FamilySrc2, FamilySrcCorr2 )
                  IF ( dDnu_Trial(iRow,iX) /= Zero ) THEN
                    dS_m = ChargeSign * dDnu_Trial(iRow,iX)
                    CALL AccumulateFamilySource(  dS_m, FamilySrc1, FamilySrcCorr1 )
                    CALL AccumulateFamilySource( -dS_m, FamilySrc2, FamilySrcCorr2 )
                  END IF
                ELSE
                  FamilySrc1 = FamilySrc1 + dS_e
                  FamilySrc2 = FamilySrc2 - dS_e
                END IF
              END DO
            END DO
          END IF
          IF ( Enabled(iProc_IMD,iX) ) THEN
            DO iChiral = 1, 2
              IF ( SpeciesGroup(iChiral,iX) /= iFlavGrp ) CYCLE
              ChargeSign = REAL( 3 - 2 * iChiral, DP )
              DO iE2 = 1, nE_G
                iRow = 2 * nE_G + ( iChiral - 1 ) * nE_G + iE2
                dS_e = ChargeSign * Dnu_Trial(iRow,iX)
                CALL AccumulateFamilySource(  dS_e, FamilySrc1, FamilySrcCorr1 )
                CALL AccumulateFamilySource( -dS_e, FamilySrc2, FamilySrcCorr2 )
                IF ( dDnu_Trial(iRow,iX) /= Zero ) THEN
                  dS_m = ChargeSign * dDnu_Trial(iRow,iX)
                  CALL AccumulateFamilySource(  dS_m, FamilySrc1, FamilySrcCorr1 )
                  CALL AccumulateFamilySource( -dS_m, FamilySrc2, FamilySrcCorr2 )
                END IF
              END DO
            END DO
          END IF
        END IF

        IF ( GroupTarget ) THEN
          DO iES = 1, nES
            CALL AccumulateFamilySource &
              ( Dnu_0_Node(iES,iX) * ( EquilibriumCoeffSum(1,iES,iMuonPoint) + EquilibriumCoeffCorr(1,iES,iMuonPoint) ), &
                FamilySrc1, FamilySrcCorr1 )
            CALL AccumulateFamilySource &
              ( Dnu_0_Node(iES,iX) * ( EquilibriumCoeffSum(2,iES,iMuonPoint) + EquilibriumCoeffCorr(2,iES,iMuonPoint) ), &
                FamilySrc2, FamilySrcCorr2 )
            CALL AccumulateFamilySource &
              ( Dnu_0_Node(iES,iX) * ( EquilibriumCoeffSum(3,iES,iMuonPoint) + EquilibriumCoeffCorr(3,iES,iMuonPoint) ), &
                FamilySrc3, FamilySrcCorr3 )
          END DO
          FamilySrc1 = FamilySrc1 + FamilySrcCorr1
          FamilySrc2 = FamilySrc2 + FamilySrcCorr2
          FamilySrc3 = FamilySrc3 + FamilySrcCorr3
        END IF

        IF ( ( StepMuonDestruction1(iX) > Zero .OR. StepMuonDestruction2(iX) > Zero ) &
             .AND. StepFamilyActive(2,iX) /= 0 ) THEN
          MuonSrcDiff      = dt * FamilySrc2 - U_FP(FamilyOffset + 2, iX)
          MuonCorr         = StepScaledFlavorWeight(iX) * MuonSrcDiff
          dYm_Map          = U_FP(FamilyOffset + 2, iX) + MuonCorr
          StepFamilyChargeChange(1,iX) = StepFamilyChargeChange(1,iX) + dt * FamilySrc1 + StepMuonSourceWeight(iX) * MuonSrcDiff
          StepFamilyChargeChange(2,iX) = StepFamilyChargeChange(2,iX) + dYm_Map
          StepFamilyChargeChange(3,iX) = StepFamilyChargeChange(3,iX) + dt * FamilySrc3
        ELSE
          StepFamilyChargeChange(1,iX) = StepFamilyChargeChange(1,iX) + dt * FamilySrc1
          StepFamilyChargeChange(2,iX) = StepFamilyChargeChange(2,iX) + dt * FamilySrc2
          StepFamilyChargeChange(3,iX) = StepFamilyChargeChange(3,iX) + dt * FamilySrc3
        END IF
      END DO
    END DO

    ! --- Kernel 2e (optional): Reaction-free EmAb species (SpeciesGroup == 0) ---
    IF ( nNeedSingleEmAb > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, iS, iFamily, iES, SingleDeparture, SingleSrc, SingleDef, &
      !$OMP          GroupResNorm, DnuFraction, TargetChargeParam, Dnu_New, Error ) &
      !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, dt, DnuMax, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iS, iFamily, iES, SingleDeparture, SingleSrc, SingleDef, &
      !$ACC          GroupResNorm, DnuFraction, TargetChargeParam, Dnu_New, Error ) &
      !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, dt, DnuMax, UseActiveCompact )
#endif
      DO iAct = 1, nLoopPoints
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( StepPhaseActive(iX) /= 1 ) CYCLE
        Error = 0
        DO iS = 1, nSpecies
          IF ( SpeciesGroup(iS,iX) /= 0 ) CYCLE
          iFamily = ( iS + 1 ) / 2
          IF ( iFamily == 2 .AND. ( StepMuonDestruction1(iX) > Zero .OR. StepMuonDestruction2(iX) > Zero ) ) THEN
            Error = 2
            EXIT
          END IF
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            Dnu_Cap(iES,iX) = MIN( DnuMax, Dnu_Map(iES,iX) )
            SingleDeparture = dDnu_Eq_Map(iES,iX)
            IF ( Dnu_Map(iES,iX) >= DnuMax ) SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_Map(iES,iX) == Zero )   SingleDeparture = -Dnu_0_Node(iES,iX)
            SingleSrc = -ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            SingleDef = ChargeSign_ES(iES) * W2_Node(iES,iX) * dNF_Map(1,iES,iX) - dt * SingleSrc
            IF ( SingleDef == Zero ) THEN
              StepFamilyChargeChange(iFamily,iX) = StepFamilyChargeChange(iFamily,iX) + dt * SingleSrc
              CYCLE
            END IF
            GroupResNorm       = MAX( W2_Node(iES,iX) * ABS( RadResidual(1,iES,iX) ), ABS( SingleDef ) )
            DnuFraction        = MERGE( One, Zero, Dnu_Cap(iES,iX) > Zero )
            LeptonNodeChargeWeight(iES,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) &
              * Dnu(iES,iX) * ( One - Dnu(iES,iX) ) + GroupResNorm * DnuFraction
            LeptonNodeDirection(iES,iX)    = ChargeSign_ES(iES) &
              * ( LeptonNodeChargeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)

            CALL SolveSingleNodeLeptonBalance_Point( iX, iES, dt, DnuMax, TargetChargeParam, Error )
            IF ( Error /= 0 ) EXIT

            dDnu_Corr(iES,iX) = LeptonNodeDirection(iES,iX) * TargetChargeParam
            Dnu_New           = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New < Zero ) THEN
              dDnu_Corr(iES,iX) = -Dnu_Map(iES,iX)
              Dnu_New           = Zero
            END IF
            SingleDeparture = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
            IF ( Dnu_New >= DnuMax ) SingleDeparture = DnuMax - Dnu_0_Node(iES,iX)
            IF ( Dnu_New == Zero )   SingleDeparture = -Dnu_0_Node(iES,iX)
            SingleSrc = -dt * ChargeSign_ES(iES) * W2_Node(iES,iX) * Chi(iES,iX) * SingleDeparture
            StepFamilyChargeChange(iFamily,iX) = StepFamilyChargeChange(iFamily,iX) + SingleSrc
          END DO
          IF ( Error /= 0 ) EXIT
        END DO
        IF ( Error /= 0 ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)      = Error
          StageCode(iX)       = iStage_BalancedStage
          ReasonCode(iX)      = iReason_LeptonInvert
          PointStatus(iX)     = -1
          StepPhaseActive(iX) = 0
        END IF
      END DO
    END IF

    ! --- Kernel 2f-1: Parallel per-(iX,iES) radiation moment & G_FP/F_FP/dU_Try assembly ---
    ! Also checks the radiation light-cone condition NF_In + dNF_Map on every node
    ! (recording any violation in StepRadiationChanged(iX)) so Phase 1 never defers
    ! a raw-map proposal that violates N >= |F|.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iAct, iX, iES, iFP0, iAdjust, CorrLoc, F1_Loc, F2_Loc, F3_Loc, F4_Loc, &
    !$OMP          NF_Base1, NF_Base2, NF_Base3, NF_Base4, FluxNorm, NF_Scale, NF_Tol, ScaleCone ) &
    !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iAct, iX, iES, iFP0, iAdjust, CorrLoc, F1_Loc, F2_Loc, F3_Loc, F4_Loc, &
    !$ACC          NF_Base1, NF_Base2, NF_Base3, NF_Base4, FluxNorm, NF_Scale, NF_Tol, ScaleCone ) &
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
      IF ( StepPhaseActive(iX) /= 1 ) CYCLE
      CorrLoc           = dDnu_Corr(iES,iX)
      dNF_Map(1,iES,iX) = dNF_Map(1,iES,iX) + dNF_dDnu(1,iES,iX) * CorrLoc
      dNF_Map(2,iES,iX) = dNF_Map(2,iES,iX) + dNF_dDnu(2,iES,iX) * CorrLoc
      dNF_Map(3,iES,iX) = dNF_Map(3,iES,iX) + dNF_dDnu(3,iES,iX) * CorrLoc
      dNF_Map(4,iES,iX) = dNF_Map(4,iES,iX) + dNF_dDnu(4,iES,iX) * CorrLoc
      dF_Map(1,iES,iX)  = dF_Map(1,iES,iX)  + dNF_dDnu(2,iES,iX) * CorrLoc
      dF_Map(2,iES,iX)  = dF_Map(2,iES,iX)  + dNF_dDnu(3,iES,iX) * CorrLoc
      dF_Map(3,iES,iX)  = dF_Map(3,iES,iX)  + dNF_dDnu(4,iES,iX) * CorrLoc
      IF ( Dnu_Map(iES,iX) + CorrLoc == Zero ) THEN
        dNF_Map(1,iES,iX) = -NF_In(1,iES,iX)
        dNF_Map(2,iES,iX) = -NF_In(2,iES,iX)
        dNF_Map(3,iES,iX) = -NF_In(3,iES,iX)
        dNF_Map(4,iES,iX) = -NF_In(4,iES,iX)
        dF_Map(1,iES,iX)  = dNF_Map(2,iES,iX) - dNF(2,iES,iX)
        dF_Map(2,iES,iX)  = dNF_Map(3,iES,iX) - dNF(3,iES,iX)
        dF_Map(3,iES,iX)  = dNF_Map(4,iES,iX) - dNF(4,iES,iX)
      END IF
      NF_Base1 = NF_In(1,iES,iX) + dNF_Map(1,iES,iX)
      NF_Base2 = NF_In(2,iES,iX) + dNF_Map(2,iES,iX)
      NF_Base3 = NF_In(3,iES,iX) + dNF_Map(3,iES,iX)
      NF_Base4 = NF_In(4,iES,iX) + dNF_Map(4,iES,iX)
      FluxNorm = ComputeVectorNorm3_Scalar( NF_Base2, NF_Base3, NF_Base4 )
      IF ( .NOT. ( NF_Base1 >= FluxNorm ) ) THEN
        ! Guard against binary64 increment-quantization asymmetry: when a node
        ! decays below 0.5*ULP(NF_In(1,iES,iX)) (or near the light cone
        ! FluxNorm == NF_Base1), NF_In(1,iES,iX) + dNF_Map(1,iES,iX) can round
        ! to 0 (or slightly below FluxNorm) while NF_In(2:4,iES,iX) +
        ! dNF_Map(2:4,iES,iX) retains a tiny moving-frame flux O(eps * NF_In(1)).
        ! Project only roundoff-level violations back into the conserved light
        ! cone and update dF_Map(1:3,iES,iX) consistently before Kernel 2f-2.
        NF_Scale = MAX( NF_In(1,iES,iX), ABS( dNF_Map(1,iES,iX) ), ABS( NF_Base1 ), FluxNorm )
        NF_Tol   = NumRHSRoundoffFactor * EPSILON( One ) * NF_Scale
        IF ( NF_Base1 <= Zero .AND. -NF_Base1 <= NF_Tol .AND. FluxNorm <= NF_Tol ) THEN
          Dnu_Map(iES,iX)   = Zero
          dDnu_Map(iES,iX)  = -DI_Uncapped(1,iES,iX)
          dDnu_Corr(iES,iX) = Zero
          dNF_Map(1,iES,iX) = -NF_In(1,iES,iX)
          dNF_Map(2,iES,iX) = -NF_In(2,iES,iX)
          dNF_Map(3,iES,iX) = -NF_In(3,iES,iX)
          dNF_Map(4,iES,iX) = -NF_In(4,iES,iX)
          dF_Map(1,iES,iX)  = dNF_Map(2,iES,iX) - dNF(2,iES,iX)
          dF_Map(2,iES,iX)  = dNF_Map(3,iES,iX) - dNF(3,iES,iX)
          dF_Map(3,iES,iX)  = dNF_Map(4,iES,iX) - dNF(4,iES,iX)
          NF_Base1          = Zero
          FluxNorm          = Zero
        ELSE IF ( NF_Base1 > Zero .AND. FluxNorm - NF_Base1 <= NF_Tol ) THEN
          ScaleCone = SafeDivDP( NF_Base1, FluxNorm )
          DO iAdjust = 1, 4
            IF ( iAdjust == 2 ) THEN
              ScaleCone = NEAREST( ScaleCone, -One )
            ELSE IF ( iAdjust == 3 ) THEN
              ScaleCone = MIN( ScaleCone, One - Four * EPSILON( One ) )
            ELSE IF ( iAdjust == 4 ) THEN
              ScaleCone = Half * ScaleCone
            END IF
            dNF_Map(2,iES,iX) = ScaleCone * NF_Base2 - NF_In(2,iES,iX)
            dNF_Map(3,iES,iX) = ScaleCone * NF_Base3 - NF_In(3,iES,iX)
            dNF_Map(4,iES,iX) = ScaleCone * NF_Base4 - NF_In(4,iES,iX)
            FluxNorm = ComputeVectorNorm3_Scalar( NF_In(2,iES,iX) + dNF_Map(2,iES,iX), &
                                                  NF_In(3,iES,iX) + dNF_Map(3,iES,iX), &
                                                  NF_In(4,iES,iX) + dNF_Map(4,iES,iX) )
            IF ( NF_Base1 >= FluxNorm ) EXIT
          END DO
          IF ( .NOT. ( NF_Base1 >= FluxNorm ) ) THEN
            dNF_Map(2,iES,iX) = -NF_In(2,iES,iX)
            dNF_Map(3,iES,iX) = -NF_In(3,iES,iX)
            dNF_Map(4,iES,iX) = -NF_In(4,iES,iX)
            FluxNorm          = Zero
          END IF
          dF_Map(1,iES,iX) = dNF_Map(2,iES,iX) - dNF(2,iES,iX)
          dF_Map(2,iES,iX) = dNF_Map(3,iES,iX) - dNF(3,iES,iX)
          dF_Map(3,iES,iX) = dNF_Map(4,iES,iX) - dNF(4,iES,iX)
        END IF
      END IF
      IF ( .NOT. ( NF_Base1 >= FluxNorm ) ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
        !$ACC ATOMIC UPDATE
#endif
        StepRadiationChanged(iX) = StepRadiationChanged(iX) + 1
      END IF
      iFP0                 = nConservedMoments * ( iES - 1 )
      G_FP(iFP0 + 1, iX)   = dNF_Map(1,iES,iX)
      G_FP(iFP0 + 2, iX)   = dNF_Map(2,iES,iX)
      G_FP(iFP0 + 3, iX)   = dNF_Map(3,iES,iX)
      G_FP(iFP0 + 4, iX)   = dNF_Map(4,iES,iX)
      F1_Loc               = dNF_Map(1,iES,iX) - U_FP(iFP0 + 1, iX)
      F2_Loc               = dNF_Map(2,iES,iX) - U_FP(iFP0 + 2, iX)
      F3_Loc               = dNF_Map(3,iES,iX) - U_FP(iFP0 + 3, iX)
      F4_Loc               = dNF_Map(4,iES,iX) - U_FP(iFP0 + 4, iX)
      F_FP(iFP0 + 1, iX)   = F1_Loc
      F_FP(iFP0 + 2, iX)   = F2_Loc
      F_FP(iFP0 + 3, iX)   = F3_Loc
      F_FP(iFP0 + 4, iX)   = F4_Loc
      dU_Try(iFP0 + 1, iX) = F1_Loc
      dU_Try(iFP0 + 2, iX) = F2_Loc
      dU_Try(iFP0 + 3, iX) = F3_Loc
      dU_Try(iFP0 + 4, iX) = F4_Loc
      IF ( F1_Loc /= Zero .OR. F2_Loc /= Zero .OR. F3_Loc /= Zero .OR. F4_Loc /= Zero ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
        !$ACC ATOMIC UPDATE
#endif
        StepRadiationNonZero(iX) = StepRadiationNonZero(iX) + 1
      END IF
    END DO

    ! --- Kernel 2f-2: Per-point finite momentum balance, zero-advance check & Phase-1 init ---
    ! Skip redundant host REDUCTION on nPhaseActive: Kernel 3..5c guard on
    ! StepPhaseActive(iX) == 1 and Kernel 5c performs the loop-exit reduction.
    nPhaseActive = 1
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX, iES, iFP, iComponent, CurBeta1, CurBeta2, CurBeta3, CorrLoc, DensChg, DensAfter, &
    !$OMP          Mom1, Mom2, Mom3, nNonZero ) &
    !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nES, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iES, iFP, iComponent, CurBeta1, CurBeta2, CurBeta3, CorrLoc, DensChg, DensAfter, &
    !$ACC          Mom1, Mom2, Mom3, nNonZero ) &
    !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nES, UseActiveCompact )
#endif
    DO iAct = 1, nLoopPoints
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( StepPhaseActive(iX) /= 1 ) CYCLE
      CurBeta1        = V(1,iX)
      CurBeta2        = V(2,iX)
      CurBeta3        = V(3,iX)
      Mom1      = Zero
      Mom2      = Zero
      Mom3      = Zero
      DensChg   = Zero
      DensAfter = Zero
      DO iES = 1, nES
        CorrLoc   = dDnu_Corr(iES,iX)
        DensChg   = DensChg   + W3_Node(iES,iX) * ( dDnu_Map(iES,iX) + CorrLoc )
        DensAfter = DensAfter + W3_Node(iES,iX) * ( Dnu_Map(iES,iX)  + CorrLoc )
        Mom1      = Mom1      + W3_Node(iES,iX) * dF_Map(1,iES,iX)
        Mom2      = Mom2      + W3_Node(iES,iX) * dF_Map(2,iES,iX)
        Mom3      = Mom3      + W3_Node(iES,iX) * dF_Map(3,iES,iX)
      END DO

      G_FP(FamilyOffset + 1, iX)   = StepFamilyChargeChange(1,iX)
      G_FP(FamilyOffset + 2, iX)   = StepFamilyChargeChange(2,iX)
      G_FP(MomentumOffset + 1, iX) = U_FP(MomentumOffset + 1, &
        iX) + ( Mom1 + CurBeta1 * DensChg - ConservationRes(5,iX) ) / ( One + DensAfter )
      G_FP(MomentumOffset + 2, iX) = U_FP(MomentumOffset + 2, &
        iX) + ( Mom2 + CurBeta2 * DensChg - ConservationRes(6,iX) ) / ( One + DensAfter )
      G_FP(MomentumOffset + 3, iX) = U_FP(MomentumOffset + 3, &
        iX) + ( Mom3 + CurBeta3 * DensChg - ConservationRes(7,iX) ) / ( One + DensAfter )
      DO iComponent = 1, 3
        IF ( .NOT. ActiveMatter(iComponent + 3, iX) ) G_FP(MomentumOffset + iComponent, iX) = Zero
      END DO
      nNonZero = StepRadiationNonZero(iX)
      DO iFP = FamilyOffset + 1, nVar_FP
        F_FP(iFP,iX)   = G_FP(iFP,iX) - U_FP(iFP,iX)
        dU_Try(iFP,iX) = F_FP(iFP,iX)
        IF ( F_FP(iFP,iX) /= Zero ) nNonZero = 1
      END DO

      WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
      IF ( nNonZero == 0 ) THEN
        StatusCode(iX)      = 7
        StageCode(iX)       = iStage_BalancedStage
        ReasonCode(iX)      = iReason_ZeroAdvance
        PointStatus(iX)     = -1
        StepPhaseActive(iX) = 0
        CYCLE
      END IF

      StepIsInitialHistory(iX) = ( AndersonHistoryCount(iX) == 0 )
      StepPointError(iX)        = 0
      StepFailReason(iX)        = iReason_RestrictFailed
      StepTempGuess(iX)         = T(iX)
      StepFraction(iX)          = One
      StepPhaseActive(iX)       = 1
    END DO

    ! --- Phase 1 (raw-map admissibility, deferred when Anderson will run and
    !     both matter bounds and the radiation light cone hold on G_FP),
    !     Phase 2 (constrained coupled Anderson), and rare Phase 3 + Phase 4
    !     (deferred raw-map halving if G_FP itself fails C2P or EOS T(E),
    !     followed by constrained coupled Anderson on the halved raw-map base).
    !     NeedPrimitiveRecovery(iX) state encoding:
    !       0 : G_FP verified admissible (C2P + EOS T(E) succeeded)
    !       1 : G_FP deferred in Phase 1 (matter bounds + light cone passed)
    !       2 : verifying deferred G_FP (StepFrac = 0) after Anderson failed at
    !           1.0 and 0.5, to either resume Anderson at 0.25 or enter Phase 3
    !       3 : active in Phase 3 raw-map halving before Phase 4 Anderson ---
    nDeferredFallback = 0
    DO iStepPhase = 1, 4
      IF ( iStepPhase >= 3 .AND. nDeferredFallback == 0 ) EXIT
      UseRawMap     = ( iStepPhase == 1 .OR. iStepPhase == 3 )
      AllowZeroStep = ( iStepPhase == 2 .OR. iStepPhase == 4 )

      IF ( iStepPhase == 3 ) THEN
        ! Restore anchor U_Base = G_FP - F_FP and ray dU_Try = F_FP for any
        ! deferred point whose raw-map iterate G_FP failed C2P or EOS T(E).
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iFP ) FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iFP ) FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#endif
        DO iPointCoord = 1, nPointCoords
          iAct = ( iPointCoord - 1 ) / nVar_FP + 1
          iFP  = iPointCoord - ( iAct - 1 ) * nVar_FP
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 6 ) CYCLE
          U_Base(iFP,iX) = G_FP(iFP,iX) - F_FP(iFP,iX)
          dU_Try(iFP,iX) = F_FP(iFP,iX)
        END DO

        nPhaseActive = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX ) FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact ) &
        !$OMP REDUCTION( +: nPhaseActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact ) &
        !$ACC REDUCTION( +: nPhaseActive )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 6 ) CYCLE
          StepFailReason(iX)        = iReason_RestrictFailed
          StepPointError(iX)        = 0
          StepTempGuess(iX)         = T_Guess(iX)
          StepFraction(iX)          = Half
          NeedPrimitiveRecovery(iX) = 3
          StepPhaseActive(iX)       = 1
          nPhaseActive              = nPhaseActive + 1
        END DO
      END IF

      IF ( iStepPhase == 2 .OR. iStepPhase == 4 ) THEN
        IF ( iStepPhase == 2 ) THEN
          ! --- Kernel 6: Parallel per-(iX,iFP) history store/shift & U_FP restore ---
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iAct, iX, iFP, iCol, HistoryIndex ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iAct, iX, iFP, iCol, HistoryIndex ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#endif
          DO iPointCoord = 1, nPointCoords
            iAct = ( iPointCoord - 1 ) / nVar_FP + 1
            iFP  = iPointCoord - ( iAct - 1 ) * nVar_FP
            IF ( UseActiveCompact ) THEN
              iX = ActivePoints(iAct)
            ELSE
              iX = iX_Start + iAct - 1
            END IF
            IF ( StepPhaseActive(iX) /= 2 .AND. StepPhaseActive(iX) /= 5 ) CYCLE
            IF ( StepPhaseActive(iX) == 2 ) THEN
              G_FP(iFP,iX) = U_FP(iFP,iX)
              F_FP(iFP,iX) = U_FP(iFP,iX) - U_Base(iFP,iX)
            END IF
            IF ( StepIsInitialHistory(iX) ) THEN
              GVEC(iFP,1,iX) = G_FP(iFP,iX)
              FVEC(iFP,1,iX) = F_FP(iFP,iX)
            ELSE
              IF ( AndersonHistoryCount(iX) == nHist_FP ) THEN
                DO iCol = 1, nHist_FP - 1
                  GVEC(iFP,iCol,iX) = GVEC(iFP,iCol+1,iX)
                  FVEC(iFP,iCol,iX) = FVEC(iFP,iCol+1,iX)
                END DO
                HistoryIndex = nHist_FP
              ELSE
                HistoryIndex = AndersonHistoryCount(iX) + 1
              END IF
              GVEC(iFP,HistoryIndex,iX) = G_FP(iFP,iX)
              FVEC(iFP,HistoryIndex,iX) = F_FP(iFP,iX)
              IF ( HistoryIndex == 1 ) THEN
                U_FP(iFP,iX) = G_FP(iFP,iX)
              ELSE
                U_FP(iFP,iX) = U_Base(iFP,iX)
              END IF
            END IF
          END DO
        END IF

        ! --- Kernel 7a: Per-point history counter & matter Scale_FP (zero host REDUCTION) ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, HistoryIndex, iField, iCol, MomScale, MomNorm ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, iStepPhase, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, HistoryIndex, iField, iCol, MomScale, MomNorm ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, iStepPhase, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( iStepPhase == 2 ) THEN
            IF ( StepPhaseActive(iX) /= 2 .AND. StepPhaseActive(iX) /= 5 ) CYCLE
            IF ( StepIsInitialHistory(iX) ) THEN
              AndersonHistoryCount(iX) = 1
              StepPhaseActive(iX)      = 0
              CYCLE
            END IF
            StepFailReason(iX)  = iReason_AndersonFailed
            StepPhaseActive(iX) = 1
            IF ( AndersonHistoryCount(iX) == nHist_FP ) AndersonHistoryCount(iX) = AndersonHistoryCount(iX) - 1
            AndersonHistoryCount(iX) = AndersonHistoryCount(iX) + 1
            HistoryIndex = AndersonHistoryCount(iX)
            IF ( HistoryIndex == 1 ) THEN
              StepPhaseActive(iX) = 2
              CYCLE
            END IF
          ELSE
            IF ( StepPhaseActive(iX) /= 2 .OR. NeedPrimitiveRecovery(iX) /= 3 ) CYCLE
            NeedPrimitiveRecovery(iX) = 0
            StepFailReason(iX)        = iReason_AndersonFailed
            StepPhaseActive(iX)       = 1
            HistoryIndex              = AndersonHistoryCount(iX)
            IF ( HistoryIndex <= 1 ) THEN
              StepPhaseActive(iX) = 2
              CYCLE
            END IF
          END IF

          DO iField = 1, nActiveFamilies
            Scale_FP(FamilyOffset+iField,iX) = MAX( SourceResScale(iField,iX), &
              ABS( U_FP(FamilyOffset+iField,iX) ) )
          END DO

          MomScale = MAX( ConservationInv(5,iX), ConservationInv(6,iX), ConservationInv(7,iX) )
          DO iCol = 1, HistoryIndex
            MomNorm  = ComputeVectorNorm3_Scalar( GVEC(MomentumOffset+1,iCol,iX), &
                                                  GVEC(MomentumOffset+2,iCol,iX), &
                                                  GVEC(MomentumOffset+3,iCol,iX) )
            MomScale = MAX( MomScale, MomNorm )
            MomNorm  = ComputeVectorNorm3_Scalar( FVEC(MomentumOffset+1,iCol,iX), &
                                                  FVEC(MomentumOffset+2,iCol,iX), &
                                                  FVEC(MomentumOffset+3,iCol,iX) )
            MomScale = MAX( MomScale, MomNorm )
          END DO
          Scale_FP(MomentumOffset+1,iX) = MomScale
          Scale_FP(MomentumOffset+2,iX) = MomScale
          Scale_FP(MomentumOffset+3,iX) = MomScale
        END DO

        IF ( SkipAndersonLoc ) EXIT

        ! --- Kernel 7b-s: Parallel per-(iX,iS) radiation Scale_FP ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsSp) DIST_SCHEDULE(STATIC, nChunkSp) &
        !$OMP PRIVATE( iAct, iX, iS, iFirst, iLast, iES, RowMax, RowTerm, RowSumSq, ProdNorm, SpScale ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, dt, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iS, iFirst, iLast, iES, RowMax, RowTerm, RowSumSq, ProdNorm, SpScale ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointSpecies, nE_G, nSpecies, dt, UseActiveCompact )
#endif
        DO iPointSpecies = 1, nPointSpecies
          iAct = ( iPointSpecies - 1 ) / nSpecies + 1
          iS   = iPointSpecies - ( iAct - 1 ) * nSpecies
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          iFirst = ( iS - 1 ) * nE_G + 1
          iLast  = iS * nE_G
          RowMax = Zero
          DO iES = iFirst, iLast
            RowTerm = SQRT( W2_Node(iES,iX) )
            Scale_FP((iES-1)*nConservedMoments + 1, iX) = RowTerm
            RowTerm = RowTerm * dt * NumberProduction(iES,iX) / ( One + dt * NumberRelaxation(iES,iX) )
            Scale_FP((iES-1)*nConservedMoments + 2, iX) = RowTerm
            RowMax = MAX( RowMax, ABS( RowTerm ) )
          END DO
          IF ( RowMax == Zero ) THEN
            ProdNorm = Zero
          ELSE
            RowSumSq = Zero
            DO iES = iFirst, iLast
              RowTerm  = SafeDivDP( Scale_FP((iES-1)*nConservedMoments + 2, iX), RowMax )
              RowSumSq = RowSumSq + RowTerm * RowTerm
            END DO
            ProdNorm = RowMax * SQRT( RowSumSq )
          END IF
          SpScale = MAX( SpeciesScale(iS,iX), ProdNorm )
          DO iES = iFirst, iLast
            RowTerm = SpScale / Scale_FP((iES-1)*nConservedMoments + 1, iX)
            Scale_FP((iES-1)*nConservedMoments + 1, iX) = RowTerm
            Scale_FP((iES-1)*nConservedMoments + 2, iX) = RowTerm
            Scale_FP((iES-1)*nConservedMoments + 3, iX) = RowTerm
            Scale_FP((iES-1)*nConservedMoments + 4, iX) = RowTerm
          END DO
        END DO

        ! --- Kernel 7b-c: Parallel per-(iX,iFP) zero-scale fallback & LS_A / LS_B assembly ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iFP, HistoryIndex, nCol, iCol, iM, RowMax, FmVal ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iFP, HistoryIndex, nCol, iCol, iM, RowMax, FmVal ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#endif
        DO iPointCoord = 1, nPointCoords
          iAct = ( iPointCoord - 1 ) / nVar_FP + 1
          iFP  = iPointCoord - ( iAct - 1 ) * nVar_FP
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          HistoryIndex = AndersonHistoryCount(iX)
          nCol         = HistoryIndex - 1
          IF ( Scale_FP(iFP,iX) == Zero ) THEN
            RowMax = Zero
            DO iCol = 1, HistoryIndex
              IF ( ABS( FVEC(iFP,iCol,iX) ) > RowMax ) RowMax = ABS( FVEC(iFP,iCol,iX) )
            END DO
            IF ( RowMax > Zero ) Scale_FP(iFP,iX) = RowMax
          END IF
          IF ( Scale_FP(iFP,iX) == Zero ) THEN
            LS_B(iFP,iX) = Zero
            DO iM = 1, nCol
              LS_A(iFP,iM,iX) = Zero
            END DO
          ELSE
            FmVal        = SafeDivDP( FVEC(iFP,HistoryIndex,iX), Scale_FP(iFP,iX) )
            LS_B(iFP,iX) = -FmVal
            DO iM = 1, nCol
              LS_A(iFP,iM,iX) = SafeDivDP( FVEC(iFP,iM,iX), Scale_FP(iFP,iX) ) - FmVal
            END DO
          END IF
        END DO

        ! --- Kernel 7c: Flat per-point row-scaled Anderson LS solve (Alpha_FP, zero barriers) ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, HistoryIndex, nCol, iFP, iM, jM, kM, &
        !$OMP          AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, NormSq, NormCol, DiagVal, BetaVal, DotVal ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nVar_FP, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, HistoryIndex, nCol, iFP, iM, jM, kM, &
        !$ACC          AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, NormSq, NormCol, DiagVal, BetaVal, DotVal ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nVar_FP, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          HistoryIndex = AndersonHistoryCount(iX)
          nCol         = HistoryIndex - 1

          IF ( HistoryIndex == 2 ) THEN
            AA11 = Zero
            AB1  = Zero
            DO iFP = 1, nVar_FP
              AA11 = AA11 + LS_A(iFP,1,iX) * LS_A(iFP,1,iX)
              AB1  = AB1  + LS_A(iFP,1,iX) * LS_B(iFP,iX)
            END DO
            IF ( .NOT. IsFiniteDP( AA11 ) .OR. ABS( AA11 ) < SqrtTiny ) THEN
              LS_B(1,iX) = Zero
            ELSE
              LS_B(1,iX) = AB1 / AA11
            END IF
          ELSE IF ( HistoryIndex == 3 ) THEN
            AA11 = Zero; AA12 = Zero; AA22 = Zero
            AB1  = Zero; AB2  = Zero
            DO iFP = 1, nVar_FP
              AA11 = AA11 + LS_A(iFP,1,iX) * LS_A(iFP,1,iX)
              AA12 = AA12 + LS_A(iFP,1,iX) * LS_A(iFP,2,iX)
              AA22 = AA22 + LS_A(iFP,2,iX) * LS_A(iFP,2,iX)
              AB1  = AB1  + LS_A(iFP,1,iX) * LS_B(iFP,iX)
              AB2  = AB2  + LS_A(iFP,2,iX) * LS_B(iFP,iX)
            END DO
            DET_AA = AA11 * AA22 - AA12 * AA12
            IF ( .NOT. IsFiniteDP( DET_AA ) .OR. ABS( DET_AA ) < SqrtTiny ) THEN
              LS_B(1,iX) = Zero
              LS_B(2,iX) = Zero
            ELSE
              LS_B(1,iX) = ( +AA22 * AB1 - AA12 * AB2 ) / DET_AA
              LS_B(2,iX) = ( -AA12 * AB1 + AA11 * AB2 ) / DET_AA
            END IF
          ELSE
            DO kM = 1, nCol
              NormSq = Zero
              DO iFP = kM, nVar_FP
                NormSq = NormSq + LS_A(iFP,kM,iX) * LS_A(iFP,kM,iX)
              END DO
              NormCol = SQRT( NormSq )
              IF ( .NOT. IsFiniteDP( NormCol ) .OR. NormCol < SqrtTiny ) THEN
                DO iM = 1, nCol
                  LS_B(iM,iX) = Zero
                END DO
                EXIT
              END IF
              DiagVal        = MERGE( -NormCol, NormCol, LS_A(kM,kM,iX) >= Zero )
              LS_A(kM,kM,iX) = LS_A(kM,kM,iX) - DiagVal
              BetaVal        = -One / ( DiagVal * LS_A(kM,kM,iX) )
              DO jM = kM + 1, nCol
                DotVal = Zero
                DO iFP = kM, nVar_FP
                  DotVal = DotVal + LS_A(iFP,kM,iX) * LS_A(iFP,jM,iX)
                END DO
                DotVal = BetaVal * DotVal
                DO iFP = kM, nVar_FP
                  LS_A(iFP,jM,iX) = LS_A(iFP,jM,iX) - DotVal * LS_A(iFP,kM,iX)
                END DO
              END DO
              DotVal = Zero
              DO iFP = kM, nVar_FP
                DotVal = DotVal + LS_A(iFP,kM,iX) * LS_B(iFP,iX)
              END DO
              DotVal = BetaVal * DotVal
              DO iFP = kM, nVar_FP
                LS_B(iFP,iX) = LS_B(iFP,iX) - DotVal * LS_A(iFP,kM,iX)
              END DO
              LS_A(kM,kM,iX) = DiagVal
            END DO
            IF ( kM > nCol ) THEN
              DO kM = nCol, 1, -1
                SUM1 = LS_B(kM,iX)
                DO jM = kM + 1, nCol
                  SUM1 = SUM1 - LS_A(kM,jM,iX) * LS_B(jM,iX)
                END DO
                IF ( .NOT. IsFiniteDP( LS_A(kM,kM,iX) ) .OR. ABS( LS_A(kM,kM,iX) ) < SqrtTiny ) THEN
                  DO iM = 1, nCol
                    LS_B(iM,iX) = Zero
                  END DO
                  EXIT
                END IF
                LS_B(kM,iX) = SUM1 / LS_A(kM,kM,iX)
              END DO
            END IF
          END IF

          SUM1 = Zero
          DO iM = 1, nCol
            Alpha_FP(iM,iX) = LS_B(iM,iX)
            SUM1            = SUM1 + LS_B(iM,iX)
          END DO
          Alpha_FP(HistoryIndex,iX) = One - SUM1
          IF ( .NOT. IsFiniteDP( Alpha_FP(HistoryIndex,iX) ) ) THEN
            DO iM = 1, nCol
              Alpha_FP(iM,iX) = Zero
            END DO
            Alpha_FP(HistoryIndex,iX) = One
          ELSE
            DO iM = 1, nCol
              IF ( .NOT. IsFiniteDP( Alpha_FP(iM,iX) ) ) THEN
                DO jM = 1, nCol
                  Alpha_FP(jM,iX) = Zero
                END DO
                Alpha_FP(HistoryIndex,iX) = One
                EXIT
              END IF
            END DO
          END IF
        END DO

        ! --- Kernel 8: Parallel per-(iX,iES) radiation Anderson ray & pure-scalar flux-cone bound ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iES, iFP0, iCol, HistoryIndex, AlphaCol, &
        !$OMP          U_Base1, U_Base2, U_Base3, U_Base4, dU_Step1, dU_Step2, dU_Step3, dU_Step4, &
        !$OMP          NF_Base1, NF_Base2, NF_Base3, NF_Base4, NF_End1, NF_End2, NF_End3, NF_End4, &
        !$OMP          ScaleT, FluxNorm, Margin, Outward, Off1, Off2, ConeSlope1, ConeSlope2, &
        !$OMP          LocalCoeffFrac, ConeErr ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iES, iFP0, iCol, HistoryIndex, AlphaCol, &
        !$ACC          U_Base1, U_Base2, U_Base3, U_Base4, dU_Step1, dU_Step2, dU_Step3, dU_Step4, &
        !$ACC          NF_Base1, NF_Base2, NF_Base3, NF_Base4, NF_End1, NF_End2, NF_End3, NF_End4, &
        !$ACC          ScaleT, FluxNorm, Margin, Outward, Off1, Off2, ConeSlope1, ConeSlope2, &
        !$ACC          LocalCoeffFrac, ConeErr ) &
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
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          HistoryIndex = AndersonHistoryCount(iX)
          iFP0   = nConservedMoments * ( iES - 1 )
          U_Base1 = G_FP(iFP0 + 1, iX)
          U_Base2 = G_FP(iFP0 + 2, iX)
          U_Base3 = G_FP(iFP0 + 3, iX)
          U_Base4 = G_FP(iFP0 + 4, iX)
          dU_Step1    = Zero
          dU_Step2    = Zero
          dU_Step3    = Zero
          dU_Step4    = Zero
          DO iCol = 1, HistoryIndex - 1
            AlphaCol = Alpha_FP(iCol,iX)
            dU_Step1 = dU_Step1 + AlphaCol * ( GVEC(iFP0 + 1, iCol, iX) - U_Base1 )
            dU_Step2 = dU_Step2 + AlphaCol * ( GVEC(iFP0 + 2, iCol, iX) - U_Base2 )
            dU_Step3 = dU_Step3 + AlphaCol * ( GVEC(iFP0 + 3, iCol, iX) - U_Base3 )
            dU_Step4 = dU_Step4 + AlphaCol * ( GVEC(iFP0 + 4, iCol, iX) - U_Base4 )
          END DO
          U_Base(iFP0 + 1, iX) = U_Base1
          U_Base(iFP0 + 2, iX) = U_Base2
          U_Base(iFP0 + 3, iX) = U_Base3
          U_Base(iFP0 + 4, iX) = U_Base4
          dU_Try(iFP0 + 1, iX) = dU_Step1
          dU_Try(iFP0 + 2, iX) = dU_Step2
          dU_Try(iFP0 + 3, iX) = dU_Step3
          dU_Try(iFP0 + 4, iX) = dU_Step4

          LocalCoeffFrac = One
          ConeErr        = 0
          NF_Base1 = NF_In(1,iES,iX) + U_Base1
          NF_Base2 = NF_In(2,iES,iX) + U_Base2
          NF_Base3 = NF_In(3,iES,iX) + U_Base3
          NF_Base4 = NF_In(4,iES,iX) + U_Base4
          FluxNorm = ComputeVectorNorm3_Scalar( NF_Base2, NF_Base3, NF_Base4 )
          IF ( .NOT. ( NF_Base1 >= FluxNorm ) ) THEN
            ConeErr = 2
          ELSE
            Margin = NF_Base1 - FluxNorm
            ScaleT = MAX( MAX( ABS( NF_Base1 ), ABS( NF_Base2 ), ABS( NF_Base3 ), ABS( NF_Base4 ) ), &
                          MAX( ABS( dU_Step1  ), ABS( dU_Step2  ), ABS( dU_Step3  ), ABS( dU_Step4  ) ) )
            IF ( ScaleT > Zero ) THEN
              Margin    = SafeDivDP( Margin, ScaleT )
              NF_Base1  = SafeDivDP( NF_Base1, ScaleT )
              NF_Base2  = SafeDivDP( NF_Base2, ScaleT )
              NF_Base3  = SafeDivDP( NF_Base3, ScaleT )
              NF_Base4  = SafeDivDP( NF_Base4, ScaleT )
              dU_Step1  = SafeDivDP( dU_Step1, ScaleT )
              dU_Step2  = SafeDivDP( dU_Step2, ScaleT )
              dU_Step3  = SafeDivDP( dU_Step3, ScaleT )
              dU_Step4  = SafeDivDP( dU_Step4, ScaleT )
              NF_End1   = NF_Base1 + dU_Step1
              NF_End2   = NF_Base2 + dU_Step2
              NF_End3   = NF_Base3 + dU_Step3
              NF_End4   = NF_Base4 + dU_Step4
              FluxNorm  = ComputeVectorNorm3_Scalar( NF_End2, NF_End3, NF_End4 )
              IF ( .NOT. ( NF_End1 >= FluxNorm ) ) THEN
                IF ( NF_Base3 == Zero .AND. NF_Base4 == Zero .AND. dU_Step3 == Zero .AND. dU_Step4 == Zero ) THEN
                  Off1       = MAX( Zero, NF_Base1 - NF_Base2 )
                  Off2       = MAX( Zero, NF_Base1 + NF_Base2 )
                  ConeSlope1 = dU_Step1 - dU_Step2
                  ConeSlope2 = dU_Step1 + dU_Step2
                  IF ( ConeSlope1 < Zero ) LocalCoeffFrac = MIN( LocalCoeffFrac, SafeDivDP( Off1, -ConeSlope1 ) )
                  IF ( ConeSlope2 < Zero ) LocalCoeffFrac = MIN( LocalCoeffFrac, SafeDivDP( Off2, -ConeSlope2 ) )
                ELSE
                  Outward = ComputeVectorNorm3_Scalar( dU_Step2, dU_Step3, dU_Step4 ) - dU_Step1
                  IF ( Outward > Zero ) LocalCoeffFrac = MIN( LocalCoeffFrac, SafeDivDP( Margin, Outward ) )
                END IF
              END IF
            END IF
          END IF
          NodeReductionTerms(iES,1,iX) = LocalCoeffFrac
          NodeError(iES,iX)     = ConeErr
        END DO

        ! --- Kernel 9: Flat per-point matter ray, common-ray bound & reference lepton check (zero barriers) ---
        ! Uses StepPhaseActive = 3 (CoefficientFraction == Zero) and 4 (active ray)
        ! so Kernel 9b can apply the nVar_FP vector scale/copy across all
        ! nPointCoords threads in parallel without a per-point 773-element loop.
        nPhaseActive = 1
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, iES, iFP, iS, iE, iFamily, iCol, HistoryIndex, AlphaCol, ConeErr, Error, &
        !$OMP          CoefficientFraction, &
        !$OMP          dN_Loc, IntChg1, IntChg2, LepRes1, LepRes2, LepRes3, &
        !$OMP          LepInv1, LepInv2, LepInv3, RefTest1, RefTest2, RefTest3 ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, nES, nVar_FP, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, iES, iFP, iS, iE, iFamily, iCol, HistoryIndex, AlphaCol, ConeErr, Error, &
        !$ACC          CoefficientFraction, &
        !$ACC          dN_Loc, IntChg1, IntChg2, LepRes1, LepRes2, LepRes3, &
        !$ACC          LepInv1, LepInv2, LepInv3, RefTest1, RefTest2, RefTest3 ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, nES, nVar_FP, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE

          HistoryIndex = AndersonHistoryCount(iX)
          DO iFP = FamilyOffset + 1, nVar_FP
            U_Base(iFP,iX) = G_FP(iFP,iX)
            dU_Try(iFP,iX) = Zero
            DO iCol = 1, HistoryIndex - 1
              AlphaCol       = Alpha_FP(iCol,iX)
              dU_Try(iFP,iX) = dU_Try(iFP,iX) + AlphaCol * ( GVEC(iFP,iCol,iX) - G_FP(iFP,iX) )
            END DO
          END DO

          CoefficientFraction = One
          ConeErr             = 0
          DO iES = 1, nES
            IF ( NodeError(iES,iX) /= 0 ) THEN
              ConeErr = MAX( ConeErr, NodeError(iES,iX) )
            ELSE
              CoefficientFraction = MIN( CoefficientFraction, NodeReductionTerms(iES,1,iX) )
            END IF
          END DO
          IF ( ConeErr /= 0 ) THEN
            IF ( NeedPrimitiveRecovery(iX) == 1 ) THEN
              StepPhaseActive(iX) = 6
            ELSE
              StepPointError(iX)  = ConeErr
              StepPhaseActive(iX) = -1
            END IF
            CYCLE
          END IF
          IF ( CoefficientFraction > Zero .AND. CoefficientFraction < One ) &
            CoefficientFraction = NEAREST( CoefficientFraction, -One )

          IF ( CoefficientFraction == Zero ) THEN
            StepPhaseActive(iX) = 3
            CYCLE
          END IF

          StepBetaNorm(iX)   = CoefficientFraction
          StepRadiationChanged(iX) = 0
          StepTempGuess(iX)  = T_Guess(iX)
          StepFraction(iX)   = One
          RefTest1 = 0
          RefTest2 = 0
          RefTest3 = 0
          Error    = 0
          IntChg1  = Zero
          IntChg2  = Zero
          LepRes3  = Zero
          LepInv1  = Zero
          LepInv2  = Zero
          LepInv3  = Zero
          DO iS = 1, nSpecies
            iFamily = ( iS + 1 ) / 2
            DO iE = 1, nE_G
              iES    = ( iS - 1 ) * nE_G + iE
              dN_Loc = U_Base( nConservedMoments * ( iES - 1 ) + 1, iX )
              IF ( iFamily == 1 ) THEN
                IntChg1 = IntChg1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv1 = LepInv1 + W2_Node(iES,iX) * ABS( dN_Loc )
              ELSE IF ( iFamily == 2 ) THEN
                IntChg2 = IntChg2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv2 = LepInv2 + W2_Node(iES,iX) * ABS( dN_Loc )
              ELSE
                LepRes3 = LepRes3 - ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                LepInv3 = LepInv3 + W2_Node(iES,iX) * ABS( dN_Loc )
              END IF
            END DO
          END DO
          LepRes1 = U_Base(FamilyOffset + 1, iX) - IntChg1
          LepRes2 = U_Base(FamilyOffset + 2, iX) - IntChg2
          LepInv1 = ABS( U_Base(FamilyOffset + 1, iX) ) + LepInv1
          LepInv2 = ABS( U_Base(FamilyOffset + 2, iX) ) + LepInv2

          CALL CheckConservation( LepRes1, LepInv1, RefTest1, Error )
          IF ( Error == 0 .AND. nSpecies >= 4 ) CALL CheckConservation( LepRes2, LepInv2, RefTest2, Error )
          IF ( Error == 0 .AND. nSpecies >= 6 ) CALL CheckConservation( LepRes3, LepInv3, RefTest3, Error )
          IF ( Error /= 0 ) THEN
            StepPointError(iX)  = Error
            StepPhaseActive(iX) = -1
            CYCLE
          END IF
          StepLeptonConsResidual(1,iX)  = LepRes1
          StepLeptonConsResidual(2,iX)  = LepRes2
          StepLeptonConsResidual(3,iX)  = LepRes3
          StepLeptonConsInventory(1,iX)  = LepInv1
          StepLeptonConsInventory(2,iX)  = LepInv2
          StepLeptonConsInventory(3,iX)  = LepInv3
          StepLeptonConsTest(1,iX) = RefTest1
          StepLeptonConsTest(2,iX) = RefTest2
          StepLeptonConsTest(3,iX) = RefTest3
          StepPhaseActive(iX)     = 4
        END DO

        ! --- Kernel 9b: Parallel per-(iX, iFP) ray scaling / fallback copy across nPointCoords ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iFP, CandVal ) FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iFP, CandVal ) FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#endif
        DO iPointCoord = 1, nPointCoords
          iAct = ( iPointCoord - 1 ) / nVar_FP + 1
          iFP  = iPointCoord - ( iAct - 1 ) * nVar_FP
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) == 3 ) THEN
            U_FP(iFP,iX)   = G_FP(iFP,iX)
            dU_Try(iFP,iX) = Zero
          ELSE IF ( StepPhaseActive(iX) == 4 ) THEN
            CandVal        = StepBetaNorm(iX) * dU_Try(iFP,iX)
            dU_Try(iFP,iX) = CandVal
            IF ( U_Base(iFP,iX) + CandVal /= U_Base(iFP,iX) ) THEN
#if defined(THORNADO_OMP_OL)
              !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
              !$ACC ATOMIC UPDATE
#endif
              StepRadiationChanged(iX) = StepRadiationChanged(iX) + 1
            ELSE
              U_FP(iFP,iX) = G_FP(iFP,iX)
            END IF
          END IF
        END DO
      END IF

      ! --- Shared admissibility restriction loop (Phase 1 raw map, Phase 2 Anderson, rare Phase 3 fallback) ---
      DO WHILE ( nPhaseActive > 0 )
        ! --- Kernel 3: Per-point matter U_FP update, lepton conservation & matter admissibility ---
        nPhase1NeedProbe = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, Error, iES, iS, iE, iFamily, iComponent, TestStatus, CheckErr, ConsPass, &
        !$OMP          StepFrac, dN_Loc, IntChg1, IntChg2, LepRes1, LepRes2, LepRes3, &
        !$OMP          LepInv1, LepInv2, LepInv3, dYe_Step, dYm_Step, dBeta1, dBeta2, dBeta3, &
        !$OMP          CandYe, CandYm, Beta1, Beta2, Beta3, CompSum, BetaNorm ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, UseRawMap, AllowZeroStep, &
        !$OMP               SkipAndersonLoc, UseActiveCompact, &
        !$OMP               Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max ) &
        !$OMP REDUCTION( +: nPhase1NeedProbe )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, Error, iES, iS, iE, iFamily, iComponent, TestStatus, CheckErr, ConsPass, &
        !$ACC          StepFrac, dN_Loc, IntChg1, IntChg2, LepRes1, LepRes2, LepRes3, &
        !$ACC          LepInv1, LepInv2, LepInv3, dYe_Step, dYm_Step, dBeta1, dBeta2, dBeta3, &
        !$ACC          CandYe, CandYm, Beta1, Beta2, Beta3, CompSum, BetaNorm ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, UseRawMap, AllowZeroStep, &
        !$ACC               SkipAndersonLoc, UseActiveCompact, &
        !$ACC               Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max ) &
        !$ACC REDUCTION( +: nPhase1NeedProbe )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) == 3 ) THEN
            IF ( NeedPrimitiveRecovery(iX) == 1 ) THEN
              StepTempGuess(iX)   = T_Guess(iX)
              StepFraction(iX)    = Zero
              StepPhaseActive(iX) = 1
            ELSE
              StepPhaseActive(iX) = 2
              CYCLE
            END IF
          ELSE IF ( StepPhaseActive(iX) == 4 ) THEN
            IF ( StepRadiationChanged(iX) == 0 ) THEN
              IF ( NeedPrimitiveRecovery(iX) == 1 ) THEN
                StepFraction(iX)    = Zero
                StepPhaseActive(iX) = 1
              ELSE
                StepPhaseActive(iX) = 2
                CYCLE
              END IF
            ELSE
              StepPhaseActive(iX) = 1
            END IF
          END IF
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          StepFrac = StepFraction(iX)

          ! Phase-1 deferred raw-map fast path (when Anderson acceleration will run
          ! in Phase 2): verify both matter bounds and the radiation light-cone flag
          ! (StepRadiationChanged(iX) == 0 from Kernel 2f-1) on G_FP without
          ! overwriting anchor state, deferring C2P + EOS T(E) to Phase 2 so only
          ! one recovery + EOS inversion is performed per iteration. If G_FP violates
          ! either matter bounds or the light cone, fall through immediately to the
          ! standard Phase-1 midpoint-halving probe before storing Anderson history.
          IF ( UseRawMap .AND. StepFrac == One .AND. ( .NOT. SkipAndersonLoc ) &
               .AND. ( .NOT. StepIsInitialHistory(iX) ) &
               .AND. ( StepRadiationChanged(iX) == 0 ) ) THEN
            CandYe   = Ye_old(iX)  - G_FP(FamilyOffset + 1, iX)
            CandYm   = Ym_old(iX)  - G_FP(FamilyOffset + 2, iX)
            Beta1    = V_old(1,iX) - G_FP(MomentumOffset + 1, iX)
            Beta2    = V_old(2,iX) - G_FP(MomentumOffset + 2, iX)
            Beta3    = V_old(3,iX) - G_FP(MomentumOffset + 3, iX)
            CompSum  = CandYe + CandYm
            BetaNorm = ComputeVectorNorm3_Scalar( Beta1, Beta2, Beta3 )
            IF ( CandYe >= Ye_Min .AND. CandYe <= Ye_Max &
                 .AND. CandYm >= Ym_Min .AND. CandYm <= Ym_Max &
                 .AND. CompSum >= Yp_Min .AND. CompSum <= Yp_Max &
                 .AND. BetaNorm <= V_Max .AND. BetaNorm < One ) THEN
              StepPointError(iX)        = 0
              NeedPrimitiveRecovery(iX) = 1
              StepPhaseActive(iX)       = 5
              CYCLE
            END IF
          END IF

          nPhase1NeedProbe = nPhase1NeedProbe + 1
          StepRadiationChanged(iX) = 0
          StepRadiationNonZero(iX) = 0
          WorkCounts(iWork_AdmissibilityProbes,iX) = WorkCounts(iWork_AdmissibilityProbes,iX) + 1
          T(iX)    = StepTempGuess(iX)

          IF ( UseRawMap .AND. StepFrac == One ) THEN
            dYe_Step = G_FP(FamilyOffset + 1, iX)
            dYm_Step = G_FP(FamilyOffset + 2, iX)
            dBeta1 = G_FP(MomentumOffset + 1, iX)
            dBeta2 = G_FP(MomentumOffset + 2, iX)
            dBeta3 = G_FP(MomentumOffset + 3, iX)
          ELSE
            dYe_Step = U_Base(FamilyOffset + 1, iX)   + StepFrac * dU_Try(FamilyOffset + 1, iX)
            dYm_Step = U_Base(FamilyOffset + 2, iX)   + StepFrac * dU_Try(FamilyOffset + 2, iX)
            dBeta1 = U_Base(MomentumOffset + 1, iX) + StepFrac * dU_Try(MomentumOffset + 1, iX)
            dBeta2 = U_Base(MomentumOffset + 2, iX) + StepFrac * dU_Try(MomentumOffset + 2, iX)
            dBeta3 = U_Base(MomentumOffset + 3, iX) + StepFrac * dU_Try(MomentumOffset + 3, iX)
          END IF
          U_FP(FamilyOffset + 1, iX)   = dYe_Step
          U_FP(FamilyOffset + 2, iX)   = dYm_Step
          U_FP(MomentumOffset + 1, iX) = dBeta1
          U_FP(MomentumOffset + 2, iX) = dBeta2
          U_FP(MomentumOffset + 3, iX) = dBeta3

          Error = 0
          IF ( AllowZeroStep .AND. StepFrac > Zero ) THEN
            IntChg1 = Zero
            IntChg2 = Zero
            LepRes3 = Zero
            LepInv1 = Zero
            LepInv2 = Zero
            LepInv3 = Zero
            DO iS = 1, nSpecies
              iFamily = ( iS + 1 ) / 2
              DO iE = 1, nE_G
                iES    = ( iS - 1 ) * nE_G + iE
                dN_Loc = U_Base( nConservedMoments * ( iES - 1 ) + 1, iX ) &
                       + StepFrac * dU_Try( nConservedMoments * ( iES - 1 ) + 1, iX )
                IF ( iFamily == 1 ) THEN
                  IntChg1 = IntChg1 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                  LepInv1 = LepInv1 + W2_Node(iES,iX) * ABS( dN_Loc )
                ELSE IF ( iFamily == 2 ) THEN
                  IntChg2 = IntChg2 + ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                  LepInv2 = LepInv2 + W2_Node(iES,iX) * ABS( dN_Loc )
                ELSE
                  LepRes3 = LepRes3 - ChargeSign_ES(iES) * W2_Node(iES,iX) * dN_Loc
                  LepInv3 = LepInv3 + W2_Node(iES,iX) * ABS( dN_Loc )
                END IF
              END DO
            END DO
            LepRes1  = dYe_Step - IntChg1
            LepRes2  = dYm_Step - IntChg2
            LepInv1  = ABS( dYe_Step ) + LepInv1
            LepInv2  = ABS( dYm_Step ) + LepInv2
            ConsPass = .TRUE.
            CALL CheckConservation( LepRes1, LepInv1, TestStatus, CheckErr )
            IF ( CheckErr /= 0 .OR. ( TestStatus /= 1 .AND. &
                 ( StepLeptonConsTest(1,iX) == 1 .OR. ABS( LepRes1 ) > ABS( StepLeptonConsResidual(1,iX) ) ) ) ) THEN
              ConsPass = .FALSE.
            END IF
            IF ( ConsPass .AND. nSpecies >= 4 ) THEN
              CALL CheckConservation( LepRes2, LepInv2, TestStatus, CheckErr )
              IF ( CheckErr /= 0 .OR. ( TestStatus /= 1 .AND. &
                   ( StepLeptonConsTest(2,iX) == 1 .OR. ABS( LepRes2 ) > ABS( StepLeptonConsResidual(2,iX) ) ) ) ) THEN
                ConsPass = .FALSE.
              END IF
            END IF
            IF ( ConsPass .AND. nSpecies >= 6 ) THEN
              CALL CheckConservation( LepRes3, LepInv3, TestStatus, CheckErr )
              IF ( CheckErr /= 0 .OR. ( TestStatus /= 1 .AND. &
                   ( StepLeptonConsTest(3,iX) == 1 .OR. ABS( LepRes3 ) > ABS( StepLeptonConsResidual(3,iX) ) ) ) ) THEN
                ConsPass = .FALSE.
              END IF
            END IF
            IF ( .NOT. ConsPass ) Error = 2
          END IF

          IF ( Error == 0 ) THEN
            DO iComponent = 1, 6
              dMatterExchange(iComponent,iX) = Zero
            END DO
            DO iComponent = 1, nConservedBalances
              dLim_Cap(iComponent,iX) = Zero
            END DO
            dMatterExchange(iMatterYe,iX)    = dYe_Step
            dMatterExchange(iMatterYm,iX)    = dYm_Step
            dMatterExchange(iMatterBeta1,iX) = dBeta1
            dMatterExchange(iMatterBeta2,iX) = dBeta2
            dMatterExchange(iMatterBeta3,iX) = dBeta3
            Ye(iX)        = Ye_old(iX) - dYe_Step
            Ym(iX)        = Ym_old(iX) - dYm_Step
            Beta1         = V_old(1,iX) - dBeta1
            Beta2         = V_old(2,iX) - dBeta2
            Beta3         = V_old(3,iX) - dBeta3
            V(1,iX)       = Beta1
            V(2,iX)       = Beta2
            V(3,iX)       = Beta3
            E(iX)         = Zero

            CompSum  = Ye(iX) + Ym(iX)
            BetaNorm = ComputeVectorNorm3_Scalar( Beta1, Beta2, Beta3 )
            IF ( .NOT. ( Ye(iX) >= Ye_Min .AND. Ye(iX) <= Ye_Max &
                         .AND. Ym(iX) >= Ym_Min .AND. Ym(iX) <= Ym_Max &
                         .AND. CompSum >= Yp_Min .AND. CompSum <= Yp_Max &
                         .AND. BetaNorm <= V_Max .AND. BetaNorm < One ) ) THEN
              Error = 1
            ELSE
              StepBetaNorm(iX) = BetaNorm
            END IF
          END IF
          StepPointError(iX) = Error
        END DO

        IF ( UseRawMap .AND. nPhase1NeedProbe == 0 ) EXIT

        ! --- Kernel 4: Parallel per-(iX,iES) radiation U_FP update & pure-scalar C2P recovery ---
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iES, iFP0, StepFrac, NodeIters, NodeEnergyChg, NodeLimFam, &
        !$OMP          NodeLimExch1, NodeLimExch2, NodeLimExch3, NodeLimExch4, CheckErr ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax, MaxRecoveryIterations, UseRawMap, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iES, iFP0, StepFrac, NodeIters, NodeEnergyChg, NodeLimFam, &
        !$ACC          NodeLimExch1, NodeLimExch2, NodeLimExch3, NodeLimExch4, CheckErr ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES, DnuMax, MaxRecoveryIterations, UseRawMap, UseActiveCompact )
#endif
        DO iPointNode = 1, nPointNodes
          iAct = ( iPointNode - 1 ) / nES + 1
          iES  = iPointNode - ( iAct - 1 ) * nES
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 1 .OR. StepPointError(iX) /= 0 ) CYCLE
          StepFrac = StepFraction(iX)
          iFP0     = nConservedMoments * ( iES - 1 )
          IF ( UseRawMap .AND. StepFrac == One ) THEN
            U_FP(iFP0 + 1, iX) = G_FP(iFP0 + 1, iX)
            U_FP(iFP0 + 2, iX) = G_FP(iFP0 + 2, iX)
            U_FP(iFP0 + 3, iX) = G_FP(iFP0 + 3, iX)
            U_FP(iFP0 + 4, iX) = G_FP(iFP0 + 4, iX)
          ELSE
            U_FP(iFP0 + 1, iX) = U_Base(iFP0 + 1, iX) + StepFrac * dU_Try(iFP0 + 1, iX)
            U_FP(iFP0 + 2, iX) = U_Base(iFP0 + 2, iX) + StepFrac * dU_Try(iFP0 + 2, iX)
            U_FP(iFP0 + 3, iX) = U_Base(iFP0 + 3, iX) + StepFrac * dU_Try(iFP0 + 3, iX)
            U_FP(iFP0 + 4, iX) = U_Base(iFP0 + 4, iX) + StepFrac * dU_Try(iFP0 + 4, iX)
          END IF
          IF ( U_FP(iFP0 + 1, iX) /= U_Base(iFP0 + 1, iX) &
               .OR. U_FP(iFP0 + 2, iX) /= U_Base(iFP0 + 2, iX) &
               .OR. U_FP(iFP0 + 3, iX) /= U_Base(iFP0 + 3, iX) &
               .OR. U_FP(iFP0 + 4, iX) /= U_Base(iFP0 + 4, iX) ) THEN
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC UPDATE
#endif
            StepRadiationChanged(iX) = StepRadiationChanged(iX) + 1
          ELSE IF ( dU_Try(iFP0 + 1, iX) /= Zero .OR. dU_Try(iFP0 + 2, iX) /= Zero &
                    .OR. dU_Try(iFP0 + 3, iX) /= Zero .OR. dU_Try(iFP0 + 4, iX) /= Zero ) THEN
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC UPDATE
#endif
            StepRadiationNonZero(iX) = StepRadiationNonZero(iX) + 1
          END IF
          CALL RecoverPrimitiveNode &
            ( iX, iES, DnuMax, V(1,iX), V(2,iX), V(3,iX), StepBetaNorm(iX), &
              dMatterExchange(iMatterBeta1,iX), dMatterExchange(iMatterBeta2,iX), dMatterExchange(iMatterBeta3,iX), &
              MaxRecoveryIterations, &
              NodeIters, NodeEnergyChg, NodeLimFam, &
              NodeLimExch1, NodeLimExch2, NodeLimExch3, NodeLimExch4, CheckErr )
          NodeIterCount(iES,iX) = NodeIters
          NodeError(iES,iX)     = CheckErr
          NodeReductionTerms(iES,1,iX) = NodeEnergyChg
          NodeReductionTerms(iES,2,iX) = NodeLimFam
          NodeReductionTerms(iES,3,iX) = NodeLimExch1
          NodeReductionTerms(iES,4,iX) = NodeLimExch2
          NodeReductionTerms(iES,5,iX) = NodeLimExch3
          NodeReductionTerms(iES,6,iX) = NodeLimExch4
        END DO

        ! --- Kernel 5a: Per-point energy/limiting sum & E(iX) update (zero scratch) ---
        ! Convention on StepPointError(iX) across 5a -> 5b -> 5c:
        !   > 0 : Kernel 3c rejected before Kernel 4 (StepRadiationChanged not valid)
        !   == 0: Kernel 4 + 5a succeeded; Kernel 5b evaluates EOS T(E)
        !   < 0 : Kernel 4 ran, then 5a or 5b failed with code -StepPointError(iX)
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, NodeErrLoc, RecIters, iES, iS, iE, iFamily, NodeLimFam, &
        !$OMP          EnergyTransfer, LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, &
        !$OMP          dBeta1, dBeta2, dBeta3 ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, NodeErrLoc, RecIters, iES, iS, iE, iFamily, NodeLimFam, &
        !$ACC          EnergyTransfer, LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, &
        !$ACC          dBeta1, dBeta2, dBeta3 ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nE_G, nSpecies, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 1 .OR. StepPointError(iX) /= 0 ) CYCLE
          EnergyTransfer = Zero
          LimF1          = Zero
          LimF2          = Zero
          LimF3          = Zero
          LimM4          = Zero
          LimM5          = Zero
          LimM6          = Zero
          LimM7          = Zero
          RecIters       = 0
          NodeErrLoc     = 0
          DO iS = 1, nSpecies
            iFamily = ( iS + 1 ) / 2
            DO iE = 1, nE_G
              iES      = ( iS - 1 ) * nE_G + iE
              RecIters = RecIters + NodeIterCount(iES,iX)
              IF ( NodeError(iES,iX) /= 0 ) THEN
                NodeErrLoc = MAX( NodeErrLoc, NodeError(iES,iX) )
                CYCLE
              END IF
              EnergyTransfer = EnergyTransfer + NodeReductionTerms(iES,1,iX)
              NodeLimFam     = NodeReductionTerms(iES,2,iX)
              IF ( NodeLimFam /= Zero ) THEN
                IF ( iFamily == 1 ) THEN
                  LimF1 = LimF1 + NodeLimFam
                ELSE IF ( iFamily == 2 ) THEN
                  LimF2 = LimF2 + NodeLimFam
                ELSE
                  LimF3 = LimF3 + NodeLimFam
                END IF
                LimM4 = LimM4 + NodeReductionTerms(iES,3,iX)
                LimM5 = LimM5 + NodeReductionTerms(iES,4,iX)
                LimM6 = LimM6 + NodeReductionTerms(iES,5,iX)
                LimM7 = LimM7 + NodeReductionTerms(iES,6,iX)
              END IF
            END DO
          END DO
          WorkCounts(iWork_RecoverySteps,iX) = WorkCounts(iWork_RecoverySteps,iX) + RecIters
          IF ( NodeErrLoc == 0 ) THEN
            dBeta1 = dMatterExchange(4,iX)
            dBeta2 = dMatterExchange(5,iX)
            dBeta3 = dMatterExchange(6,iX)
            dMatterExchange(3,iX)  = EnergyTransfer
            dLim_Cap(1,iX) = LimF1
            dLim_Cap(2,iX) = LimF2
            dLim_Cap(3,iX) = LimF3
            dLim_Cap(4,iX) = LimM4
            dLim_Cap(5,iX) = LimM5
            dLim_Cap(6,iX) = LimM6
            dLim_Cap(7,iX) = LimM7
            E(iX)          = E_old(iX) - EnergyTransfer &
                           + ( V_old(1,iX) * dBeta1 + V_old(2,iX) * dBeta2 + V_old(3,iX) * dBeta3 ) &
                           - Half * ( dBeta1 * dBeta1 + dBeta2 * dBeta2 + dBeta3 * dBeta3 )
          ELSE
            T(iX)              = Zero
            StepPointError(iX) = -NodeErrLoc
          END IF
        END DO

        ! --- Kernel 5b: Lean isolated EOS T(E_old + dE_Step) inversion ---
        ! Reconstructs the independent specific-internal-energy increment dE_Step
        ! directly from dMatterExchange(3:6,iX) and V_old(1:3,iX) rather than
        ! subtracting rounded E(iX) - E_old(iX), preserving sub-ULP increments
        ! when |dE_Step| << |E_old(iX)| in the degenerate core.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, Error, TempGuess, RecT, dBeta1, dBeta2, dBeta3, dE_Step ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, Error, TempGuess, RecT, dBeta1, dBeta2, dBeta3, dE_Step ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 1 .OR. StepPointError(iX) /= 0 ) CYCLE
          dBeta1  = dMatterExchange(4,iX)
          dBeta2  = dMatterExchange(5,iX)
          dBeta3  = dMatterExchange(6,iX)
          dE_Step = -dMatterExchange(3,iX) &
                  + ( V_old(1,iX) * dBeta1 + V_old(2,iX) * dBeta2 + V_old(3,iX) * dBeta3 ) &
                  - Half * ( dBeta1 * dBeta1 + dBeta2 * dBeta2 + dBeta3 * dBeta3 )
          IF ( dE_Step == Zero .AND. Ye(iX) == Ye_old(iX) .AND. Ym(iX) == Ym_old(iX) ) THEN
            T(iX) = T_old(iX)
            CYCLE
          END IF
          TempGuess = StepTempGuess(iX)
          Error     = 0
          CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
            ( D_old(iX), E_old(iX), dE_Step, Ye(iX), Ym(iX), RecT, TempGuess, Error )
          T(iX) = RecT
          IF ( Error /= 0 ) StepPointError(iX) = -Error
        END DO

        ! --- Kernel 5c: Per-point admissibility commit & midpoint halving ---
        ! Packs nPhaseActive (low 20 bits) and nDeferredFallback (high bits,
        ! factor 2**20 = 1048576) into one scalar INT64 reduction.
        PackedPhase = 0_INT64
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, Error, RanKernel4, iFP, RecT, AnyChanged, AnyStepNonZero, &
        !$OMP          StepFrac, NextFrac, CandVal ) &
        !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, UseRawMap, AllowZeroStep, iStepPhase, UseActiveCompact ) &
        !$OMP REDUCTION( +: PackedPhase )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iX, Error, RanKernel4, iFP, RecT, AnyChanged, AnyStepNonZero, &
        !$ACC          StepFrac, NextFrac, CandVal ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseRawMap, AllowZeroStep, iStepPhase, UseActiveCompact ) &
        !$ACC REDUCTION( +: PackedPhase )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) == 6 ) THEN
            PackedPhase = PackedPhase + DeferredFallbackStride
            CYCLE
          END IF
          IF ( iStepPhase == 3 .AND. StepPhaseActive(iX) == 2 &
               .AND. NeedPrimitiveRecovery(iX) == 3 ) THEN
            PackedPhase = PackedPhase + DeferredFallbackStride
            CYCLE
          END IF
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          RanKernel4 = ( StepPointError(iX) <= 0 )
          Error      = ABS( StepPointError(iX) )
          StepFrac   = StepFraction(iX)
          RecT       = T(iX)

          IF ( RanKernel4 ) THEN
            ! Kernel 4 evaluated all radiation coordinates; only the 5 matter
            ! coordinates remain to check when no radiation coordinate moved.
            AnyChanged = ( StepRadiationChanged(iX) /= 0 )
            IF ( .NOT. AnyChanged ) THEN
              IF ( UseRawMap .AND. StepFrac == One ) THEN
                DO iFP = FamilyOffset + 1, nVar_FP
                  IF ( G_FP(iFP,iX) /= U_Base(iFP,iX) ) THEN
                    AnyChanged = .TRUE.
                    EXIT
                  END IF
                END DO
              ELSE
                DO iFP = FamilyOffset + 1, nVar_FP
                  CandVal = U_Base(iFP,iX) + StepFrac * dU_Try(iFP,iX)
                  IF ( CandVal /= U_Base(iFP,iX) ) THEN
                    AnyChanged = .TRUE.
                    EXIT
                  END IF
                END DO
              END IF
            END IF
          ELSE
            AnyChanged = .FALSE.
            IF ( UseRawMap .AND. StepFrac == One ) THEN
              DO iFP = 1, nVar_FP
                IF ( G_FP(iFP,iX) /= U_Base(iFP,iX) ) THEN
                  AnyChanged = .TRUE.
                  EXIT
                END IF
              END DO
            ELSE
              DO iFP = 1, nVar_FP
                CandVal = U_Base(iFP,iX) + StepFrac * dU_Try(iFP,iX)
                IF ( CandVal /= U_Base(iFP,iX) ) THEN
                  AnyChanged = .TRUE.
                  EXIT
                END IF
              END DO
            END IF
          END IF

          IF ( Error == 0 ) THEN
            IF ( AllowZeroStep .AND. NeedPrimitiveRecovery(iX) == 2 ) THEN
              ! Deferred G_FP verification succeeded: record its T_Guess and resume
              ! standard Anderson halving at StepFraction = 0.25 without skipping
              ! intermediate Anderson fractions.
              T_Guess(iX)               = RecT
              StepTempGuess(iX)         = RecT
              HasGuessT(iX)             = .TRUE.
              NeedPrimitiveRecovery(iX) = 0
              StepFraction(iX)          = Half * Half
              StepPointError(iX)        = 0
              PackedPhase               = PackedPhase + 1_INT64
              CYCLE
            END IF
            AnyStepNonZero = .FALSE.
            IF ( ( .NOT. AnyChanged ) .AND. ( .NOT. AllowZeroStep ) ) THEN
              AnyStepNonZero = ( StepRadiationNonZero(iX) /= 0 )
              IF ( .NOT. AnyStepNonZero ) THEN
                DO iFP = FamilyOffset + 1, nVar_FP
                  IF ( dU_Try(iFP,iX) /= Zero ) THEN
                    AnyStepNonZero = .TRUE.
                    EXIT
                  END IF
                END DO
              END IF
            END IF
            IF ( ( .NOT. AnyChanged ) .AND. AnyStepNonZero .AND. .NOT. AllowZeroStep ) THEN
              StepPointError(iX)  = 2
              StepPhaseActive(iX) = -1
            ELSE
              T_Guess(iX)         = RecT
              T(iX)               = RecT
              HasGuessT(iX)       = .TRUE.
              IF ( iStepPhase /= 3 ) NeedPrimitiveRecovery(iX) = 0
              StepPointError(iX)  = 0
              StepPhaseActive(iX) = 2
              IF ( iStepPhase == 3 ) PackedPhase = PackedPhase + DeferredFallbackStride
            END IF
            CYCLE
          END IF

          WorkCounts(iWork_AdmissibilityRejections,iX) = WorkCounts(iWork_AdmissibilityRejections,iX) + 1
          IF ( AllowZeroStep .AND. NeedPrimitiveRecovery(iX) >= 1 ) THEN
            IF ( StepFrac == Zero ) THEN
              StepPhaseActive(iX) = 6
              PackedPhase         = PackedPhase + DeferredFallbackStride
            ELSE IF ( StepFrac < One ) THEN
              ! Anderson failed at both 1.0 and 0.5 on a deferred point: verify G_FP
              ! (StepFrac = 0) once so we either resume Anderson halving at 0.25
              ! (if G_FP is admissible) or enter Phase 3 (if G_FP itself fails).
              NeedPrimitiveRecovery(iX) = 2
              StepFraction(iX)          = Zero
              StepPointError(iX)        = 0
              PackedPhase               = PackedPhase + 1_INT64
            ELSE
              NextFrac = Half * StepFrac
              IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. .NOT. AnyChanged ) THEN
                StepFraction(iX) = Zero
              ELSE
                StepFraction(iX) = NextFrac
              END IF
              StepPointError(iX) = 0
              PackedPhase        = PackedPhase + 1_INT64
            END IF
            CYCLE
          END IF
          NextFrac = Half * StepFrac
          IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. .NOT. AnyChanged ) THEN
            StepPointError(iX)  = MAX( 1, Error )
            StepPhaseActive(iX) = -1
          ELSE
            StepFraction(iX)   = NextFrac
            StepPointError(iX) = 0
            PackedPhase        = PackedPhase + 1_INT64
          END IF
        END DO
        nPhaseActive      = INT( MOD( PackedPhase, DeferredFallbackStride ) )
        nDeferredFallback = INT( PackedPhase / DeferredFallbackStride )
      END DO

      IF ( iStepPhase == 3 .AND. nDeferredFallback > 0 ) THEN
        ! Replace the rejected G_FP history entry with the accepted halved raw-map
        ! iterate and restore U_FP = U_Base so Phase 4 runs Anderson acceleration.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iAct, iX, iFP, HistoryIndex ) FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iAct, iX, iFP, HistoryIndex ) FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseActiveCompact )
#endif
        DO iPointCoord = 1, nPointCoords
          iAct = ( iPointCoord - 1 ) / nVar_FP + 1
          iFP  = iPointCoord - ( iAct - 1 ) * nVar_FP
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( StepPhaseActive(iX) /= 2 .OR. NeedPrimitiveRecovery(iX) /= 3 ) CYCLE
          HistoryIndex              = AndersonHistoryCount(iX)
          G_FP(iFP,iX)              = U_FP(iFP,iX)
          F_FP(iFP,iX)              = U_FP(iFP,iX) - U_Base(iFP,iX)
          GVEC(iFP,HistoryIndex,iX) = G_FP(iFP,iX)
          FVEC(iFP,HistoryIndex,iX) = F_FP(iFP,iX)
          U_FP(iFP,iX)              = U_Base(iFP,iX)
        END DO
      END IF
    END DO

    ! --- Kernel 10: Commit accepted iteration or failure status per point ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX ) FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX ) &
    !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, UseActiveCompact )
#endif
    DO iAct = 1, nLoopPoints
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( PointStatus(iX) /= 1 ) CYCLE
      IF ( StepPointError(iX) /= 0 ) THEN
        StatusCode(iX)  = StepPointError(iX)
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = StepFailReason(iX)
        PointStatus(iX) = -1
        CYCLE
      END IF
      InitEval(iX)                 = .FALSE.
      NeedPrimitiveRecovery(iX)    = 0
      IterCount(iX)                = IterCount(iX) + 1
      WorkCounts(iWork_Updates,iX) = WorkCounts(iWork_Updates,iX) + 1
    END DO
  END SUBROUTINE AdvanceBalancedStep_Range


  ! ===========================================================================
  ! Pure-scalar capped radiation loss (with public array wrapper)
  ! ===========================================================================

  SUBROUTINE ComputeCappedRadiationLoss &
    ( NF_In_Loc, Dnu_Cur, Inu_Cur, P_Cur, Beta, TimeStep, DnuMax, &
      Production, NumberLoss, FluxLoss, ConservedResidual, &
      Dnu_Map_Out, Inu_Map_Out, dDI_Map_Out, Error )
    ! Public array-interface wrapper around ComputeCappedRadiationLoss_Scalar.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: NF_In_Loc(4), Dnu_Cur, Inu_Cur(3), P_Cur(3,3), Beta(3)
    REAL(DP), INTENT(in)  :: TimeStep, DnuMax, Production, NumberLoss, FluxLoss, ConservedResidual(4)
    REAL(DP), INTENT(out) :: Dnu_Map_Out, Inu_Map_Out(3), dDI_Map_Out(4)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: PressDotBeta1, PressDotBeta2, PressDotBeta3

    PressDotBeta1 = P_Cur(1,1) * Beta(1) + P_Cur(1,2) * Beta(2) + P_Cur(1,3) * Beta(3)
    PressDotBeta2 = P_Cur(2,1) * Beta(1) + P_Cur(2,2) * Beta(2) + P_Cur(2,3) * Beta(3)
    PressDotBeta3 = P_Cur(3,1) * Beta(1) + P_Cur(3,2) * Beta(2) + P_Cur(3,3) * Beta(3)
    CALL ComputeCappedRadiationLoss_Scalar &
      ( NF_In_Loc(1), NF_In_Loc(2), NF_In_Loc(3), NF_In_Loc(4), &
        Dnu_Cur, Inu_Cur(1), Inu_Cur(2), Inu_Cur(3), &
        PressDotBeta1, PressDotBeta2, PressDotBeta3, Beta(1), Beta(2), Beta(3), &
        TimeStep, DnuMax, Production, NumberLoss, FluxLoss, &
        ConservedResidual(1), ConservedResidual(2), ConservedResidual(3), ConservedResidual(4), &
        Dnu_Map_Out, Inu_Map_Out(1), Inu_Map_Out(2), Inu_Map_Out(3), &
        dDI_Map_Out(1), dDI_Map_Out(2), dDI_Map_Out(3), dDI_Map_Out(4), Error )
  END SUBROUTINE ComputeCappedRadiationLoss


  SUBROUTINE ComputeCappedRadiationLoss_Scalar &
    ( NF1, NF2, NF3, NF4, Dnu_Cur, I1_Cur, I2_Cur, I3_Cur, &
      PressDotBeta1, PressDotBeta2, PressDotBeta3, CurBeta1, CurBeta2, CurBeta3, TimeStep, DnuMax, &
      Production, NumberLoss, FluxLoss, Res1, Res2, Res3, Res4, &
      Dnu_Map_Out, IMap1, IMap2, IMap3, dDnu_Out, dI1_Out, dI2_Out, dI3_Out, Error )
    ! Frozen-coefficient positive capped-loss update in pure scalars (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: NF1, NF2, NF3, NF4, Dnu_Cur, I1_Cur, I2_Cur, I3_Cur
    REAL(DP), INTENT(in)  :: PressDotBeta1, PressDotBeta2, PressDotBeta3, CurBeta1, CurBeta2, CurBeta3, TimeStep, DnuMax
    REAL(DP), INTENT(in)  :: Production, NumberLoss, FluxLoss, Res1, Res2, Res3, Res4
    REAL(DP), INTENT(out) :: Dnu_Map_Out, IMap1, IMap2, IMap3, dDnu_Out, dI1_Out, dI2_Out, dI3_Out
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iAdjust
    REAL(DP) :: BetaNorm, FluxNorm, VelRel, NumRHS, NumScale, FluxCancelTol
    REAL(DP) :: FluxRHS1, FluxRHS2, FluxRHS3, ImpNumLoss, ImpFluxLoss
    REAL(DP) :: CapFrac, CapFracChg, dDnu, dN_RHS, Margin_Cap, ScaleCone, DenomFlux

    Error       = 1
    Dnu_Map_Out = Zero
    IMap1       = Zero; IMap2   = Zero; IMap3   = Zero
    dDnu_Out    = Zero; dI1_Out = Zero; dI2_Out = Zero; dI3_Out = Zero
    IF ( .NOT. ( TimeStep >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) ) RETURN
    IF ( .NOT. ( Production >= Zero .AND. NumberLoss >= Zero .AND. FluxLoss >= NumberLoss ) ) RETURN
    BetaNorm = ComputeVectorNorm3_Scalar( CurBeta1, CurBeta2, CurBeta3 )
    IF ( .NOT. ( BetaNorm < One ) ) RETURN

    Error    = 2
    FluxNorm = ComputeVectorNorm3_Scalar( NF2, NF3, NF4 )
    IF ( .NOT. ( NF1 >= FluxNorm ) ) RETURN
    FluxNorm = ComputeVectorNorm3_Scalar( I1_Cur, I2_Cur, I3_Cur )
    IF ( .NOT. ( Dnu_Cur >= FluxNorm ) ) RETURN

    VelRel   = One / ( One + BetaNorm )
    NumRHS   = ( One - VelRel ) * Dnu_Cur &
             + VelRel * ( NF1 - ( CurBeta1 * I1_Cur + CurBeta2 * I2_Cur + CurBeta3 * I3_Cur ) + TimeStep * Production )
    NumScale = Dnu_Cur + NF1 + TimeStep * Production
    IF ( NumRHS < Zero .AND. -NumRHS <= NumRHSRoundoffFactor * EPSILON( One ) * NumScale ) NumRHS = Zero
    FluxRHS1    = ( One - VelRel ) * I1_Cur + VelRel * ( NF2 - PressDotBeta1 )
    FluxRHS2    = ( One - VelRel ) * I2_Cur + VelRel * ( NF3 - PressDotBeta2 )
    FluxRHS3    = ( One - VelRel ) * I3_Cur + VelRel * ( NF4 - PressDotBeta3 )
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

    IF ( Dnu_Map_Out > DnuMax ) THEN
      CapFrac = DnuMax / Dnu_Map_Out
    ELSE
      CapFrac = One
    END IF
    DenomFlux = One + ImpFluxLoss * CapFrac
    IMap1     = FluxRHS1 / DenomFlux
    IMap2     = FluxRHS2 / DenomFlux
    IMap3     = FluxRHS3 / DenomFlux
    IF ( .NOT. ( IsFiniteDP( IMap1 ) .AND. IsFiniteDP( IMap2 ) .AND. IsFiniteDP( IMap3 ) ) ) RETURN
    FluxNorm      = ComputeVectorNorm3_Scalar( IMap1, IMap2, IMap3 )
    FluxCancelTol = NumRHSRoundoffFactor * EPSILON( One ) * ( NumScale / DenomFlux )
    IF ( FluxNorm > Dnu_Map_Out ) THEN
      IF ( Dnu_Map_Out == Zero ) THEN
        IF ( FluxNorm <= FluxCancelTol ) THEN
          IMap1    = Zero
          IMap2    = Zero
          IMap3    = Zero
          FluxNorm = Zero
        END IF
      ELSE IF ( FluxNorm - Dnu_Map_Out <= MAX( LightconeRoundoffTolerance * Dnu_Map_Out, FluxCancelTol ) ) THEN
        ScaleCone = SafeDivDP( Dnu_Map_Out, FluxNorm )
        IMap1     = ScaleCone * IMap1
        IMap2     = ScaleCone * IMap2
        IMap3     = ScaleCone * IMap3
        FluxNorm  = ComputeVectorNorm3_Scalar( IMap1, IMap2, IMap3 )
        IF ( FluxNorm > Dnu_Map_Out ) THEN
          DO iAdjust = 1, 3
            IF ( ABS( IMap1 ) > Dnu_Map_Out ) IMap1 = SIGN( Dnu_Map_Out, IMap1 )
            IF ( ABS( IMap2 ) > Dnu_Map_Out ) IMap2 = SIGN( Dnu_Map_Out, IMap2 )
            IF ( ABS( IMap3 ) > Dnu_Map_Out ) IMap3 = SIGN( Dnu_Map_Out, IMap3 )
            FluxNorm = ComputeVectorNorm3_Scalar( IMap1, IMap2, IMap3 )
            IF ( FluxNorm <= Dnu_Map_Out ) EXIT
            ScaleCone = NEAREST( SafeDivDP( Dnu_Map_Out, FluxNorm ), -One )
            IF ( iAdjust >= 2 ) ScaleCone = MIN( ScaleCone, One - 4.0_DP * EPSILON( One ) )
            IF ( ScaleCone >= One ) ScaleCone = NEAREST( One, -One )
            IMap1     = ScaleCone * IMap1
            IMap2     = ScaleCone * IMap2
            IMap3     = ScaleCone * IMap3
            FluxNorm  = ComputeVectorNorm3_Scalar( IMap1, IMap2, IMap3 )
            IF ( FluxNorm <= Dnu_Map_Out ) EXIT
          END DO
        END IF
      END IF
    END IF
    IF ( .NOT. ( Dnu_Map_Out >= FluxNorm ) ) RETURN

    dN_RHS     = -VelRel * Res1
    Margin_Cap = DnuMax - Dnu_Cur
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

    DenomFlux = One + ImpFluxLoss * CapFrac
    dDnu_Out  = dDnu
    dI1_Out   = -VelRel * ( Res2 + TimeStep * FluxLoss * CapFracChg * I1_Cur ) / DenomFlux
    dI2_Out   = -VelRel * ( Res3 + TimeStep * FluxLoss * CapFracChg * I2_Cur ) / DenomFlux
    dI3_Out   = -VelRel * ( Res4 + TimeStep * FluxLoss * CapFracChg * I3_Cur ) / DenomFlux
    IF ( .NOT. ( IsFiniteDP( dDnu_Out ) .AND. IsFiniteDP( dI1_Out ) &
                 .AND. IsFiniteDP( dI2_Out ) .AND. IsFiniteDP( dI3_Out ) ) ) RETURN
    Error = 0
  END SUBROUTINE ComputeCappedRadiationLoss_Scalar


  ! ===========================================================================
  ! Private device helpers for stiff-pair correction & lepton/momentum map
  ! (scalar arguments only; direct module-workspace indexing by iX)
  ! ===========================================================================

  SUBROUTINE ApplyStiffPairCorrection_Range( nStiffPoints, nE_G, nSpecies, nES, dt, DnuMax )
    ! Batched, coalesced GPU/CPU stiff-pair 2x2 / EmAb-free quadratic species
    ! number-moment correction over StiffPairPoints(1:nStiffPoints) (sec:couplednative).
    !
    ! Preconditions (established by Kernel 2a of AdvanceBalancedStep_Range):
    !   - StiffPairPoints(1:nStiffPoints) lists active points with at least one
    !     pair-coupled species group having dt * NumberRelaxation(iES,iX) > 1.
    !   - StiffGroupFlag(1:nGroups(iX),iX) and StiffGroupHasEmAbFlav(1:nGroups(iX),iX)
    !     are populated, and dDnu_Corr(1:nES,iX) == Zero for all listed points.
    !
    ! Parallelization layout (zero barriers, zero local stack arrays):
    !   - SP-1a: per-(iStiff, iES) stride-1 Dnu_Trial/Dnu_Cap/InSterbenz/PairWeight
    !     and weighted reduction term NodeReductionTerms(iES,12,iX).
    !   - SP-1b: per-(iStiff, iFamily) register-sum PointReductionSums(iS1/iS2,iX),
    !     PairWeight normalization, and per-family HaveDir in
    !     PointReductionSums(nSpecies+iFamily,iX).
    !   - SP-2: per-(iStiff, iFamily, iE1) pair contraction with stride-1 iE1 across
    !     TotalPairGain/Loss(iE1,iE2,iFamily,iX) -> NodeReductionTerms(iES_1,1:3,iX).
    !   - SP-3: per-(iStiff, iChiral, iE1) IMD & FlavScat contraction (gated on
    !     nSpecies >= 4 .AND. ChunkHasFlavor) -> NodeReductionTerms(iES_e,4:9,iX).
    !   - SP-4: per-point 2x2 EmAb/Flav solve and EmAb-free Pass-1 NumConst /
    !     MaxChg / dDnu_Trial setup (single kernel with division-free MaxChg guards).
    !   - SP-5: per-(iStiff, iFamily, iE1) EmAb-free Pass-2 LinCurr/QuadCurr
    !     contraction (gated on nEmAbFreePass2 > 0) -> NodeReductionTerms(iES_1,10:11,iX).
    !   - SP-6: per-point EmAb-free quadratic solve storing RootFrac in
    !     StiffGroupNumConst(iGroup,iX).
    !   - SP-7: per-(iStiff, iES) fold EmAb-free RootFrac * dDnu_Trial, apply total
    !     correction to dDnu_Map/Dnu_Map/dDnu_Eq_Map/dF_Map/dNF_Map, and reset
    !     dDnu_Corr(iES,iX) = Zero.
    INTEGER,  INTENT(in) :: nStiffPoints, nE_G, nSpecies, nES
    REAL(DP), INTENT(in) :: dt, DnuMax

    ! Reciprocal of HUGE(One) for division-free overflow guard
    ! BoundDist * InvHuge <= PW_Loc, and normal-range bounds strictly inside
    ! (SQRT(TINY(One)), SQRT(HUGE(One))) so MaxChgGuard * PW_Loc cannot overflow
    ! or underflow to subnormals while preserving exact MIN(MaxChg, BoundDist/PW_Loc).
    REAL(DP), PARAMETER :: InvHuge           = One / HUGE( One )
    REAL(DP), PARAMETER :: SafeMaxChgBound   = 1.0e150_DP
    REAL(DP), PARAMETER :: SafeMinChgBound   = 1.0e-150_DP
    REAL(DP), PARAMETER :: MaxChgGuardFactor = One + Four * EPSILON( One )

    INTEGER  :: nFamilies, nStiffFamTasks, nPairTasks, nFlavTasks, nApplyTasks, nEmAbFreePass2
    INTEGER  :: iStiff, iTask, iTmp, iX, iGroup, iGroup1, iGroup2, iLocal, iS, iES
    INTEGER  :: iFamily, iFamCheck, iChiral, iE1, iE2, iS1, iS2, iES_1, iES_2, iES_e
    INTEGER  :: iFirst, iLast, LocalIndex, iMuonPoint, Error
    LOGICAL  :: HasEmAbFlav, HaveDir, StiffFam, HasFamPair, InSterbenz_1, InSterbenz_2
    REAL(DP) :: Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2
    REAL(DP) :: Dnu_0_1, Dnu_0_2, OneMinusDnu_0_1, OneMinusDnu_0_2
    REAL(DP) :: dDnu_Eq_1, dDnu_Eq_2, PW_1, PW_Loc, dDnu_1, dDnu_2, Sum1, Sum2
    REAL(DP) :: Gain, Loss, Curr, ColCurr, ColPair1, ColPair2, ColFlav1, ColFlav2
    REAL(DP) :: ColLin, ColQuad, LinCurr, QuadCurr
    REAL(DP) :: FamW1, FamW2, SpRes1, SpRes2, ConsSl1, ConsSl2, EmAbSl1, EmAbSl2
    REAL(DP) :: PairSl1, PairSl2, FlavSl1, FlavSl2, BaseSl1, BaseSl2
    REAL(DP) :: ColSc1, ColSc2, BaseFr1, BaseFr2, PairFr1, PairFr2, ScaledDet
    REAL(DP) :: Step1, Step2, StepCur, StepSign, MaxChg, MaxChgGuard, BoundDist, Dnu_New, CorrLoc
    REAL(DP) :: SumCurr, SumPair1, SumPair2, SumFlav
    REAL(DP) :: NumConst, NumLin, NumQuad, Poly_C0, Poly_C1, Poly_C2, Poly_End, RootFrac
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkStiff, nTeamsStiff, nChunkStiffFam, nTeamsStiffFam
#endif

    IF ( nStiffPoints <= 0 ) RETURN
    nFamilies      = nSpecies / 2
    nStiffFamTasks = nStiffPoints * nFamilies
    nPairTasks     = nStiffPoints * nFamilies * nE_G
    nFlavTasks     = nStiffPoints * 2 * nE_G
    nApplyTasks    = nStiffPoints * nES
#if defined(THORNADO_OMP_OL)
    nChunkStiff    = ComputeOMPTeamChunkSize( nStiffPoints )
    nTeamsStiff    = ComputeOMPTeamCount( nStiffPoints, nChunkStiff )
    nChunkStiffFam = ComputeOMPTeamChunkSize( nStiffFamTasks )
    nTeamsStiffFam = ComputeOMPTeamCount( nStiffFamTasks, nChunkStiffFam )
#endif

    ! --- SP-1a: Coalesced per-(iStiff, iES) Dnu_Trial/Dnu_Cap/InSterbenz/PairWeight setup ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iStiff, iES, iX, iS, iGroup, Dnu_1, PW_1 ) &
    !$OMP FIRSTPRIVATE( nApplyTasks, nES, nE_G, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iStiff, iES, iX, iS, iGroup, Dnu_1, PW_1 ) &
    !$ACC FIRSTPRIVATE( nApplyTasks, nES, nE_G, DnuMax )
#endif
    DO iTask = 1, nApplyTasks
      iStiff = ( iTask - 1 ) / nES + 1
      iES    = iTask - ( iStiff - 1 ) * nES
      iX     = StiffPairPoints(iStiff)
      iS     = ( iES - 1 ) / nE_G + 1
      iGroup = SpeciesGroup(iS,iX)
      IF ( iGroup <= 0 ) CYCLE
      IF ( .NOT. StiffGroupFlag(iGroup,iX) ) CYCLE
      Dnu_1             = Dnu_Map(iES,iX)
      Dnu_Trial(iES,iX) = Dnu_1
      Dnu_Cap(iES,iX)   = MIN( DnuMax, Dnu_1 )
      IF ( Dnu_1 <= Zero ) THEN
        dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
      ELSE IF ( Dnu_1 >= DnuMax ) THEN
        dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
      ELSE
        dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX)
      END IF
      InSterbenz(iES,iX) = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
      IF ( Dnu_1 > Zero .AND. Dnu_1 < DnuMax ) THEN
        PW_1 = Dnu_1 * ( DnuMax - Dnu_1 )
      ELSE
        PW_1 = Zero
      END IF
      PairWeight(iES,iX)            = PW_1
      NodeReductionTerms(iES,12,iX) = W2_Node(iES,iX) * dN_dDnu(iES,iX) * PW_1
    END DO

    ! --- SP-1b: Per-(iStiff, iFamily) register reduction & PairWeight normalization ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsStiffFam) DIST_SCHEDULE(STATIC, nChunkStiffFam) &
    !$OMP PRIVATE( iFamily, iStiff, iX, iS1, iS2, iGroup1, iGroup2, iES, Sum1, Sum2, HaveDir ) &
    !$OMP FIRSTPRIVATE( nStiffFamTasks, nFamilies, nE_G, nSpecies )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iFamily, iStiff, iX, iS1, iS2, iGroup1, iGroup2, iES, Sum1, Sum2, HaveDir ) &
    !$ACC FIRSTPRIVATE( nStiffFamTasks, nFamilies, nE_G, nSpecies )
#endif
    DO iTask = 1, nStiffFamTasks
      iFamily = MOD( iTask - 1, nFamilies ) + 1
      iStiff  = ( iTask - 1 ) / nFamilies + 1
      iX      = StiffPairPoints(iStiff)
      iS1     = 2 * iFamily - 1
      iS2     = 2 * iFamily
      iGroup1 = SpeciesGroup(iS1,iX)
      iGroup2 = SpeciesGroup(iS2,iX)
      Sum1    = Zero
      Sum2    = Zero
      IF ( iGroup1 > 0 ) THEN
        IF ( StiffGroupFlag(iGroup1,iX) ) THEN
          DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
            Sum1 = Sum1 + NodeReductionTerms(iES,12,iX)
          END DO
        END IF
      END IF
      IF ( iGroup2 > 0 ) THEN
        IF ( StiffGroupFlag(iGroup2,iX) ) THEN
          DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
            Sum2 = Sum2 + NodeReductionTerms(iES,12,iX)
          END DO
        END IF
      END IF
      PointReductionSums(iS1,iX) = Sum1
      PointReductionSums(iS2,iX) = Sum2

      HaveDir = .FALSE.
      IF ( iGroup1 > 0 ) THEN
        IF ( StiffGroupFlag(iGroup1,iX) ) THEN
          IF ( StiffGroupHasEmAbFlav(iGroup1,iX) ) THEN
            IF ( Sum1 > Zero ) THEN
              DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
                PairWeight(iES,iX) = PairWeight(iES,iX) / Sum1
              END DO
            ELSE
              DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
                PairWeight(iES,iX) = Zero
              END DO
            END IF
          ELSE
            IF ( Sum1 > Zero .AND. Sum2 > Zero ) THEN
              DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
                PairWeight(iES,iX) = PairWeight(iES,iX) / Sum1
                IF ( PairWeight(iES,iX) > Zero ) HaveDir = .TRUE.
              END DO
            ELSE
              DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
                PairWeight(iES,iX) = Zero
              END DO
            END IF
          END IF
        END IF
      END IF
      IF ( iGroup2 > 0 ) THEN
        IF ( StiffGroupFlag(iGroup2,iX) ) THEN
          IF ( StiffGroupHasEmAbFlav(iGroup2,iX) ) THEN
            IF ( Sum2 > Zero ) THEN
              DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
                PairWeight(iES,iX) = PairWeight(iES,iX) / Sum2
              END DO
            ELSE
              DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
                PairWeight(iES,iX) = Zero
              END DO
            END IF
          ELSE
            IF ( Sum2 > Zero .AND. Sum1 > Zero ) THEN
              DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
                PairWeight(iES,iX) = PairWeight(iES,iX) / Sum2
                IF ( PairWeight(iES,iX) > Zero ) HaveDir = .TRUE.
              END DO
            ELSE
              DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
                PairWeight(iES,iX) = Zero
              END DO
            END IF
          END IF
        END IF
      END IF
      PointReductionSums(nSpecies + iFamily,iX) = MERGE( One, Zero, HaveDir )
    END DO

    ! --- SP-2: Coalesced stride-1 iE1 pair contraction over (iStiff, iFamily, iE1) ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iE1, iTmp, iFamily, iFamCheck, iStiff, iX, iS1, iS2, iES_1, iES_2, iGroup, HasEmAbFlav, HaveDir, &
    !$OMP          Dnu_1, OneMinusDnu_1, Dnu_0_1, OneMinusDnu_0_1, dDnu_Eq_1, InSterbenz_1, PW_1, &
    !$OMP          iE2, Gain, Loss, Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2, &
    !$OMP          InSterbenz_2, Curr, ColCurr, ColPair1, ColPair2 ) &
    !$OMP FIRSTPRIVATE( nPairTasks, nE_G, nFamilies, nSpecies )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iE1, iTmp, iFamily, iFamCheck, iStiff, iX, iS1, iS2, iES_1, iES_2, iGroup, HasEmAbFlav, HaveDir, &
    !$ACC          Dnu_1, OneMinusDnu_1, Dnu_0_1, OneMinusDnu_0_1, dDnu_Eq_1, InSterbenz_1, PW_1, &
    !$ACC          iE2, Gain, Loss, Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2, &
    !$ACC          InSterbenz_2, Curr, ColCurr, ColPair1, ColPair2 ) &
    !$ACC FIRSTPRIVATE( nPairTasks, nE_G, nFamilies, nSpecies )
#endif
    DO iTask = 1, nPairTasks
      iE1     = MOD( iTask - 1, nE_G ) + 1
      iTmp    = ( iTask - 1 ) / nE_G
      iFamily = MOD( iTmp, nFamilies ) + 1
      iStiff  = iTmp / nFamilies + 1
      iX      = StiffPairPoints(iStiff)
      IF ( .NOT. HasAnyPair(iX) ) CYCLE
      iS1    = 2 * iFamily - 1
      iGroup = SpeciesGroup(iS1,iX)
      IF ( iGroup <= 0 ) CYCLE
      IF ( .NOT. StiffGroupFlag(iGroup,iX) ) CYCLE
      HasEmAbFlav = StiffGroupHasEmAbFlav(iGroup,iX)
      IF ( .NOT. HasEmAbFlav ) THEN
        HaveDir = .FALSE.
        DO iFamCheck = 1, nFamilies
          IF ( SpeciesGroup(2 * iFamCheck - 1, iX) == iGroup &
               .OR. SpeciesGroup(2 * iFamCheck, iX) == iGroup ) THEN
            IF ( PointReductionSums(nSpecies + iFamCheck, iX) > Zero ) HaveDir = .TRUE.
          END IF
        END DO
        IF ( .NOT. HaveDir ) CYCLE
      END IF

      iS2             = 2 * iFamily
      iES_1           = (iS1 - 1) * nE_G + iE1
      Dnu_1           = Dnu_Cap(iES_1,iX)
      OneMinusDnu_1   = One - Dnu_1
      Dnu_0_1         = Dnu_0_Node(iES_1,iX)
      OneMinusDnu_0_1 = OneMinusDnu_0(iES_1,iX)
      dDnu_Eq_1       = dDnu_Eq_Cap(iES_1,iX)
      InSterbenz_1    = InSterbenz(iES_1,iX)
      PW_1            = PairWeight(iES_1,iX)

      ColCurr  = Zero
      ColPair1 = Zero
      ColPair2 = Zero
      DO iE2 = 1, nE_G
        Gain = TotalPairGain(iE1,iE2,iFamily,iX)
        Loss = TotalPairLoss(iE1,iE2,iFamily,iX)
        IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
        iES_2         = (iS2 - 1) * nE_G + iE2
        Dnu_2         = Dnu_Cap(iES_2,iX)
        OneMinusDnu_2 = One - Dnu_2
        InSterbenz_2  = InSterbenz(iES_2,iX)
        IF ( InSterbenz_1 .AND. InSterbenz_2 ) THEN
          Dnu_0_2         = Dnu_0_Node(iES_2,iX)
          OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
          dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
          Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                 + ( -( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 ) - ( Loss * Dnu_0_1 * dDnu_Eq_2 ) ) ) &
                 + ( Gain * dDnu_Eq_1 * dDnu_Eq_2 - Loss * dDnu_Eq_1 * dDnu_Eq_2 )
        ELSE
          Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
        END IF
        ColCurr = ColCurr + Curr
        IF ( HasEmAbFlav ) THEN
          ColPair1 = ColPair1 + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PW_1
          ColPair2 = ColPair2 + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
        END IF
      END DO
      NodeReductionTerms(iES_1,1,iX) = ColCurr
      NodeReductionTerms(iES_1,2,iX) = ColPair1
      NodeReductionTerms(iES_1,3,iX) = ColPair2
    END DO

    ! --- SP-3: Coalesced stride-1 iE1 IMD & FlavScat contraction (muon flavor runs only) ---
    IF ( nSpecies >= 4 .AND. ChunkHasFlavor ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iE1, iTmp, iChiral, iStiff, iX, iMuonPoint, iES_e, iGroup, iS1, iS2, iES_2, &
      !$OMP          Dnu_1, OneMinusDnu_1, Dnu_0_1, OneMinusDnu_0_1, dDnu_Eq_1, InSterbenz_1, PW_1, &
      !$OMP          iE2, Gain, Loss, Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2, &
      !$OMP          InSterbenz_2, Curr, ColCurr, ColFlav1, ColFlav2 ) &
      !$OMP FIRSTPRIVATE( nFlavTasks, nE_G )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iE1, iTmp, iChiral, iStiff, iX, iMuonPoint, iES_e, iGroup, iS1, iS2, iES_2, &
      !$ACC          Dnu_1, OneMinusDnu_1, Dnu_0_1, OneMinusDnu_0_1, dDnu_Eq_1, InSterbenz_1, PW_1, &
      !$ACC          iE2, Gain, Loss, Dnu_2, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2, &
      !$ACC          InSterbenz_2, Curr, ColCurr, ColFlav1, ColFlav2 ) &
      !$ACC FIRSTPRIVATE( nFlavTasks, nE_G )
#endif
      DO iTask = 1, nFlavTasks
        iE1     = MOD( iTask - 1, nE_G ) + 1
        iTmp    = ( iTask - 1 ) / nE_G
        iChiral = MOD( iTmp, 2 ) + 1
        iStiff  = iTmp / 2 + 1
        iX      = StiffPairPoints(iStiff)
        iGroup  = SpeciesGroup(iChiral,iX)
        IF ( iGroup <= 0 ) CYCLE
        IF ( ( .NOT. StiffGroupFlag(iGroup,iX) ) .OR. ( .NOT. StiffGroupHasEmAbFlav(iGroup,iX) ) ) CYCLE

        iMuonPoint      = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        iS1             = iChiral
        iES_e           = (iS1 - 1) * nE_G + iE1
        Dnu_1           = Dnu_Cap(iES_e,iX)
        OneMinusDnu_1   = One - Dnu_1
        Dnu_0_1         = Dnu_0_Node(iES_e,iX)
        OneMinusDnu_0_1 = OneMinusDnu_0(iES_e,iX)
        dDnu_Eq_1       = dDnu_Eq_Cap(iES_e,iX)
        InSterbenz_1    = InSterbenz(iES_e,iX)
        PW_1            = PairWeight(iES_e,iX)

        IF ( Enabled(iProc_IMD,iX) ) THEN
          iS2      = 5 - iChiral
          ColCurr  = Zero
          ColFlav1 = Zero
          ColFlav2 = Zero
          DO iE2 = 1, nE_G
            Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
            Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            iES_2         = (iS2 - 1) * nE_G + iE2
            Dnu_2         = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2 = One - Dnu_2
            InSterbenz_2  = InSterbenz(iES_2,iX)
            IF ( InSterbenz_1 .AND. InSterbenz_2 ) THEN
              Dnu_0_2         = Dnu_0_Node(iES_2,iX)
              OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
              dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
              Curr = ( ( -( Gain * OneMinusDnu_0_2 * dDnu_Eq_1 ) - ( Loss * Dnu_0_2 * dDnu_Eq_1 ) ) &
                     + ( -( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 ) - ( Loss * Dnu_0_1 * dDnu_Eq_2 ) ) ) &
                     + ( Gain * dDnu_Eq_1 * dDnu_Eq_2 - Loss * dDnu_Eq_1 * dDnu_Eq_2 )
            ELSE
              Curr = ( Gain * OneMinusDnu_1 ) * OneMinusDnu_2 + ( -Loss * Dnu_1 ) * Dnu_2
            END IF
            ColCurr  = ColCurr  + Curr
            ColFlav1 = ColFlav1 + ( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * PW_1
            ColFlav2 = ColFlav2 + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
          END DO
          NodeReductionTerms(iES_e,4,iX) = ColCurr
          NodeReductionTerms(iES_e,5,iX) = ColFlav1
          NodeReductionTerms(iES_e,6,iX) = ColFlav2
        END IF

        IF ( HasAnyFlavScat(iX) ) THEN
          iS2      = iChiral + 2
          ColCurr  = Zero
          ColFlav1 = Zero
          ColFlav2 = Zero
          DO iE2 = 1, nE_G
            Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
            Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
            IF ( Gain == Zero .AND. Loss == Zero ) CYCLE
            iES_2         = (iS2 - 1) * nE_G + iE2
            Dnu_2         = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2 = One - Dnu_2
            InSterbenz_2  = InSterbenz(iES_2,iX)
            IF ( InSterbenz_1 .AND. InSterbenz_2 ) THEN
              Dnu_0_2         = Dnu_0_Node(iES_2,iX)
              OneMinusDnu_0_2 = OneMinusDnu_0(iES_2,iX)
              dDnu_Eq_2       = dDnu_Eq_Cap(iES_2,iX)
              Curr = ( ( Gain * OneMinusDnu_0_1 * dDnu_Eq_2 + Loss * Dnu_0_1 * dDnu_Eq_2 ) &
                     + ( -( Gain * Dnu_0_2 * dDnu_Eq_1 ) - ( Loss * OneMinusDnu_0_2 * dDnu_Eq_1 ) ) ) &
                     + ( -( Gain * dDnu_Eq_1 * dDnu_Eq_2 ) + Loss * dDnu_Eq_1 * dDnu_Eq_2 )
            ELSE
              Curr = ( Gain * Dnu_2 ) * OneMinusDnu_1 + ( -Loss * Dnu_1 ) * OneMinusDnu_2
            END IF
            ColCurr  = ColCurr  + Curr
            ColFlav1 = ColFlav1 + ( Gain * Dnu_2 + Loss * OneMinusDnu_2 ) * PW_1
            ColFlav2 = ColFlav2 + ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * PairWeight(iES_2,iX)
          END DO
          NodeReductionTerms(iES_e,7,iX) = ColCurr
          NodeReductionTerms(iES_e,8,iX) = ColFlav1
          NodeReductionTerms(iES_e,9,iX) = ColFlav2
        END IF
      END DO
    END IF

    ! --- SP-4: Per-point 2x2 EmAb/Flav solve & EmAb-free Pass-1 setup ---
    nEmAbFreePass2 = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsStiff) DIST_SCHEDULE(STATIC, nChunkStiff) &
    !$OMP PRIVATE( iX, iGroup, iFamily, iChiral, iLocal, iS, iS1, iS2, iES, iE1, iES_1, iES_e, &
    !$OMP          iFirst, iLast, LocalIndex, Error, HaveDir, StiffFam, HasFamPair, &
    !$OMP          FamW1, FamW2, SpRes1, SpRes2, ConsSl1, ConsSl2, EmAbSl1, EmAbSl2, &
    !$OMP          PairSl1, PairSl2, FlavSl1, FlavSl2, BaseSl1, BaseSl2, &
    !$OMP          ColSc1, ColSc2, BaseFr1, BaseFr2, PairFr1, PairFr2, ScaledDet, &
    !$OMP          Step1, Step2, StepCur, StepSign, MaxChg, MaxChgGuard, BoundDist, PW_Loc, Dnu_New, dDnu_1, &
    !$OMP          SumCurr, SumPair1, SumPair2, SumFlav, NumConst, NumLin ) &
    !$OMP FIRSTPRIVATE( nStiffPoints, nE_G, nSpecies, nFamilies, dt, DnuMax ) &
    !$OMP REDUCTION( +: nEmAbFreePass2 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, iGroup, iFamily, iChiral, iLocal, iS, iS1, iS2, iES, iE1, iES_1, iES_e, &
    !$ACC          iFirst, iLast, LocalIndex, Error, HaveDir, StiffFam, HasFamPair, &
    !$ACC          FamW1, FamW2, SpRes1, SpRes2, ConsSl1, ConsSl2, EmAbSl1, EmAbSl2, &
    !$ACC          PairSl1, PairSl2, FlavSl1, FlavSl2, BaseSl1, BaseSl2, &
    !$ACC          ColSc1, ColSc2, BaseFr1, BaseFr2, PairFr1, PairFr2, ScaledDet, &
    !$ACC          Step1, Step2, StepCur, StepSign, MaxChg, MaxChgGuard, BoundDist, PW_Loc, Dnu_New, dDnu_1, &
    !$ACC          SumCurr, SumPair1, SumPair2, SumFlav, NumConst, NumLin ) &
    !$ACC FIRSTPRIVATE( nStiffPoints, nE_G, nSpecies, nFamilies, dt, DnuMax ) &
    !$ACC REDUCTION( +: nEmAbFreePass2 )
#endif
    DO iStiff = 1, nStiffPoints
      iX    = StiffPairPoints(iStiff)
      Error = 0
      DO iGroup = 1, nGroups(iX)
        IF ( .NOT. StiffGroupFlag(iGroup,iX) ) CYCLE

        IF ( StiffGroupHasEmAbFlav(iGroup,iX) ) THEN
          DO iFamily = 1, nFamilies
            iS1      = 2 * iFamily - 1
            iS2      = 2 * iFamily
            StiffFam = .FALSE.
            FamW1    = Zero
            FamW2    = Zero
            IF ( SpeciesGroup(iS1,iX) == iGroup ) THEN
              FamW1 = PointReductionSums(iS1,iX)
              DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
                IF ( dt * NumberRelaxation(iES,iX) > One ) THEN
                  StiffFam = .TRUE.
                  EXIT
                END IF
              END DO
            END IF
            IF ( SpeciesGroup(iS2,iX) == iGroup ) THEN
              FamW2 = PointReductionSums(iS2,iX)
              IF ( .NOT. StiffFam ) THEN
                DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
                  IF ( dt * NumberRelaxation(iES,iX) > One ) THEN
                    StiffFam = .TRUE.
                    EXIT
                  END IF
                END DO
              END IF
            END IF
            IF ( .NOT. StiffFam .OR. ( FamW1 <= Zero .AND. FamW2 <= Zero ) ) CYCLE

            SpRes1  = Zero
            SpRes2  = Zero
            ConsSl1 = Zero
            ConsSl2 = Zero
            EmAbSl1 = Zero
            EmAbSl2 = Zero
            PairSl1 = Zero
            PairSl2 = Zero
            FlavSl1 = Zero
            FlavSl2 = Zero
            IF ( SpeciesGroup(iS1,iX) == iGroup ) THEN
              DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
                SpRes1  = SpRes1 + W2_Node(iES,iX) * ( dNF_Map(1,iES,iX) &
                          + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
                ConsSl1 = ConsSl1 + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
                EmAbSl1 = EmAbSl1 + W2_Node(iES,iX) * dt * Chi(iES,iX) * PairWeight(iES,iX)
              END DO
            END IF
            IF ( SpeciesGroup(iS2,iX) == iGroup ) THEN
              DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
                SpRes2  = SpRes2 + W2_Node(iES,iX) * ( dNF_Map(1,iES,iX) &
                          + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
                ConsSl2 = ConsSl2 + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
                EmAbSl2 = EmAbSl2 + W2_Node(iES,iX) * dt * Chi(iES,iX) * PairWeight(iES,iX)
              END DO
            END IF

            HasFamPair = .FALSE.
            IF ( SpeciesGroup(iS1,iX) == iGroup .AND. HasAnyPair(iX) ) THEN
              HasFamPair = .TRUE.
              SumCurr    = Zero
              SumPair1   = Zero
              SumPair2   = Zero
              DO iE1 = 1, nE_G
                iES_1    = (iS1 - 1) * nE_G + iE1
                SumCurr  = SumCurr  + NodeReductionTerms(iES_1,1,iX)
                SumPair1 = SumPair1 + NodeReductionTerms(iES_1,2,iX)
                SumPair2 = SumPair2 + NodeReductionTerms(iES_1,3,iX)
              END DO
              SpRes1  = SpRes1  - dt * SumCurr
              SpRes2  = SpRes2  - dt * SumCurr
              PairSl1 = PairSl1 + dt * SumPair1
              PairSl2 = PairSl2 + dt * SumPair2
            END IF

            IF ( Enabled(iProc_IMD,iX) .AND. nSpecies >= 4 .AND. iFamily <= 2 ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                HasFamPair = .TRUE.
                LocalIndex = MERGE( iChiral, 3 - iChiral, iFamily == 1 )
                SumCurr    = Zero
                SumFlav    = Zero
                DO iE1 = 1, nE_G
                  iES_e   = (iChiral - 1) * nE_G + iE1
                  SumCurr = SumCurr + NodeReductionTerms(iES_e,4,iX)
                  IF ( iFamily == 1 ) THEN
                    SumFlav = SumFlav + NodeReductionTerms(iES_e,5,iX)
                  ELSE
                    SumFlav = SumFlav + NodeReductionTerms(iES_e,6,iX)
                  END IF
                END DO
                IF ( LocalIndex == 1 ) THEN
                  SpRes1  = SpRes1  - dt * SumCurr
                  FlavSl1 = FlavSl1 + dt * SumFlav
                ELSE
                  SpRes2  = SpRes2  - dt * SumCurr
                  FlavSl2 = FlavSl2 + dt * SumFlav
                END IF
              END DO
            END IF
            IF ( .NOT. HasFamPair ) CYCLE

            IF ( iFamily <= 2 .AND. HasAnyFlavScat(iX) ) THEN
              DO iChiral = 1, 2
                IF ( SpeciesGroup(iChiral,iX) /= iGroup ) CYCLE
                SumCurr = Zero
                SumFlav = Zero
                DO iE1 = 1, nE_G
                  iES_e   = (iChiral - 1) * nE_G + iE1
                  SumCurr = SumCurr + NodeReductionTerms(iES_e,7,iX)
                  IF ( iFamily == 1 ) THEN
                    SumFlav = SumFlav + NodeReductionTerms(iES_e,8,iX)
                  ELSE
                    SumFlav = SumFlav + NodeReductionTerms(iES_e,9,iX)
                  END IF
                END DO
                IF ( iChiral == 1 ) THEN
                  IF ( iFamily == 1 ) THEN
                    SpRes1 = SpRes1 - dt * SumCurr
                  ELSE
                    SpRes1 = SpRes1 + dt * SumCurr
                  END IF
                  FlavSl1 = FlavSl1 + dt * SumFlav
                ELSE
                  IF ( iFamily == 1 ) THEN
                    SpRes2 = SpRes2 - dt * SumCurr
                  ELSE
                    SpRes2 = SpRes2 + dt * SumCurr
                  END IF
                  FlavSl2 = FlavSl2 + dt * SumFlav
                END IF
              END DO
            END IF

            IF ( FamW1 <= Zero ) THEN
              BaseSl1 = One
              PairSl1 = Zero
              SpRes1  = Zero
            ELSE
              BaseSl1 = ConsSl1 + EmAbSl1 + FlavSl1
            END IF
            IF ( FamW2 <= Zero ) THEN
              BaseSl2 = One
              PairSl2 = Zero
              SpRes2  = Zero
            ELSE
              BaseSl2 = ConsSl2 + EmAbSl2 + FlavSl2
            END IF

            ColSc1 = BaseSl1 + PairSl1
            ColSc2 = BaseSl2 + PairSl2
            IF ( .NOT. ( IsFiniteDP( ColSc1 ) .AND. IsFiniteDP( ColSc2 ) ) &
                 .OR. ColSc1 <= Zero .OR. ColSc2 <= Zero &
                 .OR. .NOT. ( IsFiniteDP( SpRes1 ) .AND. IsFiniteDP( SpRes2 ) ) ) THEN
              Error = 2
              EXIT
            END IF
            BaseFr1   = SafeDivDP( BaseSl1, ColSc1 )
            BaseFr2   = SafeDivDP( BaseSl2, ColSc2 )
            PairFr1   = SafeDivDP( PairSl1, ColSc1 )
            PairFr2   = SafeDivDP( PairSl2, ColSc2 )
            ScaledDet = BaseFr1 * BaseFr2 + BaseFr1 * PairFr2 + BaseFr2 * PairFr1
            IF ( .NOT. IsFiniteDP( ScaledDet ) .OR. ScaledDet <= Zero ) THEN
              Error = 2
              EXIT
            END IF
            Step1 = SafeDivDP( SafeDivDP( -SpRes1 + PairFr2 * SpRes2, ScaledDet ), ColSc1 )
            Step2 = SafeDivDP( SafeDivDP( -SpRes2 + PairFr1 * SpRes1, ScaledDet ), ColSc2 )
            IF ( .NOT. ( IsFiniteDP( Step1 ) .AND. IsFiniteDP( Step2 ) ) ) THEN
              Error = 2
              EXIT
            END IF

            IF ( FamW1 > Zero .AND. Step1 /= Zero ) THEN
              StepSign    = MERGE( -One, One, Step1 < Zero )
              MaxChg      = ABS( Step1 )
              MaxChgGuard = Zero
              IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
              iFirst      = (iS1 - 1) * nE_G + 1
              iLast       = iS1 * nE_G
              DO iES = iFirst, iLast
                PW_Loc = PairWeight(iES,iX)
                IF ( PW_Loc > Zero ) THEN
                  BoundDist = MERGE( Dnu_Trial(iES,iX), DnuMax - Dnu_Trial(iES,iX), StepSign < Zero )
                  IF ( BoundDist * InvHuge <= PW_Loc ) THEN
                    IF ( MaxChg > SafeMinChgBound .AND. MaxChg < SafeMaxChgBound &
                         .AND. PW_Loc > SafeMinChgBound .AND. PW_Loc < SafeMaxChgBound ) THEN
                      IF ( BoundDist <= MaxChgGuard * PW_Loc ) THEN
                        MaxChg = MIN( MaxChg, BoundDist / PW_Loc )
                        IF ( MaxChg == Zero ) EXIT
                        IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
                      END IF
                    ELSE
                      MaxChg = MIN( MaxChg, BoundDist / PW_Loc )
                      IF ( MaxChg == Zero ) EXIT
                      IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
                    END IF
                  END IF
                END IF
              END DO
              IF ( MaxChg > Zero ) THEN
                StepCur = StepSign * MaxChg
                DO iES = iFirst, iLast
                  PW_Loc = PairWeight(iES,iX)
                  IF ( PW_Loc > Zero ) THEN
                    dDnu_1  = StepCur * PW_Loc
                    Dnu_New = Dnu_Trial(iES,iX) + dDnu_1
                    IF ( Dnu_New <= Zero )   dDnu_1 = -Dnu_Trial(iES,iX)
                    IF ( Dnu_New >= DnuMax ) dDnu_1 = DnuMax - Dnu_Trial(iES,iX)
                    dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_1
                  END IF
                END DO
              END IF
            END IF
            IF ( FamW2 > Zero .AND. Step2 /= Zero ) THEN
              StepSign    = MERGE( -One, One, Step2 < Zero )
              MaxChg      = ABS( Step2 )
              MaxChgGuard = Zero
              IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
              iFirst      = (iS2 - 1) * nE_G + 1
              iLast       = iS2 * nE_G
              DO iES = iFirst, iLast
                PW_Loc = PairWeight(iES,iX)
                IF ( PW_Loc > Zero ) THEN
                  BoundDist = MERGE( Dnu_Trial(iES,iX), DnuMax - Dnu_Trial(iES,iX), StepSign < Zero )
                  IF ( BoundDist * InvHuge <= PW_Loc ) THEN
                    IF ( MaxChg > SafeMinChgBound .AND. MaxChg < SafeMaxChgBound &
                         .AND. PW_Loc > SafeMinChgBound .AND. PW_Loc < SafeMaxChgBound ) THEN
                      IF ( BoundDist <= MaxChgGuard * PW_Loc ) THEN
                        MaxChg = MIN( MaxChg, BoundDist / PW_Loc )
                        IF ( MaxChg == Zero ) EXIT
                        IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
                      END IF
                    ELSE
                      MaxChg = MIN( MaxChg, BoundDist / PW_Loc )
                      IF ( MaxChg == Zero ) EXIT
                      IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
                    END IF
                  END IF
                END IF
              END DO
              IF ( MaxChg > Zero ) THEN
                StepCur = StepSign * MaxChg
                DO iES = iFirst, iLast
                  PW_Loc = PairWeight(iES,iX)
                  IF ( PW_Loc > Zero ) THEN
                    dDnu_1  = StepCur * PW_Loc
                    Dnu_New = Dnu_Trial(iES,iX) + dDnu_1
                    IF ( Dnu_New <= Zero )   dDnu_1 = -Dnu_Trial(iES,iX)
                    IF ( Dnu_New >= DnuMax ) dDnu_1 = DnuMax - Dnu_Trial(iES,iX)
                    dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_1
                  END IF
                END DO
              END IF
            END IF
          END DO
          IF ( Error /= 0 ) EXIT
          CYCLE
        END IF

        ! EmAb-free, flavor-free group: fold per-family HaveDir from SP-1b and run Pass-1 setup
        HaveDir = .FALSE.
        DO iFamily = 1, nFamilies
          IF ( SpeciesGroup(2 * iFamily - 1, iX) == iGroup &
               .OR. SpeciesGroup(2 * iFamily, iX) == iGroup ) THEN
            IF ( PointReductionSums(nSpecies + iFamily, iX) > Zero ) HaveDir = .TRUE.
          END IF
        END DO
        StiffGroupHaveDir(iGroup,iX) = HaveDir
        IF ( .NOT. HaveDir ) CYCLE

        NumConst = Zero
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            NumConst = NumConst + W2_Node(iES,iX) &
              * ( dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                  + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
          END DO
        END DO
        IF ( HasAnyPair(iX) ) THEN
          DO iFamily = 1, nFamilies
            iS1 = 2 * iFamily - 1
            IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
            SumCurr = Zero
            DO iE1 = 1, nE_G
              SumCurr = SumCurr + NodeReductionTerms((iS1 - 1) * nE_G + iE1, 1, iX)
            END DO
            NumConst = NumConst - Two * dt * SumCurr
          END DO
        END IF
        IF ( NumConst == Zero ) THEN
          StiffGroupHaveDir(iGroup,iX) = .FALSE.
          CYCLE
        END IF

        StepSign    = MERGE( -One, One, NumConst > Zero )
        MaxChg      = HUGE( One )
        MaxChgGuard = Zero
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            PW_Loc = PairWeight(iES,iX)
            IF ( PW_Loc > Zero ) THEN
              BoundDist = MERGE( Dnu_Trial(iES,iX), DnuMax - Dnu_Trial(iES,iX), StepSign < Zero )
              IF ( BoundDist * InvHuge <= PW_Loc ) THEN
                IF ( MaxChg > SafeMinChgBound .AND. MaxChg < SafeMaxChgBound &
                     .AND. PW_Loc > SafeMinChgBound .AND. PW_Loc < SafeMaxChgBound ) THEN
                  IF ( BoundDist <= MaxChgGuard * PW_Loc ) THEN
                    MaxChg = MIN( MaxChg, BoundDist / PW_Loc )
                    IF ( MaxChg == Zero ) EXIT
                    IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
                  END IF
                ELSE
                  MaxChg = MIN( MaxChg, BoundDist / PW_Loc )
                  IF ( MaxChg == Zero ) EXIT
                  IF ( MaxChg < SafeMaxChgBound ) MaxChgGuard = MaxChg * MaxChgGuardFactor
                END IF
              END IF
            END IF
          END DO
          IF ( MaxChg == Zero ) EXIT
        END DO
        IF ( MaxChg == HUGE( One ) .OR. MaxChg == Zero ) THEN
          StiffGroupHaveDir(iGroup,iX) = .FALSE.
          CYCLE
        END IF

        NumLin = Zero
        DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
          iS = GroupSpecies(iLocal, iGroup, iX)
          DO iES = (iS - 1) * nE_G + 1, iS * nE_G
            dDnu_Trial(iES,iX) = StepSign * MaxChg * PairWeight(iES,iX)
            NumLin = NumLin + W2_Node(iES,iX) * ( dN_dDnu(iES,iX) + dt * Chi(iES,iX) ) &
              * dDnu_Trial(iES,iX)
          END DO
        END DO

        StiffGroupNumConst(iGroup,iX) = NumConst
        StiffGroupNumLin(iGroup,iX)   = NumLin
        StiffGroupStepSign(iGroup,iX) = StepSign
        nEmAbFreePass2                = nEmAbFreePass2 + 1
      END DO

      IF ( Error /= 0 ) THEN
        WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
        StatusCode(iX)          = Error
        StageCode(iX)           = iStage_BalancedStage
        ReasonCode(iX)          = iReason_NumberMomentCorrection
        PointStatus(iX)         = -1
        StepPhaseActive(iX)     = 0
        StiffGroupHaveDir(:,iX) = .FALSE.
      END IF
    END DO

    ! --- SP-5 & SP-6: Coalesced EmAb-free Pass-2 quadratic pair contraction & solve ---
    IF ( nEmAbFreePass2 > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iE1, iTmp, iFamily, iStiff, iX, iS1, iS2, iES_1, iES_2, iGroup, &
      !$OMP          Dnu_1, OneMinusDnu_1, dDnu_1, iE2, Gain, Loss, Dnu_2, OneMinusDnu_2, &
      !$OMP          dDnu_2, LinCurr, QuadCurr, ColLin, ColQuad ) &
      !$OMP FIRSTPRIVATE( nPairTasks, nE_G, nFamilies )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iE1, iTmp, iFamily, iStiff, iX, iS1, iS2, iES_1, iES_2, iGroup, &
      !$ACC          Dnu_1, OneMinusDnu_1, dDnu_1, iE2, Gain, Loss, Dnu_2, OneMinusDnu_2, &
      !$ACC          dDnu_2, LinCurr, QuadCurr, ColLin, ColQuad ) &
      !$ACC FIRSTPRIVATE( nPairTasks, nE_G, nFamilies )
#endif
      DO iTask = 1, nPairTasks
        iE1     = MOD( iTask - 1, nE_G ) + 1
        iTmp    = ( iTask - 1 ) / nE_G
        iFamily = MOD( iTmp, nFamilies ) + 1
        iStiff  = iTmp / nFamilies + 1
        iX      = StiffPairPoints(iStiff)
        IF ( StepPhaseActive(iX) /= 1 .OR. .NOT. HasAnyPair(iX) ) CYCLE
        iS1    = 2 * iFamily - 1
        iGroup = SpeciesGroup(iS1,iX)
        IF ( iGroup <= 0 ) CYCLE
        IF ( ( .NOT. StiffGroupFlag(iGroup,iX) ) .OR. StiffGroupHasEmAbFlav(iGroup,iX) &
             .OR. ( .NOT. StiffGroupHaveDir(iGroup,iX) ) ) CYCLE

        iS2           = 2 * iFamily
        iES_1         = (iS1 - 1) * nE_G + iE1
        Dnu_1         = Dnu_Cap(iES_1,iX)
        OneMinusDnu_1 = One - Dnu_1
        dDnu_1        = dDnu_Trial(iES_1,iX)
        ColLin        = Zero
        ColQuad       = Zero
        DO iE2 = 1, nE_G
          Gain          = TotalPairGain(iE1,iE2,iFamily,iX)
          Loss          = TotalPairLoss(iE1,iE2,iFamily,iX)
          iES_2         = (iS2 - 1) * nE_G + iE2
          Dnu_2         = Dnu_Cap(iES_2,iX)
          OneMinusDnu_2 = One - Dnu_2
          dDnu_2        = dDnu_Trial(iES_2,iX)
          LinCurr       = -( Gain * OneMinusDnu_2 + Loss * Dnu_2 ) * dDnu_1 &
                          - ( Gain * OneMinusDnu_1 + Loss * Dnu_1 ) * dDnu_2
          QuadCurr      = ( Gain - Loss ) * dDnu_1 * dDnu_2
          ColLin        = ColLin  + LinCurr
          ColQuad       = ColQuad + QuadCurr
        END DO
        NodeReductionTerms(iES_1,10,iX) = ColLin
        NodeReductionTerms(iES_1,11,iX) = ColQuad
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsStiff) DIST_SCHEDULE(STATIC, nChunkStiff) &
      !$OMP PRIVATE( iX, iGroup, iFamily, iS1, iE1, iES_1, Error, &
      !$OMP          NumConst, NumLin, NumQuad, StepSign, SumPair1, SumPair2, &
      !$OMP          Poly_C0, Poly_C1, Poly_C2, Poly_End, RootFrac ) &
      !$OMP FIRSTPRIVATE( nStiffPoints, nE_G, nFamilies, dt )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iGroup, iFamily, iS1, iE1, iES_1, Error, &
      !$ACC          NumConst, NumLin, NumQuad, StepSign, SumPair1, SumPair2, &
      !$ACC          Poly_C0, Poly_C1, Poly_C2, Poly_End, RootFrac ) &
      !$ACC FIRSTPRIVATE( nStiffPoints, nE_G, nFamilies, dt )
#endif
      DO iStiff = 1, nStiffPoints
        iX = StiffPairPoints(iStiff)
        IF ( StepPhaseActive(iX) /= 1 ) CYCLE
        Error = 0
        DO iGroup = 1, nGroups(iX)
          IF ( ( .NOT. StiffGroupFlag(iGroup,iX) ) .OR. StiffGroupHasEmAbFlav(iGroup,iX) &
               .OR. ( .NOT. StiffGroupHaveDir(iGroup,iX) ) ) CYCLE
          NumConst = StiffGroupNumConst(iGroup,iX)
          NumLin   = StiffGroupNumLin(iGroup,iX)
          StepSign = StiffGroupStepSign(iGroup,iX)
          NumQuad  = Zero
          IF ( HasAnyPair(iX) ) THEN
            DO iFamily = 1, nFamilies
              iS1 = 2 * iFamily - 1
              IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
              SumPair1 = Zero
              SumPair2 = Zero
              DO iE1 = 1, nE_G
                iES_1    = (iS1 - 1) * nE_G + iE1
                SumPair1 = SumPair1 + NodeReductionTerms(iES_1,10,iX)
                SumPair2 = SumPair2 + NodeReductionTerms(iES_1,11,iX)
              END DO
              NumLin  = NumLin  - Two * dt * SumPair1
              NumQuad = NumQuad - Two * dt * SumPair2
            END DO
          END IF

          Poly_C0 = StepSign * NumConst
          Poly_C1 = StepSign * NumLin
          Poly_C2 = StepSign * NumQuad
          IF ( .NOT. ( IsFiniteDP( Poly_C0 ) .AND. IsFiniteDP( Poly_C1 ) .AND. IsFiniteDP( Poly_C2 ) ) &
               .OR. Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
            Error = 2
            EXIT
          END IF
          Poly_End = Poly_C0 + Poly_C1 + Poly_C2
          RootFrac = One
          IF ( Poly_End > Zero ) THEN
            CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
            IF ( Error /= 0 ) EXIT
          END IF
          ! Store RootFrac in StiffGroupNumConst(iGroup,iX) (dead after SP-6)
          ! so SP-7 applies the EmAb-free scaling in parallel across all (iStiff, iES).
          StiffGroupNumConst(iGroup,iX) = RootFrac
        END DO

        IF ( Error /= 0 ) THEN
          WorkCounts(iWork_ConservedMapSolves,iX) = WorkCounts(iWork_ConservedMapSolves,iX) + 1
          StatusCode(iX)      = Error
          StageCode(iX)       = iStage_BalancedStage
          ReasonCode(iX)      = iReason_NumberMomentCorrection
          PointStatus(iX)     = -1
          StepPhaseActive(iX) = 0
        END IF
      END DO
    END IF

    ! --- SP-7: Parallel per-(iStiff, iES) fold EmAb-free RootFrac, apply & reset dDnu_Corr ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iStiff, iES, iX, iS, iGroup, dDnu_1, Dnu_New, CorrLoc ) &
    !$OMP FIRSTPRIVATE( nApplyTasks, nES, nE_G, nEmAbFreePass2, DnuMax )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iStiff, iES, iX, iS, iGroup, dDnu_1, Dnu_New, CorrLoc ) &
    !$ACC FIRSTPRIVATE( nApplyTasks, nES, nE_G, nEmAbFreePass2, DnuMax )
#endif
    DO iTask = 1, nApplyTasks
      iStiff = ( iTask - 1 ) / nES + 1
      iES    = iTask - ( iStiff - 1 ) * nES
      iX     = StiffPairPoints(iStiff)
      IF ( StepPhaseActive(iX) /= 1 ) CYCLE
      CorrLoc = dDnu_Corr(iES,iX)
      IF ( nEmAbFreePass2 > 0 ) THEN
        iS     = ( iES - 1 ) / nE_G + 1
        iGroup = SpeciesGroup(iS,iX)
        IF ( iGroup > 0 ) THEN
          IF ( StiffGroupFlag(iGroup,iX) .AND. ( .NOT. StiffGroupHasEmAbFlav(iGroup,iX) ) &
               .AND. StiffGroupHaveDir(iGroup,iX) ) THEN
            dDnu_1 = StiffGroupNumConst(iGroup,iX) * dDnu_Trial(iES,iX)
            IF ( PairWeight(iES,iX) > Zero ) THEN
              Dnu_New = Dnu_Trial(iES,iX) + dDnu_1
              IF ( Dnu_New <= Zero )   dDnu_1 = -Dnu_Trial(iES,iX)
              IF ( Dnu_New >= DnuMax ) dDnu_1 = DnuMax - Dnu_Trial(iES,iX)
            END IF
            CorrLoc = CorrLoc + dDnu_1
          END IF
        END IF
      END IF
      IF ( CorrLoc == Zero ) CYCLE
      dDnu_Map(iES,iX)    = dDnu_Map(iES,iX)    + CorrLoc
      Dnu_Map(iES,iX)     = Dnu_Map(iES,iX)     + CorrLoc
      dDnu_Eq_Map(iES,iX) = dDnu_Eq_Map(iES,iX) + CorrLoc
      dF_Map(1,iES,iX)    = dF_Map(1,iES,iX)    + dNF_dDnu(2,iES,iX) * CorrLoc
      dF_Map(2,iES,iX)    = dF_Map(2,iES,iX)    + dNF_dDnu(3,iES,iX) * CorrLoc
      dF_Map(3,iES,iX)    = dF_Map(3,iES,iX)    + dNF_dDnu(4,iES,iX) * CorrLoc
      dNF_Map(1,iES,iX)   = dNF_Map(1,iES,iX)   + dNF_dDnu(1,iES,iX) * CorrLoc
      dNF_Map(2,iES,iX)   = dNF_Map(2,iES,iX)   + dNF_dDnu(2,iES,iX) * CorrLoc
      dNF_Map(3,iES,iX)   = dNF_Map(3,iES,iX)   + dNF_dDnu(3,iES,iX) * CorrLoc
      dNF_Map(4,iES,iX)   = dNF_Map(4,iES,iX)   + dNF_dDnu(4,iES,iX) * CorrLoc
      IF ( Dnu_Map(iES,iX) == Zero ) THEN
        dDnu_Map(iES,iX)  = -DI_Uncapped(1,iES,iX)
        dNF_Map(1,iES,iX) = -NF_In(1,iES,iX)
        dNF_Map(2,iES,iX) = -NF_In(2,iES,iX)
        dNF_Map(3,iES,iX) = -NF_In(3,iES,iX)
        dNF_Map(4,iES,iX) = -NF_In(4,iES,iX)
        dF_Map(1,iES,iX)  = dNF_Map(2,iES,iX) - dNF(2,iES,iX)
        dF_Map(2,iES,iX)  = dNF_Map(3,iES,iX) - dNF(3,iES,iX)
        dF_Map(3,iES,iX)  = dNF_Map(4,iES,iX) - dNF(4,iES,iX)
      END IF
      dDnu_Corr(iES,iX) = Zero
    END DO
  END SUBROUTINE ApplyStiffPairCorrection_Range


  SUBROUTINE ApplyStiffPairCorrection_Point( iX, nE_G, nSpecies, nES, dt, DnuMax, Error )
    ! Bounded stiff-pair 2x2 / EmAb-free quadratic species number-moment
    ! correction for a single spatial point iX (sec:couplednative).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, nE_G, nSpecies, nES
    REAL(DP), INTENT(in)  :: dt, DnuMax
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iGroup, iLocal, iS, iES, iFamily, iChiral, iChannel, iE1, iE2
    INTEGER  :: iS1, iS2, iES_1, iES_2, iFirst, iLast, LocalIndex, iMuonPoint
    LOGICAL  :: AnyStiffPair, StiffLoss, HasEmAb, HasFlav, StiffFam, HasFamPair, HaveDir, InSterbenz_2
    REAL(DP) :: FamW1, FamW2, SpRes1, SpRes2, ConsSl1, ConsSl2, EmAbSl1, EmAbSl2
    REAL(DP) :: PairSl1, PairSl2, FlavSl1, FlavSl2, BaseSl1, BaseSl2
    REAL(DP) :: ColSc1, ColSc2, BaseFr1, BaseFr2, PairFr1, PairFr2, ScaledDet, Step1, Step2, StepCur
    REAL(DP) :: Gain, Loss, Curr, LinCurr, QuadCurr, SumCurr, SumPair1, SumPair2, SumFlav
    REAL(DP) :: Dnu_1, Dnu_2, OneMinusDnu_1, OneMinusDnu_2, Dnu_0_2, OneMinusDnu_0_2, dDnu_Eq_2
    REAL(DP) :: dDnu_1, dDnu_2, StepSign, MaxChg, BoundDist, Dnu_New, CorrLoc
    REAL(DP) :: NumConst, NumLin, NumQuad, Poly_C0, Poly_C1, Poly_C2, Poly_End, RootFrac

    Error        = 0
    AnyStiffPair = .FALSE.
    DO iGroup = 1, nGroups(iX)
      IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
      DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
        iS = GroupSpecies(iLocal, iGroup, iX)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          IF ( dt * NumberRelaxation(iES,iX) > One ) THEN
            AnyStiffPair = .TRUE.
            EXIT
          END IF
        END DO
        IF ( AnyStiffPair ) EXIT
      END DO
      IF ( AnyStiffPair ) EXIT
    END DO
    IF ( .NOT. AnyStiffPair ) RETURN

    iMuonPoint = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
    DO iGroup = 1, nGroups(iX)
      IF ( .NOT. GroupHasPair(iGroup,iX) ) CYCLE
      StiffLoss = .FALSE.
      HasEmAb   = .FALSE.
      HasFlav   = GroupHasFlavor(iGroup,iX)

      DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
        iS = GroupSpecies(iLocal, iGroup, iX)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          IF ( dt * NumberRelaxation(iES,iX) > One ) StiffLoss = .TRUE.
          IF ( Chi(iES,iX) > Zero ) HasEmAb = .TRUE.
        END DO
      END DO
      IF ( .NOT. StiffLoss ) CYCLE

      DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
        iS = GroupSpecies(iLocal, iGroup, iX)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          Dnu_Trial(iES,iX)    = Dnu_Map(iES,iX) + dDnu_Corr(iES,iX)
          Dnu_Cap(iES,iX)     = MIN( DnuMax, Dnu_Trial(iES,iX) )
          dDnu_Eq_Cap(iES,iX) = dDnu_Eq_Map(iES,iX) + dDnu_Corr(iES,iX)
          IF ( Dnu_Trial(iES,iX) <= Zero )   dDnu_Eq_Cap(iES,iX) = -Dnu_0_Node(iES,iX)
          IF ( Dnu_Trial(iES,iX) >= DnuMax ) dDnu_Eq_Cap(iES,iX) = DnuMax - Dnu_0_Node(iES,iX)
          InSterbenz(iES,iX)  = InSterbenzInterval( Dnu_Cap(iES,iX), Dnu_0_Node(iES,iX) )
        END DO
      END DO

      IF ( HasEmAb .OR. HasFlav ) THEN
        DO iFamily = 1, nSpecies / 2
          iS1      = 2 * iFamily - 1
          iS2      = 2 * iFamily
          StiffFam = .FALSE.
          FamW1    = Zero
          FamW2    = Zero
          IF ( SpeciesGroup(iS1,iX) == iGroup ) THEN
            DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
              IF ( dt * NumberRelaxation(iES,iX) > One ) StiffFam = .TRUE.
              PairWeight(iES,iX) = Zero
              IF ( Dnu_Trial(iES,iX) > Zero .AND. Dnu_Trial(iES,iX) < DnuMax ) &
                PairWeight(iES,iX) = Dnu_Trial(iES,iX) * ( DnuMax - Dnu_Trial(iES,iX) )
              FamW1 = FamW1 + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
            END DO
          END IF
          IF ( SpeciesGroup(iS2,iX) == iGroup ) THEN
            DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
              IF ( dt * NumberRelaxation(iES,iX) > One ) StiffFam = .TRUE.
              PairWeight(iES,iX) = Zero
              IF ( Dnu_Trial(iES,iX) > Zero .AND. Dnu_Trial(iES,iX) < DnuMax ) &
                PairWeight(iES,iX) = Dnu_Trial(iES,iX) * ( DnuMax - Dnu_Trial(iES,iX) )
              FamW2 = FamW2 + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
            END DO
          END IF
          IF ( .NOT. StiffFam .OR. ( FamW1 <= Zero .AND. FamW2 <= Zero ) ) CYCLE

          SpRes1  = Zero; SpRes2  = Zero
          ConsSl1 = Zero; ConsSl2 = Zero
          EmAbSl1 = Zero; EmAbSl2 = Zero
          PairSl1 = Zero; PairSl2 = Zero
          FlavSl1 = Zero; FlavSl2 = Zero
          IF ( SpeciesGroup(iS1,iX) == iGroup ) THEN
            DO iES = (iS1 - 1) * nE_G + 1, iS1 * nE_G
              IF ( FamW1 > Zero ) THEN
                PairWeight(iES,iX) = PairWeight(iES,iX) / FamW1
              ELSE
                PairWeight(iES,iX) = Zero
              END IF
              SpRes1  = SpRes1 + W2_Node(iES,iX) * ( dNF_Map(1,iES,iX) &
                        + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
              ConsSl1 = ConsSl1 + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
              EmAbSl1 = EmAbSl1 + W2_Node(iES,iX) * dt * Chi(iES,iX) * PairWeight(iES,iX)
            END DO
          END IF
          IF ( SpeciesGroup(iS2,iX) == iGroup ) THEN
            DO iES = (iS2 - 1) * nE_G + 1, iS2 * nE_G
              IF ( FamW2 > Zero ) THEN
                PairWeight(iES,iX) = PairWeight(iES,iX) / FamW2
              ELSE
                PairWeight(iES,iX) = Zero
              END IF
              SpRes2  = SpRes2 + W2_Node(iES,iX) * ( dNF_Map(1,iES,iX) &
                        + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
              ConsSl2 = ConsSl2 + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
              EmAbSl2 = EmAbSl2 + W2_Node(iES,iX) * dt * Chi(iES,iX) * PairWeight(iES,iX)
            END DO
          END IF

          HasFamPair = .FALSE.
          IF ( SpeciesGroup(iS1,iX) == iGroup .AND. HasAnyPair(iX) ) THEN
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
            SpRes1  = SpRes1  - dt * SumCurr
            SpRes2  = SpRes2  - dt * SumCurr
            PairSl1 = PairSl1 + dt * SumPair1
            PairSl2 = PairSl2 + dt * SumPair2
          END IF

          IF ( Enabled(iProc_IMD,iX) .AND. nSpecies >= 4 .AND. iFamily <= 2 ) THEN
            DO iChiral = 1, 2
              iS1 = iChiral
              iS2 = 5 - iChiral
              IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
              HasFamPair = .TRUE.
              LocalIndex = MERGE( iChiral, 3 - iChiral, iFamily == 1 )
              SumCurr    = Zero
              SumFlav    = Zero
              DO iE2 = 1, nE_G
                DO iE1 = 1, nE_G
                  Gain = FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
                  Loss = FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint)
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
              IF ( LocalIndex == 1 ) THEN
                SpRes1  = SpRes1  - dt * SumCurr
                FlavSl1 = FlavSl1 + dt * SumFlav
              ELSE
                SpRes2  = SpRes2  - dt * SumCurr
                FlavSl2 = FlavSl2 + dt * SumFlav
              END IF
            END DO
          END IF
          IF ( .NOT. HasFamPair ) CYCLE

          IF ( iFamily <= 2 .AND. HasAnyFlavScat(iX) ) THEN
            DO iChiral = 1, 2
              iS1 = iChiral
              iS2 = iChiral + 2
              IF ( SpeciesGroup(iS1,iX) /= iGroup ) CYCLE
              SumCurr = Zero
              SumFlav = Zero
              DO iE2 = 1, nE_G
                DO iE1 = 1, nE_G
                  Gain = TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint)
                  Loss = TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint)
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
              IF ( iChiral == 1 ) THEN
                IF ( iFamily == 1 ) THEN
                  SpRes1 = SpRes1 - dt * SumCurr
                ELSE
                  SpRes1 = SpRes1 + dt * SumCurr
                END IF
                FlavSl1 = FlavSl1 + dt * SumFlav
              ELSE
                IF ( iFamily == 1 ) THEN
                  SpRes2 = SpRes2 - dt * SumCurr
                ELSE
                  SpRes2 = SpRes2 + dt * SumCurr
                END IF
                FlavSl2 = FlavSl2 + dt * SumFlav
              END IF
            END DO
          END IF

          IF ( FamW1 <= Zero ) THEN
            BaseSl1 = One; PairSl1 = Zero; SpRes1 = Zero
          ELSE
            BaseSl1 = ConsSl1 + EmAbSl1 + FlavSl1
          END IF
          IF ( FamW2 <= Zero ) THEN
            BaseSl2 = One; PairSl2 = Zero; SpRes2 = Zero
          ELSE
            BaseSl2 = ConsSl2 + EmAbSl2 + FlavSl2
          END IF

          ColSc1 = BaseSl1 + PairSl1
          ColSc2 = BaseSl2 + PairSl2
          IF ( .NOT. ( IsFiniteDP( ColSc1 ) .AND. IsFiniteDP( ColSc2 ) ) &
               .OR. ColSc1 <= Zero .OR. ColSc2 <= Zero &
               .OR. .NOT. ( IsFiniteDP( SpRes1 ) .AND. IsFiniteDP( SpRes2 ) ) ) THEN
            Error = 2
            RETURN
          END IF
          BaseFr1   = SafeDivDP( BaseSl1, ColSc1 )
          BaseFr2   = SafeDivDP( BaseSl2, ColSc2 )
          PairFr1   = SafeDivDP( PairSl1, ColSc1 )
          PairFr2   = SafeDivDP( PairSl2, ColSc2 )
          ScaledDet = BaseFr1 * BaseFr2 + BaseFr1 * PairFr2 + BaseFr2 * PairFr1
          IF ( .NOT. IsFiniteDP( ScaledDet ) .OR. ScaledDet <= Zero ) THEN
            Error = 2
            RETURN
          END IF
          Step1 = SafeDivDP( SafeDivDP( -SpRes1 + PairFr2 * SpRes2, ScaledDet ), ColSc1 )
          Step2 = SafeDivDP( SafeDivDP( -SpRes2 + PairFr1 * SpRes1, ScaledDet ), ColSc2 )
          IF ( .NOT. ( IsFiniteDP( Step1 ) .AND. IsFiniteDP( Step2 ) ) ) THEN
            Error = 2
            RETURN
          END IF

          iS1 = 2 * iFamily - 1
          iS2 = 2 * iFamily
          IF ( FamW1 > Zero .AND. Step1 /= Zero ) THEN
            StepSign = MERGE( -One, One, Step1 < Zero )
            MaxChg   = ABS( Step1 )
            iFirst   = (iS1 - 1) * nE_G + 1
            iLast    = iS1 * nE_G
            DO iES = iFirst, iLast
              IF ( PairWeight(iES,iX) > Zero ) THEN
                BoundDist = MERGE( Dnu_Trial(iES,iX), DnuMax - Dnu_Trial(iES,iX), StepSign < Zero )
                IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                  MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
              END IF
            END DO
            IF ( MaxChg > Zero ) THEN
              StepCur = StepSign * MaxChg
              DO iES = iFirst, iLast
                IF ( PairWeight(iES,iX) > Zero ) THEN
                  dDnu_Trial(iES,iX) = StepCur * PairWeight(iES,iX)
                  Dnu_New = Dnu_Trial(iES,iX) + dDnu_Trial(iES,iX)
                  IF ( Dnu_New <= Zero )   dDnu_Trial(iES,iX) = -Dnu_Trial(iES,iX)
                  IF ( Dnu_New >= DnuMax ) dDnu_Trial(iES,iX) = DnuMax - Dnu_Trial(iES,iX)
                  dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Trial(iES,iX)
                END IF
              END DO
            END IF
          END IF
          IF ( FamW2 > Zero .AND. Step2 /= Zero ) THEN
            StepSign = MERGE( -One, One, Step2 < Zero )
            MaxChg   = ABS( Step2 )
            iFirst   = (iS2 - 1) * nE_G + 1
            iLast    = iS2 * nE_G
            DO iES = iFirst, iLast
              IF ( PairWeight(iES,iX) > Zero ) THEN
                BoundDist = MERGE( Dnu_Trial(iES,iX), DnuMax - Dnu_Trial(iES,iX), StepSign < Zero )
                IF ( BoundDist / HUGE( One ) <= PairWeight(iES,iX) ) &
                  MaxChg = MIN( MaxChg, BoundDist / PairWeight(iES,iX) )
              END IF
            END DO
            IF ( MaxChg > Zero ) THEN
              StepCur = StepSign * MaxChg
              DO iES = iFirst, iLast
                IF ( PairWeight(iES,iX) > Zero ) THEN
                  dDnu_Trial(iES,iX) = StepCur * PairWeight(iES,iX)
                  Dnu_New = Dnu_Trial(iES,iX) + dDnu_Trial(iES,iX)
                  IF ( Dnu_New <= Zero )   dDnu_Trial(iES,iX) = -Dnu_Trial(iES,iX)
                  IF ( Dnu_New >= DnuMax ) dDnu_Trial(iES,iX) = DnuMax - Dnu_Trial(iES,iX)
                  dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Trial(iES,iX)
                END IF
              END DO
            END IF
          END IF
        END DO
        CYCLE
      END IF

      ! EmAb-free, flavor-free group: use PointReductionSums(1:nSpecies, iX) as
      ! module-workspace species weights (zero runtime-indexed local arrays).
      DO iS = 1, nSpecies
        PointReductionSums(iS,iX) = Zero
      END DO
      DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
        iS = GroupSpecies(iLocal, iGroup, iX)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          PairWeight(iES,iX) = Zero
          IF ( Dnu_Trial(iES,iX) > Zero .AND. Dnu_Trial(iES,iX) < DnuMax ) &
            PairWeight(iES,iX) = Dnu_Trial(iES,iX) * ( DnuMax - Dnu_Trial(iES,iX) )
          PointReductionSums(iS,iX) = PointReductionSums(iS,iX) &
            + W2_Node(iES,iX) * dN_dDnu(iES,iX) * PairWeight(iES,iX)
        END DO
      END DO

      HaveDir = .FALSE.
      DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
        iS       = GroupSpecies(iLocal, iGroup, iX)
        iChannel = MERGE( iS - 1, iS + 1, MOD( iS, 2 ) == 0 )
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          IF ( PointReductionSums(iS,iX) > Zero .AND. PointReductionSums(iChannel,iX) > Zero ) THEN
            PairWeight(iES,iX) = PairWeight(iES,iX) / PointReductionSums(iS,iX)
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
            * ( dNF_Map(1,iES,iX) + dN_dDnu(iES,iX) * dDnu_Corr(iES,iX) &
                + dt * Chi(iES,iX) * dDnu_Eq_Cap(iES,iX) )
        END DO
      END DO

      DO iFamily = 1, nSpecies / 2
        iS1 = 2 * iFamily - 1
        iS2 = 2 * iFamily
        IF ( SpeciesGroup(iS1,iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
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
            BoundDist = MERGE( Dnu_Trial(iES,iX), DnuMax - Dnu_Trial(iES,iX), StepSign < Zero )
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
          dDnu_Trial(iES,iX) = StepSign * MaxChg * PairWeight(iES,iX)
          NumLin = NumLin + W2_Node(iES,iX) * ( dN_dDnu(iES,iX) + dt * Chi(iES,iX) ) &
            * dDnu_Trial(iES,iX)
        END DO
      END DO

      NumQuad = Zero
      DO iFamily = 1, nSpecies / 2
        iS1 = 2 * iFamily - 1
        iS2 = 2 * iFamily
        IF ( SpeciesGroup(iS1,iX) /= iGroup .OR. .NOT. HasAnyPair(iX) ) CYCLE
        SumPair1 = Zero
        SumPair2 = Zero
        DO iE2 = 1, nE_G
          DO iE1 = 1, nE_G
            iES_2         = (iS2 - 1) * nE_G + iE2
            Dnu_2         = Dnu_Cap(iES_2,iX)
            OneMinusDnu_2 = One - Dnu_2
            dDnu_2        = dDnu_Trial(iES_2,iX)
            iES_1         = (iS1 - 1) * nE_G + iE1
            Dnu_1         = Dnu_Cap(iES_1,iX)
            OneMinusDnu_1 = One - Dnu_1
            dDnu_1        = dDnu_Trial(iES_1,iX)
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
      IF ( .NOT. ( IsFiniteDP( Poly_C0 ) .AND. IsFiniteDP( Poly_C1 ) .AND. IsFiniteDP( Poly_C2 ) ) &
           .OR. Poly_C0 > Zero .OR. Poly_C1 <= Zero ) THEN
        Error = 2
        RETURN
      END IF

      Poly_End = Poly_C0 + Poly_C1 + Poly_C2
      RootFrac = One
      IF ( Poly_End > Zero ) THEN
        CALL SolveMonotoneChargeQuadratic( Poly_C0, Poly_C1, Poly_C2, RootFrac, Error )
        IF ( Error /= 0 ) RETURN
      END IF
      DO iLocal = 1, GroupSpeciesCount(iGroup,iX)
        iS = GroupSpecies(iLocal, iGroup, iX)
        DO iES = (iS - 1) * nE_G + 1, iS * nE_G
          dDnu_Trial(iES,iX) = RootFrac * dDnu_Trial(iES,iX)
          IF ( PairWeight(iES,iX) > Zero ) THEN
            Dnu_New = Dnu_Trial(iES,iX) + dDnu_Trial(iES,iX)
            IF ( Dnu_New <= Zero )   dDnu_Trial(iES,iX) = -Dnu_Trial(iES,iX)
            IF ( Dnu_New >= DnuMax ) dDnu_Trial(iES,iX) = DnuMax - Dnu_Trial(iES,iX)
          END IF
          dDnu_Corr(iES,iX) = dDnu_Corr(iES,iX) + dDnu_Trial(iES,iX)
        END DO
      END DO
    END DO

    DO iES = 1, nES
      CorrLoc = dDnu_Corr(iES,iX)
      IF ( CorrLoc == Zero ) CYCLE
      dDnu_Map(iES,iX)    = dDnu_Map(iES,iX)    + CorrLoc
      Dnu_Map(iES,iX)     = Dnu_Map(iES,iX)     + CorrLoc
      dDnu_Eq_Map(iES,iX) = dDnu_Eq_Map(iES,iX) + CorrLoc
      dF_Map(1,iES,iX)    = dF_Map(1,iES,iX)    + dNF_dDnu(2,iES,iX) * CorrLoc
      dF_Map(2,iES,iX)    = dF_Map(2,iES,iX)    + dNF_dDnu(3,iES,iX) * CorrLoc
      dF_Map(3,iES,iX)    = dF_Map(3,iES,iX)    + dNF_dDnu(4,iES,iX) * CorrLoc
      dNF_Map(1,iES,iX)   = dNF_Map(1,iES,iX)   + dNF_dDnu(1,iES,iX) * CorrLoc
      dNF_Map(2,iES,iX)   = dNF_Map(2,iES,iX)   + dNF_dDnu(2,iES,iX) * CorrLoc
      dNF_Map(3,iES,iX)   = dNF_Map(3,iES,iX)   + dNF_dDnu(3,iES,iX) * CorrLoc
      dNF_Map(4,iES,iX)   = dNF_Map(4,iES,iX)   + dNF_dDnu(4,iES,iX) * CorrLoc
      IF ( Dnu_Map(iES,iX) == Zero ) THEN
        dDnu_Map(iES,iX)  = -DI_Uncapped(1,iES,iX)
        dNF_Map(1,iES,iX) = -NF_In(1,iES,iX)
        dNF_Map(2,iES,iX) = -NF_In(2,iES,iX)
        dNF_Map(3,iES,iX) = -NF_In(3,iES,iX)
        dNF_Map(4,iES,iX) = -NF_In(4,iES,iX)
        dF_Map(1,iES,iX)  = dNF_Map(2,iES,iX) - dNF(2,iES,iX)
        dF_Map(2,iES,iX)  = dNF_Map(3,iES,iX) - dNF(3,iES,iX)
        dF_Map(3,iES,iX)  = dNF_Map(4,iES,iX) - dNF(4,iES,iX)
      END IF
    END DO
  END SUBROUTINE ApplyStiffPairCorrection_Point


  SUBROUTINE SolveSingleNodeLeptonBalance_Point( iX, iES, dt, DnuMax, TargetChargeParam, Error )
    ! Direct pure-scalar 3-breakpoint piecewise-affine path & inversion for a
    ! single uncoupled node (iES, iX).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES
    REAL(DP), INTENT(in)  :: dt, DnuMax
    REAL(DP), INTENT(out) :: TargetChargeParam
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: SN1, SN2, SN3, NodeA, RefBreak, Piece
    LOGICAL  :: SC1, SC2, SC3, CapA
    REAL(DP) :: DnuDirLocal, SB1, SB2, SB3, ValA, SActiveSl, LossSlope
    REAL(DP) :: SSl1, SSl2, SSl3, SSl4, MinAbs, SB_Ref, SV_Ref, SSl_Piece
    REAL(DP) :: DnuChange, DnuBefore, DnuAfter, DnuDeparture, ChargeRef, SV1, SV2, SV3, InvSlope

    TargetChargeParam = Zero
    Error        = 0
    IF ( .NOT. ( dt >= Zero .AND. DnuMax > Zero .AND. DnuMax <= One ) &
         .OR. ABS( ChargeSign_ES(iES) ) /= One .OR. W2_Node(iES,iX) <= Zero &
         .OR. dN_dDnu(iES,iX) <= Zero .OR. LeptonNodeChargeWeight(iES,iX) < Zero &
         .OR. Dnu_Map(iES,iX) < Zero .OR. Chi(iES,iX) < Zero ) THEN
      Error = 1
      RETURN
    END IF

    IF ( LeptonNodeChargeWeight(iES,iX) == Zero ) THEN
      DnuDirLocal = Zero
      SB1 = Zero; SN1 = 0; SC1 = .FALSE.
      SB2 = Zero; SN2 = 0; SC2 = .FALSE.
    ELSE
      DnuDirLocal = ChargeSign_ES(iES) * ( LeptonNodeChargeWeight(iES,iX) / W2_Node(iES,iX) ) / dN_dDnu(iES,iX)
      IF ( .NOT. IsFiniteDP( DnuDirLocal ) .OR. DnuDirLocal == Zero ) THEN
        Error = 3
        RETURN
      END IF
      SB1 = SafeDivDP( -Dnu_Map(iES,iX), DnuDirLocal )
      SB2 = SafeDivDP( DnuMax - Dnu_Map(iES,iX), DnuDirLocal )
      SN1 = 1; SC1 = .FALSE.
      SN2 = 1; SC2 = .TRUE.
      IF ( .NOT. ( IsFiniteDP( SB1 ) .AND. IsFiniteDP( SB2 ) ) ) THEN
        Error = 3
        RETURN
      END IF
    END IF
    SB3 = Zero; SN3 = 0; SC3 = .FALSE.

    ! 3-element sorting network
    IF ( SB1 > SB2 .OR. ( SB1 == SB2 .AND. ( SN1 > SN2 .OR. ( SN1 == SN2 .AND. SC1 .AND. .NOT. SC2 ) ) ) ) THEN
      ValA = SB1; SB1 = SB2; SB2 = ValA
      NodeA = SN1; SN1 = SN2; SN2 = NodeA
      CapA = SC1; SC1 = SC2; SC2 = CapA
    END IF
    IF ( SB2 > SB3 .OR. ( SB2 == SB3 .AND. ( SN2 > SN3 .OR. ( SN2 == SN3 .AND. SC2 .AND. .NOT. SC3 ) ) ) ) THEN
      ValA = SB2; SB2 = SB3; SB3 = ValA
      NodeA = SN2; SN2 = SN3; SN3 = NodeA
      CapA = SC2; SC2 = SC3; SC3 = CapA
    END IF
    IF ( SB1 > SB2 .OR. ( SB1 == SB2 .AND. ( SN1 > SN2 .OR. ( SN1 == SN2 .AND. SC1 .AND. .NOT. SC2 ) ) ) ) THEN
      ValA = SB1; SB1 = SB2; SB2 = ValA
      NodeA = SN1; SN1 = SN2; SN2 = NodeA
      CapA = SC1; SC1 = SC2; SC2 = CapA
    END IF

    SActiveSl = MERGE( LeptonNodeChargeWeight(iES,iX), Zero, ChargeSign_ES(iES) < Zero )
    SSl1      = SActiveSl
    LossSlope = dt * Chi(iES,iX) * ( LeptonNodeChargeWeight(iES,iX) / dN_dDnu(iES,iX) )
    IF ( SN1 /= 0 ) THEN
      IF ( SC1 ) THEN
        SActiveSl = LeptonNodeChargeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
      ELSE
        SActiveSl = MERGE( LeptonNodeChargeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
      END IF
    END IF
    SSl2 = SActiveSl
    IF ( SN2 /= 0 ) THEN
      IF ( SC2 ) THEN
        SActiveSl = LeptonNodeChargeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
      ELSE
        SActiveSl = MERGE( LeptonNodeChargeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
      END IF
    END IF
    SSl3 = SActiveSl
    IF ( SN3 /= 0 ) THEN
      IF ( SC3 ) THEN
        SActiveSl = LeptonNodeChargeWeight(iES,iX) + MERGE( LossSlope, Zero, ChargeSign_ES(iES) < Zero )
      ELSE
        SActiveSl = MERGE( LeptonNodeChargeWeight(iES,iX) + LossSlope, Zero, ChargeSign_ES(iES) > Zero )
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

    IF ( .NOT. ( IsFiniteDP( SV1 ) .AND. IsFiniteDP( SV2 ) .AND. IsFiniteDP( SV3 ) ) &
         .OR. .NOT. IsFiniteDP( SSl1 ) .OR. SSl1 < Zero &
         .OR. .NOT. IsFiniteDP( SSl2 ) .OR. SSl2 < Zero &
         .OR. .NOT. IsFiniteDP( SSl3 ) .OR. SSl3 < Zero &
         .OR. .NOT. IsFiniteDP( SSl4 ) .OR. SSl4 < Zero ) THEN
      Error = 3
      RETURN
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
        Error = 2
        RETURN
      END IF
      TargetChargeParam = SB_Ref
    ELSE
      TargetChargeParam = SB_Ref + SafeDivDP( -SV_Ref, SSl_Piece )
      IF ( ABS( SSl_Piece ) >= TINY( One ) ) InvSlope = One / SSl_Piece
    END IF
    IF ( .NOT. IsFiniteDP( TargetChargeParam ) ) Error = 3
  END SUBROUTINE SolveSingleNodeLeptonBalance_Point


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

    REAL(DP) :: LocC, LocL, LocQ, ScaleC, CMag, GMean, RScale, ScaledL, ScaledG, Disc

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
      LocC = LocC * SubnormalRescale
      LocL = LocL * SubnormalRescale
      LocQ = LocQ * SubnormalRescale
    END IF

    CMag = -LocC
    IF ( LocQ > Zero ) THEN
      IF ( LocQ <= HUGE( One ) - LocL ) THEN
        IF ( CMag > LocQ + LocL ) RETURN
      END IF
      GMean        = SQRT( LocQ ) * SQRT( CMag )
      RScale       = MAX( Half * LocL, GMean )
      ScaledL      = ( Half * LocL ) / RScale
      ScaledG      = GMean / RScale
      RootFraction = ( CMag / RScale ) / ( ScaledL + SQRT( ScaledL * ScaledL + ScaledG * ScaledG ) )
    ELSE IF ( LocQ < Zero ) THEN
      IF ( CMag > LocL .OR. -LocQ > LocL - CMag ) RETURN
      LocC = LocC / LocL
      LocQ = LocQ / LocL
      Disc = One - Four * LocQ * LocC
      IF ( Disc < Zero .AND. Disc >= -QuadraticBoundaryRoundoffFactor * EPSILON( One ) ) Disc = Zero
      Error = 2
      IF ( Disc < Zero ) RETURN
      RootFraction = ( -Two * LocC ) / ( One + SQRT( Disc ) )
    ELSE
      IF ( CMag > LocL ) RETURN
      RootFraction = CMag / LocL
    END IF

    IF ( RootFraction > One .AND. RootFraction <= One + QuadraticBoundaryRoundoffFactor * EPSILON( One ) ) RootFraction = One
    Error = 2
    IF ( .NOT. ( RootFraction >= Zero .AND. RootFraction <= One ) ) RETURN
    Error = 0
  END SUBROUTINE SolveMonotoneChargeQuadratic


  SUBROUTINE InvertLeptonChargePath_Point &
    ( iX, iFamily, nBreakpoints, RequestedCharge, Increasing, ChargeParameter, InverseSlope, Piece, Error )
    ! Algebraic inversion of monotone piecewise-affine charge path Q(lambda)
    ! stored directly in module workspace LeptonMultiplierBreakpoint,
    ! FamilyChargeAtBreakpoint, FamilyChargeSegmentSlope(:,iFamily,iX).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iFamily, nBreakpoints
    REAL(DP), INTENT(in)  :: RequestedCharge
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
      IF ( FamilyChargeAtBreakpoint(Mid,iFamily,iX) < RequestedCharge &
           .OR. ( Increasing .AND. FamilyChargeAtBreakpoint(Mid,iFamily,iX) == RequestedCharge ) ) THEN
        Lo = Mid
      ELSE
        Hi = Mid
      END IF
    END DO

    Piece    = Lo
    RefBreak = MAX( 1, Piece )
    IF ( Piece > 0 .AND. Piece < nBreakpoints ) THEN
      IF ( ABS( LeptonMultiplierBreakpoint(Piece+1,iFamily,iX) ) < ABS( LeptonMultiplierBreakpoint(Piece,iFamily,iX) ) ) &
        RefBreak = Piece + 1
    END IF

    Error = 2
    IF ( FamilyChargeSegmentSlope(Piece+1,iFamily,iX) == Zero ) THEN
      IF ( ABS( RequestedCharge - FamilyChargeAtBreakpoint(RefBreak,iFamily,iX) ) &
           > ZeroSlopeChargeRoundoffFactor * EPSILON( One ) &
             * MAX( ABS( RequestedCharge ), ABS( FamilyChargeAtBreakpoint(RefBreak,iFamily,iX) ) ) ) RETURN
      ChargeParameter = LeptonMultiplierBreakpoint(RefBreak,iFamily,iX)
    ELSE
      ChargeParameter = LeptonMultiplierBreakpoint(RefBreak,iFamily,iX) &
                      + SafeDivDP( RequestedCharge - FamilyChargeAtBreakpoint(RefBreak,iFamily,iX), &
                                   FamilyChargeSegmentSlope(Piece+1,iFamily,iX) )
      IF ( ABS( FamilyChargeSegmentSlope(Piece+1,iFamily,iX) ) >= TINY( One ) ) &
        InverseSlope = One / FamilyChargeSegmentSlope(Piece+1,iFamily,iX)
    END IF
    Error = 3
    IF ( .NOT. IsFiniteDP( ChargeParameter ) ) RETURN
    Error = 0
  END SUBROUTINE InvertLeptonChargePath_Point


  SUBROUTINE InvertFlavorChargePaths_Point &
    ( iX, FamCnt1, FamCnt2, MuonChgW, Exchange, IncrementExchange, LeptonMultiplier_e, LeptonMultiplier_mu, Error )
    ! Pure-scalar inversion of coupled electron (family 1) and muon (family 2)
    ! piecewise-affine charge paths at flavor exchange Exchange.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, FamCnt1, FamCnt2
    REAL(DP), INTENT(in)  :: MuonChgW, Exchange
    LOGICAL,  INTENT(in)  :: IncrementExchange
    REAL(DP), INTENT(out) :: LeptonMultiplier_e, LeptonMultiplier_mu
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: LocPiece
    REAL(DP) :: InvSlope

    CALL InvertLeptonChargePath_Point &
      ( iX, 1, 2 * FamCnt1 + 1, Exchange, IncrementExchange, LeptonMultiplier_e, InvSlope, LocPiece, Error )
    IF ( Error /= 0 ) RETURN
    CALL InvertLeptonChargePath_Point &
      ( iX, 2, 2 * FamCnt2 + 1, -MuonChgW * Exchange, .NOT. IncrementExchange, LeptonMultiplier_mu, InvSlope, LocPiece, Error )
  END SUBROUTINE InvertFlavorChargePaths_Point

END MODULE TwoMoment_BalancedStepModule_OrderV
