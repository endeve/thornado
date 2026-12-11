MODULE TwoMoment_BalancedAndersonModule_OrderV

  ! Constrained coupled Anderson acceleration and single-C2P admissibility
  ! restriction for the conserved-variable Order-V balanced collision solver
  ! (authoritative design sec:couplednative, sec:coupledimplicitblock).
  !
  ! Ownership: owns AdvanceCoupledAnderson_Range using one unified CPU/GPU
  ! execution path with original Anderson least-squares weights and common-ray
  ! admissibility constraints.
  !
  ! Dependencies: KindModule, EquationOfStateModule_TABLE,
  ! TwoMoment_ClosureModule, TwoMoment_BalancedCollisionModule_OrderV,
  ! TwoMoment_BalancedStorageModule_OrderV, TwoMoment_BalancedRecoveryModule_OrderV.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, SqrtTiny
  USE LinearAlgebraModule, ONLY: &
    VectorNorm2_Kernel, SolveLS_FP_Scaled_Point
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeFluxNorm_Scalar
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    iStage_BalancedStage, &
    iReason_RestrictFailed, iReason_AndersonFailed, &
    iReason_PrimitiveRecovery, iReason_ZeroAdvance, &
    CheckConservation
  USE TwoMoment_BalancedStorageModule_OrderV
  USE TwoMoment_BalancedRecoveryModule_OrderV, ONLY: &
    RecoverPrimitiveNode

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: AdvanceCoupledAnderson_Range

CONTAINS

  SUBROUTINE AdvanceCoupledAnderson_Range &
    ( iX_Start, iX_End, nE_G, nSpecies, dt, DnuMax, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, &
      V_Max, MaxRecoveryIterations )
    ! Host launcher: unified single-C2P constrained Anderson advance for
    ! iX = iX_Start..iX_End with team-parallel vector loops over iFP and iES.
    INTEGER,  INTENT(in) :: iX_Start, iX_End, nE_G, nSpecies, MaxRecoveryIterations
    REAL(DP), INTENT(in) :: dt, DnuMax, Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max

    INTEGER  :: iX, Error, ConeErr, NodeErr, NodeIters, iES, iS, iField, iCol, iFP, iFP0, iFirst, iLast
    INTEGER  :: iStepPhase, HistoryIndex, RecIters, iFamily, iC, TestStatus, CheckErr, RefLeptonTest(3), nES
    LOGICAL  :: AnyChanged, AnyStepNonZero
    LOGICAL  :: AllowZeroStep, UseRawMap, ConsPass
    REAL(DP) :: TempGuess
    REAL(DP) :: StepFrac, NextFrac, RecT, RefLeptonResidual(3), RefLeptonInventory(3), LeptonRes(3), LeptonInv(3)
    REAL(DP) :: SpScale, ProdNorm, MomScale, MomNorm, CoefficientFraction
    REAL(DP) :: RowMax, RowTerm, RowSumSq, AlphaCol
    REAL(DP) :: NF_Base(4), dNF_Try(4), NF_End(4), ScaleT, FluxNorm, Margin, Outward, Offsets(2), Changes(2)
    REAL(DP) :: dY_Matter(2), dBeta_Matter(3), Beta_Loc(3), CompSum, BetaNorm
    REAL(DP) :: EnergyTransfer, NodeEnergyChg, NodeLimFam, NodeLimExch(4)
    REAL(DP) :: LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7
    INTEGER  :: nRangePoints, nPointCoords, iPointCoord, nPointNodes, iPointNode
    INTEGER  :: nPhaseActive, nNeedAnderson, nNeedRay, nNeedNodeC2P
    INTEGER  :: iM, jM, kM, nCol, nChanged, nStepNonZero
    REAL(DP) :: LocalCoeffFrac, FmVal, AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1
    REAL(DP) :: NormSq, NormCol, DiagVal, BetaVal, DotVal
    REAL(DP) :: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, dN_Loc

    nES          = nE_G * nSpecies
    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    nPointCoords = nRangePoints * nVar_FP
    nPointNodes  = nRangePoints * nES

    ! --- GPU Kernel A0: Initialize Phase-1 raw-map admissibility state per point ---
    nPhaseActive = 0
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nPhaseActive )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nPhaseActive )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) THEN
        StepPhaseActive(iX) = 0
        CYCLE
      END IF
      StepWasInitialHistory(iX) = ( nHistPt(iX) == 0 )
      StepPointError(iX)        = 0
      StepFailReason(iX)        = iReason_RestrictFailed
      StepTempGuess(iX)         = T(iX)
      StepFraction(iX)          = One
      StepKeepMapState(iX)      = .FALSE.
      StepPhaseActive(iX)       = 1
      nPhaseActive              = nPhaseActive + 1
    END DO
    IF ( nPhaseActive == 0 ) RETURN

    DO iStepPhase = 1, 2
      UseRawMap     = ( iStepPhase == 1 )
      AllowZeroStep = ( iStepPhase == 2 )

      IF ( iStepPhase == 2 ) THEN
        ! --- GPU Kernel A2-a: Shift/append Anderson history across all (iX, iFP) ---
        ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP, iCol, HistoryIndex ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP, iCol, HistoryIndex ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
        DO iPointCoord = 1, nPointCoords
          iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
          iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          IF ( nHistPt(iX) == nHist_FP ) THEN
            DO iCol = 1, nHist_FP - 1
              GVEC(iFP,iCol,iX) = GVEC(iFP,iCol+1,iX)
              FVEC(iFP,iCol,iX) = FVEC(iFP,iCol+1,iX)
            END DO
            HistoryIndex = nHist_FP
          ELSE
            HistoryIndex = nHistPt(iX) + 1
          END IF
          GVEC(iFP,HistoryIndex,iX) = G_FP(iFP,iX)
          FVEC(iFP,HistoryIndex,iX) = F_FP(iFP,iX)
          IF ( HistoryIndex == 1 ) U_FP(iFP,iX) = G_FP(iFP,iX)
        END DO

        ! --- GPU Kernel A2-b: Team-parallel Scale_FP & row-scaled Anderson LS solve (Alpha_FP only) ---
        nNeedRay = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( HistoryIndex, nCol, iS, iFirst, iLast, iField, iCol, iM, jM, kM, &
        !$OMP          RowMax, RowSumSq, ProdNorm, SpScale, MomScale, MomNorm, &
        !$OMP          AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, NormSq, NormCol, DiagVal, BetaVal, DotVal ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt ) &
        !$OMP REDUCTION( +: nNeedRay )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( HistoryIndex, nCol, iS, iFirst, iLast, iField, iCol, iM, jM, kM, &
        !$ACC          RowMax, RowSumSq, ProdNorm, SpScale, MomScale, MomNorm, &
        !$ACC          AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, NormSq, NormCol, DiagVal, BetaVal, DotVal ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, dt ) &
        !$ACC REDUCTION( +: nNeedRay )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          IF ( nHistPt(iX) == nHist_FP ) nHistPt(iX) = nHistPt(iX) - 1
          nHistPt(iX)  = nHistPt(iX) + 1
          HistoryIndex = nHistPt(iX)
          IF ( HistoryIndex == 1 ) THEN
            StepKeepMapState(iX) = .TRUE.
            StepPhaseActive(iX)  = 2
            CYCLE
          END IF

#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
          DO iFP = 1, nVar_FP
            Scale_FP(iFP,iX) = Zero
          END DO
          DO iS = 1, nSpecies
            iFirst = ( iS - 1 ) * nE_G + 1
            iLast  = iS * nE_G
            RowMax = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, RowTerm ) REDUCTION( MAX: RowMax )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, RowTerm ) REDUCTION( MAX: RowMax )
#endif
            DO iES = iFirst, iLast
              RowTerm = SQRT( W2_Node(iES,iX) )
              Scale_FP((iES-1)*nConservedMoments + 1, iX) = RowTerm
              RowTerm = RowTerm * dt * Prod(iES,iX) / ( One + dt * Relax(iES,iX) )
              Scale_FP((iES-1)*nConservedMoments + 2, iX) = RowTerm
              RowMax = MAX( RowMax, ABS( RowTerm ) )
            END DO
            IF ( RowMax == Zero ) THEN
              ProdNorm = Zero
            ELSE
              RowSumSq = Zero
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iES, RowTerm ) REDUCTION( +: RowSumSq )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iES, RowTerm ) REDUCTION( +: RowSumSq )
#endif
              DO iES = iFirst, iLast
                RowTerm  = Scale_FP((iES-1)*nConservedMoments + 2, iX) / RowMax
                RowSumSq = RowSumSq + RowTerm * RowTerm
              END DO
              ProdNorm = RowMax * SQRT( RowSumSq )
            END IF
            SpScale = MAX( SpeciesScale(iS,iX), ProdNorm )
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, RowTerm )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, RowTerm )
#endif
            DO iES = iFirst, iLast
              RowTerm = SpScale / Scale_FP((iES-1)*nConservedMoments + 1, iX)
              Scale_FP((iES-1)*nConservedMoments+1:iES*nConservedMoments, iX) = RowTerm
            END DO
          END DO

          DO iField = 1, nActiveFamilies
            Scale_FP(FamilyOffset+iField,iX) = MAX( G_Scale(iField,iX), &
              ABS( U_FP(FamilyOffset+iField,iX) ) )
          END DO

          MomScale = MAXVAL( H_Scale(5:7,iX) )
          DO iCol = 1, HistoryIndex
            MomNorm  = ComputeFluxNorm_Scalar( GVEC(MomentumOffset+1:nVar_FP,iCol,iX) )
            MomScale = MAX( MomScale, MomNorm )
            MomNorm  = ComputeFluxNorm_Scalar( FVEC(MomentumOffset+1:nVar_FP,iCol,iX) )
            MomScale = MAX( MomScale, MomNorm )
          END DO
          Scale_FP(MomentumOffset+1:nVar_FP,iX) = MomScale

#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP, iCol, RowMax )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP, iCol, RowMax )
#endif
          DO iFP = 1, nVar_FP
            IF ( Scale_FP(iFP,iX) == Zero ) THEN
              RowMax = Zero
              DO iCol = 1, HistoryIndex
                IF ( ABS( FVEC(iFP,iCol,iX) ) > RowMax ) RowMax = ABS( FVEC(iFP,iCol,iX) )
              END DO
              IF ( RowMax > Zero ) Scale_FP(iFP,iX) = RowMax
            END IF
          END DO

          ! Team-parallel equivalent of SolveLS_FP_Scaled_Point computing Alpha_FP(:,iX)
          ! directly (Kernel A2-c builds the Anderson ray dU_Try from Alpha_FP).
          nCol = HistoryIndex - 1
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP, iM, FmVal )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP, iM, FmVal )
#endif
          DO iFP = 1, nVar_FP
            IF ( Scale_FP(iFP,iX) == Zero ) THEN
              LS_B(iFP,iX) = Zero
              DO iM = 1, nCol
                LS_A(iFP,iM,iX) = Zero
              END DO
            ELSE
              FmVal        = FVEC(iFP,HistoryIndex,iX) / Scale_FP(iFP,iX)
              LS_B(iFP,iX) = -FmVal
              DO iM = 1, nCol
                LS_A(iFP,iM,iX) = ( FVEC(iFP,iM,iX) / Scale_FP(iFP,iX) ) - FmVal
              END DO
            END IF
          END DO

          IF ( HistoryIndex == 2 ) THEN
            AA11 = Zero
            AB1  = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: AA11, AB1 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: AA11, AB1 )
#endif
            DO iFP = 1, nVar_FP
              AA11 = AA11 + LS_A(iFP,1,iX) * LS_A(iFP,1,iX)
              AB1  = AB1  + LS_A(iFP,1,iX) * LS_B(iFP,iX)
            END DO
            IF ( ABS( AA11 ) < SqrtTiny ) THEN
              LS_B(1,iX) = Zero
            ELSE
              LS_B(1,iX) = AB1 / AA11
            END IF
          ELSE IF ( HistoryIndex == 3 ) THEN
            AA11 = Zero; AA12 = Zero; AA22 = Zero
            AB1  = Zero; AB2  = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: AA11, AA12, AA22, AB1, AB2 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: AA11, AA12, AA22, AB1, AB2 )
#endif
            DO iFP = 1, nVar_FP
              AA11 = AA11 + LS_A(iFP,1,iX) * LS_A(iFP,1,iX)
              AA12 = AA12 + LS_A(iFP,1,iX) * LS_A(iFP,2,iX)
              AA22 = AA22 + LS_A(iFP,2,iX) * LS_A(iFP,2,iX)
              AB1  = AB1  + LS_A(iFP,1,iX) * LS_B(iFP,iX)
              AB2  = AB2  + LS_A(iFP,2,iX) * LS_B(iFP,iX)
            END DO
            DET_AA = AA11 * AA22 - AA12 * AA12
            IF ( ABS( DET_AA ) < SqrtTiny ) THEN
              LS_B(1,iX) = Zero
              LS_B(2,iX) = Zero
            ELSE
              LS_B(1,iX) = ( +AA22 * AB1 - AA12 * AB2 ) / DET_AA
              LS_B(2,iX) = ( -AA12 * AB1 + AA11 * AB2 ) / DET_AA
            END IF
          ELSE
            DO kM = 1, nCol
              NormSq = Zero
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: NormSq )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: NormSq )
#endif
              DO iFP = kM, nVar_FP
                NormSq = NormSq + LS_A(iFP,kM,iX) * LS_A(iFP,kM,iX)
              END DO
              NormCol = SQRT( NormSq )
              IF ( NormCol < SqrtTiny ) THEN
                LS_B(1:nCol,iX) = Zero
                EXIT
              END IF
              DiagVal         = MERGE( -NormCol, NormCol, LS_A(kM,kM,iX) >= Zero )
              LS_A(kM,kM,iX)  = LS_A(kM,kM,iX) - DiagVal
              BetaVal         = -One / ( DiagVal * LS_A(kM,kM,iX) )
              DO jM = kM + 1, nCol
                DotVal = Zero
#if defined(THORNADO_OMP_OL)
                !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: DotVal )
#elif defined(THORNADO_OACC)
                !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: DotVal )
#endif
                DO iFP = kM, nVar_FP
                  DotVal = DotVal + LS_A(iFP,kM,iX) * LS_A(iFP,jM,iX)
                END DO
                DotVal = BetaVal * DotVal
#if defined(THORNADO_OMP_OL)
                !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
                !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
                DO iFP = kM, nVar_FP
                  LS_A(iFP,jM,iX) = LS_A(iFP,jM,iX) - DotVal * LS_A(iFP,kM,iX)
                END DO
              END DO
              DotVal = Zero
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: DotVal )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: DotVal )
#endif
              DO iFP = kM, nVar_FP
                DotVal = DotVal + LS_A(iFP,kM,iX) * LS_B(iFP,iX)
              END DO
              DotVal = BetaVal * DotVal
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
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
                IF ( ABS( LS_A(kM,kM,iX) ) < SqrtTiny ) THEN
                  LS_B(1:nCol,iX) = Zero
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
          nNeedRay = nNeedRay + 1
        END DO

        nPhaseActive = 0
        IF ( nNeedRay > 0 ) THEN
          ! --- GPU Kernel A2-c: Build U_Base and Anderson trial ray dU_Try across (iX, iFP) ---
          ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP, iCol, HistoryIndex, AlphaCol ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP, iCol, HistoryIndex, AlphaCol ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
          DO iPointCoord = 1, nPointCoords
            iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
            iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
            IF ( StepPhaseActive(iX) /= 1 ) CYCLE
            HistoryIndex   = nHistPt(iX)
            U_Base(iFP,iX) = G_FP(iFP,iX)
            dU_Try(iFP,iX) = Zero
            DO iCol = 1, HistoryIndex - 1
              AlphaCol       = Alpha_FP(iCol,iX)
              dU_Try(iFP,iX) = dU_Try(iFP,iX) + AlphaCol * ( GVEC(iFP,iCol,iX) - G_FP(iFP,iX) )
            END DO
          END DO

          ! --- GPU Kernel A2-d: Parallel per-(iX,iES) native lower flux-cone ray bound ---
          ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iX, iES, iFP0, iC, NF_Base, dNF_Try, NF_End, ScaleT, FluxNorm, &
          !$OMP          Margin, Outward, Offsets, Changes, LocalCoeffFrac, ConeErr ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iES, iFP0, iC, NF_Base, dNF_Try, NF_End, ScaleT, FluxNorm, &
          !$ACC          Margin, Outward, Offsets, Changes, LocalCoeffFrac, ConeErr ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nES )
#endif
          DO iPointNode = 1, nPointNodes
            iX  = iX_Start + ( iPointNode - 1 ) / nES
            iES = iPointNode - ( iX - iX_Start ) * nES
            IF ( StepPhaseActive(iX) /= 1 ) CYCLE
            LocalCoeffFrac = One
            ConeErr        = 0
            iFP0    = nConservedMoments * ( iES - 1 ) + 1
            NF_Base = NF_In(:,iES,iX) + U_Base(iFP0:iFP0+3,iX)
            dNF_Try = dU_Try(iFP0:iFP0+3,iX)
            CALL VectorNorm2_Kernel( 3, NF_Base(2:4), 1, FluxNorm )
            IF ( .NOT. ( NF_Base(1) >= FluxNorm ) ) THEN
              ConeErr = 2
            ELSE
              Margin = NF_Base(1) - FluxNorm
              ScaleT = MAX( MAX( ABS( NF_Base(1) ), ABS( NF_Base(2) ), ABS( NF_Base(3) ), ABS( NF_Base(4) ) ), &
                            MAX( ABS( dNF_Try(1) ), ABS( dNF_Try(2) ), ABS( dNF_Try(3) ), ABS( dNF_Try(4) ) ) )
              IF ( ScaleT > Zero ) THEN
                Margin  = Margin  / ScaleT
                NF_Base = NF_Base / ScaleT
                dNF_Try = dNF_Try / ScaleT
                NF_End  = NF_Base + dNF_Try
                CALL VectorNorm2_Kernel( 3, NF_End(2:4), 1, FluxNorm )
                IF ( .NOT. ( NF_End(1) >= FluxNorm ) ) THEN
                  IF ( NF_Base(3) == Zero .AND. NF_Base(4) == Zero &
                       .AND. dNF_Try(3) == Zero .AND. dNF_Try(4) == Zero ) THEN
                    Offsets(1) = NF_Base(1) - NF_Base(2)
                    Offsets(2) = NF_Base(1) + NF_Base(2)
                    Changes(1) = dNF_Try(1) - dNF_Try(2)
                    Changes(2) = dNF_Try(1) + dNF_Try(2)
                    DO iC = 1, 2
                      IF ( Changes(iC) < Zero ) &
                        LocalCoeffFrac = MIN( LocalCoeffFrac, Offsets(iC) / ( -Changes(iC) ) )
                    END DO
                  ELSE
                    CALL VectorNorm2_Kernel( 3, dNF_Try(2:4), 1, Outward )
                    Outward = Outward - dNF_Try(1)
                    IF ( Outward > Zero ) LocalCoeffFrac = MIN( LocalCoeffFrac, Margin / Outward )
                  END IF
                END IF
              END IF
            END IF
            NodePartial(1,iES,iX) = LocalCoeffFrac
            NodeError(iES,iX)     = ConeErr
          END DO

          ! --- GPU Kernel A2-e: Team-parallel common flux-cone ray bound & lepton reference ---
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE &
          !$OMP PRIVATE( iFamily, ConeErr, Error, nChanged, CoefficientFraction, AnyChanged, &
          !$OMP          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
          !$OMP          RefLeptonResidual, RefLeptonInventory, RefLeptonTest ) &
          !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES ) &
          !$OMP REDUCTION( +: nPhaseActive )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG &
          !$ACC PRIVATE( iFamily, ConeErr, Error, nChanged, CoefficientFraction, AnyChanged, &
          !$ACC          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
          !$ACC          RefLeptonResidual, RefLeptonInventory, RefLeptonTest ) &
          !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES ) &
          !$ACC REDUCTION( +: nPhaseActive )
#endif
          DO iX = iX_Start, iX_End
            IF ( StepPhaseActive(iX) /= 1 ) CYCLE
            CoefficientFraction = One
            ConeErr             = 0
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES ) REDUCTION( MAX: ConeErr ) REDUCTION( MIN: CoefficientFraction )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES ) REDUCTION( MAX: ConeErr ) REDUCTION( MIN: CoefficientFraction )
#endif
            DO iES = 1, nES
              IF ( NodeError(iES,iX) /= 0 ) THEN
                ConeErr = MAX( ConeErr, NodeError(iES,iX) )
              ELSE
                CoefficientFraction = MIN( CoefficientFraction, NodePartial(1,iES,iX) )
              END IF
            END DO
            IF ( ConeErr /= 0 ) THEN
              StepPointError(iX)  = ConeErr
              StepPhaseActive(iX) = -1
              CYCLE
            END IF
            IF ( CoefficientFraction > Zero .AND. CoefficientFraction < One ) &
              CoefficientFraction = NEAREST( CoefficientFraction, -One )

            IF ( CoefficientFraction == Zero ) THEN
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
              DO iFP = 1, nVar_FP
                U_FP(iFP,iX) = G_FP(iFP,iX)
              END DO
              StepKeepMapState(iX) = .TRUE.
              StepPhaseActive(iX)  = 2
              CYCLE
            END IF

            nChanged = 0
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: nChanged )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: nChanged )
#endif
            DO iFP = 1, nVar_FP
              dU_Try(iFP,iX) = CoefficientFraction * dU_Try(iFP,iX)
              IF ( U_Base(iFP,iX) + dU_Try(iFP,iX) /= U_Base(iFP,iX) ) nChanged = nChanged + 1
            END DO
            AnyChanged = ( nChanged > 0 )
            IF ( .NOT. AnyChanged ) THEN
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
              DO iFP = 1, nVar_FP
                U_FP(iFP,iX)   = G_FP(iFP,iX)
                dU_Try(iFP,iX) = Zero
              END DO
              StepKeepMapState(iX) = .TRUE.
              StepPhaseActive(iX)  = 2
              CYCLE
            END IF

            StepTempGuess(iX) = T_Guess(iX)
            StepFraction(iX)  = One
            RefLeptonTest     = 0
            Error             = 0
            IntChg1 = Zero; IntChg2 = Zero; LepRes3 = Zero
            LepInv1 = Zero; LepInv2 = Zero; LepInv3 = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$OMP REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$ACC REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#endif
            DO iES = 1, nES
              iS      = ( iES - 1 ) / nE_G + 1
              iFamily = ( iS + 1 ) / 2
              dN_Loc  = U_Base( nConservedMoments * ( iES - 1 ) + 1, iX )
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
            RefLeptonResidual(1)  = U_Base(FamilyOffset + 1, iX) - IntChg1
            RefLeptonResidual(2)  = U_Base(FamilyOffset + 2, iX) - IntChg2
            RefLeptonResidual(3)  = LepRes3
            RefLeptonInventory(1) = ABS( U_Base(FamilyOffset + 1, iX) ) + LepInv1
            RefLeptonInventory(2) = ABS( U_Base(FamilyOffset + 2, iX) ) + LepInv2
            RefLeptonInventory(3) = LepInv3
            DO iFamily = 1, nSpecies / 2
              CALL CheckConservation( RefLeptonResidual(iFamily), RefLeptonInventory(iFamily), &
                                      RefLeptonTest(iFamily), Error )
              IF ( Error /= 0 ) EXIT
            END DO
            IF ( Error /= 0 ) THEN
              StepPointError(iX)  = Error
              StepPhaseActive(iX) = -1
              CYCLE
            END IF
            StepRefLeptonRes(:,iX)  = RefLeptonResidual
            StepRefLeptonInv(:,iX)  = RefLeptonInventory
            StepRefLeptonTest(:,iX) = RefLeptonTest
            nPhaseActive            = nPhaseActive + 1
          END DO
        END IF
      END IF

      ! --- Shared admissibility restriction loop (Phase 1 raw map & Phase 2 Anderson candidate) ---
      DO WHILE ( nPhaseActive > 0 )
        ! --- GPU Kernel A-U: Form candidate U_FP across all (iX, iFP) ---
        ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseRawMap )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP, UseRawMap )
#endif
        DO iPointCoord = 1, nPointCoords
          iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
          iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          IF ( UseRawMap .AND. StepFraction(iX) == One ) THEN
            U_FP(iFP,iX) = G_FP(iFP,iX)
          ELSE
            U_FP(iFP,iX) = U_Base(iFP,iX) + StepFraction(iX) * dU_Try(iFP,iX)
          END IF
        END DO

        ! --- GPU Kernel A-Pre: Team-parallel lepton conservation & matter admissibility check ---
        nNeedNodeC2P = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( Error, iFamily, TestStatus, CheckErr, ConsPass, LeptonRes, LeptonInv, &
        !$OMP          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
        !$OMP          dY_Matter, dBeta_Matter, Beta_Loc, CompSum, BetaNorm ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, AllowZeroStep, &
        !$OMP               Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max ) &
        !$OMP REDUCTION( +: nNeedNodeC2P )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( Error, iFamily, TestStatus, CheckErr, ConsPass, LeptonRes, LeptonInv, &
        !$ACC          IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3, &
        !$ACC          dY_Matter, dBeta_Matter, Beta_Loc, CompSum, BetaNorm ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nSpecies, nES, AllowZeroStep, &
        !$ACC               Ye_Min, Ye_Max, Ym_Min, Ym_Max, Yp_Min, Yp_Max, V_Max ) &
        !$ACC REDUCTION( +: nNeedNodeC2P )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          WorkCounts(iWork_AdmissibilityProbes,iX) = WorkCounts(iWork_AdmissibilityProbes,iX) + 1
          T(iX) = StepTempGuess(iX)
          Error = 0
          IF ( AllowZeroStep ) THEN
            IntChg1 = Zero; IntChg2 = Zero; LepRes3 = Zero
            LepInv1 = Zero; LepInv2 = Zero; LepInv3 = Zero
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$OMP REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, dN_Loc ) &
            !$ACC REDUCTION( +: IntChg1, IntChg2, LepRes3, LepInv1, LepInv2, LepInv3 )
#endif
            DO iES = 1, nES
              iS      = ( iES - 1 ) / nE_G + 1
              iFamily = ( iS + 1 ) / 2
              dN_Loc  = U_FP( nConservedMoments * ( iES - 1 ) + 1, iX )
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
            LeptonRes(1) = U_FP(FamilyOffset + 1, iX) - IntChg1
            LeptonRes(2) = U_FP(FamilyOffset + 2, iX) - IntChg2
            LeptonRes(3) = LepRes3
            LeptonInv(1) = ABS( U_FP(FamilyOffset + 1, iX) ) + LepInv1
            LeptonInv(2) = ABS( U_FP(FamilyOffset + 2, iX) ) + LepInv2
            LeptonInv(3) = LepInv3
            ConsPass = .TRUE.
            DO iFamily = 1, nSpecies / 2
              CALL CheckConservation( LeptonRes(iFamily), LeptonInv(iFamily), TestStatus, CheckErr )
              IF ( CheckErr /= 0 ) THEN
                ConsPass = .FALSE.
                EXIT
              END IF
              IF ( TestStatus == 1 ) CYCLE
              IF ( StepRefLeptonTest(iFamily,iX) == 1 &
                   .OR. ABS( LeptonRes(iFamily) ) > ABS( StepRefLeptonRes(iFamily,iX) ) ) THEN
                ConsPass = .FALSE.
                EXIT
              END IF
            END DO
            IF ( .NOT. ConsPass ) Error = 2
          END IF
          IF ( Error == 0 ) THEN
            dY_Matter(1)    = U_FP(FamilyOffset + 1, iX)
            dY_Matter(2)    = U_FP(FamilyOffset + 2, iX)
            dBeta_Matter(1) = U_FP(MomentumOffset + 1, iX)
            dBeta_Matter(2) = U_FP(MomentumOffset + 2, iX)
            dBeta_Matter(3) = U_FP(MomentumOffset + 3, iX)

            dMatter(:,iX)   = Zero
            dLim_Cap(:,iX)  = Zero
            dMatter(1:2,iX) = dY_Matter
            dMatter(4:6,iX) = dBeta_Matter
            Ye(iX)          = Ye_old(iX) - dY_Matter(1)
            Ym(iX)          = Ym_old(iX) - dY_Matter(2)
            Beta_Loc        = V_old(:,iX) - dBeta_Matter
            V(:,iX)         = Beta_Loc
            E(iX)           = Zero

            CompSum  = Ye(iX) + Ym(iX)
            BetaNorm = ComputeFluxNorm_Scalar( Beta_Loc )
            IF ( Ye(iX) < Ye_Min .OR. Ye(iX) > Ye_Max &
                 .OR. Ym(iX) < Ym_Min .OR. Ym(iX) > Ym_Max &
                 .OR. CompSum < Yp_Min .OR. CompSum > Yp_Max &
                 .OR. .NOT. ( BetaNorm <= V_Max .AND. BetaNorm < One ) ) THEN
              Error = 1
            ELSE
              StepBetaNorm(iX) = BetaNorm
              nNeedNodeC2P     = nNeedNodeC2P + 1
            END IF
          END IF
          StepPointError(iX) = Error
        END DO

        ! --- GPU Kernel A-C2P: Parallel per-(iX,iES) RecoverPrimitiveNode across all CUs ---
        IF ( nNeedNodeC2P > 0 ) THEN
          ! Explicit 1D loop over (iX, iES) to work around Cray CCE 20 not collapsing
          ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
          !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
          !$OMP PRIVATE( iX, iES, NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, CheckErr ) &
          !$OMP FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, DnuMax, MaxRecoveryIterations )
#elif defined(THORNADO_OACC)
          !$ACC PARALLEL LOOP GANG VECTOR &
          !$ACC PRIVATE( iX, iES, NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, CheckErr ) &
          !$ACC FIRSTPRIVATE( iX_Start, nPointNodes, nE_G, nES, DnuMax, MaxRecoveryIterations )
#endif
          DO iPointNode = 1, nPointNodes
            iX  = iX_Start + ( iPointNode - 1 ) / nES
            iES = iPointNode - ( iX - iX_Start ) * nES
            IF ( StepPhaseActive(iX) /= 1 .OR. StepPointError(iX) /= 0 ) CYCLE
            CALL RecoverPrimitiveNode &
              ( iX, iES, nE_G, DnuMax, V(:,iX), StepBetaNorm(iX), dMatter(4:6,iX), MaxRecoveryIterations, &
                NodeIters, NodeEnergyChg, NodeLimFam, NodeLimExch, CheckErr )
            NodeIterCount(iES,iX) = NodeIters
            NodeError(iES,iX)     = CheckErr
            NodePartial(1,iES,iX) = NodeEnergyChg
            NodePartial(2,iES,iX) = NodeLimFam
            NodePartial(3,iES,iX) = NodeLimExch(1)
            NodePartial(4,iES,iX) = NodeLimExch(2)
            NodePartial(5,iES,iX) = NodeLimExch(3)
            NodePartial(6,iES,iX) = NodeLimExch(4)
          END DO
        END IF

        ! --- GPU Kernel A-Post: Team-parallel energy/limiting reduction, EOS T(E), midpoint halving ---
        nPhaseActive = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE &
        !$OMP PRIVATE( Error, NodeErr, RecIters, nChanged, nStepNonZero, EnergyTransfer, &
        !$OMP          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, &
        !$OMP          dBeta_Matter, TempGuess, RecT, AnyChanged, AnyStepNonZero, StepFrac, NextFrac ) &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, AllowZeroStep ) &
        !$OMP REDUCTION( +: nPhaseActive )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG &
        !$ACC PRIVATE( Error, NodeErr, RecIters, nChanged, nStepNonZero, EnergyTransfer, &
        !$ACC          LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7, &
        !$ACC          dBeta_Matter, TempGuess, RecT, AnyChanged, AnyStepNonZero, StepFrac, NextFrac ) &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End, nE_G, nES, AllowZeroStep ) &
        !$ACC REDUCTION( +: nPhaseActive )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 1 ) CYCLE
          Error     = StepPointError(iX)
          TempGuess = StepTempGuess(iX)
          IF ( Error == 0 ) THEN
            EnergyTransfer = Zero
            LimF1 = Zero; LimF2 = Zero; LimF3 = Zero
            LimM4 = Zero; LimM5 = Zero; LimM6 = Zero; LimM7 = Zero
            RecIters = 0
            NodeErr  = 0
#if defined(THORNADO_OMP_OL)
            !$OMP PARALLEL DO PRIVATE( iES, iS, iFamily, NodeLimFam ) &
            !$OMP REDUCTION( MAX: NodeErr ) &
            !$OMP REDUCTION( +: RecIters, EnergyTransfer, LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7 )
#elif defined(THORNADO_OACC)
            !$ACC LOOP VECTOR PRIVATE( iES, iS, iFamily, NodeLimFam ) &
            !$ACC REDUCTION( MAX: NodeErr ) &
            !$ACC REDUCTION( +: RecIters, EnergyTransfer, LimF1, LimF2, LimF3, LimM4, LimM5, LimM6, LimM7 )
#endif
            DO iES = 1, nES
              RecIters = RecIters + NodeIterCount(iES,iX)
              IF ( NodeError(iES,iX) /= 0 ) THEN
                NodeErr = MAX( NodeErr, NodeError(iES,iX) )
                CYCLE
              END IF
              EnergyTransfer = EnergyTransfer + NodePartial(1,iES,iX)
              NodeLimFam     = NodePartial(2,iES,iX)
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
                LimM4 = LimM4 + NodePartial(3,iES,iX)
                LimM5 = LimM5 + NodePartial(4,iES,iX)
                LimM6 = LimM6 + NodePartial(5,iES,iX)
                LimM7 = LimM7 + NodePartial(6,iES,iX)
              END IF
            END DO
            WorkCounts(iWork_RecoverySteps,iX) = WorkCounts(iWork_RecoverySteps,iX) + RecIters
            Error = NodeErr
            IF ( Error == 0 ) THEN
              dBeta_Matter   = dMatter(4:6,iX)
              dMatter(3,iX)  = EnergyTransfer
              dLim_Cap(1,iX) = LimF1
              dLim_Cap(2,iX) = LimF2
              dLim_Cap(3,iX) = LimF3
              dLim_Cap(4,iX) = LimM4
              dLim_Cap(5,iX) = LimM5
              dLim_Cap(6,iX) = LimM6
              dLim_Cap(7,iX) = LimM7
              E(iX)          = E_old(iX) - EnergyTransfer &
                             + DOT_PRODUCT( V_old(:,iX), dBeta_Matter ) &
                             - Half * DOT_PRODUCT( dBeta_Matter, dBeta_Matter )
              CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE &
                ( D_old(iX), E(iX), Ye(iX), Ym(iX), &
                  T(iX), TempGuess, Error )
            ELSE
              T(iX) = Zero
            END IF
          END IF
          RecT = T(iX)

          nChanged     = 0
          nStepNonZero = 0
#if defined(THORNADO_OMP_OL)
          !$OMP PARALLEL DO PRIVATE( iFP ) REDUCTION( +: nChanged, nStepNonZero )
#elif defined(THORNADO_OACC)
          !$ACC LOOP VECTOR PRIVATE( iFP ) REDUCTION( +: nChanged, nStepNonZero )
#endif
          DO iFP = 1, nVar_FP
            IF ( U_FP(iFP,iX) /= U_Base(iFP,iX) ) nChanged     = nChanged + 1
            IF ( dU_Try(iFP,iX) /= Zero )         nStepNonZero = nStepNonZero + 1
          END DO
          AnyChanged     = ( nChanged > 0 )
          AnyStepNonZero = ( nStepNonZero > 0 )

          IF ( Error == 0 ) THEN
            IF ( ( .NOT. AnyChanged ) .AND. AnyStepNonZero .AND. .NOT. AllowZeroStep ) THEN
              StepPointError(iX)  = 2
              StepPhaseActive(iX) = -1
            ELSE
#if defined(THORNADO_OMP_OL)
              !$OMP PARALLEL DO PRIVATE( iFP )
#elif defined(THORNADO_OACC)
              !$ACC LOOP VECTOR PRIVATE( iFP )
#endif
              DO iFP = 1, nVar_FP
                IF ( AnyChanged ) THEN
                  dU_Try(iFP,iX) = U_FP(iFP,iX) - U_Base(iFP,iX)
                ELSE
                  dU_Try(iFP,iX) = Zero
                END IF
              END DO
              T_Guess(iX)         = RecT
              T(iX)               = RecT
              HasGuessT(iX)       = .TRUE.
              StepPointError(iX)  = 0
              StepPhaseActive(iX) = 2
            END IF
            CYCLE
          END IF

          WorkCounts(iWork_AdmissibilityRejections,iX) = WorkCounts(iWork_AdmissibilityRejections,iX) + 1
          StepFrac = StepFraction(iX)
          NextFrac = Half * StepFrac
          IF ( NextFrac <= Zero .OR. NextFrac == StepFrac .OR. .NOT. AnyChanged ) THEN
            StepPointError(iX)  = 2
            StepPhaseActive(iX) = -1
          ELSE
            StepFraction(iX)   = NextFrac
            StepPointError(iX) = 0
            nPhaseActive       = nPhaseActive + 1
          END IF
        END DO
      END DO

      IF ( iStepPhase == 1 ) THEN
        ! --- GPU Kernel A1-End: Store verified G_FP/F_FP across (iX, iFP) and prepare Phase 2 ---
        ! Explicit 1D loop over (iX, iFP) to work around Cray CCE 20 not collapsing
        ! multi-dimensional OpenMP offload loops correctly under THORNADO_OMP_OL.
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO PRIVATE( iX, iFP ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iFP ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointCoords, nVar_FP )
#endif
        DO iPointCoord = 1, nPointCoords
          iX  = iX_Start + ( iPointCoord - 1 ) / nVar_FP
          iFP = iPointCoord - ( iX - iX_Start ) * nVar_FP
          IF ( StepPhaseActive(iX) /= 2 ) CYCLE
          G_FP(iFP,iX) = U_FP(iFP,iX)
          F_FP(iFP,iX) = dU_Try(iFP,iX)
          IF ( StepWasInitialHistory(iX) ) THEN
            GVEC(iFP,1,iX) = G_FP(iFP,iX)
            FVEC(iFP,1,iX) = F_FP(iFP,iX)
          ELSE
            U_FP(iFP,iX) = U_Base(iFP,iX)
          END IF
        END DO

        nNeedAnderson = 0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedAnderson )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC FIRSTPRIVATE( iX_Start, iX_End ) REDUCTION( +: nNeedAnderson )
#endif
        DO iX = iX_Start, iX_End
          IF ( StepPhaseActive(iX) /= 2 ) CYCLE
          IF ( StepWasInitialHistory(iX) ) THEN
            nHistPt(iX)         = 1
            StepPhaseActive(iX) = 0
          ELSE
            StepFailReason(iX)   = iReason_AndersonFailed
            StepKeepMapState(iX) = .FALSE.
            StepPhaseActive(iX)  = 1
            nNeedAnderson        = nNeedAnderson + 1
          END IF
        END DO
        IF ( nNeedAnderson == 0 ) EXIT
      END IF
    END DO

    ! --- GPU Kernel A-Fin: Commit accepted iteration or failure status per point ---
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP FIRSTPRIVATE( iX_Start, iX_End )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( iX_Start, iX_End )
#endif
    DO iX = iX_Start, iX_End
      IF ( PointStatus(iX) /= 1 ) CYCLE
      IF ( StepPointError(iX) /= 0 ) THEN
        StatusCode(iX)  = StepPointError(iX)
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = StepFailReason(iX)
        PointStatus(iX) = -1
        CYCLE
      END IF
      InitEval(iX)                 = .FALSE.
      IterCount(iX)                = IterCount(iX) + 1
      WorkCounts(iWork_Updates,iX) = WorkCounts(iWork_Updates,iX) + 1
    END DO
  END SUBROUTINE AdvanceCoupledAnderson_Range

END MODULE TwoMoment_BalancedAndersonModule_OrderV
