MODULE TwoMoment_UtilitiesModule

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two, Three, Five, Third, &
    SqrtTiny, FourPi
  USE UnitsModule, ONLY: &
    UnitsActive, &
    SpeedOfLight, &
    PlanckConstant, &
    MeV
  USE QuadratureModule, ONLY: &
    GetQuadrature
  USE ProgramHeaderModule, ONLY: &
    nDOFZ, nDOFX, nDOFE, &
    nNodes, nDimsX
  USE ReferenceElementModuleE, ONLY: &
    WeightsE
  USE ReferenceElementModuleX, ONLY: &
    nDOFX_X1, nDOFX_X2, nDOFX_X3, &
    WeightsX_q, &
    WeightsX_X1, &
    WeightsX_X2, &
    WeightsX_X3
  USE ReferenceElementModuleX_Lagrange, ONLY: &
    dLXdX1_q, LX_X1_Dn, LX_X1_Up, &
    dLXdX2_q, LX_X2_Dn, LX_X2_Up, &
    dLXdX3_q, LX_X3_Dn, LX_X3_Up
  USE MeshModule, ONLY: &
    MeshX, &
    MeshE, &
    NodeCoordinate, &
    BatchX3_Active, &
    BatchX3_dX1, &
    BatchX3_dX2
  USE GeometryFieldsModule, ONLY: &
    nGF, &
    iGF_h_1, &
    iGF_h_2, &
    iGF_h_3, &
    iGF_Gm_dd_11, &
    iGF_Gm_dd_22, &
    iGF_Gm_dd_33, &
    iGF_SqrtGm
  USE FluidFieldsModule, ONLY: &
    nCF, iCF_D, iCF_S1, iCF_S2, iCF_S3, iCF_E, iCF_Ne, iCF_Nm, &
    nPF, iPF_D, iPF_V1, iPF_V2, iPF_V3, iPF_E, iPF_Ne, iPF_Nm
  USE Euler_UtilitiesModule_NonRelativistic, ONLY: &
    ComputePrimitive_Euler_NonRelativistic
  USE RadiationFieldsModule, ONLY: &
    nSpecies, &
    nCR, iCR_N, iCR_G1, iCR_G2, iCR_G3, &
    nPR, iPR_D, iPR_I1, iPR_I2, iPR_I3, &
    nAR, iAR_F, iAR_K , iAR_Q, &
    nGR, iGR_N, iGR_G1, iGR_G2, iGR_G3, &
         iGR_D, iGR_I1, iGR_I2, iGR_I3, &
         iGR_E, iGR_P1, iGR_P2, iGR_P3, &
         iGR_S11, iGR_S12, iGR_S13, &
         iGR_S22, iGR_S23, iGR_S33, &
         iGR_J, iGR_H1, iGR_H2, iGR_H3, &
         iGR_RMS, iGR_F, iGR_K, iGR_Q
  USE TwoMoment_ClosureModule, ONLY: &
    FluxFactor, &
    EddingtonFactor, &
    HeatFluxFactor
  USE TwoMoment_TimersModule, ONLY: &
    TimersStart, &
    TimersStop, &
    Timer_Streaming_NumericalFlux_InOut, &
    Timer_Streaming_NumericalFlux_RHS, &
    Timer_Streaming_NumericalFlux_LS, &
    Timer_Streaming_NumericalFlux_Update, &
    Timer_Streaming_LinearAlgebra
  USE LinearAlgebraModule, ONLY: &
    MatrixMatrixMultiply, &
    EigenvaluesSymmetric3, &
    VectorNorm2_Kernel
  USE ArrayUtilitiesModule, ONLY: IsFiniteDP


  USE TwoMoment_ClosureModule, ONLY: &
    SafeDivDP, ComputeFluxNorm_Scalar, ComputeVectorNorm3_Scalar, &
    ComputeMinerboTensor_Scalar, ProjectRadiationCone_Scalar, ProjectRadiationCone_Pure, &
    ComputeMinerboPressureDotBeta_Scalar, ComputeMinerboPressureIncDotBeta_Scalar

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: RecoverIncoming_TwoMoment
  PUBLIC :: RecoverIncoming_TwoMoment_Scalar
  PUBLIC :: InitializeIncomingRadiation_Node
  PUBLIC :: InitializeIncomingRadiation_Scalar
  PUBLIC :: InitializeComputePrimitive_TwoMoment
  PUBLIC :: FinalizeComputePrimitive_TwoMoment
  PUBLIC :: ComputePrimitive_TwoMoment
  PUBLIC :: ComputePrimitive_TwoMoment_Scalar
  PUBLIC :: ComputeConserved_TwoMoment
  PUBLIC :: ComputeFromConserved_TwoMoment
  PUBLIC :: ComputeTimeStep_TwoMoment
  PUBLIC :: ComputeTimeStep_TwoMoment_Realizability
  PUBLIC :: Flux_E
  PUBLIC :: Flux_X1
  PUBLIC :: Flux_X2
  PUBLIC :: Flux_X3
  PUBLIC :: ComputeEddingtonTensorComponents_uu
  PUBLIC :: ComputeEddingtonTensorComponents_dd
  PUBLIC :: EddingtonTensorComponents_dd
  PUBLIC :: ComputeEddingtonTensorComponents_ud
  PUBLIC :: ComputeHeatFluxTensorComponents_udd
  PUBLIC :: NumericalFlux_LLF
  PUBLIC :: ComputeWeakDerivatives_X1
  PUBLIC :: ComputeWeakDerivatives_X2
  PUBLIC :: ComputeWeakDerivatives_X3
  PUBLIC :: FaceVelocity_X1
  PUBLIC :: FaceVelocity_X2
  PUBLIC :: FaceVelocity_X3
  PUBLIC :: EulerianEnergyMoments

  INTERFACE ComputePrimitive_TwoMoment
    MODULE PROCEDURE ComputePrimitive_TwoMoment_Scalar_Richardson
    MODULE PROCEDURE ComputePrimitive_TwoMoment_Vector
  END INTERFACE ComputePrimitive_TwoMoment

CONTAINS


  SUBROUTINE InitializeIncomingRadiation_Scalar &
    ( NF1, NF2, NF3, NF4, Est1, Est2, Est3, Est4, B1, B2, B3, DnuMax, MaxIterations, &
      DI1, DI2, DI3, DI4, Res1, Res2, Res3, Res4, &
      LimExch1, LimExch2, LimExch3, LimExch4, dLim1, dLim2, dLim3, dLim4, &
      BinIterations, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Pure-scalar single energy-species node incoming C2P recovery, entry cone
    ! limiting, and forward-map roundoff residual (zero local stack arrays).
    REAL(DP), INTENT(in)  :: NF1, NF2, NF3, NF4, Est1, Est2, Est3, Est4, B1, B2, B3, DnuMax
    INTEGER,  INTENT(in)  :: MaxIterations
    REAL(DP), INTENT(out) :: DI1, DI2, DI3, DI4, Res1, Res2, Res3, Res4
    REAL(DP), INTENT(out) :: LimExch1, LimExch2, LimExch3, LimExch4
    REAL(DP), INTENT(out) :: dLim1, dLim2, dLim3, dLim4
    INTEGER,  INTENT(out) :: BinIterations, Error

    REAL(DP) :: Rec1, Rec2, Rec3, Rec4, Proj1, Proj2, Proj3, Proj4
    REAL(DP) :: Fwd1, Fwd2, Fwd3, Fwd4, PB1, PB2, PB3, FluxDot, FluxNorm
    REAL(DP) :: dDnu, dInu1, dInu2, dInu3, AlphaVal, Kappa1, Kappa2, Kappa3
    LOGICAL  :: MovingFrame, InsideCone, UseEst
    INTEGER  :: BinError

    DI1 = Est1; DI2 = Est2; DI3 = Est3; DI4 = Est4
    Res1 = Zero; Res2 = Zero; Res3 = Zero; Res4 = Zero
    LimExch1 = Zero; LimExch2 = Zero; LimExch3 = Zero; LimExch4 = Zero
    dLim1 = Zero; dLim2 = Zero; dLim3 = Zero; dLim4 = Zero
    BinIterations = 0
    Error         = 1

    IF ( .NOT. ( IsFiniteDP( NF1 ) .AND. IsFiniteDP( NF2 ) .AND. IsFiniteDP( NF3 ) .AND. IsFiniteDP( NF4 ) &
                 .AND. IsFiniteDP( Est1 ) .AND. IsFiniteDP( Est2 ) .AND. IsFiniteDP( Est3 ) .AND. IsFiniteDP( Est4 ) &
                 .AND. IsFiniteDP( B1 ) .AND. IsFiniteDP( B2 ) .AND. IsFiniteDP( B3 ) &
                 .AND. IsFiniteDP( DnuMax ) ) ) RETURN
    IF ( DnuMax <= Zero .OR. DnuMax > One ) RETURN

    MovingFrame = ( B1 /= Zero .OR. B2 /= Zero .OR. B3 /= Zero )
    UseEst      = ( MovingFrame .AND. Est1 > Zero .AND. NF1 > Zero )
    CALL RecoverIncoming_TwoMoment_Scalar &
      ( NF1, NF2, NF3, NF4, B1, B2, B3, DnuMax, MaxIterations, &
        UseEst, Est1, Est2, Est3, Est4, Rec1, Rec2, Rec3, Rec4, BinIterations, BinError )
    IF ( BinError /= 0 ) THEN
      Error = BinError
      RETURN
    END IF

    FluxNorm   = ComputeVectorNorm3_Scalar( Rec2, Rec3, Rec4 )
    InsideCone = ( Rec1 >= Zero .AND. Rec1 <= DnuMax &
                   .AND. ABS( Rec2 ) <= Rec1 .AND. ABS( Rec3 ) <= Rec1 .AND. ABS( Rec4 ) <= Rec1 &
                   .AND. FluxNorm <= Rec1 )
    IF ( InsideCone ) THEN
      DI1 = Rec1; DI2 = Rec2; DI3 = Rec3; DI4 = Rec4
    ELSE
      CALL ProjectRadiationCone_Pure( Rec1, Rec2, Rec3, Rec4, DnuMax, Proj1, Proj2, Proj3, Proj4 )
      DI1 = Proj1; DI2 = Proj2; DI3 = Proj3; DI4 = Proj4
      IF ( FluxNorm <= Rec1 .AND. Rec1 >= Zero ) THEN
        dDnu  = Proj1 - Rec1
        dInu1 = Proj2 - Rec2
        dInu2 = Proj3 - Rec3
        dInu3 = Proj4 - Rec4
        CALL ComputeMinerboPressureIncDotBeta_Scalar &
          ( Rec1, Rec2, Rec3, Rec4, dDnu, dInu1, dInu2, dInu3, &
            Proj1, Proj2, Proj3, Proj4, B1, B2, B3, Zero, Zero, Zero, &
            Kappa1, Kappa2, Kappa3, Error )
        IF ( Error /= 0 ) RETURN
        AlphaVal = B1 * dInu1 + B2 * dInu2 + B3 * dInu3
        dLim1    = dDnu + AlphaVal
        dLim2    = dInu1 + Kappa1
        dLim3    = dInu2 + Kappa2
        dLim4    = dInu3 + Kappa3
        LimExch1 = dDnu + Two * AlphaVal
        LimExch2 = dLim2 + B1 * dDnu
        LimExch3 = dLim3 + B2 * dDnu
        LimExch4 = dLim4 + B3 * dDnu
      ELSE
        IF ( MovingFrame ) THEN
          CALL ComputeMinerboPressureDotBeta_Scalar( Proj1, Proj2, Proj3, Proj4, B1, B2, B3, PB1, PB2, PB3, Error )
          IF ( Error /= 0 ) RETURN
          FluxDot = B1 * Proj2 + B2 * Proj3 + B3 * Proj4
          Fwd1    = Proj1 + FluxDot
          Fwd2    = Proj2 + PB1
          Fwd3    = Proj3 + PB2
          Fwd4    = Proj4 + PB3
          dLim1   = Fwd1 - NF1
          dLim2   = Fwd2 - NF2
          dLim3   = Fwd3 - NF3
          dLim4   = Fwd4 - NF4
        ELSE
          dLim1   = Proj1 - NF1
          dLim2   = Proj2 - NF2
          dLim3   = Proj3 - NF3
          dLim4   = Proj4 - NF4
        END IF
      END IF
    END IF

    IF ( MovingFrame ) THEN
      CALL ComputeMinerboPressureDotBeta_Scalar( DI1, DI2, DI3, DI4, B1, B2, B3, PB1, PB2, PB3, Error )
      IF ( Error /= 0 ) RETURN
      FluxDot = B1 * DI2 + B2 * DI3 + B3 * DI4
      Res1    = ( DI1 + FluxDot ) - ( NF1 + dLim1 )
      Res2    = ( DI2 + PB1 )     - ( NF2 + dLim2 )
      Res3    = ( DI3 + PB2 )     - ( NF3 + dLim3 )
      Res4    = ( DI4 + PB3 )     - ( NF4 + dLim4 )
    ELSE
      Res1    = DI1 - ( NF1 + dLim1 )
      Res2    = DI2 - ( NF2 + dLim2 )
      Res3    = DI3 - ( NF3 + dLim3 )
      Res4    = DI4 - ( NF4 + dLim4 )
    END IF
    Error = 0
  END SUBROUTINE InitializeIncomingRadiation_Scalar


  SUBROUTINE InitializeIncomingRadiation_Node &
    ( NF_Node, Estimate_Node, Beta, DnuMax, MaxIterations, &
      DI_In_Node, C2P_Res_Node, Lim_Exch_Node, dNF_Lim_Node, &
      BinIterations, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: MaxIterations
    REAL(DP), INTENT(in)  :: NF_Node(4), Estimate_Node(4), Beta(3), DnuMax
    REAL(DP), INTENT(out) :: DI_In_Node(4), C2P_Res_Node(4)
    REAL(DP), INTENT(out) :: Lim_Exch_Node(4), dNF_Lim_Node(4)
    INTEGER,  INTENT(out) :: BinIterations, Error

    CALL InitializeIncomingRadiation_Scalar &
      ( NF_Node(1), NF_Node(2), NF_Node(3), NF_Node(4), &
        Estimate_Node(1), Estimate_Node(2), Estimate_Node(3), Estimate_Node(4), &
        Beta(1), Beta(2), Beta(3), DnuMax, MaxIterations, &
        DI_In_Node(1), DI_In_Node(2), DI_In_Node(3), DI_In_Node(4), &
        C2P_Res_Node(1), C2P_Res_Node(2), C2P_Res_Node(3), C2P_Res_Node(4), &
        Lim_Exch_Node(1), Lim_Exch_Node(2), Lim_Exch_Node(3), Lim_Exch_Node(4), &
        dNF_Lim_Node(1), dNF_Lim_Node(2), dNF_Lim_Node(3), dNF_Lim_Node(4), &
        BinIterations, Error )
  END SUBROUTINE InitializeIncomingRadiation_Node


  SUBROUTINE RecoverIncoming_TwoMoment_Scalar &
    ( NF1, NF2, NF3, NF4, B1, B2, B3, DnuMax, MaxIterations, &
      UseEstimate, Est1, Est2, Est3, Est4, DI1, DI2, DI3, DI4, Iterations, Error )
    ! Pure-scalar wrapper around Thornado's existing Anderson C2P
    ! (ComputePrimitive_TwoMoment_Scalar), with zero local stack arrays.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: NF1, NF2, NF3, NF4, B1, B2, B3, DnuMax
    INTEGER,  INTENT(in)  :: MaxIterations
    LOGICAL,  INTENT(in)  :: UseEstimate
    REAL(DP), INTENT(in)  :: Est1, Est2, Est3, Est4
    REAL(DP), INTENT(out) :: DI1, DI2, DI3, DI4
    INTEGER,  INTENT(out) :: Iterations, Error

    REAL(DP), PARAMETER :: LightconeRoundoffTolerance = 8.0_DP * EPSILON( One )
    REAL(DP), PARAMETER :: SubnormalScale             = 18446744073709551616.0_DP
    INTEGER  :: nIterations, AndersonError, iAdjust
    REAL(DP) :: NF_Scale, ScaleFactor, NF_S1, NF_S2, NF_S3, NF_S4
    REAL(DP) :: DI_S1, DI_S2, DI_S3, DI_S4, Est_S1, Est_S2, Est_S3, Est_S4, BetaNorm
    REAL(DP) :: FluxNorm, ConeScale
    LOGICAL  :: HaveScaledEstimate

    Error      = 1
    Iterations = 0
    DI1 = Zero; DI2 = Zero; DI3 = Zero; DI4 = Zero

    IF ( .NOT. ( IsFiniteDP( NF1 ) .AND. IsFiniteDP( NF2 ) &
                 .AND. IsFiniteDP( NF3 ) .AND. IsFiniteDP( NF4 ) ) ) RETURN
    IF ( .NOT. ( IsFiniteDP( B1 ) .AND. IsFiniteDP( B2 ) .AND. IsFiniteDP( B3 ) ) ) RETURN
    IF ( .NOT. IsFiniteDP( DnuMax ) ) RETURN
    IF ( DnuMax <= Zero .OR. DnuMax > One .OR. MaxIterations < 1 ) RETURN

    BetaNorm = ComputeVectorNorm3_Scalar( B1, B2, B3 )
    IF ( BetaNorm >= One ) RETURN
    IF ( ( NF1 /= Zero .OR. NF2 /= Zero .OR. NF3 /= Zero .OR. NF4 /= Zero ) .AND. NF1 <= Zero ) THEN
      Error = 6
      RETURN
    END IF
    IF ( ( NF1 == Zero .AND. NF2 == Zero .AND. NF3 == Zero .AND. NF4 == Zero ) &
         .OR. ( B1 == Zero .AND. B2 == Zero .AND. B3 == Zero ) ) THEN
      DI1 = NF1; DI2 = NF2; DI3 = NF3; DI4 = NF4
      Error = 0
      RETURN
    END IF

    NF_Scale = MAX( ABS( NF1 ), ABS( NF2 ), ABS( NF3 ), ABS( NF4 ) )
    IF ( NF_Scale < TINY( One ) ) THEN
      ScaleFactor = NF_Scale * SubnormalScale
      NF_S1       = ( NF1 * SubnormalScale ) / ScaleFactor
      NF_S2       = ( NF2 * SubnormalScale ) / ScaleFactor
      NF_S3       = ( NF3 * SubnormalScale ) / ScaleFactor
      NF_S4       = ( NF4 * SubnormalScale ) / ScaleFactor
    ELSE
      NF_S1 = NF1 / NF_Scale
      NF_S2 = NF2 / NF_Scale
      NF_S3 = NF3 / NF_Scale
      NF_S4 = NF4 / NF_Scale
    END IF
    HaveScaledEstimate = .FALSE.
    IF ( UseEstimate .AND. Est1 > Zero ) THEN
      IF ( NF_Scale < TINY( One ) ) THEN
        Est_S1 = ( Est1 * SubnormalScale ) / ( NF_Scale * SubnormalScale )
        Est_S2 = ( Est2 * SubnormalScale ) / ( NF_Scale * SubnormalScale )
        Est_S3 = ( Est3 * SubnormalScale ) / ( NF_Scale * SubnormalScale )
        Est_S4 = ( Est4 * SubnormalScale ) / ( NF_Scale * SubnormalScale )
      ELSE
        Est_S1 = Est1 / NF_Scale
        Est_S2 = Est2 / NF_Scale
        Est_S3 = Est3 / NF_Scale
        Est_S4 = Est4 / NF_Scale
      END IF
      HaveScaledEstimate = IsFiniteDP( Est_S1 ) .AND. IsFiniteDP( Est_S2 ) &
                           .AND. IsFiniteDP( Est_S3 ) .AND. IsFiniteDP( Est_S4 )
    END IF
    IF ( HaveScaledEstimate ) THEN
      CALL ComputePrimitive_TwoMoment_Scalar &
        ( NF_S1, NF_S2, NF_S3, NF_S4, DI_S1, DI_S2, DI_S3, DI_S4, &
          B1, B2, B3, One, One, One, nIterations, &
          MaxIterations_Option = MaxIterations, Error_Option = AndersonError, &
          EstD_Option = Est_S1, EstI1_Option = Est_S2, EstI2_Option = Est_S3, EstI3_Option = Est_S4 )
    ELSE
      CALL ComputePrimitive_TwoMoment_Scalar &
        ( NF_S1, NF_S2, NF_S3, NF_S4, DI_S1, DI_S2, DI_S3, DI_S4, &
          B1, B2, B3, One, One, One, nIterations, &
          MaxIterations_Option = MaxIterations, Error_Option = AndersonError )
    END IF
    Error      = AndersonError
    Iterations = nIterations
    IF ( AndersonError /= 0 ) RETURN
    DI1 = DI_S1 * NF_Scale
    DI2 = DI_S2 * NF_Scale
    DI3 = DI_S3 * NF_Scale
    DI4 = DI_S4 * NF_Scale
    ! Guard 1-ULP rescaling overshoot in 2D/3D (or under -h fp2=approx) when
    ! NF_Scale multiplication rounds |DI2:4| slightly above DI1 on the light cone.
    IF ( DI1 > Zero ) THEN
      FluxNorm = ComputeVectorNorm3_Scalar( DI2, DI3, DI4 )
      IF ( FluxNorm > DI1 .AND. FluxNorm <= DI1 * ( One + LightconeRoundoffTolerance ) ) THEN
        DO iAdjust = 1, 3
          IF ( ABS( DI2 ) > DI1 ) DI2 = SIGN( DI1, DI2 )
          IF ( ABS( DI3 ) > DI1 ) DI3 = SIGN( DI1, DI3 )
          IF ( ABS( DI4 ) > DI1 ) DI4 = SIGN( DI1, DI4 )
          FluxNorm = ComputeVectorNorm3_Scalar( DI2, DI3, DI4 )
          IF ( FluxNorm <= DI1 ) EXIT
          IF ( FluxNorm < TINY( One ) ) THEN
            ConeScale = NEAREST( ( DI1 * SubnormalScale ) / ( FluxNorm * SubnormalScale ), -One )
          ELSE
            ConeScale = NEAREST( DI1 / FluxNorm, -One )
          END IF
          IF ( iAdjust >= 2 ) ConeScale = MIN( ConeScale, One - 4.0_DP * EPSILON( One ) )
          IF ( ConeScale >= One ) ConeScale = NEAREST( One, -One )
          DI2      = ConeScale * DI2
          DI3      = ConeScale * DI3
          DI4      = ConeScale * DI4
          FluxNorm = ComputeVectorNorm3_Scalar( DI2, DI3, DI4 )
          IF ( FluxNorm <= DI1 ) EXIT
        END DO
      END IF
    END IF
  END SUBROUTINE RecoverIncoming_TwoMoment_Scalar


  SUBROUTINE RecoverIncoming_TwoMoment &
    ( NF, Beta, DnuMax, MaxIterations, DI, Iterations, Error, Estimate_Option )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)           :: NF(4), Beta(3), DnuMax
    INTEGER,  INTENT(in)           :: MaxIterations
    REAL(DP), INTENT(out)          :: DI(4)
    INTEGER,  INTENT(out)          :: Iterations, Error
    REAL(DP), INTENT(in), OPTIONAL :: Estimate_Option(4)

    LOGICAL  :: UseEst
    REAL(DP) :: E1, E2, E3, E4

    UseEst = PRESENT( Estimate_Option )
    IF ( UseEst ) THEN
      E1 = Estimate_Option(1); E2 = Estimate_Option(2); E3 = Estimate_Option(3); E4 = Estimate_Option(4)
    ELSE
      E1 = Zero; E2 = Zero; E3 = Zero; E4 = Zero
    END IF
    CALL RecoverIncoming_TwoMoment_Scalar &
      ( NF(1), NF(2), NF(3), NF(4), Beta(1), Beta(2), Beta(3), DnuMax, MaxIterations, &
        UseEst, E1, E2, E3, E4, DI(1), DI(2), DI(3), DI(4), Iterations, Error )
  END SUBROUTINE RecoverIncoming_TwoMoment



  SUBROUTINE InitializeComputePrimitive_TwoMoment
  END SUBROUTINE InitializeComputePrimitive_TwoMoment

  SUBROUTINE FinalizeComputePrimitive_TwoMoment
  END SUBROUTINE FinalizeComputePrimitive_TwoMoment

  SUBROUTINE ComputePrimitive_TwoMoment_Vector &
    ( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, PositionIndexZ, nIterations_Option )

    REAL(DP), DIMENSION(:), INTENT(in)  :: N, G_d_1, G_d_2, G_d_3
    REAL(DP), DIMENSION(:), INTENT(out) :: D, I_u_1, I_u_2, I_u_3
    REAL(DP), DIMENSION(:), INTENT(in)  :: V_u_1, V_u_2, V_u_3
    REAL(DP), DIMENSION(:), INTENT(in)  :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    INTEGER,  DIMENSION(:), INTENT(in)  :: PositionIndexZ
    INTEGER,  DIMENSION(:), INTENT(out), OPTIONAL :: nIterations_Option

    INTEGER :: nZ, nX

    nZ = SIZE( N, 1 )
    nX = SIZE( V_u_1, 1 )

    CALL TimersStart( Timer_Streaming_NumericalFlux_RHS )

    ! Forward to explicit-shape workers so Cray CCE 20 does not emit per-call
    ! dope-vector hipMemcpyHtoD (__amd_rocclr_copyBuffer) launches for the 16
    ! assumed-shape dummy arguments.
    IF ( PRESENT( nIterations_Option ) ) THEN
      CALL ComputePrimitive_TwoMoment_Vector_WithIters &
             ( nZ, nX, N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, &
               V_u_1, V_u_2, V_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
               PositionIndexZ, nIterations_Option )
    ELSE
      CALL ComputePrimitive_TwoMoment_Vector_NoIters &
             ( nZ, nX, N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, &
               V_u_1, V_u_2, V_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
               PositionIndexZ )
    END IF

    CALL TimersStop( Timer_Streaming_NumericalFlux_RHS )

  END SUBROUTINE ComputePrimitive_TwoMoment_Vector


  SUBROUTINE ComputePrimitive_TwoMoment_Vector_WithIters &
    ( nZ, nX, N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, &
      V_u_1, V_u_2, V_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      PositionIndexZ, nIterations )

    INTEGER,  INTENT(in)  :: nZ, nX
    REAL(DP), INTENT(in)  :: N(nZ), G_d_1(nZ), G_d_2(nZ), G_d_3(nZ)
    REAL(DP), INTENT(out) :: D(nZ), I_u_1(nZ), I_u_2(nZ), I_u_3(nZ)
    REAL(DP), INTENT(in)  :: V_u_1(nX), V_u_2(nX), V_u_3(nX)
    REAL(DP), INTENT(in)  :: Gm_dd_11(nX), Gm_dd_22(nX), Gm_dd_33(nX)
    INTEGER,  INTENT(in)  :: PositionIndexZ(nZ)
    INTEGER,  INTENT(out) :: nIterations(nZ)

    INTEGER,  PARAMETER :: MaxIterations = 100
    REAL(DP), PARAMETER :: Rtol = 1.0d-08

    INTEGER  :: iX, iZ, k
    LOGICAL  :: CONVERGED
    REAL(DP) :: N_loc, G1_loc, G2_loc, G3_loc
    REAL(DP) :: V1_loc, V2_loc, V3_loc
    REAL(DP) :: Gm11_loc, Gm22_loc, Gm33_loc
    REAL(DP) :: InvGm11, InvGm22, InvGm33
    REAL(DP) :: D_loc, I1_loc, I2_loc, I3_loc, Id1, Id2, Id3
    REAL(DP) :: FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV
    REAL(DP) :: A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG
    ! Pure scalar M=2 Anderson history (eliminates GPU private-stack array spill)
    REAL(DP) :: G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3
    REAL(DP) :: G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3
    REAL(DP) :: Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3
    REAL(DP) :: Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2
    REAL(DP) :: ResidualSq, NativeSq, RtolSq, StateScale, AmScale

    RtolSq = Rtol * Rtol

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP FIRSTPRIVATE( nZ, RtolSq ) &
    !$OMP PRIVATE( iX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$OMP          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$OMP          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$OMP          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$OMP          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$OMP          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$OMP          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$OMP          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$OMP          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$OMP          ResidualSq, NativeSq, StateScale, AmScale )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( nZ, RtolSq ) &
    !$ACC PRIVATE( iX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$ACC          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$ACC          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$ACC          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$ACC          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$ACC          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$ACC          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$ACC          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$ACC          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$ACC          ResidualSq, NativeSq, StateScale, AmScale ) &
    !$ACC PRESENT( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, &
    !$ACC          V_u_1, V_u_2, V_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
    !$ACC          PositionIndexZ, nIterations )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$OMP          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$OMP          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$OMP          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$OMP          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$OMP          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$OMP          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$OMP          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$OMP          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$OMP          ResidualSq, NativeSq, StateScale, AmScale )
#endif
    DO iZ = 1, nZ
      N_loc  = N    (iZ)
      G1_loc = G_d_1(iZ)
      G2_loc = G_d_2(iZ)
      G3_loc = G_d_3(iZ)
      IF ( N_loc == Zero .AND. G1_loc == Zero .AND. G2_loc == Zero .AND. G3_loc == Zero ) THEN
        D    (iZ) = Zero
        I_u_1(iZ) = Zero
        I_u_2(iZ) = Zero
        I_u_3(iZ) = Zero
        nIterations(iZ) = 0
        CYCLE
      END IF

      iX       = PositionIndexZ(iZ)
      Gm11_loc = Gm_dd_11(iX)
      Gm22_loc = Gm_dd_22(iX)
      Gm33_loc = Gm_dd_33(iX)
      InvGm11  = One / Gm11_loc
      InvGm22  = One / Gm22_loc
      InvGm33  = One / Gm33_loc
      V1_loc   = V_u_1(iX)
      V2_loc   = V_u_2(iX)
      V3_loc   = V_u_3(iX)

      IF ( V1_loc == Zero .AND. V2_loc == Zero .AND. V3_loc == Zero ) THEN
        D    (iZ) = N_loc
        I_u_1(iZ) = G1_loc * InvGm11
        I_u_2(iZ) = G2_loc * InvGm22
        I_u_3(iZ) = G3_loc * InvGm33
        nIterations(iZ) = 1
        CYCLE
      END IF

      StateScale    = MAX( ABS(N_loc), ABS(G1_loc), ABS(G2_loc), ABS(G3_loc) )
      IF ( StateScale > Zero ) THEN
        NativeSq = SafeDivDP( N_loc,  StateScale )**2 &
                 + SafeDivDP( G1_loc, StateScale )**2 &
                 + SafeDivDP( G2_loc, StateScale )**2 &
                 + SafeDivDP( G3_loc, StateScale )**2
      ELSE
        NativeSq = Zero
      END IF
      N_minus_vDotG = N_loc - ( V1_loc*G1_loc + V2_loc*G2_loc + V3_loc*G3_loc )

      D_loc  = N_loc
      Id1    = G1_loc
      Id2    = G2_loc
      Id3    = G3_loc
      I1_loc = Id1 * InvGm11
      I2_loc = Id2 * InvGm22
      I3_loc = Id3 * InvGm33

      G1_0 = Zero; G1_1 = Zero; G1_2 = Zero; G1_3 = Zero
      F1_0 = Zero; F1_1 = Zero; F1_2 = Zero; F1_3 = Zero

      k         = 0
      CONVERGED = .FALSE.
      DO WHILE( .NOT. CONVERGED .AND. k < MaxIterations )
        k = k + 1

        FF    = FluxFactor( D_loc, I1_loc, I2_loc, I3_loc, Gm11_loc, Gm22_loc, Gm33_loc )
        INorm = ComputeVectorNorm3_Scalar &
                  ( SQRT( MAX( Gm11_loc, Zero ) ) * I1_loc, &
                    SQRT( MAX( Gm22_loc, Zero ) ) * I2_loc, &
                    SQRT( MAX( Gm33_loc, Zero ) ) * I3_loc )
        IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
          A_d_1 = Third * Gm11_loc * V1_loc
          A_d_2 = Third * Gm22_loc * V2_loc
          A_d_3 = Third * Gm33_loc * V3_loc
        ELSE
          EF     = EddingtonFactor( D_loc, FF )
          a_Edd  = Half * ( One - EF )
          b_Edd  = Half * ( Three * EF - One )
          h_d_1  = SafeDivDP( Gm11_loc * I1_loc, INorm )
          h_d_2  = SafeDivDP( Gm22_loc * I2_loc, INorm )
          h_d_3  = SafeDivDP( Gm33_loc * I3_loc, INorm )
          bhDotV = b_Edd * ( V1_loc * h_d_1 + V2_loc * h_d_2 + V3_loc * h_d_3 )
          A_d_1  = a_Edd * Gm11_loc * V1_loc + bhDotV * h_d_1
          A_d_2  = a_Edd * Gm22_loc * V2_loc + bhDotV * h_d_2
          A_d_3  = a_Edd * Gm33_loc * V3_loc + bhDotV * h_d_3
        END IF

        DET = One - ( V1_loc * A_d_1 + V2_loc * A_d_2 + V3_loc * A_d_3 )
        IF ( .NOT. ( ABS( DET ) > TINY(One) ) ) EXIT
        D_Cand = N_minus_vDotG / DET

        G2_0 = D_Cand
        G2_1 = G1_loc - A_d_1 * D_Cand
        G2_2 = G2_loc - A_d_2 * D_Cand
        G2_3 = G3_loc - A_d_3 * D_Cand

        F2_0 = G2_0 - D_loc
        F2_1 = G2_1 - Id1
        F2_2 = G2_2 - Id2
        F2_3 = G2_3 - Id3

        IF ( k == 1 ) THEN
          Gm_0 = G2_0
          Gm_1 = G2_1
          Gm_2 = G2_2
          Gm_3 = G2_3
        ELSE
          Am_0 = F1_0 - F2_0
          Am_1 = F1_1 - F2_1
          Am_2 = F1_2 - F2_2
          Am_3 = F1_3 - F2_3

          AmScale = MAX( ABS(Am_0), ABS(Am_1), ABS(Am_2), ABS(Am_3) )
          IF ( .NOT. ( AmScale > Zero ) ) THEN
            Alpha1 = Zero
          ELSE
            Am_0 = SafeDivDP( Am_0, AmScale )
            Am_1 = SafeDivDP( Am_1, AmScale )
            Am_2 = SafeDivDP( Am_2, AmScale )
            Am_3 = SafeDivDP( Am_3, AmScale )
            AA11 = Am_0*Am_0 + Am_1*Am_1 + Am_2*Am_2 + Am_3*Am_3
            AB1  = -( Am_0*SafeDivDP( F2_0, AmScale ) &
                    + Am_1*SafeDivDP( F2_1, AmScale ) &
                    + Am_2*SafeDivDP( F2_2, AmScale ) &
                    + Am_3*SafeDivDP( F2_3, AmScale ) )
            IF ( .NOT. ( AA11 > SqrtTiny ) ) THEN
              Alpha1 = Zero
            ELSE
              Alpha1 = AB1 / AA11
              IF ( .NOT. IsFiniteDP( Alpha1 ) ) Alpha1 = Zero
            END IF
          END IF
          Alpha2 = One - Alpha1

          Gm_0 = Alpha1 * G1_0 + Alpha2 * G2_0
          Gm_1 = Alpha1 * G1_1 + Alpha2 * G2_1
          Gm_2 = Alpha1 * G1_2 + Alpha2 * G2_2
          Gm_3 = Alpha1 * G1_3 + Alpha2 * G2_3
        END IF

        Fm_0 = Gm_0 - D_loc
        Fm_1 = Gm_1 - Id1
        Fm_2 = Gm_2 - Id2
        Fm_3 = Gm_3 - Id3
        IF ( StateScale > Zero ) THEN
          ResidualSq = SafeDivDP( Fm_0, StateScale )**2 &
                     + SafeDivDP( Fm_1, StateScale )**2 &
                     + SafeDivDP( Fm_2, StateScale )**2 &
                     + SafeDivDP( Fm_3, StateScale )**2
        ELSE
          ResidualSq = Zero
        END IF
        IF ( .NOT. IsFiniteDP( ResidualSq ) ) EXIT
        IF ( ResidualSq <= RtolSq * NativeSq ) THEN
          CONVERGED = .TRUE.
        ELSE
          G1_0 = G2_0; G1_1 = G2_1; G1_2 = G2_2; G1_3 = G2_3
          F1_0 = F2_0; F1_1 = F2_1; F1_2 = F2_2; F1_3 = F2_3
        END IF

        D_loc  = Gm_0
        Id1    = Gm_1
        Id2    = Gm_2
        Id3    = Gm_3
        I1_loc = Id1 * InvGm11
        I2_loc = Id2 * InvGm22
        I3_loc = Id3 * InvGm33
      END DO

      D    (iZ) = D_loc
      I_u_1(iZ) = I1_loc
      I_u_2(iZ) = I2_loc
      I_u_3(iZ) = I3_loc
      nIterations(iZ) = k
    END DO

  END SUBROUTINE ComputePrimitive_TwoMoment_Vector_WithIters


  SUBROUTINE ComputePrimitive_TwoMoment_Vector_NoIters &
    ( nZ, nX, N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, &
      V_u_1, V_u_2, V_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, PositionIndexZ )

    INTEGER,  INTENT(in)  :: nZ, nX
    REAL(DP), INTENT(in)  :: N(nZ), G_d_1(nZ), G_d_2(nZ), G_d_3(nZ)
    REAL(DP), INTENT(out) :: D(nZ), I_u_1(nZ), I_u_2(nZ), I_u_3(nZ)
    REAL(DP), INTENT(in)  :: V_u_1(nX), V_u_2(nX), V_u_3(nX)
    REAL(DP), INTENT(in)  :: Gm_dd_11(nX), Gm_dd_22(nX), Gm_dd_33(nX)
    INTEGER,  INTENT(in)  :: PositionIndexZ(nZ)

    INTEGER,  PARAMETER :: MaxIterations = 100
    REAL(DP), PARAMETER :: Rtol = 1.0d-08

    INTEGER  :: iX, iZ, k
    LOGICAL  :: CONVERGED
    REAL(DP) :: N_loc, G1_loc, G2_loc, G3_loc
    REAL(DP) :: V1_loc, V2_loc, V3_loc
    REAL(DP) :: Gm11_loc, Gm22_loc, Gm33_loc
    REAL(DP) :: InvGm11, InvGm22, InvGm33
    REAL(DP) :: D_loc, I1_loc, I2_loc, I3_loc, Id1, Id2, Id3
    REAL(DP) :: FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV
    REAL(DP) :: A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG
    ! Pure scalar M=2 Anderson history (eliminates GPU private-stack array spill)
    REAL(DP) :: G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3
    REAL(DP) :: G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3
    REAL(DP) :: Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3
    REAL(DP) :: Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2
    REAL(DP) :: ResidualSq, NativeSq, RtolSq, StateScale, AmScale

    RtolSq = Rtol * Rtol

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP FIRSTPRIVATE( nZ, RtolSq ) &
    !$OMP PRIVATE( iX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$OMP          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$OMP          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$OMP          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$OMP          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$OMP          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$OMP          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$OMP          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$OMP          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$OMP          ResidualSq, NativeSq, StateScale, AmScale )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC FIRSTPRIVATE( nZ, RtolSq ) &
    !$ACC PRIVATE( iX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$ACC          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$ACC          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$ACC          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$ACC          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$ACC          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$ACC          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$ACC          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$ACC          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$ACC          ResidualSq, NativeSq, StateScale, AmScale ) &
    !$ACC PRESENT( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, &
    !$ACC          V_u_1, V_u_2, V_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
    !$ACC          PositionIndexZ )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$OMP          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$OMP          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$OMP          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$OMP          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$OMP          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$OMP          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$OMP          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$OMP          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$OMP          ResidualSq, NativeSq, StateScale, AmScale )
#endif
    DO iZ = 1, nZ
      N_loc  = N    (iZ)
      G1_loc = G_d_1(iZ)
      G2_loc = G_d_2(iZ)
      G3_loc = G_d_3(iZ)
      IF ( N_loc == Zero .AND. G1_loc == Zero .AND. G2_loc == Zero .AND. G3_loc == Zero ) THEN
        D    (iZ) = Zero
        I_u_1(iZ) = Zero
        I_u_2(iZ) = Zero
        I_u_3(iZ) = Zero
        CYCLE
      END IF

      iX       = PositionIndexZ(iZ)
      Gm11_loc = Gm_dd_11(iX)
      Gm22_loc = Gm_dd_22(iX)
      Gm33_loc = Gm_dd_33(iX)
      InvGm11  = One / Gm11_loc
      InvGm22  = One / Gm22_loc
      InvGm33  = One / Gm33_loc
      V1_loc   = V_u_1(iX)
      V2_loc   = V_u_2(iX)
      V3_loc   = V_u_3(iX)

      IF ( V1_loc == Zero .AND. V2_loc == Zero .AND. V3_loc == Zero ) THEN
        D    (iZ) = N_loc
        I_u_1(iZ) = G1_loc * InvGm11
        I_u_2(iZ) = G2_loc * InvGm22
        I_u_3(iZ) = G3_loc * InvGm33
        CYCLE
      END IF

      StateScale    = MAX( ABS(N_loc), ABS(G1_loc), ABS(G2_loc), ABS(G3_loc) )
      IF ( StateScale > Zero ) THEN
        NativeSq = SafeDivDP( N_loc,  StateScale )**2 &
                 + SafeDivDP( G1_loc, StateScale )**2 &
                 + SafeDivDP( G2_loc, StateScale )**2 &
                 + SafeDivDP( G3_loc, StateScale )**2
      ELSE
        NativeSq = Zero
      END IF
      N_minus_vDotG = N_loc - ( V1_loc*G1_loc + V2_loc*G2_loc + V3_loc*G3_loc )

      D_loc  = N_loc
      Id1    = G1_loc
      Id2    = G2_loc
      Id3    = G3_loc
      I1_loc = Id1 * InvGm11
      I2_loc = Id2 * InvGm22
      I3_loc = Id3 * InvGm33

      G1_0 = Zero; G1_1 = Zero; G1_2 = Zero; G1_3 = Zero
      F1_0 = Zero; F1_1 = Zero; F1_2 = Zero; F1_3 = Zero

      k         = 0
      CONVERGED = .FALSE.
      DO WHILE( .NOT. CONVERGED .AND. k < MaxIterations )
        k = k + 1

        FF    = FluxFactor( D_loc, I1_loc, I2_loc, I3_loc, Gm11_loc, Gm22_loc, Gm33_loc )
        INorm = ComputeVectorNorm3_Scalar &
                  ( SQRT( MAX( Gm11_loc, Zero ) ) * I1_loc, &
                    SQRT( MAX( Gm22_loc, Zero ) ) * I2_loc, &
                    SQRT( MAX( Gm33_loc, Zero ) ) * I3_loc )
        IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
          A_d_1 = Third * Gm11_loc * V1_loc
          A_d_2 = Third * Gm22_loc * V2_loc
          A_d_3 = Third * Gm33_loc * V3_loc
        ELSE
          EF     = EddingtonFactor( D_loc, FF )
          a_Edd  = Half * ( One - EF )
          b_Edd  = Half * ( Three * EF - One )
          h_d_1  = SafeDivDP( Gm11_loc * I1_loc, INorm )
          h_d_2  = SafeDivDP( Gm22_loc * I2_loc, INorm )
          h_d_3  = SafeDivDP( Gm33_loc * I3_loc, INorm )
          bhDotV = b_Edd * ( V1_loc * h_d_1 + V2_loc * h_d_2 + V3_loc * h_d_3 )
          A_d_1  = a_Edd * Gm11_loc * V1_loc + bhDotV * h_d_1
          A_d_2  = a_Edd * Gm22_loc * V2_loc + bhDotV * h_d_2
          A_d_3  = a_Edd * Gm33_loc * V3_loc + bhDotV * h_d_3
        END IF

        DET = One - ( V1_loc * A_d_1 + V2_loc * A_d_2 + V3_loc * A_d_3 )
        IF ( .NOT. ( ABS( DET ) > TINY(One) ) ) EXIT
        D_Cand = N_minus_vDotG / DET

        G2_0 = D_Cand
        G2_1 = G1_loc - A_d_1 * D_Cand
        G2_2 = G2_loc - A_d_2 * D_Cand
        G2_3 = G3_loc - A_d_3 * D_Cand

        F2_0 = G2_0 - D_loc
        F2_1 = G2_1 - Id1
        F2_2 = G2_2 - Id2
        F2_3 = G2_3 - Id3

        IF ( k == 1 ) THEN
          Gm_0 = G2_0
          Gm_1 = G2_1
          Gm_2 = G2_2
          Gm_3 = G2_3
        ELSE
          Am_0 = F1_0 - F2_0
          Am_1 = F1_1 - F2_1
          Am_2 = F1_2 - F2_2
          Am_3 = F1_3 - F2_3

          AmScale = MAX( ABS(Am_0), ABS(Am_1), ABS(Am_2), ABS(Am_3) )
          IF ( .NOT. ( AmScale > Zero ) ) THEN
            Alpha1 = Zero
          ELSE
            Am_0 = SafeDivDP( Am_0, AmScale )
            Am_1 = SafeDivDP( Am_1, AmScale )
            Am_2 = SafeDivDP( Am_2, AmScale )
            Am_3 = SafeDivDP( Am_3, AmScale )
            AA11 = Am_0*Am_0 + Am_1*Am_1 + Am_2*Am_2 + Am_3*Am_3
            AB1  = -( Am_0*SafeDivDP( F2_0, AmScale ) &
                    + Am_1*SafeDivDP( F2_1, AmScale ) &
                    + Am_2*SafeDivDP( F2_2, AmScale ) &
                    + Am_3*SafeDivDP( F2_3, AmScale ) )
            IF ( .NOT. ( AA11 > SqrtTiny ) ) THEN
              Alpha1 = Zero
            ELSE
              Alpha1 = AB1 / AA11
              IF ( .NOT. IsFiniteDP( Alpha1 ) ) Alpha1 = Zero
            END IF
          END IF
          Alpha2 = One - Alpha1

          Gm_0 = Alpha1 * G1_0 + Alpha2 * G2_0
          Gm_1 = Alpha1 * G1_1 + Alpha2 * G2_1
          Gm_2 = Alpha1 * G1_2 + Alpha2 * G2_2
          Gm_3 = Alpha1 * G1_3 + Alpha2 * G2_3
        END IF

        Fm_0 = Gm_0 - D_loc
        Fm_1 = Gm_1 - Id1
        Fm_2 = Gm_2 - Id2
        Fm_3 = Gm_3 - Id3
        IF ( StateScale > Zero ) THEN
          ResidualSq = SafeDivDP( Fm_0, StateScale )**2 &
                     + SafeDivDP( Fm_1, StateScale )**2 &
                     + SafeDivDP( Fm_2, StateScale )**2 &
                     + SafeDivDP( Fm_3, StateScale )**2
        ELSE
          ResidualSq = Zero
        END IF
        IF ( .NOT. IsFiniteDP( ResidualSq ) ) EXIT
        IF ( ResidualSq <= RtolSq * NativeSq ) THEN
          CONVERGED = .TRUE.
        ELSE
          G1_0 = G2_0; G1_1 = G2_1; G1_2 = G2_2; G1_3 = G2_3
          F1_0 = F2_0; F1_1 = F2_1; F1_2 = F2_2; F1_3 = F2_3
        END IF

        D_loc  = Gm_0
        Id1    = Gm_1
        Id2    = Gm_2
        Id3    = Gm_3
        I1_loc = Id1 * InvGm11
        I2_loc = Id2 * InvGm22
        I3_loc = Id3 * InvGm33
      END DO

      D    (iZ) = D_loc
      I_u_1(iZ) = I1_loc
      I_u_2(iZ) = I2_loc
      I_u_3(iZ) = I3_loc
    END DO

  END SUBROUTINE ComputePrimitive_TwoMoment_Vector_NoIters


  SUBROUTINE ComputePrimitive_TwoMoment_Vector_Richardson &
    ( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, PositionIndexZ, nIterations_Option )

    USE mpi, ONLY: MPI_ABORT, MPI_COMM_WORLD

    REAL(DP), DIMENSION(:), INTENT(in)  :: N, G_d_1, G_d_2, G_d_3
    REAL(DP), DIMENSION(:), INTENT(out) :: D, I_u_1, I_u_2, I_u_3
    REAL(DP), DIMENSION(:), INTENT(in)  :: V_u_1, V_u_2, V_u_3
    REAL(DP), DIMENSION(:), INTENT(in)  :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    INTEGER,  DIMENSION(:), INTENT(in)  :: PositionIndexZ
    INTEGER,  DIMENSION(:), INTENT(out), OPTIONAL :: nIterations_Option

    INTEGER :: DummyIters(1)

    IF ( PRESENT( nIterations_Option ) ) THEN
      CALL RunRichardsonKernel( .TRUE., nIterations_Option )
    ELSE
      DummyIters(1) = 0
#if defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA MAP( alloc: DummyIters )
#elif defined( THORNADO_OACC )
      !$ACC ENTER DATA CREATE( DummyIters )
#endif
      CALL RunRichardsonKernel( .FALSE., DummyIters )
#if defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA MAP( release: DummyIters )
#elif defined( THORNADO_OACC )
      !$ACC EXIT DATA DELETE( DummyIters )
#endif
    END IF

  CONTAINS

    SUBROUTINE RunRichardsonKernel( HaveIters, nItersOut )

      LOGICAL, INTENT(in)  :: HaveIters
      INTEGER, INTENT(out) :: nItersOut(:)

      INTEGER,  PARAMETER :: M = 2
      INTEGER,  PARAMETER :: MaxIterations = 100
      REAL(DP), PARAMETER :: Rtol = 1.0d-08

      INTEGER  :: nZ, iX, iZ, k, Mk, iM, i, j, FailedCount, ierr
      INTEGER  :: Fail_iZ, Fail_iX
      LOGICAL  :: CONVERGED
      REAL(DP) :: SUM1, vMag, Omega, vI, vK_1, vK_2, vK_3, CNormSq, FNormSq
      REAL(DP) :: D_Loc, I1_Loc, I2_Loc, I3_Loc, V1_Loc, V2_Loc, V3_Loc
      REAL(DP) :: Gm11, Gm22, Gm33, InvGm11, InvGm22, InvGm33
      REAL(DP) :: k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33
      REAL(DP) :: CVEC(4), UVEC(4), FVECm(4), GVECm(4), Alpha(M)
      REAL(DP) :: FVEC(4,M), GVEC(4,M)
      REAL(DP) :: FailData(11)

      nZ          = SIZE( N, 1 )
      FailedCount = 0
      Fail_iZ     = 0
      Fail_iX     = 0
      FailData    = Zero

      CALL TimersStart( Timer_Streaming_NumericalFlux_RHS )

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP MAP( tofrom: FailedCount, Fail_iZ, Fail_iX, FailData ) &
      !$OMP FIRSTPRIVATE( nZ, HaveIters ) &
      !$OMP PRIVATE( iX, k, Mk, iM, i, j, CONVERGED, SUM1, vMag, Omega, vI, &
      !$OMP          vK_1, vK_2, vK_3, CNormSq, FNormSq, &
      !$OMP          D_Loc, I1_Loc, I2_Loc, I3_Loc, V1_Loc, V2_Loc, V3_Loc, &
      !$OMP          Gm11, Gm22, Gm33, InvGm11, InvGm22, InvGm33, &
      !$OMP          k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33, &
      !$OMP          CVEC, UVEC, FVECm, GVECm, Alpha, FVEC, GVEC )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC COPY( FailedCount, Fail_iZ, Fail_iX, FailData ) &
      !$ACC FIRSTPRIVATE( nZ, HaveIters ) &
      !$ACC PRIVATE( iX, k, Mk, iM, i, j, CONVERGED, SUM1, vMag, Omega, vI, &
      !$ACC          vK_1, vK_2, vK_3, CNormSq, FNormSq, &
      !$ACC          D_Loc, I1_Loc, I2_Loc, I3_Loc, V1_Loc, V2_Loc, V3_Loc, &
      !$ACC          Gm11, Gm22, Gm33, InvGm11, InvGm22, InvGm33, &
      !$ACC          k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33, &
      !$ACC          CVEC, UVEC, FVECm, GVECm, Alpha, FVEC, GVEC ) &
      !$ACC PRESENT( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, &
      !$ACC          V_u_1, V_u_2, V_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      !$ACC          PositionIndexZ, nItersOut )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO &
      !$OMP PRIVATE( iX, k, Mk, iM, i, j, CONVERGED, SUM1, vMag, Omega, vI, &
      !$OMP          vK_1, vK_2, vK_3, CNormSq, FNormSq, &
      !$OMP          D_Loc, I1_Loc, I2_Loc, I3_Loc, V1_Loc, V2_Loc, V3_Loc, &
      !$OMP          Gm11, Gm22, Gm33, InvGm11, InvGm22, InvGm33, &
      !$OMP          k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33, &
      !$OMP          CVEC, UVEC, FVECm, GVECm, Alpha, FVEC, GVEC )
#endif
      DO iZ = 1, nZ

        iX = PositionIndexZ(iZ)

        Gm11    = Gm_dd_11(iX)
        Gm22    = Gm_dd_22(iX)
        Gm33    = Gm_dd_33(iX)
        InvGm11 = One / Gm11
        InvGm22 = One / Gm22
        InvGm33 = One / Gm33

        V1_Loc  = V_u_1(iX)
        V2_Loc  = V_u_2(iX)
        V3_Loc  = V_u_3(iX)

        vMag    = SQRT( V1_Loc * Gm11 * V1_Loc &
                      + V2_Loc * Gm22 * V2_Loc &
                      + V3_Loc * Gm33 * V3_Loc )
        Omega   = One / ( One + vMag )

        CVEC(iCR_N ) = N    (iZ)
        CVEC(iCR_G1) = G_d_1(iZ)
        CVEC(iCR_G2) = G_d_2(iZ)
        CVEC(iCR_G3) = G_d_3(iZ)
        CNormSq      = CVEC(1)*CVEC(1) + CVEC(2)*CVEC(2) + CVEC(3)*CVEC(3) + CVEC(4)*CVEC(4)

        ! --- Initial Guess ---
        D_Loc  = CVEC(iCR_N)
        I1_Loc = CVEC(iCR_G1) * InvGm11
        I2_Loc = CVEC(iCR_G2) * InvGm22
        I3_Loc = CVEC(iCR_G3) * InvGm33

        CONVERGED = .FALSE.
        k = 0
        DO WHILE( .NOT. CONVERGED .AND. k < MaxIterations )

          k  = k + 1
          Mk = MIN( M, k )

          UVEC(iPR_D ) = D_Loc
          UVEC(iPR_I1) = I1_Loc * Gm11
          UVEC(iPR_I2) = I2_Loc * Gm22
          UVEC(iPR_I3) = I3_Loc * Gm33

          CALL ComputeEddingtonTensorComponents_dd &
                 ( D_Loc, I1_Loc, I2_Loc, I3_Loc, &
                   Gm11, Gm22, Gm33, &
                   k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33 )

          vK_1 = ( V1_Loc * k_dd_11 + V2_Loc * k_dd_12 + V3_Loc * k_dd_13 ) * D_Loc
          vK_2 = ( V1_Loc * k_dd_12 + V2_Loc * k_dd_22 + V3_Loc * k_dd_23 ) * D_Loc
          vK_3 = ( V1_Loc * k_dd_13 + V2_Loc * k_dd_23 + V3_Loc * k_dd_33 ) * D_Loc

          vI   = V1_Loc * UVEC(iPR_I1) + V2_Loc * UVEC(iPR_I2) + V3_Loc * UVEC(iPR_I3)

          GVECm(iPR_D ) = (One - Omega) * UVEC(iPR_D ) + Omega * ( CVEC(iCR_N ) - vI   )
          GVECm(iPR_I1) = (One - Omega) * UVEC(iPR_I1) + Omega * ( CVEC(iCR_G1) - vK_1 )
          GVECm(iPR_I2) = (One - Omega) * UVEC(iPR_I2) + Omega * ( CVEC(iCR_G2) - vK_2 )
          GVECm(iPR_I3) = (One - Omega) * UVEC(iPR_I3) + Omega * ( CVEC(iCR_G3) - vK_3 )

          DO i = 1, 4
            FVECm(i)   = GVECm(i) - UVEC(i)
            GVEC(i,Mk) = GVECm(i)
            FVEC(i,Mk) = FVECm(i)
          END DO

          IF ( Mk > 1 ) THEN
            CALL Alpha_LS_Scalar( M, Mk, FVECm, FVEC, Alpha )
            DO i = 1, 4
              SUM1 = Zero
              DO iM = 1, Mk
                SUM1 = SUM1 + GVEC(i,iM) * Alpha(iM)
              END DO
              GVECm(i) = SUM1
              FVECm(i) = GVECm(i) - UVEC(i)
            END DO
          END IF

          D_Loc  = GVECm(iPR_D )
          I1_Loc = GVECm(iPR_I1) * InvGm11
          I2_Loc = GVECm(iPR_I2) * InvGm22
          I3_Loc = GVECm(iPR_I3) * InvGm33

          FNormSq   = FVECm(1)*FVECm(1) + FVECm(2)*FVECm(2) + FVECm(3)*FVECm(3) + FVECm(4)*FVECm(4)
          CONVERGED = ( SQRT( FNormSq ) <= Rtol * SQRT( CNormSq ) )

          IF ( .NOT. CONVERGED .AND. Mk == M ) THEN
            DO j = 1, Mk - 1
              DO i = 1, 4
                FVEC(i,j) = FVEC(i,j+1)
                GVEC(i,j) = GVEC(i,j+1)
              END DO
            END DO
          END IF

        END DO

        D    (iZ) = D_Loc
        I_u_1(iZ) = I1_Loc
        I_u_2(iZ) = I2_Loc
        I_u_3(iZ) = I3_Loc
        IF ( HaveIters ) nItersOut(iZ) = k

        IF ( .NOT. CONVERGED ) THEN
#if defined( THORNADO_OMP_OL ) || defined( THORNADO_OMP )
          !$OMP ATOMIC UPDATE
#elif defined( THORNADO_OACC )
          !$ACC ATOMIC UPDATE
#endif
          FailedCount = FailedCount + 1
          IF ( Fail_iZ == 0 ) THEN
            Fail_iZ      = iZ
            Fail_iX      = iX
            FailData(1)  = V1_Loc / SpeedOfLight
            FailData(2)  = V2_Loc / SpeedOfLight
            FailData(3)  = V3_Loc / SpeedOfLight
            FailData(4)  = D_Loc
            FailData(5)  = I1_Loc
            FailData(6)  = I2_Loc
            FailData(7)  = I3_Loc
            FailData(8)  = CVEC(iCR_N )
            FailData(9)  = CVEC(iCR_G1)
            FailData(10) = CVEC(iCR_G2)
            FailData(11) = CVEC(iCR_G3)
          END IF
        END IF

      END DO

      CALL TimersStop( Timer_Streaming_NumericalFlux_RHS )

      IF ( FailedCount > 0 ) THEN
        WRITE(*,*)                 '[ComputePrimitive_TwoMoment] Error'
        WRITE(*,'(a,2i8)')         '        iZ, iX : ', Fail_iZ, Fail_iX
        WRITE(*,'(a,5x,i23)')      '             k : ', MaxIterations
        WRITE(*,'(a,5x,3es23.15)') '           V_u : ', FailData(1), FailData(2), FailData(3)
        WRITE(*,'(a,5x,4es23.15)') '    Dnu, Inu_u : ', FailData(4), FailData(5), FailData(6), FailData(7)
        WRITE(*,'(a,5x,4es23.15)') '    Nnu, Gnu_D : ', FailData(8), FailData(9), FailData(10), FailData(11)
        CALL MPI_ABORT( MPI_COMM_WORLD, -1, ierr )
      END IF

    END SUBROUTINE RunRichardsonKernel

  END SUBROUTINE ComputePrimitive_TwoMoment_Vector_Richardson


  SUBROUTINE Alpha_LS_Scalar &
    ( M, Mk, Fm, F, Alpha )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    INTEGER,                  INTENT(in)    :: M, Mk
    REAL(DP), DIMENSION(4),   INTENT(inout) :: Fm
    REAL(DP), DIMENSION(4,M), INTENT(inout) :: F
    REAL(DP), DIMENSION(M),   INTENT(inout) :: Alpha

    REAL(DP) :: AA11, AA12, AA22, AB1, AB2, DET_AA
    REAL(DP) :: A1, A2, B, AmScale
    INTEGER  :: iP

    IF (Mk > 1) THEN

      IF (mk == 2) THEN

        AmScale = Zero
        DO iP = 1, 4
          AmScale = MAX( AmScale, ABS( F(iP,1) - Fm(iP) ) )
        END DO
        IF ( .NOT. ( AmScale > Zero ) ) THEN
          Alpha(1) = Zero
          Alpha(2) = One
        ELSE
          AA11 = Zero
          AB1  = Zero
          DO iP = 1, 4
            A1   = SafeDivDP( F(iP,1) - Fm(iP), AmScale )
            B    = SafeDivDP( -Fm(iP), AmScale )
            AA11 = AA11 + A1 * A1
            AB1  = AB1  + A1 * B
          END DO
          IF ( .NOT. ( AA11 > SqrtTiny ) ) THEN
            Alpha(1) = Zero
            Alpha(2) = One
          ELSE
            Alpha(1) = AB1 / AA11
            IF ( .NOT. IsFiniteDP( Alpha(1) ) ) Alpha(1) = Zero
            Alpha(2) = One - Alpha(1)
          END IF
        END IF

      ELSE IF (Mk == 3) THEN

        AmScale = Zero
        DO iP = 1, 4
          AmScale = MAX( AmScale, ABS( F(iP,1) - Fm(iP) ), ABS( F(iP,2) - Fm(iP) ) )
        END DO
        IF ( .NOT. ( AmScale > Zero ) ) THEN
          Alpha(1) = Zero
          Alpha(2) = Zero
          Alpha(3) = One
        ELSE
          AA11 = Zero
          AA12 = Zero
          AA22 = Zero
          AB1  = Zero
          AB2  = Zero
          DO iP = 1, 4
            A1   = SafeDivDP( F(iP,1) - Fm(iP), AmScale )
            A2   = SafeDivDP( F(iP,2) - Fm(iP), AmScale )
            B    = SafeDivDP( -Fm(iP), AmScale )
            AA11 = AA11 + A1 * A1
            AA12 = AA12 + A1 * A2
            AA22 = AA22 + A2 * A2
            AB1  = AB1  + A1 * B
            AB2  = AB2  + A2 * B
          END DO
          DET_AA = AA11*AA22 - AA12*AA12
          IF ( .NOT. ( DET_AA > SqrtTiny ) ) THEN
            Alpha(1) = Zero
            Alpha(2) = Zero
            Alpha(3) = One
          ELSE
            Alpha(1) = ( + AA22 * AB1 - AA12 * AB2 ) / DET_AA
            Alpha(2) = ( - AA12 * AB1 + AA11 * AB2 ) / DET_AA
            IF ( .NOT. ( IsFiniteDP( Alpha(1) ) .AND. IsFiniteDP( Alpha(2) ) ) ) THEN
              Alpha(1) = Zero
              Alpha(2) = Zero
            END IF
            Alpha(3) = One - Alpha(1) - Alpha(2)
          END IF
        END IF

      ELSE IF (Mk > 3) THEN

        ! --- Not Implemented ---

      END IF

    END IF

  END SUBROUTINE Alpha_LS_Scalar


  SUBROUTINE Alpha_LS_Vector &
    ( MASK, nZ, M, Mk, Fm, F, Alpha )

    LOGICAL,  DIMENSION(:),     INTENT(in)    :: MASK
    INTEGER,                    INTENT(in)    :: nZ, M, Mk
    REAL(DP), DIMENSION(:,:),   INTENT(inout) :: Fm
    REAL(DP), DIMENSION(:,:,:), INTENT(inout) :: F
    REAL(DP), DIMENSION(:,:),   INTENT(inout) :: Alpha

    REAL(DP) :: AA11, AA12, AA22, AB1, AB2, DET_AA
    REAL(DP) :: A1, A2, B, AmScale
    INTEGER  :: iZ, iP

    IF (Mk > 1) THEN

      IF (mk == 2) THEN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( AA11, AB1, A1, B, AmScale, iP )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( AA11, AB1, A1, B, AmScale, iP ) &
    !$ACC PRESENT( MASK, Alpha, F, Fm )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( AA11, AB1, A1, B, AmScale, iP )
#endif
        DO iZ = 1, nZ
          IF (MASK(iZ)) THEN

            AmScale = Zero
            DO iP = 1, 4
              AmScale = MAX( AmScale, ABS( F(iP,1,iZ) - Fm(iP,iZ) ) )
            END DO
            IF ( .NOT. ( AmScale > Zero ) ) THEN
              Alpha(1,iZ) = Zero
              Alpha(2,iZ) = One
            ELSE
              AA11 = Zero
              AB1  = Zero
              DO iP = 1, 4
                A1   = SafeDivDP( F(iP,1,iZ) - Fm(iP,iZ), AmScale )
                B    = SafeDivDP( -Fm(iP,iZ), AmScale )
                AA11 = AA11 + A1 * A1
                AB1  = AB1  + A1 * B
              END DO
              IF ( .NOT. ( AA11 > SqrtTiny ) ) THEN
                Alpha(1,iZ) = Zero
                Alpha(2,iZ) = One
              ELSE
                Alpha(1,iZ) = AB1 / AA11
                IF ( .NOT. IsFiniteDP( Alpha(1,iZ) ) ) Alpha(1,iZ) = Zero
                Alpha(2,iZ) = One - Alpha(1,iZ)
              END IF
            END IF

          END IF
        END DO

      ELSE IF (Mk == 3) THEN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( AA11, AA12, AA22, AB1, AB2, DET_AA, A1, A2, B, AmScale, iP )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( AA11, AA12, AA22, AB1, AB2, DET_AA, A1, A2, B, AmScale, iP ) &
    !$ACC PRESENT( MASK, Alpha, F, Fm )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( AA11, AA12, AA22, AB1, AB2, DET_AA, A1, A2, B, AmScale, iP )
#endif
        DO iZ = 1, nZ
          IF (MASK(iZ)) THEN

            AmScale = Zero
            DO iP = 1, 4
              AmScale = MAX( AmScale, ABS( F(iP,1,iZ) - Fm(iP,iZ) ), ABS( F(iP,2,iZ) - Fm(iP,iZ) ) )
            END DO
            IF ( .NOT. ( AmScale > Zero ) ) THEN
              Alpha(1,iZ) = Zero
              Alpha(2,iZ) = Zero
              Alpha(3,iZ) = One
            ELSE
              AA11 = Zero
              AA12 = Zero
              AA22 = Zero
              AB1  = Zero
              AB2  = Zero
              DO iP = 1, 4
                A1   = SafeDivDP( F(iP,1,iZ) - Fm(iP,iZ), AmScale )
                A2   = SafeDivDP( F(iP,2,iZ) - Fm(iP,iZ), AmScale )
                B    = SafeDivDP( -Fm(iP,iZ), AmScale )
                AA11 = AA11 + A1 * A1
                AA12 = AA12 + A1 * A2
                AA22 = AA22 + A2 * A2
                AB1  = AB1  + A1 * B
                AB2  = AB2  + A2 * B
              END DO
              DET_AA = AA11*AA22 - AA12*AA12
              IF ( .NOT. ( DET_AA > SqrtTiny ) ) THEN
                Alpha(1,iZ) = Zero
                Alpha(2,iZ) = Zero
                Alpha(3,iZ) = One
              ELSE
                Alpha(1,iZ) = ( + AA22 * AB1 - AA12 * AB2 ) / DET_AA
                Alpha(2,iZ) = ( - AA12 * AB1 + AA11 * AB2 ) / DET_AA
                IF ( .NOT. ( IsFiniteDP( Alpha(1,iZ) ) .AND. IsFiniteDP( Alpha(2,iZ) ) ) ) THEN
                  Alpha(1,iZ) = Zero
                  Alpha(2,iZ) = Zero
                END IF
                Alpha(3,iZ) = One - Alpha(1,iZ) - Alpha(2,iZ)
              END IF
            END IF

          END IF
        END DO

      ELSE IF (Mk > 3) THEN

        ! --- Not Implemented ---

      END IF

    END IF

  END SUBROUTINE Alpha_LS_Vector


  SUBROUTINE ComputePrimitive_TwoMoment_Scalar &
    ( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, nIterations_Option &
      ,Estimate_Option,RelativeTolerance_Option,MaxIterations_Option,Error_Option &
      ,EstD_Option,EstI1_Option,EstI2_Option,EstI3_Option &
      )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: N, G_d_1, G_d_2, G_d_3 ! --- Index Down
    REAL(DP), INTENT(out) :: D, I_u_1, I_u_2, I_u_3 ! --- Index Up
    REAL(DP), INTENT(in)  ::    V_u_1, V_u_2, V_u_3 ! --- Index Up
    REAL(DP), INTENT(in)  :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    INTEGER, INTENT(out), OPTIONAL :: nIterations_Option

    ! --- Parameters ---

    INTEGER,  PARAMETER :: M = 2
    REAL(DP), PARAMETER :: AndersonRangeBound = SQRT( HUGE( One ) ) / 4.0_DP
    REAL(DP), INTENT(in),  OPTIONAL :: Estimate_Option(4), RelativeTolerance_Option
    REAL(DP), INTENT(in),  OPTIONAL :: EstD_Option, EstI1_Option, EstI2_Option, EstI3_Option
    INTEGER,  INTENT(in),  OPTIONAL :: MaxIterations_Option
    INTEGER,  INTENT(out), OPTIONAL :: Error_Option
    INTEGER  :: MaxIterations
    REAL(DP) :: Rtol, InvMetricRoot1, InvMetricRoot2, InvMetricRoot3
    REAL(DP) :: InvGm11, InvGm22, InvGm33
    ! Lightcone boundary rounding allowance (8*EPSILON(1)) for converged
    ! physical inputs (N >= |G|) whose recovered |I| exceeds D by 1-few ULPs.
    REAL(DP), PARAMETER :: LightconeRoundoffTolerance = 8.0_DP * EPSILON( One )
    REAL(DP) :: ResidualNorm, NativeNorm, PrimitiveFluxNorm, N_minus_vDotG, D_Cand, ConeScale

    ! --- Local Variables (pure scalar registers; no private-stack local arrays) ---
    ! Keeping M=2 Anderson history, Eddington tensor components, and 2-norms in
    ! scalars avoids GPU register spills and Cray CCE 21 private-stack codegen
    ! bugs under -h ipa1 while executing the exact original Anderson M=2 algorithm.

    LOGICAL  :: CONVERGED
    INTEGER  :: k, iAdjust
    REAL(DP) :: I_d_1, I_d_2, I_d_3, A_d_1, A_d_2, A_d_3
    REAL(DP) :: FF, EF, a_Edd, b_Edd, h_d_1, h_d_2, h_d_3
    REAL(DP) :: k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33
    REAL(DP) :: G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3
    REAL(DP) :: G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3
    REAL(DP) :: Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3
    REAL(DP) :: Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2
    REAL(DP) :: DET, NormScale, FMax, Pf1, Pf2, Pf3

    ! Same existing Anderson iteration, with explicit status/requests and
    ! the common closure law for this configuration.
    IF ( PRESENT( Error_Option ) ) Error_Option = 1
    IF ( PRESENT( nIterations_Option ) ) nIterations_Option = 0
    D     = Zero
    I_u_1 = Zero
    I_u_2 = Zero
    I_u_3 = Zero
    Rtol          = 1.0d-08
    MaxIterations = 100
    IF ( PRESENT( RelativeTolerance_Option ) ) Rtol = RelativeTolerance_Option
    IF ( PRESENT( MaxIterations_Option ) ) MaxIterations = MaxIterations_Option
    IF ( .NOT. ( IsFiniteDP( N ) .AND. IsFiniteDP( G_d_1 ) .AND. IsFiniteDP( G_d_2 ) .AND. IsFiniteDP( G_d_3 ) &
                 .AND. IsFiniteDP( V_u_1 ) .AND. IsFiniteDP( V_u_2 ) .AND. IsFiniteDP( V_u_3 ) &
                 .AND. IsFiniteDP( Gm_dd_11 ) .AND. IsFiniteDP( Gm_dd_22 ) .AND. IsFiniteDP( Gm_dd_33 ) &
                 .AND. IsFiniteDP( Rtol ) ) ) RETURN
    IF ( ( Rtol <= Zero ) .OR. ( MaxIterations < 1 ) .OR. ( MIN( Gm_dd_11, Gm_dd_22, Gm_dd_33 ) <= Zero ) ) RETURN
    InvGm11 = One / Gm_dd_11
    InvGm22 = One / Gm_dd_22
    InvGm33 = One / Gm_dd_33
    IF ( Gm_dd_11 == One .AND. Gm_dd_22 == One .AND. Gm_dd_33 == One ) THEN
      InvMetricRoot1 = One
      InvMetricRoot2 = One
      InvMetricRoot3 = One
    ELSE
      InvMetricRoot1 = SQRT( InvGm11 )
      InvMetricRoot2 = SQRT( InvGm22 )
      InvMetricRoot3 = SQRT( InvGm33 )
    END IF
    N_minus_vDotG = N - ( V_u_1 * G_d_1 + V_u_2 * G_d_2 + V_u_3 * G_d_3 )

    ! --- Initial Guess ---

    D     = N
    I_u_1 = G_d_1 * InvGm11
    I_u_2 = G_d_2 * InvGm22
    I_u_3 = G_d_3 * InvGm33

    IF ( PRESENT( Estimate_Option ) ) THEN
      IF ( .NOT. ( IsFiniteDP( Estimate_Option(1) ) .AND. IsFiniteDP( Estimate_Option(2) ) &
                   .AND. IsFiniteDP( Estimate_Option(3) ) .AND. IsFiniteDP( Estimate_Option(4) ) ) ) RETURN
      D     = Estimate_Option(1)
      I_u_1 = Estimate_Option(2)
      I_u_2 = Estimate_Option(3)
      I_u_3 = Estimate_Option(4)
    ELSE IF ( PRESENT( EstD_Option ) .AND. PRESENT( EstI1_Option ) &
              .AND. PRESENT( EstI2_Option ) .AND. PRESENT( EstI3_Option ) ) THEN
      IF ( .NOT. ( IsFiniteDP( EstD_Option ) .AND. IsFiniteDP( EstI1_Option ) &
                   .AND. IsFiniteDP( EstI2_Option ) .AND. IsFiniteDP( EstI3_Option ) ) ) RETURN
      D     = EstD_Option
      I_u_1 = EstI1_Option
      I_u_2 = EstI2_Option
      I_u_3 = EstI3_Option
    END IF
    I_d_1 = Gm_dd_11 * I_u_1
    I_d_2 = Gm_dd_22 * I_u_2
    I_d_3 = Gm_dd_33 * I_u_3

    NormScale = MAX( ABS( N ), ABS( G_d_1 ), ABS( G_d_2 ), ABS( G_d_3 ) )
    IF ( NormScale > Zero ) THEN
      NativeNorm = NormScale * SQRT( ( N / NormScale )**2 + ( G_d_1 / NormScale )**2 &
                                     + ( G_d_2 / NormScale )**2 + ( G_d_3 / NormScale )**2 )
    ELSE
      NativeNorm = Zero
    END IF

    G1_0 = Zero; G1_1 = Zero; G1_2 = Zero; G1_3 = Zero
    F1_0 = Zero; F1_1 = Zero; F1_2 = Zero; F1_3 = Zero

    k = 0
    CONVERGED = .FALSE.
    DO WHILE ( .NOT. CONVERGED .AND. k < MaxIterations )

      k = k + 1

      ! Keep Thornado's existing closure extension INSIDE its Anderson
      ! recovery. Internal fixed-point iterates need not satisfy the final
      ! primitive cone; rejecting them prevents valid native inputs from
      ! reaching their physical inverse. Final convergence remains admissible.
      FF = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
      IF ( FF <= SqrtTiny .OR. ABS( FF * D ) <= TINY( One ) ) THEN
        a_Edd = Third
        b_Edd = Zero
        h_d_1 = Zero
        h_d_2 = Zero
        h_d_3 = Zero
      ELSE
        EF    = EddingtonFactor( D, FF )
        a_Edd = Half * ( One - EF )
        b_Edd = Half * ( Three * EF - One )
        h_d_1 = Gm_dd_11 * I_u_1 / ( FF * D )
        h_d_2 = Gm_dd_22 * I_u_2 / ( FF * D )
        h_d_3 = Gm_dd_33 * I_u_3 / ( FF * D )
      END IF

      k_dd_11 = a_Edd * Gm_dd_11 + b_Edd * h_d_1 * h_d_1
      k_dd_12 = b_Edd * h_d_1 * h_d_2
      k_dd_13 = b_Edd * h_d_1 * h_d_3
      k_dd_22 = a_Edd * Gm_dd_22 + b_Edd * h_d_2 * h_d_2
      k_dd_23 = b_Edd * h_d_2 * h_d_3
      k_dd_33 = a_Edd * Gm_dd_33 + b_Edd * h_d_3 * h_d_3

      A_d_1 = V_u_1 * k_dd_11 + V_u_2 * k_dd_12 + V_u_3 * k_dd_13
      A_d_2 = V_u_1 * k_dd_12 + V_u_2 * k_dd_22 + V_u_3 * k_dd_23
      A_d_3 = V_u_1 * k_dd_13 + V_u_2 * k_dd_23 + V_u_3 * k_dd_33

      ! Exact Schur-complement inversion of [1, v^T; A, I_3] * [D; I_d] = [N; G_d]:
      !   DET = 1 - v . A, D_Cand = (N - v . G_d) / DET, I_d = G_d - A * D_Cand.
      DET = One - ( V_u_1 * A_d_1 + V_u_2 * A_d_2 + V_u_3 * A_d_3 )
      IF ( .NOT. IsFiniteDP( DET ) .OR. ABS( DET ) <= TINY( One ) ) THEN
        IF ( PRESENT( Error_Option ) ) Error_Option = 4
        IF ( PRESENT( nIterations_Option ) ) nIterations_Option = k
        RETURN
      END IF
      D_Cand = N_minus_vDotG / DET

      G2_0 = D_Cand
      G2_1 = G_d_1 - A_d_1 * D_Cand
      G2_2 = G_d_2 - A_d_2 * D_Cand
      G2_3 = G_d_3 - A_d_3 * D_Cand

      F2_0 = G2_0 - D
      F2_1 = G2_1 - I_d_1
      F2_2 = G2_2 - I_d_2
      F2_3 = G2_3 - I_d_3
      IF ( .NOT. ( IsFiniteDP( F2_0 ) .AND. IsFiniteDP( F2_1 ) &
                   .AND. IsFiniteDP( F2_2 ) .AND. IsFiniteDP( F2_3 ) ) ) THEN
        IF ( PRESENT( Error_Option ) ) Error_Option = 4
        IF ( PRESENT( nIterations_Option ) ) nIterations_Option = k
        RETURN
      END IF

      ! The existing M=2 least-squares normal products have at most four
      ! squared differences bounded by 16*max(abs(F))**2. Return an explicit
      ! range limit before those existing operations can overflow.
      FMax = MAX( ABS( F2_0 ), ABS( F2_1 ), ABS( F2_2 ), ABS( F2_3 ) )
      IF ( k >= M ) THEN
        FMax = MAX( FMax, ABS( F1_0 ), ABS( F1_1 ), ABS( F1_2 ), ABS( F1_3 ) )
      END IF
      IF ( FMax > AndersonRangeBound ) THEN
        IF ( PRESENT( Error_Option ) ) Error_Option = 4
        IF ( PRESENT( nIterations_Option ) ) nIterations_Option = k
        RETURN
      END IF

      IF ( k == 1 ) THEN

        ! --- Picard Iteration ---

        Gm_0 = G2_0
        Gm_1 = G2_1
        Gm_2 = G2_2
        Gm_3 = G2_3

      ELSE

        ! --- Anderson Accelerated Fixed-Point (M = 2) ---

        Am_0 = F1_0 - F2_0
        Am_1 = F1_1 - F2_1
        Am_2 = F1_2 - F2_2
        Am_3 = F1_3 - F2_3

        AA11 = Am_0 * Am_0 + Am_1 * Am_1 + Am_2 * Am_2 + Am_3 * Am_3
        AB1  = -( Am_0 * F2_0 + Am_1 * F2_1 + Am_2 * F2_2 + Am_3 * F2_3 )

        IF ( .NOT. IsFiniteDP( AA11 ) .OR. AA11 < SqrtTiny ) THEN
          Alpha1 = Zero
        ELSE
          Alpha1 = AB1 / AA11
          IF ( .NOT. IsFiniteDP( Alpha1 ) ) Alpha1 = Zero
        END IF
        Alpha2 = One - Alpha1

        Gm_0 = Alpha1 * G1_0 + Alpha2 * G2_0
        Gm_1 = Alpha1 * G1_1 + Alpha2 * G2_1
        Gm_2 = Alpha1 * G1_2 + Alpha2 * G2_2
        Gm_3 = Alpha1 * G1_3 + Alpha2 * G2_3

      END IF

      Fm_0 = Gm_0 - D
      Fm_1 = Gm_1 - I_d_1
      Fm_2 = Gm_2 - I_d_2
      Fm_3 = Gm_3 - I_d_3

      NormScale = MAX( ABS( Fm_0 ), ABS( Fm_1 ), ABS( Fm_2 ), ABS( Fm_3 ) )
      IF ( NormScale > Zero ) THEN
        ResidualNorm = NormScale * SQRT( ( Fm_0 / NormScale )**2 + ( Fm_1 / NormScale )**2 &
                                         + ( Fm_2 / NormScale )**2 + ( Fm_3 / NormScale )**2 )
      ELSE
        ResidualNorm = Zero
      END IF

      ! Finish the existing recovery at an admissible primitive state. An
      ! internal closure extension is not permission to return an invalid
      ! distribution. This adds no accuracy budget or occupation cap.
      IF ( ResidualNorm <= Rtol * NativeNorm ) THEN
        Pf1               = Gm_1 * InvMetricRoot1
        Pf2               = Gm_2 * InvMetricRoot2
        Pf3               = Gm_3 * InvMetricRoot3
        PrimitiveFluxNorm = ComputeVectorNorm3_Scalar( Pf1, Pf2, Pf3 )
        IF ( Gm_0 >= PrimitiveFluxNorm ) THEN
          CONVERGED = .TRUE.
        ELSE IF ( Gm_0 > Zero .AND. PrimitiveFluxNorm <= Gm_0 * ( One + LightconeRoundoffTolerance ) ) THEN
          DO iAdjust = 1, 3
            ConeScale = NEAREST( Gm_0 / PrimitiveFluxNorm, -One )
            IF ( iAdjust >= 2 ) ConeScale = MIN( ConeScale, One - 4.0_DP * EPSILON( One ) )
            IF ( ConeScale >= One ) ConeScale = NEAREST( One, -One )
            Gm_1              = ConeScale * Gm_1
            Gm_2              = ConeScale * Gm_2
            Gm_3              = ConeScale * Gm_3
            Pf1               = Gm_1 * InvMetricRoot1
            Pf2               = Gm_2 * InvMetricRoot2
            Pf3               = Gm_3 * InvMetricRoot3
            PrimitiveFluxNorm = ComputeVectorNorm3_Scalar( Pf1, Pf2, Pf3 )
            IF ( Gm_0 >= PrimitiveFluxNorm ) THEN
              CONVERGED = .TRUE.
              EXIT
            END IF
          END DO
        END IF
      END IF

      IF ( .NOT. CONVERGED ) THEN
        F1_0 = F2_0; F1_1 = F2_1; F1_2 = F2_2; F1_3 = F2_3
        G1_0 = G2_0; G1_1 = G2_1; G1_2 = G2_2; G1_3 = G2_3
      END IF

      D     = Gm_0
      I_d_1 = Gm_1
      I_u_1 = I_d_1 * InvGm11
      I_d_2 = Gm_2
      I_u_2 = I_d_2 * InvGm22
      I_d_3 = Gm_3
      I_u_3 = I_d_3 * InvGm33

    END DO

    IF ( PRESENT( Error_Option ) ) THEN
      Error_Option = 7
      IF ( CONVERGED ) Error_Option = 0
    END IF
    IF ( PRESENT( nIterations_Option ) ) THEN
      nIterations_Option = k
    END IF

!    IF( k == MaxIterations )THEN
!
!      PRINT*
!      PRINT*, "ComputePrimitive_TwoMoment"
!      PRINT*
!      PRINT*, "  N     = ", N
!      PRINT*, "  G_d_1 = ", G_d_1
!      PRINT*, "  G_d_2 = ", G_d_2
!      PRINT*, "  G_d_3 = ", G_d_3
!      PRINT*
!      PRINT*, "  V_u_1 = ", V_u_1
!      PRINT*, "  V_u_2 = ", V_u_2
!      PRINT*, "  V_u_3 = ", V_u_3
!      PRINT*
!
!      PRINT*, "  Converged with k = ", k
!
!      PRINT*
!      PRINT*, "  FVECm = ", FVECm
!      PRINT*
!
!      PRINT*
!      PRINT*, "  D     = ", D
!      PRINT*, "  I_u_1 = ", I_u_1
!      PRINT*, "  I_u_2 = ", I_u_2
!      PRINT*, "  I_u_3 = ", I_u_3
!      PRINT*
!
!    END IF

  END SUBROUTINE ComputePrimitive_TwoMoment_Scalar


  SUBROUTINE ComputePrimitive_TwoMoment_Scalar_Richardson &
    ( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, nIterations_Option )
#if defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: N, G_d_1, G_d_2, G_d_3, V_u_1, V_u_2, V_u_3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: D, I_u_1, I_u_2, I_u_3
    INTEGER, INTENT(out), OPTIONAL :: nIterations_Option

    ! Existing Richardson inverse used by the generic transport interface.
    ! Balanced collision candidates select ComputePrimitive_TwoMoment_Scalar
    ! explicitly, which is the original Anderson recovery.
    CALL ComputePrimitive_Richardson_Core &
      (N,G_d_1,G_d_2,G_d_3,D,I_u_1,I_u_2,I_u_3,V_u_1,V_u_2,V_u_3,Gm_dd_11,Gm_dd_22,Gm_dd_33,nIterations_Option)

  END SUBROUTINE ComputePrimitive_TwoMoment_Scalar_Richardson


  SUBROUTINE ComputePrimitive_Richardson_Core &
    ( N, G_d_1, G_d_2, G_d_3, D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, nIterations_Option, Converged_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: N, G_d_1, G_d_2, G_d_3
    REAL(DP), INTENT(out) :: D, I_u_1, I_u_2, I_u_3
    REAL(DP), INTENT(in)  :: V_u_1, V_u_2, V_u_3
    REAL(DP), INTENT(in)  :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    INTEGER,  INTENT(out), OPTIONAL :: nIterations_Option
    LOGICAL, INTENT(out), OPTIONAL :: Converged_Option

    ! --- Parameters ---

    INTEGER,  PARAMETER :: M = 2
    INTEGER,  PARAMETER :: MaxIterations = 100
    REAL(DP), PARAMETER :: Rtol = 1.0d-08

    ! --- Local Variables ---

    INTEGER  :: k, Mk, iM, i, j
    REAL(DP) :: SUM1, k_dd(3,3)
    REAL(DP) :: vMag, Omega, vI, vK
    REAL(DP) :: I_d_1, I_d_2, I_d_3
    REAL(DP) :: UVEC(4), CVEC(4)
    REAL(DP) :: GVEC(4,M), GVECm(4)
    REAL(DP) :: FVEC(4,M), FVECm(4)
    REAL(DP) :: Alpha(M)

    LOGICAL  :: CONVERGED

    ! --- Initial Guess ---

    CVEC = [ N, G_d_1, G_d_2, G_d_3 ]

    D     = N
    I_u_1 = G_d_1 / Gm_dd_11
    I_u_2 = G_d_2 / Gm_dd_22
    I_u_3 = G_d_3 / Gm_dd_33

    I_d_1 = Gm_dd_11 * I_u_1
    I_d_2 = Gm_dd_22 * I_u_2
    I_d_3 = Gm_dd_33 * I_u_3

    k = 0
    CONVERGED = .FALSE.
    DO WHILE( .NOT. CONVERGED .AND. k < MaxIterations )

      k = k + 1
      Mk = MIN( M, k )

      UVEC = [ D, I_d_1, I_d_2, I_d_3 ]

      k_dd = EddingtonTensorComponents_dd &
               ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )

      vMag = SQRT(   V_u_1 * Gm_dd_11 * V_u_1 &
                   + V_u_2 * Gm_dd_22 * V_u_2 &
                   + V_u_3 * Gm_dd_33 * V_u_3 )

      Omega = One / ( One + vMag )

      vI =   V_u_1 * UVEC(2) &
           + V_u_2 * UVEC(3) &
           + V_u_3 * UVEC(4)

      GVECm(1) = (One - Omega) *   UVEC(iPR_D) &
                      + Omega  * ( CVEC(iCR_N) - vI )

      DO j = 1, 3

        vK =   V_u_1 * k_dd(j,1) &
             + V_u_2 * k_dd(j,2) &
             + V_u_3 * k_dd(j,3)

        GVECm(j+1) = (One - Omega) *   UVEC(j+1) &
                          + Omega  * ( CVEC(j+1) - vK * UVEC(iPR_D) )

      END DO

      DO i = 1, 4

        FVECm(i) = GVECm(i) - UVEC(i)

        GVEC(i,Mk) = GVECm(i)
        FVEC(i,Mk) = FVECm(i)

      END DO


      IF (Mk > 1) THEN

        CALL Alpha_LS_Scalar( M, Mk, FVECm, FVEC, Alpha )

        DO i = 1, 4
          SUM1 = Zero
          DO iM = 1, Mk
            SUM1 = SUM1 + GVEC(i,iM) * Alpha(iM)
          END DO
          GVECm(i) = SUM1
          FVECm(i) = GVECm(i) - UVEC(i)
        END DO

      END IF

      D     = GVECm(1)
      I_d_1 = GVECm(2)
      I_u_1 = I_d_1 / Gm_dd_11
      I_d_2 = GVECm(3)
      I_u_2 = I_d_2 / Gm_dd_22
      I_d_3 = GVECm(4)
      I_u_3 = I_d_3 / Gm_dd_33

      CONVERGED = SQRT( SUM( FVECm**2 ) ) <= &
                             Rtol * SQRT( SUM( CVEC**2 ) )

      IF ((mk == M).AND.(.NOT.(CONVERGED))) THEN

        FVEC = ShiftVec( M, mk, FVEC )
        GVEC = ShiftVec( M, mk, GVEC )

      END IF

    END DO

    IF(PRESENT( nIterations_Option )) THEN

      nIterations_Option = k

    END IF

    IF(PRESENT(Converged_Option)) Converged_Option = CONVERGED

  END SUBROUTINE ComputePrimitive_Richardson_Core


  FUNCTION Alpha_LS( M, mk, FVEC )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in) :: M, mk
    REAL(DP), INTENT(in) :: FVEC(4,M)
    REAL(DP)             :: Alpha_LS(M)

    INTEGER  :: i
    REAL(DP) :: BVEC(4), AMAT(4,M)
    REAL(DP) :: AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1

    BVEC = - FVEC(:,mk)

    DO i = 1, mk - 1

      AMAT(:,i) = FVEC(:,i) - FVEC(:,mk)

    END DO

    IF(mk == 2)THEN

      AA11 = Zero
      AB1  = Zero

      DO i = 1, 4

        AA11 = AA11 + AMAT(i,1) * AMAT(i,1)
        AB1  = AB1  + AMAT(i,1) * BVEC(i)

      END DO

      IF (AA11 < SqrtTiny) THEN

        BVEC(1) = Zero

      ELSE

        BVEC(1) = AB1 / AA11

      END IF

    ELSEIF(Mk == 3)THEN

      AA11 = Zero
      AA12 = Zero
      AA22 = Zero
      AB1  = Zero
      AB2  = Zero

      DO i = 1, 4

        AA11 = AA11 + AMAT(i,1) * AMAT(i,1)
        AA12 = AA12 + AMAT(i,1) * AMAT(i,2)
        AA22 = AA22 + AMAT(i,2) * AMAT(i,2)
        AB1  = AB1  + AMAT(i,1) * BVEC(i)
        AB2  = AB2  + AMAT(i,2) * BVEC(i)

      END DO

      DET_AA = AA11 * AA22 - AA12 * AA12

      IF (DET_AA < SqrtTiny) THEN

        BVEC(1) = Zero
        BVEC(2) = Zero

      ELSE

        BVEC(1) = ( + AA22 * AB1 - AA12 * AB2 ) / DET_AA
        BVEC(2) = ( - AA12 * AB1 + AA11 * AB2 ) / DET_AA

      END IF

    ELSEIF(Mk > 3)THEN

      ! --- Not Implemented ---

    END IF

    SUM1 = Zero
    DO i = 1, mk - 1

      Alpha_LS(i) = BVEC(i)

      SUM1 = SUM1 + BVEC(i)

    END DO

    Alpha_LS(mk) = One - SUM1

    RETURN
  END FUNCTION Alpha_LS


  FUNCTION ShiftVec( M, mk, Vec )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in) :: M, mk
    REAL(DP), INTENT(in) :: Vec(4,M)
    REAL(DP)             :: ShiftVec(4,M)

    INTEGER  :: i, j
    REAL(DP) :: VecTMP(4,M)

    DO j = 1, mk - 1
    DO i = 1, 4

      VecTMP(i,j) = Vec(i,j+1)

    END DO
    END DO

    DO j = 1, mk - 1
    DO i = 1, 4

      ShiftVec(i,j) = VecTMP(i,j)

    END DO
    END DO

    RETURN
  END FUNCTION ShiftVec


  SUBROUTINE ComputeConserved_TwoMoment &
    ( D, I_u_1, I_u_2, I_u_3, N, G_d_1, G_d_2, G_d_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, I_u_1, I_u_2, I_u_3 ! --- Index Up
    REAL(DP), INTENT(out) :: N, G_d_1, G_d_2, G_d_3 ! --- Index Down
    REAL(DP), INTENT(in)  ::    V_u_1, V_u_2, V_u_3 ! --- Index Up
    REAL(DP), INTENT(in)  :: Gm_dd_11, Gm_dd_22, Gm_dd_33

    REAL(DP) :: k_dd(3,3)

    k_dd = EddingtonTensorComponents_dd &
             ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )

    ! --- Conserved Number Density ---

    N = D + Gm_dd_11 * V_u_1 * I_u_1 &
          + Gm_dd_22 * V_u_2 * I_u_2 &
          + Gm_dd_33 * V_u_3 * I_u_3

    ! --- Conserved Number Flux Density (1) ---

    G_d_1 = Gm_dd_11 * I_u_1 &
              + (   V_u_1 * k_dd(1,1) &
                  + V_u_2 * k_dd(1,2) &
                  + V_u_3 * k_dd(1,3) ) * D

    ! --- Conserved Number Flux Density (2) ---

    G_d_2 = Gm_dd_22 * I_u_2 &
              + (   V_u_1 * k_dd(1,2) &
                  + V_u_2 * k_dd(2,2) &
                  + V_u_3 * k_dd(2,3) ) * D

    ! --- Conserved Number Flux Density (3) ---

    G_d_3 = Gm_dd_33 * I_u_3 &
              + (   V_u_1 * k_dd(1,3) &
                  + V_u_2 * k_dd(2,3) &
                  + V_u_3 * k_dd(3,3) ) * D

  END SUBROUTINE ComputeConserved_TwoMoment


  SUBROUTINE ComputeFromConserved_TwoMoment &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, CF, CR, PR, AR, GR, PF_Option )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)  :: &
      GX(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nGF)
    REAL(DP), INTENT(in)  :: &
      CF(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nCF)
    REAL(DP), INTENT(in)  :: &
      CR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nCR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      PR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nPR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      AR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nAR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      GR(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nGR,1:nSpecies)
    REAL(DP), INTENT(out), OPTIONAL :: &
      PF_Option(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
                iZ_B1(4):iZ_E1(4),1:nPF)

    REAL(DP), ALLOCATABLE :: PF_Storage(:,:,:,:,:)

    IF ( PRESENT( PF_Option ) ) THEN
      CALL ComputeFromConserved_TwoMoment_Work &
             ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, CF, CR, PR, AR, GR, PF_Option )
    ELSE
      ALLOCATE( PF_Storage &
                  (1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
                   iZ_B1(4):iZ_E1(4),1:nPF) )
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET ENTER DATA MAP( alloc: PF_Storage )
#elif defined(THORNADO_OACC)
      !$ACC ENTER DATA CREATE( PF_Storage )
#endif
      CALL ComputeFromConserved_TwoMoment_Work &
             ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, CF, CR, PR, AR, GR, PF_Storage )
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA MAP( release: PF_Storage )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA DELETE( PF_Storage )
#endif
      DEALLOCATE( PF_Storage )
    END IF

  END SUBROUTINE ComputeFromConserved_TwoMoment


  SUBROUTINE ComputeFromConserved_TwoMoment_Work &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, CF, CR, PR, AR, GR, PF )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)  :: &
      GX(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nGF)
    REAL(DP), INTENT(in)  :: &
      CF(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nCF)
    REAL(DP), INTENT(in)  :: &
      CR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nCR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      PR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nPR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      AR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nAR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      GR(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nGR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      PF(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nPF)

    INTEGER,  PARAMETER :: MaxIterations = 100
    REAL(DP), PARAMETER :: Rtol = 1.0d-08
    REAL(DP), PARAMETER :: RtolSq = Rtol * Rtol

    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS, iNodeZ, iNodeX, k
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E
    LOGICAL  :: CONVERGED
    REAL(DP) :: N_loc, G1_loc, G2_loc, G3_loc
    REAL(DP) :: V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc
    REAL(DP) :: InvGm11, InvGm22, InvGm33
    REAL(DP) :: D_loc, I1_loc, I2_loc, I3_loc, Id1, Id2, Id3
    REAL(DP) :: FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV
    REAL(DP) :: A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG
    ! Pure scalar M=2 Anderson history (eliminates GPU private-stack array spill)
    REAL(DP) :: G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3
    REAL(DP) :: G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3
    REAL(DP) :: Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3
    REAL(DP) :: Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2
    REAL(DP) :: ResidualSq, NativeSq, StateScale, AmScale

    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

#if   defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP FIRSTPRIVATE( iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC FIRSTPRIVATE( iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRESENT( CF, PF, GX )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iNodeX = 1, nDOFX

      CALL ComputePrimitive_Euler_NonRelativistic &
             ( CF(iNodeX,iZ2,iZ3,iZ4,iCF_D ), &
               CF(iNodeX,iZ2,iZ3,iZ4,iCF_S1), &
               CF(iNodeX,iZ2,iZ3,iZ4,iCF_S2), &
               CF(iNodeX,iZ2,iZ3,iZ4,iCF_S3), &
               CF(iNodeX,iZ2,iZ3,iZ4,iCF_E ), &
               CF(iNodeX,iZ2,iZ3,iZ4,iCF_Ne), &
               CF(iNodeX,iZ2,iZ3,iZ4,iCF_Nm), &
               PF(iNodeX,iZ2,iZ3,iZ4,iPF_D ), &
               PF(iNodeX,iZ2,iZ3,iZ4,iPF_V1), &
               PF(iNodeX,iZ2,iZ3,iZ4,iPF_V2), &
               PF(iNodeX,iZ2,iZ3,iZ4,iPF_V3), &
               PF(iNodeX,iZ2,iZ3,iZ4,iPF_E ), &
               PF(iNodeX,iZ2,iZ3,iZ4,iPF_Ne), &
               PF(iNodeX,iZ2,iZ3,iZ4,iPF_Nm), &
               GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11), &
               GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22), &
               GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33) )

    END DO
    END DO
    END DO
    END DO

#if   defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( iNodeX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$OMP          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$OMP          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$OMP          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$OMP          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$OMP          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$OMP          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$OMP          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$OMP          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$OMP          ResidualSq, NativeSq, StateScale, AmScale )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( iNodeX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$ACC          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$ACC          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$ACC          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$ACC          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$ACC          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$ACC          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$ACC          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$ACC          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$ACC          ResidualSq, NativeSq, StateScale, AmScale ) &
    !$ACC PRESENT( CR, PR, PF, GX )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( iNodeX, k, CONVERGED, N_loc, G1_loc, G2_loc, G3_loc, &
    !$OMP          V1_loc, V2_loc, V3_loc, Gm11_loc, Gm22_loc, Gm33_loc, &
    !$OMP          InvGm11, InvGm22, InvGm33, D_loc, I1_loc, I2_loc, I3_loc, &
    !$OMP          Id1, Id2, Id3, FF, EF, a_Edd, b_Edd, INorm, h_d_1, h_d_2, h_d_3, bhDotV, &
    !$OMP          A_d_1, A_d_2, A_d_3, DET, D_Cand, N_minus_vDotG, &
    !$OMP          G1_0, G1_1, G1_2, G1_3, F1_0, F1_1, F1_2, F1_3, &
    !$OMP          G2_0, G2_1, G2_2, G2_3, F2_0, F2_1, F2_2, F2_3, &
    !$OMP          Gm_0, Gm_1, Gm_2, Gm_3, Fm_0, Fm_1, Fm_2, Fm_3, &
    !$OMP          Am_0, Am_1, Am_2, Am_3, AA11, AB1, Alpha1, Alpha2, &
    !$OMP          ResidualSq, NativeSq, StateScale, AmScale )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E
    DO iNodeZ = 1, nDOFZ

      N_loc  = CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS)
      G1_loc = CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G1,iS)
      G2_loc = CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G2,iS)
      G3_loc = CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G3,iS)

      IF ( N_loc == Zero .AND. G1_loc == Zero .AND. G2_loc == Zero .AND. G3_loc == Zero ) THEN
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_D ,iS) = Zero
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I1,iS) = Zero
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I2,iS) = Zero
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I3,iS) = Zero
        CYCLE
      END IF

      iNodeX   = MOD( (iNodeZ-1) / nDOFE, nDOFX ) + 1
      Gm11_loc = GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11)
      Gm22_loc = GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22)
      Gm33_loc = GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33)
      InvGm11  = One / Gm11_loc
      InvGm22  = One / Gm22_loc
      InvGm33  = One / Gm33_loc
      V1_loc   = PF(iNodeX,iZ2,iZ3,iZ4,iPF_V1)
      V2_loc   = PF(iNodeX,iZ2,iZ3,iZ4,iPF_V2)
      V3_loc   = PF(iNodeX,iZ2,iZ3,iZ4,iPF_V3)

      IF ( V1_loc == Zero .AND. V2_loc == Zero .AND. V3_loc == Zero ) THEN
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_D ,iS) = N_loc
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I1,iS) = G1_loc * InvGm11
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I2,iS) = G2_loc * InvGm22
        PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I3,iS) = G3_loc * InvGm33
        CYCLE
      END IF

      StateScale    = MAX( ABS(N_loc), ABS(G1_loc), ABS(G2_loc), ABS(G3_loc) )
      IF ( StateScale > Zero ) THEN
        NativeSq = SafeDivDP( N_loc,  StateScale )**2 &
                 + SafeDivDP( G1_loc, StateScale )**2 &
                 + SafeDivDP( G2_loc, StateScale )**2 &
                 + SafeDivDP( G3_loc, StateScale )**2
      ELSE
        NativeSq = Zero
      END IF
      N_minus_vDotG = N_loc - ( V1_loc*G1_loc + V2_loc*G2_loc + V3_loc*G3_loc )

      D_loc  = N_loc
      Id1    = G1_loc
      Id2    = G2_loc
      Id3    = G3_loc
      I1_loc = Id1 * InvGm11
      I2_loc = Id2 * InvGm22
      I3_loc = Id3 * InvGm33

      G1_0 = Zero; G1_1 = Zero; G1_2 = Zero; G1_3 = Zero
      F1_0 = Zero; F1_1 = Zero; F1_2 = Zero; F1_3 = Zero

      k         = 0
      CONVERGED = .FALSE.
      DO WHILE( .NOT. CONVERGED .AND. k < MaxIterations )
        k = k + 1

        FF    = FluxFactor( D_loc, I1_loc, I2_loc, I3_loc, Gm11_loc, Gm22_loc, Gm33_loc )
        INorm = ComputeVectorNorm3_Scalar &
                  ( SQRT( MAX( Gm11_loc, Zero ) ) * I1_loc, &
                    SQRT( MAX( Gm22_loc, Zero ) ) * I2_loc, &
                    SQRT( MAX( Gm33_loc, Zero ) ) * I3_loc )
        IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
          A_d_1 = Third * Gm11_loc * V1_loc
          A_d_2 = Third * Gm22_loc * V2_loc
          A_d_3 = Third * Gm33_loc * V3_loc
        ELSE
          EF     = EddingtonFactor( D_loc, FF )
          a_Edd  = Half * ( One - EF )
          b_Edd  = Half * ( Three * EF - One )
          h_d_1  = SafeDivDP( Gm11_loc * I1_loc, INorm )
          h_d_2  = SafeDivDP( Gm22_loc * I2_loc, INorm )
          h_d_3  = SafeDivDP( Gm33_loc * I3_loc, INorm )
          bhDotV = b_Edd * ( V1_loc * h_d_1 + V2_loc * h_d_2 + V3_loc * h_d_3 )
          A_d_1  = a_Edd * Gm11_loc * V1_loc + bhDotV * h_d_1
          A_d_2  = a_Edd * Gm22_loc * V2_loc + bhDotV * h_d_2
          A_d_3  = a_Edd * Gm33_loc * V3_loc + bhDotV * h_d_3
        END IF

        DET = One - ( V1_loc * A_d_1 + V2_loc * A_d_2 + V3_loc * A_d_3 )
        IF ( .NOT. ( ABS( DET ) > TINY(One) ) ) EXIT
        D_Cand = N_minus_vDotG / DET

        G2_0 = D_Cand
        G2_1 = G1_loc - A_d_1 * D_Cand
        G2_2 = G2_loc - A_d_2 * D_Cand
        G2_3 = G3_loc - A_d_3 * D_Cand

        F2_0 = G2_0 - D_loc
        F2_1 = G2_1 - Id1
        F2_2 = G2_2 - Id2
        F2_3 = G2_3 - Id3

        IF ( k == 1 ) THEN
          Gm_0 = G2_0
          Gm_1 = G2_1
          Gm_2 = G2_2
          Gm_3 = G2_3
        ELSE
          Am_0 = F1_0 - F2_0
          Am_1 = F1_1 - F2_1
          Am_2 = F1_2 - F2_2
          Am_3 = F1_3 - F2_3

          AmScale = MAX( ABS(Am_0), ABS(Am_1), ABS(Am_2), ABS(Am_3) )
          IF ( .NOT. ( AmScale > Zero ) ) THEN
            Alpha1 = Zero
          ELSE
            Am_0 = SafeDivDP( Am_0, AmScale )
            Am_1 = SafeDivDP( Am_1, AmScale )
            Am_2 = SafeDivDP( Am_2, AmScale )
            Am_3 = SafeDivDP( Am_3, AmScale )
            AA11 = Am_0*Am_0 + Am_1*Am_1 + Am_2*Am_2 + Am_3*Am_3
            AB1  = -( Am_0*SafeDivDP( F2_0, AmScale ) &
                    + Am_1*SafeDivDP( F2_1, AmScale ) &
                    + Am_2*SafeDivDP( F2_2, AmScale ) &
                    + Am_3*SafeDivDP( F2_3, AmScale ) )
            IF ( .NOT. ( AA11 > SqrtTiny ) ) THEN
              Alpha1 = Zero
            ELSE
              Alpha1 = AB1 / AA11
              IF ( .NOT. IsFiniteDP( Alpha1 ) ) Alpha1 = Zero
            END IF
          END IF
          Alpha2 = One - Alpha1

          Gm_0 = Alpha1 * G1_0 + Alpha2 * G2_0
          Gm_1 = Alpha1 * G1_1 + Alpha2 * G2_1
          Gm_2 = Alpha1 * G1_2 + Alpha2 * G2_2
          Gm_3 = Alpha1 * G1_3 + Alpha2 * G2_3
        END IF

        Fm_0 = Gm_0 - D_loc
        Fm_1 = Gm_1 - Id1
        Fm_2 = Gm_2 - Id2
        Fm_3 = Gm_3 - Id3
        IF ( StateScale > Zero ) THEN
          ResidualSq = SafeDivDP( Fm_0, StateScale )**2 &
                     + SafeDivDP( Fm_1, StateScale )**2 &
                     + SafeDivDP( Fm_2, StateScale )**2 &
                     + SafeDivDP( Fm_3, StateScale )**2
        ELSE
          ResidualSq = Zero
        END IF
        IF ( .NOT. IsFiniteDP( ResidualSq ) ) EXIT
        IF ( ResidualSq <= RtolSq * NativeSq ) THEN
          CONVERGED = .TRUE.
        ELSE
          G1_0 = G2_0; G1_1 = G2_1; G1_2 = G2_2; G1_3 = G2_3
          F1_0 = F2_0; F1_1 = F2_1; F1_2 = F2_2; F1_3 = F2_3
        END IF

        D_loc  = Gm_0
        Id1    = Gm_1
        Id2    = Gm_2
        Id3    = Gm_3
        I1_loc = Id1 * InvGm11
        I2_loc = Id2 * InvGm22
        I3_loc = Id3 * InvGm33
      END DO

      PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_D ,iS) = D_loc
      PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I1,iS) = I1_loc
      PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I2,iS) = I2_loc
      PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I3,iS) = I3_loc

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    CALL ComputeAuxiliary_TwoMoment &
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, PR, AR )

    CALL ComputeGray_TwoMoment &
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, PF, CR, PR, AR, GR )

  END SUBROUTINE ComputeFromConserved_TwoMoment_Work


  SUBROUTINE ComputeAuxiliary_TwoMoment &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, PR, AR )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)  :: &
      GX(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nGF)
    REAL(DP), INTENT(in)  :: &
      PR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nPR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      AR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nAR,1:nSpecies)

    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS, iNodeZ, iNodeE, iNodeX
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E
    REAL(DP) :: FF

    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

#if   defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( iNodeZ, FF )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( iNodeZ, FF ) &
    !$ACC PRESENT( GX, PR, AR )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(7) PRIVATE( iNodeZ, FF )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E
    DO iNodeX = 1, nDOFX
    DO iNodeE = 1, nDOFE

      iNodeZ = (iNodeX-1) * nDOFE + iNodeE

      FF = FluxFactor &
             ( PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_D ,iS), &
               PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I1,iS), &
               PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I2,iS), &
               PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I3,iS), &
               GX(iNodeX    ,iZ2,iZ3,iZ4,iGF_Gm_dd_11), &
               GX(iNodeX    ,iZ2,iZ3,iZ4,iGF_Gm_dd_22), &
               GX(iNodeX    ,iZ2,iZ3,iZ4,iGF_Gm_dd_33) )

      AR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iAR_F,iS) &
        = FF

      AR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iAR_K,iS) &
        = EddingtonFactor( PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_D,iS), FF )

      AR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iAR_Q,iS) &
        = HeatFluxFactor ( PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_D,iS), FF )

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

  END SUBROUTINE ComputeAuxiliary_TwoMoment


  SUBROUTINE ComputeGray_TwoMoment &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, PF, CR, PR, AR, GR )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)  :: &
      GX(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nGF)
    REAL(DP), INTENT(in)  :: &
      PF(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nPF)
    REAL(DP), INTENT(in)  :: &
      CR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nCR,1:nSpecies)
    REAL(DP), INTENT(in)  :: &
      PR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nPR,1:nSpecies)
    REAL(DP), INTENT(in)  :: &
      AR(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3), &
         iZ_B1(4):iZ_E1(4),1:nAR,1:nSpecies)
    REAL(DP), INTENT(out) :: &
      GR(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4), &
         1:nGR,1:nSpecies)

    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iGR, iS, iNodeZ, iNodeE, iNodeX
    INTEGER  :: iNodeXS, nNodesXS, iRemNodeXS
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ3_B, iZ4_B, nZ2, nZ3, nZ4
    REAL(DP) :: hc3, E_0, E, RMS_Int3, RMS_Int5
    REAL(DP) :: W2(1:nDOFE,iZ_B0(1):iZ_E0(1))
    REAL(DP) :: W3(1:nDOFE,iZ_B0(1):iZ_E0(1))
    REAL(DP) :: W3_RMS(1:nDOFE,iZ_B0(1):iZ_E0(1))
    REAL(DP) :: W5_RMS(1:nDOFE,iZ_B0(1):iZ_E0(1))

    REAL(DP) :: P_d_1, P_d_2, P_d_3
    REAL(DP) :: S_uu_11, S_uu_12, S_uu_13, S_uu_22, S_uu_23, S_uu_33
    REAL(DP) :: GR_Loc(1:nGR), W2_Val, W3_Val, PR_D_Val

    IF(UnitsActive)THEN
      hc3 = ( PlanckConstant * SpeedOfLight )**3
    ELSE
      hc3 = One
    END IF

    ! --- Integration Weights ---

    ASSOCIATE( dZ1 => MeshE % Width )

    E_0 = NodeCoordinate( MeshE, iZ_B0(1), 1 )

    DO iZ1    = iZ_B0(1), iZ_E0(1)
    DO iNodeE = 1, nDOFE

      E = NodeCoordinate( MeshE, iZ1, iNodeE )

      W2(iNodeE,iZ1)     = FourPi * WeightsE(iNodeE) * ( dZ1(iZ1) * E**2 / hc3 )
      W3(iNodeE,iZ1)     = W2(iNodeE,iZ1) * E
      W3_RMS(iNodeE,iZ1) = W2(iNodeE,iZ1) * ( E / E_0 )
      W5_RMS(iNodeE,iZ1) = W2(iNodeE,iZ1) * ( E / E_0 )**3

    END DO
    END DO

    END ASSOCIATE ! dZ1

    ! --- Integrate Over Energy ---
    ! Flatten (iNodeX, iZ2, iZ3, iZ4, iS) into one explicit spatial-node/species loop
    ! to work around Cray CCE 20 not collapsing COLLAPSE(5) correctly under
    ! THORNADO_OMP_OL (where it degraded to partitioning only the outer iS loop).
    iZ1_B    = iZ_B0(1)
    iZ1_E    = iZ_E0(1)
    iZ2_B    = iZ_B0(2)
    iZ3_B    = iZ_B0(3)
    iZ4_B    = iZ_B0(4)
    nZ2      = iZ_E0(2) - iZ_B0(2) + 1
    nZ3      = iZ_E0(3) - iZ_B0(3) + 1
    nZ4      = iZ_E0(4) - iZ_B0(4) + 1
    nNodesXS = MAX( 0, nDOFX ) * MAX( 0, nZ2 ) * MAX( 0, nZ3 ) * MAX( 0, nZ4 ) * MAX( 0, nSpecies )

#if   defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP MAP( to: W2, W3, W3_RMS, W5_RMS ) &
    !$OMP PRIVATE( iNodeX, iZ2, iZ3, iZ4, iS, iRemNodeXS, &
    !$OMP          iZ1, iNodeE, iNodeZ, iGR, E, RMS_Int3, RMS_Int5, &
    !$OMP          P_d_1, P_d_2, P_d_3, S_uu_11, S_uu_12, S_uu_13, &
    !$OMP          S_uu_22, S_uu_23, S_uu_33, GR_Loc, W2_Val, W3_Val, PR_D_Val ) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ3_B, iZ4_B, nZ2, nZ3, nZ4, nNodesXS, E_0 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( W2, W3, W3_RMS, W5_RMS ) &
    !$ACC PRIVATE( iNodeX, iZ2, iZ3, iZ4, iS, iRemNodeXS, &
    !$ACC          iZ1, iNodeE, iNodeZ, iGR, E, RMS_Int3, RMS_Int5, &
    !$ACC          P_d_1, P_d_2, P_d_3, S_uu_11, S_uu_12, S_uu_13, &
    !$ACC          S_uu_22, S_uu_23, S_uu_33, GR_Loc, W2_Val, W3_Val, PR_D_Val ) &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ3_B, iZ4_B, nZ2, nZ3, nZ4, nNodesXS, E_0 ) &
    !$ACC PRESENT( GX, PF, CR, PR, AR, GR )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iNodeX, iZ2, iZ3, iZ4, iS, iRemNodeXS, &
    !$OMP          iZ1, iNodeE, iNodeZ, iGR, E, RMS_Int3, RMS_Int5, &
    !$OMP          P_d_1, P_d_2, P_d_3, S_uu_11, S_uu_12, S_uu_13, &
    !$OMP          S_uu_22, S_uu_23, S_uu_33, GR_Loc, W2_Val, W3_Val, PR_D_Val )
#endif
    DO iNodeXS = 1, nNodesXS

      iRemNodeXS = iNodeXS - 1
      iNodeX     = 1 + MOD( iRemNodeXS, nDOFX )
      iRemNodeXS = iRemNodeXS / nDOFX
      iZ2        = iZ2_B + MOD( iRemNodeXS, nZ2 )
      iRemNodeXS = iRemNodeXS / nZ2
      iZ3        = iZ3_B + MOD( iRemNodeXS, nZ3 )
      iRemNodeXS = iRemNodeXS / nZ3
      iZ4        = iZ4_B + MOD( iRemNodeXS, nZ4 )
      iS         = 1 + iRemNodeXS / nZ4

      GR_Loc   = Zero
      RMS_Int3 = Zero
      RMS_Int5 = Zero

      DO iZ1    = iZ1_B, iZ1_E
      DO iNodeE = 1, nDOFE

        iNodeZ   = (iNodeX-1) * nDOFE + iNodeE
        W2_Val   = W2(iNodeE,iZ1)
        W3_Val   = W3(iNodeE,iZ1)
        PR_D_Val = PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_D,iS)

        GR_Loc(iGR_N ) = GR_Loc(iGR_N ) + W2_Val * CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS)
        GR_Loc(iGR_G1) = GR_Loc(iGR_G1) + W2_Val * CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G1,iS)
        GR_Loc(iGR_G2) = GR_Loc(iGR_G2) + W2_Val * CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G2,iS)
        GR_Loc(iGR_G3) = GR_Loc(iGR_G3) + W2_Val * CR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G3,iS)

        GR_Loc(iGR_D ) = GR_Loc(iGR_D ) + W2_Val * PR_D_Val
        GR_Loc(iGR_I1) = GR_Loc(iGR_I1) + W2_Val * PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I1,iS)
        GR_Loc(iGR_I2) = GR_Loc(iGR_I2) + W2_Val * PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I2,iS)
        GR_Loc(iGR_I3) = GR_Loc(iGR_I3) + W2_Val * PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I3,iS)

        CALL EulerianEnergyMoments( PR_D_Val,                                &
                                    PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I1,iS),    &
                                    PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I2,iS),    &
                                    PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I3,iS),    &
                                    AR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iAR_F,iS),     &
                                    PF(iNodeX,iZ2,iZ3,iZ4,iPF_V1),           &
                                    PF(iNodeX,iZ2,iZ3,iZ4,iPF_V2),           &
                                    PF(iNodeX,iZ2,iZ3,iZ4,iPF_V3),           &
                                    GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11),     &
                                    GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22),     &
                                    GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33),     &
                                    E, P_d_1, P_d_2, P_d_3,                  &
                                    S_uu_11, S_uu_12, S_uu_13,               &
                                    S_uu_22, S_uu_23, S_uu_33 )

        GR_Loc(iGR_E  ) = GR_Loc(iGR_E  ) + W3_Val * E
        GR_Loc(iGR_P1 ) = GR_Loc(iGR_P1 ) + W3_Val * P_d_1
        GR_Loc(iGR_P2 ) = GR_Loc(iGR_P2 ) + W3_Val * P_d_2
        GR_Loc(iGR_P3 ) = GR_Loc(iGR_P3 ) + W3_Val * P_d_3
        GR_Loc(iGR_S11) = GR_Loc(iGR_S11) + W3_Val * S_uu_11
        GR_Loc(iGR_S12) = GR_Loc(iGR_S12) + W3_Val * S_uu_12
        GR_Loc(iGR_S13) = GR_Loc(iGR_S13) + W3_Val * S_uu_13
        GR_Loc(iGR_S22) = GR_Loc(iGR_S22) + W3_Val * S_uu_22
        GR_Loc(iGR_S23) = GR_Loc(iGR_S23) + W3_Val * S_uu_23
        GR_Loc(iGR_S33) = GR_Loc(iGR_S33) + W3_Val * S_uu_33

        GR_Loc(iGR_J ) = GR_Loc(iGR_J ) + W3_Val * PR_D_Val
        GR_Loc(iGR_H1) = GR_Loc(iGR_H1) + W3_Val * PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I1,iS)
        GR_Loc(iGR_H2) = GR_Loc(iGR_H2) + W3_Val * PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I2,iS)
        GR_Loc(iGR_H3) = GR_Loc(iGR_H3) + W3_Val * PR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iPR_I3,iS)

        RMS_Int3 = RMS_Int3 + W3_RMS(iNodeE,iZ1) * PR_D_Val
        RMS_Int5 = RMS_Int5 + W5_RMS(iNodeE,iZ1) * PR_D_Val

        GR_Loc(iGR_F) = GR_Loc(iGR_F) + W2_Val * PR_D_Val * AR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iAR_F,iS)
        GR_Loc(iGR_K) = GR_Loc(iGR_K) + W2_Val * PR_D_Val * AR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iAR_K,iS)
        GR_Loc(iGR_Q) = GR_Loc(iGR_Q) + W2_Val * PR_D_Val * AR(iNodeZ,iZ1,iZ2,iZ3,iZ4,iAR_Q,iS)

      END DO
      END DO

      IF ( RMS_Int3 > TINY(One) .AND. RMS_Int5 >= Zero ) THEN
        GR_Loc(iGR_RMS) = E_0 * SQRT( RMS_Int5 / RMS_Int3 )
      ELSE
        GR_Loc(iGR_RMS) = Zero
      END IF
      IF ( GR_Loc(iGR_D) > TINY(One) ) THEN
        GR_Loc(iGR_F)   = GR_Loc(iGR_F) / GR_Loc(iGR_D)
        GR_Loc(iGR_K)   = GR_Loc(iGR_K) / GR_Loc(iGR_D)
        GR_Loc(iGR_Q)   = GR_Loc(iGR_Q) / GR_Loc(iGR_D)
      ELSE
        GR_Loc(iGR_F)   = Zero
        GR_Loc(iGR_K)   = Zero
        GR_Loc(iGR_Q)   = Zero
      END IF

      DO iGR = 1, nGR
        GR(iNodeX,iZ2,iZ3,iZ4,iGR,iS) = GR_Loc(iGR)
      END DO

    END DO

  END SUBROUTINE ComputeGray_TwoMoment


  SUBROUTINE ComputeTimeStep_TwoMoment &
    ( iX_B0, iX_E0, iX_B1, iX_E1, GX, CFL, TimeStep )

    INTEGER,  INTENT(in)  :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)  :: &
      GX(1:nDOFX, &
         iX_B1(1):iX_E1(1), &
         iX_B1(2):iX_E1(2), &
         iX_B1(3):iX_E1(3), &
         1:nGF)
    REAL(DP), INTENT(in)  :: &
      CFL
    REAL(DP), INTENT(out) :: &
      TimeStep

    INTEGER  :: iX1, iX2, iX3
    REAL(DP) :: dt(3)

    TimeStep = HUGE( One )
    dt       = HUGE( One )

    ASSOCIATE &
      ( dX1 => MeshX(1) % Width, &
        dX2 => MeshX(2) % Width, &
        dX3 => MeshX(3) % Width )

    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      dt(1) = dX1(iX1) * MINVAL( GX(:,iX1,iX2,iX3,iGF_h_1) )

      IF(iX_E0(2) .GT. iX_B0(2))THEN

        dt(2) = dX2(iX2) * MINVAL( GX(:,iX1,iX2,iX3,iGF_h_2) )

      END IF

      IF(iX_E0(3) .GT. iX_B0(3))THEN

        dt(3) = dX3(iX3) * MINVAL( GX(:,iX1,iX2,iX3,iGF_h_3) )

      END IF

      TimeStep = MIN( TimeStep, MINVAL( dt ) )

    END DO
    END DO
    END DO

    END ASSOCIATE ! dX1, etc.

    TimeStep = MAX( CFL * TimeStep, SqrtTiny )

  END SUBROUTINE ComputeTimeStep_TwoMoment


  SUBROUTINE ComputeTimeStep_TwoMoment_Realizability &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GX, U_F, CFL, TimeStep, Verbose_Option )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)  :: &
      GX (1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nGF)
    REAL(DP), INTENT(in)  :: &
      U_F(1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCF)
    REAL(DP), INTENT(in)  :: &
      CFL
    REAL(DP), INTENT(out) :: &
      TimeStep
    LOGICAL, INTENT(in), OPTIONAL :: &
      Verbose_Option

    REAL(DP), PARAMETER :: Gamma_X = Half
    REAL(DP), PARAMETER :: Gamma_E = Half

    LOGICAL  :: Verbose
    INTEGER  :: iX_B0(3), iX_E0(3)
    INTEGER  :: iX_B1(3), iX_E1(3)
    INTEGER  :: iX1, iX2, iX3, iNodeX, iE
    REAL(DP) :: xQ(nNodes), wQ(nNodes)
    REAL(DP) :: TimeStep_X, dt_X(3)
    REAL(DP) :: TimeStep_E, dt_E
    REAL(DP) :: h_d_1, h_d_2, h_d_3
    REAL(DP) :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP) :: V_d_1, V_d_2, V_d_3, AbsV
    REAL(DP) :: CFL_Eff_X, CFL_Eff_E
    REAL(DP) :: dE_Min, A(3,3), Lambda(3), Alpha_E

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: dV_u_dX1, dV_d_dX1, dGm_dd_dX1
    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: dV_u_dX2, dV_d_dX2, dGm_dd_dX2
    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: dV_u_dX3, dV_d_dX3, dGm_dd_dX3

    ALLOCATE(   dV_u_dX1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE(   dV_d_dX1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE( dGm_dd_dX1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE(   dV_u_dX2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE(   dV_d_dX2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE( dGm_dd_dX2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE(   dV_u_dX3(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE(   dV_d_dX3(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
    ALLOCATE( dGm_dd_dX3(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )

    IF(PRESENT( Verbose_Option ))THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .FALSE.
    END IF

    ASSOCIATE &
      ( dX1 => MeshX(1) % Width, &
        dX2 => MeshX(2) % Width, &
        dX3 => MeshX(3) % Width, &
        dE  => MeshE    % Width, &
        E_C => MeshE    % Center )

    iX_B0 = iZ_B0(2:4)
    iX_E0 = iZ_E0(2:4)
    iX_B1 = iZ_B1(2:4)
    iX_E1 = iZ_E1(2:4)

    TimeStep_X = HUGE( One )
    TimeStep_E = HUGE( One )
    dt_X       = HUGE( One )
    dt_E       = HUGE( One )

    CALL GetQuadrature( nNodes, xQ, wQ, 'Lobatto' )

    CFL_Eff_X = Gamma_X * wQ(nNodes) / DBLE( nDimsX )
    CFL_Eff_E = Gamma_E * wQ(nNodes)

    dE_Min = HUGE( One ) ! --- Min of dE / E_H
    DO iE = iZ_B0(1), iZ_E0(1)
      dE_Min = MIN( dE_Min, dE(iE) / ( E_C(iE) + Half * dE(iE) ) )
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: E_C, dE, dX1, dX2, dX3, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$OMP          iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
    !$OMP          TimeStep_X, TimeStep_E, dt_X, dt_E,  &
    !$OMP          CFL, CFL_Eff_X, CFL_Eff_E, dE_Min ) &
    !$OMP MAP( alloc: dV_u_dX1, dV_d_dX1, dGm_dd_dX1, &
    !$OMP             dV_u_dX2, dV_d_dX2, dGm_dd_dX2, &
    !$OMP             dV_u_dX3, dV_d_dX3, dGm_dd_dX3 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( E_C, dE, dX1, dX2, dX3, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$ACC         iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
    !$ACC         TimeStep_X, TimeStep_E, dt_X, dt_E,  &
    !$ACC         CFL, CFL_Eff_X, CFL_Eff_E, dE_Min ) &
    !$ACC CREATE( dV_u_dX1, dV_d_dX1, dGm_dd_dX1, &
    !$ACC         dV_u_dX2, dV_d_dX2, dGm_dd_dX2, &
    !$ACC         dV_u_dX3, dV_d_dX3, dGm_dd_dX3 )
#endif

    CALL ComputeWeakDerivatives_X1 &
           ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
             dV_u_dX1, dV_d_dX1, dGm_dd_dX1 )

    CALL ComputeWeakDerivatives_X2 &
           ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
             dV_u_dX2, dV_d_dX2, dGm_dd_dX2 )

    CALL ComputeWeakDerivatives_X3 &
           ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
             dV_u_dX3, dV_d_dX3, dGm_dd_dX3 )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP PRIVATE( A, Lambda, dt_X, AbsV, Alpha_E, dt_E,  &
    !$OMP          h_d_1, h_d_2, h_d_3, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, &
    !$OMP          V_d_1, V_d_2, V_d_3 ) &
    !$OMP REDUCTION( MIN : TimeStep_X, TimeStep_E )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRIVATE( A, Lambda, dt_X, AbsV, Alpha_E, dt_E,  &
    !$ACC          h_d_1, h_d_2, h_d_3, &
    !$ACC          Gm_dd_11, Gm_dd_22, Gm_dd_33, &
    !$ACC          V_d_1, V_d_2, V_d_3 ) &
    !$ACC REDUCTION( MIN : TimeStep_X, TimeStep_E )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) &
    !$OMP PRIVATE( A, Lambda, dt_X, AbsV, Alpha_E, dt_E,  &
    !$OMP          h_d_1, h_d_2, h_d_3, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, &
    !$OMP          V_d_1, V_d_2, V_d_3 ) &
    !$OMP REDUCTION( MIN : TimeStep_X, TimeStep_E )
#endif
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO iNodeX = 1, nDOFX

        h_d_1 = GX(iNodeX,iX1,iX2,iX3,iGF_h_1)
        h_d_2 = GX(iNodeX,iX1,iX2,iX3,iGF_h_2)
        h_d_3 = GX(iNodeX,iX1,iX2,iX3,iGF_h_3)

        Gm_dd_11 = MAX( h_d_1**2, SqrtTiny )
        Gm_dd_22 = MAX( h_d_2**2, SqrtTiny )
        Gm_dd_33 = MAX( h_d_3**2, SqrtTiny )

        V_d_1 = U_F(iNodeX,iX1,iX2,iX3,iCF_S1) / U_F(iNodeX,iX1,iX2,iX3,iCF_D)
        V_d_2 = U_F(iNodeX,iX1,iX2,iX3,iCF_S2) / U_F(iNodeX,iX1,iX2,iX3,iCF_D)
        V_d_3 = U_F(iNodeX,iX1,iX2,iX3,iCF_S3) / U_F(iNodeX,iX1,iX2,iX3,iCF_D)

        AbsV = SQRT(   V_d_1**2 / Gm_dd_11 &
                     + V_d_2**2 / Gm_dd_22 &
                     + V_d_3**2 / Gm_dd_33 )

        ! --- Time Step from Spatial Divergence ---

        dt_X(1) = CFL_Eff_X * ( One - AbsV ) * dX1(iX1) * h_d_1
        dt_X(2) = CFL_Eff_X * ( One - AbsV ) * dX2(iX2) * h_d_2
        dt_X(3) = CFL_Eff_X * ( One - AbsV ) * dX3(iX3) * h_d_3

        TimeStep_X = MIN( TimeStep_X, MINVAL( dt_X ) )

        ! --- Eigenvalues of Quadratic Form Matrix ---

        A(:,1) = Half * [ Two * dV_u_dX1(iNodeX,1,iX1,iX2,iX3), &
                                dV_u_dX2(iNodeX,1,iX1,iX2,iX3)  &
                              + dV_u_dX1(iNodeX,2,iX1,iX2,iX3), &
                                dV_u_dX3(iNodeX,1,iX1,iX2,iX3)  &
                              + dV_u_dX1(iNodeX,3,iX1,iX2,iX3) ]
        A(:,2) = Half * [       dV_u_dX1(iNodeX,2,iX1,iX2,iX3)  &
                              + dV_u_dX2(iNodeX,1,iX1,iX2,iX3), &
                          Two * dV_u_dX2(iNodeX,2,iX1,iX2,iX3), &
                                dV_u_dX3(iNodeX,2,iX1,iX2,iX3)  &
                              + dV_u_dX2(iNodeX,3,iX1,iX2,iX3) ]
        A(:,3) = Half * [       dV_u_dX1(iNodeX,3,iX1,iX2,iX3)  &
                              + dV_u_dX3(iNodeX,1,iX1,iX2,iX3), &
                                dV_u_dX2(iNodeX,3,iX1,iX2,iX3)  &
                              + dV_u_dX3(iNodeX,2,iX1,iX2,iX3), &
                          Two * dV_u_dX3(iNodeX,3,iX1,iX2,iX3) ]

        CALL EigenvaluesSymmetric3( A, Lambda )

        Alpha_E = MAX( MAXVAL( ABS( Lambda ) ), SqrtTiny )

        ! --- Time Step from Energy Divergence ---

        dt_E = CFL_Eff_E * ( One - AbsV ) * dE_Min / Alpha_E

        TimeStep_E = MIN( TimeStep_E, dt_E )

      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( from: TimeStep_X, TimeStep_E ) &
    !$OMP MAP( release: E_C, dE, dX1, dX2, dX3, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$OMP               iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
    !$OMP               dt_X, dt_E,  &
    !$OMP               CFL, CFL_Eff_X, CFL_Eff_E, dE_Min, &
    !$OMP               dV_u_dX1, dV_d_dX1, dGm_dd_dX1, &
    !$OMP               dV_u_dX2, dV_d_dX2, dGm_dd_dX2, &
    !$OMP               dV_u_dX3, dV_d_dX3, dGm_dd_dX3 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC COPYOUT( TimeStep_X, TimeStep_E ) &
    !$ACC DELETE( E_C, dE, dX1, dX2, dX3, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$ACC         iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
    !$ACC         dt_X, dt_E,  &
    !$ACC         CFL, CFL_Eff_X, CFL_Eff_E, dE_Min, &
    !$ACC         dV_u_dX1, dV_d_dX1, dGm_dd_dX1, &
    !$ACC         dV_u_dX2, dV_d_dX2, dGm_dd_dX2, &
    !$ACC         dV_u_dX3, dV_d_dX3, dGm_dd_dX3 )
#endif

    TimeStep = MAX( CFL * MIN( TimeStep_X, TimeStep_E ), SqrtTiny )

    IF(Verbose)THEN
      WRITE(*,'(A8,A7,ES12.6E2,A8,ES12.6E2)') &
        '', 'dt_X = ', TimeStep_X, ' dt_E = ', TimeStep_E
    END IF

    END ASSOCIATE ! dX1, etc.

  END SUBROUTINE ComputeTimeStep_TwoMoment_Realizability


  FUNCTION Flux_E &
    ( D, I_u_1, I_u_2, I_u_3, &
      V_u_1, V_u_2, V_u_3, &
      dV_u_1_dX1, dV_u_2_dX1, dV_u_3_dX1, &
      dV_u_1_dX2, dV_u_2_dX2, dV_u_3_dX2, &
      dV_u_1_dX3, dV_u_2_dX3, dV_u_3_dX3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      dGm_dd_11_dX1, dGm_dd_22_dX1, dGm_dd_33_dX1, &
      dGm_dd_11_dX2, dGm_dd_22_dX2, dGm_dd_33_dX2, &
      dGm_dd_11_dX3, dGm_dd_22_dX3, dGm_dd_33_dX3 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP)             :: Flux_E(4)
    REAL(DP), INTENT(in) :: D, I_u_1, I_u_2, I_u_3
    REAL(DP), INTENT(in) :: V_u_1, V_u_2, V_u_3
    REAL(DP), INTENT(in) :: dV_u_1_dX1, dV_u_2_dX1, dV_u_3_dX1
    REAL(DP), INTENT(in) :: dV_u_1_dX2, dV_u_2_dX2, dV_u_3_dX2
    REAL(DP), INTENT(in) :: dV_u_1_dX3, dV_u_2_dX3, dV_u_3_dX3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(in) :: dGm_dd_11_dX1, dGm_dd_22_dX1, dGm_dd_33_dX1
    REAL(DP), INTENT(in) :: dGm_dd_11_dX2, dGm_dd_22_dX2, dGm_dd_33_dX2
    REAL(DP), INTENT(in) :: dGm_dd_11_dX3, dGm_dd_22_dX3, dGm_dd_33_dX3

    REAL(DP) :: k_uu(3,3), l_uuu(3,3,3)
    REAL(DP) :: VdotGradGm_dd_11
    REAL(DP) :: VdotGradGm_dd_22
    REAL(DP) :: VdotGradGm_dd_33

    VdotGradGm_dd_11 &
      = V_u_1 * dGm_dd_11_dX1 + V_u_2 * dGm_dd_11_dX2 + V_u_3 * dGm_dd_11_dX3

    VdotGradGm_dd_22 &
      = V_u_1 * dGm_dd_22_dX1 + V_u_2 * dGm_dd_22_dX2 + V_u_3 * dGm_dd_22_dX3

    VdotGradGm_dd_33 &
      = V_u_1 * dGm_dd_33_dX1 + V_u_2 * dGm_dd_33_dX2 + V_u_3 * dGm_dd_33_dX3

    ! --- Eddington Tensor Components ---

    CALL ComputeEddingtonTensorComponents_uu &
           ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, k_uu )

    ! --- Heat Flux Tensor Components ---

    CALL ComputeHeatFluxTensorComponents_uuu &
           ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, l_uuu )

    ! --- Number Density ---

    Flux_E(1) &
      = - (   Gm_dd_11 * (   k_uu(1,1) * dV_u_1_dX1 &
                           + k_uu(2,1) * dV_u_1_dX2 &
                           + k_uu(3,1) * dV_u_1_dX3 ) &
            + Gm_dd_22 * (   k_uu(1,2) * dV_u_2_dX1 &
                           + k_uu(2,2) * dV_u_2_dX2 &
                           + k_uu(3,2) * dV_u_2_dX3 ) &
            + Gm_dd_33 * (   k_uu(1,3) * dV_u_3_dX1 &
                           + k_uu(2,3) * dV_u_3_dX2 &
                           + k_uu(3,3) * dV_u_3_dX3 ) ) * D

    Flux_E(1) &
      = Flux_E(1) &
          - Half * (   k_uu(1,1) * VdotGradGm_dd_11 &
                     + k_uu(2,2) * VdotGradGm_dd_22 &
                     + k_uu(3,3) * VdotGradGm_dd_33 ) * D

    ! --- Number Flux Density (Component 1) ---

    Flux_E(2) &
      = - Gm_dd_11 * (   Gm_dd_11 * (   l_uuu(1,1,1) * dV_u_1_dX1 &
                                      + l_uuu(1,2,1) * dV_u_1_dX2 &
                                      + l_uuu(1,3,1) * dV_u_1_dX3 ) &
                       + Gm_dd_22 * (   l_uuu(2,1,1) * dV_u_2_dX1 &
                                      + l_uuu(2,2,1) * dV_u_2_dX2 &
                                      + l_uuu(2,3,1) * dV_u_2_dX3 ) &
                       + Gm_dd_33 * (   l_uuu(3,1,1) * dV_u_3_dX1 &
                                      + l_uuu(3,2,1) * dV_u_3_dX2 &
                                      + l_uuu(3,3,1) * dV_u_3_dX3 ) ) * D

    Flux_E(2) &
      = Flux_E(2) &
          - Half * Gm_dd_11 * (   l_uuu(1,1,1) * VdotGradGm_dd_11 &
                                + l_uuu(2,2,1) * VdotGradGm_dd_22 &
                                + l_uuu(3,3,1) * VdotGradGm_dd_33 ) * D

    ! --- Number Flux Density (Component 2) ---

    Flux_E(3) &
      = - Gm_dd_22 * (   Gm_dd_11 * (   l_uuu(1,1,2) * dV_u_1_dX1 &
                                      + l_uuu(1,2,2) * dV_u_1_dX2 &
                                      + l_uuu(1,3,2) * dV_u_1_dX3 ) &
                       + Gm_dd_22 * (   l_uuu(2,1,2) * dV_u_2_dX1 &
                                      + l_uuu(2,2,2) * dV_u_2_dX2 &
                                      + l_uuu(2,3,2) * dV_u_2_dX3 ) &
                       + Gm_dd_33 * (   l_uuu(3,1,2) * dV_u_3_dX1 &
                                      + l_uuu(3,2,2) * dV_u_3_dX2 &
                                      + l_uuu(3,3,2) * dV_u_3_dX3 ) ) * D

    Flux_E(3) &
      = Flux_E(3) &
          - Half * Gm_dd_22 * (   l_uuu(1,1,2) * VdotGradGm_dd_11 &
                                + l_uuu(2,2,2) * VdotGradGm_dd_22 &
                                + l_uuu(3,3,2) * VdotGradGm_dd_33 ) * D

    ! --- Number Flux Density (Component 3) ---

    Flux_E(4) &
      = - Gm_dd_33 * (   Gm_dd_11 * (   l_uuu(3,1,1) * dV_u_1_dX1 &
                                      + l_uuu(3,1,2) * dV_u_1_dX2 &
                                      + l_uuu(3,1,3) * dV_u_1_dX3 ) &
                       + Gm_dd_22 * (   l_uuu(3,2,1) * dV_u_2_dX1 &
                                      + l_uuu(3,2,2) * dV_u_2_dX2 &
                                      + l_uuu(3,2,3) * dV_u_2_dX3 ) &
                       + Gm_dd_33 * (   l_uuu(3,3,1) * dV_u_3_dX1 &
                                      + l_uuu(3,3,2) * dV_u_3_dX2 &
                                      + l_uuu(3,3,3) * dV_u_3_dX3 ) ) * D

    Flux_E(4) &
      = Flux_E(4) &
          - Half * Gm_dd_33 * (   l_uuu(1,1,3) * VdotGradGm_dd_11 &
                                + l_uuu(2,2,3) * VdotGradGm_dd_22 &
                                + l_uuu(3,3,3) * VdotGradGm_dd_33 ) * D

    RETURN
  END FUNCTION Flux_E


  FUNCTION Flux_X1 &
    ( D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP)             :: Flux_X1(4)
    REAL(DP), INTENT(in) :: D, I_u_1, I_u_2, I_u_3
    REAL(DP), INTENT(in) ::    V_u_1, V_u_2, V_u_3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33

    REAL(DP) :: FF, EF, a, b, INorm
    REAL(DP) :: h_u_1, h_d_1, h_d_2, h_d_3
    REAL(DP) :: K_ud_11, K_ud_12, K_ud_13

    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_u_1 = Zero

      h_d_1 = Zero
      h_d_2 = Zero
      h_d_3 = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_u_1 = SafeDivDP( I_u_1, INorm )

      h_d_1 = SafeDivDP( Gm_dd_11 * I_u_1, INorm )
      h_d_2 = SafeDivDP( Gm_dd_22 * I_u_2, INorm )
      h_d_3 = SafeDivDP( Gm_dd_33 * I_u_3, INorm )
    END IF

    K_ud_11 = ( a + b * h_u_1 * h_d_1 ) * D
    K_ud_12 = (     b * h_u_1 * h_d_2 ) * D
    K_ud_13 = (     b * h_u_1 * h_d_3 ) * D


    Flux_X1(1) = I_u_1   + V_u_1 * D

    Flux_X1(2) = K_ud_11 + V_u_1 * Gm_dd_11 * I_u_1

    Flux_X1(3) = K_ud_12 + V_u_1 * Gm_dd_22 * I_u_2

    Flux_X1(4) = K_ud_13 + V_u_1 * Gm_dd_33 * I_u_3

    RETURN
  END FUNCTION Flux_X1


  FUNCTION Flux_X2 &
    ( D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP) :: Flux_X2(4)
    REAL(DP), INTENT(in) :: D, I_u_1, I_u_2, I_u_3
    REAL(DP), INTENT(in) ::    V_u_1, V_u_2, V_u_3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33

    REAL(DP) :: FF, EF, a, b, INorm
    REAL(DP) :: h_u_2, h_d_1, h_d_2, h_d_3
    REAL(DP) :: K_ud_21, K_ud_22, K_ud_23

    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_u_2 = Zero

      h_d_1 = Zero
      h_d_2 = Zero
      h_d_3 = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_u_2 = SafeDivDP( I_u_2, INorm )

      h_d_1 = SafeDivDP( Gm_dd_11 * I_u_1, INorm )
      h_d_2 = SafeDivDP( Gm_dd_22 * I_u_2, INorm )
      h_d_3 = SafeDivDP( Gm_dd_33 * I_u_3, INorm )
    END IF

    K_ud_21 = (     b * h_u_2 * h_d_1 ) * D
    K_ud_22 = ( a + b * h_u_2 * h_d_2 ) * D
    K_ud_23 = (     b * h_u_2 * h_d_3 ) * D


    Flux_X2(1) = I_u_2   + V_u_2 * D

    Flux_X2(2) = K_ud_21 + V_u_2 * Gm_dd_11 * I_u_1

    Flux_X2(3) = K_ud_22 + V_u_2 * Gm_dd_22 * I_u_2

    Flux_X2(4) = K_ud_23 + V_u_2 * Gm_dd_33 * I_u_3

    RETURN
  END FUNCTION Flux_X2


  FUNCTION Flux_X3 &
    ( D, I_u_1, I_u_2, I_u_3, V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP) :: Flux_X3(4)
    REAL(DP), INTENT(in) :: D, I_u_1, I_u_2, I_u_3
    REAL(DP), INTENT(in) ::    V_u_1, V_u_2, V_u_3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33

    REAL(DP) :: FF, EF, a, b, INorm
    REAL(DP) :: h_u_3, h_d_1, h_d_2, h_d_3
    REAL(DP) :: K_ud_31, K_ud_32, K_ud_33

    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_u_3 = Zero

      h_d_1 = Zero
      h_d_2 = Zero
      h_d_3 = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_u_3 = SafeDivDP( I_u_3, INorm )

      h_d_1 = SafeDivDP( Gm_dd_11 * I_u_1, INorm )
      h_d_2 = SafeDivDP( Gm_dd_22 * I_u_2, INorm )
      h_d_3 = SafeDivDP( Gm_dd_33 * I_u_3, INorm )
    END IF

    K_ud_31 = (     b * h_u_3 * h_d_1 ) * D
    K_ud_32 = (     b * h_u_3 * h_d_2 ) * D
    K_ud_33 = ( a + b * h_u_3 * h_d_3 ) * D


    Flux_X3(1) = I_u_3   + V_u_3 * D

    Flux_X3(2) = K_ud_31 + V_u_3 * Gm_dd_11 * I_u_1

    Flux_X3(3) = K_ud_32 + V_u_3 * Gm_dd_22 * I_u_2

    Flux_X3(4) = K_ud_33 + V_u_3 * Gm_dd_33 * I_u_3

    RETURN
  END FUNCTION Flux_X3


  SUBROUTINE ComputeEddingtonTensorComponents_uu &
    ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, k_uu )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: &
      D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: &
      k_uu(3,3)

    INTEGER  :: i, j
    REAL(DP) :: FF, EF, a, b, INorm
    REAL(DP) :: h_u(3), Gm_uu(3,3)


    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_u = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_u(1) = SafeDivDP( I_u_1, INorm )
      h_u(2) = SafeDivDP( I_u_2, INorm )
      h_u(3) = SafeDivDP( I_u_3, INorm )
    END IF

    Gm_uu      = Zero
    Gm_uu(1,1) = One / Gm_dd_11
    Gm_uu(2,2) = One / Gm_dd_22
    Gm_uu(3,3) = One / Gm_dd_33

    DO j = 1, 3
    DO i = 1, 3

      k_uu(i,j) = a * Gm_uu(i,j) + b * h_u(i) * h_u(j)

    END DO
    END DO


  END SUBROUTINE ComputeEddingtonTensorComponents_uu


  SUBROUTINE ComputeEddingtonTensorComponents_dd &
    ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: &
      D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: &
      k_dd_11, k_dd_12, k_dd_13, k_dd_22, k_dd_23, k_dd_33

    REAL(DP) :: FF, EF, a, b, INorm
    REAL(DP) :: h_d_1, h_d_2, h_d_3


    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_d_1 = Zero
      h_d_2 = Zero
      h_d_3 = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_d_1 = SafeDivDP( Gm_dd_11 * I_u_1, INorm )
      h_d_2 = SafeDivDP( Gm_dd_22 * I_u_2, INorm )
      h_d_3 = SafeDivDP( Gm_dd_33 * I_u_3, INorm )
    END IF

    ! --- Diagonal Eddington Tensor Components ---

    k_dd_11 = a * Gm_dd_11 + b * h_d_1 * h_d_1
    k_dd_22 = a * Gm_dd_22 + b * h_d_2 * h_d_2
    k_dd_33 = a * Gm_dd_33 + b * h_d_3 * h_d_3

    ! --- Off-Diagonal Eddington Tensor Components ---

    k_dd_12 = b * h_d_1 * h_d_2
    k_dd_13 = b * h_d_1 * h_d_3
    k_dd_23 = b * h_d_2 * h_d_3


  END SUBROUTINE ComputeEddingtonTensorComponents_dd


  FUNCTION EddingtonTensorComponents_dd &
    ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: &
      D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP)              :: &
      EddingtonTensorComponents_dd(3,3)

    INTEGER  :: i, j
    REAL(DP) :: FF, EF, a, b, INorm
    REAL(DP) :: h_d(3), Gm_dd(3,3)


    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_d = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_d(1) = SafeDivDP( Gm_dd_11 * I_u_1, INorm )
      h_d(2) = SafeDivDP( Gm_dd_22 * I_u_2, INorm )
      h_d(3) = SafeDivDP( Gm_dd_33 * I_u_3, INorm )
    END IF

    Gm_dd = Zero
    Gm_dd(1,1) = Gm_dd_11
    Gm_dd(2,2) = Gm_dd_22
    Gm_dd(3,3) = Gm_dd_33

    DO j = 1, 3
    DO i = 1, 3

      EddingtonTensorComponents_dd(i,j) &
        = a * Gm_dd(i,j) + b * h_d(i) * h_d(j)

    END DO
    END DO

    RETURN

  END FUNCTION EddingtonTensorComponents_dd


  SUBROUTINE ComputeEddingtonTensorComponents_ud &
    ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      k_ud_11, k_ud_12, k_ud_13, k_ud_22, k_ud_23, k_ud_33 )
#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: &
      D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: &
      k_ud_11, k_ud_12, k_ud_13, k_ud_22, k_ud_23, k_ud_33

    REAL(DP) :: FF, EF, a, b, INorm
    REAL(DP) :: h_u_1, h_u_2, h_u_3
    REAL(DP) :: h_d_1, h_d_2, h_d_3


    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_u_1 = Zero
      h_u_2 = Zero
      h_u_3 = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_u_1 = SafeDivDP( I_u_1, INorm )
      h_u_2 = SafeDivDP( I_u_2, INorm )
      h_u_3 = SafeDivDP( I_u_3, INorm )
    END IF

    h_d_1 = Gm_dd_11 * h_u_1
    h_d_2 = Gm_dd_22 * h_u_2
    h_d_3 = Gm_dd_33 * h_u_3

    ! --- Diagonal Eddington Tensor Components ---

    k_ud_11 = a + b * h_u_1 * h_d_1
    k_ud_22 = a + b * h_u_2 * h_d_2
    k_ud_33 = a + b * h_u_3 * h_d_3

    ! --- Off-Diagonal Eddington Tensor Components ---

    k_ud_12 = b * h_u_1 * h_d_2
    k_ud_13 = b * h_u_1 * h_d_3
    k_ud_23 = b * h_u_2 * h_d_3


  END SUBROUTINE ComputeEddingtonTensorComponents_ud


  SUBROUTINE ComputeHeatFluxTensorComponents_uuu &
    ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, l_uuu )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: &
      D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: &
      l_uuu(3,3,3)

    INTEGER  :: i, j, k
    REAL(DP) :: FF, HF, a, b, INorm
    REAL(DP) :: h_u(3), Gm_uu(3,3)

    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      HF = Zero
      a = Zero
      b = Zero

      h_u = Zero
    ELSE
      HF = HeatFluxFactor( D, FF )
      a = Half * ( FF - HF )
      b = Half * ( Five * HF - Three * FF )

      h_u(1) = SafeDivDP( I_u_1, INorm )
      h_u(2) = SafeDivDP( I_u_2, INorm )
      h_u(3) = SafeDivDP( I_u_3, INorm )
    END IF

    Gm_uu      = Zero
    Gm_uu(1,1) = One / Gm_dd_11
    Gm_uu(2,2) = One / Gm_dd_22
    Gm_uu(3,3) = One / Gm_dd_33

    DO k = 1, 3
    DO j = 1, 3
    DO i = 1, 3

      l_uuu(i,j,k) &
        = a * (   h_u(i) * Gm_uu(j,k) &
                + h_u(j) * Gm_uu(i,k) &
                + h_u(k) * Gm_uu(i,j) ) &
          + b * h_u(i) * h_u(j) * h_u(k)

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeHeatFluxTensorComponents_uuu


  SUBROUTINE ComputeHeatFluxTensorComponents_uud &
    ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      l_uud_111, l_uud_121, l_uud_131, l_uud_221, l_uud_231, l_uud_331, &
      l_uud_222, l_uud_223, l_uud_333, l_uud_332 )
#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: &
      D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: &
      l_uud_111, l_uud_121, l_uud_131, &
                 l_uud_221, l_uud_231, &
                            l_uud_331, &
      l_uud_222, l_uud_223, &
      l_uud_333, l_uud_332

    REAL(DP) :: FF, HF, a, b, INorm
    REAL(DP) :: h_u_1, h_u_2, h_u_3
    REAL(DP) :: h_d_1, h_d_2, h_d_3

    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      HF = Zero
      a = Zero
      b = Zero

      h_u_1 = Zero
      h_u_2 = Zero
      h_u_3 = Zero
    ELSE
      HF = HeatFluxFactor( D, FF )
      a = Half * ( FF - HF )
      b = Half * ( Five * HF - Three * FF )

      h_u_1 = SafeDivDP( I_u_1, INorm )
      h_u_2 = SafeDivDP( I_u_2, INorm )
      h_u_3 = SafeDivDP( I_u_3, INorm )
    END IF

    h_d_1 = Gm_dd_11 * h_u_1
    h_d_2 = Gm_dd_22 * h_u_2
    h_d_3 = Gm_dd_33 * h_u_3

    ! --- Diagonal Heat Flux Tensor Components ---

    l_uud_111 &
      = a * ( h_u_1 + Two * h_u_1 ) + b * h_u_1 * h_u_1 * h_d_1
    l_uud_222 &
      = a * ( h_u_2 + Two * h_u_2 ) + b * h_u_2 * h_u_2 * h_d_2
    l_uud_333 &
      = a * ( h_u_3 + Two * h_u_3 ) + b * h_u_3 * h_u_3 * h_d_3

    ! --- Off-Diagonal Heat Flux Tensor Components ---

    l_uud_121 &
      = a * h_u_2 + b * h_u_1 * h_u_2 * h_d_1
    l_uud_131 &
      = a * h_u_3 + b * h_u_1 * h_u_3 * h_d_1
    l_uud_221 &
      = a * h_d_1 / Gm_dd_22 + b * h_u_2 * h_u_2 * h_d_1
    l_uud_231 &
      =                        b * h_u_2 * h_u_3 * h_d_1
    l_uud_331 &
      = a * h_d_1 / Gm_dd_33 + b * h_u_3 * h_u_3 * h_d_1
    l_uud_223 &
      = a * h_d_3 / Gm_dd_22 + b * h_u_2 * h_u_2 * h_d_3
    l_uud_332 &
      = a * h_d_2 / Gm_dd_33 + b * h_u_3 * h_u_3 * h_d_2

  END SUBROUTINE ComputeHeatFluxTensorComponents_uud


  SUBROUTINE ComputeHeatFluxTensorComponents_udd &
    ( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      l_udd_111, l_udd_121, l_udd_131, l_udd_221, l_udd_231, l_udd_331, &
      l_udd_222, l_udd_223, l_udd_333, l_udd_332 )
#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: &
      D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: &
      l_udd_111, l_udd_121, l_udd_131, &
                 l_udd_221, l_udd_231, &
                            l_udd_331, &
      l_udd_222, l_udd_223, &
      l_udd_333, l_udd_332

    REAL(DP) :: FF, HF, a, b, INorm
    REAL(DP) :: h_u_1, h_u_2, h_u_3
    REAL(DP) :: h_d_1, h_d_2, h_d_3

    FF    = FluxFactor( D, I_u_1, I_u_2, I_u_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      HF = Zero
      a = Zero
      b = Zero

      h_u_1 = Zero
      h_u_2 = Zero
      h_u_3 = Zero
    ELSE
      HF = HeatFluxFactor( D, FF )
      a = Half * ( FF - HF )
      b = Half * ( Five * HF - Three * FF )

      h_u_1 = SafeDivDP( I_u_1, INorm )
      h_u_2 = SafeDivDP( I_u_2, INorm )
      h_u_3 = SafeDivDP( I_u_3, INorm )
    END IF

    h_d_1 = Gm_dd_11 * h_u_1
    h_d_2 = Gm_dd_22 * h_u_2
    h_d_3 = Gm_dd_33 * h_u_3

    ! --- Diagonal Heat Flux Tensor Components ---

    l_udd_111 &
      = a * ( h_d_1 + Two * h_d_1 ) + b * h_u_1 * h_d_1 * h_d_1
    l_udd_222 &
      = a * ( h_d_2 + Two * h_d_2 ) + b * h_u_2 * h_d_2 * h_d_2
    l_udd_333 &
      = a * ( h_d_3 + Two * h_d_3 ) + b * h_u_3 * h_d_3 * h_d_3

    ! --- Off-Diagonal Heat Flux Tensor Components ---

    l_udd_121 &
      = a * h_d_2 + b * h_u_1 * h_d_2 * h_d_1
    l_udd_131 &
      = a * h_d_3 + b * h_u_1 * h_d_3 * h_d_1
    l_udd_221 &
      = a * h_d_1 + b * h_u_2 * h_d_2 * h_d_1
    l_udd_231 &
      =             b * h_u_2 * h_d_3 * h_d_1
    l_udd_331 &
      = a * h_d_1 + b * h_u_3 * h_d_3 * h_d_1
    l_udd_223 &
      = a * h_d_3 + b * h_u_2 * h_d_2 * h_d_3
    l_udd_332 &
      = a * h_d_2 + b * h_u_3 * h_d_3 * h_d_2

  END SUBROUTINE ComputeHeatFluxTensorComponents_udd


  FUNCTION NumericalFlux_LLF( u_L, u_R, Flux_L, Flux_R, alpha )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP)             :: NumericalFlux_LLF
    REAL(DP), INTENT(in) :: u_L, u_R, flux_L, flux_R, alpha

    NumericalFlux_LLF &
      = Half * ( flux_L + flux_R - alpha * ( u_R - u_L ) )

    RETURN
  END FUNCTION NumericalFlux_LLF


  SUBROUTINE ComputeWeakDerivatives_X1 &
    ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, dV_u_dX1_Out, dV_d_dX1_Out, &
      dGm_dd_dX1_Out )

    INTEGER,  INTENT(in)  :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)  :: &
      GX (1:nDOFX, &
          iX_B1(1):iX_E1(1), &
          iX_B1(2):iX_E1(2), &
          iX_B1(3):iX_E1(3), &
          1:nGF)
    REAL(DP), INTENT(in)  :: &
      U_F(1:nDOFX, &
          iX_B1(1):iX_E1(1), &
          iX_B1(2):iX_E1(2), &
          iX_B1(3):iX_E1(3), &
          1:nCF)
    REAL(DP), INTENT(out) :: &
      dV_u_dX1_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3)), &
      dV_d_dX1_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3)), &
      dGm_dd_dX1_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3))

    INTEGER  :: iNodeX
    INTEGER  :: iX1, iX2, iX3, i
    INTEGER  :: iCF, iCF_S
    INTEGER  :: iGF, iGF_h, iGF_Gm_dd
    INTEGER  :: nX(3), nX_X1(3), nK_X, nX1_X
    REAL(DP) :: uV_L(3), uV_R(3), uV_F(3), uV_K

    ! --- Geometry Fields ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: GX_K, GX_F, h_d_F, h_d_K, dh_d_dX1

    ! --- Conserved Fluid Fields ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: U_F_K, U_F_L, U_F_R

    ! --- Velocities ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: V_u_X1, V_d_X1, V_u_K, V_d_K, dV_u_dX1, dV_d_dX1
    INTEGER  :: iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E
    REAL(DP) :: dX1_Loc
    LOGICAL  :: IsBatchX3

    IsBatchX3 = BatchX3_Active
    iX1_B = iX_B0(1); iX1_E = iX_E0(1)
    iX2_B = iX_B0(2); iX2_E = iX_E0(2)
    iX3_B = iX_B0(3); iX3_E = iX_E0(3)

    IF(iX1_E .EQ. iX1_B)THEN

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC FIRSTPRIVATE( iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E ) &
    !$ACC PRESENT( dV_u_dX1_Out, dV_d_dX1_Out, dGm_dd_dX1_Out )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
      DO iX3 = iX3_B, iX3_E
      DO iX2 = iX2_B, iX2_E
      DO iX1 = iX1_B, iX1_E
      DO i = 1, 3
      DO iNodeX = 1, nDOFX

          dV_u_dX1_Out  (iNodeX,i,iX1,iX2,iX3) = Zero
          dV_d_dX1_Out  (iNodeX,i,iX1,iX2,iX3) = Zero
          dGm_dd_dX1_Out(iNodeX,i,iX1,iX2,iX3) = Zero

      END DO
      END DO
      END DO
      END DO
      END DO

      RETURN
    END IF

    ALLOCATE( GX_K    (nDOFX   ,nGF,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)-1:iX_E0(1)+1) )
    ALLOCATE( GX_F    (nDOFX_X1,nGF,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)+1) )
    ALLOCATE( h_d_F   (nDOFX_X1,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)+1) )
    ALLOCATE( h_d_K   (nDOFX   ,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)  ) )
    ALLOCATE( dh_d_dX1(nDOFX   ,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)  ) )
    ALLOCATE( U_F_K   (nDOFX   ,nCF,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)-1:iX_E0(1)+1) )
    ALLOCATE( U_F_L   (nDOFX_X1,nCF,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)+1) )
    ALLOCATE( U_F_R   (nDOFX_X1,nCF,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)+1) )
    ALLOCATE( V_u_X1  (nDOFX_X1,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)+1) )
    ALLOCATE( V_d_X1  (nDOFX_X1,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)+1) )
    ALLOCATE( V_u_K   (nDOFX   ,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)  ) )
    ALLOCATE( V_d_K   (nDOFX   ,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)  ) )
    ALLOCATE( dV_u_dX1(nDOFX   ,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)  ) )
    ALLOCATE( dV_d_dX1(nDOFX   ,3  ,iX_B0(2):iX_E0(2),iX_B0(3):iX_E0(3),iX_B0(1)  :iX_E0(1)  ) )

    nX    = iX_E0 - iX_B0 + 1 ! --- Number of Elements per Spatial Dimension
    nX_X1 = nX + [ 1, 0, 0 ]  ! --- Number of X1 Faces per Spatial Dimension
    nK_X  = PRODUCT( nX )     ! --- Number of Elements in Position Space
    nX1_X = PRODUCT( nX_X1 )  ! --- Number of X1 Faces in Position Space

    ASSOCIATE( dX1 => MeshX(1) % Width )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: dX1, iX_B0, iX_E0 ) &
    !$OMP MAP( alloc: GX_K, GX_F, h_d_F, h_d_K, dh_d_dX1, &
    !$OMP             U_F_K, U_F_L, U_F_R, V_u_X1, V_d_X1, V_u_k, V_d_k, &
    !$OMP             dV_u_dX1, dV_d_dX1 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( dX1, iX_B0, iX_E0 ) &
    !$ACC CREATE( GX_K, GX_F, h_d_F, h_d_K, dh_d_dX1, &
    !$ACC         U_F_K, U_F_L, U_F_R, V_u_X1, V_d_X1, V_u_k, V_d_k, &
    !$ACC         dV_u_dX1, dV_d_dX1 )
#endif

    ! --- Permute Geometry Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( GX_K, GX, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iX1 = iX_B0(1)-1, iX_E0(1)+1
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)

      DO iGF = 1, nGF
      DO iNodeX = 1, nDOFX

        GX_K(iNodeX,iGF,iX2,iX3,iX1) = GX(iNodeX,iX1,iX2,iX3,iGF)

      END DO
      END DO

    END DO
    END DO
    END DO

    !---------------------
    ! --- Surface Term ---
    !---------------------

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Geometry Fields on Shared Face ---

    ! --- Face States (Average of Left and Right States) ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X1, nX1_X*nGF, nDOFX, One,  LX_X1_Up, nDOFX_X1, &
             GX_K(1,1,iX_B0(2),iX_B0(3),iX_B0(1)-1), nDOFX, Zero, &
             GX_F(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX_X1 )

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X1, nX1_X*nGF, nDOFX, Half, LX_X1_Dn, nDOFX_X1, &
             GX_K(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX, Half, &
             GX_F(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX_X1 )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Compute Metric Components from Scale Factors ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRESENT( GX_F, h_d_F, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iX1  = iX_B0(1), iX_E0(1)+1
    DO iX3  = iX_B0(3), iX_E0(3)
    DO iX2  = iX_B0(2), iX_E0(2)

      DO iNodeX = 1, nDOFX_X1

        GX_F(iNodeX,iGF_Gm_dd_11,iX2,iX3,iX1) &
          = MAX( GX_F(iNodeX,iGF_h_1,iX2,iX3,iX1)**2, SqrtTiny )
        GX_F(iNodeX,iGF_Gm_dd_22,iX2,iX3,iX1) &
          = MAX( GX_F(iNodeX,iGF_h_2,iX2,iX3,iX1)**2, SqrtTiny )
        GX_F(iNodeX,iGF_Gm_dd_33,iX2,iX3,iX1) &
          = MAX( GX_F(iNodeX,iGF_h_3,iX2,iX3,iX1)**2, SqrtTiny )
        GX_F(iNodeX,iGF_SqrtGm,iX2,iX3,iX1) &
          = SQRT(   GX_F(iNodeX,iGF_Gm_dd_11,iX2,iX3,iX1) &
                  * GX_F(iNodeX,iGF_Gm_dd_22,iX2,iX3,iX1) &
                  * GX_F(iNodeX,iGF_Gm_dd_33,iX2,iX3,iX1) )

        h_d_F(iNodeX,1,iX2,iX3,iX1) &
          = GX_F(iNodeX,iGF_h_1,iX2,iX3,iX1) * WeightsX_X1(iNodeX)
        h_d_F(iNodeX,2,iX2,iX3,iX1) &
          = GX_F(iNodeX,iGF_h_2,iX2,iX3,iX1) * WeightsX_X1(iNodeX)
        h_d_F(iNodeX,3,iX2,iX3,iX1) &
          = GX_F(iNodeX,iGF_h_3,iX2,iX3,iX1) * WeightsX_X1(iNodeX)

      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X1, - One, LX_X1_Dn, nDOFX_X1, &
             h_d_F(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX_X1, Zero, &
             dh_d_dX1, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X1, + One, LX_X1_Up, nDOFX_X1, &
             h_d_F(1,1,iX_B0(2),iX_B0(3),iX_B0(1)+1), nDOFX_X1, One,  &
             dh_d_dX1, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Permute Fluid Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( U_F_K, U_F, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iX1 = iX_B0(1)-1, iX_E0(1)+1
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)

      DO iCF = 1, nCF
      DO iNodeX = 1, nDOFX

        U_F_K(iNodeX,iCF,iX2,iX3,iX1) = U_F(iNodeX,iX1,iX2,iX3,iCF)

      END DO
      END DO

    END DO
    END DO
    END DO

    ! --- Interpolate Fluid Fields ---

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

      ! --- Interpolate Left State ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X1, nX1_X*nCF, nDOFX, One, LX_X1_Up, nDOFX_X1, &
             U_F_K(1,1,iX_B0(2),iX_B0(3),iX_B0(1)-1), nDOFX, Zero, &
             U_F_L(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX_X1 )

    ! --- Interpolate Right State ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X1, nX1_X*nCF, nDOFX, One, LX_X1_Dn, nDOFX_X1, &
             U_F_K(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX, Zero, &
             U_F_R(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX_X1 )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd ) &
    !$ACC PRESENT( iX_B0, iX_E0, U_F_L, U_F_R, GX_F, &
    !$ACC          V_u_X1, V_d_X1, WeightsX_X1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) &
    !$OMP PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd )
#endif
    DO iX1 = iX_B0(1), iX_E0(1)+1
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)

      DO iNodeX = 1, nDOFX_X1

        DO i = 1, 3

          iCF_S     = iCF_S1       + i - 1
          iGF_Gm_dd = iGF_Gm_dd_11 + i - 1

          ! --- Left States ---

          uV_L(i) = U_F_L(iNodeX,iCF_S,iX2,iX3,iX1) &
                    / ( GX_F (iNodeX,iGF_Gm_dd,iX2,iX3,iX1) &
                      * U_F_L(iNodeX,iCF_D ,iX2,iX3,iX1) )

          ! --- Right States ---

          uV_R(i) = U_F_R(iNodeX,iCF_S,iX2,iX3,iX1) &
                    / ( GX_F (iNodeX,iGF_Gm_dd,iX2,iX3,iX1) &
                      * U_F_R(iNodeX,iCF_D ,iX2,iX3,iX1) )

        END DO

        CALL FaceVelocity_X1 &
               ( uV_L(1), uV_L(2), uV_L(3), &
                 uV_R(1), uV_R(2), uV_R(3), &
                 uV_F(1), uV_F(2), uV_F(3) )

        DO i = 1, 3

          iGF_Gm_dd = iGF_Gm_dd_11 + i - 1

          V_u_X1(iNodeX,i,iX2,iX3,iX1) &
            = uV_F(i) * WeightsX_X1(iNodeX)

          V_d_X1(iNodeX,i,iX2,iX3,iX1) &
            = uV_F(i) * WeightsX_X1(iNodeX) * GX_F(iNodeX,iGF_Gm_dd,iX2,iX3,iX1)

        END DO

      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Surface Contributions ---

    ! --- Contribution from Left Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X1, - One, LX_X1_Dn, nDOFX_X1, &
             V_u_X1(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX_X1, Zero, &
             dV_u_dX1, nDOFX )

    ! --- Contribution from Right Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X1, + One, LX_X1_Up, nDOFX_X1, &
             V_u_X1(1,1,iX_B0(2),iX_B0(3),iX_B0(1)+1), nDOFX_X1, One,  &
             dV_u_dX1, nDOFX )

    ! --- Contribution from Left Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X1, - One, LX_X1_Dn, nDOFX_X1, &
             V_d_X1(1,1,iX_B0(2),iX_B0(3),iX_B0(1)  ), nDOFX_X1, Zero, &
             dV_d_dX1, nDOFX )

    ! --- Contribution from Right Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X1, + One, LX_X1_Up, nDOFX_X1, &
             V_d_X1(1,1,iX_B0(2),iX_B0(3),iX_B0(1)+1), nDOFX_X1, One,  &
             dV_d_dX1, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! -------------------
    ! --- Volume Term ---
    ! -------------------

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h ) &
    !$ACC PRESENT( iX_B0, iX_E0, U_F_K, GX_K, h_d_K, &
    !$ACC          V_u_K, V_d_K, WeightsX_q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h )
#endif
    DO iX1 = iX_B0(1), iX_E0(1)
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)

      DO i = 1, 3
      DO iNodeX = 1, nDOFX

        iCF       = iCF_S1       + i - 1
        iGF_Gm_dd = iGF_Gm_dd_11 + i - 1
        iGF_h     = iGF_h_1      + i - 1

        h_d_K(iNodeX,i,iX2,iX3,iX1) &
          = WeightsX_q(iNodeX) * GX_K(iNodeX,iGF_h,iX2,iX3,iX1)

        uV_K &
          = U_F_K(iNodeX,iCF,iX2,iX3,iX1) &
            / ( GX_K (iNodeX,iGF_Gm_dd,iX2,iX3,iX1) &
              * U_F_K(iNodeX,iCF_D ,iX2,iX3,iX1) )

        V_u_K(iNodeX,i,iX2,iX3,iX1) &
          = uV_K * WeightsX_q(iNodeX)

        V_d_K(iNodeX,i,iX2,iX3,iX1) &
          = uV_K * WeightsX_q(iNodeX) * GX_K(iNodeX,iGF_Gm_dd,iX2,iX3,iX1)

      END DO
      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Volume Contributions ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX1_q, nDOFX, &
             h_d_K, nDOFX, One, dh_d_dX1, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX1_q, nDOFX, &
             V_u_K, nDOFX, One, dV_u_dX1, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX1_q, nDOFX, &
             V_d_K, nDOFX, One, dV_d_dX1, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( IsBatchX3 ) &
    !$OMP PRIVATE( dX1_Loc )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC FIRSTPRIVATE( IsBatchX3 ) &
    !$ACC PRIVATE( dX1_Loc ) &
    !$ACC PRESENT( iX_B0, iX_E0, dX1, BatchX3_dX1, &
    !$ACC          dh_d_dX1, dV_u_dX1, dV_d_dX1, WeightsX_q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( dX1_Loc )
#endif
    DO iX1 = iX_B0(1), iX_E0(1)
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)

      DO i      = 1, 3
      DO iNodeX = 1, nDOFX

        IF( IsBatchX3 )THEN
          dX1_Loc = BatchX3_dX1(iX3)
        ELSE
          dX1_Loc = dX1(iX1)
        END IF

        dh_d_dX1(iNodeX,i,iX2,iX3,iX1) &
          = dh_d_dX1(iNodeX,i,iX2,iX3,iX1) &
              / ( WeightsX_q(iNodeX) * dX1_Loc )

        dV_u_dX1(iNodeX,i,iX2,iX3,iX1) &
         = dV_u_dX1(iNodeX,i,iX2,iX3,iX1) &
             / ( WeightsX_q(iNodeX) * dX1_Loc )

        dV_d_dX1(iNodeX,i,iX2,iX3,iX1) &
         = dV_d_dX1(iNodeX,i,iX2,iX3,iX1) &
             / ( WeightsX_q(iNodeX) * dX1_Loc )

      END DO
      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP PRIVATE( iGF_h )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRIVATE( iGF_h ) &
    !$ACC PRESENT( iX_B0, iX_E0, GX_K, dGm_dd_dX1_Out, dh_d_dX1, &
    !$ACC          dV_u_dX1_Out, dV_u_dX1, dV_d_dX1_Out, dV_d_dX1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( iGF_h )
#endif
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO i = 1, 3
      DO iNodeX = 1, nDOFX

        iGF_h = iGF_h_1 + i - 1

        dGm_dd_dX1_Out(iNodeX,i,iX1,iX2,iX3) &
          = Two * GX_K(iNodeX,iGF_h,iX2,iX3,iX1) &
              * dh_d_dX1(iNodeX,i,iX2,iX3,iX1)

        dV_u_dX1_Out(iNodeX,i,iX1,iX2,iX3) &
          = dV_u_dX1(iNodeX,i,iX2,iX3,iX1)

        dV_d_dX1_Out(iNodeX,i,iX1,iX2,iX3) &
          = dV_d_dX1(iNodeX,i,iX2,iX3,iX1)

      END DO
      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: dX1, iX_B0, iX_E0, &
    !$OMP               GX_K, GX_F, h_d_F, h_d_K, dh_d_dX1, &
    !$OMP               U_F_K, U_F_L, U_F_R, V_u_X1, V_d_X1, V_u_k, V_d_k, &
    !$OMP               dV_u_dX1, dV_d_dX1 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( dX1, iX_B0, iX_E0, &
    !$ACC         GX_K, GX_F, h_d_F, h_d_K, dh_d_dX1, &
    !$ACC         U_F_K, U_F_L, U_F_R, V_u_X1, V_d_X1, V_u_k, V_d_k, &
    !$ACC         dV_u_dX1, dV_d_dX1 )
#endif

    END ASSOCIATE

  END SUBROUTINE ComputeWeakDerivatives_X1


  SUBROUTINE ComputeWeakDerivatives_X2 &
    ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, dV_u_dX2_Out, dV_d_dX2_Out, &
      dGm_dd_dX2_Out )

    INTEGER,  INTENT(in)  :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)  :: &
      GX (1:nDOFX, &
          iX_B1(1):iX_E1(1), &
          iX_B1(2):iX_E1(2), &
          iX_B1(3):iX_E1(3), &
          1:nGF)
    REAL(DP), INTENT(in)  :: &
      U_F(1:nDOFX, &
          iX_B1(1):iX_E1(1), &
          iX_B1(2):iX_E1(2), &
          iX_B1(3):iX_E1(3), &
          1:nCF)
    REAL(DP), INTENT(out) :: &
      dV_u_dX2_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3)), &
      dV_d_dX2_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3)), &
      dGm_dd_dX2_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3))

    INTEGER  :: iNodeX
    INTEGER  :: iX1, iX2, iX3, i
    INTEGER  :: iCF, iCF_S
    INTEGER  :: iGF, iGF_h, iGF_Gm_dd
    INTEGER  :: nX(3), nX_X2(3), nK_X, nX2_X
    REAL(DP) :: uV_L(3), uV_R(3), uV_F(3), uV_K

    ! --- Geometry Fields ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: GX_K, GX_F, h_d_F, h_d_K, dh_d_dX2

    ! --- Conserved Fluid Fields ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: U_F_K, U_F_L, U_F_R

    ! --- Velocities ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: V_u_X2, V_d_X2, V_u_K, V_d_K, dV_u_dX2, dV_d_dX2
    INTEGER  :: iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E
    REAL(DP) :: dX2_Loc
    LOGICAL  :: IsBatchX3

    IsBatchX3 = BatchX3_Active
    iX1_B = iX_B0(1); iX1_E = iX_E0(1)
    iX2_B = iX_B0(2); iX2_E = iX_E0(2)
    iX3_B = iX_B0(3); iX3_E = iX_E0(3)

    IF(iX2_E .EQ. iX2_B)THEN

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC FIRSTPRIVATE( iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E ) &
    !$ACC PRESENT( dV_u_dX2_Out, dV_d_dX2_Out, dGm_dd_dX2_Out )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
      DO iX3 = iX3_B, iX3_E
      DO iX2 = iX2_B, iX2_E
      DO iX1 = iX1_B, iX1_E
      DO i = 1, 3
      DO iNodeX = 1, nDOFX

          dV_u_dX2_Out  (iNodeX,i,iX1,iX2,iX3) = Zero
          dV_d_dX2_Out  (iNodeX,i,iX1,iX2,iX3) = Zero
          dGm_dd_dX2_Out(iNodeX,i,iX1,iX2,iX3) = Zero

      END DO
      END DO
      END DO
      END DO
      END DO

      RETURN
    END IF

    ALLOCATE( GX_K    (nDOFX   ,nGF,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)-1:iX_E0(2)+1) )
    ALLOCATE( GX_F    (nDOFX_X2,nGF,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)+1) )
    ALLOCATE( h_d_F   (nDOFX_X2,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)+1) )
    ALLOCATE( h_d_K   (nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)  ) )
    ALLOCATE( dh_d_dX2(nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)  ) )
    ALLOCATE( U_F_K   (nDOFX   ,nCF,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)-1:iX_E0(2)+1) )
    ALLOCATE( U_F_L   (nDOFX_X2,nCF,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)+1) )
    ALLOCATE( U_F_R   (nDOFX_X2,nCF,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)+1) )
    ALLOCATE( V_u_X2  (nDOFX_X2,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)+1) )
    ALLOCATE( V_d_X2  (nDOFX_X2,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)+1) )
    ALLOCATE( V_u_K   (nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)  ) )
    ALLOCATE( V_d_K   (nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)  ) )
    ALLOCATE( dV_u_dX2(nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)  ) )
    ALLOCATE( dV_d_dX2(nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(3):iX_E0(3),iX_B0(2)  :iX_E0(2)  ) )

    nX    = iX_E0 - iX_B0 + 1 ! --- Number of Elements per Spatial Dimension
    nX_X2 = nX + [ 0, 1, 0 ]  ! --- Number of X2 Faces per Spatial Dimension
    nK_X  = PRODUCT( nX )     ! --- Number of Elements in Position Space
    nX2_X = PRODUCT( nX_X2 )  ! --- Number of X2 Faces in Position Space

    ASSOCIATE( dX2 => MeshX(2) % Width )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: dX2, iX_B0, iX_E0 ) &
    !$OMP MAP( alloc: GX_K, GX_F, h_d_F, h_d_K, dh_d_dX2, &
    !$OMP             U_F_K, U_F_L, U_F_R, V_u_X2, V_d_X2, V_u_k, V_d_k, &
    !$OMP             dV_u_dX2, dV_d_dX2 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( dX2, iX_B0, iX_E0 ) &
    !$ACC CREATE( GX_K, GX_F, h_d_F, h_d_K, dh_d_dX2, &
    !$ACC         U_F_K, U_F_L, U_F_R, V_u_X2, V_d_X2, V_u_k, V_d_k, &
    !$ACC         dV_u_dX2, dV_d_dX2 )
#endif

    ! --- Permute Geometry Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( GX_K, GX, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iX2 = iX_B0(2)-1, iX_E0(2)+1
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO iGF = 1, nGF
      DO iNodeX = 1, nDOFX

        GX_K(iNodeX,iGF,iX1,iX3,iX2) = GX(iNodeX,iX1,iX2,iX3,iGF)

      END DO
      END DO

    END DO
    END DO
    END DO

    !---------------------
    ! --- Surface Term ---
    !---------------------

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Geometry Fields on Shared Face ---

    ! --- Face States (Average of Left and Right States) ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X2, nX2_X*nGF, nDOFX, One,  LX_X2_Up, nDOFX_X2, &
             GX_K(1,1,iX_B0(1),iX_B0(3),iX_B0(2)-1), nDOFX, Zero, &
             GX_F(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX_X2 )

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X2, nX2_X*nGF, nDOFX, Half, LX_X2_Dn, nDOFX_X2, &
             GX_K(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX, Half, &
             GX_F(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX_X2 )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Compute Metric Components from Scale Factors ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRESENT( GX_F, h_d_F, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iX2  = iX_B0(2), iX_E0(2)+1
    DO iX3  = iX_B0(3), iX_E0(3)
    DO iX1  = iX_B0(1), iX_E0(1)

      DO iNodeX = 1, nDOFX_X2

        GX_F(iNodeX,iGF_Gm_dd_11,iX1,iX3,iX2) &
          = MAX( GX_F(iNodeX,iGF_h_1,iX1,iX3,iX2)**2, SqrtTiny )
        GX_F(iNodeX,iGF_Gm_dd_22,iX1,iX3,iX2) &
          = MAX( GX_F(iNodeX,iGF_h_2,iX1,iX3,iX2)**2, SqrtTiny )
        GX_F(iNodeX,iGF_Gm_dd_33,iX1,iX3,iX2) &
          = MAX( GX_F(iNodeX,iGF_h_3,iX1,iX3,iX2)**2, SqrtTiny )
        GX_F(iNodeX,iGF_SqrtGm,iX1,iX3,iX2) &
          = SQRT(   GX_F(iNodeX,iGF_Gm_dd_11,iX1,iX3,iX2) &
                  * GX_F(iNodeX,iGF_Gm_dd_22,iX1,iX3,iX2) &
                  * GX_F(iNodeX,iGF_Gm_dd_33,iX1,iX3,iX2) )

        h_d_F(iNodeX,1,iX1,iX3,iX2) &
          = GX_F(iNodeX,iGF_h_1,iX1,iX3,iX2) * WeightsX_X2(iNodeX)
        h_d_F(iNodeX,2,iX1,iX3,iX2) &
          = GX_F(iNodeX,iGF_h_2,iX1,iX3,iX2) * WeightsX_X2(iNodeX)
        h_d_F(iNodeX,3,iX1,iX3,iX2) &
          = GX_F(iNodeX,iGF_h_3,iX1,iX3,iX2) * WeightsX_X2(iNodeX)

      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X2, - One, LX_X2_Dn, nDOFX_X2, &
             h_d_F(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX_X2, Zero, &
             dh_d_dX2, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X2, + One, LX_X2_Up, nDOFX_X2, &
             h_d_F(1,1,iX_B0(1),iX_B0(3),iX_B0(2)+1), nDOFX_X2, One,  &
             dh_d_dX2, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Permute Fluid Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( U_F_K, U_F, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iX2 = iX_B0(2)-1, iX_E0(2)+1
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO iCF = 1, nCF
      DO iNodeX = 1, nDOFX

        U_F_K(iNodeX,iCF,iX1,iX3,iX2) = U_F(iNodeX,iX1,iX2,iX3,iCF)

      END DO
      END DO

    END DO
    END DO
    END DO

    ! --- Interpolate Fluid Fields ---

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

      ! --- Interpolate Left State ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X2, nX2_X*nCF, nDOFX, One, LX_X2_Up, nDOFX_X2, &
             U_F_K(1,1,iX_B0(1),iX_B0(3),iX_B0(2)-1), nDOFX, Zero, &
             U_F_L(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX_X2 )

    ! --- Interpolate Right State ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X2, nX2_X*nCF, nDOFX, One, LX_X2_Dn, nDOFX_X2, &
             U_F_K(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX, Zero, &
             U_F_R(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX_X2 )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd ) &
    !$ACC PRESENT( iX_B0, iX_E0, U_F_L, U_F_R, GX_F, &
    !$ACC          V_u_X2, V_d_X2, WeightsX_X2 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) &
    !$OMP PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd )
#endif
    DO iX2 = iX_B0(2), iX_E0(2)+1
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO iNodeX = 1, nDOFX_X2

        DO i = 1, 3

          iCF_S     = iCF_S1       + i - 1
          iGF_Gm_dd = iGF_Gm_dd_11 + i - 1

          ! --- Left States ---

          uV_L(i) = U_F_L(iNodeX,iCF_S,iX1,iX3,iX2) &
                    / ( GX_F (iNodeX,iGF_Gm_dd,iX1,iX3,iX2) &
                      * U_F_L(iNodeX,iCF_D ,iX1,iX3,iX2) )

          ! --- Right States ---

          uV_R(i) = U_F_R(iNodeX,iCF_S,iX1,iX3,iX2) &
                    / ( GX_F (iNodeX,iGF_Gm_dd,iX1,iX3,iX2) &
                      * U_F_R(iNodeX,iCF_D ,iX1,iX3,iX2) )

        END DO

        CALL FaceVelocity_X2 &
               ( uV_L(1), uV_L(2), uV_L(3), &
                 uV_R(1), uV_R(2), uV_R(3), &
                 uV_F(1), uV_F(2), uV_F(3) )

        DO i = 1, 3

          iGF_Gm_dd = iGF_Gm_dd_11 + i - 1

          V_u_X2(iNodeX,i,iX1,iX3,iX2) &
            = uV_F(i) * WeightsX_X2(iNodeX)

          V_d_X2(iNodeX,i,iX1,iX3,iX2) &
            = uV_F(i) * WeightsX_X2(iNodeX) * GX_F(iNodeX,iGF_Gm_dd,iX1,iX3,iX2)

        END DO

      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Surface Contributions ---

    ! --- Contribution from Left Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X2, - One, LX_X2_Dn, nDOFX_X2, &
             V_u_X2(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX_X2, Zero, &
             dV_u_dX2, nDOFX )

    ! --- Contribution from Right Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X2, + One, LX_X2_Up, nDOFX_X2, &
             V_u_X2(1,1,iX_B0(1),iX_B0(3),iX_B0(2)+1), nDOFX_X2, One,  &
             dV_u_dX2, nDOFX )

    ! --- Contribution from Left Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X2, - One, LX_X2_Dn, nDOFX_X2, &
             V_d_X2(1,1,iX_B0(1),iX_B0(3),iX_B0(2)  ), nDOFX_X2, Zero, &
             dV_d_dX2, nDOFX )

    ! --- Contribution from Right Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X2, + One, LX_X2_Up, nDOFX_X2, &
             V_d_X2(1,1,iX_B0(1),iX_B0(3),iX_B0(2)+1), nDOFX_X2, One,  &
             dV_d_dX2, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! -------------------
    ! --- Volume Term ---
    ! -------------------

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h ) &
    !$ACC PRESENT( iX_B0, iX_E0, U_F_K, GX_K, h_d_K, &
    !$ACC          V_u_K, V_d_K, WeightsX_q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h )
#endif
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO i = 1, 3
      DO iNodeX = 1, nDOFX

        iCF       = iCF_S1       + i - 1
        iGF_Gm_dd = iGF_Gm_dd_11 + i - 1
        iGF_h     = iGF_h_1      + i - 1

        h_d_K(iNodeX,i,iX1,iX3,iX2) &
          = WeightsX_q(iNodeX) * GX_K(iNodeX,iGF_h,iX1,iX3,iX2)

        uV_K &
          = U_F_K(iNodeX,iCF,iX1,iX3,iX2) &
            / ( GX_K (iNodeX,iGF_Gm_dd,iX1,iX3,iX2) &
              * U_F_K(iNodeX,iCF_D ,iX1,iX3,iX2) )

        V_u_K(iNodeX,i,iX1,iX3,iX2) &
          = uV_K * WeightsX_q(iNodeX)

        V_d_K(iNodeX,i,iX1,iX3,iX2) &
          = uV_K * WeightsX_q(iNodeX) * GX_K(iNodeX,iGF_Gm_dd,iX1,iX3,iX2)

      END DO
      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Volume Contributions ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX2_q, nDOFX, &
             h_d_K, nDOFX, One, dh_d_dX2, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX2_q, nDOFX, &
             V_u_K, nDOFX, One, dV_u_dX2, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX2_q, nDOFX, &
             V_d_K, nDOFX, One, dV_d_dX2, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( IsBatchX3 ) &
    !$OMP PRIVATE( dX2_Loc )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC FIRSTPRIVATE( IsBatchX3 ) &
    !$ACC PRIVATE( dX2_Loc ) &
    !$ACC PRESENT( iX_B0, iX_E0, dX2, BatchX3_dX2, &
    !$ACC          dh_d_dX2, dV_u_dX2, dV_d_dX2, WeightsX_q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( dX2_Loc )
#endif
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO i      = 1, 3
      DO iNodeX = 1, nDOFX

        IF( IsBatchX3 )THEN
          dX2_Loc = BatchX3_dX2(iX3)
        ELSE
          dX2_Loc = dX2(iX2)
        END IF

        dh_d_dX2(iNodeX,i,iX1,iX3,iX2) &
          = dh_d_dX2(iNodeX,i,iX1,iX3,iX2) &
              / ( WeightsX_q(iNodeX) * dX2_Loc )

        dV_u_dX2(iNodeX,i,iX1,iX3,iX2) &
         = dV_u_dX2(iNodeX,i,iX1,iX3,iX2) &
             / ( WeightsX_q(iNodeX) * dX2_Loc )

        dV_d_dX2(iNodeX,i,iX1,iX3,iX2) &
         = dV_d_dX2(iNodeX,i,iX1,iX3,iX2) &
             / ( WeightsX_q(iNodeX) * dX2_Loc )

      END DO
      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP PRIVATE( iGF_h )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRIVATE( iGF_h ) &
    !$ACC PRESENT( iX_B0, iX_E0, GX_K, dGm_dd_dX2_Out, dh_d_dX2, &
    !$ACC          dV_u_dX2_Out, dV_u_dX2, dV_d_dX2_Out, dV_d_dX2 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( iGF_h )
#endif
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO i = 1, 3
      DO iNodeX = 1, nDOFX

        iGF_h = iGF_h_1 + i - 1

        dGm_dd_dX2_Out(iNodeX,i,iX1,iX2,iX3) &
          = Two * GX_K(iNodeX,iGF_h,iX1,iX3,iX2) &
              * dh_d_dX2(iNodeX,i,iX1,iX3,iX2)

        dV_u_dX2_Out(iNodeX,i,iX1,iX2,iX3) &
          = dV_u_dX2(iNodeX,i,iX1,iX3,iX2)

        dV_d_dX2_Out(iNodeX,i,iX1,iX2,iX3) &
          = dV_d_dX2(iNodeX,i,iX1,iX3,iX2)


      END DO
      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: dX2, iX_B0, iX_E0, &
    !$OMP               GX_K, GX_F, h_d_F, h_d_K, dh_d_dX2, &
    !$OMP               U_F_K, U_F_L, U_F_R, V_u_X2, V_d_X2, V_u_k, V_d_k, &
    !$OMP               dV_u_dX2, dV_d_dX2 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( dX2, iX_B0, iX_E0, &
    !$ACC         GX_K, GX_F, h_d_F, h_d_K, dh_d_dX2, &
    !$ACC         U_F_K, U_F_L, U_F_R, V_u_X2, V_d_X2, V_u_k, V_d_k, &
    !$ACC         dV_u_dX2, dV_d_dX2 )
#endif

    END ASSOCIATE

  END SUBROUTINE ComputeWeakDerivatives_X2


  SUBROUTINE ComputeWeakDerivatives_X3 &
    ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, dV_u_dX3_Out, dV_d_dX3_Out, &
      dGm_dd_dX3_Out )

    INTEGER,  INTENT(in)  :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)  :: &
      GX (1:nDOFX, &
          iX_B1(1):iX_E1(1), &
          iX_B1(2):iX_E1(2), &
          iX_B1(3):iX_E1(3), &
          1:nGF)
    REAL(DP), INTENT(in)  :: &
      U_F(1:nDOFX, &
          iX_B1(1):iX_E1(1), &
          iX_B1(2):iX_E1(2), &
          iX_B1(3):iX_E1(3), &
          1:nCF)
    REAL(DP), INTENT(out) :: &
      dV_u_dX3_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3)), &
      dV_d_dX3_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3)), &
      dGm_dd_dX3_Out &
        (1:nDOFX,1:3, &
         iX_B0(1):iX_E0(1), &
         iX_B0(2):iX_E0(2), &
         iX_B0(3):iX_E0(3))

    INTEGER  :: iNodeX
    INTEGER  :: iX2, iX3, iX1, i
    INTEGER  :: iCF, iCF_S
    INTEGER  :: iGF, iGF_h, iGF_Gm_dd
    INTEGER  :: nX(3), nX_X3(3), nK_X, nX3_X
    REAL(DP) :: uV_L(3), uV_R(3), uV_F(3), uV_K

    ! --- Geometry Fields ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: GX_K, GX_F, h_d_F, h_d_K, dh_d_dX3

    ! --- Conserved Fluid Fields ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: U_F_K, U_F_L, U_F_R

    ! --- Velocities ---

    REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:) :: V_u_X3, V_d_X3, V_u_K, V_d_K, dV_u_dX3, dV_d_dX3
    INTEGER :: iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E

    iX1_B = iX_B0(1); iX1_E = iX_E0(1)
    iX2_B = iX_B0(2); iX2_E = iX_E0(2)
    iX3_B = iX_B0(3); iX3_E = iX_E0(3)

    IF( iX3_E .EQ. iX3_B .OR. nDimsX .LT. 3 )THEN

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC FIRSTPRIVATE( iX1_B, iX1_E, iX2_B, iX2_E, iX3_B, iX3_E ) &
    !$ACC PRESENT( dV_u_dX3_Out, dV_d_dX3_Out, dGm_dd_dX3_Out )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
      DO iX3 = iX3_B, iX3_E
      DO iX2 = iX2_B, iX2_E
      DO iX1 = iX1_B, iX1_E
      DO i = 1, 3
      DO iNodeX = 1, nDOFX

          dV_u_dX3_Out  (iNodeX,i,iX1,iX2,iX3) = Zero
          dV_d_dX3_Out  (iNodeX,i,iX1,iX2,iX3) = Zero
          dGm_dd_dX3_Out(iNodeX,i,iX1,iX2,iX3) = Zero

      END DO
      END DO
      END DO
      END DO
      END DO

      RETURN
    END IF

    ALLOCATE( GX_K    (nDOFX   ,nGF,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)-1:iX_E0(3)+1) )
    ALLOCATE( GX_F    (nDOFX_X3,nGF,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)+1) )
    ALLOCATE( h_d_F   (nDOFX_X3,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)+1) )
    ALLOCATE( h_d_K   (nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)  ) )
    ALLOCATE( dh_d_dX3(nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)  ) )
    ALLOCATE( U_F_K   (nDOFX   ,nCF,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)-1:iX_E0(3)+1) )
    ALLOCATE( U_F_L   (nDOFX_X3,nCF,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)+1) )
    ALLOCATE( U_F_R   (nDOFX_X3,nCF,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)+1) )
    ALLOCATE( V_u_X3  (nDOFX_X3,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)+1) )
    ALLOCATE( V_d_X3  (nDOFX_X3,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)+1) )
    ALLOCATE( V_u_K   (nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)  ) )
    ALLOCATE( V_d_K   (nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)  ) )
    ALLOCATE( dV_u_dX3(nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)  ) )
    ALLOCATE( dV_d_dX3(nDOFX   ,3  ,iX_B0(1):iX_E0(1),iX_B0(2):iX_E0(2),iX_B0(3)  :iX_E0(3)  ) )

    nX    = iX_E0 - iX_B0 + 1 ! --- Number of Elements per Spatial Dimension
    nX_X3 = nX + [ 0, 0, 1 ]  ! --- Number of X3 Faces per Spatial Dimension
    nK_X  = PRODUCT( nX )     ! --- Number of Elements in Position Space
    nX3_X = PRODUCT( nX_X3 )  ! --- Number of X3 Faces in Position Space

    ASSOCIATE( dX3 => MeshX(3) % Width )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: dX3, iX_B0, iX_E0 ) &
    !$OMP MAP( alloc: GX_K, GX_F, h_d_F, h_d_K, dh_d_dX3, &
    !$OMP             U_F_K, U_F_L, U_F_R, V_u_X3, V_d_X3, V_u_k, V_d_k, &
    !$OMP             dV_u_dX3, dV_d_dX3 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( dX3, iX_B0, iX_E0 ) &
    !$ACC CREATE( GX_K, GX_F, h_d_F, h_d_K, dh_d_dX3, &
    !$ACC         U_F_K, U_F_L, U_F_R, V_u_X3, V_d_X3, V_u_k, V_d_k, &
    !$ACC         dV_u_dX3, dV_d_dX3 )
#endif

    ! --- Permute Geometry Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( GX_K, GX, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iX3 = iX_B0(3)-1, iX_E0(3)+1
    DO iX2 = iX_B0(2)  , iX_E0(2)
    DO iX1 = iX_B0(1)  , iX_E0(1)

      DO iGF    = 1, nGF
      DO iNodeX = 1, nDOFX

        GX_K(iNodeX,iGF,iX1,iX2,iX3) = GX(iNodeX,iX1,iX2,iX3,iGF)

      END DO
      END DO

    END DO
    END DO
    END DO

    !---------------------
    ! --- Surface Term ---
    !---------------------

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Geometry Fields on Shared Face ---

    ! --- Face States (Average of Left and Right States) ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X3, nX3_X*nGF, nDOFX, One,  LX_X3_Up, nDOFX_X3, &
             GX_K(1,1,iX_B0(1),iX_B0(2),iX_B0(3)-1), nDOFX, Zero, &
             GX_F(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX_X3 )

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X3, nX3_X*nGF, nDOFX, Half, LX_X3_Dn, nDOFX_X3, &
             GX_K(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX, Half, &
             GX_F(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX_X3 )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Compute Metric Components from Scale Factors ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRESENT( GX_F, h_d_F, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iX3  = iX_B0(3), iX_E0(3)+1
    DO iX2  = iX_B0(2), iX_E0(2)
    DO iX1  = iX_B0(1), iX_E0(1)

      DO iNodeX = 1, nDOFX_X3

        GX_F(iNodeX,iGF_Gm_dd_11,iX1,iX2,iX3) &
          = MAX( GX_F(iNodeX,iGF_h_1,iX1,iX2,iX3)**2, SqrtTiny )
        GX_F(iNodeX,iGF_Gm_dd_22,iX1,iX2,iX3) &
          = MAX( GX_F(iNodeX,iGF_h_2,iX1,iX2,iX3)**2, SqrtTiny )
        GX_F(iNodeX,iGF_Gm_dd_33,iX1,iX2,iX3) &
          = MAX( GX_F(iNodeX,iGF_h_3,iX1,iX2,iX3)**2, SqrtTiny )
        GX_F(iNodeX,iGF_SqrtGm,iX1,iX2,iX3) &
          = SQRT(   GX_F(iNodeX,iGF_Gm_dd_11,iX1,iX2,iX3) &
                  * GX_F(iNodeX,iGF_Gm_dd_22,iX1,iX2,iX3) &
                  * GX_F(iNodeX,iGF_Gm_dd_33,iX1,iX2,iX3) )

        h_d_F(iNodeX,1,iX1,iX2,iX3) &
          = GX_F(iNodeX,iGF_h_1,iX1,iX2,iX3) * WeightsX_X3(iNodeX)
        h_d_F(iNodeX,2,iX1,iX2,iX3) &
          = GX_F(iNodeX,iGF_h_2,iX1,iX2,iX3) * WeightsX_X3(iNodeX)
        h_d_F(iNodeX,3,iX1,iX2,iX3) &
          = GX_F(iNodeX,iGF_h_3,iX1,iX2,iX3) * WeightsX_X3(iNodeX)

      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X3, - One, LX_X3_Dn, nDOFX_X3, &
             h_d_F(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX_X3, Zero, &
             dh_d_dX3, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X3, + One, LX_X3_Up, nDOFX_X3, &
             h_d_F(1,1,iX_B0(1),iX_B0(2),iX_B0(3)+1), nDOFX_X3, One,  &
             dh_d_dX3, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Permute Fluid Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( U_F_K, U_F, iX_B0, iX_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iX3 = iX_B0(3)-1, iX_E0(3)+1
    DO iX2 = iX_B0(2)  , iX_E0(2)
    DO iX1 = iX_B0(1)  , iX_E0(1)

      DO iCF    = 1, nCF
      DO iNodeX = 1, nDOFX

        U_F_K(iNodeX,iCF,iX1,iX2,iX3) = U_F(iNodeX,iX1,iX2,iX3,iCF)

      END DO
      END DO

    END DO
    END DO
    END DO

    ! --- Interpolate Fluid Fields ---

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

      ! --- Interpolate Left State ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X3, nX3_X*nCF, nDOFX, One, LX_X3_Up, nDOFX_X3, &
             U_F_K(1,1,iX_B0(1),iX_B0(2),iX_B0(3)-1), nDOFX, Zero, &
             U_F_L(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX_X3 )

    ! --- Interpolate Right State ---

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX_X3, nX3_X*nCF, nDOFX, One, LX_X3_Dn, nDOFX_X3, &
             U_F_K(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX, Zero, &
             U_F_R(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX_X3 )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd ) &
    !$ACC PRESENT( iX_B0, iX_E0, U_F_L, U_F_R, GX_F, &
    !$ACC          V_u_X3, V_d_X3, WeightsX_X3 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) &
    !$OMP PRIVATE( uV_L, uV_R, uV_F, iCF_S, iGF_Gm_dd )
#endif
    DO iX3 = iX_B0(3), iX_E0(3)+1
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO iNodeX = 1, nDOFX_X3

        DO i = 1, 3

          iCF_S     = iCF_S1       + i - 1
          iGF_Gm_dd = iGF_Gm_dd_11 + i - 1

          ! --- Left States ---

          uV_L(i) = U_F_L(iNodeX,iCF_S,iX1,iX2,iX3) &
                    / ( GX_F (iNodeX,iGF_Gm_dd,iX1,iX2,iX3) &
                         * U_F_L(iNodeX,iCF_D ,iX1,iX2,iX3) )

          ! --- Right States ---

          uV_R(i) = U_F_R(iNodeX,iCF_S,iX1,iX2,iX3) &
                    / ( GX_F (iNodeX,iGF_Gm_dd,iX1,iX2,iX3) &
                         * U_F_R(iNodeX,iCF_D ,iX1,iX2,iX3) )

        END DO

        CALL FaceVelocity_X3 &
               ( uV_L(1), uV_L(2), uV_L(3), &
                 uV_R(1), uV_R(2), uV_R(3), &
                 uV_F(1), uV_F(2), uV_F(3) )

        DO i = 1, 3

          iGF_Gm_dd = iGF_Gm_dd_11 + i - 1

          V_u_X3(iNodeX,i,iX1,iX2,iX3) &
            = uV_F(i) * WeightsX_X3(iNodeX)

          V_d_X3(iNodeX,i,iX1,iX2,iX3) &
            = uV_F(i) * WeightsX_X3(iNodeX) &
                * GX_F(iNodeX,iGF_Gm_dd,iX1,iX2,iX3)

        END DO

      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Surface Contributions ---

    ! --- Contribution from Left Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X3, - One, LX_X3_Dn, nDOFX_X3, &
             V_u_X3(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX_X3, Zero, &
             dV_u_dX3, nDOFX )

    ! --- Contribution from Right Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X3, + One, LX_X3_Up, nDOFX_X3, &
             V_u_X3(1,1,iX_B0(1),iX_B0(2),iX_B0(3)+1), nDOFX_X3, One,  &
             dV_u_dX3, nDOFX )

    ! --- Contribution from Left Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X3, - One, LX_X3_Dn, nDOFX_X3, &
             V_d_X3(1,1,iX_B0(1),iX_B0(2),iX_B0(3)  ), nDOFX_X3, Zero, &
             dV_d_dX3, nDOFX )

    ! --- Contribution from Right Face ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX_X3, + One, LX_X3_Up, nDOFX_X3, &
             V_d_X3(1,1,iX_B0(1),iX_B0(2),iX_B0(3)+1), nDOFX_X3, One,  &
             dV_d_dX3, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! -------------------
    ! --- Volume Term ---
    ! -------------------

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h ) &
    !$ACC PRESENT( iX_B0, iX_E0, U_F_K, GX_K, h_d_K, &
    !$ACC          V_u_K, V_d_K, WeightsX_q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( uV_K, iCF, iCF_S, iGF_Gm_dd, iGF_h )
#endif
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO i = 1, 3
      DO iNodeX = 1, nDOFX

        iCF       = iCF_S1       + i - 1
        iGF_Gm_dd = iGF_Gm_dd_11 + i - 1
        iGF_h     = iGF_h_1      + i - 1

        h_d_K(iNodeX,i,iX1,iX2,iX3) &
          = WeightsX_q(iNodeX) * GX_K(iNodeX,iGF_h,iX1,iX2,iX3)

        uV_K &
          = U_F_K(iNodeX,iCF,iX1,iX2,iX3) &
            / ( GX_K (iNodeX,iGF_Gm_dd,iX1,iX2,iX3) &
                 * U_F_K(iNodeX,iCF_D ,iX1,iX2,iX3) )

        V_u_K(iNodeX,i,iX1,iX2,iX3) &
          = uV_K * WeightsX_q(iNodeX)

        V_d_K(iNodeX,i,iX1,iX2,iX3) &
          = uV_K * WeightsX_q(iNodeX) * GX_K(iNodeX,iGF_Gm_dd,iX1,iX2,iX3)

      END DO
      END DO

    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Volume Contributions ---

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX3_q, nDOFX, &
             h_d_K, nDOFX, One, dh_d_dX3, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX3_q, nDOFX, &
             V_u_K, nDOFX, One, dV_u_dX3, nDOFX )

    CALL MatrixMatrixMultiply &
           ( 'T', 'N', nDOFX, 3*nK_X, nDOFX, - One, dLXdX3_q, nDOFX, &
             V_d_K, nDOFX, One, dV_d_dX3, nDOFX )

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( iX_B0, iX_E0, dX3, &
    !$ACC          dh_d_dX3, dV_u_dX3, dV_d_dX3, WeightsX_q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO i      = 1, 3
      DO iNodeX = 1, nDOFX

        dh_d_dX3(iNodeX,i,iX1,iX2,iX3) &
          = dh_d_dX3(iNodeX,i,iX1,iX2,iX3) &
              / ( WeightsX_q(iNodeX) * dX3(iX3) )

        dV_u_dX3(iNodeX,i,iX1,iX2,iX3) &
         = dV_u_dX3(iNodeX,i,iX1,iX2,iX3) &
             / ( WeightsX_q(iNodeX) * dX3(iX3) )

        dV_d_dX3(iNodeX,i,iX1,iX2,iX3) &
         = dV_d_dX3(iNodeX,i,iX1,iX2,iX3) &
             / ( WeightsX_q(iNodeX) * dX3(iX3) )

      END DO
      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP PRIVATE( iGF_h )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRIVATE( iGF_h ) &
    !$ACC PRESENT( iX_B0, iX_E0, GX_K, dGm_dd_dX3_Out, dh_d_dX3, &
    !$ACC          dV_u_dX3_Out, dV_u_dX3, dV_d_dX3_Out, dV_d_dX3 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( iGF_h )
#endif
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = iX_B0(1), iX_E0(1)

      DO i      = 1, 3
      DO iNodeX = 1, nDOFX

        iGF_h = iGF_h_1 + i - 1

        dGm_dd_dX3_Out(iNodeX,i,iX1,iX2,iX3) &
          = Two * GX_K(iNodeX,iGF_h,iX1,iX2,iX3) &
              * dh_d_dX3(iNodeX,i,iX1,iX2,iX3)

        dV_u_dX3_Out(iNodeX,i,iX1,iX2,iX3) &
          = dV_u_dX3(iNodeX,i,iX1,iX2,iX3)

        dV_d_dX3_Out(iNodeX,i,iX1,iX2,iX3) &
          = dV_d_dX3(iNodeX,i,iX1,iX2,iX3)

      END DO
      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: dX3, iX_B0, iX_E0, &
    !$OMP               GX_K, GX_F, h_d_F, h_d_K, dh_d_dX3, &
    !$OMP               U_F_K, U_F_L, U_F_R, V_u_X3, V_d_X3, V_u_k, V_d_k, &
    !$OMP               dV_u_dX3, dV_d_dX3 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( dX3, iX_B0, iX_E0, &
    !$ACC         GX_K, GX_F, h_d_F, h_d_K, dh_d_dX3, &
    !$ACC         U_F_K, U_F_L, U_F_R, V_u_X3, V_d_X3, V_u_k, V_d_k, &
    !$ACC         dV_u_dX3, dV_d_dX3 )
#endif

    END ASSOCIATE

  END SUBROUTINE ComputeWeakDerivatives_X3


  SUBROUTINE FaceVelocity_X1 &
    ( V1_L, V2_L, V3_L, V1_R, V2_R, V3_R, V1_F, V2_F, V3_F )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: V1_L, V2_L, V3_L
    REAL(DP), INTENT(in)  :: V1_R, V2_R, V3_R
    REAL(DP), INTENT(out) :: V1_F, V2_F, V3_F

    ! --- Average Left and Right States ---

    V1_F = Half * ( V1_L + V1_R )
    V2_F = Half * ( V2_L + V2_R )
    V3_F = Half * ( V3_L + V3_R )

    RETURN
  END SUBROUTINE FaceVelocity_X1


  SUBROUTINE FaceVelocity_X2 &
    ( V1_L, V2_L, V3_L, V1_R, V2_R, V3_R, V1_F, V2_F, V3_F )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: V1_L, V2_L, V3_L
    REAL(DP), INTENT(in)  :: V1_R, V2_R, V3_R
    REAL(DP), INTENT(out) :: V1_F, V2_F, V3_F

    ! --- Average Left and Right States ---

    V1_F = Half * ( V1_L + V1_R )
    V2_F = Half * ( V2_L + V2_R )
    V3_F = Half * ( V3_L + V3_R )

    RETURN
  END SUBROUTINE FaceVelocity_X2


  SUBROUTINE FaceVelocity_X3 &
    ( V1_L, V2_L, V3_L, V1_R, V2_R, V3_R, V1_F, V2_F, V3_F )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: V1_L, V2_L, V3_L
    REAL(DP), INTENT(in)  :: V1_R, V2_R, V3_R
    REAL(DP), INTENT(out) :: V1_F, V2_F, V3_F

    ! --- Average Left and Right States ---

    V1_F = Half * ( V1_L + V1_R )
    V2_F = Half * ( V2_L + V2_R )
    V3_F = Half * ( V3_L + V3_R )

    RETURN
  END SUBROUTINE FaceVelocity_X3

  SUBROUTINE EulerianEnergyMoments &
    ( D, I_u_1, I_u_2, I_u_3, FF, &
      V_u_1, V_u_2, V_u_3, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, &
      E, P_d_1, P_d_2, P_d_3, &
      S_uu_11, S_uu_12, S_uu_13, &
      S_uu_22, S_uu_23, S_uu_33 )

#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, I_u_1, I_u_2, I_u_3, FF
    REAL(DP), INTENT(in)  ::    V_u_1, V_u_2, V_u_3
    REAL(DP), INTENT(in)  :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: E, P_d_1, P_d_2, P_d_3
    REAL(DP), INTENT(out) :: S_uu_11, S_uu_12, S_uu_13, S_uu_22, S_uu_23, S_uu_33

    REAL(DP) :: EF, a, b, INorm
    REAL(DP) :: h_u_1, h_u_2, h_u_3
    REAL(DP) :: h_d_1, h_d_2, h_d_3
    REAL(DP) :: K_dd_11, K_dd_12, K_dd_13, K_dd_22, K_dd_23, K_dd_33
    REAL(DP) :: K_uu_11, K_uu_12, K_uu_13, K_uu_22, K_uu_23, K_uu_33

    INorm = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_u_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_u_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_u_3 )

    IF ( .NOT. ( FF > SqrtTiny ) .OR. .NOT. ( INorm > Zero ) ) THEN
      EF = Third
      a = Third
      b = Zero

      h_u_1 = Zero
      h_u_2 = Zero
      h_u_3 = Zero

      h_d_1 = Zero
      h_d_2 = Zero
      h_d_3 = Zero
    ELSE
      EF = EddingtonFactor( D, FF )
      a = Half * ( One - EF )
      b = Half * ( Three * EF - One )

      h_u_1 = SafeDivDP( I_u_1, INorm )
      h_u_2 = SafeDivDP( I_u_2, INorm )
      h_u_3 = SafeDivDP( I_u_3, INorm )

      h_d_1 = Gm_dd_11 * h_u_1
      h_d_2 = Gm_dd_22 * h_u_2
      h_d_3 = Gm_dd_33 * h_u_3
    END IF

    K_dd_11 = ( a * Gm_dd_11 + b * h_d_1 * h_d_1 ) * D
    K_dd_12 = (                b * h_d_1 * h_d_2 ) * D
    K_dd_13 = (                b * h_d_1 * h_d_3 ) * D
    K_dd_22 = ( a * Gm_dd_22 + b * h_d_2 * h_d_2 ) * D
    K_dd_23 = (                b * h_d_2 * h_d_3 ) * D
    K_dd_33 = ( a * Gm_dd_33 + b * h_d_3 * h_d_3 ) * D

    K_uu_11 = ( a / Gm_dd_11 + b * h_u_1 * h_u_1 ) * D
    K_uu_12 = (                b * h_u_1 * h_u_2 ) * D
    K_uu_13 = (                b * h_u_1 * h_u_3 ) * D
    K_uu_22 = ( a / Gm_dd_22 + b * h_u_2 * h_u_2 ) * D
    K_uu_23 = (                b * h_u_2 * h_u_3 ) * D
    K_uu_33 = ( a / Gm_dd_33 + b * h_u_3 * h_u_3 ) * D


    ! These will need an extra factor of the energy
    
    E = D + Two * ( Gm_dd_11 * V_u_1 * I_u_1 + &
                    Gm_dd_22 * V_u_2 * I_u_2 + &
                    Gm_dd_33 * V_u_3 * I_u_3 ) ! + O(v^2)

    P_d_1 = Gm_dd_11 * ( I_u_1 + V_u_1 * D) &
            + (V_u_1 * K_dd_11 + V_u_2 * K_dd_12 + V_u_3 * K_dd_13)
    P_d_2 = Gm_dd_22 * ( I_u_2 + V_u_2 * D) &
            + (V_u_1 * K_dd_12 + V_u_2 * K_dd_22 + V_u_3 * K_dd_23)
    P_d_3 = Gm_dd_33 * ( I_u_3 + V_u_3 * D) &
            + (V_u_1 * K_dd_13 + V_u_2 * K_dd_23 + V_u_3 * K_dd_33)

    S_uu_11 = K_uu_11 + Two * I_u_1 * V_u_1
    S_uu_12 = K_uu_12 + I_u_1 * V_u_2 + I_u_2 * V_u_1
    S_uu_13 = K_uu_13 + I_u_1 * V_u_3 + I_u_3 * V_u_1
    S_uu_22 = K_uu_22 + Two * I_u_2 * V_u_2
    S_uu_23 = K_uu_23 + I_u_2 * V_u_3 + I_u_3 * V_u_2
    S_uu_33 = K_uu_33 + Two * I_u_3 * V_u_3

    RETURN
  END SUBROUTINE EulerianEnergyMoments


END MODULE TwoMoment_UtilitiesModule
