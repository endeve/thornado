MODULE TwoMoment_ClosureModule

  USE KindModule, ONLY: &
    DP, SqrtTiny, &
    Zero, Half, One, Two, Three, Four, Five, &
    Fifth, Third

  USE ArrayUtilitiesModule, ONLY: IsFiniteDP

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ComputeFluxNorm_Scalar,ProjectRadiationCone_Scalar
  PUBLIC :: InitializeClosure_TwoMoment
  PUBLIC :: FluxFactor
  PUBLIC :: FluxFactor_Relativistic
  PUBLIC :: EddingtonFactor
  PUBLIC :: HeatFluxFactor
  PUBLIC :: ComputeEddingtonFactorDerivatives

  INTERFACE FluxFactor
    MODULE PROCEDURE FluxFactor_Scalar
    MODULE PROCEDURE FluxFactor_Vector
  END INTERFACE FluxFactor

  INTERFACE FluxFactor_Relativistic
    MODULE PROCEDURE FluxFactor_Relativistic_Scalar
    MODULE PROCEDURE FluxFactor_Relativistic_Vector
  END INTERFACE FluxFactor_Relativistic

  INTERFACE EddingtonFactor
    MODULE PROCEDURE EddingtonFactor_Scalar
    MODULE PROCEDURE EddingtonFactor_Vector
  END INTERFACE EddingtonFactor

  INTERFACE HeatFluxFactor
    MODULE PROCEDURE HeatFluxFactor_Scalar
    MODULE PROCEDURE HeatFluxFactor_Vector
  END INTERFACE HeatFluxFactor

  INTERFACE ClosurePolynomial_ME_CB
    MODULE PROCEDURE ClosurePolynomial_ME_CB_Scalar
    MODULE PROCEDURE ClosurePolynomial_ME_CB_Vector
  END INTERFACE ClosurePolynomial_ME_CB

  INTERFACE ClosurePolynomial_ME_BL
    MODULE PROCEDURE ClosurePolynomial_ME_BL_Scalar
    MODULE PROCEDURE ClosurePolynomial_ME_BL_Vector
  END INTERFACE ClosurePolynomial_ME_BL

  INTERFACE ClosurePolynomial_KE_BL
    MODULE PROCEDURE ClosurePolynomial_KE_BL_Scalar
    MODULE PROCEDURE ClosurePolynomial_KE_BL_Vector
  END INTERFACE ClosurePolynomial_KE_BL

  INTERFACE ClosurePolynomialDerivative_ME_CB
    MODULE PROCEDURE ClosurePolynomialDerivative_ME_CB_Scalar
    MODULE PROCEDURE ClosurePolynomialDerivative_ME_CB_Vector
  END INTERFACE ClosurePolynomialDerivative_ME_CB

  INTERFACE ClosurePolynomialDerivative_ME_BL
    MODULE PROCEDURE ClosurePolynomialDerivative_ME_BL_Scalar
    MODULE PROCEDURE ClosurePolynomialDerivative_ME_BL_Vector
  END INTERFACE ClosurePolynomialDerivative_ME_BL

  INTERFACE ClosurePolynomialDerivative_KE_BL
    MODULE PROCEDURE ClosurePolynomialDerivative_KE_BL_Scalar
    MODULE PROCEDURE ClosurePolynomialDerivative_KE_BL_Vector
  END INTERFACE ClosurePolynomialDerivative_KE_BL

  PUBLIC :: ComputeMinerboTensor_Scalar, ComputeMinerboPressure_Scalar
  PUBLIC :: ComputeMinerboPressureAndRatio_Scalar, ComputeMinerboPressureIncrement_Scalar
  PUBLIC :: SafeDivDP, ComputeVectorNorm3_Scalar, ProjectRadiationCone_Pure
  PUBLIC :: ComputeMinerboPressureDotBeta_Scalar, ComputeMinerboPressureIncDotBeta_Scalar

CONTAINS

  PURE REAL(DP) FUNCTION SafeDivDP( Num, Den ) RESULT( Quotient )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Subnormal-safe binary64 quotient Num / Den (exact power-of-two 2**64
    ! rescaling when |Den| < TINY(1) prevents rcp(subnormal) = Inf under
    ! approximate reciprocal-multiply compiler modes such as CCE -h fp2=approx).
    REAL(DP), INTENT(in) :: Num, Den
    REAL(DP), PARAMETER  :: SubnormalScale = 18446744073709551616.0_DP

    IF ( ABS( Den ) < TINY( One ) ) THEN
      Quotient = ( Num * SubnormalScale ) / ( Den * SubnormalScale )
    ELSE
      Quotient = Num / Den
    END IF
  END FUNCTION SafeDivDP


  PURE REAL(DP) FUNCTION ComputeVectorNorm3_Scalar( X1, X2, X3 ) RESULT( Norm )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Overflow/underflow-safe Euclidean 3-norm of scalar components (X1, X2, X3).
    ! Propagates non-finite inputs explicitly, evaluates single-axis vectors
    ! without division or SQRT so 1D light-cone checks are exact under
    ! approximate div/sqrt flags (e.g. Cray CCE -h fp2=approx), uses
    ! subnormal-safe scaling in 2D/3D, and enforces Norm >= MAX(|X1|,|X2|,|X3|).
    REAL(DP), INTENT(in) :: X1, X2, X3
    REAL(DP) :: A1, A2, A3, MagnitudeScale, R1, R2, R3

    A1 = ABS( X1 )
    A2 = ABS( X2 )
    A3 = ABS( X3 )
    IF ( .NOT. ( IsFiniteDP( X1 ) .AND. IsFiniteDP( X2 ) .AND. IsFiniteDP( X3 ) ) ) THEN
      Norm = A1 + A2 + A3
      RETURN
    END IF
    MagnitudeScale = MAX( A1, A2, A3 )
    Norm = Zero
    IF ( MagnitudeScale > Zero ) THEN
      IF ( ( A2 == Zero .AND. A3 == Zero ) &
           .OR. ( A1 == Zero .AND. A3 == Zero ) &
           .OR. ( A1 == Zero .AND. A2 == Zero ) ) THEN
        Norm = MagnitudeScale
      ELSE
        R1   = SafeDivDP( A1, MagnitudeScale )
        R2   = SafeDivDP( A2, MagnitudeScale )
        R3   = SafeDivDP( A3, MagnitudeScale )
        Norm = MAX( MagnitudeScale, MagnitudeScale * SQRT( R1 * R1 + R2 * R2 + R3 * R3 ) )
      END IF
    END IF
  END FUNCTION ComputeVectorNorm3_Scalar


  PURE SUBROUTINE ProjectRadiationCone_Pure( D, I1, I2, I3, Cap, PD, PI1, PI2, PI3 )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Pure-scalar Euclidean projection onto 0 <= D <= Cap, |I| <= D (zero local stack arrays).
    ! Avoids 1/R overflow on subnormal R and guarantees |PI| <= PD even under
    ! approximate division/sqrt compiler modes.
    REAL(DP), INTENT(in)  :: D, I1, I2, I3, Cap
    REAL(DP), INTENT(out) :: PD, PI1, PI2, PI3

    REAL(DP) :: R, T, ProjNorm, ConeScale
    INTEGER  :: iAdjust

    R = ComputeVectorNorm3_Scalar( I1, I2, I3 )
    IF ( D >= Zero .AND. D <= Cap .AND. R <= D ) THEN
      PD  = D
      PI1 = I1
      PI2 = I2
      PI3 = I3
      RETURN
    END IF
    IF ( R <= Cap .AND. D >= Cap ) THEN
      PD  = Cap
      PI1 = I1
      PI2 = I2
      PI3 = I3
      RETURN
    END IF
    T   = MAX( Zero, MIN( Cap, Half * ( D + R ) ) )
    PD  = T
    PI1 = Zero
    PI2 = Zero
    PI3 = Zero
    IF ( T == Zero .OR. R == Zero ) RETURN
    IF ( I2 == Zero .AND. I3 == Zero ) THEN
      PI1 = SIGN( T, I1 )
    ELSE IF ( I1 == Zero .AND. I3 == Zero ) THEN
      PI2 = SIGN( T, I2 )
    ELSE IF ( I1 == Zero .AND. I2 == Zero ) THEN
      PI3 = SIGN( T, I3 )
    ELSE
      PI1 = T * SafeDivDP( I1, R )
      PI2 = T * SafeDivDP( I2, R )
      PI3 = T * SafeDivDP( I3, R )
      DO iAdjust = 1, 3
        IF ( ABS( PI1 ) > T ) PI1 = SIGN( T, PI1 )
        IF ( ABS( PI2 ) > T ) PI2 = SIGN( T, PI2 )
        IF ( ABS( PI3 ) > T ) PI3 = SIGN( T, PI3 )
        ProjNorm = ComputeVectorNorm3_Scalar( PI1, PI2, PI3 )
        IF ( ProjNorm <= T ) EXIT
        ConeScale = NEAREST( SafeDivDP( T, ProjNorm ), -One )
        IF ( iAdjust >= 2 ) ConeScale = MIN( ConeScale, One - Four * EPSILON( One ) )
        IF ( ConeScale >= One ) ConeScale = NEAREST( One, -One )
        PI1 = ConeScale * PI1
        PI2 = ConeScale * PI2
        PI3 = ConeScale * PI3
      END DO
    END IF
  END SUBROUTINE ProjectRadiationCone_Pure


  PURE REAL(DP) FUNCTION ComputeFluxNorm_Scalar(X) RESULT(Norm)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: X(3)
    Norm = ComputeVectorNorm3_Scalar( X(1), X(2), X(3) )
  END FUNCTION ComputeFluxNorm_Scalar

  PURE SUBROUTINE ProjectRadiationCone_Scalar(D,I,Cap,PD,PI,Jac)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Ordinary Euclidean projection onto 0<=D<=Cap, |I|<=D. I is
    ! orthonormal. Shared with existing conservative recovery; design
    ! sec:closurebinding/incoming inverse and the linear-slope projection.
    ! Caller checks finite/range data before use; optional Jac is the selected
    ! ordinary branch derivative, not a generalized derivative at ties.
    REAL(DP), INTENT(in)            :: D,I(3),Cap
    REAL(DP), INTENT(out)           :: PD,PI(3)
    REAL(DP), INTENT(out), OPTIONAL :: Jac(4,4)
    REAL(DP) :: R,T,Unit(3),Radial,Tangent,ProjNorm,ConeScale
    INTEGER :: J,L,iAdjust
    R=ComputeFluxNorm_Scalar(I)
    IF(PRESENT(Jac))Jac=0.0_DP
    IF((D>=0.0_DP).AND.((D<=Cap).AND.(R<=D)))THEN
      PD=D
      PI=I
      IF(PRESENT(Jac))THEN
        DO J=1,4
          Jac(J,J)=1.0_DP
        END DO
      END IF
      RETURN
    END IF
    IF((R<=Cap).AND.(D>=Cap))THEN
      PD=Cap
      PI=I
      IF(PRESENT(Jac))THEN
        DO J=2,4
          Jac(J,J)=1.0_DP
        END DO
      END IF
      RETURN
    END IF
    T=MAX(0.0_DP,MIN(Cap,0.5_DP*(D+R)))
    PD=T
    PI=0.0_DP
    IF(T==0.0_DP.OR.R==0.0_DP)RETURN
    Unit(1)=SafeDivDP(I(1),R)
    Unit(2)=SafeDivDP(I(2),R)
    Unit(3)=SafeDivDP(I(3),R)
    PI=T*Unit
    DO iAdjust=1,3
      DO J=1,3
        IF(ABS(PI(J))>T)PI(J)=SIGN(T,PI(J))
      END DO
      ProjNorm=ComputeFluxNorm_Scalar(PI)
      IF(ProjNorm<=T)EXIT
      ConeScale=NEAREST(SafeDivDP(T,ProjNorm),-One)
      IF(iAdjust>=2)ConeScale=MIN(ConeScale,One-Four*EPSILON(One))
      IF(ConeScale>=One)ConeScale=NEAREST(One,-One)
      PI=ConeScale*PI
    END DO
    IF(.NOT.PRESENT(Jac))RETURN
    Radial=0.0_DP
    IF((T>0.0_DP).AND.(T<Cap))THEN
      Jac(1,1)=0.5_DP
      Jac(1,2:4)=0.5_DP*Unit
      Jac(2:4,1)=0.5_DP*Unit
      Radial=0.5_DP
    END IF
    Tangent=T/R
    DO J=1,3
      DO L=1,3
        Jac(J+1,L+1)=(Radial-Tangent)*Unit(J)*Unit(L)
      END DO
      Jac(J+1,J+1)=Jac(J+1,J+1)+Tangent
    END DO
  END SUBROUTINE ProjectRadiationCone_Scalar



  SUBROUTINE InitializeClosure_TwoMoment( Verbose_Option )

    LOGICAL, INTENT(in), OPTIONAL :: Verbose_Option

    LOGICAL :: Verbose

    IF(PRESENT( Verbose_Option ))THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .TRUE.
    END IF

#ifdef MOMENT_CLOSURE_MINERBO

    ! --- Maximum Entropy (ME) Minerbo Closure ---

    IF(Verbose)THEN

      WRITE(*,*)
      WRITE(*,'(A6,A)') &
        '', 'Two-Moment Closure: Maximum Entropy (Minerbo)'

    END IF

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_CB

    ! --- Cernohorsky-Bludman ME Closure ---

    IF(Verbose)THEN

      WRITE(*,*)
      WRITE(*,'(A6,A)') &
        '', 'Two-Moment Closure: Maximum Entropy (Cernohorsky & Bludman)'

    END IF

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_BL

    ! --- Banach-Larecki ME Closure ---

    IF(Verbose)THEN

      WRITE(*,*)
      WRITE(*,'(A6,A)') &
        '', 'Two-Moment Closure: Maximum Entropy (Banach & Larecki)'

    END IF

#elif  MOMENT_CLOSURE_KERSHAW

    ! --- Classical Kershaw Closure ---

    IF(Verbose)THEN

      WRITE(*,*)
      WRITE(*,'(A6,A)') &
        '', 'Two-Moment Closure: Kershaw (Classical)'

    END IF

#elif  MOMENT_CLOSURE_KERSHAW_BL

    ! --- Banach-Larecki Kershaw Closure ---

    IF(Verbose)THEN

      WRITE(*,*)
      WRITE(*,'(A6,A)') &
        '', 'Two-Moment Closure: Kershaw (Banach & Larecki)'

    END IF

#elif  MOMENT_CLOSURE_LEVERMORE

     ! --- Levermore Closure ---

     IF(Verbose)THEN

       WRITE(*,*)
       WRITE(*,'(A6,A)') &
         '', 'Two-Moment Closure: Levermore'
      
     END IF

#else

    WRITE(*,*)
    WRITE(*,'(A6,A)') &
      '', 'Two-Moment Closure: Unknown'
    WRITE(*,*)
    BLOCK
      USE mpi, ONLY: MPI_COMM_WORLD,MPI_ABORT
      INTEGER :: AbortStatus
      CALL MPI_ABORT(MPI_COMM_WORLD,-1,AbortStatus)
    END BLOCK

#endif

  END SUBROUTINE InitializeClosure_TwoMoment


  ! --- Flux Factor ---


  FUNCTION FluxFactor_Scalar &
    ( D, I_1, I_2, I_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 ) &
    RESULT( FluxFactor )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D, I_1, I_2, I_3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP) :: FluxFactor
    REAL(DP) :: NormI, Denom

    NormI = ComputeVectorNorm3_Scalar &
              ( SQRT( MAX( Gm_dd_11, Zero ) ) * I_1, &
                SQRT( MAX( Gm_dd_22, Zero ) ) * I_2, &
                SQRT( MAX( Gm_dd_33, Zero ) ) * I_3 )
    IF ( .NOT. IsFiniteDP( NormI ) .OR. .NOT. IsFiniteDP( D ) ) THEN
      FluxFactor = NormI + D ! propagate NaN/Inf instead of swallowing via MIN/MAX
      RETURN
    END IF
    Denom = MAX( D, SqrtTiny )
    FluxFactor = MIN( MAX( SafeDivDP( NormI, Denom ), SqrtTiny ), One )

    RETURN
  END FUNCTION FluxFactor_Scalar


  FUNCTION FluxFactor_Vector &
    ( D, I_1, I_2, I_3, Gm_dd_11, Gm_dd_22, Gm_dd_33 ) &
    RESULT( FluxFactor )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D(:), I_1(:), I_2(:), I_3(:)
    REAL(DP), INTENT(in) :: Gm_dd_11(:), Gm_dd_22(:), Gm_dd_33(:)
    REAL(DP) :: FluxFactor(SIZE(D))
    INTEGER  :: i

    DO i = 1, SIZE(D)
      FluxFactor(i) = FluxFactor_Scalar &
                        ( D(i), I_1(i), I_2(i), I_3(i), &
                          Gm_dd_11(i), Gm_dd_22(i), Gm_dd_33(i) )
    END DO

    RETURN
  END FUNCTION FluxFactor_Vector


  FUNCTION FluxFactor_Relativistic_Scalar &
    ( D, I_1, I_2, I_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, alp, B_u_1, B_u_2, B_u_3, v_u_1, v_u_2, v_u_3 ) &
    RESULT( FluxFactor_Relativistic )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D, I_1, I_2, I_3, alp, B_u_1, B_u_2, B_u_3, v_u_1, v_u_2, v_u_3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP) :: FluxFactor_Relativistic 
    REAL(DP) :: v_d_0, v_d_1, v_d_2, v_d_3, I_u_0, B_d_1, B_d_2, B_d_3, Gm_dd_00, Isq

    B_d_1 = Gm_dd_11 * B_u_1
    B_d_2 = Gm_dd_22 * B_u_2
    B_d_3 = Gm_dd_33 * B_u_3
    
    v_d_1 = Gm_dd_11 * v_u_1
    v_d_2 = Gm_dd_22 * v_u_2
    v_d_3 = Gm_dd_33 * v_u_3

    v_d_0 = B_d_1 * v_u_1 +  B_d_2 * v_u_2 + B_d_3 * v_u_3
    I_u_0 = ( v_d_1 * I_1 + v_d_2 * I_2 + v_d_3 * I_3 ) / alp
    I_u_0 = I_u_0 * ( 1.0_DP / (1.0_DP - v_d_0 / alp ) ) 

    Gm_dd_00 = -alp**2 + B_d_1 * B_u_1 +  B_d_2 * B_u_2 + B_d_3 * B_u_3

    Isq = Gm_dd_00 * I_u_0 * I_u_0
    Isq = Isq + 2 * ( B_d_1 * I_1 * I_u_0 + B_d_2 * I_2 * I_u_0 + B_d_3 * I_3 * I_u_0 )
    Isq = Isq + Gm_dd_11 * I_1**2 +  Gm_dd_22 * I_2**2 + Gm_dd_33 * I_3**2 

    FluxFactor_Relativistic &
      = MIN( MAX( SQRT( Isq ) &
                    / MAX( D, SqrtTiny ), &
                  SqrtTiny ), &
             One )

    RETURN
  END FUNCTION FluxFactor_Relativistic_Scalar


  FUNCTION FluxFactor_Relativistic_Vector &
    ( D, I_1, I_2, I_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, alp, B_u_1, B_u_2, B_u_3, v_u_1, v_u_2, v_u_3 ) &
    RESULT( FluxFactor_Relativistic )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D(:), I_1(:), I_2(:), I_3(:) 
    REAL(DP), INTENT(in) :: alp(:), B_u_1(:), B_u_2(:), B_u_3(:), v_u_1(:), v_u_2(:), v_u_3(:)
    REAL(DP), INTENT(in) :: Gm_dd_11(:), Gm_dd_22(:), Gm_dd_33(:)
    REAL(DP) :: FluxFactor_Relativistic(SIZE(D))
    REAL(DP) :: v_d_0(SIZE(D)), v_d_1(SIZE(D)), v_d_2(SIZE(D)), v_d_3(SIZE(D)), I_u_0(SIZE(D))
    REAL(DP) :: B_d_1(SIZE(D)), B_d_2(SIZE(D)), B_d_3(SIZE(D)), Gm_dd_00(SIZE(D)), Isq(SIZE(D))

    B_d_1 = Gm_dd_11 * B_u_1
    B_d_2 = Gm_dd_22 * B_u_2
    B_d_3 = Gm_dd_33 * B_u_3
    
    v_d_1 = Gm_dd_11 * v_u_1
    v_d_2 = Gm_dd_22 * v_u_2
    v_d_3 = Gm_dd_33 * v_u_3

    v_d_0 = B_d_1 * v_u_1 +  B_d_2 * v_u_2 + B_d_3 * v_u_3
    I_u_0 = ( v_d_1 * I_1 + v_d_2 * I_2 + v_d_3 * I_3 ) / alp
    I_u_0 = I_u_0 * ( 1.0_DP / (1.0_DP - v_d_0 / alp ) ) 

    Gm_dd_00 = -alp**2 + B_d_1 * B_u_1 +  B_d_2 * B_u_2 + B_d_3 * B_u_3

    Isq = Gm_dd_00 * I_u_0 * I_u_0
    Isq = Isq + 2 * ( B_d_1 * I_1 * I_u_0 + B_d_2 * I_2 * I_u_0 + B_d_3 * I_3 * I_u_0 )
    Isq = Isq + Gm_dd_11 * I_1**2 +  Gm_dd_22 * I_2**2 + Gm_dd_33 * I_3**2 

    FluxFactor_Relativistic &
      = MIN( MAX( SQRT( Isq ) &
                    / MAX( D, SqrtTiny ), &
                  SqrtTiny ), &
             One )

    RETURN
  END FUNCTION FluxFactor_Relativistic_Vector


  ! --- Eddington Factor ---


  FUNCTION EddingtonFactor_Scalar( D, FF ) &
      RESULT( EddingtonFactor )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D, FF
    REAL(DP) :: EddingtonFactor

#ifdef MOMENT_CLOSURE_MINERBO

    ! --- Maximum Entropy (ME) Minerbo Closure ---

    EddingtonFactor &
      = Third + Two * Third * ClosurePolynomial_ME_CB( FF )

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_CB

    ! --- Cernohorsky-Bludman ME Closure ---

    EddingtonFactor &
      = Third + Two * Third * ( One - D ) * ( One - Two * D ) &
          * ClosurePolynomial_ME_CB( FF / MAX( One - D, SqrtTiny ) )

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_BL

    ! --- Banach-Larecki ME Closure ---

    EddingtonFactor &
      = Third + Two * Third * ( One - D ) * ( One - Two * D ) &
          * ClosurePolynomial_ME_BL( FF / MAX( One - D, SqrtTiny ) )

#elif  MOMENT_CLOSURE_KERSHAW

    ! --- Classical Kershaw Closure ---

    EddingtonFactor = Third * ( One + Two * FF**2 )

#elif  MOMENT_CLOSURE_KERSHAW_BL

    ! --- Banach-Larecki Kershaw Closure ---

    EddingtonFactor &
      = Third + Two * Third * ( One - D ) * ( One - Two * D ) &
          * ClosurePolynomial_KE_BL( FF / MAX( One - D, SqrtTiny ) )

#elif  MOMENT_CLOSURE_LEVERMORE

    ! --- Levermore Closure ---
  
    EddingtonFactor &
      = Third * ( 5.0_dp - Two * SQRT( Four - Three * FF * FF ) )

#else

    EddingtonFactor = 0.0_DP

#endif

    RETURN
  END FUNCTION EddingtonFactor_Scalar

  FUNCTION EddingtonFactor_Vector( D, FF ) &
      RESULT( EddingtonFactor )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D(:), FF(:)
    REAL(DP) :: EddingtonFactor(SIZE(D))

#ifdef MOMENT_CLOSURE_MINERBO

    ! --- Maximum Entropy (ME) Minerbo Closure ---

    EddingtonFactor &
      = Third + Two * Third * ClosurePolynomial_ME_CB( FF )

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_CB

    ! --- Cernohorsky-Bludman ME Closure ---

    EddingtonFactor &
      = Third + Two * Third * ( One - D ) * ( One - Two * D ) &
          * ClosurePolynomial_ME_CB( FF / MAX( One - D, SqrtTiny ) )

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_BL

    ! --- Banach-Larecki ME Closure ---

    EddingtonFactor &
      = Third + Two * Third * ( One - D ) * ( One - Two * D ) &
          * ClosurePolynomial_ME_BL( FF / MAX( One - D, SqrtTiny ) )

#elif  MOMENT_CLOSURE_KERSHAW

    ! --- Classical Kershaw Closure ---

    EddingtonFactor = Third * ( One + Two * FF**2 )

#elif  MOMENT_CLOSURE_KERSHAW_BL

    ! --- Banach-Larecki Kershaw Closure ---

    EddingtonFactor &
      = Third + Two * Third * ( One - D ) * ( One - Two * D ) &
          * ClosurePolynomial_KE_BL( FF / MAX( One - D, SqrtTiny ) )

#elif  MOMENT_CLOSURE_LEVERMORE

    ! --- Levermore Closure ---

    EddingtonFactor &
      = Third * ( 5.0_dp - Two * SQRT( Four - Three * FF * FF ) )

#else

    EddingtonFactor = 0.0_DP

#endif

    RETURN
  END FUNCTION EddingtonFactor_Vector


  ! --- Heat Flux Factor ---


  FUNCTION HeatFluxFactor_Scalar( D, FF ) RESULT( HeatFluxFactor )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D, FF
    REAL(DP)             :: HeatFluxFactor

    REAL(DP) :: x
    REAL(DP) :: a, num, denom

#ifdef MOMENT_CLOSURE_MINERBO

    ! --- Maximum Entropy (ME) Minerbo Closure -------------------
    ! --- Expression from Just et al. (2015), MNRAS, 453, 3386 ---

    HeatFluxFactor &
      = ( 45.0_DP + 10.0_DP * FF - 12.0 * FF**2 - 12.0_DP * FF**3 &
          + 38.0_DP * FF**4 - 12.0_DP * FF**5 + 18.0_DP * FF**6 ) &
        * FF / 75.0_DP

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_CB

    ! --- Expression derived from Richers (2020), PRD, 102 -------
    x = FF / ( One - D )
    HeatFluxFactor &
      = ( One - D ) &
        * ( ( ( One - Two * D + Two * D**2) - Three / 5.0_DP ) * x**6 &
            + Three * x / 5.0_DP )

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_BL

    HeatFluxFactor = 0.0_DP

#elif  MOMENT_CLOSURE_KERSHAW

    ! --- Classical Kershaw Closure ---

    HeatFluxFactor = FF * ( 4.0_DP * FF**2 + 5.0_DP ) / 9.0_DP

#elif  MOMENT_CLOSURE_KERSHAW_BL
    
    HeatFluxFactor &
    =((D + 1.0_DP) / (24.0_DP*D))*(((D*FF+(1.0_DP-D)**2)/(1.0_DP-D))**4 &
    -((D*FF-(1.0_DP-D)**2)/(1.0_DP-D))**4)+((2.0_DP-D)/3)*(FF**3+D**2*FF)

#elif  MOMENT_CLOSURE_LEVERMORE

    ! --- Levermore Closure -------------------
    ! --- Expression from Wand and Burrows. (2023), APJ, 943:78   ---
    ! --- This is equivalent to the expression derived in         ---
    ! --- Vaytet et al. (2011) Journal of Quantitative            ---
    ! --- Spectroscopy and Radiative Transfer 112.8               ---
    ! --- As the expression for q(FF) diverges as f->0, we        ---
    ! --- approximate q(FF) for FF<=0.2 with a sixth order Taylor ---
    ! --- expansion around f=0, and use the full expression for   ---
    ! --- q(FF) for 0.2 < FF < 1-1e-12, and q=1 above.            ---


    IF(FF <= 0.2d0)THEN

      HeatFluxFactor = 3.0d0*FF*(63.0d0*FF**4 + 144.0d0*FF**2 + 448.0d0)/2240.0d0

    ELSE IF((FF > 0.2d0).AND.(FF < 1.0d0-1.0d-12))THEN

      a = SQRT(4.0d0 - 3.0d0 * FF**2)
      num = 4.0d0 * FF**3 * (286.0d0 - 89.0d0 * a)                              &
          + 576.0d0 * FF * (-2.0d0 + a) + 3.0d0 * FF**5 * (-80.0d0 + 9.0d0 * a) &
          - 48.0d0 * ( FF**6 + FF**2 * (42.0d0 - 15.0d0 * a)                    &
                       + 3.0d0 * FF**4 * (-5.0d0 + a)                           &
                       + 16.0d0 * (-2.0d0 + a)                                  &
                     ) * ATANH((-2.0d0 + a) / FF)
      denom = (-2.0d0 + a)**5
      HeatFluxFactor = num / denom

    ELSE

      HeatFluxFactor = 1.0_DP

    END IF

#else

    HeatFluxFactor = 0.0_DP

#endif

    RETURN
  END FUNCTION HeatFluxFactor_Scalar


  FUNCTION HeatFluxFactor_Vector( D, FF ) RESULT( HeatFluxFactor )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D(:), FF(:)
    REAL(DP)             :: HeatFluxFactor(SIZE(D))
    
    INTEGER :: i

#ifdef MOMENT_CLOSURE_MINERBO

    ! --- Maximum Entropy (ME) Minerbo Closure -------------------
    ! --- Expression from Just et al. (2015), MNRAS, 453, 3386 ---
    
    HeatFluxFactor &
      = ( 45.0_DP + 10.0_DP * FF - 12.0 * FF**2 - 12.0_DP * FF**3 &
          + 38.0_DP * FF**4 - 12.0_DP * FF**5 + 18.0_DP * FF**6 ) &
        * FF / 75.0_DP

#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_CB

    DO i = 1, SIZE( D )
        HeatFluxFactor(i) = HeatFluxFactor_Scalar( D(i), FF(i) )
    END DO
#elif  MOMENT_CLOSURE_MAXIMUM_ENTROPY_BL

    HeatFluxFactor = 0.0_DP

#elif  MOMENT_CLOSURE_KERSHAW

    ! --- Classical Kershaw Closure ---

    HeatFluxFactor = FF * ( 4.0_DP * FF**2 + 5.0_DP ) / 9.0_DP

#elif  MOMENT_CLOSURE_KERSHAW_BL
    
    DO i = 1, SIZE( D )
        HeatFluxFactor(i) = HeatFluxFactor_Scalar( D(i), FF(i) )
    END DO
#elif  MOMENT_CLOSURE_LEVERMORE

    DO i = 1, SIZE( D )
        HeatFluxFactor(i) = HeatFluxFactor_Scalar( D(i), FF(i) )
    END DO
#else

    HeatFluxFactor = 0.0_DP

#endif

    RETURN
  END FUNCTION HeatFluxFactor_Vector


  SUBROUTINE ComputeEddingtonFactorDerivatives( D, FF, dEFdD_FF, dEFdFF_D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, FF
    REAL(DP), INTENT(out) :: dEFdD_FF ! --- wrt D, constant FF
    REAL(DP), INTENT(out) :: dEFdFF_D ! --- wrt FF, constant D
    
    REAL(DP) :: XX

    XX = FF / MAX( One - D, SqrtTiny )

#ifdef MOMENT_CLOSURE_MINERBO

    ! --- Maximum Entropy (ME) Minerbo Closure ---
   
    dEFdD_FF = Zero

    dEFdFF_D = Two * Third * ClosurePolynomialDerivative_ME_CB( FF ) 

#elif MOMENT_CLOSURE_MAXIMUM_ENTROPY_CB

    ! --- Cernohorsky-Bludman ME Closure ---

    dEFdD_FF &
      = Two * Third &
          * ( ClosurePolynomial_ME_CB( XX ) * ( Four * D - Three ) &
                + ClosurePolynomialDerivative_ME_CB( XX ) &
                    * XX * ( One - Two * D ) )

    dEFdFF_D &
      = Two * Third * ( One - Two * D ) &
          * ClosurePolynomialDerivative_ME_CB( XX )

#elif MOMENT_CLOSURE_MAXIMUM_ENTROPY_BL

    ! --- Banach-Larecki ME Closure ---

    dEFdD_FF &
      = Two * Third &
          * ( ClosurePolynomial_ME_BL( XX ) * ( Four * D - Three ) &
              + ClosurePolynomialDerivative_ME_BL( XX ) &
                  * XX * ( One - Two * D ) )

    dEFdFF_D &
      = Two * Third * ( One - Two * D ) &
          * ClosurePolynomialDerivative_ME_BL( XX )

#elif  MOMENT_CLOSURE_KERSHAW

    ! --- Classical Kershaw Closure ---

    dEFdD_FF = Zero

    dEFdFF_D = Four * Third * FF

#elif MOMENT_CLOSURE_KERSHAW_BL

    ! --- Banach-Larecki Kershaw Closure ---
 
    dEFdD_FF &
      = Two * Third &
          * ( ClosurePolynomial_KE_BL( XX ) * ( Four * D - Three ) &
              + ClosurePolynomialDerivative_KE_BL( XX ) &
                  * XX * ( One - Two * D ) )

    dEFdFF_D &
      = Two * Third * ( One - Two * D ) &
          * ClosurePolynomialDerivative_KE_BL( XX )

#elif MOMENT_CLOSURE_LEVERMORE

    ! --- Levermore Closure ---

    dEFdD_FF &
      = ZERO

    dEFdFF_D &
      = Two * FF / SQRT( Four - Three * FF * FF )

#endif

  END SUBROUTINE ComputeEddingtonFactorDerivatives


  ! --- Closure Polynomials ---


  FUNCTION ClosurePolynomial_ME_CB_Scalar( X ) &
      RESULT( ClosurePolynomial_ME_CB )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Cernohorsky-Bludman Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X
    REAL(DP) :: ClosurePolynomial_ME_CB

    ClosurePolynomial_ME_CB &
      = Three * Fifth * X**2 * ( One - Third * X + X**2 )

  END FUNCTION ClosurePolynomial_ME_CB_Scalar

  FUNCTION ClosurePolynomial_ME_CB_Vector( X ) &
      RESULT( ClosurePolynomial_ME_CB )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Cernohorsky-Bludman Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X(:)
    REAL(DP) :: ClosurePolynomial_ME_CB(SIZE(X))

    ClosurePolynomial_ME_CB &
      = Three * Fifth * X**2 * ( One - Third * X + X**2 )

  END FUNCTION ClosurePolynomial_ME_CB_Vector


  FUNCTION ClosurePolynomial_ME_BL_Scalar( X ) &
      RESULT( ClosurePolynomial_ME_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X
    REAL(DP) :: ClosurePolynomial_ME_BL

    ClosurePolynomial_ME_BL &
      = ( 9.0_DP * X**2 - 5.0_DP &
          + SQRT( 33.0_DP * X**4 - 42.0_DP * X**2 + 25.0_DP ) ) / 8.0_DP

  END FUNCTION ClosurePolynomial_ME_BL_Scalar

  FUNCTION ClosurePolynomial_ME_BL_Vector( X ) &
      RESULT( ClosurePolynomial_ME_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X(:)
    REAL(DP) :: ClosurePolynomial_ME_BL(SIZE(X))

    ClosurePolynomial_ME_BL &
      = ( 9.0_DP * X**2 - 5.0_DP &
          + SQRT( 33.0_DP * X**4 - 42.0_DP * X**2 + 25.0_DP ) ) / 8.0_DP

  END FUNCTION ClosurePolynomial_ME_BL_Vector


  FUNCTION ClosurePolynomial_KE_BL_Scalar( X ) &
      RESULT( ClosurePolynomial_KE_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Kershaw Closure ---

    REAL(DP), INTENT(in) :: X
    REAL(DP) :: ClosurePolynomial_KE_BL

    ClosurePolynomial_KE_BL &
      = X**2

  END FUNCTION ClosurePolynomial_KE_BL_Scalar

  FUNCTION ClosurePolynomial_KE_BL_Vector( X ) &
      RESULT( ClosurePolynomial_KE_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Kershaw Closure ---

    REAL(DP), INTENT(in) :: X(:)
    REAL(DP) :: ClosurePolynomial_KE_BL(SIZE(X))

    ClosurePolynomial_KE_BL &
      = X**2

  END FUNCTION ClosurePolynomial_KE_BL_Vector


  ! --- Derivative of Closure Polynomials ---


  FUNCTION ClosurePolynomialDerivative_ME_CB_Scalar( X ) &
      RESULT( ClosurePolynomialDerivative_ME_CB )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Cernohorsky-Bludman Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X
    REAL(DP) :: ClosurePolynomialDerivative_ME_CB

    ClosurePolynomialDerivative_ME_CB &
      = Three * Fifth * X * ( Two - X + Four * X * X )

  END FUNCTION ClosurePolynomialDerivative_ME_CB_Scalar


  FUNCTION ClosurePolynomialDerivative_ME_CB_Vector( X ) &
      RESULT( ClosurePolynomialDerivative_ME_CB )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Cernohorsky-Bludman Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X(:)
    REAL(DP) :: ClosurePolynomialDerivative_ME_CB(SIZE(X))

    ClosurePolynomialDerivative_ME_CB &
      = Three * Fifth * X * ( Two - X + Four * X**2 )

  END FUNCTION ClosurePolynomialDerivative_ME_CB_Vector


  FUNCTION ClosurePolynomialDerivative_ME_BL_Scalar( X ) &
      RESULT( ClosurePolynomialDerivative_ME_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X
    REAL(DP) :: aa
    REAL(DP) :: ClosurePolynomialDerivative_ME_BL

    aa = SQRT( 33.0_DP * X**4 - 42.0_DP * X * X + 25.0_DP )

    ClosurePolynomialDerivative_ME_BL &
      = Three * x * ( 11.0_DP * X * X + Three * X - 7.0_DP) / ( Four * aa )

  END FUNCTION ClosurePolynomialDerivative_ME_BL_Scalar


  FUNCTION ClosurePolynomialDerivative_ME_BL_Vector( X ) &
      RESULT( ClosurePolynomialDerivative_ME_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Maximum Entropy Closure ---

    REAL(DP), INTENT(in) :: X(:)
    REAL(DP) :: aa(SIZE(X))
    REAL(DP) :: ClosurePolynomialDerivative_ME_BL(SIZE(X))

    aa = SQRT( 33.0_DP * X**4 - 42.0_DP * X * X + 25.0_DP )

    ClosurePolynomialDerivative_ME_BL &
      = Three * x * ( 11.0_DP * X * X + Three * X - 7.0_DP) / ( Four * aa )

  END FUNCTION ClosurePolynomialDerivative_ME_BL_Vector


  FUNCTION ClosurePolynomialDerivative_KE_BL_Scalar( X ) &
      RESULT( ClosurePolynomialDerivative_KE_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Kershaw Closure ---

    REAL(DP), INTENT(in) :: X
    REAL(DP) :: ClosurePolynomialDerivative_KE_BL

    ClosurePolynomialDerivative_KE_BL &
      = Two * X

  END FUNCTION ClosurePolynomialDerivative_KE_BL_Scalar


  FUNCTION ClosurePolynomialDerivative_KE_BL_Vector( X ) &
      RESULT( ClosurePolynomialDerivative_KE_BL )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Banach-Larecki Kershaw Closure ---

    REAL(DP), INTENT(in) :: X(:)
    REAL(DP) :: ClosurePolynomialDerivative_KE_BL(SIZE(X))

    ClosurePolynomialDerivative_KE_BL &
      = Two * X

  END FUNCTION ClosurePolynomialDerivative_KE_BL_Vector





  SUBROUTINE ComputeMinerboRatio_Scalar( Dnu, Inu_Ortho, FluxRatio, FluxRatioNorm, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: Dnu, Inu_Ortho(3)
    REAL(DP), INTENT(out) :: FluxRatio(3), FluxRatioNorm
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iDim

    ! Unit-sphere Euclidean norm roundoff tolerance (8*EPSILON(1), aligned with
    ! LightconeRoundoffTolerance) for valid boundary vectors under IEEE-754 or -h fp2=approx.
    REAL(DP), PARAMETER :: UnitNormRoundoffTolerance = 8.0_DP * EPSILON( One )

    FluxRatio     = Zero
    FluxRatioNorm = Zero
    Error         = 1
    IF ( .NOT. IsFiniteDP( Dnu ) ) RETURN
    DO iDim = 1, 3
      IF ( .NOT. IsFiniteDP( Inu_Ortho(iDim) ) ) RETURN
    END DO

    Error = 2
    IF ( Dnu < Zero ) RETURN
    IF ( Dnu == Zero ) THEN
      IF ( Inu_Ortho(1) /= Zero .OR. Inu_Ortho(2) /= Zero .OR. Inu_Ortho(3) /= Zero ) RETURN
      Error = 0
      RETURN
    END IF
    IF ( MAX( ABS( Inu_Ortho(1) ), ABS( Inu_Ortho(2) ), ABS( Inu_Ortho(3) ) ) &
         > Dnu * ( One + UnitNormRoundoffTolerance ) ) RETURN

    FluxRatio(1)  = SafeDivDP( Inu_Ortho(1), Dnu )
    FluxRatio(2)  = SafeDivDP( Inu_Ortho(2), Dnu )
    FluxRatio(3)  = SafeDivDP( Inu_Ortho(3), Dnu )
    FluxRatioNorm = ComputeVectorNorm3_Scalar( FluxRatio(1), FluxRatio(2), FluxRatio(3) )
    IF ( FluxRatioNorm > One ) THEN
      IF ( FluxRatioNorm > One + UnitNormRoundoffTolerance ) RETURN
      FluxRatio     = MAX( -One, MIN( One, FluxRatio / FluxRatioNorm ) )
      FluxRatioNorm = One
    END IF
    Error = 0

  END SUBROUTINE ComputeMinerboRatio_Scalar


  SUBROUTINE ComputeMinerboTensor_Scalar &
    ( Dnu, Inu_Ortho, Knu_Ortho, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Homogeneous polynomial Minerbo tensor; design sec. 12.4.1. ---
    ! Dnu and Inu_Ortho are dimensionless angular moments. Knu_Ortho
    ! is normalized pressure P/Dnu in an orthonormal frame, shape (3,3).
    ! Error = 1: nonfinite input; Error = 2: outside the classical flux cone.
    ! Exact vacuum returns Id/3. No population floor or clipping is used.

    REAL(DP), INTENT(in)  :: Dnu, Inu_Ortho(3)
    REAL(DP), INTENT(out) :: Knu_Ortho(3,3)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: FluxRatio(3), FluxRatioNorm

    Knu_Ortho = Zero
    CALL ComputeMinerboRatio_Scalar( Dnu, Inu_Ortho, FluxRatio, FluxRatioNorm, Error )
    IF ( Error /= 0 ) RETURN
    CALL ComputeMinerboTensorFromRatio_Scalar( FluxRatio, FluxRatioNorm, Knu_Ortho )

  END SUBROUTINE ComputeMinerboTensor_Scalar


  SUBROUTINE ComputeMinerboTensorFromRatio_Scalar( FluxRatio, FluxRatioNorm, Knu_Ortho )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Private formula shared by ComputeMinerboTensor_Scalar and
    ! ComputeMinerboPressureIncrement_Scalar (design closurebinding).
    ! FluxRatio(3) = Inu_Ortho / Dnu and FluxRatioNorm are already validated.
    ! Knu_Ortho(3,3) is normalized pressure P/Dnu.

    REAL(DP), INTENT(in)  :: FluxRatio(3), FluxRatioNorm
    REAL(DP), INTENT(out) :: Knu_Ortho(3,3)

    REAL(DP) :: FluxRatioSquared, ClosureCoefficient, DiagBase, R1, R2, R3

    R1                 = FluxRatio(1)
    R2                 = FluxRatio(2)
    R3                 = FluxRatio(3)
    FluxRatioSquared   = FluxRatioNorm * FluxRatioNorm
    ClosureCoefficient = ( Three - FluxRatioNorm + Three * FluxRatioSquared ) / Five
    DiagBase           = One / Three - ClosureCoefficient * ( FluxRatioSquared / Three )
    Knu_Ortho(1,1)     = DiagBase + ClosureCoefficient * ( R1 * R1 )
    Knu_Ortho(2,1)     = ClosureCoefficient * ( R2 * R1 )
    Knu_Ortho(3,1)     = ClosureCoefficient * ( R3 * R1 )
    Knu_Ortho(1,2)     = Knu_Ortho(2,1)
    Knu_Ortho(2,2)     = DiagBase + ClosureCoefficient * ( R2 * R2 )
    Knu_Ortho(3,2)     = ClosureCoefficient * ( R3 * R2 )
    Knu_Ortho(1,3)     = Knu_Ortho(3,1)
    Knu_Ortho(2,3)     = Knu_Ortho(3,2)
    Knu_Ortho(3,3)     = DiagBase + ClosureCoefficient * ( R3 * R3 )

  END SUBROUTINE ComputeMinerboTensorFromRatio_Scalar


  SUBROUTINE ComputeMinerboPressure_Scalar &
    ( Dnu, Inu_Ortho, Knu_Ortho, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Full Minerbo pressure P = Dnu * Knu_Ortho; same frame/units and status. ---

    REAL(DP), INTENT(in)  :: Dnu, Inu_Ortho(3)
    REAL(DP), INTENT(out) :: Knu_Ortho(3,3)
    INTEGER,  INTENT(out) :: Error

    CALL ComputeMinerboTensor_Scalar( Dnu, Inu_Ortho, Knu_Ortho, Error )
    IF ( Error /= 0 ) RETURN
    Knu_Ortho(1,1) = Dnu * Knu_Ortho(1,1)
    Knu_Ortho(2,1) = Dnu * Knu_Ortho(2,1)
    Knu_Ortho(3,1) = Dnu * Knu_Ortho(3,1)
    Knu_Ortho(1,2) = Dnu * Knu_Ortho(1,2)
    Knu_Ortho(2,2) = Dnu * Knu_Ortho(2,2)
    Knu_Ortho(3,2) = Dnu * Knu_Ortho(3,2)
    Knu_Ortho(1,3) = Dnu * Knu_Ortho(1,3)
    Knu_Ortho(2,3) = Dnu * Knu_Ortho(2,3)
    Knu_Ortho(3,3) = Dnu * Knu_Ortho(3,3)

  END SUBROUTINE ComputeMinerboPressure_Scalar


  SUBROUTINE ComputeMinerboPressureAndRatio_Scalar &
    ( Dnu, Inu_Ortho, Pressure_Ortho, UnitTensor_Ortho, FluxRatio, FluxRatioNorm, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Evaluate full Minerbo pressure P = Dnu * K, unit tensor K, FluxRatio = I/Dnu,
    ! and FluxRatioNorm in a single pass so callers that subsequently evaluate
    ! ComputeMinerboPressureIncrement_Scalar can reuse (FluxRatio, FluxRatioNorm, K)
    ! without recomputing ComputeMinerboRatio_Scalar on the old state.

    REAL(DP), INTENT(in)  :: Dnu, Inu_Ortho(3)
    REAL(DP), INTENT(out) :: Pressure_Ortho(3,3), UnitTensor_Ortho(3,3), FluxRatio(3), FluxRatioNorm
    INTEGER,  INTENT(out) :: Error

    INTEGER :: iDim, jDim

    Pressure_Ortho   = Zero
    UnitTensor_Ortho = Zero
    CALL ComputeMinerboRatio_Scalar( Dnu, Inu_Ortho, FluxRatio, FluxRatioNorm, Error )
    IF ( Error /= 0 ) RETURN
    CALL ComputeMinerboTensorFromRatio_Scalar( FluxRatio, FluxRatioNorm, UnitTensor_Ortho )
    DO jDim = 1, 3
      DO iDim = 1, 3
        Pressure_Ortho(iDim,jDim) = Dnu * UnitTensor_Ortho(iDim,jDim)
      END DO
    END DO

  END SUBROUTINE ComputeMinerboPressureAndRatio_Scalar


  SUBROUTINE ComputeMinerboPressureIncrement_Scalar &
    ( DnuOld, InuOld_Ortho, dDnu, dInu_Ortho, PressureIncrement, Error, &
      DnuNew_Option, InuNew_Ortho_Option, PressureNew_Option, TensorNew_Option, &
      RatioOld_Option, NormOld_Option, UnitTensorOld_Option )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Finite pressure identity (design pressureremainder/closurebinding).
    ! Preserves dDnu and dInu_Ortho independently from absolute states, dividing
    ! by MAX(DnuOld, DnuNew) to avoid amplifying numerator roundoff on depletion.
    ! Optional PressureNew_Option returns DnuNew * TensorNew and TensorNew_Option
    ! returns the unit Minerbo pressure tensor TensorNew without recomputation.
    ! Optional RatioOld_Option/NormOld_Option/UnitTensorOld_Option allow callers
    ! that already evaluated ComputeMinerboPressureAndRatio_Scalar on the old state
    ! to reuse it directly without recomputing ComputeMinerboRatio_Scalar(DnuOld).

    REAL(DP), INTENT(in)            :: DnuOld, InuOld_Ortho(3), dDnu, dInu_Ortho(3)
    REAL(DP), INTENT(out)           :: PressureIncrement(3,3)
    INTEGER,  INTENT(out)           :: Error
    REAL(DP), INTENT(in),  OPTIONAL :: DnuNew_Option, InuNew_Ortho_Option(3)
    REAL(DP), INTENT(out), OPTIONAL :: PressureNew_Option(3,3), TensorNew_Option(3,3)
    REAL(DP), INTENT(in),  OPTIONAL :: RatioOld_Option(3), NormOld_Option, UnitTensorOld_Option(3,3)

    INTEGER  :: iDim, jDim
    REAL(DP) :: RatioOld(3), RatioNew(3), RatioChange(3), InuNew_Ortho(3)
    REAL(DP) :: NormOld, NormNew, NormChange, DnuNew
    REAL(DP) :: CoefficientNew, CoefficientChange, SquareChange, TensorOld, TensorChange
    REAL(DP) :: TensorNew(3,3), UnitPressureOld(3,3), OldPressure(3,3)

    PressureIncrement = Zero
    IF ( PRESENT( PressureNew_Option ) ) PressureNew_Option = Zero
    Error             = 1
    IF ( PRESENT( DnuNew_Option ) .NEQV. PRESENT( InuNew_Ortho_Option ) ) RETURN

    IF ( PRESENT( RatioOld_Option ) .AND. PRESENT( NormOld_Option ) ) THEN
      RatioOld = RatioOld_Option
      NormOld  = NormOld_Option
      Error    = 0
    ELSE
      CALL ComputeMinerboRatio_Scalar( DnuOld, InuOld_Ortho, RatioOld, NormOld, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    IF ( PRESENT( DnuNew_Option ) ) THEN
      DnuNew       = DnuNew_Option
      InuNew_Ortho = InuNew_Ortho_Option
    ELSE
      DnuNew       = DnuOld + dDnu
      InuNew_Ortho = InuOld_Ortho + dInu_Ortho
    END IF

    CALL ComputeMinerboRatio_Scalar( DnuNew, InuNew_Ortho, RatioNew, NormNew, Error )
    IF ( Error /= 0 ) RETURN

    IF ( DnuOld == Zero ) THEN
      CALL ComputeMinerboTensorFromRatio_Scalar( RatioNew, NormNew, TensorNew )
      PressureIncrement = DnuNew * TensorNew
      IF ( PRESENT( PressureNew_Option ) ) PressureNew_Option = PressureIncrement
      IF ( PRESENT( TensorNew_Option ) )   TensorNew_Option   = TensorNew
      RETURN
    END IF
    IF ( DnuNew == Zero ) THEN
      IF ( PRESENT( UnitTensorOld_Option ) ) THEN
        OldPressure = DnuOld * UnitTensorOld_Option
      ELSE
        CALL ComputeMinerboPressure_Scalar( DnuOld, InuOld_Ortho, OldPressure, Error )
      END IF
      PressureIncrement = -OldPressure
      IF ( PRESENT( PressureNew_Option ) ) PressureNew_Option = Zero
      IF ( PRESENT( TensorNew_Option ) ) THEN
        CALL ComputeMinerboTensorFromRatio_Scalar( RatioNew, NormNew, TensorNew )
        TensorNew_Option = TensorNew
      END IF
      RETURN
    END IF

    CALL ComputeMinerboTensorFromRatio_Scalar( RatioNew, NormNew, TensorNew )
    IF ( PRESENT( TensorNew_Option ) ) TensorNew_Option = TensorNew
    IF ( PRESENT( PressureNew_Option ) ) THEN
      DO jDim = 1, 3
        DO iDim = 1, 3
          PressureNew_Option(iDim,jDim) = DnuNew * TensorNew(iDim,jDim)
        END DO
      END DO
    END IF
    IF ( DnuNew >= DnuOld ) THEN
      DO iDim = 1, 3
        RatioChange(iDim) = SafeDivDP( dInu_Ortho(iDim) - RatioOld(iDim) * dDnu, DnuNew )
      END DO
    ELSE
      DO iDim = 1, 3
        RatioChange(iDim) = SafeDivDP( dInu_Ortho(iDim) - RatioNew(iDim) * dDnu, DnuOld )
      END DO
      IF ( PRESENT( UnitTensorOld_Option ) ) THEN
        UnitPressureOld = UnitTensorOld_Option
      ELSE
        CALL ComputeMinerboTensorFromRatio_Scalar( RatioOld, NormOld, UnitPressureOld )
      END IF
    END IF

    SquareChange = DOT_PRODUCT( RatioChange, RatioNew + RatioOld )
    NormChange   = Zero
    IF ( NormOld + NormNew > Zero ) NormChange = SafeDivDP( SquareChange, NormOld + NormNew )
    CoefficientNew    = ( Three - NormNew + Three * NormNew * NormNew ) / Five
    CoefficientChange = NormChange * ( -One + Three * ( NormOld + NormNew ) ) / Five

    DO jDim = 1, 3
      DO iDim = 1, 3
        TensorOld    = RatioOld(iDim) * RatioOld(jDim)
        TensorChange = RatioChange(iDim) * RatioNew(jDim) + RatioOld(iDim) * RatioChange(jDim)
        IF ( iDim == jDim ) THEN
          TensorOld    = TensorOld    - NormOld * NormOld / Three
          TensorChange = TensorChange - SquareChange / Three
        END IF
        IF ( DnuNew >= DnuOld ) THEN
          PressureIncrement(iDim,jDim) = dDnu * TensorNew(iDim,jDim) &
            + DnuOld * ( CoefficientNew * TensorChange + CoefficientChange * TensorOld )
        ELSE
          PressureIncrement(iDim,jDim) = dDnu * UnitPressureOld(iDim,jDim) &
            + DnuNew * ( CoefficientNew * TensorChange + CoefficientChange * TensorOld )
        END IF
      END DO
    END DO

    DO jDim = 1, 3
      DO iDim = 1, 3
        IF ( .NOT. IsFiniteDP( PressureIncrement(iDim,jDim) ) ) Error = 4
      END DO
    END DO

  END SUBROUTINE ComputeMinerboPressureIncrement_Scalar


  SUBROUTINE ComputeMinerboPressureDotBeta_Scalar &
    ( Dnu, I1, I2, I3, B1, B2, B3, PB1, PB2, PB3, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Pure-scalar Minerbo pressure contraction P(Dnu, I) * Beta (zero local arrays).
    ! Identical arithmetic to ComputeMinerboPressure_Scalar followed by P * Beta.
    REAL(DP), INTENT(in)  :: Dnu, I1, I2, I3, B1, B2, B3
    REAL(DP), INTENT(out) :: PB1, PB2, PB3
    INTEGER,  INTENT(out) :: Error

    REAL(DP), PARAMETER :: UnitNormRoundoffTolerance = 8.0_DP * EPSILON( One )
    REAL(DP) :: R1, R2, R3, FluxRatioNorm, FluxRatioSquared
    REAL(DP) :: ClosureCoefficient, DiagBase
    REAL(DP) :: P11, P12, P13, P22, P23, P33

    PB1   = Zero
    PB2   = Zero
    PB3   = Zero
    Error = 1
    IF ( .NOT. ( IsFiniteDP( Dnu ) .AND. IsFiniteDP( I1 ) &
                 .AND. IsFiniteDP( I2 ) .AND. IsFiniteDP( I3 ) &
                 .AND. IsFiniteDP( B1 ) .AND. IsFiniteDP( B2 ) .AND. IsFiniteDP( B3 ) ) ) RETURN
    Error = 2
    IF ( Dnu < Zero ) RETURN
    IF ( Dnu == Zero ) THEN
      IF ( I1 /= Zero .OR. I2 /= Zero .OR. I3 /= Zero ) RETURN
      Error = 0
      RETURN
    END IF
    IF ( MAX( ABS( I1 ), ABS( I2 ), ABS( I3 ) ) > Dnu * ( One + UnitNormRoundoffTolerance ) ) RETURN

    R1            = SafeDivDP( I1, Dnu )
    R2            = SafeDivDP( I2, Dnu )
    R3            = SafeDivDP( I3, Dnu )
    FluxRatioNorm = ComputeVectorNorm3_Scalar( R1, R2, R3 )
    IF ( FluxRatioNorm > One ) THEN
      IF ( FluxRatioNorm > One + UnitNormRoundoffTolerance ) RETURN
      R1            = MAX( -One, MIN( One, R1 / FluxRatioNorm ) )
      R2            = MAX( -One, MIN( One, R2 / FluxRatioNorm ) )
      R3            = MAX( -One, MIN( One, R3 / FluxRatioNorm ) )
      FluxRatioNorm = One
    END IF

    FluxRatioSquared   = FluxRatioNorm * FluxRatioNorm
    ClosureCoefficient = ( Three - FluxRatioNorm + Three * FluxRatioSquared ) / Five
    DiagBase           = One / Three - ClosureCoefficient * ( FluxRatioSquared / Three )
    P11 = Dnu * ( DiagBase + ClosureCoefficient * ( R1 * R1 ) )
    P12 = Dnu * ( ClosureCoefficient * ( R2 * R1 ) )
    P13 = Dnu * ( ClosureCoefficient * ( R3 * R1 ) )
    P22 = Dnu * ( DiagBase + ClosureCoefficient * ( R2 * R2 ) )
    P23 = Dnu * ( ClosureCoefficient * ( R3 * R2 ) )
    P33 = Dnu * ( DiagBase + ClosureCoefficient * ( R3 * R3 ) )

    PB1 = P11 * B1 + P12 * B2 + P13 * B3
    PB2 = P12 * B1 + P22 * B2 + P23 * B3
    PB3 = P13 * B1 + P23 * B2 + P33 * B3
    IF ( .NOT. ( IsFiniteDP( PB1 ) .AND. IsFiniteDP( PB2 ) .AND. IsFiniteDP( PB3 ) ) ) THEN
      Error = 4
      RETURN
    END IF
    Error = 0
  END SUBROUTINE ComputeMinerboPressureDotBeta_Scalar


  SUBROUTINE ComputeMinerboPressureIncDotBeta_Scalar &
    ( DnuOld, I1Old, I2Old, I3Old, dDnu, dI1, dI2, dI3, &
      DnuNew, I1New, I2New, I3New, B1, B2, B3, dB1, dB2, dB3, &
      Kappa1, Kappa2, Kappa3, Error, &
      UnitPB1_Option, UnitPB2_Option, UnitPB3_Option )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Pure-scalar contraction dP * Beta + P_old * dBeta (zero local arrays).
    ! Matches ComputeMinerboPressureIncrement_Scalar * Beta + ComputeMinerboPressure_Scalar * dBeta.
    ! Optional UnitPB1_Option..UnitPB3_Option return the new unit Minerbo tensor
    ! contracted with Beta, TensorNew * Beta.
    REAL(DP), INTENT(in)            :: DnuOld, I1Old, I2Old, I3Old, dDnu, dI1, dI2, dI3
    REAL(DP), INTENT(in)            :: DnuNew, I1New, I2New, I3New
    REAL(DP), INTENT(in)            :: B1, B2, B3, dB1, dB2, dB3
    REAL(DP), INTENT(out)           :: Kappa1, Kappa2, Kappa3
    INTEGER,  INTENT(out)           :: Error
    REAL(DP), INTENT(out), OPTIONAL :: UnitPB1_Option, UnitPB2_Option, UnitPB3_Option

    REAL(DP), PARAMETER :: UnitNormRoundoffTolerance = 8.0_DP * EPSILON( One )
    REAL(DP) :: RO1, RO2, RO3, NormO, RN1, RN2, RN3, NormN
    REAL(DP) :: RC1, RC2, RC3, SqO, SqN, SqChg, NormChg
    REAL(DP) :: CoeffO, DiagO, CoeffN, DiagN, CoeffChg
    REAL(DP) :: TO11, TO12, TO13, TO22, TO23, TO33
    REAL(DP) :: TN11, TN12, TN13, TN22, TN23, TN33
    REAL(DP) :: dP11, dP12, dP13, dP21, dP22, dP23, dP31, dP32, dP33
    REAL(DP) :: PO11, PO12, PO13, PO22, PO23, PO33

    Kappa1 = Zero
    Kappa2 = Zero
    Kappa3 = Zero
    IF ( PRESENT( UnitPB1_Option ) ) UnitPB1_Option = Zero
    IF ( PRESENT( UnitPB2_Option ) ) UnitPB2_Option = Zero
    IF ( PRESENT( UnitPB3_Option ) ) UnitPB3_Option = Zero
    Error  = 1
    IF ( .NOT. ( IsFiniteDP( DnuOld ) .AND. IsFiniteDP( I1Old ) .AND. IsFiniteDP( I2Old ) .AND. IsFiniteDP( I3Old ) &
                 .AND. IsFiniteDP( dDnu ) .AND. IsFiniteDP( dI1 ) .AND. IsFiniteDP( dI2 ) .AND. IsFiniteDP( dI3 ) &
                 .AND. IsFiniteDP( DnuNew ) .AND. IsFiniteDP( I1New ) .AND. IsFiniteDP( I2New ) .AND. IsFiniteDP( I3New ) &
                 .AND. IsFiniteDP( B1 ) .AND. IsFiniteDP( B2 ) .AND. IsFiniteDP( B3 ) &
                 .AND. IsFiniteDP( dB1 ) .AND. IsFiniteDP( dB2 ) .AND. IsFiniteDP( dB3 ) ) ) RETURN
    Error = 2
    IF ( DnuOld < Zero .OR. DnuNew < Zero ) RETURN

    ! Validate old ratio
    RO1 = Zero; RO2 = Zero; RO3 = Zero; NormO = Zero
    IF ( DnuOld == Zero ) THEN
      IF ( I1Old /= Zero .OR. I2Old /= Zero .OR. I3Old /= Zero ) RETURN
    ELSE
      IF ( MAX( ABS( I1Old ), ABS( I2Old ), ABS( I3Old ) ) > DnuOld * ( One + UnitNormRoundoffTolerance ) ) RETURN
      RO1   = SafeDivDP( I1Old, DnuOld )
      RO2   = SafeDivDP( I2Old, DnuOld )
      RO3   = SafeDivDP( I3Old, DnuOld )
      NormO = ComputeVectorNorm3_Scalar( RO1, RO2, RO3 )
      IF ( NormO > One ) THEN
        IF ( NormO > One + UnitNormRoundoffTolerance ) RETURN
        RO1   = MAX( -One, MIN( One, RO1 / NormO ) )
        RO2   = MAX( -One, MIN( One, RO2 / NormO ) )
        RO3   = MAX( -One, MIN( One, RO3 / NormO ) )
        NormO = One
      END IF
    END IF

    ! Validate new ratio
    RN1 = Zero; RN2 = Zero; RN3 = Zero; NormN = Zero
    IF ( DnuNew == Zero ) THEN
      IF ( I1New /= Zero .OR. I2New /= Zero .OR. I3New /= Zero ) RETURN
    ELSE
      IF ( MAX( ABS( I1New ), ABS( I2New ), ABS( I3New ) ) > DnuNew * ( One + UnitNormRoundoffTolerance ) ) RETURN
      RN1   = SafeDivDP( I1New, DnuNew )
      RN2   = SafeDivDP( I2New, DnuNew )
      RN3   = SafeDivDP( I3New, DnuNew )
      NormN = ComputeVectorNorm3_Scalar( RN1, RN2, RN3 )
      IF ( NormN > One ) THEN
        IF ( NormN > One + UnitNormRoundoffTolerance ) RETURN
        RN1   = MAX( -One, MIN( One, RN1 / NormN ) )
        RN2   = MAX( -One, MIN( One, RN2 / NormN ) )
        RN3   = MAX( -One, MIN( One, RN3 / NormN ) )
        NormN = One
      END IF
    END IF

    SqO    = NormO * NormO
    CoeffO = ( Three - NormO + Three * SqO ) / Five
    DiagO  = One / Three - CoeffO * ( SqO / Three )
    TO11   = DiagO + CoeffO * ( RO1 * RO1 )
    TO12   = CoeffO * ( RO2 * RO1 )
    TO13   = CoeffO * ( RO3 * RO1 )
    TO22   = DiagO + CoeffO * ( RO2 * RO2 )
    TO23   = CoeffO * ( RO3 * RO2 )
    TO33   = DiagO + CoeffO * ( RO3 * RO3 )
    PO11   = DnuOld * TO11; PO12 = DnuOld * TO12; PO13 = DnuOld * TO13
    PO22   = DnuOld * TO22; PO23 = DnuOld * TO23; PO33 = DnuOld * TO33

    SqN    = NormN * NormN
    CoeffN = ( Three - NormN + Three * SqN ) / Five
    DiagN  = One / Three - CoeffN * ( SqN / Three )
    TN11   = DiagN + CoeffN * ( RN1 * RN1 )
    TN12   = CoeffN * ( RN2 * RN1 )
    TN13   = CoeffN * ( RN3 * RN1 )
    TN22   = DiagN + CoeffN * ( RN2 * RN2 )
    TN23   = CoeffN * ( RN3 * RN2 )
    TN33   = DiagN + CoeffN * ( RN3 * RN3 )

    IF ( PRESENT( UnitPB1_Option ) ) UnitPB1_Option = TN11 * B1 + TN12 * B2 + TN13 * B3
    IF ( PRESENT( UnitPB2_Option ) ) UnitPB2_Option = TN12 * B1 + TN22 * B2 + TN23 * B3
    IF ( PRESENT( UnitPB3_Option ) ) UnitPB3_Option = TN13 * B1 + TN23 * B2 + TN33 * B3

    IF ( DnuOld == Zero ) THEN
      dP11 = DnuNew * TN11; dP12 = DnuNew * TN12; dP13 = DnuNew * TN13
      dP21 = dP12;          dP22 = DnuNew * TN22; dP23 = DnuNew * TN23
      dP31 = dP13;          dP32 = dP23;          dP33 = DnuNew * TN33
    ELSE IF ( DnuNew == Zero ) THEN
      dP11 = -PO11; dP12 = -PO12; dP13 = -PO13
      dP21 = -PO12; dP22 = -PO22; dP23 = -PO23
      dP31 = -PO13; dP32 = -PO23; dP33 = -PO33
    ELSE
      IF ( DnuNew >= DnuOld ) THEN
        RC1 = SafeDivDP( dI1 - RO1 * dDnu, DnuNew )
        RC2 = SafeDivDP( dI2 - RO2 * dDnu, DnuNew )
        RC3 = SafeDivDP( dI3 - RO3 * dDnu, DnuNew )
      ELSE
        RC1 = SafeDivDP( dI1 - RN1 * dDnu, DnuOld )
        RC2 = SafeDivDP( dI2 - RN2 * dDnu, DnuOld )
        RC3 = SafeDivDP( dI3 - RN3 * dDnu, DnuOld )
      END IF
      SqChg   = RC1 * ( RN1 + RO1 ) + RC2 * ( RN2 + RO2 ) + RC3 * ( RN3 + RO3 )
      NormChg = Zero
      IF ( NormO + NormN > Zero ) NormChg = SafeDivDP( SqChg, NormO + NormN )
      CoeffChg = NormChg * ( -One + Three * ( NormO + NormN ) ) / Five

      IF ( DnuNew >= DnuOld ) THEN
        dP11 = dDnu * TN11 + DnuOld * ( CoeffN * ( RC1 * RN1 + RO1 * RC1 - SqChg / Three ) &
                                      + CoeffChg * ( RO1 * RO1 - SqO / Three ) )
        dP12 = dDnu * TN12 + DnuOld * ( CoeffN * ( RC1 * RN2 + RO1 * RC2 ) + CoeffChg * ( RO1 * RO2 ) )
        dP13 = dDnu * TN13 + DnuOld * ( CoeffN * ( RC1 * RN3 + RO1 * RC3 ) + CoeffChg * ( RO1 * RO3 ) )
        dP21 = dDnu * TN12 + DnuOld * ( CoeffN * ( RC2 * RN1 + RO2 * RC1 ) + CoeffChg * ( RO2 * RO1 ) )
        dP22 = dDnu * TN22 + DnuOld * ( CoeffN * ( RC2 * RN2 + RO2 * RC2 - SqChg / Three ) &
                                      + CoeffChg * ( RO2 * RO2 - SqO / Three ) )
        dP23 = dDnu * TN23 + DnuOld * ( CoeffN * ( RC2 * RN3 + RO2 * RC3 ) + CoeffChg * ( RO2 * RO3 ) )
        dP31 = dDnu * TN13 + DnuOld * ( CoeffN * ( RC3 * RN1 + RO3 * RC1 ) + CoeffChg * ( RO3 * RO1 ) )
        dP32 = dDnu * TN23 + DnuOld * ( CoeffN * ( RC3 * RN2 + RO3 * RC2 ) + CoeffChg * ( RO3 * RO2 ) )
        dP33 = dDnu * TN33 + DnuOld * ( CoeffN * ( RC3 * RN3 + RO3 * RC3 - SqChg / Three ) &
                                      + CoeffChg * ( RO3 * RO3 - SqO / Three ) )
      ELSE
        dP11 = dDnu * TO11 + DnuNew * ( CoeffN * ( RC1 * RN1 + RO1 * RC1 - SqChg / Three ) &
                                      + CoeffChg * ( RO1 * RO1 - SqO / Three ) )
        dP12 = dDnu * TO12 + DnuNew * ( CoeffN * ( RC1 * RN2 + RO1 * RC2 ) + CoeffChg * ( RO1 * RO2 ) )
        dP13 = dDnu * TO13 + DnuNew * ( CoeffN * ( RC1 * RN3 + RO1 * RC3 ) + CoeffChg * ( RO1 * RO3 ) )
        dP21 = dDnu * TO12 + DnuNew * ( CoeffN * ( RC2 * RN1 + RO2 * RC1 ) + CoeffChg * ( RO2 * RO1 ) )
        dP22 = dDnu * TO22 + DnuNew * ( CoeffN * ( RC2 * RN2 + RO2 * RC2 - SqChg / Three ) &
                                      + CoeffChg * ( RO2 * RO2 - SqO / Three ) )
        dP23 = dDnu * TO23 + DnuNew * ( CoeffN * ( RC2 * RN3 + RO2 * RC3 ) + CoeffChg * ( RO2 * RO3 ) )
        dP31 = dDnu * TO13 + DnuNew * ( CoeffN * ( RC3 * RN1 + RO3 * RC1 ) + CoeffChg * ( RO3 * RO1 ) )
        dP32 = dDnu * TO23 + DnuNew * ( CoeffN * ( RC3 * RN2 + RO3 * RC2 ) + CoeffChg * ( RO3 * RO2 ) )
        dP33 = dDnu * TO33 + DnuNew * ( CoeffN * ( RC3 * RN3 + RO3 * RC3 - SqChg / Three ) &
                                      + CoeffChg * ( RO3 * RO3 - SqO / Three ) )
      END IF
    END IF

    IF ( .NOT. ( IsFiniteDP( dP11 ) .AND. IsFiniteDP( dP12 ) .AND. IsFiniteDP( dP13 ) &
                 .AND. IsFiniteDP( dP21 ) .AND. IsFiniteDP( dP22 ) .AND. IsFiniteDP( dP23 ) &
                 .AND. IsFiniteDP( dP31 ) .AND. IsFiniteDP( dP32 ) .AND. IsFiniteDP( dP33 ) ) ) THEN
      Error = 4
      RETURN
    END IF

    Kappa1 = ( dP11 * B1 + dP12 * B2 + dP13 * B3 ) + ( PO11 * dB1 + PO12 * dB2 + PO13 * dB3 )
    Kappa2 = ( dP21 * B1 + dP22 * B2 + dP23 * B3 ) + ( PO12 * dB1 + PO22 * dB2 + PO23 * dB3 )
    Kappa3 = ( dP31 * B1 + dP32 * B2 + dP33 * B3 ) + ( PO13 * dB1 + PO23 * dB2 + PO33 * dB3 )
    IF ( .NOT. ( IsFiniteDP( Kappa1 ) .AND. IsFiniteDP( Kappa2 ) .AND. IsFiniteDP( Kappa3 ) ) ) THEN
      Error = 4
      RETURN
    END IF
    Error  = 0
  END SUBROUTINE ComputeMinerboPressureIncDotBeta_Scalar


END MODULE TwoMoment_ClosureModule
