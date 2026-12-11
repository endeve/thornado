MODULE TwoMoment_ClosureModule

  USE KindModule, ONLY: &
    DP, SqrtTiny, &
    Zero, One, Two, Three, Four, Five, &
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

CONTAINS

  PURE REAL(DP) FUNCTION ComputeFluxNorm_Scalar(X) RESULT(Norm)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: X(3)
    REAL(DP) :: MagnitudeScale
    MagnitudeScale=MAXVAL(ABS(X))
    Norm=0.0_DP
    IF(MagnitudeScale>0.0_DP)Norm=MagnitudeScale*SQRT(SUM((X/MagnitudeScale)**2))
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
    REAL(DP) :: R,T,Unit(3),Radial,Tangent
    INTEGER :: J,L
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
    IF(R==0.0_DP)RETURN
    Unit=I/R
    PI=T*Unit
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

    FluxFactor &
      = MIN( MAX( SQRT( Gm_dd_11 * I_1**2 &
                        + Gm_dd_22 * I_2**2 &
                        + Gm_dd_33 * I_3**2 ) &
                    / MAX( D, SqrtTiny ), &
                  SqrtTiny ), &
             One )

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

    FluxFactor &
      = MIN( MAX( SQRT( Gm_dd_11 * I_1**2 &
                        + Gm_dd_22 * I_2**2 &
                        + Gm_dd_33 * I_3**2 ) &
                    / MAX( D, SqrtTiny ), &
                  SqrtTiny ), &
             One )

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
    REAL(DP) :: LargestRatio

    ! Unit-sphere Euclidean norm roundoff tolerance (4*EPSILON(1)) for valid
    ! boundary vectors with |Inu_Ortho(i)| <= Dnu whose 3-norm rounds above 1.
    REAL(DP), PARAMETER :: UnitNormRoundoffTolerance = Four * EPSILON( One )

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
    IF ( ABS( Inu_Ortho(1) ) > Dnu .OR. ABS( Inu_Ortho(2) ) > Dnu .OR. ABS( Inu_Ortho(3) ) > Dnu ) RETURN

    FluxRatio    = Inu_Ortho / Dnu
    LargestRatio = MAX( ABS( FluxRatio(1) ), ABS( FluxRatio(2) ), ABS( FluxRatio(3) ) )
    IF ( LargestRatio > Zero ) &
      FluxRatioNorm = LargestRatio * SQRT( ( FluxRatio(1) / LargestRatio )**2 &
                                         + ( FluxRatio(2) / LargestRatio )**2 &
                                         + ( FluxRatio(3) / LargestRatio )**2 )
    IF ( FluxRatioNorm > One ) THEN
      IF ( FluxRatioNorm > One + UnitNormRoundoffTolerance ) RETURN
      FluxRatio     = FluxRatio / FluxRatioNorm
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
      RatioChange = ( dInu_Ortho - RatioOld * dDnu ) / DnuNew
    ELSE
      RatioChange = ( dInu_Ortho - RatioNew * dDnu ) / DnuOld
      IF ( PRESENT( UnitTensorOld_Option ) ) THEN
        UnitPressureOld = UnitTensorOld_Option
      ELSE
        CALL ComputeMinerboTensorFromRatio_Scalar( RatioOld, NormOld, UnitPressureOld )
      END IF
    END IF

    SquareChange = DOT_PRODUCT( RatioChange, RatioNew + RatioOld )
    NormChange   = Zero
    IF ( NormOld + NormNew > Zero ) NormChange = SquareChange / ( NormOld + NormNew )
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


END MODULE TwoMoment_ClosureModule
