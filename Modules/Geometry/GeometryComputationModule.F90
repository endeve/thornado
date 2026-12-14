MODULE GeometryComputationModule

  USE KindModule, ONLY: &
    DP, Zero, Half, One, SqrtTiny
  USE ProgramHeaderModule, ONLY: &
    nDOFX
  USE ReferenceElementModuleX, ONLY: &
    NodesLX_q
  USE ReferenceElementModuleX_Lagrange, ONLY: &
    LX_L2G
  USE MeshModule, ONLY: &
    MeshX_mod => MeshX, &
    MeshType, &
    BatchX3_Active, &
    BatchX3_xC0_1, &
    BatchX3_dX1, &
    BatchX3_xC0_2, &
    BatchX3_dX2
  USE GeometryFieldsModule, ONLY: &
    CoordinateSystem_mod => CoordinateSystem, &
    iGF_Phi_N, &
    iGF_h_1,      iGF_h_2,      iGF_h_3,      &
    iGF_Gm_dd_11, iGF_Gm_dd_22, iGF_Gm_dd_33, &
    iGF_Beta_1,   iGF_Beta_2,   iGF_Beta_3,   &
    iGF_SqrtGm, &
    iGF_Alpha, iGF_Psi, &
    iGF_K_dd_11, iGF_K_dd_12, iGF_K_dd_13, &
                 iGF_K_dd_22, iGF_K_dd_23, &
                              iGF_K_dd_33, &
    nGF
  USE LinearAlgebraModule, ONLY: &
    MatrixMatrixMultiply

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ComputeGeometryX
  PUBLIC :: ComputeGeometryX_FromScaleFactors
  PUBLIC :: ComputeGeometryX_SpatialMetric
  PUBLIC :: LapseFunction
  PUBLIC :: ConformalFactor


CONTAINS


  SUBROUTINE ComputeGeometryX &
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, &
      Mass_Option, MeshX_Option, CoordinateSystem_Option, DeviceResident_Option, &
      HostOnly_Option )

    INTEGER, INTENT(in)            :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(inout)        :: &
      G(:,iX_B1(1):,iX_B1(2):,iX_B1(3):,:)
    REAL(DP), INTENT(in), OPTIONAL :: &
      Mass_Option
    TYPE(MeshType), INTENT(in), OPTIONAL   :: &
      MeshX_Option(3)
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: &
      CoordinateSystem_Option
    LOGICAL, INTENT(in), OPTIONAL  :: &
      DeviceResident_Option
    LOGICAL, INTENT(in), OPTIONAL  :: &
      HostOnly_Option

    REAL(DP) :: Mass
    CHARACTER(24) :: CoordinateSystem
    LOGICAL :: DeviceResident, HostOnly

    DeviceResident = .FALSE.
    IF( PRESENT( DeviceResident_Option ) ) &
      DeviceResident = DeviceResident_Option

    HostOnly = .FALSE.
    IF( PRESENT( HostOnly_Option ) ) &
      HostOnly = HostOnly_Option

    IF( PRESENT( Mass_Option ) )THEN
      Mass = Mass_Option
    ELSE
      Mass = Zero
    END IF

    IF( PRESENT(CoordinateSystem_Option) )THEN

      IF( TRIM(CoordinateSystem_Option) == 'spherical' )THEN
        CoordinateSystem = 'SPHERICAL'
      ELSE IF( TRIM(CoordinateSystem_Option) == 'cylindrical' )THEN
        CoordinateSystem = 'CYLINDRICAL'
      ELSE IF( TRIM(CoordinateSystem_Option) == 'cartesian' )THEN
        CoordinateSystem = 'CARTESIAN'
      ELSE
        PRINT*, '[ComputeGeometryX] Invalid Coordinate System: ', &
                 CoordinateSystem_Option
      END IF

    ELSE
      CoordinateSystem = CoordinateSystem_mod
    END IF

    IF( .NOT. DeviceResident .AND. .NOT. HostOnly )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to: G )
#elif defined( THORNADO_OACC   )
      !$ACC ENTER DATA &
      !$ACC COPYIN(  G )
#endif
    END IF

    SELECT CASE ( TRIM( CoordinateSystem ) )

      CASE ( 'CARTESIAN' )

        IF( PRESENT( MeshX_Option ) )THEN
          CALL ComputeGeometryX_CARTESIAN &
                 ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX_Option, HostOnly )
        ELSE
          CALL ComputeGeometryX_CARTESIAN &
                 ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX_mod, HostOnly )
        END IF

      CASE ( 'SPHERICAL' )

        IF( PRESENT( MeshX_Option ) )THEN
          CALL ComputeGeometryX_SPHERICAL &
                 ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX_Option, .FALSE., HostOnly )
        ELSE
          CALL ComputeGeometryX_SPHERICAL &
                 ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX_mod, BatchX3_Active, HostOnly )
        END IF

      CASE ( 'CYLINDRICAL' )

        IF( PRESENT( MeshX_Option ) )THEN
          CALL ComputeGeometryX_CYLINDRICAL &
                 ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX_Option, .FALSE., HostOnly )
        ELSE
          CALL ComputeGeometryX_CYLINDRICAL &
                 ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX_mod, BatchX3_Active, HostOnly )
        END IF

      CASE DEFAULT

        WRITE(*,*)
        WRITE(*,'(A5,A27,A)') &
          '', 'Invalid Coordinate System: ', TRIM( CoordinateSystem )
        STOP

    END SELECT

    IF( .NOT. DeviceResident .AND. .NOT. HostOnly )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( from: G )
#elif defined( THORNADO_OACC   )
      !$ACC EXIT DATA &
      !$ACC COPYOUT(   G )
#endif
    END IF

  END SUBROUTINE ComputeGeometryX


  SUBROUTINE ComputeGeometryX_CARTESIAN &
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX, HostOnly )

    INTEGER, INTENT(in)     :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(inout) :: &
      G(:,iX_B1(1):,iX_B1(2):,iX_B1(3):,:)
    REAL(DP), INTENT(in)    :: &
      Mass
    TYPE(MeshType), INTENT(in) :: &
      MeshX(3)
    LOGICAL, INTENT(in)     :: &
      HostOnly

    INTEGER :: iX1, iX2, iX3, iNodeX
    INTEGER :: iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1

    iX1_B1 = iX_B1(1); iX1_E1 = iX_E1(1)
    iX2_B1 = iX_B1(2); iX2_E1 = iX_E1(2)
    iX3_B1 = iX_B1(3); iX3_E1 = iX_E1(3)

    IF ( HostOnly ) THEN
      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX
        G(iNodeX,iX1,iX2,iX3,iGF_Phi_N)    = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_h_1)      = One
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)      = One
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)      = One
        G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11) = One
        G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22) = One
        G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33) = One
        G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm)   = One
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha)    = One
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1)   = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2)   = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3)   = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)      = One
        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )
      END DO
      END DO
      END DO
      END DO
      RETURN
    END IF

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1 ) &
    !$ACC PRESENT( G )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iX3    = iX3_B1, iX3_E1
    DO iX2    = iX2_B1, iX2_E1
    DO iX1    = iX1_B1, iX1_E1
    DO iNodeX = 1     , nDOFX

      ! --- Initialize to flat spacetime ---

      G(iNodeX,iX1,iX2,iX3,iGF_Phi_N)    = Zero
      G(iNodeX,iX1,iX2,iX3,iGF_h_1)      = One
      G(iNodeX,iX1,iX2,iX3,iGF_h_2)      = One
      G(iNodeX,iX1,iX2,iX3,iGF_h_3)      = One
      G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11) = One
      G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22) = One
      G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33) = One
      G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm)   = One
      G(iNodeX,iX1,iX2,iX3,iGF_Alpha)    = One
      G(iNodeX,iX1,iX2,iX3,iGF_Beta_1)   = Zero
      G(iNodeX,iX1,iX2,iX3,iGF_Beta_2)   = Zero
      G(iNodeX,iX1,iX2,iX3,iGF_Beta_3)   = Zero
      G(iNodeX,iX1,iX2,iX3,iGF_Psi)      = One

      CALL ComputeGeometryX_SpatialMetric &
             ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
               G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
               G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
               G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
               G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
               G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
               G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

    END DO
    END DO
    END DO
    END DO

  END SUBROUTINE ComputeGeometryX_CARTESIAN


  SUBROUTINE ComputeGeometryX_SPHERICAL &
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX, UseBatchX3, HostOnly )

    INTEGER, INTENT(in)     :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(inout) :: &
      G(nDOFX,iX_B1(1):iX_E1(1),iX_B1(2):iX_E1(2),iX_B1(3):iX_E1(3),nGF)
    REAL(DP), INTENT(in)    :: &
      Mass
    TYPE(MeshType), INTENT(in) :: &
      MeshX(3)
    LOGICAL, INTENT(in)     :: &
      UseBatchX3, HostOnly

    INTEGER  :: iX1, iX2, iX3, iNodeX, jNodeX
    INTEGER  :: iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1
    REAL(DP) :: x1L_q, x2L_q, x1G_q, x2G_q
    REAL(DP) :: WeightL2G, Alpha_j, Psi_j, PsiSq_j
    REAL(DP) :: h1_G, h2_G, h3_G, Alpha_G, Psi_G
    REAL(DP) :: x1_C0, dx1, x2_C0, dx2, x1_C, x2_C
    REAL(DP) :: TolX1, TolX2
    LOGICAL  :: IsUniformMesh

    iX1_B1 = iX_B1(1); iX1_E1 = iX_E1(1)
    iX2_B1 = iX_B1(2); iX2_E1 = iX_E1(2)
    iX3_B1 = iX_B1(3); iX3_E1 = iX_E1(3)

    ASSOCIATE ( CenterX1 => MeshX(1) % Center, &
                CenterX2 => MeshX(2) % Center, &
                WidthX1  => MeshX(1) % Width, &
                WidthX2  => MeshX(2) % Width )

    ! Check mesh uniformity on host within roundoff (16 ULP) so uniform
    ! Flash-X AMR blocks evaluate cell centers/widths from 4 FIRSTPRIVATE
    ! scalars with zero GPU map/copy of CenterX/WidthX arrays.
    x1_C0 = CenterX1(iX1_B1)
    dx1   = WidthX1 (iX1_B1)
    x2_C0 = CenterX2(iX2_B1)
    dx2   = WidthX2 (iX2_B1)
    TolX1 = 16.0_DP * EPSILON( One ) * MAX( One, ABS( dx1 ) )
    TolX2 = 16.0_DP * EPSILON( One ) * MAX( One, ABS( dx2 ) )
    IsUniformMesh = ALL( ABS( WidthX1(iX1_B1:iX1_E1) - dx1 ) <= TolX1 ) &
              .AND. ALL( ABS( WidthX2(iX2_B1:iX2_E1) - dx2 ) <= TolX2 )
    IF ( IsUniformMesh ) THEN
      DO iX1 = iX1_B1, iX1_E1
        TolX1 = 16.0_DP * EPSILON( One ) &
                  * MAX( One, ABS( x1_C0 ), ABS( CenterX1(iX1) ), ABS( dx1 ) )
        IF ( ABS( CenterX1(iX1) - ( x1_C0 + REAL( iX1 - iX1_B1, DP ) * dx1 ) ) > TolX1 ) THEN
          IsUniformMesh = .FALSE.
          EXIT
        END IF
      END DO
    END IF
    IF ( IsUniformMesh ) THEN
      DO iX2 = iX2_B1, iX2_E1
        TolX2 = 16.0_DP * EPSILON( One ) &
                  * MAX( One, ABS( x2_C0 ), ABS( CenterX2(iX2) ), ABS( dx2 ) )
        IF ( ABS( CenterX2(iX2) - ( x2_C0 + REAL( iX2 - iX2_B1, DP ) * dx2 ) ) > TolX2 ) THEN
          IsUniformMesh = .FALSE.
          EXIT
        END IF
      END DO
    END IF

    ! Fused Lobatto evaluation + LX_L2G Lobatto-to-Gaussian contraction +
    ! spatial metric fill in a single kernel. Eliminates 5 temporary GPU
    ! buffers and 5 tiny (nDOFX x nDOFX) BLAS GEMM + stream_sync calls per
    ! geometry evaluation for any 1D/2D/3D nDOFX.
    IF ( HostOnly ) THEN

      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero

        DO jNodeX = 1, nDOFX

          x1L_q = NodesLX_q(1,jNodeX)
          x2L_q = NodesLX_q(2,jNodeX)

          x1G_q = CenterX1(iX1) + WidthX1(iX1) * x1L_q
          x2G_q = CenterX2(iX2) + WidthX2(iX2) * x2L_q

          Alpha_j   = LapseFunction  ( x1G_q, Mass )
          Psi_j     = ConformalFactor( x1G_q, Mass )
          PsiSq_j   = Psi_j * Psi_j
          WeightL2G = LX_L2G(iNodeX,jNodeX)

          h1_G    = h1_G    + WeightL2G * PsiSq_j
          h2_G    = h2_G    + WeightL2G * ( PsiSq_j * x1G_q )
          h3_G    = h3_G    + WeightL2G * ( PsiSq_j * x1G_q * SIN( x2G_q ) )
          Alpha_G = Alpha_G + WeightL2G * Alpha_j
          Psi_G   = Psi_G   + WeightL2G * Psi_j

        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_11) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_12) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_13) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_22) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_23) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_33) = Zero

      END DO
      END DO
      END DO
      END DO

    ELSE IF ( UseBatchX3 ) THEN

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x2L_q, x1_C, x2_C, dx1, dx2, x1G_q, x2G_q, WeightL2G, &
      !$OMP          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$OMP FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, Mass )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
      !$ACC PRIVATE( jNodeX, x1L_q, x2L_q, x1_C, x2_C, dx1, dx2, x1G_q, x2G_q, WeightL2G, &
      !$ACC          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$ACC FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, Mass ) &
      !$ACC PRESENT( BatchX3_xC0_1, BatchX3_dX1, BatchX3_xC0_2, BatchX3_dX2, &
      !$ACC          NodesLX_q, LX_L2G, G )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x2L_q, x1_C, x2_C, dx1, dx2, x1G_q, x2G_q, WeightL2G, &
      !$OMP          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G )
#endif
      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        dx1  = BatchX3_dX1(iX3)
        dx2  = BatchX3_dX2(iX3)
        x1_C = BatchX3_xC0_1(iX3) + REAL( iX1 - iX1_B1, DP ) * dx1
        x2_C = BatchX3_xC0_2(iX3) + REAL( iX2 - iX2_B1, DP ) * dx2

        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero

        DO jNodeX = 1, nDOFX

          x1L_q = NodesLX_q(1,jNodeX)
          x2L_q = NodesLX_q(2,jNodeX)

          x1G_q = x1_C + dx1 * x1L_q
          x2G_q = x2_C + dx2 * x2L_q

          Alpha_j   = LapseFunction  ( x1G_q, Mass )
          Psi_j     = ConformalFactor( x1G_q, Mass )
          PsiSq_j   = Psi_j * Psi_j
          WeightL2G = LX_L2G(iNodeX,jNodeX)

          h1_G    = h1_G    + WeightL2G * PsiSq_j
          h2_G    = h2_G    + WeightL2G * ( PsiSq_j * x1G_q )
          h3_G    = h3_G    + WeightL2G * ( PsiSq_j * x1G_q * SIN( x2G_q ) )
          Alpha_G = Alpha_G + WeightL2G * Alpha_j
          Psi_G   = Psi_G   + WeightL2G * Psi_j

        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_11) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_12) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_13) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_22) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_23) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_33) = Zero

      END DO
      END DO
      END DO
      END DO

    ELSE IF ( IsUniformMesh ) THEN

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x2L_q, x1_C, x2_C, x1G_q, x2G_q, WeightL2G, &
      !$OMP          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$OMP FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, &
      !$OMP               Mass, x1_C0, dx1, x2_C0, dx2 )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
      !$ACC PRIVATE( jNodeX, x1L_q, x2L_q, x1_C, x2_C, x1G_q, x2G_q, WeightL2G, &
      !$ACC          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$ACC FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, &
      !$ACC               Mass, x1_C0, dx1, x2_C0, dx2 ) &
      !$ACC PRESENT( NodesLX_q, LX_L2G, G )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x2L_q, x1_C, x2_C, x1G_q, x2G_q, WeightL2G, &
      !$OMP          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G )
#endif
      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        x1_C = x1_C0 + REAL( iX1 - iX1_B1, DP ) * dx1
        x2_C = x2_C0 + REAL( iX2 - iX2_B1, DP ) * dx2

        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero

        DO jNodeX = 1, nDOFX

          x1L_q = NodesLX_q(1,jNodeX)
          x2L_q = NodesLX_q(2,jNodeX)

          x1G_q = x1_C + dx1 * x1L_q
          x2G_q = x2_C + dx2 * x2L_q

          Alpha_j   = LapseFunction  ( x1G_q, Mass )
          Psi_j     = ConformalFactor( x1G_q, Mass )
          PsiSq_j   = Psi_j * Psi_j
          WeightL2G = LX_L2G(iNodeX,jNodeX)

          h1_G    = h1_G    + WeightL2G * PsiSq_j
          h2_G    = h2_G    + WeightL2G * ( PsiSq_j * x1G_q )
          h3_G    = h3_G    + WeightL2G * ( PsiSq_j * x1G_q * SIN( x2G_q ) )
          Alpha_G = Alpha_G + WeightL2G * Alpha_j
          Psi_G   = Psi_G   + WeightL2G * Psi_j

        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_11) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_12) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_13) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_22) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_23) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_33) = Zero

      END DO
      END DO
      END DO
      END DO

    ELSE

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to: CenterX1, CenterX2, WidthX1, WidthX2 )
#elif defined( THORNADO_OACC   )
      !$ACC ENTER DATA &
      !$ACC COPYIN( CenterX1, CenterX2, WidthX1, WidthX2 )
#endif

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x2L_q, x1G_q, x2G_q, WeightL2G, &
      !$OMP          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$OMP FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, Mass )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
      !$ACC PRIVATE( jNodeX, x1L_q, x2L_q, x1G_q, x2G_q, WeightL2G, &
      !$ACC          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$ACC FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, Mass ) &
      !$ACC PRESENT( CenterX1, CenterX2, WidthX1, WidthX2, NodesLX_q, LX_L2G, G )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x2L_q, x1G_q, x2G_q, WeightL2G, &
      !$OMP          Alpha_j, Psi_j, PsiSq_j, h1_G, h2_G, h3_G, Alpha_G, Psi_G )
#endif
      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero

        DO jNodeX = 1, nDOFX

          x1L_q = NodesLX_q(1,jNodeX)
          x2L_q = NodesLX_q(2,jNodeX)

          x1G_q = CenterX1(iX1) + WidthX1(iX1) * x1L_q
          x2G_q = CenterX2(iX2) + WidthX2(iX2) * x2L_q

          Alpha_j   = LapseFunction  ( x1G_q, Mass )
          Psi_j     = ConformalFactor( x1G_q, Mass )
          PsiSq_j   = Psi_j * Psi_j
          WeightL2G = LX_L2G(iNodeX,jNodeX)

          h1_G    = h1_G    + WeightL2G * PsiSq_j
          h2_G    = h2_G    + WeightL2G * ( PsiSq_j * x1G_q )
          h3_G    = h3_G    + WeightL2G * ( PsiSq_j * x1G_q * SIN( x2G_q ) )
          Alpha_G = Alpha_G + WeightL2G * Alpha_j
          Psi_G   = Psi_G   + WeightL2G * Psi_j

        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3)  = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_11) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_12) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_13) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_22) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_23) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_K_dd_33) = Zero

      END DO
      END DO
      END DO
      END DO

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: CenterX1, CenterX2, WidthX1, WidthX2 )
#elif defined( THORNADO_OACC   )
      !$ACC EXIT DATA &
      !$ACC DELETE( CenterX1, CenterX2, WidthX1, WidthX2 )
#endif

    END IF

    END ASSOCIATE

  END SUBROUTINE ComputeGeometryX_SPHERICAL


  SUBROUTINE ComputeGeometryX_CYLINDRICAL &
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, Mass, MeshX, UseBatchX3, HostOnly )

    INTEGER, INTENT(in)     :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(inout) :: &
      G(nDOFX,iX_B1(1):iX_E1(1),iX_B1(2):iX_E1(2),iX_B1(3):iX_E1(3),nGF)
    REAL(DP), INTENT(in)    :: &
      Mass
    TYPE(MeshType), INTENT(in) :: &
      MeshX(3)
    LOGICAL, INTENT(in)     :: &
      UseBatchX3, HostOnly

    INTEGER  :: iX1, iX2, iX3, iNodeX, jNodeX
    INTEGER  :: iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1
    REAL(DP) :: x1L_q, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G
    REAL(DP) :: x1_C0, dx1, x1_C, TolX1
    LOGICAL  :: IsUniformMesh

    iX1_B1 = iX_B1(1); iX1_E1 = iX_E1(1)
    iX2_B1 = iX_B1(2); iX2_E1 = iX_E1(2)
    iX3_B1 = iX_B1(3); iX3_E1 = iX_E1(3)

    ASSOCIATE ( CenterX1 => MeshX(1) % Center, &
                WidthX1  => MeshX(1) % Width )

    x1_C0 = CenterX1(iX1_B1)
    dx1   = WidthX1 (iX1_B1)
    TolX1 = 16.0_DP * EPSILON( One ) * MAX( One, ABS( dx1 ) )
    IsUniformMesh = ALL( ABS( WidthX1(iX1_B1:iX1_E1) - dx1 ) <= TolX1 )
    IF ( IsUniformMesh ) THEN
      DO iX1 = iX1_B1, iX1_E1
        TolX1 = 16.0_DP * EPSILON( One ) &
                  * MAX( One, ABS( x1_C0 ), ABS( CenterX1(iX1) ), ABS( dx1 ) )
        IF ( ABS( CenterX1(iX1) - ( x1_C0 + REAL( iX1 - iX1_B1, DP ) * dx1 ) ) > TolX1 ) THEN
          IsUniformMesh = .FALSE.
          EXIT
        END IF
      END DO
    END IF

    IF ( HostOnly ) THEN

      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero
        DO jNodeX = 1, nDOFX
          x1L_q     = NodesLX_q(1,jNodeX)
          x1G_q     = CenterX1(iX1) + WidthX1(iX1) * x1L_q
          WeightL2G = LX_L2G(iNodeX,jNodeX)
          h1_G      = h1_G    + WeightL2G
          h2_G      = h2_G    + WeightL2G
          h3_G      = h3_G    + WeightL2G * x1G_q
          Alpha_G   = Alpha_G + WeightL2G
          Psi_G     = Psi_G   + WeightL2G
        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3) = Zero

      END DO
      END DO
      END DO
      END DO

    ELSE IF ( UseBatchX3 ) THEN

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x1_C, dx1, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$OMP FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1 )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
      !$ACC PRIVATE( jNodeX, x1L_q, x1_C, dx1, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$ACC FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1 ) &
      !$ACC PRESENT( BatchX3_xC0_1, BatchX3_dX1, NodesLX_q, LX_L2G, G )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x1_C, dx1, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G )
#endif
      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        dx1     = BatchX3_dX1(iX3)
        x1_C    = BatchX3_xC0_1(iX3) + REAL( iX1 - iX1_B1, DP ) * dx1
        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero
        DO jNodeX = 1, nDOFX
          x1L_q     = NodesLX_q(1,jNodeX)
          x1G_q     = x1_C + dx1 * x1L_q
          WeightL2G = LX_L2G(iNodeX,jNodeX)
          h1_G      = h1_G    + WeightL2G
          h2_G      = h2_G    + WeightL2G
          h3_G      = h3_G    + WeightL2G * x1G_q
          Alpha_G   = Alpha_G + WeightL2G
          Psi_G     = Psi_G   + WeightL2G
        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3) = Zero

      END DO
      END DO
      END DO
      END DO

    ELSE IF ( IsUniformMesh ) THEN

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x1_C, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$OMP FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, x1_C0, dx1 )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
      !$ACC PRIVATE( jNodeX, x1L_q, x1_C, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$ACC FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1, x1_C0, dx1 ) &
      !$ACC PRESENT( NodesLX_q, LX_L2G, G )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x1_C, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G )
#endif
      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        x1_C    = x1_C0 + REAL( iX1 - iX1_B1, DP ) * dx1
        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero
        DO jNodeX = 1, nDOFX
          x1L_q     = NodesLX_q(1,jNodeX)
          x1G_q     = x1_C + dx1 * x1L_q
          WeightL2G = LX_L2G(iNodeX,jNodeX)
          h1_G      = h1_G    + WeightL2G
          h2_G      = h2_G    + WeightL2G
          h3_G      = h3_G    + WeightL2G * x1G_q
          Alpha_G   = Alpha_G + WeightL2G
          Psi_G     = Psi_G   + WeightL2G
        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3) = Zero

      END DO
      END DO
      END DO
      END DO

    ELSE

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to: CenterX1, WidthX1 )
#elif defined( THORNADO_OACC   )
      !$ACC ENTER DATA &
      !$ACC COPYIN( CenterX1, WidthX1 )
#endif

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$OMP FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1 )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
      !$ACC PRIVATE( jNodeX, x1L_q, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G ) &
      !$ACC FIRSTPRIVATE( iX1_B1, iX1_E1, iX2_B1, iX2_E1, iX3_B1, iX3_E1 ) &
      !$ACC PRESENT( CenterX1, WidthX1, NodesLX_q, LX_L2G, G )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(4) &
      !$OMP PRIVATE( jNodeX, x1L_q, x1G_q, WeightL2G, h1_G, h2_G, h3_G, Alpha_G, Psi_G )
#endif
      DO iX3    = iX3_B1, iX3_E1
      DO iX2    = iX2_B1, iX2_E1
      DO iX1    = iX1_B1, iX1_E1
      DO iNodeX = 1     , nDOFX

        h1_G    = Zero
        h2_G    = Zero
        h3_G    = Zero
        Alpha_G = Zero
        Psi_G   = Zero
        DO jNodeX = 1, nDOFX
          x1L_q     = NodesLX_q(1,jNodeX)
          x1G_q     = CenterX1(iX1) + WidthX1(iX1) * x1L_q
          WeightL2G = LX_L2G(iNodeX,jNodeX)
          h1_G      = h1_G    + WeightL2G
          h2_G      = h2_G    + WeightL2G
          h3_G      = h3_G    + WeightL2G * x1G_q
          Alpha_G   = Alpha_G + WeightL2G
          Psi_G     = Psi_G   + WeightL2G
        END DO

        G(iNodeX,iX1,iX2,iX3,iGF_h_1)   = h1_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_2)   = h2_G
        G(iNodeX,iX1,iX2,iX3,iGF_h_3)   = h3_G
        G(iNodeX,iX1,iX2,iX3,iGF_Alpha) = Alpha_G
        G(iNodeX,iX1,iX2,iX3,iGF_Psi)   = Psi_G

        CALL ComputeGeometryX_SpatialMetric &
               ( G(iNodeX,iX1,iX2,iX3,iGF_h_1), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_2), &
                 G(iNodeX,iX1,iX2,iX3,iGF_h_3), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_11), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_22), &
                 G(iNodeX,iX1,iX2,iX3,iGF_Gm_dd_33), &
                 G(iNodeX,iX1,iX2,iX3,iGF_SqrtGm) )

        G(iNodeX,iX1,iX2,iX3,iGF_Beta_1) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_2) = Zero
        G(iNodeX,iX1,iX2,iX3,iGF_Beta_3) = Zero

      END DO
      END DO
      END DO
      END DO

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: CenterX1, WidthX1 )
#elif defined( THORNADO_OACC   )
      !$ACC EXIT DATA &
      !$ACC DELETE( CenterX1, WidthX1 )
#endif

    END IF

    END ASSOCIATE

  END SUBROUTINE ComputeGeometryX_CYLINDRICAL


  SUBROUTINE ComputeGeometryX_SpatialMetric &
      ( h_1, h_2, h_3, Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: h_1, h_2, h_3
    REAL(DP), INTENT(out) :: Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm

    Gm_dd_11 = MAX( h_1**2, SqrtTiny )
    Gm_dd_22 = MAX( h_2**2, SqrtTiny )
    Gm_dd_33 = MAX( h_3**2, SqrtTiny )

    SqrtGm = SQRT( Gm_dd_11 * Gm_dd_22 * Gm_dd_33 )

  END SUBROUTINE ComputeGeometryX_SpatialMetric


  SUBROUTINE ComputeGeometryX_FromScaleFactors( G )
#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(inout) :: G(1:,1:)

    G(:,iGF_Gm_dd_11) = MAX( G(:,iGF_h_1)**2, SqrtTiny )
    G(:,iGF_Gm_dd_22) = MAX( G(:,iGF_h_2)**2, SqrtTiny )
    G(:,iGF_Gm_dd_33) = MAX( G(:,iGF_h_3)**2, SqrtTiny )

    G(:,iGF_SqrtGm) = G(:,iGF_h_1) * G(:,iGF_h_2) * G(:,iGF_h_3)

  END SUBROUTINE ComputeGeometryX_FromScaleFactors


  PURE REAL(DP) FUNCTION LapseFunction( R, M )
#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: R, M

    ! --- Schwarzschild Metric in Isotropic Coordinates ---

    LapseFunction = ABS( ( MAX( ABS( R ), SqrtTiny ) - Half * M ) &
                       / ( MAX( ABS( R ), SqrtTiny ) + Half * M ) )

    RETURN
  END FUNCTION LapseFunction


  PURE REAL(DP) FUNCTION ConformalFactor( R, M )
#if   defined( THORNADO_OMP_OL )
    !$OMP DECLARE TARGET
#elif defined( THORNADO_OACC   )
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: R, M

    ! --- Schwarzschild Metric in Isotropic Coordinates ---

    ConformalFactor = One + Half * M / MAX( ABS( R ), SqrtTiny )

    RETURN
  END FUNCTION ConformalFactor


END MODULE GeometryComputationModule
