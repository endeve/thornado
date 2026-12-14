MODULE TwoMoment_MeshRefinementModule

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two
  USE ProgramHeaderModule, ONLY: &
    nDOFX, nDimsX, nNodes
  USE QuadratureModule, ONLY: &
    GetQuadrature
  USE PolynomialBasisModule_Lagrange, ONLY: &
    IndLX_Q, L_X1, L_X2, L_X3
  USE GeometryFieldsModule, ONLY: &
    nGF, iGF_h_1, iGF_h_2, iGF_h_3
  USE GeometryFieldsModule, ONLY: &
    CoordinateSystem_mod => CoordinateSystem
  USE GeometryComputationModule, ONLY: &
    ComputeGeometryX_SpatialMetric
  USE LinearAlgebraModule, ONLY: &
    MatrixMatrixMultiply, &
    MatrixMatrixMultiplyBatched, &
    LinearSolveBatched

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: InitializeMeshRefinement_TwoMoment
  PUBLIC :: FinalizeMeshRefinement_TwoMoment
  PUBLIC :: RefineX_TwoMoment
  PUBLIC :: RefineX_TwoMoment_SIMPLE
  PUBLIC :: RefineX_TwoMoment_CURVILINEAR
  PUBLIC :: CoarsenX_TwoMoment
  PUBLIC :: CoarsenX_TwoMoment_SIMPLE
  PUBLIC :: CoarsenX_TwoMoment_CURVILINEAR

  INTEGER  :: nFine, nFineX(3)
  REAL(DP), PUBLIC :: VolumeRatio

  INTEGER :: nQuadX(3), nQ, nQuad

  LOGICAL :: UseSimpleMeshRefinement

  REAL(DP), ALLOCATABLE, PUBLIC :: RestrictionMatrixSimple (:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: ProlongationMatrixSimple(:,:,:)

  REAL(DP), ALLOCATABLE, PUBLIC :: RestrictionTensor0    (:,:,:,:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: ProlongationTensor0   (:,:,:,:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: MassTensorRestriction (:,:,:,:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: MassTensorProlongation(:,:,:,:,:)

  ! Persistent GPU-mapped scratch workspaces for curvilinear refinement and
  ! coarsening (grown on demand by nCrse = PRODUCT(nX_Crse), reused across
  ! arbitrary 1D/2D/3D guard-cell and full-block AMR calls).
  INTEGER :: Refine_CapCrse  = 0
  INTEGER :: Refine_CapVar   = 0
  REAL(DP), ALLOCATABLE :: Refine_ProlongationMatrix(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Refine_MassMatrix        (:,:,:,:)
  INTEGER,  ALLOCATABLE :: Refine_IPIV              (:,:,:)
  INTEGER,  ALLOCATABLE :: Refine_INFO              (:,:)
  REAL(DP), ALLOCATABLE :: Refine_RHS               (:,:,:,:)

  INTEGER :: Coarsen_CapCrse = 0
  REAL(DP), ALLOCATABLE :: Coarsen_RestrictionMatrix(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Coarsen_MassMatrix       (:,:,:)
  INTEGER,  ALLOCATABLE :: Coarsen_IPIV             (:,:)
  INTEGER,  ALLOCATABLE :: Coarsen_INFO             (:)

  INTERFACE RefineX_TwoMoment
    MODULE PROCEDURE RefineX_TwoMoment_SIMPLE
    MODULE PROCEDURE RefineX_TwoMoment_CURVILINEAR
  END INTERFACE RefineX_TwoMoment

  INTERFACE CoarsenX_TwoMoment
    MODULE PROCEDURE CoarsenX_TwoMoment_SIMPLE
    MODULE PROCEDURE CoarsenX_TwoMoment_CURVILINEAR
  END INTERFACE CoarsenX_TwoMoment

CONTAINS


  SUBROUTINE InitializeMeshRefinement_TwoMoment &
    ( CoordinateSystem_Option, &
      UseSimpleMeshRefinement_Option, &
      Verbose_Option )

    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: &
      CoordinateSystem_Option
    LOGICAL, INTENT(in), OPTIONAL :: UseSimpleMeshRefinement_Option
    LOGICAL, INTENT(in), OPTIONAL :: Verbose_Option

    LOGICAL :: Verbose

    INTEGER :: i, j, k
    INTEGER :: iFineX, iFineX1, iFineX2, iFineX3
    INTEGER :: iNodeX, jNodeX, kNodeX, lNodeX, mNodeX

    INTEGER :: iQuadX1, iQuadX2, iQuadX3
    REAL(DP), ALLOCATABLE :: QuadX1(:), QuadX2(:), QuadX3(:)
    REAL(DP), ALLOCATABLE :: QuadX1_Crse(:), QuadX2_Crse(:), QuadX3_Crse(:)
    REAL(DP), ALLOCATABLE :: WeightsX1(:), WeightsX2(:), WeightsX3(:)

    REAL(DP) :: FineXC_Crse(3), dFineX_Crse(3)
    CHARACTER(24) :: CoordinateSystem

    IF( PRESENT( Verbose_Option ) )THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .FALSE.
    END IF

    CoordinateSystem = CoordinateSystem_mod
    IF( PRESENT( CoordinateSystem_Option ) ) &
      CoordinateSystem = TRIM( CoordinateSystem_Option )

    SELECT CASE ( TRIM( CoordinateSystem ) )
    CASE ( 'CARTESIAN' )
      nQuad = nNodes
      UseSimpleMeshRefinement = .TRUE.
    CASE ( 'CYLINDRICAL' )
      nQuad = nNodes
      UseSimpleMeshRefinement = .FALSE.
    CASE ( 'SPHERICAL' )
      nQuad = nNodes + 1
      UseSimpleMeshRefinement = .FALSE.
    CASE DEFAULT
      nQuad = nNodes
      UseSimpleMeshRefinement = .FALSE.
    END SELECT

    IF ( PRESENT( UseSimpleMeshRefinement_Option ) ) THEN
      UseSimpleMeshRefinement = UseSimpleMeshRefinement_Option
      IF ( UseSimpleMeshRefinement ) nQuad = nNodes
    END IF

    nQuadX      = 1
    nFineX      = 1
    VolumeRatio = One
    DO i = 1, nDimsX

      ! --- Number of quadrature points for integral
      nQuadX(i)  = nQuad

      ! --- Refinement Factor of 2 Assumed:
      nFineX(i)   = 2
      VolumeRatio = VolumeRatio / Two

    END DO
    nFine = PRODUCT( nFineX )
    nQ    = PRODUCT( nQuadX )

    IF ( UseSimpleMeshRefinement ) THEN
      CALL CreateMeshRefinement_TwoMoment_SIMPLE
    ELSE
      CALL CreateMeshRefinement_TwoMoment_CURVILINEAR
    END IF

    IF( Verbose )THEN

      WRITE(*,*)
      WRITE(*,'(A)') '  INFO: MeshRefinement_TwoMoment:'
      WRITE(*,'(A)') '  -------------------------------'
      WRITE(*,*)
      WRITE(*,'(A5,A32,L1)') &
        '', 'UseSimpleMeshRefinement: ', UseSimpleMeshRefinement
      WRITE(*,*)
      WRITE(*,'(A5,A36)') &
        '', 'Quadrature Points'
      WRITE(*,*)
      WRITE(*,'(A7,A9,I2.2)') &
        '', 'nQuad = ', nQuad
      WRITE(*,*)
      DO i = 1, nDimsX
        WRITE(*,'(A9,A4,I1,A10,I1,A4,I2.2)') &
          '', 'i = ', i, ', nQuadX(', i, ') = ', nQuadX(i)
      END DO
      WRITE(*,*)
      WRITE(*,'(A7,A9,I2.2)') &
        '', 'nFine = ', nFine
      WRITE(*,*)
      DO i = 1, nDimsX
        WRITE(*,'(A9,A4,I1,A10,I1,A4,I2.2)') &
          '', 'i = ', i, ', nFineX(', i, ') = ', nFineX(i)
      END DO
      WRITE(*,*)

    END IF

  END SUBROUTINE InitializeMeshRefinement_TwoMoment


  SUBROUTINE CreateMeshRefinement_TwoMoment_SIMPLE

    INTEGER :: i, j, k
    INTEGER :: iFineX, iFineX1, iFineX2, iFineX3
    INTEGER :: iNodeX, jNodeX, kNodeX, lNodeX, mNodeX

    INTEGER :: iQuad, iQuadX1, iQuadX2, iQuadX3
    REAL(DP), ALLOCATABLE :: QuadX1(:), QuadX2(:), QuadX3(:)
    REAL(DP), ALLOCATABLE :: QuadX1_Crse(:), QuadX2_Crse(:), QuadX3_Crse(:)
    REAL(DP), ALLOCATABLE :: WeightsX1(:), WeightsX2(:), WeightsX3(:), WeightsX_Q(:)

    REAL(DP) :: FineXC_Crse(3), dFineX_Crse(3)

    ALLOCATE( RestrictionMatrixSimple (nDOFX,nDOFX,nFine) )
    ALLOCATE( ProlongationMatrixSimple(nDOFX,nFine,nDOFX) )

    ProlongationMatrixSimple = 0.0_DP
    RestrictionMatrixSimple  = 0.0_DP

    ALLOCATE( QuadX1(nQuadX(1)) )
    ALLOCATE( QuadX2(nQuadX(2)) )
    ALLOCATE( QuadX3(nQuadX(3)) )

    ALLOCATE( WeightsX1(nQuadX(1)) )
    ALLOCATE( WeightsX2(nQuadX(2)) )
    ALLOCATE( WeightsX3(nQuadX(3)) )

    CALL GetQuadrature( nQuadX(1), QuadX1, WeightsX1 )
    CALL GetQuadrature( nQuadX(2), QuadX2, WeightsX2 )
    CALL GetQuadrature( nQuadX(3), QuadX3, WeightsX3 )

    ALLOCATE( WeightsX_Q(nQ) )

    DO iQuadX3 = 1, nQuadX(3)
    DO iQuadX2 = 1, nQuadX(2)
    DO iQuadX1 = 1, nQuadX(1)

      iQuad = (iQuadX3-1)*nQuadX(1)*nQuadX(2) &
            + (iQuadX2-1)*nQuadX(1) &
            +  iQuadX1

      WeightsX_Q(iQuad) &
        = WeightsX1(iQuadX1) * WeightsX2(iQuadX2) * WeightsX3(iQuadX3)

    END DO
    END DO
    END DO

    ALLOCATE( QuadX1_Crse(nQuadX(1)) )
    ALLOCATE( QuadX2_Crse(nQuadX(2)) )
    ALLOCATE( QuadX3_Crse(nQuadX(3)) )

    ! --- Fine element width in coarse element reference coordinates ---

    dFineX_Crse = One / DBLE( nFineX )

    ! --- Loop over fine elements comprising coarse element

    DO iFineX3 = 1, nFineX(3)
    DO iFineX2 = 1, nFineX(2)
    DO iFineX1 = 1, nFineX(1)

      iFineX = (iFineX3-1)*nFineX(1)*nFineX(2) &
             + (iFineX2-1)*nFineX(1) &
             +  iFineX1

      ! --- Fine element center in coarse element reference coordinates ---

      FineXC_Crse(1) = - Half + dFineX_Crse(1) * ( DBLE(iFineX1) - Half )
      FineXC_Crse(2) = - Half + dFineX_Crse(2) * ( DBLE(iFineX2) - Half )
      FineXC_Crse(3) = - Half + dFineX_Crse(3) * ( DBLE(iFineX3) - Half )

      ! --- Fine element quadrature points in coarse element reference coordinates ---

      QuadX1_Crse = FineXC_Crse(1) + dFineX_Crse(1) * QuadX1
      QuadX2_Crse = FineXC_Crse(2) + dFineX_Crse(2) * QuadX2
      QuadX3_Crse = FineXC_Crse(3) + dFineX_Crse(3) * QuadX3

      DO jNodeX = 1, nDOFX
      DO iNodeX = 1, nDOFX

        DO iQuadX3 = 1, nQuadX(3)
        DO iQuadX2 = 1, nQuadX(2)
        DO iQuadX1 = 1, nQuadX(1)

          ProlongationMatrixSimple(iNodeX,iFineX,jNodeX) &
            = ProlongationMatrixSimple(iNodeX,iFineX,jNodeX) &
                + WeightsX1(iQuadX1) * WeightsX2(iQuadX2) * WeightsX3(iQuadX3) &
                  * L_X1(IndLX_Q(1,iNodeX)) % P( QuadX1     (iQuadX1) ) &
                  * L_X2(IndLX_Q(2,iNodeX)) % P( QuadX2     (iQuadX2) ) &
                  * L_X3(IndLX_Q(3,iNodeX)) % P( QuadX3     (iQuadX3) ) &
                  * L_X1(IndLX_Q(1,jNodeX)) % P( QuadX1_Crse(iQuadX1) ) &
                  * L_X2(IndLX_Q(2,jNodeX)) % P( QuadX2_Crse(iQuadX2) ) &
                  * L_X3(IndLX_Q(3,jNodeX)) % P( QuadX3_Crse(iQuadX3) )

        END DO
        END DO
        END DO

        RestrictionMatrixSimple(jNodeX,iNodeX,iFineX) &
          = ProlongationMatrixSimple(iNodeX,iFineX,jNodeX)

        ProlongationMatrixSimple(iNodeX,iFineX,jNodeX) &
          = ProlongationMatrixSimple(iNodeX,iFineX,jNodeX) &
              / WeightsX_Q(iNodeX)

        RestrictionMatrixSimple(jNodeX,iNodeX,iFineX) &
          = RestrictionMatrixSimple(jNodeX,iNodeX,iFineX) &
              / WeightsX_Q(jNodeX)

      END DO
      END DO

    END DO
    END DO
    END DO

    DEALLOCATE( QuadX1 )
    DEALLOCATE( QuadX2 )
    DEALLOCATE( QuadX3 )

    DEALLOCATE( WeightsX1 )
    DEALLOCATE( WeightsX2 )
    DEALLOCATE( WeightsX3 )

    DEALLOCATE( WeightsX_Q )

    DEALLOCATE( QuadX1_Crse )
    DEALLOCATE( QuadX2_Crse )
    DEALLOCATE( QuadX3_Crse )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: RestrictionMatrixSimple, ProlongationMatrixSimple )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN(  RestrictionMatrixSimple, ProlongationMatrixSimple )
#endif

  END SUBROUTINE CreateMeshRefinement_TwoMoment_SIMPLE


  SUBROUTINE CreateMeshRefinement_TwoMoment_CURVILINEAR

    INTEGER :: i, j, k
    INTEGER :: iFineX, iFineX1, iFineX2, iFineX3
    INTEGER :: iNodeX, jNodeX, kNodeX, lNodeX, mNodeX

    INTEGER :: iQuadX1, iQuadX2, iQuadX3
    REAL(DP), ALLOCATABLE :: QuadX1(:), QuadX2(:), QuadX3(:)
    REAL(DP), ALLOCATABLE :: QuadX1_Crse(:), QuadX2_Crse(:), QuadX3_Crse(:)
    REAL(DP), ALLOCATABLE :: WeightsX1(:), WeightsX2(:), WeightsX3(:)

    REAL(DP) :: FineXC_Crse(3), dFineX_Crse(3)

    ALLOCATE( RestrictionTensor0    (nDOFX,nDOFX,nDOFX,nDOFX,nDOFX,nFine) )
    ALLOCATE( ProlongationTensor0   (nDOFX,nDOFX,nDOFX,nDOFX,nDOFX,nFine) )
    ALLOCATE( MassTensorRestriction (nDOFX,nDOFX,nDOFX,nFine,nDOFX,nDOFX) )
    ALLOCATE( MassTensorProlongation(nDOFX,nDOFX,nDOFX,nDOFX,nDOFX) )

    ALLOCATE( QuadX1(nQuadX(1)) )
    ALLOCATE( QuadX2(nQuadX(2)) )
    ALLOCATE( QuadX3(nQuadX(3)) )

    ALLOCATE( WeightsX1(nQuadX(1)) )
    ALLOCATE( WeightsX2(nQuadX(2)) )
    ALLOCATE( WeightsX3(nQuadX(3)) )

    CALL GetQuadrature( nQuadX(1), QuadX1, WeightsX1 )
    CALL GetQuadrature( nQuadX(2), QuadX2, WeightsX2 )
    CALL GetQuadrature( nQuadX(3), QuadX3, WeightsX3 )

    ALLOCATE( QuadX1_Crse(nQuadX(1)) )
    ALLOCATE( QuadX2_Crse(nQuadX(2)) )
    ALLOCATE( QuadX3_Crse(nQuadX(3)) )

    MassTensorRestriction  = 0.0_DP
    MassTensorProlongation = 0.0_DP
    ProlongationTensor0    = 0.0_DP
    RestrictionTensor0     = 0.0_DP

    ! --- Fine element width in coarse element reference coordinates ---

    dFineX_Crse = One / DBLE( nFineX )

    ! --- Loop over fine elements comprising coarse element

    DO iFineX3 = 1, nFineX(3)
    DO iFineX2 = 1, nFineX(2)
    DO iFineX1 = 1, nFineX(1)

      iFineX = (iFineX3-1)*nFineX(1)*nFineX(2) &
             + (iFineX2-1)*nFineX(1) &
             +  iFineX1

      ! --- Fine element center in coarse element reference coordinates ---

      FineXC_Crse(1) = - Half + dFineX_Crse(1) * ( DBLE(iFineX1) - Half )
      FineXC_Crse(2) = - Half + dFineX_Crse(2) * ( DBLE(iFineX2) - Half )
      FineXC_Crse(3) = - Half + dFineX_Crse(3) * ( DBLE(iFineX3) - Half )

      ! --- Fine element quadrature points in coarse element reference coordinates ---

      QuadX1_Crse = FineXC_Crse(1) + dFineX_Crse(1) * QuadX1
      QuadX2_Crse = FineXC_Crse(2) + dFineX_Crse(2) * QuadX2
      QuadX3_Crse = FineXC_Crse(3) + dFineX_Crse(3) * QuadX3

      DO jNodeX = 1, nDOFX
      DO iNodeX = 1, nDOFX

        DO mNodeX = 1, nDOFX
        DO lNodeX = 1, nDOFX
        DO kNodeX = 1, nDOFX

          DO iQuadX3 = 1, nQuadX(3)
          DO iQuadX2 = 1, nQuadX(2)
          DO iQuadX1 = 1, nQuadX(1)

            ProlongationTensor0(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX,iFineX) &
              = ProlongationTensor0(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX,iFineX) &
                  + WeightsX1(iQuadX1) * WeightsX2(iQuadX2) * WeightsX3(iQuadX3) &
                    * L_X1(IndLX_Q(1,iNodeX)) % P( QuadX1     (iQuadX1) ) &
                    * L_X2(IndLX_Q(2,iNodeX)) % P( QuadX2     (iQuadX2) ) &
                    * L_X3(IndLX_Q(3,iNodeX)) % P( QuadX3     (iQuadX3) ) &
                    * L_X1(IndLX_Q(1,jNodeX)) % P( QuadX1_Crse(iQuadX1) ) &
                    * L_X2(IndLX_Q(2,jNodeX)) % P( QuadX2_Crse(iQuadX2) ) &
                    * L_X3(IndLX_Q(3,jNodeX)) % P( QuadX3_Crse(iQuadX3) ) &
                    * L_X1(IndLX_Q(1,kNodeX)) % P( QuadX1     (iQuadX1) ) &
                    * L_X2(IndLX_Q(2,kNodeX)) % P( QuadX2     (iQuadX2) ) &
                    * L_X3(IndLX_Q(3,kNodeX)) % P( QuadX3     (iQuadX3) ) &
                    * L_X1(IndLX_Q(1,lNodeX)) % P( QuadX1     (iQuadX1) ) &
                    * L_X2(IndLX_Q(2,lNodeX)) % P( QuadX2     (iQuadX2) ) &
                    * L_X3(IndLX_Q(3,lNodeX)) % P( QuadX3     (iQuadX3) ) &
                    * L_X1(IndLX_Q(1,mNodeX)) % P( QuadX1     (iQuadX1) ) &
                    * L_X2(IndLX_Q(2,mNodeX)) % P( QuadX2     (iQuadX2) ) &
                    * L_X3(IndLX_Q(3,mNodeX)) % P( QuadX3     (iQuadX3) )

            RestrictionTensor0(kNodeX,lNodeX,mNodeX,jNodeX,iNodeX,iFineX) &
              = ProlongationTensor0(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX,iFineX)

            MassTensorRestriction(kNodeX,lNodeX,mNodeX,iFineX,iNodeX,jNodeX) &
              = MassTensorRestriction(kNodeX,lNodeX,mNodeX,iFineX,iNodeX,jNodeX) &
                  + WeightsX1(iQuadX1) * WeightsX2(iQuadX2) * WeightsX3(iQuadX3) &
                    * L_X1(IndLX_Q(1,iNodeX)) % P( QuadX1_Crse(iQuadX1) ) &
                    * L_X2(IndLX_Q(2,iNodeX)) % P( QuadX2_Crse(iQuadX2) ) &
                    * L_X3(IndLX_Q(3,iNodeX)) % P( QuadX3_Crse(iQuadX3) ) &
                    * L_X1(IndLX_Q(1,jNodeX)) % P( QuadX1_Crse(iQuadX1) ) &
                    * L_X2(IndLX_Q(2,jNodeX)) % P( QuadX2_Crse(iQuadX2) ) &
                    * L_X3(IndLX_Q(3,jNodeX)) % P( QuadX3_Crse(iQuadX3) ) &
                    * L_X1(IndLX_Q(1,kNodeX)) % P( QuadX1     (iQuadX1) ) &
                    * L_X2(IndLX_Q(2,kNodeX)) % P( QuadX2     (iQuadX2) ) &
                    * L_X3(IndLX_Q(3,kNodeX)) % P( QuadX3     (iQuadX3) ) &
                    * L_X1(IndLX_Q(1,lNodeX)) % P( QuadX1     (iQuadX1) ) &
                    * L_X2(IndLX_Q(2,lNodeX)) % P( QuadX2     (iQuadX2) ) &
                    * L_X3(IndLX_Q(3,lNodeX)) % P( QuadX3     (iQuadX3) ) &
                    * L_X1(IndLX_Q(1,mNodeX)) % P( QuadX1     (iQuadX1) ) &
                    * L_X2(IndLX_Q(2,mNodeX)) % P( QuadX2     (iQuadX2) ) &
                    * L_X3(IndLX_Q(3,mNodeX)) % P( QuadX3     (iQuadX3) )

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END DO
      END DO

    END DO
    END DO
    END DO

    DO jNodeX = 1, nDOFX
    DO iNodeX = 1, nDOFX

      DO mNodeX = 1, nDOFX
      DO lNodeX = 1, nDOFX
      DO kNodeX = 1, nDOFX

        DO iQuadX3 = 1, nQuadX(3)
        DO iQuadX2 = 1, nQuadX(2)
        DO iQuadX1 = 1, nQuadX(1)

          MassTensorProlongation(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX) &
            = MassTensorProlongation(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX) &
                + WeightsX1(iQuadX1) * WeightsX2(iQuadX2) * WeightsX3(iQuadX3) &
                  * L_X1(IndLX_Q(1,iNodeX)) % P( QuadX1(iQuadX1) ) &
                  * L_X2(IndLX_Q(2,iNodeX)) % P( QuadX2(iQuadX2) ) &
                  * L_X3(IndLX_Q(3,iNodeX)) % P( QuadX3(iQuadX3) ) &
                  * L_X1(IndLX_Q(1,jNodeX)) % P( QuadX1(iQuadX1) ) &
                  * L_X2(IndLX_Q(2,jNodeX)) % P( QuadX2(iQuadX2) ) &
                  * L_X3(IndLX_Q(3,jNodeX)) % P( QuadX3(iQuadX3) ) &
                  * L_X1(IndLX_Q(1,kNodeX)) % P( QuadX1(iQuadX1) ) &
                  * L_X2(IndLX_Q(2,kNodeX)) % P( QuadX2(iQuadX2) ) &
                  * L_X3(IndLX_Q(3,kNodeX)) % P( QuadX3(iQuadX3) ) &
                  * L_X1(IndLX_Q(1,lNodeX)) % P( QuadX1(iQuadX1) ) &
                  * L_X2(IndLX_Q(2,lNodeX)) % P( QuadX2(iQuadX2) ) &
                  * L_X3(IndLX_Q(3,lNodeX)) % P( QuadX3(iQuadX3) ) &
                  * L_X1(IndLX_Q(1,mNodeX)) % P( QuadX1(iQuadX1) ) &
                  * L_X2(IndLX_Q(2,mNodeX)) % P( QuadX2(iQuadX2) ) &
                  * L_X3(IndLX_Q(3,mNodeX)) % P( QuadX3(iQuadX3) )

        END DO
        END DO
        END DO

      END DO
      END DO
      END DO

    END DO
    END DO

    DEALLOCATE( QuadX1 )
    DEALLOCATE( QuadX2 )
    DEALLOCATE( QuadX3 )

    DEALLOCATE( WeightsX1 )
    DEALLOCATE( WeightsX2 )
    DEALLOCATE( WeightsX3 )

    DEALLOCATE( QuadX1_Crse )
    DEALLOCATE( QuadX2_Crse )
    DEALLOCATE( QuadX3_Crse )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: RestrictionTensor0, ProlongationTensor0, MassTensorRestriction, MassTensorProlongation )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN(  RestrictionTensor0, ProlongationTensor0, MassTensorRestriction, MassTensorProlongation )
#endif

  END SUBROUTINE CreateMeshRefinement_TwoMoment_CURVILINEAR


  SUBROUTINE FinalizeMeshRefinement_TwoMoment

    IF ( UseSimpleMeshRefinement ) THEN
      CALL DestroyMeshRefinement_TwoMoment_SIMPLE
    ELSE
      CALL DestroyMeshRefinement_TwoMoment_CURVILINEAR
    END IF

  END SUBROUTINE FinalizeMeshRefinement_TwoMoment


  SUBROUTINE DestroyMeshRefinement_TwoMoment_SIMPLE

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: RestrictionMatrixSimple, ProlongationMatrixSimple )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE(       RestrictionMatrixSimple, ProlongationMatrixSimple )
#endif

    DEALLOCATE( ProlongationMatrixSimple )
    DEALLOCATE( RestrictionMatrixSimple )


  END SUBROUTINE DestroyMeshRefinement_TwoMoment_SIMPLE


  SUBROUTINE DestroyMeshRefinement_TwoMoment_CURVILINEAR

    IF( ALLOCATED( Refine_ProlongationMatrix ) )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: Refine_ProlongationMatrix, Refine_MassMatrix, &
      !$OMP               Refine_IPIV, Refine_INFO, Refine_RHS )
#elif defined( THORNADO_OACC   )
      !$ACC EXIT DATA &
      !$ACC DELETE(       Refine_ProlongationMatrix, Refine_MassMatrix, &
      !$ACC               Refine_IPIV, Refine_INFO, Refine_RHS )
#endif
      DEALLOCATE( Refine_ProlongationMatrix, Refine_MassMatrix, &
                  Refine_IPIV, Refine_INFO, Refine_RHS )
      Refine_CapCrse = 0
      Refine_CapVar  = 0
    END IF

    IF( ALLOCATED( Coarsen_RestrictionMatrix ) )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
      !$OMP               Coarsen_IPIV, Coarsen_INFO )
#elif defined( THORNADO_OACC   )
      !$ACC EXIT DATA &
      !$ACC DELETE(       Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
      !$ACC               Coarsen_IPIV, Coarsen_INFO )
#endif
      DEALLOCATE( Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
                  Coarsen_IPIV, Coarsen_INFO )
      Coarsen_CapCrse = 0
    END IF

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: RestrictionTensor0, ProlongationTensor0, MassTensorRestriction, MassTensorProlongation )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE(       RestrictionTensor0, ProlongationTensor0, MassTensorRestriction, MassTensorProlongation )
#endif

    DEALLOCATE( MassTensorRestriction )
    DEALLOCATE( MassTensorProlongation )
    DEALLOCATE( ProlongationTensor0 )
    DEALLOCATE( RestrictionTensor0 )

  END SUBROUTINE DestroyMeshRefinement_TwoMoment_CURVILINEAR


  SUBROUTINE RefineX_TwoMoment_SIMPLE( nX_Crse, nVar, U_Crse, U_Fine )

    INTEGER,  INTENT(in)  :: nX_Crse(3), nVar
    REAL(DP), INTENT(in)  :: U_Crse(nDOFX,      nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))
    REAL(DP), INTENT(out) :: U_Fine(nDOFX,nFine,nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))

    INTEGER  :: nCrse

    nCrse = PRODUCT( nX_Crse )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to:    U_Crse ) &
    !$OMP MAP( alloc: U_Fine )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN(     U_Crse ) &
    !$ACC CREATE(     U_Fine )
#endif

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX*nFine, nCrse*nVar, nDOFX, &
             One, ProlongationMatrixSimple, nDOFX*nFine,  &
             U_Crse, nDOFX, &
             Zero, U_Fine, nDOFX*nFine )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( from:    U_Fine ) &
    !$OMP MAP( release: U_Crse )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC COPYOUT(      U_Fine ) &
    !$ACC DELETE(       U_Crse )
#endif

  END SUBROUTINE RefineX_TwoMoment_SIMPLE


  SUBROUTINE CoarsenX_TwoMoment_SIMPLE( nX_Crse, nVar, U_Fine, U_Crse )

    INTEGER,  INTENT(in)  :: nX_Crse(3), nVar
    REAL(DP), INTENT(in)  :: U_Fine(nDOFX,nFine,nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))
    REAL(DP), INTENT(out) :: U_Crse(nDOFX,      nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))

    INTEGER  :: nCrse

    nCrse = PRODUCT( nX_Crse )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to:    U_Fine ) &
    !$OMP MAP( alloc: U_Crse )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN(     U_Fine ) &
    !$ACC CREATE(     U_Crse )
#endif

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nDOFX, nCrse*nVar, nDOFX*nFine, &
             VolumeRatio, RestrictionMatrixSimple, nDOFX,  &
             U_Fine, nDOFX*nFine, &
             Zero, U_Crse, nDOFX )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( from:    U_Crse ) &
    !$OMP MAP( release: U_Fine )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC COPYOUT(      U_Crse ) &
    !$ACC DELETE(       U_Fine )
#endif

  END SUBROUTINE CoarsenX_TwoMoment_SIMPLE


  SUBROUTINE RefineX_TwoMoment_CURVILINEAR &
    ( nX_Crse, nX_Fine, nVar, G_Crse, U_Crse, G_Fine, U_Fine, &
      DeviceResident_Option, HostOnly_Option )

    INTEGER,  INTENT(in)  :: nX_Crse(3), nX_Fine(3), nVar
    REAL(DP), INTENT(in)  :: G_Crse(nDOFX,           nX_Crse(1),nX_Crse(2),nX_Crse(3),nGF)
    REAL(DP), INTENT(in)  :: U_Crse(nDOFX,      nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))
    REAL(DP), INTENT(in)  :: G_Fine(nDOFX,           nX_Fine(1),nX_Fine(2),nX_Fine(3),nGF)
    REAL(DP), INTENT(out) :: U_Fine(nDOFX,nFine,nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))
    LOGICAL,  INTENT(in), OPTIONAL :: DeviceResident_Option
    LOGICAL,  INTENT(in), OPTIONAL :: HostOnly_Option

    REAL(DP) :: Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm
    REAL(DP) :: SUM_M, SUM_P
    REAL(DP) :: MassMat_Host(nDOFX,nDOFX), ProlMat_Host(nDOFX,nDOFX)
    REAL(DP) :: RHS_Host(nDOFX,nVar)
    INTEGER  :: IPIV_Host(nDOFX), INFO_Host

    INTEGER  :: iX1, iX2, iX3
    INTEGER  :: iFineX1, iFineX2, iFineX3, iFineX
    INTEGER  :: jX1, jX2, jX3, jCrse
    INTEGER  :: iNodeX, jNodeX, kNodeX, lNodeX, mNodeX
    INTEGER  :: iVar
    INTEGER  :: nCrse, nX_Crse1, nX_Crse2, nX_Crse3
    INTEGER  :: nFineX1, nFineX2, nFineX3
    LOGICAL  :: DeviceResident, HostOnly

    DeviceResident = .FALSE.
    IF( PRESENT( DeviceResident_Option ) ) DeviceResident = DeviceResident_Option

    HostOnly = .FALSE.
    IF( PRESENT( HostOnly_Option ) ) HostOnly = HostOnly_Option

    nX_Crse1 = nX_Crse(1)
    nX_Crse2 = nX_Crse(2)
    nX_Crse3 = nX_Crse(3)
    nFineX1  = nFineX(1)
    nFineX2  = nFineX(2)
    nFineX3  = nFineX(3)
    nCrse    = PRODUCT( nX_Crse )

    IF ( HostOnly ) THEN
      ! Host-only curvilinear DG prolongation for small single-block AMR calls
      ! (avoids GPU H2D/D2H round-trips and tiny per-block kernel launches).
      DO jX3 = 1, nX_Crse3
      DO jX2 = 1, nX_Crse2
      DO jX1 = 1, nX_Crse1
        DO iFineX = 1, nFine
          iFineX3 = MOD( (iFineX-1) / ( nFineX1 * nFineX2 ), nFineX3 ) + 1
          iFineX2 = MOD( (iFineX-1) / ( nFineX1           ), nFineX2 ) + 1
          iFineX1 = MOD( (iFineX-1)                          , nFineX1 ) + 1
          iX1 = ( jX1 - 1 ) * nFineX1 + iFineX1
          iX2 = ( jX2 - 1 ) * nFineX2 + iFineX2
          iX3 = ( jX3 - 1 ) * nFineX3 + iFineX3
          DO jNodeX = 1, nDOFX
          DO iNodeX = 1, nDOFX
            SUM_M = Zero
            SUM_P = Zero
            DO mNodeX = 1, nDOFX
            DO lNodeX = 1, nDOFX
            DO kNodeX = 1, nDOFX
              CALL ComputeGeometryX_SpatialMetric &
                     ( G_Fine(kNodeX,iX1,iX2,iX3,iGF_h_1), &
                       G_Fine(lNodeX,iX1,iX2,iX3,iGF_h_2), &
                       G_Fine(mNodeX,iX1,iX2,iX3,iGF_h_3), &
                       Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
              SUM_M = SUM_M + MassTensorProlongation(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX       ) * SqrtGm
              SUM_P = SUM_P + ProlongationTensor0   (kNodeX,lNodeX,mNodeX,iNodeX,jNodeX,iFineX) * SqrtGm
            END DO
            END DO
            END DO
            MassMat_Host(iNodeX,jNodeX) = SUM_M
            ProlMat_Host(iNodeX,jNodeX) = SUM_P
          END DO
          END DO
          CALL DGEMM( 'N', 'N', nDOFX, nVar, nDOFX, One, ProlMat_Host, nDOFX, &
                      U_Crse(1,1,jX1,jX2,jX3), nDOFX, Zero, RHS_Host, nDOFX )
          CALL DGETRF( nDOFX, nDOFX, MassMat_Host, nDOFX, IPIV_Host, INFO_Host )
          CALL DGETRS( 'N', nDOFX, nVar, MassMat_Host, nDOFX, IPIV_Host, RHS_Host, nDOFX, INFO_Host )
          DO iVar = 1, nVar
          DO iNodeX = 1, nDOFX
            U_Fine(iNodeX,iFineX,iVar,jX1,jX2,jX3) = RHS_Host(iNodeX,iVar)
          END DO
          END DO
        END DO
      END DO
      END DO
      END DO
      RETURN
    END IF

    IF( .NOT. ALLOCATED( Refine_ProlongationMatrix ) &
        .OR. nCrse > Refine_CapCrse .OR. nVar /= Refine_CapVar )THEN
      IF( ALLOCATED( Refine_ProlongationMatrix ) )THEN
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET EXIT DATA &
        !$OMP MAP( release: Refine_ProlongationMatrix, Refine_MassMatrix, &
        !$OMP               Refine_IPIV, Refine_INFO, Refine_RHS )
#elif defined( THORNADO_OACC   )
        !$ACC EXIT DATA &
        !$ACC DELETE(       Refine_ProlongationMatrix, Refine_MassMatrix, &
        !$ACC               Refine_IPIV, Refine_INFO, Refine_RHS )
#endif
        DEALLOCATE( Refine_ProlongationMatrix, Refine_MassMatrix, &
                    Refine_IPIV, Refine_INFO, Refine_RHS )
      END IF
      Refine_CapCrse = MAX( Refine_CapCrse, nCrse )
      Refine_CapVar  = nVar
      ALLOCATE( Refine_ProlongationMatrix(nDOFX,nFine,nDOFX,Refine_CapCrse) )
      ALLOCATE( Refine_MassMatrix        (nDOFX,nDOFX,nFine,Refine_CapCrse) )
      ALLOCATE( Refine_IPIV              (nDOFX,      nFine,Refine_CapCrse) )
      ALLOCATE( Refine_INFO              (            nFine,Refine_CapCrse) )
      ALLOCATE( Refine_RHS               (nDOFX,Refine_CapVar,nFine,Refine_CapCrse) )
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( alloc: Refine_ProlongationMatrix, Refine_MassMatrix, &
      !$OMP             Refine_IPIV, Refine_INFO, Refine_RHS )
#elif defined( THORNADO_OACC   )
      !$ACC ENTER DATA &
      !$ACC CREATE(     Refine_ProlongationMatrix, Refine_MassMatrix, &
      !$ACC             Refine_IPIV, Refine_INFO, Refine_RHS )
#endif
    END IF

    IF( .NOT. DeviceResident )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to:    G_Crse, U_Crse, G_Fine ) &
      !$OMP MAP( alloc: U_Fine )
#elif defined( THORNADO_OACC   )
      !$ACC ENTER DATA &
      !$ACC COPYIN(     G_Crse, U_Crse, G_Fine ) &
      !$ACC CREATE(     U_Fine )
#endif
    END IF

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !$OMP FIRSTPRIVATE( nX_Crse1, nX_Crse2, nX_Crse3, nFineX1, nFineX2, nFineX3 ) &
    !$OMP PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_M, SUM_P, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_M, SUM_P, &
    !$ACC          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_M, SUM_P, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#endif
    DO jX3 = 1, nX_Crse3
    DO jX2 = 1, nX_Crse2
    DO jX1 = 1, nX_Crse1

      DO iFineX = 1, nFine

        DO jNodeX = 1, nDOFX
        DO iNodeX = 1, nDOFX

          jCrse = ( jX3 - 1 ) * nX_Crse1 * nX_Crse2 + ( jX2 - 1 ) * nX_Crse1 + jX1

          iFineX3 = MOD( (iFineX-1) / ( nFineX1 * nFineX2 ), nFineX3 ) + 1
          iFineX2 = MOD( (iFineX-1) / ( nFineX1           ), nFineX2 ) + 1
          iFineX1 = MOD( (iFineX-1)                          , nFineX1 ) + 1

          iX1 = ( jX1 - 1 ) * nFineX1 + iFineX1
          iX2 = ( jX2 - 1 ) * nFineX2 + iFineX2
          iX3 = ( jX3 - 1 ) * nFineX3 + iFineX3

          SUM_M = Zero
          SUM_P = Zero
          DO mNodeX = 1, nDOFX
          DO lNodeX = 1, nDOFX
          DO kNodeX = 1, nDOFX

            CALL ComputeGeometryX_SpatialMetric &
                   ( G_Fine(kNodeX,iX1,iX2,iX3,iGF_h_1), &
                     G_Fine(lNodeX,iX1,iX2,iX3,iGF_h_2), &
                     G_Fine(mNodeX,iX1,iX2,iX3,iGF_h_3), &
                     Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )

            SUM_M = SUM_M + MassTensorProlongation(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX       ) * SqrtGm
            SUM_P = SUM_P + ProlongationTensor0   (kNodeX,lNodeX,mNodeX,iNodeX,jNodeX,iFineX) * SqrtGm

          END DO
          END DO
          END DO

          Refine_MassMatrix        (iNodeX,jNodeX,iFineX,jCrse) = SUM_M
          Refine_ProlongationMatrix(iNodeX,iFineX,jNodeX,jCrse) = SUM_P

        END DO
        END DO

      END DO

    END DO
    END DO
    END DO

    CALL MatrixMatrixMultiplyBatched &
           ( 'N', 'N', nDOFX*nFine, nVar, nDOFX, &
             One, Refine_ProlongationMatrix, nDOFX*nFine, nDOFX*nFine*nDOFX, &
             U_Crse, nDOFX, nDOFX*nVar, &
             Zero, U_Fine, nDOFX*nFine, nDOFX*nFine*nVar, &
             nCrse )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !$OMP FIRSTPRIVATE( nX_Crse1, nX_Crse2, nX_Crse3, nVar ) &
    !$OMP PRIVATE( jCrse )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC PRIVATE( jCrse )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( jCrse )
#endif
    DO jX3 = 1, nX_Crse3
    DO jX2 = 1, nX_Crse2
    DO jX1 = 1, nX_Crse1

      DO iFineX = 1, nFine

        DO iVar = 1, nVar
        DO iNodeX = 1, nDOFX

          jCrse = ( jX3 - 1 ) * nX_Crse1 * nX_Crse2 + ( jX2 - 1 ) * nX_Crse1 + jX1
          Refine_RHS(iNodeX,iVar,iFineX,jCrse) = U_Fine(iNodeX,iFineX,iVar,jX1,jX2,jX3)

        END DO
        END DO

      END DO

    END DO
    END DO
    END DO

    CALL LinearSolveBatched &
           ( 'N', nDOFX, nVar, &
             Refine_MassMatrix, nDOFX, Refine_IPIV, &
             Refine_RHS, nDOFX, Refine_INFO, nFine*nCrse )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !$OMP FIRSTPRIVATE( nX_Crse1, nX_Crse2, nX_Crse3, nVar ) &
    !$OMP PRIVATE( jCrse )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC PRIVATE( jCrse )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( jCrse )
#endif
    DO jX3 = 1, nX_Crse3
    DO jX2 = 1, nX_Crse2
    DO jX1 = 1, nX_Crse1

      DO iFineX = 1, nFine

        DO iVar = 1, nVar
        DO iNodeX = 1, nDOFX

          jCrse = ( jX3 - 1 ) * nX_Crse1 * nX_Crse2 + ( jX2 - 1 ) * nX_Crse1 + jX1
          U_Fine(iNodeX,iFineX,iVar,jX1,jX2,jX3) = Refine_RHS(iNodeX,iVar,iFineX,jCrse)

        END DO
        END DO

      END DO

    END DO
    END DO
    END DO

    IF( .NOT. DeviceResident )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( from:    U_Fine ) &
      !$OMP MAP( release: G_Crse, U_Crse, G_Fine )
#elif defined( THORNADO_OACC   )
      !$ACC EXIT DATA &
      !$ACC COPYOUT(      U_Fine ) &
      !$ACC DELETE(       G_Crse, U_Crse, G_Fine )
#endif
    END IF

  END SUBROUTINE RefineX_TwoMoment_CURVILINEAR


  SUBROUTINE CoarsenX_TwoMoment_CURVILINEAR &
    ( nX_Fine, nX_Crse, nVar, G_Fine, U_Fine, G_Crse, U_Crse, &
      DeviceResident_Option, HostOnly_Option )

    INTEGER,  INTENT(in)  :: nX_Fine(3), nX_Crse(3), nVar
    REAL(DP), INTENT(in)  :: G_Fine(nDOFX,           nX_Fine(1),nX_Fine(2),nX_Fine(3),nGF)
    REAL(DP), INTENT(in)  :: U_Fine(nDOFX,nFine,nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))
    REAL(DP), INTENT(in)  :: G_Crse(nDOFX,           nX_Crse(1),nX_Crse(2),nX_Crse(3),nGF)
    REAL(DP), INTENT(out) :: U_Crse(nDOFX,      nVar,nX_Crse(1),nX_Crse(2),nX_Crse(3))
    LOGICAL,  INTENT(in), OPTIONAL :: DeviceResident_Option
    LOGICAL,  INTENT(in), OPTIONAL :: HostOnly_Option

    REAL(DP) :: Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm
    REAL(DP) :: SUM_M, SUM_R
    REAL(DP) :: RestrMat_Host(nDOFX,nDOFX,nFine), MassMat_Host(nDOFX,nDOFX)
    INTEGER  :: IPIV_Host(nDOFX), INFO_Host

    INTEGER  :: iX1, iX2, iX3
    INTEGER  :: iFineX1, iFineX2, iFineX3, iFineX
    INTEGER  :: jX1, jX2, jX3, jCrse
    INTEGER  :: iNodeX, jNodeX, kNodeX, lNodeX, mNodeX
    INTEGER  :: nCrse, nX_Crse1, nX_Crse2, nX_Crse3
    INTEGER  :: nFineX1, nFineX2, nFineX3
    LOGICAL  :: DeviceResident, HostOnly

    DeviceResident = .FALSE.
    IF( PRESENT( DeviceResident_Option ) ) DeviceResident = DeviceResident_Option

    HostOnly = .FALSE.
    IF( PRESENT( HostOnly_Option ) ) HostOnly = HostOnly_Option

    nX_Crse1 = nX_Crse(1)
    nX_Crse2 = nX_Crse(2)
    nX_Crse3 = nX_Crse(3)
    nFineX1  = nFineX(1)
    nFineX2  = nFineX(2)
    nFineX3  = nFineX(3)
    nCrse    = PRODUCT( nX_Crse )

    IF ( HostOnly ) THEN
      ! Host-only curvilinear DG restriction for small single-block AMR calls
      ! (avoids GPU H2D/D2H round-trips and tiny per-block kernel launches).
      DO jX3 = 1, nX_Crse3
      DO jX2 = 1, nX_Crse2
      DO jX1 = 1, nX_Crse1
        DO iFineX = 1, nFine
          iFineX3 = MOD( (iFineX-1) / ( nFineX1 * nFineX2 ), nFineX3 ) + 1
          iFineX2 = MOD( (iFineX-1) / ( nFineX1           ), nFineX2 ) + 1
          iFineX1 = MOD( (iFineX-1)                          , nFineX1 ) + 1
          iX1 = ( jX1 - 1 ) * nFineX1 + iFineX1
          iX2 = ( jX2 - 1 ) * nFineX2 + iFineX2
          iX3 = ( jX3 - 1 ) * nFineX3 + iFineX3
          DO jNodeX = 1, nDOFX
          DO iNodeX = 1, nDOFX
            SUM_R = Zero
            DO mNodeX = 1, nDOFX
            DO lNodeX = 1, nDOFX
            DO kNodeX = 1, nDOFX
              CALL ComputeGeometryX_SpatialMetric &
                     ( G_Fine(kNodeX,iX1,iX2,iX3,iGF_h_1), &
                       G_Fine(lNodeX,iX1,iX2,iX3,iGF_h_2), &
                       G_Fine(mNodeX,iX1,iX2,iX3,iGF_h_3), &
                       Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
              SUM_R = SUM_R + RestrictionTensor0(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX,iFineX) * SqrtGm
            END DO
            END DO
            END DO
            RestrMat_Host(iNodeX,jNodeX,iFineX) = SUM_R
          END DO
          END DO
        END DO
        DO jNodeX = 1, nDOFX
        DO iNodeX = 1, nDOFX
          SUM_M = Zero
          DO iFineX = 1, nFine
            iFineX3 = MOD( (iFineX-1) / ( nFineX1 * nFineX2 ), nFineX3 ) + 1
            iFineX2 = MOD( (iFineX-1) / ( nFineX1           ), nFineX2 ) + 1
            iFineX1 = MOD( (iFineX-1)                          , nFineX1 ) + 1
            iX1 = ( jX1 - 1 ) * nFineX1 + iFineX1
            iX2 = ( jX2 - 1 ) * nFineX2 + iFineX2
            iX3 = ( jX3 - 1 ) * nFineX3 + iFineX3
            DO mNodeX = 1, nDOFX
            DO lNodeX = 1, nDOFX
            DO kNodeX = 1, nDOFX
              CALL ComputeGeometryX_SpatialMetric &
                     ( G_Fine(kNodeX,iX1,iX2,iX3,iGF_h_1), &
                       G_Fine(lNodeX,iX1,iX2,iX3,iGF_h_2), &
                       G_Fine(mNodeX,iX1,iX2,iX3,iGF_h_3), &
                       Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
              SUM_M = SUM_M + MassTensorRestriction(kNodeX,lNodeX,mNodeX,iFineX,iNodeX,jNodeX) * SqrtGm
            END DO
            END DO
            END DO
          END DO
          MassMat_Host(iNodeX,jNodeX) = SUM_M
        END DO
        END DO
        CALL DGEMM( 'N', 'N', nDOFX, nVar, nDOFX*nFine, One, RestrMat_Host, nDOFX, &
                    U_Fine(1,1,1,jX1,jX2,jX3), nDOFX*nFine, Zero, U_Crse(1,1,jX1,jX2,jX3), nDOFX )
        CALL DGETRF( nDOFX, nDOFX, MassMat_Host, nDOFX, IPIV_Host, INFO_Host )
        CALL DGETRS( 'N', nDOFX, nVar, MassMat_Host, nDOFX, IPIV_Host, U_Crse(1,1,jX1,jX2,jX3), nDOFX, INFO_Host )
      END DO
      END DO
      END DO
      RETURN
    END IF

    IF( .NOT. ALLOCATED( Coarsen_RestrictionMatrix ) &
        .OR. nCrse > Coarsen_CapCrse )THEN
      IF( ALLOCATED( Coarsen_RestrictionMatrix ) )THEN
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET EXIT DATA &
        !$OMP MAP( release: Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
        !$OMP               Coarsen_IPIV, Coarsen_INFO )
#elif defined( THORNADO_OACC   )
        !$ACC EXIT DATA &
        !$ACC DELETE(       Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
        !$ACC               Coarsen_IPIV, Coarsen_INFO )
#endif
        DEALLOCATE( Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
                    Coarsen_IPIV, Coarsen_INFO )
      END IF
      Coarsen_CapCrse = MAX( Coarsen_CapCrse, nCrse )
      ALLOCATE( Coarsen_RestrictionMatrix(nDOFX,nDOFX,nFine,Coarsen_CapCrse) )
      ALLOCATE( Coarsen_MassMatrix       (nDOFX,nDOFX,      Coarsen_CapCrse) )
      ALLOCATE( Coarsen_IPIV             (nDOFX,            Coarsen_CapCrse) )
      ALLOCATE( Coarsen_INFO             (                  Coarsen_CapCrse) )
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( alloc: Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
      !$OMP             Coarsen_IPIV, Coarsen_INFO )
#elif defined( THORNADO_OACC   )
      !$ACC ENTER DATA &
      !$ACC CREATE(     Coarsen_RestrictionMatrix, Coarsen_MassMatrix, &
      !$ACC             Coarsen_IPIV, Coarsen_INFO )
#endif
    END IF

    IF( .NOT. DeviceResident )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to:    G_Fine, U_Fine, G_Crse ) &
      !$OMP MAP( alloc: U_Crse )
#elif defined( THORNADO_OACC   )
      !$ACC ENTER DATA &
      !$ACC COPYIN(     G_Fine, U_Fine, G_Crse ) &
      !$ACC CREATE(     U_Crse )
#endif
    END IF

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !$OMP FIRSTPRIVATE( nX_Crse1, nX_Crse2, nX_Crse3, nFineX1, nFineX2, nFineX3 ) &
    !$OMP PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_R, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_R, &
    !$ACC          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_R, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#endif
    DO jX3 = 1, nX_Crse3
    DO jX2 = 1, nX_Crse2
    DO jX1 = 1, nX_Crse1

      DO iFineX = 1, nFine

        DO jNodeX = 1, nDOFX
        DO iNodeX = 1, nDOFX

          jCrse = ( jX3 - 1 ) * nX_Crse1 * nX_Crse2 + ( jX2 - 1 ) * nX_Crse1 + jX1

          iFineX3 = MOD( (iFineX-1) / ( nFineX1 * nFineX2 ), nFineX3 ) + 1
          iFineX2 = MOD( (iFineX-1) / ( nFineX1           ), nFineX2 ) + 1
          iFineX1 = MOD( (iFineX-1)                          , nFineX1 ) + 1

          iX1 = ( jX1 - 1 ) * nFineX1 + iFineX1
          iX2 = ( jX2 - 1 ) * nFineX2 + iFineX2
          iX3 = ( jX3 - 1 ) * nFineX3 + iFineX3

          SUM_R = Zero
          DO mNodeX = 1, nDOFX
          DO lNodeX = 1, nDOFX
          DO kNodeX = 1, nDOFX

            CALL ComputeGeometryX_SpatialMetric &
                   ( G_Fine(kNodeX,iX1,iX2,iX3,iGF_h_1), &
                     G_Fine(lNodeX,iX1,iX2,iX3,iGF_h_2), &
                     G_Fine(mNodeX,iX1,iX2,iX3,iGF_h_3), &
                     Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )

            SUM_R = SUM_R + RestrictionTensor0(kNodeX,lNodeX,mNodeX,iNodeX,jNodeX,iFineX) * SqrtGm

          END DO
          END DO
          END DO

          Coarsen_RestrictionMatrix(iNodeX,jNodeX,iFineX,jCrse) = SUM_R

        END DO
        END DO

      END DO

    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( nX_Crse1, nX_Crse2, nX_Crse3, nFineX1, nFineX2, nFineX3 ) &
    !$OMP PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_M, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_M, &
    !$ACC          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( iFineX1, iFineX2, iFineX3, iX1, iX2, iX3, jCrse, SUM_M, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )
#endif
    DO jX3 = 1, nX_Crse3
    DO jX2 = 1, nX_Crse2
    DO jX1 = 1, nX_Crse1

      DO jNodeX = 1, nDOFX
      DO iNodeX = 1, nDOFX

        jCrse = ( jX3 - 1 ) * nX_Crse1 * nX_Crse2 + ( jX2 - 1 ) * nX_Crse1 + jX1

        SUM_M = Zero
        DO iFineX = 1, nFine
        DO mNodeX = 1, nDOFX
        DO lNodeX = 1, nDOFX
        DO kNodeX = 1, nDOFX

          iFineX3 = MOD( (iFineX-1) / ( nFineX1 * nFineX2 ), nFineX3 ) + 1
          iFineX2 = MOD( (iFineX-1) / ( nFineX1           ), nFineX2 ) + 1
          iFineX1 = MOD( (iFineX-1)                          , nFineX1 ) + 1

          iX1 = ( jX1 - 1 ) * nFineX1 + iFineX1
          iX2 = ( jX2 - 1 ) * nFineX2 + iFineX2
          iX3 = ( jX3 - 1 ) * nFineX3 + iFineX3

          CALL ComputeGeometryX_SpatialMetric &
                 ( G_Fine(kNodeX,iX1,iX2,iX3,iGF_h_1), &
                   G_Fine(lNodeX,iX1,iX2,iX3,iGF_h_2), &
                   G_Fine(mNodeX,iX1,iX2,iX3,iGF_h_3), &
                   Gm_dd_11, Gm_dd_22, Gm_dd_33, SqrtGm )

          SUM_M = SUM_M + MassTensorRestriction(kNodeX,lNodeX,mNodeX,iFineX,iNodeX,jNodeX) * SqrtGm

        END DO
        END DO
        END DO
        END DO

        Coarsen_MassMatrix(iNodeX,jNodeX,jCrse) = SUM_M

      END DO
      END DO

    END DO
    END DO
    END DO

    CALL MatrixMatrixMultiplyBatched &
           ( 'N', 'N', nDOFX, nVar, nDOFX*nFine, &
             One, Coarsen_RestrictionMatrix, nDOFX, nDOFX*nDOFX*nFine, &
             U_Fine, nDOFX*nFine, nDOFX*nFine*nVar, &
             Zero, U_Crse, nDOFX, nDOFX*nVar, &
             nCrse )

    CALL LinearSolveBatched &
           ( 'N', nDOFX, nVar, &
             Coarsen_MassMatrix, nDOFX, Coarsen_IPIV, &
             U_Crse, nDOFX, Coarsen_INFO, nCrse )

    IF( .NOT. DeviceResident )THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( from:    U_Crse ) &
      !$OMP MAP( release: G_Fine, U_Fine, G_Crse )
#elif defined( THORNADO_OACC   )
      !$ACC EXIT DATA &
      !$ACC COPYOUT(      U_Crse ) &
      !$ACC DELETE(       G_Fine, U_Fine, G_Crse )
#endif
    END IF

  END SUBROUTINE CoarsenX_TwoMoment_CURVILINEAR


END MODULE TwoMoment_MeshRefinementModule
