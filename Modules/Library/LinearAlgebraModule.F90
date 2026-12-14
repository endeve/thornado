#ifdef THORNADO_DEBUG
#define THORNADO_DEBUG_LA
#endif
#if defined(THORNADO_LA_ONEMKL)
include "mkl_omp_offload.f90"
#endif
MODULE LinearAlgebraModule

  USE, INTRINSIC :: ISO_C_BINDING
  USE KindModule, ONLY: &
    DP, &
    Zero, &
    One, &
    Pi, &
    SqrtTiny

  USE DeviceModule, ONLY: &
    mydevice, &
    device_is_present, &
    dev_ptr, &
    stream_sync, &
    stream

#if defined(THORNADO_LA_CUBLAS)
  USE CublasModule, ONLY: &
    cublas_handle, &
    cublasDnrm2_v2, &
    cublasDaxpy_v2, &
    cublasDgemm_v2, &
    cublasDgemmStridedBatched, &
    cublasDgetrfBatched, &
    cublasDgetrsBatched, &
    cublasDgemv_v2, &
    cublasDtrsv_v2, &
    cublasDtrsm_v2, &
    cublasDgeam, &
    cublasDdgmm, &
    CUBLAS_OP_N, CUBLAS_OP_T, &
    CUBLAS_SIDE_LEFT, &
    CUBLAS_FILL_MODE_UPPER, &
    CUBLAS_DIAG_NON_UNIT
  USE CusolverModule, ONLY: &
    cusolver_handle, &
    cusolverDnDgeqrf_bufferSize, &
    cusolverDnDgeqrf, &
    cusolverDnDormqr
  USE CusparseModule, ONLY: &
    cusparse_handle, &
    cusparseDgthr, &
    CUSPARSE_INDEX_BASE_ONE
#elif defined(THORNADO_LA_ROCM)
  USE HipModule, ONLY: &
    hipCheck, &
    hipblasCheck, &
    hipsparseCheck, &
    rocblasCheck, &
    rocsparseCheck, &
    rocsolverCheck
  USE RocblasModule, ONLY: &
    rocblas_handle, &
    rocblas_dnrm2, &
    rocblas_daxpy, &
    rocblas_dgemm, &
    rocblas_dgemm_strided_batched, &
    rocblas_dgemv, &
    rocblas_dtrsv, &
    rocblas_dtrsm, &
    rocblas_dgeam, &
    rocblas_ddgmm, &
    rocblas_ddot_strided_batched, &
    rocblas_operation_none, &
    rocblas_operation_transpose, &
    rocblas_side_left, &
    rocblas_fill_upper, &
    rocblas_diagonal_non_unit
  USE RocsolverModule, ONLY: &
    rocsolver_handle, &
    rocsolver_dgeqrf, &
    rocsolver_dormqr, &
    rocsolver_dgetrf_batched, &
    rocsolver_dgetrs_batched
  USE RocsparseModule, ONLY: &
    rocsparse_handle, &
    rocsparse_dgthr, &
    rocsparse_index_base_one
  USE HipblasModule, ONLY: &
    hipblas_handle, &
    hipblasDnrm2, &
    hipblasDaxpy, &
    hipblasDgemm, &
    hipblasDgemmStridedBatched, &
    hipblasDgetrfBatched, &
    hipblasDgetrsBatched, &
    hipblasDgetrfStridedBatched, &
    hipblasDgetrsStridedBatched, &
    hipblasDgemv, &
    hipblasDtrsv, &
    hipblasDtrsm, &
    hipblasDgeam, &
    hipblasDdgmm, &
    HIPBLAS_OP_N, HIPBLAS_OP_T, &
    HIPBLAS_SIDE_LEFT, &
    HIPBLAS_FILL_MODE_UPPER, &
    HIPBLAS_DIAG_NON_UNIT
  USE HipsparseModule, ONLY: &
    hipsparse_handle, &
    hipsparseDgthr, &
    HIPSPARSE_INDEX_BASE_ONE
#elif defined(THORNADO_LA_ONEMKL)
  USE onemkl_blas_omp_offload_lp64
#elif defined(THORNADO_LA_MAGMA)
  USE MagmaModule, ONLY: &
    magma_queue, &
    magma_dnrm2, &
    magma_daxpy, &
    magma_dgemm, &
    magmablas_dgemm_batched_strided, &
    magma_dgetrf_batched, &
    magma_dgetrs_batched, &
    magma_dgemv, &
    magma_dgels_gpu, &
    magmablas_dtranspose, &
    magmablas_dlacpy, &
    magmablas_dlascl2, &
    magmablas_dgeadd2, &
    magma_dmalloc, &
    MagmaNoTrans, MagmaTrans, &
    MagmaFull
#endif

  USE ArrayUtilitiesModule, ONLY: IsFiniteDP

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: MatrixMatrixAdd
  PUBLIC :: MatrixMatrixMultiply
  PUBLIC :: MatrixMatrixMultiplyBatched
  PUBLIC :: MatrixVectorMultiply
  PUBLIC :: MatrixDiagScale
  PUBLIC :: VectorDotProductBatched
  PUBLIC :: VectorNorm2
  PUBLIC :: VectorNorm2_Kernel
  PUBLIC :: VectorVectorAdd
  PUBLIC :: LinearLeastSquares_LWORK
  PUBLIC :: LinearLeastSquares
  PUBLIC :: SolveLS_FP
  PUBLIC :: SolveLS_FP_Point
  PUBLIC :: SolveLS_FP_Scaled_Point
  PUBLIC :: FactorLeastSquaresPivoted
  PUBLIC :: LinearSolveBatched
  PUBLIC :: LinearFactorBatched
  PUBLIC :: LinearApplyBatched
  PUBLIC :: EigenvaluesSymmetric3

CONTAINS


  INTEGER FUNCTION itrans_from_char( ctrans )
    CHARACTER, INTENT(in) :: ctrans
    itrans_from_char = 0
#if defined(THORNADO_LA_CUBLAS)
    IF ( ctrans == 'T' ) THEN
      itrans_from_char = CUBLAS_OP_T
    ELSE
      itrans_from_char = CUBLAS_OP_N
    END IF
#elif defined(THORNADO_LA_ROCM)
    IF ( ctrans == 'T' ) THEN
      !itrans_from_char = rocblas_operation_transpose
      itrans_from_char = HIPBLAS_OP_T
    ELSE
      !itrans_from_char = rocblas_operation_none
      itrans_from_char = HIPBLAS_OP_N
    END IF
#elif defined(THORNADO_LA_ONEMKL)
#elif defined(THORNADO_LA_MAGMA)
    IF ( ctrans == 'T' ) THEN
      itrans_from_char = MagmaTrans
    ELSE
      itrans_from_char = MagmaNoTrans
    END IF
#endif
    RETURN
  END FUNCTION itrans_from_char


  SUBROUTINE MatrixMatrixAdd( transa, transb, m, n, alpha, a, lda, beta, b, ldb, c, ldc )

    CHARACTER                          :: transa, transb
    INTEGER                            :: m, n, lda, ldb, ldc
    REAL(DP)                           :: alpha, beta
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(ldb,*), TARGET :: b
    REAL(DP), DIMENSION(ldc,*), TARGET :: c

    INTEGER                            :: i, j, ierr, info
    INTEGER(C_INT)                     :: itransa, itransb
    INTEGER(C_SIZE_T)                  :: sizeof_a, sizeof_b, sizeof_c, mn
    REAL(DP), DIMENSION(:,:), POINTER  :: pa, pb, pc
    TYPE(C_PTR)                        :: ha, hb, hc
    TYPE(C_PTR)                        :: da, db, dc
    TYPE(C_PTR)                        :: dat, dbt
    INTEGER                            :: ka, kb
    LOGICAL                            :: data_on_device

    data_on_device = .false.
    sizeof_a = m * n * c_sizeof(0.0_DP)
    sizeof_b = m * n * c_sizeof(0.0_DP)
    sizeof_c = m * n * c_sizeof(0.0_DP)
    mn = m * n

    IF ( transa == 'N' ) THEN
      ka = n
    ELSE
      ka = m
    END IF

    IF ( transb == 'N' ) THEN
      kb = n
    ELSE
      kb = m
    END IF

    pa => a(:,1:ka)
    pb => b(:,1:kb)
    pc => c(:,1:n )

    ha = C_LOC( pa )
    hb = C_LOC( pb )
    hc = C_LOC( pc )

    data_on_device = device_is_present( ha, mydevice, sizeof_a ) &
               .AND. device_is_present( hb, mydevice, sizeof_b ) &
               .AND. device_is_present( hc, mydevice, sizeof_c )

    IF ( data_on_device ) THEN

      itransa = itrans_from_char( transa )
      itransb = itrans_from_char( transb )

      da = dev_ptr( pa(1,1) )
      db = dev_ptr( pb(1,1) )
      dc = dev_ptr( pc(1,1) )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cublasDgeam &
             ( cublas_handle, itransa, itransb, m, n, alpha, da, lda, beta, db, ldb, dc, ldc )
#elif defined(THORNADO_LA_ROCM)
      !CALL rocblasCheck( rocblas_dgeam &
      !       ( rocblas_handle, itransa, itransb, m, n, alpha, da, lda, beta, db, ldb, dc, ldc ) )
      CALL hipblasCheck( hipblasDgeam &
             ( hipblas_handle, itransa, itransb, m, n, alpha, da, lda, beta, db, ldb, dc, ldc ) )
#elif defined(THORNADO_LA_ONEMKL)
      !!$OMP DISPATCH
      !CALL DGEAM &
      !       ( transa, transb, m, n, alpha, a, lda, beta, b, ldb, c, ldc )
#elif defined(THORNADO_LA_MAGMA)
      IF ( transb  == 'N' ) THEN
        CALL magmablas_dlacpy &
               ( MagmaFull, m, n, db, ldb, dc, ldc, magma_queue )
      ELSE
        CALL magmablas_dtranspose &
               ( n, m, db, ldb, dc, ldc, magma_queue )
      END IF
      IF ( transa == 'N' ) THEN
        CALL magmablas_dgeadd2 &
               ( m, n, alpha, da, lda, beta, dc, ldc, magma_queue )
      ELSE
        ierr = magma_dmalloc( dat, mn )
        CALL magmablas_dtranspose &
               ( n, m, da, lda, dat, m, magma_queue )
        CALL magmablas_dgeadd2 &
               ( m, n, alpha, dat, m, beta, dc, ldc, magma_queue )
      END IF
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[MatrixMatrixAdd] Data not present on device'
      IF ( .not. device_is_present( ha, mydevice, sizeof_a ) ) &
        WRITE(*,*) '[MatrixMatrixAdd]   A missing'
      IF ( .not. device_is_present( hb, mydevice, sizeof_b ) ) &
        WRITE(*,*) '[MatrixMatrixAdd]   B missing'
      IF ( .not. device_is_present( hc, mydevice, sizeof_c ) ) &
        WRITE(*,*) '[MatrixMatrixAdd]   C missing'
#endif
#endif

      IF ( alpha == 0.0_DP .AND. beta == 0.0_DP ) THEN

        DO j = 1, n
          DO i = 1, m
            c(i,j) = 0.0_DP
          END DO
        END DO

      ELSE IF ( alpha == 0.0_DP ) THEN

        IF ( transb == 'N' ) THEN
          DO j = 1, n
            DO i = 1, m
              c(i,j) = + beta * b(i,j)
            END DO
          END DO
        ELSE
          DO j = 1, n
            DO i = 1, m
              c(i,j) = + beta * b(j,i)
            END DO
          END DO
        END IF

      ELSE IF ( beta == 0.0_DP ) THEN

        IF ( transa == 'N' ) THEN
          DO j = 1, n
            DO i = 1, m
              c(i,j) = alpha * a(i,j)
            END DO
          END DO
        ELSE
          DO j = 1, n
            DO i = 1, m
              c(i,j) = alpha * a(j,i)
            END DO
          END DO
        END IF

      ELSE

        IF ( transa == 'N' ) THEN
          IF ( transb == 'N' ) THEN
            DO j = 1, n
              DO i = 1, m
                c(i,j) = alpha * a(i,j) + beta * b(i,j)
              END DO
            END DO
          ELSE
            DO j = 1, n
              DO i = 1, m
                c(i,j) = alpha * a(i,j) + beta * b(j,i)
              END DO
            END DO
          END IF
        ELSE
          IF ( transb == 'N' ) THEN
            DO j = 1, n
              DO i = 1, m
                c(i,j) = alpha * a(j,i) + beta * b(i,j)
              END DO
            END DO
          ELSE
            DO j = 1, n
              DO i = 1, m
                c(i,j) = alpha * a(j,i) + beta * b(j,i)
              END DO
            END DO
          END IF
        END IF

      END IF

    END IF

  END SUBROUTINE MatrixMatrixAdd


  SUBROUTINE MatrixMatrixMultiply( transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc )

    CHARACTER                          :: transa, transb
    INTEGER                            :: m, n, k, lda, ldb, ldc
    REAL(DP)                           :: alpha, beta
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(ldb,*), TARGET :: b
    REAL(DP), DIMENSION(ldc,*), TARGET :: c

    INTEGER                            :: ierr
    INTEGER(C_INT)                     :: itransa, itransb
    INTEGER(C_SIZE_T)                  :: sizeof_a, sizeof_b, sizeof_c
    REAL(DP), DIMENSION(:,:), POINTER  :: pa, pb, pc
    TYPE(C_PTR)                        :: ha, hb, hc
    TYPE(C_PTR)                        :: da, db, dc
    INTEGER                            :: ka, kb
    LOGICAL                            :: data_on_device
#if defined(THORNADO_OMP_OL)
    ! Small-matrix contraction cutoff (m <= 16, k <= 16 covers DG nDOFX/nDOFZ
    ! interpolation and differentiation in 1D/2D/3D). Running directly on the
    ! OpenMP target stream avoids hipblasDgemm + stream_sync host stalls.
    INTEGER, PARAMETER                 :: SmallGemmMaxDim = 16
    INTEGER(C_SIZE_T)                  :: full_a, full_b, full_c
    INTEGER                            :: transa_flag, transb_flag
#endif

    data_on_device = .false.
    sizeof_a = m * k * c_sizeof(0.0_DP)
    sizeof_b = k * n * c_sizeof(0.0_DP)
    sizeof_c = m * n * c_sizeof(0.0_DP)

    IF ( transa == 'N' ) THEN
      ka = k
    ELSE
      ka = m
    END IF

    IF ( transb == 'N' ) THEN
      kb = n
    ELSE
      kb = k
    END IF

    pa => a(:,1:ka)
    pb => b(:,1:kb)
    pc => c(:,1:n )

    ha = C_LOC( pa )
    hb = C_LOC( pb )
    hc = C_LOC( pc )

    data_on_device = device_is_present( ha, mydevice, sizeof_a ) &
               .AND. device_is_present( hb, mydevice, sizeof_b ) &
               .AND. device_is_present( hc, mydevice, sizeof_c )

    IF ( data_on_device ) THEN

#if defined(THORNADO_OMP_OL)
      full_a = INT( lda, C_SIZE_T ) * INT( ka, C_SIZE_T ) * c_sizeof( 0.0_DP )
      full_b = INT( ldb, C_SIZE_T ) * INT( kb, C_SIZE_T ) * c_sizeof( 0.0_DP )
      full_c = INT( ldc, C_SIZE_T ) * INT( n , C_SIZE_T ) * c_sizeof( 0.0_DP )
      IF ( m >= 1 .AND. n >= 1 .AND. k >= 1 &
           .AND. m <= SmallGemmMaxDim .AND. k <= SmallGemmMaxDim &
           .AND. device_is_present( ha, mydevice, full_a ) &
           .AND. device_is_present( hb, mydevice, full_b ) &
           .AND. device_is_present( hc, mydevice, full_c ) ) THEN
        transa_flag = MERGE( 0, 1, transa == 'N' .OR. transa == 'n' )
        transb_flag = MERGE( 0, 1, transb == 'N' .OR. transb == 'n' )
        CALL SmallDGEMM_OMP_OL &
               ( transa_flag, transb_flag, m, n, k, alpha, &
                 a, lda, ka, b, ldb, kb, beta, c, ldc )
        RETURN
      END IF
#endif

      itransa = itrans_from_char( transa )
      itransb = itrans_from_char( transb )

      da = dev_ptr( pa(1,1) )
      db = dev_ptr( pb(1,1) )
      dc = dev_ptr( pc(1,1) )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cublasDgemm_v2 &
             ( cublas_handle, itransa, itransb, m, n, k, alpha, da, lda, db, ldb, beta, dc, ldc )
#elif defined(THORNADO_LA_ROCM)
      !CALL rocblasCheck( rocblas_dgemm &
      !       ( rocblas_handle, itransa, itransb, m, n, k, alpha, da, lda, db, ldb, beta, dc, ldc ) )
      CALL hipblasCheck( hipblasDgemm &
             ( hipblas_handle, itransa, itransb, m, n, k, alpha, da, lda, db, ldb, beta, dc, ldc ) )
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH
      CALL DGEMM &
             ( transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc )
#elif defined(THORNADO_LA_MAGMA)
      CALL magma_dgemm &
             ( itransa, itransb, m, n, k, alpha, da, lda, db, ldb, beta, dc, ldc, magma_queue )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[MatrixMatrixMultiply] Data not present on device'
      IF ( .not. device_is_present( ha, mydevice, sizeof_a ) ) &
        WRITE(*,*) '[MatrixMatrixMultiply]   A missing'
      IF ( .not. device_is_present( hb, mydevice, sizeof_b ) ) &
        WRITE(*,*) '[MatrixMatrixMultiply]   B missing'
      IF ( .not. device_is_present( hc, mydevice, sizeof_c ) ) &
        WRITE(*,*) '[MatrixMatrixMultiply]   C missing'
#endif
#endif

      CALL DGEMM &
             ( transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc )

    END IF

  END SUBROUTINE MatrixMatrixMultiply


#if defined(THORNADO_OMP_OL)
  SUBROUTINE SmallDGEMM_OMP_OL &
    ( transa_flag, transb_flag, m, n, k, alpha, a, lda, ka, b, ldb, kb, beta, c, ldc )

    ! Direct OpenMP-offload DGEMM for small device-resident matrices
    ! (m <= 16, k <= 16). Executes on the OpenMP target stream without
    ! hipblasDgemm dispatch or cross-stream hipStreamSynchronize stalls.
    INTEGER,  INTENT(in)    :: transa_flag, transb_flag, m, n, k, lda, ka, ldb, kb, ldc
    REAL(DP), INTENT(in)    :: alpha, beta
    REAL(DP), INTENT(in)    :: a(lda,ka), b(ldb,kb)
    REAL(DP), INTENT(inout) :: c(ldc,n)

    INTEGER  :: i, j, p
    REAL(DP) :: acc

    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
    !$OMP MAP( alloc: a, b, c ) &
    !$OMP PRIVATE( p, acc ) &
    !$OMP FIRSTPRIVATE( transa_flag, transb_flag, m, n, k, alpha, beta )
    DO j = 1, n
      DO i = 1, m
        acc = Zero
        IF ( transa_flag == 0 .AND. transb_flag == 0 ) THEN
          DO p = 1, k
            acc = acc + a(i,p) * b(p,j)
          END DO
        ELSE IF ( transa_flag /= 0 .AND. transb_flag == 0 ) THEN
          DO p = 1, k
            acc = acc + a(p,i) * b(p,j)
          END DO
        ELSE IF ( transa_flag == 0 .AND. transb_flag /= 0 ) THEN
          DO p = 1, k
            acc = acc + a(i,p) * b(j,p)
          END DO
        ELSE
          DO p = 1, k
            acc = acc + a(p,i) * b(j,p)
          END DO
        END IF
        IF ( beta == Zero ) THEN
          c(i,j) = alpha * acc
        ELSE
          c(i,j) = alpha * acc + beta * c(i,j)
        END IF
      END DO
    END DO

  END SUBROUTINE SmallDGEMM_OMP_OL
#endif


  SUBROUTINE MatrixMatrixMultiplyBatched( transa, transb, m, n, k, alpha, a, lda, stridea, &
                                          b, ldb, strideb, beta, c, ldc, stridec, batchcount )

    CHARACTER                          :: transa, transb
    INTEGER                            :: m, n, k, lda, ldb, ldc, stridea, strideb, stridec, batchcount
    REAL(DP)                           :: alpha, beta
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(ldb,*), TARGET :: b
    REAL(DP), DIMENSION(ldc,*), TARGET :: c

    INTEGER                            :: ierr, i
    INTEGER(C_INT)                     :: itransa, itransb
    INTEGER(C_INT64_T)                 :: stridea_64, strideb_64, stridec_64
    INTEGER(C_LONG_LONG)               :: stridea_l, strideb_l, stridec_l
    INTEGER(C_SIZE_T)                  :: sizeof_a, sizeof_b, sizeof_c
    REAL(DP), DIMENSION(:,:), POINTER  :: pa, pb, pc
    TYPE(C_PTR)                        :: ha, hb, hc
    TYPE(C_PTR)                        :: da, db, dc
    INTEGER                            :: ka, kb
    INTEGER                            :: osa, osb, osc
    INTEGER                            :: ia, ib, ic
    INTEGER                            :: ja, jb, jc
    LOGICAL                            :: data_on_device

    data_on_device = .false.
    sizeof_a = m * k * batchcount * c_sizeof(0.0_DP)
    sizeof_b = k * n * batchcount * c_sizeof(0.0_DP)
    sizeof_c = m * n * batchcount * c_sizeof(0.0_DP)

    IF ( transa == 'N' ) THEN
      ka = k
    ELSE
      ka = m
    END IF

    IF ( transb == 'N' ) THEN
      kb = n
    ELSE
      kb = k
    END IF

    pa => a(:,1:ka*batchcount)
    pb => b(:,1:kb*batchcount)
    pc => c(:,1:n *batchcount)

    ha = C_LOC( pa )
    hb = C_LOC( pb )
    hc = C_LOC( pc )

    data_on_device = device_is_present( ha, mydevice, sizeof_a ) &
               .AND. device_is_present( hb, mydevice, sizeof_b ) &
               .AND. device_is_present( hc, mydevice, sizeof_c )

    IF ( data_on_device ) THEN

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      IF ( ( transa == 'N' .OR. transa == 'n' ) .AND. ( transb == 'N' .OR. transb == 'n' ) &
           .AND. m > 0 .AND. n > 0 .AND. k > 0 .AND. batchcount > 0 &
           .AND. m <= 64 .AND. k <= 64 .AND. lda >= m .AND. ldb >= k .AND. ldc >= m &
           .AND. stridea == lda * k .AND. strideb == ldb * n .AND. stridec == ldc * n ) THEN
        CALL SmallDGEMMBatched_GPU &
               ( m, n, k, alpha, beta, lda, ldb, ldc, batchcount, a, b, c )
        RETURN
      END IF
#endif

      itransa = itrans_from_char( transa )
      itransb = itrans_from_char( transb )

      da = dev_ptr( pa(1,1) )
      db = dev_ptr( pb(1,1) )
      dc = dev_ptr( pc(1,1) )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cublasDgemmStridedBatched &
             ( cublas_handle, itransa, itransb, m, n, k, alpha, da, lda, stridea, &
               db, ldb, strideb, beta, dc, ldc, stridec, batchcount )
#elif defined(THORNADO_LA_ROCM)
      !stridea_64 = stridea
      !strideb_64 = strideb
      !stridec_64 = stridec
      !CALL rocblasCheck( rocblas_dgemm_strided_batched &
      !       ( rocblas_handle, itransa, itransb, m, n, k, alpha, da, lda, stridea_64, &
      !         db, ldb, strideb_64, beta, dc, ldc, stridec_64, batchcount ) )
      stridea_l = stridea
      strideb_l = strideb
      stridec_l = stridec
      CALL hipblasCheck( hipblasDgemmStridedBatched &
             ( hipblas_handle, itransa, itransb, m, n, k, alpha, da, lda, stridea_l, &
               db, ldb, strideb_l, beta, dc, ldc, stridec_l, batchcount ) )
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH 
      CALL DGEMM_BATCH_STRIDED &
             ( transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, strideb, beta, c, ldc, stridec, batchcount )
#elif defined(THORNADO_LA_MAGMA)
      CALL magmablas_dgemm_batched_strided &
             ( itransa, itransb, m, n, k, alpha, da, lda, stridea, &
               db, ldb, strideb, beta, dc, ldc, stridec, batchcount, magma_queue )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[MatrixMatrixMultiplyBatched] Data not present on device'
      IF ( .not. device_is_present( ha, mydevice, sizeof_a ) ) &
        WRITE(*,*) '[MatrixMatrixMultiplyBatched]   A missing'
      IF ( .not. device_is_present( hb, mydevice, sizeof_b ) ) &
        WRITE(*,*) '[MatrixMatrixMultiplyBatched]   B missing'
      IF ( .not. device_is_present( hc, mydevice, sizeof_c ) ) &
        WRITE(*,*) '[MatrixMatrixMultiplyBatched]   C missing'
#endif
#endif

      DO i = 1, batchcount
        osa = (i-1) * stridea + 1
        osb = (i-1) * strideb + 1
        osc = (i-1) * stridec + 1
        ia = mod( (osa-1), lda ) + 1
        ib = mod( (osb-1), ldb ) + 1
        ic = mod( (osc-1), ldc ) + 1
        ja = 1
        jb = 1
        jc = 1
        IF ( stridea /= 0 ) ja = (osa-1)/lda + 1
        IF ( strideb /= 0 ) jb = (osb-1)/ldb + 1
        IF ( stridec /= 0 ) jc = (osc-1)/ldc + 1
        CALL DGEMM &
               ( transa, transb, m, n, k, alpha, a(ia,ja), lda, b(ib,jb), ldb, beta, c(ic,jc), ldc )
      END DO

    END IF

  END SUBROUTINE MatrixMatrixMultiplyBatched


  SUBROUTINE LinearSolveBatched( trans, n, nrhs, a, lda, ipiv, b, ldb, info, batchcount )

    CHARACTER                          :: trans
    INTEGER                            :: n, nrhs, lda, ldb, batchcount
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(ldb,*), TARGET :: b
    INTEGER,  DIMENSION(*),     TARGET :: ipiv
    INTEGER,  DIMENSION(*),     TARGET :: info

    INTEGER                                    :: ierr, i, stridea, strideb, strideipiv
    INTEGER(C_INT)                             :: itrans
    INTEGER(C_INT64_T)                         :: stridea_64, strideb_64, strideP_64
    INTEGER(C_SIZE_T)                          :: sizeof_a, sizeof_b, sizeof_ipiv, sizeof_info
    REAL(DP), DIMENSION(:,:), POINTER          :: pa, pb
    INTEGER,  DIMENSION(:),   POINTER          :: pipiv, pinfo
    TYPE(C_PTR)                                :: ha, hb, hipiv, hinfo
    TYPE(C_PTR), DIMENSION(batchcount), TARGET :: da, db, dipiv
    TYPE(C_PTR)                                :: da_array, db_array, dipiv_array, dinfo
    INTEGER                                    :: osa, osb, osipiv
    INTEGER                                    :: ia, ib
    INTEGER                                    :: ja, jb
    LOGICAL                                    :: data_on_device

    data_on_device = .false.
    sizeof_a    = n * n * batchcount * c_sizeof(0.0_DP)
    sizeof_b    = n * nrhs * batchcount * c_sizeof(0.0_DP)
    sizeof_ipiv = n * batchcount * c_sizeof(0)
    sizeof_info = batchcount * c_sizeof(0)

    stridea    = n * n
    strideb    = n * nrhs
    strideipiv = n

    pa => a(:,1:n*batchcount)
    pb => b(:,1:nrhs*batchcount)
    pipiv => ipiv(1:n*batchcount)
    pinfo => info(1:batchcount)

    ha = C_LOC( pa )
    hb = C_LOC( pb )
    hipiv = C_LOC( pipiv )
    hinfo = C_LOC( pinfo )

    data_on_device = device_is_present( ha,    mydevice, sizeof_a    ) &
               .AND. device_is_present( hb,    mydevice, sizeof_b    ) &
               .AND. device_is_present( hipiv, mydevice, sizeof_ipiv ) &
               .AND. device_is_present( hinfo, mydevice, sizeof_info )

    IF ( data_on_device ) THEN

#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      IF ( ( trans == 'N' .OR. trans == 'n' ) &
           .AND. n > 0 .AND. nrhs > 0 .AND. batchcount > 0 &
           .AND. n <= 16 .AND. lda >= n .AND. ldb >= n ) THEN
        CALL SmallLinearSolveBatched_GPU &
               ( n, nrhs, lda, ldb, batchcount, a, ipiv, b, info )
        RETURN
      END IF
#endif

      itrans = itrans_from_char( trans )

      dinfo = dev_ptr( pinfo(1) )
#if defined(THORNADO_LA_ROCM)
      da(1)    = dev_ptr( pa(1,1) )
      db(1)    = dev_ptr( pb(1,1) )
      dipiv(1) = dev_ptr( pipiv(1) )
#else
      DO i = 1, batchcount
        osa = (i-1) * stridea + 1
        osb = (i-1) * strideb + 1
        osipiv = (i-1) * strideipiv + 1
        ia = mod( (osa-1), lda ) + 1
        ib = mod( (osb-1), ldb ) + 1
        ja = 1
        jb = 1
        IF ( stridea /= 0 ) ja = (osa-1)/lda + 1
        IF ( strideb /= 0 ) jb = (osb-1)/ldb + 1
        da(i) = dev_ptr( pa(ia,ja) )
        db(i) = dev_ptr( pb(ib,jb) )
        dipiv(i) = dev_ptr( pipiv(osipiv) )
      END DO
#endif

#if defined(THORNADO_LA_CUBLAS)

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: da, db, dipiv )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC COPYIN( da, db, dipiv )
#endif
      da_array = dev_ptr( da(1) )
      db_array = dev_ptr( db(1) )
      dipiv_array = dev_ptr( dipiv(1) )

      ierr = cublasDgetrfBatched &
             ( cublas_handle, n, da_array, lda, dipiv(1), dinfo, batchcount )
      ierr = cublasDgetrsBatched &
             ( cublas_handle, itrans, n, nrhs, da_array, lda, dipiv(1), db_array, ldb, hinfo, batchcount )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: da, db, dipiv )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( da, db, dipiv )
#endif

#elif defined(THORNADO_LA_ROCM)
      !CALL rocsolverCheck( rocsolver_dgetrf_batched &
      !       ( rocsolver_handle, n, n, da_array, lda, dipiv(1), strideP_64, dinfo, batchcount ) )
      !CALL rocsolverCheck( rocsolver_dgetrs_batched &
      !       ( rocsolver_handle, itrans, n, nrhs, da_array, lda, dipiv(1), strideP_64, db_array, ldb, batchcount ) )
      stridea_64 = stridea
      strideb_64 = strideb
      strideP_64 = strideipiv
      CALL hipblasCheck( hipblasDgetrfStridedBatched &
             ( hipblas_handle, n, da(1), lda, stridea_64, dipiv(1), strideP_64, dinfo, batchcount ) )
      CALL hipblasCheck( hipblasDgetrsStridedBatched &
             ( hipblas_handle, itrans, n, nrhs, da(1), lda, stridea_64, dipiv(1), strideP_64, db(1), ldb, strideb_64, hinfo, batchcount ) )
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH 
      CALL DGETRF_BATCH_STRIDED &
             ( n, n, a, lda, stridea, ipiv, strideipiv, batchcount, info )
    !$OMP DISPATCH 
      CALL DGETRS_BATCH_STRIDED &
             ( trans, n, nrhs, a, lda, stridea, ipiv, strideipiv, b, ldb, strideb, info )
#elif defined(THORNADO_LA_MAGMA)
      CALL magma_dgetrf_batched &
             ( n, n, da_array, lda, dipiv_array, dinfo, batchcount, magma_queue )
      CALL magma_dgetrs_batched &
             ( itrans, n, nrhs, da_array, lda, dipiv_array, db_array, ldb, batchcount, magma_queue )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[LinearSolveBatched] Data not present on device'
      IF ( .not. device_is_present( ha, mydevice, sizeof_a ) ) &
        WRITE(*,*) '[LinearSolveBatched]   A missing'
      IF ( .not. device_is_present( hb, mydevice, sizeof_b ) ) &
        WRITE(*,*) '[LinearSolveBatched]   B missing'
      IF ( .not. device_is_present( hipiv, mydevice, sizeof_ipiv ) ) &
        WRITE(*,*) '[LinearSolveBatched]   ipiv missing'
      IF ( .not. device_is_present( hinfo, mydevice, sizeof_info ) ) &
        WRITE(*,*) '[LinearSolveBatched]   info missing'
#endif
#endif

      DO i = 1, batchcount
        osa = (i-1) * n + 1
        osb = (i-1) * nrhs + 1
        CALL DGETRF &
               ( n, n, a(1,osa), lda, ipiv(osa), info(i) )
        CALL DGETRS &
               ( trans, n, nrhs, a(1,osa), lda, ipiv(osa), b(1,osb), ldb, info(i) )
      END DO

    END IF

  END SUBROUTINE LinearSolveBatched


#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
  SUBROUTINE SmallDGEMMBatched_GPU &
    ( m, n, k, alpha, beta, lda, ldb, ldc, batchcount, a, b, c )
    ! Flat GPU strided-batched DGEMM for small (m <= 64, k <= 64) matrices
    ! already resident on device (e.g. DG prolongation/restriction). Avoids
    ! hipBLAS/cuBLAS dispatch, dev_ptr lookups, and explicit stream_sync.
    INTEGER,  INTENT(in)    :: m, n, k, lda, ldb, ldc, batchcount
    REAL(DP), INTENT(in)    :: alpha, beta
    REAL(DP), INTENT(in)    :: a(lda, k, batchcount)
    REAL(DP), INTENT(in)    :: b(ldb, n, batchcount)
    REAL(DP), INTENT(inout) :: c(ldc, n, batchcount)

    INTEGER  :: nTotal, iTotal, iRem, iRow, jCol, iBatch, p
    REAL(DP) :: Acc

    nTotal = m * n * batchcount
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP MAP( alloc: a, b, c ) &
    !$OMP PRIVATE( iRem, iRow, jCol, iBatch, p, Acc ) &
    !$OMP FIRSTPRIVATE( nTotal, m, n, k, alpha, beta )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iRem, iRow, jCol, iBatch, p, Acc ) &
    !$ACC FIRSTPRIVATE( nTotal, m, n, k, alpha, beta ) &
    !$ACC PRESENT( a, b, c )
#endif
    DO iTotal = 1, nTotal
      iRem   = iTotal - 1
      iRow   = MOD( iRem, m ) + 1
      iRem   = iRem / m
      jCol   = MOD( iRem, n ) + 1
      iBatch = iRem / n + 1
      Acc    = Zero
      DO p = 1, k
        Acc = Acc + a(iRow, p, iBatch) * b(p, jCol, iBatch)
      END DO
      IF ( beta == Zero ) THEN
        c(iRow, jCol, iBatch) = alpha * Acc
      ELSE
        c(iRow, jCol, iBatch) = alpha * Acc + beta * c(iRow, jCol, iBatch)
      END IF
    END DO
  END SUBROUTINE SmallDGEMMBatched_GPU


  SUBROUTINE SmallLinearSolveBatched_GPU &
    ( n, nrhs, lda, ldb, batchcount, a, ipiv, b, info )
    ! Flat GPU partial-pivoting LU factorization + parallel RHS triangular solve
    ! for small (n <= 16) device-resident systems (e.g. DG mass-matrix solves
    ! in RefineX/CoarsenX). Eliminates rocblas_trsm_small_left_device,
    ! hipblasDgetrf/Dgetrs dispatch, dev_ptr loops, and stream_sync.
    INTEGER,  INTENT(in)    :: n, nrhs, lda, ldb, batchcount
    REAL(DP), INTENT(inout) :: a(lda, n, batchcount)
    INTEGER,  INTENT(out)   :: ipiv(n, batchcount)
    REAL(DP), INTENT(inout) :: b(ldb, nrhs, batchcount)
    INTEGER,  INTENT(out)   :: info(batchcount)

    INTEGER  :: iBatch, i, j, k, iPivLoc, iTotal, nTotal, iRhs
    REAL(DP) :: MaxAbs, ValAbs, Tmp, DiagInv, Factor, SumVal
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkF, nTeamsF
    nChunkF = MERGE( 1, 64, batchcount <= 256 )
    nTeamsF = ( batchcount + nChunkF - 1 ) / nChunkF
#endif

    ! Kernel 1: Partial-pivoting LU factorization (DGETRF semantics) per batch.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsF) DIST_SCHEDULE(STATIC, nChunkF) &
    !$OMP MAP( alloc: a, ipiv, info ) &
    !$OMP PRIVATE( i, j, k, iPivLoc, MaxAbs, ValAbs, Tmp, DiagInv, Factor ) &
    !$OMP FIRSTPRIVATE( n, batchcount )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( i, j, k, iPivLoc, MaxAbs, ValAbs, Tmp, DiagInv, Factor ) &
    !$ACC FIRSTPRIVATE( n, batchcount ) &
    !$ACC PRESENT( a, ipiv, info )
#endif
    DO iBatch = 1, batchcount
      info(iBatch) = 0
      DO k = 1, n
        iPivLoc = k
        MaxAbs  = ABS( a(k, k, iBatch) )
        DO i = k + 1, n
          ValAbs = ABS( a(i, k, iBatch) )
          IF ( ValAbs > MaxAbs ) THEN
            MaxAbs  = ValAbs
            iPivLoc = i
          END IF
        END DO
        ipiv(k, iBatch) = iPivLoc
        IF ( MaxAbs == Zero ) THEN
          IF ( info(iBatch) == 0 ) info(iBatch) = k
          CYCLE
        END IF
        IF ( iPivLoc /= k ) THEN
          DO j = 1, n
            Tmp                = a(k, j, iBatch)
            a(k, j, iBatch)    = a(iPivLoc, j, iBatch)
            a(iPivLoc, j, iBatch) = Tmp
          END DO
        END IF
        DiagInv = One / a(k, k, iBatch)
        DO i = k + 1, n
          Factor          = a(i, k, iBatch) * DiagInv
          a(i, k, iBatch) = Factor
          DO j = k + 1, n
            a(i, j, iBatch) = a(i, j, iBatch) - Factor * a(k, j, iBatch)
          END DO
        END DO
      END DO
    END DO

    ! Kernel 2: Parallel per-(iBatch, iRhs) row permutation + L\ and U\ solve.
    nTotal = batchcount * nrhs
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP MAP( alloc: a, ipiv, b, info ) &
    !$OMP PRIVATE( iBatch, iRhs, i, j, k, iPivLoc, Tmp, SumVal ) &
    !$OMP FIRSTPRIVATE( n, nrhs, nTotal )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iBatch, iRhs, i, j, k, iPivLoc, Tmp, SumVal ) &
    !$ACC FIRSTPRIVATE( n, nrhs, nTotal ) &
    !$ACC PRESENT( a, ipiv, b, info )
#endif
    DO iTotal = 1, nTotal
      iBatch = ( iTotal - 1 ) / nrhs + 1
      iRhs   = iTotal - ( iBatch - 1 ) * nrhs
      IF ( info(iBatch) /= 0 ) CYCLE
      DO k = 1, n
        iPivLoc = ipiv(k, iBatch)
        IF ( iPivLoc /= k ) THEN
          Tmp                     = b(k, iRhs, iBatch)
          b(k, iRhs, iBatch)      = b(iPivLoc, iRhs, iBatch)
          b(iPivLoc, iRhs, iBatch) = Tmp
        END IF
      END DO
      DO i = 2, n
        SumVal = b(i, iRhs, iBatch)
        DO j = 1, i - 1
          SumVal = SumVal - a(i, j, iBatch) * b(j, iRhs, iBatch)
        END DO
        b(i, iRhs, iBatch) = SumVal
      END DO
      DO i = n, 1, -1
        SumVal = b(i, iRhs, iBatch)
        DO j = i + 1, n
          SumVal = SumVal - a(i, j, iBatch) * b(j, iRhs, iBatch)
        END DO
        b(i, iRhs, iBatch) = SumVal / a(i, i, iBatch)
      END DO
    END DO
  END SUBROUTINE SmallLinearSolveBatched_GPU
#endif


  SUBROUTINE LinearFactorBatched( n, a, lda, ipiv, info, batchcount, status )

    INTEGER, INTENT(in) :: n, lda, batchcount
    REAL(DP), TARGET, INTENT(inout) :: a(lda,*)
    INTEGER, TARGET, INTENT(out) :: ipiv(*), info(*)
    INTEGER, INTENT(out) :: status
    TYPE(C_PTR), TARGET :: da(batchcount), dpiv(batchcount)
    TYPE(C_PTR) :: pa, pp, pi
    INTEGER :: i
    INTEGER(C_INT64_T) :: sa, sp
    LOGICAL :: on_device

    ! Separate factor and apply interfaces let several RHS blocks and
    ! iterative refinement reuse ONE vendor factorization. Factor INFO is
    ! never overwritten by a subsequent successful GETRS call.
    status = 0
    on_device = device_is_present(C_LOC(a(1,1)),mydevice, &
                   INT(lda*n*batchcount,C_SIZE_T)*C_SIZEOF(0.0_DP)) &
      .AND. device_is_present(C_LOC(ipiv(1)),mydevice, &
                   INT(n*batchcount,C_SIZE_T)*C_SIZEOF(0)) &
      .AND. device_is_present(C_LOC(info(1)),mydevice, &
                   INT(batchcount,C_SIZE_T)*C_SIZEOF(0))
    IF( on_device )THEN
      DO i = 1, batchcount
        da(i) = dev_ptr(a(1,(i-1)*n+1))
        dpiv(i) = dev_ptr(ipiv((i-1)*n+1))
      END DO
      pi = dev_ptr(info(1))
#if defined(THORNADO_LA_CUBLAS) || defined(THORNADO_LA_MAGMA)
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA MAP(to: da,dpiv)
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA COPYIN(da,dpiv)
#endif
      pa = dev_ptr(da(1))
      pp = dev_ptr(dpiv(1))
#endif
#if defined(THORNADO_LA_CUBLAS)
      status = cublasDgetrfBatched(cublas_handle,n,pa,lda,dpiv(1),pi,batchcount)
#elif defined(THORNADO_LA_ROCM)
      sa = INT(lda,C_INT64_T)*n
      sp = n
      status = hipblasDgetrfStridedBatched &
        (hipblas_handle,n,da(1),lda,sa,dpiv(1),sp,pi,batchcount)
#elif defined(THORNADO_LA_MAGMA)
      CALL magma_dgetrf_batched(n,n,pa,lda,pp,pi,batchcount,magma_queue)
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH
      CALL DGETRF_BATCH_STRIDED(n,n,a,lda,lda*n,ipiv,n,batchcount,info)
#else
      status = -1001
#endif
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      CALL stream_sync(stream)
#endif
#if defined(THORNADO_LA_CUBLAS) || defined(THORNADO_LA_MAGMA)
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP(release: da,dpiv)
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA DELETE(da,dpiv)
#endif
#endif
    ELSE
#if defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
      DO i = 1, batchcount
        CALL DGETRF(n,n,a(1,(i-1)*n+1),lda,ipiv((i-1)*n+1),info(i))
      END DO
    END IF

  END SUBROUTINE LinearFactorBatched


  SUBROUTINE LinearApplyBatched( trans, n, nrhs, a, lda, ipiv, b, ldb, batchcount, status )

    CHARACTER, INTENT(in) :: trans
    INTEGER, INTENT(in) :: n, nrhs, lda, ldb, batchcount
    REAL(DP), TARGET, INTENT(in) :: a(lda,*)
    INTEGER, TARGET, INTENT(in) :: ipiv(*)
    REAL(DP), TARGET, INTENT(inout) :: b(ldb,*)
    INTEGER, INTENT(out) :: status
    TYPE(C_PTR), TARGET :: da(batchcount), db(batchcount), dpiv(batchcount)
    TYPE(C_PTR) :: pa, pb, pp
    INTEGER(C_INT), TARGET :: solve_status
    INTEGER, TARGET :: batch_info(batchcount)
    INTEGER(C_INT) :: itrans
    INTEGER(C_INT64_T) :: sa, sb, sp
    INTEGER :: i, local_status
    LOGICAL :: on_device

    status = 0
    solve_status = 0
    on_device = device_is_present(C_LOC(a(1,1)),mydevice, &
                  INT(lda*n*batchcount,C_SIZE_T)*C_SIZEOF(0.0_DP)) &
      .AND. device_is_present(C_LOC(b(1,1)),mydevice, &
                  INT(ldb*nrhs*batchcount,C_SIZE_T)*C_SIZEOF(0.0_DP)) &
      .AND. device_is_present(C_LOC(ipiv(1)),mydevice, &
                  INT(n*batchcount,C_SIZE_T)*C_SIZEOF(0))
    IF( on_device )THEN
      DO i = 1, batchcount
        da(i) = dev_ptr(a(1,(i-1)*n+1))
        db(i) = dev_ptr(b(1,(i-1)*nrhs+1))
        dpiv(i) = dev_ptr(ipiv((i-1)*n+1))
      END DO
      itrans = itrans_from_char(trans)
#if defined(THORNADO_LA_CUBLAS) || defined(THORNADO_LA_MAGMA)
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA MAP(to: da,db,dpiv)
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA COPYIN(da,db,dpiv)
#endif
      pa = dev_ptr(da(1))
      pb = dev_ptr(db(1))
      pp = dev_ptr(dpiv(1))
#endif
#if defined(THORNADO_LA_CUBLAS)
      status = cublasDgetrsBatched &
        (cublas_handle,itrans,n,nrhs,pa,lda,dpiv(1),pb,ldb,C_LOC(solve_status),batchcount)
#elif defined(THORNADO_LA_ROCM)
      sa = INT(lda,C_INT64_T)*n
      sb = INT(ldb,C_INT64_T)*nrhs
      sp = n
      status = hipblasDgetrsStridedBatched &
        (hipblas_handle,itrans,n,nrhs,da(1),lda,sa,dpiv(1),sp,db(1),ldb,sb, &
         C_LOC(solve_status),batchcount)
#elif defined(THORNADO_LA_MAGMA)
      CALL magma_dgetrs_batched(itrans,n,nrhs,pa,lda,pp,pb,ldb,batchcount,magma_queue)
#elif defined(THORNADO_LA_ONEMKL)
      ! GETRS has per-system INFO and a batch-size argument, unlike CUDA.
      ! See Intel oneMKL Fortran ?getrs_batch_strided reference.
    !$OMP TARGET ENTER DATA MAP(alloc:batch_info)
    !$OMP DISPATCH
      CALL DGETRS_BATCH_STRIDED(trans,n,nrhs,a,lda,lda*n,ipiv,n,b,ldb,ldb*nrhs,batchcount,batch_info)
    !$OMP TARGET EXIT DATA MAP(from:batch_info)
      solve_status = MAXVAL(ABS(batch_info))
#else
      status = -1001
#endif
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OACC)
      CALL stream_sync(stream)
#endif
      IF( status == 0 ) status = solve_status
#if defined(THORNADO_LA_CUBLAS) || defined(THORNADO_LA_MAGMA)
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP(release: da,db,dpiv)
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA DELETE(da,db,dpiv)
#endif
#endif
    ELSE
#if defined(THORNADO_OMP)
    !$OMP PARALLEL DO PRIVATE(local_status) REDUCTION(max: status)
#endif
      DO i = 1, batchcount
        CALL DGETRS(trans,n,nrhs,a(1,(i-1)*n+1),lda,ipiv((i-1)*n+1), &
                    b(1,(i-1)*nrhs+1),ldb,local_status)
        status = MAX(status,ABS(local_status))
      END DO
    END IF

  END SUBROUTINE LinearApplyBatched


  SUBROUTINE MatrixVectorMultiply( trans, m, n, alpha, a, lda, x, incx, beta, y, incy )

    CHARACTER                          :: trans
    INTEGER                            :: m, n, lda, incx, incy
    REAL(DP)                           :: alpha, beta
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(*)    , TARGET :: x
    REAL(DP), DIMENSION(*)    , TARGET :: y

    INTEGER                            :: ierr, lenx, leny
    INTEGER(C_INT)                     :: itrans
    INTEGER(C_SIZE_T)                  :: sizeof_a, sizeof_x, sizeof_y
    REAL(DP), DIMENSION(:,:), POINTER  :: pa
    REAL(DP), DIMENSION(:)  , POINTER  :: px, py
    TYPE(C_PTR)                        :: ha, hx, hy
    TYPE(C_PTR)                        :: da, dx, dy
    LOGICAL                            :: data_on_device

    data_on_device = .false.

    IF ( trans == 'T' ) THEN
      lenx = m
      leny = n
    ELSE
      lenx = n
      leny = m
    END IF

    sizeof_a = m * n * c_sizeof(0.0_DP)
    sizeof_x = lenx * c_sizeof(0.0_DP)
    sizeof_y = leny * c_sizeof(0.0_DP)

    pa => a(:,1:n)
    px => x(1:lenx)
    py => y(1:leny)

    ha = C_LOC( pa )
    hx = C_LOC( px )
    hy = C_LOC( py )

    data_on_device = device_is_present( ha, mydevice, sizeof_a ) &
               .AND. device_is_present( hx, mydevice, sizeof_x ) &
               .AND. device_is_present( hy, mydevice, sizeof_y )

    IF ( data_on_device ) THEN

      itrans = itrans_from_char( trans )

      da = dev_ptr( pa(1,1) )
      dx = dev_ptr( px(1) )
      dy = dev_ptr( py(1) )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cublasDgemv_v2 &
             ( cublas_handle, itrans, m, n, alpha, da, lda, dx, incx, beta, dy, incy )
#elif defined(THORNADO_LA_ROCM)
      !CALL rocblasCheck( rocblas_dgemv &
      !       ( rocblas_handle, itrans, m, n, alpha, da, lda, dx, incx, beta, dy, incy ) )
      CALL hipblasCheck( hipblasDgemv &
             ( hipblas_handle, itrans, m, n, alpha, da, lda, dx, incx, beta, dy, incy ) )
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH
      CALL DGEMV &
             ( trans, m, n, alpha, a, lda, x, incx, beta, y, incy )
#elif defined(THORNADO_LA_MAGMA)
      CALL magma_dgemv &
             ( itrans, m, n, alpha, da, lda, dx, incx, beta, dy, incy, magma_queue )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[MatrixVectorMultiply] Data not present on device'
      IF ( .not. device_is_present( ha, mydevice, sizeof_a ) ) &
        WRITE(*,*) '[MatrixVectorMultiply]   A missing'
      IF ( .not. device_is_present( hx, mydevice, sizeof_x ) ) &
        WRITE(*,*) '[MatrixVectorMultiply]   x missing'
      IF ( .not. device_is_present( hy, mydevice, sizeof_y ) ) &
        WRITE(*,*) '[MatrixVectorMultiply]   y missing'
#endif
#endif

      CALL DGEMV &
             ( trans, m, n, alpha, a, lda, x, incx, beta, y, incy )

    END IF

  END SUBROUTINE MatrixVectorMultiply


  SUBROUTINE MatrixDiagScale( m, n, a, lda, x, incx, c, ldc )

    CHARACTER                          :: trans
    INTEGER                            :: m, n, lda, incx, ldc
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(ldc,*), TARGET :: c
    REAL(DP), DIMENSION(*)    , TARGET :: x

    INTEGER                            :: ierr, info, i, j, ix
    INTEGER(C_SIZE_T)                  :: sizeof_a, sizeof_c, sizeof_x
    REAL(DP), DIMENSION(:,:), POINTER  :: pa, pc
    REAL(DP), DIMENSION(:)  , POINTER  :: px
    TYPE(C_PTR)                        :: ha, hx, hc
    TYPE(C_PTR)                        :: da, dx, dc
    LOGICAL                            :: data_on_device

    data_on_device = .false.

    sizeof_a = m * n * c_sizeof(0.0_DP)
    sizeof_c = m * n * c_sizeof(0.0_DP)
    sizeof_x = m * c_sizeof(0.0_DP)

    pa => a(:,1:n)
    pc => c(:,1:n)
    px => x(1:m)

    ha = C_LOC( pa )
    hc = C_LOC( pc )
    hx = C_LOC( px )

    data_on_device = device_is_present( ha, mydevice, sizeof_a ) &
               .AND. device_is_present( hc, mydevice, sizeof_c ) &
               .AND. device_is_present( hx, mydevice, sizeof_x )

    IF ( data_on_device ) THEN

      da = dev_ptr( pa(1,1) )
      dc = dev_ptr( pc(1,1) )
      dx = dev_ptr( px(1) )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cublasDdgmm &
             ( cublas_handle, CUBLAS_SIDE_LEFT, m, n, da, lda, dx, incx, dc, ldc )
#elif defined(THORNADO_LA_ROCM)
      !CALL rocblasCheck( rocblas_ddgmm &
      !       ( rocblas_handle, rocblas_side_left, m, n, da, lda, dx, incx, dc, ldc ) )
      CALL hipblasCheck( hipblasDdgmm &
             ( hipblas_handle, hipblas_SIDE_LEFT, m, n, da, lda, dx, incx, dc, ldc ) )
#elif defined(THORNADO_LA_ONEMKL)
      !!$OMP DISPATCH
      !CALL DDGMM &
      !       ( 'L', m, n, a, lda, x, incx, c, ldc )
#elif defined(THORNADO_LA_MAGMA)
      CALL magmablas_dlacpy &
             ( MagmaFull, m, n, da, lda, dc, ldc, magma_queue )
      CALL magmablas_dlascl2 &
             ( MagmaFull, m, n, dx, dc, ldc, magma_queue, info )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[MatrixDiagScale] Data not present on device'
      IF ( .not. device_is_present( ha, mydevice, sizeof_a ) ) &
        WRITE(*,*) '[MatrixDiagScale]   A missing'
      IF ( .not. device_is_present( hc, mydevice, sizeof_c ) ) &
        WRITE(*,*) '[MatrixDiagScale]   C missing'
      IF ( .not. device_is_present( hx, mydevice, sizeof_x ) ) &
        WRITE(*,*) '[MatrixDiagScale]   x missing'
#endif
#endif

      IF ( incx == 1 ) THEN
        DO j = 1, n
          DO i = 1, m
            c(i,j) = a(i,j) * x(i)
          END DO
        END DO
      ELSE
        DO j = 1, n
          ix = 1
          IF ( incx < 0 ) ix = (-m+1)*incx + 1
          DO i = 1, m
            c(i,j) = a(i,j) * x(ix)
            ix = ix + incx
          END DO
        END DO
      END IF

    END IF

  END SUBROUTINE MatrixDiagScale


  SUBROUTINE LinearLeastSquares_LWORK( trans, m, n, nrhs, a, lda, b, ldb, work, lwork )

    CHARACTER                          :: trans
    INTEGER                            :: m, n, nrhs, lda, ldb, lwork
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(ldb,*), TARGET :: b
    REAL(DP), DIMENSION(*)    , TARGET :: work

    INTEGER                            :: ierr, info, max_mn
    INTEGER(C_INT)                     :: itrans
    INTEGER(C_SIZE_T)                  :: sizeof_a, sizeof_b, sizeof_work
    REAL(DP), DIMENSION(:,:), POINTER  :: pa, pb
    REAL(DP), DIMENSION(:)  , POINTER  :: pwork
    TYPE(C_PTR)                        :: ha, hb, hwork
    TYPE(C_PTR)                        :: da, db

    lwork = -1

    max_mn = MAX(m,n)

    sizeof_a = m * n * c_sizeof(0.0_DP)
    sizeof_b = max_mn * nrhs * c_sizeof(0.0_DP)
    sizeof_work = lwork * c_sizeof(0.0_DP)

    pa => a(:,1:n)
    pb => b(:,1:nrhs)
    pwork => work(1:lwork)

    ha = C_LOC( pa )
    hb = C_LOC( pb )
    hwork = C_LOC( pwork )

    da = dev_ptr( pa(1,1) )
    db = dev_ptr( pb(1,1) )

    itrans = itrans_from_char( trans )

#if defined(THORNADO_LA_CUBLAS)
    ierr = cusolverDnDgeqrf_bufferSize &
           ( cusolver_handle, m, n, da, lda, lwork )
#elif defined(THORNADO_LA_ROCM)
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH
    CALL DGELS &
           ( trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info )
    !$OMP TARGET UPDATE FROM( work(1) )
    lwork = INT( work(1) )
#elif defined(THORNADO_LA_MAGMA)
    CALL magma_dgels_gpu &
           ( itrans, m, n, nrhs, da, lda, db, ldb, hwork, lwork, info )
    lwork = INT( work(1) )
#else
    CALL DGELS &
           ( trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info )
    lwork = INT( work(1) )
#endif

  END SUBROUTINE LinearLeastSquares_LWORK


  SUBROUTINE LinearLeastSquares( trans, m, n, nrhs, a, lda, b, ldb, tau, work, lwork, info )

    CHARACTER                          :: trans
    INTEGER                            :: m, n, nrhs, lda, ldb, lwork
    INTEGER                   , TARGET :: info
    REAL(DP), DIMENSION(lda,*), TARGET :: a
    REAL(DP), DIMENSION(ldb,*), TARGET :: b
    REAL(DP), DIMENSION(*)    , TARGET :: tau
    REAL(DP), DIMENSION(*)    , TARGET :: work

    INTEGER                            :: ierr, max_mn, min_mn
    INTEGER(C_INT)                     :: itrans
    INTEGER(C_SIZE_T)                  :: sizeof_a, sizeof_b, sizeof_tau, sizeof_work, sizeof_info
    REAL(DP), DIMENSION(:,:), POINTER  :: pa, pb
    REAL(DP), DIMENSION(:)  , POINTER  :: ptau, pwork
    INTEGER                 , POINTER  :: pinfo
    TYPE(C_PTR)                        :: ha, hb, htau, hwork, hinfo
    TYPE(C_PTR)                        :: da, db, dtau, dwork, dinfo
    LOGICAL                            :: data_on_device

    data_on_device = .false.
    max_mn = MAX(m,n)
    min_mn = MIN(m,n)

    sizeof_a = m * n * c_sizeof(0.0_DP)
    sizeof_b = max_mn * nrhs * c_sizeof(0.0_DP)
    sizeof_tau = min_mn * c_sizeof(0.0_DP)
    sizeof_work = lwork * c_sizeof(0.0_DP)
    sizeof_info = c_sizeof(info)

    pa => a(:,1:n)
    pb => b(:,1:nrhs)
    ptau => tau(1:min_mn)
    pwork => work(1:lwork)
    pinfo => info

    ha = C_LOC( pa )
    hb = C_LOC( pb )
    htau = C_LOC( ptau )
    hwork = C_LOC( pwork )
    hinfo = C_LOC( pinfo )

    data_on_device = device_is_present( ha,    mydevice, sizeof_a    ) &
               .AND. device_is_present( hb,    mydevice, sizeof_b    ) &
               .AND. device_is_present( htau,  mydevice, sizeof_tau  ) &
               .AND. device_is_present( hwork, mydevice, sizeof_work ) &
               .AND. device_is_present( hinfo, mydevice, sizeof_info )

    IF ( data_on_device ) THEN

      itrans = itrans_from_char( trans )

      da = dev_ptr( pa(1,1) )
      db = dev_ptr( pb(1,1) )
      dtau = dev_ptr( ptau(1) )
      dwork = dev_ptr( pwork(1) )
      dinfo = dev_ptr( pinfo )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cusolverDnDgeqrf &
             ( cusolver_handle, m, n, da, lda, dtau, dwork, lwork, dinfo )
      ierr = cusolverDnDormqr &
             ( cusolver_handle, &
               CUBLAS_SIDE_LEFT, CUBLAS_OP_T, &
               m, nrhs, n, da, lda, dtau, db, ldb, dwork, lwork, dinfo )

      IF ( nrhs == 1 ) THEN

        ierr = cublasDtrsv_v2 &
               ( cublas_handle, &
                 CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, &
                 n, da, lda, db, 1 )

      ELSE

        ierr = cublasDtrsm_v2 &
               ( cublas_handle, &
                 CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, &
                 n, nrhs, One, da, lda, db, ldb )

      END IF
#elif defined(THORNADO_LA_ROCM)
      CALL rocsolverCheck( rocsolver_dgeqrf &
             ( rocsolver_handle, m, n, da, lda, dtau ) )
      CALL rocsolverCheck( rocsolver_dormqr &
             ( rocsolver_handle, &
               rocblas_side_left, rocblas_operation_transpose, &
               m, nrhs, n, da, lda, dtau, db, ldb ) )

      IF ( nrhs == 1 ) THEN

        !CALL rocblasCheck( rocblas_dtrsv &
        !       ( rocblas_handle, &
        !         rocblas_fill_upper, rocblas_operation_none, rocblas_diagonal_non_unit, &
        !         n, da, lda, db, 1 ) )
        CALL hipblasCheck( hipblasDtrsv &
               ( hipblas_handle, &
                 HIPBLAS_FILL_MODE_UPPER, HIPBLAS_OP_N, HIPBLAS_DIAG_NON_UNIT, &
                 n, da, lda, db, 1 ) )

      ELSE

        !CALL rocblasCheck( rocblas_dtrsm &
        !       ( rocblas_handle, &
        !         rocblas_side_left, rocblas_fill_upper, &
        !         rocblas_operation_none, rocblas_diagonal_non_unit, &
        !         n, nrhs, One, da, lda, db, ldb ) )
        CALL hipblasCheck( hipblasDtrsm &
               ( hipblas_handle, &
                 HIPBLAS_SIDE_LEFT, HIPBLAS_FILL_MODE_UPPER, HIPBLAS_OP_N, HIPBLAS_DIAG_NON_UNIT, &
                 n, nrhs, One, da, lda, db, ldb ) )

      END IF
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH
      CALL DGELS &
             ( trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info )
#elif defined(THORNADO_LA_MAGMA)
      CALL magma_dgels_gpu &
             ( itrans, m, n, nrhs, da, lda, db, ldb, hwork, lwork, info )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[LinearLeastSquares] Data not present on device'
      IF ( .not. device_is_present( ha, mydevice, sizeof_a ) ) &
        WRITE(*,*) '[LinearLeastSquares]   A missing'
      IF ( .not. device_is_present( hb, mydevice, sizeof_b ) ) &
        WRITE(*,*) '[LinearLeastSquares]   b missing'
      IF ( .not. device_is_present( htau, mydevice, sizeof_tau ) ) &
        WRITE(*,*) '[LinearLeastSquares]   tau missing'
      IF ( .not. device_is_present( hwork, mydevice, sizeof_work ) ) &
        WRITE(*,*) '[LinearLeastSquares]   work missing'
      IF ( .not. device_is_present( hinfo, mydevice, sizeof_info ) ) &
        WRITE(*,*) '[LinearLeastSquares]   info missing'
#endif
#endif

      CALL DGELS &
             ( trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info )

    END IF

  END SUBROUTINE LinearLeastSquares


  SUBROUTINE VectorDotProductBatched( n, x, incx, stridex, y, incy, stridey, batchcount, xy )

    INTEGER                         :: n, incx, incy, stridex, stridey, batchcount
    REAL(DP), DIMENSION(*), TARGET  :: x, y, xy

    INTEGER                         :: ierr, i
    INTEGER(C_INT64_T)              :: stridex_64, stridey_64
    INTEGER(C_SIZE_T)               :: sizeof_x, sizeof_y, sizeof_xy
    REAL(DP), DIMENSION(:), POINTER :: px, py, pxy
    TYPE(C_PTR)                     :: hx, hy, hxy
    TYPE(C_PTR)                     :: dx, dy, dxy
    INTEGER                         :: osx, osy
    LOGICAL                         :: data_on_device
    REAL(DP), EXTERNAL              :: DDOT

    data_on_device = .false.
    sizeof_x  = n * batchcount * c_sizeof(0.0_DP)
    sizeof_y  = n * batchcount * c_sizeof(0.0_DP)
    sizeof_xy = batchcount * c_sizeof(0.0_DP)

    px => x(1:n*batchcount)
    py => y(1:n*batchcount)
    pxy => xy(1:batchcount)

    hx = C_LOC( px )
    hy = C_LOC( py )
    hxy = C_LOC( pxy )

    data_on_device = device_is_present( hx,  mydevice, sizeof_x  ) &
               .AND. device_is_present( hy,  mydevice, sizeof_y  ) &
               .AND. device_is_present( hxy, mydevice, sizeof_xy )

    IF ( data_on_device ) THEN

      dx = dev_ptr( px(1) )
      dy = dev_ptr( py(1) )
      dxy = dev_ptr( pxy(1) )

#if defined(THORNADO_LA_CUBLAS)
      ! Currently unavailable
      !ierr = cublasDdot_v2( cublas_handle, n, dx, incx, xnorm )
#elif defined(THORNADO_LA_ROCM)
      ! Currently unavailable
      stridex_64 = stridex
      stridey_64 = stridey
      CALL rocblasCheck( rocblas_ddot_strided_batched &
             ( rocblas_handle, n, dx, incx, stridex_64, dy, incy, stridey_64, batchcount, hxy ) )
#elif defined(THORNADO_LA_ONEMKL)
#elif defined(THORNADO_LA_MAGMA)
      ! Currently unavailable
      !xnorm = magma_ddot( n, dx, incx, magma_queue )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[VectorDotProductBatched] Data not present on device'
      IF ( .not. device_is_present( hx, mydevice, sizeof_x ) ) &
        WRITE(*,*) '[VectorDotProductBatched]   x missing'
      IF ( .not. device_is_present( hy, mydevice, sizeof_y ) ) &
        WRITE(*,*) '[VectorDotProductBatched]   y missing'
      IF ( .not. device_is_present( hxy, mydevice, sizeof_xy ) ) &
        WRITE(*,*) '[VectorDotProductBatched]  xy missing'
#endif
#endif

      DO i = 1, batchcount
        osx = (i-1) * n + 1
        osy = (i-1) * n + 1
        xy(i) = DDOT( n, x(osx), incx, y(osy), incy )
      END DO

    END IF

  END SUBROUTINE VectorDotProductBatched


  SUBROUTINE VectorNorm2( n, x, incx, xnorm )

    INTEGER                         :: n, incx
    REAL(DP), DIMENSION(*), TARGET  :: x
    REAL(DP),               TARGET  :: xnorm

    INTEGER                         :: ierr
    INTEGER(C_SIZE_T)               :: sizeof_x
    REAL(DP), DIMENSION(:), POINTER :: px
    REAL(DP),               POINTER :: pxnorm
    TYPE(C_PTR)                     :: hx, hxnorm
    TYPE(C_PTR)                     :: dx, dxnorm
    LOGICAL                         :: data_on_device
    REAL(DP), EXTERNAL              :: DNRM2

    data_on_device = .false.
    sizeof_x = n * c_sizeof(0.0_DP)

    px => x(1:n)
    pxnorm => xnorm

    hx = C_LOC( px )
    hxnorm = C_LOC( pxnorm )

    data_on_device = device_is_present( hx, mydevice, sizeof_x )

    IF ( data_on_device ) THEN

      dx = dev_ptr( px(1) )
      dxnorm = dev_ptr( pxnorm )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cublasDnrm2_v2( cublas_handle, n, dx, incx, xnorm )
#elif defined(THORNADO_LA_ROCM)
      ! Currently unavailable
      !CALL rocblasCheck( rocblas_dnrm2( rocblas_handle, n, dx, incx, xnorm ) )
      CALL hipblasCheck( hipblasDnrm2( hipblas_handle, n, dx, incx, hxnorm ) )
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH
      xnorm = DNRM2( n, x, incx )
#elif defined(THORNADO_LA_MAGMA)
      xnorm = magma_dnrm2( n, dx, incx, magma_queue )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[VectorNorm2] Data not present on device'
      IF ( .not. device_is_present( hx, mydevice, sizeof_x ) ) &
        WRITE(*,*) '[VectorNorm2]   x missing'
#endif
#endif

      xnorm = DNRM2( n, x, incx )

    END IF

  END SUBROUTINE VectorNorm2


  SUBROUTINE VectorNorm2_Kernel( n, x, incx, xnorm )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER                         :: n, incx
    REAL(DP), DIMENSION(*), TARGET  :: x
    REAL(DP)                        :: xnorm

    INTEGER                         :: ix
    REAL(DP)                        :: xscale, xssq, absxi

    IF ( n < 1 .OR. incx < 1 ) THEN
      xnorm = 0.0d0
    ELSE IF ( n == 1 ) THEN
      xnorm = ABS( x(1) )
    ELSE
      xscale = 0.0d0
      xssq = 1.0d0
      DO ix = 1, 1 + (n-1)*incx, incx
        IF ( x(ix) /= 0.0d0 ) THEN
          absxi = ABS( x(ix) )
          IF ( xscale < absxi ) THEN
            xssq = 1.0d0 + xssq * (xscale/absxi)**2
            xscale = absxi
          ELSE
            xssq = xssq + (absxi/xscale)**2
          END IF
        END IF
      END DO
      xnorm = xscale * SQRT(xssq)
    END IF

  END SUBROUTINE VectorNorm2_Kernel


  SUBROUTINE VectorVectorAdd( n, alpha, x, incx, y, incy )

    INTEGER                         :: n, incx, incy
    REAL(DP)                        :: alpha
    REAL(DP), DIMENSION(*), TARGET  :: x, y

    INTEGER                         :: ierr
    INTEGER(C_SIZE_T)               :: sizeof_x, sizeof_y
    REAL(DP), DIMENSION(:), POINTER :: px, py
    TYPE(C_PTR)                     :: hx, hy
    TYPE(C_PTR)                     :: dx, dy
    LOGICAL                         :: data_on_device

    data_on_device = .false.

    sizeof_x = n * c_sizeof(0.0_DP)
    sizeof_y = n * c_sizeof(0.0_DP)

    px => x(1:n)
    py => y(1:n)

    hx = C_LOC( px )
    hy = C_LOC( py )

    data_on_device = device_is_present( hx, mydevice, sizeof_x ) &
               .AND. device_is_present( hy, mydevice, sizeof_y )

    IF ( data_on_device ) THEN

      dx = dev_ptr( px(1) )
      dy = dev_ptr( py(1) )

#if defined(THORNADO_LA_CUBLAS)
      ierr = cublasDaxpy_v2( cublas_handle, n, alpha, dx, incx, dy, incy )
#elif defined(THORNADO_LA_ROCM)
      !CALL rocblasCheck( rocblas_daxpy( rocblas_handle, n, alpha, dx, incx, dy, incy ) )
      CALL hipblasCheck( hipblasDaxpy( hipblas_handle, n, alpha, dx, incx, dy, incy ) )
#elif defined(THORNADO_LA_ONEMKL)
    !$OMP DISPATCH
      CALL DAXPY( n, alpha, x, incx, y, incy )
#elif defined(THORNADO_LA_MAGMA)
      CALL magma_daxpy( n, alpha, dx, incx, dy, incy, magma_queue )
#endif
#if defined(THORNADO_OMP_OL)
      CALL stream_sync( stream )
#endif

    ELSE

#if defined(THORNADO_DEBUG_LA)
#if defined(THORNADO_GPU)
      WRITE(*,*) '[VectorVectorAdd] Data not present on device'
      IF ( .not. device_is_present( hx, mydevice, sizeof_x ) ) &
        WRITE(*,*) '[VectorVectorAdd]   x missing'
#endif
#endif

      CALL DAXPY( n, alpha, x, incx, y, incy )

    END IF

  END SUBROUTINE VectorVectorAdd


  SUBROUTINE EigenvaluesSymmetric3( A, Lambda )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: A(3,3)
    REAL(DP), INTENT(out) :: Lambda(3)

    REAL(DP) :: B11, B22, B33
    REAL(DP) :: B12, B13, B21, B23, B31, B32
    REAL(DP) :: P1, P2, P, Q, R, PHI, DETB
    REAL(DP) :: ScaleA, InvScaleA
    REAL(DP) :: A11, A22, A33, A12, A13, A23

    ! Propagate NaN explicitly instead of letting P1 > SqrtTiny evaluate .FALSE.
    ! and silently returning the diagonal entries.
    IF ( .NOT. ( A(1,1) == A(1,1) .AND. A(2,2) == A(2,2) .AND. A(3,3) == A(3,3) &
           .AND. A(1,2) == A(1,2) .AND. A(1,3) == A(1,3) .AND. A(2,3) == A(2,3) ) ) THEN
      Lambda = A(1,1) + A(2,2) + A(3,3) + A(1,2) + A(1,3) + A(2,3)
      RETURN
    END IF

    ScaleA = MAX( ABS(A(1,1)), ABS(A(2,2)), ABS(A(3,3)), &
                  ABS(A(1,2)), ABS(A(1,3)), ABS(A(2,3)) )
    IF ( ScaleA == Zero ) THEN
      Lambda = Zero
      RETURN
    END IF

    InvScaleA = One / ScaleA
    A11 = A(1,1) * InvScaleA
    A22 = A(2,2) * InvScaleA
    A33 = A(3,3) * InvScaleA
    A12 = A(1,2) * InvScaleA
    A13 = A(1,3) * InvScaleA
    A23 = A(2,3) * InvScaleA

    P1 = A12**2 + A13**2 + A23**2

    Lambda(1) = A(1,1)
    Lambda(2) = A(2,2)
    Lambda(3) = A(3,3)

    IF ( P1 .gt. SqrtTiny ) THEN

      Q = ( A11 + A22 + A33 ) / 3.0_DP
      P2 = 2.0_DP * P1 &
           + ( A11 - Q )**2 &
           + ( A22 - Q )**2 &
           + ( A33 - Q )**2
      P = SQRT( P2 / 6.0_DP )

      B11 = ( A11 - Q ) / P
      B22 = ( A22 - Q ) / P
      B33 = ( A33 - Q ) / P
      B12 = A12 / P ; B21 = B12
      B13 = A13 / P ; B31 = B13
      B23 = A23 / P ; B32 = B23
      DETB =   B11 * B22 * B33  &
             - B11 * B23 * B32  &
             - B12 * B21 * B33  &
             + B12 * B23 * B31  &
             + B13 * B21 * B32  &
             - B13 * B22 * B31
      R = DETB * 0.5_DP
      IF ( R <= - One ) THEN
        PHI = Pi
      ELSE IF ( R >= One ) THEN
        PHI = Zero
      ELSE
        PHI = ACOS( R ) / 3.0_DP
      END IF

      Lambda(1) = ScaleA * ( Q + 2.0_DP * P * COS( PHI ) )
      Lambda(3) = ScaleA * ( Q + 2.0_DP * P * COS( PHI + ( 2.0_DP * Pi / 3.0_DP ) ) )
      Lambda(2) = ScaleA * ( 3.0_DP * Q ) - Lambda(1) - Lambda(3)

    END IF

  END SUBROUTINE EigenvaluesSymmetric3





  SUBROUTINE FactorLeastSquaresPivoted &
    ( nRows, nColumns, Matrix, Pivots, Reflectors, Work, Info, Query_Option )

    ! Reusable CPU QR factorization. Matrix is overwritten by LAPACK factors;
    ! subsequent correction solves use ApplyLeastSquaresPivoted, without
    ! repeating the factorization. Wide matrices are allowed for selecting
    ! a column support; ApplyLeastSquaresPivoted still requires a tall solve.
    ! All storage belongs to the caller.

    INTEGER, INTENT(in) :: nRows, nColumns
    REAL(DP), INTENT(inout) :: Matrix(nRows,nColumns), Work(:)
    INTEGER, INTENT(out) :: Pivots(nColumns), Info
    REAL(DP), INTENT(out) :: Reflectors(MIN(nRows,nColumns))
    LOGICAL, INTENT(in), OPTIONAL :: Query_Option
    REAL(DP) :: QueryWork(1)
    INTEGER :: RequiredWork

    INTERFACE
      SUBROUTINE DGEQP3( m, n, a, lda, jpvt, tau, work, lwork, info )
        IMPORT :: DP
        INTEGER, INTENT(in) :: m, n, lda, lwork
        INTEGER, INTENT(inout) :: jpvt(*)
        REAL(DP), INTENT(inout) :: a(lda,*), work(*)
        REAL(DP), INTENT(out) :: tau(*)
        INTEGER, INTENT(out) :: info
      END SUBROUTINE DGEQP3
    END INTERFACE

    Info = -1
    Pivots = 0
    Reflectors = Zero
    IF( nRows < 1 .OR. nColumns < 1 ) RETURN
    Info = -6
    IF( SIZE(Work) < 1 ) RETURN
    ! Workspace sizing belongs to initialization. Actual factorization uses
    ! the already allocated Work; LAPACK checks its minimum required extent.
    IF( PRESENT(Query_Option) )THEN
      IF( Query_Option )THEN
        CALL DGEQP3(nRows,nColumns,Matrix,nRows,Pivots,Reflectors,QueryWork,-1,Info)
        IF( Info /= 0 ) RETURN
        Work(1)=REAL(MAX(3*nColumns+1,CEILING(QueryWork(1))),DP)
        RETURN
      END IF
    END IF
    RequiredWork=3*nColumns+1
    Info = -6
    IF( SIZE(Work) < RequiredWork ) RETURN
    Info = -3
    CALL DGEQP3(nRows,nColumns,Matrix,nRows,Pivots,Reflectors,Work,SIZE(Work),Info)

  END SUBROUTINE FactorLeastSquaresPivoted


  SUBROUTINE SolveLS_FP &
    ( MASK, n_FP, M, Mk, Fm, Gm, F, G, A, B, Alpha, TAU, LWORK, WORK, Info_Option )

    ! Original Thornado Anderson fixed-point least-squares update. Extracted
    ! from the neutrino-matter owner for reuse by sec:couplednative; its
    ! arithmetic, history coefficients and small-history formulas are unchanged.
    ! MASK(nPoints) selects points; n_FP is the coordinate extent, M is
    ! history capacity, Mk the current occupied history slot, 1<=Mk<=M.
    ! Fm/Gm(n_FP,nPoints) are current fixed-point change/map output. Histories
    ! F/G(n_FP,M,nPoints), A(n_FP,M-1,nPoints), B(n_FP,nPoints),
    ! Alpha(M,nPoints), TAU(M-1,nPoints), WORK(LWORK,nPoints) are disjoint
    ! caller-owned scratch/history. Gm returns the common affine map output.
    ! Coordinate weighting, units, admissibility and physical acceptance are
    ! caller-owned. No rate, EOS, recovery or opacity operation occurs here.
    ! Optional Info_Option(nPoints) reports existing LinearLeastSquares status;
    ! zero is returned for its unused points/small-history branches. No new
    ! rank policy, history reset or fallback is introduced. All input extents
    ! and workspace sizing are established by the caller before this routine.
    LOGICAL,  DIMENSION(:)    , INTENT(in)    :: MASK
    INTEGER,                    INTENT(in)    :: n_FP, M, Mk
    REAL(DP), DIMENSION(:,:)  , INTENT(inout) :: Fm, Gm, B
    REAL(DP), DIMENSION(:,:,:), INTENT(inout) :: F, G, A
    REAL(DP), DIMENSION(:,:)  , INTENT(inout) :: Alpha, TAU
    INTEGER,                    INTENT(in)    :: LWORK
    REAL(DP), DIMENSION(:,:)  , INTENT(inout) :: WORK

    INTEGER, OPTIONAL, INTENT(out) :: Info_Option(:)
    INTEGER :: LocalInfo(SIZE(MASK))
    INTEGER  :: iN_X, iFP, iM, nMask, nChunk, nTeams
    REAL(DP) :: AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1

    LocalInfo = 0
    nMask = SIZE(MASK)
    IF( nMask <= 256 )THEN
      nChunk = 1
    ELSE
      nChunk = 64
    END IF
    nTeams = MAX( 1, ( nMask + nChunk - 1 ) / nChunk )

#if   defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2)
#elif defined(THORNADO_OACC  )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2)
#elif defined(THORNADO_OMP   )
    !$OMP PARALLEL DO COLLAPSE(2)
#endif
    DO iN_X = 1, SIZE(MASK)
    DO iFP  = 1, n_FP
      IF( MASK(iN_X) )THEN
        F(iFP,Mk,iN_X) = Fm(iFP,iN_X)
        G(iFP,Mk,iN_X) = Gm(iFP,iN_X)
      END IF
    END DO
    END DO

    IF ( Mk > 1 ) THEN

#if   defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2)
#elif defined(THORNADO_OACC  )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2)
#elif defined(THORNADO_OMP   )
    !$OMP PARALLEL DO COLLAPSE(2)
#endif
      DO iN_X = 1, SIZE(MASK)
      DO iFP  = 1, n_FP
        IF( MASK(iN_X) )THEN
          B(iFP,iN_X) = - Fm(iFP,iN_X)
        END IF
      END DO
      END DO

#if   defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3)
#elif defined(THORNADO_OACC  )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3)
#elif defined(THORNADO_OMP   )
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
      DO iN_X = 1, SIZE(MASK)
      DO iM   = 1, Mk-1
      DO iFP  = 1, n_FP
        IF ( MASK(iN_X) ) THEN
          A(iFP,iM,iN_X) = F(iFP,iM,iN_X) - Fm(iFP,iN_X)
        END IF
      END DO
      END DO
      END DO

      IF ( Mk == 2 ) THEN

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP NUM_TEAMS( nTeams ) DIST_SCHEDULE( STATIC, nChunk ) &
    !$OMP PRIVATE( iFP, AA11, AB1 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG &
    !$ACC PRIVATE( AA11, AB1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iFP, AA11, AB1 )
#endif
        DO iN_X = 1, nMask
          IF( MASK(iN_X) )THEN

            AA11 = Zero
            AB1  = Zero

#if defined( THORNADO_OACC )
    !$ACC LOOP VECTOR &
    !$ACC REDUCTION( +: AA11, AB1 )
#endif
            DO iFP = 1, n_FP

              AA11 = AA11 + A(iFP,1,iN_X) * A(iFP,1,iN_X)
              AB1  = AB1  + A(iFP,1,iN_X) * B(iFP  ,iN_X)

            END DO

            IF( ABS( AA11 ) < SqrtTiny )THEN

              B(1,iN_X) = Zero

            ELSE

              B(1,iN_X) = AB1 / AA11

            END IF

          END IF
        END DO

      ELSE IF ( Mk == 3 ) THEN

#if defined  ( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP NUM_TEAMS( nTeams ) DIST_SCHEDULE( STATIC, nChunk ) &
    !$OMP PRIVATE( iFP, AA11, AA12, AA22, AB1, AB2, DET_AA )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG &
    !$ACC PRIVATE( AA11, AA12, AA22, AB1, AB2, DET_AA )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iFP, AA11, AA12, AA22, AB1, AB2, DET_AA )
#endif
        DO iN_X = 1, nMask
          IF ( MASK(iN_X) ) THEN

            AA11 = Zero
            AA12 = Zero
            AA22 = Zero
            AB1  = Zero
            AB2  = Zero

#if defined( THORNADO_OACC )
    !$ACC LOOP VECTOR &
    !$ACC REDUCTION( +: AA11, AA12, AA22, AB1, AB2 )
#endif
            DO iFP = 1, n_FP

              AA11 = AA11 + A(iFP,1,iN_X) * A(iFP,1,iN_X)
              AA12 = AA12 + A(iFP,1,iN_X) * A(iFP,2,iN_X)
              AA22 = AA22 + A(iFP,2,iN_X) * A(iFP,2,iN_X)

              AB1  = AB1  + A(iFP,1,iN_X) * B(iFP,iN_X)
              AB2  = AB2  + A(iFP,2,iN_X) * B(iFP,iN_X)

            END DO

            DET_AA = AA11 * AA22 - AA12 * AA12

            IF( ABS( DET_AA ) < SqrtTiny )THEN

              B(1,iN_X) = Zero
              B(2,iN_X) = Zero

            ELSE

              B(1,iN_X) = ( + AA22 * AB1 - AA12 * AB2 ) / DET_AA
              B(2,iN_X) = ( - AA12 * AB1 + AA11 * AB2 ) / DET_AA

            END IF

          END IF
        END DO

      ELSE IF ( Mk > 3 ) THEN

        DO iN_X = 1, SIZE(MASK)
          IF( MASK(iN_X) )THEN

            CALL LinearLeastSquares &
                   ( 'N', n_FP, Mk-1, 1, A(:,:,iN_X), n_FP, B(:,iN_X), n_FP, &
                     TAU(:,iN_X), WORK(:,iN_X), LWORK, LocalInfo(iN_X) )

          END IF
        END DO

      END IF

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( SUM1 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( SUM1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( SUM1 )
#endif
      DO iN_X = 1, SIZE(MASK)
        IF( MASK(iN_X) )THEN

          SUM1 = Zero
          DO iM = 1, Mk-1
            Alpha(iM,iN_X) = B(iM,iN_X)
            SUM1 = SUM1 + B(iM,iN_X)
          END DO
          Alpha(Mk,iN_X) = One - SUM1

        END IF
      END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
    !$OMP PRIVATE( SUM1 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC PRIVATE( SUM1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( SUM1 )
#endif
      DO iN_X = 1, SIZE(MASK)
      DO iFP  = 1, n_FP
        IF( MASK(iN_X) )THEN

          SUM1 = Zero
          DO iM = 1, Mk
            SUM1 = SUM1 + G(iFP,iM,iN_X) * Alpha(iM,iN_X)
          END DO
          Gm(iFP,iN_X) = SUM1

        END IF
      END DO
      END DO

    ELSE

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO
#endif
      DO iN_X = 1, SIZE(MASK)
        IF( MASK(iN_X) )THEN

          Alpha(Mk,iN_X) = One

        END IF
      END DO

    END IF

    IF ( PRESENT(Info_Option) ) Info_Option = LocalInfo
  END SUBROUTINE SolveLS_FP


  SUBROUTINE SolveLS_FP_Point &
    ( n_FP, M, Mk, Fm, Gm, F, G, A, B, Alpha, Info )

    ! Single-point, thread-safe and GPU-device-callable Anderson fixed-point
    ! least-squares update matching SolveLS_FP. Uses the exact same closed-form
    ! formulas as SolveLS_FP for Mk = 1, 2, 3 and a device-native Householder QR
    ! least-squares solve for Mk > 3 (no LAPACK/host calls or nested OpenMP).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: n_FP, M, Mk
    REAL(DP), INTENT(inout) :: Fm(:), Gm(:), B(:)
    REAL(DP), INTENT(inout) :: F(:,:), G(:,:), A(:,:)
    REAL(DP), INTENT(inout) :: Alpha(:)
    INTEGER,  INTENT(out)   :: Info

    INTEGER  :: iFP, iM, jM, kM, nCol
    REAL(DP) :: AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1
    REAL(DP) :: NormSq, NormCol, DiagVal, BetaVal, DotVal

    Info = 0

    DO iFP = 1, n_FP
      F(iFP,Mk) = Fm(iFP)
      G(iFP,Mk) = Gm(iFP)
    END DO

    IF ( Mk == 1 ) THEN
      Alpha(1) = One
      RETURN
    END IF

    nCol = Mk - 1
    DO iFP = 1, n_FP
      B(iFP) = -Fm(iFP)
    END DO
    DO iM = 1, nCol
      DO iFP = 1, n_FP
        A(iFP,iM) = F(iFP,iM) - Fm(iFP)
      END DO
    END DO

    IF ( Mk == 2 ) THEN

      AA11 = Zero
      AB1  = Zero
      DO iFP = 1, n_FP
        AA11 = AA11 + A(iFP,1) * A(iFP,1)
        AB1  = AB1  + A(iFP,1) * B(iFP)
      END DO
      IF ( ABS( AA11 ) < SqrtTiny ) THEN
        B(1) = Zero
      ELSE
        B(1) = AB1 / AA11
      END IF

    ELSE IF ( Mk == 3 ) THEN

      AA11 = Zero
      AA12 = Zero
      AA22 = Zero
      AB1  = Zero
      AB2  = Zero
      DO iFP = 1, n_FP
        AA11 = AA11 + A(iFP,1) * A(iFP,1)
        AA12 = AA12 + A(iFP,1) * A(iFP,2)
        AA22 = AA22 + A(iFP,2) * A(iFP,2)
        AB1  = AB1  + A(iFP,1) * B(iFP)
        AB2  = AB2  + A(iFP,2) * B(iFP)
      END DO
      DET_AA = AA11 * AA22 - AA12 * AA12
      IF ( ABS( DET_AA ) < SqrtTiny ) THEN
        B(1) = Zero
        B(2) = Zero
      ELSE
        B(1) = ( +AA22 * AB1 - AA12 * AB2 ) / DET_AA
        B(2) = ( -AA12 * AB1 + AA11 * AB2 ) / DET_AA
      END IF

    ELSE

      ! Device-native Householder QR for Mk > 3 (min ||A*x - B||_2).
      ! On numerical rank deficiency, fall back to B(1:nCol) = Zero (Alpha(Mk) = One,
      ! pure fixed-point map) consistently with the Mk = 2 and Mk = 3 branches above.
      DO kM = 1, nCol
        NormSq = Zero
        DO iFP = kM, n_FP
          NormSq = NormSq + A(iFP,kM) * A(iFP,kM)
        END DO
        NormCol = SQRT( NormSq )
        IF ( NormCol < SqrtTiny ) THEN
          B(1:nCol) = Zero
          EXIT
        END IF
        DiagVal = MERGE( -NormCol, NormCol, A(kM,kM) >= Zero )
        A(kM,kM) = A(kM,kM) - DiagVal
        BetaVal = -One / ( DiagVal * A(kM,kM) )

        DO jM = kM + 1, nCol
          DotVal = Zero
          DO iFP = kM, n_FP
            DotVal = DotVal + A(iFP,kM) * A(iFP,jM)
          END DO
          DotVal = BetaVal * DotVal
          DO iFP = kM, n_FP
            A(iFP,jM) = A(iFP,jM) - DotVal * A(iFP,kM)
          END DO
        END DO

        DotVal = Zero
        DO iFP = kM, n_FP
          DotVal = DotVal + A(iFP,kM) * B(iFP)
        END DO
        DotVal = BetaVal * DotVal
        DO iFP = kM, n_FP
          B(iFP) = B(iFP) - DotVal * A(iFP,kM)
        END DO

        A(kM,kM) = DiagVal
      END DO

      IF ( kM > nCol ) THEN
        DO kM = nCol, 1, -1
          SUM1 = B(kM)
          DO jM = kM + 1, nCol
            SUM1 = SUM1 - A(kM,jM) * B(jM)
          END DO
          IF ( ABS( A(kM,kM) ) < SqrtTiny ) THEN
            B(1:nCol) = Zero
            EXIT
          END IF
          B(kM) = SUM1 / A(kM,kM)
        END DO
      END IF

    END IF

    SUM1 = Zero
    DO iM = 1, nCol
      Alpha(iM) = B(iM)
      SUM1      = SUM1 + B(iM)
    END DO
    Alpha(Mk) = One - SUM1

    DO iFP = 1, n_FP
      SUM1 = Zero
      DO iM = 1, Mk
        SUM1 = SUM1 + G(iFP,iM) * Alpha(iM)
      END DO
      Gm(iFP) = SUM1
    END DO

  END SUBROUTINE SolveLS_FP_Point


  SUBROUTINE SolveLS_FP_Scaled_Point &
    ( n_FP, M, Mk, RowScale, F, G, A, B, Alpha, G_Out, Info )

    ! Row-scaled variant of SolveLS_FP_Point that reads unscaled F and G directly
    ! without requiring caller-allocated scaled copies of F, G, Fm, or Gm.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: n_FP, M, Mk
    REAL(DP), INTENT(in)    :: RowScale(n_FP), F(n_FP,M), G(n_FP,M)
    REAL(DP), INTENT(inout) :: A(n_FP,MAX(1,M-1)), B(n_FP)
    REAL(DP), INTENT(out)   :: Alpha(M), G_Out(n_FP)
    INTEGER,  INTENT(out)   :: Info

    INTEGER  :: iFP, iM, jM, kM, nCol
    REAL(DP) :: AA11, AA12, AA22, AB1, AB2, DET_AA, SUM1, FmVal
    REAL(DP) :: NormSq, NormCol, DiagVal, BetaVal, DotVal

    Info = 0

    IF ( Mk == 1 ) THEN
      Alpha(1) = One
      DO iFP = 1, n_FP
        G_Out(iFP) = G(iFP,1)
      END DO
      RETURN
    END IF

    nCol = Mk - 1
    DO iFP = 1, n_FP
      IF ( RowScale(iFP) == Zero ) THEN
        B(iFP) = Zero
        DO iM = 1, nCol
          A(iFP,iM) = Zero
        END DO
      ELSE
        FmVal  = F(iFP,Mk) / RowScale(iFP)
        B(iFP) = -FmVal
        DO iM = 1, nCol
          A(iFP,iM) = ( F(iFP,iM) / RowScale(iFP) ) - FmVal
        END DO
      END IF
    END DO

    IF ( Mk == 2 ) THEN

      AA11 = Zero
      AB1  = Zero
      DO iFP = 1, n_FP
        AA11 = AA11 + A(iFP,1) * A(iFP,1)
        AB1  = AB1  + A(iFP,1) * B(iFP)
      END DO
      IF ( ABS( AA11 ) < SqrtTiny ) THEN
        B(1) = Zero
      ELSE
        B(1) = AB1 / AA11
      END IF

    ELSE IF ( Mk == 3 ) THEN

      AA11 = Zero
      AA12 = Zero
      AA22 = Zero
      AB1  = Zero
      AB2  = Zero
      DO iFP = 1, n_FP
        AA11 = AA11 + A(iFP,1) * A(iFP,1)
        AA12 = AA12 + A(iFP,1) * A(iFP,2)
        AA22 = AA22 + A(iFP,2) * A(iFP,2)
        AB1  = AB1  + A(iFP,1) * B(iFP)
        AB2  = AB2  + A(iFP,2) * B(iFP)
      END DO
      DET_AA = AA11 * AA22 - AA12 * AA12
      IF ( ABS( DET_AA ) < SqrtTiny ) THEN
        B(1) = Zero
        B(2) = Zero
      ELSE
        B(1) = ( +AA22 * AB1 - AA12 * AB2 ) / DET_AA
        B(2) = ( -AA12 * AB1 + AA11 * AB2 ) / DET_AA
      END IF

    ELSE

      ! Device-native Householder QR for Mk > 3 (min ||A*x - B||_2).
      ! On numerical rank deficiency, fall back to B(1:nCol) = Zero (Alpha(Mk) = One,
      ! pure fixed-point map) consistently with the Mk = 2 and Mk = 3 branches above.
      DO kM = 1, nCol
        NormSq = Zero
        DO iFP = kM, n_FP
          NormSq = NormSq + A(iFP,kM) * A(iFP,kM)
        END DO
        NormCol = SQRT( NormSq )
        IF ( NormCol < SqrtTiny ) THEN
          B(1:nCol) = Zero
          EXIT
        END IF
        DiagVal = MERGE( -NormCol, NormCol, A(kM,kM) >= Zero )
        A(kM,kM) = A(kM,kM) - DiagVal
        BetaVal = -One / ( DiagVal * A(kM,kM) )

        DO jM = kM + 1, nCol
          DotVal = Zero
          DO iFP = kM, n_FP
            DotVal = DotVal + A(iFP,kM) * A(iFP,jM)
          END DO
          DotVal = BetaVal * DotVal
          DO iFP = kM, n_FP
            A(iFP,jM) = A(iFP,jM) - DotVal * A(iFP,kM)
          END DO
        END DO

        DotVal = Zero
        DO iFP = kM, n_FP
          DotVal = DotVal + A(iFP,kM) * B(iFP)
        END DO
        DotVal = BetaVal * DotVal
        DO iFP = kM, n_FP
          B(iFP) = B(iFP) - DotVal * A(iFP,kM)
        END DO

        A(kM,kM) = DiagVal
      END DO

      IF ( kM > nCol ) THEN
        DO kM = nCol, 1, -1
          SUM1 = B(kM)
          DO jM = kM + 1, nCol
            SUM1 = SUM1 - A(kM,jM) * B(jM)
          END DO
          IF ( ABS( A(kM,kM) ) < SqrtTiny ) THEN
            B(1:nCol) = Zero
            EXIT
          END IF
          B(kM) = SUM1 / A(kM,kM)
        END DO
      END IF

    END IF

    SUM1 = Zero
    DO iM = 1, nCol
      Alpha(iM) = B(iM)
      SUM1      = SUM1 + B(iM)
    END DO
    Alpha(Mk) = One - SUM1

    DO iFP = 1, n_FP
      SUM1 = Zero
      DO iM = 1, Mk
        SUM1 = SUM1 + G(iFP,iM) * Alpha(iM)
      END DO
      G_Out(iFP) = SUM1
    END DO

  END SUBROUTINE SolveLS_FP_Scaled_Point

END MODULE LinearAlgebraModule
