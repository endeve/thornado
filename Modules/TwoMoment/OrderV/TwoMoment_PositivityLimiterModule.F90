MODULE TwoMoment_PositivityLimiterModule

  USE KindModule, ONLY: &
    DP, Zero, Half, One, &
    SqrtTiny, FourPi
  USE ProgramHeaderModule, ONLY: &
    nDOFZ, nNodesZ, &
    nDOFE, nNodesE, &
    nDOFX, nNodesX
  USE TwoMoment_TimersModule, ONLY: &
    TimersStart, &
    TimersStop, &
    Timer_PL, &
    Timer_PL_Permute, &
    Timer_PL_PointValues, &
    Timer_PL_CellAverage, &
    Timer_PL_Theta_1, &
    Timer_PL_Theta_2, &
    Timer_PL_EnergyLimiter
  USE ReferenceElementModuleX, ONLY: &
    nDOFX_X1, &
    nDOFX_X2, &
    nDOFX_X3
  USE ReferenceElementModuleX_Lagrange, ONLY: &
    LX_X1_Dn, LX_X1_Up, &
    LX_X2_Dn, LX_X2_Up, &
    LX_X3_Dn, LX_X3_Up
  USE ReferenceElementModule, ONLY: &
    nDOF_E, &
    nDOF_X1, &
    nDOF_X2, &
    nDOF_X3, &
    Weights_Q
  USE ReferenceElementModule_Lagrange, ONLY: &
    L_E_Dn,  L_E_Up, &
    L_X1_Dn, L_X1_Up, &
    L_X2_Dn, L_X2_Up, &
    L_X3_Dn, L_X3_Up
  USE LinearAlgebraModule, ONLY: &
    MatrixMatrixMultiply
  USE MeshModule, ONLY: &
    MeshE, &
    MeshX, &
    BatchX3_Active, &
    BatchX3_dX1, &
    BatchX3_dX2
  USE GeometryFieldsModuleE, ONLY: &
    nGE, iGE_Ep2, iGE_Ep3
  USE GeometryFieldsModule, ONLY: &
    nGF, iGF_SqrtGm, iGF_h_1, iGF_h_2, iGF_h_3, &
    iGF_Gm_dd_11, iGF_Gm_dd_22, iGF_Gm_dd_33
  USE FluidFieldsModule, ONLY: &
    nCF, iCF_D, iCF_S1, iCF_S2, iCF_S3
  USE RadiationFieldsModule, ONLY: &
    nSpecies, &
    nCR, iCR_N, iCR_G1, iCR_G2, iCR_G3, &
    nDR, iDR_PL_Theta_1, iDR_PL_Theta_2, iDR_PL_dEnergy

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: InitializePositivityLimiter_TwoMoment
  PUBLIC :: FinalizePositivityLimiter_TwoMoment
  PUBLIC :: ApplyPositivityLimiter_TwoMoment

  LOGICAL               :: UsePositivityLimiter
  LOGICAL               :: UseEnergyLimiter
  LOGICAL               :: Verbose
  INTEGER               :: N_R, N_G
  INTEGER,    PARAMETER :: nPS_Z = 9    ! Number of Positive Point Sets
  INTEGER,    PARAMETER :: nPS_X = 7    ! Number of Positive Point Sets
  INTEGER               :: nPP_Z(nPS_Z) ! Number of Positive Points Per Set
  INTEGER               :: nPP_X(nPS_X) ! Number of Positive Points Per Set
  INTEGER               :: nPT_Z        ! Total Number of Positive Points
  INTEGER               :: nPT_X        ! Total Number of Positive Points
  INTEGER,  ALLOCATABLE :: PointZ2X(:)
  REAL(DP)              :: Min_1, Max_1, Min_2
  REAL(DP)              :: W_Factor
  REAL(DP),   PARAMETER :: One_EPS = One - 1.0d1 * EPSILON( One )
  REAL(DP), ALLOCATABLE :: InterpMat_Z(:,:)
  REAL(DP), ALLOCATABLE :: InterpMat_X(:,:)

  ! Two-slot persistent positivity-limiter workspace (avoids Stage-1 sw=1 vs
  ! Stage-2 sw=0 reallocation thrash on both CPU and GPU without derived types).
  INTEGER, PARAMETER :: nPLSlots = 2
  LOGICAL  :: PositivityLimiter_Allocated(nPLSlots) = .FALSE.
  INTEGER  :: PositivityLimiter_iZ_B0(4,nPLSlots) = 0, PositivityLimiter_iZ_E0(4,nPLSlots) = -1, &
    PositivityLimiter_nSpecies(nPLSlots) = 0, PositivityLimiter_nPT_Z(nPLSlots) = 0, &
    PositivityLimiter_nPT_X(nPLSlots) = 0, PositivityLimiter_NextEvict = 1
  LOGICAL,  ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter_RealizableCellAverage, PositivityLimiter_LimiterApplied
  LOGICAL,  ALLOCATABLE, DIMENSION(:,:,:,:)     :: PositivityLimiter_ApplyEnergyLimiter
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter_Theta_1_K, PositivityLimiter_Theta_2_K
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:)     :: PositivityLimiter_h_d_1_Q, PositivityLimiter_h_d_1_P, &
    PositivityLimiter_h_d_2_Q, PositivityLimiter_h_d_2_P, PositivityLimiter_h_d_3_Q, PositivityLimiter_h_d_3_P
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter_Energy_K, PositivityLimiter_dEnergy_K
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter_Tau_Q, PositivityLimiter_N_K, PositivityLimiter_G1_K, &
    PositivityLimiter_G2_K, PositivityLimiter_G3_K
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:,:) :: PositivityLimiter_N_Q, PositivityLimiter_N_P, PositivityLimiter_G1_Q, &
    PositivityLimiter_G1_P, PositivityLimiter_G2_Q, PositivityLimiter_G2_P, PositivityLimiter_G3_Q, PositivityLimiter_G3_P
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter_V_u_1, PositivityLimiter_V_u_2, PositivityLimiter_V_u_3
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:,:) :: PositivityLimiter_W2_K, PositivityLimiter_W3_K

  LOGICAL,  ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter2_RealizableCellAverage, PositivityLimiter2_LimiterApplied
  LOGICAL,  ALLOCATABLE, DIMENSION(:,:,:,:)     :: PositivityLimiter2_ApplyEnergyLimiter
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter2_Theta_1_K, PositivityLimiter2_Theta_2_K
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:)     :: PositivityLimiter2_h_d_1_Q, PositivityLimiter2_h_d_1_P, &
    PositivityLimiter2_h_d_2_Q, PositivityLimiter2_h_d_2_P, PositivityLimiter2_h_d_3_Q, PositivityLimiter2_h_d_3_P
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter2_Energy_K, PositivityLimiter2_dEnergy_K
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter2_Tau_Q, PositivityLimiter2_N_K, PositivityLimiter2_G1_K, &
    PositivityLimiter2_G2_K, PositivityLimiter2_G3_K
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:,:) :: PositivityLimiter2_N_Q, PositivityLimiter2_N_P, PositivityLimiter2_G1_Q, &
    PositivityLimiter2_G1_P, PositivityLimiter2_G2_Q, PositivityLimiter2_G2_P, PositivityLimiter2_G3_Q, PositivityLimiter2_G3_P
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:)   :: PositivityLimiter2_V_u_1, PositivityLimiter2_V_u_2, PositivityLimiter2_V_u_3
  REAL(DP), ALLOCATABLE, DIMENSION(:,:,:,:,:,:) :: PositivityLimiter2_W2_K, PositivityLimiter2_W3_K

  REAL(DP), PUBLIC :: dEnergyMomentum_PL_TwoMoment(nCR)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE &
  !$OMP TARGET( Min_1, Max_1, Min_2, W_Factor, nPT_Z, nPT_X )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE &
  !$ACC CREATE( Min_1, Max_1, Min_2, W_Factor, nPT_Z, nPT_X )
#endif

CONTAINS


  SUBROUTINE InitializePositivityLimiter_TwoMoment &
    ( Min_1_Option, Max_1_Option, Min_2_Option, UsePositivityLimiter_Option, &
      UseEnergyLimiter_Option, Verbose_Option )

    USE UnitsModule, ONLY: &
      UnitsActive, &
      PlanckConstant, &
      SpeedOfLight

    REAL(DP), INTENT(in), OPTIONAL :: Min_1_Option
    REAL(DP), INTENT(in), OPTIONAL :: Max_1_Option
    REAL(DP), INTENT(in), OPTIONAL :: Min_2_Option
    LOGICAL,  INTENT(in), OPTIONAL :: UsePositivityLimiter_Option
    LOGICAL,  INTENT(in), OPTIONAL :: UseEnergyLimiter_Option
    LOGICAL,  INTENT(in), OPTIONAL :: Verbose_Option

    INTEGER :: i, iNodeZ, iNodeX, iOS_Z, iOS_X, iP_Z, iP_X
    INTEGER :: iNodeE, iNodeX1, iNodeX2, iNodeX3

    IF( PRESENT( Min_1_Option ) )THEN
      Min_1 = Min_1_Option
    ELSE
      Min_1 = - HUGE( One )
    END IF

    IF( PRESENT( Max_1_Option ) )THEN
      Max_1 = Max_1_Option
    ELSE
      Max_1 = + HUGE( One )
    END IF

    IF( PRESENT( Min_2_Option ) )THEN
      Min_2 = Min_2_Option
    ELSE
      Min_2 = - HUGE( One )
    END IF

    IF( PRESENT( UsePositivityLimiter_Option ) )THEN
      UsePositivityLimiter = UsePositivityLimiter_Option
    ELSE
      UsePositivityLimiter = .TRUE.
    END IF

    IF( PRESENT( UseEnergyLimiter_Option ) )THEN
      UseEnergyLimiter = UseEnergyLimiter_Option
    ELSE
      UseEnergyLimiter = .FALSE.
    END IF

    IF( PRESENT( Verbose_Option ) )THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .TRUE.
    END IF

    IF( Verbose )THEN

      WRITE(*,*)
      WRITE(*,'(A)') '  INFO: InitializePositivityLimiter_TwoMoment:'
      WRITE(*,'(A)') '  --------------------------------------------'
      WRITE(*,*)
      WRITE(*,'(A4,A32,L1)') &
        '', 'Use Positivity Limiter: ', UsePositivityLimiter
      WRITE(*,'(A4,A32,L1)') &
        '', 'Use Energy Correction: ' , UseEnergyLimiter
      WRITE(*,*)
      WRITE(*,'(A4,A32,ES11.3E3)') '', 'Min_1: ', Min_1
      WRITE(*,'(A4,A32,ES11.3E3)') '', 'Max_1: ', Max_1
      WRITE(*,'(A4,A32,ES11.3E3)') '', 'Min_2: ', Min_2

    END IF

    IF( UnitsActive )THEN

      W_Factor = FourPi / ( PlanckConstant * SpeedOfLight )**3

    ELSE

      W_Factor = FourPi

    END IF

    ! --- Interpolation Matrix for Energy-Position Space Variables ---

    nPP_Z    = 0
    nPP_Z(1) = PRODUCT( nNodesZ )

    DO i = 1, 4

      IF( nNodesZ(i) > 1 )THEN

        nPP_Z(2*i:2*i+1) = PRODUCT( nNodesZ, MASK = [1,2,3,4] .NE. i )

      END IF

    END DO

    nPT_Z = SUM( nPP_Z )

    ALLOCATE( InterpMat_Z(nPT_Z,nDOFZ) )

    InterpMat_Z = Zero
    DO iNodeZ = 1, nDOFZ

      InterpMat_Z(iNodeZ,iNodeZ) = One

      IF( SUM( nPP_Z(2:3) ) > 0 )THEN

        iOS_Z = nPP_Z(1)
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_E,iNodeZ) = L_E_Dn(1:nDOF_E,iNodeZ)

        iOS_Z = iOS_Z + nPP_Z(2)
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_E,iNodeZ) = L_E_Up(1:nDOF_E,iNodeZ)

      END IF

      IF( SUM( nPP_Z(4:5) ) > 0 )THEN

        iOS_Z = SUM( nPP_Z(1:3) )
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_X1,iNodeZ) = L_X1_Dn(1:nDOF_X1,iNodeZ)

        iOS_Z = iOS_Z + nPP_Z(4)
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_X1,iNodeZ) = L_X1_Up(1:nDOF_X1,iNodeZ)

      END IF

      IF( SUM( nPP_Z(6:7) ) > 0 )THEN

        iOS_Z = SUM( nPP_Z(1:5) )
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_X2,iNodeZ) = L_X2_Dn(1:nDOF_X2,iNodeZ)

        iOS_Z = iOS_Z + nPP_Z(6)
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_X2,iNodeZ) = L_X2_Up(1:nDOF_X2,iNodeZ)

      END IF

      IF( SUM( nPP_Z(8:9) ) > 0 )THEN

        iOS_Z = SUM( nPP_Z(1:7) )
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_X3,iNodeZ) = L_X3_Dn(1:nDOF_X3,iNodeZ)

        iOS_Z = iOS_Z + nPP_Z(8)
        InterpMat_Z(iOS_Z+1:iOS_Z+nDOF_X3,iNodeZ) = L_X3_Up(1:nDOF_X3,iNodeZ)

      END IF

    END DO

    ! --- Interpolation Matrix for Position Space Variables ---

    nPP_X    = 0
    nPP_X(1) = PRODUCT( nNodesX )

    DO i = 1, 3

      IF( nNodesX(i) > 1 )THEN

        nPP_X(2*i:2*i+1) = PRODUCT( nNodesX, MASK = [1,2,3] .NE. i )

      END IF

    END DO

    nPT_X = SUM( nPP_X )

    ALLOCATE( InterpMat_X(nPT_X,nDOFX) )

    InterpMat_X = Zero
    DO iNodeX = 1, nDOFX

      InterpMat_X(iNodeX,iNodeX) = One

      IF( SUM( nPP_X(2:3) ) > 0 )THEN

        iOS_X = nPP_X(1)
        InterpMat_X(iOS_X+1:iOS_X+nDOFX_X1,iNodeX) &
          = LX_X1_Dn(1:nDOFX_X1,iNodeX)

        iOS_X = iOS_X + nPP_X(2)
        InterpMat_X(iOS_X+1:iOS_X+nDOFX_X1,iNodeX) &
          = LX_X1_Up(1:nDOFX_X1,iNodeX)

      END IF

      IF( SUM( nPP_X(4:5) ) > 0 )THEN

        iOS_X = SUM( nPP_X(1:3) )
        InterpMat_X(iOS_X+1:iOS_X+nDOFX_X2,iNodeX) &
          = LX_X2_Dn(1:nDOFX_X2,iNodeX)

        iOS_X = iOS_X + nPP_X(4)
        InterpMat_X(iOS_X+1:iOS_X+nDOFX_X2,iNodeX) &
          = LX_X2_Up(1:nDOFX_X2,iNodeX)

      END IF

      IF( SUM( nPP_X(6:7) ) > 0 )THEN

        iOS_X = SUM( nPP_X(1:5) )
        InterpMat_X(iOS_X+1:iOS_X+nDOFX_X3,iNodeX) &
          = LX_X3_Dn(1:nDOFX_X3,iNodeX)

        iOS_X = iOS_X + nPP_X(6)
        InterpMat_X(iOS_X+1:iOS_X+nDOFX_X3,iNodeX) &
          = LX_X3_Up(1:nDOFX_X3,iNodeX)

      END IF

    END DO

    ! --- Index Map from Energy-Position to Position ---

    ALLOCATE( PointZ2X(nPT_Z) )

    iP_Z = 0
    iP_X = 0
    DO iNodeX3 = 1, nNodesX(3)
    DO iNodeX2 = 1, nNodesX(2)
    DO iNodeX1 = 1, nNodesX(1)

      iP_X = iP_X + 1

      DO iNodeE  = 1, nNodesE

        iP_Z = iP_Z + 1

        PointZ2X(iP_Z) = iP_X

      END DO

    END DO
    END DO
    END DO

    IF( nPP_Z(2) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:1) )
      iP_X = 0
      DO iNodeX3 = 1, nNodesX(3)
      DO iNodeX2 = 1, nNodesX(2)
      DO iNodeX1 = 1, nNodesX(1)

        iP_Z = iP_Z + 1
        iP_X = iP_X + 1

        PointZ2X(iP_Z) = iP_X

      END DO
      END DO
      END DO

    END IF

    IF( nPP_Z(3) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:2) )
      iP_X = 0

      DO iNodeX3 = 1, nNodesX(3)
      DO iNodeX2 = 1, nNodesX(2)
      DO iNodeX1 = 1, nNodesX(1)

        iP_Z = iP_Z + 1
        iP_X = iP_X + 1

        PointZ2X(iP_Z) = iP_X

      END DO
      END DO
      END DO

    END IF

    IF( nPP_Z(4) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:3) )
      iP_X = SUM( nPP_X(1:1) )

      DO iNodeX3 = 1, nNodesX(3)
      DO iNodeX2 = 1, nNodesX(2)

        iP_X = iP_X + 1

        DO iNodeE = 1, nNodesE

          iP_Z = iP_Z + 1

          PointZ2X(iP_Z) = iP_X

        END DO

      END DO
      END DO

    END IF

    IF( nPP_Z(5) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:4) )
      iP_X = SUM( nPP_X(1:2) )

      DO iNodeX3 = 1, nNodesX(3)
      DO iNodeX2 = 1, nNodesX(2)

        iP_X = iP_X + 1

        DO iNodeE = 1, nNodesE

          iP_Z = iP_Z + 1

          PointZ2X(iP_Z) = iP_X

        END DO

      END DO
      END DO

    END IF

    IF( nPP_Z(6) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:5) )
      iP_X = SUM( nPP_X(1:3) )

      DO iNodeX3 = 1, nNodesX(3)
      DO iNodeX1 = 1, nNodesX(1)

        iP_X = iP_X + 1

        DO iNodeE = 1, nNodesE

          iP_Z = iP_Z + 1

          PointZ2X(iP_Z) = iP_X

        END DO

      END DO
      END DO

    END IF

    IF( nPP_Z(7) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:6) )
      iP_X = SUM( nPP_X(1:4) )

      DO iNodeX3 = 1, nNodesX(3)
      DO iNodeX1 = 1, nNodesX(1)

        iP_X = iP_X + 1

        DO iNodeE = 1, nNodesE

          iP_Z = iP_Z + 1

          PointZ2X(iP_Z) = iP_X

        END DO

      END DO
      END DO

    END IF

    IF( nPP_Z(8) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:7) )
      iP_X = SUM( nPP_X(1:5) )

      DO iNodeX2 = 1, nNodesX(2)
      DO iNodeX1 = 1, nNodesX(1)

        iP_X = iP_X + 1

        DO iNodeE = 1, nNodesE

          iP_Z = iP_Z + 1

          PointZ2X(iP_Z) = iP_X

        END DO

      END DO
      END DO

    END IF

    IF( nPP_Z(9) > 0 )THEN

      iP_Z = SUM( nPP_Z(1:8) )
      iP_X = SUM( nPP_X(1:6) )

      DO iNodeX2 = 1, nNodesX(2)
      DO iNodeX1 = 1, nNodesX(1)

        iP_X = iP_X + 1

        DO iNodeE = 1, nNodesE

          iP_Z = iP_Z + 1

          PointZ2X(iP_Z) = iP_X

        END DO

      END DO
      END DO

    END IF

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE &
    !$OMP TO( Min_1, Max_1, Min_2, W_Factor, nPT_Z, nPT_X )

    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: InterpMat_Z, InterpMat_X, PointZ2X )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE &
    !$ACC DEVICE( Min_1, Max_1, Min_2, W_Factor, nPT_Z, nPT_X )

    !$ACC ENTER DATA &
    !$ACC COPYIN( InterpMat_Z, InterpMat_X, PointZ2X )
#endif

    dEnergyMomentum_PL_TwoMoment = Zero

  END SUBROUTINE InitializePositivityLimiter_TwoMoment


  SUBROUTINE ReleasePositivityLimiterWorkspaceSlot( iSlot )

    INTEGER, INTENT(in) :: iSlot

    IF ( .NOT. PositivityLimiter_Allocated(iSlot) ) RETURN

    IF ( iSlot == 1 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: PositivityLimiter_RealizableCellAverage, PositivityLimiter_LimiterApplied, &
      !$OMP   PositivityLimiter_ApplyEnergyLimiter, &
      !$OMP               PositivityLimiter_Theta_1_K, PositivityLimiter_Theta_2_K, PositivityLimiter_Energy_K, &
      !$OMP   PositivityLimiter_dEnergy_K, &
      !$OMP               PositivityLimiter_Tau_Q, PositivityLimiter_N_Q, PositivityLimiter_N_P, PositivityLimiter_N_K, &
      !$OMP   PositivityLimiter_G1_Q, PositivityLimiter_G1_P, PositivityLimiter_G1_K, &
      !$OMP               PositivityLimiter_G2_Q, PositivityLimiter_G2_P, PositivityLimiter_G2_K, PositivityLimiter_G3_Q, &
      !$OMP   PositivityLimiter_G3_P, PositivityLimiter_G3_K, &
      !$OMP               PositivityLimiter_h_d_1_Q, PositivityLimiter_h_d_1_P, PositivityLimiter_h_d_2_Q, &
      !$OMP   PositivityLimiter_h_d_2_P, PositivityLimiter_h_d_3_Q, PositivityLimiter_h_d_3_P, &
      !$OMP               PositivityLimiter_V_u_1, PositivityLimiter_V_u_2, PositivityLimiter_V_u_3, &
      !$OMP               PositivityLimiter_W2_K, PositivityLimiter_W3_K )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA &
      !$ACC DELETE( PositivityLimiter_RealizableCellAverage, PositivityLimiter_LimiterApplied, PositivityLimiter_ApplyEnergyLimiter, &
      !$ACC         PositivityLimiter_Theta_1_K, PositivityLimiter_Theta_2_K, PositivityLimiter_Energy_K, &
      !$ACC   PositivityLimiter_dEnergy_K, &
      !$ACC         PositivityLimiter_Tau_Q, PositivityLimiter_N_Q, PositivityLimiter_N_P, PositivityLimiter_N_K, &
      !$ACC   PositivityLimiter_G1_Q, PositivityLimiter_G1_P, PositivityLimiter_G1_K, &
      !$ACC         PositivityLimiter_G2_Q, PositivityLimiter_G2_P, PositivityLimiter_G2_K, PositivityLimiter_G3_Q, &
      !$ACC   PositivityLimiter_G3_P, PositivityLimiter_G3_K, &
      !$ACC         PositivityLimiter_h_d_1_Q, PositivityLimiter_h_d_1_P, PositivityLimiter_h_d_2_Q, &
      !$ACC   PositivityLimiter_h_d_2_P, PositivityLimiter_h_d_3_Q, PositivityLimiter_h_d_3_P, &
      !$ACC         PositivityLimiter_V_u_1, PositivityLimiter_V_u_2, PositivityLimiter_V_u_3, &
      !$ACC         PositivityLimiter_W2_K, PositivityLimiter_W3_K )
#endif
      DEALLOCATE( PositivityLimiter_RealizableCellAverage, PositivityLimiter_LimiterApplied, PositivityLimiter_ApplyEnergyLimiter, &
                  PositivityLimiter_Theta_1_K, PositivityLimiter_Theta_2_K, PositivityLimiter_Energy_K, PositivityLimiter_dEnergy_K, &
                  PositivityLimiter_Tau_Q, PositivityLimiter_N_Q, PositivityLimiter_N_P, PositivityLimiter_N_K, &
                    PositivityLimiter_G1_Q, PositivityLimiter_G1_P, PositivityLimiter_G1_K, &
                  PositivityLimiter_G2_Q, PositivityLimiter_G2_P, PositivityLimiter_G2_K, PositivityLimiter_G3_Q, &
                    PositivityLimiter_G3_P, PositivityLimiter_G3_K, &
                  PositivityLimiter_h_d_1_Q, PositivityLimiter_h_d_1_P, PositivityLimiter_h_d_2_Q, PositivityLimiter_h_d_2_P, &
                    PositivityLimiter_h_d_3_Q, PositivityLimiter_h_d_3_P, &
                  PositivityLimiter_V_u_1, PositivityLimiter_V_u_2, PositivityLimiter_V_u_3, &
                    PositivityLimiter_W2_K, PositivityLimiter_W3_K )
    ELSE
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: PositivityLimiter2_RealizableCellAverage, PositivityLimiter2_LimiterApplied, &
      !$OMP   PositivityLimiter2_ApplyEnergyLimiter, &
      !$OMP               PositivityLimiter2_Theta_1_K, PositivityLimiter2_Theta_2_K, PositivityLimiter2_Energy_K, &
      !$OMP   PositivityLimiter2_dEnergy_K, &
      !$OMP               PositivityLimiter2_Tau_Q, PositivityLimiter2_N_Q, PositivityLimiter2_N_P, PositivityLimiter2_N_K, &
      !$OMP   PositivityLimiter2_G1_Q, PositivityLimiter2_G1_P, PositivityLimiter2_G1_K, &
      !$OMP               PositivityLimiter2_G2_Q, PositivityLimiter2_G2_P, PositivityLimiter2_G2_K, PositivityLimiter2_G3_Q, &
      !$OMP   PositivityLimiter2_G3_P, PositivityLimiter2_G3_K, &
      !$OMP               PositivityLimiter2_h_d_1_Q, PositivityLimiter2_h_d_1_P, PositivityLimiter2_h_d_2_Q, &
      !$OMP   PositivityLimiter2_h_d_2_P, PositivityLimiter2_h_d_3_Q, PositivityLimiter2_h_d_3_P, &
      !$OMP               PositivityLimiter2_V_u_1, PositivityLimiter2_V_u_2, PositivityLimiter2_V_u_3, &
      !$OMP               PositivityLimiter2_W2_K, PositivityLimiter2_W3_K )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA &
      !$ACC DELETE( PositivityLimiter2_RealizableCellAverage, PositivityLimiter2_LimiterApplied, &
      !$ACC   PositivityLimiter2_ApplyEnergyLimiter, &
      !$ACC         PositivityLimiter2_Theta_1_K, PositivityLimiter2_Theta_2_K, PositivityLimiter2_Energy_K, &
      !$ACC   PositivityLimiter2_dEnergy_K, &
      !$ACC         PositivityLimiter2_Tau_Q, PositivityLimiter2_N_Q, PositivityLimiter2_N_P, PositivityLimiter2_N_K, &
      !$ACC   PositivityLimiter2_G1_Q, PositivityLimiter2_G1_P, PositivityLimiter2_G1_K, &
      !$ACC         PositivityLimiter2_G2_Q, PositivityLimiter2_G2_P, PositivityLimiter2_G2_K, PositivityLimiter2_G3_Q, &
      !$ACC   PositivityLimiter2_G3_P, PositivityLimiter2_G3_K, &
      !$ACC         PositivityLimiter2_h_d_1_Q, PositivityLimiter2_h_d_1_P, PositivityLimiter2_h_d_2_Q, &
      !$ACC   PositivityLimiter2_h_d_2_P, PositivityLimiter2_h_d_3_Q, PositivityLimiter2_h_d_3_P, &
      !$ACC         PositivityLimiter2_V_u_1, PositivityLimiter2_V_u_2, PositivityLimiter2_V_u_3, &
      !$ACC         PositivityLimiter2_W2_K, PositivityLimiter2_W3_K )
#endif
      DEALLOCATE( PositivityLimiter2_RealizableCellAverage, PositivityLimiter2_LimiterApplied, PositivityLimiter2_ApplyEnergyLimiter, &
                  PositivityLimiter2_Theta_1_K, PositivityLimiter2_Theta_2_K, PositivityLimiter2_Energy_K, PositivityLimiter2_dEnergy_K, &
                  PositivityLimiter2_Tau_Q, PositivityLimiter2_N_Q, PositivityLimiter2_N_P, PositivityLimiter2_N_K, &
                    PositivityLimiter2_G1_Q, PositivityLimiter2_G1_P, PositivityLimiter2_G1_K, &
                  PositivityLimiter2_G2_Q, PositivityLimiter2_G2_P, PositivityLimiter2_G2_K, PositivityLimiter2_G3_Q, &
                    PositivityLimiter2_G3_P, PositivityLimiter2_G3_K, &
                  PositivityLimiter2_h_d_1_Q, PositivityLimiter2_h_d_1_P, PositivityLimiter2_h_d_2_Q, PositivityLimiter2_h_d_2_P, &
                    PositivityLimiter2_h_d_3_Q, PositivityLimiter2_h_d_3_P, &
                  PositivityLimiter2_V_u_1, PositivityLimiter2_V_u_2, PositivityLimiter2_V_u_3, &
                    PositivityLimiter2_W2_K, PositivityLimiter2_W3_K )
    END IF

    PositivityLimiter_Allocated(iSlot) = .FALSE.
    PositivityLimiter_iZ_B0(:,iSlot)   = 0
    PositivityLimiter_iZ_E0(:,iSlot)   = -1
    PositivityLimiter_nSpecies(iSlot)  = 0
    PositivityLimiter_nPT_Z(iSlot)     = 0
    PositivityLimiter_nPT_X(iSlot)     = 0

  END SUBROUTINE ReleasePositivityLimiterWorkspaceSlot


  SUBROUTINE ReleasePositivityLimiterWorkspace

    CALL ReleasePositivityLimiterWorkspaceSlot( 1 )
    CALL ReleasePositivityLimiterWorkspaceSlot( 2 )
    PositivityLimiter_NextEvict = 1

  END SUBROUTINE ReleasePositivityLimiterWorkspace


  SUBROUTINE EnsurePositivityLimiterWorkspace( iZ_B0, iZ_E0, iSlot )

    INTEGER, INTENT(in)  :: iZ_B0(4), iZ_E0(4)
    INTEGER, INTENT(out) :: iSlot

    INTEGER :: kSlot

    DO kSlot = 1, nPLSlots
      IF ( PositivityLimiter_Allocated(kSlot) ) THEN
        IF ( ALL( PositivityLimiter_iZ_B0(:,kSlot) == iZ_B0 ) &
             .AND. ALL( PositivityLimiter_iZ_E0(:,kSlot) == iZ_E0 ) &
             .AND. PositivityLimiter_nSpecies(kSlot) == nSpecies &
             .AND. PositivityLimiter_nPT_Z(kSlot) == nPT_Z &
             .AND. PositivityLimiter_nPT_X(kSlot) == nPT_X ) THEN
          iSlot = kSlot
          RETURN
        END IF
      END IF
    END DO

    iSlot = 0
    DO kSlot = 1, nPLSlots
      IF ( .NOT. PositivityLimiter_Allocated(kSlot) ) THEN
        iSlot = kSlot
        EXIT
      END IF
    END DO
    IF ( iSlot == 0 ) THEN
      iSlot = PositivityLimiter_NextEvict
      PositivityLimiter_NextEvict = 3 - PositivityLimiter_NextEvict
      CALL ReleasePositivityLimiterWorkspaceSlot( iSlot )
    END IF

    IF ( iSlot == 1 ) THEN
      ALLOCATE( PositivityLimiter_RealizableCellAverage(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3), &
        iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_LimiterApplied(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_ApplyEnergyLimiter(iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_Theta_1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_Theta_2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_Energy_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_dEnergy_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_Tau_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter_N_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_N_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_N_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G1_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G1_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G2_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G2_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G3_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G3_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_G3_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_h_d_1_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter_h_d_1_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter_h_d_2_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter_h_d_2_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter_h_d_3_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter_h_d_3_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter_V_u_1(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_V_u_2(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_V_u_3(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_W2_K(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter_W3_K(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( alloc: PositivityLimiter_RealizableCellAverage, PositivityLimiter_LimiterApplied, &
      !$OMP   PositivityLimiter_ApplyEnergyLimiter, &
      !$OMP             PositivityLimiter_Theta_1_K, PositivityLimiter_Theta_2_K, PositivityLimiter_Energy_K, &
      !$OMP   PositivityLimiter_dEnergy_K, &
      !$OMP             PositivityLimiter_Tau_Q, PositivityLimiter_N_Q, PositivityLimiter_N_P, PositivityLimiter_N_K, &
      !$OMP   PositivityLimiter_G1_Q, PositivityLimiter_G1_P, PositivityLimiter_G1_K, &
      !$OMP             PositivityLimiter_G2_Q, PositivityLimiter_G2_P, PositivityLimiter_G2_K, PositivityLimiter_G3_Q, &
      !$OMP   PositivityLimiter_G3_P, PositivityLimiter_G3_K, &
      !$OMP             PositivityLimiter_h_d_1_Q, PositivityLimiter_h_d_1_P, PositivityLimiter_h_d_2_Q, &
      !$OMP   PositivityLimiter_h_d_2_P, PositivityLimiter_h_d_3_Q, PositivityLimiter_h_d_3_P, &
      !$OMP             PositivityLimiter_V_u_1, PositivityLimiter_V_u_2, PositivityLimiter_V_u_3, &
      !$OMP             PositivityLimiter_W2_K, PositivityLimiter_W3_K )
#elif defined(THORNADO_OACC)
      !$ACC ENTER DATA &
      !$ACC CREATE( PositivityLimiter_RealizableCellAverage, PositivityLimiter_LimiterApplied, PositivityLimiter_ApplyEnergyLimiter, &
      !$ACC         PositivityLimiter_Theta_1_K, PositivityLimiter_Theta_2_K, PositivityLimiter_Energy_K, &
      !$ACC   PositivityLimiter_dEnergy_K, &
      !$ACC         PositivityLimiter_Tau_Q, PositivityLimiter_N_Q, PositivityLimiter_N_P, PositivityLimiter_N_K, &
      !$ACC   PositivityLimiter_G1_Q, PositivityLimiter_G1_P, PositivityLimiter_G1_K, &
      !$ACC         PositivityLimiter_G2_Q, PositivityLimiter_G2_P, PositivityLimiter_G2_K, PositivityLimiter_G3_Q, &
      !$ACC   PositivityLimiter_G3_P, PositivityLimiter_G3_K, &
      !$ACC         PositivityLimiter_h_d_1_Q, PositivityLimiter_h_d_1_P, PositivityLimiter_h_d_2_Q, &
      !$ACC   PositivityLimiter_h_d_2_P, PositivityLimiter_h_d_3_Q, PositivityLimiter_h_d_3_P, &
      !$ACC         PositivityLimiter_V_u_1, PositivityLimiter_V_u_2, PositivityLimiter_V_u_3, &
      !$ACC         PositivityLimiter_W2_K, PositivityLimiter_W3_K )
#endif
    ELSE
      ALLOCATE( PositivityLimiter2_RealizableCellAverage(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3), &
        iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_LimiterApplied(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_ApplyEnergyLimiter(iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_Theta_1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_Theta_2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_Energy_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_dEnergy_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_Tau_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter2_N_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_N_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_N_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G1_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G1_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G2_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G2_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G3_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G3_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_G3_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_h_d_1_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter2_h_d_1_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter2_h_d_2_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter2_h_d_2_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter2_h_d_3_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter2_h_d_3_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
      ALLOCATE( PositivityLimiter2_V_u_1(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_V_u_2(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_V_u_3(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_W2_K(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
      ALLOCATE( PositivityLimiter2_W3_K(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies) )
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( alloc: PositivityLimiter2_RealizableCellAverage, PositivityLimiter2_LimiterApplied, &
      !$OMP   PositivityLimiter2_ApplyEnergyLimiter, &
      !$OMP             PositivityLimiter2_Theta_1_K, PositivityLimiter2_Theta_2_K, PositivityLimiter2_Energy_K, &
      !$OMP   PositivityLimiter2_dEnergy_K, &
      !$OMP             PositivityLimiter2_Tau_Q, PositivityLimiter2_N_Q, PositivityLimiter2_N_P, PositivityLimiter2_N_K, &
      !$OMP   PositivityLimiter2_G1_Q, PositivityLimiter2_G1_P, PositivityLimiter2_G1_K, &
      !$OMP             PositivityLimiter2_G2_Q, PositivityLimiter2_G2_P, PositivityLimiter2_G2_K, PositivityLimiter2_G3_Q, &
      !$OMP   PositivityLimiter2_G3_P, PositivityLimiter2_G3_K, &
      !$OMP             PositivityLimiter2_h_d_1_Q, PositivityLimiter2_h_d_1_P, PositivityLimiter2_h_d_2_Q, &
      !$OMP   PositivityLimiter2_h_d_2_P, PositivityLimiter2_h_d_3_Q, PositivityLimiter2_h_d_3_P, &
      !$OMP             PositivityLimiter2_V_u_1, PositivityLimiter2_V_u_2, PositivityLimiter2_V_u_3, &
      !$OMP             PositivityLimiter2_W2_K, PositivityLimiter2_W3_K )
#elif defined(THORNADO_OACC)
      !$ACC ENTER DATA &
      !$ACC CREATE( PositivityLimiter2_RealizableCellAverage, PositivityLimiter2_LimiterApplied, &
      !$ACC   PositivityLimiter2_ApplyEnergyLimiter, &
      !$ACC         PositivityLimiter2_Theta_1_K, PositivityLimiter2_Theta_2_K, PositivityLimiter2_Energy_K, &
      !$ACC   PositivityLimiter2_dEnergy_K, &
      !$ACC         PositivityLimiter2_Tau_Q, PositivityLimiter2_N_Q, PositivityLimiter2_N_P, PositivityLimiter2_N_K, &
      !$ACC   PositivityLimiter2_G1_Q, PositivityLimiter2_G1_P, PositivityLimiter2_G1_K, &
      !$ACC         PositivityLimiter2_G2_Q, PositivityLimiter2_G2_P, PositivityLimiter2_G2_K, PositivityLimiter2_G3_Q, &
      !$ACC   PositivityLimiter2_G3_P, PositivityLimiter2_G3_K, &
      !$ACC         PositivityLimiter2_h_d_1_Q, PositivityLimiter2_h_d_1_P, PositivityLimiter2_h_d_2_Q, &
      !$ACC   PositivityLimiter2_h_d_2_P, PositivityLimiter2_h_d_3_Q, PositivityLimiter2_h_d_3_P, &
      !$ACC         PositivityLimiter2_V_u_1, PositivityLimiter2_V_u_2, PositivityLimiter2_V_u_3, &
      !$ACC         PositivityLimiter2_W2_K, PositivityLimiter2_W3_K )
#endif
    END IF

    PositivityLimiter_Allocated(iSlot) = .TRUE.
    PositivityLimiter_iZ_B0(:,iSlot)   = iZ_B0
    PositivityLimiter_iZ_E0(:,iSlot)   = iZ_E0
    PositivityLimiter_nSpecies(iSlot)  = nSpecies
    PositivityLimiter_nPT_Z(iSlot)     = nPT_Z
    PositivityLimiter_nPT_X(iSlot)     = nPT_X

  END SUBROUTINE EnsurePositivityLimiterWorkspace


  SUBROUTINE FinalizePositivityLimiter_TwoMoment

    CALL ReleasePositivityLimiterWorkspace

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: InterpMat_Z, InterpMat_X, PointZ2X )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( InterpMat_Z, InterpMat_X, PointZ2X )
#endif

    DEALLOCATE( InterpMat_Z )
    DEALLOCATE( InterpMat_X )
    DEALLOCATE( PointZ2X )

  END SUBROUTINE FinalizePositivityLimiter_TwoMoment


  SUBROUTINE ApplyPositivityLimiter_TwoMoment &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, uDR_Option )

    ! --- {Z1,Z2,Z3,Z4} = {E,X1,X2,X3} ---

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE (1:nDOFE, &
          iZ_B1(1):iZ_E1(1), &
          1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX (1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nGF)
    REAL(DP), INTENT(in) :: &
      U_F(1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCF)
    REAL(DP), INTENT(inout) :: &
      U_R(1:nDOFZ, &
          iZ_B1(1):iZ_E1(1), &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCR, &
          1:nSpecies)
    REAL(DP), INTENT(out), OPTIONAL :: &
      uDR_Option &
         (iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nDR)

    INTEGER  :: iSlot
    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS, iP_Z, iP_X
    INTEGER  :: iNodeZ, iNodeE, iNodeX
    REAL(DP) :: Min_K, Max_K, Theta_1, Theta_2, Theta_P
    REAL(DP) :: Gamma_P, Gamma_Min
    REAL(DP) :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP) :: EnergyMomentum_0(nCR)
    REAL(DP) :: EnergyMomentum_1(nCR)

    IF( .NOT. UsePositivityLimiter .OR. nDOFZ == 1 ) RETURN

    CALL TimersStart( Timer_PL )

    CALL EnsurePositivityLimiterWorkspace( iZ_B0, iZ_E0, iSlot )

    N_R = nSpecies * PRODUCT( iZ_E0 - iZ_B0 + 1 )

    N_G = PRODUCT( iZ_E0(2:4) - iZ_B0(2:4) + 1 )

    IF ( iSlot == 1 ) THEN
      CALL ApplyPositivityLimiter_TwoMoment_Work &
        ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, &
          PositivityLimiter_RealizableCellAverage, PositivityLimiter_LimiterApplied, PositivityLimiter_ApplyEnergyLimiter, &
          PositivityLimiter_Theta_1_K, PositivityLimiter_Theta_2_K, PositivityLimiter_Energy_K, PositivityLimiter_dEnergy_K, &
          PositivityLimiter_Tau_Q, PositivityLimiter_N_Q, PositivityLimiter_N_P, PositivityLimiter_N_K, &
            PositivityLimiter_G1_Q, PositivityLimiter_G1_P, PositivityLimiter_G1_K, &
          PositivityLimiter_G2_Q, PositivityLimiter_G2_P, PositivityLimiter_G2_K, PositivityLimiter_G3_Q, &
            PositivityLimiter_G3_P, PositivityLimiter_G3_K, &
          PositivityLimiter_h_d_1_Q, PositivityLimiter_h_d_1_P, PositivityLimiter_h_d_2_Q, PositivityLimiter_h_d_2_P, &
            PositivityLimiter_h_d_3_Q, PositivityLimiter_h_d_3_P, &
          PositivityLimiter_V_u_1, PositivityLimiter_V_u_2, PositivityLimiter_V_u_3, &
            PositivityLimiter_W2_K, PositivityLimiter_W3_K, &
          uDR_Option )
    ELSE
      CALL ApplyPositivityLimiter_TwoMoment_Work &
        ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, &
          PositivityLimiter2_RealizableCellAverage, PositivityLimiter2_LimiterApplied, PositivityLimiter2_ApplyEnergyLimiter, &
          PositivityLimiter2_Theta_1_K, PositivityLimiter2_Theta_2_K, PositivityLimiter2_Energy_K, PositivityLimiter2_dEnergy_K, &
          PositivityLimiter2_Tau_Q, PositivityLimiter2_N_Q, PositivityLimiter2_N_P, PositivityLimiter2_N_K, &
            PositivityLimiter2_G1_Q, PositivityLimiter2_G1_P, PositivityLimiter2_G1_K, &
          PositivityLimiter2_G2_Q, PositivityLimiter2_G2_P, PositivityLimiter2_G2_K, PositivityLimiter2_G3_Q, &
            PositivityLimiter2_G3_P, PositivityLimiter2_G3_K, &
          PositivityLimiter2_h_d_1_Q, PositivityLimiter2_h_d_1_P, PositivityLimiter2_h_d_2_Q, PositivityLimiter2_h_d_2_P, &
            PositivityLimiter2_h_d_3_Q, PositivityLimiter2_h_d_3_P, &
          PositivityLimiter2_V_u_1, PositivityLimiter2_V_u_2, PositivityLimiter2_V_u_3, &
            PositivityLimiter2_W2_K, PositivityLimiter2_W3_K, &
          uDR_Option )
    END IF

    CALL TimersStop( Timer_PL )

  END SUBROUTINE ApplyPositivityLimiter_TwoMoment


  SUBROUTINE ApplyPositivityLimiter_TwoMoment_Work &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, &
      RealizableCellAverage, LimiterApplied, ApplyEnergyLimiter, &
      Theta_1_K, Theta_2_K, Energy_K, dEnergy_K, &
      Tau_Q, N_Q, N_P, N_K, G1_Q, G1_P, G1_K, &
      G2_Q, G2_P, G2_K, G3_Q, G3_P, G3_K, &
      h_d_1_Q, h_d_1_P, h_d_2_Q, h_d_2_P, h_d_3_Q, h_d_3_P, &
      V_u_1, V_u_2, V_u_3, W2_K, W3_K, &
      uDR_Option )

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE (1:nDOFE,iZ_B1(1):iZ_E1(1),1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX (1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4),1:nGF)
    REAL(DP), INTENT(in)    :: &
      U_F(1:nDOFX,iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4),1:nCF)
    REAL(DP), INTENT(inout) :: &
      U_R(1:nDOFZ,iZ_B1(1):iZ_E1(1),iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4),1:nCR,1:nSpecies)
    LOGICAL,  INTENT(inout) :: &
      RealizableCellAverage(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      LimiterApplied(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      ApplyEnergyLimiter(iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies)
    REAL(DP), INTENT(inout) :: &
      Theta_1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      Theta_2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      Energy_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      dEnergy_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      Tau_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)), &
      N_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      N_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      N_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G1_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G1_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G2_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G2_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G3_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G3_P(nPT_Z,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      G3_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      h_d_1_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)), &
      h_d_1_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)), &
      h_d_2_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)), &
      h_d_2_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)), &
      h_d_3_Q(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)), &
      h_d_3_P(nPT_X,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)), &
      V_u_1(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      V_u_2(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      V_u_3(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      W2_K(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      W3_K(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies)
    REAL(DP), INTENT(inout), OPTIONAL :: &
      uDR_Option(iZ_B1(2):iZ_E1(2),iZ_B1(3):iZ_E1(3),iZ_B1(4):iZ_E1(4),1:nDR)

    INTEGER  :: iNodeZ, iNodeE, iNodeX, iZ1, iZ2, iZ3, iZ4, iS, iP_Z, iP_X
    INTEGER  :: jNodeX, jNodeZ, nEnergyLimited
    INTEGER  :: iElementZS, nElementsZS, iRemZS
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E, nZ1, nZ2, nZ3, nZ4
    REAL(DP) :: Min_K, Max_K, Theta_1, Theta_2, Theta_P
    REAL(DP) :: Gamma_P, Gamma_Min, Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP) :: Val1, Val2, Val3, Val4, SumW, Sum1, Sum2, Sum3, Sum4, W_Tau, InterpVal
    REAL(DP) :: EnergyMomentum_0(nCR), EnergyMomentum_1(nCR)

    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, dZ4 => MeshX(3) % Width )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: GE, GX, U_F, U_R )
#if !defined(THORNADO_FLASH_INTERFACE)
    !$OMP TARGET ENTER DATA MAP( to: dZ1, dZ2, dZ3, dZ4 )
#endif
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA ASYNC &
    !$ACC COPYIN( GE, GX, U_F, U_R )
#if !defined(THORNADO_FLASH_INTERFACE)
    !$ACC ENTER DATA ASYNC COPYIN( dZ1, dZ2, dZ3, dZ4 )
#endif
#endif

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRESENT( Theta_1_K, Theta_2_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      Theta_1_K(iZ1,iZ2,iZ3,iZ4,iS) = One
      Theta_2_K(iZ1,iZ2,iZ3,iZ4,iS) = One

    END DO
    END DO
    END DO
    END DO
    END DO

#if !defined(THORNADO_FLASH_INTERFACE)
    CALL ComputeGlobalEnergyMomentum & ! --- For Global Tally ---
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, EnergyMomentum_0 )
#else
    EnergyMomentum_0 = Zero
#endif

    CALL TimersStart( Timer_PL_PointValues )

    ! Fused spatial scale-factor interpolation to positivity points (replaces
    ! h_d_1/2/3_Q permute + 3 MatrixMatrixMultiply calls; portable 1D/2D/3D).
#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP FIRSTPRIVATE( iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( jNodeX, InterpVal, Val1, Val2, Val3 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) ASYNC &
    !$ACC FIRSTPRIVATE( iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( jNodeX, InterpVal, Val1, Val2, Val3 ) &
    !$ACC PRESENT( GX, InterpMat_X, h_d_1_P, h_d_2_P, h_d_3_P )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) &
    !$OMP PRIVATE( jNodeX, InterpVal, Val1, Val2, Val3 )
#endif
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iP_X = 1, nPT_X

      Val1 = Zero
      Val2 = Zero
      Val3 = Zero
      DO jNodeX = 1, nDOFX
        InterpVal = InterpMat_X(iP_X,jNodeX)
        Val1 = Val1 + InterpVal * GX(jNodeX,iZ2,iZ3,iZ4,iGF_h_1)
        Val2 = Val2 + InterpVal * GX(jNodeX,iZ2,iZ3,iZ4,iGF_h_2)
        Val3 = Val3 + InterpVal * GX(jNodeX,iZ2,iZ3,iZ4,iGF_h_3)
      END DO
      h_d_1_P(iP_X,iZ2,iZ3,iZ4) = Val1
      h_d_2_P(iP_X,iZ2,iZ3,iZ4) = Val2
      h_d_3_P(iP_X,iZ2,iZ3,iZ4) = Val3

    END DO
    END DO
    END DO
    END DO

    CALL TimersStop( Timer_PL_PointValues )

    CALL TimersStart( Timer_PL_Permute )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( iNodeZ )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( iNodeZ ) &
    !$ACC PRESENT( Tau_Q, GX, GE )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( iNodeZ )
#endif
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        iNodeZ = (iNodeX-1) * nDOFE + iNodeE

        Tau_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4) &
          = GE(iNodeE,iZ1,iGE_Ep2) * GX(iNodeX,iZ2,iZ3,iZ4,iGF_SqrtGm)

      END DO
      END DO

    END DO
    END DO
    END DO
    END DO

    ! Fused unpack (U_R -> N_Q..G3_Q), interpolation to positivity points
    ! (InterpMat_Z -> N_P..G3_P), and cell averages (N_K..G3_K) in a single
    ! pass over phase-space elements (replaces 1 permute + 4 GEMMs + 4 CellAvg).
#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( iNodeZ, iP_Z, jNodeZ, W_Tau, InterpVal, &
    !$OMP          SumW, Sum1, Sum2, Sum3, Sum4, Val1, Val2, Val3, Val4 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( iNodeZ, iP_Z, jNodeZ, W_Tau, InterpVal, &
    !$ACC          SumW, Sum1, Sum2, Sum3, Sum4, Val1, Val2, Val3, Val4 ) &
    !$ACC PRESENT( U_R, Tau_Q, Weights_Q, InterpMat_Z, &
    !$ACC          N_Q, G1_Q, G2_Q, G3_Q, N_P, G1_P, G2_P, G3_P, &
    !$ACC          N_K, G1_K, G2_K, G3_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( iNodeZ, iP_Z, jNodeZ, W_Tau, InterpVal, &
    !$OMP          SumW, Sum1, Sum2, Sum3, Sum4, Val1, Val2, Val3, Val4 )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      SumW = Zero
      Sum1 = Zero
      Sum2 = Zero
      Sum3 = Zero
      Sum4 = Zero
      DO iNodeZ = 1, nDOFZ
        Val1 = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS)
        Val2 = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G1,iS)
        Val3 = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G2,iS)
        Val4 = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G3,iS)
        N_Q (iNodeZ,iZ1,iZ2,iZ3,iZ4,iS) = Val1
        G1_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS) = Val2
        G2_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS) = Val3
        G3_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS) = Val4
        W_Tau = Weights_Q(iNodeZ) * Tau_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4)
        SumW  = SumW + W_Tau
        Sum1  = Sum1 + W_Tau * Val1
        Sum2  = Sum2 + W_Tau * Val2
        Sum3  = Sum3 + W_Tau * Val3
        Sum4  = Sum4 + W_Tau * Val4
      END DO

      N_K (iZ1,iZ2,iZ3,iZ4,iS) = Sum1 / SumW
      G1_K(iZ1,iZ2,iZ3,iZ4,iS) = Sum2 / SumW
      G2_K(iZ1,iZ2,iZ3,iZ4,iS) = Sum3 / SumW
      G3_K(iZ1,iZ2,iZ3,iZ4,iS) = Sum4 / SumW

      DO iP_Z = 1, nPT_Z
        Val1 = Zero
        Val2 = Zero
        Val3 = Zero
        Val4 = Zero
        DO jNodeZ = 1, nDOFZ
          InterpVal = InterpMat_Z(iP_Z,jNodeZ)
          Val1 = Val1 + InterpVal * N_Q (jNodeZ,iZ1,iZ2,iZ3,iZ4,iS)
          Val2 = Val2 + InterpVal * G1_Q(jNodeZ,iZ1,iZ2,iZ3,iZ4,iS)
          Val3 = Val3 + InterpVal * G2_Q(jNodeZ,iZ1,iZ2,iZ3,iZ4,iS)
          Val4 = Val4 + InterpVal * G3_Q(jNodeZ,iZ1,iZ2,iZ3,iZ4,iS)
        END DO
        N_P (iP_Z,iZ1,iZ2,iZ3,iZ4,iS) = Val1
        G1_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) = Val2
        G2_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) = Val3
        G3_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) = Val4
      END DO

    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStop( Timer_PL_Permute )

    CALL CheckCellAverageRealizability &
           ( iZ_B0, iZ_E0, N_K, G1_K, G2_K, G3_K, &
             h_d_1_P, h_d_2_P, h_d_3_P, RealizableCellAverage )

    ! --- Ensure Bounded Density ---

    CALL TimersStart( Timer_PL_Theta_1 )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( Min_K, Max_K, Theta_1 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( Min_K, Max_K, Theta_1 ) &
    !$ACC PRESENT( LimiterApplied, &
    !$ACC          RealizableCellAverage, N_P, N_K, N_Q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( Min_K, Max_K, Theta_1 )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      LimiterApplied(iZ1,iZ2,iZ3,iZ4,iS) = .FALSE.

      IF( RealizableCellAverage(iZ1,iZ2,iZ3,iZ4,iS) )THEN

        Min_K = Min_1
        Max_K = Max_1

#if   defined( THORNADO_OMP_OL )
!        !$OMP PARALLEL DO SIMD &
!        !$OMP REDUCTION( min: Min_K ) &
!        !$OMP REDUCTION( max: Max_K )
#elif defined( THORNADO_OACC   )
        !$ACC LOOP VECTOR &
        !$ACC REDUCTION( min: Min_K ) &
        !$ACC REDUCTION( max: Max_K )
#endif
        DO iP_Z = 1, nPT_Z

          IF( .NOT. ( N_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) >= Min_1 &
                      .AND. N_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) <= Max_1 ) )THEN
            IF( N_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) /= N_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) )THEN
              Min_K = Min_1 - One
            ELSE
              Min_K = MIN( Min_K, N_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) )
              Max_K = MAX( Max_K, N_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS) )
            END IF
          END IF

        END DO

        IF( Min_K < Min_1 .OR. Max_K > Max_1 )THEN

          Theta_1 &
            = MIN( One, &
                   ABS( ( Min_1 - N_K(iZ1,iZ2,iZ3,iZ4,iS) ) &
                      / ( Min_K - N_K(iZ1,iZ2,iZ3,iZ4,iS)-SqrtTiny ) ), &
                   ABS( ( Max_1 - N_K(iZ1,iZ2,iZ3,iZ4,iS) ) &
                      / ( Max_K - N_K(iZ1,iZ2,iZ3,iZ4,iS)+SqrtTiny ) ) )

          Theta_1 = One_EPS * Theta_1

          CALL ApplyLimiter &
                 ( Theta_1, N_K(iZ1,iZ2,iZ3,iZ4,iS), &
                   N_Q(:,iZ1,iZ2,iZ3,iZ4,iS) )

          CALL ComputePointValuesZ_Single &
                 ( InterpMat_Z, &
                   N_Q(:,iZ1,iZ2,iZ3,iZ4,iS), &
                   N_P(:,iZ1,iZ2,iZ3,iZ4,iS) )

          LimiterApplied(iZ1,iZ2,iZ3,iZ4,iS) = .TRUE.

          Theta_1_K(iZ1,iZ2,iZ3,iZ4,iS) = Theta_1

        END IF

      END IF

    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStop( Timer_PL_Theta_1 )

    ! --- Ensure Positive "Gamma" ---

    CALL TimersStart( Timer_PL_Theta_2 )

    ! Flatten (iZ1, iZ2, iZ3, iZ4, iS) into one explicit phase-space/species loop
    ! to work around Cray CCE 20 not collapsing COLLAPSE(5) correctly under
    ! THORNADO_OMP_OL (where it degraded to partitioning only the outer iS loop).
    iZ1_B       = iZ_B0(1)
    iZ2_B       = iZ_B0(2)
    iZ3_B       = iZ_B0(3)
    iZ4_B       = iZ_B0(4)
    nZ1         = iZ_E0(1) - iZ_B0(1) + 1
    nZ2         = iZ_E0(2) - iZ_B0(2) + 1
    nZ3         = iZ_E0(3) - iZ_B0(3) + 1
    nZ4         = iZ_E0(4) - iZ_B0(4) + 1
    nElementsZS = MAX( 0, nZ1 ) * MAX( 0, nZ2 ) * MAX( 0, nZ3 ) * MAX( 0, nZ4 ) * MAX( 0, nSpecies )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iZ1, iZ2, iZ3, iZ4, iS, iRemZS, iP_Z, iP_X, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, Gamma_P, Theta_P, Theta_2, Gamma_Min ) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ2_B, iZ3_B, iZ4_B, nZ1, nZ2, nZ3, nZ4, nElementsZS )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR ASYNC &
    !$ACC PRIVATE( iZ1, iZ2, iZ3, iZ4, iS, iRemZS, iP_Z, iP_X, &
    !$ACC          Gm_dd_11, Gm_dd_22, Gm_dd_33, Gamma_P, Theta_P, Theta_2, Gamma_Min ) &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ2_B, iZ3_B, iZ4_B, nZ1, nZ2, nZ3, nZ4, nElementsZS ) &
    !$ACC PRESENT( RealizableCellAverage, LimiterApplied, Theta_2_K, &
    !$ACC          h_d_1_P, h_d_2_P, h_d_3_P, N_P, G1_P, G2_P, G3_P, &
    !$ACC          N_K, G1_K, G2_K, G3_K, N_Q, G1_Q, G2_Q, G3_Q, PointZ2X )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iZ1, iZ2, iZ3, iZ4, iS, iRemZS, iP_Z, iP_X, &
    !$OMP          Gm_dd_11, Gm_dd_22, Gm_dd_33, Gamma_P, Theta_P, Theta_2, Gamma_Min )
#endif
    DO iElementZS = 1, nElementsZS

      iRemZS = iElementZS - 1
      iZ1    = iZ1_B + MOD( iRemZS, nZ1 )
      iRemZS = iRemZS / nZ1
      iZ2    = iZ2_B + MOD( iRemZS, nZ2 )
      iRemZS = iRemZS / nZ2
      iZ3    = iZ3_B + MOD( iRemZS, nZ3 )
      iRemZS = iRemZS / nZ3
      iZ4    = iZ4_B + MOD( iRemZS, nZ4 )
      iS     = 1 + iRemZS / nZ4

      IF( RealizableCellAverage(iZ1,iZ2,iZ3,iZ4,iS) )THEN

        Theta_2   = One
        Gamma_Min = Min_2

        DO iP_Z = 1, nPT_Z

          iP_X = PointZ2X(iP_Z)

          Gm_dd_11 = MAX( h_d_1_P(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )
          Gm_dd_22 = MAX( h_d_2_P(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )
          Gm_dd_33 = MAX( h_d_3_P(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )

          Gamma_P &
            = GammaFun &
                ( N_P (iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                  G1_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                  G2_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                  G3_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                  Gm_dd_11, Gm_dd_22, Gm_dd_33 )

          IF( .NOT. ( Gamma_P >= Min_2 ) )THEN

            IF( Gamma_P == Gamma_P )THEN
              Gamma_Min = MIN( Gamma_P, Gamma_Min )
            ELSE
              Gamma_Min = Min_2 - One
            END IF

            CALL SolveTheta_Bisection &
                   ( N_P (iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                     G1_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                     G2_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                     G3_P(iP_Z,iZ1,iZ2,iZ3,iZ4,iS), &
                     N_K (     iZ1,iZ2,iZ3,iZ4,iS), &
                     G1_K(     iZ1,iZ2,iZ3,iZ4,iS), &
                     G2_K(     iZ1,iZ2,iZ3,iZ4,iS), &
                     G3_K(     iZ1,iZ2,iZ3,iZ4,iS), &
                     Gm_dd_11, Gm_dd_22, Gm_dd_33 , &
                     Theta_P )

            Theta_2 = MIN( Theta_2, Theta_P )

          END IF

        END DO

        IF( Gamma_Min < Min_2 )THEN

          ! --- Limit Towards Cell Average ---

          Theta_2 = One_EPS * Theta_2

          CALL ApplyLimiter &
                 ( Theta_2, N_K (iZ1,iZ2,iZ3,iZ4,iS), &
                   N_Q (:,iZ1,iZ2,iZ3,iZ4,iS) )
          CALL ApplyLimiter &
                 ( Theta_2, G1_K(iZ1,iZ2,iZ3,iZ4,iS), &
                   G1_Q(:,iZ1,iZ2,iZ3,iZ4,iS) )
          CALL ApplyLimiter &
                 ( Theta_2, G2_K(iZ1,iZ2,iZ3,iZ4,iS), &
                   G2_Q(:,iZ1,iZ2,iZ3,iZ4,iS) )
          CALL ApplyLimiter &
                 ( Theta_2, G3_K(iZ1,iZ2,iZ3,iZ4,iS), &
                   G3_Q(:,iZ1,iZ2,iZ3,iZ4,iS) )

          LimiterApplied(iZ1,iZ2,iZ3,iZ4,iS) = .TRUE.

          Theta_2_K(iZ1,iZ2,iZ3,iZ4,iS) = Theta_2

        END IF

      END IF

    END DO

    CALL TimersStop( Timer_PL_Theta_2 )

    CALL RecoverRealizableCellAverage &
           ( iZ_B0, iZ_E0, N_K, G1_K, G2_K, G3_K, N_Q, G1_Q, G2_Q, G3_Q, &
             h_d_1_P, h_d_2_P, h_d_3_P, RealizableCellAverage )

    CALL TimersStart( Timer_PL_EnergyLimiter )

    nEnergyLimited = 0
#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP FIRSTPRIVATE( iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP REDUCTION( +: nEnergyLimited )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC FIRSTPRIVATE( iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRESENT( LimiterApplied, ApplyEnergyLimiter ) &
    !$ACC REDUCTION( +: nEnergyLimited )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) REDUCTION( +: nEnergyLimited )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E

      ApplyEnergyLimiter(iZ2,iZ3,iZ4,iS) &
        = ANY( LimiterApplied(:,iZ2,iZ3,iZ4,iS) )
      IF( ApplyEnergyLimiter(iZ2,iZ3,iZ4,iS) ) &
        nEnergyLimited = nEnergyLimited + 1

    END DO
    END DO
    END DO
    END DO

    IF( nEnergyLimited > 0 .AND. ( UseEnergyLimiter .OR. PRESENT( uDR_Option ) ) )THEN
#if defined(THORNADO_FLASH_INTERFACE)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET ENTER DATA MAP( to: dZ1, dZ2, dZ3, dZ4 )
#elif defined(THORNADO_OACC)
      !$ACC ENTER DATA ASYNC COPYIN( dZ1, dZ2, dZ3, dZ4 )
#endif
#endif
      CALL ComputeLocalEnergy & ! --- For Energy Correction ---
             ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, &
               ApplyEnergyLimiter, Energy_K )
    END IF

    CALL TimersStop( Timer_PL_EnergyLimiter )

    CALL TimersStart( Timer_PL_Permute )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRESENT( U_R, N_Q, G1_Q, G2_Q, G3_Q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      U_R(:,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS) = N_Q (:,iZ1,iZ2,iZ3,iZ4,iS)
      U_R(:,iZ1,iZ2,iZ3,iZ4,iCR_G1,iS) = G1_Q(:,iZ1,iZ2,iZ3,iZ4,iS)
      U_R(:,iZ1,iZ2,iZ3,iZ4,iCR_G2,iS) = G2_Q(:,iZ1,iZ2,iZ3,iZ4,iS)
      U_R(:,iZ1,iZ2,iZ3,iZ4,iCR_G3,iS) = G3_Q(:,iZ1,iZ2,iZ3,iZ4,iS)

    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStop( Timer_PL_Permute )

    IF( nEnergyLimited > 0 .AND. ( UseEnergyLimiter .OR. PRESENT( uDR_Option ) ) )THEN

      CALL TimersStart( Timer_PL_EnergyLimiter )

      CALL ComputeLocalEnergy & ! --- For Energy Correction ---
             ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, &
               ApplyEnergyLimiter, dEnergy_K )

      ! --- Energy Change Due to Positivity Limiter ---

#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
      !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) ASYNC &
      !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
      !$ACC PRESENT( ApplyEnergyLimiter, dEnergy_K, Energy_K )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(5)
#endif
      DO iS  = 1, nSpecies
      DO iZ4 = iZ4_B, iZ4_E
      DO iZ3 = iZ3_B, iZ3_E
      DO iZ2 = iZ2_B, iZ2_E
      DO iZ1 = iZ1_B, iZ1_E

        IF( ApplyEnergyLimiter(iZ2,iZ3,iZ4,iS) )THEN

          dEnergy_K(iZ1,iZ2,iZ3,iZ4,iS) &
            = dEnergy_K(iZ1,iZ2,iZ3,iZ4,iS) - Energy_K(iZ1,iZ2,iZ3,iZ4,iS)

        END IF

      END DO
      END DO
      END DO
      END DO
      END DO

      CALL TimersStop( Timer_PL_EnergyLimiter )

      IF( UseEnergyLimiter )THEN
        CALL ApplyEnergyLimiter_TwoMoment &
               ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, &
                 ApplyEnergyLimiter, dEnergy_K, V_u_1, V_u_2, V_u_3, W2_K, W3_K )
      END IF

#if defined(THORNADO_FLASH_INTERFACE)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA MAP( release: dZ1, dZ2, dZ3, dZ4 )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA ASYNC DELETE( dZ1, dZ2, dZ3, dZ4 )
#endif
#endif

    END IF

#if !defined(THORNADO_FLASH_INTERFACE)
    CALL ComputeGlobalEnergyMomentum & ! --- For Global Tally ---
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, EnergyMomentum_1 )
#else
    EnergyMomentum_1 = Zero
#endif

    IF( PRESENT( uDR_Option ) )THEN

#if   defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
      !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
      !$OMP PRIVATE( iS, iZ1, Theta_1, Theta_2 )
#elif defined(THORNADO_OACC  )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
      !$ACC PRIVATE( iS, iZ1, Theta_1, Theta_2 ) &
      !$ACC PRESENT( uDR_Option, Theta_1_K, Theta_2_K, ApplyEnergyLimiter, dEnergy_K )
#elif defined(THORNADO_OMP   )
      !$OMP PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iS, iZ1, Theta_1, Theta_2 )
#endif
      DO iZ4 = iZ4_B, iZ4_E
      DO iZ3 = iZ3_B, iZ3_E
      DO iZ2 = iZ2_B, iZ2_E

        Theta_1 = One
        Theta_2 = One
        uDR_Option(iZ2,iZ3,iZ4,iDR_PL_dEnergy) = Zero
        DO iS = 1, nSpecies
          DO iZ1 = iZ1_B, iZ1_E
            Theta_1 = MIN( Theta_1, Theta_1_K(iZ1,iZ2,iZ3,iZ4,iS) )
            Theta_2 = MIN( Theta_2, Theta_2_K(iZ1,iZ2,iZ3,iZ4,iS) )
            IF( ApplyEnergyLimiter(iZ2,iZ3,iZ4,iS) )THEN
              uDR_Option(iZ2,iZ3,iZ4,iDR_PL_dEnergy) &
                = uDR_Option(iZ2,iZ3,iZ4,iDR_PL_dEnergy) &
                    + dEnergy_K(iZ1,iZ2,iZ3,iZ4,iS)
            END IF
          END DO
        END DO
        uDR_Option(iZ2,iZ3,iZ4,iDR_PL_Theta_1) = Theta_1
        uDR_Option(iZ2,iZ3,iZ4,iDR_PL_Theta_2) = Theta_2

      END DO
      END DO
      END DO

    END IF

#if defined(THORNADO_OMP_OL)
#if !defined(THORNADO_FLASH_INTERFACE)
    !$OMP TARGET EXIT DATA MAP( release: dZ1, dZ2, dZ3, dZ4 )
#endif
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: GE, GX, U_F ) &
    !$OMP MAP( from: U_R )
#elif defined(THORNADO_OACC)
#if !defined(THORNADO_FLASH_INTERFACE)
    !$ACC EXIT DATA ASYNC DELETE( dZ1, dZ2, dZ3, dZ4 )
#endif
    !$ACC EXIT DATA ASYNC &
    !$ACC DELETE( GE, GX, U_F ) &
    !$ACC COPYOUT( U_R )

    !$ACC WAIT
#endif

    END ASSOCIATE

    dEnergyMomentum_PL_TwoMoment = EnergyMomentum_1 - EnergyMomentum_0

  END SUBROUTINE ApplyPositivityLimiter_TwoMoment_Work


  SUBROUTINE ApplyEnergyLimiter_TwoMoment &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, ApplyEnergyLimiter, DeltaE, &
      V_u_1, V_u_2, V_u_3, W2_K, W3_K )

    USE MeshModule, ONLY: &
      MeshE, MeshX

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE (1:nDOFE, &
          iZ_B1(1):iZ_E1(1), &
          1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX (1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nGF)
    REAL(DP), INTENT(in) :: &
      U_F(1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCF)
    REAL(DP), INTENT(inout) :: &
      U_R(1:nDOFZ, &
          iZ_B1(1):iZ_E1(1), &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCR, &
          1:nSpecies)
    LOGICAL, INTENT(in)     :: &
      ApplyEnergyLimiter &
        (iZ_B0(2):iZ_E0(2), &
         iZ_B0(3):iZ_E0(3), &
         iZ_B0(4):iZ_E0(4), &
         nSpecies)
    REAL(DP), INTENT(in)    :: &
      DeltaE &
        (iZ_B0(1):iZ_E0(1), &
         iZ_B0(2):iZ_E0(2), &
         iZ_B0(3):iZ_E0(3), &
         iZ_B0(4):iZ_E0(4), &
         nSpecies)

    INTEGER  :: iZ2, iZ3, iZ4, iS
    INTEGER  :: iElementXS, nElementsXS, iRemXS
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ3_B, iZ4_B, nZ2, nZ3, nZ4
    INTEGER  :: iD1_B, iD1_E
    INTEGER  :: iZ_B0_1, iZ_E0_1, iZ_B0_2, iZ_E0_2, iZ_B0_3, iZ_E0_3, iZ_B0_4, iZ_E0_4
    INTEGER  :: iZ_B1_1, iZ_E1_1, iZ_B1_2, iZ_E1_2, iZ_B1_3, iZ_E1_3, iZ_B1_4, iZ_E1_4
    REAL(DP) :: dX1_Loc, dX2_Loc, dZ4_Loc
    LOGICAL  :: IsBatchX3

    REAL(DP), INTENT(inout) :: &
      V_u_1(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      V_u_2(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      V_u_3(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies), &
      W2_K (1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3), &
            iZ_B0(4):iZ_E0(4),nSpecies), &
      W3_K (1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3), &
            iZ_B0(4):iZ_E0(4),nSpecies)

    IF( UseEnergyLimiter ) THEN

    CALL TimersStart( Timer_PL_EnergyLimiter )

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, dZ4 => MeshX(3) % Width )

    ! Flatten (iZ2, iZ3, iZ4, iS) into one explicit spatial-element/species loop
    ! and delegate the per-element forward/backward energy sweep to the
    ! sequential device helper ApplyEnergyLimiter_Element. Keeping the nested
    ! iZ1/iNodeX/iNodeE/iNodeZ sweeps inside a DECLARE TARGET scalar routine
    ! prevents Cray CCE 21 from emitting divergent workgroup barriers across
    ! lanes that differ in ApplyEnergyLimiter(iZ2,iZ3,iZ4,iS).
    iZ1_B       = iZ_B0(1)
    iZ1_E       = iZ_E0(1)
    iZ2_B       = iZ_B0(2)
    iZ3_B       = iZ_B0(3)
    iZ4_B       = iZ_B0(4)
    nZ2         = iZ_E0(2) - iZ_B0(2) + 1
    nZ3         = iZ_E0(3) - iZ_B0(3) + 1
    nZ4         = iZ_E0(4) - iZ_B0(4) + 1
    nElementsXS = MAX( 0, nZ2 ) * MAX( 0, nZ3 ) * MAX( 0, nZ4 ) * MAX( 0, nSpecies )
    IsBatchX3   = BatchX3_Active
    iD1_B       = LBOUND( dZ1, 1 )
    iD1_E       = UBOUND( dZ1, 1 )
    iZ_B0_1     = iZ_B0(1); iZ_E0_1 = iZ_E0(1)
    iZ_B0_2     = iZ_B0(2); iZ_E0_2 = iZ_E0(2)
    iZ_B0_3     = iZ_B0(3); iZ_E0_3 = iZ_E0(3)
    iZ_B0_4     = iZ_B0(4); iZ_E0_4 = iZ_E0(4)
    iZ_B1_1     = iZ_B1(1); iZ_E1_1 = iZ_E1(1)
    iZ_B1_2     = iZ_B1(2); iZ_E1_2 = iZ_E1(2)
    iZ_B1_3     = iZ_B1(3); iZ_E1_3 = iZ_E1(3)
    iZ_B1_4     = iZ_B1(4); iZ_E1_4 = iZ_E1(4)

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iZ2, iZ3, iZ4, iS, iRemXS, dX1_Loc, dX2_Loc, dZ4_Loc ) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ3_B, iZ4_B, nZ2, nZ3, nZ4, nElementsXS, IsBatchX3, &
    !$OMP               iD1_B, iD1_E, iZ_B0_1, iZ_E0_1, iZ_B0_2, iZ_E0_2, iZ_B0_3, iZ_E0_3, iZ_B0_4, iZ_E0_4, &
    !$OMP               iZ_B1_1, iZ_E1_1, iZ_B1_2, iZ_E1_2, iZ_B1_3, iZ_E1_3, iZ_B1_4, iZ_E1_4 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR ASYNC &
    !$ACC PRIVATE( iZ2, iZ3, iZ4, iS, iRemXS, dX1_Loc, dX2_Loc, dZ4_Loc ) &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ3_B, iZ4_B, nZ2, nZ3, nZ4, nElementsXS, IsBatchX3, &
    !$ACC               iD1_B, iD1_E, iZ_B0_1, iZ_E0_1, iZ_B0_2, iZ_E0_2, iZ_B0_3, iZ_E0_3, iZ_B0_4, iZ_E0_4, &
    !$ACC               iZ_B1_1, iZ_E1_1, iZ_B1_2, iZ_E1_2, iZ_B1_3, iZ_E1_3, iZ_B1_4, iZ_E1_4 ) &
    !$ACC PRESENT( GE, GX, U_F, U_R, DeltaE, dZ1, dZ2, dZ3, dZ4, BatchX3_dX1, BatchX3_dX2, &
    !$ACC          Weights_Q, ApplyEnergyLimiter )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iZ2, iZ3, iZ4, iS, iRemXS, dX1_Loc, dX2_Loc, dZ4_Loc )
#endif
    DO iElementXS = 1, nElementsXS

      iRemXS = iElementXS - 1
      iZ2    = iZ2_B + MOD( iRemXS, nZ2 )
      iRemXS = iRemXS / nZ2
      iZ3    = iZ3_B + MOD( iRemXS, nZ3 )
      iRemXS = iRemXS / nZ3
      iZ4    = iZ4_B + MOD( iRemXS, nZ4 )
      iS     = 1 + iRemXS / nZ4

      IF( ApplyEnergyLimiter(iZ2,iZ3,iZ4,iS) )THEN

        IF( IsBatchX3 )THEN
          dX1_Loc = BatchX3_dX1(iZ4)
          dX2_Loc = BatchX3_dX2(iZ4)
        ELSE
          dX1_Loc = dZ2(iZ2)
          dX2_Loc = dZ3(iZ3)
        END IF
        dZ4_Loc = dZ4(iZ4)

        CALL ApplyEnergyLimiter_Element &
               ( iZ1_B, iZ1_E, iZ2, iZ3, iZ4, iS, &
                 dX1_Loc, dX2_Loc, dZ4_Loc, &
                 iD1_B, iD1_E, dZ1, Weights_Q, &
                 iZ_B0_1, iZ_E0_1, iZ_B0_2, iZ_E0_2, iZ_B0_3, iZ_E0_3, iZ_B0_4, iZ_E0_4, &
                 iZ_B1_1, iZ_E1_1, iZ_B1_2, iZ_E1_2, iZ_B1_3, iZ_E1_3, iZ_B1_4, iZ_E1_4, &
                 GE, GX, U_F, DeltaE, U_R )

      END IF ! --- ANY( LimiterApplied )

    END DO

    END ASSOCIATE

    CALL TimersStop( Timer_PL_EnergyLimiter )

    ENDIF

  END SUBROUTINE ApplyEnergyLimiter_TwoMoment


  SUBROUTINE ApplyEnergyLimiter_Element &
    ( iZ1_B, iZ1_E, iZ2, iZ3, iZ4, iS, &
      dX1_Loc, dX2_Loc, dZ4_Loc, &
      iD1_B, iD1_E, dZ1, Weights_Q_In, &
      iZ_B0_1, iZ_E0_1, iZ_B0_2, iZ_E0_2, iZ_B0_3, iZ_E0_3, iZ_B0_4, iZ_E0_4, &
      iZ_B1_1, iZ_E1_1, iZ_B1_2, iZ_E1_2, iZ_B1_3, iZ_E1_3, iZ_B1_4, iZ_E1_4, &
      GE, GX, U_F, DeltaE, U_R )
    ! Sequential per-(iZ2, iZ3, iZ4, iS) forward and backward energy-conservation
    ! sweep called from ApplyEnergyLimiter_TwoMoment. Explicit-shape array
    ! arguments avoid device array descriptors and keep all inner loops strictly
    ! per-thread with zero workgroup barriers.

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in) :: iZ1_B, iZ1_E, iZ2, iZ3, iZ4, iS
    REAL(DP), INTENT(in) :: dX1_Loc, dX2_Loc, dZ4_Loc
    INTEGER,  INTENT(in) :: iD1_B, iD1_E
    REAL(DP), INTENT(in) :: dZ1(iD1_B:iD1_E)
    REAL(DP), INTENT(in) :: Weights_Q_In(1:nDOFZ)
    INTEGER,  INTENT(in) :: iZ_B0_1, iZ_E0_1, iZ_B0_2, iZ_E0_2, iZ_B0_3, iZ_E0_3, iZ_B0_4, iZ_E0_4
    INTEGER,  INTENT(in) :: iZ_B1_1, iZ_E1_1, iZ_B1_2, iZ_E1_2, iZ_B1_3, iZ_E1_3, iZ_B1_4, iZ_E1_4
    REAL(DP), INTENT(in) :: GE (1:nDOFE, iZ_B1_1:iZ_E1_1, 1:nGE)
    REAL(DP), INTENT(in) :: GX (1:nDOFX, iZ_B1_2:iZ_E1_2, iZ_B1_3:iZ_E1_3, iZ_B1_4:iZ_E1_4, 1:nGF)
    REAL(DP), INTENT(in) :: U_F(1:nDOFX, iZ_B1_2:iZ_E1_2, iZ_B1_3:iZ_E1_3, iZ_B1_4:iZ_E1_4, 1:nCF)
    REAL(DP), INTENT(in) :: &
      DeltaE(iZ_B0_1:iZ_E0_1, iZ_B0_2:iZ_E0_2, iZ_B0_3:iZ_E0_3, iZ_B0_4:iZ_E0_4, 1:nSpecies)
    REAL(DP), INTENT(inout) :: &
      U_R(1:nDOFZ, iZ_B1_1:iZ_E1_1, iZ_B1_2:iZ_E1_2, iZ_B1_3:iZ_E1_3, iZ_B1_4:iZ_E1_4, 1:nCR, 1:nSpecies)

    INTEGER  :: iNodeE, iNodeX, iNodeZ, iZ1, iK1, iK2
    REAL(DP) :: N_K1, N_K2, E_K1, E_K2, ResidualE, MinN_K1, MinN_K2
    REAL(DP) :: Theta_K1, Theta_K2, MinTheta_K1, MinTheta_K2
    REAL(DP) :: Vu1_X, Vu2_X, Vu3_X, SqrtGm_X
    REAL(DP) :: dZ1_K1_Vol, dZ1_K2_Vol, W2_Loc, W3_Loc
    REAL(DP) :: N_Loc, Scale_K1, Scale_K2

    ResidualE = DeltaE(iZ1_B,iZ2,iZ3,iZ4,iS)

    DO iZ1 = iZ1_B, iZ1_E - 1 ! --- Forward Sweep

      iK1 = iZ1
      iK2 = iZ1 + 1

      dZ1_K1_Vol = dZ1(iK1) * dX1_Loc * dX2_Loc * dZ4_Loc * W_Factor
      dZ1_K2_Vol = dZ1(iK2) * dX1_Loc * dX2_Loc * dZ4_Loc * W_Factor

      N_K1    = Zero
      N_K2    = Zero
      E_K1    = Zero
      E_K2    = Zero
      MinN_K1 = U_R(1,iK1,iZ2,iZ3,iZ4,iCR_N,iS)
      MinN_K2 = U_R(1,iK2,iZ2,iZ3,iZ4,iCR_N,iS)

      DO iNodeX = 1, nDOFX

        Vu1_X = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S1) &
                  / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11) )
        Vu2_X = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S2) &
                  / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22) )
        Vu3_X = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S3) &
                  / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33) )
        SqrtGm_X = GX(iNodeX,iZ2,iZ3,iZ4,iGF_SqrtGm)

        DO iNodeE = 1, nDOFE

          iNodeZ = ( iNodeX - 1 ) * nDOFE + iNodeE

          W2_Loc = dZ1_K1_Vol * GE(iNodeE,iK1,iGE_Ep2) * SqrtGm_X * Weights_Q_In(iNodeZ)
          W3_Loc = dZ1_K1_Vol * GE(iNodeE,iK1,iGE_Ep3) * SqrtGm_X * Weights_Q_In(iNodeZ)
          N_Loc  = U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_N,iS)
          N_K1   = N_K1 + W2_Loc * N_Loc
          E_K1   = E_K1 + W3_Loc &
                     * ( N_Loc &
                         + Vu1_X * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G1,iS) &
                         + Vu2_X * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G2,iS) &
                         + Vu3_X * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G3,iS) )
          MinN_K1 = MIN( MinN_K1, N_Loc )

          W2_Loc = dZ1_K2_Vol * GE(iNodeE,iK2,iGE_Ep2) * SqrtGm_X * Weights_Q_In(iNodeZ)
          W3_Loc = dZ1_K2_Vol * GE(iNodeE,iK2,iGE_Ep3) * SqrtGm_X * Weights_Q_In(iNodeZ)
          N_Loc  = U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_N,iS)
          N_K2   = N_K2 + W2_Loc * N_Loc
          E_K2   = E_K2 + W3_Loc &
                     * ( N_Loc &
                         + Vu1_X * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G1,iS) &
                         + Vu2_X * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G2,iS) &
                         + Vu3_X * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G3,iS) )
          MinN_K2 = MIN( MinN_K2, N_Loc )

        END DO
      END DO

      IF( MinN_K1 > TINY(One) )THEN
        MinTheta_K1 = MIN( Zero, Min_1 / MinN_K1 - One )
      ELSE
        MinTheta_K1 = Zero
      END IF
      IF( MinN_K2 > TINY(One) )THEN
        MinTheta_K2 = MIN( Zero, Min_1 / MinN_K2 - One )
      ELSE
        MinTheta_K2 = Zero
      END IF

      Theta_K1 = Zero
      Theta_K2 = Zero
      CALL UpdateResidualEnergy &
             ( N_K1, N_K2, E_K1, E_K2, DeltaE(iK2,iZ2,iZ3,iZ4,iS), &
               MinTheta_K1, MinTheta_K2, ResidualE, Theta_K1, Theta_K2 )

      IF( Theta_K1 /= Zero )THEN
        Scale_K1 = One + Theta_K1
        DO iNodeZ = 1, nDOFZ
          U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_N ,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_N ,iS)
          U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G1,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G1,iS)
          U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G2,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G2,iS)
          U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G3,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G3,iS)
        END DO
      END IF
      IF( Theta_K2 /= Zero )THEN
        Scale_K2 = One + Theta_K2
        DO iNodeZ = 1, nDOFZ
          U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_N ,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_N ,iS)
          U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G1,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G1,iS)
          U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G2,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G2,iS)
          U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G3,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G3,iS)
        END DO
      END IF

    END DO

    IF( ABS( ResidualE ) > Zero )THEN

      DO iZ1 = iZ1_E - 2, iZ1_B, - 1 ! Backward Sweep

        iK1 = iZ1
        iK2 = iZ1 + 1

        dZ1_K1_Vol = dZ1(iK1) * dX1_Loc * dX2_Loc * dZ4_Loc * W_Factor
        dZ1_K2_Vol = dZ1(iK2) * dX1_Loc * dX2_Loc * dZ4_Loc * W_Factor

        N_K1    = Zero
        N_K2    = Zero
        E_K1    = Zero
        E_K2    = Zero
        MinN_K1 = U_R(1,iK1,iZ2,iZ3,iZ4,iCR_N,iS)
        MinN_K2 = U_R(1,iK2,iZ2,iZ3,iZ4,iCR_N,iS)

        DO iNodeX = 1, nDOFX

          Vu1_X = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S1) &
                    / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11) )
          Vu2_X = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S2) &
                    / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22) )
          Vu3_X = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S3) &
                    / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33) )
          SqrtGm_X = GX(iNodeX,iZ2,iZ3,iZ4,iGF_SqrtGm)

          DO iNodeE = 1, nDOFE

            iNodeZ = ( iNodeX - 1 ) * nDOFE + iNodeE

            W2_Loc = dZ1_K1_Vol * GE(iNodeE,iK1,iGE_Ep2) * SqrtGm_X * Weights_Q_In(iNodeZ)
            W3_Loc = dZ1_K1_Vol * GE(iNodeE,iK1,iGE_Ep3) * SqrtGm_X * Weights_Q_In(iNodeZ)
            N_Loc  = U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_N,iS)
            N_K1   = N_K1 + W2_Loc * N_Loc
            E_K1   = E_K1 + W3_Loc &
                       * ( N_Loc &
                           + Vu1_X * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G1,iS) &
                           + Vu2_X * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G2,iS) &
                           + Vu3_X * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G3,iS) )
            MinN_K1 = MIN( MinN_K1, N_Loc )

            W2_Loc = dZ1_K2_Vol * GE(iNodeE,iK2,iGE_Ep2) * SqrtGm_X * Weights_Q_In(iNodeZ)
            W3_Loc = dZ1_K2_Vol * GE(iNodeE,iK2,iGE_Ep3) * SqrtGm_X * Weights_Q_In(iNodeZ)
            N_Loc  = U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_N,iS)
            N_K2   = N_K2 + W2_Loc * N_Loc
            E_K2   = E_K2 + W3_Loc &
                       * ( N_Loc &
                           + Vu1_X * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G1,iS) &
                           + Vu2_X * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G2,iS) &
                           + Vu3_X * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G3,iS) )
            MinN_K2 = MIN( MinN_K2, N_Loc )

          END DO
        END DO

        IF( MinN_K1 > TINY(One) )THEN
          MinTheta_K1 = MIN( Zero, Min_1 / MinN_K1 - One )
        ELSE
          MinTheta_K1 = Zero
        END IF
        IF( MinN_K2 > TINY(One) )THEN
          MinTheta_K2 = MIN( Zero, Min_1 / MinN_K2 - One )
        ELSE
          MinTheta_K2 = Zero
        END IF

        Theta_K1 = Zero
        Theta_K2 = Zero
        CALL UpdateResidualEnergy &
               ( N_K1, N_K2, E_K1, E_K2, Zero, &
                 MinTheta_K1, MinTheta_K2, ResidualE, Theta_K1, Theta_K2 )

        IF( Theta_K1 /= Zero )THEN
          Scale_K1 = One + Theta_K1
          DO iNodeZ = 1, nDOFZ
            U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_N ,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_N ,iS)
            U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G1,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G1,iS)
            U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G2,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G2,iS)
            U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G3,iS) = Scale_K1 * U_R(iNodeZ,iK1,iZ2,iZ3,iZ4,iCR_G3,iS)
          END DO
        END IF
        IF( Theta_K2 /= Zero )THEN
          Scale_K2 = One + Theta_K2
          DO iNodeZ = 1, nDOFZ
            U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_N ,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_N ,iS)
            U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G1,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G1,iS)
            U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G2,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G2,iS)
            U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G3,iS) = Scale_K2 * U_R(iNodeZ,iK2,iZ2,iZ3,iZ4,iCR_G3,iS)
          END DO
        END IF

      END DO

    END IF ! --- ABS( ResidualE ) > Zero

  END SUBROUTINE ApplyEnergyLimiter_Element


  SUBROUTINE ComputePointValuesZ( iZ_B0, iZ_E0, U_Q, U_P )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4)
    REAL(DP), INTENT(in)  :: &
      U_Q(nDOFZ, &
          iZ_B0(1):iZ_E0(1), &
          iZ_B0(2):iZ_E0(2), &
          iZ_B0(3):iZ_E0(3), &
          iZ_B0(4):iZ_E0(4), &
          nSpecies)
    REAL(DP), INTENT(inout) :: &
      U_P(nPT_Z, &
          iZ_B0(1):iZ_E0(1), &
          iZ_B0(2):iZ_E0(2), &
          iZ_B0(3):iZ_E0(3), &
          iZ_B0(4):iZ_E0(4), &
          nSpecies)

    CALL TimersStart( Timer_PL_PointValues )

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nPT_Z, N_R, nDOFZ, One, InterpMat_Z, nPT_Z, &
             U_Q, nDOFZ, Zero, U_P, nPT_Z )

    CALL TimersStop( Timer_PL_PointValues )

  END SUBROUTINE ComputePointValuesZ


  SUBROUTINE ComputePointValuesZ_Single( InterpMat_Z, U_Q, U_P )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE VECTOR
#endif

    REAL(DP), INTENT(in)  :: &
     InterpMat_Z(nPT_Z,nDOFZ)
    REAL(DP), INTENT(in)  :: &
      U_Q(nDOFZ)
    REAL(DP), INTENT(out) :: &
      U_P(nPT_Z)

    REAL(DP) :: SUM1
    INTEGER  :: iNodeZ, iP_Z

#if   defined( THORNADO_OMP_OL )
    !!$OMP PARALLEL DO SIMD &
    !!$OMP PRIVATE( SUM1 )
#elif defined( THORNADO_OACC   )
    !$ACC LOOP VECTOR &
    !$ACC PRIVATE( SUM1 )
#endif
    DO iP_Z = 1, nPT_Z
      SUM1 = Zero
      DO iNodeZ = 1, nDOFZ
        SUM1 = SUM1 + InterpMat_Z(iP_Z,iNodeZ) * U_Q(iNodeZ)
      END DO
      U_P(iP_Z) = SUM1
    END DO

  END SUBROUTINE ComputePointValuesZ_Single


  SUBROUTINE ComputePointValuesX( iZ_B0, iZ_E0, U_Q, U_P )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4)
    REAL(DP), INTENT(in)  :: &
      U_Q(nDOFX, &
          iZ_B0(2):iZ_E0(2), &
          iZ_B0(3):iZ_E0(3), &
          iZ_B0(4):iZ_E0(4))
    REAL(DP), INTENT(inout) :: &
      U_P(nPT_X, &
          iZ_B0(2):iZ_E0(2), &
          iZ_B0(3):iZ_E0(3), &
          iZ_B0(4):iZ_E0(4))

    CALL TimersStart( Timer_PL_PointValues )

    CALL MatrixMatrixMultiply &
           ( 'N', 'N', nPT_X, N_G, nDOFX, One, InterpMat_X, nPT_X, &
             U_Q, nDOFX, Zero, U_P, nPT_X )

    CALL TimersStop( Timer_PL_PointValues )

  END SUBROUTINE ComputePointValuesX


  SUBROUTINE ComputeCellAverage( iZ_B0, iZ_E0, Tau_Q, U_Q, U_K )

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4)
    REAL(DP), INTENT(in)  :: &
      Tau_Q(nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
                  iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4))
    REAL(DP), INTENT(in)  :: &
      U_Q  (nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
                  iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies)
    REAL(DP), INTENT(out) :: &
      U_K  (      iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
                  iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies)

    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS, iNodeZ
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E
    REAL(DP) :: SUM1, SUM2

    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

    CALL TimersStart( Timer_PL_CellAverage )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( SUM1, SUM2 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( SUM1, SUM2 ) &
    !$ACC PRESENT( U_K, Weights_Q, Tau_Q, U_Q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( SUM1, SUM2 )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      SUM1 = Zero
      SUM2 = Zero
      DO iNodeZ = 1, nDOFZ
        SUM1 = SUM1 + Weights_Q(iNodeZ) * Tau_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4) * U_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS)
        SUM2 = SUM2 + Weights_Q(iNodeZ) * Tau_Q(iNodeZ,iZ1,iZ2,iZ3,iZ4)
      END DO
      U_K(iZ1,iZ2,iZ3,iZ4,iS) = SUM1 / SUM2

    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStop( Timer_PL_CellAverage )

  END SUBROUTINE ComputeCellAverage


  SUBROUTINE CheckCellAverageRealizability &
    ( iZ_B0, iZ_E0, N_K, G1_K, G2_K, G3_K, h_d_1, h_d_2, h_d_3, &
      RealizableCellAverage )

    INTEGER,  INTENT(in) :: &
      iZ_B0(4), iZ_E0(4)
    REAL(DP), INTENT(in) :: &
      N_K (iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in) :: &
      G1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in) :: &
      G2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in) :: &
      G3_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in) :: &
      h_d_1(nPT_X, &
            iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4))
    REAL(DP), INTENT(in) :: &
      h_d_2(nPT_X, &
            iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4))
    REAL(DP), INTENT(in) :: &
      h_d_3(nPT_X, &
            iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4))
    LOGICAL, INTENT(out) :: &
      RealizableCellAverage &
          (iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)

    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS, iP_X
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E
    REAL(DP) :: Gm_dd_11, Gm_dd_22, Gm_dd_33, Gamma_K

    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( Gm_dd_11, Gm_dd_22, Gm_dd_33, Gamma_K )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( Gm_dd_11, Gm_dd_22, Gm_dd_33, Gamma_K ) &
    !$ACC PRESENT( RealizableCellAverage, &
    !$ACC          h_d_1, h_d_2, h_d_3, N_K, G1_K, G2_K, G3_K )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( Gm_dd_11, Gm_dd_22, Gm_dd_33, Gamma_K )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      RealizableCellAverage(iZ1,iZ2,iZ3,iZ4,iS) = .TRUE.

      ! --- Check for Negative / Out-of-Bounds / NaN Density ---

      IF( .NOT. ( N_K(iZ1,iZ2,iZ3,iZ4,iS) >= Min_1 &
                  .AND. N_K(iZ1,iZ2,iZ3,iZ4,iS) <= Max_1 ) )THEN

        RealizableCellAverage(iZ1,iZ2,iZ3,iZ4,iS) = .FALSE.

      ELSE

        ! --- Check for Negative "Gamma" ---

        DO iP_X = 1, nPT_X

          Gm_dd_11 = MAX( h_d_1(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )
          Gm_dd_22 = MAX( h_d_2(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )
          Gm_dd_33 = MAX( h_d_3(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )

          Gamma_K &
            = GammaFun &
                ( N_K (iZ1,iZ2,iZ3,iZ4,iS), &
                  G1_K(iZ1,iZ2,iZ3,iZ4,iS), &
                  G2_K(iZ1,iZ2,iZ3,iZ4,iS), &
                  G3_K(iZ1,iZ2,iZ3,iZ4,iS), &
                  Gm_dd_11, Gm_dd_22, Gm_dd_33 )

          IF( .NOT. ( Gamma_K >= Min_2 ) )THEN

            RealizableCellAverage(iZ1,iZ2,iZ3,iZ4,iS) = .FALSE.

          END IF

        END DO

      END IF

    END DO
    END DO
    END DO
    END DO
    END DO

  END SUBROUTINE CheckCellAverageRealizability


  SUBROUTINE RecoverRealizableCellAverage &
    ( iZ_B0, iZ_E0, N_K, G1_K, G2_K, G3_K, N_Q, G1_Q, G2_Q, G3_Q, &
      h_d_1, h_d_2, h_d_3, RealizableCellAverage )

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4)
    REAL(DP), INTENT(in)    :: &
      N_K (iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in)    :: &
      G1_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in)    :: &
      G2_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in)    :: &
      G3_K(iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(inout) :: &
      N_Q (nDOFZ, &
           iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(inout) :: &
      G1_Q(nDOFZ, &
           iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(inout) :: &
      G2_Q(nDOFZ, &
           iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(inout) :: &
      G3_Q(nDOFZ, &
           iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)
    REAL(DP), INTENT(in) :: &
      h_d_1(nPT_X, &
            iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4))
    REAL(DP), INTENT(in) :: &
      h_d_2(nPT_X, &
            iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4))
    REAL(DP), INTENT(in) :: &
      h_d_3(nPT_X, &
            iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4))
    LOGICAL,  INTENT(in) :: &
      RealizableCellAverage &
          (iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2), &
           iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4), &
           nSpecies)

    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS, iP_X
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E
    REAL(DP) :: Gm_dd_11, Gm_dd_22, Gm_dd_33, absG_K

    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP PRIVATE( absG_K, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC PRIVATE( absG_K, Gm_dd_11, Gm_dd_22, Gm_dd_33 ) &
    !$ACC PRESENT( RealizableCellAverage, &
    !$ACC          h_d_1, h_d_2, h_d_3, &
    !$ACC          N_K, G1_K, G2_K, G3_K, N_Q, G1_Q, G2_Q, G3_Q )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( absG_K, Gm_dd_11, Gm_dd_22, Gm_dd_33 )
#endif
    DO iS  = 1, nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      IF( .NOT. RealizableCellAverage(iZ1,iZ2,iZ3,iZ4,iS) )THEN

        IF( .NOT. ( N_K(iZ1,iZ2,iZ3,iZ4,iS) >= Min_1 ) )THEN

          N_Q (:,iZ1,iZ2,iZ3,iZ4,iS) = 1.1_DP * Min_1
          G1_Q(:,iZ1,iZ2,iZ3,iZ4,iS) = Zero
          G2_Q(:,iZ1,iZ2,iZ3,iZ4,iS) = Zero
          G3_Q(:,iZ1,iZ2,iZ3,iZ4,iS) = Zero

        ELSE

          absG_K = Zero
          DO iP_X = 1, nPT_X

            Gm_dd_11 = MAX( h_d_1(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )
            Gm_dd_22 = MAX( h_d_2(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )
            Gm_dd_33 = MAX( h_d_3(iP_X,iZ2,iZ3,iZ4)**2, SqrtTiny )

            ! Reuse scaled norm from GammaFun (N=0 -> -|G|_Gm) to avoid G**2/Gm underflow.
            absG_K &
              = MAX( absG_K, -GammaFun( Zero, &
                                        G1_K(iZ1,iZ2,iZ3,iZ4,iS), &
                                        G2_K(iZ1,iZ2,iZ3,iZ4,iS), &
                                        G3_K(iZ1,iZ2,iZ3,iZ4,iS), &
                                        Gm_dd_11, Gm_dd_22, Gm_dd_33 ) )

          END DO

          IF( .NOT. ( absG_K > TINY(One) ) )THEN
            N_Q (:,iZ1,iZ2,iZ3,iZ4,iS) = MIN( N_K(iZ1,iZ2,iZ3,iZ4,iS), Max_1 )
            G1_Q(:,iZ1,iZ2,iZ3,iZ4,iS) = Zero
            G2_Q(:,iZ1,iZ2,iZ3,iZ4,iS) = Zero
            G3_Q(:,iZ1,iZ2,iZ3,iZ4,iS) = Zero
          ELSE
            N_Q (:,iZ1,iZ2,iZ3,iZ4,iS) &
              = MIN( N_K(iZ1,iZ2,iZ3,iZ4,iS), Max_1 )

            G1_Q(:,iZ1,iZ2,iZ3,iZ4,iS) &
              = ( G1_K(iZ1,iZ2,iZ3,iZ4,iS) / absG_K ) &
                  * 0.99_DP * N_Q(1,iZ1,iZ2,iZ3,iZ4,iS)

            G2_Q(:,iZ1,iZ2,iZ3,iZ4,iS) &
              = ( G2_K(iZ1,iZ2,iZ3,iZ4,iS) / absG_K ) &
                  * 0.99_DP * N_Q(1,iZ1,iZ2,iZ3,iZ4,iS)

            G3_Q(:,iZ1,iZ2,iZ3,iZ4,iS) &
              = ( G3_K(iZ1,iZ2,iZ3,iZ4,iS) / absG_K ) &
                  * 0.99_DP * N_Q(1,iZ1,iZ2,iZ3,iZ4,iS)
          END IF

        END IF

      END IF

    END DO
    END DO
    END DO
    END DO
    END DO

  END SUBROUTINE RecoverRealizableCellAverage


  REAL(DP) FUNCTION GammaFun( N, G1, G2, G3, Gm_dd_11, Gm_dd_22, Gm_dd_33 )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: N, G1, G2, G3
    REAL(DP), INTENT(in) :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP) :: g1o, g2o, g3o, gMax, NormG
    REAL(DP), PARAMETER :: SubnormalScale = 18446744073709551616.0_DP ! 2**64

    ! Scaled orthonormal norm avoids G**2/Gm_dd underflow for |G| < 1e-154*sqrt(Gm)
    ! and propagates NaN explicitly instead of swallowing via MAX.
    g1o = ABS( G1 ) / SQRT( Gm_dd_11 )
    g2o = ABS( G2 ) / SQRT( Gm_dd_22 )
    g3o = ABS( G3 ) / SQRT( Gm_dd_33 )
    IF( .NOT. ( g1o == g1o .AND. g2o == g2o .AND. g3o == g3o ) )THEN
      GammaFun = g1o + g2o + g3o
      RETURN
    END IF
    gMax = MAX( g1o, g2o, g3o )
    IF( gMax == Zero )THEN
      NormG = Zero
    ELSE IF( gMax <= TINY(One) )THEN
      NormG = SQRT( ( g1o * SubnormalScale )**2 &
                  + ( g2o * SubnormalScale )**2 &
                  + ( g3o * SubnormalScale )**2 ) / SubnormalScale
    ELSE
      NormG = gMax * SQRT( ( g1o / gMax )**2 &
                         + ( g2o / gMax )**2 &
                         + ( g3o / gMax )**2 )
    END IF

    GammaFun = N - NormG

    RETURN
  END FUNCTION GammaFun


  SUBROUTINE SolveTheta_Bisection &
    ( N_P, G1_P, G2_P, G3_P, N_K, G1_K, G2_K, G3_K, &
      Gm_dd_11, Gm_dd_22, Gm_dd_33, Theta )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: N_P, G1_P, G2_P, G3_P
    REAL(DP), INTENT(in)  :: N_K, G1_K, G2_K, G3_K
    REAL(DP), INTENT(in)  :: Gm_dd_11, Gm_dd_22, Gm_dd_33
    REAL(DP), INTENT(out) :: Theta

    INTEGER,  PARAMETER :: ITERATION_MAX = 12
    REAL(DP), PARAMETER :: dx_min = 1.0d-3

    LOGICAL  :: CONVERGED
    INTEGER  :: ITERATION
    REAL(DP) :: x_a, x_b, x_c, dx
    REAL(DP) :: f_a, f_b, f_c

    x_a = Zero
    f_a = GammaFun &
            ( N_K, G1_K, G2_K, G3_K, Gm_dd_11, Gm_dd_22, Gm_dd_33 ) - Min_2

    x_b = One
    f_b = GammaFun &
            ( N_P, G1_P, G2_P, G3_P, Gm_dd_11, Gm_dd_22, Gm_dd_33 ) - Min_2

    dx = One

    ITERATION = 0
    CONVERGED = .FALSE.
    DO WHILE ( .NOT. CONVERGED .AND. ITERATION < ITERATION_MAX )

      ITERATION = ITERATION + 1

      dx = Half * dx
      x_c = x_a + dx

      f_c = GammaFun &
              ( x_c * N_P  + ( One - x_c ) * N_K,  &
                x_c * G1_P + ( One - x_c ) * G1_K, &
                x_c * G2_P + ( One - x_c ) * G2_K, &
                x_c * G3_P + ( One - x_c ) * G3_K, &
                Gm_dd_11, Gm_dd_22, Gm_dd_33 ) - Min_2

      ! Direct sign check (f_a >= 0 by invariant) avoids f_a * f_c underflow to
      ! 0.0 near Min_2 = SqrtTiny and rejects NaN cleanly onto the b side.
      IF( .NOT. ( f_c >= Zero ) )THEN

        x_b = x_c
        f_b = f_c

      ELSE

        x_a = x_c
        f_a = f_c

      END IF

      IF( dx < dx_min ) CONVERGED = .TRUE.

    END DO

    IF( ITERATION >= ITERATION_MAX )THEN
      Theta = Zero
    ELSE
      Theta = x_a
    END IF

  END SUBROUTINE SolveTheta_Bisection


  REAL(DP) FUNCTION ElementNumber( W, N )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE VECTOR
#endif

    REAL(DP), INTENT(in) :: W(nDOFZ)
    REAL(DP), INTENT(in) :: N(nDOFZ)

    INTEGER :: iNodeZ

    ElementNumber = Zero

#if defined  ( THORNADO_OMP_OL )
!    !$OMP PARALLEL DO SIMD &
!    !$OMP REDUCTION( +: ElementNumber )
#elif defined( THORNADO_OACC   )
    !$ACC LOOP VECTOR &
    !$ACC REDUCTION( +: ElementNumber )
#endif
    DO iNodeZ = 1, nDOFZ

      ElementNumber = ElementNumber + W(iNodeZ) * N(iNodeZ)

    END DO

    RETURN
  END FUNCTION ElementNumber


  REAL(DP) FUNCTION ElementEnergy &
    ( W, N, G_d_1, G_d_2, G_d_3, V_u_1, V_u_2, V_u_3 )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE VECTOR
#endif

    REAL(DP), INTENT(in) :: W    (nDOFZ)
    REAL(DP), INTENT(in) :: N    (nDOFZ)
    REAL(DP), INTENT(in) :: G_d_1(nDOFZ)
    REAL(DP), INTENT(in) :: G_d_2(nDOFZ)
    REAL(DP), INTENT(in) :: G_d_3(nDOFZ)
    REAL(DP), INTENT(in) :: V_u_1(nDOFX)
    REAL(DP), INTENT(in) :: V_u_2(nDOFX)
    REAL(DP), INTENT(in) :: V_u_3(nDOFX)

    INTEGER :: iNodeX, iNodeZ

    ElementEnergy = Zero

#if defined  ( THORNADO_OMP_OL )
!    !$OMP PARALLEL DO SIMD &
!    !$OMP PRIVATE( iNodeX ) &
!    !$OMP REDUCTION( +: ElementEnergy )
#elif defined( THORNADO_OACC   )
    !$ACC LOOP VECTOR &
    !$ACC PRIVATE( iNodeX ) &
    !$ACC REDUCTION( +: ElementEnergy )
#endif
    DO iNodeZ = 1, nDOFZ

      iNodeX = MOD( (iNodeZ-1) / nDOFE, nDOFX ) + 1

      ElementEnergy &
        = ElementEnergy &
            + W(iNodeZ) &
                * ( N(iNodeZ) &
                    + V_u_1(iNodeX) * G_d_1(iNodeZ) &
                    + V_u_2(iNodeX) * G_d_2(iNodeZ) &
                    + V_u_3(iNodeX) * G_d_3(iNodeZ) )

    END DO

    RETURN
  END FUNCTION ElementEnergy


  SUBROUTINE UpdateResidualEnergy &
      ( N_K1, N_K2, E_K1, E_K2, DeltaE, MinTheta_K1, MinTheta_K2, &
      ResidualE, Theta_K1, Theta_K2 )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)    :: N_K1, N_K2, E_K1, E_K2, DeltaE
    REAL(DP), INTENT(in)    :: MinTheta_K1, MinTheta_K2
    REAL(DP), INTENT(inout) :: ResidualE
    REAL(DP), INTENT(out)   :: Theta_K1, Theta_K2

    REAL(DP), PARAMETER :: MinTheta_K = - 0.5_DP
    REAL(DP), PARAMETER :: MaxTheta_K =   1.0_DP

    REAL(DP) :: Det
    REAL(DP) :: MinTheta_K1_Both, MinTheta_K2_Both
    REAL(DP) :: RedTheta_K


    Det = ( N_K1 * E_K2 - N_K2 * E_K1 )

    IF( ABS( Det ) .GT. SqrtTiny )THEN

      Theta_K1 =   N_K2 * ( ResidualE + DeltaE ) / Det
      Theta_K2 = - N_K1 * ( ResidualE + DeltaE ) / Det

    ELSE

      Theta_K1 = Zero
      Theta_K2 = Zero

    END IF

    MinTheta_K1_Both = MAX(MinTheta_K1, MinTheta_K)
    MinTheta_K2_Both = MAX(MinTheta_K2, MinTheta_K)

    RedTheta_K = 1.0_DP

    IF( Theta_K1 < MinTheta_K1_Both )THEN

      IF( MinTheta_K1_Both >= Zero .OR. Theta_K1 >= -TINY(One) )THEN
        RedTheta_K = Zero
      ELSE
        RedTheta_K = MinTheta_K1_Both / Theta_K1
      END IF

    END IF

    IF( Theta_K2 < MinTheta_K2_Both )THEN

      IF( MinTheta_K2_Both >= Zero .OR. Theta_K2 >= -TINY(One) )THEN
        RedTheta_K = Zero
      ELSE
        RedTheta_K = MIN( MinTheta_K2_Both / Theta_K2, RedTheta_K )
      END IF

    END IF

    IF( Theta_K1 > MaxTheta_K )THEN

      RedTheta_K &
        = MIN( MaxTheta_K/Theta_K1, RedTheta_K )

    END IF

    IF( Theta_K2 > MaxTheta_K )THEN

      RedTheta_K &
        = MIN( MaxTheta_K/Theta_K2, RedTheta_K )

    END IF

    Theta_K1 = RedTheta_K * Theta_K1
    Theta_K2 = RedTheta_K * Theta_K2

    ResidualE &
      = E_K1 * Theta_K1 + E_K2 * Theta_K2 &
          + ( ResidualE + DeltaE )

    RETURN
  END SUBROUTINE UpdateResidualEnergy


  SUBROUTINE LimitEnergy( Theta_K, U )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE VECTOR
#endif

    REAL(DP), INTENT(in)    :: Theta_K
    REAL(DP), INTENT(inout) :: U(nDOFZ)

    INTEGER :: iNodeZ

#if defined  ( THORNADO_OMP_OL )
!    !$OMP PARALLEL DO SIMD
#elif defined( THORNADO_OACC   )
    !$ACC LOOP VECTOR
#endif
    DO iNodeZ = 1, nDOFZ
      U(iNodeZ) = ( One + Theta_K ) * U(iNodeZ)
    END DO

    RETURN
  END SUBROUTINE LimitEnergy


  SUBROUTINE ApplyLimiter( Theta, U_K, U_Q )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE VECTOR
#endif

    REAL(DP), INTENT(in)    :: Theta, U_K
    REAL(DP), INTENT(inout) :: U_Q(nDOFZ)

    INTEGER :: iNodeZ

#if defined  ( THORNADO_OMP_OL )
!    !$OMP PARALLEL DO SIMD
#elif defined( THORNADO_OACC   )
    !$ACC LOOP VECTOR
#endif
    DO iNodeZ = 1, nDOFZ
      U_Q(iNodeZ) = Theta * U_Q(iNodeZ) + ( One - Theta ) * U_K
    END DO

    RETURN
  END SUBROUTINE ApplyLimiter


  SUBROUTINE ComputeLocalEnergy &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, ApplyEnergyLimiter, Energy )

    USE MeshModule, ONLY: &
      MeshE, MeshX

    INTEGER,  INTENT(in)  :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)  :: &
      GE (1:nDOFE, &
          iZ_B1(1):iZ_E1(1), &
          1:nGE)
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
      U_R(1:nDOFZ, &
          iZ_B1(1):iZ_E1(1), &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCR, &
          1:nSpecies)
    LOGICAL, INTENT(in)   :: &
      ApplyEnergyLimiter &
        (iZ_B0(2):iZ_E0(2), &
         iZ_B0(3):iZ_E0(3), &
         iZ_B0(4):iZ_E0(4), &
         nSpecies)
    REAL(DP), INTENT(out) :: &
      Energy &
        (iZ_B0(1):iZ_E0(1), &
         iZ_B0(2):iZ_E0(2), &
         iZ_B0(3):iZ_E0(3), &
         iZ_B0(4):iZ_E0(4), &
         1:nSpecies)

    INTEGER  :: iNodeE, iNodeX, iNodeZ
    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E
    REAL(DP) :: V_u_1, V_u_2, V_u_3, SUM_E, dX1_Loc, dX2_Loc
    LOGICAL  :: IsBatchX3

    IsBatchX3 = BatchX3_Active
    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, dZ4 => MeshX(3) % Width )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E, IsBatchX3 ) &
    !$OMP PRIVATE( iNodeZ, V_u_1, V_u_2, V_u_3, dX1_Loc, dX2_Loc ) &
    !$OMP PRIVATE( SUM_E )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG COLLAPSE(5) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E, IsBatchX3 ) &
    !$ACC PRIVATE( SUM_E, dX1_Loc, dX2_Loc ) &
    !$ACC PRESENT( ApplyEnergyLimiter, dZ1, dZ2, dZ3, dZ4, BatchX3_dX1, BatchX3_dX2, &
    !$ACC          Weights_Q, GE, GX, U_F, U_R, Energy )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(5) &
    !$OMP PRIVATE( iNodeZ, V_u_1, V_u_2, V_u_3, SUM_E, dX1_Loc, dX2_Loc )
#endif
    DO iS  = 1    , nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      IF( ApplyEnergyLimiter(iZ2,iZ3,iZ4,iS) )THEN

      IF( IsBatchX3 )THEN
        dX1_Loc = BatchX3_dX1(iZ4)
        dX2_Loc = BatchX3_dX2(iZ4)
      ELSE
        dX1_Loc = dZ2(iZ2)
        dX2_Loc = dZ3(iZ3)
      END IF

      SUM_E = Zero

#if defined(THORNADO_OMP_OL)
!      !$OMP PARALLEL DO SIMD COLLAPSE(2) &
!      !$OMP PRIVATE( iNodeZ, V_u_1, V_u_2, V_u_3 ) &
!      !$OMP REDUCTION( +: SUM_E )
#elif defined(THORNADO_OACC)
      !$ACC LOOP VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iNodeZ, V_u_1, V_u_2, V_u_3 ) &
      !$ACC REDUCTION( +: SUM_E )
#endif
      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        iNodeZ = (iNodeX-1) * nDOFE + iNodeE

        V_u_1 &
          = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S1) &
              / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) &
                    * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11) )

        V_u_2 &
          = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S2) &
              / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) &
                    * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22) )

        V_u_3 &
          = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S3) &
              / ( U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) &
                    * GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33) )

        SUM_E &
          = SUM_E &
              + dZ1(iZ1) * dX1_Loc * dX2_Loc * dZ4(iZ4) &
                * W_Factor &
                * Weights_Q(iNodeZ) &
                * GE(iNodeE,iZ1,iGE_Ep3) &
                * GX(iNodeX,iZ2,iZ3,iZ4,iGF_SqrtGm) &
                * (   U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS) &
                    + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G1,iS) * V_u_1 &
                    + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G2,iS) * V_u_2 &
                    + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G3,iS) * V_u_3 )

      END DO
      END DO

      Energy(iZ1,iZ2,iZ3,iZ4,iS) = SUM_E

      END IF

    END DO
    END DO
    END DO
    END DO
    END DO

    END ASSOCIATE

  END SUBROUTINE ComputeLocalEnergy


  SUBROUTINE ComputeGlobalEnergyMomentum &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, EnergyMomentum )

    USE MeshModule, ONLY: &
      MeshE, MeshX

    INTEGER,  INTENT(in) :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in) :: &
      GE (1:nDOFE, &
          iZ_B1(1):iZ_E1(1), &
          1:nGE)
    REAL(DP), INTENT(in) :: &
      GX (1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nGF)
    REAL(DP), INTENT(in) :: &
      U_F(1:nDOFX, &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCF)
    REAL(DP), INTENT(in) :: &
      U_R(1:nDOFZ, &
          iZ_B1(1):iZ_E1(1), &
          iZ_B1(2):iZ_E1(2), &
          iZ_B1(3):iZ_E1(3), &
          iZ_B1(4):iZ_E1(4), &
          1:nCR, &
          1:nSpecies)
    REAL(DP), INTENT(out) :: &
      EnergyMomentum(nCR)

    INTEGER  :: iNodeE, iNodeX, iNodeZ
    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iS
    INTEGER  :: iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E
    REAL(DP) :: V_d_1, V_d_2, V_d_3
    REAL(DP) :: V_u_1, V_u_2, V_u_3
    REAL(DP) :: W3_K, SUM_N, SUM_G1, SUM_G2, SUM_G3

    iZ1_B = iZ_B0(1); iZ1_E = iZ_E0(1)
    iZ2_B = iZ_B0(2); iZ2_E = iZ_E0(2)
    iZ3_B = iZ_B0(3); iZ3_E = iZ_E0(3)
    iZ4_B = iZ_B0(4); iZ4_E = iZ_E0(4)

    SUM_N  = Zero
    SUM_G1 = Zero
    SUM_G2 = Zero
    SUM_G3 = Zero

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, dZ4 => MeshX(3) % Width )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7) &
    !$OMP FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$OMP MAP( tofrom: SUM_N, SUM_G1, SUM_G2, SUM_G3 ) &
    !$OMP PRIVATE( iNodeZ, V_d_1, V_d_2, V_d_3, V_u_1, V_u_2, V_u_3, W3_K ) &
    !$OMP REDUCTION( +: SUM_N, SUM_G1, SUM_G2, SUM_G3 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) ASYNC &
    !$ACC FIRSTPRIVATE( iZ1_B, iZ1_E, iZ2_B, iZ2_E, iZ3_B, iZ3_E, iZ4_B, iZ4_E ) &
    !$ACC COPY( SUM_N, SUM_G1, SUM_G2, SUM_G3 ) &
    !$ACC PRIVATE( iNodeZ, V_d_1, V_d_2, V_d_3, V_u_1, V_u_2, V_u_3, W3_K ) &
    !$ACC REDUCTION( +: SUM_N, SUM_G1, SUM_G2, SUM_G3 ) &
    !$ACC PRESENT( Weights_Q, GE, GX, U_F, U_R, dZ1, dZ2, dZ3, dZ4 )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(7) &
    !$OMP PRIVATE( iNodeZ, V_d_1, V_d_2, V_d_3, V_u_1, V_u_2, V_u_3, W3_K ) &
    !$OMP REDUCTION( +: SUM_N, SUM_G1, SUM_G2, SUM_G3 )
#endif
    DO iS  = 1    , nSpecies
    DO iZ4 = iZ4_B, iZ4_E
    DO iZ3 = iZ3_B, iZ3_E
    DO iZ2 = iZ2_B, iZ2_E
    DO iZ1 = iZ1_B, iZ1_E

      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        iNodeZ = (iNodeX-1) * nDOFE + iNodeE

        V_d_1 = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S1) / U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D)
        V_d_2 = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S2) / U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D)
        V_d_3 = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S3) / U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D)

        V_u_1 = V_d_1 / GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11)
        V_u_2 = V_d_2 / GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22)
        V_u_3 = V_d_3 / GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33)

        W3_K = dZ1(iZ1) * dZ2(iZ2) * dZ3(iZ3) * dZ4(iZ4) &
               * W_Factor &
               * Weights_Q(iNodeZ) &
               * GE(iNodeE,iZ1,iGE_Ep3) &
               * GX(iNodeX,iZ2,iZ3,iZ4,iGF_SqrtGm)

        SUM_N &
          = SUM_N  + W3_K * (   U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS) &
                              + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G1,iS) * V_u_1 &
                              + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G2,iS) * V_u_2 &
                              + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G3,iS) * V_u_3 )

        SUM_G1 &
          = SUM_G1 + W3_K * (   U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G1,iS) &
                              + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS) * V_d_1 )

        SUM_G2 &
          = SUM_G2 + W3_K * (   U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G2,iS) &
                              + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS) * V_d_2 )

        SUM_G3 &
          = SUM_G3 + W3_K * (   U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_G3,iS) &
                              + U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR_N ,iS) * V_d_3 )

      END DO
      END DO

    END DO
    END DO
    END DO
    END DO
    END DO

#if defined(THORNADO_OMP_OL)
#elif defined(THORNADO_OACC)
    !$ACC WAIT
#endif
    EnergyMomentum(iCR_N ) = SUM_N
    EnergyMomentum(iCR_G1) = SUM_G1
    EnergyMomentum(iCR_G2) = SUM_G2
    EnergyMomentum(iCR_G3) = SUM_G3

    END ASSOCIATE ! dZ1, etc.

  END SUBROUTINE ComputeGlobalEnergyMomentum


END MODULE TwoMoment_PositivityLimiterModule

