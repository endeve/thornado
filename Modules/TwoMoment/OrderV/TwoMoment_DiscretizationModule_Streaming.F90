MODULE TwoMoment_DiscretizationModule_Streaming

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two, Three, &
    SqrtTiny, Pi
  USE ProgramHeaderModule, ONLY: &
    nDOFX, &
    nDOFE, &
    nDOFZ
  USE TwoMoment_TimersModule, ONLY: &
    TimersStart, &
    TimersStop, &
    Timer_Streaming, &
    Timer_Streaming_LinearAlgebra, &
    Timer_Streaming_Divergence, &
    Timer_Streaming_ObserverCorrections, &
    Timer_Streaming_Derivatives, &
    Timer_Streaming_Eigenvalues, &
    Timer_Streaming_PrimitiveTwoMoment, &
    Timer_Streaming_NumericalFlux, &
    Timer_Streaming_Sources
  USE LinearAlgebraModule, ONLY: &
    MatrixMatrixMultiply, &
    EigenvaluesSymmetric3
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
  USE ReferenceElementModule, ONLY: &
    nDOF_E, &
    nDOF_X1, nDOF_X2, nDOF_X3, &
    Weights_q, &
    Weights_E, &
    Weights_X1, &
    Weights_X2, &
    Weights_X3
  USE ReferenceElementModule_Lagrange, ONLY: &
    L_E_Dn,  L_E_Up, &
    dLdE_q, &
    L_X1_Dn, L_X1_Up, &
    dLdX1_q, &
    L_X2_Dn, L_X2_Up, &
    dLdX2_q, &
    L_X3_Dn, L_X3_Up, &
    dLdX3_q
  USE MeshModule, ONLY: &
    MeshE, &
    MeshX
  USE GeometryFieldsModuleE, ONLY: &
    nGE, &
    iGE_Ep1, &
    iGE_Ep2, &
    iGE_Ep3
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
    nCF, iCF_D, iCF_S1, iCF_S2, iCF_S3, iCF_E, iCF_Ne, iCF_Nm
  USE Euler_BoundaryConditionsModule, ONLY: &
    ApplyBoundaryConditions_Euler
  USE RadiationFieldsModule, ONLY: &
    nSpecies, LeptonNumber, &
    nCR, iCR_N, iCR_G1, iCR_G2, iCR_G3, &
    nPR, iPR_D, iPR_I1, iPR_I2, iPR_I3
  USE TwoMoment_ClosureModule, ONLY: &
    EddingtonFactor
  USE TwoMoment_BoundaryConditionsModule, ONLY: &
    ApplyBoundaryConditions_TwoMoment
  USE TwoMoment_UtilitiesModule, ONLY: &
    ComputePrimitive_TwoMoment, &
    ComputeConserved_TwoMoment, &
    Flux_E, &
    Flux_X1, &
    Flux_X2, &
    Flux_X3, &
    ComputeEddingtonTensorComponents_uu, &
    ComputeEddingtonTensorComponents_ud, &
    NumericalFlux_LLF, &
    ComputeWeakDerivatives_X1, &
    ComputeWeakDerivatives_X2, &
    ComputeWeakDerivatives_X3, &
    FaceVelocity_X1, &
    FaceVelocity_X2, &
    FaceVelocity_X3

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ComputeIncrement_TwoMoment_Explicit
  PUBLIC :: MarkStreamingBoundaryConditionsApplied
  PUBLIC :: SetStreamingCheckSurfaceTermFactors
  PUBLIC :: ClearStreamingCheckSurfaceTermFactors

  LOGICAL, SAVE :: StreamingBoundaryConditionsApplied = .FALSE.

  LOGICAL,  SAVE :: UseStreamingCheckSurfaceTermFactors = .FALSE.
  REAL(DP), SAVE :: StreamingCheckSurfaceTermFactor_X1_Dn = One
  REAL(DP), SAVE :: StreamingCheckSurfaceTermFactor_X1_Up = One

  ! --- Active Workspace Views (bound to 2-slot persistent TARGET storage to avoid Stage-1/Stage-2 thrash) ---

  INTEGER, PARAMETER :: nStreamCacheSlots = 2

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:,:,:,:,:) :: &
    uGF_K, uGF_F, uCF_K, uCF_L, uCF_R

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:) :: &
    Gm_dd_11_K, Gm_dd_22_K, Gm_dd_33_K, SqrtGm_K, &
    Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, SqrtGm_F, &
    uFD_K, uS1_K, uS2_K, uS3_K, &
    uFD_L, uS1_L, uS2_L, uS3_L, &
    uFD_R, uS1_R, uS2_R, uS3_R, &
    uN_K, uG1_K, uG2_K, uG3_K, &
    uN_L, uG1_L, uG2_L, uG3_L, &
    uN_R, uG1_R, uG2_R, uG3_R

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:,:,:,:,:,:,:) :: &
    uCR_K, uCR_L, uCR_R, uPR_Vol, uCR_Vol, &
    NumericalFlux, NumericalFlux2, Flux_q, dU_Z

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:) :: &
    uD_Vol, uI1_Vol, uI2_Vol, uI3_Vol, &
    uN_Vol, uG1_Vol, uG2_Vol, uG3_Vol, &
    uV1_Vol, uV2_Vol, uV3_Vol, Gm11_Vol, Gm22_Vol, Gm33_Vol, &
    uD_L, uI1_L, uI2_L, uI3_L, uD_R, uI1_R, uI2_R, uI3_R, &
    uV1_F, uV2_F, uV3_F, uV1_K, uV2_K, uV3_K

  INTEGER,  POINTER, CONTIGUOUS, DIMENSION(:) :: &
    PositionIndexZ_Vol, nIterations_Vol, &
    nIterations_L, nIterations_R, PositionIndexZ_F, PositionIndexZ_K

  INTEGER,  POINTER, CONTIGUOUS, DIMENSION(:,:) :: &
    IndexTableZ_F, IndexTableZ_K

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:,:,:,:,:) :: &
    Obs_uGF_K, Obs_uCF_K, &
    dV_u_dX1, dV_u_dX2, dV_u_dX3, &
    dV_d_dX1, dV_d_dX2, dV_d_dX3, &
    dGm_dd_dX1, dGm_dd_dX2, dGm_dd_dX3

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:) :: &
    Obs_Gm_dd_11_K, Obs_Gm_dd_22_K, Obs_Gm_dd_33_K, Obs_SqrtGm_K, &
    Obs_uFD_K, Obs_uS1_K, Obs_uS2_K, Obs_uS3_K, &
    Obs_uN_L, Obs_uG1_L, Obs_uG2_L, Obs_uG3_L, &
    Obs_uN_R, Obs_uG1_R, Obs_uG2_R, Obs_uG3_R, &
    Obs_uD_L, Obs_uI1_L, Obs_uI2_L, Obs_uI3_L, &
    Obs_uD_R, Obs_uI1_R, Obs_uI2_R, Obs_uI3_R

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:,:,:,:,:,:,:) :: &
    Obs_uCR_K, Obs_uCR_L, Obs_uCR_R, &
    Obs_NumericalFlux, Obs_NumericalFlux2, Obs_Flux_q, Obs_dU_Z

  REAL(DP), POINTER, CONTIGUOUS, DIMENSION(:,:,:,:) :: &
    Alpha

  INTEGER,  POINTER, CONTIGUOUS, DIMENSION(:) :: &
    Obs_nIterations_L, Obs_nIterations_R, &
    Obs_PositionIndexZ_F, Obs_PositionIndexZ_K

  INTEGER,  POINTER, CONTIGUOUS, DIMENSION(:,:) :: &
    Obs_IndexTableZ_F, Obs_IndexTableZ_K

  ! --- Persistent 2-Slot Backing Storage (Slot 1 & Slot 2; plain ALLOCATABLE TARGET for GPU compatibility) ---

  REAL(DP), TARGET, ALLOCATABLE :: uV1_K_S1(:), uV2_K_S1(:), uV3_K_S1(:)
  REAL(DP), TARGET, ALLOCATABLE :: uPR_Vol_S1(:,:,:,:,:,:,:), uCR_Vol_S1(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: uV1_Vol_S1(:), uV2_Vol_S1(:), uV3_Vol_S1(:), Gm11_Vol_S1(:), Gm22_Vol_S1(:), Gm33_Vol_S1(:)
  INTEGER,  TARGET, ALLOCATABLE :: PositionIndexZ_Vol_S1(:), nIterations_Vol_S1(:)

  REAL(DP), TARGET, ALLOCATABLE :: uV1_K_S2(:), uV2_K_S2(:), uV3_K_S2(:)
  REAL(DP), TARGET, ALLOCATABLE :: uPR_Vol_S2(:,:,:,:,:,:,:), uCR_Vol_S2(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: uV1_Vol_S2(:), uV2_Vol_S2(:), uV3_Vol_S2(:), Gm11_Vol_S2(:), Gm22_Vol_S2(:), Gm33_Vol_S2(:)
  INTEGER,  TARGET, ALLOCATABLE :: PositionIndexZ_Vol_S2(:), nIterations_Vol_S2(:)

  REAL(DP), TARGET, ALLOCATABLE :: uGF_K_S1(:,:,:,:,:), uGF_F_S1(:,:,:,:,:), uCF_K_S1(:,:,:,:,:), uCF_L_S1(:,:,:,:,:), uCF_R_S1(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: uCR_K_S1(:,:,:,:,:,:,:), uCR_L_S1(:,:,:,:,:,:,:), uCR_R_S1(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: uD_L_S1(:), uI1_L_S1(:), uI2_L_S1(:), uI3_L_S1(:), uD_R_S1(:), uI1_R_S1(:), uI2_R_S1(:), uI3_R_S1(:)
  REAL(DP), TARGET, ALLOCATABLE :: uV1_F_S1(:), uV2_F_S1(:), uV3_F_S1(:)
  REAL(DP), TARGET, ALLOCATABLE :: NumericalFlux_S1(:,:,:,:,:,:,:), NumericalFlux2_S1(:,:,:,:,:,:,:), Flux_q_S1(:,:,:,:,:,:,:), dU_Z_S1(:,:,:,:,:,:,:)
  INTEGER,  TARGET, ALLOCATABLE :: nIterations_L_S1(:), nIterations_R_S1(:), PositionIndexZ_F_S1(:), PositionIndexZ_K_S1(:), IndexTableZ_F_S1(:,:), IndexTableZ_K_S1(:,:)

  REAL(DP), TARGET, ALLOCATABLE :: uGF_K_S2(:,:,:,:,:), uGF_F_S2(:,:,:,:,:), uCF_K_S2(:,:,:,:,:), uCF_L_S2(:,:,:,:,:), uCF_R_S2(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: uCR_K_S2(:,:,:,:,:,:,:), uCR_L_S2(:,:,:,:,:,:,:), uCR_R_S2(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: uD_L_S2(:), uI1_L_S2(:), uI2_L_S2(:), uI3_L_S2(:), uD_R_S2(:), uI1_R_S2(:), uI2_R_S2(:), uI3_R_S2(:)
  REAL(DP), TARGET, ALLOCATABLE :: uV1_F_S2(:), uV2_F_S2(:), uV3_F_S2(:)
  REAL(DP), TARGET, ALLOCATABLE :: NumericalFlux_S2(:,:,:,:,:,:,:), NumericalFlux2_S2(:,:,:,:,:,:,:), Flux_q_S2(:,:,:,:,:,:,:), dU_Z_S2(:,:,:,:,:,:,:)
  INTEGER,  TARGET, ALLOCATABLE :: nIterations_L_S2(:), nIterations_R_S2(:), PositionIndexZ_F_S2(:), PositionIndexZ_K_S2(:), IndexTableZ_F_S2(:,:), IndexTableZ_K_S2(:,:)

  REAL(DP), TARGET, ALLOCATABLE :: Obs_uGF_K_S1(:,:,:,:,:), Obs_uCF_K_S1(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: Obs_uCR_K_S1(:,:,:,:,:,:,:), Obs_uCR_L_S1(:,:,:,:,:,:,:), Obs_uCR_R_S1(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: Obs_uD_L_S1(:), Obs_uI1_L_S1(:), Obs_uI2_L_S1(:), Obs_uI3_L_S1(:), Obs_uD_R_S1(:), Obs_uI1_R_S1(:), Obs_uI2_R_S1(:), Obs_uI3_R_S1(:)
  REAL(DP), TARGET, ALLOCATABLE :: Obs_NumericalFlux_S1(:,:,:,:,:,:,:), Obs_NumericalFlux2_S1(:,:,:,:,:,:,:), Obs_Flux_q_S1(:,:,:,:,:,:,:), Obs_dU_Z_S1(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: Alpha_S1(:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: dV_u_dX1_S1(:,:,:,:,:), dV_u_dX2_S1(:,:,:,:,:), dV_u_dX3_S1(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: dV_d_dX1_S1(:,:,:,:,:), dV_d_dX2_S1(:,:,:,:,:), dV_d_dX3_S1(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: dGm_dd_dX1_S1(:,:,:,:,:), dGm_dd_dX2_S1(:,:,:,:,:), dGm_dd_dX3_S1(:,:,:,:,:)
  INTEGER,  TARGET, ALLOCATABLE :: Obs_nIterations_L_S1(:), Obs_nIterations_R_S1(:), Obs_PositionIndexZ_F_S1(:), Obs_PositionIndexZ_K_S1(:), Obs_IndexTableZ_F_S1(:,:), Obs_IndexTableZ_K_S1(:,:)

  REAL(DP), TARGET, ALLOCATABLE :: Obs_uGF_K_S2(:,:,:,:,:), Obs_uCF_K_S2(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: Obs_uCR_K_S2(:,:,:,:,:,:,:), Obs_uCR_L_S2(:,:,:,:,:,:,:), Obs_uCR_R_S2(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: Obs_uD_L_S2(:), Obs_uI1_L_S2(:), Obs_uI2_L_S2(:), Obs_uI3_L_S2(:), Obs_uD_R_S2(:), Obs_uI1_R_S2(:), Obs_uI2_R_S2(:), Obs_uI3_R_S2(:)
  REAL(DP), TARGET, ALLOCATABLE :: Obs_NumericalFlux_S2(:,:,:,:,:,:,:), Obs_NumericalFlux2_S2(:,:,:,:,:,:,:), Obs_Flux_q_S2(:,:,:,:,:,:,:), Obs_dU_Z_S2(:,:,:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: Alpha_S2(:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: dV_u_dX1_S2(:,:,:,:,:), dV_u_dX2_S2(:,:,:,:,:), dV_u_dX3_S2(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: dV_d_dX1_S2(:,:,:,:,:), dV_d_dX2_S2(:,:,:,:,:), dV_d_dX3_S2(:,:,:,:,:)
  REAL(DP), TARGET, ALLOCATABLE :: dGm_dd_dX1_S2(:,:,:,:,:), dGm_dd_dX2_S2(:,:,:,:,:), dGm_dd_dX3_S2(:,:,:,:,:)
  INTEGER,  TARGET, ALLOCATABLE :: Obs_nIterations_L_S2(:), Obs_nIterations_R_S2(:), Obs_PositionIndexZ_F_S2(:), Obs_PositionIndexZ_K_S2(:), Obs_IndexTableZ_F_S2(:,:), Obs_IndexTableZ_K_S2(:,:)

  LOGICAL, SAVE :: ExpWorkspaceAllocated(nStreamCacheSlots)  = .FALSE.
  INTEGER, SAVE :: ExpCached_iZ_B0(4,nStreamCacheSlots)      = 0
  INTEGER, SAVE :: ExpCached_iZ_E0(4,nStreamCacheSlots)      = -1
  INTEGER, SAVE :: ExpNextEvict                              = 1

  LOGICAL, SAVE :: DivXWorkspaceAllocated(nStreamCacheSlots) = .FALSE.
  INTEGER, SAVE :: DivXCached_iZP_B0(4,nStreamCacheSlots)    = 0
  INTEGER, SAVE :: DivXCached_iZP_E0(4,nStreamCacheSlots)    = -1
  INTEGER, SAVE :: DivXCached_nDOFX_X(nStreamCacheSlots)     = -1
  INTEGER, SAVE :: DivXCached_nDOFZ_X(nStreamCacheSlots)     = -1
  INTEGER, SAVE :: DivXNextEvict                             = 1
  INTEGER, SAVE :: DivXActiveSlot                            = 1

  LOGICAL, SAVE :: ObsWorkspaceAllocated(nStreamCacheSlots)  = .FALSE.
  INTEGER, SAVE :: ObsCached_iZ_B0(4,nStreamCacheSlots)      = 0
  INTEGER, SAVE :: ObsCached_iZ_E0(4,nStreamCacheSlots)      = -1
  INTEGER, SAVE :: ObsNextEvict                              = 1
  INTEGER, SAVE :: ObsActiveSlot                             = 1

  INTEGER :: iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
  INTEGER :: nZ   (4), nK_X , nK_Z , nNodesX_K, nNodesZ_K
  INTEGER :: nZ_E (4), nE_X , nE_Z , nNodesZ_E
  INTEGER :: nZ_X1(4), nX1_X, nX1_Z, nNodesX_X1, nNodesZ_X1
  INTEGER :: nZ_X2(4), nX2_X, nX2_Z, nNodesX_X2, nNodesZ_X2
  INTEGER :: nZ_X3(4), nX3_X, nX3_Z, nNodesX_X3, nNodesZ_X3

  REAL(DP), PUBLIC :: OffGridFlux_TwoMoment(2*nCR)
  REAL(DP), PUBLIC :: OffGridLeptonFlux_TwoMoment(3)

CONTAINS










  SUBROUTINE MarkStreamingBoundaryConditionsApplied

    StreamingBoundaryConditionsApplied = .TRUE.

  END SUBROUTINE MarkStreamingBoundaryConditionsApplied


  SUBROUTINE SetStreamingCheckSurfaceTermFactors &
    ( SurfaceTermFactor_X1_Dn, SurfaceTermFactor_X1_Up )

    REAL(DP), INTENT(in) :: SurfaceTermFactor_X1_Dn
    REAL(DP), INTENT(in) :: SurfaceTermFactor_X1_Up

    StreamingCheckSurfaceTermFactor_X1_Dn = SurfaceTermFactor_X1_Dn
    StreamingCheckSurfaceTermFactor_X1_Up = SurfaceTermFactor_X1_Up
    UseStreamingCheckSurfaceTermFactors = .TRUE.

  END SUBROUTINE SetStreamingCheckSurfaceTermFactors


  SUBROUTINE ClearStreamingCheckSurfaceTermFactors

    UseStreamingCheckSurfaceTermFactors = .FALSE.
    StreamingCheckSurfaceTermFactor_X1_Dn = One
    StreamingCheckSurfaceTermFactor_X1_Up = One

  END SUBROUTINE ClearStreamingCheckSurfaceTermFactors


  SUBROUTINE ComputeIncrement_TwoMoment_Explicit &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R, &
      LLFPenaltyFactor_Option, SurfaceTermFactor_Option, &
      VolumeTermFactor_Option, IncludeObserverCorrections_Option )

    ! --- {Z1,Z2,Z3,Z4} = {E,X1,X2,X3} ---

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE  (1:nDOFE, &
           iZ_B1(1):iZ_E1(1), &
           1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX  (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nGF)
    REAL(DP), INTENT(inout) :: &
      U_F (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCF)
    REAL(DP), INTENT(inout) :: &
      U_R (1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(out) :: &
      dU_R(1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(in), OPTIONAL :: LLFPenaltyFactor_Option
    REAL(DP), INTENT(in), OPTIONAL :: SurfaceTermFactor_Option
    REAL(DP), INTENT(in), OPTIONAL :: VolumeTermFactor_Option
    LOGICAL,  INTENT(in), OPTIONAL :: IncludeObserverCorrections_Option

    INTEGER :: iNodeE, iNodeX, iNodeZ, iZ1, iZ2, iZ3, iZ4, iCR, iS, iX_V
    REAL(DP) :: LLFPenaltyFactor, SurfaceTermFactor, VolumeTermFactor
    REAL(DP) :: SurfaceTermFactor_X1_Dn, SurfaceTermFactor_X1_Up
    LOGICAL  :: IncludeObserverCorrections

    CALL TimersStart( Timer_Streaming )

    ASSOCIATE ( xZ1 => MeshE    % Center, dZ1 => MeshE    % Width, &
                dZ2 => MeshX(1) % Width,  dZ3 => MeshX(2) % Width, &
                dZ4 => MeshX(3) % Width )

    iX_B0 = iZ_B0(2:4)
    iX_E0 = iZ_E0(2:4)
    iX_B1 = iZ_B1(2:4)
    iX_E1 = iZ_E1(2:4)

    LLFPenaltyFactor = One
    IF( PRESENT( LLFPenaltyFactor_Option ) ) &
      LLFPenaltyFactor = LLFPenaltyFactor_Option

    SurfaceTermFactor = One
    IF( PRESENT( SurfaceTermFactor_Option ) ) &
      SurfaceTermFactor = SurfaceTermFactor_Option

    SurfaceTermFactor_X1_Dn = SurfaceTermFactor
    SurfaceTermFactor_X1_Up = SurfaceTermFactor
    IF( UseStreamingCheckSurfaceTermFactors )THEN
      SurfaceTermFactor_X1_Dn = StreamingCheckSurfaceTermFactor_X1_Dn
      SurfaceTermFactor_X1_Up = StreamingCheckSurfaceTermFactor_X1_Up
    END IF

    VolumeTermFactor = One
    IF( PRESENT( VolumeTermFactor_Option ) ) &
      VolumeTermFactor = VolumeTermFactor_Option

    IncludeObserverCorrections = .TRUE.
    IF( PRESENT( IncludeObserverCorrections_Option ) ) &
      IncludeObserverCorrections = IncludeObserverCorrections_Option

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: xZ1, dZ1, dZ2, dZ3, dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$OMP          iX_B0, iX_E0, iX_B1, iX_E1, GE, GX, U_F, U_R ) &
    !$OMP MAP( alloc: dU_R )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( xZ1, dZ1, dZ2, dZ3, dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$ACC         iX_B0, iX_E0, iX_B1, iX_E1, GE, GX, U_F, U_R ) &
    !$ACC CREATE( dU_R )
#endif

    IF( .NOT. StreamingBoundaryConditionsApplied )THEN

      CALL ApplyBoundaryConditions_Euler &
             ( iX_B0, iX_E0, iX_B1, iX_E1, U_F )

      CALL ApplyBoundaryConditions_TwoMoment &
             ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, U_R )

    END IF

    StreamingBoundaryConditionsApplied = .FALSE.

    CALL InitializeIncrement_TwoMoment_Explicit &
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1 )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( dU_R, iZ_B1, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iS  = 1, nSpecies
    DO iCR = 1, nCR
    DO iZ4 = iZ_B1(4), iZ_E1(4)
    DO iZ3 = iZ_B1(3), iZ_E1(3)
    DO iZ2 = iZ_B1(2), iZ_E1(2)
    DO iZ1 = iZ_B1(1), iZ_E1(1)

      DO iNodeZ = 1, nDOFZ

        dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) = Zero

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    OffGridFlux_TwoMoment = Zero
    OffGridLeptonFlux_TwoMoment = Zero

    ! --- Precompute Interior Volume Primitive Moments Once (reused across X1/X2/X3 and ObserverCorrections) ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP PRIVATE( iX_V )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRIVATE( iX_V ) &
    !$ACC PRESENT( iZ_B0, iZ_E0, nZ, GX, U_F, &
    !$ACC          Gm11_Vol, Gm22_Vol, Gm33_Vol, uV1_Vol, uV2_Vol, uV3_Vol )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) &
    !$OMP PRIVATE( iX_V )
#endif
    DO iZ4    = iZ_B0(4), iZ_E0(4)
    DO iZ3    = iZ_B0(3), iZ_E0(3)
    DO iZ2    = iZ_B0(2), iZ_E0(2)
    DO iNodeX = 1, nDOFX

      iX_V = iNodeX &
             + ( iZ2 - iZ_B0(2) ) * nDOFX &
             + ( iZ3 - iZ_B0(3) ) * nDOFX * nZ(2) &
             + ( iZ4 - iZ_B0(4) ) * nDOFX * nZ(2) * nZ(3)

      Gm11_Vol(iX_V) = GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11)
      Gm22_Vol(iX_V) = GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22)
      Gm33_Vol(iX_V) = GX(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33)

      uV1_Vol(iX_V) = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S1) / ( Gm11_Vol(iX_V) * U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) )
      uV2_Vol(iX_V) = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S2) / ( Gm22_Vol(iX_V) * U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) )
      uV3_Vol(iX_V) = U_F(iNodeX,iZ2,iZ3,iZ4,iCF_S3) / ( Gm33_Vol(iX_V) * U_F(iNodeX,iZ2,iZ3,iZ4,iCF_D) )

    END DO
    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( iZ_B0, iZ_E0, U_R, uCR_Vol )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iCR = 1, nCR
    DO iS  = 1, nSpecies
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)
    DO iNodeZ = 1, nDOFZ

      uCR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iCR) = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS)

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_PrimitiveTwoMoment )

    CALL ComputePrimitive_TwoMoment &
           ( uN_Vol, uG1_Vol, uG2_Vol, uG3_Vol, &
             uD_Vol, uI1_Vol, uI2_Vol, uI3_Vol, &
             uV1_Vol, uV2_Vol, uV3_Vol, &
             Gm11_Vol, Gm22_Vol, Gm33_Vol, &
             PositionIndexZ_Vol, nIterations_Vol )

    CALL TimersStop( Timer_Streaming_PrimitiveTwoMoment )

    CALL TimersStart( Timer_Streaming_Divergence )

    CALL ComputeIncrement_Divergence_X1 &
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R, &
             LLFPenaltyFactor, SurfaceTermFactor_X1_Dn, &
             SurfaceTermFactor_X1_Up, VolumeTermFactor )

    CALL ComputeIncrement_Divergence_X2 &
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R, &
             LLFPenaltyFactor, SurfaceTermFactor, VolumeTermFactor )

    CALL ComputeIncrement_Divergence_X3 &
           ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R, &
             LLFPenaltyFactor, SurfaceTermFactor, VolumeTermFactor )

    CALL TimersStop( Timer_Streaming_Divergence )

    CALL TimersStart( Timer_Streaming_ObserverCorrections )

    IF( IncludeObserverCorrections ) &
      CALL ComputeIncrement_ObserverCorrections &
             ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R )

    CALL TimersStop( Timer_Streaming_ObserverCorrections )

    ! --- Multiply Inverse Mass Matrix ---

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(8) &
    !$OMP PRIVATE( iNodeZ )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(8) &
    !$ACC PRIVATE( iNodeZ ) &
    !$ACC PRESENT( iZ_B0, iZ_E0, dZ1, dZ2, dZ3, dZ4, GX, GE, dU_R, Weights_q )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(8) &
    !$OMP PRIVATE( iNodeZ )
#endif
    DO iS  = 1, nSpecies
    DO iCR = 1, nCR
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        iNodeZ = (iNodeX-1) * nDOFE + iNodeE

        dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
          = dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
              / ( Weights_q(iNodeZ) * GE(iNodeE,iZ1,iGE_Ep2) &
                    * GX(iNodeX,iZ2,iZ3,iZ4,iGF_SqrtGm) &
                    * dZ1(iZ1) * dZ2(iZ2) * dZ3(iZ3) * dZ4(iZ4) )

      END DO
      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    CALL FinalizeIncrement_TwoMoment_Explicit

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( from: dU_R, U_R, U_F ) &
    !$OMP MAP( release: xZ1, dZ1, dZ2, dZ3, dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$OMP               iX_B0, iX_E0, iX_B1, iX_E1, GE, GX )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC COPYOUT( dU_R, U_R, U_F ) &
    !$ACC DELETE( xZ1, dZ1, dZ2, dZ3, dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1, &
    !$ACC         iX_B0, iX_E0, iX_B1, iX_E1, GE, GX )
    !$ACC WAIT
#endif

    END ASSOCIATE

    CALL TimersStop( Timer_Streaming )

  END SUBROUTINE ComputeIncrement_TwoMoment_Explicit


  SUBROUTINE ComputeIncrement_Divergence_X1 &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R, &
      LLFPenaltyFactor, SurfaceTermFactor_Dn, SurfaceTermFactor_Up, &
      VolumeTermFactor )

    ! --- {Z1,Z2,Z3,Z4} = {E,X1,X2,X3} ---

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE  (1:nDOFE, &
           iZ_B1(1):iZ_E1(1), &
           1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX  (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nGF)
    REAL(DP), INTENT(in)    :: &
      U_F (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCF)
    REAL(DP), INTENT(in)    :: &
      U_R (1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(inout) :: &
      dU_R(1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(in) :: &
      LLFPenaltyFactor, SurfaceTermFactor_Dn, SurfaceTermFactor_Up, &
      VolumeTermFactor

    INTEGER  :: iNodeZ, iNodeE, iNodeX, iNodeZ_X1, iNodeX_X1
    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iCR, iS, iGF, iCF
    INTEGER  :: iX_F, iZ_F, iX_K, iZ_K
    INTEGER  :: iZP_B0(4), iZP_E0(4)

    REAL(DP) :: Flux_L(nCR), uCR_X1_L(nCR)
    REAL(DP) :: Flux_R(nCR), uCR_X1_R(nCR)
    REAL(DP) :: Flux_K(nCR)
    REAL(DP) :: uV1_L, uV2_L, uV3_L
    REAL(DP) :: uV1_R, uV2_R, uV3_R

    IF( iZ_E0(2) .EQ. iZ_B0(2) ) RETURN

    ! --- Permuted Phase Space Limits ---

    iZP_B0(1) = iZ_B0(1)
    iZP_E0(1) = iZ_E0(1)
    iZP_B0(2) = iZ_B0(3)
    iZP_E0(2) = iZ_E0(3)
    iZP_B0(3) = iZ_B0(4)
    iZP_E0(3) = iZ_E0(4)
    iZP_B0(4) = iZ_B0(2)
    iZP_E0(4) = iZ_E0(2)

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, &
        dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, &
        dZ4 => MeshX(3) % Width )

    ! dZ1, dZ2, dZ3, dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1 are already mapped in
    ! ComputeIncrement_TwoMoment_Explicit; map only local iZP_B0, iZP_E0 here.
#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( iZP_B0, iZP_E0 )
#endif

    CALL InitializeIncrement_Divergence_X &
           ( iZP_B0, iZP_E0, nDOFX_X1, nDOF_X1 )


    ! --- Permute Geometry Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( uGF_K, GX, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iGF = 1, nGF
    DO iZ2 = iZ_B0(2)-1, iZ_E0(2)+1
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)

      DO iNodeX = 1, nDOFX

        uGF_K(iNodeX,iZ3,iZ4,iZ2,iGF) = GX(iNodeX,iZ2,iZ3,iZ4,iGF)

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

    DO iGF = iGF_h_1, iGF_h_3

      ! --- Face States (Average of Left and Right States) ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, One,  LX_X1_Up, nDOFX_X1, &
                 uGF_K_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)-1,iGF), nDOFX, Zero, &
                 uGF_F_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iGF), nDOFX_X1 )

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, Half, LX_X1_Dn, nDOFX_X1, &
                 uGF_K_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iGF), nDOFX, Half, &
                 uGF_F_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iGF), nDOFX_X1 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, One,  LX_X1_Up, nDOFX_X1, &
                 uGF_K_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)-1,iGF), nDOFX, Zero, &
                 uGF_F_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iGF), nDOFX_X1 )

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, Half, LX_X1_Dn, nDOFX_X1, &
                 uGF_K_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iGF), nDOFX, Half, &
                 uGF_F_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iGF), nDOFX_X1 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Recompute Geometry from Scale Factors ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRESENT( uGF_F, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iZ2  = iZ_B0(2), iZ_E0(2)+1
    DO iZ4  = iZ_B0(4), iZ_E0(4)
    DO iZ3  = iZ_B0(3), iZ_E0(3)

      DO iNodeX = 1, nDOFX_X1

        uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_Gm_dd_11) &
          = MAX( uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_h_1)**2, SqrtTiny )
        uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_Gm_dd_22) &
          = MAX( uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_h_2)**2, SqrtTiny )
        uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_Gm_dd_33) &
          = MAX( uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_h_3)**2, SqrtTiny )
        uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_SqrtGm) &
          = SQRT(   uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_Gm_dd_11) &
                  * uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_Gm_dd_22) &
                  * uGF_F(iNodeX,iZ3,iZ4,iZ2,iGF_Gm_dd_33) )

      END DO

    END DO
    END DO
    END DO

    ! --- Permute Fluid Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( uCF_K, U_F, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iCF = 1, nCF
    DO iZ2 = iZ_B0(2)-1, iZ_E0(2)+1
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)

      DO iNodeX = 1, nDOFX

        uCF_K(iNodeX,iZ3,iZ4,iZ2,iCF) = U_F(iNodeX,iZ2,iZ3,iZ4,iCF)

      END DO

    END DO
    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Fluid Fields ---

    DO iCF = iCF_D, iCF_S3

      ! --- Interpolate Left State ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, One, LX_X1_Up, nDOFX_X1, &
                 uCF_K_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)-1,iCF), nDOFX, Zero, &
                 uCF_L_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iCF), nDOFX_X1 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, One, LX_X1_Dn, nDOFX_X1, &
                 uCF_K_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iCF), nDOFX, Zero, &
                 uCF_R_S1(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iCF), nDOFX_X1 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, One, LX_X1_Up, nDOFX_X1, &
                 uCF_K_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)-1,iCF), nDOFX, Zero, &
                 uCF_L_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iCF), nDOFX_X1 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X1, nX1_X, nDOFX, One, LX_X1_Dn, nDOFX_X1, &
                 uCF_K_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iCF), nDOFX, Zero, &
                 uCF_R_S2(1,iZ_B0(3),iZ_B0(4),iZ_B0(2)  ,iCF), nDOFX_X1 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Compute Face Velocity Components ---

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R )
#elif defined( THORNADO_OACC )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R ) &
    !$ACC PRESENT( Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
    !$ACC          uFD_L, uS1_L, uS2_L, uS3_L, &
    !$ACC          uFD_R, uS1_R, uS2_R, uS3_R, &
    !$ACC          uV1_F, uV2_F, uV3_F)
#elif defined( THORNADO_OMP )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R )
#endif
    DO iX_F = 1, nNodesX_X1

      ! --- Left State ---

      uV1_L = uS1_L(iX_F) / ( Gm_dd_11_F(iX_F) * uFD_L(iX_F) )
      uV2_L = uS2_L(iX_F) / ( Gm_dd_22_F(iX_F) * uFD_L(iX_F) )
      uV3_L = uS3_L(iX_F) / ( Gm_dd_33_F(iX_F) * uFD_L(iX_F) )

      ! --- Right State ---

      uV1_R = uS1_R(iX_F) / ( Gm_dd_11_F(iX_F) * uFD_R(iX_F) )
      uV2_R = uS2_R(iX_F) / ( Gm_dd_22_F(iX_F) * uFD_R(iX_F) )
      uV3_R = uS3_R(iX_F) / ( Gm_dd_33_F(iX_F) * uFD_R(iX_F) )

      CALL FaceVelocity_X1 &
             ( uV1_L, uV2_L, uV3_L, &
               uV1_R, uV2_R, uV3_R, &
               uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F) )

    END DO

    ! --- Permute Radiation Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( uCR_K, U_R, iZ_B0, iZ_E0, iZ_B1, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iCR = 1, nCR
    DO iZ2 = iZ_B0(2)-1, iZ_E0(2)+1
    DO iS  = 1, nSpecies
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeZ = 1, nDOFZ

        uCR_K(iNodeZ,iZ1,iZ3,iZ4,iS,iZ2,iCR) &
          = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Radiation Fields ---

    DO iCR = 1, nCR

      ! --- Interpolate Left State ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X1, nX1_Z, nDOFZ, One, L_X1_Up, nDOF_X1, &
                 uCR_K_S1(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)-1,iCR), nDOFZ, Zero, &
                 uCR_L_S1(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ,iCR), nDOF_X1 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X1, nX1_Z, nDOFZ, One, L_X1_Dn, nDOF_X1, &
                 uCR_K_S1(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ,iCR), nDOFZ, Zero, &
                 uCR_R_S1(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ,iCR), nDOF_X1 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X1, nX1_Z, nDOFZ, One, L_X1_Up, nDOF_X1, &
                 uCR_K_S2(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)-1,iCR), nDOFZ, Zero, &
                 uCR_L_S2(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ,iCR), nDOF_X1 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X1, nX1_Z, nDOFZ, One, L_X1_Dn, nDOF_X1, &
                 uCR_K_S2(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ,iCR), nDOFZ, Zero, &
                 uCR_R_S2(1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ,iCR), nDOF_X1 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Numerical Flux ---

    CALL TimersStart( Timer_Streaming_PrimitiveTwoMoment )

    ! --- Left State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( uN_L, uG1_L, uG2_L, uG3_L, &
             uD_L, uI1_L, uI2_L, uI3_L, &
             uV1_F, uV2_F, uV3_F, &
             Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
             PositionIndexZ_F, nIterations_L )

    ! --- Right State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( uN_R, uG1_R, uG2_R, uG3_R, &
             uD_R, uI1_R, uI2_R, uI3_R, &
             uV1_F, uV2_F, uV3_F, &
             Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
             PositionIndexZ_F, nIterations_R )

    CALL TimersStop( Timer_Streaming_PrimitiveTwoMoment )

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_F, iNodeZ_X1, iNodeX_X1, iNodeE, iZ1, iZ2, iZ3, iZ4, iS, &
    !$OMP          Flux_L, uCR_X1_L, Flux_R, uCR_X1_R )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_F, iNodeZ_X1, iNodeX_X1, iNodeE, iZ1, iZ2, iZ3, iZ4, iS, &
    !$ACC          Flux_L, uCR_X1_L, Flux_R, uCR_X1_R ) &
    !$ACC PRESENT( uD_L, uI1_L, uI2_L, uI3_L, uD_R, uI1_R, uI2_R, uI3_R, &
    !$ACC          uV1_F, uV2_F, uV3_F, Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
    !$ACC          NumericalFlux, NumericalFlux2, GE, SqrtGm_F, Weights_X1, dZ1, dZ3, dZ4, &
    !$ACC          nZ_X1, iZ_B0, PositionIndexZ_F, IndexTableZ_F )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_F, iNodeZ_X1, iNodeX_X1, iNodeE, iZ1, iZ2, iZ3, iZ4, iS, &
    !$OMP          Flux_L, uCR_X1_L, Flux_R, uCR_X1_R )
#endif
    DO iZ_F = 1, nNodesZ_X1

      iX_F = PositionIndexZ_F(iZ_F)

      iNodeE    = IndexTableZ_F(1,iZ_F)
      iNodeX_X1 = IndexTableZ_F(2,iZ_F)
      iZ1       = IndexTableZ_F(3,iZ_F)
      iZ3       = IndexTableZ_F(4,iZ_F)
      iZ4       = IndexTableZ_F(5,iZ_F)
      iS        = IndexTableZ_F(6,iZ_F)
      iZ2       = IndexTableZ_F(7,iZ_F)

      iNodeZ_X1 = iNodeE + ( iNodeX_X1 - 1 ) * nDOFE

      ! --- Left State Flux ---

      Flux_L &
        = Flux_X1 &
            ( uD_L (iZ_F), uI1_L(iZ_F), &
              uI2_L(iZ_F), uI3_L(iZ_F), &
              uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F), &
              Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      CALL ComputeConserved_TwoMoment &
             ( uD_L (iZ_F), uI1_L(iZ_F), &
               uI2_L(iZ_F), uI3_L(iZ_F), &
               uCR_X1_L(iCR_N ), uCR_X1_L(iCR_G1), &
               uCR_X1_L(iCR_G2), uCR_X1_L(iCR_G3), &
               uV1_F(iX_F), Zero, Zero, &
               Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      ! --- Right State Flux ---

      Flux_R &
        = Flux_X1 &
            ( uD_R (iZ_F), uI1_R(iZ_F), &
              uI2_R(iZ_F), uI3_R(iZ_F), &
              uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F), &
              Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      CALL ComputeConserved_TwoMoment &
             ( uD_R (iZ_F), uI1_R(iZ_F), &
               uI2_R(iZ_F), uI3_R(iZ_F), &
               uCR_X1_R(iCR_N ), uCR_X1_R(iCR_G1), &
               uCR_X1_R(iCR_G2), uCR_X1_R(iCR_G3), &
               uV1_F(iX_F), Zero, Zero, &
               Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      ! --- Numerical Flux ---

      DO iCR = 1, nCR


          NumericalFlux(iNodeZ_X1,iCR,iZ1,iZ3,iZ4,iS,iZ2) &
            = NumericalFlux_LLF &
                ( uCR_X1_L(iCR), uCR_X1_R(iCR), &
                  Flux_L(iCR), Flux_R(iCR), LLFPenaltyFactor )


        NumericalFlux(iNodeZ_X1,iCR,iZ1,iZ3,iZ4,iS,iZ2) &
          = dZ1(iZ1) * dZ3(iZ3) * dZ4(iZ4) &
              * Weights_X1(iNodeZ_X1) * GE(iNodeE,iZ1,iGE_Ep2) &
              * SqrtGm_F(iX_F) &
              * NumericalFlux(iNodeZ_X1,iCR,iZ1,iZ3,iZ4,iS,iZ2)

      END DO

      ! --- Energy and Momentum Fluxes for Conservation Tally ---

      ! --- Energy ---

      NumericalFlux2(iNodeZ_X1,iCR_N,iZ1,iZ3,iZ4,iS,iZ2) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X1,iCR_N,iZ1,iZ3,iZ4,iS,iZ2) &
                + uV1_F(iX_F) &
                    * NumericalFlux(iNodeZ_X1,iCR_G1,iZ1,iZ3,iZ4,iS,iZ2) &
                + uV2_F(iX_F) &
                    * NumericalFlux(iNodeZ_X1,iCR_G2,iZ1,iZ3,iZ4,iS,iZ2) &
                + uV3_F(iX_F) &
                    * NumericalFlux(iNodeZ_X1,iCR_G3,iZ1,iZ3,iZ4,iS,iZ2) )

      ! --- Momentum 1 ---

      NumericalFlux2(iNodeZ_X1,iCR_G1,iZ1,iZ3,iZ4,iS,iZ2) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X1,iCR_G1,iZ1,iZ3,iZ4,iS,iZ2) &
                + Gm_dd_11_F(iX_F) * uV1_F(iX_F) &
                    * NumericalFlux(iNodeZ_X1,iCR_N,iZ1,iZ3,iZ4,iS,iZ2) )

      ! --- Momentum 2 ---

      NumericalFlux2(iNodeZ_X1,iCR_G2,iZ1,iZ3,iZ4,iS,iZ2) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X1,iCR_G2,iZ1,iZ3,iZ4,iS,iZ2) &
                + Gm_dd_22_F(iX_F) * uV2_F(iX_F) &
                    * NumericalFlux(iNodeZ_X1,iCR_N,iZ1,iZ3,iZ4,iS,iZ2) )

      ! --- Momentum 3 ---

      NumericalFlux2(iNodeZ_X1,iCR_G3,iZ1,iZ3,iZ4,iS,iZ2) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X1,iCR_G3,iZ1,iZ3,iZ4,iS,iZ2) &
                + Gm_dd_33_F(iX_F) * uV3_F(iX_F) &
                    * NumericalFlux(iNodeZ_X1,iCR_N,iZ1,iZ3,iZ4,iS,iZ2) )

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Surface Contributions ---

    ! --- Contribution from Left Face ---

    IF ( DivXActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X1, + SurfaceTermFactor_Dn, &
               L_X1_Dn, nDOF_X1, &
               NumericalFlux_S1(1,1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ), &
               nDOF_X1, Zero, dU_Z_S1, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X1, - SurfaceTermFactor_Up, &
               L_X1_Up, nDOF_X1, &
               NumericalFlux_S1(1,1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)+1), &
               nDOF_X1, One,  dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X1, + SurfaceTermFactor_Dn, &
               L_X1_Dn, nDOF_X1, &
               NumericalFlux_S2(1,1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)  ), &
               nDOF_X1, Zero, dU_Z_S2, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X1, - SurfaceTermFactor_Up, &
               L_X1_Up, nDOF_X1, &
               NumericalFlux_S2(1,1,iZ_B0(1),iZ_B0(3),iZ_B0(4),1,iZ_B0(2)+1), &
               nDOF_X1, One,  dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Off-Grid Fluxes for Conservation Tally ---

    CALL ComputeOffGridFlux( iZP_B0, iZP_E0, nDOF_X1, NumericalFlux, NumericalFlux2 )

    !--------------------
    ! --- Volume Term ---
    !--------------------

    ! --- Compute Primitive Fluid in Spatial Elements ---

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined( THORNADO_OACC )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRESENT( uV1_K, uV2_K, uV3_K, uFD_K, uS1_K, uS2_K, uS3_K, &
    !$ACC          Gm_dd_11_K, Gm_dd_22_K, Gm_dd_33_K )
#elif defined( THORNADO_OMP )
    !$OMP PARALLEL DO
#endif
    DO iX_K = 1, nNodesX_K

      uV1_K(iX_K) = uS1_K(iX_K) / ( Gm_dd_11_K(iX_K) * uFD_K(iX_K) )
      uV2_K(iX_K) = uS2_K(iX_K) / ( Gm_dd_22_K(iX_K) * uFD_K(iX_K) )
      uV3_K(iX_K) = uS3_K(iX_K) / ( Gm_dd_33_K(iX_K) * uFD_K(iX_K) )

    END DO

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ2, iZ3, iZ4, iS, Flux_K )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ2, iZ3, iZ4, iS, Flux_K ) &
    !$ACC PRESENT( uPR_Vol, uV1_K, uV2_K, uV3_K, &
    !$ACC          Gm_dd_11_K, Gm_dd_22_K, Gm_dd_33_K, &
    !$ACC          Flux_q, GE, SqrtGm_K, Weights_q, dZ1, dZ3, dZ4, &
    !$ACC          nZ, iZ_B0, PositionIndexZ_K, IndexTableZ_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ2, iZ3, iZ4, iS, Flux_K )
#endif
    DO iZ_K = 1, nNodesZ_K

      iX_K = PositionIndexZ_K(iZ_K)

      iNodeE = IndexTableZ_K(1,iZ_K)
      iNodeX = IndexTableZ_K(2,iZ_K)
      iZ1    = IndexTableZ_K(3,iZ_K)
      iZ3    = IndexTableZ_K(4,iZ_K)
      iZ4    = IndexTableZ_K(5,iZ_K)
      iS     = IndexTableZ_K(6,iZ_K)
      iZ2    = IndexTableZ_K(7,iZ_K)

      iNodeZ = iNodeE + ( iNodeX - 1 ) * nDOFE

      Flux_K &
        = Flux_X1 &
            ( uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_D ), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I1), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I2), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I3), &
              uV1_K(iX_K), uV2_K(iX_K), uV3_K(iX_K), &
              Gm_dd_11_K(iX_K), Gm_dd_22_K(iX_K), Gm_dd_33_K(iX_K) )

      DO iCR = 1, nCR

        Flux_q(iNodeZ,iCR,iZ1,iZ3,iZ4,iS,iZ2) &
          = dZ1(iZ1) * dZ3(iZ3) * dZ4(iZ4) &
              * Weights_q(iNodeZ) * GE(iNodeE,iZ1,iGE_Ep2) &
              * SqrtGm_K(iX_K) &
              * Flux_K(iCR)

      END DO

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Volume Contributions ---

    IF ( DivXActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, VolumeTermFactor, &
               dLdX1_q, nDOFZ, &
               Flux_q_S1, nDOFZ, One, dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, VolumeTermFactor, &
               dLdX1_q, nDOFZ, &
               Flux_q_S2, nDOFZ, One, dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( dU_R, dU_Z, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iS  = 1, nSpecies
    DO iCR = 1, nCR
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeZ = 1, nDOFZ

        dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
          = dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
            + dU_Z(iNodeZ,iCR,iZ1,iZ3,iZ4,iS,iZ2)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO


    CALL FinalizeIncrement_Divergence_X

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( iZP_B0, iZP_E0 )
#endif

    END ASSOCIATE ! dZ1, etc.

  END SUBROUTINE ComputeIncrement_Divergence_X1


  SUBROUTINE ComputeIncrement_Divergence_X2 &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R, &
      LLFPenaltyFactor, SurfaceTermFactor, VolumeTermFactor )

    ! --- {Z1,Z2,Z3,Z4} = {E,X1,X2,X3} ---

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE  (1:nDOFE, &
           iZ_B1(1):iZ_E1(1), &
           1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX  (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nGF)
    REAL(DP), INTENT(in)    :: &
      U_F (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCF)
    REAL(DP), INTENT(in)    :: &
      U_R (1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(inout) :: &
      dU_R(1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(in) :: &
      LLFPenaltyFactor, SurfaceTermFactor, VolumeTermFactor

    INTEGER  :: iNodeZ, iNodeE, iNodeX, iNodeZ_X2, iNodeX_X2
    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iCR, iS, iGF, iCF
    INTEGER  :: iX_F, iZ_F, iX_K, iZ_K
    INTEGER  :: iZP_B0(4), iZP_E0(4)

    REAL(DP) :: Flux_L(nCR), uCR_X2_L(nCR)
    REAL(DP) :: Flux_R(nCR), uCR_X2_R(nCR)
    REAL(DP) :: Flux_K(nCR)
    REAL(DP) :: uV1_L, uV2_L, uV3_L
    REAL(DP) :: uV1_R, uV2_R, uV3_R
    REAL(DP) :: SUM_N, SUM_G1, SUM_G2, SUM_G3

    IF( iZ_E0(3) .EQ. iZ_B0(3) ) RETURN

    ! --- Permuted Phase Space Limits ---

    iZP_B0(1) = iZ_B0(1)
    iZP_E0(1) = iZ_E0(1)
    iZP_B0(2) = iZ_B0(2)
    iZP_E0(2) = iZ_E0(2)
    iZP_B0(3) = iZ_B0(4)
    iZP_E0(3) = iZ_E0(4)
    iZP_B0(4) = iZ_B0(3)
    iZP_E0(4) = iZ_E0(3)

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, &
        dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, &
        dZ4 => MeshX(3) % Width )

    ! dZ1..dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1 are already mapped in
    ! ComputeIncrement_TwoMoment_Explicit; map only local iZP_B0, iZP_E0 here.
#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( iZP_B0, iZP_E0 )
#endif

    CALL InitializeIncrement_Divergence_X &
           ( iZP_B0, iZP_E0, nDOFX_X2, nDOF_X2 )


    ! --- Permute Geometry Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( uGF_K, GX, iZ_B0, iZ_E0, iZ_B1, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iGF = 1, nGF
    DO iZ3 = iZ_B0(3)-1, iZ_E0(3)+1
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX

        uGF_K(iNodeX,iZ2,iZ4,iZ3,iGF) = GX(iNodeX,iZ2,iZ3,iZ4,iGF)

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

    DO iGF = iGF_h_1, iGF_h_3

      ! --- Face States (Average of Left and Right States) ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, One,  LX_X2_Up, nDOFX_X2, &
                 uGF_K_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)-1,iGF), nDOFX, Zero, &
                 uGF_F_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iGF), nDOFX_X2 )

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, Half, LX_X2_Dn, nDOFX_X2, &
                 uGF_K_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iGF), nDOFX, Half, &
                 uGF_F_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iGF), nDOFX_X2 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, One,  LX_X2_Up, nDOFX_X2, &
                 uGF_K_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)-1,iGF), nDOFX, Zero, &
                 uGF_F_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iGF), nDOFX_X2 )

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, Half, LX_X2_Dn, nDOFX_X2, &
                 uGF_K_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iGF), nDOFX, Half, &
                 uGF_F_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iGF), nDOFX_X2 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Recompute Geometry from Scale Factors ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRESENT( uGF_F, iZ_B0, iZ_E0, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iZ3  = iZ_B0(3), iZ_E0(3)+1
    DO iZ4  = iZ_B0(4), iZ_E0(4)
    DO iZ2  = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX_X2

        uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_Gm_dd_11) &
          = MAX( uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_h_1)**2, SqrtTiny )
        uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_Gm_dd_22) &
          = MAX( uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_h_2)**2, SqrtTiny )
        uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_Gm_dd_33) &
          = MAX( uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_h_3)**2, SqrtTiny )
        uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_SqrtGm) &
          = SQRT(   uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_Gm_dd_11) &
                  * uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_Gm_dd_22) &
                  * uGF_F(iNodeX,iZ2,iZ4,iZ3,iGF_Gm_dd_33) )

      END DO

    END DO
    END DO
    END DO

    ! --- Permute Fluid Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( uCF_K, U_F, iZ_B0, iZ_E0, iZ_B1, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iCF = 1, nCF
    DO iZ3 = iZ_B0(3)-1, iZ_E0(3)+1
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX

        uCF_K(iNodeX,iZ2,iZ4,iZ3,iCF) = U_F(iNodeX,iZ2,iZ3,iZ4,iCF)

      END DO

    END DO
    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Fluid Fields ---

    DO iCF = iCF_D, iCF_S3

      ! --- Interpolate Left State ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, One, LX_X2_Up, nDOFX_X2, &
                 uCF_K_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)-1,iCF), nDOFX, Zero, &
                 uCF_L_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iCF), nDOFX_X2 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, One, LX_X2_Dn, nDOFX_X2, &
                 uCF_K_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iCF), nDOFX, Zero, &
                 uCF_R_S1(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iCF), nDOFX_X2 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, One, LX_X2_Up, nDOFX_X2, &
                 uCF_K_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)-1,iCF), nDOFX, Zero, &
                 uCF_L_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iCF), nDOFX_X2 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X2, nX2_X, nDOFX, One, LX_X2_Dn, nDOFX_X2, &
                 uCF_K_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iCF), nDOFX, Zero, &
                 uCF_R_S2(1,iZ_B0(2),iZ_B0(4),iZ_B0(3)  ,iCF), nDOFX_X2 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Compute Face Velocity Components ---

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R )
#elif defined( THORNADO_OACC )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R ) &
    !$ACC PRESENT( Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
    !$ACC          uFD_L, uS1_L, uS2_L, uS3_L, &
    !$ACC          uFD_R, uS1_R, uS2_R, uS3_R, &
    !$ACC          uV1_F, uV2_F, uV3_F)
#elif defined( THORNADO_OMP )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R )
#endif
    DO iX_F = 1, nNodesX_X2

      ! --- Left State ---

      uV1_L = uS1_L(iX_F) / ( Gm_dd_11_F(iX_F) * uFD_L(iX_F) )
      uV2_L = uS2_L(iX_F) / ( Gm_dd_22_F(iX_F) * uFD_L(iX_F) )
      uV3_L = uS3_L(iX_F) / ( Gm_dd_33_F(iX_F) * uFD_L(iX_F) )

      ! --- Right State ---

      uV1_R = uS1_R(iX_F) / ( Gm_dd_11_F(iX_F) * uFD_R(iX_F) )
      uV2_R = uS2_R(iX_F) / ( Gm_dd_22_F(iX_F) * uFD_R(iX_F) )
      uV3_R = uS3_R(iX_F) / ( Gm_dd_33_F(iX_F) * uFD_R(iX_F) )

      CALL FaceVelocity_X2 &
             ( uV1_L, uV2_L, uV3_L, &
               uV1_R, uV2_R, uV3_R, &
               uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F) )

    END DO

    ! --- Permute Radiation Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( uCR_K, U_R, iZ_B0, iZ_E0, iZ_B1, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iCR = 1, nCR
    DO iZ3 = iZ_B0(3)-1, iZ_E0(3)+1
    DO iS  = 1, nSpecies
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeZ = 1, nDOFZ

        uCR_K(iNodeZ,iZ1,iZ2,iZ4,iS,iZ3,iCR) &
          = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Radiation Fields ---

    DO iCR = 1, nCR

      ! --- Interpolate Left State ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X2, nX2_Z, nDOFZ, One, L_X2_Up, nDOF_X2, &
                 uCR_K_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)-1,iCR), nDOFZ, Zero, &
                 uCR_L_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ,iCR), nDOF_X2 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X2, nX2_Z, nDOFZ, One, L_X2_Dn, nDOF_X2, &
                 uCR_K_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ,iCR), nDOFZ, Zero, &
                 uCR_R_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ,iCR), nDOF_X2 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X2, nX2_Z, nDOFZ, One, L_X2_Up, nDOF_X2, &
                 uCR_K_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)-1,iCR), nDOFZ, Zero, &
                 uCR_L_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ,iCR), nDOF_X2 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X2, nX2_Z, nDOFZ, One, L_X2_Dn, nDOF_X2, &
                 uCR_K_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ,iCR), nDOFZ, Zero, &
                 uCR_R_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ,iCR), nDOF_X2 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Numerical Flux ---

    CALL TimersStart( Timer_Streaming_PrimitiveTwoMoment )

    ! --- Left State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( uN_L, uG1_L, uG2_L, uG3_L, &
             uD_L, uI1_L, uI2_L, uI3_L, &
             uV1_F, uV2_F, uV3_F, &
             Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
             PositionIndexZ_F, nIterations_L )

    ! --- Right State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( uN_R, uG1_R, uG2_R, uG3_R, &
             uD_R, uI1_R, uI2_R, uI3_R, &
             uV1_F, uV2_F, uV3_F, &
             Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
             PositionIndexZ_F, nIterations_R )

    CALL TimersStop( Timer_Streaming_PrimitiveTwoMoment )

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_F, iNodeZ_X2, iNodeX_X2, iNodeE, iZ1, iZ3, iZ2, iZ4, iS, &
    !$OMP          Flux_L, uCR_X2_L, Flux_R, uCR_X2_R )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_F, iNodeZ_X2, iNodeX_X2, iNodeE, iZ1, iZ3, iZ2, iZ4, iS, &
    !$ACC          Flux_L, uCR_X2_L, Flux_R, uCR_X2_R ) &
    !$ACC PRESENT( uD_L, uI1_L, uI2_L, uI3_L, uD_R, uI1_R, uI2_R, uI3_R, &
    !$ACC          uV1_F, uV2_F, uV3_F, Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
    !$ACC          NumericalFlux, NumericalFlux2, GE, SqrtGm_F, Weights_X2, &
    !$ACC          dZ1, dZ2, dZ3, dZ4, &
    !$ACC          nZ_X2, iZ_B0, PositionIndexZ_F, IndexTableZ_F )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_F, iNodeZ_X2, iNodeX_X2, iNodeE, iZ1, iZ3, iZ2, iZ4, iS, &
    !$OMP          Flux_L, uCR_X2_L, Flux_R, uCR_X2_R )
#endif
    DO iZ_F = 1, nNodesZ_X2

      iX_F = PositionIndexZ_F(iZ_F)

      iNodeE    = IndexTableZ_F(1,iZ_F)
      iNodeX_X2 = IndexTableZ_F(2,iZ_F)
      iZ1       = IndexTableZ_F(3,iZ_F)
      iZ2       = IndexTableZ_F(4,iZ_F)
      iZ4       = IndexTableZ_F(5,iZ_F)
      iS        = IndexTableZ_F(6,iZ_F)
      iZ3       = IndexTableZ_F(7,iZ_F)

      iNodeZ_X2 = iNodeE + ( iNodeX_X2 - 1 ) * nDOFE

      ! --- Left State Flux ---

      Flux_L &
        = Flux_X2 &
            ( uD_L (iZ_F), uI1_L(iZ_F), &
              uI2_L(iZ_F), uI3_L(iZ_F), &
              uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F), &
              Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      CALL ComputeConserved_TwoMoment &
             ( uD_L (iZ_F), uI1_L(iZ_F), &
               uI2_L(iZ_F), uI3_L(iZ_F), &
               uCR_X2_L(iCR_N ), uCR_X2_L(iCR_G1), &
               uCR_X2_L(iCR_G2), uCR_X2_L(iCR_G3), &
               Zero, uV2_F(iX_F), Zero, &
               Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      ! --- Right State Flux ---

      Flux_R &
        = Flux_X2 &
            ( uD_R (iZ_F), uI1_R(iZ_F), &
              uI2_R(iZ_F), uI3_R(iZ_F), &
              uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F), &
              Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      CALL ComputeConserved_TwoMoment &
             ( uD_R (iZ_F), uI1_R(iZ_F), &
               uI2_R(iZ_F), uI3_R(iZ_F), &
               uCR_X2_R(iCR_N ), uCR_X2_R(iCR_G1), &
               uCR_X2_R(iCR_G2), uCR_X2_R(iCR_G3), &
               Zero, uV2_F(iX_F), Zero, &
               Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      ! --- Numerical Flux ---

      DO iCR = 1, nCR


          NumericalFlux(iNodeZ_X2,iCR,iZ1,iZ2,iZ4,iS,iZ3) &
            = NumericalFlux_LLF &
                ( uCR_X2_L(iCR), uCR_X2_R(iCR), &
                  Flux_L(iCR), Flux_R(iCR), LLFPenaltyFactor )


        NumericalFlux(iNodeZ_X2,iCR,iZ1,iZ2,iZ4,iS,iZ3) &
          = dZ1(iZ1) * dZ2(iZ2) * dZ4(iZ4) &
              * Weights_X2(iNodeZ_X2) * GE(iNodeE,iZ1,iGE_Ep2) &
              * SqrtGm_F(iX_F) &
              * NumericalFlux(iNodeZ_X2,iCR,iZ1,iZ2,iZ4,iS,iZ3)

      END DO

      ! --- Energy and Momentum Fluxes for Conservation Tally ---

      ! --- Energy ---

      NumericalFlux2(iNodeZ_X2,iCR_N,iZ1,iZ2,iZ4,iS,iZ3) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X2,iCR_N,iZ1,iZ2,iZ4,iS,iZ3) &
                + uV1_F(iX_F) &
                    * NumericalFlux(iNodeZ_X2,iCR_G1,iZ1,iZ2,iZ4,iS,iZ3) &
                + uV2_F(iX_F) &
                    * NumericalFlux(iNodeZ_X2,iCR_G2,iZ1,iZ2,iZ4,iS,iZ3) &
                + uV3_F(iX_F) &
                    * NumericalFlux(iNodeZ_X2,iCR_G3,iZ1,iZ2,iZ4,iS,iZ3) )

      ! --- Momentum 1 ---

      NumericalFlux2(iNodeZ_X2,iCR_G1,iZ1,iZ2,iZ4,iS,iZ3) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X2,iCR_G1,iZ1,iZ2,iZ4,iS,iZ3) &
                + Gm_dd_11_F(iX_F) * uV1_F(iX_F) &
                    * NumericalFlux(iNodeZ_X2,iCR_N,iZ1,iZ2,iZ4,iS,iZ3) )

      ! --- Momentum 2 ---

      NumericalFlux2(iNodeZ_X2,iCR_G2,iZ1,iZ2,iZ4,iS,iZ3) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X2,iCR_G2,iZ1,iZ2,iZ4,iS,iZ3) &
                + Gm_dd_22_F(iX_F) * uV2_F(iX_F) &
                    * NumericalFlux(iNodeZ_X2,iCR_N,iZ1,iZ2,iZ4,iS,iZ3) )

      ! --- Momentum 3 ---

      NumericalFlux2(iNodeZ_X2,iCR_G3,iZ1,iZ2,iZ4,iS,iZ3) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X2,iCR_G3,iZ1,iZ2,iZ4,iS,iZ3) &
                + Gm_dd_33_F(iX_F) * uV3_F(iX_F) &
                    * NumericalFlux(iNodeZ_X2,iCR_N,iZ1,iZ2,iZ4,iS,iZ3) )

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Surface Contributions ---

    ! --- Contribution from Left Face ---

    IF ( DivXActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X2, + SurfaceTermFactor, &
               L_X2_Dn, nDOF_X2, &
               NumericalFlux_S1(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ), &
               nDOF_X2, Zero, dU_Z_S1, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X2, - SurfaceTermFactor, &
               L_X2_Up, nDOF_X2, &
               NumericalFlux_S1(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)+1), &
               nDOF_X2, One,  dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X2, + SurfaceTermFactor, &
               L_X2_Dn, nDOF_X2, &
               NumericalFlux_S2(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)  ), &
               nDOF_X2, Zero, dU_Z_S2, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X2, - SurfaceTermFactor, &
               L_X2_Up, nDOF_X2, &
               NumericalFlux_S2(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(4),1,iZ_B0(3)+1), &
               nDOF_X2, One,  dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Off-Grid Fluxes for Conservation Tally ---

    CALL ComputeOffGridFlux( iZP_B0, iZP_E0, nDOF_X2, NumericalFlux, NumericalFlux2 )

    !--------------------
    ! --- Volume Term ---
    !--------------------

    ! --- Compute Primitive Fluid in Spatial Elements ---

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined( THORNADO_OACC )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRESENT( uV1_K, uV2_K, uV3_K, uFD_K, uS1_K, uS2_K, uS3_K, &
    !$ACC          Gm_dd_11_K, Gm_dd_22_K, Gm_dd_33_K )
#elif defined( THORNADO_OMP )
    !$OMP PARALLEL DO
#endif
    DO iX_K = 1, nNodesX_K

      uV1_K(iX_K) = uS1_K(iX_K) / ( Gm_dd_11_K(iX_K) * uFD_K(iX_K) )
      uV2_K(iX_K) = uS2_K(iX_K) / ( Gm_dd_22_K(iX_K) * uFD_K(iX_K) )
      uV3_K(iX_K) = uS3_K(iX_K) / ( Gm_dd_33_K(iX_K) * uFD_K(iX_K) )

    END DO

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ3, iZ2, iZ4, iS, Flux_K )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ3, iZ2, iZ4, iS, Flux_K ) &
    !$ACC PRESENT( uPR_Vol, uV1_K, uV2_K, uV3_K, &
    !$ACC          Gm_dd_11_K, Gm_dd_22_K, Gm_dd_33_K, &
    !$ACC          Flux_q, GE, SqrtGm_K, Weights_q, dZ1, dZ2, dZ4, &
    !$ACC          nZ, iZ_B0, PositionIndexZ_K, IndexTableZ_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ3, iZ2, iZ4, iS, Flux_K )
#endif
    DO iZ_K = 1, nNodesZ_K

      iX_K = PositionIndexZ_K(iZ_K)

      iNodeE = IndexTableZ_K(1,iZ_K)
      iNodeX = IndexTableZ_K(2,iZ_K)
      iZ1    = IndexTableZ_K(3,iZ_K)
      iZ2    = IndexTableZ_K(4,iZ_K)
      iZ4    = IndexTableZ_K(5,iZ_K)
      iS     = IndexTableZ_K(6,iZ_K)
      iZ3    = IndexTableZ_K(7,iZ_K)

      iNodeZ = iNodeE + ( iNodeX - 1 ) * nDOFE

      Flux_K &
        = Flux_X2 &
            ( uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_D ), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I1), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I2), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I3), &
              uV1_K(iX_K), uV2_K(iX_K), uV3_K(iX_K), &
              Gm_dd_11_K(iX_K), Gm_dd_22_K(iX_K), Gm_dd_33_K(iX_K) )

      DO iCR = 1, nCR

        Flux_q(iNodeZ,iCR,iZ1,iZ2,iZ4,iS,iZ3) &
          = dZ1(iZ1) * dZ2(iZ2) * dZ4(iZ4) &
              * Weights_q(iNodeZ) * GE(iNodeE,iZ1,iGE_Ep2) &
              * SqrtGm_K(iX_K) &
              * Flux_K(iCR)

      END DO

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Volume Contributions ---

    IF ( DivXActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, VolumeTermFactor, &
               dLdX2_q, nDOFZ, &
               Flux_q_S1, nDOFZ, One, dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, VolumeTermFactor, &
               dLdX2_q, nDOFZ, &
               Flux_q_S2, nDOFZ, One, dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( dU_R, dU_Z, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iS  = 1, nSpecies
    DO iCR = 1, nCR
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeZ = 1, nDOFZ

        dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
          = dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
            + dU_Z(iNodeZ,iCR,iZ1,iZ2,iZ4,iS,iZ3)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO


    CALL FinalizeIncrement_Divergence_X

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( iZP_B0, iZP_E0 )
#endif

    END ASSOCIATE ! dZ1, etc.

  END SUBROUTINE ComputeIncrement_Divergence_X2


  SUBROUTINE ComputeIncrement_Divergence_X3 &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R, &
      LLFPenaltyFactor, SurfaceTermFactor, VolumeTermFactor )

    ! --- {Z1,Z2,Z3,Z4} = {E,X1,X3,X4} ---

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE  (1:nDOFE, &
           iZ_B1(1):iZ_E1(1), &
           1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX  (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nGF)
    REAL(DP), INTENT(in)    :: &
      U_F (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCF)
    REAL(DP), INTENT(in)    :: &
      U_R (1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(inout) :: &
      dU_R(1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(in) :: &
      LLFPenaltyFactor, SurfaceTermFactor, VolumeTermFactor

    INTEGER  :: iNodeZ, iNodeE, iNodeX, iNodeZ_X3, iNodeX_X3
    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iCR, iS, iGF, iCF
    INTEGER  :: iX_F, iZ_F, iX_K, iZ_K
    INTEGER  :: iZP_B0(4), iZP_E0(4)

    REAL(DP) :: Flux_L(nCR), uCR_X3_L(nCR)
    REAL(DP) :: Flux_R(nCR), uCR_X3_R(nCR)
    REAL(DP) :: Flux_K(nCR)
    REAL(DP) :: uV1_L, uV2_L, uV3_L
    REAL(DP) :: uV1_R, uV2_R, uV3_R
    REAL(DP) :: SUM_N, SUM_G1, SUM_G2, SUM_G3

    IF( iZ_E0(4) .EQ. iZ_B0(4) ) RETURN

    ! --- Permuted Phase Space Limits ---

    iZP_B0(1) = iZ_B0(1)
    iZP_E0(1) = iZ_E0(1)
    iZP_B0(2) = iZ_B0(2)
    iZP_E0(2) = iZ_E0(2)
    iZP_B0(3) = iZ_B0(3)
    iZP_E0(3) = iZ_E0(3)
    iZP_B0(4) = iZ_B0(4)
    iZP_E0(4) = iZ_E0(4)

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, &
        dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, &
        dZ4 => MeshX(3) % Width )

    ! dZ1..dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1 are already mapped in
    ! ComputeIncrement_TwoMoment_Explicit; map only local iZP_B0, iZP_E0 here.
#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( iZP_B0, iZP_E0 )
#endif

    CALL InitializeIncrement_Divergence_X &
           ( iZP_B0, iZP_E0, nDOFX_X3, nDOF_X3 )


    ! --- Permute Geometry Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( uGF_K, GX, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iGF = 1, nGF
    DO iZ4 = iZ_B0(4)-1, iZ_E0(4)+1
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX

        uGF_K(iNodeX,iZ2,iZ3,iZ4,iGF) = GX(iNodeX,iZ2,iZ3,iZ4,iGF)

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

    DO iGF = iGF_h_1, iGF_h_3

      ! --- Face States (Average of Left and Right States) ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, One,  LX_X3_Up, nDOFX_X3, &
                 uGF_K_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)-1,iGF), nDOFX, Zero, &
                 uGF_F_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iGF), nDOFX_X3 )

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, Half, LX_X3_Dn, nDOFX_X3, &
                 uGF_K_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iGF), nDOFX, Half, &
                 uGF_F_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iGF), nDOFX_X3 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, One,  LX_X3_Up, nDOFX_X3, &
                 uGF_K_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)-1,iGF), nDOFX, Zero, &
                 uGF_F_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iGF), nDOFX_X3 )

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, Half, LX_X3_Dn, nDOFX_X3, &
                 uGF_K_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iGF), nDOFX, Half, &
                 uGF_F_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iGF), nDOFX_X3 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Recompute Geometry from Scale Factors ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRESENT( uGF_F, iZ_B0, iZ_E0, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iZ4  = iZ_B0(4), iZ_E0(4)+1
    DO iZ3  = iZ_B0(3), iZ_E0(3)
    DO iZ2  = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX_X3

        uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11) &
          = MAX( uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_h_1)**2, SqrtTiny )
        uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22) &
          = MAX( uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_h_2)**2, SqrtTiny )
        uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33) &
          = MAX( uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_h_3)**2, SqrtTiny )
        uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_SqrtGm) &
          = SQRT(   uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_11) &
                  * uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_22) &
                  * uGF_F(iNodeX,iZ2,iZ3,iZ4,iGF_Gm_dd_33) )

      END DO

    END DO
    END DO
    END DO

    ! --- Permute Fluid Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( uCF_K, U_F, iZ_B0, iZ_E0, iZ_B1, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iCF = 1, nCF
    DO iZ4 = iZ_B0(4)-1, iZ_E0(4)+1
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX

        uCF_K(iNodeX,iZ2,iZ3,iZ4,iCF) = U_F(iNodeX,iZ2,iZ3,iZ4,iCF)

      END DO

    END DO
    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Fluid Fields ---

    DO iCF = iCF_D, iCF_S3

      ! --- Interpolate Left State ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, One, LX_X3_Up, nDOFX_X3, &
                 uCF_K_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)-1,iCF), nDOFX, Zero, &
                 uCF_L_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iCF), nDOFX_X3 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, One, LX_X3_Dn, nDOFX_X3, &
                 uCF_K_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iCF), nDOFX, Zero, &
                 uCF_R_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iCF), nDOFX_X3 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, One, LX_X3_Up, nDOFX_X3, &
                 uCF_K_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)-1,iCF), nDOFX, Zero, &
                 uCF_L_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iCF), nDOFX_X3 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOFX_X3, nX3_X, nDOFX, One, LX_X3_Dn, nDOFX_X3, &
                 uCF_K_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iCF), nDOFX, Zero, &
                 uCF_R_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4)  ,iCF), nDOFX_X3 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Compute Face Velocity Components ---

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R )
#elif defined( THORNADO_OACC )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R ) &
    !$ACC PRESENT( Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
    !$ACC          uFD_L, uS1_L, uS2_L, uS3_L, &
    !$ACC          uFD_R, uS1_R, uS2_R, uS3_R, &
    !$ACC          uV1_F, uV2_F, uV3_F)
#elif defined( THORNADO_OMP )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( uV1_L, uV2_L, uV3_L, uV1_R, uV2_R, uV3_R )
#endif
    DO iX_F = 1, nNodesX_X3

      ! --- Left State ---

      uV1_L = uS1_L(iX_F) / ( Gm_dd_11_F(iX_F) * uFD_L(iX_F) )
      uV2_L = uS2_L(iX_F) / ( Gm_dd_22_F(iX_F) * uFD_L(iX_F) )
      uV3_L = uS3_L(iX_F) / ( Gm_dd_33_F(iX_F) * uFD_L(iX_F) )

      ! --- Right State ---

      uV1_R = uS1_R(iX_F) / ( Gm_dd_11_F(iX_F) * uFD_R(iX_F) )
      uV2_R = uS2_R(iX_F) / ( Gm_dd_22_F(iX_F) * uFD_R(iX_F) )
      uV3_R = uS3_R(iX_F) / ( Gm_dd_33_F(iX_F) * uFD_R(iX_F) )

      CALL FaceVelocity_X3 &
             ( uV1_L, uV2_L, uV3_L, &
               uV1_R, uV2_R, uV3_R, &
               uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F) )

    END DO

    ! --- Permute Radiation Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( uCR_K, U_R, iZ_B0, iZ_E0, iZ_B1, iZ_E1 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iCR = 1, nCR
    DO iZ4 = iZ_B0(4)-1, iZ_E0(4)+1
    DO iS  = 1, nSpecies
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeZ = 1, nDOFZ

        uCR_K(iNodeZ,iZ1,iZ2,iZ3,iS,iZ4,iCR) &
          = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Radiation Fields ---

    DO iCR = 1, nCR

      ! --- Interpolate Left State ---

      IF ( DivXActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X3, nX3_Z, nDOFZ, One, L_X3_Up, nDOF_X3, &
                 uCR_K_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)-1,iCR), nDOFZ, Zero, &
                 uCR_L_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ,iCR), nDOF_X3 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X3, nX3_Z, nDOFZ, One, L_X3_Dn, nDOF_X3, &
                 uCR_K_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ,iCR), nDOFZ, Zero, &
                 uCR_R_S1(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ,iCR), nDOF_X3 )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X3, nX3_Z, nDOFZ, One, L_X3_Up, nDOF_X3, &
                 uCR_K_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)-1,iCR), nDOFZ, Zero, &
                 uCR_L_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ,iCR), nDOF_X3 )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_X3, nX3_Z, nDOFZ, One, L_X3_Dn, nDOF_X3, &
                 uCR_K_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ,iCR), nDOFZ, Zero, &
                 uCR_R_S2(1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ,iCR), nDOF_X3 )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Numerical Flux ---

    CALL TimersStart( Timer_Streaming_PrimitiveTwoMoment )

    ! --- Left State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( uN_L, uG1_L, uG2_L, uG3_L, &
             uD_L, uI1_L, uI2_L, uI3_L, &
             uV1_F, uV2_F, uV3_F, &
             Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
             PositionIndexZ_F, nIterations_L )

    ! --- Right State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( uN_R, uG1_R, uG2_R, uG3_R, &
             uD_R, uI1_R, uI2_R, uI3_R, &
             uV1_F, uV2_F, uV3_F, &
             Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
             PositionIndexZ_F, nIterations_R )

    CALL TimersStop( Timer_Streaming_PrimitiveTwoMoment )

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_F, iNodeZ_X3, iNodeX_X3, iNodeE, iZ1, iZ4, iZ2, iZ3, iS, &
    !$OMP          Flux_L, uCR_X3_L, Flux_R, uCR_X3_R )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_F, iNodeZ_X3, iNodeX_X3, iNodeE, iZ1, iZ4, iZ2, iZ3, iS, &
    !$ACC          Flux_L, uCR_X3_L, Flux_R, uCR_X3_R ) &
    !$ACC PRESENT( uD_L, uI1_L, uI2_L, uI3_L, uD_R, uI1_R, uI2_R, uI3_R, &
    !$ACC          uV1_F, uV2_F, uV3_F, Gm_dd_11_F, Gm_dd_22_F, Gm_dd_33_F, &
    !$ACC          NumericalFlux, NumericalFlux2, GE, SqrtGm_F, Weights_X3, &
    !$ACC          dZ1, dZ2, dZ3, dZ4, &
    !$ACC          nZ_X3, iZ_B0, PositionIndexZ_F, IndexTableZ_F )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_F, iNodeZ_X3, iNodeX_X3, iNodeE, iZ1, iZ4, iZ2, iZ3, iS, &
    !$OMP          Flux_L, uCR_X3_L, Flux_R, uCR_X3_R )
#endif
    DO iZ_F = 1, nNodesZ_X3

      iX_F = PositionIndexZ_F(iZ_F)

      iNodeE    = IndexTableZ_F(1,iZ_F)
      iNodeX_X3 = IndexTableZ_F(2,iZ_F)
      iZ1       = IndexTableZ_F(3,iZ_F)
      iZ2       = IndexTableZ_F(4,iZ_F)
      iZ3       = IndexTableZ_F(5,iZ_F)
      iS        = IndexTableZ_F(6,iZ_F)
      iZ4       = IndexTableZ_F(7,iZ_F)

      iNodeZ_X3 = iNodeE + ( iNodeX_X3 - 1 ) * nDOFE

        ! --- Left State Flux ---

      Flux_L &
        = Flux_X3 &
            ( uD_L (iZ_F), uI1_L(iZ_F), &
              uI2_L(iZ_F), uI3_L(iZ_F), &
              uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F), &
              Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      CALL ComputeConserved_TwoMoment &
             ( uD_L (iZ_F), uI1_L(iZ_F), &
               uI2_L(iZ_F), uI3_L(iZ_F), &
               uCR_X3_L(iCR_N ), uCR_X3_L(iCR_G1), &
               uCR_X3_L(iCR_G2), uCR_X3_L(iCR_G3), &
               Zero, Zero, uV3_F(iX_F), &
               Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      ! --- Right State Flux ---

      Flux_R &
        = Flux_X3 &
            ( uD_R (iZ_F), uI1_R(iZ_F), &
              uI2_R(iZ_F), uI3_R(iZ_F), &
              uV1_F(iX_F), uV2_F(iX_F), uV3_F(iX_F), &
              Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      CALL ComputeConserved_TwoMoment &
             ( uD_R (iZ_F), uI1_R(iZ_F), &
               uI2_R(iZ_F), uI3_R(iZ_F), &
               uCR_X3_R(iCR_N ), uCR_X3_R(iCR_G1), &
               uCR_X3_R(iCR_G2), uCR_X3_R(iCR_G3), &
               Zero, Zero, uV3_F(iX_F), &
               Gm_dd_11_F(iX_F), Gm_dd_22_F(iX_F), Gm_dd_33_F(iX_F) )

      ! --- Numerical Flux ---

      DO iCR = 1, nCR


          NumericalFlux(iNodeZ_X3,iCR,iZ1,iZ2,iZ3,iS,iZ4) &
            = NumericalFlux_LLF &
                ( uCR_X3_L(iCR), uCR_X3_R(iCR), &
                  Flux_L(iCR), Flux_R(iCR), LLFPenaltyFactor )


        NumericalFlux(iNodeZ_X3,iCR,iZ1,iZ2,iZ3,iS,iZ4) &
          = dZ1(iZ1) * dZ2(iZ2) * dZ3(iZ3) &
              * Weights_X3(iNodeZ_X3) * GE(iNodeE,iZ1,iGE_Ep2) &
              * SqrtGm_F(iX_F) &
              * NumericalFlux(iNodeZ_X3,iCR,iZ1,iZ2,iZ3,iS,iZ4)

      END DO

      ! --- Energy and Momentum Fluxes for Conservation Tally ---

      ! --- Energy ---

      NumericalFlux2(iNodeZ_X3,iCR_N,iZ1,iZ2,iZ3,iS,iZ4) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X3,iCR_N,iZ1,iZ2,iZ3,iS,iZ4) &
                + uV1_F(iX_F) &
                    * NumericalFlux(iNodeZ_X3,iCR_G1,iZ1,iZ2,iZ3,iS,iZ4) &
                + uV2_F(iX_F) &
                    * NumericalFlux(iNodeZ_X3,iCR_G2,iZ1,iZ2,iZ3,iS,iZ4) &
                + uV3_F(iX_F) &
                    * NumericalFlux(iNodeZ_X3,iCR_G3,iZ1,iZ2,iZ3,iS,iZ4) )

      ! --- Momentum 1 ---

      NumericalFlux2(iNodeZ_X3,iCR_G1,iZ1,iZ2,iZ3,iS,iZ4) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X3,iCR_G1,iZ1,iZ2,iZ3,iS,iZ4) &
                + Gm_dd_11_F(iX_F) * uV1_F(iX_F) &
                    * NumericalFlux(iNodeZ_X3,iCR_N,iZ1,iZ2,iZ3,iS,iZ4) )

      ! --- Momentum 2 ---

      NumericalFlux2(iNodeZ_X3,iCR_G2,iZ1,iZ2,iZ3,iS,iZ4) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X3,iCR_G2,iZ1,iZ2,iZ3,iS,iZ4) &
                + Gm_dd_22_F(iX_F) * uV2_F(iX_F) &
                    * NumericalFlux(iNodeZ_X3,iCR_N,iZ1,iZ2,iZ3,iS,iZ4) )

      ! --- Momentum 3 ---

      NumericalFlux2(iNodeZ_X3,iCR_G3,iZ1,iZ2,iZ3,iS,iZ4) &
        = GE(iNodeE,iZ1,iGE_Ep1) &
            * ( NumericalFlux(iNodeZ_X3,iCR_G3,iZ1,iZ2,iZ3,iS,iZ4) &
                + Gm_dd_33_F(iX_F) * uV3_F(iX_F) &
                    * NumericalFlux(iNodeZ_X3,iCR_N,iZ1,iZ2,iZ3,iS,iZ4) )

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Surface Contributions ---

    ! --- Contribution from Left Face ---

    IF ( DivXActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X3, + SurfaceTermFactor, &
               L_X3_Dn, nDOF_X3, &
               NumericalFlux_S1(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ), &
               nDOF_X3, Zero, dU_Z_S1, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X3, - SurfaceTermFactor, &
               L_X3_Up, nDOF_X3, &
               NumericalFlux_S1(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)+1), &
               nDOF_X3, One,  dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X3, + SurfaceTermFactor, &
               L_X3_Dn, nDOF_X3, &
               NumericalFlux_S2(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)  ), &
               nDOF_X3, Zero, dU_Z_S2, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_X3, - SurfaceTermFactor, &
               L_X3_Up, nDOF_X3, &
               NumericalFlux_S2(1,1,iZ_B0(1),iZ_B0(2),iZ_B0(3),1,iZ_B0(4)+1), &
               nDOF_X3, One,  dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Off-Grid Fluxes for Conservation Tally ---

    CALL ComputeOffGridFlux( iZP_B0, iZP_E0, nDOF_X3, NumericalFlux, NumericalFlux2 )

    !--------------------
    ! --- Volume Term ---
    !--------------------

    ! --- Compute Primitive Fluid in Spatial Elements ---

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined( THORNADO_OACC )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRESENT( uV1_K, uV2_K, uV3_K, uFD_K, uS1_K, uS2_K, uS3_K, &
    !$ACC          Gm_dd_11_K, Gm_dd_22_K, Gm_dd_33_K )
#elif defined( THORNADO_OMP )
    !$OMP PARALLEL DO
#endif
    DO iX_K = 1, nNodesX_K

      uV1_K(iX_K) = uS1_K(iX_K) / ( Gm_dd_11_K(iX_K) * uFD_K(iX_K) )
      uV2_K(iX_K) = uS2_K(iX_K) / ( Gm_dd_22_K(iX_K) * uFD_K(iX_K) )
      uV3_K(iX_K) = uS3_K(iX_K) / ( Gm_dd_33_K(iX_K) * uFD_K(iX_K) )

    END DO

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ4, iZ2, iZ3, iS, Flux_K )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ4, iZ2, iZ3, iS, Flux_K ) &
    !$ACC PRESENT( uPR_Vol, uV1_K, uV2_K, uV3_K, &
    !$ACC          Gm_dd_11_K, Gm_dd_22_K, Gm_dd_33_K, &
    !$ACC          Flux_q, GE, SqrtGm_K, Weights_q, dZ1, dZ2, dZ3, &
    !$ACC          nZ, iZ_B0, PositionIndexZ_K, IndexTableZ_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_K, iNodeZ, iNodeX, iNodeE, iZ1, iZ4, iZ2, iZ3, iS, Flux_K )
#endif
    DO iZ_K = 1, nNodesZ_K

      iX_K = PositionIndexZ_K(iZ_K)

      iNodeE = IndexTableZ_K(1,iZ_K)
      iNodeX = IndexTableZ_K(2,iZ_K)
      iZ1    = IndexTableZ_K(3,iZ_K)
      iZ2    = IndexTableZ_K(4,iZ_K)
      iZ3    = IndexTableZ_K(5,iZ_K)
      iS     = IndexTableZ_K(6,iZ_K)
      iZ4    = IndexTableZ_K(7,iZ_K)

      iNodeZ = iNodeE + ( iNodeX - 1 ) * nDOFE

      Flux_K &
        = Flux_X3 &
            ( uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_D ), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I1), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I2), &
              uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I3), &
              uV1_K(iX_K), uV2_K(iX_K), uV3_K(iX_K), &
              Gm_dd_11_K(iX_K), Gm_dd_22_K(iX_K), Gm_dd_33_K(iX_K) )

      DO iCR = 1, nCR

        Flux_q(iNodeZ,iCR,iZ1,iZ2,iZ3,iS,iZ4) &
          = dZ1(iZ1) * dZ2(iZ2) * dZ3(iZ3) &
              * Weights_q(iNodeZ) * GE(iNodeE,iZ1,iGE_Ep2) &
              * SqrtGm_K(iX_K) &
              * Flux_K(iCR)

      END DO

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Volume Contributions ---

    IF ( DivXActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, VolumeTermFactor, &
               dLdX3_q, nDOFZ, &
               Flux_q_S1, nDOFZ, One, dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, VolumeTermFactor, &
               dLdX3_q, nDOFZ, &
               Flux_q_S2, nDOFZ, One, dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( dU_R, dU_Z, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iS  = 1, nSpecies
    DO iCR = 1, nCR
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeZ = 1, nDOFZ

        dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
          = dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
            + dU_Z(iNodeZ,iCR,iZ1,iZ2,iZ3,iS,iZ4)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO


    CALL FinalizeIncrement_Divergence_X

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( iZP_B0, iZP_E0 )
#endif

    END ASSOCIATE ! dZ1, etc.

  END SUBROUTINE ComputeIncrement_Divergence_X3


  SUBROUTINE ComputeIncrement_ObserverCorrections &
    ( iZ_B0, iZ_E0, iZ_B1, iZ_E1, GE, GX, U_F, U_R, dU_R )

    ! --- {Z1,Z2,Z3,Z4} = {E,X1,X2,X3} ---

    INTEGER,  INTENT(in)    :: &
      iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)
    REAL(DP), INTENT(in)    :: &
      GE  (1:nDOFE, &
           iZ_B1(1):iZ_E1(1), &
           1:nGE)
    REAL(DP), INTENT(in)    :: &
      GX  (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nGF)
    REAL(DP), INTENT(in)    :: &
      U_F (1:nDOFX, &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCF)
    REAL(DP), INTENT(in)    :: &
      U_R (1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)
    REAL(DP), INTENT(inout) :: &
      dU_R(1:nDOFZ, &
           iZ_B1(1):iZ_E1(1), &
           iZ_B1(2):iZ_E1(2), &
           iZ_B1(3):iZ_E1(3), &
           iZ_B1(4):iZ_E1(4), &
           1:nCR, &
           1:nSpecies)

    INTEGER  :: iNodeZ, iNodeE, iNodeX, iNodeZ_E
    INTEGER  :: iZ1, iZ2, iZ3, iZ4, iCR, iS, iGF, iCF
    INTEGER  :: iX_F, iZ_F, iX_K, iZ_K
    INTEGER  :: iZP_B0(4), iZP_E0(4)

    REAL(DP) :: EdgeEnergyCubed, Beta
    REAL(DP) :: uD_Loc, uI1_Loc, uI2_Loc, uI3_Loc
    REAL(DP) :: A(3,3), Lambda(3)
    REAL(DP) :: k_uu(3,3), S_uu_11, S_uu_22, S_uu_33
    REAL(DP) :: Flux_K(nCR), dFlux_K(nPR)
    REAL(DP) :: Flux_L(nCR), uPR_L(nPR)
    REAL(DP) :: Flux_R(nCR), uPR_R(nPR)
    REAL(DP) :: SUM_N, SUM_G1, SUM_G2, SUM_G3

    ! --- Permuted Phase Space Limits ---

    iZP_B0(1) = iZ_B0(2)
    iZP_E0(1) = iZ_E0(2)
    iZP_B0(2) = iZ_B0(3)
    iZP_E0(2) = iZ_E0(3)
    iZP_B0(3) = iZ_B0(4)
    iZP_E0(3) = iZ_E0(4)
    iZP_B0(4) = iZ_B0(1)
    iZP_E0(4) = iZ_E0(1)

    ASSOCIATE &
      ( xZ1 => MeshE    % Center, &
        dZ1 => MeshE    % Width, &
        dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, &
        dZ4 => MeshX(3) % Width )

    ! xZ1, dZ1..dZ4, iZ_B0, iZ_E0, iZ_B1, iZ_E1 are already mapped in
    ! ComputeIncrement_TwoMoment_Explicit; map only local iZP_B0, iZP_E0 here.
#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( iZP_B0, iZP_E0 )
#endif

    CALL InitializeIncrement_ObserverCorrections &
           ( iZ_B0, iZ_E0 )

    ! --- Calculate Weak Derivatives ---

    CALL TimersStart( Timer_Streaming_Derivatives )

    CALL ComputeWeakDerivatives_X1 &
           ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
             dV_u_dX1, dV_d_dX1, dGm_dd_dX1 )

    CALL ComputeWeakDerivatives_X2 &
           ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
             dV_u_dX2, dV_d_dX2, dGm_dd_dX2 )

    CALL ComputeWeakDerivatives_X3 &
           ( iX_B0, iX_E0, iX_B1, iX_E1, GX, U_F, &
             dV_u_dX3, dV_d_dX3, dGm_dd_dX3 )

    CALL TimersStop( Timer_Streaming_Derivatives )

    ! --- Permute Geometry Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( Obs_uGF_K, GX, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iGF = 1, nGF
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX

        Obs_uGF_K(iNodeX,iZ2,iZ3,iZ4,iGF) = GX(iNodeX,iZ2,iZ3,iZ4,iGF)

      END DO

    END DO
    END DO
    END DO
    END DO

    ! --- Permute Fluid Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(5) &
    !$ACC PRESENT( Obs_uCF_K, U_F, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(5)
#endif
    DO iCF = 1, nCF
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX

        Obs_uCF_K(iNodeX,iZ2,iZ3,iZ4,iCF) = U_F(iNodeX,iZ2,iZ3,iZ4,iCF)

      END DO

    END DO
    END DO
    END DO
    END DO

    ! --- Permute Radiation Fields ---

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( Obs_uCR_K, U_R, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iCR = 1, nCR
    DO iZ1 = iZ_B0(1)-1, iZ_E0(1)+1
    DO iS  = 1, nSpecies
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeZ = 1, nDOFZ

        Obs_uCR_K(iNodeZ,iZ2,iZ3,iZ4,iS,iZ1,iCR) &
          = U_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    ! --- Compute Primitive Fluid ---

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined( THORNADO_OACC )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRESENT( uV1_K, uV2_K, uV3_K, Obs_uFD_K, Obs_uS1_K, Obs_uS2_K, Obs_uS3_K, &
    !$ACC          Obs_Gm_dd_11_K, Obs_Gm_dd_22_K, Obs_Gm_dd_33_K )
#elif defined( THORNADO_OMP )
    !$OMP PARALLEL DO
#endif
    DO iX_K = 1, nNodesX_K

      uV1_K(iX_K) = Obs_uS1_K(iX_K) / ( Obs_Gm_dd_11_K(iX_K) * Obs_uFD_K(iX_K) )
      uV2_K(iX_K) = Obs_uS2_K(iX_K) / ( Obs_Gm_dd_22_K(iX_K) * Obs_uFD_K(iX_K) )
      uV3_K(iX_K) = Obs_uS3_K(iX_K) / ( Obs_Gm_dd_33_K(iX_K) * Obs_uFD_K(iX_K) )

    END DO

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Interpolate Radiation Fields ---

    DO iCR = 1, nCR

      ! --- Interpolate Left State ---

      IF ( ObsActiveSlot == 1 ) THEN
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_E, nE_Z, nDOFZ, One, L_E_Up, nDOF_E, &
                 Obs_uCR_K_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)-1,iCR), nDOFZ, Zero, &
                 Obs_uCR_L_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ,iCR), nDOF_E )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_E, nE_Z, nDOFZ, One, L_E_Dn, nDOF_E, &
                 Obs_uCR_K_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ,iCR), nDOFZ, Zero, &
                 Obs_uCR_R_S1(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ,iCR), nDOF_E )
      ELSE
        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_E, nE_Z, nDOFZ, One, L_E_Up, nDOF_E, &
                 Obs_uCR_K_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)-1,iCR), nDOFZ, Zero, &
                 Obs_uCR_L_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ,iCR), nDOF_E )

        ! --- Interpolate Right State ---

        CALL MatrixMatrixMultiply &
               ( 'N', 'N', nDOF_E, nE_Z, nDOFZ, One, L_E_Dn, nDOF_E, &
                 Obs_uCR_K_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ,iCR), nDOFZ, Zero, &
                 Obs_uCR_R_S2(1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ,iCR), nDOF_E )
      END IF

    END DO

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Eigenvalues ---

    CALL TimersStart( Timer_Streaming_Eigenvalues )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4) &
    !$OMP PRIVATE( A, Lambda )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4) &
    !$ACC PRIVATE( A, Lambda ) &
    !$ACC PRESENT( dV_u_dX1, dV_u_dX2, dV_u_dX3, Alpha, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(4) &
    !$OMP PRIVATE( A, Lambda )
#endif
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)

      DO iNodeX = 1, nDOFX

        ! --- Quadratic Form Matrix ---

        A(:,1) = Half * [ Two * dV_u_dX1(iNodeX,1,iZ2,iZ3,iZ4), &
                                dV_u_dX2(iNodeX,1,iZ2,iZ3,iZ4)  &
                              + dV_u_dX1(iNodeX,2,iZ2,iZ3,iZ4), &
                                dV_u_dX3(iNodeX,1,iZ2,iZ3,iZ4)  &
                              + dV_u_dX1(iNodeX,3,iZ2,iZ3,iZ4) ]
        A(:,2) = Half * [       dV_u_dX1(iNodeX,2,iZ2,iZ3,iZ4)  &
                              + dV_u_dX2(iNodeX,1,iZ2,iZ3,iZ4), &
                          Two * dV_u_dX2(iNodeX,2,iZ2,iZ3,iZ4), &
                                dV_u_dX3(iNodeX,2,iZ2,iZ3,iZ4)  &
                              + dV_u_dX2(iNodeX,3,iZ2,iZ3,iZ4) ]
        A(:,3) = Half * [       dV_u_dX1(iNodeX,3,iZ2,iZ3,iZ4)  &
                              + dV_u_dX3(iNodeX,1,iZ2,iZ3,iZ4), &
                                dV_u_dX2(iNodeX,3,iZ2,iZ3,iZ4)  &
                              + dV_u_dX3(iNodeX,2,iZ2,iZ3,iZ4), &
                          Two * dV_u_dX3(iNodeX,3,iZ2,iZ3,iZ4) ]

        CALL EigenvaluesSymmetric3( A, Lambda )

        Alpha(iNodeX,iZ2,iZ3,iZ4) = MAXVAL( ABS( Lambda ) )

      END DO

    END DO
    END DO
    END DO

    CALL TimersStop( Timer_Streaming_Eigenvalues )

    CALL TimersStart( Timer_Streaming_PrimitiveTwoMoment )

    ! --- Left State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( Obs_uN_L, Obs_uG1_L, Obs_uG2_L, Obs_uG3_L, &
             Obs_uD_L, Obs_uI1_L, Obs_uI2_L, Obs_uI3_L, &
             uV1_K, uV2_K, uV3_K, &
             Obs_Gm_dd_11_K, Obs_Gm_dd_22_K, Obs_Gm_dd_33_K, &
             Obs_PositionIndexZ_F, Obs_nIterations_L )

    ! --- Right State Primitive ---

    CALL ComputePrimitive_TwoMoment &
           ( Obs_uN_R, Obs_uG1_R, Obs_uG2_R, Obs_uG3_R, &
             Obs_uD_R, Obs_uI1_R, Obs_uI2_R, Obs_uI3_R, &
             uV1_K, uV2_K, uV3_K, &
             Obs_Gm_dd_11_K, Obs_Gm_dd_22_K, Obs_Gm_dd_33_K, &
             Obs_PositionIndexZ_F, Obs_nIterations_R )

    CALL TimersStop( Timer_Streaming_PrimitiveTwoMoment )

    ! --- Numerical Flux ---

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_F, iNodeZ_E, iZ1, iZ2, iZ3, iZ4, iS, uPR_L, uPR_R, &
    !$OMP          Flux_L, Flux_R, EdgeEnergyCubed )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_F, iNodeZ_E, iZ1, iZ2, iZ3, iZ4, iS, uPR_L, uPR_R, &
    !$ACC          Flux_L, Flux_R, EdgeEnergyCubed ) &
    !$ACC PRESENT( dV_u_dX1, dV_u_dX2, dV_u_dX3, uV1_K, uV2_K, uV3_K, &
    !$ACC          dGm_dd_dX1, dGm_dd_dX2, dGm_dd_dX3, &
    !$ACC          Obs_Gm_dd_11_K, Obs_Gm_dd_22_K, Obs_Gm_dd_33_K, &
    !$ACC          Obs_uD_L, Obs_uI1_L, Obs_uI2_L, Obs_uI3_L, &
    !$ACC          Obs_uD_R, Obs_uI1_R, Obs_uI2_R, Obs_uI3_R, &
    !$ACC          Obs_NumericalFlux, Obs_NumericalFlux2, Obs_SqrtGm_K, &
    !$ACC          Weights_E, xZ1, dZ2, dZ3, dZ4, &
    !$ACC          Alpha, Obs_PositionIndexZ_F, Obs_IndexTableZ_F )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_F, iNodeZ_E, iZ1, iZ2, iZ3, iZ4, iS, uPR_L, uPR_R, &
    !$OMP          Flux_L, Flux_R, EdgeEnergyCubed )
#endif
    DO iZ_F = 1, nNodesZ_E

      iX_F = Obs_PositionIndexZ_F(iZ_F)

      iNodeZ_E  = Obs_IndexTableZ_F(2,iZ_F) ! = iNodeX
      iZ2       = Obs_IndexTableZ_F(3,iZ_F)
      iZ3       = Obs_IndexTableZ_F(4,iZ_F)
      iZ4       = Obs_IndexTableZ_F(5,iZ_F)
      iS        = Obs_IndexTableZ_F(6,iZ_F)
      iZ1       = Obs_IndexTableZ_F(7,iZ_F)

      ! --- Left State Flux ---

      Flux_L &
        = Flux_E( Obs_uD_L (iZ_F), Obs_uI1_L(iZ_F), Obs_uI2_L(iZ_F), Obs_uI3_L(iZ_F), &
                  uV1_K(iX_F), uV2_K(iX_F), uV3_K(iX_F), &
                  dV_u_dX1(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dV_u_dX1(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dV_u_dX1(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  Obs_Gm_dd_11_K(iX_F), Obs_Gm_dd_22_K(iX_F), Obs_Gm_dd_33_K(iX_F), &
                  dGm_dd_dX1(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX1(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX1(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeZ_E,3,iZ2,iZ3,iZ4) )

      uPR_L = [ Obs_uD_L(iZ_F), Obs_uI1_L(iZ_F), Obs_uI2_L(iZ_F), Obs_uI3_L(iZ_F) ]

      ! --- Right State Flux ---

      Flux_R &
        = Flux_E( Obs_uD_R (iZ_F), Obs_uI1_R(iZ_F), Obs_uI2_R(iZ_F), Obs_uI3_R(iZ_F), &
                  uV1_K(iX_F), uV2_K(iX_F), uV3_K(iX_F), &
                  dV_u_dX1(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dV_u_dX1(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dV_u_dX1(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  Obs_Gm_dd_11_K(iX_F), Obs_Gm_dd_22_K(iX_F), Obs_Gm_dd_33_K(iX_F), &
                  dGm_dd_dX1(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX1(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX1(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeZ_E,3,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeZ_E,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeZ_E,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeZ_E,3,iZ2,iZ3,iZ4) )

      uPR_R = [ Obs_uD_R(iZ_F), Obs_uI1_R(iZ_F), Obs_uI2_R(iZ_F), Obs_uI3_R(iZ_F) ]

      ! --- Numerical Flux (Local Lax-Friedrichs) ---

      EdgeEnergyCubed = ( xZ1(iZ1) - Half * dZ1(iZ1) )**3

      DO iCR = 1, nCR

        Obs_NumericalFlux(iNodeZ_E,iCR,iZ2,iZ3,iZ4,iS,iZ1) &
          = NumericalFlux_LLF &
              ( uPR_L(iCR), uPR_R(iCR), Flux_L(iCR), Flux_R(iCR), &
                Alpha(iNodeZ_E,iZ2,iZ3,iZ4) )

        Obs_NumericalFlux(iNodeZ_E,iCR,iZ2,iZ3,iZ4,iS,iZ1) &
          = dZ2(iZ2) * dZ3(iZ3) * dZ4(iZ4) &
              * Weights_E(iNodeZ_E) * EdgeEnergyCubed &
              * Obs_SqrtGm_K(iX_F) &
              * Obs_NumericalFlux(iNodeZ_E,iCR,iZ2,iZ3,iZ4,iS,iZ1)

      END DO

      ! --- Energy and Momentum Fluxes for Conservation Tally ---

      EdgeEnergyCubed = ( xZ1(iZ1) - Half * dZ1(iZ1) )

      ! --- Energy ---

      Obs_NumericalFlux2(iNodeZ_E,iCR_N,iZ2,iZ3,iZ4,iS,iZ1) &
        = EdgeEnergyCubed &
            * ( Obs_NumericalFlux(iNodeZ_E,iCR_N,iZ2,iZ3,iZ4,iS,iZ1) &
                + uV1_K(iX_F) &
                    * Obs_NumericalFlux(iNodeZ_E,iCR_G1,iZ2,iZ3,iZ4,iS,iZ1) &
                + uV2_K(iX_F) &
                    * Obs_NumericalFlux(iNodeZ_E,iCR_G2,iZ2,iZ3,iZ4,iS,iZ1) &
                + uV3_K(iX_F) &
                    * Obs_NumericalFlux(iNodeZ_E,iCR_G3,iZ2,iZ3,iZ4,iS,iZ1) )

      ! --- Momentum 1 ---

      Obs_NumericalFlux2(iNodeZ_E,iCR_G1,iZ2,iZ3,iZ4,iS,iZ1) &
        = EdgeEnergyCubed &
            * ( Obs_NumericalFlux(iNodeZ_E,iCR_G1,iZ2,iZ3,iZ4,iS,iZ1) &
                + Obs_Gm_dd_11_K(iX_F) * uV1_K(iX_F) &
                    * Obs_NumericalFlux(iNodeZ_E,iCR_N,iZ2,iZ3,iZ4,iS,iZ1) )

      ! --- Momentum 2 ---

      Obs_NumericalFlux2(iNodeZ_E,iCR_G2,iZ2,iZ3,iZ4,iS,iZ1) &
        = EdgeEnergyCubed &
            * ( Obs_NumericalFlux(iNodeZ_E,iCR_G2,iZ2,iZ3,iZ4,iS,iZ1) &
                + Obs_Gm_dd_22_K(iX_F) * uV2_K(iX_F) &
                    * Obs_NumericalFlux(iNodeZ_E,iCR_N,iZ2,iZ3,iZ4,iS,iZ1) )

      ! --- Momentum 3 ---

      Obs_NumericalFlux2(iNodeZ_E,iCR_G3,iZ2,iZ3,iZ4,iS,iZ1) &
        = EdgeEnergyCubed &
            * ( Obs_NumericalFlux(iNodeZ_E,iCR_G3,iZ2,iZ3,iZ4,iS,iZ1) &
                + Obs_Gm_dd_33_K(iX_F) * uV3_K(iX_F) &
                    * Obs_NumericalFlux(iNodeZ_E,iCR_N,iZ2,iZ3,iZ4,iS,iZ1) )

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Surface Contributions ---

    ! --- Contributions from Left Face ---

    IF ( ObsActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_E, + One, L_E_Dn, nDOF_E, &
               Obs_NumericalFlux_S1(1,1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ), &
               nDOF_E, Zero, Obs_dU_Z_S1, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_E, - One, L_E_Up, nDOF_E, &
               Obs_NumericalFlux_S1(1,1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)+1), &
               nDOF_E, One,  Obs_dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_E, + One, L_E_Dn, nDOF_E, &
               Obs_NumericalFlux_S2(1,1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)  ), &
               nDOF_E, Zero, Obs_dU_Z_S2, nDOFZ )

      ! --- Contribution from Right Face ---

      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOF_E, - One, L_E_Up, nDOF_E, &
               Obs_NumericalFlux_S2(1,1,iZ_B0(2),iZ_B0(3),iZ_B0(4),1,iZ_B0(1)+1), &
               nDOF_E, One,  Obs_dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

    ! --- Off-Grid Fluxes for Conservation Tally ---

    CALL ComputeOffGridFlux( iZP_B0, iZP_E0, nDOF_E, Obs_NumericalFlux, Obs_NumericalFlux2 )

    !--------------------
    ! --- Volume Term ---
    !--------------------

    CALL TimersStart( Timer_Streaming_NumericalFlux )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( iX_K, iNodeE, iNodeX, iNodeZ, iZ1, iZ2, iZ3, iZ4, iS, &
    !$OMP          uD_Loc, uI1_Loc, uI2_Loc, uI3_Loc, &
    !$OMP          Flux_K, Beta, dFlux_K, k_uu, S_uu_11, S_uu_22, S_uu_33 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX_K, iNodeE, iNodeX, iNodeZ, iZ1, iZ2, iZ3, iZ4, iS, &
    !$ACC          uD_Loc, uI1_Loc, uI2_Loc, uI3_Loc, &
    !$ACC          Flux_K, Beta, dFlux_K, k_uu, S_uu_11, S_uu_22, S_uu_33 ) &
    !$ACC PRESENT( dV_u_dX1, dV_u_dX2, dV_u_dX3, uV1_K, uV2_K, uV3_K, &
    !$ACC          dV_d_dX1, dV_d_dX2, dV_d_dX3, &
    !$ACC          dGm_dd_dX1, dGm_dd_dX2, dGm_dd_dX3, &
    !$ACC          Obs_Gm_dd_11_K, Obs_Gm_dd_22_K, Obs_Gm_dd_33_K, &
    !$ACC          uPR_Vol, &
    !$ACC          Obs_Flux_q, Obs_dU_Z, GE, Obs_SqrtGm_K, Weights_q, dZ1, dZ2, dZ3, dZ4, &
    !$ACC          Obs_PositionIndexZ_K, Obs_IndexTableZ_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX_K, iNodeE, iNodeX, iNodeZ, iZ1, iZ2, iZ3, iZ4, iS, &
    !$OMP          uD_Loc, uI1_Loc, uI2_Loc, uI3_Loc, &
    !$OMP          Flux_K, Beta, dFlux_K, k_uu, S_uu_11, S_uu_22, S_uu_33 )
#endif
    DO iZ_K = 1, nNodesZ_K

      iX_K = Obs_PositionIndexZ_K(iZ_K)

      iNodeE = Obs_IndexTableZ_K(1,iZ_K)
      iNodeX = Obs_IndexTableZ_K(2,iZ_K)
      iZ2    = Obs_IndexTableZ_K(3,iZ_K)
      iZ3    = Obs_IndexTableZ_K(4,iZ_K)
      iZ4    = Obs_IndexTableZ_K(5,iZ_K)
      iS     = Obs_IndexTableZ_K(6,iZ_K)
      iZ1    = Obs_IndexTableZ_K(7,iZ_K)

      iNodeZ = iNodeE + ( iNodeX - 1 ) * nDOFE

      uD_Loc  = uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_D )
      uI1_Loc = uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I1)
      uI2_Loc = uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I2)
      uI3_Loc = uPR_Vol(iNodeZ,iZ1,iZ2,iZ3,iZ4,iS,iPR_I3)

      Flux_K &
        = Flux_E( uD_Loc, uI1_Loc, uI2_Loc, uI3_Loc, &
                  uV1_K(iX_K), uV2_K(iX_K), uV3_K(iX_K), &
                  dV_u_dX1(iNodeX,1,iZ2,iZ3,iZ4), &
                  dV_u_dX1(iNodeX,2,iZ2,iZ3,iZ4), &
                  dV_u_dX1(iNodeX,3,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeX,1,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeX,2,iZ2,iZ3,iZ4), &
                  dV_u_dX2(iNodeX,3,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeX,1,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeX,2,iZ2,iZ3,iZ4), &
                  dV_u_dX3(iNodeX,3,iZ2,iZ3,iZ4), &
                  Obs_Gm_dd_11_K(iX_K), Obs_Gm_dd_22_K(iX_K), Obs_Gm_dd_33_K(iX_K), &
                  dGm_dd_dX1(iNodeX,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX1(iNodeX,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX1(iNodeX,3,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeX,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeX,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX2(iNodeX,3,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeX,1,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeX,2,iZ2,iZ3,iZ4), &
                  dGm_dd_dX3(iNodeX,3,iZ2,iZ3,iZ4) )

      DO iCR = 1, nCR

        Obs_Flux_q(iNodeZ,iCR,iZ2,iZ3,iZ4,iS,iZ1) &
          = dZ2(iZ2) * dZ3(iZ3) * dZ4(iZ4)  &
              * Weights_q(iNodeZ) * GE(iNodeE,iZ1,iGE_Ep3) &
              * Obs_SqrtGm_K(iX_K) &
              * Flux_K(iCR)

      END DO

      ! --- Volume Sources (Number Flux Equation Only; fused to reuse Flux_K) ---

      CALL ComputeEddingtonTensorComponents_uu &
             ( uD_Loc, uI1_Loc, uI2_Loc, uI3_Loc, &
               Obs_Gm_dd_11_K(iX_K), Obs_Gm_dd_22_K(iX_K), Obs_Gm_dd_33_K(iX_K), &
               k_uu )

      S_uu_11 = Half * k_uu(1,1) * uD_Loc + uI1_Loc * uV1_K(iX_K)
      S_uu_22 = Half * k_uu(2,2) * uD_Loc + uI2_Loc * uV2_K(iX_K)
      S_uu_33 = Half * k_uu(3,3) * uD_Loc + uI3_Loc * uV3_K(iX_K)

      dFlux_K(iCR_G1) &
        = + uI1_Loc * dV_d_dX1(iNodeX,1,iZ2,iZ3,iZ4) &
          + uI2_Loc * dV_d_dX2(iNodeX,1,iZ2,iZ3,iZ4) &
          + uI3_Loc * dV_d_dX3(iNodeX,1,iZ2,iZ3,iZ4) &
          - S_uu_11 * dGm_dd_dX1(iNodeX,1,iZ2,iZ3,iZ4) &
          - S_uu_22 * dGm_dd_dX1(iNodeX,2,iZ2,iZ3,iZ4) &
          - S_uu_33 * dGm_dd_dX1(iNodeX,3,iZ2,iZ3,iZ4)

      dFlux_K(iCR_G2) &
        = + uI1_Loc * dV_d_dX1(iNodeX,2,iZ2,iZ3,iZ4) &
          + uI2_Loc * dV_d_dX2(iNodeX,2,iZ2,iZ3,iZ4) &
          + uI3_Loc * dV_d_dX3(iNodeX,2,iZ2,iZ3,iZ4) &
          - S_uu_11 * dGm_dd_dX2(iNodeX,1,iZ2,iZ3,iZ4) &
          - S_uu_22 * dGm_dd_dX2(iNodeX,2,iZ2,iZ3,iZ4) &
          - S_uu_33 * dGm_dd_dX2(iNodeX,3,iZ2,iZ3,iZ4)

      dFlux_K(iCR_G3) &
        = + uI1_Loc * dV_d_dX1(iNodeX,3,iZ2,iZ3,iZ4) &
          + uI2_Loc * dV_d_dX2(iNodeX,3,iZ2,iZ3,iZ4) &
          + uI3_Loc * dV_d_dX3(iNodeX,3,iZ2,iZ3,iZ4) &
          - S_uu_11 * dGm_dd_dX3(iNodeX,1,iZ2,iZ3,iZ4) &
          - S_uu_22 * dGm_dd_dX3(iNodeX,2,iZ2,iZ3,iZ4) &
          - S_uu_33 * dGm_dd_dX3(iNodeX,3,iZ2,iZ3,iZ4)

      Beta &
        = dZ1(iZ1) * dZ2(iZ2) * dZ3(iZ3) * dZ4(iZ4)  &
          * Weights_q(iNodeZ) * GE(iNodeE,iZ1,iGE_Ep2) &
          * Obs_SqrtGm_K(iX_K)

      DO iCR = iCR_G1, iCR_G3

        Obs_dU_Z(iNodeZ,iCR,iZ2,iZ3,iZ4,iS,iZ1) &
          = Obs_dU_Z(iNodeZ,iCR,iZ2,iZ3,iZ4,iS,iZ1) &
            - Beta * ( Flux_K(iCR) + dFlux_K(iCR) )

      END DO

    END DO

    CALL TimersStop( Timer_Streaming_NumericalFlux )

    CALL TimersStart( Timer_Streaming_LinearAlgebra )

    ! --- Volume Contributions ---

    IF ( ObsActiveSlot == 1 ) THEN
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, One, dLdE_q, nDOFZ, &
               Obs_Flux_q_S1, nDOFZ, One, Obs_dU_Z_S1, nDOFZ )
    ELSE
      CALL MatrixMatrixMultiply &
             ( 'T', 'N', nDOFZ, nK_Z*nCR, nDOFZ, One, dLdE_q, nDOFZ, &
               Obs_Flux_q_S2, nDOFZ, One, Obs_dU_Z_S2, nDOFZ )
    END IF

    CALL TimersStop( Timer_Streaming_LinearAlgebra )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7)
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRESENT( dU_R, Obs_dU_Z, iZ_B0, iZ_E0 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7)
#endif
    DO iS  = 1, nSpecies
    DO iCR = 1, nCR
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iZ1 = iZ_B0(1), iZ_E0(1)

      DO iNodeZ = 1, nDOFZ

        dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
          = dU_R(iNodeZ,iZ1,iZ2,iZ3,iZ4,iCR,iS) &
            + Obs_dU_Z(iNodeZ,iCR,iZ2,iZ3,iZ4,iS,iZ1)

      END DO

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    CALL FinalizeIncrement_ObserverCorrections

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: iZP_B0, iZP_E0 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( iZP_B0, iZP_E0 )
#endif

    END ASSOCIATE ! dZ1, etc.

  END SUBROUTINE ComputeIncrement_ObserverCorrections


  SUBROUTINE InitializeIncrement_TwoMoment_Explicit( iZ_B0, iZ_E0, iZ_B1, iZ_E1 )

    INTEGER, INTENT(in) :: iZ_B0(4), iZ_E0(4), iZ_B1(4), iZ_E1(4)

    INTEGER :: iS, iZ4, iZ3, iZ2, iZ1, iNodeX, iNodeE, iNodeZ, iZ_V, iX_V
    INTEGER :: iSlot, kSlot
    LOGICAL :: CacheHit

    nZ         = iZ_E0 - iZ_B0 + 1           ! Number of Elements per Phase Space Dimension
    nK_X       = PRODUCT( nZ(2:4) )          ! Number of Elements in Position Space
    nK_Z       = nSpecies * nZ(1) * nK_X     ! Number of Elements in Phase Space
    nNodesX_K  = nDOFX * nK_X                ! Number of Nodes in Elements in Position Space
    nNodesZ_K  = nDOFZ * nK_Z                ! Number of Nodes in Elements in Phase Space

    nZ_E  = nZ + [1,0,0,0]                   ! Number of E  Faces per Phase Space Dimension
    nZ_X1 = nZ + [0,1,0,0]                   ! Number of X1 Faces per Phase Space Dimension
    nZ_X2 = nZ + [0,0,1,0]                   ! Number of X2 Faces per Phase Space Dimension
    nZ_X3 = nZ + [0,0,0,1]                   ! Number of X3 Faces per Phase Space Dimension

    nE_X  = PRODUCT( nZ_E (2:4) )            ! Number of E  Faces in Position Space
    nX1_X = PRODUCT( nZ_X1(2:4) )            ! Number of X1 Faces in Position Space
    nX2_X = PRODUCT( nZ_X2(2:4) )            ! Number of X2 Faces in Position Space
    nX3_X = PRODUCT( nZ_X3(2:4) )            ! Number of X3 Faces in Position Space

    nE_Z  = nSpecies * nZ_E (1) * nE_X       ! Number of E  Faces in Phase Space
    nX1_Z = nSpecies * nZ_X1(1) * nX1_X      ! Number of X1 Faces in Phase Space
    nX2_Z = nSpecies * nZ_X2(1) * nX2_X      ! Number of X2 Faces in Phase Space
    nX3_Z = nSpecies * nZ_X3(1) * nX3_X      ! Number of X3 Faces in Phase Space

    nNodesX_X1 = nDOFX_X1 * nX1_X            ! Number of Nodes on X1 Faces in Position space
    nNodesX_X2 = nDOFX_X2 * nX2_X            ! Number of Nodes on X2 Faces in Position space
    nNodesX_X3 = nDOFX_X3 * nX3_X            ! Number of Nodes on X3 Faces in Position space

    nNodesZ_E  = nDOF_E  * nE_Z              ! Number of Nodes on E  Faces in Phase space
    nNodesZ_X1 = nDOF_X1 * nX1_Z             ! Number of Nodes on X1 Faces in Phase space
    nNodesZ_X2 = nDOF_X2 * nX2_Z             ! Number of Nodes on X2 Faces in Phase space
    nNodesZ_X3 = nDOF_X3 * nX3_Z             ! Number of Nodes on X3 Faces in Phase space

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, &
        dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, &
        dZ4 => MeshX(3) % Width )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: dZ1, dZ2, dZ3, dZ4, &
    !$OMP          nZ, nZ_E, nZ_X1, nZ_X2, nZ_X3 )
#elif defined( THORNADO_OACC   )
    !$ACC ENTER DATA &
    !$ACC COPYIN( dZ1, dZ2, dZ3, dZ4, &
    !$ACC         nZ, nZ_E, nZ_X1, nZ_X2, nZ_X3 )
#endif

    END ASSOCIATE ! dZ1, etc.

    CacheHit = .FALSE.
    iSlot = 0
    DO kSlot = 1, nStreamCacheSlots
      IF ( ExpWorkspaceAllocated(kSlot) &
           .AND. ALL( ExpCached_iZ_B0(:,kSlot) == iZ_B0 ) &
           .AND. ALL( ExpCached_iZ_E0(:,kSlot) == iZ_E0 ) ) THEN
        iSlot = kSlot
        CacheHit = .TRUE.
        EXIT
      END IF
    END DO

    IF ( .NOT. CacheHit ) THEN
      DO kSlot = 1, nStreamCacheSlots
        IF ( .NOT. ExpWorkspaceAllocated(kSlot) ) THEN
          iSlot = kSlot
          EXIT
        END IF
      END DO
      IF ( iSlot == 0 ) THEN
        iSlot = ExpNextEvict
        ExpNextEvict = 3 - ExpNextEvict
      END IF

      IF ( iSlot == 1 ) THEN
        IF ( ExpWorkspaceAllocated(1) ) THEN
#if   defined( THORNADO_OMP_OL )
          !$OMP TARGET EXIT DATA &
          !$OMP MAP( release: uV1_K_S1, uV2_K_S1, uV3_K_S1, uPR_Vol_S1, uCR_Vol_S1, &
          !$OMP               uV1_Vol_S1, uV2_Vol_S1, uV3_Vol_S1, Gm11_Vol_S1, Gm22_Vol_S1, Gm33_Vol_S1, &
          !$OMP               PositionIndexZ_Vol_S1, nIterations_Vol_S1 )
#elif defined( THORNADO_OACC   )
          !$ACC EXIT DATA &
          !$ACC DELETE( uV1_K_S1, uV2_K_S1, uV3_K_S1, uPR_Vol_S1, uCR_Vol_S1, &
          !$ACC         uV1_Vol_S1, uV2_Vol_S1, uV3_Vol_S1, Gm11_Vol_S1, Gm22_Vol_S1, Gm33_Vol_S1, &
          !$ACC         PositionIndexZ_Vol_S1, nIterations_Vol_S1 )
#endif
          DEALLOCATE( uV1_K_S1, uV2_K_S1, uV3_K_S1, uPR_Vol_S1, uCR_Vol_S1, &
                      uV1_Vol_S1, uV2_Vol_S1, uV3_Vol_S1, Gm11_Vol_S1, Gm22_Vol_S1, Gm33_Vol_S1, &
                      PositionIndexZ_Vol_S1, nIterations_Vol_S1 )
        END IF
        ALLOCATE( uV1_K_S1(nNodesX_K), uV2_K_S1(nNodesX_K), uV3_K_S1(nNodesX_K) )
        ALLOCATE( uPR_Vol_S1(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,1:nPR) )
        ALLOCATE( uCR_Vol_S1(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,1:nCR) )
        ALLOCATE( uV1_Vol_S1(nNodesX_K), uV2_Vol_S1(nNodesX_K), uV3_Vol_S1(nNodesX_K) )
        ALLOCATE( Gm11_Vol_S1(nNodesX_K), Gm22_Vol_S1(nNodesX_K), Gm33_Vol_S1(nNodesX_K) )
        ALLOCATE( PositionIndexZ_Vol_S1(nNodesZ_K), nIterations_Vol_S1(nNodesZ_K) )
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET ENTER DATA &
        !$OMP MAP( alloc: uV1_K_S1, uV2_K_S1, uV3_K_S1, uPR_Vol_S1, uCR_Vol_S1, &
        !$OMP             uV1_Vol_S1, uV2_Vol_S1, uV3_Vol_S1, Gm11_Vol_S1, Gm22_Vol_S1, Gm33_Vol_S1, &
        !$OMP             PositionIndexZ_Vol_S1, nIterations_Vol_S1 )
#elif defined( THORNADO_OACC   )
        !$ACC ENTER DATA &
        !$ACC CREATE( uV1_K_S1, uV2_K_S1, uV3_K_S1, uPR_Vol_S1, uCR_Vol_S1, &
        !$ACC         uV1_Vol_S1, uV2_Vol_S1, uV3_Vol_S1, Gm11_Vol_S1, Gm22_Vol_S1, Gm33_Vol_S1, &
        !$ACC         PositionIndexZ_Vol_S1, nIterations_Vol_S1 )
#endif
      ELSE
        IF ( ExpWorkspaceAllocated(2) ) THEN
#if   defined( THORNADO_OMP_OL )
          !$OMP TARGET EXIT DATA &
          !$OMP MAP( release: uV1_K_S2, uV2_K_S2, uV3_K_S2, uPR_Vol_S2, uCR_Vol_S2, &
          !$OMP               uV1_Vol_S2, uV2_Vol_S2, uV3_Vol_S2, Gm11_Vol_S2, Gm22_Vol_S2, Gm33_Vol_S2, &
          !$OMP               PositionIndexZ_Vol_S2, nIterations_Vol_S2 )
#elif defined( THORNADO_OACC   )
          !$ACC EXIT DATA &
          !$ACC DELETE( uV1_K_S2, uV2_K_S2, uV3_K_S2, uPR_Vol_S2, uCR_Vol_S2, &
          !$ACC         uV1_Vol_S2, uV2_Vol_S2, uV3_Vol_S2, Gm11_Vol_S2, Gm22_Vol_S2, Gm33_Vol_S2, &
          !$ACC         PositionIndexZ_Vol_S2, nIterations_Vol_S2 )
#endif
          DEALLOCATE( uV1_K_S2, uV2_K_S2, uV3_K_S2, uPR_Vol_S2, uCR_Vol_S2, &
                      uV1_Vol_S2, uV2_Vol_S2, uV3_Vol_S2, Gm11_Vol_S2, Gm22_Vol_S2, Gm33_Vol_S2, &
                      PositionIndexZ_Vol_S2, nIterations_Vol_S2 )
        END IF
        ALLOCATE( uV1_K_S2(nNodesX_K), uV2_K_S2(nNodesX_K), uV3_K_S2(nNodesX_K) )
        ALLOCATE( uPR_Vol_S2(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,1:nPR) )
        ALLOCATE( uCR_Vol_S2(1:nDOFZ,iZ_B0(1):iZ_E0(1),iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,1:nCR) )
        ALLOCATE( uV1_Vol_S2(nNodesX_K), uV2_Vol_S2(nNodesX_K), uV3_Vol_S2(nNodesX_K) )
        ALLOCATE( Gm11_Vol_S2(nNodesX_K), Gm22_Vol_S2(nNodesX_K), Gm33_Vol_S2(nNodesX_K) )
        ALLOCATE( PositionIndexZ_Vol_S2(nNodesZ_K), nIterations_Vol_S2(nNodesZ_K) )
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET ENTER DATA &
        !$OMP MAP( alloc: uV1_K_S2, uV2_K_S2, uV3_K_S2, uPR_Vol_S2, uCR_Vol_S2, &
        !$OMP             uV1_Vol_S2, uV2_Vol_S2, uV3_Vol_S2, Gm11_Vol_S2, Gm22_Vol_S2, Gm33_Vol_S2, &
        !$OMP             PositionIndexZ_Vol_S2, nIterations_Vol_S2 )
#elif defined( THORNADO_OACC   )
        !$ACC ENTER DATA &
        !$ACC CREATE( uV1_K_S2, uV2_K_S2, uV3_K_S2, uPR_Vol_S2, uCR_Vol_S2, &
        !$ACC         uV1_Vol_S2, uV2_Vol_S2, uV3_Vol_S2, Gm11_Vol_S2, Gm22_Vol_S2, Gm33_Vol_S2, &
        !$ACC         PositionIndexZ_Vol_S2, nIterations_Vol_S2 )
#endif
      END IF
    END IF

    IF ( iSlot == 1 ) THEN
      uV1_K => uV1_K_S1
      uV2_K => uV2_K_S1
      uV3_K => uV3_K_S1
      uPR_Vol => uPR_Vol_S1
      uCR_Vol => uCR_Vol_S1
      uV1_Vol => uV1_Vol_S1
      uV2_Vol => uV2_Vol_S1
      uV3_Vol => uV3_Vol_S1
      Gm11_Vol => Gm11_Vol_S1
      Gm22_Vol => Gm22_Vol_S1
      Gm33_Vol => Gm33_Vol_S1
      PositionIndexZ_Vol => PositionIndexZ_Vol_S1
      nIterations_Vol => nIterations_Vol_S1
    ELSE
      uV1_K => uV1_K_S2
      uV2_K => uV2_K_S2
      uV3_K => uV3_K_S2
      uPR_Vol => uPR_Vol_S2
      uCR_Vol => uCR_Vol_S2
      uV1_Vol => uV1_Vol_S2
      uV2_Vol => uV2_Vol_S2
      uV3_Vol => uV3_Vol_S2
      Gm11_Vol => Gm11_Vol_S2
      Gm22_Vol => Gm22_Vol_S2
      Gm33_Vol => Gm33_Vol_S2
      PositionIndexZ_Vol => PositionIndexZ_Vol_S2
      nIterations_Vol => nIterations_Vol_S2
    END IF

    uD_Vol (1:nNodesZ_K) => uPR_Vol(:,:,:,:,:,:,iPR_D )
    uI1_Vol(1:nNodesZ_K) => uPR_Vol(:,:,:,:,:,:,iPR_I1)
    uI2_Vol(1:nNodesZ_K) => uPR_Vol(:,:,:,:,:,:,iPR_I2)
    uI3_Vol(1:nNodesZ_K) => uPR_Vol(:,:,:,:,:,:,iPR_I3)
    uN_Vol (1:nNodesZ_K) => uCR_Vol(:,:,:,:,:,:,iCR_N )
    uG1_Vol(1:nNodesZ_K) => uCR_Vol(:,:,:,:,:,:,iCR_G1)
    uG2_Vol(1:nNodesZ_K) => uCR_Vol(:,:,:,:,:,:,iCR_G2)
    uG3_Vol(1:nNodesZ_K) => uCR_Vol(:,:,:,:,:,:,iCR_G3)

    IF ( .NOT. CacheHit ) THEN
#if   defined( THORNADO_OMP_OL )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7) &
      !$OMP PRIVATE( iNodeZ, iZ_V, iX_V )
#elif defined( THORNADO_OACC   )
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
      !$ACC PRIVATE( iNodeZ, iZ_V, iX_V ) &
      !$ACC PRESENT( iZ_B0, iZ_E0, nZ, PositionIndexZ_Vol )
#elif defined( THORNADO_OMP    )
      !$OMP PARALLEL DO COLLAPSE(7) &
      !$OMP PRIVATE( iNodeZ, iZ_V, iX_V )
#endif
      DO iS     = 1, nSpecies
      DO iZ4    = iZ_B0(4), iZ_E0(4)
      DO iZ3    = iZ_B0(3), iZ_E0(3)
      DO iZ2    = iZ_B0(2), iZ_E0(2)
      DO iZ1    = iZ_B0(1), iZ_E0(1)
      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        iNodeZ = iNodeE + ( iNodeX - 1 ) * nDOFE

        iZ_V = iNodeZ &
               + ( iZ1 - iZ_B0(1) ) * nDOFZ &
               + ( iZ2 - iZ_B0(2) ) * nDOFZ * nZ(1) &
               + ( iZ3 - iZ_B0(3) ) * nDOFZ * nZ(1) * nZ(2) &
               + ( iZ4 - iZ_B0(4) ) * nDOFZ * nZ(1) * nZ(2) * nZ(3) &
               + ( iS  - 1        ) * nDOFZ * nZ(1) * nZ(2) * nZ(3) * nZ(4)

        iX_V = iNodeX &
               + ( iZ2 - iZ_B0(2) ) * nDOFX &
               + ( iZ3 - iZ_B0(3) ) * nDOFX * nZ(2) &
               + ( iZ4 - iZ_B0(4) ) * nDOFX * nZ(2) * nZ(3)

        PositionIndexZ_Vol(iZ_V) = iX_V

      END DO
      END DO
      END DO
      END DO
      END DO
      END DO
      END DO

      ExpWorkspaceAllocated(iSlot) = .TRUE.
      ExpCached_iZ_B0(:,iSlot)     = iZ_B0
      ExpCached_iZ_E0(:,iSlot)     = iZ_E0
    END IF

  END SUBROUTINE InitializeIncrement_TwoMoment_Explicit


  SUBROUTINE FinalizeIncrement_TwoMoment_Explicit

    ASSOCIATE &
      ( dZ1 => MeshE    % Width, &
        dZ2 => MeshX(1) % Width, &
        dZ3 => MeshX(2) % Width, &
        dZ4 => MeshX(3) % Width )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: dZ1, dZ2, dZ3, dZ4, &
    !$OMP               nZ, nZ_E, nZ_X1, nZ_X2, nZ_X3 )
#elif defined( THORNADO_OACC   )
    !$ACC EXIT DATA &
    !$ACC DELETE( dZ1, dZ2, dZ3, dZ4, &
    !$ACC         nZ, nZ_E, nZ_X1, nZ_X2, nZ_X3 )
#endif

    END ASSOCIATE ! dZ1, etc.

  END SUBROUTINE FinalizeIncrement_TwoMoment_Explicit


  SUBROUTINE InitializeIncrement_Divergence_X &
    ( iZP_B0, iZP_E0, nDOFX_X, nDOFZ_X )

    INTEGER, INTENT(in) :: iZP_B0(4), iZP_E0(4) ! Permuted limits
    INTEGER, INTENT(in) :: nDOFX_X ! nDOFX_X1, ...
    INTEGER, INTENT(in) :: nDOFZ_X ! nDOFZ_X1, ...

    INTEGER :: iZP1, iZP2, iZP3, iZP4, iS, iNodeE
    INTEGER :: iX_K, iZ_K, iNodeX, iNodeZ
    INTEGER :: iX_F, iZ_F, iNodeX_X, iNodeZ_X
    INTEGER :: nZP(4), nZP_X(4), nX_X, nX_Z, nNodesX_X, nNodesZ_X
    INTEGER :: iSlot, kSlot
    LOGICAL :: CacheHit

    nZP       = iZP_E0 - iZP_B0 + 1
    nZP_X     = nZP + [0,0,0,1]
    nX_X      = PRODUCT( nZP_X(2:4) )
    nX_Z      = nSpecies * nZP_X(1) * nX_X
    nNodesX_X = nDOFX_X * nX_X
    nNodesZ_X = nDOFZ_X * nX_Z

    CacheHit = .FALSE.
    iSlot = 0
    DO kSlot = 1, nStreamCacheSlots
      IF ( DivXWorkspaceAllocated(kSlot) &
           .AND. ALL( DivXCached_iZP_B0(:,kSlot) == iZP_B0 ) &
           .AND. ALL( DivXCached_iZP_E0(:,kSlot) == iZP_E0 ) &
           .AND. DivXCached_nDOFX_X(kSlot) == nDOFX_X &
           .AND. DivXCached_nDOFZ_X(kSlot) == nDOFZ_X ) THEN
        iSlot = kSlot
        CacheHit = .TRUE.
        EXIT
      END IF
    END DO

    IF ( .NOT. CacheHit ) THEN
      DO kSlot = 1, nStreamCacheSlots
        IF ( .NOT. DivXWorkspaceAllocated(kSlot) ) THEN
          iSlot = kSlot
          EXIT
        END IF
      END DO
      IF ( iSlot == 0 ) THEN
        iSlot = DivXNextEvict
        DivXNextEvict = 3 - DivXNextEvict
      END IF

      IF ( iSlot == 1 ) THEN
        IF ( DivXWorkspaceAllocated(1) ) THEN
#if defined( THORNADO_OMP_OL )
          !$OMP TARGET EXIT DATA &
          !$OMP MAP( release: PositionIndexZ_F_S1, PositionIndexZ_K_S1, &
          !$OMP               IndexTableZ_F_S1, IndexTableZ_K_S1, &
          !$OMP               uGF_K_S1, uGF_F_S1, uCF_K_S1, uCF_L_S1, uCF_R_S1, &
          !$OMP               uCR_K_S1, uCR_L_S1, uCR_R_S1, &
          !$OMP               uV1_F_S1, uV2_F_S1, uV3_F_S1, &
          !$OMP               uD_L_S1, uI1_L_S1, uI2_L_S1, uI3_L_S1, &
          !$OMP               uD_R_S1, uI1_R_S1, uI2_R_S1, uI3_R_S1, &
          !$OMP               NumericalFlux_S1, NumericalFlux2_S1, Flux_q_S1, dU_Z_S1, &
          !$OMP               nIterations_L_S1, nIterations_R_S1 )
#elif defined( THORNADO_OACC   )
          !$ACC EXIT DATA &
          !$ACC DELETE( PositionIndexZ_F_S1, PositionIndexZ_K_S1, &
          !$ACC         IndexTableZ_F_S1, IndexTableZ_K_S1, &
          !$ACC         uGF_K_S1, uGF_F_S1, uCF_K_S1, uCF_L_S1, uCF_R_S1, &
          !$ACC         uCR_K_S1, uCR_L_S1, uCR_R_S1, &
          !$ACC         uV1_F_S1, uV2_F_S1, uV3_F_S1, &
          !$ACC         uD_L_S1, uI1_L_S1, uI2_L_S1, uI3_L_S1, &
          !$ACC         uD_R_S1, uI1_R_S1, uI2_R_S1, uI3_R_S1, &
          !$ACC         NumericalFlux_S1, NumericalFlux2_S1, Flux_q_S1, dU_Z_S1, &
          !$ACC         nIterations_L_S1, nIterations_R_S1 )
#endif
          DEALLOCATE( PositionIndexZ_F_S1, PositionIndexZ_K_S1, IndexTableZ_F_S1, IndexTableZ_K_S1, &
                      uGF_K_S1, uGF_F_S1, uCF_K_S1, uCF_L_S1, uCF_R_S1, &
                      uCR_K_S1, uCR_L_S1, uCR_R_S1, &
                      uD_L_S1, uI1_L_S1, uI2_L_S1, uI3_L_S1, &
                      uD_R_S1, uI1_R_S1, uI2_R_S1, uI3_R_S1, &
                      uV1_F_S1, uV2_F_S1, uV3_F_S1, &
                      NumericalFlux_S1, NumericalFlux2_S1, Flux_q_S1, dU_Z_S1, &
                      nIterations_L_S1, nIterations_R_S1 )
        END IF
        ALLOCATE( uGF_K_S1(1:nDOFX,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4)-1:iZP_E0(4)+1,1:nGF) )
        ALLOCATE( uGF_F_S1(1:nDOFX_X,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4):iZP_E0(4)+1,1:nGF) )
        ALLOCATE( uCF_K_S1(1:nDOFX,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4)-1:iZP_E0(4)+1,1:nCF) )
        ALLOCATE( uCF_L_S1(1:nDOFX_X,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4):iZP_E0(4)+1,1:nCF) )
        ALLOCATE( uCF_R_S1(1:nDOFX_X,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4):iZP_E0(4)+1,1:nCF) )
        ALLOCATE( uCR_K_S1(1:nDOFZ,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),1:nSpecies,iZP_B0(4)-1:iZP_E0(4)+1,1:nCR) )
        ALLOCATE( uCR_L_S1(1:nDOFZ_X,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),1:nSpecies,iZP_B0(4):iZP_E0(4)+1,1:nCR) )
        ALLOCATE( uCR_R_S1(1:nDOFZ_X,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),1:nSpecies,iZP_B0(4):iZP_E0(4)+1,1:nCR) )
        ALLOCATE( uD_L_S1(nNodesZ_X), uI1_L_S1(nNodesZ_X), uI2_L_S1(nNodesZ_X), uI3_L_S1(nNodesZ_X) )
        ALLOCATE( uD_R_S1(nNodesZ_X), uI1_R_S1(nNodesZ_X), uI2_R_S1(nNodesZ_X), uI3_R_S1(nNodesZ_X) )
        ALLOCATE( uV1_F_S1(nNodesX_X), uV2_F_S1(nNodesX_X), uV3_F_S1(nNodesX_X) )
        ALLOCATE( NumericalFlux_S1(nDOFZ_X,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)+1) )
        ALLOCATE( NumericalFlux2_S1(nDOFZ_X,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)+1) )
        ALLOCATE( Flux_q_S1(nDOFZ,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)) )
        ALLOCATE( dU_Z_S1(nDOFZ,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)) )
        ALLOCATE( nIterations_L_S1(nNodesZ_X), nIterations_R_S1(nNodesZ_X) )
        ALLOCATE( PositionIndexZ_F_S1(nNodesZ_X), PositionIndexZ_K_S1(nNodesZ_K) )
        ALLOCATE( IndexTableZ_F_S1(7,nNodesZ_X), IndexTableZ_K_S1(7,nNodesZ_K) )
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET ENTER DATA &
        !$OMP MAP( alloc: PositionIndexZ_F_S1, PositionIndexZ_K_S1, &
        !$OMP             IndexTableZ_F_S1, IndexTableZ_K_S1, &
        !$OMP             uGF_K_S1, uGF_F_S1, uCF_K_S1, uCF_L_S1, uCF_R_S1, &
        !$OMP             uCR_K_S1, uCR_L_S1, uCR_R_S1, &
        !$OMP             uV1_F_S1, uV2_F_S1, uV3_F_S1, &
        !$OMP             uD_L_S1, uI1_L_S1, uI2_L_S1, uI3_L_S1, &
        !$OMP             uD_R_S1, uI1_R_S1, uI2_R_S1, uI3_R_S1, &
        !$OMP             NumericalFlux_S1, NumericalFlux2_S1, Flux_q_S1, dU_Z_S1, &
        !$OMP             nIterations_L_S1, nIterations_R_S1 )
#elif defined( THORNADO_OACC   )
        !$ACC ENTER DATA &
        !$ACC CREATE( PositionIndexZ_F_S1, PositionIndexZ_K_S1, &
        !$ACC         IndexTableZ_F_S1, IndexTableZ_K_S1, &
        !$ACC         uGF_K_S1, uGF_F_S1, uCF_K_S1, uCF_L_S1, uCF_R_S1, &
        !$ACC         uCR_K_S1, uCR_L_S1, uCR_R_S1, &
        !$ACC         uV1_F_S1, uV2_F_S1, uV3_F_S1, &
        !$ACC         uD_L_S1, uI1_L_S1, uI2_L_S1, uI3_L_S1, &
        !$ACC         uD_R_S1, uI1_R_S1, uI2_R_S1, uI3_R_S1, &
        !$ACC         NumericalFlux_S1, NumericalFlux2_S1, Flux_q_S1, dU_Z_S1, &
        !$ACC         nIterations_L_S1, nIterations_R_S1 )
#endif
      ELSE
        IF ( DivXWorkspaceAllocated(2) ) THEN
#if defined( THORNADO_OMP_OL )
          !$OMP TARGET EXIT DATA &
          !$OMP MAP( release: PositionIndexZ_F_S2, PositionIndexZ_K_S2, &
          !$OMP               IndexTableZ_F_S2, IndexTableZ_K_S2, &
          !$OMP               uGF_K_S2, uGF_F_S2, uCF_K_S2, uCF_L_S2, uCF_R_S2, &
          !$OMP               uCR_K_S2, uCR_L_S2, uCR_R_S2, &
          !$OMP               uV1_F_S2, uV2_F_S2, uV3_F_S2, &
          !$OMP               uD_L_S2, uI1_L_S2, uI2_L_S2, uI3_L_S2, &
          !$OMP               uD_R_S2, uI1_R_S2, uI2_R_S2, uI3_R_S2, &
          !$OMP               NumericalFlux_S2, NumericalFlux2_S2, Flux_q_S2, dU_Z_S2, &
          !$OMP               nIterations_L_S2, nIterations_R_S2 )
#elif defined( THORNADO_OACC   )
          !$ACC EXIT DATA &
          !$ACC DELETE( PositionIndexZ_F_S2, PositionIndexZ_K_S2, &
          !$ACC         IndexTableZ_F_S2, IndexTableZ_K_S2, &
          !$ACC         uGF_K_S2, uGF_F_S2, uCF_K_S2, uCF_L_S2, uCF_R_S2, &
          !$ACC         uCR_K_S2, uCR_L_S2, uCR_R_S2, &
          !$ACC         uV1_F_S2, uV2_F_S2, uV3_F_S2, &
          !$ACC         uD_L_S2, uI1_L_S2, uI2_L_S2, uI3_L_S2, &
          !$ACC         uD_R_S2, uI1_R_S2, uI2_R_S2, uI3_R_S2, &
          !$ACC         NumericalFlux_S2, NumericalFlux2_S2, Flux_q_S2, dU_Z_S2, &
          !$ACC         nIterations_L_S2, nIterations_R_S2 )
#endif
          DEALLOCATE( PositionIndexZ_F_S2, PositionIndexZ_K_S2, IndexTableZ_F_S2, IndexTableZ_K_S2, &
                      uGF_K_S2, uGF_F_S2, uCF_K_S2, uCF_L_S2, uCF_R_S2, &
                      uCR_K_S2, uCR_L_S2, uCR_R_S2, &
                      uD_L_S2, uI1_L_S2, uI2_L_S2, uI3_L_S2, &
                      uD_R_S2, uI1_R_S2, uI2_R_S2, uI3_R_S2, &
                      uV1_F_S2, uV2_F_S2, uV3_F_S2, &
                      NumericalFlux_S2, NumericalFlux2_S2, Flux_q_S2, dU_Z_S2, &
                      nIterations_L_S2, nIterations_R_S2 )
        END IF
        ALLOCATE( uGF_K_S2(1:nDOFX,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4)-1:iZP_E0(4)+1,1:nGF) )
        ALLOCATE( uGF_F_S2(1:nDOFX_X,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4):iZP_E0(4)+1,1:nGF) )
        ALLOCATE( uCF_K_S2(1:nDOFX,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4)-1:iZP_E0(4)+1,1:nCF) )
        ALLOCATE( uCF_L_S2(1:nDOFX_X,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4):iZP_E0(4)+1,1:nCF) )
        ALLOCATE( uCF_R_S2(1:nDOFX_X,iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),iZP_B0(4):iZP_E0(4)+1,1:nCF) )
        ALLOCATE( uCR_K_S2(1:nDOFZ,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),1:nSpecies,iZP_B0(4)-1:iZP_E0(4)+1,1:nCR) )
        ALLOCATE( uCR_L_S2(1:nDOFZ_X,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),1:nSpecies,iZP_B0(4):iZP_E0(4)+1,1:nCR) )
        ALLOCATE( uCR_R_S2(1:nDOFZ_X,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),1:nSpecies,iZP_B0(4):iZP_E0(4)+1,1:nCR) )
        ALLOCATE( uD_L_S2(nNodesZ_X), uI1_L_S2(nNodesZ_X), uI2_L_S2(nNodesZ_X), uI3_L_S2(nNodesZ_X) )
        ALLOCATE( uD_R_S2(nNodesZ_X), uI1_R_S2(nNodesZ_X), uI2_R_S2(nNodesZ_X), uI3_R_S2(nNodesZ_X) )
        ALLOCATE( uV1_F_S2(nNodesX_X), uV2_F_S2(nNodesX_X), uV3_F_S2(nNodesX_X) )
        ALLOCATE( NumericalFlux_S2(nDOFZ_X,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)+1) )
        ALLOCATE( NumericalFlux2_S2(nDOFZ_X,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)+1) )
        ALLOCATE( Flux_q_S2(nDOFZ,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)) )
        ALLOCATE( dU_Z_S2(nDOFZ,nCR,iZP_B0(1):iZP_E0(1),iZP_B0(2):iZP_E0(2),iZP_B0(3):iZP_E0(3),nSpecies,iZP_B0(4):iZP_E0(4)) )
        ALLOCATE( nIterations_L_S2(nNodesZ_X), nIterations_R_S2(nNodesZ_X) )
        ALLOCATE( PositionIndexZ_F_S2(nNodesZ_X), PositionIndexZ_K_S2(nNodesZ_K) )
        ALLOCATE( IndexTableZ_F_S2(7,nNodesZ_X), IndexTableZ_K_S2(7,nNodesZ_K) )
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET ENTER DATA &
        !$OMP MAP( alloc: PositionIndexZ_F_S2, PositionIndexZ_K_S2, &
        !$OMP             IndexTableZ_F_S2, IndexTableZ_K_S2, &
        !$OMP             uGF_K_S2, uGF_F_S2, uCF_K_S2, uCF_L_S2, uCF_R_S2, &
        !$OMP             uCR_K_S2, uCR_L_S2, uCR_R_S2, &
        !$OMP             uV1_F_S2, uV2_F_S2, uV3_F_S2, &
        !$OMP             uD_L_S2, uI1_L_S2, uI2_L_S2, uI3_L_S2, &
        !$OMP             uD_R_S2, uI1_R_S2, uI2_R_S2, uI3_R_S2, &
        !$OMP             NumericalFlux_S2, NumericalFlux2_S2, Flux_q_S2, dU_Z_S2, &
        !$OMP             nIterations_L_S2, nIterations_R_S2 )
#elif defined( THORNADO_OACC   )
        !$ACC ENTER DATA &
        !$ACC CREATE( PositionIndexZ_F_S2, PositionIndexZ_K_S2, &
        !$ACC         IndexTableZ_F_S2, IndexTableZ_K_S2, &
        !$ACC         uGF_K_S2, uGF_F_S2, uCF_K_S2, uCF_L_S2, uCF_R_S2, &
        !$ACC         uCR_K_S2, uCR_L_S2, uCR_R_S2, &
        !$ACC         uV1_F_S2, uV2_F_S2, uV3_F_S2, &
        !$ACC         uD_L_S2, uI1_L_S2, uI2_L_S2, uI3_L_S2, &
        !$ACC         uD_R_S2, uI1_R_S2, uI2_R_S2, uI3_R_S2, &
        !$ACC         NumericalFlux_S2, NumericalFlux2_S2, Flux_q_S2, dU_Z_S2, &
        !$ACC         nIterations_L_S2, nIterations_R_S2 )
#endif
      END IF
    END IF

    DivXActiveSlot = iSlot
    IF ( iSlot == 1 ) THEN
      uGF_K => uGF_K_S1
      uGF_F => uGF_F_S1
      uCF_K => uCF_K_S1
      uCF_L => uCF_L_S1
      uCF_R => uCF_R_S1
      uCR_K => uCR_K_S1
      uCR_L => uCR_L_S1
      uCR_R => uCR_R_S1
      uD_L => uD_L_S1
      uI1_L => uI1_L_S1
      uI2_L => uI2_L_S1
      uI3_L => uI3_L_S1
      uD_R => uD_R_S1
      uI1_R => uI1_R_S1
      uI2_R => uI2_R_S1
      uI3_R => uI3_R_S1
      uV1_F => uV1_F_S1
      uV2_F => uV2_F_S1
      uV3_F => uV3_F_S1
      NumericalFlux => NumericalFlux_S1
      NumericalFlux2 => NumericalFlux2_S1
      Flux_q => Flux_q_S1
      dU_Z => dU_Z_S1
      nIterations_L => nIterations_L_S1
      nIterations_R => nIterations_R_S1
      PositionIndexZ_F => PositionIndexZ_F_S1
      PositionIndexZ_K => PositionIndexZ_K_S1
      IndexTableZ_F => IndexTableZ_F_S1
      IndexTableZ_K => IndexTableZ_K_S1
    ELSE
      uGF_K => uGF_K_S2
      uGF_F => uGF_F_S2
      uCF_K => uCF_K_S2
      uCF_L => uCF_L_S2
      uCF_R => uCF_R_S2
      uCR_K => uCR_K_S2
      uCR_L => uCR_L_S2
      uCR_R => uCR_R_S2
      uD_L => uD_L_S2
      uI1_L => uI1_L_S2
      uI2_L => uI2_L_S2
      uI3_L => uI3_L_S2
      uD_R => uD_R_S2
      uI1_R => uI1_R_S2
      uI2_R => uI2_R_S2
      uI3_R => uI3_R_S2
      uV1_F => uV1_F_S2
      uV2_F => uV2_F_S2
      uV3_F => uV3_F_S2
      NumericalFlux => NumericalFlux_S2
      NumericalFlux2 => NumericalFlux2_S2
      Flux_q => Flux_q_S2
      dU_Z => dU_Z_S2
      nIterations_L => nIterations_L_S2
      nIterations_R => nIterations_R_S2
      PositionIndexZ_F => PositionIndexZ_F_S2
      PositionIndexZ_K => PositionIndexZ_K_S2
      IndexTableZ_F => IndexTableZ_F_S2
      IndexTableZ_K => IndexTableZ_K_S2
    END IF

    Gm_dd_11_K(1:nNodesX_K) => uGF_K(:,:,:,iZP_B0(4):iZP_E0(4),iGF_Gm_dd_11)
    Gm_dd_22_K(1:nNodesX_K) => uGF_K(:,:,:,iZP_B0(4):iZP_E0(4),iGF_Gm_dd_22)
    Gm_dd_33_K(1:nNodesX_K) => uGF_K(:,:,:,iZP_B0(4):iZP_E0(4),iGF_Gm_dd_33)
    SqrtGm_K  (1:nNodesX_K) => uGF_K(:,:,:,iZP_B0(4):iZP_E0(4),iGF_SqrtGm  )

    Gm_dd_11_F(1:nNodesX_X) => uGF_F(:,:,:,iZP_B0(4):iZP_E0(4)+1,iGF_Gm_dd_11)
    Gm_dd_22_F(1:nNodesX_X) => uGF_F(:,:,:,iZP_B0(4):iZP_E0(4)+1,iGF_Gm_dd_22)
    Gm_dd_33_F(1:nNodesX_X) => uGF_F(:,:,:,iZP_B0(4):iZP_E0(4)+1,iGF_Gm_dd_33)
    SqrtGm_F  (1:nNodesX_X) => uGF_F(:,:,:,iZP_B0(4):iZP_E0(4)+1,iGF_SqrtGm  )

    uFD_K(1:nNodesX_K) => uCF_K(:,:,:,iZP_B0(4):iZP_E0(4),iCF_D )
    uS1_K(1:nNodesX_K) => uCF_K(:,:,:,iZP_B0(4):iZP_E0(4),iCF_S1)
    uS2_K(1:nNodesX_K) => uCF_K(:,:,:,iZP_B0(4):iZP_E0(4),iCF_S2)
    uS3_K(1:nNodesX_K) => uCF_K(:,:,:,iZP_B0(4):iZP_E0(4),iCF_S3)

    uFD_L(1:nNodesX_X) => uCF_L(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_D )
    uS1_L(1:nNodesX_X) => uCF_L(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_S1)
    uS2_L(1:nNodesX_X) => uCF_L(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_S2)
    uS3_L(1:nNodesX_X) => uCF_L(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_S3)

    uFD_R(1:nNodesX_X) => uCF_R(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_D )
    uS1_R(1:nNodesX_X) => uCF_R(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_S1)
    uS2_R(1:nNodesX_X) => uCF_R(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_S2)
    uS3_R(1:nNodesX_X) => uCF_R(:,:,:,iZP_B0(4):iZP_E0(4)+1,iCF_S3)

    uN_K (1:nNodesZ_K) => uCR_K(:,:,:,:,:,iZP_B0(4):iZP_E0(4),iCR_N )
    uG1_K(1:nNodesZ_K) => uCR_K(:,:,:,:,:,iZP_B0(4):iZP_E0(4),iCR_G1)
    uG2_K(1:nNodesZ_K) => uCR_K(:,:,:,:,:,iZP_B0(4):iZP_E0(4),iCR_G2)
    uG3_K(1:nNodesZ_K) => uCR_K(:,:,:,:,:,iZP_B0(4):iZP_E0(4),iCR_G3)

    uN_L (1:nNodesZ_X) => uCR_L(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_N )
    uG1_L(1:nNodesZ_X) => uCR_L(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_G1)
    uG2_L(1:nNodesZ_X) => uCR_L(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_G2)
    uG3_L(1:nNodesZ_X) => uCR_L(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_G3)

    uN_R (1:nNodesZ_X) => uCR_R(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_N )
    uG1_R(1:nNodesZ_X) => uCR_R(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_G1)
    uG2_R(1:nNodesZ_X) => uCR_R(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_G2)
    uG3_R(1:nNodesZ_X) => uCR_R(:,:,:,:,:,iZP_B0(4):iZP_E0(4)+1,iCR_G3)

    IF ( CacheHit ) RETURN

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7) &
    !$OMP MAP( to: nZP_X ) &
    !$OMP PRIVATE( iNodeZ_X, iZ_F, iX_F )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC COPYIN( nZP_X ) &
    !$ACC PRIVATE( iNodeZ_X, iZ_F, iX_F ) &
    !$ACC PRESENT( PositionIndexZ_F, IndexTableZ_F )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7) &
    !$OMP PRIVATE( iNodeZ_X, iZ_F, iX_F )
#endif
    DO iZP4 = iZP_B0(4), iZP_E0(4)+1
    DO iS  = 1, nSpecies
    DO iZP3 = iZP_B0(3), iZP_E0(3)
    DO iZP2 = iZP_B0(2), iZP_E0(2)
    DO iZP1 = iZP_B0(1), iZP_E0(1)
    DO iNodeX_X = 1, nDOFX_X
    DO iNodeE = 1, nDOFE

      iNodeZ_X = iNodeE &
                 + ( iNodeX_X - 1 ) * nDOFE

      iZ_F = iNodeZ_X &
             + ( iZP1 - iZP_B0(1) ) * nDOFZ_X &
             + ( iZP2 - iZP_B0(2) ) * nDOFZ_X * nZP_X(1) &
             + ( iZP3 - iZP_B0(3) ) * nDOFZ_X * nZP_X(1) * nZP_X(2) &
             + ( iS  - 1          ) * nDOFZ_X * nZP_X(1) * nZP_X(2) * nZP_X(3) &
             + ( iZP4 - iZP_B0(4) ) * nDOFZ_X * nZP_X(1) * nZP_X(2) * nZP_X(3) * nSpecies

      iX_F = iNodeX_X &
             + ( iZP2 - iZP_B0(2) ) * nDOFX_X &
             + ( iZP3 - iZP_B0(3) ) * nDOFX_X * nZP_X(2) &
             + ( iZP4 - iZP_B0(4) ) * nDOFX_X * nZP_X(2) * nZP_X(3)

      PositionIndexZ_F(iZ_F) = iX_F

      IndexTableZ_F(:,iZ_F) = [ iNodeE, iNodeX_X, iZP1, iZP2, iZP3, iS, iZP4 ]

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7) &
    !$OMP MAP( to: nZP ) &
    !$OMP PRIVATE( iNodeZ, iZ_K, iX_K )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC COPYIN( nZP ) &
    !$ACC PRIVATE( iNodeZ, iZ_K, iX_K ) &
    !$ACC PRESENT( PositionIndexZ_K, IndexTableZ_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7) &
    !$OMP PRIVATE( iNodeZ, iZ_K, iX_K )
#endif
    DO iZP4 = iZP_B0(4), iZP_E0(4)
    DO iS  = 1, nSpecies
    DO iZP3 = iZP_B0(3), iZP_E0(3)
    DO iZP2 = iZP_B0(2), iZP_E0(2)
    DO iZP1 = iZP_B0(1), iZP_E0(1)
    DO iNodeX = 1, nDOFX
    DO iNodeE = 1, nDOFE

      iNodeZ = iNodeE &
               + ( iNodeX - 1 ) * nDOFE

      iZ_K = iNodeZ &
             + ( iZP1 - iZP_B0(1) ) * nDOFZ &
             + ( iZP2 - iZP_B0(2) ) * nDOFZ * nZP(1) &
             + ( iZP3 - iZP_B0(3) ) * nDOFZ * nZP(1) * nZP(2) &
             + ( iS  - 1          ) * nDOFZ * nZP(1) * nZP(2) * nZP(3) &
             + ( iZP4 - iZP_B0(4) ) * nDOFZ * nZP(1) * nZP(2) * nZP(3) * nSpecies

      iX_K = iNodeX &
             + ( iZP2 - iZP_B0(2) ) * nDOFX &
             + ( iZP3 - iZP_B0(3) ) * nDOFX * nZP(2) &
             + ( iZP4 - iZP_B0(4) ) * nDOFX * nZP(2) * nZP(3)

      PositionIndexZ_K(iZ_K) = iX_K

      IndexTableZ_K(:,iZ_K) = [ iNodeE, iNodeX, iZP1, iZP2, iZP3, iS, iZP4 ]

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    DivXWorkspaceAllocated(iSlot) = .TRUE.
    DivXCached_iZP_B0(:,iSlot)    = iZP_B0
    DivXCached_iZP_E0(:,iSlot)    = iZP_E0
    DivXCached_nDOFX_X(iSlot)     = nDOFX_X
    DivXCached_nDOFZ_X(iSlot)     = nDOFZ_X

    RETURN
  END SUBROUTINE InitializeIncrement_Divergence_X


  SUBROUTINE FinalizeIncrement_Divergence_X

    ! Workspace arrays and index tables persist across calls while bounds match.

  END SUBROUTINE FinalizeIncrement_Divergence_X


  SUBROUTINE InitializeIncrement_ObserverCorrections &
    ( iZ_B0, iZ_E0 )

    INTEGER, INTENT(in) :: iZ_B0(4), iZ_E0(4)

    INTEGER :: iZ1, iZ2, iZ3, iZ4, iS, iNodeE
    INTEGER :: iX_K, iZ_K, iNodeX, iNodeZ
    INTEGER :: iX_F, iZ_F, iNode_E
    INTEGER :: iSlot, kSlot
    LOGICAL :: CacheHit

    CacheHit = .FALSE.
    iSlot = 0
    DO kSlot = 1, nStreamCacheSlots
      IF ( ObsWorkspaceAllocated(kSlot) &
           .AND. ALL( ObsCached_iZ_B0(:,kSlot) == iZ_B0 ) &
           .AND. ALL( ObsCached_iZ_E0(:,kSlot) == iZ_E0 ) ) THEN
        iSlot = kSlot
        CacheHit = .TRUE.
        EXIT
      END IF
    END DO

    IF ( .NOT. CacheHit ) THEN
      DO kSlot = 1, nStreamCacheSlots
        IF ( .NOT. ObsWorkspaceAllocated(kSlot) ) THEN
          iSlot = kSlot
          EXIT
        END IF
      END DO
      IF ( iSlot == 0 ) THEN
        iSlot = ObsNextEvict
        ObsNextEvict = 3 - ObsNextEvict
      END IF

      IF ( iSlot == 1 ) THEN
        IF ( ObsWorkspaceAllocated(1) ) THEN
#if defined( THORNADO_OMP_OL )
          !$OMP TARGET EXIT DATA &
          !$OMP MAP( release: Obs_PositionIndexZ_F_S1, Obs_PositionIndexZ_K_S1, &
          !$OMP               Obs_IndexTableZ_F_S1, Obs_IndexTableZ_K_S1, &
          !$OMP               Obs_uGF_K_S1, Obs_uCF_K_S1, Obs_uCR_K_S1, Obs_uCR_L_S1, Obs_uCR_R_S1, &
          !$OMP               Obs_uD_L_S1, Obs_uI1_L_S1, Obs_uI2_L_S1, Obs_uI3_L_S1, &
          !$OMP               Obs_uD_R_S1, Obs_uI1_R_S1, Obs_uI2_R_S1, Obs_uI3_R_S1, &
          !$OMP               Obs_NumericalFlux_S1, Obs_NumericalFlux2_S1, Obs_Flux_q_S1, Obs_dU_Z_S1, Alpha_S1, &
          !$OMP               dV_u_dX1_S1, dV_u_dX2_S1, dV_u_dX3_S1, &
          !$OMP               dV_d_dX1_S1, dV_d_dX2_S1, dV_d_dX3_S1, &
          !$OMP               dGm_dd_dX1_S1, dGm_dd_dX2_S1, dGm_dd_dX3_S1, &
          !$OMP               Obs_nIterations_L_S1, Obs_nIterations_R_S1 )
#elif defined( THORNADO_OACC   )
          !$ACC EXIT DATA &
          !$ACC DELETE( Obs_PositionIndexZ_F_S1, Obs_PositionIndexZ_K_S1, &
          !$ACC         Obs_IndexTableZ_F_S1, Obs_IndexTableZ_K_S1, &
          !$ACC         Obs_uGF_K_S1, Obs_uCF_K_S1, Obs_uCR_K_S1, Obs_uCR_L_S1, Obs_uCR_R_S1, &
          !$ACC         Obs_uD_L_S1, Obs_uI1_L_S1, Obs_uI2_L_S1, Obs_uI3_L_S1, &
          !$ACC         Obs_uD_R_S1, Obs_uI1_R_S1, Obs_uI2_R_S1, Obs_uI3_R_S1, &
          !$ACC         Obs_NumericalFlux_S1, Obs_NumericalFlux2_S1, Obs_Flux_q_S1, Obs_dU_Z_S1, Alpha_S1, &
          !$ACC         dV_u_dX1_S1, dV_u_dX2_S1, dV_u_dX3_S1, &
          !$ACC         dV_d_dX1_S1, dV_d_dX2_S1, dV_d_dX3_S1, &
          !$ACC         dGm_dd_dX1_S1, dGm_dd_dX2_S1, dGm_dd_dX3_S1, &
          !$ACC         Obs_nIterations_L_S1, Obs_nIterations_R_S1 )
#endif
          DEALLOCATE( Obs_PositionIndexZ_F_S1, Obs_PositionIndexZ_K_S1, &
                      Obs_IndexTableZ_F_S1, Obs_IndexTableZ_K_S1, &
                      Obs_uGF_K_S1, Obs_uCF_K_S1, Obs_uCR_K_S1, Obs_uCR_L_S1, Obs_uCR_R_S1, &
                      Obs_uD_L_S1, Obs_uI1_L_S1, Obs_uI2_L_S1, Obs_uI3_L_S1, &
                      Obs_uD_R_S1, Obs_uI1_R_S1, Obs_uI2_R_S1, Obs_uI3_R_S1, &
                      Obs_NumericalFlux_S1, Obs_NumericalFlux2_S1, Obs_Flux_q_S1, Obs_dU_Z_S1, Alpha_S1, &
                      dV_u_dX1_S1, dV_u_dX2_S1, dV_u_dX3_S1, &
                      dV_d_dX1_S1, dV_d_dX2_S1, dV_d_dX3_S1, &
                      dGm_dd_dX1_S1, dGm_dd_dX2_S1, dGm_dd_dX3_S1, &
                      Obs_nIterations_L_S1, Obs_nIterations_R_S1 )
        END IF
        ALLOCATE( Obs_uGF_K_S1(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nGF) )
        ALLOCATE( Obs_uCF_K_S1(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nCF) )
        ALLOCATE( Obs_uCR_K_S1(1:nDOFZ,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,iZ_B0(1)-1:iZ_E0(1)+1,1:nCR) )
        ALLOCATE( Obs_uCR_L_S1(1:nDOF_E,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,iZ_B0(1):iZ_E0(1)+1,1:nCR) )
        ALLOCATE( Obs_uCR_R_S1(1:nDOF_E,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,iZ_B0(1):iZ_E0(1)+1,1:nCR) )
        ALLOCATE( Obs_uD_L_S1(nNodesZ_E), Obs_uI1_L_S1(nNodesZ_E), Obs_uI2_L_S1(nNodesZ_E), Obs_uI3_L_S1(nNodesZ_E) )
        ALLOCATE( Obs_uD_R_S1(nNodesZ_E), Obs_uI1_R_S1(nNodesZ_E), Obs_uI2_R_S1(nNodesZ_E), Obs_uI3_R_S1(nNodesZ_E) )
        ALLOCATE( Obs_NumericalFlux_S1(nDOF_E,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)+1) )
        ALLOCATE( Obs_NumericalFlux2_S1(nDOF_E,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)+1) )
        ALLOCATE( Obs_Flux_q_S1(nDOFZ,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)) )
        ALLOCATE( Obs_dU_Z_S1(nDOFZ,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)) )
        ALLOCATE( Alpha_S1(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_u_dX1_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_u_dX2_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_u_dX3_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_d_dX1_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_d_dX2_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_d_dX3_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dGm_dd_dX1_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dGm_dd_dX2_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dGm_dd_dX3_S1(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( Obs_nIterations_L_S1(nNodesZ_E), Obs_nIterations_R_S1(nNodesZ_E) )
        ALLOCATE( Obs_PositionIndexZ_F_S1(nNodesZ_E), Obs_PositionIndexZ_K_S1(nNodesZ_K) )
        ALLOCATE( Obs_IndexTableZ_F_S1(7,nNodesZ_E), Obs_IndexTableZ_K_S1(7,nNodesZ_K) )
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET ENTER DATA &
        !$OMP MAP( alloc: Obs_PositionIndexZ_F_S1, Obs_PositionIndexZ_K_S1, &
        !$OMP             Obs_IndexTableZ_F_S1, Obs_IndexTableZ_K_S1, &
        !$OMP             Obs_uGF_K_S1, Obs_uCF_K_S1, Obs_uCR_K_S1, Obs_uCR_L_S1, Obs_uCR_R_S1, &
        !$OMP             Obs_uD_L_S1, Obs_uI1_L_S1, Obs_uI2_L_S1, Obs_uI3_L_S1, &
        !$OMP             Obs_uD_R_S1, Obs_uI1_R_S1, Obs_uI2_R_S1, Obs_uI3_R_S1, &
        !$OMP             Obs_NumericalFlux_S1, Obs_NumericalFlux2_S1, Obs_Flux_q_S1, Obs_dU_Z_S1, Alpha_S1, &
        !$OMP             dV_u_dX1_S1, dV_u_dX2_S1, dV_u_dX3_S1, &
        !$OMP             dV_d_dX1_S1, dV_d_dX2_S1, dV_d_dX3_S1, &
        !$OMP             dGm_dd_dX1_S1, dGm_dd_dX2_S1, dGm_dd_dX3_S1, &
        !$OMP             Obs_nIterations_L_S1, Obs_nIterations_R_S1 )
#elif defined( THORNADO_OACC   )
        !$ACC ENTER DATA &
        !$ACC CREATE( Obs_PositionIndexZ_F_S1, Obs_PositionIndexZ_K_S1, &
        !$ACC         Obs_IndexTableZ_F_S1, Obs_IndexTableZ_K_S1, &
        !$ACC         Obs_uGF_K_S1, Obs_uCF_K_S1, Obs_uCR_K_S1, Obs_uCR_L_S1, Obs_uCR_R_S1, &
        !$ACC         Obs_uD_L_S1, Obs_uI1_L_S1, Obs_uI2_L_S1, Obs_uI3_L_S1, &
        !$ACC         Obs_uD_R_S1, Obs_uI1_R_S1, Obs_uI2_R_S1, Obs_uI3_R_S1, &
        !$ACC         Obs_NumericalFlux_S1, Obs_NumericalFlux2_S1, Obs_Flux_q_S1, Obs_dU_Z_S1, Alpha_S1, &
        !$ACC         dV_u_dX1_S1, dV_u_dX2_S1, dV_u_dX3_S1, &
        !$ACC         dV_d_dX1_S1, dV_d_dX2_S1, dV_d_dX3_S1, &
        !$ACC         dGm_dd_dX1_S1, dGm_dd_dX2_S1, dGm_dd_dX3_S1, &
        !$ACC         Obs_nIterations_L_S1, Obs_nIterations_R_S1 )
#endif
      ELSE
        IF ( ObsWorkspaceAllocated(2) ) THEN
#if defined( THORNADO_OMP_OL )
          !$OMP TARGET EXIT DATA &
          !$OMP MAP( release: Obs_PositionIndexZ_F_S2, Obs_PositionIndexZ_K_S2, &
          !$OMP               Obs_IndexTableZ_F_S2, Obs_IndexTableZ_K_S2, &
          !$OMP               Obs_uGF_K_S2, Obs_uCF_K_S2, Obs_uCR_K_S2, Obs_uCR_L_S2, Obs_uCR_R_S2, &
          !$OMP               Obs_uD_L_S2, Obs_uI1_L_S2, Obs_uI2_L_S2, Obs_uI3_L_S2, &
          !$OMP               Obs_uD_R_S2, Obs_uI1_R_S2, Obs_uI2_R_S2, Obs_uI3_R_S2, &
          !$OMP               Obs_NumericalFlux_S2, Obs_NumericalFlux2_S2, Obs_Flux_q_S2, Obs_dU_Z_S2, Alpha_S2, &
          !$OMP               dV_u_dX1_S2, dV_u_dX2_S2, dV_u_dX3_S2, &
          !$OMP               dV_d_dX1_S2, dV_d_dX2_S2, dV_d_dX3_S2, &
          !$OMP               dGm_dd_dX1_S2, dGm_dd_dX2_S2, dGm_dd_dX3_S2, &
          !$OMP               Obs_nIterations_L_S2, Obs_nIterations_R_S2 )
#elif defined( THORNADO_OACC   )
          !$ACC EXIT DATA &
          !$ACC DELETE( Obs_PositionIndexZ_F_S2, Obs_PositionIndexZ_K_S2, &
          !$ACC         Obs_IndexTableZ_F_S2, Obs_IndexTableZ_K_S2, &
          !$ACC         Obs_uGF_K_S2, Obs_uCF_K_S2, Obs_uCR_K_S2, Obs_uCR_L_S2, Obs_uCR_R_S2, &
          !$ACC         Obs_uD_L_S2, Obs_uI1_L_S2, Obs_uI2_L_S2, Obs_uI3_L_S2, &
          !$ACC         Obs_uD_R_S2, Obs_uI1_R_S2, Obs_uI2_R_S2, Obs_uI3_R_S2, &
          !$ACC         Obs_NumericalFlux_S2, Obs_NumericalFlux2_S2, Obs_Flux_q_S2, Obs_dU_Z_S2, Alpha_S2, &
          !$ACC         dV_u_dX1_S2, dV_u_dX2_S2, dV_u_dX3_S2, &
          !$ACC         dV_d_dX1_S2, dV_d_dX2_S2, dV_d_dX3_S2, &
          !$ACC         dGm_dd_dX1_S2, dGm_dd_dX2_S2, dGm_dd_dX3_S2, &
          !$ACC         Obs_nIterations_L_S2, Obs_nIterations_R_S2 )
#endif
          DEALLOCATE( Obs_PositionIndexZ_F_S2, Obs_PositionIndexZ_K_S2, &
                      Obs_IndexTableZ_F_S2, Obs_IndexTableZ_K_S2, &
                      Obs_uGF_K_S2, Obs_uCF_K_S2, Obs_uCR_K_S2, Obs_uCR_L_S2, Obs_uCR_R_S2, &
                      Obs_uD_L_S2, Obs_uI1_L_S2, Obs_uI2_L_S2, Obs_uI3_L_S2, &
                      Obs_uD_R_S2, Obs_uI1_R_S2, Obs_uI2_R_S2, Obs_uI3_R_S2, &
                      Obs_NumericalFlux_S2, Obs_NumericalFlux2_S2, Obs_Flux_q_S2, Obs_dU_Z_S2, Alpha_S2, &
                      dV_u_dX1_S2, dV_u_dX2_S2, dV_u_dX3_S2, &
                      dV_d_dX1_S2, dV_d_dX2_S2, dV_d_dX3_S2, &
                      dGm_dd_dX1_S2, dGm_dd_dX2_S2, dGm_dd_dX3_S2, &
                      Obs_nIterations_L_S2, Obs_nIterations_R_S2 )
        END IF
        ALLOCATE( Obs_uGF_K_S2(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nGF) )
        ALLOCATE( Obs_uCF_K_S2(1:nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nCF) )
        ALLOCATE( Obs_uCR_K_S2(1:nDOFZ,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,iZ_B0(1)-1:iZ_E0(1)+1,1:nCR) )
        ALLOCATE( Obs_uCR_L_S2(1:nDOF_E,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,iZ_B0(1):iZ_E0(1)+1,1:nCR) )
        ALLOCATE( Obs_uCR_R_S2(1:nDOF_E,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),1:nSpecies,iZ_B0(1):iZ_E0(1)+1,1:nCR) )
        ALLOCATE( Obs_uD_L_S2(nNodesZ_E), Obs_uI1_L_S2(nNodesZ_E), Obs_uI2_L_S2(nNodesZ_E), Obs_uI3_L_S2(nNodesZ_E) )
        ALLOCATE( Obs_uD_R_S2(nNodesZ_E), Obs_uI1_R_S2(nNodesZ_E), Obs_uI2_R_S2(nNodesZ_E), Obs_uI3_R_S2(nNodesZ_E) )
        ALLOCATE( Obs_NumericalFlux_S2(nDOF_E,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)+1) )
        ALLOCATE( Obs_NumericalFlux2_S2(nDOF_E,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)+1) )
        ALLOCATE( Obs_Flux_q_S2(nDOFZ,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)) )
        ALLOCATE( Obs_dU_Z_S2(nDOFZ,nCR,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4),nSpecies,iZ_B0(1):iZ_E0(1)) )
        ALLOCATE( Alpha_S2(nDOFX,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_u_dX1_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_u_dX2_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_u_dX3_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_d_dX1_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_d_dX2_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dV_d_dX3_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dGm_dd_dX1_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dGm_dd_dX2_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( dGm_dd_dX3_S2(nDOFX,3,iZ_B0(2):iZ_E0(2),iZ_B0(3):iZ_E0(3),iZ_B0(4):iZ_E0(4)) )
        ALLOCATE( Obs_nIterations_L_S2(nNodesZ_E), Obs_nIterations_R_S2(nNodesZ_E) )
        ALLOCATE( Obs_PositionIndexZ_F_S2(nNodesZ_E), Obs_PositionIndexZ_K_S2(nNodesZ_K) )
        ALLOCATE( Obs_IndexTableZ_F_S2(7,nNodesZ_E), Obs_IndexTableZ_K_S2(7,nNodesZ_K) )
#if   defined( THORNADO_OMP_OL )
        !$OMP TARGET ENTER DATA &
        !$OMP MAP( alloc: Obs_PositionIndexZ_F_S2, Obs_PositionIndexZ_K_S2, &
        !$OMP             Obs_IndexTableZ_F_S2, Obs_IndexTableZ_K_S2, &
        !$OMP             Obs_uGF_K_S2, Obs_uCF_K_S2, Obs_uCR_K_S2, Obs_uCR_L_S2, Obs_uCR_R_S2, &
        !$OMP             Obs_uD_L_S2, Obs_uI1_L_S2, Obs_uI2_L_S2, Obs_uI3_L_S2, &
        !$OMP             Obs_uD_R_S2, Obs_uI1_R_S2, Obs_uI2_R_S2, Obs_uI3_R_S2, &
        !$OMP             Obs_NumericalFlux_S2, Obs_NumericalFlux2_S2, Obs_Flux_q_S2, Obs_dU_Z_S2, Alpha_S2, &
        !$OMP             dV_u_dX1_S2, dV_u_dX2_S2, dV_u_dX3_S2, &
        !$OMP             dV_d_dX1_S2, dV_d_dX2_S2, dV_d_dX3_S2, &
        !$OMP             dGm_dd_dX1_S2, dGm_dd_dX2_S2, dGm_dd_dX3_S2, &
        !$OMP             Obs_nIterations_L_S2, Obs_nIterations_R_S2 )
#elif defined( THORNADO_OACC   )
        !$ACC ENTER DATA &
        !$ACC CREATE( Obs_PositionIndexZ_F_S2, Obs_PositionIndexZ_K_S2, &
        !$ACC         Obs_IndexTableZ_F_S2, Obs_IndexTableZ_K_S2, &
        !$ACC         Obs_uGF_K_S2, Obs_uCF_K_S2, Obs_uCR_K_S2, Obs_uCR_L_S2, Obs_uCR_R_S2, &
        !$ACC         Obs_uD_L_S2, Obs_uI1_L_S2, Obs_uI2_L_S2, Obs_uI3_L_S2, &
        !$ACC         Obs_uD_R_S2, Obs_uI1_R_S2, Obs_uI2_R_S2, Obs_uI3_R_S2, &
        !$ACC         Obs_NumericalFlux_S2, Obs_NumericalFlux2_S2, Obs_Flux_q_S2, Obs_dU_Z_S2, Alpha_S2, &
        !$ACC         dV_u_dX1_S2, dV_u_dX2_S2, dV_u_dX3_S2, &
        !$ACC         dV_d_dX1_S2, dV_d_dX2_S2, dV_d_dX3_S2, &
        !$ACC         dGm_dd_dX1_S2, dGm_dd_dX2_S2, dGm_dd_dX3_S2, &
        !$ACC         Obs_nIterations_L_S2, Obs_nIterations_R_S2 )
#endif
      END IF
    END IF

    ObsActiveSlot = iSlot
    IF ( iSlot == 1 ) THEN
      Obs_uGF_K => Obs_uGF_K_S1
      Obs_uCF_K => Obs_uCF_K_S1
      Obs_uCR_K => Obs_uCR_K_S1
      Obs_uCR_L => Obs_uCR_L_S1
      Obs_uCR_R => Obs_uCR_R_S1
      Obs_uD_L => Obs_uD_L_S1
      Obs_uI1_L => Obs_uI1_L_S1
      Obs_uI2_L => Obs_uI2_L_S1
      Obs_uI3_L => Obs_uI3_L_S1
      Obs_uD_R => Obs_uD_R_S1
      Obs_uI1_R => Obs_uI1_R_S1
      Obs_uI2_R => Obs_uI2_R_S1
      Obs_uI3_R => Obs_uI3_R_S1
      Obs_NumericalFlux => Obs_NumericalFlux_S1
      Obs_NumericalFlux2 => Obs_NumericalFlux2_S1
      Obs_Flux_q => Obs_Flux_q_S1
      Obs_dU_Z => Obs_dU_Z_S1
      Alpha => Alpha_S1
      dV_u_dX1 => dV_u_dX1_S1
      dV_u_dX2 => dV_u_dX2_S1
      dV_u_dX3 => dV_u_dX3_S1
      dV_d_dX1 => dV_d_dX1_S1
      dV_d_dX2 => dV_d_dX2_S1
      dV_d_dX3 => dV_d_dX3_S1
      dGm_dd_dX1 => dGm_dd_dX1_S1
      dGm_dd_dX2 => dGm_dd_dX2_S1
      dGm_dd_dX3 => dGm_dd_dX3_S1
      Obs_nIterations_L => Obs_nIterations_L_S1
      Obs_nIterations_R => Obs_nIterations_R_S1
      Obs_PositionIndexZ_F => Obs_PositionIndexZ_F_S1
      Obs_PositionIndexZ_K => Obs_PositionIndexZ_K_S1
      Obs_IndexTableZ_F => Obs_IndexTableZ_F_S1
      Obs_IndexTableZ_K => Obs_IndexTableZ_K_S1
    ELSE
      Obs_uGF_K => Obs_uGF_K_S2
      Obs_uCF_K => Obs_uCF_K_S2
      Obs_uCR_K => Obs_uCR_K_S2
      Obs_uCR_L => Obs_uCR_L_S2
      Obs_uCR_R => Obs_uCR_R_S2
      Obs_uD_L => Obs_uD_L_S2
      Obs_uI1_L => Obs_uI1_L_S2
      Obs_uI2_L => Obs_uI2_L_S2
      Obs_uI3_L => Obs_uI3_L_S2
      Obs_uD_R => Obs_uD_R_S2
      Obs_uI1_R => Obs_uI1_R_S2
      Obs_uI2_R => Obs_uI2_R_S2
      Obs_uI3_R => Obs_uI3_R_S2
      Obs_NumericalFlux => Obs_NumericalFlux_S2
      Obs_NumericalFlux2 => Obs_NumericalFlux2_S2
      Obs_Flux_q => Obs_Flux_q_S2
      Obs_dU_Z => Obs_dU_Z_S2
      Alpha => Alpha_S2
      dV_u_dX1 => dV_u_dX1_S2
      dV_u_dX2 => dV_u_dX2_S2
      dV_u_dX3 => dV_u_dX3_S2
      dV_d_dX1 => dV_d_dX1_S2
      dV_d_dX2 => dV_d_dX2_S2
      dV_d_dX3 => dV_d_dX3_S2
      dGm_dd_dX1 => dGm_dd_dX1_S2
      dGm_dd_dX2 => dGm_dd_dX2_S2
      dGm_dd_dX3 => dGm_dd_dX3_S2
      Obs_nIterations_L => Obs_nIterations_L_S2
      Obs_nIterations_R => Obs_nIterations_R_S2
      Obs_PositionIndexZ_F => Obs_PositionIndexZ_F_S2
      Obs_PositionIndexZ_K => Obs_PositionIndexZ_K_S2
      Obs_IndexTableZ_F => Obs_IndexTableZ_F_S2
      Obs_IndexTableZ_K => Obs_IndexTableZ_K_S2
    END IF

    Obs_Gm_dd_11_K(1:nNodesX_K) => Obs_uGF_K(:,:,:,iZ_B0(4):iZ_E0(4),iGF_Gm_dd_11)
    Obs_Gm_dd_22_K(1:nNodesX_K) => Obs_uGF_K(:,:,:,iZ_B0(4):iZ_E0(4),iGF_Gm_dd_22)
    Obs_Gm_dd_33_K(1:nNodesX_K) => Obs_uGF_K(:,:,:,iZ_B0(4):iZ_E0(4),iGF_Gm_dd_33)
    Obs_SqrtGm_K  (1:nNodesX_K) => Obs_uGF_K(:,:,:,iZ_B0(4):iZ_E0(4),iGF_SqrtGm  )

    Obs_uFD_K(1:nNodesX_K) => Obs_uCF_K(:,:,:,iZ_B0(4):iZ_E0(4),iCF_D )
    Obs_uS1_K(1:nNodesX_K) => Obs_uCF_K(:,:,:,iZ_B0(4):iZ_E0(4),iCF_S1)
    Obs_uS2_K(1:nNodesX_K) => Obs_uCF_K(:,:,:,iZ_B0(4):iZ_E0(4),iCF_S2)
    Obs_uS3_K(1:nNodesX_K) => Obs_uCF_K(:,:,:,iZ_B0(4):iZ_E0(4),iCF_S3)

    Obs_uN_L (1:nNodesZ_E) => Obs_uCR_L(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_N )
    Obs_uG1_L(1:nNodesZ_E) => Obs_uCR_L(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_G1)
    Obs_uG2_L(1:nNodesZ_E) => Obs_uCR_L(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_G2)
    Obs_uG3_L(1:nNodesZ_E) => Obs_uCR_L(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_G3)

    Obs_uN_R (1:nNodesZ_E) => Obs_uCR_R(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_N )
    Obs_uG1_R(1:nNodesZ_E) => Obs_uCR_R(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_G1)
    Obs_uG2_R(1:nNodesZ_E) => Obs_uCR_R(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_G2)
    Obs_uG3_R(1:nNodesZ_E) => Obs_uCR_R(:,:,:,:,:,iZ_B0(1):iZ_E0(1)+1,iCR_G3)

    IF ( CacheHit ) RETURN

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !$OMP PRIVATE( iZ_F, iX_F )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC PRIVATE( iZ_F, iX_F ) &
    !$ACC PRESENT( iZ_B0, iZ_E0, nZ_E, Obs_PositionIndexZ_F, Obs_IndexTableZ_F )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( iZ_F, iX_F )
#endif
    DO iZ1 = iZ_B0(1), iZ_E0(1)+1
    DO iS  = 1, nSpecies
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iNode_E = 1, nDOF_E

      iZ_F = iNode_E &
             + ( iZ2 - iZ_B0(2) ) * nDOF_E &
             + ( iZ3 - iZ_B0(3) ) * nDOF_E * nZ_E(2) &
             + ( iZ4 - iZ_B0(4) ) * nDOF_E * nZ_E(2) * nZ_E(3) &
             + ( iS  - 1        ) * nDOF_E * nZ_E(2) * nZ_E(3) * nZ_E(4) &
             + ( iZ1 - iZ_B0(1) ) * nDOF_E * nZ_E(2) * nZ_E(3) * nZ_E(4) * nSpecies

      iX_F = iNode_E &
             + ( iZ2 - iZ_B0(2) ) * nDOF_E &
             + ( iZ3 - iZ_B0(3) ) * nDOF_E * nZ_E(2) &
             + ( iZ4 - iZ_B0(4) ) * nDOF_E * nZ_E(2) * nZ_E(3)

      Obs_PositionIndexZ_F(iZ_F) = iX_F

      Obs_IndexTableZ_F(:,iZ_F) = [ 1, iNode_E, iZ2, iZ3, iZ4, iS, iZ1 ]

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(7) &
    !$OMP PRIVATE( iNodeZ, iZ_K, iX_K )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(7) &
    !$ACC PRIVATE( iNodeZ, iZ_K, iX_K ) &
    !$ACC PRESENT( iZ_B0, iZ_E0, nZ, Obs_PositionIndexZ_K, Obs_IndexTableZ_K )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(7) &
    !$OMP PRIVATE( iNodeZ, iZ_K, iX_K )
#endif
    DO iZ1 = iZ_B0(1), iZ_E0(1)
    DO iS  = 1, nSpecies
    DO iZ4 = iZ_B0(4), iZ_E0(4)
    DO iZ3 = iZ_B0(3), iZ_E0(3)
    DO iZ2 = iZ_B0(2), iZ_E0(2)
    DO iNodeX = 1, nDOFX
    DO iNodeE = 1, nDOFE

      iNodeZ = iNodeE &
               + ( iNodeX - 1 ) * nDOFE

      iZ_K = iNodeZ &
             + ( iZ2 - iZ_B0(2) ) * nDOFZ &
             + ( iZ3 - iZ_B0(3) ) * nDOFZ * nZ(2) &
             + ( iZ4 - iZ_B0(4) ) * nDOFZ * nZ(2) * nZ(3) &
             + ( iS  - 1        ) * nDOFZ * nZ(2) * nZ(3) * nZ(4) &
             + ( iZ1 - iZ_B0(1) ) * nDOFZ * nZ(2) * nZ(3) * nZ(4) * nSpecies

      iX_K = iNodeX &
             + ( iZ2 - iZ_B0(2) ) * nDOFX &
             + ( iZ3 - iZ_B0(3) ) * nDOFX * nZ(2) &
             + ( iZ4 - iZ_B0(4) ) * nDOFX * nZ(2) * nZ(3)

      Obs_PositionIndexZ_K(iZ_K) = iX_K

      Obs_IndexTableZ_K(:,iZ_K) = [ iNodeE, iNodeX, iZ2, iZ3, iZ4, iS, iZ1 ]

    END DO
    END DO
    END DO
    END DO
    END DO
    END DO
    END DO

    ObsWorkspaceAllocated(iSlot) = .TRUE.
    ObsCached_iZ_B0(:,iSlot)     = iZ_B0
    ObsCached_iZ_E0(:,iSlot)     = iZ_E0

    RETURN
  END SUBROUTINE InitializeIncrement_ObserverCorrections


  SUBROUTINE FinalizeIncrement_ObserverCorrections

    ! Workspace arrays and index tables persist across calls while bounds match.

  END SUBROUTINE FinalizeIncrement_ObserverCorrections


  SUBROUTINE ComputeOffGridFlux( iZP_B0, iZP_E0, nDOFZ_X, NumericalFlux, NumericalFlux2 )

    INTEGER, INTENT(in) :: iZP_B0(4), iZP_E0(4) ! Permuted limits
    INTEGER, INTENT(in) :: nDOFZ_X ! nDOFZ_X1, ...

    REAL(DP), INTENT(in) :: &
      NumericalFlux (nDOFZ_X,nCR, &
                     iZP_B0(1):iZP_E0(1)  , &
                     iZP_B0(2):iZP_E0(2)  , &
                     iZP_B0(3):iZP_E0(3)  , &
                     nSpecies, &
                     iZP_B0(4):iZP_E0(4)+1)
    REAL(DP), INTENT(in) :: &
      NumericalFlux2(nDOFZ_X,nCR, &
                     iZP_B0(1):iZP_E0(1)  , &
                     iZP_B0(2):iZP_E0(2)  , &
                     iZP_B0(3):iZP_E0(3)  , &
                     nSpecies, &
                     iZP_B0(4):iZP_E0(4)+1)

    INTEGER :: iZP1, iZP2, iZP3, iZP4, iS, iCR
    INTEGER :: iNodeZ_X
    INTEGER :: iB1, iE1, iB2, iE2, iB3, iE3, iB4, iE4

    REAL(DP) :: FluxIn1, FluxIn2, FluxOt1, FluxOt2
    REAL(DP) :: FluxInLe, FluxInLmu, FluxInLtau
    REAL(DP) :: FluxOtLe, FluxOtLmu, FluxOtLtau

    iB1 = iZP_B0(1); iE1 = iZP_E0(1)
    iB2 = iZP_B0(2); iE2 = iZP_E0(2)
    iB3 = iZP_B0(3); iE3 = iZP_E0(3)
    iB4 = iZP_B0(4); iE4 = iZP_E0(4) + 1

#if defined( THORNADO_OMP_OL )
    DO iCR = 1, nCR

      FluxIn1   = Zero
      FluxIn2   = Zero
      FluxInLe  = Zero
      FluxInLmu = Zero
      FluxInLtau = Zero
      FluxOt1   = Zero
      FluxOt2   = Zero
      FluxOtLe  = Zero
      FluxOtLmu = Zero
      FluxOtLtau = Zero

      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(5) &
      !$OMP FIRSTPRIVATE( iCR, iB1, iE1, iB2, iE2, iB3, iE3, iB4, iE4 ) &
      !$OMP REDUCTION( + : FluxIn1, FluxIn2, FluxInLe, FluxInLmu, FluxInLtau, &
      !$OMP                 FluxOt1, FluxOt2, FluxOtLe, FluxOtLmu, FluxOtLtau )
      DO iS  = 1  , nSpecies
      DO iZP3 = iB3, iE3
      DO iZP2 = iB2, iE2
      DO iZP1 = iB1, iE1
      DO iNodeZ_X = 1, nDOFZ_X

        FluxIn1 = FluxIn1 + LeptonNumber(iS) * NumericalFlux (iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iB4)
        FluxIn2 = FluxIn2 +                    NumericalFlux2(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iB4)
        FluxOt1 = FluxOt1 + LeptonNumber(iS) * NumericalFlux (iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iE4)
        FluxOt2 = FluxOt2 +                    NumericalFlux2(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iE4)

        IF( iCR == iCR_N )THEN
          SELECT CASE( ( iS + 1 ) / 2 )
          CASE( 1 )
            FluxInLe = FluxInLe + LeptonNumber(iS) &
              * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iB4)
            FluxOtLe = FluxOtLe + LeptonNumber(iS) &
              * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iE4)
          CASE( 2 )
            FluxInLmu = FluxInLmu + LeptonNumber(iS) &
              * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iB4)
            FluxOtLmu = FluxOtLmu + LeptonNumber(iS) &
              * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iE4)
          CASE( 3 )
            FluxInLtau = FluxInLtau + LeptonNumber(iS) &
              * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iB4)
            FluxOtLtau = FluxOtLtau + LeptonNumber(iS) &
              * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iE4)
          END SELECT
        END IF

      END DO
      END DO
      END DO
      END DO
      END DO

      OffGridFlux_TwoMoment(iCR)     = OffGridFlux_TwoMoment(iCR)     + FluxIn1 - FluxOt1
      OffGridFlux_TwoMoment(iCR+nCR) = OffGridFlux_TwoMoment(iCR+nCR) + FluxIn2 - FluxOt2

      IF( iCR == iCR_N )THEN
        OffGridLeptonFlux_TwoMoment(1) &
          = OffGridLeptonFlux_TwoMoment(1) + FluxInLe - FluxOtLe
        OffGridLeptonFlux_TwoMoment(2) &
          = OffGridLeptonFlux_TwoMoment(2) + FluxInLmu - FluxOtLmu
        OffGridLeptonFlux_TwoMoment(3) &
          = OffGridLeptonFlux_TwoMoment(3) + FluxInLtau - FluxOtLtau
      END IF

    END DO
#else
#if   defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG &
    !$ACC PRIVATE( FluxIn1, FluxIn2, FluxOt1, FluxOt2, &
    !$ACC          FluxInLe, FluxInLmu, FluxInLtau, &
    !$ACC          FluxOtLe, FluxOtLmu, FluxOtLtau ) &
    !$ACC COPY( OffGridFlux_TwoMoment, OffGridLeptonFlux_TwoMoment ) &
    !$ACC PRESENT( iZP_B0, iZP_E0, LeptonNumber, NumericalFlux, NumericalFlux2 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( FluxIn1, FluxIn2, FluxOt1, FluxOt2, &
    !$OMP          FluxInLe, FluxInLmu, FluxInLtau, &
    !$OMP          FluxOtLe, FluxOtLmu, FluxOtLtau )
#endif
    DO iCR = 1, nCR

      FluxIn1 = Zero
      FluxIn2 = Zero
      FluxInLe = Zero
      FluxInLmu = Zero
      FluxInLtau = Zero

#if defined( THORNADO_OACC )
    !$ACC LOOP VECTOR COLLAPSE(5) &
    !$ACC REDUCTION( + : FluxIn1, FluxIn2, &
    !$ACC                 FluxInLe, FluxInLmu, FluxInLtau )
#endif
      DO iS  = 1       , nSpecies
      DO iZP3 = iZP_B0(3), iZP_E0(3)
      DO iZP2 = iZP_B0(2), iZP_E0(2)
      DO iZP1 = iZP_B0(1), iZP_E0(1)

        DO iNodeZ_X = 1, nDOFZ_X

          FluxIn1 = FluxIn1 + LeptonNumber(iS) * NumericalFlux (iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_B0(4))
          FluxIn2 = FluxIn2 +                    NumericalFlux2(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_B0(4))

          IF( iCR == iCR_N )THEN
            SELECT CASE( ( iS + 1 ) / 2 )
            CASE( 1 )
              FluxInLe = FluxInLe + LeptonNumber(iS) &
                * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_B0(4))
            CASE( 2 )
              FluxInLmu = FluxInLmu + LeptonNumber(iS) &
                * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_B0(4))
            CASE( 3 )
              FluxInLtau = FluxInLtau + LeptonNumber(iS) &
                * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_B0(4))
            END SELECT
          END IF

        END DO

      END DO
      END DO
      END DO
      END DO

      FluxOt1 = Zero
      FluxOt2 = Zero
      FluxOtLe = Zero
      FluxOtLmu = Zero
      FluxOtLtau = Zero

#if defined( THORNADO_OACC )
    !$ACC LOOP VECTOR COLLAPSE(5) &
    !$ACC REDUCTION( + : FluxOt1, FluxOt2, &
    !$ACC                 FluxOtLe, FluxOtLmu, FluxOtLtau )
#endif
      DO iS  = 1       , nSpecies
      DO iZP3 = iZP_B0(3), iZP_E0(3)
      DO iZP2 = iZP_B0(2), iZP_E0(2)
      DO iZP1 = iZP_B0(1), iZP_E0(1)

        DO iNodeZ_X = 1, nDOFZ_X

          FluxOt1 = FluxOt1 + LeptonNumber(iS) * NumericalFlux (iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_E0(4)+1)
          FluxOt2 = FluxOt2 +                    NumericalFlux2(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_E0(4)+1)

          IF( iCR == iCR_N )THEN
            SELECT CASE( ( iS + 1 ) / 2 )
            CASE( 1 )
              FluxOtLe = FluxOtLe + LeptonNumber(iS) &
                * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_E0(4)+1)
            CASE( 2 )
              FluxOtLmu = FluxOtLmu + LeptonNumber(iS) &
                * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_E0(4)+1)
            CASE( 3 )
              FluxOtLtau = FluxOtLtau + LeptonNumber(iS) &
                * NumericalFlux(iNodeZ_X,iCR,iZP1,iZP2,iZP3,iS,iZP_E0(4)+1)
            END SELECT
          END IF

        END DO

      END DO
      END DO
      END DO
      END DO

      OffGridFlux_TwoMoment(iCR)     = OffGridFlux_TwoMoment(iCR)     + FluxIn1 - FluxOt1
      OffGridFlux_TwoMoment(iCR+nCR) = OffGridFlux_TwoMoment(iCR+nCR) + FluxIn2 - FluxOt2

      IF( iCR == iCR_N )THEN
        OffGridLeptonFlux_TwoMoment(1) &
          = OffGridLeptonFlux_TwoMoment(1) + FluxInLe - FluxOtLe
        OffGridLeptonFlux_TwoMoment(2) &
          = OffGridLeptonFlux_TwoMoment(2) + FluxInLmu - FluxOtLmu
        OffGridLeptonFlux_TwoMoment(3) &
          = OffGridLeptonFlux_TwoMoment(3) + FluxInLtau - FluxOtLtau
      END IF

    END DO
#endif

  END SUBROUTINE ComputeOffGridFlux

END MODULE TwoMoment_DiscretizationModule_Streaming
