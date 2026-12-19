MODULE MHD_BoundaryConditionsModule

  USE KindModule, ONLY: &
    DP, &
    Zero, &
    One
  USE MeshModule, ONLY: &
    MeshX, &
    NodeCoordinate
  USE ProgramHeaderModule, ONLY: &
    ProgramName, &
    bcX, &
    swX, &
    nDOFX, &
    nNodesX, &
    iX_B0, &
    iX_B1, &
    iX_E0, &
    iX_E1
  USE ReferenceElementModuleX, ONLY: &
    NodeNumberTableX
  USE InputOutputUtilitiesModule, ONLY: &
    FromField3D
  USE UtilitiesModule, ONLY: &
    NodeNumberX, &
    Locate, &
    Interpolate1D_Linear
  USE MagnetofluidFieldsModule, ONLY: &
    nCM, &
    iCM_D, &
    iCM_S1, &
    iCM_S2, &
    iCM_S3, &
    iCM_E, &
    iCM_Ne, &
    iCM_B1, &
    iCM_B2, &
    iCM_B3, &
    iCM_Chi, &
    nPM, &
    iPM_D, &
    iPM_V1, &
    iPM_V2, &
    iPM_V3, &
    iPM_E, &
    iPM_Ne, &
    iPM_B1, &
    iPM_B2, &
    iPM_B3, &
    iPM_Chi, &
    nAM, &
    iAM_P, &
    nDM, &
    iDM_HS1, &
    iDM_HS2, &
    iDM_HS3, &
    iDM_EMS1, &
    iDM_EMS2, &
    iDM_EMS3, &
    iDM_HE, &
    iDM_EME, &
    iDM_IC_D, &
    iDM_IC_S1, &
    iDM_IC_S2, &
    iDM_IC_S3, &
    iDM_IC_E, &
    iDM_IC_Ne, &
    iDM_IC_B1, &
    iDM_IC_B2, &
    iDM_IC_B3, &
    iDM_IC_Chi, &
    iDM_IC_HS1, &
    iDM_IC_HS2, &
    iDM_IC_HS3, &
    iDM_IC_EMS1, &
    iDM_IC_EMS2, &
    iDM_IC_EMS3, &
    iDM_IC_HE, &
    iDM_IC_EME
  USE GeometryComputationModule, ONLY: &
    ComputeGeometryX_FromScaleFactors
  USE GeometryFieldsModule, ONLY: &
    nGF, &
    iGF_h_1, &
    iGF_h_2, &
    iGF_h_3, &
    iGF_Gm_dd_11, &
    iGF_Gm_dd_22, &
    iGF_Gm_dd_33, &
    iGF_Alpha, &
    iGF_Beta_1, &
    iGF_Beta_2, &
    iGF_Beta_3, &
    iGF_Psi, &
    iGF_SqrtGm
  USE UnitsModule, ONLY: &
    Gram, &
    Centimeter, &
    Erg, &
    Second, &
    Gauss
  USE EquationOfStateModule_IDEAL, ONLY: &
    Gamma_IDEAL, &
    ComputePressureFromPrimitive_IDEAL
  USE MHD_UtilitiesModule_Relativistic, ONLY: &
    ComputeConserved_MHD_Relativistic, &
    ComputePrimitive_MHD_Relativistic
  USE TimersModule_MHD, ONLY: &
    TimersStart_MHD, &
    TimersStop_MHD, &
    Timer_MHD_BoundaryConditions, &
    Timer_MHD_BC_ApplyBC, &
    Timer_MHD_BC_CopyIn, &
    Timer_MHD_BC_CopyOut
  USE QuadratureModule, ONLY: &
    GetQuadrature

  USE HDF5

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ApplyBoundaryConditions_MHD
  PUBLIC :: ApplyInnerBC_MHD
  PUBLIC :: ApplyOuterBC_MHD

  ! Remote BC handling routines.
  PUBLIC :: SetRemoteBC_MHD
  PUBLIC :: RemoteOffset_MHD
  PUBLIC :: PackRemoteSlabs_MHD
  INTEGER, PARAMETER, PUBLIC :: bcX_Remote = 4

  INTEGER, PUBLIC :: RemoteOffset0    = -1

  INTEGER, PARAMETER, PUBLIC :: iApplyBC_MHD_Both  = 0
  INTEGER, PARAMETER, PUBLIC :: iApplyBC_MHD_Inner = 1
  INTEGER, PARAMETER, PUBLIC :: iApplyBC_MHD_Outer = 2
  INTEGER, PARAMETER, PUBLIC :: iApplyBC_MHD_None  = 3

  ! --- For relativistic shearing disk ---

  REAL(DP), PUBLIC :: ExpD
  REAL(DP), PUBLIC :: ExpE

  CHARACTER(9),  PARAMETER :: &
    OutputDirectory    = '../Output'
  CHARACTER(18), PARAMETER :: &
    MagnetofluidSuffix = 'MagnetofluidFields'
  INTEGER :: FileNumber = 0
  INTEGER :: HDFERR

CONTAINS

  ! Remote BC routines.

  SUBROUTINE SetRemoteBC_MHD( Offset0_Option )

    INTEGER, INTENT(in), OPTIONAL :: Offset0_Option

    IF( PRESENT( Offset0_Option ) ) RemoteOffset0 = Offset0_Option

  END SUBROUTINE SetRemoteBC_MHD

  INTEGER FUNCTION RemoteOffset_MHD( L, RefFactor )

    INTEGER, INTENT(in) :: L
    INTEGER, INTENT(in) :: RefFactor

    IF( RemoteOffset0 .LT. 0 )THEN
      RemoteOffset_MHD = L
    ELSE
      RemoteOffset_MHD = RemoteOffset0 * RefFactor
    END IF

  END FUNCTION RemoteOffset_MHD


  SUBROUTINE PackRemoteSlabs_MHD &                      ! NEW: U spans the whole domain (native)
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iBC_Out, oBC_Out )

    INTEGER,  INTENT(in)  :: iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)  :: G      (1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in)  :: U      (1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in)  :: D      (1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(out) :: iBC_Out(1:,1:,iX_B1(2):,iX_B1(3):,1:) ! feeds the OUTER ghosts
    REAL(DP), INTENT(out) :: oBC_Out(1:,1:,iX_B1(2):,iX_B1(3):,1:) ! feeds the INNER ghosts

    INTEGER :: off, iCM, iX1, iX2, iX3

    off = RemoteOffset_MHD( iX_E0(1) - iX_B0(1) + 1, 1 )

    iBC_Out = Zero ; oBC_Out = Zero                       ! X2/X3 ghost rows unused by the case
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = 1, swX(1)
      ! outer ghost iX_E0+iX1 <- cell iX_E0+iX1-off ; inner ghost iX_B0-iX1 <- cell iX_B0-iX1+off
      ! (off = domain length: cells iX_B0+(iX1-1) and iX_E0-(iX1-1), the same pairs as CASE ( 1 ))
      iBC_Out(:,iX1,iX2,iX3,iCM_B1) = G(:,iX_E0(1)+iX1-off,iX2,iX3,iGF_SqrtGm) &
                                      * U(:,iX_E0(1)+iX1-off,iX2,iX3,iCM_B1) ! raw copy, node order kept
      oBC_Out(:,iX1,iX2,iX3,iCM_B1) = G(:,iX_B0(1)-iX1+off,iX2,iX3,iGF_SqrtGm) &
                                      * U(:,iX_B0(1)-iX1+off,iX2,iX3,iCM_B1)

      iBC_Out(:,iX1,iX2,iX3,iCM_B2) = U(:,iX_E0(1)+iX1-off,iX2,iX3,iCM_B2) ! raw copy, node order kept
      oBC_Out(:,iX1,iX2,iX3,iCM_B2) = U(:,iX_B0(1)-iX1+off,iX2,iX3,iCM_B2)

      iBC_Out(:,iX1,iX2,iX3,iCM_B3) = U(:,iX_E0(1)+iX1-off,iX2,iX3,iCM_B3) ! raw copy, node order kept
      oBC_Out(:,iX1,iX2,iX3,iCM_B3) = U(:,iX_B0(1)-iX1+off,iX2,iX3,iCM_B3)

      iBC_Out(:,iX1,iX2,iX3,iCM_Chi) = U(:,iX_E0(1)+iX1-off,iX2,iX3,iCM_Chi) ! raw copy, node order kept
      oBC_Out(:,iX1,iX2,iX3,iCM_Chi) = U(:,iX_B0(1)-iX1+off,iX2,iX3,iCM_Chi)

    END DO
    END DO
    END DO

  END SUBROUTINE PackRemoteSlabs_MHD


  LOGICAL FUNCTION ApplyInnerBC_MHD( iApplyBC )

    INTEGER, INTENT(in) :: iApplyBC

    ApplyInnerBC_MHD = .FALSE.
    IF( iApplyBC .EQ. iApplyBC_MHD_Inner .OR. &
        iApplyBC .EQ. iApplyBC_MHD_Both ) &
    ApplyInnerBC_MHD = .TRUE.

  END FUNCTION ApplyInnerBC_MHD


  LOGICAL FUNCTION ApplyOuterBC_MHD( iApplyBC )

    INTEGER, INTENT(in) :: iApplyBC

    ApplyOuterBC_MHD = .FALSE.
    IF( iApplyBC .EQ. iApplyBC_MHD_Outer .OR. &
        iApplyBC .EQ. iApplyBC_MHD_Both ) &
    ApplyOuterBC_MHD = .TRUE.

  END FUNCTION ApplyOuterBC_MHD


  SUBROUTINE ApplyBoundaryConditions_MHD &
    ( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC_Option, &
      iBC_Option, oBC_Option )

    REAL(DP), INTENT(in)           :: t
    INTEGER,  INTENT(in)           :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)           :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in)           :: &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(inout)        :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    INTEGER,  INTENT(in), OPTIONAL :: &
      iApplyBC_Option(3)

    INTEGER :: iApplyBC(3)

    ! ... existing declarations, plus:
    REAL(DP), INTENT(in), OPTIONAL :: iBC_Option(1:,1:,iX_B1(2):,iX_B1(3):,1:) ! this box's slabs
    REAL(DP), INTENT(in), OPTIONAL :: oBC_Option(1:,1:,iX_B1(2):,iX_B1(3):,1:)
    LOGICAL :: UseRemote, NativeSlabs
    REAL(DP), ALLOCATABLE :: iBC_Remote(:,:,:,:,:)
    REAL(DP), ALLOCATABLE :: oBC_Remote(:,:,:,:,:)

    UseRemote   = ( bcX(1) .EQ. bcX_Remote )
    NativeSlabs = .FALSE.
#ifndef THORNADO_USE_AMREX
    IF( UseRemote .AND. .NOT. PRESENT( iBC_Option ) )THEN ! native: pack from U, on the host,
      IF( .NOT. ALLOCATED( iBC_Remote ) ) &               !   before U goes to the device
        ALLOCATE( iBC_Remote(nDOFX,swX(1),iX_B1(2):iX_E1(2),iX_B1(3):iX_E1(3),nCM), &
                  oBC_Remote(nDOFX,swX(1),iX_B1(2):iX_E1(2),iX_B1(3):iX_E1(3),nCM) )
      CALL PackRemoteSlabs_MHD( iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iBC_Remote, oBC_Remote )
      NativeSlabs = .TRUE.
    END IF
#endif

    CALL TimersStart_MHD( Timer_MHD_BoundaryConditions)

    iApplyBC = iApplyBC_MHD_Both

    IF( PRESENT( iApplyBC_Option ) ) &
      iApplyBC = iApplyBC_Option

    CALL TimersStart_MHD( Timer_MHD_BC_CopyIn )

    CALL TimersStop_MHD( Timer_MHD_BC_CopyIn )

    CALL TimersStart_MHD( Timer_MHD_BC_ApplyBC )

    IF( .NOT. UseRemote )THEN                             ! every other bcX: unchanged
      CALL ApplyBC_MHD_X1( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC(1) )
    ELSE IF( PRESENT( iBC_Option ) .AND. PRESENT( oBC_Option ) )THEN ! AMReX collective fill
      CALL ApplyBC_MHD_X1( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC(1), &
                             iBC_S = iBC_Option, oBC_S = oBC_Option )
    ELSE IF( NativeSlabs )THEN                            ! native
      CALL ApplyBC_MHD_X1( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC(1), &
                             iBC_S = iBC_Remote, oBC_S = oBC_Remote )
    END IF                                                ! else: AMReX per-box caller with
                                                          !   bcX(1) = bcX_Remote and no slabs.
                                                          !   X1 is skipped (CASE ( bcX_Remote )
                                                          !   would read absent iBC_S/oBC_S), so
                                                          !   all X1 ghosts keep the last
                                                          !   collective fill.

    CALL ApplyBC_MHD_X2( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC(2) ) ! unchanged
    CALL ApplyBC_MHD_X3( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC(3) ) ! unchanged

    CALL TimersStop_MHD( Timer_MHD_BC_ApplyBC )

    CALL TimersStart_MHD( Timer_MHD_BC_CopyOut )

    CALL TimersStop_MHD( Timer_MHD_BC_CopyOut )

    IF( NativeSlabs ) DEALLOCATE( iBC_Remote, oBC_Remote )

    CALL TimersStop_MHD( Timer_MHD_BoundaryConditions )

  END SUBROUTINE ApplyBoundaryConditions_MHD


  SUBROUTINE ApplyBC_MHD_X1( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC, iBC_S, oBC_S )

    REAL(DP), INTENT(in)    :: t
    INTEGER,  INTENT(in)    :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3), &
      iApplyBC
    REAL(DP), INTENT(in)    :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in)    :: &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(inout) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)

    CHARACTER(6)   :: FileNumberString
    CHARACTER(256) :: FileName
    CHARACTER(256) :: GroupName
    CHARACTER(256) :: DatasetName

    INTEGER(HID_T) :: FILE_ID

    REAL(DP), ALLOCATABLE :: PressureArr(:), DensityArr(:), V3Arr(:), &
                             AlphaArr(:), PsiArr(:), X1Arr(:)

    REAL(DP) :: P(1:nDOFX,iX_B1(1):iX_E1(1), &
                          iX_B1(2):iX_E1(2), &
                          iX_B1(3):iX_E1(3),1:nPM)

    REAL(DP) :: A(1:nDOFX,iX_B1(1):iX_E1(1), &
                          iX_B1(2):iX_E1(2), &
                          iX_B1(3):iX_E1(3),1:nAM)

    REAL(DP) :: CD_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                             iX_B1(2):iX_E1(2), &
                             iX_B1(3):iX_E1(3))

    REAL(DP) :: CS1_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                              iX_B1(2):iX_E1(2), &
                              iX_B1(3):iX_E1(3))

    REAL(DP) :: CS2_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                              iX_B1(2):iX_E1(2), &
                              iX_B1(3):iX_E1(3))

    REAL(DP) :: CS3_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                              iX_B1(2):iX_E1(2), &
                              iX_B1(3):iX_E1(3))

    REAL(DP) :: CE_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                             iX_B1(2):iX_E1(2), &
                             iX_B1(3):iX_E1(3))

    REAL(DP) :: CNe_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                              iX_B1(2):iX_E1(2), &
                              iX_B1(3):iX_E1(3))

    REAL(DP) :: CB1_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                              iX_B1(2):iX_E1(2), &
                              iX_B1(3):iX_E1(3))

    REAL(DP) :: CB2_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                              iX_B1(2):iX_E1(2), &
                              iX_B1(3):iX_E1(3))

    REAL(DP) :: CB3_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                              iX_B1(2):iX_E1(2), &
                              iX_B1(3):iX_E1(3))

    REAL(DP) :: CChi_I(1:nDOFX,iX_B1(1):iX_E1(1), &
                               iX_B1(2):iX_E1(2), &
                               iX_B1(3):iX_E1(3))

    REAL(DP) :: Dataset3D(iX_B1(1):iX_E1(1)*nNodesX(1), &
                          iX_B1(2):iX_E1(2)*nNodesX(2), &
                          iX_B1(3):iX_E1(3)*nNodesX(3))

    INTEGER  :: nX
    INTEGER  :: iCM, iX1, iX2, iX3
    INTEGER  :: iNX, iNX_L, iNX_R, iNX_0
    INTEGER  :: iNX1, iNX1_L, iNX1_R, &
                iNX2, iNX2_L, iNX2_R, &
                iNX3, iNX3_L, iNX3_R, &
                jNX, jNX1
    REAL(DP) :: X1, X2, X3, &
                X1_L, X1_R, X1_L_C, X1_R_C, X1_I, X1_O
    REAL(DP) :: dX1_L, dX1_R
    REAL(DP) :: V1, V2, V3, VSq, W
    REAL(DP) :: CB1, CB2, CB3, VdotB
    REAL(DP) :: D_0, E_0, R_0, R_q
    REAL(DP), DIMENSION(nNodesX(1)) :: xQ1_L, wQ1_L, xQ1_R, wQ1_R
    REAL(DP), DIMENSION(nNodesX(2)) :: xQ2_L, wQ2_L, xQ2_R, wQ2_R
    REAL(DP), DIMENSION(nNodesX(3)) :: xQ3_L, wQ3_L, xQ3_R, wQ3_R

    REAL(DP), INTENT(in), OPTIONAL :: iBC_S(1:,1:,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in), OPTIONAL :: oBC_S(1:,1:,iX_B1(2):,iX_B1(3):,1:)

    SELECT CASE ( bcX(1) )

    CASE ( 0 ) ! No Boundary Condition

    CASE ( 1 ) ! Periodic

#ifndef THORNADO_USE_AMREX

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM) &
            = U(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM) &
            = U(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

#endif

    CASE ( 2 ) ! Homogeneous

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM) &
            = U(iNX,iX_B0(1),iX2,iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM) &
            = U(iNX,iX_E0(1),iX2,iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE ( 3 ) ! Reflecting

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX1 = ( nNodesX(1) - iNX1 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( jNX1, iNX2, iNX3 )

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_D)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S1) &
              = - U(jNX,iX_B0(1),iX2,iX3,iCM_S1)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S2) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_S2)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S3) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_S3)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_E)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Ne) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX1 = ( nNodesX(1) - iNX1 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( jNX1, iNX2, iNX3 )

            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_D) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_D)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S1) &
              = - U(jNX,iX_E0(1),iX2,iX3,iCM_S1)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S2) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_S2)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S3) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_S3)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_E) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_E)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_Ne) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

    CASE ( 30 ) ! Reflecting (Inner), Zero (Outer)

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)

            DO iNX3 = 1, nNodesX(3)
            DO iNX2 = 1, nNodesX(2)
            DO iNX1 = 1, nNodesX(1)

              jNX1 = ( nNodesX(1) - iNX1 ) + 1

              iNX = NodeNumberX( iNX1, iNX2, iNX3 )
              jNX = NodeNumberX( jNX1, iNX2, iNX3 )

              U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
                = + U(jNX,iX_B0(1),iX2,iX3,iCM_D)
              U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S1) &
                = - U(jNX,iX_B0(1),iX2,iX3,iCM_S1)
              U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S2) &
                = + U(jNX,iX_B0(1),iX2,iX3,iCM_S2)
              U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S3) &
                = + U(jNX,iX_B0(1),iX2,iX3,iCM_S3)
              U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
                = + U(jNX,iX_B0(1),iX2,iX3,iCM_E)
              U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Ne) &
                = + U(jNX,iX_B0(1),iX2,iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

    CASE ( 31 ) ! Reflecting (Inner), Homogeneous (Outer)

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX1 = ( nNodesX(1) - iNX1 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( jNX1, iNX2, iNX3 )

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_D)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S1) &
              = - U(jNX,iX_B0(1),iX2,iX3,iCM_S1)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S2) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_S2)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S3) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_S3)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_E)
            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Ne) &
              = + U(jNX,iX_B0(1),iX2,iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

     ! --- Outer Boundary ---

     IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM) &
              = U(iNX,iX_E0(1),iX2,iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE ( 23 ) ! Homogeneous (Inner), Reflecting (Outer)

     ! --- Inner Boundary ---

     IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM) &
              = U(iNX,iX_B0(1),iX2,iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX1 = ( nNodesX(1) - iNX1 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( jNX1, iNX2, iNX3 )

            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_D) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_D)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S1) &
              = - U(jNX,iX_E0(1),iX2,iX3,iCM_S1)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S2) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_S2)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S3) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_S3)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_E) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_E)
            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_Ne) &
              = + U(jNX,iX_E0(1),iX2,iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

    CASE ( 11 ) ! Custom BCs for Accretion Problem

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        ASSOCIATE( X1_C  => MeshX(1) % Center, &
                   dX1   => MeshX(1) % Width,  &
                   eta_q => MeshX(1) % Nodes )

        R_0 = X1_C(1) + dX1(1) * eta_q(1)

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            iNX   = NodeNumberX( iNX1, iNX2, iNX3 )
            iNX_0 = NodeNumberX( 1,       iNX2, iNX3 )

            D_0 = U(iNX_0,1,iX2,iX3,iCM_D)
            E_0 = U(iNX_0,1,iX2,iX3,iCM_E)

            R_q = NodeCoordinate &
                    ( X1_C( iX_B0(1) - iX1 ), dX1( iX_B0(1) - iX1 ), &
                      eta_q( iNX1 ) )

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
              = D_0 * ( R_0 / R_q )**3

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
              = E_0 * ( R_0 / R_q )**4

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

        END ASSOCIATE

      END IF

    CASE ( 100 ) ! Custom BCs for Relativistic SAS Problem

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        ASSOCIATE( X1_C  => MeshX(1) % Center, &
                   dX1   => MeshX(1) % Width,  &
                   eta_q => MeshX(1) % Nodes )

        R_0 = X1_C(1) + dX1(1) * eta_q(1)

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            iNX   = NodeNumberX( iNX1, iNX2, iNX3 )
            iNX_0 = NodeNumberX( 1,       iNX2, iNX3 )

            D_0 = U(iNX_0,1,iX2,iX3,iCM_D)
            E_0 = U(iNX_0,1,iX2,iX3,iCM_E)

            R_q = NodeCoordinate &
                    ( X1_C( iX_B0(1) - iX1 ), dX1( iX_B0(1) - iX1 ), &
                      eta_q( iNX1 ) )

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
              = D_0 * ( R_0 / R_q )**( ExpD )

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
              = E_0 * ( R_0 / R_q )**( ExpE )

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

        END ASSOCIATE

      END IF

    CASE ( 12 ) ! No Boundary Condition (Inner), Homogeneous (Outer)

     ! --- Outer Boundary ---

     IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM) &
              = U(iNX,iX_E0(1),iX2,iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE( 41 ) ! BCs for constant rotation, 'shearing disk'-like problem

      ASSOCIATE( X1_C => MeshX(1) % Center, &
                 dX1  => MeshX(1) % Width )

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM   = 1, nCM
        DO iX3   = iX_B0(3), iX_E0(3)
        DO iX2   = iX_B0(2), iX_E0(2)
        DO iX1   = 1, swX(1)
        DO iNX_L = 1, nDOFX

          ! Only BCs for B^{3}, others are initial values.

          IF( ( iCM .EQ. 7 ) .OR. ( iCM .EQ. 9 ) )THEN

            ! Get necessary cell and node values for the ghost cell (L)
            ! and the first compute cell (R).

            iNX1_L = NodeNumberTableX(1,iNX_L)
            X1_L   = NodeCoordinate( MeshX(1), iX_B0(1)-iX1, iNX1_L )

            X1_R_C = X1_C(iX_B0(1))
            dX1_R  = dX1 (iX_B0(1))

            ! Get the quadrature weights and points for the first compute
            ! cell (R).

            CALL GetQuadrature( nNodesX(1), xQ1_R, wQ1_R, 'Gaussian' )
            CALL GetQuadrature( nNodesX(2), xQ2_R, wQ2_R, 'Gaussian' )
            CALL GetQuadrature( nNodesX(3), xQ3_R, wQ3_R, 'Gaussian' )

            U(iNX_L,iX_B0(1)-iX1,iX2,iX3,iCM) = Zero

            DO iNX_R = 1, nDOFX

              ! Get node numbers for the first compute cell (R).

              iNX1_R = NodeNumberTableX(1,iNX_R)
              iNX2_R = NodeNumberTableX(2,iNX_R)
              iNX3_R = NodeNumberTableX(3,iNX_R)

              ! Set each ghost cell (L) node to the cell average of
              ! r * B^{3} in the first compute cell (R).

              U(iNX_L,iX_B0(1)-iX1,iX2,iX3,iCM) &
                = U(iNX_L,iX_B0(1)-iX1,iX2,iX3,iCM) &
                  + ( One / X1_L ) * ( One / X1_R_C ) &
                    * wQ1_R(iNX1_R) * wQ2_R(iNX2_R) * wQ3_R(iNX3_R) &
                    * ( X1_R_C + dX1_R * xQ1_R(iNX1_R) )**2 &
                    * U(iNX_R,iX_B0(1),iX2,iX3,iCM)

            END DO

          END IF

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM   = 1, nCM
        DO iX3   = iX_B0(3), iX_E0(3)
        DO iX2   = iX_B0(2), iX_E0(2)
        DO iX1   = 1, swX(1)
        DO iNX_R = 1, nDOFX

           ! Only BCs for B^{3}, others are initial values.

          IF( ( iCM .EQ. 7 ) .OR. ( iCM .EQ. 9 ) )THEN

            ! Get necessary cell and node values for the ghost cell (R)
            ! and the first compute cell (L).

            iNX1_R = NodeNumberTableX(1,iNX_R)
            X1_R   = NodeCoordinate( MeshX(1), iX_E0(1)+iX1, iNX1_R )

            X1_L_C = X1_C(iX_E0(1))
            dX1_L  = dX1 (iX_E0(1))

            ! Get the quadrature weights and points for the last compute
            ! cell (L).

            CALL GetQuadrature( nNodesX(1), xQ1_L, wQ1_L, 'Gaussian' )
            CALL GetQuadrature( nNodesX(2), xQ2_L, wQ2_L, 'Gaussian' )
            CALL GetQuadrature( nNodesX(3), xQ3_L, wQ3_L, 'Gaussian' )

            U(iNX_R,iX_E0(1)+iX1,iX2,iX3,iCM) = Zero

            DO iNX_L = 1, nDOFX

              ! Get node numbers for the last compute cell (L).

              iNX1_L = NodeNumberTableX(1,iNX_L)
              iNX2_L = NodeNumberTableX(2,iNX_L)
              iNX3_L = NodeNumberTableX(3,iNX_L)

              ! Set each ghost cell (R) node to the cell average of
              ! r * B^{3} in the last compute cell (L).

              U(iNX_R,iX_E0(1)+iX1,iX2,iX3,iCM) &
                = U(iNX_R,iX_E0(1)+iX1,iX2,iX3,iCM) &
                  + ( One / X1_R ) * ( One / X1_L_C ) &
                    * wQ1_L(iNX1_L) * wQ2_L(iNX2_L) * wQ3_L(iNX3_L) &
                    * ( X1_L_C + dX1_L * xQ1_L(iNX1_L) )**2 &
                    * U(iNX_L,iX_E0(1),iX2,iX3,iCM)

            END DO

          END IF

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      END ASSOCIATE

    CASE( 42 ) ! Periodic in all fields except cleaning field = 0.

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          IF( iCM .NE. iCM_Chi )THEN

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM) &
              = U(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM)

          ELSE

            U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM) &
              = Zero

          END IF

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          IF( iCM .NE. iCM_Chi )THEN

            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM) &
              = U(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM)

          ELSE

            U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM) &
              = Zero

          END IF

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

!    CASE( 44 ) ! Custom BCs for relativistic shearing disk.
!
!      ! --- Inner Boundary --
!
!      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN
!
!        DO iX3 = iX_B0(3), iX_E0(3)
!        DO iX2 = iX_B0(2), iX_E0(2)
!        DO iX1 = 1, swX(1)
!        DO iNX = 1, nDOFX
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_D) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_D)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S1) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_HS1) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EMS1) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_S1)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S2) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_HS2) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EMS2) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_S2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S3) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_HS3) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EMS3) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_S3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_HE) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EME) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_E)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B1) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B1) &
!              / G(iNX,iX_B0(1),iX2,iX3,iGF_SqrtGm)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B2) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B3) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Chi) &
!            = U(iNX,iX_B0(1),iX2,iX3,iCM_Chi)
!
!        END DO
!        END DO
!        END DO
!        END DO
!
!      END IF
!
!        ! --- Outer Boundary --
!
!     IF( ApplyOuterBC_MHD( iApplyBC ) )THEN
!
!       DO iX3 = iX_B0(3), iX_E0(3)
!       DO iX2 = iX_B0(2), iX_E0(2)
!       DO iX1 = 1, swX(1)
!       DO iNX = 1, nDOFX
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_D) &
!           = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_D) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_D)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S1) &
!           = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_HS1) &
!             + D(iNX,iX_E0(1),iX2,iX3,iDM_EMS1) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_S1)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S2) &
!           = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_HS2) &
!             + D(iNX,iX_E0(1),iX2,iX3,iDM_EMS2) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_S2)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S3) &
!           = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_HS3) &
!             + D(iNX,iX_E0(1),iX2,iX3,iDM_EMS3) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_S3)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_E) &
!           = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_HE) &
!             + D(iNX,iX_E0(1),iX2,iX3,iDM_EME) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_E)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B1) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B1) &
!             / G(iNX,iX_E0(1),iX2,iX3,iGF_SqrtGm)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B2) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B3) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_Chi) &
!           = U(iNX,iX_E0(1),iX2,iX3,iCM_Chi)
!
!       END DO
!       END DO
!       END DO
!       END DO
!
!      END IF
!
!    CASE( 443 ) ! Custom BCs for relativistic shearing disk.
!
!      ! --- Inner Boundary --
!
!      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN
!
!        DO iX3 = iX_B0(3), iX_E0(3)
!        DO iX2 = iX_B0(2), iX_E0(2)
!        DO iX1 = 1, swX(1)
!        DO iNX = 1, nDOFX
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_D) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_D)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S1) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_S1) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_S1)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S2) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_S2) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_S2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S3) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_S3) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_S3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_E) &
!              + oBC(iNX,iX1,iX2,iX3,iCM_E)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B1) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B1) &
!              / G(iNX,iX_B0(1)-iX1,iX2,iX3,iGF_SqrtGm)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B2) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B3) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Chi) &
!            = U(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_Chi)
!
!        END DO
!        END DO
!        END DO
!        END DO
!
!      END IF
!
!        ! --- Outer Boundary --
!
!     IF( ApplyOuterBC_MHD( iApplyBC ) )THEN
!
!       DO iX3 = iX_B0(3), iX_E0(3)
!       DO iX2 = iX_B0(2), iX_E0(2)
!       DO iX1 = 1, swX(1)
!       DO iNX = 1, nDOFX
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_D) &
!           = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_D) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_D)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S1) &
!           = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_S1) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_S1)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S2) &
!           = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_S2) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_S2)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S3) &
!           = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_S3) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_S3)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_E) &
!           = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_E) &
!             + iBC(iNX,iX1,iX2,iX3,iCM_E)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B1) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B1) &
!             / G(iNX,iX_E0(1)+iX1,iX2,iX3,iGF_SqrtGm)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B2) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B3) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_Chi) &
!           = U(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_Chi)
!
!       END DO
!       END DO
!       END DO
!       END DO
!
!      END IF
!
!
!    CASE( 453 ) ! Custom BCs for relativistic shearing disk.
!
!      ! --- Inner Boundary --
!
!      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN
!
!        DO iX3 = iX_B0(3), iX_E0(3)
!        DO iX2 = iX_B0(2), iX_E0(2)
!        DO iX1 = 1, swX(1)
!        DO iNX = 1, nDOFX
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_D)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S1) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_S1)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S2) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_S2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S3) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_S3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
!            = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_E)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B1) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B1) &
!              / G(iNX,iX_B0(1)-iX1,iX2,iX3,iGF_SqrtGm)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B2) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B3) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Chi) &
!            = U(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_Chi)
!
!        END DO
!        END DO
!        END DO
!        END DO
!
!      END IF
!
!      ! --- Outer Boundary --
!
!      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN
!
!        DO iX3 = iX_B0(3), iX_E0(3)
!        DO iX2 = iX_B0(2), iX_E0(2)
!        DO iX1 = 1, swX(1)
!        DO iNX = 1, nDOFX
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_D) &
!            = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_D)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S1) &
!            = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_S1)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S2) &
!            = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_S2)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S3) &
!            = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_S3)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_E) &
!            = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_E)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B1) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B1) &
!             / G(iNX,iX_E0(1)+iX1,iX2,iX3,iGF_SqrtGm)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B2) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B3) &
!           = iBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!         U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_Chi) &
!           = U(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_Chi)
!
!        END DO
!        END DO
!        END DO
!        END DO
!
!      END IF
!
!    CASE( 45 ) ! Custom BCs for relativistic shearing disk.
!
!      ! --- Inner Boundary --
!
!      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN
!
!        DO iX3 = iX_B0(3), iX_E0(3)
!        DO iX2 = iX_B0(2), iX_E0(2)
!        DO iX1 = 1, swX(1)
!        DO iNX = 1, nDOFX
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_D)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S1) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_S1) &
!              - D(iNX,iX_B0(1),iX2,iX3,iDM_IC_EMS1) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EMS1)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S2) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_S2) &
!              - D(iNX,iX_B0(1),iX2,iX3,iDM_IC_EMS2) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EMS2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_S3) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_S3) &
!              - D(iNX,iX_B0(1),iX2,iX3,iDM_IC_EMS3) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EMS3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_E) &
!            = D(iNX,iX_B0(1),iX2,iX3,iDM_IC_E) &
!              - D(iNX,iX_B0(1),iX2,iX3,iDM_IC_EME) &
!              + D(iNX,iX_B0(1),iX2,iX3,iDM_EME)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B1) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B1) &
!              / G(iNX,iX_B0(1),iX2,iX3,iGF_SqrtGm)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B2) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B3) &
!            = oBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Chi) &
!            = U(iNX,iX_B0(1),iX2,iX3,iCM_Chi)
!
!        END DO
!        END DO
!        END DO
!        END DO
!
!      END IF
!
!      ! --- Outer Boundary --
!
!      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN
!
!        DO iX3 = iX_B0(3), iX_E0(3)
!        DO iX2 = iX_B0(2), iX_E0(2)
!        DO iX1 = 1, swX(1)
!        DO iNX = 1, nDOFX
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_D) &
!            = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_D)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S1) &
!            = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_S1) &
!              - D(iNX,iX_E0(1),iX2,iX3,iDM_IC_EMS1) &
!              + D(iNX,iX_E0(1),iX2,iX3,iDM_EMS1)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S2) &
!            = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_S2) &
!              - D(iNX,iX_E0(1),iX2,iX3,iDM_IC_EMS2) &
!              + D(iNX,iX_E0(1),iX2,iX3,iDM_EMS2)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_S3) &
!            = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_S3) &
!              - D(iNX,iX_E0(1),iX2,iX3,iDM_IC_EMS3) &
!              + D(iNX,iX_E0(1),iX2,iX3,iDM_EMS3)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_E) &
!            = D(iNX,iX_E0(1),iX2,iX3,iDM_IC_E) &
!              - D(iNX,iX_E0(1),iX2,iX3,iDM_IC_EME) &
!              + D(iNX,iX_E0(1),iX2,iX3,iDM_EME)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B1) &
!            = iBC(iNX,iX1,iX2,iX3,iCM_B1) &
!              / G(iNX,iX_E0(1),iX2,iX3,iGF_SqrtGm)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B2) &
!            = iBC(iNX,iX1,iX2,iX3,iCM_B2)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B3) &
!            = iBC(iNX,iX1,iX2,iX3,iCM_B3)
!
!          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_Chi) &
!            = U(iNX,iX_E0(1),iX2,iX3,iCM_Chi)
!
!        END DO
!        END DO
!        END DO
!        END DO
!
!      END IF

    CASE ( bcX_Remote ) ! RemoteField CM fields from the far end; the rest homogeneous

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN            ! box touches the inner wall
        ! NOTE (GPU): same directives as CASE ( 2 ), with iBC_S/oBC_S and
        !   RemoteField in the PRESENT list.
        DO iX3 = iX_B0(3), iX_E0(3)                       ! valid X2/X3 range, as the other cases
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_D:iCM_E) = D(iNX,iX_B0(1)-iX1,iX2,iX3,iDM_IC_D:iDM_IC_E)
          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B1 ) = oBC_S(iNX,iX1,iX2,iX3,iCM_B1 ) / G(iNX,iX_B0(1)-iX1,iX2,iX3,iGF_SqrtGm)
          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B2 ) = oBC_S(iNX,iX1,iX2,iX3,iCM_B2 )
          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_B3 ) = oBC_S(iNX,iX1,iX2,iX3,iCM_B3 )
          U(iNX,iX_B0(1)-iX1,iX2,iX3,iCM_Chi) = oBC_S(iNX,iX1,iX2,iX3,iCM_Chi)

        END DO
        END DO
        END DO
        END DO
      END IF

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN            ! box touches the outer wall
        ! same loop: ghost iX_E0(1)+iX1 <- iBC_S(iNX,iX1,iX2,iX3,iCM),
        !            homogeneous from iX_E0(1)
        DO iX3 = iX_B0(3), iX_E0(3)                       ! valid X2/X3 range, as the other cases
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = 1, swX(1)
        DO iNX = 1, nDOFX

          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_D:iCM_E) = D(iNX,iX_E0(1)+iX1,iX2,iX3,iDM_IC_D:iDM_IC_E)
          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B1 ) = iBC_S(iNX,iX1,iX2,iX3,iCM_B1 ) / G(iNX,iX_E0(1)+iX1,iX2,iX3,iGF_SqrtGm)
          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B2 ) = iBC_S(iNX,iX1,iX2,iX3,iCM_B2 )
          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_B3 ) = iBC_S(iNX,iX1,iX2,iX3,iCM_B3 )
          U(iNX,iX_E0(1)+iX1,iX2,iX3,iCM_Chi) = iBC_S(iNX,iX1,iX2,iX3,iCM_Chi)

        END DO
        END DO
        END DO
        END DO
      END IF

    CASE DEFAULT

    END SELECT

  END SUBROUTINE ApplyBC_MHD_X1


  SUBROUTINE ApplyBC_MHD_X2( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC )

    REAL(DP), INTENT(in)    :: t
    INTEGER,  INTENT(in)    :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3), &
      iApplyBC
    REAL(DP), INTENT(in)    :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in)    :: &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(inout) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)

    INTEGER :: iCM, iX1, iX2, iX3
    INTEGER :: iNX, iNX1, iNX2, iNX3, jNX, jNX2

    SELECT CASE ( bcX(2) )

    CASE ( 0 ) ! No Boundary Condition

    CASE ( 1 ) ! Periodic

#ifndef THORNADO_USE_AMREX

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM) &
            = U(iNX,iX1,iX_E0(2)-(iX2-1),iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM) &
            = U(iNX,iX1,iX_B0(2)+(iX2-1),iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

#endif

    CASE ( 2 ) ! Homogeneous

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM) &
            = U(iNX,iX1,iX_B0(2),iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM) &
            = U(iNX,iX1,iX_E0(2),iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE ( 3 ) ! Reflecting

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX2 = ( nNodesX(2) - iNX2 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( iNX1, jNX2, iNX3 )

            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_D) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_D)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S1) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_S1)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S2) &
              = - U(jNX,iX1,iX_B0(2),iX3,iCM_S2)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S3) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_S3)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_E) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_E)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_Ne) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX2 = ( nNodesX(2) - iNX2 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( iNX1, jNX2, iNX3 )

            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM_D) &
              = + U(jNX,iX1,iX_E0(2),iX3,iCM_D)
            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM_S1) &
              = + U(jNX,iX1,iX_E0(2),iX3,iCM_S1)
            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM_S2) &
              = - U(jNX,iX1,iX_E0(2),iX3,iCM_S2)
            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM_S3) &
              = + U(jNX,iX1,iX_E0(2),iX3,iCM_S3)
            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM_E) &
              = + U(jNX,iX1,iX_E0(2),iX3,iCM_E)
            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM_Ne) &
              = + U(jNX,iX1,iX_E0(2),iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

    CASE ( 30 ) ! Reflecting (Inner), Zero (Outer)

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX2 = ( nNodesX(2) - iNX2 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( iNX1, jNX2, iNX3 )

            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_D) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_D)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S1) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_S1)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S2) &
              = - U(jNX,iX1,iX_B0(2),iX3,iCM_S2)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S3) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_S3)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_E) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_E)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_Ne) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

    CASE ( 31 ) ! Reflecting (Inner), Homogeneous (Outer)

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)

          DO iNX3 = 1, nNodesX(3)
          DO iNX2 = 1, nNodesX(2)
          DO iNX1 = 1, nNodesX(1)

            jNX2 = ( nNodesX(2) - iNX2 ) + 1

            iNX = NodeNumberX( iNX1, iNX2, iNX3 )
            jNX = NodeNumberX( iNX1, jNX2, iNX3 )

            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_D) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_D)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S1) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_S1)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S2) &
              = - U(jNX,iX1,iX_B0(2),iX3,iCM_S2)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_S3) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_S3)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_E) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_E)
            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM_Ne) &
              = + U(jNX,iX1,iX_B0(2),iX3,iCM_Ne)

          END DO
          END DO
          END DO

        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM) &
            = U(iNX,iX1,iX_E0(2),iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE ( 12 ) ! No Boundary Condition (Inner), Homogeneous (Outer)

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM) &
            = U(iNX,iX1,iX_E0(2),iX3,iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE( 42 ) ! Periodic in all fields except cleaning field = 0.

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          IF( iCM .NE. iCM_Chi )THEN

            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM) &
              = U(iNX,iX1,iX_E0(2)-(iX2-1),iX3,iCM)

          ELSE

            U(iNX,iX1,iX_B0(2)-iX2,iX3,iCM) &
              = Zero

          END IF

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = iX_B0(3), iX_E0(3)
        DO iX2 = 1, swX(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          IF( iCM .NE. iCM_Chi )THEN

            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM) &
              = U(iNX,iX1,iX_B0(2)+(iX2-1),iX3,iCM)

          ELSE

            U(iNX,iX1,iX_E0(2)+iX2,iX3,iCM) &
              = Zero

          END IF

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE DEFAULT

    END SELECT

  END SUBROUTINE ApplyBC_MHD_X2


  SUBROUTINE ApplyBC_MHD_X3( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC )

    REAL(DP), INTENT(in)    :: t
    INTEGER,  INTENT(in)    :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3), &
      iApplyBC
    REAL(DP), INTENT(in)    :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in)    :: &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(inout) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)

    INTEGER :: iCM, iX1, iX2, iX3
    INTEGER :: iNX

    SELECT CASE ( bcX(3) )

    CASE ( 0 ) ! No Boundary Condition

    CASE ( 1 ) ! Periodic

#ifndef THORNADO_USE_AMREX

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = 1, swX(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX2,iX_B0(3)-iX3,iCM) &
            = U(iNX,iX1,iX2,iX_E0(3)-(iX3-1),iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = 1, swX(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

            U(iNX,iX1,iX2,iX_E0(3)+iX3,iCM) &
              = U(iNX,iX1,iX2,iX_B0(3)+(iX3-1),iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

#endif

    CASE ( 2 ) ! Homogeneous

      ! --- Inner Boundary ---

      IF( ApplyInnerBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = 1, swX(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX2,iX_B0(3)-iX3,iCM) &
            = U(iNX,iX1,iX2,iX_B0(3),iCM)


        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = 1, swX(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX2,iX_E0(3)+iX3,iCM) &
            = U(iNX,iX1,iX2,iX_E0(3),iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE ( 12 ) ! No Boundary Condition (Inner), Homogeneous (Outer)

      ! --- Outer Boundary ---

      IF( ApplyOuterBC_MHD( iApplyBC ) )THEN

        DO iCM = 1, nCM
        DO iX3 = 1, swX(3)
        DO iX2 = iX_B0(2), iX_E0(2)
        DO iX1 = iX_B0(1), iX_E0(1)
        DO iNX = 1, nDOFX

          U(iNX,iX1,iX2,iX_E0(3)+iX3,iCM) &
            = U(iNX,iX1,iX2,iX_E0(3),iCM)

        END DO
        END DO
        END DO
        END DO
        END DO

      END IF

    CASE DEFAULT

    END SELECT

  END SUBROUTINE ApplyBC_MHD_X3


END MODULE MHD_BoundaryConditionsModule
