MODULE MF_MHD_BoundaryConditionsModule

  ! --- AMReX Modules ---

  USE ISO_C_BINDING, ONLY: &
    c_associated
  USE amrex_box_module, ONLY: &
    amrex_box
  USE amrex_boxarray_module, ONLY: &
    amrex_boxarray, &
    amrex_boxarray_build, &
    amrex_boxarray_destroy, &
    OPERATOR(==)
  USE amrex_distromap_module, ONLY: &
    amrex_distromap, &
    OPERATOR(==)
  USE amrex_multifab_module, ONLY: &
    amrex_multifab, &
    amrex_multifab_build, &
    amrex_multifab_destroy, &
    amrex_mfiter, &
    amrex_mfiter_build, &
    amrex_mfiter_destroy
  USE amrex_amrcore_module, ONLY: &
    amrex_geom, &
    amrex_ref_ratio
  USE amrex_error_module, ONLY: &
    amrex_abort

  ! --- thornado Modules ---

  USE ProgramHeaderModule, ONLY: &
    swX, &
    nDOFX, &
    bcX
  USE MeshModule, ONLY: &
    MeshX
  USE GeometryFieldsModule, ONLY: &
    nGF, &
    iGF_SqrtGm
  USE MagnetofluidFieldsModule, ONLY: &
    nCM, &
    iCM_B1, &
    iCM_B2, &
    iCM_B3, &
    iCM_Chi, &
    nDM
  USE MHD_BoundaryConditionsModule, ONLY: &
    ApplyBoundaryConditions_MHD, &
    bcX_Remote, &
    RemoteOffset_MHD

  ! --- Local Modules ---

  USE MF_KindModule, ONLY: &
    DP
  USE MF_EdgeMapModule_MHD, ONLY: &
    EdgeMap, &
    ConstructEdgeMap
  USE MF_MeshModule, ONLY: &
    CreateMesh_MF, &
    DestroyMesh_MF
  USE MF_UtilitiesModule_MHD, ONLY: &
    AllocateArray_X, &
    DeallocateArray_X, &
    amrex2thornado_X, &
    thornado2amrex_X
  USE InputParsingModule, ONLY: &
    UseTiling, &
    nLevels, &
    nMaxLevels, &
    IsPeriodic

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ApplyBoundaryConditions_MHD_MF
  PUBLIC :: RefreshRemoteBC_MHD_MF                        ! NEW: collective; called inside SingleLevel
  PUBLIC :: GetRemoteBC_Box_MHD_MF                        ! NEW: per box, not collective
  PUBLIC :: DestroyRemoteBC_MHD_MF 

  REAL(DP), PARAMETER :: Sentinel = HUGE( 1.0_DP )        ! marks ghosts nothing wrote
  INTEGER,  PARAMETER :: nRX = 4                          ! carried fields B1, B2, B3, Chi (= 4)

  TYPE(amrex_multifab), ALLOCATABLE :: MF_RX_SrcM(:)      ! (0:nMaxLevels-1) packed, shifted -offset
  TYPE(amrex_multifab), ALLOCATABLE :: MF_RX_SrcP(:)      ! (0:nMaxLevels-1) packed, shifted +offset
  TYPE(amrex_multifab), ALLOCATABLE :: MF_RX_Dst (:)      ! (0:nMaxLevels-1) receives into X1 ghosts

  INTERFACE ApplyBoundaryConditions_MHD_MF
    MODULE PROCEDURE ApplyBoundaryConditions_MHD_MF_MultiLevel
    MODULE PROCEDURE ApplyBoundaryConditions_MHD_MF_SingleLevel
    MODULE PROCEDURE ApplyBoundaryConditions_MHD_MF_SingleLevel_Box
    MODULE PROCEDURE ApplyBoundaryConditions_MHD_MF_SingleLevel_Box_iLevel
  END INTERFACE ApplyBoundaryConditions_MHD_MF

CONTAINS


    SUBROUTINE RefreshRemoteBC_MHD_MF &                     ! COLLECTIVE: every rank, outside any
    ( iLevel, MF_uGF, MF_uCM )                            !   MFIter loop or OMP region

    INTEGER,              INTENT(in) :: iLevel
    TYPE(amrex_multifab), INTENT(in) :: MF_uGF, MF_uCM    ! the MultiFabs being filled
                                                          !   (MF_U(iS,iLevel), *_tmp, ...);
                                                          !   uDM is not needed: the pack reads G, U
    INTEGER :: off, nC, srcng(3), dstng(3)

    IF( bcX(1) .NE. bcX_Remote ) RETURN                   ! bcX alone turns it on

    IF( .NOT. ALLOCATED( MF_RX_Dst ) )THEN                ! first call: per-level slots
      IF( IsPeriodic(1) ) &                               ! periodic images would add to the shift
        CALL amrex_abort( 'RemoteBC_MHD: set geometry.is_periodic = 0 in X1' )
      ALLOCATE( MF_RX_SrcM(0:nMaxLevels-1), MF_RX_SrcP(0:nMaxLevels-1), &
                MF_RX_Dst (0:nMaxLevels-1) )
    END IF

    IF( .NOT. SameLayout( MF_uGF, MF_uCM ) ) &
      CALL amrex_abort( 'RemoteBC_MHD: uGF/uCM layouts differ' )

    IF( .NOT. c_associated( MF_RX_Dst(iLevel) % p ) )THEN ! first use, after ClearLevel, restart
      CALL BuildLevel( iLevel, MF_uCM )
    ELSE IF( .NOT. SameLayout( MF_uCM, MF_RX_Dst(iLevel) ) )THEN ! regrid / RemakeLevel's *_tmp
      CALL BuildLevel( iLevel, MF_uCM )
    END IF

    off = Offset( iLevel )
    nC  = nRX * nDOFX                                     ! B1, B2, B3, Chi only

    CALL PackSlabs( iLevel, off, MF_uGF, MF_uCM )         ! local, no MPI

    CALL MF_RX_Dst(iLevel) % SetVal( Sentinel )

    srcng = 0                                             ! read valid source cells only
    dstng = 0 ; dstng(1) = swX(1)                         ! write X1 ghosts only
    CALL MF_RX_Dst(iLevel) % parallel_copy &              ! MPI: inner-wall ghosts
           ( MF_RX_SrcM(iLevel), 1, 1, nC, srcng, dstng, amrex_geom(iLevel) )
    CALL MF_RX_Dst(iLevel) % parallel_copy &              ! MPI: outer-wall ghosts
           ( MF_RX_SrcP(iLevel), 1, 1, nC, srcng, dstng, amrex_geom(iLevel) )

  END SUBROUTINE RefreshRemoteBC_MHD_MF


  SUBROUTINE GetRemoteBC_Box_MHD_MF &                     ! per box/tile, NOT collective
    ( iLevel, MFI, iX_B0, iX_E0, iX_B1, iX_E1, iBC_Box, oBC_Box )

    INTEGER,               INTENT(in)  :: iLevel
    TYPE(amrex_mfiter),    INTENT(in)  :: MFI             ! caller's iterator, same layout
    INTEGER,               INTENT(in)  :: iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), ALLOCATABLE, INTENT(out) :: iBC_Box(:,:,:,:,:) ! same layout as native iBC:
    REAL(DP), ALLOCATABLE, INTENT(out) :: oBC_Box(:,:,:,:,:) !   (nDOFX, swX(1), X2, X3, nCM)

    REAL(DP), CONTIGUOUS, POINTER :: w(:,:,:,:)           ! Dst FAB; bounds = FAB box incl. ghosts
    INTEGER :: iCM, iX1, iX2, iX3, c0
    LOGICAL :: AtLo, AtHi

    ALLOCATE( iBC_Box(nDOFX,swX(1),iX_B1(2):iX_E1(2),iX_B1(3):iX_E1(3),nCM) )
    ALLOCATE( oBC_Box(nDOFX,swX(1),iX_B1(2):iX_E1(2),iX_B1(3):iX_E1(3),nCM) )
    iBC_Box = 0.0_DP ; oBC_Box = 0.0_DP                   ! uncarried fields and X2/X3 rows zero,
                                                          !   as PackRemoteSlabs_MHD

    AtLo = ( iX_B0(1) .EQ. amrex_geom(iLevel) % domain % lo(1) ) ! tile touches the inner wall
    AtHi = ( iX_E0(1) .EQ. amrex_geom(iLevel) % domain % hi(1) ) ! tile touches the outer wall
    IF( .NOT. ( AtLo .OR. AtHi ) ) RETURN                 ! interior tile: the case never runs

    w => MF_RX_Dst(iLevel) % DataPtr( MFI )

    DO iCM = iCM_B1, iCM_Chi                              ! the carried block only
    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = 1, swX(1)
      c0 = ( iCM - iCM_B1 ) * nDOFX                       ! exchange layout: carried field, then node
      IF( AtLo ) oBC_Box(:,iX1,iX2,iX3,iCM) = w(iX_B0(1)-iX1,iX2,iX3,c0+1:c0+nDOFX) ! inner ghost
      IF( AtHi ) iBC_Box(:,iX1,iX2,iX3,iCM) = w(iX_E0(1)+iX1,iX2,iX3,c0+1:c0+nDOFX) ! outer ghost
    END DO
    END DO
    END DO
    END DO

    IF( ANY( iBC_Box .EQ. Sentinel ) .OR. ANY( oBC_Box .EQ. Sentinel ) ) & ! debug: a ghost that
      CALL amrex_abort( 'RemoteBC_MHD: unfilled ghost (AMR coverage?)' )   !   nothing wrote

  END SUBROUTINE GetRemoteBC_Box_MHD_MF                   ! caller deallocates both


  SUBROUTINE DestroyRemoteBC_MHD_MF( iLevel_Option )      ! ClearLevel (one level) / finalize (all)

    INTEGER, INTENT(in), OPTIONAL :: iLevel_Option
    INTEGER :: iLevel, iLo, iHi

    IF( .NOT. ALLOCATED( MF_RX_Dst ) ) RETURN             ! never used
    iLo = 0 ; iHi = nMaxLevels-1
    IF( PRESENT( iLevel_Option ) )THEN ; iLo = iLevel_Option ; iHi = iLevel_Option ; END IF
    DO iLevel = iLo, iHi                                  ! destroy on an unbuilt MultiFab is safe
      CALL amrex_multifab_destroy( MF_RX_SrcM(iLevel) )
      CALL amrex_multifab_destroy( MF_RX_SrcP(iLevel) )
      CALL amrex_multifab_destroy( MF_RX_Dst (iLevel) )
    END DO
    IF( .NOT. PRESENT( iLevel_Option ) ) DEALLOCATE( MF_RX_SrcM, MF_RX_SrcP, MF_RX_Dst )

  END SUBROUTINE DestroyRemoteBC_MHD_MF


  !============================================================================
  ! NEW PRIVATE HELPERS
  !============================================================================


  LOGICAL FUNCTION SameLayout( A, B )                     ! same BoxArray and DistributionMapping
    TYPE(amrex_multifab), INTENT(in) :: A, B
    SameLayout = ( A % ba == B % ba ) .AND. ( A % dm == B % dm )
  END FUNCTION SameLayout


  INTEGER FUNCTION Offset( iLevel )                       ! same rule as native, via the core

    INTEGER, INTENT(in) :: iLevel
    INTEGER :: l, L_X1, RefFactor

    RefFactor = 1
    DO l = 0, iLevel-1
      RefFactor = RefFactor * amrex_ref_ratio(l)          ! scalar ratio per level (isotropic)
    END DO
    L_X1   = amrex_geom(iLevel) % domain % hi(1) - amrex_geom(iLevel) % domain % lo(1) + 1
    Offset = RemoteOffset_MHD( L_X1, RefFactor )          ! default: one domain length
    IF( Offset .LT. swX(1) .OR. Offset .GT. L_X1 ) &      ! RemoteOffset_MHD does not check this
      CALL amrex_abort( 'RemoteBC_MHD: need swX(1) <= offset <= domain length' )

  END FUNCTION Offset


  SUBROUTINE BuildLevel( iLevel, MF_ref )                 ! (re)build the three MultiFabs

    INTEGER,              INTENT(in) :: iLevel
    TYPE(amrex_multifab), INTENT(in) :: MF_ref            ! layout to follow (the uCM being filled)
    TYPE(amrex_boxarray) :: BA_M, BA_P
    INTEGER :: off, nC

    off = Offset( iLevel ) ; nC = nRX * nDOFX
    CALL ShiftedBoxArray( MF_ref % ba, 1, -off, BA_M )
    CALL ShiftedBoxArray( MF_ref % ba, 1, +off, BA_P )
    ! amrex_multifab_build destroys the old MultiFab first, so a rebuild needs no extra step
    CALL amrex_multifab_build( MF_RX_SrcM(iLevel), BA_M, MF_ref % dm, nC, 0 ) ! same DM:
    CALL amrex_multifab_build( MF_RX_SrcP(iLevel), BA_P, MF_ref % dm, nC, 0 ) !   box i stays on its rank
    CALL amrex_multifab_build( MF_RX_Dst (iLevel), MF_ref % ba, MF_ref % dm, nC, swX )
    CALL MF_RX_SrcM(iLevel) % SetVal( 0.0_DP )            ! cells outside the packed slabs
    CALL MF_RX_SrcP(iLevel) % SetVal( 0.0_DP )            !   are never garbage
    CALL amrex_boxarray_destroy( BA_M )
    CALL amrex_boxarray_destroy( BA_P )

  END SUBROUTINE BuildLevel


  SUBROUTINE ShiftedBoxArray( BA, iDim, Shift, BA_S )     ! copy of BA translated along iDim

    TYPE(amrex_boxarray), INTENT(in)  :: BA
    INTEGER,              INTENT(in)  :: iDim, Shift
    TYPE(amrex_boxarray), INTENT(out) :: BA_S

    TYPE(amrex_box)      :: BX
    INTEGER, ALLOCATABLE :: bxs(:,:,:)                    ! (1 = lo / 2 = hi, direction, box)
    INTEGER :: i, nB

    nB = BA % nboxes()
    ALLOCATE( bxs(2,3,nB) )
    DO i = 1, nB                                          ! SAME ORDER as BA, so the shared DM pairs up
      BX = BA % get_box( i-1 )                            ! 0-based
      bxs(1,:,i) = BX % lo
      bxs(2,:,i) = BX % hi
      bxs(:,iDim,i) = bxs(:,iDim,i) + Shift
    END DO
    CALL amrex_boxarray_build( BA_S, bxs )                ! resolves to amrex_boxarray_build_bxs
    DEALLOCATE( bxs )

  END SUBROUTINE ShiftedBoxArray


  SUBROUTINE PackSlabs( iLevel, off, MF_uGF, MF_uCM )     ! carried values of the cells that
                                                          !   reach a ghost slab, into the shifted MFs
    INTEGER,              INTENT(in) :: iLevel, off
    TYPE(amrex_multifab), INTENT(in) :: MF_uGF, MF_uCM

    TYPE(amrex_mfiter) :: MFI
    TYPE(amrex_box)    :: BX
    REAL(DP), CONTIGUOUS, POINTER :: uGF(:,:,:,:), uCM(:,:,:,:), sM(:,:,:,:), sP(:,:,:,:)
    INTEGER :: dLo, dHi, iX1, iX2, iX3

    dLo = amrex_geom(iLevel) % domain % lo(1)
    dHi = amrex_geom(iLevel) % domain % hi(1)

    ! inner ghosts [dLo-swX, dLo-1] <- cells [dLo+off-swX, dLo+off-1]  (SrcM, shift -off)
    ! outer ghosts [dHi+1, dHi+swX] <- cells [dHi-off+1,   dHi-off+swX] (SrcP, shift +off)
    ! The same pairs as PackRemoteSlabs_MHD in the core.

    CALL amrex_mfiter_build( MFI, MF_uCM, tiling = .FALSE. )
    DO WHILE( MFI % next() )
      BX  =  MFI % validbox()
      uGF => MF_uGF % DataPtr( MFI )                      ! DataPtr keeps each FAB's own bounds,
      uCM => MF_uCM % DataPtr( MFI )                      !   so index with cell numbers directly
      sM  => MF_RX_SrcM(iLevel) % DataPtr( MFI )          ! shifted FABs: shifted bounds
      sP  => MF_RX_SrcP(iLevel) % DataPtr( MFI )
      DO iX3 = BX % lo(3), BX % hi(3)
      DO iX2 = BX % lo(2), BX % hi(2)
        DO iX1 = MAX( BX % lo(1), dLo+off-swX(1) ), MIN( BX % hi(1), dLo+off-1 ) ! empty off the slab
          CALL PackCell( uGF(iX1,iX2,iX3,:), uCM(iX1,iX2,iX3,:), sM(iX1-off,iX2,iX3,:) )
        END DO
        DO iX1 = MAX( BX % lo(1), dHi-off+1 ), MIN( BX % hi(1), dHi-off+swX(1) )
          CALL PackCell( uGF(iX1,iX2,iX3,:), uCM(iX1,iX2,iX3,:), sP(iX1+off,iX2,iX3,:) )
        END DO
      END DO
      END DO
    END DO
    CALL amrex_mfiter_destroy( MFI )

  END SUBROUTINE PackSlabs


  SUBROUTINE PackCell( g, u, s )                          ! one cell, all nodes; SAME transform as
                                                          !   PackRemoteSlabs_MHD in the core
    REAL(DP), INTENT(in)  :: g(:), u(:)                   ! nGF*nDOFX and nCM*nDOFX components
    REAL(DP), INTENT(out) :: s(:)                         ! nRX*nDOFX components

    INTEGER :: iCM, i0, k0, kG

    kG = ( iGF_SqrtGm - 1 ) * nDOFX
    DO iCM = iCM_B1, iCM_Chi
      i0 = ( iCM - 1 )      * nDOFX                       ! thornado layout in uCM
      k0 = ( iCM - iCM_B1 ) * nDOFX                       ! exchange layout
      IF( iCM .EQ. iCM_B1 )THEN
        s(k0+1:k0+nDOFX) = g(kG+1:kG+nDOFX) * u(i0+1:i0+nDOFX) ! SqrtGm * B1
      ELSE
        s(k0+1:k0+nDOFX) = u(i0+1:i0+nDOFX)               ! B2, B3, Chi raw
      END IF
    END DO
    ! NOTE: the transform now lives in two places (here and PackRemoteSlabs_MHD).
    !   A small PURE function in the core, called by both, would keep them in step.

  END SUBROUTINE PackCell


  SUBROUTINE ApplyBoundaryConditions_MHD_MF_MultiLevel( t, MF_uGF, MF_uCM, MF_uDM )

    REAL(DP),             INTENT(in   ) :: t(0:)
    TYPE(amrex_multifab), INTENT(in   ) :: MF_uGF(0:)
    TYPE(amrex_multifab), INTENT(in   ) :: MF_uDM(0:)
    TYPE(amrex_multifab), INTENT(inout) :: MF_uCM(0:)

    INTEGER :: iLevel

    DO iLevel = 0, nLevels-1

      CALL ApplyBoundaryConditions_MHD_MF( t(iLevel), iLevel, MF_uGF(iLevel), MF_uCM(iLevel), MF_uDM(iLevel) )

    END DO

  END SUBROUTINE ApplyBoundaryConditions_MHD_MF_MultiLevel


  SUBROUTINE ApplyBoundaryConditions_MHD_MF_SingleLevel( t, iLevel, MF_uGF, MF_uCM, MF_uDM )

    REAL(DP),             INTENT(in   ) :: t
    INTEGER             , INTENT(in)    :: iLevel
    TYPE(amrex_multifab), INTENT(in)    :: MF_uGF
    TYPE(amrex_multifab), INTENT(in)    :: MF_uDM
    TYPE(amrex_multifab), INTENT(inout) :: MF_uCM

    TYPE(amrex_mfiter) :: MFI
    TYPE(amrex_box)    :: BX
    TYPE(EdgeMap)      :: Edge_Map

    REAL(DP), CONTIGUOUS, POINTER :: uCM(:,:,:,:)
    REAL(DP), CONTIGUOUS, POINTER :: uDM(:,:,:,:)
    REAL(DP), CONTIGUOUS, POINTER :: uGF(:,:,:,:)
    REAL(DP), ALLOCATABLE         :: U  (:,:,:,:,:)
    REAL(DP), ALLOCATABLE         :: D  (:,:,:,:,:)
    REAL(DP), ALLOCATABLE         :: G  (:,:,:,:,:)

    INTEGER :: iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3), iLo_MF(4)

    REAL(DP), ALLOCATABLE :: iBC_Box(:,:,:,:,:), oBC_Box(:,:,:,:,:)

    CALL RefreshRemoteBC_MHD_MF( iLevel, MF_uGF, MF_uCM ) ! NEW: collective, before the loop;
                                                          !   returns at once unless bcX(1) = 4
    CALL CreateMesh_MF( iLevel, MeshX )
    CALL amrex_mfiter_build( MFI, MF_uCM, tiling = UseTiling )

    DO WHILE( MFI % next() )

      uCM => MF_uCM % DataPtr( MFI )
      uDM => MF_uDM % DataPtr( MFI )
      uGF => MF_uGF % DataPtr( MFI )

      iLo_MF = LBOUND( uCM )

      BX = MFI % tilebox()

      iX_B0 = BX % lo
      iX_E0 = BX % hi
      iX_B1 = BX % lo - swX
      iX_E1 = BX % hi + swX

      CALL AllocateArray_X &
             ( [ 1    , iX_B1(1), iX_B1(2), iX_B1(3), 1   ], &
               [ nDOFX, iX_E1(1), iX_E1(2), iX_E1(3), nCM ], &
               U )

      CALL AllocateArray_X &
             ( [ 1    , iX_B1(1), iX_B1(2), iX_B1(3), 1   ], &
               [ nDOFX, iX_E1(1), iX_E1(2), iX_E1(3), nDM ], &
               D )

      CALL AllocateArray_X &
             ( [ 1    , iX_B1(1), iX_B1(2), iX_B1(3), 1   ], &
               [ nDOFX, iX_E1(1), iX_E1(2), iX_E1(3), nGF ], &
               G )

      CALL amrex2thornado_X( nCM, iX_B1, iX_E1, iLo_MF, iX_B1, iX_E1, uCM, U )

      CALL amrex2thornado_X( nDM, iX_B1, iX_E1, iLo_MF, iX_B1, iX_E1, uDM, D )

      CALL amrex2thornado_X( nGF, iX_B1, iX_E1, iLo_MF, iX_B1, iX_E1, uGF, G )

      ! --- Apply boundary conditions to physical boundaries ---

      CALL ConstructEdgeMap( iLevel, BX, Edge_Map )
      IF( bcX(1) .EQ. bcX_Remote )THEN                    ! NEW
        CALL GetRemoteBC_Box_MHD_MF( iLevel, MFI, iX_B0, iX_E0, iX_B1, iX_E1, iBC_Box, oBC_Box )
        CALL ApplyBoundaryConditions_MHD_MF &             ! resolves to _Box_iLevel
               ( t, iLevel, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, Edge_Map, &
                 iBC_Option = iBC_Box, oBC_Option = oBC_Box )
        DEALLOCATE( iBC_Box, oBC_Box )
      ELSE
        CALL ApplyBoundaryConditions_MHD_MF &             ! existing call, unchanged
               ( t, iLevel, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, Edge_Map )
      END IF

      CALL thornado2amrex_X( nCM, iX_B1, iX_E1, iLo_MF, iX_B1, iX_E1, uCM, U )

      CALL DeallocateArray_X &
             ( [ 1    , iX_B1(1), iX_B1(2), iX_B1(3), 1   ], &
               [ nDOFX, iX_E1(1), iX_E1(2), iX_E1(3), nCM ], &
               U )

      CALL DeallocateArray_X &
             ( [ 1    , iX_B1(1), iX_B1(2), iX_B1(3), 1   ], &
               [ nDOFX, iX_E1(1), iX_E1(2), iX_E1(3), nDM ], &
               D )

     CALL DeallocateArray_X &
             ( [ 1    , iX_B1(1), iX_B1(2), iX_B1(3), 1   ], &
               [ nDOFX, iX_E1(1), iX_E1(2), iX_E1(3), nGF ], &
               G )

    END DO

    CALL amrex_mfiter_destroy( MFI )

  END SUBROUTINE ApplyBoundaryConditions_MHD_MF_SingleLevel


  SUBROUTINE ApplyBoundaryConditions_MHD_MF_SingleLevel_Box &
    ( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, Edge_Map, iBC_Option, oBC_Option )

    REAL(DP),      INTENT(in)    :: t
    INTEGER,       INTENT(in)    :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP),      INTENT(in)    :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP),      INTENT(in)    :: &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP),      INTENT(inout) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    TYPE(EdgeMap), INTENT(in)    :: &
      Edge_Map

    INTEGER :: iApplyBC(3)

    REAL(DP), INTENT(in), OPTIONAL :: iBC_Option(1:,1:,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in), OPTIONAL :: oBC_Option(1:,1:,iX_B1(2):,iX_B1(3):,1:)

    CALL Edge_Map % GetBC( iApplyBC )
    CALL ApplyBoundaryConditions_MHD &                    ! absent stays absent
           ( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC, &
             iBC_Option = iBC_Option, oBC_Option = oBC_Option )


  END SUBROUTINE ApplyBoundaryConditions_MHD_MF_SingleLevel_Box


  SUBROUTINE ApplyBoundaryConditions_MHD_MF_SingleLevel_Box_iLevel &
    ( t, ilevel, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, Edge_Map, iBC_Option, oBC_Option )

    REAL(DP),      INTENT(in)    :: t
    INTEGER,       INTENT(in)    :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3), iLevel
    REAL(DP),      INTENT(in)    :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP),      INTENT(in)    :: &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP),      INTENT(inout) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    TYPE(EdgeMap), INTENT(in)    :: &
      Edge_Map

    REAL(DP), INTENT(in), OPTIONAL :: iBC_Option(1:,1:,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in), OPTIONAL :: oBC_Option(1:,1:,iX_B1(2):,iX_B1(3):,1:)

    INTEGER :: iApplyBC(3)

    CALL Edge_Map % GetBC( iApplyBC )

    CALL ApplyBoundaryConditions_MHD &
           ( t, iX_B0, iX_E0, iX_B1, iX_E1, G, U, D, iApplyBC, iBC_Option = iBC_Option, oBC_Option = oBC_Option )

   END SUBROUTINE ApplyBoundaryConditions_MHD_MF_SingleLevel_Box_iLevel


END MODULE MF_MHD_BoundaryConditionsModule
