MODULE NeutrinoLeptonInteractionsModule

  USE mpi, ONLY: MPI_COMM_WORLD, MPI_COMM_RANK, MPI_INITIALIZED, MPI_ABORT
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64

  USE KindModule, ONLY: DP, Zero, One
  USE UnitsModule, ONLY: BoltzmannConstant, Centimeter, MeV, PlanckConstant, SpeedOfLight
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeElectronChemicalPotential_TABLE, &
    ComputeMuonChemicalPotential_TABLE
  USE NeutrinoOpacitiesComputationModule, ONLY: &
    DiscreteScatteringBalance, DiscretePairBalance, BalanceDiscreteScattering, BalanceDiscretePair
  USE RadiationFieldsModule, ONLY: &
    nSpecies, iNuE, iNuE_Bar, iNuM, iNuM_Bar, iNuT, iNuT_Bar
  USE TwoMoment_RetainedArithmeticModule, ONLY: &
    RetainedReal, Retain, RetainedValue, &
    OPERATOR(+), OPERATOR(-), OPERATOR(*), ASSIGNMENT(=)
#ifdef MICROPHYSICS_WEAKLIB
  USE wlLeptonicTableSourceModule, ONLY: LeptonicTablesReady
  USE wlLeptonicOpacityTableModule, ONLY: LookupMixedLeptonKernels
  USE wlChargedLeptonScatteringTableModule, ONLY: MuonScatteringTableReady,InterpolateMuonScatteringTable
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: &
    InitGeneralScatteringKernels, FinalizeGeneralScatteringKernels, &
    CalculateAllPhout
#endif

  IMPLICIT NONE
  PRIVATE

  INTEGER, PARAMETER, PUBLIC :: iGL_NMS  = 1
  INTEGER, PARAMETER, PUBLIC :: iGL_LFE  = 2
  INTEGER, PARAMETER, PUBLIC :: iGL_LFC  = 3
  INTEGER, PARAMETER, PUBLIC :: iGL_IMD  = 4 ! Both muon charges, resolved by neutrino species.
  INTEGER, PARAMETER, PUBLIC :: nGL      = 4

  INTEGER, PARAMETER :: iProcessMin = 1
  INTEGER, PARAMETER :: iProcessMax = 34
  INTEGER, PARAMETER :: nProcesses  = iProcessMax - iProcessMin + 1
  INTEGER, PARAMETER :: iChannelNu  = 1
  INTEGER, PARAMETER :: iChannelNub = 2

  REAL(DP), PARAMETER :: UnitKernel = One / ( Centimeter * MeV**3 )
  REAL(DP), PARAMETER :: ExponentLimit = LOG( HUGE( One ) ) - One
  REAL(DP), PARAMETER :: PhaseNormalization = One/(PlanckConstant*SpeedOfLight)**3

  LOGICAL :: Initialized = .FALSE.
  LOGICAL :: GeneralKernelWorkspaceInitialized = .FALSE.
  INTEGER :: nE_Global = 0, nX_Global = 0, nSpecies_Global = 0
  INTEGER :: GeneralKernelQuadratureOrder = 0
  INTEGER,  ALLOCATABLE :: IdentityIndex(:)
  REAL(DP), ALLOCATABLE :: EnergyGrid(:)
  REAL(DP), ALLOCATABLE :: GeneralKernelEnergyGrid(:)
  REAL(DP), ALLOCATABLE :: KernelTemperature(:)
  REAL(DP), ALLOCATABLE :: KernelMuElectron(:), KernelMuMuon(:)

  ! Phi_NMS stores the de-excitation kernel for the ordered pair
  ! (min(iE1,iE2),max(iE1,iE2)).  Flavor-changing and inverse-muon-decay
  ! kernels retain both forward and reverse directions explicitly because
  ! their detailed-balance factors contain charged-lepton chemical
  ! potentials.
  REAL(DP), ALLOCATABLE, PUBLIC :: Phi_NMS(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Phi_LFE_F(:,:,:,:), Phi_LFE_R(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Phi_LFC_F(:,:,:,:), Phi_LFC_R(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Phi_IMD_F(:,:,:,:), Phi_IMD_R(:,:,:,:)

  REAL(DP), ALLOCATABLE, PUBLIC :: Chi_GL(:,:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: R_GL(:,:,:,:)
  ! Fluid-gain electron/muon number and comoving energy in code units.
  ! Accumulated from shared events, not from separately reduced species.
  REAL(DP), ALLOCATABLE, PUBLIC :: Source_GL(:,:,:)

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET( nE_Global, nX_Global, nSpecies_Global, &
    !$OMP   IdentityIndex, EnergyGrid, KernelTemperature, &
    !$OMP   KernelMuElectron, KernelMuMuon, &
    !$OMP   Phi_NMS, Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$OMP   Phi_IMD_F, Phi_IMD_R, Chi_GL, R_GL, Source_GL )
#elif defined(THORNADO_OACC)
    !$ACC DECLARE CREATE( nE_Global, nX_Global, nSpecies_Global, &
    !$ACC   IdentityIndex, EnergyGrid, KernelTemperature, &
    !$ACC   KernelMuElectron, KernelMuMuon, &
    !$ACC   Phi_NMS, Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$ACC   Phi_IMD_F, Phi_IMD_R, Chi_GL, R_GL, Source_GL )
#endif

  PUBLIC :: InitializeNeutrinoLeptonInteractions
  PUBLIC :: FinalizeNeutrinoLeptonInteractions
  PUBLIC :: FinalizeNeutrinoLeptonInteractionKernels
  PUBLIC :: ComputeNeutrinoLeptonKernels
  PUBLIC :: ComputeNeutrinoLeptonRates
  PUBLIC :: ComputeNeutrinoLeptonPairingResiduals
  PUBLIC :: GetGeneralLeptonCoefficient
  PUBLIC :: EnsureGeneralKernelWorkspace, CheckLeptonKernelLookup

CONTAINS

  SUBROUTINE CheckLeptonKernelLookup(Code,NE,D,T,Ye,Ym)
    INTEGER(INT64), INTENT(IN) :: Code
    INTEGER, INTENT(IN) :: NE
    REAL(DP), INTENT(IN) :: D(:),T(:),Ye(:),Ym(:)
    INTEGER(INT64) :: Cell
    INTEGER :: X,E1,E3,Ierr
    LOGICAL :: HaveMPI
    IF(Code==0_INT64)RETURN
    Cell=Code-1
    E3=INT(MOD(Cell,INT(NE,INT64)))+1;Cell=Cell/NE
    E1=INT(MOD(Cell,INT(NE,INT64)))+1;X=INT(Cell/NE)+1
    WRITE(*,*) 'Leptonic opacity table lookup failed: point, energy indices ',X,E1,E3
    WRITE(*,*) 'D,T,Ye,Ym (code units): ',D(X),T(X),Ye(X),Ym(X)
    CALL MPI_INITIALIZED(HaveMPI,Ierr)
    IF(HaveMPI)CALL MPI_ABORT(MPI_COMM_WORLD,1,Ierr)
    ERROR STOP 'Leptonic opacity table lookup failed.'
  END SUBROUTINE CheckLeptonKernelLookup


  PURE SUBROUTINE GetGeneralLeptonCoefficient( Process, Species, R, Q, X, Gain, Loss )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: Process, Species, R, Q, X
    REAL(DP), INTENT(out) :: Gain, Loss
    Gain = Zero
    Loss = Zero
    SELECT CASE(Process)
      CASE(iGL_NMS)
        Loss = Phi_NMS(MIN(R,Q),MAX(R,Q),Species,X)
        Gain = Loss
      CASE(iGL_LFE)
        Gain = Phi_LFE_F(Q,R,Species,X)
        Loss = Phi_LFE_R(Q,R,Species,X)
      CASE(iGL_LFC)
        Gain = Phi_LFC_F(Q,R,Species,X)
        Loss = Phi_LFC_R(Q,R,Species,X)
      CASE(iGL_IMD)
        Gain = Phi_IMD_R(R,Q,3-Species,X)
        Loss = Phi_IMD_F(R,Q,3-Species,X)
    END SELECT
  END SUBROUTINE GetGeneralLeptonCoefficient

  SUBROUTINE InitializeNeutrinoLeptonInteractions &
    ( E, nX, nTheta_Option, EnableGeneralInteractions_Option )

    REAL(DP), INTENT(in) :: E(:)
    INTEGER,  INTENT(in) :: nX
    INTEGER,  INTENT(in), OPTIONAL :: nTheta_Option
    LOGICAL,  INTENT(in), OPTIONAL :: EnableGeneralInteractions_Option

    INTEGER :: iX, nTheta
    LOGICAL :: EnableGeneralInteractions

    IF( Initialized ) RETURN

    nE_Global = SIZE(E)
    nX_Global = nX
    nSpecies_Global = nSpecies
    nTheta = 16
    IF( PRESENT(nTheta_Option) ) nTheta = nTheta_Option
    EnableGeneralInteractions = .TRUE.
    IF( PRESENT(EnableGeneralInteractions_Option) ) &
      EnableGeneralInteractions = EnableGeneralInteractions_Option

    ALLOCATE( IdentityIndex(nX_Global), EnergyGrid(nE_Global) )
    EnergyGrid = E
    DO iX = 1, nX_Global
      IdentityIndex(iX) = iX
    END DO
    ALLOCATE( Chi_GL(nE_Global,nSpecies_Global,nX_Global,nGL) )
    ALLOCATE( R_GL  (nE_Global,nSpecies_Global,nX_Global,nGL) )
    ALLOCATE( Source_GL(3,nGL,nX_Global) )

    Chi_GL    = Zero; R_GL      = Zero
    Source_GL = Zero

    IF( EnableGeneralInteractions )THEN
      ALLOCATE( KernelTemperature(nX_Global) )
      ALLOCATE( KernelMuElectron(nX_Global), KernelMuMuon(nX_Global) )
      ALLOCATE( Phi_NMS  (nE_Global,nE_Global,nSpecies_Global,nX_Global) )
      ALLOCATE( Phi_LFE_F(nE_Global,nE_Global,2,nX_Global) )
      ALLOCATE( Phi_LFE_R(nE_Global,nE_Global,2,nX_Global) )
      ALLOCATE( Phi_LFC_F(nE_Global,nE_Global,2,nX_Global) )
      ALLOCATE( Phi_LFC_R(nE_Global,nE_Global,2,nX_Global) )
      ALLOCATE( Phi_IMD_F(nE_Global,nE_Global,2,nX_Global) )
      ALLOCATE( Phi_IMD_R(nE_Global,nE_Global,2,nX_Global) )
      KernelTemperature = Zero
      KernelMuElectron  = Zero
      KernelMuMuon      = Zero
      Phi_NMS   = Zero
      Phi_LFE_F = Zero; Phi_LFE_R = Zero
      Phi_LFC_F = Zero; Phi_LFC_R = Zero
      Phi_IMD_F = Zero; Phi_IMD_R = Zero
#ifdef MICROPHYSICS_WEAKLIB
      CALL EnsureGeneralKernelWorkspace( EnergyGrid, nTheta )
#endif
    END IF

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA MAP( to: IdentityIndex, EnergyGrid, &
    !$OMP   nE_Global, nX_Global, nSpecies_Global, Chi_GL, R_GL, Source_GL )
    IF( EnableGeneralInteractions )THEN
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: KernelTemperature, KernelMuElectron, KernelMuMuon ) &
    !$OMP MAP( alloc: Phi_NMS, Phi_LFE_F, Phi_LFE_R, &
    !$OMP             Phi_LFC_F, Phi_LFC_R, Phi_IMD_F, Phi_IMD_R )
    END IF
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( IdentityIndex, EnergyGrid, &
    !$ACC   nE_Global, nX_Global, nSpecies_Global, Chi_GL, R_GL, Source_GL )
#endif

    Initialized = .TRUE.

  END SUBROUTINE InitializeNeutrinoLeptonInteractions


  SUBROUTINE FinalizeNeutrinoLeptonInteractions

    IF( .NOT. Initialized ) RETURN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( delete: IdentityIndex, EnergyGrid, &
    !$OMP   Chi_GL, R_GL, Source_GL )
    IF( ALLOCATED(KernelTemperature) )THEN
    !$OMP TARGET EXIT DATA MAP( delete: KernelTemperature, &
    !$OMP   KernelMuElectron, KernelMuMuon, Phi_NMS, &
    !$OMP   Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$OMP   Phi_IMD_F, Phi_IMD_R )
    END IF
#elif defined(THORNADO_OACC)
#endif

    DEALLOCATE( IdentityIndex, EnergyGrid, Chi_GL, R_GL, Source_GL )
    IF( ALLOCATED(KernelTemperature) )THEN
      DEALLOCATE( KernelTemperature, KernelMuElectron, KernelMuMuon )
      DEALLOCATE( Phi_NMS, Phi_LFE_F, Phi_LFE_R )
      DEALLOCATE( Phi_LFC_F, Phi_LFC_R, Phi_IMD_F, Phi_IMD_R )
    END IF
    Initialized = .FALSE.
    nE_Global = 0; nX_Global = 0; nSpecies_Global = 0

  END SUBROUTINE FinalizeNeutrinoLeptonInteractions


  SUBROUTINE EnsureGeneralKernelWorkspace( E, nTheta )

    REAL(DP), INTENT(in) :: E(:)
    INTEGER,  INTENT(in) :: nTheta

#ifdef MICROPHYSICS_WEAKLIB
    LOGICAL :: ConfigurationChanged, MPIInitialized
    INTEGER :: iRank, iErr

    IF(LeptonicTablesReady)RETURN
    ConfigurationChanged = GeneralKernelWorkspaceInitialized
    IF( GeneralKernelWorkspaceInitialized )THEN
      ConfigurationChanged &
        =      GeneralKernelQuadratureOrder /= nTheta &
          .OR. SIZE(GeneralKernelEnergyGrid) /= SIZE(E)
      IF( .NOT. ConfigurationChanged ) &
        ConfigurationChanged = ANY( GeneralKernelEnergyGrid /= E )
    END IF

    IF( ConfigurationChanged )THEN
      CALL FinalizeGeneralScatteringKernels
      DEALLOCATE( GeneralKernelEnergyGrid )
      GeneralKernelWorkspaceInitialized = .FALSE.
      GeneralKernelQuadratureOrder = 0
    END IF

    IF( .NOT. GeneralKernelWorkspaceInitialized )THEN
      ALLOCATE( GeneralKernelEnergyGrid(SIZE(E)) )
      GeneralKernelEnergyGrid = E
      GeneralKernelQuadratureOrder = nTheta
      iRank = 0
      CALL MPI_INITIALIZED( MPIInitialized, iErr )
      IF( MPIInitialized ) CALL MPI_COMM_RANK( MPI_COMM_WORLD, iRank, iErr )
      CALL InitGeneralScatteringKernels &
             ( E / MeV, E / MeV, SIZE(E), SIZE(E), nTheta, &
               iProcessMin_Option = iProcessMin, &
               iProcessMax_Option = iProcessMax, &
               Verbose_Option = iRank == 0 )
      GeneralKernelWorkspaceInitialized = .TRUE.
    END IF
#endif

  END SUBROUTINE EnsureGeneralKernelWorkspace


  SUBROUTINE FinalizeNeutrinoLeptonInteractionKernels

#ifdef MICROPHYSICS_WEAKLIB
    IF( GeneralKernelWorkspaceInitialized )THEN
      CALL FinalizeGeneralScatteringKernels
      DEALLOCATE( GeneralKernelEnergyGrid )
      GeneralKernelWorkspaceInitialized = .FALSE.
      GeneralKernelQuadratureOrder = 0
    END IF
#endif

  END SUBROUTINE FinalizeNeutrinoLeptonInteractionKernels


  PURE SUBROUTINE BalanceKernelPair( Forward, Reverse, ExponentValue )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(inout) :: Forward, Reverse
    REAL(DP), INTENT(in) :: ExponentValue

    IF( ExponentValue >= Zero )THEN
      Forward = ScaleByExponential(Reverse,-ExponentValue)
    ELSE
      Reverse = ScaleByExponential(Forward,ExponentValue)
    END IF
  END SUBROUTINE BalanceKernelPair


  SUBROUTINE ComputeNeutrinoLeptonKernels &
    ( D, T, Ye, Ym, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
      IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
      nActive, UnpackIndex )

    REAL(DP), INTENT(in) :: D(:), T(:), Ye(:), Ym(:), F0(:,:,:)
    LOGICAL,  INTENT(in) :: ActiveNMS(:), ActiveLFE(:)
    LOGICAL,  INTENT(in) :: ActiveLFC(:), ActiveIMD(:)
    LOGICAL,  INTENT(in) :: IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD
    INTEGER,  INTENT(in) :: nActive
    INTEGER,  INTENT(in), OPTIONAL :: UnpackIndex(:)

    IF( PRESENT(UnpackIndex) )THEN
      CALL ComputeNeutrinoLeptonKernels_Mapped &
             ( D, T, Ye, Ym, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
               IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
               nActive, UnpackIndex )
    ELSE
      CALL ComputeNeutrinoLeptonKernels_Mapped &
             ( D, T, Ye, Ym, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
               IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
               nActive, IdentityIndex )
    END IF

  END SUBROUTINE ComputeNeutrinoLeptonKernels


  SUBROUTINE ComputeNeutrinoLeptonKernels_Mapped &
    ( D, T, Ye, Ym, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
      IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
      nActive, UnpackIndex )

    REAL(DP), INTENT(in) :: D(:), T(:), Ye(:), Ym(:), F0(:,:,:)
    LOGICAL,  INTENT(in) :: ActiveNMS(:), ActiveLFE(:)
    LOGICAL,  INTENT(in) :: ActiveLFC(:), ActiveIMD(:)
    LOGICAL,  INTENT(in) :: IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD
    INTEGER,  INTENT(in) :: nActive
    INTEGER,  INTENT(in) :: UnpackIndex(:)

    INTEGER(INT64) :: LookupError
    INTEGER  :: iActive, iE1, iE3, iS, iX
    INTEGER  :: iP13, iP25, iP27, iP29, iP31, iP33, iP34
    REAL(DP) :: E1, E3, kT, MuE, MuM, MagnitudeScale
    REAL(DP) :: Phout(nProcesses,1),TablePhi(nProcesses,2)
    LOGICAL :: NeededProcesses(nProcesses),Used(nProcesses),UsePreparedNMS

    LookupError=0_INT64
    UsePreparedNMS=.FALSE.
    iP13 = 13 - iProcessMin + 1
    iP25 = 25 - iProcessMin + 1
    iP27 = 27 - iProcessMin + 1
    iP29 = 29 - iProcessMin + 1
    iP31 = 31 - iProcessMin + 1
    iP33 = 33 - iProcessMin + 1
    iP34 = 34 - iProcessMin + 1
    MagnitudeScale = UnitKernel

    ! Kernel construction is deliberately fused across all requested
    ! reactions.  CalculateAllPhout evaluates the distinct charged-lepton
    ! phase-space integrals once and maps them to every process.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX, MuE, MuM ) &
    !$OMP FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE,UsePreparedNMS, &
    !$OMP               IncludeLFC, IncludeIMD )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG &
    !$ACC PRIVATE( iX, MuE, MuM ) &
    !$ACC FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE,UsePreparedNMS, &
    !$ACC               IncludeLFC, IncludeIMD ) &
    !$ACC PRESENT( D, T, Ye, Ym, ActiveNMS, ActiveLFE, ActiveLFC, &
    !$ACC          ActiveIMD, UnpackIndex, KernelTemperature, &
    !$ACC          KernelMuElectron, KernelMuMuon )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( iX, MuE, MuM ) &
    !$OMP FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE,UsePreparedNMS, &
    !$OMP               IncludeLFC, IncludeIMD )
#endif
    DO iActive = 1, nActive
      iX = UnpackIndex(iActive)

      IF( .NOT. ( (IncludeNMS .AND. ActiveNMS(iX)) .OR. &
                  (IncludeLFE .AND. ActiveLFE(iX)) .OR. &
                  (IncludeLFC .AND. ActiveLFC(iX)) .OR. &
                  (IncludeIMD .AND. ActiveIMD(iX)) ) )THEN
        Phi_NMS(:,:,:,iX)   = Zero
        Phi_LFE_F(:,:,:,iX) = Zero; Phi_LFE_R(:,:,:,iX) = Zero
        Phi_LFC_F(:,:,:,iX) = Zero; Phi_LFC_R(:,:,:,iX) = Zero
        Phi_IMD_F(:,:,:,iX) = Zero; Phi_IMD_R(:,:,:,iX) = Zero
        KernelTemperature(iX) = Zero
        KernelMuElectron (iX) = Zero
        KernelMuMuon     (iX) = Zero
        CYCLE
      END IF

      CALL ComputeElectronChemicalPotential_TABLE &
             ( D(iX), T(iX), Ye(iX), Ym(iX), MuE )
      CALL ComputeMuonChemicalPotential_TABLE &
             ( D(iX), T(iX), Ye(iX), Ym(iX), MuM )
      KernelMuElectron (iX) = MuE / MeV
      KernelMuMuon     (iX) = MuM / MeV
      KernelTemperature(iX) = BoltzmannConstant * T(iX) / MeV
    END DO

#ifdef MICROPHYSICS_WEAKLIB
    UsePreparedNMS=IncludeNMS .AND. MuonScatteringTableReady
    IF(UsePreparedNMS)THEN
      CALL InterpolateMuonScatteringTable(KernelTemperature,KernelMuMuon,ActiveNMS,nActive,UnpackIndex,Phi_NMS,LookupError,MagnitudeScale)
      CALL CheckLeptonKernelLookup(LookupError,nE_Global,D,T,Ye,Ym)
    END IF
#endif
    ! The thermodynamic work above is point-local.  The costly angular and
    ! charged-lepton phase-space integrals are independent for every
    ! (point,E1,E3) tuple and must expose that full parallelism to accelerators.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) MAP(tofrom:LookupError) &
    !$OMP PRIVATE( iX, iS, E1, E3, kT, MuE, MuM, Phout, TablePhi, NeededProcesses, Used ) &
    !$OMP FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE,UsePreparedNMS, &
    !$OMP               IncludeLFC, IncludeIMD )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) COPY(LookupError) &
    !$ACC PRIVATE( iX, iS, E1, E3, kT, MuE, MuM, Phout, TablePhi, NeededProcesses, Used ) &
    !$ACC FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE,UsePreparedNMS, &
    !$ACC               IncludeLFC, IncludeIMD ) &
    !$ACC PRESENT( ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
    !$ACC          UnpackIndex, EnergyGrid, KernelTemperature, &
    !$ACC          KernelMuElectron, KernelMuMuon, Phi_NMS, &
    !$ACC          Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$ACC          Phi_IMD_F, Phi_IMD_R )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iX, iS, E1, E3, kT, MuE, MuM, Phout, TablePhi, NeededProcesses, Used ) &
    !$OMP FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE,UsePreparedNMS, &
    !$OMP               IncludeLFC, IncludeIMD )
#endif
    DO iActive = 1, nActive
    DO iE3 = 1, nE_Global
    DO iE1 = 1, nE_Global
        iX = UnpackIndex(iActive)
        kT  = KernelTemperature(iX)
        MuE = KernelMuElectron(iX)
        MuM = KernelMuMuon(iX)
        IF( kT <= Zero ) CYCLE
        E1 = EnergyGrid(iE1) / MeV
        E3 = EnergyGrid(iE3) / MeV
        NeededProcesses=.FALSE.
        NeededProcesses(13:24)=IncludeNMS .AND. ActiveNMS(iX) .AND. iE1>=iE3 .AND. .NOT.UsePreparedNMS
        NeededProcesses(25:28)=IncludeLFE .AND. ActiveLFE(iX)
        NeededProcesses(29:32)=IncludeLFC .AND. ActiveLFC(iX)
        NeededProcesses(33:34)=IncludeIMD .AND. ActiveIMD(iX)
        IF(IncludeLFE .AND. ActiveLFE(iX))THEN
          NeededProcesses(25)=(E3-E1-MuE+MuM)/kT<Zero
          NeededProcesses(26)=(E1-E3-MuE+MuM)/kT>=Zero
          NeededProcesses(27)=(E3-E1+MuE-MuM)/kT<Zero
          NeededProcesses(28)=(E1-E3+MuE-MuM)/kT>=Zero
        END IF
        IF(IncludeLFC .AND. ActiveLFC(iX))THEN
          NeededProcesses(29)=(E3-E1+MuM-MuE)/kT<Zero
          NeededProcesses(30)=(E1-E3+MuM-MuE)/kT>=Zero
          NeededProcesses(31)=(E3-E1-MuM+MuE)/kT<Zero
          NeededProcesses(32)=(E1-E3-MuM+MuE)/kT>=Zero
        END IF
#ifdef MICROPHYSICS_WEAKLIB
        IF(LeptonicTablesReady)THEN
          CALL LookupMixedLeptonKernels(iProcessMin,iProcessMax,iE1,iE3,E1,E3,kT,MuE,MuM, &
            NeededProcesses,TablePhi,Used,1)
          Phout(:,1)=TablePhi(:,1)
          WHERE(NeededProcesses .AND. .NOT.Used)Phout(:,1)=-One
        ELSE
          CALL CalculateAllPhout &
                 ( iE1, iE3, E1, E3, kT, MuE, MuM, Phout, 1, NeededProcesses )
        END IF
#else
        Phout = Zero
#endif
        IF(ANY(Phout(:,1)<Zero))THEN
#if defined(THORNADO_OMP_OL) || defined(THORNADO_OMP)
    !$OMP ATOMIC WRITE
#elif defined(THORNADO_OACC)
    !$ACC ATOMIC WRITE
#endif
          LookupError=(INT(iX-1,INT64)*nE_Global+iE1-1)*nE_Global+iE3
          CYCLE
        END IF

        IF(.NOT.UsePreparedNMS)THEN
        IF( IncludeNMS .AND. ActiveNMS(iX) )THEN
          DO iS = 1, nSpecies_Global
            IF( iE1 >= iE3 ) &
              Phi_NMS(iE3,iE1,iS,iX) = MagnitudeScale &
                * ( Phout(iP13 + 2 * (iS-1),1) &
                    + Phout(iP13 + 2 * (iS-1) + 1,1) )
          END DO
        ELSE IF( iE1 <= iE3 )THEN
          Phi_NMS(iE1,iE3,:,iX) = Zero
        END IF

        END IF

        IF( IncludeLFE .AND. ActiveLFE(iX) )THEN
          Phi_LFE_F(iE1,iE3,iChannelNu, iX) = MagnitudeScale * Phout(iP25,1)
          Phi_LFE_F(iE1,iE3,iChannelNub,iX) = MagnitudeScale * Phout(iP27,1)
          Phi_LFE_R(iE3,iE1,iChannelNu,iX) = MagnitudeScale * Phout(iP25+1,1)
          Phi_LFE_R(iE3,iE1,iChannelNub,iX) = MagnitudeScale * Phout(iP27+1,1)
        ELSE
          Phi_LFE_F(iE1,iE3,:,iX) = Zero
          Phi_LFE_R(iE1,iE3,:,iX) = Zero
        END IF

        IF( IncludeLFC .AND. ActiveLFC(iX) )THEN
          Phi_LFC_F(iE1,iE3,iChannelNu, iX) = MagnitudeScale * Phout(iP29,1)
          Phi_LFC_F(iE1,iE3,iChannelNub,iX) = MagnitudeScale * Phout(iP31,1)
          Phi_LFC_R(iE3,iE1,iChannelNu,iX) = MagnitudeScale * Phout(iP29+1,1)
          Phi_LFC_R(iE3,iE1,iChannelNub,iX) = MagnitudeScale * Phout(iP31+1,1)
        ELSE
          Phi_LFC_F(iE1,iE3,:,iX) = Zero
          Phi_LFC_R(iE1,iE3,:,iX) = Zero
        END IF

        IF( IncludeIMD .AND. ActiveIMD(iX) )THEN
          Phi_IMD_F(iE1,iE3,iChannelNu, iX) = MagnitudeScale * Phout(iP33,1)
          Phi_IMD_F(iE1,iE3,iChannelNub,iX) = MagnitudeScale * Phout(iP34,1)
          Phi_IMD_R(iE1,iE3,iChannelNu, iX) = MagnitudeScale &
            * ScaleByExponential &
                ( Phout(iP33,1), ( MuM - MuE - E1 - E3 ) / kT )
          Phi_IMD_R(iE1,iE3,iChannelNub,iX) = MagnitudeScale &
            * ScaleByExponential &
                ( Phout(iP34,1), ( MuE - MuM - E1 - E3 ) / kT )
        ELSE
          Phi_IMD_F(iE1,iE3,:,iX) = Zero
          Phi_IMD_R(iE1,iE3,:,iX) = Zero
        END IF
    END DO
    END DO
    END DO

    CALL CheckLeptonKernelLookup(LookupError,nE_Global,D,T,Ye,Ym)

    IF( .NOT. (IncludeLFE .OR. IncludeLFC .OR. IncludeIMD) ) RETURN

    ! Use the same limited neutrino equilibrium as EmAb and the nonlinear solve.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iX, E1, E3, kT, MuE, MuM )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( iX, E1, E3, kT, MuE, MuM ) &
    !$ACC PRESENT( ActiveLFE, ActiveLFC, ActiveIMD, UnpackIndex, EnergyGrid, &
    !$ACC   KernelTemperature, KernelMuElectron, KernelMuMuon, &
    !$ACC   Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, Phi_IMD_F, Phi_IMD_R, F0 )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iX, E1, E3, kT, MuE, MuM )
#endif
    DO iActive = 1, nActive
    DO iE3 = 1, nE_Global
    DO iE1 = 1, nE_Global
      iX = UnpackIndex(iActive)
      kT = KernelTemperature(iX)
      IF( kT <= Zero ) CYCLE
      MuE = KernelMuElectron(iX)
      MuM = KernelMuMuon(iX)
      E1 = EnergyGrid(iE1) / MeV
      E3 = EnergyGrid(iE3) / MeV
      IF( IncludeLFE .AND. ActiveLFE(iX) )THEN
        CALL BalanceKernelPair &
          ( Phi_LFE_F(iE1,iE3,iChannelNu,iX), Phi_LFE_R(iE1,iE3,iChannelNu,iX), &
            (E3-E1-MuE+MuM)/kT )
        CALL BalanceDiscreteScattering &
          ( Phi_LFE_F(iE1,iE3,iChannelNu,iX), Phi_LFE_R(iE1,iE3,iChannelNu,iX), &
            F0(iE1,iNuM,iActive), F0(iE3,iNuE,iActive) )
        CALL BalanceKernelPair &
          ( Phi_LFE_F(iE1,iE3,iChannelNub,iX), Phi_LFE_R(iE1,iE3,iChannelNub,iX), &
            (E3-E1+MuE-MuM)/kT )
        CALL BalanceDiscreteScattering &
          ( Phi_LFE_F(iE1,iE3,iChannelNub,iX), Phi_LFE_R(iE1,iE3,iChannelNub,iX), &
            F0(iE1,iNuM_Bar,iActive), F0(iE3,iNuE_Bar,iActive) )
      END IF
      IF( IncludeLFC .AND. ActiveLFC(iX) )THEN
        CALL BalanceKernelPair &
          ( Phi_LFC_F(iE1,iE3,iChannelNu,iX), Phi_LFC_R(iE1,iE3,iChannelNu,iX), &
            (E3-E1+MuM-MuE)/kT )
        CALL BalanceDiscreteScattering &
          ( Phi_LFC_F(iE1,iE3,iChannelNu,iX), Phi_LFC_R(iE1,iE3,iChannelNu,iX), &
            F0(iE1,iNuM,iActive), F0(iE3,iNuE,iActive) )
        CALL BalanceKernelPair &
          ( Phi_LFC_F(iE1,iE3,iChannelNub,iX), Phi_LFC_R(iE1,iE3,iChannelNub,iX), &
            (E3-E1-MuM+MuE)/kT )
        CALL BalanceDiscreteScattering &
          ( Phi_LFC_F(iE1,iE3,iChannelNub,iX), Phi_LFC_R(iE1,iE3,iChannelNub,iX), &
            F0(iE1,iNuM_Bar,iActive), F0(iE3,iNuE_Bar,iActive) )
      END IF
      IF( IncludeIMD .AND. ActiveIMD(iX) )THEN
        CALL BalanceDiscretePair(Phi_IMD_R(iE1,iE3,iChannelNu,iX),Phi_IMD_F(iE1,iE3,iChannelNu,iX), &
          F0(iE1,iNuE_Bar,iActive),F0(iE3,iNuM,iActive))
        CALL BalanceDiscretePair(Phi_IMD_R(iE1,iE3,iChannelNub,iX),Phi_IMD_F(iE1,iE3,iChannelNub,iX), &
          F0(iE1,iNuE,iActive),F0(iE3,iNuM_Bar,iActive))
      END IF
    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoLeptonKernels_Mapped


  SUBROUTINE ComputeNeutrinoLeptonRates &
    ( T, W2, Dnu, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
      IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
      nActive, UnpackIndex )

    REAL(DP), INTENT(in) :: T(:), W2(:), Dnu(:,:,:), F0(:,:,:)
    LOGICAL,  INTENT(in) :: ActiveNMS(:), ActiveLFE(:)
    LOGICAL,  INTENT(in) :: ActiveLFC(:), ActiveIMD(:)
    LOGICAL,  INTENT(in) :: IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD
    INTEGER,  INTENT(in) :: nActive
    INTEGER,  INTENT(in), OPTIONAL :: UnpackIndex(:)

    IF( PRESENT(UnpackIndex) )THEN
      CALL ComputeNeutrinoLeptonRates_Mapped &
             ( T, W2, Dnu, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
               IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
               nActive, UnpackIndex )
    ELSE
      CALL ComputeNeutrinoLeptonRates_Mapped &
             ( T, W2, Dnu, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
               IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
               nActive, IdentityIndex )
    END IF

  END SUBROUTINE ComputeNeutrinoLeptonRates


  SUBROUTINE ComputeNeutrinoLeptonRates_Mapped &
    ( T, W2, Dnu, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
      IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD, &
      nActive, UnpackIndex )

    REAL(DP), INTENT(in) :: T(:), W2(:), Dnu(:,:,:), F0(:,:,:)
    LOGICAL,  INTENT(in) :: ActiveNMS(:), ActiveLFE(:)
    LOGICAL,  INTENT(in) :: ActiveLFC(:), ActiveIMD(:)
    LOGICAL,  INTENT(in) :: IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD
    INTEGER,  INTENT(in) :: nActive
    INTEGER,  INTENT(in) :: UnpackIndex(:)

    INTEGER :: iActive, iX

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iX ) FIRSTPRIVATE( nActive, IncludeNMS, IncludeLFE, &
    !$OMP   IncludeLFC, IncludeIMD )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG PRIVATE( iX ) &
    !$ACC FIRSTPRIVATE( nActive, IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD ) &
    !$ACC PRESENT( T, W2, Dnu, F0, ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
    !$ACC          UnpackIndex, &
    !$ACC          Chi_GL, R_GL, Source_GL, Phi_NMS, Phi_LFE_F, Phi_LFE_R, &
    !$ACC          Phi_LFC_F, Phi_LFC_R, Phi_IMD_F, Phi_IMD_R )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO PRIVATE( iX ) &
    !$OMP FIRSTPRIVATE( nActive, IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD )
#endif
    DO iActive = 1, nActive
      iX = UnpackIndex(iActive)
      Chi_GL(:,:,iX,:) = Zero
      R_GL  (:,:,iX,:) = Zero
      Source_GL(:,:,iX) = Zero

      IF( IncludeNMS .AND. ActiveNMS(iX) ) &
        CALL ComputeNMSPoint( iX, T(iX), W2, Dnu, F0 )
      IF( IncludeLFE .AND. ActiveLFE(iX) ) &
        CALL ComputeFlavorPoint &
               ( iX, W2, Dnu, Phi_LFE_F, Phi_LFE_R, iGL_LFE )
      IF( IncludeLFC .AND. ActiveLFC(iX) ) &
        CALL ComputeFlavorPoint &
               ( iX, W2, Dnu, Phi_LFC_F, Phi_LFC_R, iGL_LFC )
      IF( IncludeIMD .AND. ActiveIMD(iX) ) &
        CALL ComputeIMDPoint( iX, W2, Dnu )
    END DO

  END SUBROUTINE ComputeNeutrinoLeptonRates_Mapped


  SUBROUTINE ComputeNMSPoint( iX, T, W2, Dnu, F0 )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in) :: iX
    REAL(DP), INTENT(in) :: T, W2(:), Dnu(:,:,:), F0(:,:,:)
    INTEGER :: iE1, iE2, iS
    REAL(DP) :: DetBal, PhiIn, PhiOut, SumChi, SumR, Event
    REAL(DP) :: EnergySource, EnergyCorrection

    EnergySource = Zero
    EnergyCorrection = Zero
    DO iS = 1, nSpecies_Global
    DO iE2 = 1, nE_Global
      SumChi = Zero; SumR = Zero
      DO iE1 = 1, nE_Global
        DetBal = DiscreteScatteringBalance &
          (F0(MIN(iE1,iE2),iS,iX),F0(MAX(iE1,iE2),iS,iX), &
           MIN(EnergyGrid(iE1),EnergyGrid(iE2)),MAX(EnergyGrid(iE1),EnergyGrid(iE2)),T)
        IF( iE1 <= iE2 )THEN
          PhiOut = Phi_NMS(iE1,iE2,iS,iX)
          PhiIn  = PhiOut * DetBal
        ELSE
          PhiIn  = Phi_NMS(iE2,iE1,iS,iX)
          PhiOut = PhiIn * DetBal
        END IF
        SumChi = SumChi + W2(iE1) &
          * ( PhiIn*Dnu(iE1,iS,iX) &
              + PhiOut*(One-Dnu(iE1,iS,iX)) )
        Event = PhiIn*Dnu(iE1,iS,iX)*(One-Dnu(iE2,iS,iX)) &
                  - PhiOut*(One-Dnu(iE1,iS,iX))*Dnu(iE2,iS,iX)
        SumR = SumR + W2(iE1)*Event
        CALL AddInteractionSource &
               ( -0.5_DP*(EnergyGrid(iE2)-EnergyGrid(iE1)) &
                   * ((W2(iE2)*PhaseNormalization)*W2(iE1))*Event, &
                 EnergySource, EnergyCorrection )
      END DO
      Chi_GL(iE2,iS,iX,iGL_NMS) = SumChi
      R_GL  (iE2,iS,iX,iGL_NMS) = SumR
    END DO
    END DO
    Source_GL(3,iGL_NMS,iX) = EnergySource + EnergyCorrection

  END SUBROUTINE ComputeNMSPoint


  SUBROUTINE ComputeFlavorPoint &
    ( iX, W2, Dnu, PhiF, PhiR, iProcess )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in) :: iX, iProcess
    REAL(DP), INTENT(in) :: W2(:), Dnu(:,:,:)
    REAL(DP), INTENT(in) :: PhiF(:,:,:,:), PhiR(:,:,:,:)
    INTEGER :: iChannel, iEa, iEb, iSa, iSb
    REAL(DP) :: Event, Kf, Kr, Fa, Fb, NumberEvent, EventSign
    REAL(DP) :: NumberSource, NumberCorrection, EnergySource, EnergyCorrection

    NumberSource = Zero; NumberCorrection = Zero
    EnergySource = Zero; EnergyCorrection = Zero
    DO iChannel = 1, 2
      EventSign = REAL(3-2*iChannel,DP)
      IF( iChannel == iChannelNu )THEN
        iSa = iNuM;     iSb = iNuE
      ELSE
        iSa = iNuM_Bar; iSb = iNuE_Bar
      END IF
      IF( iSa > nSpecies_Global .OR. iSb > nSpecies_Global ) CYCLE

      DO iEa = 1, nE_Global
        Fa = Dnu(iEa,iSa,iX)
        DO iEb = 1, nE_Global
          Fb = Dnu(iEb,iSb,iX)
          Kf = PhiF(iEa,iEb,iChannel,iX)
          Kr = PhiR(iEa,iEb,iChannel,iX)
          Event = Kf*Fa*(One-Fb) - Kr*Fb*(One-Fa)
          NumberEvent = ((W2(iEa)*PhaseNormalization)*W2(iEb))*Event
          CALL AddInteractionSource &
                 ( EventSign*NumberEvent, NumberSource, NumberCorrection )
          CALL AddInteractionSource &
                 ( (EnergyGrid(iEa)-EnergyGrid(iEb))*NumberEvent, &
                   EnergySource, EnergyCorrection )
          R_GL(iEa,iSa,iX,iProcess) = R_GL(iEa,iSa,iX,iProcess) &
            - W2(iEb)*Event
          R_GL(iEb,iSb,iX,iProcess) = R_GL(iEb,iSb,iX,iProcess) &
            + W2(iEa)*Event
          Chi_GL(iEa,iSa,iX,iProcess) = Chi_GL(iEa,iSa,iX,iProcess) &
            + W2(iEb)*( Kf*(One-Fb) + Kr*Fb )
          Chi_GL(iEb,iSb,iX,iProcess) = Chi_GL(iEb,iSb,iX,iProcess) &
            + W2(iEa)*( Kr*(One-Fa) + Kf*Fa )
        END DO
      END DO
    END DO
    Source_GL(2,iProcess,iX) = NumberSource + NumberCorrection
    Source_GL(1,iProcess,iX) = -Source_GL(2,iProcess,iX)
    Source_GL(3,iProcess,iX) = EnergySource + EnergyCorrection

  END SUBROUTINE ComputeFlavorPoint


  SUBROUTINE ComputeIMDPoint( iX, W2, Dnu )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,  INTENT(in) :: iX
    REAL(DP), INTENT(in) :: W2(:), Dnu(:,:,:)
    INTEGER :: iChannel, iE1, iE3, iS1, iS3
    REAL(DP) :: EventSign
    REAL(DP) :: Kf, Kr, F1, F3
    TYPE(RetainedReal) :: Event, NumberEvent
    TYPE(RetainedReal) :: NumberSource, EnergySource, Rate1, EnergyRow, RowWeight
    ! Damping is a sum of nonnegative terms; signed events retain both words.
    REAL(DP) :: Chi1
    TYPE(RetainedReal) :: Rate3(nE_Global)
    REAL(DP) :: Chi3(nE_Global)

    NumberSource = Zero
    EnergySource = Zero
    DO iChannel = 1, 2
      EventSign = REAL(3-2*iChannel,DP)
      IF( iChannel == iChannelNu )THEN
        iS1 = iNuE_Bar; iS3 = iNuM
      ELSE
        iS1 = iNuE;     iS3 = iNuM_Bar
      END IF
      IF( iS1 > nSpecies_Global .OR. iS3 > nSpecies_Global ) CYCLE
      Rate3 = Zero
      Chi3 = Zero
      DO iE1 = 1, nE_Global
        F1 = Dnu(iE1,iS1,iX)
        Rate1 = Zero
        EnergyRow = Zero
        RowWeight = Retain(W2(iE1))*PhaseNormalization
        Chi1 = Zero
        DO iE3 = 1, nE_Global
          F3 = Dnu(iE3,iS3,iX)
          Kf = Phi_IMD_F(iE1,iE3,iChannel,iX)
          Kr = Phi_IMD_R(iE1,iE3,iChannel,iX)
          Event = ComputeIMDEvent(Kf,Kr,F1,F3)
          NumberEvent = MultiplyIMDEvent(W2(iE3),Event)
          CALL AccumulateIMDEvent(EnergyRow,MultiplyIMDEvent(EnergyGrid(iE3),NumberEvent))
          ! One retained event supplies both species and their fluid source.
          CALL AccumulateIMDEvent(Rate1,NumberEvent,-One)
          CALL AccumulateIMDEvent(Rate3(iE3),MultiplyIMDEvent(W2(iE1),Event),-One)
          Chi1 = Chi1 + W2(iE3)*( Kf*F3 + Kr*(One-F3) )
          Chi3(iE3) = Chi3(iE3) + W2(iE1)*( Kf*F1 + Kr*(One-F1) )
        END DO
        NumberSource = NumberSource - EventSign*(RowWeight*Rate1)
        EnergySource = EnergySource + RowWeight*(EnergyRow-EnergyGrid(iE1)*Rate1)
        R_GL(iE1,iS1,iX,iGL_IMD) = RetainedValue(Rate1)
        Chi_GL(iE1,iS1,iX,iGL_IMD) = Chi1
      END DO
      DO iE3 = 1, nE_Global
        R_GL(iE3,iS3,iX,iGL_IMD) = RetainedValue(Rate3(iE3))
        Chi_GL(iE3,iS3,iX,iGL_IMD) = Chi3(iE3)
      END DO
    END DO
    Source_GL(2,iGL_IMD,iX) = RetainedValue(NumberSource)
    Source_GL(1,iGL_IMD,iX) = -Source_GL(2,iGL_IMD,iX)
    Source_GL(3,iGL_IMD,iX) = RetainedValue(EnergySource)

  END SUBROUTINE ComputeIMDPoint


  PURE FUNCTION ComputeIMDEvent( Kf, Kr, F1, F3 ) RESULT(Event)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Kf, Kr, F1, F3
    TYPE(RetainedReal) :: Event
    REAL(DP) :: H1, H3, L1, L3, P, EP, Q, EQ, R, ER, V, S, E
    REAL(DP) :: SA, SB, AH, BH, AL, BL

    H1 = One-F1
    H3 = One-F3
    L1 = (One-H1)-F1
    L3 = (One-H3)-F3
    P = Kf*F1
    SA = 134217729.0_DP*Kf
    SB = 134217729.0_DP*F1
    AH = SA-(SA-Kf)
    BH = SB-(SB-F1)
    AL = Kf-AH
    BL = F1-BH
    EP = ((AH*BH-P)+AH*BL+AL*BH)+AL*BL
    Q = P*F3
    SA = 134217729.0_DP*P
    SB = 134217729.0_DP*F3
    AH = SA-(SA-P)
    BH = SB-(SB-F3)
    AL = P-AH
    BL = F3-BH
    EQ = ((AH*BH-Q)+AH*BL+AL*BH)+AL*BL
    EQ = EQ+EP*F3
    P = Kr*H1
    SA = 134217729.0_DP*Kr
    SB = 134217729.0_DP*H1
    AH = SA-(SA-Kr)
    BH = SB-(SB-H1)
    AL = Kr-AH
    BL = H1-BH
    EP = ((AH*BH-P)+AH*BL+AL*BH)+AL*BL
    EP = EP+Kr*L1
    R = P*H3
    SA = 134217729.0_DP*P
    SB = 134217729.0_DP*H3
    AH = SA-(SA-P)
    BH = SB-(SB-H3)
    AL = P-AH
    BL = H3-BH
    ER = ((AH*BH-R)+AH*BL+AL*BH)+AL*BL
    ER = (ER+EP*H3)+P*L3
    S = Q-R
    V = S-Q
    E = ((Q-(S-V))-(R+V))+(EQ-ER)
    Event%High = S+E
    V = Event%High-S
    Event%Low = (S-(Event%High-V))+(E-V)
  END FUNCTION ComputeIMDEvent


  PURE FUNCTION MultiplyIMDEvent( Weight, Event ) RESULT(Term)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Weight
    TYPE(RetainedReal), INTENT(in) :: Event
    TYPE(RetainedReal) :: Term
    REAL(DP) :: SA, SB, AH, BH, AL, BL, P, E, V
    P = Weight*Event%High
    SA = 134217729.0_DP*Weight
    SB = 134217729.0_DP*Event%High
    AH = SA-(SA-Weight)
    BH = SB-(SB-Event%High)
    AL = Weight-AH
    BL = Event%High-BH
    E = ((AH*BH-P)+AH*BL+AL*BH)+AL*BL
    E = E+Weight*Event%Low
    Term%High = P+E
    V = Term%High-P
    Term%Low = (P-(Term%High-V))+(E-V)
  END FUNCTION MultiplyIMDEvent


  PURE SUBROUTINE AccumulateIMDEvent( Accumulator, Term, Sign_Option )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(RetainedReal), INTENT(inout) :: Accumulator
    TYPE(RetainedReal), INTENT(in) :: Term
    REAL(DP), INTENT(in), OPTIONAL :: Sign_Option
    REAL(DP) :: B, BL, S, V, E, H, L

    B = Term%High
    BL = Term%Low
    IF( PRESENT(Sign_Option) )THEN
      B = Sign_Option*B
      BL = Sign_Option*BL
    END IF
    S = Accumulator%High+B
    V = S-Accumulator%High
    E = ((Accumulator%High-(S-V))+(B-V))+(Accumulator%Low+BL)
    H = S+E
    V = H-S
    L = (S-(H-V))+(E-V)
    Accumulator%High = H
    Accumulator%Low = L
  END SUBROUTINE AccumulateIMDEvent


  PURE SUBROUTINE AddInteractionSource( Value, Total, Correction )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)    :: Value
    REAL(DP), INTENT(inout) :: Total, Correction
    REAL(DP) :: Next

    Next = Total + Value
    IF( ABS(Total) >= ABS(Value) )THEN
      Correction = Correction + ((Total-Next)+Value)
    ELSE
      Correction = Correction + ((Value-Next)+Total)
    END IF
    Total = Next

  END SUBROUTINE AddInteractionSource


  SUBROUTINE ComputeNeutrinoLeptonPairingResiduals( W2, Residual, MagnitudeScale )

    REAL(DP), INTENT(in)  :: W2(:)
    REAL(DP), INTENT(out) :: Residual(:,:), MagnitudeScale(:,:)

    INTEGER :: iE, iProcess, iS, iX, nX_Output
    REAL(DP) :: A, B

    nX_Output = SIZE( Residual, 2 )

    IF( SIZE(W2)         /= nE_Global .OR. &
        SIZE(Residual,1) /= nGL .OR. &
        SIZE(MagnitudeScale,1)    /= nGL .OR. &
        SIZE(MagnitudeScale,2)    /= nX_Output .OR. &
        nX_Output > nX_Global ) &
      ERROR STOP 'Invalid general-lepton pairing diagnostic shape.'

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
    !$OMP PRIVATE( iE, iProcess, iS, A, B ) MAP( to: W2 ) &
    !$OMP MAP( from: Residual, MagnitudeScale )
#elif defined(THORNADO_OACC)
    !$ACC DATA COPYIN( W2 ) CREATE( Residual, MagnitudeScale )
    !$ACC PARALLEL LOOP GANG PRIVATE( iE, iProcess, iS, A, B ) &
    !$ACC PRESENT( W2, R_GL, Residual, MagnitudeScale )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO PRIVATE( iE, iProcess, iS, A, B )
#endif
    DO iX = 1, nX_Output

      Residual(:,iX) = Zero
      MagnitudeScale   (:,iX) = Zero

      ! NMS must conserve the number of every neutrino species.
      DO iS = 1, nSpecies_Global
        A = Zero; B = Zero
        DO iE = 1, nE_Global
          A = A + W2(iE) * R_GL(iE,iS,iX,iGL_NMS)
          B = B + ABS( W2(iE) * R_GL(iE,iS,iX,iGL_NMS) )
        END DO
        IF( ABS(A) > ABS(Residual(iGL_NMS,iX)) )THEN
          Residual(iGL_NMS,iX) = A
          MagnitudeScale   (iGL_NMS,iX) = B
        END IF
      END DO

      IF( nSpecies_Global >= iNuM_Bar )THEN
        ! LFE and LFC each move one neutrino between electron and muon
        ! flavor.  Check neutrino and antineutrino channels separately so
        ! cancellation between charge-conjugate reactions cannot hide an
        ! error.
        DO iProcess = iGL_LFE, iGL_LFC
          A = Zero; B = Zero
          DO iE = 1, nE_Global
            A = A + W2(iE) &
                  * ( R_GL(iE,iNuE,iX,iProcess) &
                      + R_GL(iE,iNuM,iX,iProcess) )
            B = B + ABS(W2(iE)*R_GL(iE,iNuE,iX,iProcess)) &
                  + ABS(W2(iE)*R_GL(iE,iNuM,iX,iProcess))
          END DO
          Residual(iProcess,iX) = A
          MagnitudeScale   (iProcess,iX) = B

          A = Zero; B = Zero
          DO iE = 1, nE_Global
            A = A + W2(iE) &
                  * ( R_GL(iE,iNuE_Bar,iX,iProcess) &
                      + R_GL(iE,iNuM_Bar,iX,iProcess) )
            B = B + ABS(W2(iE)*R_GL(iE,iNuE_Bar,iX,iProcess)) &
                  + ABS(W2(iE)*R_GL(iE,iNuM_Bar,iX,iProcess))
          END DO
          IF( ABS(A) > ABS(Residual(iProcess,iX)) )THEN
            Residual(iProcess,iX) = A
            MagnitudeScale   (iProcess,iX) = B
          END IF
        END DO

        ! Each IMD charge channel preserves L_e+L_mu.  Again check the two
        ! channels separately.
        A = Zero; B = Zero
        DO iE = 1, nE_Global
          A = A + W2(iE) &
                * ( -R_GL(iE,iNuE_Bar,iX,iGL_IMD) &
                    +R_GL(iE,iNuM,    iX,iGL_IMD) )
          B = B + ABS(W2(iE)*R_GL(iE,iNuE_Bar,iX,iGL_IMD)) &
                + ABS(W2(iE)*R_GL(iE,iNuM,iX,iGL_IMD))
        END DO
        Residual(iGL_IMD,iX) = A
        MagnitudeScale   (iGL_IMD,iX) = B

        A = Zero; B = Zero
        DO iE = 1, nE_Global
          A = A + W2(iE) &
                * ( R_GL(iE,iNuE,    iX,iGL_IMD) &
                    -R_GL(iE,iNuM_Bar,iX,iGL_IMD) )
          B = B + ABS(W2(iE)*R_GL(iE,iNuE,iX,iGL_IMD)) &
                + ABS(W2(iE)*R_GL(iE,iNuM_Bar,iX,iGL_IMD))
        END DO
        IF( ABS(A) > ABS(Residual(iGL_IMD,iX)) )THEN
          Residual(iGL_IMD,iX) = A
          MagnitudeScale   (iGL_IMD,iX) = B
        END IF
      END IF

    END DO
#if defined(THORNADO_OACC)
    !$ACC UPDATE HOST( Residual, MagnitudeScale )
    !$ACC END DATA
#endif

  END SUBROUTINE ComputeNeutrinoLeptonPairingResiduals



  PURE FUNCTION SafeExponential( X ) RESULT( Value )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: X
    REAL(DP) :: Value

    IF( X <= LOG(TINY(One)) )THEN
      Value = Zero
    ELSE
      Value = EXP( MIN(X,ExponentLimit) )
    END IF

  END FUNCTION SafeExponential


  PURE FUNCTION ScaleByExponential( MagnitudeScale, X ) RESULT( Value )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: MagnitudeScale, X
    REAL(DP) :: LogValue, Value

    IF( MagnitudeScale <= Zero )THEN
      Value = Zero
      RETURN
    END IF

    LogValue = LOG( MagnitudeScale ) + X
    IF( LogValue <= LOG(TINY(One)) )THEN
      Value = Zero
    ELSE
      Value = EXP( MIN(LogValue,ExponentLimit) )
    END IF

  END FUNCTION ScaleByExponential

END MODULE NeutrinoLeptonInteractionsModule
