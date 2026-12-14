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
#ifdef MICROPHYSICS_WEAKLIB
  USE wlLeptonicTableSourceModule, ONLY: LeptonicTablesReady
  USE wlLeptonicOpacityTableIOModule, ONLY: GetLoadedLeptonicTables, nLeptonicTableProcesses, &
    iLeptonicTable_NMS, iLeptonicTable_LFE, iLeptonicTable_LFC, iLeptonicTable_IMD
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

  ! WeakLib CalculateAllPhout physical process mapping. Each NMS entry
  ! follows the established neutrino species order nu_e,nubar_e,nu_mu,
  ! nubar_mu,nu_tau,nubar_tau; the two arrays scatter on mu- and mu+.
  INTEGER,PARAMETER,PUBLIC :: iNES_NuE_ElectronMinus=1
  INTEGER,PARAMETER,PUBLIC :: iNMS_MuonMinus(6)=[13,15,17,19,21,23]
  INTEGER,PARAMETER,PUBLIC :: iNMS_MuonPlus(6)=[14,16,18,20,22,24]
  INTEGER,PARAMETER,PUBLIC :: iLFE_Nu_Forward=25,iLFE_Nu_Reverse=26
  INTEGER,PARAMETER,PUBLIC :: iLFE_Nub_Forward=27,iLFE_Nub_Reverse=28
  INTEGER,PARAMETER,PUBLIC :: iLFC_Nu_Forward=29,iLFC_Nu_Reverse=30
  INTEGER,PARAMETER,PUBLIC :: iLFC_Nub_Forward=31,iLFC_Nub_Reverse=32
  INTEGER,PARAMETER,PUBLIC :: iIMD_Nu_Forward=33,iIMD_Nub_Forward=34
  INTEGER, PARAMETER :: iProcessMin = iNES_NuE_ElectronMinus
  INTEGER, PARAMETER :: iProcessMax = iIMD_Nub_Forward
  INTEGER, PARAMETER :: nProcesses  = iProcessMax - iProcessMin + 1
  INTEGER, PARAMETER :: iChannelNu  = 1
  INTEGER, PARAMETER :: iChannelNub = 2

  REAL(DP), PARAMETER :: UnitKernel = One / ( Centimeter * MeV**3 )
  REAL(DP), PARAMETER :: ExponentLimit = LOG( HUGE( One ) ) - One
  REAL(DP), PARAMETER :: PhaseNormalization = One/(PlanckConstant*SpeedOfLight)**3

  LOGICAL :: Initialized = .FALSE.
  LOGICAL :: GeneralKernelWorkspaceInitialized = .FALSE.
  LOGICAL :: GeneralLeptonRatesClean = .TRUE.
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
  REAL(DP), ALLOCATABLE, PUBLIC :: ChiLoss_GL(:,:,:,:)
  REAL(DP), ALLOCATABLE, PUBLIC :: R_GL(:,:,:,:)
  ! Fluid-gain electron/muon number and comoving energy in code units.
  ! Accumulated from shared events, not from separately reduced species.
  REAL(DP), ALLOCATABLE, PUBLIC :: Source_GL(:,:,:)

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET( nE_Global, nX_Global, nSpecies_Global, &
    !$OMP   IdentityIndex, EnergyGrid, KernelTemperature, &
    !$OMP   KernelMuElectron, KernelMuMuon, &
    !$OMP   Phi_NMS, Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$OMP   Phi_IMD_F, Phi_IMD_R, Chi_GL, ChiLoss_GL, R_GL, Source_GL )
#elif defined(THORNADO_OACC)
    !$ACC DECLARE CREATE( nE_Global, nX_Global, nSpecies_Global, &
    !$ACC   IdentityIndex, EnergyGrid, KernelTemperature, &
    !$ACC   KernelMuElectron, KernelMuMuon, &
    !$ACC   Phi_NMS, Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$ACC   Phi_IMD_F, Phi_IMD_R, Chi_GL, ChiLoss_GL, R_GL, Source_GL )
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
    E3=INT(MOD(Cell,INT(NE,INT64)))+1
    Cell=Cell/NE
    E1=INT(MOD(Cell,INT(NE,INT64)))+1
    X=INT(Cell/NE)+1
    WRITE(*,*) 'Leptonic opacity table lookup failed: point, energy indices ',X,E1,E3
    WRITE(*,*) 'D,T,Ye,Ym (code units): ',D(X),T(X),Ye(X),Ym(X)
    CALL MPI_INITIALIZED(HaveMPI,Ierr)
    IF(HaveMPI)CALL MPI_ABORT(MPI_COMM_WORLD,1,Ierr)
    BLOCK
      USE mpi, ONLY: MPI_COMM_WORLD,MPI_ABORT
      INTEGER :: AbortStatus
      WRITE(*,'(A)')'Leptonic opacity table lookup failed.'
      CALL MPI_ABORT(MPI_COMM_WORLD,-1,AbortStatus)
    END BLOCK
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
    ( E, nX, nTheta_Option, EnableGeneralInteractions_Option, IncludeProcesses_Option )

    REAL(DP), INTENT(in) :: E(:)
    INTEGER,  INTENT(in) :: nX
    INTEGER,  INTENT(in), OPTIONAL :: nTheta_Option
    LOGICAL,  INTENT(in), OPTIONAL :: EnableGeneralInteractions_Option
    ! IncludeProcesses_Option follows iGL_NMS/iGL_LFE/iGL_LFC/iGL_IMD.
    ! It selects actual physical processes, independently of loaded tables.
    LOGICAL,  INTENT(in), OPTIONAL :: IncludeProcesses_Option(nGL)

    INTEGER :: iX, nTheta
    LOGICAL :: EnableGeneralInteractions
#ifdef MICROPHYSICS_WEAKLIB
    LOGICAL :: RequestedTables(nLeptonicTableProcesses), IncludedProcesses(nGL)
#endif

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
    ALLOCATE( Chi_GL    (nE_Global,nSpecies_Global,nX_Global,nGL) )
    ALLOCATE( ChiLoss_GL(nE_Global,nSpecies_Global,nX_Global,nGL) )
    ALLOCATE( R_GL      (nE_Global,nSpecies_Global,nX_Global,nGL) )
    ALLOCATE( Source_GL (3,nGL,nX_Global) )

    Chi_GL     = Zero
    ChiLoss_GL = Zero
    R_GL       = Zero
    Source_GL  = Zero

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
      Phi_LFE_F = Zero
      Phi_LFE_R = Zero
      Phi_LFC_F = Zero
      Phi_LFC_R = Zero
      Phi_IMD_F = Zero
      Phi_IMD_R = Zero
#ifdef MICROPHYSICS_WEAKLIB
      IncludedProcesses = .TRUE.
      IF( PRESENT(IncludeProcesses_Option) ) IncludedProcesses = IncludeProcesses_Option
      RequestedTables = .FALSE.
      RequestedTables(iLeptonicTable_NMS) = IncludedProcesses(iGL_NMS)
      RequestedTables(iLeptonicTable_LFE) = IncludedProcesses(iGL_LFE)
      RequestedTables(iLeptonicTable_LFC) = IncludedProcesses(iGL_LFC)
      RequestedTables(iLeptonicTable_IMD) = IncludedProcesses(iGL_IMD)
      CALL EnsureGeneralKernelWorkspace( EnergyGrid, nTheta, RequestedTables )
#endif
    END IF

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA MAP( to: IdentityIndex, EnergyGrid, &
    !$OMP   nE_Global, nX_Global, nSpecies_Global, Chi_GL, ChiLoss_GL, R_GL, Source_GL )
    IF( EnableGeneralInteractions )THEN
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: KernelTemperature, KernelMuElectron, KernelMuMuon ) &
    !$OMP MAP( alloc: Phi_NMS, Phi_LFE_F, Phi_LFE_R, &
    !$OMP             Phi_LFC_F, Phi_LFC_R, Phi_IMD_F, Phi_IMD_R )
    END IF
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( IdentityIndex, EnergyGrid, &
    !$ACC   nE_Global, nX_Global, nSpecies_Global, Chi_GL, ChiLoss_GL, R_GL, Source_GL )
#endif

    Initialized = .TRUE.
    GeneralLeptonRatesClean = .TRUE.

  END SUBROUTINE InitializeNeutrinoLeptonInteractions


  SUBROUTINE FinalizeNeutrinoLeptonInteractions

    IF( .NOT. Initialized ) RETURN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( delete: IdentityIndex, EnergyGrid, &
    !$OMP   Chi_GL, ChiLoss_GL, R_GL, Source_GL )
    IF( ALLOCATED(KernelTemperature) )THEN
    !$OMP TARGET EXIT DATA MAP( delete: KernelTemperature, &
    !$OMP   KernelMuElectron, KernelMuMuon, Phi_NMS, &
    !$OMP   Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$OMP   Phi_IMD_F, Phi_IMD_R )
    END IF
#elif defined(THORNADO_OACC)
#endif

    DEALLOCATE( IdentityIndex, EnergyGrid, Chi_GL, ChiLoss_GL, R_GL, Source_GL )
    IF( ALLOCATED(KernelTemperature) )THEN
      DEALLOCATE( KernelTemperature, KernelMuElectron, KernelMuMuon )
      DEALLOCATE( Phi_NMS, Phi_LFE_F, Phi_LFE_R )
      DEALLOCATE( Phi_LFC_F, Phi_LFC_R, Phi_IMD_F, Phi_IMD_R )
    END IF
    Initialized = .FALSE.
    GeneralLeptonRatesClean = .TRUE.
    nE_Global = 0
    nX_Global = 0
    nSpecies_Global = 0

  END SUBROUTINE FinalizeNeutrinoLeptonInteractions


  SUBROUTINE EnsureGeneralKernelWorkspace( E, nTheta, RequestedProcesses_Option )

    REAL(DP), INTENT(in) :: E(:)
    INTEGER,  INTENT(in) :: nTheta
    ! E is the native-energy node sequence; the original WeakLib initializer
    ! receives MeV. RequestedProcesses_Option follows GetLoadedLeptonicTables.
    ! Initialize direct kernels iff a requested process lacks a loaded table.
    ! Loading NES/NMS tables must not suppress direct LFE/LFC/IMD setup.
    LOGICAL, INTENT(in), OPTIONAL :: RequestedProcesses_Option(:)

#ifdef MICROPHYSICS_WEAKLIB
    LOGICAL :: ConfigurationChanged, MPIInitialized
    LOGICAL :: Loaded(nLeptonicTableProcesses), Requested(nLeptonicTableProcesses)
    INTEGER :: iRank, iErr, TableEnergyCount

    Requested = .TRUE.
    IF( PRESENT(RequestedProcesses_Option) ) Requested = RequestedProcesses_Option
    CALL GetLoadedLeptonicTables(Loaded,TableEnergyCount)
    IF( .NOT.ANY(Requested.AND..NOT.Loaded) ) RETURN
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
    LOGICAL :: HasActive

    HasActive = &
      ( IncludeNMS .AND. ANY( ActiveNMS(1:nX_Global) ) ) .OR. &
      ( IncludeLFE .AND. ANY( ActiveLFE(1:nX_Global) ) ) .OR. &
      ( IncludeLFC .AND. ANY( ActiveLFC(1:nX_Global) ) ) .OR. &
      ( IncludeIMD .AND. ANY( ActiveIMD(1:nX_Global) ) )
    IF( .NOT. HasActive ) RETURN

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
    INTEGER  :: iActive, iE1, iE3, iS, iX, TableEnergyCount
    REAL(DP) :: E1, E3, kT, MuE, MuM, MagnitudeScale
    REAL(DP) :: Phout(nProcesses,1), TablePhi(nProcesses,2), DirectPhi(nProcesses,1)
    LOGICAL :: NeededProcesses(nProcesses), TableNeeded(nProcesses), DirectNeeded(nProcesses)
    LOGICAL :: Used(nProcesses), UsePreparedNMS
    LOGICAL :: LoadedTables(nLeptonicTableProcesses)
    LOGICAL :: TableLoadedLFE, TableLoadedLFC, TableLoadedIMD

    LookupError    = 0_INT64
    UsePreparedNMS = .FALSE.
    TableLoadedLFE = .FALSE.
    TableLoadedLFC = .FALSE.
    TableLoadedIMD = .FALSE.
#ifdef MICROPHYSICS_WEAKLIB
    CALL GetLoadedLeptonicTables( LoadedTables, TableEnergyCount )
    TableLoadedLFE = LoadedTables(iLeptonicTable_LFE)
    TableLoadedLFC = LoadedTables(iLeptonicTable_LFC)
    TableLoadedIMD = LoadedTables(iLeptonicTable_IMD)
#endif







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
        Phi_LFE_F(:,:,:,iX) = Zero
        Phi_LFE_R(:,:,:,iX) = Zero
        Phi_LFC_F(:,:,:,iX) = Zero
        Phi_LFC_R(:,:,:,iX) = Zero
        Phi_IMD_F(:,:,:,iX) = Zero
        Phi_IMD_R(:,:,:,iX) = Zero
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
    !$OMP PRIVATE( iX, iS, E1, E3, kT, MuE, MuM, Phout, TablePhi, DirectPhi, &
    !$OMP          NeededProcesses, TableNeeded, DirectNeeded, Used ) &
    !$OMP FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE, UsePreparedNMS, &
    !$OMP               IncludeLFC, IncludeIMD, TableLoadedLFE, TableLoadedLFC, TableLoadedIMD )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) COPY(LookupError) &
    !$ACC PRIVATE( iX, iS, E1, E3, kT, MuE, MuM, Phout, TablePhi, DirectPhi, &
    !$ACC          NeededProcesses, TableNeeded, DirectNeeded, Used ) &
    !$ACC FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE, UsePreparedNMS, &
    !$ACC               IncludeLFC, IncludeIMD, TableLoadedLFE, TableLoadedLFC, TableLoadedIMD ) &
    !$ACC PRESENT( ActiveNMS, ActiveLFE, ActiveLFC, ActiveIMD, &
    !$ACC          UnpackIndex, EnergyGrid, KernelTemperature, &
    !$ACC          KernelMuElectron, KernelMuMuon, Phi_NMS, &
    !$ACC          Phi_LFE_F, Phi_LFE_R, Phi_LFC_F, Phi_LFC_R, &
    !$ACC          Phi_IMD_F, Phi_IMD_R )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iX, iS, E1, E3, kT, MuE, MuM, Phout, TablePhi, DirectPhi, &
    !$OMP          NeededProcesses, TableNeeded, DirectNeeded, Used ) &
    !$OMP FIRSTPRIVATE( nActive, MagnitudeScale, IncludeNMS, IncludeLFE, UsePreparedNMS, &
    !$OMP               IncludeLFC, IncludeIMD, TableLoadedLFE, TableLoadedLFC, TableLoadedIMD )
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
        Phout = Zero
        TableNeeded = .FALSE.
        IF( TableLoadedLFE ) TableNeeded(25:28) = NeededProcesses(25:28)
        IF( TableLoadedLFC ) TableNeeded(29:32) = NeededProcesses(29:32)
        IF( TableLoadedIMD ) TableNeeded(33:34) = NeededProcesses(33:34)
        DirectNeeded = NeededProcesses .AND. .NOT. TableNeeded
        IF( ANY(TableNeeded) )THEN
          CALL LookupMixedLeptonKernels(iProcessMin,iProcessMax,iE1,iE3,E1,E3,kT,MuE,MuM, &
            TableNeeded,TablePhi,Used,1)
          WHERE(TableNeeded) Phout(:,1) = TablePhi(:,1)
          WHERE(TableNeeded .AND. .NOT.Used) Phout(:,1) = -One
        END IF
        IF( ANY(DirectNeeded) )THEN
          CALL CalculateAllPhout &
                 ( iE1, iE3, E1, E3, kT, MuE, MuM, DirectPhi, 1, DirectNeeded )
          WHERE(DirectNeeded) Phout(:,1) = DirectPhi(:,1)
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
                * ( Phout(iNMS_MuonMinus(iS),1) &
                    + Phout(iNMS_MuonPlus(iS),1) )
          END DO
        ELSE IF( iE1 <= iE3 )THEN
          Phi_NMS(iE1,iE3,:,iX) = Zero
        END IF

        END IF

        IF( IncludeLFE .AND. ActiveLFE(iX) )THEN
          Phi_LFE_F(iE1,iE3,iChannelNu, iX) = MagnitudeScale * Phout(iLFE_Nu_Forward,1)
          Phi_LFE_F(iE1,iE3,iChannelNub,iX) = MagnitudeScale * Phout(iLFE_Nub_Forward,1)
          Phi_LFE_R(iE3,iE1,iChannelNu,iX) = MagnitudeScale * Phout(iLFE_Nu_Reverse,1)
          Phi_LFE_R(iE3,iE1,iChannelNub,iX) = MagnitudeScale * Phout(iLFE_Nub_Reverse,1)
        ELSE
          Phi_LFE_F(iE1,iE3,:,iX) = Zero
          Phi_LFE_R(iE1,iE3,:,iX) = Zero
        END IF

        IF( IncludeLFC .AND. ActiveLFC(iX) )THEN
          Phi_LFC_F(iE1,iE3,iChannelNu, iX) = MagnitudeScale * Phout(iLFC_Nu_Forward,1)
          Phi_LFC_F(iE1,iE3,iChannelNub,iX) = MagnitudeScale * Phout(iLFC_Nub_Forward,1)
          Phi_LFC_R(iE3,iE1,iChannelNu,iX) = MagnitudeScale * Phout(iLFC_Nu_Reverse,1)
          Phi_LFC_R(iE3,iE1,iChannelNub,iX) = MagnitudeScale * Phout(iLFC_Nub_Reverse,1)
        ELSE
          Phi_LFC_F(iE1,iE3,:,iX) = Zero
          Phi_LFC_R(iE1,iE3,:,iX) = Zero
        END IF

        IF( IncludeIMD .AND. ActiveIMD(iX) )THEN
          Phi_IMD_F(iE1,iE3,iChannelNu, iX) = MagnitudeScale * Phout(iIMD_Nu_Forward,1)
          Phi_IMD_F(iE1,iE3,iChannelNub,iX) = MagnitudeScale * Phout(iIMD_Nub_Forward,1)
          Phi_IMD_R(iE1,iE3,iChannelNu, iX) = MagnitudeScale &
            * ScaleByExponential &
                ( Phout(iIMD_Nu_Forward,1), ( MuM - MuE - E1 - E3 ) / kT )
          Phi_IMD_R(iE1,iE3,iChannelNub,iX) = MagnitudeScale &
            * ScaleByExponential &
                ( Phout(iIMD_Nub_Forward,1), ( MuE - MuM - E1 - E3 ) / kT )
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
    LOGICAL :: HasActive
    INTEGER :: iX

    HasActive = &
      ( IncludeNMS .AND. ANY( ActiveNMS(1:nX_Global) ) ) .OR. &
      ( IncludeLFE .AND. ANY( ActiveLFE(1:nX_Global) ) ) .OR. &
      ( IncludeLFC .AND. ANY( ActiveLFC(1:nX_Global) ) ) .OR. &
      ( IncludeIMD .AND. ANY( ActiveIMD(1:nX_Global) ) )
    IF( .NOT. HasActive )THEN
      IF( .NOT. GeneralLeptonRatesClean )THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO FIRSTPRIVATE( nX_Global )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR FIRSTPRIVATE( nX_Global ) &
        !$ACC PRESENT( Chi_GL, ChiLoss_GL, R_GL, Source_GL )
#elif defined(THORNADO_OMP)
        !$OMP PARALLEL DO
#endif
        DO iX = 1, nX_Global
          Chi_GL    (:,:,iX,:) = Zero
          ChiLoss_GL(:,:,iX,:) = Zero
          R_GL      (:,:,iX,:) = Zero
          Source_GL (:,:,iX)   = Zero
        END DO
        GeneralLeptonRatesClean = .TRUE.
      END IF
      RETURN
    END IF
    GeneralLeptonRatesClean = .FALSE.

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
    !$ACC          Chi_GL, ChiLoss_GL, R_GL, Source_GL, Phi_NMS, Phi_LFE_F, Phi_LFE_R, &
    !$ACC          Phi_LFC_F, Phi_LFC_R, Phi_IMD_F, Phi_IMD_R )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO PRIVATE( iX ) &
    !$OMP FIRSTPRIVATE( nActive, IncludeNMS, IncludeLFE, IncludeLFC, IncludeIMD )
#endif
    DO iActive = 1, nActive
      iX = UnpackIndex(iActive)
      Chi_GL    (:,:,iX,:) = Zero
      ChiLoss_GL(:,:,iX,:) = Zero
      R_GL      (:,:,iX,:) = Zero
      Source_GL (:,:,iX)   = Zero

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
    REAL(DP) :: DetBal, PhiIn, PhiOut, SumChi, SumChiLoss, SumR, Event
    REAL(DP) :: EnergySource, EnergyCorrection

    EnergySource = Zero
    EnergyCorrection = Zero
    DO iS = 1, nSpecies_Global
    DO iE2 = 1, nE_Global
      SumChi = Zero
      SumChiLoss = Zero
      SumR = Zero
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
        SumChiLoss = SumChiLoss + W2(iE1) * PhiOut * (One-Dnu(iE1,iS,iX))
        Event = PhiIn*Dnu(iE1,iS,iX)*(One-Dnu(iE2,iS,iX)) &
                  - PhiOut*(One-Dnu(iE1,iS,iX))*Dnu(iE2,iS,iX)
        SumR = SumR + W2(iE1)*Event
        CALL AddInteractionSource &
               ( -0.5_DP*(EnergyGrid(iE2)-EnergyGrid(iE1)) &
                   * ((W2(iE2)*PhaseNormalization)*W2(iE1))*Event, &
                 EnergySource, EnergyCorrection )
      END DO
      Chi_GL    (iE2,iS,iX,iGL_NMS) = SumChi
      ChiLoss_GL(iE2,iS,iX,iGL_NMS) = SumChiLoss
      R_GL      (iE2,iS,iX,iGL_NMS) = SumR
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

    NumberSource = Zero
    NumberCorrection = Zero
    EnergySource = Zero
    EnergyCorrection = Zero
    DO iChannel = 1, 2
      EventSign = REAL(3-2*iChannel,DP)
      IF( iChannel == iChannelNu )THEN
        iSa = iNuM
        iSb = iNuE
      ELSE
        iSa = iNuM_Bar
        iSb = iNuE_Bar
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
          ChiLoss_GL(iEa,iSa,iX,iProcess) = ChiLoss_GL(iEa,iSa,iX,iProcess) &
            + W2(iEb)*( Kf*(One-Fb) )
          ChiLoss_GL(iEb,iSb,iX,iProcess) = ChiLoss_GL(iEb,iSb,iX,iProcess) &
            + W2(iEa)*( Kr*(One-Fa) )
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
    ! Existing legacy nested-AA IMD rates, using ordinary DP arithmetic.
    ! Phi_IMD_F is pair removal; Phi_IMD_R is pair production. One signed
    ! Current supplies both radiation species and the opposite electron/muon
    ! matter-lepton sources. W2(nE_Global) is the existing energy measure;
    ! EnergyGrid is native energy, Dnu(energy,species,point) is occupation.
    ! iX identifies one independent spatial node. Output R_GL/Chi_GL and
    ! Source_GL are module-owned; callers must not alias Dnu with them.
    ! AddInteractionSource is the existing compensated scalar-sum owner.
    ! The two IMD charge channels have the unchanged physical mapping.
    INTEGER,INTENT(in) :: iX
    REAL(DP),INTENT(in) :: W2(:),Dnu(:,:,:)
    INTEGER :: iChannel,iE1,iE3,iS1,iS3
    REAL(DP) :: ChargeSign,Kf,Kr,F1,F3,Current,NumberCurrent,RowWeight
    REAL(DP) :: NumberSource,NumberCorrection,EnergySource,EnergyCorrection
    REAL(DP) :: Rate1,Rate1Correction,EnergyRow,EnergyRowCorrection,Chi1,ChiLoss1
    REAL(DP) :: Rate3,Rate3Correction,Chi3,ChiLoss3
    NumberSource=Zero
    NumberCorrection=Zero
    EnergySource=Zero
    EnergyCorrection=Zero
    DO iChannel=1,2
      ChargeSign=REAL(3-2*iChannel,DP)
      IF(iChannel==iChannelNu)THEN
        iS1=iNuE_Bar
        iS3=iNuM
      ELSE
        iS1=iNuE
        iS3=iNuM_Bar
      END IF
      IF(iS1>nSpecies_Global.OR.iS3>nSpecies_Global)CYCLE
      DO iE1=1,nE_Global
        F1=Dnu(iE1,iS1,iX)
        Rate1=Zero
        Rate1Correction=Zero
        EnergyRow=Zero
        EnergyRowCorrection=Zero
        RowWeight=W2(iE1)*PhaseNormalization
        Chi1=Zero
        ChiLoss1=Zero
        DO iE3=1,nE_Global
          F3=Dnu(iE3,iS3,iX)
          Kf=Phi_IMD_F(iE1,iE3,iChannel,iX)
          Kr=Phi_IMD_R(iE1,iE3,iChannel,iX)
          Current=((Kf*F1)*F3)-(Kr*(One-F1))*(One-F3)
          NumberCurrent=W2(iE3)*Current
          CALL AddInteractionSource(EnergyGrid(iE3)*NumberCurrent,EnergyRow,EnergyRowCorrection)
          CALL AddInteractionSource(-NumberCurrent,Rate1,Rate1Correction)
          Chi1=Chi1+W2(iE3)*(Kf*F3+Kr*(One-F3))
          ChiLoss1=ChiLoss1+W2(iE3)*(Kf*F3)
        END DO
        Rate1=Rate1+Rate1Correction
        EnergyRow=EnergyRow+EnergyRowCorrection
        CALL AddInteractionSource(-ChargeSign*(RowWeight*Rate1),NumberSource,NumberCorrection)
        CALL AddInteractionSource(RowWeight*(EnergyRow-EnergyGrid(iE1)*Rate1),EnergySource,EnergyCorrection)
        R_GL(iE1,iS1,iX,iGL_IMD)=Rate1
        Chi_GL(iE1,iS1,iX,iGL_IMD)=Chi1
        ChiLoss_GL(iE1,iS1,iX,iGL_IMD)=ChiLoss1
      END DO
      ! Accumulate iS3 with scalar temporaries (same ascending iE1 order) to
      ! avoid runtime-sized automatic arrays in GPU device code.
      DO iE3=1,nE_Global
        F3=Dnu(iE3,iS3,iX)
        Rate3=Zero
        Rate3Correction=Zero
        Chi3=Zero
        ChiLoss3=Zero
        DO iE1=1,nE_Global
          F1=Dnu(iE1,iS1,iX)
          Kf=Phi_IMD_F(iE1,iE3,iChannel,iX)
          Kr=Phi_IMD_R(iE1,iE3,iChannel,iX)
          Current=((Kf*F1)*F3)-(Kr*(One-F1))*(One-F3)
          CALL AddInteractionSource(-W2(iE1)*Current,Rate3,Rate3Correction)
          Chi3=Chi3+W2(iE1)*(Kf*F1+Kr*(One-F1))
          ChiLoss3=ChiLoss3+W2(iE1)*(Kf*F1)
        END DO
        R_GL(iE3,iS3,iX,iGL_IMD)=Rate3+Rate3Correction
        Chi_GL(iE3,iS3,iX,iGL_IMD)=Chi3
        ChiLoss_GL(iE3,iS3,iX,iGL_IMD)=ChiLoss3
      END DO
    END DO
    Source_GL(2,iGL_IMD,iX)=NumberSource+NumberCorrection
    Source_GL(1,iGL_IMD,iX)=-Source_GL(2,iGL_IMD,iX)
    Source_GL(3,iGL_IMD,iX)=EnergySource+EnergyCorrection
  END SUBROUTINE ComputeIMDPoint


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

    IF( SIZE(W2)         /= nE_Global .OR. SIZE(Residual,1) /= nGL .OR. SIZE(MagnitudeScale,1)    /= nGL .OR. SIZE(MagnitudeScale,2)    /= nX_Output .OR. nX_Output > nX_Global )THEN
    BLOCK
      USE mpi, ONLY: MPI_COMM_WORLD,MPI_ABORT
      INTEGER :: AbortStatus
      WRITE(*,'(A)')'Invalid general-lepton pairing diagnostic shape.'
      CALL MPI_ABORT(MPI_COMM_WORLD,-1,AbortStatus)
    END BLOCK
    END IF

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
        A = Zero
        B = Zero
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
          A = Zero
          B = Zero
          DO iE = 1, nE_Global
            A = A + W2(iE) &
                  * ( R_GL(iE,iNuE,iX,iProcess) &
                      + R_GL(iE,iNuM,iX,iProcess) )
            B = B + ABS(W2(iE)*R_GL(iE,iNuE,iX,iProcess)) &
                  + ABS(W2(iE)*R_GL(iE,iNuM,iX,iProcess))
          END DO
          Residual(iProcess,iX) = A
          MagnitudeScale   (iProcess,iX) = B

          A = Zero
          B = Zero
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
        A = Zero
        B = Zero
        DO iE = 1, nE_Global
          A = A + W2(iE) &
                * ( -R_GL(iE,iNuE_Bar,iX,iGL_IMD) &
                    +R_GL(iE,iNuM,    iX,iGL_IMD) )
          B = B + ABS(W2(iE)*R_GL(iE,iNuE_Bar,iX,iGL_IMD)) &
                + ABS(W2(iE)*R_GL(iE,iNuM,iX,iGL_IMD))
        END DO
        Residual(iGL_IMD,iX) = A
        MagnitudeScale   (iGL_IMD,iX) = B

        A = Zero
        B = Zero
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
