module ThornadoInitializationModule

  use, intrinsic :: IEEE_ARITHMETIC, only: IEEE_IS_FINITE
  use, intrinsic :: ISO_FORTRAN_ENV, only: ERROR_UNIT
  use KindModule, only: &
    DP, SqrtTiny, Half, One, Zero
  use UnitsModule, only : &
    ActivateUnitsDisplay, &
    MeV
  use ProgramHeaderModule, only: &
    InitializeProgramHeader, &
    DescribeProgramHeader, &
    InitializeProgramHeaderX, &
    bcZ, nNodesE, &
    iE_B0, iE_E0, iE_B1, iE_E1, &
    iX_B0, iX_E0, iX_B1, iX_E1
  use DeviceModule, only: &
    InitializeDevice, &
    FinalizeDevice
  use TimersModule, only: &
    InitializeTimers, &
    FinalizeTimers
  use QuadratureModule, only: &
    InitializeQuadratures
  use ReferenceElementModuleX, only: &
    InitializeReferenceElementX, &
    FinalizeReferenceElementX
  use ReferenceElementModuleE, only: &
    InitializeReferenceElementE, &
    FinalizeReferenceElementE
  use ReferenceElementModule, only: &
    InitializeReferenceElement, &
    FinalizeReferenceElement
  use PolynomialBasisModuleX_Lagrange, only: &
    InitializePolynomialBasisX_Lagrange
  use PolynomialBasisModule_Lagrange, only: &
    InitializePolynomialBasis_Lagrange
  use ReferenceElementModuleX_Lagrange, only: &
    InitializeReferenceElementX_Lagrange, &
    FinalizeReferenceElementX_Lagrange
  use ReferenceElementModuleE_Lagrange, only: &
    InitializeReferenceElementE_Lagrange, &
    FinalizeReferenceElementE_Lagrange
  use ReferenceElementModule_Lagrange, only: &
    InitializeReferenceElement_Lagrange, &
    FinalizeReferenceElement_Lagrange
  use SubcellReconstructionModule, only: &
    InitializeSubcellReconstruction, &
    FinalizeSubcellReconstruction, &
    CreateSubcellReconstruction, &
    UpdateSubcellReconstruction, &
    DestroySubcellReconstruction
  use PolynomialBasisModuleX_Legendre, only: &
    InitializePolynomialBasisX_Legendre
  use PolynomialBasisModule_Legendre, only: &
    InitializePolynomialBasis_Legendre
  use PolynomialBasisMappingModule, only: &
    InitializePolynomialBasisMapping, &
    FinalizePolynomialBasisMapping
#ifdef MICROPHYSICS_WEAKLIB
  use EquationOfStateModule_TABLE, only: &
    InitializeEquationOfState_TABLE, &
    FinalizeEquationOfState_TABLE, &
    Min_D, Max_D, Min_T, Max_T, Min_Y, Max_Y
#ifdef EOSMODE_COMPOSE
  use wlEquationOfStateTableModule, only: &
    EquationOfStateCompOSETableType
  use wlLeptonEOSTableModule, only: &
    HelmTableType
#else
  use wlEquationOfStateTableModule, only: &
    EquationOfStateTableType
#endif
#else
  use EquationOfStateModule_IDEAL, only: &
    InitializeEquationOfState_IDEAL, &
    FinalizeEquationOfState_IDEAL
#endif
  use OpacityModule_TABLE, only: &
    InitializeOpacities_TABLE, &
    FinalizeOpacities_TABLE
  use MeshModule, only: &
    MeshX, MeshE, &
    CreateMesh, &
    UpdateMesh_Equidistant, &
    SetBatchX3Geometry, &
    ClearBatchX3Geometry, &
    DestroyMesh
  use GeometryFieldsModule, only: &
    CreateGeometryFields, &
    DestroyGeometryFields, &
    uGF
  use GeometryFieldsModuleE, only: &
    CreateGeometryFieldsE, &
    DestroyGeometryFieldsE, &
    uGE
  use GeometryComputationModule, only: &
    ComputeGeometryX
  use GeometryComputationModuleE, only: &
    ComputeGeometryE
  use FluidFieldsModule, only: &
    CreateFluidFields, &
    DestroyFluidFields, &
    ResetFluidFields_Diagnostic, &
    uDF
  use RadiationFieldsModule, only: &
    SetNumberOfSpecies, &
    CreateRadiationFields, &
    DestroyRadiationFields, &
    uDR
  use TwoMoment_ClosureModule, only: &
    InitializeClosure_TwoMoment
  use TwoMoment_MeshRefinementModule, only : &
    InitializeMeshRefinement_TwoMoment, &
    FinalizeMeshRefinement_TwoMoment
  use TwoMoment_TroubledCellIndicatorModule, only: &
    InitializeTroubledCellIndicator_TwoMoment, &
    FinalizeTroubledCellIndicator_TwoMoment
  use TwoMoment_SlopeLimiterModule, only: &
    InitializeSlopeLimiter_TwoMoment, &
    FinalizeSlopeLimiter_TwoMoment
  use TwoMoment_PositivityLimiterModule, only: &
    InitializePositivityLimiter_TwoMoment, &
    FinalizePositivityLimiter_TwoMoment
  use Euler_PositivityLimiterModule_NonRelativistic_TABLE, only: &
    InitializePositivityLimiter_Euler_NonRelativistic_TABLE, &
    FinalizePositivityLimiter_Euler_NonRelativistic_TABLE
  use Euler_SlopeLimiterModule_NonRelativistic_TABLE, only: &
    InitializeSlopeLimiter_Euler_NonRelativistic_TABLE, &
    FinalizeSlopeLimiter_Euler_NonRelativistic_TABLE
  use TwoMoment_NeutrinoMatterSolverModule, only: &
    InitializeNeutrinoMatterSolverParameters, &
    FinalizeNeutrinoMatterSolverParameters
#ifdef TWOMOMENT_ORDER_V
#endif
  use TwoMoment_TimersModule, only: &
    TwoMoment_InitializeTimers => InitializeTimers, &
    TwoMoment_FinalizeTimers => FinalizeTimers

  implicit none
  private

  public :: InitThornado
  public :: FreeThornado
  public :: InitThornado_Patch
  public :: FreeThornado_Patch

  ! Persistent patch-storage cache reused across Flash-X blocks of identical
  ! shape (nX, swX, nE, swE, nSpecies, CoordinateSystem) to eliminate per-block
  ! host/GPU allocation and TARGET ENTER/EXIT DATA churn in 1D/2D/3D.
  logical       :: PatchStorageAllocated   = .FALSE.
  logical       :: BasisMappingInitialized = .FALSE.
  integer       :: Patch_nX(3)             = -1
  integer       :: Patch_swX(3)            = -1
  integer       :: Patch_nE                = -1
  integer       :: Patch_swE               = -1
  integer       :: Patch_nSpecies          = -1
  real(dp)      :: Patch_xL(3)             = Zero
  real(dp)      :: Patch_xR(3)             = Zero
  real(dp)      :: Patch_BatchX3_dX3       = -One
  character(24) :: Patch_CoordinateSystem  = ''

contains

  subroutine InitThornado &
    ( nNodes, nDimsX, nE, swE, eL_MeV, eR_MeV, zoomE, bcE, nSpecies, &
      EquationOfStateTableName_Option, External_EOS, &
      Gamma_IDEAL_Option, &
      PositivityLimiter_Option, UpperBry1_Option, &
      TroubledCellIndicator_Option, C_TCI_Option, &
      SlopeLimiter_Option, &
      EnergyLimiter_Option, &
      EulerSlopeLimiter_Option, EulerTroubledCellIndicator_Option, &
      Eos_MinD_Option, &
      OpacityTableName_EmAb_Option, OpacityTableName_Iso_Option, &
      OpacityTableName_NNS_Option, OpacityTableName_NES_Option, &
      OpacityTableName_Pair_Option, OpacityTableName_Brem_Option, &
      EmAb_Nucleon_MinD_Option, EmAb_Nucleon_MaxD_Option, &
      EmAb_Nuclei_MinD_Option, EmAb_Nuclei_MaxD_Option, &
      EmAb_MinD_Option, EmAb_MaxD_Option, &
      Iso_MinD_Option, Iso_MaxD_Option, &
      NES_MinD_Option, NES_MaxD_Option, &
      Pair_MinD_Option, Pair_MaxD_Option, &
      Brem_MinD_Option, Brem_MaxD_Option, &
      NNS_MinD_Option, NNS_MaxD_Option, &
      NuPair_MinD_Option, NuPair_MaxD_Option, &
      Op_MinD_Option, Op_MaxD_Option, &
      M_outer_Option, M_inner_Option, MaxIter_outer_Option, &
      MaxIter_inner_Option, Rtol_inner_Option, Rtol_outer_Option, &
      Include_NNS_Option, Include_NES_Option, Include_Pair_Option, &
      Include_NuPair_Option, Include_Brem_Option, &
      Include_LinCorr_Option, wMatrRHS_Option, &
      DnuMax_Option, FreezeOpacities_Option , &
      NNS_ApplyWeakMagnetism_Option, NNS_ApplyManyBodyCorrection_Option, &
      ActivateUnits_Option, CoordinateSystem_Option, &
      UseChemicalPotentialShift_Option, &
      UseSimpleMeshRefinement_Option, Verbose_Option, &
      External_Helm, External_Muon, &
      EmAb_Muon_MinD_Option, EmAb_Muon_MaxD_Option, &
      EmAb_Muon_Method_Option, nE_Muon_2D_Option, &
      NMS_MinD_Option, NMS_MaxD_Option, LFE_MinD_Option, LFE_MaxD_Option, &
      LFC_MinD_Option, LFC_MaxD_Option, IMD_MinD_Option, IMD_MaxD_Option, &
      Include_NMS_Option, Include_LFE_Option, Include_LFC_Option, Include_IMD_Option, &
      GeneralLeptonQuadratureOrder_Option, Atol_inner_Option, SolverMethod_Option, &
      UseMuonLeptonSource_Option, CollisionFluidSourceTolerance_Option, MuonCollisionNormalization_Option, &
      EmAb_Muon_2D_WeakMagnetism_Option, EmAb_Muon_2D_Pseudoscalar_Option, &
      EmAb_Muon_2D_FormFactors_Option, &
      OpacityTableName_NLS_Option, OpacityTableName_LF_Option, OpacityTableName_IMD_Option, UseGeneralNES_Option )

    integer,  intent(in) :: nNodes, nDimsX, nE, swE, bcE, nSpecies
    real(dp), intent(in) :: eL_MeV, eR_MeV, zoomE

    character(len=*), intent(in), optional :: EquationOfStateTableName_Option

#ifdef MICROPHYSICS_WEAKLIB
#ifdef EOSMODE_COMPOSE
    type(EquationOfStateCompOSETableType), pointer, &
                      intent(in), optional :: External_EOS
    type(HelmTableType), pointer, &
                      intent(in), optional :: External_Helm, External_Muon
#else
    type(EquationOfStateTableType), pointer, &
                      intent(in), optional :: External_EOS
    integer,          intent(in), optional :: External_Helm, External_Muon
#endif
#else
    integer,          intent(in), optional :: External_EOS
    integer,          intent(in), optional :: External_Helm, External_Muon
#endif

    real(dp),         intent(in), optional :: Gamma_IDEAL_Option
    logical,          intent(in), optional :: PositivityLimiter_Option
    logical,          intent(in), optional :: TroubledCellIndicator_Option
    real(dp),         intent(in), optional :: C_TCI_Option
    logical,          intent(in), optional :: SlopeLimiter_Option
    logical,          intent(in), optional :: EnergyLimiter_Option
    logical,          intent(in), optional :: EulerSlopeLimiter_Option
    logical,          intent(in), optional :: EulerTroubledCellIndicator_Option
    real(dp),         intent(in), optional :: UpperBry1_Option
    real(dp),         intent(in), optional :: Eos_MinD_Option
    character(len=*), intent(in), optional :: OpacityTableName_EmAb_Option
    character(len=*), intent(in), optional :: OpacityTableName_Iso_Option
    character(len=*), intent(in), optional :: OpacityTableName_NNS_Option
    character(len=*), intent(in), optional :: OpacityTableName_NES_Option
    character(len=*), intent(in), optional :: OpacityTableName_Pair_Option
    character(len=*), intent(in), optional :: OpacityTableName_Brem_Option
    character(len=*), intent(in), optional :: OpacityTableName_NLS_Option, OpacityTableName_LF_Option, OpacityTableName_IMD_Option
    logical, intent(in), optional :: UseGeneralNES_Option
    logical :: RequestedLeptonic(5)
    real(dp),         intent(in), optional :: EmAb_Nucleon_MinD_Option, EmAb_Nucleon_MaxD_Option
    real(dp),         intent(in), optional :: EmAb_Nuclei_MinD_Option, EmAb_Nuclei_MaxD_Option
    real(dp),         intent(in), optional :: EmAb_MinD_Option, EmAb_MaxD_Option
    real(dp),         intent(in), optional :: Iso_MinD_Option, Iso_MaxD_Option
    real(dp),         intent(in), optional :: NES_MinD_Option, NES_MaxD_Option
    real(dp),         intent(in), optional :: Pair_MinD_Option, Pair_MaxD_Option
    real(dp),         intent(in), optional :: Brem_MinD_Option, Brem_MaxD_Option
    real(dp),         intent(in), optional :: NNS_MinD_Option, NNS_MaxD_Option
    real(dp),         intent(in), optional :: NuPair_MinD_Option, NuPair_MaxD_Option
    real(dp),         intent(in), optional :: Op_MinD_Option, Op_MaxD_Option
    integer,          intent(in), optional :: M_outer_Option
    integer,          intent(in), optional :: M_inner_Option
    integer,          intent(in), optional :: MaxIter_outer_Option
    integer,          intent(in), optional :: MaxIter_inner_Option
    real(dp),         intent(in), optional :: Rtol_inner_Option
    real(dp),         intent(in), optional :: Rtol_outer_Option
    logical,          intent(in), optional :: Include_NNS_Option
    logical,          intent(in), optional :: Include_NES_Option
    logical,          intent(in), optional :: Include_Pair_Option
    logical,          intent(in), optional :: Include_NuPair_Option
    logical,          intent(in), optional :: Include_Brem_Option
    logical,          intent(in), optional :: Include_LinCorr_Option
#ifdef TWOMOMENT_ORDER_1
    real(dp),         intent(in), optional :: wMatrRHS_Option(3)
#elif defined(TWOMOMENT_ORDER_V)
    real(dp),         intent(in), optional :: wMatrRHS_Option(6)
#elif defined(TWOMOMENT_RELATIVISTIC)
    real(dp),         intent(in), optional :: wMatrRHS_Option(7)
#endif
    real(dp),         intent(in), optional :: DnuMax_Option
    logical,          intent(in), optional :: FreezeOpacities_Option
    logical,          intent(in), optional :: NNS_ApplyWeakMagnetism_Option
    logical,          intent(in), optional :: NNS_ApplyManyBodyCorrection_Option
    logical,          intent(in), optional :: ActivateUnits_Option
    character(len=*), intent(in), optional :: CoordinateSystem_Option
    logical,          intent(in), optional :: Verbose_Option
    logical,          intent(in), optional :: UseChemicalPotentialShift_Option
    logical,          intent(in), optional :: UseSimpleMeshRefinement_Option
    real(dp),         intent(in), optional :: EmAb_Muon_MinD_Option, EmAb_Muon_MaxD_Option
    integer,          intent(in), optional :: EmAb_Muon_Method_Option, nE_Muon_2D_Option
    logical,          intent(in), optional :: EmAb_Muon_2D_WeakMagnetism_Option
    logical,          intent(in), optional :: EmAb_Muon_2D_Pseudoscalar_Option
    logical,          intent(in), optional :: EmAb_Muon_2D_FormFactors_Option
    real(dp),         intent(in), optional :: NMS_MinD_Option, NMS_MaxD_Option
    real(dp),         intent(in), optional :: LFE_MinD_Option, LFE_MaxD_Option
    real(dp),         intent(in), optional :: LFC_MinD_Option, LFC_MaxD_Option
    real(dp),         intent(in), optional :: IMD_MinD_Option, IMD_MaxD_Option
    logical,          intent(in), optional :: Include_NMS_Option, Include_LFE_Option
    logical,          intent(in), optional :: Include_LFC_Option, Include_IMD_Option
    integer,          intent(in), optional :: GeneralLeptonQuadratureOrder_Option
    real(dp),         intent(in), optional :: Atol_inner_Option, CollisionFluidSourceTolerance_Option
    character(len=*), intent(in), optional :: SolverMethod_Option, MuonCollisionNormalization_Option
    logical,          intent(in), optional :: UseMuonLeptonSource_Option

    logical  :: TroubledCellIndicator
    logical  :: PositivityLimiter, SlopeLimiter, EnergyLimiter, UseChemicalPotentialShift, Verbose
    logical  :: EulerSlopeLimiter, EulerTroubledCellIndicator
    logical  :: ActivateUnits
    logical  :: UseSimpleMeshRefinement
    integer  :: nX(3), bcX(3)
    integer  :: i
    real(dp) :: C_TCI
    real(dp) :: eL, eR, UpperBry1
    character(24) :: CoordinateSystem

    IF( PRESENT(PositivityLimiter_Option) )THEN
      PositivityLimiter = PositivityLimiter_Option
    ELSE
      PositivityLimiter = .FALSE.
    END IF

    IF( PRESENT(TroubledCellIndicator_Option) )THEN
      TroubledCellIndicator = TroubledCellIndicator_Option
    ELSE
      TroubledCellIndicator = .FALSE.
    END IF

    IF( PRESENT(C_TCI_Option) )THEN
      C_TCI = C_TCI_Option
    ELSE
      C_TCI = 1.0e-2_dp
    END IF

    IF( PRESENT(SlopeLimiter_Option) )THEN
      SlopeLimiter = SlopeLimiter_Option
    ELSE
      SlopeLimiter = .FALSE.
    END IF

    IF( PRESENT(EnergyLimiter_Option) )THEN
      EnergyLimiter = EnergyLimiter_Option
    ELSE
      EnergyLimiter = .TRUE.
    END IF

    IF( PRESENT(EulerSlopeLimiter_Option) )THEN
      EulerSlopeLimiter = EulerSlopeLimiter_Option
    ELSE
      EulerSlopeLimiter = .FALSE.
    END IF

    IF( PRESENT(EulerTroubledCellIndicator_Option) )THEN
      EulerTroubledCellIndicator = EulerTroubledCellIndicator_Option
    ELSE
      EulerTroubledCellIndicator = .FALSE.
    END IF

    IF( PRESENT(Verbose_Option) )THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .FALSE.
    END IF

    IF( PRESENT(UseChemicalPotentialShift_Option) )THEN
      UseChemicalPotentialShift = UseChemicalPotentialShift_Option
    ELSE
      UseChemicalPotentialShift = .FALSE.
    END IF

    IF( PRESENT(UpperBry1_Option) )THEN
      UpperBry1 = UpperBry1_Option
    ELSE
      UpperBry1 = 1.0d0 - EPSILON(1.0d0)
    END IF

    IF( PRESENT(CoordinateSystem_Option) )THEN

      IF( TRIM(CoordinateSystem_Option) == 'spherical' )THEN
        CoordinateSystem = 'SPHERICAL'
      ELSE IF( TRIM(CoordinateSystem_Option) == 'cylindrical' )THEN
        CoordinateSystem = 'CYLINDRICAL'
      ELSE IF( TRIM(CoordinateSystem_Option) == 'cartesian' )THEN
        CoordinateSystem = 'CARTESIAN'
      ELSE
        print*, '[InitThornado] Invalid Coordinate System: ', &
                 CoordinateSystem_Option
      END IF

    ELSE
      CoordinateSystem = 'CARTESIAN'
    END IF

    IF( PRESENT( ActivateUnits_Option ) )THEN
      ActivateUnits = ActivateUnits_Option
    ELSE
      ActivateUnits = .FALSE.
    END IF

    IF( ActivateUnits )THEN

      CALL ActivateUnitsDisplay &
             ( CoordinateSystem_Option = CoordinateSystem )

    END IF

    IF(Verbose)THEN
      WRITE(*,*)
#ifdef TWOMOMENT_ORDER_V
      WRITE(*,*) 'INFO: USE TWOMOMENT_ORDER_V'
#elif TWOMOMENT_ORDER_1
      WRITE(*,*) 'INFO: USE TWOMOMENT_ORDER_1'
#else
      WRITE(*,*) 'INFO: USE Default TWOMOMENT_ORDER'
#endif
      WRITE(*,*) '---------------------------------------'
    END IF

    ! --- Convert from MeV (expected) to thornado code units ---

    IF(Verbose)THEN
      WRITE(*,'(A12,ES12.3,A4)') 'Emin = ', eL_MeV, 'MeV'
      WRITE(*,'(A12,ES12.3,A4)') 'Emax = ', eR_MeV, 'MeV'
      WRITE(*,'(A12,ES12.3)')   'ZoomE = ', zoomE
    END IF

    eL = eL_MeV * MeV
    eR = eR_MeV * MeV

    nX = 1
    DO i = 1, nDimsX
      nX(i) = nX(i) + 1
    END DO


    ! bcX is for general thornado setting
    ! flash calling thornado is handled differently
    ! check TimeSteppingModule_Flash.F90 for details
    bcX = [ 0, 0, 0 ]

    call InitializeDevice

    call InitializeProgramHeader &
           ( ProgramName_Option = '', nNodes_Option = nNodes, &
             nX_Option = nX, bcX_Option = bcX, &
             nE_Option = nE, swE_Option = swE, bcE_Option = bcE, &
             eL_Option = eL, eR_Option = eR, zoomE_Option = zoomE, &
             Verbose_Option = Verbose )

    call SetNumberOfSpecies( nSpecies, Verbose_Option = Verbose )

#ifdef THORNADO_DEBUG
    call DescribeProgramHeader
#endif

    call InitializeTimers

    call TwoMoment_InitializeTimers

    call InitializeQuadratures

    call InitializeReferenceElementX

    call InitializeReferenceElementE

    call InitializeReferenceElement

    call InitializePolynomialBasisX_Lagrange
    call InitializePolynomialBasisX_Legendre

    call InitializePolynomialBasis_Lagrange

    call InitializePolynomialBasis_Legendre

    call InitializeReferenceElementX_Lagrange

    call InitializeReferenceElementE_Lagrange

    call InitializeReferenceElement_Lagrange

    ! --- For Mapping Between FV and DG Representations ---

    call InitializeSubcellReconstruction

    ! --- Energy Grid ---

    call CreateMesh &
           ( MeshE, nE, nNodesE, swE, eL, eR, zoomOption = zoomE )

    call CreateGeometryFieldsE &
           ( nE, swE, Verbose_Option = Verbose )

    call ComputeGeometryE &
           ( iE_B0, iE_E0, iE_B1, iE_E1, uGE )

    ! --- Two-Moment Solver ---

    call InitializeClosure_TwoMoment &
           ( Verbose_Option = Verbose )

#ifdef TWOMOMENT_ORDER_V

    CALL InitializeTroubledCellIndicator_TwoMoment &
           ( UseTroubledCellIndicator_Option &
               = TroubledCellIndicator, &
             C_TCI_Option &
               = C_TCI, &
             Verbose_Option &
               = Verbose )

    call InitializeSlopeLimiter_TwoMoment &
           ( BetaTVD_Option &
               = 1.75_DP, &
             UseSlopeLimiter_Option &
               = SlopeLimiter, &
             Verbose_Option &
               = Verbose )

#endif

#ifdef TWOMOMENT_ORDER_1
    call InitializePositivityLimiter_TwoMoment &
           ( Min_1_Option = 0.0_DP + SqrtTiny, &
             Max_1_Option = UpperBry1, &
             Min_2_Option = 0.0_DP + SqrtTiny, &
             UsePositivityLimiter_Option = PositivityLimiter, &
             Verbose_Option = Verbose )
#elif TWOMOMENT_ORDER_V
    call InitializePositivityLimiter_TwoMoment &
           ( Min_1_Option = 0.0_DP + SqrtTiny, &
             Max_1_Option = UpperBry1, &
             Min_2_Option = 0.0_DP + SqrtTiny, &
             UsePositivityLimiter_Option = PositivityLimiter, &
             UseEnergyLimiter_Option = EnergyLimiter, &
             Verbose_Option = Verbose )
#endif

    ! --- Nuclear Equation of State ---
#ifdef MICROPHYSICS_WEAKLIB
#ifdef EOSMODE_COMPOSE
    ! The native split EOS shares all three tables with the FLASH EOS.
    ! The host initializes the muon Helm table with its generator constants.
    IF( PRESENT(External_EOS) )THEN
      IF( .NOT.PRESENT(External_Helm).OR..NOT.PRESENT(External_Muon) ) &
        call AbortInitialization('InitThornado: external COMPOSE EOS requires electron and muon Helm tables.')
      IF( .NOT.ASSOCIATED(External_EOS).OR..NOT.ASSOCIATED(External_Helm).OR. &
          .NOT.ASSOCIATED(External_Muon) ) &
        call AbortInitialization('InitThornado: external COMPOSE EOS table pointers must be associated.')
    END IF
    call InitializeEquationOfState_TABLE &
           ( EquationOfStateTableName_Option &
               = EquationOfStateTableName_Option, &
             UseChemicalPotentialShift_Option = UseChemicalPotentialShift, &
             Eos_MinD_Option = Eos_MinD_Option, &
             Verbose_Option = Verbose, External_EOS = External_EOS, &
             External_Helm = External_Helm, External_Muon = External_Muon )
#else
    call InitializeEquationOfState_TABLE &
           ( EquationOfStateTableName_Option &
               = EquationOfStateTableName_Option, &
             UseChemicalPotentialShift_Option = UseChemicalPotentialShift, &
             Eos_MinD_Option &
               = Eos_MinD_Option, &
             Verbose_Option = Verbose, &
             External_EOS = External_EOS )
#endif
#else
    call InitializeEquationOfState_IDEAL &
           ( Gamma_IDEAL_Option = Gamma_IDEAL_Option )
#endif

    ! --- Neutrino Opacities ---

    RequestedLeptonic=.FALSE.
    IF(PRESENT(UseGeneralNES_Option))RequestedLeptonic(1)=UseGeneralNES_Option
    IF(PRESENT(Include_NES_Option))RequestedLeptonic(1)=RequestedLeptonic(1) .AND. Include_NES_Option
    IF(PRESENT(Include_NMS_Option))RequestedLeptonic(2)=Include_NMS_Option
    IF(PRESENT(Include_LFE_Option))RequestedLeptonic(3)=Include_LFE_Option
    IF(PRESENT(Include_LFC_Option))RequestedLeptonic(4)=Include_LFC_Option
    IF(PRESENT(Include_IMD_Option))RequestedLeptonic(5)=Include_IMD_Option

    call InitializeOpacities_TABLE &
           ( OpacityTableName_EmAb_Option &
               = OpacityTableName_EmAb_Option, &
             OpacityTableName_Iso_Option &
               = OpacityTableName_Iso_Option, &
             OpacityTableName_NNS_Option &
               = OpacityTableName_NNS_Option, &
             OpacityTableName_NES_Option &
               = OpacityTableName_NES_Option, &
             OpacityTableName_Pair_Option &
               = OpacityTableName_Pair_Option, &
             OpacityTableName_Brem_Option &
               = OpacityTableName_Brem_Option, &
             EquationOfStateTableName_Option &
               = EquationOfStateTableName_Option, &
             EmAb_Nucleon_MinD_Option &
               = EmAb_Nucleon_MinD_Option, &
             EmAb_Nucleon_MaxD_Option &
               = EmAb_Nucleon_MaxD_Option, &
             EmAb_Nuclei_MinD_Option &
               = EmAb_Nuclei_MinD_Option, &
             EmAb_Nuclei_MaxD_Option &
               = EmAb_Nuclei_MaxD_Option, &
             EmAb_MinD_Option &
               = EmAb_MinD_Option, &
             EmAb_MaxD_Option &
               = EmAb_MaxD_Option, &
             Iso_MinD_Option &
               = Iso_MinD_Option, &
             Iso_MaxD_Option &
               = Iso_MaxD_Option, &
             NES_MinD_Option &
               = NES_MinD_Option, &
             NES_MaxD_Option &
               = NES_MaxD_Option, &
             Pair_MinD_Option &
               = Pair_MinD_Option, &
             Pair_MaxD_Option &
               = Pair_MaxD_Option, &
             Brem_MinD_Option &
               = Brem_MinD_Option, &
             Brem_MaxD_Option &
               = Brem_MaxD_Option, &
             NNS_MinD_Option &
               = NNS_MinD_Option, &
             NNS_MaxD_Option &
               = NNS_MaxD_Option, &
             NuPair_MinD_Option &
               = NuPair_MinD_Option, &
             NuPair_MaxD_Option &
               = NuPair_MaxD_Option, &
             Op_MinD_Option &
               = Op_MinD_Option, &
             Op_MaxD_Option &
               = Op_MaxD_Option, &
             EmAb_Muon_MinD_Option = EmAb_Muon_MinD_Option, &
             EmAb_Muon_MaxD_Option = EmAb_Muon_MaxD_Option, &
             EmAb_Muon_Method_Option = EmAb_Muon_Method_Option, &
             nE_Muon_2D_Option = nE_Muon_2D_Option, &
             EmAb_Muon_2D_WeakMagnetism_Option = EmAb_Muon_2D_WeakMagnetism_Option, &
             EmAb_Muon_2D_Pseudoscalar_Option = EmAb_Muon_2D_Pseudoscalar_Option, &
             EmAb_Muon_2D_FormFactors_Option = EmAb_Muon_2D_FormFactors_Option, &
             OpacityTableName_NLS_Option = OpacityTableName_NLS_Option, &
             OpacityTableName_LF_Option = OpacityTableName_LF_Option, &
             OpacityTableName_IMD_Option = OpacityTableName_IMD_Option, &
             UseGeneralNES_Option = UseGeneralNES_Option, &
             LeptonicProcesses_Option = RequestedLeptonic, &
             NMS_MinD_Option = NMS_MinD_Option, NMS_MaxD_Option = NMS_MaxD_Option, &
             LFE_MinD_Option = LFE_MinD_Option, LFE_MaxD_Option = LFE_MaxD_Option, &
             LFC_MinD_Option = LFC_MinD_Option, LFC_MaxD_Option = LFC_MaxD_Option, &
             IMD_MinD_Option = IMD_MinD_Option, IMD_MaxD_Option = IMD_MaxD_Option, &
             Verbose_Option = Verbose )

#ifdef TWOMOMENT_ORDER_V
#endif

    ! --- For refinement and coarsening of DG data

    IF ( PRESENT( UseSimpleMeshRefinement_Option ) ) THEN
      UseSimpleMeshRefinement = UseSimpleMeshRefinement_Option
    ELSE
      UseSimpleMeshRefinement = ( TRIM( CoordinateSystem ) == 'CARTESIAN' )
    END IF

    call InitializeMeshRefinement_TwoMoment &
           ( CoordinateSystem_Option &
               = CoordinateSystem, &
             UseSimpleMeshRefinement_Option &
               = UseSimpleMeshRefinement, &
             Verbose_Option &
               = Verbose )

    ! --- For applying limiter on fluid field
#if defined TWOMOMENT_ORDER_V
#if defined MICROPHYSICS_WEAKLIB
    call InitializeSlopeLimiter_Euler_NonRelativistic_TABLE &
           ( BetaTVD_Option &
               = 1.75_DP, &
             SlopeTolerance_Option &
               = 1.0d-3, &
             UseSlopeLimiter_Option &
               = EulerSlopeLimiter, &
             UseTroubledCellIndicator_Option &
               = EulerTroubledCellIndicator, &
             LimiterThresholdParameter_Option &
               = 0.03d0, &
             Verbose_Option &
               = Verbose )

    call InitializePositivityLimiter_Euler_NonRelativistic_TABLE &
           ( UsePositivityLimiter_Option &
               = .TRUE., &
             Verbose_Option &
               = Verbose, &
             Min_1_Option &
               = ( One + 1.0d-3 * EPSILON( One ) ) * Min_D, &
             Min_2_Option &
               = ( One + 1.0d-3 * EPSILON( One ) ) * Min_T, &
             Min_3_Option &
               = ( One + 1.0d-3 * EPSILON( One ) ) * Min_Y, &
             Max_1_Option &
               = ( One - 1.0d-3 * EPSILON( One ) ) * Max_D, &
             Max_2_Option &
               = ( One - 1.0d-3 * EPSILON( One ) ) * Max_T, &
             Max_3_Option &
               = ( One - 1.0d-3 * EPSILON( One ) ) * Max_Y )
#endif
#endif

    call InitializeNeutrinoMatterSolverParameters &
           ( M_outer_Option = M_outer_Option, &
             M_inner_Option = M_inner_Option, &
             MaxIter_outer_Option = MaxIter_outer_Option, &
             MaxIter_inner_Option = MaxIter_inner_Option, &
             Rtol_inner_Option = Rtol_inner_Option, &
             Rtol_outer_Option = Rtol_outer_Option, &
             Atol_inner_Option = Atol_inner_Option, &
             Include_NNS_Option = Include_NNS_Option, &
             NNS_ApplyManyBodyCorrection_Option &
               = NNS_ApplyManyBodyCorrection_Option, &
             NNS_ApplyWeakMagnetism_Option &
               = NNS_ApplyWeakMagnetism_Option, &
             Include_NES_Option = Include_NES_Option, &
             Include_Pair_Option = Include_Pair_Option, &
             Include_NuPair_Option = Include_NuPair_Option, &
             Include_Brem_Option = Include_Brem_Option, &
             Include_NMS_Option = Include_NMS_Option, &
             Include_LFE_Option = Include_LFE_Option, &
             Include_LFC_Option = Include_LFC_Option, &
             Include_IMD_Option = Include_IMD_Option, &
             GeneralLeptonQuadratureOrder_Option = GeneralLeptonQuadratureOrder_Option, &
             Include_LinCorr_Option = Include_LinCorr_Option, &
             wMatrRHS_Option = wMatrRHS_Option, &
             DnuMax_Option = DnuMax_Option, &
             FreezeOpacities_Option = FreezeOpacities_Option, &
             SolverMethod_Option = SolverMethod_Option, &
             MuonCollisionNormalization_Option = MuonCollisionNormalization_Option, &
             UseMuonLeptonSource_Option = UseMuonLeptonSource_Option, &
             CollisionFluidSourceTolerance_Option = CollisionFluidSourceTolerance_Option, &
             Verbose_Option = Verbose )

  end subroutine InitThornado


  subroutine AbortInitialization(Message)
    use mpi, only: MPI_ABORT, MPI_COMM_WORLD
    character(len=*), intent(in) :: Message
    integer :: Error
    write(ERROR_UNIT,'(A)') trim(Message)
    flush(ERROR_UNIT)
    call MPI_ABORT(MPI_COMM_WORLD,-1,Error)
  end subroutine AbortInitialization


  subroutine FreeThornado(write_timers)

    logical, intent(in) :: write_timers

    call ReleaseThornado_Patch()

    if ( BasisMappingInitialized ) then
      call FinalizePolynomialBasisMapping
      BasisMappingInitialized = .FALSE.
    end if

    call FinalizeNeutrinoMatterSolverParameters

    call DestroyMesh( MeshE )

    call DestroyGeometryFieldsE

    if ( write_timers ) call FinalizeTimers

    if ( write_timers ) call TwoMoment_FinalizeTimers

    call FinalizeReferenceElementX

    call FinalizeReferenceElementX_Lagrange

    call FinalizeReferenceElementE

    call FinalizeReferenceElementE_Lagrange

    call FinalizeReferenceElement

    call FinalizeReferenceElement_Lagrange

    call FinalizeSubcellReconstruction

#ifdef MICROPHYSICS_WEAKLIB
    call FinalizeEquationOfState_TABLE
#else
    call FinalizeEquationOfState_IDEAL
#endif

    call FinalizeOpacities_TABLE

    call FinalizeMeshRefinement_TwoMoment

#ifdef TWOMOMENT_ORDER_V

#ifdef MICROPHYSICS_WEAKLIB
    call FinalizeSlopeLimiter_Euler_NonRelativistic_TABLE
    call FinalizePositivityLimiter_Euler_NonRelativistic_TABLE
#endif

    call FinalizeSlopeLimiter_TwoMoment

    CALL FinalizeTroubledCellIndicator_TwoMoment
#endif

    call FinalizePositivityLimiter_TwoMoment

    call FinalizeDevice

  end subroutine FreeThornado


  subroutine InitThornado_Patch &
    ( nX, swX, xL, xR, nSpecies, CoordinateSystem_Option, &
      nDimsX_Option, BatchX3_xL_Option, BatchX3_xR_Option, BatchX3_dX3_Option )

    use ProgramHeaderModule, only: nE, swE, nNodesX

    integer,  intent(in) :: nX(3), swX(3), nSpecies
    real(dp), intent(in) :: xL(3), xR(3)
    character(len=*), intent(in), optional :: CoordinateSystem_Option
    integer,  intent(in), optional :: nDimsX_Option
    real(dp), intent(in), optional :: BatchX3_xL_Option(:,:)
    real(dp), intent(in), optional :: BatchX3_xR_Option(:,:)
    real(dp), intent(in), optional :: BatchX3_dX3_Option

    integer :: iDim, iBlk, bcX(3)
    character(24) :: CoordinateSystem
    logical :: SamePatchLayout
    real(dp) :: Req_BatchX3_dX3
    real(dp), allocatable :: xC0_1(:), dX1_B(:), xC0_2(:), dX2_B(:)

    IF( PRESENT(CoordinateSystem_Option) )THEN

      IF( TRIM(CoordinateSystem_Option) == 'spherical' )THEN
        CoordinateSystem = 'SPHERICAL'
      ELSE IF( TRIM(CoordinateSystem_Option) == 'cylindrical' )THEN
        CoordinateSystem = 'CYLINDRICAL'
      ELSE IF( TRIM(CoordinateSystem_Option) == 'cartesian' )THEN
        CoordinateSystem = 'CARTESIAN'
      ELSE
        print*, '[InitThornado_Patch] Invalid Coordinate System: ', &
                 CoordinateSystem_Option
      END IF

    ELSE
      CoordinateSystem = 'CARTESIAN'
    END IF

    ! bcX is for general thornado setting
    ! flash calling thornado is handled differently
    ! check TimeSteppingModule_Flash.F90 for details
    bcX = [ 0, 0, 0 ]

    call InitializeProgramHeaderX &
           ( nX_Option = nX, swX_Option = swX, bcX_Option = bcX, &
             xL_Option = xL, xR_Option  = xR,  &
             reinitializeZ_Option = .TRUE., &
             nDimsX_Option = nDimsX_Option )

    SamePatchLayout = PatchStorageAllocated &
      .AND. ALL( Patch_nX  == nX  ) &
      .AND. ALL( Patch_swX == swX ) &
      .AND. ( Patch_nE       == nE       ) &
      .AND. ( Patch_swE      == swE      ) &
      .AND. ( Patch_nSpecies == nSpecies ) &
      .AND. ( TRIM( Patch_CoordinateSystem ) == TRIM( CoordinateSystem ) )

    IF( .NOT. SamePatchLayout .AND. PatchStorageAllocated ) &
      call ReleaseThornado_Patch()

    IF( PRESENT( BatchX3_xL_Option ) .AND. PRESENT( BatchX3_xR_Option ) )THEN
      ALLOCATE( xC0_1(nX(3)), dX1_B(nX(3)), xC0_2(nX(3)), dX2_B(nX(3)) )
      DO iBlk = 1, nX(3)
        dX1_B(iBlk) = ( BatchX3_xR_Option(1,iBlk) - BatchX3_xL_Option(1,iBlk) ) / REAL( nX(1), DP )
        xC0_1(iBlk) = BatchX3_xL_Option(1,iBlk) + ( Half - REAL( swX(1), DP ) ) * dX1_B(iBlk)
        dX2_B(iBlk) = ( BatchX3_xR_Option(2,iBlk) - BatchX3_xL_Option(2,iBlk) ) / REAL( nX(2), DP )
        xC0_2(iBlk) = BatchX3_xL_Option(2,iBlk) + ( Half - REAL( swX(2), DP ) ) * dX2_B(iBlk)
      END DO
      CALL SetBatchX3Geometry( nX(3), xC0_1, dX1_B, xC0_2, dX2_B )
      DEALLOCATE( xC0_1, dX1_B, xC0_2, dX2_B )
    ELSE
      CALL ClearBatchX3Geometry()
    END IF

    Req_BatchX3_dX3 = -One
    IF( PRESENT( BatchX3_dX3_Option ) ) Req_BatchX3_dX3 = BatchX3_dX3_Option

    IF( SamePatchLayout )THEN

      DO iDim = 1, 3
        IF( xL(iDim) /= Patch_xL(iDim) .OR. xR(iDim) /= Patch_xR(iDim) &
            .OR. ( iDim == 3 .AND. Req_BatchX3_dX3 /= Patch_BatchX3_dX3 ) )THEN
          IF( iDim == 3 .AND. PRESENT( BatchX3_dX3_Option ) )THEN
            ! Preserve exact single-block dX3 width (avoiding 1-ULP (nBatch*dX3)/nBatch
            ! rounding for non-power-of-2 batch sizes such as nBatch=11).
            call UpdateMesh_Equidistant &
                   ( MeshX(iDim), nX(iDim), swX(iDim), xL(iDim), xR(iDim), &
                     Width_Option = BatchX3_dX3_Option )
          ELSE
            call UpdateMesh_Equidistant &
                   ( MeshX(iDim), nX(iDim), swX(iDim), xL(iDim), xR(iDim) )
          END IF
          Patch_xL(iDim) = xL(iDim)
          Patch_xR(iDim) = xR(iDim)
          IF( iDim == 3 ) Patch_BatchX3_dX3 = Req_BatchX3_dX3
        END IF
      END DO

      CALL ComputeGeometryX &
           ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, DeviceResident_Option = .TRUE. )

      call UpdateSubcellReconstruction

      call ResetFluidFields_Diagnostic( nX, swX, uDF )

      ! RadTrans exits uDR to host at the end of each block (refcount 1 -> 0);
      ! re-enter zeroed uDR on device so its refcount is always exactly 1.
      uDR = Zero
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET ENTER DATA MAP( to: uDR )
#elif defined(THORNADO_OACC)
      !$ACC ENTER DATA COPYIN( uDR )
#endif

    ELSE

      DO iDim = 1, 3

        IF( iDim == 3 .AND. PRESENT( BatchX3_dX3_Option ) )THEN
          ! Preserve exact single-block dX3 width (avoiding 1-ULP (nBatch*dX3)/nBatch
          ! rounding for non-power-of-2 batch sizes such as nBatch=11).
          call CreateMesh &
                 ( MeshX(iDim), nX(iDim), nNodesX(iDim), &
                   swX(iDim), xL(iDim), xR(iDim), &
                   Width_Option = BatchX3_dX3_Option )
        ELSE
          call CreateMesh &
                 ( MeshX(iDim), nX(iDim), nNodesX(iDim), &
                   swX(iDim), xL(iDim), xR(iDim) )
        END IF

      END DO

      call CreateGeometryFields &
             ( nX, swX, CoordinateSystem_Option = CoordinateSystem, &
               Verbose_Option = .FALSE. )

      CALL ComputeGeometryX &
           ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, DeviceResident_Option = .TRUE. )

      call CreateSubcellReconstruction

      call CreateFluidFields &
             ( nX, swX, Verbose_Option = .FALSE. )

      call CreateRadiationFields &
             ( nX, swX, nE, swE, nSpecies_Option = nSpecies, &
               Verbose_Option = .FALSE. )

      ! --- For Mapping Between Nodal and Modal Representations ---
      ! Depends only on reference quadrature nodes; initialize once per run.
      IF( .NOT. BasisMappingInitialized )THEN
        call InitializePolynomialBasisMapping &
               ( MeshE    % Nodes, MeshX(1) % Nodes, &
                 MeshX(2) % Nodes, MeshX(3) % Nodes )
        BasisMappingInitialized = .TRUE.
      END IF

      PatchStorageAllocated  = .TRUE.
      Patch_nX               = nX
      Patch_swX              = swX
      Patch_nE               = nE
      Patch_swE              = swE
      Patch_nSpecies         = nSpecies
      Patch_xL               = xL
      Patch_xR               = xR
      Patch_BatchX3_dX3      = Req_BatchX3_dX3
      Patch_CoordinateSystem = CoordinateSystem

    END IF

  end subroutine InitThornado_Patch


  subroutine FreeThornado_Patch()

    ! Keep GPU-mapped patch fields resident across blocks of identical shape;
    ! clear BatchX3_Active so subsequent standalone ComputeGeometryX calls
    ! (e.g., AMR prolongation/restriction) never see stale batch geometry, and
    ! release only uDR (matching RadTrans's per-block copyout) so uDR's device
    ! refcount always returns to 0 between blocks for every caller.
    CALL ClearBatchX3Geometry()
    IF( PatchStorageAllocated .AND. ALLOCATED( uDR ) )THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA MAP( release: uDR )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA DELETE( uDR )
#endif
    END IF

  end subroutine FreeThornado_Patch


  subroutine ReleaseThornado_Patch()

    integer :: iDim

    IF( .NOT. PatchStorageAllocated ) RETURN

    DO iDim = 1, 3

      call DestroyMesh( MeshX(iDim) )

    END DO

    call DestroyGeometryFields

    call DestroySubcellReconstruction

    call DestroyFluidFields

    call DestroyRadiationFields

    call ClearBatchX3Geometry()

    PatchStorageAllocated  = .FALSE.
    Patch_nX               = -1
    Patch_swX              = -1
    Patch_nE               = -1
    Patch_swE              = -1
    Patch_nSpecies         = -1
    Patch_BatchX3_dX3      = -One
    Patch_CoordinateSystem = ''

  end subroutine ReleaseThornado_Patch

end module ThornadoInitializationModule
