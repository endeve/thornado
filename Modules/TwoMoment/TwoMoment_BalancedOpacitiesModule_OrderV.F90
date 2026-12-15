MODULE TwoMoment_BalancedOpacitiesModule_OrderV

  ! Unified GPU/CPU equilibrium, EOS chemical-potential, and structured collision
  ! rate module for the Order-V balanced neutrino-matter collision solver
  ! (authoritative design sec:processmap, sec:couplednative, sec:normalizationpilot).
  !
  ! Ownership: owns stage-shared energy/coupling arrays, per-point opacity table
  ! scratch, ComputeMatterEquilibrium_Range (split EOS chemical potentials +
  ! parallel discrete Fermi-Dirac equilibrium), and ComputeCollisionOpacities_Range
  ! (unified flat GPU/CPU kernels for EmAb, EC, Iso, NNS, NES, NMS, Pair, NuPair,
  ! Brem, LFE, LFC, IMD, and bounded muon normalization).
  !
  ! Codegen invariants:
  !   - Direct module-array access via TwoMoment_BalancedWorkspaceModule_OrderV
  !     (zero cross-TU array-slice calls between solver and opacity layers).
  !   - Zero runtime THREAD_LIMIT variables (preserves full 256-VGPR budget on gfx90a).
  !   - Zero dynamically indexed small 1-based local arrays and zero local stack
  !     arrays passed across DECLARE TARGET boundaries inside balanced code.
  !
  ! Dependencies: KindModule, ISO_FORTRAN_ENV, ArrayUtilitiesModule,
  ! RadiationFieldsModule, UnitsModule, PhysicalConstantsModule,
  ! EquationOfStateModule_TABLE, OpacityModule_TABLE,
  ! NeutrinoOpacitiesComputationModule, DiscreteEquilibriumModule,
  ! wlChargedLeptonScatteringTableModule, wlLeptonicOpacityTableModule,
  ! wlGeneralLeptonScatteringModuleThornadoInterface, wlEosConstantsModule,
  ! wlSemiLeptonicOpacityModule2D, wlOpacityFieldsModule,
  ! wlNeutralCurrentCorrectionsModule, TwoMoment_BalancedWorkspaceModule_OrderV.

  USE KindModule, ONLY: &
    DP, Zero, One, Pi
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE RadiationFieldsModule, ONLY: &
    iNuE, iNuE_Bar
  USE UnitsModule, ONLY: &
    Gram, Centimeter, MeV, Kelvin, BoltzmannConstant
  USE PhysicalConstantsModule, ONLY: &
    AvogadroConstantMKS, SpeedOfLightCGS, hbarMeVs
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeHeavyMassFraction_TABLE, ComputeHeavyMassNumber_TABLE, &
    ComputeNeutronChemicalPotential_TABLE, ComputeProtonChemicalPotential_TABLE, &
    ComputeElectronChemicalPotential_TABLE, ComputeMuonChemicalPotential_TABLE, &
    ComputeNeutronEffectiveMass_TABLE, ComputeProtonEffectiveMass_TABLE, &
    ComputeNeutronSelfEnergy_TABLE, ComputeProtonSelfEnergy_TABLE, &
    ComputeProtonMassFraction_TABLE, ComputeNeutronMassFraction_TABLE, &
    Eos_MinD, Min_D, Max_D, Min_T, Max_T, Min_Y, Max_Y
  USE OpacityModule_TABLE, ONLY: &
    LocateNuclearCaptureCell, EvaluateNuclearCaptureFine, ProjectNuclearCaptureSpectrum, EC_nE, &
    FermiDirac_Scalar, DivideByFermiDirac, FermiScalingInRange, &
    GetCollisionKernelScale, LocateEmAbIsoTableCell, EvaluateEmAbIsoTableEnergy, &
    EmAb_Muon_Method, MuonCCCorrections, MuonCC_QuadratureNodes, &
    MuonCC_QuadratureWeights, nE_Muon_2D, &
    LocateAlignedOpacityCell, EvaluateAlignedOpacityEntry, &
    NNS_Xi_Nu_N, NNS_Xi_Nu_P, NNS_Xi_NuBar_N, NNS_Xi_NuBar_P
  USE NeutrinoOpacitiesComputationModule, ONLY: &
    DiscreteScatteringBalance
  USE wlChargedLeptonScatteringTableModule, ONLY: &
    LocateChargedLeptonScatteringCell_Point, InterpolateChargedLeptonScatteringTable_Pair
  USE wlLeptonicOpacityTableModule, ONLY: &
    LookupMixedLeptonKernelGrid
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: &
    CalculateGeneralLeptonScatIMDPair_L0, &
    CalculateGeneralLeptonLFELFCPair_L0, &
    CalculateReverseFlavorKernelPair_L0
  USE wlEosConstantsModule, ONLY: &
    mmu
  USE wlSemiLeptonicOpacityModule2D, ONLY: &
    AmpCoeffsType, Calc_AmpCoeffs, Range_pn, Range_pn_D
  USE wlSemiLeptonicOpacityIntegrationModule2D, ONLY: &
    CC2D_CallData, CC2D_RowData, CC2D_RowSetup, CC2D_NodeKernel, CC2D_ApplyPrefactor
  USE DiscreteEquilibriumModule, ONLY: &
    ComputeEquilibriumElementMean, LimitEquilibriumElement
  USE wlOpacityFieldsModule, ONLY: &
    iNeutron_NNS, iProton_NNS
  USE wlNeutralCurrentCorrectionsModule, ONLY: &
    ComputeNCManyBodyCorrection
  USE TwoMoment_BalancedWorkspaceModule_OrderV

  IMPLICIT NONE
  PRIVATE

  ! Physical unit conversion (fm^3 / cm^3) for NNS many-body baryon density.
  REAL(DP), PARAMETER :: CubicFemtometerPerCubicCentimeter = 1.0e-39_DP
  ! Nuclear EC emissivity prefactor in cm^-1 (c = G = k_B = 1 Thornado units).
  REAL(DP), PARAMETER :: NuclearCapturePrefactor = &
    AvogadroConstantMKS * 2.0_DP * (Pi * SpeedOfLightCGS)**2 * hbarMeVs**3 / Centimeter
  ! Bremsstrahlung neutron-proton channel weight relative to pp/nn channels.
  REAL(DP), PARAMETER :: BremPairWeight_np = 28.0_DP / 3.0_DP
  ! IEEE binary64 exponential underflow guards for bounded muon normalization:
  ! EXP(-746) == 0.0_DP identically; EXP(-700) safely avoids subnormal loss.
  REAL(DP), PARAMETER :: ExpUnderflowLogBound      = -700.0_DP
  REAL(DP), PARAMETER :: ExpZeroUnderflowLogBound  = -746.0_DP
  REAL(DP), PARAMETER :: DeepZeroRatioLogThreshold = -1000.0_DP
  REAL(DP), PARAMETER :: DeepZeroInputLossLimit    = 1.0e100_DP
  ! Per-point 2D aligned opacity table cell indices (AlignedPrimary/AlignedFraction).
  INTEGER, PARAMETER :: &
    iAligned_NNS_n     = 1, &
    iAligned_NNS_p     = 2, &
    iAligned_NES       = 3, &
    iAligned_Pair      = 4, &
    iAligned_NuPair    = 5, &
    iAligned_Brem_pp   = 6, &
    iAligned_Brem_nn   = 7, &
    iAligned_Brem_np   = 8, &
    nAlignedTableCells = 8

  ! Thermodynamic table-dimension indices for EmAb/Iso (4D: D, T, Ye, Yp) and EC (3D: D, T, Ye).
  INTEGER, PARAMETER :: &
    iTableDim_D        = 1, &
    iTableDim_T        = 2, &
    iTableDim_Ye       = 3, &
    iTableDim_Yp       = 4, &
    nEmAbIsoTableDims  = 4, &
    nECTableDims       = 3

  ! Stage-shared energy grid, DG limiter operators, and coupling configuration.
  LOGICAL :: OpacitiesInitialized = .FALSE.
  INTEGER :: nE_G_Op = 0, nSpecies_Op = 0, nDOFE_Op = 0, nE_Op = 0
  INTEGER :: nFaces_Op = 0, nX_P_Op = 0, nECFine_Op = 1, nUpperPairs_Op = 0
  INTEGER :: MinEmAbCell_Op = 1, MaxEmAbCell_Op = 1, MinIsoCell_Op = 1, MaxIsoCell_Op = 1
  INTEGER :: nMuonPts_Op = 0, nMuonQuad_Op = 1, nLeptonScatPts_Op = 0, nChargedTablePts_Op = 0
  LOGICAL :: UseGeneralNES_Op = .FALSE.
  LOGICAL :: UseLeptonTable_NES = .FALSE., UseLeptonTable_NMS = .FALSE.
  LOGICAL :: UseLeptonTable_LFE = .FALSE., UseLeptonTable_LFC = .FALSE., UseLeptonTable_IMD = .FALSE.
  LOGICAL :: NNSWeakMagnetism_Op = .FALSE.
  LOGICAL :: NNSManyBody_Op = .FALSE.

  INTEGER,  ALLOCATABLE :: EnergyCell_Op(:), IsoEnergyCell_Op(:), UpperPairE1(:), UpperPairE3(:)
  REAL(DP), ALLOCATABLE :: Energy_G(:), EnergyMeV_G(:), EnergyFrac_G(:), IsoEnergyFrac_G(:)
  REAL(DP), ALLOCATABLE :: EnergyDG_Op(:,:), QuadWeights_Op(:), Reconstruct_Op(:,:)
  REAL(DP), ALLOCATABLE :: ElementWidthsMeV_Op(:), OpacityWeights_Op(:)
  REAL(DP), ALLOCATABLE :: Couplings_Op(:,:), NuPairCouplings_Op(:,:)

  ! Per-point opacity scratch arrays (Dnu_0_2D / OneMinusDnu_0_2D include species
  ! index iS so all 6 species evaluate LimitEquilibriumValues concurrently).
  INTEGER,  ALLOCATABLE :: NeedEquilibriumFlag(:), SpeciesEquilibriumError(:,:)
  INTEGER,  ALLOCATABLE :: NeedEvalPoints(:), NeedMuonEvalPoints(:)
  REAL(DP), ALLOCATABLE :: Dnu_0_2D(:,:,:,:), OneMinusDnu_0_2D(:,:,:,:)
  REAL(DP), ALLOCATABLE :: ElementMeans_2D(:,:,:), OneMinusMean_2D(:,:,:)
  INTEGER,  ALLOCATABLE :: EmAbIsoTableIdx(:,:)
  REAL(DP), ALLOCATABLE :: EmAbIsoTableFrac(:,:)
  REAL(DP), ALLOCATABLE :: Chi_Electron(:,:,:), Chi_Muon(:,:,:), MuonAbs2D_Work(:,:,:)
  REAL(DP), ALLOCATABLE :: MuonE2Min(:,:,:), MuonE2Max(:,:,:), MuonP4Max(:,:,:)
  INTEGER,  ALLOCATABLE :: MuonHasPhaseSpace(:,:,:)
  REAL(DP), ALLOCATABLE :: MuonRowSum(:,:,:,:)
  REAL(DP), ALLOCATABLE :: FlavorRowBound(:,:,:,:)
  INTEGER,  ALLOCATABLE :: FlavorRowOverflow(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Phi_Iso(:,:,:,:), Chi_EC(:,:), EC_FineGridSpectrum(:,:)
  INTEGER,  ALLOCATABLE :: EC_TableIdx(:,:), EC_NeedSpectrum(:)
  REAL(DP), ALLOCATABLE :: EC_TableFrac(:,:), EC_Prefactor(:)
  REAL(DP), ALLOCATABLE :: LeptonScatKernel_Work(:,:,:,:,:), FlavorKernelFwd_Work(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: FlavorKernelRev_Work(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: LeptonDiagKernel_Work(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Dnu_0_Ratio(:,:), InvDnu_0_Ratio(:,:), LogDnu_0_Ratio(:,:)
  REAL(DP), ALLOCATABLE :: Muon_EffMassN(:), Muon_EffMassP(:), Muon_PotentialN(:), Muon_PotentialP(:)
  TYPE(AmpCoeffsType), ALLOCATABLE :: Muon_AmpCoeffs_Channel1(:), Muon_AmpCoeffs_Channel23(:)
  INTEGER,  ALLOCATABLE :: AlignedPrimary(:,:,:)
  REAL(DP), ALLOCATABLE :: AlignedFraction(:,:,:), NNS_Response(:)
  LOGICAL,  ALLOCATABLE :: NuPair_SwapSpeciesOrder(:), Brem_ChannelActive(:,:)
  INTEGER,  ALLOCATABLE :: ChargedTableIdxT(:,:), ChargedTableIdxEta(:,:), ChargedTableSwapped(:,:)
  REAL(DP), ALLOCATABLE :: ChargedTableWeight(:,:,:)
  LOGICAL,  ALLOCATABLE :: ChargedTableActive(:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( OpacitiesInitialized, nE_G_Op, nSpecies_Op, nDOFE_Op, nE_Op, &
  !$OMP   nFaces_Op, nX_P_Op, nECFine_Op, nUpperPairs_Op, &
  !$OMP   MinEmAbCell_Op, MaxEmAbCell_Op, MinIsoCell_Op, MaxIsoCell_Op, &
  !$OMP   nMuonPts_Op, nMuonQuad_Op, nLeptonScatPts_Op, nChargedTablePts_Op, &
  !$OMP   UseGeneralNES_Op, UseLeptonTable_NES, UseLeptonTable_NMS, &
  !$OMP   UseLeptonTable_LFE, UseLeptonTable_LFC, UseLeptonTable_IMD, &
  !$OMP   NNSWeakMagnetism_Op, NNSManyBody_Op, &
  !$OMP   EnergyCell_Op, IsoEnergyCell_Op, UpperPairE1, UpperPairE3, &
  !$OMP   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
  !$OMP   EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
  !$OMP   ElementWidthsMeV_Op, OpacityWeights_Op, &
  !$OMP   Couplings_Op, NuPairCouplings_Op, &
  !$OMP   NeedEquilibriumFlag, SpeciesEquilibriumError, NeedEvalPoints, NeedMuonEvalPoints, &
  !$OMP   Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, OneMinusMean_2D, &
  !$OMP   EmAbIsoTableIdx, EmAbIsoTableFrac, &
  !$OMP   Chi_Electron, Chi_Muon, MuonAbs2D_Work, MuonE2Min, MuonE2Max, MuonP4Max, MuonHasPhaseSpace, MuonRowSum, &
  !$OMP   FlavorRowBound, FlavorRowOverflow, Phi_Iso, Chi_EC, EC_FineGridSpectrum, &
  !$OMP   EC_TableIdx, EC_NeedSpectrum, EC_TableFrac, EC_Prefactor, &
  !$OMP   LeptonScatKernel_Work, FlavorKernelFwd_Work, FlavorKernelRev_Work, LeptonDiagKernel_Work, &
  !$OMP   Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
  !$OMP   Muon_EffMassN, Muon_EffMassP, Muon_PotentialN, Muon_PotentialP, Muon_AmpCoeffs_Channel1, Muon_AmpCoeffs_Channel23, &
  !$OMP   AlignedPrimary, AlignedFraction, NNS_Response, NuPair_SwapSpeciesOrder, Brem_ChannelActive, &
  !$OMP   ChargedTableIdxT, ChargedTableIdxEta, ChargedTableSwapped, ChargedTableWeight, ChargedTableActive )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( OpacitiesInitialized, nE_G_Op, nSpecies_Op, nDOFE_Op, nE_Op, &
  !$ACC   nFaces_Op, nX_P_Op, nECFine_Op, nUpperPairs_Op, &
  !$ACC   MinEmAbCell_Op, MaxEmAbCell_Op, MinIsoCell_Op, MaxIsoCell_Op, &
  !$ACC   nMuonPts_Op, nMuonQuad_Op, nLeptonScatPts_Op, nChargedTablePts_Op, &
  !$ACC   UseGeneralNES_Op, UseLeptonTable_NES, UseLeptonTable_NMS, &
  !$ACC   UseLeptonTable_LFE, UseLeptonTable_LFC, UseLeptonTable_IMD, &
  !$ACC   NNSWeakMagnetism_Op, NNSManyBody_Op, &
  !$ACC   EnergyCell_Op, IsoEnergyCell_Op, UpperPairE1, UpperPairE3, &
  !$ACC   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
  !$ACC   EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
  !$ACC   ElementWidthsMeV_Op, OpacityWeights_Op, &
  !$ACC   Couplings_Op, NuPairCouplings_Op, &
  !$ACC   NeedEquilibriumFlag, SpeciesEquilibriumError, NeedEvalPoints, NeedMuonEvalPoints, &
  !$ACC   Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, OneMinusMean_2D, &
  !$ACC   EmAbIsoTableIdx, EmAbIsoTableFrac, &
  !$ACC   Chi_Electron, Chi_Muon, MuonAbs2D_Work, MuonE2Min, MuonE2Max, MuonP4Max, MuonHasPhaseSpace, MuonRowSum, &
  !$ACC   FlavorRowBound, FlavorRowOverflow, Phi_Iso, Chi_EC, EC_FineGridSpectrum, &
  !$ACC   EC_TableIdx, EC_NeedSpectrum, EC_TableFrac, EC_Prefactor, &
  !$ACC   LeptonScatKernel_Work, FlavorKernelFwd_Work, FlavorKernelRev_Work, LeptonDiagKernel_Work, &
  !$ACC   Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
  !$ACC   Muon_EffMassN, Muon_EffMassP, Muon_PotentialN, Muon_PotentialP, Muon_AmpCoeffs_Channel1, Muon_AmpCoeffs_Channel23, &
  !$ACC   AlignedPrimary, AlignedFraction, NNS_Response, NuPair_SwapSpeciesOrder, Brem_ChannelActive, &
  !$ACC   ChargedTableIdxT, ChargedTableIdxEta, ChargedTableSwapped, ChargedTableWeight, ChargedTableActive )
#endif

  PUBLIC :: EstimateBalancedOpacitiesBytesPerPoint
  PUBLIC :: InitializeBalancedOpacities
  PUBLIC :: FinalizeBalancedOpacities
  PUBLIC :: GetAcceptedEmAbChi
  PUBLIC :: ComputeMatterEquilibrium_Range
  PUBLIC :: ComputeCollisionOpacities_Range

CONTAINS


  PURE REAL(DP) FUNCTION SafeDivDP( Num, Den ) RESULT( Quotient )
    ! Subnormal-safe binary64 quotient Num / Den (2**64 power-of-two rescaling
    ! when |Den| < TINY(1) prevents rcp(subnormal) = Inf under -h fp2=approx).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Num, Den
    REAL(DP), PARAMETER  :: SubnormalScale = 18446744073709551616.0_DP

    IF ( ABS( Den ) < TINY( One ) ) THEN
      Quotient = ( Num * SubnormalScale ) / ( Den * SubnormalScale )
    ELSE
      Quotient = Num / Den
    END IF
  END FUNCTION SafeDivDP


  PURE ELEMENTAL LOGICAL FUNCTION IsFiniteDP( X )
    ! Module-local IEEE-754 binary64 finiteness bitmask (identical to
    ! ArrayUtilitiesModule%IsFiniteDP) so CCE 21 inlines it in device kernels
    ! without cross-module call/spill overhead.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: X
    INTEGER(INT64), PARAMETER :: ExponentMask = ISHFT( 2047_INT64, 52 )

    IsFiniteDP = ( IAND( TRANSFER( X, 0_INT64 ), ExponentMask ) /= ExponentMask )
  END FUNCTION IsFiniteDP


  INTEGER(INT64) FUNCTION EstimateBalancedOpacitiesBytesPerPoint &
    ( nE_G, nSpecies, nE, GeneralNES, UseLeptonTables )
    ! Exact per-point device/host scratch footprint (bytes) of opacity arrays.
    INTEGER, INTENT(in) :: nE_G, nSpecies, nE
    LOGICAL, INTENT(in) :: GeneralNES, UseLeptonTables(5)

    INTEGER(INT64) :: nE64, nS64, nE2, nECFine64, RealCount

    nE64      = INT( MAX( 1, nE_G ), INT64 )
    nS64      = INT( MAX( 2, nSpecies ), INT64 )
    nE2       = nE64 * nE64
    nECFine64 = INT( MAX( 1, EC_nE ), INT64 )

    ! Dnu_0_2D + OneMinusDnu_0_2D (2*nE_G*nS), ElementMeans_2D (nE*nS),
    ! Chi_Electron (2*nE_G), Phi_Iso (4*nE_G), Chi_EC (nE_G), EC_FineGridSpectrum (nECFine),
    ! Dnu_0_Ratio + InvDnu_0_Ratio (2*nE_G*nS).
    RealCount = 7_INT64 * nE64 + 4_INT64 * nE64 * nS64 + INT( MAX( 1, nE ), INT64 ) * nS64 + nECFine64
    IF ( GeneralNES .OR. nSpecies >= 4 ) RealCount = RealCount + 2_INT64 * nE2 * nS64 + 2_INT64 * nE64 * nS64
    IF ( nSpecies >= 4 ) THEN
      RealCount = RealCount + 5_INT64 * nE64 + nE64 * nS64 + 10_INT64 * nE2 + 64_INT64
      RealCount = RealCount + ( 3_INT64 * INT( MAX( 1, nE_Muon_2D ), INT64 ) + 18_INT64 ) * nE64
    END IF
    IF ( ANY( UseLeptonTables(1:2) ) ) RealCount = RealCount + 16_INT64
    EstimateBalancedOpacitiesBytesPerPoint = 8_INT64 * RealCount + 256_INT64
  END FUNCTION EstimateBalancedOpacitiesBytesPerPoint


  SUBROUTINE InitializeBalancedOpacities &
    ( nE_G, nSpecies, nDOFE, nE, nFaces, nX_P, &
      EnergyDG, QuadWeights, Reconstruction, OpacityWeights, &
      Couplings, NuPairCouplings, GeneralNES, UseLeptonTables, &
      NNSWeakMagnetism, NNSManyBody, EnergyCell, EnergyFraction, &
      ElementWidthsMeV, Error, IsoEnergyCell_Option, IsoEnergyFraction_Option )
    ! Allocate and GPU-map stage-shared energy/coupling arrays and per-point
    ! opacity scratch once. Subsequent calls with matching dimensions refresh
    ! stage-shared inputs in-place without reallocating.
    INTEGER,  INTENT(in)  :: nE_G, nSpecies, nDOFE, nE, nFaces, nX_P
    INTEGER,  INTENT(in)  :: EnergyCell(nE_G)
    REAL(DP), INTENT(in)  :: EnergyDG(nDOFE,nE), QuadWeights(nDOFE), Reconstruction(nFaces,nDOFE)
    REAL(DP), INTENT(in)  :: OpacityWeights(nE_G), Couplings(2,nSpecies), NuPairCouplings(2,nSpecies)
    REAL(DP), INTENT(in)  :: EnergyFraction(nE_G), ElementWidthsMeV(nE)
    LOGICAL,  INTENT(in)  :: GeneralNES, UseLeptonTables(5), NNSWeakMagnetism, NNSManyBody
    INTEGER,  INTENT(out) :: Error
    INTEGER,  INTENT(in), OPTIONAL :: IsoEnergyCell_Option(nE_G)
    REAL(DP), INTENT(in), OPTIONAL :: IsoEnergyFraction_Option(nE_G)

    INTEGER :: nECFine, nUpperPairs, nMuonPoints, nMuonQuad, nLeptonScatPoints, nChargedTablePoints
    INTEGER :: iStat, iE, iNodeE, iN_E, iE1, iE3, iPair
    LOGICAL :: NeedAlloc, NeedRefresh

    Error = 1
    IF ( nE_G < 1 .OR. nDOFE < 1 .OR. nE < 1 .OR. nFaces < nDOFE .OR. nX_P < 1 ) RETURN
    IF ( nE_G /= nDOFE * nE ) RETURN
    IF ( nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    IF ( ANY( OpacityWeights <= Zero ) .OR. ANY( Couplings < Zero ) .OR. ANY( NuPairCouplings < Zero ) ) RETURN
    IF ( ANY( ElementWidthsMeV <= Zero ) .OR. ANY( QuadWeights <= Zero ) ) RETURN

    nECFine             = MAX( 1, EC_nE )
    nUpperPairs         = ( nE_G * ( nE_G + 1 ) ) / 2
    nMuonPoints         = MERGE( nX_P, 1, nSpecies >= 4 )
    nMuonQuad           = MERGE( MAX( 1, nE_Muon_2D ), 1, nSpecies >= 4 )
    nLeptonScatPoints   = MERGE( nX_P, 1, GeneralNES .OR. nSpecies >= 4 )
    nChargedTablePoints = MERGE( nX_P, 1, ANY( UseLeptonTables(1:2) ) )
    NeedAlloc = .NOT. OpacitiesInitialized &
      .OR. nE_G_Op /= nE_G .OR. nSpecies_Op /= nSpecies .OR. nDOFE_Op /= nDOFE &
      .OR. nE_Op /= nE .OR. nFaces_Op /= nFaces &
      .OR. nX_P_Op < nX_P .OR. nECFine_Op /= nECFine &
      .OR. nMuonPts_Op < nMuonPoints &
      .OR. nMuonQuad_Op < nMuonQuad &
      .OR. nLeptonScatPts_Op < nLeptonScatPoints &
      .OR. nChargedTablePts_Op < nChargedTablePoints

    IF ( NeedAlloc ) THEN
      CALL FinalizeBalancedOpacities()
      Error = 5
      ALLOCATE( EnergyCell_Op(nE_G), IsoEnergyCell_Op(nE_G), &
                UpperPairE1(nUpperPairs), UpperPairE3(nUpperPairs), &
                Energy_G(nE_G), EnergyMeV_G(nE_G), EnergyFrac_G(nE_G), IsoEnergyFrac_G(nE_G), &
                EnergyDG_Op(nDOFE,nE), QuadWeights_Op(nDOFE), Reconstruct_Op(nFaces,nDOFE), &
                ElementWidthsMeV_Op(nE), OpacityWeights_Op(nE_G), &
                Couplings_Op(2,nSpecies), NuPairCouplings_Op(2,nSpecies), &
                NeedEquilibriumFlag(nX_P), SpeciesEquilibriumError(nSpecies,nX_P), &
                NeedEvalPoints(nX_P), NeedMuonEvalPoints(nX_P), &
                Dnu_0_2D(nDOFE,nE,nSpecies,nX_P), OneMinusDnu_0_2D(nDOFE,nE,nSpecies,nX_P), &
                ElementMeans_2D(nE,nSpecies,nX_P), OneMinusMean_2D(nE,nSpecies,nX_P), &
                EmAbIsoTableIdx(nEmAbIsoTableDims,nX_P), EmAbIsoTableFrac(nEmAbIsoTableDims,nX_P), &
                Chi_Electron(nE_G,2,nX_P), Chi_Muon(nE_G,2,nMuonPoints), &
                MuonAbs2D_Work(3,nE_G,nMuonPoints), &
                MuonE2Min(3,nE_G,nMuonPoints), MuonE2Max(3,nE_G,nMuonPoints), &
                MuonP4Max(3,nE_G,nMuonPoints), MuonHasPhaseSpace(3,nE_G,nMuonPoints), &
                MuonRowSum(nMuonQuad,3,nE_G,nMuonPoints), &
                FlavorRowBound(nE_G,2,nFlavorChannels,nMuonPoints), &
                FlavorRowOverflow(nE_G,2,nFlavorChannels,nMuonPoints), &
                Phi_Iso(nE_G,2,2,nX_P), Chi_EC(nE_G,nX_P), EC_FineGridSpectrum(nECFine,nX_P), &
                EC_TableIdx(nECTableDims,nX_P), EC_NeedSpectrum(nX_P), EC_TableFrac(nECTableDims,nX_P), EC_Prefactor(nX_P), &
                LeptonScatKernel_Work(nE_G,nE_G,nSpecies,2,nLeptonScatPoints), &
                FlavorKernelFwd_Work(nE_G,nE_G,2,3,nMuonPoints), &
                FlavorKernelRev_Work(nE_G,nE_G,2,2,nMuonPoints), &
                LeptonDiagKernel_Work(nE_G,nSpecies,2,nLeptonScatPoints), &
                Dnu_0_Ratio(nE_G*nSpecies,nX_P), InvDnu_0_Ratio(nE_G*nSpecies,nX_P), &
                LogDnu_0_Ratio(nE_G*nSpecies,nMuonPoints), &
                Muon_EffMassN(nMuonPoints), Muon_EffMassP(nMuonPoints), &
                Muon_PotentialN(nMuonPoints), Muon_PotentialP(nMuonPoints), &
                Muon_AmpCoeffs_Channel1(nMuonPoints), Muon_AmpCoeffs_Channel23(nMuonPoints), &
                AlignedPrimary(2,nAlignedTableCells,nX_P), &
                AlignedFraction(2,nAlignedTableCells,nX_P), &
                NNS_Response(nX_P), NuPair_SwapSpeciesOrder(nX_P), Brem_ChannelActive(3,nX_P), &
                ChargedTableIdxT(2,nChargedTablePoints), ChargedTableIdxEta(2,nChargedTablePoints), &
                ChargedTableSwapped(2,nChargedTablePoints), ChargedTableWeight(6,2,nChargedTablePoints), &
                ChargedTableActive(2,nX_P), &
                STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeBalancedOpacities()
        RETURN
      END IF
      FlavorKernelRev_Work      = Zero
      nE_G_Op            = nE_G
      nSpecies_Op        = nSpecies
      nDOFE_Op           = nDOFE
      nE_Op              = nE
      nFaces_Op          = nFaces
      nX_P_Op            = nX_P
      nECFine_Op         = nECFine
      nUpperPairs_Op     = nUpperPairs
      nMuonPts_Op        = nMuonPoints
      nMuonQuad_Op       = nMuonQuad
      nLeptonScatPts_Op  = nLeptonScatPoints
      nChargedTablePts_Op = nChargedTablePoints
      iPair = 0
      DO iE3 = 1, nE_G
        DO iE1 = iE3, nE_G
          iPair              = iPair + 1
          UpperPairE1(iPair) = iE1
          UpperPairE3(iPair) = iE3
        END DO
      END DO
      NeedRefresh = .TRUE.
    ELSE
      NeedRefresh = ( UseGeneralNES_Op .NEQV. GeneralNES ) &
        .OR. ( UseLeptonTable_NES .NEQV. UseLeptonTables(1) ) &
        .OR. ( UseLeptonTable_NMS .NEQV. UseLeptonTables(2) ) &
        .OR. ( UseLeptonTable_LFE .NEQV. UseLeptonTables(3) ) &
        .OR. ( UseLeptonTable_LFC .NEQV. UseLeptonTables(4) ) &
        .OR. ( UseLeptonTable_IMD .NEQV. UseLeptonTables(5) ) &
        .OR. ( NNSWeakMagnetism_Op .NEQV. NNSWeakMagnetism ) &
        .OR. ( NNSManyBody_Op .NEQV. NNSManyBody ) &
        .OR. ANY( EnergyCell_Op /= EnergyCell ) &
        .OR. ANY( EnergyFrac_G /= EnergyFraction ) &
        .OR. ANY( EnergyDG_Op /= EnergyDG ) &
        .OR. ANY( QuadWeights_Op /= QuadWeights ) &
        .OR. ANY( Reconstruct_Op /= Reconstruction ) &
        .OR. ANY( ElementWidthsMeV_Op /= ElementWidthsMeV ) &
        .OR. ANY( OpacityWeights_Op /= OpacityWeights ) &
        .OR. ANY( Couplings_Op /= Couplings ) &
        .OR. ANY( NuPairCouplings_Op /= NuPairCouplings )
      IF ( .NOT. NeedRefresh ) THEN
        IF ( PRESENT( IsoEnergyCell_Option ) ) THEN
          NeedRefresh = ANY( IsoEnergyCell_Op /= IsoEnergyCell_Option )
        ELSE
          NeedRefresh = ANY( IsoEnergyCell_Op /= EnergyCell )
        END IF
      END IF
      IF ( .NOT. NeedRefresh ) THEN
        IF ( PRESENT( IsoEnergyFraction_Option ) ) THEN
          NeedRefresh = ANY( IsoEnergyFrac_G /= IsoEnergyFraction_Option )
        ELSE
          NeedRefresh = ANY( IsoEnergyFrac_G /= EnergyFraction )
        END IF
      END IF
      IF ( .NOT. NeedRefresh ) THEN
        Error = 0
        RETURN
      END IF
    END IF

    UseGeneralNES_Op    = GeneralNES
    UseLeptonTable_NES  = UseLeptonTables(1)
    UseLeptonTable_NMS  = UseLeptonTables(2)
    UseLeptonTable_LFE  = UseLeptonTables(3)
    UseLeptonTable_LFC  = UseLeptonTables(4)
    UseLeptonTable_IMD  = UseLeptonTables(5)
    NNSWeakMagnetism_Op = NNSWeakMagnetism
    NNSManyBody_Op      = NNSManyBody
    EnergyCell_Op       = EnergyCell
    EnergyFrac_G        = EnergyFraction
    IF ( PRESENT( IsoEnergyCell_Option ) ) THEN
      IsoEnergyCell_Op  = IsoEnergyCell_Option
    ELSE
      IsoEnergyCell_Op  = EnergyCell
    END IF
    IF ( PRESENT( IsoEnergyFraction_Option ) ) THEN
      IsoEnergyFrac_G   = IsoEnergyFraction_Option
    ELSE
      IsoEnergyFrac_G   = EnergyFraction
    END IF
    MinEmAbCell_Op      = MINVAL( EnergyCell_Op )
    MaxEmAbCell_Op      = MAXVAL( EnergyCell_Op )
    MinIsoCell_Op       = MINVAL( IsoEnergyCell_Op )
    MaxIsoCell_Op       = MAXVAL( IsoEnergyCell_Op )
    EnergyDG_Op         = EnergyDG
    QuadWeights_Op      = QuadWeights
    Reconstruct_Op      = Reconstruction
    ElementWidthsMeV_Op = ElementWidthsMeV
    OpacityWeights_Op   = OpacityWeights
    Couplings_Op        = Couplings
    NuPairCouplings_Op  = NuPairCouplings

    DO iE = 1, nE
      DO iNodeE = 1, nDOFE
        iN_E              = ( iE - 1 ) * nDOFE + iNodeE
        Energy_G(iN_E)    = EnergyDG(iNodeE,iE)
        EnergyMeV_G(iN_E) = EnergyDG(iNodeE,iE) / MeV
      END DO
    END DO

    IF ( .NOT. ALL( IsFiniteDP( Energy_G ) ) .OR. ANY( Energy_G <= Zero ) ) THEN
      Error = 1
      RETURN
    END IF

    OpacitiesInitialized = .TRUE.

    IF ( NeedAlloc ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO &
      !$OMP ( OpacitiesInitialized, nE_G_Op, nSpecies_Op, nDOFE_Op, nE_Op, &
      !$OMP   nFaces_Op, nX_P_Op, nECFine_Op, nUpperPairs_Op, &
      !$OMP   MinEmAbCell_Op, MaxEmAbCell_Op, MinIsoCell_Op, MaxIsoCell_Op, &
      !$OMP   nMuonPts_Op, nMuonQuad_Op, nLeptonScatPts_Op, nChargedTablePts_Op, &
      !$OMP   UseGeneralNES_Op, UseLeptonTable_NES, UseLeptonTable_NMS, &
      !$OMP   UseLeptonTable_LFE, UseLeptonTable_LFC, UseLeptonTable_IMD, &
      !$OMP   NNSWeakMagnetism_Op, NNSManyBody_Op )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to: EnergyCell_Op, IsoEnergyCell_Op, UpperPairE1, UpperPairE3, &
      !$OMP          Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$OMP          EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
      !$OMP          ElementWidthsMeV_Op, OpacityWeights_Op, &
      !$OMP          Couplings_Op, NuPairCouplings_Op, FlavorKernelRev_Work ) &
      !$OMP MAP( alloc: NeedEquilibriumFlag, SpeciesEquilibriumError, NeedEvalPoints, NeedMuonEvalPoints, &
      !$OMP             Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, OneMinusMean_2D, &
      !$OMP             EmAbIsoTableIdx, EmAbIsoTableFrac, &
      !$OMP             Chi_Electron, Chi_Muon, MuonAbs2D_Work, MuonE2Min, MuonE2Max, MuonP4Max, MuonHasPhaseSpace, MuonRowSum, &
      !$OMP   FlavorRowBound, FlavorRowOverflow, Phi_Iso, Chi_EC, EC_FineGridSpectrum, &
      !$OMP             EC_TableIdx, EC_NeedSpectrum, EC_TableFrac, EC_Prefactor, &
      !$OMP             LeptonScatKernel_Work, FlavorKernelFwd_Work, LeptonDiagKernel_Work, &
      !$OMP             Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$OMP             Muon_EffMassN, Muon_EffMassP, Muon_PotentialN, Muon_PotentialP, Muon_AmpCoeffs_Channel1, &
      !$OMP   Muon_AmpCoeffs_Channel23, &
      !$OMP             AlignedPrimary, AlignedFraction, NNS_Response, NuPair_SwapSpeciesOrder, Brem_ChannelActive, &
      !$OMP             ChargedTableIdxT, ChargedTableIdxEta, ChargedTableSwapped, ChargedTableWeight, ChargedTableActive )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( OpacitiesInitialized, nE_G_Op, nSpecies_Op, nDOFE_Op, nE_Op, &
      !$ACC                nFaces_Op, nX_P_Op, nECFine_Op, nUpperPairs_Op, &
      !$ACC                MinEmAbCell_Op, MaxEmAbCell_Op, MinIsoCell_Op, MaxIsoCell_Op, &
      !$ACC                nMuonPts_Op, nMuonQuad_Op, nLeptonScatPts_Op, nChargedTablePts_Op, &
      !$ACC                UseGeneralNES_Op, UseLeptonTable_NES, UseLeptonTable_NMS, &
      !$ACC                UseLeptonTable_LFE, UseLeptonTable_LFC, UseLeptonTable_IMD, &
      !$ACC                NNSWeakMagnetism_Op, NNSManyBody_Op )
      !$ACC ENTER DATA &
      !$ACC COPYIN( EnergyCell_Op, IsoEnergyCell_Op, UpperPairE1, UpperPairE3, &
      !$ACC         Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$ACC         EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
      !$ACC         ElementWidthsMeV_Op, OpacityWeights_Op, &
      !$ACC         Couplings_Op, NuPairCouplings_Op, FlavorKernelRev_Work ) &
      !$ACC CREATE( NeedEquilibriumFlag, SpeciesEquilibriumError, NeedEvalPoints, NeedMuonEvalPoints, &
      !$ACC         Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, OneMinusMean_2D, &
      !$ACC         EmAbIsoTableIdx, EmAbIsoTableFrac, &
      !$ACC         Chi_Electron, Chi_Muon, MuonAbs2D_Work, MuonE2Min, MuonE2Max, MuonP4Max, MuonHasPhaseSpace, MuonRowSum, &
      !$ACC   FlavorRowBound, FlavorRowOverflow, Phi_Iso, Chi_EC, EC_FineGridSpectrum, &
      !$ACC         EC_TableIdx, EC_NeedSpectrum, EC_TableFrac, EC_Prefactor, &
      !$ACC         LeptonScatKernel_Work, FlavorKernelFwd_Work, LeptonDiagKernel_Work, &
      !$ACC         Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$ACC         Muon_EffMassN, Muon_EffMassP, Muon_PotentialN, Muon_PotentialP, Muon_AmpCoeffs_Channel1, &
      !$ACC   Muon_AmpCoeffs_Channel23, &
      !$ACC         AlignedPrimary, AlignedFraction, NNS_Response, NuPair_SwapSpeciesOrder, Brem_ChannelActive, &
      !$ACC         ChargedTableIdxT, ChargedTableIdxEta, ChargedTableSwapped, ChargedTableWeight, ChargedTableActive )
#endif
    ELSE
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO( UseGeneralNES_Op, UseLeptonTable_NES, UseLeptonTable_NMS, &
      !$OMP                   UseLeptonTable_LFE, UseLeptonTable_LFC, UseLeptonTable_IMD, &
      !$OMP                   NNSWeakMagnetism_Op, NNSManyBody_Op, &
      !$OMP                   MinEmAbCell_Op, MaxEmAbCell_Op, MinIsoCell_Op, MaxIsoCell_Op, &
      !$OMP                   EnergyCell_Op, IsoEnergyCell_Op, &
      !$OMP                   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$OMP                   EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
      !$OMP                   ElementWidthsMeV_Op, OpacityWeights_Op, &
      !$OMP                   Couplings_Op, NuPairCouplings_Op )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( UseGeneralNES_Op, UseLeptonTable_NES, UseLeptonTable_NMS, &
      !$ACC                UseLeptonTable_LFE, UseLeptonTable_LFC, UseLeptonTable_IMD, &
      !$ACC                NNSWeakMagnetism_Op, NNSManyBody_Op, &
      !$ACC                MinEmAbCell_Op, MaxEmAbCell_Op, MinIsoCell_Op, MaxIsoCell_Op, &
      !$ACC                EnergyCell_Op, IsoEnergyCell_Op, &
      !$ACC                Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$ACC                EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
      !$ACC                ElementWidthsMeV_Op, OpacityWeights_Op, &
      !$ACC                Couplings_Op, NuPairCouplings_Op )
#endif
    END IF

    Error = 0
  END SUBROUTINE InitializeBalancedOpacities


  SUBROUTINE FinalizeBalancedOpacities()
    ! Release all opacity GPU maps and host allocations.
    IF ( OpacitiesInitialized ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: EnergyCell_Op, IsoEnergyCell_Op, UpperPairE1, UpperPairE3, &
      !$OMP               Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$OMP               EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
      !$OMP               ElementWidthsMeV_Op, OpacityWeights_Op, &
      !$OMP               Couplings_Op, NuPairCouplings_Op, &
      !$OMP               NeedEquilibriumFlag, SpeciesEquilibriumError, NeedEvalPoints, NeedMuonEvalPoints, &
      !$OMP               Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, OneMinusMean_2D, &
      !$OMP               EmAbIsoTableIdx, EmAbIsoTableFrac, &
      !$OMP               Chi_Electron, Chi_Muon, MuonAbs2D_Work, MuonE2Min, MuonE2Max, MuonP4Max, MuonHasPhaseSpace, &
      !$OMP   MuonRowSum, FlavorRowBound, FlavorRowOverflow, Phi_Iso, Chi_EC, EC_FineGridSpectrum, &
      !$OMP               EC_TableIdx, EC_NeedSpectrum, EC_TableFrac, EC_Prefactor, &
      !$OMP               LeptonScatKernel_Work, FlavorKernelFwd_Work, FlavorKernelRev_Work, LeptonDiagKernel_Work, &
      !$OMP               Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$OMP               Muon_EffMassN, Muon_EffMassP, Muon_PotentialN, Muon_PotentialP, Muon_AmpCoeffs_Channel1, &
      !$OMP   Muon_AmpCoeffs_Channel23, &
      !$OMP               AlignedPrimary, AlignedFraction, NNS_Response, NuPair_SwapSpeciesOrder, Brem_ChannelActive, &
      !$OMP               ChargedTableIdxT, ChargedTableIdxEta, ChargedTableSwapped, ChargedTableWeight, ChargedTableActive )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA DELETE( EnergyCell_Op, IsoEnergyCell_Op, UpperPairE1, UpperPairE3, &
      !$ACC                   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$ACC                   EnergyDG_Op, QuadWeights_Op, Reconstruct_Op, &
      !$ACC                   ElementWidthsMeV_Op, OpacityWeights_Op, &
      !$ACC                   Couplings_Op, NuPairCouplings_Op, &
      !$ACC                   NeedEquilibriumFlag, SpeciesEquilibriumError, NeedEvalPoints, NeedMuonEvalPoints, &
      !$ACC                   Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, OneMinusMean_2D, &
      !$ACC                   EmAbIsoTableIdx, EmAbIsoTableFrac, &
      !$ACC                   Chi_Electron, Chi_Muon, MuonAbs2D_Work, MuonE2Min, MuonE2Max, MuonP4Max, MuonHasPhaseSpace, &
      !$ACC   MuonRowSum, FlavorRowBound, FlavorRowOverflow, Phi_Iso, Chi_EC, EC_FineGridSpectrum, &
      !$ACC                   EC_TableIdx, EC_NeedSpectrum, EC_TableFrac, EC_Prefactor, &
      !$ACC                   LeptonScatKernel_Work, FlavorKernelFwd_Work, FlavorKernelRev_Work, LeptonDiagKernel_Work, &
      !$ACC                   Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$ACC                   Muon_EffMassN, Muon_EffMassP, Muon_PotentialN, Muon_PotentialP, Muon_AmpCoeffs_Channel1, &
      !$ACC   Muon_AmpCoeffs_Channel23, &
      !$ACC                   AlignedPrimary, AlignedFraction, NNS_Response, NuPair_SwapSpeciesOrder, Brem_ChannelActive, &
      !$ACC                   ChargedTableIdxT, ChargedTableIdxEta, ChargedTableSwapped, ChargedTableWeight, ChargedTableActive )
#endif
    END IF

    IF ( ALLOCATED(EnergyCell_Op) )           DEALLOCATE( EnergyCell_Op )
    IF ( ALLOCATED(IsoEnergyCell_Op) )        DEALLOCATE( IsoEnergyCell_Op )
    IF ( ALLOCATED(UpperPairE1) )             DEALLOCATE( UpperPairE1 )
    IF ( ALLOCATED(UpperPairE3) )             DEALLOCATE( UpperPairE3 )
    IF ( ALLOCATED(Energy_G) )                DEALLOCATE( Energy_G )
    IF ( ALLOCATED(EnergyMeV_G) )             DEALLOCATE( EnergyMeV_G )
    IF ( ALLOCATED(EnergyFrac_G) )            DEALLOCATE( EnergyFrac_G )
    IF ( ALLOCATED(IsoEnergyFrac_G) )         DEALLOCATE( IsoEnergyFrac_G )
    IF ( ALLOCATED(EnergyDG_Op) )             DEALLOCATE( EnergyDG_Op )
    IF ( ALLOCATED(QuadWeights_Op) )          DEALLOCATE( QuadWeights_Op )
    IF ( ALLOCATED(Reconstruct_Op) )          DEALLOCATE( Reconstruct_Op )
    IF ( ALLOCATED(ElementWidthsMeV_Op) )     DEALLOCATE( ElementWidthsMeV_Op )
    IF ( ALLOCATED(OpacityWeights_Op) )       DEALLOCATE( OpacityWeights_Op )
    IF ( ALLOCATED(Couplings_Op) )            DEALLOCATE( Couplings_Op )
    IF ( ALLOCATED(NuPairCouplings_Op) )      DEALLOCATE( NuPairCouplings_Op )
    IF ( ALLOCATED(NeedEquilibriumFlag) )     DEALLOCATE( NeedEquilibriumFlag )
    IF ( ALLOCATED(SpeciesEquilibriumError) ) DEALLOCATE( SpeciesEquilibriumError )
    IF ( ALLOCATED(NeedEvalPoints) )          DEALLOCATE( NeedEvalPoints )
    IF ( ALLOCATED(NeedMuonEvalPoints) )      DEALLOCATE( NeedMuonEvalPoints )
    IF ( ALLOCATED(Dnu_0_2D) )                DEALLOCATE( Dnu_0_2D )
    IF ( ALLOCATED(OneMinusDnu_0_2D) )        DEALLOCATE( OneMinusDnu_0_2D )
    IF ( ALLOCATED(ElementMeans_2D) )         DEALLOCATE( ElementMeans_2D )
    IF ( ALLOCATED(OneMinusMean_2D) )         DEALLOCATE( OneMinusMean_2D )
    IF ( ALLOCATED(EmAbIsoTableIdx) )            DEALLOCATE( EmAbIsoTableIdx )
    IF ( ALLOCATED(EmAbIsoTableFrac) )            DEALLOCATE( EmAbIsoTableFrac )
    IF ( ALLOCATED(Chi_Electron) )            DEALLOCATE( Chi_Electron )
    IF ( ALLOCATED(Chi_Muon) )                DEALLOCATE( Chi_Muon )
    IF ( ALLOCATED(MuonAbs2D_Work) )           DEALLOCATE( MuonAbs2D_Work )
    IF ( ALLOCATED(MuonE2Min) )               DEALLOCATE( MuonE2Min )
    IF ( ALLOCATED(MuonE2Max) )               DEALLOCATE( MuonE2Max )
    IF ( ALLOCATED(MuonP4Max) )               DEALLOCATE( MuonP4Max )
    IF ( ALLOCATED(MuonHasPhaseSpace) )               DEALLOCATE( MuonHasPhaseSpace )
    IF ( ALLOCATED(MuonRowSum) )              DEALLOCATE( MuonRowSum )
    IF ( ALLOCATED(FlavorRowBound) )          DEALLOCATE( FlavorRowBound )
    IF ( ALLOCATED(FlavorRowOverflow) )       DEALLOCATE( FlavorRowOverflow )
    IF ( ALLOCATED(Phi_Iso) )                 DEALLOCATE( Phi_Iso )
    IF ( ALLOCATED(Chi_EC) )                  DEALLOCATE( Chi_EC )
    IF ( ALLOCATED(EC_FineGridSpectrum) )             DEALLOCATE( EC_FineGridSpectrum )
    IF ( ALLOCATED(EC_TableIdx) )                DEALLOCATE( EC_TableIdx )
    IF ( ALLOCATED(EC_NeedSpectrum) )             DEALLOCATE( EC_NeedSpectrum )
    IF ( ALLOCATED(EC_TableFrac) )                DEALLOCATE( EC_TableFrac )
    IF ( ALLOCATED(EC_Prefactor) )            DEALLOCATE( EC_Prefactor )
    IF ( ALLOCATED(LeptonScatKernel_Work) )          DEALLOCATE( LeptonScatKernel_Work )
    IF ( ALLOCATED(FlavorKernelFwd_Work) )              DEALLOCATE( FlavorKernelFwd_Work )
    IF ( ALLOCATED(FlavorKernelRev_Work) )           DEALLOCATE( FlavorKernelRev_Work )
    IF ( ALLOCATED(LeptonDiagKernel_Work) )          DEALLOCATE( LeptonDiagKernel_Work )
    IF ( ALLOCATED(Dnu_0_Ratio) )             DEALLOCATE( Dnu_0_Ratio )
    IF ( ALLOCATED(InvDnu_0_Ratio) )          DEALLOCATE( InvDnu_0_Ratio )
    IF ( ALLOCATED(LogDnu_0_Ratio) )          DEALLOCATE( LogDnu_0_Ratio )
    IF ( ALLOCATED(Muon_EffMassN) )              DEALLOCATE( Muon_EffMassN )
    IF ( ALLOCATED(Muon_EffMassP) )              DEALLOCATE( Muon_EffMassP )
    IF ( ALLOCATED(Muon_PotentialN) )                 DEALLOCATE( Muon_PotentialN )
    IF ( ALLOCATED(Muon_PotentialP) )                 DEALLOCATE( Muon_PotentialP )
    IF ( ALLOCATED(Muon_AmpCoeffs_Channel1) )            DEALLOCATE( Muon_AmpCoeffs_Channel1 )
    IF ( ALLOCATED(Muon_AmpCoeffs_Channel23) )           DEALLOCATE( Muon_AmpCoeffs_Channel23 )
    IF ( ALLOCATED(AlignedPrimary) )          DEALLOCATE( AlignedPrimary )
    IF ( ALLOCATED(AlignedFraction) )         DEALLOCATE( AlignedFraction )
    IF ( ALLOCATED(NNS_Response) )            DEALLOCATE( NNS_Response )
    IF ( ALLOCATED(NuPair_SwapSpeciesOrder) )             DEALLOCATE( NuPair_SwapSpeciesOrder )
    IF ( ALLOCATED(Brem_ChannelActive) )      DEALLOCATE( Brem_ChannelActive )
    IF ( ALLOCATED(ChargedTableIdxT) )           DEALLOCATE( ChargedTableIdxT )
    IF ( ALLOCATED(ChargedTableIdxEta) )           DEALLOCATE( ChargedTableIdxEta )
    IF ( ALLOCATED(ChargedTableSwapped) )         DEALLOCATE( ChargedTableSwapped )
    IF ( ALLOCATED(ChargedTableWeight) )            DEALLOCATE( ChargedTableWeight )
    IF ( ALLOCATED(ChargedTableActive) )       DEALLOCATE( ChargedTableActive )

    OpacitiesInitialized = .FALSE.
    nE_G_Op              = 0
    nSpecies_Op          = 0
    nDOFE_Op             = 0
    nE_Op                = 0
    nFaces_Op            = 0
    nX_P_Op              = 0
    nECFine_Op           = 1
    nUpperPairs_Op       = 0
    nMuonPts_Op          = 0
    nLeptonScatPts_Op    = 0
    nChargedTablePts_Op  = 0
  END SUBROUTINE FinalizeBalancedOpacities


  PURE REAL(DP) FUNCTION GetAcceptedEmAbChi( iX, iN_E, iS, EmAbElectron, EmAbMuon )
    ! Read the last evaluated free-nucleon EmAb opacity for AcceptedEmAbRate diagnostics.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iX, iN_E, iS
    LOGICAL, INTENT(in) :: EmAbElectron, EmAbMuon

    GetAcceptedEmAbChi = Zero
    IF ( iS <= 2 .AND. EmAbElectron ) THEN
      GetAcceptedEmAbChi = Chi_Electron(iN_E,iS,iX)
    ELSE IF ( iS >= 3 .AND. iS <= 4 .AND. EmAbMuon ) THEN
      GetAcceptedEmAbChi = Chi_Muon(iN_E,iS-2,iX)
    END IF
  END FUNCTION GetAcceptedEmAbChi


  PURE SUBROUTINE ApplyDetailedBalancePair_Scalar &
    ( IsPair, PreserveGain, Zero1, Zero2, InputGain, InputLoss, &
      F0_1, F0_2, OneMinusF0_1, OneMinusF0_2, Gain, Loss, Error )
    ! Scalar detailed-balance boundary handler (design eq:processbalance):
    ! preserves one canonical microscopic rate and computes the opposite rate
    ! from (F0_1, F0_2, OneMinusF0_1, OneMinusF0_2) without overflow or
    ! local stack array arguments.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)  :: IsPair, PreserveGain, Zero1, Zero2
    REAL(DP), INTENT(in)  :: InputGain, InputLoss, F0_1, F0_2, OneMinusF0_1, OneMinusF0_2
    REAL(DP), INTENT(out) :: Gain, Loss
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: InputRate, Ratio1, Ratio2, LargeR, SmallR, Num, Den, OneMinusRatio, NumberProduction, Val

    Gain  = Zero
    Loss  = Zero
    Error = 1
    IF ( .NOT. ( IsFiniteDP( InputGain ) .AND. IsFiniteDP( InputLoss ) &
                 .AND. IsFiniteDP( F0_1 ) .AND. IsFiniteDP( F0_2 ) &
                 .AND. IsFiniteDP( OneMinusF0_1 ) .AND. IsFiniteDP( OneMinusF0_2 ) ) ) RETURN
    IF ( MIN( InputGain, InputLoss, F0_1, F0_2, OneMinusF0_1, OneMinusF0_2 ) < Zero ) RETURN
    IF ( MAX( F0_1, F0_2, OneMinusF0_1, OneMinusF0_2 ) > One ) RETURN
    IF ( IsPair .AND. PreserveGain ) RETURN
    IF ( ( Zero1 .AND. F0_1 /= Zero ) .OR. ( Zero2 .AND. F0_2 /= Zero ) ) RETURN

    Error = 4
    IF ( OneMinusF0_1 <= Zero .OR. OneMinusF0_2 <= Zero ) RETURN
    Gain = InputGain
    Loss = InputLoss

    IF ( ( .NOT. IsPair ) .AND. F0_1 == Zero .AND. F0_2 == Zero ) THEN
      Error = 0
      RETURN
    END IF
    IF ( ( .NOT. IsPair ) .AND. PreserveGain .AND. F0_1 == Zero ) THEN
      Gain  = Zero
      Error = 0
      RETURN
    END IF
    IF ( Zero1 .OR. Zero2 ) THEN
      IF ( IsPair .OR. ( Zero1 .AND. .NOT. Zero2 ) ) Gain = Zero
      IF ( ( .NOT. IsPair ) .AND. Zero2 .AND. .NOT. Zero1 ) Loss = Zero
      Error = 0
      RETURN
    END IF

    IF ( IsPair ) THEN
      InputRate = InputLoss
      IF ( F0_1 == Zero .OR. F0_2 == Zero .OR. InputRate == Zero ) THEN
        Gain  = Zero
        Error = 0
        RETURN
      END IF
      Ratio1 = F0_1 / OneMinusF0_1
      Ratio2 = F0_2 / OneMinusF0_2
      LargeR = MAX( Ratio1, Ratio2 )
      SmallR = MIN( Ratio1, Ratio2 )
      IF ( LargeR > One ) THEN
        IF ( InputRate > HUGE( One ) / LargeR ) THEN
          IF ( SmallR >= One ) RETURN
          NumberProduction = InputRate * SmallR
          IF ( NumberProduction > HUGE( One ) / LargeR ) RETURN
          Val = NumberProduction * LargeR
        ELSE
          NumberProduction = InputRate * LargeR
          IF ( SmallR > One ) THEN
            IF ( NumberProduction > HUGE( One ) / SmallR ) RETURN
          END IF
          Val = NumberProduction * SmallR
        END IF
      ELSE
        Val = ( InputRate * LargeR ) * SmallR
      END IF
      Gain  = Val
      Error = 0
      RETURN
    END IF

    IF ( PreserveGain ) THEN
      InputRate     = InputGain
      Num           = F0_2
      Den           = F0_1
      OneMinusRatio = OneMinusF0_1 / OneMinusF0_2
    ELSE
      InputRate     = InputLoss
      Num           = F0_1
      Den           = F0_2
      OneMinusRatio = OneMinusF0_2 / OneMinusF0_1
    END IF
    IF ( Den <= Zero ) RETURN
    IF ( Num == Zero .OR. InputRate == Zero ) THEN
      IF ( PreserveGain ) THEN
        Loss = Zero
      ELSE
        Gain = Zero
      END IF
      Error = 0
      RETURN
    END IF

    IF ( InputRate >= SafeDivDP( TINY( One ), Num ) ) THEN
      NumberProduction = InputRate * Num
      IF ( NumberProduction > HUGE( One ) * Den ) RETURN
      Val = SafeDivDP( NumberProduction, Den )
    ELSE
      Val = SafeDivDP( MIN( InputRate, Num ), Den ) * MAX( InputRate, Num )
    END IF
    IF ( OneMinusRatio > One ) THEN
      IF ( Val > HUGE( One ) / OneMinusRatio ) RETURN
    END IF
    Val = Val * OneMinusRatio
    IF ( .NOT. IsFiniteDP( Val ) ) RETURN
    IF ( PreserveGain ) THEN
      Loss = Val
    ELSE
      Gain = Val
    END IF
    Error = 0
  END SUBROUTINE ApplyDetailedBalancePair_Scalar


  SUBROUTINE ComputeMatterEquilibrium_Range &
    ( iX_Start, iX_End, Cap, MaxCoefficientEvaluations, nNeedEval, nNeedMuonEval_Option )
    ! Split EOS chemical-potential interpolation and parallel per-(iX, iS)
    ! discrete Fermi-Dirac equilibrium computation across iX_Start..iX_End.
    ! Separates WeakLib EOS calls from LimitEquilibriumValues to keep register
    ! pressure compact and expose 6x species parallelism in 1D.
    INTEGER,  INTENT(in)  :: iX_Start, iX_End, MaxCoefficientEvaluations
    REAL(DP), INTENT(in)  :: Cap
    INTEGER,  INTENT(out) :: nNeedEval
    INTEGER,  INTENT(out), OPTIONAL :: nNeedMuonEval_Option

    INTEGER        :: nRangePoints, nLoopPoints, iAct, nPointElems, iPointElem, iPointSpec, nNeedEq, nNeedMuonEval
    INTEGER(INT64) :: PackedEqEval
    INTEGER  :: nE_G, nS, nNodes, nElems, nFaces
    INTEGER  :: iX, iS, iE, iNodeE, iES, iFirst, iES_Start, iES_End, iFamily, ErrLoc
    REAL(DP) :: D_Loc, T_Loc, Ye_Loc, Ym_Loc, V2_Loc, f0_Max
    REAL(DP) :: TargetMu_e, TargetMu_mu, MuNu, Chirality, Arg, Occupied, OneMinusF0
    REAL(DP) :: LowerBound, UpperOneMinusDnu
    LOGICAL  :: PrevHaveRates, NeedEq, NeedRates, GridValid, UseActiveCompact
    LOGICAL  :: ElecTargetActive, MuonTargetActive, NeedE, NeedM, NeedNP
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkPt, nTeamsPt
#endif

    nNeedEval     = 0
    nNeedEq       = 0
    nNeedMuonEval = 0
    PackedEqEval  = 0_INT64
    IF ( PRESENT( nNeedMuonEval_Option ) ) nNeedMuonEval_Option = 0
    nRangePoints  = MAX( 0, iX_End - iX_Start + 1 )
    IF ( .NOT. OpacitiesInitialized .OR. nRangePoints == 0 ) RETURN
    UseActiveCompact = ( nRangePoints > 1 ) .AND. ChunkUseActiveCompact &
                       .AND. ( ChunkActiveCount > 0 ) .AND. ( ChunkActiveCount < nRangePoints )
    nLoopPoints      = MERGE( ChunkActiveCount, nRangePoints, UseActiveCompact )

    nE_G   = nE_G_Op
    nS     = nSpecies_Op
    nNodes = nDOFE_Op
    nElems = nE_Op
    nFaces = nFaces_Op
    f0_Max = MIN( Cap, One - EPSILON( One ) )

    ! --- Kernel 1: Cache check, domain validation, and EOS chemical potentials ---
    nPointElems = nLoopPoints * nS * nElems
#if defined(THORNADO_OMP_OL)
    nChunkPt = ComputeOMPTeamChunkSize( nLoopPoints )
    nTeamsPt = ComputeOMPTeamCount( nLoopPoints, nChunkPt )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX, D_Loc, T_Loc, Ye_Loc, Ym_Loc, V2_Loc, PrevHaveRates, NeedEq, NeedRates, &
    !$OMP          ElecTargetActive, MuonTargetActive, NeedE, NeedM, NeedNP, ErrLoc, iS ) &
    !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, Cap, MaxCoefficientEvaluations, nS, UseActiveCompact ) &
    !$OMP REDUCTION( +: PackedEqEval )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, D_Loc, T_Loc, Ye_Loc, Ym_Loc, V2_Loc, PrevHaveRates, NeedEq, NeedRates, &
    !$ACC          ElecTargetActive, MuonTargetActive, NeedE, NeedM, NeedNP, ErrLoc, iS ) &
    !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, Cap, MaxCoefficientEvaluations, nS, UseActiveCompact ) &
    !$ACC REDUCTION( +: PackedEqEval )
#endif
    DO iAct = 1, nLoopPoints
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      NeedEval(iX)            = 0
      NeedEquilibriumFlag(iX) = 0
      StageError(iX)          = 0
      DO iS = 1, nS
        SpeciesEquilibriumError(iS,iX) = 0
      END DO
      IF ( PointStatus(iX) /= 1 ) CYCLE

      IF ( InitEval(iX) ) THEN
        dNF(:,:,iX) = Zero
      ELSE IF ( NeedPrimitiveRecovery(iX) == 0 ) THEN
        T(iX) = T_Guess(iX)
      END IF

      D_Loc  = D_old(iX)
      T_Loc  = T(iX)
      Ye_Loc = Ye(iX)
      Ym_Loc = Ym(iX)

      NeedEq    = .TRUE.
      NeedRates = .TRUE.
      IF ( HaveCoeffState(iX) ) THEN
        IF ( T_Loc == LastCoeffT(iX) .AND. Ye_Loc == LastCoeffYe(iX) .AND. Ym_Loc == LastCoeffYm(iX) ) THEN
          NeedEq    = .FALSE.
          NeedRates = .FALSE.
        END IF
      END IF

      IF ( NeedRates .AND. WorkCounts(iWork_CoefficientEvaluations,iX) >= MaxCoefficientEvaluations ) THEN
        StatusCode(iX)  = 7
        StageCode(iX)   = iStage_BalancedStage
        ReasonCode(iX)  = iReason_BudgetExhausted
        PointStatus(iX) = -1
        CYCLE
      END IF

      PrevHaveRates = HaveCoeffState(iX) .AND. Dnu_0_Ready(iX) .AND. RatesReady(iX)
      IF ( PrevHaveRates ) THEN
        IF ( T_Loc == LastCoeffT(iX) .AND. Ye_Loc == LastCoeffYe(iX) .AND. Ym_Loc == LastCoeffYm(iX) ) THEN
          NeedEq    = .FALSE.
          NeedRates = .FALSE.
        END IF
      END IF

      ValuesReady(iX)  = .FALSE.
      ReuseNonMuon(iX) = .FALSE.
      ReuseMuon(iX)    = .FALSE.
      IF ( NeedEq .OR. NeedRates ) THEN
        Dnu_0_Ready(iX) = .FALSE.
        HaveMu_e(iX)    = .FALSE.
        HaveMu_mu(iX)   = .FALSE.
        HaveMu_np(iX)   = .FALSE.
        Mu_e(iX)        = Zero
        Mu_mu(iX)       = Zero
        Mu_n(iX)        = Zero
        Mu_p(iX)        = Zero
        MuonPairCap(iX) = Zero
      END IF
      IF ( NeedRates ) THEN
        RatesReady(iX)   = .FALSE.
        ActualCoeffs(iX) = .FALSE.
      END IF

      WorkCounts(iWork_CoefficientCalls,iX) = WorkCounts(iWork_CoefficientCalls,iX) + 1

      V2_Loc = ComputeVectorNorm3_Scalar( V(1,iX), V(2,iX), V(3,iX) )
      IF ( .NOT. ( IsFiniteDP( D_Loc ) .AND. IsFiniteDP( T_Loc ) &
                   .AND. IsFiniteDP( Ye_Loc ) .AND. IsFiniteDP( Ym_Loc ) .AND. IsFiniteDP( Cap ) &
                   .AND. D_Loc >= Min_D .AND. D_Loc <= Max_D &
                   .AND. T_Loc >= Min_T .AND. T_Loc <= Max_T &
                   .AND. Ye_Loc + Ym_Loc >= Min_Y .AND. Ye_Loc + Ym_Loc <= Max_Y &
                   .AND. V2_Loc < One &
                   .AND. Cap > Zero .AND. Cap <= One ) ) THEN
        StatusCode(iX)  = 2
        StageCode(iX)   = iStage_EvalCoefficients
        ReasonCode(iX)  = iReason_OutOfDomain
        PointStatus(iX) = -1
        CYCLE
      END IF

      kT(iX)     = BoltzmannConstant * T_Loc
      T_MeV(iX)  = kT(iX) / MeV
      Log10T(iX) = LOG10( T_Loc / Kelvin )

      ElecTargetActive = ActiveMatter(1,iX) .AND. ( D_Loc / ( Gram / Centimeter**3 ) >= Eos_MinD )
      MuonTargetActive = ActiveMatter(2,iX) .AND. ( nS >= 4 )

      NeedE  = ( ( NeedEq .OR. NeedRates ) .AND. ElecTargetActive ) &
               .OR. ( NeedRates .AND. ( Enabled(iProc_NES,iX) .OR. Enabled(iProc_Pair,iX) &
                                        .OR. Enabled(iProc_NuPair,iX) .OR. Enabled(iProc_LFE,iX) &
                                        .OR. Enabled(iProc_LFC,iX) .OR. Enabled(iProc_IMD,iX) ) )
      NeedM  = ( ( NeedEq .OR. NeedRates ) .AND. MuonTargetActive ) &
               .OR. ( NeedRates .AND. ( EmAbECIso(2,iX) .OR. Enabled(iProc_NMS,iX) &
                                        .OR. Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) &
                                        .OR. Enabled(iProc_IMD,iX) ) )
      NeedNP = ( ( NeedEq .OR. NeedRates ) .AND. ( ElecTargetActive .OR. MuonTargetActive ) ) &
               .OR. ( NeedRates .AND. ( EmAbECIso(2,iX) .OR. Enabled(iProc_NNS,iX) &
                                        .OR. Enabled(iProc_NuPair,iX) ) )

      ErrLoc = 0
      IF ( NeedNP .AND. .NOT. HaveMu_np(iX) ) THEN
        CALL ComputeProtonChemicalPotential_TABLE ( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Mu_p(iX) )
        CALL ComputeNeutronChemicalPotential_TABLE( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Mu_n(iX) )
        HaveMu_np(iX) = .TRUE.
      END IF
      IF ( NeedE .AND. .NOT. HaveMu_e(iX) ) THEN
        CALL ComputeElectronChemicalPotential_TABLE( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Mu_e(iX), Error_Option=ErrLoc )
        IF ( ErrLoc == 0 ) HaveMu_e(iX) = .TRUE.
      END IF
      IF ( ErrLoc == 0 .AND. NeedM .AND. .NOT. HaveMu_mu(iX) ) THEN
        CALL ComputeMuonChemicalPotential_TABLE &
          ( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Mu_mu(iX), Error_Option=ErrLoc, &
            PairCapacity_Option=MuonPairCap(iX) )
        IF ( ErrLoc == 0 ) HaveMu_mu(iX) = .TRUE.
      END IF
      IF ( ErrLoc /= 0 ) THEN
        StatusCode(iX)  = ErrLoc
        StageCode(iX)   = iStage_EvalCoefficients
        ReasonCode(iX)  = MERGE( iReason_Dnu0Failed, iReason_CoefficientsFailed, NeedEq )
        PointStatus(iX) = -1
        CYCLE
      END IF

      IF ( NeedEq .OR. NeedRates ) THEN
        WorkCounts(iWork_TargetEvaluations,iX) = WorkCounts(iWork_TargetEvaluations,iX) + 1
        NeedEquilibriumFlag(iX)                = 1
        PackedEqEval                           = PackedEqEval + 1_INT64
      END IF

      HasGuessT(iX) = .FALSE.
      IF ( NeedRates ) THEN
        IF ( PrevHaveRates ) THEN
          ReuseNonMuon(iX) = ( T_Loc == LastCoeffT(iX) ) .AND. ( Ye_Loc == LastCoeffYe(iX) ) &
                             .AND. ( ( Ye_Loc + Ym_Loc ) == LastCoeffYp(iX) )
          IF ( ReuseNonMuon(iX) ) THEN
            ReuseMuon(iX) = ( HaveMu_mu(iX) .EQV. LastHaveMu_mu(iX) ) &
                            .AND. ( .NOT. HaveMu_mu(iX) .OR. Mu_mu(iX) == LastCoeffMu_mu(iX) )
          END IF
        END IF
        WorkCounts(iWork_CoefficientEvaluations,iX) = WorkCounts(iWork_CoefficientEvaluations,iX) + 1
        NeedEval(iX) = 1
        PackedEqEval = PackedEqEval + ISHFT( 1_INT64, 20 )
        IF ( .NOT. ReuseMuon(iX) .AND. ( EmAbECIso(2,iX) .OR. Enabled(iProc_NMS,iX) &
             .OR. Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
          PackedEqEval = PackedEqEval + ISHFT( 1_INT64, 40 )
        END IF
      ELSE
        ValuesReady(iX)    = .TRUE.
        LastCoeffT(iX)     = T_Loc
        LastCoeffYe(iX)    = Ye_Loc
        LastCoeffYm(iX)    = Ym_Loc
        LastCoeffYp(iX)    = Ye_Loc + Ym_Loc
        HaveCoeffState(iX) = .TRUE.
      END IF
    END DO

    nNeedEq       = INT( IAND( PackedEqEval, 1048575_INT64 ) )
    nNeedEval     = INT( IAND( ISHFT( PackedEqEval, -20 ), 1048575_INT64 ) )
    nNeedMuonEval = INT( ISHFT( PackedEqEval, -40 ) )
    IF ( PRESENT( nNeedMuonEval_Option ) ) nNeedMuonEval_Option = nNeedMuonEval

    ! --- Kernels 2a & 2b: Parallel per-(iX, iS, iE) 2-pass equilibrium limiter ---
    ! Exposes nRangePoints * nS * nElems independent work items with explicit
    ! contiguous element slices (zero assumed-shape descriptors, zero local
    ! stack arrays, bit-for-bit identical to LimitEquilibriumValues).
    IF ( nNeedEq > 0 ) THEN
      GridValid = IsFiniteDP( f0_Max ) .AND. ( f0_Max > Zero ) .AND. ( f0_Max <= One - EPSILON( One ) ) &
                  .AND. ( nNodes >= 1 ) .AND. ( nElems >= 1 ) .AND. ( nFaces >= nNodes )
      IF ( GridValid ) THEN
        GridValid = ALL( IsFiniteDP( QuadWeights_Op ) ) .AND. ALL( QuadWeights_Op > Zero ) &
                    .AND. ALL( IsFiniteDP( Reconstruct_Op ) ) &
                    .AND. ALL( IsFiniteDP( EnergyDG_Op ) ) .AND. ALL( EnergyDG_Op > Zero )
      END IF

      IF ( .NOT. GridValid ) THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
        !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
        !$OMP PRIVATE( iX, iS, iE, iES_Start ) FIRSTPRIVATE( iX_Start, nLoopPoints, nS, nElems, nNodes, nE_G, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iS, iE, iES_Start ) &
        !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nS, nElems, nNodes, nE_G, UseActiveCompact )
#endif
        DO iAct = 1, nLoopPoints
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( NeedEquilibriumFlag(iX) == 1 ) THEN
            DO iS = 1, nS
              SpeciesEquilibriumError(iS,iX) = 1
              DO iE = 1, nElems
                iES_Start = ( iS - 1 ) * nE_G + ( iE - 1 ) * nNodes + 1
                NodeError(iES_Start,iX) = 0
              END DO
            END DO
          END IF
        END DO
      ELSE
        ! Pass 1: Fermi-Dirac nodal evaluation + E**2-weighted element means and cap
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iPointSpec, iAct, iX, iS, iE, iFamily, ElecTargetActive, MuonTargetActive, &
        !$OMP          TargetMu_e, TargetMu_mu, MuNu, Chirality, iFirst, iES_Start, iNodeE, iES, &
        !$OMP          Arg, Occupied, OneMinusF0, ErrLoc ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointElems, nS, nE_G, nElems, nNodes, f0_Max, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iPointSpec, iAct, iX, iS, iE, iFamily, ElecTargetActive, MuonTargetActive, &
        !$ACC          TargetMu_e, TargetMu_mu, MuNu, Chirality, iFirst, iES_Start, iNodeE, iES, &
        !$ACC          Arg, Occupied, OneMinusF0, ErrLoc ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointElems, nS, nE_G, nElems, nNodes, f0_Max, UseActiveCompact )
#endif
        DO iPointElem = 1, nPointElems
          iPointSpec = ( iPointElem - 1 ) / nElems
          iE         = iPointElem - iPointSpec * nElems
          iAct       = iPointSpec / nS + 1
          iS         = iPointSpec - ( iAct - 1 ) * nS + 1
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( NeedEquilibriumFlag(iX) /= 1 ) CYCLE

          ElecTargetActive = ActiveMatter(1,iX) .AND. ( D_old(iX) / ( Gram / Centimeter**3 ) >= Eos_MinD )
          MuonTargetActive = ActiveMatter(2,iX) .AND. ( nS >= 4 )
          TargetMu_e       = MERGE( Mu_e(iX), Zero, ElecTargetActive )
          TargetMu_mu      = MERGE( Mu_mu(iX), Zero, MuonTargetActive )

          iFamily = ( iS + 1 ) / 2
          MuNu    = Zero
          IF ( iFamily == 1 .AND. ElecTargetActive ) THEN
            MuNu = TargetMu_e - ( Mu_n(iX) - Mu_p(iX) )
          ELSE IF ( iFamily == 2 .AND. MuonTargetActive ) THEN
            MuNu = TargetMu_mu - ( Mu_n(iX) - Mu_p(iX) )
          END IF
          Chirality = MERGE( One, -One, MOD( iS, 2 ) == 1 )
          MuNu      = Chirality * MuNu

          iFirst = ( iS - 1 ) * nE_G + 1
          DO iNodeE = 1, nNodes
            Arg = ( EnergyDG_Op(iNodeE,iE) - MuNu ) / kT(iX)
            IF ( Arg >= Zero ) THEN
              Occupied   = FermiDirac_Scalar( EnergyDG_Op(iNodeE,iE), MuNu, kT(iX) )
              OneMinusF0 = One - Occupied
            ELSE
              OneMinusF0 = FermiDirac_Scalar( -EnergyDG_Op(iNodeE,iE), -MuNu, kT(iX) )
              Occupied   = One - OneMinusF0
            END IF
            Dnu_0_2D(iNodeE,iE,iS,iX)         = Occupied
            OneMinusDnu_0_2D(iNodeE,iE,iS,iX) = OneMinusF0
            IF ( BoundMuon(iX) ) THEN
              iES = iFirst + ( iE - 1 ) * nNodes + iNodeE - 1
              IF ( Occupied > Zero ) THEN
                Log_F0(iES,iX) = LOG( Occupied )
              ELSE
                Log_F0(iES,iX) = -Arg
              END IF
              IF ( OneMinusF0 > Zero ) THEN
                Log_OneMinusF0(iES,iX) = LOG( OneMinusF0 )
              ELSE
                Log_OneMinusF0(iES,iX) = Arg
              END IF
            END IF
          END DO

          iES_Start = iFirst + ( iE - 1 ) * nNodes
          CALL ComputeEquilibriumElementMean &
            ( nNodes, EnergyDG_Op(:,iE), QuadWeights_Op, f0_Max, &
              Dnu_0_2D(:,iE,iS,iX), OneMinusDnu_0_2D(:,iE,iS,iX), &
              ElementMeans_2D(iE,iS,iX), OneMinusMean_2D(iE,iS,iX), ErrLoc )
          NodeError(iES_Start,iX) = ErrLoc
          IF ( ErrLoc /= 0 ) THEN
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC UPDATE
#endif
            SpeciesEquilibriumError(iS,iX) = SpeciesEquilibriumError(iS,iX) + 1
          END IF
        END DO

        ! Pass 2: Neighbor-bounded face limiting directly into Dnu_0_Node / OneMinusDnu_0
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
        !$OMP PRIVATE( iPointSpec, iAct, iX, iS, iE, iES_Start, iES_End, iNodeE, &
        !$OMP          LowerBound, UpperOneMinusDnu, ErrLoc ) &
        !$OMP FIRSTPRIVATE( iX_Start, nPointElems, nS, nE_G, nElems, nNodes, nFaces, f0_Max, UseActiveCompact )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC PRIVATE( iPointSpec, iAct, iX, iS, iE, iES_Start, iES_End, iNodeE, &
        !$ACC          LowerBound, UpperOneMinusDnu, ErrLoc ) &
        !$ACC FIRSTPRIVATE( iX_Start, nPointElems, nS, nE_G, nElems, nNodes, nFaces, f0_Max, UseActiveCompact )
#endif
        DO iPointElem = 1, nPointElems
          iPointSpec = ( iPointElem - 1 ) / nElems
          iE         = iPointElem - iPointSpec * nElems
          iAct       = iPointSpec / nS + 1
          iS         = iPointSpec - ( iAct - 1 ) * nS + 1
          IF ( UseActiveCompact ) THEN
            iX = ActivePoints(iAct)
          ELSE
            iX = iX_Start + iAct - 1
          END IF
          IF ( NeedEquilibriumFlag(iX) /= 1 ) CYCLE
          IF ( SpeciesEquilibriumError(iS,iX) /= 0 ) CYCLE

          LowerBound = Zero
          IF ( iE < nElems ) THEN
            LowerBound       = ElementMeans_2D(iE+1,iS,iX)
            UpperOneMinusDnu = OneMinusMean_2D(iE+1,iS,iX)
          ELSE IF ( nElems > 1 ) THEN
            IF ( ElementMeans_2D(nElems-1,iS,iX) > Zero .AND. ElementMeans_2D(nElems,iS,iX) > Zero ) THEN
              LowerBound = ElementMeans_2D(nElems,iS,iX) &
                         * SafeDivDP( ElementMeans_2D(nElems,iS,iX), ElementMeans_2D(nElems-1,iS,iX) )
              LowerBound = MIN( ElementMeans_2D(nElems,iS,iX), LowerBound )
            END IF
            UpperOneMinusDnu = MAX( OneMinusMean_2D(nElems,iS,iX), One - LowerBound )
          ELSE
            UpperOneMinusDnu = One
          END IF

          iES_Start = ( iS - 1 ) * nE_G + ( iE - 1 ) * nNodes + 1
          iES_End   = iES_Start + nNodes - 1
          CALL LimitEquilibriumElement &
            ( nNodes, nFaces, Reconstruct_Op, f0_Max, &
              ElementMeans_2D(iE,iS,iX), LowerBound, &
              OneMinusMean_2D(iE,iS,iX), UpperOneMinusDnu, &
              Dnu_0_2D(:,iE,iS,iX), OneMinusDnu_0_2D(:,iE,iS,iX), &
              Dnu_0_Node(iES_Start:iES_End,iX), OneMinusDnu_0(iES_Start:iES_End,iX), ErrLoc )
          IF ( ErrLoc /= 0 ) THEN
            NodeError(iES_Start,iX) = ErrLoc
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC UPDATE
#endif
            SpeciesEquilibriumError(iS,iX) = SpeciesEquilibriumError(iS,iX) + 1
            CYCLE
          END IF

          DO iNodeE = 0, nNodes - 1
            EquilibriumIsZero(iES_Start + iNodeE, iX) = .FALSE.
          END DO
        END DO
      END IF

      ! Mark Dnu_0_Ready on succeeded points and record any equilibrium failure.
      ! Reuse nNeedEval already returned by Kernel 1 PackedEqEval without a
      ! second host-syncing REDUCTION; ComputeCollisionOpacities_Range guards
      ! every point on NeedEval(iX) == 1.
      CALL FinalizeMatterEquilibrium_Range( iX_Start, iX_End, nS )
    END IF
  END SUBROUTINE ComputeMatterEquilibrium_Range


  SUBROUTINE FinalizeMatterEquilibrium_Range( iX_Start, iX_End, nS )
    ! Finalize limited discrete equilibrium across spatial points iX_Start..iX_End:
    ! inspect SpeciesEquilibriumError(1:nS,iX) for points with
    ! NeedEquilibriumFlag(iX) == 1, mark Dnu_0_Ready(iX) = .TRUE. when all species
    ! succeeded or record StatusCode/StageCode/ReasonCode/PointStatus failure and
    ! clear NeedEval(iX).
    !
    ! Arguments:
    !   iX_Start, iX_End (in): inclusive workspace spatial-point range.
    !   nS               (in): number of neutrino species (2, 4, or 6).
    !
    ! Workspace mutation: reads NeedEquilibriumFlag, SpeciesEquilibriumError;
    ! updates Dnu_0_Ready, StatusCode, StageCode, ReasonCode, PointStatus, NeedEval.
    ! Callers: ComputeMatterEquilibrium_Range (kept in a separate host procedure
    ! so the two per-point TARGET loops do not share one host CFG).
    INTEGER, INTENT(in)  :: iX_Start, iX_End, nS

    INTEGER :: iX, iAct, iS, iE, iES_Start, ErrLoc, nRangePoints, nLoopPoints, nElems, nNodes, nE_G
    LOGICAL :: UseActiveCompact
#if defined(THORNADO_OMP_OL)
    INTEGER :: nChunkPt, nTeamsPt
#endif

    nRangePoints     = MAX( 0, iX_End - iX_Start + 1 )
    IF ( nRangePoints == 0 ) RETURN
    UseActiveCompact = ( nRangePoints > 1 ) .AND. ChunkUseActiveCompact &
                       .AND. ( ChunkActiveCount > 0 ) .AND. ( ChunkActiveCount < nRangePoints )
    nLoopPoints      = MERGE( ChunkActiveCount, nRangePoints, UseActiveCompact )
    nElems           = nE_Op
    nNodes           = nDOFE_Op
    nE_G             = nE_G_Op
#if defined(THORNADO_OMP_OL)
    nChunkPt = ComputeOMPTeamChunkSize( nLoopPoints )
    nTeamsPt = ComputeOMPTeamCount( nLoopPoints, nChunkPt )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX, iS, iE, iES_Start, ErrLoc ) &
    !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nS, nElems, nNodes, nE_G, UseActiveCompact )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE( iX, iS, iE, iES_Start, ErrLoc ) &
    !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nS, nElems, nNodes, nE_G, UseActiveCompact )
#endif
    DO iAct = 1, nLoopPoints
      IF ( UseActiveCompact ) THEN
        iX = ActivePoints(iAct)
      ELSE
        iX = iX_Start + iAct - 1
      END IF
      IF ( NeedEquilibriumFlag(iX) == 1 ) THEN
        ErrLoc = 0
        DO iS = 1, nS
          IF ( SpeciesEquilibriumError(iS,iX) /= 0 ) THEN
            DO iE = 1, nElems
              iES_Start = ( iS - 1 ) * nE_G + ( iE - 1 ) * nNodes + 1
              IF ( NodeError(iES_Start,iX) /= 0 ) THEN
                IF ( ErrLoc == 0 ) ErrLoc = NodeError(iES_Start,iX)
                NodeError(iES_Start,iX) = 0
              END IF
            END DO
            IF ( ErrLoc == 0 ) ErrLoc = 1
          END IF
        END DO
        IF ( ErrLoc /= 0 ) THEN
          StatusCode(iX)  = ErrLoc
          StageCode(iX)   = iStage_EvalCoefficients
          ReasonCode(iX)  = iReason_Dnu0Failed
          PointStatus(iX) = -1
          NeedEval(iX)    = 0
        ELSE
          Dnu_0_Ready(iX) = .TRUE.
        END IF
      END IF
    END DO
  END SUBROUTINE FinalizeMatterEquilibrium_Range


  SUBROUTINE ComputeCollisionOpacities_Range &
    ( iX_Start, iX_End, dt, CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D, &
      nNeedEval_Option, nNeedMuonEval_Option )
    ! Unified GPU/CPU evaluation and assembly of all enabled collision opacities
    ! and rates for points iX_Start..iX_End with NeedEval(iX) == 1.
    ! When nRangePoints > 1 and nNeedEval_Option / nNeedMuonEval_Option is
    ! strictly smaller than nRangePoints, compacts active spatial indices on
    ! device into NeedEvalPoints / NeedMuonEvalPoints so opacity kernels only
    ! launch work over active points (nRangePoints == 1 stays uncompacted for
    ! thread-safe CPU OpenMP calls).
    INTEGER,  INTENT(in) :: iX_Start, iX_End
    REAL(DP), INTENT(in) :: dt
    LOGICAL,  INTENT(in) :: CollectProcessSources, RunLeptonTables, RunLeptonDirect, RunMuonEmAb2D
    INTEGER,  INTENT(in), OPTIONAL :: nNeedEval_Option, nNeedMuonEval_Option

    INTEGER  :: nRangePoints, nLoopPoints, iAct, iSlot, nInitSlots, nE_G, nS, nES, nFamilies, nUpperPairs
    INTEGER  :: iX, iS, iE1, iE2, iE3, iN_E, iES, iES_1, iES_2, iPair
    INTEGER  :: iEvalIdx, iMuonIdx
    INTEGER  :: nNeedEval_Loc, nEvalLoop, nMuonLoop, nDirectScatLoop
    INTEGER  :: iChiral, iFamily, iS1, iS2, iFlavor, iChannel
    INTEGER  :: iDiagnosticPoint, iMuonPoint, StageErr, ErrReduce, iRow, iCol
    INTEGER  :: nPointFlavors, iPointFlavor, nPointFlavorRows, iPointFlavorRow
    INTEGER  :: nOverflow, nMuonQuad, iQ1, iQ2, iReaction, NodeErr
    INTEGER  :: iFine, EC_iD, EC_iT, EC_iYe, nECFineLoc, nNeedMuonEval_Loc
    REAL(DP) :: EC_dD, EC_dT, EC_dYe, Xh_Loc, Ah_Loc, CaptureRate_Loc
    REAL(DP) :: Rho_CGS_Loc, InvAh_Loc, SpecVal_Loc, Dnu0_EC_Loc, Emissivity_Loc
    INTEGER(INT64) :: ValueFailure
    LOGICAL  :: NeedLogRatio, DoNNS, DoLegacyNES, DoGenNES, DoNMS
    LOGICAL  :: EnableNES, EnableNMS, EnableLFE, EnableLFC, EnableIMD, LFC_IsTransposed
    LOGICAL  :: GridOK, ChargedChannel, RowOverflow, RunMixedLeptonTable
    LOGICAL  :: RunMuonEmAb2D_Loc, RunFlavor_Loc, RunDirectScat_Loc, RunDirectFlav_Loc
    LOGICAL  :: UseEvalCompact, UseMuonCompact, UseDirectScatMuon, UseDirectScatCompact, UseActiveCompact
    TYPE(CC2D_CallData) :: CallData
    TYPE(CC2D_RowData)  :: RowData
    REAL(DP) :: p2min_Loc, p2max_Loc, p4max_Loc, RowSum_Loc, NodeVal_Loc
    INTEGER  :: EmAb_iD, EmAb_iT, EmAb_iYe, EmAb_iYp
    REAL(DP) :: EmAb_dD, EmAb_dT, EmAb_dYe, EmAb_dYp
    REAL(DP) :: ChiNu_Loc, ChiNuBar_Loc, PhiIsoNu_Loc, PhiIsoNuBar_Loc
    REAL(DP) :: D_Loc, T_Loc, Ye_Loc, Ym_Loc, kT_Loc, T_MeV_Loc, Log10T_Loc
    REAL(DP) :: MuE_Loc, MuM_Loc, MuN_Loc, MuP_Loc, Mu_Table, MuMeV, Response
    REAL(DP) :: MassN, MassP, SelfEnergyN, SelfEnergyP, InvkT, Absorption
    REAL(DP) :: FourPiE2, Coord1, Coord2, Xp, Xn, Xnp, NodeMinFloor
    REAL(DP) :: Kn, Kp, Resp, WM_Nu_N, WM_NuBar_N, WM_Nu_P, WM_NuBar_P
    REAL(DP) :: K_NNS_Nu, K_NNS_NuBar, K_NES_1, K_NES_2, K_Val, K1_Pair, K2_Pair
    REAL(DP) :: K_Pair_A, K_Pair_B, KBrem, KernelScale, wLo, wE2, Coup_1, Coup_2
    REAL(DP) :: InputLoss, InputGain, DetailedBalanceRatio, RatioProd, EventRatio
    REAL(DP) :: GainVal, LossVal, DiagVal, TotG, TotL
    REAL(DP) :: KernelUnitScale, Phi1, Phi2, Phi3, Phi4, PhiVal, OpW_J
    REAL(DP) :: NES1, NES2, NES3, NES4, NES5, NES6
    REAL(DP) :: NMS1, NMS2, NMS3, NMS4, NMS5, NMS6
    REAL(DP) :: IMD1, IMD2, IMD_T1, IMD_T2, LFE1, LFE2, LFC1, LFC2, ReverseKernel
    REAL(DP) :: TargetMuE, TargetMuM, ChemicalDiff, LogMaxDP, LogPhysicalRatio
    REAL(DP) :: Dnu_0_Ratio_1, Dnu_0_Ratio_2, Dnu_0_RatioProd, LogDiscreteRatio
    REAL(DP) :: DeltaLog, LossCandidate, GainCandidate, LogLoss, LogGain, SelectedLogLoss, SelectedLogGain
    REAL(DP) :: BndScale, BndTerm, FlavorBoundLoc
    REAL(DP) :: MuNu, InputValue, Argument, Chirality, ScaledChi
    REAL(DP) :: LogChi, LogAbsorptionBound, LogEmissionBound, SelectedLogChi
    INTEGER  :: iHi, iLo, iE_Lo, iE_Hi, iTab1, iTab2
    LOGICAL  :: SwapPair, FlavEnabled
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunkPt, nTeamsPt, nChunkMuon, nTeamsMuon
#endif

    nRangePoints = MAX( 0, iX_End - iX_Start + 1 )
    IF ( .NOT. OpacitiesInitialized .OR. nRangePoints == 0 ) RETURN

    nE_G              = nE_G_Op
    nS                = nSpecies_Op
    nES               = nE_G * nS
    nFamilies         = nS / 2
    nUpperPairs       = nUpperPairs_Op
    nMuonQuad         = nE_Muon_2D
    nNeedEval_Loc     = nRangePoints
    IF ( PRESENT( nNeedEval_Option ) ) nNeedEval_Loc = MIN( nRangePoints, MAX( 0, nNeedEval_Option ) )
    IF ( nNeedEval_Loc == 0 ) RETURN
    nNeedMuonEval_Loc = nRangePoints
    IF ( PRESENT( nNeedMuonEval_Option ) ) nNeedMuonEval_Loc = MIN( nRangePoints, MAX( 0, nNeedMuonEval_Option ) )

    UseEvalCompact       = ( nRangePoints > 1 ) .AND. ( nNeedEval_Loc < nRangePoints )
    UseMuonCompact       = ( nRangePoints > 1 ) .AND. ( nNeedMuonEval_Loc > 0 ) .AND. ( nNeedMuonEval_Loc < nRangePoints )
    nEvalLoop            = MERGE( nNeedEval_Loc, nRangePoints, UseEvalCompact )
    nMuonLoop            = MERGE( nNeedMuonEval_Loc, nRangePoints, UseMuonCompact )
    UseDirectScatMuon    = .NOT. ( UseGeneralNES_Op .AND. .NOT. UseLeptonTable_NES )
    nDirectScatLoop      = MERGE( nMuonLoop, nEvalLoop, UseDirectScatMuon )
    UseDirectScatCompact = MERGE( UseMuonCompact, UseEvalCompact, UseDirectScatMuon )

    KernelUnitScale     = One / ( Centimeter * MeV**3 )
    RunMuonEmAb2D_Loc   = RunMuonEmAb2D .AND. ChunkHasMuonEmAb .AND. ( nMuonQuad >= 1 ) .AND. ( nNeedMuonEval_Loc > 0 )
    RunFlavor_Loc       = ( nS >= 4 ) .AND. ChunkHasFlavor
    RunDirectScat_Loc   = RunLeptonDirect .AND. ( ( UseGeneralNES_Op .AND. .NOT. UseLeptonTable_NES ) &
                                                  .OR. ( nNeedMuonEval_Loc > 0 ) )
    RunDirectFlav_Loc   = RunLeptonDirect .AND. RunFlavor_Loc .AND. ( nNeedMuonEval_Loc > 0 )
    RunMixedLeptonTable = RunLeptonTables .AND. RunFlavor_Loc .AND. ( nNeedMuonEval_Loc > 0 ) &
                          .AND. ( UseLeptonTable_LFE .OR. UseLeptonTable_LFC .OR. UseLeptonTable_IMD )

    ! Build compact active-point opacity index lists in parallel via device
    ! ATOMIC CAPTURE (zero host sync, replaces the serial NUM_TEAMS(1) scan;
    ! skipped when nRangePoints == 1 for CPU OpenMP thread safety).
    IF ( UseEvalCompact .OR. UseMuonCompact ) THEN
      UseActiveCompact = ( nRangePoints > 1 ) .AND. ChunkUseActiveCompact &
                         .AND. ( ChunkActiveCount > 0 ) .AND. ( ChunkActiveCount < nRangePoints )
      nLoopPoints      = MERGE( ChunkActiveCount, nRangePoints, UseActiveCompact )
      nInitSlots       = MAX( 1, MERGE( nNeedEval_Loc, 0, UseEvalCompact ), &
                              MERGE( nNeedMuonEval_Loc, 0, UseMuonCompact ) )
#if defined(THORNADO_OMP_OL)
      nChunkPt = ComputeOMPTeamChunkSize( nInitSlots )
      nTeamsPt = ComputeOMPTeamCount( nInitSlots, nChunkPt )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP FIRSTPRIVATE( nInitSlots, nNeedEval_Loc, nNeedMuonEval_Loc, UseEvalCompact, UseMuonCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC FIRSTPRIVATE( nInitSlots, nNeedEval_Loc, nNeedMuonEval_Loc, UseEvalCompact, UseMuonCompact )
#endif
      DO iSlot = 1, nInitSlots
        IF ( iSlot == 1 ) THEN
          DeviceCounter(3) = 0
          DeviceCounter(4) = 0
        END IF
        IF ( UseEvalCompact .AND. iSlot <= nNeedEval_Loc )     NeedEvalPoints(iSlot)     = 0
        IF ( UseMuonCompact .AND. iSlot <= nNeedMuonEval_Loc ) NeedMuonEvalPoints(iSlot) = 0
      END DO

#if defined(THORNADO_OMP_OL)
      nChunkPt = ComputeOMPTeamChunkSize( nLoopPoints )
      nTeamsPt = ComputeOMPTeamCount( nLoopPoints, nChunkPt )
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, iSlot ) &
      !$OMP FIRSTPRIVATE( iX_Start, nLoopPoints, nNeedEval_Loc, nNeedMuonEval_Loc, &
      !$OMP               UseEvalCompact, UseMuonCompact, UseActiveCompact )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, iSlot ) &
      !$ACC FIRSTPRIVATE( iX_Start, nLoopPoints, nNeedEval_Loc, nNeedMuonEval_Loc, &
      !$ACC               UseEvalCompact, UseMuonCompact, UseActiveCompact )
#endif
      DO iAct = 1, nLoopPoints
        IF ( UseActiveCompact ) THEN
          iX = ActivePoints(iAct)
        ELSE
          iX = iX_Start + iAct - 1
        END IF
        IF ( NeedEval(iX) /= 1 ) CYCLE
        IF ( UseEvalCompact ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP ATOMIC CAPTURE
          DeviceCounter(3) = DeviceCounter(3) + 1
          iSlot            = DeviceCounter(3)
          !$OMP END ATOMIC
#elif defined(THORNADO_OACC)
          !$ACC ATOMIC CAPTURE
          DeviceCounter(3) = DeviceCounter(3) + 1
          iSlot            = DeviceCounter(3)
          !$ACC END ATOMIC
#else
          DeviceCounter(3) = DeviceCounter(3) + 1
          iSlot            = DeviceCounter(3)
#endif
          IF ( iSlot <= nNeedEval_Loc ) NeedEvalPoints(iSlot) = iX
        END IF
        IF ( UseMuonCompact ) THEN
          IF ( .NOT. ReuseMuon(iX) .AND. ( EmAbECIso(2,iX) .OR. Enabled(iProc_NMS,iX) &
               .OR. Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) .OR. Enabled(iProc_IMD,iX) ) ) THEN
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC CAPTURE
            DeviceCounter(4) = DeviceCounter(4) + 1
            iSlot            = DeviceCounter(4)
            !$OMP END ATOMIC
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC CAPTURE
            DeviceCounter(4) = DeviceCounter(4) + 1
            iSlot            = DeviceCounter(4)
            !$ACC END ATOMIC
#else
            DeviceCounter(4) = DeviceCounter(4) + 1
            iSlot            = DeviceCounter(4)
#endif
            IF ( iSlot <= nNeedMuonEval_Loc ) NeedMuonEvalPoints(iSlot) = iX
          END IF
        END IF
      END DO
    END IF

    ! =========================================================================
    ! Kernel 1a: Per-point scalar table-cell location & muon 2D prep
    ! =========================================================================
#if defined(THORNADO_OMP_OL)
    nChunkPt   = ComputeOMPTeamChunkSize( nEvalLoop )
    nTeamsPt   = ComputeOMPTeamCount( nEvalLoop, nChunkPt )
    nChunkMuon = ComputeOMPTeamChunkSize( nMuonLoop )
    nTeamsMuon = ComputeOMPTeamCount( nMuonLoop, nChunkMuon )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX, StageErr, D_Loc, T_Loc, Ye_Loc, Ym_Loc, kT_Loc, T_MeV_Loc, &
    !$OMP          Log10T_Loc, MuE_Loc, MuM_Loc, MuN_Loc, MuP_Loc, Mu_Table, MuMeV, Response, &
    !$OMP          Coord1, Coord2, Xp, Xn, Xnp, MassN, MassP, SelfEnergyN, SelfEnergyP, &
    !$OMP          EnableNES, EnableNMS, ValueFailure, &
    !$OMP          EmAb_iD, EmAb_iT, EmAb_iYe, EmAb_iYp, EmAb_dD, EmAb_dT, EmAb_dYe, EmAb_dYp ) &
    !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nS, RunLeptonTables, RunMuonEmAb2D )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, StageErr, D_Loc, T_Loc, Ye_Loc, Ym_Loc, kT_Loc, T_MeV_Loc, &
    !$ACC          Log10T_Loc, MuE_Loc, MuM_Loc, MuN_Loc, MuP_Loc, Mu_Table, MuMeV, Response, &
    !$ACC          Coord1, Coord2, Xp, Xn, Xnp, MassN, MassP, SelfEnergyN, SelfEnergyP, &
    !$ACC          EnableNES, EnableNMS, ValueFailure, &
    !$ACC          EmAb_iD, EmAb_iT, EmAb_iYe, EmAb_iYp, EmAb_dD, EmAb_dT, EmAb_dYe, EmAb_dYp ) &
    !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nS, RunLeptonTables, RunMuonEmAb2D )
#endif
    DO iEvalIdx = 1, nEvalLoop
      IF ( UseEvalCompact ) THEN
        iX = NeedEvalPoints(iEvalIdx)
        IF ( iX <= 0 ) CYCLE
      ELSE
        iX = iX_Start + iEvalIdx - 1
      END IF
      IF ( NeedEval(iX) /= 1 ) CYCLE
      PairErrorCount(iX) = 0
      NodeErrorCount(iX) = 0
      StageErr           = 0
      D_Loc              = D_old(iX)
      T_Loc              = T(iX)
      Ye_Loc             = Ye(iX)
      Ym_Loc             = Ym(iX)
      kT_Loc             = kT(iX)
      T_MeV_Loc          = T_MeV(iX)
      Log10T_Loc         = Log10T(iX)
      MuE_Loc            = Mu_e(iX)
      MuM_Loc            = Mu_mu(iX)
      MuN_Loc            = Mu_n(iX)
      MuP_Loc            = Mu_p(iX)

      ! 1a. Electron EmAb and Iso thermodynamic cell location (energy loop runs in Kernel 1b)
      IF ( ( EmAbECIso(1,iX) .OR. EmAbECIso(4,iX) ) .AND. .NOT. ReuseNonMuon(iX) ) THEN
        CALL LocateEmAbIsoTableCell &
          ( D_Loc, T_Loc, Ye_Loc, Ym_Loc, EmAbECIso(1,iX), EmAbECIso(4,iX), &
            MinEmAbCell_Op, MaxEmAbCell_Op, MinIsoCell_Op, MaxIsoCell_Op, &
            EmAb_iD, EmAb_iT, EmAb_iYe, EmAb_iYp, &
            EmAb_dD, EmAb_dT, EmAb_dYe, EmAb_dYp, StageErr )
        EmAbIsoTableIdx(iTableDim_D,iX)  = EmAb_iD
        EmAbIsoTableIdx(iTableDim_T,iX)  = EmAb_iT
        EmAbIsoTableIdx(iTableDim_Ye,iX) = EmAb_iYe
        EmAbIsoTableIdx(iTableDim_Yp,iX) = EmAb_iYp
        EmAbIsoTableFrac(iTableDim_D,iX)  = EmAb_dD
        EmAbIsoTableFrac(iTableDim_T,iX)  = EmAb_dT
        EmAbIsoTableFrac(iTableDim_Ye,iX) = EmAb_dYe
        EmAbIsoTableFrac(iTableDim_Yp,iX) = EmAb_dYp
      END IF

      IF ( StageErr == 0 .AND. EmAbECIso(3,iX) .AND. EC_nE <= 0 ) THEN
        StageErr = 1
      END IF

      ! 1d. Conventional aligned-table cells (NNS, legacy NES, Pair, NuPair, Brem)
      IF ( StageErr == 0 .AND. Enabled(iProc_NNS,iX) ) THEN
        IF ( NNSWeakMagnetism_Op ) THEN
          IF ( .NOT. ALLOCATED(NNS_Xi_Nu_N) .OR. .NOT. ALLOCATED(NNS_Xi_Nu_P) &
               .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_N) .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_P) ) THEN
            StageErr = 1
          ELSE IF ( MIN( SIZE(NNS_Xi_Nu_N), SIZE(NNS_Xi_Nu_P), &
                         SIZE(NNS_Xi_NuBar_N), SIZE(NNS_Xi_NuBar_P) ) < nE_G ) THEN
            StageErr = 1
          END IF
        END IF
        IF ( StageErr == 0 .AND. .NOT. HaveMu_np(iX) ) StageErr = 1
        IF ( StageErr == 0 ) THEN
          Response = One
          IF ( NNSManyBody_Op ) THEN
            CALL ComputeNCManyBodyCorrection &
              ( D_Loc / ( Gram / Centimeter**3 ) * ( AvogadroConstantMKS * CubicFemtometerPerCubicCentimeter ), &
                T_Loc / MeV, Ye_Loc + Ym_Loc, Response )
          END IF
          NNS_Response(iX) = Response
          Coord1           = Log10T_Loc
          Coord2           = MuN_Loc / MeV
          CALL LocateAlignedOpacityCell( 1, iNeutron_NNS, Coord1, Coord2, &
            AlignedPrimary(:,iAligned_NNS_n,iX), AlignedFraction(:,iAligned_NNS_n,iX), StageErr )
          IF ( StageErr == 0 ) THEN
            Coord2 = MuP_Loc / MeV
            CALL LocateAlignedOpacityCell( 1, iProton_NNS, Coord1, Coord2, &
              AlignedPrimary(:,iAligned_NNS_p,iX), AlignedFraction(:,iAligned_NNS_p,iX), StageErr )
          END IF
        END IF
      END IF

      IF ( StageErr == 0 .AND. Enabled(iProc_NES,iX) .AND. .NOT. UseGeneralNES_Op ) THEN
        IF ( .NOT. HaveMu_e(iX) ) THEN
          StageErr = 1
        ELSE IF ( MuE_Loc <= Zero ) THEN
          StageErr = 2
        ELSE
          Coord1 = Log10T_Loc
          Coord2 = LOG10( MuE_Loc / kT_Loc )
          CALL LocateAlignedOpacityCell( 2, 1, Coord1, Coord2, &
            AlignedPrimary(:,iAligned_NES,iX), AlignedFraction(:,iAligned_NES,iX), StageErr )
        END IF
      END IF

      IF ( StageErr == 0 .AND. Enabled(iProc_Pair,iX) ) THEN
        IF ( .NOT. HaveMu_e(iX) ) THEN
          StageErr = 1
        ELSE IF ( MuE_Loc <= Zero ) THEN
          StageErr = 2
        ELSE
          Coord1 = Log10T_Loc
          Coord2 = LOG10( MuE_Loc / kT_Loc )
          CALL LocateAlignedOpacityCell( 3, 1, Coord1, Coord2, &
            AlignedPrimary(:,iAligned_Pair,iX), AlignedFraction(:,iAligned_Pair,iX), StageErr )
        END IF
      END IF

      IF ( StageErr == 0 .AND. Enabled(iProc_NuPair,iX) ) THEN
        IF ( .NOT. HaveMu_e(iX) .OR. .NOT. HaveMu_np(iX) ) THEN
          StageErr = 1
        ELSE
          Mu_Table        = MuE_Loc + MuP_Loc - MuN_Loc
          NuPair_SwapSpeciesOrder(iX) = ( Mu_Table < Zero )
          IF ( NuPair_SwapSpeciesOrder(iX) ) Mu_Table = -Mu_Table
          IF ( Mu_Table <= Zero ) THEN
            StageErr = 2
          ELSE
            Coord1 = Log10T_Loc
            Coord2 = LOG10( Mu_Table / kT_Loc )
            CALL LocateAlignedOpacityCell( 4, 1, Coord1, Coord2, &
              AlignedPrimary(:,iAligned_NuPair,iX), AlignedFraction(:,iAligned_NuPair,iX), StageErr )
          END IF
        END IF
      END IF

      IF ( StageErr == 0 .AND. Enabled(iProc_Brem,iX) ) THEN
        CALL ComputeProtonMassFraction_TABLE ( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Xp )
        CALL ComputeNeutronMassFraction_TABLE( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Xn )
        IF ( Xp < Zero .OR. Xn < Zero ) THEN
          StageErr = 1
        ELSE
          Xnp                       = SQRT( Xp ) * SQRT( Xn )
          Coord2                    = Log10T_Loc
          Brem_ChannelActive(1,iX)  = ( Xp  /= Zero )
          Brem_ChannelActive(2,iX)  = ( Xn  /= Zero )
          Brem_ChannelActive(3,iX)  = ( Xnp /= Zero )
          IF ( StageErr == 0 .AND. Brem_ChannelActive(1,iX) ) THEN
            Coord1 = LOG10( D_Loc * Xp / ( Gram / Centimeter**3 ) )
            CALL LocateAlignedOpacityCell( 5, 1, Coord1, Coord2, &
              AlignedPrimary(:,iAligned_Brem_pp,iX), AlignedFraction(:,iAligned_Brem_pp,iX), StageErr )
          END IF
          IF ( StageErr == 0 .AND. Brem_ChannelActive(2,iX) ) THEN
            Coord1 = LOG10( D_Loc * Xn / ( Gram / Centimeter**3 ) )
            CALL LocateAlignedOpacityCell( 5, 1, Coord1, Coord2, &
              AlignedPrimary(:,iAligned_Brem_nn,iX), AlignedFraction(:,iAligned_Brem_nn,iX), StageErr )
          END IF
          IF ( StageErr == 0 .AND. Brem_ChannelActive(3,iX) ) THEN
            Coord1 = LOG10( D_Loc * Xnp / ( Gram / Centimeter**3 ) )
            CALL LocateAlignedOpacityCell( 5, 1, Coord1, Coord2, &
              AlignedPrimary(:,iAligned_Brem_np,iX), AlignedFraction(:,iAligned_Brem_np,iX), StageErr )
          END IF
        END IF
      END IF

      ! 1e. Table-backed charged-lepton scattering (NES/NMS) cell setup
      IF ( StageErr == 0 .AND. RunLeptonTables ) THEN
        ChargedTableActive(1,iX) = .FALSE.
        ChargedTableActive(2,iX) = .FALSE.
        EnableNES = Enabled(iProc_NES,iX) .AND. UseGeneralNES_Op .AND. ( .NOT. ReuseNonMuon(iX) ) .AND. UseLeptonTable_NES
        EnableNMS = Enabled(iProc_NMS,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. UseLeptonTable_NMS
        IF ( EnableNES ) THEN
          MuMeV = MuE_Loc / MeV
          CALL LocateChargedLeptonScatteringCell_Point &
            ( 1, T_MeV_Loc, MuMeV, &
              ChargedTableIdxT(1,iX), ChargedTableIdxEta(1,iX), ChargedTableSwapped(1,iX), &
              ChargedTableWeight(1,1,iX), ChargedTableWeight(2,1,iX), ChargedTableWeight(3,1,iX), &
              ChargedTableWeight(4,1,iX), ChargedTableWeight(5,1,iX), ChargedTableWeight(6,1,iX), ValueFailure )
          IF ( ValueFailure /= 0_INT64 ) THEN
            StageErr = 2
          ELSE
            ChargedTableActive(1,iX) = .TRUE.
          END IF
        END IF
        IF ( StageErr == 0 .AND. EnableNMS ) THEN
          MuMeV = MuM_Loc / MeV
          CALL LocateChargedLeptonScatteringCell_Point &
            ( 2, T_MeV_Loc, MuMeV, &
              ChargedTableIdxT(2,iX), ChargedTableIdxEta(2,iX), ChargedTableSwapped(2,iX), &
              ChargedTableWeight(1,2,iX), ChargedTableWeight(2,2,iX), ChargedTableWeight(3,2,iX), &
              ChargedTableWeight(4,2,iX), ChargedTableWeight(5,2,iX), ChargedTableWeight(6,2,iX), ValueFailure )
          IF ( ValueFailure /= 0_INT64 ) THEN
            StageErr = 2
          ELSE
            ChargedTableActive(2,iX) = .TRUE.
          END IF
        END IF
      END IF

      ! 1f. Method-2 2D muon EmAb nucleon effective-mass and amplitude prep
      IF ( StageErr == 0 .AND. RunMuonEmAb2D .AND. EmAbECIso(2,iX) .AND. .NOT. ReuseNonMuon(iX) ) THEN
        IF ( EmAb_Muon_Method /= 2 ) THEN
          StageErr = 1
        ELSE IF ( .NOT. ALLOCATED(MuonCC_QuadratureNodes) .OR. .NOT. ALLOCATED(MuonCC_QuadratureWeights) ) THEN
          StageErr = 1
        ELSE IF ( SIZE(MuonCC_QuadratureNodes) /= nE_Muon_2D .OR. SIZE(MuonCC_QuadratureWeights) /= nE_Muon_2D ) THEN
          StageErr = 1
        ELSE IF ( ANY(MuonCCCorrections < 0) .OR. ANY(MuonCCCorrections > 1) ) THEN
          StageErr = 1
        ELSE
          CALL ComputeNeutronEffectiveMass_TABLE( D_Loc, T_Loc, Ye_Loc, Ym_Loc, MassN )
          CALL ComputeProtonEffectiveMass_TABLE ( D_Loc, T_Loc, Ye_Loc, Ym_Loc, MassP )
          CALL ComputeNeutronSelfEnergy_TABLE   ( D_Loc, T_Loc, Ye_Loc, Ym_Loc, SelfEnergyN )
          CALL ComputeProtonSelfEnergy_TABLE    ( D_Loc, T_Loc, Ye_Loc, Ym_Loc, SelfEnergyP )
          MassN       = MassN / MeV
          MassP       = MassP / MeV
          SelfEnergyN = SelfEnergyN / MeV
          SelfEnergyP = SelfEnergyP / MeV
          IF ( T_MeV_Loc <= Zero .OR. MIN( MassN, MassP ) <= Zero ) THEN
            StageErr = 1
          ELSE
            Muon_EffMassN(iX) = MassN
            Muon_EffMassP(iX) = MassP
            Muon_PotentialN(iX)    = SelfEnergyN
            Muon_PotentialP(iX)    = SelfEnergyP
            CALL Calc_AmpCoeffs( MassN, MassP, SelfEnergyN, SelfEnergyP,  One, MuonCCCorrections, Muon_AmpCoeffs_Channel1(iX)  )
            CALL Calc_AmpCoeffs( MassP, MassN, SelfEnergyP, SelfEnergyN, -One, MuonCCCorrections, Muon_AmpCoeffs_Channel23(iX) )
          END IF
        END IF
      END IF

      StageError(iX) = StageErr
    END DO

    ! =========================================================================
    ! Kernel 1b: Parallel per-(iX, iN_E) EmAb/Iso table interpolation & Chi/Sigma init
    ! =========================================================================
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( iX, iDiagnosticPoint, iS, iChiral, iES, FourPiE2, &
    !$OMP          ChiNu_Loc, ChiNuBar_Loc, PhiIsoNu_Loc, PhiIsoNuBar_Loc ) &
    !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nS, CollectProcessSources )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC PRIVATE( iX, iDiagnosticPoint, iS, iChiral, iES, FourPiE2, &
    !$ACC          ChiNu_Loc, ChiNuBar_Loc, PhiIsoNu_Loc, PhiIsoNuBar_Loc ) &
    !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nS, CollectProcessSources )
#endif
    DO iEvalIdx = 1, nEvalLoop
      DO iN_E = 1, nE_G
        IF ( UseEvalCompact ) THEN
          iX = NeedEvalPoints(iEvalIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iEvalIdx - 1
        END IF
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )

        DO iS = 1, nS
          iES = ( iS - 1 ) * nE_G + iN_E
          Chi(iES,iX)   = Zero
          Sigma(iES,iX) = Zero
          IF ( CollectProcessSources ) OpacityByProcess(iES,:,iDiagnosticPoint) = Zero
        END DO
        IF ( nS >= 4 ) THEN
          IF ( EmAbECIso(2,iX) .AND. .NOT. ReuseMuon(iX) ) THEN
            Chi_Muon(iN_E,1,iX) = Zero
            Chi_Muon(iN_E,2,iX) = Zero
          END IF
        END IF
        IF ( Enabled(iProc_NES,iX) .AND. UseGeneralNES_Op .AND. .NOT. ReuseNonMuon(iX) ) THEN
          DO iS = 1, nS
            LeptonDiagKernel_Work(iN_E,iS,1,iX) = Zero
          END DO
        END IF
        IF ( Enabled(iProc_NMS,iX) .AND. .NOT. ReuseMuon(iX) ) THEN
          DO iS = 1, nS
            LeptonDiagKernel_Work(iN_E,iS,2,iX) = Zero
          END DO
        END IF

        IF ( ( EmAbECIso(1,iX) .OR. EmAbECIso(4,iX) ) .AND. .NOT. ReuseNonMuon(iX) ) THEN
          CALL EvaluateEmAbIsoTableEnergy &
            ( EmAbIsoTableIdx(iTableDim_D,iX), EmAbIsoTableIdx(iTableDim_T,iX), &
              EmAbIsoTableIdx(iTableDim_Ye,iX), EmAbIsoTableIdx(iTableDim_Yp,iX), &
              EmAbIsoTableFrac(iTableDim_D,iX), EmAbIsoTableFrac(iTableDim_T,iX), &
              EmAbIsoTableFrac(iTableDim_Ye,iX), EmAbIsoTableFrac(iTableDim_Yp,iX), &
              EnergyCell_Op(iN_E), EnergyFrac_G(iN_E), &
              IsoEnergyCell_Op(iN_E), IsoEnergyFrac_G(iN_E), &
              EmAbECIso(1,iX), EmAbECIso(4,iX), &
              ChiNu_Loc, ChiNuBar_Loc, PhiIsoNu_Loc, PhiIsoNuBar_Loc )
          Chi_Electron(iN_E,1,iX) = ChiNu_Loc
          Chi_Electron(iN_E,2,iX) = ChiNuBar_Loc
          Phi_Iso(iN_E,1,1,iX)    = PhiIsoNu_Loc
          Phi_Iso(iN_E,2,1,iX)    = PhiIsoNuBar_Loc
        END IF

        IF ( EmAbECIso(1,iX) ) THEN
          Chi(iN_E,iX)      = Chi_Electron(iN_E,1,iX)
          Chi(nE_G+iN_E,iX) = Chi_Electron(iN_E,2,iX)
        END IF

        IF ( EmAbECIso(4,iX) ) THEN
          FourPiE2 = 4.0_DP * Pi * Energy_G(iN_E)**2
          DO iS = 1, nS
            iChiral       = 1 + MOD( iS + 1, 2 )
            iES           = ( iS - 1 ) * nE_G + iN_E
            Sigma(iES,iX) = FourPiE2 * Phi_Iso(iN_E,iChiral,1,iX)
            IF ( CollectProcessSources ) OpacityByProcess(iES,iC_Iso,iDiagnosticPoint) = Sigma(iES,iX)
          END DO
        END IF
      END DO
    END DO

    ! =========================================================================
    ! Kernel 1c (optional): Nuclear electron-capture table evaluation
    ! Split into 3 lightweight kernels so the fine-energy table lookup runs
    ! in parallel over (iFine, iX) with coalesced EmAb_EC_spec_T reads across
    ! all CUs in 1D, 2D, and 3D instead of serially per spatial point.
    ! Gated on ChunkHasEC (computed once per chunk) with zero host REDUCTION.
    ! =========================================================================
    IF ( EC_nE > 0 .AND. ChunkHasEC ) THEN
      nECFineLoc = EC_nE
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, StageErr, iN_E, D_Loc, T_Loc, Ye_Loc, Ym_Loc, Xh_Loc, Ah_Loc, &
      !$OMP          EC_iD, EC_iT, EC_iYe, EC_dD, EC_dT, EC_dYe, CaptureRate_Loc, &
      !$OMP          Rho_CGS_Loc, InvAh_Loc ) &
      !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, StageErr, iN_E, D_Loc, T_Loc, Ye_Loc, Ym_Loc, Xh_Loc, Ah_Loc, &
      !$ACC          EC_iD, EC_iT, EC_iYe, EC_dD, EC_dT, EC_dYe, CaptureRate_Loc, &
      !$ACC          Rho_CGS_Loc, InvAh_Loc ) &
      !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G )
#endif
      DO iEvalIdx = 1, nEvalLoop
        IF ( UseEvalCompact ) THEN
          iX = NeedEvalPoints(iEvalIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iEvalIdx - 1
        END IF
        EC_NeedSpectrum(iX) = 0
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        IF ( .NOT. EmAbECIso(3,iX) ) CYCLE
        IF ( ReuseNonMuon(iX) ) CYCLE

        DO iN_E = 1, nE_G
          Chi_EC(iN_E,iX) = Zero
        END DO
        D_Loc  = D_old(iX)
        T_Loc  = T(iX)
        Ye_Loc = Ye(iX)
        Ym_Loc = Ym(iX)
        CALL ComputeHeavyMassFraction_TABLE( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Xh_Loc )
        IF ( Xh_Loc == Zero ) CYCLE
        CALL ComputeHeavyMassNumber_TABLE( D_Loc, T_Loc, Ye_Loc, Ym_Loc, Ah_Loc )
        IF ( Xh_Loc < Zero .OR. Ah_Loc <= Zero ) THEN
          StageError(iX) = 4
          CYCLE
        END IF
        CALL LocateNuclearCaptureCell &
          ( D_Loc, T_Loc, Ye_Loc, T_old(iX), Ye_old(iX), .TRUE., &
            EC_iD, EC_iT, EC_iYe, EC_dD, EC_dT, EC_dYe, CaptureRate_Loc, StageErr )
        IF ( StageErr /= 0 ) THEN
          StageError(iX) = StageErr
          CYCLE
        END IF
        Rho_CGS_Loc = D_Loc / ( Gram / Centimeter**3 )
        InvAh_Loc   = One / Ah_Loc
        IF ( .NOT. IsFiniteDP( Rho_CGS_Loc ) .OR. Rho_CGS_Loc < Zero &
             .OR. .NOT. IsFiniteDP( Xh_Loc ) .OR. .NOT. IsFiniteDP( InvAh_Loc ) &
             .OR. .NOT. IsFiniteDP( CaptureRate_Loc ) .OR. CaptureRate_Loc < Zero ) THEN
          StageError(iX) = 1
          CYCLE
        END IF
        EC_TableIdx(iTableDim_D,iX)  = EC_iD
        EC_TableIdx(iTableDim_T,iX)  = EC_iT
        EC_TableIdx(iTableDim_Ye,iX) = EC_iYe
        EC_TableFrac(iTableDim_D,iX)  = EC_dD
        EC_TableFrac(iTableDim_T,iX)  = EC_dT
        EC_TableFrac(iTableDim_Ye,iX) = EC_dYe
        EC_Prefactor(iX) = ( ( Rho_CGS_Loc * Xh_Loc ) * InvAh_Loc ) * CaptureRate_Loc
        EC_NeedSpectrum(iX)  = 1
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
      !$OMP PRIVATE( iX ) &
      !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nECFineLoc )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iX ) &
      !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nECFineLoc )
#endif
      DO iFine = 1, nECFineLoc
        DO iEvalIdx = 1, nEvalLoop
          IF ( UseEvalCompact ) THEN
            iX = NeedEvalPoints(iEvalIdx)
            IF ( iX <= 0 ) CYCLE
          ELSE
            iX = iX_Start + iEvalIdx - 1
          END IF
          IF ( EC_NeedSpectrum(iX) /= 1 ) CYCLE
          CALL EvaluateNuclearCaptureFine &
            ( EC_TableIdx(iTableDim_D,iX), EC_TableIdx(iTableDim_T,iX), EC_TableIdx(iTableDim_Ye,iX), &
              EC_TableFrac(iTableDim_D,iX), EC_TableFrac(iTableDim_T,iX), EC_TableFrac(iTableDim_Ye,iX), &
              iFine, EC_FineGridSpectrum(iFine,iX) )
        END DO
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
      !$OMP PRIVATE( iX, StageErr, iN_E, SpecVal_Loc, Dnu0_EC_Loc, Emissivity_Loc ) &
      !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, StageErr, iN_E, SpecVal_Loc, Dnu0_EC_Loc, Emissivity_Loc ) &
      !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G )
#endif
      DO iEvalIdx = 1, nEvalLoop
        IF ( UseEvalCompact ) THEN
          iX = NeedEvalPoints(iEvalIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iEvalIdx - 1
        END IF
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        IF ( .NOT. EmAbECIso(3,iX) ) CYCLE
        StageErr = 0
        IF ( EC_NeedSpectrum(iX) == 1 ) THEN
          CALL ProjectNuclearCaptureSpectrum &
            ( EnergyMeV_G, ElementWidthsMeV_Op, QuadWeights_Op, &
              EC_FineGridSpectrum(:,iX), Chi_EC(1:nE_G,iX), StageErr )
          IF ( StageErr == 0 ) THEN
            DO iN_E = 1, nE_G
              SpecVal_Loc     = Chi_EC(iN_E,iX)
              Chi_EC(iN_E,iX) = Zero
              IF ( SpecVal_Loc == Zero ) CYCLE
              Dnu0_EC_Loc = Dnu_0_Node(iN_E,iX)
              IF ( .NOT. IsFiniteDP( SpecVal_Loc ) .OR. SpecVal_Loc < Zero &
                   .OR. .NOT. IsFiniteDP( Dnu0_EC_Loc ) .OR. Dnu0_EC_Loc < Zero .OR. Dnu0_EC_Loc > One ) THEN
                StageErr = 1
                EXIT
              END IF
              IF ( Dnu0_EC_Loc == Zero ) THEN
                StageErr = 4
                EXIT
              END IF
              Emissivity_Loc  = ( EC_Prefactor(iX) * SpecVal_Loc ) * NuclearCapturePrefactor
              Chi_EC(iN_E,iX) = SafeDivDP( Emissivity_Loc, Dnu0_EC_Loc )
              IF ( .NOT. IsFiniteDP( Chi_EC(iN_E,iX) ) .OR. Chi_EC(iN_E,iX) < Zero ) THEN
                Chi_EC(iN_E,iX) = Zero
                StageErr        = 4
                EXIT
              END IF
            END DO
          END IF
        END IF
        IF ( StageErr /= 0 ) THEN
          StageError(iX) = StageErr
        ELSE
          DO iN_E = 1, nE_G
            Chi(iN_E,iX) = Chi(iN_E,iX) + Chi_EC(iN_E,iX)
          END DO
        END IF
      END DO
    END IF

    ! =========================================================================
    ! Kernel 1d (optional): Table-backed mixed-lepton (LFE/LFC/IMD) grid lookup
    ! Isolated from Kernel 1a so on-the-fly runs pay zero ABI/register cost.
    ! =========================================================================
    IF ( RunMixedLeptonTable ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsMuon) &
      !$OMP DIST_SCHEDULE(STATIC, nChunkMuon) &
      !$OMP PRIVATE( iX, EnableLFE, EnableLFC, EnableIMD, GridOK ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, KernelUnitScale )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iX, EnableLFE, EnableLFC, EnableIMD, GridOK ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, KernelUnitScale )
#endif
      DO iMuonIdx = 1, nMuonLoop
        IF ( UseMuonCompact ) THEN
          iX = NeedMuonEvalPoints(iMuonIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iMuonIdx - 1
        END IF
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        EnableLFE = Enabled(iProc_LFE,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. UseLeptonTable_LFE
        EnableLFC = Enabled(iProc_LFC,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. UseLeptonTable_LFC
        EnableIMD = Enabled(iProc_IMD,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. UseLeptonTable_IMD
        IF ( EnableLFE .OR. EnableLFC .OR. EnableIMD ) THEN
          CALL LookupMixedLeptonKernelGrid &
            ( nE_G, EnergyMeV_G, T_MeV(iX), Mu_e(iX) / MeV, Mu_mu(iX) / MeV, &
              EnableLFE, EnableLFC, EnableIMD, &
              FlavorKernelFwd_Work(:,:,:,:,iX), GridOK, MagnitudeScale_Option=KernelUnitScale, &
              Dnu0_Elec_Option=Dnu_0_Node(1:2*nE_G,iX), ReverseKernel_Option=FlavorKernelRev_Work(:,:,:,:,iX) )
          IF ( .NOT. GridOK ) StageError(iX) = 2
        END IF
      END DO
    END IF

    ! =========================================================================
    ! Kernel 2: Per-node interior detailed-balance ratios (iX, iES)
    ! =========================================================================
    NodeMinFloor = SQRT( TINY( One ) )
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( iX, NeedLogRatio, StageErr ) &
    !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nES, nS, nE_G, NodeMinFloor )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC PRIVATE( iX, NeedLogRatio, StageErr ) &
    !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nES, nS, nE_G, NodeMinFloor )
#endif
    DO iEvalIdx = 1, nEvalLoop
      DO iES = 1, nES
        IF ( UseEvalCompact ) THEN
          iX = NeedEvalPoints(iEvalIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iEvalIdx - 1
        END IF
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE

        StageErr = 0
        IF ( .NOT. EquilibriumIsZero(iES,iX) &
             .AND. Dnu_0_Node(iES,iX) >= NodeMinFloor .AND. Dnu_0_Node(iES,iX) <= One &
             .AND. OneMinusDnu_0(iES,iX) >= NodeMinFloor .AND. OneMinusDnu_0(iES,iX) <= One ) THEN
          Dnu_0_Ratio(iES,iX)    = Dnu_0_Node(iES,iX) / OneMinusDnu_0(iES,iX)
          InvDnu_0_Ratio(iES,iX) = OneMinusDnu_0(iES,iX) / Dnu_0_Node(iES,iX)
        ELSE
          Dnu_0_Ratio(iES,iX)    = Zero
          InvDnu_0_Ratio(iES,iX) = Zero
        END IF

        NeedLogRatio = BoundMuon(iX) .AND. ( nS >= 4 ) .AND. Enabled(iProc_IMD,iX)
        IF ( NeedLogRatio .AND. iES <= MIN( 4, nS ) * nE_G ) THEN
          IF ( Dnu_0_Node(iES,iX) < Zero .OR. OneMinusDnu_0(iES,iX) < Zero ) THEN
            StageErr = 4
          ELSE IF ( Dnu_0_Node(iES,iX) > Zero .AND. OneMinusDnu_0(iES,iX) > Zero ) THEN
            LogDnu_0_Ratio(iES,iX) = LOG( Dnu_0_Node(iES,iX) ) - LOG( OneMinusDnu_0(iES,iX) )
          ELSE
            LogDnu_0_Ratio(iES,iX) = Zero
          END IF
        END IF
        NodeError(iES,iX) = StageErr
        IF ( StageErr /= 0 ) THEN
#if defined(THORNADO_OMP_OL)
          !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
          !$ACC ATOMIC UPDATE
#endif
          NodeErrorCount(iX) = NodeErrorCount(iX) + 1
        END IF
      END DO
    END DO

    ! =========================================================================
    ! Kernel 3 (optional): Table-backed NES/NMS upper-triangle interpolation
    ! =========================================================================
    IF ( RunLeptonTables ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
      !$OMP PRIVATE( iX, iLo, iHi, OpW_J, iChannel, Phi1, Phi2, Phi3, Phi4, iS, ChargedChannel, iChiral, PhiVal ) &
      !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nUpperPairs, nS, KernelUnitScale )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iX, iLo, iHi, OpW_J, iChannel, Phi1, Phi2, Phi3, Phi4, iS, ChargedChannel, iChiral, PhiVal ) &
      !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nUpperPairs, nS, KernelUnitScale )
#endif
      DO iEvalIdx = 1, nEvalLoop
        DO iPair = 1, nUpperPairs
          IF ( UseEvalCompact ) THEN
            iX = NeedEvalPoints(iEvalIdx)
            IF ( iX <= 0 ) CYCLE
          ELSE
            iX = iX_Start + iEvalIdx - 1
          END IF
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          IF ( .NOT. ( ChargedTableActive(1,iX) .OR. ChargedTableActive(2,iX) ) ) CYCLE

          iLo   = UpperPairE3(iPair)
          iHi   = UpperPairE1(iPair)
          OpW_J = OpacityWeights_Op(iHi)
          DO iChannel = 1, 2
            IF ( .NOT. ChargedTableActive(iChannel,iX) ) CYCLE
            CALL InterpolateChargedLeptonScatteringTable_Pair &
              ( iChannel, iLo, iHi, 4, &
                ChargedTableIdxT(iChannel,iX), ChargedTableIdxEta(iChannel,iX), ChargedTableSwapped(iChannel,iX), &
                ChargedTableWeight(1,iChannel,iX), ChargedTableWeight(2,iChannel,iX), &
                ChargedTableWeight(3,iChannel,iX), ChargedTableWeight(4,iChannel,iX), &
                ChargedTableWeight(5,iChannel,iX), ChargedTableWeight(6,iChannel,iX), &
                KernelUnitScale, Phi1, Phi2, Phi3, Phi4 )
            DO iS = 1, nS
              ChargedChannel = ( iChannel == 1 .AND. iS <= 2 ) .OR. ( iChannel == 2 .AND. iS >= 3 .AND. iS <= 4 )
              IF ( iChannel == 2 ) THEN
                iChiral = MERGE( iNuE, iNuE_Bar, MOD( iS, 2 ) == 1 )
                IF ( ChargedChannel ) iChiral = iS
              ELSE
                iChiral = MERGE( 1, 3, ChargedChannel ) + MERGE( 0, 1, MOD( iS, 2 ) == 1 )
              END IF
              IF ( iChiral == 1 ) THEN
                PhiVal = Phi1
              ELSE IF ( iChiral == 2 ) THEN
                PhiVal = Phi2
              ELSE IF ( iChiral == 3 ) THEN
                PhiVal = Phi3
              ELSE
                PhiVal = Phi4
              END IF
              LeptonScatKernel_Work(iLo,iHi,iS,iChannel,iX) = PhiVal
              IF ( iLo == iHi ) LeptonDiagKernel_Work(iHi,iS,iChannel,iX) = PhiVal * OpW_J
            END DO
          END DO
        END DO
      END DO
    END IF

    ! =========================================================================
    ! Kernels 4a & 4b (optional): Direct on-the-fly NES/NMS/IMD & LFE/LFC
    ! =========================================================================
    IF ( RunDirectScat_Loc ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
      !$OMP PRIVATE( iX, EnableNES, EnableNMS, EnableIMD, iE1, iE3, &
      !$OMP          NES1, NES2, NES3, NES4, NES5, NES6, &
      !$OMP          NMS1, NMS2, NMS3, NMS4, NMS5, NMS6, &
      !$OMP          IMD1, IMD2, IMD_T1, IMD_T2, OpW_J ) &
      !$OMP FIRSTPRIVATE( iX_Start, nDirectScatLoop, UseDirectScatCompact, UseDirectScatMuon, &
      !$OMP               nUpperPairs, nS, KernelUnitScale )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC PRIVATE( iX, EnableNES, EnableNMS, EnableIMD, iE1, iE3, &
      !$ACC          NES1, NES2, NES3, NES4, NES5, NES6, &
      !$ACC          NMS1, NMS2, NMS3, NMS4, NMS5, NMS6, &
      !$ACC          IMD1, IMD2, IMD_T1, IMD_T2, OpW_J ) &
      !$ACC FIRSTPRIVATE( iX_Start, nDirectScatLoop, UseDirectScatCompact, UseDirectScatMuon, &
      !$ACC               nUpperPairs, nS, KernelUnitScale )
#endif
      DO iEvalIdx = 1, nDirectScatLoop
        DO iPair = 1, nUpperPairs
          IF ( UseDirectScatCompact ) THEN
            IF ( UseDirectScatMuon ) THEN
              iX = NeedMuonEvalPoints(iEvalIdx)
            ELSE
              iX = NeedEvalPoints(iEvalIdx)
            END IF
            IF ( iX <= 0 ) CYCLE
          ELSE
            iX = iX_Start + iEvalIdx - 1
          END IF
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          EnableNES = Enabled(iProc_NES,iX) .AND. UseGeneralNES_Op &
                      .AND. ( .NOT. ReuseNonMuon(iX) ) .AND. ( .NOT. UseLeptonTable_NES )
          EnableNMS = Enabled(iProc_NMS,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. ( .NOT. UseLeptonTable_NMS )
          EnableIMD = Enabled(iProc_IMD,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. ( .NOT. UseLeptonTable_IMD )
          IF ( .NOT. ( EnableNES .OR. EnableNMS .OR. EnableIMD ) ) CYCLE

          iE1   = UpperPairE1(iPair)
          iE3   = UpperPairE3(iPair)
          OpW_J = OpacityWeights_Op(iE1)
          CALL CalculateGeneralLeptonScatIMDPair_L0 &
            ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), nS, &
              T_MeV(iX), Mu_e(iX) / MeV, Mu_mu(iX) / MeV, EnableNES, EnableNMS, EnableIMD, &
              KernelUnitScale, &
              NES1, NES2, NES3, NES4, NES5, NES6, &
              NMS1, NMS2, NMS3, NMS4, NMS5, NMS6, &
              IMD1, IMD2, IMD_T1, IMD_T2 )
          IF ( EnableNES ) THEN
            IF ( nS >= 1 ) THEN
              LeptonScatKernel_Work(iE3,iE1,1,1,iX) = NES1
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,1,1,iX) = NES1 * OpW_J
            END IF
            IF ( nS >= 2 ) THEN
              LeptonScatKernel_Work(iE3,iE1,2,1,iX) = NES2
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,2,1,iX) = NES2 * OpW_J
            END IF
            IF ( nS >= 3 ) THEN
              LeptonScatKernel_Work(iE3,iE1,3,1,iX) = NES3
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,3,1,iX) = NES3 * OpW_J
            END IF
            IF ( nS >= 4 ) THEN
              LeptonScatKernel_Work(iE3,iE1,4,1,iX) = NES4
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,4,1,iX) = NES4 * OpW_J
            END IF
            IF ( nS >= 5 ) THEN
              LeptonScatKernel_Work(iE3,iE1,5,1,iX) = NES5
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,5,1,iX) = NES5 * OpW_J
            END IF
            IF ( nS >= 6 ) THEN
              LeptonScatKernel_Work(iE3,iE1,6,1,iX) = NES6
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,6,1,iX) = NES6 * OpW_J
            END IF
          END IF
          IF ( EnableNMS ) THEN
            IF ( nS >= 1 ) THEN
              LeptonScatKernel_Work(iE3,iE1,1,2,iX) = NMS1
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,1,2,iX) = NMS1 * OpW_J
            END IF
            IF ( nS >= 2 ) THEN
              LeptonScatKernel_Work(iE3,iE1,2,2,iX) = NMS2
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,2,2,iX) = NMS2 * OpW_J
            END IF
            IF ( nS >= 3 ) THEN
              LeptonScatKernel_Work(iE3,iE1,3,2,iX) = NMS3
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,3,2,iX) = NMS3 * OpW_J
            END IF
            IF ( nS >= 4 ) THEN
              LeptonScatKernel_Work(iE3,iE1,4,2,iX) = NMS4
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,4,2,iX) = NMS4 * OpW_J
            END IF
            IF ( nS >= 5 ) THEN
              LeptonScatKernel_Work(iE3,iE1,5,2,iX) = NMS5
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,5,2,iX) = NMS5 * OpW_J
            END IF
            IF ( nS >= 6 ) THEN
              LeptonScatKernel_Work(iE3,iE1,6,2,iX) = NMS6
              IF ( iE1 == iE3 ) LeptonDiagKernel_Work(iE1,6,2,iX) = NMS6 * OpW_J
            END IF
          END IF
          IF ( EnableIMD ) THEN
            FlavorKernelFwd_Work(iE1,iE3,1,3,iX) = IMD1
            FlavorKernelFwd_Work(iE1,iE3,2,3,iX) = IMD2
            IF ( iE1 /= iE3 ) THEN
              FlavorKernelFwd_Work(iE3,iE1,1,3,iX) = IMD_T1
              FlavorKernelFwd_Work(iE3,iE1,2,3,iX) = IMD_T2
            END IF
          END IF
        END DO
      END DO
    END IF

    IF ( RunDirectFlav_Loc ) THEN
      ! Kernel 4b-fwd: Forward direct LFE/LFC pair evaluation (isolated from the
      ! rare Dnu_0_Node == Zero reverse-kernel path to reduce VGPR pressure).
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, EnableLFE, EnableLFC, LFE1, LFE2, LFC1, LFC2, LFC_IsTransposed ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, KernelUnitScale )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, EnableLFE, EnableLFC, LFE1, LFE2, LFC1, LFC2, LFC_IsTransposed ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, KernelUnitScale )
#endif
      DO iMuonIdx = 1, nMuonLoop
        DO iE3 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( UseMuonCompact ) THEN
              iX = NeedMuonEvalPoints(iMuonIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iMuonIdx - 1
            END IF
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            EnableLFE = Enabled(iProc_LFE,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. ( .NOT. UseLeptonTable_LFE )
            EnableLFC = Enabled(iProc_LFC,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. ( .NOT. UseLeptonTable_LFC )
            IF ( .NOT. ( EnableLFE .OR. EnableLFC ) ) CYCLE

            CALL CalculateGeneralLeptonLFELFCPair_L0 &
              ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), &
                T_MeV(iX), Mu_e(iX) / MeV, Mu_mu(iX) / MeV, EnableLFE, EnableLFC, KernelUnitScale, &
                LFE1, LFE2, LFC1, LFC2, LFC_IsTransposed )
            IF ( EnableLFE ) THEN
              FlavorKernelFwd_Work(iE1,iE3,1,1,iX) = LFE1
              FlavorKernelFwd_Work(iE1,iE3,2,1,iX) = LFE2
            END IF
            IF ( EnableLFC ) THEN
              IF ( LFC_IsTransposed ) THEN
                FlavorKernelFwd_Work(iE3,iE1,1,2,iX) = LFC1
                FlavorKernelFwd_Work(iE3,iE1,2,2,iX) = LFC2
              ELSE
                FlavorKernelFwd_Work(iE1,iE3,1,2,iX) = LFC1
                FlavorKernelFwd_Work(iE1,iE3,2,2,iX) = LFC2
              END IF
            END IF
          END DO
        END DO
      END DO

      ! Kernel 4b-rev: Reverse LFE/LFC kernel only at rare Dnu_0_Node == Zero bins
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, EnableLFE, EnableLFC, iFlavor, iChiral, iES_1, ReverseKernel, StageErr ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, KernelUnitScale )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, EnableLFE, EnableLFC, iFlavor, iChiral, iES_1, ReverseKernel, StageErr ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, KernelUnitScale )
#endif
      DO iMuonIdx = 1, nMuonLoop
        DO iE3 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( UseMuonCompact ) THEN
              iX = NeedMuonEvalPoints(iMuonIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iMuonIdx - 1
            END IF
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            EnableLFE = Enabled(iProc_LFE,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. ( .NOT. UseLeptonTable_LFE )
            EnableLFC = Enabled(iProc_LFC,iX) .AND. ( .NOT. ReuseMuon(iX) ) .AND. ( .NOT. UseLeptonTable_LFC )
            IF ( .NOT. ( EnableLFE .OR. EnableLFC ) ) CYCLE
            IF ( Dnu_0_Node(iE1,iX) /= Zero .AND. Dnu_0_Node(nE_G + iE1,iX) /= Zero ) THEN
              IF ( EnableLFE ) THEN
                FlavorKernelRev_Work(iE1,iE3,1,1,iX) = Zero
                FlavorKernelRev_Work(iE1,iE3,2,1,iX) = Zero
              END IF
              IF ( EnableLFC ) THEN
                FlavorKernelRev_Work(iE1,iE3,1,2,iX) = Zero
                FlavorKernelRev_Work(iE1,iE3,2,2,iX) = Zero
              END IF
              CYCLE
            END IF

            StageErr = 0
            DO iFlavor = 1, 2
              IF ( ( iFlavor == 1 .AND. .NOT. EnableLFE ) .OR. ( iFlavor == 2 .AND. .NOT. EnableLFC ) ) CYCLE
              DO iChiral = 1, 2
                iES_1 = ( iChiral - 1 ) * nE_G + iE1
                IF ( Dnu_0_Node(iES_1,iX) /= Zero ) THEN
                  FlavorKernelRev_Work(iE1,iE3,iChiral,iFlavor,iX) = Zero
                  CYCLE
                END IF
                CALL CalculateReverseFlavorKernelPair_L0 &
                  ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), &
                    T_MeV(iX), Mu_e(iX) / MeV, Mu_mu(iX) / MeV, iFlavor, iChiral, KernelUnitScale, ReverseKernel )
                IF ( .NOT. IsFiniteDP( ReverseKernel ) .OR. ReverseKernel < Zero ) THEN
                  StageErr = 4
                ELSE
                  FlavorKernelRev_Work(iE1,iE3,iChiral,iFlavor,iX) = ReverseKernel
                END IF
              END DO
            END DO
            IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE3,iX) == 0 ) THEN
              EnergyPairError(iE1,iE3,iX) = StageErr
#if defined(THORNADO_OMP_OL)
              !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
              !$ACC ATOMIC UPDATE
#endif
              PairErrorCount(iX) = PairErrorCount(iX) + 1
            END IF
          END DO
        END DO
      END DO
    END IF

    ! =========================================================================
    ! Kernel 5 (optional): 3-phase GPU-parallel Method-2 2D muon EmAb
    !   Phase 1 (5-prep):   per-(iX, iN_E, iReaction) kinematic E2 bounds
    !   Phase 2 (5a/5b/5c): per-(iX, iN_E, iQ1) row integration (32x parallelism
    !                       per reaction, 32 inner nodes/thread, low VGPRs)
    !   Phase 3 (5-reduce): deterministic iQ1 = 1..nMuonQuad sum + prefactor
    ! =========================================================================
    IF ( RunMuonEmAb2D_Loc ) THEN
      ! Kernel 5-prep: phase-space E2 ranges per (iX, iN_E, iReaction)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, p2min_Loc, p2max_Loc, p4max_Loc ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, p2min_Loc, p2max_Loc, p4max_Loc ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G )
#endif
      DO iMuonIdx = 1, nMuonLoop
        DO iN_E = 1, nE_G
          DO iReaction = 1, 3
            IF ( UseMuonCompact ) THEN
              iX = NeedMuonEvalPoints(iMuonIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iMuonIdx - 1
            END IF
            EnergyNodeError(iReaction,iN_E,iX) = 0
            MuonHasPhaseSpace(iReaction,iN_E,iX)       = 0
            MuonAbs2D_Work(iReaction,iN_E,iX)   = Zero
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            IF ( .NOT. EmAbECIso(2,iX) .OR. ReuseMuon(iX) ) CYCLE

            p4max_Loc = Zero
            IF ( iReaction == 1 ) THEN
              CALL Range_pn( EnergyMeV_G(iN_E), T_MeV(iX), &
                Muon_EffMassN(iX), mmu, Muon_EffMassP(iX), Muon_PotentialN(iX), Muon_PotentialP(iX), &
                Mu_n(iX) / MeV, p2min_Loc, p2max_Loc )
              IF ( p2min_Loc <= p2max_Loc ) THEN
                MuonHasPhaseSpace(1,iN_E,iX) = 1
                MuonE2Min(1,iN_E,iX) = SQRT( p2min_Loc**2 + Muon_EffMassN(iX)**2 ) + Muon_PotentialN(iX)
                MuonE2Max(1,iN_E,iX) = SQRT( p2max_Loc**2 + Muon_EffMassN(iX)**2 ) + Muon_PotentialN(iX)
                MuonP4Max(1,iN_E,iX) = Zero
              END IF
            ELSE IF ( iReaction == 2 ) THEN
              CALL Range_pn( EnergyMeV_G(iN_E), T_MeV(iX), &
                Muon_EffMassP(iX), mmu, Muon_EffMassN(iX), Muon_PotentialP(iX), Muon_PotentialN(iX), &
                Mu_p(iX) / MeV, p2min_Loc, p2max_Loc )
              IF ( p2min_Loc <= p2max_Loc ) THEN
                MuonHasPhaseSpace(2,iN_E,iX) = 1
                MuonE2Min(2,iN_E,iX) = SQRT( p2min_Loc**2 + Muon_EffMassP(iX)**2 ) + Muon_PotentialP(iX)
                MuonE2Max(2,iN_E,iX) = SQRT( p2max_Loc**2 + Muon_EffMassP(iX)**2 ) + Muon_PotentialP(iX)
                MuonP4Max(2,iN_E,iX) = Zero
              END IF
            ELSE
              CALL Range_pn_D( EnergyMeV_G(iN_E), T_MeV(iX), &
                Muon_EffMassP(iX), mmu, Muon_EffMassN(iX), Muon_PotentialP(iX), Muon_PotentialN(iX), &
                Mu_p(iX) / MeV, Mu_n(iX) / MeV, 3, p2min_Loc, p2max_Loc, p4max_Loc )
              IF ( p2min_Loc <= p2max_Loc ) THEN
                MuonHasPhaseSpace(3,iN_E,iX) = 1
                MuonE2Min(3,iN_E,iX) = SQRT( p2min_Loc**2 + Muon_EffMassP(iX)**2 ) + Muon_PotentialP(iX)
                MuonE2Max(3,iN_E,iX) = SQRT( p2max_Loc**2 + Muon_EffMassP(iX)**2 ) + Muon_PotentialP(iX)
                MuonP4Max(3,iN_E,iX) = p4max_Loc
              END IF
            END IF
          END DO
        END DO
      END DO

      ! Kernel 5a: Reaction 1 (nu_mu + n -> mu^- + p) row integration over (iX, iN_E, iQ1)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, CallData, RowData, iQ2, RowSum_Loc, NodeVal_Loc, NodeErr ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, CallData, RowData, iQ2, RowSum_Loc, NodeVal_Loc, NodeErr ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#endif
      DO iMuonIdx = 1, nMuonLoop
        DO iN_E = 1, nE_G
          DO iQ1 = 1, nMuonQuad
            IF ( UseMuonCompact ) THEN
              iX = NeedMuonEvalPoints(iMuonIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iMuonIdx - 1
            END IF
            IF ( MuonHasPhaseSpace(1,iN_E,iX) == 0 ) THEN
              MuonRowSum(iQ1,1,iN_E,iX) = Zero
              CYCLE
            END IF
            CallData%ReactionIndex      = 1
            CallData%IncludeCorrections = MuonCCCorrections
            CallData%Enu                = EnergyMeV_G(iN_E)
            CallData%T                  = T_MeV(iX)
            CallData%Mass2              = Muon_EffMassN(iX)
            CallData%Mass3              = mmu
            CallData%Mass4              = Muon_EffMassP(iX)
            CallData%U2                 = Muon_PotentialN(iX)
            CallData%U4                 = Muon_PotentialP(iX)
            CallData%Mu2                = Mu_n(iX) / MeV
            CallData%Mu3                = Mu_mu(iX) / MeV
            CallData%Mu4                = Mu_p(iX) / MeV
            CallData%E2_min             = MuonE2Min(1,iN_E,iX)
            CallData%E2_max             = MuonE2Max(1,iN_E,iX)
            CallData%p4max              = Zero
            CallData%HasPhaseSpace      = .TRUE.
            CallData%Coeffs             = Muon_AmpCoeffs_Channel1(iX)

            CALL CC2D_RowSetup( CallData, MuonCC_QuadratureNodes(iQ1), &
                                MuonCC_QuadratureWeights(iQ1), RowData )
            RowSum_Loc = Zero
            IF ( RowData%HasWindow .AND. RowData%f2 > Zero ) THEN
              DO iQ2 = 1, nMuonQuad
                CALL CC2D_NodeKernel( CallData, RowData, MuonCC_QuadratureNodes(iQ2), &
                                      MuonCC_QuadratureWeights(iQ2), NodeVal_Loc, NodeErr )
                IF ( NodeErr /= 0 ) THEN
                  RowSum_Loc = -One
                  EXIT
                END IF
                RowSum_Loc = RowSum_Loc + NodeVal_Loc
              END DO
            END IF
            MuonRowSum(iQ1,1,iN_E,iX) = RowSum_Loc
          END DO
        END DO
      END DO

      ! Kernel 5b: Reaction 2 (nu_mu_bar + p -> mu^+ + n) row integration over (iX, iN_E, iQ1)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, CallData, RowData, iQ2, RowSum_Loc, NodeVal_Loc, NodeErr ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, CallData, RowData, iQ2, RowSum_Loc, NodeVal_Loc, NodeErr ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#endif
      DO iMuonIdx = 1, nMuonLoop
        DO iN_E = 1, nE_G
          DO iQ1 = 1, nMuonQuad
            IF ( UseMuonCompact ) THEN
              iX = NeedMuonEvalPoints(iMuonIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iMuonIdx - 1
            END IF
            IF ( MuonHasPhaseSpace(2,iN_E,iX) == 0 ) THEN
              MuonRowSum(iQ1,2,iN_E,iX) = Zero
              CYCLE
            END IF
            CallData%ReactionIndex      = 2
            CallData%IncludeCorrections = MuonCCCorrections
            CallData%Enu                = EnergyMeV_G(iN_E)
            CallData%T                  = T_MeV(iX)
            CallData%Mass2              = Muon_EffMassP(iX)
            CallData%Mass3              = mmu
            CallData%Mass4              = Muon_EffMassN(iX)
            CallData%U2                 = Muon_PotentialP(iX)
            CallData%U4                 = Muon_PotentialN(iX)
            CallData%Mu2                = Mu_p(iX) / MeV
            CallData%Mu3                = -( Mu_mu(iX) / MeV )
            CallData%Mu4                = Mu_n(iX) / MeV
            CallData%E2_min             = MuonE2Min(2,iN_E,iX)
            CallData%E2_max             = MuonE2Max(2,iN_E,iX)
            CallData%p4max              = Zero
            CallData%HasPhaseSpace      = .TRUE.
            CallData%Coeffs             = Muon_AmpCoeffs_Channel23(iX)

            CALL CC2D_RowSetup( CallData, MuonCC_QuadratureNodes(iQ1), &
                                MuonCC_QuadratureWeights(iQ1), RowData )
            RowSum_Loc = Zero
            IF ( RowData%HasWindow .AND. RowData%f2 > Zero ) THEN
              DO iQ2 = 1, nMuonQuad
                CALL CC2D_NodeKernel( CallData, RowData, MuonCC_QuadratureNodes(iQ2), &
                                      MuonCC_QuadratureWeights(iQ2), NodeVal_Loc, NodeErr )
                IF ( NodeErr /= 0 ) THEN
                  RowSum_Loc = -One
                  EXIT
                END IF
                RowSum_Loc = RowSum_Loc + NodeVal_Loc
              END DO
            END IF
            MuonRowSum(iQ1,2,iN_E,iX) = RowSum_Loc
          END DO
        END DO
      END DO

      ! Kernel 5c: Reaction 3 (nu_mu_bar + p + mu^- -> n) row integration over (iX, iN_E, iQ1)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, CallData, RowData, iQ2, RowSum_Loc, NodeVal_Loc, NodeErr ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, CallData, RowData, iQ2, RowSum_Loc, NodeVal_Loc, NodeErr ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#endif
      DO iMuonIdx = 1, nMuonLoop
        DO iN_E = 1, nE_G
          DO iQ1 = 1, nMuonQuad
            IF ( UseMuonCompact ) THEN
              iX = NeedMuonEvalPoints(iMuonIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iMuonIdx - 1
            END IF
            IF ( MuonHasPhaseSpace(3,iN_E,iX) == 0 ) THEN
              MuonRowSum(iQ1,3,iN_E,iX) = Zero
              CYCLE
            END IF
            CallData%ReactionIndex      = 3
            CallData%IncludeCorrections = MuonCCCorrections
            CallData%Enu                = EnergyMeV_G(iN_E)
            CallData%T                  = T_MeV(iX)
            CallData%Mass2              = Muon_EffMassP(iX)
            CallData%Mass3              = mmu
            CallData%Mass4              = Muon_EffMassN(iX)
            CallData%U2                 = Muon_PotentialP(iX)
            CallData%U4                 = Muon_PotentialN(iX)
            CallData%Mu2                = Mu_p(iX) / MeV
            CallData%Mu3                = Mu_mu(iX) / MeV
            CallData%Mu4                = Mu_n(iX) / MeV
            CallData%E2_min             = MuonE2Min(3,iN_E,iX)
            CallData%E2_max             = MuonE2Max(3,iN_E,iX)
            CallData%p4max              = MuonP4Max(3,iN_E,iX)
            CallData%HasPhaseSpace      = .TRUE.
            CallData%Coeffs             = Muon_AmpCoeffs_Channel23(iX)

            CALL CC2D_RowSetup( CallData, MuonCC_QuadratureNodes(iQ1), &
                                MuonCC_QuadratureWeights(iQ1), RowData )
            RowSum_Loc = Zero
            IF ( RowData%HasWindow .AND. RowData%f2 > Zero ) THEN
              DO iQ2 = 1, nMuonQuad
                CALL CC2D_NodeKernel( CallData, RowData, MuonCC_QuadratureNodes(iQ2), &
                                      MuonCC_QuadratureWeights(iQ2), NodeVal_Loc, NodeErr )
                IF ( NodeErr /= 0 ) THEN
                  RowSum_Loc = -One
                  EXIT
                END IF
                RowSum_Loc = RowSum_Loc + NodeVal_Loc
              END DO
            END IF
            MuonRowSum(iQ1,3,iN_E,iX) = RowSum_Loc
          END DO
        END DO
      END DO

      ! Kernel 5-reduce: deterministic stride-1 row sum + prefactor per (iX, iN_E, iReaction)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, CallData, iQ1, Absorption, RowSum_Loc, StageErr ) &
      !$OMP FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, CallData, iQ1, Absorption, RowSum_Loc, StageErr ) &
      !$ACC FIRSTPRIVATE( iX_Start, nMuonLoop, UseMuonCompact, nE_G, nMuonQuad )
#endif
      DO iMuonIdx = 1, nMuonLoop
        DO iN_E = 1, nE_G
          DO iReaction = 1, 3
            IF ( UseMuonCompact ) THEN
              iX = NeedMuonEvalPoints(iMuonIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iMuonIdx - 1
            END IF
            IF ( MuonHasPhaseSpace(iReaction,iN_E,iX) == 0 ) CYCLE
            Absorption = Zero
            StageErr   = 0
            DO iQ1 = 1, nMuonQuad
              RowSum_Loc = MuonRowSum(iQ1,iReaction,iN_E,iX)
              IF ( RowSum_Loc < Zero ) THEN
                StageErr = 4
                EXIT
              END IF
              Absorption = Absorption + RowSum_Loc
            END DO
            IF ( StageErr /= 0 ) THEN
              EnergyNodeError(iReaction,iN_E,iX) = StageErr
            ELSE
              CallData%ReactionIndex = iReaction
              CALL CC2D_ApplyPrefactor( CallData, Absorption )
              IF ( Absorption < Zero .OR. .NOT. IsFiniteDP( Absorption ) ) THEN
                EnergyNodeError(iReaction,iN_E,iX) = 4
              ELSE
                MuonAbs2D_Work(iReaction,iN_E,iX) = Absorption
              END IF
            END IF
          END DO
        END DO
      END DO
    END IF

    ! =========================================================================
    ! Kernel 6: Fused scattering assembly (NNS + legacy NES + general NES + NMS)
    ! =========================================================================
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( iX, iDiagnosticPoint, StageErr, iHi, iLo, wLo, DoNNS, DoLegacyNES, DoGenNES, DoNMS, &
    !$OMP          Resp, Kn, Kp, WM_Nu_N, WM_NuBar_N, WM_Nu_P, WM_NuBar_P, &
    !$OMP          K_NNS_Nu, K_NNS_NuBar, K_NES_1, K_NES_2, K_Val, KernelScale, &
    !$OMP          iS, iES_1, iES_2, Coup_1, Coup_2, DiagVal, InputLoss, InputGain, &
    !$OMP          DetailedBalanceRatio, RatioProd, GainVal, LossVal, TotG, TotL, iRow, iCol ) &
    !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nUpperPairs, nE_G, nS, CollectProcessSources )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC PRIVATE( iX, iDiagnosticPoint, StageErr, iHi, iLo, wLo, DoNNS, DoLegacyNES, DoGenNES, DoNMS, &
    !$ACC          Resp, Kn, Kp, WM_Nu_N, WM_NuBar_N, WM_Nu_P, WM_NuBar_P, &
    !$ACC          K_NNS_Nu, K_NNS_NuBar, K_NES_1, K_NES_2, K_Val, KernelScale, &
    !$ACC          iS, iES_1, iES_2, Coup_1, Coup_2, DiagVal, InputLoss, InputGain, &
    !$ACC          DetailedBalanceRatio, RatioProd, GainVal, LossVal, TotG, TotL, iRow, iCol ) &
    !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nUpperPairs, nE_G, nS, CollectProcessSources )
#endif
    DO iEvalIdx = 1, nEvalLoop
      DO iPair = 1, nUpperPairs
        IF ( UseEvalCompact ) THEN
          iX = NeedEvalPoints(iEvalIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iEvalIdx - 1
        END IF
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        DoNNS       = Enabled(iProc_NNS,iX)
        DoLegacyNES = Enabled(iProc_NES,iX) .AND. ( .NOT. UseGeneralNES_Op )
        DoGenNES    = Enabled(iProc_NES,iX) .AND. UseGeneralNES_Op
        DoNMS       = Enabled(iProc_NMS,iX)
        IF ( .NOT. ( DoNNS .OR. DoLegacyNES .OR. DoGenNES .OR. DoNMS ) ) CYCLE

        iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
        iHi              = UpperPairE1(iPair)
        iLo              = UpperPairE3(iPair)
        wLo              = OpacityWeights_Op(iLo)
        StageErr         = 0
        K_NNS_Nu         = Zero
        K_NNS_NuBar      = Zero
        K_NES_1          = Zero
        K_NES_2          = Zero

        IF ( DoNNS ) THEN
          Resp = NNS_Response(iX)
          Kn   = Resp * EvaluateAlignedOpacityEntry( 1, iNeutron_NNS, &
            AlignedPrimary(:,iAligned_NNS_n,iX), AlignedFraction(:,iAligned_NNS_n,iX), iLo, iHi )
          Kp   = Resp * EvaluateAlignedOpacityEntry( 1, iProton_NNS, &
            AlignedPrimary(:,iAligned_NNS_p,iX), AlignedFraction(:,iAligned_NNS_p,iX), iLo, iHi )
          IF ( NNSWeakMagnetism_Op ) THEN
            WM_Nu_N    = NNS_Xi_Nu_N(iHi)
            WM_NuBar_N = NNS_Xi_NuBar_N(iHi)
            WM_Nu_P    = NNS_Xi_Nu_P(iHi)
            WM_NuBar_P = NNS_Xi_NuBar_P(iHi)
          ELSE
            WM_Nu_N    = One
            WM_NuBar_N = One
            WM_Nu_P    = One
            WM_NuBar_P = One
          END IF
          K_NNS_Nu    = WM_Nu_N    * Kn + WM_Nu_P    * Kp
          K_NNS_NuBar = WM_NuBar_N * Kn + WM_NuBar_P * Kp
        END IF

        IF ( DoLegacyNES ) THEN
          K_NES_1 = EvaluateAlignedOpacityEntry &
            ( 2, 1, AlignedPrimary(:,iAligned_NES,iX), AlignedFraction(:,iAligned_NES,iX), iLo, iHi )
          K_NES_2 = EvaluateAlignedOpacityEntry &
            ( 2, 2, AlignedPrimary(:,iAligned_NES,iX), AlignedFraction(:,iAligned_NES,iX), iLo, iHi )
        END IF

        IF ( iHi == iLo ) THEN
          DO iS = 1, nS
            TotalScatGain(iHi,iLo,iS,iX) = Zero
            TotalScatLoss(iHi,iLo,iS,iX) = Zero
            iES_1 = ( iS - 1 ) * nE_G + iHi
            IF ( DoNNS ) THEN
              K_Val       = MERGE( K_NNS_Nu, K_NNS_NuBar, MOD( iS, 2 ) == 1 )
              KernelScale = GetCollisionKernelScale( iProc_NNS )
              DiagVal     = ( K_Val * KernelScale ) * wLo
              IF ( CollectProcessSources ) OpacityByProcess(iES_1,iC_NNS,iDiagnosticPoint) = DiagVal
              Sigma(iES_1,iX) = Sigma(iES_1,iX) + DiagVal
            END IF
            IF ( DoLegacyNES ) THEN
              KernelScale = GetCollisionKernelScale( iProc_NES )
              DiagVal     = ( ( K_NES_1 * Couplings_Op(1,iS) + K_NES_2 * Couplings_Op(2,iS) ) * KernelScale ) * wLo
              IF ( CollectProcessSources ) OpacityByProcess(iES_1,iC_NES,iDiagnosticPoint) = DiagVal
              Sigma(iES_1,iX) = Sigma(iES_1,iX) + DiagVal
            END IF
          END DO
        ELSE
          DO iS = 1, nS
            iES_1 = ( iS - 1 ) * nE_G + iHi
            iES_2 = ( iS - 1 ) * nE_G + iLo
            TotG  = Zero
            TotL  = Zero

            ! NNS
            IF ( StageErr == 0 .AND. DoNNS ) THEN
              K_Val = MERGE( K_NNS_Nu, K_NNS_NuBar, MOD( iS, 2 ) == 1 )
              IF ( .NOT. ( K_Val >= Zero ) ) THEN
                StageErr = 2
              ELSE
                KernelScale = GetCollisionKernelScale( iProc_NNS )
                InputLoss   = ( K_Val * KernelScale ) * ( W2_Node(iES_1,iX) * wLo )
                RatioProd   = Dnu_0_Ratio(iES_1,iX) * InvDnu_0_Ratio(iES_2,iX)
                IF ( Dnu_0_Ratio(iES_1,iX) > Zero .AND. InvDnu_0_Ratio(iES_2,iX) > Zero &
                     .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputLoss * RatioProd ) ) THEN
                  LossVal = InputLoss
                  GainVal = InputLoss * RatioProd
                ELSE
                  InputGain = Zero
                  IF ( Dnu_0_Node(iES_1,iX) == Zero .AND. Dnu_0_Node(iES_2,iX) == Zero ) THEN
                    DetailedBalanceRatio = DiscreteScatteringBalance( Zero, Zero, Energy_G(iLo), Energy_G(iHi), T(iX) )
                    InputGain            = InputLoss * DetailedBalanceRatio
                  END IF
                  CALL ApplyDetailedBalancePair_Scalar &
                    ( .FALSE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                      InputGain, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                      OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                END IF
                IF ( StageErr == 0 ) THEN
                  TotG = TotG + GainVal
                  TotL = TotL + LossVal
                  IF ( CollectProcessSources ) THEN
                    ScatGain(iHi,iLo,iS,iScat_NNS,iDiagnosticPoint) = GainVal
                    ScatLoss(iHi,iLo,iS,iScat_NNS,iDiagnosticPoint) = LossVal
                  END IF
                END IF
              END IF
            END IF

            ! Legacy NES
            IF ( StageErr == 0 .AND. DoLegacyNES ) THEN
              Coup_1      = Couplings_Op(1,iS)
              Coup_2      = Couplings_Op(2,iS)
              KernelScale = GetCollisionKernelScale( iProc_NES )
              InputLoss   = Zero
              IF ( Coup_1 /= Zero ) THEN
                IF ( K_NES_1 < Zero ) THEN
                  StageErr = 2
                ELSE
                  InputLoss = InputLoss + ( ( K_NES_1 * Coup_1 ) * KernelScale ) * ( W2_Node(iES_1,iX) * wLo )
                END IF
              END IF
              IF ( StageErr == 0 .AND. Coup_2 /= Zero ) THEN
                IF ( K_NES_2 < Zero ) THEN
                  StageErr = 2
                ELSE
                  InputLoss = InputLoss + ( ( K_NES_2 * Coup_2 ) * KernelScale ) * ( W2_Node(iES_1,iX) * wLo )
                END IF
              END IF
              IF ( StageErr == 0 ) THEN
                RatioProd = Dnu_0_Ratio(iES_1,iX) * InvDnu_0_Ratio(iES_2,iX)
                IF ( Dnu_0_Ratio(iES_1,iX) > Zero .AND. InvDnu_0_Ratio(iES_2,iX) > Zero &
                     .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputLoss * RatioProd ) ) THEN
                  LossVal = InputLoss
                  GainVal = InputLoss * RatioProd
                ELSE
                  InputGain = Zero
                  IF ( Dnu_0_Node(iES_1,iX) == Zero .AND. Dnu_0_Node(iES_2,iX) == Zero ) THEN
                    DetailedBalanceRatio = DiscreteScatteringBalance( Zero, Zero, Energy_G(iLo), Energy_G(iHi), T(iX) )
                    InputGain            = InputLoss * DetailedBalanceRatio
                  END IF
                  CALL ApplyDetailedBalancePair_Scalar &
                    ( .FALSE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                      InputGain, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                      OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                END IF
                IF ( StageErr == 0 ) THEN
                  TotG = TotG + GainVal
                  TotL = TotL + LossVal
                  IF ( CollectProcessSources ) THEN
                    ScatGain(iHi,iLo,iS,iScat_NES,iDiagnosticPoint) = GainVal
                    ScatLoss(iHi,iLo,iS,iScat_NES,iDiagnosticPoint) = LossVal
                  END IF
                END IF
              END IF
            END IF

            ! General NES
            IF ( StageErr == 0 .AND. DoGenNES ) THEN
              K_Val = LeptonScatKernel_Work(iLo,iHi,iS,1,iX)
              IF ( .NOT. ( K_Val >= Zero ) ) THEN
                StageErr = 2
              ELSE
                InputLoss = K_Val * ( W2_Node(iES_1,iX) * wLo )
                RatioProd = Dnu_0_Ratio(iES_1,iX) * InvDnu_0_Ratio(iES_2,iX)
                IF ( Dnu_0_Ratio(iES_1,iX) > Zero .AND. InvDnu_0_Ratio(iES_2,iX) > Zero &
                     .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputLoss * RatioProd ) ) THEN
                  LossVal = InputLoss
                  GainVal = InputLoss * RatioProd
                ELSE
                  InputGain = Zero
                  IF ( Dnu_0_Node(iES_1,iX) == Zero .AND. Dnu_0_Node(iES_2,iX) == Zero ) THEN
                    DetailedBalanceRatio = DiscreteScatteringBalance( Zero, Zero, Energy_G(iLo), Energy_G(iHi), T(iX) )
                    InputGain            = InputLoss * DetailedBalanceRatio
                  END IF
                  CALL ApplyDetailedBalancePair_Scalar &
                    ( .FALSE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                      InputGain, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                      OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                END IF
                IF ( StageErr == 0 ) THEN
                  TotG = TotG + GainVal
                  TotL = TotL + LossVal
                  IF ( CollectProcessSources ) THEN
                    ScatGain(iHi,iLo,iS,iScat_NES,iDiagnosticPoint) = GainVal
                    ScatLoss(iHi,iLo,iS,iScat_NES,iDiagnosticPoint) = LossVal
                  END IF
                END IF
              END IF
            END IF

            ! NMS
            IF ( StageErr == 0 .AND. DoNMS ) THEN
              K_Val = LeptonScatKernel_Work(iLo,iHi,iS,2,iX)
              IF ( .NOT. ( K_Val >= Zero ) ) THEN
                StageErr = 2
              ELSE
                InputLoss = K_Val * ( W2_Node(iES_1,iX) * wLo )
                RatioProd = Dnu_0_Ratio(iES_1,iX) * InvDnu_0_Ratio(iES_2,iX)
                IF ( Dnu_0_Ratio(iES_1,iX) > Zero .AND. InvDnu_0_Ratio(iES_2,iX) > Zero &
                     .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputLoss * RatioProd ) ) THEN
                  LossVal = InputLoss
                  GainVal = InputLoss * RatioProd
                ELSE
                  InputGain = Zero
                  IF ( Dnu_0_Node(iES_1,iX) == Zero .AND. Dnu_0_Node(iES_2,iX) == Zero ) THEN
                    DetailedBalanceRatio = DiscreteScatteringBalance( Zero, Zero, Energy_G(iLo), Energy_G(iHi), T(iX) )
                    InputGain            = InputLoss * DetailedBalanceRatio
                  END IF
                  CALL ApplyDetailedBalancePair_Scalar &
                    ( .FALSE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                      InputGain, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                      OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                END IF
                IF ( StageErr == 0 ) THEN
                  TotG = TotG + GainVal
                  TotL = TotL + LossVal
                  IF ( CollectProcessSources ) THEN
                    ScatGain(iHi,iLo,iS,iScat_NMS,iDiagnosticPoint) = GainVal
                    ScatLoss(iHi,iLo,iS,iScat_NMS,iDiagnosticPoint) = LossVal
                  END IF
                END IF
              END IF
            END IF

            TotalScatGain(iHi,iLo,iS,iX) = TotG
            TotalScatLoss(iHi,iLo,iS,iX) = TotL
          END DO
        END IF

        IF ( StageErr /= 0 ) THEN
          iRow = MOD( iPair - 1, nE_G ) + 1
          iCol = ( iPair - 1 ) / nE_G + 1
          IF ( EnergyPairError(iRow,iCol,iX) == 0 ) THEN
            EnergyPairError(iRow,iCol,iX) = StageErr
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC UPDATE
#endif
            PairErrorCount(iX) = PairErrorCount(iX) + 1
          END IF
        END IF
      END DO
    END DO

    ! =========================================================================
    ! Kernel 7: Fused pair assembly (Pair + NuPair + Brem, unit-stride iE1)
    ! =========================================================================
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iX, iDiagnosticPoint, StageErr, iE_Lo, iE_Hi, SwapPair, wE2, &
    !$OMP          K_Pair_A, K_Pair_B, K1_Pair, K2_Pair, K_Val, KBrem, KernelScale, &
    !$OMP          iTab1, iTab2, iFamily, iS1, iS2, iES_1, iES_2, Coup_1, Coup_2, &
    !$OMP          InputLoss, EventRatio, GainVal, LossVal, TotG, TotL ) &
    !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nFamilies, CollectProcessSources )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( iX, iDiagnosticPoint, StageErr, iE_Lo, iE_Hi, SwapPair, wE2, &
    !$ACC          K_Pair_A, K_Pair_B, K1_Pair, K2_Pair, K_Val, KBrem, KernelScale, &
    !$ACC          iTab1, iTab2, iFamily, iS1, iS2, iES_1, iES_2, Coup_1, Coup_2, &
    !$ACC          InputLoss, EventRatio, GainVal, LossVal, TotG, TotL ) &
    !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nFamilies, CollectProcessSources )
#endif
    DO iEvalIdx = 1, nEvalLoop
      DO iE2 = 1, nE_G
        DO iE1 = 1, nE_G
          IF ( UseEvalCompact ) THEN
            iX = NeedEvalPoints(iEvalIdx)
            IF ( iX <= 0 ) CYCLE
          ELSE
            iX = iX_Start + iEvalIdx - 1
          END IF
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          IF ( .NOT. ( Enabled(iProc_Pair,iX) .OR. Enabled(iProc_NuPair,iX) .OR. Enabled(iProc_Brem,iX) ) ) CYCLE

          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          StageErr         = 0
          iE_Lo            = MIN( iE1, iE2 )
          iE_Hi            = MAX( iE1, iE2 )
          SwapPair         = ( iE2 > iE1 )
          wE2              = OpacityWeights_Op(iE2)

          IF ( Enabled(iProc_Pair,iX) ) THEN
            K_Pair_A = EvaluateAlignedOpacityEntry &
              ( 3, 1, AlignedPrimary(:,iAligned_Pair,iX), AlignedFraction(:,iAligned_Pair,iX), iE_Lo, iE_Hi )
            K_Pair_B = EvaluateAlignedOpacityEntry &
              ( 3, 2, AlignedPrimary(:,iAligned_Pair,iX), AlignedFraction(:,iAligned_Pair,iX), iE_Lo, iE_Hi )
            K1_Pair  = MERGE( K_Pair_B, K_Pair_A, SwapPair )
            K2_Pair  = MERGE( K_Pair_A, K_Pair_B, SwapPair )
          ELSE
            K1_Pair = Zero
            K2_Pair = Zero
          END IF

          IF ( Enabled(iProc_NuPair,iX) ) THEN
            iTab1    = MERGE( 2, 1, NuPair_SwapSpeciesOrder(iX) )
            iTab2    = 3 - iTab1
            K_Pair_A = EvaluateAlignedOpacityEntry &
              ( 4, iTab1, AlignedPrimary(:,iAligned_NuPair,iX), AlignedFraction(:,iAligned_NuPair,iX), iE_Lo, iE_Hi )
            K_Pair_B = EvaluateAlignedOpacityEntry &
              ( 4, iTab2, AlignedPrimary(:,iAligned_NuPair,iX), AlignedFraction(:,iAligned_NuPair,iX), iE_Lo, iE_Hi )
          ELSE
            K_Pair_A = Zero
            K_Pair_B = Zero
          END IF

          KBrem = Zero
          IF ( Enabled(iProc_Brem,iX) ) THEN
            IF ( Brem_ChannelActive(1,iX) ) THEN
              KBrem = KBrem + EvaluateAlignedOpacityEntry &
                ( 5, 1, AlignedPrimary(:,iAligned_Brem_pp,iX), AlignedFraction(:,iAligned_Brem_pp,iX), iE_Lo, iE_Hi )
            END IF
            IF ( Brem_ChannelActive(2,iX) ) THEN
              KBrem = KBrem + EvaluateAlignedOpacityEntry &
                ( 5, 1, AlignedPrimary(:,iAligned_Brem_nn,iX), AlignedFraction(:,iAligned_Brem_nn,iX), iE_Lo, iE_Hi )
            END IF
            IF ( Brem_ChannelActive(3,iX) ) THEN
              KBrem = KBrem + BremPairWeight_np * EvaluateAlignedOpacityEntry &
                ( 5, 1, AlignedPrimary(:,iAligned_Brem_np,iX), AlignedFraction(:,iAligned_Brem_np,iX), iE_Lo, iE_Hi )
            END IF
            IF ( KBrem < Zero ) StageErr = 2
          END IF

          DO iFamily = 1, nFamilies
            iS1   = 2 * iFamily - 1
            iS2   = 2 * iFamily
            iES_1 = ( iS1 - 1 ) * nE_G + iE1
            iES_2 = ( iS2 - 1 ) * nE_G + iE2
            TotG  = Zero
            TotL  = Zero

            ! 1. Pair
            IF ( StageErr == 0 .AND. Enabled(iProc_Pair,iX) ) THEN
              KernelScale = GetCollisionKernelScale( iProc_Pair )
              Coup_1      = Couplings_Op(1,iS1)
              Coup_2      = Couplings_Op(2,iS1)
              InputLoss   = Zero
              IF ( Coup_1 /= Zero ) THEN
                IF ( K1_Pair < Zero ) THEN
                  StageErr = 2
                ELSE
                  InputLoss = InputLoss + ( ( K1_Pair * Coup_1 ) * KernelScale ) * ( W2_Node(iES_1,iX) * wE2 )
                END IF
              END IF
              IF ( StageErr == 0 .AND. Coup_2 /= Zero ) THEN
                IF ( K2_Pair < Zero ) THEN
                  StageErr = 2
                ELSE
                  InputLoss = InputLoss + ( ( K2_Pair * Coup_2 ) * KernelScale ) * ( W2_Node(iES_1,iX) * wE2 )
                END IF
              END IF
              IF ( StageErr == 0 ) THEN
                EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
                IF ( EventRatio >= TINY( One ) .AND. IsFiniteDP( EventRatio ) &
                     .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
                  LossVal = InputLoss
                  GainVal = InputLoss * EventRatio
                ELSE
                  CALL ApplyDetailedBalancePair_Scalar &
                    ( .TRUE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                      Zero, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                      OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                END IF
                IF ( StageErr == 0 ) THEN
                  TotG = TotG + GainVal
                  TotL = TotL + LossVal
                  IF ( CollectProcessSources ) THEN
                    PairGain(iE1,iE2,iFamily,iPair_Pair,iDiagnosticPoint) = GainVal
                    PairLoss(iE1,iE2,iFamily,iPair_Pair,iDiagnosticPoint) = LossVal
                  END IF
                END IF
              END IF
            END IF

            ! 2. NuPair
            IF ( StageErr == 0 .AND. Enabled(iProc_NuPair,iX) ) THEN
              KernelScale = GetCollisionKernelScale( iProc_NuPair )
              Coup_1      = NuPairCouplings_Op(1,iS1)
              Coup_2      = NuPairCouplings_Op(2,iS1)
              InputLoss   = Zero
              IF ( Coup_1 /= Zero ) THEN
                K_Val = MERGE( K_Pair_B, K_Pair_A, SwapPair )
                IF ( .NOT. ( K_Val >= Zero ) ) THEN
                  StageErr = 2
                ELSE
                  InputLoss = InputLoss + ( ( K_Val * Coup_1 ) * KernelScale ) * ( W2_Node(iES_1,iX) * wE2 )
                END IF
              END IF
              IF ( StageErr == 0 .AND. Coup_2 /= Zero ) THEN
                K_Val = MERGE( K_Pair_A, K_Pair_B, SwapPair )
                IF ( .NOT. ( K_Val >= Zero ) ) THEN
                  StageErr = 2
                ELSE
                  InputLoss = InputLoss + ( ( K_Val * Coup_2 ) * KernelScale ) * ( W2_Node(iES_1,iX) * wE2 )
                END IF
              END IF
              IF ( StageErr == 0 ) THEN
                EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
                IF ( EventRatio >= TINY( One ) .AND. IsFiniteDP( EventRatio ) &
                     .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
                  LossVal = InputLoss
                  GainVal = InputLoss * EventRatio
                ELSE
                  CALL ApplyDetailedBalancePair_Scalar &
                    ( .TRUE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                      Zero, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                      OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                END IF
                IF ( StageErr == 0 ) THEN
                  TotG = TotG + GainVal
                  TotL = TotL + LossVal
                  IF ( CollectProcessSources ) THEN
                    PairGain(iE1,iE2,iFamily,iPair_NuPair,iDiagnosticPoint) = GainVal
                    PairLoss(iE1,iE2,iFamily,iPair_NuPair,iDiagnosticPoint) = LossVal
                  END IF
                END IF
              END IF
            END IF

            ! 3. Brem
            IF ( StageErr == 0 .AND. Enabled(iProc_Brem,iX) ) THEN
              KernelScale = GetCollisionKernelScale( iProc_Brem )
              InputLoss   = ( KBrem * KernelScale ) * ( W2_Node(iES_1,iX) * wE2 )
              EventRatio  = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
              IF ( EventRatio >= TINY( One ) .AND. IsFiniteDP( EventRatio ) &
                   .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
                LossVal = InputLoss
                GainVal = InputLoss * EventRatio
              ELSE
                CALL ApplyDetailedBalancePair_Scalar &
                  ( .TRUE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                    Zero, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                    OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
              END IF
              IF ( StageErr == 0 ) THEN
                TotG = TotG + GainVal
                TotL = TotL + LossVal
                IF ( CollectProcessSources ) THEN
                  PairGain(iE1,iE2,iFamily,iPair_Brem,iDiagnosticPoint) = GainVal
                  PairLoss(iE1,iE2,iFamily,iPair_Brem,iDiagnosticPoint) = LossVal
                END IF
              END IF
            END IF

            TotalPairGain(iE1,iE2,iFamily,iX) = TotG
            TotalPairLoss(iE1,iE2,iFamily,iX) = TotL
          END DO

          IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE2,iX) == 0 ) THEN
            EnergyPairError(iE1,iE2,iX) = StageErr
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC UPDATE
#endif
            PairErrorCount(iX) = PairErrorCount(iX) + 1
          END IF
        END DO
      END DO
    END DO

    ! =========================================================================
    ! Kernels 8a & 8b (optional, nS >= 4 & ChunkHasFlavor): Flavor rates & cached upper bounds
    ! =========================================================================
    IF ( RunFlavor_Loc ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
      !$OMP PRIVATE( iX, iMuonPoint, StageErr, wE2, EnableLFE, EnableLFC, EnableIMD, &
      !$OMP          iFlavor, iChiral, iS1, iS2, iES_1, iES_2, K_Val, InputGain, InputLoss, &
      !$OMP          RatioProd, EventRatio, GainVal, LossVal, TargetMuE, TargetMuM, ChemicalDiff, &
      !$OMP          LogMaxDP, InvkT, LogPhysicalRatio, Dnu_0_Ratio_1, Dnu_0_Ratio_2, &
      !$OMP          Dnu_0_RatioProd, LogDiscreteRatio, DeltaLog, LossCandidate, GainCandidate, &
      !$OMP          LogLoss, LogGain, SelectedLogLoss, SelectedLogGain ) &
      !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
      !$ACC PRIVATE( iX, iMuonPoint, StageErr, wE2, EnableLFE, EnableLFC, EnableIMD, &
      !$ACC          iFlavor, iChiral, iS1, iS2, iES_1, iES_2, K_Val, InputGain, InputLoss, &
      !$ACC          RatioProd, EventRatio, GainVal, LossVal, TargetMuE, TargetMuM, ChemicalDiff, &
      !$ACC          LogMaxDP, InvkT, LogPhysicalRatio, Dnu_0_Ratio_1, Dnu_0_Ratio_2, &
      !$ACC          Dnu_0_RatioProd, LogDiscreteRatio, DeltaLog, LossCandidate, GainCandidate, &
      !$ACC          LogLoss, LogGain, SelectedLogLoss, SelectedLogGain ) &
      !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G )
#endif
      DO iEvalIdx = 1, nEvalLoop
        DO iE2 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( UseEvalCompact ) THEN
              iX = NeedEvalPoints(iEvalIdx)
              IF ( iX <= 0 ) CYCLE
            ELSE
              iX = iX_Start + iEvalIdx - 1
            END IF
            IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
            EnableLFE = Enabled(iProc_LFE,iX)
            EnableLFC = Enabled(iProc_LFC,iX)
            EnableIMD = Enabled(iProc_IMD,iX)
            IF ( .NOT. ( EnableLFE .OR. EnableLFC .OR. EnableIMD ) ) CYCLE

            iMuonPoint = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
            wE2        = OpacityWeights_Op(iE2)
            StageErr   = 0

            ! 1. LFE and LFC flavor transfer (PreserveGain = .TRUE.)
            DO iFlavor = iFlav_LFE, iFlav_LFC
              IF ( ( iFlavor == iFlav_LFE .AND. .NOT. EnableLFE ) &
                   .OR. ( iFlavor == iFlav_LFC .AND. .NOT. EnableLFC ) ) THEN
                FlavorGain(iE1,iE2,1,iFlavor,iMuonPoint) = Zero
                FlavorLoss(iE1,iE2,1,iFlavor,iMuonPoint) = Zero
                FlavorGain(iE1,iE2,2,iFlavor,iMuonPoint) = Zero
                FlavorLoss(iE1,iE2,2,iFlavor,iMuonPoint) = Zero
                CYCLE
              END IF
              DO iChiral = 1, 2
                IF ( StageErr /= 0 ) CYCLE
                iS1   = iChiral
                iS2   = iChiral + 2
                iES_1 = ( iS1 - 1 ) * nE_G + iE1
                iES_2 = ( iS2 - 1 ) * nE_G + iE2
                K_Val = FlavorKernelFwd_Work(iE2,iE1,iChiral,iFlavor,iX)
                IF ( K_Val == Zero .AND. Dnu_0_Node(iES_1,iX) /= Zero ) THEN
                  FlavorGain(iE1,iE2,iChiral,iFlavor,iMuonPoint) = Zero
                  FlavorLoss(iE1,iE2,iChiral,iFlavor,iMuonPoint) = Zero
                  CYCLE
                END IF
                IF ( .NOT. ( K_Val >= Zero ) ) THEN
                  StageErr = 2
                  CYCLE
                END IF
                InputGain = K_Val * ( W2_Node(iES_1,iX) * wE2 )
                RatioProd = InvDnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
                IF ( InvDnu_0_Ratio(iES_1,iX) > Zero .AND. Dnu_0_Ratio(iES_2,iX) > Zero &
                     .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputGain * RatioProd ) ) THEN
                  FlavorGain(iE1,iE2,iChiral,iFlavor,iMuonPoint) = InputGain
                  FlavorLoss(iE1,iE2,iChiral,iFlavor,iMuonPoint) = InputGain * RatioProd
                ELSE
                  InputLoss = Zero
                  IF ( Dnu_0_Node(iES_1,iX) == Zero ) THEN
                    InputLoss = FlavorKernelRev_Work(iE1,iE2,iChiral,iFlavor,iX) * ( W2_Node(iES_1,iX) * wE2 )
                    IF ( .NOT. IsFiniteDP( InputLoss ) ) THEN
                      StageErr = 4
                      CYCLE
                    END IF
                  END IF
                  CALL ApplyDetailedBalancePair_Scalar &
                    ( .FALSE., .TRUE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                      InputGain, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                      OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                  IF ( StageErr == 0 ) THEN
                    FlavorGain(iE1,iE2,iChiral,iFlavor,iMuonPoint) = GainVal
                    FlavorLoss(iE1,iE2,iChiral,iFlavor,iMuonPoint) = LossVal
                  END IF
                END IF
              END DO
            END DO

            ! 2. Combine LFE + LFC into TotalFlavScatGain/Loss
            IF ( StageErr == 0 ) THEN
              DO iChiral = 1, 2
                TotalFlavScatGain(iE1,iE2,iChiral,iMuonPoint) = &
                  FlavorGain(iE1,iE2,iChiral,iFlav_LFE,iMuonPoint) + FlavorGain(iE1,iE2,iChiral,iFlav_LFC,iMuonPoint)
                TotalFlavScatLoss(iE1,iE2,iChiral,iMuonPoint) = &
                  FlavorLoss(iE1,iE2,iChiral,iFlav_LFE,iMuonPoint) + FlavorLoss(iE1,iE2,iChiral,iFlav_LFC,iMuonPoint)
              END DO
            END IF

            ! 3. IMD (standard or bounded muon normalization)
            IF ( StageErr == 0 .AND. EnableIMD ) THEN
              IF ( .NOT. BoundMuon(iX) ) THEN
                DO iChiral = 1, 2
                  IF ( StageErr /= 0 ) CYCLE
                  iS1   = iChiral
                  iS2   = 5 - iChiral
                  iES_1 = ( iS1 - 1 ) * nE_G + iE1
                  iES_2 = ( iS2 - 1 ) * nE_G + iE2
                  K_Val = FlavorKernelFwd_Work(iE1,iE2,3-iChiral,iFlav_IMD,iX)
                  IF ( K_Val == Zero ) THEN
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                    CYCLE
                  END IF
                  IF ( .NOT. ( K_Val >= Zero ) ) THEN
                    StageErr = 2
                    CYCLE
                  END IF
                  InputLoss  = K_Val * ( W2_Node(iES_1,iX) * wE2 )
                  EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
                  IF ( EventRatio >= TINY( One ) .AND. IsFiniteDP( EventRatio ) &
                       .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = InputLoss
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = InputLoss * EventRatio
                  ELSE
                    CALL ApplyDetailedBalancePair_Scalar &
                      ( .TRUE., .FALSE., EquilibriumIsZero(iES_1,iX), EquilibriumIsZero(iES_2,iX), &
                        Zero, InputLoss, Dnu_0_Node(iES_1,iX), Dnu_0_Node(iES_2,iX), &
                        OneMinusDnu_0(iES_1,iX), OneMinusDnu_0(iES_2,iX), GainVal, LossVal, StageErr )
                    IF ( StageErr == 0 ) THEN
                      FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = GainVal
                      FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = LossVal
                    END IF
                  END IF
                END DO
              ELSE IF ( kT(iX) <= Zero ) THEN
                StageErr = 1
              ELSE
                TargetMuE = MERGE( Mu_e(iX), Zero, ActiveMatter(1,iX) .AND. ( D_old(iX) / ( Gram / Centimeter**3 ) >= Eos_MinD ) )
                TargetMuM = MERGE( Mu_mu(iX), Zero, ActiveMatter(2,iX) )
                LogMaxDP  = LOG( HUGE( One ) )
                InvkT     = One / kT(iX)
                DO iChiral = 1, 2
                  IF ( StageErr /= 0 ) CYCLE
                  iS1          = iChiral
                  iS2          = 5 - iChiral
                  iES_1        = ( iS1 - 1 ) * nE_G + iE1
                  iES_2        = ( iS2 - 1 ) * nE_G + iE2
                  ChemicalDiff = MERGE( TargetMuE - TargetMuM, TargetMuM - TargetMuE, iChiral == 1 )
                  InputLoss    = FlavorKernelFwd_Work(iE1,iE2,3-iChiral,iFlav_IMD,iX) * ( W2_Node(iES_1,iX) * wE2 )
                  IF ( InputLoss == Zero ) THEN
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                    CYCLE
                  END IF
                  IF ( InputLoss < Zero ) THEN
                    StageErr = 4
                    CYCLE
                  END IF
                  IF ( Dnu_0_Node(iES_2,iX) <= Zero .OR. Dnu_0_Node(iES_1,iX) <= Zero ) THEN
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = InputLoss
                    CYCLE
                  END IF
                  LogPhysicalRatio = ( ChemicalDiff - Energy_G(iE2) ) * InvkT - Energy_G(iE1) * InvkT
                  IF ( OneMinusDnu_0(iES_1,iX) <= Zero .OR. OneMinusDnu_0(iES_2,iX) <= Zero ) THEN
                    LogGain = LOG( InputLoss ) + LogPhysicalRatio
                    IF ( LogGain > LogMaxDP ) THEN
                      StageErr = 4
                      CYCLE
                    END IF
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = EXP( LogGain )
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                    IF ( .NOT. IsFiniteDP( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) ) ) StageErr = 4
                    CYCLE
                  END IF
                  Dnu_0_Ratio_1    = Dnu_0_Node(iES_1,iX) / OneMinusDnu_0(iES_1,iX)
                  Dnu_0_Ratio_2    = Dnu_0_Node(iES_2,iX) / OneMinusDnu_0(iES_2,iX)
                  Dnu_0_RatioProd  = Dnu_0_Ratio_1 * Dnu_0_Ratio_2
                  LogDiscreteRatio = LogDnu_0_Ratio(iES_1,iX) + LogDnu_0_Ratio(iES_2,iX)
                  IF ( LogPhysicalRatio >= LogDiscreteRatio ) THEN
                    IF ( Dnu_0_RatioProd > Zero .AND. IsFiniteDP( Dnu_0_RatioProd ) ) THEN
                      GainCandidate = InputLoss * Dnu_0_RatioProd
                      IF ( IsFiniteDP( GainCandidate ) .AND. ( GainCandidate > Zero .OR. Dnu_0_RatioProd <= One ) ) THEN
                        FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = GainCandidate
                        FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = InputLoss
                        CYCLE
                      END IF
                    ELSE IF ( Dnu_0_RatioProd == Zero .AND. ( InputLoss <= One &
                              .OR. ( LogDiscreteRatio < DeepZeroRatioLogThreshold .AND. &
                                InputLoss < DeepZeroInputLossLimit ) ) ) THEN
                      FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                      FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = InputLoss
                      CYCLE
                    END IF
                  ELSE
                    DeltaLog = LogPhysicalRatio - LogDiscreteRatio
                    IF ( DeltaLog >= ExpUnderflowLogBound .AND. Dnu_0_RatioProd > Zero .AND. IsFiniteDP( Dnu_0_RatioProd ) ) THEN
                      LossCandidate = InputLoss * EXP( DeltaLog )
                      IF ( LossCandidate > Zero ) THEN
                        GainCandidate = LossCandidate * Dnu_0_RatioProd
                        IF ( IsFiniteDP( GainCandidate ) .AND. ( GainCandidate > Zero .OR. Dnu_0_RatioProd <= One ) ) THEN
                          FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = GainCandidate
                          FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = LossCandidate
                          CYCLE
                        END IF
                      END IF
                    END IF
                  END IF
                  LogLoss         = LOG( InputLoss )
                  LogGain         = LogLoss + LogPhysicalRatio
                  SelectedLogLoss = MIN( LogLoss, LogGain - LogDiscreteRatio )
                  SelectedLogGain = SelectedLogLoss + LogDiscreteRatio
                  IF ( MAX( SelectedLogGain, SelectedLogLoss ) > LogMaxDP ) THEN
                    StageErr = 4
                    CYCLE
                  END IF
                  IF ( SelectedLogGain < ExpZeroUnderflowLogBound ) THEN
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                  ELSE
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = EXP( SelectedLogGain )
                  END IF
                  IF ( SelectedLogLoss < ExpZeroUnderflowLogBound ) THEN
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = Zero
                  ELSE
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) = EXP( SelectedLogLoss )
                  END IF
                  IF ( .NOT. ( IsFiniteDP( FlavorGain(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) ) &
                               .AND. IsFiniteDP( FlavorLoss(iE1,iE2,iChiral,iFlav_IMD,iMuonPoint) ) ) ) THEN
                    StageErr = 4
                  END IF
                END DO
              END IF
            ELSE IF ( StageErr == 0 ) THEN
              FlavorGain(iE1,iE2,1,iFlav_IMD,iMuonPoint) = Zero
              FlavorLoss(iE1,iE2,1,iFlav_IMD,iMuonPoint) = Zero
              FlavorGain(iE1,iE2,2,iFlav_IMD,iMuonPoint) = Zero
              FlavorLoss(iE1,iE2,2,iFlav_IMD,iMuonPoint) = Zero
            END IF

            IF ( StageErr /= 0 .AND. EnergyPairError(iE1,iE2,iX) == 0 ) THEN
              EnergyPairError(iE1,iE2,iX) = StageErr
#if defined(THORNADO_OMP_OL)
              !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
              !$ACC ATOMIC UPDATE
#endif
              PairErrorCount(iX) = PairErrorCount(iX) + 1
            END IF
          END DO
        END DO
      END DO

      ! Cached per-(iChiral, iFlavor, iX) flavor exchange upper bound (2-step flat reduction:
      ! Step 1 over (iX, iFlavor, iChiral, iE2) with 32 stride-1 iE1 reads; Step 2 sums 32 rows)
      nPointFlavorRows = nEvalLoop * nFlavorChannels * 2 * nE_G
      nPointFlavors    = nEvalLoop * nFlavorChannels * 2
      IF ( dt > One ) THEN
        BndScale = HUGE( One ) / dt
      ELSE
        BndScale = HUGE( One )
      END IF
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iEvalIdx, iX, iFlavor, iChiral, iE2, iMuonPoint, FlavEnabled, iE1, &
      !$OMP          BndTerm, FlavorBoundLoc, nOverflow ) &
      !$OMP FIRSTPRIVATE( iX_Start, UseEvalCompact, nPointFlavorRows, nE_G, dt, BndScale )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iEvalIdx, iX, iFlavor, iChiral, iE2, iMuonPoint, FlavEnabled, iE1, &
      !$ACC          BndTerm, FlavorBoundLoc, nOverflow ) &
      !$ACC FIRSTPRIVATE( iX_Start, UseEvalCompact, nPointFlavorRows, nE_G, dt, BndScale )
#endif
      DO iPointFlavorRow = 1, nPointFlavorRows
        iE2      = MOD( iPointFlavorRow - 1, nE_G ) + 1
        iChiral  = MOD( ( iPointFlavorRow - 1 ) / nE_G, 2 ) + 1
        iFlavor  = MOD( ( iPointFlavorRow - 1 ) / ( 2 * nE_G ), nFlavorChannels ) + 1
        iEvalIdx = 1 + ( iPointFlavorRow - 1 ) / ( nFlavorChannels * 2 * nE_G )
        IF ( UseEvalCompact ) THEN
          iX = NeedEvalPoints(iEvalIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iEvalIdx - 1
        END IF
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        iMuonPoint     = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        FlavorBoundLoc = Zero
        nOverflow      = 0
        IF ( iFlavor == 1 ) THEN
          FlavEnabled = Enabled(iProc_LFE,iX)
        ELSE IF ( iFlavor == 2 ) THEN
          FlavEnabled = Enabled(iProc_LFC,iX)
        ELSE
          FlavEnabled = Enabled(iProc_IMD,iX)
        END IF
        IF ( FlavEnabled ) THEN
          DO iE1 = 1, nE_G
            BndTerm = MAX( FlavorGain(iE1,iE2,iChiral,iFlavor,iMuonPoint), &
                           FlavorLoss(iE1,iE2,iChiral,iFlavor,iMuonPoint) )
            IF ( BndTerm == Zero ) CYCLE
            IF ( BndTerm > BndScale ) THEN
              nOverflow = nOverflow + 1
            ELSE
              FlavorBoundLoc = FlavorBoundLoc + dt * BndTerm
            END IF
          END DO
        END IF
        FlavorRowBound(iE2,iChiral,iFlavor,iMuonPoint)    = FlavorBoundLoc
        FlavorRowOverflow(iE2,iChiral,iFlavor,iMuonPoint) = nOverflow
      END DO

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO &
      !$OMP PRIVATE( iEvalIdx, iX, iFlavor, iChiral, iMuonPoint, iE2, &
      !$OMP          FlavorBoundLoc, nOverflow, RowOverflow ) &
      !$OMP FIRSTPRIVATE( iX_Start, UseEvalCompact, nPointFlavors, nE_G )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( iEvalIdx, iX, iFlavor, iChiral, iMuonPoint, iE2, &
      !$ACC          FlavorBoundLoc, nOverflow, RowOverflow ) &
      !$ACC FIRSTPRIVATE( iX_Start, UseEvalCompact, nPointFlavors, nE_G )
#endif
      DO iPointFlavor = 1, nPointFlavors
        iEvalIdx = 1 + ( iPointFlavor - 1 ) / ( nFlavorChannels * 2 )
        iFlavor  = MOD( ( iPointFlavor - 1 ) / 2, nFlavorChannels ) + 1
        iChiral  = MOD( iPointFlavor - 1, 2 ) + 1
        IF ( UseEvalCompact ) THEN
          iX = NeedEvalPoints(iEvalIdx)
          IF ( iX <= 0 ) CYCLE
        ELSE
          iX = iX_Start + iEvalIdx - 1
        END IF
        IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
        iMuonPoint     = MERGE( iX, 1, Workspace_nMuonPoints > 1 )
        FlavorBoundLoc = Zero
        nOverflow      = 0
        DO iE2 = 1, nE_G
          FlavorBoundLoc = FlavorBoundLoc + FlavorRowBound(iE2,iChiral,iFlavor,iMuonPoint)
          nOverflow      = nOverflow + FlavorRowOverflow(iE2,iChiral,iFlavor,iMuonPoint)
        END DO
        RowOverflow = ( nOverflow > 0 )
        FlavorBound_Cached(iChiral,iFlavor,iMuonPoint)    = FlavorBoundLoc
        FlavorOverflow_Cached(iChiral,iFlavor,iMuonPoint) = RowOverflow
      END DO
    END IF

    ! =========================================================================
    ! Kernel 9: Parallel per-(iX, iS, iE1) muon 2D EmAb combine, bounded EmAb
    !           normalization, and general NES/NMS diagonal Sigma
    ! =========================================================================
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iX, iES, iDiagnosticPoint, StageErr, iChiral, MuNu, InvkT, Chirality, &
    !$OMP          InputValue, Argument, ScaledChi, LogMaxDP, LogChi, &
    !$OMP          LogAbsorptionBound, LogEmissionBound, SelectedLogChi ) &
    !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nS, nE_G, CollectProcessSources, RunMuonEmAb2D_Loc )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( iX, iES, iDiagnosticPoint, StageErr, iChiral, MuNu, InvkT, Chirality, &
    !$ACC          InputValue, Argument, ScaledChi, LogMaxDP, LogChi, &
    !$ACC          LogAbsorptionBound, LogEmissionBound, SelectedLogChi ) &
    !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nS, nE_G, CollectProcessSources, RunMuonEmAb2D_Loc )
#endif
    DO iEvalIdx = 1, nEvalLoop
      DO iS = 1, nS
        DO iE1 = 1, nE_G
          IF ( UseEvalCompact ) THEN
            iX = NeedEvalPoints(iEvalIdx)
            IF ( iX <= 0 ) CYCLE
          ELSE
            iX = iX_Start + iEvalIdx - 1
          END IF
          IF ( NeedEval(iX) /= 1 .OR. StageError(iX) /= 0 ) CYCLE
          iES              = ( iS - 1 ) * nE_G + iE1
          iDiagnosticPoint = MERGE( iX, 1, HasDiagnostics )
          StageErr         = 0

          ! Combine per-reaction 2D muon absorption into Chi_Muon (unbounded) and Chi
          IF ( StageErr == 0 .AND. EmAbECIso(2,iX) .AND. nS >= 4 .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
            iChiral = iS - 2
            IF ( RunMuonEmAb2D_Loc .AND. .NOT. ReuseMuon(iX) ) THEN
              IF ( EnergyNodeError(1,iE1,iX) /= 0 .OR. EnergyNodeError(2,iE1,iX) /= 0 &
                   .OR. EnergyNodeError(3,iE1,iX) /= 0 ) THEN
                StageErr = MAX( EnergyNodeError(1,iE1,iX), EnergyNodeError(2,iE1,iX), EnergyNodeError(3,iE1,iX) )
              ELSE
                MuNu       = Mu_mu(iX) - ( Mu_n(iX) - Mu_p(iX) )
                InvkT      = One / kT(iX)
                Chirality  = MERGE( One, -One, iChiral == 1 )
                InputValue = MERGE( MuonAbs2D_Work(1,iE1,iX), &
                                    MuonAbs2D_Work(2,iE1,iX) + MuonAbs2D_Work(3,iE1,iX), iChiral == 1 )
                Argument   = ( Chirality * MuNu - Energy_G(iE1) ) * InvkT
                IF ( .NOT. FermiScalingInRange( InputValue, Argument ) ) THEN
                  StageErr = 4
                ELSE
                  ScaledChi = DivideByFermiDirac( InputValue, Argument )
                  IF ( ScaledChi > HUGE( One ) * Centimeter ) THEN
                    StageErr = 4
                  ELSE
                    Chi_Muon(iE1,iChiral,iX) = ScaledChi / Centimeter
                  END IF
                END IF
              END IF
            END IF
            IF ( StageErr == 0 ) Chi(iES,iX) = Chi_Muon(iE1,iChiral,iX)
          END IF

          ! Add general NES and NMS diagonal angular opacities
          IF ( StageErr == 0 .AND. Enabled(iProc_NES,iX) .AND. UseGeneralNES_Op ) THEN
            IF ( CollectProcessSources ) OpacityByProcess(iES,iC_NES,iDiagnosticPoint) = LeptonDiagKernel_Work(iE1,iS,1,iX)
            Sigma(iES,iX) = Sigma(iES,iX) + LeptonDiagKernel_Work(iE1,iS,1,iX)
          END IF
          IF ( StageErr == 0 .AND. Enabled(iProc_NMS,iX) ) THEN
            IF ( CollectProcessSources ) OpacityByProcess(iES,iC_NMS,iDiagnosticPoint) = LeptonDiagKernel_Work(iE1,iS,2,iX)
            Sigma(iES,iX) = Sigma(iES,iX) + LeptonDiagKernel_Work(iE1,iS,2,iX)
          END IF

          ! Bounded muon EmAb normalization on Chi(iES,iX) (Chi_Muon keeps unbounded opacity)
          IF ( StageErr == 0 .AND. BoundMuon(iX) .AND. nS >= 4 .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
            IF ( Chi(iES,iX) /= Zero ) THEN
              IF ( Chi(iES,iX) < Zero .OR. Dnu_0_Node(iES,iX) < Zero .OR. OneMinusDnu_0(iES,iX) < Zero ) THEN
                StageErr = 4
              ELSE
                LogMaxDP = LOG( HUGE( One ) )
                LogChi   = LOG( Chi(iES,iX) )
                IF ( OneMinusDnu_0(iES,iX) > Zero ) THEN
                  LogAbsorptionBound = LogChi + Log_OneMinusF0(iES,iX) - LOG( OneMinusDnu_0(iES,iX) )
                  IF ( Dnu_0_Node(iES,iX) > Zero ) THEN
                    LogEmissionBound = LogChi + Log_F0(iES,iX) - LOG( Dnu_0_Node(iES,iX) )
                    SelectedLogChi   = MIN( LogEmissionBound, LogAbsorptionBound )
                  ELSE
                    SelectedLogChi   = LogAbsorptionBound
                  END IF
                ELSE IF ( Dnu_0_Node(iES,iX) > Zero ) THEN
                  SelectedLogChi = LogChi + Log_F0(iES,iX) - LOG( Dnu_0_Node(iES,iX) )
                ELSE
                  StageErr = 4
                END IF
                IF ( StageErr == 0 ) THEN
                  IF ( SelectedLogChi > LogMaxDP ) THEN
                    StageErr = 4
                  ELSE IF ( SelectedLogChi < ExpZeroUnderflowLogBound ) THEN
                    Chi(iES,iX) = Zero
                  ELSE
                    Chi(iES,iX) = EXP( SelectedLogChi )
                    IF ( .NOT. IsFiniteDP( Chi(iES,iX) ) ) StageErr = 4
                  END IF
                END IF
              END IF
            END IF
          END IF

          IF ( StageErr /= 0 ) THEN
            NodeError(iES,iX) = StageErr
#if defined(THORNADO_OMP_OL)
            !$OMP ATOMIC UPDATE
#elif defined(THORNADO_OACC)
            !$ACC ATOMIC UPDATE
#endif
            NodeErrorCount(iX) = NodeErrorCount(iX) + 1
          END IF
        END DO
      END DO
    END DO

    ! =========================================================================
    ! Kernel 10: Per-point error reduction (only scans pair/node errors when needed)
    ! =========================================================================
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeamsPt) &
    !$OMP DIST_SCHEDULE(STATIC, nChunkPt) &
    !$OMP PRIVATE( iX, ErrReduce, iE1, iE3, iES ) &
    !$OMP FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nS, nES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( iX, ErrReduce, iE1, iE3, iES ) &
    !$ACC FIRSTPRIVATE( iX_Start, nEvalLoop, UseEvalCompact, nE_G, nS, nES )
#endif
    DO iEvalIdx = 1, nEvalLoop
      IF ( UseEvalCompact ) THEN
        iX = NeedEvalPoints(iEvalIdx)
        IF ( iX <= 0 ) CYCLE
      ELSE
        iX = iX_Start + iEvalIdx - 1
      END IF
      IF ( NeedEval(iX) /= 1 ) CYCLE
      IF ( PairErrorCount(iX) > 0 ) THEN
        ErrReduce = 0
        DO iE3 = 1, nE_G
          DO iE1 = 1, nE_G
            IF ( EnergyPairError(iE1,iE3,iX) /= 0 ) THEN
              ErrReduce                   = MAX( ErrReduce, EnergyPairError(iE1,iE3,iX) )
              EnergyPairError(iE1,iE3,iX) = 0
            END IF
          END DO
        END DO
        PairErrorCount(iX) = 0
        IF ( StageError(iX) == 0 .AND. ErrReduce /= 0 ) StageError(iX) = ErrReduce
      END IF

      IF ( NodeErrorCount(iX) /= 0 ) THEN
        ErrReduce = 0
        DO iES = 1, nES
          IF ( NodeError(iES,iX) /= 0 ) THEN
            ErrReduce         = MAX( ErrReduce, NodeError(iES,iX) )
            NodeError(iES,iX) = 0
          END IF
        END DO
        IF ( StageError(iX) == 0 ) StageError(iX) = MAX( 1, ErrReduce )
        NodeErrorCount(iX) = 0
      END IF

      IF ( StageError(iX) == 0 .AND. BoundMuon(iX) .AND. nS >= 4 .AND. kT(iX) <= Zero ) THEN
        StageError(iX) = 1
      END IF

      IF ( StageError(iX) /= 0 ) THEN
        StatusCode(iX)  = StageError(iX)
        StageCode(iX)   = iStage_EvalCoefficients
        ReasonCode(iX)  = iReason_CoefficientsFailed
        PointStatus(iX) = -1
      ELSE
        PreserveIMDProduction(iX) = BoundMuon(iX)
        HasAnyScat(iX)      = Enabled(iProc_NNS,iX) .OR. Enabled(iProc_NES,iX) .OR. Enabled(iProc_NMS,iX)
        HasAnyPair(iX)      = Enabled(iProc_Pair,iX) .OR. Enabled(iProc_NuPair,iX) .OR. Enabled(iProc_Brem,iX)
        HasAnyFlavScat(iX)  = ( nS >= 4 ) .AND. ( Enabled(iProc_LFE,iX) .OR. Enabled(iProc_LFC,iX) )
        HasCombinedReactions(iX)     = .TRUE.
        RatesReady(iX)      = .TRUE.
        ActualCoeffs(iX)    = .TRUE.
        ValuesReady(iX)     = .TRUE.
        LastCoeffT(iX)      = T(iX)
        LastCoeffYe(iX)     = Ye(iX)
        LastCoeffYm(iX)     = Ym(iX)
        LastCoeffYp(iX)     = Ye(iX) + Ym(iX)
        LastCoeffMu_mu(iX)  = Mu_mu(iX)
        LastHaveMu_mu(iX)   = HaveMu_mu(iX)
        HaveCoeffState(iX)  = .TRUE.
      END IF
    END DO
  END SUBROUTINE ComputeCollisionOpacities_Range

END MODULE TwoMoment_BalancedOpacitiesModule_OrderV
