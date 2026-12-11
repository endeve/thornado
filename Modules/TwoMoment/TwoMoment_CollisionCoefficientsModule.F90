MODULE TwoMoment_CollisionCoefficientsModule

  ! Balanced-solver opacity and equilibrium coefficient adapter (design sec:processmap,
  ! sec:couplednative, sec:normalizationpilot). Evaluates value-only limited Fermi-Dirac
  ! equilibrium targets and structured collision rates (Chi, Sigma, ScatGain/Loss,
  ! PairGain/Loss, FlavorGain/Loss) using existing WeakLib and Thornado EOS/opacity
  ! routines with standard Thornado fluid arguments (D, T, Ye, Ym, V).
  !
  ! Plain Thornado-style Fortran: stage-shared energy/coupling arrays and per-point
  ! opacity scratch are allocated and mapped to GPU once at initialization. Zero
  ! derived-type workspaces, zero POINTER descriptors, and zero CHARACTER strings
  ! inside GPU-callable routines.

  USE KindModule, ONLY: &
    DP, Pi
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: &
    INT64
  USE ArrayUtilitiesModule, ONLY: &
    IsFiniteDP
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
    ComputeNuclearCaptureSpectrum, EC_nE, &
    FermiDirac_Scalar, DivideByFermiDirac, FermiScalingInRange, &
    GetCollisionKernelScale, ComputeEmAbIsoTables, &
    EmAb_Muon_Method, MuonCCCorrections, MuonCC_QuadratureNodes, &
    MuonCC_QuadratureWeights, nE_Muon_2D, ComputeAlignedOpacityTable, &
    LocateAlignedOpacityCell, EvaluateAlignedOpacityEntry, &
    NNS_Xi_Nu_N, NNS_Xi_Nu_P, NNS_Xi_NuBar_N, NNS_Xi_NuBar_P
  USE NeutrinoOpacitiesComputationModule, ONLY: &
    DiscreteScatteringBalance
  USE wlChargedLeptonScatteringTableModule, ONLY: &
    InterpolateElectronScatteringTable_Point, InterpolateMuonScatteringTable_Point, &
    LocateChargedLeptonScatteringCell_Point, InterpolateChargedLeptonScatteringTable_Pair
  USE wlLeptonicOpacityTableModule, ONLY: &
    LookupMixedLeptonKernelGrid
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: &
    CalculateGeneralLeptonKernels_L0, &
    CalculateGeneralLeptonKernelPair_L0, &
    CalculateGeneralLeptonScatIMDPair_L0, &
    CalculateGeneralLeptonLFELFCPair_L0, &
    CalculateReverseFlavorKernelPair_L0
  USE wlEosConstantsModule, ONLY: &
    mmu
  USE wlSemiLeptonicOpacityModule2D, ONLY: &
    AmpCoeffsType, Calc_AmpCoeffs, OpacityCC2D_Reactions, OpacityCC2D_SingleReaction
  USE DiscreteEquilibriumModule, ONLY: &
    LimitEquilibriumValues
  USE wlOpacityFieldsModule, ONLY: &
    iNeutron_NNS, iProton_NNS
  USE wlNeutralCurrentCorrectionsModule, ONLY: &
    ComputeNCManyBodyCorrection
  USE TwoMoment_BalancedCollisionModule_OrderV, ONLY: &
    BalanceEmissionCoefficient, BalanceReactionPair, CombineCollisionRates, &
    nMaxEnergySpeciesNodes, &
    iC_Iso, iC_NNS, iC_NES, iC_NMS, nC, &
    iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, nCollisionProcesses, &
    iScat_NNS, iScat_NES, iScat_NMS, nScatProcesses, &
    iPair_Pair, iPair_NuPair, iPair_Brem, nPairProcesses, &
    iFlav_LFE, iFlav_LFC, iFlav_IMD, nFlavProcesses, &
    iStage_None, iStage_EOSRecovery, iStage_EvalCoefficients, &
    iReason_OK, iReason_InvalidInput, iReason_EOSRecovery, iReason_OutOfDomain, &
    iReason_Dnu0Failed, iReason_CoefficientsFailed

  IMPLICIT NONE
  PRIVATE

  ! Physical unit conversion (fm^3 / cm^3) for NNS many-body baryon number density.
  REAL(DP), PARAMETER :: CubicFemtometerPerCubicCentimeter = 1.0e-39_DP
  ! Conservative IEEE DP underflow guard for EXP(DeltaLog) in BoundMuonCollisionCoefficients (LOG(TINY) ~ -708.4).
  REAL(DP), PARAMETER :: ExpUnderflowLogBound              = -700.0_DP
  ! Number of per-point 2D aligned opacity table cells cached for parallel per-pair lookup:
  ! 1=NNS neutron, 2=NNS proton, 3=legacy NES, 4=Pair, 5=NuPair, 6=Brem pp, 7=Brem nn, 8=Brem np.
  INTEGER,  PARAMETER :: nAlignedTableCells                = 8

  ! Stage-shared energy grid, DG limiter operators, and coupling configuration
  ! (allocated and mapped once; read-only inside GPU kernels).
  LOGICAL :: CoeffInitialized = .FALSE.
  INTEGER :: nE_G_Coeff = 0, nSpecies_Coeff = 0, nDOFE_Mod = 0, nE_Mod = 0
  INTEGER :: nFaces_Mod = 0, nX_P_Coeff = 0, nECFine_Mod = 1, nUpperPairs_Mod = 0
  INTEGER :: nMuonPts_Mod = 0, nLeptonScatPts_Mod = 0, nChargedTablePts_Mod = 0
  LOGICAL :: UseGeneralNES_Mod = .FALSE.
  LOGICAL :: UseLeptonTables_Mod(5) = .FALSE.
  LOGICAL :: NNSWeakMagnetism_Mod = .FALSE.
  LOGICAL :: NNSManyBody_Mod = .FALSE.

  INTEGER,  ALLOCATABLE :: EnergyCell_Mod(:), IsoEnergyCell_Mod(:), UpperPairE1(:), UpperPairE3(:)
  REAL(DP), ALLOCATABLE :: Energy_G(:), EnergyMeV_G(:), EnergyFrac_G(:), IsoEnergyFrac_G(:)
  REAL(DP), ALLOCATABLE :: EnergyDG_Mod(:,:), QuadWeights_Mod(:), Reconstruct_Mod(:,:)
  REAL(DP), ALLOCATABLE :: ElementWidthsMeV_Mod(:), OpacityWeights_Mod(:)
  REAL(DP), ALLOCATABLE :: Couplings_Mod(:,:), NuPairCouplings_Mod(:,:)

  ! Per-point opacity scratch arrays (iX = spatial node on GPU, thread id on CPU).
  REAL(DP), ALLOCATABLE :: Dnu_0_2D(:,:,:), OneMinusDnu_0_2D(:,:,:), ElementMeans_2D(:,:,:)
  REAL(DP), ALLOCATABLE :: Chi_Electron(:,:,:), Chi_Muon(:,:,:), MuonAbs2D_Tmp(:,:,:)
  REAL(DP), ALLOCATABLE :: Phi_Iso(:,:,:,:), Chi_EC(:,:), CaptureFine(:,:)
  REAL(DP), ALLOCATABLE :: Kernel_Tmp(:,:,:,:), NNS_Kernel_Tmp(:,:,:)
  REAL(DP), ALLOCATABLE :: ChargedLepton_Tmp(:,:,:,:)
  REAL(DP), ALLOCATABLE :: LeptonScat_Tmp(:,:,:,:,:), Flavor_Tmp(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: FlavorRev_Tmp(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: LeptonDiag_Tmp(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Dnu_0_Ratio(:,:), InvDnu_0_Ratio(:,:), LogDnu_0_Ratio(:,:)
  REAL(DP), ALLOCATABLE :: Muon_MassN(:), Muon_MassP(:)
  REAL(DP), ALLOCATABLE :: Muon_UN(:), Muon_UP(:)
  TYPE(AmpCoeffsType), ALLOCATABLE :: Muon_Coeffs1(:), Muon_Coeffs23(:)
  INTEGER,  ALLOCATABLE :: AlignedPrimary(:,:,:)
  REAL(DP), ALLOCATABLE :: AlignedFraction(:,:,:), NNS_Response(:)
  LOGICAL,  ALLOCATABLE :: NuPair_Swap(:), Brem_ChannelActive(:,:)
  INTEGER,  ALLOCATABLE :: ChargedCellIT(:,:), ChargedCellIH(:,:), ChargedCellSwap(:,:)
  REAL(DP), ALLOCATABLE :: ChargedCellW(:,:,:)
  LOGICAL,  ALLOCATABLE :: ChargedCellActive(:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( CoeffInitialized, nE_G_Coeff, nSpecies_Coeff, nDOFE_Mod, nE_Mod, &
  !$OMP   nFaces_Mod, nX_P_Coeff, nECFine_Mod, nUpperPairs_Mod, &
  !$OMP   nMuonPts_Mod, nLeptonScatPts_Mod, nChargedTablePts_Mod, &
  !$OMP   UseGeneralNES_Mod, UseLeptonTables_Mod, &
  !$OMP   NNSWeakMagnetism_Mod, NNSManyBody_Mod, &
  !$OMP   EnergyCell_Mod, IsoEnergyCell_Mod, UpperPairE1, UpperPairE3, &
  !$OMP   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
  !$OMP   EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
  !$OMP   ElementWidthsMeV_Mod, OpacityWeights_Mod, &
  !$OMP   Couplings_Mod, NuPairCouplings_Mod, &
  !$OMP   Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, &
  !$OMP   Chi_Electron, Chi_Muon, MuonAbs2D_Tmp, Phi_Iso, &
  !$OMP   Chi_EC, CaptureFine, &
  !$OMP   Kernel_Tmp, NNS_Kernel_Tmp, &
  !$OMP   ChargedLepton_Tmp, LeptonScat_Tmp, Flavor_Tmp, FlavorRev_Tmp, &
  !$OMP   LeptonDiag_Tmp, Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
  !$OMP   Muon_MassN, Muon_MassP, Muon_UN, Muon_UP, &
  !$OMP   Muon_Coeffs1, Muon_Coeffs23, &
  !$OMP   AlignedPrimary, AlignedFraction, NNS_Response, NuPair_Swap, Brem_ChannelActive, &
  !$OMP   ChargedCellIT, ChargedCellIH, ChargedCellSwap, ChargedCellW, ChargedCellActive )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( CoeffInitialized, nE_G_Coeff, nSpecies_Coeff, nDOFE_Mod, nE_Mod, &
  !$ACC   nFaces_Mod, nX_P_Coeff, nECFine_Mod, nUpperPairs_Mod, &
  !$ACC   nMuonPts_Mod, nLeptonScatPts_Mod, nChargedTablePts_Mod, &
  !$ACC   UseGeneralNES_Mod, UseLeptonTables_Mod, &
  !$ACC   NNSWeakMagnetism_Mod, NNSManyBody_Mod, &
  !$ACC   EnergyCell_Mod, IsoEnergyCell_Mod, UpperPairE1, UpperPairE3, &
  !$ACC   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
  !$ACC   EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
  !$ACC   ElementWidthsMeV_Mod, OpacityWeights_Mod, &
  !$ACC   Couplings_Mod, NuPairCouplings_Mod, &
  !$ACC   Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, &
  !$ACC   Chi_Electron, Chi_Muon, MuonAbs2D_Tmp, Phi_Iso, &
  !$ACC   Chi_EC, CaptureFine, &
  !$ACC   Kernel_Tmp, NNS_Kernel_Tmp, &
  !$ACC   ChargedLepton_Tmp, LeptonScat_Tmp, Flavor_Tmp, FlavorRev_Tmp, &
  !$ACC   LeptonDiag_Tmp, Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
  !$ACC   Muon_MassN, Muon_MassP, Muon_UN, Muon_UP, &
  !$ACC   Muon_Coeffs1, Muon_Coeffs23, &
  !$ACC   AlignedPrimary, AlignedFraction, NNS_Response, NuPair_Swap, Brem_ChannelActive, &
  !$ACC   ChargedCellIT, ChargedCellIH, ChargedCellSwap, ChargedCellW, ChargedCellActive )
#endif

  PUBLIC :: InitializeCollisionCoefficients, FinalizeCollisionCoefficients
  PUBLIC :: EstimateCollisionCoefficientsBytesPerPoint
  PUBLIC :: GetAcceptedEmAbChi
  PUBLIC :: ComputeEquilibriumAndPotentials_Point
  PUBLIC :: ComputeEmAbECIsoOpacities_Point
  PUBLIC :: ZeroCollisionMatrix_Pair
  PUBLIC :: PrepareConventionalRates_Point
  PUBLIC :: ComputeEquilibriumRatios_Node
  PUBLIC :: EvaluateConventionalScat_UpperPair
  PUBLIC :: EvaluateConventionalPair_Pair
  PUBLIC :: ComputeScatteringAndPairRates_Point
  PUBLIC :: ComputeLeptonicTableKernels_Point
  PUBLIC :: PrepareLeptonicTableCells_Point
  PUBLIC :: EvaluateLeptonicTableScat_UpperPair
  PUBLIC :: ComputeLeptonicDirectKernels_Pair
  PUBLIC :: ComputeLeptonicDirectScatIMD_UpperPair
  PUBLIC :: ComputeLeptonicDirectLFELFC_Pair
  PUBLIC :: ComputeLeptonicDirectKernels_Point
  PUBLIC :: PrepareMuonEmAb2D_Point
  PUBLIC :: ComputeMuonEmAb2DOpacity_Node
  PUBLIC :: ComputeMuonEmAb2DReaction_Node
  PUBLIC :: CombineMuonEmAb2D_Point
  PUBLIC :: AssembleLeptonScat_UpperPair
  PUBLIC :: AssembleFlavorRates_Pair
  PUBLIC :: FinalizeNodeOpacities_Node
  PUBLIC :: AssembleCollisionRates_Point

CONTAINS



  INTEGER(INT64) FUNCTION EstimateCollisionCoefficientsBytesPerPoint &
    ( nE_G, nSpecies, nE, GeneralNES, UseLeptonTables )
    ! Exact per-point device/host scratch footprint (bytes) of module arrays for
    ! GPU pool sizing without hardcoded batch-count limits.
    INTEGER, INTENT(in) :: nE_G, nSpecies, nE
    LOGICAL, INTENT(in) :: GeneralNES, UseLeptonTables(5)

    INTEGER(INT64) :: nE64, nS64, nE2, nECFine64, RealCount

    nE64      = INT( MAX( 1, nE_G ), INT64 )
    nS64      = INT( MAX( 2, nSpecies ), INT64 )
    nE2       = nE64 * nE64
    nECFine64 = INT( MAX( 1, EC_nE ), INT64 )

    ! Always-allocated per-point arrays:
    ! Dnu_0_2D + OneMinusDnu_0_2D (2*nE_G), ElementMeans_2D (nE*nS), Chi_Electron (2*nE_G),
    ! Phi_Iso (4*nE_G), Chi_EC (nE_G), CaptureFine (nECFine), Kernel_Tmp (2*nE^2),
    ! NNS_Kernel_Tmp (nE^2), Dnu_0_Ratio + InvDnu_0_Ratio (2*nE_G*nS).
    RealCount = 9_INT64 * nE64 + 2_INT64 * nE64 * nS64 + INT( MAX( 1, nE ), INT64 ) * nS64 + nECFine64 + 3_INT64 * nE2
    IF ( ANY( UseLeptonTables(1:2) ) ) RealCount = RealCount + 4_INT64 * nE2
    IF ( GeneralNES .OR. nSpecies >= 4 ) RealCount = RealCount + 2_INT64 * nE2 * nS64 + 2_INT64 * nE64 * nS64
    IF ( nSpecies >= 4 ) RealCount = RealCount + 5_INT64 * nE64 + nE64 * nS64 + 10_INT64 * nE2 + 64_INT64
    EstimateCollisionCoefficientsBytesPerPoint = 8_INT64 * RealCount + 256_INT64
  END FUNCTION EstimateCollisionCoefficientsBytesPerPoint


  SUBROUTINE InitializeCollisionCoefficients &
    ( nE_G, nSpecies, nDOFE, nE, nFaces, nX_P, &
      EnergyDG, QuadWeights, Reconstruction, OpacityWeights, &
      Couplings, NuPairCouplings, GeneralNES, UseLeptonTables, &
      NNSWeakMagnetism, NNSManyBody, EnergyCell, EnergyFraction, &
      ElementWidthsMeV, Error, IsoEnergyCell_Option, IsoEnergyFraction_Option )
    ! Allocate and GPU-map stage-shared energy/coupling arrays and per-point
    ! opacity scratch once. Subsequent calls with matching dimensions refresh
    ! stage-shared inputs in-place without reallocating.
    ! EnergyCell/EnergyFraction index LogEs_EmAb_T; optional
    ! IsoEnergyCell_Option/IsoEnergyFraction_Option index LogEs_Iso_T and
    ! default to EnergyCell/EnergyFraction when omitted.
    INTEGER,  INTENT(in)  :: nE_G, nSpecies, nDOFE, nE, nFaces, nX_P
    INTEGER,  INTENT(in)  :: EnergyCell(nE_G)
    REAL(DP), INTENT(in)  :: EnergyDG(nDOFE,nE), QuadWeights(nDOFE), Reconstruction(nFaces,nDOFE)
    REAL(DP), INTENT(in)  :: OpacityWeights(nE_G), Couplings(2,nSpecies), NuPairCouplings(2,nSpecies)
    REAL(DP), INTENT(in)  :: EnergyFraction(nE_G), ElementWidthsMeV(nE)
    LOGICAL,  INTENT(in)  :: GeneralNES, UseLeptonTables(5), NNSWeakMagnetism, NNSManyBody
    INTEGER,  INTENT(out) :: Error
    INTEGER,  INTENT(in), OPTIONAL :: IsoEnergyCell_Option(nE_G)
    REAL(DP), INTENT(in), OPTIONAL :: IsoEnergyFraction_Option(nE_G)

    INTEGER :: nECFine, nUpperPairs, nMuonPoints, nLeptonScatPoints, nChargedTablePoints
    INTEGER :: iStat, iE, iNodeE, iN_E, iE1, iE3, iPair
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nE_G < 1 .OR. nDOFE < 1 .OR. nE < 1 .OR. nFaces < nDOFE .OR. nX_P < 1 ) RETURN
    IF ( nE_G /= nDOFE * nE ) RETURN
    IF ( nSpecies < 2 .OR. nSpecies > 6 .OR. MOD(nSpecies, 2) /= 0 ) RETURN
    IF ( ANY(OpacityWeights <= 0.0_DP) .OR. ANY(Couplings < 0.0_DP) .OR. ANY(NuPairCouplings < 0.0_DP) ) RETURN
    IF ( ANY(ElementWidthsMeV <= 0.0_DP) .OR. ANY(QuadWeights <= 0.0_DP) ) RETURN

    nECFine             = MAX( 1, EC_nE )
    nUpperPairs         = ( nE_G * ( nE_G + 1 ) ) / 2
    nMuonPoints         = MERGE( nX_P, 1, nSpecies >= 4 )
    nLeptonScatPoints   = MERGE( nX_P, 1, GeneralNES .OR. nSpecies >= 4 )
    nChargedTablePoints = MERGE( nX_P, 1, ANY(UseLeptonTables(1:2)) )
    NeedAlloc = .NOT. CoeffInitialized &
      .OR. nE_G_Coeff /= nE_G .OR. nSpecies_Coeff /= nSpecies .OR. nDOFE_Mod /= nDOFE &
      .OR. nE_Mod /= nE .OR. nFaces_Mod /= nFaces &
      .OR. nX_P_Coeff < nX_P .OR. nECFine_Mod /= nECFine &
      .OR. nMuonPts_Mod < nMuonPoints &
      .OR. nLeptonScatPts_Mod < nLeptonScatPoints &
      .OR. nChargedTablePts_Mod < nChargedTablePoints

    IF ( NeedAlloc ) THEN
      CALL FinalizeCollisionCoefficients()
      Error = 5
      ALLOCATE( EnergyCell_Mod(nE_G), IsoEnergyCell_Mod(nE_G), &
                UpperPairE1(nUpperPairs), UpperPairE3(nUpperPairs), &
                Energy_G(nE_G), EnergyMeV_G(nE_G), EnergyFrac_G(nE_G), IsoEnergyFrac_G(nE_G), &
                EnergyDG_Mod(nDOFE,nE), QuadWeights_Mod(nDOFE), Reconstruct_Mod(nFaces,nDOFE), &
                ElementWidthsMeV_Mod(nE), OpacityWeights_Mod(nE_G), &
                Couplings_Mod(2,nSpecies), NuPairCouplings_Mod(2,nSpecies), &
                Dnu_0_2D(nDOFE,nE,nX_P), OneMinusDnu_0_2D(nDOFE,nE,nX_P), &
                ElementMeans_2D(nE,nSpecies,nX_P), &
                Chi_Electron(nE_G,2,nX_P), Chi_Muon(nE_G,2,nMuonPoints), &
                MuonAbs2D_Tmp(3,nE_G,nMuonPoints), &
                Phi_Iso(nE_G,2,2,nX_P), Chi_EC(nE_G,nX_P), &
                CaptureFine(nECFine,nX_P), &
                Kernel_Tmp(nE_G,nE_G,2,nX_P), NNS_Kernel_Tmp(nE_G,nE_G,nX_P), &
                ChargedLepton_Tmp(nE_G,nE_G,4,nChargedTablePoints), &
                LeptonScat_Tmp(nE_G,nE_G,nSpecies,2,nLeptonScatPoints), &
                Flavor_Tmp(nE_G,nE_G,2,3,nMuonPoints), &
                FlavorRev_Tmp(nE_G,nE_G,2,2,nMuonPoints), &
                LeptonDiag_Tmp(nE_G,nSpecies,2,nLeptonScatPoints), &
                Dnu_0_Ratio(nE_G*nSpecies,nX_P), InvDnu_0_Ratio(nE_G*nSpecies,nX_P), &
                LogDnu_0_Ratio(nE_G*nSpecies,nMuonPoints), &
                Muon_MassN(nMuonPoints), Muon_MassP(nMuonPoints), &
                Muon_UN(nMuonPoints), Muon_UP(nMuonPoints), &
                Muon_Coeffs1(nMuonPoints), Muon_Coeffs23(nMuonPoints), &
                AlignedPrimary(2,nAlignedTableCells,nX_P), &
                AlignedFraction(2,nAlignedTableCells,nX_P), &
                NNS_Response(nX_P), NuPair_Swap(nX_P), Brem_ChannelActive(3,nX_P), &
                ChargedCellIT(2,nChargedTablePoints), ChargedCellIH(2,nChargedTablePoints), &
                ChargedCellSwap(2,nChargedTablePoints), ChargedCellW(6,2,nChargedTablePoints), &
                ChargedCellActive(2,nX_P), &
                STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionCoefficients()
        RETURN
      END IF
      nE_G_Coeff             = nE_G
      nSpecies_Coeff         = nSpecies
      nDOFE_Mod            = nDOFE
      nE_Mod               = nE
      nFaces_Mod           = nFaces
      nX_P_Coeff             = nX_P
      nECFine_Mod          = nECFine
      nUpperPairs_Mod      = nUpperPairs
      nMuonPts_Mod         = nMuonPoints
      nLeptonScatPts_Mod   = nLeptonScatPoints
      nChargedTablePts_Mod = nChargedTablePoints
      iPair = 0
      DO iE3 = 1, nE_G
        DO iE1 = iE3, nE_G
          iPair              = iPair + 1
          UpperPairE1(iPair) = iE1
          UpperPairE3(iPair) = iE3
        END DO
      END DO
    END IF

    UseGeneralNES_Mod    = GeneralNES
    UseLeptonTables_Mod  = UseLeptonTables
    NNSWeakMagnetism_Mod = NNSWeakMagnetism
    NNSManyBody_Mod      = NNSManyBody
    EnergyCell_Mod       = EnergyCell
    EnergyFrac_G         = EnergyFraction
    IF ( PRESENT( IsoEnergyCell_Option ) ) THEN
      IsoEnergyCell_Mod  = IsoEnergyCell_Option
    ELSE
      IsoEnergyCell_Mod  = EnergyCell
    END IF
    IF ( PRESENT( IsoEnergyFraction_Option ) ) THEN
      IsoEnergyFrac_G    = IsoEnergyFraction_Option
    ELSE
      IsoEnergyFrac_G    = EnergyFraction
    END IF
    EnergyDG_Mod         = EnergyDG
    QuadWeights_Mod      = QuadWeights
    Reconstruct_Mod      = Reconstruction
    ElementWidthsMeV_Mod = ElementWidthsMeV
    OpacityWeights_Mod   = OpacityWeights
    Couplings_Mod        = Couplings
    NuPairCouplings_Mod  = NuPairCouplings

    DO iE = 1, nE
      DO iNodeE = 1, nDOFE
        iN_E              = (iE - 1) * nDOFE + iNodeE
        Energy_G(iN_E)    = EnergyDG(iNodeE,iE)
        EnergyMeV_G(iN_E) = EnergyDG(iNodeE,iE) / MeV
      END DO
    END DO

    IF ( .NOT. ALL(IsFiniteDP(Energy_G)) .OR. ANY(Energy_G <= 0.0_DP) ) THEN
      Error = 1
      RETURN
    END IF

    CoeffInitialized = .TRUE.

    IF ( NeedAlloc ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO &
      !$OMP ( CoeffInitialized, nE_G_Coeff, nSpecies_Coeff, nDOFE_Mod, nE_Mod, &
      !$OMP   nFaces_Mod, nX_P_Coeff, nECFine_Mod, nUpperPairs_Mod, &
      !$OMP   nMuonPts_Mod, nLeptonScatPts_Mod, nChargedTablePts_Mod, &
      !$OMP   UseGeneralNES_Mod, UseLeptonTables_Mod, &
      !$OMP   NNSWeakMagnetism_Mod, NNSManyBody_Mod )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to: EnergyCell_Mod, IsoEnergyCell_Mod, UpperPairE1, UpperPairE3, &
      !$OMP          Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$OMP          EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
      !$OMP          ElementWidthsMeV_Mod, OpacityWeights_Mod, &
      !$OMP          Couplings_Mod, NuPairCouplings_Mod ) &
      !$OMP MAP( alloc: Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, &
      !$OMP             Chi_Electron, Chi_Muon, MuonAbs2D_Tmp, Phi_Iso, &
      !$OMP             Chi_EC, CaptureFine, &
      !$OMP             Kernel_Tmp, NNS_Kernel_Tmp, &
      !$OMP             ChargedLepton_Tmp, LeptonScat_Tmp, Flavor_Tmp, FlavorRev_Tmp, &
      !$OMP             LeptonDiag_Tmp, Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$OMP             Muon_MassN, Muon_MassP, Muon_UN, Muon_UP, &
      !$OMP             Muon_Coeffs1, Muon_Coeffs23, &
      !$OMP             AlignedPrimary, AlignedFraction, NNS_Response, NuPair_Swap, Brem_ChannelActive, &
      !$OMP             ChargedCellIT, ChargedCellIH, ChargedCellSwap, ChargedCellW, ChargedCellActive )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( CoeffInitialized, nE_G_Coeff, nSpecies_Coeff, nDOFE_Mod, nE_Mod, &
      !$ACC                nFaces_Mod, nX_P_Coeff, nECFine_Mod, nUpperPairs_Mod, &
      !$ACC                nMuonPts_Mod, nLeptonScatPts_Mod, nChargedTablePts_Mod, &
      !$ACC                UseGeneralNES_Mod, UseLeptonTables_Mod, &
      !$ACC                NNSWeakMagnetism_Mod, NNSManyBody_Mod )
      !$ACC ENTER DATA COPYIN( EnergyCell_Mod, IsoEnergyCell_Mod, UpperPairE1, UpperPairE3, &
      !$ACC                    Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$ACC                    EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
      !$ACC                    ElementWidthsMeV_Mod, OpacityWeights_Mod, &
      !$ACC                    Couplings_Mod, NuPairCouplings_Mod ) &
      !$ACC CREATE( Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, &
      !$ACC         Chi_Electron, Chi_Muon, MuonAbs2D_Tmp, Phi_Iso, &
      !$ACC         Chi_EC, CaptureFine, &
      !$ACC         Kernel_Tmp, NNS_Kernel_Tmp, &
      !$ACC         ChargedLepton_Tmp, LeptonScat_Tmp, Flavor_Tmp, FlavorRev_Tmp, &
      !$ACC         LeptonDiag_Tmp, Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$ACC         Muon_MassN, Muon_MassP, Muon_UN, Muon_UP, &
      !$ACC         Muon_Coeffs1, Muon_Coeffs23, &
      !$ACC         AlignedPrimary, AlignedFraction, NNS_Response, NuPair_Swap, Brem_ChannelActive, &
      !$ACC         ChargedCellIT, ChargedCellIH, ChargedCellSwap, ChargedCellW, ChargedCellActive )
#endif
    ELSE
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO( UseGeneralNES_Mod, UseLeptonTables_Mod, &
      !$OMP                   NNSWeakMagnetism_Mod, NNSManyBody_Mod, &
      !$OMP                   EnergyCell_Mod, IsoEnergyCell_Mod, &
      !$OMP                   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$OMP                   EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
      !$OMP                   ElementWidthsMeV_Mod, OpacityWeights_Mod, &
      !$OMP                   Couplings_Mod, NuPairCouplings_Mod )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( UseGeneralNES_Mod, UseLeptonTables_Mod, &
      !$ACC                NNSWeakMagnetism_Mod, NNSManyBody_Mod, &
      !$ACC                EnergyCell_Mod, IsoEnergyCell_Mod, &
      !$ACC                Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$ACC                EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
      !$ACC                ElementWidthsMeV_Mod, OpacityWeights_Mod, &
      !$ACC                Couplings_Mod, NuPairCouplings_Mod )
#endif
    END IF

    Error = 0
  END SUBROUTINE InitializeCollisionCoefficients


  SUBROUTINE FinalizeCollisionCoefficients()
    ! Release all module-level GPU maps and host allocations.
    IF ( CoeffInitialized ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: EnergyCell_Mod, IsoEnergyCell_Mod, UpperPairE1, UpperPairE3, &
      !$OMP               Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$OMP               EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
      !$OMP               ElementWidthsMeV_Mod, OpacityWeights_Mod, &
      !$OMP               Couplings_Mod, NuPairCouplings_Mod, &
      !$OMP               Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, &
      !$OMP               Chi_Electron, Chi_Muon, MuonAbs2D_Tmp, Phi_Iso, &
      !$OMP               Chi_EC, CaptureFine, &
      !$OMP               Kernel_Tmp, NNS_Kernel_Tmp, &
      !$OMP               ChargedLepton_Tmp, LeptonScat_Tmp, Flavor_Tmp, FlavorRev_Tmp, &
      !$OMP               LeptonDiag_Tmp, Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$OMP               Muon_MassN, Muon_MassP, Muon_UN, Muon_UP, &
      !$OMP               Muon_Coeffs1, Muon_Coeffs23, &
      !$OMP               AlignedPrimary, AlignedFraction, NNS_Response, NuPair_Swap, Brem_ChannelActive, &
      !$OMP               ChargedCellIT, ChargedCellIH, ChargedCellSwap, ChargedCellW, ChargedCellActive )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA DELETE( EnergyCell_Mod, IsoEnergyCell_Mod, UpperPairE1, UpperPairE3, &
      !$ACC                   Energy_G, EnergyMeV_G, EnergyFrac_G, IsoEnergyFrac_G, &
      !$ACC                   EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
      !$ACC                   ElementWidthsMeV_Mod, OpacityWeights_Mod, &
      !$ACC                   Couplings_Mod, NuPairCouplings_Mod, &
      !$ACC                   Dnu_0_2D, OneMinusDnu_0_2D, ElementMeans_2D, &
      !$ACC                   Chi_Electron, Chi_Muon, MuonAbs2D_Tmp, Phi_Iso, &
      !$ACC                   Chi_EC, CaptureFine, &
      !$ACC                   Kernel_Tmp, NNS_Kernel_Tmp, &
      !$ACC                   ChargedLepton_Tmp, LeptonScat_Tmp, Flavor_Tmp, FlavorRev_Tmp, &
      !$ACC                   LeptonDiag_Tmp, Dnu_0_Ratio, InvDnu_0_Ratio, LogDnu_0_Ratio, &
      !$ACC                   Muon_MassN, Muon_MassP, Muon_UN, Muon_UP, &
      !$ACC                   Muon_Coeffs1, Muon_Coeffs23, &
      !$ACC                   AlignedPrimary, AlignedFraction, NNS_Response, NuPair_Swap, Brem_ChannelActive, &
      !$ACC                   ChargedCellIT, ChargedCellIH, ChargedCellSwap, ChargedCellW, ChargedCellActive )
#endif
    END IF
    IF ( ALLOCATED(EnergyCell_Mod) )       DEALLOCATE( EnergyCell_Mod )
    IF ( ALLOCATED(IsoEnergyCell_Mod) )    DEALLOCATE( IsoEnergyCell_Mod )
    IF ( ALLOCATED(UpperPairE1) )          DEALLOCATE( UpperPairE1 )
    IF ( ALLOCATED(UpperPairE3) )          DEALLOCATE( UpperPairE3 )
    IF ( ALLOCATED(Energy_G) )             DEALLOCATE( Energy_G )
    IF ( ALLOCATED(EnergyMeV_G) )          DEALLOCATE( EnergyMeV_G )
    IF ( ALLOCATED(EnergyFrac_G) )         DEALLOCATE( EnergyFrac_G )
    IF ( ALLOCATED(IsoEnergyFrac_G) )      DEALLOCATE( IsoEnergyFrac_G )
    IF ( ALLOCATED(EnergyDG_Mod) )         DEALLOCATE( EnergyDG_Mod )
    IF ( ALLOCATED(QuadWeights_Mod) )      DEALLOCATE( QuadWeights_Mod )
    IF ( ALLOCATED(Reconstruct_Mod) )      DEALLOCATE( Reconstruct_Mod )
    IF ( ALLOCATED(ElementWidthsMeV_Mod) ) DEALLOCATE( ElementWidthsMeV_Mod )
    IF ( ALLOCATED(OpacityWeights_Mod) )   DEALLOCATE( OpacityWeights_Mod )
    IF ( ALLOCATED(Couplings_Mod) )        DEALLOCATE( Couplings_Mod )
    IF ( ALLOCATED(NuPairCouplings_Mod) )  DEALLOCATE( NuPairCouplings_Mod )
    IF ( ALLOCATED(Dnu_0_2D) )             DEALLOCATE( Dnu_0_2D )
    IF ( ALLOCATED(OneMinusDnu_0_2D) )     DEALLOCATE( OneMinusDnu_0_2D )
    IF ( ALLOCATED(ElementMeans_2D) )      DEALLOCATE( ElementMeans_2D )
    IF ( ALLOCATED(Chi_Electron) )         DEALLOCATE( Chi_Electron )
    IF ( ALLOCATED(Chi_Muon) )             DEALLOCATE( Chi_Muon )
    IF ( ALLOCATED(MuonAbs2D_Tmp) )        DEALLOCATE( MuonAbs2D_Tmp )
    IF ( ALLOCATED(Phi_Iso) )              DEALLOCATE( Phi_Iso )
    IF ( ALLOCATED(Chi_EC) )               DEALLOCATE( Chi_EC )
    IF ( ALLOCATED(CaptureFine) )          DEALLOCATE( CaptureFine )
    IF ( ALLOCATED(Kernel_Tmp) )           DEALLOCATE( Kernel_Tmp )
    IF ( ALLOCATED(NNS_Kernel_Tmp) )       DEALLOCATE( NNS_Kernel_Tmp )
    IF ( ALLOCATED(ChargedLepton_Tmp) )    DEALLOCATE( ChargedLepton_Tmp )
    IF ( ALLOCATED(LeptonScat_Tmp) )       DEALLOCATE( LeptonScat_Tmp )
    IF ( ALLOCATED(Flavor_Tmp) )           DEALLOCATE( Flavor_Tmp )
    IF ( ALLOCATED(FlavorRev_Tmp) )        DEALLOCATE( FlavorRev_Tmp )
    IF ( ALLOCATED(LeptonDiag_Tmp) )       DEALLOCATE( LeptonDiag_Tmp )
    IF ( ALLOCATED(Dnu_0_Ratio) )               DEALLOCATE( Dnu_0_Ratio )
    IF ( ALLOCATED(InvDnu_0_Ratio) )            DEALLOCATE( InvDnu_0_Ratio )
    IF ( ALLOCATED(LogDnu_0_Ratio) )            DEALLOCATE( LogDnu_0_Ratio )
    IF ( ALLOCATED(Muon_MassN) )           DEALLOCATE( Muon_MassN )
    IF ( ALLOCATED(Muon_MassP) )           DEALLOCATE( Muon_MassP )
    IF ( ALLOCATED(Muon_UN) )              DEALLOCATE( Muon_UN )
    IF ( ALLOCATED(Muon_UP) )              DEALLOCATE( Muon_UP )
    IF ( ALLOCATED(Muon_Coeffs1) )         DEALLOCATE( Muon_Coeffs1 )
    IF ( ALLOCATED(Muon_Coeffs23) )        DEALLOCATE( Muon_Coeffs23 )
    IF ( ALLOCATED(AlignedPrimary) )       DEALLOCATE( AlignedPrimary )
    IF ( ALLOCATED(AlignedFraction) )      DEALLOCATE( AlignedFraction )
    IF ( ALLOCATED(NNS_Response) )         DEALLOCATE( NNS_Response )
    IF ( ALLOCATED(NuPair_Swap) )          DEALLOCATE( NuPair_Swap )
    IF ( ALLOCATED(Brem_ChannelActive) )   DEALLOCATE( Brem_ChannelActive )
    IF ( ALLOCATED(ChargedCellIT) )        DEALLOCATE( ChargedCellIT )
    IF ( ALLOCATED(ChargedCellIH) )        DEALLOCATE( ChargedCellIH )
    IF ( ALLOCATED(ChargedCellSwap) )      DEALLOCATE( ChargedCellSwap )
    IF ( ALLOCATED(ChargedCellW) )         DEALLOCATE( ChargedCellW )
    IF ( ALLOCATED(ChargedCellActive) )    DEALLOCATE( ChargedCellActive )
    CoeffInitialized     = .FALSE.
    nE_G_Coeff             = 0
    nSpecies_Coeff         = 0
    nDOFE_Mod            = 0
    nE_Mod               = 0
    nFaces_Mod           = 0
    nX_P_Coeff             = 0
    nECFine_Mod          = 1
    nUpperPairs_Mod      = 0
    nMuonPts_Mod         = 0
    nLeptonScatPts_Mod   = 0
    nChargedTablePts_Mod = 0
  END SUBROUTINE FinalizeCollisionCoefficients


  PURE REAL(DP) FUNCTION GetAcceptedEmAbChi( iX, iN_E, iS, EmAbElectron, EmAbMuon )
    ! Read the last evaluated free-nucleon EmAb opacity for diagnostic AcceptedEmAbRate.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iX, iN_E, iS
    LOGICAL, INTENT(in) :: EmAbElectron, EmAbMuon

    GetAcceptedEmAbChi = 0.0_DP
    IF ( iS <= 2 .AND. EmAbElectron ) THEN
      GetAcceptedEmAbChi = Chi_Electron(iN_E,iS,iX)
    ELSE IF ( iS >= 3 .AND. iS <= 4 .AND. EmAbMuon ) THEN
      GetAcceptedEmAbChi = Chi_Muon(iN_E,iS-2,iX)
    END IF
  END FUNCTION GetAcceptedEmAbChi


  SUBROUTINE EnsureChemicalPotentials &
    ( D, T, Ye, Ym, NeedE, NeedM, NeedNP, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCap, Error )
    ! Lazily interpolate required EOS chemical potentials at most once per evaluation.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym
    LOGICAL,  INTENT(in)    :: NeedE, NeedM, NeedNP
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCap
    INTEGER,  INTENT(out)   :: Error

    Error = 0
    IF ( NeedNP .AND. .NOT. HaveMuNP ) THEN
      CALL ComputeProtonChemicalPotential_TABLE( D, T, Ye, Ym, MuP )
      CALL ComputeNeutronChemicalPotential_TABLE( D, T, Ye, Ym, MuN )
      HaveMuNP = .TRUE.
    END IF
    IF ( NeedE .AND. .NOT. HaveMuE ) THEN
      CALL ComputeElectronChemicalPotential_TABLE( D, T, Ye, Ym, MuE, Error_Option=Error )
      IF ( Error /= 0 ) RETURN
      HaveMuE = .TRUE.
    END IF
    IF ( NeedM .AND. .NOT. HaveMuM ) THEN
      CALL ComputeMuonChemicalPotential_TABLE( D, T, Ye, Ym, MuM, Error_Option=Error, &
                                               PairCapacity_Option=MuonPairCap )
      IF ( Error /= 0 ) RETURN
      HaveMuM = .TRUE.
    END IF
  END SUBROUTINE EnsureChemicalPotentials


  SUBROUTINE ComputeEquilibriumAndPotentials_Point &
    ( iX, D_In, Ye, Ym, V, DnuMax, &
      NeedEquilibrium, NeedOpacityRates, BoundMuonCoefficients, &
      ElectronActive, MuonActive, EmAbECIsoEnabled, SpectralEnabled, &
      HaveCachedState, LastT, LastYe, LastYm, LastYp, LastMuM, LastHaveMuM, &
      T_State, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCap, &
      kT, T_MeV, Log10T, &
      Dnu_0, OneMinusDnu_0, Log_F0, Log_OneMinusF0, EqIsZero, &
      ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients, &
      TargetEvaluations, CoefficientEvaluations, NeedRatesOut, ReuseNonMuon, ReuseMuon, &
      Error, StageCode, ReasonCode )
    ! Equilibrium and EOS chemical potentials: check exact (T_State, Ye, Ym) and split
    ! (T_State, Ye, Ye+Ym) / MuM cache, evaluate limited Fermi-Dirac equilibrium
    ! target, and precompute all required EOS chemical potentials (MuE, MuM, MuN, MuP)
    ! once so downstream opacity kernels never re-query EOS.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D_In, Ye, Ym, V(3), DnuMax
    LOGICAL,  INTENT(in)    :: NeedEquilibrium, NeedOpacityRates
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, ElectronActive, MuonActive
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    LOGICAL,  INTENT(in)    :: HaveCachedState, LastHaveMuM
    REAL(DP), INTENT(in)    :: LastT, LastYe, LastYm, LastYp, LastMuM
    REAL(DP), INTENT(in)    :: T_State
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCap
    REAL(DP), INTENT(inout) :: kT, T_MeV, Log10T
    REAL(DP), INTENT(inout) :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: Log_F0(nE_G_Coeff*nSpecies_Coeff), Log_OneMinusF0(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(inout) :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(inout) :: ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients
    INTEGER,  INTENT(inout) :: TargetEvaluations, CoefficientEvaluations
    LOGICAL,  INTENT(out)   :: NeedRatesOut, ReuseNonMuon, ReuseMuon
    INTEGER,  INTENT(out)   :: Error, StageCode, ReasonCode

    LOGICAL  :: NeedEq, NeedRates, NeedE, NeedM, NeedNP, PrevHaveRates
    REAL(DP) :: D, T
    INTEGER  :: nES

    D            = D_In
    T            = T_State
    NeedRatesOut = .FALSE.
    ReuseNonMuon = .FALSE.
    ReuseMuon    = .FALSE.
    Error        = 1
    StageCode    = iStage_EvalCoefficients
    ReasonCode   = iReason_InvalidInput

    IF ( .NOT. CoeffInitialized .OR. iX < 1 .OR. iX > nX_P_Coeff ) RETURN

    PrevHaveRates = HaveCachedState .AND. EquilibriumReady .AND. RatesReady
    NeedEq        = NeedEquilibrium
    NeedRates     = NeedOpacityRates
    IF ( PrevHaveRates ) THEN
      IF ( T == LastT .AND. Ye == LastYe .AND. Ym == LastYm ) THEN
        NeedEq    = .FALSE.
        NeedRates = .FALSE.
      END IF
    END IF

    ValuesReady = .FALSE.
    IF ( NeedEq .OR. NeedRates ) THEN
      EquilibriumReady = .FALSE.
      HaveMuE          = .FALSE.
      HaveMuM          = .FALSE.
      HaveMuNP         = .FALSE.
      MuE              = 0.0_DP
      MuM              = 0.0_DP
      MuN              = 0.0_DP
      MuP              = 0.0_DP
      MuonPairCap      = 0.0_DP
    END IF
    IF ( NeedRates ) THEN
      RatesReady         = .FALSE.
      ActualCoefficients = .FALSE.
    END IF

    nES = nE_G_Coeff * nSpecies_Coeff
    IF ( nES < 1 .OR. nES > nMaxEnergySpeciesNodes .OR. nE_Mod > nMaxEnergySpeciesNodes ) RETURN
    IF ( SIZE(Dnu_0) /= nES .OR. SIZE(OneMinusDnu_0) /= nES .OR. SIZE(EqIsZero) /= nES ) RETURN

    IF ( D < Min_D .OR. D > Max_D .OR. T < Min_T .OR. T > Max_T &
         .OR. Ye + Ym < Min_Y .OR. Ye + Ym > Max_Y .OR. DOT_PRODUCT(V, V) >= 1.0_DP ) THEN
      Error      = 2
      ReasonCode = iReason_OutOfDomain
      RETURN
    END IF

    kT     = BoltzmannConstant * T
    T_MeV  = kT / MeV
    Log10T = LOG10( T / Kelvin )

    IF ( NeedEq .OR. NeedRates ) THEN
      TargetEvaluations = TargetEvaluations + 1
      CALL ComputeDiscreteDnu_0 &
        ( iX, D, T, Ye, Ym, ElectronActive, MuonActive, DnuMax, BoundMuonCoefficients, &
          kT, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCap, &
          Dnu_0, OneMinusDnu_0, Log_F0, Log_OneMinusF0, Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_Dnu0Failed
        RETURN
      END IF
      EquilibriumReady = .TRUE.
      EqIsZero         = .FALSE.
    END IF

    IF ( NeedRates ) THEN
      NeedE  = SpectralEnabled(iProc_NES) .OR. SpectralEnabled(iProc_Pair) .OR. SpectralEnabled(iProc_NuPair) &
               .OR. SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) .OR. SpectralEnabled(iProc_IMD)
      NeedM  = EmAbECIsoEnabled(2) .OR. SpectralEnabled(iProc_NMS) &
               .OR. SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) .OR. SpectralEnabled(iProc_IMD)
      NeedNP = EmAbECIsoEnabled(2) .OR. SpectralEnabled(iProc_NNS) .OR. SpectralEnabled(iProc_NuPair)
      CALL EnsureChemicalPotentials &
        ( D, T, Ye, Ym, NeedE, NeedM, NeedNP, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCap, Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_CoefficientsFailed
        RETURN
      END IF
      IF ( PrevHaveRates ) THEN
        ReuseNonMuon = ( T == LastT ) .AND. ( Ye == LastYe ) .AND. ( ( Ye + Ym ) == LastYp )
        IF ( ReuseNonMuon ) THEN
          ReuseMuon = ( HaveMuM .EQV. LastHaveMuM ) .AND. ( .NOT. HaveMuM .OR. MuM == LastMuM )
        END IF
      END IF
      CoefficientEvaluations = CoefficientEvaluations + 1
      NeedRatesOut           = .TRUE.
    ELSE
      ValuesReady = .TRUE.
    END IF

    Error      = 0
    StageCode  = iStage_None
    ReasonCode = iReason_OK
  END SUBROUTINE ComputeEquilibriumAndPotentials_Point


  SUBROUTINE ComputeDiscreteDnu_0 &
    ( iX, D, T, Ye, Ym, ElectronActive, MuonActive, DnuMax, BoundMuonCoefficients, &
      kT, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCap, &
      Dnu_0, OneMinusDnu_0, Log_F0, Log_OneMinusF0, Error )
    ! Evaluate Fermi-Dirac nodal equilibrium values at (D, T, Ye, Ym) and apply the
    ! shared energy-DG limiter LimitEquilibriumValues using flat per-point 2D scratch
    ! (zero rank-remapped POINTERs, zero large stack arrays).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, DnuMax, kT
    LOGICAL,  INTENT(in)    :: ElectronActive, MuonActive, BoundMuonCoefficients
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCap
    REAL(DP), INTENT(inout) :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: Log_F0(nE_G_Coeff*nSpecies_Coeff), Log_OneMinusF0(nE_G_Coeff*nSpecies_Coeff)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: TargetMuE, TargetMuM, MuNu, Chirality, Occupied, OneMinusF0, Arg, f0_Max
    INTEGER  :: nNodes, nElements, nE_G, nSpecies, iS, iE, iNodeE, iFirst, iFamily, iES
    LOGICAL  :: ChargedActive(2)

    Error     = 1
    nNodes    = nDOFE_Mod
    nElements = nE_Mod
    nE_G      = nE_G_Coeff
    nSpecies  = nSpecies_Coeff
    IF ( DnuMax <= 0.0_DP .OR. DnuMax > 1.0_DP ) RETURN

    f0_Max           = MIN( DnuMax, 1.0_DP - EPSILON(1.0_DP) )
    ChargedActive(1) = ElectronActive .AND. (D / (Gram / Centimeter**3) >= Eos_MinD)
    ChargedActive(2) = MuonActive     .AND. (nSpecies >= 4)

    IF ( ChargedActive(1) .OR. ChargedActive(2) ) THEN
      CALL EnsureChemicalPotentials &
        ( D, T, Ye, Ym, ChargedActive(1), ChargedActive(2), .TRUE., &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCap, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    TargetMuE = MERGE( MuE, 0.0_DP, ChargedActive(1) )
    TargetMuM = MERGE( MuM, 0.0_DP, ChargedActive(2) )

    IF ( BoundMuonCoefficients ) THEN
      IF ( SIZE(Log_F0) /= nE_G * nSpecies .OR. SIZE(Log_OneMinusF0) /= nE_G * nSpecies ) RETURN
    END IF

    Error = 4
    DO iS = 1, nSpecies
      iFamily = (iS + 1) / 2
      MuNu    = 0.0_DP
      IF ( iFamily == 1 .AND. ChargedActive(1) ) THEN
        MuNu = TargetMuE - (MuN - MuP)
      ELSE IF ( iFamily == 2 .AND. ChargedActive(2) ) THEN
        MuNu = TargetMuM - (MuN - MuP)
      END IF
      Chirality = MERGE( 1.0_DP, -1.0_DP, MOD(iS, 2) == 1 )
      MuNu      = Chirality * MuNu

      iFirst = (iS - 1) * nE_G + 1
      DO iE = 1, nElements
        DO iNodeE = 1, nNodes
          Arg = (EnergyDG_Mod(iNodeE,iE) - MuNu) / kT
          IF ( Arg >= 0.0_DP ) THEN
            Occupied   = FermiDirac_Scalar( EnergyDG_Mod(iNodeE,iE), MuNu, kT )
            OneMinusF0 = 1.0_DP - Occupied
          ELSE
            OneMinusF0 = FermiDirac_Scalar( -EnergyDG_Mod(iNodeE,iE), -MuNu, kT )
            Occupied   = 1.0_DP - OneMinusF0
          END IF
          Dnu_0_2D(iNodeE,iE,iX)         = Occupied
          OneMinusDnu_0_2D(iNodeE,iE,iX) = OneMinusF0
          IF ( BoundMuonCoefficients ) THEN
            iES = iFirst + (iE - 1) * nNodes + iNodeE - 1
            IF ( Occupied > 0.0_DP ) THEN
              Log_F0(iES) = LOG(Occupied)
            ELSE
              Log_F0(iES) = -Arg
            END IF
            IF ( OneMinusF0 > 0.0_DP ) THEN
              Log_OneMinusF0(iES) = LOG(OneMinusF0)
            ELSE
              Log_OneMinusF0(iES) = Arg
            END IF
          END IF
        END DO
      END DO

      CALL LimitEquilibriumValues &
        ( EnergyDG_Mod, QuadWeights_Mod, Reconstruct_Mod, &
          Dnu_0_2D(:,:,iX), f0_Max, ElementMeans_2D(:,iS,iX), Error, &
          OneMinusDnu_0_Option = OneMinusDnu_0_2D(:,:,iX) )
      IF ( Error /= 0 ) RETURN

      DO iE = 1, nElements
        DO iNodeE = 1, nNodes
          iES                = iFirst + (iE - 1) * nNodes + iNodeE - 1
          Dnu_0(iES)         = Dnu_0_2D(iNodeE,iE,iX)
          OneMinusDnu_0(iES) = OneMinusDnu_0_2D(iNodeE,iE,iX)
        END DO
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeDiscreteDnu_0


  SUBROUTINE ComputeEmAbECIsoOpacities_Point &
    ( iX, D, T, Ye, Ym, T_In, Ye_In, CollectProcessSources, ReuseNonMuon, ReuseMuon, &
      EmAbECIsoEnabled, SpectralEnabled, Dnu_0, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      SigmaByProc, Error, SkipMatrixZero_Option )
    ! Initialize rate accumulators for point iX and evaluate electron EmAb,
    ! nuclear EC, and Iso scattering. Reuses cached tables when ReuseNonMuon=.TRUE.
    ! When SkipMatrixZero_Option=.TRUE., 2D rate matrices were already zeroed in a
    ! preceding COLLAPSE(3) GPU kernel.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_In, Ye_In
    LOGICAL,  INTENT(in)    :: CollectProcessSources, ReuseNonMuon, ReuseMuon
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(out)   :: Chi(nE_G_Coeff*nSpecies_Coeff), Sigma(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: ScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: PairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: FlavorGain(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: FlavorLoss(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalPairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(out)   :: SigmaByProc(nE_G_Coeff*nSpecies_Coeff,nC)
    INTEGER,  INTENT(out)   :: Error
    LOGICAL,  INTENT(in), OPTIONAL :: SkipMatrixZero_Option

    REAL(DP) :: FourPiE2
    INTEGER  :: nE_G, nSpecies, nES, iN_E, iS, iChiral, iES
    LOGICAL  :: SkipMatrixZero

    Error          = 1
    nE_G           = nE_G_Coeff
    nSpecies       = nSpecies_Coeff
    nES            = nE_G * nSpecies
    SkipMatrixZero = .FALSE.
    IF ( PRESENT( SkipMatrixZero_Option ) ) SkipMatrixZero = SkipMatrixZero_Option
    IF ( nES > nMaxEnergySpeciesNodes .OR. SIZE(Dnu_0) /= nES ) RETURN

    Chi   = 0.0_DP
    Sigma = 0.0_DP
    IF ( .NOT. SkipMatrixZero ) THEN
      IF ( SpectralEnabled(iProc_NNS) .OR. SpectralEnabled(iProc_NES) .OR. SpectralEnabled(iProc_NMS) ) THEN
        TotalScatGain = 0.0_DP
        TotalScatLoss = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_Pair) .OR. SpectralEnabled(iProc_NuPair) .OR. SpectralEnabled(iProc_Brem) ) THEN
        TotalPairGain = 0.0_DP
        TotalPairLoss = 0.0_DP
      END IF
      IF ( CollectProcessSources ) THEN
        IF ( SpectralEnabled(iProc_NNS) ) THEN
          ScatGain(:,:,:,iScat_NNS) = 0.0_DP
          ScatLoss(:,:,:,iScat_NNS) = 0.0_DP
        END IF
        IF ( SpectralEnabled(iProc_NES) ) THEN
          ScatGain(:,:,:,iScat_NES) = 0.0_DP
          ScatLoss(:,:,:,iScat_NES) = 0.0_DP
        END IF
        IF ( SpectralEnabled(iProc_NMS) ) THEN
          ScatGain(:,:,:,iScat_NMS) = 0.0_DP
          ScatLoss(:,:,:,iScat_NMS) = 0.0_DP
        END IF
        IF ( SpectralEnabled(iProc_Pair) ) THEN
          PairGain(:,:,:,iPair_Pair) = 0.0_DP
          PairLoss(:,:,:,iPair_Pair) = 0.0_DP
        END IF
        IF ( SpectralEnabled(iProc_NuPair) ) THEN
          PairGain(:,:,:,iPair_NuPair) = 0.0_DP
          PairLoss(:,:,:,iPair_NuPair) = 0.0_DP
        END IF
        IF ( SpectralEnabled(iProc_Brem) ) THEN
          PairGain(:,:,:,iPair_Brem) = 0.0_DP
          PairLoss(:,:,:,iPair_Brem) = 0.0_DP
        END IF
      END IF
      IF ( nSpecies >= 4 ) THEN
        IF ( SpectralEnabled(iProc_LFE) ) THEN
          FlavorGain(:,:,:,iFlav_LFE) = 0.0_DP
          FlavorLoss(:,:,:,iFlav_LFE) = 0.0_DP
        END IF
        IF ( SpectralEnabled(iProc_LFC) ) THEN
          FlavorGain(:,:,:,iFlav_LFC) = 0.0_DP
          FlavorLoss(:,:,:,iFlav_LFC) = 0.0_DP
        END IF
        IF ( SpectralEnabled(iProc_IMD) ) THEN
          FlavorGain(:,:,:,iFlav_IMD) = 0.0_DP
          FlavorLoss(:,:,:,iFlav_IMD) = 0.0_DP
        END IF
        IF ( ( SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) ) .AND. .NOT. ReuseMuon ) THEN
          FlavorRev_Tmp(:,:,:,:,iX) = 0.0_DP
        END IF
      END IF
    END IF
    IF ( nSpecies >= 4 ) THEN
      IF ( EmAbECIsoEnabled(2) .AND. .NOT. ReuseMuon ) Chi_Muon(:,:,iX) = 0.0_DP
    END IF
    IF ( SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod .AND. .NOT. ReuseNonMuon ) THEN
      LeptonDiag_Tmp(:,:,1,iX) = 0.0_DP
    END IF
    IF ( SpectralEnabled(iProc_NMS) .AND. .NOT. ReuseMuon ) THEN
      LeptonDiag_Tmp(:,:,2,iX) = 0.0_DP
    END IF

    ! Electron EmAb and Iso tables (reused when (T, Ye, Ye+Ym) is bit-identical)
    IF ( EmAbECIsoEnabled(1) .OR. EmAbECIsoEnabled(4) ) THEN
      IF ( .NOT. ReuseNonMuon ) THEN
        CALL ComputeEmAbIsoTables &
          ( D=D, T=T, Ye=Ye, Ym=Ym, EnergyCell=EnergyCell_Mod, EnergyFraction=EnergyFrac_G, &
            IsoEnergyCell=IsoEnergyCell_Mod, IsoEnergyFraction=IsoEnergyFrac_G, &
            IncludeElectron=EmAbECIsoEnabled(1), IncludeIso=EmAbECIsoEnabled(4), &
            ChiElectron=Chi_Electron(:,:,iX), PhiIso=Phi_Iso(:,:,:,iX), Error=Error, &
            TransportOnly_Option=.TRUE. )
        IF ( Error /= 0 ) RETURN
      END IF
      IF ( EmAbECIsoEnabled(1) ) THEN
        Chi(1:nE_G)        = Chi_Electron(1:nE_G,1,iX)
        Chi(nE_G+1:2*nE_G) = Chi_Electron(1:nE_G,2,iX)
      END IF
    END IF

    ! Nuclear EC table (reused when (T, Ye, Ye+Ym) is bit-identical)
    IF ( EmAbECIsoEnabled(3) ) THEN
      IF ( .NOT. ReuseNonMuon ) THEN
        CALL ComputeNuclearCaptureCoefficients &
          ( iX, D, T, Ye, Ym, T_In, Ye_In, Dnu_0(1:nE_G), Chi_EC(:,iX), Error )
        IF ( Error /= 0 ) RETURN
      END IF
      Chi(1:nE_G) = Chi(1:nE_G) + Chi_EC(1:nE_G,iX)
    END IF

    ! Iso angular opacity
    IF ( EmAbECIsoEnabled(4) ) THEN
      DO iS = 1, nSpecies
        iChiral = 1 + MOD(iS + 1, 2)
        DO iN_E = 1, nE_G
          iES        = (iS - 1) * nE_G + iN_E
          FourPiE2   = 4.0_DP * Pi * Energy_G(iN_E)**2
          Sigma(iES) = FourPiE2 * Phi_Iso(iN_E,iChiral,1,iX)
        END DO
      END DO
    END IF

    IF ( CollectProcessSources ) THEN
      SigmaByProc           = 0.0_DP
      SigmaByProc(:,iC_Iso) = Sigma
    END IF

    Error = 0
  END SUBROUTINE ComputeEmAbECIsoOpacities_Point


  SUBROUTINE ComputeScatteringAndPairRates_Point &
    ( iX, D, T, Ye, Ym, CollectProcessSources, &
      SpectralEnabled, W2_Node, Dnu_0, OneMinusDnu_0, EqIsZero, &
      kT, Log10T, HaveMuE, HaveMuNP, MuE, MuN, MuP, &
      Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      SigmaByProc, Error )
    ! Evaluate and assemble NNS, legacy NES, Pair, NuPair, and Brem
    ! opacities directly into TotalScatGain/Loss and TotalPairGain/Loss
    ! (and diagnostic per-process arrays only when CollectProcessSources=.TRUE.).
    ! Consumes precomputed (MuE, MuN, MuP) with zero EOS chemical-potential queries.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym
    LOGICAL,  INTENT(in)    :: CollectProcessSources
    LOGICAL,  INTENT(in)    :: SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: kT, Log10T
    LOGICAL,  INTENT(in)    :: HaveMuE, HaveMuNP
    REAL(DP), INTENT(in)    :: MuE, MuN, MuP
    REAL(DP), INTENT(inout) :: Sigma(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: ScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: PairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalPairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(inout) :: SigmaByProc(nE_G_Coeff*nSpecies_Coeff,nC)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: KernelScale, NodeMinFloor
    INTEGER  :: nE_G, nSpecies, nES, iES

    Error    = 1
    nE_G     = nE_G_Coeff
    nSpecies = nSpecies_Coeff
    nES      = nE_G * nSpecies
    IF ( SIZE(W2_Node) /= nES ) RETURN

    IF ( .NOT. ( SpectralEnabled(iProc_NNS) &
                 .OR. ( SpectralEnabled(iProc_NES) .AND. .NOT. UseGeneralNES_Mod ) &
                 .OR. SpectralEnabled(iProc_Pair) &
                 .OR. SpectralEnabled(iProc_NuPair) &
                 .OR. SpectralEnabled(iProc_Brem) ) ) THEN
      Error = 0
      RETURN
    END IF

    ! Per-node interior detailed-balance ratios: Dnu_0_Ratio(iES,iX) > 0 iff node iES is strictly
    ! interior with Dnu_0 and OneMinusDnu_0 >= SQRT(TINY) so pairwise products
    ! Dnu_0_Ratio*InvDnu_0_Ratio and Dnu_0_Ratio*Dnu_0_Ratio cannot overflow or underflow. Boundary bins
    ! (Dnu_0 == 0, OneMinusDnu_0 == 0, or EqIsZero) keep Dnu_0_Ratio = InvDnu_0_Ratio = 0
    ! and route only their affected pairs to BalanceReactionPair.
    NodeMinFloor = SQRT( TINY( 1.0_DP ) )
    DO iES = 1, nES
      IF ( .NOT. EqIsZero(iES) .AND. Dnu_0(iES) >= NodeMinFloor .AND. Dnu_0(iES) <= 1.0_DP &
           .AND. OneMinusDnu_0(iES) >= NodeMinFloor .AND. OneMinusDnu_0(iES) <= 1.0_DP ) THEN
        Dnu_0_Ratio(iES,iX)    = Dnu_0(iES) / OneMinusDnu_0(iES)
        InvDnu_0_Ratio(iES,iX) = OneMinusDnu_0(iES) / Dnu_0(iES)
      ELSE
        Dnu_0_Ratio(iES,iX)    = 0.0_DP
        InvDnu_0_Ratio(iES,iX) = 0.0_DP
      END IF
    END DO

    ! 1. NNS
    IF ( SpectralEnabled(iProc_NNS) ) THEN
      CALL ComputeNNSKernels &
        ( iX, D, T, Ye, Ym, Log10T, HaveMuNP, MuN, MuP, Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NNS )
      CALL AssembleScatteringRates &
        ( iScat_NNS, 2, .FALSE., .FALSE., CollectProcessSources, KernelScale, Kernel_Tmp(:,:,:,iX), &
          Couplings_Mod, W2_Node, OpacityWeights_Mod, Energy_G, T, &
          Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio(1:nES,iX), InvDnu_0_Ratio(1:nES,iX), &
          ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      CALL AddScatteringDiagonal &
        ( iProc_NNS, Kernel_Tmp(:,:,:,iX), Couplings_Mod, KernelScale, &
          OpacityWeights_Mod, CollectProcessSources, iC_NNS, Sigma, SigmaByProc )
    END IF

    ! 2. Legacy NES aligned table
    IF ( SpectralEnabled(iProc_NES) .AND. .NOT. UseGeneralNES_Mod ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_NES, kT, Log10T, HaveMuE, HaveMuNP, MuE, MuN, MuP, Kernel_Tmp(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NES )
      CALL AssembleScatteringRates &
        ( iScat_NES, 2, .FALSE., .TRUE., CollectProcessSources, KernelScale, Kernel_Tmp(:,:,:,iX), &
          Couplings_Mod, W2_Node, OpacityWeights_Mod, Energy_G, T, &
          Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio(1:nES,iX), InvDnu_0_Ratio(1:nES,iX), &
          ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      CALL AddScatteringDiagonal &
        ( iProc_NES, Kernel_Tmp(:,:,:,iX), Couplings_Mod, KernelScale, &
          OpacityWeights_Mod, CollectProcessSources, iC_NES, Sigma, SigmaByProc )
    END IF

    ! 3. Pair
    IF ( SpectralEnabled(iProc_Pair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_Pair, kT, Log10T, HaveMuE, HaveMuNP, MuE, MuN, MuP, Kernel_Tmp(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Pair, .TRUE., CollectProcessSources, GetCollisionKernelScale(iProc_Pair), &
          Kernel_Tmp(:,:,:,iX), Couplings_Mod, W2_Node, OpacityWeights_Mod, &
          Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio(1:nES,iX), &
          PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 4. NuPair
    IF ( SpectralEnabled(iProc_NuPair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_NuPair, kT, Log10T, HaveMuE, HaveMuNP, MuE, MuN, MuP, Kernel_Tmp(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_NuPair, .TRUE., CollectProcessSources, GetCollisionKernelScale(iProc_NuPair), &
          Kernel_Tmp(:,:,:,iX), NuPairCouplings_Mod, W2_Node, OpacityWeights_Mod, &
          Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio(1:nES,iX), &
          PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 5. Brem (uses Kernel_Tmp(:,:,2,iX) as single-pair table workspace)
    IF ( SpectralEnabled(iProc_Brem) ) THEN
      Kernel_Tmp(:,:,:,iX) = 0.0_DP
      CALL ComputeBremKernel( D, T, Ye, Ym, Log10T, Kernel_Tmp(:,:,2,iX), &
                              Kernel_Tmp(:,:,1,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Brem, .FALSE., CollectProcessSources, GetCollisionKernelScale(iProc_Brem), &
          Kernel_Tmp(:,:,:,iX), Couplings_Mod, W2_Node, OpacityWeights_Mod, &
          Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio(1:nES,iX), &
          PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    Error = 0
  END SUBROUTINE ComputeScatteringAndPairRates_Point


  SUBROUTINE ComputeLeptonicTableKernels_Point &
    ( iX, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Evaluate table-backed general-lepton kernels (NES, NMS, LFE, LFC, IMD)
    ! for point iX using precomputed (T_MeV, MuE, MuM). Skips NES when ReuseNonMuon=.TRUE.,
    ! and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE. Zero EOS or direct-lepton calls.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(nE_G_Coeff*nSpecies_Coeff)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: KernelUnitScale
    INTEGER(INT64) :: ValueFailure
    INTEGER  :: nE_G, nSpecies, iChannel, iS, iN_E, iChiral
    LOGICAL  :: LeptonEnabled(5), TableEnabled(5), MixedTableEnabled(3)
    LOGICAL  :: ChargedChannel, GridOK

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    TableEnabled       = LeptonEnabled .AND. UseLeptonTables_Mod
    IF ( .NOT. ANY(TableEnabled) ) RETURN

    nE_G            = nE_G_Coeff
    nSpecies        = nSpecies_Coeff
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)

    DO iChannel = 1, 2
      IF ( .NOT. TableEnabled(iChannel) ) CYCLE
      IF ( iChannel == 1 ) THEN
        CALL InterpolateElectronScatteringTable_Point &
          ( T_MeV, MuE / MeV, ChargedLepton_Tmp(:,:,:,iX), ValueFailure, &
            MagnitudeScale_Option=KernelUnitScale )
      ELSE
        CALL InterpolateMuonScatteringTable_Point &
          ( T_MeV, MuM / MeV, ChargedLepton_Tmp(:,:,:,iX), ValueFailure, &
            KernelUnitScale )
      END IF
      IF ( ValueFailure /= 0_INT64 ) THEN
        Error = 2
        RETURN
      END IF

      DO iS = 1, nSpecies
        ChargedChannel = (iChannel == 1 .AND. iS <= 2) .OR. (iChannel == 2 .AND. iS >= 3 .AND. iS <= 4)
        IF ( iChannel == 2 ) THEN
          iChiral = MERGE( iNuE, iNuE_Bar, MOD(iS, 2) == 1 )
          IF ( ChargedChannel ) iChiral = iS
        ELSE
          iChiral = MERGE( 1, 3, ChargedChannel ) + MERGE( 0, 1, MOD(iS, 2) == 1 )
        END IF
        DO iN_E = 1, nE_G
          LeptonScat_Tmp(1:iN_E,iN_E,iS,iChannel,iX) = ChargedLepton_Tmp(1:iN_E,iN_E,iChiral,iX)
          LeptonDiag_Tmp(iN_E,iS,iChannel,iX)        = LeptonScat_Tmp(iN_E,iN_E,iS,iChannel,iX) &
                                                     * OpacityWeights_Mod(iN_E)
        END DO
      END DO
    END DO

    MixedTableEnabled = TableEnabled(3:5)
    IF ( ANY(MixedTableEnabled) ) THEN
      ! Evaluate forward LFE/LFC/IMD grid and any boundary (Dnu_0 == 0) reverse
      ! LFE/LFC rows in a single pass sharing the exact same PrimitiveCell lookup.
      CALL LookupMixedLeptonKernelGrid &
        ( nE_G, EnergyMeV_G, T_MeV, MuE / MeV, MuM / MeV, MixedTableEnabled, &
          Flavor_Tmp(:,:,:,:,iX), GridOK, MagnitudeScale_Option=KernelUnitScale, &
          Dnu0_Elec_Option=Dnu_0(1:2*nE_G), ReverseKernel_Option=FlavorRev_Tmp(:,:,:,:,iX) )
      IF ( .NOT. GridOK ) THEN
        Error = 2
        RETURN
      END IF
    END IF
  END SUBROUTINE ComputeLeptonicTableKernels_Point


  SUBROUTINE PrepareLeptonicTableCells_Point &
    ( iX, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Locate bilinear log-T / eta cells for table-backed NES/NMS scattering once
    ! per spatial point (for subsequent parallel per-(iE1,iE3) pair interpolation)
    ! and evaluate any enabled mixed-lepton tables (LFE/LFC/IMD).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(nE_G_Coeff*nSpecies_Coeff)
    INTEGER,  INTENT(out) :: Error

    REAL(DP)       :: KernelUnitScale, MuMeV
    INTEGER(INT64) :: ValueFailure
    INTEGER        :: nE_G, iChannel
    LOGICAL        :: LeptonEnabled(5), TableEnabled(5), MixedTableEnabled(3), GridOK

    Error                   = 0
    ChargedCellActive(:,iX) = .FALSE.

    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    TableEnabled       = LeptonEnabled .AND. UseLeptonTables_Mod
    IF ( .NOT. ANY(TableEnabled) ) RETURN

    DO iChannel = 1, 2
      IF ( .NOT. TableEnabled(iChannel) ) CYCLE
      MuMeV = MERGE( MuE, MuM, iChannel == 1 ) / MeV
      CALL LocateChargedLeptonScatteringCell_Point &
        ( iChannel, T_MeV, MuMeV, &
          ChargedCellIT(iChannel,iX), ChargedCellIH(iChannel,iX), ChargedCellSwap(iChannel,iX), &
          ChargedCellW(1,iChannel,iX), ChargedCellW(2,iChannel,iX), &
          ChargedCellW(3,iChannel,iX), ChargedCellW(4,iChannel,iX), &
          ChargedCellW(5,iChannel,iX), ChargedCellW(6,iChannel,iX), &
          ValueFailure )
      IF ( ValueFailure /= 0_INT64 ) THEN
        Error = 2
        RETURN
      END IF
      ChargedCellActive(iChannel,iX) = .TRUE.
    END DO

    MixedTableEnabled = TableEnabled(3:5)
    IF ( ANY(MixedTableEnabled) ) THEN
      nE_G            = nE_G_Coeff
      KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
      CALL LookupMixedLeptonKernelGrid &
        ( nE_G, EnergyMeV_G, T_MeV, MuE / MeV, MuM / MeV, MixedTableEnabled, &
          Flavor_Tmp(:,:,:,:,iX), GridOK, MagnitudeScale_Option=KernelUnitScale, &
          Dnu0_Elec_Option=Dnu_0(1:2*nE_G), ReverseKernel_Option=FlavorRev_Tmp(:,:,:,:,iX) )
      IF ( .NOT. GridOK ) THEN
        Error = 2
        RETURN
      END IF
    END IF
  END SUBROUTINE PrepareLeptonicTableCells_Point


  SUBROUTINE EvaluateLeptonicTableScat_UpperPair( iX, iPair )
    ! Interpolate table-backed NES/NMS scattering kernels for one upper-triangle
    ! energy pair (I <= J) of spatial point iX using cell weights prepared by
    ! PrepareLeptonicTableCells_Point. Race-free across all (iX, iPair).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iX, iPair

    REAL(DP) :: KernelUnitScale, PhiPair(4), PhiVal, OpW_J
    INTEGER  :: I, J, nSpecies, iChannel, iS, iChiral
    LOGICAL  :: ChargedChannel

    IF ( .NOT. ( ChargedCellActive(1,iX) .OR. ChargedCellActive(2,iX) ) ) RETURN

    I               = UpperPairE3(iPair)
    J               = UpperPairE1(iPair)
    nSpecies        = nSpecies_Coeff
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
    OpW_J           = OpacityWeights_Mod(J)

    DO iChannel = 1, 2
      IF ( .NOT. ChargedCellActive(iChannel,iX) ) CYCLE
      CALL InterpolateChargedLeptonScatteringTable_Pair &
        ( iChannel, I, J, 4, &
          ChargedCellIT(iChannel,iX), ChargedCellIH(iChannel,iX), ChargedCellSwap(iChannel,iX), &
          ChargedCellW(1,iChannel,iX), ChargedCellW(2,iChannel,iX), &
          ChargedCellW(3,iChannel,iX), ChargedCellW(4,iChannel,iX), &
          ChargedCellW(5,iChannel,iX), ChargedCellW(6,iChannel,iX), &
          KernelUnitScale, PhiPair )

      DO iS = 1, nSpecies
        ChargedChannel = (iChannel == 1 .AND. iS <= 2) .OR. (iChannel == 2 .AND. iS >= 3 .AND. iS <= 4)
        IF ( iChannel == 2 ) THEN
          iChiral = MERGE( iNuE, iNuE_Bar, MOD(iS, 2) == 1 )
          IF ( ChargedChannel ) iChiral = iS
        ELSE
          iChiral = MERGE( 1, 3, ChargedChannel ) + MERGE( 0, 1, MOD(iS, 2) == 1 )
        END IF
        IF ( iChiral == 1 ) THEN
          PhiVal = PhiPair(1)
        ELSE IF ( iChiral == 2 ) THEN
          PhiVal = PhiPair(2)
        ELSE IF ( iChiral == 3 ) THEN
          PhiVal = PhiPair(3)
        ELSE
          PhiVal = PhiPair(4)
        END IF
        LeptonScat_Tmp(I,J,iS,iChannel,iX) = PhiVal
        IF ( I == J ) THEN
          LeptonDiag_Tmp(J,iS,iChannel,iX) = PhiVal * OpW_J
        END IF
      END DO
    END DO
  END SUBROUTINE EvaluateLeptonicTableScat_UpperPair


  SUBROUTINE ComputeLeptonicDirectKernels_Pair &
    ( iX, iE1, iE3, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Evaluate direct (on-the-fly) general-lepton kernels for one
    ! (iX, iE1, iE3) tuple inside a COLLAPSE(3) parallel loop. Race-free writes.
    ! Skips NES when ReuseNonMuon=.TRUE., and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iE1, iE3
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(nE_G_Coeff*nSpecies_Coeff)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: KernelUnitScale, MuE_MeV, MuM_MeV, ReverseKernel
    REAL(DP) :: ScatPair(6,2), LFE_Pair(2), LFC_Pair(2), IMD_Pair(2), IMD_TransPair(2)
    LOGICAL  :: LeptonEnabled(5), DirectEnabled(5), LFC_IsTransposed
    INTEGER  :: nE_G, nSpecies, iChannel, iChiral, iFlavor, iES_1

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    DirectEnabled      = LeptonEnabled .AND. .NOT. UseLeptonTables_Mod
    IF ( .NOT. ANY(DirectEnabled) ) RETURN

    nE_G            = nE_G_Coeff
    nSpecies        = nSpecies_Coeff
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV         = MuE / MeV
    MuM_MeV         = MuM / MeV

    CALL CalculateGeneralLeptonKernelPair_L0 &
      ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), nSpecies, &
        T_MeV, MuE_MeV, MuM_MeV, DirectEnabled, KernelUnitScale, &
        ScatPair, LFE_Pair, LFC_Pair, LFC_IsTransposed, IMD_Pair, IMD_TransPair )

    IF ( iE1 >= iE3 ) THEN
      DO iChannel = 1, 2
        IF ( .NOT. DirectEnabled(iChannel) ) CYCLE
        LeptonScat_Tmp(iE3,iE1,1:nSpecies,iChannel,iX) = ScatPair(1:nSpecies,iChannel)
        IF ( iE1 == iE3 ) THEN
          LeptonDiag_Tmp(iE1,1:nSpecies,iChannel,iX) = ScatPair(1:nSpecies,iChannel) * OpacityWeights_Mod(iE1)
        END IF
      END DO
      IF ( DirectEnabled(5) ) THEN
        Flavor_Tmp(iE1,iE3,1:2,3,iX) = IMD_Pair(1:2)
        IF ( iE1 /= iE3 ) Flavor_Tmp(iE3,iE1,1:2,3,iX) = IMD_TransPair(1:2)
      END IF
    END IF

    IF ( DirectEnabled(3) ) THEN
      Flavor_Tmp(iE1,iE3,1:2,1,iX) = LFE_Pair(1:2)
    END IF
    IF ( DirectEnabled(4) ) THEN
      IF ( LFC_IsTransposed ) THEN
        Flavor_Tmp(iE3,iE1,1:2,2,iX) = LFC_Pair(1:2)
      ELSE
        Flavor_Tmp(iE1,iE3,1:2,2,iX) = LFC_Pair(1:2)
      END IF
    END IF

    ! Rare boundary case: reverse LFE/LFC at (iE1, iE3) when Dnu_0(iES_1) == 0.
    IF ( DirectEnabled(3) .OR. DirectEnabled(4) ) THEN
      DO iFlavor = 1, 2
        IF ( .NOT. DirectEnabled(2 + iFlavor) ) CYCLE
        DO iChiral = 1, 2
          iES_1 = (iChiral - 1) * nE_G + iE1
          IF ( Dnu_0(iES_1) /= 0.0_DP ) CYCLE
          CALL CalculateReverseFlavorKernelPair_L0 &
            ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), &
              T_MeV, MuE_MeV, MuM_MeV, iFlavor, iChiral, KernelUnitScale, ReverseKernel )
          IF ( .NOT. IsFiniteDP(ReverseKernel) .OR. ReverseKernel < 0.0_DP ) THEN
            Error = 4
            RETURN
          END IF
          FlavorRev_Tmp(iE1,iE3,iChiral,iFlavor,iX) = ReverseKernel
        END DO
      END DO
    END IF
  END SUBROUTINE ComputeLeptonicDirectKernels_Pair


  SUBROUTINE ComputeLeptonicDirectScatIMD_UpperPair &
    ( iX, iPair, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM )
    ! Evaluate direct (on-the-fly) upper-triangle general-lepton kernels (NES, NMS, IMD)
    ! for packed pair index iPair in 1..nUpperPairs_Mod (iE1 >= iE3) inside a COLLAPSE(2)
    ! GPU loop. Eliminates idle lower-triangle wavefront lanes and lowers VGPR pressure.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: iX, iPair
    LOGICAL,  INTENT(in) :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in) :: T_MeV, MuE, MuM

    REAL(DP) :: KernelUnitScale, MuE_MeV, MuM_MeV
    REAL(DP) :: ScatPair(6,2), IMD_Pair(2), IMD_TransPair(2)
    LOGICAL  :: EnableNES, EnableNMS, EnableIMD
    INTEGER  :: iE1, iE3, nSpecies, iChannel

    EnableNES = SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod &
                .AND. ( .NOT. ReuseNonMuon ) .AND. ( .NOT. UseLeptonTables_Mod(1) )
    EnableNMS = SpectralEnabled(iProc_NMS) .AND. ( .NOT. ReuseMuon ) .AND. ( .NOT. UseLeptonTables_Mod(2) )
    EnableIMD = SpectralEnabled(iProc_IMD) .AND. ( .NOT. ReuseMuon ) .AND. ( .NOT. UseLeptonTables_Mod(5) )
    IF ( .NOT. ( EnableNES .OR. EnableNMS .OR. EnableIMD ) ) RETURN

    iE1             = UpperPairE1(iPair)
    iE3             = UpperPairE3(iPair)
    nSpecies        = nSpecies_Coeff
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV         = MuE / MeV
    MuM_MeV         = MuM / MeV

    CALL CalculateGeneralLeptonScatIMDPair_L0 &
      ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), nSpecies, &
        T_MeV, MuE_MeV, MuM_MeV, EnableNES, EnableNMS, EnableIMD, &
        KernelUnitScale, ScatPair, IMD_Pair, IMD_TransPair )

    IF ( EnableNES ) THEN
      LeptonScat_Tmp(iE3,iE1,1:nSpecies,1,iX) = ScatPair(1:nSpecies,1)
      IF ( iE1 == iE3 ) LeptonDiag_Tmp(iE1,1:nSpecies,1,iX) = ScatPair(1:nSpecies,1) * OpacityWeights_Mod(iE1)
    END IF
    IF ( EnableNMS ) THEN
      LeptonScat_Tmp(iE3,iE1,1:nSpecies,2,iX) = ScatPair(1:nSpecies,2)
      IF ( iE1 == iE3 ) LeptonDiag_Tmp(iE1,1:nSpecies,2,iX) = ScatPair(1:nSpecies,2) * OpacityWeights_Mod(iE1)
    END IF
    IF ( EnableIMD ) THEN
      Flavor_Tmp(iE1,iE3,1:2,3,iX) = IMD_Pair(1:2)
      IF ( iE1 /= iE3 ) Flavor_Tmp(iE3,iE1,1:2,3,iX) = IMD_TransPair(1:2)
    END IF
  END SUBROUTINE ComputeLeptonicDirectScatIMD_UpperPair


  SUBROUTINE ComputeLeptonicDirectLFELFC_Pair &
    ( iX, iE1, iE3, SpectralEnabled, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Evaluate direct (on-the-fly) LFE and LFC kernels (and boundary reverse LFE/LFC
    ! when Dnu_0 == 0) for one (iX, iE1, iE3) tuple inside a COLLAPSE(3) GPU loop.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iE1, iE3
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(nE_G_Coeff*nSpecies_Coeff)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: KernelUnitScale, MuE_MeV, MuM_MeV, ReverseKernel
    REAL(DP) :: LFE_Pair(2), LFC_Pair(2)
    LOGICAL  :: EnableLFE, EnableLFC, LFC_IsTransposed
    INTEGER  :: nE_G, iChiral, iFlavor, iES_1

    Error     = 0
    EnableLFE = SpectralEnabled(iProc_LFE) .AND. ( .NOT. ReuseMuon ) .AND. ( .NOT. UseLeptonTables_Mod(3) )
    EnableLFC = SpectralEnabled(iProc_LFC) .AND. ( .NOT. ReuseMuon ) .AND. ( .NOT. UseLeptonTables_Mod(4) )
    IF ( .NOT. ( EnableLFE .OR. EnableLFC ) ) RETURN

    nE_G            = nE_G_Coeff
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV         = MuE / MeV
    MuM_MeV         = MuM / MeV

    CALL CalculateGeneralLeptonLFELFCPair_L0 &
      ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), &
        T_MeV, MuE_MeV, MuM_MeV, EnableLFE, EnableLFC, KernelUnitScale, &
        LFE_Pair, LFC_Pair, LFC_IsTransposed )

    IF ( EnableLFE ) THEN
      Flavor_Tmp(iE1,iE3,1:2,1,iX) = LFE_Pair(1:2)
    END IF
    IF ( EnableLFC ) THEN
      IF ( LFC_IsTransposed ) THEN
        Flavor_Tmp(iE3,iE1,1:2,2,iX) = LFC_Pair(1:2)
      ELSE
        Flavor_Tmp(iE1,iE3,1:2,2,iX) = LFC_Pair(1:2)
      END IF
    END IF

    DO iFlavor = 1, 2
      IF ( ( iFlavor == 1 .AND. .NOT. EnableLFE ) .OR. ( iFlavor == 2 .AND. .NOT. EnableLFC ) ) CYCLE
      DO iChiral = 1, 2
        iES_1 = (iChiral - 1) * nE_G + iE1
        IF ( Dnu_0(iES_1) /= 0.0_DP ) CYCLE
        CALL CalculateReverseFlavorKernelPair_L0 &
          ( iE1, iE3, EnergyMeV_G(iE1), EnergyMeV_G(iE3), &
            T_MeV, MuE_MeV, MuM_MeV, iFlavor, iChiral, KernelUnitScale, ReverseKernel )
        IF ( .NOT. IsFiniteDP(ReverseKernel) .OR. ReverseKernel < 0.0_DP ) THEN
          Error = 4
          RETURN
        END IF
        FlavorRev_Tmp(iE1,iE3,iChiral,iFlavor,iX) = ReverseKernel
      END DO
    END DO
  END SUBROUTINE ComputeLeptonicDirectLFELFC_Pair


  SUBROUTINE ComputeLeptonicDirectKernels_Point &
    ( iX, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Host-CPU helper: evaluates all enabled direct (on-the-fly) general-lepton
    ! kernels for point iX in one cache-resident grid call via CalculateGeneralLeptonKernels_L0,
    ! avoiding per-(iE1,iE3) call overhead while sharing identical physics with the GPU
    ! COLLAPSE(3) pair evaluator ComputeLeptonicDirectKernels_Pair.
    ! Skips NES when ReuseNonMuon=.TRUE., and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE.
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(nE_G_Coeff*nSpecies_Coeff)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: KernelUnitScale, MuE_MeV, MuM_MeV, ReverseKernel
    LOGICAL  :: LeptonEnabled(5), DirectEnabled(5)
    INTEGER  :: nE_G, nSpecies, iChannel, iS, iN_E, iE1, iE2, iChiral, iFlavor, iES_1

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    DirectEnabled      = LeptonEnabled .AND. .NOT. UseLeptonTables_Mod
    IF ( .NOT. ANY(DirectEnabled) ) RETURN

    nE_G            = nE_G_Coeff
    nSpecies        = nSpecies_Coeff
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV         = MuE / MeV
    MuM_MeV         = MuM / MeV

    DO iChannel = 1, 2
      IF ( DirectEnabled(iChannel) ) LeptonScat_Tmp(:,:,:,iChannel,iX) = 0.0_DP
    END DO
    DO iFlavor = 1, 3
      IF ( DirectEnabled(2 + iFlavor) ) Flavor_Tmp(:,:,:,iFlavor,iX) = 0.0_DP
    END DO

    CALL CalculateGeneralLeptonKernels_L0 &
      ( EnergyMeV_G, nE_G, nSpecies, T_MeV, MuE_MeV, MuM_MeV, &
        DirectEnabled, KernelUnitScale, &
        LeptonScat_Tmp(:,:,:,:,iX), Flavor_Tmp(:,:,:,:,iX) )

    DO iChannel = 1, 2
      IF ( .NOT. DirectEnabled(iChannel) ) CYCLE
      DO iS = 1, nSpecies
        DO iN_E = 1, nE_G
          LeptonDiag_Tmp(iN_E,iS,iChannel,iX) = LeptonScat_Tmp(iN_E,iN_E,iS,iChannel,iX) &
                                              * OpacityWeights_Mod(iN_E)
        END DO
      END DO
    END DO

    ! Rare boundary case: populate reverse LFE/LFC where Dnu_0(iES_1) == 0.
    IF ( DirectEnabled(3) .OR. DirectEnabled(4) ) THEN
      DO iFlavor = 1, 2
        IF ( .NOT. DirectEnabled(2 + iFlavor) ) CYCLE
        DO iChiral = 1, 2
          DO iE1 = 1, nE_G
            iES_1 = (iChiral - 1) * nE_G + iE1
            IF ( Dnu_0(iES_1) /= 0.0_DP ) CYCLE
            DO iE2 = 1, nE_G
              CALL CalculateReverseFlavorKernelPair_L0 &
                ( iE1, iE2, EnergyMeV_G(iE1), EnergyMeV_G(iE2), &
                  T_MeV, MuE_MeV, MuM_MeV, iFlavor, iChiral, KernelUnitScale, ReverseKernel )
              IF ( .NOT. IsFiniteDP(ReverseKernel) .OR. ReverseKernel < 0.0_DP ) THEN
                Error = 4
                RETURN
              END IF
              FlavorRev_Tmp(iE1,iE2,iChiral,iFlavor,iX) = ReverseKernel
            END DO
          END DO
        END DO
      END DO
    END IF
  END SUBROUTINE ComputeLeptonicDirectKernels_Point


  SUBROUTINE PrepareMuonEmAb2D_Point &
    ( iX, EmAbMuonEnabled, ReuseNonMuon, D, T, Ye, Ym, T_MeV, Error )
    ! Fetch nucleon effective masses, self-energies, and amplitude
    ! coefficients once per active point for method-2 2D muon charged-current absorption.
    ! Skipped when ReuseNonMuon=.TRUE. (bit-identical (T, Ye, Ye+Ym)).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: EmAbMuonEnabled, ReuseNonMuon
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym, T_MeV
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: MassN, MassP, SelfEnergyN, SelfEnergyP

    Error = 0
    IF ( .NOT. EmAbMuonEnabled .OR. ReuseNonMuon ) RETURN

    Error = 1
    IF ( EmAb_Muon_Method /= 2 ) RETURN
    IF ( .NOT. ALLOCATED(MuonCC_QuadratureNodes) .OR. .NOT. ALLOCATED(MuonCC_QuadratureWeights) ) RETURN
    IF ( SIZE(MuonCC_QuadratureNodes) /= nE_Muon_2D .OR. SIZE(MuonCC_QuadratureWeights) /= nE_Muon_2D ) RETURN
    IF ( ANY(MuonCCCorrections < 0) .OR. ANY(MuonCCCorrections > 1) ) RETURN

    CALL ComputeNeutronEffectiveMass_TABLE( D, T, Ye, Ym, MassN )
    CALL ComputeProtonEffectiveMass_TABLE ( D, T, Ye, Ym, MassP )
    CALL ComputeNeutronSelfEnergy_TABLE   ( D, T, Ye, Ym, SelfEnergyN )
    CALL ComputeProtonSelfEnergy_TABLE    ( D, T, Ye, Ym, SelfEnergyP )

    MassN       = MassN / MeV
    MassP       = MassP / MeV
    SelfEnergyN = SelfEnergyN / MeV
    SelfEnergyP = SelfEnergyP / MeV
    IF ( T_MeV <= 0.0_DP .OR. MIN(MassN, MassP) <= 0.0_DP ) RETURN

    Muon_MassN(iX) = MassN
    Muon_MassP(iX) = MassP
    Muon_UN(iX)    = SelfEnergyN
    Muon_UP(iX)    = SelfEnergyP
    CALL Calc_AmpCoeffs( MassN, MassP, SelfEnergyN, SelfEnergyP,  1.0_DP, MuonCCCorrections, Muon_Coeffs1(iX)  )
    CALL Calc_AmpCoeffs( MassP, MassN, SelfEnergyP, SelfEnergyN, -1.0_DP, MuonCCCorrections, Muon_Coeffs23(iX) )
    Error          = 0
  END SUBROUTINE PrepareMuonEmAb2D_Point


  SUBROUTINE ComputeMuonEmAb2DOpacity_Node &
    ( iX, iN_E, EmAbMuonEnabled, ReuseMuon, kT, T_MeV, MuM, MuN, MuP, Error )
    ! Evaluate method-2 2D muon charged-current absorption for one
    ! (iX, iN_E) energy node inside a COLLAPSE(2) parallel loop. Zero EOS calls.
    ! Skipped when ReuseMuon=.TRUE. (bit-identical (T, Ye, Ye+Ym, MuM)).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iN_E
    LOGICAL,  INTENT(in)  :: EmAbMuonEnabled, ReuseMuon
    REAL(DP), INTENT(in)  :: kT, T_MeV, MuM, MuN, MuP
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: MassN, MassP, SelfEnergyN, SelfEnergyP, MuNu, InvT_MeV, InvkT
    REAL(DP) :: Absorption(3), InputValue, Argument, Chirality, ScaledChi
    INTEGER  :: iChiral

    Error = 0
    IF ( .NOT. EmAbMuonEnabled .OR. ReuseMuon ) RETURN

    MassN       = Muon_MassN(iX)
    MassP       = Muon_MassP(iX)
    SelfEnergyN = Muon_UN(iX)
    SelfEnergyP = Muon_UP(iX)
    MuNu        = MuM - (MuN - MuP)
    InvT_MeV    = 1.0_DP / T_MeV
    InvkT       = 1.0_DP / kT

    CALL OpacityCC2D_Reactions( IncludeCorrections=MuonCCCorrections, Enu=EnergyMeV_G(iN_E), &
                                T=T_MeV, InvT=InvT_MeV, MuL=MuM / MeV, MuN=MuN / MeV, MuP=MuP / MeV, &
                                MassL=mmu, MassN=MassN, MassP=MassP, UN=SelfEnergyN, UP=SelfEnergyP, &
                                Coeffs1=Muon_Coeffs1(iX), Coeffs23=Muon_Coeffs23(iX), &
                                nQuad=nE_Muon_2D, &
                                Nodes=MuonCC_QuadratureNodes, Weights=MuonCC_QuadratureWeights, &
                                Absorption=Absorption, Error=Error )
    IF ( Error /= 0 ) RETURN

    DO iChiral = 1, 2
      Chirality  = MERGE( 1.0_DP, -1.0_DP, iChiral == 1 )
      InputValue = MERGE( Absorption(1), Absorption(2) + Absorption(3), iChiral == 1 )
      Argument   = (Chirality * MuNu - Energy_G(iN_E)) * InvkT
      IF ( .NOT. FermiScalingInRange( InputValue, Argument ) ) THEN
        Error = 4
        RETURN
      END IF
      ScaledChi = DivideByFermiDirac( InputValue, Argument )
      IF ( ScaledChi > HUGE(1.0_DP) * Centimeter ) THEN
        Error = 4
        RETURN
      END IF
      Chi_Muon(iN_E,iChiral,iX) = ScaledChi / Centimeter
    END DO

    Error = 0
  END SUBROUTINE ComputeMuonEmAb2DOpacity_Node


  SUBROUTINE ComputeMuonEmAb2DReaction_Node &
    ( iX, iN_E, iReaction, EmAbMuonEnabled, ReuseMuon, T_MeV, MuM, MuN, MuP, Error )
    ! Evaluate a single method-2 2D muon charged-current reaction (iReaction = 1, 2, or 3)
    ! for one (iX, iN_E, iReaction) tuple inside a COLLAPSE(3) GPU loop. Stores raw
    ! absorption in MuonAbs2D_Tmp(iReaction, iN_E, iX) for CombineMuonEmAb2D_Point.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iN_E, iReaction
    LOGICAL,  INTENT(in)  :: EmAbMuonEnabled, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuM, MuN, MuP
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: InvT_MeV, Absorption

    Error = 0
    IF ( .NOT. EmAbMuonEnabled .OR. ReuseMuon ) RETURN

    InvT_MeV = 1.0_DP / T_MeV
    IF ( iReaction == 1 ) THEN
      CALL OpacityCC2D_SingleReaction &
        ( IncludeCorrections=MuonCCCorrections, ReactionIndex=1, Enu=EnergyMeV_G(iN_E), &
          T=T_MeV, InvT=InvT_MeV, MuL=MuM / MeV, MuN=MuN / MeV, MuP=MuP / MeV, &
          MassL=mmu, MassN=Muon_MassN(iX), MassP=Muon_MassP(iX), &
          UN=Muon_UN(iX), UP=Muon_UP(iX), Coeffs=Muon_Coeffs1(iX), &
          nQuad=nE_Muon_2D, Nodes=MuonCC_QuadratureNodes, Weights=MuonCC_QuadratureWeights, &
          Absorption=Absorption, Error=Error )
    ELSE
      CALL OpacityCC2D_SingleReaction &
        ( IncludeCorrections=MuonCCCorrections, ReactionIndex=iReaction, Enu=EnergyMeV_G(iN_E), &
          T=T_MeV, InvT=InvT_MeV, MuL=MuM / MeV, MuN=MuN / MeV, MuP=MuP / MeV, &
          MassL=mmu, MassN=Muon_MassN(iX), MassP=Muon_MassP(iX), &
          UN=Muon_UN(iX), UP=Muon_UP(iX), Coeffs=Muon_Coeffs23(iX), &
          nQuad=nE_Muon_2D, Nodes=MuonCC_QuadratureNodes, Weights=MuonCC_QuadratureWeights, &
          Absorption=Absorption, Error=Error )
    END IF
    IF ( Error /= 0 ) RETURN
    MuonAbs2D_Tmp(iReaction,iN_E,iX) = Absorption
  END SUBROUTINE ComputeMuonEmAb2DReaction_Node


  SUBROUTINE CombineMuonEmAb2D_Point &
    ( iX, EmAbMuonEnabled, ReuseMuon, kT, MuM, MuN, MuP, Error )
    ! Combine per-reaction 2D muon absorption MuonAbs2D_Tmp(1:3,1:nE_G,iX) with
    ! detailed-balance scaling DivideByFermiDirac into Chi_Muon(1:nE_G,1:2,iX).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: EmAbMuonEnabled, ReuseMuon
    REAL(DP), INTENT(in)  :: kT, MuM, MuN, MuP
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: MuNu, InvkT, InputValue, Argument, Chirality, ScaledChi
    INTEGER  :: iN_E, iChiral

    Error = 0
    IF ( .NOT. EmAbMuonEnabled .OR. ReuseMuon ) RETURN

    MuNu  = MuM - (MuN - MuP)
    InvkT = 1.0_DP / kT
    DO iN_E = 1, nE_G_Coeff
      DO iChiral = 1, 2
        Chirality  = MERGE( 1.0_DP, -1.0_DP, iChiral == 1 )
        InputValue = MERGE( MuonAbs2D_Tmp(1,iN_E,iX), &
                            MuonAbs2D_Tmp(2,iN_E,iX) + MuonAbs2D_Tmp(3,iN_E,iX), iChiral == 1 )
        Argument   = (Chirality * MuNu - Energy_G(iN_E)) * InvkT
        IF ( .NOT. FermiScalingInRange( InputValue, Argument ) ) THEN
          Error = 4
          RETURN
        END IF
        ScaledChi = DivideByFermiDirac( InputValue, Argument )
        IF ( ScaledChi > HUGE(1.0_DP) * Centimeter ) THEN
          Error = 4
          RETURN
        END IF
        Chi_Muon(iN_E,iChiral,iX) = ScaledChi / Centimeter
      END DO
    END DO
  END SUBROUTINE CombineMuonEmAb2D_Point


  SUBROUTINE AssembleCollisionRates_Point &
    ( iX, D, T, BoundMuonCoefficients, CollectProcessSources, &
      ElectronActive, MuonActive, EmAbECIsoEnabled, SpectralEnabled, W2_Node, &
      Dnu_0, OneMinusDnu_0, Log_F0, Log_OneMinusF0, EqIsZero, &
      MuE, MuM, kT, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProc, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      RatesReady, ActualCoefficients, ValuesReady, Error )
    ! Pure-algebra rate assembly and detailed-balance bounding for point iX (ZERO EOS, ZERO WeakLib,
    ! ZERO Opacity table calls). Copies Chi_Muon into Chi, assembles general-lepton
    ! rates (NES, NMS, LFE, LFC, IMD) and diagonals, applies BoundMuonCollisionCoefficients,
    ! and combines total collision rate arrays.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, CollectProcessSources
    LOGICAL,  INTENT(in)    :: ElectronActive, MuonActive
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Log_F0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Log_OneMinusF0(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: MuE, MuM, kT
    REAL(DP), INTENT(inout) :: Chi(nE_G_Coeff*nSpecies_Coeff), Sigma(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: ScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: PairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: FlavorGain(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: FlavorLoss(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalPairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(out)   :: TotalFlavScatGain(nE_G_Coeff,nE_G_Coeff,2)
    REAL(DP), INTENT(out)   :: TotalFlavScatLoss(nE_G_Coeff,nE_G_Coeff,2)
    REAL(DP), INTENT(inout) :: SigmaByProc(nE_G_Coeff*nSpecies_Coeff,nC)
    LOGICAL,  INTENT(out)   :: PreserveIMDProduction, HasCombinedRates
    LOGICAL,  INTENT(out)   :: HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(inout) :: RatesReady, ActualCoefficients, ValuesReady
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: wE2, Dnu_0_Ratio_2, InputLoss, KernelVal, EventRatio, NodeMinFloor
    REAL(DP) :: TargetMuE, TargetMuM
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2), LeptonEnabled(5)
    INTEGER  :: nE_G, nSpecies, nES, iE1, iE2, iS, iS1, iS2, iChiral, iES_1, iES_2, iES, iChannel

    Error    = 1
    nE_G     = nE_G_Coeff
    nSpecies = nSpecies_Coeff
    nES      = nE_G * nSpecies
    IF ( SIZE(W2_Node) /= nES ) RETURN

    IF ( EmAbECIsoEnabled(2) .AND. nSpecies >= 4 ) THEN
      Chi(2*nE_G+1:3*nE_G) = Chi_Muon(1:nE_G,1,iX)
      Chi(3*nE_G+1:4*nE_G) = Chi_Muon(1:nE_G,2,iX)
    END IF

    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD)

    IF ( ANY(LeptonEnabled) ) THEN
      NodeMinFloor = SQRT( TINY( 1.0_DP ) )
      DO iES = 1, nES
        IF ( .NOT. EqIsZero(iES) .AND. Dnu_0(iES) >= NodeMinFloor .AND. Dnu_0(iES) <= 1.0_DP &
             .AND. OneMinusDnu_0(iES) >= NodeMinFloor .AND. OneMinusDnu_0(iES) <= 1.0_DP ) THEN
          Dnu_0_Ratio(iES,iX)    = Dnu_0(iES) / OneMinusDnu_0(iES)
          InvDnu_0_Ratio(iES,iX) = OneMinusDnu_0(iES) / Dnu_0(iES)
        ELSE
          Dnu_0_Ratio(iES,iX)    = 0.0_DP
          InvDnu_0_Ratio(iES,iX) = 0.0_DP
        END IF
      END DO

      IF ( LeptonEnabled(1) ) THEN
        CALL AssembleScatteringRates &
          ( iScat_NES, nSpecies, .TRUE., .FALSE., CollectProcessSources, 1.0_DP, LeptonScat_Tmp(:,:,:,1,iX), &
            Couplings_Mod, W2_Node, OpacityWeights_Mod, Energy_G, T, &
            Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio(1:nES,iX), InvDnu_0_Ratio(1:nES,iX), &
            ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(2) ) THEN
        CALL AssembleScatteringRates &
          ( iScat_NMS, nSpecies, .TRUE., .FALSE., CollectProcessSources, 1.0_DP, LeptonScat_Tmp(:,:,:,2,iX), &
            Couplings_Mod, W2_Node, OpacityWeights_Mod, Energy_G, T, &
            Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio(1:nES,iX), InvDnu_0_Ratio(1:nES,iX), &
            ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(3) .AND. nSpecies >= 4 ) THEN
        CALL AssembleFlavorTransferRates &
          ( iX, iFlav_LFE, W2_Node, Dnu_0, OneMinusDnu_0, EqIsZero, &
            Dnu_0_Ratio(1:nES,iX), InvDnu_0_Ratio(1:nES,iX), FlavorGain, FlavorLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(4) .AND. nSpecies >= 4 ) THEN
        CALL AssembleFlavorTransferRates &
          ( iX, iFlav_LFC, W2_Node, Dnu_0, OneMinusDnu_0, EqIsZero, &
            Dnu_0_Ratio(1:nES,iX), InvDnu_0_Ratio(1:nES,iX), FlavorGain, FlavorLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      ! Skip redundant pre-assembly of IMD when BoundMuonCollisionCoefficients will
      ! immediately overwrite FlavorGain/Loss(:,:,:,iFlav_IMD) from Flavor_Tmp.
      IF ( LeptonEnabled(5) .AND. nSpecies >= 4 .AND. .NOT. BoundMuonCoefficients ) THEN
        DO iChiral = 1, 2
          iS1 = iChiral
          iS2 = 5 - iChiral
          DO iE2 = 1, nE_G
            iES_2    = (iS2 - 1) * nE_G + iE2
            wE2      = OpacityWeights_Mod(iE2)
            Dnu_0_Ratio_2 = Dnu_0_Ratio(iES_2,iX)
            DO iE1 = 1, nE_G
              iES_1     = (iS1 - 1) * nE_G + iE1
              KernelVal = Flavor_Tmp(iE1,iE2,3-iChiral,iFlav_IMD,iX)
              IF ( KernelVal == 0.0_DP ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                CYCLE
              END IF
              IF ( KernelVal < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss  = KernelVal * (W2_Node(iES_1) * wE2)
              EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio_2
              IF ( EventRatio >= TINY(1.0_DP) .AND. IsFiniteDP(EventRatio) &
                   .AND. IsFiniteDP(InputLoss * EventRatio) ) THEN
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = InputLoss * EventRatio
              ELSE
                PairZero(1)          = EqIsZero(iES_1)
                PairZero(2)          = EqIsZero(iES_2)
                PairDnu_0(1)         = Dnu_0(iES_1)
                PairDnu_0(2)         = Dnu_0(iES_2)
                PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
                PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
                CALL BalanceReactionPair &
                  ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD), FlavorLoss(iE1,iE2,iChiral,iFlav_IMD), Error )
                IF ( Error /= 0 ) RETURN
              END IF
            END DO
          END DO
        END DO
      END IF

      ! General-lepton scattering diagonal angular opacities (NES / NMS)
      DO iChannel = 1, 2
        IF ( .NOT. LeptonEnabled(iChannel) ) CYCLE
        DO iS = 1, nSpecies
          DO iE1 = 1, nE_G
            iES = (iS - 1) * nE_G + iE1
            IF ( CollectProcessSources ) THEN
              IF ( iChannel == 1 ) SigmaByProc(iES,iC_NES) = LeptonDiag_Tmp(iE1,iS,iChannel,iX)
              IF ( iChannel == 2 ) SigmaByProc(iES,iC_NMS) = LeptonDiag_Tmp(iE1,iS,iChannel,iX)
            END IF
            Sigma(iES) = Sigma(iES) + LeptonDiag_Tmp(iE1,iS,iChannel,iX)
          END DO
        END DO
      END DO
    END IF

    PreserveIMDProduction = BoundMuonCoefficients
    IF ( BoundMuonCoefficients .AND. nSpecies >= 4 ) THEN
      TargetMuE = MERGE( MuE, 0.0_DP, ElectronActive .AND. (D / (Gram / Centimeter**3) >= Eos_MinD) )
      TargetMuM = MERGE( MuM, 0.0_DP, MuonActive )
      CALL BoundMuonCollisionCoefficients &
        ( iX, nE_G, nSpecies, TargetMuE, TargetMuM, kT, &
          W2_Node, Dnu_0, OneMinusDnu_0, Log_F0, Log_OneMinusF0, &
          Flavor_Tmp(:,:,:,iFlav_IMD,iX), SpectralEnabled(iProc_IMD), &
          Chi, FlavorGain, FlavorLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! TotalScatGain/Loss and TotalPairGain/Loss are already accumulated directly;
    ! combine LFE + LFC into TotalFlavScatGain/Loss when muons are active.
    HasAnyScat = SpectralEnabled(iProc_NNS) .OR. SpectralEnabled(iProc_NES) .OR. SpectralEnabled(iProc_NMS)
    HasAnyPair = SpectralEnabled(iProc_Pair) .OR. SpectralEnabled(iProc_NuPair) .OR. SpectralEnabled(iProc_Brem)
    HasAnyFlavScat = ( nSpecies >= 4 ) .AND. ( SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) )
    IF ( HasAnyFlavScat ) THEN
      IF ( SpectralEnabled(iProc_LFE) .AND. SpectralEnabled(iProc_LFC) ) THEN
        TotalFlavScatGain = FlavorGain(:,:,:,iFlav_LFE) + FlavorGain(:,:,:,iFlav_LFC)
        TotalFlavScatLoss = FlavorLoss(:,:,:,iFlav_LFE) + FlavorLoss(:,:,:,iFlav_LFC)
      ELSE IF ( SpectralEnabled(iProc_LFE) ) THEN
        TotalFlavScatGain = FlavorGain(:,:,:,iFlav_LFE)
        TotalFlavScatLoss = FlavorLoss(:,:,:,iFlav_LFE)
      ELSE
        TotalFlavScatGain = FlavorGain(:,:,:,iFlav_LFC)
        TotalFlavScatLoss = FlavorLoss(:,:,:,iFlav_LFC)
      END IF
    END IF
    HasCombinedRates = .TRUE.

    RatesReady         = .TRUE.
    ActualCoefficients = .TRUE.
    ValuesReady        = .TRUE.
    Error              = 0
  END SUBROUTINE AssembleCollisionRates_Point


  SUBROUTINE AssembleScatteringRates &
    ( iScattering, nKernelComp, IsPerSpecies, UseCouplings, CollectProcessSources, KernelScale, Kernel, Couplings, &
      W2_Node, OpacityWeights, Energy, T, Dnu_0, OneMinusDnu_0, EqIsZero, &
      Dnu_0_Ratio_Loc, InvDnu_0_Ratio_Loc, ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
    ! Shared assembly for within-species scattering (NNS, general/legacy NES, NMS).
    ! Accumulates directly into TotalScatGain/Loss; populates per-process ScatGain/Loss
    ! only when CollectProcessSources=.TRUE.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iScattering, nKernelComp
    LOGICAL,  INTENT(in)    :: IsPerSpecies, UseCouplings, CollectProcessSources
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(nE_G_Coeff,nE_G_Coeff,nKernelComp)
    REAL(DP), INTENT(in)    :: Couplings(2,nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: OpacityWeights(nE_G_Coeff), Energy(nE_G_Coeff), T
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0_Ratio_Loc(nE_G_Coeff*nSpecies_Coeff), InvDnu_0_Ratio_Loc(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: ScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nSpecies, iS, iE1, iE2, iES_1, iES_2, iComponent
    REAL(DP) :: Coup_1, Coup_2, wE2, InvDnu_0_Ratio_2, K1, K2, InputLoss, InputGain, DetailedBalanceRatio, GainVal, LossVal
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2)

    nE_G     = SIZE(Energy)
    nSpecies = SIZE(Couplings, 2)
    DO iS = 1, nSpecies
      iComponent = 1 + MOD(iS + 1, 2)
      Coup_1     = Couplings(1,iS)
      Coup_2     = Couplings(2,iS)
      DO iE2 = 1, nE_G - 1
        iES_2       = (iS - 1) * nE_G + iE2
        wE2         = OpacityWeights(iE2)
        InvDnu_0_Ratio_2 = InvDnu_0_Ratio_Loc(iES_2)
        DO iE1 = iE2 + 1, nE_G
          iES_1 = (iS - 1) * nE_G + iE1
          IF ( IsPerSpecies ) THEN
            K1 = Kernel(iE2,iE1,iS)
            IF ( K1 < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = K1 * (W2_Node(iES_1) * wE2)
          ELSE IF ( UseCouplings ) THEN
            InputLoss = 0.0_DP
            IF ( Coup_1 /= 0.0_DP ) THEN
              K1 = Kernel(iE2,iE1,1)
              IF ( K1 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((K1 * Coup_1) * KernelScale) * (W2_Node(iES_1) * wE2)
            END IF
            IF ( Coup_2 /= 0.0_DP ) THEN
              K2 = Kernel(iE2,iE1,2)
              IF ( K2 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((K2 * Coup_2) * KernelScale) * (W2_Node(iES_1) * wE2)
            END IF
          ELSE
            K1 = Kernel(iE2,iE1,iComponent)
            IF ( K1 < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = (K1 * KernelScale) * (W2_Node(iES_1) * wE2)
          END IF

          IF ( Dnu_0_Ratio_Loc(iES_1) > 0.0_DP .AND. InvDnu_0_Ratio_2 > 0.0_DP &
               .AND. IsFiniteDP(Dnu_0_Ratio_Loc(iES_1) * InvDnu_0_Ratio_2) &
               .AND. IsFiniteDP(InputLoss * (Dnu_0_Ratio_Loc(iES_1) * InvDnu_0_Ratio_2)) ) THEN
            LossVal = InputLoss
            GainVal = InputLoss * (Dnu_0_Ratio_Loc(iES_1) * InvDnu_0_Ratio_2)
          ELSE
            InputGain = 0.0_DP
            IF ( Dnu_0(iES_1) == 0.0_DP .AND. Dnu_0(iES_2) == 0.0_DP ) THEN
              DetailedBalanceRatio = DiscreteScatteringBalance( 0.0_DP, 0.0_DP, Energy(iE2), Energy(iE1), T )
              InputGain            = InputLoss * DetailedBalanceRatio
            END IF
            PairZero(1)          = EqIsZero(iES_1)
            PairZero(2)          = EqIsZero(iES_2)
            PairDnu_0(1)         = Dnu_0(iES_1)
            PairDnu_0(2)         = Dnu_0(iES_2)
            PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
            PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
            CALL BalanceReactionPair &
              ( .FALSE., .FALSE., PairZero, InputGain, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
                GainVal, LossVal, Error )
            IF ( Error /= 0 ) RETURN
          END IF
          TotalScatGain(iE1,iE2,iS) = TotalScatGain(iE1,iE2,iS) + GainVal
          TotalScatLoss(iE1,iE2,iS) = TotalScatLoss(iE1,iE2,iS) + LossVal
          IF ( CollectProcessSources ) THEN
            ScatGain(iE1,iE2,iS,iScattering) = GainVal
            ScatLoss(iE1,iE2,iS,iScattering) = LossVal
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssembleScatteringRates


  SUBROUTINE AssemblePairRates &
    ( iPairChannel, UseCouplings, CollectProcessSources, KernelScale, Kernel, Couplings, &
      W2_Node, OpacityWeights, Dnu_0, OneMinusDnu_0, EqIsZero, Dnu_0_Ratio_Loc, &
      PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
    ! Shared assembly for within-family pair processes (Pair, NuPair, Brem).
    ! Accumulates directly into TotalPairGain/Loss; populates per-process PairGain/Loss
    ! only when CollectProcessSources=.TRUE.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iPairChannel
    LOGICAL,  INTENT(in)    :: UseCouplings, CollectProcessSources
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(nE_G_Coeff,nE_G_Coeff,2)
    REAL(DP), INTENT(in)    :: Couplings(2,nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: W2_Node(nE_G_Coeff*nSpecies_Coeff), OpacityWeights(nE_G_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0_Ratio_Loc(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: PairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: TotalPairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nFamilies, iFamily, iS1, iS2, iE1, iE2, iES_1, iES_2, iE_Lo, iE_Hi, k1, k2
    REAL(DP) :: Coup_1, Coup_2, wE2, Dnu_0_Ratio_2, KVal, KVal2, InputLoss, EventRatio, GainVal, LossVal
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2)

    nE_G      = SIZE(OpacityWeights)
    nFamilies = SIZE(Couplings, 2) / 2
    DO iFamily = 1, nFamilies
      iS1    = 2 * iFamily - 1
      iS2    = 2 * iFamily
      Coup_1 = Couplings(1,iS1)
      Coup_2 = Couplings(2,iS1)
      DO iE2 = 1, nE_G
        iES_2    = (iS2 - 1) * nE_G + iE2
        wE2      = OpacityWeights(iE2)
        Dnu_0_Ratio_2 = Dnu_0_Ratio_Loc(iES_2)
        DO iE1 = 1, nE_G
          iES_1 = (iS1 - 1) * nE_G + iE1
          iE_Lo = MIN(iE1, iE2)
          iE_Hi = MAX(iE1, iE2)
          IF ( UseCouplings ) THEN
            k1 = MERGE( 2, 1, iE2 > iE1 )
            k2 = 3 - k1
            InputLoss = 0.0_DP
            IF ( Coup_1 /= 0.0_DP ) THEN
              KVal = Kernel(iE_Lo,iE_Hi,k1)
              IF ( KVal < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((KVal * Coup_1) * KernelScale) * (W2_Node(iES_1) * wE2)
            END IF
            IF ( Coup_2 /= 0.0_DP ) THEN
              KVal2 = Kernel(iE_Lo,iE_Hi,k2)
              IF ( KVal2 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((KVal2 * Coup_2) * KernelScale) * (W2_Node(iES_1) * wE2)
            END IF
          ELSE
            KVal = Kernel(iE_Lo,iE_Hi,1)
            IF ( KVal < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = (KVal * KernelScale) * (W2_Node(iES_1) * wE2)
          END IF

          EventRatio = Dnu_0_Ratio_Loc(iES_1) * Dnu_0_Ratio_2
          IF ( EventRatio >= TINY(1.0_DP) .AND. IsFiniteDP(EventRatio) &
               .AND. IsFiniteDP(InputLoss * EventRatio) ) THEN
            LossVal = InputLoss
            GainVal = InputLoss * EventRatio
          ELSE
            PairZero(1)          = EqIsZero(iES_1)
            PairZero(2)          = EqIsZero(iES_2)
            PairDnu_0(1)         = Dnu_0(iES_1)
            PairDnu_0(2)         = Dnu_0(iES_2)
            PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
            PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
            CALL BalanceReactionPair &
              ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
                GainVal, LossVal, Error )
            IF ( Error /= 0 ) RETURN
          END IF
          TotalPairGain(iE1,iE2,iFamily) = TotalPairGain(iE1,iE2,iFamily) + GainVal
          TotalPairLoss(iE1,iE2,iFamily) = TotalPairLoss(iE1,iE2,iFamily) + LossVal
          IF ( CollectProcessSources ) THEN
            PairGain(iE1,iE2,iFamily,iPairChannel) = GainVal
            PairLoss(iE1,iE2,iFamily,iPairChannel) = LossVal
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssemblePairRates


  SUBROUTINE AssembleFlavorTransferRates &
    ( iX, iFlavorChannel, W2_Node, Dnu_0, OneMinusDnu_0, EqIsZero, &
      Dnu_0_Ratio_Loc, InvDnu_0_Ratio_Loc, FlavorGain, FlavorLoss, Error )
    ! Shared pure-algebra assembly for cross-family LFE and LFC flavor transfer
    ! (PreserveGain = .TRUE.), using precomputed Flavor_Tmp and FlavorRev_Tmp.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iFlavorChannel
    REAL(DP), INTENT(in)    :: W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0_Ratio_Loc(nE_G_Coeff*nSpecies_Coeff), InvDnu_0_Ratio_Loc(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: FlavorGain(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: FlavorLoss(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, iChiral, iS1, iS2, iE1, iE2, iES_1, iES_2
    REAL(DP) :: wE2, Dnu_0_Ratio_2, KernelVal, Weight, InputGain, InputLoss
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2)

    nE_G = nE_G_Coeff
    DO iChiral = 1, 2
      iS1 = iChiral
      iS2 = iChiral + 2
      DO iE2 = 1, nE_G
        iES_2    = (iS2 - 1) * nE_G + iE2
        wE2      = OpacityWeights_Mod(iE2)
        Dnu_0_Ratio_2 = Dnu_0_Ratio_Loc(iES_2)
        DO iE1 = 1, nE_G
          iES_1     = (iS1 - 1) * nE_G + iE1
          KernelVal = Flavor_Tmp(iE2,iE1,iChiral,iFlavorChannel,iX)
          IF ( KernelVal == 0.0_DP .AND. Dnu_0(iES_1) /= 0.0_DP ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlavorChannel) = 0.0_DP
            FlavorLoss(iE1,iE2,iChiral,iFlavorChannel) = 0.0_DP
            CYCLE
          END IF
          IF ( KernelVal < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          Weight    = W2_Node(iES_1) * wE2
          InputGain = KernelVal * Weight
          IF ( InvDnu_0_Ratio_Loc(iES_1) > 0.0_DP .AND. Dnu_0_Ratio_2 > 0.0_DP &
               .AND. IsFiniteDP(InvDnu_0_Ratio_Loc(iES_1) * Dnu_0_Ratio_2) &
               .AND. IsFiniteDP(InputGain * (InvDnu_0_Ratio_Loc(iES_1) * Dnu_0_Ratio_2)) ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlavorChannel) = InputGain
            FlavorLoss(iE1,iE2,iChiral,iFlavorChannel) = InputGain * (InvDnu_0_Ratio_Loc(iES_1) * Dnu_0_Ratio_2)
          ELSE
            InputLoss = 0.0_DP
            IF ( Dnu_0(iES_1) == 0.0_DP ) THEN
              InputLoss = FlavorRev_Tmp(iE1,iE2,iChiral,iFlavorChannel,iX) * Weight
              IF ( .NOT. IsFiniteDP(InputLoss) ) THEN
                Error = 4
                RETURN
              END IF
            END IF
            PairZero(1)          = EqIsZero(iES_1)
            PairZero(2)          = EqIsZero(iES_2)
            PairDnu_0(1)         = Dnu_0(iES_1)
            PairDnu_0(2)         = Dnu_0(iES_2)
            PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
            PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
            CALL BalanceReactionPair &
              ( .FALSE., .TRUE., PairZero, InputGain, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
                FlavorGain(iE1,iE2,iChiral,iFlavorChannel), FlavorLoss(iE1,iE2,iChiral,iFlavorChannel), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssembleFlavorTransferRates


  SUBROUTINE AddScatteringDiagonal &
    ( Process, Kernel, Couplings, KernelScale, OpacityWeights, CollectDiag, iColDiag, Sigma, SigmaByProc )
    ! Accumulate NNS or legacy-NES diagonal angular loss into Sigma (and SigmaByProc when enabled).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: Process, iColDiag
    LOGICAL,  INTENT(in)    :: CollectDiag
    REAL(DP), INTENT(in)    :: Kernel(nE_G_Coeff,nE_G_Coeff,2), Couplings(2,nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: KernelScale, OpacityWeights(nE_G_Coeff)
    REAL(DP), INTENT(inout) :: Sigma(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: SigmaByProc(nE_G_Coeff*nSpecies_Coeff,nC)

    REAL(DP) :: DiagVal
    INTEGER  :: nE_G, nSpecies, iS, iN_E, iES, iComponent

    nE_G     = SIZE(OpacityWeights)
    nSpecies = SIZE(Couplings, 2)
    DO iS = 1, nSpecies
      iComponent = 1 + MOD(iS + 1, 2)
      DO iN_E = 1, nE_G
        iES = (iS - 1) * nE_G + iN_E
        IF ( Process == iProc_NES ) THEN
          DiagVal = ( (Kernel(iN_E,iN_E,1) * Couplings(1,iS) + Kernel(iN_E,iN_E,2) * Couplings(2,iS)) * KernelScale ) &
                    * OpacityWeights(iN_E)
        ELSE
          DiagVal = (Kernel(iN_E,iN_E,iComponent) * KernelScale) * OpacityWeights(iN_E)
        END IF
        IF ( CollectDiag ) SigmaByProc(iES,iColDiag) = DiagVal
        Sigma(iES) = Sigma(iES) + DiagVal
      END DO
    END DO
  END SUBROUTINE AddScatteringDiagonal


  SUBROUTINE ComputeBremKernel( D, T, Ye, Ym, Log10T, KernelWorkspace, Kernel, Error )
    ! Assemble pp, nn, and mixed free-nucleon bremsstrahlung kernels.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, Log10T
    REAL(DP), INTENT(inout) :: KernelWorkspace(nE_G_Coeff,nE_G_Coeff)
    REAL(DP), INTENT(out)   :: Kernel(nE_G_Coeff,nE_G_Coeff)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP), PARAMETER :: BremPairWeight_np = 28.0_DP / 3.0_DP
    REAL(DP) :: Fractions(3), Coordinate(2), BremPairWeight
    INTEGER  :: iPairChannel

    Kernel = 0.0_DP
    CALL ComputeProtonMassFraction_TABLE ( D, T, Ye, Ym, Fractions(1) )
    CALL ComputeNeutronMassFraction_TABLE( D, T, Ye, Ym, Fractions(2) )
    IF ( Fractions(1) < 0.0_DP .OR. Fractions(2) < 0.0_DP ) THEN
      Error = 1
      RETURN
    END IF
    Fractions(3)  = SQRT(Fractions(1)) * SQRT(Fractions(2))
    Coordinate(2) = Log10T

    DO iPairChannel = 1, 3
      IF ( Fractions(iPairChannel) == 0.0_DP ) CYCLE
      Coordinate(1) = LOG10( D * Fractions(iPairChannel) / (Gram / Centimeter**3) )
      CALL ComputeAlignedOpacityTable( Process=5, Component=1, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=KernelWorkspace, Error=Error )
      IF ( Error /= 0 ) RETURN
      IF ( iPairChannel == 3 ) THEN
        BremPairWeight = BremPairWeight_np
      ELSE
        BremPairWeight = 1.0_DP
      END IF
      Kernel = Kernel + BremPairWeight * KernelWorkspace
    END DO
    Error = 0
  END SUBROUTINE ComputeBremKernel


  SUBROUTINE ComputeNESPairNuPairKernels &
    ( Process, kT, Log10T, HaveMuE, HaveMuNP, MuE, MuN, MuP, Kernel, Error )
    ! Evaluate aligned table kernels for legacy NES (2), Pair (3), or NuPair (4)
    ! using precomputed chemical potentials (zero EOS calls).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: Process
    REAL(DP), INTENT(in)  :: kT, Log10T
    LOGICAL,  INTENT(in)  :: HaveMuE, HaveMuNP
    REAL(DP), INTENT(in)  :: MuE, MuN, MuP
    REAL(DP), INTENT(out) :: Kernel(nE_G_Coeff,nE_G_Coeff,2)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Mu_Table, Coordinate(2)
    INTEGER  :: iComponent, iTable
    LOGICAL  :: SwapComponents

    Kernel = 0.0_DP
    IF ( .NOT. HaveMuE .OR. ( Process == iProc_NuPair .AND. .NOT. HaveMuNP ) ) THEN
      Error = 1
      RETURN
    END IF

    Mu_Table = MuE
    IF ( Process == iProc_NuPair ) Mu_Table = MuE + MuP - MuN
    SwapComponents = (Process == iProc_NuPair) .AND. (Mu_Table < 0.0_DP)
    IF ( SwapComponents ) Mu_Table = -Mu_Table
    IF ( Mu_Table <= 0.0_DP ) THEN
      Error = 2
      RETURN
    END IF

    Coordinate(1) = Log10T
    Coordinate(2) = LOG10(Mu_Table / kT)
    DO iComponent = 1, 2
      iTable = MERGE( 3 - iComponent, iComponent, SwapComponents )
      CALL ComputeAlignedOpacityTable( Process=Process, Component=iTable, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=Kernel(:,:,iComponent), Error=Error )
      IF ( Error /= 0 ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeNESPairNuPairKernels


  SUBROUTINE ComputeNNSKernels &
    ( iX, D, T, Ye, Ym, Log10T, HaveMuNP, MuN, MuP, Error )
    ! Assemble neutron and proton NNS kernels with weak-magnetism and many-body corrections
    ! using precomputed (MuN, MuP) with zero EOS calls.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym, Log10T
    LOGICAL,  INTENT(in)  :: HaveMuNP
    REAL(DP), INTENT(in)  :: MuN, MuP
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Coordinate(2), Response, WM1, WM2, Val
    INTEGER  :: nE_G, iNucleon, iE1, iE2, TableComp

    nE_G = nE_G_Coeff
    Kernel_Tmp(:,:,:,iX) = 0.0_DP
    IF ( NNSWeakMagnetism_Mod ) THEN
      IF ( .NOT. ALLOCATED(NNS_Xi_Nu_N) .OR. .NOT. ALLOCATED(NNS_Xi_Nu_P) &
           .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_N) .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_P) ) THEN
        Error = 1
        RETURN
      END IF
      IF ( MIN(SIZE(NNS_Xi_Nu_N), SIZE(NNS_Xi_Nu_P), SIZE(NNS_Xi_NuBar_N), SIZE(NNS_Xi_NuBar_P)) < nE_G ) THEN
        Error = 1
        RETURN
      END IF
    END IF

    IF ( .NOT. HaveMuNP ) THEN
      Error = 1
      RETURN
    END IF

    Response = 1.0_DP
    IF ( NNSManyBody_Mod ) THEN
      CALL ComputeNCManyBodyCorrection( D / (Gram / Centimeter**3) * (AvogadroConstantMKS * CubicFemtometerPerCubicCentimeter), &
                                        T / MeV, Ye + Ym, Response )
    END IF

    Coordinate(1) = Log10T
    DO iNucleon = 1, 2
      TableComp     = MERGE( iNeutron_NNS, iProton_NNS, iNucleon == 1 )
      Coordinate(2) = MERGE( MuN, MuP, iNucleon == 1 ) / MeV
      CALL ComputeAlignedOpacityTable( Process=1, Component=TableComp, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=NNS_Kernel_Tmp(:,:,iX), Error=Error )
      IF ( Error /= 0 ) RETURN

      DO iE2 = 1, nE_G
        WM1 = 1.0_DP
        WM2 = 1.0_DP
        IF ( NNSWeakMagnetism_Mod ) THEN
          IF ( iNucleon == 1 ) THEN
            WM1 = NNS_Xi_Nu_N(iE2)
            WM2 = NNS_Xi_NuBar_N(iE2)
          ELSE
            WM1 = NNS_Xi_Nu_P(iE2)
            WM2 = NNS_Xi_NuBar_P(iE2)
          END IF
        END IF
        DO iE1 = 1, iE2
          Val = Response * NNS_Kernel_Tmp(iE1,iE2,iX)
          Kernel_Tmp(iE1,iE2,1,iX) = Kernel_Tmp(iE1,iE2,1,iX) + WM1 * Val
          Kernel_Tmp(iE1,iE2,2,iX) = Kernel_Tmp(iE1,iE2,2,iX) + WM2 * Val
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeNNSKernels


  SUBROUTINE ComputeNuclearCaptureCoefficients &
    ( iX, D, T, Ye, Ym, T_In, Ye_In, Dnu_0, Chi, Error )
    ! Evaluate nuclear EC spectrum and balance emission against Dnu_0(1:nE_G).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym, T_In, Ye_In, Dnu_0(nE_G_Coeff)
    REAL(DP), INTENT(out) :: Chi(nE_G_Coeff)
    INTEGER,  INTENT(out) :: Error

    REAL(DP), PARAMETER :: Normalization = AvogadroConstantMKS * 2.0_DP * (Pi * SpeedOfLightCGS)**2 * hbarMeVs**3 / Centimeter
    REAL(DP) :: Xh, Ah, CaptureRate, Factors(6)
    INTEGER  :: nE_G, iN_E

    Chi  = 0.0_DP
    nE_G = nE_G_Coeff

    CALL ComputeHeavyMassFraction_TABLE( D, T, Ye, Ym, Xh )
    IF ( Xh == 0.0_DP ) THEN
      Error = 0
      RETURN
    END IF
    CALL ComputeHeavyMassNumber_TABLE( D, T, Ye, Ym, Ah )
    IF ( Xh < 0.0_DP .OR. Ah <= 0.0_DP ) THEN
      Error = 4
      RETURN
    END IF

    CALL ComputeNuclearCaptureSpectrum &
      ( D=D, T=T, Ye=Ye, RefT=T_In, RefYe=Ye_In, UseIncomingRef=.TRUE., Enabled=.TRUE., &
        NodeEnergies=EnergyMeV_G, ElementWidths=ElementWidthsMeV_Mod, NodeWeights=QuadWeights_Mod, &
        FineValues=CaptureFine(:,iX), NodeValues=Chi(1:nE_G), &
        CaptureRate=CaptureRate, Error=Error )
    IF ( Error /= 0 ) RETURN

    Factors(1) = D / (Gram / Centimeter**3)
    Factors(2) = Xh
    Factors(3) = 1.0_DP / Ah
    Factors(4) = CaptureRate
    Factors(5) = 0.0_DP
    Factors(6) = Normalization
    DO iN_E = 1, nE_G
      Factors(5) = Chi(iN_E)
      Chi(iN_E)  = 0.0_DP
      IF ( Factors(5) == 0.0_DP ) CYCLE
      CALL BalanceEmissionCoefficient( 6, Factors, Dnu_0(iN_E), .FALSE., Chi(iN_E), Error )
      IF ( Error /= 0 ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeNuclearCaptureCoefficients


  SUBROUTINE BoundMuonCollisionCoefficients &
    ( iX, nE_G, nSpecies, MuE_Eff, MuM_Eff, kT, &
      W2_Node, Dnu_0, OneMinusDnu_0, Log_F0, Log_OneMinusF0, &
      IMDKernel, HaveIMD, Chi, FlavorGain, FlavorLoss, Error )
    ! Apply bounded muon normalization (C) to muon EmAb and IMD while preserving exact
    ! discrete detailed balance against Dnu_0. Uses dedicated Dnu_0_Ratio and LogDnu_0_Ratio
    ! arrays for IMD detailed-balance ratio and log-ratio storage (zero local stack arrays).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies
    REAL(DP), INTENT(in)    :: MuE_Eff, MuM_Eff, kT
    REAL(DP), INTENT(in)    :: W2_Node(nE_G*nSpecies), Dnu_0(nE_G*nSpecies), OneMinusDnu_0(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: Log_F0(nE_G*nSpecies), Log_OneMinusF0(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: IMDKernel(nE_G,nE_G,2)
    LOGICAL,  INTENT(in)    :: HaveIMD
    REAL(DP), INTENT(inout) :: Chi(nE_G*nSpecies)
    REAL(DP), INTENT(inout) :: FlavorGain(nE_G,nE_G,2,nFlavProcesses), FlavorLoss(nE_G,nE_G,2,nFlavProcesses)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: LogChi, LogEmissionBound, LogAbsorptionBound, SelectedLogChi
    REAL(DP) :: LogLoss, LogGain, LogPhysicalRatio, LogDiscreteRatio, SelectedLogLoss, SelectedLogGain
    REAL(DP) :: ChemicalDiff, InputLoss, LogMaxDP, InvkT, GainCandidate, Dnu_0_RatioProd, DeltaLog, LossCandidate
    REAL(DP) :: Dnu_0_Ratio_2, LogDnu_0_Ratio_2, wE2, BaseLogRatio
    INTEGER  :: iES, iS, iChiral, iS1, iS2, iE1, iE2, FirstNode, SecondNode, iOff1
    ! Below -746, EXP(x) underflows identically to 0.0_DP in IEEE binary64
    ! (smallest positive subnormal is 2^-1074 ~ 4.94e-324, ln(2^-1074) = -744.44).
    ! When LogDiscreteRatio < -1000 and InputLoss < 1e100, LogLoss + LogDiscreteRatio
    ! < 230.26 - 1000 = -769.74 < -746, so EXP(LogLoss + LogDiscreteRatio) == 0.0_DP identically.
    REAL(DP), PARAMETER :: ExpZeroUnderflowLogBound  = -746.0_DP
    REAL(DP), PARAMETER :: DeepZeroRatioLogThreshold = -1000.0_DP
    REAL(DP), PARAMETER :: DeepZeroInputLossLimit    = 1.0e100_DP

    IF ( kT <= 0.0_DP ) THEN
      Error = 1
      RETURN
    END IF

    Error    = 4
    LogMaxDP = LOG(HUGE(1.0_DP))
    InvkT    = 1.0_DP / kT

    DO iS = 3, MIN(4, nSpecies)
      DO iE1 = 1, nE_G
        iES = (iS - 1) * nE_G + iE1
        IF ( Chi(iES) == 0.0_DP ) CYCLE
        IF ( Chi(iES) < 0.0_DP .OR. Dnu_0(iES) < 0.0_DP .OR. OneMinusDnu_0(iES) < 0.0_DP ) RETURN
        LogChi = LOG(Chi(iES))
        IF ( OneMinusDnu_0(iES) > 0.0_DP ) THEN
          LogAbsorptionBound = LogChi + Log_OneMinusF0(iES) - LOG(OneMinusDnu_0(iES))
          IF ( Dnu_0(iES) > 0.0_DP ) THEN
            LogEmissionBound = LogChi + Log_F0(iES) - LOG(Dnu_0(iES))
            SelectedLogChi   = MIN(LogEmissionBound, LogAbsorptionBound)
          ELSE
            SelectedLogChi   = LogAbsorptionBound
          END IF
        ELSE IF ( Dnu_0(iES) > 0.0_DP ) THEN
          ! F0 == 1 boundary (OneMinusDnu_0 == 0): bound emission coefficient directly.
          SelectedLogChi = LogChi + Log_F0(iES) - LOG(Dnu_0(iES))
        ELSE
          RETURN
        END IF
        IF ( SelectedLogChi > LogMaxDP ) RETURN
        IF ( SelectedLogChi < ExpZeroUnderflowLogBound ) THEN
          Chi(iES) = 0.0_DP
        ELSE
          Chi(iES) = EXP( SelectedLogChi )
        END IF
      END DO
    END DO

    IF ( HaveIMD ) THEN
      DO iES = 1, MIN(4, nSpecies) * nE_G
        IF ( Dnu_0(iES) < 0.0_DP .OR. OneMinusDnu_0(iES) < 0.0_DP ) RETURN
        IF ( Dnu_0(iES) > 0.0_DP .AND. OneMinusDnu_0(iES) > 0.0_DP ) THEN
          Dnu_0_Ratio(iES,iX)    = Dnu_0(iES) / OneMinusDnu_0(iES)
          LogDnu_0_Ratio(iES,iX) = LOG(Dnu_0(iES)) - LOG(OneMinusDnu_0(iES))
        ELSE
          Dnu_0_Ratio(iES,iX)    = 0.0_DP
          LogDnu_0_Ratio(iES,iX) = 0.0_DP
        END IF
      END DO

      DO iChiral = 1, 2
        iS1          = iChiral
        iS2          = 5 - iChiral
        iOff1        = (iS1 - 1) * nE_G
        ChemicalDiff = MuE_Eff - MuM_Eff
        IF ( iChiral == 2 ) ChemicalDiff = -ChemicalDiff
        DO iE2 = 1, nE_G
          SecondNode   = (iS2 - 1) * nE_G + iE2
          wE2          = OpacityWeights_Mod(iE2)
          Dnu_0_Ratio_2     = Dnu_0_Ratio(SecondNode,iX)
          LogDnu_0_Ratio_2  = LogDnu_0_Ratio(SecondNode,iX)
          BaseLogRatio = (ChemicalDiff - Energy_G(iE2)) * InvkT
          IF ( Dnu_0(SecondNode) <= 0.0_DP ) THEN
            DO iE1 = 1, nE_G
              FirstNode = iOff1 + iE1
              InputLoss = IMDKernel(iE1,iE2,3-iChiral) * (W2_Node(FirstNode) * wE2)
              IF ( InputLoss == 0.0_DP ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                CYCLE
              END IF
              IF ( InputLoss < 0.0_DP ) RETURN
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
            END DO
            CYCLE
          END IF
          DO iE1 = 1, nE_G
            FirstNode = iOff1 + iE1
            InputLoss = IMDKernel(iE1,iE2,3-iChiral) * (W2_Node(FirstNode) * wE2)
            IF ( InputLoss == 0.0_DP ) THEN
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
              CYCLE
            END IF
            IF ( InputLoss < 0.0_DP ) RETURN
            IF ( Dnu_0(FirstNode) <= 0.0_DP ) THEN
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
              CYCLE
            END IF
            LogPhysicalRatio = BaseLogRatio - Energy_G(iE1) * InvkT
            IF ( OneMinusDnu_0(FirstNode) <= 0.0_DP .OR. OneMinusDnu_0(SecondNode) <= 0.0_DP ) THEN
              ! F0 == 1 boundary on either bin: detailed balance requires Loss == 0
              ! while Gain is bounded by InputLoss * exp(LogPhysicalRatio).
              LogGain = LOG(InputLoss) + LogPhysicalRatio
              IF ( LogGain > LogMaxDP ) RETURN
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = EXP(LogGain)
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
              CYCLE
            END IF
            Dnu_0_RatioProd       = Dnu_0_Ratio(FirstNode,iX) * Dnu_0_Ratio_2
            LogDiscreteRatio = LogDnu_0_Ratio(FirstNode,iX) + LogDnu_0_Ratio_2
            IF ( LogPhysicalRatio >= LogDiscreteRatio ) THEN
              IF ( Dnu_0_RatioProd > 0.0_DP .AND. IsFiniteDP(Dnu_0_RatioProd) ) THEN
                GainCandidate = InputLoss * Dnu_0_RatioProd
                IF ( IsFiniteDP(GainCandidate) .AND. ( GainCandidate > 0.0_DP .OR. Dnu_0_RatioProd <= 1.0_DP ) ) THEN
                  FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                  FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                  CYCLE
                END IF
              ELSE IF ( Dnu_0_RatioProd == 0.0_DP .AND. ( InputLoss <= 1.0_DP &
                        .OR. ( LogDiscreteRatio < DeepZeroRatioLogThreshold .AND. InputLoss < DeepZeroInputLossLimit ) ) ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                CYCLE
              END IF
            ELSE
              DeltaLog = LogPhysicalRatio - LogDiscreteRatio
              IF ( DeltaLog >= ExpUnderflowLogBound .AND. Dnu_0_RatioProd > 0.0_DP .AND. IsFiniteDP(Dnu_0_RatioProd) ) THEN
                LossCandidate = InputLoss * EXP(DeltaLog)
                IF ( LossCandidate > 0.0_DP ) THEN
                  GainCandidate = LossCandidate * Dnu_0_RatioProd
                  IF ( IsFiniteDP(GainCandidate) .AND. ( GainCandidate > 0.0_DP .OR. Dnu_0_RatioProd <= 1.0_DP ) ) THEN
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = LossCandidate
                    CYCLE
                  END IF
                END IF
              END IF
            END IF
            LogLoss         = LOG(InputLoss)
            LogGain         = LogLoss + LogPhysicalRatio
            SelectedLogLoss = MIN( LogLoss, LogGain - LogDiscreteRatio )
            SelectedLogGain = SelectedLogLoss + LogDiscreteRatio
            IF ( MAX(SelectedLogGain, SelectedLogLoss) > LogMaxDP ) RETURN
            IF ( SelectedLogGain < ExpZeroUnderflowLogBound ) THEN
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            ELSE
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = EXP(SelectedLogGain)
            END IF
            IF ( SelectedLogLoss < ExpZeroUnderflowLogBound ) THEN
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            ELSE
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = EXP(SelectedLogLoss)
            END IF
          END DO
        END DO
      END DO
    END IF

    Error = 0
  END SUBROUTINE BoundMuonCollisionCoefficients


  SUBROUTINE ZeroCollisionMatrix_Pair &
    ( iX, iE1, iE2, CollectProcessSources, ReuseMuon, SpectralEnabled, &
      ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss )
    ! Race-free per-(iE1,iE2) zeroing of 2D collision rate accumulators for
    ! COLLAPSE(3) GPU launch with unit-stride iE1 access.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iE1, iE2
    LOGICAL,  INTENT(in)    :: CollectProcessSources, ReuseMuon
    LOGICAL,  INTENT(in)    :: SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(inout) :: ScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: PairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: FlavorGain(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: FlavorLoss(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalPairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)

    INTEGER :: nSpecies, nFamilies, iS, iF

    nSpecies  = nSpecies_Coeff
    nFamilies = nSpecies / 2

    IF ( SpectralEnabled(iProc_NNS) .OR. SpectralEnabled(iProc_NES) .OR. SpectralEnabled(iProc_NMS) ) THEN
      DO iS = 1, nSpecies
        TotalScatGain(iE1,iE2,iS) = 0.0_DP
        TotalScatLoss(iE1,iE2,iS) = 0.0_DP
      END DO
    END IF
    IF ( SpectralEnabled(iProc_Pair) .OR. SpectralEnabled(iProc_NuPair) .OR. SpectralEnabled(iProc_Brem) ) THEN
      DO iF = 1, nFamilies
        TotalPairGain(iE1,iE2,iF) = 0.0_DP
        TotalPairLoss(iE1,iE2,iF) = 0.0_DP
      END DO
    END IF
    IF ( CollectProcessSources ) THEN
      IF ( SpectralEnabled(iProc_NNS) ) THEN
        ScatGain(iE1,iE2,1:nSpecies,iScat_NNS) = 0.0_DP
        ScatLoss(iE1,iE2,1:nSpecies,iScat_NNS) = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_NES) ) THEN
        ScatGain(iE1,iE2,1:nSpecies,iScat_NES) = 0.0_DP
        ScatLoss(iE1,iE2,1:nSpecies,iScat_NES) = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_NMS) ) THEN
        ScatGain(iE1,iE2,1:nSpecies,iScat_NMS) = 0.0_DP
        ScatLoss(iE1,iE2,1:nSpecies,iScat_NMS) = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_Pair) ) THEN
        PairGain(iE1,iE2,1:nFamilies,iPair_Pair) = 0.0_DP
        PairLoss(iE1,iE2,1:nFamilies,iPair_Pair) = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_NuPair) ) THEN
        PairGain(iE1,iE2,1:nFamilies,iPair_NuPair) = 0.0_DP
        PairLoss(iE1,iE2,1:nFamilies,iPair_NuPair) = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_Brem) ) THEN
        PairGain(iE1,iE2,1:nFamilies,iPair_Brem) = 0.0_DP
        PairLoss(iE1,iE2,1:nFamilies,iPair_Brem) = 0.0_DP
      END IF
    END IF
    IF ( nSpecies >= 4 ) THEN
      IF ( SpectralEnabled(iProc_LFE) ) THEN
        FlavorGain(iE1,iE2,1:2,iFlav_LFE) = 0.0_DP
        FlavorLoss(iE1,iE2,1:2,iFlav_LFE) = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_LFC) ) THEN
        FlavorGain(iE1,iE2,1:2,iFlav_LFC) = 0.0_DP
        FlavorLoss(iE1,iE2,1:2,iFlav_LFC) = 0.0_DP
      END IF
      IF ( SpectralEnabled(iProc_IMD) ) THEN
        FlavorGain(iE1,iE2,1:2,iFlav_IMD) = 0.0_DP
        FlavorLoss(iE1,iE2,1:2,iFlav_IMD) = 0.0_DP
      END IF
      IF ( ( SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) ) .AND. .NOT. ReuseMuon ) THEN
        FlavorRev_Tmp(iE1,iE2,1:2,1:2,iX) = 0.0_DP
      END IF
    END IF
  END SUBROUTINE ZeroCollisionMatrix_Pair


  SUBROUTINE PrepareConventionalRates_Point &
    ( iX, D, T, Ye, Ym, Log10T, kT, HaveMuE, HaveMuNP, MuE, MuN, MuP, SpectralEnabled, Error )
    ! Locate and validate per-point 2D aligned opacity table cells once for
    ! NNS, legacy NES, Pair, NuPair, and Brem so subsequent COLLAPSE(2)/(3)
    ! GPU kernels evaluate and assemble rates directly across all CUs.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym, Log10T, kT, MuE, MuN, MuP
    LOGICAL,  INTENT(in)  :: HaveMuE, HaveMuNP, SpectralEnabled(nCollisionProcesses)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Coordinate(2), Fractions(3), Mu_Table, Response
    INTEGER  :: nE_G, iCh

    Error = 0
    nE_G  = nE_G_Coeff

    ! 1. NNS: cells 1 (neutron) and 2 (proton)
    IF ( SpectralEnabled(iProc_NNS) ) THEN
      IF ( NNSWeakMagnetism_Mod ) THEN
        IF ( .NOT. ALLOCATED(NNS_Xi_Nu_N) .OR. .NOT. ALLOCATED(NNS_Xi_Nu_P) &
             .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_N) .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_P) ) THEN
          Error = 1
          RETURN
        END IF
        IF ( MIN(SIZE(NNS_Xi_Nu_N), SIZE(NNS_Xi_Nu_P), SIZE(NNS_Xi_NuBar_N), SIZE(NNS_Xi_NuBar_P)) < nE_G ) THEN
          Error = 1
          RETURN
        END IF
      END IF
      IF ( .NOT. HaveMuNP ) THEN
        Error = 1
        RETURN
      END IF
      Response = 1.0_DP
      IF ( NNSManyBody_Mod ) THEN
        CALL ComputeNCManyBodyCorrection &
          ( D / (Gram / Centimeter**3) * (AvogadroConstantMKS * CubicFemtometerPerCubicCentimeter), &
            T / MeV, Ye + Ym, Response )
      END IF
      NNS_Response(iX) = Response

      Coordinate(1) = Log10T
      Coordinate(2) = MuN / MeV
      CALL LocateAlignedOpacityCell( 1, iNeutron_NNS, Coordinate, &
        AlignedPrimary(:,1,iX), AlignedFraction(:,1,iX), Error )
      IF ( Error /= 0 ) RETURN
      Coordinate(2) = MuP / MeV
      CALL LocateAlignedOpacityCell( 1, iProton_NNS, Coordinate, &
        AlignedPrimary(:,2,iX), AlignedFraction(:,2,iX), Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 2. Legacy NES: cell 3
    IF ( SpectralEnabled(iProc_NES) .AND. .NOT. UseGeneralNES_Mod ) THEN
      IF ( .NOT. HaveMuE ) THEN
        Error = 1
        RETURN
      END IF
      IF ( MuE <= 0.0_DP ) THEN
        Error = 2
        RETURN
      END IF
      Coordinate(1) = Log10T
      Coordinate(2) = LOG10( MuE / kT )
      CALL LocateAlignedOpacityCell( 2, 1, Coordinate, &
        AlignedPrimary(:,3,iX), AlignedFraction(:,3,iX), Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 3. Pair: cell 4
    IF ( SpectralEnabled(iProc_Pair) ) THEN
      IF ( .NOT. HaveMuE ) THEN
        Error = 1
        RETURN
      END IF
      IF ( MuE <= 0.0_DP ) THEN
        Error = 2
        RETURN
      END IF
      Coordinate(1) = Log10T
      Coordinate(2) = LOG10( MuE / kT )
      CALL LocateAlignedOpacityCell( 3, 1, Coordinate, &
        AlignedPrimary(:,4,iX), AlignedFraction(:,4,iX), Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 4. NuPair: cell 5
    IF ( SpectralEnabled(iProc_NuPair) ) THEN
      IF ( .NOT. HaveMuE .OR. .NOT. HaveMuNP ) THEN
        Error = 1
        RETURN
      END IF
      Mu_Table        = MuE + MuP - MuN
      NuPair_Swap(iX) = ( Mu_Table < 0.0_DP )
      IF ( NuPair_Swap(iX) ) Mu_Table = -Mu_Table
      IF ( Mu_Table <= 0.0_DP ) THEN
        Error = 2
        RETURN
      END IF
      Coordinate(1) = Log10T
      Coordinate(2) = LOG10( Mu_Table / kT )
      CALL LocateAlignedOpacityCell( 4, 1, Coordinate, &
        AlignedPrimary(:,5,iX), AlignedFraction(:,5,iX), Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 5. Brem: cells 6 (pp), 7 (nn), 8 (np)
    IF ( SpectralEnabled(iProc_Brem) ) THEN
      CALL ComputeProtonMassFraction_TABLE ( D, T, Ye, Ym, Fractions(1) )
      CALL ComputeNeutronMassFraction_TABLE( D, T, Ye, Ym, Fractions(2) )
      IF ( Fractions(1) < 0.0_DP .OR. Fractions(2) < 0.0_DP ) THEN
        Error = 1
        RETURN
      END IF
      Fractions(3)  = SQRT( Fractions(1) ) * SQRT( Fractions(2) )
      Coordinate(2) = Log10T
      DO iCh = 1, 3
        Brem_ChannelActive(iCh,iX) = ( Fractions(iCh) /= 0.0_DP )
        IF ( .NOT. Brem_ChannelActive(iCh,iX) ) CYCLE
        Coordinate(1) = LOG10( D * Fractions(iCh) / (Gram / Centimeter**3) )
        CALL LocateAlignedOpacityCell( 5, 1, Coordinate, &
          AlignedPrimary(:,5+iCh,iX), AlignedFraction(:,5+iCh,iX), Error )
        IF ( Error /= 0 ) RETURN
      END DO
    END IF
  END SUBROUTINE PrepareConventionalRates_Point


  SUBROUTINE ComputeEquilibriumRatios_Node &
    ( iX, iES, Dnu_0_Val, OneMinusDnu_0_Val, EqIsZero_Val, NeedLogRatio, Error )
    ! Populate per-node interior detailed-balance ratios (Dnu_0_Ratio, InvDnu_0_Ratio)
    ! and optional LogDnu_0_Ratio for bounded muon IMD in a COLLAPSE(2) GPU kernel.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iES
    REAL(DP), INTENT(in)  :: Dnu_0_Val, OneMinusDnu_0_Val
    LOGICAL,  INTENT(in)  :: EqIsZero_Val, NeedLogRatio
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: NodeMinFloor

    Error        = 0
    NodeMinFloor = SQRT( TINY( 1.0_DP ) )
    IF ( .NOT. EqIsZero_Val .AND. Dnu_0_Val >= NodeMinFloor .AND. Dnu_0_Val <= 1.0_DP &
         .AND. OneMinusDnu_0_Val >= NodeMinFloor .AND. OneMinusDnu_0_Val <= 1.0_DP ) THEN
      Dnu_0_Ratio(iES,iX)    = Dnu_0_Val / OneMinusDnu_0_Val
      InvDnu_0_Ratio(iES,iX) = OneMinusDnu_0_Val / Dnu_0_Val
    ELSE
      Dnu_0_Ratio(iES,iX)    = 0.0_DP
      InvDnu_0_Ratio(iES,iX) = 0.0_DP
    END IF

    IF ( NeedLogRatio .AND. iES <= MIN( 4, nSpecies_Coeff ) * nE_G_Coeff ) THEN
      IF ( Dnu_0_Val < 0.0_DP .OR. OneMinusDnu_0_Val < 0.0_DP ) THEN
        Error = 4
        RETURN
      END IF
      IF ( Dnu_0_Val > 0.0_DP .AND. OneMinusDnu_0_Val > 0.0_DP ) THEN
        LogDnu_0_Ratio(iES,iX) = LOG( Dnu_0_Val ) - LOG( OneMinusDnu_0_Val )
      ELSE
        LogDnu_0_Ratio(iES,iX) = 0.0_DP
      END IF
    END IF
  END SUBROUTINE ComputeEquilibriumRatios_Node


  SUBROUTINE EvaluateConventionalScat_UpperPair &
    ( iX, iPair, CollectProcessSources, SpectralEnabled, T, W2_Node, &
      Dnu_0, OneMinusDnu_0, EqIsZero, Sigma, &
      ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, SigmaByProc, Error )
    ! Race-free per-(iX,iPair) evaluation and assembly of NNS and legacy NES
    ! aligned tables directly into TotalScatGain/Loss (iHi > iLo) and diagonal
    ! angular loss into Sigma (iHi == iLo), eliminating Kernel_Tmp traffic.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iPair
    LOGICAL,  INTENT(in)    :: CollectProcessSources, SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: T, W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: Sigma(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: ScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: SigmaByProc(nE_G_Coeff*nSpecies_Coeff,nC)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nSpecies, iHi, iLo, iS, iES_1, iES_2, iComp
    REAL(DP) :: Kn, Kp, Resp, WM_Nu_N, WM_NuBar_N, WM_Nu_P, WM_NuBar_P
    REAL(DP) :: K_NNS(2), K_NES(2), KernelScale, wLo, Coup_1, Coup_2
    REAL(DP) :: InputLoss, InputGain, DetailedBalanceRatio, RatioProd, GainVal, LossVal, DiagVal
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2), DoNNS, DoLegacyNES

    Error       = 0
    DoNNS       = SpectralEnabled(iProc_NNS)
    DoLegacyNES = SpectralEnabled(iProc_NES) .AND. .NOT. UseGeneralNES_Mod
    IF ( .NOT. ( DoNNS .OR. DoLegacyNES ) ) RETURN

    nE_G     = nE_G_Coeff
    nSpecies = nSpecies_Coeff
    iHi      = UpperPairE1(iPair)
    iLo      = UpperPairE3(iPair)
    wLo      = OpacityWeights_Mod(iLo)

    IF ( DoNNS ) THEN
      Resp = NNS_Response(iX)
      Kn   = Resp * EvaluateAlignedOpacityEntry( 1, iNeutron_NNS, &
        AlignedPrimary(:,1,iX), AlignedFraction(:,1,iX), iLo, iHi )
      Kp   = Resp * EvaluateAlignedOpacityEntry( 1, iProton_NNS, &
        AlignedPrimary(:,2,iX), AlignedFraction(:,2,iX), iLo, iHi )
      IF ( NNSWeakMagnetism_Mod ) THEN
        WM_Nu_N    = NNS_Xi_Nu_N(iHi)
        WM_NuBar_N = NNS_Xi_NuBar_N(iHi)
        WM_Nu_P    = NNS_Xi_Nu_P(iHi)
        WM_NuBar_P = NNS_Xi_NuBar_P(iHi)
      ELSE
        WM_Nu_N    = 1.0_DP
        WM_NuBar_N = 1.0_DP
        WM_Nu_P    = 1.0_DP
        WM_NuBar_P = 1.0_DP
      END IF
      K_NNS(1)    = WM_Nu_N    * Kn + WM_Nu_P    * Kp
      K_NNS(2)    = WM_NuBar_N * Kn + WM_NuBar_P * Kp
      KernelScale = GetCollisionKernelScale( iProc_NNS )

      IF ( iHi == iLo ) THEN
        DO iS = 1, nSpecies
          iComp   = 1 + MOD( iS + 1, 2 )
          iES_1   = ( iS - 1 ) * nE_G + iHi
          DiagVal = ( K_NNS(iComp) * KernelScale ) * wLo
          IF ( CollectProcessSources ) SigmaByProc(iES_1,iC_NNS) = DiagVal
          Sigma(iES_1) = Sigma(iES_1) + DiagVal
        END DO
      ELSE
        DO iS = 1, nSpecies
          iComp = 1 + MOD( iS + 1, 2 )
          IF ( K_NNS(iComp) < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          iES_1     = ( iS - 1 ) * nE_G + iHi
          iES_2     = ( iS - 1 ) * nE_G + iLo
          InputLoss = ( K_NNS(iComp) * KernelScale ) * ( W2_Node(iES_1) * wLo )
          RatioProd = Dnu_0_Ratio(iES_1,iX) * InvDnu_0_Ratio(iES_2,iX)
          IF ( Dnu_0_Ratio(iES_1,iX) > 0.0_DP .AND. InvDnu_0_Ratio(iES_2,iX) > 0.0_DP &
               .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputLoss * RatioProd ) ) THEN
            LossVal = InputLoss
            GainVal = InputLoss * RatioProd
          ELSE
            InputGain = 0.0_DP
            IF ( Dnu_0(iES_1) == 0.0_DP .AND. Dnu_0(iES_2) == 0.0_DP ) THEN
              DetailedBalanceRatio = DiscreteScatteringBalance( 0.0_DP, 0.0_DP, Energy_G(iLo), Energy_G(iHi), T )
              InputGain            = InputLoss * DetailedBalanceRatio
            END IF
            PairZero(1)          = EqIsZero(iES_1)
            PairZero(2)          = EqIsZero(iES_2)
            PairDnu_0(1)         = Dnu_0(iES_1)
            PairDnu_0(2)         = Dnu_0(iES_2)
            PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
            PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
            CALL BalanceReactionPair &
              ( .FALSE., .FALSE., PairZero, InputGain, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
                GainVal, LossVal, Error )
            IF ( Error /= 0 ) RETURN
          END IF
          TotalScatGain(iHi,iLo,iS) = TotalScatGain(iHi,iLo,iS) + GainVal
          TotalScatLoss(iHi,iLo,iS) = TotalScatLoss(iHi,iLo,iS) + LossVal
          IF ( CollectProcessSources ) THEN
            ScatGain(iHi,iLo,iS,iScat_NNS) = GainVal
            ScatLoss(iHi,iLo,iS,iScat_NNS) = LossVal
          END IF
        END DO
      END IF
    END IF

    IF ( DoLegacyNES ) THEN
      K_NES(1)    = EvaluateAlignedOpacityEntry( 2, 1, AlignedPrimary(:,3,iX), AlignedFraction(:,3,iX), iLo, iHi )
      K_NES(2)    = EvaluateAlignedOpacityEntry( 2, 2, AlignedPrimary(:,3,iX), AlignedFraction(:,3,iX), iLo, iHi )
      KernelScale = GetCollisionKernelScale( iProc_NES )

      IF ( iHi == iLo ) THEN
        DO iS = 1, nSpecies
          iES_1   = ( iS - 1 ) * nE_G + iHi
          DiagVal = ( ( K_NES(1) * Couplings_Mod(1,iS) + K_NES(2) * Couplings_Mod(2,iS) ) * KernelScale ) * wLo
          IF ( CollectProcessSources ) SigmaByProc(iES_1,iC_NES) = DiagVal
          Sigma(iES_1) = Sigma(iES_1) + DiagVal
        END DO
      ELSE
        DO iS = 1, nSpecies
          Coup_1    = Couplings_Mod(1,iS)
          Coup_2    = Couplings_Mod(2,iS)
          iES_1     = ( iS - 1 ) * nE_G + iHi
          iES_2     = ( iS - 1 ) * nE_G + iLo
          InputLoss = 0.0_DP
          IF ( Coup_1 /= 0.0_DP ) THEN
            IF ( K_NES(1) < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = InputLoss + ( ( K_NES(1) * Coup_1 ) * KernelScale ) * ( W2_Node(iES_1) * wLo )
          END IF
          IF ( Coup_2 /= 0.0_DP ) THEN
            IF ( K_NES(2) < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = InputLoss + ( ( K_NES(2) * Coup_2 ) * KernelScale ) * ( W2_Node(iES_1) * wLo )
          END IF
          RatioProd = Dnu_0_Ratio(iES_1,iX) * InvDnu_0_Ratio(iES_2,iX)
          IF ( Dnu_0_Ratio(iES_1,iX) > 0.0_DP .AND. InvDnu_0_Ratio(iES_2,iX) > 0.0_DP &
               .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputLoss * RatioProd ) ) THEN
            LossVal = InputLoss
            GainVal = InputLoss * RatioProd
          ELSE
            InputGain = 0.0_DP
            IF ( Dnu_0(iES_1) == 0.0_DP .AND. Dnu_0(iES_2) == 0.0_DP ) THEN
              DetailedBalanceRatio = DiscreteScatteringBalance( 0.0_DP, 0.0_DP, Energy_G(iLo), Energy_G(iHi), T )
              InputGain            = InputLoss * DetailedBalanceRatio
            END IF
            PairZero(1)          = EqIsZero(iES_1)
            PairZero(2)          = EqIsZero(iES_2)
            PairDnu_0(1)         = Dnu_0(iES_1)
            PairDnu_0(2)         = Dnu_0(iES_2)
            PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
            PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
            CALL BalanceReactionPair &
              ( .FALSE., .FALSE., PairZero, InputGain, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
                GainVal, LossVal, Error )
            IF ( Error /= 0 ) RETURN
          END IF
          TotalScatGain(iHi,iLo,iS) = TotalScatGain(iHi,iLo,iS) + GainVal
          TotalScatLoss(iHi,iLo,iS) = TotalScatLoss(iHi,iLo,iS) + LossVal
          IF ( CollectProcessSources ) THEN
            ScatGain(iHi,iLo,iS,iScat_NES) = GainVal
            ScatLoss(iHi,iLo,iS,iScat_NES) = LossVal
          END IF
        END DO
      END IF
    END IF
  END SUBROUTINE EvaluateConventionalScat_UpperPair


  SUBROUTINE EvaluateConventionalPair_Pair &
    ( iX, iE1, iE2, CollectProcessSources, SpectralEnabled, W2_Node, &
      Dnu_0, OneMinusDnu_0, EqIsZero, &
      PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
    ! Race-free per-(iX,iE1,iE2) evaluation and assembly of Pair, NuPair, and
    ! Brem aligned tables directly into TotalPairGain/Loss with unit-stride iE1.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iE1, iE2
    LOGICAL,  INTENT(in)    :: CollectProcessSources, SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: PairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: TotalPairGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff/2)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP), PARAMETER :: BremPairWeight_np = 28.0_DP / 3.0_DP
    INTEGER  :: nE_G, nFamilies, iFamily, iS1, iS2, iES_1, iES_2, iE_Lo, iE_Hi, k1, k2, iTab1, iTab2, iCh
    REAL(DP) :: wE2, K(2), KBrem, BremWeight, KernelScale, Coup_1, Coup_2
    REAL(DP) :: InputLoss, EventRatio, GainVal, LossVal
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2)

    Error = 0
    IF ( .NOT. ( SpectralEnabled(iProc_Pair) .OR. SpectralEnabled(iProc_NuPair) &
                 .OR. SpectralEnabled(iProc_Brem) ) ) RETURN

    nE_G      = nE_G_Coeff
    nFamilies = nSpecies_Coeff / 2
    iE_Lo     = MIN( iE1, iE2 )
    iE_Hi     = MAX( iE1, iE2 )
    k1        = MERGE( 2, 1, iE2 > iE1 )
    k2        = 3 - k1
    wE2       = OpacityWeights_Mod(iE2)

    ! 1. Pair
    IF ( SpectralEnabled(iProc_Pair) ) THEN
      K(1)        = EvaluateAlignedOpacityEntry( 3, 1, AlignedPrimary(:,4,iX), AlignedFraction(:,4,iX), iE_Lo, iE_Hi )
      K(2)        = EvaluateAlignedOpacityEntry( 3, 2, AlignedPrimary(:,4,iX), AlignedFraction(:,4,iX), iE_Lo, iE_Hi )
      KernelScale = GetCollisionKernelScale( iProc_Pair )
      DO iFamily = 1, nFamilies
        iS1       = 2 * iFamily - 1
        iS2       = 2 * iFamily
        iES_1     = ( iS1 - 1 ) * nE_G + iE1
        iES_2     = ( iS2 - 1 ) * nE_G + iE2
        Coup_1    = Couplings_Mod(1,iS1)
        Coup_2    = Couplings_Mod(2,iS1)
        InputLoss = 0.0_DP
        IF ( Coup_1 /= 0.0_DP ) THEN
          IF ( K(k1) < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          InputLoss = InputLoss + ( ( K(k1) * Coup_1 ) * KernelScale ) * ( W2_Node(iES_1) * wE2 )
        END IF
        IF ( Coup_2 /= 0.0_DP ) THEN
          IF ( K(k2) < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          InputLoss = InputLoss + ( ( K(k2) * Coup_2 ) * KernelScale ) * ( W2_Node(iES_1) * wE2 )
        END IF
        EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
        IF ( EventRatio >= TINY( 1.0_DP ) .AND. IsFiniteDP( EventRatio ) &
             .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
          LossVal = InputLoss
          GainVal = InputLoss * EventRatio
        ELSE
          PairZero(1)          = EqIsZero(iES_1)
          PairZero(2)          = EqIsZero(iES_2)
          PairDnu_0(1)         = Dnu_0(iES_1)
          PairDnu_0(2)         = Dnu_0(iES_2)
          PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
          PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
          CALL BalanceReactionPair &
            ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
              GainVal, LossVal, Error )
          IF ( Error /= 0 ) RETURN
        END IF
        TotalPairGain(iE1,iE2,iFamily) = TotalPairGain(iE1,iE2,iFamily) + GainVal
        TotalPairLoss(iE1,iE2,iFamily) = TotalPairLoss(iE1,iE2,iFamily) + LossVal
        IF ( CollectProcessSources ) THEN
          PairGain(iE1,iE2,iFamily,iPair_Pair) = GainVal
          PairLoss(iE1,iE2,iFamily,iPair_Pair) = LossVal
        END IF
      END DO
    END IF

    ! 2. NuPair
    IF ( SpectralEnabled(iProc_NuPair) ) THEN
      iTab1       = MERGE( 2, 1, NuPair_Swap(iX) )
      iTab2       = 3 - iTab1
      K(1)        = EvaluateAlignedOpacityEntry( 4, iTab1, AlignedPrimary(:,5,iX), AlignedFraction(:,5,iX), iE_Lo, iE_Hi )
      K(2)        = EvaluateAlignedOpacityEntry( 4, iTab2, AlignedPrimary(:,5,iX), AlignedFraction(:,5,iX), iE_Lo, iE_Hi )
      KernelScale = GetCollisionKernelScale( iProc_NuPair )
      DO iFamily = 1, nFamilies
        iS1       = 2 * iFamily - 1
        iS2       = 2 * iFamily
        iES_1     = ( iS1 - 1 ) * nE_G + iE1
        iES_2     = ( iS2 - 1 ) * nE_G + iE2
        Coup_1    = NuPairCouplings_Mod(1,iS1)
        Coup_2    = NuPairCouplings_Mod(2,iS1)
        InputLoss = 0.0_DP
        IF ( Coup_1 /= 0.0_DP ) THEN
          IF ( K(k1) < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          InputLoss = InputLoss + ( ( K(k1) * Coup_1 ) * KernelScale ) * ( W2_Node(iES_1) * wE2 )
        END IF
        IF ( Coup_2 /= 0.0_DP ) THEN
          IF ( K(k2) < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          InputLoss = InputLoss + ( ( K(k2) * Coup_2 ) * KernelScale ) * ( W2_Node(iES_1) * wE2 )
        END IF
        EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
        IF ( EventRatio >= TINY( 1.0_DP ) .AND. IsFiniteDP( EventRatio ) &
             .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
          LossVal = InputLoss
          GainVal = InputLoss * EventRatio
        ELSE
          PairZero(1)          = EqIsZero(iES_1)
          PairZero(2)          = EqIsZero(iES_2)
          PairDnu_0(1)         = Dnu_0(iES_1)
          PairDnu_0(2)         = Dnu_0(iES_2)
          PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
          PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
          CALL BalanceReactionPair &
            ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
              GainVal, LossVal, Error )
          IF ( Error /= 0 ) RETURN
        END IF
        TotalPairGain(iE1,iE2,iFamily) = TotalPairGain(iE1,iE2,iFamily) + GainVal
        TotalPairLoss(iE1,iE2,iFamily) = TotalPairLoss(iE1,iE2,iFamily) + LossVal
        IF ( CollectProcessSources ) THEN
          PairGain(iE1,iE2,iFamily,iPair_NuPair) = GainVal
          PairLoss(iE1,iE2,iFamily,iPair_NuPair) = LossVal
        END IF
      END DO
    END IF

    ! 3. Brem
    IF ( SpectralEnabled(iProc_Brem) ) THEN
      KBrem = 0.0_DP
      DO iCh = 1, 3
        IF ( .NOT. Brem_ChannelActive(iCh,iX) ) CYCLE
        BremWeight = MERGE( BremPairWeight_np, 1.0_DP, iCh == 3 )
        KBrem = KBrem + BremWeight * EvaluateAlignedOpacityEntry &
          ( 5, 1, AlignedPrimary(:,5+iCh,iX), AlignedFraction(:,5+iCh,iX), iE_Lo, iE_Hi )
      END DO
      IF ( KBrem < 0.0_DP ) THEN
        Error = 2
        RETURN
      END IF
      KernelScale = GetCollisionKernelScale( iProc_Brem )
      DO iFamily = 1, nFamilies
        iS1        = 2 * iFamily - 1
        iS2        = 2 * iFamily
        iES_1      = ( iS1 - 1 ) * nE_G + iE1
        iES_2      = ( iS2 - 1 ) * nE_G + iE2
        InputLoss  = ( KBrem * KernelScale ) * ( W2_Node(iES_1) * wE2 )
        EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
        IF ( EventRatio >= TINY( 1.0_DP ) .AND. IsFiniteDP( EventRatio ) &
             .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
          LossVal = InputLoss
          GainVal = InputLoss * EventRatio
        ELSE
          PairZero(1)          = EqIsZero(iES_1)
          PairZero(2)          = EqIsZero(iES_2)
          PairDnu_0(1)         = Dnu_0(iES_1)
          PairDnu_0(2)         = Dnu_0(iES_2)
          PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
          PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
          CALL BalanceReactionPair &
            ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
              GainVal, LossVal, Error )
          IF ( Error /= 0 ) RETURN
        END IF
        TotalPairGain(iE1,iE2,iFamily) = TotalPairGain(iE1,iE2,iFamily) + GainVal
        TotalPairLoss(iE1,iE2,iFamily) = TotalPairLoss(iE1,iE2,iFamily) + LossVal
        IF ( CollectProcessSources ) THEN
          PairGain(iE1,iE2,iFamily,iPair_Brem) = GainVal
          PairLoss(iE1,iE2,iFamily,iPair_Brem) = LossVal
        END IF
      END DO
    END IF
  END SUBROUTINE EvaluateConventionalPair_Pair


  SUBROUTINE AssembleLeptonScat_UpperPair &
    ( iX, iPair, CollectProcessSources, SpectralEnabled, T, W2_Node, &
      Dnu_0, OneMinusDnu_0, EqIsZero, ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
    ! Race-free per-(iX,iPair) assembly of general NES and NMS from LeptonScat_Tmp
    ! into TotalScatGain/Loss for COLLAPSE(2) GPU launch.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iPair
    LOGICAL,  INTENT(in)    :: CollectProcessSources, SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: T, W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: ScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff,nScatProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: TotalScatLoss(nE_G_Coeff,nE_G_Coeff,nSpecies_Coeff)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nSpecies, iHi, iLo, iChannel, iScat, iS, iES_1, iES_2
    REAL(DP) :: wLo, K1, InputLoss, InputGain, DetailedBalanceRatio, RatioProd, GainVal, LossVal
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2), ChanEnabled(2)

    Error = 0
    iHi   = UpperPairE1(iPair)
    iLo   = UpperPairE3(iPair)
    IF ( iHi <= iLo ) RETURN

    ChanEnabled(1) = SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod
    ChanEnabled(2) = SpectralEnabled(iProc_NMS)
    IF ( .NOT. ANY( ChanEnabled ) ) RETURN

    nE_G     = nE_G_Coeff
    nSpecies = nSpecies_Coeff
    wLo      = OpacityWeights_Mod(iLo)

    DO iChannel = 1, 2
      IF ( .NOT. ChanEnabled(iChannel) ) CYCLE
      iScat = MERGE( iScat_NES, iScat_NMS, iChannel == 1 )
      DO iS = 1, nSpecies
        K1 = LeptonScat_Tmp(iLo,iHi,iS,iChannel,iX)
        IF ( K1 < 0.0_DP ) THEN
          Error = 2
          RETURN
        END IF
        iES_1     = ( iS - 1 ) * nE_G + iHi
        iES_2     = ( iS - 1 ) * nE_G + iLo
        InputLoss = K1 * ( W2_Node(iES_1) * wLo )
        RatioProd = Dnu_0_Ratio(iES_1,iX) * InvDnu_0_Ratio(iES_2,iX)
        IF ( Dnu_0_Ratio(iES_1,iX) > 0.0_DP .AND. InvDnu_0_Ratio(iES_2,iX) > 0.0_DP &
             .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputLoss * RatioProd ) ) THEN
          LossVal = InputLoss
          GainVal = InputLoss * RatioProd
        ELSE
          InputGain = 0.0_DP
          IF ( Dnu_0(iES_1) == 0.0_DP .AND. Dnu_0(iES_2) == 0.0_DP ) THEN
            DetailedBalanceRatio = DiscreteScatteringBalance( 0.0_DP, 0.0_DP, Energy_G(iLo), Energy_G(iHi), T )
            InputGain            = InputLoss * DetailedBalanceRatio
          END IF
          PairZero(1)          = EqIsZero(iES_1)
          PairZero(2)          = EqIsZero(iES_2)
          PairDnu_0(1)         = Dnu_0(iES_1)
          PairDnu_0(2)         = Dnu_0(iES_2)
          PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
          PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
          CALL BalanceReactionPair &
            ( .FALSE., .FALSE., PairZero, InputGain, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
              GainVal, LossVal, Error )
          IF ( Error /= 0 ) RETURN
        END IF
        TotalScatGain(iHi,iLo,iS) = TotalScatGain(iHi,iLo,iS) + GainVal
        TotalScatLoss(iHi,iLo,iS) = TotalScatLoss(iHi,iLo,iS) + LossVal
        IF ( CollectProcessSources ) THEN
          ScatGain(iHi,iLo,iS,iScat) = GainVal
          ScatLoss(iHi,iLo,iS,iScat) = LossVal
        END IF
      END DO
    END DO
  END SUBROUTINE AssembleLeptonScat_UpperPair


  SUBROUTINE AssembleFlavorRates_Pair &
    ( iX, iE1, iE2, D, BoundMuonCoefficients, ElectronActive, MuonActive, &
      SpectralEnabled, W2_Node, Dnu_0, OneMinusDnu_0, EqIsZero, MuE, MuM, kT, &
      FlavorGain, FlavorLoss, TotalFlavScatGain, TotalFlavScatLoss, Error )
    ! Race-free per-(iX,iE1,iE2) assembly of LFE, LFC, IMD (both standard and
    ! BoundMuonCollisionCoefficients), and TotalFlavScatGain/Loss for COLLAPSE(3)
    ! GPU launch with unit-stride iE1 access.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iE1, iE2
    REAL(DP), INTENT(in)    :: D, MuE, MuM, kT
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, ElectronActive, MuonActive
    LOGICAL,  INTENT(in)    :: SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: W2_Node(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(in)    :: Dnu_0(nE_G_Coeff*nSpecies_Coeff), OneMinusDnu_0(nE_G_Coeff*nSpecies_Coeff)
    LOGICAL,  INTENT(in)    :: EqIsZero(nE_G_Coeff*nSpecies_Coeff)
    REAL(DP), INTENT(inout) :: FlavorGain(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: FlavorLoss(nE_G_Coeff,nE_G_Coeff,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: TotalFlavScatGain(nE_G_Coeff,nE_G_Coeff,2)
    REAL(DP), INTENT(inout) :: TotalFlavScatLoss(nE_G_Coeff,nE_G_Coeff,2)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP), PARAMETER :: ExpZeroUnderflowLogBound  = -746.0_DP
    REAL(DP), PARAMETER :: DeepZeroRatioLogThreshold = -1000.0_DP
    REAL(DP), PARAMETER :: DeepZeroInputLossLimit    = 1.0e100_DP
    INTEGER  :: nE_G, iFlav, iChiral, iS1, iS2, iES_1, iES_2
    REAL(DP) :: wE2, KernelVal, Weight, InputGain, InputLoss, RatioProd, EventRatio
    REAL(DP) :: TargetMuE, TargetMuM, ChemicalDiff, LogMaxDP, InvkT, LogPhysicalRatio
    REAL(DP) :: Dnu_0_Ratio_1, Dnu_0_Ratio_2, Dnu_0_RatioProd, LogDiscreteRatio
    REAL(DP) :: DeltaLog, LossCandidate, GainCandidate, LogLoss, LogGain, SelectedLogLoss, SelectedLogGain
    REAL(DP) :: PairDnu_0(2), PairOneMinusDnu_0(2)
    LOGICAL  :: PairZero(2), HaveLFE, HaveLFC, HaveIMD

    Error = 0
    IF ( nSpecies_Coeff < 4 ) RETURN
    HaveLFE = SpectralEnabled(iProc_LFE)
    HaveLFC = SpectralEnabled(iProc_LFC)
    HaveIMD = SpectralEnabled(iProc_IMD)
    IF ( .NOT. ( HaveLFE .OR. HaveLFC .OR. HaveIMD ) ) RETURN

    nE_G = nE_G_Coeff
    wE2  = OpacityWeights_Mod(iE2)

    ! 1. LFE and LFC flavor transfer (PreserveGain = .TRUE.)
    DO iFlav = iFlav_LFE, iFlav_LFC
      IF ( ( iFlav == iFlav_LFE .AND. .NOT. HaveLFE ) &
           .OR. ( iFlav == iFlav_LFC .AND. .NOT. HaveLFC ) ) CYCLE
      DO iChiral = 1, 2
        iS1       = iChiral
        iS2       = iChiral + 2
        iES_1     = ( iS1 - 1 ) * nE_G + iE1
        iES_2     = ( iS2 - 1 ) * nE_G + iE2
        KernelVal = Flavor_Tmp(iE2,iE1,iChiral,iFlav,iX)
        IF ( KernelVal == 0.0_DP .AND. Dnu_0(iES_1) /= 0.0_DP ) THEN
          FlavorGain(iE1,iE2,iChiral,iFlav) = 0.0_DP
          FlavorLoss(iE1,iE2,iChiral,iFlav) = 0.0_DP
          CYCLE
        END IF
        IF ( KernelVal < 0.0_DP ) THEN
          Error = 2
          RETURN
        END IF
        Weight    = W2_Node(iES_1) * wE2
        InputGain = KernelVal * Weight
        RatioProd = InvDnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
        IF ( InvDnu_0_Ratio(iES_1,iX) > 0.0_DP .AND. Dnu_0_Ratio(iES_2,iX) > 0.0_DP &
             .AND. IsFiniteDP( RatioProd ) .AND. IsFiniteDP( InputGain * RatioProd ) ) THEN
          FlavorGain(iE1,iE2,iChiral,iFlav) = InputGain
          FlavorLoss(iE1,iE2,iChiral,iFlav) = InputGain * RatioProd
        ELSE
          InputLoss = 0.0_DP
          IF ( Dnu_0(iES_1) == 0.0_DP ) THEN
            InputLoss = FlavorRev_Tmp(iE1,iE2,iChiral,iFlav,iX) * Weight
            IF ( .NOT. IsFiniteDP( InputLoss ) ) THEN
              Error = 4
              RETURN
            END IF
          END IF
          PairZero(1)          = EqIsZero(iES_1)
          PairZero(2)          = EqIsZero(iES_2)
          PairDnu_0(1)         = Dnu_0(iES_1)
          PairDnu_0(2)         = Dnu_0(iES_2)
          PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
          PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
          CALL BalanceReactionPair &
            ( .FALSE., .TRUE., PairZero, InputGain, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
              FlavorGain(iE1,iE2,iChiral,iFlav), FlavorLoss(iE1,iE2,iChiral,iFlav), Error )
          IF ( Error /= 0 ) RETURN
        END IF
      END DO
    END DO

    ! 2. Combine LFE + LFC into TotalFlavScatGain/Loss
    IF ( HaveLFE .AND. HaveLFC ) THEN
      DO iChiral = 1, 2
        TotalFlavScatGain(iE1,iE2,iChiral) = FlavorGain(iE1,iE2,iChiral,iFlav_LFE) + FlavorGain(iE1,iE2,iChiral,iFlav_LFC)
        TotalFlavScatLoss(iE1,iE2,iChiral) = FlavorLoss(iE1,iE2,iChiral,iFlav_LFE) + FlavorLoss(iE1,iE2,iChiral,iFlav_LFC)
      END DO
    ELSE IF ( HaveLFE ) THEN
      DO iChiral = 1, 2
        TotalFlavScatGain(iE1,iE2,iChiral) = FlavorGain(iE1,iE2,iChiral,iFlav_LFE)
        TotalFlavScatLoss(iE1,iE2,iChiral) = FlavorLoss(iE1,iE2,iChiral,iFlav_LFE)
      END DO
    ELSE IF ( HaveLFC ) THEN
      DO iChiral = 1, 2
        TotalFlavScatGain(iE1,iE2,iChiral) = FlavorGain(iE1,iE2,iChiral,iFlav_LFC)
        TotalFlavScatLoss(iE1,iE2,iChiral) = FlavorLoss(iE1,iE2,iChiral,iFlav_LFC)
      END DO
    END IF

    ! 3. IMD (standard or BoundMuonCollisionCoefficients)
    IF ( HaveIMD ) THEN
      IF ( .NOT. BoundMuonCoefficients ) THEN
        DO iChiral = 1, 2
          iS1       = iChiral
          iS2       = 5 - iChiral
          iES_1     = ( iS1 - 1 ) * nE_G + iE1
          iES_2     = ( iS2 - 1 ) * nE_G + iE2
          KernelVal = Flavor_Tmp(iE1,iE2,3-iChiral,iFlav_IMD,iX)
          IF ( KernelVal == 0.0_DP ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            CYCLE
          END IF
          IF ( KernelVal < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          InputLoss  = KernelVal * ( W2_Node(iES_1) * wE2 )
          EventRatio = Dnu_0_Ratio(iES_1,iX) * Dnu_0_Ratio(iES_2,iX)
          IF ( EventRatio >= TINY( 1.0_DP ) .AND. IsFiniteDP( EventRatio ) &
               .AND. IsFiniteDP( InputLoss * EventRatio ) ) THEN
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = InputLoss * EventRatio
          ELSE
            PairZero(1)          = EqIsZero(iES_1)
            PairZero(2)          = EqIsZero(iES_2)
            PairDnu_0(1)         = Dnu_0(iES_1)
            PairDnu_0(2)         = Dnu_0(iES_2)
            PairOneMinusDnu_0(1) = OneMinusDnu_0(iES_1)
            PairOneMinusDnu_0(2) = OneMinusDnu_0(iES_2)
            CALL BalanceReactionPair &
              ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairOneMinusDnu_0, &
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD), FlavorLoss(iE1,iE2,iChiral,iFlav_IMD), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      ELSE
        IF ( kT <= 0.0_DP ) THEN
          Error = 1
          RETURN
        END IF
        TargetMuE = MERGE( MuE, 0.0_DP, ElectronActive .AND. ( D / (Gram / Centimeter**3) >= Eos_MinD ) )
        TargetMuM = MERGE( MuM, 0.0_DP, MuonActive )
        LogMaxDP  = LOG( HUGE( 1.0_DP ) )
        InvkT     = 1.0_DP / kT
        DO iChiral = 1, 2
          iS1          = iChiral
          iS2          = 5 - iChiral
          iES_1        = ( iS1 - 1 ) * nE_G + iE1
          iES_2        = ( iS2 - 1 ) * nE_G + iE2
          ChemicalDiff = TargetMuE - TargetMuM
          IF ( iChiral == 2 ) ChemicalDiff = -ChemicalDiff
          InputLoss    = Flavor_Tmp(iE1,iE2,3-iChiral,iFlav_IMD,iX) * ( W2_Node(iES_1) * wE2 )
          IF ( InputLoss == 0.0_DP ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            CYCLE
          END IF
          IF ( InputLoss < 0.0_DP ) THEN
            Error = 4
            RETURN
          END IF
          IF ( Dnu_0(iES_2) <= 0.0_DP .OR. Dnu_0(iES_1) <= 0.0_DP ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
            CYCLE
          END IF
          LogPhysicalRatio = ( ChemicalDiff - Energy_G(iE2) ) * InvkT - Energy_G(iE1) * InvkT
          IF ( OneMinusDnu_0(iES_1) <= 0.0_DP .OR. OneMinusDnu_0(iES_2) <= 0.0_DP ) THEN
            LogGain = LOG( InputLoss ) + LogPhysicalRatio
            IF ( LogGain > LogMaxDP ) THEN
              Error = 4
              RETURN
            END IF
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = EXP( LogGain )
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
            CYCLE
          END IF
          Dnu_0_Ratio_1    = Dnu_0(iES_1) / OneMinusDnu_0(iES_1)
          Dnu_0_Ratio_2    = Dnu_0(iES_2) / OneMinusDnu_0(iES_2)
          Dnu_0_RatioProd  = Dnu_0_Ratio_1 * Dnu_0_Ratio_2
          LogDiscreteRatio = LogDnu_0_Ratio(iES_1,iX) + LogDnu_0_Ratio(iES_2,iX)
          IF ( LogPhysicalRatio >= LogDiscreteRatio ) THEN
            IF ( Dnu_0_RatioProd > 0.0_DP .AND. IsFiniteDP( Dnu_0_RatioProd ) ) THEN
              GainCandidate = InputLoss * Dnu_0_RatioProd
              IF ( IsFiniteDP( GainCandidate ) .AND. ( GainCandidate > 0.0_DP .OR. Dnu_0_RatioProd <= 1.0_DP ) ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                CYCLE
              END IF
            ELSE IF ( Dnu_0_RatioProd == 0.0_DP .AND. ( InputLoss <= 1.0_DP &
                      .OR. ( LogDiscreteRatio < DeepZeroRatioLogThreshold .AND. InputLoss < DeepZeroInputLossLimit ) ) ) THEN
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
              CYCLE
            END IF
          ELSE
            DeltaLog = LogPhysicalRatio - LogDiscreteRatio
            IF ( DeltaLog >= ExpUnderflowLogBound .AND. Dnu_0_RatioProd > 0.0_DP .AND. IsFiniteDP( Dnu_0_RatioProd ) ) THEN
              LossCandidate = InputLoss * EXP( DeltaLog )
              IF ( LossCandidate > 0.0_DP ) THEN
                GainCandidate = LossCandidate * Dnu_0_RatioProd
                IF ( IsFiniteDP( GainCandidate ) .AND. ( GainCandidate > 0.0_DP .OR. Dnu_0_RatioProd <= 1.0_DP ) ) THEN
                  FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                  FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = LossCandidate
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
            Error = 4
            RETURN
          END IF
          IF ( SelectedLogGain < ExpZeroUnderflowLogBound ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
          ELSE
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = EXP( SelectedLogGain )
          END IF
          IF ( SelectedLogLoss < ExpZeroUnderflowLogBound ) THEN
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
          ELSE
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = EXP( SelectedLogLoss )
          END IF
        END DO
      END IF
    END IF
  END SUBROUTINE AssembleFlavorRates_Pair


  SUBROUTINE FinalizeNodeOpacities_Node &
    ( iX, iES, BoundMuonCoefficients, CollectProcessSources, &
      EmAbECIsoEnabled, SpectralEnabled, Dnu_0_Val, OneMinusDnu_0_Val, &
      Log_F0_Val, Log_OneMinusF0_Val, Chi_Val, Sigma_Val, SigmaByProc, Error )
    ! Race-free per-(iX,iES) copy of muon EmAb Chi, addition of general NES/NMS
    ! diagonal angular opacities, and bounded muon EmAb normalization for
    ! COLLAPSE(2) GPU launch.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iES
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, CollectProcessSources
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: Dnu_0_Val, OneMinusDnu_0_Val, Log_F0_Val, Log_OneMinusF0_Val
    REAL(DP), INTENT(inout) :: Chi_Val, Sigma_Val
    REAL(DP), INTENT(inout) :: SigmaByProc(nE_G_Coeff*nSpecies_Coeff,nC)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP), PARAMETER :: ExpZeroUnderflowLogBound = -746.0_DP
    INTEGER  :: nE_G, iS, iE1
    REAL(DP) :: LogChi, LogAbsorptionBound, LogEmissionBound, SelectedLogChi, LogMaxDP

    Error = 0
    nE_G  = nE_G_Coeff
    iS    = ( iES - 1 ) / nE_G + 1
    iE1   = iES - ( iS - 1 ) * nE_G

    IF ( EmAbECIsoEnabled(2) .AND. nSpecies_Coeff >= 4 .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
      Chi_Val = Chi_Muon(iE1, iS - 2, iX)
    END IF

    IF ( SpectralEnabled(iProc_NES) .AND. UseGeneralNES_Mod ) THEN
      IF ( CollectProcessSources ) SigmaByProc(iES,iC_NES) = LeptonDiag_Tmp(iE1,iS,1,iX)
      Sigma_Val = Sigma_Val + LeptonDiag_Tmp(iE1,iS,1,iX)
    END IF
    IF ( SpectralEnabled(iProc_NMS) ) THEN
      IF ( CollectProcessSources ) SigmaByProc(iES,iC_NMS) = LeptonDiag_Tmp(iE1,iS,2,iX)
      Sigma_Val = Sigma_Val + LeptonDiag_Tmp(iE1,iS,2,iX)
    END IF

    IF ( BoundMuonCoefficients .AND. nSpecies_Coeff >= 4 .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
      IF ( Chi_Val == 0.0_DP ) RETURN
      IF ( Chi_Val < 0.0_DP .OR. Dnu_0_Val < 0.0_DP .OR. OneMinusDnu_0_Val < 0.0_DP ) THEN
        Error = 4
        RETURN
      END IF
      LogMaxDP = LOG( HUGE( 1.0_DP ) )
      LogChi   = LOG( Chi_Val )
      IF ( OneMinusDnu_0_Val > 0.0_DP ) THEN
        LogAbsorptionBound = LogChi + Log_OneMinusF0_Val - LOG( OneMinusDnu_0_Val )
        IF ( Dnu_0_Val > 0.0_DP ) THEN
          LogEmissionBound = LogChi + Log_F0_Val - LOG( Dnu_0_Val )
          SelectedLogChi   = MIN( LogEmissionBound, LogAbsorptionBound )
        ELSE
          SelectedLogChi   = LogAbsorptionBound
        END IF
      ELSE IF ( Dnu_0_Val > 0.0_DP ) THEN
        SelectedLogChi = LogChi + Log_F0_Val - LOG( Dnu_0_Val )
      ELSE
        Error = 4
        RETURN
      END IF
      IF ( SelectedLogChi > LogMaxDP ) THEN
        Error = 4
        RETURN
      END IF
      IF ( SelectedLogChi < ExpZeroUnderflowLogBound ) THEN
        Chi_Val = 0.0_DP
      ELSE
        Chi_Val = EXP( SelectedLogChi )
      END IF
    END IF
  END SUBROUTINE FinalizeNodeOpacities_Node

END MODULE TwoMoment_CollisionCoefficientsModule
