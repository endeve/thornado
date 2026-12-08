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
    ComputeTemperatureFromSpecificInternalEnergy_TABLE, &
    Eos_MinD, Min_D, Max_D, Min_T, Max_T, Min_Y, Max_Y
  USE OpacityModule_TABLE, ONLY: &
    ComputeNuclearCaptureSpectrum, EC_nE, &
    FermiDirac_Scalar, DivideByFermiDirac, FermiScalingInRange, &
    GetCollisionKernelScale, ComputeEmAbIsoTables, &
    EmAb_Muon_Method, MuonCCCorrections, MuonCC_QuadratureNodes, &
    MuonCC_QuadratureWeights, nE_Muon_2D, ComputeAlignedOpacityTable, &
    NNS_Xi_Nu_N, NNS_Xi_Nu_P, NNS_Xi_NuBar_N, NNS_Xi_NuBar_P
  USE NeutrinoOpacitiesComputationModule, ONLY: &
    DiscreteScatteringBalance
  USE wlChargedLeptonScatteringTableModule, ONLY: &
    InterpolateElectronScatteringTable_Point, InterpolateMuonScatteringTable_Point
  USE wlLeptonicOpacityTableModule, ONLY: &
    LookupMixedLeptonKernelGrid
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: &
    CalculateAllPhout, &
    CalculateGeneralLeptonKernels_L0, &
    CalculateGeneralLeptonKernelPair_L0
  USE wlEosConstantsModule, ONLY: &
    mmu
  USE wlSemiLeptonicOpacityModule2D, ONLY: &
    AmpCoeffsType, Calc_AmpCoeffs, OpacityCC2D_Reactions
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
  USE NeutrinoLeptonInteractionsModule, ONLY: &
    iLFE_Nu_Forward, iLFE_Nu_Reverse, iLFE_Nub_Forward, iLFE_Nub_Reverse, &
    iLFC_Nu_Forward, iLFC_Nu_Reverse, iLFC_Nub_Forward, iLFC_Nub_Reverse, &
    iIMD_Nu_Forward, iIMD_Nub_Forward

  IMPLICIT NONE
  PRIVATE

  ! Physical unit conversion (fm^3 / cm^3) for NNS many-body baryon number density.
  REAL(DP), PARAMETER :: CubicFemtometerPerCubicCentimeter = 1.0e-39_DP
  ! Roundoff tolerance factor for detecting uncapped Fermi-Dirac odds in BoundMuonCollisionCoefficients.
  REAL(DP), PARAMETER :: UncappedRatioRoundoffFactor        = 64.0_DP
  ! Conservative IEEE DP underflow guard for EXP(DeltaLog) in BoundMuonCollisionCoefficients (LOG(TINY) ~ -708.4).
  REAL(DP), PARAMETER :: ExpUnderflowLogBound              = -700.0_DP

  ! Stage-shared energy grid, DG limiter operators, and coupling configuration
  ! (allocated and mapped once; read-only inside GPU kernels).
  LOGICAL :: Collision_Initialized = .FALSE.
  INTEGER :: Collision_nE_G = 0, Collision_nSpecies = 0, Collision_nDOFE = 0, Collision_nE = 0
  INTEGER :: Collision_nFaces = 0, Collision_nX_P = 0, Collision_nECFine = 1
  INTEGER :: Collision_nMuonPoints = 0, Collision_nLeptonScatPoints = 0, Collision_nChargedTablePoints = 0
  LOGICAL :: Collision_UseGeneralNES = .FALSE.
  LOGICAL :: Collision_UseLeptonTables(5) = .FALSE.
  LOGICAL :: Collision_NNSWeakMagnetism = .FALSE.
  LOGICAL :: Collision_NNSManyBody = .FALSE.

  INTEGER,  ALLOCATABLE :: Collision_EnergyElement(:)
  REAL(DP), ALLOCATABLE :: Collision_Energy(:), Collision_EnergyMeV(:), Collision_EnergyFraction(:)
  REAL(DP), ALLOCATABLE :: Collision_EnergyDG(:,:), Collision_QuadWeights(:), Collision_Reconstruction(:,:)
  REAL(DP), ALLOCATABLE :: Collision_ElementWidthsMeV(:), Collision_OpacityWeights(:)
  REAL(DP), ALLOCATABLE :: Collision_Couplings(:,:), Collision_NuPairCouplings(:,:)

  ! Per-point opacity scratch arrays (iX = spatial node on GPU, thread id on CPU).
  REAL(DP), ALLOCATABLE :: Scratch_Dnu_0_2D(:,:,:), Scratch_Vacancy2D(:,:,:), Scratch_ElementMeans(:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_ElectronChi(:,:,:), Scratch_MuonChi(:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Iso(:,:,:,:), Scratch_CaptureChi(:,:), Scratch_CaptureFine(:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Kernel(:,:,:,:), Scratch_NNSKernel(:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_ChargedLepton(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Scattering(:,:,:,:,:), Scratch_Flavor(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_FlavorReverse(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Diagonal(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_EquilibriumRatio(:,:), Scratch_InvEquilibriumRatio(:,:)
  REAL(DP), ALLOCATABLE :: Scratch_MuonMassN(:), Scratch_MuonMassP(:)
  REAL(DP), ALLOCATABLE :: Scratch_MuonUN(:), Scratch_MuonUP(:)
  TYPE(AmpCoeffsType), ALLOCATABLE :: Scratch_MuonCoeffs1(:), Scratch_MuonCoeffs23(:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( Collision_Initialized, Collision_nE_G, Collision_nSpecies, Collision_nDOFE, Collision_nE, &
  !$OMP   Collision_nFaces, Collision_nX_P, Collision_nECFine, &
  !$OMP   Collision_nMuonPoints, Collision_nLeptonScatPoints, Collision_nChargedTablePoints, &
  !$OMP   Collision_UseGeneralNES, Collision_UseLeptonTables, &
  !$OMP   Collision_NNSWeakMagnetism, Collision_NNSManyBody, &
  !$OMP   Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
  !$OMP   Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
  !$OMP   Collision_ElementWidthsMeV, Collision_OpacityWeights, &
  !$OMP   Collision_Couplings, Collision_NuPairCouplings, &
  !$OMP   Scratch_Dnu_0_2D, Scratch_Vacancy2D, Scratch_ElementMeans, &
  !$OMP   Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
  !$OMP   Scratch_CaptureChi, Scratch_CaptureFine, &
  !$OMP   Scratch_Kernel, Scratch_NNSKernel, &
  !$OMP   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorReverse, &
  !$OMP   Scratch_Diagonal, Scratch_EquilibriumRatio, Scratch_InvEquilibriumRatio, &
  !$OMP   Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
  !$OMP   Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( Collision_Initialized, Collision_nE_G, Collision_nSpecies, Collision_nDOFE, Collision_nE, &
  !$ACC   Collision_nFaces, Collision_nX_P, Collision_nECFine, &
  !$ACC   Collision_nMuonPoints, Collision_nLeptonScatPoints, Collision_nChargedTablePoints, &
  !$ACC   Collision_UseGeneralNES, Collision_UseLeptonTables, &
  !$ACC   Collision_NNSWeakMagnetism, Collision_NNSManyBody, &
  !$ACC   Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
  !$ACC   Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
  !$ACC   Collision_ElementWidthsMeV, Collision_OpacityWeights, &
  !$ACC   Collision_Couplings, Collision_NuPairCouplings, &
  !$ACC   Scratch_Dnu_0_2D, Scratch_Vacancy2D, Scratch_ElementMeans, &
  !$ACC   Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
  !$ACC   Scratch_CaptureChi, Scratch_CaptureFine, &
  !$ACC   Scratch_Kernel, Scratch_NNSKernel, &
  !$ACC   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorReverse, &
  !$ACC   Scratch_Diagonal, Scratch_EquilibriumRatio, Scratch_InvEquilibriumRatio, &
  !$ACC   Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
  !$ACC   Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#endif

  PUBLIC :: InitializeCollisionCoefficients, FinalizeCollisionCoefficients
  PUBLIC :: EstimateCollisionCoefficientsBytesPerPoint
  PUBLIC :: GetAcceptedEmAbChi
  PUBLIC :: ComputeCollisionStage_EOSAndDnu0_Point
  PUBLIC :: ComputeCollisionStage_EmAbECIso_Point
  PUBLIC :: ComputeCollisionStage_ScatteringAndPairOpacities_Point
  PUBLIC :: ComputeCollisionStage_LeptonicTables_Point
  PUBLIC :: ComputeCollisionStage_LeptonKernels_Pair
  PUBLIC :: ComputeCollisionStage_LeptonKernels_Point
  PUBLIC :: ComputeCollisionStage_MuonEmAb2D_Prep_Point
  PUBLIC :: ComputeCollisionStage_MuonEmAb2D_EnergyNode
  PUBLIC :: ComputeCollisionStage_FinalizeRates_Point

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
    ! Dnu_0_2D + Vacancy2D (2*nE_G), ElementMeans (nE*nS), ElectronChi (2*nE_G),
    ! Iso (4*nE_G), CaptureChi (nE_G), CaptureFine (nECFine), Kernel (2*nE^2),
    ! NNSKernel (nE^2), EquilibriumRatio + InvEquilibriumRatio (2*nE_G*nS).
    RealCount = 9_INT64 * nE64 + 2_INT64 * nE64 * nS64 + INT( MAX( 1, nE ), INT64 ) * nS64 + nECFine64 + 3_INT64 * nE2
    IF ( ANY( UseLeptonTables(1:2) ) ) RealCount = RealCount + 4_INT64 * nE2
    IF ( GeneralNES .OR. nSpecies >= 4 ) RealCount = RealCount + 2_INT64 * nE2 * nS64 + 2_INT64 * nE64 * nS64
    IF ( nSpecies >= 4 ) RealCount = RealCount + 2_INT64 * nE64 + 10_INT64 * nE2 + 64_INT64
    EstimateCollisionCoefficientsBytesPerPoint = 8_INT64 * RealCount
  END FUNCTION EstimateCollisionCoefficientsBytesPerPoint


  SUBROUTINE InitializeCollisionCoefficients &
    ( nE_G, nSpecies, nDOFE, nE, nFaces, nX_P, &
      EnergyDG, QuadWeights, Reconstruction, OpacityWeights, &
      Couplings, NuPairCouplings, GeneralNES, UseLeptonTables, &
      NNSWeakMagnetism, NNSManyBody, EnergyCell, EnergyFraction, &
      ElementWidthsMeV, Error )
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

    INTEGER :: nECFine, nMuonPoints, nLeptonScatPoints, nChargedTablePoints, iStat, iE, iNodeE, iN_E
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nE_G < 1 .OR. nDOFE < 1 .OR. nE < 1 .OR. nFaces < nDOFE .OR. nX_P < 1 ) RETURN
    IF ( nE_G /= nDOFE * nE ) RETURN
    IF ( nSpecies < 2 .OR. nSpecies > 6 .OR. MOD(nSpecies, 2) /= 0 ) RETURN
    IF ( ANY(OpacityWeights <= 0.0_DP) .OR. ANY(Couplings < 0.0_DP) .OR. ANY(NuPairCouplings < 0.0_DP) ) RETURN
    IF ( ANY(ElementWidthsMeV <= 0.0_DP) .OR. ANY(QuadWeights <= 0.0_DP) ) RETURN

    nECFine             = MAX( 1, EC_nE )
    nMuonPoints         = MERGE( nX_P, 1, nSpecies >= 4 )
    nLeptonScatPoints   = MERGE( nX_P, 1, GeneralNES .OR. nSpecies >= 4 )
    nChargedTablePoints = MERGE( nX_P, 1, ANY(UseLeptonTables(1:2)) )
    NeedAlloc = .NOT. Collision_Initialized &
      .OR. Collision_nE_G /= nE_G .OR. Collision_nSpecies /= nSpecies .OR. Collision_nDOFE /= nDOFE &
      .OR. Collision_nE /= nE .OR. Collision_nFaces /= nFaces &
      .OR. Collision_nX_P < nX_P .OR. Collision_nECFine /= nECFine &
      .OR. Collision_nMuonPoints < nMuonPoints &
      .OR. Collision_nLeptonScatPoints < nLeptonScatPoints &
      .OR. Collision_nChargedTablePoints < nChargedTablePoints

    IF ( NeedAlloc ) THEN
      CALL FinalizeCollisionCoefficients()
      Error = 5
      ALLOCATE( Collision_EnergyElement(nE_G), Collision_Energy(nE_G), Collision_EnergyMeV(nE_G), Collision_EnergyFraction(nE_G), &
                Collision_EnergyDG(nDOFE,nE), Collision_QuadWeights(nDOFE), Collision_Reconstruction(nFaces,nDOFE), &
                Collision_ElementWidthsMeV(nE), Collision_OpacityWeights(nE_G), &
                Collision_Couplings(2,nSpecies), Collision_NuPairCouplings(2,nSpecies), &
                Scratch_Dnu_0_2D(nDOFE,nE,nX_P), Scratch_Vacancy2D(nDOFE,nE,nX_P), &
                Scratch_ElementMeans(nE,nSpecies,nX_P), &
                Scratch_ElectronChi(nE_G,2,nX_P), Scratch_MuonChi(nE_G,2,nMuonPoints), &
                Scratch_Iso(nE_G,2,2,nX_P), Scratch_CaptureChi(nE_G,nX_P), &
                Scratch_CaptureFine(nECFine,nX_P), &
                Scratch_Kernel(nE_G,nE_G,2,nX_P), Scratch_NNSKernel(nE_G,nE_G,nX_P), &
                Scratch_ChargedLepton(nE_G,nE_G,4,nChargedTablePoints), &
                Scratch_Scattering(nE_G,nE_G,nSpecies,2,nLeptonScatPoints), &
                Scratch_Flavor(nE_G,nE_G,2,3,nMuonPoints), &
                Scratch_FlavorReverse(nE_G,nE_G,2,2,nMuonPoints), &
                Scratch_Diagonal(nE_G,nSpecies,2,nLeptonScatPoints), &
                Scratch_EquilibriumRatio(nE_G*nSpecies,nX_P), Scratch_InvEquilibriumRatio(nE_G*nSpecies,nX_P), &
                Scratch_MuonMassN(nMuonPoints), Scratch_MuonMassP(nMuonPoints), &
                Scratch_MuonUN(nMuonPoints), Scratch_MuonUP(nMuonPoints), &
                Scratch_MuonCoeffs1(nMuonPoints), Scratch_MuonCoeffs23(nMuonPoints), &
                STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionCoefficients()
        RETURN
      END IF
      Collision_nE_G                = nE_G
      Collision_nSpecies            = nSpecies
      Collision_nDOFE               = nDOFE
      Collision_nE                  = nE
      Collision_nFaces              = nFaces
      Collision_nX_P                = nX_P
      Collision_nECFine             = nECFine
      Collision_nMuonPoints         = nMuonPoints
      Collision_nLeptonScatPoints   = nLeptonScatPoints
      Collision_nChargedTablePoints = nChargedTablePoints
    END IF

    Collision_UseGeneralNES       = GeneralNES
    Collision_UseLeptonTables  = UseLeptonTables
    Collision_NNSWeakMagnetism = NNSWeakMagnetism
    Collision_NNSManyBody      = NNSManyBody
    Collision_EnergyElement       = EnergyCell
    Collision_EnergyFraction   = EnergyFraction
    Collision_EnergyDG         = EnergyDG
    Collision_QuadWeights      = QuadWeights
    Collision_Reconstruction   = Reconstruction
    Collision_ElementWidthsMeV = ElementWidthsMeV
    Collision_OpacityWeights   = OpacityWeights
    Collision_Couplings        = Couplings
    Collision_NuPairCouplings  = NuPairCouplings

    DO iE = 1, nE
      DO iNodeE = 1, nDOFE
        iN_E = (iE - 1) * nDOFE + iNodeE
        Collision_Energy(iN_E)    = EnergyDG(iNodeE,iE)
        Collision_EnergyMeV(iN_E) = EnergyDG(iNodeE,iE) / MeV
      END DO
    END DO

    IF ( .NOT. ALL(IsFiniteDP(Collision_Energy)) .OR. ANY(Collision_Energy <= 0.0_DP) ) THEN
      Error = 1
      RETURN
    END IF

    Collision_Initialized = .TRUE.

    IF ( NeedAlloc ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO &
      !$OMP ( Collision_Initialized, Collision_nE_G, Collision_nSpecies, Collision_nDOFE, Collision_nE, &
      !$OMP   Collision_nFaces, Collision_nX_P, Collision_nECFine, &
      !$OMP   Collision_nMuonPoints, Collision_nLeptonScatPoints, Collision_nChargedTablePoints, &
      !$OMP   Collision_UseGeneralNES, Collision_UseLeptonTables, &
      !$OMP   Collision_NNSWeakMagnetism, Collision_NNSManyBody )
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( to: Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
      !$OMP          Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
      !$OMP          Collision_ElementWidthsMeV, Collision_OpacityWeights, &
      !$OMP          Collision_Couplings, Collision_NuPairCouplings ) &
      !$OMP MAP( alloc: Scratch_Dnu_0_2D, Scratch_Vacancy2D, Scratch_ElementMeans, &
      !$OMP             Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$OMP             Scratch_CaptureChi, Scratch_CaptureFine, &
      !$OMP             Scratch_Kernel, Scratch_NNSKernel, &
      !$OMP             Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorReverse, &
      !$OMP             Scratch_Diagonal, Scratch_EquilibriumRatio, Scratch_InvEquilibriumRatio, &
      !$OMP             Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$OMP             Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( Collision_Initialized, Collision_nE_G, Collision_nSpecies, Collision_nDOFE, Collision_nE, &
      !$ACC                Collision_nFaces, Collision_nX_P, Collision_nECFine, &
      !$ACC                Collision_nMuonPoints, Collision_nLeptonScatPoints, Collision_nChargedTablePoints, &
      !$ACC                Collision_UseGeneralNES, Collision_UseLeptonTables, &
      !$ACC                Collision_NNSWeakMagnetism, Collision_NNSManyBody )
      !$ACC ENTER DATA COPYIN( Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
      !$ACC                    Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
      !$ACC                    Collision_ElementWidthsMeV, Collision_OpacityWeights, &
      !$ACC                    Collision_Couplings, Collision_NuPairCouplings ) &
      !$ACC CREATE( Scratch_Dnu_0_2D, Scratch_Vacancy2D, Scratch_ElementMeans, &
      !$ACC         Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$ACC         Scratch_CaptureChi, Scratch_CaptureFine, &
      !$ACC         Scratch_Kernel, Scratch_NNSKernel, &
      !$ACC         Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorReverse, &
      !$ACC         Scratch_Diagonal, Scratch_EquilibriumRatio, Scratch_InvEquilibriumRatio, &
      !$ACC         Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$ACC         Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#endif
    ELSE
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO( Collision_UseGeneralNES, Collision_UseLeptonTables, &
      !$OMP                   Collision_NNSWeakMagnetism, Collision_NNSManyBody, &
      !$OMP                   Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
      !$OMP                   Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
      !$OMP                   Collision_ElementWidthsMeV, Collision_OpacityWeights, &
      !$OMP                   Collision_Couplings, Collision_NuPairCouplings )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( Collision_UseGeneralNES, Collision_UseLeptonTables, &
      !$ACC                Collision_NNSWeakMagnetism, Collision_NNSManyBody, &
      !$ACC                Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
      !$ACC                Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
      !$ACC                Collision_ElementWidthsMeV, Collision_OpacityWeights, &
      !$ACC                Collision_Couplings, Collision_NuPairCouplings )
#endif
    END IF

    Error = 0
  END SUBROUTINE InitializeCollisionCoefficients


  SUBROUTINE FinalizeCollisionCoefficients()
    ! Release all module-level GPU maps and host allocations.
    IF ( Collision_Initialized ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
      !$OMP               Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
      !$OMP               Collision_ElementWidthsMeV, Collision_OpacityWeights, &
      !$OMP               Collision_Couplings, Collision_NuPairCouplings, &
      !$OMP               Scratch_Dnu_0_2D, Scratch_Vacancy2D, Scratch_ElementMeans, &
      !$OMP               Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$OMP               Scratch_CaptureChi, Scratch_CaptureFine, &
      !$OMP               Scratch_Kernel, Scratch_NNSKernel, &
      !$OMP               Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorReverse, &
      !$OMP               Scratch_Diagonal, Scratch_EquilibriumRatio, Scratch_InvEquilibriumRatio, &
      !$OMP               Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$OMP               Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA DELETE( Collision_EnergyElement, Collision_Energy, Collision_EnergyMeV, Collision_EnergyFraction, &
      !$ACC                   Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
      !$ACC                   Collision_ElementWidthsMeV, Collision_OpacityWeights, &
      !$ACC                   Collision_Couplings, Collision_NuPairCouplings, &
      !$ACC                   Scratch_Dnu_0_2D, Scratch_Vacancy2D, Scratch_ElementMeans, &
      !$ACC                   Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$ACC                   Scratch_CaptureChi, Scratch_CaptureFine, &
      !$ACC                   Scratch_Kernel, Scratch_NNSKernel, &
      !$ACC                   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorReverse, &
      !$ACC                   Scratch_Diagonal, Scratch_EquilibriumRatio, Scratch_InvEquilibriumRatio, &
      !$ACC                   Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$ACC                   Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#endif
    END IF
    IF ( ALLOCATED(Collision_EnergyElement) )       DEALLOCATE( Collision_EnergyElement )
    IF ( ALLOCATED(Collision_Energy) )           DEALLOCATE( Collision_Energy )
    IF ( ALLOCATED(Collision_EnergyMeV) )        DEALLOCATE( Collision_EnergyMeV )
    IF ( ALLOCATED(Collision_EnergyFraction) )   DEALLOCATE( Collision_EnergyFraction )
    IF ( ALLOCATED(Collision_EnergyDG) )         DEALLOCATE( Collision_EnergyDG )
    IF ( ALLOCATED(Collision_QuadWeights) )      DEALLOCATE( Collision_QuadWeights )
    IF ( ALLOCATED(Collision_Reconstruction) )   DEALLOCATE( Collision_Reconstruction )
    IF ( ALLOCATED(Collision_ElementWidthsMeV) ) DEALLOCATE( Collision_ElementWidthsMeV )
    IF ( ALLOCATED(Collision_OpacityWeights) )   DEALLOCATE( Collision_OpacityWeights )
    IF ( ALLOCATED(Collision_Couplings) )        DEALLOCATE( Collision_Couplings )
    IF ( ALLOCATED(Collision_NuPairCouplings) )  DEALLOCATE( Collision_NuPairCouplings )
    IF ( ALLOCATED(Scratch_Dnu_0_2D) )       DEALLOCATE( Scratch_Dnu_0_2D )
    IF ( ALLOCATED(Scratch_Vacancy2D) )          DEALLOCATE( Scratch_Vacancy2D )
    IF ( ALLOCATED(Scratch_ElementMeans) )      DEALLOCATE( Scratch_ElementMeans )
    IF ( ALLOCATED(Scratch_ElectronChi) )    DEALLOCATE( Scratch_ElectronChi )
    IF ( ALLOCATED(Scratch_MuonChi) )        DEALLOCATE( Scratch_MuonChi )
    IF ( ALLOCATED(Scratch_Iso) )            DEALLOCATE( Scratch_Iso )
    IF ( ALLOCATED(Scratch_CaptureChi) )     DEALLOCATE( Scratch_CaptureChi )
    IF ( ALLOCATED(Scratch_CaptureFine) )    DEALLOCATE( Scratch_CaptureFine )
    IF ( ALLOCATED(Scratch_Kernel) )         DEALLOCATE( Scratch_Kernel )
    IF ( ALLOCATED(Scratch_NNSKernel) )      DEALLOCATE( Scratch_NNSKernel )
    IF ( ALLOCATED(Scratch_ChargedLepton) )  DEALLOCATE( Scratch_ChargedLepton )
    IF ( ALLOCATED(Scratch_Scattering) )     DEALLOCATE( Scratch_Scattering )
    IF ( ALLOCATED(Scratch_Flavor) )         DEALLOCATE( Scratch_Flavor )
    IF ( ALLOCATED(Scratch_FlavorReverse) )      DEALLOCATE( Scratch_FlavorReverse )
    IF ( ALLOCATED(Scratch_Diagonal) )       DEALLOCATE( Scratch_Diagonal )
    IF ( ALLOCATED(Scratch_EquilibriumRatio) )           DEALLOCATE( Scratch_EquilibriumRatio )
    IF ( ALLOCATED(Scratch_InvEquilibriumRatio) )        DEALLOCATE( Scratch_InvEquilibriumRatio )
    IF ( ALLOCATED(Scratch_MuonMassN) )      DEALLOCATE( Scratch_MuonMassN )
    IF ( ALLOCATED(Scratch_MuonMassP) )      DEALLOCATE( Scratch_MuonMassP )
    IF ( ALLOCATED(Scratch_MuonUN) )         DEALLOCATE( Scratch_MuonUN )
    IF ( ALLOCATED(Scratch_MuonUP) )         DEALLOCATE( Scratch_MuonUP )
    IF ( ALLOCATED(Scratch_MuonCoeffs1) )    DEALLOCATE( Scratch_MuonCoeffs1 )
    IF ( ALLOCATED(Scratch_MuonCoeffs23) )   DEALLOCATE( Scratch_MuonCoeffs23 )
    Collision_Initialized         = .FALSE.
    Collision_nE_G                = 0
    Collision_nSpecies            = 0
    Collision_nDOFE               = 0
    Collision_nE                  = 0
    Collision_nFaces              = 0
    Collision_nX_P                = 0
    Collision_nECFine             = 1
    Collision_nMuonPoints         = 0
    Collision_nLeptonScatPoints   = 0
    Collision_nChargedTablePoints = 0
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
      GetAcceptedEmAbChi = Scratch_ElectronChi(iN_E,iS,iX)
    ELSE IF ( iS >= 3 .AND. iS <= 4 .AND. EmAbMuon ) THEN
      GetAcceptedEmAbChi = Scratch_MuonChi(iN_E,iS-2,iX)
    END IF
  END FUNCTION GetAcceptedEmAbChi


  SUBROUTINE EnsureChemicalPotentials &
    ( D, T, Ye, Ym, NeedE, NeedM, NeedNP, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Error )
    ! Lazily interpolate required EOS chemical potentials at most once per evaluation.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym
    LOGICAL,  INTENT(in)    :: NeedE, NeedM, NeedNP
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCapacity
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
                                               PairCapacity_Option=MuonPairCapacity )
      IF ( Error /= 0 ) RETURN
      HaveMuM = .TRUE.
    END IF
  END SUBROUTINE EnsureChemicalPotentials


  SUBROUTINE ComputeCollisionStage_EOSAndDnu0_Point &
    ( iX, D_In, Ye, Ym, V, Cap, SpecificEnergy, &
      RecoverTemperature, NeedEquilibrium, NeedOpacityRates, BoundMuonCoefficients, &
      ElectronActive, MuonActive, EmAbECIsoEnabled, SpectralEnabled, &
      HaveCachedState, LastT, LastYe, LastYm, LastYp, LastMuM, LastHaveMuM, &
      T_State, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, &
      kT, T_MeV, Log10T, &
      ElectronChemicalPotential, MuonChemicalPotential, ThermalEnergy, OutMuonPairCapacity, &
      Dnu_0, Vacancies, LogFermiDirac, LogFermiDiracVacancy, EquilibriumIsZero, &
      ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients, &
      TargetEvaluations, CoefficientEvaluations, NeedRatesOut, ReuseNonMuon, ReuseMuon, &
      Error, StageCode, ReasonCode )
    ! Stage 1 of coefficient evaluation: recover T from SpecificEnergy (when needed),
    ! check exact (T, Ye, Ym) and split (T, Ye, Ye+Ym) / MuM cache, evaluate limited
    ! Fermi-Dirac equilibrium target, and precompute all required EOS chemical potentials
    ! (MuE, MuM, MuN, MuP) once so downstream opacity kernels never re-query EOS.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D_In, Ye, Ym, V(3), Cap, SpecificEnergy
    LOGICAL,  INTENT(in)    :: RecoverTemperature, NeedEquilibrium, NeedOpacityRates
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, ElectronActive, MuonActive
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    LOGICAL,  INTENT(in)    :: HaveCachedState, LastHaveMuM
    REAL(DP), INTENT(in)    :: LastT, LastYe, LastYm, LastYp, LastMuM
    REAL(DP), INTENT(inout) :: T_State
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCapacity
    REAL(DP), INTENT(inout) :: kT, T_MeV, Log10T
    REAL(DP), INTENT(inout) :: ElectronChemicalPotential, MuonChemicalPotential
    REAL(DP), INTENT(inout) :: ThermalEnergy, OutMuonPairCapacity
    REAL(DP), INTENT(inout) :: Dnu_0(Collision_nE_G*Collision_nSpecies), Vacancies(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: LogFermiDirac(Collision_nE_G*Collision_nSpecies), LogFermiDiracVacancy(Collision_nE_G*Collision_nSpecies)
    LOGICAL,  INTENT(inout) :: EquilibriumIsZero(Collision_nE_G*Collision_nSpecies)
    LOGICAL,  INTENT(inout) :: ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients
    INTEGER,  INTENT(inout) :: TargetEvaluations, CoefficientEvaluations
    LOGICAL,  INTENT(out)   :: NeedRatesOut, ReuseNonMuon, ReuseMuon
    INTEGER,  INTENT(out)   :: Error, StageCode, ReasonCode

    LOGICAL  :: NeedEq, NeedRates, NeedE, NeedM, NeedNP, PrevHaveRates
    REAL(DP) :: D, T
    INTEGER  :: nES

    D            = D_In
    T            = T_State
    HaveMuE      = .FALSE.
    HaveMuM      = .FALSE.
    HaveMuNP     = .FALSE.
    MuE          = 0.0_DP
    MuM          = 0.0_DP
    MuN          = 0.0_DP
    MuP          = 0.0_DP
    MuonPairCapacity  = 0.0_DP
    NeedRatesOut = .FALSE.
    ReuseNonMuon = .FALSE.
    ReuseMuon    = .FALSE.
    Error        = 1
    StageCode       = iStage_EvalCoefficients
    ReasonCode   = iReason_InvalidInput

    IF ( .NOT. Collision_Initialized .OR. iX < 1 .OR. iX > Collision_nX_P ) RETURN

    IF ( RecoverTemperature ) THEN
      CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE( D, SpecificEnergy, Ye, Ym, T, T_State, Error )
      IF ( Error /= 0 ) THEN
        StageCode     = iStage_EOSRecovery
        ReasonCode = iReason_EOSRecovery
        RETURN
      END IF
    END IF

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
    IF ( NeedEq .OR. NeedRates ) EquilibriumReady = .FALSE.
    IF ( NeedRates ) THEN
      RatesReady         = .FALSE.
      ActualCoefficients = .FALSE.
    END IF

    nES = Collision_nE_G * Collision_nSpecies
    IF ( nES < 1 .OR. nES > nMaxEnergySpeciesNodes .OR. Collision_nE > nMaxEnergySpeciesNodes ) RETURN
    IF ( SIZE(Dnu_0) /= nES .OR. SIZE(Vacancies) /= nES .OR. SIZE(EquilibriumIsZero) /= nES ) RETURN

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
        ( iX, D, T, Ye, Ym, ElectronActive, MuonActive, Cap, BoundMuonCoefficients, &
          kT, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, &
          Dnu_0, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
          ElectronChemicalPotential, MuonChemicalPotential, ThermalEnergy, OutMuonPairCapacity, Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_Dnu0Failed
        RETURN
      END IF
      EquilibriumReady     = .TRUE.
      EquilibriumIsZero = .FALSE.
    END IF

    IF ( NeedRates ) THEN
      NeedE  = SpectralEnabled(iProc_NES) .OR. SpectralEnabled(iProc_Pair) .OR. SpectralEnabled(iProc_NuPair) &
               .OR. SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) .OR. SpectralEnabled(iProc_IMD)
      NeedM  = EmAbECIsoEnabled(2) .OR. SpectralEnabled(iProc_NMS) &
               .OR. SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) .OR. SpectralEnabled(iProc_IMD)
      NeedNP = EmAbECIsoEnabled(2) .OR. SpectralEnabled(iProc_NNS) .OR. SpectralEnabled(iProc_NuPair)
      CALL EnsureChemicalPotentials &
        ( D, T, Ye, Ym, NeedE, NeedM, NeedNP, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Error )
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

    T_State    = T
    Error      = 0
    StageCode     = iStage_None
    ReasonCode = iReason_OK
  END SUBROUTINE ComputeCollisionStage_EOSAndDnu0_Point


  SUBROUTINE ComputeDiscreteDnu_0 &
    ( iX, D, T, Ye, Ym, ElectronActive, MuonActive, UpperCap, BoundMuonCoefficients, &
      kT, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, &
      Dnu_0, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
      OutElectronChemPot, OutMuonChemPot, OutThermalEnergy, OutMuonPairCapacity, Error )
    ! Evaluate Fermi-Dirac nodal equilibrium values at (D, T, Ye, Ym) and apply the
    ! shared energy-DG limiter LimitEquilibriumValues using flat per-point 2D scratch
    ! (zero rank-remapped POINTERs, zero large stack arrays).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, UpperCap, kT
    LOGICAL,  INTENT(in)    :: ElectronActive, MuonActive, BoundMuonCoefficients
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCapacity
    REAL(DP), INTENT(inout) :: Dnu_0(Collision_nE_G*Collision_nSpecies), Vacancies(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: LogFermiDirac(Collision_nE_G*Collision_nSpecies), LogFermiDiracVacancy(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(out)   :: OutElectronChemPot, OutMuonChemPot, OutThermalEnergy, OutMuonPairCapacity
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: TargetMuE, TargetMuM, MuNu, Chirality, Occupied, Vacancy, Arg, f0_Max
    INTEGER  :: nNodes, nElements, nE_G, nSpecies, iS, iE, iNodeE, iFirst, iFamily, iES
    LOGICAL  :: ChargedActive(2)

    OutElectronChemPot = 0.0_DP
    OutMuonChemPot     = 0.0_DP
    OutThermalEnergy   = 0.0_DP
    OutMuonPairCapacity     = 0.0_DP
    Error              = 1

    nNodes    = Collision_nDOFE
    nElements = Collision_nE
    nE_G        = Collision_nE_G
    nSpecies  = Collision_nSpecies
    IF ( UpperCap <= 0.0_DP .OR. UpperCap > 1.0_DP ) RETURN

    f0_Max           = MIN( UpperCap, 1.0_DP - EPSILON(1.0_DP) )
    ChargedActive(1) = ElectronActive .AND. (D / (Gram / Centimeter**3) >= Eos_MinD)
    ChargedActive(2) = MuonActive     .AND. (nSpecies >= 4)

    IF ( ChargedActive(1) .OR. ChargedActive(2) ) THEN
      CALL EnsureChemicalPotentials &
        ( D, T, Ye, Ym, ChargedActive(1), ChargedActive(2), .TRUE., &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    TargetMuE = MERGE( MuE, 0.0_DP, ChargedActive(1) )
    TargetMuM = MERGE( MuM, 0.0_DP, ChargedActive(2) )
    IF ( ChargedActive(2) ) THEN
      OutMuonChemPot = MuM
      OutMuonPairCapacity = MuonPairCapacity
    END IF

    IF ( BoundMuonCoefficients ) THEN
      IF ( SIZE(LogFermiDirac) /= nE_G * nSpecies .OR. SIZE(LogFermiDiracVacancy) /= nE_G * nSpecies ) RETURN
      OutElectronChemPot = TargetMuE
      OutMuonChemPot     = TargetMuM
      OutThermalEnergy   = kT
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
          Arg = (Collision_EnergyDG(iNodeE,iE) - MuNu) / kT
          IF ( Arg >= 0.0_DP ) THEN
            Occupied = FermiDirac_Scalar( Collision_EnergyDG(iNodeE,iE), MuNu, kT )
            Vacancy  = 1.0_DP - Occupied
          ELSE
            Vacancy  = FermiDirac_Scalar( -Collision_EnergyDG(iNodeE,iE), -MuNu, kT )
            Occupied = 1.0_DP - Vacancy
          END IF
          Scratch_Dnu_0_2D(iNodeE,iE,iX) = Occupied
          Scratch_Vacancy2D(iNodeE,iE,iX)    = Vacancy
          IF ( BoundMuonCoefficients ) THEN
            iES = iFirst + (iE - 1) * nNodes + iNodeE - 1
            IF ( Occupied > 0.0_DP ) THEN
              LogFermiDirac(iES) = LOG(Occupied)
            ELSE
              LogFermiDirac(iES) = -Arg
            END IF
            IF ( Vacancy > 0.0_DP ) THEN
              LogFermiDiracVacancy(iES) = LOG(Vacancy)
            ELSE
              LogFermiDiracVacancy(iES) = Arg
            END IF
          END IF
        END DO
      END DO

      CALL LimitEquilibriumValues &
        ( Collision_EnergyDG, Collision_QuadWeights, Collision_Reconstruction, &
          Scratch_Dnu_0_2D(:,:,iX), f0_Max, Scratch_ElementMeans(:,iS,iX), Error, &
          Vacancies_Option = Scratch_Vacancy2D(:,:,iX) )
      IF ( Error /= 0 ) RETURN

      DO iE = 1, nElements
        DO iNodeE = 1, nNodes
          iES = iFirst + (iE - 1) * nNodes + iNodeE - 1
          Dnu_0(iES) = Scratch_Dnu_0_2D(iNodeE,iE,iX)
          Vacancies(iES)    = Scratch_Vacancy2D(iNodeE,iE,iX)
        END DO
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeDiscreteDnu_0


  SUBROUTINE ComputeCollisionStage_EmAbECIso_Point &
    ( iX, D, T, Ye, Ym, T_In, Ye_In, CollectProcessSources, ReuseNonMuon, ReuseMuon, &
      EmAbECIsoEnabled, SpectralEnabled, Dnu_0, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      SigmaByProcess, Error )
    ! Stage 2a-i: initialize rate accumulators for point iX and evaluate electron EmAb,
    ! nuclear EC, and Iso scattering. Reuses cached tables when ReuseNonMuon=.TRUE.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_In, Ye_In
    LOGICAL,  INTENT(in)    :: CollectProcessSources, ReuseNonMuon, ReuseMuon
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: Dnu_0(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(out)   :: Chi(Collision_nE_G*Collision_nSpecies), Sigma(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(out)   :: ScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(out)   :: ScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(out)   :: PairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(out)   :: PairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(out)   :: FlavorGain(Collision_nE_G,Collision_nE_G,2,nFlavProcesses)
    REAL(DP), INTENT(out)   :: FlavorLoss(Collision_nE_G,Collision_nE_G,2,nFlavProcesses)
    REAL(DP), INTENT(out)   :: TotalScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    REAL(DP), INTENT(out)   :: TotalScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    REAL(DP), INTENT(out)   :: TotalPairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    REAL(DP), INTENT(out)   :: TotalPairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    REAL(DP), INTENT(out)   :: SigmaByProcess(Collision_nE_G*Collision_nSpecies,nC)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: FourPiE2
    INTEGER  :: nE_G, nSpecies, nES, iN_E, iS, iChiral, iES

    Error    = 1
    nE_G     = Collision_nE_G
    nSpecies = Collision_nSpecies
    nES      = nE_G * nSpecies
    IF ( nES > nMaxEnergySpeciesNodes .OR. SIZE(Dnu_0) /= nES ) RETURN

    Chi   = 0.0_DP
    Sigma = 0.0_DP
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
      IF ( EmAbECIsoEnabled(2) .AND. .NOT. ReuseMuon ) Scratch_MuonChi(:,:,iX) = 0.0_DP
      IF ( ( SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) ) .AND. .NOT. ReuseMuon ) THEN
        Scratch_FlavorReverse(:,:,:,:,iX) = 0.0_DP
      END IF
    END IF
    IF ( SpectralEnabled(iProc_NES) .AND. Collision_UseGeneralNES .AND. .NOT. ReuseNonMuon ) THEN
      Scratch_Diagonal(:,:,1,iX) = 0.0_DP
    END IF
    IF ( SpectralEnabled(iProc_NMS) .AND. .NOT. ReuseMuon ) THEN
      Scratch_Diagonal(:,:,2,iX) = 0.0_DP
    END IF

    ! Electron EmAb and Iso tables (reused when (T, Ye, Ye+Ym) is bit-identical)
    IF ( EmAbECIsoEnabled(1) .OR. EmAbECIsoEnabled(4) ) THEN
      IF ( .NOT. ReuseNonMuon ) THEN
        CALL ComputeEmAbIsoTables &
          ( D=D, T=T, Ye=Ye, Ym=Ym, EnergyCell=Collision_EnergyElement, EnergyFraction=Collision_EnergyFraction, &
            IncludeElectron=EmAbECIsoEnabled(1), IncludeIso=EmAbECIsoEnabled(4), &
            ChiElectron=Scratch_ElectronChi(:,:,iX), PhiIso=Scratch_Iso(:,:,:,iX), Error=Error, &
            TransportOnly_Option=.TRUE. )
        IF ( Error /= 0 ) RETURN
      END IF
      IF ( EmAbECIsoEnabled(1) ) THEN
        Chi(1:nE_G)        = Scratch_ElectronChi(1:nE_G,1,iX)
        Chi(nE_G+1:2*nE_G) = Scratch_ElectronChi(1:nE_G,2,iX)
      END IF
    END IF

    ! Nuclear EC table (reused when (T, Ye, Ye+Ym) is bit-identical)
    IF ( EmAbECIsoEnabled(3) ) THEN
      IF ( .NOT. ReuseNonMuon ) THEN
        CALL ComputeNuclearCaptureCoefficients &
          ( iX, D, T, Ye, Ym, T_In, Ye_In, Dnu_0(1:nE_G), Scratch_CaptureChi(:,iX), Error )
        IF ( Error /= 0 ) RETURN
      END IF
      Chi(1:nE_G) = Chi(1:nE_G) + Scratch_CaptureChi(1:nE_G,iX)
    END IF

    ! Iso angular opacity
    IF ( EmAbECIsoEnabled(4) ) THEN
      DO iS = 1, nSpecies
        iChiral = 1 + MOD(iS + 1, 2)
        DO iN_E = 1, nE_G
          iES        = (iS - 1) * nE_G + iN_E
          FourPiE2   = 4.0_DP * Pi * Collision_Energy(iN_E)**2
          Sigma(iES) = FourPiE2 * Scratch_Iso(iN_E,iChiral,1,iX)
        END DO
      END DO
    END IF

    IF ( CollectProcessSources ) THEN
      SigmaByProcess           = 0.0_DP
      SigmaByProcess(:,iC_Iso) = Sigma
    END IF

    Error = 0
  END SUBROUTINE ComputeCollisionStage_EmAbECIso_Point


  SUBROUTINE ComputeCollisionStage_ScatteringAndPairOpacities_Point &
    ( iX, D, T, Ye, Ym, CollectProcessSources, &
      SpectralEnabled, NumberWeights, Dnu_0, Vacancies, EquilibriumIsZero, &
      kT, Log10T, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, &
      Sigma, ScatGain, ScatLoss, PairGain, PairLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      SigmaByProcess, Error )
    ! Stage 2a-ii: evaluate and assemble NNS, legacy NES, Pair, NuPair, and Brem
    ! opacities directly into TotalScatGain/Loss and TotalPairGain/Loss
    ! (and diagnostic per-process arrays only when CollectProcessSources=.TRUE.).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym
    LOGICAL,  INTENT(in)    :: CollectProcessSources
    LOGICAL,  INTENT(in)    :: SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: Dnu_0(Collision_nE_G*Collision_nSpecies), Vacancies(Collision_nE_G*Collision_nSpecies)
    LOGICAL,  INTENT(in)    :: EquilibriumIsZero(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: kT, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCapacity
    REAL(DP), INTENT(inout) :: Sigma(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: ScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(inout) :: PairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    REAL(DP), INTENT(inout) :: TotalScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    REAL(DP), INTENT(inout) :: TotalPairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    REAL(DP), INTENT(inout) :: SigmaByProcess(Collision_nE_G*Collision_nSpecies,nC)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: KernelScale, NodeMinFloor
    INTEGER  :: nE_G, nSpecies, nES, iES

    Error    = 1
    nE_G     = Collision_nE_G
    nSpecies = Collision_nSpecies
    nES      = nE_G * nSpecies
    IF ( SIZE(NumberWeights) /= nES ) RETURN

    IF ( .NOT. ( SpectralEnabled(iProc_NNS) &
                 .OR. ( SpectralEnabled(iProc_NES) .AND. .NOT. Collision_UseGeneralNES ) &
                 .OR. SpectralEnabled(iProc_Pair) &
                 .OR. SpectralEnabled(iProc_NuPair) &
                 .OR. SpectralEnabled(iProc_Brem) ) ) THEN
      Error = 0
      RETURN
    END IF

    ! Per-node interior odds: Scratch_EquilibriumRatio(iES,iX) > 0 iff node iES is strictly
    ! interior with Dnu_0 and Vacancies >= SQRT(TINY) so pairwise products
    ! EquilibriumRatio*InvEquilibriumRatio and EquilibriumRatio*EquilibriumRatio cannot overflow or underflow. Boundary bins
    ! (Dnu_0 == 0, Vacancy == 0, or EquilibriumIsZero) keep EquilibriumRatio = InvEquilibriumRatio = 0
    ! and route only their affected pairs to BalanceReactionPair.
    NodeMinFloor = SQRT( TINY( 1.0_DP ) )
    DO iES = 1, nES
      IF ( .NOT. EquilibriumIsZero(iES) .AND. Dnu_0(iES) >= NodeMinFloor .AND. Dnu_0(iES) <= 1.0_DP &
           .AND. Vacancies(iES) >= NodeMinFloor .AND. Vacancies(iES) <= 1.0_DP ) THEN
        Scratch_EquilibriumRatio(iES,iX)    = Dnu_0(iES) / Vacancies(iES)
        Scratch_InvEquilibriumRatio(iES,iX) = Vacancies(iES) / Dnu_0(iES)
      ELSE
        Scratch_EquilibriumRatio(iES,iX)    = 0.0_DP
        Scratch_InvEquilibriumRatio(iES,iX) = 0.0_DP
      END IF
    END DO

    ! 1. NNS
    IF ( SpectralEnabled(iProc_NNS) ) THEN
      CALL ComputeNNSKernels &
        ( iX, D, T, Ye, Ym, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NNS )
      CALL AssembleScatteringRates &
        ( iScat_NNS, 2, .FALSE., .FALSE., CollectProcessSources, KernelScale, Scratch_Kernel(:,:,:,iX), &
          Collision_Couplings, NumberWeights, Collision_OpacityWeights, Collision_Energy, T, &
          Dnu_0, Vacancies, EquilibriumIsZero, Scratch_EquilibriumRatio(1:nES,iX), Scratch_InvEquilibriumRatio(1:nES,iX), &
          ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      CALL AddScatteringDiagonal &
        ( iProc_NNS, Scratch_Kernel(:,:,:,iX), Collision_Couplings, KernelScale, &
          Collision_OpacityWeights, CollectProcessSources, iC_NNS, Sigma, SigmaByProcess )
    END IF

    ! 2. Legacy NES aligned table
    IF ( SpectralEnabled(iProc_NES) .AND. .NOT. Collision_UseGeneralNES ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_NES, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, &
          Scratch_Kernel(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NES )
      CALL AssembleScatteringRates &
        ( iScat_NES, 2, .FALSE., .TRUE., CollectProcessSources, KernelScale, Scratch_Kernel(:,:,:,iX), &
          Collision_Couplings, NumberWeights, Collision_OpacityWeights, Collision_Energy, T, &
          Dnu_0, Vacancies, EquilibriumIsZero, Scratch_EquilibriumRatio(1:nES,iX), Scratch_InvEquilibriumRatio(1:nES,iX), &
          ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      CALL AddScatteringDiagonal &
        ( iProc_NES, Scratch_Kernel(:,:,:,iX), Collision_Couplings, KernelScale, &
          Collision_OpacityWeights, CollectProcessSources, iC_NES, Sigma, SigmaByProcess )
    END IF

    ! 3. Pair
    IF ( SpectralEnabled(iProc_Pair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_Pair, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, &
          Scratch_Kernel(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Pair, .TRUE., CollectProcessSources, GetCollisionKernelScale(iProc_Pair), &
          Scratch_Kernel(:,:,:,iX), Collision_Couplings, NumberWeights, Collision_OpacityWeights, &
          Dnu_0, Vacancies, EquilibriumIsZero, Scratch_EquilibriumRatio(1:nES,iX), &
          PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 4. NuPair
    IF ( SpectralEnabled(iProc_NuPair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_NuPair, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, &
          Scratch_Kernel(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_NuPair, .TRUE., CollectProcessSources, GetCollisionKernelScale(iProc_NuPair), &
          Scratch_Kernel(:,:,:,iX), Collision_NuPairCouplings, NumberWeights, Collision_OpacityWeights, &
          Dnu_0, Vacancies, EquilibriumIsZero, Scratch_EquilibriumRatio(1:nES,iX), &
          PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 5. Brem (uses Scratch_Kernel(:,:,2,iX) as single-pair table workspace)
    IF ( SpectralEnabled(iProc_Brem) ) THEN
      Scratch_Kernel(:,:,:,iX) = 0.0_DP
      CALL ComputeBremKernel( D, T, Ye, Ym, Log10T, Scratch_Kernel(:,:,2,iX), &
                              Scratch_Kernel(:,:,1,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Brem, .FALSE., CollectProcessSources, GetCollisionKernelScale(iProc_Brem), &
          Scratch_Kernel(:,:,:,iX), Collision_Couplings, NumberWeights, Collision_OpacityWeights, &
          Dnu_0, Vacancies, EquilibriumIsZero, Scratch_EquilibriumRatio(1:nES,iX), &
          PairGain, PairLoss, TotalPairGain, TotalPairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    Error = 0
  END SUBROUTINE ComputeCollisionStage_ScatteringAndPairOpacities_Point


  SUBROUTINE ComputeCollisionStage_LeptonicTables_Point &
    ( iX, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Stage 2b: evaluate table-backed general-lepton kernels (NES, NMS, LFE, LFC, IMD)
    ! for point iX using precomputed (T_MeV, MuE, MuM). Skips NES when ReuseNonMuon=.TRUE.,
    ! and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE. Zero EOS or direct-lepton calls.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(Collision_nE_G*Collision_nSpecies)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: KernelUnitScale
    INTEGER(INT64) :: ValueFailure
    INTEGER  :: nE_G, nSpecies, iChannel, iS, iN_E, iChiral
    LOGICAL  :: LeptonEnabled(5), TableEnabled(5), MixedTableEnabled(3)
    LOGICAL  :: ChargedChannel, GridOK

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Collision_UseGeneralNES .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    TableEnabled       = LeptonEnabled .AND. Collision_UseLeptonTables
    IF ( .NOT. ANY(TableEnabled) ) RETURN

    nE_G            = Collision_nE_G
    nSpecies        = Collision_nSpecies
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)

    DO iChannel = 1, 2
      IF ( .NOT. TableEnabled(iChannel) ) CYCLE
      IF ( iChannel == 1 ) THEN
        CALL InterpolateElectronScatteringTable_Point &
          ( T_MeV, MuE / MeV, Scratch_ChargedLepton(:,:,:,iX), ValueFailure, &
            MagnitudeScale_Option=KernelUnitScale )
      ELSE
        CALL InterpolateMuonScatteringTable_Point &
          ( T_MeV, MuM / MeV, Scratch_ChargedLepton(:,:,:,iX), ValueFailure, &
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
          Scratch_Scattering(1:iN_E,iN_E,iS,iChannel,iX) = Scratch_ChargedLepton(1:iN_E,iN_E,iChiral,iX)
          Scratch_Diagonal(iN_E,iS,iChannel,iX)        = Scratch_Scattering(iN_E,iN_E,iS,iChannel,iX) &
                                                       * Collision_OpacityWeights(iN_E)
        END DO
      END DO
    END DO

    MixedTableEnabled = TableEnabled(3:5)
    IF ( ANY(MixedTableEnabled) ) THEN
      ! Evaluate forward LFE/LFC/IMD grid and any boundary (Dnu_0 == 0) reverse
      ! LFE/LFC rows in a single pass sharing the exact same PrimitiveCell lookup.
      CALL LookupMixedLeptonKernelGrid &
        ( nE_G, Collision_EnergyMeV, T_MeV, MuE / MeV, MuM / MeV, MixedTableEnabled, &
          Scratch_Flavor(:,:,:,:,iX), GridOK, MagnitudeScale_Option=KernelUnitScale, &
          Dnu0_Elec_Option=Dnu_0(1:2*nE_G), ReverseKernel_Option=Scratch_FlavorReverse(:,:,:,:,iX) )
      IF ( .NOT. GridOK ) THEN
        Error = 2
        RETURN
      END IF
    END IF
  END SUBROUTINE ComputeCollisionStage_LeptonicTables_Point


  SUBROUTINE ComputeCollisionStage_LeptonKernels_Pair &
    ( iX, iE1, iE3, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Stage 2c: evaluate direct (on-the-fly) general-lepton kernels for one
    ! (iX, iE1, iE3) tuple inside a COLLAPSE(3) parallel loop. Race-free writes.
    ! Skips NES when ReuseNonMuon=.TRUE., and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX, iE1, iE3
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(Collision_nE_G*Collision_nSpecies)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: KernelUnitScale, MuE_MeV, MuM_MeV, ReverseKernel
    REAL(DP) :: ScatPair(6,2), LFE_Pair(2), LFC_Pair(2), IMD_Pair(2), IMD_TransPair(2)
    REAL(DP) :: DirectPhi(iIMD_Nub_Forward,1)
    LOGICAL  :: LeptonEnabled(5), DirectEnabled(5), LFC_IsTransposed
    LOGICAL  :: WantedDirect(iIMD_Nub_Forward)
    INTEGER  :: nE_G, nSpecies, iChannel, iChiral, iFlavor, iWeakProcess, iES_1

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Collision_UseGeneralNES .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    DirectEnabled      = LeptonEnabled .AND. .NOT. Collision_UseLeptonTables
    IF ( .NOT. ANY(DirectEnabled) ) RETURN

    nE_G                = Collision_nE_G
    nSpecies                = Collision_nSpecies
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV           = MuE / MeV
    MuM_MeV           = MuM / MeV

    CALL CalculateGeneralLeptonKernelPair_L0 &
      ( iE1, iE3, Collision_EnergyMeV(iE1), Collision_EnergyMeV(iE3), nSpecies, &
        T_MeV, MuE_MeV, MuM_MeV, DirectEnabled, KernelUnitScale, &
        ScatPair, LFE_Pair, LFC_Pair, LFC_IsTransposed, IMD_Pair, IMD_TransPair )

    IF ( iE1 >= iE3 ) THEN
      DO iChannel = 1, 2
        IF ( .NOT. DirectEnabled(iChannel) ) CYCLE
        Scratch_Scattering(iE3,iE1,1:nSpecies,iChannel,iX) = ScatPair(1:nSpecies,iChannel)
        IF ( iE1 == iE3 ) THEN
          Scratch_Diagonal(iE1,1:nSpecies,iChannel,iX) = ScatPair(1:nSpecies,iChannel) * Collision_OpacityWeights(iE1)
        END IF
      END DO
      IF ( DirectEnabled(5) ) THEN
        Scratch_Flavor(iE1,iE3,1:2,3,iX) = IMD_Pair(1:2)
        IF ( iE1 /= iE3 ) Scratch_Flavor(iE3,iE1,1:2,3,iX) = IMD_TransPair(1:2)
      END IF
    END IF

    IF ( DirectEnabled(3) ) THEN
      Scratch_Flavor(iE1,iE3,1:2,1,iX) = LFE_Pair(1:2)
    END IF
    IF ( DirectEnabled(4) ) THEN
      IF ( LFC_IsTransposed ) THEN
        Scratch_Flavor(iE3,iE1,1:2,2,iX) = LFC_Pair(1:2)
      ELSE
        Scratch_Flavor(iE1,iE3,1:2,2,iX) = LFC_Pair(1:2)
      END IF
    END IF

    ! Rare boundary case: reverse LFE/LFC at (iE1, iE3) when Dnu_0(iES_1) == 0.
    IF ( DirectEnabled(3) .OR. DirectEnabled(4) ) THEN
      DO iFlavor = 1, 2
        IF ( .NOT. DirectEnabled(2 + iFlavor) ) CYCLE
        DO iChiral = 1, 2
          iES_1 = (iChiral - 1) * nE_G + iE1
          IF ( Dnu_0(iES_1) /= 0.0_DP ) CYCLE
          IF ( iFlavor == 1 ) THEN
            iWeakProcess = MERGE( iLFE_Nub_Reverse, iLFE_Nu_Reverse, iChiral == iNuE_Bar )
          ELSE
            iWeakProcess = MERGE( iLFC_Nub_Reverse, iLFC_Nu_Reverse, iChiral == iNuE_Bar )
          END IF
          WantedDirect               = .FALSE.
          WantedDirect(iWeakProcess) = .TRUE.
          CALL CalculateAllPhout( iE1, iE3, Collision_EnergyMeV(iE1), Collision_EnergyMeV(iE3), &
                                  T_MeV, MuE_MeV, MuM_MeV, &
                                  DirectPhi, 1, ProcessMask_Option=WantedDirect )
          ReverseKernel = DirectPhi(iWeakProcess, 1) * KernelUnitScale
          IF ( .NOT. IsFiniteDP(ReverseKernel) .OR. ReverseKernel < 0.0_DP ) THEN
            Error = 4
            RETURN
          END IF
          Scratch_FlavorReverse(iE1,iE3,iChiral,iFlavor,iX) = ReverseKernel
        END DO
      END DO
    END IF
  END SUBROUTINE ComputeCollisionStage_LeptonKernels_Pair


  SUBROUTINE ComputeCollisionStage_LeptonKernels_Point &
    ( iX, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, Dnu_0, Error )
    ! Host-CPU Stage 2c helper: evaluates all enabled direct (on-the-fly) general-lepton
    ! kernels for point iX in one cache-resident grid call via CalculateGeneralLeptonKernels_L0,
    ! avoiding per-(iE1,iE3) call overhead while sharing identical physics with the GPU
    ! COLLAPSE(3) pair evaluator ComputeCollisionStage_LeptonKernels_Pair.
    ! Skips NES when ReuseNonMuon=.TRUE., and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE.
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, Dnu_0(Collision_nE_G*Collision_nSpecies)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: KernelUnitScale, MuE_MeV, MuM_MeV, ReverseKernel
    REAL(DP) :: DirectPhi(iIMD_Nub_Forward,1)
    LOGICAL  :: LeptonEnabled(5), DirectEnabled(5), WantedDirect(iIMD_Nub_Forward)
    INTEGER  :: nE_G, nSpecies, iChannel, iS, iN_E, iE1, iE2, iChiral, iFlavor, iWeakProcess, iES_1

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Collision_UseGeneralNES .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    DirectEnabled      = LeptonEnabled .AND. .NOT. Collision_UseLeptonTables
    IF ( .NOT. ANY(DirectEnabled) ) RETURN

    nE_G                = Collision_nE_G
    nSpecies                = Collision_nSpecies
    KernelUnitScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV           = MuE / MeV
    MuM_MeV           = MuM / MeV

    DO iChannel = 1, 2
      IF ( DirectEnabled(iChannel) ) Scratch_Scattering(:,:,:,iChannel,iX) = 0.0_DP
    END DO
    DO iFlavor = 1, 3
      IF ( DirectEnabled(2 + iFlavor) ) Scratch_Flavor(:,:,:,iFlavor,iX) = 0.0_DP
    END DO

    CALL CalculateGeneralLeptonKernels_L0 &
      ( Collision_EnergyMeV, nE_G, nSpecies, T_MeV, MuE_MeV, MuM_MeV, &
        DirectEnabled, KernelUnitScale, &
        Scratch_Scattering(:,:,:,:,iX), Scratch_Flavor(:,:,:,:,iX) )

    DO iChannel = 1, 2
      IF ( .NOT. DirectEnabled(iChannel) ) CYCLE
      DO iS = 1, nSpecies
        DO iN_E = 1, nE_G
          Scratch_Diagonal(iN_E,iS,iChannel,iX) = Scratch_Scattering(iN_E,iN_E,iS,iChannel,iX) &
                                                * Collision_OpacityWeights(iN_E)
        END DO
      END DO
    END DO

    ! Rare boundary case: populate reverse LFE/LFC where Dnu_0(iES_1) == 0.
    IF ( DirectEnabled(3) .OR. DirectEnabled(4) ) THEN
      DO iFlavor = 1, 2
        IF ( .NOT. DirectEnabled(2 + iFlavor) ) CYCLE
        DO iChiral = 1, 2
          IF ( iFlavor == 1 ) THEN
            iWeakProcess = MERGE( iLFE_Nub_Reverse, iLFE_Nu_Reverse, iChiral == iNuE_Bar )
          ELSE
            iWeakProcess = MERGE( iLFC_Nub_Reverse, iLFC_Nu_Reverse, iChiral == iNuE_Bar )
          END IF
          DO iE1 = 1, nE_G
            iES_1 = (iChiral - 1) * nE_G + iE1
            IF ( Dnu_0(iES_1) /= 0.0_DP ) CYCLE
            WantedDirect               = .FALSE.
            WantedDirect(iWeakProcess) = .TRUE.
            DO iE2 = 1, nE_G
              CALL CalculateAllPhout( iE1, iE2, Collision_EnergyMeV(iE1), Collision_EnergyMeV(iE2), &
                                      T_MeV, MuE_MeV, MuM_MeV, &
                                      DirectPhi, 1, ProcessMask_Option=WantedDirect )
              ReverseKernel = DirectPhi(iWeakProcess, 1) * KernelUnitScale
              IF ( .NOT. IsFiniteDP(ReverseKernel) .OR. ReverseKernel < 0.0_DP ) THEN
                Error = 4
                RETURN
              END IF
              Scratch_FlavorReverse(iE1,iE2,iChiral,iFlavor,iX) = ReverseKernel
            END DO
          END DO
        END DO
      END DO
    END IF
  END SUBROUTINE ComputeCollisionStage_LeptonKernels_Point


  SUBROUTINE ComputeCollisionStage_MuonEmAb2D_Prep_Point &
    ( iX, EmAbMuonEnabled, ReuseNonMuon, D, T, Ye, Ym, T_MeV, Error )
    ! Stage 2d-i: fetch nucleon effective masses, self-energies, and amplitude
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

    Scratch_MuonMassN(iX) = MassN
    Scratch_MuonMassP(iX) = MassP
    Scratch_MuonUN(iX)    = SelfEnergyN
    Scratch_MuonUP(iX)    = SelfEnergyP
    CALL Calc_AmpCoeffs( MassN, MassP, SelfEnergyN, SelfEnergyP,  1.0_DP, MuonCCCorrections, Scratch_MuonCoeffs1(iX)  )
    CALL Calc_AmpCoeffs( MassP, MassN, SelfEnergyP, SelfEnergyN, -1.0_DP, MuonCCCorrections, Scratch_MuonCoeffs23(iX) )
    Error                    = 0
  END SUBROUTINE ComputeCollisionStage_MuonEmAb2D_Prep_Point


  SUBROUTINE ComputeCollisionStage_MuonEmAb2D_EnergyNode &
    ( iX, iN_E, EmAbMuonEnabled, ReuseMuon, kT, T_MeV, MuM, MuN, MuP, Error )
    ! Stage 2d-ii: evaluate method-2 2D muon charged-current absorption for one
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
    REAL(DP) :: Absorption(3), InputValue, Argument, Chirality
    INTEGER  :: iChiral

    Error = 0
    IF ( .NOT. EmAbMuonEnabled .OR. ReuseMuon ) RETURN

    MassN       = Scratch_MuonMassN(iX)
    MassP       = Scratch_MuonMassP(iX)
    SelfEnergyN = Scratch_MuonUN(iX)
    SelfEnergyP = Scratch_MuonUP(iX)
    MuNu        = MuM - (MuN - MuP)
    InvT_MeV    = 1.0_DP / T_MeV
    InvkT       = 1.0_DP / kT

    CALL OpacityCC2D_Reactions( IncludeCorrections=MuonCCCorrections, Enu=Collision_EnergyMeV(iN_E), &
                                T=T_MeV, InvT=InvT_MeV, MuL=MuM / MeV, MuN=MuN / MeV, MuP=MuP / MeV, &
                                MassL=mmu, MassN=MassN, MassP=MassP, UN=SelfEnergyN, UP=SelfEnergyP, &
                                Coeffs1=Scratch_MuonCoeffs1(iX), Coeffs23=Scratch_MuonCoeffs23(iX), &
                                nQuad=nE_Muon_2D, &
                                Nodes=MuonCC_QuadratureNodes, Weights=MuonCC_QuadratureWeights, &
                                Absorption=Absorption, Error=Error )
    IF ( Error /= 0 ) RETURN

    DO iChiral = 1, 2
      Chirality = MERGE( 1.0_DP, -1.0_DP, iChiral == 1 )
      InputValue  = MERGE( Absorption(1), Absorption(2) + Absorption(3), iChiral == 1 )
      Argument  = (Chirality * MuNu - Collision_Energy(iN_E)) * InvkT
      IF ( .NOT. FermiScalingInRange( InputValue, Argument ) ) THEN
        Error = 4
        RETURN
      END IF
      Scratch_MuonChi(iN_E,iChiral,iX) = DivideByFermiDirac( InputValue, Argument ) / Centimeter
    END DO

    Error = 0
  END SUBROUTINE ComputeCollisionStage_MuonEmAb2D_EnergyNode


  SUBROUTINE ComputeCollisionStage_FinalizeRates_Point &
    ( iX, T, BoundMuonCoefficients, CollectProcessSources, &
      EmAbECIsoEnabled, SpectralEnabled, NumberWeights, &
      Dnu_0, Vacancies, LogFermiDirac, LogFermiDiracVacancy, EquilibriumIsZero, &
      ElectronChemPot, MuonChemPot, ThermalEnergy, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      RatesReady, ActualCoefficients, ValuesReady, Error )
    ! Stage 2e: pure-algebra rate finalization for point iX (ZERO EOS, ZERO WeakLib,
    ! ZERO Opacity table calls). Copies Scratch_MuonChi into Chi, assembles general-lepton
    ! rates (NES, NMS, LFE, LFC, IMD) and diagonals, applies BoundMuonCollisionCoefficients,
    ! and combines total collision rate arrays.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: T
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, CollectProcessSources
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: Dnu_0(Collision_nE_G*Collision_nSpecies), Vacancies(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: LogFermiDirac(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: LogFermiDiracVacancy(Collision_nE_G*Collision_nSpecies)
    LOGICAL,  INTENT(in)    :: EquilibriumIsZero(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: ElectronChemPot, MuonChemPot, ThermalEnergy
    REAL(DP), INTENT(inout) :: Chi(Collision_nE_G*Collision_nSpecies), Sigma(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: ScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(inout) :: PairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: FlavorGain(Collision_nE_G,Collision_nE_G,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: FlavorLoss(Collision_nE_G,Collision_nE_G,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    REAL(DP), INTENT(inout) :: TotalScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    REAL(DP), INTENT(inout) :: TotalPairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    REAL(DP), INTENT(out)   :: TotalFlavScatGain(Collision_nE_G,Collision_nE_G,2)
    REAL(DP), INTENT(out)   :: TotalFlavScatLoss(Collision_nE_G,Collision_nE_G,2)
    REAL(DP), INTENT(inout) :: SigmaByProcess(Collision_nE_G*Collision_nSpecies,nC)
    LOGICAL,  INTENT(out)   :: PreserveIMDProduction, HasCombinedRates
    LOGICAL,  INTENT(out)   :: HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(inout) :: RatesReady, ActualCoefficients, ValuesReady
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: wE2, EquilibriumRatioB, InputLoss, KernelVal, EventRatio, NodeMinFloor
    REAL(DP) :: PairDnu_0(2), PairVacancy(2)
    LOGICAL  :: PairZero(2), LeptonEnabled(5)
    INTEGER  :: nE_G, nSpecies, nES, iE1, iE2, iS, iS1, iS2, iChiral, iES_1, iES_2, iES, iChannel

    Error    = 1
    nE_G     = Collision_nE_G
    nSpecies = Collision_nSpecies
    nES      = nE_G * nSpecies
    IF ( SIZE(NumberWeights) /= nES ) RETURN

    IF ( EmAbECIsoEnabled(2) .AND. nSpecies >= 4 ) THEN
      Chi(2*nE_G+1:3*nE_G) = Scratch_MuonChi(1:nE_G,1,iX)
      Chi(3*nE_G+1:4*nE_G) = Scratch_MuonChi(1:nE_G,2,iX)
    END IF

    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Collision_UseGeneralNES
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD)

    IF ( ANY(LeptonEnabled) ) THEN
      NodeMinFloor = SQRT( TINY( 1.0_DP ) )
      DO iES = 1, nES
        IF ( .NOT. EquilibriumIsZero(iES) .AND. Dnu_0(iES) >= NodeMinFloor .AND. Dnu_0(iES) <= 1.0_DP &
             .AND. Vacancies(iES) >= NodeMinFloor .AND. Vacancies(iES) <= 1.0_DP ) THEN
          Scratch_EquilibriumRatio(iES,iX)    = Dnu_0(iES) / Vacancies(iES)
          Scratch_InvEquilibriumRatio(iES,iX) = Vacancies(iES) / Dnu_0(iES)
        ELSE
          Scratch_EquilibriumRatio(iES,iX)    = 0.0_DP
          Scratch_InvEquilibriumRatio(iES,iX) = 0.0_DP
        END IF
      END DO

      IF ( LeptonEnabled(1) ) THEN
        CALL AssembleScatteringRates &
          ( iScat_NES, nSpecies, .TRUE., .FALSE., CollectProcessSources, 1.0_DP, Scratch_Scattering(:,:,:,1,iX), &
            Collision_Couplings, NumberWeights, Collision_OpacityWeights, Collision_Energy, T, &
            Dnu_0, Vacancies, EquilibriumIsZero, Scratch_EquilibriumRatio(1:nES,iX), Scratch_InvEquilibriumRatio(1:nES,iX), &
            ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(2) ) THEN
        CALL AssembleScatteringRates &
          ( iScat_NMS, nSpecies, .TRUE., .FALSE., CollectProcessSources, 1.0_DP, Scratch_Scattering(:,:,:,2,iX), &
            Collision_Couplings, NumberWeights, Collision_OpacityWeights, Collision_Energy, T, &
            Dnu_0, Vacancies, EquilibriumIsZero, Scratch_EquilibriumRatio(1:nES,iX), Scratch_InvEquilibriumRatio(1:nES,iX), &
            ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(3) .AND. nSpecies >= 4 ) THEN
        CALL AssembleFlavorTransferRates &
          ( iX, iFlav_LFE, NumberWeights, Dnu_0, Vacancies, EquilibriumIsZero, &
            Scratch_EquilibriumRatio(1:nES,iX), Scratch_InvEquilibriumRatio(1:nES,iX), FlavorGain, FlavorLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(4) .AND. nSpecies >= 4 ) THEN
        CALL AssembleFlavorTransferRates &
          ( iX, iFlav_LFC, NumberWeights, Dnu_0, Vacancies, EquilibriumIsZero, &
            Scratch_EquilibriumRatio(1:nES,iX), Scratch_InvEquilibriumRatio(1:nES,iX), FlavorGain, FlavorLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      ! Skip redundant pre-assembly of IMD when BoundMuonCollisionCoefficients will
      ! immediately overwrite FlavorGain/Loss(:,:,:,iFlav_IMD) from Scratch_Flavor.
      IF ( LeptonEnabled(5) .AND. nSpecies >= 4 .AND. .NOT. BoundMuonCoefficients ) THEN
        DO iChiral = 1, 2
          iS1 = iChiral
          iS2 = 5 - iChiral
          DO iE2 = 1, nE_G
            iES_2 = (iS2 - 1) * nE_G + iE2
            wE2   = Collision_OpacityWeights(iE2)
            EquilibriumRatioB = Scratch_EquilibriumRatio(iES_2,iX)
            DO iE1 = 1, nE_G
              iES_1     = (iS1 - 1) * nE_G + iE1
              KernelVal = Scratch_Flavor(iE1,iE2,3-iChiral,iFlav_IMD,iX)
              IF ( KernelVal == 0.0_DP ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                CYCLE
              END IF
              IF ( KernelVal < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss    = KernelVal * (NumberWeights(iES_1) * wE2)
              EventRatio = Scratch_EquilibriumRatio(iES_1,iX) * EquilibriumRatioB
              IF ( EventRatio >= TINY(1.0_DP) ) THEN
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = InputLoss * EventRatio
              ELSE
                PairZero(1)    = EquilibriumIsZero(iES_1)
                PairZero(2)    = EquilibriumIsZero(iES_2)
                PairDnu_0(1)   = Dnu_0(iES_1)
                PairDnu_0(2)   = Dnu_0(iES_2)
                PairVacancy(1) = Vacancies(iES_1)
                PairVacancy(2) = Vacancies(iES_2)
                CALL BalanceReactionPair &
                  ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairVacancy, &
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
              IF ( iChannel == 1 ) SigmaByProcess(iES,iC_NES) = Scratch_Diagonal(iE1,iS,iChannel,iX)
              IF ( iChannel == 2 ) SigmaByProcess(iES,iC_NMS) = Scratch_Diagonal(iE1,iS,iChannel,iX)
            END IF
            Sigma(iES) = Sigma(iES) + Scratch_Diagonal(iE1,iS,iChannel,iX)
          END DO
        END DO
      END DO
    END IF

    PreserveIMDProduction = BoundMuonCoefficients
    IF ( BoundMuonCoefficients .AND. nSpecies >= 4 ) THEN
      CALL BoundMuonCollisionCoefficients &
        ( iX, nE_G, nSpecies, ElectronChemPot, MuonChemPot, ThermalEnergy, &
          NumberWeights, Dnu_0, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
          Scratch_Flavor(:,:,:,iFlav_IMD,iX), SpectralEnabled(iProc_IMD), &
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
  END SUBROUTINE ComputeCollisionStage_FinalizeRates_Point


  SUBROUTINE AssembleScatteringRates &
    ( iScattering, nKernelComp, IsPerSpecies, UseCouplings, CollectProcessSources, KernelScale, Kernel, Couplings, &
      NumberWeights, OpacityWeights, Energy, T, Dnu_0, Vacancies, EquilibriumIsZero, &
      EquilibriumRatio, InvEquilibriumRatio, ScatGain, ScatLoss, TotalScatGain, TotalScatLoss, Error )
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
    LOGICAL,  INTENT(in)    :: EquilibriumIsZero(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(Collision_nE_G,Collision_nE_G,nKernelComp)
    REAL(DP), INTENT(in)    :: Couplings(2,Collision_nSpecies)
    REAL(DP), INTENT(in)    :: NumberWeights(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: OpacityWeights(Collision_nE_G), Energy(Collision_nE_G), T
    REAL(DP), INTENT(in)    :: Dnu_0(Collision_nE_G*Collision_nSpecies), Vacancies(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: EquilibriumRatio(Collision_nE_G*Collision_nSpecies), InvEquilibriumRatio(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: ScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(inout) :: ScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies,nScatProcesses)
    REAL(DP), INTENT(inout) :: TotalScatGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    REAL(DP), INTENT(inout) :: TotalScatLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nSpecies, iS, iE1, iE2, iES_1, iES_2, iComponent
    REAL(DP) :: c1, c2, wE2, InvEquilibriumRatioB, K1, K2, InputLoss, InputGain, DetailedBalanceRatio, GainVal, LossVal
    REAL(DP) :: PairDnu_0(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE_G = SIZE(Energy)
    nSpecies = SIZE(Couplings, 2)
    DO iS = 1, nSpecies
      iComponent = 1 + MOD(iS + 1, 2)
      c1    = Couplings(1,iS)
      c2    = Couplings(2,iS)
      DO iE2 = 1, nE_G - 1
        iES_2    = (iS - 1) * nE_G + iE2
        wE2      = OpacityWeights(iE2)
        InvEquilibriumRatioB = InvEquilibriumRatio(iES_2)
        DO iE1 = iE2 + 1, nE_G
          iES_1 = (iS - 1) * nE_G + iE1
          IF ( IsPerSpecies ) THEN
            K1 = Kernel(iE2,iE1,iS)
            IF ( K1 < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = K1 * (NumberWeights(iES_1) * wE2)
          ELSE IF ( UseCouplings ) THEN
            InputLoss = 0.0_DP
            IF ( c1 /= 0.0_DP ) THEN
              K1 = Kernel(iE2,iE1,1)
              IF ( K1 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((K1 * c1) * KernelScale) * (NumberWeights(iES_1) * wE2)
            END IF
            IF ( c2 /= 0.0_DP ) THEN
              K2 = Kernel(iE2,iE1,2)
              IF ( K2 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((K2 * c2) * KernelScale) * (NumberWeights(iES_1) * wE2)
            END IF
          ELSE
            K1 = Kernel(iE2,iE1,iComponent)
            IF ( K1 < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = (K1 * KernelScale) * (NumberWeights(iES_1) * wE2)
          END IF

          IF ( EquilibriumRatio(iES_1) > 0.0_DP .AND. InvEquilibriumRatioB > 0.0_DP ) THEN
            LossVal = InputLoss
            GainVal = InputLoss * (EquilibriumRatio(iES_1) * InvEquilibriumRatioB)
          ELSE
            InputGain = 0.0_DP
            IF ( Dnu_0(iES_1) == 0.0_DP .AND. Dnu_0(iES_2) == 0.0_DP ) THEN
              DetailedBalanceRatio = DiscreteScatteringBalance( 0.0_DP, 0.0_DP, Energy(iE2), Energy(iE1), T )
              InputGain    = InputLoss * DetailedBalanceRatio
            END IF
            PairZero(1)    = EquilibriumIsZero(iES_1)
            PairZero(2)    = EquilibriumIsZero(iES_2)
            PairDnu_0(1)   = Dnu_0(iES_1)
            PairDnu_0(2)   = Dnu_0(iES_2)
            PairVacancy(1) = Vacancies(iES_1)
            PairVacancy(2) = Vacancies(iES_2)
            CALL BalanceReactionPair &
              ( .FALSE., .FALSE., PairZero, InputGain, InputLoss, PairDnu_0, PairVacancy, &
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
      NumberWeights, OpacityWeights, Dnu_0, Vacancies, EquilibriumIsZero, EquilibriumRatio, &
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
    LOGICAL,  INTENT(in)    :: EquilibriumIsZero(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(Collision_nE_G,Collision_nE_G,2)
    REAL(DP), INTENT(in)    :: Couplings(2,Collision_nSpecies)
    REAL(DP), INTENT(in)    :: NumberWeights(Collision_nE_G*Collision_nSpecies), OpacityWeights(Collision_nE_G)
    REAL(DP), INTENT(in)    :: Dnu_0(Collision_nE_G*Collision_nSpecies), Vacancies(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: EquilibriumRatio(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: PairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: PairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2,nPairProcesses)
    REAL(DP), INTENT(inout) :: TotalPairGain(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    REAL(DP), INTENT(inout) :: TotalPairLoss(Collision_nE_G,Collision_nE_G,Collision_nSpecies/2)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nFamilies, iFamily, iS1, iS2, iE1, iE2, iES_1, iES_2, iE_Lo, iE_Hi, k1, k2
    REAL(DP) :: c1, c2, wE2, EquilibriumRatioB, KVal, KVal2, InputLoss, EventRatio, GainVal, LossVal
    REAL(DP) :: PairDnu_0(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE_G      = SIZE(OpacityWeights)
    nFamilies = SIZE(Couplings, 2) / 2
    DO iFamily = 1, nFamilies
      iS1 = 2 * iFamily - 1
      iS2 = 2 * iFamily
      c1  = Couplings(1,iS1)
      c2  = Couplings(2,iS1)
      DO iE2 = 1, nE_G
        iES_2 = (iS2 - 1) * nE_G + iE2
        wE2   = OpacityWeights(iE2)
        EquilibriumRatioB = EquilibriumRatio(iES_2)
        DO iE1 = 1, nE_G
          iES_1 = (iS1 - 1) * nE_G + iE1
          iE_Lo = MIN(iE1, iE2)
          iE_Hi = MAX(iE1, iE2)
          IF ( UseCouplings ) THEN
            k1 = MERGE( 2, 1, iE2 > iE1 )
            k2 = 3 - k1
            InputLoss = 0.0_DP
            IF ( c1 /= 0.0_DP ) THEN
              KVal = Kernel(iE_Lo,iE_Hi,k1)
              IF ( KVal < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((KVal * c1) * KernelScale) * (NumberWeights(iES_1) * wE2)
            END IF
            IF ( c2 /= 0.0_DP ) THEN
              KVal2 = Kernel(iE_Lo,iE_Hi,k2)
              IF ( KVal2 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              InputLoss = InputLoss + ((KVal2 * c2) * KernelScale) * (NumberWeights(iES_1) * wE2)
            END IF
          ELSE
            KVal = Kernel(iE_Lo,iE_Hi,1)
            IF ( KVal < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            InputLoss = (KVal * KernelScale) * (NumberWeights(iES_1) * wE2)
          END IF

          EventRatio = EquilibriumRatio(iES_1) * EquilibriumRatioB
          IF ( EventRatio >= TINY(1.0_DP) ) THEN
            LossVal = InputLoss
            GainVal = InputLoss * EventRatio
          ELSE
            PairZero(1)    = EquilibriumIsZero(iES_1)
            PairZero(2)    = EquilibriumIsZero(iES_2)
            PairDnu_0(1)   = Dnu_0(iES_1)
            PairDnu_0(2)   = Dnu_0(iES_2)
            PairVacancy(1) = Vacancies(iES_1)
            PairVacancy(2) = Vacancies(iES_2)
            CALL BalanceReactionPair &
              ( .TRUE., .FALSE., PairZero, 0.0_DP, InputLoss, PairDnu_0, PairVacancy, &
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
    ( iX, iFlavorChannel, NumberWeights, Dnu_0, Vacancies, EquilibriumIsZero, &
      EquilibriumRatio, InvEquilibriumRatio, FlavorGain, FlavorLoss, Error )
    ! Shared pure-algebra assembly for cross-family LFE and LFC flavor transfer
    ! (PreserveGain = .TRUE.), using precomputed Scratch_Flavor and Scratch_FlavorReverse.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iFlavorChannel
    REAL(DP), INTENT(in)    :: NumberWeights(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: Dnu_0(Collision_nE_G*Collision_nSpecies), Vacancies(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(in)    :: EquilibriumRatio(Collision_nE_G*Collision_nSpecies), InvEquilibriumRatio(Collision_nE_G*Collision_nSpecies)
    LOGICAL,  INTENT(in)    :: EquilibriumIsZero(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: FlavorGain(Collision_nE_G,Collision_nE_G,2,nFlavProcesses)
    REAL(DP), INTENT(inout) :: FlavorLoss(Collision_nE_G,Collision_nE_G,2,nFlavProcesses)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, iChiral, iS1, iS2, iE1, iE2, iES_1, iES_2
    REAL(DP) :: wE2, EquilibriumRatioB, KernelVal, Weight, InputGain, InputLoss
    REAL(DP) :: PairDnu_0(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE_G = Collision_nE_G
    DO iChiral = 1, 2
      iS1 = iChiral
      iS2 = iChiral + 2
      DO iE2 = 1, nE_G
        iES_2    = (iS2 - 1) * nE_G + iE2
        wE2   = Collision_OpacityWeights(iE2)
        EquilibriumRatioB = EquilibriumRatio(iES_2)
        DO iE1 = 1, nE_G
          iES_1     = (iS1 - 1) * nE_G + iE1
          KernelVal = Scratch_Flavor(iE2,iE1,iChiral,iFlavorChannel,iX)
          IF ( KernelVal == 0.0_DP .AND. Dnu_0(iES_1) /= 0.0_DP ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlavorChannel) = 0.0_DP
            FlavorLoss(iE1,iE2,iChiral,iFlavorChannel) = 0.0_DP
            CYCLE
          END IF
          IF ( KernelVal < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          Weight  = NumberWeights(iES_1) * wE2
          InputGain = KernelVal * Weight
          IF ( InvEquilibriumRatio(iES_1) > 0.0_DP .AND. EquilibriumRatioB > 0.0_DP ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlavorChannel) = InputGain
            FlavorLoss(iE1,iE2,iChiral,iFlavorChannel) = InputGain * (InvEquilibriumRatio(iES_1) * EquilibriumRatioB)
          ELSE
            InputLoss = 0.0_DP
            IF ( Dnu_0(iES_1) == 0.0_DP ) THEN
              InputLoss = Scratch_FlavorReverse(iE1,iE2,iChiral,iFlavorChannel,iX) * Weight
              IF ( .NOT. IsFiniteDP(InputLoss) ) THEN
                Error = 4
                RETURN
              END IF
            END IF
            PairZero(1)    = EquilibriumIsZero(iES_1)
            PairZero(2)    = EquilibriumIsZero(iES_2)
            PairDnu_0(1)  = Dnu_0(iES_1)
            PairDnu_0(2)  = Dnu_0(iES_2)
            PairVacancy(1) = Vacancies(iES_1)
            PairVacancy(2) = Vacancies(iES_2)
            CALL BalanceReactionPair &
              ( .FALSE., .TRUE., PairZero, InputGain, InputLoss, PairDnu_0, PairVacancy, &
                FlavorGain(iE1,iE2,iChiral,iFlavorChannel), FlavorLoss(iE1,iE2,iChiral,iFlavorChannel), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssembleFlavorTransferRates


  SUBROUTINE AddScatteringDiagonal &
    ( Process, Kernel, Couplings, KernelScale, OpacityWeights, CollectDiag, iColDiag, Sigma, SigmaByProcess )
    ! Accumulate NNS or legacy-NES diagonal angular loss into Sigma (and SigmaByProcess when enabled).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: Process, iColDiag
    LOGICAL,  INTENT(in)    :: CollectDiag
    REAL(DP), INTENT(in)    :: Kernel(Collision_nE_G,Collision_nE_G,2), Couplings(2,Collision_nSpecies)
    REAL(DP), INTENT(in)    :: KernelScale, OpacityWeights(Collision_nE_G)
    REAL(DP), INTENT(inout) :: Sigma(Collision_nE_G*Collision_nSpecies)
    REAL(DP), INTENT(inout) :: SigmaByProcess(Collision_nE_G*Collision_nSpecies,nC)

    REAL(DP) :: DiagVal
    INTEGER  :: nE_G, nSpecies, iS, iN_E, iES, iComponent

    nE_G = SIZE(OpacityWeights)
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
        IF ( CollectDiag ) SigmaByProcess(iES,iColDiag) = DiagVal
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
    REAL(DP), INTENT(inout) :: KernelWorkspace(Collision_nE_G,Collision_nE_G)
    REAL(DP), INTENT(out)   :: Kernel(Collision_nE_G,Collision_nE_G)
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
    ( Process, D, T, Ye, Ym, kT, Log10T, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Kernel, Error )
    ! Evaluate aligned table kernels for legacy NES (2), Pair (3), or NuPair (4).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: Process
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, kT, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCapacity
    REAL(DP), INTENT(out)   :: Kernel(Collision_nE_G,Collision_nE_G,2)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Chemical, Coordinate(2)
    INTEGER  :: iComponent, iTable
    LOGICAL  :: SwapComponents

    Kernel = 0.0_DP
    CALL EnsureChemicalPotentials &
      ( D, T, Ye, Ym, .TRUE., .FALSE., Process == iProc_NuPair, &
        HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Error )
    IF ( Error /= 0 ) RETURN

    Chemical = MuE
    IF ( Process == iProc_NuPair ) Chemical = MuE + MuP - MuN
    SwapComponents = (Process == iProc_NuPair) .AND. (Chemical < 0.0_DP)
    IF ( SwapComponents ) Chemical = -Chemical
    IF ( Chemical <= 0.0_DP ) THEN
      Error = 2
      RETURN
    END IF

    Coordinate(1) = Log10T
    Coordinate(2) = LOG10(Chemical / kT)
    DO iComponent = 1, 2
      iTable = MERGE( 3 - iComponent, iComponent, SwapComponents )
      CALL ComputeAlignedOpacityTable( Process=Process, Component=iTable, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=Kernel(:,:,iComponent), Error=Error )
      IF ( Error /= 0 ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeNESPairNuPairKernels


  SUBROUTINE ComputeNNSKernels &
    ( iX, D, T, Ye, Ym, Log10T, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Error )
    ! Assemble neutron and proton NNS kernels with weak-magnetism and many-body corrections.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonPairCapacity
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Coordinate(2), Response, WM1, WM2, Val
    INTEGER  :: nE_G, iNucleon, iE1, iE2, TableComp

    nE_G = Collision_nE_G
    Scratch_Kernel(:,:,:,iX) = 0.0_DP
    IF ( Collision_NNSWeakMagnetism ) THEN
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

    CALL EnsureChemicalPotentials &
      ( D, T, Ye, Ym, .FALSE., .FALSE., .TRUE., &
        HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonPairCapacity, Error )
    IF ( Error /= 0 ) RETURN

    Response = 1.0_DP
    IF ( Collision_NNSManyBody ) THEN
      CALL ComputeNCManyBodyCorrection( D / (Gram / Centimeter**3) * (AvogadroConstantMKS * CubicFemtometerPerCubicCentimeter), &
                                        T / MeV, Ye + Ym, Response )
    END IF

    Coordinate(1) = Log10T
    DO iNucleon = 1, 2
      TableComp     = MERGE( iNeutron_NNS, iProton_NNS, iNucleon == 1 )
      Coordinate(2) = MERGE( MuN, MuP, iNucleon == 1 ) / MeV
      CALL ComputeAlignedOpacityTable( Process=1, Component=TableComp, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=Scratch_NNSKernel(:,:,iX), Error=Error )
      IF ( Error /= 0 ) RETURN

      DO iE2 = 1, nE_G
        WM1 = 1.0_DP
        WM2 = 1.0_DP
        IF ( Collision_NNSWeakMagnetism ) THEN
          IF ( iNucleon == 1 ) THEN
            WM1 = NNS_Xi_Nu_N(iE2)
            WM2 = NNS_Xi_NuBar_N(iE2)
          ELSE
            WM1 = NNS_Xi_Nu_P(iE2)
            WM2 = NNS_Xi_NuBar_P(iE2)
          END IF
        END IF
        DO iE1 = 1, iE2
          Val = Response * Scratch_NNSKernel(iE1,iE2,iX)
          Scratch_Kernel(iE1,iE2,1,iX) = Scratch_Kernel(iE1,iE2,1,iX) + WM1 * Val
          Scratch_Kernel(iE1,iE2,2,iX) = Scratch_Kernel(iE1,iE2,2,iX) + WM2 * Val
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
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym, T_In, Ye_In, Dnu_0(Collision_nE_G)
    REAL(DP), INTENT(out) :: Chi(Collision_nE_G)
    INTEGER,  INTENT(out) :: Error

    REAL(DP), PARAMETER :: Normalization = AvogadroConstantMKS * 2.0_DP * (Pi * SpeedOfLightCGS)**2 * hbarMeVs**3 / Centimeter
    REAL(DP) :: Xh, Ah, CaptureRate, Factors(6)
    INTEGER  :: nE_G, iN_E

    Chi  = 0.0_DP
    nE_G = Collision_nE_G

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
        NodeEnergies=Collision_EnergyMeV, ElementWidths=Collision_ElementWidthsMeV, NodeWeights=Collision_QuadWeights, &
        FineValues=Scratch_CaptureFine(:,iX), NodeValues=Chi(1:nE_G), &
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
    ( iX, nE_G, nSpecies, ElectronChemPot, MuonChemPot, ThermalEnergy, &
      NumberWeights, Dnu_0, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
      IMDKernel, HaveIMD, Chi, FlavorGain, FlavorLoss, Error )
    ! Apply bounded muon normalization (C) to muon EmAb and IMD while preserving exact
    ! discrete detailed balance against Dnu_0. Uses Scratch_EquilibriumRatio/Scratch_InvEquilibriumRatio for
    ! IMD odds/log-odds storage (zero local stack arrays).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, nE_G, nSpecies
    REAL(DP), INTENT(in)    :: ElectronChemPot, MuonChemPot, ThermalEnergy
    REAL(DP), INTENT(in)    :: NumberWeights(nE_G*nSpecies), Dnu_0(nE_G*nSpecies), Vacancies(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: LogFermiDirac(nE_G*nSpecies), LogFermiDiracVacancy(nE_G*nSpecies)
    REAL(DP), INTENT(in)    :: IMDKernel(nE_G,nE_G,2)
    LOGICAL,  INTENT(in)    :: HaveIMD
    REAL(DP), INTENT(inout) :: Chi(nE_G*nSpecies)
    REAL(DP), INTENT(inout) :: FlavorGain(nE_G,nE_G,2,nFlavProcesses), FlavorLoss(nE_G,nE_G,2,nFlavProcesses)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: LogChi, LogEmissionBound, LogAbsorptionBound
    REAL(DP) :: LogLoss, LogGain, LogPhysicalRatio, LogDiscreteRatio, SelectedLogLoss, SelectedLogGain
    REAL(DP) :: ChemicalDiff, InputLoss, LogMaxDP, InvThermal, GainCandidate, EquilibriumRatioProd, DeltaLog, LossCandidate
    REAL(DP) :: EquilibriumRatioB, LogEquilibriumRatioB, wE2, BaseLogRatio, LogRatioError
    INTEGER  :: iES, iS, iChiral, iS1, iS2, iE1, iE2, FirstNode, SecondNode, iOff1
    LOGICAL  :: NodeUncapped(nMaxEnergySpeciesNodes), BothUncapped

    IF ( ThermalEnergy <= 0.0_DP ) THEN
      Error = 1
      RETURN
    END IF

    Error      = 4
    LogMaxDP   = LOG(HUGE(1.0_DP))
    InvThermal = 1.0_DP / ThermalEnergy

    DO iS = 3, MIN(4, nSpecies)
      DO iE1 = 1, nE_G
        iES = (iS - 1) * nE_G + iE1
        IF ( Chi(iES) == 0.0_DP ) CYCLE
        IF ( Dnu_0(iES) < 0.0_DP .OR. Vacancies(iES) <= 0.0_DP ) RETURN
        LogChi             = LOG(Chi(iES))
        LogAbsorptionBound = LogChi + LogFermiDiracVacancy(iES) - LOG(Vacancies(iES))
        IF ( Dnu_0(iES) > 0.0_DP ) THEN
          LogEmissionBound = LogChi + LogFermiDirac(iES) - LOG(Dnu_0(iES))
          Chi(iES)        = EXP( MIN(LogEmissionBound, LogAbsorptionBound) )
        ELSE
          Chi(iES)        = EXP( LogAbsorptionBound )
        END IF
      END DO
    END DO

    IF ( HaveIMD ) THEN
      DO iES = 1, MIN(4, nSpecies) * nE_G
        IF ( Dnu_0(iES) < 0.0_DP .OR. Vacancies(iES) <= 0.0_DP ) RETURN
        IF ( Dnu_0(iES) > 0.0_DP ) THEN
          ! After scattering/pair/flavor assembly finishes, reuse Scratch_InvEquilibriumRatio
          ! for LOG(Dnu_0) - LOG(Vacancies) in the IMD upper-bound check below.
          Scratch_EquilibriumRatio(iES,iX)    = Dnu_0(iES) / Vacancies(iES)
          Scratch_InvEquilibriumRatio(iES,iX) = LOG(Dnu_0(iES)) - LOG(Vacancies(iES))
          LogRatioError                 = ABS( ( LogFermiDirac(iES) - LogFermiDiracVacancy(iES) ) - Scratch_InvEquilibriumRatio(iES,iX) )
          NodeUncapped(iES)       = ( LogRatioError <= UncappedRatioRoundoffFactor * EPSILON(1.0_DP) &
                                                 * ( 1.0_DP + ABS(Scratch_InvEquilibriumRatio(iES,iX)) ) )
        ELSE
          Scratch_EquilibriumRatio(iES,iX)    = 0.0_DP
          Scratch_InvEquilibriumRatio(iES,iX) = 0.0_DP
          NodeUncapped(iES)       = .FALSE.
        END IF
      END DO

      DO iChiral = 1, 2
        iS1          = iChiral
        iS2          = 5 - iChiral
        iOff1        = (iS1 - 1) * nE_G
        ChemicalDiff = ElectronChemPot - MuonChemPot
        IF ( iChiral == 2 ) ChemicalDiff = -ChemicalDiff
        DO iE2 = 1, nE_G
          SecondNode   = (iS2 - 1) * nE_G + iE2
          wE2          = Collision_OpacityWeights(iE2)
          EquilibriumRatioB        = Scratch_EquilibriumRatio(SecondNode,iX)
          LogEquilibriumRatioB     = Scratch_InvEquilibriumRatio(SecondNode,iX)
          BaseLogRatio = (ChemicalDiff - Collision_Energy(iE2)) * InvThermal
          IF ( Dnu_0(SecondNode) <= 0.0_DP ) THEN
            DO iE1 = 1, nE_G
              FirstNode = iOff1 + iE1
              InputLoss   = IMDKernel(iE1,iE2,3-iChiral) * (NumberWeights(FirstNode) * wE2)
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
            InputLoss   = IMDKernel(iE1,iE2,3-iChiral) * (NumberWeights(FirstNode) * wE2)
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
            EquilibriumRatioProd     = Scratch_EquilibriumRatio(FirstNode,iX) * EquilibriumRatioB
            BothUncapped = NodeUncapped(FirstNode) .AND. NodeUncapped(SecondNode)
            IF ( BothUncapped ) THEN
              IF ( EquilibriumRatioProd > 0.0_DP .AND. IsFiniteDP(EquilibriumRatioProd) ) THEN
                GainCandidate = InputLoss * EquilibriumRatioProd
                IF ( IsFiniteDP(GainCandidate) .AND. ( GainCandidate > 0.0_DP .OR. EquilibriumRatioProd <= 1.0_DP ) ) THEN
                  FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                  FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                  CYCLE
                END IF
              ELSE IF ( EquilibriumRatioProd == 0.0_DP .AND. InputLoss <= 1.0_DP ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                CYCLE
              END IF
            END IF
            LogPhysicalRatio = BaseLogRatio - Collision_Energy(iE1) * InvThermal
            LogDiscreteRatio = Scratch_InvEquilibriumRatio(FirstNode,iX) + LogEquilibriumRatioB
            IF ( LogPhysicalRatio >= LogDiscreteRatio ) THEN
              IF ( EquilibriumRatioProd > 0.0_DP .AND. IsFiniteDP(EquilibriumRatioProd) ) THEN
                GainCandidate = InputLoss * EquilibriumRatioProd
                IF ( IsFiniteDP(GainCandidate) .AND. ( GainCandidate > 0.0_DP .OR. EquilibriumRatioProd <= 1.0_DP ) ) THEN
                  FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                  FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                  CYCLE
                END IF
              ELSE IF ( EquilibriumRatioProd == 0.0_DP .AND. InputLoss <= 1.0_DP ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = InputLoss
                CYCLE
              END IF
            ELSE
              DeltaLog = LogPhysicalRatio - LogDiscreteRatio
              IF ( DeltaLog >= ExpUnderflowLogBound .AND. EquilibriumRatioProd > 0.0_DP .AND. IsFiniteDP(EquilibriumRatioProd) ) THEN
                LossCandidate = InputLoss * EXP(DeltaLog)
                IF ( LossCandidate > 0.0_DP ) THEN
                  GainCandidate = LossCandidate * EquilibriumRatioProd
                  IF ( IsFiniteDP(GainCandidate) .AND. ( GainCandidate > 0.0_DP .OR. EquilibriumRatioProd <= 1.0_DP ) ) THEN
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                    FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = LossCandidate
                    CYCLE
                  END IF
                END IF
              END IF
            END IF
            LogLoss          = LOG(InputLoss)
            LogGain          = LogLoss + LogPhysicalRatio
            SelectedLogLoss  = MIN( LogLoss, LogGain - LogDiscreteRatio )
            SelectedLogGain  = SelectedLogLoss + LogDiscreteRatio
            IF ( MAX(SelectedLogGain, SelectedLogLoss) > LogMaxDP ) RETURN
            FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = EXP(SelectedLogGain)
            FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = EXP(SelectedLogLoss)
          END DO
        END DO
      END DO
    END IF

    Error = 0
  END SUBROUTINE BoundMuonCollisionCoefficients

END MODULE TwoMoment_CollisionCoefficientsModule
