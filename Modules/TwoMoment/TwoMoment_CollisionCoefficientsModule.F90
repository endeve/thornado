MODULE TwoMoment_CollisionCoefficientsModule

  ! Balanced-solver opacity and equilibrium coefficient adapter (design sec:processmap,
  ! sec:couplednative, sec:normalizationpilot). Evaluates value-only limited Fermi-Dirac
  ! equilibrium targets and structured collision rates (Chi, Sigma, ScatGain/Loss,
  ! PairGain/Loss, FlavorGain/Loss) using existing WeakLib and Thornado EOS/opacity
  ! routines with standard Thornado fluid arguments (D, T, Ye, Ym, V).
  !
  ! Plain Thornado-style Fortran: stage-shared energy/coupling arrays and per-slot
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
    LookupMixedLeptonKernels, LookupMixedLeptonKernelGrid
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: &
    CalculateAllPhout, &
    CalculateDirectLeptonGrid_L0, &
    CalculateDirectLeptonPair_L0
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
    nMaxStackBins, &
    iC_Iso, iC_NNS, iC_NES, iC_NMS, &
    iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, nCollisionProcesses, &
    iScat_NNS, iScat_NES, iScat_NMS, &
    iPair_Pair, iPair_NuPair, iPair_Brem, &
    iFlav_LFE, iFlav_LFC, iFlav_IMD, &
    iOp_None, iOp_EOSRecovery, iOp_EvalCoeff, &
    iReason_OK, iReason_InvalidInput, iReason_EOSRecovery, iReason_OutOfDomain, &
    iReason_TargetFailed, iReason_CoeffFailed
  USE NeutrinoLeptonInteractionsModule, ONLY: &
    iLFE_Nu_Forward, iLFE_Nu_Reverse, iLFE_Nub_Forward, iLFE_Nub_Reverse, &
    iLFC_Nu_Forward, iLFC_Nu_Reverse, iLFC_Nub_Forward, iLFC_Nub_Reverse, &
    iIMD_Nu_Forward, iIMD_Nub_Forward

  IMPLICIT NONE
  PRIVATE

  INTEGER, PARAMETER :: nMixedLeptonProcesses = iIMD_Nub_Forward - iLFE_Nu_Forward + 1

  ! Stage-shared energy grid, DG limiter operators, and coupling configuration
  ! (allocated and mapped once; read-only inside GPU kernels).
  LOGICAL :: Coeff_Initialized = .FALSE.
  INTEGER :: Coeff_nE_G = 0, Coeff_nS = 0, Coeff_nDOFE = 0, Coeff_nE = 0
  INTEGER :: Coeff_nFaces = 0, Coeff_nX_P = 0, Coeff_nECFine = 1
  LOGICAL :: Coeff_GeneralNES = .FALSE.
  LOGICAL :: Coeff_UseLeptonTables(5) = .FALSE.
  LOGICAL :: Coeff_NNSWeakMagnetism = .FALSE.
  LOGICAL :: Coeff_NNSManyBody = .FALSE.

  INTEGER,  ALLOCATABLE :: Coeff_EnergyCell(:)
  REAL(DP), ALLOCATABLE :: Coeff_Energy(:), Coeff_EnergyMeV(:), Coeff_EnergyFraction(:)
  REAL(DP), ALLOCATABLE :: Coeff_EnergyDG(:,:), Coeff_QuadWeights(:), Coeff_Reconstruction(:,:)
  REAL(DP), ALLOCATABLE :: Coeff_ElementWidthsMeV(:), Coeff_OpacityWeights(:)
  REAL(DP), ALLOCATABLE :: Coeff_Couplings(:,:), Coeff_NuPairCouplings(:,:)

  ! Per-slot opacity scratch arrays (slot = iN_X on GPU, thread id on CPU).
  REAL(DP), ALLOCATABLE :: Scratch_Target2D(:,:,:), Scratch_Vac2D(:,:,:), Scratch_CellMeans(:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_ElectronChi(:,:,:), Scratch_MuonChi(:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Iso(:,:,:,:), Scratch_CaptureChi(:,:), Scratch_CaptureFine(:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Kernel(:,:,:,:), Scratch_NNSKernel(:,:,:), Scratch_Brem(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_ChargedLepton(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Scattering(:,:,:,:,:), Scratch_Flavor(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_FlavorRev(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Diagonal(:,:,:,:), Scratch_CanonicalIMD(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_MuonMassN(:), Scratch_MuonMassP(:)
  REAL(DP), ALLOCATABLE :: Scratch_MuonUN(:), Scratch_MuonUP(:)
  TYPE(AmpCoeffsType), ALLOCATABLE :: Scratch_MuonCoeffs1(:), Scratch_MuonCoeffs23(:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( Coeff_Initialized, Coeff_nE_G, Coeff_nS, Coeff_nDOFE, Coeff_nE, &
  !$OMP   Coeff_nFaces, Coeff_nX_P, Coeff_nECFine, &
  !$OMP   Coeff_GeneralNES, Coeff_UseLeptonTables, &
  !$OMP   Coeff_NNSWeakMagnetism, Coeff_NNSManyBody, &
  !$OMP   Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
  !$OMP   Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
  !$OMP   Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
  !$OMP   Coeff_Couplings, Coeff_NuPairCouplings, &
  !$OMP   Scratch_Target2D, Scratch_Vac2D, Scratch_CellMeans, &
  !$OMP   Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
  !$OMP   Scratch_CaptureChi, Scratch_CaptureFine, &
  !$OMP   Scratch_Kernel, Scratch_NNSKernel, Scratch_Brem, &
  !$OMP   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorRev, &
  !$OMP   Scratch_Diagonal, Scratch_CanonicalIMD, &
  !$OMP   Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
  !$OMP   Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( Coeff_Initialized, Coeff_nE_G, Coeff_nS, Coeff_nDOFE, Coeff_nE, &
  !$ACC   Coeff_nFaces, Coeff_nX_P, Coeff_nECFine, &
  !$ACC   Coeff_GeneralNES, Coeff_UseLeptonTables, &
  !$ACC   Coeff_NNSWeakMagnetism, Coeff_NNSManyBody, &
  !$ACC   Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
  !$ACC   Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
  !$ACC   Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
  !$ACC   Coeff_Couplings, Coeff_NuPairCouplings, &
  !$ACC   Scratch_Target2D, Scratch_Vac2D, Scratch_CellMeans, &
  !$ACC   Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
  !$ACC   Scratch_CaptureChi, Scratch_CaptureFine, &
  !$ACC   Scratch_Kernel, Scratch_NNSKernel, Scratch_Brem, &
  !$ACC   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorRev, &
  !$ACC   Scratch_Diagonal, Scratch_CanonicalIMD, &
  !$ACC   Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
  !$ACC   Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#endif

  PUBLIC :: InitializeCollisionCoefficients, FinalizeCollisionCoefficients
  PUBLIC :: GetAcceptedEmAbChi
  PUBLIC :: CoeffStage_RecoverEOSAndTarget_Point
  PUBLIC :: CoeffStage_ConventionalOpacities_Point
  PUBLIC :: CoeffStage_LeptonicTables_Point
  PUBLIC :: CoeffStage_DirectLeptonPair
  PUBLIC :: CoeffStage_DirectLeptonGrid_Point
  PUBLIC :: CoeffStage_MuonEmAb2D_Prep_Point
  PUBLIC :: CoeffStage_MuonEmAb2D_Bin
  PUBLIC :: CoeffStage_FinalizeRates_Point

CONTAINS



  SUBROUTINE InitializeCollisionCoefficients &
    ( nE_G, nSpecies, nDOFE, nE, nFaces, nX_P, &
      EnergyDG, QuadWeights, Reconstruction, OpacityWeights, &
      Couplings, NuPairCouplings, GeneralNES, UseLeptonTables, &
      NNSWeakMagnetism, NNSManyBody, EnergyCell, EnergyFraction, &
      ElementWidthsMeV, Error )
    ! Allocate and GPU-map stage-shared energy/coupling arrays and per-slot
    ! opacity scratch once. Subsequent calls with matching dimensions refresh
    ! stage-shared inputs in-place without reallocating.
    INTEGER,  INTENT(in)  :: nE_G, nSpecies, nDOFE, nE, nFaces, nX_P
    INTEGER,  INTENT(in)  :: EnergyCell(nE_G)
    REAL(DP), INTENT(in)  :: EnergyDG(nDOFE,nE), QuadWeights(nDOFE), Reconstruction(nFaces,nDOFE)
    REAL(DP), INTENT(in)  :: OpacityWeights(nE_G), Couplings(2,nSpecies), NuPairCouplings(2,nSpecies)
    REAL(DP), INTENT(in)  :: EnergyFraction(nE_G), ElementWidthsMeV(nE)
    LOGICAL,  INTENT(in)  :: GeneralNES, UseLeptonTables(5), NNSWeakMagnetism, NNSManyBody
    INTEGER,  INTENT(out) :: Error

    INTEGER :: nECFine, iStat, iE, iNodeE, iN_E
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nE_G < 1 .OR. nDOFE < 1 .OR. nE < 1 .OR. nFaces < nDOFE .OR. nX_P < 1 ) RETURN
    IF ( nE_G /= nDOFE * nE ) RETURN
    IF ( nSpecies < 2 .OR. nSpecies > 6 .OR. MOD(nSpecies, 2) /= 0 ) RETURN
    IF ( ANY(OpacityWeights <= 0.0_DP) .OR. ANY(Couplings < 0.0_DP) .OR. ANY(NuPairCouplings < 0.0_DP) ) RETURN
    IF ( ANY(ElementWidthsMeV <= 0.0_DP) .OR. ANY(QuadWeights <= 0.0_DP) ) RETURN

    nECFine = MAX( 1, EC_nE )
    NeedAlloc = .NOT. Coeff_Initialized &
      .OR. Coeff_nE_G /= nE_G .OR. Coeff_nS /= nSpecies .OR. Coeff_nDOFE /= nDOFE &
      .OR. Coeff_nE /= nE .OR. Coeff_nFaces /= nFaces &
      .OR. Coeff_nX_P < nX_P .OR. Coeff_nECFine /= nECFine

    IF ( NeedAlloc ) THEN
      CALL FinalizeCollisionCoefficients()
      Error = 5
      ALLOCATE( Coeff_EnergyCell(nE_G), Coeff_Energy(nE_G), Coeff_EnergyMeV(nE_G), Coeff_EnergyFraction(nE_G), &
                Coeff_EnergyDG(nDOFE,nE), Coeff_QuadWeights(nDOFE), Coeff_Reconstruction(nFaces,nDOFE), &
                Coeff_ElementWidthsMeV(nE), Coeff_OpacityWeights(nE_G), &
                Coeff_Couplings(2,nSpecies), Coeff_NuPairCouplings(2,nSpecies), &
                Scratch_Target2D(nDOFE,nE,nX_P), Scratch_Vac2D(nDOFE,nE,nX_P), &
                Scratch_CellMeans(nE,nSpecies,nX_P), &
                Scratch_ElectronChi(nE_G,2,nX_P), Scratch_MuonChi(nE_G,2,nX_P), &
                Scratch_Iso(nE_G,2,2,nX_P), Scratch_CaptureChi(nE_G,nX_P), &
                Scratch_CaptureFine(nECFine,nX_P), &
                Scratch_Kernel(nE_G,nE_G,2,nX_P), Scratch_NNSKernel(nE_G,nE_G,nX_P), &
                Scratch_Brem(nE_G,nE_G,1,nX_P), Scratch_ChargedLepton(nE_G,nE_G,4,nX_P), &
                Scratch_Scattering(nE_G,nE_G,nSpecies,2,nX_P), Scratch_Flavor(nE_G,nE_G,2,3,nX_P), &
                Scratch_FlavorRev(nE_G,nE_G,2,2,nX_P), &
                Scratch_Diagonal(nE_G,nSpecies,2,nX_P), Scratch_CanonicalIMD(nE_G,nE_G,2,nX_P), &
                Scratch_MuonMassN(nX_P), Scratch_MuonMassP(nX_P), &
                Scratch_MuonUN(nX_P), Scratch_MuonUP(nX_P), &
                Scratch_MuonCoeffs1(nX_P), Scratch_MuonCoeffs23(nX_P), &
                STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionCoefficients()
        RETURN
      END IF
      Coeff_nE_G      = nE_G
      Coeff_nS      = nSpecies
      Coeff_nDOFE   = nDOFE
      Coeff_nE   = nE
      Coeff_nFaces  = nFaces
      Coeff_nX_P  = nX_P
      Coeff_nECFine = nECFine
      Scratch_CanonicalIMD = 0.0_DP
    END IF

    Coeff_GeneralNES       = GeneralNES
    Coeff_UseLeptonTables  = UseLeptonTables
    Coeff_NNSWeakMagnetism = NNSWeakMagnetism
    Coeff_NNSManyBody      = NNSManyBody
    Coeff_EnergyCell       = EnergyCell
    Coeff_EnergyFraction   = EnergyFraction
    Coeff_EnergyDG         = EnergyDG
    Coeff_QuadWeights      = QuadWeights
    Coeff_Reconstruction   = Reconstruction
    Coeff_ElementWidthsMeV = ElementWidthsMeV
    Coeff_OpacityWeights   = OpacityWeights
    Coeff_Couplings        = Couplings
    Coeff_NuPairCouplings  = NuPairCouplings

    DO iE = 1, nE
      DO iNodeE = 1, nDOFE
        iN_E = (iE - 1) * nDOFE + iNodeE
        Coeff_Energy(iN_E)    = EnergyDG(iNodeE,iE)
        Coeff_EnergyMeV(iN_E) = EnergyDG(iNodeE,iE) / MeV
      END DO
    END DO

    IF ( .NOT. ALL(IsFiniteDP(Coeff_Energy)) .OR. ANY(Coeff_Energy <= 0.0_DP) ) THEN
      Error = 1
      RETURN
    END IF

    Coeff_Initialized = .TRUE.

    IF ( NeedAlloc ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET ENTER DATA &
      !$OMP MAP( always, to: Coeff_Initialized, Coeff_nE_G, Coeff_nS, Coeff_nDOFE, Coeff_nE, &
      !$OMP                  Coeff_nFaces, Coeff_nX_P, Coeff_nECFine, &
      !$OMP                  Coeff_GeneralNES, Coeff_UseLeptonTables, &
      !$OMP                  Coeff_NNSWeakMagnetism, Coeff_NNSManyBody, &
      !$OMP                  Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
      !$OMP                  Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
      !$OMP                  Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
      !$OMP                  Coeff_Couplings, Coeff_NuPairCouplings ) &
      !$OMP MAP( alloc: Scratch_Target2D, Scratch_Vac2D, Scratch_CellMeans, &
      !$OMP             Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$OMP             Scratch_CaptureChi, Scratch_CaptureFine, &
      !$OMP             Scratch_Kernel, Scratch_NNSKernel, Scratch_Brem, &
      !$OMP             Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorRev, &
      !$OMP             Scratch_Diagonal, Scratch_CanonicalIMD, &
      !$OMP             Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$OMP             Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( Coeff_Initialized, Coeff_nE_G, Coeff_nS, Coeff_nDOFE, Coeff_nE, &
      !$ACC                Coeff_nFaces, Coeff_nX_P, Coeff_nECFine, &
      !$ACC                Coeff_GeneralNES, Coeff_UseLeptonTables, &
      !$ACC                Coeff_NNSWeakMagnetism, Coeff_NNSManyBody )
      !$ACC ENTER DATA COPYIN( Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
      !$ACC                    Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
      !$ACC                    Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
      !$ACC                    Coeff_Couplings, Coeff_NuPairCouplings ) &
      !$ACC CREATE( Scratch_Target2D, Scratch_Vac2D, Scratch_CellMeans, &
      !$ACC         Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$ACC         Scratch_CaptureChi, Scratch_CaptureFine, &
      !$ACC         Scratch_Kernel, Scratch_NNSKernel, Scratch_Brem, &
      !$ACC         Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorRev, &
      !$ACC         Scratch_Diagonal, Scratch_CanonicalIMD, &
      !$ACC         Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$ACC         Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#endif
    ELSE
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE TO( Coeff_GeneralNES, Coeff_UseLeptonTables, &
      !$OMP                   Coeff_NNSWeakMagnetism, Coeff_NNSManyBody, &
      !$OMP                   Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
      !$OMP                   Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
      !$OMP                   Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
      !$OMP                   Coeff_Couplings, Coeff_NuPairCouplings )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( Coeff_GeneralNES, Coeff_UseLeptonTables, &
      !$ACC                Coeff_NNSWeakMagnetism, Coeff_NNSManyBody, &
      !$ACC                Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
      !$ACC                Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
      !$ACC                Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
      !$ACC                Coeff_Couplings, Coeff_NuPairCouplings )
#endif
    END IF

    Error = 0
  END SUBROUTINE InitializeCollisionCoefficients


  SUBROUTINE FinalizeCollisionCoefficients()
    ! Release all module-level GPU maps and host allocations.
    IF ( Coeff_Initialized ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET EXIT DATA &
      !$OMP MAP( release: Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
      !$OMP               Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
      !$OMP               Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
      !$OMP               Coeff_Couplings, Coeff_NuPairCouplings, &
      !$OMP               Scratch_Target2D, Scratch_Vac2D, Scratch_CellMeans, &
      !$OMP               Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$OMP               Scratch_CaptureChi, Scratch_CaptureFine, &
      !$OMP               Scratch_Kernel, Scratch_NNSKernel, Scratch_Brem, &
      !$OMP               Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorRev, &
      !$OMP               Scratch_Diagonal, Scratch_CanonicalIMD, &
      !$OMP               Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$OMP               Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA DELETE( Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
      !$ACC                   Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
      !$ACC                   Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
      !$ACC                   Coeff_Couplings, Coeff_NuPairCouplings, &
      !$ACC                   Scratch_Target2D, Scratch_Vac2D, Scratch_CellMeans, &
      !$ACC                   Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$ACC                   Scratch_CaptureChi, Scratch_CaptureFine, &
      !$ACC                   Scratch_Kernel, Scratch_NNSKernel, Scratch_Brem, &
      !$ACC                   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, Scratch_FlavorRev, &
      !$ACC                   Scratch_Diagonal, Scratch_CanonicalIMD, &
      !$ACC                   Scratch_MuonMassN, Scratch_MuonMassP, Scratch_MuonUN, Scratch_MuonUP, &
      !$ACC                   Scratch_MuonCoeffs1, Scratch_MuonCoeffs23 )
#endif
    END IF
    IF ( ALLOCATED(Coeff_EnergyCell) )       DEALLOCATE( Coeff_EnergyCell )
    IF ( ALLOCATED(Coeff_Energy) )           DEALLOCATE( Coeff_Energy )
    IF ( ALLOCATED(Coeff_EnergyMeV) )        DEALLOCATE( Coeff_EnergyMeV )
    IF ( ALLOCATED(Coeff_EnergyFraction) )   DEALLOCATE( Coeff_EnergyFraction )
    IF ( ALLOCATED(Coeff_EnergyDG) )         DEALLOCATE( Coeff_EnergyDG )
    IF ( ALLOCATED(Coeff_QuadWeights) )      DEALLOCATE( Coeff_QuadWeights )
    IF ( ALLOCATED(Coeff_Reconstruction) )   DEALLOCATE( Coeff_Reconstruction )
    IF ( ALLOCATED(Coeff_ElementWidthsMeV) ) DEALLOCATE( Coeff_ElementWidthsMeV )
    IF ( ALLOCATED(Coeff_OpacityWeights) )   DEALLOCATE( Coeff_OpacityWeights )
    IF ( ALLOCATED(Coeff_Couplings) )        DEALLOCATE( Coeff_Couplings )
    IF ( ALLOCATED(Coeff_NuPairCouplings) )  DEALLOCATE( Coeff_NuPairCouplings )
    IF ( ALLOCATED(Scratch_Target2D) )       DEALLOCATE( Scratch_Target2D )
    IF ( ALLOCATED(Scratch_Vac2D) )          DEALLOCATE( Scratch_Vac2D )
    IF ( ALLOCATED(Scratch_CellMeans) )      DEALLOCATE( Scratch_CellMeans )
    IF ( ALLOCATED(Scratch_ElectronChi) )    DEALLOCATE( Scratch_ElectronChi )
    IF ( ALLOCATED(Scratch_MuonChi) )        DEALLOCATE( Scratch_MuonChi )
    IF ( ALLOCATED(Scratch_Iso) )            DEALLOCATE( Scratch_Iso )
    IF ( ALLOCATED(Scratch_CaptureChi) )     DEALLOCATE( Scratch_CaptureChi )
    IF ( ALLOCATED(Scratch_CaptureFine) )    DEALLOCATE( Scratch_CaptureFine )
    IF ( ALLOCATED(Scratch_Kernel) )         DEALLOCATE( Scratch_Kernel )
    IF ( ALLOCATED(Scratch_NNSKernel) )      DEALLOCATE( Scratch_NNSKernel )
    IF ( ALLOCATED(Scratch_Brem) )           DEALLOCATE( Scratch_Brem )
    IF ( ALLOCATED(Scratch_ChargedLepton) )  DEALLOCATE( Scratch_ChargedLepton )
    IF ( ALLOCATED(Scratch_Scattering) )     DEALLOCATE( Scratch_Scattering )
    IF ( ALLOCATED(Scratch_Flavor) )         DEALLOCATE( Scratch_Flavor )
    IF ( ALLOCATED(Scratch_FlavorRev) )      DEALLOCATE( Scratch_FlavorRev )
    IF ( ALLOCATED(Scratch_Diagonal) )       DEALLOCATE( Scratch_Diagonal )
    IF ( ALLOCATED(Scratch_CanonicalIMD) )   DEALLOCATE( Scratch_CanonicalIMD )
    IF ( ALLOCATED(Scratch_MuonMassN) )      DEALLOCATE( Scratch_MuonMassN )
    IF ( ALLOCATED(Scratch_MuonMassP) )      DEALLOCATE( Scratch_MuonMassP )
    IF ( ALLOCATED(Scratch_MuonUN) )         DEALLOCATE( Scratch_MuonUN )
    IF ( ALLOCATED(Scratch_MuonUP) )         DEALLOCATE( Scratch_MuonUP )
    IF ( ALLOCATED(Scratch_MuonCoeffs1) )    DEALLOCATE( Scratch_MuonCoeffs1 )
    IF ( ALLOCATED(Scratch_MuonCoeffs23) )   DEALLOCATE( Scratch_MuonCoeffs23 )
    Coeff_Initialized = .FALSE.
    Coeff_nE_G          = 0
    Coeff_nS          = 0
    Coeff_nDOFE       = 0
    Coeff_nE       = 0
    Coeff_nFaces      = 0
    Coeff_nX_P      = 0
    Coeff_nECFine     = 1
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
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCapacity, Error )
    ! Lazily interpolate required EOS chemical potentials at most once per evaluation.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym
    LOGICAL,  INTENT(in)    :: NeedE, NeedM, NeedNP
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCapacity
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
                                               PairCapacity_Option=MuonZeroCapacity )
      IF ( Error /= 0 ) RETURN
      HaveMuM = .TRUE.
    END IF
  END SUBROUTINE EnsureChemicalPotentials


  SUBROUTINE CoeffStage_RecoverEOSAndTarget_Point &
    ( iX, D_In, Ye, Ym, V, Cap, SpecificEnergy, &
      RecoverTemperature, NeedEquilibrium, NeedMicrophysics, BoundMuonCoefficients, &
      ElectronActive, MuonActive, EmAbECIsoEnabled, SpectralEnabled, &
      HaveCachedState, LastT, LastYe, LastYm, LastYp, LastMuM, LastHaveMuM, &
      T_State, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
      kT, T_MeV, Log10T, &
      ElectronChemicalPotential, MuonChemicalPotential, ThermalEnergy, MuonZeroCapacity, &
      TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, StructuralTargetZero, &
      ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients, &
      TargetEvaluations, CoefficientEvaluations, NeedMicroOut, ReuseNonMuon, ReuseMuon, &
      Error, OpCode, ReasonCode )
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
    LOGICAL,  INTENT(in)    :: RecoverTemperature, NeedEquilibrium, NeedMicrophysics
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, ElectronActive, MuonActive
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    LOGICAL,  INTENT(in)    :: HaveCachedState, LastHaveMuM
    REAL(DP), INTENT(in)    :: LastT, LastYe, LastYm, LastYp, LastMuM
    REAL(DP), INTENT(inout) :: T_State
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(inout) :: kT, T_MeV, Log10T
    REAL(DP), INTENT(inout) :: ElectronChemicalPotential, MuonChemicalPotential
    REAL(DP), INTENT(inout) :: ThermalEnergy, MuonZeroCapacity
    REAL(DP), INTENT(inout) :: TargetValues(:), Vacancies(:)
    REAL(DP), INTENT(inout) :: LogFermiDirac(:), LogFermiDiracVacancy(:)
    LOGICAL,  INTENT(inout) :: StructuralTargetZero(:)
    LOGICAL,  INTENT(inout) :: ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients
    INTEGER,  INTENT(inout) :: TargetEvaluations, CoefficientEvaluations
    LOGICAL,  INTENT(out)   :: NeedMicroOut, ReuseNonMuon, ReuseMuon
    INTEGER,  INTENT(out)   :: Error, OpCode, ReasonCode

    LOGICAL  :: NeedEq, NeedMicro, NeedE, NeedM, NeedNP, PrevHaveRates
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
    MuonZeroCap  = 0.0_DP
    NeedMicroOut = .FALSE.
    ReuseNonMuon = .FALSE.
    ReuseMuon    = .FALSE.
    Error        = 1
    OpCode       = iOp_EvalCoeff
    ReasonCode   = iReason_InvalidInput

    IF ( .NOT. Coeff_Initialized .OR. iX < 1 .OR. iX > Coeff_nX_P ) RETURN

    IF ( RecoverTemperature ) THEN
      CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE( D, SpecificEnergy, Ye, Ym, T, T_State, Error )
      IF ( Error /= 0 ) THEN
        OpCode     = iOp_EOSRecovery
        ReasonCode = iReason_EOSRecovery
        RETURN
      END IF
    END IF

    PrevHaveRates = HaveCachedState .AND. EquilibriumReady .AND. RatesReady
    NeedEq        = NeedEquilibrium
    NeedMicro     = NeedMicrophysics
    IF ( PrevHaveRates ) THEN
      IF ( T == LastT .AND. Ye == LastYe .AND. Ym == LastYm ) THEN
        NeedEq    = .FALSE.
        NeedMicro = .FALSE.
      END IF
    END IF

    ValuesReady = .FALSE.
    IF ( NeedEq .OR. NeedMicro ) EquilibriumReady = .FALSE.
    IF ( NeedMicro ) THEN
      RatesReady         = .FALSE.
      ActualCoefficients = .FALSE.
    END IF

    nES = Coeff_nE_G * Coeff_nS
    IF ( nES < 1 .OR. nES > nMaxStackBins .OR. Coeff_nE > nMaxStackBins ) RETURN
    IF ( SIZE(TargetValues) /= nES .OR. SIZE(Vacancies) /= nES .OR. SIZE(StructuralTargetZero) /= nES ) RETURN

    IF ( D < Min_D .OR. D > Max_D .OR. T < Min_T .OR. T > Max_T &
         .OR. Ye + Ym < Min_Y .OR. Ye + Ym > Max_Y .OR. DOT_PRODUCT(V, V) >= 1.0_DP ) THEN
      Error      = 2
      ReasonCode = iReason_OutOfDomain
      RETURN
    END IF

    kT     = BoltzmannConstant * T
    T_MeV  = kT / MeV
    Log10T = LOG10( T / Kelvin )

    IF ( NeedEq .OR. NeedMicro ) THEN
      TargetEvaluations = TargetEvaluations + 1
      CALL ComputeDiscreteTarget &
        ( iX, D, T, Ye, Ym, ElectronActive, MuonActive, Cap, BoundMuonCoefficients, &
          kT, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
          ElectronChemicalPotential, MuonChemicalPotential, ThermalEnergy, MuonZeroCapacity, Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_TargetFailed
        RETURN
      END IF
      EquilibriumReady     = .TRUE.
      StructuralTargetZero = .FALSE.
    END IF

    IF ( NeedMicro ) THEN
      NeedE  = SpectralEnabled(iProc_NES) .OR. SpectralEnabled(iProc_Pair) .OR. SpectralEnabled(iProc_NuPair) &
               .OR. SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) .OR. SpectralEnabled(iProc_IMD)
      NeedM  = EmAbECIsoEnabled(2) .OR. SpectralEnabled(iProc_NMS) &
               .OR. SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) .OR. SpectralEnabled(iProc_IMD)
      NeedNP = EmAbECIsoEnabled(2) .OR. SpectralEnabled(iProc_NNS) .OR. SpectralEnabled(iProc_NuPair)
      CALL EnsureChemicalPotentials &
        ( D, T, Ye, Ym, NeedE, NeedM, NeedNP, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_CoeffFailed
        RETURN
      END IF
      IF ( PrevHaveRates ) THEN
        ReuseNonMuon = ( T == LastT ) .AND. ( Ye == LastYe ) .AND. ( ( Ye + Ym ) == LastYp )
        IF ( ReuseNonMuon ) THEN
          ReuseMuon = ( HaveMuM .EQV. LastHaveMuM ) .AND. ( .NOT. HaveMuM .OR. MuM == LastMuM )
        END IF
      END IF
      CoefficientEvaluations = CoefficientEvaluations + 1
      NeedMicroOut           = .TRUE.
    ELSE
      ValuesReady = .TRUE.
    END IF

    T_State    = T
    Error      = 0
    OpCode     = iOp_None
    ReasonCode = iReason_OK
  END SUBROUTINE CoeffStage_RecoverEOSAndTarget_Point


  SUBROUTINE ComputeDiscreteTarget &
    ( iX, D, T, Ye, Ym, ElectronActive, MuonActive, UpperCap, BoundMuonCoefficients, &
      kT, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
      TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
      OutElectronChemPot, OutMuonChemPot, OutThermalEnergy, OutMuonZeroCap, Error )
    ! Evaluate Fermi-Dirac nodal equilibrium values at (D, T, Ye, Ym) and apply the
    ! shared energy-DG limiter LimitEquilibriumValues using flat per-slot 2D scratch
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
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(inout) :: TargetValues(:), Vacancies(:)
    REAL(DP), INTENT(inout) :: LogFermiDirac(:), LogFermiDiracVacancy(:)
    REAL(DP), INTENT(out)   :: OutElectronChemPot, OutMuonChemPot, OutThermalEnergy, OutMuonZeroCap
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: TargetMuE, TargetMuM, MuNu, Chirality, Occupied, Vacancy, Arg, f0_Max
    INTEGER  :: nNodes, nElements, nE_G, nSpecies, iS, iE, iNodeE, iFirst, iFamily, iES
    LOGICAL  :: ChargedActive(2)

    OutElectronChemPot = 0.0_DP
    OutMuonChemPot     = 0.0_DP
    OutThermalEnergy   = 0.0_DP
    OutMuonZeroCap     = 0.0_DP
    Error              = 1

    nNodes    = Coeff_nDOFE
    nElements = Coeff_nE
    nE_G        = Coeff_nE_G
    nSpecies  = Coeff_nS
    IF ( UpperCap <= 0.0_DP .OR. UpperCap > 1.0_DP ) RETURN

    f0_Max           = MIN( UpperCap, 1.0_DP - EPSILON(1.0_DP) )
    ChargedActive(1) = ElectronActive .AND. (D / (Gram / Centimeter**3) >= Eos_MinD)
    ChargedActive(2) = MuonActive     .AND. (nSpecies >= 4)

    IF ( ChargedActive(1) .OR. ChargedActive(2) ) THEN
      CALL EnsureChemicalPotentials &
        ( D, T, Ye, Ym, ChargedActive(1), ChargedActive(2), .TRUE., &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    TargetMuE = MERGE( MuE, 0.0_DP, ChargedActive(1) )
    TargetMuM = MERGE( MuM, 0.0_DP, ChargedActive(2) )
    IF ( ChargedActive(2) ) THEN
      OutMuonChemPot = MuM
      OutMuonZeroCap = MuonZeroCap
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
          Arg = (Coeff_EnergyDG(iNodeE,iE) - MuNu) / kT
          IF ( Arg >= 0.0_DP ) THEN
            Occupied = FermiDirac_Scalar( Coeff_EnergyDG(iNodeE,iE), MuNu, kT )
            Vacancy  = 1.0_DP - Occupied
          ELSE
            Vacancy  = FermiDirac_Scalar( -Coeff_EnergyDG(iNodeE,iE), -MuNu, kT )
            Occupied = 1.0_DP - Vacancy
          END IF
          Scratch_Target2D(iNodeE,iE,iX) = Occupied
          Scratch_Vac2D(iNodeE,iE,iX)    = Vacancy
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
        ( Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
          Scratch_Target2D(:,:,iX), f0_Max, Scratch_CellMeans(:,iS,iX), Error, &
          Vacancies_Option = Scratch_Vac2D(:,:,iX) )
      IF ( Error /= 0 ) RETURN

      DO iE = 1, nElements
        DO iNodeE = 1, nNodes
          iES = iFirst + (iE - 1) * nNodes + iNodeE - 1
          TargetValues(iES) = Scratch_Target2D(iNodeE,iE,iX)
          Vacancies(iES)    = Scratch_Vac2D(iNodeE,iE,iX)
        END DO
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeDiscreteTarget


  SUBROUTINE CoeffStage_ConventionalOpacities_Point &
    ( iX, D, T, Ye, Ym, T_In, Ye_In, CollectProcessSources, ReuseNonMuon, ReuseMuon, &
      EmAbECIsoEnabled, SpectralEnabled, NumberWeights, &
      TargetValues, Vacancies, StructuralZero, &
      kT, Log10T, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      SigmaByProcess, Error )
    ! Stage 2a: initialize rate accumulators for slot iX and evaluate/assemble all
    ! conventional opacities (electron EmAb, Iso, nuclear EC, NNS, legacy NES, Pair,
    ! NuPair, Brem). Reuses cached EmAb_e/EC/Iso when ReuseNonMuon=.TRUE., and
    ! preserves cached MuonChi/MuonDiagonal/FlavorRev when ReuseMuon=.TRUE.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_In, Ye_In
    LOGICAL,  INTENT(in)    :: CollectProcessSources, ReuseNonMuon, ReuseMuon
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(:), TargetValues(:), Vacancies(:)
    LOGICAL,  INTENT(in)    :: StructuralZero(:)
    REAL(DP), INTENT(in)    :: kT, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(out)   :: Chi(:), Sigma(:)
    REAL(DP), INTENT(out)   :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(out)   :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(out)   :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(out)   :: SigmaByProcess(:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Odds(nMaxStackBins), InvOdds(nMaxStackBins)
    REAL(DP) :: FourPiE2, KernelScale
    INTEGER  :: nE_G, nSpecies, nES, iN_E, iS, iChiral, iES
    LOGICAL  :: InteriorTarget

    Error    = 1
    nE_G       = Coeff_nE_G
    nSpecies = Coeff_nS
    nES    = nE_G * nSpecies
    IF ( nES > nMaxStackBins .OR. SIZE(NumberWeights) /= nES ) RETURN

    Chi   = 0.0_DP
    Sigma = 0.0_DP
    ! Zero only enabled process slices (disabled slices are never read by CombineCollisionRates
    ! or ComputeCollisionSources, avoiding wasted memory bandwidth on inactive channels).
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
    END IF
    IF ( EmAbECIsoEnabled(2) .AND. .NOT. ReuseMuon ) Scratch_MuonChi(:,:,iX) = 0.0_DP
    IF ( SpectralEnabled(iProc_NES) .AND. Coeff_GeneralNES .AND. .NOT. ReuseNonMuon ) THEN
      Scratch_Diagonal(:,:,1,iX) = 0.0_DP
    END IF
    IF ( SpectralEnabled(iProc_NMS) .AND. .NOT. ReuseMuon ) THEN
      Scratch_Diagonal(:,:,2,iX) = 0.0_DP
    END IF
    IF ( ( SpectralEnabled(iProc_LFE) .OR. SpectralEnabled(iProc_LFC) ) .AND. .NOT. ReuseMuon ) THEN
      Scratch_FlavorRev(:,:,:,:,iX) = 0.0_DP
    END IF

    ! Electron EmAb and Iso tables (reused when (T, Ye, Ye+Ym) is bit-identical)
    IF ( EmAbECIsoEnabled(1) .OR. EmAbECIsoEnabled(4) ) THEN
      IF ( .NOT. ReuseNonMuon ) THEN
        CALL ComputeEmAbIsoTables &
          ( D=D, T=T, Ye=Ye, Ym=Ym, EnergyCell=Coeff_EnergyCell, EnergyFraction=Coeff_EnergyFraction, &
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
          ( iX, D, T, Ye, Ym, T_In, Ye_In, TargetValues(1:nE_G), Scratch_CaptureChi(:,iX), Error )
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
          FourPiE2    = 4.0_DP * Pi * Coeff_Energy(iN_E)**2
          Sigma(iES) = FourPiE2 * Scratch_Iso(iN_E,iChiral,1,iX)
        END DO
      END DO
    END IF

    IF ( CollectProcessSources ) THEN
      SigmaByProcess           = 0.0_DP
      SigmaByProcess(:,iC_Iso) = Sigma
    END IF

    IF ( .NOT. ( SpectralEnabled(iProc_NNS) &
                 .OR. ( SpectralEnabled(iProc_NES) .AND. .NOT. Coeff_GeneralNES ) &
                 .OR. SpectralEnabled(iProc_Pair) &
                 .OR. SpectralEnabled(iProc_NuPair) &
                 .OR. SpectralEnabled(iProc_Brem) ) ) THEN
      Error = 0
      RETURN
    END IF

    InteriorTarget = ALL(TargetValues > 0.0_DP) .AND. ALL(TargetValues <= 1.0_DP) &
      .AND. ALL(Vacancies > 0.0_DP) .AND. ALL(Vacancies <= 1.0_DP) &
      .AND. .NOT. ANY(StructuralZero)
    IF ( InteriorTarget ) THEN
      InteriorTarget = (MINVAL(TargetValues) * MINVAL(Vacancies)) >= TINY(1.0_DP)
    END IF
    IF ( InteriorTarget ) THEN
      Odds(1:nES)    = TargetValues / Vacancies
      InvOdds(1:nES) = Vacancies    / TargetValues
    ELSE
      Odds(1:nES)    = 0.0_DP
      InvOdds(1:nES) = 0.0_DP
    END IF

    ! 1. NNS
    IF ( SpectralEnabled(iProc_NNS) ) THEN
      CALL ComputeNNSKernels &
        ( iX, D, T, Ye, Ym, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NNS )
      CALL AssembleScatteringRates &
        ( iScat_NNS, .FALSE., .FALSE., KernelScale, Scratch_Kernel(:,:,:,iX), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
          TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nES), InvOdds(1:nES), &
          ScatGain, ScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      CALL AddScatteringDiagonal &
        ( iProc_NNS, Scratch_Kernel(:,:,:,iX), Coeff_Couplings, KernelScale, &
          Coeff_OpacityWeights, CollectProcessSources, iC_NNS, Sigma, SigmaByProcess )
    END IF

    ! 2. Legacy NES aligned table
    IF ( SpectralEnabled(iProc_NES) .AND. .NOT. Coeff_GeneralNES ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_NES, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          Scratch_Kernel(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NES )
      CALL AssembleScatteringRates &
        ( iScat_NES, .FALSE., .TRUE., KernelScale, Scratch_Kernel(:,:,:,iX), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
          TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nES), InvOdds(1:nES), &
          ScatGain, ScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      CALL AddScatteringDiagonal &
        ( iProc_NES, Scratch_Kernel(:,:,:,iX), Coeff_Couplings, KernelScale, &
          Coeff_OpacityWeights, CollectProcessSources, iC_NES, Sigma, SigmaByProcess )
    END IF

    ! 3. Pair
    IF ( SpectralEnabled(iProc_Pair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_Pair, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          Scratch_Kernel(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Pair, .TRUE., GetCollisionKernelScale(iProc_Pair), Scratch_Kernel(:,:,:,iX), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, TargetValues, Vacancies, &
          StructuralZero, InteriorTarget, Odds(1:nES), PairGain, PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 4. NuPair
    IF ( SpectralEnabled(iProc_NuPair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_NuPair, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          Scratch_Kernel(:,:,:,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_NuPair, .TRUE., GetCollisionKernelScale(iProc_NuPair), Scratch_Kernel(:,:,:,iX), &
          Coeff_NuPairCouplings, NumberWeights, Coeff_OpacityWeights, TargetValues, Vacancies, &
          StructuralZero, InteriorTarget, Odds(1:nES), PairGain, PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 5. Brem
    IF ( SpectralEnabled(iProc_Brem) ) THEN
      Scratch_Kernel(:,:,:,iX) = 0.0_DP
      CALL ComputeBremKernel( D, T, Ye, Ym, Log10T, Scratch_Brem(:,:,:,iX), &
                              Scratch_Kernel(:,:,1,iX), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Brem, .FALSE., GetCollisionKernelScale(iProc_Brem), Scratch_Kernel(:,:,:,iX), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, TargetValues, Vacancies, &
          StructuralZero, InteriorTarget, Odds(1:nES), PairGain, PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    Error = 0
  END SUBROUTINE CoeffStage_ConventionalOpacities_Point


  SUBROUTINE CoeffStage_LeptonicTables_Point &
    ( iX, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, TargetValues, Error )
    ! Stage 2b: evaluate table-backed general-lepton kernels (NES, NMS, LFE, LFC, IMD)
    ! for slot iX using precomputed (T_MeV, MuE, MuM). Skips NES when ReuseNonMuon=.TRUE.,
    ! and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE. Zero EOS or direct-lepton calls.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, TargetValues(:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: NativeKernelScale, TablePhi(nMixedLeptonProcesses,2), MicroLoss
    INTEGER(INT64) :: ValueFailure
    INTEGER  :: nE_G, nS, iPart, iS, iN_E, iE1, iE2, iChiral, iFlav, iWeakProcess, iA
    LOGICAL  :: LeptonEnabled(5), TableEnabled(5), MixedTableEnabled(3)
    LOGICAL  :: ChargedChannel, GridOK
    LOGICAL  :: WantedTable(nMixedLeptonProcesses), Used(nMixedLeptonProcesses)

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Coeff_GeneralNES .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    TableEnabled       = LeptonEnabled .AND. Coeff_UseLeptonTables
    IF ( .NOT. ANY(TableEnabled) ) RETURN

    nE_G                = Coeff_nE_G
    nS                = Coeff_nS
    NativeKernelScale = 1.0_DP / (Centimeter * MeV**3)

    DO iPart = 1, 2
      IF ( .NOT. TableEnabled(iPart) ) CYCLE
      IF ( iPart == 1 ) THEN
        CALL InterpolateElectronScatteringTable_Point &
          ( T_MeV, MuE / MeV, Scratch_ChargedLepton(:,:,:,iX), ValueFailure, &
            MagnitudeScale_Option=NativeKernelScale )
      ELSE
        CALL InterpolateMuonScatteringTable_Point &
          ( T_MeV, MuM / MeV, Scratch_ChargedLepton(:,:,:,iX), ValueFailure, &
            NativeKernelScale )
      END IF
      IF ( ValueFailure /= 0_INT64 ) THEN
        Error = 2
        RETURN
      END IF

      DO iS = 1, nS
        ChargedChannel = (iPart == 1 .AND. iS <= 2) .OR. (iPart == 2 .AND. iS >= 3 .AND. iS <= 4)
        IF ( iPart == 2 ) THEN
          iChiral = MERGE( iNuE, iNuE_Bar, MOD(iS, 2) == 1 )
          IF ( ChargedChannel ) iChiral = iS
        ELSE
          iChiral = MERGE( 1, 3, ChargedChannel ) + MERGE( 0, 1, MOD(iS, 2) == 1 )
        END IF
        DO iN_E = 1, nE_G
          Scratch_Scattering(1:iN_E,iN_E,iS,iPart,iX) = Scratch_ChargedLepton(1:iN_E,iN_E,iChiral,iX)
          Scratch_Diagonal(iN_E,iS,iPart,iX)        = Scratch_Scattering(iN_E,iN_E,iS,iPart,iX) &
                                                       * Coeff_OpacityWeights(iN_E)
        END DO
      END DO
    END DO

    MixedTableEnabled = TableEnabled(3:5)
    IF ( ANY(MixedTableEnabled) ) THEN
      CALL LookupMixedLeptonKernelGrid &
        ( Coeff_EnergyMeV, T_MeV, MuE / MeV, MuM / MeV, MixedTableEnabled, &
          Scratch_Flavor(:,:,:,:,iX), GridOK, MagnitudeScale_Option=NativeKernelScale )
      IF ( .NOT. GridOK ) THEN
        Error = 2
        RETURN
      END IF

      ! Rare boundary case: populate reverse LFE/LFC lookup where TargetValues(iA) == 0.
      DO iFlav = 1, 2
        IF ( .NOT. MixedTableEnabled(iFlav) ) CYCLE
        DO iChiral = 1, 2
          IF ( iFlav == 1 ) THEN
            iWeakProcess = MERGE( iLFE_Nub_Reverse, iLFE_Nu_Reverse, iChiral == iNuE_Bar )
          ELSE
            iWeakProcess = MERGE( iLFC_Nub_Reverse, iLFC_Nu_Reverse, iChiral == iNuE_Bar )
          END IF
          DO iE1 = 1, nE_G
            iA = (iChiral - 1) * nE_G + iE1
            IF ( TargetValues(iA) /= 0.0_DP ) CYCLE
            WantedTable = .FALSE.
            WantedTable(iWeakProcess - iLFE_Nu_Forward + 1) = .TRUE.
            DO iE2 = 1, nE_G
              CALL LookupMixedLeptonKernels &
                ( iLFE_Nu_Forward, iIMD_Nub_Forward, iE1, iE2, &
                  Coeff_EnergyMeV(iE1), Coeff_EnergyMeV(iE2), &
                  T_MeV, MuE / MeV, MuM / MeV, &
                  WantedTable, TablePhi, Used, 1, MagnitudeScale_Option=NativeKernelScale )
              IF ( .NOT. ALL(Used) ) THEN
                Error = 2
                RETURN
              END IF
              MicroLoss = TablePhi(iWeakProcess - iLFE_Nu_Forward + 1, 1)
              IF ( .NOT. IsFiniteDP(MicroLoss) .OR. MicroLoss < 0.0_DP ) THEN
                Error = 4
                RETURN
              END IF
              Scratch_FlavorRev(iE1,iE2,iChiral,iFlav,iX) = MicroLoss
            END DO
          END DO
        END DO
      END DO
    END IF
  END SUBROUTINE CoeffStage_LeptonicTables_Point


  SUBROUTINE CoeffStage_DirectLeptonPair &
    ( iX, iE1, iE3, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, TargetValues, Error )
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
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, TargetValues(:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: NativeKernelScale, MuE_MeV, MuM_MeV, MicroLoss
    REAL(DP) :: ScatPair(6,2), LFE_Pair(2), LFC_Pair(2), IMD_Pair(2), IMD_TransPair(2)
    REAL(DP) :: DirectPhi(iIMD_Nub_Forward,1)
    LOGICAL  :: LeptonEnabled(5), DirectEnabled(5), LFC_IsTransposed
    LOGICAL  :: WantedDirect(iIMD_Nub_Forward)
    INTEGER  :: nE_G, nS, iPart, iChiral, iFlav, iWeakProcess, iA

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Coeff_GeneralNES .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    DirectEnabled      = LeptonEnabled .AND. .NOT. Coeff_UseLeptonTables
    IF ( .NOT. ANY(DirectEnabled) ) RETURN

    nE_G                = Coeff_nE_G
    nS                = Coeff_nS
    NativeKernelScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV           = MuE / MeV
    MuM_MeV           = MuM / MeV

    CALL CalculateDirectLeptonPair_L0 &
      ( iE1, iE3, Coeff_EnergyMeV(iE1), Coeff_EnergyMeV(iE3), nS, &
        T_MeV, MuE_MeV, MuM_MeV, DirectEnabled, NativeKernelScale, &
        ScatPair, LFE_Pair, LFC_Pair, LFC_IsTransposed, IMD_Pair, IMD_TransPair )

    IF ( iE1 >= iE3 ) THEN
      DO iPart = 1, 2
        IF ( .NOT. DirectEnabled(iPart) ) CYCLE
        Scratch_Scattering(iE3,iE1,1:nS,iPart,iX) = ScatPair(1:nS,iPart)
        IF ( iE1 == iE3 ) THEN
          Scratch_Diagonal(iE1,1:nS,iPart,iX) = ScatPair(1:nS,iPart) * Coeff_OpacityWeights(iE1)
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

    ! Rare boundary case: reverse LFE/LFC at (iE1, iE3) when TargetValues(iA) == 0.
    IF ( DirectEnabled(3) .OR. DirectEnabled(4) ) THEN
      DO iFlav = 1, 2
        IF ( .NOT. DirectEnabled(2 + iFlav) ) CYCLE
        DO iChiral = 1, 2
          iA = (iChiral - 1) * nE_G + iE1
          IF ( TargetValues(iA) /= 0.0_DP ) CYCLE
          IF ( iFlav == 1 ) THEN
            iWeakProcess = MERGE( iLFE_Nub_Reverse, iLFE_Nu_Reverse, iChiral == iNuE_Bar )
          ELSE
            iWeakProcess = MERGE( iLFC_Nub_Reverse, iLFC_Nu_Reverse, iChiral == iNuE_Bar )
          END IF
          WantedDirect               = .FALSE.
          WantedDirect(iWeakProcess) = .TRUE.
          CALL CalculateAllPhout( iE1, iE3, Coeff_EnergyMeV(iE1), Coeff_EnergyMeV(iE3), &
                                  T_MeV, MuE_MeV, MuM_MeV, &
                                  DirectPhi, 1, ProcessMask_Option=WantedDirect )
          MicroLoss = DirectPhi(iWeakProcess, 1) * NativeKernelScale
          IF ( .NOT. IsFiniteDP(MicroLoss) .OR. MicroLoss < 0.0_DP ) THEN
            Error = 4
            RETURN
          END IF
          Scratch_FlavorRev(iE1,iE3,iChiral,iFlav,iX) = MicroLoss
        END DO
      END DO
    END IF
  END SUBROUTINE CoeffStage_DirectLeptonPair


  SUBROUTINE CoeffStage_DirectLeptonGrid_Point &
    ( iX, SpectralEnabled, ReuseNonMuon, ReuseMuon, T_MeV, MuE, MuM, TargetValues, Error )
    ! Host-CPU Stage 2c helper: evaluates all enabled direct (on-the-fly) general-lepton
    ! kernels for slot iX in one cache-resident grid call via CalculateDirectLeptonGrid_L0,
    ! avoiding per-(iE1,iE3) call overhead while sharing identical physics with the GPU
    ! COLLAPSE(3) pair evaluator CoeffStage_DirectLeptonPair.
    ! Skips NES when ReuseNonMuon=.TRUE., and NMS/LFE/LFC/IMD when ReuseMuon=.TRUE.
    INTEGER,  INTENT(in)  :: iX
    LOGICAL,  INTENT(in)  :: SpectralEnabled(nCollisionProcesses), ReuseNonMuon, ReuseMuon
    REAL(DP), INTENT(in)  :: T_MeV, MuE, MuM, TargetValues(:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: NativeKernelScale, MuE_MeV, MuM_MeV, MicroLoss
    REAL(DP) :: DirectPhi(iIMD_Nub_Forward,1)
    LOGICAL  :: LeptonEnabled(5), DirectEnabled(5), WantedDirect(iIMD_Nub_Forward)
    INTEGER  :: nE_G, nS, iPart, iS, iN_E, iE1, iE2, iChiral, iFlav, iWeakProcess, iA

    Error = 0
    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Coeff_GeneralNES .AND. ( .NOT. ReuseNonMuon )
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD) .AND. ( .NOT. ReuseMuon )
    DirectEnabled      = LeptonEnabled .AND. .NOT. Coeff_UseLeptonTables
    IF ( .NOT. ANY(DirectEnabled) ) RETURN

    nE_G                = Coeff_nE_G
    nS                = Coeff_nS
    NativeKernelScale = 1.0_DP / (Centimeter * MeV**3)
    MuE_MeV           = MuE / MeV
    MuM_MeV           = MuM / MeV

    DO iPart = 1, 2
      IF ( DirectEnabled(iPart) ) Scratch_Scattering(:,:,:,iPart,iX) = 0.0_DP
    END DO
    DO iFlav = 1, 3
      IF ( DirectEnabled(2 + iFlav) ) Scratch_Flavor(:,:,:,iFlav,iX) = 0.0_DP
    END DO

    CALL CalculateDirectLeptonGrid_L0 &
      ( Coeff_EnergyMeV, nE_G, nS, T_MeV, MuE_MeV, MuM_MeV, &
        DirectEnabled, NativeKernelScale, &
        Scratch_Scattering(:,:,:,:,iX), Scratch_Flavor(:,:,:,:,iX) )

    DO iPart = 1, 2
      IF ( .NOT. DirectEnabled(iPart) ) CYCLE
      DO iS = 1, nS
        DO iN_E = 1, nE_G
          Scratch_Diagonal(iN_E,iS,iPart,iX) = Scratch_Scattering(iN_E,iN_E,iS,iPart,iX) &
                                                * Coeff_OpacityWeights(iN_E)
        END DO
      END DO
    END DO

    ! Rare boundary case: populate reverse LFE/LFC where TargetValues(iA) == 0.
    IF ( DirectEnabled(3) .OR. DirectEnabled(4) ) THEN
      DO iFlav = 1, 2
        IF ( .NOT. DirectEnabled(2 + iFlav) ) CYCLE
        DO iChiral = 1, 2
          IF ( iFlav == 1 ) THEN
            iWeakProcess = MERGE( iLFE_Nub_Reverse, iLFE_Nu_Reverse, iChiral == iNuE_Bar )
          ELSE
            iWeakProcess = MERGE( iLFC_Nub_Reverse, iLFC_Nu_Reverse, iChiral == iNuE_Bar )
          END IF
          DO iE1 = 1, nE_G
            iA = (iChiral - 1) * nE_G + iE1
            IF ( TargetValues(iA) /= 0.0_DP ) CYCLE
            WantedDirect               = .FALSE.
            WantedDirect(iWeakProcess) = .TRUE.
            DO iE2 = 1, nE_G
              CALL CalculateAllPhout( iE1, iE2, Coeff_EnergyMeV(iE1), Coeff_EnergyMeV(iE2), &
                                      T_MeV, MuE_MeV, MuM_MeV, &
                                      DirectPhi, 1, ProcessMask_Option=WantedDirect )
              MicroLoss = DirectPhi(iWeakProcess, 1) * NativeKernelScale
              IF ( .NOT. IsFiniteDP(MicroLoss) .OR. MicroLoss < 0.0_DP ) THEN
                Error = 4
                RETURN
              END IF
              Scratch_FlavorRev(iE1,iE2,iChiral,iFlav,iX) = MicroLoss
            END DO
          END DO
        END DO
      END DO
    END IF
  END SUBROUTINE CoeffStage_DirectLeptonGrid_Point


  SUBROUTINE CoeffStage_MuonEmAb2D_Prep_Point &
    ( iX, EmAbMuonEnabled, ReuseNonMuon, D, T, Ye, Ym, T_MeV, Error )
    ! Stage 2d-i: fetch nucleon effective masses, self-energies, and amplitude
    ! coefficients once per active slot for method-2 2D muon charged-current absorption.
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
  END SUBROUTINE CoeffStage_MuonEmAb2D_Prep_Point


  SUBROUTINE CoeffStage_MuonEmAb2D_Bin &
    ( iX, iN_E, EmAbMuonEnabled, ReuseMuon, kT, T_MeV, MuM, MuN, MuP, Error )
    ! Stage 2d-ii: evaluate method-2 2D muon charged-current absorption for one
    ! (iX, iN_E) energy bin inside a COLLAPSE(2) parallel loop. Zero EOS calls.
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
    REAL(DP) :: Absorption(3), RawValue, Argument, Chirality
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

    CALL OpacityCC2D_Reactions( IncludeCorrections=MuonCCCorrections, Enu=Coeff_EnergyMeV(iN_E), &
                                T=T_MeV, InvT=InvT_MeV, MuL=MuM / MeV, MuN=MuN / MeV, MuP=MuP / MeV, &
                                MassL=mmu, MassN=MassN, MassP=MassP, UN=SelfEnergyN, UP=SelfEnergyP, &
                                Coeffs1=Scratch_MuonCoeffs1(iX), Coeffs23=Scratch_MuonCoeffs23(iX), &
                                nQuad=nE_Muon_2D, &
                                Nodes=MuonCC_QuadratureNodes, Weights=MuonCC_QuadratureWeights, &
                                Absorption=Absorption, Error=Error )
    IF ( Error /= 0 ) RETURN

    DO iChiral = 1, 2
      Chirality = MERGE( 1.0_DP, -1.0_DP, iChiral == 1 )
      RawValue  = MERGE( Absorption(1), Absorption(2) + Absorption(3), iChiral == 1 )
      Argument  = (Chirality * MuNu - Coeff_Energy(iN_E)) * InvkT
      IF ( .NOT. FermiScalingInRange( RawValue, Argument ) ) THEN
        Error = 4
        RETURN
      END IF
      Scratch_MuonChi(iN_E,iChiral,iX) = DivideByFermiDirac( RawValue, Argument ) / Centimeter
    END DO

    Error = 0
  END SUBROUTINE CoeffStage_MuonEmAb2D_Bin


  SUBROUTINE CoeffStage_FinalizeRates_Point &
    ( iX, T, BoundMuonCoefficients, CollectProcessSources, &
      EmAbECIsoEnabled, SpectralEnabled, NumberWeights, &
      TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, StructuralZero, &
      ElectronChemPot, MuonChemPot, ThermalEnergy, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      RatesReady, ActualCoefficients, ValuesReady, Error )
    ! Stage 2e: pure-algebra rate finalization for slot iX (ZERO EOS, ZERO WeakLib,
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
    REAL(DP), INTENT(in)    :: NumberWeights(:), TargetValues(:), Vacancies(:)
    REAL(DP), INTENT(in)    :: LogFermiDirac(:), LogFermiDiracVacancy(:)
    LOGICAL,  INTENT(in)    :: StructuralZero(:)
    REAL(DP), INTENT(in)    :: ElectronChemPot, MuonChemPot, ThermalEnergy
    REAL(DP), INTENT(inout) :: Chi(:), Sigma(:)
    REAL(DP), INTENT(inout) :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(out)   :: TotalScatGain(:,:,:), TotalScatLoss(:,:,:)
    REAL(DP), INTENT(out)   :: TotalPairGain(:,:,:), TotalPairLoss(:,:,:)
    REAL(DP), INTENT(out)   :: TotalFlavScatGain(:,:,:), TotalFlavScatLoss(:,:,:)
    REAL(DP), INTENT(inout) :: SigmaByProcess(:,:)
    LOGICAL,  INTENT(out)   :: PreserveIMDProduction, HasCombinedRates
    LOGICAL,  INTENT(out)   :: HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(inout) :: RatesReady, ActualCoefficients, ValuesReady
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Odds(nMaxStackBins), InvOdds(nMaxStackBins)
    REAL(DP) :: wE2, OddsB, RawLoss, KernelVal, EventRatio
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2), LeptonEnabled(5), InteriorTarget
    INTEGER  :: nE_G, nSpecies, nES, iE1, iE2, iS, iS1, iS2, iChiral, iA, iB, iES, iPart

    Error    = 1
    nE_G       = Coeff_nE_G
    nSpecies = Coeff_nS
    nES    = nE_G * nSpecies
    IF ( nES > nMaxStackBins .OR. SIZE(NumberWeights) /= nES ) RETURN

    IF ( EmAbECIsoEnabled(2) ) THEN
      Chi(2*nE_G+1:3*nE_G) = Scratch_MuonChi(1:nE_G,1,iX)
      Chi(3*nE_G+1:4*nE_G) = Scratch_MuonChi(1:nE_G,2,iX)
    END IF

    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Coeff_GeneralNES
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD)

    IF ( ANY(LeptonEnabled) ) THEN
      InteriorTarget = ALL(TargetValues > 0.0_DP) .AND. ALL(TargetValues <= 1.0_DP) &
        .AND. ALL(Vacancies > 0.0_DP) .AND. ALL(Vacancies <= 1.0_DP) &
        .AND. .NOT. ANY(StructuralZero)
      IF ( InteriorTarget ) THEN
        InteriorTarget = (MINVAL(TargetValues) * MINVAL(Vacancies)) >= TINY(1.0_DP)
      END IF
      IF ( InteriorTarget ) THEN
        Odds(1:nES)    = TargetValues / Vacancies
        InvOdds(1:nES) = Vacancies    / TargetValues
      ELSE
        Odds(1:nES)    = 0.0_DP
        InvOdds(1:nES) = 0.0_DP
      END IF

      IF ( LeptonEnabled(1) ) THEN
        CALL AssembleScatteringRates &
          ( iScat_NES, .TRUE., .FALSE., 1.0_DP, Scratch_Scattering(:,:,:,1,iX), &
            Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
            TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nES), InvOdds(1:nES), &
            ScatGain, ScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(2) ) THEN
        CALL AssembleScatteringRates &
          ( iScat_NMS, .TRUE., .FALSE., 1.0_DP, Scratch_Scattering(:,:,:,2,iX), &
            Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
            TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nES), InvOdds(1:nES), &
            ScatGain, ScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(3) ) THEN
        CALL AssembleFlavorTransferRates &
          ( iX, iFlav_LFE, NumberWeights, TargetValues, Vacancies, StructuralZero, &
            InteriorTarget, Odds(1:nES), InvOdds(1:nES), FlavorGain, FlavorLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(4) ) THEN
        CALL AssembleFlavorTransferRates &
          ( iX, iFlav_LFC, NumberWeights, TargetValues, Vacancies, StructuralZero, &
            InteriorTarget, Odds(1:nES), InvOdds(1:nES), FlavorGain, FlavorLoss, Error )
        IF ( Error /= 0 ) RETURN
      END IF

      IF ( LeptonEnabled(5) ) THEN
        DO iChiral = 1, 2
          iS1 = iChiral
          iS2 = 5 - iChiral
          DO iE2 = 1, nE_G
            iB    = (iS2 - 1) * nE_G + iE2
            wE2   = Coeff_OpacityWeights(iE2)
            OddsB = Odds(iB)
            DO iE1 = 1, nE_G
              iA        = (iS1 - 1) * nE_G + iE1
              KernelVal = Scratch_Flavor(iE1,iE2,3-iChiral,iFlav_IMD,iX)
              IF ( KernelVal < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              RawLoss = KernelVal * (NumberWeights(iA) * wE2)
              Scratch_CanonicalIMD(iE1,iE2,iChiral,iX) = RawLoss
              EventRatio = Odds(iA) * OddsB
              IF ( InteriorTarget .AND. EventRatio >= TINY(1.0_DP) ) THEN
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = RawLoss
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = RawLoss * EventRatio
              ELSE
                PairZero(1)    = StructuralZero(iA)
                PairZero(2)    = StructuralZero(iB)
                PairTarget(1)  = TargetValues(iA)
                PairTarget(2)  = TargetValues(iB)
                PairVacancy(1) = Vacancies(iA)
                PairVacancy(2) = Vacancies(iB)
                CALL BalanceReactionPair &
                  ( .TRUE., .FALSE., PairZero, 0.0_DP, RawLoss, PairTarget, PairVacancy, &
                    FlavorGain(iE1,iE2,iChiral,iFlav_IMD), FlavorLoss(iE1,iE2,iChiral,iFlav_IMD), Error )
                IF ( Error /= 0 ) RETURN
              END IF
            END DO
          END DO
        END DO
      END IF

      ! General-lepton scattering diagonal angular opacities (NES / NMS)
      DO iPart = 1, 2
        IF ( .NOT. LeptonEnabled(iPart) ) CYCLE
        DO iS = 1, nSpecies
          DO iE1 = 1, nE_G
            iES = (iS - 1) * nE_G + iE1
            IF ( CollectProcessSources ) THEN
              IF ( iPart == 1 ) SigmaByProcess(iES,iC_NES) = Scratch_Diagonal(iE1,iS,iPart,iX)
              IF ( iPart == 2 ) SigmaByProcess(iES,iC_NMS) = Scratch_Diagonal(iE1,iS,iPart,iX)
            END IF
            Sigma(iES) = Sigma(iES) + Scratch_Diagonal(iE1,iS,iPart,iX)
          END DO
        END DO
      END DO
    END IF

    PreserveIMDProduction = BoundMuonCoefficients
    IF ( BoundMuonCoefficients ) THEN
      CALL BoundMuonCollisionCoefficients &
        ( nE_G, nSpecies, ElectronChemPot, MuonChemPot, ThermalEnergy, &
          TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
          Scratch_CanonicalIMD(:,:,:,iX), SpectralEnabled(iProc_IMD), &
          Chi, FlavorGain, FlavorLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    CALL CombineCollisionRates &
      ( nE_G, nSpecies, SpectralEnabled, &
        ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
        TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
        TotalFlavScatGain, TotalFlavScatLoss, &
        HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat )

    RatesReady         = .TRUE.
    ActualCoefficients = .TRUE.
    ValuesReady        = .TRUE.
    Error              = 0
  END SUBROUTINE CoeffStage_FinalizeRates_Point


  SUBROUTINE AssembleScatteringRates &
    ( iScat, IsPerSpecies, UseCouplings, KernelScale, Kernel, Couplings, &
      NumberWeights, OpacityWeights, Energy, T, TargetValues, Vacancies, StructuralZero, &
      InteriorTarget, Odds, InvOdds, ScatGain, ScatLoss, Error )
    ! Shared assembly for within-species scattering (NNS, general/legacy NES, NMS).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iScat
    LOGICAL,  INTENT(in)    :: IsPerSpecies, UseCouplings, InteriorTarget, StructuralZero(:)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(:,:,:), Couplings(:,:)
    REAL(DP), INTENT(in)    :: NumberWeights(:), OpacityWeights(:), Energy(:), T
    REAL(DP), INTENT(in)    :: TargetValues(:), Vacancies(:), Odds(:), InvOdds(:)
    REAL(DP), INTENT(inout) :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nS, iS, iE1, iE2, iA, iB, iComp
    REAL(DP) :: c1, c2, wE2, InvOddsB, K1, K2, RawLoss, RawGain, MicroRatio
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE_G = SIZE(Energy)
    nS = SIZE(Couplings, 2)
    DO iS = 1, nS
      iComp = 1 + MOD(iS + 1, 2)
      c1    = Couplings(1,iS)
      c2    = Couplings(2,iS)
      DO iE2 = 1, nE_G - 1
        iB       = (iS - 1) * nE_G + iE2
        wE2      = OpacityWeights(iE2)
        InvOddsB = InvOdds(iB)
        DO iE1 = iE2 + 1, nE_G
          iA = (iS - 1) * nE_G + iE1
          IF ( IsPerSpecies ) THEN
            K1 = Kernel(iE2,iE1,iS)
            IF ( K1 < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            RawLoss = K1 * (NumberWeights(iA) * wE2)
          ELSE IF ( UseCouplings ) THEN
            RawLoss = 0.0_DP
            IF ( c1 /= 0.0_DP ) THEN
              K1 = Kernel(iE2,iE1,1)
              IF ( K1 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              RawLoss = RawLoss + ((K1 * c1) * KernelScale) * (NumberWeights(iA) * wE2)
            END IF
            IF ( c2 /= 0.0_DP ) THEN
              K2 = Kernel(iE2,iE1,2)
              IF ( K2 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              RawLoss = RawLoss + ((K2 * c2) * KernelScale) * (NumberWeights(iA) * wE2)
            END IF
          ELSE
            K1 = Kernel(iE2,iE1,iComp)
            IF ( K1 < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            RawLoss = (K1 * KernelScale) * (NumberWeights(iA) * wE2)
          END IF

          IF ( InteriorTarget ) THEN
            ScatLoss(iE1,iE2,iS,iScat) = RawLoss
            ScatGain(iE1,iE2,iS,iScat) = RawLoss * (Odds(iA) * InvOddsB)
          ELSE
            RawGain = 0.0_DP
            IF ( TargetValues(iA) == 0.0_DP .AND. TargetValues(iB) == 0.0_DP ) THEN
              MicroRatio = DiscreteScatteringBalance( 0.0_DP, 0.0_DP, Energy(iE2), Energy(iE1), T )
              RawGain    = RawLoss * MicroRatio
            END IF
            PairZero(1)    = StructuralZero(iA)
            PairZero(2)    = StructuralZero(iB)
            PairTarget(1)  = TargetValues(iA)
            PairTarget(2)  = TargetValues(iB)
            PairVacancy(1) = Vacancies(iA)
            PairVacancy(2) = Vacancies(iB)
            CALL BalanceReactionPair &
              ( .FALSE., .FALSE., PairZero, RawGain, RawLoss, PairTarget, PairVacancy, &
                ScatGain(iE1,iE2,iS,iScat), ScatLoss(iE1,iE2,iS,iScat), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssembleScatteringRates


  SUBROUTINE AssemblePairRates &
    ( iPair, UseCouplings, KernelScale, Kernel, Couplings, NumberWeights, OpacityWeights, &
      TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds, PairGain, PairLoss, Error )
    ! Shared assembly for within-family pair processes (Pair, NuPair, Brem).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iPair
    LOGICAL,  INTENT(in)    :: UseCouplings, InteriorTarget, StructuralZero(:)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(:,:,:), Couplings(:,:)
    REAL(DP), INTENT(in)    :: NumberWeights(:), OpacityWeights(:), TargetValues(:), Vacancies(:), Odds(:)
    REAL(DP), INTENT(inout) :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, nFamilies, iFamily, iS1, iS2, iE1, iE2, iA, iB, iLo, iHi, k1, k2
    REAL(DP) :: c1, c2, wE2, OddsB, KVal, KVal2, RawLoss, EventRatio
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE_G        = SIZE(OpacityWeights)
    nFamilies = SIZE(Couplings, 2) / 2
    DO iFamily = 1, nFamilies
      iS1 = 2 * iFamily - 1
      iS2 = 2 * iFamily
      c1  = Couplings(1,iS1)
      c2  = Couplings(2,iS1)
      DO iE2 = 1, nE_G
        iB    = (iS2 - 1) * nE_G + iE2
        wE2   = OpacityWeights(iE2)
        OddsB = Odds(iB)
        DO iE1 = 1, nE_G
          iA  = (iS1 - 1) * nE_G + iE1
          iLo = MIN(iE1, iE2)
          iHi = MAX(iE1, iE2)
          IF ( UseCouplings ) THEN
            k1 = MERGE( 2, 1, iE2 > iE1 )
            k2 = 3 - k1
            RawLoss = 0.0_DP
            IF ( c1 /= 0.0_DP ) THEN
              KVal = Kernel(iLo,iHi,k1)
              IF ( KVal < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              RawLoss = RawLoss + ((KVal * c1) * KernelScale) * (NumberWeights(iA) * wE2)
            END IF
            IF ( c2 /= 0.0_DP ) THEN
              KVal2 = Kernel(iLo,iHi,k2)
              IF ( KVal2 < 0.0_DP ) THEN
                Error = 2
                RETURN
              END IF
              RawLoss = RawLoss + ((KVal2 * c2) * KernelScale) * (NumberWeights(iA) * wE2)
            END IF
          ELSE
            KVal = Kernel(iLo,iHi,1)
            IF ( KVal < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            RawLoss = (KVal * KernelScale) * (NumberWeights(iA) * wE2)
          END IF

          EventRatio = Odds(iA) * OddsB
          IF ( InteriorTarget .AND. EventRatio >= TINY(1.0_DP) ) THEN
            PairLoss(iE1,iE2,iFamily,iPair) = RawLoss
            PairGain(iE1,iE2,iFamily,iPair) = RawLoss * EventRatio
          ELSE
            PairZero(1)    = StructuralZero(iA)
            PairZero(2)    = StructuralZero(iB)
            PairTarget(1)  = TargetValues(iA)
            PairTarget(2)  = TargetValues(iB)
            PairVacancy(1) = Vacancies(iA)
            PairVacancy(2) = Vacancies(iB)
            CALL BalanceReactionPair &
              ( .TRUE., .FALSE., PairZero, 0.0_DP, RawLoss, PairTarget, PairVacancy, &
                PairGain(iE1,iE2,iFamily,iPair), PairLoss(iE1,iE2,iFamily,iPair), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssemblePairRates


  SUBROUTINE AssembleFlavorTransferRates &
    ( iX, iFlavSlot, NumberWeights, TargetValues, Vacancies, StructuralZero, &
      InteriorTarget, Odds, InvOdds, FlavorGain, FlavorLoss, Error )
    ! Shared pure-algebra assembly for cross-family LFE and LFC flavor transfer
    ! (PreserveGain = .TRUE.), using precomputed Scratch_Flavor and Scratch_FlavorRev.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX, iFlavSlot
    REAL(DP), INTENT(in)    :: NumberWeights(:), TargetValues(:), Vacancies(:), Odds(:), InvOdds(:)
    LOGICAL,  INTENT(in)    :: StructuralZero(:), InteriorTarget
    REAL(DP), INTENT(inout) :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE_G, iChiral, iS1, iS2, iE1, iE2, iA, iB
    REAL(DP) :: wE2, OddsB, KernelVal, Weight, RawGain, RawLoss
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE_G = Coeff_nE_G
    DO iChiral = 1, 2
      iS1 = iChiral
      iS2 = iChiral + 2
      DO iE2 = 1, nE_G
        iB    = (iS2 - 1) * nE_G + iE2
        wE2   = Coeff_OpacityWeights(iE2)
        OddsB = Odds(iB)
        DO iE1 = 1, nE_G
          iA        = (iS1 - 1) * nE_G + iE1
          KernelVal = Scratch_Flavor(iE2,iE1,iChiral,iFlavSlot,iX)
          IF ( KernelVal < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          Weight  = NumberWeights(iA) * wE2
          RawGain = KernelVal * Weight
          IF ( InteriorTarget ) THEN
            FlavorGain(iE1,iE2,iChiral,iFlavSlot) = RawGain
            FlavorLoss(iE1,iE2,iChiral,iFlavSlot) = RawGain * (InvOdds(iA) * OddsB)
          ELSE
            RawLoss = 0.0_DP
            IF ( TargetValues(iA) == 0.0_DP ) THEN
              RawLoss = Scratch_FlavorRev(iE1,iE2,iChiral,iFlavSlot,iX) * Weight
              IF ( .NOT. IsFiniteDP(RawLoss) ) THEN
                Error = 4
                RETURN
              END IF
            END IF
            PairZero(1)    = StructuralZero(iA)
            PairZero(2)    = StructuralZero(iB)
            PairTarget(1)  = TargetValues(iA)
            PairTarget(2)  = TargetValues(iB)
            PairVacancy(1) = Vacancies(iA)
            PairVacancy(2) = Vacancies(iB)
            CALL BalanceReactionPair &
              ( .FALSE., .TRUE., PairZero, RawGain, RawLoss, PairTarget, PairVacancy, &
                FlavorGain(iE1,iE2,iChiral,iFlavSlot), FlavorLoss(iE1,iE2,iChiral,iFlavSlot), Error )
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
    REAL(DP), INTENT(in)    :: Kernel(:,:,:), Couplings(:,:), KernelScale, OpacityWeights(:)
    REAL(DP), INTENT(inout) :: Sigma(:), SigmaByProcess(:,:)

    REAL(DP) :: DiagVal
    INTEGER  :: nE_G, nS, iS, iN_E, iES, iComp

    nE_G = SIZE(OpacityWeights)
    nS = SIZE(Couplings, 2)
    DO iS = 1, nS
      iComp = 1 + MOD(iS + 1, 2)
      DO iN_E = 1, nE_G
        iES = (iS - 1) * nE_G + iN_E
        IF ( Process == iProc_NES ) THEN
          DiagVal = ( (Kernel(iN_E,iN_E,1) * Couplings(1,iS) + Kernel(iN_E,iN_E,2) * Couplings(2,iS)) * KernelScale ) &
                    * OpacityWeights(iN_E)
        ELSE
          DiagVal = (Kernel(iN_E,iN_E,iComp) * KernelScale) * OpacityWeights(iN_E)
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
    REAL(DP), INTENT(inout) :: KernelWorkspace(:,:,:)
    REAL(DP), INTENT(out)   :: Kernel(:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP), PARAMETER :: BremPairWeight_np = 28.0_DP / 3.0_DP
    REAL(DP) :: Fractions(3), Coordinate(2), BremPairWeight
    INTEGER  :: iPair

    Kernel = 0.0_DP
    CALL ComputeProtonMassFraction_TABLE ( D, T, Ye, Ym, Fractions(1) )
    CALL ComputeNeutronMassFraction_TABLE( D, T, Ye, Ym, Fractions(2) )
    IF ( Fractions(1) < 0.0_DP .OR. Fractions(2) < 0.0_DP ) THEN
      Error = 1
      RETURN
    END IF
    Fractions(3)  = SQRT(Fractions(1)) * SQRT(Fractions(2))
    Coordinate(2) = Log10T

    DO iPair = 1, 3
      IF ( Fractions(iPair) == 0.0_DP ) CYCLE
      Coordinate(1) = LOG10( D * Fractions(iPair) / (Gram / Centimeter**3) )
      CALL ComputeAlignedOpacityTable( Process=5, Component=1, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=KernelWorkspace(:,:,1), Error=Error )
      IF ( Error /= 0 ) RETURN
      IF ( iPair == 3 ) THEN
        BremPairWeight = BremPairWeight_np
      ELSE
        BremPairWeight = 1.0_DP
      END IF
      Kernel = Kernel + BremPairWeight * KernelWorkspace(:,:,1)
    END DO
    Error = 0
  END SUBROUTINE ComputeBremKernel


  SUBROUTINE ComputeNESPairNuPairKernels &
    ( Process, D, T, Ye, Ym, kT, Log10T, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Kernel, Error )
    ! Evaluate aligned table kernels for legacy NES (2), Pair (3), or NuPair (4).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: Process
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, kT, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(out)   :: Kernel(:,:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Chemical, Coordinate(2)
    INTEGER  :: iComponent, iTable
    LOGICAL  :: SwapComponents

    Kernel = 0.0_DP
    CALL EnsureChemicalPotentials &
      ( D, T, Ye, Ym, .TRUE., .FALSE., Process == iProc_NuPair, &
        HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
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
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
    ! Assemble neutron and proton NNS kernels with weak-magnetism and many-body corrections.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iX
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Coordinate(2), Response, WM1, WM2, Val
    INTEGER  :: nE_G, iNucleon, iE1, iE2, TableComp

    nE_G = Coeff_nE_G
    Scratch_Kernel(:,:,:,iX) = 0.0_DP
    IF ( Coeff_NNSWeakMagnetism ) THEN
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
        HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
    IF ( Error /= 0 ) RETURN

    Response = 1.0_DP
    IF ( Coeff_NNSManyBody ) THEN
      CALL ComputeNCManyBodyCorrection( D / (Gram / Centimeter**3) * (AvogadroConstantMKS * 1.0e-39_DP), &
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
        IF ( Coeff_NNSWeakMagnetism ) THEN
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
    ( iX, D, T, Ye, Ym, T_In, Ye_In, TargetValues, Chi, Error )
    ! Evaluate nuclear EC spectrum and balance emission against TargetValues(1:nE_G).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iX
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym, T_In, Ye_In, TargetValues(:)
    REAL(DP), INTENT(out) :: Chi(:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP), PARAMETER :: Normalization = AvogadroConstantMKS * 2.0_DP * (Pi * SpeedOfLightCGS)**2 * hbarMeVs**3 / Centimeter
    REAL(DP) :: Xh, Ah, CaptureRate, Factors(6), NodeValues(nMaxStackBins)
    INTEGER  :: nE_G, iN_E

    Chi = 0.0_DP
    nE_G  = Coeff_nE_G
    IF ( nE_G > nMaxStackBins ) THEN
      Error = 1
      RETURN
    END IF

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
        NodeEnergies=Coeff_EnergyMeV, ElementWidths=Coeff_ElementWidthsMeV, NodeWeights=Coeff_QuadWeights, &
        FineValues=Scratch_CaptureFine(:,iX), NodeValues=NodeValues(1:nE_G), &
        CaptureRate=CaptureRate, Error=Error )
    IF ( Error /= 0 ) RETURN

    Factors(1) = D / (Gram / Centimeter**3)
    Factors(2) = Xh
    Factors(3) = 1.0_DP / Ah
    Factors(4) = CaptureRate
    Factors(5) = 0.0_DP
    Factors(6) = Normalization
    DO iN_E = 1, nE_G
      Factors(5) = NodeValues(iN_E)
      IF ( Factors(5) == 0.0_DP ) CYCLE
      CALL BalanceEmissionCoefficient( Factors, TargetValues(iN_E), .FALSE., Chi(iN_E), Error )
      IF ( Error /= 0 ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeNuclearCaptureCoefficients


  SUBROUTINE BoundMuonCollisionCoefficients &
    ( nE_G, nSpecies, ElectronChemPot, MuonChemPot, ThermalEnergy, &
      TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
      CanonicalIMD, HaveIMD, Chi, FlavorGain, FlavorLoss, Error )
    ! Apply bounded muon normalization (C) to muon EmAb and IMD while preserving exact
    ! discrete detailed balance against TargetValues.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE_G, nSpecies
    REAL(DP), INTENT(in)    :: ElectronChemPot, MuonChemPot, ThermalEnergy
    REAL(DP), INTENT(in)    :: TargetValues(:), Vacancies(:), LogFermiDirac(:), LogFermiDiracVacancy(:)
    REAL(DP), INTENT(in)    :: CanonicalIMD(:,:,:)
    LOGICAL,  INTENT(in)    :: HaveIMD
    REAL(DP), INTENT(inout) :: Chi(:), FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: LogChi, LogEmissionBound, LogAbsorptionBound
    REAL(DP) :: LogLoss, LogGain, LogPhysicalRatio, LogDiscreteRatio, SelectedLogLoss, SelectedLogGain
    REAL(DP) :: ChemicalDiff, RawLoss, LogMaxDP, InvThermal, GainCandidate
    REAL(DP) :: LogOdds(nMaxStackBins), OddsBin(nMaxStackBins)
    LOGICAL  :: ValidOdds(nMaxStackBins)
    INTEGER  :: iES, iS, iChiral, iS1, iS2, iE1, iE2, FirstBin, SecondBin

    IF ( ThermalEnergy <= 0.0_DP .OR. nE_G * nSpecies > nMaxStackBins ) THEN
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
        IF ( TargetValues(iES) < 0.0_DP .OR. Vacancies(iES) <= 0.0_DP ) RETURN
        LogChi             = LOG(Chi(iES))
        LogAbsorptionBound = LogChi + LogFermiDiracVacancy(iES) - LOG(Vacancies(iES))
        IF ( TargetValues(iES) > 0.0_DP ) THEN
          LogEmissionBound = LogChi + LogFermiDirac(iES) - LOG(TargetValues(iES))
          Chi(iES)        = EXP( MIN(LogEmissionBound, LogAbsorptionBound) )
        ELSE
          Chi(iES)        = EXP( LogAbsorptionBound )
        END IF
      END DO
    END DO

    IF ( HaveIMD ) THEN
      LogOdds   = 0.0_DP
      OddsBin   = 0.0_DP
      ValidOdds = .FALSE.
      DO iES = 1, MIN(4, nSpecies) * nE_G
        IF ( TargetValues(iES) < 0.0_DP .OR. Vacancies(iES) <= 0.0_DP ) RETURN
        IF ( TargetValues(iES) > 0.0_DP ) THEN
          OddsBin(iES)   = TargetValues(iES) / Vacancies(iES)
          LogOdds(iES)   = LOG(TargetValues(iES)) - LOG(Vacancies(iES))
          ValidOdds(iES) = .TRUE.
        END IF
      END DO

      DO iChiral = 1, 2
        iS1          = iChiral
        iS2          = 5 - iChiral
        ChemicalDiff = ElectronChemPot - MuonChemPot
        IF ( iChiral == 2 ) ChemicalDiff = -ChemicalDiff
        DO iE2 = 1, nE_G
          SecondBin = (iS2 - 1) * nE_G + iE2
          DO iE1 = 1, nE_G
            FirstBin = (iS1 - 1) * nE_G + iE1
            RawLoss  = CanonicalIMD(iE1,iE2,iChiral)
            IF ( RawLoss == 0.0_DP ) CYCLE
            IF ( RawLoss < 0.0_DP ) RETURN
            IF ( .NOT. (ValidOdds(FirstBin) .AND. ValidOdds(SecondBin)) ) THEN
              FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = 0.0_DP
              FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = RawLoss
              CYCLE
            END IF
            LogPhysicalRatio = (ChemicalDiff - Coeff_Energy(iE1) - Coeff_Energy(iE2)) * InvThermal
            LogDiscreteRatio = LogOdds(FirstBin) + LogOdds(SecondBin)
            IF ( LogPhysicalRatio >= LogDiscreteRatio ) THEN
              GainCandidate = ( RawLoss * OddsBin(FirstBin) ) * OddsBin(SecondBin)
              IF ( GainCandidate > 0.0_DP .AND. IsFiniteDP(GainCandidate) ) THEN
                FlavorGain(iE1,iE2,iChiral,iFlav_IMD) = GainCandidate
                FlavorLoss(iE1,iE2,iChiral,iFlav_IMD) = RawLoss
                CYCLE
              END IF
            END IF
            LogLoss          = LOG(RawLoss)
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
