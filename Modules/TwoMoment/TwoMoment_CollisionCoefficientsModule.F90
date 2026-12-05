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
    CalculateDirectLeptonGrid_L0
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
  INTEGER :: Coeff_nE = 0, Coeff_nS = 0, Coeff_nDOFE = 0, Coeff_nElem = 0
  INTEGER :: Coeff_nFaces = 0, Coeff_nSlots = 0, Coeff_nECFine = 1
  LOGICAL :: Coeff_GeneralNES = .FALSE.
  LOGICAL :: Coeff_UseLeptonTables(5) = .FALSE.
  LOGICAL :: Coeff_NNSWeakMagnetism = .FALSE.
  LOGICAL :: Coeff_NNSManyBody = .FALSE.

  INTEGER,  ALLOCATABLE :: Coeff_EnergyCell(:)
  REAL(DP), ALLOCATABLE :: Coeff_Energy(:), Coeff_EnergyMeV(:), Coeff_EnergyFraction(:)
  REAL(DP), ALLOCATABLE :: Coeff_EnergyDG(:,:), Coeff_QuadWeights(:), Coeff_Reconstruction(:,:)
  REAL(DP), ALLOCATABLE :: Coeff_ElementWidthsMeV(:), Coeff_OpacityWeights(:)
  REAL(DP), ALLOCATABLE :: Coeff_Couplings(:,:), Coeff_NuPairCouplings(:,:)

  ! Per-slot opacity scratch arrays (slot = iPoint on GPU, thread id on CPU).
  REAL(DP), ALLOCATABLE :: Scratch_Target2D(:,:,:), Scratch_Vac2D(:,:,:), Scratch_CellMeans(:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_ElectronChi(:,:,:), Scratch_MuonChi(:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Iso(:,:,:,:), Scratch_CaptureChi(:,:), Scratch_CaptureFine(:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Kernel(:,:,:,:), Scratch_NNSKernel(:,:,:), Scratch_Brem(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_ChargedLepton(:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Scattering(:,:,:,:,:), Scratch_Flavor(:,:,:,:,:)
  REAL(DP), ALLOCATABLE :: Scratch_Diagonal(:,:,:,:), Scratch_CanonicalIMD(:,:,:,:)

#if defined(THORNADO_OMP_OL)
  !$OMP DECLARE TARGET &
  !$OMP ( Coeff_Initialized, Coeff_nE, Coeff_nS, Coeff_nDOFE, Coeff_nElem, &
  !$OMP   Coeff_nFaces, Coeff_nSlots, Coeff_nECFine, &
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
  !$OMP   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, &
  !$OMP   Scratch_Diagonal, Scratch_CanonicalIMD )
#elif defined(THORNADO_OACC)
  !$ACC DECLARE CREATE &
  !$ACC ( Coeff_Initialized, Coeff_nE, Coeff_nS, Coeff_nDOFE, Coeff_nElem, &
  !$ACC   Coeff_nFaces, Coeff_nSlots, Coeff_nECFine, &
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
  !$ACC   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, &
  !$ACC   Scratch_Diagonal, Scratch_CanonicalIMD )
#endif

  PUBLIC :: InitializeCollisionCoefficients, FinalizeCollisionCoefficients
  PUBLIC :: EvaluateCoefficients, GetAcceptedEmAbChi

CONTAINS



  SUBROUTINE InitializeCollisionCoefficients &
    ( nE, nSpecies, nDOFE, nElem, nFaces, nSlots, &
      EnergyDG, QuadWeights, Reconstruction, OpacityWeights, &
      Couplings, NuPairCouplings, GeneralNES, UseLeptonTables, &
      NNSWeakMagnetism, NNSManyBody, EnergyCell, EnergyFraction, &
      ElementWidthsMeV, Error )
    ! Allocate and GPU-map stage-shared energy/coupling arrays and per-slot
    ! opacity scratch once. Subsequent calls with matching dimensions refresh
    ! stage-shared inputs in-place without reallocating.
    INTEGER,  INTENT(in)  :: nE, nSpecies, nDOFE, nElem, nFaces, nSlots
    INTEGER,  INTENT(in)  :: EnergyCell(nE)
    REAL(DP), INTENT(in)  :: EnergyDG(nDOFE,nElem), QuadWeights(nDOFE), Reconstruction(nFaces,nDOFE)
    REAL(DP), INTENT(in)  :: OpacityWeights(nE), Couplings(2,nSpecies), NuPairCouplings(2,nSpecies)
    REAL(DP), INTENT(in)  :: EnergyFraction(nE), ElementWidthsMeV(nElem)
    LOGICAL,  INTENT(in)  :: GeneralNES, UseLeptonTables(5), NNSWeakMagnetism, NNSManyBody
    INTEGER,  INTENT(out) :: Error

    INTEGER :: nECFine, iStat, iElem, iNode, iE
    LOGICAL :: NeedAlloc

    Error = 1
    IF ( nE < 1 .OR. nDOFE < 1 .OR. nElem < 1 .OR. nFaces < nDOFE .OR. nSlots < 1 ) RETURN
    IF ( nE /= nDOFE * nElem ) RETURN
    IF ( nSpecies < 2 .OR. nSpecies > 6 .OR. MOD(nSpecies, 2) /= 0 ) RETURN
    IF ( ANY(OpacityWeights <= 0.0_DP) .OR. ANY(Couplings < 0.0_DP) .OR. ANY(NuPairCouplings < 0.0_DP) ) RETURN
    IF ( ANY(ElementWidthsMeV <= 0.0_DP) .OR. ANY(QuadWeights <= 0.0_DP) ) RETURN

    nECFine = MAX( 1, EC_nE )
    NeedAlloc = .NOT. Coeff_Initialized &
      .OR. Coeff_nE /= nE .OR. Coeff_nS /= nSpecies .OR. Coeff_nDOFE /= nDOFE &
      .OR. Coeff_nElem /= nElem .OR. Coeff_nFaces /= nFaces &
      .OR. Coeff_nSlots < nSlots .OR. Coeff_nECFine /= nECFine

    IF ( NeedAlloc ) THEN
      CALL FinalizeCollisionCoefficients()
      Error = 5
      ALLOCATE( Coeff_EnergyCell(nE), Coeff_Energy(nE), Coeff_EnergyMeV(nE), Coeff_EnergyFraction(nE), &
                Coeff_EnergyDG(nDOFE,nElem), Coeff_QuadWeights(nDOFE), Coeff_Reconstruction(nFaces,nDOFE), &
                Coeff_ElementWidthsMeV(nElem), Coeff_OpacityWeights(nE), &
                Coeff_Couplings(2,nSpecies), Coeff_NuPairCouplings(2,nSpecies), &
                Scratch_Target2D(nDOFE,nElem,nSlots), Scratch_Vac2D(nDOFE,nElem,nSlots), &
                Scratch_CellMeans(nElem,nSpecies,nSlots), &
                Scratch_ElectronChi(nE,2,nSlots), Scratch_MuonChi(nE,2,nSlots), &
                Scratch_Iso(nE,2,2,nSlots), Scratch_CaptureChi(nE,nSlots), &
                Scratch_CaptureFine(nECFine,nSlots), &
                Scratch_Kernel(nE,nE,2,nSlots), Scratch_NNSKernel(nE,nE,nSlots), &
                Scratch_Brem(nE,nE,1,nSlots), Scratch_ChargedLepton(nE,nE,4,nSlots), &
                Scratch_Scattering(nE,nE,nSpecies,2,nSlots), Scratch_Flavor(nE,nE,2,3,nSlots), &
                Scratch_Diagonal(nE,nSpecies,2,nSlots), Scratch_CanonicalIMD(nE,nE,2,nSlots), &
                STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionCoefficients()
        RETURN
      END IF
      Coeff_nE      = nE
      Coeff_nS      = nSpecies
      Coeff_nDOFE   = nDOFE
      Coeff_nElem   = nElem
      Coeff_nFaces  = nFaces
      Coeff_nSlots  = nSlots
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

    DO iElem = 1, nElem
      DO iNode = 1, nDOFE
        iE = (iElem - 1) * nDOFE + iNode
        Coeff_Energy(iE)    = EnergyDG(iNode,iElem)
        Coeff_EnergyMeV(iE) = EnergyDG(iNode,iElem) / MeV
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
      !$OMP MAP( always, to: Coeff_Initialized, Coeff_nE, Coeff_nS, Coeff_nDOFE, Coeff_nElem, &
      !$OMP                  Coeff_nFaces, Coeff_nSlots, Coeff_nECFine, &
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
      !$OMP             Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, &
      !$OMP             Scratch_Diagonal, Scratch_CanonicalIMD )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE DEVICE( Coeff_Initialized, Coeff_nE, Coeff_nS, Coeff_nDOFE, Coeff_nElem, &
      !$ACC                Coeff_nFaces, Coeff_nSlots, Coeff_nECFine, &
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
      !$ACC         Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, &
      !$ACC         Scratch_Diagonal, Scratch_CanonicalIMD )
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
      !$OMP               Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, &
      !$OMP               Scratch_Diagonal, Scratch_CanonicalIMD )
#elif defined(THORNADO_OACC)
      !$ACC EXIT DATA DELETE( Coeff_EnergyCell, Coeff_Energy, Coeff_EnergyMeV, Coeff_EnergyFraction, &
      !$ACC                   Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
      !$ACC                   Coeff_ElementWidthsMeV, Coeff_OpacityWeights, &
      !$ACC                   Coeff_Couplings, Coeff_NuPairCouplings, &
      !$ACC                   Scratch_Target2D, Scratch_Vac2D, Scratch_CellMeans, &
      !$ACC                   Scratch_ElectronChi, Scratch_MuonChi, Scratch_Iso, &
      !$ACC                   Scratch_CaptureChi, Scratch_CaptureFine, &
      !$ACC                   Scratch_Kernel, Scratch_NNSKernel, Scratch_Brem, &
      !$ACC                   Scratch_ChargedLepton, Scratch_Scattering, Scratch_Flavor, &
      !$ACC                   Scratch_Diagonal, Scratch_CanonicalIMD )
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
    IF ( ALLOCATED(Scratch_Diagonal) )       DEALLOCATE( Scratch_Diagonal )
    IF ( ALLOCATED(Scratch_CanonicalIMD) )   DEALLOCATE( Scratch_CanonicalIMD )
    Coeff_Initialized = .FALSE.
    Coeff_nE          = 0
    Coeff_nS          = 0
    Coeff_nDOFE       = 0
    Coeff_nElem       = 0
    Coeff_nFaces      = 0
    Coeff_nSlots      = 0
    Coeff_nECFine     = 1
  END SUBROUTINE FinalizeCollisionCoefficients


  PURE REAL(DP) FUNCTION GetAcceptedEmAbChi( iSlot, iE, iS, EmAbElectron, EmAbMuon )
    ! Read the last evaluated free-nucleon EmAb opacity for diagnostic AcceptedEmAbRate.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iSlot, iE, iS
    LOGICAL, INTENT(in) :: EmAbElectron, EmAbMuon

    GetAcceptedEmAbChi = 0.0_DP
    IF ( iS <= 2 .AND. EmAbElectron ) THEN
      GetAcceptedEmAbChi = Scratch_ElectronChi(iE,iS,iSlot)
    ELSE IF ( iS >= 3 .AND. iS <= 4 .AND. EmAbMuon ) THEN
      GetAcceptedEmAbChi = Scratch_MuonChi(iE,iS-2,iSlot)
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


  SUBROUTINE EvaluateCoefficients &
    ( iSlot, D_In, T_In, Ye_In, T_Guess, Ye, Ym, V, Cap, SpecificEnergy, &
      RecoverTemperature, NeedEquilibrium, NeedMicrophysics, BoundMuonCoefficients, &
      CollectProcessSources, ElectronActive, MuonActive, EmAbECIsoEnabled, SpectralEnabled, &
      NumberWeights, HaveCachedState, LastT, LastYe, LastYm, &
      RecoveredTemperature, ElectronChemicalPotential, MuonChemicalPotential, &
      ThermalEnergy, MuonZeroCapacity, &
      TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, StructuralTargetZero, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, &
      ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients, &
      TargetEvaluations, CoefficientEvaluations, Error, OpCode, ReasonCode )
    ! Recover temperature T from SpecificEnergy when requested, then evaluate
    ! limited Fermi-Dirac equilibrium targets and enabled collision rates at (D, T, Ye, Ym, V).
    ! When HaveCachedState is .TRUE. and the recovered (T, Ye, Ym) matches (LastT, LastYe, LastYm),
    ! redundant equilibrium and microphysics recomputations are skipped exactly.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    REAL(DP), INTENT(in)    :: D_In, T_In, Ye_In, T_Guess, Ye, Ym, V(3), Cap, SpecificEnergy
    LOGICAL,  INTENT(in)    :: RecoverTemperature, NeedEquilibrium, NeedMicrophysics
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, CollectProcessSources
    LOGICAL,  INTENT(in)    :: ElectronActive, MuonActive
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(:)
    LOGICAL,  INTENT(in)    :: HaveCachedState
    REAL(DP), INTENT(in)    :: LastT, LastYe, LastYm
    REAL(DP), INTENT(inout) :: RecoveredTemperature, ElectronChemicalPotential, MuonChemicalPotential
    REAL(DP), INTENT(inout) :: ThermalEnergy, MuonZeroCapacity
    REAL(DP), INTENT(inout) :: TargetValues(:), Vacancies(:)
    REAL(DP), INTENT(inout) :: LogFermiDirac(:), LogFermiDiracVacancy(:)
    LOGICAL,  INTENT(inout) :: StructuralTargetZero(:)
    REAL(DP), INTENT(inout) :: Chi(:), Sigma(:)
    REAL(DP), INTENT(inout) :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: TotalScatGain(:,:,:), TotalScatLoss(:,:,:)
    REAL(DP), INTENT(inout) :: TotalPairGain(:,:,:), TotalPairLoss(:,:,:)
    REAL(DP), INTENT(inout) :: TotalFlavScatGain(:,:,:), TotalFlavScatLoss(:,:,:)
    REAL(DP), INTENT(inout) :: SigmaByProcess(:,:)
    LOGICAL,  INTENT(inout) :: PreserveIMDProduction, HasCombinedRates
    LOGICAL,  INTENT(inout) :: HasAnyScat, HasAnyPair, HasAnyFlavScat
    LOGICAL,  INTENT(inout) :: ValuesReady, EquilibriumReady, RatesReady, ActualCoefficients
    INTEGER,  INTENT(inout) :: TargetEvaluations, CoefficientEvaluations
    INTEGER,  INTENT(out)   :: Error, OpCode, ReasonCode

    LOGICAL  :: HaveMuE, HaveMuM, HaveMuNP, NeedEq, NeedMicro
    REAL(DP) :: MuE, MuM, MuN, MuP, MuonZeroCap, kT, T_MeV, Log10T
    REAL(DP) :: D, T
    INTEGER  :: nBins

    D          = D_In
    T          = T_Guess
    HaveMuE    = .FALSE.
    HaveMuM    = .FALSE.
    HaveMuNP   = .FALSE.
    MuE        = 0.0_DP
    MuM        = 0.0_DP
    MuN        = 0.0_DP
    MuP        = 0.0_DP
    MuonZeroCap = 0.0_DP
    Error      = 1
    OpCode     = iOp_EvalCoeff
    ReasonCode = iReason_InvalidInput

    IF ( .NOT. Coeff_Initialized .OR. iSlot < 1 .OR. iSlot > Coeff_nSlots ) RETURN

    IF ( RecoverTemperature ) THEN
      CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE( D, SpecificEnergy, Ye, Ym, T, T_Guess, Error )
      IF ( Error /= 0 ) THEN
        OpCode     = iOp_EOSRecovery
        ReasonCode = iReason_EOSRecovery
        RETURN
      END IF
    END IF

    NeedEq    = NeedEquilibrium
    NeedMicro = NeedMicrophysics
    IF ( HaveCachedState .AND. EquilibriumReady .AND. RatesReady ) THEN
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

    nBins = Coeff_nE * Coeff_nS
    IF ( nBins < 1 .OR. nBins > nMaxStackBins .OR. Coeff_nElem > nMaxStackBins ) RETURN
    IF ( SIZE(TargetValues) /= nBins .OR. SIZE(Vacancies) /= nBins .OR. SIZE(StructuralTargetZero) /= nBins ) RETURN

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
        ( iSlot, D, T, Ye, Ym, ElectronActive, MuonActive, Cap, BoundMuonCoefficients, &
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
      CoefficientEvaluations = CoefficientEvaluations + 1
      CALL ComputeCollisionRates &
        ( iSlot, D, T, Ye, Ym, T_In, Ye_In, BoundMuonCoefficients, CollectProcessSources, &
          EmAbECIsoEnabled, SpectralEnabled, NumberWeights, &
          TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, StructuralTargetZero, &
          ElectronChemicalPotential, MuonChemicalPotential, ThermalEnergy, &
          kT, T_MeV, Log10T, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
          TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
          TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
          PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, Error )
      IF ( Error /= 0 ) THEN
        ReasonCode = iReason_CoeffFailed
        RETURN
      END IF
      RatesReady         = .TRUE.
      ActualCoefficients = .TRUE.
    END IF

    RecoveredTemperature = T
    ValuesReady          = .TRUE.
    Error                = 0
    OpCode               = iOp_None
    ReasonCode           = iReason_OK
  END SUBROUTINE EvaluateCoefficients


  SUBROUTINE ComputeDiscreteTarget &
    ( iSlot, D, T, Ye, Ym, ElectronActive, MuonActive, UpperCap, BoundMuonCoefficients, &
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
    INTEGER,  INTENT(in)    :: iSlot
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, UpperCap, kT
    LOGICAL,  INTENT(in)    :: ElectronActive, MuonActive, BoundMuonCoefficients
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(inout) :: TargetValues(:), Vacancies(:)
    REAL(DP), INTENT(inout) :: LogFermiDirac(:), LogFermiDiracVacancy(:)
    REAL(DP), INTENT(out)   :: OutElectronChemPot, OutMuonChemPot, OutThermalEnergy, OutMuonZeroCap
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: TargetMuE, TargetMuM, MuNu, Chirality, Occupied, Vacancy, Arg, f0_Max
    INTEGER  :: nNodes, nElements, nE, nSpecies, iSpecies, iElem, iNode, iFirst, iFamily, iBin
    LOGICAL  :: ChargedActive(2)

    OutElectronChemPot = 0.0_DP
    OutMuonChemPot     = 0.0_DP
    OutThermalEnergy   = 0.0_DP
    OutMuonZeroCap     = 0.0_DP
    Error              = 1

    nNodes    = Coeff_nDOFE
    nElements = Coeff_nElem
    nE        = Coeff_nE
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
      IF ( SIZE(LogFermiDirac) /= nE * nSpecies .OR. SIZE(LogFermiDiracVacancy) /= nE * nSpecies ) RETURN
      OutElectronChemPot = TargetMuE
      OutMuonChemPot     = TargetMuM
      OutThermalEnergy   = kT
    END IF

    Error = 4
    DO iSpecies = 1, nSpecies
      iFamily = (iSpecies + 1) / 2
      MuNu    = 0.0_DP
      IF ( iFamily == 1 .AND. ChargedActive(1) ) THEN
        MuNu = TargetMuE - (MuN - MuP)
      ELSE IF ( iFamily == 2 .AND. ChargedActive(2) ) THEN
        MuNu = TargetMuM - (MuN - MuP)
      END IF
      Chirality = MERGE( 1.0_DP, -1.0_DP, MOD(iSpecies, 2) == 1 )
      MuNu      = Chirality * MuNu

      iFirst = (iSpecies - 1) * nE + 1
      DO iElem = 1, nElements
        DO iNode = 1, nNodes
          Arg = (Coeff_EnergyDG(iNode,iElem) - MuNu) / kT
          IF ( Arg >= 0.0_DP ) THEN
            Occupied = FermiDirac_Scalar( Coeff_EnergyDG(iNode,iElem), MuNu, kT )
            Vacancy  = 1.0_DP - Occupied
          ELSE
            Vacancy  = FermiDirac_Scalar( -Coeff_EnergyDG(iNode,iElem), -MuNu, kT )
            Occupied = 1.0_DP - Vacancy
          END IF
          Scratch_Target2D(iNode,iElem,iSlot) = Occupied
          Scratch_Vac2D(iNode,iElem,iSlot)    = Vacancy
          IF ( BoundMuonCoefficients ) THEN
            iBin = iFirst + (iElem - 1) * nNodes + iNode - 1
            IF ( Occupied > 0.0_DP ) THEN
              LogFermiDirac(iBin) = LOG(Occupied)
            ELSE
              LogFermiDirac(iBin) = -Arg
            END IF
            IF ( Vacancy > 0.0_DP ) THEN
              LogFermiDiracVacancy(iBin) = LOG(Vacancy)
            ELSE
              LogFermiDiracVacancy(iBin) = Arg
            END IF
          END IF
        END DO
      END DO

      CALL LimitEquilibriumValues &
        ( Coeff_EnergyDG, Coeff_QuadWeights, Coeff_Reconstruction, &
          Scratch_Target2D(:,:,iSlot), f0_Max, Scratch_CellMeans(:,iSpecies,iSlot), Error, &
          Vacancies_Option = Scratch_Vac2D(:,:,iSlot) )
      IF ( Error /= 0 ) RETURN

      DO iElem = 1, nElements
        DO iNode = 1, nNodes
          iBin = iFirst + (iElem - 1) * nNodes + iNode - 1
          TargetValues(iBin) = Scratch_Target2D(iNode,iElem,iSlot)
          Vacancies(iBin)    = Scratch_Vac2D(iNode,iElem,iSlot)
        END DO
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeDiscreteTarget


  SUBROUTINE ComputeCollisionRates &
    ( iSlot, D, T, Ye, Ym, T_In, Ye_In, BoundMuonCoefficients, CollectProcessSources, &
      EmAbECIsoEnabled, SpectralEnabled, NumberWeights, &
      TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, StructuralZero, &
      ElectronChemPot, MuonChemPot, ThermalEnergy, &
      kT, T_MeV, Log10T, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
      Chi, Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
      TotalFlavScatGain, TotalFlavScatLoss, SigmaByProcess, &
      PreserveIMDProduction, HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat, Error )
    ! Assemble EmAb/EC/Iso and structured spectral coefficients at (D, T, Ye, Ym).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_In, Ye_In
    LOGICAL,  INTENT(in)    :: BoundMuonCoefficients, CollectProcessSources
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4), SpectralEnabled(nCollisionProcesses)
    REAL(DP), INTENT(in)    :: NumberWeights(:), TargetValues(:), Vacancies(:)
    REAL(DP), INTENT(in)    :: LogFermiDirac(:), LogFermiDiracVacancy(:)
    LOGICAL,  INTENT(in)    :: StructuralZero(:)
    REAL(DP), INTENT(in)    :: ElectronChemPot, MuonChemPot, ThermalEnergy
    REAL(DP), INTENT(in)    :: kT, T_MeV, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(inout) :: Chi(:), Sigma(:)
    REAL(DP), INTENT(inout) :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: TotalScatGain(:,:,:), TotalScatLoss(:,:,:)
    REAL(DP), INTENT(inout) :: TotalPairGain(:,:,:), TotalPairLoss(:,:,:)
    REAL(DP), INTENT(inout) :: TotalFlavScatGain(:,:,:), TotalFlavScatLoss(:,:,:)
    REAL(DP), INTENT(inout) :: SigmaByProcess(:,:)
    LOGICAL,  INTENT(out)   :: PreserveIMDProduction, HasCombinedRates
    LOGICAL,  INTENT(out)   :: HasAnyScat, HasAnyPair, HasAnyFlavScat
    INTEGER,  INTENT(out)   :: Error

    INTEGER :: nE, nSpecies, nBins

    Error = 1
    nE       = Coeff_nE
    nSpecies = Coeff_nS
    nBins    = nE * nSpecies
    IF ( SIZE(NumberWeights) /= nBins .OR. SIZE(StructuralZero) /= nBins ) RETURN
    IF ( SIZE(Chi) /= nBins .OR. SIZE(Sigma) /= nBins ) RETURN

    CALL ComputeEmAbECIsoCoefficients &
      ( iSlot, D, T, Ye, Ym, T_In, Ye_In, EmAbECIsoEnabled, TargetValues, &
        kT, T_MeV, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
        Chi, Sigma, Error )
    IF ( Error /= 0 ) RETURN

    IF ( CollectProcessSources ) THEN
      SigmaByProcess           = 0.0_DP
      SigmaByProcess(:,iC_Iso) = Sigma
    END IF

    CALL ComputeSpectralCoefficients &
      ( iSlot, D, T, Ye, Ym, SpectralEnabled, CollectProcessSources, &
        NumberWeights, TargetValues, Vacancies, StructuralZero, &
        kT, T_MeV, Log10T, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
        Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
        SigmaByProcess, Error )
    IF ( Error /= 0 ) RETURN

    PreserveIMDProduction = BoundMuonCoefficients
    IF ( BoundMuonCoefficients ) THEN
      CALL BoundMuonCollisionCoefficients &
        ( nE, nSpecies, ElectronChemPot, MuonChemPot, ThermalEnergy, &
          TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
          Scratch_CanonicalIMD(:,:,:,iSlot), SpectralEnabled(iProc_IMD), &
          Chi, FlavorGain, FlavorLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    CALL CombineCollisionRates &
      ( nE, nSpecies, SpectralEnabled, &
        ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
        TotalScatGain, TotalScatLoss, TotalPairGain, TotalPairLoss, &
        TotalFlavScatGain, TotalFlavScatLoss, &
        HasCombinedRates, HasAnyScat, HasAnyPair, HasAnyFlavScat )

    Error = 0
  END SUBROUTINE ComputeCollisionRates


  SUBROUTINE ComputeEmAbECIsoCoefficients &
    ( iSlot, D, T, Ye, Ym, T_In, Ye_In, EmAbECIsoEnabled, TargetValues, &
      kT, T_MeV, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
      Chi, Sigma, Error )
    ! Evaluate electron EmAb, method-2 muon EmAb, nuclear EC, and Iso opacities.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_In, Ye_In, TargetValues(:), kT, T_MeV
    LOGICAL,  INTENT(in)    :: EmAbECIsoEnabled(4)
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(out)   :: Chi(:), Sigma(:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: FourPiE2
    INTEGER  :: nE, nSpecies, iE, iS, iCh, iBin

    Chi      = 0.0_DP
    Sigma    = 0.0_DP
    nE       = Coeff_nE
    nSpecies = Coeff_nS
    IF ( .NOT. ( EmAbECIsoEnabled(1) .OR. EmAbECIsoEnabled(2) &
                 .OR. EmAbECIsoEnabled(3) .OR. EmAbECIsoEnabled(4) ) ) THEN
      Error = 0
      RETURN
    END IF

    IF ( EmAbECIsoEnabled(1) .OR. EmAbECIsoEnabled(4) ) THEN
      CALL ComputeEmAbIsoTables &
        ( D=D, T=T, Ye=Ye, Ym=Ym, EnergyCell=Coeff_EnergyCell, EnergyFraction=Coeff_EnergyFraction, &
          IncludeElectron=EmAbECIsoEnabled(1), IncludeIso=EmAbECIsoEnabled(4), &
          ChiElectron=Scratch_ElectronChi(:,:,iSlot), PhiIso=Scratch_Iso(:,:,:,iSlot), Error=Error, &
          TransportOnly_Option=.TRUE. )
      IF ( Error /= 0 ) RETURN
      IF ( EmAbECIsoEnabled(1) ) THEN
        Chi(1:nE)      = Scratch_ElectronChi(1:nE,1,iSlot)
        Chi(nE+1:2*nE) = Scratch_ElectronChi(1:nE,2,iSlot)
      END IF
    END IF

    IF ( EmAbECIsoEnabled(2) ) THEN
      CALL ComputeMuonEmAb &
        ( D, T, Ye, Ym, kT, T_MeV, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          Scratch_MuonChi(:,:,iSlot), Error )
      IF ( Error /= 0 ) RETURN
      Chi(2*nE+1:3*nE) = Scratch_MuonChi(1:nE,1,iSlot)
      Chi(3*nE+1:4*nE) = Scratch_MuonChi(1:nE,2,iSlot)
    END IF

    IF ( EmAbECIsoEnabled(3) ) THEN
      CALL ComputeNuclearCaptureCoefficients &
        ( iSlot, D, T, Ye, Ym, T_In, Ye_In, TargetValues(1:nE), Scratch_CaptureChi(:,iSlot), Error )
      IF ( Error /= 0 ) RETURN
      Chi(1:nE) = Chi(1:nE) + Scratch_CaptureChi(1:nE,iSlot)
    END IF

    IF ( EmAbECIsoEnabled(4) ) THEN
      DO iS = 1, nSpecies
        iCh = 1 + MOD(iS + 1, 2)
        DO iE = 1, nE
          iBin        = (iS - 1) * nE + iE
          FourPiE2    = 4.0_DP * Pi * Coeff_Energy(iE)**2
          Sigma(iBin) = FourPiE2 * Scratch_Iso(iE,iCh,1,iSlot)
        END DO
      END DO
    END IF

    Error = 0
  END SUBROUTINE ComputeEmAbECIsoCoefficients


  SUBROUTINE ComputeSpectralCoefficients &
    ( iSlot, D, T, Ye, Ym, SpectralEnabled, CollectProcessSources, &
      NumberWeights, TargetValues, Vacancies, StructuralZero, &
      kT, T_MeV, Log10T, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
      Sigma, ScatGain, ScatLoss, PairGain, PairLoss, FlavorGain, FlavorLoss, &
      SigmaByProcess, Error )
    ! Evaluate NNS, NES, Pair, NuPair, Brem, NMS, LFE, LFC, IMD kernels and assemble
    ! structured balanced rates plus diagonal angular opacities directly into Sigma.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, NumberWeights(:), TargetValues(:), Vacancies(:)
    LOGICAL,  INTENT(in)    :: SpectralEnabled(nCollisionProcesses), CollectProcessSources
    LOGICAL,  INTENT(in)    :: StructuralZero(:)
    REAL(DP), INTENT(in)    :: kT, T_MeV, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(inout) :: Sigma(:)
    REAL(DP), INTENT(inout) :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    REAL(DP), INTENT(inout) :: SigmaByProcess(:,:)
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Odds(nMaxStackBins), InvOdds(nMaxStackBins)
    REAL(DP) :: KernelScale, wE2, OddsB, RawLoss, KernelVal, EventRatio
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)
    INTEGER  :: nE, nSpecies, nBins, iE1, iE2, iS, iS1, iS2, iCh, iA, iB, iBin, iPart
    LOGICAL  :: LeptonEnabled(5), InteriorTarget

    nE       = Coeff_nE
    nSpecies = Coeff_nS
    nBins    = nE * nSpecies
    IF ( nBins > nMaxStackBins .OR. SIZE(NumberWeights) /= nBins ) THEN
      Error = 1
      RETURN
    END IF

    ScatGain = 0.0_DP
    ScatLoss = 0.0_DP
    PairGain = 0.0_DP
    PairLoss = 0.0_DP
    IF ( nSpecies >= 4 ) THEN
      FlavorGain = 0.0_DP
      FlavorLoss = 0.0_DP
    END IF
    IF ( .NOT. ANY(SpectralEnabled) ) THEN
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
      Odds(1:nBins)    = TargetValues / Vacancies
      InvOdds(1:nBins) = Vacancies    / TargetValues
    ELSE
      Odds(1:nBins)    = 0.0_DP
      InvOdds(1:nBins) = 0.0_DP
    END IF

    LeptonEnabled(1)   = SpectralEnabled(iProc_NES) .AND. Coeff_GeneralNES
    LeptonEnabled(2:5) = SpectralEnabled(iProc_NMS:iProc_IMD)
    IF ( ANY(LeptonEnabled) ) THEN
      CALL ComputeGeneralLeptonKernels &
        ( iSlot, D, T, Ye, Ym, LeptonEnabled, T_MeV, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 1. NNS (within-species scattering)
    IF ( SpectralEnabled(iProc_NNS) ) THEN
      CALL ComputeNNSKernels &
        ( iSlot, D, T, Ye, Ym, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NNS )
      CALL AssembleScatteringRates &
        ( iScat_NNS, .FALSE., .FALSE., KernelScale, Scratch_Kernel(:,:,:,iSlot), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
          TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), &
          ScatGain, ScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      CALL AddScatteringDiagonal &
        ( iProc_NNS, Scratch_Kernel(:,:,:,iSlot), Coeff_Couplings, KernelScale, &
          Coeff_OpacityWeights, CollectProcessSources, iC_NNS, Sigma, SigmaByProcess )
    END IF

    ! 2. NES (general table/direct or legacy aligned table)
    IF ( SpectralEnabled(iProc_NES) ) THEN
      IF ( Coeff_GeneralNES ) THEN
        CALL AssembleScatteringRates &
          ( iScat_NES, .TRUE., .FALSE., 1.0_DP, Scratch_Scattering(:,:,:,1,iSlot), &
            Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
            TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), &
            ScatGain, ScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      ELSE
        CALL ComputeNESPairNuPairKernels &
          ( iProc_NES, D, T, Ye, Ym, kT, Log10T, &
            HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
            Scratch_Kernel(:,:,:,iSlot), Error )
        IF ( Error /= 0 ) RETURN
        KernelScale = GetCollisionKernelScale( iProc_NES )
        CALL AssembleScatteringRates &
          ( iScat_NES, .FALSE., .TRUE., KernelScale, Scratch_Kernel(:,:,:,iSlot), &
            Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
            TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), &
            ScatGain, ScatLoss, Error )
        IF ( Error /= 0 ) RETURN
        CALL AddScatteringDiagonal &
          ( iProc_NES, Scratch_Kernel(:,:,:,iSlot), Coeff_Couplings, KernelScale, &
            Coeff_OpacityWeights, CollectProcessSources, iC_NES, Sigma, SigmaByProcess )
      END IF
    END IF

    ! 3. NMS (general table/direct)
    IF ( SpectralEnabled(iProc_NMS) ) THEN
      CALL AssembleScatteringRates &
        ( iScat_NMS, .TRUE., .FALSE., 1.0_DP, Scratch_Scattering(:,:,:,2,iSlot), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, Coeff_Energy, T, &
          TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), &
          ScatGain, ScatLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 4. Pair, 5. NuPair, 6. Brem (within-family pair processes)
    IF ( SpectralEnabled(iProc_Pair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_Pair, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          Scratch_Kernel(:,:,:,iSlot), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Pair, .TRUE., GetCollisionKernelScale(iProc_Pair), Scratch_Kernel(:,:,:,iSlot), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, TargetValues, Vacancies, &
          StructuralZero, InteriorTarget, Odds(1:nBins), PairGain, PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    IF ( SpectralEnabled(iProc_NuPair) ) THEN
      CALL ComputeNESPairNuPairKernels &
        ( iProc_NuPair, D, T, Ye, Ym, kT, Log10T, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          Scratch_Kernel(:,:,:,iSlot), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_NuPair, .TRUE., GetCollisionKernelScale(iProc_NuPair), Scratch_Kernel(:,:,:,iSlot), &
          Coeff_NuPairCouplings, NumberWeights, Coeff_OpacityWeights, TargetValues, Vacancies, &
          StructuralZero, InteriorTarget, Odds(1:nBins), PairGain, PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    IF ( SpectralEnabled(iProc_Brem) ) THEN
      Scratch_Kernel(:,:,:,iSlot) = 0.0_DP
      CALL ComputeBremKernel( D, T, Ye, Ym, Log10T, Scratch_Brem(:,:,:,iSlot), &
                              Scratch_Kernel(:,:,1,iSlot), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates &
        ( iPair_Brem, .FALSE., GetCollisionKernelScale(iProc_Brem), Scratch_Kernel(:,:,:,iSlot), &
          Coeff_Couplings, NumberWeights, Coeff_OpacityWeights, TargetValues, Vacancies, &
          StructuralZero, InteriorTarget, Odds(1:nBins), PairGain, PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 7 & 8. LFE and LFC (cross-family flavor exchange/conversion, PreserveGain = .TRUE.)
    IF ( SpectralEnabled(iProc_LFE) ) THEN
      CALL AssembleFlavorTransferRates &
        ( iSlot, iProc_LFE, iFlav_LFE, D, T, Ye, Ym, T_MeV, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          NumberWeights, TargetValues, Vacancies, StructuralZero, InteriorTarget, &
          Odds(1:nBins), InvOdds(1:nBins), FlavorGain, FlavorLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF
    IF ( SpectralEnabled(iProc_LFC) ) THEN
      CALL AssembleFlavorTransferRates &
        ( iSlot, iProc_LFC, iFlav_LFC, D, T, Ye, Ym, T_MeV, &
          HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
          NumberWeights, TargetValues, Vacancies, StructuralZero, InteriorTarget, &
          Odds(1:nBins), InvOdds(1:nBins), FlavorGain, FlavorLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 9. IMD (cross-family pair, PreserveGain = .FALSE.)
    IF ( SpectralEnabled(iProc_IMD) ) THEN
      DO iCh = 1, 2
        iS1 = iCh
        iS2 = 5 - iCh
        DO iE2 = 1, nE
          iB    = (iS2 - 1) * nE + iE2
          wE2   = Coeff_OpacityWeights(iE2)
          OddsB = Odds(iB)
          DO iE1 = 1, nE
            iA        = (iS1 - 1) * nE + iE1
            KernelVal = Scratch_Flavor(iE1,iE2,3-iCh,iFlav_IMD,iSlot)
            IF ( KernelVal < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            RawLoss = KernelVal * (NumberWeights(iA) * wE2)
            Scratch_CanonicalIMD(iE1,iE2,iCh,iSlot) = RawLoss
            EventRatio = Odds(iA) * OddsB
            IF ( InteriorTarget .AND. EventRatio >= TINY(1.0_DP) ) THEN
              FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = RawLoss
              FlavorGain(iE1,iE2,iCh,iFlav_IMD) = RawLoss * EventRatio
            ELSE
              PairZero(1)    = StructuralZero(iA)
              PairZero(2)    = StructuralZero(iB)
              PairTarget(1)  = TargetValues(iA)
              PairTarget(2)  = TargetValues(iB)
              PairVacancy(1) = Vacancies(iA)
              PairVacancy(2) = Vacancies(iB)
              CALL BalanceReactionPair &
                ( .TRUE., .FALSE., PairZero, 0.0_DP, RawLoss, PairTarget, PairVacancy, &
                  FlavorGain(iE1,iE2,iCh,iFlav_IMD), FlavorLoss(iE1,iE2,iCh,iFlav_IMD), Error )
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
        DO iE1 = 1, nE
          iBin = (iS - 1) * nE + iE1
          IF ( CollectProcessSources ) THEN
            IF ( iPart == 1 ) SigmaByProcess(iBin,iC_NES) = Scratch_Diagonal(iE1,iS,iPart,iSlot)
            IF ( iPart == 2 ) SigmaByProcess(iBin,iC_NMS) = Scratch_Diagonal(iE1,iS,iPart,iSlot)
          END IF
          Sigma(iBin) = Sigma(iBin) + Scratch_Diagonal(iE1,iS,iPart,iSlot)
        END DO
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeSpectralCoefficients


  SUBROUTINE AssembleScatteringRates &
    ( iSlot, IsPerSpecies, UseCouplings, KernelScale, Kernel, Couplings, &
      NumberWeights, OpacityWeights, Energy, T, TargetValues, Vacancies, StructuralZero, &
      InteriorTarget, Odds, InvOdds, ScatGain, ScatLoss, Error )
    ! Shared assembly for within-species scattering (NNS, general/legacy NES, NMS).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    LOGICAL,  INTENT(in)    :: IsPerSpecies, UseCouplings, InteriorTarget, StructuralZero(:)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(:,:,:), Couplings(:,:)
    REAL(DP), INTENT(in)    :: NumberWeights(:), OpacityWeights(:), Energy(:), T
    REAL(DP), INTENT(in)    :: TargetValues(:), Vacancies(:), Odds(:), InvOdds(:)
    REAL(DP), INTENT(inout) :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE, nS, iS, iE1, iE2, iA, iB, iComp
    REAL(DP) :: c1, c2, wE2, InvOddsB, K1, K2, RawLoss, RawGain, MicroRatio
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE = SIZE(Energy)
    nS = SIZE(Couplings, 2)
    DO iS = 1, nS
      iComp = 1 + MOD(iS + 1, 2)
      c1    = Couplings(1,iS)
      c2    = Couplings(2,iS)
      DO iE2 = 1, nE - 1
        iB       = (iS - 1) * nE + iE2
        wE2      = OpacityWeights(iE2)
        InvOddsB = InvOdds(iB)
        DO iE1 = iE2 + 1, nE
          iA = (iS - 1) * nE + iE1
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
            ScatLoss(iE1,iE2,iS,iSlot) = RawLoss
            ScatGain(iE1,iE2,iS,iSlot) = RawLoss * (Odds(iA) * InvOddsB)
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
                ScatGain(iE1,iE2,iS,iSlot), ScatLoss(iE1,iE2,iS,iSlot), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssembleScatteringRates


  SUBROUTINE AssemblePairRates &
    ( iSlot, UseCouplings, KernelScale, Kernel, Couplings, NumberWeights, OpacityWeights, &
      TargetValues, Vacancies, StructuralZero, InteriorTarget, Odds, PairGain, PairLoss, Error )
    ! Shared assembly for within-family pair processes (Pair, NuPair, Brem).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    LOGICAL,  INTENT(in)    :: UseCouplings, InteriorTarget, StructuralZero(:)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(:,:,:), Couplings(:,:)
    REAL(DP), INTENT(in)    :: NumberWeights(:), OpacityWeights(:), TargetValues(:), Vacancies(:), Odds(:)
    REAL(DP), INTENT(inout) :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE, nFamilies, iF, iS1, iS2, iE1, iE2, iA, iB, iLo, iHi, k1, k2
    REAL(DP) :: c1, c2, wE2, OddsB, KVal, KVal2, RawLoss, EventRatio
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE        = SIZE(OpacityWeights)
    nFamilies = SIZE(Couplings, 2) / 2
    DO iF = 1, nFamilies
      iS1 = 2 * iF - 1
      iS2 = 2 * iF
      c1  = Couplings(1,iS1)
      c2  = Couplings(2,iS1)
      DO iE2 = 1, nE
        iB    = (iS2 - 1) * nE + iE2
        wE2   = OpacityWeights(iE2)
        OddsB = Odds(iB)
        DO iE1 = 1, nE
          iA  = (iS1 - 1) * nE + iE1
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
            PairLoss(iE1,iE2,iF,iSlot) = RawLoss
            PairGain(iE1,iE2,iF,iSlot) = RawLoss * EventRatio
          ELSE
            PairZero(1)    = StructuralZero(iA)
            PairZero(2)    = StructuralZero(iB)
            PairTarget(1)  = TargetValues(iA)
            PairTarget(2)  = TargetValues(iB)
            PairVacancy(1) = Vacancies(iA)
            PairVacancy(2) = Vacancies(iB)
            CALL BalanceReactionPair &
              ( .TRUE., .FALSE., PairZero, 0.0_DP, RawLoss, PairTarget, PairVacancy, &
                PairGain(iE1,iE2,iF,iSlot), PairLoss(iE1,iE2,iF,iSlot), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssemblePairRates


  SUBROUTINE AssembleFlavorTransferRates &
    ( iSlot, iProc, iFlavSlot, D, T, Ye, Ym, T_MeV, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, &
      NumberWeights, TargetValues, Vacancies, StructuralZero, &
      InteriorTarget, Odds, InvOdds, FlavorGain, FlavorLoss, Error )
    ! Shared assembly for cross-family LFE and LFC flavor transfer (PreserveGain = .TRUE.).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot, iProc, iFlavSlot
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_MeV
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(in)    :: NumberWeights(:), TargetValues(:), Vacancies(:), Odds(:), InvOdds(:)
    LOGICAL,  INTENT(in)    :: StructuralZero(:), InteriorTarget
    REAL(DP), INTENT(inout) :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE, iCh, iS1, iS2, iE1, iE2, iA, iB
    REAL(DP) :: wE2, OddsB, KernelVal, Weight, RawGain, RawLoss, MicroLoss
    REAL(DP) :: PairTarget(2), PairVacancy(2)
    LOGICAL  :: PairZero(2)

    nE = Coeff_nE
    DO iCh = 1, 2
      iS1 = iCh
      iS2 = iCh + 2
      DO iE2 = 1, nE
        iB    = (iS2 - 1) * nE + iE2
        wE2   = Coeff_OpacityWeights(iE2)
        OddsB = Odds(iB)
        DO iE1 = 1, nE
          iA        = (iS1 - 1) * nE + iE1
          KernelVal = Scratch_Flavor(iE2,iE1,iCh,iFlavSlot,iSlot)
          IF ( KernelVal < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          Weight  = NumberWeights(iA) * wE2
          RawGain = KernelVal * Weight
          IF ( InteriorTarget ) THEN
            FlavorGain(iE1,iE2,iCh,iFlavSlot) = RawGain
            FlavorLoss(iE1,iE2,iCh,iFlavSlot) = RawGain * (InvOdds(iA) * OddsB)
          ELSE
            RawLoss = 0.0_DP
            IF ( TargetValues(iA) == 0.0_DP ) THEN
              CALL ComputeReverseFlavorLoss &
                ( iProc, iCh, iE1, iE2, D, T, Ye, Ym, T_MeV, &
                  HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, MicroLoss, Error )
              IF ( Error /= 0 ) RETURN
              RawLoss = MicroLoss * Weight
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
                FlavorGain(iE1,iE2,iCh,iFlavSlot), FlavorLoss(iE1,iE2,iCh,iFlavSlot), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssembleFlavorTransferRates


  SUBROUTINE ComputeReverseFlavorLoss &
    ( iProcess, iChannel, iE1, iE2, D, T, Ye, Ym, T_MeV, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, MicroLoss, Error )
    ! Evaluate microscopic reverse LFE/LFC loss at (iE1, iE2) when TargetValues(iA) == 0.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iProcess, iChannel, iE1, iE2
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_MeV
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(out)   :: MicroLoss
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: iWeakProcess
    REAL(DP) :: NativeKernelScale, TablePhi(nMixedLeptonProcesses,2), DirectPhi(iIMD_Nub_Forward,1)
    LOGICAL  :: WantedTable(nMixedLeptonProcesses), Used(nMixedLeptonProcesses), WantedDirect(iIMD_Nub_Forward)

    MicroLoss = 0.0_DP
    CALL EnsureChemicalPotentials &
      ( D, T, Ye, Ym, .TRUE., .TRUE., .FALSE., &
        HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
    IF ( Error /= 0 ) RETURN

    NativeKernelScale = 1.0_DP / (Centimeter * MeV**3)
    IF ( iProcess == iProc_LFE ) THEN
      iWeakProcess = MERGE( iLFE_Nub_Reverse, iLFE_Nu_Reverse, iChannel == iNuE_Bar )
    ELSE
      iWeakProcess = MERGE( iLFC_Nub_Reverse, iLFC_Nu_Reverse, iChannel == iNuE_Bar )
    END IF

    IF ( Coeff_UseLeptonTables(iProcess - 4) ) THEN
      WantedTable = .FALSE.
      WantedTable(iWeakProcess - iLFE_Nu_Forward + 1) = .TRUE.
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
    ELSE
      WantedDirect = .FALSE.
      WantedDirect(iWeakProcess) = .TRUE.
      CALL CalculateAllPhout( iE1, iE2, Coeff_EnergyMeV(iE1), Coeff_EnergyMeV(iE2), &
                              T_MeV, MuE / MeV, MuM / MeV, &
                              DirectPhi, 1, ProcessMask_Option=WantedDirect )
      MicroLoss = DirectPhi(iWeakProcess, 1) * NativeKernelScale
    END IF

    IF ( .NOT. IsFiniteDP(MicroLoss) .OR. MicroLoss < 0.0_DP ) THEN
      Error = 4
      RETURN
    END IF
    Error = 0
  END SUBROUTINE ComputeReverseFlavorLoss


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
    INTEGER  :: nE, nS, iS, iE, iBin, iComp

    nE = SIZE(OpacityWeights)
    nS = SIZE(Couplings, 2)
    DO iS = 1, nS
      iComp = 1 + MOD(iS + 1, 2)
      DO iE = 1, nE
        iBin = (iS - 1) * nE + iE
        IF ( Process == iProc_NES ) THEN
          DiagVal = ( (Kernel(iE,iE,1) * Couplings(1,iS) + Kernel(iE,iE,2) * Couplings(2,iS)) * KernelScale ) &
                    * OpacityWeights(iE)
        ELSE
          DiagVal = (Kernel(iE,iE,iComp) * KernelScale) * OpacityWeights(iE)
        END IF
        IF ( CollectDiag ) SigmaByProcess(iBin,iColDiag) = DiagVal
        Sigma(iBin) = Sigma(iBin) + DiagVal
      END DO
    END DO
  END SUBROUTINE AddScatteringDiagonal


  SUBROUTINE ComputeGeneralLeptonKernels &
    ( iSlot, D, T, Ye, Ym, Enabled, T_MeV, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
    ! Select table or direct quadrature separately for NES, NMS, LFE, LFC, and IMD.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, T_MeV
    LOGICAL,  INTENT(in)    :: Enabled(5)
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: NativeKernelScale
    INTEGER(INT64) :: ValueFailure
    INTEGER  :: nE, nS, iPart, iS, iE, iCh
    LOGICAL  :: DirectEnabled(5), TableEnabled(5), MixedTableEnabled(3), NeedE, NeedM, ChargedChannel, GridOK

    nE = Coeff_nE
    nS = Coeff_nS
    Scratch_Scattering(:,:,:,:,iSlot) = 0.0_DP
    Scratch_Flavor(:,:,:,:,iSlot)     = 0.0_DP
    Scratch_Diagonal(:,:,:,iSlot)     = 0.0_DP

    TableEnabled  = Enabled .AND. Coeff_UseLeptonTables
    DirectEnabled = Enabled .AND. .NOT. Coeff_UseLeptonTables
    NeedE = Enabled(1) .OR. ANY(Enabled(3:5))
    NeedM = Enabled(2) .OR. ANY(Enabled(3:5))
    CALL EnsureChemicalPotentials &
      ( D, T, Ye, Ym, NeedE, NeedM, .FALSE., &
        HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
    IF ( Error /= 0 ) RETURN

    NativeKernelScale = 1.0_DP / (Centimeter * MeV**3)

    IF ( ANY(DirectEnabled) ) THEN
      CALL CalculateDirectLeptonGrid_L0 &
        ( Coeff_EnergyMeV, nE, nS, T_MeV, MuE / MeV, MuM / MeV, &
          DirectEnabled, NativeKernelScale, &
          Scratch_Scattering(:,:,:,:,iSlot), Scratch_Flavor(:,:,:,:,iSlot) )
    END IF

    DO iPart = 1, 2
      IF ( .NOT. Enabled(iPart) ) CYCLE
      IF ( TableEnabled(iPart) ) THEN
        IF ( iPart == 1 ) THEN
          CALL InterpolateElectronScatteringTable_Point &
            ( T_MeV, MuE / MeV, Scratch_ChargedLepton(:,:,:,iSlot), ValueFailure, &
              MagnitudeScale_Option=NativeKernelScale )
        ELSE
          CALL InterpolateMuonScatteringTable_Point &
            ( T_MeV, MuM / MeV, Scratch_ChargedLepton(:,:,:,iSlot), ValueFailure, &
              NativeKernelScale )
        END IF
        IF ( ValueFailure /= 0_INT64 ) THEN
          Error = 2
          RETURN
        END IF

        DO iS = 1, nS
          ChargedChannel = (iPart == 1 .AND. iS <= 2) .OR. (iPart == 2 .AND. iS >= 3 .AND. iS <= 4)
          IF ( iPart == 2 ) THEN
            iCh = MERGE( iNuE, iNuE_Bar, MOD(iS, 2) == 1 )
            IF ( ChargedChannel ) iCh = iS
          ELSE
            iCh = MERGE( 1, 3, ChargedChannel ) + MERGE( 0, 1, MOD(iS, 2) == 1 )
          END IF
          DO iE = 1, nE
            Scratch_Scattering(1:iE,iE,iS,iPart,iSlot) = Scratch_ChargedLepton(1:iE,iE,iCh,iSlot)
            Scratch_Diagonal(iE,iS,iPart,iSlot)        = Scratch_Scattering(iE,iE,iS,iPart,iSlot) &
                                                         * Coeff_OpacityWeights(iE)
          END DO
        END DO
      ELSE
        DO iS = 1, nS
          DO iE = 1, nE
            Scratch_Diagonal(iE,iS,iPart,iSlot) = Scratch_Scattering(iE,iE,iS,iPart,iSlot) &
                                                  * Coeff_OpacityWeights(iE)
          END DO
        END DO
      END IF
    END DO

    MixedTableEnabled(1) = TableEnabled(3)
    MixedTableEnabled(2) = TableEnabled(4)
    MixedTableEnabled(3) = TableEnabled(5)
    IF ( ANY(MixedTableEnabled) ) THEN
      CALL LookupMixedLeptonKernelGrid &
        ( Coeff_EnergyMeV, T_MeV, MuE / MeV, MuM / MeV, MixedTableEnabled, &
          Scratch_Flavor(:,:,:,:,iSlot), GridOK, MagnitudeScale_Option=NativeKernelScale )
      IF ( .NOT. GridOK ) THEN
        Error = 2
        RETURN
      END IF
    END IF

    Error = 0
  END SUBROUTINE ComputeGeneralLeptonKernels


  SUBROUTINE ComputeMuonEmAb &
    ( D, T, Ye, Ym, kT, T_MeV, HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, ChiMuon, Error )
    ! Evaluate the three method-2 muon charged-current integrals and normalize ChiMuon.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, kT, T_MeV
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    REAL(DP), INTENT(out)   :: ChiMuon(:,:)
    INTEGER,  INTENT(out)   :: Error

    TYPE(AmpCoeffsType) :: Coeffs1, Coeffs23
    REAL(DP) :: MassN, MassP, SelfEnergyN, SelfEnergyP, MuNu, MuM_MeV, MuN_MeV, MuP_MeV
    REAL(DP) :: Absorption(3), RawValue, Argument, Chirality, InvT_MeV, InvkT
    INTEGER  :: nE, iE, iChiral

    ChiMuon = 0.0_DP
    Error   = 1
    IF ( EmAb_Muon_Method /= 2 ) RETURN
    IF ( .NOT. ALLOCATED(MuonCC_QuadratureNodes) .OR. .NOT. ALLOCATED(MuonCC_QuadratureWeights) ) RETURN
    IF ( SIZE(MuonCC_QuadratureNodes) /= nE_Muon_2D .OR. SIZE(MuonCC_QuadratureWeights) /= nE_Muon_2D ) RETURN
    IF ( ANY(MuonCCCorrections < 0) .OR. ANY(MuonCCCorrections > 1) ) RETURN

    CALL EnsureChemicalPotentials &
      ( D, T, Ye, Ym, .FALSE., .TRUE., .TRUE., &
        HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
    IF ( Error /= 0 ) RETURN
    CALL ComputeNeutronEffectiveMass_TABLE( D, T, Ye, Ym, MassN )
    CALL ComputeProtonEffectiveMass_TABLE ( D, T, Ye, Ym, MassP )
    CALL ComputeNeutronSelfEnergy_TABLE   ( D, T, Ye, Ym, SelfEnergyN )
    CALL ComputeProtonSelfEnergy_TABLE    ( D, T, Ye, Ym, SelfEnergyP )

    nE          = Coeff_nE
    MuNu        = MuM - (MuN - MuP)
    MuM_MeV     = MuM / MeV
    MuN_MeV     = MuN / MeV
    MuP_MeV     = MuP / MeV
    MassN       = MassN / MeV
    MassP       = MassP / MeV
    SelfEnergyN = SelfEnergyN / MeV
    SelfEnergyP = SelfEnergyP / MeV
    IF ( T_MeV <= 0.0_DP .OR. MIN(MassN, MassP) <= 0.0_DP ) RETURN
    InvT_MeV    = 1.0_DP / T_MeV
    InvkT       = 1.0_DP / kT

    CALL Calc_AmpCoeffs( MassN, MassP, SelfEnergyN, SelfEnergyP,  1.0_DP, MuonCCCorrections, Coeffs1  )
    CALL Calc_AmpCoeffs( MassP, MassN, SelfEnergyP, SelfEnergyN, -1.0_DP, MuonCCCorrections, Coeffs23 )

    DO iE = 1, nE
      CALL OpacityCC2D_Reactions( IncludeCorrections=MuonCCCorrections, Enu=Coeff_EnergyMeV(iE), &
                                  T=T_MeV, InvT=InvT_MeV, MuL=MuM_MeV, MuN=MuN_MeV, MuP=MuP_MeV, &
                                  MassL=mmu, MassN=MassN, MassP=MassP, UN=SelfEnergyN, UP=SelfEnergyP, &
                                  Coeffs1=Coeffs1, Coeffs23=Coeffs23, nQuad=nE_Muon_2D, &
                                  Nodes=MuonCC_QuadratureNodes, Weights=MuonCC_QuadratureWeights, &
                                  Absorption=Absorption, Error=Error )
      IF ( Error /= 0 ) RETURN
      DO iChiral = 1, 2
        Chirality = MERGE( 1.0_DP, -1.0_DP, iChiral == 1 )
        RawValue  = MERGE( Absorption(1), Absorption(2) + Absorption(3), iChiral == 1 )
        Argument  = (Chirality * MuNu - Coeff_Energy(iE)) * InvkT
        IF ( .NOT. FermiScalingInRange( RawValue, Argument ) ) THEN
          Error = 4
          RETURN
        END IF
        ChiMuon(iE,iChiral) = DivideByFermiDirac( RawValue, Argument ) / Centimeter
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeMuonEmAb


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
    ( iSlot, D, T, Ye, Ym, Log10T, &
      HaveMuE, HaveMuM, HaveMuNP, MuE, MuM, MuN, MuP, MuonZeroCap, Error )
    ! Assemble neutron and proton NNS kernels with weak-magnetism and many-body corrections.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    REAL(DP), INTENT(in)    :: D, T, Ye, Ym, Log10T
    LOGICAL,  INTENT(inout) :: HaveMuE, HaveMuM, HaveMuNP
    REAL(DP), INTENT(inout) :: MuE, MuM, MuN, MuP, MuonZeroCap
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: Coordinate(2), Response, WM1, WM2, Val
    INTEGER  :: nE, iNucleon, iE1, iE2, TableComp

    nE = Coeff_nE
    Scratch_Kernel(:,:,:,iSlot) = 0.0_DP
    IF ( Coeff_NNSWeakMagnetism ) THEN
      IF ( .NOT. ALLOCATED(NNS_Xi_Nu_N) .OR. .NOT. ALLOCATED(NNS_Xi_Nu_P) &
           .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_N) .OR. .NOT. ALLOCATED(NNS_Xi_NuBar_P) ) THEN
        Error = 1
        RETURN
      END IF
      IF ( MIN(SIZE(NNS_Xi_Nu_N), SIZE(NNS_Xi_Nu_P), SIZE(NNS_Xi_NuBar_N), SIZE(NNS_Xi_NuBar_P)) < nE ) THEN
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
                                        T / MeV, Ye, Response )
    END IF

    Coordinate(1) = Log10T
    DO iNucleon = 1, 2
      TableComp     = MERGE( iNeutron_NNS, iProton_NNS, iNucleon == 1 )
      Coordinate(2) = MERGE( MuN, MuP, iNucleon == 1 ) / MeV
      CALL ComputeAlignedOpacityTable( Process=1, Component=TableComp, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=Scratch_NNSKernel(:,:,iSlot), Error=Error )
      IF ( Error /= 0 ) RETURN

      DO iE2 = 1, nE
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
          Val = Response * Scratch_NNSKernel(iE1,iE2,iSlot)
          Scratch_Kernel(iE1,iE2,1,iSlot) = Scratch_Kernel(iE1,iE2,1,iSlot) + WM1 * Val
          Scratch_Kernel(iE1,iE2,2,iSlot) = Scratch_Kernel(iE1,iE2,2,iSlot) + WM2 * Val
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeNNSKernels


  SUBROUTINE ComputeNuclearCaptureCoefficients &
    ( iSlot, D, T, Ye, Ym, T_In, Ye_In, TargetValues, Chi, Error )
    ! Evaluate nuclear EC spectrum and balance emission against TargetValues(1:nE).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iSlot
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym, T_In, Ye_In, TargetValues(:)
    REAL(DP), INTENT(out) :: Chi(:)
    INTEGER,  INTENT(out) :: Error

    REAL(DP), PARAMETER :: Normalization = AvogadroConstantMKS * 2.0_DP * (Pi * SpeedOfLightCGS)**2 * hbarMeVs**3 / Centimeter
    REAL(DP) :: Xh, Ah, CaptureRate, Factors(6), NodeValues(nMaxStackBins)
    INTEGER  :: nE, iE

    Chi = 0.0_DP
    nE  = Coeff_nE
    IF ( nE > nMaxStackBins ) THEN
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
        FineValues=Scratch_CaptureFine(:,iSlot), NodeValues=NodeValues(1:nE), &
        CaptureRate=CaptureRate, Error=Error )
    IF ( Error /= 0 ) RETURN

    Factors(1) = D / (Gram / Centimeter**3)
    Factors(2) = Xh
    Factors(3) = 1.0_DP / Ah
    Factors(4) = CaptureRate
    Factors(5) = 0.0_DP
    Factors(6) = Normalization
    DO iE = 1, nE
      Factors(5) = NodeValues(iE)
      IF ( Factors(5) == 0.0_DP ) CYCLE
      CALL BalanceEmissionCoefficient( Factors, TargetValues(iE), .FALSE., Chi(iE), Error )
      IF ( Error /= 0 ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeNuclearCaptureCoefficients


  SUBROUTINE BoundMuonCollisionCoefficients &
    ( nE, nSpecies, ElectronChemPot, MuonChemPot, ThermalEnergy, &
      TargetValues, Vacancies, LogFermiDirac, LogFermiDiracVacancy, &
      CanonicalIMD, HaveIMD, Chi, FlavorGain, FlavorLoss, Error )
    ! Apply bounded muon normalization (C) to muon EmAb and IMD while preserving exact
    ! discrete detailed balance against TargetValues.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE, nSpecies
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
    INTEGER  :: iBin, iSpecies, iCh, iS1, iS2, iE1, iE2, FirstBin, SecondBin

    IF ( ThermalEnergy <= 0.0_DP .OR. nE * nSpecies > nMaxStackBins ) THEN
      Error = 1
      RETURN
    END IF

    Error      = 4
    LogMaxDP   = LOG(HUGE(1.0_DP))
    InvThermal = 1.0_DP / ThermalEnergy

    DO iSpecies = 3, MIN(4, nSpecies)
      DO iE1 = 1, nE
        iBin = (iSpecies - 1) * nE + iE1
        IF ( Chi(iBin) == 0.0_DP ) CYCLE
        IF ( TargetValues(iBin) < 0.0_DP .OR. Vacancies(iBin) <= 0.0_DP ) RETURN
        LogChi             = LOG(Chi(iBin))
        LogAbsorptionBound = LogChi + LogFermiDiracVacancy(iBin) - LOG(Vacancies(iBin))
        IF ( TargetValues(iBin) > 0.0_DP ) THEN
          LogEmissionBound = LogChi + LogFermiDirac(iBin) - LOG(TargetValues(iBin))
          Chi(iBin)        = EXP( MIN(LogEmissionBound, LogAbsorptionBound) )
        ELSE
          Chi(iBin)        = EXP( LogAbsorptionBound )
        END IF
      END DO
    END DO

    IF ( HaveIMD ) THEN
      LogOdds   = 0.0_DP
      OddsBin   = 0.0_DP
      ValidOdds = .FALSE.
      DO iBin = 1, MIN(4, nSpecies) * nE
        IF ( TargetValues(iBin) < 0.0_DP .OR. Vacancies(iBin) <= 0.0_DP ) RETURN
        IF ( TargetValues(iBin) > 0.0_DP ) THEN
          OddsBin(iBin)   = TargetValues(iBin) / Vacancies(iBin)
          LogOdds(iBin)   = LOG(TargetValues(iBin)) - LOG(Vacancies(iBin))
          ValidOdds(iBin) = .TRUE.
        END IF
      END DO

      DO iCh = 1, 2
        iS1          = iCh
        iS2          = 5 - iCh
        ChemicalDiff = ElectronChemPot - MuonChemPot
        IF ( iCh == 2 ) ChemicalDiff = -ChemicalDiff
        DO iE2 = 1, nE
          SecondBin = (iS2 - 1) * nE + iE2
          DO iE1 = 1, nE
            FirstBin = (iS1 - 1) * nE + iE1
            RawLoss  = CanonicalIMD(iE1,iE2,iCh)
            IF ( RawLoss == 0.0_DP ) CYCLE
            IF ( RawLoss < 0.0_DP ) RETURN
            IF ( .NOT. (ValidOdds(FirstBin) .AND. ValidOdds(SecondBin)) ) THEN
              FlavorGain(iE1,iE2,iCh,iFlav_IMD) = 0.0_DP
              FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = RawLoss
              CYCLE
            END IF
            LogPhysicalRatio = (ChemicalDiff - Coeff_Energy(iE1) - Coeff_Energy(iE2)) * InvThermal
            LogDiscreteRatio = LogOdds(FirstBin) + LogOdds(SecondBin)
            IF ( LogPhysicalRatio >= LogDiscreteRatio ) THEN
              GainCandidate = ( RawLoss * OddsBin(FirstBin) ) * OddsBin(SecondBin)
              IF ( GainCandidate > 0.0_DP .AND. IsFiniteDP(GainCandidate) ) THEN
                FlavorGain(iE1,iE2,iCh,iFlav_IMD) = GainCandidate
                FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = RawLoss
                CYCLE
              END IF
            END IF
            LogLoss          = LOG(RawLoss)
            LogGain          = LogLoss + LogPhysicalRatio
            SelectedLogLoss  = MIN( LogLoss, LogGain - LogDiscreteRatio )
            SelectedLogGain  = SelectedLogLoss + LogDiscreteRatio
            IF ( MAX(SelectedLogGain, SelectedLogLoss) > LogMaxDP ) RETURN
            FlavorGain(iE1,iE2,iCh,iFlav_IMD) = EXP(SelectedLogGain)
            FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = EXP(SelectedLogLoss)
          END DO
        END DO
      END DO
    END IF

    Error = 0
  END SUBROUTINE BoundMuonCollisionCoefficients

END MODULE TwoMoment_CollisionCoefficientsModule
