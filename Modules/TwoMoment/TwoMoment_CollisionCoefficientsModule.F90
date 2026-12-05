MODULE TwoMoment_CollisionCoefficientsModule

  ! Balanced-solver opacity and equilibrium coefficient adapter (design sec:processmap,
  ! sec:couplednative, sec:normalizationpilot). Evaluates value-only limited Fermi-Dirac
  ! equilibrium targets and structured collision rates (Chi, Sigma, ScatGain/Loss,
  ! PairGain/Loss, FlavorGain/Loss) using existing WeakLib and Thornado EOS/opacity
  ! routines with standard Thornado fluid arguments (D, T, Ye, Ym, V).

  USE KindModule, ONLY: &
    DP, Pi
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE ArrayUtilitiesModule, ONLY: IsFiniteDP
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
    ComputeTemperatureFromSpecificInternalEnergy_TABLE, &
    Eos_MinD, Min_D, Max_D, Min_T, Max_T, Min_Y, Max_Y
  USE OpacityModule_TABLE, ONLY: &
    NuclearCaptureWorkspaceType, ComputeNuclearCaptureSpectrum, &
    FermiDirac_Scalar, DivideByFermiDirac, FermiScalingInRange, &
    GetCollisionKernelScale, ComputeEmAbIsoTables, &
    InitializeNuclearCaptureWorkspace, FinalizeNuclearCaptureWorkspace, &
    NuclearCaptureArenaSize, BindNuclearCaptureWorkspace, &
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
    CollisionPointType, CollisionRatesType, CollisionStageType, &
    CollisionRequestType, CollisionEvaluationType, CollisionStatusType, &
    iC_Iso, iC_NNS, iC_NES, iC_NMS, &
    iProc_NNS, iProc_NES, iProc_Pair, iProc_NuPair, iProc_Brem, iProc_NMS, &
    iProc_LFE, iProc_LFC, iProc_IMD, nCollisionProcesses, &
    iScat_NNS, iScat_NES, iScat_NMS, &
    iPair_Pair, iPair_NuPair, iPair_Brem, &
    iFlav_LFE, iFlav_LFC, iFlav_IMD
  USE NeutrinoLeptonInteractionsModule, ONLY: &
    iLFE_Nu_Forward, iLFE_Nu_Reverse, iLFE_Nub_Forward, iLFE_Nub_Reverse, &
    iLFC_Nu_Forward, iLFC_Nu_Reverse, iLFC_Nub_Forward, iLFC_Nub_Reverse, &
    iIMD_Nu_Forward, iIMD_Nub_Forward

  IMPLICIT NONE
  PRIVATE

  INTEGER, PARAMETER :: nMixedLeptonProcesses = iIMD_Nub_Forward - iLFE_Nu_Forward + 1

  ! Per-evaluation local EOS cache populated lazily at most once per EvaluateCoefficients
  ! call so chemical potentials (MuE, MuM, MuN, MuP) are interpolated once instead of
  ! repeatedly across equilibrium and each opacity provider.
  TYPE :: EOSCacheType
    LOGICAL  :: HaveMuE = .FALSE., HaveMuM = .FALSE., HaveMuNP = .FALSE.
    REAL(DP) :: MuE = 0.0_DP, MuM = 0.0_DP, MuN = 0.0_DP, MuP = 0.0_DP
    REAL(DP) :: MuonZeroCapacity = 0.0_DP
    REAL(DP) :: kT = 0.0_DP, T_MeV = 0.0_DP, Log10T = 0.0_DP
  END TYPE EOSCacheType

  ! Flat stage-frozen configuration and reusable opacity scratch for one spatial node.
  ! EmAbECIsoEnabled order: (1) electron EmAb, (2) muon EmAb, (3) nuclear EC, (4) Iso.
  ! SpectralEnabled order: NNS, NES, Pair, NuPair, Brem, NMS, LFE, LFC, IMD.
  ! UseLeptonTables order: (1) NES, (2) NMS, (3) LFE, (4) LFC, (5) IMD.
  TYPE, PUBLIC :: CollisionRateWorkspaceType
    LOGICAL :: OwnsStorage = .FALSE.
    INTEGER :: nEnergy = 0, nSpecies = 0
    LOGICAL :: EmAbECIsoEnabled(4) = .FALSE.
    LOGICAL :: SpectralEnabled(nCollisionProcesses) = .FALSE.
    LOGICAL :: GeneralNES = .FALSE.
    LOGICAL :: UseLeptonTables(5) = .FALSE.
    LOGICAL :: NNSWeakMagnetism = .FALSE., NNSManyBody = .FALSE.
    INTEGER,  POINTER, CONTIGUOUS :: EnergyCell(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Energy(:) => NULL(), EnergyMeV(:) => NULL(), EnergyFraction(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: ElementWidthsMeV(:) => NULL(), NodeWeights(:) => NULL(), OpacityWeights(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Couplings(:,:) => NULL(), NuPairCouplings(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: ElectronChi(:,:) => NULL(), Iso(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: MuonChi(:,:) => NULL(), CaptureChi(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Kernel(:,:,:) => NULL(), NNSKernel(:,:) => NULL(), BremScratch(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: ChargedLeptonTable(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Scattering(:,:,:,:) => NULL(), Flavor(:,:,:,:) => NULL(), Diagonal(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: CanonicalIMD(:,:,:) => NULL()
    TYPE(NuclearCaptureWorkspaceType) :: Capture
  END TYPE CollisionRateWorkspaceType

  PUBLIC :: EvaluateCoefficients, InitializeCollisionRateWorkspace, FinalizeCollisionRateWorkspace
  PUBLIC :: CollisionRateArenaSizes, BindCollisionRateWorkspace

CONTAINS



  SUBROUTINE InitializeCollisionRateWorkspace &
    ( nSpecies, Energy, OpacityWeights, Couplings, NuPairCouplings, &
      SpectralEnabled, GeneralNES, UseLeptonTables, NNSWeakMagnetism, NNSManyBody, &
      EnergyCell, EnergyFraction, ElementWidthsMeV, NodeWeights, EmAbECIsoEnabled, &
      Workspace, Error )
    ! Allocate reusable opacity scratch for the fixed process masks and energy grid.
    INTEGER,  INTENT(in)    :: nSpecies, EnergyCell(:)
    REAL(DP), INTENT(in)    :: Energy(:), OpacityWeights(:), Couplings(:,:), NuPairCouplings(:,:)
    REAL(DP), INTENT(in)    :: EnergyFraction(:), ElementWidthsMeV(:), NodeWeights(:)
    LOGICAL,  INTENT(in)    :: SpectralEnabled(nCollisionProcesses), GeneralNES, UseLeptonTables(5)
    LOGICAL,  INTENT(in)    :: NNSWeakMagnetism, NNSManyBody, EmAbECIsoEnabled(4)
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace
    INTEGER,  INTENT(out)   :: Error

    INTEGER :: nE, nElem, iStat
    LOGICAL :: LeptonEnabled(5), NeedStandardKernels

    Error = 1
    nE    = SIZE(Energy)
    nElem = SIZE(ElementWidthsMeV)
    IF ( nE < 1 .OR. SIZE(OpacityWeights) /= nE ) RETURN
    IF ( nSpecies < 2 .OR. nSpecies > 6 .OR. MOD(nSpecies,2) /= 0 ) RETURN
    IF ( EmAbECIsoEnabled(2) .AND. nSpecies < 4 ) RETURN
    IF ( ANY(SpectralEnabled(iProc_LFE:iProc_IMD)) .AND. nSpecies < 4 ) RETURN
    IF ( SIZE(EnergyCell) /= nE .OR. SIZE(EnergyFraction) /= nE ) RETURN
    IF ( ANY(SHAPE(Couplings) /= [2,nSpecies]) .OR. ANY(SHAPE(NuPairCouplings) /= [2,nSpecies]) ) RETURN
    IF ( .NOT. ALL(IsFiniteDP(Energy)) .OR. ANY(Energy <= 0.0_DP) ) RETURN
    IF ( ANY(OpacityWeights <= 0.0_DP) .OR. ANY(Couplings < 0.0_DP) .OR. ANY(NuPairCouplings < 0.0_DP) ) RETURN
    IF ( ANY(EmAbECIsoEnabled([1,4])) ) THEN
      IF ( ANY(EnergyCell < 1) .OR. ANY(EnergyFraction < 0.0_DP) .OR. ANY(EnergyFraction > 1.0_DP) ) RETURN
    END IF
    IF ( EmAbECIsoEnabled(3) ) THEN
      IF ( nElem < 1 .OR. SIZE(NodeWeights) < 1 .OR. nE /= nElem * SIZE(NodeWeights) ) RETURN
      IF ( ANY(ElementWidthsMeV <= 0.0_DP) .OR. ANY(NodeWeights <= 0.0_DP) ) RETURN
    END IF
    IF ( SpectralEnabled(iProc_NES) .AND. UseLeptonTables(1) .AND. .NOT. GeneralNES ) RETURN

    CALL FinalizeCollisionRateWorkspace( Workspace )
    Workspace%nEnergy          = nE
    Workspace%nSpecies         = nSpecies
    Workspace%EmAbECIsoEnabled = EmAbECIsoEnabled
    Workspace%SpectralEnabled  = SpectralEnabled
    Workspace%GeneralNES       = GeneralNES
    LeptonEnabled              = [SpectralEnabled(iProc_NES) .AND. GeneralNES, SpectralEnabled(iProc_NMS:iProc_IMD)]
    Workspace%UseLeptonTables  = UseLeptonTables .AND. LeptonEnabled
    Workspace%NNSWeakMagnetism = NNSWeakMagnetism
    Workspace%NNSManyBody      = NNSManyBody

    Error = 5
    ALLOCATE( Workspace%Energy(nE), Workspace%EnergyMeV(nE), Workspace%OpacityWeights(nE), &
              Workspace%Couplings(2,nSpecies), Workspace%NuPairCouplings(2,nSpecies), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      CALL FinalizeCollisionRateWorkspace( Workspace )
      RETURN
    END IF
    Workspace%Energy          = Energy
    Workspace%EnergyMeV       = Energy / MeV
    Workspace%OpacityWeights  = OpacityWeights
    Workspace%Couplings       = Couplings
    Workspace%NuPairCouplings = NuPairCouplings

    IF ( ANY(EmAbECIsoEnabled([1,4])) ) THEN
      ALLOCATE( Workspace%EnergyCell(nE), Workspace%EnergyFraction(nE), &
                Workspace%ElectronChi(nE,2), Workspace%Iso(nE,2,2), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
      Workspace%EnergyCell     = EnergyCell
      Workspace%EnergyFraction = EnergyFraction
    END IF

    IF ( EmAbECIsoEnabled(2) ) THEN
      ALLOCATE( Workspace%MuonChi(nE,2), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
    END IF

    IF ( EmAbECIsoEnabled(3) ) THEN
      ALLOCATE( Workspace%ElementWidthsMeV(nElem), Workspace%NodeWeights(SIZE(NodeWeights)), &
                Workspace%CaptureChi(nE), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
      Workspace%ElementWidthsMeV = ElementWidthsMeV
      Workspace%NodeWeights      = NodeWeights
      CALL InitializeNuclearCaptureWorkspace( nE, nElem, Workspace%Capture, Error )
      IF ( Error /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
      Error = 5
    END IF

    NeedStandardKernels = SpectralEnabled(iProc_NNS) &
      .OR. (SpectralEnabled(iProc_NES) .AND. .NOT. GeneralNES) &
      .OR. ANY(SpectralEnabled(iProc_Pair:iProc_Brem))
    IF ( NeedStandardKernels ) THEN
      ALLOCATE( Workspace%Kernel(nE,nE,2), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
    END IF
    IF ( SpectralEnabled(iProc_NNS) ) THEN
      ALLOCATE( Workspace%NNSKernel(nE,nE), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
    END IF
    IF ( SpectralEnabled(iProc_Brem) ) THEN
      ALLOCATE( Workspace%BremScratch(nE,nE,1), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
    END IF
    IF ( ANY(LeptonEnabled) ) THEN
      ALLOCATE( Workspace%Scattering(nE,nE,nSpecies,2), Workspace%Flavor(nE,nE,2,3), &
                Workspace%Diagonal(nE,nSpecies,2), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
      IF ( ANY(Workspace%UseLeptonTables(1:2)) ) THEN
        ALLOCATE( Workspace%ChargedLeptonTable(nE,nE,4), STAT=iStat )
        IF ( iStat /= 0 ) THEN
          CALL FinalizeCollisionRateWorkspace( Workspace )
          RETURN
        END IF
      END IF
    END IF
    IF ( SpectralEnabled(iProc_IMD) ) THEN
      ALLOCATE( Workspace%CanonicalIMD(nE,nE,2), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRateWorkspace( Workspace )
        RETURN
      END IF
      Workspace%CanonicalIMD = 0.0_DP
    END IF

    Workspace%OwnsStorage = .TRUE.
    Error = 0
  END SUBROUTINE InitializeCollisionRateWorkspace


  PURE SUBROUTINE CollisionRateArenaSizes( nE, nSpecies, nElem, nNodeW, nReal, nInt )
    ! Worst-case contiguous arena counts for one point's CollisionRateWorkspaceType
    ! (all process buffers pre-sized for GPU flat-arena binding).
    INTEGER, INTENT(in)  :: nE, nSpecies, nElem, nNodeW
    INTEGER, INTENT(out) :: nReal, nInt
    nInt  = nE
    nReal = 3 * nE + 4 * nSpecies &
          + nE + 2 * nE + 4 * nE + 2 * nE &
          + nElem + nNodeW + nE + NuclearCaptureArenaSize( nE, nElem ) &
          + 2 * nE * nE + nE * nE + nE * nE &
          + 2 * nE * nE * nSpecies + 6 * nE * nE + 2 * nE * nSpecies &
          + 4 * nE * nE + 2 * nE * nE
  END SUBROUTINE CollisionRateArenaSizes


  SUBROUTINE BindCollisionRateWorkspace &
    ( nE, nSpecies, nElem, nNodeW, Energy, OpacityWeights, Couplings, NuPairCouplings, &
      SpectralEnabled, GeneralNES, UseLeptonTables, NNSWeakMagnetism, NNSManyBody, &
      EnergyCell, EnergyFraction, ElementWidthsMeV, NodeWeights, EmAbECIsoEnabled, &
      RealArena, RealPos, IntArena, IntPos, Workspace )
    ! Bind all array pointers of Workspace into caller-owned flat arenas on GPU/CPU
    ! (zero dynamic allocations; OwnsStorage = .FALSE.).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: nE, nSpecies, nElem, nNodeW
    REAL(DP), INTENT(in), TARGET :: Energy(nE), OpacityWeights(nE), Couplings(2,nSpecies), NuPairCouplings(2,nSpecies)
    REAL(DP), INTENT(in), TARGET :: EnergyFraction(nE), ElementWidthsMeV(nElem), NodeWeights(nNodeW)
    INTEGER,  INTENT(in), TARGET :: EnergyCell(nE)
    LOGICAL,  INTENT(in)    :: SpectralEnabled(nCollisionProcesses), GeneralNES, UseLeptonTables(5)
    LOGICAL,  INTENT(in)    :: NNSWeakMagnetism, NNSManyBody, EmAbECIsoEnabled(4)
    REAL(DP), INTENT(inout), TARGET :: RealArena(:)
    INTEGER,  INTENT(inout) :: RealPos
    INTEGER,  INTENT(inout), TARGET :: IntArena(:)
    INTEGER,  INTENT(inout) :: IntPos
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace

    LOGICAL :: LeptonEnabled(5)
    INTEGER :: nSz, i

    Workspace%OwnsStorage      = .FALSE.
    Workspace%nEnergy          = nE
    Workspace%nSpecies         = nSpecies
    Workspace%EmAbECIsoEnabled = EmAbECIsoEnabled
    Workspace%SpectralEnabled  = SpectralEnabled
    Workspace%GeneralNES       = GeneralNES
    LeptonEnabled              = [ SpectralEnabled(iProc_NES) .AND. GeneralNES, SpectralEnabled(iProc_NMS:iProc_IMD) ]
    Workspace%UseLeptonTables  = UseLeptonTables .AND. LeptonEnabled
    Workspace%NNSWeakMagnetism = NNSWeakMagnetism
    Workspace%NNSManyBody      = NNSManyBody

    Workspace%EnergyCell(1:nE) => IntArena(IntPos : IntPos + nE - 1)
    IntPos = IntPos + nE
    Workspace%EnergyCell(:) = EnergyCell(:)

    Workspace%Energy(1:nE) => RealArena(RealPos : RealPos + nE - 1)
    RealPos = RealPos + nE
    Workspace%EnergyMeV(1:nE) => RealArena(RealPos : RealPos + nE - 1)
    RealPos = RealPos + nE
    Workspace%OpacityWeights(1:nE) => RealArena(RealPos : RealPos + nE - 1)
    RealPos = RealPos + nE
    DO i = 1, nE
      Workspace%Energy(i)         = Energy(i)
      Workspace%EnergyMeV(i)      = Energy(i) / MeV
      Workspace%OpacityWeights(i) = OpacityWeights(i)
    END DO

    nSz = 2 * nSpecies
    Workspace%Couplings(1:2,1:nSpecies) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    Workspace%NuPairCouplings(1:2,1:nSpecies) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    Workspace%Couplings(:,:)       = Couplings(:,:)
    Workspace%NuPairCouplings(:,:) = NuPairCouplings(:,:)

    Workspace%EnergyFraction(1:nE) => RealArena(RealPos : RealPos + nE - 1)
    RealPos = RealPos + nE
    Workspace%EnergyFraction(:) = EnergyFraction(:)
    Workspace%ElectronChi(1:nE,1:2) => RealArena(RealPos : RealPos + 2*nE - 1)
    RealPos = RealPos + 2 * nE
    Workspace%Iso(1:nE,1:2,1:2) => RealArena(RealPos : RealPos + 4*nE - 1)
    RealPos = RealPos + 4 * nE
    Workspace%MuonChi(1:nE,1:2) => RealArena(RealPos : RealPos + 2*nE - 1)
    RealPos = RealPos + 2 * nE

    Workspace%ElementWidthsMeV(1:nElem) => RealArena(RealPos : RealPos + nElem - 1)
    RealPos = RealPos + nElem
    Workspace%ElementWidthsMeV(:) = ElementWidthsMeV(:)
    Workspace%NodeWeights(1:nNodeW) => RealArena(RealPos : RealPos + nNodeW - 1)
    RealPos = RealPos + nNodeW
    Workspace%NodeWeights(:) = NodeWeights(:)
    Workspace%CaptureChi(1:nE) => RealArena(RealPos : RealPos + nE - 1)
    RealPos = RealPos + nE
    CALL BindNuclearCaptureWorkspace( nE, nElem, RealArena, RealPos, Workspace%Capture )

    nSz = 2 * nE * nE
    Workspace%Kernel(1:nE,1:nE,1:2) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    nSz = nE * nE
    Workspace%NNSKernel(1:nE,1:nE) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    Workspace%BremScratch(1:nE,1:nE,1:1) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz

    nSz = 2 * nE * nE * nSpecies
    Workspace%Scattering(1:nE,1:nE,1:nSpecies,1:2) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    nSz = 6 * nE * nE
    Workspace%Flavor(1:nE,1:nE,1:2,1:3) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    nSz = 2 * nE * nSpecies
    Workspace%Diagonal(1:nE,1:nSpecies,1:2) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    nSz = 4 * nE * nE
    Workspace%ChargedLeptonTable(1:nE,1:nE,1:4) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    nSz = 2 * nE * nE
    Workspace%CanonicalIMD(1:nE,1:nE,1:2) => RealArena(RealPos : RealPos + nSz - 1)
    RealPos = RealPos + nSz
    Workspace%CanonicalIMD(:,:,:) = 0.0_DP
  END SUBROUTINE BindCollisionRateWorkspace


  SUBROUTINE FinalizeCollisionRateWorkspace( Workspace )
    ! Release all workspace-owned scratch; global EOS and opacity tables are unchanged.
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace

    CALL FinalizeNuclearCaptureWorkspace( Workspace%Capture )
    IF ( Workspace%OwnsStorage ) THEN
      IF ( ASSOCIATED(Workspace%Energy)             ) DEALLOCATE( Workspace%Energy )
      IF ( ASSOCIATED(Workspace%EnergyMeV)          ) DEALLOCATE( Workspace%EnergyMeV )
      IF ( ASSOCIATED(Workspace%EnergyCell)         ) DEALLOCATE( Workspace%EnergyCell )
      IF ( ASSOCIATED(Workspace%EnergyFraction)     ) DEALLOCATE( Workspace%EnergyFraction )
      IF ( ASSOCIATED(Workspace%ElementWidthsMeV)   ) DEALLOCATE( Workspace%ElementWidthsMeV )
      IF ( ASSOCIATED(Workspace%NodeWeights)        ) DEALLOCATE( Workspace%NodeWeights )
      IF ( ASSOCIATED(Workspace%OpacityWeights)     ) DEALLOCATE( Workspace%OpacityWeights )
      IF ( ASSOCIATED(Workspace%Couplings)          ) DEALLOCATE( Workspace%Couplings )
      IF ( ASSOCIATED(Workspace%NuPairCouplings)    ) DEALLOCATE( Workspace%NuPairCouplings )
      IF ( ASSOCIATED(Workspace%ElectronChi)        ) DEALLOCATE( Workspace%ElectronChi )
      IF ( ASSOCIATED(Workspace%Iso)                ) DEALLOCATE( Workspace%Iso )
      IF ( ASSOCIATED(Workspace%MuonChi)            ) DEALLOCATE( Workspace%MuonChi )
      IF ( ASSOCIATED(Workspace%CaptureChi)         ) DEALLOCATE( Workspace%CaptureChi )
      IF ( ASSOCIATED(Workspace%Kernel)             ) DEALLOCATE( Workspace%Kernel )
      IF ( ASSOCIATED(Workspace%NNSKernel)          ) DEALLOCATE( Workspace%NNSKernel )
      IF ( ASSOCIATED(Workspace%BremScratch)        ) DEALLOCATE( Workspace%BremScratch )
      IF ( ASSOCIATED(Workspace%ChargedLeptonTable) ) DEALLOCATE( Workspace%ChargedLeptonTable )
      IF ( ASSOCIATED(Workspace%Scattering)         ) DEALLOCATE( Workspace%Scattering )
      IF ( ASSOCIATED(Workspace%Flavor)             ) DEALLOCATE( Workspace%Flavor )
      IF ( ASSOCIATED(Workspace%Diagonal)           ) DEALLOCATE( Workspace%Diagonal )
      IF ( ASSOCIATED(Workspace%CanonicalIMD)       ) DEALLOCATE( Workspace%CanonicalIMD )
    END IF
    NULLIFY( Workspace%Energy, Workspace%EnergyMeV, Workspace%EnergyCell, Workspace%EnergyFraction, &
             Workspace%ElementWidthsMeV, Workspace%NodeWeights, Workspace%OpacityWeights, &
             Workspace%Couplings, Workspace%NuPairCouplings, Workspace%ElectronChi, Workspace%Iso, &
             Workspace%MuonChi, Workspace%CaptureChi, Workspace%Kernel, Workspace%NNSKernel, &
             Workspace%BremScratch, Workspace%ChargedLeptonTable, Workspace%Scattering, &
             Workspace%Flavor, Workspace%Diagonal, Workspace%CanonicalIMD )
    Workspace%OwnsStorage      = .FALSE.
    Workspace%nEnergy          = 0
    Workspace%nSpecies         = 0
    Workspace%EmAbECIsoEnabled = .FALSE.
    Workspace%SpectralEnabled  = .FALSE.
    Workspace%UseLeptonTables  = .FALSE.
    Workspace%GeneralNES       = .FALSE.
  END SUBROUTINE FinalizeCollisionRateWorkspace


  SUBROUTINE EnsureChemicalPotentials( D, T, Ye, Ym, NeedE, NeedM, NeedNP, EOSCache, Error )
    ! Lazily interpolate required EOS chemical potentials at most once per evaluation.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),           INTENT(in)    :: D, T, Ye, Ym
    LOGICAL,            INTENT(in)    :: NeedE, NeedM, NeedNP
    TYPE(EOSCacheType), INTENT(inout) :: EOSCache
    INTEGER,            INTENT(out)   :: Error

    Error = 0
    IF ( NeedNP .AND. .NOT. EOSCache%HaveMuNP ) THEN
      CALL ComputeProtonChemicalPotential_TABLE( D, T, Ye, Ym, EOSCache%MuP )
      CALL ComputeNeutronChemicalPotential_TABLE( D, T, Ye, Ym, EOSCache%MuN )
      EOSCache%HaveMuNP = .TRUE.
    END IF
    IF ( NeedE .AND. .NOT. EOSCache%HaveMuE ) THEN
      CALL ComputeElectronChemicalPotential_TABLE( D, T, Ye, Ym, EOSCache%MuE, Error_Option=Error )
      IF ( Error /= 0 ) RETURN
      EOSCache%HaveMuE = .TRUE.
    END IF
    IF ( NeedM .AND. .NOT. EOSCache%HaveMuM ) THEN
      CALL ComputeMuonChemicalPotential_TABLE( D, T, Ye, Ym, EOSCache%MuM, Error_Option=Error, &
                                               PairCapacity_Option=EOSCache%MuonZeroCapacity )
      IF ( Error /= 0 ) RETURN
      EOSCache%HaveMuM = .TRUE.
    END IF
  END SUBROUTINE EnsureChemicalPotentials


  SUBROUTINE EvaluateCoefficients &
    ( Stage, T_Guess, Ye, Ym, V, Request, Workspace, Evaluation, Status, &
      HaveCachedState_Option, LastT_Option, LastYe_Option, LastYm_Option )
    ! Recover temperature T from Request%SpecificEnergy when requested, then evaluate
    ! limited Fermi-Dirac equilibrium targets and enabled collision rates at (D, T, Ye, Ym, V).
    ! When HaveCachedState_Option is .TRUE. and the recovered (T, Ye, Ym) matches the cached
    ! state, redundant equilibrium and microphysics recomputations are skipped exactly.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionStageType),         INTENT(in)    :: Stage
    REAL(DP),                         INTENT(in)    :: T_Guess, Ye, Ym, V(3)
    TYPE(CollisionRequestType),       INTENT(in)    :: Request
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace
    TYPE(CollisionEvaluationType),    INTENT(inout) :: Evaluation
    TYPE(CollisionStatusType),        INTENT(out)   :: Status
    LOGICAL,  OPTIONAL,               INTENT(in)    :: HaveCachedState_Option
    REAL(DP), OPTIONAL,               INTENT(in)    :: LastT_Option, LastYe_Option, LastYm_Option

    TYPE(EOSCacheType) :: EOSCache
    REAL(DP) :: D, T
    REAL(DP) :: CellMeans(nMaxStackBins, 6)
    INTEGER  :: Error, nBins, nCells
    LOGICAL  :: NeedEq, NeedMicro

    D = Stage%D_In
    T = T_Guess

    ! Refresh stage-frozen incoming reference cells for nuclear EC before any evaluation.
    Workspace%Capture%UseIncomingReference      = .TRUE.
    Workspace%Capture%ReferenceTemperature      = Stage%T_In
    Workspace%Capture%ReferenceElectronFraction = Stage%Ye_In

    IF ( Request%RecoverTemperature ) THEN
      CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE( D, Request%SpecificEnergy, Ye, Ym, T, T_Guess, Error )
      IF ( Error /= 0 ) THEN
        Status           = CollisionStatusType()
        Status%Code      = Error
        Status%Operation = 'existing EOS temperature recovery'
        Status%Reason    = 'The conserved fluid candidate could not be inverted by the existing EOS routine.'
        RETURN
      END IF
    END IF

    NeedEq    = Request%NeedEquilibrium
    NeedMicro = Request%NeedMicrophysics
    IF ( PRESENT(HaveCachedState_Option) .AND. PRESENT(LastT_Option) &
         .AND. PRESENT(LastYe_Option) .AND. PRESENT(LastYm_Option) ) THEN
      IF ( HaveCachedState_Option .AND. Evaluation%EquilibriumReady .AND. Evaluation%RatesReady ) THEN
        IF ( T == LastT_Option .AND. Ye == LastYe_Option .AND. Ym == LastYm_Option ) THEN
          NeedEq    = .FALSE.
          NeedMicro = .FALSE.
        END IF
      END IF
    END IF

    Status            = CollisionStatusType()
    Status%PointIndex = Stage%PointIndex
    Status%Operation  = 'physical EOS, limited target and coefficient evaluation'
    Status%Reason     = 'Invalid or unallocated stage/evaluation storage.'

    Evaluation%ValuesReady = .FALSE.
    IF ( NeedEq .OR. NeedMicro ) Evaluation%EquilibriumReady = .FALSE.
    IF ( NeedMicro ) THEN
      Evaluation%RatesReady         = .FALSE.
      Evaluation%ActualCoefficients = .FALSE.
    END IF

    nBins  = Stage%nEnergy * Stage%nSpecies
    nCells = SIZE(Stage%Energy, 2)
    IF ( nBins < 1 .OR. nBins > nMaxStackBins .OR. nCells > nMaxStackBins &
         .OR. Stage%nDOFE /= SIZE(Stage%Energy,1) .OR. Stage%nDOFX < 1 ) RETURN
    IF ( .NOT. ASSOCIATED(Evaluation%Point%TargetValues) .OR. .NOT. ASSOCIATED(Evaluation%Point%Vacancies) ) RETURN
    IF ( SIZE(Evaluation%Point%TargetValues) /= nBins .OR. SIZE(Evaluation%Point%Vacancies) /= nBins ) RETURN
    IF ( .NOT. ASSOCIATED(Evaluation%StructuralTargetZero) ) RETURN
    IF ( SIZE(Evaluation%StructuralTargetZero) /= nBins ) RETURN

    IF ( D < Min_D .OR. D > Max_D .OR. T < Min_T .OR. T > Max_T &
         .OR. Ye + Ym < Min_Y .OR. Ye + Ym > Max_Y .OR. DOT_PRODUCT(V, V) >= 1.0_DP ) THEN
      Status%Code   = 2
      Status%Reason = 'Fluid state is outside the EOS or velocity domain.'
      RETURN
    END IF

    EOSCache%kT     = BoltzmannConstant * T
    EOSCache%T_MeV  = EOSCache%kT / MeV
    EOSCache%Log10T = LOG10( T / Kelvin )

    Evaluation%SpecificEnergy = Request%SpecificEnergy
    IF ( NeedEq .OR. NeedMicro ) THEN
      Status%TargetEvaluations = Status%TargetEvaluations + 1
      CALL ComputeDiscreteTarget &
        ( D, T, Ye, Ym, Stage%Energy, Stage%QuadratureWeights, Stage%Reconstruction, &
          Stage%ActiveMatter(1), Stage%ActiveMatter(2), Stage%Cap, EOSCache, &
          Evaluation%Point, CellMeans(1:nCells, 1:Stage%nSpecies), Evaluation%MuonChemicalPotential, &
          Evaluation%MuonZeroCapacity, Error )
      IF ( Error /= 0 ) THEN
        Status%Code   = Error
        Status%Reason = 'Limited equilibrium evaluation failed.'
        RETURN
      END IF
      Evaluation%EquilibriumReady     = .TRUE.
      Evaluation%StructuralTargetZero = .FALSE.
    END IF

    IF ( NeedMicro ) THEN
      Status%CoefficientEvaluations = Status%CoefficientEvaluations + 1
      CALL ComputeCollisionRates &
        ( D, T, Ye, Ym, Stage%NumberWeights, Evaluation%Point, Evaluation%StructuralTargetZero, &
          EOSCache, Workspace, Evaluation%Rates, Error )
      IF ( Error /= 0 ) THEN
        Status%Code   = Error
        Status%Reason = 'Physical coefficient evaluation failed.'
        RETURN
      END IF
      Evaluation%RatesReady         = .TRUE.
      Evaluation%ActualCoefficients = .TRUE.
    END IF

    Evaluation%RecoveredTemperature = T
    Evaluation%ValuesReady          = .TRUE.
    Status%Code                     = 0
    Status%Reason                   = 'Physical equilibrium and collision coefficients evaluated.'
  END SUBROUTINE EvaluateCoefficients


  SUBROUTINE ComputeDiscreteTarget &
    ( D, T, Ye, Ym, Energy, QuadratureWeights, Reconstruction, ElectronActive, MuonActive, &
      UpperCap, EOSCache, Point, CellMeans, MuonChemicalPotential, MuonZeroCapacity, Error )
    ! Evaluate Fermi-Dirac nodal equilibrium values at (D, T, Ye, Ym) and apply the
    ! shared energy-DG limiter LimitEquilibriumValues.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),                 INTENT(in)    :: D, T, Ye, Ym
    REAL(DP),                 INTENT(in)    :: Energy(:,:), QuadratureWeights(:), Reconstruction(:,:), UpperCap
    LOGICAL,                  INTENT(in)    :: ElectronActive, MuonActive
    TYPE(EOSCacheType),       INTENT(inout) :: EOSCache
    TYPE(CollisionPointType), TARGET, INTENT(inout) :: Point
    REAL(DP),                 INTENT(out)   :: CellMeans(:,:), MuonChemicalPotential, MuonZeroCapacity
    INTEGER,                  INTENT(out)   :: Error

    REAL(DP), POINTER :: SpeciesValues(:,:), SpeciesVacancies(:,:)
    REAL(DP) :: TargetMuE, TargetMuM, MuNu, Chirality, Occupied, Vacancy, Arg, f0_Max
    INTEGER  :: nNodes, nElements, nE, nSpecies, iSpecies, iElem, iNode, iFirst, iLast, iFamily, iBin
    LOGICAL  :: ChargedActive(2)

    MuonChemicalPotential = 0.0_DP
    MuonZeroCapacity      = 0.0_DP
    CellMeans             = 0.0_DP
    Error                 = 1

    nNodes    = SIZE(Energy, 1)
    nElements = SIZE(Energy, 2)
    nE        = nNodes * nElements
    IF ( MIN(nNodes, nElements) < 1 ) RETURN
    IF ( MOD(SIZE(Point%TargetValues), nE) /= 0 ) RETURN
    nSpecies = SIZE(Point%TargetValues) / nE
    IF ( nSpecies < 2 .OR. nSpecies > 6 .OR. MOD(nSpecies, 2) /= 0 ) RETURN
    IF ( SIZE(Point%Vacancies) /= nE * nSpecies .OR. ANY(SHAPE(CellMeans) /= [nElements, nSpecies]) ) RETURN
    IF ( SIZE(QuadratureWeights) /= nNodes .OR. SIZE(Reconstruction, 2) /= nNodes ) RETURN
    IF ( UpperCap <= 0.0_DP .OR. UpperCap > 1.0_DP ) RETURN

    f0_Max = MIN( UpperCap, 1.0_DP - EPSILON(1.0_DP) )
    ! Preserve the electron-neutrino Eos_MinD mask; muon neutrinos use only MuonActive.
    ChargedActive = [ ElectronActive .AND. D / (Gram / Centimeter**3) >= Eos_MinD, &
                      MuonActive     .AND. nSpecies >= 4 ]

    IF ( ANY(ChargedActive) ) THEN
      CALL EnsureChemicalPotentials( D, T, Ye, Ym, ChargedActive(1), ChargedActive(2), .TRUE., EOSCache, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    TargetMuE = MERGE( EOSCache%MuE, 0.0_DP, ChargedActive(1) )
    TargetMuM = MERGE( EOSCache%MuM, 0.0_DP, ChargedActive(2) )
    IF ( ChargedActive(2) ) THEN
      MuonChemicalPotential = EOSCache%MuM
      MuonZeroCapacity      = EOSCache%MuonZeroCapacity
    END IF

    IF ( Point%BoundMuonCoefficients ) THEN
      Error = 1
      IF ( .NOT. ASSOCIATED(Point%LogFermiDirac) .OR. .NOT. ASSOCIATED(Point%LogFermiDiracVacancy) ) RETURN
      IF ( SIZE(Point%LogFermiDirac) /= nE * nSpecies .OR. SIZE(Point%LogFermiDiracVacancy) /= nE * nSpecies ) RETURN
      Point%ElectronChemicalPotential = TargetMuE
      Point%MuonChemicalPotential     = TargetMuM
      Point%ThermalEnergy             = EOSCache%kT
    END IF

    Error = 4
    DO iSpecies = 1, nSpecies
      iFamily = (iSpecies + 1) / 2
      MuNu    = 0.0_DP
      IF ( iFamily == 1 .AND. ChargedActive(1) ) THEN
        ! Subtract rest-mass-scale nucleon potentials before adding the lepton potential.
        MuNu = TargetMuE - (EOSCache%MuN - EOSCache%MuP)
      ELSE IF ( iFamily == 2 .AND. ChargedActive(2) ) THEN
        MuNu = TargetMuM - (EOSCache%MuN - EOSCache%MuP)
      END IF
      Chirality = MERGE( 1.0_DP, -1.0_DP, MOD(iSpecies, 2) == 1 )
      MuNu      = Chirality * MuNu

      iFirst = (iSpecies - 1) * nE + 1
      iLast  = iSpecies * nE
      SpeciesValues(1:nNodes, 1:nElements)    => Point%TargetValues(iFirst:iLast)
      SpeciesVacancies(1:nNodes, 1:nElements) => Point%Vacancies(iFirst:iLast)

      DO iElem = 1, nElements
        DO iNode = 1, nNodes
          Arg = (Energy(iNode,iElem) - MuNu) / EOSCache%kT
          IF ( Arg >= 0.0_DP ) THEN
            Occupied = FermiDirac_Scalar( Energy(iNode,iElem), MuNu, EOSCache%kT )
            Vacancy  = 1.0_DP - Occupied
          ELSE
            Vacancy  = FermiDirac_Scalar( -Energy(iNode,iElem), -MuNu, EOSCache%kT )
            Occupied = 1.0_DP - Vacancy
          END IF
          SpeciesValues(iNode,iElem)    = Occupied
          SpeciesVacancies(iNode,iElem) = Vacancy
          IF ( Point%BoundMuonCoefficients ) THEN
            iBin = iFirst + (iElem - 1) * nNodes + iNode - 1
            IF ( Occupied > 0.0_DP ) THEN
              Point%LogFermiDirac(iBin) = LOG(Occupied)
            ELSE
              Point%LogFermiDirac(iBin) = -Arg
            END IF
            IF ( Vacancy > 0.0_DP ) THEN
              Point%LogFermiDiracVacancy(iBin) = LOG(Vacancy)
            ELSE
              Point%LogFermiDiracVacancy(iBin) = Arg
            END IF
          END IF
        END DO
      END DO

      CALL LimitEquilibriumValues( Energy, QuadratureWeights, Reconstruction, SpeciesValues, &
                                   f0_Max, CellMeans(:,iSpecies), Error, &
                                   Vacancies_Option = SpeciesVacancies )
      IF ( Error /= 0 ) RETURN
    END DO

    Error = 0
  END SUBROUTINE ComputeDiscreteTarget


  SUBROUTINE ComputeCollisionRates &
    ( D, T, Ye, Ym, NumberWeights, Point, StructuralZero, EOSCache, Workspace, Rates, Error )
    ! Assemble EmAb/EC/Iso and structured spectral coefficients at (D, T, Ye, Ym).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),                         INTENT(in)    :: D, T, Ye, Ym, NumberWeights(:)
    TYPE(CollisionPointType),         INTENT(in)    :: Point
    LOGICAL,                          INTENT(in)    :: StructuralZero(:)
    TYPE(EOSCacheType),               INTENT(inout) :: EOSCache
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace
    TYPE(CollisionRatesType),         INTENT(inout) :: Rates
    INTEGER,                          INTENT(out)   :: Error

    INTEGER :: nE, nSpecies, nBins

    Error = 1
    IF ( .NOT. ASSOCIATED(Workspace%Energy) ) RETURN
    nE       = Workspace%nEnergy
    nSpecies = Workspace%nSpecies
    nBins    = nE * nSpecies
    IF ( SIZE(NumberWeights) /= nBins .OR. SIZE(StructuralZero) /= nBins ) RETURN
    IF ( .NOT. ASSOCIATED(Rates%Chi) .OR. .NOT. ASSOCIATED(Rates%Sigma) ) RETURN
    IF ( SIZE(Rates%Chi) /= nBins .OR. SIZE(Rates%Sigma) /= nBins ) RETURN

    CALL ComputeEmAbECIsoCoefficients( D, T, Ye, Ym, Point, EOSCache, Workspace, Rates%Chi, Rates%Sigma, Error )
    IF ( Error /= 0 ) RETURN

    IF ( ASSOCIATED(Rates%SigmaByProcess) ) THEN
      Rates%SigmaByProcess           = 0.0_DP
      Rates%SigmaByProcess(:,iC_Iso) = Rates%Sigma
      CALL ComputeSpectralCoefficients( D, T, Ye, Ym, NumberWeights, Point, StructuralZero, EOSCache, &
                                        Workspace, Rates, Error, SigmaByProcess_Option=Rates%SigmaByProcess )
    ELSE
      CALL ComputeSpectralCoefficients( D, T, Ye, Ym, NumberWeights, Point, StructuralZero, EOSCache, &
                                        Workspace, Rates, Error )
    END IF
    IF ( Error /= 0 ) RETURN

    Rates%PreserveIMDProduction = Point%BoundMuonCoefficients
    IF ( Point%BoundMuonCoefficients ) THEN
      CALL BoundMuonCollisionCoefficients( nE, nSpecies, Point, Workspace%Energy, &
                                           Workspace%CanonicalIMD, Workspace%SpectralEnabled(iProc_IMD), Rates, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    CALL CombineCollisionRates( nE, nSpecies, Workspace%SpectralEnabled, Rates )

    Error = 0
  END SUBROUTINE ComputeCollisionRates


  SUBROUTINE ComputeEmAbECIsoCoefficients( D, T, Ye, Ym, Point, EOSCache, Workspace, Chi, Sigma, Error )
    ! Evaluate electron EmAb, method-2 muon EmAb, nuclear EC, and Iso opacities.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),                         INTENT(in)    :: D, T, Ye, Ym
    TYPE(CollisionPointType),         INTENT(in)    :: Point
    TYPE(EOSCacheType),               INTENT(inout) :: EOSCache
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace
    REAL(DP),                         INTENT(out)   :: Chi(:), Sigma(:)
    INTEGER,                          INTENT(out)   :: Error

    REAL(DP) :: FourPiE2
    INTEGER  :: nE, nSpecies, iE, iS, iCh, iBin

    Chi      = 0.0_DP
    Sigma    = 0.0_DP
    nE       = Workspace%nEnergy
    nSpecies = Workspace%nSpecies
    IF ( .NOT. ANY(Workspace%EmAbECIsoEnabled) ) THEN
      Error = 0
      RETURN
    END IF

    IF ( ANY(Workspace%EmAbECIsoEnabled([1,4])) ) THEN
      CALL ComputeEmAbIsoTables &
        ( D=D, T=T, Ye=Ye, Ym=Ym, EnergyCell=Workspace%EnergyCell, EnergyFraction=Workspace%EnergyFraction, &
          IncludeElectron=Workspace%EmAbECIsoEnabled(1), IncludeIso=Workspace%EmAbECIsoEnabled(4), &
          ChiElectron=Workspace%ElectronChi, PhiIso=Workspace%Iso, Error=Error, &
          TransportOnly_Option=.TRUE. )
      IF ( Error /= 0 ) RETURN
      IF ( Workspace%EmAbECIsoEnabled(1) ) THEN
        Chi(1:nE)      = Workspace%ElectronChi(:,1)
        Chi(nE+1:2*nE) = Workspace%ElectronChi(:,2)
      END IF
    END IF

    IF ( Workspace%EmAbECIsoEnabled(2) ) THEN
      CALL ComputeMuonEmAb( Workspace%Energy, Workspace%EnergyMeV, D, T, Ye, Ym, EOSCache, Workspace%MuonChi, Error )
      IF ( Error /= 0 ) RETURN
      Chi(2*nE+1:3*nE) = Workspace%MuonChi(:,1)
      Chi(3*nE+1:4*nE) = Workspace%MuonChi(:,2)
    END IF

    IF ( Workspace%EmAbECIsoEnabled(3) ) THEN
      CALL ComputeNuclearCaptureCoefficients &
        ( D, T, Ye, Ym, Workspace%EnergyMeV, Workspace%ElementWidthsMeV, Workspace%NodeWeights, &
          Point%TargetValues(1:nE), Workspace%Capture, Workspace%CaptureChi, Error )
      IF ( Error /= 0 ) RETURN
      Chi(1:nE) = Chi(1:nE) + Workspace%CaptureChi(1:nE)
    END IF

    IF ( Workspace%EmAbECIsoEnabled(4) ) THEN
      DO iS = 1, nSpecies
        iCh = 1 + MOD(iS + 1, 2)
        DO iE = 1, nE
          iBin        = (iS - 1) * nE + iE
          FourPiE2    = 4.0_DP * Pi * Workspace%Energy(iE)**2
          Sigma(iBin) = FourPiE2 * Workspace%Iso(iE,iCh,1)
        END DO
      END DO
    END IF

    Error = 0
  END SUBROUTINE ComputeEmAbECIsoCoefficients


  SUBROUTINE ComputeSpectralCoefficients &
    ( D, T, Ye, Ym, NumberWeights, Point, StructuralZero, EOSCache, Workspace, Rates, Error, SigmaByProcess_Option )
    ! Evaluate NNS, NES, Pair, NuPair, Brem, NMS, LFE, LFC, IMD kernels and assemble
    ! structured balanced rates plus diagonal angular opacities directly into Rates%Sigma.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),                         INTENT(in)    :: D, T, Ye, Ym, NumberWeights(:)
    TYPE(CollisionPointType),         INTENT(in)    :: Point
    LOGICAL,                          INTENT(in)    :: StructuralZero(:)
    TYPE(EOSCacheType),               INTENT(inout) :: EOSCache
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace
    TYPE(CollisionRatesType),         INTENT(inout) :: Rates
    INTEGER,                          INTENT(out)   :: Error
    REAL(DP),                         INTENT(inout), OPTIONAL :: SigmaByProcess_Option(:,:)

    REAL(DP) :: Odds(nMaxStackBins), InvOdds(nMaxStackBins)
    REAL(DP) :: KernelScale, wE2, OddsB, RawLoss, KernelVal, EventRatio
    INTEGER  :: nE, nSpecies, nFamilies, nBins, iE1, iE2, iS, iS1, iS2, iCh, iA, iB, iBin, iPart
    LOGICAL  :: LeptonEnabled(5), InteriorTarget

    nE        = Workspace%nEnergy
    nSpecies  = Workspace%nSpecies
    nFamilies = nSpecies / 2
    nBins     = nE * nSpecies
    IF ( nBins > nMaxStackBins .OR. SIZE(NumberWeights) /= nBins ) THEN
      Error = 1
      RETURN
    END IF

    Rates%ScatGain = 0.0_DP
    Rates%ScatLoss = 0.0_DP
    Rates%PairGain = 0.0_DP
    Rates%PairLoss = 0.0_DP
    IF ( ASSOCIATED(Rates%FlavorGain) ) THEN
      Rates%FlavorGain = 0.0_DP
      Rates%FlavorLoss = 0.0_DP
    END IF
    IF ( .NOT. ANY(Workspace%SpectralEnabled) ) THEN
      Error = 0
      RETURN
    END IF

    ! Precompute Odds = Target/Vacancy and InvOdds = Vacancy/Target once per bin when all
    ! targets are strictly interior (avoids divisions inside O(nE^2) loops).
    InteriorTarget = ALL(Point%TargetValues > 0.0_DP) .AND. ALL(Point%TargetValues <= 1.0_DP) &
      .AND. ALL(Point%Vacancies > 0.0_DP) .AND. ALL(Point%Vacancies <= 1.0_DP) &
      .AND. .NOT. ANY(StructuralZero)
    IF ( InteriorTarget ) THEN
      InteriorTarget = (MINVAL(Point%TargetValues) * MINVAL(Point%Vacancies)) >= TINY(1.0_DP)
    END IF
    IF ( InteriorTarget ) THEN
      Odds(1:nBins)    = Point%TargetValues / Point%Vacancies
      InvOdds(1:nBins) = Point%Vacancies    / Point%TargetValues
    ELSE
      Odds(1:nBins)    = 0.0_DP
      InvOdds(1:nBins) = 0.0_DP
    END IF

    LeptonEnabled = [ Workspace%SpectralEnabled(iProc_NES) .AND. Workspace%GeneralNES, &
                      Workspace%SpectralEnabled(iProc_NMS:iProc_IMD) ]
    IF ( ANY(LeptonEnabled) ) THEN
      CALL ComputeGeneralLeptonKernels( D, T, Ye, Ym, LeptonEnabled, EOSCache, Workspace, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 1. NNS (within-species scattering)
    IF ( Workspace%SpectralEnabled(iProc_NNS) ) THEN
      CALL ComputeNNSKernels( D, T, Ye, Ym, EOSCache, Workspace, Error )
      IF ( Error /= 0 ) RETURN
      KernelScale = GetCollisionKernelScale( iProc_NNS )
      CALL AssembleScatteringRates( iScat_NNS, .FALSE., .FALSE., KernelScale, Workspace%Kernel, &
                                    Workspace%Couplings, NumberWeights, Workspace%OpacityWeights, &
                                    Workspace%Energy, T, Point, StructuralZero, &
                                    InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), Rates%ScatGain, Rates%ScatLoss, Error )
      IF ( Error /= 0 ) RETURN
      IF ( PRESENT(SigmaByProcess_Option) ) THEN
        CALL AddScatteringDiagonal( iProc_NNS, Workspace%Kernel, Workspace%Couplings, KernelScale, &
                                    Workspace%OpacityWeights, Rates%Sigma, &
                                    SigmaByProcess_Option(:,iC_NNS) )
      ELSE
        CALL AddScatteringDiagonal( iProc_NNS, Workspace%Kernel, Workspace%Couplings, KernelScale, &
                                    Workspace%OpacityWeights, Rates%Sigma )
      END IF
    END IF

    ! 2. NES (general table/direct or legacy aligned table)
    IF ( Workspace%SpectralEnabled(iProc_NES) ) THEN
      IF ( Workspace%GeneralNES ) THEN
        CALL AssembleScatteringRates( iScat_NES, .TRUE., .FALSE., 1.0_DP, Workspace%Scattering(:,:,:,1), &
                                      Workspace%Couplings, NumberWeights, Workspace%OpacityWeights, &
                                      Workspace%Energy, T, Point, StructuralZero, &
                                      InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), Rates%ScatGain, Rates%ScatLoss, Error )
        IF ( Error /= 0 ) RETURN
      ELSE
        CALL ComputeNESPairNuPairKernels( iProc_NES, D, T, Ye, Ym, EOSCache, Workspace%Kernel, Error )
        IF ( Error /= 0 ) RETURN
        KernelScale = GetCollisionKernelScale( iProc_NES )
        CALL AssembleScatteringRates( iScat_NES, .FALSE., .TRUE., KernelScale, Workspace%Kernel, &
                                      Workspace%Couplings, NumberWeights, Workspace%OpacityWeights, &
                                      Workspace%Energy, T, Point, StructuralZero, &
                                      InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), Rates%ScatGain, Rates%ScatLoss, Error )
        IF ( Error /= 0 ) RETURN
        IF ( PRESENT(SigmaByProcess_Option) ) THEN
          CALL AddScatteringDiagonal( iProc_NES, Workspace%Kernel, Workspace%Couplings, KernelScale, &
                                      Workspace%OpacityWeights, Rates%Sigma, &
                                      SigmaByProcess_Option(:,iC_NES) )
        ELSE
          CALL AddScatteringDiagonal( iProc_NES, Workspace%Kernel, Workspace%Couplings, KernelScale, &
                                      Workspace%OpacityWeights, Rates%Sigma )
        END IF
      END IF
    END IF

    ! 3. NMS (general table/direct)
    IF ( Workspace%SpectralEnabled(iProc_NMS) ) THEN
      CALL AssembleScatteringRates( iScat_NMS, .TRUE., .FALSE., 1.0_DP, Workspace%Scattering(:,:,:,2), &
                                    Workspace%Couplings, NumberWeights, Workspace%OpacityWeights, &
                                    Workspace%Energy, T, Point, StructuralZero, &
                                    InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), Rates%ScatGain, Rates%ScatLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 4. Pair, 5. NuPair, 6. Brem (within-family pair processes)
    IF ( Workspace%SpectralEnabled(iProc_Pair) ) THEN
      CALL ComputeNESPairNuPairKernels( iProc_Pair, D, T, Ye, Ym, EOSCache, Workspace%Kernel, Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates( iPair_Pair, .TRUE., GetCollisionKernelScale(iProc_Pair), Workspace%Kernel, &
                              Workspace%Couplings, NumberWeights, Workspace%OpacityWeights, Point, &
                              StructuralZero, InteriorTarget, Odds(1:nBins), Rates%PairGain, Rates%PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    IF ( Workspace%SpectralEnabled(iProc_NuPair) ) THEN
      CALL ComputeNESPairNuPairKernels( iProc_NuPair, D, T, Ye, Ym, EOSCache, Workspace%Kernel, Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates( iPair_NuPair, .TRUE., GetCollisionKernelScale(iProc_NuPair), Workspace%Kernel, &
                              Workspace%NuPairCouplings, NumberWeights, Workspace%OpacityWeights, Point, &
                              StructuralZero, InteriorTarget, Odds(1:nBins), Rates%PairGain, Rates%PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    IF ( Workspace%SpectralEnabled(iProc_Brem) ) THEN
      Workspace%Kernel = 0.0_DP
      CALL ComputeBremKernel( D, T, Ye, Ym, EOSCache, Workspace%BremScratch, Workspace%Kernel(:,:,1), Error )
      IF ( Error /= 0 ) RETURN
      CALL AssemblePairRates( iPair_Brem, .FALSE., GetCollisionKernelScale(iProc_Brem), Workspace%Kernel, &
                              Workspace%Couplings, NumberWeights, Workspace%OpacityWeights, Point, &
                              StructuralZero, InteriorTarget, Odds(1:nBins), Rates%PairGain, Rates%PairLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 7 & 8. LFE and LFC (cross-family flavor exchange/conversion, PreserveGain = .TRUE.)
    IF ( Workspace%SpectralEnabled(iProc_LFE) ) THEN
      CALL AssembleFlavorTransferRates( iProc_LFE, iFlav_LFE, D, T, Ye, Ym, EOSCache, Workspace, NumberWeights, &
                                        Point, StructuralZero, InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), &
                                        Rates%FlavorGain, Rates%FlavorLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF
    IF ( Workspace%SpectralEnabled(iProc_LFC) ) THEN
      CALL AssembleFlavorTransferRates( iProc_LFC, iFlav_LFC, D, T, Ye, Ym, EOSCache, Workspace, NumberWeights, &
                                        Point, StructuralZero, InteriorTarget, Odds(1:nBins), InvOdds(1:nBins), &
                                        Rates%FlavorGain, Rates%FlavorLoss, Error )
      IF ( Error /= 0 ) RETURN
    END IF

    ! 9. IMD (cross-family pair, PreserveGain = .FALSE.)
    IF ( Workspace%SpectralEnabled(iProc_IMD) ) THEN
      DO iCh = 1, 2
        iS1 = iCh
        iS2 = 5 - iCh
        DO iE2 = 1, nE
          iB    = (iS2 - 1) * nE + iE2
          wE2   = Workspace%OpacityWeights(iE2)
          OddsB = Odds(iB)
          DO iE1 = 1, nE
            iA        = (iS1 - 1) * nE + iE1
            KernelVal = Workspace%Flavor(iE1,iE2,3-iCh,iFlav_IMD)
            IF ( KernelVal < 0.0_DP ) THEN
              Error = 2
              RETURN
            END IF
            RawLoss = KernelVal * (NumberWeights(iA) * wE2)
            Workspace%CanonicalIMD(iE1,iE2,iCh) = RawLoss
            EventRatio = Odds(iA) * OddsB
            IF ( InteriorTarget .AND. EventRatio >= TINY(1.0_DP) ) THEN
              Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = RawLoss
              Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) = RawLoss * EventRatio
            ELSE
              CALL BalanceReactionPair( .TRUE., .FALSE., [StructuralZero(iA), StructuralZero(iB)], &
                                        0.0_DP, RawLoss, [Point%TargetValues(iA), Point%TargetValues(iB)], &
                                        [Point%Vacancies(iA), Point%Vacancies(iB)], &
                                        Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD), &
                                        Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD), Error )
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
          IF ( PRESENT(SigmaByProcess_Option) ) THEN
            IF ( iPart == 1 ) SigmaByProcess_Option(iBin,iC_NES) = Workspace%Diagonal(iE1,iS,iPart)
            IF ( iPart == 2 ) SigmaByProcess_Option(iBin,iC_NMS) = Workspace%Diagonal(iE1,iS,iPart)
          END IF
          Rates%Sigma(iBin) = Rates%Sigma(iBin) + Workspace%Diagonal(iE1,iS,iPart)
        END DO
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeSpectralCoefficients


  SUBROUTINE AssembleScatteringRates &
    ( iSlot, IsPerSpecies, UseCouplings, KernelScale, Kernel, Couplings, &
      NumberWeights, OpacityWeights, Energy, T, Point, StructuralZero, &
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
    REAL(DP), INTENT(in)    :: Odds(:), InvOdds(:)
    TYPE(CollisionPointType), INTENT(in) :: Point
    REAL(DP), INTENT(inout) :: ScatGain(:,:,:,:), ScatLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE, nS, iS, iE1, iE2, iA, iB, iComp
    REAL(DP) :: c1, c2, wE2, InvOddsB, K1, K2, RawLoss, RawGain, MicroRatio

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
            IF ( Point%TargetValues(iA) == 0.0_DP .AND. Point%TargetValues(iB) == 0.0_DP ) THEN
              MicroRatio = DiscreteScatteringBalance( 0.0_DP, 0.0_DP, Energy(iE2), Energy(iE1), T )
              RawGain    = RawLoss * MicroRatio
            END IF
            CALL BalanceReactionPair( .FALSE., .FALSE., [StructuralZero(iA), StructuralZero(iB)], &
                                      RawGain, RawLoss, [Point%TargetValues(iA), Point%TargetValues(iB)], &
                                      [Point%Vacancies(iA), Point%Vacancies(iB)], &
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
      Point, StructuralZero, InteriorTarget, Odds, PairGain, PairLoss, Error )
    ! Shared assembly for within-family pair processes (Pair, NuPair, Brem).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iSlot
    LOGICAL,  INTENT(in)    :: UseCouplings, InteriorTarget, StructuralZero(:)
    REAL(DP), INTENT(in)    :: KernelScale, Kernel(:,:,:), Couplings(:,:)
    REAL(DP), INTENT(in)    :: NumberWeights(:), OpacityWeights(:), Odds(:)
    TYPE(CollisionPointType), INTENT(in) :: Point
    REAL(DP), INTENT(inout) :: PairGain(:,:,:,:), PairLoss(:,:,:,:)
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: nE, nFamilies, iF, iS1, iS2, iE1, iE2, iA, iB, iLo, iHi, k1, k2
    REAL(DP) :: c1, c2, wE2, OddsB, KVal, KVal2, RawLoss, EventRatio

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
            CALL BalanceReactionPair( .TRUE., .FALSE., [StructuralZero(iA), StructuralZero(iB)], &
                                      0.0_DP, RawLoss, [Point%TargetValues(iA), Point%TargetValues(iB)], &
                                      [Point%Vacancies(iA), Point%Vacancies(iB)], &
                                      PairGain(iE1,iE2,iF,iSlot), PairLoss(iE1,iE2,iF,iSlot), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssemblePairRates


  SUBROUTINE AssembleFlavorTransferRates &
    ( iProc, iSlot, D, T, Ye, Ym, EOSCache, Workspace, NumberWeights, Point, StructuralZero, &
      InteriorTarget, Odds, InvOdds, FlavorGain, FlavorLoss, Error )
    ! Shared assembly for cross-family LFE and LFC flavor transfer (PreserveGain = .TRUE.).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                          INTENT(in)    :: iProc, iSlot
    REAL(DP),                         INTENT(in)    :: D, T, Ye, Ym, NumberWeights(:), Odds(:), InvOdds(:)
    TYPE(EOSCacheType),               INTENT(inout) :: EOSCache
    TYPE(CollisionRateWorkspaceType), INTENT(in)    :: Workspace
    TYPE(CollisionPointType),         INTENT(in)    :: Point
    LOGICAL,                          INTENT(in)    :: StructuralZero(:), InteriorTarget
    REAL(DP),                         INTENT(inout) :: FlavorGain(:,:,:,:), FlavorLoss(:,:,:,:)
    INTEGER,                          INTENT(out)   :: Error

    INTEGER  :: nE, iCh, iS1, iS2, iE1, iE2, iA, iB
    REAL(DP) :: wE2, OddsB, KernelVal, Weight, RawGain, RawLoss, MicroLoss

    nE = Workspace%nEnergy
    DO iCh = 1, 2
      iS1 = iCh
      iS2 = iCh + 2
      DO iE2 = 1, nE
        iB    = (iS2 - 1) * nE + iE2
        wE2   = Workspace%OpacityWeights(iE2)
        OddsB = Odds(iB)
        DO iE1 = 1, nE
          iA        = (iS1 - 1) * nE + iE1
          KernelVal = Workspace%Flavor(iE2,iE1,iCh,iSlot)
          IF ( KernelVal < 0.0_DP ) THEN
            Error = 2
            RETURN
          END IF
          Weight  = NumberWeights(iA) * wE2
          RawGain = KernelVal * Weight
          IF ( InteriorTarget ) THEN
            FlavorGain(iE1,iE2,iCh,iSlot) = RawGain
            FlavorLoss(iE1,iE2,iCh,iSlot) = RawGain * (InvOdds(iA) * OddsB)
          ELSE
            RawLoss = 0.0_DP
            IF ( Point%TargetValues(iA) == 0.0_DP ) THEN
              CALL ComputeReverseFlavorLoss( iProc, iCh, iE1, iE2, D, T, Ye, Ym, EOSCache, Workspace, MicroLoss, Error )
              IF ( Error /= 0 ) RETURN
              RawLoss = MicroLoss * Weight
              IF ( .NOT. IsFiniteDP(RawLoss) ) THEN
                Error = 4
                RETURN
              END IF
            END IF
            CALL BalanceReactionPair( .FALSE., .TRUE., [StructuralZero(iA), StructuralZero(iB)], &
                                      RawGain, RawLoss, [Point%TargetValues(iA), Point%TargetValues(iB)], &
                                      [Point%Vacancies(iA), Point%Vacancies(iB)], &
                                      FlavorGain(iE1,iE2,iCh,iSlot), FlavorLoss(iE1,iE2,iCh,iSlot), Error )
            IF ( Error /= 0 ) RETURN
          END IF
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE AssembleFlavorTransferRates


  SUBROUTINE ComputeReverseFlavorLoss( iProcess, iChannel, iE1, iE2, D, T, Ye, Ym, EOSCache, Workspace, MicroLoss, Error )
    ! Evaluate microscopic reverse LFE/LFC loss at (iE1, iE2) when TargetValues(iA) == 0.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                          INTENT(in)    :: iProcess, iChannel, iE1, iE2
    REAL(DP),                         INTENT(in)    :: D, T, Ye, Ym
    TYPE(EOSCacheType),               INTENT(inout) :: EOSCache
    TYPE(CollisionRateWorkspaceType), INTENT(in)    :: Workspace
    REAL(DP),                         INTENT(out)   :: MicroLoss
    INTEGER,                          INTENT(out)   :: Error

    INTEGER  :: iWeakProcess
    REAL(DP) :: NativeKernelScale, TablePhi(nMixedLeptonProcesses,2), DirectPhi(iIMD_Nub_Forward,1)
    LOGICAL  :: WantedTable(nMixedLeptonProcesses), Used(nMixedLeptonProcesses), WantedDirect(iIMD_Nub_Forward)

    MicroLoss = 0.0_DP
    CALL EnsureChemicalPotentials( D, T, Ye, Ym, .TRUE., .TRUE., .FALSE., EOSCache, Error )
    IF ( Error /= 0 ) RETURN

    NativeKernelScale = 1.0_DP / (Centimeter * MeV**3)
    IF ( iProcess == iProc_LFE ) THEN
      iWeakProcess = MERGE( iLFE_Nub_Reverse, iLFE_Nu_Reverse, iChannel == iNuE_Bar )
    ELSE
      iWeakProcess = MERGE( iLFC_Nub_Reverse, iLFC_Nu_Reverse, iChannel == iNuE_Bar )
    END IF

    IF ( Workspace%UseLeptonTables(iProcess - 4) ) THEN
      WantedTable = .FALSE.
      WantedTable(iWeakProcess - iLFE_Nu_Forward + 1) = .TRUE.
      CALL LookupMixedLeptonKernels &
        ( iLFE_Nu_Forward, iIMD_Nub_Forward, iE1, iE2, &
          Workspace%EnergyMeV(iE1), Workspace%EnergyMeV(iE2), &
          EOSCache%T_MeV, EOSCache%MuE / MeV, EOSCache%MuM / MeV, &
          WantedTable, TablePhi, Used, 1, MagnitudeScale_Option=NativeKernelScale )
      IF ( .NOT. ALL(Used) ) THEN
        Error = 2
        RETURN
      END IF
      MicroLoss = TablePhi(iWeakProcess - iLFE_Nu_Forward + 1, 1)
    ELSE
      WantedDirect = .FALSE.
      WantedDirect(iWeakProcess) = .TRUE.
      CALL CalculateAllPhout( iE1, iE2, Workspace%EnergyMeV(iE1), Workspace%EnergyMeV(iE2), &
                              EOSCache%T_MeV, EOSCache%MuE / MeV, EOSCache%MuM / MeV, &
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
    ( Process, Kernel, Couplings, KernelScale, OpacityWeights, Sigma, ProcessSigma_Option )
    ! Accumulate NNS or legacy-NES diagonal angular loss into Sigma.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: Process
    REAL(DP), INTENT(in)    :: Kernel(:,:,:), Couplings(:,:), KernelScale, OpacityWeights(:)
    REAL(DP), INTENT(inout) :: Sigma(:)
    REAL(DP), INTENT(out), OPTIONAL :: ProcessSigma_Option(:)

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
        IF ( PRESENT(ProcessSigma_Option) ) ProcessSigma_Option(iBin) = DiagVal
        Sigma(iBin) = Sigma(iBin) + DiagVal
      END DO
    END DO
  END SUBROUTINE AddScatteringDiagonal


  SUBROUTINE ComputeGeneralLeptonKernels( D, T, Ye, Ym, Enabled, EOSCache, Workspace, Error )
    ! Select table or direct quadrature separately for NES, NMS, LFE, LFC, and IMD.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),                         INTENT(in)    :: D, T, Ye, Ym
    LOGICAL,                          INTENT(in)    :: Enabled(5)
    TYPE(EOSCacheType),               INTENT(inout) :: EOSCache
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace
    INTEGER,                          INTENT(out)   :: Error

    REAL(DP) :: NativeKernelScale
    INTEGER(INT64) :: ValueFailure
    INTEGER  :: nE, nS, iPart, iS, iE, iCh
    LOGICAL  :: DirectEnabled(5), TableEnabled(5), NeedE, NeedM, ChargedChannel, GridOK

    nE = Workspace%nEnergy
    nS = Workspace%nSpecies
    Workspace%Scattering = 0.0_DP
    Workspace%Flavor     = 0.0_DP
    Workspace%Diagonal   = 0.0_DP

    TableEnabled  = Enabled .AND. Workspace%UseLeptonTables
    DirectEnabled = Enabled .AND. .NOT. Workspace%UseLeptonTables
    NeedE = Enabled(1) .OR. ANY(Enabled(3:5))
    NeedM = Enabled(2) .OR. ANY(Enabled(3:5))
    CALL EnsureChemicalPotentials( D, T, Ye, Ym, NeedE, NeedM, .FALSE., EOSCache, Error )
    IF ( Error /= 0 ) RETURN

    NativeKernelScale = 1.0_DP / (Centimeter * MeV**3)

    IF ( ANY(DirectEnabled) ) THEN
      CALL CalculateDirectLeptonGrid_L0 &
        ( Workspace%EnergyMeV, nE, nS, EOSCache%T_MeV, EOSCache%MuE / MeV, EOSCache%MuM / MeV, &
          DirectEnabled, NativeKernelScale, Workspace%Scattering, Workspace%Flavor )
    END IF

    DO iPart = 1, 2
      IF ( .NOT. Enabled(iPart) ) CYCLE
      IF ( TableEnabled(iPart) ) THEN
        IF ( iPart == 1 ) THEN
          CALL InterpolateElectronScatteringTable_Point( EOSCache%T_MeV, EOSCache%MuE / MeV, &
                                                         Workspace%ChargedLeptonTable, ValueFailure, &
                                                         MagnitudeScale_Option=NativeKernelScale )
        ELSE
          CALL InterpolateMuonScatteringTable_Point( EOSCache%T_MeV, EOSCache%MuM / MeV, &
                                                     Workspace%ChargedLeptonTable, ValueFailure, &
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
            Workspace%Scattering(1:iE,iE,iS,iPart) = Workspace%ChargedLeptonTable(1:iE,iE,iCh)
            Workspace%Diagonal(iE,iS,iPart)        = Workspace%Scattering(iE,iE,iS,iPart) * Workspace%OpacityWeights(iE)
          END DO
        END DO
      ELSE
        DO iS = 1, nS
          DO iE = 1, nE
            Workspace%Diagonal(iE,iS,iPart) = Workspace%Scattering(iE,iE,iS,iPart) * Workspace%OpacityWeights(iE)
          END DO
        END DO
      END IF
    END DO

    IF ( ANY(TableEnabled(3:5)) ) THEN
      CALL LookupMixedLeptonKernelGrid( Workspace%EnergyMeV, EOSCache%T_MeV, EOSCache%MuE / MeV, EOSCache%MuM / MeV, &
                                        TableEnabled(3:5), Workspace%Flavor, GridOK, &
                                        MagnitudeScale_Option=NativeKernelScale )
      IF ( .NOT. GridOK ) THEN
        Error = 2
        RETURN
      END IF
    END IF

    Error = 0
  END SUBROUTINE ComputeGeneralLeptonKernels


  SUBROUTINE ComputeMuonEmAb( Energy, EnergyMeV, D, T, Ye, Ym, EOSCache, ChiMuon, Error )
    ! Evaluate the three method-2 muon charged-current integrals and normalize ChiMuon.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),           INTENT(in)    :: Energy(:), EnergyMeV(:), D, T, Ye, Ym
    TYPE(EOSCacheType), INTENT(inout) :: EOSCache
    REAL(DP),           INTENT(out)   :: ChiMuon(:,:)
    INTEGER,            INTENT(out)   :: Error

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

    CALL EnsureChemicalPotentials( D, T, Ye, Ym, .FALSE., .TRUE., .TRUE., EOSCache, Error )
    IF ( Error /= 0 ) RETURN
    CALL ComputeNeutronEffectiveMass_TABLE( D, T, Ye, Ym, MassN )
    CALL ComputeProtonEffectiveMass_TABLE ( D, T, Ye, Ym, MassP )
    CALL ComputeNeutronSelfEnergy_TABLE   ( D, T, Ye, Ym, SelfEnergyN )
    CALL ComputeProtonSelfEnergy_TABLE    ( D, T, Ye, Ym, SelfEnergyP )

    nE          = SIZE(Energy)
    MuNu        = EOSCache%MuM - (EOSCache%MuN - EOSCache%MuP)
    MuM_MeV     = EOSCache%MuM / MeV
    MuN_MeV     = EOSCache%MuN / MeV
    MuP_MeV     = EOSCache%MuP / MeV
    MassN       = MassN / MeV
    MassP       = MassP / MeV
    SelfEnergyN = SelfEnergyN / MeV
    SelfEnergyP = SelfEnergyP / MeV
    IF ( EOSCache%T_MeV <= 0.0_DP .OR. MIN(MassN, MassP) <= 0.0_DP ) RETURN
    InvT_MeV    = 1.0_DP / EOSCache%T_MeV
    InvkT       = 1.0_DP / EOSCache%kT

    CALL Calc_AmpCoeffs( MassN, MassP, SelfEnergyN, SelfEnergyP,  1.0_DP, MuonCCCorrections, Coeffs1  )
    CALL Calc_AmpCoeffs( MassP, MassN, SelfEnergyP, SelfEnergyN, -1.0_DP, MuonCCCorrections, Coeffs23 )

    DO iE = 1, nE
      CALL OpacityCC2D_Reactions( IncludeCorrections=MuonCCCorrections, Enu=EnergyMeV(iE), &
                                  T=EOSCache%T_MeV, InvT=InvT_MeV, MuL=MuM_MeV, MuN=MuN_MeV, MuP=MuP_MeV, &
                                  MassL=mmu, MassN=MassN, MassP=MassP, UN=SelfEnergyN, UP=SelfEnergyP, &
                                  Coeffs1=Coeffs1, Coeffs23=Coeffs23, nQuad=nE_Muon_2D, &
                                  Nodes=MuonCC_QuadratureNodes, Weights=MuonCC_QuadratureWeights, &
                                  Absorption=Absorption, Error=Error )
      IF ( Error /= 0 ) RETURN
      DO iChiral = 1, 2
        Chirality = MERGE( 1.0_DP, -1.0_DP, iChiral == 1 )
        RawValue  = MERGE( Absorption(1), Absorption(2) + Absorption(3), iChiral == 1 )
        Argument  = (Chirality * MuNu - Energy(iE)) * InvkT
        IF ( .NOT. FermiScalingInRange( RawValue, Argument ) ) THEN
          Error = 4
          RETURN
        END IF
        ChiMuon(iE,iChiral) = DivideByFermiDirac( RawValue, Argument ) / Centimeter
      END DO
    END DO

    Error = 0
  END SUBROUTINE ComputeMuonEmAb


  SUBROUTINE ComputeBremKernel( D, T, Ye, Ym, EOSCache, KernelWorkspace, Kernel, Error )
    ! Assemble pp, nn, and mixed free-nucleon bremsstrahlung kernels.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),           INTENT(in)    :: D, T, Ye, Ym
    TYPE(EOSCacheType), INTENT(in)    :: EOSCache
    REAL(DP),           INTENT(inout) :: KernelWorkspace(:,:,:)
    REAL(DP),           INTENT(out)   :: Kernel(:,:)
    INTEGER,            INTENT(out)   :: Error

    REAL(DP), PARAMETER :: BremPairWeight_np = 28.0_DP / 3.0_DP
    REAL(DP) :: Fractions(3), Coordinate(2), BremPairWeight
    INTEGER  :: iPair

    Kernel = 0.0_DP
    CALL ComputeProtonMassFraction_TABLE ( D, T, Ye, Ym, Fractions(1) )
    CALL ComputeNeutronMassFraction_TABLE( D, T, Ye, Ym, Fractions(2) )
    IF ( ANY(Fractions(1:2) < 0.0_DP) ) THEN
      Error = 1
      RETURN
    END IF
    Fractions(3)  = SQRT(Fractions(1)) * SQRT(Fractions(2))
    Coordinate(2) = EOSCache%Log10T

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


  SUBROUTINE ComputeNESPairNuPairKernels( Process, D, T, Ye, Ym, EOSCache, Kernel, Error )
    ! Evaluate aligned table kernels for legacy NES (2), Pair (3), or NuPair (4).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,            INTENT(in)    :: Process
    REAL(DP),           INTENT(in)    :: D, T, Ye, Ym
    TYPE(EOSCacheType), INTENT(inout) :: EOSCache
    REAL(DP),           INTENT(out)   :: Kernel(:,:,:)
    INTEGER,            INTENT(out)   :: Error

    REAL(DP) :: Chemical, Coordinate(2)
    INTEGER  :: iComponent, iTable
    LOGICAL  :: SwapComponents

    Kernel = 0.0_DP
    CALL EnsureChemicalPotentials( D, T, Ye, Ym, .TRUE., .FALSE., Process == iProc_NuPair, EOSCache, Error )
    IF ( Error /= 0 ) RETURN

    Chemical = EOSCache%MuE
    IF ( Process == iProc_NuPair ) Chemical = EOSCache%MuE + EOSCache%MuP - EOSCache%MuN
    SwapComponents = (Process == iProc_NuPair) .AND. (Chemical < 0.0_DP)
    IF ( SwapComponents ) Chemical = -Chemical
    IF ( Chemical <= 0.0_DP ) THEN
      Error = 2
      RETURN
    END IF

    Coordinate = [ EOSCache%Log10T, LOG10(Chemical / EOSCache%kT) ]
    DO iComponent = 1, 2
      iTable = MERGE( 3 - iComponent, iComponent, SwapComponents )
      CALL ComputeAlignedOpacityTable( Process=Process, Component=iTable, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=Kernel(:,:,iComponent), Error=Error )
      IF ( Error /= 0 ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeNESPairNuPairKernels


  SUBROUTINE ComputeNNSKernels( D, T, Ye, Ym, EOSCache, Workspace, Error )
    ! Assemble neutron and proton NNS kernels with weak-magnetism and many-body corrections.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),                         INTENT(in)    :: D, T, Ye, Ym
    TYPE(EOSCacheType),               INTENT(inout) :: EOSCache
    TYPE(CollisionRateWorkspaceType), INTENT(inout) :: Workspace
    INTEGER,                          INTENT(out)   :: Error

    REAL(DP) :: Coordinate(2), Response, WM(2), Val
    INTEGER  :: nE, iNucleon, iE1, iE2, TableComp

    nE               = Workspace%nEnergy
    Workspace%Kernel = 0.0_DP
    IF ( Workspace%NNSWeakMagnetism ) THEN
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

    CALL EnsureChemicalPotentials( D, T, Ye, Ym, .FALSE., .FALSE., .TRUE., EOSCache, Error )
    IF ( Error /= 0 ) RETURN

    Response = 1.0_DP
    IF ( Workspace%NNSManyBody ) THEN
      CALL ComputeNCManyBodyCorrection( D / (Gram / Centimeter**3) * (AvogadroConstantMKS * 1.0e-39_DP), &
                                        T / MeV, Ye, Response )
    END IF

    Coordinate(1) = EOSCache%Log10T
    DO iNucleon = 1, 2
      TableComp     = MERGE( iNeutron_NNS, iProton_NNS, iNucleon == 1 )
      Coordinate(2) = MERGE( EOSCache%MuN, EOSCache%MuP, iNucleon == 1 ) / MeV
      CALL ComputeAlignedOpacityTable( Process=1, Component=TableComp, Enabled=.TRUE., &
                                       Coordinate=Coordinate, Kernel=Workspace%NNSKernel, Error=Error )
      IF ( Error /= 0 ) RETURN

      DO iE2 = 1, nE
        WM = 1.0_DP
        IF ( Workspace%NNSWeakMagnetism ) THEN
          IF ( iNucleon == 1 ) THEN
            WM = [NNS_Xi_Nu_N(iE2), NNS_Xi_NuBar_N(iE2)]
          ELSE
            WM = [NNS_Xi_Nu_P(iE2), NNS_Xi_NuBar_P(iE2)]
          END IF
        END IF
        DO iE1 = 1, iE2
          Val = Response * Workspace%NNSKernel(iE1,iE2)
          Workspace%Kernel(iE1,iE2,1) = Workspace%Kernel(iE1,iE2,1) + WM(1) * Val
          Workspace%Kernel(iE1,iE2,2) = Workspace%Kernel(iE1,iE2,2) + WM(2) * Val
        END DO
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeNNSKernels


  SUBROUTINE ComputeNuclearCaptureCoefficients &
    ( D, T, Ye, Ym, NodeEnergies, ElementWidths, NodeWeights, TargetValues, Work, Chi, Error )
    ! Evaluate nuclear EC spectrum and balance emission against TargetValues(1:nE).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),                          INTENT(in)    :: D, T, Ye, Ym
    REAL(DP),                          INTENT(in)    :: NodeEnergies(:), ElementWidths(:), NodeWeights(:), TargetValues(:)
    TYPE(NuclearCaptureWorkspaceType), INTENT(inout) :: Work
    REAL(DP),                          INTENT(out)   :: Chi(:)
    INTEGER,                           INTENT(out)   :: Error

    REAL(DP), PARAMETER :: Normalization = AvogadroConstantMKS * 2.0_DP * (Pi * SpeedOfLightCGS)**2 * hbarMeVs**3 / Centimeter
    REAL(DP) :: Xh, Ah, CaptureRate, Factors(6)
    INTEGER  :: iE

    Chi = 0.0_DP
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
      ( D=D, T=T, Ye=Ye, Enabled=.TRUE., &
        NodeEnergies=NodeEnergies, ElementWidths=ElementWidths, NodeWeights=NodeWeights, &
        Work=Work, CaptureRate=CaptureRate, Error=Error )
    IF ( Error /= 0 ) RETURN

    Factors = [D / (Gram / Centimeter**3), Xh, 1.0_DP / Ah, CaptureRate, 0.0_DP, Normalization]
    DO iE = 1, SIZE(NodeEnergies)
      Factors(5) = Work%NodeValues(iE)
      IF ( Factors(5) == 0.0_DP ) CYCLE
      CALL BalanceEmissionCoefficient( Factors, TargetValues(iE), .FALSE., Chi(iE), Error )
      IF ( Error /= 0 ) RETURN
    END DO
    Error = 0
  END SUBROUTINE ComputeNuclearCaptureCoefficients


  SUBROUTINE BoundMuonCollisionCoefficients &
    ( nE, nSpecies, Point, Energy, CanonicalIMD, HaveIMD, Rates, Error )
    ! Apply bounded muon normalization (C) to muon EmAb and IMD while preserving exact
    ! discrete detailed balance against Point%TargetValues.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                  INTENT(in)    :: nE, nSpecies
    TYPE(CollisionPointType), INTENT(in)    :: Point
    REAL(DP),                 INTENT(in)    :: Energy(:)
    REAL(DP), POINTER, CONTIGUOUS, INTENT(in) :: CanonicalIMD(:,:,:)
    LOGICAL,                  INTENT(in)    :: HaveIMD
    TYPE(CollisionRatesType), INTENT(inout) :: Rates
    INTEGER,                  INTENT(out)   :: Error

    REAL(DP) :: LogChi, LogEmissionBound, LogAbsorptionBound
    REAL(DP) :: LogLoss, LogGain, LogPhysicalRatio, LogDiscreteRatio, SelectedLogLoss, SelectedLogGain
    REAL(DP) :: ChemicalDiff, RawLoss, LogMaxDP, InvThermal, GainCandidate
    REAL(DP) :: LogOdds(nMaxStackBins), OddsBin(nMaxStackBins)
    LOGICAL  :: ValidOdds(nMaxStackBins)
    INTEGER  :: iBin, iSpecies, iCh, iS1, iS2, iE1, iE2, FirstBin, SecondBin

    IF ( .NOT. Point%BoundMuonCoefficients ) THEN
      Error = 0
      RETURN
    END IF
    IF ( Point%ThermalEnergy <= 0.0_DP .OR. SIZE(Energy) /= nE .OR. nE * nSpecies > nMaxStackBins ) THEN
      Error = 1
      RETURN
    END IF

    Error      = 4
    LogMaxDP   = LOG(HUGE(1.0_DP))
    InvThermal = 1.0_DP / Point%ThermalEnergy

    DO iSpecies = 3, MIN(4, nSpecies)
      DO iE1 = 1, nE
        iBin = (iSpecies - 1) * nE + iE1
        IF ( Rates%Chi(iBin) == 0.0_DP ) CYCLE
        IF ( Point%TargetValues(iBin) < 0.0_DP .OR. Point%Vacancies(iBin) <= 0.0_DP ) RETURN
        LogChi             = LOG(Rates%Chi(iBin))
        LogAbsorptionBound = LogChi + Point%LogFermiDiracVacancy(iBin) - LOG(Point%Vacancies(iBin))
        IF ( Point%TargetValues(iBin) > 0.0_DP ) THEN
          LogEmissionBound = LogChi + Point%LogFermiDirac(iBin) - LOG(Point%TargetValues(iBin))
          Rates%Chi(iBin)  = EXP( MIN(LogEmissionBound, LogAbsorptionBound) )
        ELSE
          Rates%Chi(iBin)  = EXP( LogAbsorptionBound )
        END IF
      END DO
    END DO

    IF ( HaveIMD .AND. ASSOCIATED(CanonicalIMD) ) THEN
      LogOdds   = 0.0_DP
      OddsBin   = 0.0_DP
      ValidOdds = .FALSE.
      DO iBin = 1, MIN(4, nSpecies) * nE
        IF ( Point%TargetValues(iBin) < 0.0_DP .OR. Point%Vacancies(iBin) <= 0.0_DP ) RETURN
        IF ( Point%TargetValues(iBin) > 0.0_DP ) THEN
          OddsBin(iBin)   = Point%TargetValues(iBin) / Point%Vacancies(iBin)
          LogOdds(iBin)   = LOG(Point%TargetValues(iBin)) - LOG(Point%Vacancies(iBin))
          ValidOdds(iBin) = .TRUE.
        END IF
      END DO

      DO iCh = 1, 2
        iS1          = iCh
        iS2          = 5 - iCh
        ChemicalDiff = Point%ElectronChemicalPotential - Point%MuonChemicalPotential
        IF ( iCh == 2 ) ChemicalDiff = -ChemicalDiff
        DO iE2 = 1, nE
          SecondBin = (iS2 - 1) * nE + iE2
          DO iE1 = 1, nE
            FirstBin = (iS1 - 1) * nE + iE1
            RawLoss  = CanonicalIMD(iE1,iE2,iCh)
            IF ( RawLoss == 0.0_DP ) CYCLE
            IF ( RawLoss < 0.0_DP ) RETURN
            IF ( .NOT. (ValidOdds(FirstBin) .AND. ValidOdds(SecondBin)) ) THEN
              Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) = 0.0_DP
              Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = RawLoss
              CYCLE
            END IF
            LogPhysicalRatio = (ChemicalDiff - Energy(iE1) - Energy(iE2)) * InvThermal
            LogDiscreteRatio = LogOdds(FirstBin) + LogOdds(SecondBin)
            ! Fast inactive-bound path: when LogPhysicalRatio >= LogDiscreteRatio,
            ! SelectedLogLoss == LOG(RawLoss), avoiding LOG and two EXP calls
            ! whenever the product RawLoss * Odds(FirstBin) * Odds(SecondBin) is in normal range.
            IF ( LogPhysicalRatio >= LogDiscreteRatio ) THEN
              GainCandidate = ( RawLoss * OddsBin(FirstBin) ) * OddsBin(SecondBin)
              IF ( GainCandidate > 0.0_DP .AND. IsFiniteDP(GainCandidate) ) THEN
                Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) = GainCandidate
                Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = RawLoss
                CYCLE
              END IF
            END IF
            LogLoss          = LOG(RawLoss)
            LogGain          = LogLoss + LogPhysicalRatio
            SelectedLogLoss  = MIN( LogLoss, LogGain - LogDiscreteRatio )
            SelectedLogGain  = SelectedLogLoss + LogDiscreteRatio
            IF ( MAX(SelectedLogGain, SelectedLogLoss) > LogMaxDP ) RETURN
            Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD) = EXP(SelectedLogGain)
            Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD) = EXP(SelectedLogLoss)
          END DO
        END DO
      END DO
    END IF

    Error = 0
  END SUBROUTINE BoundMuonCollisionCoefficients

END MODULE TwoMoment_CollisionCoefficientsModule
