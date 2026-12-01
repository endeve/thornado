MODULE TwoMoment_CollisionCoefficientsModule
  !  coefficient adapter beside the existing neutrino-matter owner.
  ! Design v2 allows separate  compilation units. This module owns
  ! no nonlinear iteration, independent limiter or microscopic integrator.
  USE KindModule, ONLY: DP,Pi
  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
  USE RadiationFieldsModule, ONLY: iNuE,iNuE_Bar
  USE UnitsModule, ONLY: Gram,Centimeter,MeV,Kelvin,BoltzmannConstant
  USE PhysicalConstantsModule, ONLY: AvogadroConstantMKS,SpeedOfLightCGS,hbarMeVs
  USE EquationOfStateModule_TABLE, ONLY: ComputeHeavyMassFraction_TABLE,ComputeHeavyMassNumber_TABLE, &
    ComputeNeutronChemicalPotential_TABLE,ComputeProtonChemicalPotential_TABLE,ComputeElectronChemicalPotential_TABLE, &
    ComputeMuonChemicalPotential_TABLE,ComputeNeutronEffectiveMass_TABLE,ComputeProtonEffectiveMass_TABLE, &
    ComputeNeutronSelfEnergy_TABLE,ComputeProtonSelfEnergy_TABLE,Eos_MinD,Min_D,Max_D,Min_T,Max_T,Min_Y,Max_Y, &
    ComputeProtonMassFraction_TABLE,ComputeNeutronMassFraction_TABLE,ComputeSpecificInternalEnergy_TABLE, &
    ComputeTemperatureFromSpecificInternalEnergy_TABLE
  USE OpacityModule_TABLE, ONLY: NuclearCaptureWorkspaceType,ComputeNuclearCaptureSpectrum, &
    FermiDirac_Scalar,DivideByFermiDirac,FermiScalingInRange,GetCollisionKernelScale, &
    ComputeEmAbIsoTables,InitializeNuclearCaptureWorkspace,FinalizeNuclearCaptureWorkspace, &
    EmAb_Muon_Method,MuonCCCorrections,MuonCC_QuadratureNodes,MuonCC_QuadratureWeights,nE_Muon_2D, &
    ComputeAlignedOpacityTable,NNS_Xi_Nu_N,NNS_Xi_Nu_P,NNS_Xi_NuBar_N,NNS_Xi_NuBar_P
  USE NeutrinoOpacitiesComputationModule, ONLY: DiscreteScatteringBalance
  USE wlChargedLeptonScatteringTableModule, ONLY: InterpolateElectronScatteringTable,InterpolateMuonScatteringTable
  USE wlLeptonicOpacityTableModule, ONLY: LookupMixedLeptonKernels
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: CalculateAllPhout
  USE wlEosConstantsModule, ONLY: mmu
  USE wlSemiLeptonicOpacityModule2D, ONLY: OpacityCC2D
  USE DiscreteEquilibriumModule, ONLY: LimitEquilibriumValues
  USE wlOpacityFieldsModule, ONLY: iNeutron_NNS,iProton_NNS
  USE wlNeutralCurrentCorrectionsModule, ONLY: ComputeNCManyBodyCorrection
  USE TwoMoment_DiscreteCollisionModule_OrderV, ONLY: BalanceEmissionCoefficient,AssembleReactionCoefficients,IsFiniteCollisionInput
  USE TwoMoment_CollisionTypesModule,ONLY:CollisionReactionsType, &
    CollisionPointType,CollisionRatesType,CollisionStageType, &
    CollisionRequestType,CollisionEvaluationType,CollisionStatusType
  USE TwoMoment_CollisionTypesModule, ONLY: nC,iC_Iso,iC_NES,iC_NMS,CollisionProcessIndex
  USE NeutrinoLeptonInteractionsModule, ONLY: iLFE_Nu_Forward,iLFE_Nu_Reverse, &
    iLFE_Nub_Forward,iLFE_Nub_Reverse,iLFC_Nu_Forward,iLFC_Nu_Reverse, &
    iLFC_Nub_Forward,iLFC_Nub_Reverse,iIMD_Nu_Forward,iIMD_Nub_Forward
  IMPLICIT NONE
  PRIVATE
  ! WeakLib mixed-lepton process mapping used by Phi_LFE_F/R, Phi_LFC_F/R
  ! and Phi_IMD_F. The existing library exposes numeric process selection;
  ! these physical names bind that selection once for this adapter.
  INTEGER,PARAMETER :: nMixedLeptonProcesses=iIMD_Nub_Forward-iLFE_Nu_Forward+1
  TYPE, PUBLIC :: ChargedLeptonWorkspaceType
    REAL(DP),ALLOCATABLE :: Kernel(:,:,:,:)
  END TYPE ChargedLeptonWorkspaceType
  TYPE, PUBLIC :: LeptonKernelWorkspaceType
    ! Optional TABLE scratch only. Direct opacity/EOS routines and final kernels use
    ! caller-owned output arrays. Allocate only the selected table families.
    TYPE(ChargedLeptonWorkspaceType)::Scattering
    REAL(DP),ALLOCATABLE :: Flavor(:,:,:,:)
  END TYPE LeptonKernelWorkspaceType
  TYPE, PUBLIC :: NNSWorkspaceType
    ! One raw energy-aligned kernel, shared by neutron/proton assembly.
    REAL(DP), ALLOCATABLE :: Kernel(:,:)
  END TYPE NNSWorkspaceType
  TYPE, PUBLIC :: SpectralCoefficientWorkspaceType
    ! Frozen per-point stage configuration and reusable opacity/EOS routines scratch.
    ! Process order: NNS,NES,Pair,NuPair,Brem,NMS,LFE,LFC,IMD.
    ! EmAb/EC/Iso remain separate, not silently enabled here.
    LOGICAL::Enabled(9)=.FALSE.,GeneralNES=.FALSE.,UseLeptonTables(5)=.FALSE.
    LOGICAL::NNSWeakMagnetism=.FALSE.,NNSManyBody=.FALSE.
    REAL(DP),ALLOCATABLE::Energy(:),OpacityWeights(:),Couplings(:,:),NuPairCouplings(:,:)
    REAL(DP),ALLOCATABLE :: Kernel(:,:,:), &
      BremScratch(:,:,:)
    REAL(DP),ALLOCATABLE :: Scattering(:,:,:,:)
    REAL(DP),ALLOCATABLE :: Flavor(:,:,:,:)
    REAL(DP),ALLOCATABLE :: Diagonal(:,:,:)
    REAL(DP),ALLOCATABLE :: Canonical(:)
    ! Lazy raw gain storage for represented-zero scattering targets. For
    ! NNS/NES/NMS both raw directions remain meaningful even when F0/F0 is
    ! undefined. Positive-target queries never allocate or copy these arrays.
    REAL(DP),ALLOCATABLE :: BothZeroGain(:)
    ! Lazy raw loss for LFE/LFC when the first represented target is zero.
    ! The existing microscopic reverse process supplies this value; no
    ! positive-target query allocates it or changes canonical normalization.
    REAL(DP),ALLOCATABLE :: ZeroTargetLoss(:)
    ! Same-state nominal raw coefficients, before discrete balance. Material
    ! and CoefficientWeight are exact keys; process/grid/table choices are
    ! fixed by this workspace's initialization. Actions are never cached here.
    REAL(DP) :: CanonicalMaterial(4)=0.0_DP
    REAL(DP),ALLOCATABLE :: CanonicalWeights(:)
    LOGICAL :: CanonicalReady=.FALSE.
    LOGICAL,ALLOCATABLE::KnownGain(:),KnownLoss(:)
    ! Immutable raw-kernel mapping for the configured energy/species/process
    ! layout. Density-dependent CoefficientWeight remains owned by Reactions.
    INTEGER :: ProcessFirst(9)=1,ProcessLast(9)=0
    INTEGER,ALLOCATABLE :: KernelEnergy(:,:),KernelComponents(:,:),KernelTerms(:)
    REAL(DP),ALLOCATABLE :: KernelCouplings(:,:)
    TYPE(NNSWorkspaceType)::NNS
    TYPE(LeptonKernelWorkspaceType)::Leptons
    ! Separate exact keys for each immutable table component.
    ! NNS: neutron/proton; NES/Pair/NuPair: original I/II components;
    ! Brem: proton/neutron/mixed composition contributions, in their existing order.
    ! Each owner stores its two table-axis slopes, not new physical processes.
  END TYPE SpectralCoefficientWorkspaceType
  TYPE, PUBLIC :: EmAbECIsoWorkspaceType
    ! Frozen stage choices: electron EmAb, method-2 muon EmAb, EC, Iso.
    LOGICAL::Enabled(4)=.FALSE.
    INTEGER::nSpecies=0
    INTEGER,ALLOCATABLE::EnergyCell(:)
    REAL(DP),ALLOCATABLE::Energy(:),EnergyMeV(:),EnergyFraction(:),ElementWidthsMeV(:),NodeWeights(:)
    REAL(DP),ALLOCATABLE :: ElectronChi(:,:)
    REAL(DP),ALLOCATABLE :: Iso(:,:,:)
    REAL(DP),ALLOCATABLE :: MuonChi(:,:)
    REAL(DP),ALLOCATABLE :: CaptureChi(:)
    TYPE(NuclearCaptureWorkspaceType)::Capture
  END TYPE EmAbECIsoWorkspaceType
  TYPE, PUBLIC :: CollisionRateWorkspaceType
    ! Separate child opacity/EOS routines ownership and shared spectral outputs. Never
    ! pass a workspace together with its own component as an aliased output.
    TYPE(EmAbECIsoWorkspaceType)::EmAbECIso
    TYPE(SpectralCoefficientWorkspaceType)::Spectral
    REAL(DP),ALLOCATABLE :: SpectralSigma(:)
    ! Exact shared limited-target preparation. Ratios are dimensionless and
    ! depend only on TargetValues/Vacancies and this fixed event layout.
    ! Physical kernels and their material actions are always evaluated afresh.
    REAL(DP),ALLOCATABLE :: BalanceRatio(:),BalanceTargets(:),BalanceVacancies(:)
    LOGICAL :: BalanceReady=.FALSE.
  END TYPE CollisionRateWorkspaceType
  PUBLIC :: EvaluateCoefficients, InitializeCollisionRateWorkspace, FinalizeCollisionRateWorkspace
CONTAINS
  SUBROUTINE EvaluateCoefficients(Stage,Material,Request,Workspace,Evaluation,Status)
    ! Recover the candidate temperature with the existing EOS when requested, then evaluate its equilibrium and coefficients.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material=(T,Ye,Ym,beta1:3), with native temperature, fractions and orthonormal beta=v/c; Stage supplies rho.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(CollisionStageType),INTENT(in) :: Stage
    REAL(DP),INTENT(in) :: Material(6)
    TYPE(CollisionRequestType),INTENT(in) :: Request
    TYPE(CollisionRateWorkspaceType),INTENT(inout) :: Workspace
    TYPE(CollisionEvaluationType),INTENT(inout) :: Evaluation
    TYPE(CollisionStatusType),INTENT(out) :: Status
    REAL(DP) :: RecoveredMaterial(6)
    INTEGER :: Error
    ! Nuclear EC owns stage-frozen incoming reference cells. Refresh these
    ! physical references for every stage/spatial point before any reuse.
    Workspace%EmAbECIso%Capture%UseIncomingReference=.TRUE.
    Workspace%EmAbECIso%Capture%ReferenceTemperature=Stage%IncomingMaterial(2)
    Workspace%EmAbECIso%Capture%ReferenceElectronFraction=Stage%IncomingMaterial(3)
    RecoveredMaterial=Material
    IF(Request%RecoverTemperature)THEN
      CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE(Stage%IncomingMaterial(1),Request%SpecificEnergy, &
        Material(2),Material(3),RecoveredMaterial(1),Material(1),Error)
      IF(Error /= 0)THEN
        Status=CollisionStatusType()
        Status%Code=Error
        Status%Operation='existing EOS temperature recovery'
        Status%Reason='The conserved material candidate could not be inverted by the existing EOS routine.'
        RETURN
      END IF
    END IF
    CALL EvaluateCoefficientsAtTemperature(Stage,RecoveredMaterial,Request,Workspace,Evaluation,Status)
    Evaluation%RecoveredTemperature=RecoveredMaterial(1)
  END SUBROUTINE EvaluateCoefficients
  SUBROUTINE EvaluateCoefficientsAtTemperature(Stage,Material,Request,Workspace,Evaluation,Status)
    ! Evaluate the same-state EOS-dependent limited equilibrium and selected physical collision coefficients.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material=(T,Ye,Ym,beta1:3), with native temperature, fractions and orthonormal beta=v/c; Stage supplies rho.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(CollisionStageType),INTENT(in)::Stage
    REAL(DP),INTENT(in) :: Material(6)
    TYPE(CollisionRequestType),INTENT(in)::Request
    TYPE(CollisionRateWorkspaceType),INTENT(inout)::Workspace
    TYPE(CollisionEvaluationType),INTENT(inout)::Evaluation
    TYPE(CollisionStatusType),INTENT(out)::Status
    REAL(DP) :: StateMaterial(4)
    REAL(DP)::CellMeans(SIZE(Stage%Energy,2),Stage%nSpecies)
    REAL(DP) :: f0_Max
    INTEGER :: Error, &
      nBins
    Status=CollisionStatusType()
    Status%PointIndex=Stage%PointIndex
    Status%Operation='physical EOS, limited target and coefficient evaluation'
    Status%Reason='Invalid or unallocated  stage/evaluation storage.'
    ! sec:derivatives/same-base reuse: the nonlinear owner requests this only
    ! for an unchanged accepted state. Trial queries always replace values.
    ! Keep the caller-owned rates; shared opacity/EOS routines scratch is not a value cache.
      Evaluation%ValuesReady=.FALSE.
      Evaluation%EquilibriumReady=.FALSE.
      Evaluation%RatesReady=.FALSE.
      Evaluation%ActualCoefficients=.FALSE.
    nBins=Stage%nEnergy*Stage%nSpecies
    IF((nBins<1).OR.((Stage%nDOFE/=SIZE(Stage%Energy,1)).OR.(Stage%nDOFX<1)))RETURN
    IF((.NOT.(ALLOCATED(Evaluation%Point%TargetValues))).OR.(.NOT.(ALLOCATED(Evaluation%Point%Vacancies))))RETURN
    IF((SIZE(Evaluation%Point%TargetValues)/=nBins).OR.(SIZE(Evaluation%Point%Vacancies)/=nBins))RETURN
    IF(.NOT.(ALLOCATED(Evaluation%StructuralTargetZero)))RETURN
    IF(SIZE(Evaluation%StructuralTargetZero)/=nBins)RETURN
    StateMaterial=[Stage%IncomingMaterial(1),Material(1:3)]
    ! Use the existing dimensionless equilibrium bound, also used inside
    ! ComputeDiscreteTarget. EPSILON(1.0_DP) keeps Point%Vacancies
    ! positive at saturation; Stage%Cap remains the physical radiation cap.
    f0_Max=MIN(Stage%Cap,1.0_DP-EPSILON(1.0_DP))
    ! sec:derivatives: the existing EOS returns every energy partial from
    ! one interpolation. No material transfer is reconstructed here; the
    ! nonlinear stage owns its independent MatterTransfer increments.
    IF((StateMaterial(1)<Min_D).OR.((StateMaterial(1)>Max_D).OR.((Material(1)<Min_T).OR.((Material(1)>Max_T).OR.((Material(2)+Material(3)<Min_Y).OR.((Material(2)+Material(3)>Max_Y).OR.(DOT_PRODUCT(Material(4:6),Material(4:6))>=1.0_DP)))))))THEN
      CALL EvaluationFailure(2,'Material state is outside the EOS or velocity domain.')
      RETURN
    END IF
    Evaluation%SpecificEnergy=Request%SpecificEnergy
    IF((Request%NeedEquilibrium).OR.(Request%NeedMicrophysics))THEN
      Status%TargetEvaluations=Status%TargetEvaluations+1
        CALL ComputeDiscreteTarget(StateMaterial, &
      Stage%Energy, &
      Stage%QuadratureWeights, &
      Stage%Reconstruction, &
      Stage%ActiveMatter(1), &
      Stage%ActiveMatter(2), &
      Stage%Cap, &
      Evaluation%Point, &
      CellMeans, &
      Error, &
      MuonChemicalPotential_Option=Evaluation%MuonChemicalPotential, &
      MuonZeroCapacity_Option=Evaluation%MuonZeroCapacity)
      IF(Error /= 0)THEN
        CALL EvaluationFailure(Error,'Limited equilibrium evaluation failed.')
        RETURN
      END IF
      Evaluation%EquilibriumReady=.TRUE.
      ! A numerical underflow is NOT a structural target zero. The current
      ! target owner does not yet export a physical zero-support flag.
      Evaluation%StructuralTargetZero=.FALSE.
    END IF
    IF(Request%NeedMicrophysics)THEN
      Status%CoefficientEvaluations=Status%CoefficientEvaluations+1
      CALL ComputeCollisionRates(StateMaterial,Stage%Reactions,Evaluation%Point,Evaluation%StructuralTargetZero, &
        Workspace,Evaluation%Rates,Error)
      IF(Error /= 0)THEN
        CALL EvaluationFailure(Error,'Physical coefficient evaluation failed.')
        RETURN
      END IF
      Evaluation%RatesReady=.TRUE.
      Evaluation%ActualCoefficients=.TRUE.
    END IF
    Evaluation%ValuesReady=.TRUE.
    Status%Code=0
    Status%Reason='Physical values/actions available; upstream roundoff and branch qualification are reported separately.'
  CONTAINS
    SUBROUTINE EvaluationFailure(FailureCode,Reason)
      ! ComputeCoefficients-local status assignment; preserve counts and physical operation.
      ! FailureCode/Reason set host Status without aborting or asserting completeness.
      ! Called by actual EOS, target or coefficient failure branches; no input,
      ! physical equation, tolerance or accepted nonlinear state is modified.
      INTEGER,INTENT(in)::FailureCode
      CHARACTER(*),INTENT(in)::Reason
      Status%Code=FailureCode
      Status%Reason=Reason
    END SUBROUTINE EvaluationFailure
  END SUBROUTINE EvaluateCoefficientsAtTemperature

  SUBROUTINE InitializeCollisionRateWorkspace (Reactions, &
      Energy, &
      OpacityWeights, &
      Couplings, &
      NuPairCouplings, &
      SpectralEnabled, &
      GeneralNES, &
      UseLeptonTables, &
      NNSWeakMagnetism, &
      NNSManyBody, &
      EnergyCell, &
      EnergyFraction, &
      ElementWidthsMeV, &
      NodeWeights, &
      EmAbECIsoEnabled, &
      Workspace, &
      Error)
    ! Allocate reusable coefficient storage for the fixed reaction layout, process masks and spectral grid.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(CollisionReactionsType),INTENT(in)::Reactions
    REAL(DP),INTENT(in)::Energy(:),OpacityWeights(:),Couplings(:,:),NuPairCouplings(:,:)
    REAL(DP),INTENT(in)::EnergyFraction(:),ElementWidthsMeV(:),NodeWeights(:)
    INTEGER,INTENT(in)::EnergyCell(:)
    LOGICAL,INTENT(in)::SpectralEnabled(9),GeneralNES,UseLeptonTables(5),NNSWeakMagnetism,NNSManyBody,EmAbECIsoEnabled(4)
    TYPE(CollisionRateWorkspaceType),INTENT(inout)::Workspace
    INTEGER,INTENT(out)::Error
    INTEGER::nBins,nReactions,AllocationError
    CALL FinalizeCollisionRateWorkspace(Workspace)
    CALL InitializeSpectralCoefficientWorkspace(Energy, &
      OpacityWeights, &
      Reactions, &
      SpectralEnabled, &
      GeneralNES, &
      UseLeptonTables, &
      Couplings, &
      NuPairCouplings, &
      NNSWeakMagnetism, &
      NNSManyBody, &
      Workspace%Spectral, &
      Error)
    IF(Error /= 0)RETURN
    CALL InitializeEmAbECIsoWorkspace(Reactions%nSpecies, &
      Energy, &
      EnergyCell, &
      EnergyFraction, &
      ElementWidthsMeV, &
      NodeWeights, &
      EmAbECIsoEnabled, &
      Workspace%EmAbECIso, &
      Error)
    IF(Error /= 0)THEN
      CALL FinalizeCollisionRateWorkspace(Workspace)
      RETURN
    END IF
    nBins=SIZE(Energy)*Reactions%nSpecies
    nReactions=SIZE(Reactions%Process)
    ALLOCATE(Workspace%SpectralSigma(nBins), &
             Workspace%BalanceRatio(SIZE(Reactions%Process)), &
             Workspace%BalanceTargets(nBins), &
             Workspace%BalanceVacancies(nBins), &
             STAT=AllocationError)
    IF(AllocationError/=0)THEN
      CALL FinalizeCollisionRateWorkspace(Workspace)
      Error=5
      RETURN
    END IF
    Workspace%BalanceReady=.FALSE.
    Error=0
  END SUBROUTINE InitializeCollisionRateWorkspace
  SUBROUTINE FinalizeCollisionRateWorkspace(Workspace)
    ! Release the coefficient workspace and its owned child storage; safe after partial initialization.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(CollisionRateWorkspaceType),INTENT(inout)::Workspace
    IF(ALLOCATED(Workspace%BalanceRatio))DEALLOCATE(Workspace%BalanceRatio)
    IF(ALLOCATED(Workspace%BalanceTargets))DEALLOCATE(Workspace%BalanceTargets)
    IF(ALLOCATED(Workspace%BalanceVacancies))DEALLOCATE(Workspace%BalanceVacancies)
    Workspace%BalanceReady=.FALSE.
    CALL FinalizeEmAbECIsoWorkspace(Workspace%EmAbECIso)
    CALL FinalizeSpectralCoefficientWorkspace(Workspace%Spectral)
    IF(ALLOCATED(Workspace%SpectralSigma))DEALLOCATE(Workspace%SpectralSigma)
  END SUBROUTINE FinalizeCollisionRateWorkspace
  SUBROUTINE ComputeCollisionRates (Material, &
      Reactions, &
      Point, &
      StructuralZero, &
      Workspace, &
      Rates, &
      Error, &
      FailedEvent_Option)
    ! Assemble EmAb/EC/Iso and spectral coefficients once at the supplied material state and limited equilibrium.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Material(4)
    TYPE(CollisionReactionsType),INTENT(in)::Reactions
    TYPE(CollisionPointType),INTENT(in)::Point
    LOGICAL,INTENT(in)::StructuralZero(:)
    TYPE(CollisionRateWorkspaceType),INTENT(inout)::Workspace
    TYPE(CollisionRatesType),INTENT(inout)::Rates
    INTEGER,INTENT(out)::Error
    INTEGER,INTENT(out),OPTIONAL::FailedEvent_Option
    REAL(DP) :: Terms(2)
    INTEGER::nBins,nReactions,iBin
    LOGICAL :: ReuseRatio
    Error=1
    IF(PRESENT(FailedEvent_Option))FailedEvent_Option=0
    IF((.NOT.(ALLOCATED(Reactions%Process))).OR.(.NOT.(ALLOCATED(Workspace%SpectralSigma))))RETURN
    nBins=SIZE(Workspace%SpectralSigma)
    nReactions=SIZE(Reactions%Process)
    IF((SIZE(StructuralZero)/=nBins).OR.(nBins/=Reactions%nEnergy*Reactions%nSpecies))RETURN
    IF((.NOT.(ALLOCATED(Rates%Chi))).OR.((.NOT.(ALLOCATED(Rates%Sigma))).OR.((.NOT.(ALLOCATED(Rates%Gain))).OR.(.NOT.(ALLOCATED(Rates%Loss))))))RETURN
    IF((SIZE(Rates%Chi)/=nBins).OR.((SIZE(Rates%Sigma)/=nBins).OR.((SIZE(Rates%Gain)/=nReactions).OR.(SIZE(Rates%Loss)/=nReactions))))RETURN
    IF((.NOT.(ALLOCATED(Point%TargetValues))).OR.(.NOT.(ALLOCATED(Point%Vacancies))))RETURN
    IF((SIZE(Point%TargetValues)/=nBins).OR.(SIZE(Point%Vacancies)/=nBins))RETURN
    ReuseRatio=.FALSE.
    IF(Workspace%BalanceReady)ReuseRatio=ALL(Workspace%BalanceTargets==Point%TargetValues) &
      .AND.ALL(Workspace%BalanceVacancies==Point%Vacancies)
    ! Invalidate before a changed-target query: a partial failure must never
    ! leave mixed ratios available under the previous target key.
    IF(.NOT.(ReuseRatio))Workspace%BalanceReady=.FALSE.
      CALL ComputeEmAbECIsoCoefficients(Material,Point,Workspace%EmAbECIso,Rates%Chi,Rates%Sigma,Error)
      IF(Error /= 0)RETURN
      IF(ALLOCATED(Rates%SigmaByProcess))THEN
        Rates%SigmaByProcess=0.0_DP
        Rates%SigmaByProcess(:,iC_Iso)=Rates%Sigma
        CALL ComputeSpectralCoefficients(Material,Reactions,Point,StructuralZero,Workspace%Spectral, &
          Rates%Gain,Rates%Loss,Workspace%SpectralSigma,Error, &
          FailedEvent_Option=FailedEvent_Option,BalanceRatio_Option=Workspace%BalanceRatio, &
          ReuseRatio_Option=ReuseRatio,SigmaByProcess_Option=Rates%SigmaByProcess)
      ELSE
        CALL ComputeSpectralCoefficients(Material,Reactions,Point,StructuralZero,Workspace%Spectral, &
          Rates%Gain,Rates%Loss,Workspace%SpectralSigma,Error, &
          FailedEvent_Option=FailedEvent_Option,BalanceRatio_Option=Workspace%BalanceRatio, &
          ReuseRatio_Option=ReuseRatio)
      END IF
    IF(Error /= 0)RETURN
    Workspace%BalanceTargets=Point%TargetValues
    Workspace%BalanceVacancies=Point%Vacancies
    Workspace%BalanceReady=.TRUE.
    DO iBin=1,nBins
      Terms=[Rates%Sigma(iBin),Workspace%SpectralSigma(iBin)]
      Rates%Sigma(iBin) = SUM(Terms)
      Error = 0
    END DO
    Rates%PreserveIMDProduction=Point%BoundMuonCoefficients
    IF(Point%BoundMuonCoefficients)THEN
      CALL BoundMuonCollisionCoefficients(Reactions,Point,Workspace%Spectral%Energy, &
                                          Workspace%Spectral%Canonical,Rates,Error)
      IF(Error /= 0)RETURN
    END IF
    Error=0
  END SUBROUTINE ComputeCollisionRates
  SUBROUTINE InitializeEmAbECIsoWorkspace (nSpecies, &
      Energy, &
      EnergyCell, &
      EnergyFraction, &
      ElementWidthsMeV, &
      NodeWeights, &
      Enabled, &
      Workspace, &
      Error)
    ! Allocate only the selected electron EmAb, muon EmAb, nuclear EC and Iso value storage.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::nSpecies,EnergyCell(:)
    REAL(DP),INTENT(in)::Energy(:),EnergyFraction(:),ElementWidthsMeV(:),NodeWeights(:)
    LOGICAL,INTENT(in)::Enabled(4)
    TYPE(EmAbECIsoWorkspaceType),INTENT(inout)::Workspace
    INTEGER,INTENT(out)::Error
    INTEGER::nEnergy,nElements,AllocationError
    Error=1
    nEnergy=SIZE(Energy)
    IF((nEnergy<1).OR.((nSpecies<2).OR.((nSpecies>6).OR.(MOD(nSpecies,2)/=0))))RETURN
    IF((Enabled(2)).AND.(nSpecies<4))RETURN
    IF((SIZE(EnergyCell)/=nEnergy).OR.(SIZE(EnergyFraction)/=nEnergy))RETURN
    IF((.NOT.(ALL(IsFiniteCollisionInput(Energy)))).OR.(ANY(Energy<=0.0_DP)))RETURN
    IF(ANY(Enabled([1,4])))THEN
      IF((ANY(EnergyCell<1)).OR.((ANY(EnergyFraction<0.0_DP)).OR.(ANY(EnergyFraction>1.0_DP))))RETURN
    END IF
    nElements=SIZE(ElementWidthsMeV)
    IF(Enabled(3))THEN
      IF((nElements<1).OR.(SIZE(NodeWeights)<1))RETURN
      IF(nEnergy/=nElements*SIZE(NodeWeights))RETURN
      IF((ANY(ElementWidthsMeV<=0.0_DP)).OR.(ANY(NodeWeights<=0.0_DP)))RETURN
    END IF
    CALL FinalizeEmAbECIsoWorkspace(Workspace)
    Workspace%Enabled=Enabled
    Workspace%nSpecies=nSpecies
    ALLOCATE(Workspace%Energy(nEnergy), &
             STAT=AllocationError)
    IF(AllocationError/=0)GOTO 900
    Workspace%Energy=Energy
    IF(ANY(Enabled([1,4])))THEN
      ALLOCATE(Workspace%EnergyCell(nEnergy),Workspace%EnergyFraction(nEnergy), &
               Workspace%ElectronChi(nEnergy,2), &
               Workspace%Iso(nEnergy,2,2), &
               STAT=AllocationError)
      IF(AllocationError/=0)GOTO 900
      Workspace%EnergyCell=EnergyCell
      Workspace%EnergyFraction=EnergyFraction
    END IF
    IF(Enabled(2))THEN
      ALLOCATE(Workspace%MuonChi(nEnergy,2), &
               STAT=AllocationError)
      IF(AllocationError/=0)GOTO 900
    END IF
    IF(Enabled(3))THEN
      ALLOCATE(Workspace%EnergyMeV(nEnergy), &
               Workspace%ElementWidthsMeV(nElements), &
               Workspace%NodeWeights(SIZE(NodeWeights)), &
               Workspace%CaptureChi(nEnergy), &
               STAT=AllocationError)
      IF(AllocationError/=0)GOTO 900
      Workspace%EnergyMeV=Energy/MeV
      Workspace%ElementWidthsMeV=ElementWidthsMeV
      Workspace%NodeWeights=NodeWeights
      CALL InitializeNuclearCaptureWorkspace(nEnergy,nElements,Workspace%Capture,Error)
      IF(Error /= 0)THEN
        CALL FinalizeEmAbECIsoWorkspace(Workspace)
        RETURN
      END IF
    END IF
    Error=0
    RETURN
900 CONTINUE
    CALL FinalizeEmAbECIsoWorkspace(Workspace)
    Error=5
  END SUBROUTINE InitializeEmAbECIsoWorkspace
  SUBROUTINE FinalizeEmAbECIsoWorkspace(Workspace)
    ! Release EmAb/EC/Iso scratch owned by this workspace; global opacity tables remain loaded.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(EmAbECIsoWorkspaceType),INTENT(inout)::Workspace
    CALL FinalizeNuclearCaptureWorkspace(Workspace%Capture)
    IF(ALLOCATED(Workspace%Energy))DEALLOCATE(Workspace%Energy)
    IF(ALLOCATED(Workspace%EnergyMeV))DEALLOCATE(Workspace%EnergyMeV)
    IF(ALLOCATED(Workspace%EnergyCell))DEALLOCATE(Workspace%EnergyCell)
    IF(ALLOCATED(Workspace%EnergyFraction))DEALLOCATE(Workspace%EnergyFraction)
    IF(ALLOCATED(Workspace%ElementWidthsMeV))DEALLOCATE(Workspace%ElementWidthsMeV)
    IF(ALLOCATED(Workspace%NodeWeights))DEALLOCATE(Workspace%NodeWeights)
    IF(ALLOCATED(Workspace%ElectronChi))DEALLOCATE(Workspace%ElectronChi)
    IF(ALLOCATED(Workspace%Iso))DEALLOCATE(Workspace%Iso)
    IF(ALLOCATED(Workspace%MuonChi))DEALLOCATE(Workspace%MuonChi)
    IF(ALLOCATED(Workspace%CaptureChi))DEALLOCATE(Workspace%CaptureChi)
    Workspace%Enabled=.FALSE.
    Workspace%nSpecies=0
  END SUBROUTINE FinalizeEmAbECIsoWorkspace
  SUBROUTINE ComputeEmAbECIsoCoefficients (Material, &
      Point, &
      Workspace, &
      Chi, &
      Sigma, &
      Error)
    ! Evaluate configured EmAb, nuclear EC and Iso values using the existing physical owners and one supplied equilibrium.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Material(4)
    TYPE(CollisionPointType),INTENT(in)::Point
    TYPE(EmAbECIsoWorkspaceType),INTENT(inout)::Workspace
    REAL(DP),INTENT(out)::Chi(:),Sigma(:)
    INTEGER,INTENT(out)::Error
    REAL(DP) :: Terms(2)
    INTEGER::nEnergy,nBins,iEnergy,iSpecies,iChiral,iBin
    Chi=0.0_DP
    Sigma=0.0_DP
    Error=1
    IF(.NOT.(ALLOCATED(Workspace%Energy)))RETURN
    nEnergy=SIZE(Workspace%Energy)
    nBins=nEnergy*Workspace%nSpecies
    IF((SIZE(Chi)/=nBins).OR.(SIZE(Sigma)/=nBins))RETURN
    IF(.NOT.(ANY(Workspace%Enabled)))THEN
      Error=0
      RETURN
    END IF
    IF(ANY(Workspace%Enabled([1,4])))THEN
        CALL ComputeEmAbIsoTables( &
          D=Material(1), &
          T=Material(2), &
          Ye=Material(3), &
          Ym=Material(4), &
          EnergyCell=Workspace%EnergyCell, &
          EnergyFraction=Workspace%EnergyFraction, &
          IncludeElectron=Workspace%Enabled(1), &
          IncludeIso=Workspace%Enabled(4), &
          ChiElectron=Workspace%ElectronChi, &
          PhiIso=Workspace%Iso, &
          Error=Error)
      IF(Error /= 0)RETURN
      IF(Workspace%Enabled(1))THEN
        DO iChiral=1,2
          Chi((iChiral-1)*nEnergy+1:iChiral*nEnergy)=Workspace%ElectronChi(:,iChiral)
        END DO
      END IF
    END IF
    IF(Workspace%Enabled(2))THEN
        CALL ComputeMuonEmAb(Workspace%Energy,Material,.TRUE.,Workspace%MuonChi,Error)
      IF(Error /= 0)RETURN
      DO iChiral=1,2
        Chi((iChiral+1)*nEnergy+1:(iChiral+2)*nEnergy)=Workspace%MuonChi(:,iChiral)
      END DO
    END IF
    IF(Workspace%Enabled(3))THEN
      Error=1
      IF(.NOT.(ALLOCATED(Point%TargetValues)))RETURN
      IF(SIZE(Point%TargetValues)/=nBins)RETURN
        CALL ComputeNuclearCaptureCoefficients(Material=Material,Enabled=.TRUE., &
                                                      NodeEnergies=Workspace%EnergyMeV,ElementWidths=Workspace%ElementWidthsMeV, &
                                                      NodeWeights=Workspace%NodeWeights,TargetValues=Point%TargetValues(1:nEnergy), &
                                                      Work=Workspace%Capture,Chi=Workspace%CaptureChi,Error=Error)

      IF(Error /= 0)RETURN
      DO iEnergy=1,nEnergy
        Terms=[Chi(iEnergy),Workspace%CaptureChi(iEnergy)]
        Chi(iEnergy) = SUM(Terms)
        Error = 0
      END DO
    END IF
    IF(Workspace%Enabled(4))THEN
      DO iSpecies=1,Workspace%nSpecies
      DO iEnergy=1,nEnergy
        iChiral=1+MOD(iSpecies+1,2)
        iBin=(iSpecies-1)*nEnergy+iEnergy
        Terms(1) =PRODUCT([4.0_DP*Pi,Workspace%Energy(iEnergy),Workspace%Energy(iEnergy), &
                           Workspace%Iso(iEnergy,iChiral,1)])
        Error = 0
        Terms(2) =(PRODUCT([-4.0_DP*Pi,Workspace%Energy(iEnergy),Workspace%Energy(iEnergy), &
                            Workspace%Iso(iEnergy,iChiral,2)])) /(PRODUCT([3.0_DP]))
        Error = 0
        Sigma(iBin) = SUM(Terms)
        Error = 0
      END DO
      END DO
    END IF
    Error=0
  END SUBROUTINE ComputeEmAbECIsoCoefficients
  SUBROUTINE InitializeSpectralCoefficientWorkspace (Energy, &
      OpacityWeights, &
      Reactions, &
      Enabled, &
      GeneralNES, &
      UseLeptonTables, &
      Couplings, &
      NuPairCouplings, &
      NNSWeakMagnetism, &
      NNSManyBody, &
      Workspace, &
      Error)
    ! Allocate the selected NNS/NES/Pair/NuPair/Brem/NMS/LFE/LFC/IMD values and immutable reaction-to-kernel mapping.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Energy(:),OpacityWeights(:),Couplings(:,:),NuPairCouplings(:,:)
    TYPE(CollisionReactionsType),INTENT(in)::Reactions
    LOGICAL,INTENT(in)::Enabled(9),GeneralNES,UseLeptonTables(5),NNSWeakMagnetism,NNSManyBody
    TYPE(SpectralCoefficientWorkspaceType),INTENT(inout)::Workspace
    INTEGER,INTENT(out)::Error
    INTEGER::nEnergy,nSpecies,nReactions,AllocationError,iReaction,iProcess,iSpecies,nTerms
    INTEGER :: iFirstEnergy,iSecondEnergy,Components(2)
    REAL(DP) :: TermWeights(2)
    LOGICAL :: UseGeneralNES
    LOGICAL::LeptonEnabled(5),NeedStandardKernels
    INTEGER :: nBremFields
    Error=1
    nEnergy=SIZE(Energy)
    nSpecies=Reactions%nSpecies
    IF((nEnergy<1).OR.((Reactions%nEnergy/=nEnergy).OR.(SIZE(OpacityWeights)/=nEnergy)))RETURN
    IF((nSpecies < 2).OR.((nSpecies > 6).OR.(MOD(nSpecies,2) /= 0)))RETURN
    IF((ANY(Enabled(7:9))).AND.(nSpecies<4))RETURN
    IF((.NOT.(ALLOCATED(Reactions%Process))).OR.(.NOT.(ALLOCATED(Reactions%PreserveGain))))RETURN
    nReactions=SIZE(Reactions%Process)
    IF(SIZE(Reactions%PreserveGain)/=nReactions)RETURN
    IF((.NOT.(ALLOCATED(Reactions%Bins))).OR.((.NOT.(ALLOCATED(Reactions%EnergyPair))).OR.((.NOT.(ALLOCATED(Reactions%SpeciesChannel))).OR.((.NOT.(ALLOCATED(Reactions%CoefficientWeight))).OR.(.NOT.(ALLOCATED(Reactions%IsPair)))))))RETURN
    IF((ANY(SHAPE(Reactions%Bins)/=[2,nReactions])).OR.(ANY(SHAPE(Reactions%EnergyPair)/=[2,nReactions])))RETURN
    IF((SIZE(Reactions%SpeciesChannel)/=nReactions).OR.(SIZE(Reactions%CoefficientWeight)/=nReactions))RETURN
    ! Workspace mappings are built once for this immutable canonical layout.
    ! Also validate imported replay layouts here, before any indexed query.
    IF((ANY(Reactions%Bins<1)).OR.(ANY(Reactions%Bins>nEnergy*nSpecies)))RETURN
    IF(SIZE(Reactions%IsPair)/=nReactions)RETURN
    IF(ANY(Reactions%IsPair.AND.Reactions%PreserveGain))RETURN
    IF(ANY(Reactions%CoefficientWeight<=0.0_DP))RETURN
    IF(nReactions>1)THEN
      IF(ANY(Reactions%Process(2:)<Reactions%Process(:nReactions-1)))RETURN
    END IF
    IF((ANY(Reactions%Process<1)).OR.(ANY(Reactions%Process>9)))RETURN
    IF(ANY(.NOT.Enabled(Reactions%Process)))RETURN
    IF((ANY(SHAPE(Couplings)/=[2,nSpecies])).OR.(ANY(SHAPE(NuPairCouplings)/=[2,nSpecies])))RETURN
    IF((ANY(Energy<=0.0_DP)).OR.((ANY(OpacityWeights<=0.0_DP)).OR.((ANY(Couplings<0.0_DP)).OR.(ANY(NuPairCouplings<0.0_DP)))))RETURN
    IF((Enabled(2)).AND.((UseLeptonTables(1)).AND.(.NOT.(GeneralNES))))RETURN
    CALL FinalizeSpectralCoefficientWorkspace(Workspace)
    Workspace%Enabled=Enabled
    Workspace%GeneralNES=GeneralNES
    LeptonEnabled=[Enabled(2).AND.GeneralNES,Enabled(6:9)]
    Workspace%UseLeptonTables=UseLeptonTables.AND.LeptonEnabled
    Workspace%NNSWeakMagnetism=NNSWeakMagnetism
    Workspace%NNSManyBody=NNSManyBody
    ALLOCATE(Workspace%Energy(nEnergy), &
             Workspace%OpacityWeights(nEnergy), &
             Workspace%Couplings(2,nSpecies), &
             Workspace%NuPairCouplings(2,nSpecies), &
             Workspace%Canonical(nReactions), &
             Workspace%CanonicalWeights(nReactions), &
             Workspace%KnownGain(nReactions), &
             Workspace%KnownLoss(nReactions), &
             Workspace%KernelEnergy(2,nReactions), &
             Workspace%KernelComponents(2,nReactions), &
             Workspace%KernelTerms(nReactions), &
             Workspace%KernelCouplings(2,nReactions), &
             STAT=AllocationError)
    IF(AllocationError/=0)GOTO 900
    Workspace%Energy=Energy
    Workspace%OpacityWeights=OpacityWeights
    Workspace%Couplings=Couplings
    Workspace%NuPairCouplings=NuPairCouplings
    Workspace%KnownGain=Reactions%PreserveGain
    Workspace%KnownLoss=.NOT.Reactions%PreserveGain
    Workspace%ProcessFirst=1
    Workspace%ProcessLast=0
    DO iReaction=1,nReactions
      iProcess=Reactions%Process(iReaction)
      UseGeneralNES=iProcess==2.AND.GeneralNES
      IF(Workspace%ProcessLast(iProcess)==0)Workspace%ProcessFirst(iProcess)=iReaction
      Workspace%ProcessLast(iProcess)=iReaction
      iSpecies=Reactions%SpeciesChannel(iReaction)
      IF((iSpecies<1).OR.(iSpecies>Reactions%nSpecies))RETURN
      iFirstEnergy=MINVAL(Reactions%EnergyPair(:,iReaction))
      iSecondEnergy=MAXVAL(Reactions%EnergyPair(:,iReaction))
      IF((iFirstEnergy<1).OR.(iSecondEnergy>Reactions%nEnergy))RETURN
      IF(iProcess>=7)THEN
        IF(iSpecies>2)RETURN
        iFirstEnergy=Reactions%EnergyPair(2,iReaction)
        iSecondEnergy=Reactions%EnergyPair(1,iReaction)
        IF(iProcess==9)THEN
          iFirstEnergy=Reactions%EnergyPair(1,iReaction)
          iSecondEnergy=Reactions%EnergyPair(2,iReaction)
        END IF
      END IF
      nTerms=1
      Components=[1,1]
      TermWeights=1.0_DP
      SELECT CASE(iProcess)
      CASE(1)
        Components(1)=1+MOD(iSpecies+1,2)
      CASE(2:4)
        IF(UseGeneralNES)THEN
          Components(1)=iSpecies
        ELSE
          nTerms=2
          Components=[1,2]
          TermWeights=Workspace%Couplings(:,iSpecies)
          IF(iProcess==4)TermWeights=Workspace%NuPairCouplings(:,iSpecies)
          IF((iProcess>=3).AND.(Reactions%EnergyPair(2,iReaction)>Reactions%EnergyPair(1,iReaction)))Components=[2,1]
        END IF
      CASE(6)
        Components(1)=iSpecies
      CASE(7,8)
        Components(1)=iSpecies
      CASE(9)
        Components(1)=3-iSpecies
      END SELECT
      Workspace%KernelEnergy(:,iReaction)=[iFirstEnergy,iSecondEnergy]
      Workspace%KernelComponents(:,iReaction)=Components
      Workspace%KernelTerms(iReaction)=nTerms
      Workspace%KernelCouplings(:,iReaction)=TermWeights
    END DO
    IF(Enabled(1))THEN
    END IF
    IF((Enabled(2)).AND.(.NOT.(GeneralNES)))THEN
    END IF
    IF(Enabled(3))THEN
    END IF
    IF(Enabled(4))THEN
    END IF
    IF(Enabled(5))THEN
    END IF
    NeedStandardKernels=Enabled(1).OR.(Enabled(2).AND..NOT.GeneralNES).OR.ANY(Enabled(3:5))
    IF(NeedStandardKernels)THEN
      ALLOCATE(Workspace%Kernel(nEnergy,nEnergy,2), &
               STAT=AllocationError)
      IF(AllocationError/=0)GOTO 900
    END IF
    IF(Enabled(1))THEN
      CALL InitializeNNSWorkspace(nEnergy, &
      Workspace%NNS, &
      Error)
      IF(Error /= 0)THEN
        CALL FinalizeSpectralCoefficientWorkspace(Workspace)
        RETURN
      END IF
    END IF
    IF(Enabled(5))THEN
      nBremFields=1
      ALLOCATE(Workspace%BremScratch(nEnergy,nEnergy,nBremFields), &
               STAT=AllocationError)
      IF(AllocationError/=0)GOTO 900
    END IF
    IF(ANY(LeptonEnabled))THEN
      ALLOCATE(Workspace%Scattering(nEnergy,nEnergy,nSpecies,2), &
               Workspace%Flavor(nEnergy,nEnergy,2,3), &
               Workspace%Diagonal(nEnergy,nSpecies,2), &
               STAT=AllocationError)
      IF(AllocationError/=0)GOTO 900
      CALL InitializeLeptonKernelWorkspace(nEnergy, &
      Workspace%UseLeptonTables, &
      Workspace%Leptons, &
      Error)
      IF(Error /= 0)THEN
        CALL FinalizeSpectralCoefficientWorkspace(Workspace)
        RETURN
      END IF
    END IF
    Error=0
    RETURN
900 CONTINUE
    CALL FinalizeSpectralCoefficientWorkspace(Workspace)
    Error=5
  END SUBROUTINE InitializeSpectralCoefficientWorkspace
  SUBROUTINE FinalizeSpectralCoefficientWorkspace(Workspace)
    ! Release spectral coefficient values and physical kernel scratch; table handles are unchanged.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(SpectralCoefficientWorkspaceType),INTENT(inout)::Workspace
    CALL FinalizeNNSWorkspace(Workspace%NNS)
    CALL FinalizeLeptonKernelWorkspace(Workspace%Leptons)
    IF(ALLOCATED(Workspace%Energy))DEALLOCATE(Workspace%Energy)
    IF(ALLOCATED(Workspace%OpacityWeights))DEALLOCATE(Workspace%OpacityWeights)
    IF(ALLOCATED(Workspace%Couplings))DEALLOCATE(Workspace%Couplings)
    IF(ALLOCATED(Workspace%NuPairCouplings))DEALLOCATE(Workspace%NuPairCouplings)
    IF(ALLOCATED(Workspace%Kernel))DEALLOCATE(Workspace%Kernel)
    IF(ALLOCATED(Workspace%BremScratch))DEALLOCATE(Workspace%BremScratch)
    IF(ALLOCATED(Workspace%Scattering))DEALLOCATE(Workspace%Scattering)
    IF(ALLOCATED(Workspace%Flavor))DEALLOCATE(Workspace%Flavor)
    IF(ALLOCATED(Workspace%Diagonal))DEALLOCATE(Workspace%Diagonal)
    IF(ALLOCATED(Workspace%KernelEnergy))DEALLOCATE(Workspace%KernelEnergy,Workspace%KernelComponents, &
      Workspace%KernelTerms,Workspace%KernelCouplings)
    IF(ALLOCATED(Workspace%CanonicalWeights))DEALLOCATE(Workspace%CanonicalWeights)
    Workspace%CanonicalReady=.FALSE.
    IF(ALLOCATED(Workspace%Canonical))DEALLOCATE(Workspace%Canonical)
    IF(ALLOCATED(Workspace%BothZeroGain))DEALLOCATE(Workspace%BothZeroGain)
    IF(ALLOCATED(Workspace%ZeroTargetLoss))DEALLOCATE(Workspace%ZeroTargetLoss)
    IF(ALLOCATED(Workspace%KnownGain))DEALLOCATE(Workspace%KnownGain)
    IF(ALLOCATED(Workspace%KnownLoss))DEALLOCATE(Workspace%KnownLoss)
    Workspace%Enabled=.FALSE.
    Workspace%UseLeptonTables=.FALSE.
    Workspace%GeneralNES=.FALSE.
  END SUBROUTINE FinalizeSpectralCoefficientWorkspace
  SUBROUTINE ComputeSpectralCoefficients (Material, &
      Reactions, &
      Point, &
      StructuralZero, &
      Workspace, &
      Gain, &
      Loss, &
      Sigma, &
      Error, &
      FailedEvent_Option, &
      BalanceRatio_Option, &
      ReuseRatio_Option,SigmaByProcess_Option)
    ! Map the selected microscopic kernels to shared reaction coefficients and impose the supplied limited-equilibrium balance.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Material(4)
    TYPE(CollisionReactionsType),INTENT(in)::Reactions
    TYPE(CollisionPointType),INTENT(in)::Point
    LOGICAL,INTENT(in)::StructuralZero(:)
    TYPE(SpectralCoefficientWorkspaceType),INTENT(inout)::Workspace
    REAL(DP),INTENT(out)::Gain(:),Loss(:),Sigma(:)
    INTEGER,INTENT(out)::Error
    REAL(DP),INTENT(inout),OPTIONAL :: SigmaByProcess_Option(:,:) ! (nBins,nC), diagnostics only
    INTEGER,INTENT(out),OPTIONAL::FailedEvent_Option
    REAL(DP),INTENT(inout),OPTIONAL :: BalanceRatio_Option(:)
    LOGICAL,INTENT(in),OPTIONAL :: ReuseRatio_Option
    REAL(DP)::Direction(4),KernelScale,CoefficientCouplings(2,Reactions%nSpecies)
    REAL(DP) :: Terms(2), &
      MicroscopicRatio
    INTEGER :: iReaction,ScatteringBins(2)
    LOGICAL :: HaveZeroTarget
    INTEGER::nEnergy,nSpecies,nBins,nReactions,iProcess,iParticle,iSpecies,iEnergy,iBin
    LOGICAL :: LeptonEnabled(5), &
      ReuseCanonical
    Error=1
    Gain=0.0_DP
    Loss=0.0_DP
    Sigma=0.0_DP
    IF(PRESENT(FailedEvent_Option))FailedEvent_Option=0
    IF((.NOT.(ALLOCATED(Workspace%Energy))).OR.((.NOT.(ALLOCATED(Workspace%Canonical))).OR.(.NOT.(ALLOCATED(Reactions%Process)))))RETURN
    nEnergy=SIZE(Workspace%Energy)
    nSpecies=Reactions%nSpecies
    nBins=nEnergy*nSpecies
    nReactions=SIZE(Reactions%Process)
    IF((Reactions%nEnergy/=nEnergy).OR.(SIZE(Workspace%Canonical)/=nReactions))RETURN
    IF((SIZE(Gain)/=nReactions).OR.(SIZE(Loss)/=nReactions))RETURN
    IF((SIZE(Sigma)/=nBins).OR.(SIZE(StructuralZero)/=nBins))RETURN
    ! Process ranges/enabled membership were validated when Workspace was
    ! initialized. Reactions is immutable throughout its lifetime.
    ReuseCanonical=.FALSE.
    IF(Workspace%CanonicalReady)THEN
      ! Fortran need not short-circuit .AND.; scan the coefficient weights
      ! only when the material key first matches. Weights can differ between
      ! spatial points, so their exact comparison remains necessary on reuse.
      IF(ALL(Material==Workspace%CanonicalMaterial)) &
        ReuseCanonical=ALL(Reactions%CoefficientWeight==Workspace%CanonicalWeights)
    END IF
    IF(.NOT.(ReuseCanonical))THEN
      Workspace%CanonicalReady=.FALSE.
      Workspace%Canonical=0.0_DP
    END IF
    IF(.NOT.(ANY(Workspace%Enabled)))THEN
      Error=0
      RETURN
    END IF
    Direction=0.0_DP
    LeptonEnabled=[Workspace%Enabled(2).AND.Workspace%GeneralNES,Workspace%Enabled(6:9)]
    IF(ANY(LeptonEnabled))THEN
        CALL ComputeGeneralLeptonKernels(Workspace%Energy, &
                                                Workspace%OpacityWeights, &
                                                Material, &
                                                LeptonEnabled, &
                                                Workspace%UseLeptonTables, &
                                                Workspace%Leptons, &
                                                Workspace%Scattering, &
                                                Workspace%Flavor, &
                                                Workspace%Diagonal, &
                                                Error)
      IF(Error /= 0)RETURN
    END IF
    DO iProcess=1,9
      IF(.NOT.(Workspace%Enabled(iProcess)))CYCLE
      CoefficientCouplings=Workspace%Couplings
      IF(iProcess==4)CoefficientCouplings=Workspace%NuPairCouplings
      KernelScale=GetCollisionKernelScale(iProcess)
      IF((iProcess==2).AND.(Workspace%GeneralNES))THEN
          CALL ComputeRawReactionCoefficients( &
            Process=iProcess, &
            Reactions=Reactions, &
            Kernel=Workspace%Scattering(:,:,:,1), &
            Couplings=CoefficientCouplings, &
            KernelScale=1.0_DP, &
            Coefficients=Workspace%Canonical, &
            Error=Error, &
            GeneralNES_Option=.TRUE., &
            ProcessFirst_Option=Workspace%ProcessFirst, &
            ProcessLast_Option=Workspace%ProcessLast, &
            KernelEnergy_Option=Workspace%KernelEnergy, &
            KernelComponents_Option=Workspace%KernelComponents, &
            KernelTerms_Option=Workspace%KernelTerms, &
            KernelCouplings_Option=Workspace%KernelCouplings, &
            ReuseValues_Option=ReuseCanonical)
      ELSE IF(iProcess==6)THEN
          CALL ComputeRawReactionCoefficients( &
            Process=iProcess, &
            Reactions=Reactions, &
            Kernel=Workspace%Scattering(:,:,:,2), &
            Couplings=CoefficientCouplings, &
            KernelScale=1.0_DP, &
            Coefficients=Workspace%Canonical, &
            Error=Error, &
            ProcessFirst_Option=Workspace%ProcessFirst, &
            ProcessLast_Option=Workspace%ProcessLast, &
            KernelEnergy_Option=Workspace%KernelEnergy, &
            KernelComponents_Option=Workspace%KernelComponents, &
            KernelTerms_Option=Workspace%KernelTerms, &
            KernelCouplings_Option=Workspace%KernelCouplings, &
            ReuseValues_Option=ReuseCanonical)
      ELSE IF(iProcess>=7)THEN
          CALL ComputeRawReactionCoefficients( &
            Process=iProcess, &
            Reactions=Reactions, &
            Kernel=Workspace%Flavor(:,:,:,iProcess-6), &
            Couplings=CoefficientCouplings, &
            KernelScale=1.0_DP, &
            Coefficients=Workspace%Canonical, &
            Error=Error, &
            ProcessFirst_Option=Workspace%ProcessFirst, &
            ProcessLast_Option=Workspace%ProcessLast, &
            KernelEnergy_Option=Workspace%KernelEnergy, &
            KernelComponents_Option=Workspace%KernelComponents, &
            KernelTerms_Option=Workspace%KernelTerms, &
            KernelCouplings_Option=Workspace%KernelCouplings, &
            ReuseValues_Option=ReuseCanonical)
      ELSE
        SELECT CASE(iProcess)
        CASE(1)
            CALL ComputeNNSKernels( &
              Material=Material, &
              Enabled=.TRUE., &
              ApplyWeakMagnetism=Workspace%NNSWeakMagnetism, &
              ApplyManyBodyCorrection=Workspace%NNSManyBody, &
              Work=Workspace%NNS, &
              Phi=Workspace%Kernel, &
              Error=Error)
        CASE(2:4)
          SELECT CASE(iProcess)
          CASE(2)
              CALL ComputeNESPairNuPairKernels( &
                Process=iProcess, &
                Material=Material, &
                Enabled=.TRUE., &
                Kernel=Workspace%Kernel, &
                Error=Error)
          CASE(3)
              CALL ComputeNESPairNuPairKernels( &
                Process=iProcess, &
                Material=Material, &
                Enabled=.TRUE., &
                Kernel=Workspace%Kernel, &
                Error=Error)
          CASE(4)
              CALL ComputeNESPairNuPairKernels( &
                Process=iProcess, &
                Material=Material, &
                Enabled=.TRUE., &
                Kernel=Workspace%Kernel, &
                Error=Error)
          END SELECT
        CASE(5)
          Workspace%Kernel=0.0_DP
            CALL ComputeBremKernel( &
              Material=Material, &
              Enabled=.TRUE., &
              KernelWorkspace=Workspace%BremScratch, &
              Kernel=Workspace%Kernel(:,:,1), &
              Error=Error)
        END SELECT
        IF(Error /= 0)RETURN
          CALL ComputeRawReactionCoefficients( &
            Process=iProcess, &
            Reactions=Reactions, &
            Kernel=Workspace%Kernel, &
            Couplings=CoefficientCouplings, &
            KernelScale=KernelScale, &
            Coefficients=Workspace%Canonical, &
            Error=Error, &
            ProcessFirst_Option=Workspace%ProcessFirst, &
            ProcessLast_Option=Workspace%ProcessLast, &
            KernelEnergy_Option=Workspace%KernelEnergy, &
            KernelComponents_Option=Workspace%KernelComponents, &
            KernelTerms_Option=Workspace%KernelTerms, &
            KernelCouplings_Option=Workspace%KernelCouplings, &
            ReuseValues_Option=ReuseCanonical)
        IF(Error /= 0)RETURN
        IF(iProcess<=2)THEN
            IF(PRESENT(SigmaByProcess_Option))THEN
              CALL AddScatteringDiagonal(iProcess,Workspace%Kernel,CoefficientCouplings,KernelScale, &
                Workspace%OpacityWeights,Sigma,Error,SigmaByProcess_Option(:,CollisionProcessIndex(iProcess)))
            ELSE
              CALL AddScatteringDiagonal(iProcess,Workspace%Kernel,CoefficientCouplings,KernelScale, &
                Workspace%OpacityWeights,Sigma,Error)
            END IF
        END IF
      END IF
      IF(Error /= 0)RETURN
    END DO
    DO iParticle=1,2
      IF(.NOT.(LeptonEnabled(iParticle)))CYCLE
      DO iSpecies=1,nSpecies
      DO iEnergy=1,nEnergy
        iBin=(iSpecies-1)*nEnergy+iEnergy
        IF(PRESENT(SigmaByProcess_Option))THEN
          IF(iParticle==1)SigmaByProcess_Option(iBin,iC_NES)=Workspace%Diagonal(iEnergy,iSpecies,iParticle)
          IF(iParticle==2)SigmaByProcess_Option(iBin,iC_NMS)=Workspace%Diagonal(iEnergy,iSpecies,iParticle)
        END IF
        Terms=[Sigma(iBin),Workspace%Diagonal(iEnergy,iSpecies,iParticle)]
        Sigma(iBin) = SUM(Terms)
        Error = 0
      END DO
      END DO
    END DO
    HaveZeroTarget=ANY(Point%TargetValues==0.0_DP)
    IF(HaveZeroTarget)THEN
      IF(.NOT.(ALLOCATED(Workspace%BothZeroGain)))ALLOCATE(Workspace%BothZeroGain(nReactions))
      Workspace%BothZeroGain=Workspace%Canonical
      Workspace%KnownGain=Reactions%PreserveGain
      Workspace%KnownLoss=.NOT.Reactions%PreserveGain
      IF(.NOT.(ALLOCATED(Workspace%ZeroTargetLoss)))ALLOCATE(Workspace%ZeroTargetLoss(nReactions))
      Workspace%ZeroTargetLoss=Workspace%Canonical
      DO iProcess=1,6
        IF((iProcess/=1).AND.((iProcess/=2).AND.(iProcess/=6)))CYCLE
        DO iReaction=Workspace%ProcessFirst(iProcess),Workspace%ProcessLast(iProcess)
          ScatteringBins=Reactions%Bins(:,iReaction)
          IF(.NOT.(ALL(Point%TargetValues(ScatteringBins)==0.0_DP)))CYCLE
          ! Same-species microscopic detailed balance: reuse the original
          ! opacity owner only when the discrete ratio is 0/0. Both finite
          ! raw coefficients then balance this identical zero target.
          MicroscopicRatio=DiscreteScatteringBalance(0.0_DP,0.0_DP, &
                                                     MINVAL(Workspace%Energy(Reactions%EnergyPair(:,iReaction))), &
                                                     MAXVAL(Workspace%Energy(Reactions%EnergyPair(:,iReaction))),Material(2))
          Workspace%BothZeroGain(iReaction)=Workspace%Canonical(iReaction)*MicroscopicRatio
          Workspace%KnownGain(iReaction)=.TRUE.
        END DO
      END DO
        CALL ComputeZeroTargetFlavorLoss(Material,Reactions,Point,Workspace,Error)
        IF(Error /= 0)RETURN
        CALL AssembleReactionCoefficients(Reactions,Point,Workspace%BothZeroGain,Workspace%ZeroTargetLoss, &
                                              Workspace%KnownGain,Workspace%KnownLoss,StructuralZero,Gain,Loss,Error, &
                                              FailedEvent_Option=FailedEvent_Option,BalanceRatio_Option=BalanceRatio_Option, &
                                              ReuseRatio_Option=ReuseRatio_Option)
    ELSE
      CALL AssembleReactionCoefficients(Reactions,Point,Workspace%Canonical,Workspace%Canonical, &
                                            Workspace%KnownGain,Workspace%KnownLoss,StructuralZero,Gain,Loss,Error,FailedEvent_Option=FailedEvent_Option, &
                                            BalanceRatio_Option=BalanceRatio_Option,ReuseRatio_Option=ReuseRatio_Option)
    END IF
    IF(Error==0)THEN
      Workspace%CanonicalMaterial=Material
      Workspace%CanonicalWeights=Reactions%CoefficientWeight
      Workspace%CanonicalReady=.TRUE.
    END IF
  END SUBROUTINE ComputeSpectralCoefficients
  SUBROUTINE ComputeZeroTargetFlavorLoss(Material,Reactions,Point,Workspace,Error)
    ! Obtain the independent microscopic LFE/LFC loss when the canonical limited target is represented as zero.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in) :: Material(4)
    TYPE(CollisionReactionsType),INTENT(in) :: Reactions
    TYPE(CollisionPointType),INTENT(in) :: Point
    TYPE(SpectralCoefficientWorkspaceType),INTENT(inout) :: Workspace
    INTEGER,INTENT(out) :: Error
    ! WeakLib process IDs: 25/27 are LFE forward nu/nubar, 26/28 their
    ! reverse; 29/31 are LFC forward nu/nubar, 30/32 their reverse.
    INTEGER :: iProcess,iReaction,iSpecies,iFirstEnergy,iSecondEnergy,iWeakProcess
    INTEGER :: FirstBin
    REAL(DP) :: MuE,MuM,Temperature,NativeKernelScale,MicroscopicLoss
    ! Two table angular slots; only the zeroth moment is requested here.
    REAL(DP) :: TablePhi(nMixedLeptonProcesses,2),DirectPhi(iIMD_Nub_Forward,1)
    LOGICAL :: NeedLoss,HaveChemicalPotentials
    LOGICAL :: WantedTable(nMixedLeptonProcesses),Used(nMixedLeptonProcesses)
    LOGICAL :: WantedDirect(iIMD_Nub_Forward)
    Error=1
    IF(.NOT.(ALLOCATED(Workspace%ZeroTargetLoss)))RETURN
    HaveChemicalPotentials=.FALSE.
    NativeKernelScale=1.0_DP/(Centimeter*MeV**3)
    DO iProcess=7,8
      IF(.NOT.(Workspace%Enabled(iProcess)))CYCLE
      DO iReaction=Workspace%ProcessFirst(iProcess),Workspace%ProcessLast(iProcess)
        FirstBin=Reactions%Bins(1,iReaction)
        NeedLoss=Point%TargetValues(FirstBin)==0.0_DP
        IF(.NOT.(NeedLoss))CYCLE
        IF(.NOT.(HaveChemicalPotentials))THEN
          CALL ComputeElectronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4), &
            MuE,Error_Option=Error)
          IF(Error /= 0)RETURN
          CALL ComputeMuonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4), &
            MuM,Error_Option=Error)
          IF(Error /= 0)RETURN
          MuE=MuE/MeV
          MuM=MuM/MeV
          Temperature=BoltzmannConstant*Material(2)/MeV
          HaveChemicalPotentials=.TRUE.
        END IF
        iSpecies=Reactions%SpeciesChannel(iReaction)
        IF(iProcess==7)THEN
          iWeakProcess=iLFE_Nu_Reverse
          IF(iSpecies==iNuE_Bar)iWeakProcess=iLFE_Nub_Reverse
        ELSE
          iWeakProcess=iLFC_Nu_Reverse
          IF(iSpecies==iNuE_Bar)iWeakProcess=iLFC_Nub_Reverse
        END IF
        iFirstEnergy=Reactions%EnergyPair(1,iReaction)
        iSecondEnergy=Reactions%EnergyPair(2,iReaction)
        ! Enabled uses global LFE/LFC process indices7/8. UseLeptonTables
        ! uses NES,NMS,LFE,LFC,IMD, so their table slots are3/4.
        IF(Workspace%UseLeptonTables(iProcess-4))THEN
          WantedTable=.FALSE.
          WantedTable(iWeakProcess-iLFE_Nu_Forward+1)=.TRUE.
          CALL LookupMixedLeptonKernels(iLFE_Nu_Forward,iIMD_Nub_Forward,iFirstEnergy,iSecondEnergy, &
            Workspace%Energy(iFirstEnergy)/MeV,Workspace%Energy(iSecondEnergy)/MeV, &
            Temperature,MuE,MuM,WantedTable,TablePhi,Used,1,MagnitudeScale_Option=NativeKernelScale)
          Error=2
          IF(.NOT.(ALL(Used)))RETURN
          MicroscopicLoss=TablePhi(iWeakProcess-iLFE_Nu_Forward+1,1)
        ELSE
          WantedDirect=.FALSE.
          WantedDirect(iWeakProcess)=.TRUE.
          CALL CalculateAllPhout(iFirstEnergy,iSecondEnergy, &
            Workspace%Energy(iFirstEnergy)/MeV,Workspace%Energy(iSecondEnergy)/MeV, &
            Temperature,MuE,MuM,DirectPhi,1,ProcessMask_Option=WantedDirect)
          MicroscopicLoss=DirectPhi(iWeakProcess,1)*NativeKernelScale
        END IF
        Error=4
        IF(.NOT.(IsFiniteCollisionInput(MicroscopicLoss)))RETURN
        IF(MicroscopicLoss<0.0_DP)RETURN
        Workspace%ZeroTargetLoss(iReaction)=MicroscopicLoss*Reactions%CoefficientWeight(iReaction)
        IF(.NOT.(IsFiniteCollisionInput(Workspace%ZeroTargetLoss(iReaction))))RETURN
        Workspace%KnownLoss(iReaction)=.TRUE.
      END DO
    END DO
    Error=0
  END SUBROUTINE ComputeZeroTargetFlavorLoss
  SUBROUTINE AddScatteringDiagonal(Process, &
      Kernel, &
      Couplings, &
      KernelScale, &
      OpacityWeights, &
      Sigma, &
      Error,ProcessSigma_Option)
    ! Accumulate the unchanged NNS/legacy-NES diagonal angular loss; optionally record that same process contribution.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::Process
    REAL(DP),INTENT(in)::Kernel(:,:,:)
    REAL(DP),INTENT(in)::Couplings(:,:),KernelScale,OpacityWeights(:)
    REAL(DP),INTENT(inout)::Sigma(:)
    INTEGER,INTENT(out)::Error
    REAL(DP),INTENT(out),OPTIONAL :: ProcessSigma_Option(:)
    REAL(DP) :: Factors(4), &
      Weights(2), &
      Terms(3)
    INTEGER::nEnergy,nSpecies,iSpecies,iEnergy,iBin,iTerm,nTerms,Component
    nEnergy=SIZE(OpacityWeights)
    nSpecies=SIZE(Couplings,2)
    DO iSpecies=1,nSpecies
      Weights=1.0_DP
      nTerms=1
      IF(Process==2)THEN
        Weights=Couplings(:,iSpecies)
        nTerms=2
      END IF
      DO iEnergy=1,nEnergy
        iBin=(iSpecies-1)*nEnergy+iEnergy
        Terms=0.0_DP
        Terms(3)=Sigma(iBin)
        DO iTerm=1,nTerms
          Component=iTerm
          IF(Process==1)Component=1+MOD(iSpecies+1,2)
          Factors=[Kernel(iEnergy,iEnergy,Component),Weights(iTerm),KernelScale,OpacityWeights(iEnergy)]
          Terms(iTerm) =PRODUCT(Factors)
          Error = 0
        END DO
        IF(PRESENT(ProcessSigma_Option))ProcessSigma_Option(iBin)=SUM(Terms(1:2))
        Sigma(iBin) = SUM(Terms)
        Error = 0
      END DO
    END DO
    Error=0
  END SUBROUTINE AddScatteringDiagonal
  SUBROUTINE InitializeChargedLeptonWorkspace(nEnergy, &
      Workspace, &
      Error)
    ! Allocate one original charged-lepton table output plane reused by NES and NMS.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::nEnergy
    TYPE(ChargedLeptonWorkspaceType),INTENT(inout)::Workspace
    INTEGER,INTENT(out)::Error
    INTEGER::AllocationError
    Error=1
    IF(nEnergy<1)RETURN
    CALL FinalizeChargedLeptonWorkspace(Workspace)
    ALLOCATE(Workspace%Kernel(nEnergy,nEnergy,4,1), &
             STAT=AllocationError)
    Error=5
    IF(AllocationError/=0)THEN
      CALL FinalizeChargedLeptonWorkspace(Workspace)
      RETURN
    END IF
    Error=0
  END SUBROUTINE InitializeChargedLeptonWorkspace
  SUBROUTINE FinalizeChargedLeptonWorkspace(Workspace)
    ! Release the owned charged-lepton kernel plane; physical table storage is unchanged.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(ChargedLeptonWorkspaceType),INTENT(inout)::Workspace
    IF(ALLOCATED(Workspace%Kernel))DEALLOCATE(Workspace%Kernel)
  END SUBROUTINE FinalizeChargedLeptonWorkspace
  SUBROUTINE ComputeChargedLeptonTableKernels (Particle, &
      Material, &
      Enabled, &
      OpacityWeights, &
      Workspace, &
      Kernel, &
      Sigma, &
      Error, &
      CellBounds_Option)
    ! Evaluate original tabulated NES or NMS kernels, retaining the existing species/coupling order and diagonal angular loss.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::Particle
    REAL(DP),INTENT(in)::Material(4),OpacityWeights(:)
    LOGICAL,INTENT(in)::Enabled
    TYPE(ChargedLeptonWorkspaceType),INTENT(inout),TARGET::Workspace
    REAL(DP),INTENT(out)::Kernel(:,:,:),Sigma(:,:)
    INTEGER,INTENT(out)::Error
    REAL(DP),INTENT(out),OPTIONAL :: CellBounds_Option(2,2)
    REAL(DP) :: ChemicalPotential, &
      Temperature
    REAL(DP) :: NativeKernelScale
    INTEGER::nEnergy,nSpecies,iSpecies,iChannel,iEnergy,iOther
    LOGICAL :: ChargedChannel
    INTEGER(INT64)::ValueFailure
    REAL(DP),POINTER::ElectronValues(:,:,:,:,:)
    Error=1
    Kernel=0.0_DP
    Sigma=0.0_DP
    nEnergy=SIZE(OpacityWeights)
    nSpecies=SIZE(Kernel,3)
    IF((Particle<1).OR.((Particle>2).OR.(nEnergy<1)))RETURN
    IF((nSpecies < 2).OR.((nSpecies > 6).OR.(MOD(nSpecies,2) /= 0)))RETURN
    IF(ANY(SHAPE(Kernel)/=[nEnergy,nEnergy,nSpecies]))RETURN
    IF(ANY(SHAPE(Sigma)/=[nEnergy,nSpecies]))RETURN
    IF(.NOT.(Enabled))THEN
      Error=0
      RETURN
    END IF
    IF(ANY(OpacityWeights<=0.0_DP))RETURN
    IF(.NOT.(ALLOCATED(Workspace%Kernel)))RETURN
    IF(ANY(SHAPE(Workspace%Kernel)/=[nEnergy,nEnergy,4,1]))RETURN
    Error=2
    IF((Material(1) < Min_D).OR.((Material(1) > Max_D).OR.((Material(2) < Min_T).OR.(Material(2) > Max_T))))RETURN
    IF((Material(3)+Material(4) < Min_Y).OR.(Material(3)+Material(4) > Max_Y))RETURN
    IF(Particle==1)THEN
        CALL ComputeElectronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),ChemicalPotential,Error_Option=Error)
    ELSE
        CALL ComputeMuonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),ChemicalPotential,Error_Option=Error)
    END IF
    IF(Error /= 0)RETURN
    Temperature=BoltzmannConstant*Material(2)/MeV
    NativeKernelScale=1.0_DP/(Centimeter*MeV**3)
    ! Original WeakLib value owners; no directional arrays or metadata.
    Workspace%Kernel=0.0_DP
    IF(Particle==1)THEN
      ElectronValues(1:nEnergy,1:nEnergy,1:4,1:1,1:1)=>Workspace%Kernel
      CALL InterpolateElectronScatteringTable([Temperature],[ChemicalPotential/MeV],[.TRUE.],1, &
                                              Phi=ElectronValues,FailureCode=ValueFailure)
      Workspace%Kernel=Workspace%Kernel*NativeKernelScale
    ELSE
      CALL InterpolateMuonScatteringTable([Temperature],[ChemicalPotential/MeV],[.TRUE.],1, &
                                          Phi=Workspace%Kernel,FailureCode=ValueFailure,MagnitudeScale=NativeKernelScale)
    END IF
    Error=0
    IF(ValueFailure/=0_INT64)Error=2
    IF(Error /= 0)RETURN
    DO iSpecies=1,nSpecies
      ChargedChannel=(Particle==1.AND.iSpecies<=2).OR.(Particle==2.AND.iSpecies>=3.AND.iSpecies<=4)
      IF(Particle==2)THEN
        ! InterpolateMuonScatteringTable returns species order: iNuE and
        ! iNuE_Bar contain the other-flavor kernels; the charged muon entries
        ! already have iChannel=iSpecies. Its output is not coupling order.
        iChannel=iNuE
        IF(MOD(iSpecies,2) == 0)iChannel=iNuE_Bar
        IF(ChargedChannel)iChannel=iSpecies
      ELSE
        iChannel=3
        IF(ChargedChannel)iChannel=1
        IF(MOD(iSpecies,2) == 0)iChannel=iChannel+1
      END IF
      DO iEnergy=1,nEnergy
        DO iOther=1,iEnergy
          Kernel(iOther,iEnergy,iSpecies)=Workspace%Kernel(iOther,iEnergy,iChannel,1)
        END DO
        Sigma(iEnergy,iSpecies) =PRODUCT([Kernel(iEnergy,iEnergy,iSpecies),OpacityWeights(iEnergy)])
        Error = 0
      END DO
    END DO
    Error=0
  END SUBROUTINE ComputeChargedLeptonTableKernels
  SUBROUTINE ComputeFlavorLeptonTableKernels (Energy, &
      Material, &
      Enabled, &
      Kernel, &
      Error, &
      TableCells_Option)
    ! Evaluate original tabulated LFE/LFC/IMD kernels with the named WeakLib process and charge-channel mapping.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP), INTENT(in) :: Energy(:), Material(4)
    LOGICAL,INTENT(in)::Enabled(3)
    REAL(DP),INTENT(out)::Kernel(:,:,:,:)
    INTEGER,INTENT(out)::Error
    INTEGER,INTENT(out),OPTIONAL::TableCells_Option(:,:,:,:,:)
    REAL(DP) :: Chemical(2), &
      Temperature, &
      NativeKernelScale
    REAL(DP):: Phi(nMixedLeptonProcesses,2)
    INTEGER :: nEnergy, &
      iIncoming, &
      iOutgoing, &
      iProcess, &
      iChannel, &
      LocalProcess
    INTEGER,PARAMETER :: CanonicalProcesses(2,3)=RESHAPE( &
      [iLFE_Nu_Forward,iLFE_Nub_Forward,iLFC_Nu_Forward,iLFC_Nub_Forward, &
       iIMD_Nu_Forward,iIMD_Nub_Forward]-iLFE_Nu_Forward+1,[2,3])
    LOGICAL :: Wanted(nMixedLeptonProcesses), &
      Used(nMixedLeptonProcesses)
    Error=1
    Kernel=0.0_DP
    nEnergy=SIZE(Energy)
    IF((nEnergy<1).OR.(ANY(SHAPE(Kernel)/=[nEnergy,nEnergy,2,3])))RETURN
    IF(.NOT.(ANY(Enabled)))THEN
      Error=0
      RETURN
    END IF
    IF(ANY(Energy<=0.0_DP))RETURN
    Error=2
    IF((Material(1) < Min_D).OR.((Material(1) > Max_D).OR.((Material(2) < Min_T).OR.(Material(2) > Max_T))))RETURN
    IF((Material(3)+Material(4) < Min_Y).OR.(Material(3)+Material(4) > Max_Y))RETURN
      CALL ComputeElectronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),Chemical(1),Error_Option=Error)
      IF(Error /= 0)RETURN
      CALL ComputeMuonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),Chemical(2),Error_Option=Error)
      IF(Error /= 0)RETURN
    Chemical=Chemical/MeV
    Temperature=BoltzmannConstant*Material(2)/MeV
    NativeKernelScale=1.0_DP/(Centimeter*MeV**3)
    Wanted=.FALSE.
    DO iProcess=1,3
      Wanted(CanonicalProcesses(:,iProcess))=Enabled(iProcess)
    END DO
    DO iOutgoing=1,nEnergy
    DO iIncoming=1,nEnergy
        CALL LookupMixedLeptonKernels(iLFE_Nu_Forward,iIMD_Nub_Forward, &
                                      iIncoming,iOutgoing,Energy(iIncoming)/MeV,Energy(iOutgoing)/MeV, &
                                      Temperature,Chemical(1),Chemical(2),Wanted,Phi,Used,1,MagnitudeScale_Option=NativeKernelScale)
        Error=0
        IF(.NOT.(ALL(Used)))Error=2
      IF(Error /= 0)RETURN
      DO iProcess=1,3
        IF(.NOT.(Enabled(iProcess)))CYCLE
        DO iChannel=1,2
          LocalProcess=CanonicalProcesses(iChannel,iProcess)
          Kernel(iIncoming,iOutgoing,iChannel,iProcess)=Phi(LocalProcess,1)
        END DO
      END DO
    END DO
    END DO
    Error=0
  END SUBROUTINE ComputeFlavorLeptonTableKernels
  SUBROUTINE InitializeLeptonKernelWorkspace(nEnergy, &
      UseTables, &
      Workspace, &
      Error)
    ! Allocate only the selected charged-lepton and flavor-table scratch.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::nEnergy
    LOGICAL,INTENT(in)::UseTables(5)
    TYPE(LeptonKernelWorkspaceType),INTENT(inout)::Workspace
    INTEGER,INTENT(out)::Error
    INTEGER::AllocationError
    Error=1
    IF(nEnergy<1)RETURN
    CALL FinalizeLeptonKernelWorkspace(Workspace)
    IF(ANY(UseTables(1:2)))THEN
      CALL InitializeChargedLeptonWorkspace(nEnergy, &
      Workspace%Scattering, &
      Error)
      IF(Error /= 0)RETURN
    END IF
    IF(ANY(UseTables(3:5)))THEN
      ALLOCATE(Workspace%Flavor(nEnergy,nEnergy,2,3), &
               STAT=AllocationError)
      IF(AllocationError/=0)THEN
        CALL FinalizeLeptonKernelWorkspace(Workspace)
        Error=5
        RETURN
      END IF
    END IF
    Error=0
  END SUBROUTINE InitializeLeptonKernelWorkspace
  SUBROUTINE FinalizeLeptonKernelWorkspace(Workspace)
    ! Release owned charged-lepton/flavor scratch; initialized direct quadrature and tables remain owned by WeakLib.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(LeptonKernelWorkspaceType),INTENT(inout)::Workspace
    CALL FinalizeChargedLeptonWorkspace(Workspace%Scattering)
    IF(ALLOCATED(Workspace%Flavor))DEALLOCATE(Workspace%Flavor)
  END SUBROUTINE FinalizeLeptonKernelWorkspace
  SUBROUTINE ComputeGeneralLeptonKernels (Energy, &
      OpacityWeights, &
      Material, &
      Enabled, &
      UseTables, &
      Workspace, &
      ScatteringKernel, &
      FlavorKernel, &
      Sigma, &
      Error)
    ! Select the original table or direct implementation separately for NES/NMS/LFE/LFC/IMD.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Energy(:),OpacityWeights(:),Material(4)
    LOGICAL,INTENT(in)::Enabled(5),UseTables(5)
    TYPE(LeptonKernelWorkspaceType),INTENT(inout)::Workspace
    REAL(DP),INTENT(out)::ScatteringKernel(:,:,:,:),FlavorKernel(:,:,:,:)
    REAL(DP),INTENT(out)::Sigma(:,:,:)
    INTEGER,INTENT(out)::Error
    INTEGER::nEnergy,nSpecies,iParticle,iProcess,iSpecies,iEnergy
    LOGICAL :: DirectEnabled(5), &
      TableEnabled(5)
    Error=1
    ScatteringKernel=0.0_DP
    FlavorKernel=0.0_DP
    Sigma=0.0_DP
    nEnergy=SIZE(Energy)
    nSpecies=SIZE(ScatteringKernel,3)
    IF((nEnergy<1).OR.(SIZE(OpacityWeights)/=nEnergy))RETURN
    IF((nSpecies < 2).OR.((nSpecies > 6).OR.(MOD(nSpecies,2) /= 0)))RETURN
    IF(ANY(SHAPE(ScatteringKernel)/=[nEnergy,nEnergy,nSpecies,2]))RETURN
    IF(ANY(SHAPE(FlavorKernel)/=[nEnergy,nEnergy,2,3]))RETURN
    IF(ANY(SHAPE(Sigma)/=[nEnergy,nSpecies,2]))RETURN
    IF(.NOT.(ANY(Enabled)))THEN
      Error=0
      RETURN
    END IF
    IF(ANY(OpacityWeights<=0.0_DP))RETURN
    TableEnabled=Enabled.AND.UseTables
    DirectEnabled=Enabled.AND..NOT.UseTables
    IF(ANY(TableEnabled(3:5)))THEN
      IF(.NOT.(ALLOCATED(Workspace%Flavor)))RETURN
      IF(ANY(SHAPE(Workspace%Flavor)/=[nEnergy,nEnergy,2,3]))RETURN
    END IF
    CALL ComputeDirectLeptonKernels(Energy, &
      Material, &
      DirectEnabled, &
      ScatteringKernel, &
      FlavorKernel, &
      Error)
    IF(Error /= 0)RETURN
    DO iParticle=1,2
      IF(.NOT.(Enabled(iParticle)))CYCLE
      IF(TableEnabled(iParticle))THEN
          CALL ComputeChargedLeptonTableKernels(iParticle, &
                                                       Material, &
                                                       .TRUE., &
                                                       OpacityWeights, &
                                                       Workspace%Scattering, &
                                                       ScatteringKernel(:,:,:,iParticle), &
                                                       Sigma(:,:,iParticle), &
                                                       Error)
        IF(Error /= 0)RETURN
      ELSE
        DO iSpecies=1,nSpecies
        DO iEnergy=1,nEnergy
          Sigma(iEnergy,iSpecies,iParticle) = &
            PRODUCT([ScatteringKernel(iEnergy,iEnergy,iSpecies,iParticle),OpacityWeights(iEnergy)])
          Error = 0
        END DO
        END DO
      END IF
    END DO
    IF(ANY(TableEnabled(3:5)))THEN
        CALL ComputeFlavorLeptonTableKernels(Energy, &
                                                    Material, &
                                                    TableEnabled(3:5), &
                                                    Workspace%Flavor, &
                                                    Error)
      IF(Error /= 0)RETURN
      DO iProcess=1,3
        IF(.NOT.(TableEnabled(iProcess+2)))CYCLE
        FlavorKernel(:,:,:,iProcess)=Workspace%Flavor(:,:,:,iProcess)
      END DO
    END IF
    Error=0
  END SUBROUTINE ComputeGeneralLeptonKernels
  SUBROUTINE ComputeDirectLeptonKernels (Energy, &
      Material, &
      Enabled, &
      ScatteringKernel, &
      FlavorKernel, &
      Error)
    ! Evaluate the original CalculateAllPhout quadrature with the configured process mask and physical units.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP), INTENT(in) :: Energy(:), Material(4)
    LOGICAL,INTENT(in)::Enabled(5)
    REAL(DP),INTENT(out)::ScatteringKernel(:,:,:,:)
    REAL(DP),INTENT(out)::FlavorKernel(:,:,:,:)
    INTEGER,INTENT(out)::Error
    REAL(DP) :: Chemical(2), &
      Temperature, &
      NativeKernelScale
    REAL(DP):: Phi(iIMD_Nub_Forward,1)
    REAL(DP) :: RawValue
    INTEGER::nEnergy,nSpecies,iIncoming,iOutgoing,iParticle,iSpecies,iChannel,iProcess,RawProcess
    INTEGER,PARAMETER :: CanonicalProcesses(2,3)=RESHAPE( &
      [iLFE_Nu_Forward,iLFE_Nub_Forward,iLFC_Nu_Forward,iLFC_Nub_Forward, &
       iIMD_Nu_Forward,iIMD_Nub_Forward],[2,3])
    LOGICAL :: Wanted(iIMD_Nub_Forward), &
      NeedChemical(2)
    Error=1
    ScatteringKernel=0.0_DP
    FlavorKernel=0.0_DP
    nEnergy=SIZE(Energy)
    nSpecies=SIZE(ScatteringKernel,3)
    IF((nEnergy<1).OR.((nSpecies<2).OR.((nSpecies>6).OR.(MOD(nSpecies,2)/=0))))RETURN
    IF(ANY(SHAPE(ScatteringKernel)/=[nEnergy,nEnergy,nSpecies,2]))RETURN
    IF(ANY(SHAPE(FlavorKernel)/=[nEnergy,nEnergy,2,3]))RETURN
    IF(.NOT.(ANY(Enabled)))THEN
      Error=0
      RETURN
    END IF
    IF(ANY(Energy<=0.0_DP))RETURN
    Error=2
    IF((Material(1) < Min_D).OR.((Material(1) > Max_D).OR.((Material(2) < Min_T).OR.(Material(2) > Max_T))))RETURN
    IF((Material(3)+Material(4) < Min_Y).OR.(Material(3)+Material(4) > Max_Y))RETURN
    NeedChemical=[Enabled(1).OR.ANY(Enabled(3:5)),Enabled(2).OR.ANY(Enabled(3:5))]
    Chemical=0.0_DP
    DO iParticle=1,2
      IF(.NOT.(NeedChemical(iParticle)))CYCLE
      IF(iParticle==1)THEN
          CALL ComputeElectronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4), &
                                                      Chemical(iParticle),Error_Option=Error)
      ELSE
          CALL ComputeMuonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4), &
                                                  Chemical(iParticle),Error_Option=Error)
      END IF
      IF(Error /= 0)RETURN
    END DO
    Chemical=Chemical/MeV
    Temperature=BoltzmannConstant*Material(2)/MeV
    NativeKernelScale=GetCollisionKernelScale(2)
    DO iOutgoing=1,nEnergy
    DO iIncoming=1,nEnergy
      Wanted=.FALSE.
      IF(iIncoming>=iOutgoing)THEN
        DO iParticle=1,2
          IF(.NOT.(Enabled(iParticle)))CYCLE
          DO iSpecies=1,nSpecies
            RawProcess=1+12*(iParticle-1)+2*(iSpecies-1)
            Wanted(RawProcess:RawProcess+1)=.TRUE.
          END DO
        END DO
      END IF
      DO iProcess=1,3
        IF(Enabled(iProcess+2))Wanted(CanonicalProcesses(:,iProcess))=.TRUE.
      END DO
      IF(.NOT.(ANY(Wanted)))CYCLE
        CALL CalculateAllPhout(iIncoming,iOutgoing,Energy(iIncoming)/MeV,Energy(iOutgoing)/MeV, &
                               Temperature,Chemical(1),Chemical(2),Phi,1,ProcessMask_Option=Wanted)
        Error=0
      IF(Error /= 0)RETURN
      IF(iIncoming>=iOutgoing)THEN
        DO iParticle=1,2
          IF(.NOT.(Enabled(iParticle)))CYCLE
          DO iSpecies=1,nSpecies
            RawProcess=1+12*(iParticle-1)+2*(iSpecies-1)
            RawValue = SUM(Phi(RawProcess:RawProcess+1,1))
            Error = 0
            ScatteringKernel(iOutgoing,iIncoming,iSpecies,iParticle) =PRODUCT([RawValue, &
                                                                               NativeKernelScale])
            Error = 0
          END DO
        END DO
      END IF
      DO iProcess=1,3
        IF(.NOT.(Enabled(iProcess+2)))CYCLE
        DO iChannel=1,2
          RawProcess=CanonicalProcesses(iChannel,iProcess)
          FlavorKernel(iIncoming,iOutgoing,iChannel,iProcess) =PRODUCT([Phi(RawProcess,1), &
                                                                        NativeKernelScale])
          Error = 0
        END DO
      END DO
    END DO
    END DO
    Error=0
  END SUBROUTINE ComputeDirectLeptonKernels
  SUBROUTINE ComputeMuonEmAb (Energy, &
      Material, &
      Enabled, &
      ChiMuon, &
      Error)
    ! Evaluate the three original method-2 muon charged-current integrals with the selected corrections and normalize their combined opacity.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP), INTENT(in) :: Energy(:), Material(4)
    LOGICAL, INTENT(in) :: Enabled
    REAL(DP), INTENT(out) :: ChiMuon(:,:)
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: Temperature, MuM, MuN, MuP, MassN, MassP, SelfEnergyN, SelfEnergyP, MuNu
    REAL(DP) :: Absorption(3), &
      RawValue, &
      Normalized
    REAL(DP) :: Argument, &
      Chirality
    INTEGER :: iEnergy, iReaction, iChiral
    ChiMuon = 0.0_DP
    Error = 1
    IF((SIZE(Energy)<1).OR.(ANY(SHAPE(ChiMuon)/=[SIZE(Energy),2])))RETURN
    IF(.NOT.(Enabled))THEN
      Error = 0
      RETURN
    END IF
    IF(ANY(Energy<=0.0_DP))RETURN
    IF(EmAb_Muon_Method/=2)RETURN
    IF((.NOT.(ALLOCATED(MuonCC_QuadratureNodes))).OR.(.NOT.(ALLOCATED(MuonCC_QuadratureWeights))))RETURN
    IF((SIZE(MuonCC_QuadratureNodes)/=nE_Muon_2D).OR.(SIZE(MuonCC_QuadratureWeights)/=nE_Muon_2D))RETURN
    Error = 2
    IF((Material(1) < Min_D).OR.((Material(1) > Max_D).OR.((Material(2) < Min_T).OR.(Material(2) > Max_T))))RETURN
    IF((Material(3)+Material(4) < Min_Y).OR.(Material(3)+Material(4) > Max_Y))RETURN
    Temperature = BoltzmannConstant*Material(2)/MeV
      CALL ComputeMuonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),MuM,Error_Option=Error)
      IF(Error /= 0)RETURN
      CALL ComputeNeutronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),MuN)
      CALL ComputeProtonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),MuP)
      CALL ComputeNeutronEffectiveMass_TABLE(Material(1),Material(2),Material(3),Material(4),MassN)
      CALL ComputeProtonEffectiveMass_TABLE(Material(1),Material(2),Material(3),Material(4),MassP)
      CALL ComputeNeutronSelfEnergy_TABLE(Material(1),Material(2),Material(3),Material(4),SelfEnergyN)
      CALL ComputeProtonSelfEnergy_TABLE(Material(1),Material(2),Material(3),Material(4),SelfEnergyP)
    ! Form MuN-MuP in native units before adding MuM. Adding MuM to a
    ! rest-mass-scale MuP first discards representable small MuM changes.
    ! ComputeDiscreteTarget uses the same subtraction order.
    MuNu = MuM-(MuN-MuP)
    MuM = MuM/MeV
    MuN = MuN/MeV
    MuP = MuP/MeV
    MassN = MassN/MeV
    MassP = MassP/MeV
    SelfEnergyN = SelfEnergyN/MeV
    SelfEnergyP = SelfEnergyP/MeV
    DO iEnergy = 1, SIZE(Energy)
      DO iReaction = 1, 3
          CALL OpacityCC2D( &
            IncludeCorrections=MuonCCCorrections, &
            ReactionIndex=iReaction, &
            Enu=Energy(iEnergy)/MeV, &
            T=Temperature, &
            MuL=MuM, &
            MuN=MuN, &
            MuP=MuP, &
            MassL=mmu, &
            MassN=MassN, &
            MassP=MassP, &
            UN=SelfEnergyN, &
            UP=SelfEnergyP, &
            nE=nE_Muon_2D, &
            Nodes=MuonCC_QuadratureNodes, &
            Weights=MuonCC_QuadratureWeights, &
            Opacity=Absorption(iReaction), &
            Error=Error)
        IF(Error /= 0)RETURN
      END DO
      DO iChiral = 1, 2
        Chirality = 1.0_DP
        IF(iChiral==2)Chirality = -1.0_DP
        RawValue = Absorption(1)
        IF(iChiral==2)THEN
          RawValue = SUM(Absorption(2:3))
          Error = 0
        END IF
        Argument = (Chirality*MuNu-Energy(iEnergy))/(BoltzmannConstant*Material(2))
          Error=4
          IF(.NOT.(FermiScalingInRange(RawValue,Argument)))RETURN
          Normalized=DivideByFermiDirac(RawValue,Argument)
        ChiMuon(iEnergy,iChiral) =(PRODUCT([Normalized])) /(PRODUCT([Centimeter]))
        Error = 0
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeMuonEmAb
  SUBROUTINE ComputeDiscreteTarget (Material, &
      Energy, &
      QuadratureWeights, &
      Reconstruction, &
      ElectronActive, &
      MuonActive, &
      UpperCap, &
      Point, &
      CellMeans, &
      Error, &
      MuonChemicalPotential_Option, &
      MuonZeroCapacity_Option)
    ! Assemble the physical FermiDirac_Scalar nodal values from the existing chemical potentials and apply the shared energy-DG limiter.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP), INTENT(in) :: Material(4), Energy(:,:), QuadratureWeights(:), Reconstruction(:,:), UpperCap
    LOGICAL, INTENT(in) :: ElectronActive, MuonActive
    TYPE(CollisionPointType), TARGET, INTENT(inout) :: Point
    REAL(DP), INTENT(out) :: CellMeans(:,:)
    INTEGER, INTENT(out) :: Error
    ! sec:coupledmaterialresponse: optional actual charged-muon potential in
    ! native energy units. Reuses MuM, including its existing mask;
    ! zero when muon coupling is disabled. No additional EOS query or action.
    REAL(DP),INTENT(out),OPTIONAL :: MuonChemicalPotential_Option
    ! Optional cached zero-capacity estimate from the same muon EOS query,
    ! in native fraction units. Zero when muon coupling is absent or the
    ! nonzero-capacity formula applies. No extra opacity or derivative query.
    REAL(DP),INTENT(out),OPTIONAL :: MuonZeroCapacity_Option
    REAL(DP), POINTER :: SpeciesValues(:,:)
    REAL(DP) :: MuE,MuM,MuP,MuN, &
      MuNu, &
      MuonZeroCapacity
    REAL(DP) :: ThermalEnergy, &
      Occupied
    REAL(DP) :: Chirality, &
      UnitDensity
    REAL(DP) :: f0_Max
    REAL(DP) :: FermiDiracVacancy,FermiDiracArgument
    INTEGER :: iRawBin
    INTEGER :: nNodes, nElements, nEnergy, nSpecies, iSpecies, iElement, iNode, iFirst, iLast, iFamily
    LOGICAL :: ChargedActive(2)
    IF(PRESENT(MuonChemicalPotential_Option)) MuonChemicalPotential_Option=0.0_DP
    IF(PRESENT(MuonZeroCapacity_Option)) MuonZeroCapacity_Option=0.0_DP
    MuonZeroCapacity=0.0_DP
    Error = 1
    CellMeans = 0.0_DP
    nNodes = SIZE(Energy,1)
    nElements = SIZE(Energy,2)
    nEnergy = nNodes*nElements
    IF(MIN(nNodes,nElements) < 1)RETURN
    IF((.NOT.(ALLOCATED(Point%TargetValues))).OR.(.NOT.(ALLOCATED(Point%Vacancies))))RETURN
    IF(MOD(SIZE(Point%TargetValues),nEnergy) /= 0)RETURN
    nSpecies = SIZE(Point%TargetValues)/nEnergy
    IF((nSpecies < 2).OR.((nSpecies > 6).OR.(MOD(nSpecies,2) /= 0)))RETURN
    IF(SIZE(Point%Vacancies) /= nEnergy*nSpecies)RETURN
    IF(ANY(SHAPE(CellMeans) /= [nElements,nSpecies]))RETURN
    IF((SIZE(QuadratureWeights) /= nNodes).OR.(SIZE(Reconstruction,2) /= nNodes))RETURN
    IF((ANY(Energy <= 0.0_DP)).OR.(ANY(QuadratureWeights <= 0.0_DP)))RETURN
    IF((UpperCap <= 0.0_DP).OR.(UpperCap > 1.0_DP))RETURN
    f0_Max=MIN(UpperCap,1.0_DP-EPSILON(1.0_DP))
    Error = 2
    IF((Material(1) < Min_D).OR.((Material(1) > Max_D).OR.((Material(2) < Min_T).OR.(Material(2) > Max_T))))RETURN
    IF((Material(3)+Material(4) < Min_Y).OR.(Material(3)+Material(4) > Max_Y))RETURN
    ThermalEnergy = BoltzmannConstant*Material(2)
    UnitDensity = Gram/Centimeter**3
    ! Preserve the existing ELECTRON neutrino chemical-potential helper's
    ! EOS density branch. The MUON helper uses its charged-current mask,
    ! with no additional Eos_MinD branch. These are frozen collision inputs.
    ChargedActive = [ElectronActive .AND. Material(1)/UnitDensity >= Eos_MinD, MuonActive .AND. nSpecies >= 4]
    MuE=0.0_DP
    MuM=0.0_DP
    MuP=0.0_DP
    MuN=0.0_DP
    IF(ANY(ChargedActive))THEN
        CALL ComputeProtonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),MuP)
        CALL ComputeNeutronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),MuN)
    END IF
    DO iFamily = 1, 2
      IF(.NOT.(ChargedActive(iFamily)))CYCLE
      IF(iFamily == 1)THEN
          CALL ComputeElectronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4), &
            MuE,Error_Option=Error)
      ELSE
          IF(PRESENT(MuonZeroCapacity_Option))THEN
            CALL ComputeMuonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4), &
              MuM,Error_Option=Error,PairCapacity_Option=MuonZeroCapacity)
          ELSE
            CALL ComputeMuonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4), &
              MuM,Error_Option=Error)
          END IF
      END IF
      IF(Error /= 0)RETURN
    END DO
    IF(PRESENT(MuonChemicalPotential_Option)) MuonChemicalPotential_Option=MuM
    IF(PRESENT(MuonZeroCapacity_Option)) MuonZeroCapacity_Option=MuonZeroCapacity
    IF(Point%BoundMuonCoefficients)THEN
      IF(.NOT.ALLOCATED(Point%LogFermiDirac).OR..NOT.ALLOCATED(Point%LogFermiDiracVacancy))RETURN
      IF(SIZE(Point%LogFermiDirac)/=nEnergy*nSpecies.OR.SIZE(Point%LogFermiDiracVacancy)/=nEnergy*nSpecies)RETURN
      Point%ElectronChemicalPotential=MuE
      Point%MuonChemicalPotential=MuM
      Point%ThermalEnergy=ThermalEnergy
    END IF
    Error = 4
    DO iSpecies = 1, nSpecies
      iFamily = (iSpecies+1)/2
      MuNu = 0.0_DP
      IF(iFamily <= 2)THEN
        IF(ChargedActive(iFamily))THEN
          ! MuP and MuN are proton/neutron potentials, including their
          ! common rest-mass scale. Subtract them before adding the charged
          ! lepton potential; match ComputeMuonEmAb normalization.
          IF(iFamily==1)THEN
            MuNu=MuE-(MuN-MuP)
          ELSE
            MuNu=MuM-(MuN-MuP)
          END IF
        END IF
      END IF
      Chirality = 1.0_DP
      IF(MOD(iSpecies,2) == 0)Chirality = -1.0_DP
      MuNu = Chirality*MuNu
      iFirst = (iSpecies-1)*nEnergy+1
      iLast = iSpecies*nEnergy
      SpeciesValues(1:nNodes,1:nElements) => Point%TargetValues(iFirst:iLast)
      DO iElement = 1, nElements
        DO iNode = 1, nNodes
          Occupied = FermiDirac_Scalar(Energy(iNode,iElement),MuNu,ThermalEnergy)
          SpeciesValues(iNode,iElement) = Occupied
          IF(Point%BoundMuonCoefficients)THEN
            iRawBin=iFirst+(iElement-1)*nNodes+iNode-1
            FermiDiracVacancy=FermiDirac_Scalar(-Energy(iNode,iElement),-MuNu,ThermalEnergy)
            FermiDiracArgument=(Energy(iNode,iElement)-MuNu)/ThermalEnergy
            IF(Occupied>0.0_DP)THEN
              Point%LogFermiDirac(iRawBin)=LOG(Occupied)
            ELSE
              Point%LogFermiDirac(iRawBin)=-FermiDiracArgument
            END IF
            IF(FermiDiracVacancy>0.0_DP)THEN
              Point%LogFermiDiracVacancy(iRawBin)=LOG(FermiDiracVacancy)
            ELSE
              Point%LogFermiDiracVacancy(iRawBin)=FermiDiracArgument
            END IF
          END IF
        END DO
      END DO
          CALL LimitEquilibriumValues(Energy,QuadratureWeights,Reconstruction,SpeciesValues,f0_Max, &
            CellMeans(:,iSpecies),Error)
      IF(Error /= 0)RETURN
      Point%Vacancies(iFirst:iLast) = 1.0_DP-Point%TargetValues(iFirst:iLast)
    END DO
    Error = 0
  END SUBROUTINE ComputeDiscreteTarget
  SUBROUTINE ComputeRawReactionCoefficients (Process, &
      Reactions, &
      Kernel, &
      Couplings, &
      KernelScale, &
      Coefficients, &
      Error, &
      GeneralNES_Option, &
      ProcessFirst_Option, &
      ProcessLast_Option, &
      KernelEnergy_Option, &
      KernelComponents_Option, &
      KernelTerms_Option, &
      KernelCouplings_Option, &
      ReuseValues_Option)
    ! Map positive microscopic kernel values and configured couplings to each shared reaction coefficient, including its quadrature weight once.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::Process
    TYPE(CollisionReactionsType),INTENT(in)::Reactions
    REAL(DP),INTENT(in)::Kernel(:,:,:)
    REAL(DP),INTENT(in)::Couplings(:,:),KernelScale
    REAL(DP),INTENT(inout)::Coefficients(:)
    LOGICAL,INTENT(in),OPTIONAL::GeneralNES_Option
    INTEGER,INTENT(in),OPTIONAL :: ProcessFirst_Option(9),ProcessLast_Option(9)
    INTEGER,INTENT(in),OPTIONAL :: KernelEnergy_Option(:,:),KernelComponents_Option(:,:),KernelTerms_Option(:)
    REAL(DP),INTENT(in),OPTIONAL :: KernelCouplings_Option(:,:)
    LOGICAL,INTENT(in),OPTIONAL :: ReuseValues_Option
    LOGICAL :: UseMapping, &
      ReuseValues
    INTEGER :: FirstEvent,LastEvent
    LOGICAL::UseGeneralNES
    INTEGER,INTENT(out)::Error
    INTEGER::nReactions,iReaction,iSpecies,iFirstEnergy,iSecondEnergy,iComponent,iTerm,nTerms,Components(2),nComponents
    REAL(DP) :: Factors(4), &
      TermWeights(2), &
      Terms(2), &
      KernelValue
    Error=1
    UseGeneralNES=.FALSE.
    IF(PRESENT(GeneralNES_Option))UseGeneralNES=GeneralNES_Option
    IF((UseGeneralNES).AND.(Process/=2))RETURN
    IF((Process<1).OR.(Process>9))RETURN
    IF((.NOT.(ALLOCATED(Reactions%Process))).OR.((.NOT.(ALLOCATED(Reactions%EnergyPair))).OR.((.NOT.(ALLOCATED(Reactions%SpeciesChannel))).OR.(.NOT.(ALLOCATED(Reactions%CoefficientWeight))))))RETURN
    nReactions=SIZE(Reactions%Process)
    IF((ANY(SHAPE(Reactions%EnergyPair)/=[2,nReactions])).OR.((SIZE(Reactions%SpeciesChannel)/=nReactions).OR.(SIZE(Reactions%CoefficientWeight)/=nReactions)))RETURN
    nComponents=2
    IF((Process==6).OR.(UseGeneralNES))nComponents=Reactions%nSpecies
    IF(ANY(SHAPE(Kernel)/=[Reactions%nEnergy,Reactions%nEnergy,nComponents]))RETURN
    IF(SIZE(Coefficients)/=nReactions)RETURN
    IF(ANY(SHAPE(Couplings)/=[2,Reactions%nSpecies]))RETURN
    IF((KernelScale<=0.0_DP).OR.(ANY(Couplings<0.0_DP)))RETURN
    ReuseValues=.FALSE.
    IF(PRESENT(ReuseValues_Option))ReuseValues=ReuseValues_Option
    UseMapping=PRESENT(ProcessFirst_Option)
    FirstEvent=1
    LastEvent=nReactions
    IF(UseMapping)THEN
      IF((.NOT.(PRESENT(ProcessLast_Option))).OR.((.NOT.(PRESENT(KernelEnergy_Option))).OR.((.NOT.(PRESENT(KernelComponents_Option))).OR.((.NOT.(PRESENT(KernelTerms_Option))).OR.(.NOT.(PRESENT(KernelCouplings_Option)))))))RETURN
      FirstEvent=ProcessFirst_Option(Process)
      LastEvent=ProcessLast_Option(Process)
    END IF
    IF((UseMapping).AND.(.NOT.(ReuseValues)))THEN
      ! The prepared process range is contiguous and validated at workspace
      ! initialization. Map values directly, without derivative arrays or
      ! rebuilding Factors for every reaction. Multiplications retain the
      ! original PRODUCT order: Kernel, coupling, scale, quadrature weight.
      DO iReaction=FirstEvent,LastEvent
        iFirstEnergy=KernelEnergy_Option(1,iReaction)
        iSecondEnergy=KernelEnergy_Option(2,iReaction)
        nTerms=KernelTerms_Option(iReaction)
        IF(nTerms==1)THEN
          Coefficients(iReaction)=0.0_DP
          IF(KernelCouplings_Option(1,iReaction)==0.0_DP)CYCLE
          iComponent=KernelComponents_Option(1,iReaction)
          KernelValue=Kernel(iFirstEnergy,iSecondEnergy,iComponent)
          Error=2
          IF(KernelValue<0.0_DP)RETURN
          KernelValue=KernelValue*KernelCouplings_Option(1,iReaction)
          KernelValue=KernelValue*KernelScale
          Coefficients(iReaction)=KernelValue*Reactions%CoefficientWeight(iReaction)
          CYCLE
        END IF
        Terms=0.0_DP
        DO iTerm=1,nTerms
          IF(KernelCouplings_Option(iTerm,iReaction)==0.0_DP)CYCLE
          iComponent=KernelComponents_Option(iTerm,iReaction)
          KernelValue=Kernel(iFirstEnergy,iSecondEnergy,iComponent)
          Error=2
          IF(KernelValue<0.0_DP)RETURN
          KernelValue=KernelValue*KernelCouplings_Option(iTerm,iReaction)
          KernelValue=KernelValue*KernelScale
          Terms(iTerm)=KernelValue*Reactions%CoefficientWeight(iReaction)
        END DO
        Coefficients(iReaction)=SUM(Terms(1:nTerms))
      END DO
      Error=0
      RETURN
    END IF
    DO iReaction=FirstEvent,LastEvent
      IF(.NOT.(UseMapping))THEN
        IF(Reactions%Process(iReaction)/=Process)CYCLE
      END IF
      Error=1
      IF(UseMapping)THEN
        iFirstEnergy=KernelEnergy_Option(1,iReaction)
        iSecondEnergy=KernelEnergy_Option(2,iReaction)
        Components=KernelComponents_Option(:,iReaction)
        nTerms=KernelTerms_Option(iReaction)
        TermWeights=KernelCouplings_Option(:,iReaction)
      ELSE
        iSpecies=Reactions%SpeciesChannel(iReaction)
        IF((iSpecies<1).OR.(iSpecies>Reactions%nSpecies))RETURN
        iFirstEnergy=MINVAL(Reactions%EnergyPair(:,iReaction))
        iSecondEnergy=MAXVAL(Reactions%EnergyPair(:,iReaction))
        IF((iFirstEnergy<1).OR.(iSecondEnergy>Reactions%nEnergy))RETURN
        IF(Process>=7)THEN
          IF(iSpecies>2)RETURN
          iFirstEnergy=Reactions%EnergyPair(2,iReaction)
          iSecondEnergy=Reactions%EnergyPair(1,iReaction)
          IF(Process==9)THEN
            iFirstEnergy=Reactions%EnergyPair(1,iReaction)
            iSecondEnergy=Reactions%EnergyPair(2,iReaction)
          END IF
        END IF
        IF(Reactions%CoefficientWeight(iReaction)<=0.0_DP)RETURN
        nTerms=1
        Components=[1,1]
        TermWeights=1.0_DP
        SELECT CASE(Process)
        CASE(1)
          Components(1)=1+MOD(iSpecies+1,2)
        CASE(2:4)
          IF(UseGeneralNES)THEN
            Components(1)=iSpecies
          ELSE
            nTerms=2
            Components=[1,2]
            TermWeights=Couplings(:,iSpecies)
            IF((Process>=3).AND.(Reactions%EnergyPair(2,iReaction)>Reactions%EnergyPair(1,iReaction)))Components=[2,1]
          END IF
        CASE(6)
          Components(1)=iSpecies
        CASE(7,8)
          Components(1)=iSpecies
        CASE(9)
          Components(1)=3-iSpecies
        END SELECT
      END IF
      Terms=0.0_DP
      DO iTerm=1,nTerms
        Error=1
        ! A structural zero coupling does not query a kernel or infer a
        ! reaction mask from a coefficient that merely rounded to zero.
        IF(TermWeights(iTerm)==0.0_DP)CYCLE
        iComponent=Components(iTerm)
        IF(Kernel(iFirstEnergy,iSecondEnergy,iComponent)<0.0_DP)THEN
          Error=2
          RETURN
        END IF
        Factors=[Kernel(iFirstEnergy,iSecondEnergy,iComponent),TermWeights(iTerm),KernelScale,Reactions%CoefficientWeight(iReaction)]
        IF(.NOT.(ReuseValues))Terms(iTerm) =PRODUCT(Factors)
        Error = 0
        Error = 0
      END DO
      IF(.NOT.(ReuseValues))Coefficients(iReaction) = SUM(Terms(1:nTerms))
      Error = 0
      Error = 0
    END DO
    Error=0
  END SUBROUTINE ComputeRawReactionCoefficients
  SUBROUTINE ComputeBremKernel(Material,Enabled,KernelWorkspace,Kernel,Error,IncidentCells_Option)
    ! Assemble the existing pp, nn and mixed free-nucleon bremsstrahlung contributions, skipping only exactly zero composition contributions.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Material(4)
    LOGICAL,INTENT(in)::Enabled
    REAL(DP),INTENT(inout)::KernelWorkspace(:,:,:)
    REAL(DP),INTENT(out)::Kernel(:,:)
    INTEGER,INTENT(out)::Error
    INTEGER,INTENT(out),OPTIONAL::IncidentCells_Option(2,3)
    REAL(DP),PARAMETER::BremPairWeights(3)=[1.0_DP,1.0_DP,28.0_DP/3.0_DP]
    REAL(DP) :: Fractions(3), &
      CompositionProduct
    REAL(DP) :: Coordinate(2)
    INTEGER::nEnergy,iPair,Incident(2)
    Kernel=0.0_DP
    Error=1
    IF(PRESENT(IncidentCells_Option))IncidentCells_Option=0
    nEnergy=SIZE(Kernel,1)
    IF((nEnergy<1).OR.(SIZE(Kernel,2)/=nEnergy))RETURN
    IF(.NOT.(Enabled))THEN
      Error=0
      RETURN
    END IF
    IF((SIZE(KernelWorkspace,1)/=nEnergy).OR.(SIZE(KernelWorkspace,2)/=nEnergy))return
    IF(SIZE(KernelWorkspace,3)<1)RETURN
    IF((Material(1)<=0.0_DP).OR.(Material(2)<=0.0_DP))RETURN
      CALL ComputeProtonMassFraction_TABLE(Material(1),Material(2),Material(3),Material(4),Fractions(1))
      CALL ComputeNeutronMassFraction_TABLE(Material(1),Material(2),Material(3),Material(4),Fractions(2))
    IF(ANY(Fractions(1:2)<0.0_DP))RETURN
    Fractions(3)=SQRT(Fractions(1))*SQRT(Fractions(2))
    Error=2
    Coordinate(2)=LOG10(Material(2)/Kelvin)
    DO iPair=1,3
      IF(Fractions(iPair)==0.0_DP)CYCLE
      Coordinate(1)=LOG10(Material(1)*Fractions(iPair)/(Gram/Centimeter**3))
          CALL ComputeAlignedOpacityTable(Process=5, &
      Component=1, &
      Enabled=.TRUE., &
      Coordinate=Coordinate, &
      Kernel=KernelWorkspace(:,:,1), &
      Error=Error)
      IF(Error /= 0)RETURN
      IF(PRESENT(IncidentCells_Option))IncidentCells_Option(:,iPair)=Incident
      Kernel=Kernel+BremPairWeights(iPair)*KernelWorkspace(:,:,1)
    END DO
    Error=0
  END SUBROUTINE ComputeBremKernel
  SUBROUTINE ComputeNESPairNuPairKernels(Process,Material,Enabled,Kernel,Error,IncidentCells_Option)
    ! Assemble the existing aligned NES/Pair/NuPair kernel components and their established species couplings.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::Process
    REAL(DP),INTENT(in)::Material(4)
    LOGICAL,INTENT(in)::Enabled
    REAL(DP),INTENT(out)::Kernel(:,:,:)
    INTEGER,INTENT(out)::Error
    INTEGER,INTENT(out),OPTIONAL::IncidentCells_Option(2)
    REAL(DP) :: Chemical, &
      OtherChemical, &
      Coordinate(2)
    INTEGER::nEnergy,iComponent,iTable,Incident(2)
    LOGICAL :: SwapComponents
    Kernel=0.0_DP
    Error=1
    IF(PRESENT(IncidentCells_Option))IncidentCells_Option=0
    nEnergy=SIZE(Kernel,1)
    IF((Process<2).OR.((Process>4).OR.(nEnergy<1)))RETURN
    IF(ANY(SHAPE(Kernel)/=[nEnergy,nEnergy,2]))RETURN
    IF(.NOT.(Enabled))THEN
      Error=0
      RETURN
    END IF
    IF((Material(1)<=0.0_DP).OR.(Material(2)<=0.0_DP))RETURN
      CALL ComputeElectronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),Chemical)
    IF(Process==4)THEN
      ! The value-only electron-neutrino helper does not supply derivatives;
      ! compose its documented mu_e+mu_p-mu_n from existing EOS responses.
        CALL ComputeProtonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),OtherChemical)
      Chemical=Chemical+OtherChemical
        CALL ComputeNeutronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),OtherChemical)
      Chemical=Chemical-OtherChemical
    END IF
    SwapComponents=Process==4.AND.Chemical<0.0_DP
    IF(SwapComponents)THEN
      Chemical=-Chemical
    END IF
    Error=2
    IF(Chemical<=0.0_DP)RETURN
    Coordinate=[LOG10(Material(2)/Kelvin),LOG10(Chemical/(BoltzmannConstant*Material(2)))]
    DO iComponent=1,2
      iTable=iComponent
      IF(SwapComponents)iTable=3-iComponent
          CALL ComputeAlignedOpacityTable(Process=Process, &
      Component=iTable, &
      Enabled=.TRUE., &
      Coordinate=Coordinate, &
      Kernel=Kernel(:,:,iComponent), &
      Error=Error)
      IF(Error /= 0)RETURN
    END DO
    IF(PRESENT(IncidentCells_Option))IncidentCells_Option=Incident
    Error=0
  END SUBROUTINE ComputeNESPairNuPairKernels
  SUBROUTINE InitializeNNSWorkspace(nEnergy, &
      Work, &
      Error)
    ! Allocate the original aligned NNS kernel plane used sequentially for neutron and proton contributions.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    INTEGER,INTENT(in)::nEnergy
    TYPE(NNSWorkspaceType),INTENT(inout)::Work
    INTEGER,INTENT(out)::Error
    INTEGER::AllocationStatus
    Error=1
    IF(nEnergy<1)RETURN
    CALL FinalizeNNSWorkspace(Work)
    ALLOCATE(Work%Kernel(nEnergy,nEnergy), &
             STAT=AllocationStatus)
    IF(AllocationStatus/=0)THEN
      CALL FinalizeNNSWorkspace(Work)
      RETURN
    END IF
    Error=0
  END SUBROUTINE InitializeNNSWorkspace
  SUBROUTINE FinalizeNNSWorkspace(Work)
    ! Release the owned NNS kernel plane; aligned physical tables are unchanged.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(NNSWorkspaceType),INTENT(inout)::Work
    IF(ALLOCATED(Work%Kernel))DEALLOCATE(Work%Kernel)
  END SUBROUTINE FinalizeNNSWorkspace
  SUBROUTINE ComputeNNSKernels(Material,Enabled,ApplyWeakMagnetism,ApplyManyBodyCorrection,Work,Phi,Error,IncidentCells_Option)
    ! Assemble the original neutron/proton NNS kernels with configured weak-magnetism and many-body corrections.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Material(4)
    LOGICAL,INTENT(in)::Enabled,ApplyWeakMagnetism,ApplyManyBodyCorrection
    TYPE(NNSWorkspaceType),INTENT(inout)::Work
    REAL(DP),INTENT(out)::Phi(:,:,:)
    INTEGER,INTENT(out)::Error
    INTEGER,INTENT(out),OPTIONAL::IncidentCells_Option(2,2)
    REAL(DP) :: Coordinate(2), &
      Chemical, &
      Response
    REAL(DP) :: WeakMagnetism(2), &
      Value, &
      OldValue
    INTEGER::nEnergy,iNucleon,iComponent,iE1,iE2,TableComponent,IncidentCells(2)
    Phi=0.0_DP
    IF(PRESENT(IncidentCells_Option))IncidentCells_Option=0
    Error=1
    nEnergy=SIZE(Phi,1)
    IF(ANY(SHAPE(Phi)/=[nEnergy,nEnergy,2]))RETURN
    IF(.NOT.(Enabled))THEN
      Error=0
      RETURN
    END IF
    IF(.NOT.(ALLOCATED(Work%Kernel)))RETURN
    IF(ANY(SHAPE(Work%Kernel)/=[nEnergy,nEnergy]))RETURN
    IF((Material(1)<=0.0_DP).OR.(Material(2)<=0.0_DP))RETURN
    IF(ApplyWeakMagnetism)THEN
      IF((.NOT.(ALLOCATED(NNS_Xi_Nu_N))).OR.((.NOT.(ALLOCATED(NNS_Xi_Nu_P))).OR.((.NOT.(ALLOCATED(NNS_Xi_NuBar_N))).OR.(.NOT.(ALLOCATED(NNS_Xi_NuBar_P))))))RETURN
      IF(MIN(SIZE(NNS_Xi_Nu_N),SIZE(NNS_Xi_Nu_P),SIZE(NNS_Xi_NuBar_N),SIZE(NNS_Xi_NuBar_P))<nEnergy)RETURN
    END IF
    Response=1.0_DP
    IF(ApplyManyBodyCorrection)THEN
        CALL ComputeNCManyBodyCorrection(Material(1)/(Gram/Centimeter**3)*(AvogadroConstantMKS*1.0e-39_DP),Material(2)/MeV,Material(3),Response)
        Error=0
      IF(Error /= 0)RETURN
    END IF
    Coordinate(1)=LOG10(Material(2)/Kelvin)
    DO iNucleon=1,2
      IF(iNucleon==1)THEN
        TableComponent=iNeutron_NNS
          CALL ComputeNeutronChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),Chemical)
      ELSE
        TableComponent=iProton_NNS
          CALL ComputeProtonChemicalPotential_TABLE(Material(1),Material(2),Material(3),Material(4),Chemical)
      END IF
      Coordinate(2)=Chemical/MeV
          CALL ComputeAlignedOpacityTable(Process=1, &
      Component=TableComponent, &
      Enabled=.TRUE., &
      Coordinate=Coordinate, &
      Kernel=Work%Kernel, &
      Error=Error)
      IF(Error /= 0)RETURN
      IF(PRESENT(IncidentCells_Option))IncidentCells_Option(:,iNucleon)=IncidentCells
      DO iE2=1,nEnergy
        WeakMagnetism=1.0_DP
        IF(ApplyWeakMagnetism)THEN
          IF(iNucleon==1)THEN
            WeakMagnetism=[NNS_Xi_Nu_N(iE2),NNS_Xi_NuBar_N(iE2)]
          ELSE
            WeakMagnetism=[NNS_Xi_Nu_P(iE2),NNS_Xi_NuBar_P(iE2)]
          END IF
        END IF
        DO iE1=1,iE2
          Value=Response*Work%Kernel(iE1,iE2)
          DO iComponent=1,2
            OldValue=Phi(iE1,iE2,iComponent)
            Phi(iE1,iE2,iComponent)=OldValue+WeakMagnetism(iComponent)*Value
          END DO
        END DO
      END DO
    END DO
    Error=0
  END SUBROUTINE ComputeNNSKernels
  SUBROUTINE ComputeNuclearCaptureCoefficients (Material, &
      Enabled, &
      NodeEnergies, &
      ElementWidths, &
      NodeWeights, &
      TargetValues, &
      Work, &
      Chi, &
      Error)
    ! Evaluate the original incoming-cell nuclear-EC spectrum and its emissivity divided by the same limited electron-neutrino equilibrium.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Material contains rho,T,Ye,Ym in native Thornado units; extended material arrays add orthonormal velocity/c.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    REAL(DP),INTENT(in)::Material(4),NodeEnergies(:),ElementWidths(:),NodeWeights(:)
    REAL(DP),INTENT(in)::TargetValues(:)
    LOGICAL,INTENT(in)::Enabled
    TYPE(NuclearCaptureWorkspaceType),INTENT(inout)::Work
    REAL(DP),INTENT(out)::Chi(:)
    INTEGER,INTENT(out)::Error
    REAL(DP),PARAMETER::Normalization=AvogadroConstantMKS*2.0_DP*(Pi*SpeedOfLightCGS)**2*hbarMeVs**3/Centimeter
    REAL(DP) :: Xh, &
      Ah
    REAL(DP) :: CaptureRate
    REAL(DP):: Factors(6)
    INTEGER :: iE, &
      nEnergy
    Chi=0.0_DP
    Error=1
    nEnergy=SIZE(NodeEnergies)
    IF((SIZE(TargetValues)/=nEnergy).OR.(SIZE(Chi)/=nEnergy))RETURN
    IF(.NOT.(Enabled))THEN
      Error=0
      RETURN
    END IF
    IF((Material(1)<=0.0_DP).OR.(Material(2)<=0.0_DP))RETURN
      CALL ComputeHeavyMassFraction_TABLE(Material(1),Material(2),Material(3),Material(4),Xh)
    IF(Xh==0.0_DP)THEN
      Error=0
      RETURN
    END IF
      CALL ComputeHeavyMassNumber_TABLE(Material(1),Material(2),Material(3),Material(4),Ah)
    Error=4
    IF((Xh<0.0_DP).OR.(Ah<=0.0_DP))RETURN
      CALL ComputeNuclearCaptureSpectrum( &
        D=Material(1), &
        T=Material(2), &
        Ye=Material(3), &
        Enabled=Enabled, &
        NodeEnergies=NodeEnergies, &
        ElementWidths=ElementWidths, &
        NodeWeights=NodeWeights, &
        Work=Work, &
        CaptureRate=CaptureRate, &
        Error=Error)
    IF(Error /= 0)RETURN
    Factors=[Material(1)/(Gram/Centimeter**3),Xh,1.0_DP/Ah,CaptureRate,0.0_DP,Normalization]
    DO iE=1,nEnergy
      Factors(5)=Work%NodeValues(iE)
      ! Same exact-zero emission skip as the existing nuclear EC path. A
      ! zero coefficients still enter the shared reaction mapping.
        IF(Factors(5)==0.0_DP)CYCLE
        CALL BalanceEmissionCoefficient( &
          EmissionFactors=Factors, &
          TargetValue=TargetValues(iE), &
          StructuralZero=.FALSE., &
          Chi=Chi(iE), &
          Error=Error)
      IF(Error /= 0)RETURN
    END DO
    Error=0
  END SUBROUTINE ComputeNuclearCaptureCoefficients
  SUBROUTINE BoundMuonCollisionCoefficients(Reactions,Point,Energy,Canonical,Rates,Error)
    ! Apply the explicitly selected experimental C bounds to muon EmAb and IMD while preserving their supplied limited equilibrium.
    ! Design: processmap, couplednative and normalizationpilot where selected.
    ! Energy is native; explicitly named MeV arrays and NodeEnergies/ElementWidths use MeV. Energy precedes species in flattened bins.
    ! Derived arguments document array order/units in their type definitions. Outputs and workspace storage must not alias inputs.
    ! Error: 0 success, 1 interface/storage, 2 physical/table domain, 4 numerical range, 5 allocation; existing-owner failures propagate.
    ! This procedure performs values only. Allocation belongs to initialization/finalization procedures.
    TYPE(CollisionReactionsType),INTENT(in) :: Reactions
    TYPE(CollisionPointType),INTENT(in) :: Point
    REAL(DP),INTENT(in) :: Energy(:),Canonical(:)
    TYPE(CollisionRatesType),INTENT(inout) :: Rates
    INTEGER,INTENT(out) :: Error
    INTEGER :: iBin,iSpecies,iReaction,FirstBin,SecondBin
    REAL(DP) :: LogChi,LogEmissionBound,LogAbsorptionBound
    REAL(DP) :: LogGain,LogLoss,LogPhysicalRatio,LogDiscreteRatio,SelectedLogLoss,SelectedLogGain
    REAL(DP) :: ChemicalDifference
    INTEGER,PARAMETER :: iProcess_IMD=9
    Error=1
    IF(.NOT.Point%BoundMuonCoefficients)THEN
      Error=0
      RETURN
    END IF
    IF(Point%ThermalEnergy<=0.0_DP.OR.SIZE(Energy)/=Reactions%nEnergy)RETURN
    IF(SIZE(Canonical)/=SIZE(Reactions%Process))RETURN
    Error=4
    DO iBin=1,Reactions%nEnergy*Reactions%nSpecies
      iSpecies=(iBin-1)/Reactions%nEnergy+1
      IF(iSpecies/=3.AND.iSpecies/=4)CYCLE
      IF(Rates%Chi(iBin)==0.0_DP)CYCLE
      IF(Point%TargetValues(iBin)<=0.0_DP.OR.Point%Vacancies(iBin)<=0.0_DP)RETURN
      LogChi=LOG(Rates%Chi(iBin))
      LogEmissionBound=LogChi+Point%LogFermiDirac(iBin)-LOG(Point%TargetValues(iBin))
      LogAbsorptionBound=LogChi+Point%LogFermiDiracVacancy(iBin)-LOG(Point%Vacancies(iBin))
      Rates%Chi(iBin)=EXP(MIN(LogEmissionBound,LogAbsorptionBound))
    END DO
    DO iReaction=1,SIZE(Reactions%Process)
      IF(Reactions%Process(iReaction)/=iProcess_IMD)CYCLE
      IF(Canonical(iReaction)==0.0_DP)CYCLE
      IF(Canonical(iReaction)<0.0_DP)RETURN
      FirstBin=Reactions%Bins(1,iReaction)
      SecondBin=Reactions%Bins(2,iReaction)
      IF(MIN(Point%TargetValues(FirstBin),Point%TargetValues(SecondBin), &
             Point%Vacancies(FirstBin),Point%Vacancies(SecondBin))<=0.0_DP)RETURN
      ChemicalDifference=Point%ElectronChemicalPotential-Point%MuonChemicalPotential
      IF(Reactions%SpeciesChannel(iReaction)==2)ChemicalDifference=-ChemicalDifference
      LogPhysicalRatio=(ChemicalDifference-Energy(Reactions%EnergyPair(1,iReaction)) &
                         -Energy(Reactions%EnergyPair(2,iReaction)))/Point%ThermalEnergy
      LogLoss=LOG(Canonical(iReaction))
      LogGain=LogLoss+LogPhysicalRatio
      LogDiscreteRatio=LOG(Point%TargetValues(FirstBin))+LOG(Point%TargetValues(SecondBin)) &
                        -LOG(Point%Vacancies(FirstBin))-LOG(Point%Vacancies(SecondBin))
      SelectedLogLoss=MIN(LogLoss,LogGain-LogDiscreteRatio)
      SelectedLogGain=SelectedLogLoss+LogDiscreteRatio
      IF(MAX(SelectedLogGain,SelectedLogLoss)>LOG(HUGE(1.0_DP)))RETURN
      Rates%Gain(iReaction)=EXP(SelectedLogGain)
      Rates%Loss(iReaction)=EXP(SelectedLogLoss)
    END DO
    Error=0
  END SUBROUTINE BoundMuonCollisionCoefficients

END MODULE TwoMoment_CollisionCoefficientsModule
