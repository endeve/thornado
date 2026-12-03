MODULE TwoMoment_CollisionTypesModule

  ! Typed native-stage data and ownership contract (sec:interfaces).
  ! No numerical iteration, opacity routine or EOS routine is owned here.
  ! Bin order is energy first within species; radiation arrays use occupation
  ! number then orthonormal flux. Native units are supplied by the existing
  ! Thornado UnitsModule setup.
  USE KindModule, ONLY: DP
  USE,INTRINSIC :: ISO_FORTRAN_ENV,ONLY:INT64
  IMPLICIT NONE
  PRIVATE

  ! Existing collision-diagnostic process order, shared by coefficient,
  ! source and application owners. EC remains in the established EmAb entry.
  INTEGER,PARAMETER,PUBLIC :: iC_EmAb=1,iC_Iso=2,iC_NNS=3,iC_NES=4,iC_Pair=5
  INTEGER,PARAMETER,PUBLIC :: iC_NuPair=6,iC_Brem=7,iC_NMS=8,iC_LFE=9,iC_LFC=10,iC_IMD=11,nC=11
  INTEGER,PARAMETER,PUBLIC :: CollisionProcessIndex(9) = &
    [iC_NNS,iC_NES,iC_Pair,iC_NuPair,iC_Brem,iC_NMS,iC_LFE,iC_LFC,iC_IMD]

  INTEGER, PARAMETER, PUBLIC :: RadiationRecoveryAnderson=2

  ! One independent spatial DG node, with all energy/species bins retained.
  ! Flattened bin index = (species-1)*nEnergy+energy. Spatial DG dimensions
  ! remain stage metadata; this pointwise container does not imply nDOFX=1.
  TYPE, PUBLIC :: CollisionPointType
    ! Optional experimental C normalization data from the same physical FD
    ! query before energy limiting. All chemical/thermal values use native
    ! energy units. Logarithms are dimensionless, indexed by flattened bin.
    LOGICAL :: BoundMuonCoefficients=.FALSE.
    REAL(DP) :: ElectronChemicalPotential=0.0_DP,MuonChemicalPotential=0.0_DP,ThermalEnergy=0.0_DP
    REAL(DP),ALLOCATABLE :: LogFermiDirac(:),LogFermiDiracVacancy(:)
    REAL(DP), ALLOCATABLE :: TargetValues(:), Vacancies(:), Departures(:)
    REAL(DP), ALLOCATABLE :: Flux(:,:) ! (3,nBins), orthonormal occupation moments
    ! Absolute physical values and finite changes are separate from the
    ! equilibrium departure. A tiny occupation is not reconstructed by
    ! subtracting two much larger, independently rounded numbers.
    REAL(DP), ALLOCATABLE :: Occupations(:),ActualVacancies(:),OccupationChanges(:),FluxChanges(:,:)
  END TYPE CollisionPointType



  TYPE, PUBLIC :: CollisionRatesType
    ! C supplies IMD Gain explicitly; shared sources must not reconstruct it
    ! a second time from Loss and the limited equilibrium target.
    LOGICAL :: PreserveIMDProduction=.FALSE.
    ! Chi is EmAb/EC relaxation towards the same discrete target; Sigma is
    ! additional angular damping. Gain/Loss include the shared reaction quadrature weights.
    REAL(DP), ALLOCATABLE :: Chi(:), Sigma(:), Gain(:), Loss(:)
    ! Optional diagnostic decomposition of the SAME scalar angular opacities.
    REAL(DP), ALLOCATABLE :: SigmaByProcess(:,:) ! (nBins,nC), inverse native length
  END TYPE CollisionRatesType

  TYPE, PUBLIC :: CollisionReactionsType
    ! InitializeCollisionReactions owns canonical ordering/range checks.
    ! After initialization keep indices, weights, process ordering and family
    ! factors immutable. Imported stage fixtures validate the same layout at
    ! their input boundary before invoking numerical consumers.
    INTEGER :: nEnergy = 0, nSpecies = 0
    INTEGER, ALLOCATABLE :: Bins(:,:) ! (2,nReactions), energy/species bins participating in each reaction
    LOGICAL, ALLOCATABLE :: IsPair(:) ! false: transfer (+A,-B); true: pair (+A,+B)
    REAL(DP), ALLOCATABLE :: NumberWeights(:) ! positive; immutable phase-space weights
    ! Canonical process IDs: NNS,NES,Pair,NuPair,Brem,NMS,LFE,LFC,IMD.
    ! EnergyPair(:,iReaction)=(R,Q); SpeciesChannel is s in the design mapping.
    ! The coefficient adapter applies NumberWeights(A)*OpacityWeight(Q)
    ! once to raw paired kernels. FamilySourceFactor rows are e,mu,tau
    ! integer charges q_A+sign*q_B, computed before multiplying a current.
    INTEGER, ALLOCATABLE :: Process(:), EnergyPair(:,:), SpeciesChannel(:), FamilySourceFactor(:,:)
    LOGICAL, ALLOCATABLE :: PreserveGain(:)
    REAL(DP), ALLOCATABLE :: CoefficientWeight(:)
  END TYPE CollisionReactionsType
  TYPE, PUBLIC :: CollisionResidualType
    ! One point of the spatial DG block. All spectral bins are flattened
    ! as (species-1)*nEnergy+energy; vector components are orthonormal.
    REAL(DP),ALLOCATABLE :: Radiation(:,:) ! (4,nBins), number then momentum
    REAL(DP) :: Conservation(6)=0.0_DP,MatterSource(6)=0.0_DP
    REAL(DP) :: TauConservation=0.0_DP
    REAL(DP) :: FamilySource(3)=0.0_DP
    ! Direct native source rows, not a moment of rounded radiation rows.
    LOGICAL :: HasNativeSource=.FALSE.
    REAL(DP) :: NativeSource(7)=0.0_DP
    ! Optional acceptance inventory from the SAME source traversal, ordered
    ! (e,mu,tau,energy,p1,p2,p3). Valid only when explicitly requested.
    LOGICAL :: HasSourceInventory=.FALSE.
    REAL(DP) :: SourceInventory(7)=0.0_DP
    ! acceptanceexact fixed absolute inventories, same seven-row ordering.
    LOGICAL :: HasConservationInventory=.FALSE.
    REAL(DP) :: ConservationInventory(7)=0.0_DP
    REAL(DP) :: MatterSourceInventory(7)=0.0_DP
  END TYPE CollisionResidualType


  TYPE, PUBLIC :: CollisionMomentLiftType
    ! Design acceptanceexact: stage-fixed sparse right inverse of the native
    ! moment rows. Radiation columns are FIELD-MAJOR, not Fortran RESHAPE of
    ! a (4,nBins) array. All family rows, including inactive ones, are present.
    LOGICAL :: Ready=.FALSE.
    INTEGER :: nBins=0,nFamilies=0
    INTEGER, ALLOCATABLE :: Support(:)
    REAL(DP), ALLOCATABLE :: MomentMap(:,:),Lift(:,:)
  END TYPE CollisionMomentLiftType

  TYPE, PUBLIC :: CollisionAcceptanceType
    ! sec:acceptanceexact: fixed stage data. InitialRadiationNorm is N_s^in.
    ! Incoming(4,nBins) stores recovered primitive occupation/orthonormal flux
    ! only for the capacity preference of the lazy moment lift. It is never
    ! substituted for the supplied conserved incoming data in the residual.
    ! Weights have the existing native number/energy contraction units.
    LOGICAL :: Ready=.FALSE.
    INTEGER :: nEnergy=0,nSpecies=0,MaxCorrections=0
    REAL(DP) :: Cap=1.0_DP
    TYPE(CollisionMomentLiftType) :: MomentLift = CollisionMomentLiftType()
    REAL(DP), ALLOCATABLE :: InitialRadiationNorm(:),NumberWeights(:),EnergyWeights(:),Incoming(:,:)
  END TYPE CollisionAcceptanceType


  TYPE, PUBLIC :: CollisionAcceptanceResultType
    ! Tests: 0 not evaluated, 1 pass, 2 fail. Invalid computation returns Error.
    ! Norms retain physical units; no overflowing diagnostic ratio is formed.
    LOGICAL :: Accepted=.FALSE.,ReferenceAvailable=.FALSE.
    INTEGER :: RadiationTest(4,6)=0,ReferenceTest(4,6)=0,ConservationTest(7)=0,SourceTest(7)=0
    REAL(DP) :: RadiationNorm(4,6)=0.0_DP,ReferenceNorm(4,6)=0.0_DP,SpeciesScale(6)=0.0_DP
    ! Values/scales actually used by CheckAcceptance; fixed native ordering
    ! e,mu,tau,energy,p1:3. Tests identify unused rows. No error certificates.
    REAL(DP) :: ConservationResidual(7)=0.0_DP,ConservationScale(7)=0.0_DP
    REAL(DP) :: SourceResidual(7)=0.0_DP,SourceScale(7)=0.0_DP
  END TYPE CollisionAcceptanceResultType

  TYPE, PUBLIC :: RadiationRecoveryInfoType
    ! Actual incoming conversion diagnostics. NativeDefect and its norm
    ! are measured at the last assessed admissible physical primitive tuple.
    INTEGER::Error=1,Iterations=0,ForwardEvaluations=0,LinearSolves=0
    ! ForwardEvaluations counts shared forward-map calls; the existing
    ! Anderson loop has its own AndersonIterations (not included in that count).
    INTEGER::Method=RadiationRecoveryAnderson,AndersonIterations=0,AssessmentCalls=0
    REAL(DP)::ForwardResidualNorm=0.0_DP,NativeDefect(4)=0.0_DP
  END TYPE RadiationRecoveryInfoType

  TYPE, PUBLIC :: IncomingRadiationType
    ! One DG spatial node's incoming cache, all spectral/species bins.
    ! Native is the caller's AUTHORITATIVE orthonormal tuple, never a new
    ! forward image. Ready plus Bypass distinguishes unchanged stages from
    ! recovered inputs. This cache is not a nonlinear-stage success record.
    LOGICAL :: Ready=.FALSE.,Bypass=.FALSE.
    INTEGER :: Method=RadiationRecoveryAnderson
    REAL(DP) :: Beta(3)=0.0_DP,Cap=1.0_DP
    REAL(DP),ALLOCATABLE :: Native(:,:),Primitive(:,:)
    ! sec:v2recoverycomparison: signed T(recovered)-Native, (4,nBins).
    ! This is fixed input data, NOT an uncertainty radius or collision source.
    REAL(DP),ALLOCATABLE :: NativeDefect(:,:)
    ! sec:v2recoverycomparison: M(projected reference)-M(Anderson result),
    ! (energy,momentum1:3,bin), dimensionless orthonormal moments. Fixed input.
    ! Actual entry projection change in native moments, separate from C2P roundoff.
    REAL(DP),ALLOCATABLE :: LimitingNativeIncrement(:,:)
    REAL(DP),ALLOCATABLE :: ExchangeDefect(:,:)
    ! Current adapter supplies no separate exchange radiation input: freeze
    ! its reference before projection. ExchangeDefect preserves that reference;
    ! family reference always uses Native.
    LOGICAL :: ExchangeFromRecovery=.FALSE.
    TYPE(RadiationRecoveryInfoType),ALLOCATABLE :: Recovery(:)
  END TYPE IncomingRadiationType


  TYPE, PUBLIC :: CollisionAcceptanceWorkspaceType
    ! Scratch owned by the stage. No opacity/EOS routines or incoming error certificates.
    REAL(DP), ALLOCATABLE :: ReferenceRadiation(:,:),Weighted(:),UnitValues(:)
  END TYPE CollisionAcceptanceWorkspaceType







  INTEGER,PARAMETER,PUBLIC :: iMatterYe=1,iMatterYm=2,iMatterEnergy=3,iMatterS1=4,iMatterS2=5,iMatterS3=6
  INTEGER,PARAMETER,PUBLIC :: iThermalT=1,iThermalYe=2,iThermalYm=3

  TYPE,PUBLIC :: CollisionStageType
    ! Explicit experimental C selection, default standard normalization A.
    LOGICAL :: BoundMuonCoefficients=.FALSE.,CollectProcessSources=.FALSE.
    ! One independent spatial DG-node kernel. nDOFX describes the actual
    ! spatial polynomial space; this pointwise stage does not assume FV.
    INTEGER :: nEnergy=0,nSpecies=0,nDOFE=0,nDOFX=0,PointIndex=0
    REAL(DP) :: dt=0.0_DP,Cap=1.0_DP,Rtol=0.0_DP,SourceTolerance=0.0_DP
    REAL(DP) :: IncomingMaterial(4)=0.0_DP,IncomingBeta(3)=0.0_DP,IncomingEnergy=0.0_DP
    ! Feasibility ordering: T,Ye,Ym,beta1:3; EOS bounds are supplied, not
    ! guessed by the solver. ProtonBounds constrain Ye+Ym. Inactive fields
    ! stay fixed and have no optimization coordinate.
    REAL(DP) :: MaterialLower(6)=0.0_DP,MaterialUpper(6)=0.0_DP,ProtonBounds(2)=0.0_DP,VelocityBound=0.0_DP
    ! Configured electron EmAb/nuclear EC and muon EmAb source directions.
    ! Used only to choose independent family rows of the coupled-AA block;
    ! this metadata never enables a physical rate or changes ActiveMatter.
    LOGICAL :: EmissionAbsorptionEnabled(2)=.FALSE.
    LOGICAL :: ActiveMatter(6)=.FALSE.
    REAL(DP),ALLOCATABLE :: Energy(:,:),QuadratureWeights(:),Reconstruction(:,:),NumberWeights(:),EnergyWeights(:)
    REAL(DP),ALLOCATABLE :: Native(:,:),PrimitiveEstimate(:,:)
    LOGICAL :: InteractionsEnabled=.TRUE.
    TYPE(CollisionReactionsType) :: Reactions
  END TYPE CollisionStageType

  TYPE,PUBLIC :: CollisionOptionsType
    ! Work ceilings, not physical convergence tolerances. MaxCorrections limits
    ! the existing final diagnostic compatibility solve; no rescue is executed.
    INTEGER :: MaxUpdates=0,MaxCoefficientEvaluations=0,MaxCorrections=0,MaxRecoveryIterations=0
    REAL(DP) :: MaxWallTime=0.0_DP
  END TYPE CollisionOptionsType

  TYPE,PUBLIC :: CollisionRequestType
    LOGICAL :: NeedMicrophysics=.TRUE.,NeedEquilibrium=.TRUE.
    ! RecoverTemperature reuses the existing EOS inversion for the supplied
    ! conserved-candidate SpecificEnergy, in native specific-energy units.
    LOGICAL :: RecoverTemperature=.FALSE.
    REAL(DP) :: SpecificEnergy=0.0_DP
  END TYPE CollisionRequestType

  TYPE,PUBLIC :: CollisionEvaluationType
    ! Caller-owned opacity/EOS routines output, allocated before a query. Point's target
    ! fields are filled by the existing common limiter; no second equilibrium.
    REAL(DP) :: SpecificEnergy=0.0_DP
    REAL(DP) :: RecoveredTemperature=0.0_DP
    ! sec:coupledmaterialresponse: actual charged-muon EOS potential, native
    ! energy units, from this evaluation's common target query. Not mu_nu_mu
    ! and not a derivative; replaced whenever the limited target is refreshed.
    REAL(DP) :: MuonChemicalPotential=0.0_DP
    ! sec:coupledmaterialresponse: finite classical capacity estimate for
    ! zero Ym or MuonChemicalPotential, in native fraction units. Refreshed
    ! by the SAME target query; zero when muon coupling is disabled. This
    ! is not a physical source, an independent increment or a derivative.
    REAL(DP) :: MuonZeroCapacity=0.0_DP
    TYPE(CollisionPointType) :: Point
    TYPE(CollisionRatesType) :: Rates
    LOGICAL,ALLOCATABLE :: StructuralTargetZero(:)
    LOGICAL :: ValuesReady=.FALSE.
    LOGICAL :: EquilibriumReady=.FALSE.,RatesReady=.FALSE.,ActualCoefficients=.FALSE.
  END TYPE CollisionEvaluationType

  TYPE,PUBLIC :: CollisionStatusType
    INTEGER :: Code=1,PointIndex=0
    CHARACTER(96) :: Operation=''
    CHARACTER(192) :: Reason=''
    INTEGER :: Updates=0,CoefficientEvaluations=0,TargetEvaluations=0,RecoverySteps=0
    ! CoefficientCalls counts actual coefficient queries, including target-only
    ! queries. CoefficientEvaluations counts opacity calculations; EOS inversion
    ! and limited-equilibrium queries are counted separately.
    INTEGER :: CoefficientCalls=0,ForwardEOSEvaluations=0
    ! Coupled-AA primary work; probes call only finite decoder/existing EOS.
    INTEGER :: SourceEvaluations=0,NumberBlockSolves=0,AdmissibilityProbes=0,AdmissibilityRejections=0
    REAL(DP) :: SourceSeconds=0.0_DP,NumberBlockSeconds=0.0_DP,AdmissibilitySeconds=0.0_DP
    REAL(DP) :: RecoverySeconds=0.0_DP ! elapsed incoming-recovery time only
  END TYPE CollisionStatusType


  ABSTRACT INTERFACE
    SUBROUTINE ComputeCollisionCoefficientsInterface(Stage,Material,Request,Evaluation,Status)
      ! sec:interfaces: physical coefficient value routine used by the stage.
      ! Stage is immutable DG metadata/native input. Material(6) is native
      ! T,Ye,Ym,beta1:3 at fixed rho. Request selects microphysics, equilibrium and temperature inversion. Evaluation owns disjoint preallocated output fields; Status
      ! returns actual failure and work counts. No hidden physics fallback. Concrete owner: EvaluateCoefficients.
      IMPORT :: DP,CollisionStageType,CollisionRequestType,CollisionEvaluationType,CollisionStatusType
      TYPE(CollisionStageType),INTENT(in)::Stage
      REAL(DP),INTENT(in)::Material(6) ! T,Ye,Ym,beta1:3; density fixed in Stage
      TYPE(CollisionRequestType),INTENT(in)::Request
      TYPE(CollisionEvaluationType),INTENT(inout)::Evaluation
      TYPE(CollisionStatusType),INTENT(out)::Status
    END SUBROUTINE ComputeCollisionCoefficientsInterface
  END INTERFACE
  PUBLIC :: ComputeCollisionCoefficientsInterface



  TYPE,PUBLIC :: CollisionStateType
    ! b=(T,Ye,Ym,beta1:3), a=(electron,muon,energy,momentum1:3).
    ! Change is (number,orthonormal flux1:3,bin), always measured from the
    ! immutable incoming state rather than the last nonlinear base.
    REAL(DP) :: Material(6)=0.0_DP,MatterTransfer(6)=0.0_DP
    ! SpecificEnergy follows the conserved increment, not a new forward-EOS
    ! value. Material remains the physical T,Ye,Ym,beta used by opacity/EOS routines.
    REAL(DP) :: SpecificEnergy=0.0_DP
    REAL(DP) :: NativeChange(7)=0.0_DP,FrameMoment(7)=0.0_DP
    REAL(DP),ALLOCATABLE :: Change(:,:)
  END TYPE CollisionStateType


  TYPE,PUBLIC :: CollisionStageResultType
    ! Only Accepted authorizes committing a stage. On failure these are
    ! the last accepted nonlinear state and its physical diagnostics.
    LOGICAL :: Accepted=.FALSE.
    TYPE(CollisionStateType) :: State
    TYPE(CollisionPointType) :: Radiation
    REAL(DP),ALLOCATABLE :: NativeIncrement(:,:)
    ! Entry limiting only; excluded from collision matter exchange and R/H/G.
    ! LimitingMoments: e,mu,tau,energy,orthonormal momentum1:3, using the
    ! stage density-normalized number/energy contractions.
    REAL(DP),ALLOCATABLE :: LimitingNativeIncrement(:,:)
    REAL(DP) :: LimitingMoments(7)=0.0_DP
    ! Report the fixed signed input correction separately from collision output.
    REAL(DP),ALLOCATABLE :: IncomingNativeDefect(:,:)
    LOGICAL :: IncomingExchangeFromRecovery=.FALSE.
    TYPE(CollisionAcceptanceResultType) :: Metrics
    ! Compact application diagnostics shared by both balanced solvers;
    ! no caller needs access to a solver-specific workspace.
    REAL(DP) :: InitialRadiationNorm(6)=0.0_DP,FirstRadiationScale(6)=0.0_DP
    REAL(DP) :: FamilySource(3)=0.0_DP
    ! Accepted instantaneous physical source, e/mu/tau then comoving E,p1:3,
    ! per baryon/specific-energy native normalization; never a finite increment.
    REAL(DP) :: SourceByProcess(7,nC)=0.0_DP
    REAL(DP),ALLOCATABLE :: SpectralSourceByProcess(:,:,:) ! (4,nBins,nC)
  END TYPE CollisionStageResultType

END MODULE TwoMoment_CollisionTypesModule
