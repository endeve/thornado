MODULE TwoMoment_CoupledLeptonExchangeModule_OrderV

  ! Frozen family and total-number corrections of sec:couplednative.
  ! Reuses canonical reaction currents; owns no EOS, opacities, target limiter,
  ! nonlinear iteration or physical acceptance. Storage is point-private and
  ! reused while reaction topology is unchanged. All arithmetic is .
  USE KindModule, ONLY: DP
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
  USE TwoMoment_CollisionTypesModule, ONLY: &
    CollisionReactionsType, CollisionRatesType, CollisionPointType
  USE TwoMoment_DiscreteCollisionModule_OrderV, ONLY: ComputeInitialReactionCurrent
  USE TwoMoment_DiscreteCollisionModule_OrderV, ONLY: &
    AccumulateEmissionFamilySource,AccumulateReactionFamilySource, &
    FinalizeFamilySource,iProcess_IMD
  USE TwoMoment_CappedLossModule_OrderV, ONLY: &
    BuildLeptonChargePath_OrderV, InvertLeptonChargePath_OrderV, SolveMonotoneChargeQuadratic
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: CoupledLeptonExchangeWorkType, InitializeCoupledLeptonExchange, CorrectCoupledLeptonExchange
  PUBLIC :: CorrectCoupledNumberMoment

  INTEGER, PARAMETER :: nFamilies = 3

  TYPE :: CoupledLeptonExchangeWorkType
    ! Structural arrays belong to the exact enabled Reactions configuration.
    ! Component lists, LeptonSourceFirst/LeptonSourceNext (nonzero family
    ! exchange) and FlavorFirst/FlavorNext (electron-muon exchange) are
    ! immutable after setup. Neutral reactions still connect their bins.
    INTEGER :: nBins = 0, nComponents = 0
    INTEGER, ALLOCATABLE :: Component(:), BinFirst(:), BinNext(:), LeptonSourceFirst(:), LeptonSourceNext(:)
    INTEGER, ALLOCATABLE :: FlavorFirst(:), FlavorNext(:), PairFirst(:), PairNext(:)
    INTEGER, ALLOCATABLE :: Family(:), FamilyBin(:,:), CrossingBin(:,:)
    REAL(DP), ALLOCATABLE :: ChargeSign(:), Direction(:), DirectionWeight(:), Population(:), PopulationDeparture(:)
    REAL(DP), ALLOCATABLE :: Crossing(:,:), ChargeValue(:,:), ChargeSlope(:,:)
    LOGICAL, ALLOCATABLE :: CrossingAtCap(:,:)
    INTEGER :: FamilyCount(nFamilies) = 0
  END TYPE CoupledLeptonExchangeWorkType

CONTAINS

  SUBROUTINE InitializeCoupledLeptonExchange(Reactions, Work, Error)
    ! Construct structural connected components and adjacency once per mask.
    ! Reactions is immutable. Work owns all storage, is reset here, and must not
    ! be shared between simultaneous point solves. Error is allocation status
    ! or 1 for unsupported species/invalid bin mapping. No rates are evaluated.
    TYPE(CollisionReactionsType), INTENT(in) :: Reactions
    TYPE(CoupledLeptonExchangeWorkType), INTENT(inout) :: Work
    INTEGER, INTENT(out) :: Error
    INTEGER :: nBins, nReactions, iBin, iReaction, iA, iB, RootA, RootB, iComponent, iSpecies
    INTEGER :: PreviousReaction, NextReaction
    INTEGER, ALLOCATABLE :: Parent(:), TreeSize(:), RootComponent(:)
    Work = CoupledLeptonExchangeWorkType()
    Error = 1
    IF ( Reactions%nSpecies /= 2 .AND. Reactions%nSpecies /= 6 ) RETURN
    nBins = Reactions%nEnergy*Reactions%nSpecies
    nReactions = SIZE(Reactions%IsPair)
    ALLOCATE(Work%Component(nBins),Work%BinFirst(nBins),Work%BinNext(nBins), &
      Work%LeptonSourceFirst(nBins),Work%LeptonSourceNext(nReactions),Work%FlavorFirst(nBins), &
      Work%FlavorNext(nReactions),Work%PairFirst(nBins),Work%PairNext(nReactions),Work%Family(nBins),Work%FamilyBin(nBins,nFamilies), &
      Work%CrossingBin(2*nBins+1,nFamilies),Work%ChargeSign(nBins),Work%Direction(nBins), &
      Work%DirectionWeight(nBins),Work%Population(nBins),Work%PopulationDeparture(nBins),Work%Crossing(2*nBins+1,nFamilies), &
      Work%ChargeValue(2*nBins+1,nFamilies),Work%ChargeSlope(2*nBins+2,nFamilies), &
      Work%CrossingAtCap(2*nBins+1,nFamilies),Parent(nBins),TreeSize(nBins), &
      RootComponent(nBins),STAT=Error)
    IF ( Error /= 0 ) RETURN
    DO iBin = 1, nBins
      Parent(iBin) = iBin
      iSpecies = (iBin-1)/Reactions%nEnergy+1
      Work%Family(iBin) = (iSpecies+1)/2
      Work%ChargeSign(iBin) = 1.0_DP
      IF ( MOD(iSpecies,2) == 0 ) Work%ChargeSign(iBin) = -1.0_DP
    END DO
    TreeSize = 1
    DO iReaction = 1, nReactions
      iA = Reactions%Bins(1,iReaction)
      iB = Reactions%Bins(2,iReaction)
      Error = 1
      IF ( MIN(iA,iB) < 1 .OR. MAX(iA,iB) > nBins ) RETURN
      RootA = ComponentRoot(iA)
      RootB = ComponentRoot(iB)
      IF ( RootA /= RootB ) THEN
        IF ( TreeSize(RootA) < TreeSize(RootB) ) THEN
          Parent(RootA) = RootB
          TreeSize(RootB) = TreeSize(RootB)+TreeSize(RootA)
        ELSE
          Parent(RootB) = RootA
          TreeSize(RootA) = TreeSize(RootA)+TreeSize(RootB)
        END IF
      END IF
    END DO
    RootComponent = 0
    Work%BinFirst = 0
    Work%FlavorFirst = 0
    Work%FlavorNext = 0
    Work%PairFirst = 0
    Work%PairNext = 0
    Work%LeptonSourceNext = 0
    Work%LeptonSourceFirst = 0
    DO iBin = 1, nBins
      RootA = ComponentRoot(iBin)
      IF ( RootComponent(RootA) == 0 ) THEN
        Work%nComponents = Work%nComponents+1
        RootComponent(RootA) = Work%nComponents
      END IF
      iComponent = RootComponent(RootA)
      Work%Component(iBin) = iComponent
      Work%BinNext(iBin) = Work%BinFirst(iComponent)
      Work%BinFirst(iComponent) = iBin
    END DO
    DO iReaction = 1, nReactions
      iA = Reactions%Bins(1,iReaction)
      iB = Reactions%Bins(2,iReaction)
      iComponent = Work%Component(iA)
      ! PairFirst/PairNext fix the traversal order for the total-number source.
      IF ( Reactions%IsPair(iReaction) ) THEN
        Work%PairNext(iReaction) = Work%PairFirst(iComponent)
        Work%PairFirst(iComponent) = iReaction
      END IF
      ! All reactions define Component connectivity above. Only reactions
      ! with actual family exchange belong in the shared-lepton source walk.
      ! Neutral scattering/pair reactions are
      ! structural no-ops here, not small currents to evaluate and discard.
      IF ( ANY(Reactions%FamilySourceFactor(:,iReaction) /= 0) ) THEN
        Work%LeptonSourceNext(iReaction) = Work%LeptonSourceFirst(iComponent)
        Work%LeptonSourceFirst(iComponent) = iReaction
      END IF
      IF ( Reactions%FamilySourceFactor(1,iReaction) /= 0 .AND. Reactions%FamilySourceFactor(2,iReaction) /= 0 ) THEN
        Work%FlavorNext(iReaction) = Work%FlavorFirst(iComponent)
        Work%FlavorFirst(iComponent) = iReaction
      END IF
    END DO
    ! Head insertion above reverses reaction order. Restore ascending order
    ! only for LeptonSourceFirst/LeptonSourceNext, so SharedSources adds the
    ! same terms in the same order as ComputeCollisionSources. Bin, pair
    ! and flavor-path lists retain their existing traversal order.
    DO iComponent = 1, Work%nComponents
      PreviousReaction = 0
      iReaction = Work%LeptonSourceFirst(iComponent)
      DO WHILE ( iReaction /= 0 )
        NextReaction = Work%LeptonSourceNext(iReaction)
        Work%LeptonSourceNext(iReaction) = PreviousReaction
        PreviousReaction = iReaction
        iReaction = NextReaction
      END DO
      Work%LeptonSourceFirst(iComponent) = PreviousReaction
    END DO
    Work%nBins = nBins
    Error = 0
  CONTAINS
    INTEGER FUNCTION ComponentRoot(Bin)
      ! Union-by-size tree lookup in initializer-owned Parent; no rates or
      ! mutation of Reactions. The loop follows arbitrary-depth component trees.
      INTEGER, INTENT(in) :: Bin
      ComponentRoot = Bin
      DO WHILE ( Parent(ComponentRoot) /= ComponentRoot )
        ComponentRoot = Parent(ComponentRoot)
      END DO
    END FUNCTION ComponentRoot
  END SUBROUTINE InitializeCoupledLeptonExchange

  SUBROUTINE CorrectCoupledNumberMoment &
    ( Reactions, Rates, Point, TimeStep, DnuMax, NumberFactor, NumberLoss, &
      DnuProposal, NativeNumberChange, ProposalDeparture, Work, PopulationCorrection, Error, Reason )
    ! Primary bounded total-number correction of sec:couplednative. It follows
    ! the positive loss proposal inside FormConservedMap, before the final
    ! shared family-source correction. No material or opacity query,
    ! derivative, iterative nonlinear solve, alternate map or acceptance occurs.
    ! Reactions/Rates/Point are immutable; flattened bins are species-major with
    ! energy fastest. TimeStep and NumberLoss use matching native time units.
    ! NumberFactor(nBins)=1+Beta.proposal_flux_ratio, dimensionless and positive.
    ! DnuProposal is the positive-loss BEFORE-cap density, dimensionless;
    ! NativeNumberChange is its independent finite native number increment.
    ! ProposalDeparture is its independent DnuProposal-F0. DnuMax is the
    ! configured occupation cap. Arrays must be disjoint from mutable outputs.
    ! Work owns the unchanged connected-component and pair adjacency.
    ! PopulationCorrection(nBins), INTENT(inout), starts at zero in the
    ! normal caller; add this block's finite density change to it. Its
    ! charge-neutral direction preserves each family's native lepton inventory
    ! to roundoff. The caller converts this SAME finite change to all moments.
    ! Error=0 includes an absent/unsupported neutral direction or a physically
    ! blocked extra correction: the existing nonzero primary loss map remains.
    ! Error=2 reports invalid native polynomial/bound arithmetic, with Reason;
    ! a current-owner error propagates. No failed physical test is suppressed.
    TYPE(CollisionReactionsType), INTENT(in) :: Reactions
    TYPE(CollisionRatesType), INTENT(in) :: Rates
    TYPE(CollisionPointType), INTENT(in) :: Point
    REAL(DP), INTENT(in) :: TimeStep,DnuMax,NumberFactor(:),NumberLoss(:)
    REAL(DP), INTENT(in) :: DnuProposal(:),NativeNumberChange(:),ProposalDeparture(:)
    TYPE(CoupledLeptonExchangeWorkType), INTENT(inout) :: Work
    REAL(DP), INTENT(inout) :: PopulationCorrection(:)
    INTEGER, INTENT(out) :: Error
    CHARACTER(*), INTENT(out) :: Reason
    REAL(DP) :: SpeciesMobility(Reactions%nSpecies), NumberConstant, NumberLinear, NumberQuadratic
    REAL(DP) :: Direction(Work%nBins), DensityBefore(Work%nBins), DensityChange(Work%nBins)
    REAL(DP) :: StepSign, MaximumChange, BoundDistance, RootFraction, NextConstraint
    REAL(DP) :: ReactionCurrent, LinearCurrent, QuadraticCurrent, PairPopulation(2), PairVacancy(2)
    REAL(DP) :: PairChange(2), ConstantValue, LinearValue, QuadraticValue
    REAL(DP) :: UpdatedDensity
    INTEGER :: iComponent,iBin,iSpecies,iPartner,iReaction,PairBins(2)
    LOGICAL :: StiffNumberLoss, HaveDirection
    Error=0
    Reason=''
    DO iComponent=1,Work%nComponents
      IF ( Work%PairFirst(iComponent)==0 ) CYCLE
      StiffNumberLoss=.FALSE.
      iBin=Work%BinFirst(iComponent)
      DO WHILE ( iBin/=0 )
        ! Unity is the exact stage-time/collision-time crossover, not an
        ! acceptance tolerance or fitted acceleration parameter.
        IF ( TimeStep*NumberLoss(iBin)>1.0_DP ) StiffNumberLoss=.TRUE.
        iBin=Work%BinNext(iBin)
      END DO
      IF ( .NOT.StiffNumberLoss ) CYCLE
      ! Normalize the moving number integral of the capacity factor so
      ! each supported charge species receives the same native number change.
      SpeciesMobility=0.0_DP
      iBin=Work%BinFirst(iComponent)
      DO WHILE ( iBin/=0 )
        DensityBefore(iBin)=DnuProposal(iBin)+PopulationCorrection(iBin)
        Work%Population(iBin)=MIN(DnuMax,DensityBefore(iBin))
        Work%PopulationDeparture(iBin)=ProposalDeparture(iBin)+PopulationCorrection(iBin)
        IF ( DensityBefore(iBin)<=0.0_DP ) Work%PopulationDeparture(iBin)=-Point%TargetValues(iBin)
        IF ( DensityBefore(iBin)>=DnuMax ) &
          Work%PopulationDeparture(iBin)=DnuMax-Point%TargetValues(iBin)
        Direction(iBin)=0.0_DP
        IF ( DensityBefore(iBin)>0.0_DP.AND.DensityBefore(iBin)<DnuMax ) &
          Direction(iBin)=DensityBefore(iBin)*(DnuMax-DensityBefore(iBin))
        iSpecies=(iBin-1)/Reactions%nEnergy+1
        SpeciesMobility(iSpecies)=SpeciesMobility(iSpecies) &
          +Reactions%NumberWeights(iBin)*NumberFactor(iBin)*Direction(iBin)
        iBin=Work%BinNext(iBin)
      END DO
      HaveDirection=.FALSE.
      iBin=Work%BinFirst(iComponent)
      DO WHILE ( iBin/=0 )
        iSpecies=(iBin-1)/Reactions%nEnergy+1
        iPartner=iSpecies+1
        IF ( MOD(iSpecies,2)==0 ) iPartner=iSpecies-1
        IF ( SpeciesMobility(iSpecies)>0.0_DP.AND.SpeciesMobility(iPartner)>0.0_DP ) THEN
          Direction(iBin)=Direction(iBin)/SpeciesMobility(iSpecies)
        ELSE
          Direction(iBin)=0.0_DP
        END IF
        IF ( Direction(iBin)>0.0_DP ) HaveDirection=.TRUE.
        iBin=Work%BinNext(iBin)
      END DO
      IF ( .NOT.HaveDirection ) CYCLE
      NumberConstant=0.0_DP
      iBin=Work%BinFirst(iComponent)
      DO WHILE ( iBin/=0 )
        NumberConstant=NumberConstant+Reactions%NumberWeights(iBin) &
          *(NativeNumberChange(iBin)+NumberFactor(iBin)*PopulationCorrection(iBin) &
            +TimeStep*Rates%Chi(iBin)*Work%PopulationDeparture(iBin))
        iBin=Work%BinNext(iBin)
      END DO
      iReaction=Work%PairFirst(iComponent)
      DO WHILE ( iReaction/=0 )
        PairBins=Reactions%Bins(:,iReaction)
        CALL ComputeInitialReactionCurrent(.TRUE.,Reactions%PreserveGain(iReaction), &
          Rates%Gain(iReaction),Rates%Loss(iReaction),Point%TargetValues(PairBins), &
          Point%Vacancies(PairBins),Work%Population(PairBins),1.0_DP-Work%Population(PairBins), &
          Work%PopulationDeparture(PairBins),ReactionCurrent,Error)
        IF ( Error/=0 ) THEN
          Reason='Actual pair current failed in total-number moment correction.'
          RETURN
        END IF
        ! Each canonical pair current creates/destroys two neutrinos. All
        ! scattering contributions cancel from component total number exactly.
        NumberConstant=NumberConstant-2.0_DP*TimeStep*ReactionCurrent
        iReaction=Work%PairNext(iReaction)
      END DO
      IF ( NumberConstant==0.0_DP ) CYCLE
      StepSign=1.0_DP
      IF ( NumberConstant>0.0_DP ) StepSign=-1.0_DP
      MaximumChange=HUGE(1.0_DP)
      iBin=Work%BinFirst(iComponent)
      DO WHILE ( iBin/=0 )
        IF ( Direction(iBin)>0.0_DP ) THEN
          BoundDistance=DnuMax-DensityBefore(iBin)
          IF ( StepSign<0.0_DP ) BoundDistance=DensityBefore(iBin)
          ! Divide only if this physical bound is representable. This is
          ! the actual interval value, not an arithmetic-error estimate.
          IF ( BoundDistance/HUGE(1.0_DP)<=Direction(iBin) ) &
            MaximumChange=MIN(MaximumChange,BoundDistance/Direction(iBin))
        END IF
        iBin=Work%BinNext(iBin)
      END DO
      IF ( MaximumChange==HUGE(1.0_DP).OR.MaximumChange==0.0_DP ) CYCLE
      NumberLinear=0.0_DP
      iBin=Work%BinFirst(iComponent)
      DO WHILE ( iBin/=0 )
        DensityChange(iBin)=StepSign*MaximumChange*Direction(iBin)
        NumberLinear=NumberLinear+Reactions%NumberWeights(iBin) &
          *(NumberFactor(iBin)+TimeStep*Rates%Chi(iBin))*DensityChange(iBin)
        iBin=Work%BinNext(iBin)
      END DO
      NumberQuadratic=0.0_DP
      iReaction=Work%PairFirst(iComponent)
      DO WHILE ( iReaction/=0 )
        PairBins=Reactions%Bins(:,iReaction)
        PairPopulation=Work%Population(PairBins)
        PairVacancy=1.0_DP-PairPopulation
        PairChange=DensityChange(PairBins)
        ! Exact finite bilinear pair-current change on this bounded interval.
        ! Keep Gain/Loss products separate rather than subtracting coefficients.
        LinearCurrent=-(Rates%Gain(iReaction)*PairVacancy(2)+Rates%Loss(iReaction)*PairPopulation(2))*PairChange(1) &
          -(Rates%Gain(iReaction)*PairVacancy(1)+Rates%Loss(iReaction)*PairPopulation(1))*PairChange(2)
        QuadraticCurrent=Rates%Gain(iReaction)*PairChange(1)*PairChange(2) &
          -Rates%Loss(iReaction)*PairChange(1)*PairChange(2)
        NumberLinear=NumberLinear-2.0_DP*TimeStep*LinearCurrent
        NumberQuadratic=NumberQuadratic-2.0_DP*TimeStep*QuadraticCurrent
        iReaction=Work%PairNext(iReaction)
      END DO
      ConstantValue=StepSign*NumberConstant
      LinearValue=StepSign*NumberLinear
      QuadraticValue=StepSign*NumberQuadratic
      Error=2
      Reason='Invalid bounded total-number moment polynomial.'
      IF ( .NOT.ALL(IEEE_IS_FINITE([ConstantValue,LinearValue,QuadraticValue])) ) RETURN
      IF ( ConstantValue>0.0_DP.OR.LinearValue<=0.0_DP ) RETURN
      NextConstraint=ConstantValue+LinearValue+QuadraticValue
      RootFraction=1.0_DP
      IF ( NextConstraint>0.0_DP ) THEN
        CALL SolveMonotoneChargeQuadratic(ConstantValue,LinearValue,QuadraticValue,RootFraction,Error)
        IF ( Error/=0 ) THEN
          Reason='Total-number quadratic failed its bounded physical interval.'
          RETURN
        END IF
      END IF
      iBin=Work%BinFirst(iComponent)
      DO WHILE ( iBin/=0 )
        DensityChange(iBin)=RootFraction*DensityChange(iBin)
        ! Store a physical bound exactly when the bounded polynomial selects
        ! it; keep independent finite changes in every interior bin.
        IF ( Direction(iBin)>0.0_DP ) THEN
          UpdatedDensity=DensityBefore(iBin)+DensityChange(iBin)
          IF ( UpdatedDensity<=0.0_DP ) DensityChange(iBin)=-DensityBefore(iBin)
          IF ( UpdatedDensity>=DnuMax ) DensityChange(iBin)=DnuMax-DensityBefore(iBin)
        END IF
        PopulationCorrection(iBin)=PopulationCorrection(iBin)+DensityChange(iBin)
        iBin=Work%BinNext(iBin)
      END DO
      Error=0
    END DO
    Reason=''
  END SUBROUTINE CorrectCoupledNumberMoment

  SUBROUTINE CorrectCoupledLeptonExchange &
    ( Reactions, Rates, Point, TimeStep, DnuMax, NumberFactor, NumberResidual, &
      DnuProposal, NativeNumberChange, ProposalDeparture, Work, PopulationCorrection, FamilyChange, Error, Reason, &
      MuonResponse_Option, MuonChange_Option )
    ! Apply the frozen shared charge correction to the entire spectral point.
    ! Reactions/Rates/Point are immutable current values. NumberFactor(nBins) is
    ! 1+Beta.(proposal flux/proposal density), positive. NumberResidual is the
    ! current actual native radiation residual. DnuProposal is BEFORE limiting;
    ! NativeNumberChange is its independent finite increment. ProposalDeparture
    ! is its BEFORE-limiting finite Dnu-F0, dimensionless in the same bin order.
    ! TimeStep/rates
    ! use native units. Outputs PopulationCorrection(nBins) and FamilyChange(3)
    ! are finite primitive-density and integrated radiation-family increments.
    ! Matter receives the opposite FamilyChange; tau/no-source rows are zero.
    ! Work is preallocated private storage for exactly this Reactions topology.
    ! No inputs alias outputs. Error propagates canonical current/path status;
    ! 2 identifies invalid interval/root arithmetic, with a specific Reason.
    ! Original shared currents are reevaluated at the selected populations.
    ! Actual final roundoff conservation remains the full solver's acceptance,
    ! not an invented local tolerance on this algebraic correction.
    TYPE(CollisionReactionsType), INTENT(in) :: Reactions
    TYPE(CollisionRatesType), INTENT(in) :: Rates
    TYPE(CollisionPointType), INTENT(in) :: Point
    REAL(DP), INTENT(in) :: TimeStep, DnuMax, NumberFactor(:), NumberResidual(:)
    REAL(DP), INTENT(in) :: DnuProposal(:), NativeNumberChange(:), ProposalDeparture(:)
    TYPE(CoupledLeptonExchangeWorkType), INTENT(inout) :: Work
    REAL(DP), INTENT(out) :: PopulationCorrection(:), FamilyChange(3)
    INTEGER, INTENT(out) :: Error
    CHARACTER(*), INTENT(out) :: Reason
    ! sec:coupledmaterialresponse: optional frozen dimensionless responses,
    ! EmAb then shared LFE/LFC/IMD, and current independent matter muon loss.
    ! Both occur together; zero response preserves the existing path. With
    ! response, FamilyChange is a modeled proposal ONLY; physical source and
    ! final acceptance remain owned by EvaluateConservedResidual. Unsupported
    ! disconnected muon topology returns Error=2, never a hidden alternative.
    REAL(DP), OPTIONAL, INTENT(in) :: MuonResponse_Option(2),MuonChange_Option
    REAL(DP) :: MuonResponse(2),MuonChange,MuonDifferenceStep
    REAL(DP) :: FlavorSourceWeight,MuonSourceWeight,MuonChargeFactor,MuonSourceReference,MuonSourceNext
    REAL(DP) :: MuonProposalChange,MuonCorrection,TotalMuonResponse
    REAL(DP) :: ComponentSource(3), ConstraintDefect(3), ChargeParameter(3)
    REAL(DP) :: ComponentResidual,ComponentPopulationMeasure,PopulationFraction
    REAL(DP) :: InverseSlope, FlavorBound, ExchangeLower, ExchangeUpper, BoundTerm, FamilyMagnitude
    REAL(DP) :: Lambda(2), LambdaSlope(2), ReferenceLambda(2)
    REAL(DP) :: PopulationReference(Work%nBins), PopulationNext(Work%nBins), PopulationDelta(Work%nBins)
    REAL(DP) :: CurrentExchange, CurrentValue, NextCurrent, ExchangeDirection, CrossingExchange
    REAL(DP) :: LinearCurrent, QuadraticCurrent, NextConstraint, UnboundedNext
    REAL(DP) :: UnboundedReference, RootFraction
    REAL(DP) :: NextExchange, ExchangeWidth, ConstantValue, LinearValue, QuadraticValue
    REAL(DP) :: SelectedExchange, BeforeValue
    INTEGER :: iComponent, iBin, iFamily, iLocal, iReaction, nCrossings, Piece
    LOGICAL :: HasFlavor, FoundRoot

    Error = 1
    Reason = 'Coupled lepton correction requires matching structural workspace.'
    MuonResponse=0.0_DP
    MuonChange=0.0_DP
    IF(PRESENT(MuonResponse_Option).NEQV.PRESENT(MuonChange_Option))RETURN
    IF(PRESENT(MuonResponse_Option))THEN
      IF(ANY(MuonResponse_Option<0.0_DP).OR..NOT.ALL(IEEE_IS_FINITE(MuonResponse_Option)))RETURN
      MuonResponse=MuonResponse_Option
      MuonChange=MuonChange_Option
    END IF
    TotalMuonResponse=SUM(MuonResponse)
    ! sec:coupledresponsesource: bounded source weights for the same model.
    ! Compute both quotients, rather than losing a small weight in 1-weight.
    MuonChargeFactor=1.0_DP+MuonResponse(1)
    FlavorSourceWeight=MuonChargeFactor/(1.0_DP+TotalMuonResponse)
    MuonSourceWeight=MuonResponse(2)/(1.0_DP+TotalMuonResponse)
    IF ( Work%nBins /= Reactions%nEnergy*Reactions%nSpecies ) RETURN
    PopulationCorrection = 0.0_DP
    FamilyChange = 0.0_DP
    DO iComponent = 1, Work%nComponents
      Work%FamilyCount = 0
      iBin = Work%BinFirst(iComponent)
      DO WHILE ( iBin /= 0 )
        iFamily = Work%Family(iBin)
        Work%FamilyCount(iFamily) = Work%FamilyCount(iFamily)+1
        Work%FamilyBin(Work%FamilyCount(iFamily),iFamily) = iBin
        Work%Population(iBin) = MIN(DnuMax,DnuProposal(iBin))
        Work%PopulationDeparture(iBin) = ProposalDeparture(iBin)
        IF ( DnuProposal(iBin) >= DnuMax ) &
          Work%PopulationDeparture(iBin) = DnuMax-Point%TargetValues(iBin)
        IF ( DnuProposal(iBin) == 0.0_DP ) Work%PopulationDeparture(iBin) = -Point%TargetValues(iBin)
        iBin = Work%BinNext(iBin)
      END DO
      IF(ANY(MuonResponse>0.0_DP).AND.Work%FamilyCount(2)>0)THEN
        Error=2
        Reason='Material response requires a complete muon family in one reaction component.'
        IF(Work%FamilyCount(2)/=2*Reactions%nEnergy)RETURN
      END IF
      CALL SharedSources(iComponent,ComponentSource)
      IF ( Error /= 0 ) RETURN
      ConstraintDefect = -TimeStep*ComponentSource
      ComponentResidual=0.0_DP
      ComponentPopulationMeasure=0.0_DP
      iBin = Work%BinFirst(iComponent)
      DO WHILE ( iBin /= 0 )
        iFamily = Work%Family(iBin)
        ConstraintDefect(iFamily) = ConstraintDefect(iFamily) &
          +Work%ChargeSign(iBin)*Reactions%NumberWeights(iBin)*NativeNumberChange(iBin)
        ComponentResidual=ComponentResidual+Reactions%NumberWeights(iBin)*ABS(NumberResidual(iBin))
        ComponentPopulationMeasure=ComponentPopulationMeasure &
          +Reactions%NumberWeights(iBin)*NumberFactor(iBin)*Work%Population(iBin)
        iBin = Work%BinNext(iBin)
      END DO
      IF ( ALL(ConstraintDefect == 0.0_DP).AND..NOT.ANY(MuonResponse>0.0_DP) ) THEN
        FamilyChange = FamilyChange+TimeStep*ComponentSource
        CYCLE
      END IF
      ComponentResidual=MAX(ComponentResidual,MAXVAL(ABS(ConstraintDefect)))
      ! sec:couplednative: retain the current Fermi mobility. The residual
      ! contribution follows the positive proposal's number fractions, so
      ! it does not add a population-independent direction in spectral tails.
      ! Physical birth is already in DnuProposal. Zero weights are constant
      ! charge contributions; there is no occupation floor or inner solve.
      iBin = Work%BinFirst(iComponent)
      DO WHILE ( iBin /= 0 )
        PopulationFraction=0.0_DP
        IF(ComponentPopulationMeasure>0.0_DP)PopulationFraction= &
          Reactions%NumberWeights(iBin)*NumberFactor(iBin)*Work%Population(iBin)/ComponentPopulationMeasure
        Work%DirectionWeight(iBin)=Reactions%NumberWeights(iBin)*NumberFactor(iBin) &
          *Point%Occupations(iBin)*(1.0_DP-Point%Occupations(iBin))+ComponentResidual*PopulationFraction
        Work%Direction(iBin) = Work%ChargeSign(iBin) &
          *(Work%DirectionWeight(iBin)/Reactions%NumberWeights(iBin))/NumberFactor(iBin)
        iBin = Work%BinNext(iBin)
      END DO
      DO iFamily = 1, nFamilies
        iLocal = Work%FamilyCount(iFamily)
        IF ( iLocal == 0 ) CYCLE
        ASSOCIATE ( Bins => Work%FamilyBin(:iLocal,iFamily) )
          IF(iFamily==2.AND.MuonResponse(1)>0.0_DP)THEN
            CALL BuildLeptonChargePath_OrderV(iLocal,Work%ChargeSign(Bins),Reactions%NumberWeights(Bins), &
              NumberFactor(Bins),DnuProposal(Bins),NativeNumberChange(Bins),Rates%Chi(Bins),Point%TargetValues(Bins), &
              Work%DirectionWeight(Bins),TimeStep,DnuMax,Work%Crossing(:2*iLocal+1,iFamily), &
              Work%ChargeValue(:2*iLocal+1,iFamily),Work%ChargeSlope(:2*iLocal+2,iFamily), &
              Work%CrossingBin(:2*iLocal+1,iFamily),Work%CrossingAtCap(:2*iLocal+1,iFamily),Error, &
              Departure_Option=ProposalDeparture(Bins), &
              MaterialResponse_Option=MuonResponse(1),MaterialChange_Option=MuonChange)
          ELSE
            CALL BuildLeptonChargePath_OrderV(iLocal,Work%ChargeSign(Bins),Reactions%NumberWeights(Bins), &
              NumberFactor(Bins),DnuProposal(Bins),NativeNumberChange(Bins),Rates%Chi(Bins),Point%TargetValues(Bins), &
              Work%DirectionWeight(Bins),TimeStep,DnuMax,Work%Crossing(:2*iLocal+1,iFamily), &
              Work%ChargeValue(:2*iLocal+1,iFamily),Work%ChargeSlope(:2*iLocal+2,iFamily), &
              Work%CrossingBin(:2*iLocal+1,iFamily),Work%CrossingAtCap(:2*iLocal+1,iFamily),Error, &
              Departure_Option=ProposalDeparture(Bins))
          END IF
        END ASSOCIATE
        IF ( Error /= 0 ) THEN
          WRITE(Reason,'(A,I0,A,I0)') 'Charge-path construction failed in component ',iComponent,', family ',iFamily
          RETURN
        END IF
      END DO
      HasFlavor = .FALSE.
      FlavorBound = 0.0_DP
      iReaction = Work%LeptonSourceFirst(iComponent)
      DO WHILE ( iReaction /= 0 )
        IF ( Reactions%FamilySourceFactor(1,iReaction) /= 0 .AND. Reactions%FamilySourceFactor(2,iReaction) /= 0 ) THEN
          HasFlavor = .TRUE.
          ! Only a search bound is saturated at HUGE: it then covers every
          ! representable exchange. Actual rates/currents are never floored,
          ! capped or replaced. Avoid overflow before taking that bound.
          BoundTerm = MAX(Rates%Gain(iReaction),Rates%Loss(iReaction))
          IF ( TimeStep > 1.0_DP ) THEN
            IF ( BoundTerm > HUGE(1.0_DP)/TimeStep ) THEN
              FlavorBound = HUGE(1.0_DP)
              EXIT
            END IF
          END IF
          BoundTerm = TimeStep*BoundTerm
          FamilyMagnitude = ABS(REAL(Reactions%FamilySourceFactor(1,iReaction),DP))
          IF ( BoundTerm > HUGE(1.0_DP)/FamilyMagnitude ) THEN
            FlavorBound = HUGE(1.0_DP)
            EXIT
          END IF
          BoundTerm = FamilyMagnitude*BoundTerm
          IF ( BoundTerm > HUGE(1.0_DP)-FlavorBound ) THEN
            FlavorBound = HUGE(1.0_DP)
            EXIT
          END IF
          FlavorBound = FlavorBound+BoundTerm
        END IF
        iReaction = Work%LeptonSourceNext(iReaction)
      END DO
      ChargeParameter = 0.0_DP
      IF ( HasFlavor ) THEN
        ExchangeLower = -FlavorBound
        ExchangeUpper = FlavorBound
        IF(MuonResponse(2)>0.0_DP)THEN
          ! Modeled exchange includes the finite material response, so the
          ! microscopic-current bound alone is not its search interval.
          ExchangeLower=-HUGE(1.0_DP)
          ExchangeUpper=HUGE(1.0_DP)
        END IF
        Error = 2
        Reason = 'Nonrepresentable shared flavor-current interval.'
        IF ( .NOT.IEEE_IS_FINITE(ExchangeLower) .OR. .NOT.IEEE_IS_FINITE(ExchangeUpper) ) RETURN
        DO iFamily = 1, 2
          nCrossings = 2*Work%FamilyCount(iFamily)+1
          IF ( Work%FamilyCount(iFamily) == 0 ) RETURN
          IF ( Work%ChargeSlope(1,iFamily) == 0.0_DP ) THEN
            IF ( iFamily == 1 ) ExchangeLower = MAX(ExchangeLower,Work%ChargeValue(1,iFamily))
            IF ( iFamily == 2 ) ExchangeUpper = MIN(ExchangeUpper,-MuonChargeFactor*Work%ChargeValue(1,iFamily))
          END IF
          IF ( Work%ChargeSlope(nCrossings+1,iFamily) == 0.0_DP ) THEN
            IF ( iFamily == 1 ) ExchangeUpper = MIN(ExchangeUpper,Work%ChargeValue(nCrossings,iFamily))
            IF ( iFamily == 2 ) ExchangeLower = MAX(ExchangeLower,-MuonChargeFactor*Work%ChargeValue(nCrossings,iFamily))
          END IF
        END DO
        Reason = 'Empty feasible shared flavor-current interval.'
        IF ( ExchangeLower > ExchangeUpper ) RETURN
        CurrentExchange = MAX(ExchangeLower,MIN(0.0_DP,ExchangeUpper))
        CALL InvertFlavorPaths(CurrentExchange)
        IF ( Error /= 0 ) RETURN
        IF(MuonResponse(2)>0.0_DP)THEN
          CALL FlavorPopulations(Lambda,PopulationReference,MuonSource_Option=MuonSourceReference)
        ELSE
          CALL FlavorPopulations(Lambda,PopulationReference)
        END IF
        CALL FlavorCurrent(PopulationReference,Lambda,CurrentValue)
        IF ( Error /= 0 ) RETURN
        IF(MuonResponse(2)>0.0_DP)THEN
          ConstantValue=CurrentExchange-FlavorSourceWeight*TimeStep*CurrentValue &
            -MuonSourceWeight*(MuonSourceReference-MuonChange)
        ELSE
          ConstantValue=CurrentExchange-TimeStep*CurrentValue
        END IF
        FoundRoot = ConstantValue == 0.0_DP
        IF ( FoundRoot ) ChargeParameter(1:2) = Lambda
        ExchangeDirection = 1.0_DP
        IF ( ConstantValue > 0.0_DP ) ExchangeDirection = -1.0_DP
        DO WHILE ( .NOT.FoundRoot )
          CALL InvertFlavorPaths(CurrentExchange,ExchangeDirection > 0.0_DP)
          IF ( Error /= 0 ) RETURN
          ReferenceLambda = Lambda
          NextExchange = ExchangeUpper
          IF ( ExchangeDirection < 0.0_DP ) NextExchange = ExchangeLower
          ! Finite sorted population-boundary scan; this is not a table
          ! locator or an iterative nonlinear root search.
          DO iFamily = 1, 2
            DO iLocal = 1, 2*Work%FamilyCount(iFamily)+1
              CrossingExchange = Work%ChargeValue(iLocal,iFamily)
              IF ( iFamily == 2 ) CrossingExchange = -MuonChargeFactor*CrossingExchange
              IF ( ExchangeDirection > 0.0_DP ) THEN
                IF ( CrossingExchange > CurrentExchange ) NextExchange = MIN(NextExchange,CrossingExchange)
              ELSE
                IF ( CrossingExchange < CurrentExchange ) NextExchange = MAX(NextExchange,CrossingExchange)
              END IF
            END DO
          END DO
          Error = 2
          Reason = 'No distinct interval in shared flavor constraint.'
          IF ( NextExchange == CurrentExchange ) RETURN
          CALL InvertFlavorPaths(NextExchange,ExchangeDirection > 0.0_DP)
          IF ( Error /= 0 ) RETURN
          IF(MuonResponse(2)>0.0_DP)THEN
            CALL FlavorPopulations(Lambda,PopulationNext,MuonSource_Option=MuonSourceNext)
          ELSE
            CALL FlavorPopulations(Lambda,PopulationNext)
          END IF
          PopulationDelta = 0.0_DP
          DO iFamily = 1, 2
            DO iLocal = 1, Work%FamilyCount(iFamily)
              iBin = Work%FamilyBin(iLocal,iFamily)
              UnboundedReference = DnuProposal(iBin)+Work%Direction(iBin)*ReferenceLambda(iFamily)
              UnboundedNext = DnuProposal(iBin)+Work%Direction(iBin)*Lambda(iFamily)
              PopulationDelta(iBin) = PopulationNext(iBin)-PopulationReference(iBin)
              IF ( UnboundedReference >= 0.0_DP .AND. UnboundedReference <= DnuMax &
                .AND. UnboundedNext >= 0.0_DP .AND. UnboundedNext <= DnuMax ) &
                PopulationDelta(iBin) = Work%Direction(iBin)*(Lambda(iFamily)-ReferenceLambda(iFamily))
            END DO
          END DO
          CALL FlavorCurrent(PopulationNext,Lambda,NextCurrent)
          IF ( Error /= 0 ) RETURN
          CALL FlavorFinitePolynomial(PopulationReference,PopulationDelta,LinearCurrent,QuadraticCurrent)
          ExchangeWidth = NextExchange-CurrentExchange
          MuonDifferenceStep=0.0_DP
          IF(MuonResponse(2)>0.0_DP)THEN
            DO iLocal=1,Work%FamilyCount(2)
              iBin=Work%FamilyBin(iLocal,2)
              UnboundedReference=DnuProposal(iBin)+Work%Direction(iBin)*ReferenceLambda(2)
              UnboundedNext=DnuProposal(iBin)+Work%Direction(iBin)*Lambda(2)
              BeforeValue=MAX(0.0_DP,UnboundedNext)-MAX(0.0_DP,UnboundedReference)
              IF(UnboundedReference>=0.0_DP.AND.UnboundedNext>=0.0_DP) &
                BeforeValue=Work%Direction(iBin)*(Lambda(2)-ReferenceLambda(2))
              MuonDifferenceStep=MuonDifferenceStep &
                +Work%ChargeSign(iBin)*Reactions%NumberWeights(iBin)*NumberFactor(iBin)*BeforeValue
            END DO
          END IF
          IF(MuonResponse(2)>0.0_DP)THEN
            ! sec:coupledresponsesource: use the actual frozen EmAb/flavor
            ! sources for the constant. Only the finite native change enters
            ! LinearValue; its terms have one monotone sign on this interval.
            ConstantValue=ExchangeDirection*(CurrentExchange-FlavorSourceWeight*TimeStep*CurrentValue &
              -MuonSourceWeight*(MuonSourceReference-MuonChange))
            LinearValue=ExchangeDirection*FlavorSourceWeight*(ExchangeWidth-TimeStep*LinearCurrent) &
              -ExchangeDirection*(FlavorSourceWeight*MuonResponse(2))*MuonDifferenceStep
            QuadraticValue=-ExchangeDirection*FlavorSourceWeight*TimeStep*QuadraticCurrent
            NextConstraint=ExchangeDirection*(NextExchange-FlavorSourceWeight*TimeStep*NextCurrent &
              -MuonSourceWeight*(MuonSourceNext-MuonChange))
          ELSE
            ConstantValue=ExchangeDirection*(CurrentExchange-TimeStep*CurrentValue)
            LinearValue=ExchangeDirection*(ExchangeWidth-TimeStep*LinearCurrent)
            QuadraticValue=-ExchangeDirection*TimeStep*QuadraticCurrent
            NextConstraint=ExchangeDirection*(NextExchange-TimeStep*NextCurrent)
          END IF
          Error = 2
          Reason = 'Invalid local shared flavor polynomial.'
          IF ( .NOT.ALL(IEEE_IS_FINITE([ConstantValue,LinearValue,QuadraticValue,NextConstraint])) ) RETURN
          IF ( ConstantValue > 0.0_DP .OR. LinearValue <= 0.0_DP ) RETURN
          IF ( NextConstraint >= 0.0_DP ) THEN
            IF ( NextConstraint == 0.0_DP ) THEN
              RootFraction = 1.0_DP
            ELSE
              CALL SolveMonotoneChargeQuadratic(ConstantValue,LinearValue,QuadraticValue,RootFraction,Error)
              IF ( Error /= 0 ) THEN
                Reason = 'Local shared flavor quadratic failed its unit-interval contract.'
                RETURN
              END IF
            END IF
            SelectedExchange = CurrentExchange+RootFraction*ExchangeWidth
            CALL InvertFlavorPaths(SelectedExchange)
            IF ( Error /= 0 ) RETURN
            ChargeParameter(1:2) = Lambda
            FoundRoot = .TRUE.
          ELSE
            IF ( NextExchange == ExchangeLower .OR. NextExchange == ExchangeUpper ) EXIT
            CurrentExchange = NextExchange
            PopulationReference = PopulationNext
            CurrentValue = NextCurrent
            IF(MuonResponse(2)>0.0_DP) MuonSourceReference=MuonSourceNext
          END IF
        END DO
        Error = 2
        Reason = 'Shared flavor constraint has no bracketed polynomial root.'
        IF ( .NOT.FoundRoot ) RETURN
      END IF
      DO iFamily = 1, nFamilies
        nCrossings = 2*Work%FamilyCount(iFamily)+1
        IF ( Work%FamilyCount(iFamily) == 0 ) CYCLE
        IF ( .NOT.HasFlavor .OR. iFamily == 3 ) THEN
          CALL InvertLeptonChargePath_OrderV(nCrossings,Work%Crossing(:nCrossings,iFamily), &
            Work%ChargeValue(:nCrossings,iFamily),Work%ChargeSlope(:nCrossings+1,iFamily),0.0_DP, &
            ChargeParameter(iFamily),InverseSlope,Piece,Error)
          IF ( Error /= 0 ) THEN
            Reason = 'Neutral/charged-current family constraint cannot be inverted.'
            RETURN
          END IF
        END IF
        DO iLocal = 1, Work%FamilyCount(iFamily)
          iBin = Work%FamilyBin(iLocal,iFamily)
          PopulationCorrection(iBin) = Work%Direction(iBin)*ChargeParameter(iFamily)
          BeforeValue = DnuProposal(iBin)+PopulationCorrection(iBin)
          IF ( BeforeValue < 0.0_DP ) THEN
            PopulationCorrection(iBin) = -DnuProposal(iBin)
            BeforeValue = 0.0_DP
          END IF
          Work%Population(iBin) = MIN(DnuMax,BeforeValue)
          Work%PopulationDeparture(iBin) = ProposalDeparture(iBin)+PopulationCorrection(iBin)
          IF ( BeforeValue >= DnuMax ) Work%PopulationDeparture(iBin) = DnuMax-Point%TargetValues(iBin)
          IF ( BeforeValue == 0.0_DP ) Work%PopulationDeparture(iBin) = -Point%TargetValues(iBin)
        END DO
      END DO
      CALL SharedSources(iComponent,ComponentSource)
      IF ( Error /= 0 ) RETURN
      IF(TotalMuonResponse>0.0_DP.AND.Work%FamilyCount(2)>0)THEN
        ! Keep the model's small exchange independent of the native radiation
        ! contraction. Evaluate the finite response from the actual frozen
        ! source defect; never give numerical radiation limiting to matter.
        MuonCorrection=(TimeStep*ComponentSource(2)-MuonChange)/(1.0_DP+TotalMuonResponse)
        ! sec:coupledresponsesource: add the independently computed finite
        ! MuonCorrection directly. A weighted quotient can lose a correction
        ! that advances MuonChange in ordinary  addition.
        MuonProposalChange=MuonChange+MuonCorrection
        FamilyChange(1)=FamilyChange(1)+TimeStep*ComponentSource(1)+MuonResponse(2)*MuonCorrection
        FamilyChange(2)=FamilyChange(2)+MuonProposalChange
        FamilyChange(3)=FamilyChange(3)+TimeStep*ComponentSource(3)
      ELSE
        FamilyChange = FamilyChange+TimeStep*ComponentSource
      END IF
    END DO
    Error = 0
    Reason = ''

  CONTAINS

    SUBROUTINE SharedSources(ComponentNumber, FamilySource)
      ! Design sec:netexchangegrouping. Sum only this reaction-connected
      ! component using the SAME current and shared-target arithmetic owners
      ! as ComputeCollisionSources. Existing immutable component lists
      ! select bins/reactions; no second traversal, opacity query or EOS call.
      ! FamilySource(3) is electron/muon/tau number per baryon/native time.
      ! Work%Population and Work%PopulationDeparture are the current bounded
      ! rate state; Point supplies the shared limited equilibrium. Disjoint
      ! local physical coefficient sums are discarded on return. Error and
      ! Reason propagate the canonical current failure to the parent caller.
      INTEGER, INTENT(in) :: ComponentNumber
      REAL(DP), INTENT(out) :: FamilySource(3)
      INTEGER :: Bin,Reaction,FirstBin,SecondBin
      REAL(DP) :: ReactionValue,Departures(2),SourceCorrections(3)
      LOGICAL :: GroupTargetSources
      REAL(DP) :: TargetCoefficients(3,Work%nBins),CoefficientCorrections(3,Work%nBins)
      FamilySource=0.0_DP
      SourceCorrections=0.0_DP
      GroupTargetSources=.FALSE.
      IF(SIZE(Reactions%Process)>0)GroupTargetSources=Reactions%Process(SIZE(Reactions%Process))==iProcess_IMD
      IF(GroupTargetSources)THEN
        TargetCoefficients=0.0_DP
        CoefficientCorrections=0.0_DP
      END IF
      Error=0
      DO Bin=1,Work%nBins
        IF(Work%Component(Bin)/=ComponentNumber)CYCLE
        IF(GroupTargetSources)THEN
          CALL AccumulateEmissionFamilySource(Bin,Work%Family(Bin), &
            Work%ChargeSign(Bin)*Reactions%NumberWeights(Bin),Rates%Chi(Bin), &
            Point%TargetValues(Bin),Work%Population(Bin),Work%PopulationDeparture(Bin), &
            TargetCoefficients,CoefficientCorrections,FamilySource,SourceCorrections)
        ELSE
          FamilySource(Work%Family(Bin))=FamilySource(Work%Family(Bin)) &
            +PRODUCT([-Work%ChargeSign(Bin)*Reactions%NumberWeights(Bin),Rates%Chi(Bin),Work%PopulationDeparture(Bin)])
        END IF
      END DO
      Reaction=Work%LeptonSourceFirst(ComponentNumber)
      DO WHILE(Reaction/=0)
        IF(ANY(Reactions%FamilySourceFactor(:,Reaction)/=0))THEN
          FirstBin=Reactions%Bins(1,Reaction)
          SecondBin=Reactions%Bins(2,Reaction)
          Departures=Work%PopulationDeparture([FirstBin,SecondBin])
          CALL ComputeInitialReactionCurrent(Reactions%IsPair(Reaction),Reactions%PreserveGain(Reaction), &
            Rates%Gain(Reaction),Rates%Loss(Reaction),Point%TargetValues([FirstBin,SecondBin]), &
            Point%Vacancies([FirstBin,SecondBin]),Work%Population([FirstBin,SecondBin]), &
            1.0_DP-Work%Population([FirstBin,SecondBin]),Departures,ReactionValue,Error)
          IF(Error/=0)THEN
            WRITE(Reason,'(A,I0)') 'Canonical family current failed for reaction ',Reaction
            RETURN
          END IF
          IF(GroupTargetSources)THEN
            CALL AccumulateReactionFamilySource(Reactions,Reaction,Rates%Loss(Reaction), &
              Point%TargetValues([FirstBin,SecondBin]),Point%Vacancies([FirstBin,SecondBin]), &
              Work%Population([FirstBin,SecondBin]),1.0_DP-Work%Population([FirstBin,SecondBin]),ReactionValue, &
              TargetCoefficients,CoefficientCorrections,FamilySource,SourceCorrections,Rates%PreserveIMDProduction)
          ELSE
            FamilySource=FamilySource+REAL(Reactions%FamilySourceFactor(:,Reaction),DP)*ReactionValue
          END IF
        END IF
        Reaction=Work%LeptonSourceNext(Reaction)
      END DO
      IF(GroupTargetSources)THEN
        CALL FinalizeFamilySource(Point%TargetValues,TargetCoefficients,CoefficientCorrections, &
          FamilySource,SourceCorrections)
      END IF
    END SUBROUTINE SharedSources

    SUBROUTINE InvertFlavorPaths(Exchange,IncreasingExchange_Option)
      ! Electron charge rises and muon charge falls with the shared exchange.
      ! Branch-side selection therefore differs at an exact population bound.
      REAL(DP), INTENT(in) :: Exchange
      LOGICAL, OPTIONAL, INTENT(in) :: IncreasingExchange_Option
      LOGICAL :: IncreasingExchange,IncreasingCharge
      INTEGER :: FamilyNumber, CountCrossings, LocalPiece
      REAL(DP) :: RequestedCharge, ChargeDerivative
      IncreasingExchange = .TRUE.
      IF ( PRESENT(IncreasingExchange_Option) ) IncreasingExchange = IncreasingExchange_Option
      DO FamilyNumber = 1, 2
        IncreasingCharge = IncreasingExchange
        IF ( FamilyNumber == 2 ) IncreasingCharge = .NOT.IncreasingCharge
        CountCrossings = 2*Work%FamilyCount(FamilyNumber)+1
        RequestedCharge = Exchange
        IF ( FamilyNumber == 2 ) RequestedCharge = -Exchange/MuonChargeFactor
        CALL InvertLeptonChargePath_OrderV(CountCrossings,Work%Crossing(:CountCrossings,FamilyNumber), &
          Work%ChargeValue(:CountCrossings,FamilyNumber),Work%ChargeSlope(:CountCrossings+1,FamilyNumber), &
          RequestedCharge,Lambda(FamilyNumber),ChargeDerivative,LocalPiece,Error, &
          Increasing_Option=IncreasingCharge)
        IF ( Error /= 0 ) THEN
          Reason = 'Shared flavor charge lies outside its family path.'
          RETURN
        END IF
        LambdaSlope(FamilyNumber) = ChargeDerivative
        IF ( FamilyNumber == 2 ) LambdaSlope(FamilyNumber) = -ChargeDerivative/MuonChargeFactor
      END DO
    END SUBROUTINE InvertFlavorPaths

    SUBROUTINE FlavorPopulations(Parameters,PopulationValues,MuonSource_Option)
      ! Bounded rate populations at fixed family parameters. Only this
      ! component's electron/muon bins are used by FlavorCurrent.
      REAL(DP), INTENT(in) :: Parameters(2)
      REAL(DP), INTENT(out) :: PopulationValues(Work%nBins)
      ! Optional stage-integrated muon EmAb source in family-charge units.
      ! sec:coupledresponsesource: reuse this population walk and independent
      ! ProposalDeparture; no source/opacity refresh, alias or parent mutation.
      REAL(DP), OPTIONAL, INTENT(out) :: MuonSource_Option
      REAL(DP) :: UnboundedPopulation,PopulationDeparture
      INTEGER :: FamilyNumber,LocalBin,Bin
      IF(PRESENT(MuonSource_Option)) MuonSource_Option=0.0_DP
      PopulationValues = 0.0_DP
      DO FamilyNumber = 1, 2
        DO LocalBin = 1, Work%FamilyCount(FamilyNumber)
          Bin = Work%FamilyBin(LocalBin,FamilyNumber)
          UnboundedPopulation=DnuProposal(Bin)+Work%Direction(Bin)*Parameters(FamilyNumber)
          PopulationValues(Bin)=MIN(DnuMax,MAX(0.0_DP,UnboundedPopulation))
          IF(PRESENT(MuonSource_Option).AND.FamilyNumber==2)THEN
            PopulationDeparture=PopulationValues(Bin)-Point%TargetValues(Bin)
            IF(UnboundedPopulation>0.0_DP.AND.UnboundedPopulation<DnuMax) &
              PopulationDeparture=ProposalDeparture(Bin)+Work%Direction(Bin)*Parameters(FamilyNumber)
            MuonSource_Option=MuonSource_Option &
              -Work%ChargeSign(Bin)*Reactions%NumberWeights(Bin)*Rates%Chi(Bin)*PopulationDeparture
          END IF
        END DO
      END DO
      IF(PRESENT(MuonSource_Option)) MuonSource_Option=TimeStep*MuonSource_Option
    END SUBROUTINE FlavorPopulations

    SUBROUTINE FlavorCurrent(PopulationValues,Parameters,ExchangeValue)
      ! Same existing current owner as the full RHS; preserve actual tiny
      ! populations. No coefficient refresh. Parent Error/Reason propagate.
      REAL(DP), INTENT(in) :: PopulationValues(Work%nBins),Parameters(2)
      REAL(DP), INTENT(out) :: ExchangeValue
      INTEGER :: Reaction,Bins(2),iPair,Bin
      REAL(DP) :: ReactionValue,Departures(2),UnboundedPopulation
      ExchangeValue = 0.0_DP
      Error = 0
      Reaction = Work%FlavorFirst(iComponent)
      DO WHILE ( Reaction /= 0 )
        Bins = Reactions%Bins(:,Reaction)
        Departures = PopulationValues(Bins)-Point%TargetValues(Bins)
        DO iPair = 1, 2
          Bin = Bins(iPair)
          UnboundedPopulation = DnuProposal(Bin)+Work%Direction(Bin)*Parameters(Work%Family(Bin))
          IF ( UnboundedPopulation > 0.0_DP .AND. UnboundedPopulation < DnuMax ) &
            Departures(iPair) = ProposalDeparture(Bin)+Work%Direction(Bin)*Parameters(Work%Family(Bin))
        END DO
        CALL ComputeInitialReactionCurrent(Reactions%IsPair(Reaction),Reactions%PreserveGain(Reaction), &
          Rates%Gain(Reaction),Rates%Loss(Reaction),Point%TargetValues(Bins),Point%Vacancies(Bins), &
          PopulationValues(Bins),1.0_DP-PopulationValues(Bins),Departures,ReactionValue,Error)
        IF ( Error /= 0 ) THEN
          Reason = 'Actual shared flavor current failed.'
          RETURN
        END IF
        ExchangeValue = ExchangeValue+REAL(Reactions%FamilySourceFactor(1,Reaction),DP)*ReactionValue
        Reaction = Work%FlavorNext(Reaction)
      END DO
    END SUBROUTINE FlavorCurrent

    SUBROUTINE FlavorFinitePolynomial(PopulationValues,PopulationChanges,LinearCurrent,QuadraticCurrent)
      ! Current change on one population interval, parameterized by fraction
      ! in [0,1]. The constant is evaluated by FlavorCurrent, not reconstructed
      ! by cancelling full populations. Keep Gain/Loss products separate;
      ! each population/change factor is bounded in magnitude by one.
      ! Inputs are immutable, disjoint. Outputs have reaction-current units.
      REAL(DP), INTENT(in) :: PopulationValues(Work%nBins),PopulationChanges(Work%nBins)
      REAL(DP), INTENT(out) :: LinearCurrent,QuadraticCurrent
      REAL(DP) :: PopulationPair(2),VacancyPair(2),ChangePair(2),Terms(6),FamilyFactor
      INTEGER :: Reaction,Bins(2)
      LinearCurrent = 0.0_DP
      QuadraticCurrent = 0.0_DP
      Reaction = Work%FlavorFirst(iComponent)
      DO WHILE ( Reaction /= 0 )
        Bins = Reactions%Bins(:,Reaction)
        PopulationPair = PopulationValues(Bins)
        VacancyPair = 1.0_DP-PopulationPair
        ChangePair = PopulationChanges(Bins)
        IF ( Reactions%IsPair(Reaction) ) THEN
          Terms(1) = -Rates%Gain(Reaction)*VacancyPair(2)*ChangePair(1)
          Terms(2) = -Rates%Loss(Reaction)*PopulationPair(2)*ChangePair(1)
          Terms(3) = -Rates%Gain(Reaction)*VacancyPair(1)*ChangePair(2)
          Terms(4) = -Rates%Loss(Reaction)*PopulationPair(1)*ChangePair(2)
          Terms(5) = Rates%Gain(Reaction)*ChangePair(1)*ChangePair(2)
          Terms(6) = -Rates%Loss(Reaction)*ChangePair(1)*ChangePair(2)
        ELSE
          Terms(1) = -Rates%Gain(Reaction)*PopulationPair(2)*ChangePair(1)
          Terms(2) = -Rates%Loss(Reaction)*VacancyPair(2)*ChangePair(1)
          Terms(3) = Rates%Gain(Reaction)*VacancyPair(1)*ChangePair(2)
          Terms(4) = Rates%Loss(Reaction)*PopulationPair(1)*ChangePair(2)
          Terms(5) = -Rates%Gain(Reaction)*ChangePair(1)*ChangePair(2)
          Terms(6) = Rates%Loss(Reaction)*ChangePair(1)*ChangePair(2)
        END IF
        FamilyFactor = REAL(Reactions%FamilySourceFactor(1,Reaction),DP)
        LinearCurrent = LinearCurrent+FamilyFactor*SUM(Terms(1:4))
        QuadraticCurrent = QuadraticCurrent+FamilyFactor*SUM(Terms(5:6))
        Reaction = Work%FlavorNext(Reaction)
      END DO
    END SUBROUTINE FlavorFinitePolynomial
  END SUBROUTINE CorrectCoupledLeptonExchange

END MODULE TwoMoment_CoupledLeptonExchangeModule_OrderV
