MODULE TwoMoment_DiscreteCollisionModule_OrderV

  ! Shared  discrete collision values/actions and acceptance owner.
  ! Controlling equations: R,H,Gdirect,increments,eventfinite; sections
  ! processmap,linearbinding,acceptanceexact. Reuse the existing closure and
  ! WeakLib arithmetic; no EOS/opacity/EOS routines queries or nonlinear iteration here.
  ! Radiation moments are dimensionless with orthonormal vector components;
  ! weights carry the supplied native number/energy contraction units.
  ! All procedure input/output/work objects require disjoint ownership.

  USE KindModule, ONLY: DP
  USE LinearAlgebraModule, ONLY: FactorLeastSquaresPivoted,VectorNorm2,LinearFactorBatched,LinearApplyBatched
  USE TwoMoment_CollisionLinearAlgebraModule_OrderV, ONLY: &
    CheckLinearStep
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_CLASS, IEEE_CLASS_TYPE, &
    IEEE_QUIET_NAN, IEEE_SIGNALING_NAN, IEEE_POSITIVE_INF, IEEE_NEGATIVE_INF, OPERATOR(/=)
  USE TwoMoment_ClosureModule, ONLY: ComputeFluxNorm_Scalar,ComputeMinerboPressure_Scalar, &
    ComputeMinerboPressureIncrement_Real
  USE TwoMoment_CollisionTypesModule, ONLY:CollisionPointType, &
    CollisionRatesType, &
    CollisionReactionsType, &
    CollisionResidualType, &
    IncomingRadiationType, &
    CollisionMomentLiftType, &
    CollisionAcceptanceType, &
    CollisionAcceptanceWorkspaceType, &
    CollisionAcceptanceResultType
  USE TwoMoment_CollisionTypesModule, ONLY: nC,iC_EmAb,CollisionProcessIndex
  IMPLICIT NONE
  PRIVATE
  ! Shared stable  primitives for the physical coefficient adapter.

  ! Existing collision Process ordering (InitializeCollisionReactions):
  ! LFE uses WeakLib channels 25/27, LFC 29/31, IMD 33/34 and their reverses.
  INTEGER, PARAMETER :: iProcess_LFE=7, iProcess_LFC=8, iProcess_IMD=9
  ! sec:acceptanceexact prescribes these existing, unchanged bounds on
  ! conserved-increment residuals. The multiplier is the current binary64
  ! roundoff allowance, not a nonlinear Rtol or a newly tuned safety factor;
  ! ConservationAbsoluteFloor is in the existing native residual units.
  REAL(DP), PARAMETER :: ConservationRoundoffFactor = 128.0_DP
  REAL(DP), PARAMETER :: ConservationAbsoluteFloor = 1.0e-300_DP

  PUBLIC :: iProcess_IMD
  PUBLIC :: InitializeCollisionReactions, &
    FinalizeCollisionReactions, &
    AssembleReactionCoefficients, &
    BalanceEmissionCoefficient, &
    IsFiniteCollisionInput, &
    ComputeCollisionSources, &
    ComputeInitialReactionCurrent, &
    ComputeReactionCurrent, &
    AccumulateEmissionFamilySource, &
    AccumulateReactionFamilySource, &
    FinalizeFamilySource, &
    InitializeAcceptanceWork, &
    FinalizeAcceptanceWork, &
    InitializeAcceptance_TwoMoment_OrderV, &
    FinalizeAcceptance_TwoMoment_OrderV, &
    CheckAcceptance_TwoMoment_OrderV, &
    CheckConservation, &
    ComputeMovingIncrement, &
    ComputeMovingMoments
CONTAINS

  SUBROUTINE CheckConservation(Value,Inventory,TestStatus,Error)
    ! Scalar acceptance owner, sec:acceptanceexact and
    ! sec:coupledandersonfinitebalance. Value is a signed conserved exchange
    ! residual; Inventory>=0 has the SAME native units. Inputs are immutable,
    ! scalar REAL(DP); TestStatus(integer,out)=1 pass,2 fail,0 invalid.
    ! Error(integer,out)=0 evaluated,1 invalid input. No state is modified.
    ! Reuse CompareAcceptance, including its exact-zero and absolute-
    ! floor branches. Callers: final physical acceptance and the coupled
    ! Anderson common-coefficient candidate restriction. No EOS/rate queries.
    REAL(DP), INTENT(in) :: Value,Inventory
    INTEGER, INTENT(out) :: TestStatus,Error
    CALL CompareAcceptance(Value,Inventory,ConservationRoundoffFactor*EPSILON(1.0_DP), &
      0.0_DP,TestStatus,Error,AbsoluteFloor_Option=ConservationAbsoluteFloor)
  END SUBROUTINE CheckConservation





  SUBROUTINE InitializeAcceptanceWork(nEnergy,nSpecies,Workspace,Error)
    ! Allocate reusable scratch for sec:acceptanceexact; called by stage setup
    ! and SandBox tests. nEnergy>0, nSpecies=2,4,6; no aliasing with candidates.
    ! Error: 0 success, 1 invalid extent, 5 allocation, or existing QR status.
    INTEGER, INTENT(in) :: nEnergy,nSpecies
    TYPE(CollisionAcceptanceWorkspaceType), INTENT(inout) :: Workspace
    INTEGER, INTENT(out) :: Error
    INTEGER :: nBins,AllocationError
    CALL FinalizeAcceptanceWork(Workspace)
    Error=1
    IF((nEnergy<1).OR.((nSpecies<2).OR.((nSpecies>6).OR.(MOD(nSpecies,2)/=0))))RETURN
    nBins=nEnergy*nSpecies
    ALLOCATE(Workspace%ReferenceRadiation(4,nBins),Workspace%Weighted(nEnergy), &
      Workspace%UnitValues(nEnergy),STAT=AllocationError)
    Error=5
    IF(AllocationError/=0)RETURN
    Workspace%ReferenceRadiation=0.0_DP
    Workspace%UnitValues=1.0_DP
    Error=0
  END SUBROUTINE InitializeAcceptanceWork

  SUBROUTINE FinalizeAcceptanceWork(Workspace)
    ! sec:acceptanceexact: release private final-check scratch and its frame QR.
    ! Workspace has ReferenceRadiation(4,nBins), spectral Weighted/UnitValues and
    ! matching native row units. Safe when partially allocated; no physical input
    ! or tolerance is changed. Called by its initializer and tests; no status.
    ! Release only acceptance scratch; safe on partial initialization.
    TYPE(CollisionAcceptanceWorkspaceType), INTENT(inout) :: Workspace
    IF(ALLOCATED(Workspace%ReferenceRadiation))DEALLOCATE(Workspace%ReferenceRadiation)
    IF(ALLOCATED(Workspace%Weighted))DEALLOCATE(Workspace%Weighted)
    IF(ALLOCATED(Workspace%UnitValues))DEALLOCATE(Workspace%UnitValues)

  END SUBROUTINE FinalizeAcceptanceWork



  SUBROUTINE ComputeAcceptanceNorm(Weights,Values,Divisors,Weighted,NormValue,Error)
    ! sec:acceptanceexact: sqrt(sum W*(value/divisor)^2), using the
    ! existing BLAS norm; never square tiny raw values.
    ! All real arrays have nValues entries, matching contraction units. Weights
    ! and divisors are positive; Weighted is caller scratch, not aliased input.
    ! Error: 0 success, 1 invalid data, or existing arithmetic status (4 range).
    REAL(DP), INTENT(in) :: Weights(:),Values(:),Divisors(:)
    REAL(DP), INTENT(inout) :: Weighted(:)
    REAL(DP), INTENT(out) :: NormValue
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: LargestEntry,UnitNorm
    INTEGER :: nValues,iValue
    Error=1
    NormValue=0.0_DP
    nValues=SIZE(Values)
    IF((nValues<1).OR.((SIZE(Weights)/=nValues).OR.((SIZE(Divisors)/=nValues).OR.(SIZE(Weighted)/=nValues))))RETURN
    IF((ANY(Weights<=0.0_DP)).OR.(ANY(Divisors<=0.0_DP)))RETURN
    DO iValue=1,nValues
      Weighted(iValue) =(PRODUCT([SQRT(Weights(iValue)),Values(iValue)])) /(PRODUCT([Divisors(iValue)]))
      Error = 0
    END DO
    LargestEntry=MAXVAL(ABS(Weighted))
    IF(LargestEntry==0.0_DP)THEN
      Error=0
      RETURN
    ELSE
      Weighted=Weighted/LargestEntry
      CALL VectorNorm2(nValues,Weighted,1,UnitNorm)
      NormValue =PRODUCT([LargestEntry,UnitNorm])
      Error = 0
    END IF
    Error=0
  END SUBROUTINE ComputeAcceptanceNorm

  SUBROUTINE CompareAcceptance(Value,ScaleValue,Tolerance,FloorValue,TestStatus,Error,AbsoluteFloor_Option)
    ! sec:acceptanceexact: strict |Value| < max(Tolerance*max(Scale,Floor),
    ! AbsoluteFloor), evaluated with ordinary  products.
    ! All inputs are finite, scales/floors nonnegative, tolerance positive.
    ! Zero/zero passes as specified. TestStatus: 1 pass, 2 fail; Error 1 invalid
    ! input or existing ProductRatio range status. No uncertainty interval.
    REAL(DP), INTENT(in) :: Value,ScaleValue,Tolerance,FloorValue
    REAL(DP), INTENT(in), OPTIONAL :: AbsoluteFloor_Option
    INTEGER, INTENT(out) :: TestStatus,Error
    REAL(DP) :: Denominator,AbsoluteFloor,ValueScaled,AllowedScaled,FloorScaled
    Error=1
    TestStatus=0
    AbsoluteFloor=0.0_DP
    IF(PRESENT(AbsoluteFloor_Option))AbsoluteFloor=AbsoluteFloor_Option
    IF(.NOT.(ALL(IsFiniteCollisionInput([Value,ScaleValue,Tolerance,FloorValue,AbsoluteFloor]))))RETURN
    IF((MIN(ScaleValue,FloorValue,AbsoluteFloor)<0.0_DP).OR.(Tolerance<=0.0_DP))RETURN
    TestStatus=2
    Error=0
    IF(Value==0.0_DP)THEN
      TestStatus=1
      RETURN
    END IF
    Denominator=MAX(ScaleValue,FloorValue)
    IF((Denominator==0.0_DP).AND.(AbsoluteFloor==0.0_DP))RETURN
    ValueScaled=ABS(Value)
    AllowedScaled=Tolerance*Denominator
    FloorScaled=AbsoluteFloor
    IF(ValueScaled<MAX(AllowedScaled,FloorScaled))TestStatus=1
  END SUBROUTINE CompareAcceptance

  SUBROUTINE ComputeAcceptanceReference(Data,Beta,Radiation,HCompact,Workspace,Error)
    ! Final-only sec:acceptanceexact diagnostic R+Z*E^{-1}H; NOT a candidate
    ! correction or physical inverse transformation. Family rows are unchanged
    ! by E. Solve its four energy/orthonormal momentum rows with the existing
    ! ordinary DP factor/apply owner. Data has the frozen native moment lift;
    ! inputs are immutable. The original full linear-defect/descent check is
    ! retained; a failed factorization or check returns without a rescue solve.
    ! Error: 0 success, 1 malformed input, 4 failed linear/arithmetic check.
    TYPE(CollisionAcceptanceType), INTENT(in) :: Data
    REAL(DP), INTENT(in) :: Beta(3),Radiation(:,:),HCompact(:)
    TYPE(CollisionAcceptanceWorkspaceType), INTENT(inout) :: Workspace
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: FrameMatrix(4,4),FrameFactors(4,4),FrameRightHandSide(4,1),FrameDefect(4)
    REAL(DP) :: Native(7),FrameSolution(4),Terms(8)
    REAL(DP) :: DefectRatio,DescentProduct
    INTEGER :: nBins,nFamilies,nMoments,iRow,iColumn,iField,iBin,iSupport,Info,ReferencePower
    INTEGER :: FramePivots(4),FrameInfo(1)
    nBins=Data%nEnergy*Data%nSpecies
    nFamilies=Data%nSpecies/2
    nMoments=nFamilies+4
    Error=1
    IF((.NOT.(Data%MomentLift%Ready)).OR.(SIZE(HCompact)/=nMoments))RETURN
    FrameMatrix=0.0_DP
    DO iRow=1,4
      FrameMatrix(iRow,iRow)=1.0_DP
    END DO
    FrameMatrix(1,2:4)=Beta
    FrameMatrix(2:4,1)=Beta
    ! CheckLinearStep verifies the computed correction against the supplied linear system.
    ! For an exactly zero energy/momentum RHS, the exact solution is zero;
    ! no descent test or factorization is needed for this diagnostic.
    FrameSolution=0.0_DP
    IF(ANY(HCompact(nFamilies+1:nMoments)/=0.0_DP))THEN
      FrameFactors=FrameMatrix
      FrameRightHandSide(:,1)=HCompact(nFamilies+1:nMoments)
      CALL LinearFactorBatched(4,FrameFactors,4,FramePivots,FrameInfo,1,Info)
      Error=4
      IF((Info/=0).OR.(FrameInfo(1)/=0))RETURN
      CALL LinearApplyBatched('N',4,1,FrameFactors,4,FramePivots,FrameRightHandSide,4,1,Info)
      IF(Info/=0)RETURN
      FrameSolution=FrameRightHandSide(:,1)
      CALL CheckLinearStep(FrameMatrix,HCompact(nFamilies+1:nMoments),FrameSolution,FrameDefect, &
        ReferencePower,DefectRatio,DescentProduct,Error)
      IF(Error/=0)RETURN
    END IF
    Native(1:nFamilies)=HCompact(1:nFamilies)
    Native(nFamilies+1:nMoments)=FrameSolution
    Workspace%ReferenceRadiation=Radiation
    DO iSupport=1,nMoments
      iRow=Data%MomentLift%Support(iSupport)
      iField=(iRow-1)/nBins+1
      iBin=MOD(iRow-1,nBins)+1
      Terms(1)=Radiation(iField,iBin)
      DO iColumn=1,nMoments
        Terms(iColumn+1) =PRODUCT([Data%MomentLift%Lift(iRow,iColumn),Native(iColumn)])
        Error = 0
      END DO
      Workspace%ReferenceRadiation(iField,iBin) = SUM(Terms(1:nMoments+1))

      Error = 0
    END DO
  END SUBROUTINE ComputeAcceptanceReference

  SUBROUTINE CheckAcceptance_TwoMoment_OrderV(Data,Point,Beta,Composition,IncomingComposition,ActiveComposition, &
    Residual,Damping,Rtol,SourceTolerance,Workspace,Result,Error)
    ! sec:acceptanceexact, final compatibility subsection. Evaluate only actual
    ! candidate residuals, inventories and populations; no recovery, opacity/EOS routines,
    ! limiter or physical state changes here. Data is mutable only to build its
    ! stage-fixed lift ONCE, after all raw R/H/G checks pass. The initializer
    ! freezes the weights, incoming primitive capacity preference and N_s^in.
    ! Point uses dimensionless occupations and orthonormal dimensionless flux,
    ! Beta=v/c, Composition/IncomingComposition=(Ye,Ym), Damping(4,nBins)>=1.
    ! Residual inventories use the same native/exchange units as their rows.
    ! SourceTolerance and Rtol are unchanged dimensionless physical tolerances.
    ! Workspace must be initialized for these extents, with no input aliasing.
    ! Result tests: 0 unused/not yet evaluated, 1 pass, 2 fail. Error: 0 tests
    ! evaluated (Accepted alone authorizes commit), 1 invalid input, 2 unsupported
    ! lift rank, 4 arithmetic/linear failure, 5 allocation failure in lazy lift.
    TYPE(CollisionAcceptanceType), INTENT(inout) :: Data
    TYPE(CollisionPointType), INTENT(in) :: Point
    REAL(DP), INTENT(in) :: Beta(3),Composition(2),IncomingComposition(2),Damping(:,:),Rtol,SourceTolerance
    LOGICAL, INTENT(in) :: ActiveComposition(2)
    TYPE(CollisionResidualType), INTENT(in) :: Residual
    TYPE(CollisionAcceptanceWorkspaceType), INTENT(inout) :: Workspace
    TYPE(CollisionAcceptanceResultType), INTENT(out) :: Result
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: HFull(7),GFull(7),HCompact(7),SourceScale(7),PopulationNorm,InitialScale
    REAL(DP) :: CompositionSum,MomentumScale
    INTEGER :: nBins,nFamilies,nMoments,iRow,iBin,iField,iSpecies,FirstBin,LastBin,RowIndex(7)
    Result=CollisionAcceptanceResultType()
    Error=1
    IF(.NOT.(Data%Ready))RETURN
    nBins=Data%nEnergy*Data%nSpecies
    nFamilies=Data%nSpecies/2
    nMoments=nFamilies+4
    IF((.NOT.(Residual%HasSourceInventory)).OR.(.NOT.(Residual%HasConservationInventory)))RETURN
    IF((.NOT.(ALLOCATED(Point%Occupations))).OR.((.NOT.(ALLOCATED(Point%Flux))).OR.(.NOT.(ALLOCATED(Residual%Radiation)))))RETURN
    IF((.NOT.(ALLOCATED(Workspace%Weighted))).OR.((.NOT.(ALLOCATED(Workspace%UnitValues))).OR.(.NOT.(ALLOCATED(Workspace%ReferenceRadiation)))))RETURN
    IF((SIZE(Point%Occupations)/=nBins).OR.((ANY(SHAPE(Point%Flux)/=[3,nBins])).OR.((ANY(SHAPE(Residual%Radiation)/=[4,nBins])).OR.(ANY(SHAPE(Damping)/=[4,nBins])))))RETURN
    IF((SIZE(Workspace%Weighted)/=Data%nEnergy).OR.((SIZE(Workspace%UnitValues)/=Data%nEnergy).OR.(ANY(SHAPE(Workspace%ReferenceRadiation)/=[4,nBins]))))RETURN
    IF(.NOT.((Rtol>0.0_DP).AND.(SourceTolerance>0.0_DP)))RETURN
    IF(.NOT.(ComputeFluxNorm_Scalar(Beta)<1.0_DP))RETURN
    IF((ActiveComposition(2)).AND.(nFamilies<2))RETURN
    IF(.NOT.(ALL(Point%Occupations>=0.0_DP.AND.Point%Occupations<=Data%Cap)))RETURN
    IF(.NOT.(ALL(Damping>=1.0_DP)))RETURN
    DO iBin=1,nBins
      IF(ANY(ABS(Point%Flux(:,iBin))>Point%Occupations(iBin)))RETURN
      IF(.NOT.(ComputeFluxNorm_Scalar(Point%Flux(:,iBin))<=Point%Occupations(iBin)))RETURN
    END DO
    IF((ANY(Residual%ConservationInventory<0.0_DP)).OR.(ANY(Residual%MatterSourceInventory<0.0_DP)))RETURN
    HFull=[Residual%Conservation(1:2),Residual%TauConservation,Residual%Conservation(3:6)]
    GFull=[Residual%MatterSource(1:2),0.0_DP,Residual%MatterSource(3:6)]
    Result%ConservationResidual=HFull
    Result%ConservationScale=Residual%ConservationInventory
    Result%SourceResidual=GFull
    DO iRow=1,nFamilies
      RowIndex(iRow)=iRow
    END DO
    RowIndex(nFamilies+1:nMoments)=[4,5,6,7]
    DO iSpecies=1,Data%nSpecies
      FirstBin=(iSpecies-1)*Data%nEnergy+1
      LastBin=iSpecies*Data%nEnergy
      CALL ComputeAcceptanceNorm(Data%NumberWeights(FirstBin:LastBin),Point%Occupations(FirstBin:LastBin), &
        Workspace%UnitValues,Workspace%Weighted,PopulationNorm,Error)
      IF(Error/=0)RETURN
      InitialScale =PRODUCT([0.01_DP,Data%InitialRadiationNorm(iSpecies)])
      Error = 0
      Result%SpeciesScale(iSpecies)=MAX(PopulationNorm,InitialScale)
      DO iField=1,4
        CALL ComputeAcceptanceNorm(Data%NumberWeights(FirstBin:LastBin),Residual%Radiation(iField,FirstBin:LastBin), &
          Damping(iField,FirstBin:LastBin),Workspace%Weighted,Result%RadiationNorm(iField,iSpecies),Error)
        IF(Error/=0)RETURN
        CALL CompareAcceptance(Result%RadiationNorm(iField,iSpecies),Result%SpeciesScale(iSpecies), &
          Rtol,0.0_DP,Result%RadiationTest(iField,iSpecies),Error)
        IF(Error/=0)RETURN
      END DO
    END DO
    DO iRow=1,nMoments
      iBin=RowIndex(iRow)
      CALL CheckConservation(HFull(iBin),Residual%ConservationInventory(iBin), &
        Result%ConservationTest(iBin),Error)
      IF(Error/=0)RETURN
    END DO
    SourceScale=Residual%MatterSourceInventory
    DO iRow=1,MIN(2,nFamilies)
      CompositionSum = SUM([Composition(iRow),GFull(iRow)])

      Error = 0
      SourceScale(iRow) = SUM([ABS(Composition(iRow)),ABS(CompositionSum),ABS(IncomingComposition(iRow))])

      Error = 0
    END DO
    MomentumScale=MAXVAL(SourceScale(5:7))
    IF(MomentumScale>0.0_DP)THEN
      CALL VectorNorm2(3,SourceScale(5:7)/MomentumScale,1,PopulationNorm)
      InitialScale =PRODUCT([MomentumScale,PopulationNorm])
      Error = 0
      MomentumScale=InitialScale
    END IF
    SourceScale(5:7)=MomentumScale
    Result%SourceScale=SourceScale
    DO iRow=1,7
      IF(iRow==3)CYCLE
      IF(iRow<=2)THEN
        IF(iRow>nFamilies)CYCLE
        IF(.NOT.(ActiveComposition(iRow)))CYCLE
      END IF
      CALL CompareAcceptance(GFull(iRow),SourceScale(iRow),SourceTolerance,SQRT(TINY(1.0_DP)), &
        Result%SourceTest(iRow),Error)
      IF(Error/=0)RETURN
    END DO
    Error=0
    IF((ANY(Result%RadiationTest==2)).OR.((ANY(Result%ConservationTest==2)).OR.(ANY(Result%SourceTest==2))))RETURN
    IF(.NOT.(Data%MomentLift%Ready))THEN
      CALL InitializeMomentLift(Data%nEnergy,Data%nSpecies,Data%NumberWeights,Data%EnergyWeights, &
        Data%Incoming,Data%Cap,Data%MaxCorrections,Data%MomentLift,Error)
      IF(Error/=0)RETURN
    END IF
    HCompact(1:nMoments)=HFull(RowIndex(1:nMoments))
    CALL ComputeAcceptanceReference(Data,Beta,Residual%Radiation,HCompact(1:nMoments),Workspace,Error)
    IF(Error/=0)RETURN
    Result%ReferenceAvailable=.TRUE.
    DO iSpecies=1,Data%nSpecies
      FirstBin=(iSpecies-1)*Data%nEnergy+1
      LastBin=iSpecies*Data%nEnergy
      DO iField=1,4
        CALL ComputeAcceptanceNorm(Data%NumberWeights(FirstBin:LastBin),Workspace%ReferenceRadiation(iField,FirstBin:LastBin), &
          Damping(iField,FirstBin:LastBin),Workspace%Weighted,Result%ReferenceNorm(iField,iSpecies),Error)
        IF(Error/=0)RETURN
        CALL CompareAcceptance(Result%ReferenceNorm(iField,iSpecies),Result%SpeciesScale(iSpecies),Rtol, &
          TINY(1.0_DP),Result%ReferenceTest(iField,iSpecies),Error)
        IF(Error/=0)RETURN
      END DO
    END DO
    Result%Accepted=.NOT.ANY(Result%ReferenceTest==2)
  END SUBROUTINE CheckAcceptance_TwoMoment_OrderV

  SUBROUTINE FinalizeAcceptance_TwoMoment_OrderV(Data)
    ! sec:acceptanceexact: release/reset caller-owned acceptance data.
    ! Data stores native number/energy weights and a lazy moment lift; no input
    ! array aliases those copies. Safe before initialization. Called by matching
    ! initializer and cleanup; no physical mutation, opacity/EOS routines query or status.
    ! Release frozen acceptance data and lazy lift; safe before initialization.
    TYPE(CollisionAcceptanceType), INTENT(inout) :: Data
    Data=CollisionAcceptanceType()
  END SUBROUTINE FinalizeAcceptance_TwoMoment_OrderV

  SUBROUTINE InitializeAcceptance_TwoMoment_OrderV &
    (nEnergy,nSpecies,NumberWeights,EnergyWeights,Incoming,Cap,InitialResidual,InitialDamping,MaxCorrections,Data,Error)
    ! sec:acceptanceexact. Freeze N_s^in=max_j ||sqrt(W)*R_j/d_j|| and data
    ! for the final-only moment lift, with NO lift construction or opacity/EOS routines call.
    ! NumberWeights/EnergyWeights(nBins) use existing native contraction units;
    ! Incoming(4,nBins) is primitive occupation/orthonormal flux, used only as
    ! the fixed capacity preference. InitialResidual/InitialDamping(4,nBins)
    ! contain actual incoming-state residual and 1+h*lambda/K, not uncertainties.
    ! Cap in (0,1], positive weights, admissible incoming, damping>=1 required.
    ! Data owns copies; no aliasing permitted. Error: 0 success, 1 invalid data,
    ! 5 allocation or existing range status. No nonlinear acceptance is implied.
    INTEGER, INTENT(in) :: nEnergy,nSpecies,MaxCorrections
    REAL(DP), INTENT(in) :: NumberWeights(:),EnergyWeights(:),Incoming(:,:),Cap,InitialResidual(:,:),InitialDamping(:,:)
    TYPE(CollisionAcceptanceType), INTENT(inout) :: Data
    INTEGER, INTENT(out) :: Error
    REAL(DP), ALLOCATABLE :: Weighted(:)
    REAL(DP) :: NormValue
    INTEGER :: nBins,iSpecies,iField,FirstBin,LastBin,iBin,AllocationError
    CALL FinalizeAcceptance_TwoMoment_OrderV(Data)
    Error=1
    IF((nEnergy<1).OR.((nSpecies<2).OR.((nSpecies>6).OR.((MOD(nSpecies,2)/=0).OR.(MaxCorrections<0)))))RETURN
    nBins=nEnergy*nSpecies
    IF((SIZE(NumberWeights)/=nBins).OR.(SIZE(EnergyWeights)/=nBins))RETURN
    IF((ANY(SHAPE(Incoming)/=[4,nBins])).OR.((ANY(SHAPE(InitialResidual)/=[4,nBins])).OR.(ANY(SHAPE(InitialDamping)/=[4,nBins]))))RETURN
    IF(.NOT.(IsFiniteCollisionInput(Cap)))RETURN
    IF((Cap<=0.0_DP).OR.(Cap>1.0_DP))RETURN
    IF((.NOT.(ALL(IsFiniteCollisionInput(Incoming)))).OR.((.NOT.(ALL(IsFiniteCollisionInput(NumberWeights)))).OR.((.NOT.(ALL(IsFiniteCollisionInput(EnergyWeights)))).OR.(.NOT.(ALL(IsFiniteCollisionInput(InitialDamping)))))))RETURN
    IF((ANY(NumberWeights<=0.0_DP)).OR.((ANY(EnergyWeights<=0.0_DP)).OR.(ANY(InitialDamping<1.0_DP))))RETURN
    IF((ANY(Incoming(1,:)<0.0_DP)).OR.(ANY(Incoming(1,:)>Cap)))RETURN
    DO iBin=1,nBins
      IF(ANY(ABS(Incoming(2:4,iBin))>Incoming(1,iBin)))RETURN
      IF(ComputeFluxNorm_Scalar(Incoming(2:4,iBin))>Incoming(1,iBin))RETURN
    END DO
    ALLOCATE(Data%InitialRadiationNorm(nSpecies),Data%NumberWeights(nBins),Data%EnergyWeights(nBins), &
      Data%Incoming(4,nBins),Weighted(nEnergy),STAT=AllocationError)
    Error=5
    IF(AllocationError/=0)RETURN
    Data%NumberWeights=NumberWeights
    Data%EnergyWeights=EnergyWeights
    Data%Incoming=Incoming
    Data%InitialRadiationNorm=0.0_DP
    DO iSpecies=1,nSpecies
      FirstBin=(iSpecies-1)*nEnergy+1
      LastBin=iSpecies*nEnergy
      DO iField=1,4
        CALL ComputeAcceptanceNorm(NumberWeights(FirstBin:LastBin),InitialResidual(iField,FirstBin:LastBin), &
          InitialDamping(iField,FirstBin:LastBin),Weighted,NormValue,Error)
        IF(Error/=0)RETURN
        Data%InitialRadiationNorm(iSpecies)=MAX(Data%InitialRadiationNorm(iSpecies),NormValue)
      END DO
    END DO
    Data%nEnergy=nEnergy
    Data%nSpecies=nSpecies
    Data%MaxCorrections=MaxCorrections
    Data%Cap=Cap
    Data%Ready=.TRUE.
    Error=0
  END SUBROUTINE InitializeAcceptance_TwoMoment_OrderV

  SUBROUTINE FinalizeMomentLift( Data )
    ! sec:acceptanceexact: release the optional final-check right-inverse data.
    ! Data owns support indices and matrices with the moment/radiation units in
    ! CollisionMomentLiftType. No physical state is changed. Safe before
    ! initialization; clears Ready/extents. Caller is InitializeMomentLift.
    TYPE(CollisionMomentLiftType),INTENT(inout)::Data
    Data%Ready=.FALSE.
    Data%nBins=0
    Data%nFamilies=0
    IF(ALLOCATED(Data%Support))DEALLOCATE(Data%Support)
    IF(ALLOCATED(Data%MomentMap))DEALLOCATE(Data%MomentMap)
    IF(ALLOCATED(Data%Lift))DEALLOCATE(Data%Lift)
  END SUBROUTINE FinalizeMomentLift

  SUBROUTINE InitializeMomentLift &
    ( nEnergy,nSpecies,NumberWeights,EnergyWeights,Incoming,Cap,MaxCorrections,Data,Error )
    ! Fixed-lift part ONLY of acceptanceexact. Allocations/factorizations occur
    ! once when the first candidate passes raw R/H/G, never in an opacity query.
    ! Error 1: input/shape/cap; 2: unsupported rank; 4: numerical range or
    ! unresolved linear prediction; 5: allocation. Ready is true only on success.
    ! CheckLinearStep checks the original computed backward residual.
    ! Ordinary row division conditions dimensional moment rows before the
    ! existing LU factor/apply owner; no exponent arithmetic or correction loop.
    ! No unused inverse-uncertainty matrix is constructed or propagated.
    INTEGER,INTENT(in)::nEnergy,nSpecies,MaxCorrections
    REAL(DP),INTENT(in)::NumberWeights(:),EnergyWeights(:),Incoming(:,:),Cap
    TYPE(CollisionMomentLiftType),INTENT(inout)::Data
    INTEGER,INTENT(out)::Error
    REAL(DP),ALLOCATABLE::Capacity(:),Factors(:,:),Reflectors(:),Work(:),Square(:,:),RHS(:),Solution(:,:),Defect(:)
    INTEGER,ALLOCATABLE::Pivots(:)
    REAL(DP) :: QueryWork(1),FluxNorm,RowMaximum,CapacityMaximum,DefectRatio,DescentProduct
    INTEGER::nBins,nFamilies,nMoments,nColumns,iBin,iSpecies,iFamily,iField,iRow,iColumn
    INTEGER::AllocationError,Info,LocalError,ReferencePower,FactorInfo(1)
    CALL FinalizeMomentLift(Data)
    Error=1
    IF((nEnergy<1).OR.((nSpecies<2).OR.((nSpecies>6).OR.((MOD(nSpecies,2)/=0).OR.(MaxCorrections<0)))))RETURN
    nBins=nEnergy*nSpecies
    nFamilies=nSpecies/2
    nMoments=nFamilies+4
    nColumns=4*nBins
    IF((SIZE(NumberWeights)/=nBins).OR.(SIZE(EnergyWeights)/=nBins))RETURN
    IF(ANY(SHAPE(Incoming)/=[4,nBins]))RETURN
    IF(.NOT.(IsFiniteCollisionInput(Cap)))RETURN
    IF((Cap<=0.0_DP).OR.(Cap>1.0_DP))RETURN
    IF(.NOT.(ALL(IsFiniteCollisionInput(Incoming))))RETURN
    IF((.NOT.(ALL(IsFiniteCollisionInput(NumberWeights)))).OR.(.NOT.(ALL(IsFiniteCollisionInput(EnergyWeights)))))RETURN
    IF((ANY(NumberWeights<=0.0_DP)).OR.(ANY(EnergyWeights<=0.0_DP)))RETURN
    ALLOCATE(Data%Support(nMoments),Data%MomentMap(nMoments,nColumns),Data%Lift(nColumns,nMoments), &
      Capacity(nColumns),Factors(nMoments,nColumns),Reflectors(nMoments),Pivots(nColumns), &
      Square(nMoments,nMoments),RHS(nMoments),Solution(nMoments,nMoments),Defect(nMoments),STAT=AllocationError)
    Error=5
    IF(AllocationError/=0)RETURN
    Data%MomentMap=0.0_DP
    Data%Lift=0.0_DP
    Error=1
    DO iBin=1,nBins
      IF((Incoming(1,iBin)<0.0_DP).OR.(Incoming(1,iBin)>Cap))RETURN
      IF(ANY(ABS(Incoming(2:4,iBin))>Incoming(1,iBin)))RETURN
      FluxNorm=ComputeFluxNorm_Scalar(Incoming(2:4,iBin))
      IF(.NOT.(IsFiniteCollisionInput(FluxNorm)))RETURN
      IF(FluxNorm>Incoming(1,iBin))RETURN
      Capacity(iBin)=MIN(Incoming(1,iBin),Cap-Incoming(1,iBin))
      DO iField=1,3
        Capacity(iField*nBins+iBin)=Incoming(1,iBin)-FluxNorm
        Data%MomentMap(nFamilies+1+iField,iField*nBins+iBin)=EnergyWeights(iBin)
      END DO
      iSpecies=(iBin-1)/nEnergy+1
      iFamily=(iSpecies+1)/2
      Data%MomentMap(iFamily,iBin)=NumberWeights(iBin)
      IF(MOD(iSpecies,2)==0)Data%MomentMap(iFamily,iBin)=-NumberWeights(iBin)
      Data%MomentMap(nFamilies+1,iBin)=EnergyWeights(iBin)
    END DO
    ! sec:acceptanceexact: pivot preference is proportional to the product
    ! of each moment weight and its incoming capacity. Divide each factor
    ! by its row maximum BEFORE multiplying; these positive common row
    ! divisors do not change the normalized real-arithmetic row. At vacuum,
    ! MAX(Capacity,TINY(1.0_DP))/CapacityMaximum is exactly one, so tiny
    ! capacities never multiply dimensional weights or require integer powers.
    ! TINY is the existing column preference, not a physical population floor.
    DO iRow=1,nMoments
      RowMaximum=MAXVAL(ABS(Data%MomentMap(iRow,:)))
      Error=2
      IF(RowMaximum==0.0_DP)RETURN
      CapacityMaximum=MAXVAL(MAX(Capacity,TINY(1.0_DP)), &
        MASK=Data%MomentMap(iRow,:)/=0.0_DP)
      Factors(iRow,:)=0.0_DP
      DO iColumn=1,nColumns
        ! Zero moment weights do not participate in this row's preference.
        ! Do not divide their unrelated capacities by CapacityMaximum.
        IF(Data%MomentMap(iRow,iColumn)==0.0_DP)CYCLE
        Factors(iRow,iColumn)=(Data%MomentMap(iRow,iColumn)/RowMaximum) &
          *(MAX(Capacity(iColumn),TINY(1.0_DP))/CapacityMaximum)
      END DO
      RowMaximum=MAXVAL(ABS(Factors(iRow,:)))
      Error=4
      IF(RowMaximum==0.0_DP)RETURN
      Factors(iRow,:)=Factors(iRow,:)/RowMaximum
    END DO
    CALL FactorLeastSquaresPivoted(nMoments,nColumns,Factors,Pivots,Reflectors,QueryWork,Info,Query_Option=.TRUE.)
    Error=4
    IF(Info/=0)RETURN
    ALLOCATE(Work(CEILING(QueryWork(1))),STAT=AllocationError)
    Error=5
    IF(AllocationError/=0)RETURN
    CALL FactorLeastSquaresPivoted(nMoments,nColumns,Factors,Pivots,Reflectors,Work,Info)
    Error=4
    IF(Info/=0)RETURN
    Data%Support=Pivots(1:nMoments)
    Square=Data%MomentMap(:,Data%Support)
    Solution=0.0_DP
    DO iRow=1,nMoments
      RowMaximum=MAXVAL(ABS(Square(iRow,:)))
      Error=2
      IF(RowMaximum==0.0_DP)RETURN
      Factors(iRow,1:nMoments)=Square(iRow,:)/RowMaximum
      Solution(iRow,iRow)=1.0_DP/RowMaximum
    END DO
    CALL LinearFactorBatched(nMoments,Factors,nMoments,Pivots,FactorInfo,1,Info)
    Error=4
    IF((Info/=0).OR.(FactorInfo(1)/=0))RETURN
    CALL LinearApplyBatched('N',nMoments,nMoments,Factors,nMoments,Pivots,Solution,nMoments,1,Info)
    IF(Info/=0)RETURN
    DO iColumn=1,nMoments
      RHS=0.0_DP
      RHS(iColumn)=1.0_DP
      CALL CheckLinearStep(Square,RHS,Solution(:,iColumn),Defect, &
        ReferencePower,DefectRatio,DescentProduct,LocalError)
      IF(LocalError/=0)THEN
        Error=4
        RETURN
      END IF
      Data%Lift(Data%Support,iColumn)=Solution(:,iColumn)
    END DO
    Data%nBins=nBins
    Data%nFamilies=nFamilies
    Data%Ready=.TRUE.
    Error=0
  END SUBROUTINE InitializeMomentLift


  ELEMENTAL LOGICAL FUNCTION IsFiniteCollisionInput( Value )
    ! Elemental IEEE-class predicate for native  physical data.
    ! Input Value may have arbitrary caller units; output is logical, false for
    ! NaN/infinity. No mutation or arithmetic NaN comparison. Called by shared
    ! operator/opacity/EOS routines input and output checks; no numerical status.
    ! Classify exceptional inputs without floating comparisons, including
    ! when invalid-operation traps are enabled in optimized builds.
    REAL(DP), INTENT(in) :: Value
    TYPE(IEEE_CLASS_TYPE) :: Classification
    Classification=IEEE_CLASS(Value)
    IsFiniteCollisionInput=Classification/=IEEE_QUIET_NAN.AND.Classification/=IEEE_SIGNALING_NAN &
      .AND.Classification/=IEEE_POSITIVE_INF.AND.Classification/=IEEE_NEGATIVE_INF
  END FUNCTION IsFiniteCollisionInput

  SUBROUTINE InitializeCollisionReactions &
    ( nEnergy,nSpecies,Enabled,NumberWeights,OpacityWeights,Reactions,Error )

    ! Design processmap. Immutable per-point stage layout; caller owns the
    ! result and initializes it once, never during a coefficient/event query.
    ! Flattened bin=(species-1)*nEnergy+energy. Same-energy scattering is
    ! excluded from number events and belongs to the Sigma array.
    ! No process is inferred from a microscopic coefficient rounding to zero.
    INTEGER,INTENT(in)::nEnergy,nSpecies
    LOGICAL,INTENT(in)::Enabled(9)
    REAL(DP),INTENT(in)::NumberWeights(:),OpacityWeights(:)
    TYPE(CollisionReactionsType),INTENT(inout)::Reactions
    INTEGER,INTENT(out)::Error
    INTEGER::nReactions,iReaction,iProcess,iSpecies,iPartner,iEnergy,iOther,iA,iB,EventSign,ChargeA,ChargeB
    INTEGER::FamilyA,FamilyB,CountPass
    LOGICAL::IsPair
    Error=1
    IF((nEnergy<1).OR.((nSpecies<2).OR.((nSpecies>6).OR.(MOD(nSpecies,2)/=0))))RETURN
    IF((SIZE(NumberWeights)/=nEnergy*nSpecies).OR.(SIZE(OpacityWeights)/=nEnergy))RETURN
    IF((ANY(Enabled(7:9))).AND.(nSpecies<4))RETURN
    IF((.NOT.(ALL(IsFiniteCollisionInput(NumberWeights)))).OR.(.NOT.(ALL(IsFiniteCollisionInput(OpacityWeights)))))RETURN
    IF((ANY(NumberWeights<=0.0_DP)).OR.(ANY(OpacityWeights<=0.0_DP)))RETURN
    CALL FinalizeCollisionReactions(Reactions)
    Reactions%nEnergy=nEnergy
    Reactions%nSpecies=nSpecies
    ! The two passes use the identical enumeration; the first determines
    ! ownership extents without allocating inside a process/energy loop.
    nReactions=0
    DO CountPass=1,2
      iReaction=0
      DO iProcess=1,9
        IF(.NOT.(Enabled(iProcess)))CYCLE
        IsPair=(iProcess>=3.AND.iProcess<=5).OR.iProcess==9
        DO iSpecies=1,nSpecies
          SELECT CASE(iProcess)
          CASE(1,2,6)
            iPartner=iSpecies
          CASE(3:5)
            IF(MOD(iSpecies,2)==0)CYCLE
            iPartner=iSpecies+1
          CASE(7:9)
            IF(iSpecies>2)CYCLE
            iPartner=iSpecies+2
            IF(iProcess==9)iPartner=5-iSpecies
          END SELECT
          DO iOther=1,nEnergy
          DO iEnergy=1,nEnergy
            IF(((iProcess==1).OR.((iProcess==2).OR.(iProcess==6))).AND.(iOther>=iEnergy))CYCLE
            iReaction=iReaction+1
            IF(CountPass==1)CYCLE
            iA=(iSpecies-1)*nEnergy+iEnergy
            iB=(iPartner-1)*nEnergy+iOther
            Reactions%Bins(:,iReaction)=[iA,iB]
            Reactions%IsPair(iReaction)=IsPair
            Reactions%Process(iReaction)=iProcess
            Reactions%EnergyPair(:,iReaction)=[iEnergy,iOther]
            Reactions%SpeciesChannel(iReaction)=iSpecies
            Reactions%PreserveGain(iReaction)=iProcess==7.OR.iProcess==8
            Reactions%CoefficientWeight(iReaction) =PRODUCT([NumberWeights(iA),OpacityWeights(iOther)])
            Error = 0
            FamilyA=(iSpecies+1)/2
            FamilyB=(iPartner+1)/2
            ChargeA=1
            ChargeB=1
            IF(MOD(iSpecies,2)==0)ChargeA=-1
            IF(MOD(iPartner,2)==0)ChargeB=-1
            EventSign=-1
            IF(IsPair)EventSign=1
            Reactions%FamilySourceFactor(FamilyA,iReaction)=Reactions%FamilySourceFactor(FamilyA,iReaction)+ChargeA
            Reactions%FamilySourceFactor(FamilyB,iReaction)=Reactions%FamilySourceFactor(FamilyB,iReaction)+EventSign*ChargeB
          END DO
          END DO
        END DO
      END DO
      IF(CountPass==1)THEN
        nReactions=iReaction
        ALLOCATE(Reactions%Bins(2,nReactions),Reactions%IsPair(nReactions),Reactions%NumberWeights(nEnergy*nSpecies))
        ALLOCATE(Reactions%Process(nReactions),Reactions%EnergyPair(2,nReactions),Reactions%SpeciesChannel(nReactions))
        ALLOCATE(Reactions%FamilySourceFactor(3,nReactions),Reactions%PreserveGain(nReactions),Reactions%CoefficientWeight(nReactions))
        Reactions%NumberWeights=NumberWeights
        Reactions%FamilySourceFactor=0
      END IF
    END DO
    ! Validate immutable canonical indexing once. Process enumeration above
    ! is ordered, and pair reactions never preserve their creation coefficient.
    ! Consumers retain extent/state checks but do not rescan these arrays.
    Error=1
    IF((ANY(Reactions%Bins<1)).OR.(ANY(Reactions%Bins>nEnergy*nSpecies)))RETURN
    IF(ANY(Reactions%IsPair.AND.Reactions%PreserveGain))RETURN
    IF(nReactions>1)THEN
      IF(ANY(Reactions%Process(2:)<Reactions%Process(:nReactions-1)))RETURN
    END IF
    Error=4
    IF(.NOT.(ALL(IsFiniteCollisionInput(Reactions%CoefficientWeight))))RETURN
    IF(ANY(Reactions%CoefficientWeight<=0.0_DP))RETURN
    Error=0
  END SUBROUTINE InitializeCollisionReactions

  SUBROUTINE FinalizeCollisionReactions(Reactions)
    ! sec:processmap: release event topology and immutable quadrature weights.
    ! Reactions owns its integer/logical topology and native-unit weights; no output
    ! aliases input data. Safe for an uninitialized layout; restores empty extents.
    ! Called by the matching event initializer and application cleanup; no status.
    TYPE(CollisionReactionsType),INTENT(inout)::Reactions
    Reactions%nEnergy=0
    Reactions%nSpecies=0
    IF(ALLOCATED(Reactions%Bins))DEALLOCATE(Reactions%Bins)
    IF(ALLOCATED(Reactions%IsPair))DEALLOCATE(Reactions%IsPair)
    IF(ALLOCATED(Reactions%NumberWeights))DEALLOCATE(Reactions%NumberWeights)
    IF(ALLOCATED(Reactions%Process))DEALLOCATE(Reactions%Process)
    IF(ALLOCATED(Reactions%EnergyPair))DEALLOCATE(Reactions%EnergyPair)
    IF(ALLOCATED(Reactions%SpeciesChannel))DEALLOCATE(Reactions%SpeciesChannel)
    IF(ALLOCATED(Reactions%FamilySourceFactor))DEALLOCATE(Reactions%FamilySourceFactor)
    IF(ALLOCATED(Reactions%PreserveGain))DEALLOCATE(Reactions%PreserveGain)
    IF(ALLOCATED(Reactions%CoefficientWeight))DEALLOCATE(Reactions%CoefficientWeight)
  END SUBROUTINE FinalizeCollisionReactions

  PURE SUBROUTINE BalanceReactionCoefficients (IsPair, &
      PreserveGain, &
      StructuralZero, &
      RawGain, &
      RawLoss, &
      TargetValues, &
      Vacancies, &
      Gain, &
      Loss, &
      Error)

    ! Design processbalance/processmap. One canonical microscopic coefficient
    ! is preserved; the opposite coefficient uses the SAME discrete target.
    ! TargetValues/Vacancies are validated by the coefficient-array owner.
    ! StructuralZero selects the existing physical zero-support branches.
    ! A represented zero TargetValues numerator is also valid when both
    ! Denominator entries are positive. It does not remove the reaction.
    ! The scalar owner evaluates coefficient values directly. Only the
    ! array assembler's normal-range branch caches dimensionless ratios.
    LOGICAL, INTENT(in) :: IsPair, PreserveGain, StructuralZero(2)
    REAL(DP), INTENT(in) :: RawGain, RawLoss
    REAL(DP), INTENT(in) :: TargetValues(2), Vacancies(2)
    REAL(DP), INTENT(out) :: Gain, Loss
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: Numerator(3), Denominator(2)
    REAL(DP) :: ComputedValue

    Gain = 0.0_DP
    Loss = 0.0_DP

    Error = 1
    IF(MIN(RawGain,RawLoss,MINVAL(TargetValues),MINVAL(Vacancies)) < 0.0_DP)RETURN
    IF((MAXVAL(TargetValues) > 1.0_DP).OR.(MAXVAL(Vacancies) > 1.0_DP))RETURN
    IF((IsPair).AND.(PreserveGain))RETURN
    IF(ANY(StructuralZero .AND. TargetValues /= 0.0_DP))RETURN
    Error = 4
    IF(ANY(Vacancies <= 0.0_DP))RETURN
    Error=4
    Gain = RawGain
    Loss = RawLoss
    IF((.NOT.(IsPair)).AND.(ALL(TargetValues == 0.0_DP)))THEN
      ! eq:processbalance: equilibrium traffic vanishes in both directions.
      ! AssembleReactionCoefficients requires both raw coefficients on
      ! this branch. Retain their microscopic normalization, not a 0/0 ratio.
      Error = 0
      RETURN
    END IF
    IF((.NOT.(IsPair)).AND.((PreserveGain).AND.(TargetValues(1)==0.0_DP)))THEN
      ! sec:targetsupport: TargetValues(2)>0 here. Discrete balance
      ! requires Gain=0, while the caller supplies the finite microscopic
      ! RawLoss. The ordinary positive-target quotient cannot define it.
      Gain=0.0_DP
      Error=0
      RETURN
    END IF
    IF(ANY(StructuralZero))THEN
      ! StructuralZero selects the physical F0=0 branch supplied by the target owner.
      IF((IsPair).OR.((StructuralZero(1)).AND.(.NOT.(StructuralZero(2)))))THEN
        Gain = 0.0_DP

      ELSE IF((StructuralZero(2)).AND.(.NOT.(StructuralZero(1))))THEN
        Loss = 0.0_DP

      END IF
      Error = 0
      RETURN
    END IF
    IF(IsPair)THEN
      Numerator = [RawLoss,TargetValues]
      Denominator = Vacancies
    ELSE IF(PreserveGain)THEN
      Numerator = [RawGain,TargetValues(2),Vacancies(1)]
      Denominator = [Vacancies(2),TargetValues(1)]
    ELSE
      Numerator = [RawLoss,TargetValues(1),Vacancies(2)]
      Denominator = [Vacancies(1),TargetValues(2)]
    END IF

    ! eq:processbalance: retain the selected microscopic coefficient and
    ! evaluate its opposite on the actual represented target. A zero
    ! denominator remains unsupported; no value is invented for 0/0.
    IF(ANY(Denominator <= 0.0_DP))RETURN
    IF(ANY(Numerator(2:3) == 0.0_DP))THEN
      ComputedValue = 0.0_DP
      IF((IsPair).OR.(.NOT.(PreserveGain)))THEN
        Gain = ComputedValue
      ELSE
        Loss = ComputedValue
      END IF
      Error = 0
      RETURN
    END IF

    CALL ComputeBalancedValue(Numerator(1),ComputedValue,Error)
    IF(Error/=0)RETURN

    IF((IsPair).OR.(.NOT.(PreserveGain)))THEN
      Gain = ComputedValue

    ELSE
      Loss = ComputedValue

    END IF
    Error = 0

  CONTAINS
    PURE SUBROUTINE ComputeBalancedValue(RawCoefficient,Value,ValueError)
      ! eq:processbalance, ordinary- value association. RawCoefficient
      ! carries the canonical coefficient or its signed action; Value has the
      ! same units. TargetValues/Vacancies are positive on this branch.
      ! Choose multiplication order only to avoid an artificial intermediate
      ! range failure. No exponent decomposition, precision change or floor.
      ! ValueError=0 returns Value; ValueError=4 means the final coefficient
      ! is not representable. Callers must not use Value after that failure.
      REAL(DP),INTENT(in) :: RawCoefficient
      REAL(DP),INTENT(out) :: Value
      INTEGER,INTENT(out) :: ValueError
      REAL(DP) :: CoefficientMagnitude,FirstFactor,SecondFactor,LargeFactor,SmallFactor
      REAL(DP) :: TargetNumerator,TargetDenominator,VacancyRatio,ProductValue
      Value=0.0_DP
      ValueError=0
      IF(RawCoefficient==0.0_DP)RETURN
      CoefficientMagnitude=ABS(RawCoefficient)
      ValueError=4
      IF(IsPair)THEN
        FirstFactor=TargetValues(1)/Vacancies(1)
        SecondFactor=TargetValues(2)/Vacancies(2)
        LargeFactor=MAX(FirstFactor,SecondFactor)
        SmallFactor=MIN(FirstFactor,SecondFactor)
        IF(LargeFactor>1.0_DP)THEN
          IF(CoefficientMagnitude>HUGE(1.0_DP)/LargeFactor)THEN
            ! A factor below one can make the final coefficient finite even
            ! when multiplying by LargeFactor first would overflow.
            ! CoefficientMagnitude*LargeFactor already exceeds HUGE. If
            ! SmallFactor>=1, the final magnitude cannot decrease into the
            !  range. ValueError remains 4; this is not an accepted zero.
            IF(SmallFactor>=1.0_DP)RETURN
            ProductValue=CoefficientMagnitude*SmallFactor
            IF(ProductValue>HUGE(1.0_DP)/LargeFactor)RETURN
            Value=ProductValue*LargeFactor
          ELSE
            ProductValue=CoefficientMagnitude*LargeFactor
            IF(SmallFactor>1.0_DP)THEN
              IF(ProductValue>HUGE(1.0_DP)/SmallFactor)RETURN
            END IF
            Value=ProductValue*SmallFactor
          END IF
        ELSE
          Value=(CoefficientMagnitude*LargeFactor)*SmallFactor
        END IF
      ELSE
        IF(PreserveGain)THEN
          TargetNumerator=TargetValues(2)
          TargetDenominator=TargetValues(1)
          VacancyRatio=Vacancies(1)/Vacancies(2)
        ELSE
          TargetNumerator=TargetValues(1)
          TargetDenominator=TargetValues(2)
          VacancyRatio=Vacancies(2)/Vacancies(1)
        END IF
        IF(CoefficientMagnitude>=TINY(1.0_DP)/TargetNumerator)THEN
          ! The numerator product is normal. Multiplying before division
          ! avoids forming the possibly unrepresentable target ratio.
          ProductValue=CoefficientMagnitude*TargetNumerator
          IF(ProductValue>HUGE(1.0_DP)*TargetDenominator)RETURN
          Value=ProductValue/TargetDenominator
        ELSE
          ! A subnormal numerator product could erase a finite coefficient.
          ! Divide its smaller factor first. Their product is below TINY,
          ! so this quotient cannot overflow for positive  targets.
          SmallFactor=MIN(CoefficientMagnitude,TargetNumerator)
          LargeFactor=MAX(CoefficientMagnitude,TargetNumerator)
          Value=(SmallFactor/TargetDenominator)*LargeFactor
        END IF
        IF(VacancyRatio>1.0_DP)THEN
          IF(Value>HUGE(1.0_DP)/VacancyRatio)RETURN
        END IF
        Value=Value*VacancyRatio
      END IF
      Value=SIGN(Value,RawCoefficient)
      ValueError=0
    END SUBROUTINE ComputeBalancedValue

  END SUBROUTINE BalanceReactionCoefficients

  SUBROUTINE AssembleReactionCoefficients (Reactions, &
      Point, &
      RawGain, &
      RawLoss, &
      KnownGain, &
      KnownLoss, &
      StructuralZero, &
      Gain, &
      Loss, &
      Error, &
      FailedEvent_Option, &
      BalanceRatio_Option, &
      ReuseRatio_Option)

    ! Design eq:processbalance and process-specific F0=0/1 rules. Apply the SAME scalar
    ! balancer to every mapped process using this point's limited target.
    ! Raw coefficients ALREADY include their canonical event weights/units.
    ! No microscopic opacity/EOS routines or spectral integration is called here.
    ! KnownGain/KnownLoss explicitly describe generated raw directions;
    ! an unavailable opposite coefficient is not silently treated as zero.
    ! Positive targets require only their preserved coefficient. Structural
    ! F0=0 branches require the raw coefficients they retain. A floating-point
    ! underflow to zero does not itself establish physical zero support.
    !
    ! All coefficient arrays have nReactions entries. Only physical values
    ! are supplied to the solver. No per-reaction allocation or I/O occurs.
    TYPE(CollisionReactionsType),INTENT(in)::Reactions
    TYPE(CollisionPointType),INTENT(in)::Point
    REAL(DP),INTENT(in)::RawGain(:),RawLoss(:)
    LOGICAL,INTENT(in)::KnownGain(:),KnownLoss(:),StructuralZero(:)
    REAL(DP),INTENT(out)::Gain(:),Loss(:)
    INTEGER,INTENT(out)::Error
    INTEGER,INTENT(out),OPTIONAL::FailedEvent_Option
    ! Only normal-range fast events write/read cached ratios. Boundary or
    ! nonnormal-ratio events evaluate physical coefficients directly on every
    ! call and leave the unused cache entry untouched. The target determines
    ! this selection, so an identical target cannot change cache branches.
    ! Cached ratios belong to the coefficient workspace. Reuse is allowed
    ! only at identical target/vacancy vectors and the fixed event layout.
    REAL(DP),INTENT(inout),OPTIONAL :: BalanceRatio_Option(:)
    LOGICAL,INTENT(in),OPTIONAL :: ReuseRatio_Option
    LOGICAL :: ReuseRatio
    REAL(DP) :: EventBalanceRatio, &
      ComputedValue
    INTEGER :: FirstBin,SecondBin
    LOGICAL :: InteriorTarget,UseFastEvent
    INTEGER::nReactions,nBins,iReaction,ReactionBins(2)
    LOGICAL :: NeedGain, &
      NeedLoss, &
      TargetZero(2)
    REAL(DP) :: InputGain, &
      InputLoss
    Error=1
    Gain=0.0_DP
    Loss=0.0_DP
    IF(PRESENT(FailedEvent_Option))FailedEvent_Option=0
    IF((.NOT.(ALLOCATED(Reactions%Bins))).OR.((.NOT.(ALLOCATED(Reactions%IsPair))).OR.(.NOT.(ALLOCATED(Reactions%PreserveGain)))))RETURN
    IF((.NOT.(ALLOCATED(Point%TargetValues))).OR.(.NOT.(ALLOCATED(Point%Vacancies))))RETURN
    nReactions=SIZE(Reactions%IsPair)
    nBins=SIZE(Point%TargetValues)
    IF((SIZE(Point%Vacancies)/=nBins).OR.(SIZE(StructuralZero)/=nBins))RETURN
    IF((ANY(SHAPE(Reactions%Bins)/=[2,nReactions])).OR.(SIZE(Reactions%PreserveGain)/=nReactions))RETURN
    IF((SIZE(RawGain)/=nReactions).OR.((SIZE(RawLoss)/=nReactions).OR.((SIZE(KnownGain)/=nReactions).OR.(SIZE(KnownLoss)/=nReactions))))RETURN
    IF((SIZE(Gain)/=nReactions).OR.(SIZE(Loss)/=nReactions))RETURN
    ! Canonical Reactions is immutable after InitializeCollisionReactions;
    ! its bin indices and pair directions were checked there. Standalone
    ! scalar-layout callers without spectral extents retain the direct check.
    IF((Reactions%nEnergy>0).AND.(Reactions%nSpecies>0))THEN
      IF(nBins/=Reactions%nEnergy*Reactions%nSpecies)RETURN
    ELSE
      IF((ANY(Reactions%Bins<1)).OR.(ANY(Reactions%Bins>nBins)))RETURN
      IF(ANY(Reactions%IsPair.AND.Reactions%PreserveGain))RETURN
    END IF
    ReuseRatio=.FALSE.
    IF(PRESENT(ReuseRatio_Option))ReuseRatio=ReuseRatio_Option
    IF((ReuseRatio).AND.(.NOT.(PRESENT(BalanceRatio_Option))))RETURN
    IF(PRESENT(BalanceRatio_Option))THEN
      IF(SIZE(BalanceRatio_Option)/=nReactions)RETURN
    END IF
    ! eq:processbalance: validate the shared interior target once. Bins
    ! events keep the existing scalar branch/status handling below. This
    ! fast path uses the same ratios and complete product rule as that owner;
    ! it avoids constructing/validating identical two-bin target arrays for
    ! every process and material direction.
    InteriorTarget=ALL(Point%TargetValues>0.0_DP).AND.ALL(Point%TargetValues<=1.0_DP) &
      .AND.ALL(Point%Vacancies>0.0_DP).AND.ALL(Point%Vacancies<=1.0_DP).AND..NOT.ANY(StructuralZero)
    IF(InteriorTarget)InteriorTarget=MINVAL(Point%TargetValues)*MINVAL(Point%Vacancies)>=TINY(1.0_DP)
    DO iReaction=1,nReactions
      IF(PRESENT(FailedEvent_Option))FailedEvent_Option=iReaction
      ReactionBins=Reactions%Bins(:,iReaction)
      UseFastEvent=InteriorTarget
      IF((UseFastEvent).AND.(Reactions%IsPair(iReaction)))THEN
        EventBalanceRatio=(Point%TargetValues(ReactionBins(1))/Point%Vacancies(ReactionBins(1))) &
          *(Point%TargetValues(ReactionBins(2))/Point%Vacancies(ReactionBins(2)))
        UseFastEvent=EventBalanceRatio>=TINY(1.0_DP)
      END IF
      IF(UseFastEvent)THEN
        FirstBin=ReactionBins(1)
        SecondBin=ReactionBins(2)
        Error=4
        IF(Reactions%PreserveGain(iReaction))THEN
          IF(.NOT.(KnownGain(iReaction)))RETURN
          IF(RawGain(iReaction)<0.0_DP)RETURN
          Gain(iReaction)=RawGain(iReaction)
        ELSE
          IF(.NOT.(KnownLoss(iReaction)))RETURN
          IF(RawLoss(iReaction)<0.0_DP)RETURN
          Loss(iReaction)=RawLoss(iReaction)
        END IF
        IF(ReuseRatio)THEN
          EventBalanceRatio=BalanceRatio_Option(iReaction)
        ELSE IF(Reactions % IsPair(iReaction))THEN
          ! EventBalanceRatio was evaluated once by the normal-range test.
        ELSE IF(Reactions%PreserveGain(iReaction))THEN
          EventBalanceRatio=(Point%TargetValues(SecondBin)/Point%TargetValues(FirstBin)) &
            *(Point%Vacancies(FirstBin)/Point%Vacancies(SecondBin))
        ELSE
          EventBalanceRatio=(Point%TargetValues(FirstBin)/Point%TargetValues(SecondBin)) &
            *(Point%Vacancies(SecondBin)/Point%Vacancies(FirstBin))
        END IF
        IF(PRESENT(BalanceRatio_Option))BalanceRatio_Option(iReaction)=EventBalanceRatio
        IF(Reactions%PreserveGain(iReaction))THEN
          ComputedValue=Gain(iReaction)*EventBalanceRatio
        ELSE
          ComputedValue=Loss(iReaction)*EventBalanceRatio
        END IF
        IF(Reactions%PreserveGain(iReaction))THEN
          Loss(iReaction)=ComputedValue
        ELSE
          Gain(iReaction)=ComputedValue
        END IF
        CYCLE
      END IF
      TargetZero=StructuralZero(ReactionBins)
      NeedGain=Reactions%PreserveGain(iReaction)
      NeedLoss=.NOT.NeedGain
      IF(ANY(TargetZero))THEN
        IF(Reactions % IsPair(iReaction))THEN
          NeedGain=.FALSE.
          NeedLoss=.TRUE.
        ELSE IF(ALL(TargetZero))THEN
          NeedGain=.TRUE.
          NeedLoss=.TRUE.
        ELSE
          NeedGain=TargetZero(2)
          NeedLoss=TargetZero(1)
        END IF
      END IF
      IF((.NOT.(Reactions%IsPair(iReaction))).AND.(ALL(Point%TargetValues(ReactionBins)==0.0_DP)))THEN
        NeedGain=.TRUE.
        NeedLoss=.TRUE.
      ELSE IF((.NOT.(Reactions%IsPair(iReaction))).AND.((Reactions%PreserveGain(iReaction)).AND.(Point%TargetValues(ReactionBins(1))==0.0_DP)))THEN
        ! LFE/LFC zero-target production is zero; retain the independently
        ! evaluated microscopic loss, not an undefined canonical gain ratio.
        NeedGain=.FALSE.
        NeedLoss=.TRUE.
      END IF
      Error=4
      IF((NeedGain).AND.(.NOT.(KnownGain(iReaction))))RETURN
      IF((NeedLoss).AND.(.NOT.(KnownLoss(iReaction))))RETURN
      InputGain=0.0_DP
      InputLoss=0.0_DP
      IF(NeedGain)InputGain=RawGain(iReaction)
      IF(NeedLoss)InputLoss=RawLoss(iReaction)
        CALL BalanceReactionCoefficients(Reactions%IsPair(iReaction),Reactions%PreserveGain(iReaction),TargetZero, &
          RawGain=InputGain,RawLoss=InputLoss,TargetValues=Point%TargetValues(ReactionBins), &
          Vacancies=Point%Vacancies(ReactionBins),Gain=Gain(iReaction),Loss=Loss(iReaction),Error=Error)
      IF(Error/=0)RETURN
    END DO
    IF(PRESENT(FailedEvent_Option))FailedEvent_Option=0
    Error=0
  END SUBROUTINE AssembleReactionCoefficients

  PURE SUBROUTINE BalanceEmissionCoefficient (EmissionFactors, &
      TargetValue, &
      StructuralZero, &
      Chi, &
      Error)
    ! Canonical EmAb/EC normalization: j=PRODUCT(EmissionFactors), Chi=j/t.
    ! Factors remain separate so a tiny emissivity is never rounded to zero
    ! before division by a tiny limited target. The opacity/EOS routines/adapter supplies
    ! physical factors, e.g. EC number density, rate, normalized spectrum and
    ! unit conversion. This routine owns no EOS or microscopic formula.
    ! Error returns the numerical status; no target derivative is evaluated.
    REAL(DP), INTENT(in) :: EmissionFactors(:),TargetValue
    LOGICAL, INTENT(in) :: StructuralZero
    REAL(DP), INTENT(out) :: Chi
    INTEGER, INTENT(out) :: Error
    REAL(DP),ALLOCATABLE :: Factors(:),Terms(:)
    INTEGER :: iFactor,nFactors

    Chi=0.0_DP
    Error=1
    nFactors=SIZE(EmissionFactors)
    IF(nFactors<1)RETURN
    IF(.NOT.(ALL(IsFiniteCollisionInput(EmissionFactors))))RETURN
    IF(.NOT.(IsFiniteCollisionInput(TargetValue)))RETURN
    IF((ANY(EmissionFactors<0.0_DP)).OR.((TargetValue<0.0_DP).OR.(TargetValue>1.0_DP)))RETURN
    Error=4
    IF(StructuralZero)THEN
      ! An underflowed numerical target is NOT a structural zero. On an
      ! physical F0=0 condition, emissivity must vanish.
      IF(TargetValue/=0.0_DP)RETURN
      IF(.NOT.(ANY(EmissionFactors==0.0_DP)))RETURN
      Error=0
      RETURN
    END IF
    IF(TargetValue==0.0_DP)RETURN
    Chi =(PRODUCT(EmissionFactors)) /(PRODUCT([TargetValue]))
    Error = 0
  END SUBROUTINE BalanceEmissionCoefficient












  PURE SUBROUTINE AccumulateFamilySource(Contribution,SourceSum,SourceCorrection)
    ! Neumaier compensated addition for physical family-source
    ! contributions, in native per-baryon/time units. All three arguments
    ! and Combined are ordinary REAL(DP). SourceSum/SourceCorrection are
    ! disjoint local work values; final source is SourceSum+SourceCorrection.
    ! SourceCorrection recovers addition roundoff; it is not an uncertainty
    ! estimate, physical state, retained type or a precision backend.
    REAL(DP),INTENT(in) :: Contribution
    REAL(DP),INTENT(inout) :: SourceSum,SourceCorrection
    REAL(DP) :: Combined
    Combined=SourceSum+Contribution
    IF(ABS(SourceSum)>=ABS(Contribution))THEN
      SourceCorrection=SourceCorrection+((SourceSum-Combined)+Contribution)
    ELSE
      SourceCorrection=SourceCorrection+((Contribution-Combined)+SourceSum)
    END IF
    SourceSum=Combined
  END SUBROUTINE AccumulateFamilySource

  PURE SUBROUTINE AccumulateEmissionFamilySource &
    ( iBin,iFamily,Weight,Chi,TargetValue,Population,Departure, &
      TargetCoefficients,CoefficientCorrections,FamilySource,SourceCorrections )
    ! Design sec:netexchangegrouping, eq:sharedtargetsource. Weight is the
    ! signed number weight for iFamily (electron,muon,tau order). Chi has
    ! inverse-native-time units; TargetValue, Population and Departure are
    ! dimensionless. Departure is independently supplied Population-TargetValue.
    ! TargetCoefficients/CoefficientCorrections(3,nBins) and
    ! FamilySource/SourceCorrections(3) are disjoint caller-owned 
    ! physical sums, initialized to zero before this traversal. No cache
    ! survives a changed population, coefficient or limited equilibrium.
    ! Near equilibrium retain Departure; elsewhere retain Population
    ! separately and defer multiplication by TargetValue until finalization.
    ! The factor two is the exact Sterbenz subtraction interval, not a cap
    ! or convergence tolerance. No allocation, opacity query or mutation of
    ! the physical inputs. Caller validates shapes, indices and finite inputs.
    INTEGER,INTENT(in) :: iBin,iFamily
    REAL(DP),INTENT(in) :: Weight,Chi,TargetValue,Population,Departure
    REAL(DP),INTENT(inout) :: TargetCoefficients(:,:),CoefficientCorrections(:,:)
    REAL(DP),INTENT(inout) :: FamilySource(3),SourceCorrections(3)
    IF((Population>0.0_DP).AND.((TargetValue>0.0_DP).AND.((Population>=0.5_DP*TargetValue).AND.(TargetValue>=0.5_DP*Population))))THEN
      CALL AccumulateFamilySource((-Weight*Chi)*Departure, &
        FamilySource(iFamily),SourceCorrections(iFamily))
    ELSE
      CALL AccumulateFamilySource(Weight*Chi, &
        TargetCoefficients(iFamily,iBin),CoefficientCorrections(iFamily,iBin))
      CALL AccumulateFamilySource((-Weight*Chi)*Population, &
        FamilySource(iFamily),SourceCorrections(iFamily))
    END IF
  END SUBROUTINE AccumulateEmissionFamilySource

  SUBROUTINE AccumulateReactionFamilySource &
    ( Reactions,iReaction,Loss,TargetValues,Vacancies,Population,PhysicalVacancies,CurrentValue, &
      TargetCoefficients,CoefficientCorrections,FamilySource,SourceCorrections,PreserveProduction )
    ! Design eq:sharedtargetsource. Reactions supplies immutable process/bin
    ! topology and exact integer family charges. TargetValues, Vacancies,
    ! Population and PhysicalVacancies(2) have the reaction's stored bin
    ! order; Loss and CurrentValue include its native quadrature weights.
    ! CurrentValue is already evaluated by the canonical current owner.
    ! Loss-preserving IMD may share its second-bin limited equilibrium with
    ! EmAb. Other reactions and near-equilibrium/zero/range branches retain
    ! CurrentValue. No opacity, reconstruction of a rounded Gain, nonlinear
    ! solve, precision extension or acceptance modification occurs here.
    ! TargetCoefficients/CoefficientCorrections(3,nBins) and
    ! FamilySource/SourceCorrections(3) are disjoint physical sum work arrays;
    ! caller initializes and finalizes them once per family traversal.
    ! TINY/HUGE guards select only a representable normal factorization;
    ! they impose no new condition on the original physical current.
    ! Callers: ComputeCollisionSources and component SharedSources.
    TYPE(CollisionReactionsType),INTENT(in) :: Reactions
    INTEGER,INTENT(in) :: iReaction
    REAL(DP),INTENT(in) :: Loss,TargetValues(2),Vacancies(2),Population(2),PhysicalVacancies(2),CurrentValue
    REAL(DP),INTENT(inout) :: TargetCoefficients(:,:),CoefficientCorrections(:,:)
    REAL(DP),INTENT(inout) :: FamilySource(3),SourceCorrections(3)
    REAL(DP) :: ProductionCoefficient,AbsorptionCurrent,FamilyFactor
    INTEGER :: iFamily,iBin
    LOGICAL,INTENT(in) :: PreserveProduction
    LOGICAL :: FactorProduction,UseDeparture
    FactorProduction=.FALSE.
    IF(Reactions%Process(iReaction)==iProcess_IMD.AND..NOT.Reactions%PreserveGain(iReaction).AND..NOT.PreserveProduction)THEN
      UseDeparture=ALL(Population>0.0_DP.AND.TargetValues>0.0_DP &
        .AND.Population>=0.5_DP*TargetValues.AND.TargetValues>=0.5_DP*Population)
      IF((.NOT.(UseDeparture)).AND.((Loss>0.0_DP).AND.((ALL(TargetValues>0.0_DP)).AND.(ALL(Vacancies>0.0_DP)))))THEN
        ! Multiplication by a target cannot overflow. Exclude an underflowed
        ! intermediate before the later vacancy divisions could amplify it.
        IF(Loss>=TINY(Loss)/TargetValues(1))THEN
          ProductionCoefficient=Loss*TargetValues(1)
          IF(ProductionCoefficient<=HUGE(Loss)*Vacancies(1))THEN
            ProductionCoefficient=ProductionCoefficient/Vacancies(1)
            IF(ProductionCoefficient<=HUGE(Loss)*Vacancies(2))THEN
              ProductionCoefficient=ProductionCoefficient/Vacancies(2)
              ProductionCoefficient=(ProductionCoefficient*PhysicalVacancies(1))*PhysicalVacancies(2)
              FactorProduction=.TRUE.
            END IF
          END IF
        END IF
      END IF
    END IF
    IF(FactorProduction)THEN
      iBin=Reactions%Bins(2,iReaction)
      AbsorptionCurrent=(-Loss*Population(1))*Population(2)
      DO iFamily=1,3
        IF(Reactions%FamilySourceFactor(iFamily,iReaction)==0)CYCLE
        FamilyFactor=REAL(Reactions%FamilySourceFactor(iFamily,iReaction),DP)
        CALL AccumulateFamilySource(FamilyFactor*ProductionCoefficient, &
          TargetCoefficients(iFamily,iBin),CoefficientCorrections(iFamily,iBin))
        CALL AccumulateFamilySource(FamilyFactor*AbsorptionCurrent, &
          FamilySource(iFamily),SourceCorrections(iFamily))
      END DO
    ELSE
      DO iFamily=1,3
        IF(Reactions%FamilySourceFactor(iFamily,iReaction)==0)CYCLE
        FamilyFactor=REAL(Reactions%FamilySourceFactor(iFamily,iReaction),DP)
        CALL AccumulateFamilySource(FamilyFactor*CurrentValue,FamilySource(iFamily),SourceCorrections(iFamily))
      END DO
    END IF
  END SUBROUTINE AccumulateReactionFamilySource

  PURE SUBROUTINE FinalizeFamilySource &
    ( TargetValues,TargetCoefficients,CoefficientCorrections,FamilySource,SourceCorrections )
    ! Design sec:netexchangegrouping. Complete each signed coefficient sum
    ! BEFORE multiplying by the same stored TargetValues(iBin). Inputs have
    ! shapes (nBins),(3,nBins),(3,nBins); the disjoint inout vectors have
    ! shape (3), ordered electron,muon,tau, in native per-baryon/time units.
    ! Coefficients and corrections are read-only physical sums, not error
    ! estimates. No persistent compensated representation or extra precision
    ! is returned: FamilySource is the single- physical source and
    ! SourceCorrections is cleared. Called exactly once per traversal.
    REAL(DP),INTENT(in) :: TargetValues(:),TargetCoefficients(:,:),CoefficientCorrections(:,:)
    REAL(DP),INTENT(inout) :: FamilySource(3),SourceCorrections(3)
    INTEGER :: iBin,iFamily
    DO iBin=1,SIZE(TargetValues)
      DO iFamily=1,3
        CALL AccumulateFamilySource(TargetValues(iBin) &
          *(TargetCoefficients(iFamily,iBin)+CoefficientCorrections(iFamily,iBin)), &
          FamilySource(iFamily),SourceCorrections(iFamily))
      END DO
    END DO
    FamilySource=FamilySource+SourceCorrections
    SourceCorrections=0.0_DP
  END SUBROUTINE FinalizeFamilySource

  SUBROUTINE ComputeCollisionSources (Reactions, &
      Point, &
      Rates, &
      SourceNumber, &
      SourceFlux, &
      Error, &
      FamilySource_Option, &
      Production_Option, &
      Relaxation_Option, &
      AngularDamping_Option, &
      EnergyWeights_Option, &
      SourceInventory_Option, &
      NativeSource_Option, &
      NativeInventory_Option, &
      ActualCoefficients_Option, &
      OtherNumberSource_Option, &
      OtherFamilySource_Option, &
      ScatteringRateBound_Option, &
      NumberResponse_Option, &
      FamilyResponse_Option, &
      AngularPopulationResponse_Option, &
      MuonDestruction_Option,SourceByProcess_Option,SpectralSourceByProcess_Option)

    ! Design collision/processmap: assemble each canonical current once into
    ! both participating energy/species bins, with positive NumberWeights. Flux damping is the
    ! configured zeroth-angular-kernel model; no linear angular terms added.
    ! All output arrays are caller-owned; no allocation inside event loops.
    TYPE(CollisionReactionsType), INTENT(in) :: Reactions
    TYPE(CollisionPointType), INTENT(in) :: Point
    TYPE(CollisionRatesType), INTENT(in) :: Rates
    REAL(DP), INTENT(inout) :: SourceNumber(:), SourceFlux(:,:)
    LOGICAL :: GroupFamilyValues
    REAL(DP) :: TargetCoefficients(3,SIZE(SourceNumber)),CoefficientCorrections(3,SIZE(SourceNumber))
    INTEGER, INTENT(out) :: Error
    ! Same-traversal physical source by existing process index. Rows are
    ! e/mu/tau lepton exchange per baryon, comoving energy/specific mass,
    ! then orthonormal momentum/specific mass, all per native time. No
    ! process-specific finite increment or limiting transfer is inferred.
    REAL(DP),INTENT(out),OPTIONAL :: SourceByProcess_Option(7,nC)
    REAL(DP),INTENT(out),OPTIONAL :: SpectralSourceByProcess_Option(:,:,:) ! (4,nBins,nC)
    INTEGER :: iDiagnosticProcess
    REAL(DP) :: ProcessAngularOpacity

    ! Direct integrated radiation-family source (e,mu,tau). Contract exact
    ! integer charges before spectral divisions.
    REAL(DP),INTENT(inout),OPTIONAL::FamilySource_Option(3)
    LOGICAL,INTENT(in),OPTIONAL::ActualCoefficients_Option
    ! Read-only reference and output values must have distinct ownership.
    LOGICAL :: ActualCoefficients
    REAL(DP) :: FamilyCorrection(3)
    REAL(DP) :: IntegratedValue,Terms(2)
    REAL(DP) :: OldValue
    INTEGER::iFamily,iSpecies,FamilyCharge
    ! Design scalar/angular sources and fixed scales. Optional values come
    ! from this SAME traversal, never from a second coefficient query. They
    ! do not replace stable currents with the cancellation-prone p-lambda*f.
    ! These outputs are physical values from this same source evaluation.
    REAL(DP),INTENT(out),OPTIONAL::Production_Option(:),Relaxation_Option(:),AngularDamping_Option(:)
    ! sec:coupledanderson: values used by the conservative scalar iteration.
    ! OtherNumberSource_Option(nBins) and OtherFamilySource_Option(3) contain
    ! only NNS/NES/Pair/NuPair/Brem/NMS/LFE/LFC/IMD, from these SAME currents.
    ! ScatteringRateBound_Option(nBins) sums MAX(Gain,Loss)/NumberWeights;
    ! its maximum sets the actual common relaxation, not an error estimate.
    ! These optional outputs are values-only, with no aliases to source arrays.
    REAL(DP),INTENT(out),OPTIONAL :: OtherNumberSource_Option(:),OtherFamilySource_Option(3)
    REAL(DP),INTENT(out),OPTIONAL :: ScatteringRateBound_Option(:)
    ! sec:coupledimplicitblock: frozen-coefficient population response from
    ! this SAME source traversal. All three outputs occur together, with
    ! shapes (nBins,nBins), (3,nBins), (2,nReactions). NumberResponse_Option
    ! differentiates SourceNumber w.r.t. Point%Occupations at fixed target,
    ! coefficients and flux. FamilyResponse_Option contracts exact integer
    ! charges before division. AngularPopulationResponse_Option stores each
    ! bin's damping derivative w.r.t. its partner population, before division
    ! by Reactions%NumberWeights. Pair rows are ordered as Reactions%Bins.
    ! Only value-only, actual-population queries support these outputs.
    ! Caller arrays must not alias source, point or other outputs. No cache
    ! survives a changed point/coefficient record. Used by coupled Anderson;
    ! no EOS, opacity or limited-equilibrium derivatives are evaluated.
    REAL(DP), INTENT(out), OPTIONAL :: NumberResponse_Option(:,:),FamilyResponse_Option(:,:)
    REAL(DP), INTENT(out), OPTIONAL :: AngularPopulationResponse_Option(:,:)
    ! sec:coupledmaterialresponse: positive charged-muon destruction per
    ! native time and baryon, ordered EmAb, LFE+LFC+IMD. Values only, from
    ! this traversal and actual bounded populations; no source mutation.
    ! LFE destroys charged muons in Loss; LFC/IMD in Gain. Canonical spectral
    ! weights are already included; EmAb still uses Reactions%NumberWeights.
    REAL(DP), INTENT(out), OPTIONAL :: MuonDestruction_Option(2)
    LOGICAL :: NeedNumberResponse

    ! Scalar production and angular damping for each participating bin.
    ! ProductionNumerator is the already evaluated gain contribution for
    ! each reaction bin, before division by its NumberWeights. Reuse the
    ! identical products in angular damping and scalar production.
    REAL(DP) :: ProductionValue,DampingValue,ProductionNumerator(2)
    ! Native energy units: the same fixed EnergyWeights/NumberWeights ratio
    ! for each flattened energy/species bin, reused in every reaction.
    REAL(DP)::EnergyPerBin(SIZE(SourceNumber))
    ! Sum scalar angular damping once; its vector product is bin-local.
    ! TotalDamping has inverse-native-length units.
    REAL(DP) :: TotalDamping(SIZE(SourceNumber))
    ! acceptanceexact absolute comoving source inventory, ordered
    ! (electron,muon,tau,energy,momentum1:3). Exact integer family charges
    ! are contracted BEFORE absolute values. EnergyWeights_Option and
    ! SourceInventory_Option accompany direct-family outputs. No arithmetic
    ! error estimates are formed or propagated by this source traversal.
    REAL(DP),INTENT(in),OPTIONAL::EnergyWeights_Option(:)
    REAL(DP),INTENT(out),OPTIONAL::SourceInventory_Option(7)
    REAL(DP) :: InventoryTerms(7,2),InventoryValue
    INTEGER::iMoment,iComponent
    ! Direct native source rows, ordered e,mu,tau,energy,p1:3. These use the
    ! same reaction currents, without another opacity or source evaluation.
    REAL(DP),INTENT(inout),OPTIONAL::NativeSource_Option(7)
    ! Search S_J inventory combines each event's native energy factor before
    ! taking its absolute value. This differs from the final reference source
    ! inventory, which retains the separate bin energy contributions.
    REAL(DP),INTENT(out),OPTIONAL::NativeInventory_Option(7)
    REAL(DP)::NativeEnergyTerm
    REAL(DP) :: CurrentDerivative(2), &
      EnergyFactor, &
      LocalValue
    REAL(DP) :: NativeTerms(2), &
      RowFactor
    INTEGER :: iColumn, &
      PartnerBin
    LOGICAL :: NeedNative
    LOGICAL :: NeedFamily, &
      NeedFamilyEvents, &
      NeedDamping, &
      NeedInventory
    REAL(DP) :: CurrentValue, &
      EventSign
    REAL(DP) :: Population(2), &
      ActualVacancy(2)
    REAL(DP) :: Damping(2), &
      Gain, &
      Loss
    INTEGER :: nBins, nReactions, iReaction, iA, iB, iReactionBin, iBin
      SourceNumber=0.0_DP
      SourceFlux=0.0_DP
    Error=1
    ActualCoefficients=.TRUE.
    IF(PRESENT(ActualCoefficients_Option))ActualCoefficients=ActualCoefficients_Option
    NeedNative=PRESENT(NativeSource_Option)
    IF(PRESENT(NativeInventory_Option))NativeInventory_Option=0.0_DP
    IF(PRESENT(NativeSource_Option))NativeSource_Option=0.0_DP
    IF((NeedNative).AND.(.NOT.(PRESENT(NativeSource_Option))))RETURN
    NeedInventory=PRESENT(SourceInventory_Option)
    IF(PRESENT(NativeInventory_Option))THEN
      IF((.NOT.(NeedNative)).OR.(.NOT.(NeedInventory)))RETURN
    END IF
    IF(PRESENT(SourceInventory_Option))SourceInventory_Option=0.0_DP
    IF(NeedInventory)THEN
      IF(.NOT.((PRESENT(EnergyWeights_Option)).AND.(PRESENT(SourceInventory_Option))))RETURN
    END IF
    NeedDamping=PRESENT(Production_Option).OR.PRESENT(Relaxation_Option).OR.PRESENT(AngularDamping_Option)
    IF(PRESENT(Production_Option))Production_Option=0.0_DP
    IF(PRESENT(Relaxation_Option))Relaxation_Option=0.0_DP
    IF(PRESENT(AngularDamping_Option))AngularDamping_Option=0.0_DP
    IF(NeedDamping)THEN
      IF(.NOT.((PRESENT(Production_Option)).AND.((PRESENT(Relaxation_Option)).AND.(PRESENT(AngularDamping_Option)))))RETURN
    END IF
    NeedFamily=PRESENT(FamilySource_Option)
    IF(PRESENT(FamilySource_Option))FamilySource_Option=0.0_DP
    IF(NeedFamily)THEN
      IF(.NOT.(PRESENT(FamilySource_Option)))RETURN
      IF(.NOT.(ALLOCATED(Reactions%FamilySourceFactor)))RETURN
      IF((Reactions%nEnergy<1).OR.((Reactions%nSpecies<2).OR.(Reactions%nSpecies>6)))RETURN
    END IF
    IF((NeedInventory).AND.(.NOT.(NeedFamily)))RETURN
    IF((NeedNative).OR.(NeedInventory))THEN
      IF((.NOT.(PRESENT(EnergyWeights_Option))).OR.(.NOT.(NeedFamily)))RETURN
    END IF

    IF((.NOT.(ALLOCATED(Reactions % Bins))).OR.((.NOT.(ALLOCATED(Reactions % IsPair))).OR.(.NOT.(ALLOCATED(Reactions % NumberWeights)))))RETURN
    IF((.NOT.(ALLOCATED(Point % TargetValues))).OR.((.NOT.(ALLOCATED(Point % Vacancies))).OR.((.NOT.(ALLOCATED(Point % Departures))).OR.(.NOT.(ALLOCATED(Point % Flux))))))RETURN
    IF((.NOT.(ALLOCATED(Rates % Chi))).OR.((.NOT.(ALLOCATED(Rates % Sigma))).OR.((.NOT.(ALLOCATED(Rates % Gain))).OR.(.NOT.(ALLOCATED(Rates % Loss))))))RETURN
    nBins=SIZE(Reactions % NumberWeights)
    IF(PRESENT(OtherNumberSource_Option))THEN
      IF(SIZE(OtherNumberSource_Option)/=nBins)RETURN
      OtherNumberSource_Option=0.0_DP
    END IF
    IF(PRESENT(OtherFamilySource_Option))THEN
      IF(.NOT.(NeedFamily))RETURN
      OtherFamilySource_Option=0.0_DP
    END IF
    IF(PRESENT(ScatteringRateBound_Option))THEN
      IF(SIZE(ScatteringRateBound_Option)/=nBins)RETURN
      ScatteringRateBound_Option=0.0_DP
    END IF

    IF(NeedInventory)THEN
      IF(SIZE(EnergyWeights_Option)/=nBins)RETURN
      IF(ANY(EnergyWeights_Option<=0.0_DP))RETURN
    END IF
    IF(NeedDamping)THEN
      IF((SIZE(Production_Option)/=nBins).OR.((SIZE(Relaxation_Option)/=nBins).OR.(SIZE(AngularDamping_Option)/=nBins)))RETURN
    END IF
      IF((.NOT.(ALLOCATED(Point%Occupations))).OR.(.NOT.(ALLOCATED(Point%ActualVacancies))))RETURN
      IF((SIZE(Point%Occupations)/=nBins).OR.(SIZE(Point%ActualVacancies)/=nBins))RETURN
      ! Each actual population is shared by many reactions. Validate its
      ! damping domain once, rather than once for every incident reaction.
      IF((NeedDamping).AND.(SIZE(Reactions%IsPair)>0))THEN
        IF((ANY(Point%Occupations<0.0_DP)).OR.(ANY(Point%Occupations>1.0_DP)))RETURN
        IF((ANY(Point%ActualVacancies<0.0_DP)).OR.(ANY(Point%ActualVacancies>1.0_DP)))RETURN
      END IF
    nReactions=SIZE(Reactions % IsPair)
    GroupFamilyValues=.FALSE.
    IF(NeedFamily)THEN
      ! Process order belongs to InitializeCollisionReactions. Keep
      ! the established no-IMD value path unchanged and avoid extra sums.
      IF(nReactions>0)GroupFamilyValues=Reactions%Process(nReactions)==iProcess_IMD
    END IF
    IF(GroupFamilyValues)THEN
      TargetCoefficients=0.0_DP
      CoefficientCorrections=0.0_DP
      FamilyCorrection=0.0_DP
    END IF
    NeedNumberResponse=PRESENT(NumberResponse_Option).OR.PRESENT(FamilyResponse_Option) &
                        .OR.PRESENT(AngularPopulationResponse_Option)
    IF(NeedNumberResponse)THEN
      IF(.NOT.((PRESENT(NumberResponse_Option)).AND.((PRESENT(FamilyResponse_Option)).AND.(PRESENT(AngularPopulationResponse_Option)))))RETURN
      IF(.NOT.(NeedFamily))RETURN
      IF((ANY(SHAPE(NumberResponse_Option)/=[nBins,nBins])).OR.((ANY(SHAPE(FamilyResponse_Option)/=[3,nBins])).OR.(ANY(SHAPE(AngularPopulationResponse_Option)/=[2,nReactions]))))RETURN
      NumberResponse_Option=0.0_DP
      FamilyResponse_Option=0.0_DP
      AngularPopulationResponse_Option=0.0_DP
    END IF
    IF(nReactions>0)THEN
      IF(.NOT.(ALLOCATED(Reactions%PreserveGain)))RETURN
      IF(SIZE(Reactions%PreserveGain)/=nReactions)RETURN
    END IF
    IF((nBins<1).OR.(ANY(SHAPE(Reactions % Bins)/=[2,nReactions])))RETURN
    IF(NeedFamily)THEN
      IF(Reactions%nEnergy*Reactions%nSpecies/=nBins)RETURN
      IF(ANY(SHAPE(Reactions%FamilySourceFactor)/=[3,nReactions]))RETURN
    END IF
    NeedFamilyEvents=.FALSE.
    ! InitializeCollisionReactions orders NNS through IMD. Only the
    ! final flavor-changing processes have nonzero FamilySourceFactor, so
    ! their presence follows from the final reaction without a full scan.
    IF((NeedFamily).AND.(nReactions>0)) NeedFamilyEvents=ANY(Reactions%FamilySourceFactor(:,nReactions)/=0)
    IF((SIZE(SourceNumber)/=nBins).OR.(ANY(SHAPE(SourceFlux)/=[3,nBins])))RETURN
    IF((SIZE(Point % TargetValues)/=nBins).OR.((SIZE(Point % Vacancies)/=nBins).OR.((SIZE(Point % Departures)/=nBins).OR.(ANY(SHAPE(Point % Flux)/=[3,nBins])))))RETURN
    IF((SIZE(Rates % Chi)/=nBins).OR.((SIZE(Rates % Sigma)/=nBins).OR.((SIZE(Rates % Gain)/=nReactions).OR.(SIZE(Rates % Loss)/=nReactions))))RETURN
      ! Canonical index ranges and positive NumberWeights belong to the
      ! immutable layout validated by InitializeCollisionReactions.
      IF(Reactions%nEnergy*Reactions%nSpecies/=nBins)RETURN
    IF((ANY(Rates % Chi<0.0_DP)).OR.(ANY(Rates % Sigma<0.0_DP)))RETURN
    IF((NeedDamping).OR.(NeedInventory))THEN
      IF((ANY(Rates%Gain<0.0_DP)).OR.(ANY(Rates%Loss<0.0_DP)))RETURN
    END IF
    IF(PRESENT(MuonDestruction_Option)) MuonDestruction_Option=0.0_DP
    IF(PRESENT(SourceByProcess_Option))THEN
      IF(.NOT.PRESENT(EnergyWeights_Option))RETURN
      IF(.NOT.ALLOCATED(Rates%SigmaByProcess))RETURN
      SourceByProcess_Option=0.0_DP
      IF(.NOT.PRESENT(SpectralSourceByProcess_Option))RETURN
      IF(ANY(SHAPE(SpectralSourceByProcess_Option)/=[4,nBins,nC]))RETURN
      SpectralSourceByProcess_Option=0.0_DP
    END IF
    TotalDamping=Rates%Chi+Rates%Sigma
    IF(NeedNative)EnergyPerBin=EnergyWeights_Option/Reactions%NumberWeights
    DO iBin=1,nBins
      IF(PRESENT(MuonDestruction_Option))THEN
        iSpecies=(iBin-1)/Reactions%nEnergy+1
        IF((iSpecies==3).OR.(iSpecies==4)) MuonDestruction_Option(1)=MuonDestruction_Option(1) +Reactions%NumberWeights(iBin)*(Rates%Chi(iBin)*Point%TargetValues(iBin))*Point%ActualVacancies(iBin)
      END IF
      IF(NeedDamping)THEN
        Production_Option(iBin) =PRODUCT([Rates%Chi(iBin),Point%TargetValues(iBin)])
        Error = 0
        Relaxation_Option(iBin)=Rates%Chi(iBin)
      END IF
      IF(NeedInventory)THEN
        InventoryTerms=0.0_DP
      END IF

      IF(NeedFamily)THEN
        iSpecies=(iBin-1)/Reactions%nEnergy+1
        iFamily=(iSpecies+1)/2
        FamilyCharge=1
        IF(MOD(iSpecies,2)==0)FamilyCharge=-1
          IntegratedValue =PRODUCT([-REAL(FamilyCharge,DP)*Reactions%NumberWeights(iBin),Rates%Chi(iBin), &
                                    Point%Departures(iBin)])
          Error = 0
        IF(NeedInventory)THEN
          InventoryTerms(iFamily,1)=ABS(IntegratedValue)
        END IF
        OldValue=FamilySource_Option(iFamily)
        IF(GroupFamilyValues)THEN
          CALL AccumulateEmissionFamilySource(iBin,iFamily, &
                                                     REAL(FamilyCharge,DP)*Reactions%NumberWeights(iBin),Rates%Chi(iBin), &
                                                     Point%TargetValues(iBin),Point%Occupations(iBin),Point%Departures(iBin), &
                                                     TargetCoefficients,CoefficientCorrections,FamilySource_Option,FamilyCorrection)
        ELSE
          FamilySource_Option(iFamily)=OldValue+IntegratedValue
        END IF
      END IF
      SourceNumber(iBin)=-Rates % Chi(iBin)*Point % Departures(iBin)
      IF(PRESENT(SourceByProcess_Option))THEN
        SpectralSourceByProcess_Option(1,iBin,iC_EmAb)=SourceNumber(iBin)
        SourceByProcess_Option(iFamily,iC_EmAb)=SourceByProcess_Option(iFamily,iC_EmAb)+IntegratedValue
        SourceByProcess_Option(4,iC_EmAb)=SourceByProcess_Option(4,iC_EmAb) &
          +EnergyWeights_Option(iBin)*SourceNumber(iBin)
      END IF
      IF(NeedNumberResponse)THEN
        NumberResponse_Option(iBin,iBin)=-Rates%Chi(iBin)
        FamilyResponse_Option(iFamily,iBin)=-REAL(FamilyCharge,DP)*Reactions%NumberWeights(iBin)*Rates%Chi(iBin)
      END IF
      IF(NeedNative)THEN
          NativeTerms(2) =PRODUCT([EnergyWeights_Option(iBin),SourceNumber(iBin)])
          Error = 0
          NativeTerms(1)=NativeSource_Option(4)
          LocalValue = SUM(NativeTerms)

          Error = 0
          NativeSource_Option(4)=LocalValue
      END IF
      IF(NeedInventory)THEN
        InventoryTerms(4,1) =PRODUCT([EnergyWeights_Option(iBin),Rates%Chi(iBin), &
                                      ABS(Point%Departures(iBin))])
        Error = 0
        DO iMoment=1,7
          InventoryValue = SUM([SourceInventory_Option(iMoment),InventoryTerms(iMoment,1)])

          Error = 0
          SourceInventory_Option(iMoment)=InventoryValue
          IF(PRESENT(NativeInventory_Option))THEN
            InventoryValue = SUM([NativeInventory_Option(iMoment),InventoryTerms(iMoment,1)])

            Error = 0
            NativeInventory_Option(iMoment)=InventoryValue
          END IF
        END DO
      END IF
    END DO
    DO iReaction=1,nReactions
      IF((NeedInventory).AND.(NeedFamilyEvents))THEN
        InventoryTerms(1:3,1)=0.0_DP
      END IF
      iA=Reactions % Bins(1,iReaction)
      iB=Reactions % Bins(2,iReaction)
      Gain=Rates % Gain(iReaction)
      Loss=Rates % Loss(iReaction)


        Population=Point%Occupations([iA,iB])
        ActualVacancy=Point%ActualVacancies([iA,iB])
          ! The ordinary coupled iteration has no finite-reference anchor.
          ! Reuse the same current owner directly, and the actual populations
          ! already gathered above, without rebuilding a reference call.
          CALL ComputeInitialReactionCurrent(Reactions%IsPair(iReaction),Reactions%PreserveGain(iReaction), &
                                                 Gain,Loss,Point%TargetValues([iA,iB]),Point%Vacancies([iA,iB]), &
                                                 Population,ActualVacancy,Point%Departures([iA,iB]),CurrentValue,Error)

      IF(Error/=0)RETURN
      EventSign=1.0_DP
      IF(.NOT.Reactions%IsPair(iReaction))EventSign=-1.0_DP
      IF(PRESENT(SourceByProcess_Option))THEN
        iDiagnosticProcess=CollisionProcessIndex(Reactions%Process(iReaction))
        SpectralSourceByProcess_Option(1,iA,iDiagnosticProcess)= &
          SpectralSourceByProcess_Option(1,iA,iDiagnosticProcess)+CurrentValue/Reactions%NumberWeights(iA)
        SpectralSourceByProcess_Option(1,iB,iDiagnosticProcess)= &
          SpectralSourceByProcess_Option(1,iB,iDiagnosticProcess)+EventSign*CurrentValue/Reactions%NumberWeights(iB)
        SourceByProcess_Option(1:3,iDiagnosticProcess)=SourceByProcess_Option(1:3,iDiagnosticProcess) &
          +REAL(Reactions%FamilySourceFactor(:,iReaction),DP)*CurrentValue
        SourceByProcess_Option(4,iDiagnosticProcess)=SourceByProcess_Option(4,iDiagnosticProcess) &
          +(EnergyPerBin(iA)+EventSign*EnergyPerBin(iB))*CurrentValue
      END IF
      IF(NeedFamilyEvents)THEN
        IF(GroupFamilyValues)CALL AccumulateReactionFamilySource(Reactions,iReaction,Loss, &
                                                                   Point%TargetValues([iA,iB]),Point%Vacancies([iA,iB]),Population,ActualVacancy,CurrentValue, &
                                                                        TargetCoefficients,CoefficientCorrections,FamilySource_Option,FamilyCorrection,Rates%PreserveIMDProduction)
        DO iFamily=1,3
          IF(Reactions%FamilySourceFactor(iFamily,iReaction)==0)CYCLE
          FamilyCharge=Reactions%FamilySourceFactor(iFamily,iReaction)
          IF(NeedInventory)THEN
            InventoryTerms(iFamily,1) =PRODUCT([ABS(REAL(FamilyCharge,DP)),ABS(CurrentValue)])
            Error = 0
          END IF
          OldValue=FamilySource_Option(iFamily)
          IF(.NOT.(GroupFamilyValues))FamilySource_Option(iFamily)=OldValue+REAL(FamilyCharge,DP)*CurrentValue
          IF(PRESENT(OtherFamilySource_Option))OtherFamilySource_Option(iFamily)=OtherFamilySource_Option(iFamily) +REAL(FamilyCharge,DP)*CurrentValue

        END DO
      END IF
      IF(Reactions % IsPair(iReaction))THEN
        EventSign=1.0_DP
        ProductionNumerator=Gain*ActualVacancy(2:1:-1)
        Damping=ProductionNumerator+Loss*Population(2:1:-1)
      ELSE
        EventSign=-1.0_DP
        ProductionNumerator=[Gain*Population(2),Loss*Population(1)]
        Damping(1)=ProductionNumerator(1)+Loss*ActualVacancy(2)
        Damping(2)=Gain*ActualVacancy(1)+ProductionNumerator(2)
      END IF
      IF(PRESENT(MuonDestruction_Option))THEN
        ! sec:coupledmaterialresponse; reuse the positive production products
        ! already needed by the actual source. Existing Process mapping is
        ! 7=LFE, 8=LFC, 9=IMD. LFE destroys charged muons in Loss; LFC/IMD
        ! destroy them in Gain, including their charge-conjugate reactions.
        SELECT CASE(Reactions%Process(iReaction))
        CASE(iProcess_LFE)
          MuonDestruction_Option(2)=MuonDestruction_Option(2)+ProductionNumerator(2)*ActualVacancy(2)
        CASE(iProcess_LFC,iProcess_IMD)
          MuonDestruction_Option(2)=MuonDestruction_Option(2)+ProductionNumerator(1)*ActualVacancy(1)
        END SELECT
      END IF

      IF(NeedNumberResponse)THEN
        CurrentDerivative=[-Damping(1),-EventSign*Damping(2)]
        AngularPopulationResponse_Option(:,iReaction)=[EventSign*(Loss-Gain),Loss-Gain]
        DO iColumn=1,2
          PartnerBin=Reactions%Bins(iColumn,iReaction)
          DO iFamily=1,3
            FamilyCharge=Reactions%FamilySourceFactor(iFamily,iReaction)
            IF(FamilyCharge==0)CYCLE
            FamilyResponse_Option(iFamily,PartnerBin)=FamilyResponse_Option(iFamily,PartnerBin) &
                                                       +REAL(FamilyCharge,DP)*CurrentDerivative(iColumn)
          END DO
          ! Combine coincident indices BEFORE numerical accumulation. A
          ! same-bin transfer has exactly zero number response and current.
          IF(iA==iB)THEN
            RowFactor=1.0_DP+EventSign
            IF(RowFactor==0.0_DP)CYCLE
            NumberResponse_Option(iA,PartnerBin)=NumberResponse_Option(iA,PartnerBin) &
                                                  +RowFactor*CurrentDerivative(iColumn)/Reactions%NumberWeights(iA)
          ELSE
            NumberResponse_Option(iA,PartnerBin)=NumberResponse_Option(iA,PartnerBin) &
                                                  +CurrentDerivative(iColumn)/Reactions%NumberWeights(iA)
            NumberResponse_Option(iB,PartnerBin)=NumberResponse_Option(iB,PartnerBin) &
                                                  +EventSign*CurrentDerivative(iColumn)/Reactions%NumberWeights(iB)
          END IF
        END DO
      END IF
      IF(NeedNative)EnergyFactor=EnergyPerBin(iA)+EventSign*EnergyPerBin(iB)
      IF(PRESENT(NativeInventory_Option))THEN
        NativeEnergyTerm =PRODUCT([ABS(EnergyFactor),ABS(CurrentValue)])
        Error = 0
        InventoryValue = SUM([NativeInventory_Option(4),NativeEnergyTerm])

        Error = 0
        NativeInventory_Option(4)=InventoryValue
      END IF
      IF(NeedNative)THEN
          NativeTerms(2) =PRODUCT([EnergyFactor,CurrentValue])
          Error = 0
          NativeTerms(1)=NativeSource_Option(4)
          LocalValue = SUM(NativeTerms)

          Error = 0
          NativeSource_Option(4)=LocalValue
      END IF
        SourceNumber(iA)=SourceNumber(iA)+CurrentValue/Reactions % NumberWeights(iA)
        SourceNumber(iB)=SourceNumber(iB)+EventSign*CurrentValue/Reactions % NumberWeights(iB)
        IF(PRESENT(OtherNumberSource_Option))THEN
          OtherNumberSource_Option(iA)=OtherNumberSource_Option(iA)+CurrentValue/Reactions%NumberWeights(iA)
          OtherNumberSource_Option(iB)=OtherNumberSource_Option(iB)+EventSign*CurrentValue/Reactions%NumberWeights(iB)
        END IF
        IF(PRESENT(ScatteringRateBound_Option))THEN
          ScatteringRateBound_Option(iA)=ScatteringRateBound_Option(iA)+MAX(Gain,Loss)/Reactions%NumberWeights(iA)
          ScatteringRateBound_Option(iB)=ScatteringRateBound_Option(iB)+MAX(Gain,Loss)/Reactions%NumberWeights(iB)
        END IF

      DO iReactionBin=1,2
        iBin=Reactions % Bins(iReactionBin,iReaction)
        IF(NeedInventory)THEN
          InventoryTerms(4,iReactionBin) =(PRODUCT([EnergyWeights_Option(iBin),ABS(CurrentValue)])) / &
                                        (PRODUCT([Reactions%NumberWeights(iBin)]))
          Error = 0
        END IF
        DampingValue=Damping(iReactionBin)/Reactions%NumberWeights(iBin)
        IF(NeedDamping)THEN
          Terms(1) = SUM([Relaxation_Option(iBin),DampingValue])

          Error = 0
          Relaxation_Option(iBin)=Terms(1)
          ProductionValue=ProductionNumerator(iReactionBin)/Reactions%NumberWeights(iBin)
          Error=0
          IF(Error/=0)RETURN
          Terms(1) = SUM([Production_Option(iBin),ProductionValue])

          Error = 0
          Production_Option(iBin)=Terms(1)
        END IF
        IF(PRESENT(SourceByProcess_Option))THEN
          SourceByProcess_Option(5:7,iDiagnosticProcess)=SourceByProcess_Option(5:7,iDiagnosticProcess) &
            -EnergyWeights_Option(iBin)*DampingValue*Point%Flux(:,iBin)
          SpectralSourceByProcess_Option(2:4,iBin,iDiagnosticProcess)= &
            SpectralSourceByProcess_Option(2:4,iBin,iDiagnosticProcess)-DampingValue*Point%Flux(:,iBin)
        END IF
        TotalDamping(iBin)=TotalDamping(iBin)+DampingValue
      END DO
      IF(NeedInventory)THEN
        ! A reaction's number current contributes only family entries in
        ! column1 and energy in both columns. Momentum inventories are added
        ! below from the angular loss. Preserve the order within each row.
        IF(NeedFamilyEvents)THEN
          DO iFamily=1,3
            IF(InventoryTerms(iFamily,1)==0.0_DP)CYCLE
            SourceInventory_Option(iFamily)=SourceInventory_Option(iFamily)+InventoryTerms(iFamily,1)
            IF(PRESENT(NativeInventory_Option)) &
              NativeInventory_Option(iFamily)=NativeInventory_Option(iFamily)+InventoryTerms(iFamily,1)
          END DO
        END IF
        DO iReactionBin=1,2
          IF(InventoryTerms(4,iReactionBin)==0.0_DP)CYCLE
          SourceInventory_Option(4)=SourceInventory_Option(4)+InventoryTerms(4,iReactionBin)
        END DO
      END IF
    END DO
    ! AngularDamping_Option and TotalDamping have identical initial values
    ! and identical reaction additions. Store the one actual accumulation.
    IF(NeedDamping)AngularDamping_Option=TotalDamping
    ! Zeroth-angular collision model: the full flux source is local scalar
    ! damping. Keep direct pairwise number, family and energy contractions above.
    DO iBin=1,nBins
      SourceFlux(:,iBin)=-TotalDamping(iBin)*Point%Flux(:,iBin)
      IF(PRESENT(SourceByProcess_Option))THEN
        DO iDiagnosticProcess=1,nC
          ProcessAngularOpacity=Rates%SigmaByProcess(iBin,iDiagnosticProcess)
          IF(iDiagnosticProcess==iC_EmAb)ProcessAngularOpacity=ProcessAngularOpacity+Rates%Chi(iBin)
          SourceByProcess_Option(5:7,iDiagnosticProcess)=SourceByProcess_Option(5:7,iDiagnosticProcess) &
            -EnergyWeights_Option(iBin)*ProcessAngularOpacity*Point%Flux(:,iBin)
          SpectralSourceByProcess_Option(2:4,iBin,iDiagnosticProcess)= &
            SpectralSourceByProcess_Option(2:4,iBin,iDiagnosticProcess)-ProcessAngularOpacity*Point%Flux(:,iBin)
        END DO
      END IF
      DO iComponent=1,3
        IF(NeedNative)THEN
          NativeSource_Option(4+iComponent)=NativeSource_Option(4+iComponent) +EnergyWeights_Option(iBin)*SourceFlux(iComponent,iBin)
        END IF
        IF(NeedInventory)THEN
          InventoryValue=EnergyWeights_Option(iBin)*TotalDamping(iBin)*ABS(Point%Flux(iComponent,iBin))
          SourceInventory_Option(4+iComponent)=SourceInventory_Option(4+iComponent)+InventoryValue
          IF(PRESENT(NativeInventory_Option))NativeInventory_Option(4+iComponent) &
            =NativeInventory_Option(4+iComponent)+InventoryValue
        END IF
      END DO
    END DO
    IF(GroupFamilyValues)CALL FinalizeFamilySource &
      (Point%TargetValues,TargetCoefficients,CoefficientCorrections,FamilySource_Option,FamilyCorrection)
    IF(NeedNative)THEN
      NativeSource_Option(1:3)=FamilySource_Option
    END IF
    Error=4
    ! SourceJacobian_Option and NativeJacobian_Option are intermediate
    ! matrices. The linear owner validates the completed converted matrix;
    ! do not traverse both dense intermediate matrices again here.
    Error=0
  END SUBROUTINE ComputeCollisionSources

  SUBROUTINE ComputeMovingIncrement &
    ( DnuOld, InuOld_Ortho, BetaOld, dDnu, dInu_Ortho, dBeta, &
      NativeIncrement, ExchangeIncrement, FrameRemainder, Error,ConservationInventory_Option,Dnu_Option,Inu_Ortho_Option )

    ! Exact finite O(v) identities increments/finite in the design. The
    ! increments are primary inputs; never regenerate them by subtraction.
    ! Orthonormal vectors, dimensionless c=1. No O(v^2) model is added.
    REAL(DP), INTENT(in) :: DnuOld, InuOld_Ortho(3), BetaOld(3), dDnu, dInu_Ortho(3), dBeta(3)
    ! Actual candidate state. Native/Exchange increments retain
    ! their primary finite inputs; closure is evaluated at the candidate state.
    ! Without it, legacy callers keep incoming-plus-increment reconstruction.
    REAL(DP), INTENT(in), OPTIONAL :: Dnu_Option,Inu_Ortho_Option(3)
    REAL(DP), INTENT(out) :: NativeIncrement(4), ExchangeIncrement(4), FrameRemainder(4)
    INTEGER, INTENT(out) :: Error
    REAL(DP) :: OldPressure(3,3), PressureIncrement(3,3), Beta(3), AlphaValue, KappaValue(3)
    ! acceptanceexact bin inventories: number, energy, momentum1:3.
    ! Only products/sums of already computed pressure values are estimated;
    ! closure and incoming-inverse uncertainties remain separate upstream.
    REAL(DP),INTENT(out),OPTIONAL::ConservationInventory_Option(5)
    REAL(DP) :: Terms(9),NumeratorFactors(3)
    INTEGER::iRow,iComponent,iTerm,nTerms
    LOGICAL::NeedInventory
    NativeIncrement=0.0_DP
    ExchangeIncrement=0.0_DP
    FrameRemainder=0.0_DP
    Error=1
    NeedInventory=PRESENT(ConservationInventory_Option)
    IF(PRESENT(ConservationInventory_Option))ConservationInventory_Option=0.0_DP
    CALL ComputeMinerboPressure_Scalar(DnuOld,InuOld_Ortho,OldPressure,Error)
    IF(Error/=0)RETURN
    CALL ComputeMinerboPressureIncrement_Real(DnuOld,InuOld_Ortho,dDnu,dInu_Ortho,PressureIncrement,Error, &
      DnuNew_Option=Dnu_Option,InuNew_Ortho_Option=Inu_Ortho_Option)
    IF(Error/=0)RETURN
    Beta=BetaOld+dBeta
    AlphaValue=DOT_PRODUCT(Beta,dInu_Ortho)+DOT_PRODUCT(dBeta,InuOld_Ortho)
    KappaValue=MATMUL(PressureIncrement,Beta)+MATMUL(OldPressure,dBeta)
    NativeIncrement(1)=dDnu+AlphaValue
    NativeIncrement(2:4)=dInu_Ortho+KappaValue
    ExchangeIncrement(1)=dDnu+2.0_DP*AlphaValue
    ExchangeIncrement(2:4)=NativeIncrement(2:4)+Beta*dDnu+dBeta*DnuOld
    FrameRemainder(1)=DOT_PRODUCT(dBeta,InuOld_Ortho)-DOT_PRODUCT(Beta,KappaValue)
    FrameRemainder(2:4)=dBeta*DnuOld-Beta*AlphaValue
    Error=4
    IF(NeedInventory)THEN


      DO iRow=1,5
        Terms=0.0_DP
                IF(iRow<=2)THEN
          nTerms=7
          Terms(1)=ABS(dDnu)
          DO iComponent=1,3
            NumeratorFactors=[1.0_DP,ABS(Beta(iComponent)),ABS(dInu_Ortho(iComponent))]
            IF(iRow==2)NumeratorFactors(1)=2.0_DP
            Terms(2*iComponent) =PRODUCT(NumeratorFactors)
            Error = 0
            NumeratorFactors(2:3)=[ABS(dBeta(iComponent)),ABS(InuOld_Ortho(iComponent))]
            Terms(2*iComponent+1) =PRODUCT(NumeratorFactors)
            Error = 0
          END DO
        ELSE
          nTerms=9
          Terms(1)=ABS(dInu_Ortho(iRow-2))
          Terms(2) =PRODUCT([ABS(Beta(iRow-2)),ABS(dDnu)])
          Error = 0
          Terms(3) =PRODUCT([ABS(dBeta(iRow-2)),ABS(DnuOld)])
          Error = 0
          DO iComponent=1,3
            iTerm=2*iComponent+2
            Terms(iTerm) =PRODUCT([ABS(Beta(iComponent)),ABS(PressureIncrement(iRow-2,iComponent))])
            Error = 0
            Terms(iTerm+1) =PRODUCT([ABS(dBeta(iComponent)),ABS(OldPressure(iRow-2,iComponent))])
            Error = 0
          END DO
        END IF
        ConservationInventory_Option(iRow) = SUM(Terms(1:nTerms))

        Error = 0

      END DO
    END IF
    Error=0
  END SUBROUTINE ComputeMovingIncrement


  SUBROUTINE ComputeMovingMoments(Dnu,Inu_Ortho,Beta,NativeMoments,ExchangeMoments,Error)
    ! Native and exchange moments for the unchanged first-order frame map.
    ! Dnu is dimensionless occupation; Inu_Ortho(3) is orthonormal flux;
    ! Beta(3)=v/c. NativeMoments(4)=(number,flux1:3), ExchangeMoments(4)
    ! =(energy,momentum1:3). Inputs/output may not alias. Error is the
    ! existing Minerbo pressure status. Used by incoming Anderson recovery.
    REAL(DP),INTENT(in) :: Dnu,Inu_Ortho(3),Beta(3)
    REAL(DP),INTENT(out) :: NativeMoments(4),ExchangeMoments(4)
    INTEGER,INTENT(out) :: Error
    REAL(DP) :: Pressure(3,3),FluxDot
    NativeMoments=0.0_DP
    ExchangeMoments=0.0_DP
    CALL ComputeMinerboPressure_Scalar(Dnu,Inu_Ortho,Pressure,Error)
    IF(Error/=0)RETURN
    FluxDot=DOT_PRODUCT(Beta,Inu_Ortho)
    NativeMoments(1)=Dnu+FluxDot
    NativeMoments(2:4)=Inu_Ortho+MATMUL(Pressure,Beta)
    ExchangeMoments(1)=Dnu+2.0_DP*FluxDot
    ExchangeMoments(2:4)=NativeMoments(2:4)+Beta*Dnu
  END SUBROUTINE ComputeMovingMoments



  SUBROUTINE ComputeInitialReactionCurrent(IsPair,PreserveGain,Gain,Loss,TargetValues,Vacancies, &
    Population,PhysicalVacancy,Departures,CurrentValue,Error)
    ! Native- evaluation of the same canonically balanced event.
    ! Preserve independent Departures near equilibrium. Use the departure
    ! polynomial inside Sterbenz's factor-two interval; otherwise evaluate
    ! the physical population form so tiny populations remain explicit.
    ! The factor two is an arithmetic identity condition, not a tolerance.
    ! Gain/Loss are already balanced against TargetValues/Vacancies by the
    ! coefficient owner. PreserveGain records that upstream orientation;
    ! it must not trigger another coefficient reconstruction here.
    ! Outside the departure branch multiply Gain/Loss first, followed by
    ! the bounded Population/PhysicalVacancy factors. No intermediate
    ! underflow can then be amplified by division by a tiny TargetValues.
    ! No uncertainty estimates, odds reconstruction or precision fallback.
    LOGICAL,INTENT(in)::IsPair,PreserveGain
    REAL(DP),INTENT(in)::Gain,Loss,TargetValues(2),Vacancies(2),Population(2),PhysicalVacancy(2),Departures(2)
    REAL(DP),INTENT(out)::CurrentValue
    INTEGER,INTENT(out)::Error
    REAL(DP)::PhysicalTerms(2)
    LOGICAL::UseDeparture
    Error=1
    CurrentValue=0.0_DP
    ! Independent finite departures are useful near equilibrium. They do not
    ! replace separately supplied tiny populations far from F0: a rounded
    ! departure there cannot encode both values. Use the same factor-two
    ! domain for ordinary and independently supplied  departures.
    UseDeparture=ALL(Population>0.0_DP.AND.TargetValues>0.0_DP &
      .AND.Population>=0.5_DP*TargetValues.AND.TargetValues>=0.5_DP*Population)
    IF(UseDeparture)THEN
      CALL ComputeReactionCurrent(IsPair,Gain,Loss,TargetValues,Vacancies,Departures, &
        CurrentValue=CurrentValue,Error=Error)
      RETURN
    END IF
    IF(IsPair)THEN
      PhysicalTerms(1) = (Gain*PhysicalVacancy(1))*PhysicalVacancy(2)
      PhysicalTerms(2) = (-Loss*Population(1))*Population(2)
    ELSE
      PhysicalTerms(1) = (Gain*Population(2))*PhysicalVacancy(1)
      PhysicalTerms(2) = (-Loss*Population(1))*PhysicalVacancy(2)
    END IF
    CurrentValue=SUM(PhysicalTerms)
    Error=0
  END SUBROUTINE ComputeInitialReactionCurrent

  PURE SUBROUTINE ComputeReactionCurrent (IsPair, &
      Gain, &
      Loss, &
      TargetValues, &
      Vacancies, &
      Departures, &
      CurrentValue, &
      Error, &
      AbsoluteInventory_Option)

    ! Equilibrium-departure polynomial current. TargetValues/Vacancies
    ! belong to the same limited DG polynomial. Gain/Loss satisfy its balance
    ! and physical F0=0/1 rules. Entries 1/2 identify the participating bins;
    ! CurrentValue is positive for production in the first bin. Populations
    ! are dimensionless; Gain/Loss include the reaction quadrature weights.
    ! Error: 0 success, 1 invalid input, 4 unrepresentable  evaluation.
    ! Return the physical CurrentValue and numerical Error status.
    LOGICAL, INTENT(in) :: IsPair
    REAL(DP), INTENT(in) :: Gain, Loss, TargetValues(2), Vacancies(2), Departures(2)
    REAL(DP), INTENT(out) :: CurrentValue
    INTEGER, INTENT(out) :: Error
    REAL(DP),INTENT(out),OPTIONAL::AbsoluteInventory_Option
    REAL(DP) :: SignedTerms(6)

    IF(PRESENT(AbsoluteInventory_Option))AbsoluteInventory_Option=0.0_DP
    CurrentValue=0.0_DP
    ! The source owner validates the complete coefficient arrays once.
    Error=1
    IF(MIN(Gain,Loss,MINVAL(TargetValues),MINVAL(Vacancies))<0.0_DP)RETURN
    IF((MAXVAL(TargetValues) > 1.0_DP).OR.(MAXVAL(Vacancies) > 1.0_DP))RETURN
    ! Keep coefficients separate in each term: no overflowing G+L or loss
    ! of a small coefficient through an intermediate subtraction L-G.
    ! Evaluate the six physical products directly. The values-only solve
    ! avoids an additional unused absolute-inventory sum.
    IF(IsPair)THEN
      SignedTerms(1)=-(Gain*Vacancies(2)*Departures(1))
      SignedTerms(2)=-(Loss*TargetValues(2)*Departures(1))
      SignedTerms(3)=-(Gain*Vacancies(1)*Departures(2))
      SignedTerms(4)=-(Loss*TargetValues(1)*Departures(2))
      SignedTerms(5)=Gain*Departures(1)*Departures(2)
      SignedTerms(6)=-(Loss*Departures(1)*Departures(2))
    ELSE
      SignedTerms(1)=Gain*Vacancies(1)*Departures(2)
      SignedTerms(2)=Loss*TargetValues(1)*Departures(2)
      SignedTerms(3)=-(Gain*TargetValues(2)*Departures(1))
      SignedTerms(4)=-(Loss*Vacancies(2)*Departures(1))
      SignedTerms(5)=-(Gain*Departures(1)*Departures(2))
      SignedTerms(6)=Loss*Departures(1)*Departures(2)
    END IF
    CurrentValue = SUM(SignedTerms)
    Error = 0
    IF(PRESENT(AbsoluteInventory_Option))AbsoluteInventory_Option=SUM(ABS(SignedTerms))
    Error=0
  END SUBROUTINE ComputeReactionCurrent




END MODULE TwoMoment_DiscreteCollisionModule_OrderV
