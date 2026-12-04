MODULE TwoMoment_BalancedCollisionModule_OrderV

  ! Structured-loop discrete collision types, source evaluation, detailed-balance
  ! kernels, moving-frame moment identities, and physical acceptance checks for
  ! the balanced-AA neutrino-matter solver (design sec:interfaces, sec:processmap,
  ! sec:processbalance, sec:netexchangegrouping, sec:acceptanceexact).
  !
  ! Uses contiguous per-process rate arrays without an indirection list:
  !   - Within-species scattering (NNS, NES, NMS): ScatGain/ScatLoss(nE,nE,nS,3)
  !   - Within-family pair (Pair, NuPair, Brem):   PairGain/PairLoss(nE,nE,nF,3)
  !   - Cross-family flavor (LFE, LFC, IMD):       FlavorGain/FlavorLoss(nE,nE,2,3)
  ! Ordinary REAL(DP) arithmetic throughout; flattened bin iBin = (iS-1)*nE + iE.

  USE KindModule, ONLY: &
    DP, Zero, Half, One, Two
  USE LinearAlgebraModule, ONLY: &
    VectorNorm2_Kernel
  USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: &
    IEEE_IS_FINITE
  USE TwoMoment_ClosureModule, ONLY: &
    ComputeFluxNorm_Scalar, ComputeMinerboPressure_Scalar, &
    ComputeMinerboPressureIncrement_Real

  IMPLICIT NONE
  PRIVATE

  ! Diagnostic process ordering (shared with FLASH-X Config interface).
  INTEGER, PARAMETER, PUBLIC :: iC_EmAb = 1, iC_Iso = 2, iC_NNS = 3, iC_NES = 4, &
    iC_Pair = 5, iC_NuPair = 6, iC_Brem = 7, iC_NMS = 8, iC_LFE = 9, iC_LFC = 10, &
    iC_IMD = 11, nC = 11

  ! Physical binary collision process indices (Enabled(1:9)).
  INTEGER, PARAMETER, PUBLIC :: iProc_NNS = 1, iProc_NES = 2, iProc_Pair = 3, &
    iProc_NuPair = 4, iProc_Brem = 5, iProc_NMS = 6, iProc_LFE = 7, iProc_LFC = 8, &
    iProc_IMD = 9, nCollisionProcesses = 9
  INTEGER, PARAMETER, PUBLIC :: CollisionProcessIndex(nCollisionProcesses) = &
    [ iC_NNS, iC_NES, iC_Pair, iC_NuPair, iC_Brem, iC_NMS, iC_LFE, iC_LFC, iC_IMD ]

  ! Structured rate-array slots.
  INTEGER, PARAMETER, PUBLIC :: iScat_NNS = 1, iScat_NES = 2, iScat_NMS = 3, nScatProcesses = 3
  INTEGER, PARAMETER, PUBLIC :: ScatProcessID(nScatProcesses) = [ iProc_NNS, iProc_NES, iProc_NMS ]
  INTEGER, PARAMETER, PUBLIC :: iPair_Pair = 1, iPair_NuPair = 2, iPair_Brem = 3, nPairProcesses = 3
  INTEGER, PARAMETER, PUBLIC :: PairProcessID(nPairProcesses) = [ iProc_Pair, iProc_NuPair, iProc_Brem ]
  INTEGER, PARAMETER, PUBLIC :: iFlav_LFE = 1, iFlav_LFC = 2, iFlav_IMD = 3, nFlavProcesses = 3
  INTEGER, PARAMETER, PUBLIC :: FlavorProcessID(nFlavProcesses) = [ iProc_LFE, iProc_LFC, iProc_IMD ]

  ! Radiation recovery, matter-transfer, and thermal state indices.
  INTEGER, PARAMETER, PUBLIC :: RadiationRecoveryAnderson = 2
  INTEGER, PARAMETER, PUBLIC :: iMatterYe = 1, iMatterYm = 2, iMatterEnergy = 3, &
    iMatterS1 = 4, iMatterS2 = 5, iMatterS3 = 6
  INTEGER, PARAMETER, PUBLIC :: iThermalT = 1, iThermalYe = 2, iThermalYm = 3

  ! sec:acceptanceexact binary64 conservation roundoff allowance (128 * EPSILON(1))
  ! and exact-zero inventory floor in native residual units.
  REAL(DP), PARAMETER :: ConservationRoundoffFactor = 128.0_DP
  REAL(DP), PARAMETER :: ConservationAbsoluteFloor  = 1.0e-300_DP

  ! Stack-buffer bin limit to eliminate per-call heap allocations on standard grids.
  INTEGER, PARAMETER, PUBLIC :: nMaxStackBins = 512

  TYPE, PUBLIC :: CollisionPointType
    LOGICAL  :: BoundMuonCoefficients = .FALSE., OwnsStorage = .FALSE.
    REAL(DP) :: ElectronChemicalPotential = Zero, MuonChemicalPotential = Zero, ThermalEnergy = Zero
    REAL(DP), POINTER, CONTIGUOUS :: LogFermiDirac(:) => NULL(), LogFermiDiracVacancy(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: TargetValues(:) => NULL(), Vacancies(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Departures(:) => NULL(), Flux(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Occupations(:) => NULL(), ActualVacancies(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: OccupationChanges(:) => NULL(), FluxChanges(:,:) => NULL()
  END TYPE CollisionPointType

  TYPE, PUBLIC :: CollisionRatesType
    LOGICAL :: PreserveIMDProduction = .FALSE., OwnsStorage = .FALSE.
    LOGICAL :: HasCombinedRates = .FALSE.
    LOGICAL :: HasAnyScat = .FALSE., HasAnyPair = .FALSE., HasAnyFlavScat = .FALSE.
    REAL(DP), POINTER, CONTIGUOUS :: Chi(:) => NULL(), Sigma(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: ScatGain(:,:,:,:) => NULL(), ScatLoss(:,:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: PairGain(:,:,:,:) => NULL(), PairLoss(:,:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: FlavorGain(:,:,:,:) => NULL(), FlavorLoss(:,:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: TotalScatGain(:,:,:) => NULL(), TotalScatLoss(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: TotalPairGain(:,:,:) => NULL(), TotalPairLoss(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: TotalFlavScatGain(:,:,:) => NULL(), TotalFlavScatLoss(:,:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: SigmaByProcess(:,:) => NULL()
  END TYPE CollisionRatesType

  TYPE, PUBLIC :: CollisionResidualType
    REAL(DP), POINTER, CONTIGUOUS :: Radiation(:,:) => NULL()
    REAL(DP) :: Conservation(6) = Zero, MatterSource(6) = Zero, TauConservation = Zero
    REAL(DP) :: FamilySource(3) = Zero, NativeSource(7) = Zero, SourceInventory(7) = Zero
    REAL(DP) :: ConservationInventory(7) = Zero, MatterSourceInventory(7) = Zero
    LOGICAL  :: HasNativeSource = .FALSE., HasSourceInventory = .FALSE., HasConservationInventory = .FALSE.
  END TYPE CollisionResidualType

  TYPE, PUBLIC :: CollisionAcceptanceType
    LOGICAL  :: Ready = .FALSE., OwnsStorage = .FALSE.
    INTEGER  :: nEnergy = 0, nSpecies = 0
    REAL(DP) :: Cap = One
    REAL(DP), POINTER, CONTIGUOUS :: InitialRadiationNorm(:) => NULL(), NumberWeights(:) => NULL()
  END TYPE CollisionAcceptanceType

  TYPE, PUBLIC :: CollisionAcceptanceResultType
    LOGICAL  :: Accepted = .FALSE.
    INTEGER  :: RadiationTest(4,6) = 0, ConservationTest(7) = 0, SourceTest(7) = 0
    REAL(DP) :: RadiationNorm(4,6) = Zero, SpeciesScale(6) = Zero
    REAL(DP) :: ConservationResidual(7) = Zero, ConservationScale(7) = Zero
    REAL(DP) :: SourceResidual(7) = Zero, SourceScale(7) = Zero
  END TYPE CollisionAcceptanceResultType

  TYPE, PUBLIC :: CollisionAcceptanceWorkspaceType
    LOGICAL :: OwnsStorage = .FALSE.
    REAL(DP), POINTER, CONTIGUOUS :: Weighted(:) => NULL(), UnitValues(:) => NULL()
  END TYPE CollisionAcceptanceWorkspaceType

  TYPE, PUBLIC :: RadiationRecoveryInfoType
    INTEGER  :: Error = 1, Iterations = 0, ForwardEvaluations = 0, LinearSolves = 0
    INTEGER  :: Method = RadiationRecoveryAnderson, AndersonIterations = 0, AssessmentCalls = 0
    REAL(DP) :: ForwardResidualNorm = Zero, NativeDefect(4) = Zero
  END TYPE RadiationRecoveryInfoType

  TYPE, PUBLIC :: IncomingRadiationType
    LOGICAL  :: Ready = .FALSE., Bypass = .FALSE., ExchangeFromRecovery = .FALSE., OwnsStorage = .FALSE.
    INTEGER  :: Method = RadiationRecoveryAnderson
    REAL(DP) :: Beta(3) = Zero, Cap = One
    REAL(DP), POINTER, CONTIGUOUS :: Native(:,:) => NULL(), Primitive(:,:) => NULL(), NativeDefect(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: LimitingNativeIncrement(:,:) => NULL(), ExchangeDefect(:,:) => NULL()
    TYPE(RadiationRecoveryInfoType), POINTER, CONTIGUOUS :: Recovery(:) => NULL()
  END TYPE IncomingRadiationType

  TYPE, PUBLIC :: CollisionStageType
    LOGICAL  :: BoundMuonCoefficients = .FALSE., CollectProcessSources = .FALSE., OwnsStorage = .FALSE.
    INTEGER  :: nEnergy = 0, nSpecies = 0, nDOFE = 0, nDOFX = 0, PointIndex = 0
    REAL(DP) :: dt = Zero, Cap = One, Rtol = Zero, SourceTolerance = Zero
    REAL(DP) :: D_In = Zero, T_In = Zero, Ye_In = Zero, Ym_In = Zero, E_In = Zero
    REAL(DP) :: V_In(3) = Zero
    REAL(DP) :: T_Min = Zero, T_Max = Zero, Ye_Min = Zero, Ye_Max = Zero
    REAL(DP) :: Ym_Min = Zero, Ym_Max = Zero, Yp_Min = Zero, Yp_Max = Zero, V_Max = Zero
    LOGICAL  :: EmissionAbsorptionEnabled(2) = .FALSE., ActiveMatter(6) = .FALSE.
    LOGICAL  :: Enabled(nCollisionProcesses) = .FALSE., InteractionsEnabled = .TRUE.
    REAL(DP), POINTER, CONTIGUOUS :: Energy(:,:) => NULL(), QuadratureWeights(:) => NULL(), Reconstruction(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: NumberWeights(:) => NULL(), EnergyWeights(:) => NULL(), OpacityWeights(:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: Native(:,:) => NULL(), PrimitiveEstimate(:,:) => NULL()
  END TYPE CollisionStageType

  ! Work ceilings (binary layout preserved for stage-replay stream I/O).
  TYPE, PUBLIC :: CollisionOptionsType
    INTEGER  :: MaxUpdates = 0, MaxCoefficientEvaluations = 0
    INTEGER  :: MaxCorrections = 0, MaxRecoveryIterations = 0
    REAL(DP) :: MaxWallTime = Zero
  END TYPE CollisionOptionsType

  TYPE, PUBLIC :: CollisionRequestType
    LOGICAL  :: NeedMicrophysics = .TRUE., NeedEquilibrium = .TRUE., RecoverTemperature = .FALSE.
    REAL(DP) :: SpecificEnergy = Zero
  END TYPE CollisionRequestType

  TYPE, PUBLIC :: CollisionEvaluationType
    REAL(DP) :: SpecificEnergy = Zero, RecoveredTemperature = Zero
    REAL(DP) :: MuonChemicalPotential = Zero, MuonZeroCapacity = Zero
    TYPE(CollisionPointType) :: Point
    TYPE(CollisionRatesType) :: Rates
    LOGICAL, POINTER, CONTIGUOUS :: StructuralTargetZero(:) => NULL()
    LOGICAL  :: ValuesReady = .FALSE., EquilibriumReady = .FALSE.
    LOGICAL  :: RatesReady = .FALSE., ActualCoefficients = .FALSE.
  END TYPE CollisionEvaluationType

  ! Status and work counters (binary layout preserved for stage-replay stream I/O).
  TYPE, PUBLIC :: CollisionStatusType
    INTEGER       :: Code = 1, PointIndex = 0
    CHARACTER(96) :: Operation = ''
    CHARACTER(192):: Reason = ''
    INTEGER       :: Updates = 0, CoefficientEvaluations = 0, TargetEvaluations = 0
    INTEGER       :: RecoverySteps = 0, CoefficientCalls = 0, ForwardEOSEvaluations = 0
    INTEGER       :: SourceEvaluations = 0, NumberBlockSolves = 0
    INTEGER       :: AdmissibilityProbes = 0, AdmissibilityRejections = 0
    REAL(DP)      :: SourceSeconds = Zero, NumberBlockSeconds = Zero
    REAL(DP)      :: AdmissibilitySeconds = Zero, RecoverySeconds = Zero
  END TYPE CollisionStatusType

  TYPE, PUBLIC :: CollisionStateType
    REAL(DP) :: T = Zero, Ye = Zero, Ym = Zero, E = Zero, V(3) = Zero
    REAL(DP) :: MatterTransfer(6) = Zero, NativeChange(7) = Zero, FrameMoment(7) = Zero
    REAL(DP), POINTER, CONTIGUOUS :: Change(:,:) => NULL()
  END TYPE CollisionStateType

  TYPE, PUBLIC :: CollisionStageResultType
    LOGICAL :: Accepted = .FALSE., IncomingExchangeFromRecovery = .FALSE., OwnsStorage = .FALSE.
    TYPE(CollisionStateType) :: State
    TYPE(CollisionPointType) :: Radiation
    REAL(DP), POINTER, CONTIGUOUS :: NativeIncrement(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: LimitingNativeIncrement(:,:) => NULL()
    REAL(DP), POINTER, CONTIGUOUS :: IncomingNativeDefect(:,:) => NULL()
    REAL(DP) :: LimitingMoments(7) = Zero, InitialRadiationNorm(6) = Zero
    REAL(DP) :: FirstRadiationScale(6) = Zero, FamilySource(3) = Zero, SourceByProcess(7,nC) = Zero
    REAL(DP), POINTER, CONTIGUOUS :: SpectralSourceByProcess(:,:,:) => NULL()
    TYPE(CollisionAcceptanceResultType) :: Metrics
  END TYPE CollisionStageResultType

  PUBLIC :: CollisionProcessIndexOf, ScatProcessIDOf, PairProcessIDOf, FlavorProcessIDOf
  PUBLIC :: InitializeCollisionRates, FinalizeCollisionRates
  PUBLIC :: CollisionRatesArenaSize, BindCollisionRates, CombineCollisionRates
  PUBLIC :: InitializeCollisionStageResult, FinalizeCollisionStageResult
  PUBLIC :: CollisionStageArenaSize, BindCollisionStage
  PUBLIC :: CollisionResultArenaSize, BindCollisionStageResult
  PUBLIC :: BalanceReactionPair, BalanceEmissionCoefficient
  PUBLIC :: InSterbenzInterval, ComputeReactionCurrent
  PUBLIC :: AccumulateFamilySource, AccumulateEmissionFamilySource
  PUBLIC :: AccumulateIMDFamilySource, FinalizeFamilySource
  PUBLIC :: ComputeCollisionSources, ComputeMovingIncrement, ComputeMovingMoments
  PUBLIC :: InitializeAcceptanceWork, FinalizeAcceptanceWork
  PUBLIC :: InitializeAcceptance_TwoMoment_OrderV, FinalizeAcceptance_TwoMoment_OrderV
  PUBLIC :: CheckAcceptance_TwoMoment_OrderV, CheckConservation

CONTAINS


  PURE INTEGER FUNCTION CollisionProcessIndexOf( iProc ) RESULT( iDiag )
    ! Map physical binary collision process ID (1..9) to diagnostic column iC_*
    ! without referencing a module PARAMETER array inside DECLARE TARGET code.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iProc

    SELECT CASE ( iProc )
    CASE ( iProc_NNS )
      iDiag = iC_NNS
    CASE ( iProc_NES )
      iDiag = iC_NES
    CASE ( iProc_Pair )
      iDiag = iC_Pair
    CASE ( iProc_NuPair )
      iDiag = iC_NuPair
    CASE ( iProc_Brem )
      iDiag = iC_Brem
    CASE ( iProc_NMS )
      iDiag = iC_NMS
    CASE ( iProc_LFE )
      iDiag = iC_LFE
    CASE ( iProc_LFC )
      iDiag = iC_LFC
    CASE ( iProc_IMD )
      iDiag = iC_IMD
    CASE DEFAULT
      iDiag = 0
    END SELECT
  END FUNCTION CollisionProcessIndexOf


  PURE INTEGER FUNCTION ScatProcessIDOf( iScat ) RESULT( iProc )
    ! Map scattering slot (1..3) to physical process ID iProc_{NNS,NES,NMS}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iScat

    SELECT CASE ( iScat )
    CASE ( iScat_NNS )
      iProc = iProc_NNS
    CASE ( iScat_NES )
      iProc = iProc_NES
    CASE ( iScat_NMS )
      iProc = iProc_NMS
    CASE DEFAULT
      iProc = 0
    END SELECT
  END FUNCTION ScatProcessIDOf


  PURE INTEGER FUNCTION PairProcessIDOf( iPair ) RESULT( iProc )
    ! Map pair-reaction slot (1..3) to physical process ID iProc_{Pair,NuPair,Brem}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iPair

    SELECT CASE ( iPair )
    CASE ( iPair_Pair )
      iProc = iProc_Pair
    CASE ( iPair_NuPair )
      iProc = iProc_NuPair
    CASE ( iPair_Brem )
      iProc = iProc_Brem
    CASE DEFAULT
      iProc = 0
    END SELECT
  END FUNCTION PairProcessIDOf


  PURE INTEGER FUNCTION FlavorProcessIDOf( iFlav ) RESULT( iProc )
    ! Map flavor-exchange slot (1..3) to physical process ID iProc_{LFE,LFC,IMD}.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: iFlav

    SELECT CASE ( iFlav )
    CASE ( iFlav_LFE )
      iProc = iProc_LFE
    CASE ( iFlav_LFC )
      iProc = iProc_LFC
    CASE ( iFlav_IMD )
      iProc = iProc_IMD
    CASE DEFAULT
      iProc = 0
    END SELECT
  END FUNCTION FlavorProcessIDOf


  SUBROUTINE InitializeCollisionRates( nEnergy, nSpecies, Rates, Error, AllocateDiagnostics_Option )
    ! Allocate contiguous structured rate arrays for one spatial DG node.
    INTEGER,                  INTENT(in)    :: nEnergy, nSpecies
    TYPE(CollisionRatesType), INTENT(inout) :: Rates
    INTEGER,                  INTENT(out)   :: Error
    LOGICAL,                  INTENT(in), OPTIONAL :: AllocateDiagnostics_Option

    INTEGER :: nBins, nFamilies, nFlavE, nFlavCh, nFlavP, iStat
    LOGICAL :: AllocDiag

    CALL FinalizeCollisionRates( Rates )
    Error = 1
    IF ( nEnergy < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN

    AllocDiag = .FALSE.
    IF ( PRESENT( AllocateDiagnostics_Option ) ) AllocDiag = AllocateDiagnostics_Option
    nBins     = nEnergy * nSpecies
    nFamilies = nSpecies / 2
    nFlavE    = MERGE( nEnergy,        0, nSpecies >= 4 )
    nFlavCh   = MERGE( 2,              0, nSpecies >= 4 )
    nFlavP    = MERGE( nFlavProcesses, 0, nSpecies >= 4 )

    ALLOCATE( Rates%Chi(nBins), Rates%Sigma(nBins), &
              Rates%ScatGain(nEnergy,nEnergy,nSpecies,nScatProcesses), &
              Rates%ScatLoss(nEnergy,nEnergy,nSpecies,nScatProcesses), &
              Rates%PairGain(nEnergy,nEnergy,nFamilies,nPairProcesses), &
              Rates%PairLoss(nEnergy,nEnergy,nFamilies,nPairProcesses), &
              Rates%FlavorGain(nFlavE,nFlavE,nFlavCh,nFlavP), &
              Rates%FlavorLoss(nFlavE,nFlavE,nFlavCh,nFlavP), &
              Rates%TotalScatGain(nEnergy,nEnergy,nSpecies), &
              Rates%TotalScatLoss(nEnergy,nEnergy,nSpecies), &
              Rates%TotalPairGain(nEnergy,nEnergy,nFamilies), &
              Rates%TotalPairLoss(nEnergy,nEnergy,nFamilies), &
              Rates%TotalFlavScatGain(nFlavE,nFlavE,nFlavCh), &
              Rates%TotalFlavScatLoss(nFlavE,nFlavE,nFlavCh), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      CALL FinalizeCollisionRates( Rates )
      Error = 5
      RETURN
    END IF
    IF ( AllocDiag ) THEN
      ALLOCATE( Rates%SigmaByProcess(nBins,nC), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        CALL FinalizeCollisionRates( Rates )
        Error = 5
        RETURN
      END IF
      Rates%SigmaByProcess = Zero
    END IF

    Rates%OwnsStorage           = .TRUE.
    Rates%PreserveIMDProduction = .FALSE.
    Rates%HasCombinedRates      = .FALSE.
    Rates%HasAnyScat            = .FALSE.
    Rates%HasAnyPair            = .FALSE.
    Rates%HasAnyFlavScat        = .FALSE.
    Rates%Chi               = Zero
    Rates%Sigma             = Zero
    Rates%ScatGain          = Zero
    Rates%ScatLoss          = Zero
    Rates%PairGain          = Zero
    Rates%PairLoss          = Zero
    Rates%FlavorGain        = Zero
    Rates%FlavorLoss        = Zero
    Rates%TotalScatGain     = Zero
    Rates%TotalScatLoss     = Zero
    Rates%TotalPairGain     = Zero
    Rates%TotalPairLoss     = Zero
    Rates%TotalFlavScatGain = Zero
    Rates%TotalFlavScatLoss = Zero
    Error = 0
  END SUBROUTINE InitializeCollisionRates


  PURE INTEGER FUNCTION CollisionRatesArenaSize( nEnergy, nSpecies, AllocateDiagnostics )
    INTEGER, INTENT(in) :: nEnergy, nSpecies
    LOGICAL, INTENT(in) :: AllocateDiagnostics
    INTEGER :: nBins, nF
    nBins = nEnergy * nSpecies
    nF    = nSpecies / 2
    CollisionRatesArenaSize = 2 * nBins &
                            + 2 * nEnergy * nEnergy * nSpecies * ( nScatProcesses + 1 ) &
                            + 2 * nEnergy * nEnergy * nF       * ( nPairProcesses + 1 ) &
                            + 2 * nEnergy * nEnergy * 2        * ( nFlavProcesses + 1 )
    IF ( AllocateDiagnostics ) CollisionRatesArenaSize = CollisionRatesArenaSize + nBins * nC
  END FUNCTION CollisionRatesArenaSize


  SUBROUTINE BindCollisionRates( nEnergy, nSpecies, AllocateDiagnostics, RealArena, Pos, Rates )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                  INTENT(in)    :: nEnergy, nSpecies
    LOGICAL,                  INTENT(in)    :: AllocateDiagnostics
    REAL(DP),                 INTENT(inout), TARGET :: RealArena(:)
    INTEGER,                  INTENT(inout) :: Pos
    TYPE(CollisionRatesType), INTENT(inout) :: Rates

    INTEGER :: nBins, nF, nSz

    nBins = nEnergy * nSpecies
    nF    = nSpecies / 2
    Rates%OwnsStorage           = .FALSE.
    Rates%PreserveIMDProduction = .FALSE.
    Rates%HasCombinedRates      = .FALSE.
    Rates%HasAnyScat            = .FALSE.
    Rates%HasAnyPair            = .FALSE.
    Rates%HasAnyFlavScat        = .FALSE.
    NULLIFY( Rates%Chi, Rates%Sigma, Rates%ScatGain, Rates%ScatLoss, Rates%PairGain, Rates%PairLoss, &
             Rates%FlavorGain, Rates%FlavorLoss, Rates%TotalScatGain, Rates%TotalScatLoss, &
             Rates%TotalPairGain, Rates%TotalPairLoss, Rates%TotalFlavScatGain, Rates%TotalFlavScatLoss, &
             Rates%SigmaByProcess )

    Rates%Chi(1:nBins)   => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Rates%Sigma(1:nBins) => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins

    nSz = nEnergy * nEnergy * nSpecies * nScatProcesses
    Rates%ScatGain(1:nEnergy,1:nEnergy,1:nSpecies,1:nScatProcesses) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
    Rates%ScatLoss(1:nEnergy,1:nEnergy,1:nSpecies,1:nScatProcesses) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz

    nSz = nEnergy * nEnergy * nF * nPairProcesses
    Rates%PairGain(1:nEnergy,1:nEnergy,1:nF,1:nPairProcesses) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
    Rates%PairLoss(1:nEnergy,1:nEnergy,1:nF,1:nPairProcesses) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz

    nSz = nEnergy * nEnergy * 2 * nFlavProcesses
    Rates%FlavorGain(1:nEnergy,1:nEnergy,1:2,1:nFlavProcesses) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
    Rates%FlavorLoss(1:nEnergy,1:nEnergy,1:2,1:nFlavProcesses) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz

    nSz = nEnergy * nEnergy * nSpecies
    Rates%TotalScatGain(1:nEnergy,1:nEnergy,1:nSpecies) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
    Rates%TotalScatLoss(1:nEnergy,1:nEnergy,1:nSpecies) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz

    nSz = nEnergy * nEnergy * nF
    Rates%TotalPairGain(1:nEnergy,1:nEnergy,1:nF) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
    Rates%TotalPairLoss(1:nEnergy,1:nEnergy,1:nF) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz

    nSz = nEnergy * nEnergy * 2
    Rates%TotalFlavScatGain(1:nEnergy,1:nEnergy,1:2) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz
    Rates%TotalFlavScatLoss(1:nEnergy,1:nEnergy,1:2) => RealArena(Pos : Pos + nSz - 1)
    Pos = Pos + nSz

    IF ( AllocateDiagnostics ) THEN
      nSz = nBins * nC
      Rates%SigmaByProcess(1:nBins,1:nC) => RealArena(Pos : Pos + nSz - 1)
      Pos = Pos + nSz
    END IF
  END SUBROUTINE BindCollisionRates


  SUBROUTINE CombineCollisionRates( nEnergy, nSpecies, Enabled, Rates )
    ! Pre-sum frozen scattering (NNS+NES+NMS), pair (Pair+NuPair+Brem), and
    ! cross-family scattering (LFE+LFC) rate matrices once per opacity evaluation
    ! so every fixed-point iteration sweeps combined matrices instead of per-process
    ! slices (exact by linearity of bilinear collision currents in Gain and Loss).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                  INTENT(in)    :: nEnergy, nSpecies
    LOGICAL,                  INTENT(in)    :: Enabled(nCollisionProcesses)
    TYPE(CollisionRatesType), INTENT(inout) :: Rates

    INTEGER :: nFamilies, iS, iF, iCh, iE1, iE2, iScat, iPair
    LOGICAL :: FirstScat, FirstPair, HaveLFE, HaveLFC

    Rates%HasCombinedRates = .FALSE.
    Rates%HasAnyScat       = .FALSE.
    Rates%HasAnyPair       = .FALSE.
    Rates%HasAnyFlavScat   = .FALSE.

    IF ( .NOT. ASSOCIATED( Rates%TotalScatGain ) .OR. .NOT. ASSOCIATED( Rates%TotalScatLoss ) &
         .OR. .NOT. ASSOCIATED( Rates%TotalPairGain ) .OR. .NOT. ASSOCIATED( Rates%TotalPairLoss ) ) RETURN

    nFamilies = nSpecies / 2

    ! 1. Combined within-species scattering (upper triangle iE1 > iE2)
    FirstScat = .TRUE.
    DO iScat = 1, nScatProcesses
      IF ( .NOT. Enabled(ScatProcessIDOf(iScat)) ) CYCLE
      Rates%HasAnyScat = .TRUE.
      IF ( FirstScat ) THEN
        DO iS = 1, nSpecies
          DO iE2 = 1, nEnergy - 1
            DO iE1 = iE2 + 1, nEnergy
              Rates%TotalScatGain(iE1,iE2,iS) = Rates%ScatGain(iE1,iE2,iS,iScat)
              Rates%TotalScatLoss(iE1,iE2,iS) = Rates%ScatLoss(iE1,iE2,iS,iScat)
            END DO
          END DO
        END DO
        FirstScat = .FALSE.
      ELSE
        DO iS = 1, nSpecies
          DO iE2 = 1, nEnergy - 1
            DO iE1 = iE2 + 1, nEnergy
              Rates%TotalScatGain(iE1,iE2,iS) = Rates%TotalScatGain(iE1,iE2,iS) + Rates%ScatGain(iE1,iE2,iS,iScat)
              Rates%TotalScatLoss(iE1,iE2,iS) = Rates%TotalScatLoss(iE1,iE2,iS) + Rates%ScatLoss(iE1,iE2,iS,iScat)
            END DO
          END DO
        END DO
      END IF
    END DO

    ! 2. Combined within-family pair reactions
    FirstPair = .TRUE.
    DO iPair = 1, nPairProcesses
      IF ( .NOT. Enabled(PairProcessIDOf(iPair)) ) CYCLE
      Rates%HasAnyPair = .TRUE.
      IF ( FirstPair ) THEN
        DO iF = 1, nFamilies
          DO iE2 = 1, nEnergy
            DO iE1 = 1, nEnergy
              Rates%TotalPairGain(iE1,iE2,iF) = Rates%PairGain(iE1,iE2,iF,iPair)
              Rates%TotalPairLoss(iE1,iE2,iF) = Rates%PairLoss(iE1,iE2,iF,iPair)
            END DO
          END DO
        END DO
        FirstPair = .FALSE.
      ELSE
        DO iF = 1, nFamilies
          DO iE2 = 1, nEnergy
            DO iE1 = 1, nEnergy
              Rates%TotalPairGain(iE1,iE2,iF) = Rates%TotalPairGain(iE1,iE2,iF) + Rates%PairGain(iE1,iE2,iF,iPair)
              Rates%TotalPairLoss(iE1,iE2,iF) = Rates%TotalPairLoss(iE1,iE2,iF) + Rates%PairLoss(iE1,iE2,iF,iPair)
            END DO
          END DO
        END DO
      END IF
    END DO

    ! 3. Combined cross-family flavor scattering (LFE + LFC; IMD kept separate as pair channel)
    HaveLFE = ( nSpecies >= 4 ) .AND. Enabled(iProc_LFE)
    HaveLFC = ( nSpecies >= 4 ) .AND. Enabled(iProc_LFC)
    IF ( ( HaveLFE .OR. HaveLFC ) .AND. ASSOCIATED( Rates%TotalFlavScatGain ) &
         .AND. ASSOCIATED( Rates%TotalFlavScatLoss ) ) THEN
      Rates%HasAnyFlavScat = .TRUE.
      IF ( HaveLFE .AND. HaveLFC ) THEN
        DO iCh = 1, 2
          DO iE2 = 1, nEnergy
            DO iE1 = 1, nEnergy
              Rates%TotalFlavScatGain(iE1,iE2,iCh) = &
                Rates%FlavorGain(iE1,iE2,iCh,iFlav_LFE) + Rates%FlavorGain(iE1,iE2,iCh,iFlav_LFC)
              Rates%TotalFlavScatLoss(iE1,iE2,iCh) = &
                Rates%FlavorLoss(iE1,iE2,iCh,iFlav_LFE) + Rates%FlavorLoss(iE1,iE2,iCh,iFlav_LFC)
            END DO
          END DO
        END DO
      ELSE IF ( HaveLFE ) THEN
        DO iCh = 1, 2
          DO iE2 = 1, nEnergy
            DO iE1 = 1, nEnergy
              Rates%TotalFlavScatGain(iE1,iE2,iCh) = Rates%FlavorGain(iE1,iE2,iCh,iFlav_LFE)
              Rates%TotalFlavScatLoss(iE1,iE2,iCh) = Rates%FlavorLoss(iE1,iE2,iCh,iFlav_LFE)
            END DO
          END DO
        END DO
      ELSE
        DO iCh = 1, 2
          DO iE2 = 1, nEnergy
            DO iE1 = 1, nEnergy
              Rates%TotalFlavScatGain(iE1,iE2,iCh) = Rates%FlavorGain(iE1,iE2,iCh,iFlav_LFC)
              Rates%TotalFlavScatLoss(iE1,iE2,iCh) = Rates%FlavorLoss(iE1,iE2,iCh,iFlav_LFC)
            END DO
          END DO
        END DO
      END IF
    END IF

    Rates%HasCombinedRates = .TRUE.
  END SUBROUTINE CombineCollisionRates


  SUBROUTINE FinalizeCollisionRates( Rates )
    TYPE(CollisionRatesType), INTENT(inout) :: Rates
    IF ( Rates%OwnsStorage ) THEN
      IF ( ASSOCIATED( Rates%Chi ) )               DEALLOCATE( Rates%Chi )
      IF ( ASSOCIATED( Rates%Sigma ) )             DEALLOCATE( Rates%Sigma )
      IF ( ASSOCIATED( Rates%ScatGain ) )          DEALLOCATE( Rates%ScatGain )
      IF ( ASSOCIATED( Rates%ScatLoss ) )          DEALLOCATE( Rates%ScatLoss )
      IF ( ASSOCIATED( Rates%PairGain ) )          DEALLOCATE( Rates%PairGain )
      IF ( ASSOCIATED( Rates%PairLoss ) )          DEALLOCATE( Rates%PairLoss )
      IF ( ASSOCIATED( Rates%FlavorGain ) )        DEALLOCATE( Rates%FlavorGain )
      IF ( ASSOCIATED( Rates%FlavorLoss ) )        DEALLOCATE( Rates%FlavorLoss )
      IF ( ASSOCIATED( Rates%TotalScatGain ) )     DEALLOCATE( Rates%TotalScatGain )
      IF ( ASSOCIATED( Rates%TotalScatLoss ) )     DEALLOCATE( Rates%TotalScatLoss )
      IF ( ASSOCIATED( Rates%TotalPairGain ) )     DEALLOCATE( Rates%TotalPairGain )
      IF ( ASSOCIATED( Rates%TotalPairLoss ) )     DEALLOCATE( Rates%TotalPairLoss )
      IF ( ASSOCIATED( Rates%TotalFlavScatGain ) ) DEALLOCATE( Rates%TotalFlavScatGain )
      IF ( ASSOCIATED( Rates%TotalFlavScatLoss ) ) DEALLOCATE( Rates%TotalFlavScatLoss )
      IF ( ASSOCIATED( Rates%SigmaByProcess ) )    DEALLOCATE( Rates%SigmaByProcess )
    END IF
    NULLIFY( Rates%Chi, Rates%Sigma, Rates%ScatGain, Rates%ScatLoss, Rates%PairGain, Rates%PairLoss, &
             Rates%FlavorGain, Rates%FlavorLoss, Rates%TotalScatGain, Rates%TotalScatLoss, &
             Rates%TotalPairGain, Rates%TotalPairLoss, Rates%TotalFlavScatGain, Rates%TotalFlavScatLoss, &
             Rates%SigmaByProcess )
    Rates%OwnsStorage           = .FALSE.
    Rates%PreserveIMDProduction = .FALSE.
    Rates%HasCombinedRates      = .FALSE.
    Rates%HasAnyScat            = .FALSE.
    Rates%HasAnyPair            = .FALSE.
    Rates%HasAnyFlavScat        = .FALSE.
  END SUBROUTINE FinalizeCollisionRates


  PURE INTEGER FUNCTION CollisionStageArenaSize( nEnergy, nSpecies )
    INTEGER, INTENT(in) :: nEnergy, nSpecies
    CollisionStageArenaSize = 10 * nEnergy * nSpecies
  END FUNCTION CollisionStageArenaSize


  SUBROUTINE BindCollisionStage( nEnergy, nSpecies, RealArena, Pos, Stage )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                  INTENT(in)    :: nEnergy, nSpecies
    REAL(DP),                 INTENT(inout), TARGET :: RealArena(:)
    INTEGER,                  INTENT(inout) :: Pos
    TYPE(CollisionStageType), INTENT(inout) :: Stage

    INTEGER :: nBins

    nBins = nEnergy * nSpecies
    Stage%OwnsStorage = .FALSE.
    Stage%NumberWeights(1:nBins)         => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Stage%EnergyWeights(1:nBins)         => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Stage%Native(1:4,1:nBins)            => RealArena(Pos : Pos + 4*nBins - 1)
    Pos = Pos + 4 * nBins
    Stage%PrimitiveEstimate(1:4,1:nBins) => RealArena(Pos : Pos + 4*nBins - 1)
    Pos = Pos + 4 * nBins
  END SUBROUTINE BindCollisionStage


  PURE INTEGER FUNCTION CollisionResultArenaSize( nEnergy, nSpecies, CollectProcessSources )
    INTEGER, INTENT(in) :: nEnergy, nSpecies
    LOGICAL, INTENT(in) :: CollectProcessSources
    INTEGER :: nBins
    nBins = nEnergy * nSpecies
    CollisionResultArenaSize = 24 * nBins
    IF ( CollectProcessSources ) CollisionResultArenaSize = CollisionResultArenaSize + 4 * nBins * nC
  END FUNCTION CollisionResultArenaSize


  SUBROUTINE BindCollisionStageResult( nEnergy, nSpecies, CollectProcessSources, RealArena, Pos, Result )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                        INTENT(in)    :: nEnergy, nSpecies
    LOGICAL,                        INTENT(in)    :: CollectProcessSources
    REAL(DP),                       INTENT(inout), TARGET :: RealArena(:)
    INTEGER,                        INTENT(inout) :: Pos
    TYPE(CollisionStageResultType), INTENT(inout) :: Result

    INTEGER :: nBins, nSz

    nBins = nEnergy * nSpecies
    Result%OwnsStorage                  = .FALSE.
    Result%Accepted                     = .FALSE.
    Result%IncomingExchangeFromRecovery = .FALSE.
    Result%LimitingMoments              = Zero
    Result%InitialRadiationNorm         = Zero
    Result%FirstRadiationScale          = Zero
    Result%FamilySource                 = Zero
    Result%SourceByProcess              = Zero
    NULLIFY( Result%SpectralSourceByProcess, Result%Radiation%LogFermiDirac, &
             Result%Radiation%LogFermiDiracVacancy, Result%Radiation%OccupationChanges, &
             Result%Radiation%FluxChanges )

    Result%State%Change(1:4,1:nBins)            => RealArena(Pos : Pos + 4*nBins - 1)
    Pos = Pos + 4 * nBins
    Result%Radiation%Occupations(1:nBins)       => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Result%Radiation%ActualVacancies(1:nBins)   => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Result%Radiation%TargetValues(1:nBins)      => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Result%Radiation%Vacancies(1:nBins)         => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Result%Radiation%Departures(1:nBins)        => RealArena(Pos : Pos + nBins - 1)
    Pos = Pos + nBins
    Result%Radiation%Flux(1:3,1:nBins)          => RealArena(Pos : Pos + 3*nBins - 1)
    Pos = Pos + 3 * nBins
    Result%NativeIncrement(1:4,1:nBins)         => RealArena(Pos : Pos + 4*nBins - 1)
    Pos = Pos + 4 * nBins
    Result%LimitingNativeIncrement(1:4,1:nBins) => RealArena(Pos : Pos + 4*nBins - 1)
    Pos = Pos + 4 * nBins
    Result%IncomingNativeDefect(1:4,1:nBins)    => RealArena(Pos : Pos + 4*nBins - 1)
    Pos = Pos + 4 * nBins
    IF ( CollectProcessSources ) THEN
      nSz = 4 * nBins * nC
      Result%SpectralSourceByProcess(1:4,1:nBins,1:nC) => RealArena(Pos : Pos + nSz - 1)
      Pos = Pos + nSz
    END IF
  END SUBROUTINE BindCollisionStageResult


  SUBROUTINE InitializeCollisionStageResult( nEnergy, nSpecies, CollectProcessSources, Result, Error )
    ! Pre-allocate all array components of CollisionStageResultType once per
    ! thread so SolveNeutrinoMatterCoupling_Balanced performs zero dynamic
    ! allocations or implicit reallocations.
    INTEGER,                        INTENT(in)    :: nEnergy, nSpecies
    LOGICAL,                        INTENT(in)    :: CollectProcessSources
    TYPE(CollisionStageResultType), INTENT(inout) :: Result
    INTEGER,                        INTENT(out)   :: Error

    INTEGER :: nBins, iStat

    Error = 1
    IF ( nEnergy < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nBins = nEnergy * nSpecies

    CALL FinalizeCollisionStageResult( Result )
    ALLOCATE( Result%State%Change(4,nBins), &
              Result%Radiation%Occupations(nBins), Result%Radiation%ActualVacancies(nBins), &
              Result%Radiation%TargetValues(nBins), Result%Radiation%Vacancies(nBins), &
              Result%Radiation%Departures(nBins), Result%Radiation%Flux(3,nBins), &
              Result%NativeIncrement(4,nBins), Result%LimitingNativeIncrement(4,nBins), &
              Result%IncomingNativeDefect(4,nBins), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Result%OwnsStorage = .TRUE.
      CALL FinalizeCollisionStageResult( Result )
      Error = 5
      RETURN
    END IF
    IF ( CollectProcessSources ) THEN
      ALLOCATE( Result%SpectralSourceByProcess(4,nBins,nC), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        Result%OwnsStorage = .TRUE.
        CALL FinalizeCollisionStageResult( Result )
        Error = 5
        RETURN
      END IF
      Result%SpectralSourceByProcess = Zero
    END IF
    Result%OwnsStorage                = .TRUE.
    Result%State%Change               = Zero
    Result%Radiation%Occupations      = Zero
    Result%Radiation%ActualVacancies  = Zero
    Result%Radiation%TargetValues     = Zero
    Result%Radiation%Vacancies        = Zero
    Result%Radiation%Departures       = Zero
    Result%Radiation%Flux             = Zero
    Result%NativeIncrement            = Zero
    Result%LimitingNativeIncrement    = Zero
    Result%IncomingNativeDefect       = Zero
    Error = 0
  END SUBROUTINE InitializeCollisionStageResult


  SUBROUTINE FinalizeCollisionStageResult( Result )
    TYPE(CollisionStageResultType), INTENT(inout) :: Result
    Result%Accepted                     = .FALSE.
    Result%IncomingExchangeFromRecovery = .FALSE.
    Result%LimitingMoments              = Zero
    Result%InitialRadiationNorm         = Zero
    Result%FirstRadiationScale          = Zero
    Result%FamilySource                 = Zero
    Result%SourceByProcess              = Zero
    IF ( Result%OwnsStorage ) THEN
      IF ( ASSOCIATED( Result%State%Change ) )              DEALLOCATE( Result%State%Change )
      IF ( ASSOCIATED( Result%Radiation%Occupations ) )     DEALLOCATE( Result%Radiation%Occupations )
      IF ( ASSOCIATED( Result%Radiation%ActualVacancies ) ) DEALLOCATE( Result%Radiation%ActualVacancies )
      IF ( ASSOCIATED( Result%Radiation%TargetValues ) )    DEALLOCATE( Result%Radiation%TargetValues )
      IF ( ASSOCIATED( Result%Radiation%Vacancies ) )       DEALLOCATE( Result%Radiation%Vacancies )
      IF ( ASSOCIATED( Result%Radiation%Departures ) )      DEALLOCATE( Result%Radiation%Departures )
      IF ( ASSOCIATED( Result%Radiation%Flux ) )            DEALLOCATE( Result%Radiation%Flux )
      IF ( ASSOCIATED( Result%NativeIncrement ) )           DEALLOCATE( Result%NativeIncrement )
      IF ( ASSOCIATED( Result%LimitingNativeIncrement ) )   DEALLOCATE( Result%LimitingNativeIncrement )
      IF ( ASSOCIATED( Result%IncomingNativeDefect ) )      DEALLOCATE( Result%IncomingNativeDefect )
      IF ( ASSOCIATED( Result%SpectralSourceByProcess ) )   DEALLOCATE( Result%SpectralSourceByProcess )
    END IF
    NULLIFY( Result%State%Change, Result%Radiation%Occupations, Result%Radiation%ActualVacancies, &
             Result%Radiation%TargetValues, Result%Radiation%Vacancies, Result%Radiation%Departures, &
             Result%Radiation%Flux, Result%NativeIncrement, Result%LimitingNativeIncrement, &
             Result%IncomingNativeDefect, Result%SpectralSourceByProcess )
    Result%OwnsStorage = .FALSE.
  END SUBROUTINE FinalizeCollisionStageResult


  PURE SUBROUTINE BalanceReactionPair &
    ( IsPair, PreserveGain, StructuralZero, RawGain, RawLoss, &
      TargetValues, Vacancies, Gain, Loss, Error )
    ! Design eq:processbalance: preserve one canonical microscopic rate and
    ! compute the opposite rate from TargetValues/Vacancies without overflow.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)  :: IsPair, PreserveGain, StructuralZero(2)
    REAL(DP), INTENT(in)  :: RawGain, RawLoss, TargetValues(2), Vacancies(2)
    REAL(DP), INTENT(out) :: Gain, Loss
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: RawCoeff, F1, F2, LargeF, SmallF, Num, Den, VacRatio, Prod, Val

    Gain  = Zero
    Loss  = Zero
    Error = 1
    IF ( MIN( RawGain, RawLoss, MINVAL( TargetValues ), MINVAL( Vacancies ) ) < Zero ) RETURN
    IF ( MAXVAL( TargetValues ) > One .OR. MAXVAL( Vacancies ) > One ) RETURN
    IF ( IsPair .AND. PreserveGain ) RETURN
    IF ( ANY( StructuralZero .AND. TargetValues /= Zero ) ) RETURN

    Error = 4
    IF ( ANY( Vacancies <= Zero ) ) RETURN
    Gain = RawGain
    Loss = RawLoss

    IF ( ( .NOT. IsPair ) .AND. ALL( TargetValues == Zero ) ) THEN
      Error = 0
      RETURN
    END IF
    IF ( ( .NOT. IsPair ) .AND. PreserveGain .AND. TargetValues(1) == Zero ) THEN
      Gain  = Zero
      Error = 0
      RETURN
    END IF
    IF ( ANY( StructuralZero ) ) THEN
      IF ( IsPair .OR. ( StructuralZero(1) .AND. .NOT. StructuralZero(2) ) ) Gain = Zero
      IF ( ( .NOT. IsPair ) .AND. StructuralZero(2) .AND. .NOT. StructuralZero(1) ) Loss = Zero
      Error = 0
      RETURN
    END IF

    IF ( IsPair ) THEN
      RawCoeff = RawLoss
      IF ( TargetValues(1) == Zero .OR. TargetValues(2) == Zero .OR. RawCoeff == Zero ) THEN
        Gain  = Zero
        Error = 0
        RETURN
      END IF
      F1     = TargetValues(1) / Vacancies(1)
      F2     = TargetValues(2) / Vacancies(2)
      LargeF = MAX( F1, F2 )
      SmallF = MIN( F1, F2 )
      IF ( LargeF > One ) THEN
        IF ( RawCoeff > HUGE( One ) / LargeF ) THEN
          IF ( SmallF >= One ) RETURN
          Prod = RawCoeff * SmallF
          IF ( Prod > HUGE( One ) / LargeF ) RETURN
          Val = Prod * LargeF
        ELSE
          Prod = RawCoeff * LargeF
          IF ( SmallF > One ) THEN
            IF ( Prod > HUGE( One ) / SmallF ) RETURN
          END IF
          Val = Prod * SmallF
        END IF
      ELSE
        Val = ( RawCoeff * LargeF ) * SmallF
      END IF
      Gain  = Val
      Error = 0
      RETURN
    END IF

    IF ( PreserveGain ) THEN
      RawCoeff = RawGain
      Num      = TargetValues(2)
      Den      = TargetValues(1)
      VacRatio = Vacancies(1) / Vacancies(2)
    ELSE
      RawCoeff = RawLoss
      Num      = TargetValues(1)
      Den      = TargetValues(2)
      VacRatio = Vacancies(2) / Vacancies(1)
    END IF
    IF ( Den <= Zero ) RETURN
    IF ( Num == Zero .OR. RawCoeff == Zero ) THEN
      IF ( PreserveGain ) THEN
        Loss = Zero
      ELSE
        Gain = Zero
      END IF
      Error = 0
      RETURN
    END IF

    IF ( RawCoeff >= TINY( One ) / Num ) THEN
      Prod = RawCoeff * Num
      IF ( Prod > HUGE( One ) * Den ) RETURN
      Val = Prod / Den
    ELSE
      Val = ( MIN( RawCoeff, Num ) / Den ) * MAX( RawCoeff, Num )
    END IF
    IF ( VacRatio > One ) THEN
      IF ( Val > HUGE( One ) / VacRatio ) RETURN
    END IF
    Val = Val * VacRatio
    IF ( PreserveGain ) THEN
      Loss = Val
    ELSE
      Gain = Val
    END IF
    Error = 0
  END SUBROUTINE BalanceReactionPair


  PURE SUBROUTINE BalanceEmissionCoefficient( EmissionFactors, TargetValue, StructuralZero, Chi, Error )
    ! Canonical EmAb/EC normalization: Chi = PRODUCT(EmissionFactors) / TargetValue.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: EmissionFactors(:), TargetValue
    LOGICAL,  INTENT(in)  :: StructuralZero
    REAL(DP), INTENT(out) :: Chi
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Emissivity
    INTEGER  :: iFactor

    Chi   = Zero
    Error = 1
    IF ( SIZE( EmissionFactors ) < 1 ) RETURN
    IF ( .NOT. ALL( IEEE_IS_FINITE( EmissionFactors ) ) .OR. .NOT. IEEE_IS_FINITE( TargetValue ) ) RETURN
    IF ( ANY( EmissionFactors < Zero ) .OR. TargetValue < Zero .OR. TargetValue > One ) RETURN

    Error = 4
    IF ( StructuralZero ) THEN
      IF ( TargetValue /= Zero .OR. .NOT. ANY( EmissionFactors == Zero ) ) RETURN
      Error = 0
      RETURN
    END IF
    IF ( TargetValue == Zero ) RETURN

    Emissivity = One
    DO iFactor = 1, SIZE( EmissionFactors )
      Emissivity = Emissivity * EmissionFactors(iFactor)
    END DO
    Chi   = Emissivity / TargetValue
    Error = 0
  END SUBROUTINE BalanceEmissionCoefficient


  PURE LOGICAL FUNCTION InSterbenzInterval( Pop, TargetVal )
    ! Exact Sterbenz factor-2 neighborhood around TargetVal where f - F0 is exact.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in) :: Pop, TargetVal
    InSterbenzInterval = ( Pop > Zero ) .AND. ( TargetVal > Zero ) &
      .AND. ( Pop >= Half * TargetVal ) .AND. ( TargetVal >= Half * Pop )
  END FUNCTION InSterbenzInterval


  PURE REAL(DP) FUNCTION ComputeReactionCurrent &
    ( IsPair, UseDeparture, Gain, Loss, TargetA, TargetB, VacancyA, VacancyB, &
      PopA, PopB, ActualVacA, ActualVacB, DepA, DepB ) RESULT( CurrentValue )
    ! Scalar two-bin collision current in ordinary REAL(DP) (zero temporary arrays):
    ! uses the exact-zero six-term departure polynomial inside Sterbenz's factor-2
    ! interval, and the cancellation-free physical population form outside it.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in) :: IsPair, UseDeparture
    REAL(DP), INTENT(in) :: Gain, Loss, TargetA, TargetB, VacancyA, VacancyB
    REAL(DP), INTENT(in) :: PopA, PopB, ActualVacA, ActualVacB, DepA, DepB

    IF ( UseDeparture ) THEN
      IF ( IsPair ) THEN
        CurrentValue = ( ( -( Gain * VacancyB * DepA ) - ( Loss * TargetB * DepA ) ) &
                       + ( -( Gain * VacancyA * DepB ) - ( Loss * TargetA * DepB ) ) ) &
                       + ( Gain * DepA * DepB - Loss * DepA * DepB )
      ELSE
        CurrentValue = ( ( Gain * VacancyA * DepB + Loss * TargetA * DepB ) &
                       + ( -( Gain * TargetB * DepA ) - ( Loss * VacancyB * DepA ) ) ) &
                       + ( -( Gain * DepA * DepB ) + Loss * DepA * DepB )
      END IF
    ELSE
      IF ( IsPair ) THEN
        CurrentValue = ( Gain * ActualVacA ) * ActualVacB + ( -Loss * PopA ) * PopB
      ELSE
        CurrentValue = ( Gain * PopB ) * ActualVacA + ( -Loss * PopA ) * ActualVacB
      END IF
    END IF
  END FUNCTION ComputeReactionCurrent


  PURE SUBROUTINE AccumulateFamilySource( Contribution, SourceSum, SourceCorrection )
    ! Neumaier compensated addition in ordinary REAL(DP) for family lepton sums.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: Contribution
    REAL(DP), INTENT(inout) :: SourceSum, SourceCorrection
    REAL(DP) :: Combined

    Combined = SourceSum + Contribution
    IF ( ABS( SourceSum ) >= ABS( Contribution ) ) THEN
      SourceCorrection = SourceCorrection + ( ( SourceSum - Combined ) + Contribution )
    ELSE
      SourceCorrection = SourceCorrection + ( ( Contribution - Combined ) + SourceSum )
    END IF
    SourceSum = Combined
  END SUBROUTINE AccumulateFamilySource


  PURE SUBROUTINE AccumulateEmissionFamilySource &
    ( iBin, iFamily, Weight, Chi, TargetValue, Population, Departure, &
      TargetCoefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for EmAb/EC.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: iBin, iFamily
    REAL(DP), INTENT(in)    :: Weight, Chi, TargetValue, Population, Departure
    REAL(DP), INTENT(inout) :: TargetCoefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    IF ( InSterbenzInterval( Population, TargetValue ) ) THEN
      CALL AccumulateFamilySource( ( -Weight * Chi ) * Departure, FamilySource(iFamily), SourceCorrections(iFamily) )
    ELSE
      CALL AccumulateFamilySource( Weight * Chi, TargetCoefficients(iFamily,iBin), CoefficientCorrections(iFamily,iBin) )
      CALL AccumulateFamilySource( ( -Weight * Chi ) * Population, FamilySource(iFamily), SourceCorrections(iFamily) )
    END IF
  END SUBROUTINE AccumulateEmissionFamilySource


  PURE SUBROUTINE AccumulateIMDFamilySource &
    ( SecondBin, ChargeSign, Loss, TargetA, TargetB, VacancyA, VacancyB, &
      PopA, PopB, ActualVacA, ActualVacB, UseDepPair, CurrentValue, PreserveProduction, &
      TargetCoefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Design eq:sharedtargetsource for IMD: factors TargetB into TargetCoefficients
    ! under standard normalization when outside Sterbenz's interval and in range.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)    :: SecondBin
    REAL(DP), INTENT(in)    :: ChargeSign, Loss, TargetA, TargetB, VacancyA, VacancyB
    REAL(DP), INTENT(in)    :: PopA, PopB, ActualVacA, ActualVacB, CurrentValue
    LOGICAL,  INTENT(in)    :: UseDepPair, PreserveProduction
    REAL(DP), INTENT(inout) :: TargetCoefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)

    REAL(DP) :: ProdCoeff, AbsCurr
    LOGICAL  :: FactorProd

    FactorProd = .FALSE.
    IF ( ( .NOT. PreserveProduction ) .AND. ( .NOT. UseDepPair ) .AND. ( Loss > Zero ) &
         .AND. ( TargetA > Zero ) .AND. ( TargetB > Zero ) &
         .AND. ( VacancyA > Zero ) .AND. ( VacancyB > Zero ) ) THEN
      IF ( Loss >= TINY( Loss ) / TargetA ) THEN
        ProdCoeff = Loss * TargetA
        IF ( ProdCoeff <= HUGE( Loss ) * VacancyA ) THEN
          ProdCoeff = ProdCoeff / VacancyA
          IF ( ProdCoeff <= HUGE( Loss ) * VacancyB ) THEN
            ProdCoeff  = ( ( ProdCoeff / VacancyB ) * ActualVacA ) * ActualVacB
            FactorProd = .TRUE.
          END IF
        END IF
      END IF
    END IF

    IF ( FactorProd ) THEN
      AbsCurr = ( -Loss * PopA ) * PopB
      CALL AccumulateFamilySource(  ChargeSign * ProdCoeff, TargetCoefficients(1,SecondBin), CoefficientCorrections(1,SecondBin) )
      CALL AccumulateFamilySource(  ChargeSign * AbsCurr,   FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * ProdCoeff, TargetCoefficients(2,SecondBin), CoefficientCorrections(2,SecondBin) )
      CALL AccumulateFamilySource( -ChargeSign * AbsCurr,   FamilySource(2), SourceCorrections(2) )
    ELSE
      CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource(1), SourceCorrections(1) )
      CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource(2), SourceCorrections(2) )
    END IF
  END SUBROUTINE AccumulateIMDFamilySource


  PURE SUBROUTINE FinalizeFamilySource &
    ( TargetValues, TargetCoefficients, CoefficientCorrections, FamilySource, SourceCorrections )
    ! Complete per-bin TargetCoefficients sums before multiplying by TargetValues(iBin).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: TargetValues(:), TargetCoefficients(:,:), CoefficientCorrections(:,:)
    REAL(DP), INTENT(inout) :: FamilySource(3), SourceCorrections(3)
    INTEGER :: iBin, iFamily

    DO iBin = 1, SIZE( TargetValues )
      DO iFamily = 1, 3
        CALL AccumulateFamilySource &
          ( TargetValues(iBin) * ( TargetCoefficients(iFamily,iBin) + CoefficientCorrections(iFamily,iBin) ), &
            FamilySource(iFamily), SourceCorrections(iFamily) )
      END DO
    END DO
    FamilySource      = FamilySource + SourceCorrections
    SourceCorrections = Zero
  END SUBROUTINE FinalizeFamilySource


  SUBROUTINE ComputeCollisionSources &
    ( nEnergy, nSpecies, Enabled, NumberWeights, Point, Rates, &
      SourceNumber, SourceFlux, Error, &
      FamilySource_Option, Production_Option, Relaxation_Option, AngularDamping_Option, &
      EnergyWeights_Option, SourceInventory_Option, NativeSource_Option, &
      MuonDestruction_Option, SourceByProcess_Option, SpectralSourceByProcess_Option )
    ! Assemble spectral number and orthonormal flux collision sources from
    ! structured rate arrays using stack scratch for nBins <= nMaxStackBins
    ! (zero per-call heap allocations on standard grids).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                  INTENT(in)    :: nEnergy, nSpecies
    LOGICAL,                  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP),                 INTENT(in)    :: NumberWeights(:)
    TYPE(CollisionPointType), INTENT(in)    :: Point
    TYPE(CollisionRatesType), INTENT(in)    :: Rates
    REAL(DP),                 INTENT(inout) :: SourceNumber(:), SourceFlux(:,:)
    INTEGER,                  INTENT(out)   :: Error
    REAL(DP),                 INTENT(inout), OPTIONAL :: FamilySource_Option(3)
    REAL(DP),                 INTENT(out),   OPTIONAL :: Production_Option(:), Relaxation_Option(:)
    REAL(DP),                 INTENT(out),   OPTIONAL :: AngularDamping_Option(:), SourceInventory_Option(7)
    REAL(DP),                 INTENT(in),    OPTIONAL :: EnergyWeights_Option(:)
    REAL(DP),                 INTENT(inout), OPTIONAL :: NativeSource_Option(7)
    REAL(DP),                 INTENT(out),   OPTIONAL :: MuonDestruction_Option(2)
    REAL(DP),                 INTENT(out),   OPTIONAL :: SourceByProcess_Option(7,nC)
    REAL(DP),                 INTENT(out),   OPTIONAL :: SpectralSourceByProcess_Option(:,:,:)

    REAL(DP) :: TotalDampingS(nMaxStackBins), InvWS(nMaxStackBins), EnergyPerBinS(nMaxStackBins)
    REAL(DP) :: TargetCoeffS(3,nMaxStackBins), CoeffCorrS(3,nMaxStackBins)
    LOGICAL  :: InSterbenzS(nMaxStackBins)
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
    REAL(DP), ALLOCATABLE :: TotalDampingH(:), InvWH(:), EnergyPerBinH(:), TargetCoeffH(:,:), CoeffCorrH(:,:)
    LOGICAL,  ALLOCATABLE :: InSterbenzH(:)
#endif
    INTEGER :: nBins

    SourceNumber = Zero
    SourceFlux   = Zero
    Error        = 1
    IF ( nEnergy < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nBins = nEnergy * nSpecies

    IF ( nBins <= nMaxStackBins ) THEN
      CALL ComputeCollisionSources_Core &
        ( nEnergy, nSpecies, nBins, Enabled, NumberWeights, Point, Rates, &
          TotalDampingS(1:nBins), InvWS(1:nBins), EnergyPerBinS(1:nBins), &
          TargetCoeffS(:,1:nBins), CoeffCorrS(:,1:nBins), InSterbenzS(1:nBins), &
          SourceNumber, SourceFlux, Error, &
          FamilySource_Option, Production_Option, Relaxation_Option, AngularDamping_Option, &
          EnergyWeights_Option, SourceInventory_Option, NativeSource_Option, &
          MuonDestruction_Option, SourceByProcess_Option, SpectralSourceByProcess_Option )
    ELSE
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      ALLOCATE( TotalDampingH(nBins), InvWH(nBins), EnergyPerBinH(nBins), &
                TargetCoeffH(3,nBins), CoeffCorrH(3,nBins), InSterbenzH(nBins) )
      CALL ComputeCollisionSources_Core &
        ( nEnergy, nSpecies, nBins, Enabled, NumberWeights, Point, Rates, &
          TotalDampingH, InvWH, EnergyPerBinH, TargetCoeffH, CoeffCorrH, InSterbenzH, &
          SourceNumber, SourceFlux, Error, &
          FamilySource_Option, Production_Option, Relaxation_Option, AngularDamping_Option, &
          EnergyWeights_Option, SourceInventory_Option, NativeSource_Option, &
          MuonDestruction_Option, SourceByProcess_Option, SpectralSourceByProcess_Option )
      DEALLOCATE( TotalDampingH, InvWH, EnergyPerBinH, TargetCoeffH, CoeffCorrH, InSterbenzH )
#else
      Error = 1
      RETURN
#endif
    END IF
  END SUBROUTINE ComputeCollisionSources


  SUBROUTINE ComputeCollisionSources_Core &
    ( nEnergy, nSpecies, nBins, Enabled, NumberWeights, Point, Rates, &
      TotalDamping, InvW, EnergyPerBin, TargetCoefficients, CoefficientCorrections, InSterbenz, &
      SourceNumber, SourceFlux, Error, &
      FamilySource_Option, Production_Option, Relaxation_Option, AngularDamping_Option, &
      EnergyWeights_Option, SourceInventory_Option, NativeSource_Option, &
      MuonDestruction_Option, SourceByProcess_Option, SpectralSourceByProcess_Option )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    INTEGER,                  INTENT(in)    :: nEnergy, nSpecies, nBins
    LOGICAL,                  INTENT(in)    :: Enabled(nCollisionProcesses)
    REAL(DP),                 INTENT(in)    :: NumberWeights(:)
    TYPE(CollisionPointType), INTENT(in)    :: Point
    TYPE(CollisionRatesType), INTENT(in)    :: Rates
    REAL(DP),                 INTENT(out)   :: TotalDamping(nBins), InvW(nBins), EnergyPerBin(nBins)
    REAL(DP),                 INTENT(out)   :: TargetCoefficients(3,nBins), CoefficientCorrections(3,nBins)
    LOGICAL,                  INTENT(out)   :: InSterbenz(nBins)
    REAL(DP),                 INTENT(inout) :: SourceNumber(:), SourceFlux(:,:)
    INTEGER,                  INTENT(out)   :: Error
    REAL(DP),                 INTENT(inout), OPTIONAL :: FamilySource_Option(3)
    REAL(DP),                 INTENT(out),   OPTIONAL :: Production_Option(:), Relaxation_Option(:)
    REAL(DP),                 INTENT(out),   OPTIONAL :: AngularDamping_Option(:), SourceInventory_Option(7)
    REAL(DP),                 INTENT(in),    OPTIONAL :: EnergyWeights_Option(:)
    REAL(DP),                 INTENT(inout), OPTIONAL :: NativeSource_Option(7)
    REAL(DP),                 INTENT(out),   OPTIONAL :: MuonDestruction_Option(2)
    REAL(DP),                 INTENT(out),   OPTIONAL :: SourceByProcess_Option(7,nC)
    REAL(DP),                 INTENT(out),   OPTIONAL :: SpectralSourceByProcess_Option(:,:,:)

    REAL(DP) :: FamilyCorrection(3), Gain, Loss, CurrentValue, IntegratedValue
    REAL(DP) :: ProdA, ProdB, DampA, DampB, DampValA, DampValB, InvWA, InvWB
    REAL(DP) :: EnergyFactor, ChargeSign, ProcessAngularOpacity, EpB
    REAL(DP) :: PopA, PopB, VacA, VacB, TB, VB, DepB
    REAL(DP) :: AccSrcB, AccDampB, AccProdB
    INTEGER  :: nFamilies, iBin, iE1, iE2, iS, iS1, iS2, iF, iCh
    INTEGER  :: iScat, iPair, iFlav, iProc, iDiag, iA, iB, iFamily, iComp
    LOGICAL  :: NeedFamily, NeedDamping, NeedInventory, NeedNative
    LOGICAL  :: NeedMuonDestruction, NeedProcessDiag, GroupFamilyValues, IsPair, StB, UseDep

    Error     = 1
    nFamilies = nSpecies / 2

    NeedFamily          = PRESENT( FamilySource_Option )
    NeedDamping         = PRESENT( Production_Option ) .OR. PRESENT( Relaxation_Option ) &
                          .OR. PRESENT( AngularDamping_Option )
    NeedInventory       = PRESENT( SourceInventory_Option )
    NeedNative          = PRESENT( NativeSource_Option )
    NeedMuonDestruction = PRESENT( MuonDestruction_Option )
    NeedProcessDiag     = PRESENT( SourceByProcess_Option )

    IF ( NeedFamily )          FamilySource_Option    = Zero
    IF ( NeedInventory )       SourceInventory_Option = Zero
    IF ( NeedNative )          NativeSource_Option    = Zero
    IF ( NeedMuonDestruction ) MuonDestruction_Option = Zero
    IF ( PRESENT( Production_Option ) )     Production_Option     = Zero
    IF ( PRESENT( Relaxation_Option ) )     Relaxation_Option     = Zero
    IF ( PRESENT( AngularDamping_Option ) ) AngularDamping_Option = Zero

    IF ( NeedDamping ) THEN
      IF ( .NOT. ( PRESENT( Production_Option ) .AND. PRESENT( Relaxation_Option ) &
                   .AND. PRESENT( AngularDamping_Option ) ) ) RETURN
      IF ( SIZE( Production_Option ) /= nBins .OR. SIZE( Relaxation_Option ) /= nBins &
           .OR. SIZE( AngularDamping_Option ) /= nBins ) RETURN
    END IF
    IF ( NeedInventory .OR. NeedNative ) THEN
      IF ( .NOT. ( PRESENT( EnergyWeights_Option ) .AND. NeedFamily ) ) RETURN
      IF ( SIZE( EnergyWeights_Option ) /= nBins ) RETURN
      IF ( NeedInventory ) THEN
        IF ( ANY( EnergyWeights_Option <= Zero ) ) RETURN
      END IF
    END IF
    IF ( NeedProcessDiag ) THEN
      IF ( .NOT. ( PRESENT( EnergyWeights_Option ) .AND. PRESENT( SpectralSourceByProcess_Option ) ) ) RETURN
      IF ( .NOT. ASSOCIATED( Rates%SigmaByProcess ) ) RETURN
      IF ( ANY( SHAPE( SpectralSourceByProcess_Option ) /= [ 4, nBins, nC ] ) ) RETURN
      SourceByProcess_Option         = Zero
      SpectralSourceByProcess_Option = Zero
    END IF

    IF ( SIZE( NumberWeights ) /= nBins .OR. SIZE( SourceNumber ) /= nBins &
         .OR. ANY( SHAPE( SourceFlux ) /= [ 3, nBins ] ) ) RETURN
    IF ( ANY( NumberWeights <= Zero ) ) RETURN
    IF ( .NOT. ASSOCIATED( Point%TargetValues ) .OR. .NOT. ASSOCIATED( Point%Vacancies ) &
         .OR. .NOT. ASSOCIATED( Point%Departures ) .OR. .NOT. ASSOCIATED( Point%Flux ) &
         .OR. .NOT. ASSOCIATED( Point%Occupations ) .OR. .NOT. ASSOCIATED( Point%ActualVacancies ) ) RETURN
    IF ( SIZE( Point%TargetValues ) /= nBins .OR. SIZE( Point%Vacancies ) /= nBins &
         .OR. SIZE( Point%Departures ) /= nBins .OR. ANY( SHAPE( Point%Flux ) /= [ 3, nBins ] ) &
         .OR. SIZE( Point%Occupations ) /= nBins .OR. SIZE( Point%ActualVacancies ) /= nBins ) RETURN
    IF ( .NOT. ASSOCIATED( Rates%Chi ) .OR. .NOT. ASSOCIATED( Rates%Sigma ) &
         .OR. .NOT. ASSOCIATED( Rates%ScatGain ) .OR. .NOT. ASSOCIATED( Rates%ScatLoss ) &
         .OR. .NOT. ASSOCIATED( Rates%PairGain ) .OR. .NOT. ASSOCIATED( Rates%PairLoss ) ) RETURN
    IF ( SIZE( Rates%Chi ) /= nBins .OR. SIZE( Rates%Sigma ) /= nBins ) RETURN
    IF ( ANY( Rates%Chi < Zero ) .OR. ANY( Rates%Sigma < Zero ) ) RETURN
    IF ( ANY( Enabled(iProc_LFE:iProc_IMD) ) ) THEN
      IF ( nSpecies < 4 .OR. .NOT. ASSOCIATED( Rates%FlavorGain ) .OR. .NOT. ASSOCIATED( Rates%FlavorLoss ) ) RETURN
    END IF
    IF ( ANY( Point%TargetValues < Zero ) .OR. ANY( Point%TargetValues > One ) &
         .OR. ANY( Point%Vacancies < Zero ) .OR. ANY( Point%Vacancies > One ) ) RETURN
    IF ( NeedDamping .AND. ANY( Enabled ) ) THEN
      IF ( ANY( Point%Occupations < Zero ) .OR. ANY( Point%Occupations > One ) &
           .OR. ANY( Point%ActualVacancies < Zero ) .OR. ANY( Point%ActualVacancies > One ) ) RETURN
    END IF

    GroupFamilyValues = NeedFamily .AND. Enabled(iProc_IMD)
    IF ( GroupFamilyValues ) THEN
      TargetCoefficients     = Zero
      CoefficientCorrections = Zero
      FamilyCorrection       = Zero
    END IF

    DO iBin = 1, nBins
      TotalDamping(iBin) = Rates%Chi(iBin) + Rates%Sigma(iBin)
      InvW(iBin)         = One / NumberWeights(iBin)
      InSterbenz(iBin)   = InSterbenzInterval( Point%Occupations(iBin), Point%TargetValues(iBin) )
    END DO
    IF ( NeedNative .OR. NeedInventory .OR. NeedProcessDiag ) THEN
      EnergyPerBin = EnergyWeights_Option * InvW
    END IF

    ! 1. EmAb / EC number relaxation and initial damping
    DO iS = 1, nSpecies
      iFamily    = ( iS + 1 ) / 2
      ChargeSign = MERGE( One, -One, MOD( iS, 2 ) == 1 )
      DO iE1 = 1, nEnergy
        iBin = ( iS - 1 ) * nEnergy + iE1
        IF ( NeedMuonDestruction .AND. ( iS == 3 .OR. iS == 4 ) ) THEN
          MuonDestruction_Option(1) = MuonDestruction_Option(1) &
            + NumberWeights(iBin) * ( Rates%Chi(iBin) * Point%TargetValues(iBin) ) * Point%ActualVacancies(iBin)
        END IF
        IF ( NeedDamping ) THEN
          Production_Option(iBin) = Rates%Chi(iBin) * Point%TargetValues(iBin)
          Relaxation_Option(iBin) = Rates%Chi(iBin)
        END IF
        SourceNumber(iBin) = -Rates%Chi(iBin) * Point%Departures(iBin)

        IF ( NeedFamily ) THEN
          IntegratedValue = -ChargeSign * NumberWeights(iBin) * Rates%Chi(iBin) * Point%Departures(iBin)
          IF ( GroupFamilyValues ) THEN
            CALL AccumulateEmissionFamilySource &
              ( iBin, iFamily, ChargeSign * NumberWeights(iBin), Rates%Chi(iBin), &
                Point%TargetValues(iBin), Point%Occupations(iBin), Point%Departures(iBin), &
                TargetCoefficients, CoefficientCorrections, FamilySource_Option, FamilyCorrection )
          ELSE
            FamilySource_Option(iFamily) = FamilySource_Option(iFamily) + IntegratedValue
          END IF
          IF ( NeedInventory ) SourceInventory_Option(iFamily) = SourceInventory_Option(iFamily) + ABS( IntegratedValue )
        END IF

        IF ( NeedProcessDiag ) THEN
          SpectralSourceByProcess_Option(1,iBin,iC_EmAb) = SourceNumber(iBin)
          IF ( NeedFamily ) SourceByProcess_Option(iFamily,iC_EmAb) = SourceByProcess_Option(iFamily,iC_EmAb) + IntegratedValue
          SourceByProcess_Option(4,iC_EmAb) = SourceByProcess_Option(4,iC_EmAb) &
            + EnergyWeights_Option(iBin) * SourceNumber(iBin)
        END IF
        IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + EnergyWeights_Option(iBin) * SourceNumber(iBin)
        IF ( NeedInventory ) THEN
          SourceInventory_Option(4) = SourceInventory_Option(4) &
            + EnergyWeights_Option(iBin) * Rates%Chi(iBin) * ABS( Point%Departures(iBin) )
        END IF
      END DO
    END DO

    ! 2. Within-species scattering: NNS, NES, NMS (iE1 > iE2; zero lepton exchange)
    IF ( Rates%HasCombinedRates .AND. .NOT. NeedProcessDiag ) THEN
      IF ( Rates%HasAnyScat ) THEN
        DO iS = 1, nSpecies
          DO iE2 = 1, nEnergy - 1
            iB       = ( iS - 1 ) * nEnergy + iE2
            PopB     = Point%Occupations(iB)
            VacB     = Point%ActualVacancies(iB)
            TB       = Point%TargetValues(iB)
            VB       = Point%Vacancies(iB)
            DepB     = Point%Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = iE2 + 1, nEnergy
              iA   = ( iS - 1 ) * nEnergy + iE1
              Gain = Rates%TotalScatGain(iE1,iE2,iS)
              Loss = Rates%TotalScatLoss(iE1,iE2,iS)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA  = Point%Occupations(iA)
              VacA  = Point%ActualVacancies(iA)
              InvWA = InvW(iA)
              IF ( InSterbenz(iA) .AND. StB ) THEN
                CurrentValue = ( ( Gain * Point%Vacancies(iA) * DepB + Loss * Point%TargetValues(iA) * DepB ) &
                               + ( -( Gain * TB * Point%Departures(iA) ) - ( Loss * VB * Point%Departures(iA) ) ) ) &
                               + ( -( Gain * Point%Departures(iA) * DepB ) + Loss * Point%Departures(iA) * DepB )
              ELSE
                CurrentValue = ( Gain * PopB ) * VacA + ( -Loss * PopA ) * VacB
              END IF

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          - CurrentValue

              ProdA    = Gain * PopB
              ProdB    = Loss * PopA
              DampA    = ProdA + Loss * VacB
              DampB    = Gain * VacA + ProdB
              DampValA = DampA * InvWA

              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation_Option(iA) = Relaxation_Option(iA) + DampValA
                Production_Option(iA) = Production_Option(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + ( EnergyPerBin(iA) - EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory_Option(4) = SourceInventory_Option(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation_Option(iB) = Relaxation_Option(iB) + AccDampB * InvWB
              Production_Option(iB) = Production_Option(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iScat = 1, nScatProcesses
        iProc = ScatProcessIDOf(iScat)
        IF ( .NOT. Enabled(iProc) ) CYCLE
        iDiag = CollisionProcessIndexOf(iProc)
        DO iS = 1, nSpecies
          DO iE2 = 1, nEnergy - 1
            iB       = ( iS - 1 ) * nEnergy + iE2
            PopB     = Point%Occupations(iB)
            VacB     = Point%ActualVacancies(iB)
            TB       = Point%TargetValues(iB)
            VB       = Point%Vacancies(iB)
            DepB     = Point%Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = iE2 + 1, nEnergy
              iA   = ( iS - 1 ) * nEnergy + iE1
              Gain = Rates%ScatGain(iE1,iE2,iS,iScat)
              Loss = Rates%ScatLoss(iE1,iE2,iS,iScat)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA   = Point%Occupations(iA)
              VacA   = Point%ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( .FALSE., UseDep, Gain, Loss, Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, &
                  PopA, PopB, VacA, VacB, Point%Departures(iA), DepB )

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          - CurrentValue

              ProdA    = Gain * PopB
              ProdB    = Loss * PopA
              DampA    = ProdA + Loss * VacB
              DampB    = Gain * VacA + ProdB
              DampValA = DampA * InvWA

              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation_Option(iA) = Relaxation_Option(iA) + DampValA
                Production_Option(iA) = Production_Option(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + ( EnergyPerBin(iA) - EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory_Option(4) = SourceInventory_Option(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( .FALSE., .FALSE., iDiag, iA, iB, Zero, CurrentValue, InvWA, InvWB, &
                    EnergyPerBin(iA) - EpB, DampValA, DampValB, EnergyWeights_Option, Point%Flux, &
                    SourceByProcess_Option, SpectralSourceByProcess_Option )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation_Option(iB) = Relaxation_Option(iB) + AccDampB * InvWB
              Production_Option(iB) = Production_Option(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END DO
    END IF

    ! 3. Within-family pair processes: Pair, NuPair, Brem (zero lepton exchange)
    IF ( Rates%HasCombinedRates .AND. .NOT. NeedProcessDiag ) THEN
      IF ( Rates%HasAnyPair ) THEN
        DO iF = 1, nFamilies
          iS1 = 2 * iF - 1
          iS2 = 2 * iF
          DO iE2 = 1, nEnergy
            iB       = ( iS2 - 1 ) * nEnergy + iE2
            PopB     = Point%Occupations(iB)
            VacB     = Point%ActualVacancies(iB)
            TB       = Point%TargetValues(iB)
            VB       = Point%Vacancies(iB)
            DepB     = Point%Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nEnergy
              iA   = ( iS1 - 1 ) * nEnergy + iE1
              Gain = Rates%TotalPairGain(iE1,iE2,iF)
              Loss = Rates%TotalPairLoss(iE1,iE2,iF)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA  = Point%Occupations(iA)
              VacA  = Point%ActualVacancies(iA)
              InvWA = InvW(iA)
              IF ( InSterbenz(iA) .AND. StB ) THEN
                CurrentValue = ( ( -( Gain * VB * Point%Departures(iA) ) - ( Loss * TB * Point%Departures(iA) ) ) &
                               + ( -( Gain * Point%Vacancies(iA) * DepB ) - ( Loss * Point%TargetValues(iA) * DepB ) ) ) &
                               + ( Gain * Point%Departures(iA) * DepB - Loss * Point%Departures(iA) * DepB )
              ELSE
                CurrentValue = ( Gain * VacA ) * VacB + ( -Loss * PopA ) * PopB
              END IF

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          + CurrentValue

              ProdA    = Gain * VacB
              ProdB    = Gain * VacA
              DampA    = ProdA + Loss * PopB
              DampB    = ProdB + Loss * PopA
              DampValA = DampA * InvWA

              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation_Option(iA) = Relaxation_Option(iA) + DampValA
                Production_Option(iA) = Production_Option(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + ( EnergyPerBin(iA) + EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory_Option(4) = SourceInventory_Option(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation_Option(iB) = Relaxation_Option(iB) + AccDampB * InvWB
              Production_Option(iB) = Production_Option(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iPair = 1, nPairProcesses
        iProc = PairProcessIDOf(iPair)
        IF ( .NOT. Enabled(iProc) ) CYCLE
        iDiag = CollisionProcessIndexOf(iProc)
        DO iF = 1, nFamilies
          iS1 = 2 * iF - 1
          iS2 = 2 * iF
          DO iE2 = 1, nEnergy
            iB       = ( iS2 - 1 ) * nEnergy + iE2
            PopB     = Point%Occupations(iB)
            VacB     = Point%ActualVacancies(iB)
            TB       = Point%TargetValues(iB)
            VB       = Point%Vacancies(iB)
            DepB     = Point%Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nEnergy
              iA   = ( iS1 - 1 ) * nEnergy + iE1
              Gain = Rates%PairGain(iE1,iE2,iF,iPair)
              Loss = Rates%PairLoss(iE1,iE2,iF,iPair)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA   = Point%Occupations(iA)
              VacA   = Point%ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( .TRUE., UseDep, Gain, Loss, Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, &
                  PopA, PopB, VacA, VacB, Point%Departures(iA), DepB )

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          + CurrentValue

              ProdA    = Gain * VacB
              ProdB    = Gain * VacA
              DampA    = ProdA + Loss * PopB
              DampB    = ProdB + Loss * PopA
              DampValA = DampA * InvWA

              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation_Option(iA) = Relaxation_Option(iA) + DampValA
                Production_Option(iA) = Production_Option(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + ( EnergyPerBin(iA) + EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory_Option(4) = SourceInventory_Option(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( .TRUE., .FALSE., iDiag, iA, iB, Zero, CurrentValue, InvWA, InvWB, &
                    EnergyPerBin(iA) + EpB, DampValA, DampValB, EnergyWeights_Option, Point%Flux, &
                    SourceByProcess_Option, SpectralSourceByProcess_Option )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation_Option(iB) = Relaxation_Option(iB) + AccDampB * InvWB
              Production_Option(iB) = Production_Option(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END DO
    END IF

    ! 4. Cross-family electron-muon flavor processes: LFE, LFC, IMD
    ! Note: LFE and LFC contribute differently to MuonDestruction_Option(2), so
    ! only use combined TotalFlavScat when NeedProcessDiag and NeedMuonDestruction are false.
    IF ( Rates%HasCombinedRates .AND. .NOT. NeedProcessDiag .AND. .NOT. NeedMuonDestruction ) THEN
      IF ( Rates%HasAnyFlavScat ) THEN
        DO iCh = 1, 2
          iS1        = iCh
          iS2        = iCh + 2
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          DO iE2 = 1, nEnergy
            iB       = ( iS2 - 1 ) * nEnergy + iE2
            PopB     = Point%Occupations(iB)
            VacB     = Point%ActualVacancies(iB)
            TB       = Point%TargetValues(iB)
            VB       = Point%Vacancies(iB)
            DepB     = Point%Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nEnergy
              iA   = ( iS1 - 1 ) * nEnergy + iE1
              Gain = Rates%TotalFlavScatGain(iE1,iE2,iCh)
              Loss = Rates%TotalFlavScatLoss(iE1,iE2,iCh)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA  = Point%Occupations(iA)
              VacA  = Point%ActualVacancies(iA)
              InvWA = InvW(iA)
              IF ( InSterbenz(iA) .AND. StB ) THEN
                CurrentValue = ( ( Gain * Point%Vacancies(iA) * DepB + Loss * Point%TargetValues(iA) * DepB ) &
                               + ( -( Gain * TB * Point%Departures(iA) ) - ( Loss * VB * Point%Departures(iA) ) ) ) &
                               + ( -( Gain * Point%Departures(iA) * DepB ) + Loss * Point%Departures(iA) * DepB )
              ELSE
                CurrentValue = ( Gain * PopB ) * VacA + ( -Loss * PopA ) * VacB
              END IF

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          - CurrentValue
              ProdA            = Gain * PopB
              ProdB            = Loss * PopA
              DampA            = ProdA + Loss * VacB
              DampB            = Gain * VacA + ProdB

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource_Option(1), FamilyCorrection(1) )
                  CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource_Option(2), FamilyCorrection(2) )
                ELSE
                  FamilySource_Option(1) = FamilySource_Option(1) + ChargeSign * CurrentValue
                  FamilySource_Option(2) = FamilySource_Option(2) - ChargeSign * CurrentValue
                END IF
                IF ( NeedInventory ) THEN
                  SourceInventory_Option(1) = SourceInventory_Option(1) + ABS( CurrentValue )
                  SourceInventory_Option(2) = SourceInventory_Option(2) + ABS( CurrentValue )
                END IF
              END IF

              DampValA         = DampA * InvWA
              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation_Option(iA) = Relaxation_Option(iA) + DampValA
                Production_Option(iA) = Production_Option(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + ( EnergyPerBin(iA) - EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory_Option(4) = SourceInventory_Option(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation_Option(iB) = Relaxation_Option(iB) + AccDampB * InvWB
              Production_Option(iB) = Production_Option(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF

      IF ( Enabled(iProc_IMD) ) THEN
        DO iCh = 1, 2
          iS1        = iCh
          iS2        = 5 - iCh
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          DO iE2 = 1, nEnergy
            iB       = ( iS2 - 1 ) * nEnergy + iE2
            PopB     = Point%Occupations(iB)
            VacB     = Point%ActualVacancies(iB)
            TB       = Point%TargetValues(iB)
            VB       = Point%Vacancies(iB)
            DepB     = Point%Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nEnergy
              iA   = ( iS1 - 1 ) * nEnergy + iE1
              Gain = Rates%FlavorGain(iE1,iE2,iCh,iFlav_IMD)
              Loss = Rates%FlavorLoss(iE1,iE2,iCh,iFlav_IMD)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA   = Point%Occupations(iA)
              VacA   = Point%ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              IF ( UseDep ) THEN
                CurrentValue = ( ( -( Gain * VB * Point%Departures(iA) ) - ( Loss * TB * Point%Departures(iA) ) ) &
                               + ( -( Gain * Point%Vacancies(iA) * DepB ) - ( Loss * Point%TargetValues(iA) * DepB ) ) ) &
                               + ( Gain * Point%Departures(iA) * DepB - Loss * Point%Departures(iA) * DepB )
              ELSE
                CurrentValue = ( Gain * VacA ) * VacB + ( -Loss * PopA ) * PopB
              END IF

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              AccSrcB          = AccSrcB          + CurrentValue
              ProdA            = Gain * VacB
              ProdB            = Gain * VacA
              DampA            = ProdA + Loss * PopB
              DampB            = ProdB + Loss * PopA

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  CALL AccumulateIMDFamilySource &
                    ( iB, ChargeSign, Loss, Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, &
                      PopA, PopB, VacA, VacB, UseDep, CurrentValue, Rates%PreserveIMDProduction, &
                      TargetCoefficients, CoefficientCorrections, FamilySource_Option, FamilyCorrection )
                ELSE
                  FamilySource_Option(1) = FamilySource_Option(1) + ChargeSign * CurrentValue
                  FamilySource_Option(2) = FamilySource_Option(2) - ChargeSign * CurrentValue
                END IF
                IF ( NeedInventory ) THEN
                  SourceInventory_Option(1) = SourceInventory_Option(1) + ABS( CurrentValue )
                  SourceInventory_Option(2) = SourceInventory_Option(2) + ABS( CurrentValue )
                END IF
              END IF

              DampValA         = DampA * InvWA
              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation_Option(iA) = Relaxation_Option(iA) + DampValA
                Production_Option(iA) = Production_Option(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + ( EnergyPerBin(iA) + EpB ) * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory_Option(4) = SourceInventory_Option(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation_Option(iB) = Relaxation_Option(iB) + AccDampB * InvWB
              Production_Option(iB) = Production_Option(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END IF
    ELSE
      DO iFlav = 1, nFlavProcesses
        iProc = FlavorProcessIDOf(iFlav)
        IF ( .NOT. Enabled(iProc) ) CYCLE
        iDiag  = CollisionProcessIndexOf(iProc)
        IsPair = ( iFlav == iFlav_IMD )
        DO iCh = 1, 2
          iS1        = iCh
          iS2        = MERGE( 5 - iCh, iCh + 2, IsPair )
          ChargeSign = REAL( 3 - 2 * iCh, DP )
          DO iE2 = 1, nEnergy
            iB       = ( iS2 - 1 ) * nEnergy + iE2
            PopB     = Point%Occupations(iB)
            VacB     = Point%ActualVacancies(iB)
            TB       = Point%TargetValues(iB)
            VB       = Point%Vacancies(iB)
            DepB     = Point%Departures(iB)
            StB      = InSterbenz(iB)
            InvWB    = InvW(iB)
            EpB      = EnergyPerBin(iB)
            AccSrcB  = Zero
            AccDampB = Zero
            AccProdB = Zero

            DO iE1 = 1, nEnergy
              iA   = ( iS1 - 1 ) * nEnergy + iE1
              Gain = Rates%FlavorGain(iE1,iE2,iCh,iFlav)
              Loss = Rates%FlavorLoss(iE1,iE2,iCh,iFlav)
              IF ( Gain < Zero .OR. Loss < Zero ) RETURN

              PopA   = Point%Occupations(iA)
              VacA   = Point%ActualVacancies(iA)
              InvWA  = InvW(iA)
              UseDep = InSterbenz(iA) .AND. StB
              CurrentValue = ComputeReactionCurrent &
                ( IsPair, UseDep, Gain, Loss, Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, &
                  PopA, PopB, VacA, VacB, Point%Departures(iA), DepB )

              SourceNumber(iA) = SourceNumber(iA) + CurrentValue * InvWA
              IF ( IsPair ) THEN
                AccSrcB      = AccSrcB + CurrentValue
                ProdA        = Gain * VacB
                ProdB        = Gain * VacA
                DampA        = ProdA + Loss * PopB
                DampB        = ProdB + Loss * PopA
                EnergyFactor = EnergyPerBin(iA) + EpB
              ELSE
                AccSrcB      = AccSrcB - CurrentValue
                ProdA        = Gain * PopB
                ProdB        = Loss * PopA
                DampA        = ProdA + Loss * VacB
                DampB        = Gain * VacA + ProdB
                EnergyFactor = EnergyPerBin(iA) - EpB
              END IF

              IF ( NeedFamily ) THEN
                IF ( GroupFamilyValues ) THEN
                  IF ( IsPair ) THEN
                    CALL AccumulateIMDFamilySource &
                      ( iB, ChargeSign, Loss, Point%TargetValues(iA), TB, Point%Vacancies(iA), VB, &
                        PopA, PopB, VacA, VacB, UseDep, CurrentValue, Rates%PreserveIMDProduction, &
                        TargetCoefficients, CoefficientCorrections, FamilySource_Option, FamilyCorrection )
                  ELSE
                    CALL AccumulateFamilySource(  ChargeSign * CurrentValue, FamilySource_Option(1), FamilyCorrection(1) )
                    CALL AccumulateFamilySource( -ChargeSign * CurrentValue, FamilySource_Option(2), FamilyCorrection(2) )
                  END IF
                ELSE
                  FamilySource_Option(1) = FamilySource_Option(1) + ChargeSign * CurrentValue
                  FamilySource_Option(2) = FamilySource_Option(2) - ChargeSign * CurrentValue
                END IF
                IF ( NeedInventory ) THEN
                  SourceInventory_Option(1) = SourceInventory_Option(1) + ABS( CurrentValue )
                  SourceInventory_Option(2) = SourceInventory_Option(2) + ABS( CurrentValue )
                END IF
              END IF

              IF ( NeedMuonDestruction ) THEN
                IF ( iFlav == iFlav_LFE ) THEN
                  MuonDestruction_Option(2) = MuonDestruction_Option(2) + ProdB * VacB
                ELSE
                  MuonDestruction_Option(2) = MuonDestruction_Option(2) + ProdA * VacA
                END IF
              END IF

              DampValA         = DampA * InvWA
              TotalDamping(iA) = TotalDamping(iA) + DampValA
              AccDampB         = AccDampB         + DampB
              IF ( NeedDamping ) THEN
                Relaxation_Option(iA) = Relaxation_Option(iA) + DampValA
                Production_Option(iA) = Production_Option(iA) + ProdA * InvWA
                AccProdB              = AccProdB              + ProdB
              END IF
              IF ( NeedNative ) NativeSource_Option(4) = NativeSource_Option(4) + EnergyFactor * CurrentValue
              IF ( NeedInventory ) THEN
                SourceInventory_Option(4) = SourceInventory_Option(4) &
                  + ( EnergyPerBin(iA) + EpB ) * ABS( CurrentValue )
              END IF
              IF ( NeedProcessDiag ) THEN
                DampValB = DampB * InvWB
                CALL RecordPairDiagnostics &
                  ( IsPair, .TRUE., iDiag, iA, iB, ChargeSign, CurrentValue, InvWA, InvWB, &
                    EnergyFactor, DampValA, DampValB, EnergyWeights_Option, Point%Flux, &
                    SourceByProcess_Option, SpectralSourceByProcess_Option )
              END IF
            END DO

            SourceNumber(iB) = SourceNumber(iB) + AccSrcB  * InvWB
            TotalDamping(iB) = TotalDamping(iB) + AccDampB * InvWB
            IF ( NeedDamping ) THEN
              Relaxation_Option(iB) = Relaxation_Option(iB) + AccDampB * InvWB
              Production_Option(iB) = Production_Option(iB) + AccProdB * InvWB
            END IF
          END DO
        END DO
      END DO
    END IF

    ! 5. Zeroth-angular-kernel flux damping and final family contraction
    IF ( NeedDamping ) AngularDamping_Option = TotalDamping
    DO iBin = 1, nBins
      SourceFlux(:,iBin) = -TotalDamping(iBin) * Point%Flux(:,iBin)
      IF ( NeedProcessDiag ) THEN
        DO iDiag = 1, nC
          ProcessAngularOpacity = Rates%SigmaByProcess(iBin,iDiag)
          IF ( iDiag == iC_EmAb ) ProcessAngularOpacity = ProcessAngularOpacity + Rates%Chi(iBin)
          SourceByProcess_Option(5:7,iDiag) = SourceByProcess_Option(5:7,iDiag) &
            - EnergyWeights_Option(iBin) * ProcessAngularOpacity * Point%Flux(:,iBin)
          SpectralSourceByProcess_Option(2:4,iBin,iDiag) = &
            SpectralSourceByProcess_Option(2:4,iBin,iDiag) - ProcessAngularOpacity * Point%Flux(:,iBin)
        END DO
      END IF
      DO iComp = 1, 3
        IF ( NeedNative ) THEN
          NativeSource_Option(4+iComp) = NativeSource_Option(4+iComp) &
            + EnergyWeights_Option(iBin) * SourceFlux(iComp,iBin)
        END IF
        IF ( NeedInventory ) THEN
          SourceInventory_Option(4+iComp) = SourceInventory_Option(4+iComp) &
            + EnergyWeights_Option(iBin) * TotalDamping(iBin) * ABS( Point%Flux(iComp,iBin) )
        END IF
      END DO
    END DO

    IF ( GroupFamilyValues ) THEN
      CALL FinalizeFamilySource &
        ( Point%TargetValues, TargetCoefficients, CoefficientCorrections, &
          FamilySource_Option, FamilyCorrection )
    END IF
    IF ( NeedNative ) NativeSource_Option(1:3) = FamilySource_Option
    Error = 0
  END SUBROUTINE ComputeCollisionSources_Core


  PURE SUBROUTINE RecordPairDiagnostics &
    ( IsPair, IsFlavor, iDiag, iA, iB, ChargeSign, CurrentValue, InvWA, InvWB, &
      EnergyFactor, DampValA, DampValB, EnergyWeights, Flux, &
      SourceByProcess, SpectralSourceByProcess )
    ! Shared per-process diagnostic accumulation (only executed on accepted stage).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    LOGICAL,  INTENT(in)    :: IsPair, IsFlavor
    INTEGER,  INTENT(in)    :: iDiag, iA, iB
    REAL(DP), INTENT(in)    :: ChargeSign, CurrentValue, InvWA, InvWB, EnergyFactor
    REAL(DP), INTENT(in)    :: DampValA, DampValB, EnergyWeights(:), Flux(:,:)
    REAL(DP), INTENT(inout) :: SourceByProcess(7,nC), SpectralSourceByProcess(:,:,:)

    SpectralSourceByProcess(1,iA,iDiag) = SpectralSourceByProcess(1,iA,iDiag) + CurrentValue * InvWA
    IF ( IsPair ) THEN
      SpectralSourceByProcess(1,iB,iDiag) = SpectralSourceByProcess(1,iB,iDiag) + CurrentValue * InvWB
    ELSE
      SpectralSourceByProcess(1,iB,iDiag) = SpectralSourceByProcess(1,iB,iDiag) - CurrentValue * InvWB
    END IF
    IF ( IsFlavor ) THEN
      SourceByProcess(1,iDiag) = SourceByProcess(1,iDiag) + ChargeSign * CurrentValue
      SourceByProcess(2,iDiag) = SourceByProcess(2,iDiag) - ChargeSign * CurrentValue
    END IF
    SourceByProcess(4,iDiag)   = SourceByProcess(4,iDiag) + EnergyFactor * CurrentValue
    SourceByProcess(5:7,iDiag) = SourceByProcess(5:7,iDiag) &
      - EnergyWeights(iA) * DampValA * Flux(:,iA) - EnergyWeights(iB) * DampValB * Flux(:,iB)
    SpectralSourceByProcess(2:4,iA,iDiag) = SpectralSourceByProcess(2:4,iA,iDiag) - DampValA * Flux(:,iA)
    SpectralSourceByProcess(2:4,iB,iDiag) = SpectralSourceByProcess(2:4,iB,iDiag) - DampValB * Flux(:,iB)
  END SUBROUTINE RecordPairDiagnostics


  SUBROUTINE ComputeMovingIncrement &
    ( DnuOld, InuOld_Ortho, BetaOld, dDnu, dInu_Ortho, dBeta, &
      NativeIncrement, ExchangeIncrement, FrameRemainder, Error, Dnu_Option, Inu_Ortho_Option )
    ! Exact finite O(v) frame-moment increments in orthonormal coordinates (c = 1).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: DnuOld, InuOld_Ortho(3), BetaOld(3), dDnu, dInu_Ortho(3), dBeta(3)
    REAL(DP), INTENT(out) :: NativeIncrement(4), ExchangeIncrement(4), FrameRemainder(4)
    INTEGER,  INTENT(out) :: Error
    REAL(DP), INTENT(in), OPTIONAL :: Dnu_Option, Inu_Ortho_Option(3)

    REAL(DP) :: OldP(3,3), PressureInc(3,3), Beta(3), AlphaVal, KappaVal(3)

    NativeIncrement   = Zero
    ExchangeIncrement = Zero
    FrameRemainder    = Zero
    CALL ComputeMinerboPressure_Scalar( DnuOld, InuOld_Ortho, OldP, Error )
    IF ( Error /= 0 ) RETURN
    CALL ComputeMinerboPressureIncrement_Real( DnuOld, InuOld_Ortho, dDnu, dInu_Ortho, PressureInc, Error, &
                                               DnuNew_Option=Dnu_Option, InuNew_Ortho_Option=Inu_Ortho_Option )
    IF ( Error /= 0 ) RETURN

    Beta                   = BetaOld + dBeta
    AlphaVal               = DOT_PRODUCT( Beta, dInu_Ortho ) + DOT_PRODUCT( dBeta, InuOld_Ortho )
    KappaVal               = MATMUL( PressureInc, Beta ) + MATMUL( OldP, dBeta )
    NativeIncrement(1)     = dDnu + AlphaVal
    NativeIncrement(2:4)   = dInu_Ortho + KappaVal
    ExchangeIncrement(1)   = dDnu + Two * AlphaVal
    ExchangeIncrement(2:4) = NativeIncrement(2:4) + Beta * dDnu + dBeta * DnuOld
    FrameRemainder(1)      = DOT_PRODUCT( dBeta, InuOld_Ortho ) - DOT_PRODUCT( Beta, KappaVal )
    FrameRemainder(2:4)    = dBeta * DnuOld - Beta * AlphaVal
    Error = 0
  END SUBROUTINE ComputeMovingIncrement


  SUBROUTINE ComputeMovingMoments( Dnu, Inu_Ortho, Beta, NativeMoments, ExchangeMoments, Error )
    ! First-order moving-frame native and exchange moments in orthonormal coordinates (c = 1).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Dnu, Inu_Ortho(3), Beta(3)
    REAL(DP), INTENT(out) :: NativeMoments(4), ExchangeMoments(4)
    INTEGER,  INTENT(out) :: Error

    REAL(DP) :: Pressure(3,3), FluxDot

    NativeMoments   = Zero
    ExchangeMoments = Zero
    CALL ComputeMinerboPressure_Scalar( Dnu, Inu_Ortho, Pressure, Error )
    IF ( Error /= 0 ) RETURN
    FluxDot              = DOT_PRODUCT( Beta, Inu_Ortho )
    NativeMoments(1)     = Dnu + FluxDot
    NativeMoments(2:4)   = Inu_Ortho + MATMUL( Pressure, Beta )
    ExchangeMoments(1)   = Dnu + Two * FluxDot
    ExchangeMoments(2:4) = NativeMoments(2:4) + Beta * Dnu
    Error = 0
  END SUBROUTINE ComputeMovingMoments


  SUBROUTINE CheckConservation( Value, Inventory, TestStatus, Error )
    ! Scalar conservation check against binary64 roundoff (sec:acceptanceexact).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Value, Inventory
    INTEGER,  INTENT(out) :: TestStatus, Error
    CALL CompareAcceptance( Value, Inventory, ConservationRoundoffFactor * EPSILON( One ), Zero, &
                            TestStatus, Error, AbsoluteFloor_Option=ConservationAbsoluteFloor )
  END SUBROUTINE CheckConservation


  SUBROUTINE InitializeAcceptanceWork( nEnergy, nSpecies, Workspace, Error )
    INTEGER,                                INTENT(in)    :: nEnergy, nSpecies
    TYPE(CollisionAcceptanceWorkspaceType), INTENT(inout) :: Workspace
    INTEGER,                                INTENT(out)   :: Error
    INTEGER :: iStat

    CALL FinalizeAcceptanceWork( Workspace )
    Error = 1
    IF ( nEnergy < 1 .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    ALLOCATE( Workspace%Weighted(nEnergy), Workspace%UnitValues(nEnergy), STAT=iStat )
    IF ( iStat /= 0 ) THEN
      Error = 5
      RETURN
    END IF
    Workspace%UnitValues = One
    Workspace%OwnsStorage = .TRUE.
    Error = 0
  END SUBROUTINE InitializeAcceptanceWork


  SUBROUTINE FinalizeAcceptanceWork( Workspace )
    TYPE(CollisionAcceptanceWorkspaceType), INTENT(inout) :: Workspace
    IF ( Workspace%OwnsStorage ) THEN
      IF ( ASSOCIATED( Workspace%Weighted ) )   DEALLOCATE( Workspace%Weighted )
      IF ( ASSOCIATED( Workspace%UnitValues ) ) DEALLOCATE( Workspace%UnitValues )
    END IF
    NULLIFY( Workspace%Weighted, Workspace%UnitValues )
    Workspace%OwnsStorage = .FALSE.
  END SUBROUTINE FinalizeAcceptanceWork


  SUBROUTINE ComputeAcceptanceNorm( Weights, Values, Divisors, Weighted, NormValue, Error )
    ! sec:acceptanceexact: sqrt(sum_i Weights(i)*(Values(i)/Divisors(i))^2) via VectorNorm2_Kernel.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)    :: Weights(:), Values(:), Divisors(:)
    REAL(DP), INTENT(inout) :: Weighted(:)
    REAL(DP), INTENT(out)   :: NormValue
    INTEGER,  INTENT(out)   :: Error

    REAL(DP) :: LargestEntry, UnitNorm
    INTEGER  :: nVal, iVal

    Error     = 1
    NormValue = Zero
    nVal      = SIZE( Values )
    IF ( nVal < 1 .OR. SIZE( Weights ) /= nVal .OR. SIZE( Divisors ) /= nVal .OR. SIZE( Weighted ) /= nVal ) RETURN
    IF ( ANY( Weights <= Zero ) .OR. ANY( Divisors <= Zero ) ) RETURN

    DO iVal = 1, nVal
      Weighted(iVal) = ( SQRT( Weights(iVal) ) * Values(iVal) ) / Divisors(iVal)
    END DO
    LargestEntry = MAXVAL( ABS( Weighted ) )
    IF ( LargestEntry == Zero ) THEN
      Error = 0
      RETURN
    END IF
    Weighted = Weighted / LargestEntry
    CALL VectorNorm2_Kernel( nVal, Weighted, 1, UnitNorm )
    NormValue = LargestEntry * UnitNorm
    Error     = 0
  END SUBROUTINE ComputeAcceptanceNorm


  SUBROUTINE CompareAcceptance( Value, ScaleValue, Tolerance, FloorValue, TestStatus, Error, AbsoluteFloor_Option )
    ! sec:acceptanceexact: |Value| < MAX(Tolerance * MAX(ScaleValue, FloorValue), AbsoluteFloor).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Value, ScaleValue, Tolerance, FloorValue
    REAL(DP), INTENT(in), OPTIONAL :: AbsoluteFloor_Option
    INTEGER,  INTENT(out) :: TestStatus, Error

    REAL(DP) :: Denom, AbsFloor

    Error      = 1
    TestStatus = 0
    AbsFloor   = Zero
    IF ( PRESENT( AbsoluteFloor_Option ) ) AbsFloor = AbsoluteFloor_Option
    IF ( .NOT. IEEE_IS_FINITE( Value ) .OR. .NOT. IEEE_IS_FINITE( ScaleValue ) &
         .OR. .NOT. IEEE_IS_FINITE( Tolerance ) .OR. .NOT. IEEE_IS_FINITE( FloorValue ) &
         .OR. .NOT. IEEE_IS_FINITE( AbsFloor ) ) RETURN
    IF ( MIN( ScaleValue, FloorValue, AbsFloor ) < Zero .OR. Tolerance <= Zero ) RETURN

    TestStatus = 2
    Error      = 0
    IF ( Value == Zero ) THEN
      TestStatus = 1
      RETURN
    END IF
    Denom = MAX( ScaleValue, FloorValue )
    IF ( Denom == Zero .AND. AbsFloor == Zero ) RETURN
    IF ( ABS( Value ) < MAX( Tolerance * Denom, AbsFloor ) ) TestStatus = 1
  END SUBROUTINE CompareAcceptance


  SUBROUTINE InitializeAcceptance_TwoMoment_OrderV &
    ( nEnergy, nSpecies, NumberWeights, Cap, InitialResidual, InitialDamping, Data, Error )
    ! sec:acceptanceexact: freeze N_s^in = max_j || sqrt(W)*R_j/d_j || and stage weights/cap.
    ! Reuses pre-allocated Data%InitialRadiationNorm and Data%NumberWeights when extents match
    ! so GPU device execution performs zero dynamic allocations.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,                       INTENT(in)    :: nEnergy, nSpecies
    REAL(DP),                      INTENT(in)    :: NumberWeights(:), Cap
    REAL(DP),                      INTENT(in)    :: InitialResidual(:,:), InitialDamping(:,:)
    TYPE(CollisionAcceptanceType), INTENT(inout) :: Data
    INTEGER,                       INTENT(out)   :: Error

    REAL(DP) :: Weighted(nMaxStackBins), NormValue
    INTEGER  :: nBins, iSpecies, iField, iFirst, iLast, iStat
    LOGICAL  :: HaveStorage

    Data%Ready = .FALSE.
    Error = 1
    IF ( nEnergy < 1 .OR. nEnergy > nMaxStackBins .OR. nSpecies < 2 .OR. nSpecies > 6 .OR. MOD( nSpecies, 2 ) /= 0 ) RETURN
    nBins = nEnergy * nSpecies
    IF ( SIZE( NumberWeights ) /= nBins .OR. ANY( SHAPE( InitialResidual ) /= [ 4, nBins ] ) &
         .OR. ANY( SHAPE( InitialDamping ) /= [ 4, nBins ] ) ) RETURN
    IF ( .NOT. IEEE_IS_FINITE( Cap ) .OR. Cap <= Zero .OR. Cap > One ) RETURN
    IF ( .NOT. ALL( IEEE_IS_FINITE( NumberWeights ) ) .OR. .NOT. ALL( IEEE_IS_FINITE( InitialDamping ) ) ) RETURN
    IF ( ANY( NumberWeights <= Zero ) .OR. ANY( InitialDamping < One ) ) RETURN

    HaveStorage = ASSOCIATED( Data%InitialRadiationNorm ) .AND. ASSOCIATED( Data%NumberWeights )
    IF ( HaveStorage ) HaveStorage = ( SIZE( Data%InitialRadiationNorm ) == nSpecies ) &
                                     .AND. ( SIZE( Data%NumberWeights ) == nBins )
    IF ( .NOT. HaveStorage ) THEN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL FinalizeAcceptance_TwoMoment_OrderV( Data )
      ALLOCATE( Data%InitialRadiationNorm(nSpecies), Data%NumberWeights(nBins), STAT=iStat )
      IF ( iStat /= 0 ) THEN
        Data%OwnsStorage = .TRUE.
        CALL FinalizeAcceptance_TwoMoment_OrderV( Data )
        Error = 5
        RETURN
      END IF
      Data%OwnsStorage = .TRUE.
#else
      Error = 5
      RETURN
#endif
    END IF

    Data%NumberWeights        = NumberWeights
    Data%InitialRadiationNorm = Zero
    DO iSpecies = 1, nSpecies
      iFirst = ( iSpecies - 1 ) * nEnergy + 1
      iLast  = iSpecies * nEnergy
      DO iField = 1, 4
        CALL ComputeAcceptanceNorm( NumberWeights(iFirst:iLast), InitialResidual(iField,iFirst:iLast), &
                                    InitialDamping(iField,iFirst:iLast), Weighted(1:nEnergy), NormValue, Error )
        IF ( Error /= 0 ) RETURN
        Data%InitialRadiationNorm(iSpecies) = MAX( Data%InitialRadiationNorm(iSpecies), NormValue )
      END DO
    END DO

    Data%nEnergy  = nEnergy
    Data%nSpecies = nSpecies
    Data%Cap      = Cap
    Data%Ready    = .TRUE.
    Error         = 0
  END SUBROUTINE InitializeAcceptance_TwoMoment_OrderV


  SUBROUTINE FinalizeAcceptance_TwoMoment_OrderV( Data )
    TYPE(CollisionAcceptanceType), INTENT(inout) :: Data
    IF ( Data%OwnsStorage ) THEN
      IF ( ASSOCIATED( Data%InitialRadiationNorm ) ) DEALLOCATE( Data%InitialRadiationNorm )
      IF ( ASSOCIATED( Data%NumberWeights ) )        DEALLOCATE( Data%NumberWeights )
    END IF
    NULLIFY( Data%InitialRadiationNorm, Data%NumberWeights )
    Data%OwnsStorage = .FALSE.
    Data%Ready       = .FALSE.
    Data%nEnergy     = 0
    Data%nSpecies    = 0
    Data%Cap         = One
  END SUBROUTINE FinalizeAcceptance_TwoMoment_OrderV


  SUBROUTINE CheckAcceptance_TwoMoment_OrderV &
    ( Data, Point, Beta, Composition, IncomingComposition, ActiveComposition, &
      Residual, Damping, Rtol, SourceTolerance, Workspace, Result, Error )
    ! sec:acceptanceexact: check radiation R (Rtol), conservation H (roundoff), matter G (SourceTolerance).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    TYPE(CollisionAcceptanceType),          INTENT(inout) :: Data
    TYPE(CollisionPointType),               INTENT(in)    :: Point
    REAL(DP),                               INTENT(in)    :: Beta(3), Composition(2), IncomingComposition(2)
    LOGICAL,                                INTENT(in)    :: ActiveComposition(2)
    TYPE(CollisionResidualType),            INTENT(in)    :: Residual
    REAL(DP),                               INTENT(in)    :: Damping(:,:), Rtol, SourceTolerance
    TYPE(CollisionAcceptanceWorkspaceType), INTENT(inout) :: Workspace
    TYPE(CollisionAcceptanceResultType),    INTENT(out)   :: Result
    INTEGER,                                INTENT(out)   :: Error

    REAL(DP) :: HFull(7), GFull(7), SourceScale(7), PopNorm, MomentumScale
    INTEGER  :: nBins, nFamilies, nMoments, iRow, iBin, iField, iSpecies, iFirst, iLast, RowIndex(7)

    Result = CollisionAcceptanceResultType()
    Error  = 1
    IF ( .NOT. Data%Ready ) RETURN
    nBins     = Data%nEnergy * Data%nSpecies
    nFamilies = Data%nSpecies / 2
    nMoments  = nFamilies + 4

    IF ( .NOT. Residual%HasSourceInventory .OR. .NOT. Residual%HasConservationInventory ) RETURN
    IF ( .NOT. ASSOCIATED( Point%Occupations ) .OR. .NOT. ASSOCIATED( Point%Flux ) &
         .OR. .NOT. ASSOCIATED( Residual%Radiation ) ) RETURN
    IF ( .NOT. ASSOCIATED( Workspace%Weighted ) .OR. .NOT. ASSOCIATED( Workspace%UnitValues ) ) RETURN
    IF ( SIZE( Point%Occupations ) /= nBins .OR. ANY( SHAPE( Point%Flux ) /= [ 3, nBins ] ) &
         .OR. ANY( SHAPE( Residual%Radiation ) /= [ 4, nBins ] ) .OR. ANY( SHAPE( Damping ) /= [ 4, nBins ] ) ) RETURN
    IF ( SIZE( Workspace%Weighted ) /= Data%nEnergy .OR. SIZE( Workspace%UnitValues ) /= Data%nEnergy ) RETURN
    IF ( Rtol <= Zero .OR. SourceTolerance <= Zero .OR. .NOT. ( ComputeFluxNorm_Scalar( Beta ) < One ) ) RETURN
    IF ( ActiveComposition(2) .AND. nFamilies < 2 ) RETURN
    IF ( .NOT. ALL( Point%Occupations >= Zero .AND. Point%Occupations <= Data%Cap ) .OR. .NOT. ALL( Damping >= One ) ) RETURN

    DO iBin = 1, nBins
      IF ( ANY( ABS( Point%Flux(:,iBin) ) > Point%Occupations(iBin) ) ) RETURN
      IF ( .NOT. ( ComputeFluxNorm_Scalar( Point%Flux(:,iBin) ) <= Point%Occupations(iBin) ) ) RETURN
    END DO
    IF ( ANY( Residual%ConservationInventory < Zero ) .OR. ANY( Residual%MatterSourceInventory < Zero ) ) RETURN

    HFull = [ Residual%Conservation(1:2), Residual%TauConservation, Residual%Conservation(3:6) ]
    GFull = [ Residual%MatterSource(1:2), Zero,                     Residual%MatterSource(3:6) ]
    Result%ConservationResidual = HFull
    Result%ConservationScale    = Residual%ConservationInventory
    Result%SourceResidual       = GFull

    DO iRow = 1, nFamilies
      RowIndex(iRow) = iRow
    END DO
    RowIndex(nFamilies+1:nMoments) = [ 4, 5, 6, 7 ]

    DO iSpecies = 1, Data%nSpecies
      iFirst = ( iSpecies - 1 ) * Data%nEnergy + 1
      iLast  = iSpecies * Data%nEnergy
      CALL ComputeAcceptanceNorm( Data%NumberWeights(iFirst:iLast), Point%Occupations(iFirst:iLast), &
                                  Workspace%UnitValues, Workspace%Weighted, PopNorm, Error )
      IF ( Error /= 0 ) RETURN
      Result%SpeciesScale(iSpecies) = MAX( PopNorm, 0.01_DP * Data%InitialRadiationNorm(iSpecies) )
      DO iField = 1, 4
        CALL ComputeAcceptanceNorm( Data%NumberWeights(iFirst:iLast), Residual%Radiation(iField,iFirst:iLast), &
                                    Damping(iField,iFirst:iLast), Workspace%Weighted, &
                                    Result%RadiationNorm(iField,iSpecies), Error )
        IF ( Error /= 0 ) RETURN
        CALL CompareAcceptance( Result%RadiationNorm(iField,iSpecies), Result%SpeciesScale(iSpecies), &
                                Rtol, Zero, Result%RadiationTest(iField,iSpecies), Error )
        IF ( Error /= 0 ) RETURN
      END DO
    END DO

    DO iRow = 1, nMoments
      iBin = RowIndex(iRow)
      CALL CheckConservation( HFull(iBin), Residual%ConservationInventory(iBin), Result%ConservationTest(iBin), Error )
      IF ( Error /= 0 ) RETURN
    END DO

    SourceScale = Residual%MatterSourceInventory
    DO iRow = 1, MIN( 2, nFamilies )
      SourceScale(iRow) = ABS( Composition(iRow) ) + ABS( Composition(iRow) + GFull(iRow) ) &
                        + ABS( IncomingComposition(iRow) )
    END DO
    MomentumScale = MAXVAL( SourceScale(5:7) )
    IF ( MomentumScale > Zero ) THEN
      CALL VectorNorm2_Kernel( 3, SourceScale(5:7) / MomentumScale, 1, PopNorm )
      MomentumScale = MomentumScale * PopNorm
    END IF
    SourceScale(5:7)   = MomentumScale
    Result%SourceScale = SourceScale

    DO iRow = 1, 7
      IF ( iRow == 3 ) CYCLE
      IF ( iRow <= 2 ) THEN
        IF ( iRow > nFamilies .OR. .NOT. ActiveComposition(iRow) ) CYCLE
      END IF
      CALL CompareAcceptance( GFull(iRow), SourceScale(iRow), SourceTolerance, SQRT( TINY( One ) ), &
                              Result%SourceTest(iRow), Error )
      IF ( Error /= 0 ) RETURN
    END DO

    Error           = 0
    Result%Accepted = .NOT. ( ANY( Result%RadiationTest == 2 ) &
      .OR. ANY( Result%ConservationTest == 2 ) .OR. ANY( Result%SourceTest == 2 ) )
  END SUBROUTINE CheckAcceptance_TwoMoment_OrderV

END MODULE TwoMoment_BalancedCollisionModule_OrderV
