#ifdef THORNADO_DEBUG
#define THORNADO_DEBUG_EOS
#endif

MODULE EquationOfStateModule_TABLE

  USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: ERROR_UNIT
  USE mpi, ONLY: MPI_COMM_WORLD, MPI_ABORT
#ifdef MICROPHYSICS_WEAKLIB

  ! --- weaklib modules --------------------------

  USE wlIOModuleHDF, ONLY: &
    InitializeHDF, &
    FinalizeHDF
  USE wlEOSIOModuleHDF, ONLY: &
    ReadEquationOfStateTableHDF
  USE wlEquationOfStateTableModule, ONLY: &
    EquationOfStateCompOSETableType
#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
  USE wlEOSComponentsSeparateInversionModule, ONLY: &
    InitializeEOSComponentsInversion, &
    ComputeTemperatureWith_DEYpYl_Single_Guess_Error, &
    ComputeTemperatureWith_DEYpYl_Inc_Single_Guess_Error, &
    ComputeTemperatureWith_DEYpYl_Single_Guess_NoError, &
    ComputeTemperatureWith_DEYpYl_Single_NoGuess_Error, &
    ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError, &
    ComputeTemperatureWith_DPYpYl_Single_NoGuess_Error, &
    DescribeEOSComponentsInversionError
#else
  USE wlEOSComponentsCombinedInversionModule, ONLY: &
    InitializeEOSComponentsInversion, &
    ComputeTemperatureWith_DEYpYl_Single_Guess_Error, &
    ComputeTemperatureWith_DEYpYl_Inc_Single_Guess_Error, &
    ComputeTemperatureWith_DEYpYl_Single_Guess_NoError, &
    ComputeTemperatureWith_DEYpYl_Single_NoGuess_Error, &
    ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError, &
    ComputeTemperatureWith_DPYpYl_Single_NoGuess_Error, &
    DescribeEOSComponentsInversionError
#endif
  USE wlInterpolationModule, ONLY: &
    LogInterpolateSingleVariable_3D_Custom_Point, &
    LogInterpolateDifferentiateSingleVariable_3D_Custom_Point
  USE wlLeptonEOSTableModule, ONLY: &
    HelmTableType, MuonHelmGeneratorConstants, DeallocateHelmholtzTable
  USE wlLeptonPhotonGasEOS, ONLY: &
    LeptonGasType, PhotonGasType, &
    LeptonGasEOS,  PhotonGasEOS , &
    GetPhotonLeptonGasEOS, EvaluateLeptonChemicalPotential, &
    ComputePairLeptonFraction, ComputePairDegeneracy, &
    PairSymmetricEtaMin
  USE wlEosConstantsModule, ONLY: kmev
  USE wlHelmIOModuleHDF, ONLY: &
    ReadHelmholtzTableHDF
  USE wlEOSComponentsThermodynamicsModule, ONLY: &
    ComputeTotalEPS_CS
  USE wlSoundSpeedModule, ONLY: &
    CalculateSoundSpeed_Combined, &
    CalculateSoundSpeed_Separate
  USE wlInterpolationUtilitiesModule, ONLY: &
    Index1D_Lin, Index1D_Log, &
    GetIndexAndDelta_Log, GetIndexAndDelta_Lin, &
    LinearInterpDeriv_Array_Point,TriLinear

  ! ----------------------------------------------

#endif

  USE KindModule, ONLY: &
    DP, Zero, Half, One
  USE UnitsModule, ONLY: &
    AtomicMassUnit, &
    BoltzmannConstant, &
    Gram, &
    Centimeter, &
    Second, &
    Kelvin, &
    Dyne, &
    Erg, &
    MeV


  IMPLICIT NONE
  PRIVATE

  ! Read-only startup provenance for application failure/replay records.
  CHARACTER(256), PUBLIC, PROTECTED :: &
    EquationOfStateTableName
  INTEGER :: &
    iD_T, iT_T, iYp_T, &
    iP_T, iS_T, iE_T, iMe_T, iMp_T, iMn_T, &
    iXp_T, iXn_T, iXa_T, iXh_T, iAh_T, iGm_T, &
    iEmp_T, iEmn_T, iSep_T, iSen_T
  REAL(DP) :: &
    UnitD, UnitT, UnitY, &
    UnitP, UnitS, UnitE, UnitMl, UnitMp, UnitMn, &
    UnitXp, UnitXn, UnitXa, UnitXh, UnitAh, UnitGm, &
    UnitEmp, UnitEmn, UnitSep, UnitSen
  REAL(DP), PUBLIC :: &
    EOS_OS_P, EOS_OS_S, EOS_OS_E, EOS_OS_Mp, EOS_OS_Mn, &
    OS_Xp, OS_Xn, OS_Xa, OS_Xh, OS_Ah, OS_Gm, &
    OS_Emp, OS_Emn, OS_Sep, OS_Sen
  REAL(DP), PARAMETER :: &
    BaryonMass = AtomicMassUnit
  REAL(DP), DIMENSION(:), ALLOCATABLE :: &
    EOS_D_T, EOS_T_T, EOS_Yp_T
  REAL(DP), DIMENSION(:,:,:), ALLOCATABLE :: &
    EOS_P_T, EOS_S_T, EOS_E_T, EOS_Mp_T, EOS_Mn_T, &
    Xp_T, Xn_T, Xa_T, Xh_T, Ah_T, Gm_T, &
    Emp_T, Emn_T, Sep_T, Sen_T
#ifdef MICROPHYSICS_WEAKLIB
  LOGICAL :: UsingExternalEOS
  TYPE(EquationOfStateCompOSETableType), POINTER :: EOS
  TYPE(HelmTableType) :: EOS_HelmTableElectrons
  TYPE(HelmTableType) :: EOS_HelmTableMuons
#endif
  REAL(DP), PUBLIC :: Eos_MinD
  ! Retained for input compatibility.  The full-LTE muon EOS is no longer
  ! switched by this density; charged-current activation is controlled by the
  ! opacity mask.

  PUBLIC :: InitializeEquationOfState_TABLE
  PUBLIC :: FinalizeEquationOfState_TABLE
  PUBLIC :: ApplyChemicalPotentialShift_TABLE
  PUBLIC :: ApplyEquationOfState_TABLE
  PUBLIC :: ComputeTemperatureFromPressure_TABLE
  PUBLIC :: ComputeTemperatureFromSpecificInternalEnergy_TABLE
  PUBLIC :: ComputeThermodynamicStates_Primitive_TABLE
  PUBLIC :: ComputeThermodynamicStates_Auxiliary_TABLE
  PUBLIC :: ComputePressureFromPrimitive_TABLE
  PUBLIC :: ComputePressureFromSpecificInternalEnergy_TABLE
  PUBLIC :: ComputeSoundSpeedFromPrimitive_TABLE
  PUBLIC :: ComputePressureAndSoundSpeedFromPrimitive_TABLE
  PUBLIC :: ComputeAuxiliary_Fluid_TABLE
  PUBLIC :: ComputePressure_TABLE
  PUBLIC :: ComputeSpecificInternalEnergy_TABLE
  PUBLIC :: ComputeElectronChemicalPotential_TABLE
  PUBLIC :: ComputeMuonChemicalPotential_TABLE
  PUBLIC :: ComputeMuonFractionFromDegeneracy_TABLE
  PUBLIC :: ComputeProtonChemicalPotential_TABLE
  PUBLIC :: ComputeNeutronChemicalPotential_TABLE
  PUBLIC :: ComputeProtonMassFraction_TABLE
  PUBLIC :: ComputeNeutronMassFraction_TABLE
  PUBLIC :: ComputeHeavyMassFraction_TABLE
  PUBLIC :: ComputeHeavyMassNumber_TABLE
  PUBLIC :: ComputeElectronNeutrinoChemicalPotential_TABLE
  PUBLIC :: ComputeMuonNeutrinoChemicalPotential_TABLE

  ! These are not present in the old weaklib table
  PUBLIC :: ComputeProtonEffectiveMass_TABLE
  PUBLIC :: ComputeNeutronEffectiveMass_TABLE
  PUBLIC :: ComputeProtonSelfEnergy_TABLE
  PUBLIC :: ComputeNeutronSelfEnergy_TABLE

  REAL(DP), PUBLIC :: Min_D, Min_T, Min_Y
  REAL(DP), PUBLIC :: Max_D, Max_T, Max_Y


  INTERFACE ApplyEquationOfState_TABLE
    MODULE PROCEDURE ApplyEquationOfState_TABLE_Scalar
    MODULE PROCEDURE ApplyEquationOfState_TABLE_Vector
  END INTERFACE ApplyEquationOfState_TABLE

  INTERFACE ComputePressure_TABLE
    MODULE PROCEDURE ComputePressure_TABLE_Scalar
    MODULE PROCEDURE ComputePressure_TABLE_Vector
  END INTERFACE ComputePressure_TABLE

  INTERFACE ComputeSpecificInternalEnergy_TABLE
    MODULE PROCEDURE ComputeSpecificInternalEnergy_TABLE_Scalar
    MODULE PROCEDURE ComputeSpecificInternalEnergy_TABLE_Vector
  END INTERFACE ComputeSpecificInternalEnergy_TABLE

  INTERFACE ComputePressureFromPrimitive_TABLE
    MODULE PROCEDURE ComputePressureFromPrimitive_TABLE_Scalar
    MODULE PROCEDURE ComputePressureFromPrimitive_TABLE_Vector
  END INTERFACE ComputePressureFromPrimitive_TABLE

  INTERFACE ComputePressureFromSpecificInternalEnergy_TABLE
    MODULE PROCEDURE ComputePressureFromSpecificInternalEnergy_TABLE_Scalar
    MODULE PROCEDURE ComputePressureFromSpecificInternalEnergy_TABLE_Vector
  END INTERFACE ComputePressureFromSpecificInternalEnergy_TABLE

  INTERFACE ComputeSoundSpeedFromPrimitive_TABLE
    MODULE PROCEDURE ComputeSoundSpeedFromPrimitive_TABLE_Scalar
    MODULE PROCEDURE ComputeSoundSpeedFromPrimitive_TABLE_Vector
  END INTERFACE ComputeSoundSpeedFromPrimitive_TABLE

  INTERFACE ComputePressureAndSoundSpeedFromPrimitive_TABLE
    MODULE PROCEDURE ComputePressureAndSoundSpeedFromPrimitive_TABLE_Scalar
    MODULE PROCEDURE ComputePressureAndSoundSpeedFromPrimitive_TABLE_Vector
  END INTERFACE ComputePressureAndSoundSpeedFromPrimitive_TABLE

  INTERFACE ComputeThermodynamicStates_Primitive_TABLE
    MODULE PROCEDURE ComputeThermodynamicStates_Primitive_TABLE_Scalar
    MODULE PROCEDURE ComputeThermodynamicStates_Primitive_TABLE_Vector
  END INTERFACE ComputeThermodynamicStates_Primitive_TABLE

  INTERFACE ComputeThermodynamicStates_Auxiliary_TABLE
    MODULE PROCEDURE ComputeThermodynamicStates_Auxiliary_TABLE_Scalar
    MODULE PROCEDURE ComputeThermodynamicStates_Auxiliary_TABLE_Vector
  END INTERFACE ComputeThermodynamicStates_Auxiliary_TABLE

  INTERFACE ComputeAuxiliary_Fluid_TABLE
    MODULE PROCEDURE ComputeAuxiliary_Fluid_TABLE_Scalar
    MODULE PROCEDURE ComputeAuxiliary_Fluid_TABLE_Vector
  END INTERFACE ComputeAuxiliary_Fluid_TABLE

  INTERFACE ComputeTemperatureFromSpecificInternalEnergy_TABLE
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_NE
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_E
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_NE
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_E
    MODULE PROCEDURE ComputeTemperatureFromEnergyIncrement_TABLE_Scalar_G_E
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Vector
  END INTERFACE ComputeTemperatureFromSpecificInternalEnergy_TABLE

  INTERFACE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_NE
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_E
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_NE
    MODULE PROCEDURE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_E
    MODULE PROCEDURE ComputeTemperatureFromEnergyIncrement_TABLE_Scalar_G_E
  END INTERFACE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar

  INTERFACE ComputeTemperatureFromPressure_TABLE
    MODULE PROCEDURE ComputeTemperatureFromPressure_TABLE_Scalar
    MODULE PROCEDURE ComputeTemperatureFromPressure_TABLE_Vector
  END INTERFACE ComputeTemperatureFromPressure_TABLE

  INTERFACE ComputeElectronChemicalPotential_TABLE
    MODULE PROCEDURE ComputeElectronChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeElectronChemicalPotential_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeMuonChemicalPotential_TABLE
    MODULE PROCEDURE ComputeMuonChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeMuonChemicalPotential_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeMuonFractionFromDegeneracy_TABLE
    MODULE PROCEDURE ComputeMuonFractionFromDegeneracy_TABLE_Scalar
    MODULE PROCEDURE ComputeMuonFractionFromDegeneracy_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeProtonChemicalPotential_TABLE
    MODULE PROCEDURE ComputeProtonChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeProtonChemicalPotential_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeNeutronChemicalPotential_TABLE
    MODULE PROCEDURE ComputeNeutronChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeNeutronChemicalPotential_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeElectronNeutrinoChemicalPotential_TABLE
    MODULE PROCEDURE ComputeElectronNeutrinoChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeElectronNeutrinoChemicalPotential_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeMuonNeutrinoChemicalPotential_TABLE
    MODULE PROCEDURE ComputeMuonNeutrinoChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeMuonNeutrinoChemicalPotential_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeProtonMassFraction_TABLE
    MODULE PROCEDURE ComputeProtonMassFraction_TABLE_Scalar
    MODULE PROCEDURE ComputeProtonMassFraction_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeNeutronMassFraction_TABLE
    MODULE PROCEDURE ComputeNeutronMassFraction_TABLE_Scalar
    MODULE PROCEDURE ComputeNeutronMassFraction_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeHeavyMassFraction_TABLE
      MODULE PROCEDURE ComputeHeavyMassFraction_TABLE_Scalar
    MODULE PROCEDURE ComputeHeavyMassFraction_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeHeavyMassNumber_TABLE
    MODULE PROCEDURE ComputeHeavyMassNumber_TABLE_Scalar
    MODULE PROCEDURE ComputeHeavyMassNumber_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeDependentVariableBaryons
    MODULE PROCEDURE ComputeDependentVariableBaryons_TABLE_Scalar
    MODULE PROCEDURE ComputeDependentVariableBaryons_TABLE_Vector
  END INTERFACE ComputeDependentVariableBaryons

  INTERFACE ComputeDependentVariableAndDerivativesBaryons_TABLE
    MODULE PROCEDURE ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar
    MODULE PROCEDURE ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector
  END INTERFACE ComputeDependentVariableAndDerivativesBaryons_TABLE

  INTERFACE ComputeDependentVariableTotal
    MODULE PROCEDURE ComputeDependentVariableTotal_TABLE_Scalar
    MODULE PROCEDURE ComputeDependentVariableTotal_TABLE_Vector
  END INTERFACE ComputeDependentVariableTotal

  INTERFACE ComputeTotalPES_TABLE
    MODULE PROCEDURE ComputeTotalPES_TABLE_Scalar
    MODULE PROCEDURE ComputeTotalPES_TABLE_Vector
  END INTERFACE ComputeTotalPES_TABLE

  INTERFACE ComputeDependentVariableAndDerivativesTotal_TABLE
    MODULE PROCEDURE ComputeDependentVariableAndDerivativesTotal_TABLE_Scalar
    MODULE PROCEDURE ComputeDependentVariableAndDerivativesTotal_TABLE_Vector
  END INTERFACE ComputeDependentVariableAndDerivativesTotal_TABLE

  INTERFACE ComputeProtonEffectiveMass_TABLE
    MODULE PROCEDURE ComputeProtonEffectiveMass_TABLE_Scalar
    MODULE PROCEDURE ComputeProtonEffectiveMass_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeNeutronEffectiveMass_TABLE
    MODULE PROCEDURE ComputeNeutronEffectiveMass_TABLE_Scalar
    MODULE PROCEDURE ComputeNeutronEffectiveMass_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeProtonSelfEnergy_TABLE
    MODULE PROCEDURE ComputeProtonSelfEnergy_TABLE_Scalar
    MODULE PROCEDURE ComputeProtonSelfEnergy_TABLE_Vector
  END INTERFACE

  INTERFACE ComputeNeutronSelfEnergy_TABLE
    MODULE PROCEDURE ComputeNeutronSelfEnergy_TABLE_Scalar
    MODULE PROCEDURE ComputeNeutronSelfEnergy_TABLE_Vector
  END INTERFACE
  ! Define local constants

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET &
    !$OMP ( EOS_D_T, EOS_T_T, EOS_Yp_T, &
    !$OMP   UnitD, UnitT, UnitY, UnitP, UnitS, UnitE, &
    !$OMP   UnitMl, UnitMp, UnitMn, UnitXp, UnitXn, UnitXa, UnitXh, &
    !$OMP   UnitAh, UnitGm, UnitEmp, UnitEmn, UnitSep, UnitSen, &
    !$OMP   EOS_OS_P, EOS_OS_S, EOS_OS_E, EOS_OS_Mp, EOS_OS_Mn, OS_Xp, OS_Xn, &
    !$OMP   OS_Xa, OS_Xh, OS_Ah, OS_Gm, OS_Emp, OS_Emn, OS_Sep, OS_Sen, &
    !$OMP   EOS_P_T, EOS_S_T, EOS_E_T, EOS_Mp_T, EOS_Mn_T, Xp_T, Xn_T, &
    !$OMP   Xa_T, Xh_T, Ah_T, Gm_T, Emp_T, Emn_T, Sep_T, Sen_T, &
    !$OMP   EOS_HelmTableElectrons, EOS_HelmTableMuons, &
    !$OMP   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
#elif defined(THORNADO_OACC)
    !$ACC DECLARE CREATE &
    !$ACC ( EOS_D_T, EOS_T_T, EOS_Yp_T, &
    !$ACC   UnitD, UnitT, UnitY, UnitP, UnitS, UnitE, &
    !$ACC   UnitMl, UnitMp, UnitMn, UnitXp, UnitXn, UnitXa, UnitXh, &
    !$ACC   UnitAh, UnitGm, UnitEmp, UnitEmn, UnitSep, UnitSen, &
    !$ACC   EOS_OS_P, EOS_OS_S, EOS_OS_E, EOS_OS_Mp, EOS_OS_Mn, OS_Xp, OS_Xn, &
    !$ACC   OS_Xa, OS_Xh, OS_Ah, OS_Gm, OS_Emp, OS_Emn, OS_Sep, OS_Sen, &
    !$ACC   EOS_P_T, EOS_S_T, EOS_E_T, EOS_Mp_T, EOS_Mn_T, Xp_T, Xn_T, &
    !$ACC   Xa_T, Xh_T, Ah_T, Gm_T, Emp_T, Emn_T, Sep_T, Sen_T, &
    !$ACC   EOS_HelmTableElectrons, EOS_HelmTableMuons, &
    !$ACC   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
#endif

CONTAINS



  SUBROUTINE InitializeEquationOfState_TABLE &
    ( EquationOfStateTableName_Option, &
      UseChemicalPotentialShift_Option, &
      Eos_MinD_Option, &
      Verbose_Option, External_EOS, External_Helm, External_Muon )

    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: EquationOfStateTableName_Option
    LOGICAL,          INTENT(in), OPTIONAL :: UseChemicalPotentialShift_Option
    REAL(DP),         INTENT(in), OPTIONAL :: Eos_MinD_Option
    LOGICAL,          INTENT(in), OPTIONAL :: Verbose_Option
#ifdef MICROPHYSICS_WEAKLIB
    ! Notice that you use EquationOfState/Split only if EOSMODE == COMPOSE
    TYPE(EquationOfStateCompOSETableType), POINTER, &
                      INTENT(in), OPTIONAL :: External_EOS
    type(HelmTableType), pointer, &
                      intent(in), optional :: External_Helm
    type(HelmTableType), pointer, &
                      intent(in), optional :: External_Muon
#else
    INTEGER,          INTENT(in), OPTIONAL :: External_EOS
    INTEGER,          INTENT(in), OPTIONAL :: External_Helm
    INTEGER,          INTENT(in), OPTIONAL :: External_Muon
#endif

    REAL(DP), DIMENSION(:,:,:), ALLOCATABLE :: Ps, Ss, Es
    LOGICAL,  DIMENSION(:,:,:), ALLOCATABLE :: ValidStateMask
    LOGICAL :: UseChemicalPotentialShift, Verbose

    REAL(DP) :: E_LeptPhot, P_LeptPhot, S_LeptPhot

    IF( PRESENT( EquationOfStateTableName_Option ) )THEN
       EquationOfStateTableName = TRIM( EquationOfStateTableName_Option )
    ELSE
       EquationOfStateTableName = 'EquationOfStateTable.h5'
    END IF

    IF( PRESENT( UseChemicalPotentialShift_Option ) )THEN
       UseChemicalPotentialShift = UseChemicalPotentialShift_Option
    ELSE
       UseChemicalPotentialShift = .FALSE.
    END IF

    IF( PRESENT( Eos_MinD_Option ) )THEN
       Eos_MinD = Eos_MinD_Option
    ELSE
       Eos_MinD = Zero
    END IF

    IF( PRESENT( Verbose_Option ) )THEN
       Verbose = Verbose_Option
    ELSE
       Verbose = .FALSE.
    END IF

    IF( Verbose )THEN
       WRITE(*,*)
       WRITE(*,'(A7,A12,A)') &
            '', 'Table Name: ', TRIM( EquationOfStateTableName )
    END IF

#ifdef MICROPHYSICS_WEAKLIB

    IF( .NOT. PRESENT( External_EOS ) ) THEN

       ALLOCATE( EOS )
       UsingExternalEOS = .FALSE.

       CALL InitializeHDF( )

       ! read in helmholtz table for electrons
       CALL ReadHelmholtzTableHDF( EOS_HelmTableElectrons, &
          TRIM( EquationOfStateTableName ), "HelmTableElectrons" )

       ! read in helmholtz table for muons
       CALL ReadHelmholtzTableHDF( EOS_HelmTableMuons, &
          TRIM( EquationOfStateTableName ), "HelmTableMuons", &
          Constants_Option = MuonHelmGeneratorConstants )

       ! read in baryon table -------------------------------
       CALL ReadEquationOfStateTableHDF( EOS, TRIM( EquationOfStateTableName ) )

       CALL FinalizeHDF( )

    ELSE

       EOS => External_EOS
       EOS_HelmTableElectrons = External_Helm
       EOS_HelmTableMuons     = External_Muon
       UsingExternalEOS = .TRUE.

    END IF

    ! --- Thermodynamic State Indices ---

    iD_T  = EOS % TS % Indices % iRho
    iT_T  = EOS % TS % Indices % iT
    iYp_T = EOS % TS % Indices % iYe

    ! --- Units ---

    UnitD = Gram / Centimeter**3
    UnitT = Kelvin
    UnitY = One

    UnitP  = Dyne / Centimeter**2
    UnitS  = BoltzmannConstant
    UnitE  = Erg / Gram
    UnitMl = MeV
    UnitMp = MeV
    UnitMn = MeV
    UnitXp = One
    UnitXn = One
    UnitXa = One
    UnitXh = One
    UnitAh = One
    UnitGm = One
    UnitEmp = MeV
    UnitEmn = MeV
    UnitSep = MeV
    UnitSen = MeV

    ! --- Thermodynamic States ---

    ALLOCATE( EOS_D_T(EOS % TS % nPoints(iD_T)) )
    EOS_D_T = EOS % TS % States(iD_T) % Values

    Min_D = MINVAL( EOS_D_T ) * Gram / Centimeter**3
    Max_D = MAXVAL( EOS_D_T ) * Gram / Centimeter**3

    ALLOCATE( EOS_T_T(EOS % TS % nPoints(iT_T)) )
    EOS_T_T = EOS % TS % States(iT_T) % Values

    Min_T = MINVAL( EOS_T_T ) * Kelvin
    Max_T = MAXVAL( EOS_T_T ) * Kelvin

    ALLOCATE( EOS_Yp_T(EOS % TS % nPoints(iYp_T)) )
    EOS_Yp_T = EOS % TS % States(iYp_T) % Values

    Min_Y = MINVAL( EOS_Yp_T )
    Max_Y = MAXVAL( EOS_Yp_T )

    ! --- Dependent Variables Indices ---

    iP_T  = EOS % DV % Indices % iPressure
    iS_T  = EOS % DV % Indices % iEntropyPerBaryon
    iE_T  = EOS % DV % Indices % iInternalEnergyDensity
    iMe_T = EOS % DV % Indices % iElectronChemicalPotential
    iMp_T = EOS % DV % Indices % iProtonChemicalPotential
    iMn_T = EOS % DV % Indices % iNeutronChemicalPotential
    iXp_T = EOS % DV % Indices % iProtonMassFraction
    iXn_T = EOS % DV % Indices % iNeutronMassFraction
    iXa_T = EOS % DV % Indices % iAlphaMassFraction
    iXh_T = EOS % DV % Indices % iHeavyMassFraction
    iAh_T = EOS % DV % Indices % iHeavyMassNumber
    iGm_T = EOS % DV % Indices % iGamma1
    iEmp_T = EOS % DV % Indices % iProtonEffMass
    iEmn_T = EOS % DV % Indices % iNeutronEffMass
    iSep_T = EOS % DV % Indices % iProtonSelfEnergy
    iSen_T = EOS % DV % Indices % iNeutronSelfEnergy

    ! --- Dependent Variables Offsets ---

    EOS_OS_P  = EOS % DV % Offsets(iP_T)
    EOS_OS_S  = EOS % DV % Offsets(iS_T)
    EOS_OS_E  = EOS % DV % Offsets(iE_T)
    EOS_OS_Mp = EOS % DV % Offsets(iMp_T)
    EOS_OS_Mn = EOS % DV % Offsets(iMn_T)
    OS_Xp = EOS % DV % Offsets(iXp_T)
    OS_Xn = EOS % DV % Offsets(iXn_T)
    OS_Xa = EOS % DV % Offsets(iXa_T)
    OS_Xh = EOS % DV % Offsets(iXh_T)
    OS_Ah = EOS % DV % Offsets(iAh_T)
    OS_Gm = EOS % DV % Offsets(iGm_T)
    OS_Emp = EOS % DV % Offsets(iEmp_T)
    OS_Emn = EOS % DV % Offsets(iEmn_T)
    OS_Sep = EOS % DV % Offsets(iSep_T)
    OS_Sen = EOS % DV % Offsets(iSen_T)

    ALLOCATE &
      ( EOS_P_T (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( EOS_S_T (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( EOS_E_T (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( EOS_Mp_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( EOS_Mn_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Xp_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Xn_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Xa_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Xh_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Ah_T(1:EOS % DV % nPoints(1), &
            1:EOS % DV % nPoints(2), &
            1:EOS % DV % nPoints(3)) )

    ALLOCATE &
      ( Gm_T(1:EOS % DV % nPoints(1), &
            1:EOS % DV % nPoints(2), &
            1:EOS % DV % nPoints(3)) )

    ALLOCATE &
      ( Emp_T(1:EOS % DV % nPoints(1), &
            1:EOS % DV % nPoints(2), &
            1:EOS % DV % nPoints(3)) )

    ALLOCATE &
      ( Emn_T(1:EOS % DV % nPoints(1), &
            1:EOS % DV % nPoints(2), &
            1:EOS % DV % nPoints(3)) )

    ALLOCATE &
      ( Sep_T(1:EOS % DV % nPoints(1), &
            1:EOS % DV % nPoints(2), &
            1:EOS % DV % nPoints(3)) )

    ALLOCATE &
      ( Sen_T(1:EOS % DV % nPoints(1), &
            1:EOS % DV % nPoints(2), &
            1:EOS % DV % nPoints(3)) )

    EOS_P_T  = EOS % DV % Variables(iP_T ) % Values
    EOS_S_T  = EOS % DV % Variables(iS_T ) % Values
    EOS_E_T  = EOS % DV % Variables(iE_T ) % Values
    EOS_Mp_T = EOS % DV % Variables(iMp_T) % Values
    EOS_Mn_T = EOS % DV % Variables(iMn_T) % Values
    Xp_T = EOS % DV % Variables(iXp_T) % Values
    Xn_T = EOS % DV % Variables(iXn_T) % Values
    Xa_T = EOS % DV % Variables(iXa_T) % Values
    Xh_T = EOS % DV % Variables(iXh_T) % Values
    Ah_T = EOS % DV % Variables(iAh_T) % Values
    Gm_T = EOS % DV % Variables(iGm_T) % Values
    Emp_T = EOS % DV % Variables(iEmp_T) % Values
    Emn_T = EOS % DV % Variables(iEmn_T) % Values
    Sep_T = EOS % DV % Variables(iSep_T) % Values
    Sen_T = EOS % DV % Variables(iSen_T) % Values

    IF ( UseChemicalPotentialShift ) CALL ApplyChemicalPotentialShift_TABLE( EOS_Mp_T, EOS_Mn_T, EOS_OS_Mp, EOS_OS_Mn )

    ALLOCATE &
      ( Ps  (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Ss  (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Es  (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( ValidStateMask &
              (1:EOS % DV % nPoints(1), &
               1:EOS % DV % nPoints(2), &
               1:EOS % DV % nPoints(3)) )

    Ps = Zero
    Ss = Zero
    Es = Zero

    ! Build full EOS without muons to determine the bounds of the EOS.
    ! Muons should not be so important to cause P, S, and E to go above the
    ! bounds already calculated assuming Ym = 0.
    DO iD_T=1,EOS % DV % nPoints(1)
      DO iT_T=1,EOS % DV % nPoints(2)
        DO iYp_T=1,EOS % DV % nPoints(3)

          ValidStateMask(iD_T,iT_T,iYp_T) = &
               EOS_Yp_T(iYp_T) * EOS_D_T(iD_T) <= EOS_HelmTableElectrons % maxdens &
            .AND. EOS_T_T(iT_T) <= EOS_HelmTableElectrons % maxtemp

          IF( ValidStateMask(iD_T,iT_T,iYp_T) )THEN

            CALL GetPhotonLeptonGasEOS( &
              EOS_D_T (iD_T), EOS_T_T (iT_T), EOS_Yp_T(iYp_T), 0.0_dp, &
              EOS_HelmTableElectrons, EOS_HelmTableMuons, &
              P_LeptPhot, E_LeptPhot, S_LeptPhot)

            Es(iD_T,iT_T,iYp_T) = &
              10.0d0**( EOS_E_T(iD_T,iT_T,iYp_T) ) + E_LeptPhot - EOS_OS_E
            Ps(iD_T,iT_T,iYp_T) = &
              EOS_P_T(iD_T,iT_T,iYp_T) + P_LeptPhot - EOS_OS_P
            Ss(iD_T,iT_T,iYp_T) = &
              10.0d0**( EOS_S_T(iD_T,iT_T,iYp_T) ) + S_LeptPhot - EOS_OS_S

          END IF

        ENDDO
      ENDDO
    ENDDO

    CALL InitializeEOSComponentsInversion &
         ( EOS_D_T, EOS_T_T, EOS_Yp_T, Es, Ps, Ss, &
           EOS_HelmTableElectrons, EOS_HelmTableMuons, &
           ValidStateMask_Option = ValidStateMask, &
           Verbose_Option = Verbose )

    DEALLOCATE( Ps, Ss, Es, ValidStateMask )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( always, to: EOS_D_T, EOS_T_T, EOS_Yp_T, &
    !$OMP   UnitD, UnitT, UnitY, UnitP, UnitS, UnitE, &
    !$OMP   UnitMl, UnitMp, UnitMn, UnitXp, UnitXn, UnitXa, UnitXh, &
    !$OMP   UnitAh, UnitGm, UnitEmp, UnitEmn, UnitSep, UnitSen, &
    !$OMP   EOS_OS_P, EOS_OS_S, EOS_OS_E, EOS_OS_Mp, EOS_OS_Mn, OS_Xp, OS_Xn, OS_Xa, OS_Xh, &
    !$OMP   OS_Ah, OS_Gm, OS_Emp, OS_Emn, OS_Sep, OS_Sen, &
    !$OMP   EOS_P_T, EOS_S_T, EOS_E_T, EOS_Mp_T, EOS_Mn_T, Xp_T, Xn_T, Xa_T, &
    !$OMP   Xh_T, Ah_T, Gm_T, Emp_T, Emn_T, Sep_T, Sen_T, &
    !$OMP   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
    !$OMP TARGET ENTER DATA MAP( always, to: &
    !$OMP   EOS_HelmTableElectrons % t, EOS_HelmTableElectrons % d, &
    !$OMP   EOS_HelmTableElectrons % f, EOS_HelmTableElectrons % fd, &
    !$OMP   EOS_HelmTableElectrons % ft, EOS_HelmTableElectrons % fdd, &
    !$OMP   EOS_HelmTableElectrons % ftt, EOS_HelmTableElectrons % fdt, &
    !$OMP   EOS_HelmTableElectrons % fddt, EOS_HelmTableElectrons % fdtt, &
    !$OMP   EOS_HelmTableElectrons % fddtt, EOS_HelmTableElectrons % dpdf, &
    !$OMP   EOS_HelmTableElectrons % dpdfd, EOS_HelmTableElectrons % dpdft, &
    !$OMP   EOS_HelmTableElectrons % dpdfdt, EOS_HelmTableElectrons % dt, &
    !$OMP   EOS_HelmTableElectrons % dt2, EOS_HelmTableElectrons % dti, &
    !$OMP   EOS_HelmTableElectrons % dt2i, EOS_HelmTableElectrons % dd, &
    !$OMP   EOS_HelmTableElectrons % dd2, EOS_HelmTableElectrons % ddi, &
    !$OMP   EOS_HelmTableElectrons % dd2i, &
    !$OMP   EOS_HelmTableElectrons % PairTemperature, &
    !$OMP   EOS_HelmTableElectrons % PairLogP0, &
    !$OMP   EOS_HelmTableElectrons % PairD2LogP0dT2, &
    !$OMP   EOS_HelmTableElectrons % PairDLogP0dT, &
    !$OMP   EOS_HelmTableElectrons % PairLogA0, &
    !$OMP   EOS_HelmTableElectrons % PairDensitySeries, &
    !$OMP   EOS_HelmTableElectrons % PairD2LogA0dT2, &
    !$OMP   EOS_HelmTableElectrons % PairDLogA0dT, &
    !$OMP   EOS_HelmTableElectrons % FreeEnergyDeparture, &
    !$OMP   EOS_HelmTableMuons % t, EOS_HelmTableMuons % d, &
    !$OMP   EOS_HelmTableMuons % f, EOS_HelmTableMuons % fd, &
    !$OMP   EOS_HelmTableMuons % ft, EOS_HelmTableMuons % fdd, &
    !$OMP   EOS_HelmTableMuons % ftt, EOS_HelmTableMuons % fdt, &
    !$OMP   EOS_HelmTableMuons % fddt, EOS_HelmTableMuons % fdtt, &
    !$OMP   EOS_HelmTableMuons % fddtt, EOS_HelmTableMuons % dpdf, &
    !$OMP   EOS_HelmTableMuons % dpdfd, EOS_HelmTableMuons % dpdft, &
    !$OMP   EOS_HelmTableMuons % dpdfdt, EOS_HelmTableMuons % dt, &
    !$OMP   EOS_HelmTableMuons % dt2, EOS_HelmTableMuons % dti, &
    !$OMP   EOS_HelmTableMuons % dt2i, EOS_HelmTableMuons % dd, &
    !$OMP   EOS_HelmTableMuons % dd2, EOS_HelmTableMuons % ddi, &
    !$OMP   EOS_HelmTableMuons % dd2i, &
    !$OMP   EOS_HelmTableMuons % PairTemperature, &
    !$OMP   EOS_HelmTableMuons % PairLogP0, &
    !$OMP   EOS_HelmTableMuons % PairD2LogP0dT2, &
    !$OMP   EOS_HelmTableMuons % PairDLogP0dT, &
    !$OMP   EOS_HelmTableMuons % PairLogA0, &
    !$OMP   EOS_HelmTableMuons % PairDensitySeries, &
    !$OMP   EOS_HelmTableMuons % PairD2LogA0dT2, &
    !$OMP   EOS_HelmTableMuons % PairDLogA0dT, &
    !$OMP   EOS_HelmTableMuons % FreeEnergyDeparture )
    !$OMP TARGET UPDATE TO( &
    !$OMP   EOS_HelmTableElectrons % nPointsDen, &
    !$OMP   EOS_HelmTableElectrons % nPointsTemp, &
    !$OMP   EOS_HelmTableElectrons % mintemp, EOS_HelmTableElectrons % maxtemp, &
    !$OMP   EOS_HelmTableElectrons % mindens, EOS_HelmTableElectrons % maxdens, &
    !$OMP   EOS_HelmTableElectrons % Log10MinTemp, EOS_HelmTableElectrons % Log10TempStep, &
    !$OMP   EOS_HelmTableElectrons % Log10MinDens, EOS_HelmTableElectrons % Log10DensStep, &
    !$OMP   EOS_HelmTableElectrons % Log10PairTempMin, EOS_HelmTableElectrons % Log10PairTempSpan, &
    !$OMP   EOS_HelmTableElectrons % lepton_mass, &
    !$OMP   EOS_HelmTableElectrons % ThermalConstant, EOS_HelmTableElectrons % HbarC, &
    !$OMP   EOS_HelmTableElectrons % NumberPerMass, EOS_HelmTableElectrons % DensityScale, &
    !$OMP   EOS_HelmTableMuons % nPointsDen, EOS_HelmTableMuons % nPointsTemp, &
    !$OMP   EOS_HelmTableMuons % mintemp, EOS_HelmTableMuons % maxtemp, &
    !$OMP   EOS_HelmTableMuons % mindens, EOS_HelmTableMuons % maxdens, &
    !$OMP   EOS_HelmTableMuons % Log10MinTemp, EOS_HelmTableMuons % Log10TempStep, &
    !$OMP   EOS_HelmTableMuons % Log10MinDens, EOS_HelmTableMuons % Log10DensStep, &
    !$OMP   EOS_HelmTableMuons % Log10PairTempMin, EOS_HelmTableMuons % Log10PairTempSpan, &
    !$OMP   EOS_HelmTableMuons % ThermalConstant, EOS_HelmTableMuons % HbarC, &
    !$OMP   EOS_HelmTableMuons % NumberPerMass, EOS_HelmTableMuons % DensityScale, &
    !$OMP   EOS_HelmTableMuons % lepton_mass )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( EOS_D_T, EOS_T_T, EOS_Yp_T, &
    !$ACC   UnitD, UnitT, UnitY, UnitP, UnitS, UnitE, &
    !$ACC   UnitMl, UnitMp, UnitMn, UnitXp, UnitXn, UnitXa, UnitXh, &
    !$ACC   UnitAh, UnitGm, UnitEmp, UnitEmn, UnitSep, UnitSen, &
    !$ACC   EOS_OS_P, EOS_OS_S, EOS_OS_E, EOS_OS_Mp, EOS_OS_Mn, OS_Xp, OS_Xn, OS_Xa, OS_Xh, &
    !$ACC   OS_Ah, OS_Gm, OS_Emp, OS_Emn, OS_Sep, OS_Sen, &
    !$ACC   EOS_P_T, EOS_S_T, EOS_E_T, EOS_Mp_T, EOS_Mn_T, Xp_T, Xn_T, Xa_T, &
    !$ACC   Xh_T, Ah_T, Gm_T, Emp_T, Emn_T, Sep_T, Sen_T, &
    !$ACC   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
    !$ACC UPDATE DEVICE( EOS_HelmTableElectrons, EOS_HelmTableMuons )
    !$ACC ENTER DATA COPYIN( &
    !$ACC   EOS_HelmTableElectrons % t, EOS_HelmTableElectrons % d, &
    !$ACC   EOS_HelmTableElectrons % f, EOS_HelmTableElectrons % fd, &
    !$ACC   EOS_HelmTableElectrons % ft, EOS_HelmTableElectrons % fdd, &
    !$ACC   EOS_HelmTableElectrons % ftt, EOS_HelmTableElectrons % fdt, &
    !$ACC   EOS_HelmTableElectrons % fddt, EOS_HelmTableElectrons % fdtt, &
    !$ACC   EOS_HelmTableElectrons % fddtt, EOS_HelmTableElectrons % dpdf, &
    !$ACC   EOS_HelmTableElectrons % dpdfd, EOS_HelmTableElectrons % dpdft, &
    !$ACC   EOS_HelmTableElectrons % dpdfdt, EOS_HelmTableElectrons % dt, &
    !$ACC   EOS_HelmTableElectrons % dt2, EOS_HelmTableElectrons % dti, &
    !$ACC   EOS_HelmTableElectrons % dt2i, EOS_HelmTableElectrons % dd, &
    !$ACC   EOS_HelmTableElectrons % dd2, EOS_HelmTableElectrons % ddi, &
    !$ACC   EOS_HelmTableElectrons % dd2i, &
    !$ACC   EOS_HelmTableElectrons % PairTemperature, &
    !$ACC   EOS_HelmTableElectrons % PairLogP0, &
    !$ACC   EOS_HelmTableElectrons % PairD2LogP0dT2, &
    !$ACC   EOS_HelmTableElectrons % PairDLogP0dT, &
    !$ACC   EOS_HelmTableElectrons % PairLogA0, &
    !$ACC   EOS_HelmTableElectrons % PairDensitySeries, &
    !$ACC   EOS_HelmTableElectrons % PairD2LogA0dT2, &
    !$ACC   EOS_HelmTableElectrons % PairDLogA0dT, &
    !$ACC   EOS_HelmTableElectrons % FreeEnergyDeparture, &
    !$ACC   EOS_HelmTableMuons % t, EOS_HelmTableMuons % d, &
    !$ACC   EOS_HelmTableMuons % f, EOS_HelmTableMuons % fd, &
    !$ACC   EOS_HelmTableMuons % ft, EOS_HelmTableMuons % fdd, &
    !$ACC   EOS_HelmTableMuons % ftt, EOS_HelmTableMuons % fdt, &
    !$ACC   EOS_HelmTableMuons % fddt, EOS_HelmTableMuons % fdtt, &
    !$ACC   EOS_HelmTableMuons % fddtt, EOS_HelmTableMuons % dpdf, &
    !$ACC   EOS_HelmTableMuons % dpdfd, EOS_HelmTableMuons % dpdft, &
    !$ACC   EOS_HelmTableMuons % dpdfdt, EOS_HelmTableMuons % dt, &
    !$ACC   EOS_HelmTableMuons % dt2, EOS_HelmTableMuons % dti, &
    !$ACC   EOS_HelmTableMuons % dt2i, EOS_HelmTableMuons % dd, &
    !$ACC   EOS_HelmTableMuons % dd2, EOS_HelmTableMuons % ddi, &
    !$ACC   EOS_HelmTableMuons % dd2i, &
    !$ACC   EOS_HelmTableMuons % PairTemperature, &
    !$ACC   EOS_HelmTableMuons % PairLogP0, &
    !$ACC   EOS_HelmTableMuons % PairD2LogP0dT2, &
    !$ACC   EOS_HelmTableMuons % PairDLogP0dT, &
    !$ACC   EOS_HelmTableMuons % PairLogA0, &
    !$ACC   EOS_HelmTableMuons % PairDensitySeries, &
    !$ACC   EOS_HelmTableMuons % PairD2LogA0dT2, &
    !$ACC   EOS_HelmTableMuons % PairDLogA0dT, &
    !$ACC   EOS_HelmTableMuons % FreeEnergyDeparture )
#endif

#endif

  END SUBROUTINE InitializeEquationOfState_TABLE


  SUBROUTINE FinalizeEquationOfState_TABLE

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: EOS_D_T, EOS_T_T, EOS_Yp_T, &
    !$OMP   UnitD, UnitT, UnitY, UnitP, UnitS, UnitE, &
    !$OMP   UnitMl, UnitMp, UnitMn, UnitXp, UnitXn, UnitXa, UnitXh, &
    !$OMP   UnitAh, UnitGm, UnitEmp, UnitEmn, UnitSep, UnitSen, &
    !$OMP   EOS_OS_P, EOS_OS_S, EOS_OS_E, EOS_OS_Mp, EOS_OS_Mn, OS_Xp, OS_Xn, OS_Xa, OS_Xh, &
    !$OMP   OS_Ah, OS_Gm, OS_Emp, OS_Emn, OS_Sep, OS_Sen, &
    !$OMP   EOS_P_T, EOS_S_T, EOS_E_T, EOS_Mp_T, EOS_Mn_T, Xp_T, Xn_T, Xa_T, &
    !$OMP   Xh_T, Ah_T, Gm_T, Emp_T, Emn_T, Sep_T, Sen_T, &
    !$OMP   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
    !$OMP TARGET EXIT DATA MAP( release: &
    !$OMP   EOS_HelmTableElectrons % t, EOS_HelmTableElectrons % d, &
    !$OMP   EOS_HelmTableElectrons % f, EOS_HelmTableElectrons % fd, &
    !$OMP   EOS_HelmTableElectrons % ft, EOS_HelmTableElectrons % fdd, &
    !$OMP   EOS_HelmTableElectrons % ftt, EOS_HelmTableElectrons % fdt, &
    !$OMP   EOS_HelmTableElectrons % fddt, EOS_HelmTableElectrons % fdtt, &
    !$OMP   EOS_HelmTableElectrons % fddtt, EOS_HelmTableElectrons % dpdf, &
    !$OMP   EOS_HelmTableElectrons % dpdfd, EOS_HelmTableElectrons % dpdft, &
    !$OMP   EOS_HelmTableElectrons % dpdfdt, EOS_HelmTableElectrons % dt, &
    !$OMP   EOS_HelmTableElectrons % dt2, EOS_HelmTableElectrons % dti, &
    !$OMP   EOS_HelmTableElectrons % dt2i, EOS_HelmTableElectrons % dd, &
    !$OMP   EOS_HelmTableElectrons % dd2, EOS_HelmTableElectrons % ddi, &
    !$OMP   EOS_HelmTableElectrons % dd2i, &
    !$OMP   EOS_HelmTableElectrons % PairTemperature, &
    !$OMP   EOS_HelmTableElectrons % PairLogP0, &
    !$OMP   EOS_HelmTableElectrons % PairD2LogP0dT2, &
    !$OMP   EOS_HelmTableElectrons % PairDLogP0dT, &
    !$OMP   EOS_HelmTableElectrons % PairLogA0, &
    !$OMP   EOS_HelmTableElectrons % PairDensitySeries, &
    !$OMP   EOS_HelmTableElectrons % PairD2LogA0dT2, &
    !$OMP   EOS_HelmTableElectrons % PairDLogA0dT, &
    !$OMP   EOS_HelmTableElectrons % FreeEnergyDeparture, &
    !$OMP   EOS_HelmTableMuons % t, EOS_HelmTableMuons % d, &
    !$OMP   EOS_HelmTableMuons % f, EOS_HelmTableMuons % fd, &
    !$OMP   EOS_HelmTableMuons % ft, EOS_HelmTableMuons % fdd, &
    !$OMP   EOS_HelmTableMuons % ftt, EOS_HelmTableMuons % fdt, &
    !$OMP   EOS_HelmTableMuons % fddt, EOS_HelmTableMuons % fdtt, &
    !$OMP   EOS_HelmTableMuons % fddtt, EOS_HelmTableMuons % dpdf, &
    !$OMP   EOS_HelmTableMuons % dpdfd, EOS_HelmTableMuons % dpdft, &
    !$OMP   EOS_HelmTableMuons % dpdfdt, EOS_HelmTableMuons % dt, &
    !$OMP   EOS_HelmTableMuons % dt2, EOS_HelmTableMuons % dti, &
    !$OMP   EOS_HelmTableMuons % dt2i, EOS_HelmTableMuons % dd, &
    !$OMP   EOS_HelmTableMuons % dd2, EOS_HelmTableMuons % ddi, &
    !$OMP   EOS_HelmTableMuons % dd2i, &
    !$OMP   EOS_HelmTableMuons % PairTemperature, &
    !$OMP   EOS_HelmTableMuons % PairLogP0, &
    !$OMP   EOS_HelmTableMuons % PairD2LogP0dT2, &
    !$OMP   EOS_HelmTableMuons % PairDLogP0dT, &
    !$OMP   EOS_HelmTableMuons % PairLogA0, &
    !$OMP   EOS_HelmTableMuons % PairDensitySeries, &
    !$OMP   EOS_HelmTableMuons % PairD2LogA0dT2, &
    !$OMP   EOS_HelmTableMuons % PairDLogA0dT, &
    !$OMP   EOS_HelmTableMuons % FreeEnergyDeparture )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA DELETE( &
    !$ACC   EOS_HelmTableElectrons % t, EOS_HelmTableElectrons % d, &
    !$ACC   EOS_HelmTableElectrons % f, EOS_HelmTableElectrons % fd, &
    !$ACC   EOS_HelmTableElectrons % ft, EOS_HelmTableElectrons % fdd, &
    !$ACC   EOS_HelmTableElectrons % ftt, EOS_HelmTableElectrons % fdt, &
    !$ACC   EOS_HelmTableElectrons % fddt, EOS_HelmTableElectrons % fdtt, &
    !$ACC   EOS_HelmTableElectrons % fddtt, EOS_HelmTableElectrons % dpdf, &
    !$ACC   EOS_HelmTableElectrons % dpdfd, EOS_HelmTableElectrons % dpdft, &
    !$ACC   EOS_HelmTableElectrons % dpdfdt, EOS_HelmTableElectrons % dt, &
    !$ACC   EOS_HelmTableElectrons % dt2, EOS_HelmTableElectrons % dti, &
    !$ACC   EOS_HelmTableElectrons % dt2i, EOS_HelmTableElectrons % dd, &
    !$ACC   EOS_HelmTableElectrons % dd2, EOS_HelmTableElectrons % ddi, &
    !$ACC   EOS_HelmTableElectrons % dd2i, &
    !$ACC   EOS_HelmTableElectrons % PairTemperature, &
    !$ACC   EOS_HelmTableElectrons % PairLogP0, &
    !$ACC   EOS_HelmTableElectrons % PairD2LogP0dT2, &
    !$ACC   EOS_HelmTableElectrons % PairDLogP0dT, &
    !$ACC   EOS_HelmTableElectrons % PairLogA0, &
    !$ACC   EOS_HelmTableElectrons % PairDensitySeries, &
    !$ACC   EOS_HelmTableElectrons % PairD2LogA0dT2, &
    !$ACC   EOS_HelmTableElectrons % PairDLogA0dT, &
    !$ACC   EOS_HelmTableElectrons % FreeEnergyDeparture, &
    !$ACC   EOS_HelmTableMuons % t, EOS_HelmTableMuons % d, &
    !$ACC   EOS_HelmTableMuons % f, EOS_HelmTableMuons % fd, &
    !$ACC   EOS_HelmTableMuons % ft, EOS_HelmTableMuons % fdd, &
    !$ACC   EOS_HelmTableMuons % ftt, EOS_HelmTableMuons % fdt, &
    !$ACC   EOS_HelmTableMuons % fddt, EOS_HelmTableMuons % fdtt, &
    !$ACC   EOS_HelmTableMuons % fddtt, EOS_HelmTableMuons % dpdf, &
    !$ACC   EOS_HelmTableMuons % dpdfd, EOS_HelmTableMuons % dpdft, &
    !$ACC   EOS_HelmTableMuons % dpdfdt, EOS_HelmTableMuons % dt, &
    !$ACC   EOS_HelmTableMuons % dt2, EOS_HelmTableMuons % dti, &
    !$ACC   EOS_HelmTableMuons % dt2i, EOS_HelmTableMuons % dd, &
    !$ACC   EOS_HelmTableMuons % dd2, EOS_HelmTableMuons % ddi, &
    !$ACC   EOS_HelmTableMuons % dd2i, &
    !$ACC   EOS_HelmTableMuons % PairTemperature, &
    !$ACC   EOS_HelmTableMuons % PairLogP0, &
    !$ACC   EOS_HelmTableMuons % PairD2LogP0dT2, &
    !$ACC   EOS_HelmTableMuons % PairDLogP0dT, &
    !$ACC   EOS_HelmTableMuons % PairLogA0, &
    !$ACC   EOS_HelmTableMuons % PairDensitySeries, &
    !$ACC   EOS_HelmTableMuons % PairD2LogA0dT2, &
    !$ACC   EOS_HelmTableMuons % PairDLogA0dT, &
    !$ACC   EOS_HelmTableMuons % FreeEnergyDeparture )
#endif

    DEALLOCATE( EOS_D_T, EOS_T_T, EOS_Yp_T )

    DEALLOCATE( EOS_P_T  )
    DEALLOCATE( EOS_S_T  )
    DEALLOCATE( EOS_E_T  )
    DEALLOCATE( EOS_Mp_T )
    DEALLOCATE( EOS_Mn_T )
    DEALLOCATE( Xp_T )
    DEALLOCATE( Xn_T )
    DEALLOCATE( Xa_T )
    DEALLOCATE( Xh_T )
    DEALLOCATE( Ah_T )
    DEALLOCATE( Gm_T )
    DEALLOCATE( Emp_T )
    DEALLOCATE( Emn_T )
    DEALLOCATE( Sep_T )
    DEALLOCATE( Sen_T )

    IF ( ALLOCATED( EOS_HelmTableMuons % t ) ) &
      CALL DeallocateHelmholtzTable( EOS_HelmTableMuons )
    IF ( ALLOCATED( EOS_HelmTableElectrons % t ) ) &
      CALL DeallocateHelmholtzTable( EOS_HelmTableElectrons )
    IF ( .NOT. UsingExternalEOS ) THEN
      IF (ASSOCIATED(EOS))            DEALLOCATE( EOS )
    END IF

#endif

  END SUBROUTINE FinalizeEquationOfState_TABLE


  SUBROUTINE ApplyChemicalPotentialShift_TABLE( Mp, Mn, OS_Mp_loc, OS_Mn_loc )

    !For SFHo tables from
    !https://code.ornl.gov/astro/weaklib-tables/-/tree/master/SFHo/LowRes
    !up until git commit hash a36240ed
    !the neutron and proton chemical potentials
    !are tabulated subtracting the neutron-proton-mass difference
    !in order to use the same conventions as used in Chimera
    !to account for this, and get detailed balance factors
    !correct, we add the mass difference back in and then
    !add the SFHo reference masses for the chemical potential
    !(mn for Mun, mp for Mup)
    !For this renomalisation to the original SFHo tables,
    !we need to recalculate the offsets first

    REAL(dp), INTENT(inout), DIMENSION(:,:,:) :: Mp, Mn
    REAL(dp), INTENT(inout) :: OS_Mp_loc, OS_Mn_loc

    REAL(DP), PARAMETER :: neutron_mass = 939.56542052d0
    REAL(DP), PARAMETER :: proton_mass = 938.2720813d0
    REAL(DP), PARAMETER :: dmnp = 1.29333922d0
    REAL(DP) :: min_M, OS_M_new

    ! Apply the shift for proton chemical potential
    IF ( OS_Mp_loc > 0.0d0 ) THEN
      min_M = -0.5d0 * OS_Mp_loc
    ELSE
      min_M = MINVAL( 10.0d0**Mp )
    ENDIF
    OS_M_new = -2.0d0 * MIN( 0.0d0, min_M + proton_mass + dmnp )
    Mp     = LOG10( 10.0d0**Mp - OS_Mp_loc + proton_mass + dmnp + OS_M_new)
    OS_Mp_loc    = OS_M_new

    ! Apply the shift for neutron chemical potential
    IF ( OS_Mn_loc > 0.0d0 ) THEN
      min_M = -0.5d0 * OS_Mn_loc
    ELSE
      min_M = MINVAL( 10.0d0**Mn )
    ENDIF
    OS_M_new = -2.0d0 * MIN( 0.0d0, min_M + neutron_mass + dmnp )
    Mn     = LOG10( 10.0d0**Mn - OS_Mn_loc + neutron_mass + dmnp + OS_M_new)
    OS_Mn_loc    = OS_M_new

  END SUBROUTINE ApplyChemicalPotentialShift_TABLE


  SUBROUTINE ApplyEquationOfState_TABLE_Scalar &
    ( D, T, Ye, Ym, P, S, E, Mue, Mum, Mup, Mun, Xp, Xn, Xa, Xh, Gm )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: P, S, E, Mue, Mum, Mup, Mun, Xp, Xn, Xa, Xh, Gm

    REAL(DP) :: D_P, T_P, Ye_P, Ym_P, &
                Pbary, Sbary, Ebary, &
                P_LeptPhot, S_LeptPhot, E_LeptPhot, Cs_P

    TYPE(LeptonGasType) :: ElectronGasState
    TYPE(LeptonGasType) :: MuonGasState
    TYPE(PhotonGasType) :: PhotonGasState

    D_P = D / UnitD
    T_P = T / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE

    ! Calculate Lepton and Photo State
    PhotonGasState % T   = T_P
    PhotonGasState % rho = D_P
    CALL PhotonGasEOS(PhotonGasState)

    ElectronGasState % t   = T_P
    ElectronGasState % rho = D_P
    ElectronGasState % yL  = Ye_P
    CALL LeptonGasEOS(EOS_HelmTableElectrons, ElectronGasState)

    MuonGasState % t   = T_P
    MuonGasState % rho = D_P
    MuonGasState % yL  = Ym_P
    CALL LeptonGasEOS(EOS_HelmTableMuons, MuonGasState)

    E_LeptPhot = ElectronGasState % e + MuonGasState % e + PhotonGasState % e
    P_LeptPhot = ElectronGasState % p + MuonGasState % p + PhotonGasState % p
    S_LeptPhot = ElectronGasState % s + MuonGasState % s + PhotonGasState % s
    Mue        = ElectronGasState % mu * UnitMl
    Mum        = MuonGasState     % mu * UnitMl

    ! --- Interpolate Pressure ----------------------------------------

    CALL ComputePressureBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, P )

    ! --- Interpolate Entropy Per Baryon ------------------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, S, EOS_S_T, EOS_OS_S, One )

    ! --- Interpolate Specific Internal Energy ------------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, E, EOS_E_T, EOS_OS_E, One )

    ! E_LeptPhot/P_LeptPhot/S_LeptPhot already include MuonGasState.
    ! Add their cgs values once, then convert to the native EOS output units.
    E = ( E + E_LeptPhot ) * UnitE
    P = ( P + P_LeptPhot ) * UnitP
    S = ( S + S_LeptPhot ) * UnitS
    CALL CalculateSoundSpeed_Separate( D_P, T_P, Ye_P, Ym_P, &
        EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_P_T, EOS_OS_P, EOS_E_T, EOS_OS_E, EOS_S_T, EOS_OS_S, &
        EOS_HelmTableElectrons, EOS_HelmTableMuons, Gm, Cs_P )
    Gm = Gm * UnitGm

#else

    CALL ComputeTotalPES_TABLE_Scalar( D, T, Ye, Ym, P, E, S, Gm, Cs_P )

    ! Now take care of checmical potentials
    ElectronGasState % t   = T_P
    ElectronGasState % rho = D_P
    ElectronGasState % yL  = Ye_P
    CALL LeptonGasEOS(EOS_HelmTableElectrons, ElectronGasState)

    MuonGasState % t   = T_P
    MuonGasState % rho = D_P
    MuonGasState % yL  = Ym_P
    CALL LeptonGasEOS(EOS_HelmTableMuons, MuonGasState)

    Mue        = ElectronGasState % mu * UnitMl
    Mum        = MuonGasState     % mu * UnitMl

#endif

    ! --- Interpolate Proton Chemical Potential -----------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, Mup, EOS_Mp_T, EOS_OS_Mp, UnitMp )

    ! --- Interpolate Neutron Chemical Potential ----------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, Mun, EOS_Mn_T, EOS_OS_Mn, UnitMn )

    ! --- Interpolate Proton Mass Fraction ----------------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, Xp, Xp_T, OS_Xp, UnitXp )

    ! --- Interpolate Neutron Mass Fraction ---------------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, Xn, Xn_T, OS_Xn, UnitXn )

    ! --- Interpolate Alpha Mass Fraction -----------------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, Xa, Xa_T, OS_Xa, UnitXa )

    ! --- Interpolate Heavy Mass Fraction -----------------------------

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, Xh, Xh_T, OS_Xh, UnitXh )

  END SUBROUTINE ApplyEquationOfState_TABLE_Scalar


  SUBROUTINE ApplyEquationOfState_TABLE_Vector &
    ( D, T, Ye, Ym, P, S, E, Mue, Mum, Mup, Mun, Xp, Xn, Xa, Xh, Gm )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: P(1:), S(1:), E(1:), Mue(1:), Mum(1:), Mup(1:), Mun(1:)
    REAL(DP), INTENT(out) :: Xp(1:), Xn(1:), Xa(1:), Xh(1:), Gm(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ApplyEquationOfState_TABLE_Scalar &
             ( D (iP), T (iP), Ye (iP), Ym (iP), P (iP), S (iP), E (iP), &
             Mue(iP), Mum(iP), Mup(iP), Mun(iP), Xp(iP), Xn(iP), Xa(iP), Xh(iP), Gm(iP) )

    END DO

  END SUBROUTINE ApplyEquationOfState_TABLE_Vector


  SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_E &
    ( D, E, Ye, Ym, T, Guess, Error )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)            :: D, E, Ye, Ym
    REAL(DP), INTENT(out)           :: T
    REAL(DP), INTENT(in)            :: Guess
    INTEGER,  INTENT(out)           :: Error

    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    E_P = E / UnitE
    Ye_P = Ye
    Ym_P = Ym

    T_Guess = Guess / Kelvin

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_Guess_Error &
            ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
                T_Lookup, T_Guess, Error, EOS_HelmTableElectrons, EOS_HelmTableMuons )
    ELSE
      T_Lookup = T_Guess
      Error = 0
    END IF
    T = T_Lookup * Kelvin

#endif

  END SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_E


  SUBROUTINE ComputeTemperatureFromEnergyIncrement_TABLE_Scalar_G_E &
    ( D, E_Base, dE, Ye, Ym, T, Guess, Error )

    ! Invert specific internal energy E_Base + dE at fixed (D, Ye, Ym) for
    ! temperature T using initial guess Guess and returning WeakLib status
    ! Error.  Passes E_Base / UnitE and dE / UnitE separately to WeakLib so
    ! small increments |dE| << |E_Base| do not suffer binary64 addition
    ! quantization before table inversion.

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)            :: D, E_Base, dE, Ye, Ym
    REAL(DP), INTENT(out)           :: T
    REAL(DP), INTENT(in)            :: Guess
    INTEGER,  INTENT(out)           :: Error

    REAL(DP) :: D_P, E_P, dE_P, Ye_P, Ym_P, T_Lookup, T_Guess

#ifdef MICROPHYSICS_WEAKLIB

    D_P  = D      / UnitD
    E_P  = E_Base / UnitE
    dE_P = dE     / UnitE
    Ye_P = Ye
    Ym_P = Ym

    T_Guess = Guess / Kelvin

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEYpYl_Inc_Single_Guess_Error &
            ( D_P, E_P, dE_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
              T_Lookup, T_Guess, Error, EOS_HelmTableElectrons, EOS_HelmTableMuons )
    ELSE
      T_Lookup = T_Guess
      Error = 0
    END IF
    T = T_Lookup * Kelvin

#endif

  END SUBROUTINE ComputeTemperatureFromEnergyIncrement_TABLE_Scalar_G_E


  SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_NE &
    ( D, E, Ye, Ym, T, Guess )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)            :: D, E, Ye, Ym
    REAL(DP), INTENT(out)           :: T
    REAL(DP), INTENT(in)            :: Guess

    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    E_P = E / UnitE
    Ye_P = Ye
    Ym_P = Ym

    T_Guess = Guess / Kelvin

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_Guess_NoError &
            ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
            T_Lookup, T_Guess, EOS_HelmTableElectrons, EOS_HelmTableMuons )
    ELSE
      T_Lookup = T_Guess
    END IF

    T = T_Lookup * Kelvin

#endif

  END SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_NE


  SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_E &
    ( D, E, Ye, Ym, T, Error )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)            :: D, E, Ye, Ym
    REAL(DP), INTENT(out)           :: T
    INTEGER,  INTENT(out)           :: Error

    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_Lookup

#ifdef MICROPHYSICS_WEAKLIB

    D_P  = D / UnitD
    E_P  = E / UnitE
    Ye_P = Ye
    Ym_P = Ym

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_Error &
            ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
            T_Lookup, Error, EOS_HelmTableElectrons, EOS_HelmTableMuons )
    ELSE
      T_Lookup = Zero
      Error = 0
    END IF

    T = T_Lookup * Kelvin

#endif

  END SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_E


  SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_NE &
    ( D, E, Ye, Ym, T )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)            :: D, E, Ye, Ym
    REAL(DP), INTENT(out)           :: T

    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_Lookup

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    E_P = E / UnitE
    Ye_P = Ye
    Ym_P = Ym

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError &
            ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
            T_Lookup, EOS_HelmTableElectrons, EOS_HelmTableMuons )
    ELSE
      T_Lookup = Zero
    END IF

    T = T_Lookup * Kelvin

#endif

  END SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_NE


  SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Vector &
    ( D, E, Ye, Ym, T, Guess_Option, Error_Option, DisplayErrors_Option, &
      UseWarmGuess_Option )

    REAL(DP), INTENT(in   )           :: D(1:), E(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(inout)           :: T(1:)
    REAL(DP), INTENT(in   ), OPTIONAL :: Guess_Option(1:)
    INTEGER,  INTENT(out  ), OPTIONAL :: Error_Option(1:)
    LOGICAL,  INTENT(in   ), OPTIONAL :: DisplayErrors_Option
    LOGICAL,  INTENT(in   ), OPTIONAL :: UseWarmGuess_Option

    INTEGER  :: iP, nP
    INTEGER  :: Error(SIZE(D))
    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess, T_Min_K, T_Max_K
    LOGICAL  :: DisplayErrors, UseWarmGuess
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunk, nTeams
#endif

    Error = 0
    DisplayErrors = .TRUE.
    IF( PRESENT(DisplayErrors_Option) ) &
      DisplayErrors = DisplayErrors_Option
    UseWarmGuess = .FALSE.
    IF( PRESENT(UseWarmGuess_Option) ) &
      UseWarmGuess = UseWarmGuess_Option

#ifdef MICROPHYSICS_WEAKLIB

    nP = SIZE( D )
    T_Min_K = Min_T / Kelvin
    T_Max_K = Max_T / Kelvin

    IF( PRESENT( Guess_Option ) )THEN

#if defined(THORNADO_OMP_OL)
      nChunk = MERGE( 1, 64, nP <= 256 )
      nTeams = ( MAX( 1, nP ) + nChunk - 1 ) / nChunk
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) DIST_SCHEDULE(STATIC, nChunk) &
      !$OMP PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess ) &
      !$OMP FIRSTPRIVATE( nP, T_Min_K, T_Max_K ) &
      !$OMP MAP( to: D, E, Ye, Ym, Guess_Option ) &
      !$OMP MAP( from: T, Error )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess ) &
      !$ACC FIRSTPRIVATE( nP, T_Min_K, T_Max_K ) &
      !$ACC COPYIN( D, E, Ye, Ym, Guess_Option ) &
      !$ACC COPYOUT( T, Error )
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO &
      !$OMP PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess )
#endif
      DO iP = 1, nP

        D_P = D(iP) / UnitD
        E_P = E(iP) / UnitE
        Ye_P = Ye(iP)
        Ym_P = Ym(iP)

        T_Guess = Guess_Option(iP) / Kelvin

        IF ( D_P >= Eos_MinD ) THEN
          IF ( T_Guess >= T_Min_K .AND. T_Guess <= T_Max_K ) THEN
            CALL ComputeTemperatureWith_DEYpYl_Single_Guess_Error &
                  ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
                    T_Lookup, T_Guess, Error(iP), EOS_HelmTableElectrons, EOS_HelmTableMuons )
          ELSE
            CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_Error &
                  ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
                    T_Lookup, Error(iP), EOS_HelmTableElectrons, EOS_HelmTableMuons )
          END IF
        ELSE
          T_Lookup = T_Guess
          Error(iP) = 0
        END IF

        T(iP) = T_Lookup * Kelvin

      END DO

    ELSE IF( UseWarmGuess )THEN

#if defined(THORNADO_OMP_OL)
      nChunk = MERGE( 1, 64, nP <= 256 )
      nTeams = ( MAX( 1, nP ) + nChunk - 1 ) / nChunk
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) DIST_SCHEDULE(STATIC, nChunk) &
      !$OMP PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess ) &
      !$OMP FIRSTPRIVATE( nP, T_Min_K, T_Max_K ) &
      !$OMP MAP( to: D, E, Ye, Ym ) &
      !$OMP MAP( tofrom: T ) &
      !$OMP MAP( from: Error )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess ) &
      !$ACC FIRSTPRIVATE( nP, T_Min_K, T_Max_K ) &
      !$ACC COPYIN( D, E, Ye, Ym ) &
      !$ACC COPY( T ) &
      !$ACC COPYOUT( Error )
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO &
      !$OMP PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup, T_Guess )
#endif
      DO iP = 1, nP

        D_P = D(iP) / UnitD
        E_P = E(iP) / UnitE
        Ye_P = Ye(iP)
        Ym_P = Ym(iP)
        T_Guess = T(iP) / Kelvin

        IF ( D_P >= Eos_MinD ) THEN
          IF ( T_Guess >= T_Min_K .AND. T_Guess <= T_Max_K ) THEN
            CALL ComputeTemperatureWith_DEYpYl_Single_Guess_Error &
                  ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
                    T_Lookup, T_Guess, Error(iP), EOS_HelmTableElectrons, EOS_HelmTableMuons )
          ELSE
            CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_Error &
                  ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
                    T_Lookup, Error(iP), EOS_HelmTableElectrons, EOS_HelmTableMuons )
          END IF
        ELSE
          T_Lookup = Zero
          Error(iP) = 0
        END IF

        T(iP) = T_Lookup * Kelvin

      END DO

    ELSE

#if defined(THORNADO_OMP_OL)
      nChunk = MERGE( 1, 64, nP <= 256 )
      nTeams = ( MAX( 1, nP ) + nChunk - 1 ) / nChunk
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) DIST_SCHEDULE(STATIC, nChunk) &
      !$OMP PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup ) &
      !$OMP FIRSTPRIVATE( nP ) &
      !$OMP MAP( to: D, E, Ye, Ym ) &
      !$OMP MAP( from: T, Error )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup ) &
      !$ACC FIRSTPRIVATE( nP ) &
      !$ACC COPYIN( D, E, Ye, Ym ) &
      !$ACC COPYOUT( T, Error )
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO &
      !$OMP PRIVATE( D_P, E_P, Ye_P, Ym_P, T_Lookup )
#endif
      DO iP = 1, nP

        D_P = D(iP) / UnitD
        E_P = E(iP) / UnitE
        Ye_P = Ye(iP)
        Ym_P = Ym(iP)

        IF ( D_P >= Eos_MinD ) THEN
          CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_Error &
                ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, T_Lookup, &
                  Error(iP), EOS_HelmTableElectrons, EOS_HelmTableMuons )
        ELSE
          T_Lookup = Zero
          Error(iP) = 0
        END IF

        T(iP) = T_Lookup * Kelvin

      END DO

    END IF

    IF ( ANY( Error > 0 ) ) THEN
      IF( DisplayErrors )THEN
        DO iP = 1, nP
          IF ( Error(iP) > 0 ) THEN
            CALL DescribeEOSComponentsInversionError( Error(iP) )
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE FROM &
    !$OMP ( D(iP), E(iP), Ye(iP), Ym(iP) )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE HOST &
    !$ACC ( D(iP), E(iP), Ye(iP), Ym(iP) )
#endif
            D_P = D(iP) / UnitD
            E_P = E(iP) / UnitE
            Ye_P = Ye(iP)
            Ym_P = Ym(iP)

            WRITE(*,*) &
              '[ComputeTemperatureFromSpecificInternalEnergy_TABLE_Vector] Error'
            WRITE(*,'(a,i5,4es23.15)') &
              '  iP, D, E, Ye, Ym : ', iP, D_P, E_P, Ye_P, Ym_P
          END IF
        END DO
      END IF
      IF( .NOT. PRESENT( Error_Option ) ) &
        CALL AbortEquationOfState &
               ( 'specific-internal-energy temperature inversion failed' )
    END IF

#endif

    IF( PRESENT( Error_Option ) ) Error_Option = Error

  END SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Vector

  SUBROUTINE ComputePressureFromPrimitive_TABLE_Scalar( D, Ev, Ne, Nm, P )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: P

    REAL(DP) :: Em, Ye, Ym
#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: T
#elif defined(MICROPHYSICS_WEAKLIB)
    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_P, T
#endif

    Em = Ev / D              ! --- Internal Energy per Mass
    Ye = Ne / D * BaryonMass ! --- Electron Fraction
    Ym = Nm / D * BaryonMass ! --- Muon Fraction

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL ComputePressure_TABLE_Scalar &
           ( D, T, Ye, Ym, P )
#elif defined(MICROPHYSICS_WEAKLIB)
    D_P  = D  / UnitD
    E_P  = Em / UnitE
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY

    IF( D_P >= Eos_MinD )THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError &
             ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
               T_P, EOS_HelmTableElectrons, EOS_HelmTableMuons )
      T = T_P * UnitT
      CALL ComputeDependentVariableTotal_TABLE_Scalar &
             ( D, T, Ye, Ym, P, EOS_P_T, EOS_OS_P, UnitP, 1, 0, 0 )
    ELSE
      P = Zero
    END IF
#else
    P = Zero
#endif

  END SUBROUTINE ComputePressureFromPrimitive_TABLE_Scalar

  SUBROUTINE ComputePressureFromPrimitive_TABLE_Vector( D, Ev, Ne, Nm, P )

    REAL(DP), DIMENSION(1:), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), DIMENSION(1:), INTENT(out) :: P

    INTEGER :: iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ComputePressureFromPrimitive_TABLE_Scalar &
             ( D(iP), Ev(iP), Ne(iP), Nm(iP), P(iP) )

    END DO

  END SUBROUTINE ComputePressureFromPrimitive_TABLE_Vector


  SUBROUTINE ComputePressureFromSpecificInternalEnergy_TABLE_Scalar &
    ( D, Em, Ye, Ym, P )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Em, Ye, Ym
    REAL(DP), INTENT(out) :: P

    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_P, T
#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: P_LeptPhot, E_LeptPhot, S_LeptPhot
#endif

#ifdef MICROPHYSICS_WEAKLIB

    D_P  = D  / UnitD
    E_P  = Em / UnitE
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY

    IF( D_P >= Eos_MinD )THEN
#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError &
             ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
               T_P, EOS_HelmTableElectrons, EOS_HelmTableMuons )

      T = T_P * UnitT

      CALL ComputePressureBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, P )

      CALL GetPhotonLeptonGasEOS( &
        D_P, T_P, Ye_P, Ym_P, &
        EOS_HelmTableElectrons, EOS_HelmTableMuons, &
        P_LeptPhot, E_LeptPhot, S_LeptPhot)

      P = ( P + P_LeptPhot ) * UnitP
#else
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError &
             ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
               T_P, EOS_HelmTableElectrons, EOS_HelmTableMuons )
      T = T_P * UnitT
      CALL ComputeDependentVariableTotal_TABLE_Scalar &
             ( D, T, Ye, Ym, P, EOS_P_T, EOS_OS_P, UnitP, 1, 0, 0 )
#endif
    ELSE
      P = Zero
    END IF

#else
    P = Zero
#endif

  END SUBROUTINE ComputePressureFromSpecificInternalEnergy_TABLE_Scalar


  SUBROUTINE ComputePressureFromSpecificInternalEnergy_TABLE_Vector &
    ( D, Em, Ye, Ym, P )

    REAL(DP), INTENT(in)  :: D(:), Em(:), Ye(:), Ym(:)
    REAL(DP), INTENT(out) :: P(:)

    INTEGER iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ComputePressureFromSpecificInternalEnergy_TABLE_Scalar &
             ( D(iP), Em(iP), Ye(iP), Ym(iP), P(iP) )

    END DO

  END SUBROUTINE ComputePressureFromSpecificInternalEnergy_TABLE_Vector

  ! DECIDE HOW TO HANDLE SOUND SPEED BEFORE DOING THIS. SOUND SPEED FROM
  ! EACH Combined COMPONENT MIGHT NOT BE DOABLE, SO FIND A SOLUTION.
  ! CAREFUL BECAUSE YOU NEED DERIVATIVES AND WHEN YOU VARY BOTH YE AND Ym
  ! IT MIGHT NOT BE STRAIGHTFORWARD. CURRENTLY BOLLIG'S FORMULA IS USED
  SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Scalar( D, Ev, Ne, Nm, Cs )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: Cs

    REAL(DP) :: Ye, Ym, Em, Gm
#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: T
#elif defined(MICROPHYSICS_WEAKLIB)
    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_P, Cs_P
#endif

    Em = Ev / D
    Ye = Ne * ( BaryonMass / D )
    Ym = Nm * ( BaryonMass / D )

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL CalculateSoundSpeed_Separate( D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, EOS_D_T, EOS_T_T, EOS_Yp_T, &
        EOS_P_T, EOS_OS_P, EOS_E_T, EOS_OS_E, EOS_S_T, EOS_OS_S, EOS_HelmTableElectrons, EOS_HelmTableMuons, Gm, Cs )

    Gm = Gm * UnitGm
    Cs = Cs * Centimeter / Second
#elif defined(MICROPHYSICS_WEAKLIB)
    D_P  = D  / UnitD
    E_P  = Em / UnitE
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY

    IF( D_P >= Eos_MinD )THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError &
             ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
               T_P, EOS_HelmTableElectrons, EOS_HelmTableMuons )
      CALL CalculateSoundSpeed_Combined &
             ( D_P, T_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, &
               EOS_P_T, EOS_OS_P, EOS_E_T, EOS_OS_E, EOS_S_T, EOS_OS_S, &
               EOS_HelmTableElectrons, EOS_HelmTableMuons, Gm, Cs_P )
      Cs = Cs_P * Centimeter / Second
    ELSE
      Cs = Zero
    END IF
#else
    Cs = Zero
#endif

  END SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Scalar

  SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Vector( D, Ev, Ne, Nm, Cs )

    REAL(DP), INTENT(in)  :: D(1:), Ev(1:), Ne(1:), Nm(1:)
    REAL(DP), INTENT(out) :: Cs(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ComputeSoundSpeedFromPrimitive_TABLE_Scalar &
             ( D(iP), Ev(iP), Ne(iP), Nm(iP), Cs(iP) )

    END DO

  END SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Vector


  ! Compute pressure P and sound speed Cs from primitive fluid variables
  ! (D, Ev, Ne, Nm) with a single temperature inversion.
  SUBROUTINE ComputePressureAndSoundSpeedFromPrimitive_TABLE_Scalar &
    ( D, Ev, Ne, Nm, P, Cs )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: P, Cs

    REAL(DP) :: Em, Ye, Ym, Gm
#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: T, Cs_P
#elif defined(MICROPHYSICS_WEAKLIB)
    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_P, P_P, Cs_P
#endif

    Em = Ev / D
    Ye = Ne * ( BaryonMass / D )
    Ym = Nm * ( BaryonMass / D )

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL ComputePressure_TABLE_Scalar &
           ( D, T, Ye, Ym, P )

    CALL CalculateSoundSpeed_Separate &
           ( D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, EOS_D_T, EOS_T_T, EOS_Yp_T, &
             EOS_P_T, EOS_OS_P, EOS_E_T, EOS_OS_E, EOS_S_T, EOS_OS_S, &
             EOS_HelmTableElectrons, EOS_HelmTableMuons, Gm, Cs_P )

    Cs = Cs_P * Centimeter / Second
#elif defined(MICROPHYSICS_WEAKLIB)
    D_P  = D  / UnitD
    E_P  = Em / UnitE
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY

    IF( D_P >= Eos_MinD )THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError &
             ( D_P, E_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
               T_P, EOS_HelmTableElectrons, EOS_HelmTableMuons )
      CALL CalculateSoundSpeed_Combined &
             ( D_P, T_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, &
               EOS_P_T, EOS_OS_P, EOS_E_T, EOS_OS_E, EOS_S_T, EOS_OS_S, &
               EOS_HelmTableElectrons, EOS_HelmTableMuons, Gm, Cs_P, &
               Pressure_Option = P_P )
      P  = P_P  * UnitP
      Cs = Cs_P * Centimeter / Second
    ELSE
      P  = Zero
      Cs = Zero
    END IF
#else
    P  = Zero
    Cs = Zero
#endif

  END SUBROUTINE ComputePressureAndSoundSpeedFromPrimitive_TABLE_Scalar


  SUBROUTINE ComputePressureAndSoundSpeedFromPrimitive_TABLE_Vector &
    ( D, Ev, Ne, Nm, P, Cs )

    REAL(DP), INTENT(in)  :: D(1:), Ev(1:), Ne(1:), Nm(1:)
    REAL(DP), INTENT(out) :: P(1:), Cs(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ComputePressureAndSoundSpeedFromPrimitive_TABLE_Scalar &
             ( D(iP), Ev(iP), Ne(iP), Nm(iP), P(iP), Cs(iP) )

    END DO

  END SUBROUTINE ComputePressureAndSoundSpeedFromPrimitive_TABLE_Vector


  SUBROUTINE ComputeTemperatureFromPressure_TABLE_Scalar( D, P, Ye, Ym, T )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, P, Ye, Ym
    REAL(DP), INTENT(out) :: T

    INTEGER  :: Error
    REAL(DP) :: D_P, P_P, Ye_P, Ym_P, T_P

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    P_P = P / UnitP
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DPYpYl_Single_NoGuess_Error &
            ( D_P, P_P, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_P_T, EOS_OS_P, T_P, &
              Error, EOS_HelmTableElectrons, EOS_HelmTableMuons )
    ELSE
      T_P = Zero
      Error = 0
    END IF

    T = T_P * UnitT

#endif

  END SUBROUTINE ComputeTemperatureFromPressure_TABLE_Scalar


  SUBROUTINE ComputeTemperatureFromPressure_TABLE_Vector( D, P, Ye, Ym, T )

    REAL(DP), INTENT(in)  :: D(1:), P(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: T(1:)

    INTEGER :: iP, nP

#ifdef MICROPHYSICS_WEAKLIB

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ComputeTemperatureFromPressure_TABLE_Scalar &
             ( D(iP), P(iP), Ye(iP), Ym(iP), T(iP) )

    END DO

#endif

  END SUBROUTINE ComputeTemperatureFromPressure_TABLE_Vector


  SUBROUTINE ComputeThermodynamicStates_Primitive_TABLE_Scalar &
    ( D, T, Ye, Ym, Ev, Em, Ne, Nm )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: Ev, Em, Ne, Nm

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: P_LeptPhot, E_LeptPhot, S_LeptPhot
#endif
    ! --- Interpolate Specific Internal Energy ------------------------

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, Em, EOS_E_T, EOS_OS_E, One )

    CALL GetPhotonLeptonGasEOS( &
      D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, &
      EOS_HelmTableElectrons, EOS_HelmTableMuons, &
      P_LeptPhot, E_LeptPhot, S_LeptPhot)

    Em = ( Em + E_LeptPhot ) * UnitE
#else

  CALL ComputeDependentVariableTotal_TABLE_Scalar &
          ( D, T, Ye, Ym, Em, EOS_E_T, EOS_OS_E, &
          UnitE, 0, 1, 0 )

#endif

    Ev = Em * D              ! --- Internal Energy per Unit Volume
    Ne = Ye * D / BaryonMass ! --- Electrons per Unit Volume
    Nm = Ym * D / BaryonMass ! --- Muons per Unit Volume

  END SUBROUTINE ComputeThermodynamicStates_Primitive_TABLE_Scalar

  SUBROUTINE ComputeThermodynamicStates_Primitive_TABLE_Vector &
    ( D, T, Ye, Ym, Ev, Em, Ne, Nm )

    REAL(DP), INTENT(in)  :: D (1:), T (1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: Ev(1:), Em(1:), Ne(1:), Nm(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, T, Ye, Ym ) &
    !$OMP MAP( from: Em, Ev, Ne, Nm )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, T, Ye, Ym ) &
    !$ACC COPYOUT( Em, Ev, Ne, Nm )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP

      CALL ComputeThermodynamicStates_Primitive_TABLE_Scalar &
             ( D(iP), T(iP), Ye(iP), Ym(iP), Ev(iP), Em(iP), Ne(iP), Nm(iP) )

    END DO

  END SUBROUTINE ComputeThermodynamicStates_Primitive_TABLE_Vector

  SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Scalar &
    ( D, Ev, Ne, Nm, T, Em, Ye, Ym )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: T, Em, Ye, Ym

    Em  = Ev  / D              ! --- Internal Energy per Mass
    Ye  = Ne  / D * BaryonMass ! --- Electron Fraction
    Ym = Nm / D * BaryonMass ! --- Muon Fraction

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

  END SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Scalar

  SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Vector &
    ( D, Ev, Ne, Nm, T, Em, Ye, Ym, UseWarmGuess_Option )

    REAL(DP), DIMENSION(1:), INTENT(in)    :: D, Ev, Ne, Nm
    REAL(DP), DIMENSION(1:), INTENT(inout) :: T
    REAL(DP), DIMENSION(1:), INTENT(out)   :: Em, Ye, Ym
    LOGICAL,  INTENT(in),    OPTIONAL      :: UseWarmGuess_Option

    INTEGER :: nP
    LOGICAL :: UseWarmGuess

    UseWarmGuess = .FALSE.
    IF ( PRESENT( UseWarmGuess_Option ) ) UseWarmGuess = UseWarmGuess_Option

    nP = SIZE( D )
    CALL ComputeThermodynamicStates_Auxiliary_TABLE_Vector_Explicit &
           ( nP, D, Ev, Ne, Nm, T, Em, Ye, Ym, UseWarmGuess_Option = UseWarmGuess )

  END SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Vector


  SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Vector_Explicit &
    ( nP, D, Ev, Ne, Nm, T, Em, Ye, Ym, UseWarmGuess_Option )

    INTEGER,  INTENT(in)            :: nP
    REAL(DP), INTENT(in)            :: D(nP), Ev(nP), Ne(nP), Nm(nP)
    REAL(DP), INTENT(inout)         :: T(nP)
    REAL(DP), INTENT(out)           :: Em(nP), Ye(nP), Ym(nP)
    LOGICAL,  INTENT(in), OPTIONAL  :: UseWarmGuess_Option

    INTEGER  :: iP, ErrLoc, MaxError
    REAL(DP) :: D_P, E_P, Ye_P, Ym_P, T_P, T_Guess
    LOGICAL  :: UseWarmGuess
#if defined(THORNADO_OMP_OL)
    INTEGER  :: nChunk, nTeams
#endif

#ifdef MICROPHYSICS_WEAKLIB

    UseWarmGuess = .FALSE.
    IF ( PRESENT( UseWarmGuess_Option ) ) UseWarmGuess = UseWarmGuess_Option

    MaxError = 0
    IF ( UseWarmGuess ) THEN
#if defined(THORNADO_OMP_OL)
      nChunk = MERGE( 1, 64, nP <= 256 )
      nTeams = ( MAX( 1, nP ) + nChunk - 1 ) / nChunk
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) DIST_SCHEDULE(STATIC, nChunk) &
      !$OMP PRIVATE( ErrLoc, T_P, T_Guess ) &
      !$OMP FIRSTPRIVATE( nP ) &
      !$OMP MAP( to: D, Ev, Ne, Nm ) &
      !$OMP MAP( tofrom: T ) &
      !$OMP MAP( from: Em, Ye, Ym ) &
      !$OMP REDUCTION( MAX: MaxError )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( ErrLoc, T_P, T_Guess ) &
      !$ACC FIRSTPRIVATE( nP ) &
      !$ACC COPYIN( D, Ev, Ne, Nm ) &
      !$ACC COPY( T ) &
      !$ACC COPYOUT( Em, Ye, Ym ) &
      !$ACC REDUCTION( MAX: MaxError )
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO PRIVATE( ErrLoc, T_P, T_Guess ) REDUCTION( MAX: MaxError )
#endif
      DO iP = 1, nP

        Em(iP)  = Ev(iP) / D(iP)              ! --- Internal Energy per Mass
        Ye(iP)  = Ne(iP) / D(iP) * BaryonMass ! --- Electron Fraction
        Ym(iP)  = Nm(iP) / D(iP) * BaryonMass ! --- Muon Fraction
        T_Guess = T(iP)

        IF ( T_Guess >= Min_T .AND. T_Guess <= Max_T .AND. D(iP) >= Eos_MinD * UnitD ) THEN
          CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
                 ( D(iP), Em(iP), Ye(iP), Ym(iP), T_P, T_Guess, ErrLoc )
        ELSE
          CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
                 ( D(iP), Em(iP), Ye(iP), Ym(iP), T_P, ErrLoc )
        END IF
        T(iP)    = T_P
        MaxError = MAX( MaxError, ErrLoc )

      END DO
    ELSE
#if defined(THORNADO_OMP_OL)
      nChunk = MERGE( 1, 64, nP <= 256 )
      nTeams = ( MAX( 1, nP ) + nChunk - 1 ) / nChunk
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO NUM_TEAMS(nTeams) DIST_SCHEDULE(STATIC, nChunk) &
      !$OMP PRIVATE( ErrLoc ) &
      !$OMP FIRSTPRIVATE( nP ) &
      !$OMP MAP( to: D, Ev, Ne, Nm ) &
      !$OMP MAP( from: T, Em, Ye, Ym ) &
      !$OMP REDUCTION( MAX: MaxError )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC PRIVATE( ErrLoc ) &
      !$ACC FIRSTPRIVATE( nP ) &
      !$ACC COPYIN( D, Ev, Ne, Nm ) &
      !$ACC COPYOUT( T, Em, Ye, Ym ) &
      !$ACC REDUCTION( MAX: MaxError )
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO PRIVATE( ErrLoc ) REDUCTION( MAX: MaxError )
#endif
      DO iP = 1, nP

        Em(iP) = Ev(iP) / D(iP)              ! --- Internal Energy per Mass
        Ye(iP) = Ne(iP) / D(iP) * BaryonMass ! --- Electron Fraction
        Ym(iP) = Nm(iP) / D(iP) * BaryonMass ! --- Muon Fraction

        CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
               ( D(iP), Em(iP), Ye(iP), Ym(iP), T(iP), ErrLoc )
        MaxError = MAX( MaxError, ErrLoc )

      END DO
    END IF

    IF ( MaxError > 0 ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE FROM( D, Em, Ye, Ym )
#elif defined(THORNADO_OACC)
      !$ACC UPDATE HOST( D, Em, Ye, Ym )
#endif
      DO iP = 1, nP
        CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
               ( D(iP), Em(iP), Ye(iP), Ym(iP), T_P, ErrLoc )
        IF ( ErrLoc > 0 ) THEN
          CALL DescribeEOSComponentsInversionError( ErrLoc )
          D_P  = D(iP)  / ( Gram / Centimeter**3 )
          E_P  = Em(iP) / ( Erg / Gram )
          Ye_P = Ye(iP)
          Ym_P = Ym(iP)
          WRITE(*,*)                 '[ComputeThermodynamicStates_Auxiliary_TABLE_Vector] Error'
          WRITE(*,'(a,i5,5es23.15)') '  iP, D, E, Ye, Ym : ', iP, D_P, E_P, Ye_P, Ym_P
        END IF
      END DO
      CALL AbortEquationOfState &
             ( 'auxiliary thermodynamic-state inversion failed' )
    END IF

#endif

  END SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Vector_Explicit

  SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Scalar &
    ( D, Ev, Ne, Nm, P, T, Ye, Ym, S, Em, Gm, Cs )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: P, T, Ye, Ym, S, Em, Gm, Cs

    REAL(DP) :: E_P
#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: P_LeptPhot,E_LeptPhot,S_LeptPhot
#elif defined(MICROPHYSICS_WEAKLIB)
    REAL(DP) :: D_P, E_In, Ye_P, Ym_P, T_P
#endif

    Em = Ev / D
    Ye = Ne * ( BaryonMass / D )
    Ym = Nm * ( BaryonMass / D )

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL ComputePressure_TABLE_Scalar( D, T, Ye, Ym, P )
    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, S, EOS_S_T, EOS_OS_S, One )
    CALL GetPhotonLeptonGasEOS &
           ( D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, &
             EOS_HelmTableElectrons, EOS_HelmTableMuons, &
             P_LeptPhot, E_LeptPhot, S_LeptPhot )
    S = ( S + S_LeptPhot ) * UnitS
    CALL CalculateSoundSpeed_Separate( D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, &
        EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_P_T, EOS_OS_P, EOS_E_T, EOS_OS_E, EOS_S_T, EOS_OS_S, &
        EOS_HelmTableElectrons, EOS_HelmTableMuons, Gm, Cs )
    Gm = Gm * UnitGm
    Cs = Cs * Centimeter / Second
#elif defined(MICROPHYSICS_WEAKLIB)
    D_P  = D  / UnitD
    E_In = Em / UnitE
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    IF( D_P >= Eos_MinD )THEN
      CALL ComputeTemperatureWith_DEYpYl_Single_NoGuess_NoError &
             ( D_P, E_In, Ye_P, Ym_P, EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_OS_E, &
               T_P, EOS_HelmTableElectrons, EOS_HelmTableMuons )
      T = T_P * Kelvin
      CALL ComputeTotalPES_TABLE_Scalar &
             ( D, T, Ye, Ym, P, E_P, S, Gm, Cs )
    ELSE
      T  = Zero
      P  = Zero
      S  = Zero
      Gm = Zero
      Cs = Zero
    END IF
#else
    T  = Zero
    P  = Zero
    S  = Zero
    Gm = Zero
    Cs = Zero
#endif

  END SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Scalar

  SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Vector &
    ( D, Ev, Ne, Nm, P, T, Ye, Ym, S, Em, Gm, Cs )

    REAL(DP), INTENT(in)  :: D(1:), Ev(1:), Ne(1:), Nm(1:)
    REAL(DP), INTENT(out) :: P(1:), T (1:), Ye(1:), Ym(1:), &
                             S(1:), Em(1:), Gm(1:), Cs(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ComputeAuxiliary_Fluid_TABLE_Scalar &
             ( D(iP), Ev(iP), Ne(iP), Nm(iP), &
               P(iP), T (iP), Ye(iP), Ym(iP), &
               S(iP), Em(iP), Gm(iP), Cs(iP) )

    END DO

  END SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Vector

  SUBROUTINE ComputePressure_TABLE_Scalar &
    ( D, T, Ye, Ym, P, dPdD_Option, dPdT_Option, dPdYe_Option, dPdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: P
    REAL(DP), INTENT(out), OPTIONAL :: dPdD_Option
    REAL(DP), INTENT(out), OPTIONAL :: dPdT_Option
    REAL(DP), INTENT(out), OPTIONAL :: dPdYe_Option
    REAL(DP), INTENT(out), OPTIONAL :: dPdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dPdD, dPdT, dPdYe, dPdYm

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: P_LeptPhot, E_LeptPhot, S_LeptPhot
#endif

    ComputeDerivatives &
      =      PRESENT( dPdD_Option ) &
        .OR. PRESENT( dPdT_Option ) &
        .OR. PRESENT( dPdYe_Option ) &
        .OR. PRESENT( dPdYm_Option )

    IF( ComputeDerivatives )THEN

      dPdD  = Zero
      dPdT  = Zero
      dPdYe = Zero
      dPdYm = Zero

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE

      P = Zero
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      CALL AbortEquationOfState('Unsupported Separate EOS thermodynamic partial request.')
#endif

#else

      CALL ComputeDependentVariableAndDerivativesTotal_TABLE_Scalar &
             ( D, T, Ye, Ym, P, dPdD, dPdT, dPdYe, dPdYm, EOS_P_T, EOS_OS_P, &
               UnitP, 1, 0, 0 )

#endif

      IF( PRESENT( dPdD_Option  ) ) dPdD_Option  = dPdD
      IF( PRESENT( dPdT_Option  ) ) dPdT_Option  = dPdT
      IF( PRESENT( dPdYe_Option ) ) dPdYe_Option = dPdYe
      IF( PRESENT( dPdYm_Option ) ) dPdYm_Option = dPdYm

    ELSE

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE

      CALL ComputePressureBaryons_TABLE_Scalar &
          ( D, T, Ye, Ym, P )

      CALL GetPhotonLeptonGasEOS( &
        D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, &
        EOS_HelmTableElectrons, EOS_HelmTableMuons, &
        P_LeptPhot, E_LeptPhot, S_LeptPhot)

      P = ( P + P_LeptPhot ) * UnitP
#else

  CALL ComputeDependentVariableTotal_TABLE_Scalar &
      ( D, T, Ye, Ym, P, EOS_P_T, EOS_OS_P, &
      UnitP, 1, 0, 0 )

#endif

    END IF

  END SUBROUTINE ComputePressure_TABLE_Scalar

  SUBROUTINE ComputePressure_TABLE_Vector &
    ( D, T, Ye, Ym, P, dPdD_Option, dPdT_Option, dPdYe_Option, dPdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: P(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dPdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dPdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dPdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dPdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dPdD_Local, dPdT_Local, dPdYe_Local, dPdYm_Local

    ComputeDerivatives &
      =      PRESENT( dPdD_Option ) &
        .OR. PRESENT( dPdT_Option ) &
        .OR. PRESENT( dPdYe_Option ) &
        .OR. PRESENT( dPdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dPdD_Local(nP), dPdT_Local(nP), dPdYe_Local(nP), dPdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesTotal_TABLE_Vector &
             ( D, T, Ye, Ym, P, dPdD_Local, dPdT_Local, dPdYe_Local, dPdYm_Local, &
               EOS_P_T, EOS_OS_P, UnitP, 1, 0, 0 )

      IF( PRESENT( dPdD_Option  ) ) dPdD_Option (1:nP) = dPdD_Local (1:nP)
      IF( PRESENT( dPdT_Option  ) ) dPdT_Option (1:nP) = dPdT_Local (1:nP)
      IF( PRESENT( dPdYe_Option ) ) dPdYe_Option(1:nP) = dPdYe_Local(1:nP)
      IF( PRESENT( dPdYm_Option ) ) dPdYm_Option(1:nP) = dPdYm_Local(1:nP)

      DEALLOCATE( dPdD_Local, dPdT_Local, dPdYe_Local, dPdYm_Local )

    ELSE

      CALL ComputeDependentVariableTotal_TABLE_Vector &
             ( D, T, Ye, Ym, P, EOS_P_T, EOS_OS_P, &
             UnitP, 1, 0, 0 )

    END IF

  END SUBROUTINE ComputePressure_TABLE_Vector


  SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Scalar &
    ( D, T, Ye, Ym, E, dEdD_Option, dEdT_Option, dEdYe_Option, dEdYm_Option, Error_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: E
    REAL(DP), INTENT(out), OPTIONAL :: dEdD_Option
    REAL(DP), INTENT(out), OPTIONAL :: dEdT_Option
    REAL(DP), INTENT(out), OPTIONAL :: dEdYe_Option
    REAL(DP), INTENT(out), OPTIONAL :: dEdYm_Option

    INTEGER, INTENT(out), OPTIONAL :: Error_Option
    REAL(DP) :: EnergyGradient(4)
    LOGICAL  :: ComputeDerivatives

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE
    REAL(DP) :: P_LeptPhot, E_LeptPhot, S_LeptPhot
#endif

    IF( PRESENT( Error_Option ) ) Error_Option = 0
    ComputeDerivatives &
      =      PRESENT( dEdD_Option ) &
        .OR. PRESENT( dEdT_Option ) &
        .OR. PRESENT( dEdYe_Option ) &
        .OR. PRESENT( dEdYm_Option )

    IF( ComputeDerivatives )THEN

      EnergyGradient = Zero

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE

      E = Zero
      IF( PRESENT( Error_Option ) ) Error_Option = 1
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
      IF( .NOT. PRESENT( Error_Option ) ) &
        CALL AbortEquationOfState('Unsupported Separate EOS thermodynamic partial request.')
#endif
#else

      CALL ComputeSpecificInternalEnergyAndDerivatives_TABLE_Scalar &
             ( D, T, Ye, Ym, E, EnergyGradient, Error_Option )

#endif

      IF( PRESENT( dEdD_Option  ) ) dEdD_Option  = EnergyGradient(1)
      IF( PRESENT( dEdT_Option  ) ) dEdT_Option  = EnergyGradient(2)
      IF( PRESENT( dEdYe_Option ) ) dEdYe_Option = EnergyGradient(3)
      IF( PRESENT( dEdYm_Option ) ) dEdYm_Option = EnergyGradient(4)

    ELSE

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE

    CALL ComputeDependentVariableBaryons_TABLE_Scalar &
           ( D, T, Ye, Ym, E, EOS_E_T, EOS_OS_E, One )

    CALL GetPhotonLeptonGasEOS( &
      D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, &
      EOS_HelmTableElectrons, EOS_HelmTableMuons, &
      P_LeptPhot, E_LeptPhot, S_LeptPhot)

    E = ( E + E_LeptPhot ) * UnitE

#else

  CALL ComputeDependentVariableTotal_TABLE_Scalar &
      ( D, T, Ye, Ym, E, EOS_E_T, EOS_OS_E, &
      UnitE, 0, 1, 0, Error_Option=Error_Option )

#endif
    END IF

  END SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Scalar


  SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Vector &
    ( D, T, Ye, Ym, E, dEdD_Option, dEdT_Option, dEdYe_Option, dEdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: E(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dEdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dEdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dEdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dEdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dEdD_Local, dEdT_Local, dEdYe_Local, dEdYm_Local

    ComputeDerivatives &
      =      PRESENT( dEdD_Option ) &
        .OR. PRESENT( dEdT_Option ) &
        .OR. PRESENT( dEdYe_Option ) &
        .OR. PRESENT( dEdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dEdD_Local(nP), dEdT_Local(nP), dEdYe_Local(nP), dEdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesTotal_TABLE_Vector &
             ( D, T, Ye, Ym, E, dEdD_Local, dEdT_Local, dEdYe_Local, dEdYm_Local, &
               EOS_E_T, EOS_OS_E, UnitE, 0, 1, 0 )

      IF( PRESENT( dEdD_Option  ) ) dEdD_Option (1:nP) = dEdD_Local (1:nP)
      IF( PRESENT( dEdT_Option  ) ) dEdT_Option (1:nP) = dEdT_Local (1:nP)
      IF( PRESENT( dEdYe_Option ) ) dEdYe_Option(1:nP) = dEdYe_Local(1:nP)
      IF( PRESENT( dEdYm_Option ) ) dEdYm_Option(1:nP) = dEdYm_Local(1:nP)

      DEALLOCATE( dEdD_Local, dEdT_Local, dEdYe_Local, dEdYm_Local )

    ELSE

#ifdef INTERPOLATION_SPLIT_TABLE_SEPARATE

      CALL AbortEquationOfState &
             ( 'ComputeSpecificInternalEnergy_TABLE_Vector is not ' // &
               'implemented for INTERPOLATION_SPLIT_TABLE_SEPARATE' )

#else

      CALL ComputeDependentVariableTotal_TABLE_Vector &
          ( D, T, Ye, Ym, E, EOS_E_T, EOS_OS_E, &
          UnitE, 0, 1, 0 )

#endif

    END IF

  END SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Vector

  ! The Mue and Mum subroutines are special since you only need electron (muon) info
  SUBROUTINE ComputeElectronChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option, Error_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym ! Ym is a dummy variable
    REAL(DP), INTENT(out) :: M
    REAL(DP), INTENT(out), OPTIONAL :: dMdD_Option
    REAL(DP), INTENT(out), OPTIONAL :: dMdT_Option
    REAL(DP), INTENT(out), OPTIONAL :: dMdYe_Option
    REAL(DP), INTENT(out), OPTIONAL :: dMdYm_Option

    INTEGER, INTENT(out), OPTIONAL :: Error_Option
    INTEGER  :: ResponseError
    REAL(DP) :: MuDerivatives(2)
    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dMdD, dMdT, dMdYe, dMdYm

    TYPE(LeptonGasType) :: ElectronGasState

    IF( PRESENT(Error_Option) ) Error_Option = 0

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      ElectronGasState % t   = T  / UnitT
      ElectronGasState % rho = D  / UnitD
      ElectronGasState % yL  = Ye / UnitY
      CALL LeptonGasEOS(EOS_HelmTableElectrons,ElectronGasState,MuDerivatives,ResponseError)
      IF( PRESENT(Error_Option) ) Error_Option = ResponseError
      IF( ResponseError /= 0 )THEN
        M = Zero
        IF( PRESENT( dMdD_Option  ) ) dMdD_Option  = Zero
        IF( PRESENT( dMdT_Option  ) ) dMdT_Option  = Zero
        IF( PRESENT( dMdYe_Option ) ) dMdYe_Option = Zero
        IF( PRESENT( dMdYm_Option ) ) dMdYm_Option = Zero
        IF( PRESENT(Error_Option) ) RETURN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
        CALL AbortEquationOfState('Electron chemical-potential response is outside resolved EOS range')
#endif
        RETURN
      END IF
      ! Convert the potential derivatives from (K,YL) to code units.
      dMdT  = MuDerivatives(1)*(UnitMl/UnitT)
      dMdYe = MuDerivatives(2)*(UnitMl/UnitY)
      dMdD  = dMdYe*(Ye/D)
      dMdYm = Zero
      IF( PRESENT( dMdD_Option  ) ) dMdD_Option  = dMdD
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option  = dMdT
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option = dMdYe
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option = dMdYm
      M = ElectronGasState % mu

    ELSE

      CALL EvaluateLeptonChemicalPotential &
             ( EOS_HelmTableElectrons, T / UnitT, D / UnitD, Ye / UnitY, M )

    ENDIF

    M = M * UnitMl

  END SUBROUTINE ComputeElectronChemicalPotential_TABLE_Scalar

  SUBROUTINE ComputeElectronChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option, Error_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:) ! Ym is a dummy variable
    REAL(DP), INTENT(out)                   :: M(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdYm_Option(1:)

    INTEGER, INTENT(out), OPTIONAL :: Error_Option(:)
    LOGICAL :: ComputeDerivatives
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local

    INTEGER :: iP, nP

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    nP = SIZE( D )
    IF( PRESENT(Error_Option) ) Error_Option = 0

    IF( ComputeDerivatives )THEN

      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), dMdYe_Local(nP), dMdYm_Local(nP) )

      IF( PRESENT(Error_Option) )THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
        !$OMP MAP( to: D, T, Ye, Ym ) &
        !$OMP MAP( from: M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local, Error_Option )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC COPYIN( D, T, Ye, Ym ) &
        !$ACC COPYOUT( M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local, Error_Option )
#elif defined(THORNADO_OMP)
        !$OMP PARALLEL DO
#endif
        DO iP = 1, nP
          CALL ComputeElectronChemicalPotential_TABLE_Scalar &
            ( D(iP), T(iP), Ye(iP), Ym(iP), M(iP), &
              dMdD_Local(iP), dMdT_Local(iP), dMdYe_Local(iP), dMdYm_Local(iP), Error_Option(iP) )
        END DO
      ELSE
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
        !$OMP MAP( to: D, T, Ye, Ym ) &
        !$OMP MAP( from: M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC COPYIN( D, T, Ye, Ym ) &
        !$ACC COPYOUT( M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )
#elif defined(THORNADO_OMP)
        !$OMP PARALLEL DO
#endif
        DO iP = 1, nP
          CALL ComputeElectronChemicalPotential_TABLE_Scalar &
            ( D(iP), T(iP), Ye(iP), Ym(iP), M(iP), &
              dMdD_Local(iP), dMdT_Local(iP), dMdYe_Local(iP), dMdYm_Local(iP) )
        END DO
      END IF

      IF( PRESENT( dMdD_Option  ) ) dMdD_Option (1:nP) = dMdD_Local (1:nP)
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option (1:nP) = dMdT_Local (1:nP)
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option(1:nP) = dMdYe_Local(1:nP)
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option(1:nP) = dMdYm_Local(1:nP)

      DEALLOCATE( dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )

    ELSE

#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
      !$OMP MAP( to: D, T, Ye, Ym ) &
      !$OMP MAP( from: M )
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR &
      !$ACC COPYIN( D, T, Ye, Ym ) &
      !$ACC COPYOUT( M )
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO
#endif
      DO iP = 1, nP
        CALL ComputeElectronChemicalPotential_TABLE_Scalar &
               ( D(iP), T(iP), Ye(iP), Ym(iP), M(iP) )
      END DO

    END IF

  END SUBROUTINE ComputeElectronChemicalPotential_TABLE_Vector

  SUBROUTINE ComputeMuonChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option, Error_Option, PairCapacity_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: M
    REAL(DP), INTENT(out), OPTIONAL :: dMdD_Option
    REAL(DP), INTENT(out), OPTIONAL :: dMdT_Option
    REAL(DP), INTENT(out), OPTIONAL :: dMdYe_Option
    REAL(DP), INTENT(out), OPTIONAL :: dMdYm_Option

    INTEGER, INTENT(out), OPTIONAL :: Error_Option
    ! sec:coupledmaterialresponse: PairCapacity_Option is the finite
    ! classical pair-capacity estimate in native fraction units when Ym or
    ! M is zero; otherwise it is zero and the caller uses its nonzero formula.
    ! This optional value reuses ComputePairDegeneracy and never requests
    ! MuDerivatives. It is not an exact susceptibility of the blended EOS.
    ! D,T,Ye,Ym retain their native input units and M its native energy units.
    ! Refresh with each chemical query; no caller output may alias an input.
    REAL(DP), INTENT(out), OPTIONAL :: PairCapacity_Option
    INTEGER  :: ResponseError
    REAL(DP) :: MuDerivatives(2), PairFraction, PairDegeneracy, EtaConversion
    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dMdD, dMdT, dMdYe, dMdYm

    TYPE(LeptonGasType) :: MuonGasState

    IF( PRESENT(Error_Option) ) Error_Option = 0
    IF( PRESENT(PairCapacity_Option) ) PairCapacity_Option = Zero

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN
      MuonGasState % t   = T  / UnitT
      MuonGasState % rho = D  / UnitD
      MuonGasState % yL  = Ym / UnitY
      CALL LeptonGasEOS(EOS_HelmTableMuons,MuonGasState,MuDerivatives,ResponseError)
      IF( PRESENT(Error_Option) ) Error_Option = ResponseError
      IF( ResponseError /= 0 )THEN
        M = Zero
        IF( PRESENT( dMdD_Option  ) ) dMdD_Option  = Zero
        IF( PRESENT( dMdT_Option  ) ) dMdT_Option  = Zero
        IF( PRESENT( dMdYe_Option ) ) dMdYe_Option = Zero
        IF( PRESENT( dMdYm_Option ) ) dMdYm_Option = Zero
        IF( PRESENT(Error_Option) ) RETURN
#if !defined(THORNADO_OMP_OL) && !defined(THORNADO_OACC)
        CALL AbortEquationOfState('Muon chemical-potential response is outside resolved EOS range')
#endif
        RETURN
      END IF
      dMdT  = MuDerivatives(1)*(UnitMl/UnitT)
      dMdYm = MuDerivatives(2)*(UnitMl/UnitY)
      dMdD  = dMdYm*(Ym/D)
      dMdYe = Zero
      IF( PRESENT( dMdD_Option  ) ) dMdD_Option  = dMdD
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option  = dMdT
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option = dMdYe
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option = dMdYm
      M = MuonGasState % mu
    ELSE
      CALL EvaluateLeptonChemicalPotential &
             ( EOS_HelmTableMuons, T / UnitT, D / UnitD, Ym / UnitY, M )
    END IF

    M = M * UnitMl

    IF( PRESENT(PairCapacity_Option) )THEN
      IF( Ym == Zero .OR. M == Zero )THEN
        CALL ComputePairDegeneracy &
          ( EOS_HelmTableMuons, T/UnitT, D/UnitD, Ym/UnitY, PairDegeneracy, PairFraction )
        ! Match the existing degeneracy-to-fraction conversion: WeakLib's
        ! tabulated thermal constant and Thornado's BoltzmannConstant differ.
        EtaConversion = BoltzmannConstant*UnitT/(MeV*EOS_HelmTableMuons%ThermalConstant)
        PairCapacity_Option = PairFraction*UnitY*EtaConversion
      END IF
    END IF

  END SUBROUTINE ComputeMuonChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeMuonChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option, Error_Option )

    REAL(DP), INTENT(in)            :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)           :: M(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL :: dMdYm_Option(1:)

    INTEGER, INTENT(out), OPTIONAL :: Error_Option(:)
    LOGICAL :: ComputeDerivatives
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    INTEGER :: iP, nP

    nP = SIZE( D )
    IF( PRESENT(Error_Option) ) Error_Option = 0

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), &
                dMdYe_Local(nP), dMdYm_Local(nP) )

      IF( PRESENT(Error_Option) )THEN
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
        !$OMP MAP( to: D, T, Ye, Ym ) &
        !$OMP MAP( from: M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local, Error_Option )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC COPYIN( D, T, Ye, Ym ) &
        !$ACC COPYOUT( M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local, Error_Option )
#elif defined(THORNADO_OMP)
        !$OMP PARALLEL DO
#endif
        DO iP = 1, nP
          CALL ComputeMuonChemicalPotential_TABLE_Scalar &
            ( D(iP), T(iP), Ye(iP), Ym(iP), M(iP), &
              dMdD_Local(iP), dMdT_Local(iP), dMdYe_Local(iP), dMdYm_Local(iP), Error_Option(iP) )
        END DO
      ELSE
#if defined(THORNADO_OMP_OL)
        !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
        !$OMP MAP( to: D, T, Ye, Ym ) &
        !$OMP MAP( from: M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )
#elif defined(THORNADO_OACC)
        !$ACC PARALLEL LOOP GANG VECTOR &
        !$ACC COPYIN( D, T, Ye, Ym ) &
        !$ACC COPYOUT( M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )
#elif defined(THORNADO_OMP)
        !$OMP PARALLEL DO
#endif
        DO iP = 1, nP
          CALL ComputeMuonChemicalPotential_TABLE_Scalar &
            ( D(iP), T(iP), Ye(iP), Ym(iP), M(iP), &
              dMdD_Local(iP), dMdT_Local(iP), dMdYe_Local(iP), dMdYm_Local(iP) )
        END DO
      END IF

      IF( PRESENT( dMdD_Option  ) ) dMdD_Option (1:nP) = dMdD_Local (1:nP)
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option (1:nP) = dMdT_Local (1:nP)
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option(1:nP) = dMdYe_Local(1:nP)
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option(1:nP) = dMdYm_Local(1:nP)

      DEALLOCATE( dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )

    ELSE

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, T, Ye, Ym ) &
    !$OMP MAP( from: M )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, T, Ye, Ym ) &
    !$ACC COPYOUT( M )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
      DO iP = 1, nP
        CALL ComputeMuonChemicalPotential_TABLE_Scalar &
               ( D(iP), T(iP), Ye(iP), Ym(iP), M(iP) )
      END DO

    END IF

  END SUBROUTINE ComputeMuonChemicalPotential_TABLE_Vector


  SUBROUTINE ComputeMuonFractionFromDegeneracy_TABLE_Scalar &
    ( D, T, Ye, Eta, Ym, dYmdEta, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)    :: D, T, Ye, Eta
    REAL(DP), INTENT(inout) :: Ym
    REAL(DP), INTENT(out)   :: dYmdEta
    INTEGER,  INTENT(out) :: Error

    INTEGER :: k
    REAL(DP) :: EtaAbs, MuScale, Mu, YPair, ChiPair, YGuess, YBound
    REAL(DP) :: YLo, YHi, EtaLo, EtaHi, EtaMid, LogLo, LogHi, LogMid, YMid
    REAL(DP) :: PreviousY, PreviousEta, DerivativeScale, EtaWeaklib, EtaConversion, CompositionBound

    Error = 1
    dYmdEta = Zero
    IF( D <= Zero .OR. T < Min_T .OR. T > Max_T ) RETURN
    EtaAbs = ABS(Eta)
    MuScale = BoltzmannConstant*T
    ! weaklib's historic kmev differs slightly from Thornado's physical
    ! constant. Convert the dimensionless coordinate as well as its
    ! susceptibility so the shortcut inverts the actual EOS mu exactly.
    EtaConversion = BoltzmannConstant*UnitT/(MeV*EOS_HelmTableMuons%ThermalConstant)
    EtaWeaklib = Eta*EtaConversion
    YBound = MIN(One,(One-128*EPSILON(One))*EOS_HelmTableMuons%maxdens &
                   /((D/UnitD)*EOS_HelmTableMuons%DensityScale))
    IF( Eta >= Zero )THEN
      CompositionBound = MAX(Zero,Max_Y-Ye)
    ELSE
      CompositionBound = MAX(Zero,Ye-Min_Y)
    END IF
    IF( YBound <= Zero ) RETURN

    ! Use the actual forward pair extension both in its eta interval and
    ! below the original net-density coordinate. This avoids a search over
    ! an order-one interval for, e.g., a requested fraction of 1e-80.
    YPair = Zero
    ChiPair = Zero
    IF( ABS(EtaWeaklib) < 600.0_DP )THEN
      CALL ComputePairLeptonFraction &
        (EOS_HelmTableMuons,T/UnitT,D/UnitD,EtaWeaklib,YPair,ChiPair)
      YPair = YPair*UnitY
      ChiPair = ChiPair*UnitY*EtaConversion
      IF( ABS(EtaWeaklib) <= PairSymmetricEtaMin .OR. &
          ABS(YPair)*(D/UnitD)*EOS_HelmTableMuons%DensityScale <= EOS_HelmTableMuons%mindens )THEN
        IF( ABS(YPair) > MIN(YBound,CompositionBound) ) RETURN
        IF( Ye+YPair < Min_Y .OR. Ye+YPair > Max_Y ) RETURN
        Ym = YPair
        dYmdEta = ChiPair
        Error = 0
        RETURN
      END IF
    END IF

    Error = 2
    YGuess = ABS(Ym)
    IF( YGuess <= Zero ) YGuess = ABS(YPair)
    YGuess = MAX(TINY(One),MIN(YGuess,YBound))
    CALL ComputeMuonChemicalPotential_TABLE_Scalar &
      (D,T,Zero,SIGN(YGuess,Eta),Mu)
    EtaMid = ABS(Mu/MuScale)
    IF( ABS(EtaMid-EtaAbs) <= 64*EPSILON(One)*MAX(One,EtaAbs) )THEN
      IF( YGuess > CompositionBound .OR. Ye+SIGN(YGuess,Eta) < Min_Y &
          .OR. Ye+SIGN(YGuess,Eta) > Max_Y )THEN
        Error = 1
        RETURN
      END IF
      Ym = SIGN(YGuess,Eta)
      ! Compute a local logarithmic derivative; do not use the width of a
      ! broad initial bracket as an EOS susceptibility.
      DerivativeScale = 1.0e-5_DP
      PreviousY = YGuess*EXP(-DerivativeScale)
      CALL ComputeMuonChemicalPotential_TABLE_Scalar &
        (D,T,Zero,SIGN(PreviousY,Eta),Mu)
      PreviousEta = ABS(Mu/MuScale)
      IF( EtaMid > PreviousEta ) dYmdEta = &
        (YGuess-PreviousY)/(EtaMid-PreviousEta)
      Error = 0
      RETURN
    END IF

    IF( EtaMid < EtaAbs )THEN
      YLo = YGuess
      EtaLo = EtaMid
      YHi = YGuess
      EtaHi = EtaMid
      DO k = 1, 320
        IF( YHi >= YBound )THEN
          Error = 1
          RETURN
        END IF
        YHi = MIN(YBound,10.0_DP*YHi)
        CALL ComputeMuonChemicalPotential_TABLE_Scalar &
          (D,T,Zero,SIGN(YHi,Eta),Mu)
        EtaHi = ABS(Mu/MuScale)
        IF( EtaHi >= EtaAbs ) EXIT
        YLo = YHi
        EtaLo = EtaHi
      END DO
      IF( EtaHi < EtaAbs ) RETURN
    ELSE
      YHi = YGuess
      EtaHi = EtaMid
      YLo = YGuess
      EtaLo = EtaMid
      DO k = 1, 320
        YLo = MAX(TINY(One),0.1_DP*YLo)
        CALL ComputeMuonChemicalPotential_TABLE_Scalar &
          (D,T,Zero,SIGN(YLo,Eta),Mu)
        EtaLo = ABS(Mu/MuScale)
        IF( EtaLo <= EtaAbs ) EXIT
        IF( YLo <= TINY(One) ) RETURN
        YHi = YLo
        EtaHi = EtaLo
      END DO
      IF( EtaLo > EtaAbs ) RETURN
    END IF

    LogLo = LOG(YLo)
    LogHi = LOG(YHi)
    DO k = 1, 80
      IF( EtaHi <= EtaLo ) RETURN
      LogMid = LogLo+(EtaAbs-EtaLo)/(EtaHi-EtaLo)*(LogHi-LogLo)
      LogMid = MAX(LogLo+0.05_DP*(LogHi-LogLo), &
                   MIN(LogMid,LogHi-0.05_DP*(LogHi-LogLo)))
      YMid = EXP(LogMid)
      CALL ComputeMuonChemicalPotential_TABLE_Scalar &
        (D,T,Zero,SIGN(YMid,Eta),Mu)
      EtaMid = ABS(Mu/MuScale)
      IF( ABS(EtaMid-EtaAbs) <= 64*EPSILON(One)*MAX(One,EtaAbs) ) EXIT
      IF( EtaMid < EtaAbs )THEN
        LogLo = LogMid
        YLo = YMid
        EtaLo = EtaMid
      ELSE
        LogHi = LogMid
        YHi = YMid
        EtaHi = EtaMid
      END IF
    END DO
    IF( k > 80 ) RETURN
    IF( YMid > CompositionBound .OR. Ye+SIGN(YMid,Eta) < Min_Y &
        .OR. Ye+SIGN(YMid,Eta) > Max_Y )THEN
      Error = 1
      RETURN
    END IF
    Ym = SIGN(YMid,Eta)
    PreviousY = YMid*EXP(-1.0e-5_DP)
    CALL ComputeMuonChemicalPotential_TABLE_Scalar &
      (D,T,Zero,SIGN(PreviousY,Eta),Mu)
    PreviousEta = ABS(Mu/MuScale)
    IF( EtaMid > PreviousEta ) dYmdEta = &
      (YMid-PreviousY)/(EtaMid-PreviousEta)
    Error = 0

  END SUBROUTINE ComputeMuonFractionFromDegeneracy_TABLE_Scalar


  SUBROUTINE ComputeMuonFractionFromDegeneracy_TABLE_Vector &
    ( D, T, Ye, Eta, Ym, dYmdEta, Error )

    REAL(DP), INTENT(in)    :: D(:), T(:), Ye(:), Eta(:)
    REAL(DP), INTENT(inout) :: Ym(:)
    REAL(DP), INTENT(out)   :: dYmdEta(:)
    INTEGER,  INTENT(out) :: Error(:)

    INTEGER :: iP

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, T, Ye, Eta ) MAP( tofrom: Ym ) &
    !$OMP MAP( from: dYmdEta, Error )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, T, Ye, Eta ) COPY( Ym ) COPYOUT( dYmdEta, Error )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, SIZE(D)
      CALL ComputeMuonFractionFromDegeneracy_TABLE_Scalar &
             ( D(iP), T(iP), Ye(iP), Eta(iP), &
               Ym(iP), dYmdEta(iP), Error(iP) )
    END DO

  END SUBROUTINE ComputeMuonFractionFromDegeneracy_TABLE_Vector


  SUBROUTINE ComputeProtonChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: M
    REAL(DP), INTENT(out), OPTIONAL         :: dMdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dMdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dMdD, dMdT, dMdYe, dMdYm

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, M, dMdD, dMdT, dMdYe, dMdYm, EOS_Mp_T, EOS_OS_Mp, UnitMp )

      IF( PRESENT( dMdD_Option  ) ) dMdD_Option  = dMdD
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option  = dMdT
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option = dMdYe
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option = dMdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, M, EOS_Mp_T, EOS_OS_Mp, UnitMp )

    END IF

  END SUBROUTINE ComputeProtonChemicalPotential_TABLE_Scalar


  ! THIS SUBROUTINE IS UNTOUCHED, NOT SURE HOW TO HANDLE IT
  SUBROUTINE ComputeProtonChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: M(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), dMdYe_Local(nP), dMdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local, EOS_Mp_T, EOS_OS_Mp, UnitMp )

      IF( PRESENT( dMdD_Option  ) ) dMdD_Option (1:nP) = dMdD_Local (1:nP)
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option (1:nP) = dMdT_Local (1:nP)
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option(1:nP) = dMdYe_Local(1:nP)
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option(1:nP) = dMdYm_Local(1:nP)

      DEALLOCATE( dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, M, EOS_Mp_T, EOS_OS_Mp, UnitMp )

    END IF

  END SUBROUTINE ComputeProtonChemicalPotential_TABLE_Vector


  SUBROUTINE ComputeNeutronChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: M
    REAL(DP), INTENT(out), OPTIONAL         :: dMdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dMdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dMdD, dMdT, dMdYe, dMdYm

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, M, dMdD, dMdT, dMdYe, dMdYm, EOS_Mn_T, EOS_OS_Mn, UnitMn )

      IF( PRESENT( dMdD_Option  ) ) dMdD_Option  = dMdD
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option  = dMdT
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option = dMdYe
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option = dMdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, M, EOS_Mn_T, EOS_OS_Mn, UnitMn )

    END IF

  END SUBROUTINE ComputeNeutronChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeNeutronChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: M(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dMdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), dMdYe_Local(nP), dMdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, M, dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local, EOS_Mn_T, EOS_OS_Mn, UnitMn )

      IF( PRESENT( dMdD_Option  ) ) dMdD_Option (1:nP) = dMdD_Local (1:nP)
      IF( PRESENT( dMdT_Option  ) ) dMdT_Option (1:nP) = dMdT_Local (1:nP)
      IF( PRESENT( dMdYe_Option ) ) dMdYe_Option(1:nP) = dMdYe_Local(1:nP)
      IF( PRESENT( dMdYm_Option ) ) dMdYm_Option(1:nP) = dMdYm_Local(1:nP)

      DEALLOCATE( dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, M, EOS_Mn_T, EOS_OS_Mn, UnitMn )

    END IF

  END SUBROUTINE ComputeNeutronChemicalPotential_TABLE_Vector


  SUBROUTINE ComputeProtonMassFraction_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dXdD, dXdT, dXdYe, dXdYm

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, dXdD, dXdT, dXdYe, dXdYm, Xp_T, OS_Xp, UnitXp )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option  = dXdD
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option  = dXdT
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option = dXdYe
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option = dXdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, Xp_T, OS_Xp, UnitXp )

    END IF

  END SUBROUTINE ComputeProtonMassFraction_TABLE_Scalar


  ! THIS SUBROUTINE IS UNTOUCHED, NOT SURE HOW TO HANDLE IT
  SUBROUTINE ComputeProtonMassFraction_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYe_Local(nP), dXdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local, Xp_T, OS_Xp, UnitXp )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option (1:nP) = dXdD_Local (1:nP)
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option (1:nP) = dXdT_Local (1:nP)
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option(1:nP) = dXdYe_Local(1:nP)
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option(1:nP) = dXdYm_Local(1:nP)

      DEALLOCATE( dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, Xp_T, OS_Xp, UnitXp )

    END IF

  END SUBROUTINE ComputeProtonMassFraction_TABLE_Vector


  SUBROUTINE ComputeNeutronMassFraction_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dXdD, dXdT, dXdYe, dXdYm

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, dXdD, dXdT, dXdYe, dXdYm, Xn_T, OS_Xn, UnitXn )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option  = dXdD
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option  = dXdT
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option = dXdYe
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option = dXdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, Xn_T, OS_Xn, UnitXn )

    END IF

  END SUBROUTINE ComputeNeutronMassFraction_TABLE_Scalar

  SUBROUTINE ComputeNeutronMassFraction_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYe_Local(nP), dXdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local, Xn_T, OS_Xn, UnitXn )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option (1:nP) = dXdD_Local (1:nP)
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option (1:nP) = dXdT_Local (1:nP)
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option(1:nP) = dXdYe_Local(1:nP)
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option(1:nP) = dXdYm_Local(1:nP)

      DEALLOCATE( dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, Xn_T, OS_Xn, UnitXn )

    END IF

  END SUBROUTINE ComputeNeutronMassFraction_TABLE_Vector


  SUBROUTINE ComputeHeavyMassFraction_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dXdD, dXdT, dXdYe, dXdYm

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, dXdD, dXdT, dXdYe, dXdYm, Xh_T, OS_Xh, UnitXh )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option  = dXdD
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option  = dXdT
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option = dXdYe
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option = dXdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, Xh_T, OS_Xh, UnitXh )

    END IF

  END SUBROUTINE ComputeHeavyMassFraction_TABLE_Scalar

  SUBROUTINE ComputeHeavyMassFraction_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYe_Local(nP), dXdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local, Xh_T, OS_Xh, UnitXh )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option (1:nP) = dXdD_Local (1:nP)
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option (1:nP) = dXdT_Local (1:nP)
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option(1:nP) = dXdYe_Local(1:nP)
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option(1:nP) = dXdYm_Local(1:nP)

      DEALLOCATE( dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, Xh_T, OS_Xh, UnitXh )

    END IF

  END SUBROUTINE ComputeHeavyMassFraction_TABLE_Vector

  SUBROUTINE ComputeHeavyMassNumber_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dXdD, dXdT, dXdYe, dXdYm

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, dXdD, dXdT, dXdYe, dXdYm, Ah_T, OS_Ah, UnitAh )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option  = dXdD
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option  = dXdT
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option = dXdYe
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option = dXdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, X, Ah_T, OS_Ah, UnitAh )

    END IF

  END SUBROUTINE ComputeHeavyMassNumber_TABLE_Scalar

  SUBROUTINE ComputeHeavyMassNumber_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYe_Option, dXdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dXdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYe_Option ) &
        .OR. PRESENT( dXdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYe_Local(nP), dXdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local, Ah_T, OS_Ah, UnitAh )

      IF( PRESENT( dXdD_Option  ) ) dXdD_Option (1:nP) = dXdD_Local (1:nP)
      IF( PRESENT( dXdT_Option  ) ) dXdT_Option (1:nP) = dXdT_Local (1:nP)
      IF( PRESENT( dXdYe_Option ) ) dXdYe_Option(1:nP) = dXdYe_Local(1:nP)
      IF( PRESENT( dXdYm_Option ) ) dXdYm_Option(1:nP) = dXdYm_Local(1:nP)

      DEALLOCATE( dXdD_Local, dXdT_Local, dXdYe_Local, dXdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, X, Ah_T, OS_Ah, UnitAh )

    END IF

  END SUBROUTINE ComputeHeavyMassNumber_TABLE_Vector


  SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, Munue, ChargedCurrentActive_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: Munue
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentActive_Option

    REAL(DP) :: D_P
    REAL(DP) :: Mue, Mup, Mun

#ifdef MICROPHYSICS_WEAKLIB

    IF( PRESENT( ChargedCurrentActive_Option ) )THEN
      IF( .NOT. ChargedCurrentActive_Option )THEN
        Munue = Zero
        RETURN
      END IF
    END IF

    D_P  = D / UnitD

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeNeutronChemicalPotential_TABLE_Scalar &
        ( D, T, Ye, Ym, Mun )

      CALL ComputeProtonChemicalPotential_TABLE_Scalar &
        ( D, T, Ye, Ym, Mup )

      CALL ComputeElectronChemicalPotential_TABLE_Scalar &
        ( D, T, Ye, Ym, Mue )

      Mue  = Mue
      Mup  = Mup
      Mun  = Mun

      Munue  = ( Mue  + Mup ) - Mun
    ELSE
      Munue = Zero
    END IF

#else

    Munue  = Zero

#endif

  END SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, Munue, ChargedCurrentMask_Option )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: Munue(1:)
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentMask_Option(1:)

    REAL(DP) :: D_P, T_P, Ye_P, Ym_P
    REAL(DP) :: Mue, Mup, Mun
    LOGICAL  :: ChargedCurrentMask(1:SIZE(D))

    INTEGER  :: iP, nP

    nP = SIZE( D )

    IF( PRESENT( ChargedCurrentMask_Option ) )THEN
      ChargedCurrentMask = ChargedCurrentMask_Option
    ELSE
      ChargedCurrentMask = .TRUE.
    END IF

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, T_P, Ye_P, Ym_P, Mue, Mup, Mun ) &
    !$OMP MAP( to: D, T, Ye, Ym, ChargedCurrentMask, &
    !$OMP          EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_OS_Mp, EOS_OS_Mn, EOS_Mp_T, EOS_Mn_T ) &
    !$OMP MAP( from: Munue )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, T_P, Ye_P, Ym_P, Mue, Mup, Mun ) &
    !$ACC COPYIN( D, T, Ye, Ym, ChargedCurrentMask, &
    !$ACC         EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_OS_Mp, EOS_OS_Mn, EOS_Mp_T, EOS_Mn_T ) &
    !$ACC COPYOUT( Munue )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, T_P, Ye_P, Ym_P, Mue, Mup, Mun )
#endif
    DO iP = 1, nP

      D_P  = D(iP)
      T_P  = T(iP)
      Ye_P = Ye(iP)
      Ym_P = Ym(iP)

      IF( ChargedCurrentMask(iP) .AND. D_P / UnitD >= Eos_MinD )THEN
        CALL ComputeNeutronChemicalPotential_TABLE_Scalar &
          ( D_P, T_P, Ye_P, Ym_P, Mun )

        CALL ComputeProtonChemicalPotential_TABLE_Scalar &
          ( D_P, T_P, Ye_P, Ym_P, Mup )

        CALL ComputeElectronChemicalPotential_TABLE_Scalar &
          ( D_P, T_P, Ye_P, Ym_P, Mue )

        Munue(iP)  = ( Mue  + Mup ) - Mun
      ELSE
        Munue(iP) = Zero
      END IF

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: Munue )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( Munue )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      Munue(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Vector

  SUBROUTINE ComputeMuonNeutrinoChemicalPotential_TABLE_Scalar &
      ( D, T, Ye, Ym, Munum, ChargedCurrentActive_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: Munum
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentActive_Option

    REAL(DP) :: Mum, Mup, Mun

#ifdef MICROPHYSICS_WEAKLIB

    IF( PRESENT( ChargedCurrentActive_Option ) )THEN
      IF( .NOT. ChargedCurrentActive_Option )THEN
        Munum = Zero
        RETURN
      END IF
    END IF

    CALL ComputeNeutronChemicalPotential_TABLE_Scalar &
      ( D, T, Ye, Ym, Mun )

    CALL ComputeProtonChemicalPotential_TABLE_Scalar &
      ( D, T, Ye, Ym, Mup )

    CALL ComputeMuonChemicalPotential_TABLE_Scalar &
      ( D, T, Ye, Ym, Mum )

    Munum = Mum - ( Mun - Mup )

#else

    Munum  = Zero

#endif

  END SUBROUTINE ComputeMuonNeutrinoChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeMuonNeutrinoChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, Munum, ChargedCurrentMask_Option )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: Munum(1:)
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentMask_Option(1:)

    REAL(DP) :: D_P, T_P, Ye_P, Ym_P
    REAL(DP) :: Mup, Mun, Mum
    LOGICAL  :: ChargedCurrentMask(1:SIZE(D))

    INTEGER  :: iP, nP

    nP = SIZE( D )

    IF( PRESENT( ChargedCurrentMask_Option ) )THEN
      ChargedCurrentMask = ChargedCurrentMask_Option
    ELSE
      ChargedCurrentMask = .TRUE.
    END IF

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, T_P, Ye_P, Ym_P, Mum, Mup, Mun ) &
    !$OMP MAP( to: D, T, Ye, Ym, ChargedCurrentMask, &
    !$OMP          EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_OS_Mp, EOS_OS_Mn, EOS_Mp_T, EOS_Mn_T ) &
    !$OMP MAP( from: Munum )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, T_P, Ye_P, Ym_P, Mum, Mup, Mun ) &
    !$ACC COPYIN( D, T, Ye, Ym, ChargedCurrentMask, &
    !$ACC         EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_OS_Mp, EOS_OS_Mn, EOS_Mp_T, EOS_Mn_T ) &
    !$ACC COPYOUT( Munum )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, T_P, Ye_P, Ym_P, Mum, Mup, Mun )
#endif
    DO iP = 1, nP

      D_P  = D(iP)
      T_P  = T(iP)
      Ye_P = Ye(iP)
      Ym_P = Ym(iP)

      IF( ChargedCurrentMask(iP) )THEN
        CALL ComputeNeutronChemicalPotential_TABLE_Scalar &
          ( D_P, T_P, Ye_P, Ym_P, Mun )

        CALL ComputeProtonChemicalPotential_TABLE_Scalar &
          ( D_P, T_P, Ye_P, Ym_P, Mup )

        CALL ComputeMuonChemicalPotential_TABLE_Scalar &
          ( D_P, T_P, Ye_P, Ym_P, Mum )

        Munum(iP) = Mum - ( Mun - Mup )
      ELSE
        Munum(iP) = Zero
      END IF

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: Munum )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( Munum )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      Munum(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeMuonNeutrinoChemicalPotential_TABLE_Vector

  SUBROUTINE ComputeProtonEffectiveMass_TABLE_Scalar &
    ( D, T, Ye, Ym, Emp, dEmpdD_Option, dEmpdT_Option, dEmpdYe_Option, dEmpdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: Emp
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dEmpdD, dEmpdT, dEmpdYe, dEmpdYm

    ComputeDerivatives &
      =      PRESENT( dEmpdD_Option ) &
        .OR. PRESENT( dEmpdT_Option ) &
        .OR. PRESENT( dEmpdYe_Option ) &
        .OR. PRESENT( dEmpdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Emp, dEmpdD, dEmpdT, dEmpdYe, dEmpdYm, Emp_T, OS_Emp, UnitEmp )

      IF( PRESENT( dEmpdD_Option  ) ) dEmpdD_Option  = dEmpdD
      IF( PRESENT( dEmpdT_Option  ) ) dEmpdT_Option  = dEmpdT
      IF( PRESENT( dEmpdYe_Option ) ) dEmpdYe_Option = dEmpdYe
      IF( PRESENT( dEmpdYm_Option ) ) dEmpdYm_Option = dEmpdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Emp, Emp_T, OS_Emp, UnitEmp )

    END IF

  END SUBROUTINE ComputeProtonEffectiveMass_TABLE_Scalar

  SUBROUTINE ComputeProtonEffectiveMass_TABLE_Vector &
    ( D, T, Ye, Ym, Emp, dEmpdD_Option, dEmpdT_Option, dEmpdYe_Option, dEmpdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Emp(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmpdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dEmpdD_Local, dEmpdT_Local, dEmpdYe_Local, dEmpdYm_Local

    ComputeDerivatives &
      =      PRESENT( dEmpdD_Option ) &
        .OR. PRESENT( dEmpdT_Option ) &
        .OR. PRESENT( dEmpdYe_Option ) &
        .OR. PRESENT( dEmpdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dEmpdD_Local(nP), dEmpdT_Local(nP), dEmpdYe_Local(nP), dEmpdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Emp, dEmpdD_Local, dEmpdT_Local, dEmpdYe_Local, dEmpdYm_Local, Emp_T, OS_Emp, UnitEmp )

      IF( PRESENT( dEmpdD_Option  ) ) dEmpdD_Option (1:nP) = dEmpdD_Local (1:nP)
      IF( PRESENT( dEmpdT_Option  ) ) dEmpdT_Option (1:nP) = dEmpdT_Local (1:nP)
      IF( PRESENT( dEmpdYe_Option ) ) dEmpdYe_Option(1:nP) = dEmpdYe_Local(1:nP)
      IF( PRESENT( dEmpdYm_Option ) ) dEmpdYm_Option(1:nP) = dEmpdYm_Local(1:nP)

      DEALLOCATE( dEmpdD_Local, dEmpdT_Local, dEmpdYe_Local, dEmpdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Emp, Emp_T, OS_Emp, UnitEmp )

    END IF

  END SUBROUTINE ComputeProtonEffectiveMass_TABLE_Vector


  SUBROUTINE ComputeNeutronEffectiveMass_TABLE_Scalar &
    ( D, T, Ye, Ym, Emn, dEmndD_Option, dEmndT_Option, dEmndYe_Option, dEmndYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: Emn
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dEmndD, dEmndT, dEmndYe, dEmndYm

    ComputeDerivatives &
      =      PRESENT( dEmndD_Option ) &
        .OR. PRESENT( dEmndT_Option ) &
        .OR. PRESENT( dEmndYe_Option ) &
        .OR. PRESENT( dEmndYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Emn, dEmndD, dEmndT, dEmndYe, dEmndYm, Emn_T, OS_Emn, UnitEmn )

      IF( PRESENT( dEmndD_Option  ) ) dEmndD_Option  = dEmndD
      IF( PRESENT( dEmndT_Option  ) ) dEmndT_Option  = dEmndT
      IF( PRESENT( dEmndYe_Option ) ) dEmndYe_Option = dEmndYe
      IF( PRESENT( dEmndYm_Option ) ) dEmndYm_Option = dEmndYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Emn, Emn_T, OS_Emn, UnitEmn )

    END IF

  END SUBROUTINE ComputeNeutronEffectiveMass_TABLE_Scalar

  SUBROUTINE ComputeNeutronEffectiveMass_TABLE_Vector &
    ( D, T, Ye, Ym, Emn, dEmndD_Option, dEmndT_Option, dEmndYe_Option, dEmndYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Emn(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dEmndYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dEmndD_Local, dEmndT_Local, dEmndYe_Local, dEmndYm_Local

    ComputeDerivatives &
      =      PRESENT( dEmndD_Option ) &
        .OR. PRESENT( dEmndT_Option ) &
        .OR. PRESENT( dEmndYe_Option ) &
        .OR. PRESENT( dEmndYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dEmndD_Local(nP), dEmndT_Local(nP), dEmndYe_Local(nP), dEmndYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Emn, dEmndD_Local, dEmndT_Local, dEmndYe_Local, dEmndYm_Local, Emn_T, OS_Emn, UnitEmn )

      IF( PRESENT( dEmndD_Option  ) ) dEmndD_Option (1:nP) = dEmndD_Local (1:nP)
      IF( PRESENT( dEmndT_Option  ) ) dEmndT_Option (1:nP) = dEmndT_Local (1:nP)
      IF( PRESENT( dEmndYe_Option ) ) dEmndYe_Option(1:nP) = dEmndYe_Local(1:nP)
      IF( PRESENT( dEmndYm_Option ) ) dEmndYm_Option(1:nP) = dEmndYm_Local(1:nP)

      DEALLOCATE( dEmndD_Local, dEmndT_Local, dEmndYe_Local, dEmndYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Emn, Emn_T, OS_Emn, UnitEmn )

    END IF

  END SUBROUTINE ComputeNeutronEffectiveMass_TABLE_Vector

  SUBROUTINE ComputeProtonSelfEnergy_TABLE_Scalar &
    ( D, T, Ye, Ym, Sep, dSepdD_Option, dSepdT_Option, dSepdYe_Option, dSepdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: Sep
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dSepdD, dSepdT, dSepdYe, dSepdYm

    ComputeDerivatives &
      =      PRESENT( dSepdD_Option ) &
        .OR. PRESENT( dSepdT_Option ) &
        .OR. PRESENT( dSepdYe_Option ) &
        .OR. PRESENT( dSepdYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Sep, dSepdD, dSepdT, dSepdYe, dSepdYm, Sep_T, OS_Sep, UnitSep )

      IF( PRESENT( dSepdD_Option  ) ) dSepdD_Option  = dSepdD
      IF( PRESENT( dSepdT_Option  ) ) dSepdT_Option  = dSepdT
      IF( PRESENT( dSepdYe_Option ) ) dSepdYe_Option = dSepdYe
      IF( PRESENT( dSepdYm_Option ) ) dSepdYm_Option = dSepdYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Sep, Sep_T, OS_Sep, UnitSep )

    END IF

  END SUBROUTINE ComputeProtonSelfEnergy_TABLE_Scalar

  SUBROUTINE ComputeProtonSelfEnergy_TABLE_Vector &
    ( D, T, Ye, Ym, Sep, dSepdD_Option, dSepdT_Option, dSepdYe_Option, dSepdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Sep(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSepdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dSepdD_Local, dSepdT_Local, dSepdYe_Local, dSepdYm_Local

    ComputeDerivatives &
      =      PRESENT( dSepdD_Option ) &
        .OR. PRESENT( dSepdT_Option ) &
        .OR. PRESENT( dSepdYe_Option ) &
        .OR. PRESENT( dSepdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dSepdD_Local(nP), dSepdT_Local(nP), dSepdYe_Local(nP), dSepdYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Sep, dSepdD_Local, dSepdT_Local, dSepdYe_Local, dSepdYm_Local, Sep_T, OS_Sep, UnitSep )

      IF( PRESENT( dSepdD_Option  ) ) dSepdD_Option (1:nP) = dSepdD_Local (1:nP)
      IF( PRESENT( dSepdT_Option  ) ) dSepdT_Option (1:nP) = dSepdT_Local (1:nP)
      IF( PRESENT( dSepdYe_Option ) ) dSepdYe_Option(1:nP) = dSepdYe_Local(1:nP)
      IF( PRESENT( dSepdYm_Option ) ) dSepdYm_Option(1:nP) = dSepdYm_Local(1:nP)

      DEALLOCATE( dSepdD_Local, dSepdT_Local, dSepdYe_Local, dSepdYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Sep, Sep_T, OS_Sep, UnitSep )

    END IF

  END SUBROUTINE ComputeProtonSelfEnergy_TABLE_Vector

  SUBROUTINE ComputeNeutronSelfEnergy_TABLE_Scalar &
    ( D, T, Ye, Ym, Sen, dSendD_Option, dSendT_Option, dSendYe_Option, dSendYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: Sen
    REAL(DP), INTENT(out), OPTIONAL         :: dSendD_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dSendT_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dSendYe_Option
    REAL(DP), INTENT(out), OPTIONAL         :: dSendYm_Option

    LOGICAL  :: ComputeDerivatives
    REAL(DP) :: dSendD, dSendT, dSendYe, dSendYm

    ComputeDerivatives &
      =      PRESENT( dSendD_Option ) &
        .OR. PRESENT( dSendT_Option ) &
        .OR. PRESENT( dSendYe_Option ) &
        .OR. PRESENT( dSendYm_Option )

    IF( ComputeDerivatives )THEN

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Sen, dSendD, dSendT, dSendYe, dSendYm, Sen_T, OS_Sen, UnitSen )

      IF( PRESENT( dSendD_Option  ) ) dSendD_Option  = dSendD
      IF( PRESENT( dSendT_Option  ) ) dSendT_Option  = dSendT
      IF( PRESENT( dSendYe_Option ) ) dSendYe_Option = dSendYe
      IF( PRESENT( dSendYm_Option ) ) dSendYm_Option = dSendYm

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Scalar &
             ( D, T, Ye, Ym, Sen, Sen_T, OS_Sen, UnitSen )

    END IF

  END SUBROUTINE ComputeNeutronSelfEnergy_TABLE_Scalar

  SUBROUTINE ComputeNeutronSelfEnergy_TABLE_Vector &
    ( D, T, Ye, Ym, Sen, dSendD_Option, dSendT_Option, dSendYe_Option, dSendYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Sen(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSendD_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSendT_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSendYe_Option(1:)
    REAL(DP), INTENT(out), OPTIONAL         :: dSendYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: &
      dSendD_Local, dSendT_Local, dSendYe_Local, dSendYm_Local

    ComputeDerivatives &
      =      PRESENT( dSendD_Option ) &
        .OR. PRESENT( dSendT_Option ) &
        .OR. PRESENT( dSendYe_Option ) &
        .OR. PRESENT( dSendYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dSendD_Local(nP), dSendT_Local(nP), dSendYe_Local(nP), dSendYm_Local(nP) )

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Sen, dSendD_Local, dSendT_Local, dSendYe_Local, dSendYm_Local, Sen_T, OS_Sen, UnitSen )

      IF( PRESENT( dSendD_Option  ) ) dSendD_Option (1:nP) = dSendD_Local (1:nP)
      IF( PRESENT( dSendT_Option  ) ) dSendT_Option (1:nP) = dSendT_Local (1:nP)
      IF( PRESENT( dSendYe_Option ) ) dSendYe_Option(1:nP) = dSendYe_Local(1:nP)
      IF( PRESENT( dSendYm_Option ) ) dSendYm_Option(1:nP) = dSendYm_Local(1:nP)

      DEALLOCATE( dSendD_Local, dSendT_Local, dSendYe_Local, dSendYm_Local )

    ELSE

      CALL ComputeDependentVariableBaryons_TABLE_Vector &
             ( D, T, Ye, Ym, Sen, Sen_T, OS_Sen, UnitSen )

    END IF

  END SUBROUTINE ComputeNeutronSelfEnergy_TABLE_Vector

  SUBROUTINE ComputeDependentVariableBaryons_TABLE_Scalar &
    ( D, T, Ye, Ym, V, V_T, OS_V, Units_V )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: V
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P, V_P

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    T_P = T / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    IF ( D_P >= Eos_MinD ) THEN
      CALL LogInterpolateSingleVariable_3D_Custom_Point &
            ( D_P, T_P, Yp_P, EOS_D_T, EOS_T_T, EOS_Yp_T, OS_V, V_T, V_P )
    ELSE
      V_P = Zero
    END IF
    V = V_P * Units_V

#else

    V = Zero

#endif

  END SUBROUTINE ComputeDependentVariableBaryons_TABLE_Scalar


  SUBROUTINE ComputeDependentVariableBaryons_TABLE_Vector &
    ( D, T, Ye, Ym, V, V_T, OS_V, Units_V )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: V(1:)
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    INTEGER  :: iP, nP
    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P, V_P

    nP = SIZE( D )

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, V_P ) &
    !$OMP MAP( to: D, T, Ye, Ym, EOS_D_T, EOS_T_T, EOS_Yp_T, OS_V, V_T ) &
    !$OMP MAP( from: V )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, V_P ) &
    !$ACC COPYIN( D, T, Ye, Ym, EOS_D_T, EOS_T_T, EOS_Yp_T, OS_V, V_T ) &
    !$ACC COPYOUT( V )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, V_P )
#endif
    DO iP = 1, nP

      D_P  = D(iP) / UnitD
      T_P  = T(iP) / UnitT
      Ye_P = Ye(iP) / UnitY
      Ym_P = Ym(iP) / UnitY
      Yp_P = Ye_P + Ym_P

      IF ( D_P >= Eos_MinD ) THEN
        CALL LogInterpolateSingleVariable_3D_Custom_Point &
              ( D_P, T_P, Yp_P, EOS_D_T, EOS_T_T, EOS_Yp_T, OS_V, V_T, V_P )

      V(iP) = V_P * Units_V
      ELSE
        V(iP) = Zero
      END IF

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: V )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( V )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      V(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeDependentVariableBaryons_TABLE_Vector

  SUBROUTINE ComputePressureBaryons_TABLE_Scalar &
    ( D, T, Ye, Ym, P )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: P

    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P
    REAL(DP) :: LocalOffset
    REAL(DP) :: D_cube(2), T_cube(2), Yp_cube(2), P_cube(2,2,2)
    INTEGER  :: iD, iT, iYp
    INTEGER  :: SizeDs, SizeTs, SizeYps

#ifdef MICROPHYSICS_WEAKLIB

    D_P  = D  / UnitD
    T_P  = T  / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    ! Bracekt points and find the cube in the table
    SizeDs = SIZE( EOS_D_T )
    SizeTs = SIZE( EOS_T_T )
    SizeYps = SIZE( EOS_Yp_T )

    iD  = Index1D_Log( D_P , EOS_D_T  )
    iT  = Index1D_Log( T_P , EOS_T_T  )
    iYp = Index1D_Lin( Yp_P, EOS_Yp_T )

    iD  = MIN( MAX( 1, iD ) , SizeDs - 1  )
    iT  = MIN( MAX( 1, iT ) , SizeTs - 1  )
    iYp = MIN( MAX( 1, iYp ), SizeYps - 1 )

    P_cube  = EOS_P_T (iD:iD+1,iT:iT+1,iYp:iYp+1)
    D_cube  = EOS_D_T (iD:iD+1)
    T_cube  = EOS_T_T (iT:iT+1)
    Yp_cube = EOS_Yp_T(iYp:iYp+1)

    LocalOffset = MINVAL(P_cube)
    IF (LocalOffset .lt. 0.0_dp) THEN
        LocalOffset = -1.1d0*LocalOffset
    ELSE
        LocalOffset = 0.0_dp
    ENDIF

    IF ( D_P >= Eos_MinD ) THEN
      CALL LogInterpolateSingleVariable_3D_Custom_Point &
            ( D_P, T_P, Yp_P, D_cube, T_cube, Yp_cube, LocalOffset, &
            LOG10(P_cube + LocalOffset), P )
    ELSE
      P = 0.0d0
    ENDIF

#else

    P = Zero

#endif

  END SUBROUTINE ComputePressureBaryons_TABLE_Scalar

  SUBROUTINE ComputeDependentVariableTotal_TABLE_Scalar &
    ( D, T, Ye, Ym, V, V_T, OS_V, Units_V, &
    ReturnP, ReturnE, ReturnS, Error_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: V
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V
    INTEGER,  INTENT(in)  :: ReturnP, ReturnE, ReturnS
    INTEGER,  INTENT(out), OPTIONAL :: Error_Option

    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P, V_P
    REAL(DP) :: Ye_over_Yp, Ym_over_Yp
    REAL(DP) :: D_Cube, T_cube, Ye_Cube, Ym_Cube
    REAL(DP) :: Vtot(2,2,2), P_lp, E_lp, S_lp

    INTEGER  :: iD, iT, iYp, iL_D, iL_Y, iL_T
    INTEGER  :: SizeDs, SizeTs, SizeYps

#ifdef MICROPHYSICS_WEAKLIB

    IF( PRESENT(Error_Option) ) Error_Option = 0
    D_P  = D / UnitD
    T_P  = T / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    IF ( D_P < Eos_MinD ) THEN
      V = Zero
      RETURN
    ENDIF

    Ye_over_Yp = Ye_P / Yp_P
    Ym_over_Yp = Ym_P / Yp_P

    ! Now bracket the points
    SizeDs  = SIZE( EOS_D_T  )
    SizeTs  = SIZE( EOS_T_T  )
    SizeYps = SIZE( EOS_Yp_T )

    iD  = Index1D_Log( D_P , EOS_D_T  )
    iT  = Index1D_Log( T_P , EOS_T_T  )
    iYp = Index1D_Lin( Yp_P, EOS_Yp_T )

    iD  = MIN( MAX( 1, iD ) , SizeDs - 1  )
    iT  = MIN( MAX( 1, iT ) , SizeTs - 1  )
    iYp = MIN( MAX( 1, iYp ), SizeYps - 1 )

    DO iL_T = 1, 2
      DO iL_D = 1, 2
        DO iL_Y = 1, 2

          T_Cube  = EOS_T_T (iT +iL_T-1)
          D_Cube  = EOS_D_T (iD +iL_D-1)
          Ye_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ye_over_Yp
          Ym_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ym_over_Yp

          CALL GetPhotonLeptonGasEOS( &
            D_Cube, T_Cube, Ye_Cube, Ym_Cube, &
            EOS_HelmTableElectrons, EOS_HelmTableMuons, &
            P_lp, E_lp, S_lp )

          IF ( ReturnP == 1 ) THEN
            Vtot(iL_D,iL_T,iL_Y) = V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + P_lp
          ELSE IF ( ReturnE == 1 ) THEN
            Vtot(iL_D,iL_T,iL_Y) = 10.0**V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + E_lp
          ELSE
            Vtot(iL_D,iL_T,iL_Y) = 10.0**V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + S_lp
          END IF

        END DO
      END DO
    END DO

    CALL LogInterpolateSingleVariable_3D_Custom_Point &
           ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
           OS_V, LOG10(Vtot), V_P )

    V = V_P * Units_V

#else

    V = Zero

#endif

  END SUBROUTINE ComputeDependentVariableTotal_TABLE_Scalar

  SUBROUTINE ComputeSpecificInternalEnergyAndDerivatives_TABLE_Scalar &
    ( D, T, Ye, Ym, E, Derivatives, Error_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Complete derivative of the corner-based combined specific internal energy.
    ! Composition ratios also move the lepton values at each baryon corner.
    REAL(DP), INTENT(in)            :: D, T, Ye, Ym
    REAL(DP), INTENT(out)           :: E
    REAL(DP), INTENT(out)           :: Derivatives(4) ! rho, T, Ye, Ym in code units
    INTEGER,  INTENT(out), OPTIONAL :: Error_Option

    REAL(DP) :: EnergyResponse(2), CornerEnergyResponse(2,2,2,2), RelativeResponse(2,2,2)
    REAL(DP) :: LocalDerivative(3), DerivativeValue, RatioResponse, CellFraction(3)
    INTEGER  :: ResponseError, LocalIndex, iComposition

    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P, V_P
    REAL(DP) :: Ye_over_Yp, Ym_over_Yp
    REAL(DP) :: D_Cube, T_cube, Ye_Cube, Ym_Cube
    REAL(DP) :: Vtot(2,2,2), P_lp, E_lp, S_lp

    INTEGER  :: iD, iT, iYp, iL_D, iL_Y, iL_T
    INTEGER  :: SizeDs, SizeTs, SizeYps

#ifdef MICROPHYSICS_WEAKLIB

    IF( PRESENT(Error_Option) ) Error_Option = 0
    Derivatives = Zero

    D_P  = D / UnitD
    T_P  = T / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    IF ( D_P < Eos_MinD ) THEN
      E = Zero
      RETURN
    ENDIF

    Ye_over_Yp = Ye_P / Yp_P
    Ym_over_Yp = Ym_P / Yp_P

    SizeDs  = SIZE( EOS_D_T  )
    SizeTs  = SIZE( EOS_T_T  )
    SizeYps = SIZE( EOS_Yp_T )

    iD  = Index1D_Log( D_P , EOS_D_T  )
    iT  = Index1D_Log( T_P , EOS_T_T  )
    iYp = Index1D_Lin( Yp_P, EOS_Yp_T )

    iD  = MIN( MAX( 1, iD ) , SizeDs - 1  )
    iT  = MIN( MAX( 1, iT ) , SizeTs - 1  )
    iYp = MIN( MAX( 1, iYp ), SizeYps - 1 )

    DO iL_T = 1, 2
      DO iL_D = 1, 2
        DO iL_Y = 1, 2

          T_Cube  = EOS_T_T (iT +iL_T-1)
          D_Cube  = EOS_D_T (iD +iL_D-1)
          Ye_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ye_over_Yp
          Ym_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ym_over_Yp

          CALL GetPhotonLeptonGasEOS( &
            D_Cube, T_Cube, Ye_Cube, Ym_Cube, EOS_HelmTableElectrons, EOS_HelmTableMuons, &
            P_lp, E_lp, S_lp, EnergyResponse, ResponseError )
          IF( ResponseError /= 0 )THEN
            E = Zero
            IF( PRESENT(Error_Option) ) Error_Option = ResponseError
            RETURN
          END IF
          Vtot(iL_D,iL_T,iL_Y) = 10.0**EOS_E_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + E_lp
          ! At fixed Yp corner, differentiate the composition ratios.
          RatioResponse = ( EOS_Yp_T(iYp+iL_Y-1) / Yp_P ) * ( EnergyResponse(1) - EnergyResponse(2) )
          CornerEnergyResponse(iL_D,iL_T,iL_Y,1) =  Ym_over_Yp * RatioResponse
          CornerEnergyResponse(iL_D,iL_T,iL_Y,2) = -Ye_over_Yp * RatioResponse

        END DO
      END DO
    END DO

    CALL LogInterpolateSingleVariable_3D_Custom_Point &
           ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
           EOS_OS_E, LOG10(Vtot), V_P )

    E = V_P * UnitE

    ! Reuse the existing WeakLib log-interpolant derivative and linear
    ! interpolator. Never feed unlogged corner energies to a log routine.
    CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
      ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
        EOS_OS_E, LOG10(Vtot), DerivativeValue, LocalDerivative )
    CALL GetIndexAndDelta_Log( D_P,  EOS_D_T (iD :iD +1), LocalIndex, CellFraction(1) )
    CALL GetIndexAndDelta_Log( T_P,  EOS_T_T (iT :iT +1), LocalIndex, CellFraction(2) )
    CALL GetIndexAndDelta_Lin( Yp_P, EOS_Yp_T(iYp:iYp+1), LocalIndex, CellFraction(3) )
    Derivatives(1) = LocalDerivative(1) * UnitE / UnitD
    Derivatives(2) = LocalDerivative(2) * UnitE / UnitT
    DO iComposition = 1, 2
      RelativeResponse = CornerEnergyResponse(:,:,:,iComposition) / Vtot
      RatioResponse = TriLinear( RelativeResponse(1,1,1), RelativeResponse(2,1,1), &
        RelativeResponse(1,2,1), RelativeResponse(2,2,1), RelativeResponse(1,1,2), RelativeResponse(2,1,2), &
        RelativeResponse(1,2,2), RelativeResponse(2,2,2), CellFraction(1), CellFraction(2), CellFraction(3) )
      Derivatives(iComposition+2) = ( LocalDerivative(3) + ( V_P + EOS_OS_E ) * RatioResponse ) * UnitE / UnitY
    END DO

#else

    E = Zero
    Derivatives = Zero

#endif

  END SUBROUTINE ComputeSpecificInternalEnergyAndDerivatives_TABLE_Scalar

  SUBROUTINE ComputeDependentVariableTotal_TABLE_Vector &
    ( D, T, Ye, Ym, V, V_T, OS_V, Units_V, &
    ReturnP, ReturnE, ReturnS )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: V(1:)
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V
    INTEGER,  INTENT(in)  :: ReturnP, ReturnE, ReturnS

    INTEGER  :: iP, nP
    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P, V_P
    REAL(DP) :: Ye_over_Yp, Ym_over_Yp
    REAL(DP) :: D_Cube, T_cube, Ye_Cube, Ym_Cube
    REAL(DP) :: P_LP, E_LP, S_LP, Vtot(2,2,2)

    INTEGER  :: i, iD, iT, iYp, iL_D, iL_Y, iL_T
    INTEGER  :: SizeDs, SizeTs, SizeYps

    nP = SIZE( D )

#ifdef MICROPHYSICS_WEAKLIB

    SizeDs  = SIZE( EOS_D_T )
    SizeTs  = SIZE( EOS_T_T )
    SizeYps = SIZE( EOS_Yp_T )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, V_P, iD, iT, iYp, iL_D, iL_T, iL_Y, &
    !$OMP Ye_over_Yp, Ym_over_Yp, D_Cube, T_cube, Ye_Cube, Ym_Cube, &
    !$OMP P_LP, E_LP, S_LP, Vtot ) &
    !$OMP MAP( to: D, T, Ye, Ym, EOS_D_T, EOS_T_T, EOS_Yp_T, OS_V, V_T ) &
    !$OMP MAP( from: V )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, V_P, iD, iT, iYp, iL_D, iL_T, iL_Y, &
    !$ACC Ye_over_Yp, Ym_over_Yp, D_Cube, T_cube, Ye_Cube, Ym_Cube, &
    !$ACC P_LP, E_LP, S_LP, Vtot ) &
    !$ACC COPYIN( D, T, Ye, Ym, EOS_D_T, EOS_T_T, EOS_Yp_T, OS_V, V_T ) &
    !$ACC COPYOUT( V )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, V_P, iD, iT, iYp, &
    !$OMP Ye_over_Yp, Ym_over_Yp, D_Cube, T_cube, Ye_Cube, Ym_Cube, &
    !$OMP P_LP, E_LP, S_LP, Vtot )
#endif
    DO iP = 1, nP

      D_P  = D(iP)  / UnitD
      T_P  = T(iP)  / UnitT
      Ye_P = Ye(iP) / UnitY
      Ym_P = Ym(iP) / UnitY
      Yp_P = Ye_P + Ym_P
      IF ( D_P < Eos_MinD ) THEN
        V(iP) = Zero
        CYCLE
      ENDIF

      Ye_over_Yp = Ye_P / Yp_P
      Ym_over_Yp = Ym_P / Yp_P

      ! Now bracket the points
      iD  = Index1D_Log( D_P,  EOS_D_T  )
      iT  = Index1D_Log( T_P,  EOS_T_T  )
      iYp = Index1D_Lin( Yp_P, EOS_Yp_T )

      iD  = MIN( MAX( 1, iD  ), SizeDs  - 1 )
      iT  = MIN( MAX( 1, iT  ), SizeTs  - 1 )
      iYp = MIN( MAX( 1, iYp ), SizeYps - 1 )

      ! now calculate muon and electron contribution on that specific point
      DO iL_T=1,2
        DO iL_D=1,2
          DO iL_Y=1,2

            T_Cube  = EOS_T_T (iT +iL_T-1)
            D_Cube  = EOS_D_T (iD +iL_D-1)
            Ye_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ye_over_Yp
            Ym_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ym_over_Yp

            CALL GetPhotonLeptonGasEOS( &
              D_Cube, T_Cube, Ye_Cube, Ym_Cube, &
              EOS_HelmTableElectrons, EOS_HelmTableMuons, &
              P_LP, E_LP, S_LP )

            IF ( ReturnP == 1 ) THEN
              Vtot(iL_D,iL_T,iL_Y) = V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + P_LP
            ELSE IF ( ReturnE == 1 ) THEN
              Vtot(iL_D,iL_T,iL_Y) = 10.0_DP**V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + E_LP
            ELSE
              Vtot(iL_D,iL_T,iL_Y) = 10.0_DP**V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + S_LP
            END IF

          END DO
        END DO
      END DO

      CALL LogInterpolateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
             OS_V, LOG10(Vtot), V_P )

      V(iP) = V_P * Units_V

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: V )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( V )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      V(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeDependentVariableTotal_TABLE_Vector

  SUBROUTINE ComputeTotalPES_TABLE_Scalar &
    ( D, T, Ye, Ym, P, E, S, Gm_Option, Cs_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: P, E, S
    REAL(DP), INTENT(out), OPTIONAL :: Gm_Option, Cs_Option

    REAL(DP) :: E_P, P_P, S_P, Gm_P, Cs_P

#ifdef MICROPHYSICS_WEAKLIB

    IF( D / UnitD < Eos_MinD )THEN
      P = Zero
      E = Zero
      S = Zero
      IF( PRESENT(Gm_Option) ) Gm_Option = Zero
      IF( PRESENT(Cs_Option) ) Cs_Option = Zero
      RETURN
    END IF

    CALL ComputeTotalEPS_CS &
           ( D / UnitD, T / UnitT, Ye / UnitY, Ym / UnitY, &
             EOS_D_T, EOS_T_T, EOS_Yp_T, EOS_E_T, EOS_P_T, EOS_S_T, EOS_OS_E, EOS_OS_P, EOS_OS_S, &
             EOS_HelmTableElectrons, EOS_HelmTableMuons, E_P, P_P, S_P, &
             Gamma_Option = Gm_P, Cs_Option = Cs_P )
    IF( PRESENT(Gm_Option) ) Gm_Option = Gm_P * UnitGm
    IF( PRESENT(Cs_Option) ) Cs_Option = Cs_P * Centimeter / Second

    P = P_P * UnitP
    E = E_P * UnitE
    S = S_P * UnitS

#else

    P = Zero
    E = Zero
    S = Zero
    IF( PRESENT(Gm_Option) ) Gm_Option = Zero
    IF( PRESENT(Cs_Option) ) Cs_Option = Zero

#endif

  END SUBROUTINE ComputeTotalPES_TABLE_Scalar


  SUBROUTINE ComputeTotalPES_TABLE_Vector &
    ( D, T, Ye, Ym, P, E, S )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: E(1:), P(1:), S(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, T, Ye, Ym ) MAP( from: P, E, S )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, T, Ye, Ym ) COPYOUT( P, E, S )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      CALL ComputeTotalPES_TABLE_Scalar &
             ( D(iP), T(iP), Ye(iP), Ym(iP), P(iP), E(iP), S(iP) )
    END DO

  END SUBROUTINE ComputeTotalPES_TABLE_Vector

  SUBROUTINE ComputeDependentVariableAndDerivativesTotal_TABLE_Scalar &
    ( D, T, Ye, Ym, V, dVdD, dVdT, dVdYe, dVdYm, V_T, OS_V, Units_V, &
    ReturnP, ReturnE, ReturnS)

  ! CHECK THIS I THINK IT'S WRONG BUT IT'S NOT REALLY USED

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: V, dVdD, dVdT, dVdYe, dVdYm
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V
    INTEGER , INTENT(in)  :: ReturnP, ReturnE, ReturnS

    REAL(DP) :: EnergyGradient(4)
    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P, V_P, dV_P(3), dVbary_P(3)
    REAL(DP) :: Ye_over_Yp, Ym_over_Yp
    REAL(DP) :: D_Cube, T_cube, Ye_Cube, Ym_Cube
    REAL(DP) :: Vtot(2,2,2), P_lp, E_lp, S_lp

    INTEGER  :: i, iD, iT, iYp, iL_D, iL_Y, iL_T
    INTEGER  :: SizeDs, SizeTs, SizeYps
    REAL(DP) :: dD, dT
    REAL(DP) :: aD, aT
    REAL(DP) :: dVdrhoym, dVdummy, Vdummy, LocalOffset

    TYPE(PhotonGasType) :: PhotonGasState
    TYPE(LeptonGasType) :: ElectronGasState
    TYPE(LeptonGasType) :: MuonGasState

#ifdef MICROPHYSICS_WEAKLIB

    IF( ReturnE == 1 )THEN
      CALL ComputeSpecificInternalEnergyAndDerivatives_TABLE_Scalar &
        ( D, T, Ye, Ym, V, EnergyGradient )
      dVdD = EnergyGradient(1); dVdT = EnergyGradient(2)
      dVdYe = EnergyGradient(3); dVdYm = EnergyGradient(4)
      RETURN
    END IF
    D_P = D / UnitD
    T_P = T / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    IF ( D_P < Eos_MinD ) THEN
      V     = Zero
      dVdD  = Zero
      dVdT  = Zero
      dVdYe = Zero
      dVdYm = Zero
      RETURN
    ENDIF

    Ye_over_Yp = Ye_P/(Ye_P + Ym_P)
    Ym_over_Yp = Ym_P/(Ye_P + Ym_P)

    ! Now bracket the points
    SizeDs = SIZE( EOS_D_T )
    SizeTs = SIZE( EOS_T_T )
    SizeYps = SIZE( EOS_Yp_T )

    iD = Index1D_Log( D_P, EOS_D_T )
    iT = Index1D_Log( T_P, EOS_T_T )
    iYp = Index1D_Lin( Yp_P, EOS_Yp_T )

    iD = MIN( MAX( 1, iD ), SizeDs - 1 )
    iT = MIN( MAX( 1, iT ), SizeTs - 1 )
    iYp = MIN( MAX( 1, iYp ), SizeYps - 1 )

    ! now calculate muon and electron contribution on that specific point
    DO iL_T=1,2
      DO iL_D=1,2
        DO iL_Y=1,2

          T_Cube  = EOS_T_T (iT +iL_T-1)
          D_Cube  = EOS_D_T (iD +iL_D-1)
          Ye_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ye_over_Yp
          Ym_Cube = EOS_Yp_T(iYp+iL_Y-1) * Ym_over_Yp

          CALL GetPhotonLeptonGasEOS( &
            D_Cube, T_Cube, Ye_Cube, Ym_Cube, &
            EOS_HelmTableElectrons, EOS_HelmTableMuons, &
            P_lp, E_lp, S_lp )

          IF ( ReturnP .EQ. 1 ) THEN
            Vtot(iL_D,iL_T,iL_Y) = V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + P_lp
          ELSE
            Vtot(iL_D,iL_T,iL_Y) = 10.0**V_T(iD+iL_D-1,iT+iL_T-1,iYp+iL_Y-1) + S_lp
          END IF

        END DO
      END DO
    END DO

    ! Evaluate electron and muon lepton states once at (D_P, T_P, Ye_P, Ym_P)
    ! for composition derivatives across the ReturnP / ReturnS branches.
    ElectronGasState % t   = T_P
    ElectronGasState % rho = D_P
    ElectronGasState % yL  = Ye_P
    CALL LeptonGasEOS( EOS_HelmTableElectrons, ElectronGasState )

    MuonGasState % t   = T_P
    MuonGasState % rho = D_P
    MuonGasState % yL  = Ym_P
    CALL LeptonGasEOS( EOS_HelmTableMuons, MuonGasState )

    ! Now you have to calculate dVbarydYp, and if you have pressure, you
    ! have to handle the offset accordingly
    IF (ReturnP .EQ. 1) THEN
      LocalOffset = MINVAL(V_T(iD:iD+1,iT:iT+1,iYp:iYp+1))
      IF (LocalOffset .lt. 0.0_dp) THEN
          LocalOffset = -1.1d0*LocalOffset
      ELSE
          LocalOffset = 0.0_dp
      ENDIF

      ! V_P is a dummy variable below
      CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
             LocalOffset, LOG10(V_T(iD:iD+1,iT:iT+1,iYp:iYp+1) + LocalOffset), V_P, dVbary_P )

      ! V_P is a dummy variable below
      CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
             EOS_OS_P, LOG10(Vtot), V_P, dV_P )

      ! dVdYe = d(Vbary + Vele + Vphot + Vmu)/dYe = dVbary/dYp + dVele/dYe
      dVdYe = dVbary_P(3) + D_P/Ye_P * ElectronGasState % dpdr  ! make sure the derivative is wr2 ye, not rhoye
      dVdYm = dVbary_P(3) + D_P/Ym_P * MuonGasState % dpdr  ! make sure the derivative is wr2 ym, not rhoym

    ELSE

      ! V_P is a dummy variable below
      CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
             OS_V, V_T(iD:iD+1,iT:iT+1,iYp:iYp+1), V_P, dVbary_P )

      ! V_P is a dummy variable below
      CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
             OS_V, LOG10(Vtot), V_P, dV_P )

      dVdYe = dVbary_P(3) + D_P/Ye_P * ElectronGasState % dsdr
      dVdYm = dVbary_P(3) + D_P/Ym_P * MuonGasState % dsdr

    END IF

    CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
       ( D_P, T_P, Yp_P, EOS_D_T(iD:iD+1), EOS_T_T(iT:iT+1), EOS_Yp_T(iYp:iYp+1), &
       OS_V, Vtot, V_P, dV_P )

    V = V_P * Units_V

    dVdD = dV_P(1) * Units_V / UnitD
    dVdT = dV_P(2) * Units_V / UnitT

#else

    V     = Zero
    dVdD  = Zero
    dVdT  = Zero
    dVdYe = Zero
    dVdYm = Zero

#endif

  END SUBROUTINE ComputeDependentVariableAndDerivativesTotal_TABLE_Scalar


  SUBROUTINE ComputeDependentVariableAndDerivativesTotal_TABLE_Vector &
    ( D, T, Ye, Ym, V, dVdD, dVdT, dVdYe, dVdYm, V_T, OS_V, Units_V, &
    ReturnP, ReturnE, ReturnS )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: V(1:), dVdD(1:), dVdT(1:), dVdYe(1:), dVdYm(1:)
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V
    INTEGER , INTENT(in)  :: ReturnP, ReturnE, ReturnS

    INTEGER :: iP, nP

    nP = SIZE( D )

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, T, Ye, Ym, OS_V, V_T ) &
    !$OMP MAP( from: V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, T, Ye, Ym, OS_V, V_T ) &
    !$ACC COPYOUT( V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP

      CALL ComputeDependentVariableAndDerivativesTotal_TABLE_Scalar &
          ( D(iP), T(iP), Ye(iP), Ym(iP), V(iP), dVdD(iP), dVdT(iP), &
            dVdYe(iP), dVdYm(iP), V_T, OS_V, Units_V, ReturnP, ReturnE, ReturnS )

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      V   (iP) = Zero
      dVdD(iP) = Zero
      dVdT(iP) = Zero
      dVdYe(iP) = Zero
      dVdYm(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeDependentVariableAndDerivativesTotal_TABLE_Vector

  SUBROUTINE ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
    ( D, T, Ye, Ym, V, dVdD, dVdT, dVdYe, dVdYm, V_T, OS_V, Units_V )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: V, dVdD, dVdT, dVdYe, dVdYm
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P, V_P, dV_P(3)

    INTEGER  :: i, iD, iT, iYp, iL_D, iL_Y, iL_T

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    T_P = T / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    IF ( D_P >= Eos_MinD ) THEN

      CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
            ( D_P, T_P, Yp_P, EOS_D_T, EOS_T_T, EOS_Yp_T, OS_V, V_T, V_P, dV_P )

      V = V_P * Units_V

      dVdD = dV_P(1) * Units_V / UnitD
      dVdT = dV_P(2) * Units_V / UnitT
      dVdYe = dV_P(3) * Units_V / UnitY
      dVdYm = dV_P(3) * Units_V / UnitY

    ELSE

      V    = Zero
      dVdD = Zero
      dVdT = Zero
      dVdYe = Zero
      dVdYm = Zero

    ENDIF

#else

    V    = Zero
    dVdD = Zero
    dVdT = Zero
    dVdYe = Zero
    dVdYm = Zero

#endif

  END SUBROUTINE ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar


  SUBROUTINE ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector &
    ( D, T, Ye, Ym, V, dVdD, dVdT, dVdYe, dVdYm, V_T, OS_V, Units_V )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: V(1:), dVdD(1:), dVdT(1:), dVdYe(1:), dVdYm(1:)
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    INTEGER :: iP, nP

    nP = SIZE( D )

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, T, Ye, Ym, OS_V, V_T ) &
    !$OMP MAP( from: V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, T, Ye, Ym, OS_V, V_T ) &
    !$ACC COPYOUT( V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP

      CALL ComputeDependentVariableAndDerivativesBaryons_TABLE_Scalar &
             ( D(iP), T(iP), Ye(iP), Ym(iP), V(iP), dVdD(iP), dVdT(iP), dVdYe(iP), &
               dVdYm(iP), V_T, OS_V, Units_V )

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( V, dVdD, dVdT, dVdYe, dVdYm )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      V   (iP) = Zero
      dVdD(iP) = Zero
      dVdT(iP) = Zero
      dVdYe(iP) = Zero
      dVdYm(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeDependentVariableAndDerivativesBaryons_TABLE_Vector


  SUBROUTINE AbortEquationOfState( Message )

    CHARACTER(LEN=*), INTENT(in) :: Message

    INTEGER :: ErrorCode

    WRITE(ERROR_UNIT,'(A)') '[EquationOfStateModule_TABLE] ERROR: ' // TRIM( Message )
    FLUSH(ERROR_UNIT)
    CALL MPI_ABORT( MPI_COMM_WORLD, -1, ErrorCode )

  END SUBROUTINE AbortEquationOfState

END MODULE EquationOfStateModule_TABLE
