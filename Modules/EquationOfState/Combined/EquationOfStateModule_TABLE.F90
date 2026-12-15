#ifdef THORNADO_DEBUG
#define THORNADO_DEBUG_EOS
#endif

MODULE EquationOfStateModule_TABLE

#ifdef MICROPHYSICS_WEAKLIB

  ! --- weaklib modules --------------------------

  USE wlIOModuleHDF, ONLY: &
    InitializeHDF, &
    FinalizeHDF
  USE wlEOSIOModuleHDF, ONLY: &
    ReadEquationOfStateTableHDF
  USE wlEquationOfStateTableModule, ONLY: &
    EquationOfStateTableType
  USE wlEOSInversionModule, ONLY: &
    InitializeEOSInversion, &
    ComputeTemperatureWith_DEY_Single_Guess_Error, &
    ComputeTemperatureWith_DEY_Single_Guess_NoError, &
    ComputeTemperatureWith_DEY_Single_NoGuess_Error, &
    ComputeTemperatureWith_DEY_Single_NoGuess_NoError, &
    ComputeTemperatureWith_DPY_Single_NoGuess_Error, &
    DescribeEOSInversionError
  USE wlInterpolationModule, ONLY: &
    LogInterpolateSingleVariable_3D_Custom_Point, &
    LogInterpolateDifferentiateSingleVariable_3D_Custom_Point

  ! ----------------------------------------------

#endif

  USE, INTRINSIC :: ISO_C_BINDING
  USE KindModule, ONLY: &
    DP, Zero, One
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

  CHARACTER(256) :: &
    EquationOfStateTableName
  INTEGER :: &
    iD_T, iT_T, iY_T, &
    iP_T, iS_T, iE_T, iMe_T, iMp_T, iMn_T, &
    iXp_T, iXn_T, iXa_T, iXh_T, iAh_T, iGm_T
  REAL(DP) :: &
    UnitD, UnitT, UnitY, &
    UnitP, UnitS, UnitE, UnitMe, UnitMp, UnitMn, &
    UnitXp, UnitXn, UnitXa, UnitXh, UnitAh, UnitGm
  REAL(DP), PUBLIC :: &
    OS_P, OS_S, OS_E, OS_Me, OS_Mp, OS_Mn, &
    OS_Xp, OS_Xn, OS_Xa, OS_Xh, OS_Ah, OS_Gm
  REAL(DP), PARAMETER :: &
    BaryonMass = AtomicMassUnit
  REAL(DP) :: minvar, OS_loc
  REAL(DP), DIMENSION(:), ALLOCATABLE :: &
    D_T, T_T, Yp_T
  REAL(DP), DIMENSION(:,:,:), ALLOCATABLE :: &
    P_T, S_T, E_T, Me_T, Mp_T, Mn_T, &
    Xp_T, Xn_T, Xa_T, Xh_T, Ah_T, Gm_T
#ifdef MICROPHYSICS_WEAKLIB
  LOGICAL :: UsingExternalEOS
  TYPE(EquationOfStateTableType), POINTER :: EOS
#endif
  REAL(DP), PUBLIC :: Eos_MinD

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

  ! These have been added to match the split table structure.
  ! They are "dummy" subroutines, since the old weaklib tables
  ! do not include effective masses and nuclear potentials. So
  ! The effective masses are the bare n and p masses, and potentials are zero
  PUBLIC :: ComputeProtonEffectiveMass_TABLE
  PUBLIC :: ComputeNeutronEffectiveMass_TABLE
  PUBLIC :: ComputeProtonSelfEnergy_TABLE
  PUBLIC :: ComputeNeutronSelfEnergy_TABLE

  REAL(DP), PUBLIC :: Min_D, Min_T, Min_Y
  REAL(DP), PUBLIC :: Max_D, Max_T, Max_Y

  REAL(DP), PARAMETER :: neutron_mass = 939.56542052d0
  REAL(DP), PARAMETER :: proton_mass = 938.2720813d0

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
  END INTERFACE ComputeElectronChemicalPotential_TABLE

  INTERFACE ComputeMuonChemicalPotential_TABLE
    MODULE PROCEDURE ComputeMuonChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeMuonChemicalPotential_TABLE_Vector
  END INTERFACE ComputeMuonChemicalPotential_TABLE

  INTERFACE ComputeMuonFractionFromDegeneracy_TABLE
    MODULE PROCEDURE ComputeMuonFractionFromDegeneracy_TABLE_Scalar
    MODULE PROCEDURE ComputeMuonFractionFromDegeneracy_TABLE_Vector
  END INTERFACE ComputeMuonFractionFromDegeneracy_TABLE

  INTERFACE ComputeProtonChemicalPotential_TABLE
    MODULE PROCEDURE ComputeProtonChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeProtonChemicalPotential_TABLE_Vector
  END INTERFACE ComputeProtonChemicalPotential_TABLE

  INTERFACE ComputeNeutronChemicalPotential_TABLE
    MODULE PROCEDURE ComputeNeutronChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeNeutronChemicalPotential_TABLE_Vector
  END INTERFACE ComputeNeutronChemicalPotential_TABLE

  INTERFACE ComputeProtonMassFraction_TABLE
    MODULE PROCEDURE ComputeProtonMassFraction_TABLE_Scalar
    MODULE PROCEDURE ComputeProtonMassFraction_TABLE_Vector
  END INTERFACE ComputeProtonMassFraction_TABLE

  INTERFACE ComputeNeutronMassFraction_TABLE
    MODULE PROCEDURE ComputeNeutronMassFraction_TABLE_Scalar
    MODULE PROCEDURE ComputeNeutronMassFraction_TABLE_Vector
  END INTERFACE ComputeNeutronMassFraction_TABLE

  INTERFACE ComputeHeavyMassFraction_TABLE
    MODULE PROCEDURE ComputeHeavyMassFraction_TABLE_Scalar
    MODULE PROCEDURE ComputeHeavyMassFraction_TABLE_Vector
  END INTERFACE ComputeHeavyMassFraction_TABLE

  INTERFACE ComputeHeavyMassNumber_TABLE
    MODULE PROCEDURE ComputeHeavyMassNumber_TABLE_Scalar
    MODULE PROCEDURE ComputeHeavyMassNumber_TABLE_Vector
  END INTERFACE ComputeHeavyMassNumber_TABLE

  INTERFACE ComputeElectronNeutrinoChemicalPotential_TABLE
    MODULE PROCEDURE ComputeElectronNeutrinoChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeElectronNeutrinoChemicalPotential_TABLE_Vector
  END INTERFACE ComputeElectronNeutrinoChemicalPotential_TABLE

  INTERFACE ComputeMuonNeutrinoChemicalPotential_TABLE
    MODULE PROCEDURE ComputeMuonNeutrinoChemicalPotential_TABLE_Scalar
    MODULE PROCEDURE ComputeMuonNeutrinoChemicalPotential_TABLE_Vector
  END INTERFACE ComputeMuonNeutrinoChemicalPotential_TABLE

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

  INTERFACE ComputeDependentVariable_TABLE
    MODULE PROCEDURE ComputeDependentVariable_TABLE_Scalar
    MODULE PROCEDURE ComputeDependentVariable_TABLE_Vector
  END INTERFACE ComputeDependentVariable_TABLE

  INTERFACE ComputeDependentVariableAndDerivatives_TABLE
    MODULE PROCEDURE ComputeDependentVariableAndDerivatives_TABLE_Scalar
    MODULE PROCEDURE ComputeDependentVariableAndDerivatives_TABLE_Vector
  END INTERFACE ComputeDependentVariableAndDerivatives_TABLE

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET &
    !$OMP ( D_T, T_T, Yp_T, &
    !$OMP   UnitD, UnitT, UnitY, UnitP, UnitS, UnitE, UnitMe, UnitMp, UnitMn, &
    !$OMP   UnitXp, UnitXn, UnitXa, UnitXh, UnitAh, UnitGm, &
    !$OMP   OS_P, OS_S, OS_E, OS_Me, OS_Mp, OS_Mn, OS_Xp, OS_Xn, &
    !$OMP   OS_Xa, OS_Xh, OS_Ah, OS_Gm, &
    !$OMP   P_T, S_T, E_T, Me_T, Mp_T, Mn_T, Xp_T, Xn_T, &
    !$OMP   Xa_T, Xh_T, Ah_T, Gm_T, &
    !$OMP   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
#elif defined(THORNADO_OACC)
    !$ACC DECLARE CREATE &
    !$ACC ( D_T, T_T, Yp_T, &
    !$ACC   UnitD, UnitT, UnitY, UnitP, UnitS, UnitE, UnitMe, UnitMp, UnitMn, &
    !$ACC   UnitXp, UnitXn, UnitXa, UnitXh, UnitAh, UnitGm, &
    !$ACC   OS_P, OS_S, OS_E, OS_Me, OS_Mp, OS_Mn, OS_Xp, OS_Xn, &
    !$ACC   OS_Xa, OS_Xh, OS_Ah, OS_Gm, &
    !$ACC   P_T, S_T, E_T, Me_T, Mp_T, Mn_T, Xp_T, Xn_T, &
    !$ACC   Xa_T, Xh_T, Ah_T, Gm_T, &
    !$ACC   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
#endif

CONTAINS


  SUBROUTINE InitializeEquationOfState_TABLE &
    ( EquationOfStateTableName_Option, UseChemicalPotentialShift_Option, &
      Eos_MinD_Option, Verbose_Option, External_EOS )

    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: EquationOfStateTableName_Option
    LOGICAL,          INTENT(in), OPTIONAL :: UseChemicalPotentialShift_Option
    REAL(DP),         INTENT(in), OPTIONAL :: Eos_MinD_Option
    LOGICAL,          INTENT(in), OPTIONAL :: Verbose_Option
#ifdef MICROPHYSICS_WEAKLIB
    TYPE(EquationOfStateTableType), POINTER, &
                      INTENT(in), OPTIONAL :: External_EOS
#else
    INTEGER,          INTENT(in), OPTIONAL :: External_EOS
#endif
    
    REAL(DP), DIMENSION(:,:,:), ALLOCATABLE :: Ps, Ss, Es
    LOGICAL :: UseChemicalPotentialShift, Verbose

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

       CALL ReadEquationOfStateTableHDF &
            ( EOS, TRIM( EquationOfStateTableName ) )

       CALL FinalizeHDF( )

    ELSE

       EOS => External_EOS
       UsingExternalEOS = .TRUE.

    END IF

    ! --- Thermodynamic State Indices ---

    iD_T = EOS % TS % Indices % iRho
    iT_T = EOS % TS % Indices % iT
    iY_T = EOS % TS % Indices % iYe

    ! --- Units ---

    UnitD = Gram / Centimeter**3
    UnitT = Kelvin
    UnitY = One

    UnitP  = Dyne / Centimeter**2
    UnitS  = BoltzmannConstant
    UnitE  = Erg / Gram
    UnitMe = MeV
    UnitMp = MeV
    UnitMn = MeV
    UnitXp = One
    UnitXn = One
    UnitXa = One
    UnitXh = One
    UnitAh = One
    UnitGm = One

    ! --- Thermodynamic States ---

    ALLOCATE( D_T(EOS % TS % nPoints(iD_T)) )
    D_T = EOS % TS % States(iD_T) % Values

    Min_D = MINVAL( D_T ) * Gram / Centimeter**3
    Max_D = MAXVAL( D_T ) * Gram / Centimeter**3

    ALLOCATE( T_T(EOS % TS % nPoints(iT_T)) )
    T_T = EOS % TS % States(iT_T) % Values

    Min_T = MINVAL( T_T ) * Kelvin
    Max_T = MAXVAL( T_T ) * Kelvin

    ALLOCATE( Yp_T(EOS % TS % nPoints(iY_T)) )
    Yp_T = EOS % TS % States(iY_T) % Values

    Min_Y = MINVAL( Yp_T )
    Max_Y = MAXVAL( Yp_T )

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

    ! --- Dependent Variables Offsets ---

    OS_P  = EOS % DV % Offsets(iP_T)
    OS_S  = EOS % DV % Offsets(iS_T)
    OS_E  = EOS % DV % Offsets(iE_T)
    OS_Me = EOS % DV % Offsets(iMe_T)
    OS_Mp = EOS % DV % Offsets(iMp_T)
    OS_Mn = EOS % DV % Offsets(iMn_T)
    OS_Xp = EOS % DV % Offsets(iXp_T)
    OS_Xn = EOS % DV % Offsets(iXn_T)
    OS_Xa = EOS % DV % Offsets(iXa_T)
    OS_Xh = EOS % DV % Offsets(iXh_T)
    OS_Ah = EOS % DV % Offsets(iAh_T)
    OS_Gm = EOS % DV % Offsets(iGm_T)

    ALLOCATE &
      ( P_T (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( S_T (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( E_T (1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Me_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Mp_T(1:EOS % DV % nPoints(1), &
             1:EOS % DV % nPoints(2), &
             1:EOS % DV % nPoints(3)) )
    ALLOCATE &
      ( Mn_T(1:EOS % DV % nPoints(1), &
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

    P_T  = EOS % DV % Variables(iP_T ) % Values
    S_T  = EOS % DV % Variables(iS_T ) % Values
    E_T  = EOS % DV % Variables(iE_T ) % Values
    Me_T = EOS % DV % Variables(iMe_T) % Values
    Mp_T = EOS % DV % Variables(iMp_T) % Values
    Mn_T = EOS % DV % Variables(iMn_T) % Values
    Xp_T = EOS % DV % Variables(iXp_T) % Values
    Xn_T = EOS % DV % Variables(iXn_T) % Values
    Xa_T = EOS % DV % Variables(iXa_T) % Values
    Xh_T = EOS % DV % Variables(iXh_T) % Values
    Ah_T = EOS % DV % Variables(iAh_T) % Values
    Gm_T = EOS % DV % Variables(iGm_T) % Values

    IF ( UseChemicalPotentialShift ) CALL ApplyChemicalPotentialShift_TABLE( Mp_T, Mn_T, OS_Mp, OS_Mn )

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
    Ps = 10.0d0**P_T - OS_P
    Ss = 10.0d0**S_T - OS_S
    Es = 10.0d0**E_T - OS_E
    CALL InitializeEOSInversion &
           ( D_T, T_T, Yp_T, &
             Es, Ps, Ss, &
             Verbose_Option = Verbose )
    DEALLOCATE( Ps, Ss, Es )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( always, to: D_T, T_T, Yp_T, &
    !$OMP   UnitD, UnitT, UnitY, UnitP, UnitE, UnitMe, UnitMp, UnitMn, &
    !$OMP   UnitXp, UnitXn, UnitXa, UnitXh, UnitAh, UnitGm, OS_P, OS_S, OS_E, OS_Me, &
    !$OMP   OS_Mp, OS_Mn, OS_Xp, OS_Xn, OS_Xa, OS_Xh, OS_Ah, OS_Gm, P_T, S_T, &
    !$OMP   E_T, Me_T, Mp_T, Mn_T, Xp_T, Xn_T, Xa_T, Xh_T, Ah_T, Gm_T, &
    !$OMP   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( D_T, T_T, Yp_T, &
    !$ACC   UnitD, UnitT, UnitY, UnitP, UnitE, UnitMe, UnitMp, UnitMn, &
    !$ACC   UnitXp, UnitXn, UnitXa, UnitXh, UnitAh, UnitGm, OS_P, OS_S, OS_E, OS_Me, &
    !$ACC   OS_Mp, OS_Mn, OS_Xp, OS_Xn, OS_Xa, OS_Xh, OS_Ah, OS_Gm, P_T, S_T, &
    !$ACC   E_T, Me_T, Mp_T, Mn_T, Xp_T, Xn_T, Xa_T, Xh_T, Ah_T, Gm_T, &
    !$ACC   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
#endif

#endif

  END SUBROUTINE InitializeEquationOfState_TABLE


  SUBROUTINE FinalizeEquationOfState_TABLE

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: D_T, T_T, Yp_T, &
    !$OMP   UnitD, UnitT, UnitY, UnitP, UnitE, UnitMe, UnitMp, UnitMn, &
    !$OMP   UnitXp, UnitXn, UnitXa, UnitXh, UnitGm, OS_P, OS_S, OS_E, OS_Me, &
    !$OMP   OS_Mp, OS_Mn, OS_Xp, OS_Xn, OS_Xa, OS_Xh, OS_Gm, P_T, S_T, &
    !$OMP   E_T, Me_T, Mp_T, Mn_T, Xp_T, Xn_T, Xa_T, Xh_T, Gm_T, &
    !$OMP   Min_D, Min_T, Min_Y, Max_D, Max_T, Max_Y, Eos_MinD )
#endif

    DEALLOCATE( D_T, T_T, Yp_T )

    DEALLOCATE( P_T  )
    DEALLOCATE( S_T  )
    DEALLOCATE( E_T  )
    DEALLOCATE( Me_T )
    DEALLOCATE( Mp_T )
    DEALLOCATE( Mn_T )
    DEALLOCATE( Xp_T )
    DEALLOCATE( Xn_T )
    DEALLOCATE( Xa_T )
    DEALLOCATE( Xh_T )
    DEALLOCATE( Ah_T )
    DEALLOCATE( Gm_T )

    IF ( .NOT. UsingExternalEOS ) THEN
       DEALLOCATE( EOS )
    END IF

#endif

  END SUBROUTINE FinalizeEquationOfState_TABLE


  SUBROUTINE ApplyChemicalPotentialShift_TABLE( Mp_T, Mn_T, OS_Mp, OS_Mn )

    !For SFHo tables from
    !https://code.ornl.gov/astro/weaklib-tables/-/tree/master/SFHo/LowRes
    !up until git commit hash a36240ed
    !the neutron and proton chemical potentials
    !are tabulated subtracting the neutron-proton-mass difference
    !in order to use the same conventions as used in Chimera
    !to account for this, and get detailed balance factors
    !correct, we add the mass difference back in and then
    !add the SFHo reference masses for the chemical potential
    !(mn for Mn, mp for Mp)
    !For this renomalisation to the original SFHo tables,
    !we need to recalculate the offsets first

    REAL(dp), INTENT(inout), DIMENSION(:,:,:) :: Mp_T, Mn_T
    REAL(dp), INTENT(inout) :: OS_Mp, OS_Mn

    REAL(DP), PARAMETER :: dmnp = 1.29333922d0
    REAL(DP) :: min_M, OS_M_new

    ! Apply the shift for proton chemical potential
    IF ( OS_Mp > 0.0d0 ) THEN
      min_M = -0.5d0 * OS_Mp
    ELSE
      min_M = MINVAL( 10.0d0**Mp_T )
    ENDIF
    OS_M_new = -2.0d0 * MIN( 0.0d0,  min_M + proton_mass + dmnp )
    Mp_T     = LOG10( 10.0d0**Mp_T - OS_Mp + proton_mass + dmnp + OS_M_new)
    OS_Mp    = OS_M_new

    ! Apply the shift for neutron chemical potential
    IF ( OS_Mn > 0.0d0 ) THEN
      min_M = -0.5d0 * OS_Mn
    ELSE
      min_M = MINVAL( 10.0d0**Mn_T )
    ENDIF
    OS_M_new = -2.0d0 * MIN( 0.0d0,  min_M + neutron_mass + dmnp )
    Mn_T     = LOG10( 10.0d0**Mn_T - OS_Mn + neutron_mass + dmnp + OS_M_new)
    OS_Mn    = OS_M_new

  END SUBROUTINE ApplyChemicalPotentialShift_TABLE


  SUBROUTINE ApplyEquationOfState_TABLE_Scalar &
    ( D, T, Ye, Ym, P, S, E, Me, Mm, Mp, Mn, Xp, Xn, Xa, Xh, Gm )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: P, S, E, Me, Mm, Mp, Mn, Xp, Xn, Xa, Xh, Gm
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ! --- Interpolate Pressure ----------------------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, P, P_T, OS_P, Units_V = UnitP )

    ! --- Interpolate Entropy Per Baryon ------------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, S, S_T, OS_S, Units_V = UnitS )

    ! --- Interpolate Specific Internal Energy ------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, E, E_T, OS_E, Units_V = UnitE )

    ! --- Interpolate Electron Chemical Potential ---------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Me, Me_T, OS_Me, Units_V = UnitMe )

    ! --- Interpolate Proton Chemical Potential -----------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Mp, Mp_T, OS_Mp, Units_V = UnitMp )

    ! --- Interpolate Neutron Chemical Potential ----------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Mn, Mn_T, OS_Mn, Units_V = UnitMn )

    ! --- Interpolate Proton Mass Fraction ----------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Xp, Xp_T, OS_Xp, Units_V = UnitXp )

    ! --- Interpolate Neutron Mass Fraction ---------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Xn, Xn_T, OS_Xn, Units_V = UnitXn )

    ! --- Interpolate Alpha Mass Fraction -----------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Xa, Xa_T, OS_Xa, Units_V = UnitXa )

    ! --- Interpolate Heavy Mass Fraction -----------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Xh, Xh_T, OS_Xh, Units_V = UnitXh )

    ! --- Gamma1 ------------------------------------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Gm, Gm_T, OS_Gm, Units_V = UnitGm )

  END SUBROUTINE ApplyEquationOfState_TABLE_Scalar


  SUBROUTINE ApplyEquationOfState_TABLE_Vector &
    ( D, T, Ye, Ym, P, S, E, Me, Mm, Mp, Mn, Xp, Xn, Xa, Xh, Gm )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: P(1:), S(1:), E(1:), Me(1:), Mm(1:), Mp(1:), Mn(1:)
    REAL(DP), INTENT(out) :: Xp(1:), Xn(1:), Xa(1:), Xh(1:), Gm(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ApplyEquationOfState_TABLE_Scalar &
             ( D (iP), T (iP), Ye(iP), Ym(iP), P (iP), S (iP), E (iP), Me(iP), &
               Mm(iP), Mp(iP), Mn(iP), Xp(iP), Xn(iP), Xa(iP), Xh(iP), Gm(iP) )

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

    REAL(DP) :: D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup, T_Guess

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / ( Gram / Centimeter**3 )
    E_P = E / ( Erg / Gram )
    Ye_P = Ye
    Ym_P = Ym
    Yp_P = Ye_P + Ym_P

    T_Guess = Guess / Kelvin

    Error = 0

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEY_Single_Guess_Error &
             ( D_P, E_P, Yp_P, D_T, T_T, Yp_T, E_T, OS_E, T_Lookup, T_Guess, &
               Error )
    ELSE
      T_Lookup = T_Guess
      Error = 0
    END IF
    T = T_Lookup * Kelvin

#endif

  END SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_E


  SUBROUTINE ComputeTemperatureFromEnergyIncrement_TABLE_Scalar_G_E &
    ( D, E_Base, dE, Ye, Ym, T, Guess, Error )

    ! Compatibility overload matching the split-EOS incremental inversion
    ! signature (D, E_Base, dE, Ye, Ym, T, Guess, Error).

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)            :: D, E_Base, dE, Ye, Ym
    REAL(DP), INTENT(out)           :: T
    REAL(DP), INTENT(in)            :: Guess
    INTEGER,  INTENT(out)           :: Error

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_G_E &
           ( D, E_Base + dE, Ye, Ym, T, Guess, Error )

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

    REAL(DP) :: D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup, T_Guess

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / ( Gram / Centimeter**3 )
    E_P = E / ( Erg / Gram )
    Ye_P = Ye
    Ym_P = Ym
    Yp_P = Ye_P + Ym_P

    T_Guess = Guess / Kelvin

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEY_Single_Guess_NoError &
             ( D_P, E_P, Yp_P, D_T, T_T, Yp_T, E_T, OS_E, T_Lookup, T_Guess )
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

    REAL(DP) :: D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / ( Gram / Centimeter**3 )
    E_P = E / ( Erg / Gram )
    Ye_P = Ye
    Ym_P = Ym
    Yp_P = Ye_P + Ym_P

    Error = 0

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEY_Single_NoGuess_Error &
             ( D_P, E_P, Yp_P, D_T, T_T, Yp_T, E_T, OS_E, T_Lookup, &
               Error )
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

    REAL(DP) :: D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / ( Gram / Centimeter**3 )
    E_P = E / ( Erg / Gram )
    Ye_P = Ye
    Ym_P = Ym
    Yp_P = Ye_P + Ym_P

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEY_Single_NoGuess_NoError &
             ( D_P, E_P, Yp_P, D_T, T_T, Yp_T, E_T, OS_E, T_Lookup )
    ELSE
      T_Lookup = Zero
    END IF

    T = T_Lookup * Kelvin

#endif

  END SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar_NG_NE


  SUBROUTINE ComputeTemperatureFromSpecificInternalEnergy_TABLE_Vector &
    ( D, E, Ye, Ym, T, Guess_Option, Error_Option, DisplayErrors_Option )

    REAL(DP), INTENT(in )           :: D(1:), E(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)           :: T(1:)
    REAL(DP), INTENT(in ), OPTIONAL :: Guess_Option(1:)
    INTEGER,  INTENT(out), OPTIONAL :: Error_Option(1:)
    LOGICAL,  INTENT(in ), OPTIONAL :: DisplayErrors_Option

    INTEGER, ALLOCATABLE :: Error(:)
    INTEGER  :: iP, nP
    REAL(DP) :: D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup, T_Guess
    LOGICAL  :: DisplayErrors

    nP = SIZE( D )

    ALLOCATE( Error(nP) )
    Error = 0
    DisplayErrors = .TRUE.
    IF( PRESENT(DisplayErrors_Option) ) &
      DisplayErrors = DisplayErrors_Option

#ifdef MICROPHYSICS_WEAKLIB

    IF( PRESENT( Guess_Option ) )THEN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup, T_Guess ) &
    !$OMP MAP( to: D, E, Ye, Ym, D_T, T_T, Yp_T, E_T, Guess_Option ) &
    !$OMP MAP( from: T, Error )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup, T_Guess ) &
    !$ACC COPYIN( D, E, Ye, Ym, D_T, T_T, Yp_T, E_T, Guess_Option ) &
    !$ACC COPYOUT( T, Error )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup, T_Guess )
#endif
      DO iP = 1, nP

        D_P = D(iP) / ( Gram / Centimeter**3 )
        E_P = E(iP) / ( Erg / Gram )
        Ye_P = Ye(iP)
        Ym_P = Ym(iP)
        Yp_P = Ye_P + Ym_P

        T_Guess = Guess_Option(iP) / Kelvin

        IF ( D_P >= Eos_MinD ) THEN
          CALL ComputeTemperatureWith_DEY_Single_Guess_Error &
                 ( D_P, E_P, Yp_P, D_T, T_T, Yp_T, E_T, OS_E, T_Lookup, T_Guess, &
                   Error(iP) )
        ELSE
          T_Lookup = T_Guess
          Error(iP) = 0
        END IF

        T(iP) = T_Lookup * Kelvin

      END DO

    ELSE

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup ) &
    !$OMP MAP( to: D, E, Ye, Ym, D_T, T_T, Yp_T, E_T ) &
    !$OMP MAP( from: T, Error )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup ) &
    !$ACC COPYIN( D, E, Ye, Ym, D_T, T_T, Yp_T, E_T ) &
    !$ACC COPYOUT( T, Error )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, E_P, Yp_P, Ye_P, Ym_P, T_Lookup )
#endif
      DO iP = 1, nP

        D_P = D(iP) / ( Gram / Centimeter**3 )
        E_P = E(iP) / ( Erg / Gram )
        Ye_P = Ye(iP)
        Ym_P = Ym(iP)
        Yp_P = Ye_P + Ym_P

        IF ( D_P >= Eos_MinD ) THEN
          CALL ComputeTemperatureWith_DEY_Single_NoGuess_Error &
                 ( D_P, E_P, Yp_P, D_T, T_T, Yp_T, E_T, OS_E, T_Lookup, &
                   Error(iP) )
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
            CALL DescribeEOSInversionError( Error(iP) )
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE FROM &
    !$OMP ( D(iP), E(iP), Ye(iP), Ym(iP) )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE HOST &
    !$ACC ( D(iP), E(iP), Ye(iP), Ym(iP) )
#endif
            D_P = D(iP) / ( Gram / Centimeter**3 )
            E_P = E(iP) / ( Erg / Gram )
            Ye_P = Ye(iP)
            Ym_P = Ym(iP)
            WRITE(*,*) &
              '[ComputeTemperatureFromSpecificInternalEnergy_TABLE_Vector] Error'
            WRITE(*,'(a,i5,4es23.15)') &
              '  iP, D, E, Ye, Ym : ', iP, D_P, E_P, Ye_P, Ym_P
          END IF
        END DO
      END IF
      IF( .NOT. PRESENT( Error_Option ) ) STOP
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

    REAL(DP) :: Em, T, Ye, Ym

    Em = Ev / D              ! --- Internal Energy per Mass
    Ye = Ne / D * BaryonMass ! --- Electron Fraction
    Ym = Nm / D * BaryonMass ! --- Muon Fraction

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL ComputePressure_TABLE_Scalar &
           ( D, T, Ye, Ym, P )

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

    REAL(DP) :: D_P, E_P, Yp_P, Ye_P, Ym_P, T_P, T

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D  / UnitD
    E_P = Em / UnitE
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DEY_Single_NoGuess_NoError &
             ( D_P, E_P, Yp_P, D_T, T_T, Yp_T, E_T, OS_E, T_P )

      T = T_P * UnitT

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp_P, P, P_T, OS_P, Units_V = UnitP )
    ELSE
      P = Zero
    END IF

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


  SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Scalar( D, Ev, Ne, Nm, Cs )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: Cs

    REAL(DP) :: P, T, Yp, Ye, Ym, Em, Gm

    Em = Ev / D
    Ye = Ne * ( BaryonMass / D )
    Ym = Nm * ( BaryonMass / D )
    Yp = Ye + Ym

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, P, P_T, OS_P, Units_V = Dyne / Centimeter**2 )

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Gm, Gm_T, OS_Gm, Units_V = 1.0_DP )

    Cs = SQRT( Gm * P / D )

  END SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Scalar


  SUBROUTINE ComputePressureAndSoundSpeedFromPrimitive_TABLE_Scalar &
    ( D, Ev, Ne, Nm, P, Cs )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: P, Cs

    REAL(DP) :: T, Yp, Ye, Ym, Em, Gm

    Em = Ev / D
    Ye = Ne * ( BaryonMass / D )
    Ym = Nm * ( BaryonMass / D )
    Yp = Ye + Ym

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, P, P_T, OS_P, Units_V = Dyne / Centimeter**2 )

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Gm, Gm_T, OS_Gm, Units_V = 1.0_DP )

    Cs = SQRT( Gm * P / D )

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


  SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Vector( D, Ev, Ne, Nm, Cs )

    REAL(DP), INTENT(in)  :: D(1:), Ev(1:), Ne(1:), Nm(1:)
    REAL(DP), INTENT(out) :: Cs(1:)

    INTEGER :: nP
    REAL(DP), DIMENSION(:), ALLOCATABLE :: P, T, Yp, Ye, Ym, Em, Gm
    
    nP = SIZE(D)
    ALLOCATE( P(nP), T(nP), Yp(nP), Ye(nP), Ym(nP), Em(nP), Gm(nP) )

    Em = Ev / D
    Ye = Ne * ( BaryonMass / D )
    Ym = Nm * ( BaryonMass / D )
    Yp = Ye + Ym

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Vector &
           ( D, Em, Ye, Ym, T )

    CALL ComputeDependentVariable_TABLE_Vector &
           ( D, T, Yp, P, P_T, OS_P, Units_V = Dyne / Centimeter**2 )

    CALL ComputeDependentVariable_TABLE_Vector &
           ( D, T, Yp, Gm, Gm_T, OS_Gm, Units_V = 1.0_DP )

    Cs = SQRT( Gm * P / D )

  END SUBROUTINE ComputeSoundSpeedFromPrimitive_TABLE_Vector


  SUBROUTINE ComputeTemperatureFromPressure_TABLE_Scalar( D, P, Ye, Ym, T )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, P, Ye, Ym
    REAL(DP), INTENT(out) :: T

    INTEGER  :: Error
    REAL(DP) :: D_P, P_P, Yp_P, Ye_P, Ym_P, T_P

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    P_P = P / UnitP
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    Error = 0

    IF ( D_P >= Eos_MinD ) THEN
      CALL ComputeTemperatureWith_DPY_Single_NoGuess_Error &
             ( D_P, P_P, Yp_P, D_T, T_T, Yp_T, P_T, OS_P, T_P, &
               Error )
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

    REAL(DP) :: Yp

    Yp = Ye + Ym

    ! --- Interpolate Specific Internal Energy ------------------------

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Em, E_T, OS_E, Units_V = UnitE )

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

    Em = Ev / D              ! --- Internal Energy per Mass
    Ye = Ne / D * BaryonMass ! --- Electron Fraction
    Ym = Nm / D * BaryonMass ! --- Muon Fraction

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

  END SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Scalar


  SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Vector &
    ( D, Ev, Ne, Nm, T, Em, Ye, Ym )

    REAL(DP), DIMENSION(1:), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), DIMENSION(1:), INTENT(out) :: T, Em, Ye, Ym

    INTEGER :: iP, nP, Error(SIZE(D))
    REAL(DP) :: D_P, E_P, Ye_P, Ym_P

#ifdef MICROPHYSICS_WEAKLIB

    nP = SIZE( D )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, Ev, Ne, Nm ) &
    !$OMP MAP( from: T, Em, Ye, Ym, Error )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, Ev, Ne, Nm ) &
    !$ACC COPYOUT( T, Em, Ye, Ym, Error )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP

      Em(iP) = Ev(iP) / D(iP)              ! --- Internal Energy per Mass
      Ye(iP) = Ne(iP) / D(iP) * BaryonMass ! --- Electron Fraction
      Ym(iP) = Nm(iP) / D(iP) * BaryonMass ! --- Muon Fraction

      CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
             ( D(iP), Em(iP), Ye(iP), Ym(iP), T(iP), Error(iP) )

    END DO

    IF ( ANY( Error > 0 ) ) THEN
      DO iP = 1, nP
        IF ( Error(iP) > 0 ) THEN
          CALL DescribeEOSInversionError( Error(iP) )
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE FROM &
    !$OMP ( D(iP), Em(iP), Ye(iP), Ym(iP) )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE HOST &
    !$ACC ( D(iP), Em(iP), Ye(iP), Ym(iP) )
#endif
          D_P = D(iP)  / ( Gram / Centimeter**3 )
          E_P = Em(iP) / ( Erg / Gram )
          Ye_P = Ye(iP)
          Ym_P = Ym(iP)
          WRITE(*,*)                 '[ComputeThermodynamicStates_Auxiliary_TABLE_Vector] Error'
          WRITE(*,'(a,i5,4es23.15)') '  iP, D, E, Ye, Ym : ', iP, D_P, E_P, Ye_P, Ym_P
        END IF
      END DO
      STOP
    END IF

#endif

  END SUBROUTINE ComputeThermodynamicStates_Auxiliary_TABLE_Vector


  SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Scalar &
    ( D, Ev, Ne, Nm, P, T, Ye, Ym, S, Em, Gm, Cs )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, Ev, Ne, Nm
    REAL(DP), INTENT(out) :: P, T, Ye, Ym, S, Em, Gm, Cs
    REAL(DP) :: Yp

    Em = Ev / D
    Ye = Ne * ( BaryonMass / D )
    Ym = Nm * ( BaryonMass / D )
    Yp = Ye + Ym

    CALL ComputeTemperatureFromSpecificInternalEnergy_TABLE_Scalar &
           ( D, Em, Ye, Ym, T )

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, P, P_T, OS_P, Units_V = UnitP )

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, S, S_T, OS_S, Units_V = UnitS )

    CALL ComputeDependentVariable_TABLE_Scalar &
           ( D, T, Yp, Gm, Gm_T, OS_Gm, Units_V = UnitGm )

    Cs = SQRT( Gm * P / D )

  END SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Scalar


  SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Vector &
    ( D, Ev, Ne, Nm, P, T, Ye, Ym, S, Em, Gm, Cs )

    REAL(DP), INTENT(in)  :: D(1:), Ev(1:), Ne(1:), Nm(1:)
    REAL(DP), INTENT(out) :: P(1:), T (1:), Ye(1:), Ym(1:), S(1:), Em(1:), Gm(1:), Cs(1:)

    INTEGER :: iP, nP

    nP = SIZE( D )

    DO iP = 1, nP

      CALL ComputeAuxiliary_Fluid_TABLE_Scalar &
             ( D(iP), Ev(iP), Ne(iP), Nm(iP), &
               P(iP), T (iP), Ye(iP), Ym(iP), S(iP), Em(iP), Gm(iP), Cs(iP) )

    END DO

  END SUBROUTINE ComputeAuxiliary_Fluid_TABLE_Vector


  SUBROUTINE ComputePressure_TABLE_Scalar &
    ( D, T, Ye, Ym, P, dPdD_Option, dPdT_Option, dPdYp_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: P
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dPdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dPdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dPdYp_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dPdD_Local, dPdT_Local, dPdYp_Local
    REAL(DP), POINTER :: dPdD      , dPdT      , dPdYp
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dPdD_Option ) &
        .OR. PRESENT( dPdT_Option ) &
        .OR. PRESENT( dPdYp_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dPdD_Option ) )THEN
        dPdD => dPdD_Option
      ELSE
        dPdD => dPdD_Local
      END IF

      IF( PRESENT( dPdT_Option ) )THEN
        dPdT => dPdT_Option
      ELSE
        dPdT => dPdT_Local
      END IF

      IF( PRESENT( dPdYp_Option ) )THEN
        dPdYp => dPdYp_Option
      ELSE
        dPdYp => dPdYp_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, P, dPdD, dPdT, dPdYp, P_T, OS_P, Units_V = UnitP )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, P, P_T, OS_P, Units_V = UnitP )

    END IF

  END SUBROUTINE ComputePressure_TABLE_Scalar


  SUBROUTINE ComputePressure_TABLE_Vector &
    ( D, T, Ye, Ym, P, dPdD_Option, dPdT_Option, dPdYp_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: P(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dPdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dPdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dPdYp_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dPdD_Local, dPdT_Local, dPdYp_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dPdD      , dPdT      , dPdYp
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dPdD_Option ) &
        .OR. PRESENT( dPdT_Option ) &
        .OR. PRESENT( dPdYp_Option )

    IF( ComputeDerivatives )THEN

      ALLOCATE( dPdD_Local(nP), dPdT_Local(nP), dPdYp_Local(nP) )

      IF( PRESENT( dPdD_Option ) )THEN
        dPdD(1:nP) => dPdD_Option(:)
      ELSE
        dPdD(1:nP) => dPdD_Local(:)
      END IF

      IF( PRESENT( dPdT_Option ) )THEN
        dPdT(1:nP) => dPdT_Option(:)
      ELSE
        dPdT(1:nP) => dPdT_Local(:)
      END IF

      IF( PRESENT( dPdYp_Option ) )THEN
        dPdYp(1:nP) => dPdYp_Option(:)
      ELSE
        dPdYp(1:nP) => dPdYp_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, P, dPdD, dPdT, dPdYp, P_T, OS_P, Units_V = UnitP )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, P, P_T, OS_P, Units_V = UnitP )

    END IF

    DEALLOCATE(Yp)
  END SUBROUTINE ComputePressure_TABLE_Vector


  SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Scalar &
    ( D, T, Ye, Ym, E, dEdD_Option, dEdT_Option, dEdYe_Option, dEdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: E
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dEdD_Local, dEdT_Local, dEdYe_Local, dEdYm_Local
    REAL(DP), POINTER :: dEdD,       dEdT,       dEdYe      , dEdYm
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dEdD_Option ) &
        .OR. PRESENT( dEdT_Option ) &
        .OR. PRESENT( dEdYe_Option ) &
        .OR. PRESENT( dEdYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dEdD_Option ) )THEN
        dEdD => dEdD_Option
      ELSE
        dEdD => dEdD_Local
      END IF

      IF( PRESENT( dEdT_Option ) )THEN
        dEdT => dEdT_Option
      ELSE
        dEdT => dEdT_Local
      END IF

      IF( PRESENT( dEdYe_Option ) )THEN
        dEdYe => dEdYe_Option
      ELSE
        dEdYe => dEdYe_Local
      END IF

      IF( PRESENT( dEdYm_Option ) )THEN
        dEdYm => dEdYm_Option
      ELSE
        dEdYm => dEdYm_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, E, dEdD, dEdT, dEdYe, E_T, OS_E, Units_V = UnitE )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, E, E_T, OS_E, Units_V = UnitE )

    END IF

  END SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Scalar


  SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Vector &
    ( D, T, Ye, Ym, E, dEdD_Option, dEdT_Option, dEdYe_Option, dEdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: E(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dEdD_Local, dEdT_Local, dEdYe_Local, dEdYm_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dEdD      , dEdT      , dEdYe      , dEdYm
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dEdD_Option ) &
        .OR. PRESENT( dEdT_Option ) &
        .OR. PRESENT( dEdYe_Option ) &
        .OR. PRESENT( dEdYm_Option )

    IF( ComputeDerivatives )THEN

      ALLOCATE( dEdD_Local(nP), dEdT_Local(nP), dEdYe_Local(nP), dEdYm_Local(nP) )

      IF( PRESENT( dEdD_Option ) )THEN
        dEdD(1:nP) => dEdD_Option(:)
      ELSE
        dEdD(1:nP) => dEdD_Local(:)
      END IF

      IF( PRESENT( dEdT_Option ) )THEN
        dEdT(1:nP) => dEdT_Option(:)
      ELSE
        dEdT(1:nP) => dEdT_Local(:)
      END IF

      IF( PRESENT( dEdYe_Option ) )THEN
        dEdYe(1:nP) => dEdYe_Option(:)
      ELSE
        dEdYe(1:nP) => dEdYe_Local(:)
      END IF

      IF( PRESENT( dEdYm_Option ) )THEN
        dEdYm(1:nP) => dEdYm_Option(:)
      ELSE
        dEdYm(1:nP) => dEdYm_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, E, dEdD, dEdT, dEdYe, E_T, OS_E, Units_V = UnitE )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, E, E_T, OS_E, Units_V = UnitE )

    END IF

    DEALLOCATE(Yp)

  END SUBROUTINE ComputeSpecificInternalEnergy_TABLE_Vector


  SUBROUTINE ComputeElectronChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: M
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), POINTER :: dMdD      , dMdT      , dMdYe      , dMdYm

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD => dMdD_Option
      ELSE
        dMdD => dMdD_Local
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT => dMdT_Option
      ELSE
        dMdT => dMdT_Local
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe => dMdYe_Option
      ELSE
        dMdYe => dMdYe_Local
      END IF

      IF( PRESENT( dMdYm_Option ) )THEN
        dMdYm => dMdYm_Option
      ELSE
        dMdYm => dMdYm_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Ye, M, dMdD, dMdT, dMdYe, Me_T, OS_Me, Units_V = UnitMe )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Ye, M, Me_T, OS_Me, Units_V = UnitMe )

    END IF

  END SUBROUTINE ComputeElectronChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeElectronChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: M(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dMdD      , dMdT      , dMdYe      , dMdYm

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF ( ComputeDerivatives ) THEN

      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), dMdYe_Local(nP) )

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD(1:nP) => dMdD_Option(:)
      ELSE
        dMdD(1:nP) => dMdD_Local(:)
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT(1:nP) => dMdT_Option(:)
      ELSE
        dMdT(1:nP) => dMdT_Local(:)
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe(1:nP) => dMdYe_Option(:)
      ELSE
        dMdYe(1:nP) => dMdYe_Local(:)
      END IF

      IF( PRESENT( dMdYm_Option ) )THEN
        dMdYm(1:nP) => dMdYm_Option(:)
      ELSE
        dMdYm(1:nP) => dMdYm_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Ye, M, dMdD, dMdT, dMdYe, Me_T, OS_Me, Units_V = UnitMe )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Ye, M, Me_T, OS_Me, Units_V = UnitMe )

    END IF

  END SUBROUTINE ComputeElectronChemicalPotential_TABLE_Vector

  SUBROUTINE ComputeMuonChemicalPotential_TABLE_Scalar &
      ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: M
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), POINTER :: dMdD      , dMdT      , dMdYe      , dMdYm

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD => dMdD_Option
      ELSE
        dMdD => dMdD_Local
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT => dMdT_Option
      ELSE
        dMdT => dMdT_Local
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe => dMdYe_Option
      ELSE
        dMdYe => dMdYe_Local
      END IF

      IF( PRESENT( dMdYm_Option ) )THEN
        dMdYm => dMdYm_Option
      ELSE
        dMdYm => dMdYm_Local
      END IF

      M = 0.0_dp
      dMdD = 0.0_dp
      dMdT = 0.0_dp
      dMdYe = 0.0_dp
      dMdYm = 0.0_dp

    ELSE

      M = 0.0_dp

    END IF

  END SUBROUTINE ComputeMuonChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeMuonChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: M(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dMdD      , dMdT      , dMdYe      , dMdYm

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF ( ComputeDerivatives ) THEN

      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), dMdYe_Local(nP) )

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD(1:nP) => dMdD_Option(:)
      ELSE
        dMdD(1:nP) => dMdD_Local(:)
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT(1:nP) => dMdT_Option(:)
      ELSE
        dMdT(1:nP) => dMdT_Local(:)
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe(1:nP) => dMdYe_Option(:)
      ELSE
        dMdYe(1:nP) => dMdYe_Local(:)
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYm(1:nP) => dMdYm_Option(:)
      ELSE
        dMdYm(1:nP) => dMdYm_Local(:)
      END IF

      M(:) = 0.0_dp
      dMdD(:) = 0.0_dp
      dMdT(:) = 0.0_dp
      dMdYe(:) = 0.0_dp
      dMdYm(:) = 0.0_dp

    ELSE

      M(:) = 0.0_dp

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

    Ym = Zero
    dYmdEta = Zero
    Error = MERGE( 0, 1, Eta == Zero )

  END SUBROUTINE ComputeMuonFractionFromDegeneracy_TABLE_Scalar

  SUBROUTINE ComputeMuonFractionFromDegeneracy_TABLE_Vector &
    ( D, T, Ye, Eta, Ym, dYmdEta, Error )

    REAL(DP), INTENT(in)    :: D(:), T(:), Ye(:), Eta(:)
    REAL(DP), INTENT(inout) :: Ym(:)
    REAL(DP), INTENT(out)   :: dYmdEta(:)
    INTEGER,  INTENT(out) :: Error(:)

    INTEGER :: iP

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
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), POINTER :: dMdD      , dMdT      , dMdYe      , dMdYm
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF ( ComputeDerivatives ) THEN

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD => dMdD_Option
      ELSE
        dMdD => dMdD_Local
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT => dMdT_Option
      ELSE
        dMdT => dMdT_Local
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe => dMdYe_Option
      ELSE
        dMdYe => dMdYe_Local
      END IF

      IF( PRESENT( dMdYm_Option ) )THEN
        dMdYm => dMdYm_Option
      ELSE
        dMdYm => dMdYm_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, M, dMdD, dMdT, dMdYe, Mp_T, OS_Mp, Units_V = UnitMp )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, M, Mp_T, OS_Mp, Units_V = UnitMp )

    END IF

  END SUBROUTINE ComputeProtonChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeProtonChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: M(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dMdD      , dMdT      , dMdYe      , dMdYm
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), dMdYe_Local(nP), dMdYm_Local(nP) )

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD(1:nP) => dMdD_Option(:)
      ELSE
        dMdD(1:nP) => dMdD_Local(:)
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT(1:nP) => dMdT_Option(:)
      ELSE
        dMdT(1:nP) => dMdT_Local(:)
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe(1:nP) => dMdYe_Option(:)
      ELSE
        dMdYe(1:nP) => dMdYe_Local(:)
      END IF

      IF( PRESENT( dMdYm_Option ) )THEN
        dMdYm(1:nP) => dMdYm_Option(:)
      ELSE
        dMdYm(1:nP) => dMdYm_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, M, dMdD, dMdT, dMdYe, Mp_T, OS_Mp, Units_V = UnitMp )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, M, Mp_T, OS_Mp, Units_V = UnitMp )

    END IF

    DEALLOCATE( Yp )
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
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), POINTER :: dMdD      , dMdT      , dMdYe      , dMdYm
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD => dMdD_Option
      ELSE
        dMdD => dMdD_Local
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT => dMdT_Option
      ELSE
        dMdT => dMdT_Local
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe => dMdYe_Option
      ELSE
        dMdYe => dMdYe_Local
      END IF

      IF( PRESENT( dMdYm_Option ) )THEN
        dMdYm => dMdYm_Option
      ELSE
        dMdYm => dMdYm_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, M, dMdD, dMdT, dMdYe, Mn_T, OS_Mn, Units_V = UnitMn )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, M, Mn_T, OS_Mn, Units_V = UnitMn )

    END IF

  END SUBROUTINE ComputeNeutronChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeNeutronChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, M, dMdD_Option, dMdT_Option, dMdYe_Option, dMdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: M(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dMdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dMdD_Local, dMdT_Local, dMdYe_Local, dMdYm_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dMdD      , dMdT      , dMdYe      , dMdYm
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dMdD_Option ) &
        .OR. PRESENT( dMdT_Option ) &
        .OR. PRESENT( dMdYe_Option ) &
        .OR. PRESENT( dMdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dMdD_Local(nP), dMdT_Local(nP), dMdYe_Local(nP), dMdYm_Local(nP) )

      IF( PRESENT( dMdD_Option ) )THEN
        dMdD(1:nP) => dMdD_Option(:)
      ELSE
        dMdD(1:nP) => dMdD_Local(:)
      END IF

      IF( PRESENT( dMdT_Option ) )THEN
        dMdT(1:nP) => dMdT_Option(:)
      ELSE
        dMdT(1:nP) => dMdT_Local(:)
      END IF

      IF( PRESENT( dMdYe_Option ) )THEN
        dMdYe(1:nP) => dMdYe_Option(:)
      ELSE
        dMdYe(1:nP) => dMdYe_Local(:)
      END IF

      IF( PRESENT( dMdYm_Option ) )THEN
        dMdYm(1:nP) => dMdYm_Option(:)
      ELSE
        dMdYm(1:nP) => dMdYm_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, M, dMdD, dMdT, dMdYe, Mn_T, OS_Mn, Units_V = UnitMn )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, M, Mn_T, OS_Mn, Units_V = UnitMn )

    END IF

    DEALLOCATE( Yp )
  END SUBROUTINE ComputeNeutronChemicalPotential_TABLE_Vector


  SUBROUTINE ComputeProtonMassFraction_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), POINTER :: dXdD      , dXdT      , dXdYp
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF ( ComputeDerivatives ) THEN

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD => dXdD_Option
      ELSE
        dXdD => dXdD_Local
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT => dXdT_Option
      ELSE
        dXdT => dXdT_Local
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp => dXdYp_Option
      ELSE
        dXdYp => dXdYp_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Xp_T, OS_Xp, Units_V = UnitXp )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, X, Xp_T, OS_Xp, Units_V = UnitXp )

    END IF

  END SUBROUTINE ComputeProtonMassFraction_TABLE_Scalar


  SUBROUTINE ComputeProtonMassFraction_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dXdD      , dXdT      , dXdYp
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYp_Local(nP) )

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD(1:nP) => dXdD_Option(:)
      ELSE
        dXdD(1:nP) => dXdD_Local(:)
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT(1:nP) => dXdT_Option(:)
      ELSE
        dXdT(1:nP) => dXdT_Local(:)
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp(1:nP) => dXdYp_Option(:)
      ELSE
        dXdYp(1:nP) => dXdYp_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Xp_T, OS_Xp, Units_V = UnitXp )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, X, Xp_T, OS_Xp, Units_V = UnitXp )

    END IF

    DEALLOCATE( Yp )

  END SUBROUTINE ComputeProtonMassFraction_TABLE_Vector


  SUBROUTINE ComputeNeutronMassFraction_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), POINTER :: dXdD      , dXdT      , dXdYp
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD => dXdD_Option
      ELSE
        dXdD => dXdD_Local
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT => dXdT_Option
      ELSE
        dXdT => dXdT_Local
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp => dXdYp_Option
      ELSE
        dXdYp => dXdYp_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Xn_T, OS_Xn, Units_V = UnitXn )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, X, Xn_T, OS_Xn, Units_V = UnitXn )

    END IF

  END SUBROUTINE ComputeNeutronMassFraction_TABLE_Scalar


  SUBROUTINE ComputeNeutronMassFraction_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dXdD      , dXdT      , dXdYp
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYp_Local(nP) )

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD(1:nP) => dXdD_Option(:)
      ELSE
        dXdD(1:nP) => dXdD_Local(:)
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT(1:nP) => dXdT_Option(:)
      ELSE
        dXdT(1:nP) => dXdT_Local(:)
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp(1:nP) => dXdYp_Option(:)
      ELSE
        dXdYp(1:nP) => dXdYp_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Xn_T, OS_Xn, Units_V = UnitXn )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, X, Xn_T, OS_Xn, Units_V = UnitXn )

    END IF

    DEALLOCATE( Yp )

  END SUBROUTINE ComputeNeutronMassFraction_TABLE_Vector

  SUBROUTINE ComputeHeavyMassFraction_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), POINTER :: dXdD      , dXdT      , dXdYp
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF ( ComputeDerivatives ) THEN

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD => dXdD_Option
      ELSE
        dXdD => dXdD_Local
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT => dXdT_Option
      ELSE
        dXdT => dXdT_Local
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp => dXdYp_Option
      ELSE
        dXdYp => dXdYp_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Xh_T, OS_Xh, Units_V = UnitXh )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, X, Xh_T, OS_Xh, Units_V = UnitXh )

    END IF

  END SUBROUTINE ComputeHeavyMassFraction_TABLE_Scalar

  SUBROUTINE ComputeHeavyMassFraction_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dXdD      , dXdT      , dXdYp
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYp_Local(nP) )

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD(1:nP) => dXdD_Option(:)
      ELSE
        dXdD(1:nP) => dXdD_Local(:)
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT(1:nP) => dXdT_Option(:)
      ELSE
        dXdT(1:nP) => dXdT_Local(:)
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp(1:nP) => dXdYp_Option(:)
      ELSE
        dXdYp(1:nP) => dXdYp_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Xh_T, OS_Xh, Units_V = UnitXh )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, X, Xh_T, OS_Xh, Units_V = UnitXh )

    END IF

    DEALLOCATE( Yp )

  END SUBROUTINE ComputeHeavyMassFraction_TABLE_Vector

  SUBROUTINE ComputeHeavyMassNumber_TABLE_Scalar &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)                    :: D, T, Ye, Ym
    REAL(DP), INTENT(out)                   :: X
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), POINTER :: dXdD      , dXdT      , dXdYp
    REAL(DP) :: Yp

    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF ( ComputeDerivatives ) THEN

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD => dXdD_Option
      ELSE
        dXdD => dXdD_Local
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT => dXdT_Option
      ELSE
        dXdT => dXdT_Local
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp => dXdYp_Option
      ELSE
        dXdYp => dXdYp_Local
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Ah_T, OS_Ah, Units_V = UnitAh )

    ELSE

      CALL ComputeDependentVariable_TABLE_Scalar &
             ( D, T, Yp, X, Ah_T, OS_Ah, Units_V = UnitAh )

    END IF

  END SUBROUTINE ComputeHeavyMassNumber_TABLE_Scalar

  SUBROUTINE ComputeHeavyMassNumber_TABLE_Vector &
    ( D, T, Ye, Ym, X, dXdD_Option, dXdT_Option, dXdYp_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: X(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dXdYp_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dXdD_Local, dXdT_Local, dXdYp_Local
    REAL(DP), DIMENSION(:), POINTER :: &
      dXdD      , dXdT      , dXdYp
    REAL(DP), DIMENSION(:), ALLOCATABLE :: Yp

    nP = SIZE( D )
    ALLOCATE( Yp(nP) )
    Yp = Ye + Ym

    ComputeDerivatives &
      =      PRESENT( dXdD_Option ) &
        .OR. PRESENT( dXdT_Option ) &
        .OR. PRESENT( dXdYp_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dXdD_Local(nP), dXdT_Local(nP), dXdYp_Local(nP) )

      IF( PRESENT( dXdD_Option ) )THEN
        dXdD(1:nP) => dXdD_Option(:)
      ELSE
        dXdD(1:nP) => dXdD_Local(:)
      END IF

      IF( PRESENT( dXdT_Option ) )THEN
        dXdT(1:nP) => dXdT_Option(:)
      ELSE
        dXdT(1:nP) => dXdT_Local(:)
      END IF

      IF( PRESENT( dXdYp_Option ) )THEN
        dXdYp(1:nP) => dXdYp_Option(:)
      ELSE
        dXdYp(1:nP) => dXdYp_Local(:)
      END IF

      CALL ComputeDependentVariableAndDerivatives_TABLE_Vector &
             ( D, T, Yp, X, dXdD, dXdT, dXdYp, Ah_T, OS_Ah, Units_V = UnitAh )

    ELSE

      CALL ComputeDependentVariable_TABLE_Vector &
             ( D, T, Yp, X, Ah_T, OS_Ah, Units_V = UnitAh )

    END IF

  END SUBROUTINE ComputeHeavyMassNumber_TABLE_Vector


  SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, Mnu, ChargedCurrentActive_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: Mnu
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentActive_Option

    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P
    REAL(DP) :: Me, Mp, Mn

#ifdef MICROPHYSICS_WEAKLIB

    IF( PRESENT( ChargedCurrentActive_Option ) )THEN
      IF( .NOT. ChargedCurrentActive_Option )THEN
        Mnu = Zero
        RETURN
      END IF
    END IF

    D_P = D / UnitD
    T_P = T / UnitT
    Ye_P = Ye / UnitY
    Ym_P = Ym / UnitY
    Yp_P = Ye_P + Ym_P

    IF ( D_P >= Eos_MinD ) THEN
      CALL LogInterpolateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, D_T, T_T, Yp_T, OS_Me, Me_T, Me )

      CALL LogInterpolateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, D_T, T_T, Yp_T, OS_Mp, Mp_T, Mp )

      CALL LogInterpolateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Yp_P, D_T, T_T, Yp_T, OS_Mn, Mn_T, Mn )

      Me = Me * UnitMe
      Mp = Mp * UnitMp
      Mn = Mn * UnitMn

      Mnu = ( Me + Mp ) - Mn
    ELSE
      Mnu = Zero
    END IF

#else

    Mnu = Zero

#endif

  END SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Scalar


  SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, Mnu, ChargedCurrentMask_Option )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: Mnu(1:)
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentMask_Option(1:)

    REAL(DP) :: D_P, T_P, Yp_P, Ye_P, Ym_P
    INTEGER  :: iD, iT, iY
    REAL(DP) :: dD, dT, dY
    REAL(DP) :: Me, Mp, Mn
    LOGICAL  :: ChargedCurrentMask(1:SIZE(D))
    
    INTEGER :: iP, nP

    nP = SIZE( D )

    IF( PRESENT( ChargedCurrentMask_Option ) )THEN
      ChargedCurrentMask = ChargedCurrentMask_Option
    ELSE
      ChargedCurrentMask = .TRUE.
    END IF

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, iD, iT, iY, dD, dT, dY, Me, Mp, Mn ) &
    !$OMP MAP( to: D, T, Ye, Ym, ChargedCurrentMask, &
    !$OMP          D_T, T_T, Yp_T, OS_Me, OS_Mp, OS_Mn, Me_T, Mp_T, Mn_T ) &
    !$OMP MAP( from: Mnu )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, iD, iT, iY, dD, dT, dY, Me, Mp, Mn ) &
    !$ACC COPYIN( D, T, Ye, Ym, ChargedCurrentMask, &
    !$ACC         D_T, T_T, Yp_T, OS_Me, OS_Mp, OS_Mn, Me_T, Mp_T, Mn_T ) &
    !$ACC COPYOUT( Mnu )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, T_P, Yp_P, Ye_P, Ym_P, iD, iT, iY, dD, dT, dY, Me, Mp, Mn )
#endif
    DO iP = 1, nP

      D_P = D(iP) / UnitD
      T_P = T(iP) / UnitT
      Ye_P = Ye(iP) / UnitY
      Ym_P = Ym(iP) / UnitY
      Yp_P = Ye_P + Ym_P

      IF( ChargedCurrentMask(iP) .AND. D_P >= Eos_MinD )THEN
        CALL LogInterpolateSingleVariable_3D_Custom_Point &
               ( D_P, T_P, Yp_P, D_T, T_T, Yp_T, OS_Me, Me_T, Me )

        CALL LogInterpolateSingleVariable_3D_Custom_Point &
               ( D_P, T_P, Yp_P, D_T, T_T, Yp_T, OS_Mp, Mp_T, Mp )

        CALL LogInterpolateSingleVariable_3D_Custom_Point &
               ( D_P, T_P, Yp_P, D_T, T_T, Yp_T, OS_Mn, Mn_T, Mn )

        Me = Me * UnitMe
        Mp = Mp * UnitMp
        Mn = Mn * UnitMn

        Mnu(iP) = ( Me + Mp ) - Mn
      ELSE
        Mnu(iP) = Zero
      END IF

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: Mnu )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( Mnu )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      Mnu(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeElectronNeutrinoChemicalPotential_TABLE_Vector

  SUBROUTINE ComputeMuonNeutrinoChemicalPotential_TABLE_Scalar &
    ( D, T, Ye, Ym, Mnu, ChargedCurrentActive_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: Mnu
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentActive_Option
  
    Mnu = Zero

  END SUBROUTINE ComputeMuonNeutrinoChemicalPotential_TABLE_Scalar

  SUBROUTINE ComputeMuonNeutrinoChemicalPotential_TABLE_Vector &
    ( D, T, Ye, Ym, Mnu, ChargedCurrentMask_Option )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out) :: Mnu(1:)
    LOGICAL,  INTENT(in), OPTIONAL :: ChargedCurrentMask_Option(1:)
    
    INTEGER :: iP, nP

    nP = SIZE( D )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: Mnu )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( Mnu )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      Mnu(iP) = Zero
    END DO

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
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dEmpdD_Local, dEmpdT_Local, dEmpdYe_Local, dEmpdYm_Local
    REAL(DP), POINTER :: dEmpdD      , dEmpdT      , dEmpdYe, dEmpdYm

    ComputeDerivatives &
      =      PRESENT( dEmpdD_Option ) &
        .OR. PRESENT( dEmpdT_Option ) &
        .OR. PRESENT( dEmpdYe_Option ) &
        .OR. PRESENT( dEmpdYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dEmpdD_Option ) )THEN
        dEmpdD => dEmpdD_Option
      ELSE
        dEmpdD => dEmpdD_Local
      END IF

      IF( PRESENT( dEmpdT_Option ) )THEN
        dEmpdT => dEmpdT_Option
      ELSE
        dEmpdT => dEmpdT_Local
      END IF

      IF( PRESENT( dEmpdYe_Option ) )THEN
        dEmpdYe => dEmpdYe_Option
      ELSE
        dEmpdYe => dEmpdYe_Local
      END IF

      IF( PRESENT( dEmpdYm_Option ) )THEN
        dEmpdYm => dEmpdYm_Option
      ELSE
        dEmpdYm => dEmpdYm_Local
      END IF

      Emp     = proton_mass * MeV
      dEmpdD  = Zero
      dEmpdT  = Zero
      dEmpdYe = Zero
      dEmpdYm = Zero

    ELSE

      Emp     = proton_mass * MeV

    END IF

  END SUBROUTINE ComputeProtonEffectiveMass_TABLE_Scalar

  SUBROUTINE ComputeProtonEffectiveMass_TABLE_Vector &
    ( D, T, Ye, Ym, Emp, dEmpdD_Option, dEmpdT_Option, dEmpdYe_Option, dEmpdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Emp(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmpdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dEmpdD_Local, dEmpdT_Local, dEmpdYe_Local, dEmpdYm_Local
    REAL(DP), DIMENSION(:)      , POINTER :: &
      dEmpdD      , dEmpdT      , dEmpdYe      , dEmpdYm

    ComputeDerivatives &
      =      PRESENT( dEmpdD_Option ) &
        .OR. PRESENT( dEmpdT_Option ) &
        .OR. PRESENT( dEmpdYe_Option ) &
        .OR. PRESENT( dEmpdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dEmpdD_Local(nP), dEmpdT_Local(nP), dEmpdYe_Local(nP), dEmpdYm_Local(nP) )

      IF( PRESENT( dEmpdD_Option ) )THEN
        dEmpdD(1:nP) => dEmpdD_Option(:)
      ELSE
        dEmpdD(1:nP) => dEmpdD_Local(:)
      END IF

      IF( PRESENT( dEmpdT_Option ) )THEN
        dEmpdT(1:nP) => dEmpdT_Option(:)
      ELSE
        dEmpdT(1:nP) => dEmpdT_Local(:)
      END IF

      IF( PRESENT( dEmpdYe_Option ) )THEN
        dEmpdYe(1:nP) => dEmpdYe_Option(:)
      ELSE
        dEmpdYe(1:nP) => dEmpdYe_Local(:)
      END IF

      IF( PRESENT( dEmpdYm_Option ) )THEN
        dEmpdYm(1:nP) => dEmpdYm_Option(:)
      ELSE
        dEmpdYm(1:nP) => dEmpdYm_Local(:)
      END IF

      Emp(:)     = proton_mass * MeV
      dEmpdD(:)  = Zero
      dEmpdT(:)  = Zero
      dEmpdYe(:) = Zero
      dEmpdYm(:) = Zero

    ELSE

      Emp(:)     = proton_mass * MeV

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
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dEmndD_Local, dEmndT_Local, dEmndYe_Local, dEmndYm_Local
    REAL(DP), POINTER :: dEmndD      , dEmndT      , dEmndYe, dEmndYm

    ComputeDerivatives &
      =      PRESENT( dEmndD_Option ) &
        .OR. PRESENT( dEmndT_Option ) &
        .OR. PRESENT( dEmndYe_Option ) &
        .OR. PRESENT( dEmndYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dEmndD_Option ) )THEN
        dEmndD => dEmndD_Option
      ELSE
        dEmndD => dEmndD_Local
      END IF

      IF( PRESENT( dEmndT_Option ) )THEN
        dEmndT => dEmndT_Option
      ELSE
        dEmndT => dEmndT_Local
      END IF

      IF( PRESENT( dEmndYe_Option ) )THEN
        dEmndYe => dEmndYe_Option
      ELSE
        dEmndYe => dEmndYe_Local
      END IF

      IF( PRESENT( dEmndYm_Option ) )THEN
        dEmndYm => dEmndYm_Option
      ELSE
        dEmndYm => dEmndYm_Local
      END IF

      Emn     = neutron_mass * MeV
      dEmndD  = Zero
      dEmndT  = Zero
      dEmndYe = Zero
      dEmndYm = Zero

    ELSE

      Emn     = neutron_mass * MeV

    END IF

  END SUBROUTINE ComputeNeutronEffectiveMass_TABLE_Scalar

  SUBROUTINE ComputeNeutronEffectiveMass_TABLE_Vector &
    ( D, T, Ye, Ym, Emn, dEmndD_Option, dEmndT_Option, dEmndYe_Option, dEmndYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Emn(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dEmndYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dEmndD_Local, dEmndT_Local, dEmndYe_Local, dEmndYm_Local
    REAL(DP), DIMENSION(:)      , POINTER :: &
      dEmndD      , dEmndT      , dEmndYe      , dEmndYm

    ComputeDerivatives &
      =      PRESENT( dEmndD_Option ) &
        .OR. PRESENT( dEmndT_Option ) &
        .OR. PRESENT( dEmndYe_Option ) &
        .OR. PRESENT( dEmndYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dEmndD_Local(nP), dEmndT_Local(nP), dEmndYe_Local(nP), dEmndYm_Local(nP) )

      IF( PRESENT( dEmndD_Option ) )THEN
        dEmndD(1:nP) => dEmndD_Option(:)
      ELSE
        dEmndD(1:nP) => dEmndD_Local(:)
      END IF

      IF( PRESENT( dEmndT_Option ) )THEN
        dEmndT(1:nP) => dEmndT_Option(:)
      ELSE
        dEmndT(1:nP) => dEmndT_Local(:)
      END IF

      IF( PRESENT( dEmndYe_Option ) )THEN
        dEmndYe(1:nP) => dEmndYe_Option(:)
      ELSE
        dEmndYe(1:nP) => dEmndYe_Local(:)
      END IF

      IF( PRESENT( dEmndYm_Option ) )THEN
        dEmndYm(1:nP) => dEmndYm_Option(:)
      ELSE
        dEmndYm(1:nP) => dEmndYm_Local(:)
      END IF

      Emn(:)     = neutron_mass * MeV
      dEmndD(:)  = Zero
      dEmndT(:)  = Zero
      dEmndYe(:) = Zero
      dEmndYm(:) = Zero

    ELSE

      Emn(:)     = neutron_mass * MeV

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
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dSepdD_Local, dSepdT_Local, dSepdYe_Local, dSepdYm_Local
    REAL(DP), POINTER :: dSepdD      , dSepdT      , dSepdYe, dSepdYm

    ComputeDerivatives &
      =      PRESENT( dSepdD_Option ) &
        .OR. PRESENT( dSepdT_Option ) &
        .OR. PRESENT( dSepdYe_Option ) &
        .OR. PRESENT( dSepdYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dSepdD_Option ) )THEN
        dSepdD => dSepdD_Option
      ELSE
        dSepdD => dSepdD_Local
      END IF

      IF( PRESENT( dSepdT_Option ) )THEN
        dSepdT => dSepdT_Option
      ELSE
        dSepdT => dSepdT_Local
      END IF

      IF( PRESENT( dSepdYe_Option ) )THEN
        dSepdYe => dSepdYe_Option
      ELSE
        dSepdYe => dSepdYe_Local
      END IF

      IF( PRESENT( dSepdYm_Option ) )THEN
        dSepdYm => dSepdYm_Option
      ELSE
        dSepdYm => dSepdYm_Local
      END IF

      Sep     = Zero
      dSepdD  = Zero
      dSepdT  = Zero
      dSepdYe = Zero
      dSepdYm = Zero

    ELSE

      Sep = Zero

    END IF

  END SUBROUTINE ComputeProtonSelfEnergy_TABLE_Scalar

  SUBROUTINE ComputeProtonSelfEnergy_TABLE_Vector &
    ( D, T, Ye, Ym, Sep, dSepdD_Option, dSepdT_Option, dSepdYe_Option, dSepdYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Sep(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSepdYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dSepdD_Local, dSepdT_Local, dSepdYe_Local, dSepdYm_Local
    REAL(DP), DIMENSION(:)      , POINTER :: &
      dSepdD      , dSepdT      , dSepdYe      , dSepdYm

    ComputeDerivatives &
      =      PRESENT( dSepdD_Option ) &
        .OR. PRESENT( dSepdT_Option ) &
        .OR. PRESENT( dSepdYe_Option ) &
        .OR. PRESENT( dSepdYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dSepdD_Local(nP), dSepdT_Local(nP), dSepdYe_Local(nP), dSepdYm_Local(nP) )

      IF( PRESENT( dSepdD_Option ) )THEN
        dSepdD(1:nP) => dSepdD_Option(:)
      ELSE
        dSepdD(1:nP) => dSepdD_Local(:)
      END IF

      IF( PRESENT( dSepdT_Option ) )THEN
        dSepdT(1:nP) => dSepdT_Option(:)
      ELSE
        dSepdT(1:nP) => dSepdT_Local(:)
      END IF

      IF( PRESENT( dSepdYe_Option ) )THEN
        dSepdYe(1:nP) => dSepdYe_Option(:)
      ELSE
        dSepdYe(1:nP) => dSepdYe_Local(:)
      END IF

      IF( PRESENT( dSepdYm_Option ) )THEN
        dSepdYm(1:nP) => dSepdYm_Option(:)
      ELSE
        dSepdYm(1:nP) => dSepdYm_Local(:)
      END IF

      Sep(:) = Zero
      dSepdD(:) = Zero
      dSepdT(:) = Zero
      dSepdYe(:) = Zero
      dSepdYm(:) = Zero

    ELSE

      Sep(:) = Zero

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
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendD_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendT_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendYe_Option
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendYm_Option

    LOGICAL :: ComputeDerivatives
    REAL(DP), TARGET  :: dSendD_Local, dSendT_Local, dSendYe_Local, dSendYm_Local
    REAL(DP), POINTER :: dSendD      , dSendT      , dSendYe, dSendYm

    ComputeDerivatives &
      =      PRESENT( dSendD_Option ) &
        .OR. PRESENT( dSendT_Option ) &
        .OR. PRESENT( dSendYe_Option ) &
        .OR. PRESENT( dSendYm_Option )

    IF( ComputeDerivatives )THEN

      IF( PRESENT( dSendD_Option ) )THEN
        dSendD => dSendD_Option
      ELSE
        dSendD => dSendD_Local
      END IF

      IF( PRESENT( dSendT_Option ) )THEN
        dSendT => dSendT_Option
      ELSE
        dSendT => dSendT_Local
      END IF

      IF( PRESENT( dSendYe_Option ) )THEN
        dSendYe => dSendYe_Option
      ELSE
        dSendYe => dSendYe_Local
      END IF

      IF( PRESENT( dSendYm_Option ) )THEN
        dSendYm => dSendYm_Option
      ELSE
        dSendYm => dSendYm_Local
      END IF

      Sen = Zero
      dSendD = Zero
      dSendT = Zero
      dSendYe = Zero
      dSendYm = Zero

    ELSE

      Sen = Zero

    END IF

  END SUBROUTINE ComputeNeutronSelfEnergy_TABLE_Scalar

  SUBROUTINE ComputeNeutronSelfEnergy_TABLE_Vector &
    ( D, T, Ye, Ym, Sen, dSendD_Option, dSendT_Option, dSendYe_Option, dSendYm_Option )

    REAL(DP), INTENT(in)                    :: D(1:), T(1:), Ye(1:), Ym(1:)
    REAL(DP), INTENT(out)                   :: Sen(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendD_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendT_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendYe_Option(1:)
    REAL(DP), INTENT(out), TARGET, OPTIONAL :: dSendYm_Option(1:)

    LOGICAL :: ComputeDerivatives
    INTEGER :: nP
    REAL(DP), DIMENSION(:), TARGET, ALLOCATABLE  :: &
      dSendD_Local, dSendT_Local, dSendYe_Local, dSendYm_Local
    REAL(DP), DIMENSION(:)      , POINTER :: &
      dSendD      , dSendT      , dSendYe      , dSendYm

    ComputeDerivatives &
      =      PRESENT( dSendD_Option ) &
        .OR. PRESENT( dSendT_Option ) &
        .OR. PRESENT( dSendYe_Option ) &
        .OR. PRESENT( dSendYm_Option )

    IF( ComputeDerivatives )THEN

      nP = SIZE( D )
      ALLOCATE( dSendD_Local(nP), dSendT_Local(nP), dSendYe_Local(nP), dSendYm_Local(nP) )

      IF( PRESENT( dSendD_Option ) )THEN
        dSendD(1:nP) => dSendD_Option(:)
      ELSE
        dSendD(1:nP) => dSendD_Local(:)
      END IF

      IF( PRESENT( dSendT_Option ) )THEN
        dSendT(1:nP) => dSendT_Option(:)
      ELSE
        dSendT(1:nP) => dSendT_Local(:)
      END IF

      IF( PRESENT( dSendYe_Option ) )THEN
        dSendYe(1:nP) => dSendYe_Option(:)
      ELSE
        dSendYe(1:nP) => dSendYe_Local(:)
      END IF

      IF( PRESENT( dSendYm_Option ) )THEN
        dSendYm(1:nP) => dSendYm_Option(:)
      ELSE
        dSendYm(1:nP) => dSendYm_Local(:)
      END IF

      Sen(:) = Zero
      dSendD(:) = Zero
      dSendT(:) = Zero
      dSendYe(:) = Zero
      dSendYm(:) = Zero

    ELSE

      Sen(:) = Zero

    END IF

  END SUBROUTINE ComputeNeutronSelfEnergy_TABLE_Vector

  SUBROUTINE ComputeDependentVariable_TABLE_Scalar &
    ( D, T, Y, V, V_T, OS_V, Units_V )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Y
    REAL(DP), INTENT(out) :: V
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    REAL(DP) :: D_P, T_P, Y_P, V_P

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    T_P = T / UnitT
    Y_P = Y / UnitY

    IF ( D_P >= Eos_MinD ) THEN
      CALL LogInterpolateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Y_P, D_T, T_T, Yp_T, OS_V, V_T, V_P )
    ELSE
      V_P = Zero
    END IF

    V = V_P * Units_V

#else

    V = Zero

#endif

  END SUBROUTINE ComputeDependentVariable_TABLE_Scalar


  SUBROUTINE ComputeDependentVariable_TABLE_Vector &
    ( D, T, Y, V, V_T, OS_V, Units_V )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Y(1:)
    REAL(DP), INTENT(out) :: V(1:)
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    INTEGER  :: iP, nP
    REAL(DP) :: D_P, T_P, Y_P, V_P

    nP = SIZE( D )

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE( D_P, T_P, Y_P, V_P ) &
    !$OMP MAP( to: D, T, Y, D_T, T_T, Yp_T, OS_V, V_T ) &
    !$OMP MAP( from: V )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC PRIVATE( D_P, T_P, Y_P, V_P ) &
    !$ACC COPYIN( D, T, Y, D_T, T_T, Yp_T, OS_V, V_T ) &
    !$ACC COPYOUT( V )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, T_P, Y_P, V_P )
#endif
    DO iP = 1, nP

      D_P = D(iP) / UnitD
      T_P = T(iP) / UnitT
      Y_P = Y(iP) / UnitY

      IF ( D_P >= Eos_MinD ) THEN
        CALL LogInterpolateSingleVariable_3D_Custom_Point &
               ( D_P, T_P, Y_P, D_T, T_T, Yp_T, OS_V, V_T, V_P )
      ELSE
        V_P = Zero
      END IF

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

  END SUBROUTINE ComputeDependentVariable_TABLE_Vector


  SUBROUTINE ComputeDependentVariableAndDerivatives_TABLE_Scalar &
    ( D, T, Y, V, dVdD, dVdT, dVdY, V_T, OS_V, Units_V )

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in)  :: D, T, Y
    REAL(DP), INTENT(out) :: V, dVdD, dVdT, dVdY
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    REAL(DP) :: D_P, T_P, Y_P, V_P, dV_P(3)

#ifdef MICROPHYSICS_WEAKLIB

    D_P = D / UnitD
    T_P = T / UnitT
    Y_P = Y / UnitY

    IF ( D_P >= Eos_MinD ) THEN
      CALL LogInterpolateDifferentiateSingleVariable_3D_Custom_Point &
             ( D_P, T_P, Y_P, D_T, T_T, Yp_T, OS_V, V_T, V_P, dV_P )
    ELSE
      V_P = Zero
      dV_P = Zero
    END IF

    V = V_P * Units_V

    dVdD = dV_P(1) * Units_V / UnitD
    dVdT = dV_P(2) * Units_V / UnitT
    dVdY = dV_P(3) * Units_V / UnitY

#else

    V    = Zero
    dVdD = Zero
    dVdT = Zero
    dVdY = Zero

#endif

  END SUBROUTINE ComputeDependentVariableAndDerivatives_TABLE_Scalar


  SUBROUTINE ComputeDependentVariableAndDerivatives_TABLE_Vector &
    ( D, T, Y, V, dVdD, dVdT, dVdY, V_T, OS_V, Units_V )

    REAL(DP), INTENT(in)  :: D(1:), T(1:), Y(1:)
    REAL(DP), INTENT(out) :: V(1:), dVdD(1:), dVdT(1:), dVdY(1:)
    REAL(DP), INTENT(in)  :: V_T(1:,1:,1:)
    REAL(DP), INTENT(in)  :: OS_V, Units_V

    INTEGER :: iP, nP

    nP = SIZE( D )

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: D, T, Y, OS_V, V_T ) &
    !$OMP MAP( from: V, dVdD, dVdT, dVdY )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( D, T, Y, OS_V, V_T ) &
    !$ACC COPYOUT( V, dVdD, dVdT, dVdY )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP

      CALL ComputeDependentVariableAndDerivatives_TABLE_Scalar &
             ( D(iP), T(iP), Y(iP), V(iP), dVdD(iP), dVdT(iP), dVdY(iP), &
               V_T, OS_V, Units_V )

    END DO

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: V, dVdD, dVdT, dVdY )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( V, dVdD, dVdT, dVdY )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = 1, nP
      V   (iP) = Zero
      dVdD(iP) = Zero
      dVdT(iP) = Zero
      dVdY(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeDependentVariableAndDerivatives_TABLE_Vector


END MODULE EquationOfStateModule_TABLE
