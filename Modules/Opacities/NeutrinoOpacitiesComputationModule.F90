#ifdef THORNADO_DEBUG
#define THORNADO_DEBUG_OPACITY
#endif

MODULE NeutrinoOpacitiesComputationModule

  USE KindModule, ONLY: &
    DP, Zero, One, SqrtTiny, Pi, TwoPi, FourPi
  USE PhysicalConstantsModule, ONLY: &
    AvogadroConstantMKS, &
    SpeedOfLightCGS, &
    hbarMeVs
  USE UnitsModule, ONLY: &
    BoltzmannConstant, &
    PlanckConstant, &
    Centimeter, & 
    Kilometer, &
    Gram, &
    Kelvin, &
    MeV
  USE ProgramHeaderModule, ONLY: &
    nDOF, nDOFE, nDOFX, &
    nE, nNodesE
  USE LinearAlgebraModule, ONLY: &
    MatrixMatrixMultiply
  USE MeshModule, ONLY: &
    MeshE, &
    NodeCoordinate
  USE ReferenceElementModuleE, ONLY: &
    WeightsE
  USE ReferenceElementModule, ONLY: &
    Weights_Q
  USE ReferenceElementModuleE_Lagrange, ONLY: &
    InterpMat_E
  USE ReferenceElementModule_Lagrange, ONLY: &
    InterpMat
  USE EquationOfStateModule_TABLE, ONLY: &
    ComputeElectronChemicalPotential_TABLE, &
    ComputeMuonChemicalPotential_TABLE, &
    ComputeProtonChemicalPotential_TABLE, &
    ComputeNeutronChemicalPotential_TABLE, &
    ComputeSpecificInternalEnergy_TABLE, &
    ComputeProtonMassFraction_TABLE, &
    ComputeNeutronMassFraction_TABLE, &
    ComputeHeavyMassFraction_TABLE, &
    ComputeHeavyMassNumber_TABLE, &
    ComputeElectronNeutrinoChemicalPotential_TABLE, &
    ComputeMuonNeutrinoChemicalPotential_TABLE, &
    ComputeMuonNeutrinoChemicalPotential_TABLE, &
    ComputeNeutronEffectiveMass_TABLE, &
    ComputeProtonEffectiveMass_TABLE, &
    ComputeNeutronEffectiveMass_TABLE, &
    ComputeProtonChemicalPotential_TABLE, &
    ComputeNeutronSelfEnergy_TABLE, &
    ComputeProtonSelfEnergy_TABLE
  USE OpacityModule_TABLE, ONLY: &
#ifdef MICROPHYSICS_WEAKLIB
    OS_EmAb, OS_Iso, OS_NES, OS_Pair, OS_Brem, &
    EmAb_T, Iso_T, NES_T, Pair_T, Brem_T, &
    NES_AT, Pair_AT, Brem_AT, &
    use_EC_table,             &
    OS_EmAb_EC_spec, EmAb_EC_spec_T, &
    OS_EmAb_EC_rate, EmAb_EC_rate_T, & 
    Ds_T, Ts_T, Ys_T, &
    Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, &
    EC_nE, EC_dE, EC_iE_max, EC_iNodeE_max, &
    EC_kfmin, EC_kfmax, &
    EC_a, EC_b, EC_ak, EC_bk, &
#endif
    LogEs_T, LogDs_T, LogTs_T, Ys_T, LogEtas_T, &
    C1, C2, C1_NuPair, C2_NuPair, &
    QueryOpacity_EmAb, &
    QueryOpacity_EmAb_Nucleon, &
    QueryOpacity_EmAb_Nuclei, &
    QueryOpacity_EmAb_Muon, &
    QueryOpacity_Iso, &
    QueryOpacity_NES, &
    QueryOpacity_Pair, &
    QueryOpacity_Brem, &
    QueryOpacity_NuPair, &
    QueryOpacity_NMS, QueryOpacity_LFE, QueryOpacity_LFC, QueryOpacity_IMD, &
    EmAb_Muon_Method, &
    nProcess_MuonOpac, iProcessList_MuonOpac
  USE RadiationFieldsModule, ONLY: &
    iNuE, iNuE_Bar, iNuM, iNuM_Bar, iNuT, iNuT_Bar, &
    LeptonNumber, iNu, iNu_Bar

#ifdef MICROPHYSICS_WEAKLIB

  ! --- weaklib modules ---

  USE wlOpacityTableModule, ONLY: &
    OpacityTableType
  USE wlInterpolationModule, ONLY: &
    LogInterpolateSingleVariable_3D_Custom,           &
    LogInterpolateSingleVariable_3D_Custom_Point,     &
    LogInterpolateSingleVariable_4D_Custom,           &
    LogInterpolateSingleVariable_4D_Custom_Point,     &
    LogInterpolateSingleVariable_1D3D_Custom,         &
    LogInterpolateSingleVariable_2D2D_Custom_Aligned, &
    SumLogInterpolateSingleVariable_2D2D_Custom_Aligned

  USE wlInterpolationUtilitiesModule, ONLY: &
    Index1D_Lin, &
    Index1D_Log, &
    GetIndexAndDelta_Lin, &
    GetIndexAndDelta_Log, &
    LinearInterp1D_1DArray_Point, &
    LinearInterp3D_3DArray_Point

  USE wlCalculateEmAbOpacityModule, ONLY: &
    ElasticAbsorptionOpacityNue, &
    ElasticAbsorptionOpacityNum, &
    CalculateHorowitzWeakMagRecoil
  USE wlEosConstantsModule, ONLY: &
    mn, mp, me, mmu, kmev
  USE wlSemiLeptonicOpacityModule2D, ONLY: &
    Opacity_CC_2D
#ifdef CC_INTEGRALS_4D
  USE wlSemiLeptonicOpacityModule4D, ONLY: &
    Opacity_CC_4D
#endif
  USE wlGeneralLeptonScatteringModuleThornadoInterface, ONLY: &
    CalculateAllPhout
  ! ----------------------------------------------

#endif

  USE ftorch

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ComputeNeutrinoOpacities_EC
  PUBLIC :: ComputeNeutrinoOpacities_EC_Vector
  PUBLIC :: ComputeNeutrinoOpacities_ES
  PUBLIC :: ComputeNeutrinoOpacities_ES_Vector
  PUBLIC :: ComputeNeutrinoOpacities_NES
  PUBLIC :: ComputeNeutrinoOpacityRates_NES
  PUBLIC :: ComputeNeutrinoOpacityRates_LinearCorrections_NES
  PUBLIC :: ComputeNeutrinoOpacities_Pair
  PUBLIC :: ComputeNeutrinoOpacityRates_Pair
  PUBLIC :: ComputeNeutrinoOpacityRates_LinearCorrections_Pair
  PUBLIC :: ComputeNeutrinoOpacities_NuPair
  PUBLIC :: ComputeNeutrinoOpacityRates_NuPair
  PUBLIC :: ComputeEquilibriumDistributions_Point
  PUBLIC :: ComputeEquilibriumDistributions
  PUBLIC :: ComputeEquilibriumDistributions_DG
  PUBLIC :: LimitEquilibriumDistributions_DG
  PUBLIC :: ComputeEquilibriumDistributionAndDerivatives
  PUBLIC :: ComputeNeutrinoOpacities_Brem
  PUBLIC :: ComputeNeutrinoOpacityRates_Brem
  PUBLIC :: ComputeNeutrinoOpacityRates_LinearCorrections_Brem
  PUBLIC :: FermiDirac
  PUBLIC :: dFermiDiracdT
  PUBLIC :: dFermiDiracdY

  PUBLIC :: ComputeNeutrinoOpacities_Muon
  PUBLIC :: ComputeNeutrinoOpacities_IND
  PUBLIC :: ComputeNeutrinoOpacityRates_MuonNLS
  PUBLIC :: ComputeNeutrinoOpacityRates_MuonLFEC
  PUBLIC :: ComputeNeutrinoOpacityRates_MuonIMD

  PUBLIC :: SetOpacityMask
  INTEGER, PARAMETER, PUBLIC :: nOp = 12
  INTEGER, PARAMETER, PUBLIC :: iOp_EmAb_Electron = 1
  INTEGER, PARAMETER, PUBLIC :: iOp_EmAb_Muon = 2
  INTEGER, PARAMETER, PUBLIC :: iOp_ECTable = 3
  INTEGER, PARAMETER, PUBLIC :: iOp_Iso = 4
  INTEGER, PARAMETER, PUBLIC :: iOp_NES = 5
  INTEGER, PARAMETER, PUBLIC :: iOp_Pair = 6
  INTEGER, PARAMETER, PUBLIC :: iOp_NuPair = 7
  INTEGER, PARAMETER, PUBLIC :: iOp_Brem = 8
  INTEGER, PARAMETER, PUBLIC :: iOp_NMS = 9
  INTEGER, PARAMETER, PUBLIC :: iOp_LFE = 10
  INTEGER, PARAMETER, PUBLIC :: iOp_LFC = 11
  INTEGER, PARAMETER, PUBLIC :: iOp_IMD = 12

  REAL(DP), PARAMETER :: Log1d100 = LOG( 1.0d100 )
  REAL(DP), PARAMETER :: UnitD    = Gram / Centimeter**3
  REAL(DP), PARAMETER :: UnitT    = Kelvin
  REAL(DP), PARAMETER :: UnitY    = One
  REAL(DP), PARAMETER :: UnitYe   = One
  REAL(DP), PARAMETER :: UnitYm   = One
  REAL(DP), PARAMETER :: UnitE    = MeV
  REAL(DP), PARAMETER :: UnitMn   = MeV
  REAL(DP), PARAMETER :: UnitMp   = MeV
  REAL(DP), PARAMETER :: UnitMe   = MeV
  REAL(DP), PARAMETER :: UnitMmu  = MeV
  REAL(DP), PARAMETER :: UnitEta  = One
  REAL(DP), PARAMETER :: UnitEC   = One / Centimeter
  REAL(DP), PARAMETER :: UnitEC2  = One / Kilometer
  REAL(DP), PARAMETER :: UnitES   = One / ( Centimeter * MeV**2 )
  REAL(DP), PARAMETER :: UnitNES  = One / ( Centimeter * MeV**3 )
  REAL(DP), PARAMETER :: UnitPair = One / ( Centimeter * MeV**3 )
  REAL(DP), PARAMETER :: UnitBrem = One / ( Centimeter * MeV**3 )

  REAL(DP), PARAMETER :: C_A      = -1.26d0/2.0d0 ! C_A from HR98
  REAL(DP), PARAMETER :: G_F      = 1.166d-11 ! G_F from HR98 in [MeV**-2]
  REAL(DP), PARAMETER :: nb_14    = AvogadroConstantMKS * 1d14
  REAL(DP), PARAMETER :: Brem_const = C_A**2 * G_F**2 * nb_14 &
                                    * hbarMeVs**2 * SpeedOfLightCGS**2 &
                                    / TwoPi**3 * UnitBrem

  REAL(dp), PARAMETER :: Alpha_Brem(3) = [ 1.0d0, 1.0d0, 28.d0/3.d0 ]
  INTEGER, PARAMETER  :: corr_num = 2

  REAL(dp), PARAMETER :: coeff = 2.0d0 &
                               * (Pi*SpeedOfLightCGS)**2 &
                               * hbarMeVs**3

  INTERFACE ComputeEquilibriumDistributions_DG
    MODULE PROCEDURE ComputeEquilibriumDistributions_DG_E
    MODULE PROCEDURE ComputeEquilibriumDistributions_DG_Z
  END INTERFACE ComputeEquilibriumDistributions_DG

  INTERFACE FermiDirac
    MODULE PROCEDURE FermiDirac_Scalar
    MODULE PROCEDURE FermiDirac_Vector
  END INTERFACE

  INTERFACE dFermiDiracdT
    MODULE PROCEDURE dFermiDiracdT_Scalar
    MODULE PROCEDURE dFermiDiracdT_Vector
  END INTERFACE

  INTERFACE dFermiDiracdY
    MODULE PROCEDURE dFermiDiracdY_Scalar
    MODULE PROCEDURE dFermiDiracdY_Vector
  END INTERFACE

CONTAINS


  SUBROUTINE ComputeEquilibriumDistributions_Point( E, D, T, Ye, Ym, f0, iSpecies )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- Equilibrium Neutrino Distributions (Single E,D,T,Y) ---

    REAL(DP), INTENT(in)  :: E
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    REAL(DP), INTENT(out) :: f0
    INTEGER,  INTENT(in)  :: iSpecies

    REAL(DP) :: M, Mnu, kT

    ! --- Compute Chemical Potentials ---

    kT = BoltzmannConstant * T

    IF (iSpecies == iNuE .OR. iSpecies == iNuE_Bar) THEN
      CALL ComputeElectronNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mnu )
      M = Mnu * LeptonNumber(iSpecies)
    ELSE IF (iSpecies == iNuM .OR. iSpecies == iNuM_Bar) THEN
      CALL ComputeMuonNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mnu )
      M = Mnu * LeptonNumber(iSpecies)
    ELSE
      M = Zero
    END IF

    f0 = FermiDirac( E, M, kT )

  END SUBROUTINE ComputeEquilibriumDistributions_Point


  SUBROUTINE ComputeEquilibriumDistributions &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0, OpacityMask_Option )

    ! --- Equilibrium Neutrino Distributions (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(out) :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: Mnue(iX_B:iX_E)
    REAL(DP) :: Mnum(iX_B:iX_E)
    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)
    REAL(DP) :: M, kT
    INTEGER  :: iE, iS, iX

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: f0, Mnue, Mnum ) &
    !$OMP MAP( to: E, D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( f0, Mnue, Mnum ) &
    !$ACC COPYIN( E, D, T, Ye, Ym )
#endif

    CALL ResolveOpacityMask(iX_B,iX_E,D,LocalOpacityMask,OpacityMask_Option)

    ! --- Compute Chemical Potentials ---

    CALL ComputeElectronNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mnue, &
             ChargedCurrentMask_Option = ElectronNeutrinoMuMask( LocalOpacityMask ) )
    CALL ComputeMuonNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mnum, &
             ChargedCurrentMask_Option = MuonNeutrinoMuMask( LocalOpacityMask ) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP PRIVATE( M, kT )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( M, kT )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( M, kT )
#endif
    
    DO iX = iX_B, iX_E
    DO iS = iS_B, iS_E
    DO iE = iE_B, iE_E

      kT = BoltzmannConstant * T(iX)
      IF (iS <= iNuE_Bar) THEN
        M = Mnue(iX) * LeptonNumber(iS)
      ELSE IF(iS == iNuM .OR. iS == iNuM_Bar) THEN
        M = Mnum(iX) * LeptonNumber(iS)
      ELSE 
        M = Zero
      END IF

      f0(iE,iS,iX) &
        = One / ( EXP( MIN( MAX( ( E(iE) - M ) / kT, - Log1d100 ), + Log1d100 ) ) + One )

    END DO
    END DO
    END DO
    !DO iS = iS_B, iS_E
      !DO iE = iE_B, iE_E
      !  WRITE(*,*)  'EQUI', iS, iE, E(iE) / UnitE, f0(iE,iS,1)
      !END DO
    !END DO
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Mnue, Mnum, E, D, T, Ye, Ym ) &
    !$OMP MAP( from: f0 )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( Mnue, Mnum, E, D, T, Ye, Ym ) &
    !$ACC COPYOUT( f0 )
#endif

  END SUBROUTINE ComputeEquilibriumDistributions


  SUBROUTINE LimitEquilibriumDistributions_DG &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, f0, f0_Max_Option )

    ! --- Equilibrium Neutrino Distributions (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)   , TARGET :: E(iE_B:iE_E)
    REAL(DP), INTENT(inout), TARGET :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in),  OPTIONAL :: f0_Max_Option

    REAL(DP), POINTER :: E_Q(:,:), f0_Q(:,:,:,:)

    REAL(DP), ALLOCATABLE :: f0_K(:,:,:)

    REAL(DP) :: N_K, V_K, f0_Min, f0_Max, f0_P, Min_K, Max_K, Theta
    INTEGER  :: iE, iS, iX, iNodeE, iP_E, nE, nS, nX

    IF ( PRESENT( f0_Max_Option ) ) THEN
      f0_Max = MIN( f0_Max_Option, One - EPSILON( One ) )
    ELSE
      f0_Max = One - EPSILON( One )
    ENDIF

    nE = ( iE_E - iE_B + 1 ) / nDOFE
    nS = ( iS_E - iS_B + 1 )
    nX = ( iX_E - iX_B + 1 )

    ALLOCATE( f0_K(nE,nS,nX) )

    ! --- Permute Data ---

    E_Q (1:nDOFE,1:nE)           => E (:)
    f0_Q(1:nDOFE,1:nE,1:nS,1:nX) => f0(:,:,:)

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: f0_K ) &
    !$OMP MAP( to: E, f0 )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( f0_K ) &
    !$ACC COPYIN( E, f0 )
#endif

    ! --- Cell Average of Equilibrium Distributions ---

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP PRIVATE( V_K, N_K )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( V_K, N_K ) &
    !$ACC PRESENT( WeightsE )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( V_K, N_K )
#endif
    DO iX = 1, nX
    DO iS = 1, nS
    DO iE = 1, nE

      V_K = Zero
      N_K = Zero

      DO iNodeE = 1, nDOFE
        V_K = V_K + WeightsE(iNodeE) * E_Q(iNodeE,iE)**2
        N_K = N_K + WeightsE(iNodeE) * E_Q(iNodeE,iE)**2 * f0_Q(iNodeE,iE,iS,iX)
      END DO

      f0_K(iE,iS,iX) = N_K / V_K

      IF( f0_K(iE,iS,iX) > f0_Max )THEN
        f0_K(iE,iS,iX) = f0_Max
        DO iNodeE = 1, nDOFE
          f0_Q(iNodeE,iE,iS,iX) = f0_Max
        END DO
      END IF

    END DO
    END DO
    END DO

    ! --- Limit Equilibrium Distributions ---

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP PRIVATE( f0_Min, Min_K, Max_K, Theta, f0_P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( f0_Min, Min_K, Max_K, Theta, f0_P )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( f0_Min, Min_K, Max_K, Theta, f0_P )
#endif
    DO iX = 1, nX
    DO iS = 1, nS
    DO iE = 1, nE

      IF( iE < nE ) THEN
        f0_Min = f0_K(iE+1,iS,iX)
      ELSE
        ! --- Estimate Cell Average in Outer Ghost Element ---
        f0_Min = f0_K(nE,iS,iX)**2 / f0_K(nE-1,iS,iX)
      END IF

      Max_K = f0_Max
      Min_K = f0_Min
      DO iP_E = 1, nDOFE+2
        f0_P = Zero
        DO iNodeE = 1, nDOFE
          f0_P = f0_P + InterpMat_E(iP_E,iNodeE) * f0_Q(iNodeE,iE,iS,iX)
        END DO
        Max_K = MAX( Max_K, f0_P )
        Min_K = MIN( Min_K, f0_P )
      END DO

      IF( Min_K < f0_Min .OR. Max_K > f0_Max )THEN

        Theta &
          = MIN( One, &
                 ABS((f0_Min-f0_K(iE,iS,iX))/(Min_K-f0_K(iE,iS,iX)+SqrtTiny)), &
                 ABS((f0_Max-f0_K(iE,iS,iX))/(Max_K-f0_K(iE,iS,iX)+SqrtTiny)) )

        DO iNodeE = 1, nDOFE
          f0_Q(iNodeE,iE,iS,iX) &
            = ( One - Theta ) * f0_K(iE,iS,iX) &
              +       Theta   * f0_Q(iNodeE,iE,iS,iX)
        END DO

      END IF

    END DO
    END DO
    END DO
    !DO iS = iS_B, iS_E
    !  DO iE = iE_B, iE_E
    !    WRITE(*,*)  'LIMIT', iS, iE, E(iE) / UnitE, f0(iE,iS,1)
    !  END DO
    !END DO
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: f0_K, E ) &
    !$OMP MAP( from: f0 )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( f0_K, E ) &
    !$ACC COPYOUT( f0 )
#endif

  END SUBROUTINE LimitEquilibriumDistributions_DG


  SUBROUTINE ComputeEquilibriumDistributions_DG_E &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0, f0_Max_Option )

    ! --- Equilibrium Neutrino Distributions (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(out) :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in), OPTIONAL :: f0_Max_Option

    REAL(DP) :: f0_Max

    IF ( PRESENT( f0_Max_Option ) ) THEN
      f0_Max = MIN( f0_Max_Option, One - EPSILON( One ) )
    ELSE
      f0_Max = One - EPSILON( One )
    ENDIF

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: f0 ) &
    !$OMP MAP( to: E, D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( f0 ) &
    !$ACC COPYIN( E, D, T, Ye, Ym )
#endif

    CALL ComputeEquilibriumDistributions &
           ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0 )

    CALL LimitEquilibriumDistributions_DG &
           ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, f0, f0_Max )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: E, D, T, Ye, Ym ) &
    !$OMP MAP( from: f0 )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( E, D, T, Ye, Ym ) &
    !$ACC COPYOUT( f0 )
#endif

  END SUBROUTINE ComputeEquilibriumDistributions_DG_E


  SUBROUTINE ComputeEquilibriumDistributions_DG_Z &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, SqrtGm, f0, f0_Max_Option )

    INTEGER,  INTENT(in)          :: iE_B, iE_E
    INTEGER,  INTENT(in)          :: iS_B, iS_E
    INTEGER,  INTENT(in)          :: iX_B, iX_E
    REAL(DP), INTENT(in) , TARGET :: E (iE_B:iE_E)
    REAL(DP), INTENT(in) , TARGET :: D                     (iX_B:iX_E)
    REAL(DP), INTENT(in) , TARGET :: T                     (iX_B:iX_E)
    REAL(DP), INTENT(in) , TARGET :: Ye                    (iX_B:iX_E)
    REAL(DP), INTENT(in) , TARGET :: Ym                    (iX_B:iX_E)
    REAL(DP), INTENT(in) , TARGET :: SqrtGm                (iX_B:iX_E)
    REAL(DP), INTENT(out), TARGET :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in), OPTIONAL:: f0_Max_Option

    REAL(DP), PARAMETER :: f0_Min = SqrtTiny
    REAL(DP), PARAMETER :: EXPP   = EXP( + One )
    REAL(DP), PARAMETER :: EXPM   = EXP( - One )

    INTEGER  :: nE, nX, nS
    INTEGER  :: iE, iX, iS, iS0, iP
    INTEGER  :: iNodeE, iNodeX, iNodeZ
    REAL(DP) :: kT, M, Exponent, N_K, V_K, f0_P
    REAL(DP) :: Min_K, Max_K, Theta, f0_Max
    REAL(DP), POINTER :: E_Q(:,:), D_Q(:,:), T_Q(:,:)
    REAL(DP), POINTER :: Mnue_Q(:,:), Mnum_Q(:,:), SqrtGm_Q(:,:)
    REAL(DP), ALLOCATABLE, TARGET :: Mnue(:)
    REAL(DP), ALLOCATABLE, TARGET :: Mnum(:)
    REAL(DP), ALLOCATABLE :: Tau_Q(:,:,:), f0_K(:,:,:), f0_Q(:,:,:,:)

    IF ( PRESENT( f0_Max_Option ) ) THEN
      f0_Max = MIN( f0_Max_Option, One - EPSILON( One ) )
    ELSE
      f0_Max = One - EPSILON( One )
    ENDIF

    nE = (iE_E-iE_B+1)/nDOFE ! --- Number of energy  elements
    nX = (iX_E-iE_B+1)/nDOFX ! --- Number of spatial elements
    nS = (iS_E-iS_B+1)       ! --- Number of species

    ALLOCATE( Mnue(iX_B:iX_E) )
    ALLOCATE( Mnum(iX_B:iX_E) )
    ALLOCATE( Tau_Q(nDOFE*nDOFX,nE,nX) )
    ALLOCATE( f0_K(nE,nS,nX) )
    ALLOCATE( f0_Q(nDOFE*nDOFX,nE,nS,nX) )

    ! --- Compute Chemical Potentials ---

    CALL ComputeElectronNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mnue )
    CALL ComputeMuonNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mnum )

    E_Q   (1:nDOFE,1:nE) => E   (:)
    D_Q   (1:nDOFX,1:nX) => D   (:)
    T_Q   (1:nDOFX,1:nX) => T   (:)
    Mnue_Q(1:nDOFX,1:nX) => Mnue(:)
    Mnum_Q(1:nDOFX,1:nX) => Mnum(:)

    SqrtGm_Q(1:nDOFX,1:nX) => SqrtGm(:)

    ! --- Compute Fermi-Dirac Distribution in Elements ---

    DO iX = 1, nX
    DO iS = iS_B, iS_E
    DO iE = 1, nE

      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        kT = BoltzmannConstant * T_Q(iNodeX,iX)

        iNodeZ = (iNodeX-1) * nDOFE + iNodeE

        kT = BoltzmannConstant * T_Q(iNodeX,iX)
        IF(iS <= iNuE_Bar) THEN
          M = Mnue_Q(iNodeX,iX) * LeptonNumber(iS)
        ELSE IF (iS == iNuM .OR. iS == iNuM_Bar) THEN
          M = Mnum_Q(iNodeX,iX) * LeptonNumber(iS)
        ELSE 
          M = Zero
        END IF

        Exponent &
          = MIN( MAX( ( E_Q(iNodeE,iE) - M ) / kT, - Log1d100 ), Log1d100 )

        f0_Q(iNodeZ,iE,iS,iX) = One / ( EXP( Exponent ) + One )

      END DO
      END DO

    END DO
    END DO
    END DO

    ! --- Energy-Position Space Volume Jacobian ---

    DO iX = 1, nX
    DO iE = 1, nE

      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        iNodeZ = (iNodeX-1) * nDOFE + iNodeE

        Tau_Q(iNodeZ,iE,iX) = E_Q(iNodeE,iE)**2 * SqrtGm_Q(iNodeX,iX)

      END DO
      END DO

    END DO
    END DO

    ! --- Cell Average of Equilibrium Distribution ---

    DO iX = 1, nX
    DO iS = 1, nS
    DO iE = 1, nE

      V_K = Zero
      N_K = Zero

      DO iNodeZ = 1, nDOFE * nDOFX

        V_K = V_K + Weights_Q(iNodeZ) * Tau_Q(iNodeZ,iE,iX)
        N_K = N_K + Weights_Q(iNodeZ) * Tau_Q(iNodeZ,iE,iX) &
                      * f0_Q(iNodeZ,iE,iS,iX)

      END DO

      f0_K(iE,iS,iX) = MAX( MIN( N_K / V_K, f0_Max ), f0_Min )

    END DO
    END DO
    END DO

    ! --- Apply Bound-Enforcing Limiter to Equilibrium Distribution ---

    DO iX = 1, nX
    DO iS = 1, nS
    DO iE = 1, nE

      Max_K = MIN( f0_Max, f0_K(iE,iS,iX) * EXPP )
      Min_K = MAX( f0_Min, f0_K(iE,iS,iX) * EXPM )
      DO iP = 1, SIZE( InterpMat, 1 )
        f0_P = Zero
        DO iNodeZ = 1, nDOFE * nDOFX
          f0_P = f0_P + InterpMat(iP,iNodeZ) * f0_Q(iNodeZ,iE,iS,iX)
        END DO
        Max_K = MAX( Max_K, f0_P )
        Min_K = MIN( Min_K, f0_P )
      END DO

      IF( Min_K < f0_Min .OR. Max_K > f0_Max )THEN

        Theta &
          = MIN( One, &
                 ABS((f0_Min-f0_K(iE,iS,iX))/(Min_K-f0_K(iE,iS,iX)+SqrtTiny)), &
                 ABS((f0_Max-f0_K(iE,iS,iX))/(Max_K-f0_K(iE,iS,iX)+SqrtTiny)) )

        Theta = ( One - 1.0d-2 ) * Theta

        DO iNodeZ = 1, nDOFE * nDOFX

          f0_Q(iNodeZ,iE,iS,iX) &
            = ( One - Theta ) * f0_K(       iE,iS,iX) &
              +       Theta   * f0_Q(iNodeZ,iE,iS,iX)

        END DO

      END IF

    END DO
    END DO
    END DO

    ! --- Permute for Output ---

    DO iX = 1, nX
    DO iS = 1, nS
    DO iE = 1, nE

      DO iNodeX = 1, nDOFX
      DO iNodeE = 1, nDOFE

        iNodeZ = (iNodeX-1) * nDOFE + iNodeE

        f0((iE-1)*nDOFE+iNodeE,iS,(iX-1)*nDOFX+iNodeX) &
          = f0_Q(iNodeZ,iE,iS,iX)

      END DO
      END DO

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeEquilibriumDistributions_DG_Z


  SUBROUTINE ComputeEquilibriumDistributionAndDerivatives &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0, df0dY, df0dU )

    ! --- Equilibrium Neutrino Distributions (Multiple D,T,Ye,Ym) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(out) :: f0   (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: df0dY(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: df0dU(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP), ALLOCATABLE :: Me(:), dMedT(:), dMedYe(:), dMedYm(:), dMedD(:)
    REAL(DP), ALLOCATABLE :: Mm(:), dMmdT(:), dMmdYe(:), dMmdYm(:), dMmdD(:)
    REAL(DP), ALLOCATABLE :: Mp(:), dMpdT(:), dMpdYe(:), dMpdYm(:), dMpdD(:)
    REAL(DP), ALLOCATABLE :: Mn(:), dMndT(:), dMndYe(:), dMndYm(:), dMndD(:)
    REAL(DP), ALLOCATABLE :: U (:), dUdT (:), dUdY  (:), dUdYe (:), dUdYm(:), dUdD(:)
    REAL(DP) :: Mnu, dMnudT, dMnudY

    REAL(DP) :: kT, df0dT_Y, df0dY_T
    INTEGER  :: iE, iS, iX

    ALLOCATE( Me(iX_B:iX_E), dMedT(iX_B:iX_E), dMedYe(iX_B:iX_E), dMedYm(iX_B:iX_E), dMedD(iX_B:iX_E) )
    ALLOCATE( Mm(iX_B:iX_E), dMmdT(iX_B:iX_E), dMmdYe(iX_B:iX_E), dMmdYm(iX_B:iX_E), dMmdD(iX_B:iX_E) )
    ALLOCATE( Mp(iX_B:iX_E), dMpdT(iX_B:iX_E), dMpdYe(iX_B:iX_E), dMpdYm(iX_B:iX_E), dMpdD(iX_B:iX_E) )
    ALLOCATE( Mn(iX_B:iX_E), dMndT(iX_B:iX_E), dMndYe(iX_B:iX_E), dMndYm(iX_B:iX_E), dMndD(iX_B:iX_E) )
    ALLOCATE( U (iX_B:iX_E), dUdT (iX_B:iX_E), dUdY  (iX_B:iX_E), dUdD  (iX_B:iX_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: Me,  dMedT,  dMedYe, dMedYm, dMedD, &
    !$OMP             Mm,  dMmdT,  dMmdYe, dMmdYm, dMmdD, &
    !$OMP             Mp,  dMpdT,  dMpdYe, dMpdYm, dMpdD, &
    !$OMP             Mn,  dMndT,  dMndYe, dMndYm, dMndD, &
    !$OMP             U,   dUdT,   dUdY, dUdD,     &
    !$OMP             f0,  df0dY, df0dU )          &
    !$OMP MAP( to: E, D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( Me,  dMedT,  dMedYe, dMedYm, dMedD, &
    !$ACC         Mm,  dMmdT,  dMmdYe, dMmdYm, dMmdD, &    
    !$ACC         Mp,  dMpdT,  dMpdYe, dMpdYm, dMpdD, &
    !$ACC         Mn,  dMndT,  dMndYe, dMndYm, dMndD, &
    !$ACC         U,   dUdT,   dUdY, dUdD,     &
    !$ACC         f0,  df0dY, df0dU )          &
    !$ACC COPYIN( E, D, T, Ye, Ym )
#endif

    ! --- Compute Chemical Potentials ---

    CALL ComputeElectronChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Me, dMedD, dMedT, dMedYe, dMedYm )
    
    CALL ComputeMuonChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mm, dMmdD, dMmdT, dMmdYe, dMmdYm )

    CALL ComputeProtonChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mp, dMpdD, dMpdT, dMpdYe, dMpdYm )

    CALL ComputeNeutronChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Mn, dMndD, dMndT, dMndYe, dMndYm )

    CALL ComputeSpecificInternalEnergy_TABLE &
           ( D, T, Ye, Ym, U,  dUdD,  dUdT,  dUdYe,  dUdYm  )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP PRIVATE( kT, Mnu, dMnudT, dMnudY, &
    !$OMP          df0dT_Y, df0dY_T )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( kT, Mnu, dMnudT, dMnudY, &
    !$ACC          df0dT_Y, df0dY_T )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( kT, Mnu, dMnudT, dMnudY, &
    !$OMP          df0dT_Y, df0dY_T )
#endif
    DO iX = iX_B, iX_E
    DO iS = iS_B, iS_E
    DO iE = iE_B, iE_E

      kT = BoltzmannConstant * T(iX)

      IF ( iS == iNuE .OR. iS == iNuE_Bar ) THEN
        Mnu    = ( ( Me   (iX)  + Mp   (iX)  ) - Mn   (iX)  ) * LeptonNumber(iS)
        dMnudT = ( ( dMedT(iX)  + dMpdT(iX)  ) - dMndT(iX)  ) * LeptonNumber(iS)
        dMnudY = ( ( dMedYe(iX) + dMpdYe(iX) ) - dMndYe(iX) ) * LeptonNumber(iS)
      ELSE IF ( iS == iNuM .OR. iS == iNuM_Bar ) THEN
        Mnu    = ( ( Mm   (iX)  + Mp   (iX)  ) - Mn   (iX)  ) * LeptonNumber(iS)
        dMnudT = ( ( dMmdT(iX)  + dMpdT(iX)  ) - dMndT(iX)  ) * LeptonNumber(iS)
        dMnudY = ( ( dMmdYm(iX) + dMpdYm(iX) ) - dMndYm(iX) ) * LeptonNumber(iS)
      ELSE 
        Mnu    = Zero
        dMnudT = Zero
        dMnudY = Zero
      END IF

      f0(iE,iS,iX) = FermiDirac   ( E(iE), Mnu, kT )
      df0dT_Y      = dFermiDiracdT( E(iE), Mnu, kT, dMnudT, T(iX) ) ! Constant T
      df0dY_T      = dFermiDiracdY( E(iE), Mnu, kT, dMnudY, T(iX) ) ! Constant Y

      df0dU(iE,iS,iX) = df0dT_Y / dUdT(iX)
      df0dY(iE,iS,iX) = df0dY_T - df0dU(iE,iS,iX) * dUdY(iX)

    END DO
    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Me,  dMedT,  dMedYe, dMedYm, dMedD, &
    !$OMP               Mm,  dMmdT,  dMmdYe, dMmdYm, dMmdD, &
    !$OMP               Mp,  dMpdT,  dMpdYe, dMpdYm, dMpdD, &
    !$OMP               Mn,  dMndT,  dMndYe, dMndYm, dMndD, &
    !$OMP               U,   dUdT,   dUdY, dUdD, &
    !$OMP               E, D, T, Ye, Ym ) &
    !$OMP MAP( from: f0, df0dU, df0dY )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( Me,  dMedT,  dMedYe, dMedYm, dMedD, &
    !$ACC         Mm,  dMmdT,  dMmdYe, dMmdYm, dMmdD, &
    !$ACC         Mp,  dMpdT,  dMpdYe, dMpdYm, dMpdD, &
    !$ACC         Mn,  dMndT,  dMndYe, dMndYm, dMndD, &
    !$ACC         U,   dUdT,   dUdY, dUdD, &
    !$ACC         E, D, T, Ye, Ym ) &
    !$ACC COPYOUT( f0, df0dU, df0dY )
#endif

  END SUBROUTINE ComputeEquilibriumDistributionAndDerivatives


  SUBROUTINE ComputeNeutrinoOpacities_EC &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0, opEC, &
      T_old, Ye_old, Ym_old, &
      OpacityMask_Option )

    ! --- Electron Capture Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in), OPTIONAL, TARGET :: T_old (iX_B:iX_E)
    REAL(DP), INTENT(in), OPTIONAL, TARGET :: Ye_old(iX_B:iX_E)
    REAL(DP), INTENT(in), OPTIONAL, TARGET :: Ym_old(iX_B:iX_E)

    REAL(DP) :: LogE_P
    REAL(DP) :: LogD_P, LogT_P
    REAL(DP) :: E_P, D_P, T_P, Ye_P, Ym_P
    INTEGER  :: iE, iS, iX

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA             &
    !$OMP MAP( to:    E, D, T, Ye, Ym ) &
    !$OMP MAP( alloc: opEC )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA                  &
    !$ACC COPYIN( E, D, T, Ye, Ym ) &
    !$ACC CREATE( opEC )
#endif

    IF ( iS_B <= iNuE .AND. iS_E >= iNuE_Bar ) THEN

      ! do EmAb on nucleons first
      CALL ComputeNeutrinoOpacities_EC_NuE_Nucleons &
             ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, &
               E, D, T, Ye, Ym, f0, opEC, &
             OpacityMask_Option = OpacityMask_Option )

      CALL ComputeNeutrinoOpacities_EC_NuE_Nucleons_NN &
              ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, &
                E, D, T, Ye, Ym, f0, opEC )

      ! now add contribution from EC on heavy nuclei
      IF ( use_EC_table > 0 ) THEN

        CALL ComputeNeutrinoOpacities_EC_NuE_Nuclei &
              ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, &
                E, D, T, Ye, Ym, f0, opEC, &
                T_old = T_old, Ye_old = Ye_old, Ym_old = Ym_old, &
             OpacityMask_Option = OpacityMask_Option )

      END IF

    END IF

    IF ( iS_B <= iNuM .AND. iS_E >= iNuM_Bar ) THEN

      CALL ComputeNeutrinoOpacities_EC_NuM_Nucleons &
             ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, &
               E, D, T, Ye, Ym, opEC, &
             OpacityMask_Option = OpacityMask_Option )

    END IF

    IF ( iS_B <= iNuT .AND. iS_E >= iNuT_Bar ) THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3)
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3)
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO COLLAPSE(3)
#endif
      DO iX = iX_B, iX_E
      DO iS = iNuT, iNuT_Bar
      DO iE = iE_B, iE_E
        opEC(iE,iS,iX) = Zero
      END DO
      END DO
      END DO
    END IF

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA                &
    !$OMP MAP (release: E, D, T, Ye, Ym ) &
    !$OMP MAP (from: opEC )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA                 &
    !$ACC DELETE (E, D, T, Ye, Ym ) &
    !$ACC COPYOUT ( opEC )
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( from: opEC )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYOUT( opEC )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX = iX_B, iX_E
    DO iS = iS_B, iS_E
    DO iE = iE_B, iE_E
      opEC(iE,iS,iX) = Zero
    END DO
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_EC


  SUBROUTINE ComputeNeutrinoOpacities_EC_NuE_Nucleons &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0, opEC, &
      OpacityMask_Option )

    ! --- Electron Capture Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: LogE_P
    REAL(DP) :: LogD_P, LogT_P
    REAL(DP) :: E_P, D_P, T_P, Yp_P
    INTEGER  :: iE, iS, iX

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( LogE_P, LogD_P, LogT_P, Yp_P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( LogE_P, LogD_P, LogT_P, Yp_P )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( LogE_P, LogD_P, LogT_P, Yp_P )
#endif
    DO iX = iX_B, iX_E
    DO iS = iNuE, iNuE_Bar
    DO iE = iE_B, iE_E

      IF ( LocalOpacityMask(iOp_EmAb_Electron,iX) ) THEN

        LogE_P = LOG10( E(iE) / UnitE )

        LogD_P = LOG10( D(iX)  / UnitD )
        LogT_P = LOG10( T(iX)  / UnitT )
        Yp_P   = Ye(iX) / UnitY + Ym(iX) / UnitY

        CALL LogInterpolateSingleVariable_4D_Custom_Point &
                ( LogE_P , LogD_P , LogT_P , Yp_P, &
                  LogEs_T, LogDs_T, LogTs_T, Ys_T, &
                  OS_EmAb(iS), EmAb_T(:,:,:,:,iS), opEC(iE,iS,iX) )

        opEC(iE,iS,iX) = opEC(iE,iS,iX) * UnitEC
        opEC(iE,iS,iX) = opEC(iE,iS,iX)/(1.d0-f0(iE,iS,iX))

      ELSE

        opEC(iE,iS,iX) = Zero

      END IF

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacities_EC_NuE_Nucleons

    SUBROUTINE ComputeNeutrinoOpacities_EC_NuE_Nucleons_NN &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0, opEC)

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    INTEGER :: nE, nX, nPts, p, iE, iS, iX
    REAL(dp), ALLOCATABLE :: E_flat(:), D_flat(:), T_flat(:), Ye_flat(:), opEC_flat(:)
    REAL(dp), ALLOCATABLE, TARGET :: in_data(:,:), out_data(:,:)
    TYPE(torch_model) :: model
    TYPE(torch_tensor) :: in_t(1), out_t(1)

    REAL(dp), PARAMETER :: enu_min     = -0.9999999999985965_dp,  enu_max     = 2.476395989481837_dp     ! log10(E_nu / MeV)                                                    
    REAL(dp), PARAMETER :: dens_min    =  3.220249080306974_dp,   dens_max    = 15.500249076212768_dp    ! log10(rho / g cm^-3)                                                 
    REAL(dp), PARAMETER :: temp_min    =  9.064627275461664_dp,   temp_max    = 12.264627277527481_dp    ! log10(T / K)                                                         
    REAL(dp), PARAMETER :: ye_min      =  0.01_dp,                ye_max      = 0.6_dp
    REAL(dp), PARAMETER :: opacity_min = -100.0_dp,               opacity_max = 1.9204253856767297_dp    ! log10(chi + 1e-100)   

    nE = iE_E - iE_B + 1
    nX = iX_E - iX_B + 1
    nPts = nE * nX
    
    ALLOCATE( E_flat(nPts), D_flat(nPts), T_flat(nPts), Ye_flat(nPts), opEC_flat(nPts) )
    ALLOCATE( in_data(nPts,4), out_data(nPts,1) )

    p=0
    DO iX = iX_B, iX_E
    DO iE = iE_B, iE_E
        p = p+1
        E_flat(p)  = E(iE) / UnitE
	      D_flat(p)  = D(iX) / UnitD
	      T_flat(p)  = T(iX) / UnitT
	      Ye_flat(p) = Ye(iX) / UnitY
    END DO
    END DO

    ! --- min-max scale inputs (column order enu, dens, temp, ye) ---                                                                                                         
    in_data(:,1) = ( LOG10(E_flat)  - enu_min  ) / ( enu_max  - enu_min  )
    in_data(:,2) = ( LOG10(D_flat)  - dens_min ) / ( dens_max - dens_min )
    in_data(:,3) = ( LOG10(T_flat)  - temp_min ) / ( temp_max - temp_min )
    in_data(:,4) = ( Ye_flat        - ye_min   ) / ( ye_max   - ye_min   )

    CALL torch_model_load( model, 'model_trace.pt', torch_kCPU )
    
    CALL torch_tensor_from_array( in_t(1),  in_data,  torch_kCPU )
    CALL torch_tensor_from_array( out_t(1), out_data, torch_kCPU )

    CALL torch_model_forward( model, in_t, out_t )

    ! --- undo min-max, then log10 ---                                                                                                                                        
    opEC_flat = 10.0_dp ** ( out_data(:,1) * ( opacity_max - opacity_min ) + opacity_min )

    CALL torch_tensor_delete( in_t(1) )
    CALL torch_tensor_delete( out_t(1) )
    CALL torch_delete( model )

    opEC(iE_B:iE_E,iNuE,iX_B:iX_E) = RESHAPE( opEC_flat, [ nE, nX ] ) * UnitEC
    opEC(iE_B:iE_E,iNuE,iX_B:iX_E) = opEC(iE_B:iE_E,iNuE,iX_B:iX_E)/(1.d0-f0(iE_B:iE_E,iNuE,iX_B:iX_E))

    DEALLOCATE( E_flat, D_flat, T_flat, Ye_flat, opEC_flat )
    DEALLOCATE( in_data, out_data )

  END SUBROUTINE ComputeNeutrinoOpacities_EC_NuE_Nucleons_NN

  SUBROUTINE ComputeNeutrinoOpacities_EC_NuE_Nuclei &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, f0, opEC, &
      T_old, Ye_old, Ym_old, &
      OpacityMask_Option )

    ! --- Electron Capture Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in), TARGET :: T(iX_B:iX_E)
    REAL(DP), INTENT(in), TARGET :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in), TARGET :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: f0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in), TARGET, OPTIONAL :: T_old (iX_B:iX_E)
    REAL(DP), INTENT(in), TARGET, OPTIONAL :: Ye_old(iX_B:iX_E)
    REAL(DP), INTENT(in), TARGET, OPTIONAL :: Ym_old(iX_B:iX_E)

    REAL(DP), POINTER :: T0(:), Ye0(:), Ym0(:)

    REAL(DP) :: D_P, T_P, Ye_P, T0_P, Ye0_P, Ym0_P
    INTEGER  :: iE, iX

    REAL(dp) :: E_node
    REAL(dp) :: dE_node, dspec_fine, dEC_T
    REAL(dp) :: loctot
    REAL(dp) :: Xnuc

    INTEGER  :: iE1, iNodeE1, iE2
    INTEGER  :: iD, iT, iY
    REAL(dp) :: dD, dT, dY
    REAL(dp) :: a, b, f_a, f_b

    REAL(dp), DIMENSION(:),   ALLOCATABLE :: Xh, Ah, Ah_old, EC_rate
    REAL(dp), DIMENSION(:,:), ALLOCATABLE :: spec_nodes, spec_fine
    REAL(dp), DIMENSION(:,:), ALLOCATABLE :: spec_elements, spec_elements_nodes

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

    IF( PRESENT ( T_old ) ) THEN
      T0 => T_old(iX_B:iX_E)
    ELSE
      T0 => T(iX_B:iX_E)
    END IF

    IF( PRESENT ( Ye_old ) ) THEN
      Ye0 => Ye_old(iX_B:iX_E)
    ELSE
      Ye0 => Ye(iX_B:iX_E)
    END IF

    IF( PRESENT ( Ym_old ) ) THEN
      Ym0 => Ym_old(iX_B:iX_E)
    ELSE
      Ym0 => Ym(iX_B:iX_E)
    END IF

    ALLOCATE( Xh     (iX_B:iX_E) )
    ALLOCATE( Ah     (iX_B:iX_E) )
    ALLOCATE( Ah_old (iX_B:iX_E) )
    ALLOCATE( EC_rate(iX_B:iX_E) )

    ALLOCATE( spec_nodes         (iE_B:iE_E,iX_B:iX_E) )
    ALLOCATE( spec_fine          (EC_nE,    iX_B:iX_E) )
    ALLOCATE( spec_elements      (nE,       iX_B:iX_E) )
    ALLOCATE( spec_elements_nodes(nE,       iX_B:iX_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: f0 ) &
    !$OMP MAP( alloc: T0, Ye0, Ym0, &
    !$OMP             Xh, Ah, Ah_old, EC_rate, & 
    !$OMP             spec_nodes, spec_elements,      &
    !$OMP             spec_elements_nodes, spec_fine )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC COPYIN( f0 ) &    
    !$ACC CREATE( T0, Ye0, Ym0, &
    !$ACC         Xh, Ah, Ah_old, EC_rate, &
    !$ACC         spec_nodes, spec_elements, &
    !$ACC         spec_elements_nodes, spec_fine )
#endif

    ! --- Compute heavy mass fraction and number ---

    CALL ComputeHeavyMassFraction_TABLE( D, T , Ye , Ym , Xh )
    CALL ComputeHeavyMassNumber_TABLE  ( D, T , Ye , Ym , Ah )
    CALL ComputeHeavyMassNumber_TABLE  ( D, T0, Ye0, Ym0, Ah_old )

    ASSOCIATE &
      ( CenterE => MeshE % Center, &
        WidthE  => MeshE % Width, &
        NodesE  => MeshE % Nodes )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP MAP( to: CenterE, WidthE, NodesE ) &
    !$OMP PRIVATE( D_P, T_P, Ye_P, T0_P, Ye0_P, Xnuc, loctot, &
    !$OMP          dspec_fine, dEC_T, dE_node, E_node, &
    !$OMP          iE, iE1, iE2, iNodeE1, a, b, f_a, f_b, &
    !$OMP          iD, iT, iY, dD, dT, dY )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC COPYIN ( CenterE, WidthE, NodesE ) &
    !$ACC PRIVATE( D_P, T_P, Ye_P, T0_P, Ye0_P, Xnuc, loctot, &
    !$ACC          dspec_fine, dEC_T, dE_node, E_node, &
    !$ACC          iE, iE1, iE2, iNodeE1, a, b, f_a, f_b, &
    !$ACC          iD, iT, iY, dD, dT, dY ) &
    !$ACC PRESENT( Xh, Ah, Ah_old, T0, Ye0, EC_rate, OS_EmAb_EC_rate, &
    !$ACC          OS_EmAb_EC_spec, EmAb_EC_spec_T, WeightsE,         &
    !$ACC          f0, EC_nE, EC_dE, EC_iE_max, EC_iNodeE_max,        &
    !$ACC          Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO &
    !$OMP PRIVATE( D_P, T_P, Ye_P, T0_P, Ye0_P, Xnuc, loctot, &
    !$OMP          dspec_fine, dEC_T, dE_node, E_node, &
    !$OMP          iE, iE1, iE2, iNodeE1, a, b, f_a, f_b, &
    !$OMP          iD, iT, iY, dD, dT, dY )
#endif
    DO iX = iX_B, iX_E

      IF ( LocalOpacityMask(iOp_ECTable,iX) ) THEN

        D_P  = D (iX) / UnitD
        T_P  = T (iX) / UnitT
        Ye_P = Ye(iX) / UnitY

        ! If T_old and Ye_old were present, use the old state to
        ! calculate the interpolation indices, otherwise the
        ! current state is used, ie T0 = T, Ye0 = Ye
        T0_P  = T0 (iX) / UnitT
        Ye0_P = Ye0(iX) / UnitY

        IF (      D_P   <= Ds_EC_T(1) .OR. D_P   >= Ds_EC_T(SIZE(Ds_EC_T)) &
             .OR. T0_P  <= Ts_EC_T(1) .OR. T0_P  >= Ts_EC_T(SIZE(Ts_EC_T)) &
             .OR. Ye0_P <= Ys_EC_T(1) .OR. Ye0_P >= Ys_EC_T(SIZE(Ys_EC_T)) &
             .OR. Ah_old(iX) <= 40.0d0 ) CYCLE

        ! Determine indices for D, T, Ye using old state
        iD = Index1D_Log( D_P  , Ds_EC_T )
        iT = Index1D_Log( T0_P , Ts_EC_T )
        iY = Index1D_Lin( Ye0_P, Ys_EC_T )

        ! Use new state to calculate interpolation weights
        dD = LOG10( D_P / Ds_EC_T(iD) ) / LOG10( Ds_EC_T(iD+1) / Ds_EC_T(iD) )
        dT = LOG10( T_P / Ts_EC_T(iT) ) / LOG10( Ts_EC_T(iT+1) / Ts_EC_T(iT) )
        dY = ( Ye_P - Ys_EC_T(iY) ) / ( Ys_EC_T(iY+1) - Ys_EC_T(iY) )

        CALL LinearInterp3D_3DArray_Point &
             ( iD, iT, iY, dD, dT, dY, &
               OS_EmAb_EC_rate(iNuE), EmAb_EC_rate_T, &
               EC_rate(iX) )

        loctot = 0.0d0
        DO iE = 1, EC_nE

          CALL LinearInterp3D_3DArray_Point &
              ( iD, iT, iY, dD, dT, dY, &
                OS_EmAb_EC_spec(iNuE), EmAb_EC_spec_T(:,:,:,iE), &
                spec_fine(iE,iX) )

          loctot = loctot + spec_fine(iE,iX) * EC_dE

        END DO

        DO iE = iE_B, iE_E
          spec_nodes(iE,iX) = 0.0d0
        END DO

        DO iE = 1, nE
          spec_elements(iE,iX) = 0.0d0
          spec_elements_nodes(iE,iX) = 0.0d0
        END DO

        !renormalise interpolated fine energy grid spectrum to 1
        DO iE = 1, EC_nE
          spec_fine(iE,iX) = spec_fine(iE,iX) / loctot
        END DO
      
        !calculate spectrum in elements from interpolated fine spectrum 
        DO iE1 = 1, EC_iE_max
          loctot = 0.0d0
          DO iNodeE1 = 1, nNodesE
            iE = (iE1-1) * nNodesE + iNodeE1
            IF ( iE <= EC_iNodeE_max ) THEN
              E_node = NodeCoordinate( CenterE(iE1), WidthE(iE1), NodesE(iNodeE1) ) / UnitE

              iE2 = FLOOR(E_node/EC_dE) + 1

              dspec_fine = spec_fine(iE2+1,iX) - spec_fine(iE2,iX)
              dEC_T      = Es_EC_T  (iE2+1   ) - Es_EC_T  (iE2   ) ! AH: is this just EC_dE?
              dE_node    = E_node              - Es_EC_T  (iE2   )

              spec_nodes(iE,iX) = spec_fine(iE2,iX) + dspec_fine * dE_node / dEC_T

              loctot = loctot &
                     + spec_nodes(iE,iX) * ( WidthE(iE1) / UnitE ) * WeightsE(iNodeE1)

              spec_nodes(iE,iX) = spec_nodes(iE,iX) / E_node**2
            END IF
          END DO
          spec_elements_nodes(iE1,iX) = loctot
        END DO

        !integrate fine spectrum over elements for renormlisation
        DO iE = 1, EC_iE_max

          IF ( EC_kfmin(iE) >= EC_kfmax(iE) ) THEN

            a = EC_a(iE,1)
            b = EC_b(iE,2)

            f_a =  spec_fine(EC_ak(iE,1),iX) + (a-Es_EC_T(EC_ak(iE,1)))    &
                * (spec_fine(EC_ak(iE,2),iX) -  spec_fine(EC_ak(iE,1),iX)) &
                / (  Es_EC_T(EC_ak(iE,2))    -    Es_EC_T(EC_ak(iE,1)))
            f_b =  spec_fine(EC_bk(iE,1),iX) + (b-Es_EC_T(EC_bk(iE,1)))    &
                * (spec_fine(EC_bk(iE,2),iX) -  spec_fine(EC_bk(iE,1),iX)) &
                / (  Es_EC_T(EC_bk(iE,2))    -    Es_EC_T(EC_bk(iE,1)))
 
            spec_elements(iE,iX) = spec_elements(iE,iX) &
                                 + 0.5d0 * (b - a) * (f_a + f_b)
          ELSE
            
            !integrate from lower thornado element face to next
            !EC table energy bin face  
            a = EC_a(iE,1)
            b = EC_b(iE,1)

            f_a =  spec_fine(EC_ak(iE,1),iX) + (a-Es_EC_T(EC_ak(iE,1)))    &
                * (spec_fine(EC_ak(iE,2),iX) -  spec_fine(EC_ak(iE,1),iX)) &
                / (  Es_EC_T(EC_ak(iE,2))    -    Es_EC_T(EC_ak(iE,1)))

            f_b = spec_fine(EC_kfmin(iE)+1,iX)

            spec_elements(iE,iX) = spec_elements(iE,iX) &
                                 + 0.5d0 * (b - a) * (f_a + f_b)

            !integrate over the fully contained EC table energy bins
            DO iE1 = EC_kfmin(iE)+1, EC_kfmax(iE)-1
              spec_elements(iE,iX) = spec_elements(iE,iX) &
                                   + 0.5d0 * EC_dE * (spec_fine(iE1,iX) + spec_fine(iE1+1,iX))
            END DO

            !integrate from EC table energy bin face
            !to upper thornado element face  
            a = EC_a(iE,2)            
            b = EC_b(iE,2)

            f_a = spec_fine(EC_kfmax(iE),iX)            

            f_b =  spec_fine(EC_bk(iE,1),iX) + (b-Es_EC_T(EC_bk(iE,1)))    &
                * (spec_fine(EC_bk(iE,2),iX) -  spec_fine(EC_bk(iE,1),iX)) &
                / (  Es_EC_T(EC_bk(iE,2))    -    Es_EC_T(EC_bk(iE,1)))

            spec_elements(iE,iX) = spec_elements(iE,iX) &
                                 + 0.5d0 * (b - a) * (f_a + f_b)            

          END IF

        END DO

        Xnuc = Xh(iX) / (Ah(iX) / AvogadroConstantMKS) * D_P 

        !renormalise spectrum at the nodes so that it integrates to 1
        DO iE = iE_B, EC_iNodeE_max
          iE1     = MOD( (iE-1) / nNodesE, nE ) + 1

          spec_nodes(iE,iX) = spec_nodes(iE,iX) * spec_elements(iE1,iX) &
                            / spec_elements_nodes(iE1,iX)

        END DO

        DO iE = iE_B, iE_E

          !now add Chi from EC table on heavy nuclei to Chi from EmAb on nucleons
          opEC(iE,iNuE,iX) &
            = opEC(iE,iNuE,iX) &
            + ( Xnuc * coeff * EC_rate(iX) * spec_nodes(iE,iX) / f0(iE,iNuE,iX) * UnitEC )

        END DO

      END IF

    END DO

    END ASSOCIATE

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: f0, T0, Ye0, Ym0, &
    !$OMP               Xh, Ah, Ah_old, EC_rate, &
    !$OMP               spec_nodes, spec_elements, &
    !$OMP               spec_elements_nodes, spec_fine )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( f0, T0, Ye0, Ym0, &
    !$ACC         Xh, Ah, Ah_old, EC_rate, &
    !$ACC         spec_nodes, spec_elements, &
    !$ACC         spec_elements_nodes, spec_fine )
#endif

    DEALLOCATE( Xh      )
    DEALLOCATE( Ah      )
    DEALLOCATE( Ah_old  )
    DEALLOCATE( EC_rate )

    DEALLOCATE( spec_nodes          )
    DEALLOCATE( spec_fine           )
    DEALLOCATE( spec_elements       )
    DEALLOCATE( spec_elements_nodes )

  END SUBROUTINE ComputeNeutrinoOpacities_EC_NuE_Nuclei


  SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, opEC, &
      OpacityMask_Option )

    ! --- Muon Capture Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: E_P, D_P, T_P, Ye_P, Ym_P
    INTEGER  :: iE, iS, iX

    REAL(DP) :: kT
    REAL(DP), ALLOCATABLE :: Mumu(:), Munum(:)
    REAL(DP), ALLOCATABLE :: Mun(:), Mn_eff(:), Un(:)
    REAL(DP), ALLOCATABLE :: Mup(:), Mp_eff(:), Up(:)

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

#ifndef EOSMODE_COMPOSE
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX = iX_B, iX_E
    DO iS = iNuM, iNuM_Bar
    DO iE = iE_B, iE_E
      opEC(iE,iS,iX) = Zero
    END DO
    END DO
    END DO
    RETURN
#endif

    ALLOCATE( Mumu  (iX_B:iX_E) )
    ALLOCATE( Munum (iX_B:iX_E) )
    ALLOCATE( Mun   (iX_B:iX_E) )
    ALLOCATE( Mn_eff(iX_B:iX_E) )
    ALLOCATE( Un    (iX_B:iX_E) )
    ALLOCATE( Mup   (iX_B:iX_E) )
    ALLOCATE( Mp_eff(iX_B:iX_E) )
    ALLOCATE( Up    (iX_B:iX_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mumu, Munum )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA  &
    !$ACC CREATE( Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mumu, Munum )
#endif

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

    ! --- Same muon-neutrino chemical potential as the equilibrium distribution ---

    CALL ComputeMuonNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Munum, &
             ChargedCurrentMask_Option = MuonNeutrinoMuMask( LocalOpacityMask ) )

    CALL ComputeMuonChemicalPotential_TABLE    ( D, T, Ye, Ym, Mumu )
    CALL ComputeNeutronChemicalPotential_TABLE ( D, T, Ye, Ym, Mun )
    CALL ComputeNeutronEffectiveMass_TABLE     ( D, T, Ye, Ym, Mn_eff )
    CALL ComputeNeutronSelfEnergy_TABLE        ( D, T, Ye, Ym, Un )
    CALL ComputeProtonChemicalPotential_TABLE  ( D, T, Ye, Ym, Mup )
    CALL ComputeProtonEffectiveMass_TABLE      ( D, T, Ye, Ym, Mp_eff )
    CALL ComputeProtonSelfEnergy_TABLE         ( D, T, Ye, Ym, Up )

    IF ( EmAb_Muon_Method == 1 ) THEN

      CALL ComputeNeutrinoOpacities_EC_NuM_Nucleons_Elastic &
             ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, &
               E, D, T, Ye, Ym, Mumu, &
               Mun, Mn_eff, Un, &
               Mup, Mp_eff, Up, &
               opEC, &
             OpacityMask_Option = OpacityMask_Option )

    ELSE IF ( EmAb_Muon_Method == 2 ) THEN

      CALL ComputeNeutrinoOpacities_EC_NuM_Nucleons_2D &
             ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, &
               E, D, T, Ye, Ym, Mumu, &
               Mun, Mn_eff, Un, &
               Mup, Mp_eff, Up, &
               opEC, &
             OpacityMask_Option = OpacityMask_Option )

    ELSE IF ( EmAb_Muon_Method == 3 ) THEN

      CALL ComputeNeutrinoOpacities_EC_NuM_Nucleons_4D &
             ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, &
               E, D, T, Ye, Ym, Mumu, &
               Mun, Mn_eff, Un, &
               Mup, Mp_eff, Up, &
               opEC, &
             OpacityMask_Option = OpacityMask_Option )

    END IF

    ! --- The weaklib kernels return the absorptivity only. Convert to the ---
    ! --- stimulated-absorption opacity chi* = chi_a / ( 1 - f0 ) expected ---
    ! --- by the solver, which builds emission as chi* * f0.               ---

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
    !$OMP PRIVATE( kT )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC PRIVATE( kT ) &
    !$ACC PRESENT( E, T, Munum, opEC )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( kT )
#endif
    DO iX = iX_B, iX_E
    DO iE = iE_B, iE_E

      kT = BoltzmannConstant * T(iX)

      opEC(iE,iNuM    ,iX) = opEC(iE,iNuM    ,iX) &
        * StimulatedAbsorptionFactor( E(iE), + Munum(iX), kT )
      opEC(iE,iNuM_Bar,iX) = opEC(iE,iNuM_Bar,iX) &
        * StimulatedAbsorptionFactor( E(iE), - Munum(iX), kT )

    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mumu, Munum )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mumu, Munum )
#endif

    DEALLOCATE( Mumu   )
    DEALLOCATE( Munum  )
    DEALLOCATE( Mun    )
    DEALLOCATE( Mn_eff )
    DEALLOCATE( Un     )
    DEALLOCATE( Mup    )
    DEALLOCATE( Mp_eff )
    DEALLOCATE( Up     )

  END SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons


  SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons_Elastic &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, &
      Mumu, Mun, Mn_eff, Un, Mup, Mp_eff, Up, opEC, &
      OpacityMask_Option )

    ! --- Muon Capture Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mumu(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mun(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mn_eff(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Un(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mup(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mp_eff(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Up(iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: E_P, D_P, T_P, Ye_P, Ym_P
    INTEGER  :: iE, iS, iX

    REAL(DP), ALLOCATABLE :: Xn(:), Xp(:)

    REAL(DP) :: Mumu_P
    REAL(DP) :: Mun_P, Mn_eff_P, Un_P, Xn_P
    REAL(DP) :: Mup_P, Mp_eff_P, Up_P, Xp_P
    REAL(DP) :: WeakMagRecNuLep
    REAL(DP) :: WeakMagRecNuLepBar

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

    ALLOCATE( Xn(iX_B:iX_E) )
    ALLOCATE( Xp(iX_B:iX_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: Xn, Xp )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA  &
    !$ACC CREATE( Xn, Xp )
#endif

    CALL ComputeNeutronMassFraction_TABLE( D, T, Ye, Ym, Xn )
    CALL ComputeProtonMassFraction_TABLE ( D, T, Ye, Ym, Xp )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P, WeakMagRecNuLep, WeakMagRecNuLepBar )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$ACC PRIVATE( E_P, D_P, T_P, Ym_P, WeakMagRecNuLep, WeakMagRecNuLepBar )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P, WeakMagRecNuLep, WeakMagRecNuLepBar )
#endif
    DO iX = iX_B, iX_E
    DO iE = iE_B, iE_E

      IF ( LocalOpacityMask(iOp_EmAb_Muon,iX) ) THEN

        E_P  = E(iE)  / UnitE
        D_P  = D(iX)  / UnitD
        T_P  = T(iX)  / UnitT
        Ym_P = Ym(iX) / UnitY

        Mun_P  = Mun (iX) / UnitMn
        Mup_P  = Mup (iX) / UnitMp
        Mumu_P = Mumu(iX) / UnitMmu

        CALL ElasticAbsorptionOpacityNum &
            ( D_P, T_P, E_P, &
              Mun_P, Mn_eff(iX), Un(iX), Xn(iX), &
              Mup_P, Mp_eff(iX), Up(iX), Xp(iX), &
              Mumu_P, opEC(iE,iNuM,iX), opEC(iE,iNuM_Bar,iX) )

        CALL CalculateHorowitzWeakMagRecoil(E_P, WeakMagRecNuLep, WeakMagRecNuLepBar)

        opEC(iE,iNuM    ,iX) = opEC(iE,iNuM    ,iX) * WeakMagRecNuLep    * UnitEC
        opEC(iE,iNuM_Bar,iX) = opEC(iE,iNuM_Bar,iX) * WeakMagRecNuLepBar * UnitEC

      ELSE

        opEC(iE,iNuM    ,iX) = Zero
        opEC(iE,iNuM_Bar,iX) = Zero

      END IF

    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Xn, Xp )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( Xn, Xp )
#endif

    DEALLOCATE( Xn )
    DEALLOCATE( Xp )

  END SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons_Elastic


  SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons_2D &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, &
      Mumu, Mun, Mn_eff, Un, Mup, Mp_eff, Up, opEC, &
      OpacityMask_Option )

    ! --- Muon Capture Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mumu(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mun(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mn_eff(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Un(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mup(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mp_eff(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Up(iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: E_P, D_P, T_P, Ye_P, Ym_P
    INTEGER  :: iE, iS, iX

    REAL(DP) :: Mumu_P
    REAL(DP) :: Mun_P, Mn_eff_P, Un_P
    REAL(DP) :: Mup_P, Mp_eff_P, Up_P

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$ACC PRIVATE( E_P, D_P, T_P, Ym_P )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P )
#endif
    DO iX = iX_B, iX_E
    DO iE = iE_B, iE_E

      IF ( LocalOpacityMask(iOp_EmAb_Muon,iX) ) THEN

        E_P  = E(iE)  / UnitE
        D_P  = D(iX)  / UnitD
        T_P  = T(iX)  / UnitT * kmev
        Ym_P = Ym(iX) / UnitY

        Mun_P  = Mun (iX) / UnitMn
        Mup_P  = Mup (iX) / UnitMp
        Mumu_P = Mumu(iX) / UnitMmu

        CALL Opacity_CC_2D &
            ( corr_num, 1, E_P, opEC(iE,iNuM,iX), &
              T_P, Mumu_P, Mun_P, Mup_P,  &
              mmu, Mn_eff(iX), Mp_eff(iX), Un(iX), Up(iX) )
        CALL Opacity_CC_2D &
            ( corr_num, 2, E_P, opEC(iE,iNuM_Bar,iX), &
              T_P, Mumu_P, Mun_P, Mup_P,  &
              mmu, Mn_eff(iX), Mp_eff(iX), Un(iX), Up(iX) )

        opEC(iE,iNuM    ,iX) = opEC(iE,iNuM    ,iX) * UnitEC
        opEC(iE,iNuM_Bar,iX) = opEC(iE,iNuM_Bar,iX) * UnitEC

      ELSE

        opEC(iE,iNuM    ,iX) = Zero
        opEC(iE,iNuM_Bar,iX) = Zero

      END IF

    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons_2D

  SUBROUTINE ComputeNeutrinoOpacities_IND &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, opIND, &
      OpacityMask_Option )

    ! — Inverse Neutron Decay (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opIND(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: E_P, D_P, T_P, Ye_P, Ym_P, Mue_P, Mun_P, Mup_p
    INTEGER  :: iE, iS, iX

    REAL(DP) :: kT
    REAL(DP), ALLOCATABLE :: Mue(:), Munue(:)
    REAL(DP), ALLOCATABLE :: Mun(:), Mn_eff(:), Un(:)
    REAL(DP), ALLOCATABLE :: Mup(:), Mp_eff(:), Up(:)

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#ifndef EOSMODE_COMPOSE
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX = iX_B, iX_E
    DO iS = iS_B, iS_E
    DO iE = iE_B, iE_E
      opIND(iE,iS,iX) = Zero
    END DO
    END DO
    END DO
    RETURN
#endif

    ALLOCATE( Mue   (iX_B:iX_E) )
    ALLOCATE( Munue (iX_B:iX_E) )
    ALLOCATE( Mun   (iX_B:iX_E) )
    ALLOCATE( Mn_eff(iX_B:iX_E) )
    ALLOCATE( Un    (iX_B:iX_E) )
    ALLOCATE( Mup   (iX_B:iX_E) )
    ALLOCATE( Mp_eff(iX_B:iX_E) )
    ALLOCATE( Up    (iX_B:iX_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mue, Munue )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA  &
    !$ACC CREATE( Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mue, Munue )
#endif

    CALL ComputeElectronChemicalPotential_TABLE( D, T, Ye, Ym, Mue )

    ! --- Same electron-neutrino chemical potential as the equilibrium distribution ---

    CALL ComputeElectronNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, Munue, &
             ChargedCurrentMask_Option = ElectronNeutrinoMuMask( LocalOpacityMask ) )
    CALL ComputeNeutronChemicalPotential_TABLE ( D, T, Ye, Ym, Mun )
    CALL ComputeNeutronEffectiveMass_TABLE     ( D, T, Ye, Ym, Mn_eff )
    CALL ComputeNeutronSelfEnergy_TABLE        ( D, T, Ye, Ym, Un )
    CALL ComputeProtonChemicalPotential_TABLE  ( D, T, Ye, Ym, Mup )
    CALL ComputeProtonEffectiveMass_TABLE      ( D, T, Ye, Ym, Mp_eff )
    CALL ComputeProtonSelfEnergy_TABLE         ( D, T, Ye, Ym, Up )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mue_P, kT ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( Mun_P, Mup_P, Mue_P, kT ) &
    !$ACC PRIVATE( E_P, D_P, T_P, Ym_P )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mue_P, kT ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P )
#endif
    DO iX = iX_B, iX_E
    DO iE = iE_B, iE_E

      IF ( LocalOpacityMask(iOp_EmAb_Electron,iX) ) THEN

        E_P  = E(iE)  / UnitE
        D_P  = D(iX)  / UnitD
        T_P  = T(iX)  / UnitT * kmev
        Ym_P = Ym(iX) / UnitY

        Mun_P  = Mun (iX) / UnitMn
        Mup_P  = Mup (iX) / UnitMp
        Mue_P  = Mue(iX) / UnitMe

        CALL Opacity_CC_2D &
            ( corr_num, 3, E_P, opIND(iE,iNuE_Bar,iX), &
              T_P, Mue_P, Mun_P, Mup_P,  &
              me, Mn_eff(iX), Mp_eff(iX), Un(iX), Up(iX) )

        ! --- Absorptivity -> stimulated-absorption opacity chi_a / ( 1 - f0 ) ---

        kT = BoltzmannConstant * T(iX)

        opIND(iE,iNuE_Bar,iX) = opIND(iE,iNuE_Bar,iX) * UnitEC &
          * StimulatedAbsorptionFactor( E(iE), - Munue(iX), kT )

      ELSE

        opIND(iE,iNuE_Bar,iX) = Zero

      END IF

    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mue, Munue )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( Mun, Mn_eff, Un, Mup, Mp_eff, Up, Mue, Munue )
#endif

    DEALLOCATE( Mue    )
    DEALLOCATE( Munue  )
    DEALLOCATE( Mun    )
    DEALLOCATE( Mn_eff )
    DEALLOCATE( Un     )
    DEALLOCATE( Mup    )
    DEALLOCATE( Mp_eff )
    DEALLOCATE( Up     )

  END SUBROUTINE ComputeNeutrinoOpacities_IND


  SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons_4D &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, E, D, T, Ye, Ym, &
      Mumu, Mun, Mn_eff, Un, Mup, Mp_eff, Up, opEC, &
      OpacityMask_Option )

    ! --- Muon Capture Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mumu(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mun(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mn_eff(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Un(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mup(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Mp_eff(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Up(iX_B:iX_E)
    REAL(DP), INTENT(inout) :: opEC(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: E_P, D_P, T_P, Ye_P, Ym_P
    INTEGER  :: iE, iS, iX

    REAL(DP) :: Mumu_P
    REAL(DP) :: Mun_P, Mn_eff_P, Un_P
    REAL(DP) :: Mup_P, Mp_eff_P, Up_P

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#ifndef CC_INTEGRALS_4D

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX = iX_B, iX_E
    DO iS = iNuM, iNuM_Bar
    DO iE = iE_B, iE_E
      opEC(iE,iS,iX) = Zero
    END DO
    END DO
    END DO
    RETURN

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$ACC PRIVATE( E_P, D_P, T_P, Ym_P )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(2) &
    !$OMP PRIVATE( Mun_P, Mup_P, Mumu_P ) &
    !$OMP PRIVATE( E_P, D_P, T_P, Ym_P )
#endif
    DO iX = iX_B, iX_E
    DO iE = iE_B, iE_E

      IF ( LocalOpacityMask(iOp_EmAb_Muon,iX) ) THEN

        E_P  = E(iE)  / UnitE
        D_P  = D(iX)  / UnitD
        T_P  = T(iX)  / UnitT * kmev
        Ym_P = Ym(iX) / UnitY

        Mun_P  = Mun (iX) / UnitMn
        Mup_P  = Mup (iX) / UnitMp
        Mumu_P = Mumu(iX) / UnitMmu

        CALL Opacity_CC_4D &
            ( corr_num, 1, E_P, opEC(iE,iNuM,iX), &
              T_P, Mumu_P, Mun_P, Mup_P,  &
              mmu, Mn_eff(iX), Mp_eff(iX), Un(iX), Up(iX) )
        CALL Opacity_CC_4D &
            ( corr_num, 2, E_P, opEC(iE,iNuM_Bar,iX), &
              T_P, Mumu_P, Mun_P, Mup_P,  &
              mmu, Mn_eff(iX), Mp_eff(iX), Un(iX), Up(iX) )

        opEC(iE,iNuM    ,iX) = opEC(iE,iNuM    ,iX) * UnitEC
        opEC(iE,iNuM_Bar,iX) = opEC(iE,iNuM_Bar,iX) * UnitEC

      ELSE

        opEC(iE,iNuM    ,iX) = Zero
        opEC(iE,iNuM_Bar,iX) = Zero

      END IF

    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_EC_NuM_Nucleons_4D


  SUBROUTINE ComputeNeutrinoOpacities_EC_Vector &
    ( iP_B, iP_E, iS_B, iS_E, E, D, T, Ye, Ym, opEC )

    ! --- Electron Capture Opacities (Multiple D,T,Y) ---
    ! --- Modified by Sherwood Richers to take in particle data ---

    INTEGER,  INTENT(in)  :: iP_B, iP_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    REAL(DP), INTENT(in)  :: E (iP_B:iP_E)
    REAL(DP), INTENT(in)  :: D (iP_B:iP_E)
    REAL(DP), INTENT(in)  :: T (iP_B:iP_E)
    REAL(DP), INTENT(in)  :: Ye(iP_B:iP_E)
    REAL(DP), INTENT(in)  :: Ym(iP_B:iP_E)
    REAL(DP), INTENT(out) :: opEC(iP_B:iP_E,iS_B:iS_E)

    REAL(DP), ALLOCATABLE :: LogE_P(:)
    REAL(DP), ALLOCATABLE :: LogD_P(:), LogT_P(:), Y_P(:)
    INTEGER  :: iP, iS

#ifdef MICROPHYSICS_WEAKLIB

    ALLOCATE( LogE_P(iP_B:iP_E) )
    ALLOCATE( LogD_P(iP_B:iP_E), LogT_P(iP_B:iP_E), Y_P(iP_B:iP_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: LogE_P, LogD_P, LogT_P, Y_P, opEC ) &
    !$OMP MAP( to: E, D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( LogE_P, LogD_P, LogT_P, Y_P, opEC ) &
    !$ACC COPYIN( E, D, T, Ye, Ym )
#endif

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = iP_B, iP_E
      LogD_P(iP) = LOG10( D(iP)      / UnitD )
      LogT_P(iP) = LOG10( T(iP)      / UnitT )
      Y_P   (iP) = (Ye(iP) + Ym(iP)) / UnitY
      LogE_P(iP) = LOG10( E(iP)      / UnitE )
    END DO

    DO iS = iS_B, iS_E

      CALL LogInterpolateSingleVariable_4D_Custom &
             ( LogE_P, LogD_P, LogT_P, Y_P, LogEs_T, LogDs_T, LogTs_T, Ys_T, &
               OS_EmAb(iS), EmAb_T(:,:,:,:,iS), opEC(:,iS) )

    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(2)
#endif
    DO iS = iS_B, iS_E
    DO iP = iP_B, iP_E
      IF ( QueryOpacity_EmAb( D(iP) / UnitD ) ) THEN
        opEC(iP,iS) = opEC(iP,iS) * UnitEC
      ELSE
        opEC(iP,iS) = Zero
      END IF
    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: LogE_P, LogD_P, LogT_P, Y_P, E, D, T, Ye, Ym ) &
    !$OMP MAP( from: opEC )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( LogE_P, LogD_P, LogT_P, Y_P, E, D, T, Ye, Ym ) &
    !$ACC COPYOUT( opEC )
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
    !$OMP MAP( from: opEC )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
    !$ACC COPYOUT( opEC )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(2)
#endif
    DO iS = iS_B, iS_E
    DO iP = iP_B, iP_E
      opEC(iP,iS) = Zero
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_EC_Vector


  SUBROUTINE ComputeNeutrinoOpacities_ES &
    ( iE_B, iE_E, iX_B, iX_E, E, D, T, Ye, Ym, iMoment, opES, &
      OpacityMask_Option )

    ! --- Elastic Scattering Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    INTEGER,  INTENT(in)  :: iMoment
    REAL(DP), INTENT(out) :: opES(iE_B:iE_E,iNu:iNu_Bar,iX_B:iX_E)

    REAL(DP) :: LogE_P, LogD_P, LogT_P, Yp_P
    INTEGER  :: iX, iE, iC

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#ifdef MICROPHYSICS_WEAKLIB

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA        &
    !$OMP MAP( to:    E, D, T, Ye, Ym ) &
    !$OMP MAP( alloc: opES )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA               &
    !$ACC COPYIN  ( E, D, T, Ye, Ym )   &
    !$ACC CREATE  ( opES )
#endif

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( LogE_P, LogD_P, LogT_P, Yp_P )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRESENT( LogEs_T, LogDs_T, LogTs_T, Ys_T, &
    !$ACC          OS_Iso, Iso_T ) &
    !$ACC PRIVATE( LogE_P, LogD_P, LogT_P, Yp_P )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( LogE_P, LogD_P, LogT_P, Yp_P )
#endif
    DO iX = iX_B, iX_E
    DO iC = iNu,  iNu_Bar
    DO iE = iE_B, iE_E

      IF ( LocalOpacityMask(iOp_Iso,iX) ) THEN

        LogE_P = LOG10( E(iE) / UnitE )

        LogD_P = LOG10( D (iX) / UnitD )
        LogT_P = LOG10( T (iX) / UnitT )
        Yp_P   = (Ye(iX) + Ym(iX)) / UnitY

        CALL LogInterpolateSingleVariable_4D_Custom_Point &
               ( LogE_P , LogD_P , LogT_P , Yp_P, &
                 LogEs_T, LogDs_T, LogTs_T, Ys_T, &
                 OS_Iso(iC,iMoment), Iso_T(:,:,:,:,iMoment,iC), opES(iE,iC,iX) )

        opES(iE,iC,iX) = opES(iE,iC,iX) * UnitES

      ELSE

        opES(iE,iC,iX) = Zero

      END IF

    END DO
    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA           &
    !$OMP MAP (release: E, D, T, Ye, Ym ) &
    !$OMP MAP (from: opES )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA                  &
    !$ACC DELETE (E, D, T, Ye, Ym )       &
    !$ACC COPYOUT ( opES )
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP MAP( from: opES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC COPYOUT( opES )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX = iX_B, iX_E
    DO iC = iNu,  iNu_Bar
    DO iE = iE_B, iE_E
      opES(iE,iC,iX) = Zero
    END DO
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_ES

  
  SUBROUTINE ComputeNeutrinoOpacities_ES_Vector &
    ( iP_B, iP_E, E, D, T, Ye, Ym, iMoment, opES )

    ! --- Elastic Scattering Opacities (Multiple D,T,Y) ---
    ! --- Modified by Sherwood Richers to take in particle data ---

    INTEGER,  INTENT(in)  :: iP_B, iP_E
    REAL(DP), INTENT(in)  :: E(iP_B:iP_E)
    REAL(DP), INTENT(in)  :: D(iP_B:iP_E)
    REAL(DP), INTENT(in)  :: T(iP_B:iP_E)
    REAL(DP), INTENT(in)  :: Ye(iP_B:iP_E)
    REAL(DP), INTENT(in)  :: Ym(iP_B:iP_E)
    INTEGER,  INTENT(in)  :: iMoment
    REAL(DP), INTENT(out) :: opES(iP_B:iP_E)

    REAL(DP), ALLOCATABLE :: LogE_P(:)
    REAL(DP), ALLOCATABLE :: LogD_P(:), LogT_P(:), Yp_P(:)
    INTEGER  :: iP

#ifdef MICROPHYSICS_WEAKLIB

    ALLOCATE( LogE_P(iP_B:iP_E) )
    ALLOCATE( LogD_P(iP_B:iP_E), LogT_P(iP_B:iP_E), Yp_P(iP_B:iP_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: LogE_P, LogD_P, LogT_P, Yp_P, opES ) &
    !$OMP MAP( to: E, D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( LogE_P, LogD_P, LogT_P, Yp_P, opES ) &
    !$ACC COPYIN( E, D, T, Ye, Ym )
#endif

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = iP_B, iP_E
      LogD_P(iP) = LOG10( D(iP) / UnitD )
      LogT_P(iP) = LOG10( T(iP) / UnitT )
      Yp_P(iP)   = (Ye(iP) + Ym(iP)) / UnitY
      LogE_P(iP) = LOG10( E(iP) / UnitE )
    END DO

    CALL LogInterpolateSingleVariable_4D_Custom &
           ( LogE_P, LogD_P, LogT_P, Yp_P, LogEs_T, LogDs_T, LogTs_T, Ys_T, &
             OS_Iso(1,iMoment), Iso_T(:,:,:,:,iMoment,1), opES )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = iP_B, iP_E
      IF ( QueryOpacity_Iso( D(iP) / UnitD ) ) THEN
        opES(iP) = opES(iP) * UnitES
      ELSE
        opES(iP) = Zero
      END IF
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: LogE_P, LogD_P, LogT_P, Yp_P, E, D, T, Ye, Ym ) &
    !$OMP MAP( from: opES )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( LogE_P, LogD_P, LogT_P, Yp_P, E, D, T, Ye, Ym ) &
    !$ACC COPYOUT( opES )
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP MAP( from: opES )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR &
    !$ACC COPYOUT( opES )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iP = iP_B, iP_E
      opES(iP) = Zero
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_ES_Vector


  SUBROUTINE ComputeNeutrinoOpacities_NES &
    ( iE_B, iE_E, iX_B, iX_E, D, T, Ye, Ym, iMoment, H_I, H_II )

    ! --- Neutrino-Electron Scattering Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    INTEGER,  INTENT(in)  :: iMoment
    REAL(DP), INTENT(out) :: H_I (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: H_II(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)

    REAL(DP), ALLOCATABLE :: LogT_P(:), LogEta_P(:)
    INTEGER  :: iX, iE1, iE2, iH_I, iH_II

#ifdef MICROPHYSICS_WEAKLIB

    ALLOCATE( LogT_P(iX_B:iX_E), LogEta_P(iX_B:iX_E) )

    iH_I  = ( iMoment - 1 ) * 2 + 1
    iH_II = ( iMoment - 1 ) * 2 + 2

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: LogT_P, LogEta_P, H_I, H_II ) &
    !$OMP MAP( to: D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( LogT_P, LogEta_P, H_I, H_II ) &
    !$ACC COPYIN( D, T, Ye, Ym )
#endif

    ! --- Compute Electron Chemical Potential ---

    CALL ComputeElectronChemicalPotential_TABLE &
           ( D, T, Ye, Ym, LogEta_P )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iX = iX_B, iX_E
      LogT_P(iX)   = LOG10( T(iX) / UnitT )
      LogEta_P(iX) = LOG10( LogEta_P(iX) / ( BoltzmannConstant * T(iX) ) / UnitEta )
    END DO

    ! --- Interpolate HI  ---

    CALL LogInterpolateSingleVariable_2D2D_Custom_Aligned &
           ( LogT_P, LogEta_P, LogTs_T, LogEtas_T, &
             OS_NES(1,iH_I), NES_AT(:,:,:,:,iH_I,1), H_I )

    ! --- Interpolate HII ---

    CALL LogInterpolateSingleVariable_2D2D_Custom_Aligned &
           ( LogT_P, LogEta_P, LogTs_T, LogEtas_T, &
             OS_NES(1,iH_II), NES_AT(:,:,:,:,iH_II,1), H_II )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: LogT_P, LogEta_P, D, T, Ye, Ym ) &
    !$OMP MAP( from: H_I, H_II )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( LogT_P, LogEta_P, D, T, Ye, Ym ) &
    !$ACC COPYOUT( H_I, H_II )

    !$ACC WAIT(1)
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( from: H_I, H_II )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYOUT( H_I, H_II )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX = iX_B, iX_E
    DO iE2 = iE_B, iE_E
    DO iE1 = iE_B, iE_E
      H_I (iE1,iE2,iX) = Zero
      H_II(iE1,iE2,iX) = Zero
    END DO
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_NES


  SUBROUTINE ComputeNeutrinoOpacityRates_NES &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, J, J0, H_I, H_II, Eta, Chi, &
      OpacityMask_Option )

    ! --- Neutrino-Electron Scattering Rates (Multiple J) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D   (iX_B:iX_E)
    REAL(DP), INTENT(in)  :: W2  (iE_B:iE_E)
    REAL(DP), INTENT(in)  :: J   (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J0  (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_I (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_II(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Eta (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Chi (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_Out, Phi_In
    REAL(DP) :: SUM1, SUM2
    INTEGER  :: iE1, iE2, iS, iX

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( SUM1, SUM2, DetBal, Phi_In, Phi_Out ) &
    !$OMP MAP( to: H_I, H_II, W2, J, J0, D ) &
    !$OMP MAP( from: Eta, Chi )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( SUM1, SUM2, DetBal, Phi_In, Phi_Out ) &
    !$ACC COPYIN( H_I, H_II, W2, J, J0, D ) &
    !$ACC COPYOUT( Eta, Chi ) &
    !$ACC PRESENT( C1, C2 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( SUM1, SUM2, DetBal, Phi_In, Phi_Out )
#endif
    DO iX  = iX_B, iX_E
    DO iS  = iS_B, iS_E
    DO iE2 = iE_B, iE_E

      SUM1 = Zero
      SUM2 = Zero

      IF ( LocalOpacityMask(iOp_NES,iX) ) THEN

        DO iE1 = iE_B, iE_E

          DetBal =   ( J0(iE2,iS,iX) * ( One - J0(iE1,iS,iX) ) ) &
                   / ( J0(iE1,iS,iX) * ( One - J0(iE2,iS,iX) ) )

          IF ( iE1 <= iE2 ) THEN
            Phi_Out = (   C1(iS) * H_I (iE1,iE2,iX) &
                        + C2(iS) * H_II(iE1,iE2,iX) ) * UnitNES
            Phi_In  = Phi_Out * DetBal
          ELSE
            Phi_In  = (   C1(iS) * H_I (iE2,iE1,iX) &
                        + C2(iS) * H_II(iE2,iE1,iX) ) * UnitNES
            Phi_Out = Phi_In / DetBal
          END IF

          SUM1 = SUM1 + Phi_In  * W2(iE1) * J(iE1,iS,iX)
          SUM2 = SUM2 + Phi_Out * W2(iE1) * ( One - J(iE1,iS,iX) )

        END DO

      END IF

      Eta(iE2,iS,iX) = SUM1
      Chi(iE2,iS,iX) = SUM1 + SUM2

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacityRates_NES


  SUBROUTINE ComputeNeutrinoOpacityRates_LinearCorrections_NES &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, H_1, H_2, H_3, J0, &
      H_I_1, H_II_1, L_In_1, L_In_2, L_In_3, L_Out_1, L_Out_2, L_Out_3, &
      OpacityMask_Option )

    ! --- Neutrino-Electron Scattering Rates (Linear Corrections) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D      (iX_B:iX_E)
    REAL(DP), INTENT(in)  :: W2     (iE_B:iE_E)
    REAL(DP), INTENT(in)  :: H_1    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_2    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_3    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J0     (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_I_1  (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_II_1 (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_In_1 (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_In_2 (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_In_3 (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Out_1(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Out_2(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Out_3(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_1_Out, Phi_1_In
    REAL(DP) :: SUM1, SUM2, SUM3, SUM4, SUM5, SUM6
    INTEGER  :: iE1, iE2, iS, iX

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$OMP          Phi_1_In, Phi_1_Out ) &
    !$OMP MAP( to: H_I_1, H_II_1, W2, H_1, H_2, H_3, J0, D ) &
    !$OMP MAP( from: L_In_1, L_In_2, L_In_3, L_Out_1, L_Out_2, L_Out_3 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$ACC          Phi_1_In, Phi_1_Out ) &
    !$ACC COPYIN( H_I_1, H_II_1, W2, H_1, H_2, H_3, J0, D ) &
    !$ACC COPYOUT( L_In_1, L_In_2, L_In_3, L_Out_1, L_Out_2, L_Out_3 ) &
    !$ACC PRESENT( C1, C2 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$OMP          Phi_1_In, Phi_1_Out )
#endif
    DO iX  = iX_B, iX_E
    DO iS  = iS_B, iS_E
    DO iE2 = iE_B, iE_E

      SUM1 = Zero
      SUM2 = Zero
      SUM3 = Zero
      SUM4 = Zero
      SUM5 = Zero
      SUM6 = Zero

      IF ( LocalOpacityMask(iOp_NES,iX) ) THEN

        DO iE1 = iE_B, iE_E

          DetBal =   ( J0(iE2,iS,iX) * ( One - J0(iE1,iS,iX) ) ) &
                   / ( J0(iE1,iS,iX) * ( One - J0(iE2,iS,iX) ) )

          IF ( iE1 <= iE2 ) THEN
            Phi_1_Out = (   C1(iS) * H_I_1 (iE1,iE2,iX) &
                          + C2(iS) * H_II_1(iE1,iE2,iX) ) * UnitNES
            Phi_1_In  = Phi_1_Out * DetBal
          ELSE
            Phi_1_In  = (   C1(iS) * H_I_1 (iE2,iE1,iX) &
                          + C2(iS) * H_II_1(iE2,iE1,iX) ) * UnitNES
            Phi_1_Out = Phi_1_In / DetBal
          END IF

          SUM1 = SUM1 + Phi_1_In  * W2(iE1) * H_1(iE1,iS,iX)
          SUM2 = SUM2 + Phi_1_Out * W2(iE1) * H_1(iE1,iS,iX)
          SUM3 = SUM3 + Phi_1_In  * W2(iE1) * H_2(iE1,iS,iX)
          SUM4 = SUM4 + Phi_1_Out * W2(iE1) * H_2(iE1,iS,iX)
          SUM5 = SUM5 + Phi_1_In  * W2(iE1) * H_3(iE1,iS,iX)
          SUM6 = SUM6 + Phi_1_Out * W2(iE1) * H_3(iE1,iS,iX)

        END DO

      END IF

      L_In_1 (iE2,iS,iX) = SUM1
      L_Out_1(iE2,iS,iX) = SUM2
      L_In_2 (iE2,iS,iX) = SUM3
      L_Out_2(iE2,iS,iX) = SUM4
      L_In_3 (iE2,iS,iX) = SUM5
      L_Out_3(iE2,iS,iX) = SUM6

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacityRates_LinearCorrections_NES

  SUBROUTINE ComputeNeutrinoOpacities_Muon &
    ( iE_B, iE_E, iX_B, iX_E, E, D, T, Ye, Ym, Phi_0_MuonOpac, &
      OpacityMask_Option )

    ! — Calculate PhOut for NES and NMS  ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: E(iE_B:iE_E)
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(out) :: Phi_0_MuonOpac(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E,1:nProcess_MuonOpac)

    REAL(DP), ALLOCATABLE :: Phout(:,:,:,:,:)
    REAL(DP), ALLOCATABLE :: Mue(:), Mumu(:)
    REAL(DP) :: Mue_P, Mumu_P

    REAL(DP) :: E1_P, E3_P, D_P, T_P, Ye_P, Ym_P

    INTEGER  :: iE1, iE3, iX, iP

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#ifdef MICROPHYSICS_WEAKLIB

    ALLOCATE( Mue(iX_B:iX_E), Mumu(iX_B:iX_E) )
    ALLOCATE( Phout(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E,nProcess_MuonOpac, 1))

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: Mue, Mumu, Phout, Phi_0_MuonOpac ) &
    !$OMP MAP( to: E, D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA  &
    !$ACC CREATE( Mue, Mumu, Phout, Phi_0_MuonOpac ) &
    !$ACC COPYIN( E, D, T, Ye, Ym )
#endif

    CALL ComputeElectronChemicalPotential_TABLE ( D, T, Ye, Ym, Mue )
    CALL ComputeMuonChemicalPotential_TABLE ( D, T, Ye, Ym, Mumu )

#if defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP PRIVATE( E1_P, E3_P, T_P, Mue_P, Mumu_P, iP ) &
    !$OMP MAP( to: LocalOpacityMask )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE( E1_P, E3_P, T_P, Mue_P, Mumu_P, iP ) &
    !$ACC COPYIN( LocalOpacityMask )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( E1_P, E3_P, T_P, Mue_P, Mumu_P, iP )
#endif
    DO iX = iX_B, iX_E
	  DO iE3 = iE_B, iE_E
    DO iE1 = iE_B, iE_E !iE1

      IF( .NOT. ANY(LocalOpacityMask(iOp_NES:iOp_NES,iX)) .AND. &
          .NOT. ANY(LocalOpacityMask(iOp_NMS:iOp_IMD,iX)) )THEN
        Phi_0_MuonOpac(iE1,iE3,iX,:) = Zero
        CYCLE
      END IF

      IF ( MAXVAL(iProcessList_MuonOpac) .gt. 24 .or. iE3 <= iE1) THEN

        E1_P  = E(iE1)  / MeV
        E3_P  = E(iE3) / MeV
        T_P   = T(iX)  / UnitT * kmev
        Mue_P = Mue(iX) / MeV
	      Mumu_P = Mumu(iX) / MeV

        CALL CalculateAllPhout( iE1, iE3, E1_P, E3_P, T_P, Mue_P, Mumu_P,Phout(iE1, iE3, iX, :, :), 1 )
        Phi_0_MuonOpac(iE1, iE3, iX, :) = Phout(iE1, iE3, iX, :, 1)
        DO iP=1,nProcess_MuonOpac
          IF( .NOT. GeneralProcessActive(iProcessList_MuonOpac(iP),LocalOpacityMask(:,iX)) ) &
            Phi_0_MuonOpac(iE1,iE3,iX,iP)=Zero
        END DO

      ELSE

        Phi_0_MuonOpac(iE1, iE3, iX, :) = Zero

      END IF

    END DO
    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Mue, Mumu, Phout, E, D, T, Ye, Ym ) &
    !$OMP MAP( from: Phi_0_MuonOpac )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( Mue, Mumu, Phout, E, D, T, Ye, Ym ) &
    !$ACC COPYOUT( Phi_0_MuonOpac )
#endif

    DEALLOCATE( Mue   )
    DEALLOCATE( Mumu  )
    DEALLOCATE( Phout )

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(4)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(4)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(4)
#endif
    DO iP  = 1, nProcess_MuonOpac
    DO iX  = iX_B, iX_E
	  DO iE3 = iE_B, iE_E    
    DO iE1 = iE_B, iE_E 
      Phi_0_MuonOpac(iE1, iE3, iX, iP) = Zero
    END DO
    END DO
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_Muon

  SUBROUTINE ComputeNeutrinoOpacityRates_MuonNLS &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, J, J0, Phi_0_MuonOpac, Eta, Chi, &
      OpacityMask_Option )

    ! --- NLS Scattering (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: W2(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: J(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)    :: J0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Phi_0_MuonOpac(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E,1:nProcess_MuonOpac)
    REAL(DP), INTENT(out)   :: Eta(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out)   :: Chi(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_Out, Phi_In
    REAL(DP) :: SUM1, SUM2
    INTEGER  :: iE1, iE3, iS, iX, iProcess, ProcessIndex
    LOGICAL  :: NES_On, Mu_On

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

    DO iX = iX_B, iX_E
	  DO iS = iS_B, iS_E
    DO iE1 = iE_B, iE_E
      Eta(iE1,iS,iX) = Zero
      Chi(iE1,iS,iX) = Zero
    END DO
    END DO
    END DO

    DO iX = iX_B, iX_E
    DO iS = iS_B, iS_E
    DO iE1 = iE_B, iE_E

      NES_On = LocalOpacityMask(iOp_NES,iX)
      Mu_On  = LocalOpacityMask(iOp_NMS,iX)

      SUM1 = Zero
      SUM2 = Zero

      DO iProcess = 1, nProcess_MuonOpac

        ProcessIndex = iProcessList_MuonOpac(iProcess)

        ! Only processes belonging to this species
        IF ( ProcessIndex >= 25 ) CYCLE
        IF ( MOD( ProcessIndex - 1, 12 ) / 2 + 1 /= iS ) CYCLE

        ! Same gating as before
        IF ( .NOT. ( ( ProcessIndex < 13 .AND. NES_On ) .OR. ( ProcessIndex >= 13 .AND. Mu_On ) ) ) CYCLE

        DO iE3 = iE_B, iE_E

          DetBal =   ( J0(iE1,iS,iX) * ( One - J0(iE3,iS,iX) ) ) &
                    / ( J0(iE3,iS,iX) * ( One - J0(iE1,iS,iX) ) )

          ! Scattering on electrons or muons
          IF ( iE3 <= iE1 ) THEN
            Phi_Out = Phi_0_MuonOpac(iE1, iE3, iX, iProcess) * UnitNES
            Phi_In  = Phi_Out * DetBal 
          ELSE
            Phi_In = Phi_0_MuonOpac(iE3, iE1, iX, iProcess) * UnitNES
            Phi_Out = Phi_In / DetBal
          END IF

          SUM1 = SUM1 + Phi_In * W2(iE3) * J(iE3,iS,iX)
          SUM2 = SUM2 + Phi_Out * W2(iE3) * ( One - J(iE3,iS,iX) )   

        END DO ! iE3

      END DO !iProcess

      Eta(iE1,iS,iX) = Eta(iE1,iS,iX) + SUM1
      Chi(iE1,iS,iX) = Chi(iE1,iS,iX) + SUM1 + SUM2

    END DO ! iE1
    END DO ! iS
    END DO ! iX

  END SUBROUTINE ComputeNeutrinoOpacityRates_MuonNLS

  SUBROUTINE ComputeNeutrinoOpacityRates_MuonLFEC &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, J, J0, Phi_0_MuonOpac, Eta, Chi, &
      OpacityMask_Option )

    ! --- LFE and LFC (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: W2(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: J(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)    :: J0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Phi_0_MuonOpac(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E,1:nProcess_MuonOpac)
    REAL(DP), INTENT(out)   :: Eta(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out)   :: Chi(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_Out, Phi_In
    REAL(DP) :: SUM1, SUM2
    INTEGER  :: iE1, iE3, iS1, iS3, iX, iProcess, ProcessIndex
    LOGICAL  :: Mu_On

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

    DO iX = iX_B, iX_E
	  DO iS1 = iS_B, iS_E
    DO iE1 = iE_B, iE_E
      Eta(iE1,iS1,iX) = Zero
      Chi(iE1,iS1,iX) = Zero
    END DO
    END DO
    END DO

    DO iX = iX_B, iX_E
    DO iS1  = iS_B, iS_E
    DO iE1 = iE_B, iE_E

      Mu_On = LocalOpacityMask(iOp_LFE,iX) .OR. LocalOpacityMask(iOp_LFC,iX)
      IF ( .NOT. Mu_On ) CYCLE

      SUM1 = Zero
      SUM2 = Zero

      DO iProcess = 1, nProcess_MuonOpac

        ProcessIndex = iProcessList_MuonOpac(iProcess)

        IF ( ProcessIndex < 25 .OR. ProcessIndex > 32 ) CYCLE
        IF( .NOT. GeneralProcessActive(ProcessIndex,LocalOpacityMask(:,iX)) ) CYCLE

        ! Skip processes that don't update this species; set the partner species
        SELECT CASE( ProcessIndex )
          CASE( 25, 29 ); IF ( iS1 /= 3 ) CYCLE; iS3 = 1
          CASE( 26, 30 ); IF ( iS1 /= 1 ) CYCLE; iS3 = 3
          CASE( 27, 31 ); IF ( iS1 /= 4 ) CYCLE; iS3 = 2
          CASE( 28, 32 ); IF ( iS1 /= 2 ) CYCLE; iS3 = 4
        END SELECT

        DO iE3 = iE_B, iE_E

          DetBal =   ( J0(iE1,iS1,iX) * ( One - J0(iE3,iS3,iX) ) ) &
                    / ( J0(iE3,iS3,iX) * ( One - J0(iE1,iS1,iX) ) )

          Phi_Out = Phi_0_MuonOpac(iE1, iE3, iX, iProcess) * UnitNES
          Phi_In  = Phi_Out * DetBal 

          SUM1 = SUM1 + Phi_In * W2(iE3) * J(iE3,iS3,iX)
          SUM2 = SUM2 + Phi_Out * W2(iE3) * ( One - J(iE3,iS3,iX) )   

        END DO ! iE3

      END DO !iProcess

      Eta(iE1,iS1,iX) = Eta(iE1,iS1,iX) + SUM1
      Chi(iE1,iS1,iX) = Chi(iE1,iS1,iX) + SUM1 + SUM2

    END DO ! iE1
    END DO ! iS
    END DO ! iX

  END SUBROUTINE ComputeNeutrinoOpacityRates_MuonLFEC

  SUBROUTINE ComputeNeutrinoOpacityRates_MuonIMD &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, J, J0, Phi_0_MuonOpac, Eta, Chi, &
      OpacityMask_Option )

    ! --- IMD (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)    :: iE_B, iE_E
    INTEGER,  INTENT(in)    :: iS_B, iS_E
    INTEGER,  INTENT(in)    :: iX_B, iX_E
    REAL(DP), INTENT(in)    :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)    :: W2(iE_B:iE_E)
    REAL(DP), INTENT(in)    :: J(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)    :: J0(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)    :: Phi_0_MuonOpac(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E,1:nProcess_MuonOpac)
    REAL(DP), INTENT(out)   :: Eta(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out)   :: Chi(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_Out, Phi_In
    REAL(DP) :: SUM1, SUM2
    INTEGER  :: iE1, iE3, iS1, iS3, iX, iProcess, ProcessIndex
    LOGICAL  :: Mu_On

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

    DO iX = iX_B, iX_E
	  DO iS1 = iS_B, iS_E
    DO iE1 = iE_B, iE_E
      Eta(iE1,iS1,iX) = Zero
      Chi(iE1,iS1,iX) = Zero
    END DO
    END DO
    END DO

    DO iX = iX_B, iX_E
    DO iS1 = iS_B, iS_E
    DO iE1 = iE_B, iE_E

      Mu_On = LocalOpacityMask(iOp_IMD,iX)
      IF ( .NOT. Mu_On ) CYCLE

      SUM1 = Zero
      SUM2 = Zero

      DO iProcess = 1, nProcess_MuonOpac

        ProcessIndex = iProcessList_MuonOpac(iProcess)

        IF ( ProcessIndex < 33 .OR. ProcessIndex > 34 ) CYCLE

        ! Skip processes that don't update this species; set the partner species
        SELECT CASE( ProcessIndex )
          CASE( 33 ); IF ( iS1 /= 2 ) CYCLE; iS3 = 3
          CASE( 34 ); IF ( iS1 /= 3 ) CYCLE; iS3 = 2
        END SELECT

        DO iE3 = iE_B, iE_E

          DetBal =   ( J0(iE1,iS1,iX) * J0(iE3,iS3,iX) ) &
                    / ( ( One - J0(iE1,iS1,iX) ) * ( One - J0(iE3,iS3,iX) ) )

          ! --- weaklib: Phout(E1,E3) of process 33 (34) is the absorption
          ! --- kernel of nuebar (numu) at E1 with the partner at E3

          Phi_In = Phi_0_MuonOpac(iE1, iE3, iX, iProcess) * UnitNES
          Phi_Out  = Phi_In * DetBal 

          SUM1 = SUM1 + Phi_Out * W2(iE3) * ( One - J(iE3,iS3,iX) )
          SUM2 = SUM2 + Phi_In  * W2(iE3) * J(iE3,iS3,iX)    

        END DO ! iE3

      END DO !iProcess

      Eta(iE1,iS1,iX) = Eta(iE1,iS1,iX) + SUM1
      Chi(iE1,iS1,iX) = Chi(iE1,iS1,iX) + SUM1 + SUM2

    END DO ! iE1
    END DO ! iS
    END DO ! iX  

  END SUBROUTINE ComputeNeutrinoOpacityRates_MuonIMD

  SUBROUTINE ComputeNeutrinoOpacities_Pair &
    ( iE_B, iE_E, iX_B, iX_E, D, T, Ye, Ym, iMoment, J_I, J_II )

    ! --- Pair Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    INTEGER,  INTENT(in)  :: iMoment
    REAL(DP), INTENT(out) :: J_I (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: J_II(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)

    REAL(DP), ALLOCATABLE :: LogT_P(:), LogEta_P(:)
    INTEGER  :: iX, iE1, iE2, iJ_I, iJ_II

#ifdef MICROPHYSICS_WEAKLIB

    ALLOCATE( LogT_P(iX_B:iX_E), LogEta_P(iX_B:iX_E) )

    iJ_I  = ( iMoment - 1 ) * 2 + 1
    iJ_II = ( iMoment - 1 ) * 2 + 2

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: LogT_P, LogEta_P, J_I, J_II ) &
    !$OMP MAP( to: D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( LogT_P, LogEta_P, J_I, J_II ) &
    !$ACC COPYIN( D, T, Ye, Ym )
#endif

    ! --- Compute Electron Chemical Potential ---

    CALL ComputeElectronChemicalPotential_TABLE &
           ( D, T, Ye, Ym, LogEta_P )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iX = iX_B, iX_E

      LogT_P  (iX) = LOG10( T(iX) / UnitT )
      LogEta_P(iX) = LOG10( LogEta_P(iX) &
                            / ( BoltzmannConstant * T(iX) ) / UnitEta )
    END DO

    ! --- Interpolate JI  ---

    CALL LogInterpolateSingleVariable_2D2D_Custom_Aligned &
           ( LogT_P, LogEta_P, LogTs_T, LogEtas_T, &
             OS_Pair(1,iJ_I), Pair_AT(:,:,:,:,iJ_I,1), J_I )

    ! --- Interpolate JII ---

    CALL LogInterpolateSingleVariable_2D2D_Custom_Aligned &
           ( LogT_P, LogEta_P, LogTs_T, LogEtas_T, &
             OS_Pair(1,iJ_II), Pair_AT(:,:,:,:,iJ_II,1), J_II )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: LogT_P, LogEta_P, D, T, Ye, Ym ) &
    !$OMP MAP( from: J_I, J_II )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( LogT_P, LogEta_P, D, T, Ye, Ym ) &
    !$ACC COPYOUT( J_I, J_II )

    !$ACC WAIT(1)
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( from: J_I, J_II)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYOUT( J_I, J_II)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX  = iX_B, iX_E
    DO iE2 = iE_B, iE_E
    DO iE1 = iE_B, iE_E
      J_I (iE1,iE2,iX) = Zero
      J_II(iE1,iE2,iX) = Zero
    END DO
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_Pair


  SUBROUTINE ComputeNeutrinoOpacities_NuPair &
    ( iE_B, iE_E, iX_B, iX_E, D, T, Ye, Ym, iMoment, J_I, J_II )

    ! --- Pair Opacities (Multiple D,T,Y) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    INTEGER,  INTENT(in)  :: iMoment
    REAL(DP), INTENT(out) :: J_I (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: J_II(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)

    REAL(DP), ALLOCATABLE :: LogT_P(:), LogEta_P(:), SignEta_P(:)
    INTEGER  :: iX, iE1, iE2, iJ_I, iJ_II
    REAL(DP) :: J_I_tmp, J_II_tmp

#ifdef MICROPHYSICS_WEAKLIB

    ALLOCATE( LogT_P(iX_B:iX_E), LogEta_P(iX_B:iX_E), SignEta_P(iX_B:iX_E) )

    iJ_I  = ( iMoment - 1 ) * 2 + 1
    iJ_II = ( iMoment - 1 ) * 2 + 2

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: LogT_P, LogEta_P, SignEta_P, J_I, J_II ) &
    !$OMP MAP( to: D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( LogT_P, LogEta_P, SignEta_P, J_I, J_II ) &
    !$ACC COPYIN( D, T, Ye, Ym )
#endif

    ! --- Compute Electron Neutrino Chemical Potential ---

    CALL ComputeElectronNeutrinoChemicalPotential_TABLE &
           ( D, T, Ye, Ym, LogEta_P )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iX = iX_B, iX_E

      LogT_P   (iX) = LOG10( T(iX) / UnitT )
      !The J_I and J_II have the following symmetry w.r.t. the sign of Eta:
      !J_I(-Eta) = J_II(Eta), so we store a sign to select the correct J_I/J_II 
      !depending on the sign of Eta
      SignEta_P(iX) = MAX(SIGN(One,LogEta_P(iX)),Zero)
      LogEta_P (iX) = LOG10( ABS(LogEta_P(iX)) &
                            / ( BoltzmannConstant * T(iX) ) / UnitEta )
    END DO

    ! --- Interpolate JI  ---

    CALL LogInterpolateSingleVariable_2D2D_Custom_Aligned &
           ( LogT_P, LogEta_P, LogTs_T, LogEtas_T, &
             OS_Pair(1,iJ_I), Pair_AT(:,:,:,:,iJ_I,1), J_I )

    ! --- Interpolate JII ---

    CALL LogInterpolateSingleVariable_2D2D_Custom_Aligned &
           ( LogT_P, LogEta_P, LogTs_T, LogEtas_T, &
             OS_Pair(1,iJ_II), Pair_AT(:,:,:,:,iJ_II,1), J_II )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP PRIVATE ( J_I_tmp, J_II_tmp )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC PRIVATE ( J_I_tmp, J_II_tmp )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE ( J_I_tmp, J_II_tmp )
#endif
    DO iX  = iX_B, iX_E
    DO iE2 = iE_B, iE_E
    DO iE1 = iE_B, iE_E

      J_I_tmp  = J_I (iE1,iE2,iX)
      J_II_tmp = J_II(iE1,iE2,iX)

      J_I (iE1,iE2,iX) = SignEta_P(iX)*J_I_tmp  + (One-SignEta_P(iX))*J_II_tmp
      J_II(iE1,iE2,iX) = SignEta_P(iX)*J_II_tmp + (One-SignEta_P(iX))*J_I_tmp
    
    END DO
    END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: LogT_P, LogEta_P, SignEta_P, D, T, Ye, Ym ) &
    !$OMP MAP( from: J_I, J_II )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( LogT_P, LogEta_P, SignEta_P, D, T, Ye, Ym ) &
    !$ACC COPYOUT( J_I, J_II )

    !$ACC WAIT(1)
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( from: J_I, J_II)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYOUT( J_I, J_II)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(3)
#endif
    DO iX  = iX_B, iX_E
    DO iE2 = iE_B, iE_E
    DO iE1 = iE_B, iE_E
      J_I (iE1,iE2,iX) = Zero
      J_II(iE1,iE2,iX) = Zero
    END DO
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_NuPair


  SUBROUTINE ComputeNeutrinoOpacityRates_Pair &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, J, J0, J_I, J_II, Eta, Chi, &
      OpacityMask_Option )

    ! --- Pair Rates (Multiple J) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D   (iX_B:iX_E)
    REAL(DP), INTENT(in)  :: W2  (iE_B:iE_E)
    REAL(DP), INTENT(in)  :: J   (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J0  (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J_I (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J_II(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Eta (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Chi (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_0_Ann, Phi_0_Pro
    REAL(DP) :: SUM1, SUM2
    INTEGER  :: iX, iE1, iE2, iS, iS_A

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Pro, Phi_0_Ann ) &
    !$OMP MAP( to: J_I, J_II, W2, J, J0, D ) &
    !$OMP MAP( from: Eta, Chi )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Pro, Phi_0_Ann ) &
    !$ACC COPYIN( J_I, J_II, W2, J, J0, D ) &
    !$ACC COPYOUT( Eta, Chi ) &
    !$ACC PRESENT( C1, C2 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Pro, Phi_0_Ann )
#endif
    DO iX  = iX_B, iX_E
    DO iS  = iS_B, iS_E
    DO iE2 = iE_B, iE_E

      ! Get index for corresponding anti-neutrino
      iS_A = iS + 2*MOD(iS,2) - 1

      SUM1 = Zero
      SUM2 = Zero

      IF ( LocalOpacityMask(iOp_Pair,iX) ) THEN

        DO iE1 = iE_B, iE_E

          DetBal =   ( J0(iE2,iS,iX) * J0(iE1,iS_A,iX) ) &
                   / ( ( One - J0(iE2,iS,iX) ) * ( One - J0(iE1,iS_A,iX) ) )

          IF ( iE1 <= iE2 ) THEN
            Phi_0_Ann = (   C1(iS) * J_I (iE1,iE2,iX) &
                          + C2(iS) * J_II(iE1,iE2,iX) ) * UnitPair
          ELSE
            Phi_0_Ann = (   C1(iS) * J_II(iE2,iE1,iX) &
                          + C2(iS) * J_I (iE2,iE1,iX) ) * UnitPair
          END IF
          Phi_0_Pro = Phi_0_Ann * DetBal

          SUM1 = SUM1 + Phi_0_Pro * W2(iE1) * ( One - J(iE1,iS_A,iX) )
          SUM2 = SUM2 + Phi_0_Ann * W2(iE1) * J(iE1,iS_A,iX)

        END DO

      END IF

      Eta(iE2,iS,iX) = SUM1
      Chi(iE2,iS,iX) = SUM1 + SUM2

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacityRates_Pair


  SUBROUTINE ComputeNeutrinoOpacityRates_NuPair &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, J, J0, J_I, J_II, Eta, Chi, &
      OpacityMask_Option )

    ! --- Pair Rates (Multiple J) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D   (iX_B:iX_E)
    REAL(DP), INTENT(in)  :: W2  (iE_B:iE_E)
    REAL(DP), INTENT(in)  :: J   (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J0  (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J_I (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J_II(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Eta (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Chi (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_0_Ann, Phi_0_Pro
    REAL(DP) :: SUM1, SUM2
    INTEGER  :: iX, iE1, iE2, iS, iS_A

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Pro, Phi_0_Ann ) &
    !$OMP MAP( to: J_I, J_II, W2, J, J0, D ) &
    !$OMP MAP( from: Eta, Chi )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Pro, Phi_0_Ann ) &
    !$ACC COPYIN( J_I, J_II, W2, J, J0, D ) &
    !$ACC COPYOUT( Eta, Chi ) &
    !$ACC PRESENT( C1_NuPair, C2_NuPair )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Pro, Phi_0_Ann )
#endif
      DO iX  = iX_B, iX_E
      DO iS  = iS_B, iS_E
      DO iE2 = iE_B, iE_E

        ! Get index for corresponding anti-neutrino
        iS_A = iS + 2*MOD(iS,2) - 1

        SUM1 = Zero
        SUM2 = Zero

        IF ( LocalOpacityMask(iOp_NuPair,iX) ) THEN

          DO iE1 = iE_B, iE_E

            DetBal =   ( J0(iE2,iS,iX) * J0(iE1,iS_A,iX) ) &
                     / ( ( One - J0(iE2,iS,iX) ) * ( One - J0(iE1,iS_A,iX) ) )

            IF ( iE1 <= iE2 ) THEN
              Phi_0_Ann = (   C1_NuPair(iS) * J_I (iE1,iE2,iX) &
                            + C2_NuPair(iS) * J_II(iE1,iE2,iX) ) * UnitPair
            ELSE
              Phi_0_Ann = (   C1_NuPair(iS) * J_II(iE2,iE1,iX) &
                            + C2_NuPair(iS) * J_I (iE2,iE1,iX) ) * UnitPair
            END IF
            Phi_0_Pro = Phi_0_Ann * DetBal

            SUM1 = SUM1 + Phi_0_Pro * W2(iE1) * ( One - J(iE1,iS_A,iX) )
            SUM2 = SUM2 + Phi_0_Ann * W2(iE1) * J(iE1,iS_A,iX)

          END DO

        END IF

        Eta(iE2,iS,iX) = SUM1
        Chi(iE2,iS,iX) = SUM1 + SUM2

      END DO
      END DO
      END DO

  END SUBROUTINE ComputeNeutrinoOpacityRates_NuPair


  SUBROUTINE ComputeNeutrinoOpacityRates_LinearCorrections_Pair &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, H_1, H_2, H_3, J0, &
      J_I_1, J_II_1, L_Pro_1, L_Pro_2, L_Pro_3, L_Ann_1, L_Ann_2, L_Ann_3, &
      OpacityMask_Option )

    ! --- e^+ e^- Pair Rates (Linear Corrections) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D      (iX_B:iX_E)
    REAL(DP), INTENT(in)  :: W2     (iE_B:iE_E)
    REAL(DP), INTENT(in)  :: H_1    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_2    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_3    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J0     (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J_I_1  (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J_II_1 (iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Pro_1(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Pro_2(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Pro_3(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Ann_1(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Ann_2(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Ann_3(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_1_Ann, Phi_1_Pro
    REAL(DP) :: SUM1, SUM2, SUM3, SUM4, SUM5, SUM6
    INTEGER  :: iE1, iE2, iS, iS_A, iX

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$OMP          Phi_1_Pro, Phi_1_Ann ) &
    !$OMP MAP( to: J_I_1, J_II_1, W2, H_1, H_2, H_3, J0, D ) &
    !$OMP MAP( from: L_Pro_1, L_Pro_2, L_Pro_3, L_Ann_1, L_Ann_2, L_Ann_3 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( iS_A, SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$ACC          Phi_1_Pro, Phi_1_Ann ) &
    !$ACC COPYIN( J_I_1, J_II_1, W2, H_1, H_2, H_3, J0, D ) &
    !$ACC COPYOUT( L_Pro_1, L_Pro_2, L_Pro_3, L_Ann_1, L_Ann_2, L_Ann_3 ) &
    !$ACC PRESENT( C1, C2 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$OMP          Phi_1_Pro, Phi_1_Ann )
#endif
    DO iX  = iX_B, iX_E
    DO iS  = iS_B, iS_E
    DO iE2 = iE_B, iE_E

      ! Get index for corresponding anti-neutrino
      iS_A = iS + 2*MOD(iS,2) - 1

      SUM1 = Zero
      SUM2 = Zero
      SUM3 = Zero
      SUM4 = Zero
      SUM5 = Zero
      SUM6 = Zero

      IF ( LocalOpacityMask(iOp_Pair,iX) ) THEN

        DO iE1 = iE_B, iE_E

          DetBal =   ( J0(iE2,iS,iX) * J0(iE1,iS_A,iX) ) &
                   / ( ( One - J0(iE2,iS,iX) ) * ( One - J0(iE1,iS_A,iX) ) )

          IF ( iE1 <= iE2 ) THEN
            Phi_1_Ann = (   C1(iS) * J_I_1 (iE1,iE2,iX) &
                          + C2(iS) * J_II_1(iE1,iE2,iX) ) * UnitPair
          ELSE
            Phi_1_Ann = (   C1(iS) * J_II_1(iE2,iE1,iX) &
                          + C2(iS) * J_I_1 (iE2,iE1,iX) ) * UnitPair
          END IF
          Phi_1_Pro = Phi_1_Ann * DetBal

          SUM1 = SUM1 + Phi_1_Pro * W2(iE1) * H_1(iE1,iS_A,iX)
          SUM2 = SUM2 + Phi_1_Ann * W2(iE1) * H_1(iE1,iS_A,iX)
          SUM3 = SUM3 + Phi_1_Pro * W2(iE1) * H_2(iE1,iS_A,iX)
          SUM4 = SUM4 + Phi_1_Ann * W2(iE1) * H_2(iE1,iS_A,iX)
          SUM5 = SUM5 + Phi_1_Pro * W2(iE1) * H_3(iE1,iS_A,iX)
          SUM6 = SUM6 + Phi_1_Ann * W2(iE1) * H_3(iE1,iS_A,iX)

        END DO

      END IF

      L_Pro_1(iE2,iS,iX) = SUM1
      L_Ann_1(iE2,iS,iX) = SUM2
      L_Pro_2(iE2,iS,iX) = SUM3
      L_Ann_2(iE2,iS,iX) = SUM4
      L_Pro_3(iE2,iS,iX) = SUM5
      L_Ann_3(iE2,iS,iX) = SUM6

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacityRates_LinearCorrections_Pair


  SUBROUTINE ComputeNeutrinoOpacities_Brem &
    ( iE_B, iE_E, iX_B, iX_E, D, T, Ye, Ym, S_sigma )

    ! --- Brem Opacities (Multiple D,T) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: T(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ye(iX_B:iX_E)
    REAL(DP), INTENT(in)  :: Ym(iX_B:iX_E)
    REAL(DP), INTENT(out) :: S_Sigma(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)

    INTEGER  :: iX, iE1, iE2
    REAL(DP), ALLOCATABLE :: Xp(:), Xn(:) !Proton and neutron mass fractions
    REAL(DP), ALLOCATABLE :: LogT_P(:)
    REAL(DP), ALLOCATABLE :: LogDX_P(:,:)

#ifdef MICROPHYSICS_WEAKLIB

    ALLOCATE( Xp(iX_B:iX_E), Xn(iX_B:iX_E) )
    ALLOCATE( LogT_P(iX_B:iX_E) )
    ALLOCATE( LogDX_P(3,iX_B:iX_E) )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( alloc: Xp, Xn, LogT_P, LogDX_P, S_sigma ) &
    !$OMP MAP( to: D, T, Ye, Ym )
#elif defined(THORNADO_OACC)
    !$ACC ENTER DATA &
    !$ACC CREATE( Xp, Xn, LogT_P, LogDX_P, S_sigma ) &
    !$ACC COPYIN( D, T, Ye, Ym )
#endif

    ! --- Compute proton and neutron fractions ---

    CALL ComputeProtonMassFraction_TABLE &
           ( D, T, Ye, Ym, Xp )

    CALL ComputeNeutronMassFraction_TABLE &
           ( D, T, Ye, Ym, Xn )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iX = iX_B, iX_E

      LogDX_P(1,iX) = LOG10( D(iX) * Xp(iX) / UnitD )
      LogDX_P(2,iX) = LOG10( D(iX) * Xn(iX) / UnitD )
      LogDX_P(3,iX) = LOG10( D(iX) * SQRT(ABS(Xp(iX)*Xn(iX))) / UnitD )

      LogT_P(iX)    = LOG10( T(iX) / UnitT )    

    END DO

    CALL SumLogInterpolateSingleVariable_2D2D_Custom_Aligned &
           ( LogDX_P, LogT_P, LogDs_T, LogTs_T, Alpha_Brem, &
             OS_Brem(1,1), Brem_AT(:,:,:,:,1,1), S_sigma )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Xp, Xn, LogT_P, LogDX_P, D, T, Ye, Ym ) &
    !$OMP MAP( from: S_sigma )
#elif defined(THORNADO_OACC)
    !$ACC EXIT DATA &
    !$ACC DELETE( Xp, Xn, LogT_P, LogDX_P, D, T, Ye, Ym ) &
    !$ACC COPYOUT( S_sigma )

    !$ACC WAIT(1)
#endif

#else

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( from: S_sigma )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYOUT( S_sigma )
#endif
    DO iX  = iX_B, iX_E
    DO iE2 = iE_B, iE_E
    DO iE1 = iE_B, iE_E
      S_sigma(iE1,iE2,iX) = Zero
    END DO
    END DO
    END DO

#endif

  END SUBROUTINE ComputeNeutrinoOpacities_Brem


  SUBROUTINE ComputeNeutrinoOpacityRates_Brem &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, J, J0, S_Sigma, Eta, Chi, &
      OpacityMask_Option )

    ! --- Brem Rates (Multiple J) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D      (iX_B:iX_E)
    REAL(DP), INTENT(in)  :: W2     (iE_B:iE_E)
    REAL(DP), INTENT(in)  :: J      (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J0     (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: S_Sigma(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Eta    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: Chi    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_0_Ann, Phi_0_Pro
    REAL(DP) :: SUM1, SUM2
    INTEGER  :: iX, iE1, iE2, iS, iS_A

    !For medium modification from Fischer A&A 593, A103 (2016)
    !nuclear matter density, 0.16 fm^-3
    REAL(DP), PARAMETER :: D_0 = 2.656862401594383d14
    REAL(DP)            :: medium_fac

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Ann, Phi_0_Pro, medium_fac ) &
    !$OMP MAP( to: S_Sigma, W2, J, J0, D ) &
    !$OMP MAP( from: Eta, Chi )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Ann, Phi_0_Pro, medium_fac ) &
    !$ACC COPYIN( S_Sigma, W2, J, J0, D ) &
    !$ACC COPYOUT( Eta, Chi )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, DetBal, Phi_0_Ann, Phi_0_Pro, medium_fac )
#endif
    DO iX  = iX_B, iX_E
    DO iS  = iS_B, iS_E
    DO iE2 = iE_B, iE_E

      ! Get index for corresponding anti-neutrino
      iS_A = iS + 2*MOD(iS,2) - 1

      SUM1 = Zero
      SUM2 = Zero

      !Equation 11 from Fischer Fischer A&A 593, A103 (2016)
      !medium_fac = (1.0d0 / ( 1.0d0 + 1.0d0/3.0d0 * (D(iX) / UnitD / D_0)**(1.0d0/3.0d0) ) )**6
      !Set it to one to switch off
      medium_fac = 1.0d0

      IF ( LocalOpacityMask(iOp_Brem,iX) ) THEN

        DO iE1 = iE_B, iE_E

          DetBal = ( J0(iE2,iS,iX) * J0(iE1,iS_A,iX) ) &
                   / ( ( One - J0(iE2,iS,iX) ) * ( One - J0(iE1,iS_A,iX) ) )

          IF ( iE1 <= iE2 ) THEN
            Phi_0_Ann = S_Sigma(iE1,iE2,iX) * 3.0d0 * Brem_const * medium_fac
          ELSE
            Phi_0_Ann = S_Sigma(iE2,iE1,iX) * 3.0d0 * Brem_const * medium_fac
          END IF
          Phi_0_Pro = Phi_0_Ann * DetBal

          SUM1 = SUM1 + Phi_0_Pro * W2(iE1) * ( One - J(iE1,iS_A,iX) )
          SUM2 = SUM2 + Phi_0_Ann * W2(iE1) * J(iE1,iS_A,iX)

        END DO

      END IF

      Eta(iE2,iS,iX) = SUM1
      Chi(iE2,iS,iX) = SUM1 + SUM2

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacityRates_Brem


  SUBROUTINE ComputeNeutrinoOpacityRates_LinearCorrections_Brem &
    ( iE_B, iE_E, iS_B, iS_E, iX_B, iX_E, D, W2, H_1, H_2, H_3, J0, &
      S_Sigma, L_Pro_1, L_Pro_2, L_Pro_3, L_Ann_1, L_Ann_2, L_Ann_3, &
      OpacityMask_Option )

    ! --- N N Brem Rates (Linear Corrections) ---

    INTEGER,  INTENT(in)  :: iE_B, iE_E
    INTEGER,  INTENT(in)  :: iS_B, iS_E
    INTEGER,  INTENT(in)  :: iX_B, iX_E
    REAL(DP), INTENT(in)  :: D      (iX_B:iX_E)
    REAL(DP), INTENT(in)  :: W2     (iE_B:iE_E)
    REAL(DP), INTENT(in)  :: H_1    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_2    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: H_3    (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: J0     (iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(in)  :: S_Sigma(iE_B:iE_E,iE_B:iE_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Pro_1(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Pro_2(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Pro_3(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Ann_1(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Ann_2(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)
    REAL(DP), INTENT(out) :: L_Ann_3(iE_B:iE_E,iS_B:iS_E,iX_B:iX_E)

    REAL(DP) :: DetBal, Phi_1_Ann, Phi_1_Pro
    REAL(DP) :: SUM1, SUM2, SUM3, SUM4, SUM5, SUM6
    INTEGER  :: iE1, iE2, iS, iS_A, iX

    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    LOGICAL :: LocalOpacityMask(nOp,iX_B:iX_E)

    CALL ResolveOpacityMask &
           ( iX_B, iX_E, D, LocalOpacityMask, OpacityMask_Option )

#if   defined( THORNADO_OMP_OL )
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(3) &
    !$OMP MAP( to: LocalOpacityMask ) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$OMP          Phi_1_Pro, Phi_1_Ann ) &
    !$OMP MAP( to: S_Sigma, W2, H_1, H_2, H_3, J0, D ) &
    !$OMP MAP( from: L_Pro_1, L_Pro_2, L_Pro_3, L_Ann_1, L_Ann_2, L_Ann_3 )
#elif defined( THORNADO_OACC   )
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(3) &
    !$ACC COPYIN( LocalOpacityMask ) &
    !$ACC PRIVATE( iS_A, SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$ACC          Phi_1_Pro, Phi_1_Ann ) &
    !$ACC COPYIN( S_Sigma, W2, H_1, H_2, H_3, J0, D ) &
    !$ACC COPYOUT( L_Pro_1, L_Pro_2, L_Pro_3, L_Ann_1, L_Ann_2, L_Ann_3 )
#elif defined( THORNADO_OMP    )
    !$OMP PARALLEL DO COLLAPSE(3) &
    !$OMP PRIVATE( iS_A, SUM1, SUM2, SUM3, SUM4, SUM5, SUM6, DetBal, &
    !$OMP          Phi_1_Pro, Phi_1_Ann )
#endif
    DO iX  = iX_B, iX_E
    DO iS  = iS_B, iS_E
    DO iE2 = iE_B, iE_E

      ! Get index for corresponding anti-neutrino
      iS_A = iS + 2*MOD(iS,2) - 1

      SUM1 = Zero
      SUM2 = Zero
      SUM3 = Zero
      SUM4 = Zero
      SUM5 = Zero
      SUM6 = Zero

      IF ( LocalOpacityMask(iOp_Brem,iX) ) THEN

        DO iE1 = iE_B, iE_E

          DetBal = ( J0(iE2,iS,iX) * J0(iE1,iS_A,iX) ) &
                   / ( ( One - J0(iE2,iS,iX) ) * ( One - J0(iE1,iS_A,iX) ) )

          IF ( iE1 <= iE2 ) THEN
            Phi_1_Ann = - S_Sigma(iE1,iE2,iX) * Brem_const
          ELSE
            Phi_1_Ann = - S_Sigma(iE2,iE1,iX) * Brem_const
          END IF
          Phi_1_Pro = Phi_1_Ann * DetBal

          SUM1 = SUM1 + Phi_1_Pro * W2(iE1) * H_1(iE1,iS_A,iX)
          SUM2 = SUM2 + Phi_1_Ann * W2(iE1) * H_1(iE1,iS_A,iX)
          SUM3 = SUM3 + Phi_1_Pro * W2(iE1) * H_2(iE1,iS_A,iX)
          SUM4 = SUM4 + Phi_1_Ann * W2(iE1) * H_2(iE1,iS_A,iX)
          SUM5 = SUM5 + Phi_1_Pro * W2(iE1) * H_3(iE1,iS_A,iX)
          SUM6 = SUM6 + Phi_1_Ann * W2(iE1) * H_3(iE1,iS_A,iX)

        END DO

      END IF

      L_Pro_1(iE2,iS,iX) = SUM1
      L_Ann_1(iE2,iS,iX) = SUM2
      L_Pro_2(iE2,iS,iX) = SUM3
      L_Ann_2(iE2,iS,iX) = SUM4
      L_Pro_3(iE2,iS,iX) = SUM5
      L_Ann_3(iE2,iS,iX) = SUM6

    END DO
    END DO
    END DO

  END SUBROUTINE ComputeNeutrinoOpacityRates_LinearCorrections_Brem

  
  FUNCTION StimulatedAbsorptionFactor( E, Mu, kT ) RESULT( StimFactor )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! --- 1 / ( 1 - f0 ) = 1 + exp( - ( E - Mu ) / kT ) ---

    REAL(DP), INTENT(in) :: E, Mu, kT
    REAL(DP) :: StimFactor

    REAL(DP) :: Exponent

    Exponent = MIN( MAX( ( Mu - E ) / kT, - Log1d100 ), + Log1d100 )

    StimFactor = One + EXP( Exponent )

    RETURN
  END FUNCTION StimulatedAbsorptionFactor


  FUNCTION ElectronNeutrinoMuMask( OpacityMask ) RESULT( Mask )

    ! --- Where the electron-neutrino chemical potential is needed: charged-
    ! --- current EmAb, and the leptonic flavour-changing kernels whose
    ! --- detailed balance depends on it

    LOGICAL, INTENT(in) :: OpacityMask(:,:)
    LOGICAL :: Mask(SIZE(OpacityMask,2))

    Mask =      OpacityMask(iOp_EmAb_Electron,:) .OR. OpacityMask(iOp_ECTable,:) &
           .OR. OpacityMask(iOp_LFE,:) .OR. OpacityMask(iOp_LFC,:) &
           .OR. OpacityMask(iOp_IMD,:)

  END FUNCTION ElectronNeutrinoMuMask


  FUNCTION MuonNeutrinoMuMask( OpacityMask ) RESULT( Mask )

    ! --- Same as ElectronNeutrinoMuMask, for the muon-neutrino chemical potential

    LOGICAL, INTENT(in) :: OpacityMask(:,:)
    LOGICAL :: Mask(SIZE(OpacityMask,2))

    Mask =      OpacityMask(iOp_EmAb_Muon,:) &
           .OR. OpacityMask(iOp_LFE,:) .OR. OpacityMask(iOp_LFC,:) &
           .OR. OpacityMask(iOp_IMD,:)

  END FUNCTION MuonNeutrinoMuMask


  FUNCTION FermiDirac_Scalar( E, Mu, kT ) RESULT( FermiDirac )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: E, Mu, kT
    REAL(DP) :: FermiDirac

    REAL(DP) :: Exponent

    Exponent = MIN( MAX( ( E - Mu ) / kT, - Log1d100 ), + Log1d100 )

    FermiDirac &
      = One / ( EXP( Exponent ) + One )

    RETURN
  END FUNCTION FermiDirac_Scalar


  FUNCTION FermiDirac_Vector( E, Mu, kT ) RESULT( FermiDirac )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: E(:), Mu, kT
    REAL(DP) :: FermiDirac(SIZE(E))

    REAL(DP) :: Exponent(SIZE(E))

    Exponent = MIN( MAX( ( E - Mu ) / kT, - Log1d100 ), + Log1d100 )

    FermiDirac &
      = One / ( EXP( Exponent ) + One )

    RETURN
  END FUNCTION FermiDirac_Vector


  FUNCTION dFermiDiracdT_Scalar( E, Mu, kT, dMudT, T ) RESULT( dFermiDiracdT )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: E, Mu, kT, dMudT, T
    REAL(DP) :: dFermiDiracdT

    REAL(DP) :: Exponent, FD

    Exponent = MIN( MAX( ( E - Mu ) / kT, - Log1d100 ), + Log1d100 )

    FD = FermiDirac( E, Mu, kT )

    dFermiDiracdT &
      = ( FD * EXP( Exponent ) ) * FD * ( dMudT + ( E - Mu ) / T ) / kT

    RETURN
  END FUNCTION dFermiDiracdT_Scalar


  FUNCTION dFermiDiracdT_Vector( E, Mu, kT, dMudT, T ) RESULT( dFermiDiracdT )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: E(:), Mu, kT, dMudT, T
    REAL(DP) :: dFermiDiracdT(SIZE(E))

    REAL(DP) :: Exponent(SIZE(E)), FD(SIZE(E))

    Exponent = MIN( MAX( ( E - Mu ) / kT, - Log1d100 ), + Log1d100 )

    FD = FermiDirac( E, Mu, kT )

    dFermiDiracdT &
      = ( FD * EXP( Exponent ) ) * FD * ( dMudT + ( E - Mu ) / T ) / kT

    RETURN
  END FUNCTION dFermiDiracdT_Vector


  FUNCTION dFermiDiracdY_Scalar( E, Mu, kT, dMudY, T ) RESULT( dFermiDiracdY )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: E, Mu, kT, dMudY, T
    REAL(DP) :: dFermiDiracdY

    REAL(DP) :: Exponent, FD

    Exponent = MIN( MAX( ( E - Mu ) / kT, - Log1d100 ), + Log1d100 )

    FD = FermiDirac( E, Mu, kT )

    dFermiDiracdY &
      = ( FD * EXP( Exponent ) ) * FD * dMudY / kT

    RETURN
  END FUNCTION dFermiDiracdY_Scalar


  FUNCTION dFermiDiracdY_Vector( E, Mu, kT, dMudY, T ) RESULT( dFermiDiracdY )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: E(:), Mu, kT, dMudY, T
    REAL(DP) :: dFermiDiracdY(SIZE(E))

    REAL(DP) :: Exponent(SIZE(E)), FD(SIZE(E))

    Exponent = MIN( MAX( ( E - Mu ) / kT, - Log1d100 ), + Log1d100 )

    FD = FermiDirac( E, Mu, kT )

    dFermiDiracdY &
      = ( FD * EXP( Exponent ) ) * FD * dMudY / kT

    RETURN
  END FUNCTION dFermiDiracdY_Vector



  SUBROUTINE SetOpacityMask( nX, nDOF_X, D, T, Ye, Ym, OpacityMask )
    INTEGER, INTENT(in) :: nX, nDOF_X
    REAL(DP), INTENT(in) :: D(nX), T(nX), Ye(nX), Ym(nX)
    LOGICAL, INTENT(out) :: OpacityMask(nOp,nX)
    REAL(DP) :: Ah(nX)
    INTEGER :: iX, iNode, iFirst, iLast
    LOGICAL :: Active
    CALL DensityOpacityMask( nX, nDOF_X, D, OpacityMask )
#ifdef MICROPHYSICS_WEAKLIB
    IF( use_EC_table > 0 )THEN
      CALL ComputeHeavyMassNumber_TABLE(D,T,Ye,Ym,Ah)
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET DATA MAP(to:D,T,Ye,Ym,Ah) MAP(tofrom:OpacityMask)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
      !$ACC DATA COPYIN(D,T,Ye,Ym,Ah) COPY(OpacityMask)
      !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO
#endif
      DO iX=1,nX
        ! Retain the original electron-capture table's eligibility conditions.
        OpacityMask(iOp_ECTable,iX)=OpacityMask(iOp_ECTable,iX) .AND. &
          D(iX)/UnitD > Ds_EC_T(1) .AND. D(iX)/UnitD < Ds_EC_T(SIZE(Ds_EC_T)) .AND. &
          T(iX)/UnitT > Ts_EC_T(1) .AND. T(iX)/UnitT < Ts_EC_T(SIZE(Ts_EC_T)) .AND. &
          (Ye(iX)+Ym(iX))/UnitY > Ys_EC_T(1) .AND. (Ye(iX)+Ym(iX))/UnitY < Ys_EC_T(SIZE(Ys_EC_T)) .AND. &
          Ah(iX) > 40.0_DP
      END DO
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD PRIVATE(iLast,iNode,Active)
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR PRIVATE(iLast,iNode,Active)
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO PRIVATE(iLast,iNode,Active)
#endif
      DO iFirst=1,nX,nDOF_X
        iLast=MIN(iFirst+nDOF_X-1,nX)
        Active=.TRUE.
        DO iNode=iFirst,iLast
          Active=Active .AND. OpacityMask(iOp_ECTable,iNode)
        END DO
        OpacityMask(iOp_ECTable,iFirst:iLast)=Active
      END DO
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET UPDATE FROM(OpacityMask)
      !$OMP END TARGET DATA
#elif defined(THORNADO_OACC)
      !$ACC UPDATE SELF(OpacityMask)
      !$ACC END DATA
#endif
    END IF
#endif
  END SUBROUTINE SetOpacityMask

  SUBROUTINE ResolveOpacityMask( iX_B, iX_E, D, OpacityMask, OpacityMask_Option )
    INTEGER, INTENT(in) :: iX_B, iX_E
    REAL(DP), INTENT(in) :: D(iX_B:iX_E)
    LOGICAL, INTENT(out) :: OpacityMask(nOp,iX_B:iX_E)
    LOGICAL, INTENT(in), OPTIONAL :: OpacityMask_Option(:,iX_B:)
    INTEGER :: iX, iOp
    IF( PRESENT(OpacityMask_Option) )THEN
#if defined(THORNADO_OMP_OL)
      !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(2) &
      !$OMP MAP(to:OpacityMask_Option) MAP(from:OpacityMask)
#elif defined(THORNADO_OACC)
      !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) &
      !$ACC COPYIN(OpacityMask_Option) COPYOUT(OpacityMask)
#elif defined(THORNADO_OMP)
      !$OMP PARALLEL DO COLLAPSE(2)
#endif
      DO iX=iX_B,iX_E
      DO iOp=1,nOp
        OpacityMask(iOp,iX)=OpacityMask_Option(iOp,iX)
      END DO
      END DO
    ELSE
      CALL DensityOpacityMask( iX_E-iX_B+1, nDOFX, D, OpacityMask )
    END IF
  END SUBROUTINE ResolveOpacityMask

  SUBROUTINE DensityOpacityMask( nX, nDOF_X, D, OpacityMask )
    INTEGER, INTENT(in) :: nX, nDOF_X
    REAL(DP), INTENT(in) :: D(nX)
    LOGICAL, INTENT(out) :: OpacityMask(nOp,nX)
    INTEGER :: iX, iNode, iOp, iFirst, iLast
    LOGICAL :: Active
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET DATA MAP(to:D) MAP(from:OpacityMask)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD
#elif defined(THORNADO_OACC)
    !$ACC DATA COPYIN(D) COPYOUT(OpacityMask)
    !$ACC PARALLEL LOOP GANG VECTOR
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO
#endif
    DO iX=1,nX
      OpacityMask(iOp_EmAb_Electron,iX) = QueryOpacity_EmAb_Nucleon(D(iX)/UnitD)
      OpacityMask(iOp_EmAb_Muon,iX) = QueryOpacity_EmAb_Muon(D(iX)/UnitD)
      OpacityMask(iOp_ECTable,iX) = QueryOpacity_EmAb_Nuclei(D(iX)/UnitD)
      OpacityMask(iOp_Iso,iX) = QueryOpacity_Iso(D(iX)/UnitD)
      OpacityMask(iOp_NES,iX) = QueryOpacity_NES(D(iX)/UnitD)
      OpacityMask(iOp_Pair,iX) = QueryOpacity_Pair(D(iX)/UnitD)
      OpacityMask(iOp_NuPair,iX) = QueryOpacity_NuPair(D(iX)/UnitD)
      OpacityMask(iOp_Brem,iX) = QueryOpacity_Brem(D(iX)/UnitD)
      OpacityMask(iOp_NMS,iX) = QueryOpacity_NMS(D(iX)/UnitD)
      OpacityMask(iOp_LFE,iX) = QueryOpacity_LFE(D(iX)/UnitD)
      OpacityMask(iOp_LFC,iX) = QueryOpacity_LFC(D(iX)/UnitD)
      OpacityMask(iOp_IMD,iX) = QueryOpacity_IMD(D(iX)/UnitD)
      OpacityMask(iOp_ECTable,iX) = OpacityMask(iOp_ECTable,iX) .AND. use_EC_table > 0
    END DO
    ! Require every node of an element to satisfy each process's window.
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD &
    !$OMP PRIVATE(iLast,iNode,iOp,Active)
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR PRIVATE(iLast,iNode,iOp,Active)
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO PRIVATE(iLast,iNode,iOp,Active)
#endif
    DO iFirst=1,nX,nDOF_X
      iLast=MIN(iFirst+nDOF_X-1,nX)
      DO iOp=1,nOp
        Active=.TRUE.
        DO iNode=iFirst,iLast
          Active=Active .AND. OpacityMask(iOp,iNode)
        END DO
        OpacityMask(iOp,iFirst:iLast)=Active
      END DO
    END DO
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE FROM(OpacityMask)
    !$OMP END TARGET DATA
#elif defined(THORNADO_OACC)
    !$ACC UPDATE SELF(OpacityMask)
    !$ACC END DATA
#endif
  END SUBROUTINE DensityOpacityMask


  LOGICAL FUNCTION GeneralProcessActive( ProcessIndex, OpacityMask ) RESULT(Active)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: ProcessIndex
    LOGICAL, INTENT(in) :: OpacityMask(nOp)
    Active=.FALSE.
    SELECT CASE(ProcessIndex)
    CASE(1:12);  Active=OpacityMask(iOp_NES)
    CASE(13:24); Active=OpacityMask(iOp_NMS)
    CASE(25:28); Active=OpacityMask(iOp_LFE)
    CASE(29:32); Active=OpacityMask(iOp_LFC)
    CASE(33:34); Active=OpacityMask(iOp_IMD)
    END SELECT
  END FUNCTION GeneralProcessActive
END MODULE NeutrinoOpacitiesComputationModule
