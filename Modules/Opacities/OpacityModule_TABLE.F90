MODULE OpacityModule_TABLE

  USE mpi, ONLY: MPI_COMM_WORLD, MPI_ABORT

#ifdef MICROPHYSICS_WEAKLIB

  ! --- weaklib modules --------------------------

  USE wlIOModuleHDF, ONLY: &
    InitializeHDF, &
    FinalizeHDF
  USE wlOpacityTableIOModuleHDF, ONLY: &
    ReadOpacityTableHDF
  USE wlOpacityTableModule, ONLY: &
    OpacityTableType, &
    DeAllocateOpacityTable
  USE wlInterpolationModule, ONLY: &
    LogInterpolateSingleVariable_1D3D_Custom, &
    LogInterpolateSingleVariable_2D_Custom_Point
  USE wlGridModule, ONLY: &
    MakeLogGrid
  USE wlInterpolationUtilitiesModule, ONLY: &
    GetIndexAndDelta_Lin, &
    GetIndexAndDelta_Log
  USE wlNeutralCurrentCorrectionsModule, ONLY: &
    ComputeNCWeakMagnetismCorrection
  USE wlSemiLeptonicOpacityModule2D, ONLY: &
    gauleg
  USE wlLeptonicOpacityTableIOModule, ONLY: ReadLeptonicOpacityTables,FinalizeLeptonicOpacityTables,GetLoadedLeptonicTables
  USE wlEOSConstantsModule, ONLY: kmev
  USE EquationOfStateModule_TABLE, ONLY: ComputeNeutronChemicalPotential_TABLE, &
    ComputeProtonChemicalPotential_TABLE,ComputeNeutronEffectiveMass_TABLE, &
    ComputeProtonEffectiveMass_TABLE,ComputeNeutronSelfEnergy_TABLE,ComputeProtonSelfEnergy_TABLE

  ! ----------------------------------------------

#endif

  USE KindModule, ONLY: &
    DP, Zero,One,TwoPi
  USE PhysicalConstantsModule, ONLY: AvogadroConstantMKS,hbarMeVs,SpeedOfLightCGS
  USE UnitsModule, ONLY: &
    Gram, &
    Centimeter, &
    Kelvin, &
    MeV
  USE ProgramHeaderModule, ONLY: &
    nE, &
    nNodesE
  USE MeshModule, ONLY: &
    MeshE, &
    NodeCoordinate
  USE ReferenceElementModuleE, ONLY: &
    WeightsE
  USE RadiationFieldsModule, ONLY: &
    iNuM, iNuM_Bar

#if defined(MICROPHYSICS_WEAKLIB)
  USE wlInterpolationUtilitiesModule, ONLY: Index1D,LinearInterp4D_4DArray_Point,LinearInterpDeriv4D_4DArray_Point, &
    LinearInterp2D_4DArray_2DAligned_Point,LinearInterpDeriv2D_4DArray_2DAligned_Point, &
    LinearInterp3D_3DArray_Point,LinearInterpDeriv3D_3DArray_Point
#endif

  IMPLICIT NONE
  PRIVATE

  ! Shared, unchanged native collision-kernel normalizations. The ordinary
  ! opacity owner imports these as well; no second physical formula/backend.
  PUBLIC :: GetCollisionKernelScale,UnitNNS,UnitNES,UnitPair,Brem_const
  REAL(DP), PARAMETER :: UnitNNS  = One / ( Centimeter * MeV**3 )
  REAL(DP), PARAMETER :: UnitNES  = One / ( Centimeter * MeV**3 )
  REAL(DP), PARAMETER :: UnitPair = One / ( Centimeter * MeV**3 )
  REAL(DP), PARAMETER :: UnitBrem = One / ( Centimeter * MeV**3 )

  REAL(DP), PARAMETER :: C_A      = -1.26d0/2.0d0 ! C_A from HR98
  REAL(DP), PARAMETER :: G_F      = 1.166d-11 ! G_F from HR98 in [MeV**-2]
  REAL(DP), PARAMETER :: nb_14    = AvogadroConstantMKS * 1d14
  REAL(DP), PARAMETER :: Brem_const = C_A**2 * G_F**2 * nb_14 &
                                    * hbarMeVs**2 * SpeedOfLightCGS**2 &
                                    / TwoPi**3 * UnitBrem


  PUBLIC :: FermiDirac_Scalar
  PUBLIC :: DivideByFermiDirac

  LOGICAL, PARAMETER :: InterpTest = .TRUE.
  ! Read-only startup provenance; no extra table or query-time work.
  CHARACTER(256), PUBLIC, PROTECTED :: &
    OpacityTableName_EmAb, &
    OpacityTableName_Iso,  &
    OpacityTableName_NNS,  &
    OpacityTableName_NES,  &
    OpacityTableName_Pair, &
    OpacityTableName_Brem
  CHARACTER(256), PUBLIC, PROTECTED :: LeptonicTableFiles(3)=''
  INTEGER :: &
    nOpacities_NNS, nMoments_NNS, nPointsT_NNS, nPointsMuB_NNS
  LOGICAL, PUBLIC :: IsoTableLoaded = .FALSE.
  LOGICAL, PUBLIC :: IsoIncludesNucleonScattering = .FALSE.
  INTEGER :: &
    nOpacities_NES, nMoments_NES, nPointsT_NES, nPointsEta_NES
  INTEGER :: &
    nOpacities_Pair, nMoments_Pair, nPointsT_Pair, nPointsEta_Pair
  INTEGER :: &
    nOpacities_Brem, nMoments_Brem, nPointsD_Brem, nPointsT_Brem
  INTEGER :: &
    iD_T, iT_T, iY_T, idxE1, idxE2
  REAL(DP) :: &
    dE1, dE2
  REAL(DP), DIMENSION(:), ALLOCATABLE, PUBLIC :: &
    Es_T, Es_EmAb_T, Es_Iso_T, Es_NNS_T, Es_NES_T, Es_Pair_T, Es_Brem_T, &
    Ds_T, Ts_T, Ys_T, Etas_T, MuBs_T, &
    LogEs_T, LogEs_EmAb_T, LogEs_Iso_T, LogEs_NNS_T, LogEs_NES_T, LogEs_Pair_T, LogEs_Brem_T, &
    LogDs_T, LogTs_T, LogEtas_T, &
    Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, LogDs_EC_T, LogTs_EC_T
  REAL(DP), PUBLIC :: EC_dE
  INTEGER, PUBLIC :: EC_nE, EC_iE_max, EC_iNodeE_max
  INTEGER, DIMENSION(:), ALLOCATABLE, PUBLIC :: &
    EC_kfmin, EC_kfmax
  REAL(dp), DIMENSION(:,:), ALLOCATABLE, PUBLIC :: &
    EC_a, EC_b 
  INTEGER, DIMENSION(:,:), ALLOCATABLE, PUBLIC :: &
    EC_ak, EC_bk
  REAL(DP), DIMENSION(:), ALLOCATABLE, PUBLIC :: &
    OS_EmAb, OS_IsoTransport
  REAL(DP), DIMENSION(:,:), ALLOCATABLE, PUBLIC :: &
    OS_Iso, OS_NNS, OS_NES, OS_Pair, OS_Brem
  REAL(DP), DIMENSION(:,:,:,:,:), ALLOCATABLE, PUBLIC :: &
    EmAb_T, IsoTransport_T
!EC table spectrum, integrated onto thornados energy elements
  INTEGER, PUBLIC :: use_EC_table
  REAL(DP), DIMENSION(:), ALLOCATABLE, PUBLIC :: &
    OS_EmAb_EC_spec
  REAL(DP), DIMENSION(:), ALLOCATABLE, PUBLIC :: &
    OS_EmAb_EC_rate
  REAL(dp), DIMENSION(:,:,:,:), ALLOCATABLE, PUBLIC :: &
    EmAb_EC_spec_T
  REAL(dp), DIMENSION(:,:,:), ALLOCATABLE, PUBLIC :: &
    EmAb_EC_rate_T
! Process_T(able), Process_A(ligned)T(able)
  REAL(DP), DIMENSION(:,:,:,:,:,:), ALLOCATABLE, PUBLIC :: &
    Iso_T, NNS_T, NNS_AT, NES_T, NES_AT, &
    Pair_T, Pair_AT, Brem_T, Brem_AT
  REAL(DP), DIMENSION(:), ALLOCATABLE, PUBLIC :: &
    NNS_Xi_Nu_N,    &
    NNS_Xi_Nu_P,    &
    NNS_Xi_NuBar_N, &
    NNS_Xi_NuBar_P
#ifdef MICROPHYSICS_WEAKLIB
  TYPE(OpacityTableType), PUBLIC :: &
    OPACITIES
#endif
  LOGICAL :: Use_OpacityTables
  LOGICAL, PUBLIC :: UseGeneralNES = .FALSE.

  INTEGER, PUBLIC :: EmAb_Muon_Method  ! Method for computing muon EmAb opacities
                                       !  1: elastic approximation (default)
                                       !  2: full-kinematics 2D integral
  INTEGER, PUBLIC :: MuonCCCorrections(3) = [ 1, 1, 0 ]
  INTEGER, PUBLIC :: nE_Muon_2D        ! IF EmAb_Muon_Method == 2, this sets the number
                                       ! of quadrature points used for the integrals
  REAL(DP), DIMENSION(:), ALLOCATABLE, PUBLIC :: &
    MuonCC_QuadratureNodes, MuonCC_QuadratureWeights

  REAL(DP), DIMENSION(6), PUBLIC :: &
    C1, C2, C1_NuPair, C2_NuPair

  REAL(DP) :: EmAb_Nucleon_MinD, EmAb_Nucleon_MaxD ! density cutoffs for EmAb (free nucleon) opacities
  REAL(DP) :: EmAb_Nuclei_MinD, EmAb_Nuclei_MaxD   ! density cutoffs for EmAb (nuclei) opacities
  REAL(DP) :: EmAb_MinD, EmAb_MaxD                 ! density cutoffs for all EmAb opacities (electrons)
  REAL(DP) :: EmAb_Muon_MinD, EmAb_Muon_MaxD       ! density cutoffs for EmAb opacities for muons
  REAL(DP) :: Iso_MinD, Iso_MaxD                   ! density cutoffs for all Iso opacities
  REAL(DP) :: NNS_MinD, NNS_MaxD                   ! density cutoffs for all NNS opacities
  REAL(DP) :: NES_MinD, NES_MaxD                   ! density cutoffs for all NES opacities
  REAL(DP) :: Pair_MinD, Pair_MaxD                 ! density cutoffs for all Pair opacities
  REAL(DP) :: Brem_MinD, Brem_MaxD                 ! density cutoffs for all Brem opacities
  REAL(DP) :: NuPair_MinD, NuPair_MaxD             ! density cutoffs for all NuPair opacities
  REAL(DP) :: NMS_MinD, NMS_MaxD                   ! neutrino-muon scattering
  REAL(DP) :: LFE_MinD, LFE_MaxD                   ! lepton-flavor exchange
  REAL(DP) :: LFC_MinD, LFC_MaxD                   ! lepton-flavor conversion
  REAL(DP) :: IMD_MinD, IMD_MaxD                   ! inverse muon decay
  REAL(DP) :: Op_MinD, Op_MaxD                     ! density cutoffs for all opacities
  REAL(DP) :: EOSTable_MinD, EOSTable_MaxD         ! min and max EOS table densities

  REAL(DP), PARAMETER :: cv       = 0.96d+00 ! weak interaction constant
  REAL(DP), PARAMETER :: ca       = 0.50d+00 ! weak interaction constant

  REAL(DP), PARAMETER :: cv_nu    = 0.50d+00 ! weal interaction constant for electron neutrino pair annihilation  
  REAL(DP), PARAMETER :: ca_nu    = 0.50d+00 ! weal interaction constant for electron neutrino pair annihilation  

  REAL(DP), PARAMETER :: C1_NuE     = ( cv + ca )**2, C2_NuE     = ( cv - ca )**2
  REAL(DP), PARAMETER :: C1_NuE_Bar = ( cv - ca )**2, C2_NuE_Bar = ( cv + ca )**2

  REAL(DP), PARAMETER :: C1_NuM     = ( cv + ca - 2.0d0 )**2, C2_NuM     = ( cv - ca         )**2
  REAL(DP), PARAMETER :: C1_NuM_Bar = ( cv - ca         )**2, C2_NuM_Bar = ( cv + ca - 2.0d0 )**2

  REAL(DP), PARAMETER :: C1_NuT     = ( cv + ca - 2.0d0 )**2, C2_NuT     = ( cv - ca         )**2
  REAL(DP), PARAMETER :: C1_NuT_Bar = ( cv - ca         )**2, C2_NuT_Bar = ( cv + ca - 2.0d0 )**2

#if defined(MICROPHYSICS_WEAKLIB)
  PUBLIC :: ComputeEmAbIsoTables, LocateEmAbIsoTableCell, EvaluateEmAbIsoTableEnergy, &
            ComputeAlignedOpacityTable, FermiScalingInRange
  PUBLIC :: LocateAlignedOpacityCell, EvaluateAlignedOpacityEntry
  PUBLIC :: ComputeNuclearCaptureSpectrum
#endif
  PUBLIC :: InitializeOpacities_TABLE
  PUBLIC :: FinalizeOpacities_TABLE
  PUBLIC :: ComputeAbsorptionOpacity_TABLE
  PUBLIC :: ComputeScatteringOpacity_ES_TABLE
  PUBLIC :: ComputeScatteringOpacity_NES_TABLE

  PUBLIC :: QueryOpacity_EmAb_Nucleon
  PUBLIC :: QueryOpacity_ECTable
  PUBLIC :: QueryOpacity_EmAb
  PUBLIC :: QueryOpacity_EmAb_Muon
  PUBLIC :: QueryOpacity_Iso
  PUBLIC :: QueryOpacity_NNS
  PUBLIC :: QueryOpacity_NES
  PUBLIC :: QueryOpacity_Pair
  PUBLIC :: QueryOpacity_Brem
  PUBLIC :: QueryOpacity_NuPair
  PUBLIC :: QueryOpacity_NMS
  PUBLIC :: QueryOpacity_LFE
  PUBLIC :: QueryOpacity_LFC
  PUBLIC :: QueryOpacity_IMD
  PUBLIC :: QueryOpacity

#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET &
    !$OMP ( LogEs_T, LogEs_EmAb_T, LogEs_Iso_T, LogEs_NNS_T, LogEs_NES_T, LogEs_Pair_T, LogEs_Brem_T, &
    !$OMP   LogDs_T, LogTs_T, Ys_T,                &
    !$OMP   LogEtas_T, MuBs_T, UseGeneralNES, &
    !$OMP   IsoTableLoaded, IsoIncludesNucleonScattering, &
    !$OMP   Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, LogDs_EC_T, LogTs_EC_T, &
    !$OMP   OS_EmAb, OS_Iso, OS_IsoTransport, OS_NNS, OS_NES, &
    !$OMP   OS_Pair, OS_Brem,                               &
    !$OMP   EmAb_T, Iso_T, IsoTransport_T, NNS_T, NNS_AT, NES_T, NES_AT, &
    !$OMP   Pair_T, Pair_AT, Brem_T, Brem_AT,               &
    !$OMP   C1, C2, C1_NuPair, C2_NuPair,                   &
    !$OMP   use_EC_table, OS_EmAb_EC_rate, OS_EmAb_EC_spec, &
    !$OMP   EmAb_EC_rate_T, EmAb_EC_spec_T, EC_nE, EC_dE,   &
    !$OMP   EC_iE_max, EC_iNodeE_max, EC_kfmin, EC_kfmax,   &
    !$OMP   EC_a, EC_b, EC_ak, EC_bk,                       &
    !$OMP   EmAb_Nucleon_MinD, EmAb_Nucleon_MaxD,           &
    !$OMP   EmAb_Nuclei_MinD, EmAb_Nuclei_MaxD,             &
    !$OMP   EmAb_MinD, EmAb_MaxD,                           &
    !$OMP   EmAb_Muon_MinD, EmAb_Muon_MaxD,                 &
    !$OMP   EmAb_Muon_Method, nE_Muon_2D, MuonCCCorrections, &
    !$OMP   MuonCC_QuadratureNodes, MuonCC_QuadratureWeights, &
    !$OMP   Iso_MinD, Iso_MaxD,                             &
    !$OMP   NNS_MinD, NNS_MaxD,                             &
    !$OMP   NES_MinD, NES_MaxD,                             &
    !$OMP   Pair_MinD, Pair_MaxD,                           &
    !$OMP   Brem_MinD, Brem_MaxD,                           &
    !$OMP   NuPair_MinD, NuPair_MaxD,                       &
    !$OMP   NMS_MinD, NMS_MaxD, LFE_MinD, LFE_MaxD,         &
    !$OMP   LFC_MinD, LFC_MaxD, IMD_MinD, IMD_MaxD,         &
    !$OMP   Op_MinD, Op_MaxD,                               &
    !$OMP   NNS_Xi_Nu_N, NNS_Xi_Nu_P,                       &
    !$OMP   NNS_Xi_NuBar_N, NNS_Xi_NuBar_P )
#elif defined(THORNADO_OACC)
    !$ACC DECLARE CREATE &
    !$ACC ( LogEs_T, LogEs_EmAb_T, LogEs_Iso_T, LogEs_NNS_T, LogEs_NES_T, LogEs_Pair_T, LogEs_Brem_T, &
    !$ACC   LogDs_T, LogTs_T, Ys_T,                &
    !$ACC   LogEtas_T, MuBs_T, UseGeneralNES, &
    !$ACC   IsoTableLoaded, IsoIncludesNucleonScattering, &
    !$ACC   Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, LogDs_EC_T, LogTs_EC_T, &
    !$ACC   OS_EmAb, OS_Iso, OS_IsoTransport, OS_NNS, OS_NES, &
    !$ACC   OS_Pair, OS_Brem,                               &
    !$ACC   EmAb_T, Iso_T, IsoTransport_T, NNS_T, NNS_AT, NES_T, NES_AT, &
    !$ACC   Pair_T, Pair_AT, Brem_T, Brem_AT,               &
    !$ACC   C1, C2, C1_NuPair, C2_NuPair,                   &
    !$ACC   use_EC_table, OS_EmAb_EC_rate, OS_EmAb_EC_spec, &
    !$ACC   EmAb_EC_rate_T, EmAb_EC_spec_T, EC_nE, EC_dE,   &
    !$ACC   EC_iE_max, EC_iNodeE_max, EC_kfmin, EC_kfmax,   &
    !$ACC   EC_a, EC_b, EC_ak, EC_bk,                       &
    !$ACC   EmAb_Nucleon_MinD, EmAb_Nucleon_MaxD,           &
    !$ACC   EmAb_Nuclei_MinD, EmAb_Nuclei_MaxD,             &
    !$ACC   EmAb_MinD, EmAb_MaxD,                           &
    !$ACC   EmAb_Muon_MinD, EmAb_Muon_MaxD,                 &
    !$ACC   EmAb_Muon_Method, nE_Muon_2D, MuonCCCorrections, &
    !$ACC   MuonCC_QuadratureNodes, MuonCC_QuadratureWeights, &
    !$ACC   Iso_MinD, Iso_MaxD,                             &
    !$ACC   NNS_MinD, NNS_MaxD,                             &
    !$ACC   NES_MinD, NES_MaxD,                             &
    !$ACC   Pair_MinD, Pair_MaxD,                           &
    !$ACC   Brem_MinD, Brem_MaxD,                           &
    !$ACC   NuPair_MinD, NuPair_MaxD,                       &
    !$ACC   NMS_MinD, NMS_MaxD, LFE_MinD, LFE_MaxD,         &
    !$ACC   LFC_MinD, LFC_MaxD, IMD_MinD, IMD_MaxD,         &
    !$ACC   Op_MinD, Op_MaxD,                               &
    !$ACC   NNS_Xi_Nu_N, NNS_Xi_Nu_P,                       &
    !$ACC   NNS_Xi_NuBar_N, NNS_Xi_NuBar_P )
#endif

CONTAINS

  PURE FUNCTION GetCollisionKernelScale( Process ) RESULT(MagnitudeScale)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER, INTENT(in) :: Process
    REAL(DP) :: MagnitudeScale
    MagnitudeScale = One
    SELECT CASE(Process)
      CASE(1)
        MagnitudeScale = UnitNNS
      CASE(2)
        MagnitudeScale = UnitNES
      CASE(3,4)
        MagnitudeScale = UnitPair
      CASE(5)
        MagnitudeScale = 3.0_DP*Brem_const
    END SELECT
  END FUNCTION GetCollisionKernelScale


  FUNCTION FermiDirac_Scalar( E, Mu, kT ) RESULT( FermiDirac )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Occupation at scalar energy E and total chemical potential Mu, with
    ! positive thermal energy kT in the same units. No argument is modified.
    ! Used by the equilibrium and opacity owners; no limiter is applied here.
    ! For a dilute occupation, forming E-Mu can erase a representable Mu
    ! response. Evaluate exp(-E/kT)*exp(Mu/kT) separately where both factors
    ! and their product have normal range. Outside that domain retain the
    ! bounded logistic evaluation; neither branch forms an overflowing exp(X).
    REAL(DP), INTENT(in) :: E, Mu, kT
    REAL(DP) :: FermiDirac

    ! Each separate exponent is bounded by -log(sqrt(tiny)). Their product
    ! then lies between tiny and one on this dilute branch. This is an
    ! arithmetic range boundary, not a physical cutoff or tuning parameter.
    REAL(DP), PARAMETER :: LogNormalFactorLimit = -LOG(SQRT(TINY(One)))
    REAL(DP) :: X, Z, EnergyFactor, ChemicalPotentialFactor

    ! The factor one-half is the exact Sterbenz subtraction boundary:
    ! positive Mu in [E/2,E] already gives an exact E-Mu subtraction.
    ! Divide by LogNormalFactorLimit in the guards so the checks themselves
    ! cannot overflow by multiplying a large kT by this range boundary.
    IF((E > Zero).AND.((Mu < 0.5_DP * E).AND.((E / LogNormalFactorLimit <= kT).AND.(ABS(Mu) / LogNormalFactorLimit <= kT))))THEN
      EnergyFactor = EXP( - E / kT )
      ChemicalPotentialFactor = EXP( Mu / kT )
      Z = EnergyFactor * ChemicalPotentialFactor
      FermiDirac = Z / ( One + Z )
      RETURN
    END IF

    X = ( E - Mu ) / kT
    Z = EXP( - ABS(X) )
    FermiDirac = MERGE( Z, One, X >= Zero ) / ( One + Z )

    RETURN
  END FUNCTION FermiDirac_Scalar


  FUNCTION DivideByFermiDirac( Value, X ) RESULT( Quotient )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Shared existing charged-current coefficient normalization, moved from
    ! NeutrinoOpacitiesComputationModule without changing its arithmetic.
    ! Value*(1+exp(X)), including representable results when exp(X) overflows.
    ! Safe positive argument threshold well below -LOG(TINY(1.0_DP)) = 708.396
    ! so EXP(-X) >= 5.1e-283 remains strictly normal even under FTZ arithmetic.
    REAL(DP), PARAMETER :: FermiExpSafeBound = 650.0_DP
    REAL(DP),INTENT(in)::Value,X
    REAL(DP)::Quotient,Z
    IF(Value==Zero)THEN
      Quotient=Zero
    ELSE IF(X<=Zero)THEN
      Quotient=Value*(One+EXP(X))
    ELSE IF(X<FermiExpSafeBound)THEN
      Z=EXP(-X)
      Quotient=(Value/Z)*(One+Z)
    ELSE
      Quotient=Value+EXP(LOG(Value)+X)
    END IF
  END FUNCTION DivideByFermiDirac

#if defined(MICROPHYSICS_WEAKLIB)


  LOGICAL FUNCTION FermiScalingInRange(Value,X) RESULT(InRange)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), PARAMETER :: FermiExpSafeBound = 650.0_DP
    REAL(DP),INTENT(in)::Value,X
    REAL(DP)::Z,MaximumValue,LogarithmicValue,ExponentialPart
    InRange=.TRUE.
    IF(Value==0.0_DP)RETURN
    IF(X<=0.0_DP)THEN
      MaximumValue=HUGE(1.0_DP)/(1.0_DP+EXP(X))
      InRange=Value<=MaximumValue
    ELSE IF(X<FermiExpSafeBound)THEN
      Z=EXP(-X)
      MaximumValue=(HUGE(1.0_DP)/(1.0_DP+Z))*Z
      InRange=Value<=MaximumValue
    ELSE
      LogarithmicValue=LOG(Value)
      InRange=.FALSE.
      IF(X>LOG(HUGE(1.0_DP))-LogarithmicValue)RETURN
      ExponentialPart=EXP(LogarithmicValue+X)
      InRange=Value<=HUGE(1.0_DP)-ExponentialPart
    END IF
  END FUNCTION FermiScalingInRange

#endif

#if defined(MICROPHYSICS_WEAKLIB)


  SUBROUTINE ComputeAlignedOpacityTable (Process, &
      Component, &
      Enabled, &
      Coordinate, &
      Kernel, &
      Error)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Raw zeroth-moment conventional tables in their existing aligned owner.
    ! Process IDs: 1=NNS, 2=legacy NES, 3=Pair, 4=NuPair, 5=Brem.
    ! Coordinates are the ACTUAL stored axes, with their complete actions:
    ! NNS=(log10(T/K),mu_b/MeV), NES/Pair/NuPair=(log10(T/K),log10(eta)),
    ! Brem uses log10 of each pp/nn/np density in g/cm^3 and log10(T/K).
    ! The caller supplies the existing composition, weak-magnetism and response factors.
    ! Component selects n/p for NNS, I/II for NES/Pair, and 1 for Brem.
    ! Only iE1<=iE2 is defined by the existing aligned-kernel contract.
    ! The complementary energy orientation is formed by the rate/event
    ! adapter using the original I/II swap and balance rules, not by
    ! interpolating the unused lower triangle. It is returned as zero here.
    ! No species coupling, normalization or discrete balance is applied twice.
    INTEGER,INTENT(in)::Process,Component
    LOGICAL,INTENT(in)::Enabled
    REAL(DP),INTENT(in)::Coordinate(2)
    REAL(DP),INTENT(out)::Kernel(:,:)
    INTEGER,INTENT(out)::Error
    INTEGER :: Primary(2)
    REAL(DP) :: Fractions(2)
    Kernel=0.0_DP
    Error=1
    IF(.NOT.(Enabled))THEN
      Error=0
      RETURN
    END IF
    IF((Process<1).OR.((Process>5).OR.((Component<1).OR.(Component>2))))RETURN
    IF(SIZE(Kernel,1)/=SIZE(Kernel,2))RETURN
    IF((Process==5).AND.(Component/=1))RETURN
    ! Values reuse the existing locator and WeakLib interpolant, with no
    ! incident-cell actions or derivative cache on the coupled solver path.
      IF(.NOT.(ALLOCATED(LogTs_T)))RETURN
      IF(Process==5)THEN
        IF(.NOT.(ALLOCATED(LogDs_T)))RETURN
        CALL LocateOpacityCoordinate(Coordinate(1),Grid=LogDs_T,Primary=Primary(1), &
                                            FractionValue=Fractions(1),Error=Error,AllowBoundaryExtrapolation_Option=.TRUE.)
      ELSE
        CALL LocateOpacityCoordinate(Coordinate(1),Grid=LogTs_T,Primary=Primary(1), &
                                            FractionValue=Fractions(1),Error=Error,AllowBoundaryExtrapolation_Option=.TRUE.)
      END IF
      IF(Error/=0)RETURN
      SELECT CASE(Process)
      CASE(1)
        IF((.NOT.(ALLOCATED(MuBs_T))).OR.((.NOT.(ALLOCATED(NNS_AT))).OR.(.NOT.(ALLOCATED(OS_NNS)))))RETURN
        CALL LocateOpacityCoordinate(Coordinate(2),Grid=MuBs_T,Primary=Primary(2), &
                                            FractionValue=Fractions(2),Error=Error,AllowBoundaryExtrapolation_Option=.TRUE.)
      CASE(2:4)
        IF(.NOT.(ALLOCATED(LogEtas_T)))RETURN
        CALL LocateOpacityCoordinate(Coordinate(2),Grid=LogEtas_T,Primary=Primary(2), &
                                            FractionValue=Fractions(2),Error=Error,AllowBoundaryExtrapolation_Option=.TRUE.)
      CASE(5)
        CALL LocateOpacityCoordinate(Coordinate(2),Grid=LogTs_T,Primary=Primary(2), &
                                            FractionValue=Fractions(2),Error=Error,AllowBoundaryExtrapolation_Option=.TRUE.)
      END SELECT
      IF(Error/=0)RETURN
      SELECT CASE(Process)
      CASE(1)
        IF((.NOT.(ALLOCATED(NNS_AT))).OR.(.NOT.(ALLOCATED(OS_NNS))))RETURN
        CALL AlignedTableInterpolation(Primary,Fractions,OffsetValue=OS_NNS(Component,1), &
                                              Table=NNS_AT(:,:,:,:,1,Component),Kernel=Kernel,Error=Error)
        IF(Error/=0)RETURN
        CALL EnforceNNSKernelBounds(Component,Primary,Kernel)
      CASE(2)
        IF((.NOT.(ALLOCATED(NES_AT))).OR.(.NOT.(ALLOCATED(OS_NES))))RETURN
        CALL AlignedTableInterpolation(Primary,Fractions,OffsetValue=OS_NES(1,Component), &
                                              Table=NES_AT(:,:,:,:,Component,1),Kernel=Kernel,Error=Error)
      CASE(3,4)
        IF((.NOT.(ALLOCATED(Pair_AT))).OR.(.NOT.(ALLOCATED(OS_Pair))))RETURN
        CALL AlignedTableInterpolation(Primary,Fractions,OffsetValue=OS_Pair(1,Component), &
                                              Table=Pair_AT(:,:,:,:,Component,1),Kernel=Kernel,Error=Error)
      CASE(5)
        IF((.NOT.(ALLOCATED(Brem_AT))).OR.(.NOT.(ALLOCATED(OS_Brem))))RETURN
        CALL AlignedTableInterpolation(Primary,Fractions,OffsetValue=OS_Brem(1,1), &
                                              Table=Brem_AT(:,:,:,:,1,1),Kernel=Kernel,Error=Error)
      END SELECT
      RETURN
  END SUBROUTINE ComputeAlignedOpacityTable

  SUBROUTINE EnforceNNSKernelBounds(Component,Primary,Kernel)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
      ! Process=1 selects the NONNEGATIVE NNS zeroth moment. Its table stores
      ! log10(Kernel+OS_NNS(Component,1)). A cell whose four logarithms are
      ! at/below log10(OS_NNS(Component,1)) encodes zero; return exact zero
      ! rather than signed roundoff noise after subtracting the offset.
      INTEGER,  INTENT(in)    :: Component, Primary(2)
      REAL(DP), INTENT(inout) :: Kernel(:,:)
      INTEGER  :: iE1, iE2
      REAL(DP) :: LogOffset, CellMax

      LogOffset = -HUGE(1.0_DP)
      IF ( OS_NNS(Component,1) > 0.0_DP ) LogOffset = LOG10( OS_NNS(Component,1) )
      DO iE2 = 1, SIZE( Kernel, 2 )
        DO iE1 = 1, iE2
          CellMax = MAX( NNS_AT(iE1,iE2,Primary(1),  Primary(2),  1,Component), &
                         NNS_AT(iE1,iE2,Primary(1)+1,Primary(2),  1,Component), &
                         NNS_AT(iE1,iE2,Primary(1),  Primary(2)+1,1,Component), &
                         NNS_AT(iE1,iE2,Primary(1)+1,Primary(2)+1,1,Component) )
          IF ( CellMax <= LogOffset .OR. Kernel(iE1,iE2) < 0.0_DP ) Kernel(iE1,iE2) = 0.0_DP
        END DO
      END DO
  END SUBROUTINE EnforceNNSKernelBounds

  SUBROUTINE AlignedTableInterpolation (Primary, &
      Fractions, &
      OffsetValue, &
      Table, &
      Kernel, &
      Error)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,INTENT(in)::Primary(2)
    REAL(DP),INTENT(in)::Fractions(2),OffsetValue,Table(:,:,:,:)
    REAL(DP),INTENT(out)::Kernel(:,:)
    INTEGER,INTENT(out)::Error
    REAL(DP), PARAMETER :: Ln10 = LOG( 10.0_DP )
    INTEGER  :: nE, iE1, iE2, i1, i2
    REAL(DP) :: w00, w10, w01, w11

    Kernel = 0.0_DP
    Error  = 1
    nE     = SIZE( Kernel, 1 )
    IF ( nE /= SIZE( Table, 1 ) .OR. SIZE( Kernel, 2 ) /= SIZE( Table, 2 ) ) RETURN
    IF ( ANY( Primary < 1 ) .OR. Primary(1) >= SIZE( Table, 3 ) .OR. Primary(2) >= SIZE( Table, 4 ) ) RETURN

    i1  = Primary(1)
    i2  = Primary(2)
    w00 = ( 1.0_DP - Fractions(1) ) * ( 1.0_DP - Fractions(2) ) * Ln10
    w10 = Fractions(1)              * ( 1.0_DP - Fractions(2) ) * Ln10
    w01 = ( 1.0_DP - Fractions(1) ) * Fractions(2)              * Ln10
    w11 = Fractions(1)              * Fractions(2)              * Ln10

    DO iE2 = 1, SIZE( Kernel, 2 )
      DO iE1 = 1, iE2
        Kernel(iE1,iE2) = EXP( w00 * Table(iE1,iE2,i1,  i2  ) &
                             + w10 * Table(iE1,iE2,i1+1,i2  ) &
                             + w01 * Table(iE1,iE2,i1,  i2+1) &
                             + w11 * Table(iE1,iE2,i1+1,i2+1) ) - OffsetValue
      END DO
    END DO
    Error = 0
    RETURN
  END SUBROUTINE AlignedTableInterpolation


  SUBROUTINE LocateAlignedOpacityCell &
    ( Process, Component, Coord1, Coord2, Primary, Fractions, Error )
    ! Locate the 2D table cell (Primary, Fractions) and validate table bounds once
    ! per spatial point for parallel per-pair aligned-table evaluation via
    ! EvaluateAlignedOpacityEntry. Identical grids, boundary extrapolation, and
    ! validation to ComputeAlignedOpacityTable (Process: 1=NNS, 2=NES, 3=Pair,
    ! 4=NuPair, 5=Brem).
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: Process, Component
    REAL(DP), INTENT(in)  :: Coord1, Coord2
    INTEGER,  INTENT(out) :: Primary(2)
    REAL(DP), INTENT(out) :: Fractions(2)
    INTEGER,  INTENT(out) :: Error

    INTEGER :: Dim3, Dim4

    Primary   = 0
    Fractions = 0.0_DP
    Error     = 1
    IF ( Process < 1 .OR. Process > 5 .OR. Component < 1 .OR. Component > 2 ) RETURN
    IF ( Process == 5 .AND. Component /= 1 ) RETURN
    IF ( .NOT. ALLOCATED( LogTs_T ) ) RETURN

    IF ( Process == 5 ) THEN
      IF ( .NOT. ALLOCATED( LogDs_T ) ) RETURN
      CALL LocateOpacityCoordinate( Coord1, Grid=LogDs_T, Primary=Primary(1), &
                                    FractionValue=Fractions(1), Error=Error, &
                                    AllowBoundaryExtrapolation_Option=.TRUE. )
    ELSE
      CALL LocateOpacityCoordinate( Coord1, Grid=LogTs_T, Primary=Primary(1), &
                                    FractionValue=Fractions(1), Error=Error, &
                                    AllowBoundaryExtrapolation_Option=.TRUE. )
    END IF
    IF ( Error /= 0 ) RETURN

    SELECT CASE ( Process )
    CASE ( 1 )
      IF ( .NOT. ALLOCATED( MuBs_T ) .OR. .NOT. ALLOCATED( NNS_AT ) .OR. .NOT. ALLOCATED( OS_NNS ) ) THEN
        Error = 1
        RETURN
      END IF
      CALL LocateOpacityCoordinate( Coord2, Grid=MuBs_T, Primary=Primary(2), &
                                    FractionValue=Fractions(2), Error=Error, &
                                    AllowBoundaryExtrapolation_Option=.TRUE. )
      Dim3 = SIZE( NNS_AT, 3 )
      Dim4 = SIZE( NNS_AT, 4 )
    CASE ( 2:4 )
      IF ( .NOT. ALLOCATED( LogEtas_T ) ) THEN
        Error = 1
        RETURN
      END IF
      IF ( Process == 2 ) THEN
        IF ( .NOT. ALLOCATED( NES_AT ) .OR. .NOT. ALLOCATED( OS_NES ) ) THEN
          Error = 1
          RETURN
        END IF
        Dim3 = SIZE( NES_AT, 3 )
        Dim4 = SIZE( NES_AT, 4 )
      ELSE
        IF ( .NOT. ALLOCATED( Pair_AT ) .OR. .NOT. ALLOCATED( OS_Pair ) ) THEN
          Error = 1
          RETURN
        END IF
        Dim3 = SIZE( Pair_AT, 3 )
        Dim4 = SIZE( Pair_AT, 4 )
      END IF
      CALL LocateOpacityCoordinate( Coord2, Grid=LogEtas_T, Primary=Primary(2), &
                                    FractionValue=Fractions(2), Error=Error, &
                                    AllowBoundaryExtrapolation_Option=.TRUE. )
    CASE ( 5 )
      IF ( .NOT. ALLOCATED( Brem_AT ) .OR. .NOT. ALLOCATED( OS_Brem ) ) THEN
        Error = 1
        RETURN
      END IF
      CALL LocateOpacityCoordinate( Coord2, Grid=LogTs_T, Primary=Primary(2), &
                                    FractionValue=Fractions(2), Error=Error, &
                                    AllowBoundaryExtrapolation_Option=.TRUE. )
      Dim3 = SIZE( Brem_AT, 3 )
      Dim4 = SIZE( Brem_AT, 4 )
    END SELECT
    IF ( Error /= 0 ) RETURN

    IF ( Primary(1) < 1 .OR. Primary(1) >= Dim3 .OR. Primary(2) < 1 .OR. Primary(2) >= Dim4 ) THEN
      Error = 1
      RETURN
    END IF
    Error = 0
  END SUBROUTINE LocateAlignedOpacityCell


  PURE REAL(DP) FUNCTION EvaluateAlignedOpacityEntry &
    ( Process, Component, Primary, Fractions, iE1, iE2 ) RESULT( KernelVal )
    ! Evaluate a single upper-triangle entry (iE1 <= iE2) of an aligned opacity
    ! table using pre-validated cell coordinates (Primary, Fractions) from
    ! LocateAlignedOpacityCell. Bit-identical to ComputeAlignedOpacityTable,
    ! including NNS non-negativity/log-offset enforcement.
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in) :: Process, Component, Primary(2), iE1, iE2
    REAL(DP), INTENT(in) :: Fractions(2)

    REAL(DP), PARAMETER :: Ln10 = LOG( 10.0_DP )
    INTEGER  :: i1, i2
    REAL(DP) :: w00, w10, w01, w11, t00, t10, t01, t11, LogOffset, CellMax

    i1  = Primary(1)
    i2  = Primary(2)
    w00 = ( 1.0_DP - Fractions(1) ) * ( 1.0_DP - Fractions(2) ) * Ln10
    w10 = Fractions(1)              * ( 1.0_DP - Fractions(2) ) * Ln10
    w01 = ( 1.0_DP - Fractions(1) ) * Fractions(2)              * Ln10
    w11 = Fractions(1)              * Fractions(2)              * Ln10

    SELECT CASE ( Process )
    CASE ( 1 )
      t00 = NNS_AT(iE1,iE2,i1,  i2,  1,Component)
      t10 = NNS_AT(iE1,iE2,i1+1,i2,  1,Component)
      t01 = NNS_AT(iE1,iE2,i1,  i2+1,1,Component)
      t11 = NNS_AT(iE1,iE2,i1+1,i2+1,1,Component)
      KernelVal = EXP( w00 * t00 + w10 * t10 + w01 * t01 + w11 * t11 ) - OS_NNS(Component,1)
      LogOffset = -HUGE( 1.0_DP )
      IF ( OS_NNS(Component,1) > 0.0_DP ) LogOffset = LOG10( OS_NNS(Component,1) )
      CellMax = MAX( t00, t10, t01, t11 )
      IF ( CellMax <= LogOffset .OR. KernelVal < 0.0_DP ) KernelVal = 0.0_DP
    CASE ( 2 )
      KernelVal = EXP( w00 * NES_AT(iE1,iE2,i1,  i2,  Component,1) &
                     + w10 * NES_AT(iE1,iE2,i1+1,i2,  Component,1) &
                     + w01 * NES_AT(iE1,iE2,i1,  i2+1,Component,1) &
                     + w11 * NES_AT(iE1,iE2,i1+1,i2+1,Component,1) ) - OS_NES(1,Component)
    CASE ( 3, 4 )
      KernelVal = EXP( w00 * Pair_AT(iE1,iE2,i1,  i2,  Component,1) &
                     + w10 * Pair_AT(iE1,iE2,i1+1,i2,  Component,1) &
                     + w01 * Pair_AT(iE1,iE2,i1,  i2+1,Component,1) &
                     + w11 * Pair_AT(iE1,iE2,i1+1,i2+1,Component,1) ) - OS_Pair(1,Component)
    CASE ( 5 )
      KernelVal = EXP( w00 * Brem_AT(iE1,iE2,i1,  i2,  1,1) &
                     + w10 * Brem_AT(iE1,iE2,i1+1,i2,  1,1) &
                     + w01 * Brem_AT(iE1,iE2,i1,  i2+1,1,1) &
                     + w11 * Brem_AT(iE1,iE2,i1+1,i2+1,1,1) ) - OS_Brem(1,1)
    CASE DEFAULT
      KernelVal = 0.0_DP
    END SELECT
  END FUNCTION EvaluateAlignedOpacityEntry
#endif

#if defined(MICROPHYSICS_WEAKLIB)
  SUBROUTINE ComputeEmAbIsoTables (D, &
      T, &
      Ye, &
      Ym, &
      EnergyCell, &
      EnergyFraction, &
      IsoEnergyCell, &
      IsoEnergyFraction, &
      IncludeElectron, &
      IncludeIso, &
      ChiElectron, &
      PhiIso, &
      Error, &
      TransportOnly_Option)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    ! Design v2/processmap: existing electron EmAb relaxation and both Iso
    ! moments, using the SAME initialized log tables and WeakLib interpolants.
    ! Physical inputs/actions use Thornado units. EnergyCell/EnergyFraction are
    ! prepared once on LogEs_EmAb_T and IsoEnergyCell/IsoEnergyFraction are
    ! prepared once on LogEs_Iso_T so EmAb and Iso may use distinct energy grids
    ! (e.g. logarithmic EmAb and geometric Iso). Output ChiElectron is 1/length;
    ! PhiIso is 1/(length*energy^2), chiral then angular-moment indexing.
    REAL(DP),INTENT(in)::D,T,Ye,Ym,EnergyFraction(:),IsoEnergyFraction(:)
    INTEGER,INTENT(in)::EnergyCell(:),IsoEnergyCell(:)
    LOGICAL,INTENT(in)::IncludeElectron,IncludeIso
    REAL(DP),INTENT(out)::ChiElectron(:,:)
    REAL(DP),INTENT(out)::PhiIso(:,:,:)
    INTEGER,INTENT(out)::Error
    LOGICAL,INTENT(in),OPTIONAL::TransportOnly_Option
    REAL(DP), PARAMETER :: Ln10 = LOG( 10.0_DP )
    INTEGER :: nEnergy, &
      Primary(4,2), &
      iE, iE0, iD, iT, iYe, iYp, &
      iChiral, &
      iMoment
    REAL(DP) :: Fractions(4,2)
    REAL(DP) :: Value, UnitsFactor, dE, OmE, LoVal, HiVal
    REAL(DP) :: w000, w100, w010, w110, w001, w101, w011, w111
    REAL(DP) :: q000, q100, q010, q110, q001, q101, q011, q111
    REAL(DP) :: dD, OmD, dT, OmT, dY, OmY
    LOGICAL::Wanted(2),TransportOnly
    ChiElectron=0.0_DP
    PhiIso=0.0_DP
    Error=1
    TransportOnly=.FALSE.
    IF(PRESENT(TransportOnly_Option))TransportOnly=TransportOnly_Option
    nEnergy=SIZE(EnergyCell)
    IF((SIZE(EnergyFraction)/=nEnergy).OR.(ANY(SHAPE(ChiElectron)/=[nEnergy,2])))RETURN
    IF((SIZE(IsoEnergyCell)/=nEnergy).OR.(SIZE(IsoEnergyFraction)/=nEnergy))RETURN
    IF(ANY(SHAPE(PhiIso)/=[nEnergy,2,2]))RETURN
    Wanted=[IncludeElectron,IncludeIso]
    IF(.NOT.(ANY(Wanted)))THEN
      Error=0
      RETURN
    END IF
    IF ( .NOT. ALLOCATED( LogDs_T ) .OR. .NOT. ALLOCATED( LogTs_T ) .OR. .NOT. ALLOCATED( Ys_T ) ) RETURN
    IF((D<=0.0_DP).OR.(T<=0.0_DP))RETURN
    IF(IncludeElectron)THEN
      IF ( .NOT. ALLOCATED( LogEs_EmAb_T ) ) RETURN
      IF ( ANY(EnergyCell < 1) .OR. ANY(EnergyCell >= SIZE(LogEs_EmAb_T)) ) RETURN
      IF((.NOT.(ALLOCATED(EmAb_T))).OR.(.NOT.(ALLOCATED(OS_EmAb))))RETURN
    END IF
    IF(IncludeIso)THEN
      IF ( .NOT. ALLOCATED( LogEs_Iso_T ) ) RETURN
      IF ( ANY(IsoEnergyCell < 1) .OR. ANY(IsoEnergyCell >= SIZE(LogEs_Iso_T)) ) RETURN
      IF(TransportOnly)THEN
        IF((.NOT.(ALLOCATED(IsoTransport_T))).OR.(.NOT.(ALLOCATED(OS_IsoTransport))))RETURN
      ELSE
        IF((.NOT.(ALLOCATED(Iso_T))).OR.(.NOT.(ALLOCATED(OS_Iso))))RETURN
      END IF
    END IF
    ! The coupled fixed-point caller supplies no directional arguments.
    ! Reuse the same locator, interpolants, axes and native unit conversion.
      Primary=1
      Fractions=0.0_DP
      CALL LocateOpacityCoordinate(LOG10(D/(Gram/Centimeter**3)),Grid=LogDs_T, &
                                          Primary=Primary(2,1),FractionValue=Fractions(2,1),Error=Error)
      IF(Error/=0)RETURN
      CALL LocateOpacityCoordinate(LOG10(T/Kelvin),Grid=LogTs_T, &
                                          Primary=Primary(3,1),FractionValue=Fractions(3,1),Error=Error)
      IF(Error/=0)RETURN
      Primary(:,2)=Primary(:,1)
      Fractions(:,2)=Fractions(:,1)
      IF(IncludeElectron)THEN
        CALL LocateOpacityCoordinate(Ye,Grid=Ys_T,Primary=Primary(4,1), &
                                            FractionValue=Fractions(4,1),Error=Error)
        IF(Error/=0)RETURN
      END IF
      IF(IncludeIso)THEN
        CALL LocateOpacityCoordinate(Ye+Ym,Grid=Ys_T,Primary=Primary(4,2), &
                                            FractionValue=Fractions(4,2),Error=Error)
        IF(Error/=0)RETURN
      END IF
      iD  = Primary(2,1)
      iT  = Primary(3,1)
      dD  = Fractions(2,1); OmD = 1.0_DP - dD
      dT  = Fractions(3,1); OmT = 1.0_DP - dT

      IF(IncludeElectron)THEN
        iYe  = Primary(4,1)
        dY   = Fractions(4,1); OmY = 1.0_DP - dY
        w000 = OmD * OmT * OmY * Ln10
        w100 = dD  * OmT * OmY * Ln10
        w010 = OmD * dT  * OmY * Ln10
        w110 = dD  * dT  * OmY * Ln10
        w001 = OmD * OmT * dY  * Ln10
        w101 = dD  * OmT * dY  * Ln10
        w011 = OmD * dT  * dY  * Ln10
        w111 = dD  * dT  * dY  * Ln10
        UnitsFactor = 1.0_DP / Centimeter
        DO iChiral = 1, 2
          DO iE = 1, nEnergy
            iE0   = EnergyCell(iE)
            dE    = EnergyFraction(iE)
            OmE   = 1.0_DP - dE
            LoVal = w000 * EmAb_T(iE0,  iD,  iT,  iYe,  iChiral) &
                  + w100 * EmAb_T(iE0,  iD+1,iT,  iYe,  iChiral) &
                  + w010 * EmAb_T(iE0,  iD,  iT+1,iYe,  iChiral) &
                  + w110 * EmAb_T(iE0,  iD+1,iT+1,iYe,  iChiral) &
                  + w001 * EmAb_T(iE0,  iD,  iT,  iYe+1,iChiral) &
                  + w101 * EmAb_T(iE0,  iD+1,iT,  iYe+1,iChiral) &
                  + w011 * EmAb_T(iE0,  iD,  iT+1,iYe+1,iChiral) &
                  + w111 * EmAb_T(iE0,  iD+1,iT+1,iYe+1,iChiral)
            HiVal = w000 * EmAb_T(iE0+1,iD,  iT,  iYe,  iChiral) &
                  + w100 * EmAb_T(iE0+1,iD+1,iT,  iYe,  iChiral) &
                  + w010 * EmAb_T(iE0+1,iD,  iT+1,iYe,  iChiral) &
                  + w110 * EmAb_T(iE0+1,iD+1,iT+1,iYe,  iChiral) &
                  + w001 * EmAb_T(iE0+1,iD,  iT,  iYe+1,iChiral) &
                  + w101 * EmAb_T(iE0+1,iD+1,iT,  iYe+1,iChiral) &
                  + w011 * EmAb_T(iE0+1,iD,  iT+1,iYe+1,iChiral) &
                  + w111 * EmAb_T(iE0+1,iD+1,iT+1,iYe+1,iChiral)
            Value = EXP( OmE * LoVal + dE * HiVal ) - OS_EmAb(iChiral)
            ChiElectron(iE,iChiral) = UnitsFactor * Value
          END DO
        END DO
      END IF

      IF(IncludeIso)THEN
        iYp  = Primary(4,2)
        dY   = Fractions(4,2); OmY = 1.0_DP - dY
        q000 = OmD * OmT * OmY * Ln10
        q100 = dD  * OmT * OmY * Ln10
        q010 = OmD * dT  * OmY * Ln10
        q110 = dD  * dT  * OmY * Ln10
        q001 = OmD * OmT * dY  * Ln10
        q101 = dD  * OmT * dY  * Ln10
        q011 = OmD * dT  * dY  * Ln10
        q111 = dD  * dT  * dY  * Ln10
        UnitsFactor = 1.0_DP / ( Centimeter * MeV**2 )
        IF(TransportOnly)THEN
          DO iChiral = 1, 2
            DO iE = 1, nEnergy
              iE0   = IsoEnergyCell(iE)
              dE    = IsoEnergyFraction(iE)
              OmE   = 1.0_DP - dE
              LoVal = q000 * IsoTransport_T(iE0,  iD,  iT,  iYp,  iChiral) &
                    + q100 * IsoTransport_T(iE0,  iD+1,iT,  iYp,  iChiral) &
                    + q010 * IsoTransport_T(iE0,  iD,  iT+1,iYp,  iChiral) &
                    + q110 * IsoTransport_T(iE0,  iD+1,iT+1,iYp,  iChiral) &
                    + q001 * IsoTransport_T(iE0,  iD,  iT,  iYp+1,iChiral) &
                    + q101 * IsoTransport_T(iE0,  iD+1,iT,  iYp+1,iChiral) &
                    + q011 * IsoTransport_T(iE0,  iD,  iT+1,iYp+1,iChiral) &
                    + q111 * IsoTransport_T(iE0,  iD+1,iT+1,iYp+1,iChiral)
              HiVal = q000 * IsoTransport_T(iE0+1,iD,  iT,  iYp,  iChiral) &
                    + q100 * IsoTransport_T(iE0+1,iD+1,iT,  iYp,  iChiral) &
                    + q010 * IsoTransport_T(iE0+1,iD,  iT+1,iYp,  iChiral) &
                    + q110 * IsoTransport_T(iE0+1,iD+1,iT+1,iYp,  iChiral) &
                    + q001 * IsoTransport_T(iE0+1,iD,  iT,  iYp+1,iChiral) &
                    + q101 * IsoTransport_T(iE0+1,iD+1,iT,  iYp+1,iChiral) &
                    + q011 * IsoTransport_T(iE0+1,iD,  iT+1,iYp+1,iChiral) &
                    + q111 * IsoTransport_T(iE0+1,iD+1,iT+1,iYp+1,iChiral)
              Value = EXP( OmE * LoVal + dE * HiVal ) - OS_IsoTransport(iChiral)
              PhiIso(iE,iChiral,1) = MAX( UnitsFactor * Value, 0.0_DP )
            END DO
          END DO
        ELSE
          DO iMoment = 1, 2
            DO iChiral = 1, 2
              DO iE = 1, nEnergy
                iE0   = IsoEnergyCell(iE)
                dE    = IsoEnergyFraction(iE)
                OmE   = 1.0_DP - dE
                LoVal = q000 * Iso_T(iE0,  iD,  iT,  iYp,  iMoment,iChiral) &
                      + q100 * Iso_T(iE0,  iD+1,iT,  iYp,  iMoment,iChiral) &
                      + q010 * Iso_T(iE0,  iD,  iT+1,iYp,  iMoment,iChiral) &
                      + q110 * Iso_T(iE0,  iD+1,iT+1,iYp,  iMoment,iChiral) &
                      + q001 * Iso_T(iE0,  iD,  iT,  iYp+1,iMoment,iChiral) &
                      + q101 * Iso_T(iE0,  iD+1,iT,  iYp+1,iMoment,iChiral) &
                      + q011 * Iso_T(iE0,  iD,  iT+1,iYp+1,iMoment,iChiral) &
                      + q111 * Iso_T(iE0,  iD+1,iT+1,iYp+1,iMoment,iChiral)
                HiVal = q000 * Iso_T(iE0+1,iD,  iT,  iYp,  iMoment,iChiral) &
                      + q100 * Iso_T(iE0+1,iD+1,iT,  iYp,  iMoment,iChiral) &
                      + q010 * Iso_T(iE0+1,iD,  iT+1,iYp,  iMoment,iChiral) &
                      + q110 * Iso_T(iE0+1,iD+1,iT+1,iYp,  iMoment,iChiral) &
                      + q001 * Iso_T(iE0+1,iD,  iT,  iYp+1,iMoment,iChiral) &
                      + q101 * Iso_T(iE0+1,iD+1,iT,  iYp+1,iMoment,iChiral) &
                      + q011 * Iso_T(iE0+1,iD,  iT+1,iYp+1,iMoment,iChiral) &
                      + q111 * Iso_T(iE0+1,iD+1,iT+1,iYp+1,iMoment,iChiral)
                Value = EXP( OmE * LoVal + dE * HiVal ) - OS_Iso(iChiral,iMoment)
                PhiIso(iE,iChiral,iMoment) = UnitsFactor * Value
              END DO
            END DO
          END DO
        END IF
      END IF
      Error=0
      RETURN
  END SUBROUTINE ComputeEmAbIsoTables


  SUBROUTINE LocateEmAbIsoTableCell &
    ( D, T, Ye, Ym, IncludeElectron, IncludeIso, &
      MinEmAbCell, MaxEmAbCell, MinIsoCell, MaxIsoCell, &
      iD, iT, iYe, iYp, dD, dT, dYe, dYp, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Locate the thermodynamic cell (D, T, Ye, Ye+Ym) on the WeakLib EmAb/Iso
    ! opacity axes using the same LocateOpacityCoordinate checks as
    ! ComputeEmAbIsoTables (transport-only Iso table). Pure scalar arguments
    ! allow callers to parallelize energy-bin evaluation in a subsequent kernel.
    REAL(DP), INTENT(in)  :: D, T, Ye, Ym
    LOGICAL,  INTENT(in)  :: IncludeElectron, IncludeIso
    INTEGER,  INTENT(in)  :: MinEmAbCell, MaxEmAbCell, MinIsoCell, MaxIsoCell
    INTEGER,  INTENT(out) :: iD, iT, iYe, iYp, Error
    REAL(DP), INTENT(out) :: dD, dT, dYe, dYp

    iD  = 1
    iT  = 1
    iYe = 1
    iYp = 1
    dD  = 0.0_DP
    dT  = 0.0_DP
    dYe = 0.0_DP
    dYp = 0.0_DP
    Error = 1
    IF ( .NOT. ( IncludeElectron .OR. IncludeIso ) ) THEN
      Error = 0
      RETURN
    END IF
    IF ( .NOT. ALLOCATED( LogDs_T ) .OR. .NOT. ALLOCATED( LogTs_T ) .OR. .NOT. ALLOCATED( Ys_T ) ) RETURN
    IF ( ( D <= 0.0_DP ) .OR. ( T <= 0.0_DP ) ) RETURN
    IF ( IncludeElectron ) THEN
      IF ( .NOT. ALLOCATED( LogEs_EmAb_T ) ) RETURN
      IF ( MinEmAbCell < 1 .OR. MaxEmAbCell >= SIZE( LogEs_EmAb_T ) ) RETURN
      IF ( ( .NOT. ALLOCATED( EmAb_T ) ) .OR. ( .NOT. ALLOCATED( OS_EmAb ) ) ) RETURN
    END IF
    IF ( IncludeIso ) THEN
      IF ( .NOT. ALLOCATED( LogEs_Iso_T ) ) RETURN
      IF ( MinIsoCell < 1 .OR. MaxIsoCell >= SIZE( LogEs_Iso_T ) ) RETURN
      IF ( ( .NOT. ALLOCATED( IsoTransport_T ) ) .OR. ( .NOT. ALLOCATED( OS_IsoTransport ) ) ) RETURN
    END IF

    CALL LocateOpacityCoordinate &
      ( LOG10( D / ( Gram / Centimeter**3 ) ), Grid=LogDs_T, Primary=iD, FractionValue=dD, Error=Error )
    IF ( Error /= 0 ) RETURN
    CALL LocateOpacityCoordinate &
      ( LOG10( T / Kelvin ), Grid=LogTs_T, Primary=iT, FractionValue=dT, Error=Error )
    IF ( Error /= 0 ) RETURN
    IF ( IncludeElectron ) THEN
      CALL LocateOpacityCoordinate &
        ( Ye, Grid=Ys_T, Primary=iYe, FractionValue=dYe, Error=Error )
      IF ( Error /= 0 ) RETURN
    END IF
    IF ( IncludeIso ) THEN
      CALL LocateOpacityCoordinate &
        ( Ye + Ym, Grid=Ys_T, Primary=iYp, FractionValue=dYp, Error=Error )
      IF ( Error /= 0 ) RETURN
    END IF
    Error = 0
  END SUBROUTINE LocateEmAbIsoTableCell


  SUBROUTINE EvaluateEmAbIsoTableEnergy &
    ( iD, iT, iYe, iYp, dD, dT, dYe, dYp, &
      iE0_EmAb, dE_EmAb, iE0_Iso, dE_Iso, &
      IncludeElectron, IncludeIso, &
      ChiNu, ChiNuBar, PhiIsoNu, PhiIsoNuBar )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Evaluate electron EmAb (ChiNu, ChiNuBar in 1/length) and transport-only
    ! Iso (PhiIsoNu, PhiIsoNuBar in 1/(length*energy^2)) for a single energy
    ! bin using the exact same trilinear + energy log-interpolation formula as
    ! ComputeEmAbIsoTables.
    INTEGER,  INTENT(in)  :: iD, iT, iYe, iYp, iE0_EmAb, iE0_Iso
    REAL(DP), INTENT(in)  :: dD, dT, dYe, dYp, dE_EmAb, dE_Iso
    LOGICAL,  INTENT(in)  :: IncludeElectron, IncludeIso
    REAL(DP), INTENT(out) :: ChiNu, ChiNuBar, PhiIsoNu, PhiIsoNuBar

    REAL(DP), PARAMETER :: Ln10 = LOG( 10.0_DP )
    REAL(DP) :: OmD, OmT, OmY, OmE, LoVal, HiVal, UnitsFactor, Value
    REAL(DP) :: w000, w100, w010, w110, w001, w101, w011, w111

    ChiNu       = 0.0_DP
    ChiNuBar    = 0.0_DP
    PhiIsoNu    = 0.0_DP
    PhiIsoNuBar = 0.0_DP
    OmD = 1.0_DP - dD
    OmT = 1.0_DP - dT

    IF ( IncludeElectron ) THEN
      OmY         = 1.0_DP - dYe
      w000        = OmD * OmT * OmY * Ln10
      w100        = dD  * OmT * OmY * Ln10
      w010        = OmD * dT  * OmY * Ln10
      w110        = dD  * dT  * OmY * Ln10
      w001        = OmD * OmT * dYe * Ln10
      w101        = dD  * OmT * dYe * Ln10
      w011        = OmD * dT  * dYe * Ln10
      w111        = dD  * dT  * dYe * Ln10
      UnitsFactor = 1.0_DP / Centimeter
      OmE         = 1.0_DP - dE_EmAb

      LoVal = w000 * EmAb_T(iE0_EmAb,  iD,  iT,  iYe,  1) &
            + w100 * EmAb_T(iE0_EmAb,  iD+1,iT,  iYe,  1) &
            + w010 * EmAb_T(iE0_EmAb,  iD,  iT+1,iYe,  1) &
            + w110 * EmAb_T(iE0_EmAb,  iD+1,iT+1,iYe,  1) &
            + w001 * EmAb_T(iE0_EmAb,  iD,  iT,  iYe+1,1) &
            + w101 * EmAb_T(iE0_EmAb,  iD+1,iT,  iYe+1,1) &
            + w011 * EmAb_T(iE0_EmAb,  iD,  iT+1,iYe+1,1) &
            + w111 * EmAb_T(iE0_EmAb,  iD+1,iT+1,iYe+1,1)
      HiVal = w000 * EmAb_T(iE0_EmAb+1,iD,  iT,  iYe,  1) &
            + w100 * EmAb_T(iE0_EmAb+1,iD+1,iT,  iYe,  1) &
            + w010 * EmAb_T(iE0_EmAb+1,iD,  iT+1,iYe,  1) &
            + w110 * EmAb_T(iE0_EmAb+1,iD+1,iT+1,iYe,  1) &
            + w001 * EmAb_T(iE0_EmAb+1,iD,  iT,  iYe+1,1) &
            + w101 * EmAb_T(iE0_EmAb+1,iD+1,iT,  iYe+1,1) &
            + w011 * EmAb_T(iE0_EmAb+1,iD,  iT+1,iYe+1,1) &
            + w111 * EmAb_T(iE0_EmAb+1,iD+1,iT+1,iYe+1,1)
      Value = EXP( OmE * LoVal + dE_EmAb * HiVal ) - OS_EmAb(1)
      ChiNu = UnitsFactor * Value

      LoVal = w000 * EmAb_T(iE0_EmAb,  iD,  iT,  iYe,  2) &
            + w100 * EmAb_T(iE0_EmAb,  iD+1,iT,  iYe,  2) &
            + w010 * EmAb_T(iE0_EmAb,  iD,  iT+1,iYe,  2) &
            + w110 * EmAb_T(iE0_EmAb,  iD+1,iT+1,iYe,  2) &
            + w001 * EmAb_T(iE0_EmAb,  iD,  iT,  iYe+1,2) &
            + w101 * EmAb_T(iE0_EmAb,  iD+1,iT,  iYe+1,2) &
            + w011 * EmAb_T(iE0_EmAb,  iD,  iT+1,iYe+1,2) &
            + w111 * EmAb_T(iE0_EmAb,  iD+1,iT+1,iYe+1,2)
      HiVal = w000 * EmAb_T(iE0_EmAb+1,iD,  iT,  iYe,  2) &
            + w100 * EmAb_T(iE0_EmAb+1,iD+1,iT,  iYe,  2) &
            + w010 * EmAb_T(iE0_EmAb+1,iD,  iT+1,iYe,  2) &
            + w110 * EmAb_T(iE0_EmAb+1,iD+1,iT+1,iYe,  2) &
            + w001 * EmAb_T(iE0_EmAb+1,iD,  iT,  iYe+1,2) &
            + w101 * EmAb_T(iE0_EmAb+1,iD+1,iT,  iYe+1,2) &
            + w011 * EmAb_T(iE0_EmAb+1,iD,  iT+1,iYe+1,2) &
            + w111 * EmAb_T(iE0_EmAb+1,iD+1,iT+1,iYe+1,2)
      Value    = EXP( OmE * LoVal + dE_EmAb * HiVal ) - OS_EmAb(2)
      ChiNuBar = UnitsFactor * Value
    END IF

    IF ( IncludeIso ) THEN
      OmY         = 1.0_DP - dYp
      w000        = OmD * OmT * OmY * Ln10
      w100        = dD  * OmT * OmY * Ln10
      w010        = OmD * dT  * OmY * Ln10
      w110        = dD  * dT  * OmY * Ln10
      w001        = OmD * OmT * dYp * Ln10
      w101        = dD  * OmT * dYp * Ln10
      w011        = OmD * dT  * dYp * Ln10
      w111        = dD  * dT  * dYp * Ln10
      UnitsFactor = 1.0_DP / ( Centimeter * MeV**2 )
      OmE         = 1.0_DP - dE_Iso

      LoVal = w000 * IsoTransport_T(iE0_Iso,  iD,  iT,  iYp,  1) &
            + w100 * IsoTransport_T(iE0_Iso,  iD+1,iT,  iYp,  1) &
            + w010 * IsoTransport_T(iE0_Iso,  iD,  iT+1,iYp,  1) &
            + w110 * IsoTransport_T(iE0_Iso,  iD+1,iT+1,iYp,  1) &
            + w001 * IsoTransport_T(iE0_Iso,  iD,  iT,  iYp+1,1) &
            + w101 * IsoTransport_T(iE0_Iso,  iD+1,iT,  iYp+1,1) &
            + w011 * IsoTransport_T(iE0_Iso,  iD,  iT+1,iYp+1,1) &
            + w111 * IsoTransport_T(iE0_Iso,  iD+1,iT+1,iYp+1,1)
      HiVal = w000 * IsoTransport_T(iE0_Iso+1,iD,  iT,  iYp,  1) &
            + w100 * IsoTransport_T(iE0_Iso+1,iD+1,iT,  iYp,  1) &
            + w010 * IsoTransport_T(iE0_Iso+1,iD,  iT+1,iYp,  1) &
            + w110 * IsoTransport_T(iE0_Iso+1,iD+1,iT+1,iYp,  1) &
            + w001 * IsoTransport_T(iE0_Iso+1,iD,  iT,  iYp+1,1) &
            + w101 * IsoTransport_T(iE0_Iso+1,iD+1,iT,  iYp+1,1) &
            + w011 * IsoTransport_T(iE0_Iso+1,iD,  iT+1,iYp+1,1) &
            + w111 * IsoTransport_T(iE0_Iso+1,iD+1,iT+1,iYp+1,1)
      Value    = EXP( OmE * LoVal + dE_Iso * HiVal ) - OS_IsoTransport(1)
      PhiIsoNu = MAX( UnitsFactor * Value, 0.0_DP )

      LoVal = w000 * IsoTransport_T(iE0_Iso,  iD,  iT,  iYp,  2) &
            + w100 * IsoTransport_T(iE0_Iso,  iD+1,iT,  iYp,  2) &
            + w010 * IsoTransport_T(iE0_Iso,  iD,  iT+1,iYp,  2) &
            + w110 * IsoTransport_T(iE0_Iso,  iD+1,iT+1,iYp,  2) &
            + w001 * IsoTransport_T(iE0_Iso,  iD,  iT,  iYp+1,2) &
            + w101 * IsoTransport_T(iE0_Iso,  iD+1,iT,  iYp+1,2) &
            + w011 * IsoTransport_T(iE0_Iso,  iD,  iT+1,iYp+1,2) &
            + w111 * IsoTransport_T(iE0_Iso,  iD+1,iT+1,iYp+1,2)
      HiVal = w000 * IsoTransport_T(iE0_Iso+1,iD,  iT,  iYp,  2) &
            + w100 * IsoTransport_T(iE0_Iso+1,iD+1,iT,  iYp,  2) &
            + w010 * IsoTransport_T(iE0_Iso+1,iD,  iT+1,iYp,  2) &
            + w110 * IsoTransport_T(iE0_Iso+1,iD+1,iT+1,iYp,  2) &
            + w001 * IsoTransport_T(iE0_Iso+1,iD,  iT,  iYp+1,2) &
            + w101 * IsoTransport_T(iE0_Iso+1,iD+1,iT,  iYp+1,2) &
            + w011 * IsoTransport_T(iE0_Iso+1,iD,  iT+1,iYp+1,2) &
            + w111 * IsoTransport_T(iE0_Iso+1,iD+1,iT+1,iYp+1,2)
      Value       = EXP( OmE * LoVal + dE_Iso * HiVal ) - OS_IsoTransport(2)
      PhiIsoNuBar = MAX( UnitsFactor * Value, 0.0_DP )
    END IF
  END SUBROUTINE EvaluateEmAbIsoTableEnergy

  SUBROUTINE LocateOpacityCoordinate (Coordinate, &
      Grid, &
      Primary, &
      FractionValue, &
      Error, &
      AllowBoundaryExtrapolation_Option)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP),INTENT(in)::Coordinate,Grid(:)
    INTEGER,INTENT(out)::Primary,Error
    REAL(DP),INTENT(out)::FractionValue
    LOGICAL,INTENT(in),OPTIONAL::AllowBoundaryExtrapolation_Option
    LOGICAL::AllowBoundaryExtrapolation
    Primary=1
    FractionValue=0.0_DP
    Error=2
    IF(SIZE(Grid)<2)RETURN
    AllowBoundaryExtrapolation=.FALSE.
    IF(PRESENT(AllowBoundaryExtrapolation_Option))AllowBoundaryExtrapolation=AllowBoundaryExtrapolation_Option
    IF(.NOT.(AllowBoundaryExtrapolation))THEN
      IF((Coordinate<Grid(1)).OR.(Coordinate>Grid(SIZE(Grid))))RETURN
    END IF
    ! The original aligned WeakLib routines clamp the CELL, not the
    ! coordinate. Preserve their boundary-cell extrapolation. Use the same
    ! existing binary locator; fractions may lie outside [0,1]. Other callers
    ! retain their explicit domain policy unless this option is requested.
    Primary=MAX(1,MIN(SIZE(Grid)-1,Index1D(Coordinate,Grid,SIZE(Grid))))
    FractionValue=(Coordinate-Grid(Primary))/(Grid(Primary+1)-Grid(Primary))
      Error=0
      RETURN
  END SUBROUTINE LocateOpacityCoordinate

  SUBROUTINE InterpolateEmAbIsoTable(Primary, &
      Fractions, &
      OffsetValue, &
      Table, &
      Value)
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Wrap existing WeakLib value/derivative procedures; no new interpolant.
    INTEGER,INTENT(in)::Primary(4)
    REAL(DP),INTENT(in)::Fractions(4),OffsetValue,Table(:,:,:,:)
    REAL(DP),INTENT(out)::Value
      CALL LinearInterp4D_4DArray_Point(Primary(1),Primary(2),Primary(3),Primary(4), &
                                        Fractions(1),Fractions(2),Fractions(3),Fractions(4),OffsetValue,Table,Value)
      RETURN
  END SUBROUTINE InterpolateEmAbIsoTable
#endif


#if defined(MICROPHYSICS_WEAKLIB)
  SUBROUTINE ComputeNuclearCaptureSpectrum &
    ( D, T, Ye, RefT, RefYe, UseIncomingRef, Enabled, &
      NodeEnergies, ElementWidths, NodeWeights, &
      FineValues, NodeValues, CaptureRate, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    ! Existing EC table and native-DG spectrum projection. D, T, RefT use Thornado
    ! units; NodeEnergies/ElementWidths use MeV and NodeWeights sum to one.
    ! NodeValues receives the normalized spectral density divided by E**2 with
    ! the existing elementwise integral correction. FineValues(1:EC_nE) is
    ! caller-supplied scratch; LogDs_EC_T and LogTs_EC_T are precomputed once
    ! at InitializeOpacities_TABLE.
    REAL(DP), INTENT(in)    :: D, T, Ye, RefT, RefYe
    LOGICAL,  INTENT(in)    :: UseIncomingRef, Enabled
    REAL(DP), INTENT(in)    :: NodeEnergies(:), ElementWidths(:), NodeWeights(:)
    REAL(DP), INTENT(inout) :: FineValues(:)
    REAL(DP), INTENT(out)   :: NodeValues(:), CaptureRate
    INTEGER,  INTENT(out)   :: Error

    INTEGER  :: Primary(3), iFine, iElement, iNode, iE, nEnergy, nNodes
    REAL(DP) :: Fractions(3), ReferenceTemperature, ReferenceElectronFraction
    REAL(DP) :: TemperatureInterval, CompositionInterval
    REAL(DP) :: SpectrumIntegral, NodeIntegral, ElementValue, WeightValue, InterpVal

    CaptureRate = 0.0_DP
    NodeValues  = 0.0_DP
    Error       = 1
    IF ( .NOT. Enabled ) THEN
      Error = 0
      RETURN
    END IF
    IF ( .NOT. ALLOCATED(Ds_EC_T) .OR. .NOT. ALLOCATED(Ts_EC_T) .OR. .NOT. ALLOCATED(Ys_EC_T) ) RETURN
    IF ( .NOT. ALLOCATED(LogDs_EC_T) .OR. .NOT. ALLOCATED(LogTs_EC_T) ) RETURN
    IF ( .NOT. ALLOCATED(EmAb_EC_rate_T) .OR. .NOT. ALLOCATED(EmAb_EC_spec_T) ) RETURN
    IF ( .NOT. ALLOCATED(OS_EmAb_EC_rate) .OR. .NOT. ALLOCATED(OS_EmAb_EC_spec) .OR. .NOT. ALLOCATED(Es_EC_T) ) RETURN
    IF ( .NOT. ALLOCATED(EC_kfmin) .OR. .NOT. ALLOCATED(EC_kfmax) ) RETURN
    IF ( .NOT. ALLOCATED(EC_a) .OR. .NOT. ALLOCATED(EC_b) .OR. .NOT. ALLOCATED(EC_ak) .OR. .NOT. ALLOCATED(EC_bk) ) RETURN

    nEnergy = SIZE(NodeEnergies)
    nNodes  = SIZE(NodeWeights)
    IF ( nNodes < 2 .OR. nEnergy /= nNodes * SIZE(ElementWidths) ) RETURN
    IF ( SIZE(NodeValues) /= nEnergy .OR. SIZE(FineValues) < EC_nE .OR. EC_nE < 2 ) RETURN
    IF ( EC_iNodeE_max < 1 .OR. EC_iNodeE_max > nEnergy .OR. EC_iE_max < 1 .OR. EC_iE_max > SIZE(ElementWidths) ) RETURN
    IF ( ANY(NodeEnergies <= 0.0_DP) .OR. ANY(ElementWidths <= 0.0_DP) .OR. ANY(NodeWeights <= 0.0_DP) ) RETURN
    IF ( D <= 0.0_DP .OR. T <= 0.0_DP .OR. EC_dE <= 0.0_DP ) RETURN

    CALL LocateOpacityCoordinate &
      ( Coordinate=LOG10(D / (Gram / Centimeter**3)), Grid=LogDs_EC_T, &
        Primary=Primary(1), FractionValue=Fractions(1), Error=Error )
    IF ( Error /= 0 ) RETURN

    ReferenceTemperature      = T
    ReferenceElectronFraction = Ye
    IF ( UseIncomingRef ) THEN
      ReferenceTemperature      = RefT
      ReferenceElectronFraction = RefYe
    END IF
    IF ( ReferenceTemperature <= 0.0_DP ) RETURN

    CALL LocateOpacityCoordinate &
      ( Coordinate=LOG10(ReferenceTemperature / Kelvin), Grid=LogTs_EC_T, &
        Primary=Primary(2), FractionValue=Fractions(2), Error=Error )
    IF ( Error /= 0 ) RETURN

    CALL LocateOpacityCoordinate &
      ( Coordinate=ReferenceElectronFraction, Grid=Ys_EC_T, &
        Primary=Primary(3), FractionValue=Fractions(3), Error=Error )
    IF ( Error /= 0 ) RETURN

    TemperatureInterval = LOG10(Ts_EC_T(Primary(2)+1) / Ts_EC_T(Primary(2)))
    CompositionInterval = Ys_EC_T(Primary(3)+1) - Ys_EC_T(Primary(3))
    Fractions(2)        = LOG10((T / Kelvin) / Ts_EC_T(Primary(2))) / TemperatureInterval
    Fractions(3)        = (Ye - Ys_EC_T(Primary(3))) / CompositionInterval

    CALL CaptureTableInterpolation &
      ( Primary=Primary, Fractions=Fractions, OffsetValue=OS_EmAb_EC_rate(1), &
        Table=EmAb_EC_rate_T, OutVal=CaptureRate )
    IF ( CaptureRate < 0.0_DP ) THEN
      Error = 4
      RETURN
    END IF

    DO iFine = 1, EC_nE
      CALL CaptureTableInterpolation &
        ( Primary=Primary, Fractions=Fractions, OffsetValue=OS_EmAb_EC_spec(1), &
          Table=EmAb_EC_spec_T(:,:,:,iFine), OutVal=FineValues(iFine) )
    END DO

    SpectrumIntegral = EC_dE * SUM(FineValues(1:EC_nE))
    IF ( SpectrumIntegral <= 0.0_DP ) THEN
      Error = 4
      RETURN
    END IF
    DO iFine = 1, EC_nE
      FineValues(iFine) = FineValues(iFine) / SpectrumIntegral
    END DO

    DO iElement = 1, EC_iE_max
      NodeIntegral = 0.0_DP
      DO iNode = 1, nNodes
        iE = (iElement - 1) * nNodes + iNode
        IF ( iE > EC_iNodeE_max ) CYCLE
        iFine = FLOOR(NodeEnergies(iE) / EC_dE) + 1
        IF ( iFine < 1 .OR. iFine >= EC_nE ) THEN
          Error = 1
          RETURN
        END IF
        CALL CaptureFineBoundary( NodeEnergies(iE), iFine, iFine + 1, FineValues, InterpVal )
        WeightValue    = ElementWidths(iElement) * NodeWeights(iNode)
        NodeIntegral   = NodeIntegral + WeightValue * InterpVal
        NodeValues(iE) = InterpVal / NodeEnergies(iE)**2
      END DO

      CALL CaptureElementIntegral( iElement, FineValues, ElementValue, Error )
      IF ( Error /= 0 ) RETURN
      IF ( NodeIntegral <= 0.0_DP ) THEN
        Error = 4
        RETURN
      END IF
      DO iNode = 1, nNodes
        iE = (iElement - 1) * nNodes + iNode
        IF ( iE > EC_iNodeE_max ) CYCLE
        NodeValues(iE) = NodeValues(iE) * ElementValue / NodeIntegral
      END DO
    END DO
    Error = 0
  END SUBROUTINE ComputeNuclearCaptureSpectrum

  SUBROUTINE CaptureTableInterpolation( Primary, Fractions, OffsetValue, Table, OutVal )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: Primary(3)
    REAL(DP), INTENT(in)  :: Fractions(3), OffsetValue, Table(:,:,:)
    REAL(DP), INTENT(out) :: OutVal
    CALL LinearInterp3D_3DArray_Point( Primary(1), Primary(2), Primary(3), &
                                       Fractions(1), Fractions(2), Fractions(3), OffsetValue, Table, OutVal )
  END SUBROUTINE CaptureTableInterpolation

  SUBROUTINE CaptureFineBoundary( Energy, iCellLo, iCellHi, FineValues, OutVal )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    REAL(DP), INTENT(in)  :: Energy, FineValues(:)
    INTEGER,  INTENT(in)  :: iCellLo, iCellHi
    REAL(DP), INTENT(out) :: OutVal
    REAL(DP) :: FractionValue
    FractionValue = (Energy - Es_EC_T(iCellLo)) / (Es_EC_T(iCellHi) - Es_EC_T(iCellLo))
    OutVal        = FineValues(iCellLo) + FractionValue * (FineValues(iCellHi) - FineValues(iCellLo))
  END SUBROUTINE CaptureFineBoundary

  SUBROUTINE CaptureElementIntegral( iElement, FineValues, OutVal, Error )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif
    INTEGER,  INTENT(in)  :: iElement
    REAL(DP), INTENT(in)  :: FineValues(:)
    REAL(DP), INTENT(out) :: OutVal
    INTEGER,  INTENT(out) :: Error

    INTEGER  :: iFine
    REAL(DP) :: LowerValue, UpperValue

    OutVal = 0.0_DP
    Error  = 1
    IF ( ANY(EC_ak(iElement,:) < 1) .OR. ANY(EC_ak(iElement,:) > EC_nE) ) RETURN
    IF ( ANY(EC_bk(iElement,:) < 1) .OR. ANY(EC_bk(iElement,:) > EC_nE) ) RETURN
    IF ( EC_ak(iElement,1) == EC_ak(iElement,2) .OR. EC_bk(iElement,1) == EC_bk(iElement,2) ) RETURN

    CALL CaptureFineBoundary( EC_a(iElement,1), EC_ak(iElement,1), EC_ak(iElement,2), FineValues, LowerValue )
    IF ( EC_kfmin(iElement) >= EC_kfmax(iElement) ) THEN
      CALL CaptureFineBoundary( EC_b(iElement,2), EC_bk(iElement,1), EC_bk(iElement,2), FineValues, UpperValue )
      OutVal = OutVal + 0.5_DP * (EC_b(iElement,2) - EC_a(iElement,1)) * (LowerValue + UpperValue)
    ELSE
      iFine = EC_kfmin(iElement) + 1
      IF ( iFine < 1 .OR. iFine > EC_nE ) RETURN
      UpperValue = FineValues(iFine)
      OutVal     = OutVal + 0.5_DP * (EC_b(iElement,1) - EC_a(iElement,1)) * (LowerValue + UpperValue)
      DO iFine = EC_kfmin(iElement) + 1, EC_kfmax(iElement) - 1
        IF ( iFine < 1 .OR. iFine >= EC_nE ) RETURN
        LowerValue = FineValues(iFine)
        UpperValue = FineValues(iFine + 1)
        OutVal     = OutVal + 0.5_DP * EC_dE * (LowerValue + UpperValue)
      END DO
      iFine = EC_kfmax(iElement)
      IF ( iFine < 1 .OR. iFine > EC_nE ) RETURN
      LowerValue = FineValues(iFine)
      CALL CaptureFineBoundary( EC_b(iElement,2), EC_bk(iElement,1), EC_bk(iElement,2), FineValues, UpperValue )
      OutVal = OutVal + 0.5_DP * (EC_b(iElement,2) - EC_a(iElement,2)) * (LowerValue + UpperValue)
    END IF
    Error = 0
  END SUBROUTINE CaptureElementIntegral
#endif

  SUBROUTINE InitializeOpacities_TABLE &
    ( OpacityTableName_EmAb_Option, OpacityTableName_Iso_Option,  &
      OpacityTableName_NNS_Option, OpacityTableName_NES_Option,   &
      OpacityTableName_Pair_Option, OpacityTableName_Brem_Option, &
      EmAb_Nucleon_MinD_Option, EmAb_Nucleon_MaxD_Option,         &
      EmAb_Nuclei_MinD_Option, EmAb_Nuclei_MaxD_Option,           &
      EmAb_MinD_Option, EmAb_MaxD_Option,                         &
      EmAb_Muon_MinD_Option, EmAb_Muon_MaxD_Option,               &
      EmAb_Muon_Method_Option, nE_Muon_2D_Option,                 &
      Iso_MinD_Option, Iso_MaxD_Option,                           &
      NNS_MinD_Option, NNS_MaxD_Option,                           &
      NES_MinD_Option, NES_MaxD_Option,                           &
      Pair_MinD_Option, Pair_MaxD_Option,                         &
      Brem_MinD_Option, Brem_MaxD_Option,                         &
      NuPair_MinD_Option, NuPair_MaxD_Option,                     &
      NMS_MinD_Option, NMS_MaxD_Option,                           &
      LFE_MinD_Option, LFE_MaxD_Option,                           &
      LFC_MinD_Option, LFC_MaxD_Option,                           &
      IMD_MinD_Option, IMD_MaxD_Option,                           &
      Op_MinD_Option, Op_MaxD_Option,                             &
      EquationOfStateTableName_Option, Verbose_Option, &
      EmAb_Muon_2D_WeakMagnetism_Option, EmAb_Muon_2D_Pseudoscalar_Option, &
      EmAb_Muon_2D_FormFactors_Option, &
      OpacityTableName_NLS_Option, OpacityTableName_LF_Option, &
      OpacityTableName_IMD_Option, UseGeneralNES_Option, &
      LeptonicProcesses_Option )

    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_EmAb_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_Iso_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_NNS_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_NES_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_Pair_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_Brem_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: EquationOfStateTableName_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_NLS_Option, OpacityTableName_LF_Option, OpacityTableName_IMD_Option
    LOGICAL, INTENT(in), OPTIONAL :: UseGeneralNES_Option
    LOGICAL, INTENT(in), OPTIONAL :: LeptonicProcesses_Option(5)
    REAL(DP),         INTENT(in), OPTIONAL :: EmAb_Nucleon_MinD_Option, EmAb_Nucleon_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: EmAb_Nuclei_MinD_Option, EmAb_Nuclei_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: EmAb_MinD_Option, EmAb_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: EmAb_Muon_MinD_Option, EmAb_Muon_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: Iso_MinD_Option, Iso_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: NNS_MinD_Option, NNS_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: NES_MinD_Option, NES_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: Pair_MinD_Option, Pair_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: Brem_MinD_Option, Brem_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: NuPair_MinD_Option, NuPair_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: NMS_MinD_Option, NMS_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: LFE_MinD_Option, LFE_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: LFC_MinD_Option, LFC_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: IMD_MinD_Option, IMD_MaxD_Option
    REAL(DP),         INTENT(in), OPTIONAL :: Op_MinD_Option, Op_MaxD_Option
    LOGICAL,          INTENT(in), OPTIONAL :: Verbose_Option
    INTEGER,          INTENT(in), OPTIONAL :: EmAb_Muon_Method_Option, nE_Muon_2D_Option
    LOGICAL,          INTENT(in), OPTIONAL :: EmAb_Muon_2D_WeakMagnetism_Option
    LOGICAL,          INTENT(in), OPTIONAL :: EmAb_Muon_2D_Pseudoscalar_Option
    LOGICAL,          INTENT(in), OPTIONAL :: EmAb_Muon_2D_FormFactors_Option

    CHARACTER(128)     :: EquationOfStateTableName
    REAL(DP) :: LogE1, LogE2
    INTEGER :: iS, iM, iEta, iMuB, iD, iT, iN_E1, iN_E2, iE1, iE2, iNodeE1, iNodeE2
    INTEGER :: ierr
    INTEGER :: LeptonicStatus
    LOGICAL :: RequestedLeptonic(5),LoadedLeptonic(5)
    INTEGER :: LeptonicEnergyCount
    INTEGER :: nOpacities, nMoments, nPointsEta, nPointsMuB
    INTEGER :: nPointsD, nPointsT, nPointsE
    LOGICAL :: Include_EmAb
    LOGICAL :: Include_Iso
    LOGICAL :: Include_NNS
    LOGICAL :: Include_NES
    LOGICAL :: Include_Pair
    LOGICAL :: Include_Brem
    LOGICAL :: Verbose

    ! Helpers for EC table 
    REAL(dp), DIMENSION(nE)   :: E_cells, dE_cells
    REAL(dp), DIMENSION(nE+1) :: E_faces
    INTEGER                   :: k, kk
    REAL(dp)                  :: EC_E_max
    REAL(dp)                  :: x

    ! Helpers for NNS wealk magnetism
    REAL(DP), ALLOCATABLE :: ENu(:)
    REAL(DP), ALLOCATABLE :: LeptonicEnergyNodes(:)

#ifdef MICROPHYSICS_WEAKLIB
    CALL FinalizeLeptonicOpacityTables
#endif
    UseGeneralNES=.FALSE.
    IF(PRESENT(UseGeneralNES_Option))UseGeneralNES=UseGeneralNES_Option
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET UPDATE TO(UseGeneralNES)
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE(UseGeneralNES)
#endif
    IF((PRESENT( OpacityTableName_EmAb_Option )).AND.(LEN_TRIM( OpacityTableName_EmAb_Option ) > 1))THEN
      OpacityTableName_EmAb = TRIM( OpacityTableName_EmAb_Option )
      Include_EmAb = .TRUE.
    ELSE
      OpacityTableName_EmAb = ''
      Include_EmAb = .FALSE.
    END IF

    IF((PRESENT( OpacityTableName_Iso_Option )).AND.(LEN_TRIM( OpacityTableName_Iso_Option ) > 1))THEN
      OpacityTableName_Iso = TRIM( OpacityTableName_Iso_Option )
      Include_Iso = .TRUE.
    ELSE
      OpacityTableName_Iso = ''
      Include_Iso = .FALSE.
    END IF

    IF((PRESENT( OpacityTableName_NNS_Option )).AND.(LEN_TRIM( OpacityTableName_NNS_Option ) > 1))THEN
      OpacityTableName_NNS = TRIM( OpacityTableName_NNS_Option )
      Include_NNS = .TRUE.
    ELSE
      OpacityTableName_NNS = ''
      Include_NNS = .FALSE.
    END IF

    IF((PRESENT( OpacityTableName_NES_Option )).AND.(LEN_TRIM( OpacityTableName_NES_Option ) > 1))THEN
      OpacityTableName_NES = TRIM( OpacityTableName_NES_Option )
      Include_NES = .TRUE.
    ELSE
      OpacityTableName_NES = ''
      Include_NES = .FALSE.
    END IF

    IF(UseGeneralNES)THEN
      Include_NES=.FALSE.
      OpacityTableName_NES=''
    END IF

    IF((PRESENT( OpacityTableName_Pair_Option )).AND.(LEN_TRIM( OpacityTableName_Pair_Option ) > 1))THEN
      OpacityTableName_Pair = TRIM( OpacityTableName_Pair_Option )
      Include_Pair = .TRUE.
    ELSE
      OpacityTableName_Pair = ''
      Include_Pair = .FALSE.
    END IF

    IF((PRESENT( OpacityTableName_Brem_Option )).AND.(LEN_TRIM( OpacityTableName_Brem_Option ) > 1))THEN
      OpacityTableName_Brem = TRIM( OpacityTableName_Brem_Option )
      Include_Brem = .TRUE.
    ELSE
      OpacityTableName_Brem = ''
      Include_Brem = .FALSE.
    END IF

    IF((PRESENT( EquationOfStateTableName_Option )).AND.(LEN_TRIM( EquationOfStateTableName_Option ) > 1))THEN
       EquationOfStateTableName = TRIM( EquationOfStateTableName_Option )
    ELSE
       EquationOfStateTableName = 'EquationOfStateTable.h5'
    END IF

    IF(PRESENT( Verbose_Option ))THEN
      Verbose = Verbose_Option
    ELSE
      Verbose = .FALSE.
    END IF

    IF(Verbose)THEN
      WRITE(*,*)
      WRITE(*,'(A7,A20,A)') &
        '', 'Table Name (EmAb): ', TRIM( OpacityTableName_EmAb )
      WRITE(*,'(A7,A20,A)') &
        '', 'Table Name (Iso):  ', TRIM( OpacityTableName_Iso )
      IF(Include_NNS)THEN
        WRITE(*,'(A7,A20,A)') &
          '', 'Table Name (NNS):  ', TRIM( OpacityTableName_NNS )
      END IF
      IF(Include_NES)THEN
        WRITE(*,'(A7,A20,A)') &
          '', 'Table Name (NES):  ', TRIM( OpacityTableName_NES )
      END IF
      IF(Include_Pair)THEN
        WRITE(*,'(A7,A20,A)') &
          '', 'Table Name (Pair): ', TRIM( OpacityTableName_Pair )
      END IF
      IF(Include_Brem)THEN
        WRITE(*,'(A7,A20,A)') &
          '', 'Table Name (Brem): ', TRIM( OpacityTableName_Brem )
      END IF
    END IF

    Use_OpacityTables = .FALSE.

#ifdef MICROPHYSICS_WEAKLIB

    IF((Include_EmAb).OR.((Include_Iso).OR.((Include_NNS).OR.((Include_NES).OR.((Include_Pair).OR.(Include_Brem))))))THEN
      Use_OpacityTables = .TRUE.
    ELSE
      Use_OpacityTables = .FALSE.
      RETURN
    END IF

    CALL InitializeHDF( )

    CALL ReadOpacityTableHDF &
           ( OPACITIES, &
             FileName_EmAb_Option = TRIM( OpacityTableName_EmAb ), &
             FileName_Iso_Option  = TRIM( OpacityTableName_Iso  ), &
             FileName_NNS_Option  = TRIM( OpacityTableName_NNS  ), &
             FileName_NES_Option  = TRIM( OpacityTableName_NES  ), &
             FileName_Pair_Option = TRIM( OpacityTableName_Pair ), &
             FileName_Brem_Option = TRIM( OpacityTableName_Brem ), &
             EquationOfStateTableName_Option = EquationOfStateTableName )

    CALL FinalizeHDF( )

    nPointsE = nE * nNodesE

    ! --- Thermodynamic State Indices ---

    iD_T = OPACITIES % TS % Indices % iRho
    iT_T = OPACITIES % TS % Indices % iT
    iY_T = OPACITIES % TS % Indices % iYe

    ! --- Opacity Density Cutoffs ---

    EOSTable_MinD = OPACITIES % EOSTable % TS % minValues( iD_T )
    EOSTable_MaxD = OPACITIES % EOSTable % TS % maxValues( iD_T )

    ! --- EmAb ---

    IF(PRESENT( EmAb_Nucleon_MinD_Option ))THEN
      EmAb_Nucleon_MinD = MAX( EmAb_Nucleon_MinD_Option, EOSTable_MinD )
    ELSE
      EmAb_Nucleon_MinD = EOSTable_MinD
    END IF

    IF(PRESENT( EmAb_Nucleon_MaxD_Option ))THEN
      EmAb_Nucleon_MaxD = MIN( EmAb_Nucleon_MaxD_Option, EOSTable_MaxD )
    ELSE
      EmAb_Nucleon_MaxD = EOSTable_MaxD 
    END IF

    IF(PRESENT( EmAb_Nuclei_MinD_Option ))THEN
      EmAb_Nuclei_MinD = MAX( EmAb_Nuclei_MinD_Option, EOSTable_MinD )
    ELSE
      EmAb_Nuclei_MinD = EOSTable_MinD 
    END IF

    IF(PRESENT( EmAb_Nuclei_MaxD_Option ))THEN
      EmAb_Nuclei_MaxD = MIN( EmAb_Nuclei_MaxD_Option, EOSTable_MaxD )
    ELSE
      EmAb_Nuclei_MaxD = EOSTable_MaxD 
    END IF

    IF(PRESENT( EmAb_MinD_Option ))THEN
      EmAb_MinD = MAX( EmAb_MinD_Option, EOSTable_MinD )
    ELSE
      EmAb_MinD = MIN( EmAb_Nucleon_MinD, EmAb_Nuclei_MinD )
    END IF

    IF(PRESENT( EmAb_MaxD_Option ))THEN
      EmAb_MaxD = MIN( EmAb_MaxD_Option, EOSTable_MaxD )
    ELSE
      EmAb_MaxD = MAX( EmAb_Nucleon_MaxD, EmAb_Nuclei_MaxD )
    END IF

    IF(PRESENT( EmAb_Muon_MinD_Option ))THEN
      EmAb_Muon_MinD = MAX( EmAb_Muon_MinD_Option, EOSTable_MinD )
    ELSE
      EmAb_Muon_MinD = EOSTable_MinD
    END IF

    IF(PRESENT( EmAb_Muon_MaxD_Option ))THEN
      EmAb_Muon_MaxD = MIN( EmAb_Muon_MaxD_Option, EOSTable_MaxD )
    ELSE
      EmAb_Muon_MaxD = EOSTable_MaxD
    END IF

    IF(PRESENT( EmAb_Muon_Method_Option))THEN
      EmAb_Muon_Method = EmAb_Muon_Method_Option
    ELSE
      EmAb_Muon_Method = 1 ! Elastic is default
    END IF

    IF((EmAb_Muon_Method < 1).OR.(EmAb_Muon_Method > 2))THEN
      WRITE(*,'(A,I0)') &
        '[InitializeOpacities_TABLE] Unsupported EmAb_Muon_Method: ', &
        EmAb_Muon_Method
      WRITE(*,'(A)') &
        'Supported methods are 1 (elastic) and 2 (full-kinematics 2D).'
      CALL MPI_ABORT( MPI_COMM_WORLD, -1, ierr )
    END IF

    MuonCCCorrections = [ 1, 1, 0 ]
    IF(PRESENT(EmAb_Muon_2D_WeakMagnetism_Option))MuonCCCorrections(1) = MERGE(1,0,EmAb_Muon_2D_WeakMagnetism_Option)
    IF(PRESENT(EmAb_Muon_2D_Pseudoscalar_Option))MuonCCCorrections(2) = MERGE(1,0,EmAb_Muon_2D_Pseudoscalar_Option)
    IF(PRESENT(EmAb_Muon_2D_FormFactors_Option))MuonCCCorrections(3) = MERGE(1,0,EmAb_Muon_2D_FormFactors_Option)

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA MAP( always, to: MuonCCCorrections )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE( MuonCCCorrections )
#endif

    IF(PRESENT( nE_Muon_2D_Option))THEN
      nE_Muon_2D = nE_Muon_2D_Option
    ELSE
      nE_Muon_2D = 32
    END IF

    IF((nE_Muon_2D < 1).OR.(nE_Muon_2D > 256))THEN
      WRITE(*,'(A,I0)') &
        '[InitializeOpacities_TABLE] Invalid nE_Muon_2D: ', nE_Muon_2D
      CALL MPI_ABORT( MPI_COMM_WORLD, -1, ierr )
    END IF

    IF(EmAb_Muon_Method == 2)THEN
      ALLOCATE( MuonCC_QuadratureNodes  (nE_Muon_2D) )
      ALLOCATE( MuonCC_QuadratureWeights(nE_Muon_2D) )
      CALL gauleg &
             ( Zero, 1.0_DP, MuonCC_QuadratureNodes, &
               MuonCC_QuadratureWeights, nE_Muon_2D )
    END IF

    IF(Verbose)THEN
      IF(EmAb_Muon_Method == 1)THEN
        WRITE(*,'(A7,A32,A)') '', 'Muon charged-current method: ', &
                              'elastic'
      ELSE
        WRITE(*,'(A7,A32,A,I0)') '', 'Muon charged-current method: ', &
                                   'full kinematics, quadrature order = ', &
                                   nE_Muon_2D
        WRITE(*,'(A7,A32,3I3)') '', 'Muon CC 2D WM/PS/FF: ', MuonCCCorrections
      END IF
    END IF

    ! --- Iso ---

    IF(PRESENT( Iso_MinD_Option ))THEN
      Iso_MinD = MAX( Iso_MinD_Option, EOSTable_MinD )
    ELSE
      Iso_MinD = EOSTable_MinD 
    END IF

    IF(PRESENT( Iso_MaxD_Option ))THEN
      Iso_MaxD = MIN( Iso_MaxD_Option, EOSTable_MaxD )
    ELSE
      Iso_MaxD = EOSTable_MaxD 
    END IF

    ! --- NNS ---

    IsoTableLoaded = Include_Iso
    IF(Include_Iso)THEN

      ! Legacy pre-NNS Iso tables omit the np_isoenergetic dataset (WeakLib sets -1)
      ! and include free-nucleon isoenergetic scattering; only explicit 0 excludes it.
      IsoIncludesNucleonScattering = OPACITIES % Scat_Iso % np_isoenergetic /= 0

    ELSE

      IsoIncludesNucleonScattering = .FALSE.

    END IF

    IF(PRESENT( NNS_MinD_Option ))THEN
      NNS_MinD = MAX( NNS_MinD_Option, EOSTable_MinD )
    ELSE
      NNS_MinD = EOSTable_MinD 
    END IF

    IF(PRESENT( NNS_MaxD_Option ))THEN
      NNS_MaxD = MIN( NNS_MaxD_Option, EOSTable_MaxD )
    ELSE
      NNS_MaxD = EOSTable_MaxD 
    END IF

    ! --- NES ---

    IF(PRESENT( NES_MinD_Option ))THEN
      NES_MinD = MAX( NES_MinD_Option, EOSTable_MinD )
    ELSE
      NES_MinD = EOSTable_MinD 
    END IF

    IF(PRESENT( NES_MaxD_Option ))THEN
      NES_MaxD = MIN( NES_MaxD_Option, EOSTable_MaxD )
    ELSE
      NES_MaxD = EOSTable_MaxD 
    END IF

    ! --- Pair ---

    IF(PRESENT( Pair_MinD_Option ))THEN
      Pair_MinD = MAX( Pair_MinD_Option, EOSTable_MinD )
    ELSE
      Pair_MinD = EOSTable_MinD
    END IF

    IF(PRESENT( Pair_MaxD_Option ))THEN
      Pair_MaxD = MIN( Pair_MaxD_Option, EOSTable_MaxD )
    ELSE
      Pair_MaxD = EOSTable_MaxD 
    END IF

    ! --- Brem ---

    IF(PRESENT( Brem_MinD_Option ))THEN
      Brem_MinD = MAX( Brem_MinD_Option, EOSTable_MinD )
    ELSE
      Brem_MinD = EOSTable_MinD 
    END IF

    IF(PRESENT( Brem_MaxD_Option ))THEN
      Brem_MaxD = MIN( Brem_MaxD_Option, EOSTable_MaxD )
    ELSE
      Brem_MaxD = EOSTable_MaxD 
    END IF

    ! --- NuPair ---

    IF(PRESENT( NuPair_MinD_Option ))THEN
      NuPair_MinD = MAX( NuPair_MinD_Option, 1.0d12 )
    ELSE
      NuPair_MinD = 1.0d12
    END IF

    IF(PRESENT( NuPair_MaxD_Option ))THEN
      NuPair_MaxD = MIN( NuPair_MaxD_Option, EOSTable_MaxD )
    ELSE
      NuPair_MaxD = EOSTable_MaxD 
    END IF

    ! --- On-the-fly charged-lepton interactions ---

    IF(PRESENT( NMS_MinD_Option ))THEN
      NMS_MinD = MAX( NMS_MinD_Option, EOSTable_MinD )
    ELSE
      NMS_MinD = EOSTable_MinD
    END IF
    IF(PRESENT( NMS_MaxD_Option ))THEN
      NMS_MaxD = MIN( NMS_MaxD_Option, EOSTable_MaxD )
    ELSE
      NMS_MaxD = EOSTable_MaxD
    END IF

    IF(PRESENT( LFE_MinD_Option ))THEN
      LFE_MinD = MAX( LFE_MinD_Option, EOSTable_MinD )
    ELSE
      LFE_MinD = EOSTable_MinD
    END IF
    IF(PRESENT( LFE_MaxD_Option ))THEN
      LFE_MaxD = MIN( LFE_MaxD_Option, EOSTable_MaxD )
    ELSE
      LFE_MaxD = EOSTable_MaxD
    END IF

    IF(PRESENT( LFC_MinD_Option ))THEN
      LFC_MinD = MAX( LFC_MinD_Option, EOSTable_MinD )
    ELSE
      LFC_MinD = EOSTable_MinD
    END IF
    IF(PRESENT( LFC_MaxD_Option ))THEN
      LFC_MaxD = MIN( LFC_MaxD_Option, EOSTable_MaxD )
    ELSE
      LFC_MaxD = EOSTable_MaxD
    END IF

    IF(PRESENT( IMD_MinD_Option ))THEN
      IMD_MinD = MAX( IMD_MinD_Option, EOSTable_MinD )
    ELSE
      IMD_MinD = EOSTable_MinD
    END IF
    IF(PRESENT( IMD_MaxD_Option ))THEN
      IMD_MaxD = MIN( IMD_MaxD_Option, EOSTable_MaxD )
    ELSE
      IMD_MaxD = EOSTable_MaxD
    END IF

    ! --- Cutoff For All Opacities ---

    IF(PRESENT( Op_MinD_Option ))THEN
      Op_MinD = MAX( Op_MinD_Option, EOSTable_MinD )
    ELSE
      Op_MinD = MIN &
        ( EmAb_MinD, EmAb_Muon_MinD, Iso_MinD, NNS_MinD, NES_MinD, &
          Pair_MinD, Brem_MinD, NuPair_MinD, NMS_MinD, LFE_MinD, &
          LFC_MinD, IMD_MinD )
    END IF

    IF(PRESENT( Op_MaxD_Option ))THEN
      Op_MaxD = MIN( Op_MaxD_Option, EOSTable_MaxD )
    ELSE
      Op_MaxD = MAX &
        ( EmAb_MaxD, EmAb_Muon_MaxD, Iso_MaxD, NNS_MaxD, NES_MaxD, &
          Pair_MaxD, Brem_MaxD, NuPair_MaxD, NMS_MaxD, LFE_MaxD, &
          LFC_MaxD, IMD_MaxD )
    END IF

    ! --- Make Cutoffs Consistent ---

    EmAb_MinD   = MAX( EmAb_MinD  , Op_MinD )
    Iso_MinD    = MAX( Iso_MinD   , Op_MinD )
    NNS_MinD    = MAX( NNS_MinD   , Op_MinD )
    NES_MinD    = MAX( NES_MinD   , Op_MinD )
    Pair_MinD   = MAX( Pair_MinD  , Op_MinD )
    Brem_MinD   = MAX( Brem_MinD  , Op_MinD )
    NuPair_MinD = MAX( NuPair_MinD, Op_MinD )
    NMS_MinD    = MAX( NMS_MinD,    Op_MinD )
    LFE_MinD    = MAX( LFE_MinD,    Op_MinD )
    LFC_MinD    = MAX( LFC_MinD,    Op_MinD )
    IMD_MinD    = MAX( IMD_MinD,    Op_MinD )

    EmAb_Nucleon_MinD = MAX( EmAb_Nucleon_MinD, EmAb_MinD )
    EmAb_Nuclei_MinD  = MAX( EmAb_Nuclei_MinD , EmAb_MinD )
    EmAb_Muon_MinD    = MAX( EmAb_Muon_MinD   , Op_MinD )

    EmAb_MaxD   = MIN( EmAb_MaxD  , Op_MaxD )
    Iso_MaxD    = MIN( Iso_MaxD   , Op_MaxD )
    NNS_MaxD    = MIN( NNS_MaxD   , Op_MaxD )
    NES_MaxD    = MIN( NES_MaxD   , Op_MaxD )
    Pair_MaxD   = MIN( Pair_MaxD  , Op_MaxD )
    Brem_MaxD   = MIN( Brem_MaxD  , Op_MaxD )
    NuPair_MaxD = MIN( NuPair_MaxD, Op_MaxD )
    NMS_MaxD    = MIN( NMS_MaxD,    Op_MaxD )
    LFE_MaxD    = MIN( LFE_MaxD,    Op_MaxD )
    LFC_MaxD    = MIN( LFC_MaxD,    Op_MaxD )
    IMD_MaxD    = MIN( IMD_MaxD,    Op_MaxD )

    EmAb_Nucleon_MaxD = MIN( EmAb_Nucleon_MaxD, EmAb_MaxD )
    EmAb_Nuclei_MaxD  = MIN( EmAb_Nuclei_MaxD , EmAb_MaxD )
    EmAb_Muon_MaxD    = MIN( EmAb_Muon_MaxD   , Op_MaxD )

    nPointsE = nE * nNodesE

    nOpacities_NNS  = OPACITIES % Scat_NNS % nOpacities
    nMoments_NNS    = OPACITIES % Scat_NNS % nMoments
    nPointsT_NNS    = OPACITIES % Scat_NNS % nPoints(4)
    nPointsMuB_NNS  = OPACITIES % Scat_NNS % nPoints(5)

    nOpacities_NES  = OPACITIES % Scat_NES % nOpacities
    nMoments_NES    = OPACITIES % Scat_NES % nMoments
    nPointsT_NES    = OPACITIES % Scat_NES % nPoints(4)
    nPointsEta_NES  = OPACITIES % Scat_NES % nPoints(5)

    nOpacities_Pair = OPACITIES % Scat_Pair % nOpacities
    nMoments_Pair   = OPACITIES % Scat_Pair % nMoments
    nPointsT_Pair   = OPACITIES % Scat_Pair % nPoints(4)
    nPointsEta_Pair = OPACITIES % Scat_Pair % nPoints(5)

    nOpacities_Brem = OPACITIES % Scat_Brem % nOpacities
    nMoments_Brem   = OPACITIES % Scat_Brem % nMoments
    nPointsD_Brem   = OPACITIES % Scat_Brem % nPoints(4)
    nPointsT_Brem   = OPACITIES % Scat_Brem % nPoints(5)

    C1 = [ C1_NuE, C1_NuE_Bar, &
           C1_NuM, C1_NuM_Bar, &
           C1_NuT, C1_NuT_Bar ]

    C2 = [ C2_NuE, C2_NuE_Bar, &
           C2_NuM, C2_NuM_Bar, &
           C2_NuT, C2_NuT_Bar ]

    C1_NuPair = [ Zero,                 Zero,                 &
                  ( cv_nu + ca_nu )**2, ( cv_nu - ca_nu )**2, &
                  ( cv_nu + ca_nu )**2, ( cv_nu - ca_nu )**2 ]
    C2_NuPair = [ Zero,                 Zero,                 &
                  ( cv_nu - ca_nu )**2, ( cv_nu + ca_nu )**2, & 
                  ( cv_nu - ca_nu )**2, ( cv_nu + ca_nu )**2 ]

    ! --- Thermodynamic States ---

    ! --- Density ---

    ALLOCATE( Ds_T(OPACITIES % TS % nPoints(iD_T)) )
    Ds_T = OPACITIES % TS % States(iD_T) % Values

    ALLOCATE( LogDs_T(SIZE( Ds_T )) )
    LogDs_T = LOG10( Ds_T )

    ! --- Temperature ---

    ALLOCATE( Ts_T(OPACITIES % TS % nPoints(iT_T)) )
    Ts_T = OPACITIES % TS % States(iT_T) % Values

    ALLOCATE( LogTs_T(SIZE( Ts_T )) )
    LogTs_T = LOG10( Ts_T )

    ! --- Electron Fraction ---

    ALLOCATE( Ys_T(OPACITIES % TS % nPoints(iY_T)) )
    Ys_T = OPACITIES % TS % States(iY_T) % Values

    ! --- Energy Grids (per-table, with Es_T/LogEs_T preserved for compatibility) ---

    ALLOCATE( Es_T(OPACITIES % EnergyGrid % nPoints) )
    Es_T = OPACITIES % EnergyGrid % Values
    ALLOCATE( LogEs_T(SIZE( Es_T )) )
    LogEs_T = LOG10( Es_T )

    IF ( OPACITIES % EnergyGrid_EmAb % nPoints > 0 .AND. OPACITIES % EnergyGrid_EmAb % maxValue > Zero ) THEN
      ALLOCATE( Es_EmAb_T(OPACITIES % EnergyGrid_EmAb % nPoints) )
      Es_EmAb_T = OPACITIES % EnergyGrid_EmAb % Values
    ELSE
      ALLOCATE( Es_EmAb_T(SIZE( Es_T )) )
      Es_EmAb_T = Es_T
    END IF
    ALLOCATE( LogEs_EmAb_T(SIZE( Es_EmAb_T )) )
    LogEs_EmAb_T = LOG10( Es_EmAb_T )

    IF ( OPACITIES % EnergyGrid_Iso % nPoints > 0 .AND. OPACITIES % EnergyGrid_Iso % maxValue > Zero ) THEN
      ALLOCATE( Es_Iso_T(OPACITIES % EnergyGrid_Iso % nPoints) )
      Es_Iso_T = OPACITIES % EnergyGrid_Iso % Values
    ELSE
      ALLOCATE( Es_Iso_T(SIZE( Es_T )) )
      Es_Iso_T = Es_T
    END IF
    ALLOCATE( LogEs_Iso_T(SIZE( Es_Iso_T )) )
    LogEs_Iso_T = LOG10( Es_Iso_T )

    IF ( OPACITIES % EnergyGrid_NNS % nPoints > 0 .AND. OPACITIES % EnergyGrid_NNS % maxValue > Zero ) THEN
      ALLOCATE( Es_NNS_T(OPACITIES % EnergyGrid_NNS % nPoints) )
      Es_NNS_T = OPACITIES % EnergyGrid_NNS % Values
    ELSE
      ALLOCATE( Es_NNS_T(SIZE( Es_T )) )
      Es_NNS_T = Es_T
    END IF
    ALLOCATE( LogEs_NNS_T(SIZE( Es_NNS_T )) )
    LogEs_NNS_T = LOG10( Es_NNS_T )

    IF ( OPACITIES % EnergyGrid_NES % nPoints > 0 .AND. OPACITIES % EnergyGrid_NES % maxValue > Zero ) THEN
      ALLOCATE( Es_NES_T(OPACITIES % EnergyGrid_NES % nPoints) )
      Es_NES_T = OPACITIES % EnergyGrid_NES % Values
    ELSE
      ALLOCATE( Es_NES_T(SIZE( Es_T )) )
      Es_NES_T = Es_T
    END IF
    ALLOCATE( LogEs_NES_T(SIZE( Es_NES_T )) )
    LogEs_NES_T = LOG10( Es_NES_T )

    IF ( OPACITIES % EnergyGrid_Pair % nPoints > 0 .AND. OPACITIES % EnergyGrid_Pair % maxValue > Zero ) THEN
      ALLOCATE( Es_Pair_T(OPACITIES % EnergyGrid_Pair % nPoints) )
      Es_Pair_T = OPACITIES % EnergyGrid_Pair % Values
    ELSE
      ALLOCATE( Es_Pair_T(SIZE( Es_T )) )
      Es_Pair_T = Es_T
    END IF
    ALLOCATE( LogEs_Pair_T(SIZE( Es_Pair_T )) )
    LogEs_Pair_T = LOG10( Es_Pair_T )

    IF ( OPACITIES % EnergyGrid_Brem % nPoints > 0 .AND. OPACITIES % EnergyGrid_Brem % maxValue > Zero ) THEN
      ALLOCATE( Es_Brem_T(OPACITIES % EnergyGrid_Brem % nPoints) )
      Es_Brem_T = OPACITIES % EnergyGrid_Brem % Values
    ELSE
      ALLOCATE( Es_Brem_T(SIZE( Es_T )) )
      Es_Brem_T = Es_T
    END IF
    ALLOCATE( LogEs_Brem_T(SIZE( Es_Brem_T )) )
    LogEs_Brem_T = LOG10( Es_Brem_T )

    ! --- Eta Grid ---

    ALLOCATE( Etas_T(OPACITIES % EtaGrid % nPoints) )
    Etas_T = OPACITIES % EtaGrid  % Values

    ALLOCATE( LogEtas_T(SIZE( Etas_T )) )
    LogEtas_T = LOG10( Etas_T )

    ! --- MuB Grid ---

    ALLOCATE( Mubs_T(OPACITIES % MuBGrid % nPoints) )
    MuBs_T = OPACITIES % MuBGrid  % Values

    ! --- Offsets ---

    ALLOCATE( OS_EmAb(1:OPACITIES % EmAb % nOpacities) )
    OS_EmAb = OPACITIES % EmAb % Offsets

    ALLOCATE( OS_Iso(1:OPACITIES % Scat_Iso % nOpacities, &
                     1:OPACITIES % Scat_Iso % nMoments) )
    OS_Iso = OPACITIES % Scat_Iso % Offsets

    ALLOCATE( OS_NNS(1:OPACITIES % Scat_NNS % nOpacities, &
                     1:OPACITIES % Scat_NNS % nMoments) )
    OS_NNS = OPACITIES % Scat_NNS % Offsets

    ALLOCATE( OS_NES(1:OPACITIES % Scat_NES % nOpacities, &
                     1:OPACITIES % Scat_NES % nMoments) )
    OS_NES = OPACITIES % Scat_NES % Offsets

    ALLOCATE( OS_Pair(1:OPACITIES % Scat_Pair % nOpacities, &
                      1:OPACITIES % Scat_Pair % nMoments) )
    OS_Pair = OPACITIES % Scat_Pair % Offsets

    ALLOCATE( OS_Brem(1:OPACITIES % Scat_Brem % nOpacities, &
                      1:OPACITIES % Scat_Brem % nMoments) )
    OS_Brem = OPACITIES % Scat_Brem % Offsets

    ALLOCATE( EmAb_T(1:OPACITIES % EmAb % nPoints(1), &
                     1:OPACITIES % EmAb % nPoints(2), &
                     1:OPACITIES % EmAb % nPoints(3), &
                     1:OPACITIES % EmAb % nPoints(4), &
                     1:OPACITIES % EmAb % nOpacities) )
    DO iS = 1, OPACITIES % EmAb % nOpacities
      EmAb_T(:,:,:,:,iS) = OPACITIES % EmAb % Opacity(iS) % Values(:,:,:,:)
    END DO

    ALLOCATE( NNS_T(1:OPACITIES % Scat_NNS % nPoints(1), &
                    1:OPACITIES % Scat_NNS % nPoints(2), &
                    1:OPACITIES % Scat_NNS % nPoints(4), &
                    1:OPACITIES % Scat_NNS % nPoints(5), &
                    1:OPACITIES % Scat_NNS % nMoments, &
                    1:OPACITIES % Scat_NNS % nOpacities) )
    DO iS = 1, OPACITIES % Scat_NNS % nOpacities
      DO iM = 1, OPACITIES % Scat_NNS % nMoments
        NNS_T(:,:,:,:,iM,iS) = OPACITIES % Scat_NNS % Kernel(iS) % Values(:,:,iM,:,:)
      END DO
    END DO

    ALLOCATE( NES_T(1:OPACITIES % Scat_NES % nPoints(1), &
                    1:OPACITIES % Scat_NES % nPoints(2), &
                    1:OPACITIES % Scat_NES % nPoints(4), &
                    1:OPACITIES % Scat_NES % nPoints(5), &
                    1:OPACITIES % Scat_NES % nMoments, &
                    1:OPACITIES % Scat_NES % nOpacities) )
    DO iS = 1, OPACITIES % Scat_NES % nOpacities
      DO iM = 1, OPACITIES % Scat_NES % nMoments
        NES_T(:,:,:,:,iM,iS) = OPACITIES % Scat_NES % Kernel(iS) % Values(:,:,iM,:,:)
      END DO
    END DO

    ALLOCATE( Pair_T(1:OPACITIES % Scat_Pair % nPoints(1), &
                     1:OPACITIES % Scat_Pair % nPoints(2), &
                     1:OPACITIES % Scat_Pair % nPoints(4), &
                     1:OPACITIES % Scat_Pair % nPoints(5), &
                     1:OPACITIES % Scat_Pair % nMoments, &
                     1:OPACITIES % Scat_Pair % nOpacities) )
    DO iS = 1, OPACITIES % Scat_Pair % nOpacities
      DO iM = 1, OPACITIES % Scat_Pair % nMoments
        Pair_T(:,:,:,:,iM,iS) = OPACITIES % Scat_Pair % Kernel(iS) % Values(:,:,iM,:,:)
      END DO
    END DO

    ALLOCATE( Brem_T(1:OPACITIES % Scat_Brem % nPoints(1), &
                     1:OPACITIES % Scat_Brem % nPoints(2), &
                     1:OPACITIES % Scat_Brem % nPoints(4), &
                     1:OPACITIES % Scat_Brem % nPoints(5), &
                     1:OPACITIES % Scat_Brem % nMoments, &
                     1:OPACITIES % Scat_Brem % nOpacities) )
    DO iS = 1, OPACITIES % Scat_Brem % nOpacities
      DO iM = 1, OPACITIES % Scat_Brem % nMoments
        Brem_T(:,:,:,:,iM,iS) = OPACITIES % Scat_Brem % Kernel(iS) % Values(:,:,iM,:,:)
      END DO
    END DO

    ALLOCATE( Iso_T(1:OPACITIES % Scat_Iso % nPoints(1), &
                    1:OPACITIES % Scat_Iso % nPoints(3), &
                    1:OPACITIES % Scat_Iso % nPoints(4), &
                    1:OPACITIES % Scat_Iso % nPoints(5), &
                    1:OPACITIES % Scat_Iso % nMoments, &
                    1:OPACITIES % Scat_Iso % nOpacities) )
    DO iS = 1, OPACITIES % Scat_Iso % nOpacities
      DO iM = 1, OPACITIES % Scat_Iso % nMoments
        Iso_T(:,:,:,:,iM,iS) = OPACITIES % Scat_Iso % Kernel(iS) % Values(:,iM,:,:,:)
      END DO
    END DO

    ! Precompute log10 of the non-negative transport kernel Phi_0 - (1/3)*Phi_1 at
    ! every table node so 4D log-interpolation preserves positivity across sharp
    ! nuclear-dissolution transitions where Phi_0 (offset=0) and Phi_1 (large offset)
    ! otherwise mix geometric and near-linear means and can overshoot Phi_1/3 > Phi_0.
    ALLOCATE( OS_IsoTransport(1:OPACITIES % Scat_Iso % nOpacities) )
    ALLOCATE( IsoTransport_T(1:OPACITIES % Scat_Iso % nPoints(1), &
                             1:OPACITIES % Scat_Iso % nPoints(3), &
                             1:OPACITIES % Scat_Iso % nPoints(4), &
                             1:OPACITIES % Scat_Iso % nPoints(5), &
                             1:OPACITIES % Scat_Iso % nOpacities) )
    DO iS = 1, OPACITIES % Scat_Iso % nOpacities
      IF ( OPACITIES % Scat_Iso % nMoments >= 2 ) THEN
        IsoTransport_T(:,:,:,:,iS) = MAX( &
          ( 10.0_DP**Iso_T(:,:,:,:,1,iS) - OS_Iso(iS,1) ) &
          - ( 1.0_DP / 3.0_DP ) * ( 10.0_DP**Iso_T(:,:,:,:,2,iS) - OS_Iso(iS,2) ), Zero )
      ELSE
        IsoTransport_T(:,:,:,:,iS) = MAX( 10.0_DP**Iso_T(:,:,:,:,1,iS) - OS_Iso(iS,1), Zero )
      END IF
      IF ( MINVAL( IsoTransport_T(:,:,:,:,iS) ) > Zero ) THEN
        OS_IsoTransport(iS) = Zero
      ELSE
        OS_IsoTransport(iS) = MAX( 1.0e-100_DP, 1.0e-12_DP * MAXVAL( IsoTransport_T(:,:,:,:,iS) ) )
      END IF
      IsoTransport_T(:,:,:,:,iS) = LOG10( IsoTransport_T(:,:,:,:,iS) + OS_IsoTransport(iS) )
    END DO

    IF(OPACITIES % EmAb % nuclei_EC_table .gt. 0) THEN

      ALLOCATE( Ds_EC_T(OPACITIES % EmAb % EC_Table_nRho) )
      Ds_EC_T = OPACITIES % EmAb % EC_table_rho 
      ALLOCATE( LogDs_EC_T(OPACITIES % EmAb % EC_Table_nRho) )
      LogDs_EC_T = LOG10( Ds_EC_T )
    
      ALLOCATE( Ts_EC_T(OPACITIES % EmAb % EC_Table_nT) )
      Ts_EC_T = OPACITIES % EmAb % EC_table_T 
      ALLOCATE( LogTs_EC_T(OPACITIES % EmAb % EC_Table_nT) )
      LogTs_EC_T = LOG10( Ts_EC_T )

      ALLOCATE( Ys_EC_T(OPACITIES % EmAb % EC_Table_nYe) )
      Ys_EC_T = OPACITIES % EmAb % EC_table_Ye 

      ALLOCATE( Es_EC_T(OPACITIES % EmAb % EC_Table_nE) )
      Es_EC_T = OPACITIES % EmAb % EC_table_E 

      EC_nE   = SIZE(Es_EC_T)
      EC_dE   = Es_EC_T(2) - Es_EC_T(1)

      ALLOCATE(EC_kfmin(nE))
      ALLOCATE(EC_kfmax(nE))
      ALLOCATE(EC_a(nE,2),EC_b(nE,2),EC_ak(nE,2),EC_bk(nE,2))

      ALLOCATE( OS_EmAb_EC_spec (OPACITIES % EmAb% EC_table_nOpacities) )
      OS_EmAb_EC_spec = OPACITIES % EmAb % EC_table_spec_Offsets(1)
      ALLOCATE( OS_EmAb_EC_rate (OPACITIES % EmAb% EC_table_nOpacities) )
      OS_EmAb_EC_rate = OPACITIES % EmAb % EC_table_rate_Offsets(1)

      ALLOCATE( EmAb_EC_spec_T (1:OPACITIES % EmAb % EC_Table_nRho, &
                                1:OPACITIES % EmAb % EC_Table_nT,   &
                                1:OPACITIES % EmAb % EC_Table_nYe,  &
                                1:OPACITIES % EmAb % EC_Table_nE) )
      EmAb_EC_spec_T(:,:,:,:) = OPACITIES % EmAB &
                              % EC_table_spec(1) % Values(:,:,:,:)      

      ALLOCATE( EmAb_EC_rate_T (1:OPACITIES % EmAb % EC_Table_nRho, &
                                1:OPACITIES % EmAb % EC_Table_nT,   &
                                1:OPACITIES % EmAb % EC_Table_nYe) )
      EmAb_EC_rate_T(:,:,:)  = OPACITIES % EmAb &
                              % EC_table_rate(1) % Values(:,:,:)

    END IF

    ALLOCATE( NNS_AT(1:nPointsE, &
                     1:nPointsE, &
                     1:OPACITIES % Scat_NNS % nPoints(4), &
                     1:OPACITIES % Scat_NNS % nPoints(5), &
                     1:OPACITIES % Scat_NNS % nMoments,   &
                     1:OPACITIES % Scat_NNS % nOpacities) )
    NNS_AT = 0.0d0

    ALLOCATE( NES_AT(1:nPointsE, &
                     1:nPointsE, &
                     1:OPACITIES % Scat_NES % nPoints(4), &
                     1:OPACITIES % Scat_NES % nPoints(5), &
                     1:OPACITIES % Scat_NES % nMoments,   &
                     1:OPACITIES % Scat_NES % nOpacities) )
    NES_AT = 0.0d0

    ALLOCATE( Pair_AT(1:nPointsE, &
                      1:nPointsE, &
                      1:OPACITIES % Scat_Pair % nPoints(4), &
                      1:OPACITIES % Scat_Pair % nPoints(5), &
                      1:OPACITIES % Scat_Pair % nMoments,   &
                      1:OPACITIES % Scat_Pair % nOpacities) )
    Pair_AT = 0.0d0

    ALLOCATE( Brem_AT(1:nPointsE, &
                      1:nPointsE, &
                      1:OPACITIES % Scat_Brem % nPoints(4), &
                      1:OPACITIES % Scat_Brem % nPoints(5), &
                      1:OPACITIES % Scat_Brem % nMoments,   &
                      1:OPACITIES % Scat_Brem % nOpacities) )
    Brem_AT = 0.0d0

    use_EC_table = OPACITIES % EmAb % nuclei_EC_table

    CALL DeAllocateOpacityTable( OPACITIES )

    ! --- weak magentism arrays ---

    ALLOCATE( ENu            (1:nPointsE) )
    ALLOCATE( NNS_Xi_Nu_N    (1:nPointsE) )
    ALLOCATE( NNS_Xi_Nu_P    (1:nPointsE) )
    ALLOCATE( NNS_Xi_NuBar_N (1:nPointsE) )
    ALLOCATE( NNS_Xi_NuBar_P (1:nPointsE) )

    DO iN_E1 = 1, nPointsE

      iE1     = MOD( ( iN_E1 - 1 ) / nNodesE, nE ) + 1
      iNodeE1 = MOD(   iN_E1 - 1,              nNodesE ) + 1

      ENu(iN_E1) &
        = NodeCoordinate( MeshE, iE1, iNodeE1 ) / MeV

    END DO

    CALL ComputeNCWeakMagnetismCorrection &
           ( 1, nPointsE, ENu, &
             NNS_Xi_Nu_N, NNS_Xi_Nu_P, &
             NNS_Xi_NuBar_N, NNS_Xi_NuBar_P )

    DEALLOCATE( ENu )

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( always, to: LogEs_T, LogEs_EmAb_T, LogEs_Iso_T, LogEs_NNS_T, LogEs_NES_T, LogEs_Pair_T, LogEs_Brem_T, &
    !$OMP                  LogDs_T, LogTs_T, Ys_T, &
    !$OMP                  LogEtas_T, MuBs_T, &
    !$OMP                  OS_EmAb, OS_Iso, OS_IsoTransport, OS_NNS, OS_NES, OS_Pair, OS_Brem, &
    !$OMP                  EmAb_T, Iso_T, IsoTransport_T, NNS_T, NES_T, Pair_T, Brem_T, &
    !$OMP                  NNS_AT, NES_AT, Pair_AT, Brem_AT, C1, C2, &
    !$OMP                  C1_NuPair, C2_NuPair, &
    !$OMP                  EmAb_Nucleon_MinD, EmAb_Nucleon_MaxD, &
    !$OMP                  EmAb_Nuclei_MinD, EmAb_Nuclei_MaxD, &
    !$OMP                  EmAb_MinD, EmAb_MaxD, &
    !$OMP                  EmAb_Muon_MinD, EmAb_Muon_MaxD, &
    !$OMP                  EmAb_Muon_Method, nE_Muon_2D, &
    !$OMP                  Iso_MinD, Iso_MaxD, &
    !$OMP                  NNS_MinD, NNS_MaxD, &
    !$OMP                  NES_MinD, NES_MaxD, &
    !$OMP                  Pair_MinD, Pair_MaxD, &
    !$OMP                  Brem_MinD, Brem_MaxD, &
    !$OMP                  NuPair_MinD, NuPair_MaxD, &
    !$OMP                  NMS_MinD, NMS_MaxD, LFE_MinD, LFE_MaxD, &
    !$OMP                  LFC_MinD, LFC_MaxD, IMD_MinD, IMD_MaxD, &
    !$OMP                  Op_MinD, Op_MaxD, &
    !$OMP                  NNS_Xi_Nu_N, NNS_Xi_Nu_P, &
    !$OMP                  NNS_Xi_NuBar_N, NNS_Xi_NuBar_P )
    !$OMP TARGET UPDATE TO( use_EC_table, IsoTableLoaded, IsoIncludesNucleonScattering )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( LogEs_T, LogEs_EmAb_T, LogEs_Iso_T, LogEs_NNS_T, LogEs_NES_T, LogEs_Pair_T, LogEs_Brem_T, &
    !$ACC   LogDs_T, LogTs_T, Ys_T,            &
    !$ACC   LogEtas_T, MuBs_T,                       &
    !$ACC   OS_EmAb, OS_Iso, OS_IsoTransport, OS_NNS, OS_NES, OS_Pair, OS_Brem,  &
    !$ACC   EmAb_T, Iso_T, IsoTransport_T, NNS_T, NES_T, Pair_T, Brem_T,       &
    !$ACC   NNS_AT, NES_AT, Pair_AT, Brem_AT, C1, C2,           &
    !$ACC   C1_NuPair, C2_NuPair, &
    !$ACC   EmAb_Nucleon_MinD, EmAb_Nucleon_MaxD, &
    !$ACC   EmAb_Nuclei_MinD, EmAb_Nuclei_MaxD, &
    !$ACC   EmAb_MinD, EmAb_MaxD, &
    !$ACC   EmAb_Muon_MinD, EmAb_Muon_MaxD, &
    !$ACC   EmAb_Muon_Method, nE_Muon_2D, &
    !$ACC   Iso_MinD, Iso_MaxD, &
    !$ACC   NNS_MinD, NNS_MaxD, &
    !$ACC   NES_MinD, NES_MaxD, &
    !$ACC   Pair_MinD, Pair_MaxD, &
    !$ACC   Brem_MinD, Brem_MaxD, &
    !$ACC   NuPair_MinD, NuPair_MaxD, &
    !$ACC   NMS_MinD, NMS_MaxD, LFE_MinD, LFE_MaxD, &
    !$ACC   LFC_MinD, LFC_MaxD, IMD_MinD, IMD_MaxD, &
    !$ACC   Op_MinD, Op_MaxD, &
    !$ACC   NNS_Xi_Nu_N, NNS_Xi_Nu_P, &
    !$ACC   NNS_Xi_NuBar_N, NNS_Xi_NuBar_P, &
    !$ACC   use_EC_table, IsoTableLoaded, IsoIncludesNucleonScattering )
#endif

    IF(ALLOCATED( MuonCC_QuadratureNodes ))THEN
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA &
    !$OMP MAP( to: MuonCC_QuadratureNodes, MuonCC_QuadratureWeights )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE &
    !$ACC ( MuonCC_QuadratureNodes, MuonCC_QuadratureWeights )
#endif
    END IF

    IF(use_EC_table .gt. 0)THEN

    ASSOCIATE ( CenterE => MeshE % Center(1:nE), &
                WidthE  => MeshE % Width(1:nE),  &
                NodesE  => MeshE % Nodes )

      EC_E_max = Es_EC_T(EC_nE)

      DO k = 1, nE
        E_cells(k)  = CenterE(k) / MeV
        dE_cells(k) = WidthE(k)  / MeV
        E_faces(k)  = (CenterE(k) - 0.5d0*WidthE(k)) / MeV
      ENDDO 
      E_faces(nE+1)  = (CenterE(nE) + 0.5d0*WidthE(nE)) / MeV

      EC_iE_max     = 1
      EC_iNodeE_max = 1
      DO kk = 1, nPointsE
        iE1     = MOD( (kk-1) / nNodesE, nE      ) + 1
        iNodeE1 = MOD( (kk-1)          , nNodesE ) + 1
        x = NodeCoordinate( CenterE(iE1), WidthE(iE1), NodesE(iNodeE1) ) / MeV
        if(E_faces(iE1)<=EC_E_max) EC_iE_max     = iE1
        if(x <= EC_E_max)          EC_iNodeE_max = kk
      ENDDO

      EC_kfmin = 1
      EC_kfmax = 1
      EC_a     = -1.0d0
      EC_b     = -1.0d0
      EC_ak    = -1
      EC_bk    = -1
 
      DO k = 1, EC_iE_max
        DO kk = 1, EC_nE
          IF(E_faces(k) .ge. Es_EC_T(kk)) THEN
            EC_kfmin(k) = kk
          ELSE
            EXIT
          END IF
        ENDDO
        DO kk = EC_nE, 1, -1
          IF(E_faces(k+1) .le. Es_EC_T(kk)) THEN
            EC_kfmax(k) = kk-1
          ELSE
            EXIT
          END IF
        ENDDO
        IF (EC_kfmax(k).gt.EC_nE) EC_kfmax(k)=EC_nE
        IF (EC_kfmin(k).gt.EC_nE) EC_kfmin(k)=EC_nE
        IF (EC_kfmax(k).lt.1)     EC_kfmax(k)=1
        IF (EC_kfmin(k).lt.1)     EC_kfmin(k)=1
      ENDDO

      EC_kfmax(EC_iE_max) = EC_nE

      DO k = 1, EC_iE_max

        !thornado energy element is fully contained within
        !an energy bin of the tabulated EC table
        IF(EC_kfmin(k) >= EC_kfmax(k)) THEN
          EC_a (k,1) = E_faces(k)
          EC_a (k,1) = MAX(EC_a (k,1), 0.0d0)
          EC_a (k,1) = MIN(EC_a (k,1), Es_EC_T(EC_nE))

          EC_ak(k,1) = EC_kfmin(k)
          EC_ak(k,1) = MAX(EC_ak(k,1), 1)
          EC_ak(k,2) = EC_ak(k,1) + 1
          IF(EC_ak(k,2) > EC_nE) THEN
            EC_ak(k,2) = EC_nE
            EC_ak(k,1) = EC_ak(k,2) - 1
          END IF

          EC_b (k,2) = E_faces(k+1) 
          EC_b (k,2) = MAX(EC_b (k,2), 0.0d0)
          EC_b (k,2) = MIN(EC_b (k,2), Es_EC_T(EC_nE))

          EC_bk(k,1) = EC_ak(k,1)
          EC_bk(k,2) = EC_ak(k,2)
        ELSE
          EC_a (k,1) = E_faces(k)
          EC_a (k,1) = MAX(EC_a (k,1), 0.0d0)
          EC_a (k,1) = MIN(EC_a (k,1), Es_EC_T(EC_nE))

          EC_ak(k,1) = EC_kfmin(k)
          EC_ak(k,1) = MAX(EC_ak(k,1), 1)
          EC_ak(k,2) = EC_ak(k,1) + 1
          IF(EC_ak(k,2) > EC_nE) THEN
            EC_ak(k,2) = EC_nE
            EC_ak(k,1) = EC_ak(k,2) - 1
          END IF

          EC_b (k,1) = Es_EC_T(EC_kfmin(k)+1)
          EC_b (k,1) = MAX(EC_b (k,1), 0.0d0)
          EC_b (k,1) = MIN(EC_b (k,1), Es_EC_T(EC_nE))

          EC_a (k,2) = Es_EC_T(EC_kfmax(k))

          EC_b (k,2) = E_faces(k+1) 
          EC_b (k,2) = MAX(EC_b (k,2), 0.0d0)
          EC_b (k,2) = MIN(EC_b (k,2), Es_EC_T(EC_nE))

          EC_bk(k,1) = EC_kfmax(k)
          EC_bk(k,1) = MAX(EC_bk(k,1), 1)
          EC_bk(k,2) = EC_bk(k,1) + 1
          IF(EC_bk(k,2) > EC_nE) THEN
            EC_bk(k,2) = EC_nE
            EC_bk(k,1) = EC_bk(k,2) - 1
          END IF

        END IF
      
      ENDDO

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET ENTER DATA                           & 
    !$OMP MAP( always, to:                            &
    !$OMP   Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, LogDs_EC_T, LogTs_EC_T, &
    !$OMP   OS_EmAb_EC_rate, OS_EmAb_EC_spec,         &
    !$OMP   EmAb_EC_rate_T, EmAb_EC_spec_T,           &
    !$OMP   EC_nE, EC_dE, EC_iE_max, EC_iNodeE_max,   & 
    !$OMP   EC_kfmin, EC_kfmax, use_EC_table,         &
    !$OMP   EC_a, EC_b, EC_ak, EC_bk )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE DEVICE                               &
    !$ACC ( Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, LogDs_EC_T, LogTs_EC_T, &
    !$ACC   OS_EmAb_EC_rate, OS_EmAb_EC_spec,         &
    !$ACC   EmAb_EC_rate_T, EmAb_EC_spec_T,           &
    !$ACC   EC_nE, EC_dE, EC_iE_max, EC_iNodeE_max,   &
    !$ACC   EC_kfmin, EC_kfmax, use_EC_table,         &
    !$ACC   EC_a, EC_b, EC_ak, EC_bk )
#endif

    END ASSOCIATE
    END IF


    ASSOCIATE ( CenterE => MeshE % Center, &
                WidthE  => MeshE % Width,  &
                NodesE  => MeshE % Nodes )


#if defined(THORNADO_OMP_OL)
    !!$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !!$OMP MAP( to: CenterE, WidthE, NodesE ) &
    !!$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC COPYIN( CenterE, WidthE, NodesE ) &
    !$ACC PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 ) &
    !$ACC PRESENT( LogEs_NNS_T, OS_NNS, NNS_T, NNS_AT )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#endif
    DO iS = 1, nOpacities_NNS
      DO iM = 1, nMoments_NNS
        DO iMuB = 1, nPointsMuB_NNS
          DO iT = 1, nPointsT_NNS
            DO iN_E2 = 1, nPointsE
              DO iN_E1 = 1, nPointsE

                iE1     = MOD( (iN_E1-1) / nNodesE, nE      ) + 1
                iNodeE1 = MOD( (iN_E1-1)          , nNodesE ) + 1

                iE2     = MOD( (iN_E2-1) / nNodesE, nE      ) + 1
                iNodeE2 = MOD( (iN_E2-1)          , nNodesE ) + 1

                LogE1 = LOG10( NodeCoordinate( CenterE(iE1), WidthE(iE1), NodesE(iNodeE1) ) / MeV )
                LogE2 = LOG10( NodeCoordinate( CenterE(iE2), WidthE(iE2), NodesE(iNodeE2) ) / MeV )

                CALL LogInterpolateSingleVariable_2D_Custom_Point &
                       ( LogE1, LogE2, LogEs_NNS_T, LogEs_NNS_T, OS_NNS(iS,iM), NNS_T(:,:,iT,iMuB,iM,iS), &
                         NNS_AT(iN_E1,iN_E2,iT,iMuB,iM,iS) )

                NNS_AT(iN_E1,iN_E2,iT,iMuB,iM,iS) &
                  = LOG10( NNS_AT(iN_E1,iN_E2,iT,iMuB,iM,iS) + OS_NNS(iS,iM) )

              END DO
            END DO
          END DO
        END DO
      END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !!$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !!$OMP MAP( to: CenterE, WidthE, NodesE ) &
    !!$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC COPYIN( CenterE, WidthE, NodesE ) &
    !$ACC PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 ) &
    !$ACC PRESENT( LogEs_NES_T, OS_NES, NES_T, NES_AT )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#endif
    DO iS = 1, nOpacities_NES
      DO iM = 1, nMoments_NES
        DO iEta = 1, nPointsEta_NES
          DO iT = 1, nPointsT_NES
            DO iN_E2 = 1, nPointsE
              DO iN_E1 = 1, nPointsE

                iE1     = MOD( (iN_E1-1) / nNodesE, nE      ) + 1
                iNodeE1 = MOD( (iN_E1-1)          , nNodesE ) + 1

                iE2     = MOD( (iN_E2-1) / nNodesE, nE      ) + 1
                iNodeE2 = MOD( (iN_E2-1)          , nNodesE ) + 1

                LogE1 = LOG10( NodeCoordinate( CenterE(iE1), WidthE(iE1), NodesE(iNodeE1) ) / MeV )
                LogE2 = LOG10( NodeCoordinate( CenterE(iE2), WidthE(iE2), NodesE(iNodeE2) ) / MeV )

                CALL LogInterpolateSingleVariable_2D_Custom_Point &
                       ( LogE1, LogE2, LogEs_NES_T, LogEs_NES_T, OS_NES(iS,iM), NES_T(:,:,iT,iEta,iM,iS), &
                         NES_AT(iN_E1,iN_E2,iT,iEta,iM,iS) )

                NES_AT(iN_E1,iN_E2,iT,iEta,iM,iS) &
                  = LOG10( NES_AT(iN_E1,iN_E2,iT,iEta,iM,iS) + OS_NES(iS,iM) )

              END DO
            END DO
          END DO
        END DO
      END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !!$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !!$OMP MAP( to: CenterE, WidthE, NodesE ) &
    !!$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC COPYIN( CenterE, WidthE, NodesE ) &
    !$ACC PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 ) &
    !$ACC PRESENT( LogEs_Pair_T, OS_Pair, Pair_T, Pair_AT )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#endif
    DO iS = 1, nOpacities_Pair
      DO iM = 1, nMoments_Pair
        DO iEta = 1, nPointsEta_Pair
          DO iT = 1, nPointsT_Pair
            DO iN_E2 = 1, nPointsE
              DO iN_E1 = 1, nPointsE

                iE1     = MOD( (iN_E1-1) / nNodesE, nE      ) + 1
                iNodeE1 = MOD( (iN_E1-1)          , nNodesE ) + 1

                iE2     = MOD( (iN_E2-1) / nNodesE, nE      ) + 1
                iNodeE2 = MOD( (iN_E2-1)          , nNodesE ) + 1

                LogE1 = LOG10( NodeCoordinate( CenterE(iE1), WidthE(iE1), NodesE(iNodeE1) ) / MeV )
                LogE2 = LOG10( NodeCoordinate( CenterE(iE2), WidthE(iE2), NodesE(iNodeE2) ) / MeV )

                CALL LogInterpolateSingleVariable_2D_Custom_Point &
                       ( LogE1, LogE2, LogEs_Pair_T, LogEs_Pair_T, OS_Pair(iS,iM), Pair_T(:,:,iT,iEta,iM,iS), &
                         Pair_AT(iN_E1,iN_E2,iT,iEta,iM,iS) )

                Pair_AT(iN_E1,iN_E2,iT,iEta,iM,iS) &
                  = LOG10( Pair_AT(iN_E1,iN_E2,iT,iEta,iM,iS) + OS_Pair(iS,iM) )

              END DO
            END DO
          END DO
        END DO
      END DO
    END DO

#if defined(THORNADO_OMP_OL)
    !!$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO SIMD COLLAPSE(6) &
    !!$OMP MAP( to: CenterE, WidthE, NodesE ) &
    !!$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#elif defined(THORNADO_OACC)
    !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(6) &
    !$ACC COPYIN( CenterE, WidthE, NodesE ) &
    !$ACC PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 ) &
    !$ACC PRESENT( LogEs_Brem_T, OS_Brem, Brem_T, Brem_AT )
#elif defined(THORNADO_OMP)
    !$OMP PARALLEL DO COLLAPSE(6) &
    !$OMP PRIVATE( LogE1, LogE2, iE1, iE2, iNodeE1, iNodeE2 )
#endif
    DO iS = 1, nOpacities_Brem
      DO iM = 1, nMoments_Brem
        DO iD = 1, nPointsD_Brem
          DO iT = 1, nPointsT_Brem
            DO iN_E2 = 1, nPointsE
              DO iN_E1 = 1, nPointsE 

                iE1     = MOD( (iN_E1-1) / nNodesE, nE      ) + 1
                iNodeE1 = MOD( (iN_E1-1)          , nNodesE ) + 1

                iE2     = MOD( (iN_E2-1) / nNodesE, nE      ) + 1
                iNodeE2 = MOD( (iN_E2-1)          , nNodesE ) + 1

                LogE1 = LOG10( NodeCoordinate( CenterE(iE1), WidthE(iE1), NodesE(iNodeE1) ) / MeV )
                LogE2 = LOG10( NodeCoordinate( CenterE(iE2), WidthE(iE2), NodesE(iNodeE2) ) / MeV )

                CALL LogInterpolateSingleVariable_2D_Custom_Point &
                       ( LogE1, LogE2, LogEs_Brem_T, LogEs_Brem_T, OS_Brem(iS,iM), Brem_T(:,:,iD,iT,iM,iS), &
                         Brem_AT(iN_E1,iN_E2,iD,iT,iM,iS) )

                Brem_AT(iN_E1,iN_E2,iD,iT,iM,iS) &
                  = LOG10( Brem_AT(iN_E1,iN_E2,iD,iT,iM,iS) + OS_Brem(iS,iM) )

              END DO
            END DO
          END DO
        END DO
      END DO
    END DO

    END ASSOCIATE

#if defined(THORNADO_OMP_OL)
    !!$OMP TARGET UPDATE FROM &
    !$OMP TARGET UPDATE TO &
    !$OMP ( NNS_AT, NES_AT, Pair_AT, Brem_AT )
#elif defined(THORNADO_OACC)
    !$ACC UPDATE HOST &
    !$ACC ( NNS_AT, NES_AT, Pair_AT, Brem_AT )
#endif

#endif

#ifdef MICROPHYSICS_WEAKLIB
    LeptonicTableFiles=''
    IF(PRESENT(OpacityTableName_NLS_Option))LeptonicTableFiles(1)=OpacityTableName_NLS_Option
    IF(PRESENT(OpacityTableName_LF_Option))LeptonicTableFiles(2)=OpacityTableName_LF_Option
    IF(PRESENT(OpacityTableName_IMD_Option))LeptonicTableFiles(3)=OpacityTableName_IMD_Option
    RequestedLeptonic=[UseGeneralNES,.FALSE.,.FALSE.,.FALSE.,.FALSE.]
    IF(PRESENT(LeptonicProcesses_Option))RequestedLeptonic=LeptonicProcesses_Option
    RequestedLeptonic(1)=RequestedLeptonic(1) .AND. UseGeneralNES .AND. NES_MinD<=NES_MaxD &
      .AND. LEN_TRIM(LeptonicTableFiles(1))>0
    RequestedLeptonic(2)=RequestedLeptonic(2) .AND. MAX(NMS_MinD,EmAb_Muon_MinD)<=MIN(NMS_MaxD,EmAb_Muon_MaxD) &
      .AND. LEN_TRIM(LeptonicTableFiles(1))>0
    RequestedLeptonic(3)=RequestedLeptonic(3) .AND. MAX(LFE_MinD,EmAb_Muon_MinD)<=MIN(LFE_MaxD,EmAb_Muon_MaxD) &
      .AND. LEN_TRIM(LeptonicTableFiles(2))>0
    RequestedLeptonic(4)=RequestedLeptonic(4) .AND. MAX(LFC_MinD,EmAb_Muon_MinD)<=MIN(LFC_MaxD,EmAb_Muon_MaxD) &
      .AND. LEN_TRIM(LeptonicTableFiles(2))>0
    RequestedLeptonic(5)=RequestedLeptonic(5) .AND. MAX(IMD_MinD,EmAb_Muon_MinD)<=MIN(IMD_MaxD,EmAb_Muon_MaxD) &
      .AND. LEN_TRIM(LeptonicTableFiles(3))>0
    IF(ANY(LEN_TRIM(LeptonicTableFiles)>0))THEN
      IF(ANY(RequestedLeptonic))THEN
        ALLOCATE(LeptonicEnergyNodes(nPointsE))
        DO iN_E1=1,nPointsE
          iE1=MOD((iN_E1-1)/nNodesE,nE)+1
          iNodeE1=MOD(iN_E1-1,nNodesE)+1
          LeptonicEnergyNodes(iN_E1)=NodeCoordinate(MeshE%Center(iE1),MeshE%Width(iE1),MeshE%Nodes(iNodeE1))/MeV
        END DO
        CALL ReadLeptonicOpacityTables(LeptonicTableFiles,LeptonicStatus,LeptonicEnergyNodes,RequestedLeptonic)
        DEALLOCATE(LeptonicEnergyNodes)
      ELSE
        CALL ReadLeptonicOpacityTables(LeptonicTableFiles,LeptonicStatus,Wanted_Option=RequestedLeptonic)
      END IF
      IF(LeptonicStatus/=0)THEN
        IF(Verbose)THEN
          WRITE(*,*) 'Invalid or incomplete leptonic opacity files (NLS, LF, IMD):'
          DO iS=1,3
            WRITE(*,*) TRIM(LeptonicTableFiles(iS))
          END DO
          WRITE(*,*) 'Required NES,NMS,LFE,LFC,IMD: ',RequestedLeptonic
        END IF
        CALL MPI_ABORT(MPI_COMM_WORLD,-1,ierr)
      END IF
      IF(Verbose)THEN
        CALL GetLoadedLeptonicTables(LoadedLeptonic,LeptonicEnergyCount)
        WRITE(*,'(A,5(1X,L1),A,I0)') '  Loaded leptonic tables NES NMS LFE LFC IMD:', &
          LoadedLeptonic,'; energy nodes: ',LeptonicEnergyCount
      END IF
    END IF
#endif
  END SUBROUTINE InitializeOpacities_TABLE


  SUBROUTINE FinalizeOpacities_TABLE

#ifdef MICROPHYSICS_WEAKLIB
    CALL FinalizeLeptonicOpacityTables

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA MAP( release: MuonCCCorrections )
#endif

  IF(Use_OpacityTables)THEN

#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: LogEs_T, LogEs_EmAb_T, LogEs_Iso_T, LogEs_NNS_T, LogEs_NES_T, LogEs_Pair_T, LogEs_Brem_T, &
    !$OMP               LogDs_T, LogTs_T, Ys_T, LogEtas_T, MuBs_T, &
    !$OMP               OS_EmAb, OS_Iso, OS_IsoTransport, OS_NNS, OS_NES, OS_Pair, OS_Brem, &
    !$OMP               EmAb_T, Iso_T, IsoTransport_T, NNS_T, NES_T, Pair_T, Brem_T, &
    !$OMP               NNS_AT, NES_AT, Pair_AT, Brem_AT, C1, C2, &
    !$OMP               C1_NuPair, C2_NuPair, &
    !$OMP               EmAb_Nucleon_MinD, EmAb_Nucleon_MaxD, &
    !$OMP               EmAb_Nuclei_MinD, EmAb_Nuclei_MaxD, &
    !$OMP               EmAb_MinD, EmAb_MaxD, &
    !$OMP               EmAb_Muon_MinD, EmAb_Muon_MaxD, &
    !$OMP               EmAb_Muon_Method, nE_Muon_2D, &
    !$OMP               Iso_MinD, Iso_MaxD, &
    !$OMP               NNS_MinD, NNS_MaxD, &
    !$OMP               NES_MinD, NES_MaxD, &
    !$OMP               Pair_MinD, Pair_MaxD, &
    !$OMP               Brem_MinD, Brem_MaxD, &
    !$OMP               NuPair_MinD, NuPair_MaxD, &
    !$OMP               NMS_MinD, NMS_MaxD, LFE_MinD, LFE_MaxD, &
    !$OMP               LFC_MinD, LFC_MaxD, IMD_MinD, IMD_MaxD, &
    !$OMP               Op_MinD, Op_MaxD, &
    !$OMP               NNS_Xi_Nu_N, NNS_Xi_Nu_P, &
    !$OMP               NNS_Xi_NuBar_N, NNS_Xi_NuBar_P )

    IF(use_EC_table > 0)THEN
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, LogDs_EC_T, LogTs_EC_T, &
    !$OMP               OS_EmAb_EC_rate, OS_EmAb_EC_spec,       &
    !$OMP               EmAb_EC_rate_T, EmAb_EC_spec_T,         &
    !$OMP               EC_nE, EC_dE, EC_iE_max, EC_iNodeE_max, &
    !$OMP               EC_kfmin, EC_kfmax, use_EC_table,       &
    !$OMP               EC_a, EC_b, EC_ak, EC_bk )
    END IF
#endif

    DEALLOCATE( Es_T, Es_EmAb_T, Es_Iso_T, Es_NNS_T, Es_NES_T, Es_Pair_T, Es_Brem_T )
    DEALLOCATE( Ds_T, Ts_T, Ys_T, Etas_T, MuBs_T )
    DEALLOCATE( LogEs_T, LogEs_EmAb_T, LogEs_Iso_T, LogEs_NNS_T, LogEs_NES_T, LogEs_Pair_T, LogEs_Brem_T )
    DEALLOCATE( LogDs_T, LogTs_T, LogEtas_T )

    DEALLOCATE( OS_EmAb, OS_Iso, OS_IsoTransport, OS_NNS, OS_NES, OS_Pair, OS_Brem )
    DEALLOCATE( EmAb_T, Iso_T, IsoTransport_T, NNS_T, NES_T, Pair_T, Brem_T )
    DEALLOCATE( NNS_AT, NES_AT, Pair_AT, Brem_AT )

    DEALLOCATE( NNS_Xi_Nu_N, NNS_Xi_Nu_P )
    DEALLOCATE( NNS_Xi_NuBar_N, NNS_Xi_NuBar_P )

    IF(use_EC_table > 0)THEN
      DEALLOCATE( OS_EmAb_EC_spec, OS_EmAb_EC_rate )
      DEALLOCATE( EmAb_EC_rate_T, EmAb_EC_spec_T )
      DEALLOCATE( Ds_EC_T, Ts_EC_T, Ys_EC_T, Es_EC_T, LogDs_EC_T, LogTs_EC_T )
      DEALLOCATE( EC_kfmin, EC_kfmax, EC_a, EC_b, EC_ak, EC_bk )
    END IF

    IF(ALLOCATED( MuonCC_QuadratureNodes ))THEN
#if defined(THORNADO_OMP_OL)
    !$OMP TARGET EXIT DATA &
    !$OMP MAP( release: MuonCC_QuadratureNodes, MuonCC_QuadratureWeights )
#endif
      DEALLOCATE( MuonCC_QuadratureNodes, MuonCC_QuadratureWeights )
    END IF

  END IF

  IsoTableLoaded               = .FALSE.
  IsoIncludesNucleonScattering = .FALSE.

#endif

  END SUBROUTINE FinalizeOpacities_TABLE


  SUBROUTINE ComputeAbsorptionOpacity_TABLE &
               ( E, D, T, Y, X1, X2, X3, Chi )

    REAL(DP), DIMENSION(:),   INTENT(in)  :: E, D, T, Y, X1, X2, X3
    REAL(DP), DIMENSION(:,:), INTENT(out) :: Chi

    REAL(DP), DIMENSION(SIZE(E)) :: LogE

#ifdef MICROPHYSICS_WEAKLIB

!!$    IF( .NOT. InterpTest )THEN
!!$
!!$      CALL LogInterpolateSingleVariable_1D3D &
!!$             ( E / MeV, D / ( Gram / Centimeter**3 ), T / Kelvin, Y, &
!!$               Es_T, Ds_T, Ts_T, Ys_T, [ 1, 1, 1, 0 ], &
!!$               OPACITIES % EmAb % Offsets(1), &
!!$               OPACITIES % EmAb % Opacity(1) % Values, &
!!$               Chi )
!!$
!!$    ELSE
!!$
!!$      LogE = LOG10( E / MeV )
!!$
!!$      CALL LogInterpolateSingleVariable_1D3D_Custom           &
!!$             ( LogE, LOG10( D / ( Gram / Centimeter**3 ) ), &
!!$               LOG10( T / Kelvin ), Y, &
!!$               LogEs_T, LogDs_T, LogTs_T, Ys_T, &
!!$               OPACITIES % EmAb % Offsets(1), &
!!$               OPACITIES % EmAb % Opacity(1) % Values, &
!!$               Chi )
!!$
!!$    END IF
!!$
!!$    Chi(:,:) = Chi(:,:) * ( 1.0_DP / Centimeter )

#else

    Chi(:,:) = 0.0_DP

#endif

  END SUBROUTINE ComputeAbsorptionOpacity_TABLE


  SUBROUTINE ComputeScatteringOpacity_ES_TABLE &
               ( E, D, T, Y, X1, X2, X3, Sigma )

    REAL(DP), DIMENSION(:),   INTENT(in)  :: E, D, T, Y, X1, X2, X3
    REAL(DP), DIMENSION(:,:), INTENT(out) :: Sigma

    REAL(DP), DIMENSION(SIZE(E)) :: LogE

#ifdef MICROPHYSICS_WEAKLIB

!!$    IF( .NOT. InterpTest )THEN
!!$
!!$      CALL LogInterpolateSingleVariable_1D3D &
!!$             ( E / MeV, D / ( Gram / Centimeter**3 ), T / Kelvin, Y, &
!!$               Es_T, Ds_T, Ts_T, Ys_T, [ 1, 1, 1, 0 ], &
!!$               OPACITIES % Scat_Iso % Offsets(1,1), &
!!$               OPACITIES % Scat_Iso % Kernel(1) % Values(:,1,:,:,:), &
!!$               Sigma )
!!$
!!$    ELSE
!!$
!!$      LogE = LOG10( E / MeV )
!!$
!!$      CALL LogInterpolateSingleVariable_1D3D_Custom         &
!!$             ( LogE, LOG10( D / ( Gram / Centimeter**3 ) ), &
!!$               LOG10( T / Kelvin ), Y, &
!!$               LogEs_T, LogDs_T, LogTs_T, Ys_T, &
!!$               OPACITIES % Scat_Iso % Offsets(1,1), &
!!$               OPACITIES % Scat_Iso % Kernel(1) % Values(:,1,:,:,:), &
!!$               Sigma )
!!$
!!$    END IF
!!$
!!$    Sigma(:,:) = Sigma(:,:) * ( 1.0_DP / Centimeter )

#else

    Sigma(:,:) = 0.0_DP

#endif

  END SUBROUTINE ComputeScatteringOpacity_ES_TABLE


  SUBROUTINE ComputeScatteringOpacity_NES_TABLE( E, T, Eta, R0_In, R0_Out )

    REAL(DP), DIMENSION(:),     INTENT(in)  :: E, T, Eta
    REAL(DP), DIMENSION(:,:,:), INTENT(out) :: R0_In, R0_Out

    INTEGER :: iX
    REAL(DP), DIMENSION(SIZE(E)) :: LogE

    PRINT*, "ComputeScatteringOpacity_NES_TABLE Disabled"
    BLOCK
      USE mpi, ONLY: MPI_COMM_WORLD,MPI_ABORT
      INTEGER :: AbortStatus
      CALL MPI_ABORT(MPI_COMM_WORLD,-1,AbortStatus)
    END BLOCK

#ifdef MICROPHYSICS_WEAKLIB

!!$    IF( .NOT. InterpTest )THEN
!!$
!!$      CALL LogInterpolateSingleVariable_2D2D &
!!$             ( E / MeV, E / MeV, T / Kelvin, Eta, &
!!$               Es_T, Es_T, Ts_T, Etas_T, [ 1, 1, 1, 1 ], &
!!$               OPACITIES % Scatt_NES % Offsets(1,1), &
!!$               OPACITIES % Scatt_NES % Kernel(1) % Values(:,:,:,:,1), &
!!$               R0_Out )
!!$
!!$    ELSE
!!$
!!$      LogE = LOG10( E / MeV )
!!$
!!$      CALL LogInterpolateSingleVariable_2D2D_Custom &
!!$             ( LogE, LogE, LOG10( T / Kelvin ), LOG10( Eta ), &
!!$               LogEs_T, LogEs_T, LogTs_T, LogEtas_T, &
!!$               OPACITIES % Scatt_NES % Offsets(1,1), &
!!$               OPACITIES % Scatt_NES % Kernel(1) % Values(:,:,:,:,1), &
!!$               R0_Out )
!!$
!!$    END IF
!!$
!!$    R0_Out = R0_Out * ( 1.0_DP / ( Centimeter * MeV**3 ) )
!!$
!!$    DO iX = 1, SIZE( T )
!!$
!!$      R0_In(:,:,iX) = TRANSPOSE( R0_Out(:,:,iX) )
!!$
!!$    END DO

#else

  R0_In (:,:,:) = 0.0_DP
  R0_Out(:,:,:) = 0.0_DP

#endif

  END SUBROUTINE ComputeScatteringOpacity_NES_TABLE


  LOGICAL FUNCTION QueryOpacity_ECTable( D, T, Y, Ah )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D, T, Y, Ah

    IF(use_EC_table .gt. 0)THEN

      QueryOpacity_ECTable &
          = D  >  Ds_EC_T(1) .AND. D  <  Ds_EC_T(SIZE(Ds_EC_T)) &
      .AND. D  >= EmAb_Nuclei_MinD .AND. D <= EmAb_Nuclei_MaxD &
      .AND. T  >  Ts_EC_T(1) .AND. T  <  Ts_EC_T(SIZE(Ts_EC_T)) &
      .AND. Y  >  Ys_EC_T(1) .AND. Y  <  Ys_EC_T(SIZE(Ys_EC_T)) &
      .AND. Ah >= 40.0d0

    ELSE

      QueryOpacity_ECTable = .FALSE.

    END IF

  END FUNCTION QueryOpacity_ECTable


  LOGICAL FUNCTION QueryOpacity_EmAb_Nucleon( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_EmAb_Nucleon &
        = ( D >= EmAb_Nucleon_MinD .AND. D <= EmAb_Nucleon_MaxD )

  END FUNCTION QueryOpacity_EmAb_Nucleon


  LOGICAL FUNCTION QueryOpacity_EmAb_Muon( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_EmAb_Muon &
        = ( D >= EmAb_Muon_MinD .AND. D <= EmAb_Muon_MaxD )

  END FUNCTION QueryOpacity_EmAb_Muon


  LOGICAL FUNCTION QueryOpacity_EmAb( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_EmAb &
        = ( D >= EmAb_MinD .AND. D <= EmAb_MaxD ) !&

  END FUNCTION QueryOpacity_EmAb


  LOGICAL FUNCTION QueryOpacity_Iso( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_Iso &
        = ( D >= Iso_MinD .AND. D <= Iso_MaxD )

  END FUNCTION QueryOpacity_Iso


  LOGICAL FUNCTION QueryOpacity_NNS( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_NNS &
        = ( D >= NNS_MinD .AND. D <= NNS_MaxD )

  END FUNCTION QueryOpacity_NNS


  LOGICAL FUNCTION QueryOpacity_NES( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_NES &
        = ( D >= NES_MinD .AND. D <= NES_MaxD )

  END FUNCTION QueryOpacity_NES


  LOGICAL FUNCTION QueryOpacity_Pair( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_Pair &
        = ( D >= Pair_MinD .AND. D <= Pair_MaxD )

  END FUNCTION QueryOpacity_Pair


  LOGICAL FUNCTION QueryOpacity_Brem( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_Brem &
        = ( D >= Brem_MinD .AND. D <= Brem_MaxD )

  END FUNCTION QueryOpacity_Brem


  LOGICAL FUNCTION QueryOpacity_NuPair( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_NuPair &
        = ( D >= NuPair_MinD .AND. D <= NuPair_MaxD )

  END FUNCTION QueryOpacity_NuPair


  ! The muon EmAb density window is the common muon-interaction switch.
  ! Each additional process may restrict this window further.  SetOpacityMask
  ! subsequently reduces every process over complete spatial elements.
  LOGICAL FUNCTION QueryOpacity_NMS( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_NMS = QueryOpacity_EmAb_Muon( D ) &
                        .AND. ( D >= NMS_MinD .AND. D <= NMS_MaxD )

  END FUNCTION QueryOpacity_NMS


  LOGICAL FUNCTION QueryOpacity_LFE( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_LFE = QueryOpacity_EmAb_Muon( D ) &
                        .AND. ( D >= LFE_MinD .AND. D <= LFE_MaxD )

  END FUNCTION QueryOpacity_LFE


  LOGICAL FUNCTION QueryOpacity_LFC( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_LFC = QueryOpacity_EmAb_Muon( D ) &
                        .AND. ( D >= LFC_MinD .AND. D <= LFC_MaxD )

  END FUNCTION QueryOpacity_LFC


  LOGICAL FUNCTION QueryOpacity_IMD( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity_IMD = QueryOpacity_EmAb_Muon( D ) &
                        .AND. ( D >= IMD_MinD .AND. D <= IMD_MaxD )

  END FUNCTION QueryOpacity_IMD


  LOGICAL FUNCTION QueryOpacity( D )
#if defined(THORNADO_OMP_OL)
    !$OMP DECLARE TARGET
#elif defined(THORNADO_OACC)
    !$ACC ROUTINE SEQ
#endif

    REAL(DP), INTENT(in) :: D

    QueryOpacity &
        = ( D >= Op_MinD .AND. D <= Op_MaxD ) &
            .AND. (      QueryOpacity_EmAb     ( D ) &
                    .OR. QueryOpacity_EmAb_Muon( D ) &
                    .OR. QueryOpacity_Iso      ( D ) &
                    .OR. QueryOpacity_NNS      ( D ) &
                    .OR. QueryOpacity_NES      ( D ) &
                    .OR. QueryOpacity_Pair     ( D ) &
                    .OR. QueryOpacity_NuPair   ( D ) &
                    .OR. QueryOpacity_Brem     ( D ) &
                    .OR. QueryOpacity_NMS      ( D ) &
                    .OR. QueryOpacity_LFE      ( D ) &
                    .OR. QueryOpacity_LFC      ( D ) &
                    .OR. QueryOpacity_IMD      ( D ) )

  END FUNCTION QueryOpacity


END MODULE OpacityModule_TABLE
