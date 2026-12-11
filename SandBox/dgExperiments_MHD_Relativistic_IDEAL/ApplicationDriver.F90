PROGRAM ApplicationDriver

  USE KindModule, ONLY: &
    DP, &
    Zero, &
    Half, &
    One, &
    Two, &
    Three, &
    Four, &
    Pi, &
    TwoPi, &
    SqrtTiny
  USE ProgramInitializationModule, ONLY: &
    InitializeProgram_Basic, &
    FinalizeProgram_Basic
  USE ReferenceElementModuleX, ONLY: &
    InitializeReferenceElementX, &
    FinalizeReferenceElementX
  USE ReferenceElementModuleX_Lagrange, ONLY: &
    InitializeReferenceElementX_Lagrange, &
    FinalizeReferenceElementX_Lagrange
  USE EquationOfStateModule, ONLY: &
    InitializeEquationOfState, &
    FinalizeEquationOfState
  USE ProgramHeaderModule, ONLY: &
    iX_B0, &
    iX_B1, &
    iX_E0, &
    iX_E1, &
    nDimsX, &
    nDOFX
  USE GeometryComputationModule, ONLY: &
    ComputeGeometryX
  USE InitializationModule, ONLY: &
    InitializeFields_Relativistic_MHD
  USE MHD_SlopeLimiterModule_Relativistic_IDEAL, ONLY: &
    InitializeSlopeLimiter_MHD_Relativistic_IDEAL, &
    FinalizeSlopeLimiter_MHD_Relativistic_IDEAL, &
    ApplySlopeLimiter_MHD_Relativistic_IDEAL
  USE MHD_PositivityLimiterModule_Relativistic_IDEAL, ONLY: &
    InitializePositivityLimiter_MHD_Relativistic_IDEAL, &
    FinalizePositivityLimiter_MHD_Relativistic_IDEAL, &
    ApplyPositivityLimiter_MHD_Relativistic_IDEAL
  USE MHD_UtilitiesModule_Relativistic, ONLY: &
    ComputeFromConserved_MHD_Relativistic, &
    ComputeTimeStep_MHD_Relativistic, &
    ComputeMagneticDivergence_MHD_Relativistic
  USE InputOutputModuleHDF, ONLY: &
    WriteFieldsHDF, &
    ReadFieldsHDF
  USE MagnetofluidFieldsModule, ONLY: &
    uCM, &
    uPM, &
    uAM, &
    uDM
  USE GeometryFieldsModule, ONLY: &
    uGF
  USE MHD_BoundaryConditionsModule, ONLY: &
    ApplyBoundaryConditions_MHD, &
    oBC, &
    iBC
  USE MHD_DiscretizationModule_Relativistic, ONLY: &
    ComputeIncrement_MHD_DG_Explicit
  USE UnitsModule, ONLY: &
    UnitsDisplay
  USE MHD_TallyModule_Relativistic, ONLY: &
    InitializeTally_MHD_Relativistic, &
    FinalizeTally_MHD_Relativistic, &
    ComputeTally_MHD_Relativistic
  USE TimeSteppingModule_SSPRK, ONLY: &
    InitializeMagnetofluid_SSPRK, &
    FinalizeMagnetofluid_SSPRK, &
    UpdateMagnetofluid_SSPRK
  USE UnitsModule, ONLY: &
    Centimeter, &
    Millisecond, &
    UnitsDisplay, &
    Gauss
  USE MHD_PerturbationModule, ONLY: &
    InitializeRandPerturbations, &
    ApplyRandPerturbations, &
    FinalizeRandPerturbations
  USE TimersModule_MHD, ONLY: &
    TimeIt_MHD, &
    InitializeTimers_MHD, &
    FinalizeTimers_MHD, &
    TimersStart_MHD, &
    TimersStop_MHD, &
    Timer_MHD_InputOutput, &
    Timer_MHD_Initialize, &
    Timer_MHD_Finalize
  USE GeometryFieldsModule, ONLY: &
    iGF_SqrtGm
  USE MagnetofluidFieldsModule, ONLY: &
    iCM_D ,  &
    iCM_S1,  &
    iCM_S2,  &
    iCM_S3,  &
    iCM_E ,  &
    iCM_B1,  &
    iCM_B2,  &
    iCM_B3,  &
    iDM_IC_D , &
    iDM_IC_S1, &
    iDM_IC_S2, &
    iDM_IC_S3, &
    iDM_IC_E,  &
    iDM_IC_HS1, &
    iDM_IC_HS2, &
    iDM_IC_HS3, &
    iDM_IC_HE,  &
    iDM_HS1, &
    iDM_HS2, &
    iDM_HS3, &
    iDM_HE

  IMPLICIT NONE

  INCLUDE 'mpif.h'

  CHARACTER(32) :: ProgramName
  CHARACTER(32) :: AdvectionProfile
  CHARACTER(32) :: RiemannProblemName
  CHARACTER(32) :: CoordinateSystem
  LOGICAL       :: SmoothProfile, ConstantDensity
  LOGICAL       :: wrt
  LOGICAL       :: UseSlopeLimiter
  LOGICAL       :: UsePositivityLimiter
  REAL(DP)      :: Min_1, Min_2, Min_3
  LOGICAL       :: UseCharacteristicLimiting
  LOGICAL       :: UseTroubledCellIndicator
  LOGICAL       :: SuppressTally
  CHARACTER(4)  :: SlopeLimiterMethod
  LOGICAL       :: UseConservativeCorrection
  REAL(DP)      :: SlopeTolerance
  INTEGER       :: iCycle, iCycleD, iCycleW
  INTEGER       :: nX(3), bcX(3), swX(3), nNodes
  INTEGER       :: iX1, iX2, iX3, iNX
  INTEGER       :: nStagesSSPRK
  INTEGER       :: RestartFileNumber
  REAL(DP)      :: xL(3), xR(3), Gamma
  REAL(DP)      :: t, dt, t_end, dt_wrt, t_wrt, CFL
  REAL(DP)      :: BetaTVD, BetaTVB
  REAL(DP)      :: LimiterThresholdParameter
  REAL(DP)      :: ZoomX(3)
  REAL(DP)      :: Timer_Evolution

  LOGICAL  :: UseCustomGeometry = .FALSE.
  LOGICAL  :: WriteGF = .TRUE., WriteMF = .TRUE.
  LOGICAL  :: WriteGhost = .FALSE.
  LOGICAL  :: ActivateUnits = .FALSE.
  LOGICAL  :: UseMHD = .TRUE.
  LOGICAL  :: EvolveOnlyMagnetic = .FALSE.
  LOGICAL  :: UseDivergenceCleaning = .FALSE.
  LOGICAL  :: UsePowellSource = .FALSE.
  LOGICAL  :: UseFluxDecoupling = .FALSE.
  LOGICAL  :: ApplyRandomPerturbations = .FALSE.

  REAL(DP) :: CleaningSpeed    = 1.0_DP
  REAL(DP) :: DampingTimeScaleFactor = 0.0_DP
  REAL(DP) :: Angle = 0.0_DP

  REAL(DP) :: MMBlastWaveB0  = 0.5_DP
  REAL(DP) :: MMBlastWavePhi = 0.0_DP

  REAL(DP) :: OTScaleFactor = 100.0_DP

  REAL(DP) :: SDInitialField = 0.00d+00 * Gauss

  CHARACTER(256) :: SDICFileName = ''

  REAL(DP) :: Rand_Amplitude = Zero

  SuppressTally = .FALSE.

  TimeIt_MHD = .TRUE.
  CALL InitializeTimers_MHD
  CALL TimersStart_MHD( Timer_MHD_Initialize )
  ProgramName = 'ShearingDisk'
  AdvectionProfile = 'HydroSineWaveX1'
  RiemannProblemName = 'HydroIsolatedContact'

  swX               = [ 0, 0, 0 ]
  RestartFileNumber = -1
  t                 = 0.0_DP
  ZoomX             = 1.0_DP

  SELECT CASE ( TRIM( ProgramName ) )

    CASE( 'Advection1D' )

      SELECT CASE ( TRIM( AdvectionProfile ) )

        CASE( 'HydroSineWaveX1' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'HydroSineWaveX1'

          Gamma = 4.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 0, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 128, 1, 1 ]
          swX = [ 1, 0, 0 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

        CASE( 'MagneticSineWaveX1' )

          EvolveOnlyMagnetic = .TRUE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'MagneticSineWaveX1'

          Gamma = 5.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 0, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 128, 1, 1 ]
          swX = [ 1, 0, 0 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

        CASE( 'CPAlfvenX1' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'CPAlfvenX1'

          UsePowellSource = .FALSE.

          Gamma = 4.0_DP / 3.0_DP
          t_end = 16.449592691810107_DP
          bcX = [ 1, 0, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 128, 1, 1 ]
          swX = [ 1, 0, 0 ]
          xL  = [ 0.0_DP,   0.0_DP, 0.0_DP ]
          xR  = [ Two * Pi, 1.0_DP, 1.0_DP ]

        CASE DEFAULT

          WRITE(*,*)
          WRITE(*,'(A21,A)') 'Invalid AdvectionProfile: ', AdvectionProfile
          WRITE(*,'(A)')     'Valid choices:'
          WRITE(*,'(A)')     '  HydroSineWaveX1'
          WRITE(*,'(A)')     '  MagneticSineWaveX1'
          WRITE(*,'(A)')     '  CPAlfvenX1'
          WRITE(*,'(A)')     'Stopping...'
          STOP

      END SELECT

    CASE( 'Advection2D' )

      SELECT CASE( TRIM( AdvectionProfile ) )

        CASE( 'HydroSineWaveX2' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'HydroSineWaveX2'

          Gamma = 5.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 1, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 2, 128, 1 ]
          swX = [ 1, 1, 0 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

        CASE( 'HydroSineWaveX1X2' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'HydroSineWaveX1X2'

          Gamma = 5.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 1, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 128, 128, 1 ]
          swX = [ 1, 1, 0 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP / SQRT( Two ), 1.0_DP / SQRT( Two ), 1.0_DP ]

        CASE( 'MagneticSineWaveX2' )

          EvolveOnlyMagnetic = .TRUE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'MagneticSineWaveX2'

          Gamma = 5.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 1, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 2, 128, 1 ]
          swX = [ 1, 1, 0 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

        CASE( 'MagneticSineWaveX1X2' )

          EvolveOnlyMagnetic = .TRUE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'MagneticSineWaveX1X2'


          Gamma = 5.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 1, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 128, 128, 1 ]
          swX = [ 1, 1, 0 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP / SQRT( Two ), 1.0_DP / SQRT( Two ), 1.0_DP ]

        CASE( 'CPAlfvenX2' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'CPAlfvenX2'

          Gamma = 4.0_DP / 3.0_DP
          t_end = 16.449592691810107_DP
          bcX = [ 1, 1, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 2, 128, 1 ]
          swX = [ 1, 1, 0 ]
          xL  = [ 0.0_DP,   0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP, Two * Pi, 1.0_DP ]

        CASE( 'CPAlfvenOblique' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          DampingTimeScaleFactor = One

          Angle = ATAN(TwoPi)

          AdvectionProfile = 'CPAlfvenOblique'

          Gamma = 4.0_DP / 3.0_DP
          t_end = 16.449592691810107_DP / TwoPi
          bcX = [ 1, 1, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [    128,                  128,                  1 ]
          swX = [    1,                  1,                  0 ]
          xL  = [ Zero,               Zero,               -One ]
          xR  = [ One / COS( Angle ), One / SIN( Angle ),  One ]

        CASE( 'LoopAdvection' )

          EvolveOnlyMagnetic = .TRUE.
          UseDivergenceCleaning = .FALSE.
          DampingTimeScaleFactor = 0.0_DP

          UsePowellSource = .FALSE.

          AdvectionProfile = 'LoopAdvection'

          Gamma = 5.0_DP / 3.0_DP
          t_end = 2.0_DP
          bcX = [ 1, 1, 0 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 128, 128, 1 ]
          swX = [ 1, 1, 0 ]
          xL  = [ -0.5_DP, -0.5_DP, 0.0_DP ]
          xR  = [  0.5_DP,  0.5_DP, 1.0_DP ]

        CASE DEFAULT

          WRITE(*,*)
          WRITE(*,'(A21,A)') 'Invalid AdvectionProfile: ', AdvectionProfile
          WRITE(*,'(A)')     'Valid choices:'
          WRITE(*,'(A)')     '  HydroSineWaveX2'
          WRITE(*,'(A)')     '  HydroSineWaveX1X2'
          WRITE(*,'(A)')     '  MagneticSineWaveX1X2'
          WRITE(*,'(A)')     '  CPAlfvenX2'
          WRITE(*,'(A)')     '  CPAlfvenOblique'
          WRITE(*,'(A)')     '  LoopAdvection'
          WRITE(*,'(A)')     'Stopping...'
          STOP

      END SELECT

    CASE( 'Advection3D' )

      SELECT CASE ( TRIM( AdvectionProfile ) )

        CASE( 'HydroSineWaveX3' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'HydroSineWaveX3'

          Gamma = 5.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 1, 1 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 2, 2, 128 ]
          swX = [ 1, 1, 1 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

        CASE( 'MagneticSineWaveX3' )

          EvolveOnlyMagnetic = .TRUE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'MagneticSineWaveX3'

          Gamma = 5.0_DP / 3.0_DP
          t_end = 10.0_DP
          bcX = [ 1, 1, 1 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 2, 2, 128 ]
          swX = [ 1, 1, 1 ]
          xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
          xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

        CASE( 'CPAlfvenX3' )

          EvolveOnlyMagnetic = .FALSE.
          UseDivergenceCleaning = .FALSE.

          AdvectionProfile = 'CPAlfvenX3'

          Gamma = 4.0_DP / 3.0_DP
          t_end = 16.449592691810107_DP
          bcX = [ 1, 1, 1 ]

          CoordinateSystem = 'CARTESIAN'

          nX  = [ 2, 2, 8 ]
          swX = [ 1, 1, 1 ]
          xL  = [ 0.0_DP,   0.0_DP, 0.0_DP ]
          xR  = [ Two * Pi, Two * Pi, Two * Pi ]

        CASE DEFAULT

          WRITE(*,*)
          WRITE(*,'(A21,A)') 'Invalid AdvectionProfile: ', AdvectionProfile
          WRITE(*,'(A)')     'Valid choices:'
          WRITE(*,'(A)')     '  HydroSineWaveX3'
          WRITE(*,'(A)')     '  MagneticSineWaveX3'
          WRITE(*,'(A)')     '  CPAlfvenX3'
          WRITE(*,'(A)')     'Stopping...'
          STOP

      END SELECT

    CASE( 'Cleaning1D' )

      EvolveOnlyMagnetic = .TRUE.
      UseDivergenceCleaning = .TRUE.
      DampingTimeScaleFactor = 0.0_DP

      SmoothProfile = .TRUE.

      Gamma = 1.4_DP
      t_end = 10.0_DP
      bcX = [ 1, 0, 0 ]

      CoordinateSystem = 'CARTESIAN'

      nX  = [ 128, 1, 1 ]
      swX = [ 1, 0, 0 ]
      xL  = [ -1.0_DP, 0.0_DP, 0.0_DP ]
      xR  = [  1.0_DP, 1.0_DP, 1.0_DP ]

    CASE( 'Cleaning2D' )

      EvolveOnlyMagnetic = .TRUE.

      UseDivergenceCleaning = .TRUE.
      DampingTimeScaleFactor = 0.0_DP

      ConstantDensity = .TRUE.

      Gamma = 5.0_DP / 3.0_DP
      t_end = 1.0_DP
      bcX = [ 1, 1, 0 ]

      CoordinateSystem = 'CARTESIAN'

      nX  = [ 128, 128, 1 ]
      swX = [ 1, 1, 0 ]
      xL  = [ -0.5_DP, -0.5_DP, 0.0_DP ]
      xR  = [  1.5_DP,  1.5_DP, 1.0_DP ]

    CASE( 'Riemann1D' )

      EvolveOnlyMagnetic = .FALSE.

      UseDivergenceCleaning = .FALSE.
      DampingTimeScaleFactor = 0.0_DP

      UsePowellSource = .FALSE.

      bcX = [ 2, 0, 0 ]

      CoordinateSystem = 'CARTESIAN'

      swX = [ 1, 0, 0 ]
      xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
      xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

      SELECT CASE ( TRIM( RiemannProblemName ) )

        CASE( 'HydroIsolatedContact' )

          Gamma = 4.0_DP / 3.0_DP
          t_end = 2.0e1_DP

          nX  = [ 40, 1, 1 ]

        CASE( 'IsolatedContact' )

          Gamma = 5.0_DP / 3.0_DP
          t_end = One

          nX  = [ 40, 1, 1 ]

        CASE( 'RotationalWave' )

          Gamma = 5.0_DP / 3.0_DP
          t_end = One

          nX  = [ 400, 1, 1 ]

        CASE( 'HydroShockTube1' )

          Gamma = Two
          t_end = 0.4_DP

          nX  = [ 400, 1, 1 ]

        CASE( 'ShockTube1' )

          Gamma = Two
          t_end = 0.4_DP

          nX  = [ 400, 1, 1 ]

        CASE( 'HydroShockTube2' )

          Gamma = 5.0_DP / 3.0_DP
          t_end = 0.55_DP

          nX  = [ 800, 1, 1 ]

        CASE( 'ShockTube2' )

          Gamma = 5.0_DP / 3.0_DP
          t_end = 0.55_DP

          nX  = [ 800, 1, 1 ]

        CASE( 'HydroShockTube3' )

          Gamma = 5.0_DP / 3.0_DP
          t_end = 0.4_DP

          nX = [ 400, 1, 1 ]

        CASE( 'ShockTube3' )

          Gamma = 5.0_DP / 3.0_DP
          t_end = 0.4_DP

          nX  = [ 400, 1, 1 ]

        CASE( 'ShockTube4' )

          Gamma = 5.0_DP / 3.0_DP
          t_end = 0.55_DP

          nX  = [ 800, 1, 1 ]

        CASE( 'HydroMBProblem1' )

          Gamma = 4.0_DP / 3.0_DP
          t_end = 0.4_DP

          nX  = [ 128, 1, 1 ]

        CASE DEFAULT

          WRITE(*,*)
          WRITE(*,'(A21,A)') 'Invalid RiemannProblemName: ', RiemannProblemName
          WRITE(*,'(A)')     'Valid choices:'
          WRITE(*,'(A)')     '  HydroIsolatedContact'
          WRITE(*,'(A)')     '  IsolatedContact'
          WRITE(*,'(A)')     '  RotationalWave'
          WRITE(*,'(A)')     '  HydroShockTube1'
          WRITE(*,'(A)')     '  ShockTube1'
          WRITE(*,'(A)')     '  HydroShockTube2'
          WRITE(*,'(A)')     '  ShockTube2'
          WRITE(*,'(A)')     '  HydroShockTube3'
          WRITE(*,'(A)')     '  ShockTube3'
          WRITE(*,'(A)')     '  ShockTube4'
          WRITE(*,'(A)')     '  HydroMBProblem1'
          WRITE(*,'(A)')     'Stopping...'
          STOP

      END SELECT

    CASE( 'MMBlastWave2D' )

      EvolveOnlyMagnetic = .FALSE.

      UseDivergenceCleaning = .FALSE.
      DampingTimeScaleFactor = 0.0_DP

      MMBlastWaveB0  = 0.5_DP
      MMBlastWavePhi = 0.0_DP

      Gamma = 4.0_DP / 3.0_DP
      t_end = 4.0_DP
      bcX = [ 2, 2, 0 ]

      CoordinateSystem = 'CARTESIAN'

      nX  = [ 200, 200, 1 ]
      swX = [ 1, 1, 0 ]
      xL  = [ -6.0_DP, -6.0_DP, 0.0_DP ]
      xR  = [  6.0_DP,  6.0_DP, 1.0_DP ]

    CASE( 'OrszagTang2D' )

      EvolveOnlyMagnetic = .FALSE.

      UseDivergenceCleaning = .FALSE.
      CleaningSpeed = 1.0_DP
      DampingTimeScaleFactor = 0.0_DP

      OTScaleFactor = 100.0_DP

      Gamma = 5.0_DP / 3.0_DP
      t_end = 50.0_DP
      bcX = [ 1, 1, 0 ]

      CoordinateSystem = 'CARTESIAN'

      nX  = [ 256, 256, 1 ]
      swX = [ 1, 1, 0 ]
      xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
      xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

    CASE( 'MagneticRotor2D' )

      EvolveOnlyMagnetic = .FALSE.

      UseDivergenceCleaning = .FALSE.
      DampingTimeScaleFactor = 5.0_DP

      Gamma = 5.0_DP / 3.0_DP
      t_end = 0.4_DP
      bcX = [ 2, 2, 0 ]

      CoordinateSystem = 'CARTESIAN'

      nX  = [ 128, 128, 1 ]
      swX = [ 1, 1, 0 ]
      xL  = [ 0.0_DP, 0.0_DP, 0.0_DP ]
      xR  = [ 1.0_DP, 1.0_DP, 1.0_DP ]

    CASE( 'ShearingDisk' )

      ActivateUnits = .TRUE.
      WriteGhost    = .FALSE.

      UseCustomGeometry = .TRUE.

      EvolveOnlyMagnetic = .FALSE.
      ApplyRandomPerturbations = .FALSE.
      Rand_Amplitude = 1.0d-4

      SDInitialField = 1.15d+14 * Gauss

      IF( SDInitialField .GT. SqrtTiny )THEN
        UseDivergenceCleaning = .TRUE.
      ELSE
        UseDivergenceCleaning = .FALSE.
      END IF

      CleaningSpeed = 1.00d+00
      DampingTimeScaleFactor = 0.00_DP
      UseFluxDecoupling = .FALSE.
      UsePowellSource = .FALSE.

      SDICFileName = './GR_LR_zerorot.h5'

      Gamma = 4.0_DP / 3.0_DP
      t_end = 1.00d+01 * Millisecond
      bcX = [ 453, 1, 1 ]

      CoordinateSystem = 'CYLINDRICAL'

      nX  = [ 128, 1, 1 ]
      swX = [ 1, 0, 0 ]
      xL  = [ 1.525d6 * Centimeter, -0.25d5 * Centimeter, Zero ]
      xR  = [ 1.575d6 * Centimeter,  0.25d5 * Centimeter, TwoPi]

    CASE( 'MagneticKH' )

      ActivateUnits = .FALSE.

      EvolveOnlyMagnetic = .FALSE.

      UseDivergenceCleaning = .FALSE.
      DampingTimeScaleFactor = Zero
      UsePowellSource = .FALSE.

      Gamma = Four / Three
      t_end = Three
      bcX = [ 1, 1, 0 ]

      CoordinateSystem = 'CARTESIAN'

      nX  = [ 512, 1024, 1 ]
      swX = [ 1, 1, 0 ]
      xL  = [ - Half, - One, Zero ]
      xR  = [   Half,   One, One  ]

    CASE DEFAULT

      WRITE(*,*)
      WRITE(*,'(A21,A)') 'Invalid ProgramName: ', ProgramName
      WRITE(*,'(A)')     'Valid choices:'
      WRITE(*,'(A)')     '  Advection1D'
      WRITE(*,'(A)')     '  Advection2D'
      WRITE(*,'(A)')     '  Advection3D'
      WRITE(*,'(A)')     '  Cleaning1D'
      WRITE(*,'(A)')     '  Cleaning2D'
      WRITE(*,'(A)')     '  Riemann1D'
      WRITE(*,'(A)')     '  MMBlastWave2D'
      WRITE(*,'(A)')     '  OrszagTang2D'
      WRITE(*,'(A)')     '  ShearingDisk'
      WRITE(*,'(A)')     '  MagneticKH'
      WRITE(*,'(A)')     'Stopping...'
      STOP

  END SELECT

  ! --- DG ---

  nNodes = 1
  IF( .NOT. nNodes .LE. 4 ) &
    STOP 'nNodes must be less than or equal to four.'

  ! --- Time Stepping ---

  nStagesSSPRK = 1
  IF( .NOT. nStagesSSPRK .LE. 3 ) &
    STOP 'nStagesSSPRK must be less than or equal to three.'

  CFL = 0.5_DP ! Cockburn & Shu, (2001), JSC, 16, 173

  ! --- Slope Limiter ---

  UseSlopeLimiter           = .FALSE.
  SlopeLimiterMethod        = 'TVD'
  BetaTVD                   = 1.75_DP
  BetaTVB                   = 0.0_DP
  SlopeTolerance            = 1.00d-06
  UseCharacteristicLimiting = .FALSE.
  UseTroubledCellIndicator  = .FALSE.
  LimiterThresholdParameter = 0.03_DP
  UseConservativeCorrection = .FALSE.

  ! --- Positivity Limiter ---

  UsePositivityLimiter = .FALSE.
  Min_1                = 1.0d-13
  Min_2                = 1.0d-13
  Min_3                = 1.0d-13

  ! === End of User Input ===

  CALL InitializeProgram_Basic &
         ( ProgramName_Option &
             = TRIM( ProgramName ), &
           nX_Option &
             = nX, &
           swX_Option &
             = swX, &
           bcX_Option &
             = bcX, &
           xL_Option &
             = xL, &
           xR_Option &
             = xR, &
           ZoomX_Option &
             = ZoomX, &
           nNodes_Option &
             = nNodes, &
           CoordinateSystem_Option &
             = TRIM( CoordinateSystem ), &
           ActivateUnits_Option &
             = ActivateUnits, &
           UseMHD_Option & 
             = UseMHD )

  CALL InitializeReferenceElementX

  CALL InitializeReferenceElementX_Lagrange

  IF( .NOT. UseCustomGeometry )THEN ! Relies on geometry being set in problem initialization.

    CALL ComputeGeometryX &
         ( iX_B0, iX_E0, iX_B1, iX_E1, uGF )

  END IF

  CALL InitializeEquationOfState &
         ( EquationOfState_Option = 'IDEAL', &
           Gamma_IDEAL_Option = Gamma )

  CALL InitializeSlopeLimiter_MHD_Relativistic_IDEAL &
         ( UseSlopeLimiter_Option &
             = UseSlopeLimiter, &
           SlopeLimiterMethod_Option &
             = TRIM( SlopeLimiterMethod ), &
           BetaTVD_Option &
             = BetaTVD, &
           BetaTVB_Option &
             = BetaTVB, &
           SlopeTolerance_Option &
             = SlopeTolerance, &
           UseCharacteristicLimiting_Option &
             = UseCharacteristicLimiting, &
           UseConservativeCorrection_Option &
             = UseConservativeCorrection )

  CALL InitializePositivityLimiter_MHD_Relativistic_IDEAL &
         ( UsePositivityLimiter_Option = UsePositivityLimiter, &
           Verbose_Option = .TRUE., &
           Min_1_Option = Min_1, &
           Min_2_Option = Min_2, &
           Min_3_Option = Min_3 )

  CALL InitializeMagnetofluid_SSPRK &
         ( nStages = nStagesSSPRK, EvolveOnlyMagnetic_Option = EvolveOnlyMagnetic, &
           UseDivergenceCleaning_Option = UseDivergenceCleaning, &
           CleaningSpeed_Option = CleaningSpeed, &
           DampingTimeScaleFactor_Option = DampingTimeScaleFactor, &
           UsePowellSource_Option = UsePowellSource, &
           UseFluxDecoupling_Option = UseFluxDecoupling )

  WRITE(*,*)
  WRITE(*,'(A6,A,ES11.3E3)') '', 'CFL: ', CFL

  uCM = Zero ! Without this, crashes when copying data in TimeStepper
  uDM = Zero ! Without this, crashes in IO
  uAM = Zero
  uPM = Zero

  CALL InitializeFields_Relativistic_MHD &
         ( AdvectionProfile_Option &
             = TRIM( AdvectionProfile ), &
           RiemannProblemName_Option &
             = TRIM( RiemannProblemName ), &
           SmoothProfile_Option &
             = SmoothProfile, &
           ConstantDensity_Option &
             = ConstantDensity, &
           Angle_Option &
             = Angle, &
           MMBlastWaveB0_Option &
             = MMBlastWaveB0, &
           MMBlastWavePhi_Option &
             = MMBlastWavePhi, &
           OTScaleFactor_Option &
             = OTScaleFactor, &
           SDICFileName_Option &
             = SDICFileName, &
           SDInitialField_Option &
             = SDInitialField, &
           EvolveOnlyMagnetic_Option &
             = EvolveOnlyMagnetic )

  IF( ApplyRandomPerturbations )THEN

    CALL InitializeRandPerturbations &
           ( iX_B0, iX_E0, nDOFX, Rand_Amplitude )

  END IF

  IF( RestartFileNumber .LT. 0 )THEN

    DO iX3 = iX_B0(3), iX_E0(3)
    DO iX2 = iX_B0(2), iX_E0(2)
    DO iX1 = 1, swX(1)

      DO iNX = 1, nDOFX

        oBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_D)
        iBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_D)

        oBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S1)
        iBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S1)

        oBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S2)
        iBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S2)

        oBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S3)
        iBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S3)

        oBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_E)
        iBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_E)

        oBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B1)
        iBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B1)

        oBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B2)
        iBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B2)

        oBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B3)
        iBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B3)

      END DO

    END DO
    END DO
    END DO

    CALL ApplyBoundaryConditions_MHD( t, iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

    CALL ApplySlopeLimiter_MHD_Relativistic_IDEAL &
           ( t, iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

    CALL ApplyPositivityLimiter_MHD_Relativistic_IDEAL &
           ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM )

    CALL ComputeFromConserved_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uPM, uAM, uDM, &
             EvolveOnlyMagnetic )

    CALL ComputeMagneticDivergence_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

    CALL WriteFieldsHDF &
           ( t, WriteGF_Option = WriteGF, WriteMF_Option = WriteMF, WriteGhost_Option = WriteGhost )

  ELSE

    CALL ReadFieldsHDF &
           ( RestartFileNumber, t, &
             ReadMF_Option = .TRUE., ReadGF_Option = .TRUE. )

  END IF

  IF( ApplyRandomPerturbations )THEN

    DO iX3 = iX_B1(3), iX_E1(3)
    DO iX2 = iX_B1(2), iX_E1(2)
    DO iX1 = 1, swX(1)

      DO iNX = 1, nDOFX

        oBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_D)
        iBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_D)

        oBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S1)
        iBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S1)

        oBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S2)
        iBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S2)

        oBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S3)
        iBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S3)

        oBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_E)
        iBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_E)

        oBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B1)
        iBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B1)

        oBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B2)
        iBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B2)

        oBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B3)
        iBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B3)

      END DO

    END DO
    END DO
    END DO

    CALL ApplyBoundaryConditions_MHD( t, iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

    CALL ApplyRandPerturbations( iX_B0, iX_E0, iX_B1, iX_E1, nDOFX, &
                                 uGF, uCM, EvolveOnlyMagnetic )

  END IF

  iCycleD = 10
  dt_wrt = 1.0e-2 * ( t_end - t ); iCycleW = -1

  IF( dt_wrt .GT. Zero .AND. iCycleW .GT. 0 ) &
    STOP 'dt_wrt and iCycleW cannot both be present'

  WRITE(*,*)
  WRITE(*,'(A2,A)') '', 'Begin evolution'
  WRITE(*,'(A2,A)') '', '---------------'

  t_wrt = t + dt_wrt
  wrt = .FALSE.

  CALL InitializeTally_MHD_Relativistic &
         ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, &
           SuppressTally_Option = SuppressTally )

  CALL ComputeTally_MHD_Relativistic &
       ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, Time = t, &
         SetInitialValues_Option = .TRUE., Verbose_Option = .FALSE. )

  CALL TimersStop_MHD( Timer_MHD_Initialize )

  iCycle = 0
  Timer_Evolution = MPI_WTIME()
  DO WHILE( t .LT. t_end )

    iCycle = iCycle + 1

    CALL ComputeTimeStep_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, &
             uGF, uCM, &
             CFL / ( nDimsX * ( Two * DBLE( nNodes ) - One ) ), &
             dt, UseDivergenceCleaning, CleaningSpeed, DampingTimeScaleFactor, EvolveOnlyMagnetic )

    IF( t + dt .LT. t_end )THEN

      t = t + dt

    ELSE

      dt = t_end - t
      t  = t_end

    END IF

    IF( MOD( iCycle, iCycleD ) .EQ. 0 )THEN

      WRITE(*,'(8x,A8,I8.8,A5,ES13.6E3,1x,A,A6,ES13.6E3,1x,A)') &
        'Cycle: ', iCycle, ' t = ', t / UnitsDisplay % TimeUnit, &
        TRIM( UnitsDisplay % TimeLabel ), &
        ' dt = ', dt /  UnitsDisplay % TimeUnit, &
        TRIM( UnitsDisplay % TimeLabel )

    END IF

    CALL UpdateMagnetoFluid_SSPRK &
           ( t, dt, CFL / ( nDimsX * ( Two * DBLE( nNodes ) - One ) ), &
             uGF, uCM, uDM, ComputeIncrement_MHD_DG_Explicit )

    IF( iCycleW .GT. 0 )THEN

      IF( MOD( iCycle, iCycleW ) .EQ. 0 ) &
        wrt = .TRUE.

    ELSE

      IF( t + dt .GT. t_wrt )THEN

        t_wrt = t_wrt + dt_wrt
        wrt = .TRUE.

      END IF

    END IF

    IF( wrt )THEN

      CALL TimersStart_MHD( Timer_MHD_InputOutput )

      CALL ComputeFromConserved_MHD_Relativistic &
             ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uPM, uAM, uDM, EvolveOnlyMagnetic )

    DO iX3 = iX_B1(3), iX_E1(3)
    DO iX2 = iX_B1(2), iX_E1(2)
    DO iX1 = 1, swX(1)

      DO iNX = 1, nDOFX

        oBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_D)
        iBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_D)

        oBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S1)
        iBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S1)

        oBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S2)
        iBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S2)

        oBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S3)
        iBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S3)

        oBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_E)
        iBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_E)

        oBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B1)
        iBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B1)

        oBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B2)
        iBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B2)

        oBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B3)
        iBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B3)

      END DO

    END DO
    END DO
    END DO

      CALL ApplyBoundaryConditions_MHD( t, iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

      CALL ComputeFromConserved_MHD_Relativistic &
             ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uPM, uAM, uDM, EvolveOnlyMagnetic )

      CALL ComputeMagneticDivergence_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

      CALL WriteFieldsHDF &
             ( t, WriteGF_Option = WriteGF, WriteMF_Option = WriteMF, WriteGhost_Option = WriteGhost )

      CALL ComputeTally_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, Time = t, &
             Verbose_Option = .FALSE. )

      wrt = .FALSE.

      CALL TimersStop_MHD( Timer_MHD_InputOutput )

    END IF

  END DO

  Timer_Evolution = MPI_WTIME() - Timer_Evolution
  WRITE(*,*)
  WRITE(*,'(A,I8.8,A,ES10.3E3,A)') &
    'Finished ', iCycle, ' cycles in ', Timer_Evolution, ' s'
  WRITE(*,*)

  CALL TimersStart_MHD( Timer_MHD_Finalize )

  CALL ComputeFromConserved_MHD_Relativistic &
         ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uPM, uAM, uDM, EvolveOnlyMagnetic )

    DO iX3 = iX_B1(3), iX_E1(3)
    DO iX2 = iX_B1(2), iX_E1(2)
    DO iX1 = 1, swX(1)

      DO iNX = 1, nDOFX

        oBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_D)
        iBC(iNX,iX1,iX2,iX3,iCM_D ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_D) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_D)

        oBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S1)
        iBC(iNX,iX1,iX2,iX3,iCM_S1) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S1) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S1)

        oBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S2)
        iBC(iNX,iX1,iX2,iX3,iCM_S2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S2) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S2)

        oBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_S3)
        iBC(iNX,iX1,iX2,iX3,iCM_S3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_S3) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_S3)

        oBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iDM_IC_E)
        iBC(iNX,iX1,iX2,iX3,iCM_E ) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_E) &
                                         - uDM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iDM_IC_E)

        oBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B1)
        iBC(iNX,iX1,iX2,iX3,iCM_B1) = uGF(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iGF_SqrtGm) &
                                         * uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B1)

        oBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B2)
        iBC(iNX,iX1,iX2,iX3,iCM_B2) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B2)

        oBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_E0(1)-(iX1-1),iX2,iX3,iCM_B3)
        iBC(iNX,iX1,iX2,iX3,iCM_B3) = uCM(iNX,iX_B0(1)+(iX1-1),iX2,iX3,iCM_B3)

      END DO

    END DO
    END DO
    END DO

  CALL ApplyBoundaryConditions_MHD( t, iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

  CALL ComputeFromConserved_MHD_Relativistic &
         ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uPM, uAM, uDM, EvolveOnlyMagnetic )

  CALL ComputeMagneticDivergence_MHD_Relativistic &
         ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, uDM )

  CALL WriteFieldsHDF &
         ( t, WriteGF_Option = WriteGF, WriteMF_Option = WriteMF, WriteGhost_Option = WriteGhost )

  CALL ComputeTally_MHD_Relativistic &
         ( iX_B0, iX_E0, iX_B1, iX_E1, uGF, uCM, Time = t )

  CALL FinalizeTally_MHD_Relativistic

  IF( ApplyRandomPerturbations )THEN

    CALL FinalizeRandPerturbations

  END IF

  CALL FinalizeMagnetofluid_SSPRK

  CALL FinalizePositivityLimiter_MHD_Relativistic_IDEAL

  CALL FinalizeEquationOfState

  CALL FinalizeSlopeLimiter_MHD_Relativistic_IDEAL

  CALL FinalizeReferenceElementX_Lagrange

  CALL FinalizeReferenceElementX

  CALL FinalizeProgram_Basic( UseMHD_Option = UseMHD )

  CALL TimersStop_MHD( Timer_MHD_Finalize )

  CALL FinalizeTimers_MHD

  WRITE(*,*)
  WRITE(*,'(2x,A)') 'git info'
  WRITE(*,'(2x,A)') '--------'
  WRITE(*,*)
  WRITE(*,'(2x,A)') 'git branch:'
  CALL EXECUTE_COMMAND_LINE( 'git branch' )
  WRITE(*,*)
  WRITE(*,'(2x,A)') 'git describe --tags:'
  CALL EXECUTE_COMMAND_LINE( 'git describe --tags' )
  WRITE(*,*)
  WRITE(*,'(2x,A)') 'git rev-parse HEAD:'
  CALL EXECUTE_COMMAND_LINE( 'git rev-parse HEAD' )
  WRITE(*,*)
  WRITE(*,'(2x,A)') 'date:'
  CALL EXECUTE_COMMAND_LINE( 'date' )
  WRITE(*,*)


END PROGRAM ApplicationDriver
