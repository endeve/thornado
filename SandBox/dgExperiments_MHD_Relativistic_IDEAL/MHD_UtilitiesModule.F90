MODULE MHD_UtilitiesModule

  USE KindModule, ONLY: &
    DP, &
    Half
  USE GeometryFieldsModule, ONLY: &
    nGF
  USE MagnetofluidFieldsModule, ONLY: &
    nCM
  USE MHD_UtilitiesModule_Relativistic

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ComputePrimitive_MHD
  PUBLIC :: ComputeConserved_MHD
  PUBLIC :: ComputeDiagnostic_MHD
  PUBLIC :: ComputeFromConserved_MHD
  PUBLIC :: ComputeTimeStep_MHD
  PUBLIC :: ComputeMagneticDivergence_MHD
  PUBLIC :: Eigenvalues_MHD
  PUBLIC :: Flux_X1_MHD
  PUBLIC :: Flux_X2_MHD
  PUBLIC :: Flux_X3_MHD
  PUBLIC :: NumericalFlux_MHD_X1
  PUBLIC :: NumericalFlux_MHD_X2
  PUBLIC :: NumericalFlux_MHD_X3

  INTERFACE ComputePrimitive_MHD
    MODULE PROCEDURE ComputePrimitive_Scalar
    MODULE PROCEDURE ComputePrimitive_Vector
  END INTERFACE ComputePrimitive_MHD

  INTERFACE ComputeConserved_MHD
    MODULE PROCEDURE ComputeConserved_Scalar
    MODULE PROCEDURE ComputeConserved_Vector
  END INTERFACE ComputeConserved_MHD

  INTERFACE ComputeDiagnostic_MHD
    MODULE PROCEDURE ComputeDiagnostic_Scalar
    MODULE PROCEDURE ComputeDiagnostic_Vector
  END INTERFACE ComputeDiagnostic_MHD


CONTAINS


  SUBROUTINE ComputePrimitive_Scalar &
    ( CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi,            &
      PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi,            &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
      EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    REAL(DP), INTENT(inout)  :: &
      CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi
    REAL(DP), INTENT(out) :: &
      PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi
    REAL(DP), INTENT(in)  :: &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33, &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3

    CALL ComputePrimitive_MHD_Relativistic &
           ( CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
             CM_B1, CM_B2, CM_B3, CM_Chi,            &
             PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
             PM_B1, PM_B2, PM_B3, PM_Chi,            &
             GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
             GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
             EvolveOnlyMagnetic )

  END SUBROUTINE ComputePrimitive_Scalar


  SUBROUTINE ComputePrimitive_Vector &
    ( CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi,            &
      PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi,            &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
      EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    REAL(DP), INTENT(inout)  :: &
      CM_D(:), CM_S1(:), CM_S2(:), CM_S3(:), CM_E(:), CM_Ne(:), &
      CM_B1(:), CM_B2(:), CM_B3(:), CM_Chi(:)
    REAL(DP), INTENT(out) :: &
      PM_D(:), PM_V1(:), PM_V2(:), PM_V3(:), PM_E(:), PM_Ne(:), &
      PM_B1(:), PM_B2(:), PM_B3(:), PM_Chi(:)
    REAL(DP), INTENT(in)  :: &
      GF_Gm_dd_11(:), GF_Gm_dd_22(:), GF_Gm_dd_33(:), &
      GF_Alpha(:), GF_Beta_1(:), GF_Beta_2(:), GF_Beta_3(:)

    CALL ComputePrimitive_MHD_Relativistic &
           ( CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
             CM_B1, CM_B2, CM_B3, CM_Chi,            &
             PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
             PM_B1, PM_B2, PM_B3, PM_Chi,            &
             GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
             GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
             EvolveOnlyMagnetic )

  END SUBROUTINE ComputePrimitive_Vector


  SUBROUTINE ComputeConserved_Scalar &
    ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi,            &
      CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi,            &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
      AM_P, EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    REAL(DP), INTENT(in)  :: &
      PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi
    REAL(DP), INTENT(out) :: &
      CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi
    REAL(DP), INTENT(in)  :: &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33, &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: AM_P

    CALL ComputeConserved_MHD_Relativistic &
           ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
             PM_B1, PM_B2, PM_B3, PM_Chi,            &
             CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
             CM_B1, CM_B2, CM_B3, CM_Chi,            &
             GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
             GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
             AM_P, EvolveOnlyMagnetic )

  END SUBROUTINE ComputeConserved_Scalar


  SUBROUTINE ComputeConserved_Vector &
    ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi,            &
      CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi,            &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
      AM_P, EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    REAL(DP), INTENT(in)  :: &
      PM_D(:), PM_V1(:), PM_V2(:), PM_V3(:), PM_E(:), PM_Ne(:), &
      PM_B1(:), PM_B2(:), PM_B3(:), PM_Chi(:)
    REAL(DP), INTENT(out) :: &
      CM_D(:), CM_S1(:), CM_S2(:), CM_S3(:), CM_E(:), CM_Ne(:), &
      CM_B1(:), CM_B2(:), CM_B3(:), CM_Chi(:)
    REAL(DP), INTENT(in)  :: &
      GF_Gm_dd_11(:), GF_Gm_dd_22(:), GF_Gm_dd_33(:), &
      GF_Alpha(:), GF_Beta_1(:), GF_Beta_2(:), GF_Beta_3(:)

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: AM_P(:)

    CALL ComputeConserved_MHD_Relativistic &
           ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
             PM_B1, PM_B2, PM_B3, PM_Chi,            &
             CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
             CM_B1, CM_B2, CM_B3, CM_Chi,            &
             GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
             GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
             AM_P, EvolveOnlyMagnetic )

  END SUBROUTINE ComputeConserved_Vector


  SUBROUTINE ComputeDiagnostic_Scalar &
    ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi,            &
      CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi,            &
      DM_HS1, DM_HS2, DM_HS3,                 &
      DM_EMS1, DM_EMS2, DM_EMS3,              &
      DM_HE, DM_EME,                          &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
      AM_P, EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    REAL(DP), INTENT(in)  :: &
      PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi
    REAL(DP), INTENT(in) :: &
      CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi
    REAL(DP), INTENT(out) :: &
      DM_HS1, DM_HS2, DM_HS3, &
      DM_EMS1, DM_EMS2, DM_EMS3, &
      DM_HE, DM_EME
    REAL(DP), INTENT(in)  :: &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33, &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: AM_P

    CALL ComputeDiagnostic_MHD_Relativistic &
           ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
             PM_B1, PM_B2, PM_B3, PM_Chi,            &
             CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
             CM_B1, CM_B2, CM_B3, CM_Chi,            &
             DM_HS1, DM_HS2, DM_HS3,                 &
             DM_EMS1, DM_EMS2, DM_EMS3,              &
             DM_HE, DM_EME,                          &
             GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
             GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
             AM_P, EvolveOnlyMagnetic )

  END SUBROUTINE ComputeDiagnostic_Scalar


  SUBROUTINE ComputeDiagnostic_Vector &
    ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
      PM_B1, PM_B2, PM_B3, PM_Chi,            &
      CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
      CM_B1, CM_B2, CM_B3, CM_Chi,            &
      DM_HS1, DM_HS2, DM_HS3,                 &
      DM_EMS1, DM_EMS2, DM_EMS3,              &
      DM_HE, DM_EME,                          &
      GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
      GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
      AM_P, EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    REAL(DP), INTENT(in)  :: &
      PM_D(:), PM_V1(:), PM_V2(:), PM_V3(:), PM_E(:), PM_Ne(:), &
      PM_B1(:), PM_B2(:), PM_B3(:), PM_Chi(:)
    REAL(DP), INTENT(in) :: &
      CM_D(:), CM_S1(:), CM_S2(:), CM_S3(:), CM_E(:), CM_Ne(:), &
      CM_B1(:), CM_B2(:), CM_B3(:), CM_Chi(:)
    REAL(DP), INTENT(out) :: &
      DM_HS1(:), DM_HS2(:), DM_HS3(:), &
      DM_EMS1(:), DM_EMS2(:), DM_EMS3(:), &
      DM_HE(:), DM_EME(:)
    REAL(DP), INTENT(in)  :: &
      GF_Gm_dd_11(:), GF_Gm_dd_22(:), GF_Gm_dd_33(:), &
      GF_Alpha(:), GF_Beta_1(:), GF_Beta_2(:), GF_Beta_3(:)

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: AM_P(:)

    CALL ComputeDiagnostic_MHD_Relativistic &
           ( PM_D, PM_V1, PM_V2, PM_V3, PM_E, PM_Ne, &
             PM_B1, PM_B2, PM_B3, PM_Chi,            &
             CM_D, CM_S1, CM_S2, CM_S3, CM_E, CM_Ne, &
             CM_B1, CM_B2, CM_B3, CM_Chi,            &
             DM_HS1, DM_HS2, DM_HS3,                 &
             DM_EMS1, DM_EMS2, DM_EMS3,              &
             DM_HE, DM_EME,                          &
             GF_Gm_dd_11, GF_Gm_dd_22, GF_Gm_dd_33,  &
             GF_Alpha, GF_Beta_1, GF_Beta_2, GF_Beta_3, &
             AM_P, EvolveOnlyMagnetic )

  END SUBROUTINE ComputeDiagnostic_Vector


  SUBROUTINE ComputeFromConserved_MHD &
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, U, P, A, D, &
      EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    INTEGER,  INTENT(in)    :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)    :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(inout) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:), &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(out)   :: &
      P(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:), &
      A(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)

    CALL ComputeFromConserved_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, G, U, P, A, D, &
             EvolveOnlyMagnetic )

  END SUBROUTINE ComputeFromConserved_MHD


  SUBROUTINE ComputeTimeStep_MHD &
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, U, CML, TimeStep, &
      UseDivergenceCleaning, CleaningSpeed, DampingTimeScaleFactor, EvolveOnlyMagnetic )

    LOGICAL, INTENT(in) :: EvolveOnlyMagnetic

    LOGICAL,  INTENT(in)  :: &
      UseDivergenceCleaning
    REAL(DP), INTENT(in) :: &
      CleaningSpeed, &
      DampingTimeScaleFactor
    INTEGER,  INTENT(in)    :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)    :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(inout) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in)  :: &
      CML
    REAL(DP), INTENT(out) :: &
      TimeStep

    CALL ComputeTimeStep_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, G, U, CML, TimeStep, &
             UseDivergenceCleaning, CleaningSpeed, DampingTimeScaleFactor, EvolveOnlyMagnetic )

  END SUBROUTINE ComputeTimeStep_MHD


  SUBROUTINE ComputeMagneticDivergence_MHD &
    ( iX_B0, iX_E0, iX_B1, iX_E1, G, U, D )

    INTEGER,  INTENT(in) :: &
      iX_B0(3), iX_E0(3), iX_B1(3), iX_E1(3)
    REAL(DP), INTENT(in)  :: &
      G(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(in) :: &
      U(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)
    REAL(DP), INTENT(inout) :: &
      D(1:,iX_B1(1):,iX_B1(2):,iX_B1(3):,1:)

    CALL ComputeMagneticDivergence_MHD_Relativistic &
           ( iX_B0, iX_E0, iX_B1, iX_E1, G, U, D )

  END SUBROUTINE ComputeMagneticDivergence_MHD


  FUNCTION Eigenvalues_MHD &
    ( Vi, Cs, Gmii, Shifti, D, V1, V2, V3, E, Ne, &
      B1, B2, B3, Chi, &
      Gm11, Gm22, Gm33, &
      Lapse, Shift_X1, Shift_X2, Shift_X3, &
      UseDivergenceCleaning, CleaningSpeed )

    LOGICAL,  INTENT(in) :: UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed
    REAL(DP), INTENT(in) :: Vi, Cs, Gmii, Shifti

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: D, V1, V2, V3, E, Ne, &
                            B1, B2, B3, Chi, &
                            Gm11, Gm22, Gm33, Lapse, & 
                            Shift_X1, Shift_X2, Shift_X3

    REAL(DP) :: Eigenvalues_MHD(4)

    Eigenvalues_MHD = Eigenvalues_MHD_Relativistic &
                          ( Vi, Cs, Gmii, Shifti, D, V1, V2, V3, E, Ne, &
                            B1, B2, B3, Chi, &
                            Gm11, Gm22, Gm33, &
                            Lapse, Shift_X1, Shift_X2, Shift_X3, &
                            UseDivergenceCleaning, CleaningSpeed )

    RETURN
  END FUNCTION Eigenvalues_MHD


  FUNCTION Flux_X1_MHD &
    ( D, V1, V2, V3, E, Ne, B1, B2, B3, Chi, P, Gm11, Gm22, Gm33, Lapse, & 
      Shift_X1, Shift_X2, Shift_X3, &
      UseDivergenceCleaning, CleaningSpeed )

    ! --- Shift is the first contravariant component of the shift-vector ---

    REAL(DP)             :: Flux_X1_MHD(nCM)

    LOGICAL,  INTENT(in) :: UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed
    REAL(DP), INTENT(in) :: D, V1, V2, V3, E, Ne, &
                            B1, B2, B3, Chi, P
    REAL(DP), INTENT(in) :: Gm11, Gm22, Gm33

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: Lapse, Shift_X1, Shift_X2, Shift_X3

    Flux_X1_MHD = Flux_X1_MHD_Relativistic &
                      ( D, V1, V2, V3, E, Ne, B1, B2, B3, Chi, P, Gm11, Gm22, Gm33, &
                        Lapse, Shift_X1, Shift_X2, Shift_X3, UseDivergenceCleaning, &
                        CleaningSpeed )

    RETURN
  END FUNCTION Flux_X1_MHD


  FUNCTION Flux_X2_MHD &
    ( D, V1, V2, V3, E, Ne, B1, B2, B3, Chi, P, Gm11, Gm22, Gm33, Lapse, & 
      Shift_X1, Shift_X2, Shift_X3, &
      UseDivergenceCleaning, CleaningSpeed )

    ! --- Shift is the first contravariant component of the shift-vector ---

    REAL(DP)             :: Flux_X2_MHD(nCM)

    LOGICAL,  INTENT(in) :: UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed
    REAL(DP), INTENT(in) :: D, V1, V2, V3, E, Ne, &
                            B1, B2, B3, Chi, P
    REAL(DP), INTENT(in) :: Gm11, Gm22, Gm33

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: Lapse, Shift_X1, Shift_X2, Shift_X3

    Flux_X2_MHD = Flux_X2_MHD_Relativistic &
                      ( D, V1, V2, V3, E, Ne, B1, B2, B3, Chi, P, Gm11, Gm22, Gm33, &
                        Lapse, Shift_X1, Shift_X2, Shift_X3, UseDivergenceCleaning, &
                        CleaningSpeed )

    RETURN
  END FUNCTION Flux_X2_MHD


  FUNCTION Flux_X3_MHD &
    ( D, V1, V2, V3, E, Ne, B1, B2, B3, Chi, P, Gm11, Gm22, Gm33, Lapse, & 
      Shift_X1, Shift_X2, Shift_X3, &
      UseDivergenceCleaning, CleaningSpeed )

    ! --- Shift is the first contravariant component of the shift-vector ---

    REAL(DP)             :: Flux_X3_MHD(nCM)

    LOGICAL,  INTENT(in) :: UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed
    REAL(DP), INTENT(in) :: D, V1, V2, V3, E, Ne, &
                            B1, B2, B3, Chi, P
    REAL(DP), INTENT(in) :: Gm11, Gm22, Gm33

    ! --- Only needed for relativistic code ---
    REAL(DP), INTENT(in) :: Lapse, Shift_X1, Shift_X2, Shift_X3

    Flux_X3_MHD = Flux_X3_MHD_Relativistic &
                      ( D, V1, V2, V3, E, Ne, B1, B2, B3, Chi, P, Gm11, Gm22, Gm33, &
                        Lapse, Shift_X1, Shift_X2, Shift_X3, UseDivergenceCleaning, &
                        CleaningSpeed )

    RETURN
  END FUNCTION Flux_X3_MHD


  FUNCTION NumericalFlux_MHD_X1 &
    ( uL, uR, fL, fR, aP, aM, CFL, &
      g, EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    REAL(DP), INTENT(in) :: uL(nCM), uR(nCM), fL(nCM), fR(nCM), &
                            aP(nCM), aM(nCM), CFL, g(7)
    LOGICAL,  INTENT(in) :: EvolveOnlyMagnetic, UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed

    REAL(DP) :: NumericalFlux_MHD_X1(nCM)

#if defined(HYDRO_RIEMANN_SOLVER_GFORCE)

    NumericalFlux_MHD_X1 &
      = NumericalFlux_MHD_GFORCE_X1 &
          ( uL, uR, fL, fR, aP, aM, CFL, g, &
            EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

#else

    NumericalFlux_MHD_X1 &
      = NumericalFlux_MHD_HLL &
          ( uL, uR, fL, fR, aP / g(4), aM / g(4) )

#endif

    RETURN
  END FUNCTION NumericalFlux_MHD_X1


  FUNCTION NumericalFlux_MHD_X2 &
    ( uL, uR, fL, fR, aP, aM, CFL, &
      g, EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    REAL(DP), INTENT(in) :: uL(nCM), uR(nCM), fL(nCM), fR(nCM), &
                            aP(nCM), aM(nCM), CFL, g(7)
    LOGICAL,  INTENT(in) :: EvolveOnlyMagnetic, UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed

    REAL(DP) :: NumericalFlux_MHD_X2(nCM)

#if defined(HYDRO_RIEMANN_SOLVER_GFORCE)

    NumericalFlux_MHD_X2 &
      = NumericalFlux_MHD_GFORCE_X2 &
          ( uL, uR, fL, fR, aP, aM, CFL, g, &
            EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

#else

    NumericalFlux_MHD_X2 &
      = NumericalFlux_MHD_HLL &
          ( uL, uR, fL, fR, aP / g(4), aM / g(4) )

#endif

    RETURN
  END FUNCTION NumericalFlux_MHD_X2


  FUNCTION NumericalFlux_MHD_X3 &
    ( uL, uR, fL, fR, aP, aM, CFL, &
      g, EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    REAL(DP), INTENT(in) :: uL(nCM), uR(nCM), fL(nCM), fR(nCM), &
                            aP(nCM), aM(nCM), CFL, g(7)
    LOGICAL,  INTENT(in) :: EvolveOnlyMagnetic, UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed

    REAL(DP) :: NumericalFlux_MHD_X3(nCM)

#if defined(HYDRO_RIEMANN_SOLVER_GFORCE)

    NumericalFlux_MHD_X3 &
      = NumericalFlux_MHD_GFORCE_X3 &
          ( uL, uR, fL, fR, aP, aM, CFL, g, &
            EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

#else

    NumericalFlux_MHD_X3 &
      = NumericalFlux_MHD_HLL &
          ( uL, uR, fL, fR, aP / g(4), aM / g(4) )

#endif

    RETURN
  END FUNCTION NumericalFlux_MHD_X3


  FUNCTION NumericalFlux_MHD_HLL( uL, uR, fL, fR, aP, aM )

    REAL(DP), INTENT(in) :: uL(nCM), uR(nCM), fL(nCM), fR(nCM), aP(nCM), aM(nCM)

    REAL(DP) :: NumericalFlux_MHD_HLL(nCM)

    NumericalFlux_MHD_HLL = NumericalFlux_HLL_MHD_Relativistic &
                                ( uL, uR, fL, fR, aP, aM )

    RETURN
  END FUNCTION NumericalFlux_MHD_HLL


  FUNCTION NumericalFlux_MHD_GFORCE_X1 &
             ( uL, uR, fL, fR, aP, aM, CFL, g, &
               EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    REAL(DP), INTENT(in) :: uL(nCM), uR(nCM), fL(nCM), fR(nCM), &
                            aP(nCM), aM(nCM), CFL, g(7)
    LOGICAL,  INTENT(in) :: EvolveOnlyMagnetic, UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed

    REAL(DP) :: NumericalFlux_MHD_GFORCE_X1(nCM)

    NumericalFlux_MHD_GFORCE_X1 = NumericalFlux_X1_GFORCE_MHD_Relativistic &
                                ( uL, uR, fL, fR, aP, aM, CFL, g, &
                                  EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    RETURN
  END FUNCTION NumericalFlux_MHD_GFORCE_X1


  FUNCTION NumericalFlux_MHD_GFORCE_X2 &
             ( uL, uR, fL, fR, aP, aM, CFL, g, &
               EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    REAL(DP), INTENT(in) :: uL(nCM), uR(nCM), fL(nCM), fR(nCM), &
                            aP(nCM), aM(nCM), CFL, g(7)
    LOGICAL,  INTENT(in) :: EvolveOnlyMagnetic, UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed

    REAL(DP) :: NumericalFlux_MHD_GFORCE_X2(nCM)

    NumericalFlux_MHD_GFORCE_X2 = NumericalFlux_X2_GFORCE_MHD_Relativistic &
                                ( uL, uR, fL, fR, aP, aM, CFL, g, &
                                  EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    RETURN
  END FUNCTION NumericalFlux_MHD_GFORCE_X2


  FUNCTION NumericalFlux_MHD_GFORCE_X3 &
             ( uL, uR, fL, fR, aP, aM, CFL, g, &
               EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    REAL(DP), INTENT(in) :: uL(nCM), uR(nCM), fL(nCM), fR(nCM), &
                            aP(nCM), aM(nCM), CFL, g(7)
    LOGICAL,  INTENT(in) :: EvolveOnlyMagnetic, UseDivergenceCleaning
    REAL(DP), INTENT(in) :: CleaningSpeed

    REAL(DP) :: NumericalFlux_MHD_GFORCE_X3(nCM)

    NumericalFlux_MHD_GFORCE_X3 = NumericalFlux_X3_GFORCE_MHD_Relativistic &
                                ( uL, uR, fL, fR, aP, aM, CFL, g, &
                                  EvolveOnlyMagnetic, UseDivergenceCleaning, CleaningSpeed )

    RETURN
  END FUNCTION NumericalFlux_MHD_GFORCE_X3


END MODULE MHD_UtilitiesModule
