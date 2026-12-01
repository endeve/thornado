MODULE OpacityModule

  USE KindModule, ONLY: &
    DP
  USE OpacityModule_IDEAL, ONLY: &
    InitializeOpacities_IDEAL, &
    FinalizeOpacities_IDEAL, &
    ComputeEmissivity_IDEAL, &
    ComputeAbsorptionOpacity_IDEAL, &
    ComputeScatteringOpacity_ES_IDEAL
  USE OpacityModule_TABLE, ONLY: &
    InitializeOpacities_TABLE, &
    FinalizeOpacities_TABLE, &
    ComputeAbsorptionOpacity_TABLE, &
    ComputeScatteringOpacity_ES_TABLE, &
    ComputeScatteringOpacity_NES_TABLE

  IMPLICIT NONE
  PRIVATE

  CHARACTER(5) :: &
    Opacity

  ! ---
  ! --- Interfaces for Various Opacity Functions and Subroutines ---
  ! ---

  INTERFACE
    SUBROUTINE ComputeOpacity_A( E, D, T, Y, X1, X2, X3, Opacity )
      USE KindModule, ONLY: DP
      REAL(DP), DIMENSION(:),   INTENT(in)  :: E, D, T, Y, X1, X2, X3
      REAL(DP), DIMENSION(:,:), INTENT(out) :: Opacity
    END SUBROUTINE ComputeOpacity_A
  END INTERFACE

  INTERFACE
    SUBROUTINE ComputeOpacity_B( E, T, Eta, R0_In, R0_Out )
      USE KindModule, ONLY: DP
      REAL(DP), DIMENSION(:),     INTENT(in)  :: E, T, Eta
      REAL(DP), DIMENSION(:,:,:), INTENT(out) :: R0_In, R0_Out
    END SUBROUTINE ComputeOpacity_B
  END INTERFACE

  ! ---
  ! --- Declaration of Opacity Functions and Subroutines ---
  ! ---

  PROCEDURE (ComputeOpacity_A), POINTER, PUBLIC :: &
    ComputeEmissivity            => NULL(), &
    ComputeAbsorptionOpacity     => NULL(), &
    ComputeScatteringOpacity_ES  => NULL() ! --- Elastic Scattering
  PROCEDURE (ComputeOpacity_B), POINTER, PUBLIC :: &
    ComputeScatteringOpacity_NES => NULL() ! --- Neutrino Electron Scattering

  PUBLIC :: InitializeOpacities
  PUBLIC :: FinalizeOpacities

CONTAINS


  SUBROUTINE InitializeOpacities &
               ( Opacity_Option, OpacityTableName_Option )

    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: Opacity_Option
    CHARACTER(LEN=*), INTENT(in), OPTIONAL :: OpacityTableName_Option

    IF( PRESENT( Opacity_Option ) )THEN
      Opacity = TRIM( Opacity_Option )
    ELSE
      Opacity = 'IDEAL'
    END IF

    WRITE(*,*)
    WRITE(*,'(A5,A11,A)') &
      '', 'Opacities: ', TRIM( Opacity )
    WRITE(*,'(A5,A11)') &
      '', '---------- '

    SELECT CASE ( TRIM( Opacity ) )
      CASE( 'IDEAL' )

        CALL InitializeOpacities_IDEAL

        ComputeEmissivity &
          => ComputeEmissivity_IDEAL
        ComputeAbsorptionOpacity &
          => ComputeAbsorptionOpacity_IDEAL
        ComputeScatteringOpacity_ES &
          => ComputeScatteringOpacity_ES_IDEAL

      CASE( 'TABLE' )

        CALL InitializeOpacities_TABLE &
               ( Verbose_Option = .TRUE. )

        ComputeAbsorptionOpacity &
          => ComputeAbsorptionOpacity_TABLE
        ComputeScatteringOpacity_ES &
          => ComputeScatteringOpacity_ES_TABLE
        ComputeScatteringOpacity_NES &
          => ComputeScatteringOpacity_NES_TABLE

      CASE DEFAULT

        WRITE(*,*)
        WRITE(*,'(A4,A17,A5)') &
          '', 'Invalid Opacity: ', TRIM( Opacity )
        BLOCK
          USE mpi, ONLY: MPI_COMM_WORLD,MPI_ABORT
          INTEGER :: AbortStatus
          CALL MPI_ABORT(MPI_COMM_WORLD,-1,AbortStatus)
        END BLOCK

    END SELECT

  END SUBROUTINE InitializeOpacities


  SUBROUTINE FinalizeOpacities

    SELECT CASE ( TRIM( Opacity ) )
      CASE( 'IDEAL' )

        CALL FinalizeOpacities_IDEAL

        NULLIFY &
          ( ComputeEmissivity, &
            ComputeAbsorptionOpacity, &
            ComputeScatteringOpacity_ES )

      CASE( 'TABLE' )

        CALL FinalizeOpacities_TABLE

        NULLIFY &
          ( ComputeAbsorptionOpacity, &
            ComputeScatteringOpacity_ES, &
            ComputeScatteringOpacity_NES )

    END SELECT

  END SUBROUTINE FinalizeOpacities


END MODULE OpacityModule
