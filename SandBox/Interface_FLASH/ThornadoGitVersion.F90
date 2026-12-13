! External (non-module) printer for Thornado git metadata under
! THORNADO_FLASH_INTERFACE. Isolating the THORNADO_GIT_* macro references in a
! zero-dependency leaf object ensures git commit/hash changes never alter
! programheadermodule.mod or trigger cascading rebuilds across Thornado.
SUBROUTINE PrintThornadoGitVersion()

  IMPLICIT NONE

#if defined( THORNADO_GIT_HASH )

  WRITE(*,*)

  WRITE(*,'(2x,A,A)') &
    'INFO: thornado git hash:   ', THORNADO_GIT_HASH
  WRITE(*,'(2x,A,A)') &
    'INFO: thornado git date:   ', THORNADO_GIT_DATE
  WRITE(*,'(2x,A,A)') &
    'INFO: thornado git branch: ', THORNADO_GIT_BRANCH
  WRITE(*,'(2x,A,A)') &
    'INFO: thornado git url:    ', THORNADO_GIT_URL

#endif

END SUBROUTINE PrintThornadoGitVersion
