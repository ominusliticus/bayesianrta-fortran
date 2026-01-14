! Author: Kevin Ingles
! File: mvah_mod.f90
!
! @breif Module for implementation details of modified viscous aniso hydro (AANI)

module bjorken_mvah_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64, int32
  implicit none

  public :: MVAHEvolution
  type :: MVAHEvolution
    private
    ! TODO: Do we really need to do keep all these around?
    real(dp) :: e_1, e_2, e_3, e_4
    real(dp) :: pt_1, pt_2, pt_3, pt_4
    real(dp) :: pl_1, pl_2, pl_3, pl_4
    real(dp) :: p_1, p_2, p_3, p_4
    real(dp) :: X_1, X_2, X_3, X_4
    real(dp) :: dX_1, dX_2, dX_3, dX_4
    real(dp) :: psi_1, psi_2, psi_3, psi_4
    real(dp) :: qt_1, qt_2, qt_3, qt_4
  end type MVAHEvolution
end module
