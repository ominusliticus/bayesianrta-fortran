! Author: Kevin Ingles
! File quad_mod.f90
!
! @brief Module for gaussian quadrature

module bjorken_gaus_quad
  use, intrinsic :: iso_fortran_env, only: dp => real64, int32
  implicit none

  integer, parameter, public :: ORDER = 24

  real(dp), parameter, dimension(24) :: x_48 = [ &
      0.0323801709628694, 0.0970046992094627, 0.1612223560688917, 0.2247637903946891, 0.2873624873554556, & 
      0.3487558862921608, 0.4086864819907167, 0.4669029047509584, 0.5231609747222330, 0.5772247260839727, &
      0.6288673967765136, 0.6778723796326639, 0.7240341309238146, 0.7671590325157404, 0.8070662040294426, &
      0.8435882616243935, 0.8765720202742479, 0.9058791367155696, 0.9313866907065543, 0.9529877031604309, &
      0.9705915925462473, 0.9841245837228269, 0.9935301722663508, 0.9987710072524261 ]

  real(dp), parameter, dimension(24) :: w_48 = [ &
      0.0647376968126839, 0.0644661644359501, 0.0639242385846482, 0.0631141922862540, 0.0620394231598927, & 
      0.0607044391658939, 0.0591148396983956, 0.0572772921004032, 0.0551995036999842, 0.0528901894851937, & 
      0.0503590355538545, 0.0476166584924905, 0.0446745608566943, 0.0415450829434647, 0.0382413510658307, & 
      0.0347772225647704, 0.0311672278327981, 0.0274265097083569, 0.0235707608393244, 0.0196161604573555, &
      0.0155793157229438, 0.0114772345792345, 0.0073275539012763, 0.0031533460523058 ]


  ! This interface will provide the interface needed overload the integrand function.
  ! It will have to be submoduled every time I want to integrate a new function
  abstract interface
    pure module function integrand_1arg(x) result(ans)
      real(dp), intent(in) :: x
      real(dp) :: ans
    end function

    ! One can use nested function declarations to integrate over a single variable
    ! module pure function integrand_2arg(x, y) result(ans)
    !   real(dp), intent(in) :: x, y
    !   real(dp), intent(in) :: ans
    ! end function

    ! module pure function integrand_3arg(x, y, z) result(ans)
    !   real(dp), intent(in) :: x, y, z
    !   real(dp), intent(in) :: ans
    ! end function

  end interface

  interface
    ! @brief This function integrates any function of one argument of double precision. inf = huge(10.0_dp)
    ! 
    pure recursive module function gaus_quad_1arg(integrand, low_, high_, tolerance, max_depth) result(ans)
      real(dp) :: ans
      procedure(integrand_1arg), pointer :: integrand
      real(dp), intent(in) :: low_, high_
      real(dp), intent(in) :: tolerance
      integer, intent(in) :: max_depth
    end function

    pure module function gaus_quad_1arg_aux(integrand, low, high, improper) result(ans)
      real(dp) :: ans
      procedure(integrand_1arg), pointer :: integrand
      real(dp), intent(in) :: low, high
      logical, intent(in) :: improper
    end function
  end interface
end module bjorken_gaus_quad
