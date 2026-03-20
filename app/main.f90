module example
  use, intrinsic :: iso_fortran_env, only : dp => real64
  implicit none
contains
  pure function test_fun(x) result(y)
    real(dp) :: y
    real(dp), intent(in) :: x
    y = 2.0_dp * x 
  end function

  pure function gaussian(x) result(y)
    real(dp) :: y
    real(dp), intent(in) :: x
    y = exp(-x ** 2)
  end function
end module example

program main
  use, intrinsic :: iso_fortran_env, only : dp => real64
  use bjorken_simulation_parameters, only : SimulationParameters
  use bjorken_simulation_parameters, only : SIM_BOLTZ
  use bjorken_gaus_quad, only : gaus_quad_1arg
  use bjorken_gaus_quad, only : integrand_1arg
  use example
  implicit none

  type(SimulationParameters) :: params
  real(dp) :: y, z
  real(dp) :: x
  real(dp) :: pi
  procedure(integrand_1arg), pointer :: f_ptr

  print *, 'Hello, World!'

  pi = 4.0_dp * atan(1.0_dp)

  params = SimulationParameters()
  f_ptr => test_fun
  y = gaus_quad_1arg(integrand=f_ptr, low_=0.0_dp, high_=3.0_dp, tolerance=1.0e-12_dp, max_depth=2)
  print *, y

  f_ptr => gaussian
  z = gaus_quad_1arg(integrand=f_ptr, low_=0.0_dp, high_=huge(100.0_dp), tolerance=1.0e-6_dp, max_depth=2)
  print *, z, sqrt(pi) / 2.0_dp

  x = gaus_quad_1arg(integrand=f_ptr, low_=-huge(100.0_dp), high_=huge(100.0_dp), tolerance=1.0e-6_dp, max_depth=2)
  print *, x, sqrt(pi)
  
  print *, -huge(10.0_dp)
end program main
