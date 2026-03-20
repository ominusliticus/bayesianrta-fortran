! Author: Kevin Ingles
! File eq_pressure.f90
!
! @brief Module for calculate pressure from equilbirium distribution functions

module bjorken_util
  use, intrinsic :: iso_fortran_env, only: dp => real64, int32
  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp)

contains
  ! @brief Calculate cylindrical Bessel function of first kind, J, for complex input
  ! @param alpha Order of the Bessel function
  ! @param z Argument of the Bessel function
  elemental function bessel_jn_cmplx(alpha, z) result(jalpha)
    use bjorken_gaus_quad

    real(dp), intent(in)    :: alpha
    complex(dp), intent(in) :: z
    complex(dp)             :: jalpha
    ! Start implementation

    procedure(integrand_1arg), pointer = f_ptr

    ! Nested functions for Bessel function evaluation
    contains
    pure function integrand_1(tau) result(y)
      complex(dp), intent(in) :: tau
      complex(dp)             :: y
      y = cos(alpha * tau - x * sin(tau)) / pi
    end function integrand

    pure function integrand_2(tau) result(y)
      complex(dp), intent(in) :: tau
      complex(dp)             :: y
      y = sin(alpha * pi) * exp(-z * sinh(tau) - alpha * tau) / pi
    end function integrand
    
    f_ptr = integrand_1
    jalpha = gaus_quad_1arg(integrand=f_ptr, low_=0.0_dp, high_=pi, tolerance=1.0e-4_dp, max_depth=2)

    f_ptr = integrand_2
    jalpha = jalpha + gaus_quad_1arg(integrand=f_ptr, low_=0.0_dp, high_=huge(pi), tolerance=1.0e-4_dp, max_depth=2)
  end function bessel_jn_cmplx
  
  ! @breif Calculate cylindrical Bessel functions of the second kind, I, for complex input
  ! @param alpha Order of Bessel function
  ! @param z Real parameter of 
  elemental function bessel_in_cmplx(alpha, z) result(kn) 
    real(dp), intent(in)    :: alpha
    complex(dp), intent(in) :: z
    complex(dp)             :: kalpha
    ! Start implementation
    complex(dp) :: jay
    complex(dp) :: new_z

    jay = cmplx(0.0_dp, 1.0_dp)
    new_z = jay * z
    kn = jay ** (-n) * bessel_jn(n, new_z)
  end function bessel_kn

  function thermal_pressure(temp, mass) result(pres)
    real(dp), intent(in) :: temp
    real(dp), intent(in) :: mass
    real(dp)             :: pres
    ! Start implementation
    real(dp) :: z = mass / temp
    if (z == 0.0_dp) then
      pres = temp ** 4.0_dp / pi ** 2.0
    else 
      pres = temp ** 4.0_dp * bessel_kn(2, z) / (2.0_dp * pi ** 2.0)
    end if 
  end function thermal_pressure

  function create_output_file(file_path, file_prefix, mass, file_sufix) result(file)
    character(len=*), intent(in) :: file_path
    character(len=*), intent(in) :: file_prefix
    character(len=*), intent(in) :: file_sufix
    real(dp), intent(in)         :: mass
    integer                      :: file
    ! Start implementation
    character(len=64) :: filename
    interger          :: return_code

    write (filename, '(A,A,A,F0.3,A)') file_path, "/", "mvah_e_m=", mass, "GeV.dat"
    open(newunit=e_file, file=filename, status='new', action='write', iostat=return_code)
    if (return_code /= 0) then
      write (*, '(A,A)') "Failed to open file", filename
      stop -3
    end if 
    file = return_code
  end function create_output_file
end module bjorken_util
