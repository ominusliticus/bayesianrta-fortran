! @breif Implementation file for MVAH

submodule (bjorken_mvah) bjorken_mvah_impl
  use bjorken_simulation_parameters, only : SimulationParameters
  use bjorken_util
  implicit none
  
  real(dp), parameter pi = acos(-1.0_dp)

contains
  module function constructor_default() result(obj)
    type(MVAHEvolution) :: obj
    obj%T0 = 0.0_dp
  end function constructor_default

  module subroutine mvah_run_hydro_simulation_impl(this, file_path, params)
    class(MVAHEvolution), intent(inout)    :: this
    character(len=*), intent(in)           :: file_path
    type(SimulationParameters), intent(in) :: params
    ! Start implementation
    real(dp) :: tau_0 = params%tau_0
    real(dp) :: dt = params%step_size
    real(dp) :: mass = params%mass

    ! For file writintg
    integer :: e_file      ! Integer storing ptr to file
    integer :: shear_file  ! Integer storing ptr to file
    integer :: bullk_file  ! Integer storing ptr to file

    ! Open files for writing
    e_file = 

  end subroutine mvah_run_hydro_simulation_impl

  module subroutine mvah_compute_jacobian_impl(this, mass, X, mat)
    class(MVAHEvolution), intent(inout)        :: this
    real(dp), dimension(NP, NP)                :: jac
    real(dp), intent(in)                       :: mass
    real(dp), dimension(NP), intent(in)        :: X
    real(dp), dimension(NP, NP), intent(out) :: mat
  end subroutine mvah_compute_jacobian_impl

  module function mvah_equilibrium_energy_density_impl(this, temp, mass) result(e)
    class(MVAHEvolution), intent(inout) :: this
    real(dp)                            :: e
    real(dp), intent(in)                :: temp
    real(dp), intent(in)                :: mass
  end function mvah_equilibrium_energy_density_impl

  module function mvah_invert_energy_density_impl(this, e, mass) result(temp)
    class(MVAHEvolution), intent(inout) :: this
    real(dp)                            :: temp
    real(dp), intent(in)                :: e
    real(dp), intent(in)                :: mass
  end function mvah_invert_energy_density_impl(this, e, mass) 

  module function mvah_rk4_update_impl(this, X_current, t, dt, tc, params) result(X_next)
    class(MVAHEvolution), intent(inout)      :: this
    real(dp), dimension(NP)                  :: X_next
    real(dp), dimension(NP), intent(in)      :: X_current
    real(dp), intent(in)                     :: t
    real(dp), intent(in)                     :: dt
    type(MVAHTransportCoeffs), intent(inout) :: tc
    type(SimulatioNParameters) intent(in)    :: params
    ! Start implementation
    real(dp)                    :: mass = params%mass
    real(dp)                    :: temp
    real(dp), dimension(4)      :: rs = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp] ! Offset for time integration
    real(dp), dimension(4)      :: ws = [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp] ! Coefficients when accumulating results

    real(dp) :: e, pt, pl, p
    real(dp) :: X(NP), psi(NP)
    real(dp) :: qt(NP) = [0.0_dp, 0.0_dp, 0.0_dp]
    real(dp) :: dX(NP) = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]

    X = X_current
    do i = 1, 4, 1
      X = X_current + rs(i) * qt
      e = this%integral_J(2, 0, 0, 0, mass, X_1) / X_1(0)
      pt = this%integral_J(2, 0, 1, 0, mass, X_1) / X_1(0)
      pl = this%integral_J(2, 2, 0, 0, mass, X_1) / X_1(0)
      temp = this&invert_energy_density(e_1, mass)
      p = this%equilibrium_energy_density(temp, mass)
      ! Calculate transport coefficients
      tc = this%calculate_transport_coeffs(temp, pt, pl, X, params)
      psi = [this%dedt(e, pl, t + rs(i) * dt), &
             this%dptdt(p, pt, pl, t + rs(i) * dt, tc), &
             this%dpldt(p, pt, pl, t + rs(i) * dt, tc)]
      ! Calculate Jacobian matris for cons to prims conversion
      call this%compute_jacobian(mass, X, mat)
      qt = dt * matmul(mat, psi)
      ! Update actaully step size
      dX = dX + ws(i) * qt / 6.0
    end do

    X_next = X_current + dX
  end function mvah_rk4_update_impl

  module function mvah_calculate_transport_coeffs_impl(this, temp, pt, pl, X, params) result(tc)
    class(MVAHEvolution), intent(inout)   :: this
    type(MVAHTransportCoeffs)             :: tc
    real(dp), intent(in)                  :: temp
    real(dp), intent(in)                  :: pt
    real(dp), intent(in)                  :: pl
    real(dp), dimension(NP), intent(in)   :: X
    type(SimulatioNParameters) intent(in) :: params
  end function mvah_calculate_transport_coeffs_impl

  module function mvah_integral_J_impl(this, n, r, q, s, mass, X) result(moment)
    class(MVAHEvolution), intent(inout) :: this
    integer, intent(in)                 :: n
    integer, intent(in)                 :: r
    integer, intent(in)                 :: q
    integer, intent(in)                 :: s
    real(dp), intent(in)                :: mass
    real(dp), dimension(NP), intent(in) :: X
  end function mvah_integral_J_impl

  module function mvah_dedt_impl(this, e, pl, t) result(de)
    class(MVAHEvolution), intent(inout) :: this
    real(dp)                            :: de
    real(dp), intent(in)                :: e
    real(dp), intent(in)                :: pt
    real(dp), intent(in)                :: t
  end function mvah_dedt_impl

  module function mvah_dpldt_impl(this, p, pt, pl, t, tc) result(de)
    class(MVAHEvolution), intent(inout)   :: this
    real(dp)                              :: de
    real(dp), intent(in)                  :: p
    real(dp), intent(in)                  :: pt
    real(dp), intent(in)                  :: pl
    real(dp), intent(in)                  :: t
    type(MVAHTransportCoeffs), intent(in) :: tc
  end function mvah_dpldt_impl

  module function mvah_dptdt_impl(this, p, pt, pl, t, tc) result(de)
    class(MVAHEvolution), intent(inout)   :: this
    real(dp)                              :: de
    real(dp), intent(in)                  :: p
    real(dp), intent(in)                  :: pt
    real(dp), intent(in)                  :: pl
    real(dp), intent(in)                  :: t
    type(MVAHTransportCoeffs), intent(in) :: tc
  end function mvah_dptdt_impl
end submodule bjorken_mvah_impl
