! Author: Kevin Ingles
! File: mvah_mod.f90
!
! @breif Module for implementation details of modified viscous aniso hydro (AANI)

module bjorken_mvah
  use, intrinsic :: iso_fortran_env, only : dp => real64, int32
  use bjorken_simulation_parameters, only : SimulationParameters
  implicit none

  public :: MVAHEvolution
  public :: MVAHTransportCoeffs

  integer, parameter :: NP = 3

  ! @brief Contains the transport coefficients for the evolution equations of the 
  !        dissipative stress in the modified viscous anisotropic hydro formulation
  type :: MVAHTransportCoeffs
    public
    real(dp) :: tau_shear = 0.0_dp
    real(dp) :: tau_bulk = 0.0_dp
    real(dp) :: zetaBar_zT = 0.0_dp
    real(dp) :: zetaBar_zL = 0.0_dp
  end type MVAHTransportCoeffs

  interface MVAHTransportCoeffs
    !
    ! Constructors for MVAHTransportCoeffs
    module function construct_default() result(obj)
      type(MVAHTransportCoeffs) :: obj
    end function construct_default
  end interface MVAHTransportCoeffs

  ! ....oooO0Oooo.....oooO0Oooo.....oooO0Oooo.....oooO0Oooo.....oooO0Oooo.....oooO0Oooo.....oooO0Oooo.....oooO0Oooo.....

  ! @breif The main workhorse of calculating the evolution of a gas undergoing expansion
  !        using the modified viscous anisotropic hydro formulation
  type :: MVAHEvolution
    private
    ! The initial temperature for the simulation
    real(dp) :: T0

  contains
    ! @brief Setup and run the numerical evolution
    ! @param file_path Path to output simulation output
    ! @param params Instance of SimulationParameters class, stores initialization info
    procedure :: run_hydro_simulation => mvah_run_hydro_simulation_impl

    ! @brief Caluculate energy density for Maxwell-Boltzmann distribution
    ! @param temp Temperature of gas
    ! @param mass Mass of the particles in the gas
    ! @returns Energy density
    procedure :: equilibrium_energy_density => mvah_equilibrium_energy_density_impl

    ! @brief Invert equlibrium energy density to find the corresponding temperature
    ! @param e The energy density
    ! @param mass Mass of the particles in the gas
    ! @returns Temerature
    procedure :: invert_energy_density => mvah_invert_energy_density_impl

    ! @brief Performs a single RH4 update step
    ! @param X_current The current parameters for the anisotropic distribution function
    ! @param t Current evaluation time
    ! @param dt Time step size
    ! @paran tc The transport coefficients
    ! @param params Instance of SimulationParameters class
    ! @returns Array of updated primitives
    procedure :: rk4_update => mvah_rk4_update_impl

    ! @brief Calculates transport coefficients for current time step
    ! @param temp Temperautre
    ! @param pt Transverse pressure
    ! @param pl Longitudinal pressure
    ! @param X Anistropic distribution function parameters
    ! @param params Instance of SimulationParamets
    ! @returns Instance of MVAHTransportCoeffs
    procedure :: calculate_transport_coeffs => mvah_calculate_transport_coeffs_impl

    ! @brief Computes Jacobian needs for converting from consertive quantities to 
    !        primitives quanities
    ! @param mass Mass of the particles in the gas
    ! @param X Anisotropic distribution function parameters
    ! @returns The Jacobian matrix for cons to prim conversion
    procedure :: compute_jacobian => mvah_compute_jacobian_impl

    ! @brief Compute moments of the anisotropic distribution function
    ! @param np An integer
    ! @param r An integer
    ! @param q An integer
    ! @param s An integer
    ! @param mass Mass of the particles in the gas
    ! @param X Anisotrpoic distribution function parameters
    ! returns Moment of the anisotropic distribution function
    procedure :: integral_J => mvah_integral_J_impl

    ! @breif Evolution equation for energy density
    ! @param e Energy density
    ! @param pl Longitudinal presure
    ! @param pt Transverse pressure
    ! @returns Incremental change in energy density
    procedure :: dedt => mvah_dedt_impl
    
    ! @breif Evolution equation for longitudinal pressure
    ! @param e Energy density
    ! @param pl Longitudinal presure
    ! @param pt Transverse pressure
    ! @param tc Transport coefficients
    ! @returns Incremental change in longitudinal pressure
    procedure :: dpldt => mvah_dpldt_impl
    
    ! @breif Evolution equation for transverse pressure
    ! @param e Energy density
    ! @param pl Longitudinal presure
    ! @param pt Transverse pressure
    ! @param tc Transport coefficients
    ! @returns Incremental change in transvers pressure
    procedure :: dptdt => mvah_dptdt_impl
  end type MVAHEvolution

  interface MVAHEvolution
    !
    ! Constructor interfaces
    !
    module function constructor_default() result(obj)
      type(MVAHEvolution) :: obj
    end function constructor_default
  end interface MVAHEvolution

  interface
    !
    ! Interface for type bound subroutines
    !
    module subroutine mvah_run_hydro_simulation_impl(this, file_path, params)
      class(MVAHEvolution), intent(inout)    :: this
      character(len=*), intent(in)           :: file_path
      type(SimulationParameters), intent(in) :: params
    end subroutine mvah_run_hydro_simulation_impl

    module subroutine mvah_compute_jacobian_impl(this, mass, X, mat)
      class(MVAHEvolution), intent(inout)      :: this
      real(dp), intent(in)                     :: mass
      real(dp), dimension(NP), intent(in)      :: X
      real(dp), dimension(NP, NP), intent(out) :: mat
    end subroutine mvah_compute_jacobian_impl
  end interface

  interface 
    !
    ! Interface for type bound functions
    !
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
      class(MVAHEvolution), intent(inout)   :: this
      real(dp), dimension(NP)               :: X_next
      real(dp), dimension(NP), intent(in)   :: X_current
      real(dp), intent(in)                  :: t
      real(dp), intent(in)                  :: dt
      type(MVAHTransportCoeffs), intent(in) :: tc
      type(SimulatioNParameters) intent(in) :: params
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
      real(dp), intent(in)                :: pl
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
  end interface
end module
