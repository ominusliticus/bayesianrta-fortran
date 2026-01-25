! Author: Kevin Ingles
! File: mvah_mod.f90
!
! @breif Module for implementation details of modified viscous aniso hydro (AANI)

module bjorken_mvah_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64, int32
  implicit none

  public :: MVAHEvolution
  public :: MVAHTransportCoeffs

  integer, parameter :: N = 3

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

  ! @breif The main workhorse of calculating the evolution of a gas undergoing expansion
  !        using the modified viscous anisotropic hydro formulation
  type :: MVAHEvolution
    private
    ! The initial temperature for the simulation
    real(dp) :: T0

    ! Variables to store the different stages of RK4 evolution
    real(dp) :: e_1,  e_2,  e_3,  e_4    ! Energy density 
    real(dp) :: pt_1, pt_2, pt_3, pt_4   ! Transverse pressure
    real(dp) :: pl_1, pl_2, pl_3, pl_4   ! Longitudinal pressure
    real(dp) :: p_1,  p_2,  p_3,  p_4    ! Equilibrium pressure

    ! The vectors that contain the parameters for the distribution function
    real(dp) :: X_1(n),   X_2(n),   X_3(n),   X_4(n)    ! Anisotropic distribution function params
    real(dp) :: dX_1(n),  dX_2(n),  dX_3(n),  dX_4(n)   ! Changes to the above
    real(dp) :: psi_1(n), psi_2(n), psi_3(n), psi_4(n)  ! Store updates to conservatives
    real(dp) :: qt_1(n),  qt_2(n),  qt_3(n),  qt_4(n)   ! Stores updates to primitives

  contains
    ! @brief Setup and run the numerical evolution
    ! @param file_path Path to output simulation output
    ! @param params Instance of SimulationParameters class, stores initialization info
    procedure :: run_hydro_simulation => mvah_run_hydro_simulation_impl

    ! @brief Caluculate energy density for Maxwell-Boltzmann distribution
    ! @param temp Temperature of gas
    ! @param mass Mass of the particles in the gas
    procedure :: equilibrium_energy_density => mvah_equilibrium_energy_density_impl

    ! @brief Invert equlibrium energy density to find the corresponding temperature
    ! @param e The energy density
    ! @param mass Mass of the particles in the gas
    procedure :: invert_energy_density => mvah_invert_energy_density_impl

    ! @brief Performs a single RH4 update step
    ! @param X_current The current parameters for the anisotropic distribution function
    ! @param t Current evaluation time
    ! @param dt Time step size
    ! @param T Current temperature
    ! @paran tc The transport coefficients
    ! @param params Instance of SimulationParameters class
    procedure :: rk4_update => mvah_rk4_update_impl

    ! @brief Calculates transport coefficients for current time step
    ! @param T Temperautre
    ! @param pt Transverse pressure
    ! @param pl Longitudinal pressure
    ! @param X Anistropic distribution function parameters
    ! @param params Instance of SimulationParamets
    procedure :: calculate_transport_coeffs => mvah_calculate_transport_coeffs_impl

    ! @brief Computes Jacobian needs for converting from consertive quantities to 
    !        primitives quanities
    ! @param mass Mass of the particles in the gas
    ! @param X Anisotropic distribution function parameters
    procedure :: compute_jacobian => mvah_compute_jacobian_impl

    ! @brief Compute moments of the anisotropic distribution function
    ! @param n An integer
    ! @param r An integer
    ! @param q An integer
    ! @param s An integer
    ! @param mass Mass of the particles in the gas
    ! @param X Anisotrpoic distribution function parameters
    procedure :: integral_J => mvah_integral_J_impl

    ! @breif Evolution equation for energy density
    ! @param e Energy density
    ! @param pl Longitudinal presure
    ! @param pt Transverse pressure
    procedure :: dedt => mvah_dedt_impl
    
    ! @breif Evolution equation for longitudinal pressure
    ! @param e Energy density
    ! @param pl Longitudinal presure
    ! @param pt Transverse pressure
    ! @param tc Transport coefficients
    procedure :: dpldt => mvah_dpldt_impl
    
    ! @breif Evolution equation for transverse pressure
    ! @param e Energy density
    ! @param pl Longitudinal presure
    ! @param pt Transverse pressure
    ! @param tc Transport coefficients
    procedure :: dptdt => mvah_dptdt_impl
  end type MVAHEvolution
end module
