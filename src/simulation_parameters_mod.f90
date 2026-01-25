! Author: Kevin Ingles
! File: simulation_parameters_mod.f90
!
! @brief Configuration for setting up simulations

module bjorken_simulation_parameters  
  use, intrinsic :: iso_fortran_env, only: dp => real64, int32
  implicit none
  private

  ! Constants that distinguish between which simulations to run
  integer, parameter, public :: SIM_CE = 0    ! Chapman-Enskog
  integer, parameter, public :: SIM_DNMR = 1  ! DNMR
  integer, parameter, public :: SIM_MIS = 2   ! MIS Theory
  integer, parameter, public :: SIM_ANI = 3   ! Anisotropic hydro
  integer, parameter, public :: SIM_AANI = 4  ! Anisotropic hydro with fugacity
  integer, parameter, public :: SIM_BOLTZ = 5 ! Boltzmann equation

  ! TODO: Should I include the `operator(==)` and `operator(/=)`
  public :: SimulationParameters
  type :: SimulationParameters
    private
    integer(int32) :: sim_type = SIM_BOLTZ    ! Simulation type

    ! Simulation parameretes
    real(dp) :: tau_0 = 0.0_dp                ! Simulation start time
    real(dp) :: tau_f = 0.0_dp                ! Simulation stop time
    real(dp) :: steps = 0.0_dp
    real(dp) :: step_size = 0.0_dp

    ! Initial conditiosn for anisotropic distribution function
    real(dp) :: Lambda_0 = 0.0_dp             ! Anisotropic temperature
    real(dp) :: xi_0 =  0.0_dp                ! Anisotropy parameter
    real(dp) :: alpha_0 = 0.0_dp              ! Anisotropic inverse fugacity

    ! Initial conditions for hydrodynamic simulations
    real(dp) :: e_0 = 0.0_dp                  ! Initial energy density
    real(dp) :: pl_0 = 0.0_dp                 ! Initial longitudinal pressure
    real(dp) :: pt_0 = 0.0_dp                 ! Initial transverse pressure
    real(dp) :: T_0 = 0.0_dp                  ! Initial temperature

    ! Important constants
    real(dp) :: mass = 0.0_dp                 ! Mass of particles in fluid
    real(dp) :: C = 0.0_dp                    ! The relaxation time constant

    ! Handle to file containing parameters to initialize class
    character(:), allocatable :: file_identifier

  contains 
    ! @brief Sets a parameter in the class
    ! @param this class(SimulationParameters) the instance of this class
    ! @param var_name string name of the field in the class
    ! @param var_value_str string value for the corresponding field
    procedure :: set_parameter => set_parameter_impl

    ! @brief Sets a fixed set of parameters in the class
    ! @param this class(SimulationParameters) the instance of this class
    ! @param tau_0 double start time
    ! @param tau_f double stop time
    ! @param e_0 double initial energy density
    ! @param pt_0 double initial transverse pressure
    ! @param pl_0 double initial longitudinal pressure
    ! @param mass double mass of particles
    ! @param C double relaxation time constant
    ! @param b_2dim logical whether to perform 2D inversion
    procedure :: set_parameters => set_parameters_impl

    ! @breif Given the anisotropic variables, sets the hydro variables
    ! @param this class(SimulationParameters) the instance of this class
    procedure :: set_initial_conditions => set_initial_conditions_impl

    ! @brief Sets the temperature given the initial energy density
    ! @param this class(SimulationParameters) the instance of this class
    procedure :: set_initial_temperature => set_initial_temperature_impl

    ! @brief Given hydro variables, set the anisotropic variables
    ! @param this class(SimulationParameters) the instance of this class
    ! @param b_2dim logical flag that indicates whether to do a 2D root finding or not
    procedure :: set_anisotropic_variables => set_anisotropic_variables_impl
  end type SimulationParameters

  interface SimulationParameters
    !
    ! Interfaces for constructors
    !

    ! @brief Obviously the default constructor
    module function construct_default() result(obj)
      type(SimulationParameters) :: obj
    end function construct_default

    ! @brief Instantiates object with parameters read from file
    ! @param filename string path to file containing configuration
    module function construct_from_file(filename) result(obj)
      type(SimulationParameters) :: obj
      character(len=*), intent(in) :: filename
    end function construct_from_file

    ! @brief Instantiates object with args passed to cmdln
    ! @param arg_count integer number of arguments passed
    ! @param arg_values array_of_string the arguments passed to the command line
    module function construct_from_cmdln(arg_count, arg_values) result(obj)
      type(SimulationParameters) :: obj
      integer, intent(in) :: arg_count
      character(len=*), dimension(:), intent(in) :: arg_values
    end function construct_from_cmdln
  end interface SimulationParameters


  interface
    !
    ! Interfaces for type-bound methods
    !
    module subroutine set_parameter_impl(this, var_name, var_value_str)
      class(SimulationParameters), intent(inout) :: this
      character(len=*), intent(in) :: var_name
      character(len=*), intent(in) :: var_value_str
    end subroutine

    module subroutine set_parameters_impl(this, tau_0, tau_f, e_0, pt_0, pl_0, mass, C, b_2dim)
      class(SimulationParameters), intent(inout) :: this
      real(dp), intent(in) :: tau_0, tau_f
      real(dp), intent(in) :: e_0, pt_0, pl_0
      real(dp), intent(in) :: mass, C
      logical, intent(in) :: b_2dim
    end subroutine

    module subroutine set_initial_conditions_impl(this)
      class(SimulationParameters), intent(inout) :: this
    end subroutine

    module subroutine set_initial_temperature_impl(this)
      class(SimulationParameters), intent(inout) :: this
    end subroutine

    ! @brief Given hydro variables, set the anisotropic variables
    ! @param this class(SimulationParameters) the instance of this class
    ! @param b_2dim logical flag that indicates whether to do a 2D root finding or not
    module subroutine set_anisotropic_variables_impl(this, b_2dim)
      class(SimulationParameters), intent(inout) :: this
      logical, intent(in) :: b_2dim
    end subroutine
  end interface

end module bjorken_simulation_parameters
