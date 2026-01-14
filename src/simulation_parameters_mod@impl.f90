! Author: Kevin Ingles
! File: simulation_parameters_impl.f90
!
! @brief Implementation details for configuration class

submodule (bjorken_simulation_parameters) bjorken_simulation_parameters_impl
  implicit none
contains

  ! Constructors

  module function construct_default() result(obj)
    type(SimulationParameters) :: obj
    obj%sim_type = SIM_BOLTZ    
    obj%tau_0 = 0.0_dp                
    obj%tau_f = 0.0_dp                
    obj%steps = 0.0_dp
    obj%step_size = 0.0_dp
    obj%Lambda_0 = 0.0_dp             
    obj%xi_0 =  0.0_dp                
    obj%alpha_0 = 0.0_dp              
    obj%e_0 = 0.0_dp                  
    obj%pl_0 = 0.0_dp                 
    obj%pt_0 = 0.0_dp                 
    obj%T_0 = 0.0_dp                  
    obj%mass = 0.0_dp                 
    obj%C = 0.0_dp                    
  end function construct_default

  module function construct_from_file(filename) result(obj)
    type(SimulationParameters) :: obj
    ! The difference between `character(len=*)` and `character(:), allocatable` is that the former
    ! assumes the length is given by the caller, while the latter is dynamical
    character(len=*), intent(in) :: filename  ! Handle to file
    integer :: file_ptr                       ! Integer storing ptr to file
    integer :: return_code                    ! Stores return codes for open/read operations
    integer :: line_no                        ! Stores current line number
    character(len=256) :: line                ! Stores a line pulled from file
    character(len=64) :: var_name             ! Stores the variable to be set

    ! Open file: specifying `status='old', action='read'` ensures this is a read-only handle
    open(newunit=file_ptr, file=filename, status='old', action='read', iostat=return_code)
    if (return_code /= 0) then  ! If opening file faile, terminate program
      write (*, '(A,A)') "Failed to open file", filename
      stop -2
    end if

    ! Iterate through file, store line, and match on configuration variable
    do while (.true.)
      ! The '(A)' format specifying says read line as string
      read(file_ptr, '(A)', iostat=return_code) line

      ! Check whether last line or non-empty
      if (return_code < 0) exit ! End-of-file
      line_no = line_no + 1
      ! Built-in that gets len of line after trimming white space
      ! `cycle` is the same as `continue`
      if (len_trim(line) == 0 .or. line(1:1) == '#') cycle

      ! Prcess line
      ! The `*` format specifier autmatically detects space/tab deliminted lists
      read(line, *, iostat=return_code) var_name
      if (return_code /= 0) cycle

      ! Determine which field to modify
      select case(trim(var_name))
        case ('tau_0'); read(line, *, iostat=return_code) var_name, obj%tau_0
        case ('tau_f'); read(line, *, iostat=return_code) var_name, obj%tau_f
        case ('e0'); read(line, *, iostat=return_code) var_name, obj%e_0
        case ('pt0'); read(line, *, iostat=return_code) var_name, obj%pt_0
        case ('pl0'); read(line, *, iostat=return_code) var_name, obj%pl_0
        case ('mass'); read(line, *, iostat=return_code) var_name, obj%mass
        case ('C'); read(line, *, iostat=return_code) var_name, obj%C
        case ('steps'); read(line, *, iostat=return_code) var_name, obj%steps
        case ('TYPE'); read(line, *, iostat=return_code) var_name, obj%sim_type
        case ('FILE'); read(line, *, iostat=return_code) var_name, obj%file_identifier
      end select
      if (return_code /= 0) then  ! Report if had an error parsing
        write (*, '(A,I2,A)') "Failed to parse line", line_no, var_name
      end if
    end do

    close(file_ptr)

    ! Finish setting up simulation vars
    obj%step_size = obj%tau_0 / 20.0_dp
    obj%steps = ceiling((obj%tau_f - obj%tau_0) / obj%steps)

    if (obj%sim_type == SIM_ANI) then
      call obj%set_anisotropic_variables(.true.)
    end if
    ! Lines can be split by adding `&` at the end of a line
    if (obj%sim_type == SIM_AANI .or. obj%sim_type == SIM_BOLTZ) then
       call obj%set_anisotropic_variables(.false.)
     end if
     call obj%set_initial_temperature()
  end function construct_from_file

  module function construct_from_cmdln(arg_count, arg_values) result(obj)
    type(SimulationParameters) :: obj
    integer, intent(in) :: arg_count 
    character(len=*), dimension(:), intent(in) :: arg_values
    integer :: i

    if (arg_count == 0) then
      ! If no argements are given, then defautl to reading parameters from a file
      obj = construct_from_file("util/params.txt")
      return
    end if

    ! Set fields, it is always assumed that that the last value is the type
    do i = 2, arg_count - 2, 2
      call obj%set_parameter(arg_values(i), arg_values(i + 1))
    end do
    read(arg_values(arg_count - 2), *) obj%sim_type
    call obj%set_initial_temperature()

    if (obj%sim_type == SIM_ANI) then
      call obj%set_anisotropic_variables(.true.)
    end if
    if (obj%sim_type == SIM_AANI .or. obj%sim_type == SIM_BOLTZ) then
      call obj%set_anisotropic_variables(.false.)
    end if
  end function construct_from_cmdln

  ! Member functions implementation details
  
  module subroutine set_parameter_impl(this, var_name, var_value_str)
    class(SimulationParameters), intent(inout) :: this
    character(len=*), intent(in) :: var_name
    character(len=*), intent(in) :: var_value_str
    real(dp) :: var_value
    read(var_value_str, *) var_value

    select case(trim(var_name))
      case ('tau_0'); this%tau_0 = var_value                
      case ('tau_f'); this%tau_f = var_value                
      case ('steps'); this%steps = var_value
      case ('step_size'); this%step_size = var_value
      case ('Lambda_0'); this%Lambda_0 = var_value             
      case ('xi_0'); this%xi_0 =  var_value                
      case ('alpha_0'); this%alpha_0 = var_value              
      case ('e_0'); this%e_0 = var_value                  
      case ('pl_0'); this%pl_0 = var_value                 
      case ('pt_0'); this%pt_0 = var_value                 
      case ('T_0'); this%T_0 = var_value                  
      case ('mass'); this%mass = var_value                 
      case ('C'); this%C = var_value                    
    end select

    if (trim(var_name) .eq. 'e_0' .or. trim(var_name) .eq. 'mass') then
      call this%set_initial_temperature()
    end if
    this%step_size = min(this%tau_0 / 20.0_dp, 5.0_dp * this%C / this%T_0)
    this%steps = ceiling((this%tau_f - this%tau_0) / this%step_size)
  end subroutine set_parameter_impl

  module subroutine set_parameters_impl(this, tau_0, tau_f, e_0, pt_0, pl_0, mass, C, b_2dim)
    class(SimulationParameters), intent(inout) :: this
    real(dp), intent(in) :: tau_0, tau_f
    real(dp), intent(in) :: e_0, pt_0, pl_0
    real(dp), intent(in) :: mass, C
    logical, intent(in) :: b_2dim

    this%tau_0 = tau_0
    this%tau_f = tau_f
    this%e_0 = e_0
    this%pt_0 = pt_0
    this%pl_0 = pl_0
    this%mass = mass
    this%C = C

    this%step_size = tau_0 / 20.0_dp
    this%steps = ceiling((tau_f - tau_0) / this%step_size)

    call this%set_initial_temperature()
    call this%set_anisotropic_variables(b_2dim)
  end subroutine set_parameters_impl

  module subroutine set_initial_conditions_impl(this)
    class(SimulationParameters), intent(inout) :: this
  end subroutine

  module subroutine set_initial_temperature_impl(this)
    class(SimulationParameters), intent(inout) :: this
  end subroutine

  module subroutine set_anisotropic_variables_impl(this, b_2dim)
    class(SimulationParameters), intent(inout) :: this
    logical, intent(in) :: b_2dim
  end subroutine

end submodule bjorken_simulation_parameters_impl
