! Author: Kevin Ingles
! File quad_mod.f90
!
! @brief Module for gaussian quadrature

submodule (bjorken_gaus_quad) bjorken_gaus_quad_impl
  implicit none
contains
  pure recursive module function gaus_quad_1arg(integrand, low_, high_, tolerance, max_depth) result(ans)
    procedure(integrand_1arg), pointer :: integrand
    real(dp)                           :: ans
    real(dp), intent(in)               :: low_, high_
    real(dp), intent(in)               :: tolerance
    integer, intent(in)                :: max_depth

    ! Variables for implementation
    real(dp)          :: low, high
    real(dp)          :: limit_1, limit_2
    real(dp)          :: current_interval_result, refined_interval_result
    real(dp)          :: current_result, refined_result
    real(dp)          :: yneg, ypos
    character(len=20) :: line
    integer           :: outer, inner
    integer           :: i
    logical           :: improper

    ! Variables for recursion
    real(dp) :: step_size

    low = low_
    high = high_
    current_result = 0.0_dp
    refined_result = 0.0_dp
    improper = .false.

    ! Outline of algorithm
    ! 1. Preprocess for improper limits of integration
    ! 2. Automatically loop over max recursion depth
    !    a. Chop the integration interval into equal parts
    !    b. Loop over intervals and calculate interval and sub interval
    !    c. Accumulate two different sums (this level and refined level)
    ! 3. Compare accumulations, if error within tolerance, terminate loop over max recursion
    ! 
    ! Potential optimizations:
    ! - Store accumulation results in array, and story a logical array to track whether to refine
    !   interval
    !      - The results array can prepopulated from the previous run. Though some numerical error
    !        may accumulated for repeated floating point operations.

    ! Handle improper integrals
    if (high == huge(high) .or. low == -huge(low)) then
      if (high == huge(high) .and. low /= -huge(low)) then
        if (low == 0.0_dp) then 
          current_result = current_result + gaus_quad_1arg(integrand, 0.0_dp, 1.0_dp, tolerance, max_depth)
          current_result = current_result + gaus_quad_1arg(integrand, 1.0_dp, high, tolerance, max_depth)
          ans = current_result
          return
        else
          high = 1.0_dp / low
        end if
        low = 0
        improper = .true.
      else if (high /= huge(high) .and. low == -huge(low)) then
        if (high == 0.0_dp) then
          current_result = current_result + gaus_quad_1arg(integrand, -1.0_dp, 0.0_dp, tolerance, max_depth)
          current_result = current_result + gaus_quad_1arg(integrand, low, -1.0_dp, tolerance, max_depth)
          ans = current_result
          return
        else
          low = 1 / high
        end if
        high = 0
        improper = .true.
      else
        ! If both limits are improper
        current_result = current_result + gaus_quad_1arg(integrand, low, -1.0_dp, tolerance, max_depth)
        current_result = current_result + gaus_quad_1arg(integrand, -1.0_dp, 1.0_dp, tolerance, max_depth)
        current_result = current_result + gaus_quad_1arg(integrand, 1.0_dp, high, tolerance, max_depth)
        ans = current_result 
        return
      end if
    end if

    ! Outer loop to loop over recursions, should the integration not have converged
    do outer = 1, max_depth, 1
      step_size = (high - low) / outer
      current_interval_result = 0.0_dp
      refined_interval_result = 0.0_dp

      ! Loop over intervals to integral
      do inner = 1, outer, 1
        limit_1 = low + (inner - 1.0_dp) * step_size
        limit_2 = low + inner * step_size
        ! Main integration routine
        do i = 1, ORDER, 1
          yneg = ((limit_2 - limit_1) * (-x_48(i)) + (limit_2 + limit_1)) / 2.0_dp
          ypos = ((limit_2 - limit_1) * (x_48(i)) + (limit_2 + limit_1)) / 2.0_dp
          if (.not. improper) then
            current_interval_result = current_interval_result + w_48(i) * ( &
              integrand(yneg) + integrand(ypos))
          else
            current_interval_result = current_interval_result + w_48(i) * ( &
              integrand(1.0_dp / yneg) / (yneg ** 2) + integrand(1.0_dp / ypos) / (ypos ** 2))
          end if
        end do ! loop over quadrature points
        ! Scale interval results
        current_interval_result = current_interval_result * (limit_2 - limit_1) / 2.0_dp
        ! Calculate refined result
        refined_interval_result = gaus_quad_1arg_aux(integrand, limit_1, limit_2, improper)
        ! Accumulate interval results
        current_result = current_result + current_interval_result
        refined_result = refined_result + refined_interval_result
      end do ! loop over inner

      if ((abs(current_result - refined_result) / current_result) < tolerance) then
        ans = current_result
        return
      end if
    end do ! loop over outer
  end function gaus_quad_1arg

  pure module function gaus_quad_1arg_aux(integrand, low, high, improper) result(ans)
    procedure(integrand_1arg), pointer :: integrand
    real(dp)                           :: ans
    real(dp), intent(in)               :: low, high
    logical, intent(in)                :: improper


    ! Variables for implementation
    real(dp) :: middle
    real(dp) :: interval1_result, interval2_result
    real(dp) :: yneg, ypos
    integer  :: i

    middle = (high + low) / 2.0_dp

    interval1_result = 0.0_dp
    interval2_result = 0.0_dp
    do i = 1, ORDER, 1
      ! Execute on first interval
      yneg = ((middle - low) * (-x_48(i)) + (middle + low)) / 2.0_dp
      ypos = ((middle - low) * (x_48(i)) + (middle + low)) / 2.0_dp
      if (.not. improper) then
        interval1_result = interval1_result + w_48(i) * (integrand(yneg) + integrand(ypos))
      else
        interval1_result = interval1_result + w_48(i) * ( &
          integrand(1.0_dp / yneg) / (yneg ** 2) + integrand(1.0_dp / ypos) / (ypos ** 2))
      end if 
      
      ! Execute on second interval
      yneg = ((high - middle) * (-x_48(i)) + (high + middle)) / 2.0_dp
      ypos = ((high - middle) * (x_48(i)) + (high + middle)) / 2.0_dp
      if (.not. improper) then
        interval2_result = interval2_result + w_48(i) * (integrand(yneg) + integrand(ypos))
      else
        interval2_result = interval2_result + w_48(i) * ( &
          integrand(1.0_dp / yneg) / (yneg ** 2) + integrand(1.0_dp / ypos) / (ypos ** 2))
      end if 
    end do

    interval1_result = interval1_result * (middle - low) / 2.0_dp
    interval2_result = interval2_result * (high - middle) / 2.0_dp
    ans = interval1_result + interval2_result
  end function gaus_quad_1arg_aux
end submodule bjorken_gaus_quad_impl
