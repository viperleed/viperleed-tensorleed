!> \file surface_amplitudes.f90
!! \brief The top layer on the stack below it, and the outgoing amplitudes.
!!
!! Each routine keeps the precision of every quantity of the legacy routine
!! it follows, and its results are bit-for-bit those of the legacy code
!! (tests/tier1/test_refcalc_routines.py).

!> Plane-wave amplitudes of the whole surface: the propagators and multiple
!! scattering between the top layer and the rest of the stack, and the
!! amplitudes around the top layer.
module surface_amplitudes
  use kinds, only: sp
  use layer_stacking, only: plane_wave_propagators
  use leed_types, only: energy_point
  implicit none

  private

  complex(sp), parameter :: c_zero = (0.0_sp, 0.0_sp)
  complex(sp), parameter :: c_one = (1.0_sp, 0.0_sp)

  public :: top_layer_propagators, top_layer_multiple_scattering
  public :: top_layer_amplitudes, multiply_amplitudes

contains

  !> The propagators of every beam to and from the top layer (legacy
  !! GET_TOPLAY_PROPAGATORS, Michele Riva, 2021-08-26):
  !!   wk(i, 1): beam i between vacuum (where the solid starts) and the
  !!             topmost layer;
  !!   wk(i, 2), wk(i, 3): beam i going towards, and coming from, the
  !!             stack below the top layer.
  subroutine top_layer_propagators(point, pq, surface_distance, interlayer, &
                                   n, wk)
    !> Energy, parallel momentum of the incident beam and imaginary
    !! potential. The legacy routine took the imaginary potential of the
    !! top layer (VPIO); the input reader sets it and that of the energy
    !! point from one value.
    type(energy_point), intent(in) :: point
    !> Number of beams.
    integer, intent(in) :: n
    !> The beams in atomic units.
    real(sp), intent(in) :: pq(2, n)
    !> Height at which the solid starts above the topmost layer; ASE.
    real(sp), intent(in) :: surface_distance
    !> Interlayer vector between the top layer and the stack below.
    real(sp), intent(in) :: interlayer(3)
    !> The propagators.
    complex(sp), intent(out) :: wk(n, 3)

    real(sp) :: to_surface(3)

    ! The first call leaves the propagator from the surface in wk(:, 1); its
    ! wk(:, 2) is overwritten by the second.
    to_surface(1) = surface_distance
    to_surface(2:3) = 0.0_sp
    call plane_wave_propagators(point, pq, to_surface, n, wk(:, 1:2))
    call plane_wave_propagators(point, pq, interlayer, n, wk(:, 2:3))
  end subroutine top_layer_propagators

  !> LU factorisation of the multiple-scattering matrix between the top
  !! layer and the stack below (legacy GET_TOPLAY_MULTSCATT, Michele Riva,
  !! 2021-08-27), to be used with CGETRS. Element (i, j) of its inverse is
  !! the scattering of beam j, leaving the top layer, into beam i right
  !! below the top layer, after any number of reflections between the two:
  !! (Id - X)**-1 = sum_k X**k.
  subroutine top_layer_multiple_scattering(rtop_below, rrest_above, wk, &
                                           mult_scatt, inv_pivot, n)
    !> Number of beams.
    integer, intent(in) :: n
    !> Reflection of the top layer for beams coming from below.
    complex(sp), intent(in) :: rtop_below(n, n)
    !> Reflection of the stack below for beams coming from above.
    complex(sp), intent(in) :: rrest_above(n, n)
    !> Propagators of top_layer_propagators.
    complex(sp), intent(in) :: wk(n, 3)
    !> The factorised matrix.
    complex(sp), intent(out) :: mult_scatt(n, n)
    !> Pivot indices of the factorisation.
    integer, intent(out) :: inv_pivot(n)

    integer :: i, j, k, info

    ! Prepare the matrix (Id - single scattering) that is inverted later.
    do j = 1, n
      do i = 1, n
        mult_scatt(i, j) = c_zero
        do k = 1, n
          ! Propagate j toward the rest, reflect it there into k, propagate
          ! k back to the top, and reflect it there into i.
          mult_scatt(i, j) = mult_scatt(i, j) &
              - (wk(j, 2) * rrest_above(k, j) * wk(k, 3) * rtop_below(i, k))
        end do
      end do
      mult_scatt(j, j) = mult_scatt(j, j) + c_one
    end do

    call cgetrf(n, n, mult_scatt, n, inv_pivot, info)
  end subroutine top_layer_multiple_scattering

  !> Amplitudes of the top layer on the stack below it, for one incident
  !! beam (legacy ADREF2T, reimplemented by Michele Riva, 2021-08-27):
  !!
  !!   ---- vacuum ------------------------------------------
  !!                    |                       ^ xi
  !!                    v amp0                  |
  !!   ---- top layer ---------------------------------------
  !!                             |       ^ amp1
  !!                             v amp2  |
  !!   ------------------------------------------------------
  !!   //// rest of the slab ////////////////////////////////
  !!
  !! Matrices are (i, j): incident beam j into beam i.
  subroutine top_layer_amplitudes(ra, ta, tam, rb, st, st_pivot, wk, xi, n, &
                                  amp0, amp1, amp2, iin)
    !> Number of beams.
    integer, intent(in) :: n
    !> Reflection and transmission of the top layer for beams coming from
    !! above.
    complex(sp), intent(in) :: ra(n, n), ta(n, n)
    !> Transmission of the top layer for beams coming from below.
    complex(sp), intent(in) :: tam(n, n)
    !> Reflection of the rest of the slab for beams coming from above.
    complex(sp), intent(in) :: rb(n, n)
    !> Factorised matrix and pivot indices of top_layer_multiple_scattering.
    complex(sp), intent(in) :: st(n, n)
    integer, intent(in) :: st_pivot(n)
    !> Propagators of top_layer_propagators.
    complex(sp), intent(in) :: wk(n, 3)
    !> Wave field in vacuum, set only when the (0, 0) beam is incident
    !! (iin = 1) and left as it is otherwise.
    complex(sp), intent(inout) :: xi(n)
    !> Amplitudes as above.
    complex(sp), intent(out) :: amp0(n), amp1(n), amp2(n)
    !> Index of the incident beam in the beam set.
    integer, intent(in) :: iin

    complex(sp) :: temp
    integer :: i, j, info

    ! Beam iin produces contributions in all other beams right below the top
    ! layer; zero the other amplitudes meanwhile.
    temp = wk(iin, 1)
    do i = 1, n
      amp2(i) = temp * ta(i, iin)
      amp1(i) = c_zero
      amp0(i) = c_zero
    end do

    ! Each beam is multiple-scattered between the top layer and the rest,
    ! leaving amp2 right below the top layer.
    call cgetrs('N', n, 1, st, n, st_pivot, amp2, n, info)

    ! Propagate down to right above the rest.
    do i = 1, n
      amp2(i) = amp2(i) * wk(i, 2)
    end do

    ! amp1: reflected at the rest and propagated back up to right below the
    ! top layer.
    do j = 1, n
      temp = amp2(j)
      do i = 1, n
        amp1(i) = amp1(i) + (temp * rb(i, j) * wk(i, 3))
      end do
    end do

    ! amp0: beam iin from vacuum, propagated into the solid.
    amp0(iin) = wk(iin, 1)

    ! Only the (0, 0) beam needs the total wave field leaving the solid, for
    ! the IV curves; the amplitudes above are needed for every beam, for the
    ! tensors.
    if (iin == 1) then
      do i = 1, n
        ! Reflection of the (0, 0) beam at the top layer ...
        xi(i) = wk(iin, 1) * ra(i, iin)
        ! ... and the contributions from below, transmitted through it.
        temp = c_zero
        do j = 1, n
          temp = temp + (amp1(j) * tam(i, j))
        end do
        xi(i) = (temp + xi(i)) * wk(i, 1)
      end do
    end if
  end subroutine top_layer_amplitudes

  !> The product of a matrix and a vector of amplitudes, column by column
  !! (legacy MULTAMP_OPT, Michele Riva).
  subroutine multiply_amplitudes(inamp, outamp, matrix, n)
    !> Number of beams.
    integer, intent(in) :: n
    !> The vector.
    complex(sp), intent(in) :: inamp(n)
    !> matrix times inamp.
    complex(sp), intent(out) :: outamp(n)
    !> The matrix.
    complex(sp), intent(in) :: matrix(n, n)

    complex(sp) :: temp
    integer :: i, j

    do i = 1, n
      outamp(i) = c_zero
    end do
    do j = 1, n
      temp = inamp(j)
      do i = 1, n
        outamp(i) = outamp(i) + matrix(i, j) * temp
      end do
    end do
  end subroutine multiply_amplitudes

end module surface_amplitudes
