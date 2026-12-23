!> \file layer_stacking.f90
!! \brief Layer doubling of the bulk, and the stacking of the layers above
!! it.
!!
!! Each routine keeps the precision of every quantity of the legacy routine
!! it follows, and its results are bit-for-bit those of the legacy code
!! (tests/tier1/test_refcalc_routines.py).

!> Reflection and transmission matrices of stacks of layers, in the plane-wave
!! representation of the beams.
module layer_stacking
  use constants, only: kappa_offset
  use kinds, only: sp
  use leed_types, only: control, energy_point
  implicit none

  private

  complex(sp), parameter :: c_zero = (0.0_sp, 0.0_sp)
  complex(sp), parameter :: c_one = (1.0_sp, 0.0_sp)
  complex(sp), parameter :: c_m_one = (-1.0_sp, 0.0_sp)

  public :: load_layer_matrices
  public :: layer_doubling, combine_bulk_layers, stack_layer
  public :: plane_wave_propagators

contains

  !> Reflection and transmission matrices of one layer type, taken from the
  !! matrices stored for every layer type. The whole (nmax, nmax) buffers
  !! are copied, not only the part that the beams in use hold.
  subroutine load_layer_matrices(layer_type, n_types, nmax, repsto, trapsto, &
                                 remsto, tramsto, ra, ta, rb, tb)
    !> Layer type to load.
    integer, intent(in) :: layer_type
    !> Number of layer types and size of the matrices of the storage.
    integer, intent(in) :: n_types, nmax
    !> Stored reflection and transmission matrices for incidence towards the
    !! solid, and for incidence away from it.
    complex(sp), intent(in) :: repsto(n_types, nmax, nmax)
    complex(sp), intent(in) :: trapsto(n_types, nmax, nmax)
    complex(sp), intent(in) :: remsto(n_types, nmax, nmax)
    complex(sp), intent(in) :: tramsto(n_types, nmax, nmax)
    !> The matrices of layer_type, in the same order as the storage.
    complex(sp), intent(out) :: ra(nmax, nmax), ta(nmax, nmax)
    complex(sp), intent(out) :: rb(nmax, nmax), tb(nmax, nmax)

    integer :: i, j

    do j = 1, nmax
      do i = 1, nmax
        ra(i, j) = repsto(layer_type, i, j)
        ta(i, j) = trapsto(layer_type, i, j)
        rb(i, j) = remsto(layer_type, i, j)
        tb(i, j) = tramsto(layer_type, i, j)
      end do
    end do
  end subroutine load_layer_matrices

  !> Reflection and transmission matrices of a semi-infinite stack of
  !! identical layers (legacy SUBRAS_BLAS), by repeated doubling of the
  !! stack until the reflection changes by less than the convergence
  !! criterion. The layers may be asymmetric but must be identical; a bulk
  !! unit of two different layers has to be combined first.
  !!
  !! The doubling stops the program if ctrl%liter doublings did not
  !! converge, even if the last one did. It writes the sum of the moduli of
  !! the real and imaginary parts of the propagated reflection of each step to
  !! stdout, and the number of steps once converged.
  !!
  !! Do not in general assign the same storage to ra and rb, nor to ta
  !! and tb, even though ra = rb and ta = tb may hold for the individual
  !! layers: the equalities no longer hold after doubling. The matrices are
  !! (n, n); the driver passes its larger buffers whole, so that the leading
  !! part of their storage holds them packed.
  subroutine layer_doubling(ra, ta, rb, tb, n, s1, s2, s3, s4, s5, s6, pp, &
                            inv_pivot, pq, as, point, ctrl)
    !> Number of beams.
    integer, intent(in) :: n
    !> Reflection and transmission matrices of one layer for incidence
    !! towards the solid; overwritten by those of the stack.
    complex(sp), intent(inout) :: ra(n, n), ta(n, n)
    !> The same for incidence away from the solid.
    complex(sp), intent(inout) :: rb(n, n), tb(n, n)
    !> Working space.
    complex(sp), intent(inout) :: s1(n, n), s2(n, n), s3(n, n), s4(n, n)
    complex(sp), intent(inout) :: s5(n, n), s6(n, n)
    !> Plane-wave propagators of the interlayer vector; calculated here.
    complex(sp), intent(out) :: pp(n, 2)
    !> Working space: pivot indices.
    integer, intent(inout) :: inv_pivot(n)
    !> The beams in atomic units.
    real(sp), intent(in) :: pq(2, n)
    !> Interlayer vector, positive first component.
    real(sp), intent(in) :: as(3)
    !> Energy and parallel momentum of the incident beam.
    type(energy_point), intent(in) :: point
    !> Convergence criterion and maximum number of doublings.
    type(control), intent(in) :: ctrl

    integer :: i, j, l
    real(sp) :: x, x0
    complex(sp) :: xx, temp

    call plane_wave_propagators(point, pq, as, n, pp)

    l = 0
    x = 0.0_sp
    do
      x0 = x
      if (n /= 1) then
        call doubling_step(ra, ta, rb, tb, n, s1, s2, s3, s4, s5, s6, pp, &
                           inv_pivot)
      else
        ! With one beam, use the direct formula rather than the matrix
        ! inversion of doubling_step. xx is the multiple-scattering effect,
        ! from 1 / (1 - x) = sum x**k: propagate the beam down [pp(1, 1)],
        ! reflect from above [ra(1, 1)], propagate up again [pp(1, 2)], then
        ! reflect from below [rb(1, 1)].
        xx = 1.0_sp / (cmplx(1.0_sp, 0.0_sp, kind=sp) &
                       - pp(1, 1) * ra(1, 1) * pp(1, 2) * rb(1, 1))
        temp = 1.0_sp + ta(1, 1) * pp(1, 1) * tb(1, 1) * pp(1, 2) * xx
        ra(1, 1) = ra(1, 1) * temp
        rb(1, 1) = rb(1, 1) * temp

        ta(1, 1) = ta(1, 1) * pp(1, 1) * ta(1, 1) * xx
        tb(1, 1) = tb(1, 1) * pp(1, 2) * tb(1, 1) * xx
      end if

      x = 0.0_sp
      do j = 1, n
        temp = pp(j, 1)
        do i = 1, n
          xx = ra(i, j) * pp(i, 2) * temp
          x = x + abs(real(xx)) + abs(aimag(xx))
        end do
      end do
      write (6, '(" X =", E15.4)') x
      l = l + 1

      if (l >= ctrl%liter) then
        write (6, '(" NO CONV IN SUBREF AFTER", I3, 2X, "ITER, X =", E15.4)') &
          ctrl%liter, x
        write (6, *) "Make sure that interlayer spacing is ", &
                     "large enough for plane-wave space, else ", &
                     "use composite layer instead. Stopping program."
        stop
      else if (abs(x - x0) / x < ctrl%eps) then
        write (6, '(I4, "  ITER IN SUBREF")') l
        exit
      end if
    end do
  end subroutine layer_doubling

  !> One doubling step of layer_doubling (legacy TLRTA_BLAS): the
  !! combination of two identical layers, which may be asymmetric in the
  !! beam propagation direction, by matrix inversion.
  !!
  !! r1, t1 (incidence towards the solid) and r2, t2 (away from it) are
  !! overwritten with the matrices of the combination.
  subroutine doubling_step(r1, t1, r2, t2, n, s1, s2, r1_p, r2_p, t1_p, &
                           t2_p, pp, inv_pivot)
    !> Number of beams.
    integer, intent(in) :: n
    complex(sp), intent(inout) :: r1(n, n), t1(n, n), r2(n, n), t2(n, n)
    !> Working space.
    complex(sp), intent(inout) :: s1(n, n), s2(n, n)
    !> Storage of r1, r2, t1, t2 with the propagation between the layers for
    !! the incoming beam j.
    complex(sp), intent(inout) :: r1_p(n, n), r2_p(n, n)
    complex(sp), intent(inout) :: t1_p(n, n), t2_p(n, n)
    !> Plane-wave propagators; pp(:, 1) towards the solid, pp(:, 2) away.
    complex(sp), intent(in) :: pp(n, 2)
    !> Working space: pivot indices.
    integer, intent(inout) :: inv_pivot(n)

    complex(sp) :: p_up, p_down
    integer :: i, j, info

    ! The layer matrices with propagation between the layers.
    !                                                        i ^
    !                                          R2(i,j)         | T2(i,j)
    !     --<<TOP>>--------------------------------------------------------
    !                                          j ^  |        j ^
    !                                            |  v i        |
    !                  |  ^ i      |
    !                j v  |      j v
    !     --<<BOT>>--------------------------------------------------------
    !                R1(i,j)       |  T1(i,j)
    !                            i v
    !
    !                                                        i ^
    !                                          R2_P(i,j)       |  T2_P(i,j)
    !     --<<TOP>>--------------------------------------------------------
    !                  |           |           j ^  |        j ^
    !                  |           |             |  v i        |
    !                  |  ^ i      |             |             |
    !                j v  |      j v             |             |
    !     --<<BOT>>--------------------------------------------------------
    !                R1_P(i,j)     |  T1_P(i,j)
    !                            i v
    do j = 1, n
      p_up = pp(j, 2)
      p_down = pp(j, 1)
      do i = 1, n
        r1_p(i, j) = r1(i, j) * p_down
        r2_p(i, j) = r2(i, j) * p_up
        t1_p(i, j) = t1(i, j) * p_down
        t2_p(i, j) = t2(i, j) * p_up
      end do
    end do

    ! Multiple-scattering matrix s1 for initial and final beams propagating
    ! down (toward the solid), right below the top layer. Uses
    ! (Id - X)**-1 = sum_k X**k, with single-pass scattering
    ! X(i,j) = sum_k R2_P(i,k) R1_P(k,j); the coefficient is -1 because of
    ! s1 = Id - X.
    call cgemm('N', 'N', n, n, n, c_m_one, r2_p, n, r1_p, n, c_zero, s1, n)
    do i = 1, n
      s1(i, i) = s1(i, i) + c_one
    end do

    ! LU decomposition of s1 (multiple scattering, beams moving down).
    call cgetrf(n, n, s1, n, inv_pivot, info)

    ! t1(i, j): beam j coming from above, transmitted through the top layer
    ! and multiple-scattered into i, right below the top layer and
    ! propagating down.
    call cgetrs('N', n, n, s1, n, inv_pivot, t1, n, info)

    ! Total transmission from above in s1(i, j), later copied to t1:
    ! the sum over k of t1_p(i, k) t1(k, j).
    call cgemm('N', 'N', n, n, n, c_one, t1_p, n, t1, n, c_zero, s1, n)

    ! Total reflection from above: (1) propagate-reflect at the bottom layer
    ! the transmitted and multiple-scattered beam k, into s2(i, j).
    call cgemm('N', 'N', n, n, n, c_one, r1_p, n, t1, n, c_zero, s2, n)

    ! (2) Propagate-transmit it at the top layer, and add the specular
    ! reflection at the top layer r1(i, j); the whole goes into r1.
    call cgemm('N', 'N', n, n, n, c_one, t2_p, n, s2, n, c_one, r1, n)

    ! The original t1 is no longer needed: replace it with the total
    ! transmission.
    do j = 1, n
      do i = 1, n
        t1(i, j) = s1(i, j)
      end do
    end do

    ! The same for incidence from below. Multiple-scattering matrix s2 for
    ! initial and final beams propagating up (away from the solid), right
    ! above the bottom layer, with single-pass scattering
    ! X(i,j) = sum_k R1_P(i,k) R2_P(k,j).
    call cgemm('N', 'N', n, n, n, c_m_one, r1_p, n, r2_p, n, c_zero, s2, n)
    do i = 1, n
      s2(i, i) = s2(i, i) + c_one
    end do

    ! LU decomposition of s2 (multiple scattering, beams moving up).
    call cgetrf(n, n, s2, n, inv_pivot, info)

    ! t2(i, j): beam j coming from below, transmitted through the bottom
    ! layer and multiple-scattered into i, right above the bottom layer and
    ! propagating up.
    call cgetrs('N', n, n, s2, n, inv_pivot, t2, n, info)

    ! Total transmission from below in s2(i, j), later copied to t2.
    call cgemm('N', 'N', n, n, n, c_one, t2_p, n, t2, n, c_zero, s2, n)

    ! Total reflection from below: (1) propagate-reflect at the top layer
    ! the transmitted and multiple-scattered beam k, into s1(i, j).
    call cgemm('N', 'N', n, n, n, c_one, r2_p, n, t2, n, c_zero, s1, n)

    ! (2) Propagate-transmit it at the bottom layer, and add the specular
    ! reflection r2(i, j); the whole goes into r2.
    call cgemm('N', 'N', n, n, n, c_one, t1_p, n, s1, n, c_one, r2, n)

    ! The total transmission goes into t2.
    do j = 1, n
      do i = 1, n
        t2(i, j) = s2(i, j)
      end do
    end do
  end subroutine doubling_step

  !> Reflection and transmission matrices of a pair of different layers
  !! (legacy DBLGAS_MOD), the first of which is nearer the surface, for
  !! incidence from either side. Used to combine the two layers of a bulk
  !! unit before layer_doubling.
  !!
  !! The matrices of both layers are named by layer (a first, b second),
  !! then by the direction of the incident and of the outgoing beams: p is
  !! towards the solid and m away from it. Several are used up: rapm, tamm,
  !! rbmp and tbpp are multiplied by the propagators in place, and tapp and
  !! tbmm are overwritten with intermediate results.
  subroutine combine_bulk_layers(ramp, tapp, rapm, tamm, rbmp, tbpp, rbpm, &
                                 tbmm, vector, n, pq, s1, s2, pp, inv_pivot, &
                                 point)
    !> Number of beams.
    integer, intent(in) :: n
    !> Reflection and transmission of the first layer for incidence from
    !! its side (towards the solid); overwritten by those of the pair.
    complex(sp), intent(inout) :: ramp(n, n), tapp(n, n)
    !> The same for incidence from the side of the second layer (away from
    !! the solid). Overwritten.
    complex(sp), intent(inout) :: rapm(n, n), tamm(n, n)
    !> Reflection and transmission of the second layer for incidence from
    !! the side of the first layer (away from the solid). Overwritten.
    complex(sp), intent(inout) :: rbmp(n, n), tbpp(n, n)
    !> The same for incidence from its own side (towards the solid);
    !! overwritten by those of the pair.
    complex(sp), intent(inout) :: rbpm(n, n), tbmm(n, n)
    !> Interlayer vector from the first to the second layer.
    real(sp), intent(in) :: vector(3)
    !> The beams in atomic units.
    real(sp), intent(in) :: pq(2, n)
    !> Working space.
    complex(sp), intent(inout) :: s1(n, n), s2(n, n)
    !> Plane-wave propagators; calculated here.
    complex(sp), intent(out) :: pp(n, 2)
    !> Working space: pivot indices.
    integer, intent(inout) :: inv_pivot(n)
    !> Energy and parallel momentum of the incident beam.
    type(energy_point), intent(in) :: point

    complex(sp) :: p_up, p_down
    integer :: i, j, k, info

    call plane_wave_propagators(point, pq, vector, n, pp)

    ! Include in rapm, rbmp, tamm and tbpp the propagation of the incoming
    ! beam j from the other layer.
    do j = 1, n
      p_up = pp(j, 2)
      p_down = pp(j, 1)
      do i = 1, n
        rapm(i, j) = rapm(i, j) * p_up
        rbmp(i, j) = rbmp(i, j) * p_down
        tamm(i, j) = tamm(i, j) * p_up
        tbpp(i, j) = tbpp(i, j) * p_down
      end do
    end do

    ! Multiple-scattering matrix s1 for incidence from above, s1 = Id - X
    ! since (Id - X)**-1 = sum_k X**k, with single-pass scattering
    ! X(i, j) = sum_k rapm(i, k) rbmp(k, j): beam j right below the top
    ! layer scattered at the bottom, propagated up, scattered at the top.
    call cgemm('N', 'N', n, n, n, c_m_one, rapm, n, rbmp, n, c_zero, s1, n)
    do i = 1, n
      s1(i, i) = c_one + s1(i, i)
    end do

    call cgetrf(n, n, s1, n, inv_pivot, info)

    ! tapp(i, j): beam j from above, transmitted through the top layer and
    ! multiple-scattered into i, right below the top layer, propagating
    ! down.
    call cgetrs('N', n, n, s1, n, inv_pivot, tapp, n, info)

    ! Total reflection from above: (1) propagate-reflect at the bottom layer
    ! the transmitted beam, into s1(i, j).
    call cgemm('N', 'N', n, n, n, c_one, rbmp, n, tapp, n, c_zero, s1, n)

    ! (2) Propagate-transmit it at the top layer, and add the specular
    ! reflection ramp(i, j); the whole goes into ramp.
    call cgemm('N', 'N', n, n, n, c_one, tamm, n, s1, n, c_one, ramp, n)

    ! Total transmission from above through both layers, into s1: it is
    ! copied to tapp at the end, as the zero coefficient of beta would
    ! clear tapp before it is used.
    call cgemm('N', 'N', n, n, n, c_one, tbpp, n, tapp, n, c_zero, s1, n)

    ! Multiple-scattering matrix s2 for incidence from below, with
    ! single-pass scattering X(i, j) = sum_k rbmp(i, k) rapm(k, j).
    call cgemm('N', 'N', n, n, n, c_m_one, rbmp, n, rapm, n, c_zero, s2, n)
    do i = 1, n
      s2(i, i) = c_one + s2(i, i)
    end do

    call cgetrf(n, n, s2, n, inv_pivot, info)

    ! tbmm(i, j): beam j from below, transmitted through the bottom layer
    ! and multiple-scattered into i, right above the bottom layer,
    ! propagating up.
    call cgetrs('N', n, n, s2, n, inv_pivot, tbmm, n, info)

    ! Total reflection from below: (1) propagate-reflect at the top layer
    ! the transmitted beam, into s2(i, j).
    call cgemm('N', 'N', n, n, n, c_one, rapm, n, tbmm, n, c_zero, s2, n)

    ! (2) Propagate-transmit it at the bottom layer, and add the specular
    ! reflection rbpm(i, j); the whole goes into rbpm.
    call cgemm('N', 'N', n, n, n, c_one, tbpp, n, s2, n, c_one, rbpm, n)

    ! Total transmission from below through both layers, into s2.
    call cgemm('N', 'N', n, n, n, c_one, tamm, n, tbmm, n, c_zero, s2, n)

    do k = 1, n
      do j = 1, n
        tapp(j, k) = s1(j, k)
        tbmm(j, k) = s2(j, k)
      end do
    end do
  end subroutine combine_bulk_layers

  !> Reflection matrix of a layer on top of the stack below it, for
  !! incidence from above only (legacy DBGT_MOD), with the matrices that
  !! turn the amplitudes in the layer into those of the layer below.
  !! Special version for tensor LEED.
  !!
  !! With the amplitudes a0 of the beams incident from above onto the layer
  !! (found elsewhere), s1 * a0 are the amplitudes in the layer going away
  !! from the solid just below it, in the multiple-scattering sense, and
  !! s2 * a0 those going towards the solid just above the next layer. The
  !! driver passes the slices efscam(:, :, istack) and efscap(:, :, istack)
  !! as s1 and s2; they take the leading n * n entries.
  subroutine stack_layer(ra1, ta1, ra2, ta2, rb1, rab, vector, n, pq, s1, s2, &
                         xs, pp, inv_pivot, point)
    !> Number of beams.
    integer, intent(in) :: n
    !> Reflection and transmission of the layer for incidence from the side
    !! opposite the stack below.
    complex(sp), intent(in) :: ra1(n, n)
    !> Overwritten.
    complex(sp), intent(inout) :: ta1(n, n)
    !> The same for incidence from the side of the stack.
    complex(sp), intent(in) :: ra2(n, n), ta2(n, n)
    !> Reflection matrix of the stack below.
    complex(sp), intent(in) :: rb1(n, n)
    !> Reflection matrix of the layer on top of the stack.
    complex(sp), intent(out) :: rab(n, n)
    !> Interlayer vector from the layer to the stack below.
    real(sp), intent(in) :: vector(3)
    !> The beams in atomic units.
    real(sp), intent(in) :: pq(2, n)
    !> Output matrices of the amplitudes.
    complex(sp), intent(inout) :: s1(n, n), s2(n, n)
    !> Working space.
    complex(sp), intent(inout) :: xs(n)
    !> Plane-wave propagators; calculated here.
    complex(sp), intent(out) :: pp(n, 2)
    !> Working space: pivot indices.
    integer, intent(inout) :: inv_pivot(n)
    !> Energy and parallel momentum of the incident beam.
    type(energy_point), intent(in) :: point

    complex(sp) :: xx, temp
    integer :: j, k, l, info

    call plane_wave_propagators(point, pq, vector, n, pp)

    ! Multiple-scattering matrix to be inverted
    do k = 1, n
      temp = pp(k, 1)
      do j = 1, n
        xx = c_zero
        do l = 1, n
          xx = xx - (ra2(j, l) &
                     * pp(l, 2) &
                     * rb1(l, k) &
                     * temp)
        end do
        s1(j, k) = xx
      end do
      s1(k, k) = s1(k, k) + 1.0_sp
    end do

    ! LU decomposition, then substitution: ta1 = inverse(s1) * ta1
    call cgetrf(n, n, s1, n, inv_pivot, info)
    call cgetrs('N', n, n, s1, n, inv_pivot, ta1, n, info)

    do k = 1, n
      do l = 1, n
        xs(l) = pp(l, 1) * ta1(l, k)
      end do
      do j = 1, n
        s1(j, k) = c_zero
        do l = 1, n
          s1(j, k) = s1(j, k) + rb1(j, l) * xs(l)
        end do
      end do

      do l = 1, n
        s2(l, k) = xs(l)
        s1(l, k) = pp(l, 2) * s1(l, k)
      end do
      do j = 1, n
        rab(j, k) = ra1(j, k)
        do l = 1, n
          rab(j, k) = rab(j, k) + ta2(j, l) * s1(l, k)
        end do
      end do
    end do
  end subroutine stack_layer

  !> The plane-wave propagators over an interlayer vector, for every beam:
  !! pp(i, 1) towards the solid, pp(i, 2) away from it. Shared by the
  !! routines that stack layers.
  subroutine plane_wave_propagators(point, pq, vector, n, pp)
    !> Energy, parallel momentum of the incident beam and imaginary
    !! potential.
    type(energy_point), intent(in) :: point
    !> Number of beams.
    integer, intent(in) :: n
    !> The beams in atomic units.
    real(sp), intent(in) :: pq(2, n)
    !> Interlayer vector, positive first component.
    real(sp), intent(in) :: vector(3)
    !> The propagators.
    complex(sp), intent(out) :: pp(n, 2)

    complex(sp), parameter :: iu = (0.0_sp, 1.0_sp)
    complex(sp) :: xx
    real(sp) :: ak, bk2, bk3, x
    integer :: i

    ak = 2.0_sp * point%energy
    do i = 1, n
      bk2 = point%k_parallel(1) + pq(1, i)
      bk3 = point%k_parallel(2) + pq(2, i)
      xx = cmplx(ak - bk2 * bk2 - bk3 * bk3, &
                 -2.0_sp * point%imaginary_potential + kappa_offset, kind=sp)
      ! Phase shift due to perpendicular propagation
      xx = sqrt(xx) * vector(1)
      ! Phase shift due to parallel propagation
      x = bk2 * vector(2) + bk3 * vector(3)
      pp(i, 1) = exp(iu * (xx + x))
      pp(i, 2) = exp(iu * (xx - x))
    end do
  end subroutine plane_wave_propagators

end module layer_stacking
