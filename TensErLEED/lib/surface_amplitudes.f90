!> \file surface_amplitudes.f90
!! \brief The top layer on the stack below it, the outgoing amplitudes and
!! intensities, and the amplitudes of the tensors.
!!
!! Each routine keeps the precision of every quantity of the legacy routine
!! it follows, and its results are bit-for-bit those of the legacy code
!! (tests/tier1/test_refcalc_routines.py).

!> Plane-wave amplitudes of the whole surface: the propagators and multiple
!! scattering between the top layer and the rest of the stack, the
!! amplitudes around the top layer, the intensities of the reflected beams,
!! and the spherical-wave amplitudes
!! incident on the atoms of a layer.
module surface_amplitudes
  use constants, only: kappa_offset
  use kinds, only: sp
  use layer_stacking, only: plane_wave_propagators
  use leed_types, only: energy_point
  implicit none

  private

  complex(sp), parameter :: c_zero = (0.0_sp, 0.0_sp)
  complex(sp), parameter :: c_one = (1.0_sp, 0.0_sp)
  complex(sp), parameter :: iu = (0.0_sp, 1.0_sp)

  public :: top_layer_propagators, top_layer_multiple_scattering
  public :: top_layer_amplitudes, multiply_amplitudes, propagate_to_layer
  public :: bravais_layer_amplitudes, sublayer_amplitudes
  public :: beam_intensities, output_beam_amplitudes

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

  !> The plane waves incident on a layer of the stack from above and from
  !! below, for the tensors of that layer. If tensors of any layer are
  !! output, every layer from the second one on is processed, also those
  !! without tensor output: a tensor layer below them needs adown advanced
  !! through them. All arguments are left as they are otherwise.
  subroutine propagate_to_layer(istack, any_tens, n, mknt, efscam, efscap, &
                                aplus, aminus, adown)
    !> Position of the layer in the stack, counted from the top.
    integer, intent(in) :: istack
    !> 1 if tensors of any layer of the stack are output.
    integer, intent(in) :: any_tens
    !> Number of beams, and size of the amplitude arrays.
    integer, intent(in) :: n, mknt
    !> Effective scattering matrices of the layer: reflection and
    !! transmission of the wave field coming from above.
    complex(sp), intent(in) :: efscam(n, n), efscap(n, n)
    !> Waves incident from above and from below.
    complex(sp), intent(inout) :: aplus(mknt), aminus(mknt)
    !> On entry, the waves going down onto this layer; on exit, those going
    !! down from it.
    complex(sp), intent(inout) :: adown(mknt)

    if (istack >= 2 .and. any_tens == 1) then
      aplus = adown
      call multiply_amplitudes(aplus, aminus, efscam, n)
      call multiply_amplitudes(aplus, adown, efscap, n)
    end if
  end subroutine propagate_to_layer

  !> Reflected intensities of the beams, for unit incident current, and the
  !! intensities and amplitudes of the beams to be output (legacy
  !! RINT_SIMPLE). Beams that do not propagate in vacuum get zero.
  subroutine beam_intensities(point, n, wv, pq, vv, theta, fi, n_output, &
                              output, at, atp, xist)
    !> Energy.
    type(energy_point), intent(in) :: point
    !> Number of beams.
    integer, intent(in) :: n
    !> Reflected amplitudes.
    complex(sp), intent(in) :: wv(n)
    !> The beams in atomic units.
    real(sp), intent(in) :: pq(2, n)
    !> Level of the vacuum above the muffin-tin constant of the substrate.
    real(sp), intent(in) :: vv
    !> Polar and azimuthal angle of the incident beam.
    real(sp), intent(in) :: theta, fi
    !> Number of beams to be output.
    integer, intent(in) :: n_output
    !> Positions among the n beams of those to be output; 0 for a beam that
    !! is not among them.
    integer, intent(in) :: output(n_output)
    !> Intensities of all beams.
    real(sp), intent(out) :: at(n)
    !> Intensities of the beams to be output.
    real(sp), intent(out) :: atp(n_output)
    !> Amplitudes of the beams to be output, scaled by the square root of
    !! the ratio of the perpendicular momenta.
    complex(sp), intent(out) :: xist(n_output)

    real(sp) :: ak, bk2, bk3, c, ak2, ak3, a, wr, wi
    real(sp) :: angscale(n)
    integer :: j, k, npc

    ak = sqrt(max(2.0_sp * point%energy - 2.0_sp * vv, 0.0_sp))
    bk2 = ak * sin(theta) * cos(fi)
    bk3 = ak * sin(theta) * sin(fi)

    c = ak * cos(theta)  ! perpendicular momentum of the incident beam
    do j = 1, n
      ak2 = pq(1, j) + bk2
      ak3 = pq(2, j) + bk3
      a = 2.0_sp * point%energy - 2.0_sp * vv - ak2 * ak2 - ak3 * ak3
      if (a > 0.0_sp) then
        a = sqrt(a)
        wr = real(wv(j))
        wi = aimag(wv(j))
        at(j) = (wr * wr + wi * wi) * a / c
        angscale(j) = sqrt(a / c)
      else
        at(j) = 0.0_sp
        angscale(j) = 0.0_sp
      end if
    end do

    do k = 1, n_output
      npc = output(k)
      if (npc == 0) then
        atp(k) = 0.0_sp
        xist(k) = c_zero
      else
        atp(k) = at(npc)
        xist(k) = wv(npc) * angscale(npc)
      end if
    end do
  end subroutine beam_intensities

  !> Amplitudes of the beams to be output, as the tensor files hold them
  !! (the beam search of legacy OUTXIST). A beam to be output takes the
  !! amplitude of the last of the n beams that matches it, and zero if none
  !! does.
  subroutine output_beam_amplitudes(n, pqf, amplitude, spqf, n_output, &
                                    output, xist)
    !> Number of beams.
    integer, intent(in) :: n
    !> The beams in units of the reciprocal substrate vectors.
    real(sp), intent(in) :: pqf(2, n)
    !> Their amplitudes.
    complex(sp), intent(in) :: amplitude(n)
    !> All beams of the input, in the same units.
    real(sp), intent(in) :: spqf(:, :)
    !> Number of beams to be output.
    integer, intent(in) :: n_output
    !> Numbers of the beams to be output in spqf.
    integer, intent(in) :: output(n_output)
    !> Amplitudes of the beams to be output.
    complex(sp), intent(out) :: xist(n_output)

    real(sp) :: p1, p2
    integer :: j, k

    do k = 1, n_output
      xist(k) = c_zero
      do j = 1, n
        p1 = abs(pqf(1, j) - spqf(1, output(k)))
        p2 = abs(pqf(2, j) - spqf(2, output(k)))
        if ((p1 + p2) < 0.000001_sp) then
          xist(k) = amplitude(j)
        end if
      end do
    end do
  end subroutine output_beam_amplitudes

  !> Amplitudes of the spherical waves incident on the atom at the origin of
  !! a Bravais layer, from the plane waves incident on the layer from both
  !! sides (legacy FINAL1).
  subroutine bravais_layer_amplitudes(alm, a0lm, aplus, aminus, cylm, &
                                      xodst, xevst, iplo, iple, lmax, &
                                      lmmax, lod, lev, nt, lx, aev, aod, &
                                      emach)
    !> Largest angular momentum, and (lmax + 1)**2.
    integer, intent(in) :: lmax, lmmax
    !> Number of (l, m) with odd and with even l + m.
    integer, intent(in) :: lod, lev
    !> Number of beams.
    integer, intent(in) :: nt
    !> Amplitudes including multiple scattering in the layer.
    complex(sp), intent(out) :: alm(lmmax)
    !> Amplitudes due to the plane waves alone.
    complex(sp), intent(out) :: a0lm(lmmax)
    !> Plane waves with positive and with negative k_z.
    complex(sp), intent(in) :: aplus(nt), aminus(nt)
    !> Spherical harmonics of the beams with positive k_z; (-1)**(l + m)
    !! times as much for negative k_z.
    complex(sp), intent(in) :: cylm(nt, lmmax)
    !> Transposes of the odd and even blocks of (1 - X); overwritten by
    !! their elimination.
    complex(sp), intent(inout) :: xodst(lod, lod), xevst(lev, lev)
    !> Row interchanges of the elimination.
    integer, intent(inout) :: iplo(lod), iple(lev)
    !> The order of the (l, m), even l + m first.
    integer, intent(in) :: lx(lmmax)
    !> Working space: even and odd parts.
    complex(sp), intent(out) :: aev(lev), aod(lod)
    !> Machine accuracy for the elimination.
    real(sp), intent(in) :: emach

    real(sp) :: pi_atan, al, am
    complex(sp) :: pre, atemp
    integer :: l, m, lm, lmm, ig, i

    pi_atan = 4.0_sp * atan(1.0_sp)

    ! The incident spherical waves produced by aplus and aminus.
    do l = 0, lmax
      do m = -l, l
        lm = (l + 1)**2 - l + m
        lmm = lm - 2 * m
        pre = 4.0_sp * pi_atan * (iu**l)
        al = ((-1.0_sp)**l)
        am = ((-1.0_sp)**m)
        a0lm(lm) = c_zero
        do ig = 1, nt
          atemp = pre * (am * aplus(ig) + al * aminus(ig)) * cylm(ig, lmm)
          a0lm(lm) = a0lm(lm) + atemp
        end do
      end do
    end do

    ! alm = (1 - X)**-T a0lm, separately for the even and odd parts.
    do i = 1, lev
      aev(i) = a0lm(lx(i))
    end do
    do i = lev + 1, lmmax
      aod(i - lev) = a0lm(lx(i))
    end do

    call eliminate(xodst, iplo, lod, emach)
    call eliminate(xevst, iple, lev, emach)
    call solve_eliminated(xodst, iplo, aod, lod)
    call solve_eliminated(xevst, iple, aev, lev)

    do i = 1, lev
      alm(lx(i)) = aev(i)
    end do
    do i = lev + 1, lmmax
      alm(lx(i)) = aod(i - lev)
    end do
  end subroutine bravais_layer_amplitudes

  !> Gaussian elimination with row interchanges, the first step of solving a
  !! linear system with solve_eliminated (legacy ZGE).
  subroutine eliminate(a, pivot, n, emach)
    !> Order of the matrix.
    integer, intent(in) :: n
    !> The matrix; overwritten by its triangularised form.
    complex(sp), intent(inout) :: a(n, n)
    !> Row interchanged with each row; the last element is not set.
    integer, intent(inout) :: pivot(n)
    !> Elements of at most this magnitude are not eliminated.
    real(sp), intent(in) :: emach

    complex(sp) :: yr, dum
    integer :: i, ii, in, j, k

    do ii = 2, n
      i = ii - 1
      yr = a(i, i)
      in = i
      do j = ii, n
        if (abs(yr) < abs(a(j, i))) then
          yr = a(j, i)
          in = j
        end if
      end do
      pivot(i) = in
      if (in /= i) then
        do j = i, n
          dum = a(i, j)
          a(i, j) = a(in, j)
          a(in, j) = dum
        end do
      end if
      if (abs(yr) <= emach) cycle
      do j = ii, n
        if (abs(a(j, i)) <= emach) cycle
        a(j, i) = a(j, i) / yr
        do k = ii, n
          a(j, k) = a(j, k) - a(i, k) * a(j, i)
        end do
      end do
    end do
  end subroutine eliminate

  !> Replaces x by x times the inverse of the matrix that eliminate
  !! triangularised, by back substitution (legacy ZTU).
  subroutine solve_eliminated(a, pivot, x, n)
    !> Order of the matrix.
    integer, intent(in) :: n
    !> The matrix and interchanges from eliminate.
    complex(sp), intent(in) :: a(n, n)
    integer, intent(in) :: pivot(n)
    !> Right-hand side; overwritten by the solution.
    complex(sp), intent(inout) :: x(n)

    complex(sp) :: z1
    integer :: i, i1, in, j, ni

    x(1) = x(1) / a(1, 1)
    do i = 2, n
      i1 = i - 1
      z1 = x(i)
      do j = 1, i1
        z1 = z1 - x(j) * a(j, i)
      end do
      x(i) = z1 / a(i, i)
    end do
    do ni = 2, n
      i = n - ni + 1
      i1 = i + 1
      z1 = x(i)
      do j = i1, n
        z1 = z1 - x(j) * a(j, i)
      end do
      in = pivot(i)
      if (i /= in) x(i) = x(in)
      x(in) = z1
    end do
  end subroutine solve_eliminated

  !> Amplitudes of the spherical waves incident on the atoms of one
  !! sublayer of a composite layer, from the plane waves incident on the
  !! layer from both sides (legacy FINALOV; P. Rous, modified by W. Oed).
  subroutine sublayer_amplitudes(tstore, alm, aplus, aminus, nt, nlayer, lmn, &
                                 lmmax, caf, lmax, lxm, point)
    !> Number of beams.
    integer, intent(in) :: nt
    !> Number of (l, m) of all sublayers, and of one.
    integer, intent(in) :: lmn, lmmax
    !> Largest angular momentum.
    integer, intent(in) :: lmax
    !> Wave field in the composite layer for unit incident plane waves, from
    !! above (1) and below (2), of composite_layer_matrices.
    complex(sp), intent(in) :: tstore(2, lmn, nt)
    !> The amplitudes.
    complex(sp), intent(out) :: alm(lmmax)
    !> Plane waves incident on the layer from both sides.
    complex(sp), intent(in) :: aplus(nt), aminus(nt)
    !> The sublayer.
    integer, intent(in) :: nlayer
    !> t-matrix of its atom per angular momentum.
    complex(sp), intent(in) :: caf(lmax + 1)
    !> Position in tstore of each (l, m).
    integer, intent(in) :: lxm(lmmax)
    !> Energy and imaginary potential.
    type(energy_point), intent(in) :: point

    complex(sp) :: ak, csum
    integer :: in, k, klm, l, m, jgp

    ak = -0.5_sp / sqrt(cmplx(2.0_sp * point%energy, &
                              -2.0_sp * point%imaginary_potential &
                              + kappa_offset, kind=sp))

    in = (nlayer - 1) * lmmax
    k = 0
    do l = 0, lmax
      do m = -l, l
        k = k + 1
        klm = lxm(k)
        csum = c_zero
        do jgp = 1, nt
          csum = csum + tstore(1, in + klm, jgp) * aplus(jgp) &
                 + tstore(2, in + klm, jgp) * aminus(jgp)
        end do
        ! Angular momenta with a negligible t-matrix give no amplitude.
        if (abs(caf(l + 1)) >= 1.0e-6_sp) then
          csum = (iu**l) * csum / (caf(l + 1) * ak)
        else
          csum = c_zero
        end if
        alm(k) = csum
      end do
    end do
  end subroutine sublayer_amplitudes

end module surface_amplitudes
