!> \file beam_selection.f90
!! \brief Selection of the beams in use at an energy.
!!
!! Each routine keeps the precision of every quantity of the legacy routine
!! it follows, and its results are bit-for-bit those of the legacy code
!! (tests/tier1/test_refcalc_routines.py).

!> Beams in use at an energy, and what the loop over the exit beams of the
!! tensor calculation has to compute for each of them.
module beam_selection
  use kinds, only: sp
  use leed_output, only: write_incident_beam, write_exit_beam_propagates, &
                         write_exit_beam_unknown, write_exit_beam_known, &
                         write_exit_beam_evanescent
  use leed_types, only: energy_point, lattice
  implicit none

  private

  public :: select_beams, prepare_exit_beam, exit_beam_index

contains

  !> Selects the beams of the input beam list that are needed at the current
  !! energy (legacy BEAMS).
  !!
  !! A beam is needed if its out-of-plane wave vector is real or has an
  !! imaginary part not larger than sqrt(tst), i.e., if it is not evanescent
  !! beyond the limit tst, which must already include the interlayer spacing.
  !! The selected beams of each beam set are stored one after the other in
  !! pq and pqf. The positions of the beams to be output are translated into
  !! positions in the selected list (0 for a beam that is not selected).
  !!
  !! The dummies are explicitly shaped like those of the legacy routine; the
  !! actual arrays of the driver are larger than the beam list, and their
  !! leading part is passed.
  subroutine select_beams(knbs, knb, spq, spqf, knt, npu, npun, ak2, ak3, e, &
                          tst, nb, pq, pqf, npuc, mpu, nt, np)
    !> Number of input beam sets.
    integer, intent(in) :: knbs
    !> Number of beams in each input beam set.
    integer, intent(in) :: knb(knbs)
    !> Total number of input beams.
    integer, intent(in) :: knt
    !> Input beams in atomic units (reciprocal lattice vectors G).
    real(sp), intent(in) :: spq(2, knt)
    !> Input beams in units of the reciprocal substrate vectors.
    real(sp), intent(in) :: spqf(2, knt)
    !> Number of beams of which intensities are output.
    integer, intent(in) :: npun
    !> Positions in the input beam list of the beams to be output.
    integer, intent(in) :: npu(npun)
    !> Components of the incident wave vector parallel to the surface.
    real(sp), intent(in) :: ak2, ak3
    !> Current energy.
    real(sp), intent(in) :: e
    !> Criterion for the selection of beams.
    real(sp), intent(in) :: tst
    !> Number of selected beams in each beam set.
    integer, intent(out) :: nb(knbs)
    !> Selected beams, as spq; only the first nt are set.
    real(sp), intent(inout) :: pq(2, knt)
    !> Selected beams, as spqf; only the first nt are set.
    real(sp), intent(inout) :: pqf(2, knt)
    !> Position in the selected list of the beams to be output; 0 for a beam
    !! that is not selected. Only the first mpu are set.
    integer, intent(inout) :: npuc(npun)
    !> Number of beams to be output that were reached in the input list.
    integer, intent(out) :: mpu
    !> Total number of selected beams.
    integer, intent(out) :: nt
    !> Largest number of beams selected in any of the beam sets.
    integer, intent(out) :: np

    integer :: knbj, j, n, k, kk, mpu1, i

    knbj = 0
    nt = 0
    np = 0
    mpu = 0
    do j = 1, knbs
      n = knb(j)
      nb(j) = 0
      do k = 1, n
        kk = k + knbj
        mpu1 = mpu + 1
        ! Fortran conditions are not evaluated lazily: npu(mpu1) is only
        ! read once mpu1 <= npun is known
        if (mpu1 <= npun) then
          if (kk == npu(mpu1)) then
            mpu = mpu + 1
            npuc(mpu) = 0
          end if
        end if
        ! beam propagates
        if (2.0_sp * e - (ak2 + spq(1, kk))**2 - (ak3 + spq(2, kk))**2 &
            >= -tst) then
          nb(j) = nb(j) + 1
          nt = nt + 1
          if (mpu1 <= npun) then
            if (kk == npu(mpu1)) npuc(mpu) = nt
          end if
          do i = 1, 2
            pq(i, nt) = spq(i, kk)
            pqf(i, nt) = spqf(i, kk)
          end do
        end if
      end do
      knbj = knbj + knb(j)
      np = max(np, nb(j))
    end do
  end subroutine select_beams

  !> Determines what has to be computed for the beam nexit of the loop over
  !! the beams of the tensor calculation (legacy DECIDE): nexit = 0 is the
  !! incident beam, nexit > 0 is the exit beam nexit, reversed.
  !!
  !! The incident beam is computed in full. An exit beam that cannot
  !! propagate in vacuum is skipped. Otherwise the layer matrices computed
  !! last are reused if the beam differs from the one they were computed for
  !! by a reciprocal vector of the superlattice, except for the first exit
  !! beam at oblique incidence; else they have to be computed again, with
  !! this beam as the incident one.
  subroutine prepare_exit_beam(point, nexit, ak2, ak3, k_squared, ak2m, &
                               ak3m, n_exit, lat, shift1, shift2, known, &
                               emerges, log_unit)
    !> Energy, imaginary potential, and parallel momentum of the beam for
    !! which the layer matrices are computed. The momentum is set if the
    !! matrices are to be computed for this beam, and left as it is if they
    !! are known or the beam is skipped.
    type(energy_point), intent(inout) :: point
    !> Number of the beam.
    integer, intent(in) :: nexit
    !> Components of the parallel momentum of the incident beam.
    real(sp), intent(in) :: ak2, ak3
    !> Square of the momentum of a beam in vacuum.
    real(sp), intent(in) :: k_squared
    !> Number of exit beams.
    integer, intent(in) :: n_exit
    !> Parallel momentum of the reversed exit beams.
    real(sp), intent(in) :: ak2m(n_exit), ak3m(n_exit)
    !> The lattices; the reciprocal vectors of the superlattice are used.
    type(lattice), intent(in) :: lat
    !> Parallel momentum of the beam relative to the one for which the layer
    !! matrices were computed; left as it is if the beam is skipped.
    real(sp), intent(inout) :: shift1, shift2
    !> Whether the layer matrices are known from an earlier beam.
    logical, intent(out) :: known
    !> Whether the beam propagates in vacuum.
    logical, intent(out) :: emerges
    !> Unit of the log.
    integer, intent(in) :: log_unit

    real(sp) :: rbr1(2), rbr2(2), det1, det2

    if (nexit == 0) then
      emerges = .true.
      known = .false.
      shift1 = 0.0_sp
      shift2 = 0.0_sp
      point%k_parallel(1) = ak2
      point%k_parallel(2) = ak3
      call write_incident_beam(log_unit)
    else if (k_squared - ak2m(nexit)**2.0_sp - ak3m(nexit)**2.0_sp &
             > 0.0_sp) then
      emerges = .true.
      call write_exit_beam_propagates(log_unit, nexit)

      ! Coordinates of the momentum difference in the reciprocal vectors of
      ! the superlattice; the distance to the next integer below is zero if
      ! the beams differ by a reciprocal vector. A beam that is not in the
      ! reference structure is not implemented.
      rbr1 = lat%superlattice_reciprocal(:, 1)
      rbr2 = lat%superlattice_reciprocal(:, 2)
      det1 = (point%k_parallel(1) - ak2m(nexit)) * rbr2(2) &
             - (point%k_parallel(2) - ak3m(nexit)) * rbr2(1)
      det2 = (point%k_parallel(2) - ak3m(nexit)) * rbr1(1) &
             - (point%k_parallel(1) - ak2m(nexit)) * rbr1(2)

      det1 = det1 / (rbr1(1) * rbr2(2) - rbr1(2) * rbr2(1))
      det2 = det2 / (rbr1(1) * rbr2(2) - rbr1(2) * rbr2(1))

      det1 = abs(abs(det1) - real(int(abs(det1) + 1.0e-3_sp), sp))
      det2 = abs(abs(det2) - real(int(abs(det2) + 1.0e-3_sp), sp))

      if (det1 > 1.0e-3_sp .or. det2 > 1.0e-3_sp .or. &
          (nexit == 1 .and. (ak2 /= 0.0_sp .or. ak3 /= 0.0_sp))) then
        known = .false.
        point%k_parallel(1) = ak2m(nexit)
        point%k_parallel(2) = ak3m(nexit)
        shift1 = 0.0_sp
        shift2 = 0.0_sp
        call write_exit_beam_unknown(log_unit)
      else
        known = .true.
        shift1 = point%k_parallel(1) - ak2m(nexit)
        shift2 = point%k_parallel(2) - ak3m(nexit)
        call write_exit_beam_known(log_unit)
      end if
    else
      emerges = .false.
      known = .false.
      call write_exit_beam_evanescent(log_unit, nexit)
    end if
  end subroutine prepare_exit_beam

  !> Index in the beam set in use of the exit beam: the first beam whose
  !! momentum pq cancels (psq1, psq2) to within 1e-5 in both components.
  !! Stops the program if there is none.
  integer function exit_beam_index(n, pq, psq1, psq2)
    !> Number of beams in use.
    integer, intent(in) :: n
    !> The beams in atomic units.
    real(sp), intent(in) :: pq(2, n)
    !> Lateral momentum of the current beam relative to the incident one.
    real(sp), intent(in) :: psq1, psq2

    integer :: i

    do i = 1, n
      if ((abs(psq1 + pq(1, i)) < 1.0e-5_sp) .and. &
          (abs(psq2 + pq(2, i)) < 1.0e-5_sp)) then
        exit_beam_index = i
        return
      end if
    end do
    stop 'BEAM NOT IN OUTPUT BEAMSET'
  end function exit_beam_index
end module beam_selection
