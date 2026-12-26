!> \file leed_input.f90
!! \brief Reader of the input of ref-calc, into the types of leed_types.
!!
!! Every routine takes the unit to read from, which the caller has opened.
!! Invalid input stops with a message on stderr and a non-zero exit code.

! read_input follows the legacy SUBROUTINE READIN, which read in
! most of the input for the LEED programs (lateral lattices, calculational
! features, beam list and phase shifts).
!   TST is read in F11.8 format (07/05/92). Phase shifts are output for the
!   first energy only. The number of elements and lmax + 1 are required for
!   the dimension of the phase shifts (07/05/92).

! read_geometry follows the legacy SUBROUTINE READGEO, which read structural
! (and some calculational) information for the reference surface in
! question.
! VB, 06/98

!> Reader of the input of ref-calc.
module leed_input
  use constants, only: bohr, hartree, pi
  use kinds, only: sp
  use leed_output
  use leed_types, only: beam_list, control, geometry, inner_potential, &
                        lattice, phase_shifts
  implicit none

  private

  public :: read_input, read_geometry, int_text

  !> Range of LMAX: at LMAX = 1 the legacy program is undefined; 18 is the
  !! largest LMAX for which the legacy Clebsch-Gordan tables existed.
  integer, parameter :: lmax_lowest = 2, lmax_highest = 18
  !> Allowed deviation from 0 of |a|/|b| - 1 and, from cos(2 pi/IDEG), of
  !! the cosine of the angle between the superlattice vectors a, b for
  !! IDEG > 2
  real(sp), parameter :: rotation_tolerance = 5.0e-3_sp
  !> Two sublattices whose phase factors differ by less (sum of the absolute
  !! values) are the same one. Duplicates differ only by rounding (below
  !! 5e-3); true sublattices of an elongated n x 1 cell differ by as little
  !! as 2 sin(pi/n), 0.042 at n = 149.
  real(sp), parameter :: same_sublattice_limit = 0.01_sp

contains

  !> Read the lattices, calculational features, beam list and phase shifts.
  !!
  !! The arrays are sized by the input: NL1 * NL2 beam sets, a beam list as
  !! long as those sets, NPUN output beams and phase shifts for NPSI
  !! energies, NEL elements and l = 0, ..., LMAX. IDEG, NL1, NL2, NPUN and
  !! NPSI are records of the input (IDEG, NL1 and NL2 after the
  !! inner-potential record, NPUN before the output beams, NPSI after
  !! IFORM). Lengths are converted from Angstrom to atomic units, angles
  !! from degrees to radian, the imaginary part of the inner potential from
  !! eV to Hartree (and made negative). The phase shifts are echoed for the
  !! first energy only.
  subroutine read_input(unit, out_unit, title, lat, ctrl, pot, vpi, ei, ef, &
                        de, beams, tst, theta, fi, iform, phase)
    !> Unit to read from
    integer, intent(in) :: unit
    !> Unit to echo the input to
    integer, intent(in) :: out_unit
    character(len=80), intent(out) :: title
    type(lattice), intent(out) :: lat
    type(control), intent(out) :: ctrl
    type(inner_potential), intent(out) :: pot
    !> Imaginary part of the inner potential; VPI
    real(sp), intent(out) :: vpi
    !> Initial energy, final energy and step; EI, EF, DE
    real(sp), intent(out) :: ei, ef, de
    type(beam_list), intent(out) :: beams
    !> Criterion for the selection of beams; TST
    real(sp), intent(out) :: tst
    !> Polar and azimuthal angle of incidence in radian; THETA, FI
    real(sp), intent(out) :: theta, fi
    !> Format of the tensor output; IFORM
    integer, intent(out) :: iform
    type(phase_shifts), intent(out) :: phase

    character(len=80) :: ps_comment, ps_title
    real(sp) :: atv, ase, workfn
    real(sp) :: sub_a(2, 2), super_a(2, 2), length(2), cosine
    integer :: psfmt, ps_lmax, nel, n_beams, n_output, n_energies
    integer :: record(3), n_cells
    integer :: i, j, k, kk, n_in_set, ienergy, iel, l

    read (unit, '(A80)') title
    call write_title(out_unit, title)

    read (unit, '(3F9.2)') ei, ef, de

    ! The two basis vectors of the substrate layer lattice, in terms of the
    ! planar cartesian Y- and Z-axes (the X-axis is perpendicular to the
    ! surface).
    read (unit, '(3F9.4)') (sub_a(i, 1), i=1, 2)
    read (unit, '(3F9.4)') (sub_a(i, 2), i=1, 2)
    call write_substrate_vectors(out_unit, sub_a(:, 1), sub_a(:, 2))
    sub_a = sub_a / bohr
    lat%substrate_vector = sub_a
    lat%substrate_area = abs(sub_a(1, 1) * sub_a(2, 2) &
                             - sub_a(2, 1) * sub_a(1, 2))
    atv = 2.0_sp * pi / lat%substrate_area
    ! Reciprocal-lattice basis vectors of the substrate
    lat%substrate_reciprocal(1, 1) = sub_a(2, 2) * atv
    lat%substrate_reciprocal(2, 1) = -sub_a(1, 2) * atv
    lat%substrate_reciprocal(1, 2) = -sub_a(2, 1) * atv
    lat%substrate_reciprocal(2, 2) = sub_a(1, 1) * atv

    ! The same for the superlattice of an overlayer
    read (unit, '(3F9.4)') (super_a(i, 1), i=1, 2)
    read (unit, '(3F9.4)') (super_a(i, 2), i=1, 2)
    call write_superlattice_vectors(out_unit, super_a(:, 1), super_a(:, 2))
    super_a = super_a / bohr
    lat%superlattice_vector = super_a
    lat%superlattice_area = abs(super_a(1, 1) * super_a(2, 2) &
                                - super_a(2, 1) * super_a(1, 2))
    atv = 2.0_sp * pi / lat%superlattice_area
    lat%superlattice_reciprocal(1, 1) = super_a(2, 2) * atv
    lat%superlattice_reciprocal(2, 1) = -super_a(1, 2) * atv
    lat%superlattice_reciprocal(1, 2) = -super_a(2, 1) * atv
    lat%superlattice_reciprocal(2, 2) = super_a(1, 1) * atv

    ! Imaginary part of the inner potential, and spacing between the
    ! surface (where muffin-tin constant and damping set in) and the
    ! top-layer nuclei, in Angstrom.
    read (unit, '(3F9.4)') vpi, ase, workfn
    call write_inner_potential(out_unit, vpi, ase, workfn)
    pot%surface_distance = ase / bohr
    pot%work_function = workfn
    vpi = -vpi / hartree
    pot%vpi_substrate = vpi
    pot%vpi_overlayer = vpi

    call read_integer_record(unit, "IDEG, NL1, NL2", record(1:3))
    lat%symmetry_degree = record(1)
    lat%repetitions = record(2:3)
    if (all(lat%symmetry_degree /= [2, 3, 4, 6])) then
      call stop_with_error("IDEG = " // int_text(lat%symmetry_degree) &
                           // " is not 2, 3, 4 or 6")
    end if
    call require_at_least("NL1", lat%repetitions(1), 1)
    call require_at_least("NL2", lat%repetitions(2), 1)
    n_cells = nint(lat%superlattice_area / lat%substrate_area)
    if (product(lat%repetitions) /= n_cells) then
      call stop_with_error("NL1*NL2 = " &
                           // int_text(product(lat%repetitions)) &
                           // " differs from the superlattice/substrate " &
                           // "area ratio " // int_text(n_cells))
    end if
    call require_distinct_sublattices(lat)
    ! a rotation by 360/IDEG must map one superlattice vector onto the other
    if (lat%symmetry_degree > 2) then
      length = norm2(super_a, dim=1)
      cosine = dot_product(super_a(:, 1), super_a(:, 2)) / product(length)
      if (abs(length(1) / length(2) - 1.0_sp) > rotation_tolerance &
          .or. abs(cosine - cos(2.0_sp * pi &
                                / real(lat%symmetry_degree, sp))) &
               > rotation_tolerance) then
        call stop_with_error("IDEG = " // int_text(lat%symmetry_degree) &
                             // " needs superlattice vectors of equal " &
                             // "length enclosing " &
                             // int_text(360 / lat%symmetry_degree) &
                             // " degrees")
      end if
    end if

    ! The beam sets, each as reciprocal-lattice vectors in terms of the
    ! substrate ones and with their symmetry codes. The total number of beams
    ! is known only after the last set, so the beam list grows as needed.
    allocate (beams%set_size(product(lat%repetitions)))
    call resize_beam_list(beams, 0)
    n_beams = 0
    do j = 1, size(beams%set_size)
      read (unit, '(15I5)') beams%set_size(j)
      n_in_set = beams%set_size(j)
      call require_at_least("Size of beam set " // int_text(j), n_in_set, 1)
      if (n_beams + n_in_set > size(beams%index, 2)) then
        call resize_beam_list(beams, max(2 * size(beams%index, 2), &
                                         n_beams + n_in_set))
      end if
      do k = 1, n_in_set
        kk = k + n_beams
        read (unit, '(2F10.5,4I3)') beams%index(1, kk), beams%index(2, kk), &
                                    (beams%symmetry(i, kk), i=1, 2)
        do i = 1, 2
          beams%momentum(i, kk) &
              = beams%index(1, kk) * lat%substrate_reciprocal(i, 1) &
                + beams%index(2, kk) * lat%substrate_reciprocal(i, 2)
        end do
      end do
      n_beams = n_beams + beams%set_size(j)
    end do
    call resize_beam_list(beams, n_beams)

    ! Criterion for the selection of beams: a beam may not decay to less
    ! than this fraction of its initial value travelling from any layer to
    ! the next.
    read (unit, '(1F11.8)') tst
    call write_beam_criterion(out_unit, tst)

    ! Beams for which intensities are output, as positions in the input list
    call read_integer_record(unit, "NPUN", record(1:1))
    n_output = record(1)
    call require_at_least("NPUN", n_output, 1)
    allocate (beams%output(n_output))
    read (unit, '(15I5)') (beams%output(k), k=1, n_output)
    do k = 1, n_output
      if (beams%output(k) < 1 .or. beams%output(k) > n_beams) then
        call stop_with_error("NPU entry " // int_text(k) // " = " &
                             // int_text(beams%output(k)) &
                             // " is outside the beam list of " &
                             // int_text(n_beams) // " beams")
      end if
    end do
    call write_output_beams(out_unit, beams%output)

    ! Direction of incidence (degrees)
    read (unit, '(2F9.4)') theta, fi
    call write_incidence(out_unit, theta, fi)
    theta = theta * pi / 180.0_sp
    fi = fi * pi / 180.0_sp

    ! Convergence criteria for layer doubling
    read (unit, '(F7.4)') ctrl%eps
    read (unit, '(26I3)') ctrl%liter
    call write_convergence(out_unit, ctrl%eps, ctrl%liter)

    read (unit, '(26I3)') ctrl%lmax
    if (ctrl%lmax < lmax_lowest .or. ctrl%lmax > lmax_highest) then
      call stop_with_error("LMAX = " // int_text(ctrl%lmax) &
                           // " is outside " // int_text(lmax_lowest) &
                           // " to " // int_text(lmax_highest))
    end if
    call write_lmax(out_unit, ctrl%lmax)

    call write_phase_shift_header(out_unit)
    read (unit, '(26I3)') psfmt
    call write_phase_shift_format(out_unit, psfmt)
    read (unit, '(26I3)') iform
    call write_iform(out_unit, iform)
    call read_integer_record(unit, "NPSI", record(1:1))
    n_energies = record(1)
    ! the interpolation reads two energies
    call require_at_least("NPSI", n_energies, 2)
    call write_inner_potential_header(out_unit)

    allocate (phase%energy(n_energies))

    select case (psfmt)
    case (1)
      read (unit, '(I3,1x,4F8.2)') nel, pot%c(4), pot%c(1), pot%c(2), pot%c(3)
      call require_at_least("NEL", nel, 1)
      allocate (phase%value(n_energies, nel, ctrl%lmax + 1))
      call write_phase_shift_coefficients(out_unit, pot%c(1:4))

      ! Energies (Hartree) at which phase shifts are input, and the phase
      ! shifts (radian). Linear interpolation occurs for energies between
      ! the tabulated ones (and linear extrapolation above the highest).
      do ienergy = 1, n_energies
        read (unit, '(F7.4)') phase%energy(ienergy)
        do iel = 1, nel
          read (unit, '(10F7.4)') (phase%value(ienergy, iel, l), &
                                   l=1, ctrl%lmax + 1)
          if (ctrl%lmax < 10) read (unit, *)
        end do
      end do

    case (2)
      read (unit, '(26I3)') nel
      call require_at_least("NEL", nel, 1)
      allocate (phase%value(n_energies, nel, ctrl%lmax + 1))

      read (unit, '(1A8,1A70)') ps_comment, ps_title
      call write_phase_shift_file_title(out_unit, ps_title)
      read (unit, '(3x,I3,2x,F6.2,1x,4F7.2,2x,F7.2,3F8.4)') ps_lmax, &
          pot%em, pot%c
      if (pot%em < 0.0_sp) then
        call stop_with_error("EM = " // real_text(pot%em) // " is negative")
      end if
      call write_phase_shift_parameters(out_unit, pot%em, pot%c)

      do iel = 1, nel
        read (unit, *)
        read (unit, *)
        do ienergy = 1, n_energies
          read (unit, '(F8.3,20F8.4)') phase%energy(ienergy), &
              (phase%value(ienergy, iel, l), l=1, ctrl%lmax + 1)
          phase%energy(ienergy) = phase%energy(ienergy) / hartree
        end do
      end do

    case default
      call stop_with_error("Phaseshift format incorrectly assigned!")
    end select

    do iel = 1, nel
      call write_first_phase_shifts(out_unit, iel, phase%energy(1), &
                                    phase%value(1, iel, :))
    end do
    call write_end_of_input(out_unit)
  end subroutine read_input

  !> Stop if two of the NL1 * NL2 sublattices i * a + j * b (a, b the
  !! substrate vectors, i < NL1, j < NL2) have the same phase factors for the
  !! superlattice reciprocal vectors, as when NL1 and NL2 are exchanged.
  subroutine require_distinct_sublattices(lat)
    !> Lattices; uses substrate_vector, superlattice_reciprocal and
    !! repetitions
    type(lattice), intent(in) :: lat

    integer :: i, j, k
    real(sp) :: d(2)
    complex(sp) :: phase(2)

    ! Two sublattices differ by the phase factors of their difference vector,
    ! so every difference is checked once: i >= 0, and j > 0 where i = 0.
    do i = 0, lat%repetitions(1) - 1
      do j = 1 - lat%repetitions(2), lat%repetitions(2) - 1
        if (i == 0 .and. j <= 0) cycle
        d = real(i, sp) * lat%substrate_vector(:, 1) &
            + real(j, sp) * lat%substrate_vector(:, 2)
        do k = 1, 2
          phase(k) = exp(cmplx(0.0_sp, dot_product( &
                               d, lat%superlattice_reciprocal(:, k)), sp))
        end do
        if (sum(abs(phase - 1.0_sp)) < same_sublattice_limit) then
          call stop_with_error("NL1 = " // int_text(lat%repetitions(1)) &
                               // ", NL2 = " &
                               // int_text(lat%repetitions(2)) &
                               // " give the same sublattice twice")
        end if
      end do
    end do
  end subroutine require_distinct_sublattices

  !> Read the structural information for the reference calculation.
  !!
  !! The arrays are sized by the counts in the input, which also returns the
  !! numbers of Bravais and composite layer types and the largest number of
  !! subplanes. The first line of each block of the input is a header and
  !! skipped. Lengths are converted from Angstrom to atomic units. The
  !! stacked layers are read from the lowest (index NSTACK) to the top one
  !! (index 1). No further layer record may follow the NSTACK layers.
  subroutine read_geometry(unit, out_unit, n_elements, n_sublattices, geom)
    !> Unit to read from
    integer, intent(in) :: unit
    !> Unit to echo the tensor-output choices to
    integer, intent(in) :: out_unit
    !> Number of elements in the phase shifts; NEL
    integer, intent(in) :: n_elements
    !> Number of superlattice sublattices in the substrate lattice; NL
    integer, intent(in) :: n_sublattices
    type(geometry), intent(out) :: geom

    integer :: n_sites, n_layer_types, n_stack
    integer :: isite, iel, iltype, isub, ipos, istack, i
    integer :: ios, first_field
    character(len=256) :: line

    ! First, read information for different atom types (distinguished by
    ! element, vibrational amplitude, and stoichiometry).
    read (unit, *)
    read (unit, *)
    read (unit, *)

    read (unit, '(I3)') n_sites
    call require_at_least("NSITE", n_sites, 1)

    allocate (geom%sites%concentration(n_sites, n_elements))
    allocate (geom%sites%vibration_amplitude(n_sites, n_elements))
    do isite = 1, n_sites
      read (unit, *)
      do iel = 1, n_elements
        ! AMI: note change F7.4 -> F9.4 in v1.71 by LH
        read (unit, '(2F9.4)') geom%sites%concentration(isite, iel), &
                               geom%sites%vibration_amplitude(isite, iel)
        geom%sites%vibration_amplitude(isite, iel) &
            = geom%sites%vibration_amplitude(isite, iel) / bohr
      end do
    end do

    ! Next, read information on different layer types to be included.
    read (unit, *)
    read (unit, *)
    read (unit, *)
    read (unit, '(I3)') n_layer_types
    call require_at_least("NLTYPE", n_layer_types, 1)
    allocate (geom%layer_types(n_layer_types))

    do iltype = 1, n_layer_types
      associate (layer => geom%layer_types(iltype))
        read (unit, *)
        read (unit, '(I3)') layer%lattice
        if (layer%lattice /= 1 .and. layer%lattice /= 2) then
          call stop_with_error("Lattice code LAY of layer type " &
                               // int_text(iltype) // " = " &
                               // int_text(layer%lattice) // " is not 1 or 2")
        end if
        read (unit, '(I3)') layer%n_subplanes

        if (layer%n_subplanes <= 0) then
          call stop_with_error("Number of subplanes in layer type " &
                               // int_text(iltype) &
                               // " less than 1 ? - please correct!")
        end if
        geom%max_subplanes = max(geom%max_subplanes, layer%n_subplanes)

        if (layer%n_subplanes == 1) then
          geom%n_bravais = geom%n_bravais + 1
          layer%bravais_index = geom%n_bravais
          layer%composite_index = 0
        else
          geom%n_composite = geom%n_composite + 1
          layer%composite_index = geom%n_composite
          layer%bravais_index = 0
        end if

        allocate (layer%site_type(layer%n_subplanes))
        allocate (layer%subplane_position(3, layer%n_subplanes))

        do isub = 1, layer%n_subplanes
          ! used to be 3F7.4 pre v1.7
          read (unit, '(I3,3F9.4)') layer%site_type(isub), &
              (layer%subplane_position(ipos, isub), ipos=1, 3)

          if (layer%site_type(isub) < 1 .or. layer%site_type(isub) > n_sites) then
            call stop_with_error("Site type " // int_text(layer%site_type(isub)) &
                                 // " in sublayer " // int_text(isub) &
                                 // " of layer " // int_text(iltype) &
                                 // ": No such site defined - please correct!")
          end if

          do ipos = 1, 3
            layer%subplane_position(ipos, isub) &
                = layer%subplane_position(ipos, isub) / bohr
          end do
        end do

        ! Dead check, kept as in the legacy code: after the loop above isub
        ! is n_subplanes + 1 >= 2, so it never fires.
        if (isub == 1 .and. any(layer%subplane_position(:, 1) /= 0.0_sp)) then
          call stop_with_error("For a Bravais layer, a subplane position " &
                               // "makes no sense and should be (0,0,0). " &
                               // "To make sure, please correct.")
        end if
      end associate
    end do

    ! Now gather info for layer doubling.
    read (unit, *)
    read (unit, *)
    read (unit, *)

    read (unit, '(I3)') geom%bulk_slab

    if (geom%bulk_slab == 0) then
      ! ASA is the substrate interlayer vector (linking reference points
      ! on successive layers) (Angstrom). Used to be 3F7.4 pre v1.7.
      read (unit, '(3F9.4)') (geom%bulk_unit_vector(i), i=1, 3)
      read (unit, '(I3)') geom%bulk_top_layer
      read (unit, '(I3)') geom%bulk_bottom_layer
      read (unit, '(3F9.4)') (geom%bulk_internal_vector(i), i=1, 3)

      if (geom%bulk_top_layer < 1 .or. geom%bulk_top_layer > n_layer_types) then
        call stop_with_error("Top bulk layer is illegal layer type. " &
                             // "Please correct.")
      end if

      if (geom%bulk_bottom_layer < 1 &
          .or. geom%bulk_bottom_layer > n_layer_types) then
        call stop_with_error("Bottom bulk layer is illegal layer type. " &
                             // "Please correct.")
      end if

      do i = 1, 3
        geom%bulk_unit_vector(i) = geom%bulk_unit_vector(i) / bohr
        geom%bulk_internal_vector(i) = geom%bulk_internal_vector(i) / bohr
      end do

      geom%min_distance_vector(1) = geom%bulk_internal_vector(1)

    else if (geom%bulk_slab == 1) then
      call write_no_bulk_calculation(out_unit)
      read (unit, *)
      read (unit, *)
      read (unit, *)
      read (unit, *)
    else
      call stop_with_error("TSLAB should be 0 or 1 - please correct!")
    end if

    ! Next, read info for layer stacking.
    read (unit, *)
    read (unit, *)
    read (unit, *)

    read (unit, '(I3)') n_stack
    call require_at_least("NSTACK", n_stack, 1)

    allocate (geom%stack(n_stack))

    do istack = n_stack, 1, -1
      associate (layer => geom%stack(istack))
        ! used to be 3F7.4 pre v1.7
        read (unit, '(I3,3F9.4)') layer%layer_type, (layer%distance(i), i=1, 3)

        if (layer%layer_type < 1 .or. layer%layer_type > n_layer_types) then
          call stop_with_error("Stacked layer number " // int_text(istack) &
                               // " has illegal layer type. Please correct.")
        end if

        do ipos = 1, 3
          layer%distance(ipos) = layer%distance(ipos) / bohr
        end do

        if (abs(layer%distance(1)) <= geom%min_distance_vector(1)) then
          geom%min_distance_vector(1) = layer%distance(1)
        end if

        read (unit, '(I3)') layer%tensor_output

        if (layer%tensor_output == 0) then
          call write_tensor_not_required(out_unit, istack)
        else if (layer%tensor_output == 1) then
          if (n_sublattices > 1 &
              .and. geom%layer_types(layer%layer_type)%lattice == 2) then
            call stop_with_error("In the presence of a non-trivial " &
                                 // "superlattice, Tensor LEED is currently " &
                                 // "not possible for a substrate type layer.")
          end if

          call write_tensor_required(out_unit, istack)

          allocate (layer%tensor_file( &
                    geom%layer_types(layer%layer_type)%n_subplanes))
          do isub = 1, geom%layer_types(layer%layer_type)%n_subplanes
            read (unit, '(A20)') layer%tensor_file(isub)
            call write_tensor_file(out_unit, istack, isub, &
                                   layer%tensor_file(isub))
          end do
        else
          call stop_with_error("Tensor LEED flag for layer " &
                               // int_text(istack) &
                               // " not 0 or 1 - please correct!")
        end if
      end associate
    end do

    ! Only comment lines may follow; a further layer record starts with its
    ! layer type, a non-zero integer in the first three columns.
    do
      read (unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      read (line, '(I3)', iostat=ios) first_field
      if (ios == 0 .and. first_field /= 0) then
        call stop_with_error("NSTACK = " // int_text(n_stack) &
                             // ": records follow the last of the stacked " &
                             // "layers")
      end if
    end do
  end subroutine read_geometry

  !> Give the beam list arrays room for n_beams beams, keeping the beams
  !! that fit.
  subroutine resize_beam_list(beams, n_beams)
    type(beam_list), intent(inout) :: beams
    integer, intent(in) :: n_beams

    real(sp), allocatable :: index(:, :), momentum(:, :)
    integer, allocatable :: symmetry(:, :)
    integer :: n_kept

    allocate (index(2, n_beams), momentum(2, n_beams), symmetry(2, n_beams))
    if (allocated(beams%index)) then
      n_kept = min(n_beams, size(beams%index, 2))
      index(:, :n_kept) = beams%index(:, :n_kept)
      momentum(:, :n_kept) = beams%momentum(:, :n_kept)
      symmetry(:, :n_kept) = beams%symmetry(:, :n_kept)
    end if
    call move_alloc(index, beams%index)
    call move_alloc(momentum, beams%momentum)
    call move_alloc(symmetry, beams%symmetry)
  end subroutine resize_beam_list

  !> Read a record of integers: one line, parsed list-directed.
  !!
  !! The values are taken from this line only, in any field width and
  !! separated by blanks or commas; text may follow them. A line with fewer
  !! values, or with text in place of a value, stops the program with a
  !! message naming the record.
  subroutine read_integer_record(unit, names, values)
    !> Unit to read from
    integer, intent(in) :: unit
    !> Names of the values, for the message
    character(len=*), intent(in) :: names
    !> Values of the record
    integer, intent(out) :: values(:)

    !> Marks a value the line does not set (a list-directed read stops at a
    !> slash and leaves the remaining values unchanged).
    integer, parameter :: unset = -huge(0)
    character(len=256) :: line
    integer :: ios

    read (unit, '(A)', iostat=ios) line
    if (ios /= 0) then
      call stop_with_error("The record of " // names // " is missing")
    end if
    values = unset
    read (line, *, iostat=ios) values
    if (ios /= 0 .or. any(values == unset)) then
      call stop_with_error("The record of " // names // " needs " &
                           // int_text(size(values)) &
                           // " integer(s), found: " // trim(line))
    end if
  end subroutine read_integer_record

  !> Stop with a message naming the quantity unless value is at least minimum.
  subroutine require_at_least(name, value, minimum)
    character(len=*), intent(in) :: name
    integer, intent(in) :: value, minimum

    if (value < minimum) then
      call stop_with_error(name // " = " // int_text(value) &
                           // " is less than " // int_text(minimum))
    end if
  end subroutine require_at_least

  !> The integer as text, without blanks.
  function int_text(value) result(text)
    integer, intent(in) :: value
    character(len=:), allocatable :: text

    character(len=16) :: buffer

    write (buffer, '(I0)') value
    text = trim(buffer)
  end function int_text

  !> The real as text with four significant digits, without blanks.
  function real_text(value) result(text)
    real(sp), intent(in) :: value
    character(len=:), allocatable :: text

    character(len=16) :: buffer

    write (buffer, '(g0.4)') value
    text = trim(buffer)
  end function real_text
end module leed_input
