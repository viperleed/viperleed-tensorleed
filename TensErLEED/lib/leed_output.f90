!> \file leed_output.f90
!! \brief Writer of ref-calc: messages of the input reader and of the loop
!! over the exit beams, the spectra fd.out and amp.out, and the tensor files.
!!
!! Every routine takes the unit to write to. open_tensor_file opens the unit
!! of a tensor file; all other units are opened by the caller.
!!
!! The tensor files are formatted, or unformatted if iform = 0.

!> Output of ref-calc.
module leed_output
  use, intrinsic :: iso_fortran_env, only: error_unit
  use kinds, only: sp
  use leed_types, only: beam_list
  implicit none

  private

  public :: stop_with_error
  public :: write_no_bulk_calculation, write_tensor_not_required
  public :: write_tensor_required, write_tensor_file
  public :: write_title, write_substrate_vectors, write_superlattice_vectors
  public :: write_inner_potential, write_beam_criterion, write_output_beams
  public :: write_incidence, write_convergence, write_lmax
  public :: write_phase_shift_format, write_iform, write_phase_shift_header
  public :: write_inner_potential_header, write_phase_shift_coefficients
  public :: write_phase_shift_file_title, write_phase_shift_parameters
  public :: write_first_phase_shifts, write_end_of_input
  public :: write_incident_beam, write_exit_beam_propagates
  public :: write_exit_beam_unknown, write_exit_beam_known
  public :: write_exit_beam_evanescent
  public :: write_spectrum_header, write_intensities, write_beam_amplitudes
  public :: open_tensor_file, write_tensor_energy, write_tensor_amplitudes
  public :: write_tensor_delimiter

contains

  !> Write message on stderr, ahead of the text of the stop, and stop with a
  !> non-zero exit code.
  subroutine stop_with_error(message)
    character(len=*), intent(in) :: message

    write (error_unit, '(a)') 'ref-calc: ' // message
    flush (error_unit)
    error stop 1
  end subroutine stop_with_error

  !> Echo that the input requires no bulk calculation.
  subroutine write_no_bulk_calculation(unit)
    integer, intent(in) :: unit

    write (unit, *) "No bulk calculation by subref required!"
  end subroutine write_no_bulk_calculation

  !> Echo that no tensor output is required for a stacked layer.
  subroutine write_tensor_not_required(unit, istack)
    integer, intent(in) :: unit
    integer, intent(in) :: istack  !< stacked layer number

    write (unit, *) "Tensor output for layer no. ", istack, &
                    " not required."
  end subroutine write_tensor_not_required

  !> Echo that tensor output is required for a stacked layer.
  subroutine write_tensor_required(unit, istack)
    integer, intent(in) :: unit
    integer, intent(in) :: istack  !< stacked layer number

    write (unit, *) "Tensor output for layer no. ", istack, &
                    " required. Filename(s): "
  end subroutine write_tensor_required

  !> Echo the tensor file of one subplane of a stacked layer.
  subroutine write_tensor_file(unit, istack, isub, filename)
    integer, intent(in) :: unit
    integer, intent(in) :: istack  !< stacked layer number
    integer, intent(in) :: isub  !< subplane number
    character(len=*), intent(in) :: filename

    write (unit, *) "Layer ", istack, ", subplane ", isub, ": ", filename
  end subroutine write_tensor_file

  !> Echo the title of the calculation.
  subroutine write_title(unit, title)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: title

    write (unit, *) title
  end subroutine write_title

  !> Echo the substrate lattice vectors, in Angstrom.
  subroutine write_substrate_vectors(unit, a1, a2)
    integer, intent(in) :: unit
    real(sp), intent(in) :: a1(2), a2(2)

    write (unit, '(" SURF VECS",2(5X,2F9.4))') a1
    write (unit, '(15X,2F9.4)') a2
  end subroutine write_substrate_vectors

  !> Echo the header of the surface parameters and the superlattice
  !! vectors, in Angstrom.
  subroutine write_superlattice_vectors(unit, a1, a2)
    integer, intent(in) :: unit
    real(sp), intent(in) :: a1(2), a2(2)

    write (unit, '(" PARAMETERS FOR SURFACE ")')
    write (unit, '(" SURF VECS",2(5X,2F9.4))') a1
    write (unit, '(15X,2F9.4)') a2
  end subroutine write_superlattice_vectors

  !> Echo imaginary part of the inner potential, surface distance (both as
  !! read) and the work function.
  subroutine write_inner_potential(unit, vpi, ase, workfn)
    integer, intent(in) :: unit
    real(sp), intent(in) :: vpi, ase, workfn

    write (unit, '(" VPI =",F7.4,"    ASE = ",F7.4,"    WORKFN = ",F7.4)') &
      vpi, ase, workfn
  end subroutine write_inner_potential

  !> Echo the criterion for the selection of beams.
  subroutine write_beam_criterion(unit, tst)
    integer, intent(in) :: unit
    real(sp), intent(in) :: tst

    write (unit, '(" TST = ",1F11.8)') tst
  end subroutine write_beam_criterion

  !> Echo the beams to be output.
  subroutine write_output_beams(unit, beams)
    integer, intent(in) :: unit
    integer, intent(in) :: beams(:)

    write (unit, '(" PUNCHED BEAMS   ",15I5)') beams
  end subroutine write_output_beams

  !> Echo the direction of incidence, in degrees.
  subroutine write_incidence(unit, theta, fi)
    integer, intent(in) :: unit
    real(sp), intent(in) :: theta, fi

    write (unit, '(" THETA  FI = ",2F7.2)') theta, fi
  end subroutine write_incidence

  !> Echo the convergence criteria of the layer doubling.
  subroutine write_convergence(unit, eps, liter)
    integer, intent(in) :: unit
    real(sp), intent(in) :: eps
    integer, intent(in) :: liter

    write (unit, '(" EPS = ",1F7.4,"  LITER = ",1I3)') eps, liter
  end subroutine write_convergence

  !> Echo the highest angular momentum.
  subroutine write_lmax(unit, lmax)
    integer, intent(in) :: unit
    integer, intent(in) :: lmax

    write (unit, '(" LMAX = ",1I3)') lmax
  end subroutine write_lmax

  !> Echo the header of the phase-shift block.
  subroutine write_phase_shift_header(unit)
    integer, intent(in) :: unit

    write (unit, '(" PHASE SHIFTS")')
  end subroutine write_phase_shift_header

  !> Echo the format of the phase-shift file.
  subroutine write_phase_shift_format(unit, psfmt)
    integer, intent(in) :: unit
    integer, intent(in) :: psfmt

    write (unit, '('' PHASESHIFT FORMAT IS'',I3)') psfmt
  end subroutine write_phase_shift_format

  !> Echo the format of the tensor output.
  subroutine write_iform(unit, iform)
    integer, intent(in) :: unit
    integer, intent(in) :: iform

    write (unit, *) 'IFORM = ', iform
  end subroutine write_iform

  !> Echo the header of the parameters for the inner potential.
  subroutine write_inner_potential_header(unit)
    integer, intent(in) :: unit

    write (unit, '(" PARAMETERS FOR INNER POTENTIAL")')
  end subroutine write_inner_potential_header

  !> Echo the inner-potential coefficients of a phase-shift file of format 1.
  subroutine write_phase_shift_coefficients(unit, c)
    integer, intent(in) :: unit
    real(sp), intent(in) :: c(4)

    write (unit, *) "   C1      C2      C3      C4   "
    write (unit, '(4F8.2)') c
  end subroutine write_phase_shift_coefficients

  !> Echo the title line of a phase-shift file of format 2.
  subroutine write_phase_shift_file_title(unit, title)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: title

    write (unit, '(A70)') title
  end subroutine write_phase_shift_file_title

  !> Echo the inner-potential parameters of a phase-shift file of format 2.
  subroutine write_phase_shift_parameters(unit, em, c)
    integer, intent(in) :: unit
    real(sp), intent(in) :: em, c(8)

    write (unit, '(F6.2,1x,4F7.2,2x,F7.2,3F8.4)') em, c
  end subroutine write_phase_shift_parameters

  !> Echo the phase shifts at the first energy for one element.
  subroutine write_first_phase_shifts(unit, ielement, energy, phase)
    integer, intent(in) :: unit
    integer, intent(in) :: ielement
    real(sp), intent(in) :: energy
    real(sp), intent(in) :: phase(:)

    write (unit, '(" 1st ENERGY FOR ELEMENT/SITE:",I3)') ielement
    write (unit, '(" E = ",1F7.4,3X,20F8.4)') energy, phase
  end subroutine write_first_phase_shifts

  !> Write the empty lines that close the echo of the input.
  subroutine write_end_of_input(unit)
    integer, intent(in) :: unit

    write (unit, '(/)')
  end subroutine write_end_of_input

  !> Log that the computation for the incident beam starts.
  subroutine write_incident_beam(unit)
    integer, intent(in) :: unit

    write (unit, *) "Computation for incident beam started."
  end subroutine write_incident_beam

  !> Log that an exit beam of the tensor calculation propagates in vacuum.
  subroutine write_exit_beam_propagates(unit, nexit)
    integer, intent(in) :: unit
    integer, intent(in) :: nexit  !< number of the exit beam

    write (unit, *) "Beam NEXIT = ", nexit, " can propagate in vacuum", &
                    " - computation required."
  end subroutine write_exit_beam_propagates

  !> Log that the layer matrices have to be computed for the exit beam.
  subroutine write_exit_beam_unknown(unit)
    integer, intent(in) :: unit

    write (unit, *) "Scattering matrices not yet known", &
                    " - recompute entire scattering."
  end subroutine write_exit_beam_unknown

  !> Log that the layer matrices of an earlier beam serve the exit beam.
  subroutine write_exit_beam_known(unit)
    integer, intent(in) :: unit

    write (unit, *) "Scattering matrices known from previous beams", &
                    " - only compute incoming amplitudes."
  end subroutine write_exit_beam_known

  !> Log that an exit beam is skipped.
  subroutine write_exit_beam_evanescent(unit, nexit)
    integer, intent(in) :: unit
    integer, intent(in) :: nexit  !< number of the exit beam

    write (unit, *) "Beam NEXIT = ", nexit, " can't propagate at ", &
                    "current energy - skip computation."
  end subroutine write_exit_beam_evanescent

  !> Write the header of fd.out and amp.out: the title, the number of beams
  !! to be output, and for each its number, indices and symmetry code (legacy
  !! HEAD).
  subroutine write_spectrum_header(unit, title, beams)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: title
    type(beam_list), intent(in) :: beams

    character(len=*), parameter :: beam_format = '(I5,2F10.5,I3)'
    integer :: k, n

    write (unit, '(A80)') title
    write (unit, beam_format) size(beams%output)
    do k = 1, size(beams%output)
      n = beams%output(k)
      write (unit, beam_format) n, beams%index(1, n), beams%index(2, n), &
                                beams%symmetry(1, n)
    end do
  end subroutine write_spectrum_header

  !> Write the intensities of one energy to fd.out.
  subroutine write_intensities(unit, energy, ident, intensity)
    integer, intent(in) :: unit
    real(sp), intent(in) :: energy  !< in eV above the vacuum level
    real(sp), intent(in) :: ident  !< identifier of the spectrum
    real(sp), intent(in) :: intensity(:)

    write (unit, '(1F7.2,1F7.4,4E14.5,/,100(5E14.5,/))') energy, ident, &
                                                         intensity
  end subroutine write_intensities

  !> Write the beam amplitudes of one energy to amp.out.
  subroutine write_beam_amplitudes(unit, energy, ident, amplitude)
    integer, intent(in) :: unit
    real(sp), intent(in) :: energy  !< in eV above the vacuum level
    real(sp), intent(in) :: ident  !< identifier of the spectrum
    complex(sp), intent(in) :: amplitude(:)

    write (unit, '(1F7.2,1F7.4,8E18.10,/,100(10E18.10,/))') energy, ident, &
                                                            amplitude
  end subroutine write_beam_amplitudes

  !> Open a tensor file (legacy OPENOUT). An unformatted file must not exist
  !! yet.
  subroutine open_tensor_file(unit, filename, iform)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: filename
    integer, intent(in) :: iform

    if (iform == 0) then
      open (unit, file=filename, form='unformatted', status='new')
    else
      open (unit, file=filename, form='formatted')
    end if
  end subroutine open_tensor_file

  !> Write what a tensor file holds once per energy: energy and potentials,
  !! the t-matrix of the site and the outgoing amplitudes (legacy OUTXIST).
  subroutine write_tensor_energy(unit, iform, energy, vpis, vpio, vv, &
                                 tmatrix, amplitude)
    integer, intent(in) :: unit
    integer, intent(in) :: iform
    real(sp), intent(in) :: energy
    real(sp), intent(in) :: vpis, vpio  !< imaginary potentials
    real(sp), intent(in) :: vv  !< real part of the inner potential
    complex(sp), intent(in) :: tmatrix(:)  !< for l = 0..lmax
    complex(sp), intent(in) :: amplitude(:)  !< of the beams to be output

    character(len=*), parameter :: values_format = '(5E16.10)'

    if (iform == 0) then
      write (unit) energy, vpis, vpio, vv, size(tmatrix), tmatrix, amplitude
    else
      write (unit, values_format) energy, vpis, vpio, vv
      write (unit, '(I5)') size(tmatrix)
      write (unit, values_format) tmatrix
      write (unit, values_format) amplitude
    end if
  end subroutine write_tensor_energy

  !> Write the spherical-wave amplitudes of one exit beam to a tensor file
  !! (legacy OUTAMP).
  subroutine write_tensor_amplitudes(unit, iform, nexit, pq1, pq2, ak2, ak3, &
                                     amplitude)
    integer, intent(in) :: unit
    integer, intent(in) :: iform
    integer, intent(in) :: nexit  !< number of the exit beam
    real(sp), intent(in) :: pq1, pq2  !< the exit beam in atomic units
    real(sp), intent(in) :: ak2, ak3  !< its parallel momentum
    complex(sp), intent(in) :: amplitude(:)

    character(len=*), parameter :: values_format = '(5E12.6)'

    if (iform == 0) then
      write (unit) nexit
      write (unit) pq1, pq2, ak2, ak3, amplitude
    else
      write (unit, '(I5)') nexit
      write (unit, values_format) pq1, pq2, ak2, ak3
      write (unit, values_format) amplitude
    end if
  end subroutine write_tensor_amplitudes

  !> Write the -1 that closes the records of one energy in a tensor file
  !! (legacy DELIMIT).
  subroutine write_tensor_delimiter(unit, iform)
    integer, intent(in) :: unit
    integer, intent(in) :: iform

    if (iform == 0) then
      write (unit) -1
    else
      write (unit, '(I5)') -1
    end if
  end subroutine write_tensor_delimiter
end module leed_output
