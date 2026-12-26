!> Reads a converted FIN from stdin with read_input and read_geometry of
!! ref-calc and prints the array sizes they and the coefficient counting
!! functions give, as "name value" lines with the PARAM names.
program reader_sizes
  use angular_coefficients, only: composite_layer_coefficient_count, &
                                  matrix_coefficient_count
  use kinds, only: sp
  use leed_input, only: read_input, read_geometry
  use leed_types, only: beam_list, control, geometry, inner_potential, &
                        lattice, phase_shifts
  implicit none

  character(len=80) :: title
  type(lattice) :: lat
  type(control) :: ctrl
  type(inner_potential) :: pot
  type(beam_list) :: beams
  type(phase_shifts) :: phase
  type(geometry) :: geom
  real(sp) :: vpi, ei, ef, de, tst, theta, fi
  integer :: iform, echo

  open (newunit=echo, status='scratch')
  call read_input(5, echo, title, lat, ctrl, pot, vpi, ei, ef, de, beams, &
                  tst, theta, fi, iform, phase)
  call read_geometry(5, echo, size(phase%value, 2), product(lat%repetitions), &
                     geom)

  call print_size('MIDEG', lat%symmetry_degree)
  call print_size('MNL1', lat%repetitions(1))
  call print_size('MNL2', lat%repetitions(2))
  call print_size('MKNBS', size(beams%set_size))
  call print_size('MKNT', size(beams%momentum, 2))
  call print_size('MNPUN', size(beams%output))
  call print_size('MNPSI', size(phase%energy))
  call print_size('MNEL', size(phase%value, 2))
  call print_size('MLMAX', ctrl%lmax)
  call print_size('MNLMO', composite_layer_coefficient_count(ctrl%lmax))
  call print_size('MNLM', matrix_coefficient_count(ctrl%lmax))
  call print_size('MNSITE', size(geom%sites%concentration, 1))
  call print_size('MNLTYPE', size(geom%layer_types))
  call print_size('MNBRAV', geom%n_bravais)
  call print_size('MNSUB', geom%max_subplanes)
  call print_size('MNSTACK', size(geom%stack))
  call print_size('composite', geom%n_composite)

contains

  subroutine print_size(name, value)
    character(len=*), intent(in) :: name
    integer, intent(in) :: value

    print '(a, 1x, i0)', name, value
  end subroutine print_size
end program reader_sizes
