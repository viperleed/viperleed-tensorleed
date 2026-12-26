!> \file refcalc.f90
!! \brief Main program of ref-calc: the Tensor LEED reference calculation.

!  Tensor LEED reference calculation
!  v1.7, LH,MR,AMI 13.10.2021
!
!  as described in
!
!  V. Blum, K. Heinz, submitted to Comp. Phys. Comm. (2000).
!
!  Please cite this reference when using this program.
!
!  Welcome to the Erlangen Tensor LEED program package. Permission is granted
!  to use these programs freely, and to modify them as you may find appropriate.
!  However, we cannot take any responsibility for possible bugs or other
!  limitations you may encounter. If you find a bug or worthwhile improvement,
!  please notify us at
!
!                       tleed@fkp.physik.uni-erlangen.de
!
!  so we can make the updated code available to everyone. Likewise, in re-
!  distributing the code please refer back to us first to ensure the latest version
!  of the package is passed on.
!
!  What the program does:
!  * This TLEED Tensor calculation program works for any multi-component
!    surface LEED problem I have encountered so far. Yet, as the number
!    of applications increases, new problems may turn up, requiring some
!    additional coding. Please, in that process, avoid obsolete code that
!    is simply dragged along.
!
  program refcalc

!  sizes of the dimension file PARAM, only to check the input against them

  USE param_sizes, ONLY: MIDEG, MNL1, MNL2, MNL, MKNBS, MKNT, MNPUN, &
      MNPSI, MNEL, MLMAX, MNSITE, MNLTYPE, MNBRAV, MNSUB, MNSTACK

!  constants and kinds

  USE constants, ONLY: memach, hartree
  USE kinds, ONLY: dp

!  modules of the input reader

  USE leed_types, ONLY: geometry, lattice, control, inner_potential, &
      beam_list, phase_shifts, energy_point
  USE leed_input, ONLY: read_input, read_geometry, int_text

!  modules of the setup routines

  USE angular_coefficients, ONLY: composite_layer_coefficient_count, &
      matrix_coefficient_count, composite_layer_coefficients, &
      matrix_coefficients, &
      lm_permutations
  USE atomic_scattering, ONLY: legendre_product_integrals, &
      atomic_tmatrix, &
      accumulate_atomic_tmatrix, inner_potential_ev
  USE beam_selection, ONLY: select_beams, prepare_exit_beam, &
      exit_beam_index, correct_beam_limit, parallel_momenta
  USE bravais_layer, ONLY: sublattice_equivalences, lattice_sums, &
      bravais_layer_matrices, beams_ylm, copy_x_matrices, lattice_sum_cutoff
  USE composite_layer, ONLY: copy_subplane_positions, set_up_composite_layer, &
      composite_layer_matrices

!  module of the layer stacking

  USE layer_stacking, ONLY: load_layer_matrices, layer_doubling, &
      combine_bulk_layers, stack_layer

!  module of the top layer and the outgoing amplitudes

  USE surface_amplitudes, ONLY: top_layer_propagators, &
      top_layer_multiple_scattering, &
      top_layer_amplitudes, &
      propagate_to_layer, &
      bravais_layer_amplitudes, &
      sublayer_amplitudes, &
      beam_intensities, &
      output_beam_amplitudes

!  module of the writer of fd.out, amp.out and the tensor files

  USE leed_output, ONLY: stop_with_error, write_spectrum_header, &
      write_intensities, &
      write_beam_amplitudes, open_tensor_file, &
      write_tensor_energy, &
      write_tensor_amplitudes, &
      write_tensor_delimiter

  IMPLICIT NONE

!  variable and array declarations in order of appearance

!  variable dimensions, from the input

  INTEGER NL
  INTEGER KNBS,KNT,NPUN,NT0,NPSI,NEL,LMAX1
  INTEGER NSITE,NLTYPE,NSTACK,NNSUB,NBRAV

!  NCOMP: number of composite layer types
!  NCSUB: largest number of subplanes if there is a composite layer type,
!         else 0: the size of the work arrays of composite_layer_matrices
!  NSUB2MAX: number of pairs of NCSUB subplanes
!  LMNMAX: NCSUB*LMMAX

  INTEGER NCOMP,NCSUB,NSUB2MAX,LMNMAX

  REAL EMACH

!  variables for the reader of the general input (read_input):

!  title: descriptive title for calculation to be performed
!  TVA  : area of (1x1) unit mesh
!  TVB  : area of superlattice unit mesh
!  ASB  : convergence criterion - should be set .le. the smallest interlayer
!         distance for which layer doubling is used (enters into TST)
!  ASE  : distance between first layer coordinate and onset of inner potential
!  V,VL,JJS : variables for sublattice_equivalences
!  TSTS : convergence criterion
!  TST  : modified convergence criterion TSTS for layer doubling
!  THETA,FI : (polar) incidence angles of incoming beam
!  VV :   muffin tin constant

!  LMAX : highest angular momentum to be used in calculation - should be
!         equal to MLMAX
!  L1    : LMAX+1
!  VPI,VPIS,VPIO : imaginary part of inner potential (damping)
!  EI,EF,DE: initial, final energy and step width for computation
!  EM    : largest kinetic energy of the phaseshift program's fit of the
!          inner potential VV (its other parameters are in POT)

  ! AMI note: variables SSi and SOi removed in v1.71
  CHARACTER(LEN=80) TITLE
  REAL TVA,TVB,TV
  REAL ASE
  REAL, ALLOCATABLE :: V(:,:)
  COMPLEX, ALLOCATABLE :: VL(:,:)
  INTEGER, ALLOCATABLE :: JJS(:,:)
  REAL TST,TSTS
  REAL THETA,FI
  REAL VV  ! AMI note: V0 removed in v1.71
  INTEGER LMAX,L1
  REAL VPI,VPIS,VPIO
  REAL EI,EF,DE
  REAL EM,WORKFN

!  IFORM : Formatted (1) or unformatted (0) Tensor LEED output

  INTEGER IFORM

!  variables for the reader of the geometry (read_geometry)

!  TSLAB : 0: bulk calculation required, 1: no bulk calc. required

  INTEGER TSLAB
  TYPE(geometry) GEOM
  TYPE(lattice) LAT
  TYPE(control) CTRL
  TYPE(inner_potential) POT
  TYPE(beam_list) BMSET
  TYPE(phase_shifts) PHASE
  TYPE(energy_point) EPT
!  file channel numbers

!  OUTNO: file channel numbers for the tensor output file of each
!         subplane ISUB of stacked layer ISTACK

  INTEGER, ALLOCATABLE :: OUTNO(:,:)

!  general variables for computation

!  T0,T : temperature - no longer used (vibs set directly instead) but
!         needed as default input in TSCATF
!  AIDENT: identification of current spectrum in output file, useless here
!         since only one spectrum is computed
!  LMMAX: NO. OF SPHERICAL HARMONICS TO BE CONSIDERED
!  KLM  : dimension for lattice sums
!  LEV  : number of even (lm) components
!  LOD  : number of odd  (lm) components
!  LEV2 : 2*LEV
!  NCAA : dimension for composite layer Clebsh-Gordans, from composite_layer_coefficient_count()
!  CAA  : Clebsh-Gordon-coefficients for composite layer
!  NLM  : dimension of CLM, from matrix_coefficient_count()
!  CLM  : Clebsh-Gordan coefficients for matrices X and TAU (bravais_layer_matrices, composite_layer_matrices)
!  NFAC : variable dimension for array FAC
!  FAC  : array that contains values n! - formerly dragged through code
!         via a common block
!  LX,LXI,LT,LXM: permutations of the (L,M) sequence used to compute
!         intra-layer scattering more efficiently
!  NN1,NN2,NN3: variable dimensions for gaunt coefficients PPP (cf. TSCATF)
!  PPP  : gaunt coefficients for temperature-dependent phaseshifts

  REAL T0,T
  REAL AIDENT
  INTEGER LMMAX,KLM,LEV,LOD,LEV2,NCAA
  REAL, ALLOCATABLE :: CAA(:)
  INTEGER NLM
  REAL, ALLOCATABLE :: CLM(:)
  INTEGER NFAC
  DOUBLE PRECISION, ALLOCATABLE :: FAC(:)
  INTEGER, ALLOCATABLE :: LX(:), LXI(:), LXM(:), LT(:)
  INTEGER NN1,NN2,NN3
  REAL, ALLOCATABLE :: PPP(:,:,:)

!  loop counters, output channel and sizes set in the driver

  INTEGER I,IBEAM,IBS,IEL,IL,ILTYPE,IOUT,ISITE,ISTACK
  INTEGER ISUB,J,JBEAM,LMN,LM2N

!  variables used in energy loop

!  E    : current energy
!  EEV  : vacuum energy in eV (for output purposes)
!  DCUTS: limiting radius for lattice sums in lattice_sums
!  KSQ : total squared momentum of beams outside the crystal
!  AK2,AK3: x and y momentum of incident beam
!  PSQ  : lateral momentum of Tensor LEED beams relative to
!         incident beam (0,0)
!  AK2M,AK3M: (negative) absolute lateral momentum of Tensor LEED beams
!         (for use as incident beams in time-reversed LEED calculation)

  REAL E,EEV
  REAL DCUTS
  REAL KSQ,AK2,AK3
  REAL, ALLOCATABLE :: PSQ(:,:), AK2M(:), AK3M(:)

!  variables for atomic t-matrix calculation

!  DR0  : zero point vibrational amplitude - must be zero here
!  TMAT : atomic t-matrix for each site ISITE
!  VSITE: site-dependent inner potential shift - set 0 here !
!         if ever used, please set in input!
!  DRPER,DRPAR: working vibrational amplitudes for TSCATF
!  AF,CAF : zero-temperature and temperature-corrected atomic
!         t-matrices for current element IEL in tscatf; for Bravais layers
!         CAF holds the site t-matrix
!  PHS,DEL,CTAB,SUM,BJ: working spaces for TSCATF and PSTEMP
!  TMAT : storage array for site-specific atomic t-matrices including ATA

  REAL DR0,DRPER,DRPAR
  REAL VSITE
  COMPLEX, ALLOCATABLE :: AF(:), CAF(:)
  REAL, ALLOCATABLE :: PHS(:)
  COMPLEX, ALLOCATABLE :: DEL(:), CTAB(:), SUM(:)
  COMPLEX(dp), ALLOCATABLE :: BJ(:)
  COMPLEX, ALLOCATABLE :: TMAT(:,:)

!  variables for NEXIT loop

!  subroutine prepare_exit_beam

!  NEXIT: counter for all beams that a Tensor LEED calculation is
!         required for: the incident beam and all (reversed) Tensor
!         LEED output beams PQF(NPU).
!  PSQ1,PSQ2: lateral momentum components of current beam NEXIT relative
!         to last calculated "incident beam"
!  EPT%k_parallel: momentum components the of incident beam for which
!         layer diffraction matrices were last calculated
!  EMERGE: true if current beam is non-evanescent outside crystal
!  KNOWN: true if diffraction properties up to second layer are
!         already known from previous computation NEXIT (this one concerns
!         only the case of off-normal incidence or the - currently
!         unimplemented - construction of a superstructure not present in
!         the reference structure via Tensor LEED).

  INTEGER NEXIT
  REAL PSQ1,PSQ2
  LOGICAL EMERGE,KNOWN

!  subroutine select_beams

!  NB   : beam set size used in computation
!  PQ   : lateral momentum of actually used beams in atomic units
!  PQF  : lateral momentum of actually used beams in units of substrate reciprocal
!         lattice vectors
!  NPUC : list of beams that need to be punched out at current energy
!  MPU  : no. of beams that need to be punched out at current E
!  NT   : total number of beams included in calculation at current energy
!  NP   : maximum number of beams in a single beamset at current E (used as a dimension later)

  INTEGER, ALLOCATABLE :: NB(:)
  REAL, ALLOCATABLE :: PQ(:,:), PQF(:,:)
  INTEGER, ALLOCATABLE :: NPUC(:)
  INTEGER MPU,NT,NP

!  subroutine lattice_sums

!  NLS  : number of sublattices to be treated in lattice_sums (either 1 or NL, use NL!)
!  FLMS : output lattice sums F_s(l,m) from lattice_sums

  INTEGER NLS
  COMPLEX, ALLOCATABLE :: FLMS(:,:)

!  subroutine bravais_layer_matrices (and composite_layer_matrices)

!  LAY  : substrate (1) or overlayer (2) type layer, the lattice of the
!         layer type
!  NLL  : number of sublattices for bravais_layer_matrices (NL for substrate, 1 for overlayer)
!  NA   : offset in beam list PQ for subsequent bravais_layer_matrices (to treat beam sets separately)
!  NS   : offset in scattering matrices for subsequent bravais_layer_matrices (to treat beam sets separately)
!  NAA  : number of beams in subsequent bravais_layer_matrices calculation
!  ROP,TOP: reflection and transmission matrices for bravais layer by bravais_layer_matrices
!  AMULT,CYLM: complex working spaces
!  FLM  : total lattice sum, added from individual FLMS
!  XEV,XOD: meant to be even and odd (lm)-components of X-matrix - note XEV has confusing
!         dimensions since also used in composite_layer_matrices in a different fashion
!  YLM  : used as Y-function & aux. array
!  YLME,YLMO: working spaces (angular eigenfunctions etc)
!  XEVST,XODST: intermediate storage for X-matrix from bravais_layer_matrices
!  IPLE,IPLO: also "working spaces"
!  REPSTO,TRAPSTO,REMSTO,TRAMSTO: storage arrays for layer diffraction matrices
!         (reflection, incidence from +x, transmission, inc. +x,
!         reflection, inc -x, transmission,inc. -x)
!  XEVSTO,XODSTO: permanent storage array for msmf x-matrices for each layer
!         unlike TENSOV, these must not be used as pointers.

  INTEGER LAY,NLL,NA,NS,NAA
  COMPLEX, ALLOCATABLE :: ROP(:,:), TOP(:,:)
  COMPLEX, ALLOCATABLE :: AMULT(:), CYLM(:,:), FLM(:)
  COMPLEX, ALLOCATABLE :: XEV(:,:), XOD(:,:)
  COMPLEX, ALLOCATABLE :: YLM(:), YLME(:), YLMO(:)
  COMPLEX, ALLOCATABLE :: XEVST(:,:), XODST(:,:)
  INTEGER, ALLOCATABLE :: IPLE(:), IPLO(:)
  COMPLEX, ALLOCATABLE :: REPSTO(:,:,:), TRAPSTO(:,:,:), REMSTO(:,:,:), &
      TRAMSTO(:,:,:)
  COMPLEX, ALLOCATABLE :: XEVSTO(:,:,:), XODSTO(:,:,:)

!  subroutine composite_layer_matrices

!  NLAY : dimension - number of sublayers in current composite_layer_matrices
!  NLAY2,LMG,L2M: variable dimensions for composite_layer_matrices
!  NTAU : number of different site types (t-matrices) in next composite_layer_matrices call
!  TSF  : temperature-corrected atomic t-matrices for use in composite_layer_matrices
!         - contains only t-matrices actually used in next composite_layer_matrices, which are
!         contracted versions of the site types and TMAT, to avoid unnecessary calls
!         to subplane_scattering
!  LPS  : contains ID of t-matrix TSF(LPS(ISUB),...) belonging to subplane ISUB
!  LPSS : later storage array for reordered sublayer chemistry (subroutine sort_subplanes)
!  NORD : map between input sublayer number NORD(ILAY) and sublayer number ILAY
!         after sort_subplanes reordering
!  POS  : internal array for composite_layer_matrices that contains positions of sublayers of current layer
!  POSS : same as POS, but ordered by rising z (sim. to LPSS)
!  LMT  : variable dimension for tau-matrix in composite_layer_matrices (should be NTAU*LMMAX)
!  TV1  : unit cell area of composite layer
!  ROM,TOM: reflection and transmission matrix for composite layer, but incidence from
!           -x (cf. ROP TOP, declared for bravais_layer_matrices)
!  TAU  : contains tau-matrices for the sublayers of composite_layer_matrices
!  TAUG,TAUGM: derivates of tau matrix used during composite_layer_matrices
!  MGH  : contains identification of sublayer propagator positions in matrix GH
!  DRL  : inter-subplanar vectors after reordering by sort_subplanes
!  TEST : cutoff for rec. lattice sum in composite_layer_matrices
!  GH   : matrix containing inter-subplanar propagators for composite layer
!  RG   : inter-subplanar plane-wave phase shifts
!  TS,TG,VT,TH: working spaces for composite_layer_matrices
!  IPL  : working space for matrix inversions
!  XH   : working space for subroutine solve_pivoted
!  HGHD : working space for subroutine interplanar_propagators
!  RG1,RG2: working spaces for subroutine reflection_transmission_element
!  TENSOV: storage for intra-layer wavefield components of composite layer type
!         composite_index of the layer type. In subroutines, Tensov is used as a pointer to the current
!         Tensor location. While not conforming to structured programming, this
!         method saves a considerable amount of time.

  INTEGER NLAY,NLAY2,LMG,NTAU,L2M
  COMPLEX, ALLOCATABLE :: TSF(:,:)
  INTEGER, ALLOCATABLE :: LPS(:), LPSS(:), NORD(:)
  REAL, ALLOCATABLE :: POS(:,:), POSS(:,:)
  INTEGER LMT
  REAL TV1
  COMPLEX, ALLOCATABLE :: ROM(:,:), TOM(:,:)
  COMPLEX, ALLOCATABLE :: TAU(:,:), TAUG(:), TAUGM(:)
  INTEGER, ALLOCATABLE :: MGH(:,:)
  REAL, ALLOCATABLE :: DRL(:,:)
  INTEGER, ALLOCATABLE :: NUGH(:), NGEQ(:)
  REAL, ALLOCATABLE :: TEST(:)
  COMPLEX, ALLOCATABLE :: GH(:,:), RG(:,:,:), TS(:), TG(:), VT(:), TH(:,:)
  ! Added MRiva 22021-09-21. Replaces the last 'row' of RG, which is now 2 instead of 3
  COMPLEX, ALLOCATABLE :: RG_PERP(:)
  INTEGER, ALLOCATABLE :: IPL(:)
  COMPLEX, ALLOCATABLE :: XH(:), HGHD(:), RG1(:), RG2(:)
  COMPLEX, ALLOCATABLE :: TENSOV(:,:,:,:)

!  dimensions for layer stacking

!  layer_doubling and combine_bulk_layers (for bulk)

!  RAMP,TAPP,RAPM,TAMM,RBMP,TBPP,RBPM,TBMM:
!  reflection and transmission matrices for bulk layers (RA later used
!  for DBG calls too) - nomenclature: R/T = reflection/transmission,
!  A/B = top/bottom bulk layer, P/M = exit to +/- x, P/M: incidence
!  from +/-x
!  S1,S2,S3,S4,PP,XS,JNT: used as working spaces (intermediate storage)
!       in layer_doubling, combine_bulk_layers, stack_layer and top_layer_amplitudes
!  PIVOT : Added 2021-08-30. Pivot part of matrix factorization.
!          Calculated by GET_TOPLAY_MULTSCATT and used in ADREF2T
!  REBELO: reflection matrix of crystal below current layer
!  REABOV: reflection matrix after current layer stacking step
!  EFSCAM,EFSCAP: storage arrays for effective scattering matrices of each
!         stacked layer ISTACK - to be used later when retrieving the wave
!         field inside the crystal for various incident beams
!         Used as pointer to the correct array in subroutines (saves time & space)
!  WK   : working space for top_layer_amplitudes
!  XI   : outgoing amplitudes from crystal, for current incident beam
!  APLUS,AMINUS,ADOWN: for current incident beam, total wavefield
!         impinging on current layer (towards +x), current layer (towards -x),
!         and impinging downwards, onto next layer (towards +x)

  COMPLEX, ALLOCATABLE :: RAMP(:,:), TAPP(:,:), RAPM(:,:), TAMM(:,:), &
      RBPM(:,:), TBMM(:,:), RBMP(:,:), TBPP(:,:)
  COMPLEX, ALLOCATABLE :: S1(:,:), S2(:,:), S3(:,:), S4(:,:)
  COMPLEX, ALLOCATABLE :: PP(:,:), XS(:)
  INTEGER, ALLOCATABLE :: JNT(:), PIVOT(:)
  INTEGER BEAMIN  ! Added 2021-08-27 Michele Riva. Index of current beam in beam set. Used in ADREF2T.
  INTEGER ANY_TENS  ! Added 2021-08-30 Michele Riva. Used as flag to decide whether tensor output is required.
  COMPLEX, ALLOCATABLE :: REBELO(:,:), REABOV(:,:)
  COMPLEX, ALLOCATABLE :: EFSCAM(:,:,:), EFSCAP(:,:,:)
  COMPLEX, ALLOCATABLE :: WK(:,:)
  COMPLEX, ALLOCATABLE :: XI(:), APLUS(:), AMINUS(:), ADOWN(:)

!  full dyn. output: intensities and outgoing amplitudes

!  AT   : outgoing intensities
!  ATP  : intensities of requested output beams only, written to file no. 7 (fd.out)
!  XIST : storage array for outgoing amplitudes, Tensor LEED
!         beams only

  REAL, ALLOCATABLE :: AT(:), ATP(:)
  COMPLEX, ALLOCATABLE :: XIST(:)

!  Tensor component production, and output

!  A0LM  : "initially incident spherical wave amplitudes (Bravais layer atom)"
!  ALM   : "final incident spherical wave amplitudes (Bravais layer atom)"
!  AEV,AOD: working space of bravais_layer_amplitudes (even and odd lm-components of ALM)

  COMPLEX, ALLOCATABLE :: A0LM(:), ALM(:)
  COMPLEX, ALLOCATABLE :: AEV(:), AOD(:)

!test
!  for outmat:

!      INTEGER NOUT
!      DIMENSION NOUT(5)

!  data statements

!  end header - begin actual computation

! AMI TODO: allocate some arrays here to reduce the bss size of the executable
! Allocate() TH, RG, GH etc.


  EMACH = memach

!*************************************************************
! read information required for entire calculation
!*************************************************************

!  subroutine read_input reads lateral lattice information, general
!  calculational features, beam list and phase shifts

  CALL read_input(5,6,TITLE,LAT,CTRL,POT,VPI,EI,EF,DE,BMSET,TST,THETA, &
      FI,IFORM,PHASE)
  CALL check_input_sizes()

!  copy the result into the variables used by the remaining routines

  KNBS = SIZE(BMSET%set_size)
  KNT = SIZE(BMSET%momentum, 2)
  NPSI = SIZE(PHASE%energy)
  NEL = SIZE(PHASE%value, 2)
  NPUN = SIZE(BMSET%output)
  NT0 = NPUN
  NL = LAT%repetitions(1)*LAT%repetitions(2)

  TVA = LAT%substrate_area
  TVB = LAT%superlattice_area

  LMAX = CTRL%lmax

  ASE = POT%surface_distance
  VPIS = POT%vpi_substrate
  VPIO = POT%vpi_overlayer
  EM = POT%em
  WORKFN = POT%work_function

  TSTS = TST

!  sublattice_equivalences compares substrate lattice and superlattice
!  for the benefit of lattice_sums

  ALLOCATE (V(NL,2), VL(NL,2), JJS(NL,LAT%symmetry_degree))
  CALL sublattice_equivalences(LAT,NL,V,VL,JJS)

!  subroutine read_geometry reads structural information for the reference
!  calculation (i.e. the vertical atomic arrangement within the
!  2D lateral unit mesh)

  CALL read_geometry(5,6,NEL,NL,GEOM)
  CALL check_geometry_sizes()

  TSLAB = GEOM%bulk_slab

!*************************************************************
! variable dimensions and arrays
!*************************************************************

  NSITE = SIZE(GEOM%sites%concentration, 1)
  NLTYPE = SIZE(GEOM%layer_types)
  NSTACK = SIZE(GEOM%stack)
  NNSUB = GEOM%max_subplanes
  NBRAV = GEOM%n_bravais
  NCOMP = GEOM%n_composite

  L1 = LMAX+1
  LMAX1 = LMAX+1
  L2M = 2*LMAX+1
  LMMAX=(LMAX+1)**2
  KLM=(2*LMAX+1)*(2*LMAX+2)/2
  LEV=(LMAX+1)*(LMAX+2)/2
  LOD=LMMAX-LEV
  LEV2=2*LEV
  NCAA=composite_layer_coefficient_count(LMAX)
  NLM=matrix_coefficient_count(LMAX)
  NFAC = 4*LMAX+3
  NN3=LMAX+1
  NN2=LMAX+1
  NN1=NN2+NN3-1

  NCSUB = MERGE(NNSUB, 0, NCOMP > 0)
  NSUB2MAX = NCSUB*(NCSUB-1)/2
  LMNMAX = NCSUB*LMMAX

!  setup and atomic t-matrices

  ALLOCATE (OUTNO(NSTACK,NNSUB))
  ALLOCATE (CAA(NCAA), CLM(NLM), FAC(NFAC))
  ALLOCATE (LX(LMMAX), LXI(LMMAX), LT(LMMAX), LXM(LMMAX))
  ALLOCATE (PPP(NN1,NN2,NN3), TMAT(NSITE,LMAX1))
  ALLOCATE (AF(LMAX1), CAF(LMAX1), PHS(LMAX1), DEL(LMAX1))
  ALLOCATE (CTAB(NN3), SUM(NN2), BJ(NN1))

!  beams

  ALLOCATE (PSQ(2,NT0), AK2M(NT0), AK3M(NT0))
  ALLOCATE (NB(KNBS), PQ(2,KNT), PQF(2,KNT), NPUC(NPUN))
  ALLOCATE (AT(KNT), ATP(NPUN), XIST(NT0))

!  layer diffraction matrices

  ALLOCATE (FLMS(NL,KLM), FLM(KLM))
  ALLOCATE (ROP(KNT,KNT), TOP(KNT,KNT), ROM(KNT,KNT), TOM(KNT,KNT))
  ALLOCATE (AMULT(KNT), CYLM(KNT,LMMAX))
  ALLOCATE (XEV(LEV,LEV2), XOD(LOD,LOD), XEVST(LEV,LEV), XODST(LOD,LOD))
  ALLOCATE (YLM(LMMAX), YLME(LEV), YLMO(LOD), IPLE(LEV), IPLO(LOD))
  ALLOCATE (REPSTO(NLTYPE,KNT,KNT), TRAPSTO(NLTYPE,KNT,KNT))
  ALLOCATE (REMSTO(NLTYPE,KNT,KNT), TRAMSTO(NLTYPE,KNT,KNT))
  ALLOCATE (XEVSTO(LEV,LEV,NBRAV), XODSTO(LOD,LOD,NBRAV))

!  composite layers

  ALLOCATE (TSF(NCSUB,LMAX1), LPS(NCSUB), LPSS(NCSUB), NORD(NCSUB))
  ALLOCATE (POS(NCSUB,3), POSS(NCSUB,3), MGH(NCSUB,NCSUB))
  ALLOCATE (DRL(NSUB2MAX,3), NUGH(NSUB2MAX), NGEQ(NSUB2MAX))
  ALLOCATE (TEST(NSUB2MAX), GH(2*NSUB2MAX*LMMAX,LMMAX))
  ALLOCATE (TAU(LMNMAX,LEV), TAUG(LMNMAX), TAUGM(LMNMAX))
  ALLOCATE (RG(2,NCSUB,KNT), RG_PERP(KNT), RG1(NCSUB), RG2(NCSUB))
  ALLOCATE (TS(LMNMAX), TG(4*LMNMAX), VT(2*LMNMAX))
  ALLOCATE (TH(LMNMAX,LMNMAX), IPL(LMNMAX), XH(LEV), HGHD(L2M))
  ALLOCATE (TENSOV(2,LMNMAX,KNT,NCOMP))

!  layer stacking and top layer

  ALLOCATE (RAMP(KNT,KNT), TAPP(KNT,KNT), RAPM(KNT,KNT), TAMM(KNT,KNT))
  ALLOCATE (RBMP(KNT,KNT), TBPP(KNT,KNT), RBPM(KNT,KNT), TBMM(KNT,KNT))
  ALLOCATE (S1(KNT,KNT), S2(KNT,KNT), S3(KNT,KNT), S4(KNT,KNT))
  ALLOCATE (PP(KNT,2), XS(KNT), JNT(KNT), PIVOT(KNT))
  ALLOCATE (REBELO(KNT,KNT), REABOV(KNT,KNT))
  ALLOCATE (EFSCAM(KNT,KNT,NSTACK), EFSCAP(KNT,KNT,NSTACK))
  ALLOCATE (WK(KNT,3), XI(KNT), APLUS(KNT), AMINUS(KNT), ADOWN(KNT))

!  tensor components

  ALLOCATE (A0LM(LMMAX), ALM(LMMAX), AEV(LEV), AOD(LOD))

!  The only arrays read before they are set:
!  PQ: bravais_layer_matrices and composite_layer_matrices read the first
!      beam of a beam set, also of a set without beams at the end of PQ
!  XI: top_layer_amplitudes sets it only if the incident beam is the first
!      of PQ; beam_intensities and output_beam_amplitudes read it
!  HGHD: spherical_hankel leaves it unchanged for a vanishing argument

  PQ = 0.
  XI = 0.
  HGHD = 0.

!  ANY_TENS = 1 if a tensor is requested for any layer (2021-08-26
!  Michele Riva). It decides whether top_layer_amplitudes recomputes the amplitudes
!  for NEXIT > 0, whether CYLM is computed for all beams before
!  bravais_layer_amplitudes and whether propagate_to_layer advances the wave
!  field through the layers.
  ANY_TENS = 0
  DO ISTACK = 1, NSTACK
    IF (GEOM%stack(ISTACK)%tensor_output.EQ.1) THEN
      ANY_TENS = 1
      EXIT
    ENDIF
  ENDDO

!*************************************************************
! open output files, write title and general information
!*************************************************************

  OPEN(7,FILE='fd.out')
  CALL write_spectrum_header(7,TITLE,BMSET)
  OPEN(8,FILE='amp.out')
  CALL write_spectrum_header(8,TITLE,BMSET)

  IOUT = 11
  DO ISTACK = 1,NSTACK,1
    ASSOCIATE (STACKED => GEOM%stack(ISTACK))
    IF (STACKED%tensor_output.eq.1) THEN
      DO ISUB = 1,GEOM%layer_types(STACKED%layer_type)%n_subplanes

        OUTNO(ISTACK,ISUB) = IOUT
        CALL open_tensor_file(OUTNO(ISTACK,ISUB), &
      STACKED%tensor_file(ISUB),IFORM)
        IOUT=IOUT+1

      ENDDO
    END IF
    END ASSOCIATE
  ENDDO

!*************************************************************
! prepare some general quantities for the calculation
!*************************************************************

!  correct beam selection criterion TST (formerly done in READIN)

  CALL correct_beam_limit(TSLAB,NSTACK,GEOM%bulk_unit_vector(1), &
      GEOM%min_distance_vector(1),TST)

!  temperatures no longer used but carried through the code,
!  thus set to default 100 - note they must be equal and not 0
!  if vibrational amplitudes from input are to be meaningful

  T0 = 100.
  T  = 100.

!  default code for fd. spectrum (fd.out)

  AIDENT = 0.0001

!  compute CLEBSCH-GORDON COEFFICIENTS FOR COMPOSITE LAYER, CAA

  CALL composite_layer_coefficients(LMAX,CAA)

!  compute CLEBSCH-GORDON COEFFICIENTS FOR MATRICES X AND TAU, CLM

  CALL matrix_coefficients(LMAX,CLM,FAC)

!  compute PERMUTATIONS OF (L,M)-SEQUENCE LX,LXI,LT,LXM

  CALL lm_permutations(LMAX,LX,LXI,LT,LXM)

!  compute CLEBSCH-GORDON COEFFICIENTS FOR COMPUTATION OF TEMPERATURE-
!  DEPENDENT PHASE SHIFTS, CPPP

  CALL legendre_product_integrals(NN1,NN2,NN3,PPP,FAC)

!*************************************************************
!  Loop over energies - calculate from initial to final energy
!  with a step width de
!*************************************************************

  EEV = EI

  DO  ! energies

!  calculation of energy dependent inner potential from Rundgren's parameters
! Note AMI: reworked by LH; newest version of EEAS code no longer used 8 coefficient approximation... TODO?  << May be the problem! perhaps we can temporarily deactivate it?

    IF (EM .LT. 0.) THEN
      WRITE(6,*) "negative kinetic energy EM? Please correct!"
      STOP
    END IF

    VV = inner_potential_ev(POT, EEV)

    WRITE(6,*)
    WRITE(6,160) WORKFN
    WRITE(6,161) VV
  160   FORMAT(' work function =',F6.2,' eV')
  161   FORMAT(' energy offset inside =',F6.2,' eV')

    VV   =     VV/HARTREE

!  shift scattering energy by inner potential value VV

    E = EEV/HARTREE + VV

    write(6,*) "Energy in crystal: ", E, " Hartrees."
    write(6,*) "That's ", EEV, " eV in the vacuum."

!  limiting radius of the lattice sums in lattice_sums

    DCUTS = lattice_sum_cutoff(E,VPI)

!  compute components of incident vector and of the Tensor LEED output
!  beams parallel to surface

    CALL parallel_momenta(E,VV,THETA,FI,LAT%substrate_reciprocal(:,1), &
        LAT%substrate_reciprocal(:,2),NT0,BMSET%output,BMSET%index, &
        KSQ,AK2,AK3,PSQ,AK2M,AK3M)

!*************************************************************
!  Calculate atomic t-matrices for each site type
!*************************************************************

    DR0 = 0.
    VSITE = 0.

    DO ISITE = 1,NSITE  ! These loops may be still swapped around, or, perhaps better, swap the indices of TMAT

      DO IL = 1,L1,1
        TMAT(ISITE,IL) = 0.
      ENDDO

      DO IEL = 1,NEL,1

        IF (GEOM%sites%concentration(ISITE,IEL).gt.0.) THEN
          DRPER = GEOM%sites%vibration_amplitude(ISITE,IEL)
          DRPAR = GEOM%sites%vibration_amplitude(ISITE,IEL)

          CALL atomic_tmatrix(IEL,L1,NPSI,NEL,NN1,NN2,NN3,PHASE%energy, &
        PHASE%value,E,VSITE,PPP,DR0,DRPER,DRPAR,T0,T,AF,CAF,PHS,DEL, &
        CTAB,SUM,BJ)

          CALL accumulate_atomic_tmatrix( &
        GEOM%sites%concentration(ISITE,IEL),CAF(1:L1),TMAT(ISITE,1:L1))

        END IF

      ENDDO

    ENDDO

!Test
!      write(6,*) "atomic t-matrices: "
!      DO ISITE=1,NSITE
!        DO IL=1,LMAX1
!          write(6,*) ISITE,IL,TMAT(ISITE,IL)
!        ENDDO
!      ENDDO

!*****************************************************************
!  begin loop over Tensor LEED output beams (incl. incident beam, NEXIT = 0)
!  NEXIT
!*****************************************************************

!  energy and imaginary potential of EPT; prepare_exit_beam sets its
!  k-parallel

    EPT%energy = E
    EPT%imaginary_potential = VPI

    DO NEXIT = 0, NT0,1

!*************************************************************
!  determine what part of the computation is necessary for
!  current beam and energy
!  KNOWN: skip computation up to second layer
!  not EMERGE: skip entire computation for current beam

!*************************************************************

    CALL prepare_exit_beam(EPT,NEXIT,AK2,AK3,KSQ,AK2M,AK3M, &
        NT0,LAT,PSQ1,PSQ2,KNOWN,EMERGE,6)

    IF (.NOT.KNOWN) THEN
      IF (.NOT.EMERGE) CYCLE

!*************************************************************
!  begin computation of scattering properties up to
!  2nd layer
!*************************************************************

      write(6,*) "Compute layer diffraction matrices, NEXIT =", NEXIT

!  choose appropriate beams
      CALL SELECT_BEAMS(KNBS,BMSET%set_size,BMSET%momentum,BMSET%index, &
          KNT,BMSET%output,NPUN, &
          EPT%k_parallel(1),EPT%k_parallel(2),E,TST, &
          NB,PQ,PQF,NPUC,MPU,NT,NP)

!  compute lattice sums
!  (NLS = NL is necessary, cf. appendix B of Van Hove / Tong 1979)

      NLS = NL
!     While the next call seems not to depend on the beams, it
!     actually does via EPT (energy, k-parallel, imaginary potential),
!     whose k-parallel prepare_exit_beam may have changed above
      CALL  lattice_sums (FLMS,V,JJS,NL,NLS,DCUTS,LAT,LMAX,KLM,EPT)

!*************************************************************
!  compute (plane-wave) scattering matrices for each layer type
!  and (angular momentum) x-matrices
!*************************************************************

      DO ILTYPE = 1,NLTYPE,1
        ASSOCIATE (LAYER => GEOM%layer_types(ILTYPE))

!  initialize working matrices

            DO J = 1,KNT
              DO I = 1,KNT
                ROP(I,J) = 0.
                TOP(I,J) = 0.
                ROM(I,J) = 0.
                TOM(I,J) = 0.
              ENDDO
            ENDDO

!  initialize storage

            DO J = 1,KNT
              DO I = 1,KNT
                REPSTO(ILTYPE,I,J)  = 0.
                TRAPSTO(ILTYPE,I,J) = 0.
                REMSTO(ILTYPE,I,J)  = 0.
                TRAMSTO(ILTYPE,I,J) = 0.
              ENDDO
            ENDDO

        IF (LAYER%n_subplanes.eq.1) THEN  ! Bravais layer

!          use bravais_layer_matrices to compute scattering matrices for a bravais layer

!  set default values for temp-treatment - obsolete
!  DRPER,DRPAR,DR0 not used

          DRPER=GEOM%sites%vibration_amplitude(LAYER%site_type(1),1)
          DRPAR=GEOM%sites%vibration_amplitude(LAYER%site_type(1),1)

          DO IL=1,LMAX1
            CAF(IL) = TMAT(LAYER%site_type(1),IL)
          ENDDO

          LAY = LAYER%lattice

!  slightly different calls for substrate or overlayer types

!  START WITH OVERLAYER (LAY == 1)

          IF (LAY.eq.1) THEN

            TV  = TVB
            NLL = 1
            NA  = 0
            NAA = NT

            CALL bravais_layer_matrices(ROP,TOP,NAA,AMULT, &
          CYLM,PQ,NT,FLMS,FLM,V,NL,NA, &
          NLL,CAF,CAF,LMAX,LX,LXI,LMMAX,KLM,XEV,XOD, &
          LEV,LOD,YLM,YLME,YLMO,IPLE,IPLO,CLM,NLM, &
          XEVST,XODST,EPT,TV)

! THEN BULK (LAY == 2)

          ELSE IF (LAY.eq.2) THEN

            TV  = TVA
            NLL = NL
            NA  = 0

            DO IBS = 1,KNBS

              NAA = NB(IBS)

              CALL bravais_layer_matrices(ROP,TOP,NAA,AMULT, &
          CYLM,PQ,NT,FLMS,FLM,V,NL,NA, &
          NLL,CAF,CAF,LMAX,LX,LXI,LMMAX,KLM,XEV, &
          XOD,LEV,LOD,YLM,YLME,YLMO,IPLE,IPLO,CLM, &
          NLM,XEVST,XODST,EPT,TV)

              NA  = NA + NB(IBS)

            ENDDO

          END IF

!  Test ! TODO @MR can be removed?
!          write(6,*) "Diffraction matrices of layer type ",ILTYPE
!          call OUTMAT(ROP,TOP,ROP,TOP,NOUT,NT)

          DO J = 1,KNT
            DO I = 1,KNT
              REPSTO(ILTYPE,I,J)  = ROP(I,J)
              TRAPSTO(ILTYPE,I,J) = TOP(I,J)
              REMSTO(ILTYPE,I,J)  = ROP(I,J)
              TRAMSTO(ILTYPE,I,J) = TOP(I,J)
            ENDDO
          ENDDO

!  store X-matrix separately

          IF ((NL.eq.1).or.(LAY.eq.1)) THEN
            CALL copy_x_matrices(LEV,LOD,XEVST,XODST, &
        XEVSTO(:,:,LAYER%bravais_index), &
        XODSTO(:,:,LAYER%bravais_index))
          END IF

        ELSE  ! more than one subplane, i.e., composite layer

!  For a composite layer use composite_layer_matrices instead of bravais_layer_matrices
!  set some default quantities

          NLAY = LAYER%n_subplanes
!  array sizes and sublattice characterisation

          CALL set_up_composite_layer(LAYER%site_type, &
        TMAT(1:NSITE,1:LMAX1),LMMAX,NLAY2,LMG,LMN,LM2N,NTAU,LMT,TSF, &
        LPS(1:NLAY))

!  copy sublayer positions onto correct grid POS

          CALL copy_subplane_positions(POS,LAYER%subplane_position,NLAY)

          LAY = LAYER%lattice

          IF (LAY.eq.1) THEN  ! 'overlayer'

            TV1 = TVB
            NA  = 0
            NS  = 0
            NAA = NT

            CALL composite_layer_matrices( &
          ROP, TOP, ROM, TOM, NAA, AMULT, CYLM, PQ, NT, FLMS, FLM, &
          NL, LXI, LT, LXM, LMMAX, KLM, XEV, LEV, LEV2, TAU, LMT, &
          TAUG, TAUGM, CLM, NLM, POS, POSS, MGH, NLAY, DRL, NLAY2, &
          NUGH, NGEQ, TEST, GH, LMG, RG, RG_PERP, TS, LMN, TG, &
          LM2N, VT, CAA, NCAA, TH, IPL, TSF, LPS, LPSS, NORD, &
          NNSUB, LMAX1, XH, HGHD, L2M, RG1, RG2, &
          TENSOV(:,:,:,LAYER%composite_index), NA, NS, LAY, NTAU, TSTS, &
          TV1, DCUTS, LMAX, LAT, EPT &
          )

          ELSE IF (LAY.eq.2) THEN  ! bulk

            TV1 = TVA
            NA = 0
            NS = 0

            DO IBS = 1, KNBS

              NAA = NB(IBS)

              CALL composite_layer_matrices( &
          ROP, TOP, ROM, TOM, NAA, AMULT, CYLM, PQ, NT, FLMS, &
          FLM, NL, LXI, LT, LXM, LMMAX, KLM, XEV, LEV, LEV2, TAU, &
          LMT, TAUG, TAUGM, CLM, NLM, POS, POSS, MGH, NLAY, DRL, &
          NLAY2, NUGH, NGEQ, TEST, GH, LMG, RG, RG_PERP, TS, LMN, &
          TG, LM2N, VT, CAA, NCAA, TH, IPL, TSF, LPS, LPSS, &
          NORD, NNSUB, LMAX1, XH, HGHD, L2M, RG1, RG2, &
          TENSOV(:,:,:,LAYER%composite_index), NA, NS, LAY, NTAU, TSTS, &
          TV1, DCUTS, LMAX, LAT, EPT &
          )

              NA  = NA + NB(IBS)
              NS  = NS + NB(IBS)

            ENDDO

          END IF  ! Bravais vs composite

!Test
!          write(6,*) "Diffraction matrices of layer type ",ILTYPE
!          call OUTMAT(ROP,TOP,ROM,TOM,NOUT,NT)

          DO J = 1,KNT
            DO I = 1,KNT
              REPSTO(ILTYPE,I,J)  = ROP(I,J)
              TRAPSTO(ILTYPE,I,J) = TOP(I,J)
              REMSTO(ILTYPE,I,J)  = ROM(I,J)
              TRAMSTO(ILTYPE,I,J) = TOM(I,J)
            ENDDO
          ENDDO

        END IF

        END ASSOCIATE
      ENDDO  ! ILTYPE, loop through layers to construct R,T matrices

!  bravais_layer_amplitudes needs CYLM for all NT beams. With KNBS > 1, bravais_layer_matrices
!  and composite_layer_matrices leave only rows 1..NB of the last beam set
!  (without the offset NA), so compute all NT rows here, if any
!  tensor is requested. AMULT is working space.

      IF (ANY_TENS.EQ.1) THEN
        CALL beams_ylm(CYLM,AMULT,PQ,NT,NT,0,EPT,LMAX,LMMAX,YLM)
      ENDIF

!*************************************************************
!  next, compute intra-crystal scattering matrices up to
!  second layer in plane wave representation
!*************************************************************

      IF (TSLAB.eq.0) THEN

!  compute bulk reflection matrix using layer_doubling instead of subref for generality
!  Since an alternating stacking sequence of two different layer types must be
!  possible in bulk (e.g. hcp stacking sequence, ordered alloys), a call to
!  combine_bulk_layers is necessary before!)

        CALL load_layer_matrices(GEOM%bulk_top_layer, &
          NLTYPE, KNT, REPSTO, TRAPSTO, &
          REMSTO, TRAMSTO, RAMP, TAPP, RAPM, TAMM)
        CALL load_layer_matrices(GEOM%bulk_bottom_layer, &
          NLTYPE, KNT, REPSTO, TRAPSTO, &
          REMSTO, TRAMSTO, RBMP, TBPP, RBPM, TBMM)

        CALL combine_bulk_layers(RAMP, TAPP, RAPM, TAMM, RBMP, TBPP, &
          RBPM, TBMM, GEOM%bulk_internal_vector, NT, PQ, S1, S2, PP, &
          JNT, EPT)

        CALL layer_doubling(RAMP, TAPP, RBPM, TBMM, NT, &  ! There still may be room for optimization by doing doubling with matrix inversion rather than iteration
          S1, S2, S3, S4, RAPM, TAMM, &  ! All used as working spaces only!
          PP, JNT, PQ, GEOM%bulk_unit_vector, EPT, CTRL)

        DO JBEAM = 1,KNT,1
          DO IBEAM = 1,KNT,1
            REABOV(IBEAM,JBEAM) = RAMP(IBEAM,JBEAM)
          ENDDO
        ENDDO

      ELSE

        DO JBEAM = 1,KNT,1
          DO IBEAM = 1,KNT,1
            REABOV(IBEAM,JBEAM) = CMPLX(0.,0.)
          ENDDO
        ENDDO

      END IF  ! TSLAB.eq.0, i.e., use a bulk reflection matrix or not

!  stack remaining layers up to second layer, feeding REBELO with the
!  reflection matrix of the previous step, REABOV, and save the effective
!  scattering matrices of each layer

!Test
!          write(6,*) "Bulk reflection matrix"
!          call OUTMAT(REABOV,REABOV,REABOV,REABOV,NOUT,NT)

      DO ISTACK = NSTACK,2,-1

        CALL load_layer_matrices(GEOM%stack(ISTACK)%layer_type, NLTYPE, &
          KNT, REPSTO, TRAPSTO, REMSTO, TRAMSTO, RAMP, TAPP, RAPM, TAMM)
        REBELO = REABOV

        CALL stack_layer(RAMP, TAPP, RAPM, TAMM, REBELO, REABOV, &  ! << optimize? TODO
          GEOM%stack(ISTACK)%distance, NT, PQ, EFSCAM(:,:,ISTACK), &
          EFSCAP(:,:,ISTACK), XS, PP, JNT, EPT)

!Test
!          write(6,*) "reflection matrix with layer ",ISTACK
!          call OUTMAT(REABOV,REABOV,REABOV,REABOV,NOUT,NT)

      ENDDO  ! ISTACK

!*************************************************************
!  add top layer and compute outgoing amplitudes XI
!*************************************************************

      CALL load_layer_matrices(GEOM%stack(1)%layer_type, NLTYPE, KNT, &
        REPSTO, TRAPSTO, REMSTO, TRAMSTO, RAMP, TAPP, RAPM, TAMM)

!     2021-08-26 Michele Riva: Compute the propagators for beams between
!     vacuum and top layer, as well as between top layer and the rest of
!     the stack. These are necessary in ADREF2T to compute the actual
!     amplitudes. The propagators are stored in WK.
      CALL top_layer_propagators(EPT, PQ, ASE, GEOM%stack(1)%distance, &
          NT, WK)

!     2021-08-26 Michele Riva: Also compute the complex multiple-scattering
!     matrix between beams propagating right below the top layer and toward
!     the rest of the stack. The matrix is stored in S1. S1(i, j) is multiple
!     scattering of beam j (right below the top layer) into beam i after
!     an infinite number of 'reflections' between the rest of the stack and
!     the top layer from below, and propagated to right below the top layer
      CALL top_layer_multiple_scattering(RAPM, REABOV, WK, S1, &
          PIVOT, NT)

    END IF  ! .NOT.KNOWN

!*************************************************************
!  continue computation here if diffraction matrices up to 2nd
!  layer were already known
!*************************************************************

!     2021-08-25 Michele Riva: move the check that was before
!     done in ADREF2T for each of the beams to be written out. This
!     makes sure that the current beam is one of those available in
!     the current beam set (PQ, selected via BEAMS); the program stops
!     otherwise.
    BEAMIN = exit_beam_index(NT, PQ, PSQ1, PSQ2)

!     2021-08-26 Michele Riva: Modify the call to ADREF2T (also reimplemented).
!     Amplitudes need to be recalculated (1) for the (0, 0) beam,
!     (NEXIT == 0) as this is when we output the IV curve intensities and (2)
!     if any Tensor is requested. ADREF2T actually produces the amplitudes,
!     both to compute the IV intensities with RINT below (in XI), and to work
!     out the tensors further below (via FINAL1/FINALOV). It is in ADREF2T that
!     the topmost layer is added on top of the stack, which up to now only
!     included the substrate (bulk) and the rest of the 'surface' layers.
    IF ((NEXIT.EQ.0).OR.(ANY_TENS.EQ.1)) THEN
      CALL top_layer_amplitudes(RAMP, TAPP, TAMM, REABOV, S1, PIVOT, &
        WK, XI, NT, APLUS, AMINUS, ADOWN, &
        BEAMIN)
    ENDIF

!*************************************************************
!  full dyn. part of calculation finished here - if NEXIT = 0,
!  write all available output before proceeding
!*************************************************************

    IF (NEXIT.eq.0) THEN

!  7 is output unit - file fd.out

      CALL beam_intensities(EPT,NT,XI,PQ,VV,THETA,FI,MPU,NPUC, &
        AT,ATP,XIST)
      CALL write_intensities(7,EEV,AIDENT,ATP(1:MPU))
      CALL write_beam_amplitudes(8,EEV,AIDENT,XIST(1:MPU))

      DO ISTACK = 1,NSTACK,1
        ASSOCIATE (STACKED => GEOM%stack(ISTACK))
        ASSOCIATE (LAYER => GEOM%layer_types(STACKED%layer_type))
        IF (STACKED%tensor_output.eq.1) THEN
          DO ISUB = 1,LAYER%n_subplanes

            DO IL=1,LMAX1
              CAF(IL) = TMAT(LAYER%site_type(ISUB),IL)
            ENDDO

            CALL output_beam_amplitudes(NT,PQF,XI,BMSET%index,NT0, &
        BMSET%output,XIST)
            CALL write_tensor_energy(OUTNO(ISTACK,ISUB),IFORM,E,VPIS, &
        VPIO,VV,CAF(1:L1),XIST(1:NT0))

          ENDDO
        END IF
        END ASSOCIATE
        END ASSOCIATE
      ENDDO

    END IF

!******************************************************************
!  next, produce and write Tensor components: output wavefield ALM
!  read Rous's PhD thesis for that, but beware a mix-up: his formula
!  is derived for an initial definition of delta t, ALM is correct for
!  his later definition (and so is his computational chapter)
!******************************************************************

    DO ISTACK = 1,NSTACK,1

!  wave field onto and from the current layer, from the known field above
!  (if any tensor is output, also for layers without tensor output: a
!  tensor layer below them needs ADOWN)

      CALL propagate_to_layer(ISTACK,ANY_TENS,NT,KNT, &
        EFSCAM(:,:,ISTACK),EFSCAP(:,:,ISTACK),APLUS,AMINUS,ADOWN)

!  produce ALM and output if desired

      ASSOCIATE (STACKED => GEOM%stack(ISTACK))
      ASSOCIATE (LAYER => GEOM%layer_types(STACKED%layer_type))
      IF (STACKED%tensor_output.eq.1) THEN

        IF (LAYER%n_subplanes.eq.1) THEN

          ISUB = 1

          CALL copy_x_matrices(LEV,LOD, &
        XEVSTO(:,:,LAYER%bravais_index), &
        XODSTO(:,:,LAYER%bravais_index),XEVST,XODST)

          CALL bravais_layer_amplitudes(ALM,A0LM,APLUS,AMINUS,CYLM, &
        XODST,XEVST,IPLO,IPLE,LMAX,LMMAX,LOD,LEV,NT,LX, &
        AEV,AOD,EMACH)

          IF (NEXIT.eq.0) THEN
            CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB), &
        IFORM,NEXIT,0.,0.,AK2,AK3,ALM(1:LMMAX))
          ELSE
            CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB), &
        IFORM,NEXIT,PSQ(1,NEXIT),PSQ(2,NEXIT), &
        AK2M(NEXIT),AK3M(NEXIT),ALM(1:LMMAX))
          END IF

        ELSE

          LMN  = LAYER%n_subplanes * LMMAX

          DO ISUB = 1,LAYER%n_subplanes

            DO IL=1,LMAX1
              CAF(IL) = TMAT(LAYER%site_type(ISUB),IL)
            ENDDO

            CALL sublayer_amplitudes( &
        TENSOV(:,:,:,LAYER%composite_index),ALM, &
        APLUS,AMINUS,NT,ISUB,LMN,LMMAX,CAF,LMAX,LXM,EPT)

            IF (NEXIT.eq.0) THEN
              CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB), &
        IFORM,NEXIT,0.,0.,AK2,AK3,ALM(1:LMMAX))
            ELSE
              CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB), &
        IFORM,NEXIT,PSQ(1,NEXIT),PSQ(2,NEXIT), &
        AK2M(NEXIT),AK3M(NEXIT),ALM(1:LMMAX))
            END IF

          ENDDO

        END IF

      END IF
      END ASSOCIATE
      END ASSOCIATE

    ENDDO

!*************************************************************
!  end NEXIT LOOP
!*************************************************************

    ENDDO

!*************************************************************
!  delimit output files after each energy
!*************************************************************

    DO ISTACK = 1,NSTACK,1
      ASSOCIATE (STACKED => GEOM%stack(ISTACK))
      IF (STACKED%tensor_output.eq.1) THEN
        DO ISUB = 1,GEOM%layer_types(STACKED%layer_type)%n_subplanes
          CALL write_tensor_delimiter(OUTNO(ISTACK,ISUB),IFORM)
        ENDDO
      END IF
      END ASSOCIATE
    ENDDO

!*************************************************************
!  end energy loop - next energy, or terminate, if E.gt.EF
!*************************************************************

    EEV = EEV+DE

    IF (EEV.le.EF) CYCLE
    write(6,*) "Program ends with energy ", EEV-DE," eV."
    EXIT

  END DO  ! energies

!*************************************************************
!  that's all, folks!
!*************************************************************


CONTAINS

!  The counts of the input must equal the sizes the program was built with
!  (the number of subplanes must not exceed it). IDEG, NL1, NL2, NPUN and
!  NPSI are records of the input.

  SUBROUTINE check_input_sizes()
    IF (LAT%symmetry_degree /= MIDEG) THEN
      CALL stop_with_error("IDEG = " // int_text(LAT%symmetry_degree) &
          // " in the input differs from MIDEG = " // int_text(MIDEG) &
          // " in PARAM")
    END IF
    IF (LAT%repetitions(1) /= MNL1) THEN
      CALL stop_with_error("NL1 = " // int_text(LAT%repetitions(1)) &
          // " in the input differs from MNL1 = " // int_text(MNL1) &
          // " in PARAM")
    END IF
    IF (LAT%repetitions(2) /= MNL2) THEN
      CALL stop_with_error("NL2 = " // int_text(LAT%repetitions(2)) &
          // " in the input differs from MNL2 = " // int_text(MNL2) &
          // " in PARAM")
    END IF
    IF (SIZE(BMSET%set_size) /= MKNBS) THEN
      CALL stop_with_error("Number of beam sets, MKNBS, differs from " &
          // "number of sublattices, MNL = MNL1*MNL2! " &
          // "Assuming incorrect input, I stop!")
    END IF
    IF (SIZE(BMSET%momentum, 2) /= MKNT) THEN
      CALL stop_with_error("Number of beams in full dynamic beam list, " &
          // int_text(SIZE(BMSET%momentum, 2)) &
          // " is inconsistent with dimension MKNT = " // int_text(MKNT) &
          // " from PARAM! Please correct!")
    END IF
    IF (SIZE(BMSET%output) /= MNPUN) THEN
      CALL stop_with_error("NPUN = " // int_text(SIZE(BMSET%output)) &
          // " in the input differs from MNPUN = " // int_text(MNPUN) &
          // " in PARAM")
    END IF
    IF (CTRL%lmax /= MLMAX) THEN
      CALL stop_with_error("Please enforce LMAX in input = MLMAX in " &
          // "PARAM. Inaccurate dimensions may lead to problems.")
    END IF
    IF (SIZE(PHASE%energy) /= MNPSI) THEN
      CALL stop_with_error("NPSI = " // int_text(SIZE(PHASE%energy)) &
          // " in the input differs from MNPSI = " // int_text(MNPSI) &
          // " in PARAM")
    END IF
    IF (SIZE(PHASE%value, 2) /= MNEL) THEN
      CALL stop_with_error("NEL from phaseshift file not consistent " &
          // "with MNEL! Please correct!")
    END IF
  END SUBROUTINE check_input_sizes

  SUBROUTINE check_geometry_sizes()
    IF (SIZE(GEOM%sites%concentration, 1) /= MNSITE) THEN
      CALL stop_with_error("NSITE .ne. MNSITE - please correct!")
    END IF
    IF (SIZE(GEOM%layer_types) /= MNLTYPE) THEN
      CALL stop_with_error("NLTYPE .ne. MNLTYPE - please correct!")
    END IF
    IF (GEOM%max_subplanes > MNSUB) THEN
      CALL stop_with_error("Number of subplanes in layer type " &
          // int_text(FINDLOC(GEOM%layer_types%n_subplanes > MNSUB, &
                              .TRUE., 1)) &
          // " exceeds dimension MNSUB - please correct!")
    END IF
    IF (GEOM%n_bravais /= MNBRAV) THEN
      CALL stop_with_error("Number of Bravais layers in actual input does " &
          // "not match dimension MNBRAV - please correct!")
    END IF
    IF (SIZE(GEOM%stack) /= MNSTACK) THEN
      CALL stop_with_error("NSTACK .ne. MNSTACK - please correct!")
    END IF
  END SUBROUTINE check_geometry_sizes

  END PROGRAM refcalc
