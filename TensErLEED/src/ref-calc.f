C  Tensor LEED reference calculation
C  v1.7, LH,MR,AMI 13.10.2021
C  for use with lib.tleed.f v1.72
C
C  as described in
C
C  V. Blum, K. Heinz, submitted to Comp. Phys. Comm. (2000).
C
C  Please cite this reference when using this program.
C
C  Welcome to the Erlangen Tensor LEED program package. Permission is granted
C  to use these programs freely, and to modify them as you may find appropriate.
C  However, we cannot take any responsibility for possible bugs or other
C  limitations you may encounter. If you find a bug or worthwhile improvement,
C  please notify us at
C
C                       tleed@fkp.physik.uni-erlangen.de
C
C  so we can make the updated code available to everyone. Likewise, in re-
C  distributing the code please refer back to us first to ensure the latest version
C  of the package is passed on.
C
C  What the program does:
C  * This TLEED Tensor calculation program works for any multi-component
C    surface LEED problem I have encountered so far. Yet, as the number
C    of applications increases, new problems may turn up, requiring some
C    additional coding. Please, in that process, avoid obsolete code that
C    is simply dragged along.
C
C  What the program does not do:
C
C  * The f77 implicit convention for integer (IJKLMNO) and real variables
C    is not kept. Each variable is declared explicitly, regardless of its
C    name (except for some counters, "I..." ). Subroutines mostly use the
C    convention, sometimes don't. Message: Check each variable's type
C    before you use it.
C
      program leed

C  modules of the input reader

      USE leed_types, ONLY: geometry, lattice, control, inner_potential,
     +                      beam_list, phase_shifts, energy_point
      USE leed_input, ONLY: read_input, read_geometry

C  modules of the setup routines

      USE angular_coefficients, ONLY: composite_layer_coefficients,
     +                                  matrix_coefficients,
     +                                  lm_permutations
      USE atomic_scattering, ONLY: legendre_product_integrals,
     +                             atomic_tmatrix,
     +                             accumulate_atomic_tmatrix
      USE beam_selection, ONLY: select_beams, prepare_exit_beam
      USE bravais_layer, ONLY: sublattice_equivalences, lattice_sums,
     +                         bravais_layer_matrices, beams_ylm
      USE composite_layer, ONLY: copy_subplane_positions,
     +                           composite_layer_matrices

C  module of the layer stacking

      USE layer_stacking, ONLY: layer_doubling, combine_bulk_layers,
     +                          stack_layer

C  module of the top layer and the outgoing amplitudes

      USE surface_amplitudes, ONLY: top_layer_propagators,
     +                              top_layer_multiple_scattering,
     +                              top_layer_amplitudes,
     +                              multiply_amplitudes,
     +                              bravais_layer_amplitudes,
     +                              sublayer_amplitudes,
     +                              beam_intensities,
     +                              output_beam_amplitudes

C  module of the writer of fd.out, amp.out and the tensor files

      USE leed_output, ONLY: write_spectrum_header, write_intensities,
     +                       write_beam_amplitudes, open_tensor_file,
     +                       write_tensor_energy,
     +                       write_tensor_amplitudes,
     +                       write_tensor_delimiter

C  include parameter statements for dimensions etc

      INCLUDE "PARAM"

C  set unchangeable constants

      INCLUDE "GLOBAL"

C  MNDIM determines up to which LMAX variable dimensions for
C        Clebsch-Gordan coefficients are known to the program
C        must only be changed if data statements for NCA,NLMS
C        are to be enlarged

      PARAMETER (MNDIM = 18)

C  set derived parameters

      PARAMETER (MNFAC = 4*MLMAX + 3)
      PARAMETER (MN = 2*MLMAX+1, MNN = MN*MN) !Huge
      PARAMETER (MNN1=MN,MNN2=MLMAX1,MNN3=MLMAX1)
      PARAMETER (MKLM = MN*(MN+1)/2) !Huge
      PARAMETER (MLEV = MLMAX1*(MLMAX1+1)/2)
      PARAMETER (MLEV2 = 2 * MLEV)
      PARAMETER (MLOD = MLMMAX-MLEV)

C  variable and array declarations in order of appearance

C  storage for variable dimensions (see PARAM)

      INTEGER IDEG,NL1,NL2,NL
      INTEGER KNBS,KNT,NPUN,NT0,NPSI,NEL,LMAX1
      INTEGER NSITE,NLTYPE,NSTACK,NNSUB,NBRAV

      REAL EMACH

C  variables for the reader of the general input (read_input):

C  title: descriptive title for calculation to be performed
C  TVA  : area of (1x1) unit mesh
C  TVB  : area of superlattice unit mesh
C  ARA1,ARA2: 2D real-space lattice vectors of (1x1) unit mesh
C  RAR1,RAR2: 2D reciprocal lattice vectors of (1x1) unit mesh
C  ARB1,ARB2: 2D real-space lattice vectors of superlattice unit mesh
C  RBR1,RBR2: 2D reciprocal lattice vectors of superlattice unit mesh
C  ASB  : convergence criterion - should be set .le. the smallest interlayer
C         distance for which layer doubling is used (enters into TST)
C  FR   : obsolete
C  ASE  : distance between first layer coordinate and onset of inner potential
C  V,VL,JJS : variables for sublattice_equivalences
C  KNB  : number of beams in each beam set
C  SPQF : lateral momentum of beams in units of reciprocal lattice vectors
C  SPQ  : lateral momentum of beams in atomic units
C  KSYM : symmetry factor for beam group in beam list
C  TSTS : convergence criterion
C  TST  : modified convergence criterion TSTS for layer doubling
C  NPU  : list of beams for which full dynamical output is desired
C         normally identical with Tensor LEED output beam list
C  THETA,FI : (polar) incidence angles of incoming beam
C  VV :   muffin tin constant

C  EPS,LITER : convergence criteria for substrate layer doubling sequence
C  TI,TF,DT,T0 : obsolete
C  LMAX : highest angular momentum to be used in calculation - should be
C         equal to MLMAX
C  L1    : LMAX+1
C  ES    : energies for which phase shifts are tabulated
C  PHSS  : l-dependent phase shifts for up to three elements
C  VPI,VPIS,VPIO : imaginary part of inner potential (damping)
C  EI,EF,DE: initial, final energy and step width for computation
C  EM,C1,C2,C3,C4,C5,C6,C7,C8: Parameters of the phaseshift program
C                              for calculation of the inner potential VV.
C  PSFMT: Parameter indicating the format of the phaseshift file

  ! AMI note: variables SSi and SOi removed in v1.71
      CHARACTER*80 TITLE
      REAL TVA,TVB
      REAL ARA1,ARA2,RAR1,RAR2
      DIMENSION ARA1(2),ARA2(2),RAR1(2),RAR2(2)
      REAL ARB1,ARB2,RBR1,RBR2
      DIMENSION ARB1(2),ARB2(2),RBR1(2),RBR2(2)
      REAL ASB
      DIMENSION ASB(3)
      REAL FR,ASE
      REAL V
      DIMENSION  V(MNL,2)
      COMPLEX VL
      DIMENSION VL(MNL,2)
      INTEGER JJS
      DIMENSION JJS(MNL,MIDEG)
      INTEGER KNB
      DIMENSION KNB(MKNBS)
      REAL SPQF,SPQ
      DIMENSION SPQF(2,MKNT),SPQ(2,MKNT)
      INTEGER KSYM
      DIMENSION KSYM(2,MKNT)
      REAL TST,TSTS
      INTEGER NPU
      DIMENSION NPU(MNPUN)
      REAL THETA,FI
      REAL VV ! AMI note: V0 removed in v1.71
      REAL EPS
      INTEGER LITER
      INTEGER LMAX,L1
      REAL ES,PHSS
      DIMENSION ES(MNPSI),PHSS(MNPSI,MNEL,MLMAX1)
      REAL VPI,VPIS,VPIO
      REAL EI,EF,DE
	  REAL EM,C1,C2,C3,C4,C5,C6,C7,C8,WORKFN,ERED
	  INTEGER PSFRM

C  IFORM : Formatted (1) or unformatted (0) Tensor LEED output

      INTEGER IFORM

C  variables for the reader of the geometry (read_geometry)

C  CONC  : concentration of element IEL on site type ISITE
C  VIB   : vibrational amplitude of element IEL on site type ISITE
C  NSUB  : number of (Bravais) subplanes in layer type ILTYPE
C  LBRAV : layer type number ILTYPE is Bravais layer no. LBRAV (0 if composite layer)
C  LCOMP : layer type number ILTYPE is composite layer no. LCOMP (0 if Bravais layer)
C  LATT  : lattice type of layer type ILTYPE ( 1 = overlayer, 2 = substrate)
C  STYPE : site type of layer type ILTYPE, subplane ISUB
C  SUBPOS: 3D position of layer type ILTYPE, subplane ISUB
C  TSLAB : 0: bulk calculation required, 1: no bulk calc. required
C  ASA   : substrate interlayer vector (used in subas)
C  TOPLAYB: layer type of top "bulk" layer (combine_bulk_layers)
C  BOTLAYB: layer type of bottom "bulk" layer (combine_bulk_layers)
C  ASBULK: Interlayer vector between top and bottom bulk layer. Reason: Bulk may
C          be stacked of two different layers alternatingly. The vector between
C          those two layers is ASBULK. The bulk is then composed of the resulting
C          entity, repeatedly stacked using ASA (layer_doubling).
C  LTYPE : layer type of stacked layer no. ISTACK
C          note reverse order: ISTACK = 1 is top layer, ISTACK = NSTACK ist
C          lowest layer
C  LDIST : interlayer vector between layer ISTACK and lower layer ISTACK+1
C  TENS  : tensor output for layer ISTACK desired?

      REAL CONC,VIB
      DIMENSION CONC(MNSITE,MNEL),VIB(MNSITE,MNEL)
      INTEGER NSUB,LATT,STYPE,LBRAV,LCOMP
      DIMENSION NSUB(MNLTYPE),LATT(MNLTYPE),STYPE(MNLTYPE,MNSUB)
      DIMENSION LBRAV(MNLTYPE),LCOMP(MNLTYPE)
      REAL SUBPOS
      DIMENSION SUBPOS(MNLTYPE,MNSUB,3) ! size on the order of 300
      INTEGER TSLAB,TOPLAYB,BOTLAYB
      TYPE(geometry) GEOM
      TYPE(lattice) LAT
      TYPE(control) CTRL
      TYPE(inner_potential) POT
      TYPE(beam_list) BMSET
      TYPE(phase_shifts) PHASE
      TYPE(energy_point) EPT
      INTEGER IGL,IGS,IGP
      REAL ASA
      DIMENSION ASA(3)
      REAL ASBULK
      DIMENSION ASBULK(3)
      INTEGER LTYPE
      DIMENSION LTYPE(MNSTACK)
      REAL LDIST
      DIMENSION LDIST(MNSTACK,3)
      INTEGER TENS
      DIMENSION TENS(MNSTACK)
      CHARACTER*40 LAYFILE
      DIMENSION LAYFILE(MNSTACK,MNSUB)

C  file channel numbers

C  OUTNO: file channel numbers for tensor output files LAYFILE(ISTACK,ISUB)

      INTEGER OUTNO
      DIMENSION OUTNO(MNSTACK,MNSUB)

C  general variables for computation

C  T0,T : temperature - no longer used (vibs set directly instead) but
C         needed as default input in TSCATF
C  AIDENT: identification of current spectrum in output file, useless here
C         since only one spectrum is computed
C  LMMAX: NO. OF SPHERICAL HARMONICS TO BE CONSIDERED
C  KLM  : dimension for lattice sums
C  LEV  : number of even (lm) components
C  LOD  : number of odd  (lm) components
C  LEV2 : 2*LEV
C  NCA  : lmax-dependent dimension of CAA (cf data statement later)
C  NCAA : dimension for composite layer Clebsh-Gordans, from composite_layer_coefficients()
C  CAA  : Clebsh-Gordon-coefficients for composite layer
C  NLM  : dimension of CLM (as NLMS)
C  NLMS : lmax-dependent dimension of X and TAU Clebsh-Gordans CLM
C  CLM  : Clebsh-Gordan coefficients for matrices X and TAU (bravais_layer_matrices, composite_layer_matrices)
C  NFAC : variable dimension for array FAC
C  FAC  : array that contains values n! - formerly dragged through code
C         via a common block
C  LX,LXI,LT,LXM: permutations of the (L,M) sequence used to compute
C         intra-layer scattering more efficiently
C  NN1,NN2,NN3: variable dimensions for gaunt coefficients PPP (cf. TSCATF)
C  PPP  : gaunt coefficients for temperature-dependent phaseshifts

      REAL T0,T
      REAL AIDENT
      INTEGER LMMAX,KLM,LEV,LOD,LEV2,NCAA
      INTEGER NCA
      DIMENSION NCA(MNDIM)
      REAL CAA
      DIMENSION CAA(MNLMO)
      INTEGER NLM
      INTEGER NLMS
      DIMENSION NLMS(MNDIM)
      REAL CLM
      DIMENSION CLM(MNLM)
      INTEGER NFAC
      DOUBLE PRECISION FAC
      DIMENSION FAC(MNFAC)
      INTEGER LX,LXI,LXM,LT
      DIMENSION LX(MLMMAX),LXI(MLMMAX),LXM(MLMMAX),LT(MLMMAX)
      INTEGER NN1,NN2,NN3
      REAL PPP
      DIMENSION PPP(MNN1,MNN2,MNN3) !small, kB

C  variables used in energy loop

C  E    : current energy
C  EEV  : vacuum energy in eV (for output purposes)
C  DCUTS,DCUTO: limiting radii for lattice sums in lattice_sums -
C               DCUTS, DCUTO identical here.
C  KSQ : total squared momentum of beams outside the crystal
C  AK   : lateral momentum of incident beam
C  AK2,AK3: x and y momentum of incident beam
C  PSQ  : lateral momentum of Tensor LEED beams relative to
C         incident beam (0,0)
C  AK2M,AK3M: (negative) absolute lateral momentum of Tensor LEED beams
C         (for use as incident beams in time-reversed LEED calculation)

      REAL E,EEV
      REAL DCUTS,DCUTO
      REAL KSQ,AK,AK2,AK3
      REAL PSQ,AK2M,AK3M
      DIMENSION PSQ(2,MNT0),AK2M(MNT0),AK3M(MNT0)

C  variables for atomic t-matrix calculation

C  DR0  : zero point vibrational amplitude - must be zero here
C  TMAT : atomic t-matrix for each site ISITE
C  VSITE: site-dependent inner potential shift - set 0 here !
C         if ever used, please set in input!
C  DRPER,DRPAR: working vibrational amplitudes for TSCATF
C  AF,CAF : zero-temperature and temperature-corrected atomic
C         t-matrices for current element IEL in tscatf; used differently
C         in bravais_layer_matrices
C  PHS,DEL,CTAB,SUM,BJ: working spaces for TSCATF and PSTEMP
C  TMAT : storage array for site-specific atomic t-matrices including ATA

      REAL DR0
      REAL VSITE
      COMPLEX AF,CAF
      DIMENSION AF(MLMAX1),CAF(MLMAX1)
      REAL PHS
      DIMENSION PHS(MLMAX1)
      COMPLEX DEL,CTAB,SUM
      DIMENSION DEL(MLMAX1),CTAB(MNN3),SUM(MNN2)
      COMPLEX*16 BJ
      DIMENSION BJ(MNN1)
      COMPLEX TMAT
      DIMENSION TMAT(MNSITE,MLMAX1)

C  variables for NEXIT loop

C  subroutine prepare_exit_beam

C  NEXIT: counter for all beams that a Tensor LEED calculation is
C         required for: the incident beam and all (reversed) Tensor
C         LEED output beams PQF(NPU).
C  PSQ1,PSQ2: lateral momentum components of current beam NEXIT relative
C         to last calculated "incident beam"
C  EPT%k_parallel: momentum components the of incident beam for which
C         layer diffraction matrices were last calculated
C  EMERGE: true if current beam is non-evanescent outside crystal
C  KNOWN: true if diffraction properties up to second layer are
C         already known from previous computation NEXIT (this one concerns
C         only the case of off-normal incidence or the - currently
C         unimplemented - construction of a superstructure not present in
C         the reference structure via Tensor LEED).

      INTEGER NEXIT
      REAL PSQ1,PSQ2
      LOGICAL EMERGE,KNOWN

C  subroutine select_beams

C  NB   : beam set size used in computation
C  PQ   : lateral momentum of actually used beams in atomic units
C  PQF  : lateral momentum of actually used beams in units of substrate reciprocal
C         lattice vectors
C  SYM  : symmetry weight for beam group in beam list (in Tensor LEED, this kind
C         of symmetry is currently not exploited - do not use any symmetry code but 1!)
C  NPUC : list of beams that need to be punched out at current energy
C  MPU  : no. of beams that need to be punched out at current E
C  NT   : total number of beams included in calculation at current energy
C  NP   : maximum number of beams in a single beamset at current E (used as a dimension later)

      INTEGER NB
      DIMENSION NB(MKNBS)
      REAL PQ,PQF,SYM
      DIMENSION PQ(2,MKNT),PQF(2,MKNT),SYM(2,MKNT)
      INTEGER NPUC
      DIMENSION NPUC(MNPUN)
      INTEGER MPU,NT,NP

C  subroutine lattice_sums

C  NLS  : number of sublattices to be treated in lattice_sums (either 1 or NL, use NL!)
C  FLMS : output lattice sums F_s(l,m) from lattice_sums

      INTEGER NLS
      COMPLEX FLMS
      DIMENSION FLMS(MNL,MKLM)

C  subroutine bravais_layer_matrices (and composite_layer_matrices)

C  IT   : leave set to zero
C  LAY  : substrate (1) or overlayer (2) type layer - LAY = LATT(ILTYPE)
C  NLL  : number of sublattices for bravais_layer_matrices (NL for substrate, 1 for overlayer)
C  NA   : offset in beam list PQ for subsequent bravais_layer_matrices (to treat beam sets separately)
C  NS   : offset in scattering matrices for subsequent bravais_layer_matrices (to treat beam sets separately)
C  NM   : internal layer diffraction matrix dimension for bravais_layer_matrices
C  NAA  : number of beams in subsequent bravais_layer_matrices calculation
C  ROP,TOP: reflection and transmission matrices for bravais layer by bravais_layer_matrices
C  AMULT,CYLM: complex working spaces
C  FLM  : total lattice sum, added from individual FLMS
C  XEV,XOD: meant to be even and odd (lm)-components of X-matrix - note XEV has confusing
C         dimensions since also used in composite_layer_matrices in a different fashion
C  YLM  : used as Y-function & aux. array
C  YLME,YLMO: working spaces (angular eigenfunctions etc)
C  XEVST,XODST: intermediate storage for X-matrix from bravais_layer_matrices
C  IPLE,IPLO: also "working spaces"
C  REPSTO,TRAPSTO,REMSTO,TRAMSTO: storage arrays for layer diffraction matrices
C         (reflection, incidence from +x, transmission, inc. +x,
C         reflection, inc -x, transmission,inc. -x)
C  XEVSTO,XODSTO: permanent storage array for msmf x-matrices for each layer
C         unlike TENSOV, these must not be used as pointers.

      INTEGER IT
      INTEGER LAY,NLL,NA,NS,NM,NAA
      COMPLEX ROP,TOP
      DIMENSION ROP(MKNT,MKNT),TOP(MKNT,MKNT)
      COMPLEX AMULT,CYLM,FLM
      DIMENSION AMULT(MKNT),CYLM(MKNT,MLMMAX),FLM(MKLM)
      COMPLEX XEV,XOD
      DIMENSION XEV(MLEV,MLEV2),XOD(MLOD,MLOD)
      COMPLEX YLM,YLME,YLMO
      DIMENSION YLM(MLMMAX),YLME(MLEV),YLMO(MLOD)
      COMPLEX XEVST,XODST
      DIMENSION XEVST(MLEV,MLEV),XODST(MLOD,MLOD)
      INTEGER IPLE,IPLO
      DIMENSION IPLE(MLEV),IPLO(MLOD)
      COMPLEX REPSTO,TRAPSTO,REMSTO,TRAMSTO
      DIMENSION REPSTO(MNLTYPE,MKNT,MKNT),TRAPSTO(MNLTYPE,MKNT,MKNT) !Huge but used throughout
      DIMENSION REMSTO(MNLTYPE,MKNT,MKNT),TRAMSTO(MNLTYPE,MKNT,MKNT) !Huge but used throughout
      COMPLEX XEVSTO,XODSTO
      DIMENSION XEVSTO(MLEV,MLEV,MNBRAV2),XODSTO(MLOD,MLOD,MNBRAV2)

C  subroutine composite_layer_matrices

C  NLAY : dimension - number of sublayers in current composite_layer_matrices
C  NLAY2,LMG,L2M: variable dimensions for composite_layer_matrices
C  NTAU : number of different site types (t-matrices) in next composite_layer_matrices call
C  TAUNO: ID of site type ISITE in current composite_layer_matrices (t-matrices are passed via LPS and TSF,
C         contracted versions of STYPE and TMAT, to avoid unnecessary calls to subplane_scattering)
C  TSF  : temperature-corrected atomic t-matrices for use in composite_layer_matrices
C         - contains only t-matrices actually used in next composite_layer_matrices
C  LPS  : contains ID of t-matrix TSF(LPS(ISUB),...) belonging to subplane ISUB
C  LPSS : later storage array for reordered sublayer chemistry (subroutine sort_subplanes)
C  NORD : map between input sublayer number NORD(ILAY) and sublayer number ILAY
C         after sort_subplanes reordering
C  POS  : internal array for composite_layer_matrices that contains positions of sublayers of current layer
C  POSS : same as POS, but ordered by rising z (sim. to LPSS)
C  LMT  : variable dimension for tau-matrix in composite_layer_matrices (should be NTAU*LMMAX)
C  TV1  : unit cell area of composite layer
C  ROM,TOM: reflection and transmission matrix for composite layer, but incidence from
C           -x (cf. ROP TOP, declared for bravais_layer_matrices)
C  TAU  : contains tau-matrices for the sublayers of composite_layer_matrices
C  TAUG,TAUGM: derivates of tau matrix used during composite_layer_matrices
C  MGH  : contains identification of sublayer propagator positions in matrix GH
C  DRL  : inter-subplanar vectors after reordering by sort_subplanes
C  TEST : cutoff for rec. lattice sum in composite_layer_matrices
C  GH   : matrix containing inter-subplanar propagators for composite layer
C  RG   : inter-subplanar plane-wave phase shifts
C  TS,TG,VT,TH: working spaces for composite_layer_matrices
C  IPL  : working space for matrix inversions
C  XH   : working space for subroutine solve_pivoted
C  HGHD : working space for subroutine interplanar_propagators
C  RG1,RG2: working spaces for subroutine reflection_transmission_element
C  TENSOV: storage for intra-layer wavefield components of composite layer type
C         LCOMP(ILTYPE). In subroutines, Tensov is used as a pointer to the current
C         Tensor location. While not conforming to structured programming, this
C         method saves a considerable amount of time.

      INTEGER NLAY,NLAY2,LMG,NTAU,L2M
      INTEGER TAUNO
      DIMENSION TAUNO(MNSITE)
      COMPLEX TSF
      DIMENSION TSF(MNSUB,MLMAX1)
      INTEGER LPS,LPSS,NORD
      DIMENSION LPS(MNSUB),LPSS(MNSUB),NORD(MNSUB)
      DIMENSION POS(MNSUB,3),POSS(MNSUB,3)
      INTEGER LMT
      REAL TV1
      COMPLEX ROM,TOM
      DIMENSION ROM(MKNT,MKNT),TOM(MKNT,MKNT)
      COMPLEX TAU,TAUG,TAUGM
      DIMENSION TAU(MLMT,MLEV),TAUG(MLMT),TAUGM(MLMT)
      INTEGER MGH
      DIMENSION MGH(MNSUB,MNSUB)
      REAL DRL
      DIMENSION DRL(MNSUB2,3)
      INTEGER NUGH,NGEQ
      DIMENSION NUGH(MNSUB2),NGEQ(MNSUB2)
      REAL TEST
      DIMENSION TEST(MNSUB2)
      COMPLEX GH,RG,TS,TG,VT,TH
      COMPLEX RG_PERP ! Added MRiva 22021-09-21. Replaces the last 'row' of RG, which is now 2 instead of 3
      DIMENSION GH(MLMG,MLMMAX),RG(2,MNSUB,MKNT),TS(MLMN),TG(2*MLM2N) !make GH, RG allocatable
      DIMENSION RG_PERP(MKNT)
      DIMENSION VT(MLM2N),TH(MLMNI,MLMNI)
      INTEGER IPL
      DIMENSION IPL(MLMNI)
      COMPLEX XH,HGHD,RG1,RG2
      DIMENSION XH(MLEV),HGHD(MN),RG1(MNSUB),RG2(MNSUB)
      COMPLEX TENSOV
      DIMENSION TENSOV(2,MLMN,MKNT,MNCOMP) ! Huge, Tensors

C  dimensions for layer stacking

C  layer_doubling and combine_bulk_layers (for bulk)

C  RAMP,TAPP,RAPM,TAMM,RBMP,TBPP,RBPM,TBMM:
C  reflection and transmission matrices for bulk layers (RA later used
C  for DBG calls too) - nomenclature: R/T = reflection/transmission,
C  A/B = top/bottom bulk layer, P/M = exit to +/- x, P/M: incidence
C  from +/-x
C  S1,S2,S3,S4,PP,XS,JNT: used as working spaces (intermediate storage)
C       in layer_doubling, combine_bulk_layers, stack_layer and top_layer_amplitudes
C  PIVOT : Added 2021-08-30. Pivot part of matrix factorization.
C          Calculated by top_layer_multiple_scattering and used in top_layer_amplitudes
C  REBELO: reflection matrix of crystal below current layer
C  REABOV: reflection matrix after current layer stacking step
C  ASV  : current interlayer vector for stack_layer and top_layer_amplitudes
C  EFSCAM,EFSCAP: storage arrays for effective scattering matrices of each
C         stacked layer ISTACK - to be used later when retrieving the wave
C         field inside the crystal for various incident beams
C         Used as pointer to the correct array in subroutines (saves time & space)
C  WK   : working space for top_layer_amplitudes
C  XI   : outgoing amplitudes from crystal, for current incident beam
C  APLUS,AMINUS,ADOWN: for current incident beam, total wavefield
C         impinging on current layer (towards +x), current layer (towards -x),
C         and impinging downwards, onto next layer (towards +x)

      COMPLEX RAMP,TAPP,RAPM,TAMM,RBPM,TBMM,RBMP,TBPP
      DIMENSION RAMP(MKNT,MKNT),TAPP(MKNT,MKNT)
      DIMENSION RAPM(MKNT,MKNT),TAMM(MKNT,MKNT)
      DIMENSION RBMP(MKNT,MKNT),TBPP(MKNT,MKNT)
      DIMENSION RBPM(MKNT,MKNT),TBMM(MKNT,MKNT)
      COMPLEX S1,S2,S3,S4
      DIMENSION S1(MKNT,MKNT),S2(MKNT,MKNT),S3(MKNT,MKNT),S4(MKNT,MKNT)
      COMPLEX PP, XS
      DIMENSION PP(MKNT, 2), XS(MKNT)        ! MRiva: 2021-09-15. Swap dimensions of PP to improve looping
      INTEGER JNT, PIVOT
      DIMENSION JNT(MKNT), PIVOT(MKNT)
      INTEGER BEAMIN   ! Added 2021-08-27 Michele Riva. Index of current beam in beam set. Used in top_layer_amplitudes.
      INTEGER ANY_TENS ! Added 2021-08-30 Michele Riva. Used as flag to decide whether tensor output is required.
      COMPLEX REBELO,REABOV
      DIMENSION REBELO(MKNT,MKNT),REABOV(MKNT,MKNT)
      REAL ASV
      DIMENSION ASV(3)
      COMPLEX EFSCAM,EFSCAP
      DIMENSION EFSCAM(MKNT,MKNT,MNSTACK),EFSCAP(MKNT,MKNT,MNSTACK)
      COMPLEX WK
      DIMENSION WK(MKNT, 3)  ! 2021-08-30 Michele Riva: Swap dimensions to run loops on first index
      COMPLEX XI,APLUS,AMINUS,ADOWN
      DIMENSION XI(MKNT),APLUS(MKNT),AMINUS(MKNT),ADOWN(MKNT)

C  full dyn. output: intensities and outgoing amplitudes

C  AT   : outgoing intensities
C  ATP  : intensities of requested output beams only, written to file no. 7 (fd.out)
C  XIST : storage array for outgoing amplitudes, Tensor LEED
C         beams only

      REAL AT,ATP
      DIMENSION AT(MKNT),ATP(MNPUN)
      COMPLEX XIST
      DIMENSION XIST(MNT0)

C  Tensor component production, and output

C  A0LM  : "initially incident spherical wave amplitudes (Bravais layer atom)"
C  ALM   : "final incident spherical wave amplitudes (Bravais layer atom)"
C  AEV,AOD: working space of bravais_layer_amplitudes (even and odd lm-components of ALM)

      COMPLEX A0LM,ALM
      DIMENSION A0LM(MLMMAX),ALM(MLMMAX)
      COMPLEX AEV,AOD
      DIMENSION AEV(MLEV),AOD(MLOD)

Ctest
C  for outmat:

c      INTEGER NOUT
c      DIMENSION NOUT(5)

C  data statements

C  NCA IS DIMENSION OF CAA AS FUNCTION OF LMAX

      DATA NCA(1),NCA(2),NCA(3),NCA(4),NCA(5),NCA(6),NCA(7),
     +     NCA(8),NCA(9),NCA(10),NCA(11),NCA(12),NCA(13),
     +     NCA(14),NCA(15),NCA(16),NCA(17),NCA(18)/
     +     1,70,264,759,1820,3836,7344,13053,21868,34914,53560,
     +     79443,114492,160952,221408,298809,396492,518206/

C  NLMS IS DIMENSION OF CLM AS FUNCTION OF LMAX

      DATA NLMS(1),NLMS(2),NLMS(3),NLMS(4),NLMS(5),NLMS(6),NLMS(7),
     +     NLMS(8),NLMS(9),NLMS(10),NLMS(11),NLMS(12),NLMS(13),
     +     NLMS(14),NLMS(15),NLMS(16),NLMS(17),NLMS(18)/
     +     0,76,284,809,1925,4032,7680,13593,22693,36124,55276,
     +     81809,117677,165152,226848,305745,405213,529036/

C  common blocks

      COMMON E,VPI,TV,EMACH
      COMMON /SL/ARA1,ARA2,ARB1,ARB2,RBR1,RBR2,NL1,NL2
      COMMON /MS/LMAX,EPS,LITER
      COMMON /ADS/ASE,VPIS,VPIO,VV
      COMMON /BT/IT,T,T0,DRPER,DRPAR,DR0
	  COMMON /INPOT/EM,C1,C2,C3,C4,C5,C6,C7,C8, WORKFN


C  end header - begin actual computation

! AMI TODO: allocate some arrays here to reduce the bss size of the executable
! Allocate() TH, RG, GH etc.


      EMACH = MEMACH

C  set integers required for variable dimensions throughout code
C  (cf. PARAM)

      IDEG = MIDEG
      NL1  = MNL1
      NL2  = MNL2
      NL   = MNL

      KNBS = MKNBS
      KNT  = MKNT
      NPSI = MNPSI

      NPUN = MNPUN
      NT0  = MNT0

      NEL  = MNEL
      LMAX1= MLMAX1

      NSITE= MNSITE
      NLTYPE=MNLTYPE
      NNSUB= MNSUB
      NSTACK=MNSTACK

      NBRAV= MNBRAV

C*************************************************************
C read information required for entire calculation
C*************************************************************

C  subroutine read_input reads lateral lattice information, general
C  calculational features, beam list and phase shifts

      CALL read_input(5,6,NL,KNBS,KNT,NPUN,NPSI,NEL,LMAX1,IDEG,NL1,NL2,
     +                TITLE,LAT,CTRL,POT,VPI,EI,EF,DE,BMSET,TST,THETA,
     +                FI,IFORM,PHASE)

C  copy the result into the variables used by the remaining routines

      ARA1 = LAT%substrate_vector(:,1)
      ARA2 = LAT%substrate_vector(:,2)
      RAR1 = LAT%substrate_reciprocal(:,1)
      RAR2 = LAT%substrate_reciprocal(:,2)
      ARB1 = LAT%superlattice_vector(:,1)
      ARB2 = LAT%superlattice_vector(:,2)
      RBR1 = LAT%superlattice_reciprocal(:,1)
      RBR2 = LAT%superlattice_reciprocal(:,2)
      TVA = LAT%substrate_area
      TVB = LAT%superlattice_area
      IDEG = LAT%symmetry_degree
      NL1 = LAT%repetitions(1)
      NL2 = LAT%repetitions(2)
      NPUN = SIZE(BMSET%output)
      NPSI = SIZE(PHASE%energy)

      LMAX = CTRL%lmax
      EPS = CTRL%eps
      LITER = CTRL%liter
      L1 = LMAX+1

      ASE = POT%surface_distance
      VPIS = POT%vpi_substrate
      VPIO = POT%vpi_overlayer
      EM = POT%em
      C1 = POT%c(1)
      C2 = POT%c(2)
      C3 = POT%c(3)
      C4 = POT%c(4)
      C5 = POT%c(5)
      C6 = POT%c(6)
      C7 = POT%c(7)
      C8 = POT%c(8)
      WORKFN = POT%work_function

      TSTS = TST
      KNB = BMSET%set_size
      SPQF = BMSET%index
      SPQ = BMSET%momentum
      KSYM = BMSET%symmetry
      NPU = BMSET%output
      ES = PHASE%energy
      PHSS = PHASE%value

C  sublattice_equivalences compares substrate lattice and superlattice
C  for the benefit of lattice_sums

      CALL sublattice_equivalences(LAT,NL,V,VL,JJS)

C  subroutine read_geometry reads structural information for the reference
C  calculation (i.e. the vertical atomic arrangement within the
C  2D lateral unit mesh)

      CALL read_geometry(5,6,NEL,NSITE,NLTYPE,NNSUB,NSTACK,NBRAV,NL,
     +                   GEOM)

C  copy the result into the arrays used by the remaining routines

      CONC(1:NSITE,1:NEL) = GEOM%sites%concentration
      VIB(1:NSITE,1:NEL) = GEOM%sites%vibration_amplitude
      DO IGL = 1,NLTYPE
        LATT(IGL) = GEOM%layer_types(IGL)%lattice
        NSUB(IGL) = GEOM%layer_types(IGL)%n_subplanes
        LBRAV(IGL) = GEOM%layer_types(IGL)%bravais_index
        LCOMP(IGL) = GEOM%layer_types(IGL)%composite_index
        DO IGS = 1,NSUB(IGL)
          STYPE(IGL,IGS) = GEOM%layer_types(IGL)%site_type(IGS)
          DO IGP = 1,3
            SUBPOS(IGL,IGS,IGP) =
     +        GEOM%layer_types(IGL)%subplane_position(IGP,IGS)
          ENDDO
        ENDDO
      ENDDO

      TSLAB = GEOM%bulk_slab
      IF (TSLAB.EQ.0) THEN
        ASA = GEOM%bulk_unit_vector
        TOPLAYB = GEOM%bulk_top_layer
        BOTLAYB = GEOM%bulk_bottom_layer
        ASBULK = GEOM%bulk_internal_vector
      END IF
      ASB(1) = GEOM%min_distance_vector(1)

      DO IGL = 1,NSTACK
        LTYPE(IGL) = GEOM%stack(IGL)%layer_type
        LDIST(IGL,1:3) = GEOM%stack(IGL)%distance
        TENS(IGL) = GEOM%stack(IGL)%tensor_output
        IF (TENS(IGL).EQ.1) THEN
          DO IGS = 1,NSUB(LTYPE(IGL))
            LAYFILE(IGL,IGS) = GEOM%stack(IGL)%tensor_file(IGS)
          ENDDO
        END IF
      ENDDO

C  ANY_TENS = 1 if a tensor is requested for any layer (2021-08-26
C  Michele Riva). It decides whether top_layer_amplitudes recomputes the amplitudes
C  for NEXIT > 0 and whether CYLM is computed for all beams before
C  bravais_layer_amplitudes.
      ANY_TENS = 0
      DO ISTACK = 1, NSTACK
        IF (TENS(ISTACK).EQ.1) THEN
          ANY_TENS = 1
          EXIT
        ENDIF
      ENDDO

C*************************************************************
C open output files, write title and general information
C*************************************************************

      OPEN(7,FILE='fd.out')
      CALL write_spectrum_header(7,TITLE,BMSET)
      OPEN(8,FILE='amp.out')
      CALL write_spectrum_header(8,TITLE,BMSET)

      IOUT = 11
      DO ISTACK = 1,NSTACK,1
        IF (TENS(ISTACK).eq.1) THEN
          DO ISUB = 1,NSUB(LTYPE(ISTACK)),1

            OUTNO(ISTACK,ISUB) = IOUT
            CALL open_tensor_file(OUTNO(ISTACK,ISUB),
     +                            LAYFILE(ISTACK,ISUB),IFORM)
            IOUT=IOUT+1

          ENDDO
        END IF
      ENDDO

C*************************************************************
C prepare some general quantities for the calculation
C*************************************************************

C  correct beam selection criterion TST (formerly done in READIN)

      IF ((TSLAB.eq.1).and.(NSTACK.eq.1)) THEN
        TST = 0.
      ELSE
        TST=ALOG(TST)/(AMIN1(ASB(1),ASA(1)))
        TST=TST*TST
      END IF

C  temperatures no longer used but carried through the code,
C  thus set to default 100 - note they must be equal and not 0
C  if vibrational amplitudes from input are to be meaningful

      T0 = 100.
      T  = 100.

C  default code for fd. spectrum (fd.out)

      AIDENT = 0.0001

C  counters, variable array dimensions etc.

      LMMAX=(LMAX+1)**2
      KLM=(2*LMAX+1)*(2*LMAX+2)/2
      LEV=(LMAX+1)*(LMAX+2)/2
      LOD=LMMAX-LEV
      LEV2=2*LEV

C  compute CLEBSCH-GORDON COEFFICIENTS FOR COMPOSITE LAYER, CAA

      NCAA=NCA(LMAX)
      CALL composite_layer_coefficients(LMAX,CAA(1:NCAA))

C  compute CLEBSCH-GORDON COEFFICIENTS FOR MATRICES X AND TAU, CLM

      NLM=NLMS(LMAX)
      NFAC = MNFAC
      CALL matrix_coefficients(LMAX,CLM(1:NLM),FAC(1:NFAC))

C  compute PERMUTATIONS OF (L,M)-SEQUENCE LX,LXI,LT,LXM

      CALL lm_permutations(LMAX,LX(1:LMMAX),LXI(1:LMMAX),
     +                     LT(1:LMMAX),LXM(1:LMMAX))

C  compute CLEBSCH-GORDON COEFFICIENTS FOR COMPUTATION OF TEMPERATURE-
C  DEPENDENT PHASE SHIFTS, CPPP

      NN3=LMAX+1
      NN2=LMAX+1
      NN1=NN2+NN3-1


      CALL legendre_product_integrals(NN1,NN2,NN3,PPP,FAC(1:NFAC))

C*************************************************************
C  Loop over energies - calculate from initial to final energy
C  with a step width de
C*************************************************************

      EEV = EI

 100  CONTINUE

c  calculation of energy dependent inner potential from Rundgren's parameters
! Note AMI: reworked by LH; newest version of EEAS code no longer used 8 coefficient approximation... TODO?  << May be the problem! perhaps we can temporarily deactivate it (--> IF (ERED-1) 120,120,120)?

      IF (EM) 140,120,110

110   ERED = (EEV+WORKFN)/EM
      IF (ERED-1) 130,120,120

120   VV = WORKFN-MAX(C1+C2/sqrt(EEV+WORKFN+C3),C4)
      GOTO 150

130    VV = WORKFN-(C5+C6*ERED**2+C7*ERED**4+C8*ERED**6)
      GOTO 150

140   WRITE(6,*) "negative kinetic energy EM? Please correct!"
      STOP

150   CONTINUE

	  WRITE(6,*)
      WRITE(6,160) WORKFN
      WRITE(6,161) VV
160   FORMAT(16H work function =,F6.2,3H eV)
161   FORMAT(23H energy offset inside =,F6.2,3H eV)

      VV   =     VV/HARTREE

c  shift scattering energy by inner potential value VV

      E = EEV/HARTREE + VV

      write(6,*) "Energy in crystal: ", E, " Hartrees."
      write(6,*) "That's ", EEV, " eV in the vacuum."

C  SET LIMITING RADII ON LATTICE SUMS, POSSIBLY DIFFERENT FOR SUBSTRATE
C  (DCUTS) AND OVERLAYER (DCUTO) (currently DCUTO = DCUTS)
C  used in lattice_sums ...

      DCUTS =  - 5.0 * SQRT(2.0*E)/(AMIN1(VPI, - 0.05))
      DCUTO =  - 5.0 * SQRT(2.0*E)/(AMIN1(VPI, - 0.05))

C  compute components of incident vector parallel to surface

      KSQ = 2.0*(E-VV)
      AK  = SQRT(KSQ) * SIN(THETA)
      AK2 = AK * COS(FI)
      AK3 = AK * SIN(FI)

C  compute components of Tensor LEED output beams parallel to
C  surface

      DO IBEAM = 1,NT0

        DO I = 1,2
          PSQ(I,IBEAM) = SPQF(1,NPU(IBEAM)) * RAR1(I) +
     +                   SPQF(2,NPU(IBEAM)) * RAR2(I)
        ENDDO

        AK2M(IBEAM) = - (AK2 + PSQ(1,IBEAM))
        AK3M(IBEAM) = - (AK3 + PSQ(2,IBEAM))

      ENDDO

C*************************************************************
C  Calculate atomic t-matrices for each site type
C*************************************************************

      DR0 = 0.
      VSITE = 0.

      DO ISITE = 1,NSITE         ! These loops may be still swapped around, or, perhaps better, swap the indices of TMAT

        DO IL = 1,L1,1
          TMAT(ISITE,IL) = 0.
        ENDDO

        DO IEL = 1,NEL,1

          IF (CONC(ISITE,IEL).gt.0.) THEN
            DRPER = VIB(ISITE,IEL)
            DRPAR = VIB(ISITE,IEL)

            CALL atomic_tmatrix(IEL,L1,NPSI,NEL,NN1,NN2,NN3,ES,PHSS,E,
     +                  VSITE,PPP,DR0,DRPER,DRPAR,T0,T,AF,CAF,PHS,DEL,
     +                  CTAB,SUM,BJ)

            CALL accumulate_atomic_tmatrix(CONC(ISITE,IEL),CAF(1:L1),
     +                                     TMAT(ISITE,1:L1))

          END IF

        ENDDO

      ENDDO

CTest
c      write(6,*) "atomic t-matrices: "
c      DO ISITE=1,NSITE
c        DO IL=1,LMAX1
c          write(6,*) ISITE,IL,TMAT(ISITE,IL)
c        ENDDO
c      ENDDO

C*****************************************************************
C  begin loop over Tensor LEED output beams (incl. incident beam, NEXIT = 0)
C  NEXIT
C*****************************************************************

C  energy and imaginary potential of EPT; prepare_exit_beam sets its
C  k-parallel

      EPT%energy = E
      EPT%imaginary_potential = VPI

      DO NEXIT = 0, NT0,1

C*************************************************************
C  determine what part of the computation is necessary for
C  current beam and energy
C  mark 200: skip computation up to second layer
C  mark 300: skip entire computation for current beam

C*************************************************************

      CALL prepare_exit_beam(EPT,NEXIT,AK2,AK3,KSQ,AK2M,AK3M,
     +                       NT0,LAT,PSQ1,PSQ2,KNOWN,EMERGE,6)

      IF (KNOWN) GO TO 200
      IF (.NOT.EMERGE) GO TO 300

C*************************************************************
C  begin computation of scattering properties up to
C  2nd layer
C*************************************************************

      write(6,*) "Compute layer diffraction matrices, NEXIT =", NEXIT

C  choose appropriate beams
      CALL SELECT_BEAMS(KNBS,KNB,SPQ,SPQF,KNT,NPU,NPUN,
     &                  EPT%k_parallel(1),EPT%k_parallel(2),E,TST,
     &                  NB,PQ,PQF,NPUC,MPU,NT,NP)

C  compute lattice sums
C  (NLS = NL is necessary, cf. appendix B of Van Hove / Tong 1979)

      NLS = NL
!     While the next call seems not to depend on the beams, it
!     actually does via EPT (energy, k-parallel, imaginary potential),
!     whose k-parallel prepare_exit_beam may have changed above
      CALL  lattice_sums (FLMS,V,JJS,NL,NLS,DCUTS,LAT,LMAX,KLM,EPT)

C*************************************************************
C  compute (plane-wave) scattering matrices for each layer type
C  and (angular momentum) x-matrices
C*************************************************************

      DO ILTYPE = 1,NLTYPE,1

C  initialize working matrices

            DO J = 1,MKNT
              DO I = 1,MKNT
                ROP(I,J) = 0.
                TOP(I,J) = 0.
                ROM(I,J) = 0.
                TOM(I,J) = 0.
              ENDDO
            ENDDO

C  initialize storage

            DO J = 1,MKNT
              DO I = 1,MKNT
                REPSTO(ILTYPE,I,J)  = 0.
                TRAPSTO(ILTYPE,I,J) = 0.
                REMSTO(ILTYPE,I,J)  = 0.
                TRAMSTO(ILTYPE,I,J) = 0.
              ENDDO
            ENDDO

        IF (NSUB(ILTYPE).eq.1) THEN  ! Bravais layer

C          use bravais_layer_matrices to compute scattering matrices for a bravais layer

C  set default values for temp-treatment - obsolete
C  DRPER,DRPAR,DR0 not used - leave IT = 0 !

          IT=0
          DRPER=VIB(STYPE(ILTYPE,1),1)
          DRPAR=VIB(STYPE(ILTYPE,1),1)

          DO IL=1,LMAX1
            CAF(IL) = TMAT(STYPE(ILTYPE,1),IL)
            AF(IL) = TMAT(STYPE(ILTYPE,1),IL)
          ENDDO

          NM  = NT
          LAY = LATT(ILTYPE)

C  slightly different calls for substrate or overlayer types

C  START WITH OVERLAYER (LAY == 1)

          IF (LAY.eq.1) THEN

            TV  = TVB
            NLL = 1
            NA  = 0
            NAA = NT

            CALL bravais_layer_matrices(ROP,TOP,NAA,AMULT,
     +                       CYLM,PQ,NT,FLMS,FLM,V,NL,NA,
     +                       NLL,AF,CAF,LMAX,LX,LXI,LMMAX,KLM,XEV,XOD,
     +                       LEV,LOD,YLM,YLME,YLMO,IPLE,IPLO,CLM,NLM,
     +                       XEVST,XODST,EPT,TV)

C THEN BULK (LAY == 2)

          ELSE IF (LAY.eq.2) THEN

            TV  = TVA
            NLL = NL
            NA  = 0

            DO IBS = 1,KNBS

              NAA = NB(IBS)

              CALL bravais_layer_matrices(ROP,TOP,NAA,AMULT,
     +                         CYLM,PQ,NT,FLMS,FLM,V,NL,NA,
     +                         NLL,AF,CAF,LMAX,LX,LXI,LMMAX,KLM,XEV,XOD,
     +                         LEV,LOD,YLM,YLME,YLMO,IPLE,IPLO,CLM,NLM,
     +                         XEVST,XODST,EPT,TV)

              NA  = NA + NB(IBS)

            ENDDO

          END IF

C  Test ! TODO @MR can be removed?
c          write(6,*) "Diffraction matrices of layer type ",ILTYPE
c          call OUTMAT(ROP,TOP,ROP,TOP,NOUT,NT)

          DO J = 1,MKNT
            DO I = 1,MKNT
              REPSTO(ILTYPE,I,J)  = ROP(I,J)
              TRAPSTO(ILTYPE,I,J) = TOP(I,J)
              REMSTO(ILTYPE,I,J)  = ROP(I,J)
              TRAMSTO(ILTYPE,I,J) = TOP(I,J)
            ENDDO
          ENDDO

C  store X-matrix separately

          IF ((NL.eq.1).or.(LAY.eq.1)) THEN
            DO JLEV = 1,MLEV
              DO ILEV = 1,MLEV
                XEVSTO(ILEV,JLEV,LBRAV(ILTYPE)) = XEVST(ILEV,JLEV)
              ENDDO
            ENDDO
            DO JLOD = 1,MLOD
              DO ILOD = 1,MLOD
                XODSTO(ILOD,JLOD,LBRAV(ILTYPE)) = XODST(ILOD,JLOD)
              ENDDO
            ENDDO
          END IF

        ELSE  ! NSUB(ILTYPE) > 1, i.e., composite layer

C  For a composite layer use composite_layer_matrices instead of bravais_layer_matrices
C  set some default quantities

          NM   = NT

          NLAY = NSUB(ILTYPE)
          NLAY2= NLAY * (NLAY-1)/2
          LMG  = NLAY2*LMMAX*2
          LMN  = NLAY * LMMAX
          LM2N = 2 * LMN
          L2M  = MN

C  set sublattice characterisation

          NTAU = 0

          DO ISITE = 1,NSITE,1
            TAUNO(ISITE) = 0
          ENDDO

          DO ISUB=1,NSUB(ILTYPE),1

            IF (TAUNO(STYPE(ILTYPE,ISUB)).eq.0) THEN

              NTAU = NTAU+1
              TAUNO(STYPE(ILTYPE,ISUB)) = NTAU

              DO IL=1,LMAX1
                TSF(NTAU,IL) = TMAT(STYPE(ILTYPE,ISUB),IL)
              ENDDO

            END IF

            LPS(ISUB) = TAUNO(STYPE(ILTYPE,ISUB))

          ENDDO

C  copy sublayer positions onto correct grid POS

          CALL copy_subplane_positions(POS,SUBPOS,NLTYPE,NNSUB,NLAY,
     +                                 ILTYPE)

          LMT = NTAU*LMMAX
          LAY = LATT(ILTYPE)

          IF (LAY.eq.1) THEN              ! 'overlayer'

            TV1 = TVB
            NA  = 0
            NS  = 0
            NAA = NT

            CALL composite_layer_matrices(
     +         ROP, TOP, ROM, TOM, NAA, AMULT, CYLM, PQ, NT, FLMS, FLM,
     +         NL, LXI, LT, LXM, LMMAX, KLM, XEV, LEV, LEV2, TAU, LMT,
     +         TAUG, TAUGM, CLM, NLM, POS, POSS, MGH, NLAY, DRL, NLAY2,
     +         NUGH, NGEQ, TEST, GH, LMG, RG, RG_PERP, TS, LMN, TG,
     +         LM2N, VT, CAA, NCAA, TH, IPL, TSF, LPS, LPSS, NORD,
     +         NNSUB, LMAX1, XH, HGHD, L2M, RG1, RG2,
     +         TENSOV(:,:,:,LCOMP(ILTYPE)), NA, NS, LAY, NTAU, TSTS,
     +         TV1, DCUTS, LMAX, LAT, EPT
     +         )

          ELSE IF (LAY.eq.2) THEN        ! bulk

            TV1 = TVA
            NA = 0
            NS = 0

            DO IBS = 1, KNBS

              NAA = NB(IBS)

              CALL composite_layer_matrices(
     +           ROP, TOP, ROM, TOM, NAA, AMULT, CYLM, PQ, NT, FLMS,
     +           FLM, NL, LXI, LT, LXM, LMMAX, KLM, XEV, LEV, LEV2, TAU,
     +           LMT, TAUG, TAUGM, CLM, NLM, POS, POSS, MGH, NLAY, DRL,
     +           NLAY2, NUGH, NGEQ, TEST, GH, LMG, RG, RG_PERP, TS, LMN,
     +           TG, LM2N, VT, CAA, NCAA, TH, IPL, TSF, LPS, LPSS,
     +           NORD, NNSUB, LMAX1, XH, HGHD, L2M, RG1, RG2,
     +           TENSOV(:,:,:,LCOMP(ILTYPE)), NA, NS, LAY, NTAU, TSTS,
     +           TV1, DCUTS, LMAX, LAT, EPT
     +           )

              NA  = NA + NB(IBS)
              NS  = NS + NB(IBS)

            ENDDO

          END IF  ! Bravais vs composite

CTest
c          write(6,*) "Diffraction matrices of layer type ",ILTYPE
c          call OUTMAT(ROP,TOP,ROM,TOM,NOUT,NT)

          DO J = 1,MKNT
            DO I = 1,MKNT
              REPSTO(ILTYPE,I,J)  = ROP(I,J)
              TRAPSTO(ILTYPE,I,J) = TOP(I,J)
              REMSTO(ILTYPE,I,J)  = ROM(I,J)
              TRAMSTO(ILTYPE,I,J) = TOM(I,J)
            ENDDO
          ENDDO

        END IF

      ENDDO  ! ILTYPE, loop through layers to construct R,T matrices

C  bravais_layer_amplitudes needs CYLM for all NT beams. With KNBS > 1, bravais_layer_matrices
C  and composite_layer_matrices leave only rows 1..NB of the last beam set
C  (without the offset NA), so compute all NT rows here, if any
C  tensor is requested. AMULT is working space.

      IF (ANY_TENS.EQ.1) THEN
        CALL beams_ylm(CYLM,AMULT,PQ,NT,NT,0,EPT,LMAX,LMMAX,YLM)
      ENDIF

C*************************************************************
C  next, compute intra-crystal scattering matrices up to
C  second layer in plane wave representation
C*************************************************************

      IF (TSLAB.eq.0) THEN

C  compute bulk reflection matrix using layer_doubling instead of subref for generality
C  Since an alternating stacking sequence of two different layer types must be
C  possible in bulk (e.g. hcp stacking sequence, ordered alloys), a call to
C  combine_bulk_layers is necessary before!)

        DO JBEAM = 1,MKNT
          DO IBEAM = 1,MKNT

            RAMP(IBEAM,JBEAM) = REPSTO(TOPLAYB,IBEAM,JBEAM)
            TAPP(IBEAM,JBEAM) = TRAPSTO(TOPLAYB,IBEAM,JBEAM)
            RAPM(IBEAM,JBEAM) = REMSTO(TOPLAYB,IBEAM,JBEAM)
            TAMM(IBEAM,JBEAM) = TRAMSTO(TOPLAYB,IBEAM,JBEAM)

            RBMP(IBEAM,JBEAM) = REPSTO(BOTLAYB,IBEAM,JBEAM)
            TBPP(IBEAM,JBEAM) = TRAPSTO(BOTLAYB,IBEAM,JBEAM)
            RBPM(IBEAM,JBEAM) = REMSTO(BOTLAYB,IBEAM,JBEAM)
            TBMM(IBEAM,JBEAM) = TRAMSTO(BOTLAYB,IBEAM,JBEAM)

          ENDDO
        ENDDO

        CALL combine_bulk_layers(RAMP, TAPP, RAPM, TAMM, RBMP, TBPP,
     +                           RBPM, TBMM, ASBULK, NT, PQ, S1, S2, PP,
     +                           JNT, EPT)

        CALL layer_doubling(RAMP, TAPP, RBPM, TBMM, NT,  ! There still may be room for optimization by doing doubling with matrix inversion rather than iteration
     +                      S1, S2, S3, S4, RAPM, TAMM,  ! All used as working spaces only!
     +                      PP, JNT, PQ, ASA, EPT, CTRL)

        DO JBEAM = 1,MKNT,1
          DO IBEAM = 1,MKNT,1
            REABOV(IBEAM,JBEAM) = RAMP(IBEAM,JBEAM)
          ENDDO
        ENDDO

      ELSE

        DO JBEAM = 1,MKNT,1
          DO IBEAM = 1,MKNT,1
            REABOV(IBEAM,JBEAM) = CMPLX(0.,0.)
          ENDDO
        ENDDO

      END IF  ! TSLAB.eq.0, i.e., use a bulk reflection matrix or not

C  stack remaining layers up to second layer, feeding REBELO with the
C  reflection matrix of the previous step, REABOV, and save the effective
C  scattering matrices of each layer

CTest
c          write(6,*) "Bulk reflection matrix"
c          call OUTMAT(REABOV,REABOV,REABOV,REABOV,NOUT,NT)

      DO ISTACK = NSTACK,2,-1

        DO JBEAM = 1,MKNT
          DO IBEAM = 1,MKNT

            RAMP(IBEAM,JBEAM) = REPSTO(LTYPE(ISTACK),IBEAM,JBEAM)
            TAPP(IBEAM,JBEAM) = TRAPSTO(LTYPE(ISTACK),IBEAM,JBEAM)
            RAPM(IBEAM,JBEAM) = REMSTO(LTYPE(ISTACK),IBEAM,JBEAM)
            TAMM(IBEAM,JBEAM) = TRAMSTO(LTYPE(ISTACK),IBEAM,JBEAM)

            REBELO(IBEAM,JBEAM) = REABOV(IBEAM,JBEAM)

          ENDDO
        ENDDO

        DO I = 1,3
          ASV(I) = LDIST(ISTACK,I)
        ENDDO

        CALL stack_layer(RAMP, TAPP, RAPM, TAMM, REBELO, REABOV, ASV,   ! << optimize? TODO
     +                   NT, PQ, EFSCAM(:,:,ISTACK),
     +                   EFSCAP(:,:,ISTACK), XS, PP, JNT, EPT)

CTest
c          write(6,*) "reflection matrix with layer ",ISTACK
c          call OUTMAT(REABOV,REABOV,REABOV,REABOV,NOUT,NT)

      ENDDO  ! ISTACK

C*************************************************************
C  add top layer and compute outgoing amplitudes XI
C*************************************************************

      DO JBEAM = 1,MKNT
        DO IBEAM = 1,MKNT

          RAMP(IBEAM,JBEAM) = REPSTO(LTYPE(1),IBEAM,JBEAM)
          TAPP(IBEAM,JBEAM) = TRAPSTO(LTYPE(1),IBEAM,JBEAM)
          RAPM(IBEAM,JBEAM) = REMSTO(LTYPE(1),IBEAM,JBEAM)
          TAMM(IBEAM,JBEAM) = TRAMSTO(LTYPE(1),IBEAM,JBEAM)

        ENDDO
      ENDDO

      DO I = 1,3
        ASV(I) = LDIST(1,I)
      ENDDO

!     2021-08-26 Michele Riva: Compute the propagators for beams between
!     vacuum and top layer, as well as between top layer and the rest of
!     the stack. These are necessary in top_layer_amplitudes to compute the actual
!     amplitudes. The propagators are stored in WK.
      CALL top_layer_propagators(EPT, PQ, ASE, ASV, NT, WK)

!     2021-08-26 Michele Riva: Also compute the complex multiple-scattering
!     matrix between beams propagating right below the top layer and toward
!     the rest of the stack. The matrix is stored in S1. S1(i, j) is multiple
!     scattering of beam j (right below the top layer) into beam i after
!     an infinite number of 'reflections' between the rest of the stack and
!     the top layer from below, and propagated to right below the top layer
      CALL top_layer_multiple_scattering(RAPM, REABOV, WK, S1,
     +                                   PIVOT, NT)

C*************************************************************
C  continue computation here if diffraction matrices up to 2nd
C  layer were already known
C*************************************************************

 200  CONTINUE

!     2021-08-25 Michele Riva: move the check that was before
!     done in top_layer_amplitudes for each of the beams to be written out. This
!     makes sure that the current beam is one of those available in
!     the current beam set (PQ, selected via BEAMS).
!     BEAMIN is merely a control integer (== 0 if the current beam is
!     not found in the selected beam set).

      BEAMIN = 0
      DO I = 1, NT
        IF ((ABS(PSQ1 + PQ(1,I)) .LT. 1.E-05) .AND.
     &      (ABS(PSQ2 + PQ(2,I)) .LT. 1.E-05)) THEN
          BEAMIN = I
          EXIT
        ENDIF
      ENDDO
      IF (BEAMIN.EQ.0) THEN
        STOP 'BEAM NOT IN OUTPUT BEAMSET'
      ENDIF

!     2021-08-26 Michele Riva: Modify the call to top_layer_amplitudes (also reimplemented).
!     Amplitudes need to be recalculated (1) for the (0, 0) beam,
!     (NEXIT == 0) as this is when we output the IV curve intensities and (2)
!     if any Tensor is requested. top_layer_amplitudes actually produces the amplitudes,
!     both to compute the IV intensities below (in XI), and to work
!     out the tensors further below (via bravais_layer_amplitudes/sublayer_amplitudes). It is in top_layer_amplitudes that
!     the topmost layer is added on top of the stack, which up to now only
!     included the substrate (bulk) and the rest of the 'surface' layers.
      IF ((NEXIT.EQ.0).OR.(ANY_TENS.EQ.1)) THEN
        CALL top_layer_amplitudes(RAMP, TAPP, TAMM, REABOV, S1, PIVOT,
     +                            WK, XI, NT, APLUS, AMINUS, ADOWN,
     +                            BEAMIN)
        CONTINUE
      ENDIF

C*************************************************************
C  full dyn. part of calculation finished here - if NEXIT = 0,
C  write all available output before proceeding
C*************************************************************

      IF (NEXIT.eq.0) THEN

C  7 is output unit - file fd.out

        CALL beam_intensities(EPT,NT,XI,PQ,VV,THETA,FI,MPU,NPUC,
     +                        AT,ATP,XIST)
        CALL write_intensities(7,EEV,AIDENT,ATP(1:MPU))
        CALL write_beam_amplitudes(8,EEV,AIDENT,XIST(1:MPU))

        DO ISTACK = 1,NSTACK,1
          IF (TENS(ISTACK).eq.1) THEN
            DO ISUB = 1,NSUB(LTYPE(ISTACK)),1

              DO IL=1,LMAX1
                CAF(IL) = TMAT(STYPE(LTYPE(ISTACK),ISUB),IL)
              ENDDO

              CALL output_beam_amplitudes(NT,PQF,XI,SPQF,NT0,NPU,XIST)
              CALL write_tensor_energy(OUTNO(ISTACK,ISUB),IFORM,E,VPIS,
     +                                 VPIO,VV,CAF(1:L1),XIST(1:NT0))

            ENDDO
          END IF
        ENDDO

      END IF

C******************************************************************
C  next, produce and write Tensor components: output wavefield ALM
C  read Rous's PhD thesis for that, but beware a mix-up: his formula
C  is derived for an initial definition of delta t, ALM is correct for
C  his later definition (and so is his computational chapter)
C******************************************************************

      DO ISTACK = 1,NSTACK,1

C Michele Riva & Florian Kraushofer: add .and.(TENS(ISTACK).eq.1)
C to prevent unnecessary calculation in case no tensor output
C is required.

        IF ((ISTACK.ge.2).and.(TENS(ISTACK).eq.1)) THEN

C  compute (plane-wave) wave-field onto and from current layer using the
C  known wave-field from above

          DO IBEAM = 1,MKNT

            APLUS(IBEAM) = ADOWN(IBEAM)

          ENDDO

          CALL multiply_amplitudes(APLUS, AMINUS,
     +                             EFSCAM(:,:,ISTACK), NT)
          CALL multiply_amplitudes(APLUS, ADOWN,
     +                             EFSCAP(:,:,ISTACK), NT)

        END IF

C  produce ALM and output if desired


        IF (TENS(ISTACK).eq.1) THEN

          IF (NSUB(LTYPE(ISTACK)).eq.1) THEN

            ISUB = 1

            DO ILEV = 1,MLEV
              DO JLEV = 1,MLEV
                XEVST(ILEV,JLEV) =
     +             XEVSTO(ILEV,JLEV,LBRAV(LTYPE(ISTACK)))
              ENDDO
            ENDDO
            DO ILOD = 1,MLOD
              DO JLOD = 1,MLOD
                XODST(ILOD,JLOD) =
     +             XODSTO(ILOD,JLOD,LBRAV(LTYPE(ISTACK)))
              ENDDO
            ENDDO

            CALL bravais_layer_amplitudes(ALM,A0LM,APLUS,AMINUS,CYLM,
     +                  XODST,XEVST,IPLO,IPLE,LMAX,LMMAX,LOD,LEV,NT,LX,
     +                  AEV,AOD,EMACH)

            IF (NEXIT.eq.0) THEN
              CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB),
     +                  IFORM,NEXIT,0.,0.,AK2,AK3,ALM(1:LMMAX))
            ELSE
              CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB),
     +                  IFORM,NEXIT,PSQ(1,NEXIT),PSQ(2,NEXIT),
     +                  AK2M(NEXIT),AK3M(NEXIT),ALM(1:LMMAX))
            END IF

          ELSE

            LMN  = NSUB(LTYPE(ISTACK)) * LMMAX

            DO ISUB = 1,NSUB(LTYPE(ISTACK))

              DO IL=1,LMAX1
                CAF(IL) = TMAT(STYPE(LTYPE(ISTACK),ISUB),IL)
              ENDDO

              CALL sublayer_amplitudes(
     +             TENSOV(:,:,:,LCOMP(LTYPE(ISTACK))),ALM,
     +             APLUS,AMINUS,NT,ISUB,LMN,LMMAX,CAF,LMAX,LXM,EPT)

              IF (NEXIT.eq.0) THEN
                CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB),
     +                  IFORM,NEXIT,0.,0.,AK2,AK3,ALM(1:LMMAX))
              ELSE
                CALL write_tensor_amplitudes(OUTNO(ISTACK,ISUB),
     +                  IFORM,NEXIT,PSQ(1,NEXIT),PSQ(2,NEXIT),
     +                  AK2M(NEXIT),AK3M(NEXIT),ALM(1:LMMAX))
              END IF

            ENDDO

          END IF

        END IF

      ENDDO

C*************************************************************
C  end NEXIT LOOP
C*************************************************************

 300    CONTINUE

      ENDDO

C*************************************************************
C  delimit output files after each energy
C*************************************************************

      DO ISTACK = 1,NSTACK,1
        IF (TENS(ISTACK).eq.1) THEN
          DO ISUB = 1,NSUB(LTYPE(ISTACK)),1
            CALL write_tensor_delimiter(OUTNO(ISTACK,ISUB),IFORM)
          ENDDO
        END IF
      ENDDO

C*************************************************************
C  end energy loop - next energy, or terminate, if E.gt.EF
C*************************************************************

      EEV = EEV+DE

      IF (EEV.le.EF) THEN
        GO TO 100
      ELSE
        write(6,*) "Program ends with energy ", EEV-DE," eV."
      END IF

C*************************************************************
C  that's all, folks!
C*************************************************************

      END
