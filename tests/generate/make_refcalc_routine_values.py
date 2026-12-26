"""Generate the expected values of the ref-calc routine tests from the baseline.

Builds generate/refcalc_routines_legacy_driver.f against the baseline's
legacy lib/lib.tleed.f (gfortran -w, -O2 and -O0), runs it on every input
set defined in CASES below, checks that both builds give the same bits, and
writes the inputs (stdin of the driver) and the summaries of the results to
tier1/refcalc_routines/values.json, which tier1/test_refcalc_routines.py
compares with tier1/refcalc_routines/driver.f90 built against the tree under
test. Covered: of the statements of ref-calc.f that are routines of their
own in the free-form sources: the copies of the layer matrices of the
stacking; the copies of the X-matrices of one Bravais layer; the waves
passed to a layer in the tensor loop; the inner potential; the correction of
TST; the parallel momenta; the search for the current beam in the beam set;
the setup of a composite layer with repeated site types; the radius of the
lattice sums. Of the setup: CAAA, CELMG, LXGENT and CPPP
(arrays CAA, CLM, FAC, LX, LXI, LT, LXM, PPP) for every LMAX from 2 to 18,
and SLIND (V, VL, JJS) for the lattices in LATTICES, one of them with an
IDEG inconsistent with the lattices, so that the no-match result
JJS = NL + 1 is frozen. Of the energy loop: TSCATF (with PSTEMP and
BESSEL) and the concentration-weighted sum of its results over the elements
of a site (a vibrating site whose high-L phase shifts PSTEMP leaves zero
after an early exit, no vibration, no early exit, extrapolation above the
table of phase shifts, a mixed site); BEAMS over energy sweeps for normal and
oblique incidence, with one and with several beam sets, where beams stop
propagating as the energy falls; SPHRM_MOD on a grid of angles for every
LMAX from 2 to 18; BEAMS_YLM for each beam set of a beam list (nonzero
offsets, rows of CYLM beyond the set untouched) and for a window of the
list, at normal and oblique incidence; FMAT for the SLIND lattices and every
IDEG that fits them, at two energies and k-parallel values; and BEAMS, FMAT and
RSMF_SIMPLE (with XM and MFOLD_SIMPLE) chained as in ref-calc, for one and
for several beam sets (RA, TA, AMULT, CYLM, XEVST, XODST); the composite
layer: SRTLAY with GHMAT (GHD, SH, SB, GHSC), TAUMAT (XMT, CXMTXT) and
RTINV_SIMPLE (THMAT, TAUY_SIMPLE, MFOLT_SIMPLE; R/T top and bottom, TSTORE)
on sublayer stacks of Ir(100)-(2x1)-O (three sublayers; coplanar sublayers
in arrays for three; four sublayers with equal interplanar vectors, and with
vectors that differ only in the third or only in the first (normal)
component; with vectors that differ by just under and just over the
tolerance 0.001 bohr of the equal-vector test;
sublayers out of order along the normal; t-matrices scaled up so that the
elimination of CXMTXT interchanges rows, also from the last row and among
several candidates), at normal and oblique incidence,
for LMAX < MLMAX, for one call over all beams and for one call per beam set
(offsets NA, NS > 0), as overlayer and as bulk layer; and FMAT with a
superlattice vector 0.15 % longer than the substrate vector (first and second). The stacking of layers: SUBRAS_BLAS (with TLRTA_BLAS), DBLGAS_MOD and DBGT_MOD on
matrices of made-up asymmetric layers (random phases; those of DBGT also of the
composite layer of RTINV_SIMPLE) of n beams packed in buffers of mknt * mknt
(n < mknt and n = mknt), at normal and oblique incidence, with one beam
(the scalar branch of SUBRAS_BLAS), and for SUBRAS_BLAS also not converged
within LITER, converged exactly at LITER, and EPS = 0 (the stdout, with the
per-iteration lines, NO CONV and the stop, is compared as well). Of the top
layer: GET_TOPLAY_PROPAGATORS (oblique incidence, an interlayer vector with
lateral components, evanescent beams), and chained with it
GET_TOPLAY_MULTSCATT and ADREF2T (NT < MKNT and NT = MKNT, the beam from
vacuum IIN = 1 and IIN > 1, which leaves XI as it was, rows interchanged by
CGETRF); MULTAMP_OPT; the tensor amplitudes: FINAL1 (rows interchanged by
ZGE, matrices with zeros and entries below EMACH) and FINALOV (NLAYER 1 and
more, LMN < MLMN, a |CAF| below 1e-6); DECIDE for a sequence of exit beams
(incident, evanescent, known, unknown through a fractional beam, NEXIT = 1
at oblique incidence; its stdout is compared); the intensities of
RINT_SIMPLE (evanescent beams, NPUC = 0) and the beam search of OUTXIST (a
beam that is not in the beam set, one that is in it twice). Phase shifts
and beam lists are those of the tier-1 cases in tests/cases. Arrays are
summarized by their count, a SHA-256 of their bits and their first values
(harness/routine_blocks.py).

The results of the cases whose ids start with a key of LIVE_ARRAYS are
live for the arrays it lists ("*": all, and the stdout): of the routines driven
here only RSMF_SIMPLE (RA, TA), RTINV_SIMPLE (R_TOP, T_TOP, R_BOT, T_BOT,
TSTORE), SUBRAS_BLAS, DBLGAS_MOD and DBGT_MOD call BLAS/LAPACK (CGETRF,
CGETRS, CGEMM; of the top layer GET_TOPLAY_MULTSCATT and ADREF2T, so all
their arrays and those of ADREF2T are live, and only WK is stored), and these results can differ in the last
bit between OpenBLAS and the reference BLAS (all other arrays, of these and
of all other cases, are bit-identical under both; TAUMAT inverts with its
own elimination, CXMTXT). values.json holds the other arrays of these cases
and lists the live ones under "live"; the tier-1 test builds this driver
from the baseline tree (build_legacy_driver) and compares them with its
output, run with the same BLAS/LAPACK as the driver under test.

Result of the -O2 versus -O0 comparison (gfortran 15.2): every array of
every case is bit-identical in the two builds; the generator stops with an
error otherwise.

Usage (env tl-tests):
    python -m generate.make_refcalc_routine_values --tl-root=<baseline tree> \
        [--allow-non-baseline]
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-11-11'
__license__ = 'GPLv3+'

import json
import re
import struct
import subprocess
from pathlib import Path

import numpy as np

from generate.baseline_tree import GeneratorError
from generate.routine_values import hex32 as _hex
from generate.routine_values import generate, main, run_driver
from harness.routine_blocks import read_blocks, summarize

TESTS_DIR = Path(__file__).parents[1]
LEGACY_DRIVER = Path(__file__).with_name("refcalc_routines_legacy_driver.f")
VALUES = TESTS_DIR / "tier1" / "refcalc_routines" / "values.json"
LINK = ["-llapack", "-lblas"]
# cases with legacy results that depend on the BLAS/LAPACK the driver runs
# with, and those results
LIVE_ARRAYS = {
    "rsmf_": ("RA", "TA"),
    "rtinv_": ("R_TOP", "T_TOP", "R_BOT", "T_BOT", "TSTORE"),
    "subras_": ("*",),
    "dblgas_": ("*",),
    "dbgt_": ("*",),
    "toplay_": ("S1", "PIVOT", "AMP0", "AMP1", "AMP2", "XI"),
    }
LMAX_RANGE = range(2, 19)  # the range of the DATA tables NCA and NLMS

_F32 = np.float32
_BOHR = _F32(0.529177)
_PI = _F32(3.14159265)
_SQ = (2.88, 0.0), (0.0, 2.88)
_IR = (2.7116, 0.0), (0.0, 2.7116)
_HEX = (2.556, 0.0), (-1.278, 2.2136)

# (id, what, substrate vectors, superlattice vectors, IDEG, NL1, NL2); vectors
# in Angstrom as in FIN (F9.4), the substrate vectors as the (1x1) cell
LATTICES = [
    ("ag100", "p(1x1) square (Ag(100) of tier 1)", _SQ, _SQ, 4, 1, 1),
    ("cu111", "p(1x1) hexagonal, IDEG 3 (Cu(111) of tier 1)", _HEX, _HEX, 3, 1, 1),
    ("ir100_2x1", "p(2x1) rectangular, IDEG 2 (Ir(100)-O of tier 1)",
     _IR, ((5.4232, 0.0), (0.0, 2.7116)), 2, 2, 1),
    ("square_p2x2", "p(2x2) square, IDEG 4",
     _SQ, ((5.76, 0.0), (0.0, 5.76)), 4, 2, 2),
    ("square_c2x2", "c(2x2) square (non-rectangular superlattice), IDEG 4",
     _SQ, ((2.88, 2.88), (2.88, -2.88)), 4, 2, 1),
    ("hex_p1x1_ideg6", "p(1x1) hexagonal, IDEG 6", _HEX, _HEX, 6, 1, 1),
    ("hex_p2x2_ideg3", "p(2x2) hexagonal, IDEG 3",
     _HEX, ((5.112, 0.0), (-2.556, 4.4272)), 3, 2, 2),
    ("hex_p2x2_ideg6", "p(2x2) hexagonal, IDEG 6",
     _HEX, ((5.112, 0.0), (-2.556, 4.4272)), 6, 2, 2),
    ("hex_r3_ideg3", "hexagonal (sqrt3 x sqrt3) R30, IDEG 3",
     _HEX, ((3.834, 2.2136), (-3.834, 2.2136)), 3, 3, 1),
    ("hex_r3_ideg6", "hexagonal (sqrt3 x sqrt3) R30, IDEG 6",
     _HEX, ((3.834, 2.2136), (-3.834, 2.2136)), 6, 3, 1),
    ("square_p2x2_ideg3", "p(2x2) square with IDEG 3, inconsistent with the "
     "lattices: the 120-degree rotations of the sublattices other than the "
     "first match none, so JJS = NL + 1 for them",
     _SQ, ((5.76, 0.0), (0.0, 5.76)), 3, 2, 2),
]


def _reciprocal(a):
    """Reciprocal vectors of the cell a (rows: first and second basis vector) as
    read_input of ref-calc computes them, in 32-bit arithmetic."""
    area = _area(a)
    atv = _F32(2) * _PI / area
    return [(a[1][1] * atv, -a[1][0] * atv), (-a[0][1] * atv, a[0][0] * atv)]


def _bohr_cell(cell):
    """The cell (rows: basis vectors, in Angstrom) in bohr, as ref-calc has it."""
    return [[_F32(x) / _BOHR for x in vec] for vec in cell]


def _lattice_lines(substrate, superlattice, ideg, nl1, nl2):
    """The stdin lines of a lattice: the cells as read_input of ref-calc
    leaves them (Angstrom to bohr), and the reciprocal superlattice."""
    a, b = _bohr_cell(substrate), _bohr_cell(superlattice)
    rb = _reciprocal(b)
    values = [*a[0], *a[1], *b[0], *b[1], *rb[0], *rb[1]]
    return [f"{ideg} {nl1} {nl2}", *map(_hex, values)]


CASES_DIR = TESTS_DIR / "cases" / "refcalc"
_HARTREE = _F32(27.211396)
# the energy offset inside the crystal (eV) and the imaginary part of the
# energy (V0i of the tier-1 inputs), and the beam-selection criterion that
# ref-calc derives from TST = 0.001 and an interlayer distance of 2.0365 A
_INNER_EV = 10.0
_VPI = -_F32(4.5) / _HARTREE
_TST = _F32((np.log(_F32(0.001)) / (_F32(2.0365) / _BOHR))**2)
# up and down again: NPUC is not reset between the energies, so a beam to be
# output that propagates on the way up and not on the way down must read zero
_SWEEP_EV = (10.0, 20.0, 35.0, 60.0, 100.0, 150.0, 250.0,
             150.0, 100.0, 60.0, 35.0, 20.0, 10.0)


def _read_fin(case, run):
    """The pieces of the input of a tier-1 run that the routine cases use:
    cells, beam sets (index pairs), theta and phi (degrees), and the phase
    shift table of the first LMAX + 1 values of the elements in a format-1
    file: (energies in Hartree, values[energy][element][l])."""
    lines = (CASES_DIR / case / "inputs" / f"FIN_{run}").read_text().splitlines()
    cells = [[float(x) for x in lines[i].split()[:2]] for i in range(2, 6)]
    i = 7
    sets = []
    while "TST" not in lines[i]:
        n = int(lines[i])
        sets.append([tuple(float(x) for x in ln.split()[:2])
                     for ln in lines[i + 1:i + 1 + n]])
        i += n + 1
    theta, phi = (float(x) for x in lines[i + 2].split()[:2])
    lmax = int(lines[i + 5].split()[0])
    j = next(k for k, ln in enumerate(lines) if "PSFORMAT" in ln) + 2
    nel = int(lines[j].split()[0])
    j += 1
    energies, values = [], []
    while not lines[j].startswith("---"):
        energies.append(_F32(lines[j][:7]))
        values.append([[_F32(x) for x in
                        (lines[j + 1 + 2 * k][i7:i7 + 7] for i7 in range(0, 70, 7))][:lmax + 1]
                       for k in range(nel)])
        j += 1 + 2 * nel
    return {"cells": cells, "sets": sets, "theta": theta, "phi": phi,
            "lmax": lmax, "es": energies, "phases": values}


def _crystal_energy(ev):
    """Energy in the crystal (Hartree) for the vacuum energy ev (eV)."""
    return _F32(ev) / _HARTREE + _F32(_INNER_EV) / _HARTREE


def _k_parallel(ev, theta, phi):
    """Parallel components of the incident wave vector (bohr^-1)."""
    ksq = _F32(2) * (_F32(ev) / _HARTREE)
    k = np.sqrt(ksq) * np.sin(_F32(np.radians(theta)))
    return k * np.cos(_F32(np.radians(phi))), k * np.sin(_F32(np.radians(phi)))


def _beam_lines(fin):
    """knbs, set sizes, then the momenta (substrate reciprocal vectors) and
    index pairs of all beams as the driver's BEAMS and RSMF inputs have them."""
    rec = _reciprocal(_bohr_cell(fin["cells"][:2]))
    beams = [b for s in fin["sets"] for b in s]
    spq = [_F32(i1) * rec[0][c] + _F32(i2) * rec[1][c] for i1, i2 in beams for c in (0, 1)]
    spqf = [_F32(x) for b in beams for x in b]
    return [str(len(fin["sets"])), " ".join(str(len(s)) for s in fin["sets"])], spq, spqf


def _beams_stdin(fin, theta, phi, energies):
    head, spq, spqf = _beam_lines(fin)
    lines = ["BEAMS", head[0], head[1], "4", "2 6 10 14", _hex(_TST),
             *map(_hex, spq), *map(_hex, spqf), str(len(energies))]
    for ev in energies:
        ak2, ak3 = _k_parallel(ev, theta, phi)
        lines += map(_hex, [_crystal_energy(ev), ak2, ak3])
    return lines


def _tscatf_stdin(table, lmax, nel, energy, site):
    """TSCATF input: the phase shift table cut to lmax and nel elements, the
    energy (Hartree), and the site as [(iel, concentration, vibration)] or
    [(iel, concentration, vibration perpendicular, vibration parallel)]."""
    es = table["es"]
    phss = [[[table["phases"][ie][iel][l] for l in range(lmax + 1)]
             for iel in range(nel)] for ie in range(len(es))]
    flat = [phss[ie][iel][l] for l in range(lmax + 1) for iel in range(nel)
            for ie in range(len(es))]
    lines = ["TSCATF", f"{lmax} {nel} {len(es)}", *map(_hex, es), *map(_hex, flat),
             _hex(energy), str(len(site))]
    for iel, conc, vib, *parallel in site:
        lines += [str(iel), _hex(conc), _hex(vib), _hex(*parallel or [vib])]
    return lines


def _sphrm_stdin():
    """SPHRM input: real and complex direction cosines on a grid of angles."""
    points = []
    for theta in (0.0, 15.0, 35.0, 60.0, 80.0, 89.5):
        for phi in ((0.0,) if theta == 0.0 else (0.0, 40.0, 135.0, 250.0)):
            t, f = _F32(np.radians(theta)), _F32(np.radians(phi))
            points.append(((np.cos(t), 0.0), (np.sin(t) if theta else _F32(0.0), 0.0),
                           (np.cos(f), np.sin(f))))
    for sinh, phi in ((0.7, 30.0), (1.5, 100.0), (0.1, 200.0)):  # evanescent beams
        f = _F32(np.radians(phi))
        ct = (0.0, _F32(sinh))
        points.append((ct, (_F32(np.sqrt(1 + sinh**2)), 0.0), (np.cos(f), np.sin(f))))
    values = [v for k in range(3) for p in points for v in p[k]]
    return ["SPHRM", str(len(points)), *map(_hex, values)]


def _bylm_stdin(fin, lmax, ev, angles):
    """BYLM input: the beam list of fin at the energy ev (eV)."""
    ak2, ak3 = _k_parallel(ev, *angles)
    head, spq, spqf = _beam_lines(fin)
    return ["BYLM", *map(_hex, [_crystal_energy(ev), _VPI, ak2, ak3]), str(lmax),
            *head, _hex(_TST), *map(_hex, spq), *map(_hex, spqf)]


def _fmat_stdin(substrate, superlattice, ideg, nl1, nl2, lmax,
                incidences=((50.0, (0.0, 0.0)), (120.0, (15.0, 25.0)))):
    """FMAT input: the incidences (energy in eV, angles) in turn; by default
    normal incidence at 50 eV and oblique incidence at 120 eV."""
    lines = ["FMAT", *_lattice_lines(substrate, superlattice, ideg, nl1, nl2),
             str(lmax), str(len(incidences))]
    for ev, angles in incidences:
        ak2, ak3 = _k_parallel(ev, *angles)
        lines += map(_hex, [_crystal_energy(ev), _VPI, ak2, ak3])
    return lines


def _area(cell):
    """The area of the unit cell spanned by the vectors cell[0], cell[1]."""
    return abs(cell[0][0] * cell[1][1] - cell[1][0] * cell[0][1])


def _rsmf_stdin(fin, ideg, nl1, nl2, lmax, ev, angles, mode):
    """RSMF input: the lattices and beam list of fin at the energy ev (eV);
    the atomic t-matrix of its first phase shifts, as sin(d) exp(i d)."""
    cells = _bohr_cell(fin["cells"])
    tv = _area(cells[2:] if mode == "O" else cells[:2])
    ak2, ak3 = _k_parallel(ev, *angles)
    delta = [fin["phases"][0][0][l] if l < len(fin["phases"][0][0]) else _F32(0)
             for l in range(lmax + 1)]
    tmat = [x for d in delta for x in
            ((np.sin(d) * np.cos(d)), (np.sin(d) * np.sin(d)))]  # sin(d) exp(i d)
    head, spq, spqf = _beam_lines(fin)
    return ["RSMF", *_lattice_lines(fin["cells"][:2], fin["cells"][2:], ideg, nl1, nl2),
            str(lmax),
            *map(_hex, [_crystal_energy(ev), _VPI, ak2, ak3, tv]), mode,
            *map(_hex, tmat), *head, _hex(_TST), *map(_hex, spq), *map(_hex, spqf)]


def _read_layers(case, run):
    """The layer types of a tier-1 input: [{"lay": LAY, "subs": [(site
    type, x, y, z)]}] with the coordinates in Angstrom (x along the surface
    normal)."""
    lines = (CASES_DIR / case / "inputs" / f"FIN_{run}").read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if "NLTYPE" in ln)
    layers = []
    for _ in range(int(lines[i].split()[0])):
        i += 1
        while lines[i].startswith("-"):
            i += 1
        nsub = int(lines[i + 1].split()[0])
        subs = [(int(w[0]), *(float(x) for x in w[1:4]))
                for w in (ln.split() for ln in lines[i + 2:i + 2 + nsub])]
        layers.append({"lay": int(lines[i].split()[0]), "subs": subs})
        i += 1 + nsub
    return layers


def _sublayer(layer, isub):
    """Sublayer isub (0-based) of a layer type, zeros beyond its last one."""
    return layer["subs"][isub] if isub < len(layer["subs"]) else (0, 0.0, 0.0, 0.0)


def _composite_stdin(name, fin, layers, setup):
    """The stdin of a composite-layer case (GHMAT, TAUMAT or RTINV): the
    layer type setup["layer"] (1-based) of layers on the lattice of fin, as
    ref-calc sets it up: the t-matrices of its site types contracted to
    those in use (TSF, LPS), the sublayer positions of all layer types
    (SUBPOS(layer type, sublayer, 3), in bohr), the incidence, and the beam
    list of fin. In mode O one call covers all beams, in mode B one call
    per beam set."""
    lmax, mlmax, mnsub = setup["lmax"], setup["mlmax"], setup["mnsub"]
    layer = layers[setup["layer"] - 1]
    lay = layer["lay"]
    cells = _bohr_cell(fin["cells"])
    tv = _area(cells[2:] if lay == 1 else cells[:2])
    ak2, ak3 = _k_parallel(setup["ev"], *setup["angles"])
    subpos = [_F32(_sublayer(lay_, isub)[1 + k]) / _BOHR for k in range(3)
              for isub in range(mnsub) for lay_ in layers]
    sites = {}
    lps = []
    tsf = [[(_F32(0), _F32(0))] * (mlmax + 1) for _ in range(mnsub)]
    for site, *_ in layer["subs"]:
        if site not in sites:
            sites[site] = len(sites) + 1
            for l in range(lmax + 1):
                d = fin["phases"][0][site - 1][l]
                tsf[sites[site] - 1][l] = (np.sin(d) * np.cos(d), np.sin(d) * np.sin(d))
                scale = setup.get("tsf_scale", 1)
                if isinstance(scale, dict):
                    scale = scale.get(site, 1)
                tsf[sites[site] - 1][l] = tuple(_F32(scale) * x for x in tsf[sites[site] - 1][l])
        lps.append(sites[site])
    tsf_flat = [x for l in range(mlmax + 1) for row in tsf for x in row[l]]
    head, spq, spqf = _beam_lines(fin)
    return [name, *_lattice_lines(fin["cells"][:2], fin["cells"][2:], setup["ideg"],
                                  setup["nl1"], setup["nl2"]),
            str(lmax), f"{mlmax} {mnsub} {len(layer['subs'])} {lay} {len(layers)} "
            f"{setup['layer']}", setup["mode"],
            *map(_hex, [_crystal_energy(setup["ev"]), _VPI, ak2, ak3, tv, _F32(0.001)]),
            *map(_hex, subpos), str(len(sites)), " ".join(map(str, lps)),
            *map(_hex, tsf_flat), *head, _hex(_TST), *map(_hex, spq), *map(_hex, spqf)]


def _complex_lines(m):
    """The complex values of the array m, real part first, as stdin lines."""
    return [_hex(x) for z in np.asarray(m, dtype=np.complex64).ravel() for x in (z.real, z.imag)]


def _layer_matrices(rng, n, reflection):
    """Reflection and transmission matrices (RA, TA, RB, TB) of a made-up
    asymmetric layer of n beams: reflection and transmission from above
    differ from those from below. The reflection has the entries of
    random phase and an amplitude of the order reflection / sqrt(n); the
    transmission is dominated by its diagonal, of the size 0.8."""
    def noise(amplitude):
        return (rng.uniform(-1, 1, (n, n)) + 1j * rng.uniform(-1, 1, (n, n))) * amplitude

    def transmit():
        diag = 0.8 * (0.8 + 0.2 * rng.uniform(size=n)) * np.exp(
            2j * np.pi * rng.uniform(size=n))
        return np.diag(diag) + noise(0.1 / np.sqrt(n))

    reflect = lambda: noise(reflection / np.sqrt(n))
    return [m.astype(np.complex64) for m in (reflect(), transmit(), reflect(), transmit())]


def _stacking_stdin(name, n, mknt, matrices, setup, liter=None, eps=None, pq=None):
    """The stdin of a layer-stacking case (SUBRAS, DBLGAS or DBGT): n beams
    of the beam list of setup["fin"] (the first n beams), in buffers of
    mknt * mknt entries; energy and incidence of setup, the interlayer vector
    setup["asd"] in bohr, and the n x n matrices in the order of the
    arguments of the routine. SUBRAS has liter (default 10, the value of the
    tier-1 inputs) and eps (default 0.001). pq (2n values) replaces the
    momenta of the first n beams of the list."""
    if pq is None:
        pq = _beam_lines(setup["fin"])[1][:2 * n]
    ak2, ak3 = _k_parallel(setup["ev"], *setup["angles"])
    head = [name, f"{n} {mknt}"]
    if name == "SUBRAS":
        head += [str(10 if liter is None else liter), _hex(_F32(0.001 if eps is None else eps))]
    return [*head,
            *map(_hex, [_crystal_energy(setup["ev"]), _VPI, ak2, ak3, *setup["asd"]]),
            *map(_hex, pq),
            *[line for m in matrices for line in _complex_lines(m)]]


_AG = _read_fin("ag100_mix", "E141_L08")
_AG_OBL = _read_fin("ag100_oblique", "E141_L08")
_IR = _read_fin("ir100_2x1_o", "E118_L07")
_CU = _read_fin("cu111", "E140_L07")
_TABLE = {"es": _AG["es"][::8], "phases": _AG["phases"][::8]}
_E_TABLE = _TABLE["es"][3] * _F32(1.1)  # between two tabulated energies
_E_EARLY = _TABLE["es"][0] + (_TABLE["es"][1] - _TABLE["es"][0]) * _F32(0.3)
_E_ABOVE = _TABLE["es"][-1] * _F32(1.3)  # above the last one: extrapolation
_VIB = _F32(0.18)  # about 0.1 Angstrom in bohr
if not _TABLE["es"][0] < _E_TABLE < _TABLE["es"][-1] < _E_ABOVE:
    raise GeneratorError("the energies of the TSCATF cases do not fit the table")

# (id, what, number of L values, element count, energy, site)
_TSCATF_CASES = [
    ("vibrating", "a vibrating Ag site; PSTEMP exits early, the DEL of L > 6 stay zero",
     8, 2, _E_EARLY, [(1, _F32(1), _VIB)]),
    ("no_vibration", "VIB = 0 (the small-FALFE branch of PSTEMP)",
     8, 2, _E_TABLE, [(1, _F32(1), _F32(0))]),
    ("no_early_exit", "a vibrating Pd site at LMAX = 2: PSTEMP never exits early",
     2, 2, _E_TABLE, [(2, _F32(1), _VIB)]),
    ("extrapolation", "an energy above the table of phase shifts",
     8, 2, _E_ABOVE, [(1, _F32(1), _VIB)]),
    ("anisotropic", "different vibration amplitudes perpendicular and parallel "
     "to the surface (averaged to DR)",
     8, 2, _E_TABLE, [(1, _F32(1), _VIB, _F32(1.7) * _VIB)]),
    ("ata_mix", "a mixed site: Ag 0.7, Pd 0.3 with other vibration amplitudes, "
     "and an element of concentration 0 that is skipped",
     8, 2, _E_TABLE, [(1, _F32(0.7), _VIB), (2, _F32(0.3), _F32(1.2) * _VIB),
                      (1, _F32(0), _VIB)]),
]
# (id, what, input data, angles of incidence)
_BEAM_CASES = [
    ("ag100_normal", "one beam set, normal incidence", _AG, (0.0, 0.0)),
    ("ag100_oblique", "one beam set, oblique incidence", _AG_OBL,
     (_AG_OBL["theta"], _AG_OBL["phi"])),
    ("ir100_sets_normal", "p(2x1) superstructure, two beam sets, normal incidence",
     _IR, (0.0, 0.0)),
    ("ir100_sets_oblique", "p(2x1) superstructure, two beam sets, oblique incidence",
     _IR, (20.0, 10.0)),
]
# (id, what, input data, LMAX, energy (eV), angles)
_BYLM_CASES = [
    ("ir100_sets_normal", "two beam sets (offset > 0), normal incidence",
     _IR, 7, 100.0, (0.0, 0.0)),
    ("ir100_sets_oblique", "two beam sets (offset > 0), oblique incidence",
     _IR, 7, 100.0, (20.0, 10.0)),
    ("ir100_sets_low_energy", "two beam sets, oblique incidence, at an energy "
     "where beams are evanescent", _IR, 4, 20.0, (30.0, 70.0)),
    ("cu111_oblique", "one beam set, hexagonal lattice, oblique incidence",
     _CU, 5, 80.0, (15.0, 20.0)),
    ("ag100_theta0p05", "one beam set, almost normal incidence",
     _AG_OBL, 6, 45.0, (0.05, 30.0)),
]
# FMAT: the lattices of SLIND with their IDEG, 180-degree axes (IDEG 2) of
# lattices of a higher symmetry, and 20 x 1 and 1 x 20 superlattices (IDEG 2)
# whose sublattice vectors fall at 0.05, ..., 0.95 of a superlattice vector
# (the folding of the sublattice vectors into the superlattice cell moves
# them only for fractions beyond 0.999 or below -0.001 and 0.001), also
# along the opposite direction of the vectors
_SQ_20 = 20 * 2.88
_FMAT_LATTICES = [row for row in LATTICES if row[0] != "square_p2x2_ideg3"] + [
    (f"{ident}_ideg2", f"{what}, as IDEG 2", sub, sup, 2, nl1, nl2)
    for ident, what, sub, sup, _, nl1, nl2 in LATTICES
    if ident in ("ag100", "cu111", "square_p2x2", "hex_p2x2_ideg3")
] + [
    ("square_20x1", "p(20x1) square, sublattices along the first vector", _SQ,
     ((_SQ_20, 0.0), (0.0, 2.88)), 2, 20, 1),
    ("square_20x1_reversed", "p(20x1) square, vectors against the substrate "
     "vectors", _SQ, ((-_SQ_20, 0.0), (0.0, -2.88)), 2, 20, 1),
    ("square_1x20", "p(1x20) square, sublattices along the second vector", _SQ,
     ((2.88, 0.0), (0.0, _SQ_20)), 2, 1, 20),
]
# FMAT at small parallel wave vector (the thresholds on its length in the
# lattice sums and in the beam matrices), and with a superlattice vector 0.08 %
# longer than the substrate vector: the second sublattice vector, equal to the
# substrate vector, is at 0.9992 of it, beyond the 0.999 of the folding into
# the superlattice cell (IDEG 1: the rotation matches the vector with itself)
_SMALL_THETA = (0.05, 1.0)
_FMAT_SMALL_K = [
    (f"ag100_theta{str(theta).replace('.', 'p')}",
     f"p(1x1) square at {theta:g} degrees", _SQ, _SQ, 4, 1, 1,
     ((45.0, (theta, 30.0)), (120.0, (theta, 200.0))))
    for theta in _SMALL_THETA
] + [
    ("square_fold", "square lattice with a first superlattice vector 0.08 % "
     "longer than the substrate vector", _SQ, ((2.8823, 0.0), (0.0, 2.88)), 1, 2, 1,
     ((50.0, (0.0, 0.0)), (120.0, (15.0, 25.0)))),
]
# (id, what, input data, IDEG, NL1, NL2, LMAX, energy (eV), angles, mode)
_RSMF_CASES = [
    *[(f"ag100_theta{str(theta).replace('.', 'p')}_overlayer",
       f"one beam set, {theta:g} degrees, overlayer-type layer",
       _AG_OBL, 4, 1, 1, 6, 45.0, (theta, 30.0), "O") for theta in _SMALL_THETA],
    ("ag100_normal_overlayer", "one beam set, normal incidence, overlayer-type layer",
     _AG, 4, 1, 1, 6, 100.0, (0.0, 0.0), "O"),
    ("ag100_oblique_overlayer", "one beam set, oblique incidence, overlayer-type layer",
     _AG_OBL, 4, 1, 1, 6, 100.0, (12.0, 33.0), "O"),
    ("ir100_sets_normal_substrate", "two beam sets (offset > 0), normal incidence, "
     "substrate-type layer of two sublattices", _IR, 2, 2, 1, 7, 100.0, (0.0, 0.0), "B"),
    ("ir100_sets_oblique_substrate", "two beam sets (offset > 0), oblique incidence, "
     "substrate-type layer of two sublattices", _IR, 2, 2, 1, 7, 100.0, (20.0, 10.0), "B"),
    ("ir100_sets_overlayer", "two beam sets in one call, overlayer-type layer",
     _IR, 2, 2, 1, 7, 100.0, (0.0, 0.0), "O"),
    ("cu111_oblique_substrate", "hexagonal lattice, IDEG 3, oblique incidence, "
     "substrate-type layer", _CU, 3, 1, 1, 5, 80.0, (15.0, 20.0), "B"),
    # 2D superstructure: four sublattices (one at 45 degrees) and beam sets
    # whose first beams are fractional, so that the sublattice phase of
    # every set has both components (bk2, bk3) and sums four terms
    ("square_p2x2_sets_substrate", "p(2x2) square, IDEG 4, four beam sets (first "
     "beams (1/2, 1/2) etc.), substrate-type layer of four sublattices",
     {**_AG_OBL, "cells": [*_AG_OBL["cells"][:2], [5.76, 0.0], [0.0, 5.76]],
      "sets": [[(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)],
               [(0.5, 0.0), (-0.5, 0.0)], [(0.0, 0.5), (0.0, -0.5)],
               [(0.5, 0.5), (-0.5, 0.5), (0.5, -0.5), (-0.5, -0.5)]]},
     4, 2, 2, 6, 100.0, (12.0, 33.0), "B"),
]


_IR_LAYERS = _read_layers("ir100_2x1_o", "E118_L07")
_UNSORTED_LAYERS = _read_layers("ir100_2x1_o_unsorted", "E118_L07")
_THICK_LAYERS = _read_layers("ir100_2x1_o_thick", "E118_L07")
# a composite bulk layer: two sublayers of the substrate 2.7116 Angstrom
# square cell, 1.9174 Angstrom apart along the normal, shifted by half a cell
_BULK_LAYERS = [{"lay": 2, "subs": [(3, 0.0, 0.0, 0.0), (3, 1.9174, 1.3558, 1.3558)]}]
# the thick layer with its last sublayer moved to (1.9174, 0, 2.7116): the
# interplanar vectors to it and to the one before differ only in the third
# component (z of the layer files, in the surface plane)
_COMP3_ONLY_LAYERS = [
    *_THICK_LAYERS[:1],
    {**_THICK_LAYERS[1], "subs": [*_THICK_LAYERS[1]["subs"][:3],
                                  (3, 1.9174, 0.0, 2.7116)]},
    *_THICK_LAYERS[2:],
]
# the thick layer with its last sublayer moved to (2.75, 2.7116, 1.3558), 0.8326
# Angstrom further along the normal: its vector from the first sublayer and
# that from the second to the third have equal in-plane components and
# differ only in the first (normal) component
_NORMAL_ONLY_LAYERS = [
    *_THICK_LAYERS[:1],
    {**_THICK_LAYERS[1], "subs": [*_THICK_LAYERS[1]["subs"][:3],
                                  (3, 2.75, 2.7116, 1.3558)]},
    *_THICK_LAYERS[2:],
]
# the thick layer with its last sublayer moved by 0.0004 and by 0.0006 Angstrom
# (0.00076 and 0.00113 bohr) along the normal: the vector from the first
# sublayer to it differs from the one from the second to the third by just
# under and just over the 0.001 bohr of the equal-vector test of SRTLAY
_NEAR_EQUAL_LAYERS, _NOT_QUITE_EQUAL_LAYERS = [
    [*_THICK_LAYERS[:1],
     {**_THICK_LAYERS[1], "subs": [*_THICK_LAYERS[1]["subs"][:3],
                                   (3, 1.9174 + shift, 2.7116, 1.3558)]},
     *_THICK_LAYERS[2:]]
    for shift in (0.0004, 0.0006)
]
# a composite bulk layer of two coplanar sublayers (direct lattice sum only)
_BULK_COPLANAR_LAYERS = [{"lay": 2, "subs": [(3, 0.0, 0.0, 0.0), (3, 0.0, 1.3558, 1.3558)]}]
_IR_LATTICE = {"ideg": 2, "nl1": 2, "nl2": 1}
# (id, what, input data, layer types, setup): setup holds the layer type, LMAX
# and MLMAX (the PARAM size: it sets L2M = 2 * MLMAX + 1), MNSUB (the size of
# the sublayer arrays), the energy and angles of incidence, the mode (one call
# for all beams, O, or one per beam set, B) and the lattice
_COMPOSITE_SETUPS = [
    ("ir100_top_normal", "the three sublayers of the top layer of Ir(100)-(2x1)-O "
     "(O and two Ir at different heights), overlayer-type, normal incidence",
     _IR, _IR_LAYERS, dict(layer=1, lmax=7, mlmax=7, mnsub=3, ev=100.0, angles=(0.0, 0.0),
                           mode="O", **_IR_LATTICE)),
    ("ir100_top_oblique", "the same layer, oblique incidence",
     _IR, _IR_LAYERS, dict(layer=1, lmax=7, mlmax=7, mnsub=3, ev=118.0, angles=(20.0, 10.0),
                           mode="O", **_IR_LATTICE)),
    ("ir100_unsorted_oblique", "the sublayers of that layer listed out of order along "
     "the normal, oblique incidence, LMAX 6",
     _IR, _UNSORTED_LAYERS, dict(layer=1, lmax=6, mlmax=6, mnsub=3, ev=80.0,
                                 angles=(15.0, 40.0), mode="O", **_IR_LATTICE)),
    ("ir100_coplanar", "two coplanar Ir sublayers (direct lattice sum only) in arrays "
     "for three (NLAY < MNSUB)",
     _IR, _IR_LAYERS, dict(layer=3, lmax=6, mlmax=6, mnsub=3, ev=100.0, angles=(0.0, 0.0),
                           mode="O", **_IR_LATTICE)),
    ("ir100_thick_equal_vectors", "four Ir sublayers with equal interplanar vectors "
     "(NGEQ), oblique incidence",
     _IR, _THICK_LAYERS, dict(layer=2, lmax=5, mlmax=5, mnsub=4, ev=100.0,
                              angles=(10.0, 20.0), mode="O", **_IR_LATTICE)),
    ("ir100_bulk_coplanar", "a bulk-type layer of two coplanar sublayers (direct "
     "lattice sum only), oblique incidence, in arrays for three sublayers",
     _IR, _BULK_COPLANAR_LAYERS, dict(layer=1, lmax=6, mlmax=6, mnsub=3, ev=100.0,
                                      angles=(20.0, 10.0), mode="O", **_IR_LATTICE)),
    ("ir100_thick_comp3_only_vectors", "the same four sublayers with the last one moved "
     "so that some interplanar vectors differ only in the third component, oblique "
     "incidence",
     _IR, _COMP3_ONLY_LAYERS, dict(layer=2, lmax=5, mlmax=5, mnsub=4, ev=100.0,
                                   angles=(10.0, 20.0), mode="O", **_IR_LATTICE)),
    ("ir100_thick_normal_only_vectors", "the same four sublayers with the last one moved "
     "so that two interplanar vectors differ only in the first (normal) component, "
     "oblique incidence",
     _IR, _NORMAL_ONLY_LAYERS, dict(layer=2, lmax=5, mlmax=5, mnsub=4, ev=100.0,
                                    angles=(10.0, 20.0), mode="O", **_IR_LATTICE)),
    ("ir100_thick_near_equal_vectors", "the same four sublayers with the last one moved "
     "0.0004 Angstrom along the normal: two interplanar vectors differ by 0.00076 bohr, "
     "just under the tolerance of the equal-vector test (NGEQ), oblique incidence",
     _IR, _NEAR_EQUAL_LAYERS, dict(layer=2, lmax=5, mlmax=5, mnsub=4, ev=100.0,
                                   angles=(10.0, 20.0), mode="O", **_IR_LATTICE)),
    ("ir100_thick_not_quite_equal_vectors", "the same with the last sublayer moved "
     "0.0006 Angstrom: the vectors differ by 0.00113 bohr, just over the tolerance "
     "(no copy), oblique incidence",
     _IR, _NOT_QUITE_EQUAL_LAYERS, dict(layer=2, lmax=5, mlmax=5, mnsub=4, ev=100.0,
                                        angles=(10.0, 20.0), mode="O", **_IR_LATTICE)),
    ("ir100_strong_scatterers", "the top layer with t-matrices 20 times as large "
     "(not physical: the pivot search of the elimination in CXMTXT interchanges rows), "
     "oblique incidence",
     _IR, _IR_LAYERS, dict(layer=1, lmax=5, mlmax=5, mnsub=3, ev=100.0, angles=(20.0, 10.0),
                           mode="O", tsf_scale=20, **_IR_LATTICE)),
    ("ir100_pivot_last_row", "the top layer with the t-matrices of the O site 3000 times "
     "as large (not physical: the elimination in CXMTXT takes the last row as pivot "
     "and finds several candidate rows in a column), oblique incidence",
     _IR, _IR_LAYERS, dict(layer=1, lmax=5, mlmax=5, mnsub=3, ev=100.0, angles=(20.0, 10.0),
                           mode="O", tsf_scale={2: 3000}, **_IR_LATTICE)),
    ("ir100_lmax5_mlmax7", "the top layer at LMAX 5 with arrays for MLMAX 7 "
     "(LMAX < MLMAX), oblique incidence",
     _IR, _IR_LAYERS, dict(layer=1, lmax=5, mlmax=7, mnsub=3, ev=90.0, angles=(12.0, 33.0),
                           mode="O", **_IR_LATTICE)),
    ("ir100_overlayer_sets", "the top layer, one call per beam set (offset > 0), "
     "normal incidence",
     _IR, _IR_LAYERS, dict(layer=1, lmax=5, mlmax=5, mnsub=3, ev=100.0, angles=(0.0, 0.0),
                           mode="B", **_IR_LATTICE)),
    ("ir100_bulk_sets", "a bulk-type layer of two sublayers, one call per beam set "
     "(offset > 0), oblique incidence, in arrays for three sublayers",
     _IR, _BULK_LAYERS, dict(layer=1, lmax=6, mlmax=6, mnsub=3, ev=100.0,
                             angles=(20.0, 10.0), mode="B", **_IR_LATTICE)),
]
_COMPOSITE_ROUTINES = (
    ("GHMAT", "SRTLAY and GHMAT (GHD, SH, SB and GHSC)"),
    ("TAUMAT", "TAUMAT (XMT and CXMTXT)"),
    ("RTINV", "RTINV_SIMPLE (TAUMAT, SRTLAY, GHMAT, THMAT, TAUY_SIMPLE, MFOLT_SIMPLE)"),
)
# FMAT with a superlattice vector 0.15 % longer than the substrate vector: the
# second sublattice vector, equal to the substrate vector, is at 0.9985 of it,
# in (0.998, 0.999], for the first and for the second superlattice vector
_FMAT_FOLD_015 = [
    ("square_fold_015", "square lattice with a first superlattice vector 0.15 % longer "
     "than the substrate vector", _SQ, ((2.8843, 0.0), (0.0, 2.88)), 1, 2, 1),
    ("square_fold_015_second", "square lattice with a second superlattice vector 0.15 % "
     "longer than the substrate vector", _SQ, ((2.88, 0.0), (0.0, 2.8843)), 1, 1, 2),
]
_FOLD_015_INCIDENCES = ((50.0, (0.0, 0.0)), (120.0, (15.0, 25.0)))

# the interlayer vector (bohr: 1.9 Angstrom along the surface normal, and a
# lateral shift) and the incidences of the layer-stacking cases
_STACK_NORMAL = dict(fin=_IR, ev=100.0, angles=(0.0, 0.0), asd=(3.6, 0.0, 0.0))
_STACK_OBLIQUE = dict(fin=_IR, ev=100.0, angles=(20.0, 10.0), asd=(3.6, 2.5, 1.2))


def _stacking_matrices(seed, n, routine, reflection=0.6, symmetric=False, same=False):
    """The matrices of a layer-stacking case, from a random generator seeded
    with seed: SUBRAS has RA, TA, RB, TB; DBLGAS the matrices of two
    layers; DBGT those of one and an extra reflection matrix. A symmetric
    layer has equal reflection and transmission from above and from below;
    with same, the second layer of DBLGAS is the first."""
    rng = np.random.default_rng(seed)
    layers = [_layer_matrices(rng, n, reflection) for _ in range(2)]
    if symmetric:
        layers = [[r, t, r, t] for r, t, *_ in layers]
    if routine == "DBLGAS":
        return [*layers[0], *layers[0 if same else 1]]
    if routine == "DBGT":
        return [*layers[0], layers[1][0]]
    return layers[0]


# (id, what, routine, beams n, buffer dimension mknt, setup, matrix options,
# SUBRAS options (liter, eps, outcome: "converges" or "stops")). The matrices
# are those of made-up asymmetric layers (random phases)
_STACKING = [
    ("subras_packed_oblique", "an asymmetric bulk unit of 7 beams in buffers for 12 "
     "(NT < MKNT, packed), oblique incidence", "SUBRAS", 7, 12, _STACK_OBLIQUE, {},
     dict(outcome="converges")),
    ("subras_full_normal", "6 beams in buffers for 6 (NT = MKNT), normal incidence",
     "SUBRAS", 6, 6, _STACK_NORMAL, {}, dict(outcome="converges")),
    ("subras_symmetric", "a symmetric layer (RB = RA, TB = TA) of 5 beams, oblique "
     "incidence", "SUBRAS", 5, 8, _STACK_OBLIQUE, dict(symmetric=True),
     dict(outcome="converges")),
    ("subras_strong_reflection", "a layer of strong reflection (more doublings), "
     "9 beams, oblique incidence", "SUBRAS", 9, 11, _STACK_OBLIQUE,
     dict(reflection=0.9), dict(outcome="converges")),
    ("subras_single_beam", "one beam in buffers for 4 (the scalar branch of SUBRAS_BLAS), "
     "oblique incidence", "SUBRAS", 1, 4, _STACK_OBLIQUE, {}, dict(outcome="converges")),
    ("subras_single_beam_exact", "one beam in buffers for 1, normal incidence",
     "SUBRAS", 1, 1, _STACK_NORMAL, {}, dict(outcome="converges")),
    ("subras_no_convergence", "the convergence is not reached within LITER = 2 "
     "(7 beams): the output up to NO CONV and the stop are kept",
     "SUBRAS", 7, 9, _STACK_OBLIQUE, {}, dict(liter=2, outcome="stops")),
    ("subras_liter_at_convergence", "LITER = 3 equals the number of doublings that "
     "converge (7 beams): the LITER check comes first, so the routine stops",
     "SUBRAS", 7, 9, _STACK_OBLIQUE, {}, dict(liter=3, outcome="stops")),
    ("subras_single_beam_no_convergence", "one beam, LITER = 3: not converged within "
     "LITER (the scalar branch), stops", "SUBRAS", 1, 3, _STACK_OBLIQUE, {},
     dict(liter=3, outcome="stops")),
    ("subras_single_beam_liter_at_convergence", "one beam, LITER = 4 equals the number "
     "of doublings that converge: stops", "SUBRAS", 1, 3, _STACK_OBLIQUE, {},
     dict(liter=4, outcome="stops")),
    ("subras_eps_zero", "EPS = 0 with a change of X that reaches exactly zero (7 beams): "
     "converged only with <= in the test, so SUBRAS_BLAS runs to LITER and stops",
     "SUBRAS", 7, 9, _STACK_OBLIQUE, {}, dict(liter=6, eps=0.0, outcome="stops")),
    ("dblgas_two_layers_packed_oblique", "two different bulk layers of 8 beams in "
     "buffers for 11 (packed), the interlayer vector with lateral components, oblique "
     "incidence", "DBLGAS", 8, 11, _STACK_OBLIQUE, {}, {}),
    ("dblgas_full_normal", "two different bulk layers of 5 beams in buffers for 5, "
     "interlayer vector along the normal, normal incidence", "DBLGAS", 5, 5,
     _STACK_NORMAL, {}, {}),
    ("dblgas_same_layer_oblique", "the same asymmetric layer twice (7 beams in buffers "
     "for 9), oblique incidence", "DBLGAS", 7, 9, _STACK_OBLIQUE, dict(same=True), {}),
    ("dblgas_symmetric_layers", "two different symmetric layers (6 beams), oblique "
     "incidence", "DBLGAS", 6, 8, _STACK_OBLIQUE, dict(symmetric=True), {}),
    ("dblgas_single_beam", "one beam in buffers for 3, oblique incidence", "DBLGAS", 1, 3,
     _STACK_OBLIQUE, {}, {}),
    ("dbgt_packed_oblique", "a layer of 7 beams in buffers for 10 (packed) on a reflection "
     "matrix below, the interlayer vector with lateral components, oblique incidence",
     "DBGT", 7, 10, _STACK_OBLIQUE, {}, {}),
    ("dbgt_full_normal", "5 beams in buffers for 5, normal incidence", "DBGT", 5, 5,
     _STACK_NORMAL, {}, {}),
    ("dbgt_symmetric_layer", "a symmetric layer of 6 beams, oblique incidence", "DBGT", 6, 8,
     _STACK_OBLIQUE, dict(symmetric=True), {}),
    ("dbgt_single_beam", "one beam in buffers for 2, oblique incidence", "DBGT", 1, 2,
     _STACK_OBLIQUE, {}, {}),
]


def _stacking_cases():
    """The layer-stacking cases as (id, what, stdin) and their expected outcomes
    {id: "converges" or "stops"} of SUBRAS_BLAS."""
    cases, outcomes = [], {}
    for seed, (ident, what, routine, n, mknt, setup, options, subras) in enumerate(_STACKING):
        matrices = _stacking_matrices(seed, n, routine, **options)
        liter, eps = subras.get("liter"), subras.get("eps")
        cases.append((ident, f"{routine}, {what}",
                      _stacking_stdin(routine, n, mknt, matrices, setup, liter, eps)))
        if "outcome" in subras:
            outcomes[ident] = subras["outcome"]
    return cases, outcomes


def _composite_stacking_case(exe):
    """The case of DBGT on the matrices of a composite layer: R_TOP, T_TOP, R_BOT
    and T_BOT of RTINV_SIMPLE for the layer of the case ir100_top_oblique
    at 30 eV and LMAX 4 (computed by the legacy driver exe, with the beams of BEAMS at the same
    energy and incidence), with the interlayer vector of an oblique stack
    and the bottom reflection matrix as the reflection of what lies below."""
    setup = {**next(setup for ident, *_, setup in _COMPOSITE_SETUPS
                    if ident == "ir100_top_oblique"), "ev": 30.0, "lmax": 4, "mlmax": 4}
    rtinv = read_blocks(run_driver(exe, _composite_stdin("RTINV", _IR, _IR_LAYERS, setup)))[0]
    beams = read_blocks(run_driver(exe, _beams_stdin(_IR, *setup["angles"], [setup["ev"]])))[0]
    nt = int(beams["NT_NP_MPU_01"][1][0])
    values = {name: [struct.unpack(">f", bytes.fromhex(bits))[0] for bits in rtinv[name][1]]
              for name in ("R_TOP", "T_TOP", "R_BOT", "T_BOT")}
    matrices = {name: np.array(v[0::2]) + 1j * np.array(v[1::2]) for name, v in values.items()}
    if any(m.size != nt**2 for m in matrices.values()):
        raise GeneratorError(f"the layer matrices of RTINV_SIMPLE do not have {nt} beams")
    pq = [struct.unpack(">f", bytes.fromhex(bits))[0] for bits in beams["PQ_01"][1]]
    stack = dict(_STACK_OBLIQUE, ev=setup["ev"], angles=setup["angles"])
    stdin = _stacking_stdin("DBGT", nt, nt + 3,
                            [matrices[name] for name in ("R_TOP", "T_TOP", "R_BOT", "T_BOT", "R_BOT")],
                            stack, pq=pq)
    return ("dbgt_composite_layer", f"DBGT, the matrices of the composite layer of "
            f"ir100_top_oblique at 30 eV, LMAX 4 ({nt} beams, in buffers for {nt + 3}), oblique "
            "incidence", stdin)


# (id, what it covers, stdin lines of the driver)
CASES = [
    (f"angular_lmax{lmax:02d}", f"CAAA, CELMG, LXGENT and CPPP at LMAX = {lmax}",
     ["ANGULAR", str(lmax)])
    for lmax in LMAX_RANGE
] + [
    (f"slind_{ident}", f"SLIND, {what}, NL1 x NL2 = {nl1} x {nl2}",
     ["SLIND", *_lattice_lines(substrate, superlattice, ideg, nl1, nl2)])
    for ident, what, substrate, superlattice, ideg, nl1, nl2 in LATTICES
] + [
    (f"tscatf_{ident}", f"TSCATF, {what}",
     _tscatf_stdin(_TABLE, lmax, nel, energy, site))
    for ident, what, lmax, nel, energy, site in _TSCATF_CASES
] + [
    (f"beams_{ident}", f"BEAMS, {what}, at {len(_SWEEP_EV)} energies, "
     f"{_SWEEP_EV[0]:g} eV up to {max(_SWEEP_EV):g} eV and down again, NPUC not reset",
     _beams_stdin(fin, *angles, _SWEEP_EV))
    for ident, what, fin, angles in _BEAM_CASES
] + [
    ("sphrm_grid", "SPHRM_MOD on a grid of real and complex angles, LMAX = 2 to 18",
     _sphrm_stdin()),
] + [
    (f"bylm_{ident}", f"BEAMS_YLM, {what}, LMAX = {lmax}, {energy:g} eV",
     _bylm_stdin(fin, lmax, energy, angles))
    for ident, what, fin, lmax, energy, angles in _BYLM_CASES
] + [
    (f"fmat_{ident}", f"FMAT, {what}, NL1 x NL2 = {nl1} x {nl2}, IDEG {ideg}, "
     "LMAX = 4, normal incidence at 50 eV and oblique at 120 eV",
     _fmat_stdin(substrate, superlattice, ideg, nl1, nl2, 4))
    for ident, what, substrate, superlattice, ideg, nl1, nl2 in _FMAT_LATTICES
] + [
    (f"fmat_{ident}", f"FMAT, {what}, NL1 x NL2 = {nl1} x {nl2}, IDEG {ideg}, "
     "LMAX = 4, " + " and ".join(f"{ev:g} eV, {angles[0]:g} degrees"
                                 for ev, angles in incidences),
     _fmat_stdin(substrate, superlattice, ideg, nl1, nl2, 4, incidences))
    for ident, what, substrate, superlattice, ideg, nl1, nl2, incidences
    in _FMAT_SMALL_K
] + [
    (f"rsmf_{ident}", f"BEAMS, FMAT and RSMF_SIMPLE, {what}, LMAX = {lmax}, "
     f"{energy:g} eV", _rsmf_stdin(fin, ideg, nl1, nl2, lmax, energy, angles, mode))
    for ident, what, fin, ideg, nl1, nl2, lmax, energy, angles, mode in _RSMF_CASES
] + [
    (f"{name.lower()}_{ident}", f"{routines}, {what}, LMAX = {setup['lmax']}, "
     f"MLMAX = {setup['mlmax']}, mode {setup['mode']}, {setup['ev']:g} eV, "
     f"{setup['angles'][0]:g} degrees", _composite_stdin(name, fin, layers, setup))
    for name, routines in _COMPOSITE_ROUTINES
    for ident, what, fin, layers, setup in _COMPOSITE_SETUPS
] + [
    (f"fmat_{ident}", f"FMAT, {what}, NL1 x NL2 = {nl1} x {nl2}, IDEG {ideg}, LMAX = 4, "
     "50 eV, 0 degrees and 120 eV, 15 degrees",
     _fmat_stdin(substrate, superlattice, ideg, nl1, nl2, 4, _FOLD_015_INCIDENCES))
    for ident, what, substrate, superlattice, ideg, nl1, nl2 in _FMAT_FOLD_015
]

# (case id, array, index of the first value in the leading ones, count): values
# that must be zero (PSTEMP leaves the DEL of the high L at zero) or nonzero
_ZERO_DEL = ("tscatf_vibrating", "DEL_01", 14, 2)
_NONZERO_DEL = ("tscatf_no_early_exit", "DEL_01", 0, 6)


# the interlayer vector (bohr) and the distance top layer - vacuum ASE of the
# top-layer cases
_TOP_OBLIQUE = dict(fin=_IR, ev=100.0, angles=(20.0, 10.0), asd=(2.3, 1.7, -0.9), ase=3.1)
_TOP_NORMAL = dict(fin=_IR, ev=100.0, angles=(0.0, 0.0), asd=(2.6, 0.0, 0.0), ase=2.0)
_TOP_LOW = dict(fin=_IR, ev=20.0, angles=(30.0, 70.0), asd=(2.3, 1.7, -0.9), ase=3.1)


def _random_complex(rng, size):
    return (rng.uniform(-1, 1, size) + 1j * rng.uniform(-1, 1, size)).astype(np.complex64)


def _top_stdin(name, n, mknt, setup, matrices=(), iins=()):
    """The stdin of a top-layer case (TOPPROP or TOPLAY): the first n beams
    of the beam list of setup["fin"]; matrices are RTOP_BELOW, RREST_ABOVE,
    RA, TA, TAM and XI."""
    ak2, ak3 = _k_parallel(setup["ev"], *setup["angles"])
    calls = [str(len(iins)), " ".join(map(str, iins))] if name == "TOPLAY" else []
    return [name, f"{n} {mknt}", *calls,
            *map(_hex, [_crystal_energy(setup["ev"]), ak2, ak3, -_VPI,
                        _F32(setup["ase"]), *setup["asd"]]),
            *map(_hex, _beam_lines(setup["fin"])[1][:2 * n]),
            *[line for m in matrices for line in _complex_lines(m)]]


def _top_cases():
    """The cases of the top layer and of MULTAMP_OPT."""
    cases = [
        ("topprop_oblique_packed", "GET_TOPLAY_PROPAGATORS, 9 beams in buffers for 12, "
         "oblique incidence, lateral interlayer vector, ASE /= 0",
         _top_stdin("TOPPROP", 9, 12, _TOP_OBLIQUE)),
        ("topprop_evanescent", "GET_TOPLAY_PROPAGATORS, 25 beams at 20 eV, some of them "
         "evanescent", _top_stdin("TOPPROP", 25, 25, _TOP_LOW)),
    ]
    rng = np.random.default_rng(101)
    for ident, what, n, mknt, setup, reflection, iins in (
            ("packed_oblique", "7 beams in buffers for 10, oblique incidence, IIN = 1 and 3",
             7, 10, _TOP_OBLIQUE, 0.6, (1, 3)),
            ("full_normal", "6 beams in buffers for 6, normal incidence, IIN = 1 and 2",
             6, 6, _TOP_NORMAL, 0.6, (1, 2)),
            ("pivoting", "8 beams in buffers for 9, strong reflection, so that CGETRF "
             "interchanges rows, IIN = 4 and 1", 8, 9, _TOP_OBLIQUE, 3.0, (4, 1)),
            ("single_beam", "one beam in buffers for 2, IIN = 1", 1, 2, _TOP_OBLIQUE, 0.6,
             (1,))):
        ra, ta, rb, tam = _layer_matrices(rng, n, reflection)
        ram = _layer_matrices(rng, n, reflection)[0]
        cases.append((f"toplay_{ident}", "GET_TOPLAY_PROPAGATORS, GET_TOPLAY_MULTSCATT "
                      f"and ADREF2T, {what}",
                      _top_stdin("TOPLAY", n, mknt, setup,
                                 [ram, rb, ra, ta, tam, _random_complex(rng, n)], iins)))
    for ident, n, mknt in (("packed", 7, 10), ("single_beam", 1, 1)):
        cases.append((f"multamp_{ident}", f"MULTAMP_OPT, {n} beams in buffers for {mknt}",
                      ["MULTAMP", f"{n} {mknt}",
                       *_complex_lines(_random_complex(rng, (n, n))),
                       *_complex_lines(_random_complex(rng, n))]))
    return cases


def _propagate_cases():
    """The cases of the waves onto and from a layer of the tensor loop:
    5 beams in buffers for 7; if any tensor is requested, every layer
    from the second one on is processed."""
    rng = np.random.default_rng(700)
    n, mknt = 5, 7
    return [(f"propl_{ident}", f"the tensor loop of ref-calc.f, {what}",
             ["PROPL", f"{n} {mknt} {istack} {any_tens}",
              *[line for size in ((n, n), (n, n), mknt, mknt, mknt)
                for line in _complex_lines(_random_complex(rng, size))]])
            for ident, what, istack, any_tens in (
                ("top_layer", "the top layer, tensors requested", 1, 1),
                ("no_tensor", "the second layer, no tensor requested", 2, 0),
                ("deeper_layer", "the third layer, tensors requested", 3, 1))]


def _final1_cases():
    """The cases of FINAL1. The matrices have random entries, so ZGE
    interchanges rows; the sparse case has zeros and entries below EMACH."""
    cases = []
    for seed, (ident, what, lmax, nt, sparse) in enumerate((
            ("lmax4", "LMAX 4, 7 beams", 4, 7, False),
            ("sparse", "LMAX 3, 5 beams, matrices with zeros and entries below EMACH",
             3, 5, True),
            ("lmax1", "LMAX 1, one beam", 1, 1, False))):
        rng = np.random.default_rng(200 + seed)
        lmmax = (lmax + 1)**2
        lev = (lmax + 1) * (lmax + 2) // 2
        matrices = []
        for size in (lmmax - lev, lev):
            matrix = _random_complex(rng, (size, size))
            if sparse:
                choice = rng.uniform(size=(size, size))
                np.fill_diagonal(choice, 1.0)
                matrix[choice < 0.25] = 0
                matrix[(choice >= 0.25) & (choice < 0.5)] *= _F32(1.0e-7)
            matrices.append(matrix)
        values = [_random_complex(rng, nt), _random_complex(rng, nt),
                  _random_complex(rng, nt * lmmax), *matrices]
        cases.append((f"final1_{ident}", f"FINAL1 with ZGE and ZTU, {what}",
                      ["FINAL1", f"{lmax} {nt}", _hex(_F32(1.0e-6)),
                       *[line for m in values for line in _complex_lines(m)]]))
    return cases


def _finalov_cases():
    """The cases of FINALOV; CAF of L = 1 is below the 1e-6 of the test, that
    of L = 2 just above it."""
    cases = []
    for seed, (ident, what, lmax, nt, mknt, nsub, msub, layers) in enumerate((
            ("three_sublayers", "three sublayers in arrays for four, NLAYER 1 to 3",
             3, 5, 7, 3, 4, (1, 2, 3)),
            ("full", "two sublayers in full arrays, NLAYER 2", 2, 4, 4, 2, 2, (2,)))):
        rng = np.random.default_rng(300 + seed)
        lmmax = (lmax + 1)**2
        lmn = nsub * lmmax
        caf = _random_complex(rng, lmax + 1)
        caf[1] = _F32(6.0e-7) + 1j * _F32(5.0e-7)
        caf[2] = _F32(1.5e-6)
        values = [_random_complex(rng, 2 * lmn * nt), _random_complex(rng, nt),
                  _random_complex(rng, nt), caf]
        cases.append((f"finalov_{ident}", f"FINALOV, {what}, |CAF| below 1e-6 for L = 1",
                      ["FINALOV", f"{lmax} {nt} {mknt} {lmn} {msub * lmmax}",
                       str(len(layers)), " ".join(map(str, layers)),
                       *map(_hex, [_crystal_energy(100.0), _VPI]),
                       *[line for m in values for line in _complex_lines(m)]]))
    return cases


def _decide_stdin(ksq, ak, rbr, beams):
    """DECIDE input: the incident k-parallel ak, the superlattice reciprocal
    vectors rbr, and the exit beams as their momenta g (in units of rbr);
    AK2M, AK3M = -(ak + g), as in ref-calc."""
    rbr = [[_F32(x) for x in vec] for vec in rbr]
    ak = [_F32(x) for x in ak]
    momenta = [[-(ak[c] + (_F32(i) * rbr[0][c] + _F32(j) * rbr[1][c])) for i, j in beams]
               for c in (0, 1)]
    return ["DECIDE", str(len(beams)),
            *map(_hex, [_F32(ksq), *ak, *rbr[0], *rbr[1], *momenta[0], *momenta[1]])]


def _decide_cases():
    """The cases of DECIDE. At normal incidence, the beams are (0, 0), known
    ones, fractional ones (unknown), ones known from the last fractional one,
    and evanescent ones. In the oblique cases, k-parallel is half a
    reciprocal vector, so that the difference of the momenta of beam (0, 0)
    to the incident one is a reciprocal vector: only NEXIT = 1 recomputes."""
    rbr = ((2.2, 0.3), (-0.4, 1.9))
    beams = [(0, 0), (1, 0), (0.5, 0), (1.5, -1), (7, 7), (-0.5, 1), (1, 1),
             (0.9995, 0), (2.002, 0), (0.25, 0.5), (-1.75, 1.5),
             # differs from (0.25, 0.5) by half of the second vector only
             (0.25, 0),
             # differ from (0.25, 0) by 5e-4 and 2e-3 of the second vector:
             # just inside and outside the 1e-3 of DET2
             (0.25, 0.0005), (0.25, 0.002)]
    return [
        ("decide_normal", "DECIDE at normal incidence: incident, known, fractional and "
         "evanescent beams, and differences just inside and outside 1e-3",
         _decide_stdin(30.0, (0.0, 0.0), rbr, beams)),
        ("decide_oblique_ak2", "DECIDE at oblique incidence with AK3 = 0: NEXIT = 1 is "
         "recomputed", _decide_stdin(30.0, (1.1, 0.0), ((2.2, 0.0), (0.0, 1.9)), beams[:7])),
        ("decide_oblique_ak3", "DECIDE at oblique incidence with AK2 = 0: NEXIT = 1 is "
         "recomputed", _decide_stdin(30.0, (0.0, 0.95), ((2.2, 0.0), (0.0, 1.9)),
                                     beams[:7])),
    ]


def _rint_cases():
    """The cases of the computation of RINT_SIMPLE: beams evanescent at 20 eV,
    and requested beams with NPUC = 0."""
    cases = []
    for seed, (ident, what, ev, theta, fi) in enumerate((
            ("oblique", "oblique incidence, 100 eV", 100.0, 20.0, 10.0),
            ("evanescent", "oblique incidence at 20 eV with evanescent beams", 20.0,
             30.0, 70.0),
            ("normal", "normal incidence, 40 eV", 40.0, 0.0, 0.0))):
        rng = np.random.default_rng(400 + seed)
        n = 25
        npuc = [1, 0, 25, 3, 3, 0, 12, 24]
        pq = _beam_lines(_IR)[1][:2 * n]
        cases.append((f"rint_{ident}", f"RINT_SIMPLE, {what}, requested beams with NPUC = 0",
                      ["RINT", f"{n} {len(npuc)}",
                       *map(_hex, [_crystal_energy(ev), _F32(_INNER_EV) / _HARTREE,
                                   _F32(np.radians(theta)), _F32(np.radians(fi))]),
                       *map(_hex, pq), *_complex_lines(_random_complex(rng, n)),
                       " ".join(map(str, npuc))]))
    return cases


def _load_layer_cases():
    """The case of the copies of the layer matrices: three layer types with
    different random matrices, of which the stacked layer 2 is the third."""
    rng = np.random.default_rng(600)
    n_types, mknt = 3, 4
    ltype, istack = [2, 3, 1], 2
    return [("load_layer_stacked", "the layer matrices of a stacked layer, taken from those "
             "of three layer types",
             ["LOADL", f"{n_types} {mknt} {len(ltype)} {istack}", " ".join(map(str, ltype)),
              *[line for _ in range(4) for line in
                _complex_lines(_random_complex(rng, (n_types, mknt, mknt)).ravel(order="F"))]])]


def _copy_x_matrices_cases():
    """The case of the copy of the stored X-matrices: the second of three
    Bravais layers, with non-symmetric blocks of different sizes."""
    rng = np.random.default_rng(800)
    lev, lod, nbrav, ibrav = 4, 3, 3, 2
    return [("copy_x_matrices_second", "the X-matrices of the second of three Bravais "
             "layers, as the tensor loop of ref-calc.f takes them",
             ["LOADX", f"{lev} {lod} {nbrav} {ibrav}",
              *[line for size in (lev, lod) for line in
                _complex_lines(_random_complex(rng, (size, size, nbrav)).ravel(order="F"))]])]


def _exit_beam_index_cases():
    """The cases of the search for the current beam in the beam set."""
    psq = (0.5, -0.25)

    def stdin(*offsets):
        beams = [(-psq[0] + dx, -psq[1] + dy) for dx, dy in offsets]
        return ["BEAMIN", str(len(beams)), *[_hex(_F32(x)) for x in psq],
                *[_hex(_F32(x)) for beam in beams for x in beam]]

    return [
        ("beamin_first_within_tolerance", "the current beam among beams 2e-5 off in one "
         "component, then 5e-6 off and exact: the first within 1e-5",
         stdin((2e-5, 0), (0, 2e-5), (5e-6, -5e-6), (0, 0))),
        ("beamin_last", "only the last beam within 1e-5 in both components",
         stdin((1, 0), (0, 1), (-2e-5, 0), (0, -5e-6))),
        ("beamin_absent", "no beam within 1e-5 in both components: the program stops",
         stdin((2e-5, 0), (0, -2e-5), (1, 1))),
        ]


def _composite_setup_cases():
    """The case of the sizes and site types of a composite layer: the second of
    three layer types, with five subplanes of three of the four site types,
    repeated and not in the order of the types."""
    rng = np.random.default_rng(900)
    nsite, lmax1 = 4, 3
    stype = [[1, 2], [3, 1, 3, 4, 1], [2, 2, 2]]
    return [("composite_setup_repeated", "a composite layer of five subplanes with "
             "repeated site types",
             ["CPSETUP", f"{len(stype)} {max(map(len, stype))} {nsite} {lmax1} 2",
              " ".join(str(len(s)) for s in stype),
              *[" ".join(map(str, s)) for s in stype],
              *_complex_lines(_random_complex(rng, (nsite, lmax1)).ravel(order="F"))])]


def _lattice_sum_cutoff_cases():
    """The case of the limiting radius of the lattice sums: an imaginary
    potential below the bound -0.05, at it, above it, zero and positive."""
    calls = [(1.5, -0.18), (5.3, -0.2), (7.0, -0.05), (7.0, -0.049), (3.1, 0.0), (4.4, 0.1)]
    return [("lattice_sum_cutoff", "the radius of the lattice sums for imaginary potentials "
             "below, at and above the bound",
             ["DCUT", str(len(calls)), *[_hex(_F32(x)) for call in calls for x in call]])]


def _inner_potential_cases():
    """The cases of the inner potential: below, at and above the reduced
    energy 1, with and without the clamp at c4, and with em = 0."""
    workfn = 4.5
    c = (-3.0, -80.0, 40.0, -10.9, -10.0, -0.5, 0.2, -0.1)
    energies = (10.0, 30.0, 45.4999, 45.5, 45.5001, 100.0, 400.0)  # em - workfn = 45.5

    def stdin(em):
        return ["VINNER", str(len(energies)),
                *[_hex(_F32(x)) for x in (em, *c, workfn, *energies)]]

    return [
        ("inner_potential", "the inner potential below, at and above the reduced energy 1, "
         "at the clamp c4 and above it", stdin(50.0)),
        ("inner_potential_no_em", "the inner potential with em = 0: the form above the "
         "reduced energy 1 at all energies", stdin(0.0)),
        ]


def _beam_limit_cases():
    """The case of the correction of TST: without bulk calculation with one
    layer and with more, and with bulk calculation, with either spacing the
    smaller one."""
    calls = [(1, 1, 0.001, 3.0, 2.0), (1, 3, 0.001, 3.0, 2.0), (0, 1, 0.001, 3.0, 2.0),
             (0, 1, 0.002, 1.7, 2.6), (0, 3, 0.0005, 3.85, 3.7)]
    stdin = ["BEAMLIM", str(len(calls))]
    for tslab, nstack, *reals in calls:
        stdin += [f"{tslab} {nstack}", *[_hex(_F32(x)) for x in reals]]
    return [("beam_limit", "TST without a bulk calculation for one and three layers, and "
             "with one, the bulk or the minimum spacing the smaller", stdin)]


def _parallel_momenta_cases():
    """The cases of the parallel momenta: normal and oblique incidence, with
    output beams that are a subset of the beam list, in another order."""
    spqf = [(0, 0), (1, 0), (0, 1), (-1, -1), (0.5, 0.5), (2, -1)]
    npu = [6, 1, 4, 5]
    rar1, rar2 = (1.2345, 0.0), (-0.617, 1.0693)

    def stdin(theta, fi):
        return ["PARMOM", f"{len(npu)} {len(spqf)}",
                *[_hex(x) for x in (_crystal_energy(137.0), -_F32(_INNER_EV) / _HARTREE,
                                    _F32(theta), _F32(fi), *map(_F32, (*rar1, *rar2)))],
                *[_hex(_F32(x)) for beam in spqf for x in beam], " ".join(map(str, npu))]

    return [
        ("parallel_momenta_normal", "normal incidence, output beams not in list order",
         stdin(0.0, 0.0)),
        ("parallel_momenta_oblique", "oblique incidence, output beams not in list order",
         stdin(0.3, 1.1)),
        ]


def _outxist_cases():
    """The case of the beam search of OUTXIST: output beams found once, found
    twice (the last one counts), not in the beam set (zero), and within and
    outside the tolerance of 1e-6."""
    rng = np.random.default_rng(500)
    pqf = [(0, 0), (1, 0), (0, 1), (-1, 0), (0.5, 0.5), (1, 0), (0, -1), (0.25, 0)]
    spqf = [(0, -1), (1, 0), (3, 3), (0.5, 0.5), (0, 0), (0.2500005, 0), (0.250002, 0),
            (-1, 0), (1, 1)]
    npu = [5, 2, 3, 4, 1, 6, 7, 9]
    xi = _random_complex(rng, len(pqf))
    return [("outxist_beam_search", "OUTXIST, output beams found once or twice in the beam "
             "set, not in it, and within or outside 1e-6 of a beam",
             ["OUTXIST", f"{len(pqf)} {len(npu)} {len(spqf)} 4", _hex(_crystal_energy(100.0)),
              *[_hex(_F32(x)) for beam in [*pqf, *spqf] for x in beam],
              " ".join(map(str, npu)), *_complex_lines(xi),
              *_complex_lines(_random_complex(rng, 4))])]


def _amplitude_cases():
    """The cases of the routines of the X-matrix and layer copies, the top layer, the tensor amplitudes,
    DECIDE, the inner potential, the beam limit,
    the parallel momenta, the intensities and the output beams."""
    return [*_copy_x_matrices_cases(), *_load_layer_cases(),
            *_top_cases(), *_propagate_cases(),
            *_final1_cases(), *_finalov_cases(), *_decide_cases(),
            *_rint_cases(), *_inner_potential_cases(),
            *_beam_limit_cases(), *_parallel_momenta_cases(),
            *_exit_beam_index_cases(), *_outxist_cases(),
            *_composite_setup_cases(),
            *_lattice_sum_cutoff_cases()]


def build_legacy_driver(tl, workdir, flags):
    """Compile the legacy driver with the lib.tleed.f of the tree tl into
    workdir; return the executable."""
    lib = workdir / f"lib{flags}.o"
    exe = workdir / f"legacy{flags}"
    subprocess.run(["gfortran", flags, "-w", "-I", str(tl / "TensErLEED" / "src"),
                    "-c", "-o", str(lib), str(tl / "TensErLEED" / "lib" / "lib.tleed.f")],
                   check=True, cwd=workdir)
    subprocess.run(["gfortran", flags, "-w", "-o", str(exe), str(LEGACY_DRIVER),
                    str(lib), *LINK], check=True, cwd=workdir)
    return exe


def run_legacy_driver(exe, stdin):
    """Run the driver on the stdin lines; return the summary of its output."""
    return summarize(run_driver(exe, stdin))


def _differ_only_in(component, poss_bits):
    """Whether two interplanar vectors of the sublayer positions POSS (bits,
    column-major, one row per sublayer) differ only in the given component
    (0-based) by more than the 0.001 of the equal-vector test of SRTLAY."""
    poss = [struct.unpack(">f", bytes.fromhex(bits))[0] for bits in poss_bits]
    nsub = len(poss) // 3
    vectors = [[poss[c * nsub + i] - poss[c * nsub + j] for c in range(3)]
               for i in range(nsub) for j in range(i + 1, nsub)]
    return any(abs(u[component] - v[component]) > 0.001
               and all(abs(u[c] - v[c]) <= 0.001 for c in range(3) if c != component)
               for n, u in enumerate(vectors) for v in vectors[:n])


def _check_composite_cases():
    """Raise GeneratorError unless the GHMAT cases show what they are for:
    equal interplanar vectors (NGEQ), interplanar vectors that differ only in
    the third component, and others only in the first (normal) component, and
    are not equal (all NGEQ zero), sublayers sorted by
    SRTLAY (NORD), and coplanar sublayers (the x component of the interplanar
    vector is zero)."""
    cases = {case["id"]: case["expected"] for case in json.loads(VALUES.read_text())["cases"]}
    heads = lambda case_id, array: cases[f"ghmat_ir100_{case_id}"][array]["head"]
    checks = [
        ("thick_equal_vectors", any(n != "0" for n in heads("thick_equal_vectors", "NGEQ"))),
        ("thick_comp3_only_vectors",
         all(n == "0" for n in heads("thick_comp3_only_vectors", "NGEQ"))),
        ("thick_normal_only_vectors",
         all(n == "0" for n in heads("thick_normal_only_vectors", "NGEQ"))
         and _differ_only_in(0, heads("thick_normal_only_vectors", "POSS"))),
        ("thick_near_equal_vectors",
         any(n != "0" for n in heads("thick_near_equal_vectors", "NGEQ"))),
        ("thick_not_quite_equal_vectors",
         all(n == "0" for n in heads("thick_not_quite_equal_vectors", "NGEQ"))),
        ("unsorted_oblique", heads("unsorted_oblique", "NORD") != ["1", "2", "3"]),
        ("coplanar", heads("coplanar", "DRL")[0] == "00000000"),
        ]
    failed = [case_id for case_id, ok in checks if not ok]
    if failed:
        raise GeneratorError(f"the cases {failed} do not show what they are for")


def _check_pstemp_exit():
    """Raise GeneratorError unless the TSCATF cases exercise the early exit
    of PSTEMP (the DEL of the highest L stay zero) and its absence."""
    cases = {case["id"]: case["expected"] for case in json.loads(VALUES.read_text())["cases"]}
    for (case_id, array, first, count), zero in ((_ZERO_DEL, True), (_NONZERO_DEL, False)):
        head = cases[case_id][array]["head"][first:first + count]
        zeros = [bits == "00000000" for bits in head]
        if not (all(zeros) if zero else not any(zeros)):
            raise GeneratorError(f"{case_id}: {array} {head} does not show "
                                 f"{'an early exit' if zero else 'no early exit'}")


def _check_amplitude_cases(exe, cases):
    """Raise GeneratorError unless the cases of the top layer, the tensor
    amplitudes, DECIDE, RINT_SIMPLE and OUTXIST show what they are for."""
    blocks = {ident: read_blocks(run_driver(exe, stdin)) for ident, _, stdin in cases}
    values = lambda ident, name: blocks[ident][0][name][1]
    decide_text = "\n".join(blocks["decide_normal"][1])
    checks = {
        "toplay_pivoting interchanges rows": values("toplay_pivoting", "PIVOT")[:8]
            != [str(i) for i in range(1, 9)],
        "toplay_packed_oblique leaves XI for IIN > 1":
            values("toplay_packed_oblique", "XI_02") != values("toplay_packed_oblique", "XI_01"),
        "final1_lmax4 interchanges rows": any(
            pivot not in ("0", str(i + 1))
            for i, pivot in enumerate(values("final1_lmax4", "IPLE"))),
        "finalov has a zero for |CAF| < 1e-6":
            values("finalov_full", "ALM_01")[2:4] == ["00000000", "00000000"],
        "decide_normal shows every message": all(
            text in decide_text for text in ("incident beam", "can propagate",
                                             "can't propagate", "not yet known",
                                             "known from previous")),
        "decide_oblique recomputes NEXIT = 1": all(
            values(f"decide_oblique_{k}", "KNOWN_EMERGE")[2:4] == ["0", "1"]
            for k in ("ak2", "ak3")),
        "rint_evanescent has evanescent beams":
            "00000000" in values("rint_evanescent", "AT")
            and any(v != "00000000" for v in values("rint_evanescent", "AT")),
        "outxist has a beam not in the set": "00000000" in values("outxist_beam_search",
                                                                  "XIST"),
        }
    failed = [name for name, ok in checks.items() if not ok]
    if failed:
        raise GeneratorError(f"cases that do not show what they are for: {failed}")


def _all_cases(run, exe):
    """CASES with the layer-stacking cases, after checking (with the legacy
    driver exe) that those of SUBRAS_BLAS converge or stop as intended."""
    stacking, outcomes = _stacking_cases()
    amplitudes = _amplitude_cases()
    _check_amplitude_cases(exe, amplitudes)
    cases = [*CASES, *stacking, _composite_stacking_case(exe), *amplitudes]
    for ident, _, stdin in stacking:
        if ident in outcomes:
            text = run_driver(exe, stdin)
            stops = "NO CONV IN SUBREF" in text
            if stops != (outcomes[ident] == "stops") or ("ITER IN SUBREF" in text) == stops:
                raise GeneratorError(f"{ident} does not {outcomes[ident][:-1]}: {text}")
            if ident == "subras_eps_zero":
                xs = re.findall(r"^ X =(.*)$", text, re.MULTILINE)
                if len(xs) < 2 or xs[-1] != xs[-2]:
                    raise GeneratorError(f"{ident}: X does not stagnate before LITER: {text}")
    return cases


def _generate(argv=None):
    """Generate tier1/refcalc_routines/values.json from the baseline."""
    generate(argv, __doc__.splitlines()[0], build_legacy_driver, run_legacy_driver,
             _all_cases, VALUES, "lib/lib.tleed.f",
             live=lambda case_id: next((arrays for prefix, arrays in LIVE_ARRAYS.items()
                                        if case_id.startswith(prefix)), ()))
    _check_pstemp_exit()
    _check_composite_cases()


if __name__ == "__main__":
    main(_generate)
