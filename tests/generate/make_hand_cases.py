"""Derive hand-made test cases from the frozen inputs of existing cases.

Some input paths of TensErLEED are never produced by viperleed (README,
'Known coverage gaps'). Each case here is a deterministic text edit of the
committed inputs of an existing case of the same system, so the physics
stays the same and only the input form differs:

- ir100_2x1_o_unsorted: the sublayers of the composite layer type 1 of
  ir100_2x1_o (O, Ir, Ir) are listed as Ir, Ir, O, i.e. not in ascending
  order along the surface normal (+x). SRTLAY has to re-sort them. The
  site type and the tensor file name of each sublayer move with it, so the
  structure and the tensor files are those of the source case: the
  expected outputs of E118_L07 and E110-122_L07 equal those of the source
  case apart from the title line.
  Run E118_L07_three_heights also moves the Ir N=2 sublayer deeper
  (DEEPER_IR_X; x grows into the crystal) and lists the sublayers as
  Ir N=2, O, Ir N=3: three distinct heights, deepest (largest x) first,
  so that SRTLAY has to move two sublayers and pick the smallest x of
  several candidates. Its structure
  differs from the source case, so its outputs are its own.
- ag100_psformat2: the phase shifts of ag100 in the alternative format
  read by READIN for PSFORMAT = 2 ('Rundgren_v1.7' in the FIN). Format 1 gives,
  for each energy (Hartree, F7.4), the phase shifts of each element on two
  lines of 10F7.4; format 2 gives, for each element, two header lines and
  one line per energy with the energy in eV (F8.3) and up to 20 phase
  shifts (F8.4). The phase shifts are copied digit for digit; the energies
  are converted with the HARTREE constant of TensErLEED (27.211396 eV) and
  rounded to 0.001 eV, so after READIN divides them by HARTREE they differ
  from the format-1 values by up to 2e-5 Hartree. fd.out is identical to
  that of ag100 apart from the title line; amp.out and the T_* files
  differ slightly (own expected outputs).
  The format-2 header holds the inner-potential parameters (format 202:
  PSL1, EM, C1..C8). ref-calc uses EM to choose the formula for the inner
  potential: EM = 0 selects V = WORKFN - max(C1 + C2/sqrt(E + WORKFN + C3),
  C4), the formula format-1 runs use (EM is never set there), so EM = 0
  and C1..C4 are those of the format-1 header. C5..C8 only enter for EM > 0
  and are 0. PSL1 is read but never used; it is set to the number of phase
  shifts per energy. The title line (PAR1) is only printed.
  Run E045_L06_em sets EM = 99 and C5..C8 to non-zero values (EM_HEADER), so
  the inner potential follows the other formula (ref-calc.f 750-751);
  there is no format-1 equivalent, the outputs are its own.
  Run E045_L06_hartree_energies moves the first energy of each element
  (PS2_FIRST_ENERGIES, eV, from 14.999) to values at which a division by
  HARTREE = 27.211396 and by 27.2114 give different 4-decimal results in the
  first-energy echo of the standard output; the phase shifts stay the same.
- ag100_input_forms: ag100 inputs with an input form viperleed does not
  write, each a deterministic edit of a run of ag100 (FIN and PARAM):
  E210_L10 is E210_L09 with LMAX = 10 (phase shifts and beams as in the
  source; the PARAM sizes MLMAX, MNLMO and MNLM follow LMAX);
  E045_L06_npun15/16/30 list 15, 16 and 30 beams (cycling through the 49
  beams) in the NPUN record, which is read in lines of 15 entries: one full
  line, one full line plus one entry, and two full lines;
  E045_L06_asbulk_small has ASBULK(1) = 1.2 A instead of the ASA(1) = 2.0365 A
  of the source, so that the bulk interlayer vector differs from the
  surface one; E045_L06_tslab1_asbulk_small is that input with TSLAB = 1
  (bulk stack given by the user instead of layer doubling). With TSLAB = 1
  ASB is not set for the first component, and ref-calc divides by
  AMIN1(ASB(1), ASA(1)) (legacy ref-calc.f:680, SIGFPE in the debug build with
  legacy and ported code alike); the run opts out of the debug build
  (README, 'Rules'). E045-047_L06_ef_on_grid has EF exactly on the energy
  grid (EI, EF, DE = 45, 47, 1 eV, exact in binary), whereas viperleed
  writes EF 0.01 eV above the last energy: the energy EEV = EF is computed.
- ir100_2x1_o_thick_oblique: runs E050_L06 and E110-122_L07 of
  ir100_2x1_o_thick at oblique incidence (THETA, FI as ag100_oblique,
  OBLIQUE_INCIDENCE). It is the only case with a Bravais tensor layer
  above a bulk with several beam sets (KNBS > 1) and more than one layer
  computation per energy: off normal incidence, DECIDE recomputes the
  layer matrices for later exit beams too, so the CYLM that FINAL1 gets
  must be complete after each of them, not only after the first. The
  structure differs from the source case, so its outputs are its own.
- ir100_2x1_o_thick_partial: run E050_L06 of ir100_2x1_o_thick_oblique
  with tensor output requested for only some stack layers (the flag
  'Tensor output is required' of the other layers set to 0 and their file
  names removed): run top_E050_L06 only for the top layer (Bravais O),
  run layer3_E050_L06 only for layer 3 (a composite layer, below the layers
  at which FINAL1 can be called), run layers135_E050_L06 for layers 1, 3 and
  5, i.e. with layers without tensor output between them.
  Every other case except ag100_oblique_partial requests tensors for all
  layers, so ANY_TENS of ref-calc (guard of the CYLM call and of ADREF2T) is
  otherwise never tested with a partial request. Only the requested T_* files exist; the case names the
  all-tensor run (tensors_as) whose T_* files they must equal.
- ag100_oblique_partial: run E138-147_L08 of ag100_oblique with tensor output
  requested only for layer 5, the last one of the stack (edited as
  ir100_2x1_o_thick_partial). The wave field has to pass three adjacent
  Bravais layers without tensor output below the first layer, at each of
  four energies. T_5 must equal that of the all-tensor run (tensors_as).
- ag100_bulk2_one_beam: run E045_L06 of ag100_bulk2 at 3 and 4 eV with
  TST = 0.99 and the incident beam at ONE_BEAM_INCIDENCE. Only the specular
  beam enters layer doubling (the one-beam branch, N = 1), and off normal
  incidence its two plane-wave propagators differ, so a mix-up of them
  changes the outputs. The phase shifts are extrapolated below the first
  tabulated energy. The outputs are its own.
- cu111_input_limits: cu111 at the limits of what ref-calc accepts.
  E050_L02_acute_npsi2 is E050_L05 with LMAX = 2, IDEG = 6, phase shifts at two
  energies only (NPSI = 2, ACUTE_PHASE_ENERGIES, which bracket the energy
  inside the crystal) and the last beam of the list among the output beams.
  IDEG = 6 needs lattice vectors at 60 degrees, so ARA2 and ARB2 become the
  sum of the two vectors of the source (the same lattice) and the beam
  indices (h, k) become (h, h + k): the beams and their order stay.
  E140_L18_top is E140_L07 with LMAX = 18, the highest one ref-calc is run
  with, and tensor output for the top layer only (the files grow with LMAX).
  At 50 eV the high l amplify rounding: other compiler flags or another BLAS
  library would change the outputs beyond the tolerances.
- ir100_2x1_o_incident_second: run E050_L06 of ir100_2x1_o with the first two
  beams of the first beam set exchanged, so that the incident beam is not the
  first of its set; the output beam numbers follow. Run with a poisoned heap,
  as the amplitudes of the other beams must be zeroed explicitly.
- ag100_rfactor_hand: the pendry run of ag100_rfactor, edited in WEXPEL.
  pseudo_exp sets EOT = 1, so rfactor reads the experiment with READT as a
  pseudo-experiment in the layout of a theory spectrum: one geometry of the
  ag100_rfactor_errors spectrum (PSEUDO_EXP_GEOMETRY) replaces the
  experimental data after the title. The (2 0) and (2 1) beams start with
  zero intensities (not yet emerging), which READT skips. norm_max sets
  NORM = 2, so exp.column and theo.column are normalised to the highest
  intensity of each beam instead of the integral.
- ag100_rfactor_params: rfactor input parameters, one run each, from the
  ag100_rfactor pendry run unless noted. The 2001 CPC paper (Table 7 and
  p. 415) describes them only for the R-factor input of search (rf.info).
  theory_beam_unmatched: experimental beam 3 is removed, so theory beam 3
  has no experimental counterpart; as viperleed writes it, KAV = 0 for that
  beam, MITTEL = 0 after the experimental beams and MNBED = 3. CPC: KAV(k) = j
  puts theory beam k into group j, whose beams are averaged; KAV = 0 is not
  described. weights_all: WR = 0.1, 0.2, 0.3, 0.4 weights R2, R_ZJ, R_P and
  R_S in the average R factor; not in CPC, where search uses either R_P or
  R2. smooth_gap: the explicit_gap run of ag100_rfactor_gaps (one gap) with
  ISMOTH = 2; CPC: ISMOTH smooths the experimental data that many times
  with a three-point formula; gaps are not described. all_fractional:
  MITTEL = 2 for every beam, so there are no integer beams (NINT = 0); CPC:
  MITTEL groups the beams into two sets for R-factor averaging, e.g.
  integer and fractional. ipr2: IPR = 2 with ISMOTH = 1, so the smoothed
  curves are printed as well; CPC: IPR (0, 1, 2) sets the amount of
  standard output, for debugging. gaps3_all: GAPS3, one explicit gap in
  each of experimental beams 1, 2 and 4, with all four weights of
  weights_all; MNGAP = 3. Each beam has at most one gap: the gap integrals
  of several gaps in one beam are overwritten in legacy (README, known
  baseline issues). autogap_edge_r2_v0std: the experimental points of beam
  4 from 205 to 212 eV are removed (EDGE_HOLE), with R2 only; rfactor
  detects the hole as a gap, which lies outside the energy interval common
  to theory and experiment for some inner-potential shifts.
  gap_edge_lo_r2: an explicit gap LOW_GAP just above the first data point
  of beam 1, V0 from -5 to +5 eV, R2 only; for the larger shifts the gap
  lies partly before the start of the theory. gap_edge_lo_allw: an explicit
  gap LOW_GAP_ALLW in beam 1, V0 from -10 to +10 eV, all four weights of
  weights_all; as gap_edge_lo_r2, also for the Zanazzi-Jona and R_S
  integrals. Both make the gap integrals read theory elements below index
  1, which count as zero; the debug build stops if such a read reaches
  memory. gap_edge_hi_allw: an explicit gap HIGH_GAP near the upper end of
  beam 1, V0 from -6 to +10 eV, all four weights of weights_all; for the
  larger shifts the gap lies partly beyond the end of the theory. no_overlap: all experimental
  points below NO_OVERLAP_EXP_MIN are removed and EMAX is raised, so no beam
  overlaps the theory (up to 216 eV); legacy ends normally and prints
  asterisks for the average R factors in ROUT and stdout.
  no_overlap is not run in the debug build (README, 'Rules'): its input
  drives undefined behaviour that the legacy code shares, named in
  case.toml. autogap_edge_r2_v0std, gap_edge_lo_r2, gap_edge_lo_allw and
  gap_edge_hi_allw are also run with a poisoned heap (README, 'Rules').
- ag100_rfactor_beams: the ag100_rfactor pendry run with N_BEAMS
  experimental and theory beams instead of 4, each a copy of one of the 4
  beams with its intensities scaled by a smooth factor that differs between
  beams. KAV, NBEA, IBP and MITTEL are read as records of 25 entries: nb25
  fills one record exactly (followed by a blank line, as viperleed writes
  it), nb30 needs two.

Writes tests/cases/<program>/<case>/{case.toml, inputs/}; the expected
outputs come from make_expected.py. With --check, the cases are derived
into a temporary directory and compared with the committed ones.

Usage (env tl-tests):
    python -m generate.make_hand_cases [--only CASE ...] [--check]
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-14'
__license__ = 'GPLv3+'

import argparse
import math
import re
import sys
import tempfile
import tomllib
from pathlib import Path

from harness.param_size import MNLM_BY_LMAX, MNLMO_BY_LMAX

from .case_files import set_first_line_title, set_namelist_value, set_wexpel_title, write_case

CASES_DIR = Path(__file__).parents[1] / "cases"
HEADER = "# Generated by tests/generate/make_hand_cases.py"
# ag100_rfactor_hand/pseudo_exp: geometry of the ag100_rfactor_errors spectrum
# used as the pseudo-experiment (1: layer 1 displaced by -0.06 A; the
# ag100_rfactor spectrum is geometry 4, no displacement)
PSEUDO_EXP_GEOMETRY = 1
HARTREE = 27.211396   # eV, as in TensErLEED's GLOBAL
# ag100_psformat2/E045_L06_em: PSFORMAT 2 header values (EM, C5, C6, C7, C8);
# EM > 0 selects the second inner-potential formula
EM_HEADER = (99.0, -9.5, 0.3, -0.02, 0.001)
# ag100_psformat2/E045_L06_hartree_energies: first phase-shift energy (eV) of
# element 1 and 2; E / 27.211396 and E / 27.2114 are (in single precision)
# on different sides of a 4-decimal rounding boundary (0.58255, 0.64925)
PS2_FIRST_ENERGIES = (15.852, 17.667)
# ag100_input_forms: PARAM sizes MNLMO and MNLM of LMAX = 10
LMAX10_SIZES = (34914, 36124)
# ag100_input_forms/E045_L06_asbulk_small: ASBULK(1), A
SMALL_ASBULK = 1.2
# ag100_input_forms/E045-047_L06_ef_on_grid: EI, EF, DE (eV; three energies)
EF_ON_GRID_ENERGIES = (45.0, 47.0, 1.0)
# ir100_2x1_o_unsorted/E118_L07_three_heights: x (A, along the surface
# normal, growing into the crystal) of the Ir N=2 sublayer, moved deeper
# from 1.1504 so that the three sublayers of the composite layer have
# distinct heights
DEEPER_IR_X = 1.2004
# ag100_rfactor_params/gaps3_all: explicit gaps, (experimental beam, first and
# last energy in eV), one in each of three beams
GAPS3 = ((1, 70.0, 75.0), (2, 120.0, 126.0), (4, 190.0, 195.0))
# ag100_rfactor_params/autogap_edge_r2_v0std: experimental points removed,
# (experimental beam, first and last energy in eV)
EDGE_HOLE = (4, 205.0, 212.0)
# ag100_rfactor_params/gap_edge_lo_r2: explicit gap (experimental beam, first
# and last energy in eV) just above the first data point of beam 1 (48 eV;
# the theory starts at 45 eV), and the inner-potential range (eV)
LOW_GAP = (1, 49.0, 53.0)
LOW_GAP_V0 = (-5.0, 5.0)
# ag100_rfactor_params/gap_edge_lo_allw: as LOW_GAP, LOW_GAP_V0, with a
# larger range of inner-potential shifts
LOW_GAP_ALLW = (1, 51.0, 56.0)
LOW_GAP_ALLW_V0 = (-10.0, 10.0)
# ag100_rfactor_params/gap_edge_hi_allw: explicit gap (experimental beam,
# first and last energy in eV) near the upper end of beam 1 (the theory ends
# at 216 eV), and the inner-potential range (eV)
HIGH_GAP = (1, 208.0, 214.0)
HIGH_GAP_V0 = (-6.0, 10.0)
# ag100_rfactor_params/no_overlap: experimental points below this energy (eV)
# are removed from every beam, and EMAX is set to NO_OVERLAP_EMAX
NO_OVERLAP_EXP_MIN = 220.0
NO_OVERLAP_EMAX = 300.0
# ag100_rfactor_beams: number of experimental and theory beams per run
N_BEAMS = (25, 30)
# ir100_2x1_o_thick_oblique: THETA, FI (degrees) of the incident beam, as
# in ag100_oblique
OBLIQUE_INCIDENCE = (12.0, 33.0)
# cu111_input_limits/E050_L02_acute_npsi2: the two phase-shift energies
# (Hartree, as written in the FIN) kept
ACUTE_PHASE_ENERGIES = (" 2.0947", " 2.3152")
# ag100_bulk2_one_beam: THETA, FI (degrees) of the incident beam; EI, EF, DE
# (eV; two energies, 3 and 4 eV); TST, high enough to leave one beam
ONE_BEAM_INCIDENCE = (2.0, 20.0)
ONE_BEAM_ENERGIES = (3.0, 4.01, 1.0)
ONE_BEAM_TST = 0.99


def _source_runs(program, source, run_names):
    """The runs of an existing case and the texts of their input files by path."""
    case_dir = CASES_DIR / program / source
    runs = {r["name"]: r for r in tomllib.loads((case_dir / "case.toml").read_text())["runs"]}
    runs = [runs[name] for name in run_names]
    paths = {p for run in runs
             for p in (run["stdin"], run["param"], *run.get("files", {}).values())}
    return runs, {path: (case_dir / path).read_text() for path in sorted(paths)}


def permute_sublayers(fin, ltype, order):
    """Reorder the sublayers of layer type `ltype` in a ref-calc FIN.

    order[i] is the (1-based) source sublayer that becomes sublayer i + 1.
    Permutes the sublayer lines of the layer-type block (site type and
    position) and the tensor file names of every stacked layer of that type.
    """
    lines = fin.split("\n")
    n = len(order)

    def permute(first):
        """Reorder the n lines starting at index `first` according to `order`."""
        block = lines[first:first + n]
        lines[first:first + n] = [block[k - 1] for k in order]

    start = lines.index(f"-   layer type {ltype} ---")
    if not re.match(rf"\s*{n}\s+number of Bravais sublayers in layer {ltype}\b",
                    lines[start + 2]):
        raise ValueError(f"layer type {ltype} does not have {n} sublayers")
    permute(start + 3)
    stacked = [i for i, l in enumerate(lines)
               if re.search(rf": layer type {ltype}, interlayer vector below", l)]
    if not stacked:
        raise ValueError(f"layer type {ltype} is not stacked")
    for i in stacked:
        if lines[i + 1].split()[0] == "1":       # tensor output: one file name per sublayer
            names = lines[i + 2:i + 2 + n]
            if not all(f"sublayer {k}" in l for k, l in enumerate(names, 1)):
                raise ValueError(f"tensor file names after line {i + 1} not found")
            # (file name with its padding, comment)
            fields = [re.match(r"(\S+\s+)(.*)", l).groups() for l in names]
            for j, k in enumerate(order):
                name, comment = fields[k - 1][0], fields[j][1]
                width = max(len(name), len(fields[j][0]))
                lines[i + 2 + j] = name.strip().ljust(width) + comment
    return "\n".join(lines)


def set_sublayer_x(fin, ltype, sublayer, x):
    """Set the x position (along the surface normal) of one sublayer of layer
    type `ltype` in a ref-calc FIN, in the fixed columns of the sublayer line
    (site type I3, then x, y, z as F9.4)."""
    lines = fin.split("\n")
    i = lines.index(f"-   layer type {ltype} ---") + 2 + sublayer
    lines[i] = lines[i][:3] + f"{x:9.4f}" + lines[i][12:]
    return "\n".join(lines)


def set_incidence(fin, theta, fi):
    """Set the polar and azimuthal angles of the incident beam in a ref-calc
    FIN (the THETA FI line, 2F9.4)."""
    lines = fin.split("\n")
    (i,) = [n for n, line in enumerate(lines) if line.rstrip().endswith("THETA FI")]
    lines[i] = f"{theta:9.4f}{fi:9.4f}" + lines[i][18:]
    return "\n".join(lines)


def keep_tensors_of_layers(fin, layers):
    """Request tensor output in a ref-calc FIN only for the stack layers
    (1-based, from the top) in `layers`: the flag of every other layer is set
    to 0 and its tensor file names are removed."""
    out, lines, i = [], fin.split("\n"), 0
    while i < len(lines):
        out.append(lines[i])
        if "Tensor output is required" in lines[i]:
            (layer,) = re.findall(r"layer (\d+): layer type", lines[i - 1])
            names = 0
            while lines[i + 1 + names].startswith("T_"):
                names += 1
            if int(layer) in layers:
                out += lines[i + 1:i + 1 + names]
            else:
                out[-1] = "  0" + lines[i][3:]
            i += names
        i += 1
    return "\n".join(out)


def phase_shifts_to_format2(fin):
    """Rewrite the phase-shift block of a ref-calc FIN from PSFORMAT 1 to 2.

    The title of the phase shifts (PAR1, read as A8, A70 after a blank PAR0)
    names the title of the FIN.
    """
    lines = fin.split("\n")
    ifmt = next(i for i, l in enumerate(lines) if l.split()[1:2] == ["PSFORMAT"])
    if lines[ifmt][:3] != "  1":
        raise ValueError("phase shifts are not in format 1")
    head = ifmt + 2
    nel = int(lines[head][:3])
    c4, c1, c2, c3 = (float(lines[head][4 + 8 * k:12 + 8 * k]) for k in range(4))
    end = next(i for i in range(head, len(lines)) if lines[i].startswith("---"))
    block = lines[head + 1:end]
    per_energy = 1 + 2 * nel
    if len(block) % per_energy:
        raise ValueError("phase-shift block is not NPSI x (energy + NEL x 2 lines)")
    energies, shifts = [], [[] for _ in range(nel)]
    for k in range(0, len(block), per_energy):
        energies.append(float(block[k]))
        for iel in range(nel):
            text = block[k + 1 + 2 * iel] + block[k + 2 + 2 * iel]
            shifts[iel].append([text[j:j + 7] for j in range(0, len(text), 7)])
    nps = len(shifts[0][0])
    if nps > 20 or any(len(s) != nps for el in shifts for s in el):
        raise ValueError("unexpected number of phase shifts per energy")
    new = [f"{nel:3d}" + " " * 42 + "NEL",
           f"{'':8}{f'phase shifts of {lines[0].strip()}, Rundgren_v1.7 layout':<70}",
           f"{'':3}{nps:3d}{'':2}{0.0:6.2f}{'':1}" + "".join(f"{c:7.2f}" for c in (c1, c2, c3, c4))
           + f"{'':2}{0.0:7.2f}" + "".join(f"{0.0:8.4f}" for _ in range(3))]
    for iel in range(nel):
        new += [f"element {iel + 1}",
                "  E (eV)" + "".join(f"{f'l={l}':>8}" for l in range(nps))]
        new += [f"{e * HARTREE:8.3f}" + "".join(f"{float(p):8.4f}" for p in ps)
                for e, ps in zip(energies, shifts[iel])]
    lines[ifmt] = "  2" + lines[ifmt][3:]
    lines[head:end] = new
    return "\n".join(lines)


def set_ps2_header(fin, em_header):
    """Set EM, C5..C8 in the PSFORMAT 2 header of a ref-calc FIN.

    The header line is PSL1 (3I), EM (F6.2), C1..C4 (F7.2 each), C5 (F7.2), C6..C8
    (F8.4 each), as written by phase_shifts_to_format2.
    """
    lines = fin.split("\n")
    head = next(i for i, l in enumerate(lines) if l.split()[1:2] == ["PSFORMAT"]) + 2
    old = lines[head + 2]
    em, c5, c6, c7, c8 = em_header
    lines[head + 2] = (f"{old[:8]}{em:6.2f}{old[14:45]}{c5:7.2f}"
                       + "".join(f"{c:8.4f}" for c in (c6, c7, c8)))
    if len(old) != len(lines[head + 2]):
        raise ValueError("unexpected PSFORMAT 2 header layout")
    return "\n".join(lines)


def set_ps2_first_energies(fin, energies):
    """Set the first energy (eV, F8.3) of each element in a PSFORMAT 2 FIN block."""
    lines = fin.split("\n")
    firsts = [i + 2 for i, l in enumerate(lines) if l.startswith("element ")]
    if len(firsts) != len(energies):
        raise ValueError("one energy per element expected")
    for i, energy in zip(firsts, energies):
        lines[i] = f"{energy:8.3f}" + lines[i][8:]
    return "\n".join(lines)


def ag100_psformat2():
    """Spec of ag100_psformat2: the phase shifts of ag100 in PSFORMAT 2."""
    case, source = "ag100_psformat2", "ag100"
    runs, inputs = _source_runs("refcalc", source, ["E045_L06", "E141_L08"])
    for run in runs:
        inputs[run["stdin"]] = phase_shifts_to_format2(
            set_first_line_title(inputs[run["stdin"]], f"tl-test {case}"))
    run = runs[0]
    for suffix, edit in (("em", lambda fin: set_ps2_header(fin, EM_HEADER)),
                         ("hartree_energies",
                          lambda fin: set_ps2_first_energies(fin, PS2_FIRST_ENERGIES))):
        name = f"{run['name']}_{suffix}"
        runs.append({**run, "name": name, "stdin": f"inputs/FIN_{name}"})
        inputs[f"inputs/FIN_{name}"] = edit(inputs[run["stdin"]])
    return {"program": "refcalc", "name": case,
            "description": "Ag(100) as ag100, phase shifts in the alternative format "
                           "(PSFORMAT = 2, energies in eV)",
            "covers": ["bravais", "psformat-2", "tensors", "psformat-2-em"],
            "runs": runs, "inputs": inputs}


def ir100_2x1_o_unsorted():
    """Spec of ir100_2x1_o_unsorted: ir100_2x1_o with out-of-order sublayers."""
    case, source = "ir100_2x1_o_unsorted", "ir100_2x1_o"
    runs, inputs = _source_runs("refcalc", source, ["E118_L07", "E110-122_L07"])
    for run in runs:
        inputs[run["stdin"]] = permute_sublayers(
            set_first_line_title(inputs[run["stdin"]], f"tl-test {case}"),
            ltype=1, order=[2, 3, 1])
    (source_run,), source_inputs = _source_runs("refcalc", source, ["E118_L07"])
    three = {**source_run, "name": "E118_L07_three_heights",
             "stdin": "inputs/FIN_E118_L07_three_heights"}
    fin = set_first_line_title(source_inputs[source_run["stdin"]], f"tl-test {case}")
    inputs[three["stdin"]] = permute_sublayers(
        set_sublayer_x(fin, ltype=1, sublayer=2, x=DEEPER_IR_X), ltype=1, order=[2, 1, 3])
    runs.append(three)
    return {"program": "refcalc", "name": case,
            "description": "Ir(100)-(2x1)-O as ir100_2x1_o, sublayers of the composite "
                           "top layer listed out of order along the surface normal",
            "covers": ["composite-layer", "unsorted-sublayers", "tensors"],
            "runs": runs, "inputs": inputs}


def ir100_2x1_o_thick_oblique():
    """Spec of ir100_2x1_o_thick_oblique: ir100_2x1_o_thick at oblique incidence."""
    case, source = "ir100_2x1_o_thick_oblique", "ir100_2x1_o_thick"
    runs, inputs = _source_runs("refcalc", source, ["E050_L06", "E110-122_L07"])
    for run in runs:
        inputs[run["stdin"]] = set_incidence(
            set_first_line_title(inputs[run["stdin"]], f"tl-test {case}"),
            *OBLIQUE_INCIDENCE)
    return {"program": "refcalc", "name": case,
            "description": "Ir(100)-(2x1)-O as ir100_2x1_o_thick (Bravais tensor layer "
                           "above a bulk with several beam sets) at oblique incidence",
            "covers": ["oblique-incidence", "decide-kpar", "several-beam-sets", "tensors"],
            "runs": runs, "inputs": inputs}


def ir100_2x1_o_thick_partial():
    """Spec of ir100_2x1_o_thick_partial: tensors for only some stack layers."""
    case, source = "ir100_2x1_o_thick_partial", "ir100_2x1_o_thick_oblique"
    (source_run,), source_inputs = _source_runs("refcalc", source, ["E050_L06"])
    fin = set_first_line_title(source_inputs[source_run["stdin"]], f"tl-test {case}")
    runs, inputs = [], {source_run["param"]: source_inputs[source_run["param"]]}
    for name, layers in (("top_E050_L06", {1}), ("layer3_E050_L06", {3}),
                         ("layers135_E050_L06", {1, 3, 5})):
        run = {**source_run, "name": name, "stdin": f"inputs/FIN_{name}"}
        inputs[run["stdin"]] = keep_tensors_of_layers(fin, layers)
        runs.append(run)
    return {"program": "refcalc", "name": case,
            "description": "Ir(100)-(2x1)-O as ir100_2x1_o_thick_oblique with tensor "
                           "output requested only for the top layer, only for layer 3, "
                           "resp. for layers 1, 3 and 5",
            "covers": ["oblique-incidence", "partial-tensors"],
            "tensors_as": f"{source}/{source_run['name']}",
            "runs": runs, "inputs": inputs}


def ag100_oblique_partial():
    """Spec of ag100_oblique_partial: tensors for only the last stack layer."""
    case, source = "ag100_oblique_partial", "ag100_oblique"
    (source_run,), source_inputs = _source_runs("refcalc", source, ["E138-147_L08"])
    fin = set_first_line_title(source_inputs[source_run["stdin"]], f"tl-test {case}")
    name = f"layer5_{source_run['name']}"
    run = {**source_run, "name": name, "stdin": f"inputs/FIN_{name}"}
    return {"program": "refcalc", "name": case,
            "description": "Ag(100) as ag100_oblique with tensor output requested only "
                           "for layer 5, the last one",
            "covers": ["bravais", "oblique-incidence", "several-energies",
                       "partial-tensors"],
            "tensors_as": f"{source}/{source_run['name']}",
            "runs": [run],
            "inputs": {run["stdin"]: keep_tensors_of_layers(fin, {5}),
                       run["param"]: source_inputs[run["param"]]}}


def ag100_bulk2_one_beam():
    """Spec of ag100_bulk2_one_beam: one beam at oblique incidence."""
    case, source = "ag100_bulk2_one_beam", "ag100_bulk2"
    (run,), inputs = _source_runs("refcalc", source, ["E045_L06"])
    fin = set_first_line_title(inputs.pop(run["stdin"]), f"tl-test {case}")
    fin = set_fin_line(fin, "EI,EF,DE",
                       "".join(f"{e:9.2f}" for e in ONE_BEAM_ENERGIES))
    fin = set_fin_line(fin, "TST", f"{ONE_BEAM_TST:11.8f}")
    run = {**run, "name": "E003-004_L06", "stdin": "inputs/FIN_E003-004_L06"}
    inputs[run["stdin"]] = set_incidence(fin, *ONE_BEAM_INCIDENCE)
    return {"program": "refcalc", "name": case,
            "description": "Ag(100) as ag100_bulk2 with a single beam in layer doubling, "
                           "at oblique incidence",
            "covers": ["one-beam", "oblique-incidence", "layer-doubling",
                       "two-layer-bulk", "tensors"],
            "runs": [run], "inputs": inputs}


def acute_cell(fin):
    """A ref-calc FIN of a (1x1) hexagonal cell with a, b at 120 degrees,
    rewritten for the cell a, a + b at 60 degrees: the beam indices (h, k)
    become (h, h + k), so the beams and their order stay the same."""
    lines = fin.split("\n")
    vectors = {l[30:].strip(): [float(l[:9]), float(l[9:18])]
               for l in lines if l[30:].strip() in ("ARA1", "ARA2", "ARB1", "ARB2")}
    for i, line in enumerate(lines):
        name = line[30:].strip()
        if name in ("ARA2", "ARB2"):
            total = [x + y for x, y in zip(vectors[name[:3] + "1"], vectors[name])]
            lines[i] = "".join(f"{x:9.4f}" for x in total) + line[18:]
        elif " E = " in line:
            h, k = float(line[:10]), float(line[10:20])
            lines[i] = f"{h:10.5f}{h + k:10.5f}" + line[20:]
    return "\n".join(lines)


def add_output_beam(fin, beam):
    """Append `beam` to the one-line NPUN record of a ref-calc FIN."""
    lines = fin.split("\n")
    i = next(i for i, l in enumerate(lines) if l.rstrip().endswith("THETA FI"))
    lines[i - 1] = lines[i - 1].rstrip() + f"{beam:5d}"
    return "\n".join(lines)


def keep_phase_shift_energies(fin, energies):
    """Keep only the records of `energies` (text of the energy line) in the
    PSFORMAT 1 phase-shift block of a ref-calc FIN with LMAX < 10, where each
    element takes two lines per energy."""
    lines = fin.split("\n")
    head = next(i for i, l in enumerate(lines) if l.split()[1:2] == ["PSFORMAT"]) + 2
    per_energy = 1 + 2 * int(lines[head][:3])
    end = next(i for i in range(head, len(lines)) if lines[i].startswith("---"))
    kept = []
    for energy in energies:
        start = lines.index(energy, head + 1, end)
        kept += lines[start:start + per_energy]
    lines[head + 1:end] = kept
    return "\n".join(lines)


def swap_first_two_beams(fin):
    """Exchange the first two beams of the first beam set of a ref-calc FIN
    and renumber the output beams accordingly (one-line NPUN record)."""
    lines = fin.split("\n")
    first = next(i for i, l in enumerate(lines) if " E = " in l)
    lines[first:first + 2] = lines[first + 1], lines[first]
    i = next(i for i, l in enumerate(lines) if l.rstrip().endswith("THETA FI")) - 1
    numbers = [int(lines[i][k:k + 5]) for k in range(0, len(lines[i].rstrip()), 5)]
    lines[i] = "".join(f"{b:5d}" for b in sorted({1: 2, 2: 1}.get(b, b) for b in numbers))
    return "\n".join(lines)


def cu111_input_limits():
    """Spec of cu111_input_limits: cu111 at the limits of the accepted input."""
    case, source = "cu111_input_limits", "cu111"
    (low_run, high_run), sources = _source_runs("refcalc", source,
                                                ["E050_L05", "E140_L07"])
    low_fin, high_fin = (set_first_line_title(sources[run["stdin"]], f"tl-test {case}")
                         for run in (low_run, high_run))
    inputs, runs = {}, []

    def add(source_run, name, fin, lmax, extra, **flags):
        nlmo, nlm = MNLMO_BY_LMAX[lmax - 1], MNLM_BY_LMAX[lmax - 1]
        text = sources[source_run["param"]]
        for key, value in {"MLMAX": lmax, "MNLMO": nlmo, "MNLM": nlm, **extra}.items():
            text = set_param(text, key, value)
        inputs[f"inputs/FIN_{name}"] = set_fin_line(fin, "LMAX", f"{lmax:3d}")
        inputs[f"inputs/PARAM_{name}"] = text
        runs.append({**source_run, "name": name, "stdin": f"inputs/FIN_{name}",
                     "param": f"inputs/PARAM_{name}", **flags})

    n_beams = int(low_fin.split("\n")[7])
    acute = add_output_beam(acute_cell(low_fin), n_beams)
    add(low_run, "E050_L02_acute_npsi2",
        keep_phase_shift_energies(acute, ACUTE_PHASE_ENERGIES), 2,
        {"MIDEG": 6, "MNPSI": len(ACUTE_PHASE_ENERGIES),
         "MNPUN": 6, "MNT0": 6})
    add(high_run, "E140_L18_top", keep_tensors_of_layers(high_fin, {1}), 18, {})
    return {"program": "refcalc", "name": case,
            "description": "Cu(111) as cu111 at the limits of the accepted input: LMAX = 2 "
                           "with IDEG = 6 on a 60-degree cell, phase shifts at two energies "
                           "and the last beam as output beam; LMAX = 18",
            "covers": ["lmax-2", "lmax-18", "ideg-6", "npsi-2", "last-beam-output",
                       "tensors"],
            "runs": runs, "inputs": inputs}


def ir100_2x1_o_incident_second():
    """Spec of ir100_2x1_o_incident_second: the incident beam second in its set."""
    case, source = "ir100_2x1_o_incident_second", "ir100_2x1_o"
    (run,), inputs = _source_runs("refcalc", source, ["E050_L06"])
    inputs[run["stdin"]] = swap_first_two_beams(
        set_first_line_title(inputs[run["stdin"]], f"tl-test {case}"))
    return {"program": "refcalc", "name": case,
            "description": "Ir(100)-(2x1)-O as ir100_2x1_o with the incident beam second "
                           "in its beam set",
            "covers": ["composite-layer", "incident-beam-not-first", "tensors"],
            "runs": [run], "inputs": inputs}


def wexpel_head(wexpel):
    """The lines of an rfactor WEXPEL up to and including the title (the line
    after the &NL3 block), without the experimental data after it."""
    lines = wexpel.split("\n")
    i_title = lines.index(" &END", lines.index(" &NL3")) + 1
    return "\n".join(lines[:i_title + 1]) + "\n"


def pseudo_experiment(spectrum):
    """One geometry of a theory spectrum, in the layout READT reads.

    The theory spectrum (title, number of beams, beam lines, then for each
    energy one record per geometry: energy, geometry number, intensities) is
    the layout of READT without its title line. Only the records of
    PSEUDO_EXP_GEOMETRY are kept.
    """
    lines = spectrum.split("\n")
    nbeams = int(lines[1])
    out = lines[1:2 + nbeams]
    for line in lines[2 + nbeams:]:
        if line.strip() and round(float(line[7:14]) * 1e4) == PSEUDO_EXP_GEOMETRY:
            out += [line, ""]
    return "\n".join(out) + "\n"


def ag100_rfactor_hand():
    """Spec of ag100_rfactor_hand: a pseudo-experiment and max-normalised plots."""
    case, source = "ag100_rfactor_hand", "ag100_rfactor"
    (pendry,), inputs = _source_runs("rfactor", source, ["pendry"])
    inputs[pendry["stdin"]] = set_first_line_title(inputs[pendry["stdin"]], f"tl-test {case}")
    wexpel = set_wexpel_title(inputs.pop(pendry["files"]["WEXPEL"]), f"tl-test {case}")
    (mns,), mns_inputs = _source_runs("rfactor", "ag100_rfactor_errors", ["mns"])
    pseudo = {**pendry, "name": "pseudo_exp", "files": {"WEXPEL": "inputs/WEXPEL_pseudo_exp"}}
    inputs["inputs/WEXPEL_pseudo_exp"] = (wexpel_head(set_namelist_value(wexpel, "EOT", 1))
                                          + pseudo_experiment(mns_inputs[mns["stdin"]]))
    norm_max = {**pendry, "name": "norm_max", "files": {"WEXPEL": "inputs/WEXPEL_norm_max"}}
    inputs["inputs/WEXPEL_norm_max"] = set_namelist_value(wexpel, "NORM", 2)
    return {"program": "rfactor", "name": case,
            "description": "Ag(100) rfactor as ag100_rfactor pendry: a pseudo-experiment "
                           "(another geometry of the error calculation), plot "
                           "normalisation to the highest intensity",
            "covers": ["pseudo-experiment", "plot-norm-max"],
            "runs": [pseudo, norm_max], "inputs": inputs}


def set_beam_lines(wexpel, kav, nbea, ibp, mittel):
    """Replace the beam-index lines between &NL1 and &NL2 of an rfactor WEXPEL
    (KAV, NBEA, IBP, MITTEL; format 25I4, 25 entries per line). As viperleed
    writes them, a list whose last line is full is followed by a blank line."""
    lines = wexpel.split("\n")
    first, nl2 = lines.index(" &END") + 1, lines.index("&NL2")
    block = []
    for row in (kav, nbea, ibp, mittel):
        block += ["".join(f"{k:4d}" for k in row[i:i + 25]) for i in range(0, len(row), 25)]
        if len(row) % 25 == 0:
            block.append("")
    lines[first:nl2] = block
    return "\n".join(lines)


def drop_exp_beam(wexpel, beam):
    """Remove experimental beam `beam` (1-based) from an rfactor WEXPEL: its
    label line, the NEE/FAC line and its data, up to the next label."""
    lines = wexpel.split("\n")
    labels = [i for i, l in enumerate(lines) if re.fullmatch(r"\*\(.*\)\*\s*", l)]
    if beam >= len(labels):
        raise ValueError("only beams followed by another beam can be dropped")
    del lines[labels[beam - 1]:labels[beam]]
    return "\n".join(lines)


def drop_exp_points(wexpel, beam, emin, emax):
    """Remove the points with energies in [emin, emax] from experimental beam
    `beam` (1-based) of an rfactor WEXPEL. The remaining (energy, intensity)
    fields (E14.5) are kept digit for digit, 12 per line, and the number of
    points (I4) on the NEE/FAC line is updated."""
    lines = wexpel.split("\n")
    labels = [i for i, l in enumerate(lines) if re.fullmatch(r"\*\(.*\)\*\s*", l)]
    start = labels[beam - 1] + 1
    end = labels[beam] if beam < len(labels) else lines.index("", start)
    fields = [l[k:k + 14] for l in lines[start + 1:end] for k in range(0, len(l), 14)]
    kept = [f for k in range(0, len(fields), 2) if not emin <= float(fields[k]) <= emax
            for f in fields[k:k + 2]]
    lines[start:end] = ([f"{len(kept) // 2:4d}{lines[start][4:]}"]
                        + ["".join(kept[k:k + 12]) for k in range(0, len(kept), 12)])
    return "\n".join(lines)


def set_param(param, name, value):
    """Set one PARAMETER value (NAME = value) in a PARAM file."""
    new, n = re.subn(rf"\b({name}\s*=\s*)\d+", rf"\g<1>{value}", param)
    if n != 1:
        raise ValueError(f"expected one '{name} =' in PARAM, found {n}")
    return new


def add_gaps(wexpel, gaps):
    """GAP = 1 and the gap list read by GAPIN (I3, then I3,2F7.2 per gap) after
    the experimental data, before the trailing blank line."""
    lines = set_namelist_value(wexpel, "GAP", 1).split("\n")
    if lines[-2:] != ["", ""]:
        raise ValueError("WEXPEL must end with a blank line")
    block = [f"{len(gaps):3d}"] + [f"{beam:3d}{e1:7.2f}{e2:7.2f}" for beam, e1, e2 in gaps]
    return "\n".join(lines[:-2] + block + lines[-2:])


def ag100_rfactor_params():
    """Spec of ag100_rfactor_params: rfactor input parameters, one run each."""
    case = "ag100_rfactor_params"
    (pendry,), inputs = _source_runs("rfactor", "ag100_rfactor", ["pendry"])
    title = f"tl-test {case}"
    inputs[pendry["stdin"]] = set_first_line_title(inputs[pendry["stdin"]], title)
    wexpel = set_wexpel_title(inputs.pop(pendry["files"]["WEXPEL"]), title)
    runs = []

    def add(name, text, **source):
        path = f"inputs/WEXPEL_{name}"
        inputs[path] = text
        runs.append({**pendry, **source, "name": name, "files": {"WEXPEL": path}})

    # experimental beam 3, (2 0), removed: theory beam 3 has no experimental
    # counterpart, and viperleed writes KAV = 0 for it, MITTEL = 0 after the
    # experimental beams, and PARAM with MNBED = 3
    inputs["inputs/PARAM_unmatched"] = set_param(inputs[pendry["param"]], "MNBED", 3)
    add("theory_beam_unmatched",
        set_beam_lines(drop_exp_beam(wexpel, 3), kav=[1, 2, 0, 3], nbea=[1, 2, 3],
                       ibp=[1, 2, 3], mittel=[1, 1, 1, 0]),
        param="inputs/PARAM_unmatched")
    add("weights_all", set_namelist_value(wexpel, "WR", "0.1,0.2,0.3,0.4,"))
    (gap,), gap_inputs = _source_runs("rfactor", "ag100_rfactor_gaps", ["explicit_gap"])
    add("smooth_gap", set_namelist_value(
        set_wexpel_title(gap_inputs[gap["files"]["WEXPEL"]], title), "ISMOTH", 2))
    add("all_fractional", set_beam_lines(wexpel, kav=[1, 2, 3, 4], nbea=[1, 2, 3, 4],
                                         ibp=[1, 2, 3, 4], mittel=[2, 2, 2, 2]))
    add("ipr2", set_namelist_value(set_namelist_value(wexpel, "IPR", 2), "ISMOTH", 1))
    # one gap in each of three beams, so that the gap offsets of the later
    # beams are those of the earlier ones; MNGAP = number of gaps
    inputs["inputs/PARAM_gaps3"] = set_param(inputs[pendry["param"]], "MNGAP", len(GAPS3))
    add("gaps3_all", add_gaps(set_namelist_value(wexpel, "WR", "0.1,0.2,0.3,0.4,"), GAPS3),
        param="inputs/PARAM_gaps3")
    add("autogap_edge_r2_v0std",
        drop_exp_points(set_namelist_value(wexpel, "WR", "1.,0.,0.,"), *EDGE_HOLE),
        poison_heap=True)
    low_gap = set_namelist_value(wexpel, "WR", "1.,0.,0.,")
    for key, v0 in zip(("V01", "V02"), LOW_GAP_V0):
        low_gap = set_namelist_value(low_gap, key, f"{v0:.2f}")
    add("gap_edge_lo_r2", add_gaps(low_gap, [LOW_GAP]), poison_heap=True)
    low_gap = set_namelist_value(wexpel, "WR", "0.1,0.2,0.3,0.4,")
    for key, v0 in zip(("V01", "V02"), LOW_GAP_ALLW_V0):
        low_gap = set_namelist_value(low_gap, key, f"{v0:.2f}")
    add("gap_edge_lo_allw", add_gaps(low_gap, [LOW_GAP_ALLW]), poison_heap=True)
    high_gap = set_namelist_value(wexpel, "WR", "0.1,0.2,0.3,0.4,")
    for key, v0 in zip(("V01", "V02"), HIGH_GAP_V0):
        high_gap = set_namelist_value(high_gap, key, f"{v0:.2f}")
    add("gap_edge_hi_allw", add_gaps(high_gap, [HIGH_GAP]), poison_heap=True)
    no_overlap = set_namelist_value(wexpel, "EMAX", f"{NO_OVERLAP_EMAX:.2f}")
    for beam in range(1, 5):
        no_overlap = drop_exp_points(no_overlap, beam, 0.0, NO_OVERLAP_EXP_MIN - 0.01)
    add("no_overlap", no_overlap,
        no_debug=["No beam overlaps the theory: the averages over the beams divide",
                  "0 by 0, as in legacy rfactor.f (the legacy debug build stops with",
                  "SIGFPE there)."])
    return {"program": "rfactor", "name": case,
            "description": "Ag(100) rfactor input parameters, one run each: a theory beam "
                           "without experimental counterpart (KAV = 0), all four R-factor "
                           "weights, smoothing with a gap, only fractional beams "
                           "(MITTEL = 2), IPR = 2 with smoothing, gaps in three beams, a "
                           "detected gap at the upper end of the data, gaps below the start "
                           "of the theory with R2 and with all weights, a gap near the end of the theory with all weights, no "
                           "overlap with the theory; CPC 2001 Table 7 "
                           "covers KAV, ISMOTH, MITTEL and IPR, not KAV = 0, WR or gaps",
            "covers": ["kav-zero", "weights-all", "smoothing-gap", "fractional-only",
                       "ipr-2", "gaps-several-beams", "gap-outside-common-interval",
                       "gap-below-theory", "gap-near-theory-end", "no-overlap"],
            "runs": runs, "inputs": inputs}


def fortran_e14_5(x):
    """x in Fortran format E14.5 (0.ddddd E+xx)."""
    if x == 0:
        return "   0.00000E+00"
    mantissa, exponent = f"{x:.4E}".split("E")
    digits = mantissa.lstrip("-").replace(".", "")
    return f"{'-' if x < 0 else ''}0.{digits}E{int(exponent) + 1:+03d}".rjust(14)


def beam_scale(k, energy):
    """Intensity factor of the copies of a beam: smooth in energy, different for
    each beam k (0-based), so that every copy has its own R factor."""
    return 1.0 + 0.25 * math.sin(0.037 * energy * (k + 1) + k)


def copy_exp_beams(wexpel, n):
    """Experimental data of an rfactor WEXPEL with n beams: beam k (0-based) is
    beam k mod 4 of the source with its intensities scaled by beam_scale."""
    lines = wexpel.split("\n")
    i_data = lines.index(" (12E14.5)") + 1
    source, i = [], i_data
    while i < len(lines) and lines[i].strip():
        npts, rest = int(lines[i + 1][:4]), lines[i + 1][4:]
        values, i = [], i + 2
        while len(values) < 2 * npts:
            values += [float(v) for v in lines[i].split()]
            i += 1
        source.append((rest, values[0::2], values[1::2]))
    data = []
    for k in range(n):
        rest, energies, intensities = source[k % len(source)]
        data += [f"*({k:3d}  0)*", f"{len(energies):4d}{rest}"]
        pairs = [v for e, a in zip(energies, intensities) for v in (e, a * beam_scale(k, e))]
        data += ["".join(fortran_e14_5(v) for v in pairs[j:j + 12])
                 for j in range(0, len(pairs), 12)]
    return "\n".join(lines[:i_data] + data + lines[i:])


def copy_theory_beams(spectrum, n):
    """A theory spectrum of 4 beams with n beams, as copy_exp_beams: beam k is
    beam k mod 4 scaled by beam_scale. Each record is the energy and geometry
    (F7.2, F7.4) with the first 4 intensities, then 5 intensities per line."""
    lines = spectrum.split("\n")
    if int(lines[1]) != 4:
        raise ValueError("the source spectrum must have 4 beams")
    out = [lines[0], f"{n:5d}"]
    out += [f"{k + 1:5d}{1.0 + k:10.5f}{0.0:10.5f}{1:3d}" for k in range(n)]
    for line in lines[6:]:
        if not line.strip():
            continue
        energy = float(line[:7])
        source = [float(line[14 + 14 * j:28 + 14 * j]) for j in range(4)]
        values = [fortran_e14_5(source[k % 4] * beam_scale(k, energy)) for k in range(n)]
        out.append(line[:14] + "".join(values[:4]))
        out += ["".join(values[j:j + 5]) for j in range(4, n, 5)]
        if (n - 4) % 5 == 0:
            out.append("")
    return "\n".join(out) + "\n"


def ag100_rfactor_beams():
    """Spec of ag100_rfactor_beams: more experimental and theory beams than one
    25I4 record of KAV/NBEA/IBP/MITTEL holds."""
    case = "ag100_rfactor_beams"
    (pendry,), inputs = _source_runs("rfactor", "ag100_rfactor", ["pendry"])
    title = f"tl-test {case}"
    spectrum = set_first_line_title(inputs.pop(pendry["stdin"]), title)
    wexpel = set_wexpel_title(inputs.pop(pendry["files"]["WEXPEL"]), title)
    param = inputs.pop(pendry["param"])
    runs = []
    for n in N_BEAMS:
        name = f"nb{n}"
        inputs[f"inputs/spectrum_{name}"] = copy_theory_beams(spectrum, n)
        inputs[f"inputs/PARAM_{name}"] = set_param(set_param(param, "MNBED", n), "MNBTD", n)
        beams = list(range(1, n + 1))
        inputs[f"inputs/WEXPEL_{name}"] = set_beam_lines(
            copy_exp_beams(wexpel, n), kav=beams, nbea=beams, ibp=beams,
            mittel=[1 + k % 2 for k in range(n)])
        runs.append({**pendry, "name": name, "stdin": f"inputs/spectrum_{name}",
                     "param": f"inputs/PARAM_{name}",
                     "files": {"WEXPEL": f"inputs/WEXPEL_{name}"}})
    return {"program": "rfactor", "name": case,
            "description": "Ag(100) rfactor as ag100_rfactor pendry with 25 and 30 "
                           "experimental and theory beams (scaled copies of the 4 beams): "
                           "beam lists of one full 25I4 record and of two records",
            "covers": ["beams-25", "beams-over-25"],
            "runs": runs, "inputs": inputs}


def set_fin_line(fin, marker, value):
    """Replace the start of the one FIN line that contains `marker`."""
    lines = fin.split("\n")
    hits = [i for i, l in enumerate(lines) if marker in l]
    if len(hits) != 1:
        raise ValueError(f"expected one FIN line with '{marker}', found {len(hits)}")
    lines[hits[0]] = value + lines[hits[0]][len(value):]
    return "\n".join(lines)


def set_npun_beams(fin, n, n_beams):
    """The NPUN record of a ref-calc FIN (between the TST and THETA FI lines,
    15I5 per line) listing n beams, cycling through the first n_beams."""
    lines = fin.split("\n")
    start = next(i for i, l in enumerate(lines) if l.rstrip().endswith("TST")) + 1
    end = next(i for i, l in enumerate(lines) if l.rstrip().endswith("THETA FI"))
    beams = [1 + k % n_beams for k in range(n)]
    lines[start:end] = ["".join(f"{b:5d}" for b in beams[k:k + 15])
                        for k in range(0, n, 15)]
    return "\n".join(lines)


def ag100_input_forms():
    """Spec of ag100_input_forms: ag100 with input forms viperleed does not write."""
    case, source = "ag100_input_forms", "ag100"
    (run_e210, run_e045), sources = _source_runs("refcalc", source, ["E210_L09", "E045_L06"])
    fin_e210 = set_first_line_title(sources[run_e210["stdin"]], f"tl-test {case}")
    fin_e045 = set_first_line_title(sources[run_e045["stdin"]], f"tl-test {case}")
    param_e210, param_e045 = sources[run_e210["param"]], sources[run_e045["param"]]
    n_beams = int(fin_e045.split("\n")[7])
    asbulk = lambda fin: set_fin_line(fin, "ASBULK", f"{SMALL_ASBULK:9.4f}")
    inputs, runs = {}, []

    def add(name, fin, param, **flags):
        inputs[f"inputs/FIN_{name}"] = fin
        inputs[f"inputs/PARAM_{name}"] = param
        runs.append({**run_e045, "name": name, "stdin": f"inputs/FIN_{name}",
                     "param": f"inputs/PARAM_{name}", **flags})

    mnlmo, mnlm = LMAX10_SIZES
    add("E210_L10", set_fin_line(fin_e210, "   LMAX", " 10"),
        set_param(set_param(set_param(param_e210, "MLMAX", 10), "MNLMO", mnlmo),
                  "MNLM", mnlm))
    for n in (15, 16, 30):
        add(f"E045_L06_npun{n}", set_npun_beams(fin_e045, n, n_beams),
            set_param(set_param(param_e045, "MNPUN", n), "MNT0", n))
    add("E045_L06_asbulk_small", asbulk(fin_e045), param_e045)
    add("E045_L06_tslab1_asbulk_small", set_fin_line(asbulk(fin_e045), "TSLAB", "  1"),
        param_e045, poison_heap=True,
        no_debug=["TSLAB = 1 leaves ASB(1) unset; ref-calc.f divides by AMIN1(ASB(1),",
                  "ASA(1)) (legacy ref-calc.f:680, SIGFPE in the debug build)."])
    add("E045-047_L06_ef_on_grid",
        set_fin_line(fin_e045, "EI,EF,DE",
                     "".join(f"{e:9.2f}" for e in EF_ON_GRID_ENERGIES)),
        param_e045)
    return {"program": "refcalc", "name": case,
            "description": "Ag(100) as ag100 with input forms viperleed does not write: "
                           "LMAX = 10, 15, 16 and 30 output beams (NPUN), ASBULK different "
                           "from ASA, with and without a user-given bulk stack (TSLAB = 1), "
                           "EF exactly on the energy grid",
            "covers": ["lmax-10", "npun-records", "asbulk", "tslab-1", "ef-on-grid",
                       "tensors"],
            "runs": runs, "inputs": inputs}


CASES = {f.__name__: f for f in (ir100_2x1_o_unsorted, ir100_2x1_o_thick_oblique,
                                 ir100_2x1_o_thick_partial, ag100_oblique_partial,
                                 ag100_psformat2,
                                 ag100_input_forms, ag100_bulk2_one_beam,
                                 cu111_input_limits, ir100_2x1_o_incident_second,
                                 ag100_rfactor_hand,
                                 ag100_rfactor_params, ag100_rfactor_beams)}


def _write(spec, cases_dir):
    write_case(cases_dir / spec["program"] / spec["name"], HEADER, spec["program"],
               spec["description"], spec["covers"], spec["runs"], spec["inputs"],
               tensors_as=spec.get("tensors_as"))


def _differences(spec, derived_root):
    rel = Path(spec["program"]) / spec["name"]
    derived, committed = derived_root / rel, CASES_DIR / rel
    files = sorted({p.relative_to(derived) for p in derived.rglob("*") if p.is_file()}
                   | {p.relative_to(committed) for p in (committed / "inputs").rglob("*")
                      if p.is_file()} | {Path("case.toml")})
    return [str(rel / f) for f in files
            if not (derived / f).is_file() or not (committed / f).is_file()
            or (derived / f).read_bytes() != (committed / f).read_bytes()]


def main(argv=None):
    """Write the hand-made cases, or with --check compare them with the committed ones."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--only", nargs="+", choices=sorted(CASES))
    parser.add_argument("--check", action="store_true",
                        help="derive into a temporary directory and compare with the "
                             "committed cases")
    args = parser.parse_args(argv)
    specs = [CASES[name]() for name in (args.only or CASES)]
    if not args.check:
        for spec in specs:
            _write(spec, CASES_DIR)
            print(f"{spec['program']}/{spec['name']}: {len(spec['runs'])} runs")
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        differ = []
        for spec in specs:
            _write(spec, Path(tmp))
            differ += _differences(spec, Path(tmp))
    if differ:
        print("differs from the derived inputs:\n  " + "\n  ".join(differ))
        return 1
    print(f"{len(specs)} cases match their derivation")
    return 0


if __name__ == "__main__":
    sys.exit(main())
