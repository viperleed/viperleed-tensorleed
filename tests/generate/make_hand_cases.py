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
  Every other case requests tensors for all layers, so ANY_TENS of ref-calc
  (guard of the CYLM call and of ADREF2T) is otherwise never tested with a
  partial request. Only the requested T_* files exist; the case names the
  all-tensor run (tensors_as) whose T_* files they must equal.
- ag100_rfactor_hand: the pendry run of ag100_rfactor, edited in WEXPEL.
  pseudo_exp sets EOT = 1, so rfactor reads the experiment with READT as a
  pseudo-experiment in the layout of a theory spectrum: one geometry of the
  ag100_rfactor_errors spectrum (PSEUDO_EXP_GEOMETRY) replaces the
  experimental data after the title. The (2 0) and (2 1) beams start with
  zero intensities (not yet emerging), which READT skips. norm_max sets
  NORM = 2, so exp.column and theo.column are normalised to the highest
  intensity of each beam instead of the integral.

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
import re
import sys
import tempfile
import tomllib
from pathlib import Path

from .case_files import set_first_line_title, set_namelist_value, set_wexpel_title, write_case

CASES_DIR = Path(__file__).parents[1] / "cases"
HEADER = "# Generated by tests/generate/make_hand_cases.py"
# ag100_rfactor_hand/pseudo_exp: geometry of the ag100_rfactor_errors spectrum
# used as the pseudo-experiment (1: layer 1 displaced by -0.06 A; the
# ag100_rfactor spectrum is geometry 4, no displacement)
PSEUDO_EXP_GEOMETRY = 1
HARTREE = 27.211396   # eV, as in TensErLEED's GLOBAL
# ir100_2x1_o_unsorted/E118_L07_three_heights: x (A, along the surface
# normal, growing into the crystal) of the Ir N=2 sublayer, moved deeper
# from 1.1504 so that the three sublayers of the composite layer have
# distinct heights
DEEPER_IR_X = 1.2004
# ir100_2x1_o_thick_oblique: THETA, FI (degrees) of the incident beam, as
# in ag100_oblique
OBLIQUE_INCIDENCE = (12.0, 33.0)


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


def ag100_psformat2():
    """Spec of ag100_psformat2: the phase shifts of ag100 in PSFORMAT 2."""
    case, source = "ag100_psformat2", "ag100"
    runs, inputs = _source_runs("refcalc", source, ["E045_L06", "E141_L08"])
    for run in runs:
        inputs[run["stdin"]] = phase_shifts_to_format2(
            set_first_line_title(inputs[run["stdin"]], f"tl-test {case}"))
    return {"program": "refcalc", "name": case,
            "description": "Ag(100) as ag100, phase shifts in the alternative format "
                           "(PSFORMAT = 2, energies in eV)",
            "covers": ["bravais", "psformat-2", "tensors"],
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


CASES = {f.__name__: f for f in (ir100_2x1_o_unsorted, ir100_2x1_o_thick_oblique,
                                 ir100_2x1_o_thick_partial, ag100_psformat2, ag100_rfactor_hand)}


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
