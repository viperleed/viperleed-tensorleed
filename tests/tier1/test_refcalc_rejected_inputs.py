"""Tier 1: ref-calc rejects the inputs that its readers check.

The inputs are the converted FINs (TL >= 3.0.0 layout) of the cases; the
tests skip for a tree whose ref-calc does not read that layout.
Each test corrupts one value of the input of ir100_2x1_o/E050_L06 (or of
ag100_psformat2/E045_L06 for the checks of phase-shift format 2), so that
exactly one check fires (in the reader or, for the energy range, in the
energy loop), runs refcalc and checks
that it stops with a non-zero exit code and the check's message on stderr,
and that the message is not on stdout.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-11-10'
__license__ = 'GPLv3+'

import pytest

from harness.build import DEBUG, RELEASE, build_program
from harness.cases import RUN_TIMEOUT_S, iter_runs
from harness.fin_convert import convert_fin, reads_converted_fin
from harness.param_size import read_param
from harness.runner import run_program

CASE, RUN = next((c, r) for c, r in iter_runs(("refcalc",), only=("ir100_2x1_o",))
                 if r.name == "E050_L06")
CASE_MIX, RUN_MIX = next((c, r) for c, r in iter_runs(("refcalc",), only=("ag100_mix",))
                         if r.name == "E045_L06")
CASE_PS2, RUN_PS2 = next((c, r) for c, r in iter_runs(("refcalc",), only=("ag100_psformat2",))
                         if r.name == "E045_L06")
RUN_AG = next(r for _, r in iter_runs(("refcalc",), only=("ag100",))
              if r.name == "E045_L06")
RUN_CU = next(r for _, r in iter_runs(("refcalc",), only=("cu111",))
              if r.name == "E050_L05")


@pytest.fixture(autouse=True)
def _tree_reads_converted_fin(tl_root):
    if not reads_converted_fin(tl_root):
        pytest.skip("the ref-calc of this tree does not read the TL >= 3.0.0 FIN")


def _converted(run=RUN):
    """The converted FIN text of a run."""
    return convert_fin(run.stdin.read_text(), read_param(run.param))


def _fin(marker, value, occurrence=0, offset=0, run=RUN):
    """Converted FIN text with the integer (first three columns) of a line set to value.

    The line is offset lines after the occurrence-th (from 0) one that
    contains marker."""
    lines = _converted(run).splitlines(keepends=True)
    hits = [i for i, line in enumerate(lines) if marker in line]
    assert len(hits) > occurrence, f"{marker!r} not found {occurrence + 1} times in FIN"
    i = hits[occurrence] + offset
    lines[i] = f"{value:3d}" + lines[i][3:]
    return "".join(lines)


def _record(marker, value, column=0, offset=0, run=RUN):
    """Converted FIN text with one integer (5 columns) of a record set to value.

    The record is offset lines after the one that contains marker."""
    lines = _converted(run).splitlines(keepends=True)
    (i,) = [i for i, line in enumerate(lines) if marker in line]
    i += offset
    start = 5 * column
    lines[i] = lines[i][:start] + f"{value:5d}" + lines[i][start + 5:]
    return "".join(lines)


def _line(marker, text, run=RUN):
    """Converted FIN text with the line containing marker replaced by text."""
    lines = _converted(run).splitlines(keepends=True)
    (i,) = [i for i, line in enumerate(lines) if marker in line]
    lines[i] = text + "\n"
    return "".join(lines)


def _em(value):
    """Converted FIN text of the format-2 run with EM set to value."""
    lines = _converted(RUN_PS2).splitlines(keepends=True)
    # the format-2 header PSL1, EM, C1..C8 follows the title of the phase shifts
    (title,) = [i for i, line in enumerate(lines) if "Rundgren_v1.7 layout" in line]
    header = lines[title + 1]
    assert float(header[6:14]) == 0.0, header
    lines[title + 1] = header[:6] + f"{value:8.2f}" + header[14:]
    return "".join(lines)


# (id, FIN text, message that must be on stderr)
REJECTED = [
    pytest.param(lambda: _fin("number of Bravais sublayers in layer 2", 0),
                 "Number of subplanes in layer type 2 = 0 is less than 1",
                 id="nsub-zero"),
    # NSITE = 2 differs from NEL = 4 here, so the bound cannot be mistaken
    pytest.param(lambda: _fin("Atom N=2 (Ag)", 3, run=RUN_MIX),
                 "Site type 3 in sublayer 1 of layer 2: No such site defined",
                 id="site-type-above-nsite"),
    pytest.param(lambda: _fin("Atom N=2 (Ir)", 0),
                 "Site type 0 in sublayer 2 of layer 1: No such site defined",
                 id="site-type-zero"),
    pytest.param(lambda: _fin("top layer of bulk unit", 0),
                 "Top bulk layer is illegal layer type", id="toplayb-zero"),
    pytest.param(lambda: _fin("top layer of bulk unit", 8),
                 "Top bulk layer is illegal layer type", id="toplayb-above-nltype"),
    pytest.param(lambda: _fin("bottom layer of bulk unit", 0),
                 "Bottom bulk layer is illegal layer type", id="botlayb-zero"),
    pytest.param(lambda: _fin("bottom layer of bulk unit", 8),
                 "Bottom bulk layer is illegal layer type", id="botlayb-above-nltype"),
    pytest.param(lambda: _fin("TSLAB =", 2),
                 "TSLAB should be 0 or 1", id="tslab"),
    pytest.param(lambda: _fin("layer 6: layer type 6", 0),
                 "Stacked layer number 6 has illegal layer type", id="ltype-zero"),
    pytest.param(lambda: _fin("layer 6: layer type 6", 8),
                 "Stacked layer number 6 has illegal layer type", id="ltype-above-nltype"),
    pytest.param(lambda: _fin("LAY = 1: layer type no. 6", 2),
                 "Tensor LEED is currently not possible for a substrate type layer",
                 id="tensor-substrate-layer-with-superlattice"),
    pytest.param(lambda: _fin("TENSOR_OUTPUT", 2),
                 "Tensor LEED flag for layer 6 not 0 or 1", id="tensor-flag"),
    # A record with a value missing is not completed from the next line
    pytest.param(lambda: _line("IDEG NL1 NL2", "    2    2"),
                 "The record of IDEG, NL1, NL2 needs 3 integer(s)", id="ideg-record-short"),
    pytest.param(lambda: _line("IDEG NL1 NL2", "    2    2   IDEG NL1, NL2 missing"),
                 "The record of IDEG, NL1, NL2 needs 3 integer(s)",
                 id="ideg-record-short-comment"),
    pytest.param(lambda: _line("NPUN (TL", ""),
                 "The record of NPUN needs 1 integer(s)", id="npun-record-short"),
    pytest.param(lambda: _line("NPUN (TL", "     NPUN missing"),
                 "The record of NPUN needs 1 integer(s)", id="npun-record-short-comment"),
    pytest.param(lambda: _line("NPSI (TL", ""),
                 "The record of NPSI needs 1 integer(s)", id="npsi-record-short"),
    pytest.param(lambda: _line("NPSI (TL", "     NPSI missing"),
                 "The record of NPSI needs 1 integer(s)", id="npsi-record-short-comment"),
    pytest.param(lambda: _fin("PSFORMAT", 3),
                 "Phaseshift format incorrectly assigned", id="psformat"),
    pytest.param(lambda: _record("IDEG NL1 NL2", 1),
                 "IDEG = 1 is not 2, 3, 4 or 6", id="ideg-one"),
    pytest.param(lambda: _record("IDEG NL1 NL2", 5),
                 "IDEG = 5 is not 2, 3, 4 or 6", id="ideg-five"),
    pytest.param(lambda: _record("IDEG NL1 NL2", 0, column=1),
                 "NL1 = 0 is less than 1", id="nl1-zero"),
    pytest.param(lambda: _record("IDEG NL1 NL2", 0, column=2),
                 "NL2 = 0 is less than 1", id="nl2-zero"),
    # p(2x1): the area ratio is 2
    pytest.param(lambda: _record("IDEG NL1 NL2", 2, column=2),
                 "NL1*NL2 = 4 differs from the superlattice/substrate area ratio 2",
                 id="nl-above-area-ratio"),
    pytest.param(lambda: _record("IDEG NL1 NL2", 1, column=1),
                 "NL1*NL2 = 1 differs from the superlattice/substrate area ratio 2",
                 id="nl-below-area-ratio"),
    pytest.param(lambda: _record("IDEG NL1 NL2", 0, offset=1),
                 "Size of beam set 1 = 0 is less than 1", id="beam-set-zero"),
    pytest.param(lambda: _record("NPUN (TL", 0),
                 "NPUN = 0 is less than 1", id="npun-zero"),
    pytest.param(lambda: _record("NPUN (TL", 0, offset=1),
                 "NPU entry 1 = 0 is outside the beam list", id="npu-zero"),
    pytest.param(lambda: _record("NPUN (TL", 86, column=1, offset=1),
                 "NPU entry 2 = 86 is outside the beam list of 85 beams",
                 id="npu-above-beam-list"),
    pytest.param(lambda: _fin("LMAX", 1),
                 "LMAX = 1 is outside 2 to 18", id="lmax-one"),
    pytest.param(lambda: _fin("LMAX", 19),
                 "LMAX = 19 is outside 2 to 18", id="lmax-nineteen"),
    pytest.param(lambda: _record("NPSI (TL", 1),
                 "NPSI = 1 is less than 2", id="npsi-one"),
    # the record of NEL (and of the coefficients) follows NPSI in both formats
    pytest.param(lambda: _fin("NPSI (TL", 0, offset=1),
                 "NEL = 0 is less than 1", id="nel-zero-psformat1"),
    pytest.param(lambda: _fin("NPSI (TL", 0, offset=1, run=RUN_PS2),
                 "NEL = 0 is less than 1", id="nel-zero-psformat2"),
    pytest.param(lambda: _em(-99.0),
                 "EM = -99.00 is negative", id="em-negative"),
    pytest.param(lambda: _fin("NSITE:", 0),
                 "NSITE = 0 is less than 1", id="nsite-zero"),
    pytest.param(lambda: _fin("NLTYPE:", 0),
                 "NLTYPE = 0 is less than 1", id="nltype-zero"),
    pytest.param(lambda: _fin("NSTACK:", 0),
                 "NSTACK = 0 is less than 1", id="nstack-zero"),
    # the run stacks 6 layers, so the top one is left over
    pytest.param(lambda: _fin("NSTACK:", 5),
                 "NSTACK = 5: records follow the last of the stacked layers",
                 id="nstack-one-too-small"),
    pytest.param(lambda: _fin("LAY = 1: layer type no. 2", 0),
                 "Lattice code LAY of layer type 2 = 0 is not 1 or 2",
                 id="layer-code-zero"),
    pytest.param(lambda: _fin("LAY = 2: layer type no. 7", 3),
                 "Lattice code LAY of layer type 7 = 3 is not 1 or 2",
                 id="layer-code-three"),
    # p(2x1): NL1 = 2, NL2 = 1; exchanged, both sublattices are the origin
    pytest.param(lambda: _line("IDEG NL1 NL2", "    2    1    2"),
                 "NL1 = 1, NL2 = 2 give the same sublattice twice",
                 id="nl-exchanged"),
    # p(2x1): vectors at 90 degrees of unequal length
    pytest.param(lambda: _record("IDEG NL1 NL2", 4),
                 "IDEG = 4 needs superlattice vectors of equal length enclosing 90",
                 id="ideg-four-unequal-lengths"),
    # equal lengths at 120 degrees
    pytest.param(lambda: _record("IDEG NL1 NL2", 6, run=RUN_CU),
                 "IDEG = 6 needs superlattice vectors of equal length enclosing 60",
                 id="ideg-six-wrong-angle"),
    # equal lengths at 90 degrees
    pytest.param(lambda: _record("IDEG NL1 NL2", 3, run=RUN_AG),
                 "IDEG = 3 needs superlattice vectors of equal length enclosing 120",
                 id="ideg-three-wrong-angle"),
    # the one check that is not in the reader: it fires in the energy loop
    pytest.param(lambda: _line("EI,EF,DE", "     0.10     0.11     1.00   EI,EF,DE"),
                 "TOO LOW ENERGY FOR AVAILABLE PHASE SHIFTS", id="energy-below-phase-shifts"),
    ]


@pytest.mark.tier1
@pytest.mark.parametrize("fin,message", REJECTED)
def test_refcalc_rejects_invalid_input(fin, message, tl_root, build_flags, tmp_path):
    """refcalc stops with a non-zero exit code and the check's message on stderr.

    Failing means an invalid input is no longer rejected, or is rejected
    with another message or on another channel."""
    _assert_rejected(fin(), message, tl_root, build_flags, tmp_path)


@pytest.mark.tier1
@pytest.mark.parametrize("flags", [RELEASE, DEBUG], ids=lambda f: f.name)
def test_refcalc_rejects_ideg_that_fits_no_sublattice(flags, tl_root, tmp_path):
    """IDEG = 4 with a square superlattice on a rectangular substrate is rejected.

    The input of Ir(100)-O with the substrate (a, 0), (0, 2a) and the
    superlattice (2a, 0), (0, 2a): the superlattice passes the check of the
    reader, but the 90-degree rotation maps the second sublattice onto none,
    where the legacy code indexed past FLMS in FMAT (a trap in debug builds,
    changed output in release builds). Both builds are run because only the
    debug build of the legacy code stops at all. Failing means the check of
    SLIND is gone, or reports on another channel."""
    fin = _record("IDEG NL1 NL2", 4)
    for old, new in (("   0.0000   2.7116            ARA2",
                      "   0.0000   5.4232            ARA2"),
                     ("   0.0000   2.7116            ARB2",
                      "   0.0000   5.4232            ARB2")):
        assert old in fin, old
        fin = fin.replace(old, new)
    _assert_rejected(fin, "IDEG = 4 does not fit", tl_root, flags, tmp_path)


def _assert_rejected(fin, message, tl_root, build_flags, tmp_path):
    """Run refcalc on the input text fin.

    Assert a non-zero exit code and, as first text on stderr, the message,
    which must not be on stdout."""
    exe = build_program(tl_root, CASE.program, RUN.param, build_flags)
    (tmp_path / "FIN").write_text(fin)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    res = run_program(exe, run_dir, tmp_path / "FIN", timeout=RUN_TIMEOUT_S)
    assert res.returncode != 0, f"exit code 0; stderr:\n{res.stderr}"
    assert message in res.stderr, res.stderr
    first_line = res.stderr.splitlines()[0]
    assert first_line.startswith("ref-calc: ") and message in first_line, res.stderr
    assert message not in res.stdout


# The values of a record written in another style than five-column fields
RECORD_STYLES = {
    # three-column fields, as the neighbouring LMAX, PSFORMAT and IFORM
    # records (`  4  1  1`)
    "columns": lambda values: "".join(f"{v:3d}" for v in values) + "   ",
    # left-aligned, separated by one blank (`4 1 1 `)
    "left": lambda values: " ".join(str(v) for v in values) + " ",
    # separated by commas (`4,1,1 `)
    "comma": lambda values: ",".join(str(v) for v in values) + " ",
    }


def _reformatted(fin, marker, new_values, style, comment):
    """FIN text with the numbers of the record commented marker rewritten.

    The values are written in style (a key of RECORD_STYLES) and followed
    by comment."""
    lines = fin.splitlines(keepends=True)
    (i,) = [i for i, line in enumerate(lines) if marker in line]
    lines[i] = RECORD_STYLES[style](new_values) + f"{comment}\n"
    return "".join(lines)


@pytest.mark.tier1
@pytest.mark.parametrize("style", RECORD_STYLES)
@pytest.mark.parametrize("comment", ("", "IDEG NL1 NL2, with / a slash"))
def test_refcalc_reads_new_records_list_directed(style, comment, tl_root, build_flags,
                                                 tmp_path):
    """The IDEG/NL1/NL2, NPUN and NPSI records are read for any field width.

    The records written in narrow fields, left-aligned or separated by
    commas, with or without text with separators after them, give the same
    run as the records in five-column fields. Failing means a record is
    read with a fixed format again."""
    param = read_param(RUN.param)
    base = _converted()
    fin = base
    for marker, names in (("IDEG NL1 NL2", ("MIDEG", "MNL1", "MNL2")),
                          ("NPUN (TL", ("MNPUN",)),
                          ("NPSI (TL", ("MNPSI",))):
        fin = _reformatted(fin, marker, [param[n] for n in names], style, comment)
    assert fin != base
    exe = build_program(tl_root, CASE.program, RUN.param, build_flags)
    results = []
    for name, text in (("fixed", base), ("free", fin)):
        run_dir = tmp_path / name
        run_dir.mkdir()
        (run_dir / "FIN").write_text(text)
        results.append(run_program(exe, run_dir, run_dir / "FIN", timeout=RUN_TIMEOUT_S))
    fixed, free = results
    assert fixed.returncode == 0, fixed.stderr
    assert free.returncode == 0, free.stderr
    assert free.stdout == fixed.stdout


@pytest.mark.tier1
def test_refcalc_accepts_any_comment_after_the_layers(tl_root, build_flags,
                                                      tmp_path):
    """The lines after the last stacked layer are comments, if there are any.

    A FIN that ends with the last layer and one with blank and other text
    lines there give the same run as the FIN with its closing comment.
    Failing means the check for layer records after the NSTACK-th one
    rejects a valid input."""
    base = _converted()
    layers, closing = base.split("--- end geometrical input")
    layers = layers[:layers.rindex("\n---") + 1]
    assert closing and layers.endswith("sublayer 3\n"), layers[-200:]
    exe = build_program(tl_root, CASE.program, RUN.param, build_flags)
    results = []
    for name, text in (("closed", base), ("bare", layers),
                       ("trailing", layers + "\n   \nend of input\n\n")):
        run_dir = tmp_path / name
        run_dir.mkdir()
        (run_dir / "FIN").write_text(text)
        results.append(run_program(exe, run_dir, run_dir / "FIN", timeout=RUN_TIMEOUT_S))
    for res in results:
        assert res.returncode == 0, res.stderr
        assert res.stdout == results[0].stdout


@pytest.mark.tier1
def test_refcalc_does_not_check_bravais_subplane_position(tl_root, build_flags, tmp_path):
    """A Bravais layer with a subplane position other than (0,0,0) is not rejected.

    The legacy check for it tests the subplane counter after its loop, where
    it is at least 2, so it never fires; the port keeps the dead check (the
    behaviour is preserved, not fixed). Failing means the check became
    effective."""
    fin = _converted().replace("3   0.0000   0.0000   0.0000  Atom N=14",
                               "3   0.0000   0.0000   0.1000  Atom N=14")
    assert fin != _converted()
    (tmp_path / "FIN").write_text(fin)
    exe = build_program(tl_root, CASE.program, RUN.param, build_flags)
    res = run_program(exe, tmp_path, tmp_path / "FIN", timeout=RUN_TIMEOUT_S)
    assert res.returncode == 0, res.stderr
    assert "Bravais layer" not in res.stderr
