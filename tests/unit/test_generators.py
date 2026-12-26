"""Baseline-tree and coverage guards of the generators (tests/generate),
the hand-made cases' identity with their source cases, the generated
benchmark inputs, the Fortran formats the rfactor input generator writes,
and the flag-set check and hex encoding of the routine-check generators.

The viperleed generators are imported with a stub fortranformat module
and a dummy viperleed_examples location, so these tests run in tl-tests.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-13'
__license__ = 'GPLv3+'

import importlib
import shutil
import sys
import types
from pathlib import Path

import pytest

from generate import (baseline_tree, make_expected, make_hand_cases, rfactor_inputs,
                      routine_values)
from generate.baseline_tree import GeneratorError, check_baseline_tree
from harness.cases import CASES_DIR, load_cases_from
from harness.routine_blocks import summarize
from unit.gitrepo import git


@pytest.fixture
def repo(tmp_path):
    """A git tree with a committed TensErLEED/; never the real baseline commit."""
    tree = tmp_path / "tl"
    (tree / "TensErLEED").mkdir(parents=True)
    (tree / "TensErLEED" / "a.f").write_text("      END\n")
    git(tree, "init", "-q")
    git(tree, "add", ".")
    git(tree, "commit", "-qm", "init")
    return tree


@pytest.fixture
def at_baseline(repo, mocker):
    """Return the repo with BASELINE_COMMIT patched to its HEAD."""
    mocker.patch.object(baseline_tree, "BASELINE_COMMIT", git(repo, "rev-parse", "HEAD"))
    return repo


def _dirty(tree):
    (tree / "TensErLEED" / "a.f").write_text("      STOP\n      END\n")


def _generator(name, monkeypatch, mocker, tmp_path):
    mocker.patch.dict(sys.modules, {"fortranformat": types.ModuleType("fortranformat")})
    monkeypatch.setenv("TL_TEST_VIPERLEED_EXAMPLES", str(tmp_path))
    monkeypatch.setenv("TL_TEST_BASELINE", str(tmp_path))
    return importlib.import_module(f"generate.{name}")


# ------------------------------------------------------------ the checker ---

def test_wrong_commit_refused(repo):
    """A tree not at the baseline commit is refused."""
    with pytest.raises(GeneratorError, match="not the baseline"):
        check_baseline_tree(repo)


def test_dirty_tree_refused(at_baseline):
    """A modified tracked file is refused."""
    _dirty(at_baseline)
    with pytest.raises(GeneratorError, match="local changes"):
        check_baseline_tree(at_baseline)


def test_dirty_tree_refused_with_other_commit_allowed(repo):
    """Local changes are refused even when another commit is allowed."""
    _dirty(repo)
    with pytest.raises(GeneratorError, match="local changes"):
        check_baseline_tree(repo, allow_other_commit=True)


def test_untracked_file_refused(at_baseline):
    """An untracked file under TensErLEED/ is refused."""
    (at_baseline / "TensErLEED" / "b.f").write_text("      END\n")
    with pytest.raises(GeneratorError, match="local changes"):
        check_baseline_tree(at_baseline)


def test_ignored_file_refused(at_baseline):
    """A git-ignored file under TensErLEED/ is refused."""
    (at_baseline / ".git" / "info" / "exclude").write_text("*.f90\n")
    (at_baseline / "TensErLEED" / "b.f90").write_text("end\n")
    with pytest.raises(GeneratorError, match="local changes"):
        check_baseline_tree(at_baseline)


def test_ignored_subdirectory_of_baseline_refused(at_baseline):
    """An ignored copy of TensErLEED/ inside a checkout at the baseline
    must not pass as that checkout.
    """
    sub = at_baseline / "foo"
    (sub / "TensErLEED").mkdir(parents=True)
    (sub / ".gitignore").write_text("*\n")
    (sub / "TensErLEED" / "a.f").write_text("      STOP\n      END\n")
    with pytest.raises(GeneratorError, match="not the top level"):
        check_baseline_tree(sub)


def test_tree_outside_git_rejected(tmp_path):
    """A tree that is not in a git checkout gives a GeneratorError, not a git traceback."""
    (tmp_path / "TensErLEED").mkdir()
    with pytest.raises(GeneratorError, match="is not a git checkout"):
        check_baseline_tree(tmp_path)


def test_clean_baseline_accepted(at_baseline):
    """A clean tree at the baseline commit is accepted and its commit returned."""
    assert check_baseline_tree(at_baseline) == git(at_baseline, "rev-parse", "HEAD")


def test_expected_outputs_come_from_the_pinned_baseline():
    """cases/BASELINE.txt names the commit the generators are pinned to."""
    info = (Path(__file__).parents[1] / "cases" / "BASELINE.txt").read_text()
    (commit,) = [l.split(":", 1)[1].strip() for l in info.splitlines()
                 if l.startswith("commit:")]
    assert commit.startswith(baseline_tree.BASELINE_COMMIT), (commit, baseline_tree.BASELINE_COMMIT)


# -------------------------------------------------------------- generators ---

def test_make_expected_refuses_dirty_tree(repo, mocker):
    """make_expected stops on a dirty tree before generating or writing anything."""
    generate = mocker.patch.object(make_expected, "generate")
    write_info = mocker.patch.object(make_expected, "write_baseline_info")
    _dirty(repo)
    with pytest.raises(SystemExit, match="local changes"):
        make_expected.main(["--tl-root", str(repo), "--allow-non-baseline"])
    generate.assert_not_called()
    write_info.assert_not_called()


def test_baseline_info_has_no_absolute_path(tmp_path, mocker):
    """BASELINE.txt records no absolute path of the machine."""
    mocker.patch.object(make_expected, "CASES_DIR", tmp_path)
    make_expected.write_baseline_info("3419e83abc", False)
    text = (tmp_path / "BASELINE.txt").read_text()
    assert "tree: --tl-root" in text and str(Path.home()) not in text


def test_failing_coverage_writes_no_case(tmp_path, monkeypatch, mocker):
    """A system that fails its coverage checks produces no case."""
    gen = _generator("make_refcalc_cases", monkeypatch, mocker, tmp_path)

    def prepare(sysdef, calc):
        """Write the files a viperleed run would leave in the calculation directory."""
        work = calc / "work"
        work.mkdir(parents=True)
        (work / "refcalc-FIN").write_text("fin\n")
        (work / "refcalc-PARAM").write_text("### PARAM file for LMAX = 5 ###\nparam\n")
        (work / "refcalc-x.log").write_text("".join(
            f"### STARTING LOG FOR refcalc-part_{e:.2f}eV ###\nLMAX = 5\n"
            for e in (50, 52, 54, 56)))

    mocker.patch.object(gen, "prepare_calc_dir", side_effect=prepare)
    mocker.patch.object(gen, "run_viperleed")
    mocker.patch.object(gen, "set_run")
    mocker.patch.object(gen, "check_coverage",
                        side_effect=lambda fin, checks: {c: False for c in checks})
    mocker.patch.object(gen, "_viperleed_exe", return_value="viperleed")
    mocker.patch.object(gen.tier2, "viperleed_version", return_value="0")
    write_case = mocker.patch.object(gen, "write_case")
    sysdef = types.SimpleNamespace(name="x", must_cover=["nsub_gt_1"],
                                   parameters={"THEO_ENERGIES": "50 56 2"})
    results, names, _ = gen.generate(sysdef, tmp_path / "work", tmp_path)
    assert results == {"nsub_gt_1": False} and not names
    write_case.assert_not_called()


@pytest.mark.parametrize("module, args, work", [
    ("make_tier2_expected", ["--calibrate"], "calibrate"),
    ("make_rfactor_cases", ["--verify-only"], "verify"),
])
def test_check_only_modes_refuse_wrong_commit(module, args, work, repo, tmp_path,
                                              monkeypatch, mocker):
    """The check-only generator modes refuse a tree at the wrong commit before any work."""
    gen = _generator(module, monkeypatch, mocker, tmp_path)
    mocker.patch.object(sys.modules["generate.make_refcalc_cases"], "location",
                        return_value=repo)
    action = mocker.patch.object(gen, work)
    with pytest.raises(GeneratorError, match="not the baseline"):
        gen.main([*args, "--workroot", str(tmp_path)])
    action.assert_not_called()


def test_poisoned_runs_of_generated_cases_match_their_systems(monkeypatch, mocker, tmp_path):
    """Every system of make_refcalc_cases has a committed case, which marks the
    runs its SystemDef names."""
    systems = _generator("systems", monkeypatch, mocker, tmp_path).SYSTEMS
    committed = {case.name: {run.name for run in case.runs if run.poison_heap}
                 for case in load_cases_from(CASES_DIR, "refcalc") if case.name in systems}
    assert committed
    assert committed == {name: set(system.poisoned_runs) for name, system in systems.items()}


def test_hand_cases_match_their_derivation():
    """The committed hand-made cases are what make_hand_cases derives from their sources."""
    assert make_hand_cases.main(["--check"]) == 0


# Hand-made cases whose expected files equal those of their source case apart
# from the title line (README, 'Test systems'): (case, source, runs, files;
# None = every expected file of the run).
REFCALC_CASES = CASES_DIR / "refcalc"
SAME_AS_SOURCE = [
    ("ir100_2x1_o_unsorted", "ir100_2x1_o", ["E118_L07", "E110-122_L07"], None),
    ("ag100_psformat2", "ag100", ["E045_L06", "E141_L08"], ["fd.out"]),
]


def _differ_beyond_title(case_dir, source_dir, runs, files):
    """Expected files of `runs` (but stdout.exact) that differ between two cases apart from line 1."""
    def body(path):
        """Text of a file after its title line, None if the file is missing."""
        return path.read_text().split("\n", 1)[1] if path.is_file() else None
    differ = []
    for run in runs:
        ours, theirs = case_dir / "expected" / run, source_dir / "expected" / run
        # the standard output echoes the input, which differs between the cases
        names = files or sorted(({p.name for p in ours.iterdir()}
                                 | {p.name for p in theirs.iterdir()}) - {"stdout.exact"})
        differ += [f"{run}/{name}" for name in names
                   if body(ours / name) is None or body(ours / name) != body(theirs / name)]
    return differ


@pytest.mark.parametrize("case, source, runs, files", SAME_AS_SOURCE,
                         ids=[c for c, *_ in SAME_AS_SOURCE])
def test_hand_case_outputs_equal_source(case, source, runs, files):
    """A hand-made case has the expected files of its source case apart from the title."""
    assert _differ_beyond_title(REFCALC_CASES / case, REFCALC_CASES / source, runs, files) == []


def test_changed_expected_line_breaks_identity(tmp_path):
    """The identity check notices a change in a single expected line."""
    case, source, runs, files = SAME_AS_SOURCE[0]
    for name in (case, source):
        shutil.copytree(REFCALC_CASES / name / "expected", tmp_path / name / "expected")
    fd = tmp_path / source / "expected" / runs[0] / "fd.out"
    lines = fd.read_text().split("\n")
    lines[2] += " "
    fd.write_text("\n".join(lines))
    assert _differ_beyond_title(tmp_path / case, tmp_path / source, runs, files) == [
        f"{runs[0]}/fd.out"]


# ------------------------------------------------ generated benchmark inputs ---

def _files(case_dir):
    """{relative path: bytes} of every file in case_dir."""
    return {p.relative_to(case_dir): p.read_bytes() for p in case_dir.rglob("*") if p.is_file()}


def test_benchmark_case_toml_is_the_generated_one(tmp_path):
    """The committed case.toml of the generated benchmark case is the one its generator writes."""
    case_dir = rfactor_inputs.build_benchmark_case(tmp_path)
    committed = rfactor_inputs.BENCHMARK_DIR / case_dir.name / "case.toml"
    assert (case_dir / "case.toml").read_bytes() == committed.read_bytes()


def test_benchmark_inputs_are_not_committed():
    """The generated benchmark case has only its case.toml in the cases directory."""
    case_dir = rfactor_inputs.BENCHMARK_DIR / "bench_ag100_rfactor"
    assert sorted(p.name for p in case_dir.iterdir()) == ["case.toml"]


def test_benchmark_inputs_are_deterministic(tmp_path):
    """Two generations of the benchmark case are byte-identical."""
    first = rfactor_inputs.build_benchmark_case(tmp_path / "a")
    second = rfactor_inputs.build_benchmark_case(tmp_path / "b")
    assert _files(first) == _files(second)


def test_generated_benchmark_case_loads_with_its_inputs(tmp_path):
    """The generated case loads like a committed one, and every input of its runs exists."""
    rfactor_inputs.build_benchmark_case(tmp_path / "benchmark")
    (case,) = load_cases_from(tmp_path, "benchmark")
    inputs = [p for run in case.runs for p in (run.stdin, run.param, *run.files.values())]
    assert case.runs and all(p.is_file() for p in inputs)


# Expected strings written by gfortran 15.2: WRITE (E14.5) for format_e,
# WRITE '(400(25I4,/))' for format_int_line (the format that reads them back).
@pytest.mark.parametrize("value, expected", [
    (0.0, "   0.00000E+00"),
    (9.99996, "   0.10000E+02"),       # rounding carries into the exponent
    (99999.5, "   0.10000E+06"),       # carry from an exact binary tie
    (1.03125, "   0.10312E+01"),       # exact binary tie rounds to even
    (-1.234567, "  -0.12346E+01"),
    (-9.999996e-3, "  -0.10000E-01"),   # negative with carry
    (1.5e-7, "   0.15000E-06"),
    (123456.7, "   0.12346E+06"),
    ])
def test_format_e_matches_fortran(value, expected):
    """format_e(v, 14, 5) writes what gfortran writes with E14.5."""
    assert rfactor_inputs.format_e(value, 14, 5) == expected


@pytest.mark.parametrize("values, expected", [
    ([1, -12, 345], "   1 -12 345\n"),
    (list(range(1, 26)), "".join(f"{i:4d}" for i in range(1, 26)) + "\n\n"),
    ([37*i - 400 for i in range(1, 27)],
     "-363-326-289-252-215-178-141-104 -67 -30   7  44  81 118 155 192 229 266 303"
     " 340 377 414 451 488 525\n 562\n"),
    ])
def test_format_int_line_matches_fortran(values, expected):
    """format_int_line writes 25I4 records as gfortran does, with the blank
    record after a multiple of 25 values."""
    assert rfactor_inputs.format_int_line(values) == expected


def _fake_driver(results_by_flags):
    """build and run callables whose results depend only on the flags."""
    return (lambda workdir, flags: flags,
            lambda exe, stdin: results_by_flags[exe])


def test_routine_values_flag_sets_agreeing_accepted(tmp_path):
    summary = {"CAA": {"n": 1}}
    build, run = _fake_driver({flags: dict(summary) for flags in routine_values.FLAG_SETS})
    rows = routine_values.results_per_flag_set(build, run, [("c", "what", ["X"])],
                                               tmp_path)
    assert rows == [("c", "what", ["X"], summary)]


def test_routine_values_extra_array_in_one_flag_set_refused(tmp_path):
    first, *others = routine_values.FLAG_SETS
    results = {first: {"CAA": {"n": 1}}}
    results.update({flags: {"CAA": {"n": 1}, "EXTRA": {"n": 1}} for flags in others})
    build, run = _fake_driver(results)
    with pytest.raises(GeneratorError, match="differ"):
        routine_values.results_per_flag_set(build, run, [("c", "what", ["X"])], tmp_path)


def test_routine_values_cases_may_depend_on_the_driver(tmp_path):
    build, run = _fake_driver({flags: {"A": 1} for flags in routine_values.FLAG_SETS})
    rows = routine_values.results_per_flag_set(
        build, run, lambda run_, exe: [("c", "what", [exe])], tmp_path)
    assert rows == [("c", "what", [routine_values.FLAG_SETS[0]], {"A": 1})]


def test_routine_values_live_wildcard_lists_every_array():
    entry = routine_values._case_entry("c", "what", ["X"], {"A": 1, "B": 2}, ("*",))
    assert entry["expected"] == {}
    assert entry["live"] == ["A", "B"]


def test_summarize_collects_lines_outside_blocks_as_text():
    stdout = " X =     0.1000E+01\nRA r4 2\n3f80000000000000\n   2  ITER IN SUBREF\n"
    summary = summarize(stdout)
    assert list(summary) == ["RA", "STDOUT"]
    assert summary["STDOUT"]["n"] == 2
    assert summary["STDOUT"]["head"] == [" X =     0.1000E+01", "   2  ITER IN SUBREF"]


def test_summarize_without_text_lines_has_no_text_entry():
    assert list(summarize("RA r4 1\n3f800000\n")) == ["RA"]


@pytest.mark.parametrize("value, expected", [
    (1.0, "3f800000"),
    (-2.5, "c0200000"),
    (0.1, "3dcccccd"),
])
def test_routine_values_hex32_is_big_endian_bits(value, expected):
    assert routine_values.hex32(value) == expected
