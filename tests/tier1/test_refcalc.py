"""Tier 1: refcalc outputs compared with the baseline (tests/cases/refcalc).

The T_* files of runs with tensor output for only some layers are also
compared with those of the all-tensor run on the same input (tensors_as).
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-13'
__license__ = 'GPLv3+'

import json

import pytest

from harness.build import uses_makefile
from harness.cases import (compare_outputs, execute_run, expected_outputs,
                           file_set_failure, format_failures, iter_runs)

from .conftest import case_run_params

PARAMS = case_run_params("refcalc")
RUNS = {f"{case.name}/{run.name}": (case, run) for case, run in iter_runs(("refcalc",))}
# (case, run, reference case, reference run) of the runs with partial tensor output
PARTIAL_PARAMS = [pytest.param(*p.values, *RUNS[p.values[0].tensors_as], id=p.id, marks=p.marks)
                  for p in PARAMS if p.values[0].tensors_as]


@pytest.mark.tier1
@pytest.mark.parametrize("case,run", PARAMS)
def test_refcalc_outputs_match_baseline(case, run, run_case):
    """Every expected output of a refcalc run matches the candidate output within tolerances.

    Failing means the numerical results (or their print format) changed."""
    workdir = run_case(case, run)
    failures = format_failures(compare_outputs(workdir, expected_outputs(case, run)))
    assert not failures, "\n".join(failures)


@pytest.mark.tier1
@pytest.mark.parametrize("case,run", PARAMS)
def test_refcalc_output_file_set_matches_baseline(case, run, run_case):
    """A refcalc run produces exactly the expected set of output files.

    Failing means a file went missing or a new one appeared."""
    workdir = run_case(case, run)
    names = [p.name for p in expected_outputs(case, run)]
    problem = file_set_failure(workdir, run.outputs, names)
    assert not problem, problem


@pytest.mark.tier1
@pytest.mark.parametrize("case,run,ref_case,ref_run", PARTIAL_PARAMS)
def test_partial_tensors_equal_all_tensor_run(case, run, ref_case, ref_run, run_case):
    """The T_* files of a partial tensor run are byte-identical to those of the all-tensor run.

    The two inputs differ only in the layers for which tensor output is
    requested. Failing means the requested layers changed the tensors of a
    layer, e.g. because the wave field is not propagated through layers
    without tensor output."""
    workdir = run_case(case, run)
    ref_dir = run_case(ref_case, ref_run)
    names = sorted(p.name for p in workdir.glob("T_*"))
    assert names, "no T_* files written"
    missing = [n for n in names if not (ref_dir / n).is_file()]
    assert not missing, f"not written by {ref_case.name}/{ref_run.name}: {missing}"
    differ = [n for n in names if (workdir / n).read_bytes() != (ref_dir / n).read_bytes()]
    assert not differ, f"differ from {ref_case.name}/{ref_run.name}: {differ}"


@pytest.mark.tier1
def test_partial_tensor_runs_exist():
    """Some refcalc case names an all-tensor run (tensors_as).

    Without one, the parametrisation above is empty and pytest would only
    skip test_partial_tensors_equal_all_tensor_run."""
    assert PARTIAL_PARAMS, "no refcalc case sets tensors_as"


@pytest.mark.tier1
def test_one_executable_runs_two_lmax(tl_root, build_flags, tmp_path):
    """One build of ref-calc runs an LMAX 5 and an LMAX 8 case, each matching its baseline.

    The harness builds with the run's PARAM only while the sources include it,
    so failing with two executables means a size is compiled in again."""
    if not uses_makefile(tl_root):
        pytest.skip("a legacy tree compiles PARAM into ref-calc: one build per size")
    executables = set()
    for name in ("cu111/E050_L05", "ag100/E141_L08"):
        case, run = RUNS[name]
        workdir = tmp_path / name.replace("/", "-")
        execute_run(case, run, tl_root, build_flags, workdir)
        failures = format_failures(compare_outputs(workdir, expected_outputs(case, run)))
        assert not failures, f"{name}: " + "\n".join(failures)
        executables.add(json.loads((workdir / ".runinfo.json").read_text())["exe"])
    assert len(executables) == 1, f"built more than once: {sorted(executables)}"
