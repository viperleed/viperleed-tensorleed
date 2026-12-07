"""Large-system benchmark (opt-in): pytest tests -m benchmark --tl-root=<candidate>

Cases: tests/cases/benchmark/ (inputs only). Cases in GENERATED have no
committed inputs/: their inputs are generated once per session into the
pytest basetemp, and the case is loaded from there. For each run, the candidate
(--tl-root) and the baseline (--baseline-tl-root) are compared
- A/B in user CPU time (minimum per side, ABBA order; a regression if the
  candidate minimum exceeds a reproduced baseline minimum by more than the
  threshold, else inconclusive if a side's minimum is not reproduced) and peak RSS (perf thresholds,
  [perf].benchmark_repetitions samples per side), and
- in their outputs (candidate vs a fresh baseline run, tier-1 tolerances).
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-13'
__license__ = 'GPLv3+'

import pytest

from generate.rfactor_inputs import build_benchmark_case
from harness import perf
from harness.build import RELEASE
from harness.cases import (CASES_DIR, compare_outputs, execute_run, file_set_failure,
                           format_failures, load_cases_from, load_tolerances)

# case name -> generator(cases_dir) writing the case with its inputs into cases_dir/<name>
GENERATED = {"bench_ag100_rfactor": build_benchmark_case}

PARAMS = [pytest.param(c, r, id=f"{c.name}/{r.name}")
          for c in load_cases_from(CASES_DIR, "benchmark") for r in c.runs]


@pytest.fixture(scope="session")
def with_inputs(tmp_path_factory):
    """(case, run) -> the same with readable inputs: committed, or generated
    (GENERATED) once per session into the basetemp."""
    generated = {}

    def get(case, run):
        if case.name not in GENERATED:
            return case, run
        if case.name not in generated:
            root = tmp_path_factory.mktemp("generated")
            GENERATED[case.name](root / "benchmark")
            (generated[case.name],) = load_cases_from(root, "benchmark")
        case = generated[case.name]
        return case, next(r for r in case.runs if r.name == run.name)
    return get


@pytest.mark.benchmark
@pytest.mark.parametrize("case,run", PARAMS)
def test_benchmark_outputs_match_fresh_baseline(case, run, tl_root, baseline_tl_root, tmp_path,
                                                with_inputs):
    """Candidate outputs of a benchmark run match those of a fresh baseline run.

    Failing means numerical results or the set of output files changed on a large system."""
    case, run = with_inputs(case, run)
    base, cand = tmp_path / "base", tmp_path / "cand"
    execute_run(case, run, baseline_tl_root, RELEASE, base)
    execute_run(case, run, tl_root, RELEASE, cand)
    files = sorted({p.name for pat in run.outputs for p in base.glob(pat) if p.is_file()})
    assert files, "baseline produced no outputs"
    failures = format_failures(compare_outputs(cand, [base / name for name in files]))
    problem = file_set_failure(cand, run.outputs, files)
    if problem:
        failures.append(f"output files differ: {problem}")
    assert not failures, "\n".join(failures)


@pytest.mark.benchmark
@pytest.mark.parametrize("case,run", PARAMS)
def test_benchmark_performance(case, run, tl_root, baseline_tl_root, tmp_path, with_inputs):
    """Candidate CPU time and peak RSS of a benchmark run are within the baseline thresholds."""
    case, run = with_inputs(case, run)
    th = load_tolerances()["perf"]
    res = perf.compare_performance(case, run, tl_root, baseline_tl_root,
                                   th["benchmark_repetitions"], tmp_path, benchmark=True)
    cand_min, base_min = min(res.cand_cpu_samples), min(res.base_cpu_samples)
    print(f"\n{case.name}/{run.name}: minimum CPU {cand_min:.2f} s vs {base_min:.2f} s "
          f"(ratio {cand_min / base_min:.3f}); RSS {res.cand_rss_max} kB vs {res.base_rss_max} kB")
    print(f"CPU samples: candidate {res.cand_cpu_samples}, baseline {res.base_cpu_samples}")
    assert perf.rss_ok(res, th), f"RSS {res.cand_rss_max} vs {res.base_rss_max} kB"
    verdict = perf.benchmark_cpu_verdict(res, th)
    if verdict == perf.CPU_INCONCLUSIVE:
        pytest.skip("CPU inconclusive: the minimum of a side is not reproduced")
    assert verdict == perf.CPU_OK, f"CPU ratio of the minima {cand_min / base_min:.3f}"


@pytest.mark.tier1
@pytest.mark.parametrize("reps", [2, 4])
def test_benchmark_repetitions_from_config(reps, mocker):
    """compare_performance is called with the benchmark_repetitions of the configuration."""
    compare = mocker.patch.object(perf, "compare_performance",
                                  return_value=perf.PerfResult(1, 1, 1, 1, 1, 1, 1, (1, 1), (1, 1)))
    th = {**load_tolerances()["perf"], "benchmark_repetitions": reps}
    mocker.patch.dict(globals(), {"load_tolerances": lambda: {"perf": th}})
    case, run = PARAMS[0].values
    test_benchmark_performance(case, run, "cand", "base", "w", lambda c, r: (c, r))
    compare.assert_called_once_with(case, run, "cand", "base", reps, "w", benchmark=True)


def _decision(mocker, base, cand, rss=(1, 1), **perf_overrides):
    """Run test_benchmark_performance with compare_performance returning the given samples.

    rss is (candidate, baseline) peak RSS in kB; perf_overrides replace [perf] keys.
    """
    mocker.patch.object(perf, "compare_performance",
                        return_value=perf.PerfResult(1, 1, 1, 1, *rss, 1, tuple(cand), tuple(base)))
    if perf_overrides:
        th = {**load_tolerances()["perf"], **perf_overrides}
        mocker.patch.dict(globals(), {"load_tolerances": lambda: {"perf": th}})
    case, run = PARAMS[0].values
    test_benchmark_performance(case, run, "cand", "base", "w", lambda c, r: (c, r))


@pytest.mark.tier1
def test_benchmark_performance_skips_when_a_minimum_is_not_reproduced(mocker):
    """Samples whose minimum is not reproduced skip the test instead of passing or failing."""
    th = load_tolerances()["perf"]
    spread = [1.0, 1.0 * (1 + th["cpu_min_spread"]) * 1.5, 3.0, 3.0]
    with pytest.raises(pytest.skip.Exception):
        _decision(mocker, [1.0] * 4, spread)


@pytest.mark.tier1
def test_benchmark_performance_fails_on_a_slower_candidate(mocker):
    """A candidate minimum above the threshold on every sample fails the test, not skips it."""
    slower = 1 + 1.2 * load_tolerances()["perf"]["cpu_rel_threshold"]
    # pytest.skip.Exception is not an AssertionError: catch both, so a
    # regression turned into a skip fails here instead of skipping this test.
    with pytest.raises((AssertionError, pytest.skip.Exception)) as exc:
        _decision(mocker, [1.0] * 4, [slower] * 4)
    assert exc.type is AssertionError


@pytest.mark.tier1
def test_benchmark_performance_passes_on_equal_samples(mocker):
    """Equal reproduced minima pass the test."""
    _decision(mocker, [1.0] * 4, [1.0] * 4)


@pytest.mark.tier1
@pytest.mark.parametrize("factor, slower_by, fails", [(3, 2, False), (0.5, 0.75, True)],
                         ids=["wider_threshold_passes", "narrower_threshold_fails"])
def test_benchmark_performance_uses_the_configured_threshold(mocker, factor, slower_by, fails):
    """The decision follows a cpu_rel_threshold other than the default in both directions.

    The candidate is slower_by times the default threshold; the threshold is
    factor times the default, so a hard-coded default flips the outcome.
    """
    default = load_tolerances()["perf"]["cpu_rel_threshold"]
    cand = [1 + slower_by * default] * 4
    if not fails:
        _decision(mocker, [1.0] * 4, cand, cpu_rel_threshold=factor * default)
        return
    with pytest.raises((AssertionError, pytest.skip.Exception)) as exc:
        _decision(mocker, [1.0] * 4, cand, cpu_rel_threshold=factor * default)
    assert exc.type is AssertionError


@pytest.mark.tier1
def test_benchmark_performance_fails_on_rss_with_inconclusive_cpu(mocker):
    """An RSS regression fails the test even when the CPU verdict is inconclusive."""
    th = load_tolerances()["perf"]
    assert perf.benchmark_cpu_verdict(  # the samples below are inconclusive on their own
        perf.PerfResult(1, 1, 1, 1, 1, 1, 1, (1.0, 3.0, 3.0, 3.0), (1.0,) * 4),
        th) == perf.CPU_INCONCLUSIVE
    base_rss = 1000
    cand_rss = base_rss + 2 * perf.rss_allowed_increase_kb(base_rss, th)
    with pytest.raises((AssertionError, pytest.skip.Exception)) as exc:
        _decision(mocker, [1.0] * 4, [1.0, 3.0, 3.0, 3.0], rss=(cand_rss, base_rss))
    assert exc.type is AssertionError
    assert "RSS" in str(exc.value)
