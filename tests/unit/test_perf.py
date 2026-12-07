"""Tests of the A/B performance comparison of harness.perf on stub programs."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-13'
__license__ = 'GPLv3+'

from pathlib import Path

import pytest

from harness import cases, perf

PERF = cases.load_tolerances()["perf"]


def _stub(write_script, path, cpu_s, mb, log=None):
    return write_script(path, f"""
        import resource
        if {str(log)!r} != "None":
            with open({str(log)!r}, "a") as f:
                f.write({path.stem!r} + "\\n")
        b = bytearray({mb}*1024*1024); b[::4096] = b'x'*len(b[::4096])
        while resource.getrusage(resource.RUSAGE_SELF).ru_utime < {cpu_s}:
            pass
    """)


def test_compare_performance_detects_slower_and_bigger_candidate(
        tmp_path, stub_script, stub_build):
    """compare_performance flags a slower, larger candidate and orders the runs.

    Sizing runs of the baseline come first, then interleaved samples.
    """
    log = tmp_path / "order.log"
    base = _stub(stub_script, tmp_path / "base.py", 0.1, 10, log)
    cand = _stub(stub_script, tmp_path / "cand.py", 0.4, 60, log)

    def fake_build(tl_root, program, param, flags):
        """Return the candidate stub for the candidate tree, else the baseline stub."""
        return cand if Path(tl_root).name == "cand" else base
    stub_build(side_effect=fake_build)
    (tmp_path / "in").write_text("")
    case = cases.Case("c", tmp_path, "stub", [])
    run = cases.Run("r", tmp_path / "in", None, {}, [])
    res = perf.compare_performance(case, run, tmp_path / "cand", tmp_path / "base", reps=3,
                                   workroot=tmp_path / "w")
    assert res.cpu_ratio > 2.0
    assert res.cand_rss_max - res.base_rss_max > 25 * 1024
    assert res.base_cpu_median >= 0.1
    # sizing_runs baseline executions to size the samples, then interleaved
    assert log.read_text().split() == ["base"] * PERF["sizing_runs"] + ["base", "cand"] * 3


def test_rss_and_cpu_checks():
    """cpu_ok and rss_ok accept deviations below and reject those above the thresholds.

    For a large program the relative RSS threshold applies, for a small one the absolute floor.
    """
    th = PERF
    cpu = th["cpu_rel_threshold"]
    ok = perf.PerfResult(1 + cpu / 2, 1.0, 1 + cpu / 2, 1.0, 100_000, 100_000)
    assert perf.cpu_ok(ok, th) and perf.rss_ok(ok, th)
    slow = perf.PerfResult(1 + 2 * cpu, 1.0, 1 + 2 * cpu, 1.0, 100_000, 100_000)
    assert not perf.cpu_ok(slow, th)
    # large program: the relative threshold applies; small program: the absolute floor
    big = 100 * th["rss_abs_floor_kb"] / th["rss_rel_threshold"]
    small = th["rss_abs_floor_kb"] / th["rss_rel_threshold"] / 100
    for base, allowed in ((big, th["rss_rel_threshold"] * big), (small, th["rss_abs_floor_kb"])):
        assert perf.rss_allowed_increase_kb(base, th) == allowed
        assert perf.rss_ok(perf.PerfResult(1, 1, 1, 1, base + 0.9 * allowed, base), th)
        assert not perf.rss_ok(perf.PerfResult(1, 1, 1, 1, base + 1.1 * allowed, base), th)


def test_short_runs_are_repeated_until_a_sample_is_long_enough(
        tmp_path, stub_script, stub_build):
    """A run shorter than the sample length is repeated (inner > 1) to reach it."""
    stub_build(_stub(stub_script, tmp_path / "base.py", 0.02, 10))
    (tmp_path / "in").write_text("")
    case = cases.Case("c", tmp_path, "stub", [])
    run = cases.Run("r", tmp_path / "in", None, {}, [])
    res = perf.compare_performance(case, run, tmp_path / "a", tmp_path / "b", reps=2,
                                   workroot=tmp_path / "w", sample_cpu_s=0.2)
    assert res.inner >= 2
    # inner is sized from an estimate: samples reach about sample_cpu_s
    assert res.base_cpu_median >= 0.16 and res.cand_cpu_median >= 0.16


def _sized_inner(tmp_path, mocker, stub_script, stub_build, run_cpu_s, sample_cpu_s, **cfg):
    """inner chosen by compare_performance with [perf] keys overridden by cfg."""
    log = tmp_path / "order.log"
    stub_build(_stub(stub_script, tmp_path / "base.py", run_cpu_s, 1, log))
    mocker.patch.object(cases, "load_tolerances", return_value={"perf": {**PERF, **cfg}})
    (tmp_path / "in").write_text("")
    case = cases.Case("c", tmp_path, "stub", [])
    run = cases.Run("r", tmp_path / "in", None, {}, [])
    res = perf.compare_performance(case, run, tmp_path / "a", tmp_path / "b", reps=1,
                                   workroot=tmp_path / "w", sample_cpu_s=sample_cpu_s)
    return res.inner, len(log.read_text().split())


@pytest.mark.parametrize("sizing_runs", [1, 2])
def test_sizing_runs_from_config(tmp_path, mocker, stub_script, stub_build, sizing_runs):
    """The number of sizing runs comes from the configuration."""
    inner, n_exec = _sized_inner(tmp_path, mocker, stub_script, stub_build, 0.0, 0.0,
                                 sizing_runs=sizing_runs)
    assert (inner, n_exec) == (1, sizing_runs + 2)


@pytest.mark.parametrize("max_inner", [2, 3])
def test_max_inner_from_config(tmp_path, mocker, stub_script, stub_build, max_inner):
    """The upper limit of inner comes from the configuration."""
    inner, _ = _sized_inner(tmp_path, mocker, stub_script, stub_build, 0.0, 100.0, sizing_runs=1,
                            max_inner=max_inner)
    assert inner == max_inner


@pytest.mark.parametrize("floor,expected", [(0.5, 2), (0.25, 4)])
def test_min_sizing_cpu_s_from_config(tmp_path, mocker, stub_script, stub_build, floor, expected):
    """The floor of the sizing estimate comes from the configuration.

    A run far below the floor gives inner = ceil(sample_cpu_s / floor).
    """
    inner, _ = _sized_inner(tmp_path, mocker, stub_script, stub_build, 0.0, 1.0, sizing_runs=1,
                            min_sizing_cpu_s=floor)
    assert inner == expected


def _samples(base, cand):
    return perf.PerfResult(0, 1, 0, 0, 1, 1, 1, tuple(cand), tuple(base))


# Verdict cases are built from the loaded thresholds. cpu_rel_threshold and
# cpu_min_spread are equal in tolerances.toml, so each case also runs with a
# variant of the loaded values in which they differ (the same values scaled),
# to tell the two keys apart.
_THRESHOLD_VARIANTS = {
    "loaded": PERF,
    "wide_spread": {**PERF, "cpu_min_spread": 2 * PERF["cpu_min_spread"]},
    "narrow_spread": {**PERF, "cpu_min_spread": PERF["cpu_min_spread"] / 2},
}
_BASE_MIN = 25.0
_REPS = PERF["benchmark_repetitions"]


def _side(minimum, *others):
    """Eight samples (benchmark_repetitions): minimum, the given others, filled with the last."""
    rest = list(others) or [minimum]
    return [minimum, *rest, *[rest[-1]] * (_REPS - 1 - len(rest))]


def _verdict(base, cand, th):
    return perf.benchmark_cpu_verdict(_samples(base, cand), th)


@pytest.fixture(params=_THRESHOLD_VARIANTS.values(), ids=_THRESHOLD_VARIANTS.keys())
def th(request):
    """The loaded thresholds and variants of them with a different cpu_min_spread."""
    return request.param


def test_cpu_verdict_equal_samples_are_ok(th):
    """Identical, reproducible samples on both sides give OK."""
    assert _verdict(_side(_BASE_MIN), _side(_BASE_MIN), th) == perf.CPU_OK


def test_cpu_verdict_candidate_minimum_at_threshold_is_ok(th):
    """A candidate minimum exactly at (1 + cpu_rel_threshold) times the baseline minimum is OK."""
    limit = (1 + th["cpu_rel_threshold"]) * _BASE_MIN
    assert _verdict(_side(_BASE_MIN), _side(limit), th) == perf.CPU_OK


def test_cpu_verdict_candidate_minimum_above_threshold_is_regression(th):
    """A candidate minimum above (1 + cpu_rel_threshold) times the baseline minimum is a regression."""
    above = (1 + th["cpu_rel_threshold"]) * _BASE_MIN * 1.001
    assert _verdict(_side(_BASE_MIN), _side(above), th) == perf.CPU_REGRESSION


def test_cpu_verdict_uses_lowest_sample_of_each_side(th):
    """The side's value is its lowest sample: a slower second-lowest does not make a regression.

    The candidate's second-lowest sample is above the threshold but within the
    spread, so its minimum is reproduced and still counts as the value.
    """
    cand = _side(_BASE_MIN, _BASE_MIN * (1 + th["cpu_min_spread"]))
    assert _verdict(_side(_BASE_MIN), cand, th) == perf.CPU_OK


def test_cpu_verdict_whole_candidate_in_slow_mode_is_regression(th):
    """A candidate that is slower than the threshold on every sample is a regression.

    Here the slow mode of the machine (all samples) is the only thing seen of
    the candidate, and it exceeds the threshold over a fast baseline.
    """
    slow = (1 + th["cpu_rel_threshold"]) * _BASE_MIN * 1.05
    assert _verdict(_side(_BASE_MIN), _side(slow), th) == perf.CPU_REGRESSION


def test_cpu_verdict_whole_baseline_in_slow_mode_is_ok(th):
    """A baseline entirely in the slow mode, against a faster candidate, is OK."""
    slow = (1 + th["cpu_rel_threshold"]) * _BASE_MIN * 1.05
    assert _verdict(_side(slow), _side(_BASE_MIN), th) == perf.CPU_OK


def test_cpu_verdict_bimodal_samples_with_same_minimum_are_ok(th):
    """Both sides with fast samples and slow-mode samples, same fast minimum: OK."""
    slow = (1 + th["cpu_rel_threshold"]) * _BASE_MIN * 1.05
    base = _side(_BASE_MIN, _BASE_MIN * 1.001, slow)
    cand = _side(_BASE_MIN * 1.002, _BASE_MIN * 1.003, slow)
    assert _verdict(base, cand, th) == perf.CPU_OK


def test_cpu_verdict_spread_boundary_is_reproduced(th):
    """A second-lowest sample exactly cpu_min_spread above the minimum still reproduces it."""
    edge = _side(_BASE_MIN, _BASE_MIN * (1 + th["cpu_min_spread"]))
    assert _verdict(edge, edge, th) == perf.CPU_OK


@pytest.mark.parametrize("unreproduced_side", ["base", "cand"])
def test_cpu_verdict_spread_above_boundary_is_inconclusive(th, unreproduced_side):
    """A second-lowest sample beyond cpu_min_spread leaves the minimum unreproduced: inconclusive."""
    far = _side(_BASE_MIN, _BASE_MIN * (1 + th["cpu_min_spread"]) * 1.01)
    sides = {"base": _side(_BASE_MIN), "cand": _side(_BASE_MIN)}
    sides[unreproduced_side] = far
    assert _verdict(sides["base"], sides["cand"], th) == perf.CPU_INCONCLUSIVE


def test_cpu_verdict_spread_is_judged_on_the_two_lowest_samples(th):
    """The spread is taken between the two lowest samples, wherever they sit in the sequence."""
    far = _BASE_MIN * (1 + th["cpu_min_spread"]) * 1.5
    shuffled = [_BASE_MIN * 1.001, far, far, _BASE_MIN, far, far, far, far]
    assert _verdict(shuffled, _side(_BASE_MIN), th) == perf.CPU_OK


def test_cpu_verdict_unreproduced_candidate_above_threshold_is_regression(th):
    """An unreproduced candidate minimum above the threshold over a reproduced baseline is a regression."""
    above = (1 + th["cpu_rel_threshold"]) * _BASE_MIN * 1.01
    cand = _side(above, above * (1 + th["cpu_min_spread"]) * 1.5)
    assert _verdict(_side(_BASE_MIN), cand, th) == perf.CPU_REGRESSION


def test_cpu_verdict_unreproduced_baseline_is_inconclusive_even_if_candidate_is_slower(th):
    """With an unreproduced baseline minimum, a slower candidate is inconclusive, not a regression."""
    base = _side(_BASE_MIN, _BASE_MIN * (1 + th["cpu_min_spread"]) * 1.5)
    cand = _side((1 + th["cpu_rel_threshold"]) * _BASE_MIN * 1.5)
    assert _verdict(base, cand, th) == perf.CPU_INCONCLUSIVE


def test_cpu_verdict_too_few_samples_is_inconclusive(th):
    """A side with fewer than two samples cannot reproduce its minimum."""
    assert _verdict([_BASE_MIN], [_BASE_MIN], th) == perf.CPU_INCONCLUSIVE


def test_benchmark_repetitions_allow_a_reproduced_minimum():
    """The configured number of samples per side is large enough to find a reproduced minimum."""
    assert PERF["benchmark_repetitions"] >= 8


def test_benchmark_mode_makes_every_execution_a_sample(tmp_path, stub_script, stub_build):
    """In benchmark mode every execution is a sample (no sizing runs; the order is B C C B B C ...)."""
    log = tmp_path / "order.log"
    base = _stub(stub_script, tmp_path / "base.py", 0.0, 1, log)
    cand = _stub(stub_script, tmp_path / "cand.py", 0.0, 1, log)
    stub_build(side_effect=lambda root, *_: cand if Path(root).name == "cand" else base)
    (tmp_path / "in").write_text("")
    case = cases.Case("c", tmp_path, "stub", [])
    run = cases.Run("r", tmp_path / "in", None, {}, [])
    res = perf.compare_performance(case, run, tmp_path / "cand", tmp_path / "base", reps=4,
                                   workroot=tmp_path / "w", benchmark=True)
    assert log.read_text().split() == ["base", "cand", "cand", "base", "base", "cand", "cand", "base"]
    assert len(res.base_cpu_samples) == len(res.cand_cpu_samples) == 4
