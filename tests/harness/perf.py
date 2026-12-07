"""A/B performance comparison (user CPU time, peak RSS) of two TL trees.

Thresholds come from [perf] in tests/tolerances.toml:
CPU: candidate median user CPU <= (1 + cpu_rel_threshold) * baseline median;
RSS: candidate max RSS - baseline max RSS <= max(rss_rel_threshold * baseline,
rss_abs_floor_kb).
Sample sizing: sizing_runs, min_sizing_cpu_s, max_inner (same table).

The benchmark CPU decision (benchmark_cpu_verdict) differs: the user CPU time
of a run is bimodal on the reference machine (the slow mode only adds time), so
it compares the minimum sample of each side. A side's minimum is reproduced if
its second-lowest sample lies within cpu_min_spread of it. With a reproduced
baseline minimum, a candidate minimum (reproduced or not) above the threshold
is a regression; otherwise an unreproduced minimum makes the result
inconclusive (not a regression).
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-13'
__license__ = 'GPLv3+'

import math
import shutil
import statistics
from dataclasses import dataclass
from pathlib import Path

from . import cases
from .build import RELEASE


@dataclass
class PerfResult:
    """Candidate-to-baseline CPU and RSS ratios with the underlying medians and maxima."""
    cpu_ratio: float
    rss_ratio: float
    cand_cpu_median: float
    base_cpu_median: float
    cand_rss_max: int
    base_rss_max: int
    inner: int = 1  # executions per sample
    cand_cpu_samples: tuple = ()
    base_cpu_samples: tuple = ()


def compare_performance(case, run, candidate_root, baseline_root, reps, workroot,
                        sample_cpu_s=0.0, benchmark=False):
    """Run baseline and candidate interleaved (B, C, B, C, ...) reps times each.

    With benchmark=True the order alternates (B, C, C, B, B, C, ...) so that
    neither side is always second, and no sizing runs are made (inner = 1;
    sample_cpu_s is ignored): every execution is a sample.

    One sample = `inner` executions in fresh run directories under workroot,
    with `inner` chosen from the median of sizing_runs baseline executions so that
    a sample takes at least sample_cpu_s user CPU time (short runs are otherwise
    dominated by timer resolution and start-up noise; [perf] in tolerances.toml).
    Returns the medians of the per-sample user CPU times and the maxima of peak
    RSS.
    """
    workroot = Path(workroot)
    roots = {"base": baseline_root, "cand": candidate_root}
    exes = {label: cases.build_program(root, case.program, run.param, RELEASE)
            for label, root in roots.items()}
    counter = iter(range(10**9))

    def once(label):
        """Execute the program of label ("base" or "cand") once in a fresh run directory."""
        workdir = workroot / f"{case.name}-{run.name}-{label}-{next(counter)}"
        shutil.rmtree(workdir, ignore_errors=True)
        res = cases.run_built(case, run, exes[label], workdir, roots[label])
        shutil.rmtree(workdir, ignore_errors=True)
        return res

    cfg = cases.load_tolerances()["perf"]
    first = [] if benchmark else [once("base") for _ in range(cfg["sizing_runs"])]
    inner = 1
    if sample_cpu_s > 0 and not benchmark:
        typical = max(statistics.median(r.user_cpu_s for r in first), cfg["min_sizing_cpu_s"])
        inner = min(cfg["max_inner"], max(1, math.ceil(sample_cpu_s / typical)))
    cpu = {"base": [], "cand": []}
    rss = {"base": [r.max_rss_kb for r in first], "cand": []}
    for rep in range(reps):
        order = ("base", "cand") if not (benchmark and rep % 2) else ("cand", "base")
        for label in order:
            total = 0.0
            for _ in range(inner):
                res = once(label)
                total += res.user_cpu_s
                rss[label].append(res.max_rss_kb)
            cpu[label].append(total)
    base_cpu, cand_cpu = statistics.median(cpu["base"]), statistics.median(cpu["cand"])
    base_rss, cand_rss = max(rss["base"]), max(rss["cand"])
    return PerfResult(cand_cpu / base_cpu if base_cpu > 0 else float("inf"),
                      cand_rss / base_rss, cand_cpu, base_cpu, cand_rss, base_rss, inner,
                      tuple(cpu["cand"]), tuple(cpu["base"]))


def cpu_ok(res, thresholds):
    """True if the candidate CPU time is within the relative threshold of the baseline."""
    return res.cand_cpu_median <= (1 + thresholds["cpu_rel_threshold"]) * res.base_cpu_median


CPU_OK, CPU_REGRESSION, CPU_INCONCLUSIVE = "ok", "regression", "inconclusive"


def benchmark_cpu_verdict(res, thresholds):
    """CPU_OK, CPU_REGRESSION or CPU_INCONCLUSIVE from the samples of res.

    A side's minimum is reproduced if its second-lowest sample does not exceed
    it by more than cpu_min_spread. A regression if the baseline minimum is
    reproduced and the candidate minimum, reproduced or not, exceeds it by more
    than cpu_rel_threshold (the candidate minimum bounds its fast mode from
    above). Otherwise inconclusive if either minimum is not reproduced, else OK.
    """
    def reproduced(samples):
        lowest = sorted(samples)[:2]
        return len(lowest) == 2 and lowest[1] <= (1 + thresholds["cpu_min_spread"]) * lowest[0]

    base_min, cand_min = min(res.base_cpu_samples), min(res.cand_cpu_samples)
    base_reproduced = reproduced(res.base_cpu_samples)
    if base_reproduced and cand_min > (1 + thresholds["cpu_rel_threshold"]) * base_min:
        return CPU_REGRESSION
    if not (base_reproduced and reproduced(res.cand_cpu_samples)):
        return CPU_INCONCLUSIVE
    return CPU_OK


def rss_allowed_increase_kb(base_rss_kb, thresholds):
    """Largest allowed peak-RSS increase: the relative threshold or the absolute floor."""
    return max(thresholds["rss_rel_threshold"] * base_rss_kb, thresholds["rss_abs_floor_kb"])


def rss_ok(res, thresholds):
    """True if the candidate peak RSS exceeds the baseline by no more than the allowed increase."""
    return res.cand_rss_max - res.base_rss_max <= rss_allowed_increase_kb(res.base_rss_max,
                                                                          thresholds)
