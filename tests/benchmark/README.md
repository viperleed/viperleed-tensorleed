# Large-system benchmark

`pytest tests -m benchmark --tl-root=<candidate> [--baseline-tl-root=<baseline>]` (opt-in, about 7–8 min for A/A).

**ref-calc:** **Cu(111)-Te** (superstructure `5 0, 1 2`, viperleed example), case `tests/cases/benchmark/bench_cu111_te` (inputs only), generated with `python -m generate.make_refcalc_cases --benchmark` (from `tests/`) in an environment with viperleed installed (`THEO_ENERGIES = 100 400 10`, `LMAX = 8-14`; the 10 eV step matters because viperleed derives the phase-shift energy grid from it). Two single-energy runs at viperleed's LMAX for that energy:

| run | NT/LMAX | baseline user CPU | baseline peak RSS |
|---|---|---|---|
| `E100_L08` | 100 eV, LMAX 8 | about 0.95 s | 113 MB |
| `E400_L14` | 400 eV, LMAX 14 | about 21.2 s | 256 MB |

(gfortran 15.2 `-O2`, system BLAS/LAPACK (OpenBLAS), runs pinned to fixed CPUs on an otherwise idle WSL2 machine with a hybrid CPU; release build of the refactored tree at `65017fb`, measured 2026-12-07 in five A/A runs.)

Choice: Cu(111)-Te is the benchmark system because, with the same settings, the 400 eV run (LMAX 10) of Fe₂O₃(012)-(1×1) has a smaller peak RSS and a shorter CPU time; Cu(111)-Te still stays < 4 GB and < 10 min CPU. Fe₂O₃(012) is defined in `systems.py` (`BENCHMARK_CANDIDATES`).

**rfactor:** case `tests/cases/benchmark/bench_ag100_rfactor`, of which only `case.toml` is committed: its inputs (~8 MB) are generated at test time, once per session, into the pytest basetemp by `build_benchmark_case` in `generate/rfactor_inputs.py` (standard library only, about 0.5 s), deterministically from the committed `ag100_rfactor` inputs (no viperleed run), and the case is loaded from there (`GENERATED` in `test_benchmark.py`). `python -m generate.make_rfactor_cases --benchmark` (from `tests/`) generates the case into a temporary directory, writes its `case.toml` and verifies the runs with the baseline. The case: 100 experimental and 120 theory beams (modulated copies of the four Ag(100) beams), 50 geometries, Pendry R factor. One run, `nb100_t120_ns50`: peak RSS 13.7 MB, user CPU 0.6 s (release build of the refactored tree, one run, 2026-10-23). The case exists for the memory gate: at the ~4 MB peak RSS of the tier-1 rfactor runs, the 1 MB floor lets an increase of ~25 % pass, here at most ~7.5 %.

Tests per run: (1) candidate outputs vs a fresh baseline run with the tier-1 tolerances (no stored expected outputs); (2) A/B CPU and peak RSS with the `[perf]` thresholds, `benchmark_repetitions` (8) samples per side in ABBA order, no sizing runs.

A/A (two identical trees, 2026-12-07, five pinned runs): CPU ratio of the minima `E100_L08` 0.985–1.016, `E400_L14` 0.993–1.008, rfactor `nb100_t120_ns50` 0.978–1.009 (0.55–0.58 s); no run failed or was inconclusive; RSS ratios within ±0.3 %. `E400_L14` took 21.0–21.8 s in every sample, without a slow mode.

**The CPU gate** compares the minimum user CPU time of each side, because on the reference machine the user CPU time of the same executable can be bimodal when the runs are not pinned to CPUs, and the slow mode only adds time. A side's minimum is reproduced if its second-lowest sample lies within `cpu_min_spread` of it. If the baseline minimum is reproduced and the candidate minimum, reproduced or not, exceeds it by more than `cpu_rel_threshold`, the test fails (that minimum bounds the candidate's fast mode from above). Otherwise, if either minimum is not reproduced, the test is skipped as inconclusive, never failed. Eight samples per side make a side whose samples all fall in the slow mode rare. How the gate is validated (A/A and mutant runs, allowed fails, how inconclusive counts) is fixed before the run and approved by the user; rerun an inconclusive result only as that protocol says. The RSS gate is not affected.
