"""Unit tests of harness/param_size.py on edited case inputs, and of its
LMAX size tables against the coefficient counts of ref-calc and the
routine-check values."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-11-04'
__license__ = 'GPLv3+'

import json
import subprocess
from pathlib import Path

import pytest

from harness.build import RELEASE
from harness.cases import iter_runs
from harness.fortran_driver import build_driver
from harness.param_size import (MNLM_BY_LMAX, MNLMO_BY_LMAX, derive_sizes,
                                explicit_values, read_param)

ROUTINE_VALUES = Path(__file__).parents[1] / "tier1" / "refcalc_routines" / "values.json"


def _fin_and_explicit(lmax):
    """The FIN of ag100/E045_L06 with its LMAX line set to lmax, and the run's explicit sizes."""
    run = next(r for c, r in iter_runs(("refcalc",))
               if c.name == "ag100" and r.name == "E045_L06")
    lines = Path(run.stdin).read_text().splitlines(keepends=True)
    i = next(k for k, line in enumerate(lines) if line.rstrip().endswith("LMAX"))
    lines[i] = f"{lmax:3d}" + lines[i][3:]
    return "".join(lines), explicit_values(read_param(run.param))


@pytest.mark.parametrize("lmax", [0, 1])
def test_derive_sizes_rejects_lmax_below_2(lmax):
    """LMAX 0 and 1 raise: at LMAX 1 ref-calc writes past CAA for any size."""
    with pytest.raises(ValueError, match=f"LMAX = {lmax}; ref-calc needs LMAX >= 2"):
        derive_sizes(*_fin_and_explicit(lmax))


def test_derive_sizes_at_lmax_2():
    """LMAX 2, the smallest accepted, derives the table values of LMAX 2."""
    sizes = derive_sizes(*_fin_and_explicit(2))
    assert (sizes["MLMAX"], sizes["MNLMO"], sizes["MNLM"]) == (2, 70, 76)


def _routine_value_counts(array):
    """{LMAX: element count of array} from the routine-check values."""
    cases = json.loads(ROUTINE_VALUES.read_text())["cases"]
    return {int(case["stdin"][1]): case["expected"][array]["n"]
            for case in cases if case["stdin"][0] == "ANGULAR"}


COUNTS_PROGRAM = """\
program counts
  use angular_coefficients, only: composite_layer_coefficient_count, &
                                  matrix_coefficient_count
  implicit none
  integer :: lmax
  do lmax = 2, 18
    print *, composite_layer_coefficient_count(lmax), matrix_coefficient_count(lmax)
  end do
end program counts
"""


def test_coefficient_counts_match_lmax_tables_and_routine_values(tl_root, tmp_path):
    """The counting functions of ref-calc give param_size's MNLMO/MNLM, the
    DATA NCA/NLMS of the legacy code, and the CAA/CLM lengths of the legacy
    routine-check values for LMAX 2 to 18."""
    if not (tl_root / "TensErLEED" / "lib" / "angular_coefficients.f90").is_file():
        pytest.skip("the tree has no lib/angular_coefficients.f90")
    main = tmp_path / "counts.f90"
    main.write_text(COUNTS_PROGRAM)
    exe = build_driver(tl_root, main, RELEASE, tmp_path)
    proc = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
    nca, nlms = zip(*(map(int, line.split()) for line in proc.stdout.splitlines()))
    assert nca == MNLMO_BY_LMAX[1:]
    assert nlms == MNLM_BY_LMAX[1:]
    caa, clm = _routine_value_counts("CAA"), _routine_value_counts("CLM")
    assert sorted(caa) == sorted(clm) == list(range(2, 19))
    assert tuple(caa[lmax] for lmax in range(2, 19)) == nca
    assert tuple(clm[lmax] for lmax in range(2, 19)) == nlms
