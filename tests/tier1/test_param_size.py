"""Tier 1: the PARAM of every refcalc run follows from its input (harness/param_size.py)."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-11-04'
__license__ = 'GPLv3+'

import pytest

from harness.param_size import run_sizes, size_mismatches

from .conftest import case_run_params

PARAMS = case_run_params("refcalc")


@pytest.mark.tier1
@pytest.mark.parametrize("case,run", PARAMS)
def test_refcalc_param_sizes_follow_from_input(case, run):
    """Each strict PARAM size equals, and each bound size is at least, the value derived from the FIN.

    Failing means the derivation in harness/param_size.py misreads the
    input, or the case's PARAM does not fit its FIN."""
    param, derived = run_sizes(run)
    problems = size_mismatches(derived, param)
    assert not problems, "\n".join(problems)
