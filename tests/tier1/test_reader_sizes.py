"""Tier 1: the array sizes the readers of ref-calc return.

reader_sizes/driver.f90 reads the converted FIN of a run with read_input and
read_geometry and prints the sizes; they must be those that
harness.param_size derives from the same input.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-12-26'
__license__ = 'GPLv3+'

import subprocess
from pathlib import Path

import pytest

from harness.build import RELEASE
from harness.cases import RUN_TIMEOUT_S
from harness.fin_convert import convert_fin, reads_converted_fin
from harness.fortran_driver import build_driver
from harness.param_size import derive_sizes, read_param

from .conftest import case_run_params

DRIVER = Path(__file__).with_name("reader_sizes") / "driver.f90"


@pytest.fixture(scope="module")
def reader_sizes_exe(tl_root, tmp_path_factory):
    """The reader_sizes driver built against the tree's sources of ref-calc."""
    if not reads_converted_fin(tl_root):
        pytest.skip("the ref-calc of this tree does not read the TL >= 3.0.0 FIN")
    return build_driver(tl_root, DRIVER, RELEASE, tmp_path_factory.mktemp("reader_sizes"))


@pytest.mark.tier1
@pytest.mark.parametrize("case,run", case_run_params("refcalc"))
def test_readers_return_the_derived_sizes(case, run, reader_sizes_exe):
    """Every size the readers and counting functions give equals derive_sizes.

    Failing means an array would be allocated with another size than the
    input implies."""
    fin = convert_fin(run.stdin.read_text(), read_param(run.param))
    proc = subprocess.run([str(reader_sizes_exe)], input=fin, capture_output=True,
                          text=True, timeout=RUN_TIMEOUT_S)
    assert proc.returncode == 0, proc.stderr
    got = {name: int(value) for name, value in map(str.split, proc.stdout.splitlines())}
    expected = derive_sizes(fin, None)
    # the composite layers are those with more than one subplane
    expected["composite"] = expected["MNLTYPE"] - expected["MNBRAV"]
    assert got == expected
