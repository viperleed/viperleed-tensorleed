"""Tests of the viperleed result parsing, comparison and version pin of harness.tier2."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-13'
__license__ = 'GPLv3+'

import os
import re
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path
from xml.etree import ElementTree

import pytest

from harness import tier2
from harness.cases import CaseError, load_tolerances
from unit.gitrepo import git

R_ATOL, OTHER_ATOL = (load_tolerances()["tier2"][k] for k in ("r_atol", "other_atol"))

ROUT = """tl-test
AVERAGE                 0  0.0001    3.00   45.00  216.05    479.50  0.2054  <---

BEST GEOMETRY ENCOUNTERED, NO.    1, CHARACTERIZED BY VALUE  0.0001
WITH INNER POTENTIAL SHIFT    3.00 EV, AVERAGE R-FACTOR =  0.2054
"""
CSV = """ Displacement (z) [Å],      R
              -0.0200, 0.1706
               0.0000, 0.2054
               0.0200, 0.2760
"""


def _workdir(tmp_path, csv=CSV, rout=ROUT):
    out = tmp_path / "OUT"
    out.mkdir(parents=True)
    (out / "R_OUT_refcalc_R=0.2054").write_text(rout)
    with zipfile.ZipFile(out / "Errors.zip", "w") as z:
        z.writestr("Errors_geo_atoms#1_z.csv", csv)
    return tmp_path


def test_parse_results(tmp_path):
    """R-factor, inner-potential shift and error curves are read from a work directory."""
    res = tier2.parse_results(_workdir(tmp_path))
    assert res["refcalc"] == {"r": 0.2054, "v0_shift": 3.0}
    curve = res["errors"]["Errors_geo_atoms#1_z.csv"]
    assert curve == {"Displacement (z) [Å]": [-0.02, 0.0, 0.02], "R": [0.1706, 0.2054, 0.276]}


def test_toml_roundtrip_and_compare(tmp_path):
    """Results survive a TOML round trip and compare equal to themselves."""
    res = tier2.parse_results(_workdir(tmp_path))
    back = tier2.from_toml(tomllib.loads(tier2.to_toml(res, "comment")))
    assert back == res
    assert tier2.compare_results(res, back, R_ATOL, OTHER_ATOL) == []


def test_compare_detects_changed_r_and_missing_curve(tmp_path):
    """A changed R value and a missing error curve are both reported."""
    exp = tier2.parse_results(_workdir(tmp_path / "e"))
    act = tier2.parse_results(_workdir(tmp_path / "a", csv=CSV.replace("0.2760", "0.2763")))
    fails = tier2.compare_results(act, exp, R_ATOL, OTHER_ATOL)
    assert len(fails) == 1 and "R[2]" in fails[0]
    act["errors"] = {}
    assert any("error curves differ" in f for f in tier2.compare_results(act, exp, R_ATOL, OTHER_ATOL))


def test_missing_outputs_fail(tmp_path):
    """A work directory without viperleed outputs raises ViperleedFailed."""
    with pytest.raises(tier2.ViperleedFailed):
        tier2.parse_results(tmp_path)


def test_set_parameters_replaces_and_appends(tmp_path):
    """set_parameters replaces existing parameters in place and appends new ones."""
    p = tmp_path / "PARAMETERS"
    p.write_text("RUN = 1 5\nN_CORES = 2\n")
    tier2.set_parameters(p, {"N_CORES": "4", "FORTRAN_COMP": "'gfortran -O0'"})
    assert p.read_text() == "RUN = 1 5\nN_CORES = 4\nFORTRAN_COMP = 'gfortran -O0'\n"


@pytest.mark.parametrize("side", ["actual", "expected"])
def test_compare_fails_on_nan(tmp_path, side):
    """A NaN in either the actual or the expected curve fails the comparison."""
    nan_csv = CSV.replace("0.2760", "nan")
    exp = tier2.parse_results(_workdir(tmp_path / "e", csv=nan_csv if side == "expected" else CSV))
    act = tier2.parse_results(_workdir(tmp_path / "a", csv=nan_csv if side == "actual" else CSV))
    fails = tier2.compare_results(act, exp, R_ATOL, OTHER_ATOL)
    assert len(fails) == 1 and "R[2]" in fails[0]


@pytest.mark.parametrize("row", ["0.0200", "0.0200, 0.2760, 0.1"], ids=["short", "long"])
def test_row_length_mismatch_fails(row):
    """A CSV row with another number of columns than the header raises."""
    with pytest.raises(tier2.ViperleedFailed, match="header has 2"):
        tier2.parse_error_csv(CSV.replace("0.0200, 0.2760", row))


BANNER = "ViPErLEED (Vienna Package for Erlangen LEED) v{}"


@pytest.mark.parametrize("suffix", ["0", ".dev0", "+g1"])
def test_viperleed_version_mismatch_stops(mocker, suffix):
    """A viperleed other than the pinned version, even one that starts with it,
    stops with a message naming both versions."""
    pinned = load_tolerances()["tier2"]["viperleed_version"]
    for installed in ("0.13.0", pinned + suffix):
        version = mocker.patch.object(tier2, "viperleed_version",
                                      return_value=BANNER.format(installed))
        with pytest.raises(tier2.ViperleedFailed,
                           match=rf"{re.escape(pinned)}.*runs {re.escape(installed)}$"):
            tier2.check_viperleed_version(["viperleed"], pinned)
        version.assert_called_once_with(["viperleed"])


def test_viperleed_version_match_passes(mocker):
    """The pinned viperleed version passes."""
    pinned = load_tolerances()["tier2"]["viperleed_version"]
    version = mocker.patch.object(tier2, "viperleed_version", return_value=BANNER.format(pinned))
    tier2.check_viperleed_version(["viperleed"], pinned)
    version.assert_called_once_with(["viperleed"])


def test_system_without_expected_toml_raises(tmp_path):
    """A system directory without expected.toml raises instead of dropping out of the tests."""
    for name in ("a", "b"):
        (tmp_path / name).mkdir()
    (tmp_path / "a" / "expected.toml").write_text("")
    with pytest.raises(CaseError, match=r"without expected.toml.*\['b'\]"):
        tier2.load_systems(tmp_path)


def test_empty_systems_dir_raises(tmp_path):
    """A directory without systems raises, ignoring non-system entries such as __pycache__."""
    (tmp_path / "__pycache__").mkdir()
    with pytest.raises(CaseError, match="no systems"):
        tier2.load_systems(tmp_path)


def test_load_systems_sorted(tmp_path):
    """Systems are returned sorted by name."""
    for name in ("b", "a"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "expected.toml").write_text("")
    assert [p.name for p in tier2.load_systems(tmp_path)] == ["a", "b"]


def _tl_tree(path, tag=None, modified=False):
    path.mkdir(parents=True)
    (path / "f90").mkdir()
    (path / "f90" / "a.f90").write_text("original\n")
    git(path, "init", "-q")
    git(path, "add", "f90")
    git(path, "commit", "-q", "-m", "c")
    if tag:
        git(path, "tag", tag)
    if modified:
        (path / "f90" / "a.f90").write_text("changed\n")
    return path


@pytest.mark.parametrize("kwargs, released", [
    ({"tag": "v2.1.0"}, True),
    ({"tag": "v2.1.0", "modified": True}, False),
    ({"tag": "v2.1.0-rc1"}, False),
    ({"tag": "nightly"}, False),
    ({}, False),
], ids=["released", "modified", "prerelease-tag", "other-tag", "untagged"])
def test_is_released_tl_tree(tmp_path, kwargs, released):
    """Only an unmodified checkout at a vX.Y.Z tag counts as a released TL tree."""
    assert tier2.is_released_tl_tree(_tl_tree(tmp_path / "tl", **kwargs)) is released


def test_tree_without_git_is_not_released(tmp_path, monkeypatch):
    """A directory that is not in any git checkout is not a released tree."""
    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path))
    (tmp_path / "tl").mkdir()
    assert tier2.is_released_tl_tree(tmp_path / "tl") is False


def test_folder_inside_released_tree_is_not_released(tmp_path):
    """A folder without git of its own inside a released checkout is not released."""
    tl = _tl_tree(tmp_path / "tl", tag="v2.1.0")
    (tl / "nested").mkdir()
    assert tier2.is_released_tl_tree(tl / "nested") is False


def test_subdirectory_of_released_tree_is_not_released(tmp_path):
    """A tracked subdirectory of a released checkout is not a released tree."""
    tl = _tl_tree(tmp_path / "tl", tag="v2.1.0")
    assert tier2.is_released_tl_tree(tl / "f90") is False


def test_worktree_at_release_tag_is_released(tmp_path):
    """A git worktree (with a .git file) at a release tag is a released tree."""
    tl = _tl_tree(tmp_path / "tl", tag="v2.1.0")
    git(tl, "worktree", "add", "-q", "--detach", str(tmp_path / "wt"), "v2.1.0")
    assert tier2.is_released_tl_tree(tmp_path / "wt") is True


def _point_git_env_at(monkeypatch, repo):
    monkeypatch.setenv("GIT_DIR", str(repo / ".git"))
    monkeypatch.setenv("GIT_WORK_TREE", str(repo))


def test_git_env_of_released_tree_does_not_release_other_folder(tmp_path, monkeypatch):
    """GIT_DIR/GIT_WORK_TREE naming a released tree do not make another folder released."""
    _point_git_env_at(monkeypatch, _tl_tree(tmp_path / "tl", tag="v2.1.0"))
    (tmp_path / "plain").mkdir()
    assert tier2.is_released_tl_tree(tmp_path / "plain") is False


def test_git_env_of_other_repo_does_not_hide_release(tmp_path, monkeypatch):
    """GIT_DIR/GIT_WORK_TREE naming an untagged repo do not hide a released tree."""
    tl = _tl_tree(tmp_path / "tl", tag="v2.1.0")
    _point_git_env_at(monkeypatch, _tl_tree(tmp_path / "other"))
    assert tier2.is_released_tl_tree(tl) is True


def _system(tmp_path):
    system = tmp_path / "system"
    system.mkdir()
    (system / "PARAMETERS").write_text("RUN = 1 5\nTL_IGNORE_CHECKSUM = True\n")
    return system


@pytest.mark.parametrize("tag, expected", [("v2.1.0", "False"), (None, "True")],
                         ids=["released", "untagged"])
def test_checksum_check_follows_release_status(mocker, tmp_path, tag, expected):
    """viperleed's checksum check stays on for a released tl_root and is off otherwise.

    The frozen PARAMETERS of the system say TL_IGNORE_CHECKSUM = True either way."""
    tl = _tl_tree(tmp_path / "tl", tag=tag)
    mocker.patch.object(tier2, "parse_results")
    tier2.run_viperleed_calc(_system(tmp_path), tl, ["true"], tmp_path / "work")
    text = (tmp_path / "work" / "PARAMETERS").read_text()
    assert f"TL_IGNORE_CHECKSUM = {expected}\n" in text
    assert text.count("TL_IGNORE_CHECKSUM") == 1


def test_caller_cannot_set_checksum_parameter(tmp_path):
    """A TL_IGNORE_CHECKSUM in the caller's parameters raises ValueError."""
    with pytest.raises(ValueError, match="TL_IGNORE_CHECKSUM"):
        tier2.run_viperleed_calc(_system(tmp_path), tmp_path, ["true"], tmp_path / "work",
                                 parameters={"TL_IGNORE_CHECKSUM": "True"})


def _run_tier2_with_stub_viperleed(tmp_path, stub_script, tl_root):
    """Run tests/tier2 on tl_root with a stub viperleed of version 0.0.1.

    Returns (testcase elements of the report, whether the stub was started at all,
    whether it was asked for anything other than its version, i.e. a calculation)."""
    tests_dir = Path(__file__).parents[1]
    started = tmp_path / "viperleed_started"
    ran = tmp_path / "viperleed_ran_calculation"
    fake = stub_script(tmp_path / "viperleed", f"""
        import pathlib, sys
        pathlib.Path({str(started)!r}).touch()
        if sys.argv[1:] == ["calc", "--version"]:
            print("{BANNER.format('0.0.1')}")
        else:
            pathlib.Path({str(ran)!r}).touch()
        """)
    report = tmp_path / "report.xml"
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("PYTEST_", "TL_TEST_VIPERLEED_CMD"))}
    subprocess.run([sys.executable, "-m", "pytest", "tier2/test_viperleed.py",
                    "-m", "tier2", "-p", "no:cacheprovider", "-p", "no:xdist", "-q",
                    f"--basetemp={tmp_path / 'bt'}", f"--junitxml={report}",
                    f"--viperleed-cmd={fake}", f"--tl-root={tl_root}"],
                   cwd=tests_dir, env=env, capture_output=True, text=True, timeout=120)
    cases = list(ElementTree.parse(report).getroot().iter("testcase"))
    assert len(cases) == len(tier2.load_systems(tests_dir / "tier2" / "systems")) > 0
    return cases, started.exists(), ran.exists()


def test_version_mismatch_fails_every_tier2_test_before_any_run(tmp_path, stub_script,
                                                                baseline_tl_root):
    """With a viperleed of another version, every tier-2 test fails with the version
    message and viperleed is never asked to run a calculation."""
    cases, _, ran = _run_tier2_with_stub_viperleed(tmp_path, stub_script, baseline_tl_root)
    pinned = load_tolerances()["tier2"]["viperleed_version"]
    for case in cases:
        outcome = case.find("failure")
        if outcome is None:
            outcome = case.find("error")
        assert outcome is not None, case.get("name")
        assert f"tier 2 needs viperleed {pinned}" in outcome.text
        assert "runs 0.0.1" in outcome.text
    assert not ran


def test_tier2_skips_every_test_on_a_module_using_tree(tmp_path, stub_script, tl_root):
    """On the tree under test (no src/ref-calc* driver), every tier-2 test is skipped
    with the unavailability message and viperleed is not started at all."""
    cases, started, _ = _run_tier2_with_stub_viperleed(tmp_path, stub_script, tl_root)
    for case in cases:
        skipped = case.find("skipped")
        assert skipped is not None, case.get("name")
        assert "until viperleed supports TensErLEED 3.0.0" in skipped.get("message")
    assert not started


def test_baseline_tree_has_tier2_available(baseline_tl_root):
    """The baseline tree, whose ref-calc uses no module, is not marked unavailable."""
    assert tier2.refcalc_unavailable(baseline_tl_root) == ""


def test_module_using_tree_has_tier2_unavailable(tl_root):
    """The tree under test, which has no src/ref-calc* driver, is marked unavailable
    with a message that says tier 2 waits for viperleed to support TensErLEED 3.0.0.

    Failing means tier 2 would start viperleed on a tree it cannot build."""
    assert "until viperleed supports TensErLEED 3.0.0" in tier2.refcalc_unavailable(tl_root)


def test_use_statement_is_found_in_code_not_comments(tmp_path):
    """Only a USE statement of the first src/ref-calc* file counts, not a comment."""
    src = tmp_path / "TensErLEED" / "src"
    src.mkdir(parents=True)
    (src / "ref-calc.f").write_text("C  USE of nothing\n      program leed\n      end\n")
    assert tier2.refcalc_unavailable(tmp_path) == ""
    (src / "ref-calc.f").write_text("      program leed\n      USE m\n      end\n")
    assert tier2.refcalc_unavailable(tmp_path)
