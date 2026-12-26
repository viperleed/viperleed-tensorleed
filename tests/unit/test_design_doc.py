"""The ref-calc design document covers every legacy routine.

TensErLEED/doc/refcalc-design.md maps each program unit (PROGRAM, SUBROUTINE,
FUNCTION, ENTRY) of src/refcalc.f90 and lib/lib.tleed.f to its place in the
free-form port. These tests take the names from the Fortran sources, so a
routine the document does not mention fails. The sources declare no COMMON
block.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-11-04'
__license__ = 'GPLv3+'

import re

import pytest

REFCALC_SOURCES = ("src/refcalc.f90", "lib/lib.tleed.f")
DESIGN_DOC = "doc/refcalc-design.md"

# Fixed form: a comment has C, c, * or ! in column 1; statements may start
# with blanks or a tab. Free form: only ! starts a comment, so a statement in
# column 1 may start with any letter. The free-form driver has no comment or
# continuation line that these patterns could mistake for a statement.
_UNIT = re.compile(r"^[ \t]*(?:[\w*]+[ \t]+)*(?:PROGRAM|SUBROUTINE|FUNCTION|ENTRY)"
                   r"[ \t]+(\w+)", re.I | re.M)
_COMMON = re.compile(r"^[ \t]*COMMON[ \t]*(/[ \t]*\w*[ \t]*/)?", re.I | re.M)


def _refcalc_text(tl_root):
    """The text of the ref-calc sources, without comment lines."""
    tl = tl_root / "TensErLEED"
    lines = []
    for source in REFCALC_SOURCES:
        comment = ("!",) if source.endswith(".f90") else ("C", "c", "*", "!")
        lines += [line for line in (tl / source).read_text(errors="replace").splitlines()
                  if not line.startswith(comment)]
    return "\n".join(lines)


def _routine_names(tl_root):
    """The names of all program units and entries of the ref-calc sources."""
    return sorted({name.upper() for name in _UNIT.findall(_refcalc_text(tl_root))})


def _common_names(tl_root):
    """The COMMON blocks of the ref-calc sources: '/NAME/', or 'blank COMMON'."""
    names = set()
    for block in _COMMON.findall(_refcalc_text(tl_root)):
        name = re.sub(r"[ \t]", "", block).upper()
        names.add(name if name not in ("", "//") else "blank COMMON")
    return sorted(names)


@pytest.fixture(name="design_doc")
def fixture_design_doc(tl_root):
    """The text of the design document."""
    return (tl_root / "TensErLEED" / DESIGN_DOC).read_text()


def test_legacy_names_found(tl_root):
    """The source scan finds the main program and subroutines."""
    assert {"REFCALC", "CPPP", "TSCATF"} <= set(_routine_names(tl_root))


def test_every_routine_in_design_doc(tl_root, design_doc):
    """Every routine of refcalc.f90 and lib.tleed.f appears in the document as a word."""
    missing = [name for name in _routine_names(tl_root)
               if not re.search(rf"\b{name}\b", design_doc, re.I)]
    assert not missing, f"{DESIGN_DOC} does not mention {missing}"


def test_no_common_block(tl_root):
    """refcalc.f90 and lib.tleed.f declare no COMMON block."""
    assert not _common_names(tl_root)
