"""Array sizes of a ref-calc run (the PARAM values) derived from its input.

The legacy ref-calc takes its array sizes from a PARAM file compiled into
the executable; the refactored one takes them from FIN. derive_sizes reads
the stdin input of ref-calc ("FIN", which also holds the phase shifts) as
the legacy READIN/READGEO do, and returns every size the legacy PARAM holds.
IDEG, NL1/NL2, NPUN and NPSI cannot be derived from a legacy FIN
(EXPLICIT): they are taken from the run's PARAM. The TL >= 3.0.0 FIN holds
them in records of their own.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-11-04'
__license__ = 'GPLv3+'

import math
import re
from pathlib import Path
from typing import NamedTuple

from .fin_convert import Records, converted_values, int_field, strip_fin

# The PARAM values a legacy FIN does not give: the degree of the symmetry used
# in SLIND/FMAT, the superlattice repetitions along a1 and a2, and the numbers
# of output beams and of phase-shift energies
EXPLICIT = ("MIDEG", "MNL1", "MNL2", "MNPUN", "MNPSI")

# Sizes of CAA (NCA) and CLM (NLMS) for LMAX = 1..18, as in viperleed's
# writePARAM (iorefcalc.py:247-250); the legacy DATA NLMS has 0 for LMAX = 1.
MNLMO_BY_LMAX = (1, 70, 264, 759, 1820, 3836, 7344, 13053, 21868, 34914, 53560,
                 79443, 114492, 160952, 221408, 298809, 396492, 518206)
MNLM_BY_LMAX = (1, 76, 284, 809, 1925, 4032, 7680, 13593, 22693, 36124, 55276,
                81809, 117677, 165152, 226848, 305745, 405213, 529036)

_ASSIGNMENT = re.compile(r"\b(M[A-Z0-9]*)\s*=\s*(\d+)\s*[,)]")


def read_param(path):
    """{name: value} of the integer constants assigned in a PARAM file."""
    text = Path(path).read_text()
    return {name: int(value) for name, value in _ASSIGNMENT.findall(text)}


def explicit_values(param):
    """The EXPLICIT values of a {name: value} PARAM dict."""
    return {name: param[name] for name in EXPLICIT}


def derive_sizes(fin_text, explicit):
    """{name: value} of every PARAM size, from a FIN and the explicit values.

    The FIN is read in the order and with the record layout of READIN and
    READGEO; explicit ({name: value} of the EXPLICIT sizes) supplies the
    record counts the FIN does not give (beam sets, output beams, phase-shift
    energies). With explicit=None the FIN is a converted one (TL >= 3.0.0
    layout, see fin_convert.py) and holds these values itself. MNSUB, MNLMO
    and MNLM, which the legacy PARAM may set larger, are at their minimum. ValueError if the FIN does not have the layout expected,
    or for LMAX < 2, where no size is correct (ref-calc writes past CAA at
    LMAX = 1).
    """
    if explicit is None:
        explicit = converted_values(fin_text)
        fin_text = strip_fin(fin_text)
    rec = Records(fin_text)
    rec.skip(7)  # title, EI/EF/DE, ARA1, ARA2, ARB1, ARB2, VPI/ASE/WORKFN
    sizes = dict(explicit)
    sizes["MKNBS"] = explicit["MNL1"] * explicit["MNL2"]
    knt = 0
    for _ in range(sizes["MKNBS"]):
        knb = int_field(rec.next(), 5)
        rec.skip(knb)
        knt += knb
    sizes["MKNT"] = knt
    tst = rec.next()
    if "." not in tst[:11]:
        raise ValueError(f"FIN: expected TST after {sizes['MKNBS']} beam sets, got {tst!r}")
    rec.skip(math.ceil(explicit["MNPUN"] / 15))  # NPU, format 15I5
    rec.skip(3)  # THETA/FI, EPS, LITER
    lmax = int_field(rec.next(), 3)
    if lmax < 2:
        # legacy bug (README, known issues): CAAA writes CAA(2) past NCA(1) = 1
        raise ValueError(f"FIN: LMAX = {lmax}; ref-calc needs LMAX >= 2: at LMAX = 1 "
                         "it writes past CAA for any MNLMO, so no PARAM size is correct")
    sizes["MLMAX"] = lmax
    sizes["MNLMO"] = MNLMO_BY_LMAX[lmax - 1]
    sizes["MNLM"] = MNLM_BY_LMAX[lmax - 1]
    psfmt = int_field(rec.next(), 3)
    rec.skip(1)  # IFORM
    nel = int_field(rec.next(), 3)
    sizes["MNEL"] = nel
    npsi = explicit["MNPSI"]
    if psfmt == 1:
        # per energy: ES, then per element LMAX+1 values in 10F7.4, and
        # one more record skipped if LMAX < 10
        per_element = math.ceil((lmax + 1) / 10) + (1 if lmax < 10 else 0)
        rec.skip(npsi * (1 + nel * per_element))
    elif psfmt == 2:
        rec.skip(2)  # PAR0/PAR1, PSL1 and coefficients
        rec.skip(nel * (2 + npsi))  # per element: two headers, one record per energy
    else:
        raise ValueError(f"FIN: phase-shift format {psfmt} is neither 1 nor 2")

    rec.skip(3)
    nsite = int_field(rec.next(), 3)
    sizes["MNSITE"] = nsite
    rec.skip(nsite * (1 + nel))
    rec.skip(3)
    nltype = int_field(rec.next(), 3)
    sizes["MNLTYPE"] = nltype
    nsub = []
    for _ in range(nltype):
        rec.skip(2)  # header, LATT
        nsub.append(int_field(rec.next(), 3))
        rec.skip(nsub[-1])
    sizes["MNBRAV"] = nsub.count(1)
    sizes["MNSUB"] = max(nsub)
    rec.skip(3)
    rec.skip(5)  # TSLAB and four records (ASA, TOPLAYB, BOTLAYB, ASBULK or skipped)
    rec.skip(3)
    nstack = int_field(rec.next(), 3)
    sizes["MNSTACK"] = nstack
    for _ in range(nstack):
        ltype = int_field(rec.next(), 3)
        if int_field(rec.next(), 3) == 1:  # TENS: one file name per subplane
            rec.skip(nsub[ltype - 1])
    return sizes
