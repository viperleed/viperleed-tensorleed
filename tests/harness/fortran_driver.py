"""Compile a test program against the free-form modules of ref-calc."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-12-26'
__license__ = 'GPLv3+'

import shlex
import subprocess

from .build import program_sources


def build_driver(tl_root, main, flags, workdir):
    """The executable of the Fortran program main, built in workdir with flags
    against the modules of ref-calc (lib/*.f90, in the order of the
    Makefile). RuntimeError with the compiler's output if it fails."""
    modules = [src for src in program_sources(tl_root, "refcalc")
               if src.parent.name == "lib"]
    objects = [workdir / f"{src.stem}.o" for src in [*modules, main]]
    compile_cmds = [["gfortran", *flags.compile.split(), "-std=f2018", "-J",
                     str(workdir), "-c", "-o", str(obj), str(src)]
                    for src, obj in zip([*modules, main], objects)]
    exe = workdir / main.stem
    link_cmd = ["gfortran", *flags.compile.split(), "-o", str(exe),
                *map(str, objects), *flags.link.split()]
    for cmd in [*compile_cmds, link_cmd]:
        proc = subprocess.run(cmd, capture_output=True, text=True, cwd=workdir)
        if proc.returncode != 0:
            raise RuntimeError(f"driver build failed ({shlex.join(cmd)}):\n"
                               f"{proc.stdout}{proc.stderr}")
    return exe
