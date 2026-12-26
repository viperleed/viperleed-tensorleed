"""Build ref-calc / rfactor from a TensErLEED source tree.

See tests/README.md, section 'Build contract':
- Makefile mode (TensErLEED/Makefile exists): copy TensErLEED/ to a fresh
  directory and run make -B -C <copy> <program> BUILDDIR=<dir> BINDIR=<dir>
  FC=gfortran FFLAGS=... LDLIBS=... [PARAM=<file>] there, with PARAM passed while one
  of the program's sources (as the Makefile lists them in
  <PROGRAM>_SOURCES) still INCLUDEs 'PARAM' (during the refactor). The
  build fails if a compiler line make runs lacks FFLAGS
  (unflagged_compiler_lines).
- Legacy mode (no TensErLEED/Makefile): compile the program's sources with
  the case's PARAM the same way viperleed does.
Executables are cached in tests/.build-cache/<program>-<hash>/, where the
hash covers the build mode, the flags, the full compiler version text and the resolved
BLAS/LAPACK libraries (toolchain()), the PARAM file if used, and every
file under TensErLEED/ except the in-tree build products (PRODUCT_DIRS;
Makefile mode) or the program's source files (legacy mode), including their paths relative to the tree. The build fails
if that hash changes during the build (the build must not modify the tree).
Concurrent processes (pytest -n, parallel suite runs) build each cache entry
once: the build of an entry holds a lock file in tests/.build-cache.locks/,
and processes waiting for it use the finished executable.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2026 ViPErLEED developers'
__created__ = '2026-10-13'
__license__ = 'GPLv3+'

import contextlib
import fcntl
import functools
import hashlib
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

CACHE = Path(__file__).parents[1] / ".build-cache"
# the folders of TensErLEED/ that an in-tree make writes (its BINDIR and
# BUILDDIR defaults): neither copied to build nor part of the cache key
PRODUCT_DIRS = ("bin", "build")
_PARAM_INCLUDE = re.compile(r"^\s*include\s+['\"]PARAM['\"]", re.I | re.M)


class BuildError(RuntimeError):
    """The build failed, or the source tree changed while it was built."""


@dataclass(frozen=True)
class BuildFlags:
    """Compiler and linker flags of one build variant; part of the cache key."""
    name: str
    compile: str
    link: str = "-llapack -lpthread -lblas -fbacktrace"


RELEASE = BuildFlags("release", "-O2")
DEBUG = BuildFlags("debug", "-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -Wall")
# how Makefile mode calls make; part of the cache key, so entries built
# with another invocation are not reused
MAKE = "make -B"
# all debug checks except array bounds: for runs whose bounds failures are
# known declaration artefacts (tests/known_debug_failures.toml)
DEBUG_NO_BOUNDS = BuildFlags("debug-nobounds",
                             "-O0 -g -fcheck=all,no-bounds -ffpe-trap=invalid,zero,overflow -Wall")

# program: (sources in compile order [(subdir, file)], copied-only files)
_LEGACY = {
    "refcalc": ([("src", "ref-calc.f"), ("lib", "lib.tleed.f")], [("src", "GLOBAL")]),
    "rfactor": ([("lib", "rfacsb.f"), ("src", "rfactor.f")], []),
}


def uses_makefile(tl_root):
    """True if the tree has a TensErLEED/Makefile (Makefile mode), else legacy mode."""
    return (Path(tl_root) / "TensErLEED" / "Makefile").is_file()


def program_sources(tl_root, program):
    """The Fortran sources of program: in Makefile mode as the Makefile lists
    them (make print-<PROGRAM>_SOURCES), in legacy mode the fixed list."""
    tl = Path(tl_root) / "TensErLEED"
    if not uses_makefile(tl_root):
        comp, _ = _LEGACY[program]
        return [tl / d / f for d, f in comp]
    proc = subprocess.run(["make", "-s", "--no-print-directory", "-C", str(tl),
                           f"print-{program.upper()}_SOURCES"],
                          capture_output=True, text=True)
    if proc.returncode != 0 or not proc.stdout.split():
        raise BuildError(f"{tl / 'Makefile'} does not list the sources of {program} "
                         f"(make print-{program.upper()}_SOURCES):\n{proc.stderr}")
    return [tl / f for f in proc.stdout.split()]


def needs_param(tl_root, program):
    """True if a source of program (program_sources) INCLUDEs 'PARAM'."""
    return any(p.is_file() and _PARAM_INCLUDE.search(p.read_text(errors="replace"))
               for p in program_sources(tl_root, program))


def executable(directory, program):
    """The path of program's executable in the build directory: ref-calc
    builds it under that name from a Makefile, else under the program name."""
    hyphenated = Path(directory) / "ref-calc"
    if program == "refcalc" and hyphenated.is_file():
        return hyphenated
    return Path(directory) / program


def source_files(tl_root, program):
    """All files whose content determines the executable of program."""
    tl = Path(tl_root) / "TensErLEED"
    if uses_makefile(tl_root):
        return sorted(p for p in tl.rglob("*")
                      if p.is_file() and p.relative_to(tl).parts[0] not in PRODUCT_DIRS)
    comp, extra = _LEGACY[program]
    return [tl / d / f for d, f in comp + extra]


@functools.lru_cache(maxsize=None)
def toolchain():
    """Full compiler version text and the resolved BLAS/LAPACK libraries (part of the
    cache key: switching the compiler or the BLAS alternative rebuilds)."""
    def run(*cmd):
        """Run a command and return its stdout, or "missing" if it cannot be started."""
        try:
            return subprocess.run(cmd, capture_output=True, text=True).stdout.strip()
        except OSError:
            return "missing"
    libs = [os.path.realpath(run("gfortran", f"-print-file-name=lib{lib}.so"))
            for lib in ("blas", "lapack")]
    return "|".join([run("gfortran", "--version")] + libs)


def _hash(paths, root, extra=""):
    h = hashlib.sha256(extra.encode())
    for p in paths:
        p = Path(p)
        name = p.relative_to(root) if p.is_relative_to(root) else p.name
        h.update(str(name).encode() + b"\0")
        h.update(p.read_bytes())
    return h.hexdigest()[:16]


def _run(cmd, cwd, log):
    proc = subprocess.run(cmd, cwd=cwd, shell=True, capture_output=True, text=True)
    log.write(f"$ {cmd}\n{proc.stdout}{proc.stderr}\n")
    if proc.returncode != 0:
        raise BuildError(f"build failed: {cmd}\n{proc.stderr[-3000:]}")
    return proc.stdout


def unflagged_compiler_lines(make_output, flags, compiler="gfortran"):
    """The compiler lines (compile or link) in make_output that lack flags.compile.

    A line is a compiler line if its first word is compiler; it carries the
    flags if the words of flags.compile appear in it in order, together.
    """
    want = flags.compile.split()
    bad = []
    for line in make_output.splitlines():
        words = line.split()
        if not words or words[0] != compiler:
            continue
        if not any(words[i:i + len(want)] == want for i in range(len(words))):
            bad.append(line)
    return bad


def build_in(tmp, tl_root, program, param, flags, use_make, use_param, keep_tree=False):
    """Build program into tmp (legacy compile or out-of-tree make).

    In Makefile mode the tree is copied to tmp/tree/TensErLEED and removed
    after the build unless keep_tree."""
    with open(tmp / "build.log", "w") as log:
        if not use_make:
            if not use_param:
                raise BuildError(f"{tl_root} has neither TensErLEED/Makefile nor PARAM "
                                 f"includes in the {program} sources")
            comp, extra = _LEGACY[program]
            tl = tl_root / "TensErLEED"
            for d, f in comp + extra:
                shutil.copy(tl / d / f, tmp / f)
            shutil.copy(param, tmp / "PARAM")
            objs = []
            for _, f in comp:
                obj = Path(f).stem.replace(".", "_") + ".o"
                _run(f"gfortran {flags.compile} -o {obj} -c {f} {flags.link}", tmp, log)
                objs.append(obj)
            _run(f"gfortran {flags.compile} -o {program} {' '.join(objs)} {flags.link}",
                 tmp, log)
        else:
            # out of tree: make runs on a fresh copy, so the tree is never
            # written to; -B because the copy keeps mtimes, and objects that
            # an in-tree make left there (other flags) would look up to date
            copy = tmp / "tree" / "TensErLEED"
            tl = tl_root / "TensErLEED"
            shutil.copytree(tl, copy, symlinks=True,
                            ignore=lambda d, names: (set(PRODUCT_DIRS) & set(names)
                                                     if Path(d) == tl else set()))
            param_arg = f" PARAM={Path(param).resolve()}" if use_param else ""
            out = _run(f"{MAKE} -C {copy} {program} BUILDDIR={tmp} "
                       f"BINDIR={tmp} FC=gfortran FFLAGS='{flags.compile}' LDLIBS='{flags.link}'"
                       f"{param_arg}", tmp, log)
            # a recipe that drops $(FFLAGS) would build without the checks of
            # DEBUG while the debug tier passes
            bad = unflagged_compiler_lines(out, flags)
            if bad:
                raise BuildError(f"make ran the compiler without FFLAGS='{flags.compile}':\n"
                                 + "\n".join(bad))
            if not keep_tree:
                shutil.rmtree(tmp / "tree")


def _remove_stale_tmp_dirs():
    """Remove temporary build dirs left by processes that no longer run."""
    for d in CACHE.glob("*.tmp*"):
        pid = d.suffix[len(".tmp"):]
        if pid.isdigit() and not Path(f"/proc/{pid}").exists():
            shutil.rmtree(d, ignore_errors=True)


@contextlib.contextmanager
def _locked(name):
    """Hold an exclusive lock on <CACHE>.locks/<name>.lock (blocks until free).

    The lock files live beside the cache, not in it, and are never removed
    (removing a lock file another process waits on would break the lock)."""
    locks = CACHE.with_name(CACHE.name + ".locks")
    locks.mkdir(parents=True, exist_ok=True)
    with open(locks / f"{name}.lock", "a") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def cache_key(name, key_files, root, extra):
    """The hash of a cache entry: name, extra, toolchain() and the key_files
    (their paths relative to root and their contents)."""
    return _hash(key_files, root, f"{name}|{extra}|{toolchain()}")


def cached_dir(name, key_files, root, extra, fill):
    """The cache entry CACHE/<name>-<cache_key>/, filled by fill(directory) on first use.

    Concurrent processes fill an entry once: the fill holds a lock file, and
    processes waiting for it use the finished entry. fill writes into a
    temporary directory that is renamed to the entry only when fill returns,
    so a failed fill leaves no entry."""
    key = cache_key(name, key_files, root, extra)
    out = CACHE / f"{name}-{key}"
    if out.is_dir():
        return out
    with _locked(f"{name}-{key}"):
        if out.is_dir():  # filled by another process while we waited
            return out
        _remove_stale_tmp_dirs()
        tmp = CACHE / f"{name}-{key}.tmp{os.getpid()}"
        shutil.rmtree(tmp, ignore_errors=True)
        tmp.mkdir(parents=True)
        try:
            fill(tmp)
        except BaseException:
            shutil.rmtree(tmp, ignore_errors=True)
            raise
        tmp.rename(out)
    return out


def build_program(tl_root, program, param, flags):
    """Build program from tl_root (cached in CACHE/<program>-<key>/); return
    the executable's path."""
    tl_root = Path(tl_root)
    use_make = uses_makefile(tl_root)
    use_param = needs_param(tl_root, program)
    if use_param and (param is None or not Path(param).is_file()):
        raise BuildError(f"{program} includes PARAM but the run has no PARAM file")
    mode = MAKE if use_make else "legacy"
    extra = f"{flags}|{mode}|{'param' if use_param else 'noparam'}"

    def key_files():
        """The files of the cache key: the program's sources and PARAM if used."""
        return source_files(tl_root, program) + ([Path(param)] if use_param else [])
    root = tl_root / "TensErLEED"
    key = cache_key(program, key_files(), root, extra)

    def fill(tmp):
        """Build into tmp; on failure keep only the build log, as failed-<entry>.log."""
        try:
            build_in(tmp, tl_root, program, param, flags, use_make, use_param)
            if cache_key(program, key_files(), root, extra) != key:
                raise BuildError(f"the source tree {root} (or PARAM) "
                                 "changed during the build")
            if not executable(tmp, program).is_file():
                raise BuildError("no executable produced")
        except BaseException as err:
            failed_log = CACHE / f"failed-{program}-{key}.log"
            if (tmp / "build.log").is_file():
                shutil.copy(tmp / "build.log", failed_log)
            if isinstance(err, BuildError):
                raise BuildError(f"{err}\n(build log: {failed_log})") from err
            raise
    return executable(cached_dir(program, key_files(), root, extra, fill), program)
