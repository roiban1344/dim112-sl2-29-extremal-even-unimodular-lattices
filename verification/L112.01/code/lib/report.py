"""Uniform reporting for the scripts: every check is printed as [ok]/[FAIL] and collected
into a JSON file out/<step>.json together with the software versions and the run time.

The JSON file never shows a stale result: an existing out/<step>.json is deleted when the
Report is created, and if the script ends without calling finish() (an uncaught exception such
as a hash mismatch or a failed guard, KeyboardInterrupt, sys.exit), the file is written at exit
with "passed": false and the error. The exit code is not changed (1 for a failed check or an
uncaught exception). The exit code remains the primary verdict; the JSON is the record.

Format of out/<step>.json (FORMAT = 2; the keys are described in code/README.md, "The JSON records"):
  format, step, passed, error, checks [{check, ok}], values {label: value}, seconds, finished, arguments,
  code {git, files {path: SHA-256 when loaded}}, inputs {path: SHA-256}, python, numpy, blas, platform,
  compiler (only if the enumerator was compiled; with the SHA-256 of its source and executable),
  certificate_hashes (only with --hashes). A source file of code/ edited during the run makes the run fail.
"""
import atexit
import hashlib
import importlib.machinery
import json
import os
import platform
import subprocess
import sys
import time

try:  # numpy is optional here (v2_theta.py runs without it)
    import numpy as np
except ImportError:
    np = None

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CODE_DIR = os.path.join(ROOT, "code")
DEFAULT_OUT = os.path.join(ROOT, "out")
FORMAT = 2        


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# SHA-256 of every source file under code/ that this process has loaded, taken when the module is loaded (or, for
# modules loaded before this file, when this file is imported). finish() records these values, which describe the
# code that ran, and fails the run if a file has changed since.
_CODE_HASHES = {}


def _note_source(path):
    path = os.path.abspath(path)
    if path not in _CODE_HASHES and path.startswith(CODE_DIR + os.sep) and os.path.isfile(path):
        _CODE_HASHES[path] = _sha256(path)


def _note_loaded_modules():
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if f and f.endswith(".py"):
            _note_source(f)


_exec_module = importlib.machinery.SourceFileLoader.exec_module


def _exec_module_noting_source(loader, module):
    # Every later import of a source file passes here: hash the file as it is loaded.
    _note_source(loader.path)
    return _exec_module(loader, module)


importlib.machinery.SourceFileLoader.exec_module = _exec_module_noting_source
_note_loaded_modules()


def code_files():
    """{path relative to the repository root: SHA-256 when loaded} of the running script and of every module under
    code/ that it has loaded (lib/, sage_tools/ and so on).
    """
    _note_loaded_modules()
    return {os.path.relpath(f, ROOT): h for f, h in sorted(_CODE_HASHES.items())}


def changed_code_files():
    """The loaded source files whose content differs now from when they were loaded (edited during the run).
    """
    return sorted(os.path.relpath(f, ROOT) for f, h in _CODE_HASHES.items()
                  if not os.path.isfile(f) or _sha256(f) != h)


def git_version():
    """`git describe --always --dirty` of this repository, or None (no git, no .git as in the container
    images, or the code is a copy inside another repository).
    """
    try:
        top = subprocess.run(["git", "-C", ROOT, "rev-parse", "--show-toplevel"], capture_output=True, text=True, timeout=20)
        if top.returncode != 0 or os.path.realpath(top.stdout.strip()) != os.path.realpath(ROOT):
            return None
        d = subprocess.run(["git", "-C", ROOT, "describe", "--always", "--dirty"], capture_output=True, text=True, timeout=20)
        return (d.stdout.strip() or None) if d.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def blas_info():
    """Name and version of the BLAS that numpy was built against (numpy.show_config), or None.
    """
    try:
        b = np.show_config(mode="dicts")["Build Dependencies"]["blas"]
        return {k: b.get(k) for k in ("name", "version", "openblas configuration") if k in b}
    except Exception:  # noqa: BLE001  (numpy without numpy.show_config(mode=...), or another layout)
        return None


def _plain(o):
    """JSON fallback for numpy/Sage numbers: integers as int, everything else as str.
    """
    try:
        if int(o) == o:
            return int(o)
    except (TypeError, ValueError):
        pass
    return str(o)


def load_result(step, out_dir=None):
    """The JSON written by an earlier step (dict), or None if there is none.
    """
    path = os.path.join(out_dir or DEFAULT_OUT, step + ".json")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return json.load(f)


def load_output_of(rep, step, name, input_hashes):
    """Load out/<name> (.npy) written by an earlier step, after checking with rep.check that the JSON of
    that step says "passed", records the same SHA-256 for the file ("SHA-256 of out/<name>") and the
    same SHA-256 of its inputs ("SHA-256 of the inputs" == input_hashes).
    """
    path = os.path.join(rep.out_dir, name)
    res = load_result(step, rep.out_dir)
    if res is None or not os.path.exists(path):
        rep.log(f"out/{step}.json or out/{name} is missing: run {step} first")
    rep.check(f"out/{step}.json records a passed run", res is not None and res.get("passed") is True)
    values = res["values"]
    rep.check(f"out/{step}.json was made from the same certificate files", values.get("SHA-256 of the inputs") == input_hashes)
    h = hashlib.sha256()
    if os.path.exists(path):
        with open(path, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
    rep.check(f"out/{name} has the SHA-256 recorded by {step}",
              os.path.exists(path) and values.get(f"SHA-256 of out/{name}") == h.hexdigest())
    # The code that produced the file (the script and the modules it loaded) must be the code of this checkout.
    recorded = (res.get("code") or {}).get("files") or {}
    current = {f: (_sha256(os.path.join(ROOT, f)) if os.path.isfile(os.path.join(ROOT, f)) else None) for f in recorded}
    for f in sorted(recorded):
        if current[f] != recorded[f]:
            rep.log(f"  {f} has changed since {step} was run")
    rep.check(f"out/{step}.json was made by the same code ({len(recorded)} files, SHA-256)",
              len(recorded) > 0 and current == recorded)
    return np.load(path, allow_pickle=False)


class Report:
    def __init__(self, step, out_dir=None):
        self.step = step
        self.out_dir = out_dir or DEFAULT_OUT
        self.t0 = time.time()
        self.checks = []
        self.values = {}
        self.failed = False
        self.finished = False
        self._exiting = False
        self.error = None
        # Remove a result of an earlier run, so that a crash cannot leave it in place.
        try:
            os.remove(self.path)
        except FileNotFoundError:
            pass
        if not __debug__:
            # Refuse a run under -O (see lib/__init__.py), after removing the old result, and record why.
            from . import OPTIMIZED_MESSAGE
            self.failed = True
            self.error = "refused: python -O / PYTHONOPTIMIZE"
            self.finish()
            print(OPTIMIZED_MESSAGE, file=sys.stderr)
            sys.exit(1)
        self._previous_hook = sys.excepthook
        sys.excepthook = self._excepthook
        atexit.register(self._at_exit)

    @property
    def path(self):
        return os.path.join(self.out_dir, self.step + ".json")

    def _excepthook(self, typ, value, tb):
        # Remember the uncaught exception for the JSON, then print the traceback as usual.
        self.error = f"{typ.__name__}: {value}"
        self._previous_hook(typ, value, tb)

    def _at_exit(self):
        self._exiting = True
        if not self.finished:
            self.failed = True
            if self.error is None:
                self.error = "exited without calling finish()"
            self.finish()

    def log(self, *args):
        print(f"[{time.time() - self.t0:8.1f} s]", *args, flush=True)

    def check(self, label, ok, stop=True):
        """Record a yes/no check; by default stop at the first failure.
        """
        ok = bool(ok)
        self.checks.append({"check": label, "ok": ok})
        self.log("[ok]  " if ok else "[FAIL]", label)
        if not ok:
            self.failed = True
            if stop:
                self.finish()
                sys.exit(1)

    def value(self, key, v):
        """Record a computed value (number, list, ...)."""
        self.values[key] = v
        self.log(f"{key} = {v}")

    def finish(self):
        self.finished = True
        os.makedirs(self.out_dir, exist_ok=True)
        data = sys.modules.get(__package__ + ".data")
        files = code_files()
        enum = sys.modules.get(__package__ + ".enumerate")
        if enum is not None and enum.COMPILED:
            files[enum.COMPILED["source"]] = enum.COMPILED["source_sha256"]
        # A source file edited during the run: the record would not describe the code that ran, so the run fails.
        changed = changed_code_files()
        if changed:
            self.failed = True
            msg = "source files changed during the run: " + ", ".join(changed)
            self.error = msg if self.error is None else f"{self.error}; {msg}"
        result = {
            "format": FORMAT,
            "step": self.step,
            "passed": not self.failed,
            "error": self.error,
            "checks": self.checks,
            "values": self.values,
            "seconds": round(time.time() - self.t0, 1),
            "finished": time.strftime("%Y-%m-%d %H:%M:%S %z"),
            "arguments": sys.argv[1:],
            "code": {"git": git_version(), "files": files},
            "inputs": dict(sorted(data.CHECKED_INPUTS.items())) if data is not None else {},
            "python": platform.python_version(),
            "numpy": np.__version__ if np is not None else None,
            "blas": blas_info() if np is not None else None,
            "platform": platform.platform(),
        }
        # The C compiler and the compiled source and executable of the enumerator (v1 and the users of lib.enumerate).
        if enum is not None and enum.COMPILED:
            result["compiler"] = enum.COMPILED
        # Certificate files checked against a list of hashes other than certificates/SHA256SUMS (--hashes).
        certs = sys.modules.get(__package__ + ".certs")
        if certs is not None and certs.HASHES_FILE != certs.DEFAULT_HASHES:
            result["certificate_hashes"] = certs.HASHES_FILE
        path = self.path
        tmp = path + ".tmp"
        with open(tmp, "w") as f:
            json.dump(result, f, indent=1, default=_plain)
            f.write("\n")
        os.replace(tmp, path)
        self.log(("PASSED" if not self.failed else "FAILED") + f": {self.step} -> {path}")
        if changed and not self._exiting:
            # The exit code is the primary verdict, so an edited source fails it too.
            sys.exit(1)
