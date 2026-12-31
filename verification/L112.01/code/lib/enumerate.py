"""All vectors of norm <= B of a positive definite integral quadratic form, by the enumeration that
cannot miss vectors (verify/enum_interval.c: interval arithmetic, exact norms at the leaves).

Used by verify/v1_min_L.py (F1; `interval`, `compile_enumerator`, `run_enumerator`), and to check that
PARI's qfminim, whose documentation does not guarantee completeness, has returned every short vector:
sage_tools/exact_qfminim.py calls `short_vectors` for the automorphisms of L_112 and the centralizer of SL_2(29) in Aut(L)
(sage_tools/centralizer.py).

The caller should pass a reasonably reduced Gram matrix (the running time depends on it, the
correctness does not). Only one of each pair +-x is returned.
"""
import hashlib
import itertools
import math
import os
import shutil
import subprocess
from fractions import Fraction

from . import exact, require

_SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "verify", "enum_interval.c")
_FLAGS = ["-O2", "-std=c11", "-fno-fast-math", "-ffp-contract=off"]

# The compiler used by compile_enumerator in this run, with the SHA-256 of the compiled source and of the executable
# (recorded by report.Report as "compiler"), or None.
COMPILED = None


def interval(q):
    """[nextbelow(f), nextabove(f)] for f = float(q) (nearest rounding), containing the rational q.
    """
    f = float(q)                                  # nearest rounding
    lo, hi = math.nextafter(f, -math.inf), math.nextafter(f, math.inf)
    require(lo <= q <= hi, f"interval does not contain {q}")
    return lo, hi


def c_compiler():
    """$CC if set, otherwise the first of cc, gcc, clang on the PATH (a clang-only system has no gcc).
    """
    if os.environ.get("CC"):
        return os.environ["CC"]
    for cc in ("cc", "gcc", "clang"):
        if shutil.which(cc):
            return cc
    raise RuntimeError("no C compiler found (set CC)")


def compile_enumerator(build_dir, force=False):
    """Compile verify/enum_interval.c into build_dir and return the executable. The file name contains a
    hash of the source, the compiler (resolved path and version) and the flags, so a cached executable is reused
    only for exactly the same source and compiler, and the recorded compiler is the one that built it; `force`
    recompiles anyway.
    """
    global COMPILED
    cc = c_compiler()
    try:
        version = subprocess.run([cc, "--version"], capture_output=True, text=True, timeout=60).stdout.splitlines()[0]
    except (OSError, subprocess.SubprocessError, IndexError):
        version = None
    COMPILED = {"command": cc, "path": shutil.which(cc), "version": version, "flags": _FLAGS}
    # Compile a copy of exactly the bytes that are hashed, so that the recorded hash is that of the compiled source.
    with open(_SRC, "rb") as f:
        src = f.read()
    src_sha = hashlib.sha256(src).hexdigest()
    h = hashlib.sha256(src)
    resolved = shutil.which(cc) or cc
    h.update("\0".join([resolved, os.path.realpath(resolved), version or ""] + _FLAGS).encode())
    exe = os.path.join(build_dir, "enum_interval-" + h.hexdigest()[:16])
    os.makedirs(build_dir, exist_ok=True)
    if force or not os.path.exists(exe):
        tmp = f"{exe}.{os.getpid()}.tmp"
        src_copy = tmp + ".c"
        with open(src_copy, "wb") as f:
            f.write(src)
        try:
            subprocess.run([cc] + _FLAGS + ["-o", tmp, src_copy, "-lm"], check=True)
        finally:
            os.remove(src_copy)
        os.replace(tmp, exe)
    with open(exe, "rb") as f:
        exe_sha = hashlib.sha256(f.read()).hexdigest()
    COMPILED.update({"source": os.path.relpath(_SRC, os.path.dirname(os.path.dirname(os.path.dirname(_SRC)))),
                     "source_sha256": src_sha, "executable_sha256": exe_sha})
    return exe


def enumerator_input(G, bound):
    """The input of enum_interval.c for the Gram matrix G and the radius `bound`: G and intervals
    containing the exact rational D_i and V_ij of G = V^T diag(D) V.
    """
    G = exact.to_int_matrix(G)
    n = len(G)
    D, V = exact.ldl_exact(G)
    lines = [f"{n} {int(bound)}"]
    lines += [" ".join(str(v) for v in row) for row in G]
    for d in D:
        lo, hi = interval(d)
        lines.append(f"{lo.hex()} {hi.hex()}")      # exact in C (scanf "%lf" reads hexadecimal floats)
    for i in range(n):
        for j in range(i + 1, n):
            lo, hi = interval(V[i][j])
            lines.append(f"{lo.hex()} {hi.hex()}")
    return "\n".join(lines) + "\n"


def run_enumerator(exe, G, bound, max_print=5):
    """Run the enumerator; returns a dict with "counts" {norm: number of nonzero vectors (both signs)},
    "vectors" [(x, norm)] (one of each +-pair, at most max_print), "nodes" and "leaves".
    Checks that the enumerator finished and that no leaf of norm <= bound fell outside its table.
    """
    proc = subprocess.run([exe, str(max_print)], input=enumerator_input(G, bound),
                          stdout=subprocess.PIPE, text=True, check=True)
    res = {"counts": {}, "vectors": [], "nodes": None, "leaves": None, "untabulated": None}
    for line in proc.stdout.splitlines():
        if line.startswith("vector of norm"):
            head, coords = line.split(":")
            res["vectors"].append(([int(t) for t in coords.split()], int(head.split()[-1])))
        elif line.startswith("nodes"):
            parts = line.split()
            res["nodes"], res["leaves"] = int(parts[1]), int(parts[3])
        elif line.startswith("nonzero vectors of norm"):
            q, c = line[len("nonzero vectors of norm "):].split(":")
            res["counts"][int(q)] = int(c)
        elif line.startswith("untabulated"):
            res["untabulated"] = int(line.split(":")[1])
    require(proc.stdout.rstrip().endswith("done"), "enumerator did not finish")
    require(res["untabulated"] == 0, f"{res['untabulated']} vectors of norm <= {bound} outside the table of the enumerator")
    return res


def short_vectors(G, bound, build_dir, max_vectors=10 ** 7):
    """[(x, norm)] for all nonzero x (one of each +-pair) with x G x^T <= bound; G is a list of lists of
    integers (or an integer array). Returns also the number of enumeration nodes.
    """
    res = run_enumerator(compile_enumerator(build_dir), G, bound, max_vectors)
    total = sum(res["counts"].values()) // 2
    require(len(res["vectors"]) == total, "more vectors than max_vectors")
    return res["vectors"], res["nodes"]


def exhaustive_short_vectors(G, bound):
    """All nonzero x with x G x^T <= bound, one of each +-pair (the last nonzero coordinate positive), by
    exhaustive search in the box |x_i| <= sqrt(bound (G^-1)_ii) (Cauchy-Schwarz), with (G^-1)_ii computed
    exactly. Integer arithmetic only; for small dimensions (the box has prod (2 b_i + 1) points).
    """
    G = exact.to_int_matrix(G)
    n = len(G)
    D, V = exact.ldl_exact(G)                         # G = V^T diag(D) V, V unit upper triangular
    # (G^-1)_ii = sum_k (V^-1)_ik^2 / D_k, with V^-1 computed by back substitution over the rationals.
    Vinv = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for j in range(n):
        for i in range(j - 1, -1, -1):
            Vinv[i][j] = -sum(V[i][k] * Vinv[k][j] for k in range(i + 1, j + 1))
    box = []
    for i in range(n):
        gii = sum(Vinv[i][k] ** 2 / D[k] for k in range(n))
        box.append(math.isqrt(int(bound * gii)) + 1)
    out = []
    for x in itertools.product(*[range(-b, b + 1) for b in box]):
        if not any(x):
            continue
        last = next(v for v in reversed(x) if v)
        if last < 0:
            continue
        q = sum(x[i] * G[i][j] * x[j] for i in range(n) for j in range(n))
        if q <= bound:
            out.append((tuple(x), q))
    return sorted(out)


def random_forms_mismatches(exe, trials=60, seed=7):
    """Compare the enumerator with exhaustive search on `trials` random positive definite forms
    G = B B^T + I (dimension 2-5, entries of B in -3..3, radius 1-14), whose short vectors include vectors of
    norm exactly equal to the radius. Returns (number of forms on which they differ, number of +- pairs found,
    number of them of norm equal to the radius).
    """
    import numpy as np
    rng = np.random.default_rng(seed)
    bad = found = on_boundary = 0
    for _ in range(trials):
        n = int(rng.integers(2, 6))
        B = rng.integers(-3, 4, size=(n, n))
        G = (B @ B.T + np.eye(n, dtype=np.int64)).tolist()
        bound = int(rng.integers(1, 15))
        exp = exhaustive_short_vectors(G, bound)
        res = run_enumerator(exe, G, bound, max_print=10 ** 6)
        canon = lambda x: x if next(v for v in reversed(x) if v) > 0 else tuple(-v for v in x)  # noqa: E731
        got = sorted((canon(tuple(x)), q) for x, q in res["vectors"])
        bad += got != exp
        found += len(exp)
        on_boundary += sum(q == bound for _, q in exp)
    return bad, found, on_boundary


def skewed_basis_mismatches(exe, G, bound, expected, trials=5, seed=5, steps=40, c=2):
    """Run the enumerator on U G U^T for `trials` random unimodular U (products of `steps` elementary row
    operations with multipliers in -c..c) and count the bases for which the numbers of vectors by norm differ
    from `expected`. The entries of U G U^T are large, so the rounding of the floating-point bounds matters:
    with G = E_8 and radius 4 this detects the removal of the outward rounding from the enumerator, which the
    lattice controls in a reduced basis do not.
    """
    import numpy as np
    rng = np.random.default_rng(seed)
    G = np.asarray(exact.to_int_matrix(G), dtype=np.int64)
    n = len(G)
    bad = 0
    for _ in range(trials):
        U = np.eye(n, dtype=np.int64)
        for _ in range(steps):
            i, j = rng.choice(n, 2, replace=False)
            U[i] += int(rng.integers(-c, c + 1)) * U[j]
        Gs = exact.i64_matmul(exact.i64_matmul(U, G), U.T)
        bad += run_enumerator(exe, Gs, bound)["counts"] != expected
    return bad
