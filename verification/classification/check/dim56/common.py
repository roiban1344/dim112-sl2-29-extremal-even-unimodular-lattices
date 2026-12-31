"""Shared by the programs of this directory. They refuse to run under python -O and exit with status 1 on failure."""
import os, sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))       # root of the repository
WB2 = os.path.join(ROOT, 'verification', 'classification', 'construction', 'W_b2')
ENUM = os.path.join(ROOT, 'verification', 'wb2-minimum', 'enumeration')
L56 = os.path.join(ROOT, 'verification', 'L112.01', 'construction')
DATA = os.path.join(HERE, 'data'); RES = os.path.join(HERE, 'results')
n = 56
TOTAL = 15590400   # vectors of norm 6 of an extremal lattice of dimension 56 (theta series)

def rd(p):
    return [list(map(int, l.split())) for l in open(p) if l.strip() and not l.startswith('#')]

def fail(msg):
    print("FAIL:", msg, flush=True); sys.exit(1)

def require(c, msg):
    if not c: fail(msg)

def bkz(G, block=24, scale=30):
    """An integral matrix U (row vectors) from BKZ; the caller checks that det U = +-1."""
    import numpy as np
    from fpylll import BKZ, GSO, LLL, IntegerMatrix
    from fpylll.algorithms.bkz2 import BKZReduction
    m = len(G)
    C = np.linalg.cholesky(np.asarray(G, dtype=float))
    A = IntegerMatrix.from_matrix([[int(round(v * 2 ** scale)) for v in row] for row in C])
    U = IntegerMatrix.identity(m)
    M = GSO.Mat(A, U=U, float_type="mpfr"); LLL.Reduction(M)()
    BKZReduction(M)(BKZ.Param(block, max_loops=4, flags=BKZ.MAX_LOOPS | BKZ.AUTO_ABORT))
    return np.array([[U[i, j] for j in range(m)] for i in range(m)], dtype=np.int64)

def unimodular_inverse(pari, U):
    """The inverse of the integral matrix U; checks det U = +-1."""
    import numpy as np
    m = len(U)
    P = pari.matrix(m, m, [int(x) for x in np.asarray(U).flatten()])
    require(abs(int(pari.matdet(P))) == 1, "transformation is not unimodular")
    Q = P ** -1
    return np.array([[int(Q[i, j]) for j in range(m)] for i in range(m)], dtype=np.int64)
