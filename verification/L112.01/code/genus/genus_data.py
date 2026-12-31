"""Constants and file handling of genus.py (numpy only)."""
import os
import sys
from fractions import Fraction

for d in ("..", "../sage_tools", "../genus", "../automorphisms"):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), d))

from lib import certs, data, require  # noqa: E402

N = 56
NX = 2 * N
NCLASS = 8
MASS = Fraction(157, 640)                         # 2^{-4} |zeta_K(-1) zeta_K(-3)|, K = Q(sqrt 29)
PRIMES = (2, 3, 5, 7, 29)                         # the primes dividing |SL_2(29)| = 2^3 3 5 7 29
# Labels of the classes: (|U(Lambda)|, number of +-pairs of vectors of Tr trd h = 2, 4, ..., 14).
LABELS = {
    0: (1152, (0, 24, 0, 312, 0, 672, 0)),        # L + L
    1: (12, (0, 0, 0, 12, 0, 192, 48)),           # L112.02
    2: (288, (0, 0, 0, 48, 0, 72, 144)),          # L~ + L~
    3: (24, (0, 0, 0, 24, 0, 144, 96)),
    4: (24, (0, 0, 0, 36, 0, 168, 0)),
    5: (20, (0, 0, 0, 0, 0, 180, 120)),
    6: (288, (0, 12, 0, 36, 0, 660, 72)),         # L + L~
    7: (48, (0, 0, 0, 0, 0, 216, 48)),            # L112.01
}
# What is known about the minimum of each class. The witnesses of norm 8 are checked by check; the minima of classes 1 and 7
# are proved elsewhere.
STATUS = {0: "orthogonal sum L + L, min 6", 1: "L112.02, min 10 (classification/certificates/L112.02/)",
          2: "orthogonal sum L~ + L~, min 6", 3: "min <= 8 (norm-8 witness)", 4: "min <= 8 (norm-8 witness)",
          5: "min <= 8 (norm-8 witness)", 6: "orthogonal sum L + L~, min 6", 7: "L112.01, min 10 (code/verify/)"}
WITNESS_CLASSES = (3, 4, 5)

CLASSES_FILE = "genus_classes.txt"
WITNESS_FILE = "genus_witnesses.txt"
ISO7_FILE = "genus_isometry_7_L112.txt"


def gram_file(j):
    return f"genus_class_{j}.txt"


def basis_file(j):
    return f"genus_basis_{j}.txt"


def gdir(out_dir):
    d = os.path.join(out_dir, "genus")
    os.makedirs(d, exist_ok=True)
    return d


def dest_dir(a, rep):
    """Directory where enum writes genus_classes.txt: --dest, by default out/genus/
    (next to lambda.txt). The distributed files in certificates/ are replaced only when --dest names that directory.
    """
    d = a.dest or gdir(rep.out_dir)
    os.makedirs(d, exist_ok=True)
    return d


def compare_with_distributed(name, a, rep, canonical=False):
    """Compare a file just written with the distributed one: identical bytes, the same integers (only comment lines
    differ), or different. A difference is not an error in general . With
    canonical=True the integers are a canonical invariant (genus_classes.txt: the labels do not depend on the walk)
    and must agree.
    """
    cdir = a.certificates or certs.DEFAULT_DIR
    new = os.path.join(dest_dir(a, rep), name)
    dist = os.path.join(cdir, name)
    if os.path.realpath(new) == os.path.realpath(dist):
        rep.log(f"{name}: written into the distributed directory {cdir}; update {cdir}/SHA256SUMS")
        return
    if not os.path.exists(dist):
        rep.value(f"{name}: compared with the distributed file", "no distributed file")
        return
    dist = certs.path_checked(name, cdir)
    with open(new, "rb") as f1, open(dist, "rb") as f2:
        same_bytes = f1.read() == f2.read()
    vn, vd = data.read_integers(new), data.read_integers(dist)
    same_ints = vn.shape == vd.shape and bool((vn == vd).all())
    verdict = ("identical" if same_bytes else "the same integers (comment lines differ)" if same_ints else "different" if canonical
               else "different (allowed: another walk, enumeration order or embedding; check verifies the distributed file)")
    rep.value(f"{name}: written to {new}; compared with the distributed file", verdict)
    if canonical:
        rep.check(f"{name}: the same integers as the distributed file (canonical labels)", same_ints)


def read_basis(j, cdir, path=None):
    """(d, D) from certificates/genus_basis_<j>.txt (or from path)."""
    v = data.read_integers(path or certs.path_checked(basis_file(j), cdir))
    require(v.size == 1 + NX * NX, basis_file(j))
    return int(v[0]), v[1:].reshape(NX, NX)
