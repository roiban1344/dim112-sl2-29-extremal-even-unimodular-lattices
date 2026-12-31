"""Type W_a^2: from the enumeration of the 8 genus classes to their short vectors and to L112.01 and L112.02 (rows A03-A07).

usage: python3 check/wa2/link_classes.py     (from verification/classification; about 1 minute; python3 with Sage)

PACKAGE is the directory verification/L112.01, or the argument if one is given.  First, in PACKAGE:
  python3 code/genus/lattices.py && python3 code/genus/genus.py enum       (about 10 minutes)
These write the 8 classes Lambda_j into PACKAGE/out.  Here, for each j:
- the Gram matrix of the 112-dimensional lattice X_j is rebuilt from Lambda_j and equals certificates/genus_class_j.txt
  (if another version of the reduction gives another basis, this comparison fails although the class may be the same);
- j = 0, 2, 6: a vector of norm 6 is found in the lattice fixed by an automorphism of order 3 and checked;
- j = 3, 4, 5: the vector of certificates/genus_witnesses.txt has norm 8;
- j = 1: genus_class_1.txt is the Gram matrix of L112.02;
- j = 7: certificates/genus_isometry_7_L112.txt and construction/reduction.txt give an isometry between X_7 and L112.01.
The Gram matrices in classification/Wa2/gram/ are other bases of the same classes, with their own vectors and isometries
(classification/check.py); this script does not use them.
"""
import sys
from pathlib import Path

if not __debug__:
    sys.exit("assertions are needed: run without -O")
ROOT = Path(__file__).resolve().parents[2]
PKG = (Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent/"L112.01").resolve()
sys.path.insert(0, str(PKG/"code/genus"))
from genus_steps import Genus, load_lambdas  # noqa: E402
from sage.all import ZZ, block_diagonal_matrix, matrix, pari  # noqa: E402


def read(p):
    return matrix(ZZ, [[int(t) for t in l.split()] for l in open(p) if l.strip() and l[0] != "#"])


witness = {r[0]: matrix(ZZ, [r[1:]]) for r in read(PKG/"certificates/genus_witnesses.txt").rows()}
S = Genus(str(PKG/"out"))
classes = load_lambdas(str(PKG/"out"))
assert len(classes) == 8
for j, C in enumerate(classes):
    B, G = S.build_X(C)
    assert G == read(PKG/f"certificates/genus_class_{j}.txt"), j
    assert G.is_symmetric() and G.det() == 1 and all(G[i, i] % 2 == 0 for i in range(112))
    text = f"class {j}: Gram matrix rebuilt from the enumeration = genus_class_{j}.txt; "
    if j in (0, 2, 6):
        a = S.Z*S.W
        if a**3 != 1:
            a = -a
        assert a**3 == 1 and a != 1
        s = (B*block_diagonal_matrix([a, a])*B.inverse()).change_ring(ZZ)
        assert s*G*s.transpose() == G and s**3 == 1 and s != 1
        K = (s - 1).left_kernel().basis_matrix()        # over Z: the full fixed lattice
        U = pari(K*G*K.transpose()).qflllgram().mattranspose().sage().change_ring(ZZ)
        V = U*K
        v = matrix(ZZ, [pari(V*G*V.transpose()).qfminim(6, 2)[2].sage().column(0)])*V
        assert (v*G*v.transpose())[0, 0] == 6
        text += f"vector of norm 6 in a fixed lattice of rank {K.nrows()}"
    elif j in (3, 4, 5):
        v = witness[j]
        assert (v*G*v.transpose())[0, 0] == 8
        text += "stored vector of norm 8"
    elif j == 1:
        assert G == read(ROOT/"lattices/L112.02/gram.txt")
        text += "equal to the Gram matrix of L112.02"
    else:
        U = read(PKG/"construction/reduction.txt")
        assert abs(U.det()) == 1
        M = read(PKG/"certificates/genus_isometry_7_L112.txt")*U.inverse()
        assert M.denominator() == 1 and abs(M.det()) == 1
        assert M*read(ROOT/"lattices/L112.01/gram.txt")*M.transpose() == G
        text += "isometric to L112.01"
    print(text, flush=True)
print("ALL CLASSES LINKED")
