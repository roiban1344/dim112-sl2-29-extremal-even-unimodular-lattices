"""Check that the 18,416 stored representatives cover the norm-four shell of H T (paper, proof of Proposition n6, m = 4).

  python3 check_fixed_shell.py ../../classification      (about a minute; environment as in ../README.md)

The shell is enumerated from the exact Gram matrix, and the orbits of the stored representatives under
{+-1, +-a^7} x {1, J} are expanded: they must be pairwise disjoint and fill the shell.  The numbers of representatives
with each positive fixed weight f, and the six ranges of the paper, are printed as well.
"""
from collections import Counter
from pathlib import Path
import sys
import numpy as np
from sage.all import ZZ, block_diagonal_matrix, identity_matrix, load, matrix
from check_inputs import load_matrix
from involutive_neighbor_check import reduce
from lib.enumerate import short_vectors
from involutive_six_equal import prepare

if not __debug__:
    sys.exit("assertions are needed: run without -O")

A = load_matrix(Path(sys.argv[1])/'lattices/L112.15/generators.txt')[:112]
N, G, H, (F0, F1), (W0, W1), _, _, T, D, data, p, keys, orders = prepare()
fixed, _ = load('involutive-neighbors/fixed-signed-coordinates-0-4.sobj')
A7 = (N*A*N.inverse()).change_ring(ZZ)**7
W = W0.stack(W1)
J = W.inverse()*block_diagonal_matrix(identity_matrix(ZZ, 56), -identity_matrix(ZZ, 56))*W
Z = (H*N.inverse()).change_ring(ZZ)
assert (Z*T).hermite_form(include_zero_rows=False) == fixed.hermite_form(include_zero_rows=False)
assert A7*G*A7.transpose() == G and J*G*J.transpose() == G and A7*T == T*A7 and J*T == T*J
assert (Z*A7*Z.inverse()).denominator() == 1            # a^7 preserves H; J need not
F = (fixed*G*fixed.transpose()/3).change_ring(ZZ)
U, reduced = reduce(F, 24)
assert abs(U.det()) == 1 and reduced == U*F*U.transpose() and F.det() == 1
half, nodes = short_vectors(reduced.rows(), 4, str(Path('build-orbit').resolve()))
assert all(q == 4 for _, q in half)
rows = np.array([x for x, _ in half], dtype=np.int64)@np.array(U.rows(), dtype=np.int64)
shell = {r.tobytes() for r in rows} | {(-r).tobytes() for r in rows}
assert len(shell) == 2*len(half)
print('norm-four shell of H T:', len(shell), 'vectors,', nodes, 'nodes')
act = [np.array(fixed.solve_left(fixed*g).change_ring(ZZ).rows(), dtype=np.int64) for g in (A7, J)]
images = [data, data@act[0]]
images += [x@act[1] for x in images]
images += [-x for x in images]
seen, sizes = set(), Counter()
for j in range(len(data)):
    orbit = {np.ascontiguousarray(x[j]).tobytes() for x in images}
    assert orbit <= shell and not orbit & seen, j
    seen |= orbit
    sizes[len(orbit)] += 1
assert seen == shell
print('representatives', len(data), 'orbit sizes', dict(sizes), ': disjoint and equal to the shell')
prefix = set(orders[0][:7056])
print('fixed weights', dict(sorted(Counter(map(int, p)).items())))
part = Counter('f=0,8' if f in (0, 8) else 'f=2,3' if f <= 3 else 'prefix' if j in prefix else
               'list 0' if f > 4 else f'list {2 + j % 2}' for j, f in enumerate(p))
print('ranges', dict(part), 'sum', sum(part.values()))
assert part == {'f=0,8': 112, 'f=2,3': 5504, 'prefix': 4917, 'list 0': 3440, 'list 2': 2210, 'list 3': 2233}
print('FIXED SHELL COVERED')
