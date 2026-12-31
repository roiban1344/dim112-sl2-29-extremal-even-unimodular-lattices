"""Regression test of the input of fiber_iv.c: a vector exactly on the bound is lost if the centre is rounded first.

  python3 test_fiber_iv.py        (a few seconds; environment as in ../README.md)

G = [[36,12],[12,36]] + 36 I_38, centre c/174 with c = (-87,-58,0,...), limit 10: y = (1,0,...) has q(y) = 10 exactly.
With the centre computed from coefficients rounded to 2^-40 the interval sent to
the driver does not contain the true centre, and the vector is not found; with the exact rational centre it is.
"""
import subprocess
import numpy as np
from sage.all import QQ, ZZ, block_diagonal_matrix, identity_matrix, matrix
from fiber_driver import FastInput, compile_fast
from lib.enumerate import interval
from lib.exact import ldl_exact

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")

G = block_diagonal_matrix(matrix(ZZ, [[36, 12], [12, 36]]), 36*identity_matrix(ZZ, 38))
D, V = ldl_exact(G.rows())
D, V = [QQ(x) for x in D], matrix(QQ, V)
c = [-87, -58] + [0]*38
col, d = [-22, -18] + [0]*38, 18
exact = (matrix(QQ, [c])/174*V.transpose()).list()
rounded = ((np.array([c])@np.array([[(x*2**40).round() for x in r] for r in V.rows()], dtype=np.int64).T)/(174*2**40))[0]
assert (matrix(QQ, [c])/174*G).list() == col and 1 + sum(a*e*e for a, e in zip(D, exact)) == d
assert not interval(QQ(rounded[0]))[0] <= exact[0] <= interval(QQ(rounded[0]))[1]
f = FastInput(G, D, V)
found = []
for e in (rounded, exact):
    out = subprocess.run([str(compile_fast())], input='\n'.join(f.prefix + f.lines(10, col, d, e)) + '\n',
                         text=True, capture_output=True, check=True).stdout.splitlines()
    found.append([l for l in out if l.startswith('vector')])
print('rounded centre:', len(found[0]), 'vectors; exact centre:', len(found[1]), 'vectors')
assert len(found[1]) == 1 and found[1][0].split(':')[1].split()[:2] == ['1', '0']
print('TEST PASSED')
