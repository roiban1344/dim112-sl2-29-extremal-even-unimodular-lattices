"""The number of vectors of norm 8 in K_s, without assuming that the theta series of K_s is Fricke invariant.

K_s is the parity kernel in the signed lattice L_s (paper, Section 11): the y in L_s with y M_s = 0 mod 2 for the
fourteen mask columns M_s.  With the form N = q/2, K_s is even of level 2 and determinant 2^28: N is even on K_s and
2 N^{-1} is even integral (checked below).  Hence theta_K(tau) = sum_{y in K} q^{N(y)/2} lies in M_28(Gamma_0(2)),
which has dimension 8 and basis A^i B^(7-i), i = 0..7, with A = eta(tau)^16/eta(2 tau)^8 = 1 - 16 q + ...,
B = eta(2 tau)^16/eta(tau)^8 = q + 8 q^2 + ....  The Fricke involution W maps A to 64 B and B to A/64 in weight 4,
and maps theta_K to theta of sqrt(2) K^#, i.e. sum_{z in K^#} q^{N(z)}.  A form of weight 28 on Gamma_0(2) has 7 zeros
(valence formula), so theta_K is determined by its coefficients of q^0..q^3 at infinity (the vectors of K with
N <= 6) together with the coefficients of q^0..q^3 of theta_K | W (the vectors of K^# with N <= 3, i.e. 2N <= 6).

Usage:
  python3 parity_eight_theta.py prepare OUTDIR       writes OUTDIR/{K,Kd}{0,1}-6.in for enumerate (mode N, R = 6);
                                                    K: Gram of N on K_s; Kd: Gram of 2N on K_s^#
  enumerate N OUTDIR/K0-6.in 2 0 1 > OUTDIR/K0-6.out    (and the same for K1, Kd0, Kd1)
  python3 parity_eight_theta.py count OUTDIR         reads the four outputs and prints the predicted A_8(K_s)
enumerate is built from wb2-minimum/enumeration/enumerate.c (interval arithmetic, cannot miss a vector).
"""
import json
import sys
import types
from collections import Counter
from fractions import Fraction
from pathlib import Path

if not __debug__:
    sys.exit("assertions are needed: run without -O")

HERE = Path(__file__).resolve().parent
VER = HERE.parents[1]
BRIDGE = VER/'classification/certificates/L112.15/matrices/fixed-gram-bridge.json'
PREPARE = VER/'wb2-minimum/enumeration/prepare.py'
RECORDED = {0: 2258256, 1: 2252208}   # sizes of the stored norm-8 inventories (shell-data.tsv)
n = 56


def kernel_basis(M):
    """A basis of {y in Z^n : y M = 0 mod 2}: one vector per free column of the row reduction, and 2 e_p per pivot."""
    A = [[M[i][j] % 2 for i in range(n)] for j in range(len(M[0]))]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c]), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        for i in range(len(A)):
            if i != r and A[i][c]:
                A[i] = [(x + y) % 2 for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    assert len(piv) == 14
    basis = []
    for f in (c for c in range(n) if c not in piv):
        v = [0]*n
        v[f] = 1
        for i, pc in enumerate(piv):
            if A[i][f]:
                v[pc] = 1
        basis.append(v)
    basis += [[2*(i == p) for i in range(n)] for p in piv]
    for v in basis:
        assert all(sum(v[i]*M[i][j] for i in range(n)) % 2 == 0 for j in range(14))
    return basis


def inverse(G):
    A = [[Fraction(G[i][j]) for j in range(n)] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0)
        A[c], A[p] = A[p], A[c]
        A[c] = [x/A[c][c] for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f*y for x, y in zip(A[i], A[c])]
    return [row[n:] for row in A]


def det(G):
    A = [[Fraction(x) for x in r] for r in G]
    d = Fraction(1)
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for i in range(c + 1, n):
            f = A[i][c]/A[c][c]
            if f:
                A[i] = [x - f*y for x, y in zip(A[i], A[c])]
    return d


def grams(side):
    e = json.load(open(BRIDGE))['signed'][side]
    F, M = e['form'], e['masks']
    assert det(F) == 1
    B = kernel_basis(M)
    G = [[sum(B[i][k]*F[k][l]*B[j][l] for k in range(n) for l in range(n)) for j in range(n)] for i in range(n)]
    assert det(G) == 2**28 and all(G[i][i] % 2 == 0 for i in range(n))
    H = [[2*x for x in row] for row in inverse(G)]
    assert all(x.denominator == 1 for r in H for x in r) and all(H[i][i] % 2 == 0 for i in range(n))
    return G, [[int(x) for x in r] for r in H]


def prepare(out):
    src = PREPARE.read_text()
    P = types.ModuleType('prepare')
    exec(src[:src.index('def main')], P.__dict__)
    from fpylll import IntegerMatrix, GSO, LLL, BKZ   # reduction only; the reduced Gram is recomputed exactly
    from fpylll.algorithms.bkz2 import BKZReduction
    out.mkdir(parents=True, exist_ok=True)
    for side in (0, 1):
        for name, G in zip(('K', 'Kd'), grams(side)):
            U = IntegerMatrix.identity(n)
            M = GSO.Mat(IntegerMatrix.from_matrix(G), U=U, gram=True, float_type='ld')
            M.update_gso()
            LLL.Reduction(M)()
            BKZReduction(M)(BKZ.Param(30, max_loops=8, flags=BKZ.MAX_LOOPS))   # about 3e10 nodes instead of 7e12
            U = [[int(U[i][j]) for j in range(n)] for i in range(n)]
            assert abs(det(U)) == 1
            G2 = [[sum(U[i][k]*G[k][l]*U[j][l] for k in range(n) for l in range(n)) for j in range(n)] for i in range(n)]
            D, V = P.udu(G2)
            (out/f'{name}{side}-6.in').write_text('\n'.join(P.header('N', n, 6, G2, D, V)) + '\n')
            print(f'{name}{side}-6.in written')


def series(P=6):
    def mul(a, b):
        r = [0]*P
        for i, x in enumerate(a):
            for j, y in enumerate(b[:P - i]):
                r[i + j] += x*y
        return r

    def eta(e, step):   # prod_{m >= 1} (1 - q^(step m))^e, up to q^(P-1)
        r = [1] + [0]*(P - 1)
        for m in range(1, P):
            if step*m >= P:
                break
            f = [0]*P
            if e > 0:
                f[0], f[step*m] = 1, -1
            else:
                for k in range(0, P, step*m):
                    f[k] = 1
            for _ in range(abs(e)):
                r = mul(r, f)
        return r

    def pw(a, k):
        r = [1] + [0]*(P - 1)
        for _ in range(k):
            r = mul(r, a)
        return r
    A = mul(eta(16, 1), eta(-8, 2))
    B = [0] + mul(eta(16, 2), eta(-8, 1))[:P - 1]
    assert A[:3] == [1, -16, 112] and B[:3] == [0, 1, 8]
    return [mul(pw(A, i), pw(B, 7 - i)) for i in range(8)], [mul(pw(A, 7 - i), pw(B, i)) for i in range(8)]


def solve(rows, rhs):
    k = len(rows)
    M = [[Fraction(x) for x in r] + [Fraction(b)] for r, b in zip(rows, rhs)]
    for c in range(k):
        p = next(i for i in range(c, k) if M[i][c] != 0)
        M[c], M[p] = M[p], M[c]
        for i in range(k):
            if i != c and M[i][c] != 0:
                f = M[i][c]/M[c][c]
                M[i] = [x - f*y for x, y in zip(M[i], M[c])]
    return [M[i][k]/M[i][i] for i in range(k)]


def counts(path):
    lines = path.read_text().splitlines()
    done = [l for l in lines if l.startswith('done')]
    assert len(done) == 1 and ' '.join(done[0].split()[:6]) == 'done N R=6 K=2 j=0 J=1', f'{path}: not one full run'
    tokens = path.with_suffix('.in').read_text().split()
    assert tokens[:3] == ['N', str(n), '6']
    G = [[int(x) for x in tokens[3 + n*i:3 + n*i + n]] for i in range(n)]
    c, seen = Counter(), set()
    for l in lines:                                 # the reported vectors belong to the Gram matrix of the input
        if l.startswith('vector of norm'):
            m, y = int(l.split()[3].rstrip(':')), tuple(map(int, l.split(':')[1].split()))
            assert len(y) == n and sum(y[i]*G[i][j]*y[j] for i in range(n) for j in range(n)) == m <= 6
            assert y not in seen and tuple(-t for t in y) not in seen
            seen.add(y)
            c[m] += 1
    assert int(done[0].split('found=')[1].split()[0]) == sum(c.values())
    return {m: 2*v for m, v in c.items()}   # the program reports one of +-y


def count(out):
    basis, fricke = series()
    for side in (0, 1):
        k, d = counts(out/f'K{side}-6.out'), counts(out/f'Kd{side}-6.out')
        assert all(m % 2 == 0 for m in k)           # N is even on K
        assert all(m % 2 == 0 for m in d)           # 2N on K^#
        aK = [1] + [k.get(2*m, 0) for m in (1, 2, 3)]        # N(y) = 0, 2, 4, 6
        aD = [1] + [d.get(2*m, 0) for m in (1, 2, 3)]        # N(z) = 0, 1, 2, 3
        rows = [[basis[i][m] for i in range(8)] for m in range(4)]
        rows += [[fricke[i][m]*Fraction(64)**(2*i - 7) for i in range(8)] for m in range(4)]
        c = solve(rows, aK + aD)
        theta = [sum(c[i]*basis[i][m] for i in range(8)) for m in range(6)]
        assert all(x.denominator == 1 for x in theta)
        print(f'side {side}: K with N=2,4,6: {aK[1:]}; K^# with N=1,2,3: {aD[1:]}; '
              f'predicted A_8(K) = {theta[4]}, recorded inventory {RECORDED[side]}: '
              f'{"equal" if theta[4] == RECORDED[side] else "DIFFERENT"}')
        assert theta[4] == RECORDED[side]


if __name__ == '__main__':
    {'prepare': prepare, 'count': count}[sys.argv[1]](Path(sys.argv[2]))
