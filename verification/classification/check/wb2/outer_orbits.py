"""Independent check of rows B03, B04 and B06: the form on all four blocks, the 12 units, the 231 orbits of
Lagrangian planes, and the permutation of the orbits induced by the outer twist T + T.
Vectors are rows, acted on from the right.
Usage: python3 outer_orbits.py <repository root>   (numpy, sympy; about 20 s)."""
import gzip
import io
import sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

if not __debug__:
    sys.exit("assertions are needed: run without -O")
root = Path(sys.argv[1]) / "verification/classification"
base = root / "construction/W_b2"
eye = np.eye(56, dtype=np.int64)
eq = np.array_equal
reps = [63, 66, 137, 139, 21, 52, 83, 104, 127, 176, 20, 42]


def small(x):
    assert x.min() > -100000 and x.max() < 100000
    return x


def read(path):
    return small(np.loadtxt(path, dtype=np.int64))


def integer(x):
    assert all(t.is_Integer and abs(t) < 100000 for t in x)
    return np.array(x.tolist(), dtype=np.int64)


b = read(base / "base-gram.txt")
order = read(base / "base-order.txt").reshape(4, 56, 56)
gens = read(base / "base-S.txt").reshape(2, 56, 56)


def outer():
    # Bring the last generator of L112.07 back to the coordinates of B0 + B0 and take one block as the candidate T.
    z = sp.Matrix(read(base / "L112.07-lll.txt")).T * sp.Matrix(read(base / "L112.07-basis.txt"))
    g = read(root / "lattices/L112.07/generators.txt").reshape(-1, 112, 112)[-1]
    adj, den = DomainMatrix.from_Matrix(z).inv_den()
    blocks = integer(adj.to_Matrix() * sp.Matrix(g) * z / int(den))
    t = next(x for x in np.hsplit(blocks[:56], 2) if x.any())
    ti = integer(sp.Matrix(t).inv())
    # Below, products are at most 56^2 * 10^15 < 2^63; every group product is checked.
    assert eq(t @ b @ t.T, b)
    twists = [small(ti @ s @ t) for s in gens]
    group = [eye]
    seen = {eye.tobytes()}
    for r in group:
        for s in gens:
            a = small(r @ s)
            if a.tobytes() not in seen:
                seen.add(a.tobytes())
                group.append(a)
                assert len(group) <= 24360
        assert any(not eq(s @ r, r @ h) for s, h in zip(gens, twists))
    assert len(group) == 24360 and all(h.tobytes() in seen for h in twists)
    return t


def rref(x):
    x = x % 29
    r = 0
    for j in range(x.shape[1]):
        nz = np.flatnonzero(x[r:, j])
        if not len(nz):
            continue
        i = r + nz[0]
        x[[r, i]] = x[[i, r]]
        u = x[r] * pow(int(x[r, j]), -1, 29) % 29
        x = (x - x[:, j, None] * u) % 29
        x[r] = u
        r += 1
        if r == len(x):
            break
    return x[:r]


def elt(c):
    return (np.array(c, dtype=np.int64) @ order.reshape(4, -1)).reshape(56, 56)


# Compare the coefficients of the matrix units e11, e12, e21 with the relations.
e, f, h = [elt(c) % 29 for c in ([12, 0, 2, 19], [24, 7, 21, 3], [23, 11, 25, 15])]
assert eq(f @ h % 29, e) and eq(h @ f % 29, (eye - e) % 29)
assert not (f @ f % 29).any() and not (h @ h % 29).any()


def check_form():
    dual = integer(29 * sp.Matrix(b).inv())
    x = rref(dual @ e)
    xy = np.vstack((x, x @ f % 29))
    assert len(x) == 24 and len(rref(xy)) == len(rref(dual)) == 48
    m = xy @ b @ xy.T
    assert not (m % 29).any()
    m = m // 29 % 29
    omega = m[24:, :24]
    assert len(rref(omega)) == 24
    assert eq(m, np.kron([[0, -1], [1, 0]], omega) % 29)


def units():
    # Move the reduced trace form to A2 + A2; a vector of squared length 2 has all coordinates in {-1, 0, 1}.
    assert eq(order[0], eye)
    change = sp.Matrix([[1, 0, 0, 0], [6, -83, 12, -188], [2, 5, -1, 11], [15, -32, 5, -72]])
    assert abs(change.det()) == 1
    reduced = [sp.Matrix(elt(row)) for row in change.tolist()]
    gram = sp.Matrix([[(x * (sp.trace(y)/28 * sp.eye(56) - y)).trace()/28
                       for y in reduced] for x in reduced])
    assert gram.tolist() == [[2, 0, 0, 1], [0, 2, 1, 0], [0, 1, 2, 0], [1, 0, 0, 2]]
    basis = np.array([e.ravel(), f.ravel()])
    for i, j in combinations(range(e.size), 2):
        minor = sp.Matrix(basis[:, [i, j]])
        if minor.det() % 29:
            break
    inv = integer(minor.inv_mod(29))
    actions = []
    for a in product(range(-1, 2), repeat=4):
        row = sp.Matrix([a])
        if (row * gram * row.T)[0] != 2:
            continue
        u = small(elt(list(row * change)))
        assert eq(u @ b @ u.T, b) and all(eq(u @ s, s @ u) for s in gens)
        r = np.stack([(e @ u).ravel(), (f @ u).ravel()]) % 29
        action = r[:, [i, j]] @ inv % 29
        assert eq(action @ basis % 29, r)
        actions.append(action)
    assert len(actions) == 12
    return actions


def plane(x):
    # x e11 and x e21 project the two components to the same space; take the coefficient plane spanned by all rows.
    y = np.stack([x @ e, x @ h], axis=2).transpose(0, 3, 1, 2).reshape(-1, 4)
    p = rref(y)
    assert p.shape == (2, 4)
    a, b1, c, d = p.T
    assert (a[0]*b1[1] - a[1]*b1[0] + c[0]*d[1] - c[1]*d[0]) % 29 == 0
    return p


def main():
    check_form()
    actions = units()
    t = outer()
    owner, moved, sizes = {}, [], []
    with gzip.open(root / "classification/Wb2/lagrangians.txt.gz", "rt") as stream:
        data = stream.read().split("@class ")[2:]
    assert len(data) == 231
    for k, block in enumerate(data):
        n, rows = block.split("\n", 1)
        assert int(n) == k
        x = read(io.StringIO(rows)) % 29
        assert x.shape == (48, 112) and len(rref(x)) == 48
        x = x.reshape(48, 2, 56)
        assert not (x @ b % 29).any()
        p = plane(x)
        moved.append(tuple(plane(x @ t % 29).ravel()))
        orbit = set()
        for u, v in product(actions, repeat=2):
            left, right = p[:, :2] @ u, p[:, 2:] @ v
            for pair in ((left, right), (right, left)):
                orbit.add(tuple(rref(np.hstack(pair)).ravel()))
        assert orbit.isdisjoint(owner)
        owner.update(dict.fromkeys(orbit, k))
        sizes.append(len(orbit))
        if k in reps:
            z = read(base / f"L112.{reps.index(k)+3:02d}-basis.txt")
            assert eq(rref(z), rref(x.reshape(48, 112)))
    assert Counter(sizes) == {9: 2, 12: 1, 18: 1, 24: 2, 36: 19, 72: 72, 144: 134}
    assert len(owner) == 25260
    assert [sizes[i] for i in reps] == [72]*4 + [144]*8
    perm = [owner[key] for key in moved]
    assert all(perm[j] == i for i, j in enumerate(perm))
    assert sum(i == j for i, j in enumerate(perm)) == 45
    assert [perm[i] for i in reps] == [193, 203, 189, 196, 21, 52, 83, 104, 127, 176, 54, 133]
    print("12 units, 25260 planes, 231 orbits, 45 fixed points, 93 transpositions")
    print([(i, perm[i]) for i in reps])


if __name__ == "__main__":
    main()
