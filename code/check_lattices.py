"""Exact checks of lattices/L112.*/ (Python 3, standard library only).

For each lattice: the Gram matrix is symmetric, even, positive definite and of
determinant 1; every listed generator preserves it; the vector in norm10.txt
has norm 10.  These checks do not establish the minimum.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent / "lattices"
N = 112


def read(path):
    lines = path.read_text().splitlines()
    return [list(map(int, l.split())) for l in lines if l.strip() and not l.startswith("#")]


def check(d):
    g = read(d / "gram.txt")
    assert len(g) == N and all(len(r) == N for r in g), "shape"
    assert all(g[i][j] == g[j][i] for i in range(N) for j in range(i)), "symmetric"
    assert all(g[i][i] % 2 == 0 for i in range(N)), "even"
    m, prev = [r[:] for r in g], 1
    for k in range(N):  # Bareiss: the pivots are the leading principal minors
        assert m[k][k] > 0, "positive definite"
        for i in range(k + 1, N):
            for j in range(k + 1, N):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    assert prev == 1, "determinant 1"
    rows = read(d / "generators.txt")
    assert len(rows) % N == 0, "generator shape"
    for s in range(0, len(rows), N):
        a = rows[s:s + N]
        ag = [[sum(a[i][k] * g[k][j] for k in range(N)) for j in range(N)] for i in range(N)]
        assert all(sum(ag[i][k] * a[j][k] for k in range(N)) == g[i][j]
                   for i in range(N) for j in range(N)), "generator preserves the form"
    v = read(d / "norm10.txt")[0]
    assert sum(v[i] * g[i][j] * v[j] for i in range(N) for j in range(N)) == 10, "norm 10"
    return len(rows) // N


def main():
    dirs = sorted(ROOT.glob("L112.*"))
    assert len(dirs) == 15
    for d in dirs:
        k = check(d)
        print(f"{d.name}: even unimodular, positive definite, {k} generators preserve the form, a vector of norm 10")
    print("ALL PASSED")


if __name__ == "__main__":
    sys.exit(main())
