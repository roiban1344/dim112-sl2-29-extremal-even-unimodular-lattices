"""Exact checks of the data in this directory (Python 3, standard library only).

Checks that gram.txt is symmetric, even, positive definite and of determinant 1,
that both generators preserve it, and that norm10.txt has norm 10.
It does not check the minimum: that is the content of the computer-assisted proof.
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    lines = (HERE / name).read_text().splitlines()
    return [list(map(int, l.split())) for l in lines if l.strip() and not l.startswith("#")]


def mul(x, y):
    n = len(y)
    return [[sum(x[i][k] * y[k][j] for k in range(n)) for j in range(len(y[0]))] for i in range(len(x))]


def main():
    g = read("gram.txt")
    n = len(g)
    assert n == 112 and all(len(r) == n for r in g), "shape"
    assert all(g[i][j] == g[j][i] for i in range(n) for j in range(n)), "symmetric"
    assert all(g[i][i] % 2 == 0 for i in range(n)), "even"
    m, prev = [r[:] for r in g], 1
    for k in range(n):  # Bareiss: the pivots are the leading principal minors
        assert m[k][k] > 0, "positive definite"
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    assert prev == 1, "determinant 1"
    gens = read("generators.txt")
    for a in (gens[:n], gens[n:]):
        assert mul(mul(a, g), [list(c) for c in zip(*a)]) == g, "generator preserves the form"
    v = read("norm10.txt")[0]
    assert mul(mul([v], g), [[x] for x in v])[0][0] == 10, "norm 10"
    print("OK: even unimodular, positive definite, generators preserve the form, a vector of norm 10")


if __name__ == "__main__":
    main()
