"""Check the fixed integer identities used by the L112.15 root argument."""

from hashlib import sha256
from pathlib import Path
import sys

from sage.all import ZZ, identity_matrix, matrix, vector


def rows(path):
    return [
        list(map(int, line.split()))
        for line in path.read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]


def load_matrix(path):
    return matrix(ZZ, rows(path))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    package, witness = map(Path, sys.argv[1:])
    lattice = package / "lattices/L112.15"
    gram_path = lattice / "gram.txt"
    generators_path = lattice / "generators.txt"
    sqrt5_path = package / "data/U112/sqrt5.txt"
    expected_gram = "6a1fef2c3a4f0e14d1dc92b8e0269472dc1c5d129904e616252b63d6cac857ec"
    assert digest(gram_path) == expected_gram
    n = 112

    G = load_matrix(gram_path)
    assert G.dimensions() == (n, n) and G.is_symmetric()
    assert all(G[i, i] % 2 == 0 for i in range(n))
    assert all(G[:k, :k].det() > 0 for k in range(1, n + 1))
    assert G.det() == 1

    I = identity_matrix(ZZ, n)
    g = rows(generators_path)
    assert len(g) == 2 * n
    a, b = matrix(ZZ, g[:n]), matrix(ZZ, g[n:])
    assert a * G * a.transpose() == G and b * G * b.transpose() == G
    h = (a * b)**2
    assert a**14 == -I and h**29 == I
    assert (h - I).rank() == n

    s = load_matrix(sqrt5_path)
    assert s**2 == 5 * I and s * G == G * s.transpose()
    assert all(c % 2 == 0 for c in (I + s).list())
    u = (I + s).apply_map(lambda c: c // 2)
    w = u - I
    assert u * w == w * u == I
    assert u * G * u.transpose() + w * G * w.transpose() == 3 * G
    f = (a * a * b)**6
    assert f != I and f**5 == I and s.trace() == 0
    assert f.trace() == 2 and (f * s).trace() == -10

    raw, = rows(witness)
    v = vector(ZZ, raw)
    assert len(v) == n and v * G * v == 10

    for path in (gram_path, generators_path, sqrt5_path, witness):
        print(f"{digest(path)}  {path.name}")
    print("Gram: rank 112, symmetric, even, positive definite, determinant 1")
    print("a^14 = -I; h = (a b)^2 has order 29 and fixes only zero")
    print("u, u^-1 integral; q(xu) + q(xu^-1) = 3 q(x)")
    print("f = (a^2 b)^6: order 5, trace 2, trace(f sqrt(5)) = -10")
    print("Public-basis witness: norm 10")


if __name__ == "__main__":
    main()
