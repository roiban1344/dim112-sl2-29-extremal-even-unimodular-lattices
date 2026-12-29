"""Verify the involutive neighbor's parity and gluing data for L112.15."""
from collections import deque
from pathlib import Path
import sys

from sage.all import GF, ZZ, identity_matrix, load, matrix, save

from check_inputs import load_matrix
from order3_pairs import conjugate, inverse, product


def unipotent_words():
    generators = {1: (4, 16, 5, 13), 2: (18, 11, 11, 10)}
    generators.update({-i: inverse(a) for i, a in list(generators.items())})
    one = (1, 0, 0, 1)
    a7 = one
    for _ in range(7):
        a7 = product(a7, generators[1])
    words = {one: ()}
    queue = deque([one])
    while queue:
        c = queue.popleft()
        word = words[c]
        if c != one and (c[0] + c[3]) % 29 == 2 and conjugate(c, a7) == inverse(c):
            yield word
        for i, a in generators.items():
            d = product(c, a)
            if d not in words:
                words[d] = word + (i,)
                queue.append(d)


def main():
    package = Path(sys.argv[1])
    folder = package / 'lattices/L112.15'
    G = load_matrix(folder / 'gram.txt')
    B = load_matrix(folder / 'generators.txt')
    S = load_matrix(folder / 'sqrt5.txt')
    one = identity_matrix(ZZ, 112)
    large = {1: B[:112], 2: B[112:]}
    large.update({-i: a.inverse().change_ring(ZZ) for i, a in list(large.items())})
    N, NG, _, H = load('involutive-neighbors/neighbor-0.sobj')
    _, J, _ = load('quaternion-split.sobj')
    F0, W0 = load('involutive-neighbors/sign-0-0.sobj')
    F1, W1 = load('involutive-neighbors/sign-0-1.sobj')

    h_inv = H.inverse()
    for word in unipotent_words():
        C = one
        for letter in word:
            C *= large[letter]
        if (H*C*h_inv).denominator() == 1:
            break
    else:
        raise RuntimeError('No order-29 stabilizer found')
    print('Order-29 stabilizer word:', word, flush=True)
    assert C**29 == one and (C-one).rank() == 112
    assert C*G*C.transpose() == G
    assert C*J*C == J
    assert (N*J*N.inverse()).denominator() == 1
    assert abs((H*C*h_inv).det()) == 1
    print('Verified fixed-free order 29, preserving H and inverted by J', flush=True)
    assert J*S == S*J and S*S == 5*one
    unit = ((one+S)/2).change_ring(ZZ)
    assert (H*unit*h_inv).denominator() == 1
    assert (N*unit*N.inverse()).denominator() == 1
    print('The integral golden unit preserves H and both signed lattices', flush=True)

    Q = (29*N*h_inv).change_ring(ZZ)
    char2 = GF(2)
    char29 = GF(29)
    R0, R1 = (W.change_ring(char2) for W in (W0, W1))
    D0, D1 = ((W*Q).change_ring(char29) for W in (W0, W1))
    assert Q.change_ring(char2).rank() == 112
    assert R0.rank() == R1.rank() == 56 and R0.row_space() == R1.row_space()
    assert Q.change_ring(char29).rank() == D0.rank() == D1.rank() == 1
    glue = R1.solve_left(R0).change_ring(ZZ)
    test_column = Q.change_ring(char29).pivots()[0]
    A0, A1 = [D[:,test_column].change_ring(ZZ) for D in (D0,D1)]
    torus = large[1]
    assert (H*torus*h_inv).denominator() == 1 and J*torus == torus*J
    torus_n = (N*torus*N.inverse()).change_ring(ZZ)
    torus_signs = [
        W.solve_left(W*torus_n).change_ring(ZZ) for W in (W0, W1)
    ]
    for T, F in zip(torus_signs, (F0, F1)):
        assert T*F*T.transpose() == F and T**14 == -identity_matrix(ZZ, 56)
    save((F0,F1,W0,W1,glue,A0,A1,torus_signs), 'involutive-neighbors/glue.sobj')
    print('Verified invertible binary gluing map and one mod-29 equation', flush=True)


if __name__ == '__main__':
    main()
