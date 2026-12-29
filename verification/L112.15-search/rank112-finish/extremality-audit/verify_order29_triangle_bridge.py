"""Independently connect the triangle test to the fixed public Gram matrix."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

from sage.all import GF, ZZ, identity_matrix, load, matrix

from check_inputs import load_matrix
from order29_same_sign_join import Join
from order29_reflection_parity import GRAM_DIGEST


def projective_key(vector):
    pivot = next(a for a in vector if a)
    return tuple(a/pivot for a in vector)


def verify(package):
    folder = package / 'lattices' / 'L112.15'
    gram_path = folder / 'gram.txt'
    with gram_path.open('rb') as stream:
        assert file_digest(stream, 'sha256').hexdigest() == GRAM_DIGEST
    G = load_matrix(gram_path)
    matrices = load_matrix(folder / 'generators.txt')
    A, B = matrices[:112], matrices[112:]
    N, NG, _, H = load('involutive-neighbors/neighbor-0.sobj')
    _, J, _ = load('quaternion-split.sobj')
    F0, F1, W0, W1, _, _, _, torsion = load('involutive-neighbors/glue.sobj')
    I = identity_matrix(ZZ, 112)
    assert A*G*A.transpose() == G == B*G*B.transpose() and abs(H.det()) == 29
    assert all(a in ZZ for a in H.list()) and (H*N.inverse()).denominator() == 1
    field = GF(29)
    ell = (29*H.inverse()).change_ring(ZZ).change_ring(field)
    assert ell.rank() == 1
    start = projective_key(ell.column(ell.pivots()[0]))
    records, seen = [start], {start}
    generators = [M.change_ring(field) for M in (A, B)]
    for line in records:
        for generator in generators:
            new = projective_key((generator*matrix(field,112,1,line)).column(0))
            if new not in seen:
                seen.add(new)
                records.append(new)
    assert len(records) == 30 and matrix(field,records).rank() == 2
    print('The thirty projective hyperplanes cover the fixed lattice.',flush=True)

    C = A*B.inverse()*A*B
    assert (C-I).rank() == 112 and C**29 == I
    assert A**7*C*A**-7 == C.inverse() and A*J == J*A and J*C*J == C.inverse()
    AN = (N*A*N.inverse()).change_ring(ZZ)
    JN = (N*J*N.inverse()).change_ring(ZZ)
    assert JN**2 == I and JN*NG*JN.transpose() == NG == N*G*N.transpose()
    assert (H*C*H.inverse()).denominator() == (H*A*H.inverse()).denominator() == 1
    for side,(F,W,T) in enumerate(zip((F0,F1),(W0,W1),torsion)):
        assert W*AN == T*W and T*F*T.transpose() == F
        assert T**14 == -identity_matrix(ZZ,56)
        signed = (JN-(-1)**side*I).left_kernel().basis_matrix()
        change = signed.solve_left(W).change_ring(ZZ)
        assert change* signed == W and abs(change.det()) == 1 and W*NG*W.transpose() == 2*F
        for distance in (1,2):
            join = Join(package,side,distance)
            x = H
            cn = (N*C**distance*N.inverse()).change_ring(ZZ)
            coordinates = (x*N.inverse()*join.map).change_ring(ZZ)
            reversed_coordinates = (x*C**distance*A**7*N.inverse()*join.map).change_ring(ZZ)
            assert reversed_coordinates == (coordinates[:,56:]*T**7).augment(coordinates[:,:56]*T**7)
            recovered = coordinates*join.inverse*N
            assert recovered == H and abs(cn.det()) == 1
            print('Verified exact pair reversal on every basis row of H',side,distance,flush=True)
    print('Exact fixed-Gram triangle bridge complete.',flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('package', type=Path)
    verify(parser.parse_args().package)
