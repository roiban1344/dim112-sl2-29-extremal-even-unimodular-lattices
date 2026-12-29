"""Check centrally even profiles via their two signed parity lattices."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, identity_matrix, load, matrix

from check_inputs import load_matrix
from involutive_neighbor_check import reduce_dual_ordered
from involutive_order3_fast import compile_fast
from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates, save_short_witness
from signed_six_from_five import canon, packed, permutation


ROOT = Path('involutive-neighbors')
GRAM_DIGEST = '26711d15aa3a0a96b44555f34fc80b3f4aeb70a84822f48a6cee8e91e37f6568'
SIX_DIGESTS = (
    '06c83f42a4cffd9428c457deec653aa1ffb4ded396f564fad41166a7f2e753ff',
    'e83caccc95d139f05db1ce529bcee54908795ab576fdbeab8b3ebff58258adc7',
)


def main(package, side, check_only):
    folder = package / 'lattices' / 'L112.15'
    gram_path = folder / 'gram.txt'
    with gram_path.open('rb') as stream:
        assert file_digest(stream, 'sha256').hexdigest() == GRAM_DIGEST
    gram = load_matrix(gram_path)
    raw = load_matrix(folder / 'generators.txt')
    A, B = raw[:112,:], raw[112:,:]
    N, NG, _, H = load(str(ROOT / 'neighbor-0.sobj'))
    _, J0, _ = load('quaternion-split.sobj')
    assert N * gram * N.transpose() == NG
    C = (N * A * B.inverse() * A * B * N.inverse()).change_ring(ZZ)
    J = (N * J0 * N.inverse()).change_ring(ZZ)
    I = identity_matrix(ZZ, 112)
    assert C != I and C**29 == J**2 == I and J * C * J == C.inverse()
    assert C * NG * C.transpose() == J * NG * J.transpose() == NG
    F0, F1, W0, W1, phi, A0, A1, T = load(str(ROOT / 'glue.sobj'))
    forms, W, alphas = (F0, F1), (W0, W1), (A0, A1)
    binary = GF(2)
    parity, _ = load(str(ROOT / 'order29-balanced.sobj'))
    direct_parity = matrix(binary, [(C**(2*j) * J * NG).diagonal()
                                    for j in range(29)]).transpose()
    assert direct_parity == parity
    opposite = C.inverse().change_ring(ZZ)
    coords = left_coordinates(W[side])
    F, source = forms[side], W[side]
    ell = matrix(binary, 56, 1, F.diagonal())
    assert source * J == (-1)**side * source
    assert source * NG * source.transpose() == 2 * F
    constraints = []
    for j in range(1, 15):
        image = source * (C**j + opposite**j)
        trace = coords(image).change_ring(ZZ)
        assert trace * source == image
        constraints.append((trace.change_ring(binary) * ell).column(0))
    reflected = matrix(binary, constraints).transpose()
    marked = source.change_ring(binary) * direct_parity
    assert reflected.rank() == 14
    assert reflected.column_space() == marked.column_space()
    assert (T[side].change_ring(binary) * reflected).column_space() == reflected.column_space()
    print('Verified marked and reflection kernels coincide', side, 'rank', reflected.rank(),
          'public Gram SHA-256', GRAM_DIGEST, flush=True)
    if check_only:
        return reflected,T[side]

    inventory = ROOT / f'signed-six-verified-union-{side}.npz'
    with inventory.open('rb') as stream:
        digest = file_digest(stream, 'sha256').hexdigest()
        assert digest == SIX_DIGESTS[side]
        stream.seek(0)
        with np.load(stream, allow_pickle=False) as data:
            rows = data['coords'].astype(np.int64)
            target = int(data['A6'])
    assert target == (7802368, 7827456)[side]
    assert len(rows) * 28 == target
    condition = np.asarray(reflected.change_ring(ZZ).rows(), dtype=np.int64)
    rows = rows[np.all((rows @ condition) % 2 == 0, axis=1)]
    assert len(rows) == (38, 29)[side]
    source_gram = np.asarray(F.rows(), dtype=np.int64)
    assert np.all(((rows @ source_gram) * rows).sum(axis=1) == 6)
    action = permutation(np.asarray((T[side] % 2).rows(), dtype=np.int64))
    orbit = canon(packed(rows), action)
    assert len(np.unique(orbit)) == len(rows)
    print('Complete signed parity-six orbits', side, len(rows), 'inventory SHA-256', digest,
          flush=True)

    other = 1-side
    alpha = alphas[other]
    chart = phi if side == 0 else phi.change_ring(binary).inverse().change_ring(ZZ)
    pivot = next(i for i in range(56) if alpha[i,0] % 29)
    theta = ZZ(alpha[pivot,0]).inverse_mod(29)
    base = 2 * identity_matrix(ZZ, 56)
    for i in range(56):
        base[i,pivot] = 58 if i == pivot else -2 * (alpha[i,0] * theta % 29)
    assert abs(base.det()) == 29 * 2**56 and (base * alpha % 29).is_zero()
    gram_base = base * forms[other] * base.transpose()
    cached = ROOT / f'signed-coset-affine-basis-{other}-dual-24.sobj'
    if cached.exists():
        change, original = load(str(cached))
        assert original == gram_base and abs(change.det()) == 1
    else:
        change, _ = reduce_dual_ordered(gram_base, 24)
        assert abs(change.det()) == 1
    base = change * base
    try:
        solver = Fiber(compile_fast(16, 56), forms[other]/3, base, True, 16)
    except AssertionError:
        solver = Fiber(compile_fiber(), forms[other]/3, base, False, 16)
    Hi = H.inverse()
    total = 0
    for count, (key, row) in enumerate(zip(orbit, rows), 1):
        u = matrix(ZZ, [row.tolist()])
        rhs = -(u * alphas[side])[0,0] % 29
        v = (u * chart % 2).change_ring(ZZ)
        v[0,pivot] += 2 * ((rhs - (v * alpha)[0,0]) * 15 * theta % 29)
        assert v % 2 == u * chart % 2 and (v * alpha)[0,0] % 29 == rhs
        answers, nodes = solver.search(v, 10)
        total += nodes
        for w, q in answers:
            x = ((u * source + w * W[other]) * N / 2).change_ring(ZZ)
            assert (x * Hi).denominator() == 1 and (x * gram * x.transpose())[0,0] == (6+q)/2
            save_short_witness(x, (6+q)//2)
            raise RuntimeError('Found an exact short vector')
        print('Excluded parity-six orbit', int(key), 'completed', count, 'of', len(rows),
              'nodes', total, flush=True)
    print('All parity-six sources were excluded with unrestricted binary and order-29 gluing.',
          flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('package', type=Path)
    parser.add_argument('side', type=int, choices=(0, 1))
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    main(args.package, args.side, args.check_only)
