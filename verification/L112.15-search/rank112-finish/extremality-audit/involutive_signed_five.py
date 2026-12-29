"""Enumerate the two fixed norm-five shells in the marked signed lattices."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from sage.all import ZZ, identity_matrix, load, matrix, save

from involutive_neighbor_check import compile_enumerator, reduce, run_enumerator
from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates


def compute(side, only_moving):
    base = Path('involutive-neighbors')
    F0,F1,W0,W1,_,_,_,_ = load(str(base / 'glue.sobj'))
    F, W = (F0, W0) if side == 0 else (F1, W1)
    Tn, _, _ = load(str(base / 'order3.sobj'))[0]
    T = W.solve_left(W * Tn).change_ring(ZZ)
    I = identity_matrix(ZZ, 56)
    R = 3 * I - T
    assert T**2 == 3*T and R**2 == 3*R and T*R == 0
    assert T*F == F*T.transpose()
    Rimage, change = R.hermite_form(transformation=True)
    assert R.rank() == 40 and abs(change.det()) == 1
    basis = Rimage[:40,:]
    lifts = change[:40,:]
    fixed = change[40:,:]
    assert lifts*R == basis and fixed*R == 0
    moving_gram = (basis*F*basis.transpose()/3).change_ring(ZZ)
    assert moving_gram.det() == 3**24
    U, moving_gram = reduce(moving_gram, 24)
    basis, lifts = U*basis, U*lifts
    assert lifts*R == basis
    assert basis*F*basis.transpose() == 3*moving_gram
    path = base / f'signed-five-moving-{side}.sobj'
    if path.exists():
        old_basis, old_gram, result = load(str(path))
        assert old_basis == basis and old_gram == moving_gram
    else:
        exe = compile_enumerator('build-orbit')
        result = run_enumerator(exe, moving_gram.rows(), 15, max_print=1_000_000)
        counts = Counter(p for _,p in result['vectors'])
        assert dict(result['counts']) == {p:2*n for p,n in counts.items()}
        save((basis, moving_gram, result), str(path))
    assert result['untabulated'] == 0
    print('Complete moving projection shell:', result['counts'],
          'nodes', result['nodes'], flush=True)
    if only_moving:
        return

    fixed_gram = fixed*F*fixed.transpose()
    U, fixed_gram = reduce(fixed_gram, 16)
    fixed = U*fixed
    assert fixed_gram == fixed*F*fixed.transpose()
    assert (fixed_gram % 3).is_zero()
    fiber = Fiber(compile_fiber(), F, fixed)
    # The fixed intersection is divisible by 3, so zero moving projection
    # cannot occur at total norm five.
    found = []
    nodes = 0
    total = len(result['vectors'])
    for index, (coeffs, p) in enumerate(result['vectors'], 1):
        coeffs = matrix(ZZ, [coeffs])
        moving = coeffs*basis/3
        fixed_center = coeffs*lifts - moving
        assert fixed_center*R == 0
        limit = 15-p
        hits, visited = fiber.search(fixed_center, limit)
        for component, q in hits:
            if p+q != 15:
                continue
            v = (moving+component).change_ring(ZZ)
            assert v*R == 3*moving and (v*F*v.transpose())[0,0] == 5
            found.append(v)
        nodes += visited
        if index%1000 == 0 or index == total:
            print(f'{index}/{total} exact fixed fibers; vectors {len(found)}; nodes {nodes}',
                  flush=True)
    assert len(found) == len({min(tuple(v.list()), tuple(-v.list())) for v in found})
    save(found, str(base / f'shell-{side}-5.sobj'))
    print(f'Complete norm-five shell, side {side}: {2*len(found)} vectors, '
          f'{nodes} fixed-fiber nodes.', flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('side', type=int, choices=(0,1))
    parser.add_argument('--only-moving', action='store_true')
    args = parser.parse_args()
    compute(args.side, args.only_moving)
