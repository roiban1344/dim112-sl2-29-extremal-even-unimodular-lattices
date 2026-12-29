"""Integer-certified short-dual lower bounds for fixed L112.15 fibers."""

from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from sage.all import ZZ, load, matrix, save

from involutive_neighbor_check import compile_enumerator, reduce, run_enumerator
from lib.exact import ldl_exact


SCALE = 2**20
DENOMINATOR = 174


def direction_sets(gram):
    dual = gram.inverse()
    denominator = dual.denominator()
    change, reduced = reduce((denominator * dual).change_ring(ZZ), 28)
    low = min(reduced.diagonal())
    cutoff = int(3 * low // 2)
    result = run_enumerator(
        compile_enumerator('build-orbit'), reduced.rows(), cutoff, max_print=200000)
    shells = defaultdict(list)
    for coordinates, norm in result['vectors']:
        shells[norm].append(coordinates)
    assert {q: 2*len(rows) for q, rows in shells.items()} == result['counts']
    print('Short dual shell denominator', denominator, 'cutoff', cutoff,
          'counts', result['counts'], 'nodes', result['nodes'], flush=True)

    directions = matrix(ZZ, 0, gram.nrows())
    for norm in sorted(shells):
        directions = directions.stack(matrix(ZZ, shells[norm]) * change)
        if directions.nrows() > 10000:
            break
        yield directions
    yield change


def certificate(gram, directions):
    quadratic = directions.transpose() * directions
    proposed = eigh(np.asarray(quadratic.rows(), dtype=float),
                    np.asarray(gram.rows(), dtype=float),
                    subset_by_index=[gram.nrows()-1, gram.nrows()-1],
                    eigvals_only=True)[0]
    weight = int(SCALE * 0.999 / proposed)
    assert weight > 0
    diagonal, _ = ldl_exact((SCALE * gram - weight * quadratic).rows())
    assert all(d > 0 for d in diagonal)
    return weight


class MovingDualFrameBound:
    def __init__(self, gram):
        stamp = sha256(str(gram.rows()).encode()).hexdigest()[:20]
        path = Path(f'involutive-neighbors/dual-frames-{stamp}.sobj')
        if path.exists():
            cached_gram, records = load(str(path))
            assert cached_gram == gram
        else:
            records = []
            for directions in direction_sets(gram):
                weight = certificate(gram, directions)
                print('Short dual frame extent and weight', directions.nrows(),
                      weight, 'of', SCALE, flush=True)
                records.append((directions, weight))
            partial = path.with_suffix('.partial.sobj')
            save((gram, records), str(partial))
            partial.replace(path)

        self.frames = []
        for directions, weight in records:
            diagonal, _ = ldl_exact(
                (SCALE * gram - weight * directions.transpose() * directions).rows())
            assert all(d > 0 for d in diagonal)
            assert directions.nrows()*87**2*weight < 2**61
            self.frames.append(
                (np.asarray((directions % DENOMINATOR).transpose().rows(), dtype=np.int64),
                 int(weight)))
        self.total = 0
        self.rejected = 0
        self.maximum = 0

    def keep(self, centers, budgets):
        assert centers.shape[1] == 40 and np.max(np.abs(centers), initial=0) <= 87
        assert np.max(np.abs(budgets), initial=0) <= 192
        lower = np.zeros(len(centers), dtype=np.int64)
        for directions, weight in self.frames:
            residues = (centers @ directions + 87) % DENOMINATOR - 87
            current = (residues * residues).sum(axis=1) * weight
            lower = np.maximum(lower, current)
        threshold = SCALE * DENOMINATOR**2
        keep = lower <= threshold * budgets
        self.total += len(keep)
        self.rejected += int(np.count_nonzero(~keep))
        self.maximum = max(self.maximum, float(np.max(lower, initial=0)) / threshold)
        return keep
