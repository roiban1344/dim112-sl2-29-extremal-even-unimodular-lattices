"""Enlarge an exact signed norm-six inventory using signed norm-six sums."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from sage.all import load

from signed_six_from_five import canon, packed, permutation


def main(side, rounds, seeds, checkpoint, four_seeds):
    root = Path('involutive-neighbors')
    F0, F1, *_, torus = load(str(root/'glue.sobj'))
    F = np.asarray((F0, F1)[side].rows(), dtype=np.int64)
    T = np.asarray(torus[side].rows(), dtype=np.int64)
    dimension = len(F)
    assert dimension == 56 and np.array_equal(T@F@T.T, F)
    action = permutation(T % 2)
    start = root/f'signed-six-from-five-{side}.npz'
    output = root/f'signed-six-closure-{side}.npz'
    previous = output if checkpoint else start
    if not checkpoint:
        assert not output.exists()
    data = np.load(previous, allow_pickle=False)
    X = data['coords'].astype(np.int64)
    keys = data['key']
    count = int(data['A6'])
    assert count == (7802368, 7827456)[side] and count % 28 == 0
    assert len(np.unique(keys)) == len(X) and np.array_equal(canon(packed(X), action),keys)
    assert np.all(((X@F)*X).sum(axis=1) == 6)
    finished = int(data['rounds']) if 'rounds' in data.files else 0
    if four_seeds:
        basis4=load(str(root/f'sign-0-{side}-four-candidates.sobj'))
        minima=np.asarray([v.list() for v in basis4],dtype=np.int64)
        code=canon(packed(minima),action)
        _,indices=np.unique(code,return_index=True)
        minima=minima[indices]
        assert np.all(((minima@F)*minima).sum(axis=1)==4)
    print('Initial signed norm-six inventory', side, len(X), 'of', count//28,
          'rounds already recorded', finished, flush=True)
    for r in range(finished, finished+rounds):
        if 28*len(X) == count:
            break
        sampler = np.random.default_rng(86724+100003*side+r)
        source = X[sampler.choice(len(X), seeds, replace=False)]
        required = np.full(len(source),3,dtype=np.int64)
        if four_seeds:
            source=np.concatenate((source,minima))
            required=np.concatenate((required,np.full(len(minima),2,dtype=np.int64)))
        vectors = source@F
        left = vectors.astype(np.float64)
        coefficient_mass = int(np.max(np.abs(vectors).sum(axis=1)))
        known = set(map(int, keys))
        source_bits=packed(source)
        extra = []
        extra_keys = []
        for lo in range(0, len(X), 4096):
            current = X[lo:lo+4096]
            for _ in range(14):
                largest = int(np.max(np.abs(current)))
                # Every product and every partial sum is exactly representable
                # in binary64 regardless of the addition order inside BLAS.
                assert coefficient_mass*largest < 2**53
                assert dimension*largest*int(np.max(np.abs(T))) < 2**63
                assert dimension**2*(largest+int(np.max(np.abs(source))))**2*int(np.max(np.abs(F))) < 2**63
                inner = left @ current.T.astype(np.float64)
                i, j = np.nonzero(np.abs(inner) == required[:,None])
                if len(i):
                    new_keys = canon(source_bits[i]^packed(current)[j], action)
                    for index, key in enumerate(new_keys.tolist()):
                        if key not in known:
                            r,c=i[index],j[index]
                            assert vectors[r]@current[c]==inner[r,c]
                            sign=1 if inner[r,c]<0 else -1
                            candidate=source[r]+sign*current[c]
                            assert candidate@F@candidate==6
                            known.add(key)
                            extra.append(candidate)
                            extra_keys.append(key)
                current = current@T
        if extra:
            new = np.asarray(extra, dtype=np.int64)
            assert np.all(((new@F)*new).sum(axis=1) == 6)
            X = np.concatenate((X, new))
            keys = np.concatenate((keys, np.asarray(extra_keys, dtype=np.uint64)))
        assert 28*len(X) <= count and np.all(np.abs(X) < 32768)
        tmp = output.with_name(f'{output.stem}.tmp.npz')
        np.savez_compressed(tmp, coords=X.astype(np.int16), key=keys, A6=np.int64(count),
                            rounds=np.int64(r+1))
        tmp.replace(output)
        print('Completed signed norm-six closure round', r+1, 'new orbits', len(extra),
              'known orbits', len(X), 'total orbits', count//28, flush=True)
    if 28*len(X) == count:
        assert np.array_equal(canon(packed(X), action), keys)
        print('The signed norm-six shell inventory agrees with its exact theta coefficient.', flush=True)


if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('side', type=int, choices=(0, 1))
    p.add_argument('--rounds', type=int, default=4)
    p.add_argument('--seeds', type=int, default=64)
    p.add_argument('--resume', action='store_true')
    p.add_argument('--four-seeds', action='store_true')
    args = p.parse_args()
    main(args.side, args.rounds, args.seeds, args.resume, args.four_seeds)
