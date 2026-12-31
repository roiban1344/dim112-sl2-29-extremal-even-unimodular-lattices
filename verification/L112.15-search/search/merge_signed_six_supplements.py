"""Merge exact witnesses from independent fixed signed-six searches."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import load

from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def read(path):
    with path.open('rb') as stream:
        digest=file_digest(stream,'sha256').hexdigest()
        stream.seek(0)
        with np.load(stream,allow_pickle=False) as doc:
            xyz=doc['coords'].copy()
            keys=doc['key'].copy()
    return xyz,keys,digest


def main(side):
    F0,F1,*_,torus=load(str(ROOT/'glue.sobj'))
    F=(F0,F1)[side]
    gram=np.asarray(F.rows(),dtype=np.int64)
    action=permutation(np.asarray((torus[side]%2).rows(),dtype=np.int64))
    goal=(7802368,7827456)[side]
    original=ROOT/f'signed-six-closure-{side}.npz'
    coords,labels,digest=read(original)
    lists=[coords]
    identifiers=[labels]
    known=set(map(int,labels))
    assert len(known)==len(coords)
    for name in ('frontier','shadow-sums','four-shell-transport'):
        for path in sorted(ROOT.glob(f'signed-six-{name}-{side}-*.npz')):
            rows,keys,_=read(path)
            assert len(keys)==len(rows) and len(np.unique(keys))==len(keys)
            assert np.array_equal(canon(packed(rows),action),keys)
            assert np.all(((rows.astype(np.int64)@gram)*rows).sum(axis=1)==6)
            with np.load(path,allow_pickle=False) as book:
                input_identity=str(book['source'])
            chosen=[i for i,k in enumerate(keys.tolist()) if k not in known]
            if chosen:
                lists.append(rows[chosen])
                identifiers.append(keys[chosen])
                known.update(map(int,keys[chosen]))
                print('Added exact orbits from',path.name,len(chosen),'source',input_identity,flush=True)
    assert 28*len(known)<=goal
    merged=ROOT/f'signed-six-verified-union-{side}.npz'
    output=merged.with_suffix('.next.npz')
    np.savez_compressed(output,coords=np.concatenate(lists),key=np.concatenate(identifiers),
                        A6=goal,source=digest)
    output.replace(merged)
    print('Merged parity-eligible inputs',side,len(known),'of',goal//28,'signed-six orbits',flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('side',type=int,choices=(0,1))
    main(p.parse_args().side)
