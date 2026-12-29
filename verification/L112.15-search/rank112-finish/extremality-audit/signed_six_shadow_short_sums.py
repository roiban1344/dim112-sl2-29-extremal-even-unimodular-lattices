"""Look for additional signed norm-six orbits using the certified shadow-four shells."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import ZZ, load

from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def main(side):
    F0,F1,*_,torsion=load(str(ROOT/'glue.sobj'))
    F=(F0,F1)[side]
    H=np.asarray(F.rows(),dtype=np.int64)
    T=torsion[side]
    action=permutation(np.asarray((T%2).rows(),dtype=np.int64))
    assert T*F*T.transpose()==F and T**14==-T**0
    source=ROOT/f'signed-six-closure-{side}.npz'
    with source.open('rb') as stream:
        digest=file_digest(stream,'sha256').hexdigest()
        stream.seek(0)
        with np.load(stream,allow_pickle=False) as data:
            existing=set(map(int,data['key']))
    shadow=load(str(ROOT/f'shadow-three-four-{side}.sobj'))
    ordinary=load(str(ROOT/f'sign-0-{side}-four-candidates.sobj'))
    S=np.asarray([(2*v).change_ring(ZZ).list() for v in shadow],dtype=np.int64)
    R=np.asarray([v.list() for v in ordinary],dtype=np.int64)
    assert len(S)==(70,154)[side] and len(R)==(56,84)[side]
    assert np.all(((S@H)*S).sum(axis=1)==16) and np.all(((R@H)*R).sum(axis=1)==4)
    assert np.all((S-S[:1])%2==0)
    pairs=np.concatenate([((S[:,None,:]+sign*S[None,:,:])//2).reshape(-1,56) for sign in (-1,1)])
    values=((pairs@H)*pairs).sum(axis=1)
    extras={}

    def add(options):
        if not len(options):
            return
        assert np.all(((options@H)*options).sum(axis=1)==6)
        keys=canon(packed(options),action)
        for i,key in enumerate(keys.tolist()):
            if key not in existing and key not in extras:
                extras[key]=options[i].copy()

    add(pairs[values==6])
    print('Additional exact orbits from two shadow-four vectors',len(extras),flush=True)
    for low in range(0,len(pairs),2048):
        V=pairs[low:low+2048]
        target=(2-values[low:low+2048])[:,None]
        inner=V@H@R.T
        for sign in (-1,1):
            rows,cols=np.nonzero(2*sign*inner==target)
            add(V[rows]+sign*R[cols])
    out=ROOT/f'signed-six-shadow-sums-{side}-{digest[:16]}.npz'
    known=np.asarray(list(extras),dtype=np.uint64)
    coords=np.asarray(list(extras.values()),dtype=np.int16).reshape(-1,56)
    np.savez_compressed(out,coords=coords,key=known,source=digest)
    print('Additional exact orbits including one ordinary norm-four vector',len(extras),
          'compared with inventory SHA-256',digest,flush=True)


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('side',type=int,choices=(0,1))
    main(parser.parse_args().side)
