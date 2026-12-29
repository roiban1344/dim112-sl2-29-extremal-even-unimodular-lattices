"""Check further signed-six sums using the recently added exact orbits as seeds."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, load

from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def main(side,previous):
    F0,F1,W0,W1,*_,torus=load(str(ROOT/'glue.sobj'))
    F,W=(F0,W0) if side==0 else (F1,W1)
    G=np.asarray(F.rows(),dtype=np.int64)
    T=np.asarray(torus[side].rows(),dtype=np.int64)
    perm=permutation(T%2)
    parity,_=load(str(ROOT/'order29-balanced.sobj'))
    P=np.asarray((W.change_ring(GF(2))*parity).change_ring(ZZ).rows(),dtype=np.int64)
    filename=ROOT/f'signed-six-closure-{side}.npz'
    with filename.open('rb') as f:
        digest=file_digest(f,'sha256').hexdigest()
        f.seek(0)
        with np.load(f,allow_pickle=False) as source:
            rows=source['coords'].astype(np.int64)
            keys=source['key']
            goal=int(source['A6'])//28
    with np.load(previous,allow_pickle=False) as old:
        before=old['key']
    assert np.isin(before,keys).all()
    assert len(np.unique(keys))==len(rows)<=goal
    keep=(~np.isin(keys,before))|np.all((rows@P)%2==0,axis=1)
    seeds=rows[keep]
    found={}
    known=set(map(int,keys))
    print('Verified-seed source scope',side,len(rows),'of',goal,'orbits; seed count',len(seeds),
          'input SHA-256',digest,flush=True)
    assert np.all(((seeds@G)*seeds).sum(axis=1)==6)
    coefficients=seeds@G
    left=coefficients.astype(np.float64)
    bits=packed(seeds)
    maximum=int(np.max(np.abs(coefficients).sum(axis=1)))

    for lo in range(0,len(rows),8192):
        V=rows[lo:lo+8192]
        for _ in range(14):
            bound=int(np.max(np.abs(V)))
            assert maximum*bound<2**53 and 56*bound*int(np.max(np.abs(T)))<2**63
            inner=left@V.T.astype(np.float64)
            I,J=np.nonzero(np.abs(inner)==3)
            keys_new=canon(bits[I]^packed(V)[J],perm)
            for h,key in enumerate(keys_new.tolist()):
                if key in known:
                    continue
                i,j=I[h],J[h]
                expected=int(coefficients[i]@V[j])
                assert expected==inner[i,j] and abs(expected)==3
                v=seeds[i]+(1 if expected<0 else -1)*V[j]
                assert np.max(np.abs(v))<32768 and v@G@v==6
                found[key]=v
                known.add(key)
            if len(known)==goal:
                break
            V=V@T
        if len(known)==goal:
            break
    out=ROOT/f'signed-six-frontier-{side}-{digest[:16]}.npz'
    values=np.asarray(list(found.values()),dtype=np.int16).reshape(-1,56)
    np.savez_compressed(out,coords=values,key=np.asarray(list(found),dtype=np.uint64),source=digest)
    print('Additional norm-six orbits',len(found),'total attained',len(known),'of',goal,flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('side',type=int,choices=(0,1))
    p.add_argument('previous',type=Path)
    args=p.parse_args()
    main(args.side,args.previous)
