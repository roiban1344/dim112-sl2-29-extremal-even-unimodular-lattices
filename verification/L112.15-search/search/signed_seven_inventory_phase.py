"""Store compact, independently reconstructible signed-seven shell candidates."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import load

from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def sources(side):
    F0,F1,*_,T=load(str(ROOT/'glue.sobj'))
    five=ROOT/f'shell-{side}-5.sobj'
    six=ROOT/f'signed-six-verified-union-{side}.npz'
    digests=[]
    for path in (five,six):
        with path.open('rb') as stream:
            digests.append(file_digest(stream,'sha256').hexdigest())
    G=np.asarray((F0,F1)[side].rows(),dtype=np.int64)
    W=np.asarray(T[side].rows(),dtype=np.int64)
    action=permutation(W%2)
    full=np.asarray([v.list() for v in load(str(five))],dtype=np.int64)
    _,indices,counts=np.unique(canon(packed(full),action),return_index=True,return_counts=True)
    assert np.all(counts==14) and len(indices)==(2096,2032)[side]
    X=full[indices]
    with np.load(six,allow_pickle=False) as source:
        Y=source['coords'].astype(np.int64)
    assert len(Y)==(278656,279552)[side]
    assert 56**2*int(max(np.abs(X).max(),np.abs(Y).max()))**2*int(np.abs(G).max())<2**53
    assert np.all(((X@G)*X).sum(axis=1)==5) and np.all(((Y@G)*Y).sum(axis=1)==6)
    return X,Y,G,T[side],digests


def phase(side,index,start,end,skip,inputs):
    X,Y,G,T,digests=inputs
    assert 0<=start<end<=len(Y)
    path=ROOT/f'signed-seven-compact-{side}-phase{index}-{start}-{end}.npz'
    assert not path.exists()
    transform=np.asarray((T**index).rows(),dtype=np.int64)
    assert 56*int(np.abs(transform).max())*int(np.abs(Y[start:end]).max())<2**63
    Z=Y[start:end]@transform
    assert 56**2*int(max(np.abs(X).max(),np.abs(Z).max()))**2*int(np.abs(G).max())<2**53
    action=permutation(np.asarray((T%2).rows(),dtype=np.int64))
    Xg=(X@G).astype(float)
    px,pz=packed(X),packed(Z)
    batch_keys=[]
    batch_codes=[]
    generated=0
    print('Phase',side,index,'signed-six range',start,end,'exclude prior rectangle',skip,
          'fixed input SHA-256',digests,flush=True)
    for lo in range(0,len(Z),4096):
        hi=min(lo+4096,len(Z))
        inner=Xg@Z[lo:hi].astype(float).T
        a,b=np.nonzero(np.abs(inner)==2)
        if skip:
            keep=(a>=8)|(b+lo+start>=skip)
            a,b=a[keep],b[keep]
        sign=inner[a,b]>0
        keys=canon(px[a]^pz[b+lo],action)
        # The index in the signed-five list uses 12 bits and the signed-six index 19.
        # The phase is fixed by the file name. The least bit records subtraction.
        codes=(a.astype(np.uint64)<<np.uint64(20))|((b+lo+start).astype(np.uint64)<<np.uint64(1))|sign
        unique,which=np.unique(keys,return_index=True)
        batch_keys.append(unique)
        batch_codes.append(codes[which])
        generated+=len(keys)
        print('Completed phase subinterval',index,lo+start,hi+start,'verified sums',generated,flush=True)
    keys=np.concatenate(batch_keys)
    codes=np.concatenate(batch_codes)
    unique,which=np.unique(keys,return_index=True)
    assert len(unique)<=17934952
    staged=path.with_suffix('.next.npz')
    np.savez(staged,key=unique,code=codes[which],phase=index,first=start,last=end,
             prior=skip,side=side,sha=np.asarray(digests))
    staged.replace(path)
    with path.open('rb') as stream:
        digest=file_digest(stream,'sha256').hexdigest()
    print('Exact distinct phase candidates',side,index,start,end,len(unique),path,digest,flush=True)


if __name__=='__main__':
    cli=ArgumentParser()
    cli.add_argument('side',type=int,choices=(0,1))
    cli.add_argument('phase',type=int,choices=range(14))
    cli.add_argument('start',type=int)
    cli.add_argument('end',type=int)
    cli.add_argument('--skip-first-eight-through',type=int,default=0)
    cli.add_argument('--chunk',type=int,default=32768)
    args=cli.parse_args()
    inputs=sources(args.side)
    for start in range(args.start,args.end,args.chunk):
        stop=min(start+args.chunk,args.end)
        phase(args.side,args.phase,start,stop,args.skip_first_eight_through,inputs)
