"""Independently verify every distinct signed norm-six orbit in the durable inventory."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import ZZ, identity_matrix, load


def main(side):
    root=Path('involutive-neighbors')
    F0,F1,_,_,_,_,_,torus=load(str(root/'glue.sobj'))
    F=(F0,F1)[side]
    T=torus[side]
    I=identity_matrix(ZZ,56)
    assert T*F*T.transpose()==F and T**14==-I
    K=(T**4-I).left_kernel().basis_matrix()
    assert K.nrows()==8 and ((K*F*K.transpose())%7).is_zero()
    path=root/f'signed-six-closure-{side}.npz'
    with path.open('rb') as f:
        digest=file_digest(f,'sha256').hexdigest()
        f.seek(0)
        with np.load(f,allow_pickle=False) as doc:
            X=doc['coords'].astype(np.int64)
            declared=int(doc['A6'])
            expected=doc['key']
    G=np.asarray(F.rows(),dtype=np.int64)
    goal=(7802368,7827456)[side]
    assert declared==goal and 28*len(X)<=goal
    bits=np.uint64(1)<<np.arange(56,dtype=np.uint64)
    mod=np.asarray((T%2).rows(),dtype=np.int64)
    keys=[]
    for lo in range(0,len(X),8192):
        vectors=X[lo:lo+8192]
        maximum=int(np.max(np.abs(vectors)))
        assert 56**2*maximum**2*int(np.max(np.abs(G)))<2**63
        assert np.all(((vectors@G)*vectors).sum(axis=1)==6)
        congruences=vectors%2
        paths=[]
        for _ in range(14):
            paths.append(congruences.astype(np.uint64)@bits)
            congruences=(congruences@mod)%2
        assert np.array_equal(congruences,vectors%2)
        rows=np.array(paths)
        assert np.all(np.diff(np.sort(rows,axis=0),axis=0)!=0)
        keys.append(rows.min(axis=0))
    labels=np.concatenate(keys)
    assert np.array_equal(labels,expected) and len(np.unique(labels))==len(X)
    print('Exact signed norm-six inventory',side,len(X),'orbits of',goal//28,
          'vectors',28*len(X),'of',goal,'sha256',digest,flush=True)
    if 28*len(X)==goal:
        print('The signed norm-six shell is complete by the exact theta coefficient.',flush=True)


if __name__=='__main__':
    cli=ArgumentParser()
    cli.add_argument('side',type=int,choices=(0,1))
    main(cli.parse_args().side)
