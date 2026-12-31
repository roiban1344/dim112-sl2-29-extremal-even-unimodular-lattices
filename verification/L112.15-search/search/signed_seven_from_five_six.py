"""Produce exact signed-seven candidates from fixed signed-five plus signed-six sources."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import load

from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def checksum(path):
    with path.open('rb') as stream:
        return file_digest(stream,'sha256').hexdigest()


def generate(side,first,last,count):
    F0,F1,*_,T=load(str(ROOT/'glue.sobj'))
    act=np.asarray(T[side].rows(),dtype=np.int64)
    F=np.asarray((F0,F1)[side].rows(),dtype=np.int64)
    gf=permutation(act%2)
    five=ROOT/f'shell-{side}-5.sobj'
    six=ROOT/f'signed-six-verified-union-{side}.npz'
    X=np.asarray([v.list() for v in load(str(five))],dtype=np.int64)
    _,indices,multiplicities=np.unique(canon(packed(X),gf),return_index=True,return_counts=True)
    assert len(indices)==(2096,2032)[side] and np.all(multiplicities==14)
    X=X[indices[:count]]
    assert len(X)==count and np.all(((X@F)*X).sum(axis=1)==5)
    with np.load(six,allow_pickle=False) as source:
        data=source['coords']
    assert len(data)==(278656,279552)[side] and 0<=first<last<=len(data)
    print('Signed inputs',side,'five orbits',count,'six orbits',first,last,
          'five SHA-256',checksum(five),'six SHA-256',checksum(six),flush=True)
    keys=[]
    rows=[]
    Xg=X@F
    raw=0
    for lo in range(first,last,4096):
        hi=min(lo+4096,last)
        block=data[lo:hi].astype(np.int64)
        initial=block.copy()
        for _ in range(14):
            assert 56**2*int(max(np.abs(block).max(),np.abs(X).max()))**2*int(np.abs(F).max())<2**53
            dot=Xg.astype(float)@block.astype(float).T
            i,j=np.nonzero(np.abs(dot)==2)
            values=X[i]-np.sign(dot[i,j]).astype(np.int64)[:,None]*block[j]
            if len(values):
                assert int(np.abs(values).max())<32768
                assert np.all(((values@F)*values).sum(axis=1)==7)
                k=canon(packed(values),gf)
                unique,idx=np.unique(k,return_index=True)
                keys.append(unique)
                rows.append(values[idx].astype(np.int16))
                raw+=len(values)
            assert 56*int(np.abs(act).max())*int(np.abs(block).max())<2**62
            block=block@act
        assert np.array_equal(block,-initial)
        print('Completed six source interval',lo,hi,'verified raw sums',raw,flush=True)
    unique,indices=np.unique(np.concatenate(keys),return_index=True)
    coords=np.concatenate(rows)[indices]
    path=ROOT/f'signed-seven-from-five-six-{side}-{first}-{last}-{count}.npz'
    np.savez_compressed(path,coords=coords,key=unique)
    print('Verified distinct signed-seven orbits',len(coords),'file',path,'SHA-256',checksum(path),flush=True)


if __name__=='__main__':
    cli=ArgumentParser()
    cli.add_argument('side',type=int,choices=(0,1))
    cli.add_argument('start',type=int)
    cli.add_argument('stop',type=int)
    cli.add_argument('--five-orbits',type=int,default=8)
    a=cli.parse_args()
    generate(a.side,a.start,a.stop,a.five_orbits)
