"""Collect fixed signed norm-six vectors from verified norm-five pairs."""

from pathlib import Path
import re
import sys

import numpy as np
from sage.all import ZZ, load, matrix


def packed(values):
    return (values%2).astype(np.uint64)@(np.uint64(1)<<np.arange(56,dtype=np.uint64))


def permutation(A):
    rows = packed(A)
    table = np.zeros((7,256),dtype=np.uint64)
    for j in range(7):
        for k in range(1,256):
            bit = (k&-k).bit_length()-1
            table[j,k] = table[j,k&(k-1)]^rows[8*j+bit]

    def apply(z):
        y = table[0,z&255].copy()
        for j in range(1,7):
            y ^= table[j,(z>>(8*j))&255]
        return y
    return apply


def canon(keys,act):
    out = keys.copy()
    cur = keys
    for j in range(13):
        cur = act(cur)
        np.minimum(out,cur,out=out)
    assert np.array_equal(act(cur),keys)
    return out


def source_five(base,side):
    exact = base/f'shell-{side}-5.sobj'
    if exact.exists():
        return [v.list() for v in load(str(exact))]
    records = sorted(base.glob(f'signed-five-*-{side}*.sobj'))
    values = []
    for path in records:
        if re.fullmatch(fr'signed-five-(candidates|more)-{side}(-[0-9]+)?',path.stem):
            values.extend(v.list() for v in load(str(path)))
    return values


def main(side):
    base = Path('involutive-neighbors')
    F0,F1,_,_,_,_,_,torsion = load(str(base/'glue.sobj'))
    F = (F0,F1)[side]
    gram = np.array(F.rows(),dtype=np.int64)
    X = np.array(source_five(base,side),dtype=np.int64)
    size = len(X)
    assert size <= (29344 if side==0 else 28448)
    limit = int(np.max(np.abs(X)))
    assert 56**2*limit**2*int(np.max(np.abs(gram))) < 2**61
    assert np.all((X@gram*X).sum(axis=1)==5)
    bits = packed(X)
    assert len(np.unique(bits))==size
    action = permutation(np.array((torsion[side]%2).rows(),dtype=np.int64))
    keys = canon(bits,action)
    _,representatives,counts = np.unique(keys,return_index=True,return_counts=True)
    assert np.all(counts==14)
    print('Norm-five source orbits',len(representatives),'vectors up to sign',size,flush=True)
    candidates = {}
    pairs = 0
    for start in range(0,len(representatives),32):
        i = representatives[start:start+32]
        h = X[i]@gram@X.T
        a,b = np.nonzero(np.abs(h)==2)
        rows = i[a]
        combined = bits[rows]^bits[b]
        eligible = canon(combined,action)
        sign = (h[a,b]>0).astype(np.int64)
        code = 2*(rows*size+b)+sign
        pairs += len(code)
        for k,v in zip(eligible.tolist(),code.tolist()):
            candidates.setdefault(k,v)
        if start%256==0 or start+32>=len(representatives):
            print(min(start+32,len(representatives)),'source orbits; pairs',pairs,
                  'known norm-six orbits',len(candidates),flush=True)
    ys = np.empty((len(candidates),56),dtype=np.int64)
    for j,code in enumerate(candidates.values()):
        i,k = divmod(code//2,size)
        ys[j] = X[i]+(1-2*(code%2))*X[k]
    assert np.all((ys@gram*ys).sum(axis=1)==6)
    assert np.array_equal(canon(packed(ys),action),np.array(list(candidates),dtype=np.uint64))
    n6 = (7784448+128*140) if side==0 else (7788032+128*308)
    assert n6%28==0 and 28*len(ys)<=n6
    assert int(np.max(np.abs(ys))) < 32768
    dst = base/f'signed-six-from-five-{side}.npz'
    np.savez_compressed(dst, coords=ys.astype(np.int16),
                       key=np.array(list(candidates),dtype=np.uint64),
                       A6=np.array(n6,dtype=np.int64))
    print('Verified norm-six candidates:',len(ys)*28,'of',n6,flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]))
