"""Decode and count independent exact records from the fixed signed-seven shell."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path
import re

import numpy as np

from signed_seven_inventory_phase import ROOT, sources
from signed_orbit_keys import compile_keys, compile_provenance, compile_union
from signed_six_from_five import canon, packed, permutation


def digest(path):
    with path.open('rb') as stream:
        return file_digest(stream,'sha256').hexdigest()


def verify(side,paths,fast=False,receipt=None):
    X,Y,G,T,inputs=sources(side)
    binary=np.asarray((T%2).rows(),dtype=np.int64)
    one=permutation(binary)
    canonical=compile_keys(binary) if fast else lambda keys:canon(keys,one)
    merge=compile_union() if fast else np.union1d
    Xg=X@G
    px=packed(X)
    fast_provenance=compile_provenance(binary,Xg,px) if fast else None
    known=np.empty(0,dtype=np.uint64)
    phase=None
    before={}
    if receipt is not None:
        for filename,value,size in re.findall(
                r'^Exact input verified (\S+) ([0-9a-f]{64}) own keys (\d+) combined keys \d+$',
                receipt.read_text(),re.M):
            assert filename not in before
            before[filename]=(value,int(size))
    assert len(set(paths))==len(paths)
    for path in paths:
        with np.load(path,allow_pickle=False) as data:
            old=data['key']
            assert len(old)>0 and np.all(old[1:]>old[:-1])
            expected=before.get(str(path))
            if expected is not None:
                assert expected==(digest(path),len(old))
            elif 'code' in data:
                assert data['sha'].tolist()==inputs and int(data['side'])==side
                code=data['code']
                j=int(data['phase'])
                assert 0<=j<14
                if phase!=j:
                    transform=np.asarray((T**j).rows(),dtype=np.int64)
                    assert 56*int(np.abs(Y).max())*int(np.abs(transform).max())<2**62
                    rotated=Y@transform
                    py=packed(rotated)
                    assert 56*int(np.abs(rotated).max())*int(np.abs(Xg).max())<2**63
                    phase=j
                first,last=int(data['first']),int(data['last'])
                assert len(code)==len(old) and 0<=first<last<=len(Y)
                if fast_provenance is not None:
                    fast_provenance(code,old,first,last,rotated,py)
                for lo in range(0,len(code),32768) if fast_provenance is None else (0,):
                    values=code[lo:lo+32768]
                    a=(values>>np.uint64(20)).astype(np.int64)
                    b=((values>>np.uint64(1))&np.uint64(2**19-1)).astype(np.int64)
                    sign=1-2*(values&np.uint64(1)).astype(np.int64)
                    assert np.all((0<=a)&(a<len(X))) and np.all((first<=b)&(b<last))
                    assert np.all((Xg[a]*rotated[b]).sum(axis=1)==-2*sign)
                    assert np.array_equal(canonical(px[a]^py[b]),old[lo:lo+len(values)])
            else:
                coords=data['coords']
                assert len(coords)==len(old)
                for lo in range(0,len(old),32768):
                    check_shell(coords[lo:lo+32768].astype(np.int64),G,canonical,old[lo:lo+32768])
        known=merge(known,old)
        print('Exact input verified',path,digest(path),'own keys',len(old),'combined keys',len(known),flush=True)
    four=permutation(np.asarray(((T**4)%2).rows(),dtype=np.int64))
    short=int(np.count_nonzero(four(known)==known))
    assert 0<=short<=4
    count=28*(len(known)-short)+4*short
    total=(502142720,502178560)[side]
    assert count<=total
    print('Distinct signed norm-seven vectors',side,count,'of',total,'short orbits',short,flush=True)
    assert 28*(len(known)-short)<=total-16
    if 28*(len(known)-short)==total-16:
        print('All length-28 signed norm-seven orbits have been recovered.',flush=True)
    if count==total:
        assert short==4
        print('The complete fixed signed norm-seven shell has been recovered.',flush=True)


def check_shell(v,G,canonical,keys):
    assert 56**2*int(np.abs(v).max())**2*int(np.abs(G).max())<2**53
    actual=v.astype(float)
    assert np.all(((actual@G.astype(float))*actual).sum(axis=1)==7)
    assert np.array_equal(canonical(packed(v)),keys)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('side',type=int,choices=(0,1))
    p.add_argument('paths',type=Path,nargs='+')
    p.add_argument('--fast-orbits',action='store_true')
    p.add_argument('--resume-receipt',type=Path)
    args=p.parse_args()
    verify(args.side,args.paths,args.fast_orbits,args.resume_receipt)
