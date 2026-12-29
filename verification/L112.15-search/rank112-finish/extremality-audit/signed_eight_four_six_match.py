"""Match the norm-eight sums of the fixed signed norm-four and norm-six shells."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, load, matrix

from involutive_order3_fibers import save_short_witness
from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def checksum(path):
    with path.open('rb') as stream:
        return file_digest(stream,'sha256').hexdigest()


def canonical_keys(rows, chart, alpha, action, scalar):
    bits=packed((rows%2)@chart)
    residue=((rows%29)@alpha)%29
    key=bits|(np.minimum(residue,29-residue).astype(np.uint64)<<np.uint64(56))
    phase=np.zeros(len(rows),dtype=np.int16)
    for j in range(1,14):
        bits=action(bits)
        residue=residue*scalar%29
        current=bits|(np.minimum(residue,29-residue).astype(np.uint64)<<np.uint64(56))
        keep=current<key
        phase[keep]=j
        key[keep]=current[keep]
    return key,phase


def build(side, chunk_size, files):
    F,_,Phi,alphas,T=files
    root_path=ROOT/f'sign-0-{side}-four-candidates.sobj'
    shell_path=ROOT/f'signed-six-verified-union-{side}.npz'
    roots=np.asarray([v.list() for v in load(str(root_path))],dtype=np.int64)
    assert len(roots)==(56,84)[side]
    gram=np.asarray(F[side].rows(),dtype=np.int64)
    assert np.all(((roots@gram)*roots).sum(axis=1)==4)
    powers=[np.asarray((T[side]**j).rows(),dtype=np.int64) for j in range(14)]
    source_action=permutation(powers[1]%2)
    indices=np.unique(canon(packed(roots),source_action),return_index=True)[1]
    four=roots[indices]
    assert len(four)==(4,6)[side]
    with np.load(shell_path,allow_pickle=False) as data:
        six=data['coords'].astype(np.int64)
    assert len(six)==(278656,279552)[side]
    size=max(int(np.abs(roots).max()),int(np.abs(six).max()))
    cap=56*int(max(np.abs(P).max() for P in powers))*size
    assert cap<2**62
    if side==0:
        chart=np.asarray((Phi%2).rows(),dtype=np.int64)
        assert T[0].change_ring(GF(2))*Phi.change_ring(GF(2))==Phi.change_ring(GF(2))*T[1].change_ring(GF(2))
    else:
        chart=np.eye(56,dtype=np.int64)
    action=permutation(np.asarray((T[1]%2).rows(),dtype=np.int64))
    alpha=alphas[side]
    j=next(k for k in range(56) if alpha[k,0]%29)
    scalar=int(((T[side]*alpha)[j,0]*alpha[j,0].inverse_mod(29))%29)
    assert scalar==2 and ((T[side]*alpha-scalar*alpha)%29).is_zero()
    values=np.asarray((alpha%29).column(0),dtype=np.int64)
    paths=[]
    limit=int(np.abs(gram).max())
    assert 56**2*size**2*limit<2**53
    for lo in range(0,len(six),chunk_size):
        hi=min(lo+chunk_size,len(six))
        path=ROOT/f'signed-eight-four-six-keys-{side}-{lo}-{hi}.npz'
        paths.append(path)
        if path.is_file():
            continue
        chunk=six[lo:hi]
        assert np.all(((chunk@gram)*chunk).sum(axis=1)==6)
        key_rows=[]
        records=[]
        for j,P in enumerate(powers):
            moved=chunk@P
            assert 56**2*(int(np.abs(moved).max())+size)**2*limit<2**53
            dot=(four@gram).astype(float)@moved.astype(float).T
            a,b=np.nonzero(np.abs(dot)==1)
            sign=np.sign(dot[a,b]).astype(np.int64)
            vectors=four[a]-sign[:,None]*moved[b]
            assert np.all(((vectors@gram)*vectors).sum(axis=1)==8)
            keys,phase=canonical_keys(vectors,chart,values,action,scalar)
            key_rows.append(keys)
            records.append(np.c_[a,b+lo,np.full(len(a),j),sign,phase].astype(np.int32))
        keys=np.concatenate(key_rows)
        data=np.concatenate(records)
        unique,index=np.unique(keys,return_index=True)
        tmp=path.with_suffix('.next.npz')
        np.savez_compressed(tmp,keys=unique,data=data[index],four_sha=checksum(root_path),six_sha=checksum(shell_path))
        tmp.replace(path)
        print('Verified candidate key interval',side,lo,hi,'keys',len(unique),'SHA-256',checksum(path),flush=True)
    return four,six,paths,checksum(root_path),checksum(shell_path)


def main(chunk):
    F0,F1,W0,W1,Phi,A0,A1,T=load(str(ROOT/'glue.sobj'))
    N,G,_,H=load(str(ROOT/'neighbor-0.sobj'))
    sides=((F0,F1),(W0,W1),Phi,(A0,A1),T)
    data=[build(s,chunk,sides) for s in (0,1)]
    Hi=H.inverse()
    G0=N.inverse()*G*N.inverse().transpose()
    def reconstruct(side,record):
        a,b,j,sign,phase=map(int,record)
        four,six,*_=data[side]
        x=matrix(ZZ,[four[a].tolist()])-sign*matrix(ZZ,[six[b].tolist()])*T[side]**j
        return x*T[side]**phase
    def load_keys(side,path):
        with np.load(path,allow_pickle=False) as archive:
            assert str(archive['four_sha'])==data[side][3] and str(archive['six_sha'])==data[side][4]
            return archive['keys'],archive['data']
    total=0
    for path0 in data[0][2]:
        k0,a=load_keys(0,path0)
        for path1 in data[1][2]:
            k1,b=load_keys(1,path1)
            _,i,j=np.intersect1d(k0,k1,assume_unique=True,return_indices=True)
            total+=1
            for p,q in zip(i,j):
                u=reconstruct(0,a[p])
                v=reconstruct(1,b[q])
                assert ((u*Phi-v)%2).is_zero()
                for sign in (-1,1):
                    if (u*A0+sign*v*A1)[0,0]%29:
                        continue
                    x=((u*W0+sign*v*W1)*N/2).change_ring(ZZ)
                    assert (x*Hi).denominator()==1 and (x*G0*x.transpose())[0,0]==8
                    save_short_witness(x,8)
                    raise RuntimeError('Found norm eight in the signed four-plus-six family')
                raise AssertionError('A marked key collision must align exactly')
        print('Completed cross-check from',path0,'comparisons of recorded chunks',total,flush=True)
    print('No marked lift in the signed four-plus-six family on both sides.',flush=True)


if __name__=='__main__':
    cli=ArgumentParser()
    cli.add_argument('--chunk',type=int,default=32768)
    main(cli.parse_args().chunk)
