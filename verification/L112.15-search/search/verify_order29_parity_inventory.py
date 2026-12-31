"""Independently count exact parity-shell orbits and check the gluing keys."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, load, matrix

from check_inputs import load_matrix
from involutive_order3_fibers import save_short_witness
from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def multiply(a,b):
    return [sum(a[j]*b[k-j] for j in range(k+1) if j<len(a) and k-j<len(b)) for k in range(5)]


def power(a,k):
    result=[1,0,0,0,0]
    for _ in range(k):
        result=multiply(result,a)
    return result


def theta_eight(count):
    """The norm-8 coefficient when theta_K is Fricke invariant, i.e. when K and sqrt(2) K^# have the same number c of
    vectors of norm 6; in general it is 2232720 - 40 c + 64 c' with c' the number for sqrt(2) K^#.  The equality c = c' is
    a result of parity_eight_theta.py, which does not assume it; the proof uses that program and not this function."""
    t=[1,24,24,96,24]
    factors=[1,0,0,0,0]
    for k in range(1,4):
        p=[1]+[0]*(k-1)+[-1]
        factors=multiply(factors,power(p,8*(1+(k%2==0))))
    D=[0]+factors[:4]
    basis=[multiply(power(t,14-4*j),power(D,j)) for j in range(4)]
    coefficients=(1,-336,25200,count-215040)
    result=[sum(a*v[j] for a,v in zip(coefficients,basis)) for j in range(5)]
    assert result[:4]==[1,0,0,count] and result[4]==2232720+24*count
    return result[4]


def choose(path, stem):
    if path is not None:
        return path
    files=sorted(ROOT.glob(stem),key=lambda f:f.stat().st_mtime)
    assert files,stem
    return files[-1]


def norm_six_bound(side,F,T,W,parity,path=None):
    shell=ROOT/f'signed-six-cyclic-parity-{side}.sobj'
    if shell.exists():
        form,data=load(str(shell))
        assert form==F
        found=set()
        for vector in data:
            assert (vector*F*vector.transpose())[0,0]==6
            assert ((vector*W).change_ring(GF(2))*parity).is_zero()
            v=tuple(vector.list())
            found.add(min(v,tuple(-x for x in v)))
        assert len(found)==len(data)
        return 2*len(found),2*len(found)
    path=path if path is not None else ROOT/f'signed-six-closure-{side}.npz'
    with path.open('rb') as handle:
        digest=file_digest(handle,'sha256').hexdigest()
        handle.seek(0)
        with np.load(handle,allow_pickle=False) as file:
            V=file['coords'].astype(np.int64)
            total=int(file['A6'])
    assert total==(7802368,7827456)[side] and 28*len(V)<=total
    H=np.asarray(F.rows(),dtype=np.int64)
    condition=np.asarray((W.change_ring(GF(2))*parity).change_ring(ZZ).rows(),dtype=np.int64)
    assert 56**2*int(np.max(np.abs(V)))**2*int(np.max(np.abs(H)))<2**63
    assert T**14==-T**0
    kernel=(T**4-T**0).left_kernel().basis_matrix()
    assert ((kernel*F*kernel.transpose())%7).is_zero()
    # Vectors of norm six sharing binary coordinates agree up to sign:
    # otherwise their two half-sums have positive norms totaling six,
    # contradicting the verified minimum four in the signed lattice.
    action=permutation(np.asarray((T%2).rows(),dtype=np.int64))
    labels=[]
    for lo in range(0,len(V),8192):
        batch=V[lo:lo+8192]
        assert np.all(((batch@H)*batch).sum(axis=1)==6)
        labels.append(canon(packed(batch),action))
    assert len(np.unique(np.concatenate(labels)))==len(V)
    known=28*int(np.count_nonzero(np.all((V@condition)%2==0,axis=1)))
    print('Checked parity count from signed six inventory',side,known,'full signed coverage',
          28*len(V),'of',total,'SHA-256',digest,flush=True)
    return known,known+total-28*len(V)


def positive_first(v):
    indices=np.argmax(v!=0,axis=1)
    assert np.all(v[np.arange(len(v)),indices]!=0)
    return v*np.sign(v[np.arange(len(v)),indices])[:,None]


def minima(values,T):
    lows=[]
    periods=[]
    rotations=[np.asarray((T**i).rows(),dtype=np.int64) for i in range(14)]
    for lo in range(0,len(values),4096):
        seed=positive_first(values[lo:lo+4096])
        key=seed.copy()
        period=np.full(len(seed),14,dtype=np.int64)
        for i,R in enumerate(rotations[1:],1):
            current=positive_first(seed@R)
            period=np.where(np.all(current==seed,axis=1),np.minimum(period,i),period)
            j=np.argmax(current!=key,axis=1)
            ids=np.arange(len(seed))
            smaller=current[ids,j]<key[ids,j]
            key[smaller]=current[smaller]
        assert np.max(np.abs(key))<32768
        lows.append(key.astype(np.int16))
        periods.append(period)
    return np.concatenate(lows),np.concatenate(periods)


def distinct(rows):
    return len(np.unique(np.ascontiguousarray(rows).view(np.dtype((np.void,rows.shape[1]*rows.itemsize)))))


def read_candidates(path,F,W,T,parity):
    with path.open('rb') as handle:
        digest=file_digest(handle,'sha256').hexdigest()
        handle.seek(0)
        with np.load(handle,allow_pickle=False) as file:
            V=file['coords'].astype(np.int64)
            declared=int(file['norm8']) if 'norm8' in file.files else None
    H=np.asarray(F.rows(),dtype=np.int64)
    condition=np.asarray((W.change_ring(GF(2))*parity).change_ring(ZZ).rows(),dtype=np.int64)
    assert 56**2*int(np.max(np.abs(V)))**2*int(np.max(np.abs(H)))<2**63
    assert np.all(((V@H)*V).sum(axis=1)==8) and np.all((V@condition)%2==0)
    keys,period=minima(V,T)
    assert np.all(14%period==0) and distinct(keys)==len(V)
    count=2*int(period.sum())
    assert declared is None or count==declared
    print('Checked every exact orbit of the candidate inventory',path.name,'total norm eight',count,
          'SHA-256',digest,flush=True)
    return keys,period,count


def recover_glue(positive,negative,Phi,Alphas,W,N,G,H,T):
    bits=1<<np.arange(56,dtype=np.int64)
    modulus=[np.asarray((a%29).column(0),dtype=np.int64) for a in Alphas]
    rows,duration=positive
    transform=np.asarray((Phi%2).rows(),dtype=np.int64)
    rotations=[np.asarray((T[0]**j).rows(),dtype=np.int64) for j in range(14)]
    keys,locations=[],[]
    for j,rotation in enumerate(rotations):
        active=np.flatnonzero(duration>j)
        left=rows[active]@rotation
        keys.append(((((left%2)@transform)%2)@bits)|(((left@modulus[0])%29)<<56))
        locations.append(14*active+j)
    keys=np.concatenate(keys)
    indices=np.argsort(keys)
    ordered=keys[indices]
    coordinates=np.concatenate(locations)[indices]
    right,duration=negative
    G0=N.inverse()*G*N.inverse().transpose()
    Hi=H.inverse()
    for j in range(14):
        R=right[duration>j]@np.asarray((T[1]**j).rows(),dtype=np.int64)
        r=(R@modulus[1])%29
        wrapped=(R%2)@bits
        for sign in (-1,1):
            look=wrapped|(((-sign*r)%29)<<56)
            which=np.searchsorted(ordered,look)
            keep=np.flatnonzero(which<len(ordered))
            for i in keep[ordered[which[keep]]==look[keep]]:
                row,rotation=divmod(int(coordinates[which[i]]),14)
                u=matrix(ZZ,[(rows[row]@rotations[rotation]).tolist()])
                v=matrix(ZZ,[R[i].tolist()])
                x=((u*W[0]+sign*v*W[1])*N/2).change_ring(ZZ)
                assert (x*Hi).denominator()==1 and (x*G0*x.transpose())[0,0]==8
                save_short_witness(x,8)
                print('An exact norm-eight vector was found in the checked gluing ranges.',flush=True)
                return True
    print('No match between the checked candidate inventories.',flush=True)
    return False


def check_translation_action(package,N,G,T,F,W):
    raw=load_matrix(package/'lattices/L112.15/generators.txt')
    A,B=raw[:112],raw[112:]
    C=(N*A*B.inverse()*A*B*N.inverse()).change_ring(ZZ)
    A=(N*A*N.inverse()).change_ring(ZZ)
    _,J,_=load('quaternion-split.sobj')
    J=(N*J*N.inverse()).change_ring(ZZ)
    d=(A**-7)*J
    I=C**0
    assert C**29==I and (C-I).rank()==112 and C*J==J*C.inverse()
    assert d*d==-I and d*C==C*d and d*J==J*d and d*G*d.transpose()==G
    assert all(g*G*g.transpose()==G for g in (A,C,J))
    powers=[C**j for j in range(29)]
    power=powers.index(A*C*A.inverse())
    assert pow(power,7,29)==28 and pow(power,2,29)!=1
    for f,w,t in zip(F,W,T):
        assert t**14==-t**0 and t*f*t.transpose()==f
        assert any(w*A==(t**j)*w and j%2==1 and j%7 for j in range(28))
        kernel=(t**4-t**0).left_kernel().basis_matrix()
        assert ((kernel*f*kernel.transpose())%7).is_zero()
    print('Checked the 29-translate orbit obstruction in both signed lattices.',flush=True)


def main(paths,source_six,package):
    F0,F1,W0,W1,Phi,A0,A1,T=load(str(ROOT/'glue.sobj'))
    N,G,_,H=load(str(ROOT/'neighbor-0.sobj'))
    parity,_=load(str(ROOT/'order29-balanced.sobj'))
    check_translation_action(package,N,G,T,(F0,F1),(W0,W1))
    possible_missing=[]
    vectors=[]
    for side,(F,W) in enumerate(((F0,W0),(F1,W1))):
        path=choose(paths[side],f'order29-parity-eight-sums-{side}-*.npz')
        V,period,count=read_candidates(path,F,W,T[side],parity)
        vectors.append((V,period))
        lo,hi=norm_six_bound(side,F,T[side],W,parity,source_six[side])
        print('Norm-eight count interval from the exact theta formula',side,theta_eight(lo),theta_eight(hi),flush=True)
        assert np.all(period==14) and count<=theta_eight(hi) and (theta_eight(hi)-count)%28==0
        possible_missing.append((theta_eight(hi)-count)//28)
    witness=recover_glue(*vectors,Phi,(A0,A1),(W0,W1),N,G,H,T)
    if not witness and sum(possible_missing)==0:
        print('Both parity shells are complete and all balanced order-29 gluings are excluded.',flush=True)
    elif not witness and sum(possible_missing)<29:
        print('The missing-orbit upper bounds',possible_missing,
              'exclude every balanced order-29 gluing by the 29-translate obstruction.',flush=True)


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--side0',type=Path)
    parser.add_argument('--side1',type=Path)
    parser.add_argument('--six0',type=Path)
    parser.add_argument('--six1',type=Path)
    parser.add_argument('--package',type=Path,default=Path('../../classification'))
    opts=parser.parse_args()
    main((opts.side0,opts.side1),(opts.six0,opts.six1),opts.package)
