"""Check the norm-eight boundary case where the unit swaps the signed short side."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, identity_matrix, load, matrix

from check_inputs import load_matrix
from involutive_order3_fibers import left_coordinates, save_short_witness
from signed_eight_four_six_match import canonical_keys
from signed_six_from_five import permutation


def chunks(path,side,inputs=None):
    with np.load(path,allow_pickle=False) as archive:
        if 'coords' in archive:
            rows=archive['coords']
            for lo in range(0,len(rows),32768):
                yield rows[lo:lo+32768].astype(np.int64)
            return
        from signed_seven_inventory_phase import sources
        X,Y,_,torus,digests=sources(side) if inputs is None else inputs
        assert int(archive['side'])==side and archive['sha'].tolist()==digests
        phase=int(archive['phase'])
        code=archive['code']
        T=np.asarray((torus**phase).rows(),dtype=np.int64)
        assert 56*int(np.abs(Y).max())*int(np.abs(T).max())<2**62
        moved=Y@T
        for lo in range(0,len(code),32768):
            values=code[lo:lo+32768]
            a=(values>>np.uint64(20)).astype(np.int64)
            b=((values>>np.uint64(1))&np.uint64(2**19-1)).astype(np.int64)
            sign=1-2*(values&np.uint64(1)).astype(np.int64)
            assert np.all((a>=0)&(a<len(X))) and np.all((b>=0)&(b<len(Y)))
            yield X[a]+sign[:,None]*moved[b]


def match(package,positive,negative):
    F0,F1,W0,W1,Phi,A0,A1,T=load('involutive-neighbors/glue.sobj')
    N,G,_,H=load('involutive-neighbors/neighbor-0.sobj')
    S=load_matrix(package/'lattices/L112.15/sqrt5.txt')
    public=load_matrix(package/'lattices/L112.15/gram.txt')
    assert N*public*N.transpose()==G
    binary=GF(2)
    assert T[0].change_ring(binary)*Phi.change_ring(binary)==Phi.change_ring(binary)*T[1].change_ring(binary)
    F,W,alpha=(F0,F1),(W0,W1),(A0,A1)
    I=identity_matrix(ZZ,56)
    end=[]
    for side,path in enumerate((positive,negative)):
        through=N*S*N.inverse()
        op=left_coordinates(W[side])(W[side]*through).change_ring(ZZ)
        assert op*W[side]==W[side]*through and op*op==5*I and op*F[side]==F[side]*op.transpose()
        unit=((I+op)/2).change_ring(ZZ)
        assert abs(unit.det())==1 and unit*T[side]==T[side]*unit
        U=np.asarray(unit.rows(),dtype=np.int64)
        metric=np.asarray(F[side].rows(),dtype=np.int64)
        second=np.asarray((op*F[side]).rows(),dtype=np.int64)
        bound=max(int(np.abs(metric).max()),int(np.abs(second).max()))
        G=metric.astype(float)
        Q=second.astype(float)
        direct,transported=[],[]
        for rows in chunks(path,side):
            cap=int(np.abs(rows).max())
            assert 56**2*cap**2*bound<2**53 and 56*cap*int(np.abs(U).max())<2**62
            exact=rows.astype(float)
            assert np.all(((exact@G)*exact).sum(axis=1)==7)
            h=((exact@Q)*exact).sum(axis=1)
            direct.append(rows[h==3])
            changed=rows[h==-3]@U
            assert 56**2*int(np.abs(changed).max(initial=0))**2*bound<2**63
            assert np.all(((changed@metric)*changed).sum(axis=1)==9)
            transported.append(changed)
        vectors=(np.concatenate(direct),np.concatenate(transported))
        scaler=next(j for j in range(56) if alpha[side][j,0]%29)
        scalar=int(((T[side]*alpha[side])[scaler,0]*alpha[side][scaler,0].inverse_mod(29))%29)
        assert scalar==2 and ((T[side]*alpha[side]-scalar*alpha[side])%29).is_zero()
        al=np.asarray((alpha[side]%29).column(0),dtype=np.int64)
        chart=np.asarray((Phi%2).rows(),dtype=np.int64) if side==0 else np.eye(56,dtype=np.int64)
        action=permutation(np.asarray((T[1]%2).rows(),dtype=np.int64))
        end.append([(v,*canonical_keys(v,chart,al,action,scalar)) if len(v) else
                    (v,np.empty(0,dtype=np.uint64),np.empty(0,dtype=np.int64)) for v in vectors])
        with path.open('rb') as stream:
            digest=file_digest(stream,'sha256').hexdigest()
        print('Verified signed-seven source file',side,digest,'norm7 with second 3',len(vectors[0]),
              'with second -3',len(vectors[1]),flush=True)
    Hi=H.inverse()
    for small in (0,1):
        first,k0,p0=end[0][int(small!=0)]
        second,k1,p1=end[1][int(small!=1)]
        _,left,right=np.intersect1d(k0,k1,return_indices=True)
        for i,j in zip(left,right):
            v=matrix(ZZ,[first[i].tolist()])*T[0]**int(p0[i])
            w=matrix(ZZ,[second[j].tolist()])*T[1]**int(p1[j])
            assert ((v*Phi-w)%2).is_zero()
            for sign in (-1,1):
                if (v*A0+sign*w*A1)[0,0]%29:
                    continue
                x=((v*W0+sign*w*W1)*N/2).change_ring(ZZ)
                assert (x*Hi).denominator()==1 and (x*public*x.transpose())[0,0]==8
                assert (x*S*public*x.transpose())[0,0]==8
                save_short_witness(x,8)
                raise RuntimeError('Found a boundary norm-eight witness')
            raise AssertionError('Compatible binary and mod-29 keys must give a lift')
        print('Both signed-seven candidate lists matched for small sign',small,'no lift',flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('package',type=Path)
    p.add_argument('positive',type=Path)
    p.add_argument('negative',type=Path)
    args=p.parse_args()
    match(args.package,args.positive,args.negative)
