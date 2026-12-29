"""Independent exact bounds for the fixed Wb2 binary64 search inputs."""
from math import isqrt
from decimal import Decimal
from pathlib import Path
import sys

import numpy as np
from sage.all import QQ, ZZ, diagonal_matrix, identity_matrix, matrix

U = QQ(1)/2**53
ETA = QQ(1)/2**300   # overbounds binary64 and x87 subnormal absolute errors
N = 56

def rootup(x):
    denominator=2**32
    return QQ(isqrt(ZZ((x*denominator**2).floor()))+1)/denominator

def abs_entry(A):
    return max(abs(x) for x in A.list())

def row_norm(A):
    return max(sum(abs(x) for x in row) for row in A.rows())

def exact_i64(data):
    array=np.asarray(data,dtype=np.int64)
    assert all(int(a)==b for a,b in zip(array.flat,np.asarray(data,dtype=object).flat))
    return array

def target_bounds(W, basis):
    inverse=basis.inverse()
    den=int(inverse.denominator())
    data=exact_i64((den*inverse).change_ring(ZZ).rows())
    maximum=QQ(0)
    err=QQ(0)
    count=0
    rmax=tmax=0
    assets=W/'assets/runs/cvp'
    for j in range(3,15):
        path=assets/f'L112.{j:02}.tg'
        for line in path.read_text().splitlines():
            tokens=line.split()
            assert len(tokens)==114
            rmax=max(rmax,int(tokens[1]))
            ints=list(map(int,tokens[58:]))
            b=max(map(abs,ints))
            tmax=max(tmax,b)
            assert N*b*int(np.max(np.abs(data)))<2**63
            zz=exact_i64(ints)@data
            for a,x in zip(zz,tokens[2:58]):
                # Each stored decimal is read in binary64. Its additional
                # rounding is accounted for by a separate binary64 error term.
                exact=QQ(int(a))/den
                dec=QQ(Decimal(x).as_integer_ratio())
                maximum=max(maximum,abs(exact))
                err=max(err,abs(exact-dec) + U*abs(dec)+ETA)
            count+=1
    assert count==12426
    print('  target count',count,'integer coordinate maximum',tmax,
          'tau max',float(maximum),'tau error',float(err),flush=True)
    return rmax,maximum,err,tmax

def parse_inputs(W, label):
    if label=='T':
        src=W/'inputs/T116.in'
        gso=W/'inputs/gso-T116.txt'
    else:
        src=W/'inputs/Mprime.in'
        gso=W/'inputs/gso-cvp.txt'
    values=list(map(int,src.read_text().split()))
    assert values[0]==N
    G=matrix(ZZ,N,N,values[1:1+N*N])
    words=gso.read_text().split()
    assert int(words[0])==N and len(words)==1+N*(N+1)//2
    rr=[QQ(float.fromhex(x).as_integer_ratio()) for x in words[1:1+N]]
    mus=iter(QQ(float.fromhex(x).as_integer_ratio()) for x in words[1+N:])
    A=matrix(QQ,N,N,lambda i,j:next(mus) if i>j else int(i==j))
    assert all(x>0 for x in rr)
    if label=='C':
        M=matrix(ZZ,N,N,values[1+N*N:1+2*N*N])
        b=matrix(ZZ,N,N,values[1+2*N*N:])
        assert M*b*M.transpose()==G
        extra=target_bounds(W,M)
    else:
        extra=(116 if label=='T' else 232,QQ(0),QQ(0),0)
    return G,A,rr,extra

def check(W,label):
    check_input(label,*parse_inputs(W,label),W)

def check_input(label,G,A,r,bounds,W=None):
    print(label,flush=True)
    R,T,delta,tmax=bounds
    assert G.nrows()==N and A.nrows()==N and all(x>0 for x in r)
    D=diagonal_matrix(QQ,r)
    Q=A*D*A.transpose()
    inverse_test=Q.inverse()
    reconstruction=row_norm(G-Q)*row_norm(G.inverse())
    genuine_bound=R*(1+reconstruction)
    peak=max(inverse_test.diagonal())
    y_bound=(T+rootup((R+1)*peak)).ceil()
    row=max(sum(abs(A[j,i]) for j in range(N)) for i in range(N))
    rsum=sum(r)
    assert G.is_symmetric() and G.is_positive_definite() and genuine_bound<R+1

    def sumerr(absolute,operations):
        c=(1+U)**operations
        return (c-1)*absolute + operations*c*ETA

    ewt=row*delta+sumerr(row*(T+delta),2*N+1)
    center_error=ewt+sumerr(ewt+row*(T+y_bound),2*N)
    # Top-down: if a parent is accepted, the center is bounded by the
    # parent box, and even the first rejected next sibling stays small.
    fit=1-U
    approx_energy=(R+QQ(1)/2+(2*N+rsum)*ETA)/fit**(N+2)
    accepted=( (rootup(approx_energy)+ETA*rootup(rsum))/fit
                      +center_error*rootup(rsum) )**2
    assert accepted<R+1
    rejected=(row*(T+y_bound)+center_error+
              (rootup(approx_energy/min(r))+ETA)/fit+2).ceil()
    assert 8*rejected < 2**53
    observed_residual=rootup(genuine_bound/min(r))+center_error
    difference=center_error+U*observed_residual+ETA
    quadratic_error=2*rootup(genuine_bound*rsum)*difference+rsum*difference**2
    tree_bound=(1+U)**(N+2)*(genuine_bound+quadratic_error+
                                                           (2*N+rsum)*ETA)
    assert tree_bound<R+QQ(1)/2
    leaf=N**2*abs_entry(G)*y_bound**2
    assert leaf<2**63
    if label=='C':
        src=W/'inputs/Mprime.in'
        values=list(map(int,src.read_text().split()))
        M=matrix(ZZ,N,N,values[1+N*N:1+2*N*N])
        b=matrix(ZZ,N,N,values[1+2*N*N:])
        x=tmax+y_bound*row_norm(M.transpose())
        assert x<2**63 and N**2*abs_entry(b)*x**2<2**63
    elif label in ('T','L112.15-T'):
        assert 28*N*y_bound<2**63 and (29**8-1)*256+R<2**64
    print('  true-path error ≤',float(tree_bound-R),
          'all-accepted allowance ≤',float(accepted-R),
          'bounds on accepted and rejected coordinates',y_bound,rejected,flush=True)
    return tree_bound-R

def main():
    root=Path(sys.argv[1])
    for label in ('T','N','C'):
        check(root,label)
    print('Numerical envelopes verified in exact rationals.',flush=True)
if __name__=='__main__':
    main()
