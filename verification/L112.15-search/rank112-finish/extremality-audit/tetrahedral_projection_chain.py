"""Integral projection, lift and complement chain for one fixed tetrahedral axis."""
from argparse import ArgumentParser
from pathlib import Path

from sage.all import ZZ, identity_matrix, load, save

from involutive_neighbor_check import reduce
from involutive_order3_fibers import left_coordinates


def projection(rows,P):
    image=rows*P
    scale=image.denominator()
    H,U=(scale*image).change_ring(ZZ).hermite_form(transformation=True)
    rank=H.rank()
    assert H[rank:,:].is_zero() and abs(U.det())==1
    lift=U[:rank,:]*rows
    kernel=U[rank:,:]*rows
    result=H[:rank,:]/scale
    assert lift*P==result and (kernel*P).is_zero()
    return result,lift,kernel


def reduced(rows,metric,block):
    direct=rows*metric*rows.transpose()
    scale=direct.denominator()
    U,form=reduce((scale*direct).change_ring(ZZ),block)
    assert U*direct*U.transpose()==form/scale
    return U*rows,U,form,scale


def main(axis):
    N,G,_,H=load('involutive-neighbors/neighbor-0.sobj')
    T,Q,_=load('involutive-neighbors/tetrahedral-q8-three-minimum.sobj')
    Ni=N.inverse()
    A=N*T[axis]*Ni/3
    B=N*(Q-T[axis]/3)*Ni
    C=identity_matrix(ZZ,112)-N*Q*Ni
    assert all(P*P==P and P*G==G*P.transpose() for P in (A,B,C))
    assert sum((A,B,C))==identity_matrix(ZZ,112)
    chosen=(H*Ni).change_ring(ZZ)
    a,lift_b,kernel_b=projection(chosen,B)
    c,lift_a,kernel_c=projection(kernel_b,A)
    assert (a.nrows(),c.nrows(),kernel_c.nrows())==(32,32,48)
    assert kernel_c*C==kernel_c and (kernel_c*A).is_zero() and (kernel_c*B).is_zero()
    a,Ua,Fa,da=reduced(a,G,28)
    c,Uc,Fc,dc=reduced(c,G,28)
    kernel_c,_,Fd,dd=reduced(kernel_c,G,28)
    lift_b=Ua*lift_b
    lift_a=Uc*lift_a
    assert lift_b*B==a and lift_a*A==c and (lift_a*B).is_zero()
    assert (lift_b*Ni.inverse()*H.inverse()).denominator()==1
    assert (lift_a*Ni.inverse()*H.inverse()).denominator()==1
    operators=[]
    for j,P in enumerate(T):
        if j!=axis:
            D=N*P*Ni
            assert A*D*A==A and B*D*B==2*B
            operators.append((A*D*B).change_ring(A.base_ring()))
    assert sum(operators).is_zero()
    print('Fixed tetrahedral axis',axis,flush=True)
    for label,P,F,d in (('source projection',a,Fa,da),('affine rank-32 target',c,Fc,dc),
                        ('last rank-48 intersection',kernel_c,Fd,dd)):
        print(label,'coordinate denominator',P.denominator(),'Gram scale',d,
              'scaled Gram determinant',F.det().factor(),'min diagonal',min(F.diagonal()),flush=True)
    save((G,(A,B,C),((a,lift_b,Fa,da),(c,lift_a,Fc,dc),(kernel_c,Fd,dd)),operators),
         f'involutive-neighbors/tetrahedral-projection-chain-{axis}.sobj')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('axis',type=int,choices=(0,1,2,3))
    main(p.parse_args().axis)
