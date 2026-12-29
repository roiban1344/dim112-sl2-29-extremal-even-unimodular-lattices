"""Close the short order-28 orbits of the fixed signed norm-seven shells."""
from pathlib import Path

from sage.all import GF, QQ, ZZ, identity_matrix, load, matrix

from involutive_neighbor_check import compile_enumerator, run_enumerator
from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates, save_short_witness


ROOT=Path('involutive-neighbors')


def targets(form,g,roots):
    I=identity_matrix(ZZ,56)
    assert g**7==I and g!=I
    R=sum(g**i for i in range(7))
    minus=I-g
    rows,change=minus.hermite_form(transformation=True)
    rank=minus.rank()
    assert rank==48 and abs(change.det())==1 and rows[rank:,:].is_zero()
    image=rows[:rank,:]
    fixed=change[rank:,:]
    solve=left_coordinates(image)
    solver=Fiber(compile_fiber(),7*form/3,fixed)
    plus=(I+g).inverse()
    found=set()
    visits=0
    def accept(v):
        if v.denominator()==1 and (v*form*v.transpose())[0,0]==9:
            v=v.change_ring(ZZ)
            assert (v*minus%2).is_zero()
            found.add(tuple(v.list()))

    for root in roots:
        for sign in (-1,1):
            right=2*sign*root
            accept(right*plus)
            coordinates=solve(right)
            if coordinates.denominator()!=1 or coordinates*image!=right:
                continue
            representative=coordinates*change[:rank,:]
            offset=representative*R/7
            moving=representative-offset
            need=ZZ(63-(7*moving*form*moving.transpose())[0,0])
            if need<0:
                continue
            vectors,nodes=solver.search(offset,need)
            visits+=nodes
            for v,norm in vectors:
                if norm==need:
                    accept(v+moving)
    return found,visits


def main():
    N,G,_,H=load(str(ROOT/'neighbor-0.sobj'))
    F0,F1,W0,W1,Phi,A0,A1,T=load(str(ROOT/'glue.sobj'))
    F,W,A=(F0,F1),(W0,W1),(A0,A1)
    G0=N.inverse()*G*N.inverse().transpose()
    Hi=H.inverse()
    I=identity_matrix(ZZ,56)
    for side in (0,1):
        source_fixed=(T[side]**4-I).left_kernel().basis_matrix()
        fixed_gram=(source_fixed*F[side]*source_fixed.transpose()/7).change_ring(ZZ)
        assert fixed_gram.nrows()==8 and fixed_gram.det()==1
        shell=run_enumerator(compile_enumerator('build-orbit'),fixed_gram.rows(),1,max_print=16)
        assert shell['counts']=={1:16} and len(shell['vectors'])==8 and shell['untabulated']==0
        signed=[sign*matrix(ZZ,[u])*source_fixed for u,_ in shell['vectors'] for sign in (-1,1)]
        assert all((u*F[side]*u.transpose())[0,0]==7 and u*T[side]**4==u for u in signed)
        assert len({tuple(v.list()) for v in signed})==16
        other=1-side
        chart=Phi if side==0 else Phi.change_ring(GF(2)).inverse().change_ring(ZZ)
        assert T[side].change_ring(GF(2))*chart.change_ring(GF(2))==chart.change_ring(GF(2))*T[other].change_ring(GF(2))
        roots=load(str(ROOT/f'sign-0-{other}-four-candidates.sobj'))
        assert all((root*F[other]*root.transpose())[0,0]==4 for root in roots)
        possible,nodes=targets(F[other],T[other]**4,roots)
        table={}
        for v in possible:
            row=matrix(ZZ,[v])
            key=tuple((row%2).list()),int((row*A[other])[0,0]%29)
            table.setdefault(key,[]).append(row)
        for v in signed:
            key=tuple((v*chart%2).list()),int(-(v*A[side])[0,0]%29)
            for u in table.get(key,()):
                x=((v*W[side]+u*W[other])*N/2).change_ring(ZZ)
                assert (x*Hi).denominator()==1 and (x*G0*x.transpose())[0,0]==8
                save_short_witness(x,8)
                raise RuntimeError('Found norm eight in a short torus orbit')
        print('Sign',side,'all 16 fixed norm-seven vectors excluded, target candidates',len(possible),
              'rank-eight affine nodes',nodes,flush=True)
    print('Both short signed-seven torus orbit sets are completely excluded.',flush=True)


if __name__=='__main__':
    main()
