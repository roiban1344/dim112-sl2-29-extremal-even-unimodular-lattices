"""Check the unequal signed possibilities at squared norm six in the marked neighbor."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

from sage.all import GF, ZZ, identity_matrix, load, save

from involutive_neighbor_check import reduce_dual_ordered
from involutive_order3_fast import compile_fast
from involutive_order3_fibers import Fiber, compile_fiber, save_short_witness
from order15_signed_cosets import source_orbits


ROOT=Path('involutive-neighbors')


def main(side,norm,first,last):
    F0,F1,W0,W1,Phi,_,_,T=load(str(ROOT/'glue.sobj'))
    N,G,_,H=load(str(ROOT/'neighbor-0.sobj'))
    F,W=(F0,F1),(W0,W1)
    other=1-side
    if norm==4:
        path=ROOT/f'sign-0-{side}-four-candidates.sobj'
        expected=(4,6)[side]
    else:
        path=ROOT/f'shell-{side}-5.sobj'
        expected=(2096,2032)[side]
    vectors=source_orbits(path,T[side],F[side],norm)
    assert len(vectors)==expected
    last=len(vectors) if last is None else last
    assert 0<=first<=last<=len(vectors)
    with path.open('rb') as stream:
        digest=file_digest(stream,'sha256').hexdigest()
    binary=GF(2)
    assert T[0].change_ring(binary)*Phi.change_ring(binary)==Phi.change_ring(binary)*T[1].change_ring(binary)
    chart=Phi if side==0 else Phi.change_ring(binary).inverse().change_ring(ZZ)
    kernel=2*identity_matrix(ZZ,56)
    change,_=reduce_dual_ordered(kernel*F[other]*kernel.transpose(),26)
    try:
        solver=Fiber(compile_fast(16,56),F[other]/3,change*kernel,True,16)
    except AssertionError:
        solver=Fiber(compile_fiber(),F[other]/3,change*kernel,False,16)
    print('Exact unequal signed neighbor search',side,norm,first,last,len(vectors),'SHA-256',digest,
          'bounded binary64',bool(solver.fast),flush=True)
    nodes=0
    witnesses=[]
    for index in range(first,last):
        v=vectors[index]
        want=v*chart%2
        points,visited=solver.search(want,12-norm)
        nodes+=visited
        for u,q in points:
            x=((v*W[side]+u*W[other])/2).change_ring(ZZ)
            m=(x*G*x.transpose())[0,0]
            assert 0<m<=6 and m%2==0 and 2*m==norm+q and ((u-want)%2).is_zero()
            if (x*N*H.inverse()).denominator()==1:
                save_short_witness(x*N,m)
                raise RuntimeError('A short vector was found in the fixed public Gram lattice')
            witnesses.append((index,x,m))
        if index<first+4 or (index-first+1)%32==0 or index+1==last:
            print('Completed signed source residues',index+1,'of',expected,
                  'neighbor vectors',len(witnesses),'nodes',nodes,flush=True)
    save(witnesses,str(ROOT/f'marked-neighbor-unequal-signed-six-{side}-{norm}-{first}-{last}.sobj'))
    print(f'Exact source interval [{first},{last}) complete with {len(witnesses)} marked neighbor witnesses.',flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('side',type=int,choices=(0,1))
    p.add_argument('norm',type=int,choices=(4,5))
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    a=p.parse_args()
    main(a.side,a.norm,a.start,a.stop)
