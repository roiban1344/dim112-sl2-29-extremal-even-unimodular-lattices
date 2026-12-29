"""An exact rank-32 last block with binary and index-29 gluing."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from sage.all import GF, QQ, ZZ, identity_matrix, load, matrix, save

from check_inputs import load_matrix
from involutive_neighbor_check import reduce_dual_ordered
from involutive_order3_fast import compile_fast
from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates


ROOT=Path('involutive-neighbors')


class LastBlock:
    def __init__(self,F,basis,alpha,maximum,cache=None):
        self.K=basis
        self.alpha=alpha
        self.batch=None
        self.binary=basis.change_ring(GF(2))
        assert self.binary.rank()==basis.nrows()==32
        values=(basis*alpha).column(0)
        pivot=next(i for i in range(32) if values[i]%29)
        self.correction=ZZ(2*values[pivot]).inverse_mod(29)*2*basis[pivot:pivot+1,:]
        constraint=2*identity_matrix(ZZ,32)
        for i in range(32):
            constraint[i,pivot]=58 if i==pivot else -2*((values[i]*values[pivot].inverse_mod(29))%29)
        assert abs(constraint.det())==29*2**32 and all(x%29==0 for x in constraint*values)
        unreduced=constraint*basis
        path=ROOT/f'order15-last-fiber-{cache}.sobj' if cache else None
        if path and path.is_file():
            reduce,old=load(str(path))
            assert old==unreduced and abs(reduce.det())==1
        else:
            reduce,_=reduce_dual_ordered((unreduced*F*unreduced.transpose()).change_ring(ZZ),20)
            if path:
                temporary=path.with_suffix('.next.sobj')
                save((reduce,unreduced),str(temporary))
                temporary.replace(path)
        kernel=reduce*unreduced
        assert (kernel%2).is_zero() and (kernel*alpha%29).is_zero()
        try:
            self.engine=Fiber(compile_fast(maximum,32),5*F,kernel,True,maximum)
        except AssertionError:
            self.engine=Fiber(compile_fiber(),5*F,kernel,False,maximum)

    def search(self,lift,project,want2,want29,target):
        residue=(want2-lift).change_ring(GF(2))
        if residue.row(0) not in self.binary.row_space():
            return [],0
        lift=lift+self.binary.solve_left(residue).change_ring(ZZ)*self.K
        lift=lift+((want29-(lift*self.alpha)[0,0])%29)*self.correction
        assert (lift-want2).change_ring(GF(2)).is_zero() and (lift*self.alpha)[0,0]%29==want29
        fixed=lift*(identity_matrix(ZZ,56)-project)
        # The orthogonal offset can have a fractional squared norm. Use a
        # multiple of 15 in the moving block and add the fixed part afterwards.
        rows,nodes=self.engine.search(lift*project,target)
        return [(v+fixed,n) for v,n in rows if n==target],nodes

    def prepare_batch(self,project):
        if not self.engine.fast:
            return
        pivots = list(self.binary.pivots())
        inverse = self.binary[:,pivots].inverse().change_ring(ZZ)
        center = self.engine.coordinates(project)
        assert center*self.engine.K == project
        denom = int(center.denominator())
        width = self.engine.n
        G = self.engine.gram
        dyadic = matrix(ZZ,width,width,[ZZ((x*2**36).round()) for x in self.engine.upper.list()])
        # These bounds cover the centered Gram product and evaluating all dyadic terms.
        assert width**2*(denom//2)**2*int(max(map(abs,G.list())))<2**62
        assert width*(denom//2)*int(max(map(abs,dyadic.list())))<2**62
        self.batch = (pivots,np.asarray(inverse.rows(),dtype=np.int64),
                      np.asarray(self.binary.change_ring(ZZ).rows(),dtype=np.int64),
                      denom,np.asarray(((denom*center).change_ring(ZZ)%denom).rows(),dtype=np.int64),
                      np.asarray(G.rows(),dtype=np.int64),np.asarray(dyadic.rows(),dtype=np.int64))

    def search_batch(self,lift,project,wants2,wants29,targets):
        """Run all short target searches with exact centered coordinate numerators."""
        if self.batch is None:
            for i,(want2,want29,target) in enumerate(zip(wants2,wants29,targets)):
                found,nodes=self.search(lift,project,matrix(ZZ,[want2.tolist()]),int(want29),int(target))
                yield i,found,nodes
            return
        pivots,inverse,binary,denom,center,gram,dyadic=self.batch
        origin=np.asarray((lift%2).row(0),dtype=np.int64)
        rhs=(wants2-origin)%2
        coeff=(rhs[:,pivots]@inverse)%2
        valid=np.flatnonzero(np.all((coeff@binary)%2==rhs,axis=1))
        if not len(valid):
            return
        coeff=coeff[valid]
        shift=(wants29[valid]-int((lift*self.alpha)[0,0]%29)
               -coeff@np.asarray((self.K*self.alpha%29).column(0),dtype=np.int64))%29
        lifts=np.asarray((lift%denom).row(0),dtype=np.int64)+coeff@np.asarray((self.K%denom).rows(),dtype=np.int64)
        lifts+=shift[:,None]*np.asarray((self.correction%denom).row(0),dtype=np.int64)
        assert 56*(denom-1)**2<2**62
        centered=(((lifts%denom)@center)+denom//2)%denom-denom//2
        col=centered@gram
        lengths=(col*centered).sum(axis=1)
        assert np.all(col%denom==0) and np.all(lengths%denom**2==0)
        extras=(centered@dyadic.T)/(denom*2**36)
        budgets=[int(targets[i]) for i in valid]
        assert all(0<=n<self.engine.fast.max_bound for n in budgets)
        raw_records=self.engine.fast_output_many((bound,b,int(d),e) for bound,b,d,e in
                                                  zip(budgets,col//denom,lengths//denom**2+1,extras))
        for i,c,bound,raw in zip(valid,centered,budgets,raw_records):
            if len(raw)==3:
                assert raw[0].startswith('nodes ') and raw[1].endswith(': 0')
                yield int(i),[],int(raw[0].split()[1])
                continue
            points,nodes=self.engine.decode(raw,matrix(QQ,[c.tolist()])/denom,bound)
            fixed=lift-lift*project
            answers=[(v+fixed,n) for v,n in points if n==bound]
            for v,_ in answers:
                assert np.array_equal(np.asarray((v%2).row(0),dtype=np.int64),wants2[i])
                assert (v*self.alpha)[0,0]%29==int(wants29[i])
            yield int(i),answers,nodes


def control(package,rep):
    F0,F1,W0,W1,Phi,A0,A1,_=load(str(ROOT/'glue.sobj'))
    N,G,_,H=load(str(ROOT/'neighbor-0.sobj'))
    blocks,data,*_=load(str(ROOT/f'order15-projection-chain-{rep}.sobj'))
    folder=package/'lattices/L112.15'
    G0=load_matrix(folder/'gram.txt')
    generators=load_matrix(folder/'generators.txt')
    A,B=generators[:112],generators[112:]
    witness=load_matrix(Path('../L112.15-norm10.txt'))
    inverse=H.inverse()
    visit={tuple(witness.list())}
    queue=[witness]
    for v in queue:
        if (v*inverse).denominator()==1:
            x=(v*N.inverse()).change_ring(ZZ)
            assert (v*G0*v.transpose())[0,0]==10 and N*G0*N.transpose()==G
            break
        for g in (A,B):
            y=v*g
            key=tuple(y.list())
            if key not in visit:
                visit.add(key)
                queue.append(y)
    else:
        raise AssertionError('No marked orbit representative in H')
    pieces=(2*x*W0.stack(W1).inverse()).change_ring(ZZ)
    signs=(pieces[:,:56],pieces[:,56:])
    reverse=Phi.change_ring(GF(2)).inverse().change_ring(ZZ)
    for side,(F,W,alpha,other,map2) in enumerate(((F0,W0,A0,A1,reverse),(F1,W1,A1,A0,Phi))):
        basis=data[side][-1][0].change_ring(ZZ)
        project=left_coordinates(W)(W*blocks[-1])
        actual=signs[side]
        known=signs[1-side]
        current=actual*project
        target=ZZ(15*(current*F*current.transpose())[0,0])
        solver=LastBlock(F,basis,alpha,240,f'{rep}-{side}')
        shifted=actual+basis[:1,:]
        answer,nodes=solver.search(shifted,project,known*map2,-(known*other)[0,0]%29,target)
        assert (actual,target) in answer
        method='bounded binary64' if solver.engine.fast else 'outward interval'
        print('Exact positive control',rep,side,'fixed rank 24, moving rank 32, nodes',nodes,method,flush=True)
        solver.prepare_batch(project)
        want2=np.asarray((known*map2%2).rows(),dtype=np.int64)
        residues=np.asarray([int(-(known*other)[0,0]%29),int((1-(known*other)[0,0])%29)])
        checked=list(solver.search_batch(shifted,project,np.repeat(want2,2,axis=0),residues,
                                         np.asarray([int(target)]*2)))
        assert [i for i,_,_ in checked]==[0,1]
        altered,_=solver.search(shifted,project,known*map2,int(residues[1]),target)
        for (_,computed,_),correct in zip(checked,(answer,altered)):
            assert {(tuple(v.list()),n) for v,n in computed}=={(tuple(v.list()),n) for v,n in correct}
        print('Exact batch controls',rep,side,'nodes',[visits for _,_,visits in checked],flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('package',type=Path)
    p.add_argument('rep',type=int,choices=(0,1))
    args=p.parse_args()
    control(args.package,args.rep)
