"""Reuse one exact affine kernel for all moving fibers with a fixed projection."""
from atexit import unregister
from collections import Counter, defaultdict
from itertools import product

import numpy as np
from sage.all import ZZ, diagonal_matrix, gcd, identity_matrix, matrix

from involutive_order3_fibers import Fiber, left_coordinates
from involutive_order3_fast import compile_fast
from order7_flat_pair_constraints import affine_intersection


def boundary_patterns(sign):
    assert sign in (-1,1)
    patterns=set()
    for a in product(range(2),repeat=3):
        if sum(a)>1:
            continue
        first=tuple(6*(a[j]-a[2]) for j in (0,1))
        for b in product(range(4),repeat=3):
            if sum(a)+sum(b)>3:
                continue
            second=tuple(sign*(3*first[j]-12*(b[j]-b[2])) for j in (0,1))
            patterns.add(first+second)
    return sorted(patterns)


class TetrahedralAffinePlan:
    def __init__(self, target, source, column, rhs):
        self.target=target.target
        self.source_column=source.W*column
        self.column=target.W*column
        self.rhs=[matrix(ZZ,[r]) for r in rhs]
        self.counts=Counter()
        K=self.target.K
        E=(K*self.column).change_ring(ZZ)
        self.moduli=[gcd(c.list()) for c in E.columns()]
        divisors=[m or 1 for m in self.moduli]
        E=matrix(ZZ,[[x//m for x,m in zip(row,divisors)] for row in E.rows()])
        rank=E.rank()
        H,U=E.hermite_form(transformation=True)
        assert U*E==H and abs(U.det())==1 and H[rank:,:].is_zero()
        self.solution=H[:rank,:]
        self.to_solution=left_coordinates(self.solution) if rank else None
        self.lifts=U[:rank,:]*K
        self.modular=None
        self.lower=None
        if rank==len(divisors):
            operator=K*self.column
            metric=K*self.target.metric*K.transpose()
            minimum=(operator.transpose()*metric.inverse()*operator).inverse()
            # Entrywise rounding, followed by subtracting rank units on the
            # diagonal, gives a lower form by the row sum bound.
            scale=2**28
            floor=matrix(ZZ,[[ZZ((scale*x).round()) for x in row]
                             for row in minimum.rows()])-rank*identity_matrix(ZZ,rank)
            assert (minimum-floor/scale).is_positive_definite()
            required_values=[list(r.row(0)) for r in self.rhs]
            if max(map(abs,floor.list()))<2**52 and max(map(abs,self.source_column.list()))<2**45:
                self.lower=(scale,np.asarray(floor.rows(),dtype=np.int64),
                            np.asarray(self.source_column.rows(),dtype=np.int64),
                            np.asarray(required_values,dtype=np.int64))
            inverse=(self.solution*diagonal_matrix(ZZ,divisors)).inverse()
            denominator=inverse.denominator()
            numerator=(denominator*inverse).change_ring(ZZ)
            if 174*denominator<2**48:
                residue_lookup=defaultdict(list)
                for i,r in enumerate(self.rhs):
                    residue_lookup[tuple(map(int,(r*numerator%denominator).row(0)))].append(i)
                self.modular=(int(denominator),numerator,
                    np.asarray((self.source_column*numerator%denominator).rows(),dtype=np.int64),
                    np.asarray((K*self.column*numerator%(174*denominator)).rows(),dtype=np.int64),
                    dict(residue_lookup))
        kernel=U[rank:,:]*K
        assert (kernel*self.column).is_zero() and kernel.nrows()==40-rank
        gram=kernel*self.target.metric*kernel.transpose()
        transform=gram.LLL_gram().transpose()
        assert abs(transform.det())==1
        kernel=transform*kernel
        self.fiber=None
        try:
            self.fiber=Fiber(compile_fast(64,kernel.nrows()),self.target.F,kernel,True)
        except AssertionError:
            pass
        if self.fiber is not None:
            self.inverse=self.fiber.gram.inverse()
            self.maximum=max(map(abs,self.fiber.gram.list()))

    def close(self):
        if self.fiber is not None:
            unregister(self.fiber.close)
            self.fiber.close()

    def eligible(self,source_rows,target_coefficients,fixed,budgets=None):
        """Batch the quotient and a rigorous quadratic lower bound for each right side."""
        accepted=np.ones((len(source_rows),len(self.rhs)),dtype=bool)
        if not len(source_rows):
            return accepted
        maximum=int(np.max(np.abs(source_rows)))
        if self.modular is not None:
            mod,N,A,B,desired=self.modular
            if 56*maximum*int(np.max(np.abs(A)))<2**62:
                fixed_value=(174*fixed*self.column*N).change_ring(ZZ)
                fixed_mod=np.asarray((fixed_value%(174*mod)).row(0),dtype=np.int64)
                target=(target_coefficients@B+fixed_mod)%(174*mod)
                assert np.all(target%174==0)
                present=((source_rows@A)%mod+target//174)%mod
                accepted.fill(False)
                for i,actual in enumerate(present.tolist()):
                    indices=desired.get(tuple(actual))
                    if indices is not None:
                        accepted[i,indices]=True
                self.counts['batched-integer']+=int(np.count_nonzero(~accepted.any(axis=1)))
        if self.lower is not None and budgets is not None:
            scale,form,cols,values=self.lower
            fixed_pairing=fixed*self.column
            denominator=int(fixed_pairing.denominator())
            size=denominator*(56*maximum*int(np.max(np.abs(cols)))+int(np.max(np.abs(values))))
            size+=max(map(abs,(denominator*fixed_pairing).list()))
            maximum_budget=int(np.max(np.abs(budgets),initial=0))
            if (len(self.moduli)**2*size**2*max(1,int(np.max(np.abs(form))))<2**62 and
                    denominator**2*scale*maximum_budget<2**62):
                shift=np.asarray((denominator*fixed_pairing).change_ring(ZZ).row(0),dtype=np.int64)
                value=denominator*(source_rows@cols)+shift
                for i in np.flatnonzero(accepted.any(axis=0)):
                    desired=denominator*values[i]
                    indices=np.flatnonzero(accepted[:,i])
                    residual=value[indices]-desired
                    low=((residual@form)*residual).sum(axis=1)
                    keep=low<=denominator**2*scale*budgets[indices]
                    accepted[indices,i]=keep
                    self.counts['batched-continuous']+=int(np.count_nonzero(~keep))
        return accepted

    def search(self,known,move,fixed,bound,eligible=None):
        subtract=known*self.source_column+(move+fixed)*self.column
        assert subtract.denominator()==1
        nodes=0
        matches=[]
        right_sides=self.rhs if eligible is None else (self.rhs[i] for i in np.flatnonzero(eligible))
        for desired in right_sides:
            residual=(desired-subtract).change_ring(ZZ)
            if any((mult and value%mult) or (not mult and value)
                   for value,mult in zip(residual.row(0),self.moduli)):
                self.counts['column']+=1
                continue
            right=matrix(ZZ,[[v//(m or 1) for v,m in zip(residual.row(0),self.moduli)]])
            if self.to_solution is None:
                assert right.is_zero()
                centered=move
            else:
                x=self.to_solution(right)
                if x.denominator()!=1 or x*self.solution!=right:
                    self.counts['integer']+=1
                    continue
                centered=move+x*self.lifts
            assert (centered+fixed)*self.column==desired-known*self.source_column
            if self.fiber is None:
                hits,why=affine_intersection(self.target.K,centered,fixed,self.target.metric,
                                             self.column,bound,desired-known*self.source_column)
                if hits is None:
                    return None,nodes
                matches.extend(hits)
                self.counts[why]+=1
                continue
            hits, visited=self.enumerate(centered,bound)
            nodes+=visited
            matches.extend(hits)
        return matches,nodes

    def enumerate(self,move,bound):
        part=self.fiber
        col=(part.Kdual.transpose()*move.transpose()).change_ring(ZZ)
        parameters=col.transpose()*self.inverse
        value=ZZ((move*part.metric*move.transpose())[0,0])
        residual=value-(parameters*col)[0,0]
        assert residual>=0
        if residual>bound:
            self.counts['continuous']+=1
            return [],0
        shift=matrix(ZZ,[[ZZ(v.round()) for v in parameters.row(0)]])
        move-=shift*part.K
        parameters-=shift
        col=(parameters*part.gram).change_ring(ZZ).row(0)
        whole=ZZ((move*part.metric*move.transpose())[0,0])
        assert whole-(parameters*col)[0]==residual
        removed=residual.floor()
        column_constant=whole+1-removed
        final_bound=bound+1-removed
        assert part.n**2*64**2*max(self.maximum,column_constant,max(map(abs,col)))<2**126
        assert max(column_constant,max(map(abs,col)))<2**63
        centred=(parameters*part.upper.transpose()).row(0)
        # The visitor uses a top diagonal 1, which is an outward relaxation
        # of the actual remaining diagonal 1+(residual-floor(residual)).
        raw=part.fast_output(final_bound-1,col,column_constant,centred)
        assert raw[-2].endswith(': 0') and raw[-1]=='done'
        self.counts['enumerated']+=1
        matches=[]
        verified=Counter()
        reported={}
        for line in raw:
            if line.startswith('vector of norm '):
                a,b=line.split(':')
                shifted=int(a.split()[-1])
                y=[int(v) for v in b.split()]
                assert y[-1]==1 and max(map(abs,y[:-1]))<=64
                found=move+matrix(ZZ,[y[:-1]])*part.K
                p=shifted-1+removed
                assert (found*part.metric*found.transpose())[0,0]==p<=bound
                assert (found*self.column)==(move*self.column)
                matches.append((found,p))
                verified[shifted]+=1
            elif line.startswith('nonzero vectors of norm '):
                norm, number=line.rsplit(' ',2)[-2:]
                reported[int(norm[:-1])]=int(number)//2
        assert verified==reported
        visits=int(next(line.split()[1] for line in raw if line.startswith('nodes ')))
        return matches,visits
