"""Exact gluing of two short projections to the same sign at different order-29 positions."""
from argparse import ArgumentParser
from collections import deque
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, identity_matrix, load, matrix

from check_inputs import load_matrix
from involutive_order3_fibers import left_coordinates, save_short_witness
from order29_reflection_parity import GRAM_DIGEST
from signed_eight_four_six_match import checksum
from signed_seven_boundary_unit_match import chunks
from signed_seven_inventory_phase import sources


ROOT = Path('involutive-neighbors')
CHUNK = 32768


class Join:
    def __init__(self,package,side,difference):
        folder = package/'lattices'/'L112.15'
        path = folder/'gram.txt'
        assert checksum(path) == GRAM_DIGEST
        self.public = load_matrix(path)
        raw = load_matrix(folder/'generators.txt')
        self.A,self.B = raw[:112],raw[112:]
        C0 = self.A*self.B.inverse()*self.A*self.B
        N,G,_,H = load(str(ROOT/'neighbor-0.sobj'))
        self.N,self.H = N,H
        I = identity_matrix(ZZ,112)
        Ni = N.inverse()
        C = (N*C0*Ni).change_ring(ZZ)
        _,J0,_ = load('quaternion-split.sobj')
        J = (N*J0*Ni).change_ring(ZZ)
        assert N*self.public*N.transpose() == G
        assert C**29 == I and J**2 == I and J*C*J == C.inverse()
        assert C*G*C.transpose() == G
        Z = (H*Ni).change_ring(ZZ)
        assert (Z*C*Z.inverse()).denominator() == 1
        AN = (N*self.A*Ni).change_ring(ZZ)
        assert AN*J == J*AN and (Z*AN*Z.inverse()).denominator() == 1
        action = tuple(i for i in range(1,29) if self.A*C0*self.A.inverse() == C0**i)
        assert len(action) == 1
        powers = {pow(action[0],j,29) for j in range(14)}
        assert powers == {i*i%29 for i in range(1,29)} and 2 not in powers
        assert difference in (1,2)
        F0,F1,W0,W1,*_ = load(str(ROOT/'glue.sobj'))
        W,F = (W0,W1)[side],(F0,F1)[side]
        self.form = F
        assert W*J == (-1)**side*W and W*G*W.transpose() == 2*F
        projection = I+(-1)**side*J
        coordinate = left_coordinates(W)
        first = coordinate(projection).change_ring(ZZ)
        second = coordinate(C**difference*projection).change_ring(ZZ)
        assert first*W == projection and second*W == C**difference*projection
        self.map = first.augment(second)
        assert abs(self.map.det()) == 29**2 and self.map.nrows() == 112
        pair_basis = Z*self.map
        assert abs(pair_basis.det()) == 29**3
        assert (29*pair_basis.inverse()).denominator() == 1
        quotient = pair_basis.change_ring(GF(29)).right_kernel().basis_matrix().transpose()
        assert quotient.ncols() == quotient[:56].rank() == quotient[56:].rank() == 3
        field = GF(29)
        projected = first.change_ring(field)*quotient[:56]
        delta = C.change_ring(field)-1
        print('Signed-center tag ranks',projected.rank(),(delta*projected).rank(),
              (delta**2*projected).rank(),'span under translation',projected.augment(delta*projected).rank(),
              flush=True)
        self.tags = tuple(np.asarray(block.change_ring(ZZ).rows(),dtype=np.int64)
                          for block in (quotient[:56],-quotient[56:]))
        self.inverse = self.map.inverse()
        denominator = self.inverse.denominator()
        assert denominator%2 == 1
        f2 = GF(2)
        parity = matrix(f2,[(C**(2*j)*J*G).diagonal() for j in range(29)]).transpose()
        chart = (denominator*self.inverse).change_ring(ZZ).change_ring(f2)*parity
        assert chart.rank() == 28 and sum(chart.columns()).is_zero()
        marked = load(str(ROOT/f'order29-odd-center-syndrome-{side}.sobj'))
        assert marked.base_ring() == f2 and marked.rank() == 14
        for position,start in ((0,0),(difference,56)):
            rows = matrix(f2,[(chart.column((position+j)%29)+chart.column((position-j)%29)).list()
                              for j in range(1,15)]).transpose()
            assert rows[start:start+56] == marked
            assert rows[56-start:112-start].is_zero()
        print('Verified both fourteen-bit parity signatures from the fixed Gram.',flush=True)
        W_other = (W1,W0)[side]
        self.other_form = (F1,F0)[side]
        other_projection = I-(-1)**side*J
        other_coordinates = left_coordinates(W_other)(other_projection).change_ring(ZZ)
        assert other_coordinates*W_other == other_projection
        self.other_map = self.inverse*other_coordinates
        Q = self.inverse*G*self.inverse.transpose()
        assert Q == (block_fixed_form(F)+self.other_map*self.other_form*self.other_map.transpose())/2
        self.scale = int(Q.denominator())
        assert Q.is_symmetric()
        M = (self.scale*Q).change_ring(ZZ)
        self.blocks = [np.asarray(R.rows(),dtype=np.int64)
                       for R in (M[:56,:56],2*M[:56,56:],M[56:,56:])]
        self.turn = difference
        print('Verified signed pair map',side,difference,'index',abs(pair_basis.det()),
              'quotient exponent 29; exact norm denominator',self.scale,flush=True)

    def key(self,rows,which):
        return ((rows%29)@self.tags[which]%29)@np.asarray([1,29,29**2],dtype=np.int64)

    def recover(self,first,second):
        pair = matrix(ZZ,[first.tolist()+second.tolist()])
        row = pair*self.inverse*self.N
        assert (row*self.H.inverse()).denominator() == 1 and row.denominator() == 1
        return row.change_ring(ZZ)

    def control(self):
        x = load_matrix(Path('../../classification/lattices/L112.15/norm10.txt'))
        f = GF(29)
        quotient = (29*self.H.inverse()).change_ring(ZZ).change_ring(f)
        start = x.change_ring(f)
        seen = {tuple(start.row(0))}
        queue = deque([(start,())])
        while queue:
            v,word = queue.popleft()
            if (v*quotient).is_zero():
                break
            for i,g in enumerate((self.A,self.B)):
                y = v*g.change_ring(f)
                key = tuple(y.row(0))
                if key not in seen:
                    seen.add(key)
                    queue.append((y,word+(i,)))
        else:
            raise AssertionError('Could not mark the fixed norm-ten witness')
        for i in word:
            x *= (self.A,self.B)[i]
        pair = (x*self.N.inverse()*self.map).change_ring(ZZ)
        a,b = (np.asarray([s],dtype=np.int64) for s in (pair.list()[:56],pair.list()[56:]))
        assert self.key(a,0)[0] == self.key(b,1)[0] and self.recover(a[0],b[0]) == x
        l,k,r = self.blocks
        length = int(((a@l)*a).sum()+((a@k)*b).sum()+((b@r)*b).sum())
        assert length == 10*self.scale and (x*self.public*x.transpose())[0,0] == 10
        print('The fixed norm-ten witness passed the exact signed pair control.',flush=True)
        return x,a,b

    def prepare(self,left):
        L,K,_ = self.blocks
        lower = np.asarray(left,dtype=np.int64)
        labels = self.key(lower,0)
        order = np.argsort(labels)
        self.first,self.keys = lower[order],labels[order]
        self.left_cap = int(np.abs(self.first).max())
        cap = max(int(np.abs(M).max()) for M in self.blocks)
        assert 3*56**2*self.left_cap**2*cap < 2**62
        self.first_cross = self.first@K
        self.left_norm = ((self.first@L)*self.first).sum(axis=1)

    def scan(self,right):
        R = self.blocks[-1]
        realR = R.astype(float)
        count = 0
        for rows in right:
            right_cap = int(np.abs(rows).max(initial=0))
            magnitude = 3*56**2*max(self.left_cap,right_cap)**2*max(
                int(np.abs(M).max()) for M in self.blocks)
            assert magnitude < 2**62
            tags = self.key(rows,1)
            lo = np.searchsorted(self.keys,tags,side='left')
            hi = np.searchsorted(self.keys,tags,side='right')
            sizes = hi-lo
            indices = np.repeat(np.arange(len(rows)),sizes)
            which = np.repeat(lo-np.cumsum(sizes)+sizes,sizes)+np.arange(len(indices))
            if magnitude < 2**53:
                exact = rows.astype(float)
                b = (((exact@realR)*exact).sum(axis=1)).astype(np.int64)
            else:
                b = ((rows@R)*rows).sum(axis=1)
            norm = self.left_norm[which]+b[indices]+(self.first_cross[which]*rows[indices]).sum(axis=1)
            for i in np.flatnonzero(norm == self.scale*8):
                witness = self.recover(self.first[which[i]],rows[indices[i]])
                assert (witness*self.public*witness.transpose())[0,0] == 8
                save_short_witness(witness,8)
                raise RuntimeError('Found an exact norm-eight point from two signed projections')
            count += len(indices)
        return count


def block_fixed_form(F):
    zero = matrix(ZZ,56,56)
    return F.augment(zero).stack(zero.augment(zero))


def signed_five(side,sign_rep):
    path = ROOT/f'shell-{side}-5.sobj'
    rows = [tuple(map(int,x.list())) for x in load(str(path))]
    assert 2*len(rows) == (58688,56896)[side]
    assert len({min(row,tuple(-v for v in row)) for row in rows}) == len(rows)
    vectors = np.asarray(rows,dtype=np.int64)
    if not sign_rep:
        vectors = np.concatenate((vectors,-vectors))
    print('Signed-five vectors',side,len(vectors),'source SHA-256',checksum(path),flush=True)
    return vectors


def batches(vectors):
    for i in range(0,len(vectors),CHUNK):
        yield vectors[i:i+CHUNK]


def rotated_batches(vectors,T,form,norm):
    operators = [np.asarray((T**j).rows(),dtype=np.int64) for j in range(14)]
    for source in vectors:
        h = int(np.abs(source).max())
        for action in operators:
            assert 56*h*int(np.abs(action).max()) < 2**62
            rows = source@action
            h1 = int(np.abs(rows).max())
            assert 56**2*h1**2*int(np.abs(form).max()) < 2**53
            real = rows.astype(float)
            assert np.all(((real@form.astype(float))*real).sum(axis=1) == norm)
            yield rows
            yield -rows


def main(package,side,difference,second_norm,start,stop,control,seven_files):
    plan = Join(package,side,difference)
    plan.control()
    if control:
        return
    first = signed_five(side,True)
    F = np.asarray(plan.form.rows(),dtype=np.int64)
    assert np.all(((first@F)*first).sum(axis=1) == 5)
    plan.prepare(first)
    if second_norm == 5:
        right = signed_five(side,False)
        assert np.all(((right@F)*right).sum(axis=1) == 5)
        assert start == 0 and stop is None
        print('Exact joined pairs at signed norms five and five',plan.scan(batches(right)),flush=True)
        print('Whole signed-five and signed-five pair case excluded.',flush=True)
        return
    inputs = sources(side)
    _,six,_,T,digests = inputs
    if seven_files:
        for path in seven_files:
            pair_count = plan.scan(rotated_batches(chunks(path,side,inputs),T,F,7))
            print('Exact signed-five and signed-seven input checked',side,difference,path,
                  checksum(path),'compatible pairs',pair_count,flush=True)
        print('All signed-five and signed-seven pairs from the listed files excluded.',flush=True)
        return
    hi = len(six) if stop is None else stop
    assert 0 <= start < hi <= len(six)
    values = six[start:hi]
    print('Signed-six candidate interval',start,hi,'of',len(six),'SHA-256',digests[1],flush=True)
    total = 0
    for j in range(28):
        action = np.asarray((T**j).rows(),dtype=np.int64)
        assert 56*int(np.abs(values).max())*int(np.abs(action).max()) < 2**62
        current = values@action
        cap = int(np.abs(current).max())
        assert 56**2*cap**2*int(np.abs(F).max()) < 2**62
        assert np.all(((current@F)*current).sum(axis=1) == 6)
        total += plan.scan(batches(current))
        print('Completed signed-six torus phase',j,'cumulative compatible pairs',total,flush=True)
    print('All two-projection pairs excluded for the listed signed-six interval.',flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('package',type=Path)
    parser.add_argument('side',type=int,choices=(0,1))
    parser.add_argument('difference',type=int,choices=(1,2))
    parser.add_argument('--second-norm',type=int,choices=(5,6,7),default=5)
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int)
    parser.add_argument('--control',action='store_true')
    parser.add_argument('--seven-files',type=Path,nargs='+')
    args = parser.parse_args()
    assert (args.second_norm == 7) == bool(args.seven_files)
    assert not args.seven_files or (not args.start and args.stop is None)
    main(args.package,args.side,args.difference,args.second_norm,args.start,args.stop,
         args.control,args.seven_files)
