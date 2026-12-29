"""Search marked signed cosets through four orthogonal order-fifteen blocks."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path
from time import monotonic

from sage.all import GF, ZZ, load, matrix

from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates, save_short_witness
from involutive_order3_fast import compile_fast
from involutive_shell import key
from lib.exact import ldl_exact
from order15_final_fiber import LastBlock
from order15_zero_projection_fibers import make_source


ROOT = Path('involutive-neighbors')


def checksum(path):
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


class SignedCoset:
    def __init__(self, representative, side, form, W, alpha, maximum, flag):
        path = ROOT/f'order15-projection-chain-{representative}.sobj'
        blocks, data, *_ = load(str(path))
        coords = left_coordinates(W)
        self.projections = [coords(W*P) for P in blocks]
        self.lifts = []
        self.visitors = []
        self.alpha = alpha
        self.metric = 15*form
        last = LastBlock(form, data[side][-1][0].change_ring(ZZ), alpha, maximum,
                         f'{representative}-{side}')
        self.mod29_correction = last.correction
        for index, (image, lift, _, _) in enumerate(data[side][:-1]):
            lift = 2*lift
            lift -= (lift*alpha%29)*last.correction
            assert (lift%2).is_zero() and (lift*alpha%29).is_zero()
            assert all((lift*P).is_zero() for P in self.projections[:index])
            assert lift*self.projections[index] == 2*image
            self.lifts.append(lift)
            if not flag:
                self.visitors.append(make_source(form, 2*image, maximum))
        if flag:
            flagged = last.engine.K
            for lift in reversed(self.lifts):
                flagged = flagged.stack(lift)
            assert abs(flagged.det())==29*2**56
            assert (flagged%2).is_zero() and (flagged*alpha%29).is_zero()
            flagged = size_reduce(flagged,form)
            try:
                self.single = Fiber(compile_fast(16,56),form/3,flagged,True,16)
            except AssertionError:
                self.single = Fiber(compile_fiber(),form/3,flagged,False,16)
            print('One flag-ordered visitor uses',
                  'bounded binary64' if self.single.fast else 'outward interval',flush=True)
        else:
            self.single = None
            self.visitors.append(last.engine)
        self.calls = [0]*4
        self.nodes = [0]*4
        print('Target sign',side,'successive ranks',[(v.n,bool(v.fast)) for v in self.visitors],
              'fixed chain SHA-256',checksum(path),flush=True)

    def search(self, residue, mod29, limit):
        initial = residue + ((mod29-(residue*self.alpha)[0,0])%29)*self.mod29_correction
        assert ((initial-residue)%2).is_zero() and (initial*self.alpha)[0,0]%29 == mod29
        if self.single is not None:
            assert limit%15==0
            points, nodes = self.single.search(initial,limit//15)
            self.calls[3] += 1
            self.nodes[3] += nodes
            for point,norm in points:
                if norm == limit//15:
                    assert ((point-residue)%2).is_zero() and (point*self.alpha)[0,0]%29==mod29
                    yield point.change_ring(ZZ)
            return
        minima = []
        for P in self.projections:
            y = initial*P
            minima.append(ZZ((y*self.metric*y.transpose())[0,0])%4)

        def visit(index, center, remaining):
            allotted = remaining - sum(minima[index+1:])
            if allotted<minima[index] or (remaining-sum(minima[index:]))%4:
                return
            y = center*self.projections[index]
            finder = self.visitors[index]
            points, nodes = finder.search(y, allotted)
            self.calls[index] += 1
            self.nodes[index] += nodes
            for point,norm in points:
                assert norm%4 == minima[index]
                if index==3:
                    if norm==remaining:
                        answer = (point+center-y).change_ring(ZZ)
                        assert ((answer-residue)%2).is_zero() and (answer*self.alpha)[0,0]%29 == mod29
                        assert (answer*self.metric*answer.transpose())[0,0] == limit
                        yield answer
                    continue
                lift_coords = finder.coordinates(point-y).change_ring(ZZ)
                yield from visit(index+1,center+lift_coords*self.lifts[index],remaining-norm)

        yield from visit(0, initial, limit)


def size_reduce(rows, form):
    gram = rows*form*rows.transpose()
    diag, upper = ldl_exact(gram.rows())
    upper = matrix(upper)
    transform = matrix(ZZ, rows.nrows(), rows.nrows())
    for i in range(rows.nrows()):
        transform[i,i] = 1
        coeff = upper.column(i)
        for j in reversed(range(i)):
            step = ZZ(coeff[j].round())
            transform[i,:] -= step*transform[j,:]
            coeff -= step*upper.column(j)
        upper.set_column(i,coeff)
    reduced = transform*rows
    assert abs(transform.det())==1
    check,coeff = ldl_exact((reduced*form*reduced.transpose()).rows())
    assert check==diag
    assert matrix(coeff)==upper and all(abs(upper[i,j])<=1/2 for j in range(56) for i in range(j))
    return reduced


def source_orbits(path, action, form, required):
    vectors = load(str(path))
    remaining = {key(v) for v in vectors}
    assert len(remaining) == len(vectors)
    assert all((v*form*v.transpose())[0,0] == required for v in vectors)
    result = []
    for representative in sorted(remaining):
        if representative not in remaining:
            continue
        v = matrix(ZZ,[representative])
        result.append(v)
        for i in range(14):
            remaining.remove(key(v))
            v *= action
        assert v == -result[-1]
    assert not remaining
    return result


def main(rep, source, first, stop, control, flag):
    F0,F1,W0,W1,Phi,A0,A1,actions = load(str(ROOT/'glue.sobj'))
    N,G,_,H = load(str(ROOT/'neighbor-0.sobj'))
    forms, bases, alpha = (F0,F1), (W0,W1), (A0,A1)
    target = 1-source
    solver = SignedCoset(rep,target,forms[target],bases[target],alpha[target],240,flag)
    if control:
        example = load(str(ROOT/f'sign-0-{target}-four-candidates.sobj'))[0]
        assert example*forms[target]*example.transpose() == matrix(ZZ,[[4]])
        answers = list(solver.search(example%2,(example*alpha[target])[0,0]%29,60))
        assert example in answers
        print('Exact control at target squared norm four',len(answers),solver.calls,solver.nodes,flush=True)
        return
    glue = Phi if source==0 else Phi.change_ring(GF(2)).inverse().change_ring(ZZ)
    path = ROOT/f'shell-{source}-5.sobj'
    orbits = source_orbits(path,actions[source],forms[source],5)
    counts = (2096,2032)
    assert len(orbits) == counts[source] and 0<=first<=stop<=len(orbits)
    print('Signed five shell',source,counts[source],checksum(path),flush=True)
    G0 = N.inverse()*G*N.inverse().transpose()
    Hi = H.inverse()
    time = monotonic()
    for position in range(first,stop):
        u = orbits[position]
        for v in solver.search(u*glue%2,-(u*alpha[source])[0,0]%29,165):
            x = ((u*bases[source]+v*bases[target])*N/2).change_ring(ZZ)
            assert (x*Hi).denominator()==1 and (x*G0*x.transpose())[0,0]==8
            save_short_witness(x,8)
            raise RuntimeError('Found norm eight in the fixed Gram lattice')
        print(f'Checked {position+1}/{len(orbits)} residues; calls {solver.calls}; nodes {solver.nodes}; '
              f'elapsed {monotonic()-time:.2f}s',flush=True)
    print(f'Requested orbit interval [{first},{stop}) fully excluded.',flush=True)


if __name__=='__main__':
    cli = ArgumentParser()
    cli.add_argument('representative',type=int,choices=(0,1))
    cli.add_argument('source',type=int,choices=(0,1))
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--stop',type=int,default=0)
    cli.add_argument('--control',action='store_true')
    cli.add_argument('--flag',action='store_true')
    args = cli.parse_args()
    main(args.representative,args.source,args.start,args.stop,args.control,args.flag)
