"""Check the remaining norm-six fibers once both signed norms must be six."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, block_matrix, identity_matrix, load, matrix

from involutive_neighbor_check import reduce
from involutive_order3_fibers import Fiber, SignedPart
from involutive_order3_fast import compile_fast


class CyclicParitySource:
    """Intersect one moving affine coset with the necessary cyclic congruences."""

    def __init__(self, exe, side, part):
        path = Path(f'involutive-neighbors/signed-six-cyclic-parity-basis-{side}.sobj')
        rows, gram = load(str(path))
        assert abs(rows.det()) == 2**14 and gram == rows*part.F*rows.transpose()
        self.check = rows.change_ring(GF(2)).right_kernel().basis_matrix().transpose()
        assert self.check.ncols() == 14
        self.image = part.K.change_ring(GF(2))*self.check
        self.allowed = self.image.row_space()
        rank = self.image.rank()
        coefficients = (2*identity_matrix(ZZ,40)).stack(
            self.image.left_kernel().basis_matrix().change_ring(ZZ)).hermite_form(
                include_zero_rows=False)
        assert abs(coefficients.det()) == 2**rank
        assert (coefficients.change_ring(GF(2))*self.image).is_zero()
        basis = coefficients*part.K
        change, reduced = reduce(basis*part.F*basis.transpose(), 28)
        basis = change*basis
        assert basis*part.F*basis.transpose() == reduced
        self.moving = part.K
        self.fiber = Fiber(exe, part.F, basis, True)
        print('Moving cyclic parity rank',rank,'index',2**rank,flush=True)

    def search(self, lift, fixed, bound):
        rhs = lift.change_ring(GF(2))*self.check
        if rhs.row(0) not in self.allowed:
            return [], 0
        correction = self.image.solve_left(rhs).change_ring(ZZ)
        lift = lift + correction*self.moving
        assert (lift.change_ring(GF(2))*self.check).is_zero()
        return self.fiber.search(lift-fixed,bound)


def prepare():
    N,NG,_,H = load('involutive-neighbors/neighbor-0.sobj')
    F0,F1,W0,W1,glue,A0,A1,_ = load('involutive-neighbors/glue.sobj')
    T,_,_ = load('involutive-neighbors/order3.sobj')[0]
    fixed,orbits = load('involutive-neighbors/fixed-signed-coordinates-0-4.sobj')
    inverse = W0.stack(W1).inverse()
    D = (2*fixed*inverse).change_ring(ZZ)
    L,R = D[:,:56],D[:,56:]
    assert fixed*T == 3*fixed and len(orbits)==18416
    assert (L*F0*L.transpose()+R*F1*R.transpose())/2 == fixed*NG*fixed.transpose()
    F = (L*F0*L.transpose()/3).change_ring(ZZ)
    data = np.array(orbits,dtype=np.int64)
    gram = np.array(F.rows(),dtype=np.int64)
    assert 32**2*int(np.max(np.abs(data)))**2*int(np.max(np.abs(gram))) < 2**63
    p = ((data@gram)*data).sum(axis=1)
    assert set(p)=={0,2,3,4,5,6,8}
    keys = []
    orders = []
    for B in (L,R):
        residues = (data%3)@np.array((B%3).rows(),dtype=np.int64)%3
        key = [v.astype(np.uint8).tobytes() for v in residues]
        keys.append(key)
        orders.append(sorted(range(len(data)),key=key.__getitem__))
    return N,NG,H,(F0,F1),(W0,W1),(A0,A1),glue,T,D,data,p,keys,orders


def main(args):
    N,NG,H,F,W,A,glue,T,D,data,p,keys,orders = prepare()
    old0 = set(orders[0][:args.done0])
    old1 = set(orders[1][:args.done1])
    ids = [[],[],[],[]]
    for j,f in enumerate(p):
        if f in (0,8):
            # Both directions in these two signed fixed shells were checked.
            continue
        if f>=4 and j not in old0:
            if f==4:
                ids[2+j%2].append(j)
            else:
                ids[0].append(j)
        if f<=3 and j not in old1:
            ids[1].append(j)
    print('Pending strict-side 0, strict-side 1, equal split 0 and 1:',
          list(map(len,ids)),flush=True)
    if args.plan:
        return
    assert args.proof_confirmed
    certificate = Path('../final-audit/U15-POSITIVE-FIVE-PROOF.txt').read_text()
    assert certificate.endswith('All 2096 positive signed norm-five orbits were checked, '
                                'with no lift of norm six.\n')
    side = args.category%2
    other = 1-side
    sequence = sorted(ids[args.category],key=keys[side].__getitem__)
    lo = args.start
    hi = args.stop or len(sequence)
    assert 0<=lo<=hi<=len(sequence)
    pos = [glue,glue.change_ring(GF(2)).inverse().change_ring(ZZ)]
    exe = compile_fast()
    p0 = SignedPart(exe,F[side],W[side],T,A[side],True)
    p1 = SignedPart(exe,F[other],W[other],T,A[other],True)
    constrained = CyclicParitySource(exe,side,p0) if args.cyclic_parity else None
    G = N.inverse()*NG*N.inverse().transpose()
    JN = W[0].stack(W[1]).inverse()*block_matrix(ZZ,[[identity_matrix(ZZ,56),0],
            [0,-identity_matrix(ZZ,56)]])*W[0].stack(W[1])
    J = N.inverse()*JN*N
    Hinv = H.inverse()
    seen_key = None
    nodes = 0
    for index,j in enumerate(sequence[lo:hi],lo+1):
        row = matrix(ZZ,[data[j].tolist()])*D
        blocks = (row[:,:56],row[:,56:])
        fixed0,fixed1 = blocks[side]/3,blocks[other]/3
        lift0,lift1 = p0.particular(blocks[side]),p1.particular(blocks[other])
        weight0 = int(p[j]) if side==0 else 8-int(p[j])
        bound0,bound1 = 18-weight0,10+weight0
        key = (keys[side][j],bound0)
        if constrained is not None or key!=seen_key:
            if constrained is not None:
                values,visited = constrained.search(lift0,fixed0,bound0)
            else:
                values,visited = p0.source.search(lift0-fixed0,bound0)
            values = [x for x,n in values if n==bound0]
            nodes += visited
            seen_key = key
        source,desired2,desired29 = [],[],[]
        for y in values:
            x = (y+fixed0).change_ring(ZZ)
            assert (x*F[side]*x.transpose())[0,0]==6
            if constrained is not None:
                assert (x.change_ring(GF(2))*constrained.check).is_zero()
            residue = int((x*A[side])[0,0]%29)
            for r in sorted({residue,-residue%29}):
                source.append(x)
                desired2.append(tuple((x*pos[side]%2).row(0)))
                desired29.append(r)
        if source:
            found = p1.fast_targets(lift1,fixed1,np.array(desired2,dtype=np.int64),
                                    np.array(desired29,dtype=np.int64),[bound1]*len(source))
            for item,targets in found:
                for y,n in targets:
                    w = (y+fixed1).change_ring(ZZ)
                    assert tuple((w%2).row(0))==desired2[item]
                    x = (source[item]*W[side]+w*W[other])*N/2
                    if (x*Hinv).denominator()!=1:
                        x *= J
                    assert (x*Hinv).denominator()==1
                    norm = (x*G*x.transpose())[0,0]
                    assert 0<norm<=6
                    dst = Path('L112.15-short-witness.txt')
                    if not dst.exists():
                        dst.write_text(' '.join(map(str,x.list()))+'\n')
                    print('Integer witness with norm',norm,x.list(),flush=True)
                    return
            nodes += p1.target_nodes
        if index%20==0 or index==hi:
            print(f'{index}/{hi} complete; nodes {nodes}',flush=True)
    print('Requested equal-sign interval fully excluded.',flush=True)


if __name__ == '__main__':
    ap = ArgumentParser()
    ap.add_argument('done0',type=int)
    ap.add_argument('done1',type=int)
    ap.add_argument('--category',type=int,default=0,choices=range(4))
    ap.add_argument('--start',type=int,default=0)
    ap.add_argument('--stop',type=int,default=0)
    ap.add_argument('--plan',action='store_true')
    ap.add_argument('--proof-confirmed',action='store_true')
    ap.add_argument('--cyclic-parity',action='store_true')
    main(ap.parse_args())
