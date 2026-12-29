"""Exact congruence and affine restrictions for a balanced order-29 orbit."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from sage.all import GF, ZZ, identity_matrix, load, matrix, save

from check_inputs import load_matrix
from order7_flat_pair_constraints import affine_intersection


class BalancedTarget:
    def __init__(self, target, other, parity, mixed, autocorrelation=None):
        self.target, self.other = target, other
        self.parity, self.mixed = parity, mixed
        self.autocorrelation = autocorrelation
        self.counts = Counter()
        binary = GF(2)
        K = target.target.K
        lift = (K*target.W/2).change_ring(ZZ)
        self.mod = lift.change_ring(binary)*parity
        r = self.mod.rank()
        self.solve = self.mod.row_space()
        rows = (2*identity_matrix(ZZ, K.nrows())).stack(
            self.mod.left_kernel().basis_matrix().change_ring(ZZ))
        change = rows.hermite_form(include_zero_rows=False)
        assert abs(change.det()) == 2**r and (change.change_ring(binary)*self.mod).is_zero()
        self.rows = change*K
        print('Balanced target moving parity rank', r, 'index', 2**r, flush=True)

    def search(self, known, moving, fixed, budget, desired=None, shift=None, profile=None):
        binary = GF(2)
        x = ((known*self.other.W+(moving+fixed)*self.target.W)/2).change_ring(ZZ)
        residue = x.change_ring(binary)*self.parity
        if desired is not None:
            residue -= desired
        if residue.row(0) not in self.solve:
            self.counts['cyclic-parity'] += 1
            return []
        correct = self.mod.solve_left(residue).change_ring(ZZ)
        moving += correct*self.target.target.K
        new = ((known*self.other.W+(moving+fixed)*self.target.W)/2).change_ring(ZZ)
        rhs = desired if desired is not None else 0
        assert new.change_ring(binary)*self.parity == rhs
        rows = self.rows
        if self.autocorrelation is not None:
            center=(moving+fixed).change_ring(ZZ)
            values=[(known*Fs*known.transpose()-center*Ft*center.transpose())[0,0]
                    for Ft,Fs in self.autocorrelation]
            if profile is not None:
                values=[a-b for a,b in zip(values,profile)]
            if any(a%4 for a in values):
                self.counts['autocorrelation-mod4']+=1
                return []
            mod=matrix(binary,[(center*Ft+matrix(ZZ,[Ft.diagonal()])).row(0)
                               for Ft,_ in self.autocorrelation]).transpose()
            K=(rows/2).change_ring(ZZ).change_ring(binary)*mod
            required=matrix(binary,[[a//4 for a in values]])
            if required.row(0) not in K.row_space():
                self.counts['autocorrelation-mod8']+=1
                return []
            moving+=K.solve_left(required).change_ring(ZZ)*rows
            rank=K.rank()
            block=(2*identity_matrix(ZZ, rows.nrows())).stack(K.left_kernel().basis_matrix().change_ring(ZZ))
            block=block.hermite_form(include_zero_rows=False)
            assert abs(block.det()) == 2**rank and (block.change_ring(binary)*K).is_zero()
            rows=block*rows
            center=(moving+fixed).change_ring(ZZ)
            values=[(known*Fs*known.transpose()-center*Ft*center.transpose())[0,0]
                    for Ft,Fs in self.autocorrelation]
            if profile is not None:
                values=[a-b for a,b in zip(values,profile)]
            assert not any(a%8 for a in values)
            self.counts[f'autocorrelation-rank-{rank}']+=1
        equations = matrix(ZZ, [(known*M).list() for M in self.mixed]).transpose()
        points, reason = affine_intersection(rows, moving, fixed,
                                              self.target.target.metric, equations, budget,
                                              desired=shift)
        self.counts[reason] += 1
        return points


def main(package):
    G = load_matrix(package/'lattices/L112.15/gram.txt')
    raw = load_matrix(package/'lattices/L112.15/generators.txt')
    A, B = raw[:112], raw[112:]
    N, NG, _, _ = load('involutive-neighbors/neighbor-0.sobj')
    _, _, W0, W1, *_ = load('involutive-neighbors/glue.sobj')
    _, J0, _ = load('quaternion-split.sobj')
    C = (N*A*B.inverse()*A*B*N.inverse()).change_ring(ZZ)
    J = (N*J0*N.inverse()).change_ring(ZZ)
    assert N*G*N.transpose() == NG and C*NG*C.transpose() == NG
    assert C**29 == identity_matrix(ZZ, 112) and J*C*J == C.inverse()
    assert W0*J == W0 and W1*J == -W1
    binary = GF(2)
    columns = []
    mixed = []
    for j in range(29):
        P = C**(2*j)*J*NG
        assert P.is_symmetric()
        columns.append(P.diagonal())
        if 1 <= j <= 14:
            Q = P-C**(-2*j)*J*NG
            assert Q.is_symmetric()
            assert (W0*Q*W0.transpose()).is_zero() and (W1*Q*W1.transpose()).is_zero()
            M = W0*Q*W1.transpose()
            mixed.append(M.change_ring(ZZ))
            print('Opposite signed balance equation', j, 'mixed block rank', M.rank(), flush=True)
    parity = matrix(binary, columns).transpose()
    assert parity.rank() == 28
    print('Binary balance constraints on N', parity.rank(), 'for the two signed spaces',
          (W0.change_ring(binary)*parity).rank(), (W1.change_ring(binary)*parity).rank(), flush=True)
    target = Path('involutive-neighbors/order29-balanced.sobj')
    if target.exists():
        assert load(str(target)) == (parity,mixed)
    else:
        save((parity,mixed),str(target))
    autocorrelation=[]
    for j in range(1,15):
        form=(C**(2*j)+C**(-2*j))*NG
        action=[(W*form*W.transpose()/2).change_ring(ZZ) for W in (W0,W1)]
        assert all(F.is_symmetric() for F in action)
        assert (W0*form*W1.transpose()).is_zero()
        autocorrelation.append(action)
    save(autocorrelation,'involutive-neighbors/order29-autocorrelation.sobj')
    print('Verified fourteen pairs of integer signed autocorrelation forms.',flush=True)


def check_control(package, rep):
    from involutive_order3_fast import compile_fast
    from involutive_order3_fibers import SignedPart

    matrix_root = package/'lattices/L112.15'
    G = load_matrix(matrix_root/'gram.txt')
    generators = load_matrix(matrix_root/'generators.txt')
    A, B = generators[:112], generators[112:]
    N, NG, _, H = load('involutive-neighbors/neighbor-0.sobj')
    x = load_matrix(Path('../L112.15-norm10.txt'))
    assert (x*G*x.transpose())[0,0] == 10 and N*G*N.transpose() == NG
    Hi = H.inverse()
    queue = [x]
    seen = {tuple(x.list())}
    for row in queue:
        if (row*Hi).denominator() == 1:
            x = (row*N.inverse()).change_ring(ZZ)
            break
        for g in (A, B):
            y = row*g
            key = tuple(y.list())
            if key not in seen:
                queue.append(y)
                seen.add(key)
    else:
        raise AssertionError('The known norm-ten vector has no representative in H')

    parity, mixed = load('involutive-neighbors/order29-balanced.sobj')
    F0,F1,W0,W1,_,a0,a1,_ = load('involutive-neighbors/glue.sobj')
    T, _, _ = load('involutive-neighbors/order3.sobj')[rep]
    z = (2*x*W0.stack(W1).inverse()).change_ring(ZZ)
    pieces = [z[:,:56],z[:,56:]]
    exe = compile_fast(64)
    parts = [SignedPart(exe,F,W,T,a,True) for F,W,a in ((F0,W0,a0),(F1,W1,a1))]
    rhs = x.change_ring(GF(2))*parity
    for s,target in enumerate(parts):
        source = parts[1-s]
        actual, known = pieces[s],pieces[1-s]
        fixed = actual*target.T/3
        moving = actual-fixed
        matrices = mixed if s==1 else [M.transpose() for M in mixed]
        equations = matrix(ZZ, [(known*M).list() for M in matrices]).transpose()
        expected = actual*equations
        budget = ZZ((moving*target.target.metric*moving.transpose())[0,0])
        assert equations.ncols() == 14 and (target.target.K*equations).rank() == 14
        correlations=load('involutive-neighbors/order29-autocorrelation.sobj')
        forms=[(pair[s],pair[1-s]) for pair in correlations]
        target_values=[(known*F1*known.transpose()-actual*F0*actual.transpose())[0,0]
                       for F0,F1 in forms]
        solver = BalancedTarget(target,source,parity,matrices,forms)
        answers = solver.search(known,moving+target.target.K[:1,:],fixed,budget,rhs,expected,target_values)
        assert (moving,budget) in answers
        print('Recovered the known vector in the shifted balance conditions',rep,s,
              'integer equations',14,'target squared norm',budget,dict(solver.counts),flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('package', type=Path)
    parser.add_argument('--control',type=int,choices=(0,1))
    args = parser.parse_args()
    if args.control is None:
        main(args.package)
    else:
        check_control(args.package,args.control)
