"""Certified lower bounds in the three marked order-five projection blocks."""

from pathlib import Path

import numpy as np
from sage.all import ZZ, identity_matrix, load

from involutive_neighbor_check import reduce, reduce_dual_ordered
from involutive_order3_fibers import left_coordinates


class MovingFiveLowerBound:
    precision = 2**20

    def __init__(self, representative, side, part):
        file = Path('involutive-neighbors/order35.sobj')
        old, _, _, projections = load(str(file))[representative][side]
        _, _, original, _ = load(str(file.with_name('neighbor-0.sobj')))
        physical = old*original[side][1]
        old = left_coordinates(part.W)(physical).change_ring(ZZ)
        assert old*part.W == physical
        transform = left_coordinates(old)(part.K).change_ring(ZZ)
        assert transform*old == part.K and abs(transform.det()) == 1
        metric = old*part.F*old.transpose()
        assert sum(projections)==identity_matrix(ZZ,40)
        assert all(P**2==P and P*metric==metric*P.transpose() for P in projections)
        assert all((P*Q).is_zero() for P in projections for Q in projections if P!=Q)
        self.blocks = []
        self.rejected = 0
        self.total = 0
        self.joint_rejected = 0
        self.joint_total = 0
        for projection in projections:
            Z = (5*projection).change_ring(ZZ).hermite_form(include_zero_rows=False)
            D = (Z*old)*part.F*(Z*old).transpose()
            assert Z.nrows() in (8,16)
            pair = []
            for method in (reduce,reduce_dual_ordered):
                change, gram = method(D,16)
                chosen = change*Z
                powers = left_coordinates(chosen)(5*projection).change_ring(ZZ)
                assert powers*chosen == 5*projection
                # The projected target lattice is twice the projection of the
                # moving intersection. Its metric already measures 3 times norm.
                inverse = 25*gram.inverse()/12
                diagonal = [sum(abs(v) for v in row) for row in inverse.rows()]
                assert all(v>0 for v in diagonal)
                weights = np.array([int((self.precision/v).floor()) for v in diagonal],
                                   dtype=np.int64)
                assert 15*9*len(weights)*int(np.max(weights))<2**61
                matrix = np.array((transform*powers%6).rows(),dtype=np.int64)
                pair.append((matrix,weights))
            self.blocks.append(pair)

    def block_lower(self, delta, pair):
        candidates = []
        for E,weights in pair:
            residue = ((delta%6)@E+3)%6-3
            candidates.append((residue*residue)@weights)
        return np.maximum(*candidates)

    def keep_joint(self, delta, remaining):
        # The first block measures p_0. The joint budget measures 15 p_0.
        norm_bound = self.block_lower(delta,self.blocks[0])
        valid = 15*norm_bound <= (36*self.precision)*np.asarray(remaining,dtype=np.int64)
        self.joint_total += len(valid)
        self.joint_rejected += len(valid)-int(valid.sum())
        return valid

    def keep_joint_complement(self, delta, remaining, ordinary):
        other_lower=sum(self.block_lower(delta,pair) for pair in self.blocks[1:])
        divisor=36*self.precision
        available=divisor*np.asarray(ordinary,dtype=np.int64)-other_lower
        valid=15*available>divisor*np.asarray(remaining,dtype=np.int64)
        self.joint_total += len(valid)
        self.joint_rejected += len(valid)-int(valid.sum())
        return valid

    def keep(self, delta, limits):
        total = sum(self.block_lower(delta,pair) for pair in self.blocks)
        valid = total <= (36*self.precision)*np.asarray(limits,dtype=np.int64)
        self.total += len(valid)
        self.rejected += len(valid)-int(valid.sum())
        return valid
