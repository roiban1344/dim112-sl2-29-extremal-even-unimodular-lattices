"""Prepare the fixed marked icosahedral linear equations for the order-three fibers."""
import json
from pathlib import Path

from sage.all import ZZ, identity_matrix, load, matrix

from icosahedral_signed_moving import I2, WORDS, evaluate
from involutive_order3_fibers import left_coordinates
from order3_pairs import conjugate, inverse, product, subgroup_key
from tetrahedral_projection_chain import projection


ROOT = Path('involutive-neighbors')


def marked_records(rep,N,NG,A):
    conditions = json.loads((ROOT/'order3-icosahedral-minimum-anchor.json').read_text())
    a,b = (4,16,5,13),(18,11,11,10)
    small = {1:a,2:b,-1:inverse(a),-2:inverse(b)}
    marked = subgroup_key(conjugate(b,evaluate(WORDS[rep],small,I2,product)))
    T = load(str(ROOT/'order3.sobj'))[rep][0]
    kernel = T.left_kernel().basis_matrix()
    Ni = N.inverse()
    records = []
    for which,choices in enumerate(conditions):
        axes,_,ts,*_ = load(str(ROOT/f'order3-icosahedral-class-{which}.sobj'))
        for item in choices:
            anchor = item['anchor']
            g = axes[anchor]
            power = next((j for j in range(7) if subgroup_key(conjugate(g,evaluate((1,)*j,small,I2,product)))==marked),None)
            if power is None:
                continue
            change = N*A**power
            back = A**(-power)*Ni
            assert change*ts[anchor]*back == T
            shapes = []
            for line in item['coefficients']:
                D = (change*sum(a*C for a,C in zip(line,ts))*back).change_ring(ZZ)
                assert D*NG==NG*D.transpose() and (kernel*D*NG*kernel.transpose()).is_zero()
                shapes.append(D)
            assert len(shapes)==4 and len(item['right_hand_sides'])>0
            records.append((which,anchor,shapes,item['right_hand_sides']))
    return records


def columns_and_targets(z,NG,forms,rhs):
    columns = matrix(ZZ,[(z*D*NG).list() for D in forms]).transpose()
    constant = z*columns/3
    assert constant.denominator()==1
    shifted = [[3*v+int(c) for v,c in zip(row,constant.row(0))] for row in rhs]
    return columns,shifted


class IcosahedralLinearScreen:
    """Reject inconsistent integer equations before either signed enumeration."""

    def __init__(self,T,N,NG,H,JN):
        self.NG = NG
        sub = (H*N.inverse()).change_ring(ZZ)
        self.lifts = []
        for lattice in (sub,sub*JN):
            image,lift,kernel = projection(lattice,T)
            assert image.nrows()==32 and kernel.nrows()==80
            self.lifts.append((image,left_coordinates(image),lift,kernel))
        _,_,self.kernel = projection(identity_matrix(ZZ,112),T)
        self.gram_inverse = (self.kernel*NG*self.kernel.transpose()).inverse()

    def screen(self,z,columns,targets,budget):
        constant = z*columns/3
        assert constant.denominator()==1
        moving = 2*self.kernel*columns
        pivots = list(moving.pivots())
        rank = len(pivots)
        if rank:
            directions = moving[:,pivots]
            lower = (directions.transpose()*self.gram_inverse*directions).inverse()
        ready = set()
        wanted = [matrix(ZZ,[r]) for r in targets]
        for image,coordinates,lift,K in self.lifts:
            z_coords = coordinates(z)
            if z_coords.denominator()!=1 or z_coords*image!=z:
                continue
            base = 2*z_coords*lift*columns
            E = (2*K*columns).change_ring(ZZ).hermite_form(include_zero_rows=False)
            assert E.nrows()==rank
            inverse = left_coordinates(E) if rank else None
            for index,right in enumerate(wanted):
                if index in ready:
                    continue
                delta = right-base
                if rank:
                    quotient = inverse(delta)
                    if quotient.denominator()!=1 or quotient*E!=delta:
                        continue
                    residual = (right-2*constant)[:,pivots]
                    if (residual*lower*residual.transpose())[0,0] > budget:
                        continue
                elif not delta.is_zero():
                    continue
                ready.add(index)
        return [targets[i] for i in sorted(ready)]
