"""Replay the exact certificate for the three cyclic Borel projection families."""
from fractions import Fraction
from itertools import product
import json

from sage.all import CyclotomicField, NumberField, PolynomialRing, QQ, load

from order3_cyclic_profile_bound import (
    ROOT, cyclic_inequalities, local_profiles, rational_fourier, recover_forms,
)


def main():
    field = CyclotomicField(29)
    poly = PolynomialRing(field, 'z')
    assert (poly.gen()**2-5).is_irreducible()
    poly = PolynomialRing(QQ, 'z')
    K = NumberField(poly.gen()**2-5, 's')
    assert sum(poly.gen()**j for j in range(29)).change_ring(K).is_irreducible()
    forms = recover_forms()
    _, scale, _ = load(str(ROOT/'order3-borel-residue-cover.sobj'))
    paths = ROOT/'order3-cyclic-profile-three-certificates.json'
    rows = json.loads(paths.read_text())
    assert [row['b'] for row in rows] == [-4, 0, 4, 8]
    choice = ((0, 0), (0, 2), (1, 5))
    for row in rows:
        b = row['b']
        assert tuple(map(tuple, row['group'])) == choice
        a = Fraction(row['alpha'])
        d = Fraction(row['beta'])
        weights = list(map(Fraction, row['group_weights']))
        assert len(weights) == len(choice) and min(weights) >= 0 and sum(weights) == 1
        constant = -4*a-b*d/2
        v = [-a]*14+[-d]*14
        for weight, loc in zip(weights, choice):
            coeff, linear = forms[loc]
            constant += weight*(8*coeff[0]+b*coeff[1])
            v = [x+weight*y for x, y in zip(v, linear)]
        conditions = rational_fourier(b)+cyclic_inequalities(b)
        previous = -1
        for index, raw in row['condition_weights']:
            weight = Fraction(raw)
            assert previous < index < len(conditions) and weight > 0
            previous = index
            linear, rhs = conditions[index]
            constant += weight*rhs
            v = [x-weight*y for x, y in zip(v, linear)]
        allowed = local_profiles(b)
        bound = constant+sum(max(v[j]*f+v[j+14]*g for f,g in allowed) for j in range(14))
        assert bound == Fraction(row['bound']) and bound < 232
        print('Exact certificate verified for second form', b, 'upper bound below',
              -(-bound.numerator//bound.denominator))
    residues = {}
    for rep in (0, 1):
        residues[rep] = sorted({0}|{sign*pow(scale,j+7*k,29)%29
                                    for r,j in choice if r == rep
                                    for k,sign in product(range(4),(-1,1))})
    assert residues == {0:[0,1,4,10,12,17,19,25,28],1:[0,3,7,22,26]}
    print('Exact restricted residue sets:', residues)


if __name__ == '__main__':
    main()
