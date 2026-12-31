"""Exclude norm four in the kernel of a chosen order-three projector."""

from pathlib import Path
import sys

from sage.all import ZZ, identity_matrix, load, matrix

directory = Path(__file__).resolve().parent
sys.path.insert(0,str(directory.parents[1]/'L112.01/code'))
from lib.enumerate import short_vectors


def main():
    forms, glue = load(sys.argv[1])[:2]
    P = (forms[2]/3).change_ring(ZZ)
    F = forms[1]
    build = str(directory/'build-orbit')

    # Both projected lattices have minimum four in the scale with Gram doubled.
    left_short, _ = short_vectors((forms[0]/3).change_ring(ZZ).rows(),2,build)
    assert not left_short
    moving, nodes = short_vectors(P.rows(),4,build)
    assert len(moving) == 3 and all(q==4 for v,q in moving)
    print(f'Rank-48 projection norm-four shell: {2*len(moving)} vectors; {nodes} nodes',flush=True)

    # The pure components have no norm four, so both projections must have norm two.
    for j,(v,q) in enumerate(moving,1):
        rho = (matrix(ZZ,[v])*glue[1]) % 6
        H = (6*identity_matrix(ZZ,32)).stack(rho).hermite_form(include_zero_rows=False)
        Q = (H*F*H.transpose()/18).change_ring(ZZ)
        U = Q.LLL_gram()
        assert abs(U.det()) == 1
        basis = U.transpose()*H
        vl,check_nodes = short_vectors((U.transpose()*Q*U).rows(),4,build)
        matches = [y for y,m in vl if m==4 and
                   (matrix(ZZ,[y])*basis)%6 in (rho, (-rho)%6)]
        print(f'Rank-32 class {j}: {len(matches)} matches; {check_nodes} nodes',flush=True)
        assert not matches
    print('No norm-four vector can have zero order-three projection.',flush=True)

if __name__ == '__main__':
    main()
