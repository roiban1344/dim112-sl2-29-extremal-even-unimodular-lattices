"""Finish the marked norm-four shadows using fixed projections as sources."""

from pathlib import Path
import re
import sys

from sage.all import ZZ, identity_matrix, load, matrix, save

from involutive_neighbor_check import reduce
from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates, normalized


def main(side):
    base = Path('involutive-neighbors')
    F0,F1,W0,W1,_,_,_,automorphisms = load(str(base/'glue.sobj'))
    F,W = (F0,W0) if side == 0 else (F1,W1)
    D,_,_ = load(str(base/'order3.sobj'))[0]
    I = identity_matrix(ZZ,56)
    T = W.solve_left(W*D).change_ring(ZZ)
    R = 3*I-T
    assert T**2 == 3*T and R**2 == 3*R and T*R == 0
    assert T*F == F*T.transpose() and F.det() == 1
    diag = matrix(ZZ,[F.diagonal()])
    c = (diag*F.inverse()).change_ring(ZZ)%2
    assert (c*F-diag)%2 == 0
    image,trans = T.hermite_form(transformation=True)
    assert T.rank() == 16 and abs(trans.det()) == 1
    B,lifts,K = image[:16,:],trans[:16,:],trans[16:,:]
    Q = (B*F*B.transpose()/3).change_ring(ZZ)
    U,Q = reduce(Q,16)
    B,lifts = U*B,U*lifts
    assert lifts*T == B and K*T == 0
    assert (B*F*B.transpose()/3).change_ring(ZZ) == Q and Q.det() == 1
    cc = left_coordinates(B)(c*T).change_ring(ZZ)
    A = automorphisms[side]**7
    assert A*T == T*A and A**2 == -I and A*F*A.transpose() == F
    aa = left_coordinates(B)(B*A).change_ring(ZZ)
    assert aa*B == B*A
    assert (cc*Q*cc.transpose())[0,0]%8 == 0 and cc%2 != 0
    assert (cc*Q-matrix(ZZ,[Q.diagonal()]))%2 == 0

    old = Path(f'INVOLUTIVE-SHADOW-THREE-{side}-AFFINE.txt').read_text()
    measured = re.search(r'Complete moving projection p<=10: \{(\d+):',old)
    assert measured, 'The preceding exact moving-projection minimum is required'
    pmin = int(measured[1])
    assert 0 < pmin <= 10
    exe = compile_fiber()
    fixed = Fiber(exe,4*Q/3,identity_matrix(ZZ,16))
    source,work = fixed.search(cc/2,8)
    remaining = {normalized((2*v).list()):p for v,p in source}
    print('Verified nonzero moving-projection minimum:',pmin,flush=True)
    print('Complete fixed source cosets:',len(source),'before signs and order four; '
          'nodes',work,flush=True)
    U,_ = reduce(K*F*K.transpose(),24)
    K = U*K
    target = Fiber(exe,4*F,K)
    checked = 0
    nodes = 0
    hits = {}
    total = len(remaining)//2
    while remaining:
        k = min(remaining)
        u = matrix(ZZ,[k])/2
        p = remaining.pop(k)
        assert remaining.pop(normalized((2*u*aa).list())) == p
        assert (u*Q*u.transpose())[0,0]*4 == p == 8
        z = (u-cc/2).change_ring(ZZ)*lifts
        assert z*T == u*B-c*T/2
        center = c/2+z-u*B/3
        assert center*T == 0
        vectors,visited = target.search(center,48-p)
        nodes += visited
        for y,q in vectors:
            if q+p != 48:
                continue
            v = y+u*B/3
            assert v*T == u*B and (v-c/2).denominator() == 1
            assert (v*F*v.transpose())[0,0] == 4
            for w in (v,v*A):
                doubled = (2*w).change_ring(ZZ)
                token = normalized(doubled.list())
                assert token not in hits
                hits[token] = matrix(ZZ,[token])/2
        checked += 1
        if checked%100 == 0 or not remaining:
            print(f'{checked}/{total} complete fixed fibers; nodes {nodes}; '
                  f'shadow vectors up to sign {len(hits)}',flush=True)
    save(list(hits.values()),str(base/f'shadow-three-four-{side}-fix2.sobj'))
    print(f'Complete norm-four shadow at fixed p=2, side {side}: '
          f'{2*len(hits)} vectors.',flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]))
