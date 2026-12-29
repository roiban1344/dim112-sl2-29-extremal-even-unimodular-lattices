"""Transport the signed norm-six inventory by verified four-shell automorphisms."""
from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import ZZ, load, matrix

from signed_even_neighbor_automorphisms import root_graph
from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def main(side):
    F0,F1,*_,torus=load(str(ROOT/'glue.sobj'))
    F=(F0,F1)[side]
    T=torus[side]
    roots=load(str(ROOT/f'sign-0-{side}-four-candidates.sobj'))
    R=matrix(ZZ,[v.list() for v in roots]+[(-v).list() for v in roots])
    assert len(roots)==(56,84)[side] and R.rank()==56 and len(set(R.rows()))==R.nrows()
    _,graph=root_graph(R,F)
    rank=list(R.transpose().pivots())
    basis=R[rank,:].inverse()

    def lift(g):
        order=[g(i) for i in range(R.nrows())]
        M=basis*R[[order[i] for i in rank],:]
        assert R*M==R[order,:] and M*F*M.transpose()==F
        return M.change_ring(ZZ) if M.denominator()==1 else None

    actions=[lift(g) for g in graph.gens()]
    print('Norm-four Gram graph automorphism order',side,graph.order(),'generator count',len(actions),flush=True)
    if any(M is None for M in actions) and graph.order()<=20000:
        actions=[M for g in graph if (M:=lift(g)) is not None]
    else:
        actions=[M for M in actions if M is not None]
    powers=[T**j for j in range(28)]
    outside=[M for M in actions if M not in powers]
    print('Verified candidate actions outside the marked torus',len(outside),flush=True)
    if not outside:
        return
    path=ROOT/f'signed-six-closure-{side}.npz'
    with path.open('rb') as stream:
        digest=file_digest(stream,'sha256').hexdigest()
        stream.seek(0)
        with np.load(stream,allow_pickle=False) as data:
            coords=data['coords'].astype(np.int64)
            known=set(map(int,data['key']))
    action=permutation(np.asarray((T%2).rows(),dtype=np.int64))
    gram=np.asarray(F.rows(),dtype=np.int64)
    extras={}
    for M in outside:
        operator=np.asarray(M.rows(),dtype=np.int64)
        for lo in range(0,len(coords),8192):
            source=coords[lo:lo+8192]
            assert 56*int(np.max(np.abs(source)))*int(np.max(np.abs(operator)))<2**63
            images=source@operator
            keys=canon(packed(images),action)
            for i,k in enumerate(keys.tolist()):
                if k in known or k in extras:
                    continue
                v=images[i]
                assert int(np.max(np.abs(v)))<32768 and v@gram@v==6
                extras[k]=v.copy()
    out=ROOT/f'signed-six-four-shell-transport-{side}-{digest[:16]}.npz'
    np.savez_compressed(out,coords=np.asarray(list(extras.values()),dtype=np.int16).reshape(-1,56),
                        key=np.asarray(list(extras),dtype=np.uint64),source=digest)
    print('Recovered further exact norm-six orbits',len(extras),side,'against',digest,flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('side',type=int,choices=(0,1))
    main(p.parse_args().side)
