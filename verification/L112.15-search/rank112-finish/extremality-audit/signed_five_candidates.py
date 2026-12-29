"""Generate and verify norm-five candidates in the two fixed signed forms."""

from argparse import ArgumentParser
from collections import deque
from pathlib import Path

import numpy as np
from sage.all import ZZ, identity_matrix, load, matrix, save

from check_inputs import load_matrix


def main(side, package, augment, round_number):
    F0,F1,W0,W1,_,_,_,torus = load('involutive-neighbors/glue.sobj')
    N,_,_,_ = load('involutive-neighbors/neighbor-0.sobj')
    F,W,A = (F0,W0,torus[0]) if side == 0 else (F1,W1,torus[1])
    S = load_matrix(package / 'lattices/L112.15/sqrt5.txt')
    S = W.solve_left(W*N*S*N.inverse()).change_ring(ZZ)
    one = identity_matrix(ZZ,56)
    U = ((one+S)/2).change_ring(ZZ)
    Uinv = U-one
    assert U*Uinv == one and S*F == F*S.transpose()
    assert A*F*A.transpose() == F
    root_name = f'involutive-neighbors/sign-0-{side}-four-candidates.sobj'
    roots = matrix(ZZ,[v.list() for v in load(root_name)])
    inner = roots*F*roots.transpose()
    assert all(q==4 for q in inner.diagonal())
    six = sorted({tuple(roots.row(i)-inner[i,j]*roots.row(j))
                   for i in range(roots.nrows()) for j in range(i)
                   if abs(inner[i,j])==1})
    six = matrix(ZZ,six)
    assert all((v*F*v)==6 for v in six.rows())
    change = load(f'involutive-neighbors/exact-four-{side}/change.sobj')

    def arr(G):
        return np.array(G.rows(),dtype=np.int64)

    metric = arr(F)
    max_entry = int(np.max(np.abs(metric)))
    s_metric = arr(S*F)
    autom = arr(A)
    unit, inv = arr(U), arr(Uinv)
    r, r_dual = arr(roots), arr(F*roots.transpose())
    z, z_dual = arr(six), arr(F*six.transpose())
    shadow_path = Path(f'involutive-neighbors/shadow-three-four-{side}.sobj')
    if shadow_path.is_file():
        doubled_shadow = arr(matrix(ZZ,[(2*v).list() for v in load(str(shadow_path))]))
    else:
        doubled_shadow = np.empty((0,56),dtype=np.int64)
    shadow_dual = metric@doubled_shadow.T
    queue = deque()
    known = set()

    def add(v):
        flat = tuple(map(int,v))
        token = min(flat,tuple(-t for t in flat))
        if token not in known:
            bound = int(np.max(np.abs(v)))
            assert 56**2*bound*bound*max_entry < 2**63
            assert int(v@metric@v)==5
            known.add(token)
            queue.append(np.array(token,dtype=np.int64))

    def seeds(X):
        values = (X@metric*X).sum(axis=1)
        for v in X[values==5]:
            add(v)
        for x,q in zip(X,values):
            for sign in (1,-1):
                use = np.flatnonzero(q+4+2*sign*(x@r_dual)==5)
                for i in use:
                    add(x+sign*r[i])
    initial = np.concatenate([arr(one),arr(change),r,r@unit,r@inv],axis=0)
    seeds(initial)
    if len(doubled_shadow):
        assert np.all((doubled_shadow@metric*doubled_shadow).sum(axis=1)==16)
        pairings = doubled_shadow@shadow_dual
        for i,j in zip(*np.nonzero(np.tril(np.abs(pairings)==6,k=-1))):
            s = 1 if pairings[i,j]>0 else -1
            numerator = doubled_shadow[i]-s*doubled_shadow[j]
            assert np.all(numerator%2==0)
            add(numerator//2)
        shadow_six = set()
        pairing = doubled_shadow@r_dual
        for i,j in zip(*np.nonzero(np.abs(pairing)==2)):
            s = 1 if pairing[i,j]>0 else -1
            v = doubled_shadow[i]-2*s*r[j]
            assert v@metric@v==24
            token = tuple(map(int,v))
            shadow_six.add(min(token,tuple(-c for c in token)))
        if shadow_six:
            Z6 = np.array(sorted(shadow_six),dtype=np.int64)
            pairing = Z6@shadow_dual
            for i,j in zip(*np.nonzero(np.abs(pairing)==10)):
                s = 1 if pairing[i,j]>0 else -1
                numerator = Z6[i]-s*doubled_shadow[j]
                assert np.all(numerator%2==0)
                add(numerator//2)
        print('Exact seeds including shadow differences:',len(known),flush=True)
    candidate_path = Path(f'involutive-neighbors/signed-five-candidates-{side}.sobj')
    old = set()
    if candidate_path.is_file():
        for v in load(str(candidate_path)):
            add(np.array(v.row(0),dtype=np.int64))
            flat = tuple(map(int,v.row(0)))
            old.add(min(flat,tuple(-t for t in flat)))
    if augment:
        for round_index in range(1,round_number):
            suffix = '' if round_index==1 else f'-{round_index}'
            previous = candidate_path.with_name(f'signed-five-more-{side}{suffix}.sobj')
            for v in load(str(previous)):
                add(np.array(v.row(0),dtype=np.int64))
                flat = tuple(map(int,v.row(0)))
                old.add(min(flat,tuple(-t for t in flat)))
        for path in sorted(candidate_path.parent.glob(f'signed-five-probe-{side}-*.sobj')):
            if not path.stem.split('-')[-1].isdigit():
                continue
            for v in load(str(path)):
                add(np.array(v.row(0),dtype=np.int64))
    print('Initial exact vectors up to sign:', len(known),flush=True)
    while queue:
        v = queue.popleft()
        add(v@autom)
        b = int(v@s_metric@v)
        if b==5:
            add(v@inv)
        elif b==-5:
            add(v@unit)
        vdot = v@r_dual
        for i in np.flatnonzero(np.abs(vdot)==2):
            add(v-vdot[i]//2*r[i])
        vdot = v@z_dual
        for i in np.flatnonzero(np.abs(vdot)==3):
            add(v-vdot[i]//3*z[i])
        vdot = v@shadow_dual
        for i in np.flatnonzero(np.abs(vdot)==8):
            add(v-vdot[i]//8*doubled_shadow[i])
    rows = sorted(known-old if augment else known)
    all_rows = matrix(ZZ,rows)
    assert all(v*F*v==5 for v in all_rows.rows())
    print('Verified candidates after exact closure up to sign:',len(known),flush=True)
    if augment:
        print('Additional candidates after removing the already checked list:',len(rows),flush=True)
        suffix = '' if round_number==1 else f'-{round_number}'
        candidate_path = candidate_path.with_name(f'signed-five-more-{side}{suffix}.sobj')
    save([all_rows[i:i+1] for i in range(all_rows.nrows())],str(candidate_path))


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('side',type=int,choices=(0,1))
    parser.add_argument('package',type=Path)
    parser.add_argument('--augment',action='store_true')
    parser.add_argument('--round',type=int,default=1)
    args = parser.parse_args()
    assert args.round >= 1
    main(args.side,args.package,args.augment,args.round)
