"""Verify the norm-four shadows of the two fixed marked signed lattices."""

from collections import Counter, defaultdict
from pathlib import Path
import subprocess
import sys

import numpy as np
from sage.all import QQ, ZZ, identity_matrix, load, matrix, save

from involutive_neighbor_check import reduce
from involutive_order3_fast import compile_fast
from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates
from lib.enumerate import interval


def shifted_shell(G, shift, limit):
    """Return doubled coordinates in a half-integral shell, with both signs."""
    n = G.nrows()
    fast = n==40
    exe = compile_fast() if fast else compile_fiber()
    fiber = Fiber(exe, 4*G/3, identity_matrix(ZZ,n), fast=fast)
    c = (shift%2)/2
    col = (c*fiber.gram).change_ring(ZZ).row(0)
    d = ZZ(c.row(0)*col)+1
    extra = (c*fiber.upper.transpose()).row(0)
    assert sum(a*b**2 for a,b in zip(fiber.diag,extra))+1 == d
    if fast:
        raw = fiber.fast_output(4*limit,col,d,extra)
    else:
        lines = [f'{n+1} {4*limit+1}']
        lines.extend(row+' '+str(a) for row,a in zip(fiber.base_rows,col))
        lines.append(' '.join(map(str,list(col)+[d])))
        lines.extend(fiber.diag_intervals)
        for i in range(n):
            lines.extend(fiber.base_intervals[i])
            lines.append(fiber.format_pair(interval(extra[i])))
        run = subprocess.run([str(exe),'2000000'],input='\n'.join(lines)+'\n',
                             text=True,stdout=subprocess.PIPE,check=True)
        raw = run.stdout.splitlines()
    reported, printed = {}, []
    for line in raw:
        if line.startswith('vector of norm '):
            head, coords = line.split(':')
            p = int(head.split()[-1])-1
            assert p%4 == 0
            printed.append((p//4,coords))
        elif line.startswith('nonzero vectors of norm '):
            head, count = line.split(':')
            p = int(head.split()[-1])-1
            assert p%4 == 0 and int(count)%2 == 0
            reported[p//4] = int(count)//2
    assert raw[-1] == 'done' and raw[-2].endswith(': 0')
    assert Counter(p for p,_ in printed) == reported
    coords = np.fromstring(' '.join(t for _,t in printed),dtype=np.int64,
                          sep=' ').reshape(-1,n+1)
    assert np.all(coords[:,-1] == 1)
    doubled = 2*coords[:,:-1] + np.array((shift%2).row(0),dtype=np.int64)
    lengths = np.array([p for p,_ in printed],dtype=np.int64)
    data = np.array(G.rows(),dtype=np.int64)
    bound = int(np.max(np.abs(doubled),initial=0))
    assert n*n*bound**2*int(np.max(np.abs(data))) < 2**63
    assert np.all((doubled@data*doubled).sum(axis=1) == 4*lengths)
    nodes = next(int(line.split()[1]) for line in raw if line.startswith('nodes '))
    return doubled, lengths, reported, nodes


def main(side, moving_bound):
    base = Path('involutive-neighbors')
    F0,F1,W0,W1,_,_,_,_ = load(str(base / 'glue.sobj'))
    F, W = (F0, W0) if side == 0 else (F1, W1)
    D, _, _ = load(str(base / 'order3.sobj'))[0]
    I = identity_matrix(ZZ, 56)
    T = W.solve_left(W * D).change_ring(ZZ)
    R = 3*I - T
    assert T**2 == 3*T and R**2 == 3*R and T*R == 0
    assert T*F == F*T.transpose() and F.det() == 1
    diag = matrix(ZZ, [F.diagonal()])
    characteristic = (diag*F.inverse()).change_ring(ZZ)%2
    c = characteristic
    assert (c*F-diag)%2 == 0

    image, transform = R.hermite_form(transformation=True)
    assert R.rank() == 40 and abs(transform.det()) == 1
    basis, lifts = image[:40,:], transform[:40,:]
    B = T.hermite_form(include_zero_rows=False)
    assert B.row_module() == transform[40:,:].row_module()
    Q = (B*F*B.transpose()/3).change_ring(ZZ)
    U, Q = reduce(Q, 16)
    B = U*B
    assert Q == B*F*B.transpose()/3 and Q.det() == 1
    fc = left_coordinates(B)
    cc = fc(c*T).change_ring(ZZ)
    assert cc*B == c*T and (cc*Q-matrix(ZZ,[Q.diagonal()]))%2 == 0
    # The characteristic shadow of this odd rank-16 unimodular form has
    # even integral norms.  It does not contain zero.
    assert (cc*Q*cc.transpose())[0,0]%8 == 0 and cc%2 != 0
    print('Fixed shadow contribution p is even and at least 2.', flush=True)

    M = (basis*F*basis.transpose()/3).change_ring(ZZ)
    U, M = reduce(M, 24)
    basis, lifts = U*basis, U*lifts
    assert lifts*R == basis and basis*F*basis.transpose() == 3*M
    assert M.det() == 3**24
    c_moving = left_coordinates(basis)(c*R).change_ring(ZZ)
    assert c_moving*basis == c*R
    assert (c_moving*M-matrix(ZZ,[M.diagonal()]))%2 == 0
    assert (c_moving*M*c_moving.transpose())[0,0]%8 == 0 and c_moving%2 != 0
    mover_cache = base/f'shadow-three-moving-{side}-{moving_bound}.sobj'
    if mover_cache.exists():
        saved_M,saved_shift,moving,mlen,counts,nodes = load(str(mover_cache))
        assert saved_M == M and saved_shift == c_moving
    else:
        moving,mlen,counts,nodes = shifted_shell(M,c_moving,moving_bound)
        save((M,c_moving,moving,mlen,counts,nodes),str(mover_cache))
    assert counts and min(counts) >= 2
    print(f'Complete moving projection p<={moving_bound}:', counts,
          'nodes', nodes, flush=True)

    fixed_bound = 12-min(counts)
    fixed_cache = base/f'shadow-three-fixed-{side}-{fixed_bound}.sobj'
    if fixed_cache.exists():
        saved_Q,saved_shift,fixed,flen,counts_fixed,nodes = load(str(fixed_cache))
        assert saved_Q == Q and saved_shift == cc
    else:
        fixed,flen,counts_fixed,nodes = shifted_shell(Q,cc,fixed_bound)
        save((Q,cc,fixed,flen,counts_fixed,nodes),str(fixed_cache))
    assert min(counts_fixed) >= 2
    fc2 = np.array(cc.row(0),dtype=np.int64)
    fshift = (fixed-fc2)//2
    assert np.all((fixed-fc2)%2 == 0)
    print('Complete fixed shadow p range:', sorted(counts_fixed.items()),
          'nodes', nodes, flush=True)

    Mres = fc(lifts*T).change_ring(ZZ)
    assert Mres*B == lifts*T
    mod3 = np.array((Mres%3).rows(), dtype=np.int64)
    cm2 = np.array(c_moving.row(0),dtype=np.int64)
    assert np.all((moving-cm2)%2 == 0)
    dom = np.argmax(moving != 0,axis=1)
    take = moving[np.arange(len(moving)),dom]>0
    assert np.count_nonzero(take)*2 == len(moving)
    moving, mlen = moving[take],mlen[take]
    code = np.array([3**j for j in range(16)],dtype=np.int64)
    mod = 3**16
    residues = (((moving-cm2)//2)%3)@mod3%3
    needed = (12-mlen)*mod+residues@code
    fixed_key = flen*mod+(fshift%3)@code
    lookup = defaultdict(list)
    selected = np.flatnonzero(np.isin(fixed_key,needed))
    for index in selected:
        lookup[fixed_key[index]].append(fixed[index])
    hits = []
    for v,key,r in zip(moving,needed,residues):
        for u in lookup.get(key,()):
            assert tuple(((u-fc2)//2)%3) == tuple(r)
            mov = matrix(ZZ,[v.tolist()])*basis/6
            shadow = mov+matrix(ZZ,[u.tolist()])*B/6
            assert (shadow-c/2).denominator() == 1
            assert (shadow*F*shadow.transpose())[0,0] == 4
            assert shadow*R == 3*mov
            hits.append(shadow)
    keys = {min(tuple(v.list()),tuple((-v).list())) for v in hits}
    assert len(keys) == len(hits)
    dst = base / f'shadow-three-four-{side}-mov{moving_bound}.sobj'
    save(hits, str(dst))
    print(f'Complete norm-four shadow through moving p={moving_bound}, '
          f'side {side}: {2*len(hits)} vectors.',
          flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 10)
