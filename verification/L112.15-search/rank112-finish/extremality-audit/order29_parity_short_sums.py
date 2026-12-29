"""Build verified norm-eight parity vectors from the known signed short shells."""
from argparse import ArgumentParser
from fcntl import LOCK_EX, flock
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, load

from signed_six_from_five import canon, packed, permutation


ROOT=Path('involutive-neighbors')


def exact_coordinate(vector, powers):
    rows=[tuple(int(x) for x in vector@P) for P in powers]
    return min(min(v,tuple(-x for x in v)) for v in rows)


def main(side,through,source):
    F0,F1,W0,W1,*_,torus=load(str(ROOT/'glue.sobj'))
    F,W=(F0,W0) if side==0 else (F1,W1)
    parity,_=load(str(ROOT/'order29-balanced.sobj'))
    syndrome=W.change_ring(GF(2))*parity
    syndrome=syndrome[:,list(syndrome.pivots())]
    assert syndrome.rank()==14
    T=torus[side]
    assert T**14==-T**0 and T*F*T.transpose()==F
    assert (T.change_ring(GF(2))*syndrome).column_space()==syndrome.column_space()
    powers=[np.asarray((T**j).rows(),dtype=np.int64) for j in range(14)]
    inverses=[np.asarray((T**-j).rows(),dtype=np.int64) for j in range(14)]
    act=permutation(powers[1]%2)
    H=np.asarray(F.rows(),dtype=np.int64)
    matrix=np.asarray(syndrome.change_ring(ZZ).rows(),dtype=np.int64)
    bits=1<<np.arange(14,dtype=np.int64)

    def code(V):
        return (((V%2)@matrix)%2)@bits

    path=source if source is not None else ROOT/f'signed-six-closure-{side}.npz'
    with path.open('rb') as stream:
        digest=file_digest(stream,'sha256').hexdigest()
        stream.seek(0)
        with np.load(stream,allow_pickle=False) as doc:
            X=doc['coords'].astype(np.int64)
            saved=doc['key']
            total=int(doc['A6'])
    assert np.array_equal(canon(packed(X),act),saved) and len(np.unique(saved))==len(X)
    assert np.all(((X@H)*X).sum(axis=1)==6)
    V=np.asarray([v.list() for v in load(str(ROOT/f'sign-0-{side}-four-candidates.sobj'))],dtype=np.int64)
    assert len(V)==(56,84)[side] and np.all(((V@H)*V).sum(axis=1)==4)

    bounds = [int(np.max(np.abs(A))) for A in powers+inverses]
    coordinate_bound=2*56*max(bounds)*max(int(np.max(np.abs(X))),int(np.max(np.abs(V))))
    assert 56**2*coordinate_bound**2*int(np.max(np.abs(H)))<2**62
    spectral=V@H@V.T
    rows,cols=np.nonzero(np.triu(spectral==0,k=1))
    a,b=V[rows],V[cols]
    exceptional=set(map(int,canon(packed(a+b),act)))
    ordinary={}
    collisions={}

    def include(options):
        if not len(options):
            return
        assert np.all(code(options)==0) and np.all(((options@H)*options).sum(axis=1)==8)
        labels=canon(packed(options),act)
        for i,k in enumerate(labels.tolist()):
            if k in exceptional:
                key=exact_coordinate(options[i],powers)
                collisions[key]=k
            elif k not in ordinary:
                assert np.max(np.abs(options[i]))<32768
                ordinary[k]=options[i].astype(np.int16)

    for options in (a+b,a-b):
        include(options[code(options)==0])
    target_codes=code(X)
    order=np.argsort(target_codes,kind='stable')
    cuts=np.searchsorted(target_codes[order],np.arange(2**14+1))
    q6_count=int(np.count_nonzero(target_codes==0))
    print('Verified source',side,len(X),'of',total//28,'norm-six orbits',
          'in parity lattice',q6_count,'SHA-256',digest,flush=True)
    output=ROOT/f'order29-parity-eight-sums-{side}-{digest[:16]}.npz'
    if output.exists():
        with np.load(output,allow_pickle=False) as doc:
            next_saved=int(doc['next']) if 'next' in doc.files else 14
        if next_saved>=through:
            print('The output for this source inventory already exists:',output,flush=True)
            return
    checkpoint=output.with_suffix('.checkpoint.npz')
    first_position=0
    if checkpoint.exists():
        with np.load(checkpoint,allow_pickle=False) as doc:
            first_position=int(doc['next'])
            assert str(doc['source'])==digest and 1<=first_position<=14
            if len(doc['coords']):
                include(doc['coords'].astype(np.int64))
        print('Resumed the generated inventory at relative torus position',first_position,flush=True)
    target_bits=packed(X)
    for j in range(first_position,through):
        P,Pi=powers[j],inverses[j]
        for basis,wanted in ((X,2),(V,1)):
            transformed=basis@Pi
            codes=code(transformed)
            by=np.argsort(codes,kind='stable')
            split=np.searchsorted(codes[by],np.arange(2**14+1))
            left=transformed@H
            ui,vi,pair_signs=[],[],[]
            for i in range(2**14):
                u=by[split[i]:split[i+1]]
                v=order[cuts[i]:cuts[i+1]]
                if not len(u) or not len(v):
                    continue
                inner=left[u]@X[v].T
                r,c=np.nonzero(np.abs(inner)==wanted)
                if len(r):
                    ui.append(u[r])
                    vi.append(v[c])
                    pair_signs.append(1-2*(inner[r,c]>0).astype(np.int64))
            if not ui:
                continue
            rows,cols,signs=map(np.concatenate,(ui,vi,pair_signs))
            source_bits=target_bits if basis is X else packed(basis)
            for lo in range(0,len(rows),8192):
                ind=rows[lo:lo+8192]
                jnd=cols[lo:lo+8192]
                rotated=target_bits[jnd]
                for _ in range(j):
                    rotated=act(rotated)
                labels=canon(source_bits[ind]^rotated,act)
                useful=[]
                fresh=set()
                for k,label in enumerate(labels.tolist()):
                    if label in exceptional or (label not in ordinary and label not in fresh):
                        useful.append(k)
                        fresh.add(label)
                if useful:
                    include(basis[ind[useful]]+(X[jnd[useful]]@P)*signs[lo+np.asarray(useful)][:,None])
        current=np.asarray(list(ordinary.values())+list(collisions),dtype=np.int16)
        staging=checkpoint.with_suffix('.next.npz')
        np.savez_compressed(staging,coords=current,next=j+1,source=digest)
        staging.replace(checkpoint)
        print('Completed relative torus position',j,'known ordinary orbits',len(ordinary),
              'exceptional orbits',len(collisions),flush=True)
    values=np.asarray(list(ordinary.values())+list(collisions),dtype=np.int16)
    labels=np.asarray(list(ordinary)+list(collisions.values()),dtype=np.uint64)
    count=0
    for lo in range(0,len(values),8192):
        batch=values[lo:lo+8192].astype(np.int64)
        active=np.ones(len(batch),dtype=bool)
        for P in powers[1:]:
            B=batch@P
            active &= ~(np.all(B==batch,axis=1)|np.all(B==-batch,axis=1))
        count+=28*int(np.count_nonzero(active))
        for row in batch[~active]:
            full={tuple(row@P) for P in powers}
            full |= {tuple(-x for x in v) for v in full}
            count+=len(full)
    staging=output.with_suffix('.next.npz')
    np.savez_compressed(staging,coords=values,key=labels,norm8=count,known_norm6=28*q6_count,
                        all_signed6=total,known_signed6=28*len(X),source=digest,next=max(first_position,through))
    staging.replace(output)
    if through==14:
        checkpoint.unlink(missing_ok=True)
    print('Exact generated norm-eight inventory:',count,'vectors from',len(values),'orbits',output,flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('side',type=int,choices=(0,1))
    p.add_argument('--through',type=int,choices=range(1,15),default=14)
    p.add_argument('--source',type=Path)
    args=p.parse_args()
    limb=args.side
    with (ROOT/f'order29-parity-eight-sums-{limb}.lock').open('w') as lock:
        flock(lock,LOCK_EX)
        main(limb,args.through,args.source)
