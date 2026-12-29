"""An exact zero order-fifteen projection search through 8, 12 and 32 dimensions per sign."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import re
from time import monotonic

import numpy as np
from sage.all import GF, QQ, ZZ, block_matrix, identity_matrix, load, matrix

from involutive_neighbor_check import compile_enumerator, run_enumerator
from involutive_order3_fast import compile_fast
from involutive_order3_fibers import Fiber, compile_fiber, left_coordinates, normalized, save_short_witness
from order15_final_fiber import LastBlock
from signed_six_from_five import packed


ROOT=Path('involutive-neighbors')


def shell(record,scale,upper,exe):
    image,lift,form,original_scale=record
    gram=(scale*form/original_scale).change_ring(ZZ)
    results=run_enumerator(exe,gram.rows(),upper,max_print=2**21)
    assert 2*len(results['vectors'])==sum(results['counts'].values())
    coords=np.asarray([row for row,_ in results['vectors']],dtype=np.int64).reshape(-1,form.nrows())
    norm=np.asarray([n for _,n in results['vectors']],dtype=np.int64)
    M=np.asarray(gram.rows(),dtype=np.int64)
    P=np.asarray(((scale*image).change_ring(ZZ)%2).rows(),dtype=np.int64)
    lift_matrix=np.asarray(lift.rows(),dtype=np.int64)
    if len(coords):
        size=int(np.max(np.abs(coords)))
        assert form.nrows()**2*size**2*int(np.max(np.abs(M)))<2**63
        assert form.nrows()*size*int(np.max(np.abs(lift_matrix)))<2**63
    assert np.array_equal(((coords@M)*coords).sum(axis=1),norm)
    points=coords@lift_matrix
    parity=(coords@P)%2
    zero=np.zeros((1,image.ncols()),dtype=np.int64)
    return (np.r_[0,norm,norm],np.concatenate((zero,parity,parity)),
            np.concatenate((zero,points,-points))),results['counts']


def pair_shell(left,right,transform,wanted):
    target=defaultdict(list)
    n0,r0,l0=left
    n1,r1,l1=right
    for i,(norm,signature) in enumerate(zip(n1,packed(r1))):
        target[int(norm),int(signature)].append(i)
    pairs=[]
    mod=np.asarray((transform%2).rows(),dtype=np.int64)
    for i,(norm,signature) in enumerate(zip(n0,packed(r0@mod))):
        for other in target.get((wanted-int(norm),int(signature)),()):
            pairs.append((matrix(ZZ,[l0[i].tolist()]),matrix(ZZ,[l1[other].tolist()])))
    return pairs


def make_source(F,basis,maximum=120):
    try:
        return Fiber(compile_fast(maximum,basis.nrows()),5*F,basis,True,maximum)
    except AssertionError:
        return Fiber(compile_fiber(),5*F,basis,False,maximum)


def order_five_reviews(rep,W0,W1,torus):
    closed={}
    pattern=re.compile(rb'^Root orbit (\d+) side ([01]) complete;[^\n]*\n',re.M)
    for path in sorted(Path('.').glob(f'INVOLUTIVE-Q8-ORDER5-ROOT-FIBERS-{rep}-*-*.txt')):
        raw=path.read_bytes()
        ends={match.groups():match.end() for match in pattern.finditer(raw)}
        for key,_ in sorted(ends):
            orbit=int(key)
            branched=re.search(rf'^Root orbit {orbit} balanced shells excluded;[^\n]*\n'.encode(),raw,re.M)
            if (key,b'0') in ends and (key,b'1') in ends and branched is not None:
                stable=raw[:max(ends[key,b'0'],ends[key,b'1'],branched.end())]
                digest=sha256(stable).hexdigest()
                receipt=ROOT/f'order5-root-receipt-{rep}-{orbit}-{digest[:16]}.txt'
                if receipt.exists():
                    assert receipt.read_bytes()==stable
                else:
                    receipt.write_bytes(stable)
                closed[orbit]=(str(receipt),digest)
    W=W0.stack(W1)
    I=identity_matrix(ZZ,56)
    J=W.inverse()*block_matrix(ZZ,[[I,0],[0,-I]])*W
    A=W.inverse()*block_matrix(ZZ,[[torus[0]**7,0],[0,torus[1]**7]])*W
    _,roots=load(str(ROOT/f'order5-root-projection-orbits-{rep}.sobj'))
    matched={normalized((vector*g).list()):i for i,(vector,_) in enumerate(roots) if i in closed
             for g in (A**0,A,J,A*J)}
    return matched,closed


def affine_shell(record,offset,F,upper):
    image,lift,_,_=record
    visitor=make_source(F,image,240)
    values,nodes=visitor.search(offset,upper)
    counts=defaultdict(int)
    result=[]
    coordinates=left_coordinates(image)
    for vector,length in values:
        key=coordinates(vector-offset).change_ring(ZZ)
        assert key*image==vector-offset
        mod=((15*vector).change_ring(ZZ)%2).row(0)
        result.append((length,list(mod),(key*lift).row(0).list()))
        counts[int(length)]+=1
    # Zero is returned as an affine point with appended coordinate one.
    norms,bits,rows=zip(*result) if result else ((),(),())
    return (np.asarray(norms,dtype=np.int64),np.asarray(bits,dtype=np.int64).reshape(-1,56),
            np.asarray(rows,dtype=np.int64).reshape(-1,56)),dict(counts),nodes


def packed_source(fiber, form, signature, bound):
    coords=matrix(QQ,[signature])
    origin=coords*fiber.K
    if not fiber.fast:
        values,nodes=fiber.search(origin,bound)
        rows=np.asarray([(15*point).change_ring(ZZ).row(0) for point,_ in values],dtype=np.int64)
        return rows.reshape(-1,56),np.asarray([int(n) for _,n in values],dtype=np.int64),nodes
    coords-=matrix(ZZ,[[ZZ(x.round()) for x in coords.row(0)]])
    col=(coords*fiber.gram).change_ring(ZZ).row(0)
    d=ZZ(coords.row(0)*col)+1
    extra=(coords*fiber.upper.transpose()).row(0)
    assert sum(di*x*x for di,x in zip(fiber.diag,extra))+1==d
    raw=fiber.fast_output(bound,col,d,extra)
    assert raw[-1]=='done' and raw[-2].endswith(': 0')
    rows,norms,counts=[],[],{}
    nodes=None
    for line in raw:
        if line.startswith('vector of norm '):
            title,position=line.split(':')
            rows.append(position)
            norms.append(int(title.split()[-1])-1)
        elif line.startswith('nonzero vectors of norm '):
            length,count=line.rsplit(' ',2)[-2:]
            counts[int(length[:-1])-1]=int(count)//2
        elif line.startswith('nodes '):
            assert nodes is None
            nodes=int(line.split()[1])
    assert dict(Counter(norms))==counts and nodes is not None
    if not rows:
        return np.empty((0,56),dtype=np.int64),np.empty(0,dtype=np.int64),nodes
    points=np.fromstring(' '.join(rows),sep=' ',dtype=np.int64).reshape(len(rows),33)
    assert np.all(points[:,-1]==1) and np.max(np.abs(points))<=64
    origin=(15*coords*fiber.K).change_ring(ZZ)
    assert 15*32*64*int(max(map(abs,fiber.K.list())))+int(max(map(abs,origin.list())))<2**60
    output=15*points[:,:-1]@np.asarray(fiber.K.rows(),dtype=np.int64)+np.asarray(origin.rows(),dtype=np.int64)
    assert 56**2*int(np.max(np.abs(output)))**2*int(np.max(np.abs(form)))<2**62
    lengths=np.asarray(norms,dtype=np.int64)
    assert np.array_equal(((output@form)*output).sum(axis=1),15*lengths) and np.all(lengths<=bound)
    return output,lengths,nodes


def check_packed_source(rep):
    F0,F1,W0,W1,*_=load(str(ROOT/'glue.sobj'))
    blocks,data,*_=load(str(ROOT/f'order15-projection-chain-{rep}.sobj'))
    for s,(F,W) in enumerate(((F0,W0),(F1,W1))):
        full=load(str(ROOT/f'sign-0-{s}-four-candidates.sobj'))[0]
        assert (full*F*full.transpose())[0,0]==4
        moving=left_coordinates(W)(full*W*blocks[-1])
        want=ZZ((15*moving*F*moving.transpose())[0,0])
        solver=make_source(F,data[s][-1][0].change_ring(ZZ),240)
        signature=tuple(solver.coordinates(moving).row(0))
        a,n=solver.search(moving,want)
        rows,lengths,visits=packed_source(solver,np.asarray(F.rows(),dtype=np.int64),signature,want)
        assert n==visits and any(y==moving and q==want for y,q in a)
        exact={(tuple((15*y).change_ring(ZZ).row(0)),int(q)) for y,q in a}
        assert exact=={(tuple(v),int(q)) for v,q in zip(rows.tolist(),lengths.tolist())}
        print('Packed moving source controls',rep,s,'matches',len(a),'nodes',n,flush=True)


def torus_a_representatives(pairs,projections,torus):
    """The order-four action stabilizes H and acts on the projected pair."""
    action=[M**7 for M in torus]
    assert all(M*M==-1 for M in action)
    assert all(P*M==M*P for P,M in zip(projections,action))
    def signature(pair):
        return normalized(pair[0].list()+pair[1].list())
    ordered=[tuple((15*lift*P).change_ring(ZZ) for lift,P in zip(pair,projections)) for pair in pairs]
    lookup={signature(pair):i for i,pair in enumerate(ordered)}
    assert len(lookup)==len(pairs)
    result={}
    for i,pair in enumerate(ordered):
        other=lookup[signature(tuple(row*M for row,M in zip(pair,action)))]
        pivot=min(i,other)
        result.setdefault(pivot,set()).update((i,other))
    assert sorted(i for indices in result.values() for i in indices)==list(range(len(pairs)))
    return [pairs[i] for i in sorted(result)],{i:sorted(rows) for i,rows in sorted(result.items())}


def main(rep,m3,m5,lo,hi,n,fixed_index,residues,torus_a):
    F0,F1,W0,W1,Phi,A0,A1,torus=load(str(ROOT/'glue.sobj'))
    N,G,_,H=load(str(ROOT/'neighbor-0.sobj'))
    suffix='-through-10' if n==10 else ''
    blocks,data,_,fixed_basis,_,fixed_shell=load(str(ROOT/f'order15-projection-chain-{rep}{suffix}.sobj'))
    G0=N.inverse()*G*N.inverse().transpose()
    Hi=H.inverse()
    if residues is not None:
        residues=sorted(set(residues))
        assert all(0<=v<29 for v in residues) and {(-v)%29 for v in residues}==set(residues)
        print('Restricted signed source residues modulo 29:',residues,flush=True)
    exe=compile_enumerator('build-orbit')
    A,B,C,project_a=[],[],[],[]
    upper_a=(2*m3 if not n else 10*m3-2*n)
    upper_b=(2*m5 if not n else 6*m5-2*n)
    total=240-10*m3-6*m5+2*n
    assert min(upper_a,upper_b,total)>=0
    if n:
        keys=sorted(key for key,m in fixed_shell.items() if m==n)
        assert 0<=fixed_index<len(keys)
        start_fixed=(matrix(ZZ,[keys[fixed_index]])*fixed_basis)
        splits=2*start_fixed*W0.stack(W1).inverse()
        fixed_signs=(splits[:,:56],splits[:,56:])
        print('Order-fifteen fixed orbit',fixed_index,'of',len(keys),'at norm',n,flush=True)
    else:
        assert fixed_index==0
        fixed_signs=(matrix(ZZ,1,56),)*2
    base=[]
    for s,(F,W) in enumerate(((F0,W0),(F1,W1))):
        w=left_coordinates(W)
        b,a,c=(w(W*P) for P in blocks[1:])
        b_rows,b_lift,b_form,b_scale=data[s][1]
        a_rows,a_lift,_,_=data[s][2]
        # Make the lift of each small block invisible in the other one.
        # The exact equality of the two rank-12 images guarantees integral shifts.
        adjustment=left_coordinates(a_rows)(b_lift*a).change_ring(ZZ)
        b_lift-=adjustment*a_lift
        assert b_lift*b==b_rows and (b_lift*a).is_zero() and (a_lift*b).is_zero()
        fixed_rows,fixed_lift,_,_=data[s][0]
        prefix=left_coordinates(fixed_rows)(fixed_signs[s]).change_ring(ZZ)*fixed_lift
        assert prefix*w(W*blocks[0])==fixed_signs[s]
        base.append(prefix)
        if n:
            a_shell,a_counts,an=affine_shell(data[s][2],prefix*a,F,upper_a)
            b_shell,b_counts,bn=affine_shell((b_rows,b_lift,b_form,b_scale),prefix*b,F,upper_b)
            print('Affine small block nodes',s,an,bn,flush=True)
        else:
            a_shell,a_counts=shell(data[s][2],3,upper_a,exe)
            b_shell,b_counts=shell((b_rows,b_lift,b_form,b_scale),5,upper_b,exe)
        A.append(a_shell)
        B.append(b_shell)
        C.append(c)
        project_a.append(a)
        print('Signed small block counts',s,a_counts,b_counts,flush=True)
    pairs_a=pair_shell(*A,Phi,upper_a)
    pairs_b=pair_shell(*B,Phi,upper_b)
    if m5==2 and pairs_b:
        matched,closed=order_five_reviews(rep,W0,W1,torus)
        skipped=set()
        kept=[]
        project=blocks[0]+blocks[1]
        for pair in pairs_b:
            positive,negative=[v+b for v,b in zip(pair,base)]
            image=(5*(positive*W0+negative*W1)*project/2).change_ring(ZZ)
            key=normalized(image.list())
            if key in matched:
                skipped.add(matched[key])
            else:
                kept.append(pair)
        print('Previously checked order-five roots',[(i,*closed[i]) for i in sorted(skipped)],
              'discarded small block pairs',len(pairs_b)-len(kept),flush=True)
        pairs_b=kept
    # Whole-vector sign can be fixed on the first nonzero A block.
    if n==0:
        pairs_a=[p for p in pairs_a if tuple(p[0].list()+p[1].list()) <=
                 tuple(-v for v in p[0].list()+p[1].list())]
    if torus_a:
        assert n==0
        assert residues is None or {12*v%29 for v in residues}==set(residues)
        Hbasis=H*N.inverse()
        W=W0.stack(W1)
        zero=matrix(ZZ,56,56)
        action=W.inverse()*block_matrix(ZZ,[[torus[0]**7,zero],[zero,torus[1]**7]])*W
        assert (Hbasis*action*Hbasis.inverse()).denominator()==1
        assert all(action*P==P*action for P in blocks)
        pairs_a,partition=torus_a_representatives(pairs_a,project_a,torus)
        name=ROOT/f'order15-small-A-torus-r{rep}-m3-{m3}.json'
        content=json.dumps(list(partition.values()))+'\n'
        if name.exists():
            assert name.read_text()==content
        else:
            name.write_text(content)
        print('Reduced small order-three component by the marked order-four action.',
              'Partition SHA-256',sha256(content.encode()).hexdigest(),flush=True)
    print('Exact small block pairs for the ordinary norms',rep,m3,m5,len(pairs_a),len(pairs_b),flush=True)
    hi=len(pairs_a) if hi is None else hi
    assert 0<=lo<=hi<=len(pairs_a)
    print(f'Requested small pair interval [{lo},{hi}).',flush=True)
    basis=[data[s][-1][0].change_ring(ZZ) for s in (0,1)]
    source=[make_source(F,K) for F,K in zip((F0,F1),basis)]
    print('Initialized both rank-32 source lattices.',flush=True)
    target=[]
    for s,(F,K,alpha) in enumerate(zip((F0,F1),basis,(A0,A1))):
        target.append(LastBlock(F,K,alpha,240,f'{rep}-{s}'))
        target[-1].prepare_batch(C[s])
        print('Initialized rank-32 target lattice',s,flush=True)
    forms=[np.asarray(F.rows(),dtype=np.int64) for F in (F0,F1)]
    @lru_cache(maxsize=4096)
    def small_source(side,coordinates,bound):
        return packed_source(source[side],forms[side],coordinates,bound)
    modmap=(Phi,Phi.change_ring(GF(2)).inverse().change_ring(ZZ))
    binary_maps=[np.asarray((P%2).rows(),dtype=np.int64) for P in modmap]
    norms=tuple(15*F for F in (F0,F1))
    weights=[np.asarray((value%29).column(0),dtype=np.int64) for value in (A0,A1)]
    nodes=[0,0]
    tried=0
    start=monotonic()
    for i in range(lo,hi):
        rowa=pairs_a[i]
        for rowb in pairs_b:
            lifts=[start+a+b for start,a,b in zip(base,rowa,rowb)]
            for s in (0,1):
                t=1-s
                y=lifts[s]*C[s]
                residue=ZZ((y*norms[s]*y.transpose())[0,0])%15
                limit=(total-s)//2
                limit-=(limit-residue)%15
                if limit<0:
                    continue
                qcoords=source[s].coordinates(y)
                signature=tuple(x-x.floor() for x in qcoords.row(0))
                previous=small_source.cache_info().hits
                points,lengths,visited=small_source(s,signature,limit)
                if small_source.cache_info().hits==previous:
                    nodes[0]+=visited
                if not len(points):
                    continue
                offset=(15*(lifts[s]-y)).change_ring(ZZ)
                assert int(max(map(abs,offset.list())))<2**60
                known=points+np.asarray(offset.rows(),dtype=np.int64)
                assert np.all(known%15==0)
                known//=15
                wants29=-((known%29)@weights[s])%29
                if residues is not None:
                    keep=np.isin(wants29,residues)
                    known,wants29,lengths=known[keep],wants29[keep],lengths[keep]
                wants2=(known%2)@binary_maps[s]%2
                budgets=total-lengths
                opposite=np.flatnonzero(wants29) if n else np.empty(0,dtype=np.int64)
                if len(opposite):
                    indices=np.concatenate((np.arange(len(known)),opposite))
                    wants2=wants2[indices]
                    wants29=np.concatenate((wants29,-wants29[opposite]%29))
                    budgets=budgets[indices]
                else:
                    indices=np.arange(len(known))
                tried+=len(indices)
                for k,found,visited in target[t].search_batch(lifts[t],C[t],wants2,wants29,budgets):
                    nodes[1]+=visited
                    for signed,_ in found:
                        row=matrix(ZZ,[known[indices[k]].tolist()])
                        vector=((row*(W0,W1)[s]+signed*(W0,W1)[t])*N/2).change_ring(ZZ)
                        if (vector*Hi).denominator()!=1:
                            _,J,_=load('quaternion-split.sobj')
                            vector=(vector*J).change_ring(ZZ)
                        assert (vector*Hi).denominator()==1 and (vector*G0*vector.transpose())[0,0]==8
                        save_short_witness(vector,8)
                        raise RuntimeError('An exact norm-eight vector was found')
        print(f'Completed small pair {i+1}/{hi}; affine targets {tried}, source/target nodes {nodes}, '
              f'elapsed {monotonic()-start:.2f}s',flush=True)
    name='Zero order-fifteen projection' if not n else f'Order-fifteen norm {n}, fixed orbit {fixed_index}'
    print(f'{name}, order-three {m3}, order-five {m5}, '
          f'representative {rep}, interval [{lo},{hi}) fully excluded.',flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('rep',type=int,choices=(0,1))
    p.add_argument('m3',type=int,choices=range(4,25,2))
    p.add_argument('m5',type=int,choices=range(2,41,2))
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int)
    p.add_argument('--projected',type=int,choices=(0,2,4,6,8,10),default=0)
    p.add_argument('--fixed-orbit',type=int,default=0)
    p.add_argument('--control',action='store_true')
    p.add_argument('--residue-filter',nargs='+',type=int)
    p.add_argument('--torus-a',action='store_true')
    args=p.parse_args()
    if args.control:
        check_packed_source(args.rep)
    else:
        main(args.rep,args.m3,args.m5,args.start,args.stop,args.projected,args.fixed_orbit,args.residue_filter,args.torus_a)
