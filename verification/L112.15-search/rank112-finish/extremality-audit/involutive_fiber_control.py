"""Positive control using the public norm-ten vector of L112.15."""
from collections import deque
from pathlib import Path
import sys
import numpy as np
from sage.all import GF, ZZ, load, matrix
from check_inputs import load_matrix
from involutive_order3_fibers import SignedPart
from involutive_order3_fast import compile_fast

def main():
    package = Path(sys.argv[1])/'lattices/L112.15'
    G=load_matrix(package/'gram.txt')
    generators=load_matrix(package/'generators.txt')
    A,B=generators[:112],generators[112:]
    row=Path('../L112.15-norm10.txt').read_text().splitlines()[-1]
    x=matrix(ZZ,[[int(c) for c in row.split()]])
    assert (x*G*x.transpose())[0,0]==10
    N,NG,_,H=load('involutive-neighbors/neighbor-0.sobj')
    hinv=H.inverse()
    r=x.change_ring(GF(29))
    residue=(29*hinv).change_ring(ZZ).change_ring(GF(29))
    queue=deque([(r,())])
    seen={tuple(r.row(0))}
    while queue:
        r,word=queue.popleft()
        if r*residue==0:
            break
        for i,g in enumerate([A,B]):
            w=r*g.change_ring(GF(29))
            k=tuple(w.row(0))
            if k not in seen:
                seen.add(k)
                queue.append((w,word+(i,)))
    else:
        raise RuntimeError('Witness failed to enter H')
    for i in word:
        x=x*[A,B][i]
    assert (x*hinv).denominator()==1
    T=load('involutive-neighbors/order3.sobj')[0][0]
    F0,F1,W0,W1,glue,a0,a1,_=load('involutive-neighbors/glue.sobj')
    U=W0.stack(W1)
    v=(2*x*N.inverse()*U.inverse()).change_ring(ZZ)
    vs=[v[:,:56],v[:,56:]]
    J=compile_fast()
    parts=[SignedPart(J,F,W,T,a,True) for F,W,a in [(F0,W0,a0),(F1,W1,a1)]]
    fs=[d*p.T/3 for d,p in zip(vs,parts)]
    ys=[d-f for d,f in zip(vs,fs)]
    length=[ZZ(3*(y*p.F*y.transpose())[0,0]) for y,p in zip(ys,parts)]
    s=min(range(2),key=length.__getitem__); t=1-s
    p,r=parts[s],parts[t]
    phi=[glue,glue.change_ring(GF(2)).inverse().change_ring(ZZ)]
    left,nodes=p.source.search(p.particular(3*fs[s])-fs[s],length[s])
    assert (ys[s],length[s]) in left
    desired2=vs[s]*phi[s]%2
    desired29=-(vs[s]*p.alpha)[0,0]%29
    y0=r.target_move(r.particular(3*fs[t]),desired2,desired29,fs[t])
    right,nodes2=r.target.search(y0,length[t])
    assert (ys[t],length[t]) in right
    batch=list(r.fast_targets(r.particular(3*fs[t]),fs[t],
               np.array(desired2.rows(),dtype=np.int64),
               np.array([desired29],dtype=np.int64),[length[t]]))
    assert len(batch)==1 and batch[0][0]==0 and set_key(batch[0][1])==set_key(right)
    print('Recovered the norm-ten witness in both fibers; exact original norm is',
          (x*G*x.transpose())[0,0], 'with',nodes+nodes2,'nodes',flush=True)

def set_key(results):
    return {(tuple(y.row(0)),p) for y,p in results}

if __name__=='__main__':
    main()
