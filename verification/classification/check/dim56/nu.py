"""The full set of values of N(u) for a lattice of dimension 56 with a large known group (definition in README.md).

All 15,590,400 vectors of norm 6 are collected by closing under the group, and N(u) is computed for one u in each orbit.
Usage: python3 nu.py <name>   (W1_0 W5_1 W0_1 W1_1 M Mt L_56c); reads data/<name>.json, writes results/<name>.vals.json.
4 to 30 minutes and about 6 GB of memory for each lattice."""
import json, os, sys, time, hashlib, numpy as np
import cypari2
import os
from common import DATA, RES, require
from fpylll import BKZ, GSO, LLL, IntegerMatrix
from fpylll.algorithms.bkz2 import BKZReduction
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
name=sys.argv[1]
G0,gens0=json.load(open(os.path.join(DATA,f'{name}.json')))
n=56
def bkz(G,block=24):
    C=np.linalg.cholesky(np.asarray(G,dtype=float))
    A=IntegerMatrix.from_matrix([[int(round(v*2**40)) for v in row] for row in C]); U=IntegerMatrix.identity(n)
    M=GSO.Mat(A,U=U,float_type="mpfr"); LLL.Reduction(M)(); BKZReduction(M)(BKZ.Param(block,max_loops=4,flags=BKZ.MAX_LOOPS|BKZ.AUTO_ABORT))
    return np.array([[U[i,j] for j in range(n)] for i in range(n)],dtype=np.int64)
G0=np.array(G0,dtype=np.int64)
U=bkz(G0); Gr=U@G0@U.T
Up=pari.matrix(n,n,[int(x) for x in U.flatten()]); Ui=Up**-1
Uinv=np.array([[int(Ui[i,j]) for j in range(n)] for i in range(n)],dtype=np.int64)
gens=[U@np.array(x,dtype=np.int64)@Uinv for x in gens0]
for x in gens: assert (x@Gr@x.T==Gr).all()
TOTAL=15590400
t0=time.time()
known=set()
CAP=TOTAL+10
X=np.zeros((CAP,n),dtype=np.float32); cnt=[0]
def row(i): return X[i].astype(np.int64)
def add_orbit(x):
    x=x.astype(np.int64)
    k=x.astype(np.int8).tobytes()
    if k in known: return 0
    known.add(k); fr=[x]; orb=[x]
    while fr:
        F=np.array(fr); fr=[]
        for gg in gens:
            Y=F@gg
            for y in Y:
                kk=y.astype(np.int8).tobytes()
                if kk not in known:
                    known.add(kk); fr.append(y); orb.append(y)
    A=np.array(orb,dtype=np.float32); X[cnt[0]:cnt[0]+len(orb)]=A; cnt[0]+=len(orb)
    return len(orb)
reps=[]  # (index of rep in rows, orbit size)
for i in range(n):
    if Gr[i,i]==6:
        e=np.zeros(n,dtype=np.int64); e[i]=1
        s=add_orbit(e)
        if s: reps.append((cnt[0]-s,s))
proc=0
if True:
    while proc<len(reps):
        ri,sz=reps[proc]; r=row(ri)
        d=X[:cnt[0]]@(Gr@r).astype(np.float32)
        for sgn,val in ((1,3),(-1,-3)):
            idx=np.nonzero(d==val)[0]
            for j in idx:
                c=r-sgn*row(j)
                s=add_orbit(c)
                if s: reps.append((cnt[0]-s,s))
        proc+=1
        if proc%20==0: print(f"{name}: reps {proc}/{len(reps)} vectors {cnt[0]} t={time.time()-t0:.0f}s",flush=True)
        if cnt[0]>=TOTAL: break
require(cnt[0]==TOTAL, "closure stopped early")
X=X[:cnt[0]]
# check on the rows themselves: norm 6
for s0 in range(0,cnt[0],1_000_000):
    Y=X[s0:s0+1_000_000]; require((np.rint(np.einsum('ij,jk,ik->i',Y,Gr.astype(np.float32),Y))==6).all(),"norm 6")
# distinct: a row was added only when its key (its bytes) was new, and equal rows have equal keys
require(len(known)==cnt[0],"distinct"); del known
print(f"{name}: total {cnt[0]} (expected {TOTAL}), orbits {len(reps)}, t={time.time()-t0:.0f}s",flush=True)
# invariants
GrF=Gr.astype(np.float32)
vals=[]
for ri,sz in reps:
    r=row(ri)
    d=X@(Gr@r).astype(np.float32)
    V=X[d==3]
    m=V.shape[0]
    IP=np.rint(V@GrF@V.T).astype(np.int64)
    H=np.stack([np.bincount((IP[i]+6),minlength=13) for i in range(m)])
    H=H[np.lexsort(H.T[::-1])]
    h=hashlib.sha256(H.astype(np.int32).tobytes()).hexdigest()[:16]
    vals.append({"orbit_size":sz,"N":int(m),"hash":h})
json.dump({"name":name,"total":int(cnt[0]),"expected":TOTAL,"orbits":len(reps),"vals":vals},open(os.path.join(RES,f"{name}.vals.json"),"w"))
print(f"{name}: N sizes {sorted(set(v['N'] for v in vals))}, distinct values {len(set(v['hash'] for v in vals))}, t={time.time()-t0:.0f}s")
require(all(v['N']==3728 for v in vals),'|V(u)|=3728')
print(f'PASS nu {name}: {len(vals)} orbits, {len(set(v["hash"] for v in vals))} values')
