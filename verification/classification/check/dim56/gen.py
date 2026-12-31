"""All vectors of norm 6 of a lattice of dimension 56 with a small or trivial known group, and N(u) for 8 of them.

Usage: python3 gen.py <name>   (HM_C8 ... HM_L56 Ozeki dim56min6 BQS; --save keeps the vectors for iso_bqs.py)
5 to 40 minutes and about 6 GB of memory for each lattice.
Known vectors r, v with (r,v)=3 give r-v; the set is closed under this and under the group (given generators and -1).
The seeds are the vectors of norm 6 of BKZ bases, with new random bases until they generate the lattice; if the closure
stops, more seeds are added (r-v-w, or new bases).
Duplicates are recognized by a 64-bit weighted sum of the coordinates. A collision of keys could only lose a vector, and
then the count would not reach 15,590,400 and the program would fail."""
import json, sys, time, hashlib, numpy as np
from fpylll import BKZ, GSO, LLL, IntegerMatrix
from fpylll.algorithms.bkz2 import BKZReduction
import cypari2
import os
from common import DATA, RES, require
pari=cypari2.Pari()
SAVE='--save' in sys.argv; argv=[a for a in sys.argv if a!='--save']
name=argv[1]; K=int(argv[2]) if len(argv)>2 else 8
G0,gens0=json.load(open(os.path.join(DATA,f'{name}.json')))
n=56; TOTAL=15590400
G0=np.array(G0,dtype=np.int64)
def bkz(G,block=24):
    C=np.linalg.cholesky(G.astype(float))
    A=IntegerMatrix.from_matrix([[int(round(v*2**30)) for v in row] for row in C]); U=IntegerMatrix.identity(n)
    M=GSO.Mat(A,U=U,float_type="mpfr"); LLL.Reduction(M)(); BKZReduction(M)(BKZ.Param(block,max_loops=4,flags=BKZ.MAX_LOOPS|BKZ.AUTO_ABORT))
    return np.array([[U[i,j] for j in range(n)] for i in range(n)],dtype=np.int64)
U=bkz(G0); Gr=U@G0@U.T
Ui=pari.matrix(n,n,[int(x) for x in U.flatten()])**-1
Uinv=np.array([[int(Ui[i,j]) for j in range(n)] for i in range(n)],dtype=np.int64)
gens=[U@np.array(x,dtype=np.int64)@Uinv for x in gens0]+[-np.eye(n,dtype=np.int64)]
for g in gens: assert (g@Gr@g.T==Gr).all()
GrF=Gr.astype(np.float32)
rng=np.random.default_rng(12345)
Wk=rng.integers(-2**62,2**62,size=n,dtype=np.int64)
def keys(C):
    with np.errstate(over='ignore'): return C@Wk
t0=time.time()
X=np.zeros((TOTAL+10,n),dtype=np.float32); cnt=0
known=set(); todo=[]
def add(C):
    """Add the unknown rows of C and their orbits; new representatives go to todo."""
    global cnt
    if len(C)==0: return 0
    k=keys(C); k,ix=np.unique(k,return_index=True); C=C[ix]
    m=np.fromiter((x not in known for x in k.tolist()),dtype=bool,count=len(k))
    C=C[m]; k=k[m]
    if len(C)==0: return 0
    known.update(k.tolist())
    new=[C]; queue=[C]
    while queue:
        fr=queue.pop()
        if len(fr)>20000: queue.append(fr[20000:]); fr=fr[:20000]
        Y=np.vstack([fr@g for g in gens])
        ky=keys(Y); ky,ix=np.unique(ky,return_index=True); Y=Y[ix]
        m=np.fromiter((x not in known for x in ky.tolist()),dtype=bool,count=len(ky))
        Y=Y[m]
        if len(Y): known.update(ky[m].tolist()); new.append(Y); queue.append(Y)
    A=np.vstack(new)
    if cnt+len(A)>TOTAL: raise SystemExit("too many norm-6 vectors: not extremal?")
    X[cnt:cnt+len(A)]=A; todo.extend(range(cnt,cnt+len(C))); cnt+=len(A)
    return len(A)
def basis6(Bm):
    R=Bm@Gr@Bm.T; return Bm[[i for i in range(n) if R[i,i]==6]]
add(basis6(np.eye(n,dtype=np.int64)))
def span_index():
    Y=X[:cnt].astype(np.int64); Y=Y[np.random.default_rng(2).choice(cnt,min(cnt,4000),replace=False)]
    P=pari.matrix(Y.shape[0],n,[int(x) for x in Y.flatten()]); H=pari.mathnf(P.mattranspose())
    return 0 if H.ncols()<n else abs(int(pari.matdet(H)))
rng0=np.random.default_rng(1)
def rerand(tries=20):
    added=0
    for _ in range(tries):
        A=np.eye(n,dtype=np.int64)
        for _ in range(4*n):
            i,j=rng0.choice(n,2,replace=False); A[i]+=int(rng0.choice([-1,1]))*A[j]
        U2=bkz(A@Gr@A.T,20); added+=add(basis6(U2@A))
        if added: return added
    return added
def seed(k=64):
    added=0
    for _ in range(k):
        r=X[int(rng0.integers(cnt))].astype(np.int64)
        js=np.nonzero(X[:cnt]@(GrF@r)==2)[0]
        if not len(js): continue
        t=r-X[int(rng0.choice(js))].astype(np.int64)
        ws=np.nonzero(X[:cnt]@(GrF@t)==4)[0][:200]
        added+=add(t[None,:]-X[ws].astype(np.int64))
    return added
while True:
    ix=span_index(); print(f"{name}: seeds {cnt}, span index {ix}",flush=True)
    if ix==1: break
    rerand(tries=1)
BATCH=256; CH=1_000_000; p=0; last=0
while cnt<TOTAL:
    if not todo:
        a=seed() or rerand(); print(f"{name}: seeded {a}, vectors {cnt}",flush=True)
        if a==0: break
        continue
    idx=np.array(todo[-BATCH:]); del todo[-BATCH:]; p+=len(idx)
    R=X[idx]; W=GrF@R.T
    c0=cnt
    for s in range(0,c0,CH):
        D=X[s:min(s+CH,c0)]@W
        a,b=np.nonzero(D==3)
        if len(a):
            add(R[b].astype(np.int64)-X[a+s].astype(np.int64))
            if cnt>=TOTAL: break
    if time.time()-last>30:
        last=time.time(); print(f"{name}: processed {p}, todo {len(todo)}, vectors {cnt} t={time.time()-t0:.0f}s",flush=True)
print(f"{name}: total {cnt} (expected {TOTAL}), t={time.time()-t0:.0f}s",flush=True)
require(cnt==TOTAL,"closure stopped early")
X=X[:cnt]
# check on the rows themselves: norm 6
for s in range(0,cnt,CH):
    Y=X[s:s+CH]; require((np.rint(np.einsum('ij,jk,ik->i',Y,GrF,Y))==6).all(),'norm 6')
# distinct: a row was added only when its key was new, and equal rows have equal keys
require(len(known)==cnt,'distinct'); del known
if SAVE:
    # keep all vectors (coordinates in the reduced basis) for iso_bqs.py
    os.makedirs(os.path.join(os.path.dirname(DATA),'build'),exist_ok=True)
    require(np.abs(X).max()<127,'coordinates fit in int8')
    np.savez(os.path.join(os.path.dirname(DATA),'build',f'{name}.vectors.npz'),X=X.astype(np.int8),U=U,Gr=Gr)
vals=[]
pick=sorted(set([0]+list(np.random.default_rng(0).choice(cnt,K-1,replace=False))))
for ri in pick:
    r=X[ri].astype(np.int64); d=X@(Gr@r).astype(np.float32)
    V=X[d==3]; m=V.shape[0]
    IP=np.rint(V@GrF@V.T).astype(np.int64)
    H=np.stack([np.bincount((IP[i]+6),minlength=13) for i in range(m)]); H=H[np.lexsort(H.T[::-1])]
    vals.append({"u":[int(x) for x in (r@Uinv)],"N":int(m),"hash":hashlib.sha256(H.astype(np.int32).tobytes()).hexdigest()[:16]})
json.dump({"name":name,"total":int(cnt),"gens":len(gens0),"method":"gen2","vals":vals},open(os.path.join(RES,f"{name}.vals.json"),"w"))
print(f"{name}: N sizes {sorted(set(v['N'] for v in vals))}, hashes {[v['hash'] for v in vals]}, t={time.time()-t0:.0f}s")
require(all(v['N']==3728 for v in vals),'|V(u)|=3728')
print(f'PASS gen {name}: all {TOTAL} vectors of norm 6, {len(vals)} sampled values')
