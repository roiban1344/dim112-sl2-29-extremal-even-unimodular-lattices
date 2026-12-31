"""An explicit isometry between two lattices of type W_b, found from the vectors of norm 6 and the invariant N(u).

Usage: python3 iso.py W1_0 W5_1
All 15,590,400 vectors of norm 6 of both lattices are collected by closing under the group, and N(u) is computed for each
orbit of SL2(29). In the first lattice choose u1 and 55 vectors of V(u1) = {v: N(v)=6, (u1,v)=3} that are independent.
Their images are searched depth first among the vectors with the same value of N and the right inner products with the
images already chosen. A result T that is integral with T G_B T^t = G_A is an isometry (both lattices are unimodular)."""
import json, sys, time, hashlib, numpy as np
from fractions import Fraction
import cypari2
import os
from common import DATA, RES, require
import os
from fpylll import BKZ, GSO, LLL, IntegerMatrix
from fpylll.algorithms.bkz2 import BKZReduction
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
n=56; TOTAL=15590400
def bkz(G,block=24):
    C=np.linalg.cholesky(np.asarray(G,dtype=float))
    A=IntegerMatrix.from_matrix([[int(round(v*2**40)) for v in row] for row in C]); U=IntegerMatrix.identity(n)
    M=GSO.Mat(A,U=U,float_type="mpfr"); LLL.Reduction(M)(); BKZReduction(M)(BKZ.Param(block,max_loops=4,flags=BKZ.MAX_LOOPS|BKZ.AUTO_ABORT))
    return np.array([[U[i,j] for j in range(n)] for i in range(n)],dtype=np.int64)
def inv(U):
    P=pari.matrix(n,n,[int(x) for x in U.flatten()])**-1
    return np.array([[int(P[i,j]) for j in range(n)] for i in range(n)],dtype=np.int64)
CH=1_000_000
def dots(X,w,upto=None):
    m=len(X) if upto is None else upto; w=w.astype(np.float32); out=np.empty(m,dtype=np.float32)
    for s in range(0,m,CH): out[s:min(s+CH,m)]=X[s:min(s+CH,m)].astype(np.float32)@w
    return out
def load(name):
    G0,gens0=json.load(open(os.path.join(DATA,f'{name}.json'))); G0=np.array(G0,dtype=np.int64)
    U=bkz(G0); Gr=U@G0@U.T; Ui=inv(U)
    gens=[U@np.array(x,dtype=np.int64)@Ui for x in gens0]
    for g in gens: assert (g@Gr@g.T==Gr).all()
    X=np.zeros((TOTAL,n),dtype=np.int8); cnt=0; known=set(); reps=[]
    def add_orbit(x):
        nonlocal cnt
        k=x.astype(np.int16).tobytes()
        if k in known: return
        known.add(k); fr=[x]; orb=[x]
        while fr:
            F=np.array(fr); fr=[]
            for g in gens:
                for y in F@g:
                    kk=y.astype(np.int16).tobytes()
                    if kk not in known: known.add(kk); fr.append(y); orb.append(y)
        assert np.abs(np.array(orb)).max()<127; X[cnt:cnt+len(orb)]=np.array(orb,dtype=np.int8); reps.append(cnt); cnt+=len(orb)
    for i in range(n):
        if Gr[i,i]==6:
            e=np.zeros(n,dtype=np.int64); e[i]=1; add_orbit(e)
    p=0
    while cnt<TOTAL:
        r=X[reps[p]].astype(np.int64); p+=1
        d=dots(X,Gr@r,cnt)
        for j in np.nonzero(d==3)[0]:
            add_orbit(r-X[j].astype(np.int64))
            if cnt>=TOTAL: break
    del known
    GrF=Gr.astype(np.float32); hs=[]
    for ri in reps:
        r=X[ri].astype(np.int64); V=X[dots(X,Gr@r)==3].astype(np.float32)
        IP=np.rint(V@GrF@V.T).astype(np.int64)
        H=np.stack([np.bincount(IP[i]+6,minlength=13) for i in range(len(V))]); H=H[np.lexsort(H.T[::-1])]
        hs.append(hashlib.sha256(H.astype(np.int32).tobytes()).hexdigest()[:16])
    print(name,"orbits",len(reps),"distinct N",len(set(hs)),flush=True)
    return dict(G0=G0,U=U,Ui=Ui,Gr=Gr,X=X,reps=np.array(reps),hs=hs)
def orbit_hash(L,idx): return [L['hs'][k] for k in np.searchsorted(L['reps'],idx,side='right')-1]
def Vof(L,i):
    r=L['X'][i].astype(np.int64); d=dots(L['X'],L['Gr']@r)
    idx=np.nonzero(d==3)[0]; return L['X'][idx].astype(np.int64), orbit_hash(L,idx)
a,b=sys.argv[1:3]
t0=time.time(); A=load(a); B=load(b)
require(set(A['hs'])==set(B['hs']), "the sets of values differ: not isometric")
# u1 is the first representative of A, w1 one of B with the same value of N
u1=A['X'][A['reps'][0]].astype(np.int64); h1=A['hs'][0]
w1=B['X'][B['reps'][B['hs'].index(h1)]].astype(np.int64)
VA,hA=Vof(A,A['reps'][0]); VB,hB=Vof(B,B['reps'][B['hs'].index(h1)])
GA=A['Gr']; GB=B['Gr']
# 56 independent vectors of A: u1 and vectors of V(u1)
chosen=[u1]; ch_h=[h1]
for v,h in zip(VA,hA):
    M=np.array(chosen+[v],dtype=float)
    if np.linalg.matrix_rank(M)==len(chosen)+1: chosen.append(v); ch_h.append(h)
    if len(chosen)==n: break
assert len(chosen)==n
CA=np.array(chosen); IA=CA@GA@CA.T
IB=VB@GB@VB.T; ipw1=VB@GB@w1
cand=[[j for j in range(len(VB)) if hB[j]==ch_h[i] and ipw1[j]==IA[0,i]] for i in range(n)]
print("candidate sizes",[len(c) for c in cand[1:]],flush=True)
sol=None; nodes=0
def dfs(i,img):
    global sol,nodes
    nodes+=1
    if i==n:
        CB=np.array([w1]+[VB[j] for j in img])
        # T maps reduced coordinates of A to those of B: CA T = CB
        P=pari.matrix(n,n,[int(x) for x in CA.flatten()]); Q=pari.matrix(n,n,[int(x) for x in CB.flatten()])
        T=P**-1*Q
        if pari.denominator(T)!=1: return False
        T=np.array([[int(T[r,c]) for c in range(n)] for r in range(n)],dtype=np.int64)
        if (T@GB@T.T==GA).all(): sol=T; return True
        return False
    for j in cand[i]:
        if all(IB[j,img[k-1]]==IA[i,k] for k in range(1,i)) and j not in img:
            if dfs(i+1,img+[j]): return True
    return False
dfs(1,[])
print("search nodes",nodes,"found",sol is not None,"t=%.0fs"%(time.time()-t0),flush=True)
if sol is not None:
    # in the original bases F = U_A^{-1} T U_B
    F=A['Ui']@sol@B['U']
    assert (F@B['G0']@F.T==A['G0']).all() and abs(round(np.linalg.det(F.astype(float))))==1
    json.dump({"from":a,"to":b,"F":[[int(x) for x in r] for r in F],"note":"row convention: x in "+a+" coordinates maps to x F in "+b+" coordinates; F G_"+b+" F^t = G_"+a},open(os.path.join(RES,f"iso_{a}_{b}.json"),"w"))
    print("isometry verified: F G_B F^t = G_A, det F = ±1")
require(sol is not None,'no isometry found')
print(f'PASS iso {a} {b}: explicit isometry verified')
