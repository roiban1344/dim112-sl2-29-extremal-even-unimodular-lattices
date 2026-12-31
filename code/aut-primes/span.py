"""Theta LP with a spanning set of real p-elementary lattice theta series (no mfatkininit)."""
import cypari2, itertools, sys, time
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog
pari=cypari2.Pari(); pari.allocatemem(12*10**9)
pari('read("tlp.gp")')
class _G:
    def __getattr__(self,n): return pari(n)
gp=_G()
blockser_=None
def F(x): return Fraction(int(pari.numerator(x)), int(pari.denominator(x)))

def forms(dim, det, bound_factor=4):
    out=[]
    if dim==2:
        for a in range(1,det+1):
            if 3*a*a>det: break
            for b in range(-a,a+1):
                if (det+b*b)%(4*a)==0:
                    c=(det+b*b)//(4*a)
                    if c>=a: out.append([[2*a,b],[b,2*c]])
        return out
    if dim==4:
        for a in itertools.combinations_with_replacement(range(2,200,2),4):
            if a[0]*a[1]*a[2]*a[3]>bound_factor*det: continue
            r=[range(-(x//2),x//2+1) for x in a]
            for b in itertools.product(r[0],r[0],r[0],r[1],r[1],r[2]):
                G=[[a[0],b[0],b[1],b[2]],[b[0],a[1],b[3],b[4]],[b[1],b[3],a[2],b[5]],[b[2],b[4],b[5],a[3]]]
                d2=G[0][0]*G[1][1]-G[0][1]**2
                if d2<=0: continue
                M=pari.matrix(4,4,[x for row in G for x in row])
                if pari.matdet(M)!=det: continue
                if pari.matdet(pari.matrix(3,3,[G[i][j] for i in range(3) for j in range(3)]))<=0: continue
                out.append(G)
        return out

def blocklib(p,P,maxa=2):
    pari(f'Pq={P}; E=E4s(Pq); Ep=subsx(E,{p},Pq)')
    lib=[("E8",8,0,pari('E'),pari('Ep')),("rtE8",8,8,pari('Ep'),pari('E'))]
    seen=set()
    for dim in (2,4):
        for a in range(1,dim):
            if dim==4 and a>maxa: continue
            for G in forms(dim,p**a):
                M=pari.matrix(dim,dim,[x for row in G for x in row])
                Gd=p*pari.matsolve(M,pari.matid(dim))
                if pari.denominator(Gd)!=1: continue
                th=gp.blockser(M,P); thd=gp.blockser(Gd,P)
                key=str(gp.servec(th,P))+str(gp.servec(thd,P))
                if key in seen: continue
                seen.add(key)
                lib.append((f"B{dim}_{a}_{len(lib)}",dim,a,th,thd))
                # dual block
                key2=str(gp.servec(thd,P))+str(gp.servec(th,P))
                if key2 not in seen:
                    seen.add(key2); lib.append((f"B{dim}_{dim-a}d_{len(lib)}",dim,dim-a,thd,th))
    return lib

def spanning(p,n,s,P,target_dim,maxsmall=24,lib=None):
    lib=lib or blocklib(p,P)
    small=[b for b in lib if b[1]<8]
    gens=[]  # (th, thd, s_i)
    rows=[]
    rank=0
    def try_add(th,thd,si):
        nonlocal rank
        v=gp.servec(th,P)
        rows.append(v)
        M=pari.matrix(len(rows),P,[x for r in rows for x in r])
        r=int(pari.matrank(M))
        if r>rank:
            rank=r; gens.append((th,thd,si)); return True
        rows.pop(); return False
    # multisets of small blocks with total dim <= maxsmall, then E8 / rtE8 splits
    idx=range(len(small))
    for tot in range(0,maxsmall+1,2):
        for k in range(0,tot//2+1):
            for combo in itertools.combinations_with_replacement(idx,k):
                if sum(small[i][1] for i in combo)!=tot: continue
                rest=n-tot
                if rest<0 or rest%8: continue
                ssmall=sum(small[i][2] for i in combo)
                for b in range(0,rest//8+1):
                    a8=rest//8-b
                    si=ssmall+8*b
                    if (si-s)%2: continue
                    th=pari('1+O(x^%d)'%P); thd=pari('1+O(x^%d)'%P)
                    for i in combo: th=th*small[i][3]; thd=thd*small[i][4]
                    th=th*lib[0][3]**a8*lib[1][3]**b; thd=thd*lib[0][4]**a8*lib[1][4]**b
                    try_add(th,thd,si)
                    if rank>=target_dim: return gens
    return gens

def lp(p,n,s,P,mn=10,maxsmall=24):
    t0=time.time(); k=n//2; m=mn//2
    dat=pari(f'lpdata({p},{k},{s},10)') if False else None
    chi = 1 if s%2==0 else (-1)**k*p
    if s%2==0 and k%2: return "space-zero"
    if s%2==1 and ((-1)**k*p)%4!=1: return "space-zero"
    D=int(pari(f'mfdim([{p},{k},{chi}],4)'))
    if P<=D+10: return f"P too small, D={D}"
    gens=spanning(p,n,s,P,D,maxsmall)
    if len(gens)<D: return f"no spanning set: rank {len(gens)} < {D}"
    # basis matrices: theta coefficients T (P x D), dual coefficients scaled
    T=[[F(x) for x in gp.servec(g[0],P)] for g in gens]  # D x P
    W=[[Fraction(p)**((s-g[2])//2)*F(x) if s>=g[2] else F(x)/Fraction(p)**((g[2]-s)//2) for x in gp.servec(g[1],P)] for g in gens]
    q=lambda x: pari(f"{x.numerator}/{x.denominator}")
    # echelonize: pivot columns
    Tm=pari.matrix(D,P,[q(x) for r in T for x in r])
    piv=list(pari.matindexrank(Tm)[1]); piv=[int(i)-1 for i in piv]
    Sub=pari.matrix(D,D,[q(T[i][j]) for i in range(D) for j in piv])
    Inv=pari.matsolve(Sub,pari.matid(D))   # new basis b_j = sum_i Inv[j,i]... rows
    # new theta rows: Inv^T? we want combos c (D) with theta = c^T T; set c = Inv * e
    Tn=Inv*Tm
    Wm=pari.matrix(D,P,[q(x) for r in W for x in r])
    Wn=Inv*Wm
    C=[[F(Tn[i,j]) for i in range(D)] for j in range(P)]   # P x D
    CW=[[F(Wn[i,j]) for i in range(D)] for j in range(P)]
    return solve(C,CW,m,P,D,f"D={D},P={P},t={time.time()-t0:.0f}s")

def solve(C,CW,m,P,D,info):
    E=[C[j] for j in range(m)]+[CW[0]]; e=[Fraction(1)]+[Fraction(0)]*(m-1)+[Fraction(1)]
    H=[C[j] for j in range(m,P)]+[CW[j] for j in range(1,P)]
    def mx(r): return max(abs(x) for x in r) or Fraction(1)
    Hs=np.array([[float(x/mx(r)) for x in r] for r in H])
    Em=[max(mx(r),abs(v)) for r,v in zip(E,e)]
    Es=np.array([[float(x/s) for x in r] for r,s in zip(E,Em)]); es=np.array([float(v/s) for v,s in zip(e,Em)])
    ne,nh=len(E),len(H)
    A=np.zeros((D+1,ne+nh)); A[:D,:ne]=Es.T; A[:D,ne:]=Hs.T; A[D,:ne]=es
    b=np.zeros(D+1); b[D]=1
    res=linprog(np.zeros(ne+nh),A_eq=A,b_eq=b,bounds=[(None,None)]*ne+[(0,None)]*nh,method='highs')
    if res.status!=0:
        r2=linprog(np.zeros(D),A_ub=-Hs,b_ub=np.zeros(nh),A_eq=Es,b_eq=es,bounds=[(None,None)]*D,method='highs')
        return ("feasible(float) " if r2.status==0 else f"undecided({res.status},{r2.status}) ")+info
    y=res.x[ne:]; S=[i for i in range(nh) if y[i]>1e-12]
    q=lambda x: pari(f"{x.numerator}/{x.denominator}")
    rows=[[E[i][c] for i in range(ne)]+[H[j][c] for j in S] for c in range(D)]+[list(e)+[Fraction(0)]*len(S)]
    rhs=[Fraction(0)]*D+[Fraction(1)]
    M=pari.matrix(len(rows),ne+len(S),[q(x) for r in rows for x in r]); bb=pari.matrix(len(rows),1,[q(x) for x in rhs])
    sol=pari.matinverseimage(M,bb)
    if len(sol)==0: return "cert-fail "+info
    ys=[F(sol[ne+i,0]) for i in range(len(S))]
    if all(v>=0 for v in ys): return f"INFEASIBLE (exact Farkas, support {len(S)}) "+info
    return "cert-neg "+info

if __name__=="__main__":
    p,n,s,P=map(int,sys.argv[1:5]); mn=int(sys.argv[5]) if len(sys.argv)>5 else 10
    print(f"{p} n={n} s={s} mn={mn}:", lp(p,n,s,P,mn), flush=True)

import ppl
from math import lcm
def solve_exact(C,CW,m,P,D,info,extra=None):
    V=[ppl.Variable(i) for i in range(D)]
    cs=ppl.Constraint_System()
    def expr(row,const=Fraction(0)):
        L=lcm(*[x.denominator for x in row],const.denominator)
        ex=ppl.Linear_Expression(0)
        for i,x in enumerate(row):
            if x: ex+= int(x*L)*V[i]
        return ex, int(const*L)
    for j in range(m):
        ex,c=expr(C[j],Fraction(1 if j==0 else 0)); cs.insert(ex==c)
    ex,c=expr(CW[0],Fraction(1)); cs.insert(ex==c)
    for j in range(m,P):
        ex,c=expr(C[j]); cs.insert(ex>=0)
    for j in range(1,P):
        ex,c=expr(CW[j]); cs.insert(ex>=0)
    if extra: extra(cs,V,expr)
    mip=ppl.MIP_Problem(D); mip.add_constraints(cs)
    return ("feasible(exact)" if mip.is_satisfiable() else "INFEASIBLE(exact ppl)")+" "+info
solve=solve_exact

MODP=(1<<61)-1
def spanning_fast(p,n,s,P,target_dim,maxsmall=24,lib=None,extra_checks=3):
    lib=lib or blocklib(p,P)
    small=[b for b in lib if b[1]<8]
    vec={}
    def ser2list(f): return [int(x) for x in gp.servec(f,P)]
    for b in lib: vec[b[0]]=(ser2list(b[3]),ser2list(b[4]))
    pivrows=[]  # list of (pivot index, reduced vector) mod MODP
    gens=[]; checks=[]
    def reduce(v):
        v=[x%MODP for x in v]
        for (pi,r) in pivrows:
            if v[pi]:
                c=v[pi]
                v=[(a-c*b)%MODP for a,b in zip(v,r)]
        return v
    idx=range(len(small))
    for tot in range(0,maxsmall+1,2):
        for k in range(0,tot//2+1):
            for combo in itertools.combinations_with_replacement(idx,k):
                if sum(small[i][1] for i in combo)!=tot: continue
                rest=n-tot
                if rest<0 or rest%8: continue
                ssmall=sum(small[i][2] for i in combo)
                for b in range(0,rest//8+1):
                    a8=rest//8-b; si=ssmall+8*b
                    if (si-s)%2: continue
                    th=pari('1+O(x^%d)'%P); thd=pari('1+O(x^%d)'%P)
                    for i in combo: th=th*small[i][3]; thd=thd*small[i][4]
                    th=th*lib[0][3]**a8*lib[1][3]**b; thd=thd*lib[0][4]**a8*lib[1][4]**b
                    v=reduce(ser2list(th))
                    nz=[i for i,x in enumerate(v) if x]
                    if nz:
                        pi=nz[0]; inv=pow(v[pi],MODP-2,MODP)
                        r=[(x*inv)%MODP for x in v]
                        # keep pivrows fully reduced not needed for rank
                        pivrows.append((pi,r)); gens.append((th,thd,si))
                    elif len(checks)<extra_checks:
                        checks.append((th,thd,si))
                    if len(gens)>=target_dim and len(checks)>=extra_checks: return gens,checks
    return gens,checks

def lp_fast(p,n,s,P,mn=10,maxsmall=24):
    t0=time.time(); k=n//2; m=mn//2
    if s%2==0 and k%2: return "space-zero"
    if s%2==1 and ((-1)**k*p)%4!=1: return "space-zero"
    chi = 1 if s%2==0 else (-1)**k*p
    D=int(pari(f'mfdim([{p},{k},{chi}],4)'))
    if P<=D+10: return f"P too small, D={D}"
    gens,checks=spanning_fast(p,n,s,P,D,maxsmall)
    if len(gens)<D: return f"no spanning set: rank {len(gens)} < {D}"
    q=lambda x: pari(f"{x.numerator}/{x.denominator}")
    def scaled_dual(g):
        e=(s-g[2])//2
        return [Fraction(p)**e*int(x) if e>=0 else Fraction(int(x),p**(-e)) for x in gp.servec(g[1],P)]
    Tm=pari.matrix(D,P,[int(x) for g in gens for x in gp.servec(g[0],P)])
    Wm=pari.matrix(D,P,[q(x) for g in gens for x in scaled_dual(g)])
    # consistency check with extra lattices
    nchk=0
    for g in checks:
        t=pari.matrix(1,P,[int(x) for x in gp.servec(g[0],P)])
        c=pari.matinverseimage(pari.mattranspose(Tm),pari.mattranspose(t))
        pred=pari.mattranspose(c)*Wm
        act=[q(x) for x in scaled_dual(g)]
        if any(pred[0,j]!=act[j] for j in range(P)): return "DUAL CHECK FAILED"
        nchk+=1
    piv=[int(i)-1 for i in pari.matindexrank(Tm)[1]]
    Sub=pari.matrix(D,D,[Tm[i,j] for i in range(D) for j in piv])
    Inv=pari.matsolve(Sub,pari.matid(D))
    Tn=Inv*Tm; Wn=Inv*Wm
    C=[[F(Tn[i,j]) for i in range(D)] for j in range(P)]
    CW=[[F(Wn[i,j]) for i in range(D)] for j in range(P)]
    return solve_exact(C,CW,m,P,D,f"D={D},P={P},dualchecks={nchk},t={time.time()-t0:.0f}s")

