import cypari2, numpy as np, sys, time
from fractions import Fraction
from scipy.optimize import linprog
pari=cypari2.Pari(); pari.allocatemem(8*10**9)
pari('read("tlp.gp")')
def F(x): return Fraction(int(pari.numerator(x)), int(pari.denominator(x)))
E8='[2,-1,0,0,0,0,0,0;-1,2,-1,0,0,0,0,0;0,-1,2,-1,0,0,0,-1;0,0,-1,2,-1,0,0,0;0,0,0,-1,2,-1,0,0;0,0,0,0,-1,2,-1,0;0,0,0,0,0,-1,2,0;0,0,-1,0,0,0,0,2]'
SMALL={11:'[2,1;1,6]', 13:None, 37:'[2,1,1,1;1,2,1,-1;1,1,6,3;1,-1,3,6]'}
def find4(p):
    import itertools
    for a in itertools.combinations_with_replacement(range(2,4*p,2),4):
        if a[0]*a[1]*a[2]*a[3]>4*p: continue
        r=[range(-(x//2),x//2+1) for x in a]
        for b in itertools.product(r[0],r[0],r[0],r[1],r[1],r[2]):
            G=[[a[0],b[0],b[1],b[2]],[b[0],a[1],b[3],b[4]],[b[1],b[3],a[2],b[5]],[b[2],b[4],b[5],a[3]]]
            M=pari.matrix(4,4,[x for row in G for x in row])
            if pari.matdet(M)==p and pari.qfeval(M,pari.matid(4)) and all(pari.matdet(pari.matrix(k,k,[G[i][j] for i in range(k) for j in range(k)]))>0 for k in range(1,5)):
                return 'Mat('+str(M)+')' if False else str(M).replace('Mat(','').replace(')','') if False else str(M).replace('Mat(','').rstrip(')') if str(M).startswith('Mat(') else str(M)
SMALL[13]=None
def calib_series(p,n,s,P):
    """return (th, thd, s_cal) series strings for a real lattice of dim n, s_cal = s mod 2"""
    pari(f'Pq={P}; E=E4s(Pq); Ep=subsx(E,{p},Pq)')
    sm = SMALL[p]
    if sm is None:
        sm = find4(p); SMALL[p]=sm
    pari(f'Qs={sm}; Qd={p}*Qs^-1; tq=blockser(Qs,Pq); tqd=blockser(Qd,Pq); dq=matsize(Qs)[1]; sq=valuation(matdet(Qs),{p})')
    dq=int(pari('dq')); sq=int(pari('sq'))
    # choose j copies of Q (j minimal >=0) with j*sq ≡ s mod 2 and n - j*dq ≡ 0 mod 8
    for j in range(0,40):
        if (j*sq - s)%2==0 and n-j*dq>=0 and (n-j*dq)%8==0:
            e=(n-j*dq)//8
            pari(f'th=E^{e}*tq^{j}; thd=Ep^{e}*tqd^{j}')
            return j*sq
    raise ValueError("no calibrator")

def run(p,n,s,mn=10,P=None):
    k=n//2; m=mn//2
    t0=time.time()
    d=pari(f'dat=lpdata({p},{k},{s},{P})')
    if d==0: return "space-zero (no such lattice)"
    D=int(pari('matsize(dat[1])[2]'))
    if int(pari('matrank(dat[1])'))<D: return f"P too small (D={D})"
    scal=calib_series(p,n,s,P)
    r=pari(f'calib2(dat,th,thd,{P})')
    vals=set(str(x) for x in r if str(x)!="z")
    if len(vals)!=1 or "BAD" in vals: return "calibration FAILED (the image under mfatkininit does not match the actual lattices)"
    lam=F(r[0])*(Fraction(p)**((s-scal)//2) if s>=scal else Fraction(1,p**((scal-s)//2)))
    pari('dat=echel(dat)')
    C=[[F(pari(f'dat[1][{j+1},{i+1}]')) for i in range(D)] for j in range(P)]
    CW=[[lam*F(pari(f'dat[2][{j+1},{i+1}]')) for i in range(D)] for j in range(P)]
    E=[C[j] for j in range(m)]+[CW[0]]; e=[Fraction(1)]+[Fraction(0)]*(m-1)+[Fraction(1)]
    H=[C[j] for j in range(m,P)]+[CW[j] for j in range(1,P)]
    def sc(r):
        mx=max(abs(x) for x in r) or Fraction(1); return mx
    Hm=[sc(r) for r in H]; Em=[max(sc(r),abs(v)) or 1 for r,v in zip(E,e)]
    Hs=np.array([[float(x/mx) for x in r] for r,mx in zip(H,Hm)])
    Es=np.array([[float(x/mx) for x in r] for r,mx in zip(E,Em)]); es=np.array([float(v/mx) for v,mx in zip(e,Em)])
    ne,nh=len(E),len(H)
    A_eq=np.zeros((D+1,ne+nh)); A_eq[:D,:ne]=Es.T; A_eq[:D,ne:]=Hs.T; A_eq[D,:ne]=es
    b_eq=np.zeros(D+1); b_eq[D]=1
    res=linprog(np.zeros(ne+nh),A_eq=A_eq,b_eq=b_eq,bounds=[(None,None)]*ne+[(0,None)]*nh,method='highs')
    info=f"D={D},P={P},lam={lam},t={time.time()-t0:.0f}s"
    if res.status!=0:
        r2=linprog(np.zeros(D),A_ub=-Hs,b_ub=np.zeros(nh),A_eq=Es,b_eq=es,bounds=[(None,None)]*D,method='highs')
        return ("feasible(float) " if r2.status==0 else f"undecided({res.status},{r2.status}) ")+info
    y=res.x[ne:]; S=[i for i in range(nh) if y[i]>1e-12]
    rows=[[E[i][c] for i in range(ne)]+[H[j][c] for j in S] for c in range(D)]
    rows.append(list(e)+[Fraction(0)]*len(S))
    rhs=[Fraction(0)]*D+[Fraction(1)]
    nv=ne+len(S)
    q=lambda x: pari(f"{x.numerator}/{x.denominator}")
    M=pari.matrix(len(rows),nv,[q(x) for r in rows for x in r]); b=pari.matrix(len(rows),1,[q(x) for x in rhs])
    sol=pari.matinverseimage(M,b)
    if len(sol)==0: return "cert-fail "+info
    ys=[F(sol[ne+i,0]) for i in range(len(S))]
    if all(v>=0 for v in ys): return f"INFEASIBLE (exact Farkas, support {len(S)}) "+info
    return f"cert-neg kernel={len(pari.matker(M))} "+info

if __name__=="__main__":
    p,n,s=map(int,sys.argv[1:4]); P=int(sys.argv[4]); mn=int(sys.argv[5]) if len(sys.argv)>5 else 10
    print(f"{p} n={n} s={s} mn={mn}:", run(p,n,s,mn,P), flush=True)
