import span
from fractions import Fraction
from span import pari, gp, F
def system(p,n,s,P,maxsmall=24):
    k=n//2; chi = 1 if s%2==0 else (-1)**k*p
    D=int(pari(f'mfdim([{p},{k},{chi}],4)'))
    gens,checks=span.spanning_fast(p,n,s,P,D,maxsmall)
    q=lambda x: pari(f"{x.numerator}/{x.denominator}")
    def sd(g):
        e=(s-g[2])//2
        return [Fraction(p)**e*int(x) if e>=0 else Fraction(int(x),p**(-e)) for x in gp.servec(g[1],P)]
    Tm=pari.matrix(D,P,[int(x) for g in gens for x in gp.servec(g[0],P)])
    Wm=pari.matrix(D,P,[q(x) for g in gens for x in sd(g)])
    return D,Tm,Wm,checks,sd
if __name__=='__main__':
    import sys
    p,n,s,P=map(int,sys.argv[1:5])
    D,Tm,Wm,checks,sd=system(p,n,s,P)
    # unknown coefficient vector c (1xD): theta=c*Tm, dual=c*Wm. Equations: theta_0=1, theta_1..4=0, dual_0=1
    A=pari.matrix(D,6,[ (Tm[i,j] if j<5 else Wm[i,0]) for i in range(D) for j in range(6)])
    b=pari.matrix(1,6,[1,0,0,0,0,1])
    c=pari.matsolve(pari.mattranspose(A),pari.mattranspose(b))
    th=pari.mattranspose(c)*Tm; du=pari.mattranspose(c)*Wm
    print("theta_F:", [str(th[0,j]) for j in range(P)])
    print("theta_dual:", [str(du[0,j]) for j in range(P)])
    from ext import extremal_theta
    aL,_=extremal_theta(112,P)
    fr=lambda x: Fraction(int(pari.numerator(x)),int(pari.denominator(x)))
    ok=all(x.denominator==1 and x>=0 and (j==0 or x%2==0) for v in (th,du) for j,x in enumerate(fr(v[0,j]) for j in range(P)))
    ok=ok and all((aL[j]-fr(th[0,j]))%(2*p)==0 for j in range(1,P))
    print(f"coefficients m=1..{P-1}: non-negative even integers and theta_F = theta_L mod {2*p}:", ok)
    sys.exit(0 if ok else 1)
