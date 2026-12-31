import sys, itertools, math, ppl
from math import lcm
import span
from span import pari
from fractions import Fraction
from uniq import system
from ext import extremal_theta
p,n,s,P=map(int,sys.argv[1:5]); mn=10; m=mn//2
D,Tm,Wm,checks,sd=system(p,n,s,P)
F=span.F
A=pari.matrix(D,m+1,[ (Tm[i,j] if j<m else Wm[i,0]) for i in range(D) for j in range(m+1)])
b=pari.matrix(1,m+1,[1]+[0]*(m-1)+[1])
c0=pari.matinverseimage(pari.mattranspose(A),pari.mattranspose(b))
K=pari.matker(pari.mattranspose(A)); r=len(K)
T0=pari.mattranspose(c0)*Tm; W0=pari.mattranspose(c0)*Wm
TK=pari.mattranspose(K)*Tm; WK=pari.mattranspose(K)*Wm
cols=[int(i)-1 for i in pari.matindexrank(TK)[1]]
Sub=pari.matrix(r,r,[TK[i,j] for i in range(r) for j in cols]); Inv=pari.matsolve(Sub,pari.matid(r))
TK=Inv*TK; WK=Inv*WK
th0=[F(T0[0,j]) for j in range(P)]; du0=[F(W0[0,j]) for j in range(P)]
thK=[[F(TK[i,j]) for j in range(P)] for i in range(r)]; duK=[[F(WK[i,j]) for j in range(P)] for i in range(r)]
# variables a_i = theta coefficient at cols[i]  (=> y_i = a_i - th0[col])
V=[ppl.Variable(i) for i in range(r)]
def lin(const,coef):  # const + sum coef_i*(a_i - th0[cols[i]])
    c=const-sum(coef[i]*th0[cols[i]] for i in range(r))
    L=lcm(c.denominator,*[x.denominator for x in coef])
    ex=ppl.Linear_Expression(int(c*L))
    for i in range(r):
        if coef[i]: ex+=int(coef[i]*L)*V[i]
    return ex
cs=ppl.Constraint_System()
for j in range(m,P): cs.insert(lin(th0[j],[thK[i][j] for i in range(r)])>=0)
for j in range(1,P): cs.insert(lin(du0[j],[duK[i][j] for i in range(r)])>=0)
value=[]
print("coords: theta coefficient at norm", [2*c for c in cols])
for i in range(r):
    for mode in ('minimization','maximization'):
        mip=ppl.MIP_Problem(r); mip.add_constraints(cs)
        mip.set_objective_function(ppl.Linear_Expression(V[i]))
        mip.set_optimization_mode(mode)
        st=mip.solve()
        if st['status']=='optimized':
            pt=mip.optimizing_point(); val=Fraction(int(pt.coefficient(V[i])),int(pt.divisor()))
            print(i,mode,val,float(val)); value.append(val)
        else: print(i,mode,st['status']); value.append(None)
unique=None not in value and all(value[2*i]==value[2*i+1] for i in range(r))
print("feasible region is one point:", unique)
if not unique: sys.exit(1)
pt=value[::2]
th=[th0[j]+sum((pt[i]-th0[cols[i]])*thK[i][j] for i in range(r)) for j in range(P)]
du=[du0[j]+sum((pt[i]-th0[cols[i]])*duK[i][j] for i in range(r)) for j in range(P)]
aL,_=extremal_theta(112,P)
print("theta:",[str(x) for x in th[:25]])
print("dual :",[str(x) for x in du[:12]])
print("integral even nonneg:", all(x.denominator==1 and x>=0 and (j==0 or x%2==0) for v in (th,du) for j,x in enumerate(v)))
print("congruence mod 2p fails at:", [2*j for j in range(m,P) if (aL[j]-th[j])%(2*p)!=0][:10])
bad=[(j,str(x)) for j,x in enumerate(th) if not (x.denominator==1 and x>=0 and (j==0 or x%2==0))]
badd=[(j,str(x)) for j,x in enumerate(du) if not (x.denominator==1 and x>=0 and (j==0 or x%2==0))]
print("bad theta", bad[:5], "bad dual", badd[:5])
fail=[j for j in range(1,P) if (aL[j]-th[j])%(2*p)!=0]
print(f"all checks for the coefficients m=1..{P-1}:", not (bad or badd or fail))
sys.exit(1 if bad or badd or fail else 0)
