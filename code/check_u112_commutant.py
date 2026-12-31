"""The commutant D = End_S(Q^112) for L112.15 and its local invariants (run with Sage).

Computes the integral commutant O = End_S(L) of the two generators by spinning a vector,
checks that it is an order of rank 8 with centre Q(sqrt5), writes D = (a, b)_F with pure
quaternions X, Y (X^2 = a, Y^2 = b, XY = -YX) and prints the Hilbert symbols (a, b) at
the primes of F above 2, 3, 5, 7, 29 and at the two real places.
"""
import sys
from sage.all import ZZ, QQ, matrix, vector, identity_matrix
from pathlib import Path

if not __debug__:
    sys.exit("assertions are needed: run without -O")
P=str(Path(__file__).resolve().parent.parent/'lattices'/'L112.15')+'/'
def rd(f):
    return [list(map(int,l.split())) for l in open(P+f) if l.strip() and not l.startswith('#')]
G=matrix(ZZ,rd('gram.txt')); R=rd('generators.txt'); n=112
g=[matrix(ZZ,R[0:n]),matrix(ZZ,R[n:2*n])]
assert all(h*G*h.transpose()==G for h in g)
# spin
v=vector(QQ,[1]+[0]*(n-1))
basis=[v]; words=[[]]; M=matrix(QQ,[v])
i=0
while len(basis)<n:
    for k in range(2):
        w=basis[i]*g[k]
        M2=M.stack(w)
        if M2.rank()>M.rank():
            M=M2; basis.append(w); words.append(words[i]+[k])
            if len(basis)==n: break
    i+=1
Mv=matrix(QQ,basis); Minv=Mv.inverse()
# coefficients c^k_ij: basis_i * g_k = sum c_ij basis_j
C=[Mv*g[k]*Minv for k in range(2)]
# unknown w in Q^n. X maps basis_i -> w*W_i where W_i = product of g over word
W=[]
for wd in words:
    m=identity_matrix(QQ,n)
    for k in wd: m=m*g[k]
    W.append(m)
# constraint: (w W_i) g_k = sum_j C[k][i,j] w W_j for all i,k  -> w*(W_i g_k - sum_j C W_j)=0
rows=[]
for k in range(2):
    for i in range(n):
        A=W[i]*g[k]-sum(C[k][i,j]*W[j] for j in range(n) if C[k][i,j]!=0)
        rows.append(A)
big=matrix(QQ,n,0).augment(rows[0]) if False else None
from sage.all import block_matrix
Big=rows[0]
for A in rows[1:]: Big=Big.augment(A)
K=Big.left_kernel().basis_matrix()
print('dim',K.nrows())
Xs=[]
for w in K.rows():
    Mw=matrix(QQ,[w*Wi for Wi in W])
    X=Minv*Mw
    assert all(X*h==h*X for h in g)
    Xs.append(X)
Bm=matrix(QQ,[X.list() for X in Xs])
den=Bm.denominator(); Bz=(den*Bm).change_ring(ZZ).saturation()
O=[matrix(ZZ,n,n,list(r)) for r in Bz.rows()]
# closed under mult?
Bq=Bz.change_ring(QQ)
for a in O:
    for b in O:
        c=vector(QQ,(a*b).list()); sol=Bq.solve_left(c); assert sol.denominator()==1
T=matrix(QQ,8,8,lambda i,j:(O[i]*O[j]).trace())
print('trace/28 integral:', (T/28).denominator(), 'det(T/28)=',(T/28).det().factor())
from sage.all import sqrt, QuadraticField
I=identity_matrix(QQ,n)
Bq=matrix(QQ,[X.list() for X in O])
def coords(X): return Bq.solve_left(vector(QQ,X.list()))
# find sigma in O-span: central elements = span of I and sqrt5
Oq=[X.change_ring(QQ) for X in O]
# centre: X commuting with all O
M=matrix(QQ,[[ (A*B-B*A).list()[k] for A in Oq] for B in Oq for k in range(0,n*n,97)])
cen=M.right_kernel().basis()
print('centre dim',len(cen))
Z=[sum(c*A for c,A in zip(v,Oq)) for v in cen]
# sigma: element of centre not scalar, normalise so sigma^2 = 5
for z in Z:
    if z!=z[0,0]*I: break
# z = u I + w s with s^2=5
# find s: z - (tr z/n) I is multiple of s
s0=z-(z.trace()/n)*I; c=(s0*s0)[0,0]; s=s0*sqrt(QQ(5)/c) if (QQ(5)/c).is_square() else None
assert s is not None and s*s==5*I
F=QuadraticField(5,'r'); r=F.gen()
def tof(X):  # X in span{I,s}
    a=X[0,0]; # solve X = a0 I + a1 s
    a1=(X*s).trace()/(5*n); a0=X.trace()/n
    assert X==a0*I+a1*s
    return a0+a1*r
# pure quaternions: tr(X)=tr(sX)=0
L=matrix(QQ,[[A.trace(),(s*A).trace()] for A in Oq])
K0=L.left_kernel().basis()
pure=[sum(c*A for c,A in zip(v,Oq)) for v in K0]
print('pure dim over Q',len(pure))
X=pure[0]; a=tof(X*X)
# Y in pure with XY=-YX
Mx=matrix(QQ,[ (X*Pq+Pq*X).list()[::53] for Pq in pure])
Ys=Mx.left_kernel().basis()
Y=sum(c*Pq for c,Pq in zip(Ys[0],pure)); assert X*Y==-Y*X
b=tof(Y*Y)
print('a=',a,'b=',b)
for p in [2,3,5,7,29]:
    for Pp in F.primes_above(p):
        print(p,Pp.gens_reduced(),F.hilbert_symbol(a,b,Pp))
for e in F.real_embeddings():
    print('inf',e(a),e(b),F.hilbert_symbol(a,b,e))
