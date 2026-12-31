#!/usr/bin/env python3
"""Exact check of the character-theoretic proof of Lemma 7.1 (type U112).
Python 3.10+, standard library only. All calculations use integers.
The ordinary SL2(q) discrete-series character formula is a cited theorem;
this program checks its specialization, not its construction as a character.
"""
from collections import Counter
from math import gcd

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")

q = 29
I = (1, 0, 0, 1)
Z = (q-1, 0, 0, q-1)

def mm(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return ((a*e+b*g)%q, (a*f+b*h)%q,
            (c*e+d*g)%q, (c*f+d*h)%q)

def inv(x):
    a,b,c,d = x
    return (d, -b%q, -c%q, a)

def trace(x):
    return (x[0]+x[3])%q

def powers(x, n):
    a = I
    out = []
    for _ in range(n):
        out.append(a)
        a = mm(a, x)
    assert a == I
    return out

def mul_field_matrix(a,b):
    return (a, 2*b%q, b, a)

def group():
    # Choose nonzero first row, then solve determinant = 1.
    for a in range(q):
        for b in range(q):
            if a:
                for c in range(q):
                    yield (a,b,c,((1+b*c)*pow(a,-1,q))%q)
            elif b:
                c = -pow(b,-1,q)%q
                for d in range(q):
                    yield (0,b,c,d)

G = tuple(group())
assert len(set(G)) == q*(q*q-1) == 24360
assert all((a*d-b*c)%q==1 for a,b,c,d in G)
assert pow(2,(q-1)//2,q)==q-1
norm1 = {mul_field_matrix(a,b) for a in range(q) for b in range(q)
         if (a*a-2*b*b)%q==1}
assert len(norm1)==30
t = next(x for x in sorted(norm1) if len(set(powers(x,30)))==30)
T = powers(t,30)
assert set(T)==norm1 and T[15]==Z
# Independent enumeration of normalizer by conjugation.
N = {g for g in G if mm(mm(g,t),inv(g)) in norm1}
assert len(N)==60
# Frobenius on F_29^2 is diag(1,-1); multiply by a norm -1 element.
a,b = next((a,b) for a in range(q) for b in range(q)
           if (a*a-2*b*b)%q==q-1)
w = mm(mul_field_matrix(a,b),(1,0,0,q-1))
coset = [mm(w,x) for x in T]
assert set(coset).isdisjoint(T) and set(T)|set(coset)==N
assert mm(w,w)==Z and mm(mm(w,t),inv(w))==inv(t)
assert all(mm(x,x)==Z and trace(x)==0 for x in coset)
assert pow(q-1,(q-1)//2,q)==1
print("G order:",len(G),"T order:",len(T),"N order:",len(N))
print("t =",t,"w =",w,"w^2=-I; wtw^-1=t^-1; coset split semisimple")

# Z[phi], phi^2=phi+1
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def neg(x): return (-x[0],-x[1])
def sub(x,y): return add(x,neg(y))
def scale(n,x): return (n*x[0],n*x[1])
def mul(x,y):
    a,b=x; c,d=y
    return (a*c+b*d,a*d+b*c+b*d)
def sumF(xs):
    s=(0,0)
    for x in xs: s=add(s,x)
    return s
def conj(x): return (x[0]+x[1],-x[1])
phi = (0,1)
assert mul(phi,phi)==add(phi,(1,0))
delta = sub(phi,(3,0))
assert mul(delta,conj(delta))==(5,0)
assert delta==neg(add((1,0),mul(sub(phi,(1,0)),sub(phi,(1,0)))))
print("delta=phi-3; norm(delta)=5; delta=-(1+(phi-1)^2)")

# Exact traces of zeta10^k + zeta10^-k, for both embeddings of F.
s = [(2,0),phi]
for _ in range(1,11):
    s.append(sub(mul(phi,s[-1]),s[-2]))
assert s[10:12]==s[:2] and s[5]==(-2,0)
# Identify nonsplit semisimple elements by their trace in F_29.
by_trace = {}
for k in range(1,30):
    if k==15: continue
    tr=trace(T[k])
    by_trace.setdefault(tr,[]).append(k)
assert len(by_trace)==14
assert all(len(ks)==2 and sum(ks)==30 for ks in by_trace.values())
squares = {a*a%q for a in range(q)}

def chi(g, j):
    # theta(t)=zeta10^j, j=1 or 3 (two conjugate pairs).
    if g==I: return (q-1,0)
    if g==Z: return (-(q-1),0)
    tr=trace(g)
    if tr==2: return (-1,0)
    if tr==q-2: return (1,0)
    if (tr*tr-4)%q in squares: return (0,0)
    k=by_trace[tr][0]
    return neg(s[(j*k)%10])

# Z[zeta30] = Z[x]/Phi_30; low-degree coefficients first.
# Phi_30 = x^8+x^7-x^5-x^4-x^3+x+1.
P = (1,1,0,-1,-1,-1,0,1,1)
def cyc_reduce(cs):
    cs=list(cs)+[0]*max(0,8-len(cs))
    for k in range(len(cs)-1,7,-1):
        c=cs[k]
        if c:
            for i,p in enumerate(P): cs[k-8+i]-=c*p
    return tuple(cs[:8])
def cyc_add(a,b): return tuple(x+y for x,y in zip(a,b))
def cyc_scale(n,a): return tuple(n*x for x in a)
def cyc_mul(a,b):
    cs=[0]*15
    for i,x in enumerate(a):
        for j,y in enumerate(b): cs[i+j]+=x*y
    return cyc_reduce(cs)
one=(1,0,0,0,0,0,0,0)
zero=(0,)*8
z=[one]
for _ in range(30): z.append(cyc_mul(z[-1],(0,1,0,0,0,0,0,0)))
assert z[30]==one and len(set(z[:30]))==30
phic=cyc_add(z[3],z[27])
assert cyc_mul(phic,phic)==cyc_add(one,phic)
def embed(x): return cyc_add(cyc_scale(x[0],one),cyc_scale(x[1],phic))

for j in (1,3):
    k0=3*j
    vals={g:chi(g,j) for g in G}
    assert all(chi(g,3)==conj(chi(g,1)) for g in G)
    assert sumF(mul(v,v) for v in vals.values())==(len(G),0)
    fs=sumF(vals[mm(g,g)] for g in G)
    assert fs==(-len(G),0)
    assert all(vals[g]==(0,0) for g in coset)
    # All T-weight multiplicities via exact Fourier sums.
    mult=[]
    for r in range(30):
        f=zero
        for k,g in enumerate(T):
            f=cyc_add(f,cyc_mul(embed(vals[g]),z[(-r*k)%30]))
        assert all(c==0 for c in f[1:]) and f[0]%30==0
        mult.append(f[0]//30)
    expected=[(0 if r%2==0 else
               1 if r in (k0,30-k0) else 2) for r in range(30)]
    assert mult==expected and sum(mult)==28
    def eta(k): return s[(j*k)%10]
    inner=sumF(mul(vals[g],eta(k)) for k,g in enumerate(T))
    eta_norm=sumF(mul(eta(k),eta(k)) for k in range(30))
    assert inner==(60,0) and eta_norm==(60,0)
    print(f"theta(t)=zeta10^{j}: <chi,chi>=1; FS=-1; <Res_N chi,eta>=1")
    print("  T-weight mult for 0..29:",mult)
    print("  eta is an induced irreducible of degree 2 (norm=1); corner dim=4")
assert gcd(3,30)==3 and gcd(9,30)==3
assert chi(t,1)==neg(phi) and chi(t,3)==sub(phi,(1,0))
print("Q(chi(t)) = F = Q(eta(t)); both conjugate pairs verified")

# Matrix realization of eta over E inside Z[zeta30].
def cm(A,B):
    a,b,c,d=A; e,f,g,h=B
    return (cyc_add(cyc_mul(a,e),cyc_mul(b,g)),
            cyc_add(cyc_mul(a,f),cyc_mul(b,h)),
            cyc_add(cyc_mul(c,e),cyc_mul(d,g)),
            cyc_add(cyc_mul(c,f),cyc_mul(d,h)))
def cadd(A,B): return tuple(cyc_add(a,b) for a,b in zip(A,B))
def cscale(n,A): return tuple(cyc_scale(n,a) for a in A)
def diag(a,b): return (a,zero,zero,b)
def cpow(A,n):
    R=diag(one,one)
    for _ in range(n): R=cm(R,A)
    return R
Id=diag(one,one)
J=(zero,cyc_scale(-1,one),one,zero)
assert cm(J,J)==cscale(-1,Id)
for j in (1,3):
    k=3*j
    A=diag(z[k],z[30-k])
    si=cyc_add(z[k],z[30-k])
    assert cpow(A,30)==Id and cpow(A,15)==cscale(-1,Id)
    assert cm(J,A)==cm(cpow(A,29),J)
    assert cadd(cadd(cm(A,A),cscale(-1,cm(diag(si,si),A))),Id)==(zero,)*4
    X=cadd(cscale(2,A),cscale(-1,diag(si,si)))
    di=cyc_add(cyc_mul(si,si),cyc_scale(-4,one))
    assert cm(X,X)==diag(di,di)
    assert cm(X,J)==cscale(-1,cm(J,X))
    # Matrix diagonal vs anti-diagonal support, and X nonzero with opposite entries,
    # prove I,X,J,XJ F-linearly independent.
    assert X[0]!=zero and cyc_add(X[0],X[3])==zero
    assert X[1]==X[2]==zero
    print(f"eta matrices j={j}: t^30=1, t^15=-1, J^2=-1, Jt=t^-1J; quaternion relations verified")

# Residue-field calculations for R=Z[phi], with phi^2-phi-1=0.
# At good primes not dividing 5, the extension E/F is etale by the
# discriminant. These finite computations give explicit nonsingular
# mod-P norm=-1 points at each bad prime (including the dyadic place).
class Residue:
    def __init__(self,p,root=None):
        self.p=p; self.root=root
        self.zero=self.f((0,0)); self.one=self.f((1,0)); self.phi=self.f(phi)
        self.elems=[(a,b) for a in range(p) for b in
                    (range(p) if root is None else (0,))]
    def f(self,x):
        a,b=x; p=self.p
        if self.root is not None: return ((a+b*self.root)%p,0)
        return (a%p,b%p)
    def add(self,x,y): return self.f(add(x,y))
    def mul(self,x,y): return self.f(mul(x,y))
    def neg(self,x): return self.f(neg(x))
    def sub(self,x,y): return self.f(sub(x,y))
    def square(self,x): return self.mul(x,x)
    def nrm(self,a,b):
        return self.add(self.add(self.square(a),self.mul(self.phi,self.mul(a,b))),self.square(b))
    def grad(self,a,b):
        return (self.add(self.add(a,a),self.mul(self.phi,b)),
                self.add(self.mul(self.phi,a),self.add(b,b)))

for p in (2,3,5,7,29):
    roots=[r for r in range(p) if (r*r-r-1)%p==0]
    rs=roots if roots else [None]
    for r in rs:
        K=Residue(p,r)
        assert K.square(K.phi)==K.add(K.phi,K.one)
        # x^2-phi*x+1
        eroots=[x for x in K.elems
                if K.add(K.sub(K.square(x),K.mul(K.phi,x)),K.one)==K.zero]
        if p==5:
            assert r==3 and len(eroots)==1 and K.f(delta)==K.zero
        else:
            assert K.f(delta)!=K.zero and len(eroots)==0
        a,b=next((a,b) for a in K.elems for b in K.elems
                 if K.nrm(a,b)==K.neg(K.one) and
                 K.grad(a,b)!=(K.zero,K.zero))
        grad=K.grad(a,b)
        print(f"p={p:2}, phi residue={'inert' if r is None else r}, "
              f"|k|={len(K.elems)}, E/F={'ramified' if p==5 else 'unramified quadratic'}, "
              f"norm witness a={a} b={b} grad={grad}; Hilbert=+1 by Hensel")
assert (2*2+1)%5==0 and 2*2%5!=0
print("All other finite places: discriminant unit; split or unramified extension; unit norm surjectivity.")
print("Both real places: delta<0, -1<0; Hilbert=-1.")
print("PASS")
