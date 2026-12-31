import itertools, cypari2
from ext import extremal_theta
pari=cypari2.Pari()
aL,_=extremal_theta(112,40)
D=37; seen={}
for a in itertools.combinations_with_replacement(range(2,40,2),4):
    if a[0]*a[1]*a[2]*a[3]>4*D: continue
    r=[range(-(x//2),x//2+1) for x in a]
    for b01,b02,b03 in itertools.product(r[0],r[0],r[0]):
      for b12,b13 in itertools.product(r[1],r[1]):
        for b23 in r[2]:
          G=[[a[0],b01,b02,b03],[b01,a[1],b12,b13],[b02,b12,a[2],b23],[b03,b13,b23,a[3]]]
          M=pari.matrix(4,4,[x for row in G for x in row])
          if pari.matdet(M)!=D or not pari.qfeval(pari.matid(4),M) : continue
          if not all(pari.matdet(pari.matrix(k,k,[G[i][j] for i in range(k) for j in range(k)]))>0 for k in range(1,5)): continue
          Fm=pari.matadjoint(M)  # =37*G^-1
          mn=int(pari.qfminim(Fm)[1])
          if mn<10: continue
          v=pari.qfrep(Fm,40,1)  # counts of norm/2 =1..40
          key=tuple(int(x) for x in v)
          seen[key]=G
for key,G in seen.items():
    print(G)
    print([ (m, 2*key[m-1], aL[m], (aL[m]-2*key[m-1])%74) for m in range(5,20)])
good=[G for key,G in seen.items() if all((aL[m]-2*key[m-1])%74==0 for m in range(1,40))]
print("forms with theta_F = theta_L mod 74 for the coefficients m=1..39:", good)
raise SystemExit(0 if good else 1)
