import cypari2
pari=cypari2.Pari()
pari.allocatemem(2*10**9)
P=30
def extremal_theta(n, P=P):
    k=n//2; m=n//24  # zero coefficients q^1..q^m (q^{norm/2})
    E4=pari(f"Ser(1+240*sum(n=1,{P},sigma(n,3)*x^n)+O(x^{P+1}))")
    Dl=pari(f"Ser(x*prod(n=1,{P},(1-x^n)^24)+O(x^{P+1}))")
    basis=[E4**((k-12*j)//4) for j in range(k//12+1) if (k-12*j)%4==0]
    # use E4^a E6^b Delta^j general
    E6=pari(f"Ser(1-504*sum(n=1,{P},sigma(n,5)*x^n)+O(x^{P+1}))")
    B=[]
    for j in range(k//12+1):
        r=k-12*j
        for b in (0,1):
            if (r-6*b)>=0 and (r-6*b)%4==0:
                B.append(E4**((r-6*b)//4)*E6**b*Dl**j); break
    nb=len(B)
    M=pari.matrix(nb,nb,[pari.polcoef(B[c],r) for r in range(nb) for c in range(nb)])
    rhs=pari.matrix(nb,1,[1]+[0]*(nb-1))
    sol=pari.matsolve(M,rhs)
    f=sum(sol[i,0]*B[i] for i in range(nb))
    return [int(pari.polcoef(f,i)) for i in range(P)], nb
if __name__=="__main__":
    c,nb=extremal_theta(112)
    print(nb, c[:9])
