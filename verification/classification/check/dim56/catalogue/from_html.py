"""Read the Gram matrices and generators of L_56,2(M), L_56,2(M~) and dim56min6 from the pages of the catalogue of
lattices of Nebe and Sloane, scale them to determinant 1 and write L_56b.json, L_56c.json and dim56min6.json.

The pages are L_56b.html, L_56c.html and dim56min6.html of http://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/ .
Usage: python3 from_html.py <directory of the saved pages>"""
import json, os, re, sys
import cypari2

if not __debug__:
    sys.exit("assertions are needed: run without -O")
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def txt(p):
    return re.sub(r'<[^>]*>','',open(p).read())
def gram_lower(p):
    t=txt(p); s=t.split('\nGRAM\n',1)[1].split('DIVISORS')[0].split()
    n=int(s[0]); vals=list(map(int,s[2:2+n*(n+1)//2]))
    G=[[0]*n for _ in range(n)]; k=0
    for i in range(n):
        for j in range(i+1):
            G[i][j]=G[j][i]=vals[k]; k+=1
    return G
def gens(p):
    t=txt(p); s=t.split('\nSUBGROUP_GENERATORS\n',1)[1].split('PROPERTIES')[0].split()
    m=int(s[0]); n=int(s[1]); nums=list(map(int,s[1:]))
    out=[];i=0
    while len(out)<m:
        r,c=nums[i],nums[i+1]; i+=2
        out.append([nums[i+k*c:i+(k+1)*c] for k in range(r)]); i+=r*c
    return out
def magma(p):
    t=txt(p); s=t.split('! [',1)[1].split(']')[0]
    vals=list(map(int,s.replace('\n',' ').split(',')))
    n=56; return [vals[i*n:(i+1)*n] for i in range(n)]

def normalize(G):
    M=pari.matrix(56,56,[x for r in G for x in r]); det=pari.matdet(M)
    c=pari(f"sqrtnint({det},56)"); Mc=M/c
    assert pari.matdet(Mc)==1 and pari.denominator(Mc)==1 and all(int(Mc[i,i])%2==0 for i in range(56))
    return [[int(Mc[i,j]) for j in range(56)] for i in range(56)]
def check(G,gs):
    M=pari.matrix(56,56,[x for r in G for x in r])
    for X in gs:
        A=pari.matrix(56,56,[x for r in X for x in r]); assert A*M*pari.mattranspose(A)==M
if __name__=="__main__":
    h=sys.argv[1].rstrip('/')+'/'; here=os.path.dirname(os.path.abspath(__file__))
    out={'L_56b':[normalize(gram_lower(h+'L_56b.html')),gens(h+'L_56b.html')],
         'L_56c':[normalize(gram_lower(h+'L_56c.html')),gens(h+'L_56c.html')],
         'dim56min6':[normalize(magma(h+'dim56min6.html')),[]]}
    for k,(G,gs) in out.items():
        check(G,gs); json.dump([G,gs],open(os.path.join(here,k+'.json'),'w')); print(k,len(gs),"generators")
