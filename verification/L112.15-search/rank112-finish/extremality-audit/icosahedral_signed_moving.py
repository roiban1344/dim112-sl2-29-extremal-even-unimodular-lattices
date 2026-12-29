"""Decompose the fixed L112.15 order-three signed moving spaces using SL2(5)."""
from argparse import ArgumentParser
from collections import deque
from functools import lru_cache
from pathlib import Path

from sage.all import QQ, ZZ, identity_matrix, load, save

from check_inputs import load_matrix
from involutive_order3_fibers import left_coordinates
from order3_pairs import conjugate, inverse, product


I2 = (1,0,0,1)
Z2 = (28,0,0,28)
WORDS = ((2,-1,-2,1,1),(-2,1,1,-2,1))
CHARACTERS = (
    (2,{1:4,2:-4,4:0,6:2,3:-2,10:1,5:-1}),
    (4,{1:4,2:-4,4:0,6:-1,3:1,10:1,5:-1}),
    (6,{1:6,2:-6,4:0,6:0,3:0,10:-1,5:1}),
)


def evaluate(word, gens, identity, compose):
    result = identity
    for letter in word:
        result = compose(result, gens[letter])
    return result


@lru_cache(maxsize=None)
def order(a):
    b=I2
    for n in range(1,61):
        b=product(b,a)
        if b==I2:
            return n
    raise AssertionError(a)


def generate(generators, cap):
    rows=[I2]
    seen={I2}
    for g in rows:
        for a in generators:
            b=product(g,a)
            if b not in seen:
                rows.append(b)
                seen.add(b)
        if len(rows)>cap:
            return None
    return rows


def main(package):
    folder=package/'lattices/L112.15'
    G=load_matrix(folder/'gram.txt')
    S=load_matrix(folder/'sqrt5.txt')
    gen=load_matrix(folder/'generators.txt')
    A,B=gen[:112],gen[112:]
    I=identity_matrix(ZZ,112)
    small={1:(4,16,5,13),2:(18,11,11,10)}
    small.update({-i:inverse(g) for i,g in tuple(small.items())})
    large={1:A,2:B,-1:A.inverse().change_ring(ZZ),-2:B.inverse().change_ring(ZZ)}
    words={I2:()}
    queue=deque([I2])
    while queue:
        g=queue.popleft()
        for i,a in small.items():
            h=product(g,a)
            if h not in words:
                words[h]=words[g]+(i,)
                queue.append(h)
    assert len(words)==24360
    j=evaluate((1,)*7,small,I2,product)
    assert order(j)==4 and product(j,j)==Z2

    def big(x):
        return evaluate(words[x],large,I,lambda a,b:a*b)

    N,NG,_,_=load('involutive-neighbors/neighbor-0.sobj')
    F0,F1,W0,W1,*_=load('involutive-neighbors/glue.sobj')
    _,J,_=load('quaternion-split.sobj')
    d=(A**7).inverse()*J
    source,units=load('involutive-neighbors/archived-neighbor-isometries.sobj')
    assert source==G and d*d==-I
    options=[u for u in units if u*d==-d*u]
    assert len(options)==4
    phi=(I+S)/2
    roots=[(phi+(I-phi)*d)*u for u in options]
    assert phi**2+(I-phi)**2==3*I
    assert all(e*e==-3*I and e*G==-G*e.transpose() and e*J==-J*e and
               e*A==A*e and e*B==B*e for e in roots)
    Ni=N.inverse()
    assert N*G*N.transpose()==NG
    all_results=[]
    for rep,word in enumerate(WORDS):
        s=evaluate(word,small,I2,product)
        r=conjugate(small[2],s)
        D=generate((r,j),12)
        assert len(D)==12 and conjugate(r,j)==inverse(r)
        H=None
        for g in words:
            if order(g)!=5:
                continue
            H=generate((r,j,g),120)
            if H is not None and len(H)==120:
                break
        assert H is not None and len(H)==120
        print('Representative',rep,'icosahedral generator word',words[g],flush=True)
        h={x:big(x) for x in H}
        assert h[I2]==I and h[Z2]==-I and h[j]==A**7
        assert all(h[product(x,y)]==h[x]*h[y] for x in H for y in (r,j,g))
        T=I+h[r]+h[r]**2
        assert N*T*Ni==load('involutive-neighbors/order3.sobj')[rep][0]
        X=h[r]-h[r]**2
        assert X*X==T-3*I and X*G==-G*X.transpose() and X*J==-J*X
        twists=[X*e/3 for e in roots]
        assert all(M*M==I-T/3 and M*G==G*M.transpose() and M*J==J*M for M in twists)
        P=[sum(c[order(x)]*h[x] for x in H)*QQ(d)/120 for d,c in CHARACTERS]
        for Q in P:
            assert Q*Q==Q and Q*G==G*Q.transpose() and Q*S==S*Q and Q*J==J*Q
            assert all(Q*h[x]==h[x]*Q for x in (r,j,g))
        assert sum(P)==I and [Q.rank() for Q in P]==[24,16,72]
        tetra=None
        for x in H:
            if order(x)==4 and product(x,conjugate(x,r)) in (conjugate(x,inverse(r)),
                                                            product(Z2,conjugate(x,inverse(r)))):
                tetra=generate((x,r),24)
                assert len(tetra)==24
                break
        assert tetra is not None and j not in tetra
        cycles={min(x,inverse(x)) for x in tetra if order(x)==3}
        assert len(cycles)==4
        p=sum(I+h[x]+h[x]**2 for x in cycles)/6
        p2=h[j]*p*h[j].inverse()
        assert p*p==p and p2*p2==p2 and p.rank()==p2.rank()==64
        total=p+p2
        assert total*J==J*total and total*T==T*total and total*S==S*total
        assert total*G==G*total.transpose() and total*P[2]==P[2]*total
        result=[]
        for side,(F,W) in enumerate(((F0,W0),(F1,W1))):
            Wpublic=W*N
            coords=left_coordinates(Wpublic)
            small_t=coords(Wpublic*T).change_ring(ZZ)
            K=small_t.left_kernel().basis_matrix()
            to_K=left_coordinates(K)
            Dg=K*F*K.transpose()
            def induced(Q):
                raw=K*Wpublic*Q
                image=coords(raw)
                out=to_K(image)
                assert out*K*Wpublic==raw and out*Dg==Dg*out.transpose()
                return out
            projections=[induced(Q) for Q in P]
            assert [Q.rank() for Q in projections]==[12,4,24]
            R=induced(total)
            second=induced(S)
            E=projections[-1]
            six=E.row_space().basis_matrix()
            small_r=left_coordinates(six)(six*R)
            polynomial=small_r.minpoly()
            print('Signed space',rep,side,'ranks',[Q.rank() for Q in projections],
                  'six-dimensional-type spectral polynomial',polynomial,flush=True)
            options=[]
            for index,twist in enumerate(twists):
                M=induced(twist)
                assert M*M==identity_matrix(ZZ,40) and all(M*Q==Q*M for Q in projections)
                split=[Q*(identity_matrix(ZZ,40)+sgn*M)/2 for Q in projections for sgn in (1,-1)]
                assert [Q.rank() for Q in split]==[6,6,2,2,12,12]
                assert sum(split)==identity_matrix(ZZ,40)
                assert all(Q*Q==Q and Q*Dg==Dg*Q.transpose() for Q in split)
                info=[]
                volume=QQ(1)
                for Q in split:
                    m=Q.denominator()
                    rows=(m*Q).change_ring(ZZ).hermite_form(include_zero_rows=False)
                    gram=rows*Dg*rows.transpose()
                    volume*=gram.det()/QQ(m)**(2*rows.nrows())
                    info.append((rows.nrows(),m,(gram/m).det().factor()))
                print('Twist',index,'six blocks with rank, denominator and scaled determinant',info,flush=True)
                options.append((volume,index,split))
            volume,index,projections=max(options,key=lambda t:(t[0],-t[1]))
            print('Six orthogonal blocks selected for',rep,side,'twist',index,
                  'product determinant',volume.factor(),flush=True)
            result.append((K,Dg,projections,R,second))
        all_results.append(result)
    save(all_results,'involutive-neighbors/icosahedral-signed-moving-six.sobj')


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('package',type=Path)
    main(parser.parse_args().package)
