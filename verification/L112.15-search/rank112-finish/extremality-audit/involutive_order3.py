"""Simultaneous projections for the fixed L112.15 29-neighbor."""
from collections import deque
from pathlib import Path
import sys

from sage.all import ZZ, identity_matrix, load, save

from check_inputs import load_matrix
from order3_pairs import conjugate, inverse, product, subgroup_key

def main():
    folder = Path(sys.argv[1])/'lattices/L112.15'
    matrices = load_matrix(folder/'generators.txt')
    A,B = matrices[:112],matrices[112:]
    one = identity_matrix(ZZ,112)
    generators = {1:(4,16,5,13), 2:(18,11,11,10)}
    generators.update({-i:inverse(g) for i,g in list(generators.items())})
    large = {1:A,2:B,-1:A.inverse().change_ring(ZZ),-2:B.inverse().change_ring(ZZ)}
    a,c = generators[1], (1,0,0,1)
    for letter in (1,-2,1,2):
        c = product(c,generators[letter])
    a7 = (1,0,0,1)
    for _ in range(7):
        a7 = product(a7,a)
    base = subgroup_key(generators[2])
    words = {base:()}
    queue = deque([base])
    while queue:
        g = queue.popleft()
        for i,k in generators.items():
            nxt = subgroup_key(conjugate(g,k))
            if nxt not in words:
                words[nxt] = (i,) + words[g]
                queue.append(nxt)
    assert len(words)==406
    compatible = [g for g in words if subgroup_key(conjugate(g,a7)) == g]
    assert len(compatible)==14
    covered = set()
    for g in compatible:
        for _ in range(29):
            assert g not in covered
            covered.add(g)
            g = subgroup_key(conjugate(g,c))
    assert covered == set(words)
    print('14 compatible order-three subgroups, one in each C29 orbit',flush=True)
    unseen = set(compatible)
    reps = []
    while unseen:
        g = min(unseen,key=lambda d:(len(words[d]),d))
        orbit = {g}
        z = subgroup_key(conjugate(g,a))
        while z not in orbit:
            orbit.add(z)
            z = subgroup_key(conjugate(z,a))
        assert len(orbit)==7 and orbit<=unseen
        reps.append(g)
        unseen -= orbit
    print('Two representatives under the split torus',flush=True)
    N,NG,signs,H=load('involutive-neighbors/neighbor-0.sobj')
    _,J,_=load('quaternion-split.sobj')
    JN=(N*J*N.inverse()).change_ring(ZZ)
    JH=H*J*H.inverse()
    projections=[]
    for g in reps:
        U=one
        for i in words[g]:
            U *= large[i]
        K=U*B*U.inverse().change_ring(ZZ)
        assert K**3==one
        T=one+K+K**2
        TN=(N*T*N.inverse()).change_ring(ZZ)
        TH=(H*T*H.inverse()).change_ring(ZZ)
        assert TN*JN==JN*TN and TN*NG==NG*TN.transpose()
        assert (TH*JH).denominator()==1
        ranks=[(TN*(one+s*JN)).rank() for s in (1,-1)]
        moving=[((3*one-TN)*(one+s*JN)).rank() for s in (1,-1)]
        assert ranks==[16,16] and moving==[40,40]
        print(f'{words[g]}: joint ranks {ranks+moving}; T preserves both H and N',flush=True)
        blocks = []
        for i, (F,W) in enumerate(signs):
            Ts = W.solve_left(W*TN).change_ring(ZZ)
            assert Ts**2 == 3*Ts and Ts*F == F*Ts.transpose()
            data = []
            for mode, P3 in [('fixed',Ts),('moving',3*identity_matrix(ZZ,56)-Ts)]:
                D = P3.hermite_form(include_zero_rows=False)
                gram = (D*F*D.transpose()/3).change_ring(ZZ)
                U = gram.LLL_gram().transpose()
                assert abs(U.det())==1
                D = U*D
                gram = U*gram*U.transpose()
                print(f'  sign {i} {mode}: rank {gram.nrows()}, '
                      f'det {gram.det().factor()}, min diagonal {min(gram.diagonal())}',flush=True)
                data.append((gram,D))
            blocks.append(data)
        projections.append((TN,TH,blocks))
    save(projections,'involutive-neighbors/order3.sobj')

if __name__=='__main__':
    main()
