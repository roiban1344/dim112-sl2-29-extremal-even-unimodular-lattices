"""Construct the simultaneous kernels of pairs of order-three projections."""

from collections import Counter
from pathlib import Path
import sys

from sage.all import ZZ, identity_matrix, matrix, save

from check_inputs import load_matrix


def product(a, b):
    x, y, z, t = a
    j, k, l, m = b
    return tuple(v % 29 for v in (x*j+y*l, x*k+y*m, z*j+t*l, z*k+t*m))


def inverse(a):
    x, y, z, t = a
    return t, (-y)%29, (-z)%29, x


def conjugate(x, a):
    return product(product(a,x),inverse(a))


def subgroup_key(x):
    return min(x, inverse(x))


def pair_representatives():
    # The two images in SL(2,F_29) obtained from the verified marked group by GAP.
    small = {1:(4,16,5,13), 2:(18,11,11,10)}
    small.update({-letter: inverse(g) for letter,g in list(small.items())})
    id2 = (1,0,0,1)
    orbit_start = subgroup_key(small[2])
    group = [id2]
    seen = {id2}
    for g in group:
        for a in small.values():
            h = product(a,g)
            if h not in seen:
                seen.add(h)
                group.append(h)
    assert len(group) == 24360 and product(small[2],small[2]) == inverse(small[2])
    normalizer = [g for g in group if subgroup_key(conjugate(small[2],g)) == orbit_start]
    assert len(normalizer) == 60
    orbit = [(orbit_start, ())]
    words = dict(orbit)
    for g,w in orbit:
        for letter,a in small.items():
            h = subgroup_key(conjugate(g,a))
            if h not in words:
                word = (letter,)+w
                words[h] = word
                orbit.append((h,word))
    assert len(orbit) == 406

    unseen = {g for g,w in orbit} - {orbit_start}
    parts = []
    while unseen:
        g = min(unseen, key=lambda x: (len(words[x]), x))
        word = words[g]
        suborbit = {subgroup_key(conjugate(g,h)) for h in normalizer}
        assert g in suborbit and suborbit <= unseen
        unseen -= suborbit
        signature = sorted(sum(product(small[2],h)[i] for i in (0,3)) % 29
                           for h in (g,inverse(g)))
        parts.append((word,len(suborbit),signature,suborbit))
    assert sum(size for _,size,_,_ in parts) == 405
    return orbit_start, [g for g,w in orbit], group, parts


def main():
    folder = Path(sys.argv[1]) / 'lattices/L112.15'
    out = Path(sys.argv[2])
    out.mkdir(exist_ok=True)
    G = load_matrix(folder / 'gram.txt')
    raw = load_matrix(folder / 'generators.txt')
    A,B = raw[:112],raw[112:]
    I = identity_matrix(ZZ,112)
    T0 = I+B+B**2
    large = {1:A,2:B,-1:A.inverse().change_ring(ZZ),-2:B.inverse().change_ring(ZZ)}
    _,_,_,parts = pair_representatives()
    for i,(word,size,signature,_) in enumerate(parts):
        P = I
        for letter in word:
            P = P*large[letter]
        T1 = P*T0*P.inverse().change_ring(ZZ)
        assert T1 != T0 and T1**2 == 3*T1 and T1*G == G*T1.transpose()
        K = T0.augment(T1).left_kernel().basis_matrix()
        F = K*G*K.transpose()
        det = F.det()
        D = F.LLL_gram()
        assert abs(D.det()) == 1
        F = D.transpose()*F*D
        save(F,str(out/f'pair-{i:02d}.sobj'))
        print(f'{i:02d}: {word=} {size=} {signature=} rank {K.nrows()}, '
              f'determinant {det.factor()}, diagonal at least {min(F.diagonal())}',flush=True)


if __name__ == '__main__':
    main()
