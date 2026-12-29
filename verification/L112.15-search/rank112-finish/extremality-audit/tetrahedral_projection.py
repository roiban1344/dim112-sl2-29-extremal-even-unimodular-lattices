"""Construct the two orthogonal isotypic lattices for SL(2,3) in L112.15."""

from pathlib import Path
import sys

import numpy as np
from sage.all import ZZ, identity_matrix, save

from check_inputs import load_matrix


def find_involution_lift(gens, evaluate, r, match):
    def reduce(A):
        return np.array([[int(x % 3) for x in row] for row in A], dtype=np.float32)

    def prod(A, B):
        # The 112 summands are integers of magnitude at most 4, so this is exact.
        return (A @ B) % 3

    values = {l: reduce(A) for l, A in gens.items()}
    small_r, small_inverse = reduce(r), reduce(r.inverse())
    samples = [(reduce(gens[1]**7), ())]
    seen = {samples[0][0].tobytes()}
    for X, word in samples:
        Y = prod(prod(small_r, X), small_inverse)
        Z = prod(prod(small_inverse, X), small_r)
        XY = prod(X,Y)
        if match == "quaternion":
            candidate = np.array_equal(XY, Z) or np.array_equal(XY, (-Z)%3)
        else:
            candidate = np.array_equal(prod(X, small_r), prod(small_inverse, X))
        if candidate:
            conjugate = evaluate(word)
            i = conjugate * gens[1]**7 * conjugate.inverse().change_ring(ZZ)
            j = r * i * r.inverse().change_ring(ZZ)
            k = r.inverse().change_ring(ZZ) * i * r
            if (match == "quaternion" and i*j in (k,-k)) or (match == "inverts" and i*r == r.inverse()*i):
                print(f"Conjugator of order-four generator ({match}): {word}", flush=True)
                return i
        for letter, A in values.items():
            W = prod(prod(A, X), values[-letter])
            key = W.tobytes()
            if key not in seen:
                seen.add(key)
                samples.append((W, (letter,)+word))
    raise ValueError(f"No order-four element satisfies {match}")


def main():
    package = Path(sys.argv[1])
    output = Path(sys.argv[2])
    folder = package / "lattices/L112.15"
    G = load_matrix(folder / "gram.txt")
    S = load_matrix(package / "data/U112/sqrt5.txt")
    raw = load_matrix(folder / "generators.txt")
    A, B = raw[:112], raw[112:]
    I = identity_matrix(ZZ, 112)
    gens = {1:A, 2:B, -1:A.inverse().change_ring(ZZ), -2:B.inverse().change_ring(ZZ)}

    def evaluate(word):
        result = I
        for letter in word:
            result = result * gens[letter]
        return result

    C = A*A*B
    assert C.multiplicative_order() == 30
    r = C**10
    i = find_involution_lift(gens, evaluate, r, "quaternion")
    j = r * i * r.inverse().change_ring(ZZ)
    assert i**2 == j**2 == -I and i*j == -j*i and r**3 == I
    assert all(a * G * a.transpose() == G and a*S == S*a for a in (i,j,r))
    quaternions = [I, i, j, i*j]
    reps = [q*r**k for k in range(3) for q in quaternions]
    group = {tuple((sign*a).list()) for a in reps for sign in (-1,1)}
    assert len(group) == 24 and all(tuple((a*b).list()) in group for a in reps for b in reps)
    torsion3 = [q*r*q.inverse().change_ring(ZZ) for q in quaternions]
    assert len({tuple(a.list()) for g in torsion3 for a in (g,g**2)}) == 8
    T = sum(I+g+g**2 for g in torsion3)
    assert T*T == 6*T and T*G == G*T.transpose() and T.rank() == 64
    print(f"Projection denominator {(T/6).denominator()}", flush=True)
    assert (T*S).trace() == 0
    if "--split64" in sys.argv:
        split64(G, I, r, T, output)
        return
    if "--split80" in sys.argv:
        split80(G, S, I, r, T, output)
        return
    adjacent_projection(G, S, I, C, r, T, gens, evaluate, output)
    U1 = (I+S)/2
    representatives = reps
    saturated_input = [a.list() for a in representatives]
    saturated_input += [(a*(U1-I)).list() for a in representatives]
    from sage.all import matrix
    ring = matrix(ZZ, saturated_input)
    assert ring.rank() == 24
    maximal = ring.saturation()
    pivots = ring.pivots()
    enlargement = abs(ring[:,pivots].det() / maximal[:,pivots].det())
    print(f"Integral span index inside its saturation: {enlargement}", flush=True)
    info = {}
    for F in (T, 6*I-T):
        K = (F-6*I).left_kernel().basis_matrix()
        H = K * G * K.transpose()
        local = K*S*G*K.transpose()
        D = H.inverse()
        d = D.denominator()
        P = (d*D).change_ring(ZZ)
        Q = (d*D*local*D).change_ring(ZZ)
        print(f"rank {H.nrows()}: intersection determinant {H.det().factor()}, "
              f"projection scaled by {d} determinant {P.det().factor()}", flush=True)
        assert (Q*P.inverse())**2 == 5
        transformation = P.LLL_gram()
        assert abs(transformation.det()) == 1
        reduced = transformation.transpose()*P*transformation
        marked = transformation.transpose()*Q*transformation
        info[H.nrows()] = (d,reduced,marked)
        print(f"rank {H.nrows()}: reduced diagonals from {min(reduced.diagonal())} "
              f"to {max(reduced.diagonal())}", flush=True)
    save(info, str(output))


def split64(G, I, r, T, output):
    """Project the rank-64 intersection onto the two rank-32 parts for r."""
    K = (T-6*I).left_kernel().basis_matrix()
    Tr = I+r+r*r
    forms = []
    for number, numerator in enumerate((Tr, 3*I-Tr)):
        V, ambient = (K*numerator).hermite_form(transformation=True)
        assert abs(ambient.det()) == 1 and V[32:,:] == 0
        V = V[:32,:]
        assert V.nrows() == 32
        F = (V*G*V.transpose()/3).change_ring(ZZ)
        W = (K*numerator-3*K).left_kernel().basis_matrix()*K
        M = W*G*W.transpose()
        Up, Ui = F.LLL_gram(), M.LLL_gram()
        assert abs(Up.det()) == abs(Ui.det()) == 1
        forms.extend([Up.transpose()*F*Up, Ui.transpose()*M*Ui])
        if number == 0:
            fixed_basis = Ui.transpose()*W
        else:
            lift = Up.transpose()*ambient[:32,:]*K
            assert lift*numerator == Up.transpose()*V
            glue = fixed_basis.solve_left(lift*Tr).change_ring(ZZ)
            assert glue*fixed_basis == lift*Tr
        print(f"Projection scaled by 3 determinant {F.det().factor()}, "
              f"intersection determinant {M.det().factor()}", flush=True)
    save((forms, glue), str(output))


def split80(G, S, I, r, T, output):
    """Project the rank-80 C3 intersection onto the two tetrahedral parts."""
    K = (I+r+r*r).left_kernel().basis_matrix()
    forms = []
    twisted = []
    lifts = []
    bases = []
    intersection_twists = []
    for number, numerator in enumerate((T, 6*I-T)):
        V, ambient = (K*numerator).hermite_form(transformation=True)
        k = (32, 48)[number]
        assert abs(ambient.det()) == 1 and V[k:,:] == 0
        V = V[:k,:]
        F = (V*G*V.transpose()/6).change_ring(ZZ)
        W = (K*numerator-6*K).left_kernel().basis_matrix()*K
        M = W*G*W.transpose()
        Up, Ui = F.LLL_gram(), M.LLL_gram()
        assert abs(Up.det()) == abs(Ui.det()) == 1
        forms.extend([Up.transpose()*F*Up, Ui.transpose()*M*Ui])
        D = (V*S*G*V.transpose()/6).change_ring(ZZ)
        twisted.append(Up.transpose()*D*Up)
        basis = Ui.transpose()*W
        lift = Up.transpose()*ambient[:k,:]*K
        assert lift*numerator == Up.transpose()*V
        lifts.append(lift)
        bases.append(basis)
        intersection_twists.append(basis*S*G*basis.transpose())
        print(f"rank {k}: projection scaled by 6 determinant {F.det().factor()}, "
              f"intersection determinant {M.det().factor()}, "
              f"projection reduced min diagonal {min(forms[-2].diagonal())}", flush=True)
    glue = [bases[1].solve_left(lifts[0]*(6*I-T)).change_ring(ZZ),
            bases[0].solve_left(lifts[1]*T).change_ring(ZZ)]
    assert glue[0]*bases[1] == lifts[0]*(6*I-T)
    assert glue[1]*bases[0] == lifts[1]*T
    rotations = [W.solve_left(W*r).change_ring(ZZ) for W in bases]
    for j,(W,A) in enumerate(zip(bases,rotations)):
        assert A*W == W*r and A**3 == 1
        assert A*forms[2*j+1]*A.transpose() == forms[2*j+1]
        assert A*intersection_twists[j]*A.transpose() == intersection_twists[j]
    save((forms, glue, twisted, intersection_twists, rotations), str(output))


def adjacent_projection(G, S, I, C, r, T, gens, evaluate, output):
    inverter = find_involution_lift(gens, evaluate, r, "inverts")
    assert inverter**2 == -I and inverter*C == C.inverse()*inverter
    T0 = I+r+r*r
    adjacent = {}
    for h in [C**k for k in range(5)] + [inverter*C**k for k in range(5)]:
        conjugate = h.inverse().change_ring(ZZ)*T*h
        adjacent[tuple(conjugate.list())] = conjugate
    assert len(adjacent) == 10
    J = sum(adjacent.values()) - 10*T0
    K = T0.left_kernel().basis_matrix()
    F = K*G*K.transpose()
    H = K*J*G*K.transpose()
    S0 = (K*S*G*K.transpose())*F.inverse()
    E = H*F.inverse()
    assert E*S0 == S0*E
    print(f"Sum of thirty adjacent projectors, restricted to rank 80, has polynomial {E.charpoly().factor()}", flush=True)
    save((E,S0), str(output.with_name("adjacent-projection.sobj")))


if __name__ == "__main__":
    main()
