"""Recheck the portable matrix certificate for the fixed L112.15 Gram."""

from collections import deque
from hashlib import file_digest
import json
from pathlib import Path

from sage.all import GF, QQ, ZZ, identity_matrix, matrix

GRAM_SHA256 = "38f0848b259e48269347b7e740d5ca735cb4fe72a5b32abcc185e5db752001fe"
GENERATORS_SHA256 = "83a9ad79dc443d80e61145fd83bd4e2508f889cd5f593d658b275c19719c28df"
CERT = Path(__file__).resolve().parent.parent
ROOT = CERT.parent.parent
RANK = 112
HALF = 56


def require(condition, label):
    if not condition:
        raise ValueError(label)


def digest(path):
    with path.open("rb") as src:
        return file_digest(src, "sha256").hexdigest()


def rows(path):
    return [list(map(int, line.split())) for line in path.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")]


def coordinates(basis, vectors):
    """Solve for row coordinates and check the result on every column."""
    pivots = list(basis.pivots())
    change = vectors[:, pivots] * basis[:, pivots].inverse()
    require(change * basis == vectors and change.denominator() == 1,
            "A claimed signed projection is outside its integral basis")
    return change.change_ring(ZZ)


def projective_key(column):
    lead = next(x for x in column if x)
    return tuple(x / lead for x in column)


def marked_witness(h, a, b, witness):
    field = GF(29)
    h_dual = 29 * h.inverse()
    require(h_dual.denominator() == 1, "H does not contain 29 times the public lattice")
    reduction = h_dual.change_ring(ZZ).change_ring(field)
    require(reduction.rank() == 1, "H does not have a single defining functional")
    initial = projective_key(reduction.column(reduction.pivots()[0]))
    generators = [g.change_ring(field) for g in (a, b)]
    orbit = {initial: ()}
    agenda = deque([initial])
    while agenda:
        key = agenda.popleft()
        for index, g in enumerate(generators):
            new = projective_key((g * matrix(field, RANK, 1, key)).column(0))
            if new not in orbit:
                orbit[new] = (index, *orbit[key])
                agenda.append(new)
    require(len(orbit) == 30 and matrix(field, list(orbit)).rank() == 2,
            "The H orbit is not the full projective line")
    for key, word in orbit.items():
        if (witness.change_ring(field) * matrix(field, RANK, 1, key)).is_zero():
            for index in word:
                witness = witness * (a, b)[index]
            require((witness * h.inverse()).denominator() == 1, "H did not contain the control")
            return witness
    raise ValueError("Projective cover missed the norm-ten control")


def verify():
    folder = ROOT / "lattices/L112.15"
    path = CERT / "matrices/fixed-gram-bridge.json"
    data = json.loads(path.read_text())
    require(data["schema"] == 1 and data["lattice"] == "L112.15", "Unexpected matrix schema")
    require(digest(folder / "gram.txt") == data["gram_sha256"] == GRAM_SHA256, "Incorrect Gram")
    require(digest(folder / "generators.txt") == data["generators_sha256"] == GENERATORS_SHA256,
            "Incorrect marked generators")
    G = matrix(ZZ, rows(folder / "gram.txt"))
    generators = matrix(ZZ, rows(folder / "generators.txt"))
    A, B = generators[:RANK], generators[RANK:]
    I = identity_matrix(ZZ, RANK)
    require(A*G*A.transpose() == G == B*G*B.transpose(), "Mark is not isometric")

    H = matrix(ZZ, data["marked_sublattice"])
    require(abs(H.det()) == 29, "Incorrect H index")
    N = matrix(QQ, data["neighbor_numerator"]) / data["neighbor_denominator"]
    Z = (H*N.inverse()).change_ring(ZZ)
    GN = (N*G*N.transpose()).change_ring(ZZ)
    require(GN == GN.transpose() and all(x % 2 == 0 for x in GN.diagonal()) and GN.det() == 1,
            "Neighbor is not even unimodular")
    C = (N*A*B.inverse()*A*B*N.inverse()).change_ring(ZZ)
    AN = (N*A*N.inverse()).change_ring(ZZ)
    J = matrix(ZZ, data["neighbor_involution"])
    require(C**29 == I and (C-I).rank() == RANK and C*GN*C.transpose() == GN,
            "Wrong cyclic isometry")
    require(J*J == I and J*GN*J.transpose() == GN and J*C*J*C == I,
            "Wrong involution or inversion relation")
    require(J*AN == AN*J and AN**7*C*AN**-7*C == I, "Wrong marked reversal")
    for U in (C, AN):
        require((Z*U*Z.inverse()).denominator() == 1, "H is not stable")
    powers = [C**k for k in range(29)]
    exponent = [k for k in range(29) if AN*C*AN.inverse() == powers[k]]
    require(len(exponent) == 1 and {pow(exponent[0], j, 29) for j in range(14)}
            == {j*j % 29 for j in range(1,29)} and 2 not in {j*j % 29 for j in range(1,29)},
            "Wrong normalization of the cyclic positions")
    witness = matrix(ZZ, rows(folder / "norm10.txt"))
    require(witness.nrows() == 1 and (witness*G*witness.transpose())[0,0] == 10,
            "Invalid norm-ten control")
    x = marked_witness(H,A,B,witness) * N.inverse()
    require((x*GN*x.transpose())[0,0] == 10, "Marked control changed norm")
    print("Verified the public Gram, H of index 29, its thirty-image cover and the marked action.")

    two, p = GF(2), GF(29)
    parity = matrix(two, [(powers[2*j % 29]*J*GN).diagonal() for j in range(29)]).transpose()
    require(parity.rank() == 28 and sum(parity.columns()).is_zero(), "Wrong cyclic parity map")
    Ws, Ps, masks, Ts, alphas = [], [], [], [], []
    for side, entry in enumerate(data["signed"]):
        sign = (-1)**side
        W = matrix(ZZ, entry["basis"])
        F = matrix(ZZ, entry["form"])
        T = matrix(ZZ, entry["torus"])
        M = matrix(two, entry["masks"])
        ell = matrix(p, entry["linear_29"])
        saturated = (J-sign*I).left_kernel().basis_matrix()
        require(W.nrows() == HALF and abs(coordinates(saturated,W).det()) == 1 and W*J == sign*W,
                "Signed basis is not saturated")
        require(W*GN*W.transpose() == 2*F and F.det() == 1,
                "Incorrect signed normalizing form")
        require(W*AN == T*W and T*F*T.transpose() == F and T**14 == -identity_matrix(ZZ,HALF),
                "Wrong induced torus")
        signed_parity = W.change_ring(two)*parity
        require(M.rank() == 14 and M.column_space() == signed_parity.column_space(),
                "Wrong reflection parity kernel")
        require(ell.rank() == 1, "Trivial mod-29 signed glue")
        Ws.append(W)
        Ps.append(coordinates(W,I+sign*J))
        masks.append(M)
        Ts.append(T)
        alphas.append(ell)
    require(len(Ws) == 2, "Expected two signed bases")

    image = Z*Ps[0].augment(Ps[1])
    glue = matrix(two, data["glue_2"])
    require(glue.rank() == HALF and abs(image.det()) == 29*2**HALF,
            "Wrong opposite-sign gluing index")
    require(image[:,HALF:].change_ring(two) == image[:,:HALF].change_ring(two)*glue,
            "Binary gluing fails on H")
    require((image.change_ring(p)*alphas[0].stack(alphas[1])).is_zero(),
            "Order-29 gluing fails on H")
    print("Verified both signed bases, binary gluing and the reflection parity kernels.")

    seen = set()
    for case in data["pairs"]:
        side, d = case["side"], case["difference"]
        require((side,d) in {(0,1),(0,2),(1,1),(1,2)} and (side,d) not in seen,
                "Unexpected signed pair")
        seen.add((side,d))
        M = matrix(ZZ, case["projection"])
        expect = Ps[side].augment(powers[d]*Ps[side])
        require(M == expect and abs(M.det()) == 29**2, "Incorrect paired projection")
        K = Z*M
        inverse = M.inverse()
        require(abs(K.det()) == 29**3 and (29*K.inverse()).denominator() == 1,
                "Paired image is not of index 29 cubed and exponent 29")
        left = matrix(p, case["left_tag"])
        right = matrix(p, case["right_tag"])
        require(left.rank() == right.rank() == 3 and
                (K.change_ring(p)*left.stack(-right)).is_zero(),
                "The three residue equalities do not define membership in the paired image")

        den = inverse.denominator()
        require(den % 2 == 1, "Even denominator in paired parity computation")
        chart = (den*inverse).change_ring(ZZ).change_ring(two)*parity
        for i, c in enumerate((0,d)):
            discrepancies = matrix(two, [
                chart.column((c+j)%29)+chart.column((c-j)%29) for j in range(1,15)
            ]).transpose()
            require(discrepancies[i*HALF:(i+1)*HALF] == masks[side] and
                    discrepancies[(1-i)*HALF:(2-i)*HALF].is_zero(),
                    "Incorrect endpoint dependency of the fourteen-bit mask")

        reversed_rows = Z*powers[d]*AN**7*M
        t = Ts[side]**7
        require(reversed_rows == (K[:,HALF:]*t).augment(K[:,:HALF]*t),
                "Reversal does not exchange the endpoints")
        Q = inverse*GN*inverse.transpose()
        require(Q.denominator() == case["norm_scale"] == 29, "Incorrect norm scale")
        pair = (x*M).change_ring(ZZ)
        require(pair*inverse == x and (pair*Q*pair.transpose())[0,0] == 10
                and pair[:,:HALF].change_ring(p)*left == pair[:,HALF:].change_ring(p)*right,
                "Norm-ten control failed the paired reconstruction")
        print(f"Sign {side}, difference {d}: index {abs(K.det())}, masks, reversal and norm-ten control verified.")
    require(len(seen) == 4, "Missing signed pair")
    print("All fixed L112.15 matrix identities verified.")


if __name__ == "__main__":
    verify()
