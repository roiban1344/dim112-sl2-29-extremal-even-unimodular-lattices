"""Sieve the types p-(z,d)-s of an automorphism sigma of prime order p of an extremal even unimodular lattice L of
dimension 112 (minimum 10) by density bounds.

Type (Nebe, Def. 4.1 of arXiv:1212.0865): d = dim Fix(sigma), z = rank over Z[zeta_p] (112 = d + z(p-1)),
det Fix = det Cyc = p^s.  Known constraints: s <= min(z, d), z - s even (p odd, ibid. Lemma 4.3).
Fix(sigma) (dimension d) and Cyc(sigma) (dimension z(p-1)) both have minimum >= 10 and determinant p^s, so an upper
bound for the Hermite constant gamma_n must allow 10 <= gamma_n (p^s)^{1/n} (lattices of dimension 0 are kept).
Density bounds: the Cohn-Elkies table (centre density) for n <= 36, Blichfeldt gamma_n <= (2/pi) Gamma(2 + n/2)^{2/n}
above.  Also Nebe 2016, Remark 3.2 (b)(d).  This is the first sieve of Nebe (Section 3 of the 72-dimensional paper)
in dimension 112.

Output: type-sieve.txt (the types left for each prime).  Run: python3 sieve.py (plain Python, seconds).
"""
import math
from pathlib import Path

OUT = Path(__file__).resolve().parent / "type-sieve.txt"
EXACT = {1: 1.0, 2: (4 / 3) ** (1 / 2), 3: 2 ** (1 / 3), 4: 4 ** (1 / 4), 5: 8 ** (1 / 5), 6: (64 / 3) ** (1 / 6), 7: 64 ** (1 / 7), 8: 2.0, 24: 4.0}


def gamma_upper(n):
    if n in EXACT:
        return EXACT[n]
    return (2 / math.pi) * math.gamma(2 + n / 2) ** (2 / n)


# Cohn-Elkies, New upper bounds on sphere packings I, Table 3, 'New Upper Bound' (centre density, n <= 36)
CE = [None, 0.5, 0.28868, 0.18616, 0.13126, 0.09975, 0.08084, 0.06933, 0.06251, 0.05900, 0.05804, 0.05932, 0.06279,
      0.06870, 0.07750, 0.08999, 0.10738, 0.13150, 0.16503, 0.21202, 0.27855, 0.37389, 0.51231, 0.71601, 1.01998,
      1.48001, 2.18614, 3.28537, 5.02059, 7.79782, 12.30390, 19.71397, 32.06222, 52.90924, 88.55925, 150.29783, 258.54994]


def ok(n, p, s, mn=10):
    """Whether a lattice of dimension n, minimum >= mn and determinant p^s is allowed by the density bound."""
    if n == 0:
        return True
    if n <= 36:
        # centre density (mn/4)^{n/2} / sqrt(p^s) <= CE[n] (the table has 5 digits, so relaxed slightly)
        return (n / 2) * math.log(mn / 4) - (s / 2) * math.log(p) <= math.log(CE[n] * (1 + 1e-4))
    return mn <= gamma_upper(n) * (p ** s) ** (1 / n) + 1e-12


def remark32(p, z, d, s, mn=10):
    """Neb16 Remark 3.2 (b)(d): if s = 0 then z is even.  If s = d (p odd), F/sqrt(p) is even unimodular, d is a multiple
    of 8 and its minimum is >= mn/p; an even unimodular lattice has minimum <= 2 floor(d/24) + 2 (Rains-Sloane)."""
    if s == 0 and z % 2:
        return False
    if d > 0 and s == d:
        if d % 8:
            return False
        need = math.ceil(mn / p)
        need += need % 2  # the minimum of an even lattice is even
        if 2 * (d // 24) + 2 < need:
            return False
    return True


def main(N=112, mn=10):
    lines = [f"Dimension {N}, minimum {mn}: types p-(z,d)-s allowed by s <= min(z,d), z-s even, Neb16 Remark 3.2 (b)(d) and the densities of Fix and Cyc (Cohn-Elkies for n <= 36, Blichfeldt above)"]
    for p in [q for q in range(3, N+2) if all(q % r for r in range(2, q))]:
        alive = []
        for z in range(0, N // (p - 1) + 1):
            d = N - z * (p - 1)
            if d < 0 or z == 0:
                continue
            for s in range(0, min(z, d) + 1):
                if (z - s) % 2:
                    continue
                if ok(d, p, s, mn) and ok(z * (p - 1), p, s, mn) and remark32(p, z, d, s):
                    alive.append((z, d, s))
        if alive:
            byzd = {}
            for z, d, s in alive:
                byzd.setdefault((z, d), []).append(s)
            desc = "; ".join(f"{p}-({z},{d})-s, s∈{{{min(ss)}..{max(ss)}}}" for (z, d), ss in sorted(byzd.items()))
        else:
            desc = "none (no automorphism of this prime order)"
        lines.append(f"p = {p}: {desc}")
    text = "\n".join(lines) + "\n"
    print(text)
    OUT.write_text(text)


if __name__ == "__main__":
    main()
