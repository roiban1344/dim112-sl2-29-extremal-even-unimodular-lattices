"""Compare the values in results/ and check the isometries exactly.

- Full sets of values (nu.py): equal for W1_0 and W5_1, for W0_1 and W1_1, and for Mt and L_56c (the catalogue's basis);
  disjoint for the four lattices L_(1:0), L_(0:1), L_56,2(M), L_56,2(M~).
- Samples (gen.py): no value of the nine lattices of the literature lies in any of these four sets.
- Isometries (iso.py, iso_bqs.py): F G_to F^t = G_from and det F = +-1 in integers.

Usage: python3 compare.py   (seconds)"""
import glob, json, os
import cypari2
from common import *
pari = cypari2.Pari()
def load(k): return json.load(open(os.path.join(RES, f'{k}.vals.json')))
full = {}
for k in ['W1_0', 'W5_1', 'W0_1', 'W1_1', 'M', 'Mt', 'L_56c']:
    d = load(k); require(d['total'] == TOTAL and all(v['N'] == 3728 for v in d['vals']), k + ' complete')
    full[k] = set(v['hash'] for v in d['vals'])
    print(f"{k:6s} orbits {d['orbits']:5d}  values {len(full[k]):4d}")
require(full['W1_0'] == full['W5_1'], "W1_0 and W5_1 have the same values")
require(full['W0_1'] == full['W1_1'], "W0_1 and W1_1 have the same values")
require(full['Mt'] == full['L_56c'], "Mt and the catalogue's L_56,2(M~) have the same values")
four = {'L_(1:0)': full['W1_0'], 'L_(0:1)': full['W0_1'], 'M': full['M'], 'Mt': full['Mt']}
ks = list(four)
for i in range(4):
    for j in range(i + 1, 4):
        c = len(four[ks[i]] & four[ks[j]]); print(f"{ks[i]} ∩ {ks[j]}: {c}")
        require(c == 0, f"{ks[i]} and {ks[j]} share a value")
allv = set().union(*four.values())
few = ['HM_C8', 'HM_C10', 'HM_C12', 'HM_C14', 'HM_C34', 'HM_C46', 'HM_L56', 'Ozeki', 'dim56min6']
for k in few:
    d = load(k); require(d['total'] == TOTAL and all(v['N'] == 3728 for v in d['vals']), k + ' complete')
    hs = [v['hash'] for v in d['vals']]; inside = [h for h in hs if h in allv]
    print(f"{k:10s} sampled {len(hs)}  in one of the four sets: {len(inside)}")
    require(len(hs) >= 1 and not inside, k + " has a value of one of the four lattices")
d = load('BQS'); hs = [v['hash'] for v in d['vals']]
require(d['total'] == TOTAL and all(h in four['M'] for h in hs), "BQS values lie in the set of M")
print(f"BQS        sampled {len(hs)}  in M: {len(hs)}")
for a, b in (('W1_0', 'W5_1'), ('W0_1', 'W1_1'), ('BQS', 'M')):
    F = json.load(open(os.path.join(RES, f'iso_{a}_{b}.json')))['F']
    Ga = json.load(open(os.path.join(DATA, f'{a}.json')))[0]; Gb = json.load(open(os.path.join(DATA, f'{b}.json')))[0]
    P = lambda X: pari.matrix(56, 56, [int(x) for r in X for x in r])
    require(P(F) * P(Gb) * pari.mattranspose(P(F)) == P(Ga) and abs(int(pari.matdet(P(F)))) == 1, f"isometry {a} -> {b}")
    print(f"isometry {a} -> {b}: F G F^t = G, det F = ±1")
print("PASS compare: L_(1:0), L_(0:1), L_56,2(M), L_56,2(M~) pairwise non-isometric; none of the 9 lattices of the literature is isometric to them")
