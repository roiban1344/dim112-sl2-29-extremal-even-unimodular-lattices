"""All non-zero vectors of norm at most 4 of the six representatives of type W_b, by interval enumeration.

The four lattices from orbits of length 6 have none (minimum 6, so they are extremal); the two from orbits of length 3
have exactly 16,240, all of norm 4. The enumerator is that of L112.03-L112.14 (wb2-minimum/enumeration/). A transformation
U from BKZ-24 (fpylll) is checked to have det +-1; prepare.py checks G = NN b NN^t with NN = U in exact arithmetic and
writes the input; enumerate runs in mode N, split into J parts.

Usage: python3 wb_minimum.py [-j processes] [-J parts] [s_t ...]   (default: all six, -j 4 -J 4; about 1.5 CPU hours)
Records: results/wb-min/<s_t>.<part>.log"""
import json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, cypari2
from common import *
pari = cypari2.Pari()
args = sys.argv[1:]; jobs = 4; J = 4
if '-j' in args: i = args.index('-j'); jobs = int(args[i + 1]); del args[i:i + 2]
if '-J' in args: i = args.index('-J'); J = int(args[i + 1]); del args[i:i + 2]
reps = args or ['1_0', '0_1', '1_1', '5_1', '2_1', '9_1']
expect = {'1_0': 0, '0_1': 0, '1_1': 0, '5_1': 0, '2_1': 16240, '9_1': 16240}
B = os.path.join(HERE, 'build'); os.makedirs(B, exist_ok=True)
out = os.path.join(RES, 'wb-min'); os.makedirs(out, exist_ok=True)
exe = os.path.join(B, 'enumerate')
subprocess.run(['gcc', '-O3', '-std=c11', '-fno-fast-math', '-ffp-contract=off', '-frounding-math', '-o', exe,
                os.path.join(ENUM, 'enumerate.c'), '-lm'], check=True)
tasks = []
for r in reps:
    G0, _ = json.load(open(os.path.join(DATA, f'W{r}.json'))); G0 = np.array(G0, dtype=object)
    U = bkz(np.array(G0, dtype=np.int64), 24); unimodular_inverse(pari, U)
    U = np.array(U, dtype=object); G = U @ G0 @ U.T
    mp = os.path.join(B, f'M{r}.in')
    with open(mp, 'w') as f:
        f.write("56\n")
        for A in (G, U, G0): f.write("\n".join(" ".join(str(int(x)) for x in row) for row in A) + "\n")
    inp = os.path.join(B, f'N{r}.in')
    subprocess.run([sys.executable, os.path.join(ENUM, 'prepare.py'), 'N', mp, '4', inp], check=True)
    for j in range(J): tasks.append((r, j, inp))
    print(f"W{r}: BKZ diag {sorted(set(int(G[i][i]) for i in range(56)))}, input written", flush=True)
def run(t):
    r, j, inp = t; t0 = time.time()
    p = subprocess.run([exe, 'N', inp, '8', str(j), str(J)], stdout=subprocess.PIPE, text=True, check=True)
    open(os.path.join(out, f'{r}.{j}.log'), 'w').write(p.stdout)
    return r, j, p.stdout, time.time() - t0
found = {r: [] for r in reps}
with ThreadPoolExecutor(jobs) as ex:
    for r, j, so, dt in ex.map(run, tasks):
        last = so.strip().splitlines()[-1]
        require(last.startswith('done N R=4'), f"W{r} part {j} did not finish")
        found[r].append(int(re.search(r'found=(\d+)', last).group(1)))
        print(f"W{r} part {j}/{J}: {last} ({dt:.0f} s)", flush=True)
for r in reps:
    tot = sum(found[r])
    # one vector of each pair +-v is counted
    print(f"W{r}: nonzero vectors of norm <= 4: {2 * tot} (expected {expect[r]})")
    require(2 * tot == expect[r], f"W{r} count")
print("PASS wb_minimum: the four orbit-6 lattices have minimum 6, the two orbit-3 lattices have 16240 vectors of norm 4")
