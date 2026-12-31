"""V7 (c) with a fused exact integer kernel: for every certificate w0 (row of even_bounding.npz),
max over the 7,795,200 minimal vectors u (one of each +-pair) of |<w0, u>|, computed as
(w0 G) . u in int16 x int16 -> int32 (AVX-512 VNNI vpdpwssd), without forming the product matrix.
(a) and (b) are checked as in v7_even_bounding.py. Run from the root of the L112.01 package:
  python3 v7_fast.py [threads]
"""
import sys, os, time, ctypes, hashlib
import numpy as np

if not __debug__:
    sys.exit("assertions are needed: run without -O")
ROOT = os.getcwd(); sys.path.insert(0, os.path.join(ROOT, 'code'))
from lib import certs, data, exact, group, shells
HERE = os.path.dirname(os.path.abspath(__file__))
NPAIRS = 1527984
t0 = time.time()
G = data.gram(None); t = data.tau(None); S = group.sl2_29_mod_sign(data.generators(None))
R6 = certs.load("min_reps.npz", "reps", None).astype(np.int64)
X = certs.load("norm8_reps.npz", "reps", None).astype(np.int64)
U = certs.load("centralizer.npz", "units", None).astype(np.int64)
W = certs.load("even_bounding.npz", "w0", None)
assert X.shape == (NPAIRS // 6, 56) and U.shape == (6, 56, 56) and W.shape == (NPAIRS, 56)
mm = exact.i64_matmul
ok_a = True; norms = np.full(NPAIRS, -1, dtype=np.int64)
for k, u in enumerate(U):
    Wk = W[k::6].astype(np.int64)
    ok_a &= bool(((Wk - mm(mm(X, u), t)) % 2 == 0).all())
    norms[k::6] = exact.norms(Wk, G)
assert ok_a; assert np.isin(norms, (12, 16, 20)).all()
print('(a) w0 - x_i u_k tau even: ok; (b) norms', dict(zip(*[x.tolist() for x in np.unique(norms, return_counts=True)])), flush=True)
mv = shells.MinimalVectors(G, R6, S)          # expands and checks: 2 x 7795200 vectors, distinct, all of norm 6
V = mv.V; n = len(V); assert n == 7795200 and n % 16 == 0
GW = mm(W.astype(np.int64), G)
amax, vmax = int(np.abs(GW).max()), int(np.abs(V).max())
assert amax < 2**15 and vmax < 2**15 and 56 * amax * vmax < 2**31, 'int16/int32 exactness'
print(f'exactness: |wG| <= {amax}, |u| <= {vmax}, 56*{amax}*{vmax} = {56*amax*vmax} < 2^31', flush=True)
Vb = V.astype(np.int16).reshape(n // 16, 16, 28, 2).transpose(0, 2, 1, 3)
del V, mv
buf = np.empty(Vb.nbytes + 64, dtype=np.uint8); off = (-buf.ctypes.data) % 64
vp = np.frombuffer(buf[off:off + Vb.nbytes].data, dtype=np.int16).reshape(Vb.shape); vp[:] = Vb; del Vb
A = GW.astype(np.int16).reshape(NPAIRS, 28, 2)
pad = (-NPAIRS) % 12
A = np.ascontiguousarray(np.vstack([A, np.zeros((pad, 28, 2), np.int16)]))
out = np.zeros(len(A), np.int32)
so = os.path.join(HERE, 'libmax.so')
if not os.path.exists(so):
    import subprocess
    subprocess.run(['gcc', '-O3', '-march=native', '-fopenmp', '-shared', '-fPIC', '-o', so, os.path.join(HERE, 'maxinner.c')], check=True)
lib = ctypes.CDLL(so); P = ctypes.c_void_p
t1 = time.time()
lib.maxinner(P(A.ctypes.data), ctypes.c_int64(len(A)), P(vp.ctypes.data), ctypes.c_int64(n // 16), P(out.ctypes.data))
mx = out[:NPAIRS].astype(np.int64)
print(f'(c) kernel time {time.time()-t1:.0f} s', flush=True)
table = {}
for (nn, m), c in zip(*np.unique(np.stack([norms, mx], axis=1), axis=0, return_counts=True)):
    table[f'norm {nn}, max {m}'] = int(c)
print('Table of (norm, max |<w0, u>|) -> count', table)
print('sha256 of the per-pair maxima (int8):', hashlib.sha256(mx.astype(np.int8).tobytes()).hexdigest())
assert (mx <= 6).all() and (mx >= 0).all()
print(f'PASSED: max |<w0, u>| <= 6 for all {NPAIRS} pairs; total {time.time()-t0:.0f} s')
