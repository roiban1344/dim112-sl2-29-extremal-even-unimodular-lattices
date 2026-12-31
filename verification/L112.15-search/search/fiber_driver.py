"""Run the affine fiber searches with fiber_iv.c.

Every quantity is an interval of doubles that contains the exact rational value, so no vector can be missed; each leaf
is tested exactly in integers.
"""
from pathlib import Path
import hashlib
import os
import subprocess

from sage.all import QQ
from lib.enumerate import c_compiler, interval

HERE = Path(__file__).resolve().parent
MAX_BOUNDS = (16, 64, 120, 164, 192, 240, 640)


def compile_fast():
    source = (HERE/'fiber_iv.c').read_text()
    signature = hashlib.sha256(source.encode()).hexdigest()[:16]
    directory = HERE/'build-orbit'
    directory.mkdir(exist_ok=True)
    exe = directory/f'fiber-iv-{signature}'
    if not exe.exists():
        out = exe.with_suffix(f'.{os.getpid()}.tmp')
        subprocess.run([c_compiler(), '-O2', '-std=c11', '-fno-fast-math', '-ffp-contract=off', '-frounding-math',
                        '-o', str(out), str(HERE/'fiber_iv.c'), '-lm'], check=True)
        out.replace(exe)
    return exe


def pair(q):
    lo, hi = interval(QQ(q))
    return f'{lo!r} {hi!r}'


class FastInput:
    def __init__(self, gram, diag, upper, max_bound=64):
        n = gram.nrows()
        assert max_bound in MAX_BOUNDS
        assert all(QQ(r) > 0 for r in diag[:n])
        self.prefix = [str(n)] + [' '.join(map(str, row)) for row in gram.rows()]
        self.prefix += [pair(r) for r in diag[:n]]
        self.prefix += [pair(upper[i, j]) for i in range(n) for j in range(i + 1, n)]
        self.max_bound = max_bound

    def lines(self, bound, col, d, extra):
        assert 1 <= bound <= self.max_bound + 1
        return [str(bound), ' '.join(map(str, list(col) + [d])), ' '.join(pair(x) for x in extra)]
