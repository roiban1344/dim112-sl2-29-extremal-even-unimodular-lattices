"""All vectors of norm at most 4 in the lattices L_+ and L_- of rank 56 (sign 0 and 1).

  python3 signed_four_shell.py prepare signed-four-shell      writes signed-four-shell/L{0,1}-4.in
  enumerate N signed-four-shell/L0-4.in 2 0 1 > signed-four-shell/L0-4.out      (and the same for L1)
  python3 signed_four_shell.py check signed-four-shell

enumerate is built from wb2-minimum/enumeration/enumerate.c (interval arithmetic, cannot miss a vector).  The check
reads the outputs and compares the vectors with the lists from which the partner searches start; there are 56 and 84
vectors up to sign, all of norm 4, so both lattices have minimum 4.
"""
from pathlib import Path
import sys
import types

from sage.all import ZZ, load, matrix, save

if not __debug__:
    sys.exit("assertions are needed: run without -O")

HERE = Path(__file__).resolve().parent
PREPARE = HERE.parents[1]/'wb2-minimum/enumeration/prepare.py'
DATA = HERE/'involutive-neighbors'
n = 56


def prepare(out):
    from involutive_neighbor_check import reduce
    source = PREPARE.read_text()
    P = types.ModuleType('prepare')
    exec(source[:source.index('def main')], P.__dict__)
    out.mkdir(parents=True, exist_ok=True)
    for side in (0, 1):
        F = load(str(DATA/'glue.sobj'))[side]
        U, G = reduce(F, 38)
        save(U, str(out/f'L{side}-4.basis.sobj'))
        G = [list(map(int, row)) for row in G.rows()]
        D, V = P.udu(G)
        (out/f'L{side}-4.in').write_text('\n'.join(P.header('N', n, 4, G, D, V)) + '\n')
        print(f'L{side}-4.in written')


def check(out):
    for side, size in ((0, 56), (1, 84)):
        F = load(str(DATA/'glue.sobj'))[side]
        U = load(str(out/f'L{side}-4.basis.sobj'))
        tokens = (out/f'L{side}-4.in').read_text().split()
        assert tokens[:3] == ['N', str(n), '4'] and abs(U.det()) == 1
        assert matrix(ZZ, n, n, list(map(int, tokens[3:3 + n*n]))) == U*F*U.transpose()
        lines = (out/f'L{side}-4.out').read_text().splitlines()
        done = [line for line in lines if line.startswith('done')]
        assert len(done) == 1 and done[0].split()[:6] == 'done N R=4 K=2 j=0 J=1'.split()
        found = set()
        for line in lines:
            if line.startswith('vector of norm'):
                v = matrix(ZZ, [list(map(int, line.split(':')[1].split()))])*U
                assert (v*F*v.transpose())[0, 0] == int(line.split()[3].rstrip(':')) == 4
                found.add(min(tuple(v.list()), tuple((-v).list())))
        assert int(done[0].split('found=')[1].split()[0]) == len(found) == size
        listed = load(str(DATA/f'sign-0-{side}-four-candidates.sobj'))
        assert found == {min(tuple(v.list()), tuple((-v).list())) for v in listed}
        print(f'sign {side}: {size} vectors of norm at most 4 up to sign, all of norm 4, equal to the list')
    print('SIGNED NORM-FOUR SHELLS COMPLETE')


if __name__ == '__main__':
    {'prepare': prepare, 'check': check}[sys.argv[1]](Path(sys.argv[2]))
