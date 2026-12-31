"""Bind reflection gluing receipts to both complete signed parity inventories."""
from pathlib import Path
import re

from verify_order29_even_completion import contents, main as verify_even

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")


PATTERN = r'^Excluded parity-six orbit (\d+) completed (\d+) of (\d+) nodes (\d+)$'


def main(root, *, records_only=False):
    verify_even(root,records_only=records_only)
    for side, total in enumerate((38, 29)):
        text, digest = contents(root/f'FIXED-Q8-ORDER29-REFLECTION-PARITY-{side}.txt')
        prior, _ = contents(root/f'FIXED-ORDER29-EVEN-SIX-MATCH-{side}.txt')
        union, _ = contents(root/f'FIXED-ORDER29-EVEN-SIX-MATCH-UNION-{side}.txt')
        assert text.startswith(f'Verified marked and reflection kernels coincide {side} rank 14 '
                               'public Gram SHA-256 6134f03899ac7c1395663e450214384e'
                               '76848fba9ab433a0038c9a30685b84a2\n')
        inventory = re.search(rf'^Complete signed parity-six orbits {side} {total} '
                              r'inventory SHA-256 ([0-9a-f]{64})$',text,re.M)
        assert inventory and f'inventory SHA-256 {inventory[1]}\n' in union
        assert text.endswith('All parity-six sources were excluded with unrestricted '
                             'binary and order-29 gluing.\n')
        rows = re.findall(PATTERN,text,re.M)
        original = re.findall(PATTERN,prior,re.M)
        assert [int(i) for _,i,_,_ in rows] == list(range(1,total+1))
        assert len({k for k,_,_,_ in rows}) == total
        assert {k for k,_,_,_ in rows} == {k for k,_,_,_ in original}
        assert all(int(t) == total for _,_,t,_ in rows)
        cumulative = [0] + [int(n) for _,_,_,n in rows]
        assert all(n < m for n,m in zip(cumulative,cumulative[1:]))
        print(f'Sign {side}: {total} unrestricted parity-six fibers, {cumulative[-1]} nodes, '
              f'SHA-256 {digest}')
    print('All norm-eight vectors with a reflection-symmetric cyclic parity profile are excluded.')
