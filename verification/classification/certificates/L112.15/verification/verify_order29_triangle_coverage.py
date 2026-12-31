"""Check the fixed signed-shell inventories and the coverage of recorded runs."""
from hashlib import file_digest, sha256
from itertools import product
import json
from pathlib import Path
import re

from interval_patterns import BUCKET, SCOPE, COVER

import sys
if not __debug__:
    sys.exit("assertions are needed: run without -O")


TAGS = 29**3
SEVEN = (502142720, 502178560)
FIVE = (
    '61b64442d19d6b6ac94064a5bf9e4e211804ce5281accab044be6664a560808f',
    '4534775a83f27863b06c7626904dba842a0c3f4d86dfa7e4437ed6e4a695a2d3',
)
TRIANGLES = (
    '42ef157d35385cd017ef1a25ae1841087cfe3e14acabb9ed147baee04d6a3771',
    'be76f4f85f45770e32e5209fac904a1dee51e80ba0986097949340cfda20b4a1',
)
RECEIPT = re.compile(r'^Exact input verified (\S+) ([0-9a-f]{64}) own keys (\d+) combined keys (\d+)$', re.M)
TERMINAL = re.compile(rb'^Exact complete tagged interval (\d+) (\d+) compatible pairs (\d+)(?: tested pairs (\d+))?\n\Z', re.M)


def digest(path):
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def inventories(root, side, receipts, check_arrays):
    previous = []
    total = 0
    expected = (SEVEN[side] - 16) // 28
    available = []
    for stage in range(1, 100):
        base = root / 'involutive-neighbors' / f'signed-seven-export-{side}-stage{stage}'
        metadata = base.with_suffix('.json')
        if not metadata.exists():
            break
        data = json.loads(metadata.read_text())
        prefix, full = data.get('prefix_rows', 0), data.get('full_rows', data['rows'])
        assert data['sign'] == side and data['expected_long_orbits'] == expected
        assert prefix == total and prefix < full <= expected and data['rows'] == full - prefix
        if stage > 2:
            assert data['prefix_array_sha256'] == available[-1]
            assert data['prefix_receipt_sha256'] == earlier_receipt
        receipt_sha = data['checked_receipt_sha256']
        receipt = receipts[receipt_sha]
        lines = RECEIPT.findall(receipt)
        assert len(lines) == data['sources'] and len({row[0] for row in lines}) == len(lines)
        assert lines[:len(previous)] == previous
        size = int(lines[-1][3])
        match = re.search(rf'^Distinct signed norm-seven vectors {side} (\d+) of {SEVEN[side]} short orbits (\d+)$',
                          receipt, re.M)
        assert match is not None
        count, short = map(int, match.groups())
        assert size - short == full and count == 28 * full + 4 * short and 0 <= short <= 4
        if check_arrays:
            assert digest(base.with_suffix('.npy')) == data['array_sha256']
        available.append(data['array_sha256'])
        earlier_receipt, previous, total = receipt_sha, lines, full
        print('Signed-seven export', side, stage, prefix, full, expected, available[-1], flush=True)
    assert available
    return available, total == expected


def exclusions(root):
    result = {}
    for path in sorted(root.glob('FIXED-Q8-ORDER29-TAGGED-*.txt')):
        raw = path.read_bytes()
        header = SCOPE.search(raw)
        if header is None or COVER.search(raw):
            continue
        side, difference, p, q, start, stop = map(int, header.groups()[:6])
        if (p, q) not in ((5, 7), (7, 7)):
            continue
        first, second, complete_first, _, options = header.groups()[6:]
        first, second = first.decode(), second.decode()
        fields = options.decode().split()
        if fields[:2] != ['None', 'None']:
            continue
        if 'triangle' in fields:
            table = fields[fields.index('triangle') + 1]
            assert table in ('None', TRIANGLES[difference - 1]), (path, table)
        else:
            table = 'None'
        if (p, q) == (7, 7):
            assert 'reversal' in fields
            if fields[fields.index('reversal') + 1] == 'True':
                assert first == second
            if table == 'None':
                continue
        if p == 5:
            assert complete_first == b'True' and first == FIVE[side]
        assert 0 <= start < stop <= TAGS
        assert b'Tagged traversal reconstructed the fixed norm-ten control.' in raw
        assert b'Found an exact norm-eight pair' not in raw
        reports = BUCKET.findall(raw)
        checked = start + len(reports)
        assert checked <= stop and all(int(row[0]) == start + k for k, row in enumerate(reports))
        assert all(int(a[1]) <= int(b[1]) for a, b in zip(reports, reports[1:]))
        terminal = TERMINAL.search(raw)
        if terminal:
            assert checked == stop and tuple(map(int, terminal.groups()[:3])) == (start, stop, int(reports[-1][1]))
        elif checked == stop:
            checked -= 1
        if start < checked:
            key = (side, difference, first, second)
            result.setdefault(key, []).append((start, checked, path.name, sha256(raw).hexdigest()))
    return result


def gaps(intervals):
    end = 0
    missing = []
    for start, stop, _, _ in sorted(intervals):
        if end < start:
            missing.append((end, start))
        end = max(end, stop)
    if end < TAGS:
        missing.append((end, TAGS))
    return missing


def verify(root, check_arrays, *, records_only=False):
    receipts = {}
    for file in root.glob('FIXED-Q8-SIGNED7-COMPACT-CHECK-*.txt'):
        raw = file.read_bytes()
        receipts[sha256(raw).hexdigest()] = raw.decode()
    certified = exclusions(root)
    complete = True
    if not records_only:
        for difference, table in enumerate(TRIANGLES, 1):
            assert digest(root / 'involutive-neighbors' / f'order29-triangle-edges-{difference}.bin') == table
    cover = (root / 'FIXED-Q8-ORDER29-TRIANGLE-COVER-VERIFY.txt').read_text()
    assert 'Verified all nonreflective profiles have a covered triangle.' in cover
    bridge = root / 'FIXED-Q8-ORDER29-TRIANGLE-BRIDGE-INDEPENDENT.txt'
    assert bridge.read_text().endswith('Exact fixed-Gram triangle bridge complete.\n')
    short = root / 'FIXED-Q8-SIGNED7-SHORT-TORUS-EXCLUSION.txt'
    assert short.read_text().endswith('Both short signed-seven torus orbit sets are completely excluded.\n')
    print('Fixed Gram bridge',digest(bridge),bridge.name)
    print('All short signed-seven orbits excluded',digest(short),short.name)
    for side in (0, 1):
        if not records_only:
            assert digest(root / 'involutive-neighbors' / f'shell-{side}-5.sobj') == FIVE[side]
        exports, shell_closed = inventories(root, side, receipts, check_arrays)
        complete &= shell_closed
        for difference in (1, 2):
            path = root / f'FIXED-Q8-ORDER29-SAME-SIGN-5-5-S{side}-D{difference}.txt'
            assert path.read_text().endswith('Whole signed-five and signed-five pair case excluded.\n')
            print('Signed-five pair exclusion', side, difference, digest(path), path.name)
            pairs = [(FIVE[side], block) for block in exports]
            pairs.extend((exports[i], exports[j]) for i, j in product(range(len(exports)), repeat=2) if i >= j)
            for first, second in pairs:
                records = certified.get((side, difference, first, second), [])
                missing = gaps(records)
                for start, stop, name, source in sorted(records):
                    print('Verified residue interval', side, difference, first, second, start, stop, source, name)
                if missing:
                    complete = False
                    print('Pending residue intervals', side, difference, first, second, missing)
    print('Triangle join coverage complete.' if complete else 'Triangle join coverage pending.',flush=True)
    return complete

