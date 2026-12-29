"""Select low-weight signatures to cover the exact order-29 parity profiles."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from pathlib import Path


@cache
def orbit(signature):
    current = signature
    result = []
    for _ in range(14):
        result.append(current)
        rotated = 0
        for j in range(1,15):
            if (current >> (j-1)) & 1:
                k = 2*j % 29
                rotated |= 1 << (min(k,29-k)-1)
        current = rotated
    assert current == signature
    return tuple(result)


def accepted(path,syndrome,torus):
    """Read the certified cover and verify the action on numbered pairs."""
    columns = [tuple(c) for c in syndrome.columns()]
    image = [columns.index(tuple(c)) + 1 for c in (torus*syndrome).columns()]
    assert syndrome.ncols() == syndrome.rank() == len(set(columns)) == 14
    for a in range(1,29):
        if image == [min(a*j%29,29-a*j%29) for j in range(1,15)]:
            break
    else:
        raise AssertionError('The marked torus did not act by dilation on the fourteen pairs')
    reduced = [int(s) for s in path.read_text().splitlines()]
    assert reduced == sorted(set(reduced))
    assert all(s == min(orbit(s)) and s.bit_count() in (1,3,5,7) for s in reduced)
    return {s for key in reduced for s in orbit(key)},a


def select(source,destination,nonsquare):
    hard = {}
    occurrences = defaultdict(set)
    added = (1,3,5,7) if nonsquare else (7,)
    initial = (1,3) if nonsquare else (1,3,5)
    base = {min(orbit(s)) for s in range(1 << 14) if s.bit_count() in initial}
    for line in source.read_text().splitlines():
        value,*signatures = line.split()
        pattern = int(value,16)
        row = tuple(map(int,signatures))
        assert pattern not in hard and row and len(row) == len(set(row))
        assert all(s.bit_count() in added and s == min(orbit(s)) for s in row)
        if base.intersection(row):
            continue
        hard[pattern] = row
        for s in row:
            occurrences[s].add(pattern)
    if not nonsquare:
        assert len(hard) == 34929

    uncovered = set(hard)
    chosen = []
    while uncovered:
        s, covered = max(occurrences.items(),key=lambda item: (len(item[1]),-item[0]))
        assert covered
        chosen.append(s)
        del occurrences[s]
        uncovered.difference_update(covered)
        for i in covered:
            for t in hard[i]:
                if t in occurrences:
                    occurrences[t].discard(i)

    selected = set(chosen)
    for s in reversed(chosen):
        if all(row_set - {s} for row in hard.values() if s in row
               for row_set in (selected.intersection(row),)):
            selected.remove(s)
    assert all(selected.intersection(row) for row in hard.values())
    allowed = sorted(base|selected)
    destination.write_text(''.join(f'{s}\n' for s in allowed))
    count = len({m for s in allowed for m in orbit(s)})
    print('Uncovered profiles after initial weights',len(hard),'additional classes',len(selected),
          'total signature classes',len(allowed),'allowed raw signatures',count,'of',1 << 13)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('source',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--nonsquare',action='store_true')
    args = parser.parse_args()
    select(args.source,args.output,args.nonsquare)
