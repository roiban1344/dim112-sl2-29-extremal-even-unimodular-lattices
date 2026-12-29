"""Independently check only the complete top-eight prefix tree of T116."""
from hashlib import sha256
from math import floor
from pathlib import Path
from struct import Struct
import json
import sys

def prefixes(path, bound, completed=0, narrower=None):
    raw = path.read_text().split()
    n = int(raw[0])
    assert n == 56 and len(raw) == 1+n*(n+1)//2
    r = [float.fromhex(s) for s in raw[1:n+1]]
    assert all(0 < x < 140 for x in r)
    flat = iter(map(float.fromhex, raw[n+1:]))
    mu = [tuple(next(flat) for _ in range(i)) for i in range(n)]
    suffix = [0]*n
    h = sha256()
    encode = Struct('<8q').pack
    count = 0
    visits = 0
    reduced_hash=sha256()
    reduced_count=0
    reduced_completed=0

    def walk(k, partial, zero):
        nonlocal count, visits, reduced_count, reduced_completed
        c = 0.0
        for j in range(n-1,k,-1):
            c -= mu[j][k]*suffix[j]
        positive = abs(c)
        whole = floor(positive)
        nearest = whole+(positive-whole>=0.5)
        if c<0:
            nearest=-nearest
        assert not zero or nearest==0
        direction = 1 if c>=nearest else -1
        index=0
        while True:
            if zero:
                y = index
            elif index % 2:
                y = nearest+direction*((index+1)//2)
            else:
                y = nearest-direction*(index//2)
            visits += 1
            d = y-c
            partial_new = partial+d*d*r[k]
            if partial_new>bound:
                break
            suffix[k]=y
            if k==48:
                packed=encode(*suffix[48:][::-1])
                h.update(packed)
                if narrower is not None and partial_new<=narrower:
                    reduced_hash.update(packed)
                    reduced_count+=1
                    reduced_completed+=int(count<completed)
                count += 1
            else:
                walk(k-1,partial_new,zero and y==0)
            index += 1
    walk(n-1,0.0,True)
    if narrower is not None:
        return ((count,visits,h.hexdigest()),
                (reduced_count,reduced_completed,reduced_hash.hexdigest()))
    return count,visits,h.hexdigest()

def main():
    root = Path(sys.argv[1])
    n,visits,h = prefixes(root/'inputs/gso-T116.txt',116.5)
    print('Independent tree:',n,'prefixes;',visits,'visited nodes;',h,flush=True)
    assert n==654262 and visits==1169731
    for j in range(4):
        p=json.loads((root/f'rerun/T116/T116-progress-{j}of4.json').read_text())
        assert p['state']=='finished' and p['prefix_sha256']==h
        assert p['done_prefix_index']==p['total_prefixes']==n
        log=(root/f'rerun/logs/t116-{j}.log').read_text()
        assert 'resume 0' in log and f'prefix_sha256 {h}' in log
        print('Completed partition',j, 'matches',flush=True)
if __name__=='__main__':
    main()
