"""Recover further fixed signed-seven orbits by additions of norm-four vectors."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from sage.all import load

from signed_eight_four_six_match import checksum
from signed_orbit_keys import compile_keys
from signed_seven_inventory_phase import sources
from signed_six_from_five import packed, permutation


ROOT = Path('involutive-neighbors')


def main(side,export,start,stop,output,seed_start,seed_count,suffixes,supplements):
    metadata = json.loads(export.with_suffix('.json').read_text())
    file = export.with_suffix('.npy')
    assert metadata['sign'] == side and checksum(file) == metadata['array_sha256']
    source = np.load(file,mmap_mode='r')[:metadata['rows']]
    stop = len(source) if stop is None else stop
    assert 0 <= start < stop <= len(source) and not output.exists()
    f0,f1,*_,actions = load(str(ROOT/'glue.sobj'))
    T = actions[side]
    metric = np.asarray((f0,f1)[side].rows(),dtype=np.int64)
    if seed_count:
        _,six,_,T,digests = sources(side)
        sampler = np.random.default_rng(592021+side)
        seed = six[sampler.permutation(len(six))[seed_start:seed_start+seed_count]]
        assert len(seed) == seed_count
        rotations = [np.asarray((T**j).rows(),dtype=np.int64) for j in range(14)]
        assert 56*int(np.abs(seed).max())*max(int(np.abs(P).max()) for P in rotations) < 2**62
        roots = np.concatenate([seed@P for P in rotations])
        radius,required = 6,3
        digest = digests[1]
        print('Signed-six seed orbit slice',seed_start,seed_start+seed_count,flush=True)
    else:
        path = ROOT/f'sign-0-{side}-four-candidates.sobj'
        roots = np.asarray([v.list() for v in load(str(path))],dtype=np.int64)
        assert len(roots) == (56,84)[side]
        radius,required = 4,2
        digest = checksum(path)
    assert 56**2*int(np.abs(roots).max())**2*int(np.abs(metric).max()) < 2**62
    assert np.all(((roots@metric)*roots).sum(axis=1) == radius)
    canonical = compile_keys(np.asarray((T%2).rows(),dtype=np.int64))
    known = []
    inventories = [source]
    for prefix in suffixes:
        meta = json.loads(prefix.with_suffix('.json').read_text())
        absolute = prefix.with_suffix('.npy')
        assert meta['sign'] == side and checksum(absolute) == meta['array_sha256']
        inventories.append(np.load(absolute,mmap_mode='r')[:meta['rows']])
    for rows in inventories:
        for lo in range(0,len(rows),65536):
            known.append(canonical(packed(rows[lo:lo+65536])))
    forbidden = np.sort(np.concatenate(known))
    assert np.all(forbidden[1:] > forbidden[:-1])
    short = permutation(np.asarray(((T**4)%2).rows(),dtype=np.int64))
    previous = []
    for path in supplements:
        with np.load(path,allow_pickle=False) as data:
            points,keys = data['coords'].astype(np.int64),data['key']
            assert len(points) == len(keys)
            if len(keys):
                assert 56**2*int(np.abs(points).max())**2*int(np.abs(metric).max()) < 2**62
                assert np.all(((points@metric)*points).sum(axis=1) == 7)
                assert np.array_equal(canonical(packed(points)),keys)
                previous.append(keys[short(keys)!=keys])
        print('Verified previously recovered additional keys',path,checksum(path),flush=True)
    if previous:
        forbidden = np.union1d(forbidden,np.concatenate(previous))
    target = metadata['expected_long_orbits']
    assert len(forbidden) <= target
    print('Verified long source keys',len(forbidden),'signed seed norm',radius,'input SHA-256',digest,flush=True)
    dual = (roots@metric).astype(float)
    root_keys = packed(roots)
    added = {}
    checkpoint = output.with_suffix('.checkpoint.npz')
    assert not checkpoint.exists()
    for lo in range(start,stop,32768):
        hi = min(lo+32768,stop)
        coords = source[lo:hi].astype(np.int64)
        cap = int(np.abs(coords).max())+int(np.abs(roots).max())
        assert 56**2*cap**2*int(np.abs(metric).max()) < 2**53
        inner = coords.astype(float)@dual.T
        location,r = np.nonzero(np.abs(inner) == required)
        small = canonical(packed(coords)[location]^root_keys[r])
        at = np.searchsorted(forbidden,small)
        new = np.flatnonzero((at == len(forbidden)) | (forbidden[np.minimum(at,len(forbidden)-1)] != small))
        count_before = len(added)
        for i in new:
            key = int(small[i])
            if key in added:
                continue
            k,j = location[i],r[i]
            result = coords[k] - int(inner[k,j]//required)*roots[j]
            assert (result@metric)@result == 7 and int(np.abs(result).max()) < 2**15
            added[key] = result.astype(np.int16)
        if len(added) != count_before:
            keys = np.asarray(sorted(added),dtype=np.uint64)
            coordinates = np.asarray([added[int(key)] for key in keys],dtype=np.int16)
            temporary = checkpoint.with_suffix('.next.npz')
            np.savez(temporary,coords=coordinates,key=keys,array_sha256=metadata['array_sha256'],
                     root_sha256=digest,checked_through=hi)
            temporary.replace(checkpoint)
        print('Completed exact addition subinterval',lo,hi,'new representative count',len(added),flush=True)
        if len(added)+len(forbidden) >= target:
            current = np.asarray(list(added),dtype=np.uint64)
            recovered = len(forbidden)+np.count_nonzero(short(current)!=current)
            assert recovered <= target
            if recovered == target:
                print('Fixed target long-orbit count reached at source row',hi,flush=True)
                stop = hi
                break
    keys = np.asarray(sorted(added),dtype=np.uint64)
    coords = np.asarray([added[int(key)] for key in keys],dtype=np.int16).reshape(-1,56)
    staged = output.with_suffix('.next.npz')
    np.savez(staged,coords=coords,key=keys,array_sha256=metadata['array_sha256'],root_sha256=digest)
    staged.replace(output)
    print('Complete exact addition interval',start,stop,'new signed-seven orbits',len(keys),
          'output SHA-256',checksum(output),flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('side',type=int,choices=(0,1))
    parser.add_argument('export',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int)
    parser.add_argument('--six-seed-start',type=int,default=0)
    parser.add_argument('--six-seeds',type=int,default=0)
    parser.add_argument('--known-suffix',type=Path,nargs='*',default=[])
    parser.add_argument('--known-additions',type=Path,nargs='*',default=[])
    args = parser.parse_args()
    assert args.six_seed_start >= 0 and args.six_seeds >= 0
    main(args.side,args.export,args.start,args.stop,args.output,args.six_seed_start,args.six_seeds,
         args.known_suffix,args.known_additions)
