"""Export one verified integer representative per long signed-seven torus orbit."""
from argparse import ArgumentParser
from pathlib import Path
import json
import re

import numpy as np

from signed_eight_four_six_match import checksum
from signed_orbit_keys import compile_fresh_union, compile_keys
from signed_seven_inventory_phase import sources
from signed_six_from_five import packed, permutation


def records(receipt):
    rows = re.findall(r'^Exact input verified (\S+) ([a-f0-9]{64}) own keys (\d+) '
                      r'combined keys (\d+)$',receipt.read_text(),re.M)
    assert rows and len({name for name,*_ in rows}) == len(rows)
    return rows


def export(side,receipt,output,limit,prefix,prefix_receipt,progress,suffix_only):
    rows = records(receipt)
    rows = rows[:limit]
    total = int(rows[-1][3])
    final = output.with_suffix('.npy')
    source_receipt = output.with_suffix('.json')
    assert not final.exists() and not source_receipt.exists()
    staged = output.with_suffix('.next.npy')
    assert staged.exists() == bool(progress)
    five,six,form,torus,digests = sources(side)
    metric = form.astype(float)
    rolling = compile_fresh_union()
    canonical = compile_keys(np.asarray((torus%2).rows(),dtype=np.int64))
    stabilize = permutation(np.asarray(((torus**4)%2).rows(),dtype=np.int64))
    previous = json.loads(prefix.with_suffix('.json').read_text()) if prefix else None
    offset = previous.get('full_rows',previous['rows']) if suffix_only else 0
    assert 0 <= offset < total
    if progress:
        inventory = np.load(staged,mmap_mode='r+')
        assert inventory.shape == (total,56) and inventory.dtype == np.int8
    else:
        inventory = np.lib.format.open_memmap(staged,mode='w+',dtype=np.int8,shape=(total-offset,56))
    known = np.empty(0,dtype=np.uint64)
    position = 0
    prefix_sources = 0
    if prefix:
        array = prefix.with_suffix('.npy')
        assert previous['sign'] == side and checksum(array) == previous['array_sha256']
        assert suffix_only or not previous.get('prefix_rows',0)
        assert checksum(prefix_receipt) == previous['checked_receipt_sha256']
        prefix_sources = previous['sources']
        assert rows[:prefix_sources] == records(prefix_receipt)[:prefix_sources]
        old = np.load(array,mmap_mode='r')
        position = previous.get('full_rows',previous['rows'])
        assert 0 < previous['rows'] <= len(old) and position <= total and prefix_sources <= len(rows)
        if not suffix_only:
            inventory[:position] = old[:position]
        print('Reused verified signed-seven export prefix',array,position,
              previous['array_sha256'],flush=True)
    if progress:
        completed = re.findall(r'^Verified new integral signed-seven representatives through '
                               r'(\S+) count (\d+)$',progress.read_text(),re.M)
        prefix_sources = len(completed)
        assert 0 < prefix_sources <= len(rows)
        assert [name for name,_ in completed] == [row[0] for row in rows[:prefix_sources]]
        position = int(completed[-1][1])
        assert 0 < position <= total
        print('Reused signed-seven export checkpoint',progress,position,'records',prefix_sources,flush=True)
    previous_phase = None
    for i,(name,digest,size,combined) in enumerate(rows):
        path = Path(name)
        assert checksum(path) == digest
        with np.load(path,allow_pickle=False) as record:
            keys = record['key']
            assert len(keys) == int(size)
            known,fresh = rolling(known,keys)
            assert len(known) == int(combined)
            if i < prefix_sources:
                if i+1 == prefix_sources:
                    assert len(known)-np.count_nonzero(stabilize(known)==known) == position
                    if progress:
                        check = []
                        for lo in range(0,position,65536):
                            selected = inventory[lo:min(lo+65536,position)].astype(np.int64)
                            k = canonical(packed(selected))
                            h = int(np.abs(selected).max())
                            assert 56**2*h**2*int(np.abs(form).max()) < 2**53
                            real = selected.astype(float)
                            assert np.all(((real@metric)*real).sum(axis=1) == 7)
                            check.append(k)
                        assert np.array_equal(np.sort(np.concatenate(check)),known[stabilize(known)!=known])
                        print('Rechecked every saved prefix representative in the fixed Gram.',flush=True)
                continue
            wanted = fresh & (stabilize(keys) != keys)
            if 'coords' in record:
                points = record['coords'][wanted].astype(np.int64)
            else:
                assert int(record['side']) == side and record['sha'].tolist() == digests
                phase = int(record['phase'])
                if phase != previous_phase:
                    P = np.asarray((torus**phase).rows(),dtype=np.int64)
                    assert 56*int(np.abs(six).max())*int(np.abs(P).max()) < 2**62
                    rotated = six@P
                    previous_phase = phase
                code = record['code'][wanted]
                a = (code>>np.uint64(20)).astype(np.int64)
                b = ((code>>np.uint64(1))&np.uint64(2**19-1)).astype(np.int64)
                sign = 1-2*(code&np.uint64(1)).astype(np.int64)
                assert np.all((0<=a)&(a<len(five))) and np.all((0<=b)&(b<len(six)))
                points = five[a]+sign[:,None]*rotated[b]
        keys = keys[wanted]
        for lo in range(0,len(points),65536):
            selected = points[lo:lo+65536]
            assert np.array_equal(canonical(packed(selected)),keys[lo:lo+len(selected)])
            h = int(np.abs(selected).max(initial=0))
            assert h < 128 and 56**2*h**2*int(np.abs(form).max()) < 2**53
            exact = selected.astype(float)
            assert np.all(((exact@metric)*exact).sum(axis=1) == 7)
            end = position+len(selected)
            inventory[position-offset:end-offset] = selected
            position = end
        print('Verified new integral signed-seven representatives through',name,
              'count',position,flush=True)
    inventory.flush()
    del inventory
    expected = ((502142720,502178560)[side]-16)//28
    assert position <= expected
    staged.replace(final)
    meta = {'sign':side,'rows':position-offset,'prefix_rows':offset,'full_rows':position,
            'expected_long_orbits':expected,'sources':len(rows),
            'checked_receipt_sha256':checksum(receipt),'array_sha256':checksum(final)}
    if prefix:
        meta['prefix_array_sha256'] = previous['array_sha256']
        meta['prefix_receipt_sha256'] = previous['checked_receipt_sha256']
    source_receipt.write_text(json.dumps(meta,indent=2)+'\n')
    print('Verified signed-seven export',json.dumps(meta),flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('side',type=int,choices=(0,1))
    parser.add_argument('receipt',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--limit-files',type=int)
    parser.add_argument('--prefix',type=Path)
    parser.add_argument('--prefix-receipt',type=Path)
    parser.add_argument('--resume-progress',type=Path)
    parser.add_argument('--suffix-only',action='store_true')
    args = parser.parse_args()
    assert args.limit_files is None or args.limit_files > 0
    assert bool(args.prefix) == bool(args.prefix_receipt)
    assert not args.resume_progress or not args.prefix
    assert not args.suffix_only or args.prefix
    export(args.side,args.receipt,args.output,args.limit_files,args.prefix,args.prefix_receipt,
           args.resume_progress,args.suffix_only)
