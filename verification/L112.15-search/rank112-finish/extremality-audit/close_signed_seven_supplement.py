"""Check the newest fixed negative norm-seven orbits against the norm-six shell."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from signed_eight_four_six_match import checksum
from signed_orbit_keys import compile_keys
from signed_seven_inventory_phase import sources
from signed_six_from_five import permutation


def packed(rows):
    result = np.zeros((len(rows),8),dtype=np.uint8)
    result[:,:7] = np.packbits(rows&1,axis=1,bitorder='little')
    return np.ascontiguousarray(result.view('<u8').ravel(),dtype=np.uint64)


def run(base,output):
    _,six,F,T,digests = sources(1)
    binary = np.asarray((T%2).rows(),dtype=np.int64)
    key = compile_keys(binary)
    short = permutation(np.asarray(((T**4)%2).rows(),dtype=np.int64))
    old = []
    prior = 0
    for number in range(1,4):
        stem = base/f'signed-seven-export-1-stage{number}'
        meta = json.loads(stem.with_suffix('.json').read_text())
        file = stem.with_suffix('.npy')
        assert meta['sign'] == 1 and meta.get('prefix_rows',0) == prior
        assert checksum(file) == meta['array_sha256']
        points = np.load(file,mmap_mode='r')[:meta['rows']]
        prior += len(points)
        assert prior == meta.get('full_rows',prior)
        for start in range(0,len(points),65536):
            old.append(key(packed(points[start:start+65536])))
        print('Verified input shell segment',number,len(points),meta['array_sha256'],flush=True)
    expected = meta['expected_long_orbits']
    assert expected == 17934948 and prior == expected-3
    old = np.sort(np.concatenate(old))
    assert len(old) == prior and np.all(old[:-1] < old[1:])
    left = points.astype(np.int64)
    assert np.all(((left@F)*left).sum(axis=1) == 7)
    left_keys = packed(left)
    left_products = (left@F).astype(float)
    assert not output.exists()
    found = {}
    for phase in range(14):
        transform = np.asarray((T**phase).rows(),dtype=np.int64)
        assert 56*int(np.abs(six).max())*int(np.abs(transform).max()) < 2**62
        for start in range(0,len(six),4096):
            stop = min(start+4096,len(six))
            right = six[start:stop]@transform
            bound = int(np.abs(left_products).max())*int(np.abs(right).max())*56
            assert bound < 2**53
            products = left_products@right.astype(float).T
            a,b = np.nonzero(np.abs(products)==3)
            labels = key(left_keys[a]^packed(right)[b])
            at = np.searchsorted(old,labels)
            unknown = (short(labels)!=labels)&((at == len(old)) | (old[np.minimum(at,len(old)-1)] != labels))
            for index in np.flatnonzero(unknown):
                label = int(labels[index])
                x,y = int(a[index]),int(b[index])
                point = left[x]-int(products[x,y]//3)*right[y]
                assert (point@F)@point == 7 and key(packed(point[None,:]))[0] == label
                assert np.max(np.abs(point)) < 2**15
                found.setdefault(label,point.astype(np.int16))
            assert len(found) <= expected-prior
            print('Checked fixed suffix against signed-six interval',phase,start,stop,
                  'new long orbits',len(found),flush=True)
            if len(found) == expected-prior:
                break
        if len(found) == expected-prior:
            break
    keys = np.asarray(sorted(found),dtype=np.uint64)
    coords = np.asarray([found[int(label)] for label in keys],dtype=np.int16).reshape(-1,56)
    temporary = output.with_suffix('.next.npz')
    np.savez(temporary,coords=coords,key=keys,root_sha256=digests[1])
    temporary.replace(output)
    print('Fixed suffix transport result',len(found),checksum(output),flush=True)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('base',type=Path)
    parser.add_argument('output',type=Path)
    options = parser.parse_args()
    run(options.base,options.output)
