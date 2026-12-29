"""Complete more of the fixed signed-seven shell using integral unit actions."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from sage.all import ZZ, identity_matrix, load

from check_inputs import load_matrix
from involutive_order3_fibers import left_coordinates
from signed_eight_four_six_match import checksum
from signed_orbit_keys import compile_keys
from signed_seven_inventory_phase import sources
from signed_six_from_five import packed


ROOT = Path('involutive-neighbors')


def run(package,side,base,supplement,output):
    folder = package/'lattices'/'L112.15'
    matrices = load_matrix(folder/'generators.txt')
    A,B = matrices[:112],matrices[112:]
    S = load_matrix(folder/'sqrt5.txt')
    N,*_ = load(str(ROOT/'neighbor-0.sobj'))
    C = N*A*B.inverse()*A*B*N.inverse()
    marked = N*S*N.inverse()
    F0,F1,W0,W1,*_ = load(str(ROOT/'glue.sobj'))
    W = (W0,W1)[side]
    coords = left_coordinates(W)
    I = identity_matrix(ZZ,56)
    unit = coords(W*(1+marked)/2).change_ring(ZZ)
    assert unit*W == W*(1+marked)/2 and unit**2 == unit+I
    five,six,form,T,_ = sources(side)
    metric = form.astype(float)
    action = compile_keys(np.asarray((T%2).rows(),dtype=np.int64))
    bare_roots = np.asarray([v.list() for v in load(str(ROOT/f'sign-0-{side}-four-candidates.sobj'))],dtype=np.int64)
    known = []
    for stem in (base,supplement):
        metadata = json.loads(stem.with_suffix('.json').read_text())
        path = stem.with_suffix('.npy')
        assert metadata['sign'] == side and checksum(path) == metadata['array_sha256']
        inventory = np.load(path,mmap_mode='r')[:metadata['rows']]
        for lo in range(0,len(inventory),65536):
            known.append(action(packed(inventory[lo:lo+65536])))
    keys = np.sort(np.concatenate(known))
    assert len(keys)>0 and np.all(keys[1:]>keys[:-1])
    F = (F0,F1)[side]
    assert unit*F == F*unit.transpose() and unit*T == T*unit
    transformations = [('golden',unit,1),('golden inverse',unit.inverse(),1)]
    for k in (1,2):
        transfer = C**k+C**(-k)
        M = coords(W*transfer).change_ring(ZZ)
        assert M*W == W*transfer and abs(M.det()) == 1 and M*T**7 == T**7*M
        assert M*F == F*M.transpose()
        transformations.extend(((f'cyclotomic {k}',M,7),(f'cyclotomic inverse {k}',M.inverse(),7)))
    addition = {}
    assert not output.exists()
    for name,M,phases in transformations:
        for j in range(phases):
            R = np.asarray((T**j*M).change_ring(ZZ).rows(),dtype=np.int64)
            for points in (bare_roots,five,six):
                h0 = int(np.abs(points).max())
                assert 56*h0*int(np.abs(R).max()) < 2**53
                for lo in range(0,len(points),32768):
                    block = points[lo:lo+32768].astype(float)@R.astype(float)
                    height = int(np.abs(block).max(initial=0))
                    assert 56**2*height**2*int(np.abs(form).max()) < 2**53
                    keep = ((block@metric)*block).sum(axis=1) == 7
                    found = block[keep].astype(np.int64)
                    labels = action(packed(found))
                    at = np.searchsorted(keys,labels)
                    outside = np.flatnonzero((at==len(keys))|(keys[np.minimum(at,len(keys)-1)]!=labels))
                    for i in outside:
                        v = found[i]
                        assert int(np.abs(v).max()) < 2**15 and (v@form)@v == 7
                        addition.setdefault(int(labels[i]),v.astype(np.int16))
            print('Verified signed unit transport',side,name,j,'new orbits',len(addition),flush=True)
    result = np.asarray(sorted(addition),dtype=np.uint64)
    rows = np.asarray([addition[int(key)] for key in result],dtype=np.int16).reshape(-1,56)
    stage = output.with_suffix('.next.npz')
    np.savez(stage,key=result,coords=rows)
    stage.replace(output)
    print('Signed-seven unit supplement',side,len(result),checksum(output),flush=True)


if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('package',type=Path)
    p.add_argument('side',type=int,choices=(0,1))
    p.add_argument('base',type=Path)
    p.add_argument('supplement',type=Path)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    run(a.package,a.side,a.base,a.supplement,a.output)
