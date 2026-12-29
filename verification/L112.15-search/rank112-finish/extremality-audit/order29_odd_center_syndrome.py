"""Prepare the seven-mismatch filter at an odd order-29 center."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from sage.all import ZZ, save

from order29_reflection_parity import main as reflection
from signed_seven_inventory_phase import sources
from signed_six_from_five import packed


ROOT = Path('involutive-neighbors')


def main(package,side):
    forms,torus = reflection(package,side,True)
    binary = forms.base_ring()
    transformed = torus.change_ring(binary)*forms
    assert set(map(tuple,transformed.columns()))==set(map(tuple,forms.columns()))
    assert len(set(map(tuple,forms.columns())))==14
    data = np.asarray(forms.change_ring(ZZ).rows(),dtype=np.int64)
    five,*_ = sources(side)
    sizes = np.count_nonzero((five@data)%2,axis=1)
    assert np.all(sizes%2==1)
    weights,counts = np.unique(sizes,return_counts=True)
    print('Fixed signed-five orbit mismatch histogram',side,
          dict(zip(map(int,weights),map(int,counts))),'covered by at most seven',
          int(np.count_nonzero(sizes<=7)),flush=True)
    path = ROOT/f'order29-odd-center-syndrome-{side}.sobj'
    save(forms,str(path))
    for phase in (0,1,2,3):
        files = sorted(ROOT.glob(f'signed-seven-compact-{side}-phase{phase}-*.npz'))
        if not files:
            break
        with np.load(files[0],allow_pickle=False) as source:
            saved = source['key']
        # The code acts linearly on the ordinary binary coordinate bits. The
        # torus only permutes these fourteen tests, so stored orbit keys suffice.
        masks = packed(data.T)
        table = np.asarray([int(i).bit_count()%2 for i in range(256)],dtype=np.uint8)
        hist = np.zeros(15,dtype=np.int64)
        for lo in range(0,len(saved),32768):
            totals = np.zeros(min(32768,len(saved)-lo),dtype=np.uint8)
            for mask in masks:
                masked = saved[lo:lo+32768]&mask
                parity = table[(masked&255).astype(np.intp)].copy()
                for offset in range(8,56,8):
                    parity ^= table[((masked>>np.uint64(offset))&255).astype(np.intp)]
                totals += parity
            hist += np.bincount(totals,minlength=15)
        assert not any(hist[::2])
        print('Signed-seven file sample',files[0].name,'covered by at most seven',int(sum(hist[:8])),
              'of',len(saved),flush=True)


if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('package',type=Path)
    p.add_argument('side',type=int,choices=(0,1))
    args = p.parse_args()
    main(args.package,args.side)
