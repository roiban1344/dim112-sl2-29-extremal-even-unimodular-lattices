"""Assemble the fixed shadow counts and check known norm-five vectors."""

from hashlib import sha256
from pathlib import Path
import re
import sys

from sage.all import ZZ, identity_matrix, load, matrix, save

from involutive_order3_fibers import normalized


def main(side):
    base = Path('involutive-neighbors')
    F0,F1,W0,W1,_,_,_,_ = load(str(base/'glue.sobj'))
    F,W = (F0,W0) if side==0 else (F1,W1)
    D,_,_ = load(str(base/'order3.sobj'))[0]
    T = W.solve_left(W*D).change_ring(ZZ)
    R = 3*identity_matrix(ZZ,56)-T
    diagonal = matrix(ZZ,[F.diagonal()])
    c = (diagonal*F.inverse()).change_ring(ZZ)%2
    assert (c*F-diagonal)%2 == 0
    full_shadow = {}
    for variant in ('fix2','mov8'):
        source = base/f'shadow-three-four-{side}-{variant}.sobj'
        record = Path(f'INVOLUTIVE-SHADOW-THREE-{side}-'
                      f'{"FIX2" if variant=="fix2" else "MOV8-RESUME"}.txt')
        state = record.read_text().splitlines()[-1]
        m = re.fullmatch(r'Complete norm-four shadow .* side \d: (\d+) vectors\.',state)
        assert m is not None, state
        vectors = load(str(source))
        assert 2*len(vectors) == int(m[1])
        for v in vectors:
            assert (v-c/2).denominator() == 1 and (v*F*v.transpose())[0,0] == 4
            p = (v*R*F*v.transpose())[0,0]
            assert p==10 if variant=='fix2' else 6<=p<=8
            key = normalized((2*v).change_ring(ZZ).list())
            assert key not in full_shadow
            full_shadow[key] = v
        print(variant,len(vectors)*2,sha256(source.read_bytes()).hexdigest(),flush=True)
    B4 = 2*len(full_shadow)
    assert B4%28 == 0
    independent_source = base/f'shadow-moving-{side}-bound-18-hits.sobj'
    if independent_source.is_file():
        independent = load(str(independent_source))
        checked = {normalized((2*v).change_ring(ZZ).list()) for v,q in independent if q==4}
        assert checked <= full_shadow.keys()
        print('Cross-check against the independently collected order-seven part:',
              2*len(checked),flush=True)
    A5 = (60928 if side==0 else 61824) - 16*B4
    assert A5>0 and A5%28==0
    print('Exact B4, A5 =',B4,A5,flush=True)
    save(list(full_shadow.values()),str(base/f'shadow-three-four-{side}.sobj'))

    candidates = {}
    for path in sorted(base.glob(f'signed-five-*-{side}*.sobj')):
        if not re.fullmatch(fr'signed-five-(candidates|more)-{side}(-[0-9]+)?',path.stem):
            continue
        for v in load(str(path)):
            assert v.denominator() == 1 and (v*F*v.transpose())[0,0] == 5
            k = normalized(v.list())
            assert k not in candidates
            candidates[k] = v
        print(path.name,'verified running distinct count up to sign',len(candidates),
              'SHA-256',sha256(path.read_bytes()).hexdigest(),flush=True)
    assert 2*len(candidates) <= A5
    if 2*len(candidates) == A5:
        save(list(candidates.values()),str(base/f'shell-{side}-5.sobj'))
        print('Complete norm-five shell recovered.',flush=True)
    else:
        print('Missing norm-five vectors:',A5-2*len(candidates),flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]))
