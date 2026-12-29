"""Count the signed energy and moving classes of the fixed L112.15 norm-six shell."""
from hashlib import file_digest
from pathlib import Path

import numpy as np
from sage.all import GF, ZZ, load

HERE = Path(__file__).resolve().parent


def main():
    base = HERE/'involutive-neighbors/fixed-coordinates-0-6'
    B,_,_,count,checksum = load(str(base.with_suffix('.basis.sobj')))
    datafile = base.with_suffix('.bin')
    with datafile.open('rb') as stream:
        assert file_digest(stream,'sha256').hexdigest()==checksum
    assert datafile.stat().st_size==64*count
    rows = np.memmap(datafile,dtype='<i2',mode='r',shape=(count,32))
    F0,F1,W0,W1,_,_,_,_ = load(str(HERE/'involutive-neighbors/glue.sobj'))
    transform = (2*B*W0.stack(W1).inverse()).change_ring(ZZ)
    parts = [transform[:,:56],transform[:,56:]]
    plus = (parts[0]*F0*parts[0].transpose()/3).change_ring(ZZ)
    minus = (parts[1]*F1*parts[1].transpose()/3).change_ring(ZZ)
    _,G,_,_ = load(str(HERE/'involutive-neighbors/neighbor-0.sobj'))
    assert plus+minus==2*B*G*B.transpose()/3
    assert 32**2*2**30*max(abs(x) for x in plus.list())<2**63

    encodings=[]
    for D in parts:
        mod = D.change_ring(GF(3))
        pivots = list(mod.pivots())
        assert len(pivots)==16
        encodings.append(np.asarray(mod[:,pivots].change_ring(ZZ).rows(),dtype=np.int64))
    coefficients = 3**np.arange(16,dtype=np.int64)
    occurrence = [np.zeros(3**16,dtype=bool) for _ in parts]
    counts = np.zeros(13,dtype=np.int64)
    P = np.asarray(plus.rows(),dtype=np.int64)
    for start in range(0,count,131072):
        batch = rows[start:start+131072].astype(np.int64)
        e = ((batch@P)*batch).sum(axis=1)
        assert np.all((0<=e)&(e<=12))
        counts += np.bincount(e,minlength=13)
        for E,q in zip(encodings,occurrence):
            code = (((batch%3)@E)%3)@coefficients
            q[code] = True
    print('Input SHA-256:',checksum,flush=True)
    print('All orbit representatives:',count,flush=True)
    print('counts by positive fixed norm, in the tripled scale:',
          list(enumerate(map(int,counts))),flush=True)
    print('Distinct moving classes modulo 3:',[int(np.count_nonzero(q)) for q in occurrence],flush=True)
    assert int(counts.sum())==count

if __name__=='__main__':
    main()
