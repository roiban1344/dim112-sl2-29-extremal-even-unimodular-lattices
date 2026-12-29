"""Find additional exact norm-five candidates for the two fixed forms."""

from pathlib import Path
import sys

from fpylll import Enumeration, EnumerationError, EvaluatorStrategy, GSO, IntegerMatrix, Pruning
from sage.all import ZZ, load, matrix, save

from involutive_neighbor_check import reduce
from involutive_order3_fibers import normalized


def main(side, pass_id, target):
    F = load('involutive-neighbors/glue.sobj')[side]
    B = load(f'involutive-neighbors/exact-four-{side}/change.sobj')
    D = B*F*B.transpose()
    n = D.nrows()
    if pass_id:
        import random
        sequence = list(range(n))
        random.Random(1000*side+pass_id).shuffle(sequence)
        permuted = D[sequence,sequence]
        U,D = reduce(permuted,27)
        B = U*B[sequence,:]
    assert abs(B.det()) == 1 and B*F*B.transpose() == D
    fs = IntegerMatrix.from_matrix(D.rows())
    gso = GSO.Mat(fs,gram=True,float_type='long double')
    assert gso.update_gso()
    R = [gso.get_r(i,i) for i in range(n)]
    cut = 5.0000001
    coeff = Pruning.run(cut,2**21,[R],target,float_type='double').coefficients
    visitor = Enumeration(gso,nr_solutions=100000,
                          strategy=EvaluatorStrategy.FIRST_N_SOLUTIONS)
    try:
        raw = visitor.enumerate(0,n,cut,0,pruning=coeff)
    except EnumerationError:
        raw = []
    candidates = set()
    for _,coords in raw:
        v = matrix(ZZ,[[round(x) for x in coords]])
        assert all(c==a for c,a in zip(v.list(),coords))
        u = v*B
        q = (u*F*u.transpose())[0,0]
        assert q in (4,5)
        if q==5:
            candidates.add(normalized(u.list()))
    path = Path(f'involutive-neighbors/signed-five-probe-{side}-{pass_id}.sobj')
    staged = path.with_name(path.stem+'.partial.sobj')
    save([matrix(ZZ,[v]) for v in sorted(candidates)],str(staged))
    staged.replace(path)
    print('Exact candidates up to sign:',len(candidates),
          'from pruned search, no completeness claim',flush=True)
    print('Pruning target:',target,'diagnostic nodes:',visitor.get_nodes(),flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]) if len(sys.argv)>3 else 0.017)
