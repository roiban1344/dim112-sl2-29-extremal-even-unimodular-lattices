"""Fixed-matrix checks for the two signs of an involutive neighbor."""

from pathlib import Path
import sys

from fpylll import BKZ, GSO, LLL, IntegerMatrix
from sage.all import ZZ, load, matrix, save

directory=Path(__file__).resolve().parent
sys.path.insert(0,str(directory.parents[1]/'L112.01/code'))
from lib.enumerate import compile_enumerator, run_enumerator


def reduce(F,block):
    n=F.nrows()
    data=IntegerMatrix.from_matrix([[int(x) for x in row] for row in F])
    change=IntegerMatrix.identity(n)
    metric=GSO.Mat(data,U=change,gram=True,float_type='long double')
    metric.update_gso()
    lll=LLL.Reduction(metric)
    lll()
    BKZ.Reduction(metric,lll,BKZ.Param(block,max_loops=6))()
    T=matrix(ZZ,[[change[i,j] for j in range(n)] for i in range(n)])
    assert abs(T.det())==1
    D=T*F*T.transpose()
    assert D==matrix(ZZ,[[data[i,j] for j in range(n)] for i in range(n)])
    return T,D


def reduce_dual_ordered(F,block):
    """Use a reduced dual flag for the fixed signed affine enumerations."""
    inverse = F.inverse()
    denominator = inverse.denominator()
    dual, reduced = reduce((denominator*inverse).change_ring(ZZ),block)
    n = F.nrows()
    reverse = matrix(ZZ,n,n,lambda i,j:int(i+j==n-1))
    change = reverse*dual.inverse().transpose().change_ring(ZZ)
    gram = change*F*change.transpose()
    assert abs(change.det())==1
    assert denominator*gram.inverse()==reverse*reduced*reverse
    return change,gram


def main():
    N,NG,signs,H0=load(sys.argv[1])
    sign=int(sys.argv[2])
    cutoff=int(sys.argv[3])
    dst=Path(sys.argv[4])
    if dst.exists():
        F,W=load(str(dst))
    else:
        initial,V=signs[sign]
        T,F=reduce(initial,20)
        W=T*V
        assert 2*F==W*NG*W.transpose()
        save((F,W),str(dst))
    print(f'Sign {sign}: minimum diagonal {min(F.diagonal())}',flush=True)
    exe=compile_enumerator(str(directory/'build-orbit'))
    result=run_enumerator(exe,F.rows(),cutoff,max_print=10)
    print(result,flush=True)
    for v,m in result['vectors']:
        if m<=4:
            x=matrix(ZZ,[v])*W*N
            y=x*H0.inverse()
            print(f'Pure norm {2*m} in neighbor, belongs to selected sublattice: {y.denominator()==1}',flush=True)

if __name__=='__main__':
    main()
