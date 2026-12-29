"""Check averages on the two Borel orbits of 3-projections for L112.15."""
from pathlib import Path
import sys
from sage.all import ZZ, identity_matrix, kronecker, load
from check_inputs import load_matrix

def main():
    folder = Path(sys.argv[1])/'lattices/L112.15'
    generators = load_matrix(folder/'generators.txt')
    A,B = generators[:112],generators[112:]
    C = A*B.inverse().change_ring(ZZ)*A*B
    S = load_matrix(folder/'sqrt5.txt')
    N,NG,_,H = load('involutive-neighbors/neighbor-0.sobj')
    A,C = [(N*g*N.inverse()).change_ring(ZZ) for g in (A,C)]
    Ai,Ci = A.inverse().change_ring(ZZ),C.inverse().change_ring(ZZ)
    I=identity_matrix(ZZ,112)
    gauss=0*I
    power=I
    for k in range(1,29):
        power=power*C
        gauss+=kronecker(k,29)*power
    S=(N*S*N.inverse()).change_ring(ZZ)
    assert gauss**2==29*I and gauss*NG==NG*gauss.transpose()
    assert S**2==5*I and S*gauss==gauss*S
    assert all(v%2==0 for v in (I+gauss).list())
    for r,(T,_,_) in enumerate(load('involutive-neighbors/order3.sobj')):
        M=0*I
        for _ in range(7):
            M+=T
            T=A*T*Ai
        half=0*I
        for _ in range(29):
            half+=M
            M=C*M*Ci
        Q = half-174*I
        assert Q*Q == 145*I and Q*NG==NG*Q.transpose()
        print(r,'Gauss identity',Q==S*gauss,Q==-S*gauss,flush=True)
        for a,b in [(1,203),(8,6*203),(3,2*203)]:
            test=(b*I-a*half)*NG
            assert test.is_symmetric()
            print(r,a,b,'positive definite',test.is_positive_definite(),flush=True)
        print(r,'characteristic polynomial factors',half.charpoly().factor(),flush=True)

if __name__=='__main__':
    main()
