"""Use exact pair identities for the 29 equal order-seven projections of L112.15."""
from argparse import ArgumentParser
from math import isqrt
from pathlib import Path

from sage.all import GF, ZZ, block_matrix, gcd, identity_matrix, load, matrix, save

from check_inputs import load_matrix
from involutive_order3_fibers import compile_fiber, left_coordinates
from involutive_neighbor_check import run_enumerator


def affine_intersection(K, move, fixed, metric, equations, budget, desired=None,
                        extra_form=None, extra_lengths=None):
    """Intersect one signed moving coset with the actual integer pair equalities."""
    point=(move+fixed).change_ring(ZZ)
    D=(K*equations).change_ring(ZZ)
    right=-point*equations
    if desired is not None:
        right+=desired
    right=right.change_ring(ZZ)
    extended_budget=budget
    if extra_form is not None:
        allowed={n for n in extra_lengths if n>=0}
        if not allowed:
            return [],'pair-norm'
        extended_budget+=max(allowed)

    def energy(v):
        value=(v*metric*v.transpose())[0,0]
        if extra_form is not None:
            value+=((v+fixed)*extra_form*(v+fixed).transpose())[0,0]
        return value

    def moment(v):
        result=metric*v.transpose()
        if extra_form is not None:
            result+=extra_form*(v+fixed).transpose()
        return result

    def check(v):
        p=(v*metric*v.transpose())[0,0]
        if extra_form is not None and ((v+fixed)*extra_form*(v+fixed).transpose())[0,0] not in allowed:
            return None
        return (v,p) if p<=budget else None
    divisors=[]
    for j in range(D.ncols()):
        multiple=gcd(D.column(j).list())
        if (multiple and right[0,j]%multiple) or (not multiple and right[0,j]):
            return [],'column'
        divisors.append(multiple or 1)
    if D.is_zero() and extra_form is None:
        # Delegate the unchanged affine problem to the original visitor.
        return None,'unrestricted'
    restricted=K
    if not D.is_zero():
        D=matrix(ZZ,[[(v//m) for v,m in zip(row,divisors)] for row in D.rows()])
        right=matrix(ZZ,[[v//m for v,m in zip(right.row(0),divisors)]])
        for p in (29,7,2,3,5):
            finite=GF(p)
            local=D.change_ring(finite)
            if local.stack(right.change_ring(finite)).rank()>local.rank():
                return [],f'mod-{p}'
        H,U=D.hermite_form(transformation=True)
        rank=D.rank()
        assert U*D==H and abs(U.det())==1 and H[rank:,:].is_zero()
        basis=H[:rank,:]
        coeff=left_coordinates(basis)(right)
        if coeff.denominator()!=1 or coeff*basis!=right:
            return [],'integer'
        displacement=(coeff*U[:rank,:]*K).change_ring(ZZ)
        move+=displacement
        restricted=U[rank:,:]*K
    assert restricted*equations==0 and (move+fixed)*equations==(
        desired if desired is not None else 0)
    shape=metric if extra_form is None else metric+extra_form
    gram=(restricted*shape*restricted.transpose()).change_ring(ZZ)
    if not gram.nrows():
        point=check(move)
        return ([point] if point is not None else []),'point'
    col=restricted*moment(move)
    centre=col.transpose()*gram.inverse()
    p=energy(move)
    if p-(centre*col)[0,0]>extended_budget:
        return [],'continuous'
    change=gram.LLL_gram().transpose()
    assert abs(change.det())==1
    gram=change*gram*change.transpose()
    restricted=change*restricted
    reduced_centre=centre*change.inverse()
    adjust=matrix(ZZ,[[-x.round() for x in reduced_centre.row(0)]])
    move+=adjust*restricted
    col=(restricted*moment(move)).change_ring(ZZ)
    norm=ZZ(energy(move))
    augmented=block_matrix(ZZ,[[gram,col],[col.transpose(),matrix(ZZ,[[norm+1]])]])
    largest=max(map(abs,augmented.list()))
    coordinate=isqrt(int(((extended_budget+1)*max(augmented.inverse().diagonal())).ceil()))+2
    assert largest<2**63 and coordinate<=2**20
    assert augmented.nrows()**2*(2**20)**2*largest<2**126
    result=run_enumerator(compile_fiber(2**20),augmented.rows(),extended_budget+1,max_print=100000)
    matches=[]
    for vector,q in result['vectors']:
        assert vector[-1]==1
        candidate=move+matrix(ZZ,[vector[:-1]])*restricted
        assert ((candidate+fixed)*equations)==(desired if desired is not None else 0)
        assert energy(candidate)==q-1
        hit=check(candidate)
        if hit is not None:
            matches.append(hit)
    assert sum(result['counts'].values())==2*len(result['vectors'])
    return matches,'enumerated'


def main(package):
    folder=package/'lattices/L112.15'
    raw=load_matrix(folder/'generators.txt')
    a,b=raw[:112],raw[112:]
    c=a*b.inverse().change_ring(ZZ)*a*b
    N,G,_,_=load('involutive-neighbors/neighbor-0.sobj')
    _,_,W0,W1,*_=load('involutive-neighbors/glue.sobj')
    T,_=load('involutive-neighbors/order7-projection-structure.sobj')
    C=(N*c*N.inverse()).change_ring(ZZ)
    Ci=C.inverse().change_ring(ZZ)
    _,J,_=load('quaternion-split.sobj')
    J=(N*J*N.inverse()).change_ring(ZZ)
    assert W0*J==W0 and W1*J==-W1 and C*J*C==J and J*T==T*J
    I=identity_matrix(ZZ,112)
    assert C**29==I
    p=T
    q=T
    matrices=[]
    for k in range(1,15):
        p=C*p*Ci
        q=Ci*q*C
        form=(p-q)*G
        assert form.is_symmetric() and (W0*form*W0.transpose()).is_zero()
        assert (W1*form*W1.transpose()).is_zero()
        mixed=(W0*form*W1.transpose()/2).change_ring(ZZ)
        assert 2*mixed==W0*form*W1.transpose()
        matrices.append(mixed)
        print('Order-seven opposite-index pair',k,'cross rank',mixed.rank(),flush=True)
    save(matrices,'involutive-neighbors/order7-flat-pair-forms.sobj')
    print('Verified fourteen exact integral mixed identities for a flat orbit.',flush=True)


if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('package',type=Path)
    main(ap.parse_args().package)
