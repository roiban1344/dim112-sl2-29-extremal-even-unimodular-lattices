"""Check a fixed signed shell of the marked L112.15 and its matching classes."""
from collections import Counter
from argparse import ArgumentParser
from pathlib import Path

from sage.all import GF, QQ, ZZ, identity_matrix, load, matrix, save

from involutive_neighbor_check import compile_enumerator, reduce, reduce_dual_ordered, run_enumerator

HERE = Path(__file__).resolve().parent


def key(v):
    data = tuple(v.list())
    return min(data, tuple(-x for x in data))


def main():
    parser=ArgumentParser()
    parser.add_argument('source',type=int)
    parser.add_argument('m',type=int)
    parser.add_argument('cutoff',type=int)
    parser.add_argument('mode',nargs='?',default='exact',
                        choices=('exact','listed','five-candidates','five-more'))
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int)
    parser.add_argument('--affine',action='store_true')
    parser.add_argument('--fast-affine',action='store_true')
    parser.add_argument('--dual-affine',action='store_true')
    parser.add_argument('--affine-block',type=int,default=24)
    parser.add_argument('--affine-basis',type=Path)
    parser.add_argument('--candidate-round',type=int,default=1)
    opts=parser.parse_args()
    source,m,cutoff=opts.source,opts.m,opts.cutoff
    assert source in (0, 1) and m in (4, 5, 6, 8) and cutoff in (6, 8)
    assert not (opts.fast_affine or opts.dual_affine) or opts.affine
    target = 1-source
    F0,F1,W0,W1,glue,A0,A1,T = load('involutive-neighbors/glue.sobj')
    form = [F0,F1]
    W = [W0,W1]
    mod29 = [A0,A1]
    N, NG, _, H = load('involutive-neighbors/neighbor-0.sobj')
    src_gram, target_gram = form[source], form[target]
    phi = [glue, glue.change_ring(GF(2)).inverse().change_ring(ZZ)]
    n = target_gram.nrows()
    I = identity_matrix(ZZ,n)
    exe = compile_enumerator(str(HERE/'build-orbit'))

    mode = opts.mode
    cache = HERE/'involutive-neighbors'/f'shell-{source}-{m}.sobj'
    if mode == 'listed':
        assert m == 4
        shell = load(str(HERE/'involutive-neighbors'/f'sign-0-{source}-four-candidates.sobj'))
        print('Verified candidates only; completeness of the source shell is separate:',
              len(shell), flush=True)
    elif mode in ('five-candidates','five-more'):
        assert m == 5
        stem = 'candidates' if mode == 'five-candidates' else 'more'
        suffix = '' if opts.candidate_round==1 else f'-{opts.candidate_round}'
        shell = load(str(HERE/'involutive-neighbors'/f'signed-five-{stem}-{source}{suffix}.sobj'))
        print('Verified norm-five candidates from the saved partial list:',len(shell),
              flush=True)
    elif cache.exists():
        shell = load(str(cache))
    else:
        result = run_enumerator(exe, src_gram.rows(), m, max_print=10**7)
        assert result['nodes'] > 0
        result_counts = Counter(q for _,q in result['vectors'])
        assert {q:2*k for q,k in result_counts.items()} == result['counts']
        shell = [matrix(ZZ,[v]) for v,q in result['vectors'] if q==m]
        print('Complete source shell searched:', result['counts'], 'nodes:',result['nodes'],flush=True)
        save(shell,str(cache))

    assert all((v*src_gram*v.transpose())[0,0]==m for v in shell)
    assert len({key(v) for v in shell}) == len(shell)
    if 2*m in (6,8):
        pure = [v for v in shell if (v*mod29[source])[0,0]%29 == 0]
        print('Pure vectors in H up to sign:',len(pure),flush=True)
        assert not pure, [(v*W[source]*N).list() for v in pure]
    unseen = {key(u) for u in shell}
    orbits = []
    for representative in sorted(unseen):
        if representative not in unseen:
            continue
        u = matrix(ZZ,[representative])
        orbits.append(u)
        v = u
        for _ in range(14):
            unseen.discard(key(v))
            v = v*T[source]
        assert v == -u
    assert not unseen
    print('Source orbits modulo sign and torus:',len(orbits), flush=True)
    stop = len(orbits) if opts.stop is None else opts.stop
    assert 0 <= opts.start <= stop <= len(orbits)

    a = mod29[target]
    j = next(i for i in range(n) if a[i,0]%29)
    inverse = ZZ(a[j,0]).inverse_mod(29)
    kernel = 2*I
    for i in range(n):
        if i!=j:
            kernel[i,j] = -2*((a[i,0]*inverse)%29)
    kernel[j,j] = 58
    assert abs(kernel.det()) == 29*2**n and all(x%29==0 for x in (kernel*a).list())
    if opts.affine:
        from involutive_order3_fibers import Fiber, compile_fiber
        gram=kernel*target_gram*kernel.transpose()
        reduce_basis = reduce_dual_ordered if opts.dual_affine else reduce
        if opts.affine_basis:
            reduction,original=load(str(opts.affine_basis))
            assert original==gram and abs(reduction.det())==1
            print('Loaded verified affine basis',opts.affine_basis,flush=True)
        else:
            reduction,_=reduce_basis(gram,opts.affine_block)
        if opts.fast_affine:
            from fiber_driver import compile_fast
            program = compile_fast()
        else:
            program = compile_fiber()
        fiber=Fiber(program,QQ(1)/3*target_gram,reduction*kernel,opts.fast_affine,16)

    nodes = 0
    checked = opts.start
    for u in orbits[opts.start:stop]:
        rhs = -(u*mod29[source])[0,0]%29
        residue2 = u*phi[source]%2
        rho = matrix(ZZ,residue2)
        correction = ((rhs-(rho*a)[0,0])*(2*a[j,0]).inverse_mod(29))%29
        rho[0,j] += 2*correction
        assert rho%2 == residue2 and (rho*a)[0,0]%29 == rhs
        bound = 2*cutoff-m
        assert bound > 0
        if opts.affine:
            vectors,visited=fiber.search(rho,bound)
            matches=((v.change_ring(ZZ),q) for v,q in vectors)
        else:
            matches,visited=enumerate_superlattice(kernel,rho,target_gram,bound,exe)
        nodes+=visited
        for z,q in matches:
            if m+q not in (12,16) or m+q>2*cutoff:
                continue
            if z%2 != residue2 or (z*a)[0,0]%29 != rhs:
                continue
            x = (u*W[source]+z*W[target])*N/2
            GRAM = N.inverse()*NG*N.inverse().transpose()
            assert (x*H.inverse()).denominator() == 1
            assert 2*(x*GRAM*x.transpose())[0,0] == m+q
            path = HERE/'L112.15-short-witness.txt'
            with path.open('a') as output:
                print('Gram-basis squared norm', (m+q)//2, file=output)
                print(' '.join(map(str, x.list())), file=output)
            print('Vector in L112.15:',x.list(),flush=True)
            raise RuntimeError('Short vector in L112.15')
        checked += 1
        print(f'Checked {checked}/{len(orbits)} residues; cumulative nodes {nodes}',flush=True)
    if opts.start == 0 and stop == len(orbits):
        print('All listed source orbits excluded.',flush=True)
    else:
        print(f'Requested orbit interval [{opts.start},{stop}) fully excluded.',flush=True)


def enumerate_superlattice(kernel,rho,target_gram,bound,exe):
    Hbig = kernel.stack(rho).hermite_form(include_zero_rows=False)
    D = Hbig*target_gram*Hbig.transpose()
    scale = ZZ(4 if all(x%4==0 for x in D.list()) else 2)
    D = (D/scale).change_ring(ZZ)
    U = D.LLL_gram()
    assert abs(U.det()) == 1
    B = U.transpose()*Hbig
    result = run_enumerator(exe,(U.transpose()*D*U).rows(),bound//scale,max_print=10**6)
    assert len(result['vectors'])*2 == sum(result['counts'].values())

    def matches():
        for coefficients,q in result['vectors']:
            v=matrix(ZZ,[coefficients])*B
            yield v,scale*q
            yield -v,scale*q
    return matches(),result['nodes']


if __name__=='__main__':
    main()
