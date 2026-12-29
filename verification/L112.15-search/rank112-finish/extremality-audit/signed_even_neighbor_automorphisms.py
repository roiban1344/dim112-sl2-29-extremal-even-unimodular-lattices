"""Compute the automorphism groups allowed by the certified signed four-shells."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations

from sage.all import GF, Graph, ZZ, identity_matrix, load, matrix


def root_graph(rows, gram):
    Pair=rows*gram*rows.transpose()
    root_count=rows.nrows()
    graph=Graph()
    graph.add_vertices(range(root_count))
    labels=defaultdict(list)
    next_vertex=root_count
    for i,j in combinations(range(root_count),2):
        a=Pair[i,j]
        if not a:
            continue
        labels[int(a)].append(next_vertex)
        graph.add_edges(((i,next_vertex),(j,next_vertex)))
        next_vertex+=1
    partition=[list(range(root_count)),*labels.values()]
    automorphisms=graph.automorphism_group(partition=partition)
    return Pair,automorphisms


def check(side):
    F=load('involutive-neighbors/glue.sobj')[side]
    characteristic=(matrix(ZZ,[F.diagonal()])*F.inverse()).change_ring(ZZ)%2
    char_column=F*characteristic.transpose()
    assert (char_column.transpose()-matrix(ZZ,[F.diagonal()]))%2==0
    odd=next(i for i in range(56) if char_column[i,0]%2)
    standard=identity_matrix(ZZ,56)
    even=(char_column.transpose().change_ring(GF(2)).right_kernel().basis_matrix().change_ring(ZZ)
          .stack(2*standard)).hermite_form(include_zero_rows=False)
    assert abs(even.det())==2 and (even*char_column)%2==0
    usual=load(f'involutive-neighbors/sign-0-{side}-four-candidates.sobj')
    shadow=load(f'involutive-neighbors/shadow-three-four-{side}.sobj')
    assert 2*len(usual)==(112,168)[side] and 2*len(shadow)==(140,308)[side]
    for branch in (0,1):
        tail=characteristic/2+branch*standard[odd:odd+1,:]
        basis=(2*even).stack((2*tail).change_ring(ZZ)).hermite_form(include_zero_rows=False)/2
        exact_gram=(basis*F*basis.transpose()).change_ring(ZZ)
        assert exact_gram.det()==1 and all(v%2==0 for v in exact_gram.diagonal())
        inverse=basis.inverse()
        added=[v for v in shadow if (v*inverse).denominator()==1]
        initial=[v for v in (*usual,*added)]
        vectors=matrix([v.list() for v in initial+[-v for v in initial]])
        assert vectors.rank()==56 and len(set(vectors.rows()))==len(initial)*2
        assert all((v*F)*v==4 for v in vectors.rows())
        Pair,group=root_graph(vectors,F)
        print('Side',side,'neighbor',branch,'roots',len(initial)*2,
              'Gram graph group order',group.order(),flush=True)
        selected=list(vectors.transpose().pivots())
        inverse_selected=vectors[selected,:].inverse()
        if group.order()>20000:
            print('Graph group left as an upper bound for the exact lattice group.',flush=True)
            continue
        verified=0
        for perm in group:
            order=[perm(i) for i in range(vectors.nrows())]
            M=inverse_selected*vectors[[order[i] for i in selected],:]
            assert vectors*M==vectors[order,:] and M*F*M.transpose()==F
            if (basis*M*inverse).denominator()==1:
                verified+=1
        print('Side',side,'neighbor',branch,'exact automorphism order',verified,flush=True)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('side',type=int,choices=(0,1))
    check(p.parse_args().side)
