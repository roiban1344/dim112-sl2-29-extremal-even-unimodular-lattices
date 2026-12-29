"""Verify the first marked order-three projection has no nonzero norm below four."""

from pathlib import Path

from sage.all import ZZ, load

from involutive_neighbor_check import reduce
from lib.enumerate import short_vectors


N, G, _, H = load("involutive-neighbors/neighbor-0.sobj")
T, _, _ = load("involutive-neighbors/order3.sobj")[0]
assert T*T == 3*T and T*G == G*T.transpose()
basis = ((H*N.inverse()).change_ring(ZZ)*T).hermite_form(include_zero_rows=False)
F = (basis*G*basis.transpose()/3).change_ring(ZZ)
assert F.nrows() == 32 and F.det() == 1 and all(q % 2 == 0 for q in F.diagonal())
U, reduced = reduce(F, 24)
assert abs(U.det()) == 1 and reduced == U*F*U.transpose()
points, nodes = short_vectors(reduced.rows(), 2, str(Path("build-orbit").resolve()))
assert not points
print("First marked rank-32 projection: even unimodular, no norm two;", nodes, "nodes.")
