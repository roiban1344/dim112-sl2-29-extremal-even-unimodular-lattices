# Group facts of Sections 3 and 12 (R01, R03; G1, F1-F3, F5, F7, F9), from CTblLib and the groups themselves.
LoadPackage("ctbllib");
s := CharacterTable("2.L2(29)");; irr := Irr(s);; ord := OrdersClassRepresentatives(s);;
c29 := Filtered([1..Length(ord)], i -> ord[i] = 29);;
cm1 := First([2..Length(ord)], i -> ord[i] = 2);;   # the class of -1
# --- R01: rational irreducibles = Galois orbits times the Schur index (2 iff indicator -1; all characters are real)
Print("all characters real: ", ForAll(irr, x -> ComplexConjugate(x) = x), "\n");
ind := Indicator(s, 2);;
orbs := [];; seen := [];;
for i in [1..Length(irr)] do
  if not i in seen then
    o := Filtered([1..Length(irr)], j -> ForAny(GaloisMat(irr{[i]}).galoisfams, f -> false) or
         ForAny([1..Conductor(irr[i])], k -> Gcd(k, Conductor(irr[i])) = 1 and GaloisCyc(irr[i], k) = irr[j]));
    Add(orbs, o); seen := Union(seen, o);
  fi;
od;
rat := List(orbs, o -> rec(deg := irr[o[1]][1], n := Length(o), m := 2 - (ind[o[1]] + 1) / 2 * 1,
   sign := irr[o[1]][cm1] / irr[o[1]][1],
   fix := Sum(o, j -> (irr[j][1] + 14 * irr[j][c29[1]] + 14 * irr[j][c29[2]]) / 29) ));;
for r in rat do if ind[orbs[Position(rat, r)][1]] = 1 then r.m := 1; else r.m := 2; fi; r.dim := r.deg * r.n * r.m; r.fix := r.fix * r.m; od;
Print("indicators: ", Collected(ind), "\n");
Print("rational irreducibles (dim, sign of -1, fixed dim of an element of order 29):\n");
for r in rat do Print("  ", [r.dim, r.sign, r.fix], "\n"); od;
dims := List(rat, r -> r.dim);;
# multisets of total dimension 112
ms := [];;
rec_ms := function(k, left, cur)
  local a;
  if left = 0 then Add(ms, ShallowCopy(cur)); return; fi;
  if k > Length(rat) then return; fi;
  for a in [0..QuoInt(left, dims[k])] do
    cur[k] := a; rec_ms(k + 1, left - a * dims[k], cur);
  od;
  cur[k] := 0;
end;;
rec_ms(1, 112, List(rat, r -> 0));
Print("R01: multisets of total dimension 112: ", Length(ms), "\n");
sgn := m -> Set(Filtered([1..Length(m)], k -> m[k] > 0), k -> rat[k].sign);;
Print("   -1 acts as -1: ", Number(ms, m -> sgn(m) = [-1]), ", trivially: ", Number(ms, m -> sgn(m) = [1]),
      ", mixed: ", Number(ms, m -> sgn(m) = [-1, 1]), "\n");
fixd := m -> Sum([1..Length(m)], k -> m[k] * rat[k].fix);;
ok := Filtered(ms, m -> fixd(m) = 0);;
Print("R03: multisets with no fixed vector of an element of order 29: ", Length(ok), "\n");
for m in ok do Print("   ", List(Filtered([1..Length(m)], k -> m[k] > 0), k -> [rat[k].dim, rat[k].sign, m[k]]), "\n"); od;
# Schur index 1 for indicator +1: odd multiplicity in a rational permutation character of PSL2(29)

PP := PSL(2, 29);; tP := CharacterTable(PP);;
pc := List(ConjugacyClassesSubgroups(PP), c -> PermutationCharacter(PP, Representative(c)));;
t := tP;;
for x in Irr(t) do if Indicator(t, [x], 2)[1] = 1 then Print("   degree ", x[1], ": odd multiplicity in a permutation character: ", ForAny(pc, p -> IsOddInt(ScalarProduct(t, p, x))), "\n"); fi; od;
Print("each irreducible of PSL2(29) has odd multiplicity in some permutation character: ",
  ForAll(Irr(t), x -> ForAny(pc, p -> IsOddInt(ScalarProduct(t, p, x)))), "\n");
# --- G1
f28 := Filtered([1..Length(irr)], i -> irr[i][1] = 28 and irr[i][cm1] = -28);;
Print("G1: faithful irreducibles of degree 28: ", Length(f28), ", rational-valued: ",
  Number(f28, i -> ForAll(irr[i], IsRat)), "\n");
chi := irr[First(f28, i -> ForAll(irr[i], IsRat))];;
Print("    chi: indicator ", ind[Position(irr, chi)], ", values on order 29: ", chi{c29}, "\n");
Print("    smallest non-trivial degree: ", Minimum(Filtered(List(irr, x -> x[1]), d -> d > 1)), "\n");
for d in [14, 28] do
  for i in Filtered([1..Length(irr)], i -> irr[i][1] = d and irr[i][cm1] = -d and not ForAll(irr[i], IsRat)) do
    Print("    degree ", d, ": field ", Field(irr[i]), ", indicator ", ind[i], ", trivial on <u29>: ",
      (irr[i][1] + 14 * irr[i][c29[1]] + 14 * irr[i][c29[2]]) / 29 <> 0, "\n");
  od;
od;
# --- F1-F3 on the groups
G := SL(2, 29);; P := PSL(2, 29);;
mx := ConjugacyClassesMaximalSubgroups(P);;
Print("F1: maximal subgroups of PSL2(29) (index, number of classes): ", Collected(List(mx, c -> Index(P, Representative(c)))), "\n");
small := Filtered(mx, c -> Index(P, Representative(c)) <= 112);;
Print("    of index <= 112: ", List(small, c -> [Index(P, Representative(c)), StructureDescription(Representative(c))]), "\n");
# a proper subgroup of index <= 112 lies in a maximal subgroup of index <= 112; its index-<=112 subgroups:
H30 := Representative(First(small, c -> Index(P, Representative(c)) = 30));;
Print("    subgroups of 29:14 of index <= 112/30 in it: ", List(Filtered(ConjugacyClassesSubgroups(H30), c -> Index(H30, Representative(c)) <= 3), c -> Index(H30, Representative(c))), "\n");
Print("F2: minimal index of a proper subgroup of SL2(29): ", Minimum(List(ConjugacyClassesMaximalSubgroups(G), c -> Index(G, Representative(c)))), "\n");
for k in [812, 406] do
  NG := Normalizer(G, SylowSubgroup(G, 29));;
  B := First(List(ConjugacyClassesSubgroups(NG), Representative), X -> Size(X) = k and Size(SylowSubgroup(X, 29)) = 29);
  Print("F3: subgroup of order ", k, " containing a Sylow 29: degrees ", Set(List(Irr(CharacterTable(B)), x -> x[1])), "\n");
od;
Print("F5: |SL2(59)|/|SL2(29)| = ", Size(SL(2,59)) / Size(G), ", |SL2(173)|/|SL2(29)| = ", Size(SL(2,173)) / Size(G), "\n");
Print("F7: |Out(L2(q))| for q = 29, 59, 173: ", List([29, 59, 173], q -> Size(AutomorphismGroup(PSL(2, q))) / Size(PSL(2, q))), "\n");
U := SU(4, 2);; Print("F9: Sylow 2-subgroup of SU4(2) abelian: ", IsAbelian(SylowSubgroup(U, 2)), "\n");
QUIT;
