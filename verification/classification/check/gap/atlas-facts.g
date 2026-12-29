LoadPackage("ctbllib");
ru:=CharacterTable("Ru"); r2:=CharacterTable("2.Ru"); s:=CharacterTable("2.L2(29)");
Print("|Ru| factors: ", Collected(Factors(Size(ru))), "\n");
Print("F8 |N_Ru(P29)| = ", Size(ru)/ (Size(ru)/ (SizesCentralizers(ru)[Position(OrdersClassRepresentatives(ru),29)] * 14)), " (centralizer of 29-elt =", SizesCentralizers(ru)[Position(OrdersClassRepresentatives(ru),29)], ")\n");
f:=PossibleClassFusions(s, r2); Print("G2 fusions 2.L2(29)->2.Ru: ", Length(f), "\n");
chi:=Filtered(Irr(s), x->x[1]=28 and x[2]=-28 and ForAll(x, IsRat)); Print("rational faithful 28s of SL2(29): ", Length(chi), " FS ind ", List(chi, x->Indicator(s,[x],2)[1]), "\n");
x28:=Filtered(Irr(r2), x->x[1]=28);
Print("restrictions = chi for all fusions: ", ForAll(f, fu->ForAll(x28, x->x{fu}=chi[1])), "\n");
d:=CharacterTable("L2(29)"); p:=CharacterTable("2xL2(29)");
if p<>fail then Print("F12 fusions 2xL2(29)->2.Ru: ", Length(PossibleClassFusions(p, r2)), "\n"); else
 p:=CharacterTableDirectProduct(CharacterTable("Cyclic",2), d); Print("F12 fusions C2xL2(29)->2.Ru: ", Length(PossibleClassFusions(p, r2)), "\n"); fi;
Print("29 | |J4| and J4 maxes containing 29: ", Filtered(Maxes(CharacterTable("J4")), m->Size(CharacterTable(m)) mod 29=0), "\n");
Print("L3(3) order ", Size(CharacterTable("L3(3)")), " mod 29 = ", Size(CharacterTable("L3(3)")) mod 29, "\n");
