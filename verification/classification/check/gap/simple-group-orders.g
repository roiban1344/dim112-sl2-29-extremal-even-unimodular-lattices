LoadPackage("ctbllib");
L := [];
for n in [5..17] do Add(L, [Concatenation("A",String(n)), Factorial(n)/2]); od;
cls := [["L",3,4],["U",4,2],["U",3,3],["U",4,3],["U",5,2],["U",3,4],["S",4,5],["S",6,3],["S",4,4],["U",3,5],["U",6,2],["S",4,7],["L",4,3],["O",7,3],["L",3,5],["L",5,2],["S",8,2],["S",4,9],["S",8,3],["U",3,7],["U",7,2],["U",4,4],["L",3,7],["U",3,8],["U",5,3],["S",4,11],["L",6,2],["S",6,5],["L",3,8],["U",3,9],["L",4,4],["S",4,13],["U",8,2],["L",3,9],["U",4,5],["U",3,11],["S",6,2]];
for c in cls do Add(L,[Concatenation(c[1],String(c[2]),"(",String(c[3]),")"), Size(SimpleGroup(c[1],c[2],c[3]))]); od;
for nm in ["M11","M12","M22","M23","M24","J1","J2","J3","J4","HS","McL","Suz","Co1","Co2","Co3","Fi22","Ru","ON","He","Ly","O8+(2)","O8-(2)","Sz(8)","G2(3)","G2(4)","3D4(2)","2F4(2)'","F4(2)"] do
  Add(L,[nm, Size(CharacterTable(nm))]); od;
Add(L,["L3(3)",5616]); for n in [18..28] do Add(L,[Concatenation("A",String(n)),Factorial(n)/2]); od; for q in Filtered([4..225],IsPrimePowerInt) do Add(L,[Concatenation("L2(",String(q),")"),Size(SimpleGroup("L",2,q))]); od;
for x in L do if x[2] mod 29 = 0 then Print("DIV29 ", x[1], "\n"); else for pa in Collected(Factors(x[2])) do if pa[2] >= OrderMod(pa[1],29) then Print("BAD ", x[1], " p=", pa[1], " a=", pa[2], " ord=", OrderMod(pa[1],29), "\n"); fi; od; fi; od;
Print("checked ", Length(L), " simple groups\n");
# ATLAS facts
t:=CharacterTable("Ru"); Print("Maxes Ru with 29: ", Filtered(Maxes(t), m->Size(CharacterTable(m)) mod 29=0), "\n");
Print("Ru: non-trivial character degrees <= 400: ", Filtered(CharacterDegrees(t), d->d[1]>1 and d[1]<=400), "\n");
t2:=CharacterTable("2.Ru"); Print("2.Ru degrees <=250: ", Filtered(List(Irr(t2),x->[x[1],x[2]]), p->p[1]<=250), "\n");
Print("J4 min nontriv degree char0: ", Filtered(CharacterDegrees(CharacterTable("J4")),d->d[1]>1)[1], " 29|J4: ", Size(CharacterTable("J4")) mod 29 = 0, "\n");
Print("group orders: ", List(["Ru","A6","A7"], n->[n, Size(CharacterTable(Concatenation(n,"")))]), "\n");
Print("Ru outer: ", Filtered(["Ru.2"], n->CharacterTable(n)<>fail), "\n");
q:=Filtered(Maxes(CharacterTable("J4")), m->Size(CharacterTable(m)) mod 29=0); Print("J4 maxes with 29: ", q, "\n");
