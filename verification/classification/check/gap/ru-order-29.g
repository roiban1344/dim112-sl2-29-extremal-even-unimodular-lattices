LoadPackage("ctbllib"); ru:=CharacterTable("Ru");
k:=Number(OrdersClassRepresentatives(ru), o->o=29); c:=SizesCentralizers(ru)[Position(OrdersClassRepresentatives(ru),29)];
Print("Ru: classes of order 29: ", k, ", |C(x)| = ", c, ", |N(P)| = ", c*28/k, "\n");
Print("Ru table automorphisms (class perms) group order: ", Size(AutomorphismsOfTable(ru)), "\n");
