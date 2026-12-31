# The reductions modulo p of the two faithful characters 28a, 28b of 2.Ru (Rudvalis case of the automorphism groups).
# For every prime p dividing |Ru|: their restrictions to the p-regular classes are irreducible Brauer characters,
# equal for p = 2 and different for p odd. For p = 2: 28a takes a value a + b*i with b odd. 28a has Schur index 1 over Q(i).
# Run: gap -q ru-modular.g < /dev/null      (GAP 4 with CTblLib)
LoadPackage( "ctbllib", false );;
t   := CharacterTable( "2.Ru" );;
irr := Irr( t );;
i28 := Filtered( [ 1 .. Length( irr ) ], i -> irr[i][1] = 28 );;
ok  := Length( i28 ) = 2 and irr[i28[2]] = ComplexConjugate( irr[i28[1]] );;
Print( "characters of degree 28 of 2.Ru: ", Length( i28 ), ", complex conjugate to each other: ", ok, "\n" );
primes := Set( Factors( Size( t ) ) );;
Print( "primes dividing |Ru|: ", primes, "\n" );
for p in primes do
  m := t mod p;;
  res := List( i28, i -> RestrictedClassFunction( irr[i], m ) );;
  pos := List( res, r -> Position( Irr( m ), r ) );;
  if fail in pos or ( pos[1] = pos[2] ) <> ( p = 2 ) then ok := false; fi;
  Print( "p = ", p, ": restrictions irreducible: ", not fail in pos, ", equal: ", res[1] = res[2], "\n" );
od;
v := Set( Filtered( [ 1 .. NrConjugacyClasses( t ) ], c -> ImaginaryPart( irr[i28[1]][c] ) = 1
       and RealPart( irr[i28[1]][c] ) = 0 ), c -> OrdersClassRepresentatives( t )[c] );;
Print( "orders of elements on which 28a has the value i: ", v, "\n" );
if not 12 in v then ok := false; fi;
# Schur index 1: an element g of order 24 on whose cyclic group 28a has a fixed space of dimension 1, so that 28a occurs
# once in the permutation character on the cosets of <g>, a rational representation; hence 28a is realized over Q(i).
chi := irr[i28[1]];;
fix := Filtered( [ 1 .. NrConjugacyClasses( t ) ], c -> OrdersClassRepresentatives( t )[c] = 24 and
         Sum( [ 1 .. 24 ], k -> chi[ PowerMap( t, k )[c] ] ) / 24 = 1 );;
Print( "classes of elements of order 24 with fixed dimension 1 of 28a on <g>: ", Length( fix ), "\n" );
if IsEmpty( fix ) then ok := false; fi;
if ok then Print( "ALL CHECKS PASSED\n" ); else Print( "FAILED\n" ); QUIT_GAP( 1 ); fi;
QUIT;
