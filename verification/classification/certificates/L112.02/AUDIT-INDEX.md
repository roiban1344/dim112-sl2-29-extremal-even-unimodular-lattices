# Independent check of the L112.02 extremality computation

The independent audit used [the fixed verification release](https://github.com/Katabolanga/l112-02-independent-verification/tree/a78893f59d532f9da1b6cb192b8336ceb8acfd45).
The recorded integer basis check identifies its X1 gluing with the
published L112.02 Gram. The two rank-56 forms enter the glued norm as
$(q_A(x)+q_B(y))/2$. Membership requires that their classes agree under
the recorded modulo-two gluing isomorphism.

- Both rank-56 minimum checks exclude nonzero vectors of norm at most four.
  If a component of a glued point vanishes, the other belongs to twice its
  component lattice and contributes norm at least twelve after rescaling.
  The remaining pairs through norm eight are $(6,6),(6,10),(10,6),(8,8)$.
  [First norm check](audit-records/A09-F1-L56-COMPLETION.txt) · [Second norm check](audit-records/A09-F1-L-COMPLETION.txt)
- In the $(8,8)$ case the two inventories are covered by 1,517,130 orbits
  each. The class comparison gives zero pairs in X1. Twenty pairs from the
  positive control X4 were reconstructed and checked in integer arithmetic.
  [Orbit comparison](audit-records/A09-V02-REPLAY.txt) · [Positive control](audit-records/A09-X4-POSITIVE-WITNESSES.txt)
- For each of the other cases, a component of norm six fixes a residue class
  on the other side. A witness $w$ in that class has norm 14 or 18 and
  satisfies $|B(w,u)|\leq6$ against the complete norm-six shell. If a vector
  $y$ of norm six or ten were in the same class, the vectors $(w+y)/2$
  and $(w-y)/2$ would be nonzero, and their norms would add to at most 14.
  Their minimum six and evenness force one of them to have norm six, unless
  the sum is below 12, which is already impossible. For the norm-six
  vector $u$ of this pair, the polarization identity gives $B(w,u)\geq7$.
  All 656 certificates in each direction were checked against the
  7,795,200 norm-six vectors up to sign.
  [First direction](audit-records/A09-ODD-L56-STREAM.txt) · [Reverse direction](audit-records/A09-PSI-X1-STREAM.txt)

The [completion record](audit-records/A09-X1-INDEPENDENT-COMPLETION.txt)
lists the hashes under the original audit filenames. This overlay contains
the portable completion records above and the
[initial input check](audit-records/A09-V01-REPLAY.txt). The public copies of the
[assembly](audit-records/A09-ASSEMBLE.redacted.txt) and
[basis check](audit-records/A09-X1-GLUE-CHECK.redacted.txt) omit local paths.
Their original digests identify the unredacted transcripts. The
classification entry contains the norm-ten witness in the public Gram basis.
