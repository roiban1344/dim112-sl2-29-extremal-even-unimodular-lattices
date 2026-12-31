"""Dimension 112, minimum 10: the linear programs on theta series for the fixed part F of the types left by the sieve for p >= 11."""
import span, lp
jobs=[("11-(6,52)-6 F",11,52,6,100),("11-(9,22)-9 F",11,22,9,60),("11-(10,12)-8 F",11,12,8,60),("11-(10,12)-10 F",11,12,10,60),
      ("13-(8,16)-8 F",13,16,8,80),
      ("control (dimension 96) 11-(8,16)-8 F",11,16,8,60)]
for name,p,n,s,P in jobs:
    r=span.lp_fast(p,n,s,P,maxsmall=24)
    print(f"{name}: [spanned by theta series of lattices] {r}", flush=True)
    if n<=60:
        print(f"{name}: [PARI mfatkininit with calibration] {lp.run(p,n,s,10,P)}", flush=True)
