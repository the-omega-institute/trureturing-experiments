#!/usr/bin/env python3
"""Every enclosure printed by the binary64 scan in its dump mode against the much tighter ball-arithmetic enclosure of the same label
(note tribonacci-periodic-limit-gaps.md, Section 4.4).

usage: tribonacci-periodic-limit-gaps-compare-scan.py DUMP [DUMP ...]
DUMP is the output of tribonacci-periodic-limit-gaps-chat-scan.c R amin amax dump.  The binary64 interval must contain the ball enclosure
(up to a relative 1e-13), and the ball enclosure must be positive.  Reads the dumps, writes no file.  Needs python-flint."""
import sys
sys.dont_write_bytecode = True
from tribonacci_periodic_limit_gaps_chat_bounds import bounds, arb, nu_float, self_test
self_test(); n=bad=zero=0; wrel=0.0; mn=None
for fn in sys.argv[1:]:
    for l in open(fn):
        p=l.split()
        if len(p)==5 and p[0].lstrip('-').isdigit():
            a,b=int(p[0]),int(p[1]); nu,lo,hi=map(float,p[2:])
            k,m,tail,c=bounds(a,b,rel=arb(10)**(-15))
            tl,th=float((abs(m)-tail).lower()),float((abs(m)+tail).upper()); n+=1
            ok = tl>0 and lo<=tl*(1+1e-13) and th<=hi*(1+1e-13) and abs(nu-float(nu_float(a,b)))<1e-11
            if not ok: bad+=1; print("BAD",a,b,lo,tl,th,hi)
            if lo==0: zero+=1
            else: wrel=max(wrel,(hi-lo)/hi)
            if mn is None or tl<mn[0]: mn=(tl,a,b)
print(f"{n} labels compared; inconsistent {bad}; without a positive binary64 lower bound {zero}; largest relative width among the others {wrel:.2e}")
print(f"smallest |c| in these rows: {mn[0]:.6e} at ({mn[1]},{mn[2]})")
print("RESULT:","consistent" if n>0 and bad==0 else "INCONSISTENT"); sys.exit(0 if n>0 and bad==0 else 1)
