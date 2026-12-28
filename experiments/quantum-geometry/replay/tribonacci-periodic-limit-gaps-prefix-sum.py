#!/usr/bin/env python3
"""Direct check (floating point): (1/N) sum_{j<N} k(W_j) e(nu j) for long prefixes of the Tribonacci word against the ball-arithmetic value
(note tribonacci-periodic-limit-gaps.md, Section 4.3).
No arguments; reads and writes no file; needs numpy and python-flint."""
import sys
sys.dont_write_bytecode = True
import numpy as np
from tribonacci_periodic_limit_gaps_chat_bounds import bounds, nu_float, self_test
self_test()
a,b,c=np.zeros(1,np.int8),np.array([0,1],np.int8),np.array([0,1,0,2],np.int8)
while len(c)<30_000_000: a,b,c=b,c,np.concatenate([c,b,a])
W=c; k=np.array([2.0,1.0,0.0])[W]
assert (W[:13]==np.array([0,1,0,2,0,1,0,0,1,0,2,0,1])).all()
def psum(nu,N):
    s=0j; B=1<<20
    from math import floor
    for i in range(0,N,B):
        j=np.arange(i,min(N,i+B),dtype=np.float64)
        ph=(nu*(i%(1<<40)))%1.0                        # nu*i: i < 2^25, nu a double: error < 2^-27
        x=ph+nu*(j-i); s+=np.sum(k[i:i+len(j)]*np.exp(2j*np.pi*(x-np.floor(x))))
    return s
print("label        nu               N         |S_N/N|          |c| (ball arithmetic)   |S_N/N - c|*N"); worst=0
for (p,q) in [(0,1),(0,3),(3,-5),(2,2),(-2,2),(8,10)]:
    n,m,t,cc=bounds(p,q); z=complex(float(cc.real.mid()),float(cc.imag.mid())); nu=float(nu_float(p,q))
    for N in (1389537,20_000_000):
        s=psum(nu,N)/N
        print(f"({p},{q})".ljust(10),f"{nu:.12f} {N:10d}  {abs(s):.12e}  {abs(z):.12e}  {abs(s-z)*N:8.3f}"); worst=max(worst,abs(s-z)*N**.5)
print("RESULT:","every difference below N^(-1/2)" if worst<1 else "FAILED"); sys.exit(0 if worst<1 else 1)
