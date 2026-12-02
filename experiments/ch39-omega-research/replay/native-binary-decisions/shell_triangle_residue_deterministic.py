"""Realize the sharp inverse-square budget using only the order of reported outputs."""
from shell_triangle_residue_bernstein import z1,z2,W17,W18,limits,arb,comb
n=3008
# In the 17-bin use the first destructive position and, on its boundary, the second.
frac=arb(comb(n-407,17)+comb(n-526,16))/comb(n,17)
accept=frac*W17+W18
theta=frac*W17/accept
obs=[v*theta+w*(1-theta) for v,w in zip(z1,z2)]
print('accepted fraction of 17-bin',frac.lower().str(16),frac.upper().str(16))
print('deterministic absolute acceptance',accept.lower().str(16),accept.upper().str(16))
for k,o in enumerate(obs):
    v=o.sqrt() if k<3 else o
    print('deterministic reading',k,v.lower().str(16),v.upper().str(16))
assert all(lo<x<hi for x,(lo,hi) in zip(obs,limits))
