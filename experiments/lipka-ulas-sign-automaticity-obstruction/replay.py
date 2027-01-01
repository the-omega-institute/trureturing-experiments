#!/usr/bin/env python3
"""Exact replay for Lipka–Ulas Q5.8. No floating point or external packages."""
from itertools import product

M=(-1,-1,-1,1,-1,-1)
P=(1,-1,1,-1,-1,1)
I=(-1,-1,1,-1,-1,1)
W={-2:M+M,-1:M+I,0:I+I,2:P+P}
def advance(a,v): return (a*v[0]+v[1],v[0])
def fold(word,v):
    for a in word:v=advance(a,v)
    return v
for b,w in W.items():
    assert len(w)==12 and all(a in (-1,1) for a in w)
    assert fold(w,(1,0)) == (1,2*b)
    assert fold(w,(0,1)) == (0,1)

def pulse(j):
    if j<4:return 0
    m=j.bit_length()-1
    t=j-(1<<m)
    if t==0:return -1
    if 0<t<1<<(m-1) and t&(t-1)==0:return 2
    t-=1<<(m-1)
    if 0<t<1<<(m-1) and t&(t-1)==0:return -2
    return 0

def bounded_count(r,t):return min(r,t.bit_length()) if t>0 else 0
def sum_closed(j):
    if j<4:return 0
    m=j.bit_length()-1
    t=j-(1<<m)
    return -(m-1)+2*bounded_count(m-1,t)-2*bounded_count(m-1,t-(1<<(m-1)))

N=(1<<17)-1
# Every scalar recurrence step is actually performed.
r=[0,1]
S=[0]
for j in range(1,N+1):
    b=pulse(j)
    assert b==sum_closed(j)-sum_closed(j-1)
    S.append(S[-1]+b)
    assert S[-1]==sum_closed(j)
    for a in W[b]:
        r.append(a*r[-1]+r[-2])
    assert r[12*j:12*j+2]==[2*S[j],1]
    # Check sharp bound; max absolute coefficient for row prefix ≤2
    assert all(-((j.bit_length()-1)-1)<=S[j]<=((j.bit_length()-1)-1)
               for _ in [0]) if j>=4 else S[j]==0

# Maximal runs of zeros in the entire sampled segment.
runs=[]
s=None
for j,v in enumerate(S+[None]):
    if v==0 and s is None:s=j
    if v!=0 and s is not None:runs.append((s,j-s));s=None
expected=[(0,4)]
for k in range(8):
    m=2*k+3
    for start in (2**m+2**k, 2**m+2**(m-1)+2**k):
        if start<=N:
            expected.append((start,min(2**k,N-start+1)))
assert runs==expected,(runs,expected)
# Exact sample of the universal analytic witness formula.
witnesses=0
for d,e in product(range(18),repeat=2):
    j=2**e*(2**(d+3)+1)
    if j<=N:
        assert r[12*j]==2*(e-d)
        witnesses+=1
# Replay the sharp logarithmic growth witness.
sharp=0
for m in range(2,17):
    j=2**m+2**(m-1)+1
    assert r[12*(j-1)+4]==4*m-7
    sharp+=1
# Verify the uniform bounded slope used for growth.
for w in W.values():
    for i in range(13):
        beta=fold(w[:i],(0,1))[0]
        assert abs(beta)<=2
print("PASS exact words=4, scalar recurrence steps=",12*N,
      "blocks=",N,"maximal sampled zero runs=",len(runs),
      "in-range binary-kernel witnesses=",witnesses,
      "sharp growth controls=",sharp)
