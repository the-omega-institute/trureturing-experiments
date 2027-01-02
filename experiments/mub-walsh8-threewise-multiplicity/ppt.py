from itertools import combinations
# Real signed permutation matrices represented by images+sign on columns.
# X flips bit; Z sign by bit; J=XZ. Ordered tensor strings as in proof.
words=['XIII','ZIII','JJII','JXJI','JZJX','JXXJ','JZIJ','JXZJ']
def tensor(w):
 out=[]
 for x in range(16):
  y=x;s=1
  for k,c in enumerate(w):
   bit=x>>k&1
   if c in 'XJ':y^=1<<k
   if c in 'ZJ' and bit:s=-s
  out.append((y,s))
 return tuple(out)
def mul(A,B):return tuple((A[j][0],s*A[j][1]) for j,s in B)
def neg(A):return tuple((j,-s)for j,s in A)
def tr(A):return sum(s for i,(j,s) in enumerate(A)if i==j)
def tp(A):
 B=[None]*len(A)
 for i,(j,s) in enumerate(A):B[j]=(i,s)
 return tuple(B)
I=tensor('IIII'); G=list(map(tensor,words))
for A in G:assert tp(A)==A and mul(A,A)==I
for A,B in combinations(G,2):assert mul(A,B)==neg(mul(B,A))
def word(mask):
 A=I
 for i in range(8):
  if mask>>i&1:A=mul(A,G[i])
 return A
W=[word(m) for m in range(256)]
assert len(set(W))==256
for A in W[1:]:assert tr(A)==0
O=W[-1];assert tp(O)==O and mul(O,O)==I and tr(O)==0
for mask,A in enumerate(W):
 if mask.bit_count()==4:
  assert tp(A)==A and tr(A)==tr(mul(O,A))==0 and mul(O,A)==mul(A,O)
  for mask2,B in enumerate(W):
   if mask2.bit_count() in (2,6):
    assert tr(mul(tp(A),B))==tr(mul(O,mul(tp(A),B)))==0
# Arithmetic in rank class argument.
for m in (4,5):
 cap=0
 for s in range(4,m+1):
  low=2*s-m
  legal=[q for q in range(max(0,low),s+1) if q%2==0]
  if not legal:cap+=8
  else:
   assert legal==[s] and s<8
   cap+=16
 assert cap<8*m
print('PASS explicit 8 real Γ, 28 anti-pairs, 255 zero traces,70 grade-four symmetry and 3920 cross-grade chirality trace pairs; m4 cap16,m5 cap24')
