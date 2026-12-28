#!/usr/bin/env python3
"""Exact finite phase criterion for common physical Kramers and clock symmetry."""
from itertools import permutations, product
from random import Random
rng=Random(20261229)
def pairings(xs):
    if not xs: yield (); return
    a,*tail=xs
    for j,b in enumerate(tail):
        for p in pairings(tail[:j]+tail[j+1:]):yield ((a,b),)+p
P=list(pairings(list(range(6))))
assert len(P)==15
def block_data(H,rp,cp):
    A=[]
    for r,s in rp:
        row=[]
        for c,d in cp:
            ad=(H[r][c]+H[s][d])%12;bc=(H[r][d]+H[s][c])%12
            if (ad-bc)%12!=6:return None
            row.append(ad)
        A.append(row)
    return A
def signature(A):
    if A is None:return None
    if any((A[i][j]+A[0][0]-A[i][0]-A[0][j])%12 for i,j in product(range(3),repeat=2)):
        return None
    return tuple((A[i][0]-A[0][0])%12 for i in range(3))
def reconstruct(H,rp,cp,A,sig):
    L=[-x%12 for x in sig]; R=[-A[0][j]%12 for j in range(3)]
    for i,(r,s) in enumerate(rp):
        for j,(c,d) in enumerate(cp):
            aa=H[r][c]%12
            bb=(H[r][d]+R[j])%12
            cc=(H[s][c]+L[i])%12
            dd=(H[s][d]+L[i]+R[j])%12
            assert (aa+dd)%12==0 and (bb+cc)%12==6
def signatures(H):
    out={};count_blocks=count_rank=0
    for rp in P:
        ss={}
        for cp in P:
            A=block_data(H,rp,cp)
            count_blocks+=A is not None
            sig=signature(A)
            if sig is not None:
                count_rank+=1
                reconstruct(H,rp,cp,A,sig)
                ss[sig]=cp
        if ss:out[rp]=ss
    return out,count_blocks,count_rank
def clock(H,rp,labels):
    z=[0]*6
    for (r,s),j in zip(rp,labels):z[r]=z[s]=4*j
    move=[]
    for c in range(6):
        match=[]
        for d in range(6):
            dif=[(H[r][c]+z[r]-H[r][d])%12 for r in range(6)]
            if len(set(dif))==1:match.append(d)
        if len(match)!=1:return False
        move.append(match[0])
    return len(set(move))==6 and all(move[c]!=c and move[move[move[c]]]==c for c in range(6))
def family(Hs):
    sigs=[signatures(H)[0] for H in Hs]
    common=[]
    for rp in P:
        inter=set(sigs[0].get(rp,{}))
        for s in sigs[1:]:inter&=set(s.get(rp,{}))
        for sig in inter:
            # Common row-pair phase products are literally the same L_i.
            for H,s in zip(Hs,sigs):
                cp=s[rp][sig]; reconstruct(H,rp,cp,block_data(H,rp,cp),sig)
            common.append((rp,sig))
    clocks=[(rp,sig,lab) for rp,sig in common for lab in permutations(range(3))
            if all(clock(H,rp,lab) for H in Hs)]
    return common,clocks
F=[[2*r*c%12 for c in range(6)] for r in range(6)]
D=[(3*(r%2)+4*(r%3)**2)%12 for r in range(6)]
DF=[[(F[r][c]+D[r])%12 for c in range(6)] for r in range(6)]
A,ab,ar=signatures(F);B,bb,br=signatures(DF)
assert (ab,ar,bb,br)==(11,6,11,6)
assert len(A)==len(B)==4 and A.keys()==B.keys()
assert all(not (set(A[rp])&set(B[rp])) for rp in A)
assert family([F,DF])==([],[])
assert all(clock(H,((0,3),(1,4),(2,5)),(0,1,2)) for H in (F,DF))
# Exact synthetic literal D_q F3 packet bases, common row monomial and
# independent column ray monomials. Entry exponents in primitive zeta12.
def packet():
    A=[rng.randrange(12) for _ in range(3)]
    B=[rng.randrange(12) for _ in range(3)]
    H=[[0]*6 for _ in range(6)]
    for j,a in product(range(3),repeat=2):
        w=4*j*a
        H[2*j][2*a]=(A[j]+w)%12
        H[2*j][2*a+1]=(B[j]-w)%12
        H[2*j+1][2*a]=(6-B[j]+w)%12
        H[2*j+1][2*a+1]=(-A[j]-w)%12
    return H
def moved(H,rp,rl):
    cp=rng.sample(range(6),6);cl=[rng.randrange(12) for _ in range(6)]
    return [[(H[rp[r]][cp[c]]+rl[r]+cl[c])%12 for c in range(6)] for r in range(6)]
# Verify unitary exactly over Z[z]/(z^4-z^2+1), all moduli one, for controls.
O=(0,0,0,0);ONE=(1,0,0,0);Z=(0,1,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,b):
    p=[0]*7
    for i,x in enumerate(a):
        for j,y in enumerate(b):p[i+j]+=x*y
    for i in range(6,3,-1):p[i-2]+=p[i];p[i-4]-=p[i]
    return tuple(p[:4])
powers=[ONE]
for _ in range(12):powers.append(mul(powers[-1],Z))
assert powers[12]==ONE
def root(e):return powers[e%12]
def hadamard(H):
    for j,k in product(range(6),repeat=2):
        s=O
        for r in range(6):s=add(s,root(H[r][k]-H[r][j]))
        assert s==((6,0,0,0) if j==k else O)
for panel in range(128):
    rp=rng.sample(range(6),6);rl=[rng.randrange(12) for _ in range(6)]
    Hs=[moved(packet(),rp,rl) for k in range(3)]
    for H in Hs:hadamard(H)
    common,clocks=family(Hs)
    assert common and clocks
print("exact pairing enumeration: F,DF each 11 H2 block pairs / 6 rank-one; 4 row matchings; no common signature; shared clock alone exists")
print("128 phase/permuted literal packet families, 384 exact Gram and positive common-Kramers-clock controls PASS")
