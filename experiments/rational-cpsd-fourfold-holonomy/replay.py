#!/usr/bin/env python3
"""Exact integer replay of the literal fourfold rational CPSD family."""
from itertools import product

Q = [[0,-1,-1,-1],
     [1,0,-1,1],
     [1,1,0,-1],
     [1,-1,1,0]]
I4 = [[int(i==j) for j in range(4)] for i in range(4)]

def trans(A):
    return {(j,i):a for (i,j),a in A.items()}
def add(A,B):
    C = A.copy()
    for ij,b in B.items():
        C[ij] = C.get(ij,0) + b
    return {ij:c for ij,c in C.items() if c}
def scale(A,s):
    return {ij:s*a for ij,a in A.items() if s*a}
def mul(A,B):
    C={}
    for (i,k),x in A.items():
        for (k2,j),y in B.items():
            if k == k2:
                C[i,j] = C.get((i,j),0) + x*y
    return {ij:c for ij,c in C.items() if c}
def dot(A,B):
    # Hilbert-Schmidt inner product of symmetric factors.
    return sum(a*B.get(ij,0) for ij,a in A.items())
def diag(i,x):
    return {(4*i+k,4*i+k):x for k in range(4)}
def offdiag(i,j,B):
    X={(4*j+k,4*i+l):B[k][l]
       for k,l in product(range(4), repeat=2) if B[k][l]}
    return add(X,trans(X))

q={(i,j):Q[i][j] for i,j in product(range(4),repeat=2) if Q[i][j]}
id4={(i,i):1 for i in range(4)}
assert mul(q,trans(q)) == mul(trans(q),q) == scale(id4,3)

# For each scalar rank-one projector, record the diagonal multiplied by 20,
# the unordered edge (if any), its off-diagonal sign, and 400 b^2.
def expected(A,B):
    da,ea,sa,bsa=A
    db,eb,sb,bsb=B
    t=sum(x*db.get(i,0) for i,x in da.items())
    if ea is not None and ea == eb:
        assert bsa==bsb
        t += 2*sa*sb*bsa
    return t  # 400 times the literal real Gram

def panel(r):
    edges=[(0,1),(1,2),(0,2)]+[(i,i+1) for i in range(2,r-1)]
    assert len(edges)==r and len(set(edges))==r
    # scaled projection P=20 * true projection; factor P/40.
    A=[diag(i,20) for i in range(r)]
    mdl=[({i:20},None,0,0) for i in range(r)]
    for i,j in edges:
        special=(i,j)==(0,2)
        a=5 if special else 4
        bscale=75 if special else 64
        # 20 times B: special 5Q, ordinary 8I.
        B=[[5*Q[k][l] if special else 8*I4[k][l]
            for l in range(4)] for k in range(4)]
        R=offdiag(i,j,B)
        D=add(diag(i,a),diag(j,20-a))
        D2=add(diag(i,20-a),diag(j,a))
        u,v=add(D,R),add(D,scale(R,-1))
        w,z=add(D2,scale(R,-1)),add(D2,R)
        # Exact linear identities and orthogonal pairs.
        assert add(u,w)==add(v,z)==add(diag(i,20),diag(j,20))
        assert add(u,v)==scale(D,2)
        assert not mul(u,w) and not mul(v,z)
        assert mul(R,R)==add(diag(i,bscale),diag(j,bscale))
        # Diagonal form with denominator20 means DR+RD =20R.
        assert add(mul(D,R),mul(R,D))==scale(R,20)
        for P,d,s in [(u,{i:a,j:20-a},1),(v,{i:a,j:20-a},-1),
                      (w,{i:20-a,j:a},-1),(z,{i:20-a,j:a},1)]:
            A.append(P)
            mdl.append((d,(i,j),s,bscale))
    assert len(A)==5*r
    for P in A:
        assert trans(P)==P and mul(P,P)==scale(P,20)
    g=0
    for i,j in product(range(len(A)),repeat=2):
        want=expected(mdl[i],mdl[j])
        assert want>=0
        # True rational factors P/40 give dot/1600.
        assert dot(A[i],A[j])==4*want
        g+=1
    for i,j in product(range(r),repeat=2):
        assert expected(mdl[i],mdl[j])==400*int(i==j)
    return len(A),g,len(edges)

# Modular descent checks primitive obstruction z²=2x²+6y².
assert [(x,z) for x,z in product(range(3),repeat=2)
        if (z*z-2*x*x)%3==0] == [(0,0)]
assert [y for y in range(3) if (2*y*y)%3==0]==[0]
# Equivalent complete mod9 check: every solution has all residues divisible by3.
assert all(x%3==y%3==z%3==0
           for x,y,z in product(range(9),repeat=3)
           if (z*z-2*x*x-6*y*y)%9==0)

# Triangle T is Q or Q^T: exact multiplier 3 on each fiber.
assert mul(trans(q),q)==scale(id4,3)

tot=[0,0,0]
for r in range(3,13):
    result=panel(r)
    tot=[a+b for a,b in zip(tot,result)]
print("PASS r=3..12; projected labels",tot[0],"Gram entries",tot[1],
      "edge identities",tot[2],"quaternion+mod9 descent")
