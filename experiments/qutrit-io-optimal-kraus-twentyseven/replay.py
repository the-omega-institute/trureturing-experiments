import itertools as it
import sympy as s
P=list(it.product(range(3),repeat=3))
I=s.I
V=s.Matrix([[3*I,-1+2*I,3*I,1-3*I,3-2*I,-3,3+2*I,-I,-1-I],
[1+2*I,-3-3*I,2+3*I,-3-2*I,-I,-2-I,-1+3*I,2*I,-3-I]])
def det(i,j): return s.expand(V[0,i]*V[1,j]-V[1,i]*V[0,j])
assert all(det(i,j)!=0 for i,j in it.combinations(range(9),2) if i//3!=j//3)
R=[];cols=[];off=[]
for p in P:
    a,b,c=[3*i+p[i] for i in range(3)]
    w=s.zeros(9,1)
    w[a],w[b],w[c]=det(b,c),det(c,a),det(a,b)
    assert (V*w).applyfunc(s.expand)==s.zeros(2,1)
    M=(w*w.H).applyfunc(s.expand)
    R.append(M)
    cols.append([s.re(M[i,j]) for i,j in it.product(range(9),repeat=2)]+[s.im(M[i,j]) for i,j in it.product(range(9),repeat=2)])
    x=[sum(M[3*i+r,3*j+r] for r in range(3)) for i,j in it.combinations(range(3),2)]
    off.append([s.re(t) for t in x]+[s.im(t) for t in x])
A=s.Matrix(off).T
idx=[0,3,9,12,13,24]
T=A[:,idx]
extra=-T.inv()*A*s.ones(27,1)
weights=s.ones(27,1)
for j,x in zip(idx,extra): weights[j]+=x
assert min(weights)>0 and A*weights==s.zeros(6,1)
print("weights extras",list(extra),"det",T.det())
def rank_mod(rows,p):
    rows=[[int(x)%p for x in r] for r in rows]
    rank=0
    for j in range(len(rows[0])):
        k=next((k for k in range(rank,len(rows)) if rows[k][j]),None)
        if k is None: continue
        rows[k],rows[rank]=rows[rank],rows[k]
        u=pow(rows[rank][j],-1,p)
        rows[rank]=[(v*u)%p for v in rows[rank]]
        for k in range(rank+1,len(rows)):
            u=rows[k][j]
            if u: rows[k]=[(v-u*w)%p for v,w in zip(rows[k],rows[rank])]
        rank+=1
    return rank
assert rank_mod(list(map(list,zip(*cols))),101)==27
J=sum((x*M for x,M in zip(weights,R)),s.zeros(9))
assert (V*J).applyfunc(s.expand)==s.zeros(2,9)
D=s.Matrix(3,3,lambda i,j:s.expand(sum(J[3*i+r,3*j+r] for r in range(3))))
assert D==s.diag(*D.diagonal()) and all(x>0 for x in D.diagonal())
S=s.diag(*(1/s.sqrt(D[c,c]) for c in range(3) for r in range(3)))
# Jtp=S J S, satisfies exact partial trace I and retains all rays by invertibility.
assert (s.diag(*(1/s.sqrt(D[c,c]) for c in range(3)))*D*s.diag(*(1/s.sqrt(D[c,c]) for c in range(3)))).applyfunc(s.simplify)==s.eye(3)
cycle=[(a,(b-a)%3,(c-b)%3) for a,b,c in P]
assert len(set(cycle))==27
for i,p in enumerate(cycle): assert sum(x!=y for x,y in zip(p,cycle[(i+1)%27]))==1
for k in range(3):
 for r in range(3):
    assert sum(p[k]==r for p in cycle)==9
print("PASS: Hamming Hamilton cycle, all 27 cross-group pairs, all 27 support kernel rays, rank27 mod101, positive rational coefficients, exact diagonal TP normalization")
print("D",D)
