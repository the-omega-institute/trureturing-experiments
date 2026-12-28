#!/usr/bin/env python3
"""Lemma 1 (note tribonacci-periodic-limit-gaps.md, Section 6.1): the closed form of four levels at once near nu = 1/2.
Exact check with Laurent polynomials in e^{i zA}, e^{i zB}, e^{i zC} and Gaussian rational coefficients.
Phases at step t: S^t(1,1,1)/2 + x^(t)/pi, x^(2) = z, x^(t+1) = S x^(t).
  C1 C2 C3 C4 maps (R_A,-R_B,-R_C) with cos(xA)R_A+cos(xB)R_B+cos(xC)R_C = 0 (x = x^(4)) to R at step 0, and
  cos(xA) * [ (R_B,R_C) -> (R_B,R_C) ] = [[cos xA + 4 cos zA sin(zA+zB) sin zC , 2 cos zA cos(zB-zC)],
                                          [2 sin(zA+zB) sin zC                 , cos(zB-zC)        ]]
No arguments; reads and writes no file; standard library only."""
from fractions import Fraction as Fr
class P:
    __slots__=("d",)
    def __init__(s,d=None): s.d={k:v for k,v in (d or {}).items() if v!=(0,0)}
    def __add__(s,o):
        d=dict(s.d)
        for k,v in o.d.items(): w=d.get(k,(0,0)); d[k]=(w[0]+v[0],w[1]+v[1])
        return P(d)
    def __neg__(s): return P({k:(-v[0],-v[1]) for k,v in s.d.items()})
    def __sub__(s,o): return s+(-o)
    def __mul__(s,o):
        if isinstance(o,int): return P({k:(v[0]*o,v[1]*o) for k,v in s.d.items()})
        d={}
        for k,v in s.d.items():
            for l,w in o.d.items():
                m=(k[0]+l[0],k[1]+l[1],k[2]+l[2]); t=d.get(m,(0,0)); d[m]=(t[0]+v[0]*w[0]-v[1]*w[1],t[1]+v[0]*w[1]+v[1]*w[0])
        return P(d)
    __rmul__=__mul__
    def __eq__(s,o): return s.d==o.d
H=Fr(1,2)
def cosv(k): k=tuple(k); return P({k:(H,Fr(0))})+P({tuple(-x for x in k):(H,Fr(0))})
def sinv(k): k=tuple(k); return P({k:(Fr(0),-H)})+P({tuple(-x for x in k):(Fr(0),H)})
ONE=P({(0,0,0):(Fr(1),Fr(0))}); ZERO=P()
def S(v): return [tuple(a+b for a,b in zip(v[0],v[1])),tuple(a+b for a,b in zip(v[0],v[2])),v[0]]
def Si(v): return [v[2],tuple(a-b for a,b in zip(v[0],v[2])),tuple(a-b for a,b in zip(v[1],v[2]))]
def mm(A,B): return [[sum((A[i][k]*B[k][j] for k in range(len(B))),P()) for j in range(len(B[0]))] for i in range(len(A))]
z=[(1,0,0),(0,1,0),(0,0,1)]; x={2:z}; x[3]=S(z); x[4]=S(x[3]); x[1]=Si(z); x[0]=Si(x[1])
assert S(x[1])==z and S(x[0])==x[1]
def shifted(h,k):                              # cos(pi h/2 + k)
    return [cosv(k),-sinv(k),-cosv(k),sinv(k)][h%4]
one=[1,1,1]; M=[[ONE if i==j else ZERO for j in range(3)] for i in range(3)]
for t in range(1,5):
    one=[one[0]+one[1],one[0]+one[2],one[0]]
    M=mm(M,[[shifted(one[a],x[t][a]) for a in range(3)],[ONE,ZERO,ZERO],[ZERO,ONE,ZERO]])
xA,xB,xC=x[4]; J=[[-cosv(xB),-cosv(xC)],[-cosv(xA),ZERO],[ZERO,-cosv(xA)]]
N=mm(M,J)
zA,zB,zC=z; add=lambda a,b:tuple(p+q for p,q in zip(a,b)); sub=lambda a,b:tuple(p-q for p,q in zip(a,b))
G=[[cosv(xA)+4*(cosv(zA)*sinv(add(zA,zB))*sinv(zC)), 2*(cosv(zA)*cosv(sub(zB,zC)))],[2*(sinv(add(zA,zB))*sinv(zC)), cosv(sub(zB,zC))]]
ok1=all(N[i+1][j]==G[i][j] for i in range(2) for j in range(2))
con=[cosv(x[0][0])*N[0][j]+cosv(x[0][1])*N[1][j]+cosv(x[0][2])*N[2][j] for j in range(2)]
ok2=all(c==ZERO for c in con)
print("closed form of the block:",ok1); print("image satisfies the constraint sum cos(x0_a) R_a = 0:",ok2)
print("RESULT:","PASS" if ok1 and ok2 else "FAIL"); raise SystemExit(0 if ok1 and ok2 else 1)
