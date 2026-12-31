#!/usr/bin/env python3
"""Exact finite controls for a five-cusp 3-fold congruence cover."""
from itertools import product

def comp(p,q):return tuple(p[q[i]] for i in range(len(p)))
def inv(p):return tuple(p.index(i) for i in range(len(p)))
def closure(gens,n):
    e=tuple(range(n));seen={e};todo=[e]
    for p in todo:
        for q in gens:
            r=comp(p,q)
            if r not in seen:seen.add(r);todo.append(r)
    return seen
def order(p):
    e=tuple(range(len(p)));q=p;k=1
    while q!=e:q=comp(q,p);k+=1
    return k
def even(p):return sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))%2==0

def mul4(x,y):
    # x=a+bω encoded bits a+2b, ω²=ω+1
    a,b=x&1,x>>1;c,d=y&1,y>>1
    return (a*c^b*d)+2*(a*d^b*c^b*d)
def pow4(x,n):
    r=1
    for i in range(n):r=mul4(r,x)
    return r
def proj(q,add,mul,powfn):
    minus=next(i for i in range(q) if add(1,i)==0)
    up=[tuple([add(x,b) for x in range(q)]+[q]) for b in range(q)]
    rec=tuple([q]+[mul(minus,powfn(x,q-2)) for x in range(1,q)]+[0])
    low=[comp(comp(rec,u),inv(rec)) for u in up]
    units={mul(x,x) for x in range(1,q)}
    diag=[tuple([mul(x,a) for x in range(q)]+[q]) for a in units]
    G=closure(up+low,q+1);B={g for g in G if g[q]==q}
    assert B=={comp(u,d) for u in up for d in diag}
    return G,B,up,low,diag
G4,B4,U4,L4,D4=proj(4,lambda x,y:x^y,mul4,pow4)
G3,B3,U3,L3,D3=proj(3,lambda x,y:(x+y)%3,lambda x,y:x*y%3,lambda x,n:pow(x,n,3))
assert len(G4)==60 and all(even(g) for g in G4) and len(B4)==12
assert len(G3)==12 and all(even(g) for g in G3)
V={g for g in G3 if order(g)<=2};assert len(V)==4
assert all(comp(comp(g,v),inv(g)) in V for g in G3 for v in V)
cosets=sorted({frozenset(comp(g,v) for v in V) for g in G3},key=lambda s:sorted(s))
assert len(cosets)==3
def quotient(g):return tuple(cosets.index(frozenset(comp(g,v) for v in c)) for c in cosets)
C3={quotient(g) for g in G3};assert len(C3)==3 and order(quotient(U3[1]))==3
# CRT O/(2)~F4 and O/(1−ω)~F3, ω≡1 at ramified prime.
pairs={(a%2+2*(b%2),(a+b)%3) for a,b in product(range(6),repeat=2)}
assert len(pairs)==12
def join(x,y):return x+tuple(a+len(x) for a in y)
# All elementary upper/lower residue pairs lifted by CRT.
gens=[join(U4[a],quotient(U3[b])) for a,b in pairs]+[join(L4[a],quotient(L3[b])) for a,b in pairs]
Q=closure(gens,8);assert len(Q)==180
# Actual cusp image: residue-pair translations and square-unit scalings.
# mod ramified prime, square units act trivially on P1(F3).
id3=(0,1,2)
Pgens=[join(U4[a],quotient(U3[b])) for a,b in pairs]+[join(d,id3) for d in D4]
P=closure(Pgens,8);assert len(P)==36
assert P=={g for g in Q if g[4]==4}
assert len(Q)//len(P)==5
frob=tuple([mul4(x,x) for x in range(4)]+[4])
assert order(frob)==2 and not even(frob) and sum(frob[i]!=i for i in range(5))==2
assert len(closure(list(G4)+[frob],5))==120
assert len(G4)//len(B4)==5 and len(Q)//len(G4)==3
print("SL2 projective residues 60= A5 and 12= A4, abelian C3 quotient, CRT pairs 12.")
print("Base index60 cusp image12; new index180 cusp image36: exactly five cusps both.")
print("Frobenius swaps the two roots of x²+x+1, adjoining gives full S5; degree3 and exact volume ratio3.")
