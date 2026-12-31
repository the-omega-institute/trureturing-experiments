#!/usr/bin/env python3
"""Exact replay for Lipka–Ulas Q5.7 (no dependencies)."""
def t(n):
    return (-1)**n.bit_count()
def v2(n):
    assert n>0
    return (n & -n).bit_length()-1
def a(k):
    return 1+(-1)**(1+v2(k))
def mv(a,u,v):
    return a*u+v,u+v
def matword(seq):
    u,v,c,d=1,0,0,1
    for aa in seq:
        u,v,c,d=aa*u+c,aa*v+d,u+c,v+d
    return u,v,c,d
N=8192
h=[0,1]
for n in range(2,4*N+4):
    h.append(t(n)*h[-1]+h[-2])
H=[-h[2*n] for n in range((len(h)+1)//2)]
for n in range(2,len(H)):
    assert H[n]==H[n-1]+(-1)**v2(n)*H[n-2]
    assert t(n)*t(n-1)==-(-1)**v2(n)
    assert h[2*n+1]==-t(n)*h[2*n-2]
u,v=0,1
V=[(u,v)]
for k in range(1,N+1):
    u,v=mv(a(k),u,v)
    V.append((u,v))
    assert 3*u>=v and u<=2*v and v>0
    assert u==abs(h[4*k])==abs(h[4*k+3])
    assert v==abs(h[4*k-2])==abs(h[4*k+1])
blocks=0
for m in range(0,14):
    P=2**m
    _,_,c,d=matword([a(j) for j in range(1,P)]+[0])
    assert 0<c<=d
    for i in range(N//P):
        actual=matword(a(i*P+j) for j in range(1,P+1))
        assert actual[2:]==(c,d)
        u,v=V[i*P]
        assert V[(i+1)*P][1]==c*u+d*v
        assert d*v<=V[(i+1)*P][1]<=(2*c+d)*v<=3*d*v
        blocks+=1
P=2**14
_,_,c,d=matword([a(j) for j in range(1,P)]+[0])
q=100000; e=4*P
assert 115229**e < d*q**e
assert (2*c+d)*q**e < 115232**e
print('PASS paired recurrence, N=',N,'dyadic blocks=',blocks,'d bit length=',d.bit_length())
print('exact g bracket: 115229/100000 < g < 115232/100000')
