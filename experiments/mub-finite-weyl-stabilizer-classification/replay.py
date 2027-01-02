"""Exact Pauli replay for arbitrary finite Weyl-stabilizer no-go.
Sparse canonical Pauli algebra over Gaussian integers, without dense matrices.
All coefficient tests take place in actual faithful 8-qubit Pauli representation.
The proof for arbitrary rank, dimension and finite abelian label groups is analytic.
"""
from itertools import product, permutations
from fractions import Fraction
# Canonical monomial X^x Z^z; multiplication sign from Z^z X^x'.
def add(A,B):
    C=A.copy()
    for k,v in B.items():
        C[k]=C.get(k,0)+v
        if C[k]==0:del C[k]
    return C
def scale(A,c):return {k:v*c for k,v in A.items() if v*c}
def mul(A,B):
    C={}
    for (x,z),a in A.items():
      for (y,w),b in B.items():
        key=(x^y,z^w)
        C[key]=C.get(key,0)+a*b*(-1)**((z&y).bit_count())
    return {k:v for k,v in C.items() if v}
I={(0,0):1}
def prodp(ws):
    C=I
    for w in ws:C=mul(C,w)
    return C
def summ(ws):
    C={}
    for w in ws:C=add(C,w)
    return C
def H(A):
    return {(x,z):v.conjugate()*(-1)**((x&z).bit_count()) for (x,z),v in A.items()}
def bits(i):return (i&1,(i>>1)&1)
def form(x,y,b):
    a,c=bits(x);d,e=bits(y)
    return (a*d+c*e+b*a*e+(1-b)*c*d)%2
sign_controls=0
for a,b,c in product((0,1),repeat=3):
    signs=[]
    for p in permutations(range(3)):
        v=0
        for i,j in [(0,1),(0,2),(1,2)]:
            if p.index(i)>p.index(j):v^={(0,1):a,(0,2):b,(1,2):c}[i,j]
        signs.append((-1)**v)
    t=sum(signs)
    assert (t==0)==bool((a+b+c)%2)
    if a+b+c==2:assert abs(t)==2
    sign_controls+=1
# 4 settings, each commuting pair of monomials, with perfect pairing at L0.
# Any alternating Gram on 8 independent labels is realized by X_i Z^{column},
# adding earlier z coordinates to each new x generator.
cases=triples=fourier=literal=0
for b12,b13,b23 in product((0,1),repeat=3):
    G=[[0]*8 for _ in range(8)]
    def ent(i,j,v):G[i][j]=G[j][i]=v
    for j in range(1,4):
      for a,b in product(range(2),repeat=2):ent(a,2*j+b,int(a==b))
    for (j,k),b in [((1,2),b12),((1,3),b13),((2,3),b23)]:
      for a,c in product(range(2),repeat=2):ent(2*j+a,2*k+c,form(1<<a,1<<c,b))
    gens=[{(1<<i,sum(G[i][j]<<j for j in range(i))):1} for i in range(8)]
    for i in range(8):
        assert H(gens[i])==gens[i] and mul(gens[i],gens[i])==I
        for j in range(8):
            assert mul(gens[i],gens[j])==scale(mul(gens[j],gens[i]),(-1)**G[i][j])
    Ws=[[prodp(gens[2*j+a] for a in range(2) if (x>>a)&1) for x in range(4)] for j in range(4)]
    Ps=[[scale(summ(scale(Ws[j][x],(-1)**((out&x).bit_count())) for x in range(4)),Fraction(1,4)) for out in range(4)] for j in range(4)]
    for j in range(4):
        assert summ(Ps[j])==I
        assert all(mul(Ps[j][a],Ps[j][b])==(Ps[j][a] if a==b else {}) for a,b in product(range(4),repeat=2))
    for a in range(4):
      P=Ps[0][a]
      for j in range(1,4):
        for b in range(4):assert prodp([P,Ps[j][b],P])==scale(P,Fraction(1,4))
      for j,k in [(1,2),(1,3),(2,3)]:
        for b,c in product(range(4),repeat=2):
          val=summ(prodp([P,Ps[j][b],Ps[k][c],P]) for j,k,b,c in ((j,k,b,c),(k,j,c,b)))
          assert val==scale(P,Fraction(2,16));triples+=1
      selected={}
      if a==0:
        for b,c,d in product(range(4),repeat=3):
          selected[b,c,d]=summ(prodp([P]+list(q)+[P]) for q in permutations([Ps[1][b],Ps[2][c],Ps[3][d]]))
          literal+=1
      for x,y,z in permutations((1,2,3)):
        # direct transformed coefficient in actual Weyl monomials and projection.
        coeff=summ(prodp([P]+list(p)+[P]) for p in permutations([Ws[1][x],Ws[2][y],Ws[3][z]]))
        # literal Fourier transform of actual selected projector cycles.
        if a==0:
          expanded={}
          for (b,c,d),cs in selected.items():
            sign=(-1)**((b&x).bit_count()+(c&y).bit_count()+(d&z).bit_count())
            expanded=add(expanded,scale(cs,sign))
          assert expanded==coeff
        b=form(x,y,b12)^form(x,z,b13)^form(y,z,b23)
        assert bool(coeff)==(b==0)
        assert prodp([P,Ws[1][x],Ws[2][y],Ws[3][z],P])
        fourier+=1
      # Swapping two distinct labels always toggles the parity, for every case.
      for x,y,z in permutations((1,2,3)):
        p=form(x,y,b12)^form(x,z,b13)^form(y,z,b23)
        q=form(y,x,b12)^form(y,z,b13)^form(x,z,b23)
        assert p^q==1
    cases+=1
print('sign patterns',sign_controls,'Gram cases',cases,'actual anchor triple checks',triples,'four-cycle Fourier coefficients',fourier,'literal selected cycles',literal,'PASS')
# Independent check of diagonal bilinear condition at s=3 (proof scales by
# restricting any higher-dimensional form to 3 independent vectors).
for m in range(1<<9):
    def diag(x):return sum((m>>(3*i+j))&1 for i,j in product(range(3),repeat=2) if x>>i&1 and x>>j&1)%2
    assert any(diag(x)==0 for x in range(1,8))
print('all 512 quadratic bilinear forms on F2^3 fail nonzero-one diagonal: PASS')
# Literal irreducible 3-qubit triple; exact Gaussian rational coefficients.
from sympy import I as imag
G0=[{(0,1):1},{(0,2):1}]
G1=[{(1,0):1},{(2,0):1}]
# Y1 Z2 X3, Y2 Z3: one i phase per Y.
G2=[{(1|4,1|2):imag},{(2,2|4):imag}]
GG=[G0,G1,G2]
for g,h in GG:
    assert H(g)==g and H(h)==h and mul(g,g)==I and mul(h,h)==I and mul(g,h)==mul(h,g)
W=[[prodp(GG[j][a] for a in range(2) if x>>a&1) for x in range(4)] for j in range(3)]
P=[[scale(summ(scale(W[j][x],(-1)**((out&x).bit_count())) for x in range(4)),Fraction(1,4)) for out in range(4)] for j in range(3)]
# SymPy canonical exact sums may need expansion; every coefficient is Q(i).
from sympy import expand
def canon(A):
    return {k:expand(v) for k,v in A.items() if expand(v)!=0}
pc=tc=0
for j in range(3):
    assert canon(summ(P[j]))==I
    for a,b in product(range(4),repeat=2):
        assert canon(mul(P[j][a],P[j][b]))==canon(P[j][a] if a==b else {})
    for k in range(3):
      if j!=k:
        for a,b in product(range(4),repeat=2):
          assert canon(prodp([P[j][a],P[k][b],P[j][a]]))==canon(scale(P[j][a],Fraction(1,4)))
          pc+=1
    k,l=[x for x in range(3) if x!=j]
    for a,b,c in product(range(4),repeat=3):
      assert canon(summ([prodp([P[j][a],P[k][b],P[l][c],P[j][a]]),prodp([P[j][a],P[l][c],P[k][b],P[j][a]])]))==canon(scale(P[j][a],Fraction(2,16)))
      tc+=1
print('actual 3-qubit core pair and triple checks',pc,tc,'PASS')
