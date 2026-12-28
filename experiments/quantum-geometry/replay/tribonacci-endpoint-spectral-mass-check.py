"""Exact algebra/prefix controls for symbolic Tribonacci endpoint mass.

These are integer and rational symbolic checks only. The theorem's
uniform Fourier and Bessel estimates are proved in the accompanying note.
"""
from itertools import product
import sympy as sp

S=sp.Matrix([[1,1,0],[1,0,1],[1,0,0]])
assert S.det()==1
Sinv=S.inv()
assert all(x.is_Integer for x in Sinv)
signed_vectors=0
for t in product(range(-8,9),repeat=3):
    m=sp.Matrix(t)
    assert S*(Sinv*m)==m and Sinv*(S*m)==m
    signed_vectors+=1

# The three entries of M(y)d(y) as Laurent-polynomial identities
# in z_a=e(y_a), z_b=e(y_b), z_c=e(y_c).
a,b,c=sp.symbols('a b c')
M=sp.Matrix([[1,a,0],[1,0,a],[1,0,0]])
d=sp.Matrix([a-1,b-1,c-1])
expected=sp.Matrix([a*b-1,a*c-1,a-1])
assert all(sp.expand(x)==0 for x in M*d-expected)
assert M.det()==a*a

# Exact Perron row/column and projection identities in Q(t), t=1/beta.
t=sp.symbols('t')
pol=t**3+t**2+t-1
def zero(x):
    num,den=sp.fraction(sp.cancel(x))
    return sp.rem(num,pol,t)==0 and sp.rem(den,pol,t)!=0
f=sp.Matrix([[t,t*t,t**3]])
g=sp.Matrix([1,1/t-1,t])
g=g/(f*g)[0]
assert all(zero(x) for x in f*S-f/t)
assert all(zero(x) for x in S*g-g/t)
assert zero((f*g)[0]-1) and zero(sum(f)-1)
P=sp.eye(3)-g*f
assert all(zero(x) for x in P*P-P)
assert all(zero(x) for x in P*S-S*P)
assert all(zero(x) for x in f*S*P)

# Verify literal prefix decomposition by full words. At most one block
# of each substitution level (each image length <=2).
sigma={0:(0,1),1:(0,2),2:(0,)}
levels=[[(letter,) for letter in range(3)]]
counts=[[(int(letter==0),int(letter==1),int(letter==2))
         for letter in range(3)]]
for n in range(1,17):
    levels.append([sum((levels[-1][a] for a in sigma[b]),())
                   for b in range(3)])
    counts.append([tuple(sum(counts[-1][a][k] for a in sigma[b])
                         for k in range(3)) for b in range(3)])
for n in range(17):
    assert tuple(int(x) for x in S**n*sp.ones(3,1))==tuple(map(len,levels[n]))
    for a in range(3):
        assert counts[n][a]==tuple(levels[n][a].count(k) for k in range(3))

def proper_prefix(n,a,size):
    assert 0<=size<len(levels[n][a])
    if n==0:
        assert size==0
        return []
    blocks=[]
    for j in sigma[a]:
        L=len(levels[n-1][j])
        if size<L:
            return blocks+proper_prefix(n-1,j,size)
        blocks.append((n-1,j))
        size-=L
    raise AssertionError("not a proper prefix")

W=levels[16][0]
prefix=[0,0,0]
prefix_checks=0
for j,letter in enumerate(W):
    blocks=proper_prefix(16,0,j)
    assert len({n for n,_ in blocks})==len(blocks)
    assert tuple(sum(counts[n][a][k] for n,a in blocks)
                 for k in range(3))==tuple(prefix)
    prefix[letter]+=1
    prefix_checks+=1
print({"signed_inverse_vectors":signed_vectors,"polynomial_identities":4,
       "exact_perron_projection_identities":29,
       "literal_prefix_checks":prefix_checks,"substitution_depth":16})
