"""Exact degree-five floor moments and original Bernoulli prefix observations.

Normalized lattice-layer exchange preserves total degree. Original indices are
n=1,...,N, with the intercept A retained. Requires Python 3.12; no Lean proof.
"""
from fractions import Fraction as Q
from math import comb, factorial

POWERS = {
    0: {1: Q(1)},
    1: {2: Q(1,2), 1: Q(-1,2)},
    2: {3: Q(1,3), 2: Q(-1,2), 1: Q(1,6)},
    3: {4: Q(1,4), 3: Q(-1,2), 2: Q(1,4)},
    4: {5: Q(1,5), 4: Q(-1,2), 3: Q(1,3), 1: Q(-1,30)},
    5: {6: Q(1,6), 5: Q(-1,2), 4: Q(5,12), 2: Q(-1,12)},
}

def power_sum(p,n):
    return sum((c*n**j for j,c in POWERS[p].items()),Q(0))

def floor_moments(n,a,b,m):
    """sum k^p floor((a*k+b)/m)^q, 0<=k<n, p+q<=5, exactly."""
    assert n>=0 and m>0
    stack=[]
    while True:
        qa,ar=divmod(a,m);qb,br=divmod(b,m)
        top=(ar*(n-1)+br)//m if n and ar else 0
        stack.append((n,qa,qb,top))
        if ar==0 or top==0:break
        n,a,b,m=top,m,m+ar-1-br,ar
    child=None
    for n,qa,qb,top in reversed(stack):
        normal={(p,0):power_sum(p,n) for p in range(6)}
        for p in range(5):
            for q in range(1,6-p):
                value=power_sum(p,n)*top**q
                if top:
                    assert child is not None
                    for k in range(q):
                        for j,c in POWERS[p].items():
                            assert k+j<=p+q<=5
                            value-=comb(q,k)*c*child[k,j]
                normal[p,q]=value
        current={}
        for p in range(6):
            for q in range(6-p):
                value=Q(0)
                for i in range(q+1):
                    for j in range(q-i+1):
                        k=q-i-j
                        mult=factorial(q)//(factorial(i)*factorial(j)*factorial(k))
                        value+=mult*qa**i*qb**j*normal[p+i,k]
                assert value.denominator==1
                current[p,q]=int(value)
        child=current
    return child,len(stack)

def moments(A,S,N):
    """Return original X,Z,V,W,R; R=sum n^3*u, with the original intercept."""
    M,depth=floor_moments(N,A,A,S)
    def residue(j,w):
        return sum(comb(j,i)*(-S)**i*A**(j-i)*
                   sum(comb(j-i+w,l)*M[l,i] for l in range(j-i+w+1))
                   for i in range(j+1))
    R=[residue(j,0) for j in range(4)]
    Vres=[residue(j,1) for j in range(3)]
    Wres=[residue(j,2) for j in range(3)]
    Rres=[residue(j,3) for j in range(3)]
    mean=Q(1,6)-Q(1,6*S*S)
    X=Q(R[2],S*S)-Q(R[1],S)+N*mean
    Z=Q(R[3],S**3)-Q(3*R[2],2*S*S)+Q(R[1],2*S)
    V=Q(Vres[2],S*S)-Q(Vres[1],S)+N*(N+1)*mean/2
    W=Q(Wres[2],S*S)-Q(Wres[1],S)+N*(N+1)*(2*N+1)*mean/6
    cubic=Q(Rres[2],S*S)-Q(Rres[1],S)+N*N*(N+1)*(N+1)*mean/4
    return X,Z,V,W,cubic,depth
