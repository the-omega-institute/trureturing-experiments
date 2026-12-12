"""Exact degree-four floor moments and original Bernoulli prefix observations.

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
}

def power_sum(p,n):
    return sum((c*n**j for j,c in POWERS[p].items()),Q(0))

def floor_moments(n,a,b,m):
    """sum k^p floor((a*k+b)/m)^q, 0<=k<n, p+q<=4, exactly."""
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
        normal={(p,0):power_sum(p,n) for p in range(5)}
        for p in range(4):
            for q in range(1,5-p):
                value=power_sum(p,n)*top**q
                if top:
                    assert child is not None
                    for k in range(q):
                        for j,c in POWERS[p].items():
                            assert k+j<=p+q<=4
                            value-=comb(q,k)*c*child[k,j]
                normal[p,q]=value
        current={}
        for p in range(5):
            for q in range(5-p):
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
    """Return original X=sum u, Z=sum B3, V=sum n*u, W=sum n^2*u."""
    M,depth=floor_moments(N,A,A,S)
    def residue(j,w):
        return sum(comb(j,i)*(-S)**i*A**(j-i)*
                   sum(comb(j-i+w,l)*M[l,i] for l in range(j-i+w+1))
                   for i in range(j+1))
    R=[residue(j,0) for j in range(4)]
    Vres=[residue(j,1) for j in range(3)]
    Wres=[residue(j,2) for j in range(3)]
    mean=Q(1,6)-Q(1,6*S*S)
    X=Q(R[2],S*S)-Q(R[1],S)+N*mean
    Z=Q(R[3],S**3)-Q(3*R[2],2*S*S)+Q(R[1],2*S)
    V=Q(Vres[2],S*S)-Q(Vres[1],S)+N*(N+1)*mean/2
    W=Q(Wres[2],S*S)-Q(Wres[1],S)+N*(N+1)*(2*N+1)*mean/6
    return X,Z,V,W,depth,R,Vres,Wres

def controls(check):
    from itertools import product
    from math import gcd
    for n in range(18):
        check(power_sum(4,n)==sum(k**4 for k in range(n)), 'pure_fourth_power_sum')
    # Negative and oversized coefficients exercise Euclidean normalization.
    for n,m,a,b in product(range(8),range(1,8),range(-2,10),range(-2,5)):
        M,_=floor_moments(n,a,b,m)
        for p in range(5):
            for q in range(5-p):
                check(M[p,q]==sum(k**p*((a*k+b)//m)**q for k in range(n)),
                      'all_fifteen_degree_four_floor_moments_bruteforce')
    for S in range(2,14):
        for A in range(1,S):
            if gcd(A,S)!=1:continue
            for N in (0,1,S-1,S,S+2,2*S+1):
                X,Z,V,W,_,R,Vr,Wr=moments(A,S,N)
                xx=zz=vv=ww=Q(0)
                prefix=[Q(0)];up=[Q(0)]
                residues=[]
                for n in range(1,N+1):
                    r=n*A%S;f=Q(r,S)
                    u=f*f-f+Q(1,6)-Q(1,6*S*S)
                    xx+=u;zz+=f**3-Q(3,2)*f*f+f/2;vv+=n*u;ww+=n*n*u
                    residues.append(r);prefix.append(xx);up.append(u)
                check((X,Z,V,W)==(xx,zz,vv,ww), 'original_four_observations_bruteforce')
                check(R==[sum(r**j for r in residues) for j in range(4)] and
                      Vr==[sum(n*r**j for n,r in enumerate(residues,1)) for j in range(3)] and
                      Wr==[sum(n*n*r**j for n,r in enumerate(residues,1)) for j in range(3)],
                      'all_original_residue_powers_through_weight_two')
                for a in range(min(4,N)):
                    b=N;Xa=prefix[a]
                    Vdiff=sum((n*up[n] for n in range(a+1,b+1)),Q(0))
                    Wdiff=sum((n*n*up[n] for n in range(a+1,b+1)),Q(0))
                    rhs=(b*(b+1)*X-a*(a+1)*Xa-Wdiff+Vdiff)/2
                    check(rhs==sum((n*prefix[n] for n in range(a+1,b+1)),Q(0)),
                          'original_unreset_first_prefix_moment_identity')
