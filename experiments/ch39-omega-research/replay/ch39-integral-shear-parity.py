"""Exact flux minima on dyadic samples and closed-cell candidate bounds in one parity class."""
from fractions import Fraction
from itertools import combinations, product
import argparse
import json
from math import isqrt

DEN=128
PAIRS=list(combinations(range(4),2))
G=[[1+int(i==j) for j in range(4)] for i in range(4)]
W=[[G[i][k]*G[j][l]-G[i][l]*G[j][k] for k,l in PAIRS] for i,j in PAIRS]


def norm(x):
    return sum(z*z for z in x)+sum(y*y for y in contraction(x))


def contraction(x):
    # The root basis vectors are e_i-e_5. The extra four wedge coordinates
    # in R^5 are the signed divergences of the six oriented edge entries.
    v=[0]*4
    for (i,j),a in zip(PAIRS,x):
        v[i]-=a
        v[j]+=a
    return v


def displacement(x):
    # T_s=I+s (e_1-e_2)(e_3-e_4)^t on the ambient zero-sum space.
    n=[0]*4
    for (i,j),v in zip(PAIRS,x):
        b=(0,0,1,-1)
        n[j]+=b[i]*v
        n[i]-=b[j]*v
    a=(1,-1,0,0)
    return tuple(a[i]*n[j]-a[j]*n[i] for i,j in PAIRS)


def poly(x):
    y=displacement(x)
    A,C=norm(x),norm(y)
    B=norm([i+j for i,j in zip(x,y)])-A-C
    return A,B,C


def minimum(tile):
    if not 1<=tile<=63:
        raise ValueError('nonzero exterior parity class')
    mask=tuple(tile>>i&1 for i in range(6))
    seeds={poly(x) for x in product(*[(-1,1) if v else (0,) for v in mask])}
    # A fixed candidate bounds the entire closed domain using its two endpoints.
    U4=min(4*A+2*abs(B)+C for A,B,C in seeds)
    cap=U4  # ||wedge^2 T_s^{-1}|| <= 2, hence Q0 <= 4 max_s Q_s.
    cutoff=isqrt(cap)
    bounds=[range(-cutoff+((-cutoff-bit)%2),cutoff+1,2) for bit in mask]
    polynomials={}
    for x in product(*bounds):
        if next((a for a in x if a),0)<=0 or sum(a*a for a in x)>cap or norm(x)>cap:
            continue
        A,B,C=poly(x)
        # The universal upper energy is U4/4; eliminate using a linear lower bound.
        if 4*A-2*abs(B)>U4:
            continue
        polynomials.setdefault((A,B,C),[]).append(x)
    if not polynomials:
        raise ArithmeticError('empty candidate set')
    samples=[]
    for j in range(-DEN//2,DEN//2+1):
        nums={p:p[0]*DEN**2+p[1]*j*DEN+p[2]*j*j for p in polynomials}
        q=min(nums.values())
        samples.append(dict(numerator=q,vectors=sum(len(polynomials[p])*2 for p,y in nums.items() if y==q)))
    # On each adjacent pair of dyadic samples test the complete quadratic
    # differences, including any interior vertex. Keep only certified winners.
    certified=[]
    def min_scaled(A,B,C,j):
        ends=[A*DEN**2+B*k*DEN+C*k*k for k in (j,j+1)]
        if C>0 and 2*C*j < -B*DEN < 2*C*(j+1):
            return min(*ends,Fraction((4*A*C-B*B)*DEN**2,4*C))
        return min(ends)
    for j in range(-DEN//2,DEN//2):
        mid=2*j+1
        def key(p):
            return p[0]*(2*DEN)**2+p[1]*mid*2*DEN+p[2]*mid**2
        candidate=min(polynomials,key=key)
        if all(min_scaled(*[x-y for x,y in zip(p,candidate)],j)>=0 for p in polynomials):
            certified.append(candidate)
        else:
            certified.append(None)
    return dict(parity=tile,denominator=DEN,total_norm_cutoff=cap,
                orientation_pairs=sum(map(len,polynomials.values())),samples=samples,
                cells=certified)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('parity',type=int)
    print(json.dumps(minimum(cli.parse_args().parity),separators=(',',':')))
