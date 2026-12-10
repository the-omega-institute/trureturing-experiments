"""Rational interval certificate of the unique three-standing critical ray."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb
import json
from pathlib import Path
from runpy import run_path

TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
THREE_SHA = "c41ee8757f3dff6fe377a5d0f889e8456ee3de73d1805123ff141fa9387ad274"
BRACKET_SHA = "e85310fbf7d9ddb7911401bafb3276cf347bf90fd71de98d5a792853ff4e54cb"
GRAM_SHA = "1ce0913a3a55d3a52d8517ae506bdbe1b50a25c4498ed034e01c552f27af1cfa"
GRID=10**45


class Interval:
    """Exact closed interval using outward rational grid rounding."""
    def __init__(self, low=0, high=None):
        low=Q(low);high=low if high is None else Q(high)
        assert low<=high
        self.low=Q(low*GRID//1,GRID)
        self.high=Q(-((-high*GRID)//1),GRID)

    @staticmethod
    def lift(value):
        return value if isinstance(value,Interval) else Interval(value)

    def __add__(self, other):
        other=self.lift(other)
        return Interval(self.low+other.low,self.high+other.high)
    __radd__=__add__

    def __neg__(self):
        return Interval(-self.high,-self.low)

    def __sub__(self,other):
        return self+-self.lift(other)

    def __rsub__(self,other):
        return self.lift(other)+-self

    def __mul__(self,other):
        other=self.lift(other)
        values=(self.low*other.low,self.low*other.high,
                self.high*other.low,self.high*other.high)
        return Interval(min(values),max(values))
    __rmul__=__mul__

    def __truediv__(self,other):
        other=self.lift(other)
        assert other.low*other.high>0,(other.low,other.high)
        return self*Interval(1/other.high,1/other.low)

    def __pow__(self,power):
        assert type(power) is int and power>=0
        out=Interval(1)
        for _ in range(power):
            out=out*self
        return out

    def abs_upper(self):
        return max(abs(self.low),abs(self.high))


def polynomial_derivative(poly,index):
    result={}
    for powers,c in poly.items():
        if powers[index]:
            key=list(powers)
            key[index]-=1
            result[tuple(key)]=c*powers[index]
    return result


def polynomial_value(poly,point):
    result=Interval(0)
    for powers,co in poly.items():
        term=Interval(co)
        for x,n in zip(point,powers):
            if n:
                term=term*x**n
        result+=term
    return result


def scaled_polynomial(quartic):
    poly=defaultdict(Q)
    for m,row in quartic.items():
        for j,v in enumerate(row):
            if v:
                power=4*j-m[0]-m[2]-m[4]
                assert 0<=power<=12
                poly[(power,)+m]-=v
    return dict(poly)


def root_enclosure(poly,doc):
    restricted={}
    for powers,co in poly.items():
        p,*m=powers
        if m[2] or m[3]:
            continue
        key=(p,m[1],m[4],m[5])
        restricted[key]=restricted.get(key,Q(0))+co
    equations=[restricted]+[polynomial_derivative(restricted,i) for i in range(1,4)]
    jacobian=[[polynomial_derivative(f,i) for i in range(4)] for f in equations]
    center=list(map(Q,doc["center"]))
    radius=Q(doc["radius"])
    box=[Interval(x-radius,x+radius) for x in center]
    inv=[[Q(v,doc["inverse_denominator"]) for v in row] for row in doc["inverse"]]
    assert len(center)==4 and len(inv)==4 and all(len(row)==4 for row in inv)
    J=[[polynomial_value(j,box) for j in row] for row in jacobian]
    residual=[]
    for i in range(4):
        residual.append([
            Interval(int(i==j))-sum(inv[i][k]*J[k][j] for k in range(4))
            for j in range(4)])
    contraction=max(sum(v.abs_upper() for v in row) for row in residual)
    assert contraction<Q(1,2)
    center_values=[polynomial_value(f,list(map(Interval,center))) for f in equations]
    displacement=max(sum(inv[i][k]*center_values[k] for k in range(4)).abs_upper()
                     for i in range(4))
    assert displacement+contraction*radius<radius
    print("root contraction",float(contraction),"center displacement",float(displacement))
    return box


def shifted_polynomial(poly,root,lower_s=None):
    """Shift the five transverse projective coordinates at the exact root.

    If lower_s is given, evaluate the negative divided difference in s
    over [lower_s, root upper], without dividing by s*-s.
    """
    s,w1,a3,w3=root
    R=[Interval(1),w1,Interval(0),Interval(0),a3,w3]
    out=defaultdict(Interval)
    for powers,co in poly.items():
        l,*m=powers
        if lower_s is None:
            c=co*s**l
        elif l:
            x=Interval(lower_s,s.high)
            c=-co*sum(x**k*s**(l-1-k) for k in range(l))
        else:
            continue
        for exponents in product(*(range(m[i]+1) for i in range(1,6))):
            term=c
            first=m[0]
            for i,k in enumerate(exponents,1):
                term=term*comb(m[i],k)*R[i]**(m[i]-k)
                first+=m[i]-k
            out[(first,)+exponents]+=term
    return out


def gram_indices(exclude_square):
    monomials=[]
    for i,j in combinations_with_replacement(range(6),2):
        if exclude_square and i==j==0:
            continue
        m=[0]*6;m[i]+=1;m[j]+=1
        monomials.append(tuple(m))
    pairs=defaultdict(list)
    for i,left in enumerate(monomials):
        for j,right in enumerate(monomials):
            key=tuple(a+b for a,b in zip(left,right))
            pairs[key].append((i,j))
    return monomials,pairs


def critical_gram(coefficients,doc):
    monomials,pairs=gram_indices(True)
    assert len(monomials)==20 and len(doc["gram_seed"])==210
    # These omitted coefficients vanish exactly by the verified equation
    # F=0, its three odd-block projective derivatives, the exact even-mode
    # parity, and homogeneity. Check they are the intended six coefficients.
    omitted=set(coefficients)-set(pairs)
    expected={(4,0,0,0,0,0)}
    for i in range(1,6):
        m=[0]*6;m[0]=3;m[i]=1
        expected.add(tuple(m))
    assert omitted<=expected
    assert all(coefficients[m].low<=0<=coefficients[m].high for m in omitted)
    G=[[Interval(0) for _ in range(20)] for _ in range(20)]
    k=0
    for i in range(20):
        for j in range(i,20):
            G[i][j]=G[j][i]=Interval(Q(doc["gram_seed"][k],doc["gram_denominator"]))
            k+=1
    for m,entries in pairs.items():
        correction=(coefficients[m]-sum(G[i][j] for i,j in entries))/len(entries)
        for i,j in entries:
            G[i][j]=G[i][j]+correction
    return G


def interval_ldl(G):
    A=[row[:] for row in G]
    pivots=[]
    for k in range(len(A)):
        pivot=A[k][k]
        assert pivot.low>0,(k,float(pivot.low),float(pivot.high))
        pivots.append(pivot.low)
        for i in range(k+1,len(A)):
            for j in range(i,len(A)):
                A[j][i]=A[i][j]=A[i][j]-A[i][k]*A[j][k]/pivot
    return min(pivots)


def divided_gram(coefficients):
    monomials,pairs=gram_indices(False)
    G=[[Interval(0) for _ in range(21)] for _ in range(21)]
    for m,entries in pairs.items():
        value=coefficients[m]/len(entries)
        for i,j in entries:
            G[i][j]=value
    return G


def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    parser.add_argument("--two",type=Path,default=sibling/"radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--three",type=Path,default=sibling/"radiation-three-standing-threshold-obstruction/ch39-radiation-three-standing-threshold-obstruction.py")
    parser.add_argument("--bracket",type=Path,default=sibling/"radiation-three-standing-global-bracket/ch39-radiation-three-standing-global-bracket.py")
    parser.add_argument("--bracket-seeds",type=Path,default=sibling/"radiation-three-standing-global-bracket/gram-seeds.json")
    parser.add_argument("--seeds",type=Path,default=Path(__file__).with_name("critical-seeds.json"))
    args=parser.parse_args()
    for path,digest in ((args.two,TWO_SHA),(args.three,THREE_SHA),
                        (args.bracket,BRACKET_SHA),(args.bracket_seeds,GRAM_SHA)):
        assert sha256(path.read_bytes()).hexdigest()==digest
    two,three,bracket=map(lambda p:run_path(str(p)),(args.two,args.three,args.bracket))
    cubic,quartic=three["tables"](two["FourierPolynomial"],two["interpolate"])
    assert all((m[2]+m[3])%2==0 for m in quartic)
    # Odd-block cubic vanishes by the translation symmetry.
    assert all(m[2]+m[3]>0 for m in cubic)

    # Independently replay global positivity through the lower rational S.
    prior=json.loads(args.bracket_seeds.read_text())
    lower=Q(*prior["upper_s"])
    assert lower==Q(2959,10000)
    controls=bracket["exact_bernstein_controls"](quartic,lower)
    _,pairs=bracket["quadratic_indices"]()
    for k,seed in enumerate(prior["seeds"]):
        G=bracket["exact_gram"](seed,prior["denominator"],pairs,controls[k])
        assert bracket["ldl_positive"](G)>Q(1,10**8)

    poly=scaled_polynomial(quartic)
    doc=json.loads(args.seeds.read_text())
    root=root_enclosure(poly,doc)
    s=root[0]
    assert s.low>lower
    assert s.high**4<Q(1917,250000)
    critical=critical_gram(shifted_polynomial(poly,root),doc)
    critical_pivot=interval_ldl(critical)
    print("critical 20x20 minimum lower pivot",float(critical_pivot))

    # For each s in [lower,s*), write P_s=P_*+d D_s. The full
    # Gram on a0^2 plus the previous 20 monomials has upper-left
    # d D00 and Schur complement G_*+d (D11-D10 D01/D00).
    D=divided_gram(shifted_polynomial(poly,root,lower))
    assert D[0][0].low>0
    dmax=s.high-lower
    schur_at_max=[
        [critical[i][j]+dmax*(D[i+1][j+1]-D[i+1][0]*D[0][j+1]/D[0][0])
         for j in range(20)] for i in range(20)]
    schur_pivot=interval_ldl(schur_at_max)
    print("divided-difference upper-left lower bound",float(D[0][0].low))
    print("maximum-distance Schur minimum lower pivot",float(schur_pivot))
    print("critical X interval",str(s.low**4),str(s.high**4))
    print("unique projective critical zero, definite projective Hessian, nonzero opening derivative")

if __name__=="__main__":
    main()
