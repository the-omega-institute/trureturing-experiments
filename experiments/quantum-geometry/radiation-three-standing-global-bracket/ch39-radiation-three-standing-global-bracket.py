"""Verify exact positive Gram representations of the Bernstein controls."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import comb
from pathlib import Path
from runpy import run_path

TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
THREE_SHA = "c41ee8757f3dff6fe377a5d0f889e8456ee3de73d1805123ff141fa9387ad274"

def exact_bernstein_controls(quartic, upper_s):
    controls=[defaultdict(Q) for _ in range(13)]
    for monomial,row in quartic.items():
        configuration_degree=monomial[0]+monomial[2]+monomial[4]
        for j,value in enumerate(row):
            if not value:
                continue
            power=4*j-configuration_degree
            assert 0<=power<=12
            for k in range(power,13):
                controls[k][monomial]-=(
                    value*upper_s**power*Q(comb(k,power),comb(12,power)))
    return controls

def quadratic_indices():
    monomials=[]
    for i,j in combinations_with_replacement(range(6),2):
        powers=[0]*6
        powers[i]+=1
        powers[j]+=1
        monomials.append(tuple(powers))
    pairs=defaultdict(list)
    for a,left in enumerate(monomials):
        for b,right in enumerate(monomials):
            pairs[tuple(x+y for x,y in zip(left,right))].append((a,b))
    return monomials,pairs

def exact_gram(seed,denominator,pairs,control):
    assert len(seed)==231
    G=[[Q(0) for _ in range(21)] for _ in range(21)]
    k=0
    for i in range(21):
        for j in range(i,21):
            G[i][j]=G[j][i]=Q(seed[k],denominator)
            k+=1
    for monomial,entries in pairs.items():
        target=control.get(monomial,Q(0))
        correction=(target-sum(G[i][j] for i,j in entries))/len(entries)
        for i,j in entries:
            G[i][j]+=correction
        assert sum(G[i][j] for i,j in entries)==target
    assert all(G[i][j]==G[j][i] for i in range(21) for j in range(21))
    return G

def ldl_positive(G):
    A=[row[:] for row in G]
    pivots=[]
    for k in range(len(A)):
        pivot=A[k][k]
        assert pivot>0,(k,pivot)
        pivots.append(pivot)
        for i in range(k+1,len(A)):
            for j in range(i,len(A)):
                A[j][i]=A[i][j]=A[i][j]-A[i][k]*A[j][k]/pivot
    return min(pivots)

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    parser.add_argument("--two",type=Path,default=sibling/"radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--three",type=Path,default=sibling/"radiation-three-standing-threshold-obstruction/ch39-radiation-three-standing-threshold-obstruction.py")
    parser.add_argument("--seeds",type=Path,default=Path(__file__).with_name("gram-seeds.json"))
    args=parser.parse_args()
    assert sha256(args.two.read_bytes()).hexdigest()==TWO_SHA
    assert sha256(args.three.read_bytes()).hexdigest()==THREE_SHA
    two,three=run_path(str(args.two)),run_path(str(args.three))
    _,quartic=three["tables"](two["FourierPolynomial"],two["interpolate"])
    doc=json.loads(args.seeds.read_text())
    upper_s=Q(*doc["upper_s"])
    assert upper_s==Q(2959,10000)
    assert doc["denominator"]==10**10
    assert len(doc["seeds"])==13
    controls=exact_bernstein_controls(quartic,upper_s)
    monomials,pairs=quadratic_indices()
    assert len(monomials)==21 and len(pairs)==126
    bound=Q(1,10**8)
    for k,seed in enumerate(doc["seeds"]):
        assert all(type(i) is int for i in seed)
        G=exact_gram(seed,doc["denominator"],pairs,controls[k])
        pivot=ldl_positive(G)
        assert pivot>bound
        print("control",k,"minimum LDL pivot",float(pivot))
    upper_X=Q(1917,250000)
    witness=(1000,76,0,0,-102,573)
    value=three["evaluate"](quartic,upper_X,witness)
    assert value>0
    assert upper_s**4<upper_X
    print("certified lower X",upper_s**4,"upper X",upper_X)
    print("positive witness",value)
    print("width",upper_X-upper_s**4)

if __name__=="__main__":
    main()
