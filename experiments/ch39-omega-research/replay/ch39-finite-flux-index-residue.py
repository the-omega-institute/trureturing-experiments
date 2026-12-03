"""Recover the signed index modulo the plaquette denominator from real traces."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path
import json


def certificate():
    model=run_path(str(Path(__file__).with_name("ch39-five-step-orientation-loop.py")))
    pf,split,scale=model["pfaffian"],model["split_frame"],model["scale"]
    S,L=model["SHORT"],model["LONG"]
    frame=split(S,L)
    negative=split(scale(-1,S),L)
    G=(0,0,0,0,-1,-1)
    assert pf(G)==0 and sum(G)%2==0
    # Quarter-flux on the two traversals of a pair of labelled plaquettes.
    m=4
    cosine=(1,0,-1,0)
    def moment(f,i,j,k,l):
        return sum(cosine[(k*line[i]+l*line[j])%m] for line in f)
    def weight(k,l):
        return Fraction(sum((a*b%m)*cosine[(a*k+b*l)%m]
                            for a,b in product(range(m),repeat=2)),m*m)
    terms={}
    for k,l in product(range(m),repeat=2):
        key=min((k,l),((-k)%m,(-l)%m))
        terms[key]=terms.get(key,Fraction(0))+weight(k,l)
    terms={key:w for key,w in terms.items() if w}
    def residue(f):
        value=sum(sign*w*moment(f,i,j,k,l) for i,j,sign in ((0,5,1),(1,4,-1),(2,3,1))
                  for (k,l),w in terms.items())
        assert value.denominator==1
        return int(value)%m
    for a,b in product(range(m),repeat=2):
        assert sum(w*cosine[(k*a+l*b)%m] for (k,l),w in terms.items())==a*b%m
    for f in (frame,negative):
        assert residue(f)==sum(map(pf,f))%m
    tested=[]
    for n,k in product((1,2,3,4,7),(-2,-1,1,2)):
        changed=[list(v) for v in frame]
        for i,d in enumerate(G):
            changed[1][i]+=k*n*n*d
            changed[2][i]-=k*n*n*d
        assert [sum(v[i] for v in changed) for i in range(6)]==[0]*6
        index=sum(map(pf,changed))
        assert index==3+k*n*n
        if n==2:
            assert residue(changed)==3
        tested.append([n,k,index])
    steps=model["STEPS"]
    for order in permutations(range(5)):
        word=[steps[i] for i in order]
        area=[sum(a[i]*b[j]-a[j]*b[i] for n,a in enumerate(word) for b in word[n+1:])
              for i,j in model["PAIRS"]]
        assert all(v%2==1 for v in area)
        assert sum(a*g for a,g in zip(area,G))%2==0
    return dict(half_grid_modulus=4,original_residue=residue(frame),reflected_residue=residue(negative),
                weights_on_unnormalized_real_traces={f"{k},{l}":str(w) for (k,l),w in terms.items()},
                invisible_flux_increment=G,original_index=3,index_lifts_tested=tested)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
