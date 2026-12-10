"""Exact discounted physical drift for the three-standing threshold."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from runpy import run_path

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "three": ("radiation-three-standing-threshold-obstruction", "c41ee8757f3dff6fe377a5d0f889e8456ee3de73d1805123ff141fa9387ad274"),
    "bracket": ("radiation-three-standing-global-bracket", "e85310fbf7d9ddb7911401bafb3276cf347bf90fd71de98d5a792853ff4e54cb"),
}

def drift(quartic, discount):
    result=defaultdict(Q)
    for m,row in quartic.items():
        for j,value in enumerate(row):
            result[m+(j,)]+=(2*j-discount)*value
            for a in (0,2,4):
                w=a+1
                if m[a]:
                    result[m+(j,)]-=2*m[a]*value
                    powers=list(m)
                    powers[a]-=1
                    powers[w]+=1
                    result[tuple(powers)+(j,)]-=Q(2,3)*m[a]*value
                if m[w]:
                    result[m+(j,)]+=m[w]*value
                    powers=list(m)
                    powers[w]-=1
                    powers[a]+=1
                    result[tuple(powers)+(j,)]+=3*m[w]*value
    return dict(result)

def controls(table, low, high, config_scale):
    output=[defaultdict(Q) for _ in range(4)]
    for powers,value in table.items():
        m,j=powers[:-1],powers[-1]
        v=value/config_scale**(m[0]+m[2]+m[4])
        for l in range(j+1):
            coefficient=v*comb(j,l)*low**(j-l)*(high-low)**l
            for k in range(l,4):
                output[k][m]+=coefficient*Q(comb(k,l),comb(3,l))
    return output

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--seeds",type=Path,default=Path(__file__).with_name("gram-seeds.json"))
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    two,three,bracket=(evidence[key] for key in ("two","three","bracket"))
    _,quartic=three["tables"](two["FourierPolynomial"],two["interpolate"])
    doc=json.loads(args.seeds.read_text())
    low,high=map(lambda a:Q(*a),doc["bounds"])
    config_scale=Q(*doc["configuration_scale"])
    discount=doc["discount"]
    assert (discount,low,high,config_scale)==(200,Q(383,50000),Q(96,12500),Q(2959,10000))
    table=drift(quartic,discount)
    # Check that the (1,2) restriction agrees with the previous exact
    # physical-drift implementation, coefficient by coefficient.
    restriction={m[:4]+(j,):v for m,row in quartic.items() if not(m[4] or m[5])
                             for j,v in enumerate(row) if v}
    expected=two["drift"](restriction,discount)
    actual={m[:4]+(m[-1],):v for m,v in table.items() if not(m[4] or m[5]) and v}
    assert actual==expected
    monomials,pairs=bracket["quadratic_indices"]()
    B=controls(table,low,high,config_scale)
    assert len(doc["seeds"])==4
    for k,seed in enumerate(doc["seeds"]):
        assert all(type(i) is int for i in seed)
        G=bracket["exact_gram"](seed,doc["denominator"],pairs,B[k])
        pivot=bracket["ldl_positive"](G)
        assert pivot>Q(1,10**5)
        print("drift control",k,"minimum exact LDL pivot",float(pivot))
    print("positive physical discounted drift on",low,high,"with discount",discount)

if __name__=="__main__":
    main()
