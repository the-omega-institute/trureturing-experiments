"""Small prime alphabets supported by independent finite shell walks."""
from math import ceil, floor
from pathlib import Path
from runpy import run_path
import json

lift=run_path(str(Path(__file__).with_name("ch39-shell-seven-adic-walks.py")))
base=lift["source"]


def modular_orbit(matrix,modulus):
    v=(1,)*4
    rows=[]
    while v not in rows:
        rows.append(v)
        v=tuple(x%modulus for x in base["multiply"](matrix,v))
    return rows,rows.index(v)


def certificate():
    matrix=base["certificate"]()["quotient"]
    three,t3=modular_orbit(matrix,3)
    five,t5=modular_orbit(matrix,5)
    eight,t8=modular_orbit(matrix,8)
    assert all(v[0]%3 for v in three)
    assert all(v[1]%5 for v in five)
    assert t8==3 and eight[3:]==[(0,4,2,0),(4,4,6,0)]
    assert matrix[2] and sum(matrix[2])==16
    v1=base["multiply"](matrix,(1,)*4)
    v2=base["multiply"](matrix,v1)
    assert v1==(10,14,16,18) and v2==(160,216,234,252)
    # A joint denominator multiple of 2^37 needs valuations >=37 in all
    # degree classes. Class 16 gives r+3a; class 14 gives a+3b+2c.
    survivors=[]
    for r in range(1,18):
        for a in range(r+1):
            for b in range(r-a+1):
                c=r-a-b
                if r+3*a>=37 and a+3*b+2*c>=37:
                    survivors.append((a,b,c))
    assert survivors==[(7,10,0)] and 7+2*10<37
    lengths=[1]*7+[2]*9+[5]*2
    check=2**39
    vals=[1]*4
    for k in lengths:
        w=lift["counts"](matrix,k,check)
        vals=[a*b%check for a,b in zip(vals,w)]
    assert all(v%2**37==0 for v in vals)
    targets={}
    for label,(lo,hi) in base["parent"]["bands"].items():
        assert ceil(lo*2**36)>floor(hi*2**36)
        m=ceil(lo*2**37)
        assert m==floor(hi*2**37) and m%2==1
        targets[label]=m
    return dict(degrees=[10,14,16,18],mod3=dict(states=three,preperiod=t3),
                mod5=dict(states=five,preperiod=t5),mod8=dict(states=eight,preperiod=t8),
                smallest_prime_with_arbitrary_precision_at_bounded_replica_count=7,
                dyadic_depth_37_minimum_arbitrary_positive_length_replicas=18,
                witness_lengths=lengths,product_mod_2pow39=vals,dyadic_37_target_numerators=targets)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
