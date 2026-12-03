"""Classify the maximal common seven-adic precision of one, two and three walks."""
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path
import json

lift=run_path(str(Path(__file__).with_name("ch39-shell-seven-adic-walks.py")))
prime=7


def certificate():
    matrix=lift["source"]["certificate"]()["quotient"]
    modulus=prime**3
    period=342*prime**2
    v=(1,)*4
    profiles=set()
    covered={}
    for k in range(1,period+1):
        v=tuple(z%modulus for z in lift["source"]["multiply"](matrix,v))
        # An entry divisible by 343 can be arbitrarily large for this upper
        # test. Cap all valuations at 7, one more than the universal 3*2 bound.
        profile=tuple(7 if x==0 else 2 if x%49==0 else 1 if x%7==0 else 0 for x in v)
        assert profile.count(7)<=1
        profiles.add(profile)
        if any(x>=2 for x in profile):
            for i in range(4):
                for j in range(i):
                    if min(profile[i],profile[j])>=2:
                        pair=f"{j},{i}"
                        covered[pair]=covered.get(pair,0)+1
    assert v==(1,)*4
    witnesses=[(1,),(8,13),(127,640,5698)]
    found=[]
    for lengths in witnesses:
        r=len(lengths)
        bound=max(min(map(sum,zip(*group))) for group in combinations_with_replacement(profiles,r))
        assert bound<7
        m=prime**(bound+1)
        product=[1]*4
        for k in lengths:
            row=lift["counts"](matrix,k,m)
            product=[a*b%m for a,b in zip(product,row)]
        assert all(v%prime**bound==0 for v in product) and any(product)
        found.append(dict(walks=r,exact_max_common_exponent=bound,
                          witness_lengths=lengths,product_counts_mod_next_power=product))
    assert [row["exact_max_common_exponent"] for row in found]==[0,1,4]
    return dict(residue_modulus=modulus,complete_length_period=period,
                distinct_optimistic_profiles=len(profiles),pairs_divisible_by_49=covered,
                maxima=found,minimum_for_all_precisions=4)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
