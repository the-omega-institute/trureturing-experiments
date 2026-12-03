"""Exact subset-sum and all-depth tests for terminal events of two shell walks."""
from bisect import bisect_left
from fractions import Fraction
from math import lcm
from pathlib import Path
from runpy import run_path
import json

HERE=Path(__file__).resolve().parent
top=(Fraction('0.862106278470'), Fraction('0.862106278474'))
bands={"top":top, "squared_top":tuple(x*x for x in top)}
shell=run_path(str(HERE/"ch39-shell-clock-holonomy.py"))


def sums(entries):
    result=[0]
    for entry in entries:
        result.extend(x+entry for x in result[:])
    return result


def nearest_mass(row, target):
    """Numerator (over sum(row)) of the event closest to a fixed rational target."""
    total=sum(row)
    mid=len(row)//2
    second=sorted(sums(row[mid:]))
    goal=target.numerator*total
    denom=target.denominator
    best=0
    for first in set(sums(row[:mid])):
        right=bisect_left(second,-((first*denom-goal)//denom))
        for j in range(max(0,right-1),min(len(second),right+1)):
            mass=first+second[j]
            if abs(mass*denom-goal)<abs(best*denom-goal):
                best=mass
    return Fraction(best,total)


def band_gap(value, band):
    return max(band[0]-value,value-band[1],Fraction(0))


def certify(kernel, neighbors):
    n=len(neighbors)
    counts=[[int(i==j) for j in range(n)] for i in range(n)]
    degrees=list(map(len,neighbors))
    common=lcm(*degrees)
    weights=[(1 if kernel=="equal_complete_walks" else common//deg) for deg in degrees]
    closest={}
    result={}
    for depth in range(65):
        totals=list(map(sum,counts))
        ref=counts[0]
        spread=max(Fraction(sum(abs(a*totals[0]-b*total) for a,b in zip(row,ref)),
                            2*total*totals[0]) for row,total in zip(counts,totals))
        for label,band in bands.items():
            if label in result:continue
            mid=sum(band)/2
            r=nearest_mass(ref,mid)
            gap=band_gap(r,band)
            if gap>spread:
                result[label]=dict(invariant_from_depth=depth,reference_probability=str(r),
                                   reference_gap=str(gap),total_variation_upper=str(spread),
                                   all_future_gap=str(gap-spread))
                continue
            for i,row in enumerate(counts):
                p=nearest_mass(row,mid) if i else r
                dist=band_gap(p,band)
                if label not in closest or dist<closest[label][0]:
                    closest[label]=(dist,depth,i,p)
        if len(result)==len(bands):break
        counts=[[w*sum(counts[j][h] for j in neighbors[i]) for h in range(n)]
                for i,w in enumerate(weights)]
    if len(result)!=len(bands):raise ArithmeticError("no invariant bound by depth 64")
    for label,entry in result.items():
        distance,depth,i,p=closest[label]
        entry.update(transient_min_gap=str(distance),transient_depth=depth,transient_site=i,
                     transient_probability=str(p),uniform_gap=str(min(distance,Fraction(entry["all_future_gap"]))))
    assert all(Fraction(item["uniform_gap"]) > 0 for item in result.values())
    return result


def certificate():
    coords,edges,_=shell["build"]()
    neighbors=[[j for j in range(len(coords)) if (i,j) in edges] for i in range(len(coords))]
    assert len(coords)==19 and sum(map(len,neighbors))==270
    return dict(reference_ordinal=2852211511,top_interval=[str(x) for x in top],
                equal_complete_walks=certify("equal_complete_walks",neighbors),
                equiprobable_next_edge=certify("equiprobable_next_edge",neighbors))


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
