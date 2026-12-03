"""Minimise the longest of four shell walks producing a common 13-digit septenary grid."""
from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE=Path(__file__).resolve().parent
lift=run_path(str(HERE/"ch39-shell-seven-adic-walks.py"))
p=7
goal=13


def valuation(x, cap):
    if x==0:
        return cap
    v=0
    while v<cap and x%p==0:
        x//=p
        v+=1
    return v


def tables(matrix):
    # Product vectors are stored modulo p^(goal+1); period translations act
    # linearly, so each lift costs only seven small modular matrix-vector products.
    modulus=p**(goal+1)
    periods=[342*p**(h-1) for h in range(1,goal+1)]
    jumps=[lift["power"](matrix,period,modulus) for period in periods]
    mul=lift["source"]["multiply"]
    profiles=[{} for i in range(4)]
    roots=[[] for i in range(4)]
    v=(1,)*4
    for k in range(342):
        for i in range(4):
            if v[i]%p==0:
                roots[i].append((k,v))
        v=tuple(x%modulus for x in mul(matrix,v))
    counts=[]
    for h,period in enumerate(periods,1):
        counts.append([len(rows) for rows in roots])
        for i,rows in enumerate(roots):
            if h<3:continue
            for k,v in rows:
                assert k>0
                others=tuple(0 if j==i else valuation(z,3) for j,z in enumerate(v))
                assert max(others)<=2 and v[i]%p**h==0
                record=profiles[i].setdefault(others,{})
                if h not in record or k<record[h]:
                    record[h]=k
        if h==goal:break
        advanced=[[] for i in range(4)]
        for i,rows in enumerate(roots):
            for k,v in rows:
                for digit in range(p):
                    if v[i]%p**(h+1)==0:
                        advanced[i].append((k+digit*period,v))
                    v=tuple(x%modulus for x in mul(jumps[h-1],v))
        roots=advanced
    return profiles,counts


def certificate():
    q=lift["source"]["certificate"]()["quotient"]
    profiles,counts=tables(q)
    optimum=None
    clauses=0
    for pair in product(*(d.items() for d in profiles)):
        cross,records=zip(*pair)
        need=tuple(goal-sum(values) for values in zip(*cross))
        assert min(need)>=7
        if not all(n in row for n,row in zip(need,records)):
            continue
        lengths=tuple(row[n] for n,row in zip(need,records))
        clauses+=1
        score=(max(lengths),sum(lengths),lengths)
        if optimum is None or score<optimum:
            optimum=score
    assert optimum is not None
    limit,total,lengths=optimum
    witness=[lift["counts"](q,k,p**(goal+1)) for k in lengths]
    orders=[[valuation(z,goal+1) for z in w] for w in witness]
    assert min(map(sum,zip(*orders)))>=goal
    return dict(goal=goal,walks=4,minimum_possible_longest_walk=limit,
                minimum_total_among_minimax_schedules=total,ordered_by_strong_coordinate=lengths,
                witness_valuations_capped_at_14=orders,profiles_per_class=list(map(len,profiles)),
                feasible_profile_combinations=clauses,root_counts_by_lift=counts)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
