"""在原十九站边上搜索共同九站磁平移方格可逼近的三分之一磁通。"""
from itertools import combinations,permutations
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb,arb,ctx

ROOT = Path(__file__).resolve().parent
Q = 100000
BAD = 3*Q


def face_cost(graph,numbers):
    geo = graph["geo"]
    pole = graph["soft"]["pole"]
    target = acb(-arb(1)/2,arb(3).sqrt()/2)
    transports = []
    for n in numbers:
        phases = geo["phases"](acb.zeta_zero(n).imag)
        links = {}
        for i,j,d,z in geo["edges"]:
            v = acb(1) if pole in (i,j) else z*phases.get(d,1)
            links[i,j],links[j,i] = v,v.conjugate()
        transports.append(links)
    links = transports[0]
    costs = np.full((19,19,19,19),BAD,dtype=np.int32)
    for sites in combinations(range(19),4):
        for tail in permutations(sites[1:]):
            cycle = (sites[0],*tail)
            edges = list(zip(cycle,cycle[1:]+cycle[:1]))
            if not all(edge in links for edge in edges):
                continue
            errors = []
            for conn in transports:
                u = acb(1)
                for edge in edges:
                    u *= conn[edge]
                errors.append(abs(u-target))
            lower = max(x.lower() for x in errors)
            upper = max(x.upper() for x in errors)
            # 取下界所在格；允许真实值恰在量化界上，两格宽度足以覆盖。
            v = int((lower*Q).floor().unique_fmpz())
            assert upper*Q<v+2
            for k in range(4):
                costs[cycle[k:]+cycle[:k]] = v
    rows = np.array([row for row in permutations(range(19),3)
                     if all(edge in links for edge in zip(row,row[1:]+row[:1]))],dtype=np.int16)
    return rows,costs


def row_graph(rows,costs):
    out = np.empty((len(rows),len(rows)),dtype=np.int32)
    for i,(a,b,c) in enumerate(rows):
        x,y,z = rows.T
        costs_here = np.maximum.reduce((costs[a,b,y,x],costs[b,c,z,y],costs[c,a,x,z]))
        distinct = ~np.isin(rows,[a,b,c]).any(axis=1)
        out[i] = np.where(distinct,costs_here,BAD)
    return out


def triangle(rows,edges,threshold):
    # 三条定向横圈之间的三组纵向方胞必须都达到同一门槛。
    adj = edges<=threshold
    def bits(a):
        return [int.from_bytes(row.tobytes(),"little") for row in np.packbits(a,axis=1,bitorder="little")]
    right,left = bits(adj),bits(adj.T)
    for i,row in enumerate(rows):
        if row[0]!=min(row):
            continue
        for j in np.flatnonzero(adj[i]):
            options = right[j]&left[i]
            if options:
                k = (options&-options).bit_length()-1
                return rows[[i,j,k]].tolist()
    return None


def verify():
    graph = run_path(str(ROOT/"ch39-three-ray-chiral-boundary.py"))
    ctx.prec = 384
    for nums in ((2345698,),(2346228,),(2345698,2346228)):
        rows,costs = face_cost(graph,nums)
        edges = row_graph(rows,costs)
        lo,hi = -1,2*Q
        while hi-lo>1:
            m = (hi+lo)//2
            if triangle(rows,edges,m) is None:
                lo = m
            else:
                hi = m
        witness = triangle(rows,edges,hi)
        assert witness is not None and triangle(rows,edges,hi-1) is None
        expected = {(2345698,):161612,(2346228,):108257,(2345698,2346228):161843}
        assert len(rows)==3174 and hi==expected[nums]
        print("实际零点、定向横圈数、最优最大误差乘十万的下界和严格上界、九站见证",
              nums,len(rows),hi,hi+2,witness,flush=True)


if __name__=="__main__":
    verify()
