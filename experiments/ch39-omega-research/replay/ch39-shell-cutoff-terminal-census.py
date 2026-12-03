"""All chord cutoffs, with optional one-edge memory, tested against both top bands."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import lcm
from pathlib import Path
from runpy import run_path
import argparse,json

HERE=Path(__file__).resolve().parent
base=run_path(str(HERE/"ch39-terminal-shell-top.py"))
bands=base["bands"]
nearest=base["nearest_mass"]
gap=base["band_gap"]


def add_rows(rows, indices):
    return [sum(col) for col in zip(*(rows[i] for i in indices))]


def component_case(adj, memory, step_weight):
    n=len(adj)
    degree=list(map(len,adj))
    if n==1 or (max(degree)==n-1 and sum(degree)==2*(n-1)):
        choices={1,max(1,n-1),max(1,n-2)}
        probs=[Fraction(a,b) for b in choices for a in range(b+1)]
        return {label:dict(star=True,gap=str(min(gap(x,band) for x in probs)))
                for label,band in bands.items()}
    if memory:
        states=[(i,j) for i,js in enumerate(adj) for j in js]
        lookup={edge:i for i,edge in enumerate(states)}
        transitions=[[lookup[j,h] for h in adj[j] if h!=i] or [s] for s,(i,j) in enumerate(states)]
        endpoints=[j for i,j in states]
        starts=[[lookup[i,j] for j in js] for i,js in enumerate(adj)]
    else:
        transitions=adj
        endpoints=list(range(n))
        starts=[[i] for i in range(n)]
    rows=[[int(i==j) for j in range(n)] for i in endpoints]
    common=lcm(*map(len,transitions)) if step_weight else 1
    weights=[common//len(v) if step_weight else 1 for v in transitions]
    todo=set(bands)
    result={}
    floor_gap={label:1-band[1] for label,band in bands.items()}
    for depth in range(int(memory),513):
        ref=rows[0]; total_ref=sum(ref)
        spread=max(Fraction(sum(abs(a*total_ref-b*sum_row) for a,b in zip(row,ref)),
                            2*sum_row*total_ref) for row in rows for sum_row in (sum(row),))
        for label in tuple(sorted(todo)):
            band=bands[label]; mid=sum(band)/2
            margin=gap(nearest(ref,mid),band)-spread
            if margin>0:
                result[label]=dict(induction_depth=depth,gap=str(min(margin,floor_gap[label])))
                todo.remove(label)
        if not todo: return result
        unique={tuple(sorted(add_rows(rows,states))) for states in starts}
        for row in sorted(unique):
            for label in tuple(sorted(todo)):
                band=bands[label]
                p=nearest(row,sum(band)/2)
                d=gap(p,band)
                if d==0:
                    result[label]=dict(hit_depth=depth,terminal_probability=str(p))
                    todo.remove(label)
                else:floor_gap[label]=min(floor_gap[label],d)
        if not todo:return result
        rows=[[w*a for a in add_rows(rows,js)] for w,js in zip(weights,transitions)]
    raise ValueError(f"No tail certificate at size {n}, memory {memory}, local step weighting {step_weight}")


def cutoff_case(cutoff):
    coords,edges,_=base["shell"]["build"]()
    adj=[[j for j in range(len(coords)) if (i,j) in edges and sum((x-y)**2 for x,y in zip(coords[i],coords[j]))<=cutoff]
         for i in range(len(coords))]
    todo=set(range(len(coords)));components=[]
    while todo:
        start=min(todo);todo.remove(start);group=[start]
        for v in group:
            add=sorted(set(adj[v])&todo);todo.difference_update(add);group.extend(add)
        lookup={v:i for i,v in enumerate(group)}
        sub=[[lookup[j] for j in adj[v]] for v in group]
        record={}
        for m in (False,True):
            for w in (False,True):
                key=("nonbacktracking" if m else "ordinary")+("_equal_steps" if w else "_equal_paths")
                record[key]=component_case(sub,m,w)
        components.append(dict(vertices=group,results=record))
    return dict(cutoff=cutoff,components=components)


def certificate(workers):
    coords,edges,_=base["shell"]["build"]()
    cutoffs=sorted({sum((a-b)**2 for a,b in zip(coords[i],coords[j])) for i,j in edges})
    assert len(cutoffs)==23
    with ProcessPoolExecutor(max_workers=workers) as pool:
        cases=list(pool.map(cutoff_case,cutoffs))
    bounds=[Fraction(t['gap']) for case in cases for comp in case['components']
            for item in comp['results'].values() for t in item.values() if 'gap' in t]
    hits=[(case['cutoff'],key,b,t) for case in cases for comp in case['components']
          for key,item in comp['results'].items() for b,t in item.items() if 'hit_depth' in t]
    return dict(ordinal=2852211511,cutoffs=23,walk_laws=4,closed_targets=2,
                smallest_exclusion_bound=str(min(bounds)),hits=hits,cases=cases)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--workers",type=int,default=4)
    print(json.dumps(certificate(p.parse_args().workers),indent=1))
