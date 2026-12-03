"""Shortest terminal chord record from which to extract a fair bit at every site."""
from collections import Counter
from pathlib import Path
from runpy import run_path
import json

HERE=Path(__file__).resolve().parent
source=run_path(str(HERE/"ch39-shell-common-walk-top.py"))


def choices(profile,target,first,second):
    # Use only length pairs specific to one orbit. Pick a shortest list
    # lexicographically among this restricted collection (not a global minimum).
    options={0:()}
    for word in sorted(profile):
        count=second[first][word]
        if count==0 or any(table[word] for i,table in enumerate(second) if i!=first):
            continue
        for total,chosen in list(options.items()):
            n=total+count
            if n>target:continue
            cand=chosen+(word,)
            if n not in options or (len(cand),cand)<(len(options[n]),options[n]):
                options[n]=cand
    return options


def certificate():
    geometry=source["parent"]["shell"]
    points,edges,_=geometry["build"]()
    chord={(i,j):2*(867-geometry["dot"](points[i],points[j])) for i,j in edges}
    neighbors=[[j for j in range(19) if (i,j) in edges] for i in range(19)]
    reps=(0,6,9,11,14)
    types=[tuple(sorted(points[i])) for i in reps]
    matrix=[[sum(tuple(sorted(points[j]))==kind for j in neighbors[i]) for kind in types] for i in reps]
    assert source["determinant"](matrix)==-30
    first=[Counter(chord[i,j] for j in neighbors[i]) for i in reps]
    oddsets=[[x for x,n in sorted(first[i].items()) if n%2] for i in (1,3,4)]
    assert oddsets==[[12,68],[12,136],[68,136]]
    assert all((len(neighbors[reps[i]])//2)%2 for i in (1,3,4))
    table=[Counter((chord[i,j],chord[j,h]) for j in neighbors[i] for h in neighbors[j]) for i in reps]
    goals=[sum(row.values())//2 for row in table]
    words=set().union(*map(set,table))
    local=[choices(words,n,i,table) for i,n in enumerate(goals)]
    shared=sorted(w for w in words if sum(bool(row[w]) for row in table)>1)
    candidates=[]
    for w in shared:
        residual=[n-row[w] for n,row in zip(goals,table)]
        if all(n in options for n,options in zip(residual,local)):
            chosen={w}.union(*(options[n] for n,options in zip(residual,local)))
            candidates.append(sorted(chosen))
    selected=min(candidates,key=lambda words:(len(words),words))
    for i,adj in enumerate(neighbors):
        hits=sum((chord[i,j],chord[j,h]) in selected for j in adj for h in neighbors[j])
        assert 2*hits==sum(len(neighbors[j]) for j in adj)
    return dict(minimum_terminal_chords=2,one_chord_parity_sets=oddsets,
                orbit_representatives=reps,orbit_transition_matrix=matrix,determinant=-30,
                two_step_half_counts=goals,number_of_marked_chord_pairs=len(selected),
                marked_ordered_squared_chords=sorted(selected))


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
