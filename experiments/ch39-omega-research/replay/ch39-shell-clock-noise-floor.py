"""Uniform bounds on the change of local return data under one clock displacement."""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path
import json
from flint import arb, ctx

geometry = run_path(str(Path(__file__).with_name("ch39-shell-clock-holonomy.py")))
ORDERS = (3, 4)


@cache
def words():
    coords, edges, _ = geometry["build"]()
    length = {(i,j): 2*(867 - geometry["dot"](coords[i],coords[j])) for i,j in edges}
    rows = {k: [Counter() for _ in coords] for k in ORDERS}
    neighbors = [[j for j in range(len(coords)) if (i,j) in edges] for i in range(len(coords))]
    for start in range(len(coords)):
        def visit(i, lengths, b):
            if len(lengths) >= 2 and (i,start) in edges:
                k = len(lengths) + 1
                net = b + edges[i,start][1]
                if net:
                    key = tuple(sorted((*lengths, length[i,start])))
                    rows[k][start][key] += abs(net)
            if len(lengths) < 3:
                for j in neighbors[i]:
                    visit(j, (*lengths,length[i,j]), b+edges[i,j][1])
        visit(start, (), 0)
    return rows


def bounds(t):
    tables = words()
    lengths = {d for row in tables.values() for site in row for path in site for d in path}
    angle = lambda d: (1-arb(d)/1734).acos()
    weights = {}
    for d in lengths:
        v = arb(t)*(angle(d)/angle(804)).sqrt()
        weights[d] = v/v.sinh() if t else arb(1)
    displacement = (2*arb.pi())/(125*10**9)
    path_weights = {}
    def weight(path):
        if path not in path_weights:
            w = displacement
            for d in path:
                w = w*weights[d]
            path_weights[path] = w
        return path_weights[path]
    return {k: max(sum((count*weight(path) for path,count in row.items()),arb(0)).upper()
                   for row in tables[k]) for k in ORDERS}

def certificate():
    ctx.prec = 160
    ref = json.loads(Path(__file__).with_name("ch39-shell-actual-clock-roundtrip.json").read_bytes())
    assert ref["ordinal"] == 2852211511
    clock = arb(ref["true_difference_nanoturns"])
    shifted = clock + arb(1)/125
    assert arb("93.405") < clock < arb("93.423") < shifted
    rows = []
    for t, epsilon in ((10, "1e-16"), (15, "1e-20"), (19, "1e-24")):
        diffs = bounds(t)
        assert all(x < 2*arb(epsilon) for x in diffs.values())
        rows.append(dict(t_at_least=t, independent_absolute_error=epsilon,
                         max_moment_changes={k: v.str(12) for k, v in diffs.items()}))
    return dict(ordinal=ref["ordinal"], signed_band_nanoturns=["93.405","93.423"],
                shift_nanoturns="1/125", original_nanoturns=clock.str(18),
                outside_nanoturns=shifted.str(18), sites=19, orders=[0,1,2,3,4],
                indistinguishability=rows)


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
