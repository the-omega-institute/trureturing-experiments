"""Exact integer replay of the pole-clamped shell spectral ratio and its multiplicity."""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
GRAPH = "ch39-shell-clock-holonomy.py"
MODEL_INPUTS = {GRAPH: "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"}


def components(vertices, adjacent):
    left = set(vertices)
    found = []
    while left:
        source = min(left)
        queue = [source]
        left.remove(source)
        reached = [source]
        while queue:
            i = queue.pop()
            new = {j for j in left if adjacent(i,j)}
            left -= new
            queue.extend(sorted(new))
            reached.extend(new)
        found.append(sorted(reached))
    return found


def main():
    p = Path(__file__).with_name(GRAPH)
    if sha256(p.read_bytes()).hexdigest() != MODEL_INPUTS[GRAPH]:
        raise ValueError("graph input changed")
    sites, edges, _ = run_path(str(p))["build"]()
    pole = sites.index((17,17,17))
    live = [i for i in range(len(sites)) if i != pole]
    assert len(live) == 18 and all((pole,i) in edges for i in live)
    assert len(components(live,lambda i,j:(i,j) in edges)) == 1
    blocks = components(live,lambda i,j:(i,j) not in edges)
    assert sorted(map(len, blocks)) == [1,1,1,15]
    n = len(sites)
    # Mean over complement blocks minus global mean, with integer denominator 90.
    member = {i:b for b in blocks for i in b}
    proj = [[(90//len(member[i]) if j in member[i] else 0)-5 for j in live] for i in live]
    matrix = [[sum((i,k) in edges for k in range(n)) if i==j else -int((i,j) in edges)
               for j in live] for i in live]
    assert all(sum(row) == 1 for row in matrix)
    assert sum(proj[i][i] for i in range(18)) == 3*90
    for i in range(18):
        for j in range(18):
            assert sum(matrix[i][k]*proj[k][j] for k in range(18)) == n*proj[i][j]
            assert sum(proj[i][k]*proj[k][j] for k in range(18)) == 90*proj[i][j]
    interior = [(i,j) for i in live for j in live if i<j and (i,j) in edges]
    cross = [(i,j) for i,j in interior if member[i]!=member[j]]
    count_after_one = {}
    for edge in interior:
        def in_defect(i,j):
            return (i,j) not in edges or (min(i,j),max(i,j))==edge
        mult = len(components(live,in_defect))-1
        count_after_one[mult] = count_after_one.get(mult,0)+1
        assert mult == (2 if edge in cross else 3)
    return {"source":MODEL_PIN,"pole":pole,"pole_coordinate":sites[pole],
            "interior_complement":blocks,"bottom":{"eigenvalue":1,"multiplicity":1},
            "top":{"eigenvalue":n,"multiplicity":3},"relative_clock_ratio":n,
            "uniform_pole_bonds":len(live),"interior_bonds":len(interior),
            "top_multiplicity_preserving_internal_bonds":len(interior)-len(cross),
            "required_saturated_cross_bonds":len(cross),
            "top_multiplicity_after_one_interior_bond_weakens":count_after_one}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(),indent=2))
