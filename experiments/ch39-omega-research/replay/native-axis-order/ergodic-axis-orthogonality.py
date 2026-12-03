"""Exact pair flows and cyclic schedules for uniform marginals on three native axes."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


AXES = range(3)


def kind(a, b, c):
    if a == b:
        return "AAA" if b == c else "AAB"
    if b == c:
        return "ABB"
    return "ABA" if a == c else "ABC"


def pair_flow(s, t):
    """A connected unit circulation for every attainable rational uniform target."""
    s, t = Fraction(s), Fraction(t)
    if not 0 <= t < s <= 1:
        raise ValueError("Uniform ergodic feasibility requires 0 ≤ t < s ≤ 1")
    if (s, t) == (1, 0):
        # Select a single oriented 3-cycle with a uniform initial position.
        return {(i, (i+1) % 3, (i+2) % 3): Fraction(1, 3) for i in AXES}
    z = min(s-t, 1-s) / 2
    masses = {"AAA": 1-s-z, "AAB": z, "ABB": z, "ABA": t, "ABC": s-t-z}
    words = list(product(AXES, repeat=3))
    sizes = Counter(kind(*w) for w in words)
    return {w: masses[kind(*w)]/sizes[kind(*w)] for w in words if masses[kind(*w)]}


def periodic_word(flow):
    """Clear denominators, then run an Euler circuit through the pair states."""
    den = lcm(*(value.denominator for value in flow.values()))
    edges = defaultdict(list)
    for (a, b, c), value in flow.items():
        if value == 0:
            continue
        if value < 0:
            raise ValueError('A circulation has nonnegative edge weights')
        copies = int(den*value)
        edges[a,b].extend([(b,c)]*copies)
    stack = [next(iter(edges))]
    visited = []
    while stack:
        row = edges[stack[-1]]
        if row:
            stack.append(row.pop())
        else:
            visited.append(stack.pop())
    circuit = visited[::-1]
    assert len(circuit)==den+1 and circuit[0]==circuit[-1]
    return tuple(a for a, _ in circuit[:-1])


def read(word):
    n=len(word)
    triples=Counter((word[i], word[(i+1)%n], word[(i+2)%n]) for i in range(n))
    return {w:Fraction(v,n) for w,v in triples.items()}


def period(flow):
    """Period of a nonzero circulation with strongly connected positive support."""
    edges=defaultdict(set)
    for (a,b,c), value in flow.items():
        if value < 0:
            raise ValueError('A circulation has nonnegative edge weights')
        if value:
            edges[a,b].add((b,c))
    root=next(iter(edges))
    depth={root:0}
    stack=[root]
    div=0
    while stack:
        u=stack.pop()
        for v in edges[u]:
            if v not in depth:
                depth[v]=depth[u]+1
                stack.append(v)
            div=gcd(div, depth[u]+1-depth[v])
    assert len(depth)==len(edges)
    return div


def faces_and_supports():
    parent = run_path(str(Path(__file__).with_name("stationary-axis-orthogonality.py")))
    words = list(parent["simple_cycles"]())
    points = [parent["coordinates"](w) for w in words]
    slacks = [tuple(parent["constraints"](point)) for point in points]
    faces = {frozenset(range(len(words)))}
    for column in zip(*slacks, strict=True):
        tight = frozenset(i for i, value in enumerate(column) if value == 0)
        faces.update(f & tight for f in tuple(faces) if f & tight)
    disconnected = Counter()
    periods = Counter()
    for face in faces:
        edges = defaultdict(set)
        for index in face:
            w = words[index]
            for i in range(len(w)):
                edges[w[(i-2) % len(w)],w[i-1]].add((w[i-1],w[i]))
        # Every edge belongs to a cycle. Reachability from a state is its SCC.
        components = []
        remaining = set(edges)
        while remaining:
            stack = [min(remaining)]
            reached = set(stack)
            while stack:
                for v in edges[stack.pop()]:
                    if v not in reached:
                        reached.add(v)
                        stack.append(v)
            components.append(reached)
            remaining.difference_update(reached)
        if len(components) > 1:
            if all(points[i][2] == points[i][3] for i in face):
                disconnected["diagonal"] += 1
            else:
                assert all(points[i] == (1,1,3,0,3) for i in face)
                assert len(components) == 2 and all(len(c) == 3 for c in components)
                disconnected["uniform oriented triangles"] += 1
        else:
            flow = {(a,b,c):1 for (a,b), successors in edges.items() for _,c in successors}
            periods[period(flow)] += 1
    assert len(faces) == 187
    assert disconnected == {"diagonal":21, "uniform oriented triangles":1}
    print(f"{len(faces)} faces; split supports {dict(disconnected)}; connected support periods {dict(sorted(periods.items()))}")


def verify():
    boundary = pair_flow(1, Fraction(1, 3))
    assert read(periodic_word(boundary)) == boundary
    triangle = pair_flow(1, 0)
    padded = {w: triangle.get(w, Fraction(0)) for w in product(AXES, repeat=3)}
    assert period(padded) == 3 and read(periodic_word(padded)) == triangle
    grid={Fraction(i,d) for d in range(1,13) for i in range(d+1)}
    tested=0
    maximum=0
    for s,t in product(sorted(grid),repeat=2):
        if t>=s:
            continue
        flow=pair_flow(s,t)
        word=periodic_word(flow)
        assert read(word)==flow
        assert all(sum(v for (a,_,_),v in flow.items() if a==i)==Fraction(1,3) for i in AXES)
        assert sum(v for (a,b,_),v in flow.items() if a!=b)==s
        assert sum(v for w,v in flow.items() if kind(*w)=="ABA")==t
        assert period(flow)==(3 if (s,t)==(1,0) else 1)
        maximum=max(maximum,len(word))
        tested+=1
    print(f"{tested} rational uniform targets, maximum witness period {maximum}")


if __name__=="__main__":
    verify()
    faces_and_supports()
