"""Exact finite replay. No network, floating point, or external dependencies."""
from itertools import product, permutations
from collections import deque, Counter
import json


def neg(a):
    return tuple(-x for x in a)


def mul(a, b):
    w, x, y, z = a
    W, X, Y, Z = b
    nums = (w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y,
            w*Y-x*Z+y*W+z*X, w*Z+x*Y-y*X+z*W)
    assert all(v % 2 == 0 for v in nums)
    return tuple(v//2 for v in nums)


U = sorted(set(tuple(s*2 if j == k else 0 for j in range(4))
               for k in range(4) for s in (-1, 1)) |
           set(product((-1, 1), repeat=4)))
uid = {a: i for i, a in enumerate(U)}
one = uid[(2, 0, 0, 0)]
uneg = [uid[neg(a)] for a in U]
um = [[uid[mul(a, b)] for b in U] for a in U]
Q = [i for i, a in enumerate(U) if 2 in a or -2 in a]
t = uid[(-1, -1, -1, -1)]  # order three, maps i -> j -> k
assert um[um[t][t]][t] == one
cosets = [{um[one if j == 0 else t if j == 1 else um[t][t]][q]
           for q in Q} for j in range(3)]
ab = {a: j for j, co in enumerate(cosets) for a in co}
assert all(ab[um[a][b]] == (ab[a]+ab[b]) % 3 for a in range(24) for b in range(24))


def cp(a, b):
    return min((a, b), (uneg[a], uneg[b]))


G = sorted({cp(a, b) for a in range(24) for b in range(24)})
gid = {g: i for i, g in enumerate(G)}
ge = gid[cp(one, one)]
gm = [[gid[cp(um[a][c], um[b][d])] for c, d in G] for a, b in G]
gi = [next(j for j in range(288) if gm[i][j] == ge) for i in range(288)]
B = sorted({(min(a, uneg[a]), ab[b]) for a, b in G})
bid = {b: i for i, b in enumerate(B)}
be = bid[(min(one, uneg[one]), 0)]
pi = [bid[(min(a, uneg[a]), ab[b])] for a, b in G]
bm = [[bid[(min(um[a][c], uneg[um[a][c]]), (j+k) % 3)]
       for c, k in B] for a, j in B]
fibres = [[g for g in range(288) if pi[g] == b] for b in range(36)]
assert all(len(f) == 8 for f in fibres)
assert all(pi[gm[g][h]] == bm[pi[g]][pi[h]] for g in range(288) for h in range(288))


def closure(gens):
    seen, todo = {be}, deque([be])
    while todo:
        a = todo.popleft()
        for b in gens:
            c = bm[a][b]
            if c not in seen:
                seen.add(c)
                todo.append(c)
    return frozenset(seen)


subgroups = {frozenset([be]): ()}
todo = deque(subgroups)
while todo:
    H = todo.popleft()
    for b in range(36):
        if b in H:
            continue
        gens = subgroups[H]+(b,)
        K = closure(gens)
        if K not in subgroups:
            subgroups[K] = gens
            todo.append(K)
assert len(subgroups) == 30
kernel = [gid[cp(one, q)] for q in Q]


def sections(H, gens):
    hs = sorted(H)
    found = set()
    for lifts in product(*(fibres[g] for g in gens)):
        image, queue = {be: ge}, deque([be])
        good = True
        while queue and good:
            a = queue.popleft()
            for b, lift in zip(gens, lifts):
                c, value = bm[a][b], gm[image[a]][lift]
                if c in image:
                    if image[c] != value:
                        good = False
                        break
                else:
                    image[c] = value
                    queue.append(c)
        if good:
            assert len(image) == len(H)
            assert all(pi[image[a]] == a for a in H)
            assert all(image[bm[a][b]] == gm[image[a]][image[b]] for a in H for b in H)
            found.add(tuple(image[a] for a in hs))
    return found


def orbits(ss):
    unseen, out = set(ss), []
    while unseen:
        s = min(unseen)
        orbit = {tuple(gm[gm[q][x]][gi[q]] for x in s) for q in kernel}
        assert orbit <= ss
        unseen -= orbit
        out.append(sorted(orbit))
    return out


def kind(H):
    P = {B[b][0] for b in H}
    if len(H) == 3*len(P):
        return f'P{len(P)}_product'
    if len(P) == 3:
        has_nonzero = any(B[b][1] for b in H)
        return 'P3_graph_nonzero' if has_nonzero else 'P3_graph_zero'
    if len(P) == 12:
        a, j = next(B[b] for b in H if ab[B[b][0]])
        eps = (j * ab[a]) % 3
        return f'P12_graph_{eps}'
    return f'P{len(P)}_graph'


rows, allsections = [], {}
for H in sorted(subgroups, key=lambda h: (len(h), sorted(h))):
    ss = sections(H, subgroups[H])
    oo = orbits(ss)
    allsections[H] = ss
    rows.append(dict(kind=kind(H), base=sorted(H), generators=list(subgroups[H]),
                     sections=len(ss), conjugacy_classes=len(oo),
                     orbit_sizes=[len(o) for o in oo],
                     orbit_representatives=[list(o[0]) for o in oo]))

# A4 graph representatives: alpha_C^j and alpha_D alpha_C^j.
# C: i->j->k->i; D: i->i, j->k, k->-j (conjugation by (1+i)/sqrt(2)).
def C(a):
    w, x, y, z = a
    return (w, z, x, y)


def D(a):
    w, x, y, z = a
    return (w, x, -z, y)


reps = []
for eps in (1, 2):
    H = next(H for H in subgroups if kind(H) == f'P12_graph_{eps}')
    representatives = []
    for j in range(3):
        def f(a):
            for _ in range(j):
                a = C(a)
            return a if eps == 1 else D(a)
        assert all(f(mul(a,b)) == mul(f(a),f(b)) for a in U for b in U)
        assert all(ab[uid[f(a)]] == eps*ab[uid[a]] % 3 for a in U)
        image = {bid[(min(uid[a], uneg[uid[a]]), ab[uid[f(a)]])]:
                 gid[cp(uid[a], uid[f(a)])] for a in U}
        s = tuple(image[b] for b in sorted(H))
        assert s in allsections[H]
        representatives.append(s)
    assert len({min(o) for s in representatives for o in [
        {tuple(gm[gm[q][x]][gi[q]] for x in s) for q in kernel}]}) == 3
    reps.append(dict(epsilon=eps, representatives=[list(s) for s in representatives]))

# Generate the literal alphabet and confirm the signed carrier, independently of quotient.
S = [i for i,a in enumerate(U) if a[0] == 1]
letters = {gid[cp(a,b)] for a in S for b in S}
seen, queue = {ge}, deque([ge])
while queue:
    g = queue.popleft()
    for l in letters:
        h = gm[g][l]
        if h not in seen:
            seen.add(h)
            queue.append(h)
assert len(letters) == 64 and len(seen) == 288

summary = {}
for row in rows:
    k = row['kind']
    item = [row['sections'], row['conjugacy_classes'], row['orbit_sizes']]
    if k not in summary:
        summary[k] = dict(subgroups=0, sections_per_subgroup=item[0],
                          classes_per_subgroup=item[1], orbit_sizes=item[2])
    assert item == [summary[k]['sections_per_subgroup'], summary[k]['classes_per_subgroup'], summary[k]['orbit_sizes']]
    summary[k]['subgroups'] += 1
total_sections = sum(r['sections'] for r in rows)
total_classes = sum(r['conjugacy_classes'] for r in rows)
assert total_sections == 123 and total_classes == 39
assert sum(r['sections'] > 0 for r in rows) == 24
certificate = dict(model='doubled integer Hamilton coordinates; simultaneous pair sign quotient',
                   unit_count=len(U), operator_count=len(G), quotient_count=len(B),
                   subgroup_count=len(rows), splitting_subgroup_count=24,
                   total_sections=total_sections, total_kernel_conjugacy_classes=total_classes,
                   summary=summary, subgroups=rows, A4_representatives=reps,
                   units_doubled=U, group_pairs=G, base_elements=B)
print(json.dumps({k:v for k,v in certificate.items() if k in
                 ['unit_count','operator_count','quotient_count','subgroup_count',
                  'splitting_subgroup_count','total_sections','total_kernel_conjugacy_classes','summary']},indent=2))
