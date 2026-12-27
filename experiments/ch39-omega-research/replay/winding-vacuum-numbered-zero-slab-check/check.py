"""Checks for appendix C.11.1 of the Omega unification book (exact integers and outward-rounded Arb intervals).

C1 the shell data, C2 the pairing behind the evenness of the zero-deficit action, C3 the cancellation on
vertical competitor lines, C4 the vertices of the softened polytope at both phases.
Each check prints one line.  The last line states the conclusion.  Exit status 1 if any check fails.
Optional: pass the log of the t_z [0.35,0.37] replay (replay.sh) as argv[1]; the checker then parses
that run's own final counters and input digests (C5; it does not redo the run).
Needs python-flint.  Run: python3 check.py [LOG]
"""
import itertools as it, math, sys, re, hashlib
from collections import Counter
from flint import arb, ctx
ctx.prec = 200
ok_all = True
def report(name, ok, detail):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")

# ---- C1 geometry: sites, edges, triangles, clocked groups (exact integers) ----
V = [v for v in it.product(range(30), repeat=3) if sum(x * x for x in v) == 867]
pole = (17, 17, 17); soft = {(1, 5, 29), (5, 29, 1), (29, 1, 5)}
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
det3 = lambda u, v, w: sum(u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3]) for i in range(3))
mul = lambda z, w: (z[0] * w[0] - 3 * z[1] * w[1], z[0] * w[1] + z[1] * w[0])
edges = {}
for a, b in it.combinations(V, 2):
    j = 1734 - 2 * dot(a, b)
    if j > 804: continue
    z = (51 * (867 + dot(pole, a) + dot(a, b) + dot(b, pole)), -det3(pole, a, b))
    if j == 200: z = (-z[0], -z[1])
    f = 1 if dot(pole, a) < dot(pole, b) else -1
    d = (f * (j == 724), f * (j == 804))
    m = int((a == pole and b in soft) or (b == pole and a in soft))
    edges[a, b] = (z, d, m); edges[b, a] = ((z[0], -z[1]), (-d[0], -d[1]), m)
tri = Counter(); ntri = 0
for a, b, c in it.combinations(V, 3):
    ks_ = [(a, b), (b, c), (c, a)]
    if not all(k in edges for k in ks_): continue
    ntri += 1
    es = [edges[k] for k in ks_]
    z = mul(mul(es[0][0], es[1][0]), es[2][0]); d = tuple(sum(e[1][i] for e in es) for i in range(2)); sf = sum(e[2] for e in es)
    if d[0] < 0 or (d[0] == 0 and d[1] < 0): z = (z[0], -z[1]); d = (-d[0], -d[1])
    g = math.gcd(*z); tri[d, (z[0] // g, z[1] // g), sf] += 1
groups = [(d, z, sf, n) for (d, z, sf), n in sorted(tri.items()) if d != (0, 0)]
mult = Counter()
for d, z, sf, n in groups: mult[d] += n
softg = sorted((d, z) for d, z, sf, n in groups if sf)
report("C1 shell geometry", len(V) == 19 and len(edges) // 2 == 135 and ntri == 529 and len(groups) == 32
       and mult == Counter({(1, 0): 42, (0, 1): 42, (1, -1): 12}) and all(n == 3 for *_, n in groups)
       and all(sf in (0, 1) for _, _, sf, _ in groups) and softg == [((0, 1), (69, -2)), ((1, 0), (30, 1))],
       f"19 sites, {len(edges)//2} edges, {ntri} triangles, {len(groups)} clocked groups, direction multiplicities "
       f"{dict(mult)}, all groups multiplicity 3, clocked soft groups {softg}")

# ---- C2 conjugate pairing => zero-deficit action is even, S0(-c)=S0(c) ----
key = Counter((d, z[0], z[1]) for d, z, sf, n in groups for _ in range(n))
paired = all(key[(d, a, b)] == key[(d, a, -b)] for (d, a, b) in key)
report("C2 conjugate pairing", paired and all(z[1] != 0 for _, z, _, _ in groups),
       "every clocked group (v,z0,z1) has a partner (v,z0,-z1) of equal multiplicity; with an even H this gives "
       "sum_f log H(phi_f(-c)) = sum_f log H(phi_f(c)) at zero deficit")

# ---- C3 line rivals: on c = t + (0,s) the 14 x-direction groups keep their phases exactly ----
nx = sum(1 for d, *_ in groups if d == (1, 0)); ny = sum(n for d, _, _, n in groups if d != (1, 0))
report("C3 line-rival cancellation", nx == 14 and ny == 54,
       f"{nx} groups have direction (1,0), so phi=theta+x does not depend on y; a rival on the line x=x_t changes only "
       f"the {ny} faces of directions (0,1) and (1,-1)")

# ---- C4 soft polytope vertex counts at both targets (Arb, closed phase boxes) ----
def box(l, r): return arb(l).union(arb(r))
TARGETS = {'t_*': (-arb(523) / 50000, box('.1391957638107688', '.1391957638107690')),
           't_z': (box('-.010467009612629681966', '-.010467009612629681964'), box('.139188890304517811017', '.139188890304517811020'))}
ax = arb.atan2(arb(1) * arb(3).sqrt(), arb(30)); ay = arb.atan2(arb(-2) * arb(3).sqrt(), arb(69))
expect = {'t_*': (960, 20), 't_z': (931, 19)}
for name, (x, y) in TARGETS.items():
    px = x + ax; py = y + ay
    M = [(k * (k * px).sin(), k * (k * py).sin()) for k in range(1, 70)]
    dets = {}
    strict = True
    for i, j in it.combinations(range(69), 2):
        dd = M[i][0] * M[j][1] - M[j][0] * M[i][1]
        if not (dd > 0 or dd < 0): strict = False
        dets[i, j] = dd
    cnt = 0; with69 = True
    for i, j, k in it.combinations(range(69), 3):
        v = [dets[j, k], -dets[i, k], dets[i, j]]
        if all(t > 0 for t in v) or all(t < 0 for t in v):
            cnt += 1; with69 &= (k == 68)
        elif not (any(t > 0 for t in v) and any(t < 0 for t in v)):
            strict = False
    d69 = [M[i][0] * M[68][1] - M[68][0] * M[i][1] for i in range(68)]
    m = max(i + 1 for i in range(68) if d69[i] > 0)
    split = all(d69[i] > 0 for i in range(m)) and all(d69[i] < 0 for i in range(m, 68))
    report(f"C4 soft vertices at {name}", strict and cnt == expect[name][0] and with69 and split and m == expect[name][1],
           f"all 2-column determinants strictly signed, {cnt} positive 3-kernels among 52,394 triples, all contain 69; "
           f"det(M_i,M_69)>0 for i<={m}, <0 for {m}<i<69 (projective Delta^{m-1} x Delta^{67-m})")

# ---- C5 (optional) the t_z [0.35,0.37] replay log produced by replay.sh ----
tz_done = None
if len(sys.argv) > 1:
    txt = open(sys.argv[1]).read()
    fin = [l for l in txt.splitlines() if l.startswith('final ')]
    hs = re.findall(r'^INPUT ([0-9a-f]{64}) (\S+)$', txt, re.M)
    if fin:
        f = fin[-1].split()
        nodes, leaves, bound, fallback, remaining, depth = map(int, f[1:7]); margin = float(f[7])
        good = remaining == 0 and margin > 0 and nodes == 2 * leaves - 1
        tz_done = good
        report("C5 t_z [0.35,0.37] replay", good,
               f"final counters nodes={nodes} leaves={leaves} box-leaves={bound} solver-fallbacks={fallback} unresolved={remaining} "
               f"max-depth={depth} least-normalized-integer-margin={margin:.3e}; inputs {', '.join(n for _, n in hs) or 'unlisted'}")
    else:
        report("C5 t_z [0.35,0.37] replay", False, "log has no final line (run unfinished or failed)")
        tz_done = False

if not ok_all:
    print("结论：检查失败，见上面的 FAIL 行。"); sys.exit(1)
w = "t_z 的必要窗口收窄为 (0.37, 0.84499999999)，与 t_* 相同；" if tz_done else ""
print("结论：本程序只核验可行性问题的精确前提（壳层、配对、直线竞争者的抵消、软化多面体顶点）"
      + ("与 t_z 在 [0.35,0.37] 上的完整排除树；" + w if tz_done else "；")
      + "两个目标在剩余窗口内是否存在 69 阶可行因子仍未判定，最低阶仍在 {69,70} 中。")
