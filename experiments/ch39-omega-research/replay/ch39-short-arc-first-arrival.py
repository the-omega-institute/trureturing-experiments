"""十九站任意补弧的最早到达时间、两钟生成元和共同速度的锐误差。"""
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def short_paths(arcs, start, target, upper):
    """沿完整站图枚举简单路，用余下的大圆距离作严格下界。"""
    routes = {}

    def extend(path, length):
        i = path[-1]
        if i == target:
            routes[path] = length
            return
        for j in range(len(arcs)):
            if j in path:
                continue
            cost = length + arcs[i][j]
            bound = cost + arcs[j][target]
            if bound > upper:
                continue
            assert bound < upper
            extend((*path, j), cost)

    extend((start,), arb(0))
    return routes


def route_edges(path):
    return {tuple(sorted((i, j))) for i, j in zip(path, path[1:])}


def best_speed(lengths, targets):
    a, b = (t - lengths[0] for t in lengths[1:])
    A, B = targets
    assert a > 0 and b > 0 and 0 < A < B
    return (A+B)/(a+b), abs(a*B-b*A)/(a+b)


def verify():
    directory = Path(__file__).parent
    geo = run_path(str(directory / "ch39-arc-relative-determinant.py"))
    voronoi = run_path(str(directory / "ch39-voronoi-shell-threshold.py"))
    ctx.prec = 192
    sites = geo["sites"]
    edges = {(i,j) for i,j,_ in voronoi["conductances"](17, sites)}
    degrees = [sum(i in edge for edge in edges) for i in range(len(sites))]
    outer = [i for i,k in enumerate(degrees) if k == 3]
    inner = [i for i,k in enumerate(degrees) if k == 4]
    assert len(edges) == 42 and outer == list(range(6)) and inner == [6,7,8]
    direct = {(i,j) for i in outer for j in inner}
    assert len(direct) == 18 and not direct & edges
    images = set()
    for perm in permutations(range(3)):
        sigma = [sites.index(tuple(s[k] for k in perm)) for s in sites]
        assert {tuple(sorted((sigma[i],sigma[j]))) for i,j in edges} == edges
        images.add(sigma[0])
    assert images == set(outer)
    arcs = [[geo["theta"](sum((x-y)**2 for x,y in zip(a,b,strict=True)))
             if a != b else arb(0) for b in sites] for a in sites]
    limits = [arb(".54"), arb("1.04"), arb("1.102")]
    paths = [short_paths(arcs, 0, j, u) for j,u in zip(inner, limits, strict=True)]
    assert list(map(len, paths)) == [2,7,9]
    base_paths = [(0,11,6), (0,9,10,7), (0,11,6,14,8)]
    bare = []
    for group, path in zip(paths, base_paths, strict=True):
        assert route_edges(path) <= edges
        assert all(group[path] < value for p,value in group.items()
                   if p != path and route_edges(p) <= edges)
        bare.append(group[path])

    direct_lengths = [arcs[0][j] for j in inner]
    assert all(a.overlaps(geo["theta"](d)) for a,d in zip(direct_lengths,(244,724,804),strict=True))
    targets = [t - direct_lengths[0] for t in direct_lengths[1:]]
    speed, error = best_speed(bare, targets)
    print("42 边首达弧长", [v.str(14) for v in bare])
    print("42 边最佳共同慢度与最大生成元误差", speed.str(14), error.str(14))
    assert arb(".002004") < error < arb(".002005")

    # 在全部候选中找锐界，再用同一张实际增广图达到。
    witness = ((0,11,6), (0,7), (0,8))
    optimum_scale, optimum = best_speed([g[p] for g,p in zip(paths,witness,strict=True)],targets)
    assert arb(".00016666000") < optimum < arb(".00016666002")
    for triple in product(*paths):
        if all(len(p) == 2 for p in triple) or triple == witness:
            continue
        seq = [g[p] for g,p in zip(paths,triple,strict=True)]
        assert best_speed(seq,targets)[1] > optimum
    # 每个外站的两条远端直达弧均接通，通往 244 近端的六条边全部留空。
    far_links = {(i,j) for i,j in direct if sum((x-y)**2 for x,y in zip(sites[i],sites[j])) in (724,804)}
    assert len(far_links) == 12
    augmented = edges | far_links
    for group,p in zip(paths,witness,strict=True):
        assert route_edges(p) <= augmented
        assert all(group[p] < length for q,length in group.items()
                   if q != p and route_edges(q) <= augmented)
    print("未接齐十八条直达弧的全局最佳误差与达到慢度", optimum.str(16), optimum_scale.str(16))

    for n in (1,19,35,11430,11431,11432,964890,27804036):
        h = acb.zeta_zero(n).imag
        clocks = geo["phases"](h)
        observed = [acb(0,h*(t-bare[0])).exp() for t in bare[1:]]
        direct_readout = [acb(0,h*a).exp() for a in targets]
        for value,d in zip(direct_readout,(724,804),strict=True):
            assert value.overlaps(clocks[d])
        errors = [abs((v/clocks[d]).arg()) for v,d in zip(observed,(724,804),strict=True)]
        assert max(e.lower() for e in errors) > arb(".01")
        print(n, "42 边原速两钟角误差", [e.str(10) for e in errors])


if __name__ == "__main__":
    verify()
