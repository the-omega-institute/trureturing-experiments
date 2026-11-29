"""原钟边的四、五步回路怎样产生整塔质量矩随高度的变化。"""
from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

native = run_path(str(Path(__file__).with_name("ch39-native-color-masses.py")))
six = native["six"]
finite = six["spectrum"].__globals__["finite"]
normalized = six["spectrum"].__globals__["normalized_stiffness"]
model = finite["pencil"].__globals__["model"]


def charged_cycles(scale, far):
    graph, exponents = defaultdict(set), {}
    size = 19
    for start, end, kind, _ in model["edges"]:
        count = len(finite["steps"](scale, kind, kind in far))-1
        path = [start, *range(size, size+count), end]
        size += count
        for i, j in zip(path, path[1:]):
            graph[i].add(j)
            graph[j].add(i)
        i, j = path[:2]
        charge = (int(kind == 724), int(kind == 804))
        exponents[i,j] = charge
        exponents[j,i] = tuple(-x for x in charge)

    rings = []
    def visit(path):
        last = path[-1]
        if len(path) >= 3 and path[0] in graph[last] and path[1] < last:
            edges = list(zip(path, path[1:]+path[:1]))
            charge = tuple(map(sum, zip(*(exponents.get(edge, (0,0)) for edge in edges))))
            if any(charge):
                rings.append((edges, charge))
        if len(path) < 5:
            for node in graph[last]:
                if node > path[0] and node not in path:
                    visit(path+[node])
    for node in graph:
        visit([node])
    return size, rings


def clock(height):
    phases = model["phases"](acb.zeta_zero(height).imag)
    return phases[724], phases[804]


def traces(matrix):
    square = matrix*matrix
    cube = square*matrix
    fourth = sum(abs(x)**2 for x in square.entries())
    fifth = sum((x.conjugate()*y).real for x,y in zip(square.entries(), cube.entries()))
    return fourth, fifth


def moments_at_grid(g, clocks, tower_dimension=None):
    size, rings = charged_cycles(*g)
    dimension = size + sum(len(edges) for edges, _ in rings)
    expected = (36,492,0,2647) if size == 43 else (72,936,12,5005)
    assert (sum(len(e)==4 for e,_ in rings), sum(len(e)==5 for e,_ in rings),
            sum(all(q) for _,q in rings), dimension) == expected
    levels = six["spectrum"](g[0], 35, g[1])
    unit = (sum(v.log() for v in levels[:9])/9).exp()
    base = normalized(g[0], 35, g[1])/unit
    raw_ref = traces(base)
    if tower_dimension is not None:
        assert tower_dimension >= dimension
        dimension = tower_dimension
    fourth, fifth = defaultdict(acb), defaultdict(acb)
    block4, block5 = defaultdict(acb), defaultdict(acb)
    factor4, factor5 = arb(dimension)/3-1, arb(dimension)/4-1
    for edges, charge in rings:
        product0 = acb(1)
        for i,j in edges:
            product0 *= base[i,j]
        if len(edges) == 4:
            assert sum(map(abs, charge)) == 1
            diagonal_sum = sum(base[i,i].real for i,_ in edges)
            fourth[charge] += 8*product0
            fifth[charge] += 10*diagonal_sum*product0
            hopping = (factor4*abs(product0)).root(4)
            onsite = factor5*diagonal_sum/(4*factor4)
            assert onsite > 2*hopping
            new_product = hopping**4*product0/abs(product0)
            block4[charge] += 8*new_product
            block5[charge] += 40*onsite*new_product
        else:
            assert len(edges) == 5
            if size == 43:
                assert sum(map(abs, charge)) == 1
            if all(charge):
                assert charge[0] == -charge[1] and abs(charge[0]) == 1
            fifth[charge] += 10*product0
            hopping = (factor5*abs(product0)).root(5)
            assert hopping > 0
            # 五环对角元取 3*hopping，五阶绕行项只使用边。
            block5[charge] += 10*hopping**5*product0/abs(product0)
    observed = {}
    for h, phases in clocks.items():
        actual = traces(normalized(g[0], h, g[1])/unit)
        delta = [x-y for x,y in zip(actual, raw_ref)]
        phase_ratios = [a/b for a,b in zip(phases, clocks[35])]
        def change(coeff):
            return sum((v*(phase_ratios[0]**p*phase_ratios[1]**q-1)).real
                       for (p,q),v in coeff.items())
        for i,(raw,extra) in enumerate(((fourth,block4), (fifth,block5))):
            assert abs(change(raw)-delta[i]) < arb("1e-145")
            residual = (delta[i]+change(extra))/dimension - delta[i]/(i+3)
            assert residual.contains(0) and abs(residual) < arb("1e-145")
        observed[h] = delta
    return unit, observed


def verify():
    native["refresh_geometry"]()
    small = six["grids"](37257,(632,804))
    large = six["grids"](78597,(632,724,804))
    clocks = {h: clock(h) for h in range(35,52)}
    rows = {g:moments_at_grid(g,clocks) for g in small+large}
    def features(h):
        return [part for v,u in zip(clocks[h],clocks[35])
                for part in ((v-u).real,(v-u).imag)]
    for start, threshold in ((36,7531700),(44,20237000)):
        hs = list(range(start,start+5))
        basis = arb_mat([features(h) for h in hs[:4]])
        last = arb_mat([features(hs[4])])
        witness = [-x for x in (last*basis.inv()).entries()]+[arb(1)]
        norm = sum(abs(x) for x in witness)
        for a,b in product(small,large):
            unit, big = rows[b]
            little = rows[a][1]
            s = sum(w*little[h][1] for w,h in zip(witness,hs))/norm
            t = sum(w*big[h][1] for w,h in zip(witness,hs))/norm
            assert abs(s) < arb("1e-145")
            missing = abs((s-t)*unit**5/4)
            assert missing > threshold and abs(t*unit**5/4) > threshold
        print("五个目标高度与纯双钟读数的第五矩最坏误差下界",hs,threshold)
    print("正定方环、五环与原塔的维数", 2647, 5005)


if __name__ == "__main__":
    verify()
