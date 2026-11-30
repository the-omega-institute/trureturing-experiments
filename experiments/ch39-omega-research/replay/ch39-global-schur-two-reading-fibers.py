"""在整张双钟环面上清点第 36 至 43 枚的行列式与第零站响应的逆像。"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

equal = run_path(str(Path(__file__).with_name("ch39-equal-determinant-two-loop.py")))
q = equal["q"]

# 用 π 的百万分之一列出粗略中心。存在性、互异性和有没有漏根均另作区间验证。
SEEDS = {
    36: [(978100, 1004956), (996303, 1022334)],
    37: [(685452, 766886), (1246389, 1306206)],
    38: [(311349, 416622), (417171, 311816), (1582743, 1688003), (1687163, 1582671)],
    39: [(1921096, 72068), (1924234, 75235)],
    40: [(127925, 306840), (297165, 107639), (1691593, 1869001), (1888913, 1701250)],
    41: [(299767, 501898), (508946, 305175), (1498577, 1701111), (1695542, 1492517)],
    42: [(727390, 987293), (1032189, 1274308)],
    43: [(711168, 1028056), (997882, 1294329)],
}


def fourier(schur, actual, *, sites=(0,), pairs=()):
    deletions = [(site,) for site in sites] + list(pairs)
    def determinants(phase):
        s = schur(phase)
        result = [s.det().real]
        for deleted in deletions:
            keep = [i for i in range(9) if i not in deleted]
            minor = type(s)([[s[i,j] for j in keep] for i in keep])
            result.append(minor.det().real)
        return result
    targets = determinants(actual)
    n = 19
    points = [acb(0,2*arb.pi()*k/n).exp() for k in range(n)]
    samples = []
    for a in points:
        line = []
        for b in points:
            normalized = [v/t for v,t in zip(determinants({724:a,804:b}), targets)]
            line.append([normalized[0]-1]+[v-normalized[0] for v in normalized[1:]])
        samples.append(line)
    functions = []
    for col in range(len(targets)):
        terms, omitted, curvature = [], arb(0), arb(0)
        for k in range(-9,10):
            transformed = [sum(samples[i][j][col]*points[-i*k%n] for i in range(n))/n
                           for j in range(n)]
            for l in range(-9,10):
                c = sum(v*points[-j*l%n] for j,v in enumerate(transformed))/n
                freq = arb.pi()*(abs(k)+abs(l))
                curvature += abs(c)*freq**2
                if abs(c) < q("1e-50"):
                    omitted += abs(c)*(1+freq)
                else:
                    terms.append((k,l,c))
        functions.append((terms, omitted.upper(), curvature.upper()))
    return functions


def evaluate(functions, center):
    powers = []
    for angle in center:
        z = acb(0,arb.pi()*angle).exp()
        powers.append({k:z**k for k in range(-9,10)})
    val, rows = [], []
    for terms, omitted, _ in functions:
        err = arb(0,omitted)
        f, a, b = err, err, err
        for k,l,c in terms:
            term = c*powers[0][k]*powers[1][l]
            f += term.real
            a -= arb.pi()*k*term.imag
            b -= arb.pi()*l*term.imag
        val.append(f)
        rows.append([a,b])
    return val, arb_mat(rows)


def certify_root_boxes(functions, centers, radius):
    for center in centers:
        values, jac = evaluate(functions,center)
        left = arb_mat([[jac[i,j] for j in range(2)] for i in range(2)]).inv()
        for i in range(2):
            residual = sum(left[i,j]*values[j] for j in range(2))
            # 行和范数控制根盒自映射和整盒导数收缩。
            lipschitz = sum(abs(left[i,j])*functions[j][2] for j in range(2))
            assert abs(residual)/radius+lipschitz*radius < 1


def cover(functions, centers, radius, tolerance=0):
    certify_root_boxes(functions, centers, radius)
    # [0,2]² 的每个叶格，要么有一条读数严格排除，要么属于已证单根盒。
    counts = Counter()
    stack = [(0,0,0)]
    while stack:
        k,i,j = stack.pop()
        r = arb(1)/2**k
        xy = [(2*i+1)*r,(2*j+1)*r]
        if any(all(abs(t-u)+r < radius for t,u in zip(xy, center)) for center in centers):
            counts["root"] += 1
            continue
        value, deriv = evaluate(functions,xy)
        if any(abs(value[a]) > tolerance+r*(abs(deriv[a,0])+abs(deriv[a,1]))+functions[a][2]*r**2/2
               for a in range(len(functions))):
            counts["separated"] += 1
            continue
        assert k < 30
        counts["subdivided"] += 1
        stack.extend((k+1,2*i+x,2*j+y) for x,y in ((0,0),(0,1),(1,0),(1,1)))
    assert counts["root"]+counts["separated"] == 1+3*counts["subdivided"]
    return counts


def check_fiber(functions, seeds, schur, radius):
    centers = []
    readings = []
    narrow = q("1e-18")
    for seed in seeds:
        point = [arb(v)/10**6 for v in seed]
        for _ in range(3):
            residual, jac = evaluate(functions, point)
            step = jac.solve(arb_mat([[v] for v in residual])).entries()
            point = [(u-s).mid() for u,s in zip(point, step)]
        assert all(radius < v < 2-radius for v in point)
        centers.append(point)
        box = [v+arb(0,narrow) for v in point]
        phases = {d:acb(0,arb.pi()*u).exp() for d,u in zip((724,804),box)}
        readings.append(schur(phases).inv()[1,1].real)
    for a,b in combinations(centers, 2):
        assert any(abs(x-y) > 2*radius for x,y in zip(a,b))
    certify_root_boxes(functions, centers, narrow)
    leaves = cover(functions, centers, radius)
    gaps = [abs(a-b) for a,b in combinations(readings,2)]
    assert all(g > q("9.32e-7") for g in gaps)
    return leaves, min(g.lower() for g in gaps)


def verify():
    model, schur, _ = equal["shell"]()
    for height in range(36, 44):
        actual = model["phases"](acb.zeta_zero(height).imag)
        center = [actual[d].arg()/arb.pi() for d in (724,804)]
        center = [v if v>0 else v+2 for v in center]
        functions = fourier(schur, actual, sites=(0,1))
        radius = arb(1)/32768
        leaves, gap = check_fiber(functions[:2], SEEDS[height], schur, radius)
        print(height, "双读数相位数", len(SEEDS[height]), dict(leaves),
              "第一站任意两支的最小绝对差下界", gap.str(13), flush=True)
        print(height, "三读数、唯一根盒",dict(cover(functions,[center],radius,q("1.01e-8"))),flush=True)


if __name__ == "__main__":
    verify()
