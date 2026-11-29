"""两枚实际零点的原壳质量表能否产生所需的一圈色响应。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_mat, arb_series, fmpz_mat, ctx

six = run_path(str(Path(__file__).with_name("ch39-six-moving-thresholds.py")))
ctx.prec = 768
x0 = six["x"][0]
order = 8
ctx.cap = order+1


def refresh_geometry():
    # 原模型首次加载以 192 比特生成固定的边相位。整数格证书另需精确到 10^-56。
    finite = six["spectrum"].__globals__["finite"]
    geometry = finite["pencil"].__globals__["model"]
    theta = geometry["theta"]
    theta.cache_clear()
    geometry["V"] = [20000*(sum(z)-35)*(sum(z)-49)**2-6-arb(2)*(sum(z)-35)/7
                     for z in geometry["sites"]]
    geometry["edges"] = [(i,j,d,geometry["unit"](i,j)*(-1 if d==200 else 1))
                         for i,j,d,_ in geometry["edges"]]
    geometry["rho"] = 104*arb.pi()**2/(100*460**2*theta(804))
    geometry["phases"].__globals__.update(a=theta(724)-theta(244), b=theta(804)-theta(244))
    finite["steps"].cache_clear()


def connection_bound(grids):
    finite = six["spectrum"].__globals__["finite"]
    model = finite["pencil"].__globals__["model"]
    potential = model["V"]
    gamma = arb(34)/1000
    # 细分每条原边后的调和延拓仍给总电导 1。九站正比较阵的两个行和类型。
    for i in range(9):
        neighbors = [b if a == i else a for a,b,_,_ in model["edges"] if i in (a,b)]
        counts = (sum(j < 6 for j in neighbors), sum(6 <= j < 9 for j in neighbors))
        assert counts == ((1,3) if i < 6 else (6,2))
        assert (potential[i]+len(neighbors)-(4 if i < 6 else 8)).contains(0)
    assert (15+arb(97).sqrt())/2 < arb("12.5")
    for scale, far in grids:
        stiffness, mass = finite["pencil"](scale, 36, far)
        degree = [stiffness[i,i].real-(potential[i] if i < len(potential) else 0)
                  for i in range(len(mass))]
        assert all(d > 0 for d in degree)
        assert finite["negative_inertia"](stiffness, degree, gamma) == 0
        high = range(9,len(mass))
        flat = acb_mat([[stiffness[i,i] if i == j else -abs(stiffness[i,j])
                         for j in high] for i in high])
        assert finite["negative_inertia"](flat, mass[9:], arb(165000)) == 0
    print("边上酉输运算子距离的必要下限", (gamma/2000001).str(12))


def lattice_gap(levels):
    scale = 10**56
    logs = [(1024/v).log()/2 for v in levels]
    rounding = arb(".5000001")
    integers = [int((scale*z.mid()+arb(1)/2).floor().unique_fmpz()) for z in logs]
    assert all(abs(scale*z-k) < rounding for z,k in zip(logs,integers))
    n = len(logs)
    basis = fmpz_mat([[int(i==j) for j in range(n)]+[integers[i]] for i in range(n)])
    reduced, change = basis.lll(delta=.99, eta=.501, transform=True)
    assert change*basis == reduced and abs(change.det()) == 1
    gram = reduced*reduced.transpose()
    previous = 1
    lengths = []
    for k in range(1,n+1):
        minor = fmpz_mat([[gram[i,j] for j in range(k)] for i in range(k)]).det()
        lengths.append(arb(minor)/previous)
        previous = minor
    budget = 6*(8*arb.pi()**2/arb("1.0583")**2+7*arb("26.87"))
    costs = [kernels(1/v, arb(1024))[1]-kernels(1/v, x0)[1] for v in levels]
    minimum = min(z.lower() for z in costs+logs)
    assert minimum > arb("1.49622")
    per_end = budget/(2*minimum)+9
    return ((min(lengths)-2*per_end**2).sqrt()-2*rounding*per_end)/scale


def kernels(s, x):
    # 常密度与标量核的线性组合给出 Dirac 密度 3(1-u²)/2。
    if s*x < arb(1)/64:
        z = s*x
        scalar = dirac = arb(0)
        term = arb(1)
        for k in range(1, 37):
            term *= -z*k/(4*k+6)
            scalar -= term/(2*k)
            dirac -= term*(k+1)/(2*k)
        tail = arb(0, ((z/4)**37/74).upper())
        return scalar+tail, dirac+tail
    a = 1+4/(s*x)
    root = a.sqrt()
    q = root*(1/root).atanh()
    scalar = a*(q-1)-arb(1)/3
    dirac = (3*(q-1)-scalar)/2
    return scalar, dirac


def coefficients(s, x):
    # t=s(1+u)。非恒定项来自 log(1+u sxT/(1+sxT))。
    b = s*x/4
    if b < arb("1e-5"):
        moment = arb(1)
        terms = []
        for k in range(1,order+1):
            moment *= b*(k+1)/(k+arb(3)/2)
            h = (-b).hypgeom_2f1(k,k+2,k+arb(5)/2)
            terms.append((-1)**(k-1)*moment*h/(2*k))
        return terms
    a = 1+1/(b*arb_series([1,1]))
    root = a.sqrt()
    q = root*((root+1)/(root-1)).log()/2
    fermion = (3*(q-1)-a*(q-1)+arb(1)/3)/2
    return [fermion[k] for k in range(1,order+1)]


def responses(levels, nodes, terminal):
    result = []
    for v in levels:
        s = 1/v
        k0, k1 = kernels(s, x0)
        pairs = [kernels(s, x) for x in nodes]
        scalar = [a-k0 for a, _ in pairs]
        dirac = [b-k1 for _, b in pairs]
        cost = kernels(s, arb(1024))[1]-k1
        assert cost > 0
        derivs = []
        if terminal:
            initial = coefficients(s, x0)
            expansion = [coefficients(s,x) for x in nodes]
            derivs = [[row[k]-initial[k] for row in expansion] for k in range(order)]
        result.append((scalar, dirac, cost, derivs))
    return result


def separation(rows, nodes, powers):
    # 两个终端各九个轻层。其余方程用来压低成组重层的贡献。
    terminal = rows[1]+rows[2]
    constraints = [values for g in (rows[1], rows[2]) for _, values, _, _ in g[:9]]
    constraints.extend([[x**k-x0**k for x in nodes] for k in range(1, powers+1)])
    assert len(constraints) == len(nodes)-1
    mids = [[v.mid() for v in row] for row in constraints]
    matrix = arb_mat([row[:-1] for row in mids])
    rhs = arb_mat([[-row[-1]] for row in mids])
    coeff = [v.mid() for v in matrix.solve(rhs).entries()]+[arb(1)]
    norm = sum(abs(c) for c in coeff)
    coeff = [c/norm for c in coeff]
    def test(values):
        return sum(c*v for c, v in zip(coeff, values, strict=True))
    target = sum(sign*sum(test(values) for values, _, _, _ in row)
                 for sign, row in zip((1,-1,1,-1), rows, strict=True))
    # 对公开的全部重、轻两端点逐一检查，界内允许任意非负实色权。
    exposures = [(abs(test(values)), cost, [abs(test(d)) for d in derivatives])
                 for _, values, cost, derivatives in terminal]
    margins = []
    for radius in (arb(0), arb("5e-7")):
        cap = arb(0)
        for value, cost, derivatives in exposures:
            variation = sum(d*radius**k for k,d in enumerate(derivatives,1))
            variation += radius**(order+1)/(2*(order+1)*(1-radius))
            cap = max(cap, ((value+variation)/((1-radius)*cost)).upper())
        margins.append(abs(target)-1552*cap)
    return margins


def verify():
    refresh_geometry()
    powers = 5
    nodes = [arb(2)**(j//2)*(arb(3)/2 if j%2 else 1) for j in range(2-powers, 21)]
    small = six["grids"](37257, (632, 804))
    large = six["grids"](78597, (632, 724, 804))
    connection_bound(small+large)
    data = {(g, h): six["spectrum"](g[0], h, g[1]) for g, h in product(small+large, (35, 36))}
    means = {g: (sum(v.log() for v in data[g,35][:9])/9).exp() for g in small+large}
    fixed = {(g,h):responses(data[g,h], nodes, h==36) for g,h in product(large,(35,36))}
    gaps, sharp, band_weights = [], [], []
    for a,b in product(small,large):
        c = means[b]/means[a]
        assert arb(".99") < c < arb("1.01")
        first = {h:[c*v for v in data[a,h]] for h in (35,36)}
        for levels in [first[35],first[36],data[b,35],data[b,36]]:
            assert all(x0 < v < 16 for v in levels[:9])
            assert all(v > 400**2 for v in levels[9:])
        density = sum(first[35][:9])-sum(first[36][:9])+sum(data[b,36][:9])-sum(data[b,35][:9])
        band_weights.append(density*(arb(1)/16-arb(1)/400**2))
        rows = [responses(first[h],nodes,h==36) for h in (35,36)]
        sharp.append(lattice_gap(first[36][:9]+data[b,36][:9]))
        gaps.append(separation(rows+[fixed[b,36],fixed[b,35]],nodes,powers))
    assert len(sharp) == len(gaps) == 32 and len(nodes) == 24
    assert arb(".99")*165000 > 400**2 and arb("1.01")*arb("12.5") < 16
    assert arb("1.01")*arb("12.5")*113 < 38**2 < arb(".99")*165000/113
    assert all(arb("7.51e-12") < w < arb("7.53e-12") for w in band_weights)
    print("任意酉输运的质量空窗 [4M,400M] 内所需带号色权下界",
          min(w.lower() for w in band_weights).str(12))
    assert all(g > arb("2.30e-54") for g in sharp)
    print("原谱整数色权尖阈值残差下界", min(g.lower() for g in sharp).str(12))
    for values, radius, lower in zip(zip(*gaps), ("0", "5e-7"), ("1.03e-25", "4.65e-26"), strict=True):
        least = min(g.lower() for g in values)
        assert least > arb(lower)
        print("原谱相对扰动与归一平滑残差下界", radius, least.str(12))


if __name__ == "__main__":
    verify()
