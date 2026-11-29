"""用矩阵泰勒级数包围九味运行及其在壳阈值标定后的规范投影。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

root = Path(__file__).resolve().parent
identity = run_path(str(root / "ch39-full-flavor-threshold-identity.py"))
prior = identity["prior"]
rg = prior["rg"]
ckm = run_path(str(root / "ch39-flavour-symmetry-gap.py"))["ckm"]
unit = acb_mat([[int(i == j) for j in range(3)] for i in range(3)])
weights = [arb(i)/67 for i in (-66, 3, -3)]
prefix_time = arb(23)


def adj(matrix):
    return matrix.conjugate().transpose()


def initial():
    values = [rg["q"](v)**2 for v in rg["yc"]]
    matrices = [acb_mat([[v[i] if i == j else 0 for j in range(3)] for i in range(3)])
                for v in (values[:3], values[3:6], values[6:])]
    angles = [rg["q"](x) for x in (".22704", ".04275", ".00377", "1.139")]
    mixing = acb_mat(ckm(*(a.sin() for a in angles[:3]), angles[3]))
    assert (mixing*adj(mixing)).contains(unit)
    matrices[1] = mixing*matrices[1]*adj(mixing)
    assert not (matrices[0]*matrices[1]-matrices[1]*matrices[0]).contains(acb_mat(3, 3))
    return matrices


def advance(matrices, length, inverse, slope):
    gauges = [1/g for g in inverse]
    z = [length*k/g for k, g in zip(slope, inverse)]
    sizes = [max(sum(abs(m[i, j]) for j in range(3)).upper() for i in range(3))
             for m in matrices]
    trace_bound = 9*(sizes[0]+sizes[1])+3*sizes[2]
    partners = [sizes[1], sizes[0], arb(0)]
    gauge_combinations = [sum(c*g for c, g in zip(row, gauges)) for row in rg["C"]]
    bounds = [length*(3*(u+v)+2*(trace_bound+c))/rg["loop"]
              for u, v, c in zip(sizes, partners, gauge_combinations)]
    ratio = max(value.abs_upper() for value in [*z, *bounds])
    if ratio > arb(1)/12:
        half = length/2
        middle = [g-k*half for g, k in zip(inverse, slope)]
        first, left = advance(matrices, half, inverse, slope)
        second, right = advance(first, half, middle, slope)
        return second, left+right

    degree = 1
    tail = ratio**2/(1-ratio)
    while not tail < arb("1e-33"):
        degree += 1
        tail *= ratio
    series = [matrices]
    left_factors = []
    integral = arb(0)
    for n in range(degree+1):
        up, down, electron = series[n]
        traces = [m.trace().real for m in series[n]]
        integral += length*sum(w*v for w, v in zip(weights, traces))/(n+1)
        if n == degree:
            break
        total = 3*(traces[0]+traces[1])+traces[2]
        differences = [up-down, down-up, electron]
        left_factors.append([
            (arb(3)/2)*delta+(total-sum(c*g for c, g in zip(row, gauges)))*unit
            for delta, row in zip(differences, rg["C"])
        ])
        next_row = []
        for f in range(3):
            half_rate = sum((left_factors[k][f]*series[n-k][f] for k in range(n+1)),
                            acb_mat(3, 3))
            next_row.append((length/((n+1)*rg["loop"]))*(half_rate+adj(half_rate)))
        series.append(next_row)
        gauges = [g*q for g, q in zip(gauges, z)]

    endpoint = []
    for f, size in enumerate(sizes):
        err = arb(0, (size*tail).upper())
        error_matrix = acb_mat([[acb(err, err) for _ in range(3)] for _ in range(3)])
        endpoint.append(sum((row[f] for row in series), error_matrix))
    remainder = length*tail*3*sum(abs(w)*u for w, u in zip(weights, sizes))
    return endpoint, integral+arb(0, remainder.upper())


def run_grid(log_masses, calibration, prefix):
    matrices = prefix
    integral = arb(0)
    for i, (length, inverse, slope, _, _, _) in enumerate(prior["gauge_segments"](log_masses, calibration)):
        if i == 0:
            assert length > prefix_time
            length -= prefix_time
            inverse = [g-k*prefix_time for g, k in zip(inverse, slope)]
        matrices, area = advance(matrices, length, inverse, slope)
        integral += area
    logs = []
    for m in matrices:
        det = m.det()
        assert det.imag.contains(0) and det.real > 0
        logs.append(det.real.log())
    endpoint = sum(w*l for w, l in zip(identity["exponents"], logs))
    return integral/(32*arb.pi()**3), endpoint


def verify():
    slopes = [2*b/rg["loop"] for b in rg["beta"]]
    prefix, _ = advance(initial(), prefix_time, rg["G0"], slopes)
    options = {}
    masses = {}
    for scale, classes in ((37257, (632, 804)), (78597, (632, 724, 804))):
        options[scale] = [c for n in range(len(classes)+1) for c in combinations(classes, n)]
        for group in options[scale]:
            for z in (35, 36, 37):
                values = prior["spectrum"](scale, z, group)
                masses[scale, group, z] = [v.log()/2 for v in values[:10]]
    reference = {}
    rows = {36: [], 37: []}
    for small, large in product(options[37257], options[78597]):
        gaps = {z: sum(masses[78597, large, z][:9])-sum(masses[37257, small, z][:9])
                for z in (35, 36, 37)}
        shift = gaps[35]/9
        readings = {}
        for z in (35, 36, 37):
            a, b = masses[37257, small, z], masses[78597, large, z]
            assert a[8]+shift < prior["r"].log() < a[9]+shift
            assert b[8] < prior["r"].log() < b[9]
            if (large, z) not in reference:
                reference[large, z] = run_grid(b[:9], arb(0), prefix)
            yb, lb = reference[large, z]
            ya, la = run_grid(a[:9], shift, prefix)
            pure = prior["gauge_integral"](a[:9], shift)-prior["gauge_integral"](b[:9], arb(0))
            weighted = identity["integrated_gauge_weight"](a[:9], shift)-identity["integrated_gauge_weight"](b[:9], arb(0))
            readings[z] = ya-yb, la-lb, pure, weighted
        for z in rows:
            yukawa, endpoint, pure, weighted = [b-a for a, b in zip(readings[35], readings[z])]
            gauge = pure-(gaps[z]-gaps[35])/(2*arb.pi())
            target = (weighted-536*32*arb.pi()**3*gauge)/rg["loop"]
            residual = gauge+yukawa
            endpoint_residual = (endpoint-target)/(1072*arb.pi())
            assert (residual-endpoint_residual).contains(0)
            assert ((residual > 0 and endpoint_residual > 0) or
                    (residual < 0 and endpoint_residual < 0))
            integrated_endpoint = (536*32*arb.pi()**3*yukawa+weighted)/rg["loop"]
            endpoint = endpoint.intersection(integrated_endpoint)
            rows[z].append((yukawa/pure, residual, endpoint, target))
    for z, data in rows.items():
        ratios, residuals, endpoints, targets = zip(*data)
        lower, upper, floor, negatives = {
            36: ("-.000469", ".000294", "3.88e-13", 25),
            37: ("-.000353", "-.000273", "2.16e-13", 21),
        }[z]
        assert len(data) == 32 and sum(v < 0 for v in residuals) == negatives
        assert all(arb(lower) < v < arb(upper) for v in ratios)
        assert all(abs(v) > arb(floor) for v in residuals)
        fractions = [e/t for e, t in zip(endpoints, targets)]
        assert all(arb(".010") < v < arb(".012") for v in fractions)
        print(z, "汤川与纯规范修正之比的外包", min(v.lower() for v in ratios).str(10),
              max(v.upper() for v in ratios).str(10),
              "总残差绝对值下界", min(abs(v).lower() for v in residuals).str(10),
              "负值数", sum(v < 0 for v in residuals),
              "实际与所需端点双差之比的外包", min(v.lower() for v in fractions).str(10),
              max(v.upper() for v in fractions).str(10), flush=True)


if __name__ == "__main__":
    verify()
