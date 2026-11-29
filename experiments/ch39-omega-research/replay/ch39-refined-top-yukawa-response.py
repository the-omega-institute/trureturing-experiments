"""在公开九层网格上加入单独运行的顶夸克汤川耦合，包围重新标定后的两圈响应。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb

prior = run_path(str(Path(__file__).with_name("ch39-refined-gauge-two-loop-response.py")))
rg = prior["rg"]
loop = rg["loop"]
coefficients = rg["C"][0]
initial_y = rg["y0"][2].exp()
top_projection = sum(w*row[0] for w, row in zip(prior["projection"], rg["D"]))
assert (top_projection + arb(66)/67).contains(0)


def integrating_factor(length, inverse, slope):
    """返回 E(1) 和长度乘以 E 在归一化小段上的积分。"""
    z = [k*length/g for k, g in zip(slope, inverse)]
    assert all(abs(v) <= arb(1)/4 for v in z)
    h = [2*c*length/(loop*g) for c, g in zip(coefficients, inverse)]
    a, b, c = z
    p1, p2, p3 = -sum(z), a*b+a*c+b*c, -a*b*c
    q0 = sum(h)
    q1 = -(h[0]*(b+c) + h[1]*(a+c) + h[2]*(a+b))
    q2 = h[0]*b*c + h[1]*a*c + h[2]*a*b
    coefficients_e = [arb(1)]
    area = arb(1)
    degree = 112
    for m in range(1, degree+1):
        term = -((m-1)*p1+q0)*coefficients_e[-1]
        if m >= 2:
            term -= ((m-2)*p2+q1)*coefficients_e[-2]
        if m >= 3:
            term -= ((m-3)*p3+q2)*coefficients_e[-3]
        coefficients_e.append(term/m)
        area += coefficients_e[-1]/(m+1)
    tail = arb(0, ((4*sum(h)).exp()/2**degree).upper())
    return sum(coefficients_e)+tail, length*(area+tail)


def top_integral(log_masses, calibration):
    running_factor, area = arb(1), arb(0)
    for length, inverse, slope, _, _, _ in prior["gauge_segments"](log_masses, calibration):
        pieces = 1
        while any(abs(k*length)/(pieces*min(g, g-k*length)) > arb(1)/5
                  for g, k in zip(inverse, slope)):
            pieces *= 2
        step = length/pieces
        for i in range(pieces):
            start = [g-i*k*step for g, k in zip(inverse, slope)]
            factor, segment_area = integrating_factor(step, start, slope)
            area += running_factor*segment_area
            running_factor *= factor
    riccati = 9/loop
    denominator = 1-riccati*initial_y*area
    assert denominator > 0
    return -top_projection*denominator.log()/(riccati*32*arb.pi()**3)


def verify():
    decay = 2*sum(coefficients)/loop
    factor, area = integrating_factor(arb(1), [arb(1)]*3, [arb(0)]*3)
    assert (factor-(-decay).exp()).contains(0)
    assert (area-(1-(-decay).exp())/decay).contains(0)
    masses, options = {}, {}
    for scale, classes in ((37257, (632, 804)), (78597, (632, 724, 804))):
        options[scale] = [group for n in range(len(classes)+1) for group in combinations(classes, n)]
        for far in options[scale]:
            for zero in (35, 36, 37):
                x = prior["spectrum"](scale, zero, far)
                masses[scale, far, zero] = [v.log()/2 for v in x[:10]]
    outputs = {36: [], 37: []}
    unscaled = {}
    for s, l in product(options[37257], options[78597]):
        base = (sum(masses[78597, l, 35][:9])-sum(masses[37257, s, 35][:9]))/9
        difference = {}
        for zero in (35, 36, 37):
            a, b = masses[37257, s, zero], masses[78597, l, zero]
            assert a[8]+base < prior["r"].log() < a[9]+base
            assert b[8] < prior["r"].log() < b[9]
            if (l, zero) not in unscaled:
                unscaled[l, zero] = (prior["gauge_integral"](b[:9], arb(0)), top_integral(b[:9], arb(0)))
            g, y = unscaled[l, zero]
            difference[zero] = (prior["gauge_integral"](a[:9], base)-g, top_integral(a[:9], base)-y)
        for z in outputs:
            gauge, top = (difference[z][i]-difference[35][i] for i in (0, 1))
            outputs[z].append((gauge, top, gauge+top))
    for z, rows in outputs.items():
        ratios = [top/gauge for gauge, top, both in rows]
        totals = [both for _, _, both in rows]
        lower, upper = {36: ("-.000469", ".000294"), 37: ("-.000353", "-.000273")}[z]
        assert all(arb(lower) < ratio < arb(upper) for ratio in ratios)
        assert sum(value < 0 for value in totals) == {36: 25, 37: 21}[z]
        assert all(gauge*total > 0 for gauge, _, total in rows)
        print(z, "顶项/纯规范项", min(ratios).str(15), max(ratios).str(15),
              "合计绝对值", min(abs(x) for x in totals).str(12), max(abs(x) for x in totals).str(12),
              "负值数", sum(x < 0 for x in totals))
        print("近外端", *(v.str(14) for v in rows[0]))


if __name__ == "__main__":
    verify()
