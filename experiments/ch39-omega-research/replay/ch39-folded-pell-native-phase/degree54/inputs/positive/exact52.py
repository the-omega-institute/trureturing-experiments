"""Independent unit-trace block recurrence and exact C51/C52 certificates."""
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from inputs.model.u1_chart import Series
from inputs.model.r623_audit import Series as RationalSeries

ROOT = Path(__file__).resolve().parent
REFLECT = str.maketrans("01", "10")


def monomial(degree, size):
    return Series(tuple(int(i == degree) for i in range(size)))


def drop(series, order):
    return Series(series.coefficients[order:], series.shift)


def dyadic(values):
    shift = max(value.denominator.bit_length() - 1 for value in values)
    assert all((1 << shift) % value.denominator == 0 for value in values)
    return Series(tuple(int(value * (1 << shift)) for value in values), shift)


def trajectory(rows, inlet):
    # The rational series scale takes a denominator and the dyadic scale takes its log2.
    if isinstance(inlet, RationalSeries):
        size = len(inlet)
        one = RationalSeries.from_q((1,),size)
        zero = RationalSeries.from_q((),size)
        defect = RationalSeries.from_q((0,1),size)
        half_parameter = 2
    else:
        size = len(inlet.coefficients)
        one = Series.constant(1,size)
        zero = Series.constant(0,size)
        defect = monomial(1,size)
        half_parameter = 1
    retain = one - defect
    half = defect.scale(1, half_parameter)
    # Plus block after a fixed basis rotation. Its diagonal imbalance is
    # (V+U)/2 and its off diagonal is (V-U)/2, both rational in the inlet.
    p, q, minus = one+inlet*inlet, zero, zero
    axial, off = one-inlet*inlet, inlet.scale(2)
    for row in rows:
        u, v = axial-off, axial+off
        if row == "2":
            v, minus = retain*v, retain*minus
        else:
            sign = (-1)**int(row)
            transferred_trace = half*(p-q)
            transferred_v = half*(v-minus.scale(sign))
            p, q = p-transferred_trace, q+transferred_trace
            u, v = retain*u, v-transferred_v
            minus += transferred_v.scale(sign)
        axial, off = (v+u).scale(1, half_parameter), (v-u).scale(1, half_parameter)
        a, d = p+axial, p-axial
        square_a, square_d = a*a+off*off, d*d+off*off
        square_off = (a+d)*off
        square_q, square_minus = q*q+(minus*minus).scale(1, half_parameter), (q*minus).scale(2)
        p = (square_a+square_d).scale(1, half_parameter)
        inverse = one/(p+square_q)
        axial, off = (square_a-square_d).scale(1, half_parameter)*inverse, square_off*inverse
        p, q, minus = p*inverse, square_q*inverse, square_minus*inverse
    return off/axial, one-axial


def stationary(rows, precision):
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < precision:
        old_size = len(inlet.coefficients)
        size = min(2 * old_size, precision)
        # The centered derivatives are exact modulo eta^size after division.
        wide = inlet.resize(3*size)
        shift = monomial(size, 3*size)
        _, center = trajectory(rows, wide)
        _, plus = trajectory(rows, wide+shift)
        _, minus = trajectory(rows, wide-shift)
        slope = drop(plus-minus, size).resize(size).scale(1, 1)
        curvature = drop(plus+minus-center.scale(2), 2*size)
        assert not any(slope.coefficients[:old_size])
        assert curvature.values()[0] == 4
        inlet = inlet.resize(size) - slope/curvature
    wide = inlet.resize(2*precision)
    shift = monomial(precision, 2*precision)
    assert trajectory(rows, wide+shift)[1].values() == trajectory(rows, wide-shift)[1].values()
    z, _ = trajectory(rows, inlet)
    one = Series.constant(1, precision)
    phase = ((one+z)/(one-z)).log_unit()
    return inlet, phase


def cayley(phase, rational=False):
    # Q-series exponential followed by (exp(y)-1)/(exp(y)+1).
    size = len(phase)
    powers = [Q(1)]
    for k in range(1, size):
        powers.append(sum(i*phase[i]*powers[k-i] for i in range(1, k+1))/k)
    values = [Q(0)]
    for k in range(1, size):
        values.append((powers[k]-sum(powers[i]*values[k-i] for i in range(1,k)))/2)
    return RationalSeries.from_q(values,size) if rational else dyadic(values)


def match(rows, target):
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < len(target.coefficients):
        old = len(inlet.coefficients)
        new = min(2*old, len(target.coefficients))
        inlet = inlet.resize(new)
        z, _ = trajectory(rows, inlet)
        dz, _ = trajectory(rows, inlet+monomial(old, new))
        derivative = drop(dz-z, old)
        residual = target.resize(new)-z
        assert not any(residual.coefficients[:old])
        assert derivative.values()[0] == 2
        correction = drop(residual, old)/derivative
        inlet += Series((0,)*old+correction.coefficients, correction.shift)
    assert trajectory(rows, inlet)[0].values() == target.values()
    return inlet


def match_rational(rows, target):
    inlet = RationalSeries.from_q((0,),1)
    while len(inlet) < len(target):
        old = len(inlet)
        new = min(2*old,len(target))
        inlet = inlet.resize(new)
        z, _ = trajectory(rows,inlet)
        shifted, _ = trajectory(rows,inlet+RationalSeries.from_q((0,)*old+(1,),new))
        delta = shifted-z
        residual = target.resize(new)-z
        assert not any(residual.num[:old])
        derivative = RationalSeries(delta.num[old:],delta.den)
        assert derivative.values()[0] == 2
        correction = RationalSeries(residual.num[old:],residual.den)/derivative
        inlet += RationalSeries((0,)*old+correction.num,correction.den)
    assert trajectory(rows,inlet)[0].values() == target.values()
    return inlet


def vector(data, key):
    return tuple(map(Q, data[key]))


def read(name):
    return json.loads((ROOT / "inputs/prior" / name).read_bytes())


def classes(values, degree):
    least = min(jet[degree] for jet in values.values())
    groups = defaultdict(list)
    for rows, jet in sorted(values.items()):
        assert jet == values[rows.translate(REFLECT)]
        groups[jet[degree]-least].append(rows)
    return [dict(gap=gap, rows=groups[gap]) for gap in sorted(groups)]


def verify():
    old = read("exact50.json")
    positive = read("exact51.json")
    uniform = read("uniform51.json")
    parents = old["candidate_classes"][0]["rows"]
    children = [label+parent for parent in parents for label in "012"]
    new_parents = positive["C51_candidate_classes"][0]["rows"]
    grandchildren = [label+parent for parent in new_parents for label in "012"]
    short = positive["selected_suffix"]
    strict = "0"+"10"*24+"21"
    assert strict[1:] == short and len(strict) == 51
    values, phases, inlets = {}, {}, {}
    for rows in parents + children + grandchildren:
        mirror = rows.translate(REFLECT)
        if mirror in values and rows not in (short.translate(REFLECT), strict.translate(REFLECT)):
            values[rows], phases[rows], inlets[rows] = values[mirror], phases[mirror], inlets[mirror]
            continue
        inlet, phase = stationary(rows, 27)
        values[rows] = trajectory(rows, inlet.resize(54))[1].values()
        phases[rows], inlets[rows] = phase, inlet.values()

    p51 = vector(positive, "P51_low_to_high")
    y25 = vector(positive, "Y25_low_to_high")
    y26 = vector(uniform, "Y26_low_to_high")
    assert p51 == vector(uniform, "P51_low_to_high")
    assert y26[:26] == y25 and y26[26] == Q(7454400711046907457258987, 2**67)
    assert all(phase == y26 for phase in phases.values())
    assert all(values[rows][:51] == p51[:51] for rows in parents + children)
    assert values[short][:52] == p51
    assert all(values[rows][51]-values[rows[1:]][51] == Q(4 if rows[0] == "2" else 1,2**102)
               for rows in children)
    classes51 = classes({rows: values[rows] for rows in children}, 51)
    assert classes51 == [dict(gap=Q(item["gap"]), rows=sorted(item["rows"]))
                         for item in positive["C51_candidate_classes"]]
    assert classes51 == [dict(gap=Q(item["gap"]), rows=sorted(item["endings"]))
                         for item in uniform["degree51_classes"]]

    assert all(values[rows][:52] == p51 for rows in grandchildren)
    assert all(values[rows][52]-values[rows[1:]][52] == Q(4 if rows[0] == "2" else 1,2**104)
               for rows in grandchildren)
    best = values[strict]
    tie_gap = Q(33554429, 2**100)
    pair = {short, short.translate(REFLECT)}
    assert all(values[rows][52]-values[short][52] == (0 if rows in pair else tie_gap)
               for rows in new_parents)
    classes52 = classes({rows: values[rows] for rows in grandchildren}, 52)
    assert [item["gap"] for item in classes52] == [0,Q(3,2**104),tie_gap,tie_gap+Q(3,2**104)]
    assert [len(item["rows"]) for item in classes52] == [4,2,4,2]
    assert strict in classes52[0]["rows"]
    assert best[52] == values[short][52]+Q(1,2**104)

    phase_controls = {}
    targets = {"Y25": y26[:26]+(Q(0),), "Y26": y26,
               "Y26-eta^26": y26[:26]+(y26[26]-1,),
               "Y26+eta^26": y26[:26]+(y26[26]+1,)}
    for label, target_phase in targets.items():
        inlet = match(strict, cayley(target_phase))
        loss = trajectory(strict, inlet.resize(53))[1].values()
        gap = (target_phase[26]-y26[26])**2/8
        assert loss[:52] == p51 and loss[52]-best[52] == gap
        phase_controls[label] = dict(degree52_gap=gap, degree52=loss[52])

    # Recompute all the archived R647 fixed-phase controls through degree 52.
    old_controls = {}
    for label, target in (("Y24",y25[:25]),("Y25",y25),("Y25-eta^26",y25+(-1,)),
                          ("Y25+eta^26",y25+(1,))):
        # The worst displacement from stationarity is O(eta^25).
        # A phase match through degree 27 therefore preserves degree 52.
        target = tuple(map(Q,target))+(Q(0),)*(28-len(target))
        inlet = match_rational(short,cayley(target,rational=True))
        loss = trajectory(short,inlet.resize(53))[1].values()
        item = dict(loss_degree_50_gap=loss[50]-p51[50],
                    loss_degree_51_gap=loss[51]-p51[51], loss_degree_52=loss[52])
        assert item == {key: Q(val) for key,val in positive["phase_controls"][label].items()}
        old_controls[label] = item
    return dict(C51=p51[51], C52=best[52], C52_denominator_power_of_two=best[52].denominator.bit_length()-1,
                P52_low_to_high=best[:53], Y26_low_to_high=y26, selected_suffix=strict,
                C51_classes=classes51, C52_classes=classes52, phase_controls=phase_controls,
                R647_phase_controls=old_controls, branches={rows: dict(loss=values[rows][:53],
                stationary_inlet=inlets[rows], phase=phases[rows]) for rows in sorted(values)})


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, sort_keys=True, indent=2, allow_nan=False))
