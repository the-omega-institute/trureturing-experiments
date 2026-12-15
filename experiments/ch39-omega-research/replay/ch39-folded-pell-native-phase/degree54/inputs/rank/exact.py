"""Compute finite Pell critical values from the block square in the unit-trace chart."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import json
import runpy
import sys

INPUTS = Path(__file__).resolve().parents[1]
UNIFORM = INPUTS / "uniform"
POSITIVE = INPUTS / "positive"
BASE = INPUTS / "bounds"
ARITHMETIC = BASE / "inputs/r643-c46-independent/exact_c46.py"
arithmetic = runpy.run_path(str(ARITHMETIC))
Series, Jet = arithmetic["Series"], arithmetic["Jet"]
REFLECT = str.maketrans("01", "10")
RADIUS = Q(1, 2**16)
EPSILON = Q(1, 2**12)
BOX = Q(1, 2**19)


def strict_at(depth, final="1"):
    previous = "0" if final == "1" else "1"
    run = "".join(previous if distance % 2 == 0 else final
                  for distance in reversed(range(depth - 2)))
    return run + "2" + final if depth >= 2 else final


def alternate_gap(common):
    b, q, t = Q(0), Q(0), Q(1, 2)
    for i in range(common):
        e = (-1)**i
        b, q, t = b/4 + q/16 - e*t/32, q/2 + e*t/4, e*q/2 + t/2
    value = b/4 + q/32 + (-1)**(common-1)*t/64
    m, parity = divmod(common, 2)
    expected = Q(4*2**m - 3, 2**(4*m + 8)) if parity else Q(5*2**m - 6, 2**(4*m + 7))
    assert value == expected > 0
    return value


def path(rows, inlet):
    is_jet = isinstance(inlet, Jet)
    series = inlet.value if is_jet else inlet
    size = len(series.coefficients)
    zero = Series.constant(0, size)
    one = Series.constant(1, size)
    defect = Series((0, 1) + (0,) * (size-2)) if size > 1 else zero
    if is_jet:
        zero, one, defect = (Jet(value, zero, zero) for value in (zero, one, defect))
    inlet_squared = inlet * inlet
    p, q = one, zero
    u = (one - inlet_squared - inlet.scale(2)) / (one + inlet_squared)
    v = (one - inlet_squared + inlet.scale(2)) / (one + inlet_squared)
    t = zero
    retained = one - defect
    for label in rows:
        if label == "2":
            v, t = retained*v, retained*t
        else:
            e = 1 if label == "0" else -1
            exchange = (defect * (p - q)).scale(1, 1)
            diagonal = (defect * (v - t.scale(e))).scale(1, 1)
            p, q = p-exchange, q+exchange
            u, v, t = retained*u, v-diagonal, t+diagonal.scale(e)
        plus = (p*p + (u*u + v*v).scale(1, 1)).scale(1, 1)
        minus = (q*q + (t*t).scale(1, 1)).scale(1, 1)
        trace = plus + minus
        p, q, u, v, t = plus/trace, minus/trace, (p*u)/trace, (p*v)/trace, (q*t)/trace
    return v/u, one-(u+v).scale(1, 1)


def path_jet(rows, inlet):
    size = len(inlet.coefficients)
    return path(rows, Jet(inlet, Series.constant(1, size), Series.constant(0, size)))


@cache
def stationary(rows, size):
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < size:
        precision = min(2 * len(inlet.coefficients), size)
        inlet = inlet.resize(precision)
        terminal, loss = path_jet(rows, inlet)
        assert loss.curvature.values()[0] == 4 and terminal.slope.values()[0] == 4
        inlet -= loss.slope / loss.curvature
    terminal, loss = path_jet(rows, inlet)
    assert not any(loss.slope.coefficients)
    return inlet, terminal.value.log_unit()


@cache
def critical(rows, degree):
    inlet, phase = stationary(rows, degree // 2 + 1)
    return path(rows, inlet.resize(degree+1))[1].values(), phase


def local_classes(depth, old_winners, previous_poly):
    strict = strict_at(depth)
    degree = depth + 1
    candidates = sorted(label + suffix for suffix in old_winners for label in "012")
    values = {rows: critical(rows, degree)[0] for rows in candidates}
    minimum = min(values.values())
    assert minimum == values[strict] and minimum[:-1] == previous_poly
    assert all(value[:-1] == previous_poly for value in values.values())
    gaps = defaultdict(list)
    for rows, value in values.items():
        gaps[value[-1] - minimum[-1]].append(rows)
    if depth >= 5:
        side = Q(1, 4**degree)
        parent_gap = alternate_gap(depth-4)
        assert sorted(gaps) == [0, 3*side, parent_gap, parent_gap+3*side]
        assert [len(gaps[gap]) for gap in sorted(gaps)] == [2, 1, 2, 1]
        assert set(gaps[0]) == {"0"+strict[1:], "1"+strict[1:]}
    return minimum, gaps


def c52():
    old = json.loads((UNIFORM / "coefficients.json").read_bytes())
    positive = json.loads((POSITIVE / "inputs/exact51.json").read_bytes())
    p51 = tuple(map(Q, old["P51_low_to_high"]))
    assert p51 == tuple(map(Q, positive["P51_low_to_high"]))
    depth = 51
    strict = strict_at(depth)
    old_strict = strict_at(depth - 1)
    old_tied = ("0" if old_strict[0] == "1" else "1") + old_strict[1:]
    old_parents = [strict_at(49), ("0" if strict_at(49)[0] == "1" else "1") + strict_at(49)[1:]]
    old_poly, previous_gaps = local_classes(50, old_parents, p51[:-1])
    assert old_poly == p51
    assert sorted(previous_gaps) == [Q(group["gap"]) for group in old["degree51_classes"]]
    for gap, archived in zip(sorted(previous_gaps), old["degree51_classes"], strict=True):
        assert set(previous_gaps[gap]) == {s for s in archived["endings"] if s[-1] == "1"}
    old_value, old_phase = critical(old_strict, 53)
    old_tied_value, old_tied_phase = critical(old_tied, 53)
    assert old_value[:52] == old_tied_value[:52] == p51
    assert old_value[:53] == critical(old_strict.translate(REFLECT), 53)[0][:53]
    assert old_tied_value[52] - old_value[52] == alternate_gap(47)
    y26 = (*(old_phase[:26]), Q(7454400711046907457258987, 2**67))
    assert old_phase == old_tied_phase == y26
    assert y26[:26] == tuple(map(Q, positive["Y25_low_to_high"]))

    polynomial, gaps = local_classes(depth, [old_strict, old_tied], p51)
    strict_value, phase = critical(strict, 53)
    mirrored_value, mirrored_phase = critical(strict.translate(REFLECT), 53)
    assert strict_value == mirrored_value and phase == mirrored_phase == y26
    assert strict_value[:-1] == polynomial
    tied, = set(gaps[0]) - {strict}
    tied_value, tied_phase = critical(tied, 53)
    assert tied_phase == phase and tied_value[:-1] == polynomial
    assert tied_value[53] - strict_value[53] == alternate_gap(48)
    increments = {}
    for group in gaps.values():
        for rows in group:
            parent = old_value if rows[1:] == old_strict else old_tied_value
            increment = critical(rows, 52)[0][52] - parent[52]
            assert increment == Q(4 if rows[0] == "2" else 1, 2**104)
            increments[rows] = increment

    inlet, _ = stationary(strict, 27)
    # Formal inversion of terminal V/U, followed by its exact derivative.
    true_ratio = path(strict, inlet)[0]
    for label, shift in {"Y25": -y26[26], "Y26": Q(0), "Y26+eta^26": Q(1), "Y26-eta^26": Q(-1)}.items():
        phase_shift = Series.constant(shift, 1).resize(27)
        phase_shift = Series((0,)*26 + (phase_shift.coefficients[0],), phase_shift.shift)
        target = true_ratio + phase_shift  # exp(Y26+d*eta^26) modulo eta^27
        terminal, _ = path_jet(strict, inlet)
        adjusted = inlet + (target-terminal.value)/terminal.slope
        terminal, loss = path_jet(strict, adjusted)
        slope = (loss.slope*terminal.value/terminal.slope).values()
        value = path(strict, adjusted.resize(53))[1].values()
        assert terminal.value.values() == target.values()
        assert slope == (Q(0),)*26 + (shift/4,)
        assert value[:52] == p51 and value[52] - polynomial[52] == shift*shift/8

    return dict(
        P52_low_to_high=polynomial, C51=p51[-1], C52=polynomial[-1],
        old_depth50_strict_degree52=old_value[52],
        old_depth50_tie_gap=old_tied_value[52]-old_value[52],
        new_depth51_tie_gap=tied_value[53]-strict_value[53],
        strict_depth51=[strict.translate(REFLECT), strict],
        strict_depth51_degree53=strict_value[53], Y26_low_to_high=phase,
        phase_controls={"Y25_slope_degree26": -phase[26]/4, "Y25_C52_increase": phase[26]**2/8,
                        "Y26_slope_degree26": Q(0), "Y26_plus_or_minus_eta26_C52_increase": Q(1, 8)},
        classes=[{"gap": gap, "endings": sorted(words + [word.translate(REFLECT) for word in words])}
                 for gap, words in sorted(gaps.items())],
        side_prepend_increment=Q(1, 2**104), exact_prepend_increments_ending1=increments,
    )


def all_ranks():
    winners = ["1"]
    polynomial = critical("1", 2)[0]
    rows = {}
    for depth in range(2, 52):
        polynomial, gaps = local_classes(depth, winners, polynomial)
        winners = gaps[0]
        rows[depth] = {"winners_ending1": winners, "positive_gaps": sorted(gap for gap in gaps if gap)}
    assert [min(rows[d]["positive_gaps"]) for d in (2, 3, 4)] == [Q(1,128), Q(3,256), Q(3,1024)]
    return {"ranks": rows, "P52_low_to_high": polynomial}


if __name__ == "__main__":
    actions = {"critical": c52, "ranks": all_ranks}
    print(json.dumps(actions[sys.argv[1]](), default=str, indent=2, allow_nan=False))
