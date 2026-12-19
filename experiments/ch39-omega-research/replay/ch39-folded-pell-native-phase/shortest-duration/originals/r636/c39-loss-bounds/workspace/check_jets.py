"""Extend R634's degree-38 certificate by fixed-phase loss and mass transfer."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
import runpy

INPUTS = Path(__file__).resolve().parent / "inputs"
MODEL = "33b070763fe518b562f133e8d4abe9b2ea54f734"
REFLECT = str.maketrans("01", "10")


def finalists(depth):
    runs = [(pair * depth)[:depth-3] for pair in ("01", "10")]
    return sorted(side + run + "2" + run[-1].translate(REFLECT)
                  for run in runs for side in "01")


def phase_jet(rows, phase, trajectory, algebra, jacobian):
    """Match the inlet through degree 20 and evaluate loss through degree 40."""
    const, dual = algebra["const"], algebra["Dual"]
    size = 21
    target = algebra["tanh_half"](phase, size)
    inlet = const([], 1)
    while len(inlet) < size:
        precision = min(2 * len(inlet), size)
        inlet = inlet.resize(precision)
        end, _ = trajectory(rows, dual(inlet, const([1], precision)))
        assert end.derivative.values()[0] == jacobian
        inlet += (target.resize(precision) - end.value) / end.derivative
    one = const([1], size)
    end, loss = trajectory(rows, dual(inlet, one))
    assert end.value.values() == target.values()
    slope = (loss.derivative / end.derivative) * (one - end.value * end.value).scale(1, 2)
    _, loss = trajectory(rows, inlet.resize(41))
    return dict(slope=slope.values(), loss=loss.values())


def transport_gaps():
    """Use one-row leading masses and linearized transport only."""
    increments = {"side": Q(1, 64) * Q(1, 4)**36, "center": Q(1, 16) * Q(1, 4)**36}
    records = {}
    for start in (1, -1):
        b, q, t = Q(0), Q(0), Q(start, 2)
        steps = []
        for i in range(35):
            e = start * (-1)**i
            b, q, t = b/4 + q/16 - e*t/32, q/2 + e*t/4, e*q/2 + t/2
            steps.append((b, q, t))
        after_center, gaps = {}, {}
        for n in (33, 34, 35):
            b, q, t = steps[n-1]
            e = start * (-1)**(n-1)
            b, q, t = b/2, 3*q/16 + e*t/8, e*q/4 + 3*t/16
            after_center[n] = (b, q, t)
            gaps[n] = b/2 + q/2 - e*t/4
        records[start] = dict(after_each_side=steps, after_center=after_center, gap=gaps)
    assert increments == {"side": Q(1, 2**78), "center": Q(1, 2**76)}
    assert records[1]["gap"] == records[-1]["gap"]
    assert records[1]["gap"][33] == Q(262141, 2**72)
    assert records[1]["gap"][34] == Q(327677, 2**74)
    return increments, records


def split(words, jets, degree, transport):
    records = {}
    for sign, side in enumerate("01"):
        same, = [word for word in words if word[0] == word[1] == side]
        opposite, = [word for word in words if word[0] != word[1] == side]
        gap = jets[same]["loss"][degree] - jets[opposite]["loss"][degree]
        assert gap == transport[(-1)**sign]["gap"][degree-5]
        records[side] = dict(same=same, opposite=opposite, gap=gap)
    return records


def read(name):
    return json.loads((INPUTS / name).read_bytes())


def main():
    prior = read("r634-jets-stdout")
    coefficients = read("r634-coefficients.json")
    assert prior["model_commit"] == coefficients["model_commit"] == MODEL
    for field in ("P38_low_to_high", "degree38_classes", "phase", "degree39_split_of_C38_winners"):
        assert prior[field] == coefficients[field]
    p38 = tuple(map(Q, prior["P38_low_to_high"]))
    y19 = tuple(map(Q, prior["phase"]["Y19_low_to_high"]))
    y20 = tuple(map(Q, prior["phase"]["Y20_low_to_high"]))
    a20 = Q(prior["phase"]["a20_at_Y19"])
    assert y20 == y19 + (-4*a20,)
    parents = finalists(37)
    assert parents == prior["degree38_classes"][0]["endings"]
    children = sorted(row + parent for row in "012" for parent in parents)
    assert len(set(children)) == 12
    algebra = runpy.run_path(str(INPUTS / "native-graph.py"))
    axis = runpy.run_path(str(INPUTS / "order37.py"))

    def at_phase(rows, phase):
        def axis_path(labels, inlet):
            return axis["path"](labels, inlet, algebra)

        axis_jet = phase_jet(rows, phase, axis_path, algebra, 2)
        assert axis_jet == phase_jet(rows, phase, algebra["trajectory"], algebra, 1)
        return axis_jet

    base = {rows: at_phase(rows, y19) for rows in parents + children}
    centered = {rows: at_phase(rows, y20) for rows in parents + children}
    for rows, jet in base.items():
        assert jet["loss"][:39] == p38
        assert jet["slope"] == (Q(0),)*20 + (a20,)
        other = centered[rows]
        assert not any(other["slope"])
        assert other["loss"][:40] == jet["loss"][:40]
        assert other["loss"][40] - jet["loss"][40] == -2*a20*a20
        assert jet == base[rows.translate(REFLECT)]
        if rows in parents:
            inherited = prior["fixed_phase_jets_at_Y19"][rows]
            assert all(tuple(map(Q, inherited[k])) == jet[k] for k in ("loss", "slope"))

    increments, transport = transport_gaps()
    parent_split = split(parents, centered, 39, transport)
    assert json.loads(json.dumps(parent_split, default=str)) == prior["degree39_split_of_C38_winners"]
    c39 = min(centered[rows]["loss"][39] for rows in children)
    assert c39 == min(centered[rows]["loss"][39] for rows in parents) + Q(1, 2**78)
    p39 = p38 + (c39,)
    groups = defaultdict(list)
    branches = {}
    for rows in children:
        parent = rows[1:]
        coefficient = centered[rows]["loss"][39]
        increment = coefficient - centered[parent]["loss"][39]
        assert increment == increments["center" if rows[0] == "2" else "side"]
        gap = coefficient - c39
        groups[gap].append(rows)
        branches[rows] = dict(parent=parent, C39=coefficient, gap=gap, prepend_increment=increment)
    assert sorted(groups) == [0, Q(3, 2**78), Q(327677, 2**74), Q(5242835, 2**78)]
    assert [len(groups[gap]) for gap in sorted(groups)] == [4, 2, 4, 2]
    assert groups[0] == finalists(38)
    next_split = split(groups[0], centered, 40, transport)

    chosen = next_split["0"]["opposite"]
    offsets = {}
    for step in (-1, 1):
        phase = y19 + (y20[-1] + step,)
        offset = at_phase(chosen, phase)
        assert offset["loss"][:40] == p39
        assert offset["slope"] == (Q(0),)*20 + (Q(step, 4),)
        assert offset["loss"][40] - centered[chosen]["loss"][40] == Q(1, 8)
        offsets[str(step)] = offset

    native = algebra["Native"]((INPUTS / "pinned.lean").read_text())
    identity = algebra["I2"]
    assert native.trace([0, 10]) == (identity, "00")
    pullbacks = {}
    for sign in (1, -1):
        reader = tuple(sign * 4 * v for v in native.reader)
        totals = Counter(native.labels[state] for state in native.edges
                         if algebra["congruence"](state, native.reader) == reader)
        assert totals == {"0": 4, "1": 4}
        pullbacks[sign] = totals
    helper = runpy.run_path(str(INPUTS / "order32.py"))
    lifts = {}
    for rows in groups[0]:
        lift = helper["positive_lift"](rows, native, identity)
        assert lift.pop("last_31") == rows
        assert lift.pop("last_26") == rows[-26:]
        lifts[rows] = dict(lift, last_38=rows)
    attachment = lifts[chosen]
    assert native.trace([0, 10] * 3 + attachment["addresses"])[1] == "00"*3 + attachment["rows"]
    print(json.dumps(dict(
        model_commit=MODEL, P39_low_to_high=p39, C39=c39, degree39_branches=branches,
        degree39_classes=[dict(gap=gap, C39=c39+gap, endings=groups[gap]) for gap in sorted(groups)],
        parent_degree39_split=parent_split, degree40_split_of_C39_winners=next_split,
        independent_transport=transport, prepend_increments=increments,
        phase=dict(Y19_low_to_high=y19, Y20_low_to_high=y20, a20_at_Y19=a20,
                   shift_coefficient_degree40=-2*a20*a20, offsets_at_Y20=offsets),
        jets_at_Y19=base, jets_at_Y20=centered, signed_side_ending_pullbacks=pullbacks,
        positive_lifts=lifts, subsequence_attachment=attachment,
        exact_normalizations=["axis sum", "plus half-trace"],
    ), default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
