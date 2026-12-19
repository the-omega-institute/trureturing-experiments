"""Derive the Pell critical phases and branch coefficients over the rationals."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
MODEL = "33b070763fe518b562f133e8d4abe9b2ea54f734"
MATCH_SIZE = 20
LOSS_SIZE = 39
REFLECT = str.maketrans("01", "10")


def load_archive():
    receipt = json.loads((HERE / "invocation.json").read_bytes())
    for directory, records in ((HERE, receipt["source"]), (INPUTS, receipt["inputs"]),
                               (HERE, {"stdin": receipt["stdin"]})):
        for name, record in records.items():
            data = (directory / name).read_bytes()
            assert len(data) == record["bytes"] and sha256(data).hexdigest() == record["sha256"]
    prior = json.loads((INPUTS / "r632-invocation.json").read_bytes())
    for name in ("native-graph.py", "order32.py", "pinned.lean"):
        for field in ("bytes", "sha256"):
            assert receipt["inputs"][name][field] == prior["inputs"][name][field]
    assert (INPUTS / "r632-exit").read_bytes() == b"0\n"
    jets = json.loads((INPUTS / "r632-jets.json").read_bytes())
    assert jets["model_commit"] == MODEL
    return jets


def path(rows, inlet, algebra):
    """Use h=(V+U)/2 as the projective normalizer, with t a pure-ray parameter."""
    dual = isinstance(inlet, algebra["Dual"])
    size = len(inlet.value if dual else inlet)
    zero, one, eta = (algebra["const"](v, size, dual) for v in ([], [1], [0, 1]))
    t_squared = inlet * inlet
    p = (one + t_squared) / (one - t_squared)
    z = inlet.scale(2) / (one - t_squared)
    q = imbalance = zero
    for row in rows:
        u, v = one - z, one + z
        if row == "2":
            v, imbalance = v - eta*v, imbalance - eta*imbalance
        else:
            sign = 1 if row == "0" else -1
            exchange = (eta * (p - q)).scale(1, 2)
            move = (eta * (v - imbalance.scale(sign))).scale(1, 2)
            p, q = p - exchange, q + exchange
            u, v, imbalance = u - eta*u, v - move, imbalance + move.scale(sign)
        h, cross = (u + v).scale(1, 2), (v - u).scale(1, 2)
        norm = (p*h).scale(2)
        p, z, q, imbalance = ((p*p + h*h + cross*cross) / norm,
                              cross / h,
                              (q*q + (imbalance*imbalance).scale(1, 2)) / norm,
                              (q*imbalance).scale(2) / norm)
    return z, one - one / (p + q)


def critical(rows, algebra):
    """Solve the inlet stationarity equation degree by degree from zero."""
    const, dual = algebra["const"], algebra["Dual"]
    inlet = const([], 1)
    for size in range(2, MATCH_SIZE + 1):
        inlet = inlet.resize(size)
        _, loss = path(rows, dual(inlet, const([1], size)), algebra)
        assert not any(loss.derivative.values()[:-1])
        inlet -= loss.derivative.scale(1, 4)
    end, loss = path(rows, dual(inlet, const([1], MATCH_SIZE)), algebra)
    assert end.derivative.values()[0] == 2
    assert not any(loss.derivative.values())
    z = end.value
    z_square = z*z
    y, power = const([], MATCH_SIZE), z
    for odd in range(1, MATCH_SIZE, 2):
        y += power.scale(2, odd)
        power *= z_square
    return y.values()


def matched(rows, target, trajectory, algebra, start_derivative):
    const, dual = algebra["const"], algebra["Dual"]
    inlet = const([], 1)
    while len(inlet) < MATCH_SIZE:
        size = min(2*len(inlet), MATCH_SIZE)
        inlet = inlet.resize(size)
        end, _ = trajectory(rows, dual(inlet, const([1], size)))
        assert end.derivative.values()[0] == start_derivative
        inlet += (target.resize(size) - end.value) / end.derivative
    one = const([1], MATCH_SIZE)
    end, loss = trajectory(rows, dual(inlet, one))
    assert end.value.values() == target.values()
    slope = (loss.derivative / end.derivative) * (one - end.value*end.value).scale(1, 2)
    end, loss = trajectory(rows, inlet.resize(LOSS_SIZE))
    assert end.values()[:MATCH_SIZE] == target.values()
    return {"loss": loss.values(), "slope": slope.values()}


def finalists(depth):
    return sorted(first + run + "2" + run[-1].translate(REFLECT)
                  for run in ((pair*depth)[:depth-3] for pair in ("01", "10"))
                  for first in "01")


def alternating_gap():
    """Chronological transport of the same-side minus opposite-side discrepancy."""
    b, q, imbalance = Q(0), Q(0), Q(1, 2)
    records = []
    for i in range(32):
        sign = (-1)**i
        b, q, imbalance = (b/4 + q/16 - sign*imbalance/32,
                           q/2 + sign*imbalance/4,
                           sign*q/2 + imbalance/2)
        records.append((b, q, imbalance))
    assert (b, q, imbalance) == (3*(Q(1, 8**16) - Q(1, 16**16))/16, 0, Q(1, 2*8**16))
    # Last shared side is negative, so reflect the center's off-diagonal entries.
    center = (b/2, 3*q/16 - imbalance/8, -q/4 + 3*imbalance/16)
    b, q, imbalance = center
    return b/2 + q/2 + imbalance/4, records, center


def main():
    prior = load_archive()
    algebra = runpy.run_path(str(INPUTS / "native-graph.py"))
    helpers = runpy.run_path(str(INPUTS / "order32.py"))
    parents = finalists(35)
    children = sorted(row + parent for parent in parents for row in "012")
    references = parents + children
    assert len(children) == len(set(children)) == 12
    assert parents == prior["degree36_classes"][0]["endings"]
    p36 = tuple(map(Q, prior["P36_low_to_high"]))

    phases = {rows: critical(rows, algebra) for rows in references}
    y19, = set(phases.values())
    y18 = y19[:-1]
    assert y19 == tuple(map(Q, prior["phase"]["Y19_low_to_high"]))
    assert y18 == tuple(map(Q, prior["phase"]["Y18_low_to_high"]))

    def local_path(rows, inlet):
        return path(rows, inlet, algebra)

    def at_phase(rows, phase):
        target = algebra["tanh_half"](phase, MATCH_SIZE)
        jet = matched(rows, target, local_path, algebra, 2)
        assert jet == matched(rows, target, algebra["trajectory"], algebra, 1)
        return jet

    at_y18 = {rows: at_phase(rows, y18) for rows in references}
    jets = {rows: at_phase(rows, y19) for rows in references}
    a19, = {jet["slope"][19] for jet in at_y18.values()}
    assert y19[-1] == -4*a19
    assert a19 == Q(prior["phase"]["a19_at_Y18"])
    for rows in references:
        assert not any(at_y18[rows]["slope"][:19])
        assert not any(jets[rows]["slope"])
        assert jets[rows]["loss"][:37] == p36
        assert jets[rows]["loss"] == jets[rows.translate(REFLECT)]["loss"]
        assert jets[rows]["loss"][:38] == at_y18[rows]["loss"][:38]
        assert jets[rows]["loss"][38] - at_y18[rows]["loss"][38] == -2*a19*a19
        if rows in parents:
            archive = prior["reference_jets"][rows]["at_Y18"]
            assert tuple(map(Q, archive["slope"])) == at_y18[rows]["slope"]
            assert tuple(map(Q, archive["loss"])) == p36

    deg37 = {rows: jets[rows]["loss"][37] for rows in references}
    gap, run, after_center = alternating_gap()
    for start in "01":
        same, = (rows for rows in parents if rows[0] == rows[1] == start)
        opposite, = (rows for rows in parents if rows[0] != rows[1] == start)
        assert deg37[same] - deg37[opposite] == gap
    c37 = min(deg37[rows] for rows in children)
    p37 = p36 + (c37,)
    prepend_side = Q(1, 2**74)
    groups = defaultdict(list)
    branches = {}
    for rows in children:
        gap_from_minimum = deg37[rows] - c37
        increment = deg37[rows] - deg37[rows[1:]]
        assert increment == (4 if rows[0] == "2" else 1)*prepend_side
        groups[gap_from_minimum].append(rows)
        branches[rows] = {"parent": rows[1:], "C37": deg37[rows],
                          "prepend_increment": increment, "gap": gap_from_minimum}
    assert sorted(groups) == [0, 3*prepend_side, gap, gap + 3*prepend_side]
    assert [len(groups[delta]) for delta in sorted(groups)] == [4, 2, 4, 2]
    assert groups[0] == finalists(36)

    chosen = groups[0][0]
    controls = {}
    for offset in (-1, 1):
        phase = y18 + (y19[-1] + offset,)
        shifted = at_phase(chosen, phase)["loss"]
        assert shifted[:38] == p37 and shifted[38] - jets[chosen]["loss"][38] == Q(1, 8)
        controls[offset] = shifted[38]

    native = algebra["Native"]((INPUTS / "pinned.lean").read_text())
    assert native.trace([0, 10]) == (algebra["I2"], "00")
    lifts = {}
    for rows in groups[0]:
        lift = helpers["positive_lift"](rows, native, algebra["I2"])
        assert lift.pop("last_31") == rows and lift.pop("last_26") == rows[-26:]
        assert lift["reader_pullback"] == "+B"
        lifts[rows] = dict(lift, last_36=rows)
    r = Q(1, 2**16)
    assert 72*r < Q(1, 64)
    assert sum(abs(value)*r**i for i, value in enumerate(y19)) < Q(1, 128)
    eta_cap = Q(1, 288)
    assert 72*eta_cap <= Q(1, 2) and 2 + 72*eta_cap <= 3 and 3*eta_cap < 1
    assert Q(3, 4)/(1 - 35*eta_cap) <= Q(6, 7)

    report = {
        "model_commit": MODEL,
        "P37_low_to_high": p37,
        "C37": c37,
        "degree37_classes": [{"gap": delta, "C37": c37 + delta, "endings": groups[delta]}
                             for delta in sorted(groups)],
        "degree37_branches": branches,
        "parents_C37": {rows: deg37[rows] for rows in parents},
        "alternating_transfer": {"common_sides": 32, "after_each_side": run,
                                 "after_center": after_center, "same_minus_opposite": gap},
        "phase": {"Y18_low_to_high": y18, "Y19_low_to_high": y19, "a19_at_Y18": a19,
                  "Y18_to_Y19_degree38_loss_shift": -2*a19*a19,
                  "degree38_at_Y19_plus_or_minus_eta19": controls},
        "reference_jets": {rows: {"at_Y18": at_y18[rows], "at_Y19": jets[rows]} for rows in references},
        "physical_transfer": {"matched_rows": 36, "eta_power": 38, "loss_error_factor": 9*3**36},
        "positive_reader_lifts": lifts,
        "identity_side_prefix": {"addresses": [0, 10], "rows": "00"},
    }
    print(json.dumps(report, default=str, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
