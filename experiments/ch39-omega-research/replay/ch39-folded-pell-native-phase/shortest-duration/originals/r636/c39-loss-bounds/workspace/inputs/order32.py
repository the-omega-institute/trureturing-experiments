"""Compute the degree-32 loss coefficients at the corrected critical phase."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
INPUT = HERE / "inputs"
MODEL = "33b070763fe518b562f133e8d4abe9b2ea54f734"
LOSS_SIZE = 33
SLOPE_SIZE = 18


def read_json(path):
    def reject_real(value):
        raise ValueError(f"Unexpected noninteger JSON number: {value}")

    return json.loads(path.read_bytes(), parse_float=reject_real, parse_constant=reject_real)


def load_originals():
    receipt = read_json(HERE / "invocation.json")
    files = [(HERE / name, entry) for name, entry in receipt["source"].items()]
    files += [(INPUT / name, entry) for name, entry in receipt["inputs"].items()]
    files.append((HERE / "stdin", receipt["stdin"]))
    for path, entry in files:
        data = path.read_bytes()
        assert len(data) == entry["bytes"] and sha256(data).hexdigest() == entry["sha256"]
    earlier = read_json(INPUT / "r627-invocation.json")
    for name in earlier["inputs"].keys() & receipt["inputs"].keys() - {"brief.md", "goal.json"}:
        for field in ("bytes", "sha256"):
            assert earlier["inputs"][name][field] == receipt["inputs"][name][field]
    assert (INPUT / "r627-exit").read_bytes() == b"0\n"
    r624 = read_json(INPUT / "r624-lower.json")
    r626 = read_json(INPUT / "r626-exact.json")
    r627 = read_json(INPUT / "r627-envelope.json")["conclusion"]
    assert r624["model_commit"] == r626["model_commit"] == r627["model_commit"] == MODEL
    return r624, r626, r627


def target_plus_trace(phase, size, archive):
    """Use the truncated exponential power sum with exact rational arithmetic."""
    make = archive["const"]
    y, one = make(phase, size), make([1], size)
    assert phase[:3] == (0, 0, 0)
    power = exponential = one
    for k in range(1, (size - 1) // 3 + 1):
        power = (power * y).scale(1, k)
        exponential += power
    return (exponential - one) / (exponential + one)


def match_plus_trace(rows, target, archive):
    """Match the full inlet in the plus-half-trace gauge."""
    inlet, loss = archive["match"](rows, target)
    slope_size = min(SLOPE_SIZE, len(target))
    one = archive["const"]([1], slope_size)
    dual = archive["Dual"](inlet.resize(slope_size), one)
    end, value = archive["trajectory"](rows, dual)
    assert end.value.values() == target.values()[:slope_size]
    slope = (value.derivative / end.derivative) * (one - end.value * end.value).scale(1, 2)
    return slope.values(), loss.values()


def match_axis_sum(rows, target, core):
    """Use the axis-sum gauge and a degree-17 inlet match."""
    jet, trajectory = core["Jet"], core["trajectory"]
    inlet = jet((0,))
    while len(inlet.c) < SLOPE_SIZE:
        size = min(2 * len(inlet.c), SLOPE_SIZE)
        inlet = inlet.resize(size)
        end, _ = trajectory(rows, inlet, differentiate=True)
        assert end.derivative.c[0] == 1
        inlet += (target.resize(size) - end.value) / end.derivative
    end, loss = trajectory(rows, inlet, differentiate=True)
    assert end.value.c == target.c[:SLOPE_SIZE]
    one = jet.constant(1, SLOPE_SIZE)
    slope = (loss.derivative / end.derivative) * (one - end.value * end.value).scale(Q(1, 2))
    assert not any(slope.c[:17])
    end, loss = trajectory(rows, inlet.resize(LOSS_SIZE))
    assert end.c[:SLOPE_SIZE] == target.c[:SLOPE_SIZE]
    return slope.c, loss.c


def positive_lift(rows, native, initial):
    """Use backward reachability to find the first shortest positive address lift."""
    viable = [native.positive]
    for label in reversed(rows):
        after = viable[-1]
        viable.append({
            state for state, edges in native.edges.items()
            if any(dest in after and native.labels[dest] == label for dest in edges)
        })
    padding = 0
    while initial not in viable[-1]:
        after = viable[-1]
        viable.append({state for state, edges in native.edges.items()
                       if any(dest in after for dest in edges)})
        padding += 1
        assert padding <= 2
    state = initial
    addresses = []
    constraints = "*" * padding + rows
    for index, label in enumerate(constraints):
        after = viable[len(constraints) - index - 1]
        address, state = next(
            (address, dest) for address, dest in enumerate(native.edges[state])
            if dest in after and (label == "*" or native.labels[dest] == label)
        )
        addresses.append(address)
    result = native.record(addresses)
    assert result["rows"].endswith(rows)
    return dict(result, last_31=rows, padding=padding)


def main():
    r624, r626, r627 = load_originals()
    core = runpy.run_path(str(INPUT / "r626-order30.py"))
    archive = runpy.run_path(str(INPUT / "native-graph.py"))
    y14 = tuple(map(Q, r624["Y14_low_to_high"]))
    y15 = tuple(map(Q, r626["Y15_low_to_high"]))
    phase = r627["phase"]
    p31 = tuple(map(Q, r627["P31_low_to_high"]))
    assert y15 == y14 + (Q(615137185436087, 15 * 2**39),)
    assert y15 == tuple(map(Q, phase["Y15_low_to_high"]))
    assert p31[:-1] == tuple(map(Q, r626["P30_low_to_high"]))
    assert p31[-1] == Q(r627["C31"]) == Q(7364681577585769245479045188563, 2**85)
    parents = tuple(r627["degree31_classes"][0]["endings"])
    assert len(set(parents)) == 4
    assert all(len(rows) == 30 and rows.count("2") == 1 for rows in parents)
    endings = tuple(sorted(row + parent for row in "012" for parent in parents))
    assert len(set(endings)) == 12
    mirror = str.maketrans("01", "10")

    target14 = target_plus_trace(y14, 16, archive)
    r626_parents = r626["degree30_classes"][0]["endings"]
    assert all(parent[1:] in r626_parents for parent in parents)
    for rows in r626_parents:
        slope, _ = match_plus_trace(rows, target14, archive)
        assert not any(slope[:15]) and slope[15] == Q(r626["a15_at_Y14"]) == -y15[-1] / 4

    target15 = target_plus_trace(y15, LOSS_SIZE, archive)
    at_y15 = {rows: match_plus_trace(rows, target15, archive) for rows in (*parents, *endings)}
    a16, = {slope[16] for slope, _ in at_y15.values()}
    assert a16 == Q(phase["common_slope_degree_16_at_Y15"]) == -Q(302328782416367, 2**43)
    y16 = y15 + (-4 * a16,)
    assert y16 == tuple(map(Q, phase["Y16_low_to_high"]))

    axis_target = core["terminal_z"](y16 + (Q(0),) * (LOSS_SIZE - len(y16)))
    target16 = target_plus_trace(y16, LOSS_SIZE, archive)
    assert axis_target.c == target16.values()
    jets = {}
    phase_correction = -2 * a16**2
    for rows, (raw_slope, raw_loss) in at_y15.items():
        slope, loss = match_plus_trace(rows, target16, archive)
        assert (slope, loss) == match_axis_sum(rows, axis_target, core)
        assert all(type(c) is Q for c in (*raw_slope, *raw_loss, *slope, *loss))
        assert not any(raw_slope[:16]) and not any(slope[:17])
        assert loss[:32] == raw_loss[:32] == p31
        assert loss[32] == raw_loss[32] + phase_correction
        jets[rows] = {
            "slope_at_Y15": raw_slope, "loss_at_Y15": raw_loss,
            "slope_at_Y16": slope, "loss_at_Y16": loss,
        }
    for rows, data in jets.items():
        assert data == jets[rows.translate(mirror)]

    a17, = {data["slope_at_Y16"][17] for data in jets.values()}
    y17 = y16 + (-4 * a17,)
    increments = {}
    for rows in endings:
        delta = jets[rows]["loss_at_Y16"][32] - jets[rows[1:]]["loss_at_Y16"][32]
        assert delta == Q(1, 2**(62 if rows[0] == "2" else 64))
        increments[rows] = delta
    ranked = core["rank"]({rows: jets[rows]["loss_at_Y16"][32] for rows in endings})
    c32 = Q(ranked[0]["coefficient"])

    native = archive["Native"]((INPUT / "pinned.lean").read_text())
    lifts = {rows: positive_lift(rows, native, archive["I2"]) for rows in endings}
    attachments = {}
    for repeated in (26, 27, 28):
        attachment = native.record([0] * 3 + [8] * repeated + [1, 37])
        rows = attachment["rows"][-31:]
        assert rows in endings
        attachments[str(repeated)] = dict(
            attachment, last_31=rows, gap_from_C32=jets[rows]["loss_at_Y16"][32] - c32,
        )
    result = {
        "model_commit": MODEL,
        "P32_low_to_high": p31 + (c32,),
        "C32": c32,
        "Y16_low_to_high": y16,
        "Y17_low_to_high": y17,
        "common_slope_degree_16_at_Y15": a16,
        "common_slope_degree_17_at_Y16": a17,
        "degree32_phase_correction": phase_correction,
        "degree32_classes": ranked,
        "predecessor_increments_degree_32": increments,
        "reference_jets": jets,
        "positive_reader_lifts": lifts,
        "attachments_by_8_repetitions": attachments,
    }
    print(json.dumps(result, default=str, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
