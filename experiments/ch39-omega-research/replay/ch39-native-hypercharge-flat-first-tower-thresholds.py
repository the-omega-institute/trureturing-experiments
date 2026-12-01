"""复算两个实际黎曼零点上原生 003 连续 Dirac 塔的一圈尖阈值。"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
CLOCK_COMMIT = "bbdcc460ce6c39e80ae1b7fef50cb427d4af52c0"
STRESS_COMMIT = "5ad68e0650db61d1ac07ffbf34e5c70f51bc92a1"
GAUGE_COMMIT = "08fa82013dca1abc23019ead0b823d2f8099ed48"
CLOCK = "ch39-real-zero-clock-flat-twists-three-chiral-modes"
WILSON = "ch39-native-plaquette-finite-wilson-flavor-kinetic"
SOURCES = {
    f"{CLOCK}.py": "38f6deaebdba50b1f97ca6560451c2c1471fae59a3fb7e5deb582203bf956467",
    f"{CLOCK}.md": "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-native-three-flavor-flux-orbits-kinetic-gap.py":
        "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f",
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-four-high-magnetic-targets.py":
        "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "ch39-raw-mirror-gauge-density-at-99596.md":
        "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "ch39-4194321-actual-joint-continuation.md":
        "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
    f"{WILSON}.py": "3cc48a317e085117412dc2f7b4e14677fdc3d8c959f162a70048426c8d707131",
    f"{WILSON}.md": "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03",
    "ch39-native-dirac-tower-gauge-threshold-projection.md":
        "8c5c37b443e3bbff032869bbe9075072111882a9398945a66a76c13db7b4d5aa",
}

# (色表示维数, 弱表示维数, 6Y, 味符号)
FIELDS = {
    "Q": (3, 2, 1, 1),
    "L": (1, 2, -3, 1),
    "u^c": (3, 1, -4, -1),
    "d^c": (3, 1, 2, -1),
    "e^c": (1, 1, 6, -1),
}
ALL = tuple(FIELDS)
GROUPS = {
    key: tuple(f for f, (_, _, q, s) in FIELDS.items() if s * q % 7 == key)
    for key in (1, 4, 5)
}
assert GROUPS == {1: ("Q", "e^c"), 4: ("L", "u^c"), 5: ("d^c",)}
CUTS = (10, 20)


def add_vectors(vectors, dimension):
    return tuple(map(sum, zip((0,) * dimension, *vectors, strict=True)))


def project(vector):
    b1, b2, b3 = vector
    return b1 - b2, b2 - b3


def gauge_traces():
    traces = {}
    for field, (d3, d2, q, _) in FIELDS.items():
        traces[field] = (d3 * d2 * F(q * q, 60),
                         F(d3, 2) * (d2 == 2), F(d2, 2) * (d3 == 3))
    assert add_vectors(traces.values(), 3) == (2, 2, 2)
    return traces


def masses(character, dual_gram, rectangle, ball, limit):
    a, b, c = (ball(dual_gram[i][j]) for i, j in ((0, 0), (0, 1), (1, 1)))
    result = []
    for m in product(*rectangle):
        p, r = (n + t for n, t in zip(m, character, strict=True))
        value = 4 * arb.pi()**2 * (a * p**2 + 2 * b * p * r + c * r**2)
        assert value > 0
        if value < limit:
            result.append((m, value))
        else:
            assert value > limit
    return result


def ordered(events):
    events.sort(key=lambda event: event[3].mid())
    assert all(left[3].upper() < right[3].lower() for left, right in zip(events, events[1:]))
    return events


def staircase(events, ticks, dirac):
    rows = []
    above = (0, 0, 0)
    for line, residue, m, value, fields in events:
        jump = add_vectors((dirac[f] for f in fields), 3)
        above = tuple(a + j for a, j in zip(above, jump))
        rows.append({
            "line": line, "k": residue, "m": m, "fields": fields,
            "D2_ticks": ticks(value), "jump_b": jump, "jump_Pb": project(jump),
            "above_b": above, "above_Pb": project(above),
        })
    return rows


def at_cut(events, cut, ticks, dirac, ball):
    assert all(value < cut or value > cut for _, _, _, value, _ in events)
    active = [(value, fields) for _, _, _, value, fields in events if value < cut]
    counts = Counter(field for _, fields in active for field in fields)
    beta = add_vectors((dirac[f] for _, fields in active for f in fields), 3)
    # Δ(α_i^-1−α_j^-1) from a common subtraction below all positive masses.
    delta = add_vectors((
        tuple(-ball(component) * (arb(cut) / value).log() / (4 * arb.pi())
              for component in project(add_vectors((dirac[f] for f in fields), 3)))
        for value, fields in active
    ), 2)
    return {
        "counts": {field: counts[field] for field in FIELDS},
        "b": beta, "Pb": project(beta), "delta_inverse_coupling_ticks": tuple(map(ticks, delta)),
    }, delta


def native_geometry(clock, flux, algebra, wilson):
    grams, _, _, _ = clock["geometry_certificate"](flux, algebra)
    assert grams == (((F(4, 5), F(-1, 5)), (F(-1, 5), F(4, 5))), ((2, 3), (3, 6)))
    metric = tuple(tuple(F(i == j) - F(1, 5) for j in range(4)) for i in range(4))
    cotangent = algebra["inverse"](metric)
    u = flux["SHORT"]
    v = algebra["apply"](algebra["rational_star"](metric), u)
    assert all(entry.denominator == 1 for entry in v)
    v = tuple(map(int, v))
    forms = flux["signed_triplet"](u, v)
    assert all(sum(column) == 0 for column in zip(*forms))
    assert tuple(algebra["index"](z) for z in forms) == (0, 0, 3)
    for z, square in zip(forms[:2], (3, 15)):
        assert flux["dot"](z, algebra["apply"](algebra["exterior_square"](cotangent), z)) == square
    steps = tuple(flux["root"](i, 4) for i in range(4))
    complements = ((steps[0], steps[1]), (steps[1], steps[3]))
    degrees = []
    for z, basis, complement in zip(forms[:2], flux["NULL_BASES"], complements, strict=True):
        assert abs(algebra["determinant"](basis + complement)) == 1
        degrees.append(wilson["evaluate_face"](z, *complement))
    assert degrees == [1, -1]
    phases = tuple(tuple(F(n[0], 7) for n in basis) for basis in flux["NULL_BASES"])
    assert phases == ((0, 0), (F(1, 7), F(3, 7)))
    exponents = [tuple(wilson["evaluate_face"](z, wilson["STEPS"][i], wilson["STEPS"][j])
                       for i, j in wilson["FACES"]) for z in forms]
    weights = tuple(1 + 2 * sum(map(wilson["filter_value"], column))**2 for column in exponents)
    assert weights == (99, 19, 1)
    stress = tuple(sum(algebra["stress"](metric, cotangent, z), ()) for z in forms)
    assert all(sum(w * value for w, value in zip(weights, row)) == 0 for row in zip(*stress))
    return grams, tuple(degrees), weights


def height_spectrum(clock, hardy_z, frequencies, grams, inverse, dirac, index, cut, signs):
    ball, ticks = clock["ball"], clock["interval_ticks"]
    denominator = clock["HEIGHT_SCALE"]
    left, right = (arb(n) / denominator for n in (cut, cut + 1))
    counts = tuple(int(h.zeta_nzeros().unique_fmpz()) for h in (left, right))
    assert counts == (index - 1, index)
    assert all(sign * hardy_z(h) > 0 for sign, h in zip(signs, (left, right)))
    lifted = tuple(left.union(right) * nu for nu in frequencies)
    x, y = map(clock["torus_residue"], lifted)
    assert 0 < x < 1 and 0 < y < 1
    assert all(not (14 * x - j).contains(0) for j in range(15))

    bound = 4 * arb.pi() * arb(3).sqrt()
    assert max(CUTS) < bound
    # Cauchy–Schwarz: (m+t)_i² < H_ii sqrt(3)/pi for every point below bound.
    for gram, radii in zip(grams, ((1, 1), (F(3, 2), 2)), strict=True):
        assert all(ball(gram[i][i]) * arb(3).sqrt() / arb.pi() < ball(radius**2)
                   for i, radius in enumerate(radii))
    h_u, h_v = map(inverse, grams)
    u_events = [("u", None, m, value, ALL)
                for m, value in masses((x, y), h_u, (range(-1, 1),) * 2, ball, bound)]
    events_by_k = {}
    for k, fields in [(0, ALL), *GROUPS.items()]:
        t = x + ball(F(k, 7)), y + ball(F(1, 2) + F(3 * k, 7))
        assert 0 < t[0] < 2 and 0 < t[1] < 4
        events_by_k[k] = [("v", k, m, value, fields)
                          for m, value in masses(t, h_v, (range(-3, 2), range(-5, 2)), ball, bound)]
    events = ordered(u_events + [ev for k in GROUPS for ev in events_by_k[k]])
    control = ordered(u_events + events_by_k[0])
    assert len(control) == 5
    assert all(project(add_vectors((dirac[f] for f in fields), 3)) == (0, 0)
               for _, _, _, _, fields in control)
    first, second = [project(add_vectors((dirac[f] for f in event[4]), 3)) for event in events[:2]]
    minor = first[0] * second[1] - first[1] * second[0]
    assert minor == F(8, 15)
    readouts, deltas = {}, {}
    for cutoff in CUTS:
        readouts[cutoff], deltas[cutoff] = at_cut(events, cutoff, ticks, dirac, ball)
    assert all(not component.contains(0) for delta in deltas.values() for component in delta)
    return {
        "index": index, "height_ticks": (cut, cut + 1), "height_denominator": denominator,
        "zero_counts": counts, "hardy_Z_signs": signs, "raw_clock_ticks": (ticks(x), ticks(y)),
        "ordered_events": staircase(events, ticks, dirac),
        "chi_zero_events": staircase(control, ticks, dirac),
        "cuts": readouts, "rank": 2, "first_two_projected_jumps_determinant": minor,
    }, events, deltas


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization.")
    for filename, digest in SOURCES.items():
        if sha256((ROOT / filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected SHA-256 for {filename}")

    clock = run_path(str(ROOT / f"{CLOCK}.py"))
    algebra = run_path(str(ROOT / "ch39-three-family-cartan-native-metric-discriminant.py"))
    flux = run_path(str(ROOT / "ch39-native-three-flavor-flux-orbits-kinetic-gap.py"))
    wilson = run_path(str(ROOT / f"{WILSON}.py"))
    hardy_z = run_path(str(ROOT / "ch39-four-high-magnetic-targets.py"))["hardy_z"]
    grams, degrees, weights = native_geometry(clock, flux, algebra, wilson)
    traces = gauge_traces()
    weyl = {f: tuple(F(2, 3) * t for t in trace) for f, trace in traces.items()}
    dirac = {f: tuple(2 * b for b in vector) for f, vector in weyl.items()}
    assert add_vectors(weyl.values(), 3) == (F(4, 3),) * 3

    ctx.threads = 1
    with ctx.workprec(192):
        frequencies, _ = clock["frequency_certificate"]()
        data = [height_spectrum(clock, hardy_z, frequencies, grams, algebra["inverse"],
                                dirac, index, cut, signs)
                for index, (cut, signs) in clock["HEIGHT_CUTS"].items()]
        (first, a, delta_a), (second, b, delta_b) = data
        assert [event[:3] for event in a] == [event[:3] for event in b]
        assert len(a) == 11
        ticks = clock["interval_ticks"]
        bound = 4 * arb.pi() * arb(3).sqrt()
        a_edges = [arb(0), *(event[3] for event in a), bound]
        b_edges = [arb(0), *(event[3] for event in b), bound]
        common_intervals = [
            (max(ticks(a_l)[1], ticks(b_l)[1]), min(ticks(a_r)[0], ticks(b_r)[0]))
            for a_l, b_l, a_r, b_r in zip(a_edges, b_edges, a_edges[1:], b_edges[1:])
        ]
        assert all(lo < hi for lo, hi in common_intervals)
        for sample in (first, second):
            cut_10, cut_20 = (sample["cuts"][cut] for cut in CUTS)
            assert tuple(cut_10["counts"].values()) == (2, 2, 2, 3, 2)
            assert tuple(cut_20["counts"].values()) == (4, 4, 4, 4, 4)
            assert cut_10["Pb"] == (F(4, 15), F(-2, 3))
            assert cut_20["Pb"] == (0, 0)
        earlier_heights = []
        for event_a, event_b in zip(a, b, strict=True):
            value_a, value_b = event_a[3], event_b[3]
            assert value_a < value_b or value_b < value_a
            earlier_heights.append(first["index"] if value_a < value_b else second["index"])
        assert earlier_heights[:2] == [first["index"], second["index"]]
        # B−A has −J_4 after the first A event and +J_1 after the first B event of k=1.
        # Between each corresponding pair all previous jumps have already canceled.
        differences = {}
        for cut in CUTS:
            delta = tuple(d_b - d_a for d_a, d_b in zip(delta_a[cut], delta_b[cut], strict=True))
            assert all(not value.contains(0) for value in delta)
            differences[cut] = list(map(ticks, delta))
        print(json.dumps({
            "clock_commit": CLOCK_COMMIT, "stress_commit": STRESS_COMMIT, "gauge_commit": GAUGE_COMMIT,
            "source_sha256": SOURCES, "tick_denominator": clock["SCALE"],
            "D2_upper_bound_ticks": ticks(bound), "null_grams": grams,
            "transverse_degrees": degrees, "landau_dirac_multiplicity_per_m": (1, 1),
            "wilson_weights": weights, "charges_and_flavor_signs": FIELDS,
            "dynkin_T": traces, "b_weyl": weyl, "b_dirac": dirac,
            "common_open_intervals_ticks": common_intervals,
            "earlier_height_per_event": earlier_heights,
            "rank_of_4194321_minus_99596_staircase": 2,
            "delta_at_4194321_minus_99596_ticks": differences,
            "heights": [first, second],
        }, indent=2, default=str))


if __name__ == "__main__":
    main()
