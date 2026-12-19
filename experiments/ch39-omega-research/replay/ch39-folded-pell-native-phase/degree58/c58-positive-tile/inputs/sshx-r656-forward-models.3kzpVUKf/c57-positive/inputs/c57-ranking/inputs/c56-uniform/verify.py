"""Rebuild and verify the degree-56 all-word certificate using rational arithmetic."""
from fractions import Fraction as Q
from hashlib import sha256
import json
import runpy

from native_gates import audit_native
from ranking import CUTOFF, DEPTH, HERE, RADIUS, pruning

BOX = Q(1, 2**19)
EPS = Q(1, 2**12)
GATE_TEST = Q(1, 2**29)


def analytic_constants():
    # Majorants for the large complex row box.
    h, z = Q(1, 10000), Q(1, 4)
    axis, dp, dt, delta = Q(13, 10), Q(51, 100), Q(7, 10), Q(34, 10)
    assert ((1+3*h)*(1+z)/axis)**2 < 1-z*z
    assert (1+2*h)/2 < dp and (axis+h)/2 < dt < axis
    assert (2+h)*axis**2 < delta
    radius_error = 6*h + 9*h*h + h*delta
    assert radius_error < Q(1, 1000)
    assert 2-3*h-radius_error > Q(199, 100)
    p_error = h*(1+dp)
    trace_error = (2*p_error+2*p_error**2+radius_error+(h*(1+dt))**2/2)/2
    assert trace_error < Q(1, 1000)
    phase_denominator = Q(19, 10)
    assert (2*(1-3*h)/(phase_denominator+2*h*axis))**2 > 1+z*z
    b = 1+(dp+delta/Q(199, 100))/2
    q, t = 1+dp, 1+dt
    assert max(b*b, q*q/2+t*t/4, q*t)/(1-trace_error) < 5
    assert 2*(1+z)*axis/phase_denominator < 2
    assert RADIUS < h and 5*RADIUS < Q(1, 2)
    drift = 2*DEPTH*RADIUS
    assert Q(3, 32)+drift < Q(1, 8) and drift < Q(1, 32)
    assert Q(15, 16)**2 < 1-Q(1, 16)**2
    assert 1+Q(16, 15)+16*RADIUS**2 < 3
    z = Q(1, 32)
    assert z*z > Q(1, 64)**2*(1+z*z)**3
    assert (1-2*z*z)**2 > Q(3, 4)**2*(1+z*z)**5
    assert 512*RADIUS**2 < Q(1, 64) and 32768*RADIUS**2 < Q(1, 4)
    assert 47*RADIUS < 1 and 30+480*RADIUS/(1-47*RADIUS) < 31
    assert Q(15, 16)*16 == 3*5

    assert 0 < CUTOFF < GATE_TEST < BOX < RADIUS/2
    assert 31*RADIUS < Q(1, 2)
    return dict(radius=RADIUS, row_matching_drift=drift, row_derivative_caps=(30,40,12,16),
                matched_critical_value_cap=3, tail_coefficient=6*RADIUS**-57)


def physical_constants(polynomial):
    assert (1-BOX)*(1-2*BOX**2) > Q(189, 200)
    assert ((1+2*BOX)/Q(189, 200))**2 < 2
    assert 1-BOX-2*BOX**2 > BOX+2*BOX**2
    assert Q(1, 2) < Q(5, 7)**2
    assert Q(5, 7)+2*BOX**2 < Q(4, 5)
    short_ratio = Q(3, 4)/(1-(DEPTH-1)*BOX)
    assert short_ratio < Q(6, 7)
    assert 13**2 < 170*Q(999, 1000)**2
    assert BOX < Q(1, 2) and EPS <= 1
    assert EPS/2+DEPTH*BOX < EPS and 3*BOX < EPS < Q(1, 32)
    assert 2*DEPTH*BOX < Q(1, 2) and 2+2*DEPTH*BOX < 3 and 3*BOX < 1
    floor = EPS**2/64
    norm = sum(abs(c)*GATE_TEST**i for i, c in enumerate(polynomial))
    assert norm < floor < min(Q(1, 1000), Q(1, 5))

    interval = runpy.run_path(str(HERE / "inputs/interval.py"))
    dual, box = interval["Dual"], interval["Interval"]
    eta = dual.make(box(0, BOX))
    coordinates = [dual.make(box(-EPS, EPS), axis) for axis in range(4)]
    rounded_bounds = []
    for row in range(3):
        phi, psi = interval["scaled_row"](row, eta, *coordinates)
        mass = [tuple(grad.magnitude() for grad in entry.gradients) for entry in phi]
        phase = tuple(grad.magnitude() for grad in psi.gradients)
        bounds = (max(sum(entry[:3]) for entry in mass), max(entry[3] for entry in mass),
                  sum(phase[:3]), phase[3])
        assert all(seen < cap for seen, cap in zip(bounds, (2,1,1,2), strict=True))
        rounded_bounds.append(tuple(Q(-((-v.numerator*1000)//v.denominator), 1000) for v in bounds))
    return dict(real_box_eta_max=BOX, real_coordinate_radius=EPS,
                short_word_ratio_bound=short_ratio, short_word_floor=Q(1,1000),
                incompatible_floor=Q(1,5), distant_phase_floor=floor, norm_test_eta=GATE_TEST,
                polynomial_norm_at_test_eta=norm, row_derivative_caps=(2,1,1,2),
                measured_caps_rounded_up=rounded_bounds, transfer_coefficient=9*3**DEPTH)


def compare_candidate(rank, native, analytic, physical):
    candidate = json.loads((HERE / "inputs/candidate/exact-c56.json").read_bytes())
    old = candidate["frontier"]
    assert tuple(map(Q, old["P56_low_to_high"])) == rank["P56_low_to_high"]
    assert tuple(map(Q, old["Y28_low_to_high"])) == rank["Y28_low_to_high"]
    assert old["winner"] == rank["strict_reference"]
    parent = rank["parent_comparison"]
    assert (old["parent"], old["alternate_parent"], Q(old["parent_gap"])) == (
        parent["s"], parent["t"], parent["gap"])
    assert [entry["rows"] for entry in old["rows"]] == rank["depth55_order_ending1"]
    for row in old["rows"]:
        jet = rank["depth55_jets_degree57"][row["rows"]]
        assert tuple(map(Q, (row["C56"], row["C57"]))) == jet[56:58]
        assert Q(row["gap"]) == jet[56]-rank["P56_low_to_high"][56]
    pairs = [(row["lower"], row["upper"], row["degree"], row["gap"])
             for row in rank["depth55_pairwise"] if row["degree"] == 57]
    assert pairs == [(row["lower"], row["higher"], row["degree"], Q(row["gap"]))
                     for row in old["degree57_splits"]]
    old_bounds = candidate["all_word"]
    assert Q(old_bounds["eta_max"]) == CUTOFF and old_bounds["remainder_degree"] == 57
    assert old_bounds["K56"] == analytic["tail_coefficient"]+physical["transfer_coefficient"]
    for key in ("states", "addressed_transitions", "signed_incompatible_checks"):
        assert old_bounds["native"][key] == native[key]
    assert tuple(tuple(map(Q, caps)) for caps in old_bounds["physical_caps"]) == tuple(
        physical["measured_caps_rounded_up"])
    for depth, row in rank["ranks"].items():
        assert Q(old_bounds["ranking_error_over_gap"][str(depth)]) == max(
            entry["error_over_gap"] for entry in row["branches"])
    assert native["attachments"][0]["suffix"] == "0"+parent["t"]
    assert candidate["physical"]["new_attachment_addresses"] == native["attachments"][1]["addresses"]
    return "agrees on every compared coefficient, rank margin, and physical bound"


def main():
    rank = pruning()
    analytic = analytic_constants()
    physical = physical_constants(rank["P56_low_to_high"])
    pinned = HERE / "inputs/pinned.lean"
    assert sha256(pinned.read_bytes()).hexdigest() == (
        "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7")
    native = audit_native(pinned, rank["strict_reference"])
    match = compare_candidate(rank, native, analytic, physical)
    worst = max(entry["error_over_gap"] for row in rank["ranks"].values()
                for entry in row["branches"])
    assert worst == Q(2048, 67797)
    print(json.dumps({
        "ranking": rank,
        "analytic": analytic,
        "physical": physical,
        "native": native,
        "all_word": dict(eta_min=0, eta_max=CUTOFF, eta_max_formula="1/(2^30*54^2*124^54)",
                         degree=56, remainder_degree=57, K=9*3**55+6*2**912,
                         K_formula="9*3^55+6*2^912", maximum_pruning_error_over_gap=worst),
        "candidate_comparison": match,
        "input_sha256": {str(path.relative_to(HERE)): sha256(path.read_bytes()).hexdigest()
                         for path in sorted((HERE / "inputs").rglob("*")) if path.is_file()},
    }, default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
