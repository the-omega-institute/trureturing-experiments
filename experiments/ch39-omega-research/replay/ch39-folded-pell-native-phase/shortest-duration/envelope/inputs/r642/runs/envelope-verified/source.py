"""Certify a native-word loss envelope and an exact dyadic duration window."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha1, sha256
from itertools import product
import json
from math import ceil
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs"
R641 = INPUTS / "r641"
R640 = R641 / "inputs/r640"
R639 = R640 / "originals/r639/pell-shortest-audit"
JET_INPUTS = R639 / "inputs/r638/pell-native-shortest/inputs"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
BLOB = "1036b38aa9d0e29b89bdd8809f5344f7e53e9617"
CAP = Q(1, 2**30)
EPSILON, RADIUS = Q(1, 2**12), Q(1, 2**16)
DEPTH = 5
SIZE = 17
BUDGET_MIN, BUDGET_MAX = Q(1, 2**56), Q(1, 2**11)
K = 2**12


def read(path):
    return json.loads(path.read_bytes())


def evaluate(coefficients, eta):
    result = Q(0)
    for coefficient in reversed(coefficients):
        result = coefficient + eta * result
    return result


def absolute_bound(coefficients, start=0, radius=CAP):
    return sum(abs(value)*radius**(degree-start)
               for degree, value in enumerate(coefficients) if degree >= start)


def check_native(native):
    model = (R639 / "inputs/pinned-model.lean").read_bytes()
    assert sha1(f"blob {len(model)}\0".encode() + model).hexdigest() == BLOB
    graph = native["Native"](model.decode())
    # Columns are the two plus axes and the two minus axes, scaled by sqrt(2).
    h = (1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, 1, 0)
    congruence = native["congruence"]
    assert congruence(h, graph.reader) == native["chart"](0, 0, 4, 4, 0)
    compatible = Counter()
    chart_sign = 0
    for state, row in graph.labels.items():
        pulled = congruence(state, graph.reader)
        for sign in (1, -1):
            if pulled == tuple(4*sign*value for value in graph.reader):
                compatible[row, sign] += 1
                continue
            block = congruence(h, pulled)
            # Divide by 8 for the normalized basis and the undoubled product.
            a, b, c = (sign*block[i]/8 for i in (0, 1, 5))
            assert block[1] == block[4]
            if 2-a >= 0 and 2-c >= 0 and (2-a)*(2-c) >= b*b:
                continue
            # At least one of the two coordinate weights is negative.
            assert a == -c and abs(a) == abs(b) == 2 and a+b <= 0
            chart_sign += 1
    assert compatible == {(row, sign): 4 for row in "01" for sign in (1, -1)}
    assert chart_sign == 48
    assert Q(1, 2) < Q(3, 4)**2
    assert Q(3, 4)+2*CAP**2 < Q(4, 5)
    return len(graph.labels), {
        "compatible_by_side_and_sign": {f"{row}:{sign}": count
                                        for (row, sign), count in sorted(compatible.items())},
        "incompatible_plus_blocks_with_negative_coordinate_weight": chart_sign,
        "incompatible_plus_blocks_bounded_by_2I": 2*len(graph.labels)-16-chart_sign,
    }


def axis_sum_trajectory(native, suffix, inlet):
    """Evaluate the row formulas with (U+V)/2 fixed to one."""
    const, dual = native["const"], native["Dual"]
    size = len(inlet.value)
    one, eta = const([1], size, True), const([0, 1], size, True)
    q = t = const([], size, True)
    u, v = one-inlet, one+inlet
    # Lift the pure inlet to this gauge using sqrt(1+inlet^2).
    power = p = one
    for order in range(1, size//2+1):
        power = (power*inlet*inlet).scale(3-2*order, 2*order)
        p = p+power
    for row in suffix:
        if row == "2":
            v, t = v-eta*v, t-eta*t
        else:
            sign = 1 if row == "0" else -1
            exchange = (eta*(p-q)).scale(1, 2)
            shift = (eta*(v-t.scale(sign))).scale(1, 2)
            p, q, u, v, t = p-exchange, q+exchange, u-eta*u, v-shift, t+shift.scale(sign)
        normalizer = p*(u+v)
        p, q, u, v, t = (
            (p*p+(u*u+v*v).scale(1, 2))/normalizer,
            (q*q+(t*t).scale(1, 2))/normalizer,
            u.scale(2)/(u+v),
            v.scale(2)/(u+v),
            (q*t).scale(2)/normalizer,
        )
    return (v-u).scale(1, 2), one-one/(p+q)


def certify_envelope(native, archived):
    assert archived["model_commit"] == PIN
    p39 = tuple(map(Q, archived["P39_low_to_high"]))
    center = tuple(map(Q, archived["phase"]["Y20_low_to_high"]))
    assert len(p39) == 40 and p39[:2] == (0, 0) and p39[-1] > 0
    assert len(center) == 21 and center[:3] == (0, 0, 0)
    assert absolute_bound(center, radius=RADIUS) < EPSILON/2
    assert CAP <= min(RADIUS/2, Q(1, 2**29))
    assert 3*CAP < EPSILON and EPSILON/2+DEPTH*CAP < EPSILON
    assert 2*DEPTH*CAP <= Q(1, 2) and 2*CAP+2*DEPTH*CAP**2 <= 3*CAP < 1
    assert 12*128**2*(CAP/RADIUS)**2 + 33792*EPSILON**2 < Q(1, 8)

    # Cauchy bounds the matched loss by 3 and its y derivative by 384
    # on the eta circle after composing with the common terminal phase.
    cauchy = 2*(3+8*384**2)*RADIUS**(-SIZE)*CAP**(SIZE-7)
    p_tail = sum(abs(coefficient)*CAP**(degree-7)
                 for degree, coefficient in enumerate(p39) if degree >= SIZE)
    fixed_error = 9*3**DEPTH+cauchy+p_tail
    assert fixed_error < K

    const, dual = native["const"], native["Dual"]
    target = native["tanh_half"](center[:SIZE], SIZE)
    one = const([1], SIZE)
    records = []
    # Reflection exchanges side labels and flips the minus imbalance.
    for prefix in product("012", repeat=DEPTH-1):
        suffix = "".join(prefix)+"1"
        inlet, loss = native["match"](suffix, target)
        dual_inlet = dual(inlet, one)
        end, dual_loss = native["trajectory"](suffix, dual_inlet)
        other_end, other_loss = axis_sum_trajectory(native, suffix, dual_inlet)
        assert end.value.values() == target.values()
        assert dual_loss.value.values() == loss.values()
        for a, b in ((end, other_end), (dual_loss, other_loss)):
            assert a.value.values() == b.value.values()
            assert a.derivative.values() == b.derivative.values()
        slope = (dual_loss.derivative/end.derivative*(one-target*target)).scale(1, 2)
        adjusted = (loss-(slope*slope).scale(8)).values()
        difference = tuple(a-b for a, b in zip(adjusted, p39[:SIZE], strict=True))
        first_nonzero = next((i for i, c in enumerate(difference) if c), SIZE)
        negative = tuple(min(Q(0), coefficient) for coefficient in difference)
        if first_nonzero < 7:
            leading = difference[first_nonzero]
            assert leading > 0, (suffix, first_nonzero, leading)
            assert absolute_bound(negative, start=first_nonzero+1)*CAP < leading
            error = Q(0)
        else:
            error = absolute_bound(negative, start=7)
        assert fixed_error+error < K, (suffix, fixed_error+error)
        records.append({
            "suffix_ending_in_1": suffix,
            "first_nonzero_degree": first_nonzero,
            "first_nonzero_coefficient": str(difference[first_nonzero]),
            "polynomial_deficit_over_eta_to_7_upper_billionths": ceil(error*10**9),
        })
    assert len(records) == 81

    # Outside the matched box, the clipped quadratic is at most epsilon^2/128.
    assert absolute_bound(p39) < EPSILON**2/128
    assert EPSILON**2/64 < Q(1, 1000) < Q(1, 5)
    assert Q(3, 4)/(1-(DEPTH-1)*CAP) <= Q(6, 7)
    assert Q(13)**2 < 170*Q(999, 1000)**2
    assert K*CAP**3 <= BUDGET_MIN
    return {
        "suffix_depth": DEPTH,
        "suffixes_certified_by_reflection": 2*len(records),
        "retained_series_degree": SIZE-1,
        "matching_normalizations": ["plus half-trace", "axis sum"],
        "combined_analytic_tail_bound_in_units_of_eta_to_7": str(cauchy),
        "transfer_bound_in_units_of_eta_to_7": 9*3**DEPTH,
        "p39_tail_bound_over_eta_to_7_upper_billionths": ceil(p_tail*10**9),
        "K": K,
        "sample_counts_by_first_nonzero_degree": dict(sorted(Counter(
            entry["first_nonzero_degree"] for entry in records
        ).items())),
        "suffix_certificates": records,
    }, p39, center


def certify_duration(p39, center):
    eta = CAP
    guard = run_path(str(R641 / "guard.py"))
    attachments = guard["native_witness_data"](R639)
    bands, jets, suffix, near, far, radius, _ = guard["certify_duration"](R639, attachments)
    assert tuple(map(Q, jets["P39_low_to_high"])) == p39
    assert tuple(map(Q, jets["phase"]["Y20_low_to_high"])) == center
    p38 = read(JET_INPUTS / "C38-jets/stdout")
    assert p38["model_commit"] == PIN
    assert tuple(map(Q, p38["P38_low_to_high"])) == p39[:-1]
    comparison = guard["certify_loss"](jets, suffix, near, far)
    assert radius == eta**2/5
    matched = jets["jets_at_Y20"][suffix]
    assert tuple(map(Q, matched["loss"][:40])) == p39
    assert len(matched["slope"]) == 21 and not any(map(Q, matched["slope"]))

    critical_phase = evaluate(center, eta)
    # The envelope implies |y-Y20| < eta^2/7 for every accepted word.
    assert 32*(BUDGET_MAX+K*eta**3) < Q(1, 49)
    assert eta**2/7 < EPSILON/2
    assert abs(critical_phase)+eta**2/7 < radius

    # Apply the depth-38 matched comparison to the archived near witness.
    phase_error = max(abs(endpoint-critical_phase) for endpoint in near)
    assert max(abs(critical_phase), *map(abs, near)) < EPSILON
    transfer = 9*3**38*eta**40
    centered_error = 6*(eta/RADIUS)**40
    slope_cost = 768*(eta/RADIUS)**21*phase_error
    near_excess = Q(3, 16)*phase_error**2+slope_cost+transfer+centered_error
    assert near_excess+p39[-1]*eta**39 < BUDGET_MIN*eta**4
    assert K*eta**7 < BUDGET_MIN*eta**4

    # The archived phase cap uses inclusive endpoints and applies at all signs.
    last = bands[-1]
    assert last["minimum_length"] == 6_940_592_359
    assert last["unique_center_count_at_minimum"] == 2_107_599_938
    assert last["lag"] == 4_509_604_111
    assert Q(last["radius_over_eta_squared"][0]) <= radius/eta**2
    assert radius/eta**2 <= Q(last["radius_over_eta_squared"][1])
    assert 2**994*eta**39 == 2**1024*eta**40 == BUDGET_MIN*eta**4
    assert 2**1039*eta**39 == 2**1069*eta**40 == BUDGET_MAX*eta**4
    return {
        "eta": str(eta),
        "minimum_native_length": last["minimum_length"],
        "center_count_at_minimum": last["unique_center_count_at_minimum"],
        "k_at_minimum": 617_792_545,
        "near_witness_lag": last["lag"],
        "near_witness_suffix": suffix,
        "near_witness_loss_excess_over_P38_and_P39_in_units_of_eta_to_4_times_2_to_minus_60":
            ceil((near_excess+p39[-1]*eta**39)*2**60/eta**4),
        "near_phase_units_eta_squared_over_10_to_9": last["phase_over_eta_squared_in_billionths"],
        "phase_center_units_eta_squared_over_10_to_9": guard["scaled_interval"](
            critical_phase, critical_phase
        ),
        "loss_window_budget_over_eta_to_4": [str(BUDGET_MIN), str(BUDGET_MAX)],
        "C38_closed_M_range": ["2^994", "2^1039"],
        "C39_closed_M_range": ["2^1024", "2^1069"],
        "all_word_count_exclusions": last["exclusion_bounds_over_eta_squared_in_billionths"],
        "R641_alternate": comparison,
    }


def main():
    sources = read(INPUTS / "origins.json")
    for name, record in sources.items():
        assert sha256((INPUTS / name).read_bytes()).hexdigest() == record["sha256"], name
    for record in (R641 / "runs/guard", JET_INPUTS / "C38-jets", JET_INPUTS / "C39-jets"):
        assert (record / "exit").read_bytes().strip() == b"0"
        assert not (record / "stderr").read_bytes()
    native = run_path(str(JET_INPUTS / "r623_audit.py"))
    gate_products, reader_counts = check_native(native)
    envelope, p39, center = certify_envelope(native, read(JET_INPUTS / "C39-jets/stdout"))
    result = certify_duration(p39, center)
    print(json.dumps({
        "original_files_hash_verified": len(sources),
        "model_commit": PIN,
        "native_cumulative_products": gate_products,
        "signed_reader_counts": reader_counts,
        "all_word_envelope": envelope,
        "exact_dyadic_duration": result,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
