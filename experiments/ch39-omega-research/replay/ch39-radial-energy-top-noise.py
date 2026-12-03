"""Bound the minimax top-readout noise at the first zero-energy ambiguity."""
from pathlib import Path
from runpy import run_path
import json

from flint import arb, ctx


previous = run_path(str(Path(__file__).with_name("ch39-three-radius-energy-reconstruction.py")))
load, interval, ends = (previous[name] for name in ("load", "interval", "ends"))


def certificate():
    ctx.prec = 192
    three = load("ch39-three-radius-energy-reconstruction.json")
    signed = load("ch39-signed-prime-two-top-window.json")
    gauge = load("ch39-gauge-parameter-response.json")
    top = load("ch39-prime-two-top-uniqueness.json")
    stiffness = interval(signed["radial_second"])
    slope = interval([gauge["matched_top_per_log_scale_lower"],
                      gauge["matched_top_per_log_scale_upper"]])
    baseline = interval([top["reference_top_lower"], top["reference_top_upper"]])
    roots = [interval(three["plus_scale"]), interval(three["minus_scale_old"])]
    width = arb("2e-10")
    box = arb("-1e-5").union(arb("1e-5"))
    top_offset = (-width).union(width)
    nodes = [arb(0)]  # t-1 in the reference and two displaced measurements
    for x in roots:
        candidate = x + top_offset/slope
        assert box.contains(candidate)
        readings = baseline + slope*x + top_offset
        assert arb(".86198") < readings < arb(".86213")
        nodes.append((4*candidate).expm1())
    assert nodes[2] < 0 < nodes[1]
    weights = previous["local_energy_weights"](nodes)
    assert weights[1] > 0 and weights[2] > 0

    # D is the change in normalized force polynomial. D(1) vanishes exactly.
    u = (4*box).expm1()
    t = 1+u
    stiffness_cost = arb(0)
    for i, j in [(1, 2), (2, 1)]:
        denominator = nodes[i]*(nodes[i]-nodes[j])
        basis = u*(u-nodes[j])/denominator
        derivative = (2*u-nodes[j])/denominator
        residual_bound = abs(stiffness*width/(slope*(1+nodes[i]))).upper()
        stiffness_cost += residual_bound*abs(4*t*basis + 4*t**2*derivative).upper()
    new_stiffness = stiffness + (-stiffness_cost).union(stiffness_cost)
    assert new_stiffness > 0
    # The mean-value identity uses the old action at the new nodes, so only
    # old stiffness enters the energy-change bound along the diagonal.
    sensitivity = sum(weights[i]*stiffness/((1+nodes[i])*slope) for i in (1, 2))
    energy = arb("5e-16")
    true_gap = energy / sensitivity
    assert 0 < true_gap < width
    return dict(ordinal=three["ordinal"], phase_offsets_nanoturns=[0,200,-1000],
                reference_stationary_for_all_models=True, reference_energy="5e-16",
                local_powers=[4,8,12], maximum_true_top_displacement=str(width),
                candidate_stiffness=ends(new_stiffness),
                diagonal_energy_change_per_top=ends(sensitivity),
                minimum_true_top_sup_distance_to_nonpositive=ends(true_gap),
                critical_per_read_absolute_error=ends(true_gap/2))


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
