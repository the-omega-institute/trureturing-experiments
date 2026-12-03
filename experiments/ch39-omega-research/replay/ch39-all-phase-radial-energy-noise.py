"""Certify finite-probe sufficiency and a common ambiguity on a whole phase interval."""
from pathlib import Path
from runpy import run_path
import json
from flint import arb, ctx

previous = run_path(str(Path(__file__).with_name("ch39-three-radius-energy-reconstruction.py")))
load, interval, ends = (previous[name] for name in ("load", "interval", "ends"))


def certificate():
    ctx.prec = 192
    signed = load("ch39-signed-prime-two-top-window.json")
    gauge = load("ch39-gauge-parameter-response.json")
    original = load("ch39-prime-two-top-uniqueness.json")
    slope = interval([gauge["matched_top_per_log_scale_lower"], gauge["matched_top_per_log_scale_upper"]])
    y0 = interval([original["reference_top_lower"], original["reference_top_upper"]])
    k = interval(signed["radial_second"])
    speed = interval(signed["radial_response"])
    top_speed = interval(signed["top_response_per_prime_turn"])
    box = arb("-1e-5").union(arb("1e-5"))
    phase_ends = [arb("-1196e-9"), arb("224e-9")]
    roots = [x*speed for x in phase_ends]
    root_range = roots[0].union(roots[1])
    amplitude = arb("2.5e-10")
    wiggle = (-amplitude).union(amplitude)
    assert box.contains(root_range + wiggle/slope)
    increments = [phase*top_speed for phase in phase_ends]
    assert arb(".86198") < y0 + increments[0].union(increments[1]) + wiggle < arb(".86213")

    # Any rival within the amplitude box has three known distinct nodes.
    uncertain = [arb(0)] + [(4*(x + wiggle/slope)).expm1() for x in roots]
    weights = previous["local_energy_weights"](uncertain)
    assert weights[1] > 0 and weights[2] > 0
    endpoint_cost = sum(weights[i]*k/(slope*(1+uncertain[i])) for i in (1, 2))
    energy = arb("5e-16")
    enough = energy/endpoint_cost.upper()/2
    assert 2*enough < amplitude

    # At all old roots the normalized-force perturbation is bounded by its
    # two equal endpoint magnitudes if the interior vertex stays in range.
    minus, plus = [(4*x).expm1() for x in roots]
    assert minus < 0 < plus and (minus+plus)**2 < -4*minus*plus
    coeff = -energy/(arb(1)/12 + (minus+plus)/8)
    peak = abs(coeff*minus*plus).upper()
    u = (4*box).expm1()
    t = 1+u
    force = coeff*t*u*(u-minus-plus)
    derivative = 4*coeff*t*(u*(u-minus-plus)+t*(2*u-minus-plus))
    stiffness = k+derivative
    margin = arb("1e-5") - abs(root_range).upper()
    assert stiffness > 0 and margin*k.lower()>abs(force)
    true_gap = slope.upper()*(1+plus).upper()*peak/stiffness.lower()
    assert true_gap < amplitude
    return dict(ordinal=signed["ordinal"], phase_interval_nanoturns=[-1196,224],
                reference_energy="5e-16", local_powers=[4,8,12],
                endpoint_node_offsets=[ends(minus),ends(plus)],
                maximum_endpoint_energy_change_per_top=ends(endpoint_cost),
                sufficient_strict_per_read_error_lower=ends(enough)[0],
                uniform_null_coefficient=ends(coeff),
                uniform_null_radial_stiffness=ends(stiffness),
                sufficient_uniform_overlap_error_upper=ends(true_gap/2)[1],
                upper_over_lower=ends(true_gap/(2*enough))[1])


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
