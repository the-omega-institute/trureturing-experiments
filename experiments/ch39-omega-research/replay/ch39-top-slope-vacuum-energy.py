"""Link the reference matching-top slope to the energy of the radial vacuum."""
from pathlib import Path
import json
from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certificate():
    ctx.prec=192
    def load(filename):
        return json.loads((HERE/filename).read_bytes())
    signed=load("ch39-signed-prime-two-top-window.json")
    thermal=load("ch39-reflected-prime-radius-response.json")
    gauge=load("ch39-gauge-parameter-response.json")
    # P=(D-4)(D-12) kills the allowed volume and flux counterterms. Evaluate
    # its reference nonlocal part via the curvature of the old reference action.
    K=arb(signed["radial_second"][0]).union(arb(signed["radial_second"][1]))
    B=K+48*arb("5e-16")
    f=arb(thermal["reference_radial_force_derivative_in_prime_turns"])
    s=arb(gauge["matched_top_per_log_scale_lower"]).union(arb(gauge["matched_top_per_log_scale_upper"]))
    threshold=-s*f/B
    assert B>0 and f<0<s and arb("82.3964")<threshold<arb("82.7512")
    ref=-s*f/K
    assert arb("104.963")<ref<arb("105.568")
    def interval(x):
        return [x.lower().str(16),x.upper().str(16)]
    # Shifts preserving the reference position, and optionally its curvature.
    exponents=(4,8,12)
    terms=(3,-3,1)
    jets=[sum(c*n**j for c,n in zip(terms,exponents)) for j in range(4)]
    assert jets==[1,0,0,384]
    return dict(ordinal=signed["ordinal"],reference_x=0,nonlocal_second_operator=interval(B),
                force_per_prime_turn=interval(f),gauge_top_per_log_scale=interval(s),
                zero_energy_top_slope_per_prime_turn=interval(threshold),
                old_positive_energy_slope=interval(ref),three_counterterm_shift_jets=jets)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
