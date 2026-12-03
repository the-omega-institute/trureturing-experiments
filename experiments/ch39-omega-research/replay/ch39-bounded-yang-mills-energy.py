"""Restore the printed positive middle-term budget in the finite phase energy test."""
from pathlib import Path
from runpy import run_path
import json
from flint import arb, ctx

previous = run_path(str(Path(__file__).with_name("ch39-three-radius-energy-reconstruction.py")))
load, interval, ends = (previous[name] for name in ("load", "interval", "ends"))


def certificate():
    ctx.prec = 192
    finite = load("ch39-finite-phase-vacuum-energy.json")
    point = load("ch39-outer-four-form-stable-crossing.json")
    signed = load("ch39-signed-prime-two-top-window.json")
    gauge = load("ch39-gauge-parameter-response.json")
    er = arb(finite["energy_reference"])
    bmax = arb(point["bare_positive_eight_term_max"])
    old = interval(finite["scale_old"])
    stiffness = interval(signed["radial_second"])
    slope = interval([gauge["matched_top_per_log_scale_lower"],gauge["matched_top_per_log_scale_upper"]])
    u0 = (4*old).expm1()
    coefficient = (4+6*u0)/(12+6*u0)
    exact_lower = er-coefficient*bmax
    necessary_b = er/coefficient

    def terms(u):
        quadratic_part = 6*u*(2+3*u)
        return 12*(1+2*u)+quadratic_part, 4*(1+2*u)+quadratic_part

    box = arb("-1e-5").union(arb("1e-5"))
    u = (4*box).expm1()
    ke,kb = terms(u)
    assert ke>0 and kb>0
    k_edge = stiffness+4*(1+u)*(ke*er-kb*bmax)
    assert k_edge>0 and exact_lower>0 and necessary_b>bmax
    assert (12+6*u)*er-(4+6*u)*bmax>0
    # The limiting E=0, b=bmax root is left of the old root. The force
    # excess there divided by its own stiffness gives the root separation.
    force = (1+u0)*u0*((12+6*u0)*er-(4+6*u0)*bmax)
    separation = force/k_edge
    assert old-separation>0 and force>0
    dy = slope*separation
    assert arb("1.7e-6")<dy<arb("1.9e-6")
    return dict(ordinal=point["ordinal"], offset_nanoturns=finite["offset_nanoturns"],
                reference_energy=finite["energy_reference"], eighth_term_budget=point["bare_positive_eight_term_max"],
                energy_loss_per_b_at_equal_top=ends(coefficient),
                min_energy_at_equal_top=ends(exact_lower), middle_term_for_zero_at_equal_top=ends(necessary_b),
                limiting_radial_stiffness=ends(k_edge), nearest_zero_scale_shift=ends(separation),
                minimum_top_gap_to_all_nonpositive=ends(dy), critical_per_read_absolute_error=ends(dy/2))


if __name__ == "__main__":
    print(json.dumps(certificate(),indent=2))
