"""Verify the twelve-read grid using monotonicity at the first target."""
from pathlib import Path
from runpy import run_path
import json

from flint import arb as A, ctx


def main():
    old = run_path(str(Path(__file__).with_name("native-prime-tail-26-readings.py")))
    old["main"]()  # Recheck all reused finite measure, pilot and phase bounds.
    margin, cell, _, _ = old["margins"]()
    assert margin > A(".000055116")
    iz, band, eps, E1 = (old[k] for k in ("iz", "band", "eps", "E1"))
    points, radii, U, M, center = (old[k] for k in ("points", "radii", "U", "M", "center"))
    kappa = A("1.000000001")
    gain_gap = A(".162") * iz / A(".99")
    error = A(".010000001") + 3*E1 + A("9.004")*iz + 3*iz**2
    quadratic = (A(".02436"), A(".02609"))
    timing = (A(".53265"), A(".7972"))
    counts = (1, 3)
    first_derivative_error = A(".01") + 3*E1 + (A("8.002") + A(".01")*A(2).sqrt())*iz
    rows = []
    loss = A(0)
    for index, (p, r, u, m, Q, L, n) in enumerate(zip(points, radii, U, M, quadratic, timing, counts)):
        qcap = (2*eps + 7*iz + A(".166")*abs(p-center))/2
        # beta is ONLY the segment between the two shifted ideal positions
        # of one record. alpha also covers every nominal Taylor segment.
        beta = qcap + A(".56")*iz + A(".002")
        alpha = beta + 2*(1+band)*kappa*r
        assert 0 < beta < alpha < A.pi()/2
        # Common reduced phase tube for both records and its connecting arc.
        cosine = (abs(u.real) + abs(u.imag)*alpha.sin())/m
        sine_local = (abs(u.imag) + abs(u.real)*beta.sin())/m
        sine_global = 1/(1+p**2).sqrt()
        sine = sine_local.min(sine_global)
        assert sine + error < L
        phase_gap = (2*eps + 7*iz + A(".166")*abs(p-center)
                     + A("1.12")*iz + (1+band)*gain_gap*2*r + A(".004"))
        paired = (kappa**2*(phase_gap*cosine + 2*error)
                  + 2*kappa*gain_gap*A(".7972"))
        assert paired < 2*kappa**2*Q
        gap = (1+band+iz)*kappa*2*r/n
        if index == 0:
            derivative_lower = (u.real*alpha.cos() - abs(u.imag)*alpha.sin())/m - first_derivative_error
            assert derivative_lower > A(".82")
            # A single extreme timing shift minimizes the signed trace at
            # both grid endpoints of either record.
            contribution = m*Q*gap**2/4
        else:
            contribution = m*(Q*gap**2 + A(".008")*L*gap)/4
        loss += contribution
        rows.append({"target": str(p), "beta": str(beta), "alpha": str(alpha),
                     "cosine_cap": str(cosine), "timing_curvature": str(sine+error),
                     "paired_half_curvature": str(paired/(2*kappa**2)),
                     "Q": str(Q), "L": str(L), "subintervals": n,
                     "loss_upper": str(contribution.upper())})
    remainder = margin-loss
    assert remainder > A("1.51e-5")
    additional_readings = 2*sum(n+1 for n in counts)
    assert additional_readings == 12
    data = {
        "precision_bits": ctx.prec,
        "first_target_derivative_over_carrier_lower": str(derivative_lower.lower()),
        "rows": rows,
        "aligned_margin_lower": str(margin.lower()),
        "loss_upper": str(loss.upper()),
        "remaining_margin_lower": str(remainder.lower()),
        "additional_endpoint_readings": additional_readings,
    }
    print(json.dumps(data, indent=2))
    print("PASS: 12 additional endpoint-grid readings; remaining margin > 1.51e-5")


if __name__ == "__main__":
    main()
