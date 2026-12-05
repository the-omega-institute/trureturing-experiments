"""Outward-Arb certificate for 14 endpoint-grid readings.

The 26-reading companion supplies the phase and ideal-separation bounds.
This replay adds the common phase tube and short timing-segment estimates.
"""
from pathlib import Path
from runpy import run_path
from fractions import Fraction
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
    counts = (2, 3)
    rows = []
    loss = A(0)
    for p, r, u, m, Q, L, n in zip(points, radii, U, M, quadratic, timing, counts):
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
        contribution = m*(Q*gap**2 + A(".008")*L*gap)/4
        loss += contribution
        rows.append({"target": str(p), "beta": str(beta), "alpha": str(alpha),
                     "cosine_cap": str(cosine), "timing_curvature": str(sine+error),
                     "paired_half_curvature": str(paired/(2*kappa**2)),
                     "Q": str(Q), "L": str(L), "subintervals": n,
                     "loss_upper": str(contribution.upper())})
    remainder = margin-loss
    assert remainder > A("7.9e-6")
    assert 2*sum(n+1 for n in counts) == 14

    # Exact finite-alphabet packing lower bound on TOTAL scalar readings.
    z = 10**8
    nh = (Fraction("1.01")*z // Fraction(".054")) + 1
    ng = (Fraction(".02")*z // Fraction(".0906")) + 1
    packing = int(nh*ng)
    lower = 0
    while 1001**lower < packing:
        lower += 1
    assert lower == 6
    data = {"precision_bits": ctx.prec, "rows": rows,
            "aligned_margin_lower": str(margin.lower()),
            "loss_upper": str(loss.upper()), "remaining_margin_lower": str(remainder.lower()),
            "additional_endpoint_readings": 14,
            "minimax_total_readings_at_z_1e8": lower,
            "packing_size_at_z_1e8": packing,
            "report_alphabet_size": 1001}
    print(json.dumps(data, indent=2))
    print("PASS: 14 additional endpoint-grid readings; remaining margin > 7.9e-6")


if __name__ == "__main__":
    main()
