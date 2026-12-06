"""Outward constants for a full base-channel alias with a local nonbase pilot."""
from fractions import Fraction
from math import factorial
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def quadratic_window(raw_error, inverse_cutoff, chord):
    # Exact decimals in the Laguerre basis for the rate-two weight.
    coefficient = (acb(".92222904", ".05638896"), acb("-.14941845", ".02995700"),
                   acb("-.01276945", "-.03146792"))
    monomial = (sum(coefficient), -2*coefficient[1]-4*coefficient[2], 2*coefficient[2])
    mass1 = raw_error(0, 1, inverse_cutoff)
    mass2 = raw_error(0, 2, inverse_cutoff)
    moments = [
        (raw_error(k, 2, inverse_cutoff) + mass2*arb(factorial(k))/2**k)/(arb(".5")-mass2)
        for k in range(5)
    ]
    squared_norm = sum(abs(c)**2 for c in coefficient)
    norm_error = sum(abs(a)*abs(b)*moments[j+k]
                     for j, a in enumerate(monomial) for k, b in enumerate(monomial))
    transform_error = 2*mass1/(1-mass1) + sum(abs(a)*m for a,m in zip(monomial, moments))
    coefficient_margin = arb(".02")-chord*(squared_norm+norm_error).sqrt()

    def cover(left, right, depth=0):
        t = arb(str(left)).union(arb(str(right)))
        den = acb(2, -t)
        w = acb(0, -t)/den
        residual = abs(1/acb(1, -t)-2*(coefficient[0]+w*(coefficient[1]+w*coefficient[2]))/den)
        if residual < arb(".0935"):
            return 1
        assert depth < 20, (left, right, residual)
        center = (left+right)/2
        return cover(left, center, depth+1)+cover(center, right, depth+1)

    intervals = cover(Fraction(".00999"), Fraction(".45"))
    report_margin = arb(".002")-chord*(arb(".0935")+transform_error)-arb("6.4")*inverse_cutoff
    assert coefficient_margin > arb("6e-7")
    assert report_margin > arb("4e-6")
    return {"window": [".00999", ".45"], "intervals": intervals,
            "norm_margin": str(coefficient_margin), "report_margin": str(report_margin)}



def main():
    ctx.prec = 160
    prior = Path(__file__).with_name("native-prime-tail-degree-six-alias.py")
    raw_error = run_path(str(prior))["raw_error"]
    inverse_cutoff = arb("1e-8")
    quiet_band = arb(".007901137")
    test_band = arb(".008")
    phase_quiet = arb.pi() * quiet_band / (1 + quiet_band / 2)
    phase_top = 2 * arb.pi() * test_band - (1 + test_band) * phase_quiet
    assert phase_top > phase_quiet > 0
    residual_phase = phase_top - arb(".004") + arb(".004") * inverse_cutoff
    assert 0 < residual_phase < arb.pi()
    chord = 2 * (residual_phase / 2).sin()
    assert chord < arb(".021342804")

    polynomial = arb(".935")
    radius = arb(".15")
    frozen_residual = (4 * (1 - polynomial)**2
                       + (radius * (2 * polynomial - 1))**2).sqrt() / 2
    e1 = raw_error(0, 1, inverse_cutoff)
    e2 = raw_error(0, 2, inverse_cutoff)
    assert frozen_residual < arb(".092100828")
    assert e1 < arb("3.13888e-7") and e2 < arb("2.03815e-7")
    transform_error = 2 * e1 / (1 - e1) + polynomial * 2 * e2 / (arb(".5") - e2)
    first_moment = (1 + raw_error(1, 1, inverse_cutoff)) / (1 - e1)
    assert (2 * arb.pi() + arb(".004")) * first_moment < arb("6.4")
    norm_margin = arb(".02") - chord * polynomial
    report_margin = arb(".002") - chord * (frozen_residual + transform_error) - arb("6.4") * inverse_cutoff
    assert norm_margin > arb(".00004")
    assert report_margin > arb(".000033")
    assert (2 * arb.pi() - phase_quiet) / 2 > arb(".027")
    print(json.dumps({
        "status": "PASS",
        "phase_at_top": str(phase_top),
        "chord_cap": str(chord),
        "norm_margin": str(norm_margin),
        "report_margin": str(report_margin),
        "quadratic_extension": quadratic_window(raw_error, inverse_cutoff, chord),
    }, indent=2))


if __name__ == "__main__":
    main()
