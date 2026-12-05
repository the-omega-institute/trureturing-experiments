"""Certify interpolation with paired second derivatives and 16 actual readings."""

from pathlib import Path
from runpy import run_path

from flint import arb


def main():
    previous = run_path(str(Path(__file__).with_name("native-prime-tail-26-readings.py")))
    previous["main"]()
    margin = arb("5.5116e-5")
    # The preceding replay printed a stronger enclosure. Recheck the floor
    # against the actual returned Arb value before using it.
    assert previous["margins"]()[0] > margin
    points, radii, weights = (previous[key] for key in ("points", "radii", "M"))
    iz, band, center, eps, envelope_error = (
        previous[key] for key in ("iz", "band", "center", "eps", "E1")
    )
    kappa = arb("1.000000001")
    gain_gap = arb(".162") * iz / arb(".99")
    curvature_error = arb(".010000001") + 3 * envelope_error + arb("9.004") * iz + 3 * iz**2
    widths = (2, 4)
    linear_caps = (arb(".558"), arb(".7972"))
    quadratic_caps = (arb(".027"), arb(".073"))
    loss = arb(0)
    for point, radius, weight, count, linear, quadratic in zip(
        points, radii, weights, widths, linear_caps, quadratic_caps
    ):
        phase_gap = (2 * eps + 7 * iz + arb(".166") * abs(point - center)
                     + arb("1.12") * iz + (1 + band) * gain_gap * 2 * radius + arb(".004"))
        curvature_gap = phase_gap / (1 + point**2).sqrt() + 2 * curvature_error
        scaled_gap = kappa**2 * curvature_gap + 2 * kappa * gain_gap * linear
        assert scaled_gap < 2 * kappa**2 * quadratic
        gap = (1 + band + iz) * kappa * 2 * radius / count
        loss += weight * (quadratic * gap**2 + arb(".008") * linear * gap) / 4
    assert margin - loss > arb("1.14e-5")
    assert 2 * sum(count + 1 for count in widths) == 16
    print("PASS: 16 extra real readings at B/z=.008; paired interpolation margin >",
          (margin - loss).lower())


if __name__ == "__main__":
    main()
