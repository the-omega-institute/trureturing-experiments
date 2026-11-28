"""Certify slopes of the finite-cutoff partition ratio from physical tail bounds."""

from flint import arb, ctx


def main():
    ctx.prec = 192
    upper = 5*arb(6144).sqrt()/4
    rows = [
        ("360.52", "0.001", "133.867", "1.61e-5622"),
        ("361", "0.048", "133.867", "1.61e-5622"),
        ("400", "3.54", "133.867", "1.61e-5622"),
        ("1000", "25.03", "137.59358", "4.22e-6334"),
        ("5000", "38.52", "144.02", "1e-16314"),
    ]
    for start, lower_slope, depth, tail_mass in rows:
        s, eta, b, p = map(arb, (start, lower_slope, depth, tail_mass))
        r = 1-1/(s*b)
        gap = r*b-upper-eta
        assert r > 0 and r < 1 and gap > 0
        log_ratio = p.log() + (1-r**3840).log() + gap.log() + s*gap + 1 + s.log()
        assert log_ratio > 0
        print(f"s >= {start}, slope > {lower_slope}, log comparison: {log_ratio}")


if __name__ == "__main__":
    main()
