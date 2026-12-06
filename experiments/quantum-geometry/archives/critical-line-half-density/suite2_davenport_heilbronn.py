"""Exact identities and argument-principle certificates for Davenport–Heilbronn f."""

from functools import lru_cache

import sympy as sp
from flint import acb, acb_series, arb, ctx

from common import Records, setup, sign

STRIP_SEEDS = (("0.808517", "85.699348"), ("0.650830", "114.163343"),
               ("0.574356", "166.479306"))


def kappa_value():
    return ((10 - 2 * arb(5).sqrt()).sqrt() - 2) / (arb(5).sqrt() - 1)


def identities(records, kappa):
    sqrt5 = sp.sqrt(5)
    k = (sp.sqrt(10 - 2 * sqrt5) - 2) / (sqrt5 - 1)
    a, b = sp.sqrt(10 + 2 * sqrt5) / 2, sp.sqrt(10 - 2 * sqrt5) / 2
    assert sp.simplify(a - 2 * sp.sin(2 * sp.pi / 5)) == 0
    assert sp.simplify(b - 2 * sp.sin(4 * sp.pi / 5)) == 0
    tau = -b + sp.I * a
    assert sp.simplify(tau * sp.conjugate(tau)) == 5
    epsilon = tau / (sp.I * sqrt5)
    assert sp.minpoly((1 - sp.I * k) * epsilon - (1 + sp.I * k), sp.Symbol("x")) == sp.Symbol("x")
    assert k.is_positive
    x = sp.Symbol("kappa")
    polynomial = x**4 + 2 * x**3 - 6 * x**2 - 2 * x + 1
    assert sp.minpoly(k, x) == polynomial
    chi = [1, sp.I, -sp.I, -1, 0]
    A, B = (1 - sp.I*x)/2, (1 + sp.I*x)/2
    coefficients = [sp.expand(A*c + B*sp.conjugate(c)) for c in chi]
    assert coefficients == [1, x, -x, -1, 0]
    assert coefficients[1]**2 - coefficients[3] == x**2 + 1
    assert coefficients[1]*coefficients[2] - coefficients[0] == -x**2 - 1
    for i in range(1, 6):
        for j in range(1, 6):
            assert chi[(i*j-1) % 5] == chi[i-1] * chi[j-1]
    assert ((kappa**4 + 2*kappa**3 - 6*kappa**2 - 2*kappa + 1).contains(0))
    tau_arb = sum(coef * acb(0, 2*arb.pi()*j/5).exp()
                  for j, coef in enumerate((1, acb(0, 1), acb(0, -1), -1), 1))
    assert (abs(tau_arb)**2 - 5).contains(0)
    epsilon_arb = tau_arb / acb(0, arb(5).sqrt())
    assert ((1 - acb(0, kappa)) * epsilon_arb - (1 + acb(0, kappa))).contains(0)
    records.exact("kappa.minimal_polynomial", str(polynomial))
    records.exact("kappa.positive", 1)
    records.exact("tau.abs_squared", 5)
    records.exact("root_number.coefficient_ratio", "conjugate")
    records.exact("coefficients.defect_2_2", "kappa^2 + 1")
    records.exact("coefficients.defect_2_3", "-kappa^2 - 1")
    records.ball("kappa", kappa)
    records.complex("tau", tau_arb)
    records.complex("root_number", epsilon_arb)


class DavenportHeilbronn:
    def __init__(self):
        self.kappa = kappa_value()
        self.fractions = [acb(arb(j) / 5) for j in range(1, 5)]
        self.log5 = arb(5).log()
        self.log5_over_pi = (5 / arb.pi()).log()

    def f(self, s):
        # Deflate all four Hurwitz terms, removing a pole whose coefficient
        # cancels exactly. Ordinary point evaluations can use the faster path.
        if isinstance(s, acb_series) or (s - 1).contains(0):
            argument = s if isinstance(s, acb_series) else acb_series([s], prec=1)
            z1, z2, z3, z4 = [argument.zeta(a, deflate=True) for a in self.fractions]
            value = (-argument * self.log5).exp() * (z1 + self.kappa*(z2-z3) - z4)
            return value if isinstance(s, acb_series) else value[0]
        z1, z2, z3, z4 = [s.zeta(a) for a in self.fractions]
        return (-s * self.log5).exp() * (z1 + self.kappa*(z2-z3) - z4)

    def near_one(self, s):
        # The partial sums of the periodic coefficients lie in [0, 1+kappa].
        # At a multiple of 5 they reset to zero, so partial summation gives
        # |tail| <= |s|(1+kappa) N^(-Re s)/Re s.
        end = 100
        coefficients = [0, 1, self.kappa, -self.kappa, -1]
        partial = sum(coefficients[n % 5]*(-s*arb(n).log()).exp()
                      for n in range(1, end+1) if n % 5)
        tail = (abs(s)*(1+self.kappa)*arb(end)**(-s.real)/s.real).abs_upper()
        return partial+acb(arb(0, tail), arb(0, tail))

    def contour_f(self, s):
        if s.real.mid() >= arb(1)/2:
            z, factor = s, acb(1)
        else:
            z = 1-s
            factor = ((arb(1)/2-s)*self.log5_over_pi
                      + ((2-s)/2).lgamma()-((s+1)/2).lgamma()).exp()
        if (z-1).contains(0) and not z.is_exact():
            if abs(z.real-1) < arb(1)/64 and abs(z.imag) < arb(1)/64:
                return factor*self.near_one(z)
            return acb(arb("nan"))
        return factor*self.f(z)

    def components(self, s):
        z1, z2, z3, z4 = [s.zeta(a) for a in self.fractions]
        even_difference = z1 - z4
        odd_difference = acb(0, 1) * (z2 - z3)
        factor = (-s * self.log5).exp()
        return factor * (even_difference + odd_difference), factor * (even_difference - odd_difference)

    def completion(self, s):
        return (s*self.log5_over_pi/2 + ((s+1)/2).lgamma()).exp() * self.f(s)

    def hardy(self, t):
        s = acb(arb(1)/2, t)
        angle = (s*self.log5_over_pi/2 + ((s+1)/2).lgamma()).imag
        value = acb(0, angle).exp() * self.f(s)
        assert value.imag.contains(0)
        return value.real

    def numeric_identities(self, records):
        for i, (re, im) in enumerate((("0.38", "14"), ("0.5", "85"), ("1.25", "27"),
                                      ("0.5", "114"), ("0.5", "166")), 1):
            s = acb(arb(re), arb(im))
            L, Lbar = self.components(s)
            mix = ((1-acb(0, self.kappa))*L + (1+acb(0, self.kappa))*Lbar)/2
            completed = self.completion(s)
            residuals = {
                "mixture": self.f(s) - mix,
                "reflection": completed - self.completion(1-s),
                "conjugation": completed.conjugate() - self.completion(s.conjugate()),
            }
            if re == "0.5":
                residuals["critical_imaginary_part"] = acb(0, completed.imag)
            for name, residual in residuals.items():
                assert residual.contains(0)
                records.complex(f"identity.{i}.{name}", residual)

    def refine(self, seed):
        s = acb(*(arb(part) for part in seed)).mid()
        for _ in range(9):
            series = self.f(acb_series([s, 1], prec=2))
            assert not series[1].contains(0)
            s = (s - series[0]/series[1]).mid()
        return s


def winding(f, left, right, bottom, top, expected):
    """Cover each segment image by a right half-plane relative to f(start)."""
    corners = [acb(left, bottom), acb(right, bottom), acb(right, top), acb(left, top)]
    assert all(z.real.is_exact() and z.imag.is_exact() for z in corners)

    @lru_cache(maxsize=None)
    def point(re, im):
        value = f(acb(arb(re), arb(im)))
        assert value.is_finite() and not value.contains(0)
        return value

    def at(z):
        return point(tuple(map(int, z.real.man_exp())), tuple(map(int, z.imag.man_exp())))

    total, segments = arb(0), 0
    for a, b in zip(corners, corners[1:] + corners[:1]):
        pending = [(a, b, 0)]
        while pending:
            a, b, depth = pending.pop()
            assert depth < 60, (a, b)
            hull = acb(a.real.union(b.real), a.imag.union(b.imag))
            fa = at(a)
            image = f(hull) / fa
            if image.is_finite() and image.real > 0:
                endpoint = at(b) / fa
                assert endpoint.real > 0
                total += endpoint.log().imag
                segments += 1
            else:
                mid = (a+b)/2
                pending.append((mid, b, depth+1))
                pending.append((a, mid, depth+1))
    count = total / (2*arb.pi())
    assert expected - arb(1)/2 < count < expected + arb(1)/2
    assert count.contains(expected)
    return count, segments


def dyadic_center(s, bits):
    scale = arb((1, bits))
    return acb(*(arb((int((v*scale).floor().unique_fmpz()), -bits))
                 for v in (s.real, s.imag)))


def certify_box(dh, center, radius, label, records):
    left, right = center.real-radius, center.real+radius
    bottom, top = center.imag-radius, center.imag+radius
    assert radius <= arb("1e-30" if ctx.prec == 256 else "1e-40")
    region = acb(left.union(right), bottom.union(top))
    count, _ = winding(dh.f, left, right, bottom, top, 1)
    series = dh.f(acb_series([region, 1], prec=2))
    assert series[0].contains(0) and abs(series[1]) > 0
    L, Lbar = dh.components(region)
    assert abs(L) > 0 and abs(Lbar) > 0
    ratio = L / Lbar
    target = -(1+acb(0, dh.kappa))/(1-acb(0, dh.kappa))
    assert (ratio-target).contains(0) and abs(ratio).contains(1)
    records.exact(label+".count", 1)
    records.complex(label+".rho", region)
    records.ball(label+".abs_L_chi", abs(L))
    records.ball(label+".abs_L_chibar", abs(Lbar))
    records.ball(label+".abs_f_prime", abs(series[1]))
    records.complex(label+".component_ratio", ratio)
    records.ball(label+".winding", count)
    return region


def main():
    args = setup()
    records = Records()
    dh = DavenportHeilbronn()
    identities(records, dh.kappa)
    dh.numeric_identities(records)
    radius = arb((1, -102 if ctx.prec == 256 else -136))
    previous_height = arb(0)
    for i, seed in enumerate(STRIP_SEEDS, 1):
        right = dyadic_center(dh.refine(seed), -int(radius.man_exp()[1])+10)
        assert previous_height < right.imag-radius
        previous_height = right.imag+radius
        for horizontal, positive in (("right", right), ("left", 1-right.conjugate())):
            for vertical, center in (("upper", positive), ("lower", positive.conjugate())):
                region = certify_box(dh, center, radius, f"strip.{i}.{horizontal}.{vertical}", records)
                assert 0 < region.real < 1 and abs(region.imag) < 167
                assert region.real > arb(1)/2 if horizontal == "right" else region.real < arb(1)/2

    cutoff = 167
    previous, brackets = sign(dh.hardy(arb(0))), 0
    for j in range(1, 16*cutoff+1):
        current = sign(dh.hardy(arb(j)/16))
        if current != previous:
            brackets += 1
        previous = current
    print(f"DH sign brackets below {cutoff}: {brackets}", flush=True)
    count, segments = winding(dh.contour_f, arb(0), arb(1), arb(0), arb(cutoff), brackets+6)
    print(f"DH full strip winding uses {segments} segments", flush=True)
    records.exact("strip.cutoff", cutoff)
    records.exact("strip.critical_line_sign_brackets", brackets)
    records.exact("strip.total_count", brackets+6)
    records.exact("strip.offline_count_upper", 6)
    records.ball("strip.winding", count)
    records.write(args.output / f"suite2-{args.bits}.csv")


if __name__ == "__main__":
    main()
