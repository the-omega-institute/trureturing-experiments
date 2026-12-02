#!/usr/bin/env python3
"""Enclose the L^-2 coefficients of the two-zero scalar relative action."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ZERO_CERTIFICATE = "ch39-two-fixed-mass-actual-zeros.py"
ZERO_SHA256 = "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6"
DIRECT_RADIUS = 5
DUAL_DIAMETER = 8


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def fixed_inputs():
    source = Path(__file__).with_name(ZERO_CERTIFICATE)
    require(sha256(source.read_bytes()).hexdigest() == ZERO_SHA256, "zero certificate digest")
    data = run_path(str(source))
    (first, d1), (second, d2) = data["angles"]()
    require((first, second) == (1665780304, 2852211511), "zero ordinals")
    require(d1 < 0 < d2 and -d1 < d2 < arb("9.35e-8"), "folded angle order")
    fields = [(q, d2_rep * d3_rep * copies, mass)
              for q, d2_rep, d3_rep, copies, mass in data["FIELDS"]]
    require(sum(g for _, g, m in fields if m == 10**9) == 153, "massive multiplicity")
    require(sum(g for _, g, m in fields if m == 0) == 15, "massless multiplicity")
    require(all(0 < abs(q) <= 6 and m in (0, 10**9) for q, _, m in fields), "charge and mass bounds")
    return -d1, d2, data["KK"], fields


def direct_shells():
    terms = Counter()
    for free in product(range(-DIRECT_RADIUS, DIRECT_RADIUS + 1), repeat=4):
        v = (*free, -sum(free))
        i, j = v[2:4]
        terms[(sum(t*t for t in v), i-j, sum(t**4 for t in v),
               i**3-j**3, i*i+j*j)] += 1
    require(sum(terms.values()) == (2*DIRECT_RADIUS + 1)**4, "direct shell count")
    return terms


def dual_shells():
    terms = Counter()
    for free in product(range(-DUAL_DIAMETER, DUAL_DIAMETER + 1), repeat=4):
        w = (*free, 0)
        if not any(w) or max(w) - min(w) > DUAL_DIAMETER:
            continue
        total = sum(w)
        terms[(5*sum(t*t for t in w) - total**2,
               sum((5*t - total)**4 for t in w), w[2]-w[3])] += 1
    radius = DUAL_DIAMETER
    shell_count = sum(20*j**3 + 10*j for j in range(1, radius + 1))
    require(sum(terms.values()) == shell_count, "dual nonzero shell count")
    return terms


def direct_integrals(terms, angle_a, angle_b, mass2, pi):
    vacuum, newton = arb(0), arb(0)
    integrals = {}
    for key, count in terms.items():
        norm2, linear, quartic, cubic, quadratic = key
        values = []
        for side, x in enumerate((angle_a, angle_b)):
            index = norm2, linear, side
            if index not in integrals:
                energy = norm2 + 2*linear*x + 2*x*x + mass2
                require(energy > 0, "positive direct-mode gap")
                e1 = -(-pi*energy).ei()
                integrals[index] = (-pi*energy).exp()/pi - energy*e1, e1
            i2, i1 = integrals[index]
            s4 = quartic + 4*cubic*x + 6*quadratic*x*x + 4*linear*x**3 + 2*x**4
            values.append((s4*i2, s4*i1))
        vacuum += count*(values[1][0] - values[0][0])
        newton += count*(values[1][1] - values[0][1])
    return vacuum, newton


def lower_integral(power, c, pi):
    """Integral of z^-power exp(-c/z) from 0 to pi, without mass."""
    x = c/pi
    return (-x).exp()*factorial(power-2)/c**(power-1)*sum(
        x**j/factorial(j) for j in range(power-1)
    )


def dual_integrals(terms, angle_a, angle_b, mass2, pi, cache):
    phases = {
        k: (2*pi*k*angle_b).cos() - (2*pi*k*angle_a).cos()
        for _, _, k in terms
    }
    vacuum, newton = arb(0), arb(0)
    mass_factor = (-pi*mass2).exp().union(arb(1))
    for (norm5, quartic625, k), count in terms.items():
        if k == 0:
            continue
        key = norm5, quartic625
        if key not in cache:
            c = pi*pi*norm5/5
            s4 = arb(quartic625)/625
            cache[key] = [
                (pi**4*s4*lower_integral(power, c, pi),
                 -arb(12)/5*c*lower_integral(power-1, c, pi),
                 arb(12)/5*lower_integral(power-2, c, pi))
                for power in (8, 7)
            ]
        first, second = cache[key]
        phase = count*phases[k]
        # Each monomial's integral has its own mass-weighted mean.
        vacuum += phase*sum(term*mass_factor for term in first)
        newton += phase*sum(term*mass_factor for term in second)
    normalization = pi*pi/arb(5).sqrt()
    return normalization*vacuum, normalization*newton


def gaussian_tail(first, exponent):
    """Bound the j^7-weighted Gaussian series from integer j=first."""
    ratio = (arb(first+1)/first)**7 * (-exponent*(2*first+1)).exp()
    require(0 < ratio < 1, "decreasing Gaussian shell bound")
    return first**7 * (-exponent*first**2).exp()/(1-ratio)


def truncation_bounds(pi):
    direct = 51200*gaussian_tail(DIRECT_RADIUS+1, arb(99)*pi/100)
    dual_weight = 5*pi**4 + 12*pi*pi + arb(12)/5
    dual = 60*pi*pi/arb(5).sqrt()*dual_weight*gaussian_tail(DUAL_DIAMETER+1, pi/2)
    require(direct < arb("4e-39"), "direct quartic tail cap")
    require(dual < arb("1e-43"), "dual quartic tail cap")
    return direct, dual


def main():
    ctx.prec = 192
    pi = arb.pi()
    angle_a, angle_b, scale, fields = fixed_inputs()
    direct, dual = direct_shells(), dual_shells()
    direct_tail, dual_tail = truncation_bounds(pi)
    multiplicity = sum(g for _, g, _ in fields)
    tail = multiplicity*(direct_tail + dual_tail)
    vacuum, newton = arb(0, tail), arb(0, tail)
    cache = {}
    for q, count, mass in fields:
        mass2 = (arb(mass)/scale)**2
        dv, dh = direct_integrals(direct, q*angle_a, q*angle_b, mass2, pi)
        uv, uh = dual_integrals(dual, q*angle_a, q*angle_b, mass2, pi, cache)
        vacuum += count*(dv + uv)
        newton += count*(dh + uh)
    cv = -vacuum*arb(scale)**4/48
    ch = pi*newton*arb(scale)**2/18
    ratio = cv/(ch*arb(scale)**2)
    require(arb("7.10145840e49") < cv < arb("7.10145842e49"), "vacuum coefficient enclosure")
    require(arb("-1.57946966e18") < ch < arb("-1.57946964e18"), "Newton coefficient enclosure")
    require(arb("-0.112403") < ratio < arb("-0.112402"), "dimensionless ratio enclosure")
    print(f"per-component tails in either insertion integral: direct {direct_tail.str(8)}, dual {dual_tail.str(8)}")
    print(f"C_V [GeV^4] = {cv.str(14)}")
    print(f"C_H [GeV^2] = {ch.str(14)}")
    print(f"C_V / (M_KK^2 C_H) = {ratio.str(13)}")


if __name__ == "__main__":
    main()
