"""Certify the first hit of a prescribed finite angular band in the 80-tower model."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-first36-nine-primes-to-wilson.py":
        "6af8f36dea7c24827c9380cc4b9c5f40b603aae0a83f1e784832a570db15e15d",
    "ch39-periodic-scalars-all-angle-radial.py":
        "737d578ce0ba42bc04afb1a3f16765125751da43a0d2d7e82752a9de4eaa2917",
    "ch39-heavy-flat-dirac-wilson-instability.py":
        "73824cb3ef02f77706d3e91530170eec9907c4ad57c578986d1c171546f54f56",
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    "ch39-three-scale-reflected-zero-pairs.py":
        "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473",
}
# Original Dirac representations, each with one spin-0011 tower of inner rank 4.
FERMIONS = ((1, 2, 3), (-4, 1, 3), (2, 1, 3), (-3, 2, 1), (6, 1, 1))
# Signed charge, weak dimension, color dimension, copies, mass in GeV.
SCALARS = (
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0),
)
DIAMETER = 12
ROUNDING = 10**18
GRID = 10_000
SEARCH_BAND = (730, 850)
TRIAL_BAND = (803, 815)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def fixed_source(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return run_path(str(path))


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def box(left, right):
    return ball(left).union(ball(right))


def show_interval(value):
    """Return exact outward bounds in units of 1e-18."""
    scaled = value * ROUNDING
    lower = scaled.lower().floor().unique_fmpz()
    upper = scaled.upper().ceil().unique_fmpz()
    require(lower is not None and upper is not None, "rational enclosure")
    return Fraction(int(lower), ROUNDING), Fraction(int(upper), ROUNDING)


def certify_ordinal(prime, outer):
    pi = arb.pi()
    em = prime["EulerMaclaurin"]
    hardy_spec, count_spec = prime["HARDY_EM"], prime["COUNT_EM"]
    bernoulli = prime["bernoulli_numbers"](2 * max(hardy_spec[1], count_spec[1]))
    _, _, cells, _ = prime["scan_and_refine"](em(*hardy_spec, bernoulli), bernoulli, pi)
    count = prime["count_at_top"](em(*count_spec, bernoulli), bernoulli, pi)
    total = arb(prime["T"]).zeta_nzeros()
    require(total.is_exact() and total == count["count"] == len(cells) == 36,
            "full strip count at 116 and distinct Hardy brackets")
    print(f"N(116) = {int(total.unique_fmpz())}; 36 disjoint sign changes. "
          f"Height denominator {prime['SCALE']}.")
    print(f"Nine-prime count enclosure (mantissa, binary exponent): {count['count_ball']}")
    a, b, c = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    lo, hi = (Fraction(i, GRID) for i in SEARCH_BAND)
    hits = []
    for ordinal, (left, right) in enumerate(cells[:31], 1):
        t_left, t_right = (arb(point[0]) / prime["SCALE"] for point in (left, right))
        require(t_left.is_exact() and t_right.is_exact(), "exact Hardy endpoints")
        signs = tuple(outer["hardy_sign"](t) for t in (t_left, t_right))
        require(signs == (left[1], right[1]) and signs[0] == -signs[1],
                f"independent Hardy sign at ordinal {ordinal}")
        height = t_left.union(t_right)
        phase = height * (b - a) / (2*pi)
        v = height * (c - b) / (2*pi)
        u_lift = phase.floor().unique_fmpz()
        k = (v + arb(1)/2).floor().unique_fmpz()
        require(u_lift is not None and k is not None, f"clock lifts at ordinal {ordinal}")
        u, d = phase - u_lift, k - v
        require(all(abs(u - wall) > 0 for wall in (0, arb(1)/2, 1)),
                f"strict stability at ordinal {ordinal}")
        require(abs(d) < ball(lo) or abs(d) > ball(hi) or ball(lo) < abs(d) < ball(hi),
                f"decided band membership at ordinal {ordinal}")
        if ball(lo) < abs(d) < ball(hi):
            hits.append(ordinal)
        require(all(abs(point[2]) > arb("7e-13") for point in (left, right)),
                f"Hardy endpoint margin at ordinal {ordinal}")
        print(f"{ordinal:2}: [{left[0]}, {right[0]}], Z signs={signs}; "
              f"Z left={left[2].str(12)}, Z right={right[2].str(12)}; "
              f"k={k}; u={u.str(13)}, d={d.str(13)}")
        if ordinal == 31:
            require(hits == [31] and k == 1, "first hit of the prescribed band")
            require(arb(".1967") < 1-u < arb(".1968"), "wall distance of zero 31")
            require(arb(".0808") < d < arb(".0809"), "narrow trial")
            require(t_left.zeta_nzeros() == 30 and t_right.zeta_nzeros() == 31,
                    "independent endpoint counts of zero 31")
            for _ in range(44):
                midpoint = (t_left + t_right) / 2
                require(midpoint.is_exact(), "exact refinement midpoint")
                if outer["hardy_sign"](midpoint) == signs[0]:
                    t_left = midpoint
                else:
                    t_right = midpoint
            height = t_left.union(t_right)
            phase = height * (b - a) / (2*pi)
            d = k - height * (c - b) / (2*pi)
            print(f"31: N endpoints (30, 31); gamma={height.str(24)}, "
                  f"u={(phase-u_lift).str(20)}, d={d.str(20)}")
            return d
    raise ArithmeticError("missing trial angle")


def attenuation(length, beta):
    if beta.is_zero():
        return arb(1)
    x = 2 * arb.pi() * beta * (ball(length)/5).sqrt()
    weight = x**4 * x.bessel_k(4) / 48
    require(weight.is_finite() and weight > 0, "positive Bessel enclosure")
    return weight


def winding_weights(radial, masses):
    require(radial["DIAMETER"] == DIAMETER, "radial enumeration diameter")
    shells, count = radial["winding_shells"]()
    require(count == 122460, "complete diameter enumeration")
    by_mass = {}
    for mass in masses:
        beta = ball(mass)
        weights = [arb(0) for _ in range(DIAMETER + 1)]
        for length, shell in shells.items():
            weight = (arb(5) / length)**4 * attenuation(length, beta)
            for harmonic, multiplicity in shell.items():
                weights[harmonic] += multiplicity * weight
        by_mass[mass] = weights
    # Kato uses exact massless coefficients, including for point evaluations.
    rational = [Fraction(0) for _ in range(DIAMETER + 1)]
    for length, shell in shells.items():
        for harmonic, multiplicity in shell.items():
            rational[harmonic] += multiplicity * Fraction(5, length)**4
    return by_mass, tuple(rational)


def certify_energy(angle, radial, model, outer, pairs):
    m, heavy_mass = model["M_KK"], model["MASS"]
    heavy = model["TOWERS"] * model["DIRAC_FACTOR"] * model["RANK"]
    require((m, heavy_mass, heavy, model["CHARGE"]) == (2*10**16, 10**16, 640, 6),
            "heavy Dirac field normalization")
    require(outer["FIELDS"] == SCALARS and tuple(row[:3] for row in SCALARS[:5]) == FERMIONS,
            "original fermion and scalar table")
    pi = arb.pi()
    coefficient = 3 / (8 * arb(5).sqrt() * pi**8)
    j = DIAMETER
    scalar_rank = sum(weak*color*copies for _, weak, color, copies, _ in SCALARS)
    fermion_rank = sum(weak*color for _, weak, color in FERMIONS)
    scalar_moment = sum(q*q*weak*color*copies for q, weak, color, copies, _ in SCALARS)
    fermion_moment = sum(q*q*weak*color for q, weak, color in FERMIONS)
    require((scalar_rank, fermion_rank, scalar_moment, fermion_moment) == (168, 15, 1254, 120),
            "field multiplicities and charge moments")
    beta = Fraction(heavy_mass, m)
    masses = sorted({Fraction(row[-1], m) for row in SCALARS} | {beta})
    weights, rational = winding_weights(radial, masses)

    # Use the monotonicity of the integral in length for the massive tail.
    heavy_tail = show_interval(attenuation(Fraction(5*(j+1)**2, 2), ball(beta)))[1]
    shell_tail = Fraction(80, j**4) + Fraction(80, 3*j**6)
    kato_norm = show_interval(coefficient)[1]
    tail = 2 * kato_norm * (scalar_rank + 8*fermion_rank + heavy*heavy_tail) * shell_tail
    require(tail < Fraction("3.937e-5"), "strict winding tail")

    def bounds(d):
        deficits = [1-(2*pi*h*d).cos() for h in range(6*j + 1)]
        scalars = sum(weak*color*copies * sum(weights[Fraction(mass, m)][ell]*deficits[abs(q)*ell]
                                             for ell in range(1, j + 1))
                      for q, weak, color, copies, mass in SCALARS)
        heavy_part = -heavy * sum(weights[beta][ell]*deficits[6*ell] for ell in range(1, j + 1))
        rational_caps = [show_interval(value)[1] for value in deficits]
        kato = 8 * kato_norm * sum(
            rational[ell] * sum(weak*color*rational_caps[abs(q)*ell] for q, weak, color in FERMIONS)
            for ell in range(1, j + 1)
        )
        free = coefficient * (scalars + heavy_part)
        return free - ball(kato + tail), free + ball(kato + tail)

    point_lo, point_hi = bounds(angle)
    require(arb("-.17681") < point_lo and point_hi < arb("-.12207"), "energy at ordinal 31")
    print("Full energy at 31 is in (-.17681, -.12207).")
    print(f"  computed endpoint bounds {point_lo.lower().str(13)}, {point_hi.upper().str(13)}")
    print("Absolute omitted-shell tail < 3.937e-5.")
    for limits, cap in ((SEARCH_BAND, "-.1184"), (TRIAL_BAND, "-.1215"), ((808, 809), "-.122")):
        first, end = limits
        upper = max(bounds(box(Fraction(i, GRID), Fraction(i+1, GRID)))[1].upper()
                    for i in range(first, end))
        require(upper < arb(cap), f"uniform trial energy on {limits}")
        print(f"Closed band [{first}/{GRID}, {end}/{GRID}]: upper {upper.str(13)} < {cap}.")

    second_tail = Fraction(40, j*j) + Fraction(10, j**4)
    massless_second = sum(ell*ell*weight for ell, weight in enumerate(rational))
    heavy_second = sum(ell*ell*weight for ell, weight in enumerate(weights[beta]))
    original_curvature = (coefficient*(2*pi)**2 * (scalar_moment + 8*fermion_moment)
                          * ball(massless_second + second_tail))
    require(original_curvature < arb(model["ORIGINAL_CURVATURE_CAP"]),
            "original curvature input to the strict instability certificate")
    curvature = original_curvature + coefficient*(2*pi)**2 * 36*heavy*(
        heavy_second + ball(heavy_tail*second_tail)
    )
    require(curvature < 174, "full-angle absolute curvature")
    print(f"Full-circle absolute curvature upper bound {curvature.upper().str(13)} < 174.")
    angles = {row[2]: row[-2] for row in pairs["WITNESSES"]}
    angles.update({row[0]: row[-2] for row in outer["ZEROS"]})
    require(len(angles) == 6, "six fixed matching ordinals")
    for ordinal, endpoints in angles.items():
        d = box(*endpoints)
        require(abs(d) < arb(model["ANGLE_BAND"]) and (d < 0 or d > 0),
                f"signed small angle at {ordinal}")
        # 9c024373 supplies the strict negative curvature on this small-angle band.
        require(curvature*d**2/2 < arb("7.61e-13"), f"small energy magnitude at {ordinal}")
        print(f"{ordinal}: |d|={abs(d).str(10)}, -7.61e-13 < full relative energy < 0.")
    require(Fraction(".122") - Fraction("7.61e-13") > Fraction(".121999999999"),
            "uniform actual-infimum gap")
    require(Fraction(".12207") - Fraction("7.61e-13") > Fraction(".122069999999"),
            "sufficient baseline oscillation for the finite comparison")


def main():
    if not __debug__:
        raise SystemExit("The nine-prime replay requires Python assertions.")
    prime, radial, model, outer, pairs = (fixed_source(name) for name in SOURCES)
    ctx.prec, ctx.threads = 160, 1
    model["short_winding_curvature"]()
    angle = certify_ordinal(prime, outer)
    certify_energy(angle, radial, model, outer, pairs)


if __name__ == "__main__":
    main()
