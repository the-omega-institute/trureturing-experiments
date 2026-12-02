"""Certify the fixed periodic-scalar tolerance window and four zeta ordinals."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
WINDING = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
CROSSING = "ch39-periodic-scalars-zero-wilson-crossing.py"
THETA = "ch39-cyclic-serre-explicit-first-zero-theta.py"
SERRE = "ch39-metric-serre-three-charge-self-dual-bundle.py"
SOURCES = {
    WINDING: "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    THETA: "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    SERRE: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    CROSSING:
        "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-periodic-scalars-zero-wilson-crossing.md":
        "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    "ch39-zero-angle-ordinals-and-universal-gauge-spread.py":
        "c7b6ed7cba75094a963d2a8a351b8a0935a00353d6e67a6fabe4bc1fe84f05a5",
}
# Each case records a theta floor, two spread bounds and an energy upper bound.
CASES = (
    (237, "0.1549", "3.73873528226", "3.73873528228", "4.978e-8"),
    (315, "0.0043", "4.50068878754", "4.50068878756", "7.651e-5"),
    (483, "0.2262", "4.50461555832", "4.50461555834", "8.082e-5"),
    (754, "0.0198", "4.48020667141", "4.48020667143", "5.844e-5"),
)


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def theta_namespace(name):
    # Keep the source geometry's own checks active under python -O as well.
    path = HERE / name
    namespace = {"__name__": "reused_theta_geometry", "__file__": str(path)}
    exec(compile(path.read_bytes(), str(path), "exec", optimize=0), namespace)
    return namespace


def hardy_z(height):
    phase = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
    value = acb(arb(1) / 2, height).zeta() * acb(0, phase).exp()
    require(value.imag.contains(0), "Hardy Z must be real")
    return value.real


def certified_height(ordinal):
    # Use zeta_zero only to propose a dyadic cell. Certify it from scratch.
    guess = acb.zeta_zero(ordinal).imag
    denominator = 2**96
    tick = (guess * denominator).floor().unique_fmpz()
    require(tick is not None, f"cannot locate a dyadic cell for ordinal {ordinal}")
    left, right = (arb(value) / denominator for value in (tick, tick + 1))
    counts = tuple(endpoint.zeta_nzeros().unique_fmpz() for endpoint in (left, right))
    require(counts == (ordinal - 1, ordinal), f"wrong strip counts for {ordinal}: {counts}")
    require(hardy_z(left) * hardy_z(right) < 0, f"Hardy Z lacks a sign change for {ordinal}")
    print(f"n={ordinal} dyadic numerator {tick}, denominator 2^96, strip counts {counts}")
    return left.union(right)


def fraction_on_circle(value):
    winding = value.floor().unique_fmpz()
    require(winding is not None, "clock ball crosses a wrap point")
    return value - winding


def certified_angles():
    theta, serre = (theta_namespace(name) for name in (THETA, SERRE))
    x, y, steps, fixed = theta["marked_geometry"](serre)
    pairs = tuple(tuple(a + b for a, b in zip(v, w, strict=True))
                  for v, w in zip(steps, steps[1:] + steps[:1], strict=True))
    require(pairs[0] == (1, 1, 0, 0) and fixed == (4, 3, 2, 1), "wrong marking")
    require(all(gcd(*(a - b for a, b in zip(v, w, strict=True))) == 1
                for v, w in combinations(pairs, 2)), "pair orbit may collide")
    theta_tail = theta["theta_tail"](1)
    require(0 < theta_tail < arb("3.09e-43"), "incorrect theta remainder")
    angles = [(1 - arb(distance) / 1734).acos() for distance in (244, 724, 804)]
    first_clock = (angles[1] - angles[0]) / (2 * arb.pi())
    difference_clock = (angles[1] - angles[2]) / (2 * arb.pi())
    for ordinal, theta_floor, spread_lower, spread_upper, energy_bound in CASES:
        height = certified_height(ordinal)
        u = fraction_on_circle(height * first_clock)
        d = fraction_on_circle(height * difference_clock + arb(1) / 2) - arb(1) / 2
        require(0 < u < 1 and 0 < abs(d) < arb(".001"), f"wrong clock cell for {ordinal}")
        point = tuple(u * coordinate for coordinate in pairs[0])
        moduli = []
        for j in range(5):
            translated = tuple(value - arb(j * entry) / 5
                               for value, entry in zip(point, fixed, strict=True))
            modulus = abs(theta["normalized_theta"](
                x, y, translated, 1, (1, 1), (1, 0), theta_tail))
            require(modulus > arb(theta_floor), f"theta {j} can vanish for {ordinal}")
            moduli.append(modulus.str(15))
        print(f"  u={u.str(20)} d={d.str(21)} theta moduli={', '.join(moduli)}")
        yield ordinal, d, spread_lower, spread_upper, energy_bound


def fixed_model():
    source = run_path(str(HERE / WINDING))
    exact, gauge_indices = source["exact"], source["gauge_indices"]
    mu0, kk, family_mass = (source[key] for key in ("MATCHING_INPUT", "KK", "MASS"))
    copies = source["COPIES"]
    family = source["FAMILY"]
    doublets = 8
    require((mu0, kk, family_mass, copies) == (10**3, 2 * 10**16, 10**9, 9),
            "wrong fixed construction")
    pi = arb.pi()
    two_pi = 2 * pi
    initial = tuple(4 * pi / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    sm = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    indices = tuple(gauge_indices(*row) for row in family)
    scalar_beta = tuple(tuple(copies * value / 3 for value in row) for row in indices)
    h_beta = tuple(doublets * value / 3 for value in gauge_indices(3, 1, 2))
    require(tuple(map(sum, zip(*indices, strict=True))) == (2, 2, 2), "Dirac column sums")
    require(tuple(map(sum, zip(*scalar_beta, strict=True))) == (6, 6, 6), "family column sums")
    require(h_beta == (Fraction(4, 5), Fraction(4, 3), 0), "doublet coefficients")

    d12, d23 = initial[0] - initial[1], initial[1] - initial[2]
    sm12, sm23 = sm[0] - sm[1], sm[1] - sm[2]
    mix = Fraction(2, 5)
    require(h_beta[0] - h_beta[1] + mix * h_beta[1] == 0, "doublet elimination")
    ell = two_pi * (d12 + exact(mix) * d23) / exact(sm12 + mix * sm23)
    mu = mu0 * ell.exp()
    target = (two_pi * d23 - exact(sm23) * ell) / exact(h_beta[1])
    a, c = (kk / mu)**2, arb(kk // mu0)**2
    require(50017863218931 < mu < 50017863218932 and c == 4 * 10**26,
            "wrong proper-time window")

    # Reverse triangle in the Q norm, Q[n]>=1 for nonzero n.
    c0 = exact(Fraction(98, 100))
    min_ratio = (1 - arb(6) * arb(2).sqrt() / 1000)**2
    require(min_ratio > c0, "nonzero-mode lattice lower bound")
    flat_tail = run_path(str(HERE / CROSSING))["flat_tail"]
    tail = ell * flat_tail(a * c0)
    require(0 < tail < arb("1e-68000"), "shifted scalar KK tail")
    gap = (arb(".12").sqrt() - 6 * arb(2).sqrt() / 1000)**2
    theta_five = 1 + flat_tail(arb(5))
    fermion = 2 * theta_five * (-(a - 5) * gap).exp() / (a * gap)
    require(gap > arb(".11419") and 0 < fermion < arb("1e-7900"), "Dirac exposure")
    fermion_discount = exact(Fraction(8, 3)) * fermion / two_pi

    def zero_mode(sigma):
        return ((a * sigma).expint(1) - (c * sigma).expint(1)) / 2

    def exposure_at_zero(mass):
        return zero_mode((exact(mass) / kk)**2) + arb(0).union(tail)

    # Enclose the already-defined root W(m_H,0)=W*. No parameter is refitted.
    lo, hi = Fraction("13673.79465"), Fraction("13673.79467")
    require(exposure_at_zero(lo) > target > exposure_at_zero(hi), "published mass bracket")
    for _ in range(84):
        mid = (lo + hi) / 2
        value = exposure_at_zero(mid)
        if value > target:
            lo = mid
        elif value < target:
            hi = mid
        else:
            raise RuntimeError("cannot resolve the fixed root bracket")
    mass_h = exact(lo).union(exact(hi))
    s_family, s_h = (arb(family_mass) / kk)**2, (mass_h / kk)**2
    color_sm = initial[2] - exact(sm[2]) * ell / two_pi
    common_lower = color_sm - 6 * exposure_at_zero(family_mass) / two_pi - fermion_discount
    require(common_lower > arb("28.60931"), "positive inverse coupling at zero")

    charges = tuple(row[0] for row in family) + (3,)
    sigmas = (s_family,) * len(family) + (s_h,)
    weights = scalar_beta + (h_beta,)
    branch_eps = exact(max(map(sum, zip(*weights, strict=True)))) * tail / two_pi
    pair_eps = 2 * branch_eps + fermion_discount
    require(pair_eps < arb("1e-7900"), "total charge-dependent pair error")
    require(common_lower - branch_eps - fermion_discount > arb("28.60931"),
            "positive inverse couplings on |d| <= .001")
    print("mu [GeV]:", mu.str(26), "m_H [GeV]:", mass_h.str(26))
    print("finite endpoints:", a.str(23), c.str(9))
    print("scalar tail per field < 1e-68000, pair error < 1e-7900")

    def shifts(d):
        losses = tuple(zero_mode(sigma) - zero_mode(sigma + 2 * (q * d)**2)
                       for q, sigma in zip(charges, sigmas, strict=True))
        branches = tuple(sum(exact(weight) * loss
                             for weight, loss in zip(column, losses, strict=True)) / two_pi
                         for column in zip(*weights, strict=True))
        return losses, branches

    moment_family = sum(color * weak * q*q for q, color, weak in family)
    moment = (8 + copies) * moment_family + doublets * 2 * 3**2
    shell_bound = 8 * (20 * arb(3).zeta() + 10 * arb(5).zeta())
    energy_coefficient = 3 * moment * shell_bound / (8 * arb(5).sqrt() * pi**6)
    require(energy_coefficient < 105, "angle energy coefficient")
    print("directional energy majorant coefficient:", energy_coefficient.str(18))
    return shifts, tail, pair_eps


def verify_windows(shifts, scalar_tail, pair_eps):
    windows = (
        ("1e-14", ".000408", ("4e-14", "6.4e-13", "1.6e-13", "3.6e-13", "1.44e-12", ".001921718")),
        ("1.55e-14", ".00097712",
         ("9.61e-14", "1.5376e-12", "3.844e-13", "8.649e-13", "3.4596e-12", ".004604543")),
    )
    for radius, bound, ceilings in windows:
        losses, shifts_at_end = shifts(arb(radius))
        individually_bounded = all(0 < loss and loss + scalar_tail < arb(ceiling)
                                   for loss, ceiling in zip(losses, ceilings, strict=True))
        require(individually_bounded, f"endpoint exposure losses for {radius}")
        # Each main-mode loss is nonnegative and increasing in |d|. Thus every
        # centered branch lies between 0 and its end value before tail errors.
        require(all(shift + pair_eps < arb(bound) for shift in shifts_at_end),
                f"uniform spread bound for |d| <= {radius}")
        print(f"|d| <= {radius}: main-mode end losses Q,U,D,L,E,H =",
              ", ".join(loss.str(16) for loss in losses))
        print("  end branch shifts:", ", ".join(shift.str(17) for shift in shifts_at_end))
    _, shifts_at_end = shifts(arb("1.60e-14"))
    weak_minus_color = shifts_at_end[1] - shifts_at_end[2]
    require(arb(".00104085") < weak_minus_color - pair_eps
            and weak_minus_color + pair_eps < arb(".00104087"),
            "outside tolerance at 1.60e-14")
    print("A2-A3 at |d|=1.60e-14:", weak_minus_color.str(19), "plus/minus pair error")


def verify_ordinals(shifts, pair_eps):
    for ordinal, d, lower, upper, energy_bound in certified_angles():
        _, branches = shifts(d)
        candidates = [(branches[i] - branches[j], i, j)
                      for i in range(3) for j in range(3) if i != j]
        spread, high, low = max(candidates, key=lambda entry: entry[0].mid())
        require(all(spread - candidate > 2 * pair_eps
                    for candidate, i, j in candidates if (i, j) != (high, low)),
                f"uncertain extremal branches for {ordinal}")
        require(arb(lower) < spread - pair_eps and spread + pair_eps < arb(upper),
                f"spread bracket for {ordinal}: {spread.str(26)}")
        print(f"  Delta in ({lower}, {upper}), "
              f"branches {high + 1} minus {low + 1}; estimate {spread.str(23)}")
        require(105 * d*d < arb(energy_bound), f"energy upper bound for {ordinal}")
        print(f"  dimensionless angle energy < {energy_bound}")


def main():
    ctx.prec, ctx.threads = 256, 1
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest,
                f"wrong SHA-256 for {name}")
    print(f"Verified {len(SOURCES)} pinned public source files")
    shifts, scalar_tail, pair_eps = fixed_model()
    verify_windows(shifts, scalar_tail, pair_eps)
    verify_ordinals(shifts, pair_eps)


if __name__ == "__main__":
    main()
