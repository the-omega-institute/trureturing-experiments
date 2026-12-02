"""Arb certificate for two fixed periodic-scalar masses at the 1 TeV centers."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
PREVIOUS = "ch39-periodic-scalars-zero-wilson-crossing.py"
SOURCES = {
    PREVIOUS: "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-massless-periodic-scalar-gauge-minimax.md":
        "87fd89d6c7db1f7f1fbfd726550467334c6711eb6dd27a674fb46980119a58e6",
    "ch39-small-wilson-angle-excludes-all-common-matching-windows.md":
        "7b001ea9acfdfc5a315cf0400b5eaa997287f0f4a2ea8593ef70d2607669ca62",
    "ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md":
        "00b29d31b7596e9427c1d4fd21dbe6e297ae45d90a11f5140b0252a104c2dda8",
    "ch39-adjacent-serre-real-phase-separation.md":
        "fbddeb3e1028f922f18663ad0cd5fb3b03402afdff63e1073e6ad895aa0c482f",
    "ch39-zero-angle-ordinals-and-universal-gauge-spread.md":
        "ad93aeb62bcbbeb76276f076c7b797e7060bffac25f728196a2ccbfbaacf2928",
}
SM = tuple(map(Fraction, ("41/10", "-19/6", "-7")))
LIGHT = (2, 1, 0, 0, 0)
HEAVY = (1, 0, 0, 6, 0)
PAIRS = tuple(combinations(range(3), 2))
MATCH_LO, MATCH_HI = 571105419055250, 571105419055285


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def total_beta(counts, table):
    return tuple(sum(count * value for count, value in zip(counts, row, strict=True))
                 for row in zip(*table, strict=True))


def slope(beta):
    return 30 * (beta[0] - beta[1]), 6 * (beta[1] - beta[2])


def certify_all_directions(initial, log_low, log_high, flat_tail, pi, exact):
    """Bound the positive-coupling domain and eliminate the scale on its lattice."""
    mass_offset = arb(10**6).log() + arb.const_euler() / 2
    kk_error = arb("1e-171")
    massive_error = arb("5.000001e-9")
    initial_pair = initial[0] - initial[1], initial[1] - initial[2]
    target_x = pi * (10 * initial_pair[0] + 4 * initial_pair[1])
    target_y = 12 * pi * initial_pair[1]

    reference_e1 = arb(10**12).expint(1) / 2
    require(log_high * flat_tail(arb(400)) < kk_error, "massless KK tail")
    require(reference_e1 < kk_error, "massive 1 TeV subtraction")
    require(arb("5e-9") + kk_error < massive_error, "uniform E1 remainder")
    require(log_low - mass_offset - reference_e1 > arb("8.92"), "exposure floor")
    for value, beta, budget_limit, slope_limit in zip(
        initial, SM, (214, 214, 183), (24, 24, 21), strict=True
    ):
        # Both terms in the affine budget must be evaluated at the same endpoint.
        endpoint = log_low if beta + 6 > 0 else log_high
        budget = 2 * pi * value - exact(beta) * endpoint - 6 * (
            endpoint - mass_offset - reference_e1
        )
        require(budget < budget_limit, "uniform positive-coupling budget")
        require(arb(budget_limit) / arb("8.92") < slope_limit, "beta multiplicity bound")

    requested = arb("7.2e-8")
    zero_phase = target_x / mass_offset
    zero_nearest = (zero_phase + arb("0.5")).floor().unique_fmpz()
    require(zero_nearest is not None and abs(zero_phase-zero_nearest) < arb("0.5"),
            "nearest integer for zero total slope")
    require(mass_offset * abs(zero_phase-zero_nearest) >
            10*pi*requested + 120*(kk_error+massive_error), "exclude zero total slope")

    directions = set()
    for x, y in product(range(-70, 165), range(-103, 168)):
        divisor = gcd(x, y)
        if divisor:
            directions.add((x // divisor, y // divisor))
    require(len(directions) == 38762, "primitive direction count")
    minimum_lower_endpoint, minimum_direction = None, None
    for x, y in sorted(directions):
        phase = (x * target_y - y * target_x) / mass_offset
        nearest = (phase + arb("0.5")).floor().unique_fmpz()
        require(nearest is not None and abs(phase-nearest) < arb("0.5"),
                f"nearest integer for {(x, y)}")
        response = pi * max(10*abs(y), abs(12*x-4*y), abs(12*x+6*y))
        kk_remainder = (144*abs(x) + 120*abs(y)) * kk_error
        require(response * requested + kk_remainder + massive_error * (abs(phase)+1) <
                mass_offset, f"integer magnitude bound for {(x, y)}")
        separation = (mass_offset*abs(phase-nearest) -
                      massive_error*(abs(phase)+1) - kk_remainder) / response
        require(separation > requested, f"determinant bound for {(x, y)}")
        endpoint = separation.lower()
        if minimum_lower_endpoint is None or endpoint < minimum_lower_endpoint:
            minimum_lower_endpoint, minimum_direction = endpoint, (x, y)
    print(f"{len(directions)} primitive directions and zero slope: spread > 7.2e-8")
    print(f"smallest determinant certificate: {minimum_lower_endpoint.str(17)} "
          f"at {minimum_direction}")


def zero_mode_exposure(mu, mass, charge, phase, kk, mu0):
    mass_ratio_sq = (arb(mass) / kk)**2 + 2 * (charge*phase)**2
    if mass_ratio_sq == 0:
        return (mu / mu0).log()
    lower = (arb(kk) / mu)**2 * mass_ratio_sq
    upper = (kk // mu0)**2 * mass_ratio_sq
    return (lower.expint(1) - upper.expint(1)) / 2


def shifted_exposure(mu, mass, charge, phase, kk, mu0, flat_tail):
    """Separate the exact flat zero momentum term from the shifted KK tail."""
    cutoff = (arb(kk) / mu)**2
    shift_norm = arb(2).sqrt() * abs(charge * phase)
    require(shift_norm < 1, "shifted flat KK tail regime")
    error = (mu / mu0).log() * flat_tail(cutoff * (1-shift_norm)**2)
    return zero_mode_exposure(mu, mass, charge, phase, kk, mu0) + arb(0).union(error)


def fermion_exposure(cutoff, gap, flat_tail):
    require(cutoff > 5 and gap > 0, "fermion spectral-tail regime")
    return 2 * (1+flat_tail(arb(5))) * (-(cutoff-5)*gap).exp() / (cutoff*gap)


def certify_angles(mu, initial, family, scalar, copies, kk, mu0, mass, flat_tail, exact, pi):
    cutoff = (arb(kk) / mu)**2
    gap = (arb("0.12").sqrt() - 6*arb(2).sqrt()/1000)**2
    require(gap > arb("0.11419"), "uniform shifted fermion gap")
    cap = fermion_exposure(cutoff, gap, flat_tail)
    require(cap < arb("1e-60"), "uniform low-angle fermion exposure")
    counts_heavy = tuple(copies + n for n in HEAVY)
    log_scale = (mu / mu0).log()
    base = tuple(value - exact(beta)*log_scale/(2*pi)
                 for value, beta in zip(initial, SM, strict=True))

    def exposure(m, q=0, d=arb(0)):
        return shifted_exposure(mu, m, q, d, kk, mu0, flat_tail)

    def loss_at_radius(m, q, r):
        # The full loss is nonnegative by Poisson summation. Drop the
        # nonnegative shifted KK tail and minimize the zero mode at radius r.
        return exposure(m) - zero_mode_exposure(mu, m, q, r, kk, mu0)

    for radius, tolerance in (("4e-16", "2e-4"), ("1.6e-15", "0.001")):
        r = arb(radius)
        scalar_losses = [
            light*loss_at_radius(0, q, r) + heavy*loss_at_radius(mass, q, r)
            for (q, _, _), light, heavy in zip(family, LIGHT, counts_heavy, strict=True)
        ]
        pair_losses = [
            sum(exact(abs(row[i]-row[j]))*(loss+4*cap)
                for row, loss in zip(scalar, scalar_losses, strict=True))/(2*pi)
            for i, j in PAIRS
        ]
        worst = max(loss.upper() for loss in pair_losses)
        require(arb(".0001356686963") + worst < arb(tolerance), "strict angular tolerance")
        print(f"angle radius {radius} turns: change <= {worst.str(12)}, spread < {tolerance}")

    periodic = (exposure(0), exposure(mass))
    for i in range(3):
        scalar_shift = sum(
            exact(row[i]) * (light*periodic[0] + heavy*periodic[1])
            for row, light, heavy in zip(scalar, LIGHT, counts_heavy, strict=True)
        )
        require(base[i] - (scalar_shift + exact(Fraction(8, 3))*cap)/(2*pi) >
                arb("24.7"), f"positive inverse branch {i+1} at low angles")

    theta_upper = 1 + flat_tail(cutoff)
    proper_time_upper = (kk // mu0)**2
    inverse_squared_mass = (kk // mass)**2
    for i, j in PAIRS:
        coeff = sum(
            abs(row[i]-row[j])*q*q*((16+light)*proper_time_upper+heavy*inverse_squared_mass)
            for (q, _, _), row, light, heavy in zip(family, scalar, LIGHT, counts_heavy, strict=True)
        )
        require(theta_upper * exact(coeff)/(2*pi) < arb("1.4e28"), "quadratic gauge bound")

    moment = sum(q*q*c*w*(8+light+heavy)
                 for (q, c, w), light, heavy in zip(family, LIGHT, counts_heavy, strict=True))
    energy_coefficient = 3*moment*340/(arb(5).sqrt()*pi**6)
    require(moment == 2214 and energy_coefficient < 1060, "quadratic angle energy bound")
    print(f"quadratic angle-energy coefficient < {energy_coefficient.upper().str(12)}")

    theta_724, theta_804 = ((1-arb(n)/1734).acos() for n in (724, 804))
    for ordinal, low, high in (
        (237, "2.07108", "2.07110"), (315, "2.97974", "2.97977"),
        (483, "2.98716", "2.98720"), (754, "2.94375", "2.94378"),
    ):
        phase = acb.zeta_zero(ordinal).imag*(theta_724-theta_804)/(2*pi)
        turn = (phase+arb("0.5")).floor().unique_fmpz()
        require(turn is not None and abs(phase-turn) < arb("0.001"), "known low-angle ordinal")
        phase -= turn
        light_exposures = [exposure(0, q, phase) for q, _, _ in family]
        heavy_exposures = [exposure(mass, q, phase) for q, _, _ in family]
        inverse = [
            base[i] - sum(
                exact(row[i]) * (nl*wl + nh*wh)
                for row, nl, nh, wl, wh in zip(
                    scalar, LIGHT, counts_heavy, light_exposures, heavy_exposures, strict=True)
            )/(2*pi) - arb(0).union(exact(Fraction(8, 3))*cap/(2*pi))
            for i in range(3)
        ]
        differences = [abs(inverse[i]-inverse[j]) for i, j in PAIRS]
        require(all(value < arb(high) for value in differences) and
                any(value > arb(low) for value in differences), f"spread at ordinal {ordinal}")
        print(f"ordinal {ordinal}: phase {phase.str(13)}, spread in ({low}, {high})")


def main():
    ctx.prec = 256
    ctx.threads = 1
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"source changed: {name}")
    previous = run_path(str(HERE / PREVIOUS))
    previous["main"]()
    prior = run_path(str(HERE / previous["WINDING_REPLAY"]))
    family, copies, mass = prior["FAMILY"], prior["COPIES"], prior["MASS"]
    kk, mu0 = prior["KK"], prior["MATCHING_INPUT"]
    exact, flat_tail = prior["exact"], previous["flat_tail"]
    require((family, copies, mass, kk, mu0) ==
            (((1, 3, 2), (-4, 3, 1), (2, 3, 1), (-3, 1, 2), (6, 1, 1)),
             9, 10**9, 2*10**16, 10**3), "fixed baseline inputs")
    pi = arb.pi()
    initial = tuple(4*pi / exact(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    scalar = tuple(tuple(index/3 for index in prior["gauge_indices"](*row)) for row in family)
    light, heavy = total_beta(LIGHT, scalar), total_beta(HEAVY, scalar)
    require(tuple(map(slope, (SM, light, heavy))) == ((218, 23), (-20, 1), (-26, 7)),
            "exact candidate slopes")

    log_low, log_high = 10 * arb(10).log(), 12 * arb(10).log()
    theta_max = 1 + flat_tail(arb(400))
    require(218 - 46*theta_max > 0 and 23 > 0, "strict decrease of both signed differences")
    require(10**13 < MATCH_LO < MATCH_HI < 10**15, "interior balancing bracket")

    def inverse(mu):
        cutoff = (arb(kk) / mu)**2
        log_scale = (mu / mu0).log()
        exposure = [shifted_exposure(mu, m, 0, arb(0), kk, mu0, flat_tail) for m in (0, mass)]
        fermion = arb(0).union(fermion_exposure(cutoff, arb("0.12"), flat_tail))
        return tuple(
            value - (exact(beta)*log_scale + exact(b0)*exposure[0] +
                     exact(b1+6)*exposure[1] + exact(Fraction(8, 3))*fermion)/(2*pi)
            for value, beta, b0, b1 in zip(initial, SM, light, heavy, strict=True)
        )

    inv_low, inv_high = [inverse(arb(scale)) for scale in (MATCH_LO, MATCH_HI)]
    require(inv_low[0] > inv_low[2] and inv_high[0] < inv_high[2], "balance endpoint signs")
    mu = arb(MATCH_LO).union(arb(MATCH_HI))
    values = inverse(mu)
    # At the unique balancing root A1=A3, the common tower terms cancel.
    log_scale = (mu / mu0).log()
    w0, w1 = [shifted_exposure(mu, m, 0, arb(0), kk, mu0, flat_tail) for m in (0, mass)]
    spread = initial[1]-initial[0] + (218*log_scale-20*w0-26*w1)/(60*pi)
    require(arb(".0001356686961") < spread < arb(".0001356686963"), "candidate minimum spread")
    require(all(value > arb("24.7") for value in values), "all inverse branches positive")
    print(f"balanced energy in ({MATCH_LO}, {MATCH_HI}) GeV, spread {spread.str(18)}")
    print("inverse couplings:", ", ".join(value.str(17) for value in values))
    cutoff = (arb(kk) / mu)**2
    cap = fermion_exposure(cutoff, arb("0.12"), flat_tail)
    for i in range(3):
        scalar_beta = light[i]+heavy[i]+6
        # For all t between 0 and t*, W_m<=W_0<=t+KK tail.
        worst_slope = max(Fraction(0), SM[i]+scalar_beta)
        # For the hypercharge branch use monotonicity and the root value.
        if i == 0:
            require(SM[i] > 0 and scalar_beta >= 0, "hypercharge monotonicity")
            continue
        lower = initial[i] - (exact(worst_slope)*log_scale +
                exact(scalar_beta)*arb("1e-171")+exact(Fraction(8, 3))*cap)/(2*pi)
        require(lower > 7, f"positive branch {i+1} throughout running")
    certify_all_directions(initial, log_low, log_high, flat_tail, pi, exact)
    certify_angles(mu, initial, family, scalar, copies, kk, mu0, mass, flat_tail, exact, pi)


if __name__ == "__main__":
    main()
