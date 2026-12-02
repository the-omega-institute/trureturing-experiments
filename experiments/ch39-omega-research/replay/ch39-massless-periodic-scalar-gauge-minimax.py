"""Exact lattice minimax and Arb certificates for the massless scalar model."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


DIRECTORY = Path(__file__).resolve().parent
PREVIOUS = "ch39-periodic-scalars-zero-wilson-crossing.py"
SOURCES = {
    PREVIOUS: "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-periodic-scalars-zero-wilson-crossing.md":
        "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    "ch39-adjacent-serre-real-phase-separation.md":
        "fbddeb3e1028f922f18663ad0cd5fb3b03402afdff63e1073e6ad895aa0c482f",
}
WINNER = (190, 28)
WITNESS = (2, 0, 0, 3, 1)
SM_SLOPES = (218, 23)
PAIRS = tuple(combinations(range(3), 2))


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def check_field_table(family, gauge_indices, differences):
    scalar = tuple(tuple(t / 3 for t in gauge_indices(*row)) for row in family)
    increments = tuple(
        (30 * (b[0] - b[1]), 6 * (b[1] - b[2])) for b in scalar
    )
    require(differences == SM_SLOPES, "wrong SM lattice origin")
    require(increments == ((-14, 1), (8, -1), (2, -1), (-2, 1), (6, 0)),
            "wrong one-loop increments")
    require(all((i + 2*j) % 6 == 0 for i, j in (differences, *increments)),
            "lattice sum must vanish modulo six")
    require(tuple(
        start + sum(count * row[k] for count, row in zip(WITNESS, increments))
        for k, start in enumerate(differences)
    ) == WINNER, "massless witness must reach the winning slope")
    require(tuple(scalar[2][k] + scalar[3][k] for k in range(3)) ==
            (Fraction(1, 6),) * 3, "D+L must realize a pure common shift")

    require(sum(WITNESS) == 6, "wrong witness size")
    # The two equations give l=5-q+u+d, e=2q-u-3 and N=2q+u+2d+2.
    # Verify these identities coefficientwise, using the affine generators.
    delta_i, delta_j = (target - base for target, base in zip(WINNER, differences))
    i_coeffs, j_coeffs = zip(*increments)
    require(delta_j == 5 and j_coeffs == (1, -1, -1, 1, 0),
            "unexpected coefficients in the L elimination")
    require(tuple(a + 2*b for a, b in zip(i_coeffs, j_coeffs)) == (-12, 6, 0, 0, 6)
            and delta_i + 2*delta_j == -18, "unexpected coefficients in the E elimination")
    # e>=0 forces q>=2, and N<=6 then forces (q,u,d)=(2,0,0).
    require(WITNESS == (2, 0, 0, delta_j - 2, (delta_i + 2*delta_j)//6 + 4),
            "six-field minimum")
    runner_up = tuple(start + 7*row for start, row in zip(differences, increments[3]))
    require(runner_up == (204, 30), "seven L fields must realize the second slope")
    return scalar


def lattice_candidates(boundary, ell_lo, ell_hi, tail, exact, pi):
    # Bound i and j through W0, even for an arbitrarily large field table.
    screening_gap = exact(Fraction("0.02776"))
    allowance = 2 * pi * screening_gap
    ranges = []
    for number, b, base, low, high in zip(
        (30, 6), boundary, SM_SLOPES, (182, 27), (218, 32),
    ):
        require(b > allowance, "slope numerator must be positive")
        lower = number * (b - allowance) / (ell_hi + tail)
        upper = number * (b + allowance + exact(Fraction(base, number)) * tail) / ell_lo
        require(lower > low - 1 and upper < high + 1, "slope rectangle")
        print(f"integer slope bounds {low}..{high}: {lower.str(16)}, {upper.str(16)}")
        ranges.append(range(low, high + 1))
    return [(i, j) for i, j in product(*ranges) if (i + 2*j) % 6 == 0]


def no_tail_minimum(i, j, offsets, t_lo, t_hi, exact):
    # t = log(mu/mu0)/(8*pi**2); at the unrestricted minimum A1=A3.
    # The crossing and its interior residuals are evaluated as exact rationals.
    p, q = Fraction(i, 30), Fraction(j, 6)
    meeting = sum(offsets) / (p + q)
    if exact(meeting) < t_lo:
        t, location = t_lo, "left"
    elif exact(meeting) > t_hi:
        t, location = t_hi, "right"
    else:
        require(t_lo < exact(meeting) < t_hi, "unresolved endpoint ordering")
        r12 = offsets[0] - p * meeting
        return exact(abs(r12)), meeting, "interior", (
            "-+0" if r12 < 0 else "+-0" if r12 > 0 else "000"
        )

    r12 = exact(offsets[0]) - exact(p) * t
    r23 = exact(offsets[1]) - exact(q) * t
    residuals = r12, r23, r12 + r23
    require(all(v < 0 or v > 0 for v in residuals), "unresolved boundary sign")
    return max(map(abs, residuals)), meeting, location, "".join(
        "+" if residual > 0 else "-" for residual in residuals
    )


def check_lattice(lattice, offsets, ell_lo, ell_hi, tail, theta_tail, exact, pi):
    require(len(lattice) == 38 and WINNER in lattice, "incomplete slope rectangle")
    minima = {}
    factor = 8 * pi**2
    t_lo, t_hi = ell_lo / factor, ell_hi / factor
    print("slope pair, no-KK minimizer location and signs, full-KK minimum enclosure")
    for i, j in lattice:
        residual, meeting, location, signs = no_tail_minimum(
            i, j, offsets, t_lo, t_hi, exact
        )
        slopes = Fraction(i, 30), Fraction(j, 6)
        correction = Fraction(i - SM_SLOPES[0], 30), Fraction(j - SM_SLOPES[1], 6)
        require(all(exact(b) + exact(min(c, 0))*theta_tail > 0
                    for b, c in zip(slopes, correction)), "full-KK monotonicity")
        coeff = max(abs(correction[0]), abs(correction[1]), abs(sum(correction)))
        require(exact(coeff) * tail / (2*pi) < arb("1e-168"), "KK difference bound")
        lower = 4*pi*residual - arb("1e-168")
        upper = 4*pi*residual + arb("1e-168")
        minima[i, j] = lower, upper, meeting, location, signs
        if (i, j) != WINNER:
            require(lower > arb("0.02775"), f"possible second winner ({i},{j})")
        require(location == "interior" and signs in ("+-0", "-+0"),
                "expected a strict interior crossing and a nonzero residual")
        total_slope = exact(sum(slopes))
        meeting_log = factor * exact(meeting)
        root_shift = exact(abs(sum(correction))) * tail / total_slope
        require(ell_lo < meeting_log - root_shift and meeting_log + root_shift < ell_hi,
                "KK correction must preserve the interior crossing")
        residual_shift = exact(abs(correction[0])) * tail + exact(slopes[0]) * root_shift
        require(2*pi * 4*pi * residual > residual_shift,
                "KK correction must preserve the crossing signature")
        full_minimum = (4*pi*residual) + arb("-1e-168").union(arb("1e-168"))
        print(f"({i:3},{j:2}) {location:8} {signs}  {full_minimum.str(18)}")
    lo, hi, meeting, location, signs = minima[WINNER]
    require(arb("0.00397838") < lo and hi < arb("0.00397840"),
            "global minimax bracket")
    require(location == "interior" and signs == "-+0", "wrong winning sign signature")
    runner_up = minima[204, 30]
    require(runner_up[1] < arb("0.02776") and
            all(entry[0] > arb("0.02776") for pair, entry in minima.items()
                if pair not in (WINNER, (204, 30))), "second lattice minimum")
    return factor * exact(meeting)


def check_positivity(ell_center, initial, boundary, sm_beta, scalar, previous, prior, pi):
    exact = prior["exact"]
    kk, mu0, mass = prior["KK"], prior["MATCHING_INPUT"], prior["MASS"]
    tail = arb("1e-170")
    ell_lo, ell_hi = arb("26.44005"), arb("26.44011")
    allowance = 2*pi*arb("0.004")
    slope12, slope23 = exact(Fraction(190, 30)), exact(Fraction(28, 6))
    require((boundary[1] - allowance - exact(Fraction(5, 6))*tail) / slope23 > ell_lo and
            (boundary[0] + allowance + exact(Fraction(14, 15))*tail) / slope12 < ell_hi,
            "near-best log-scale window")

    # Exact root shift is (W0-ell)/110. All three differences are strictly
    # decreasing since W0'=Theta0(a) and their leading slopes are positive.
    root_lo = ell_center
    root_hi = ell_center + tail/110
    root = root_lo.union(root_hi)
    mu = mu0 * root.exp()
    require(303936104837480 < mu < 303936104837485, "winning energy bracket")
    require(root > ell_lo and root < ell_hi, "root inside the log-scale window")

    ell = ell_lo.union(ell_hi)
    scale = mu0 * ell.exp()
    cutoff = (kk / scale)**2
    require(4300 < cutoff < 4400, "near-best proper-time window")
    ws = previous["exposure"](mass, scale, mu0, ell, tail)
    w0 = ell + arb(0).union(tail)
    theta_five = 1 + previous["flat_tail"](arb(5))
    gap = (arb("0.12").sqrt() - arb(2).sqrt()*exact(Fraction(6, 1000)))**2
    require(gap > arb("0.11419"), "low-angle uniform fermion gap")
    # The same upper bound controls the reference and every nearby tower.
    # Use the worst cutoff to preserve the exponential enclosure.
    fermion = 2*theta_five * (-(4300 - 5)*gap).exp() / (4300*gap)
    require(fermion < arb("1e-200"), "uniform low-angle fermion exposure")
    extra_beta = tuple(sum(n * row[k] for n, row in zip(WITNESS, scalar))
                       for k in range(3))

    def inverse_couplings(common_steps):
        return tuple(
            value - (exact(b)*ell + 6*ws + exact(extra + Fraction(common_steps, 6))*w0
                     + exact(Fraction(8, 3))*arb(0).union(fermion)) / (2*pi)
            for value, b, extra in zip(initial, sm_beta, extra_beta)
        )

    witness = inverse_couplings(0)
    require(all(26 < value < arb("26.10") for value in witness), "positive witness")
    require(all(value > arb("0.14") for value in inverse_couplings(37)),
            "37 common steps must leave all three couplings positive")
    require(all(value < 0 for value in inverse_couplings(38)),
            "38 common steps make all three inverse couplings negative")
    print("minimum energy (GeV):", mu.str(22))
    print("near-best witness inverses:", ", ".join(value.str(12) for value in witness))
    print("all near-best triples positive exactly for common steps 0..37")


def check_angle_bounds(scalar, family, prior, previous, pi):
    exact = prior["exact"]
    kk, mu0, mass = prior["KK"], prior["MATCHING_INPUT"], prior["MASS"]
    copies = prior["COPIES"]
    charge_moment = sum(c*w*q*q for q, c, w in family)
    extra_moment = sum(n*c*w*q*q for n, (q, c, w) in zip(WITNESS, family))
    moment = (8 + copies)*charge_moment + extra_moment
    winding_sum = 8 * (20*Fraction(3, 2) + 10*Fraction(5, 4))
    energy = exact(Fraction(3, 2)*moment*winding_sum) / (arb(5).sqrt()*pi**6)
    require(moment == 2142 and energy < 510, "quadratic Wilson energy upper bound")

    theta = 1 + previous["flat_tail"](arb(400))
    c = (kk // mu0)**2
    inverse_s = (kk // mass)**2
    for i, j in PAIRS:
        weights = [abs(row[i] - row[j])*q*q for row, (q, _, _) in zip(scalar, family)]
        fermion = 16*sum(weights)
        massless = sum(n*w for n, w in zip(WITNESS, weights))
        massive = copies*sum(weights)
        gauge = theta * exact((fermion + massless)*c + massive*inverse_s) / (2*pi)
        require(gauge < arb("1.4e28"), f"quadratic gauge bound for pair {i+1},{j+1}")
        print(f"gauge angle coefficient for {i+1},{j+1}:", gauge.str(16))
    print("quadratic Wilson energy coefficient upper bound:", energy.str(16))


def main():
    ctx.prec = 256
    ctx.threads = 1
    for name, digest in SOURCES.items():
        require(sha256((DIRECTORY / name).read_bytes()).hexdigest() == digest,
                f"source SHA-256 mismatch: {name}")
    previous = run_path(str(DIRECTORY / PREVIOUS))
    previous["main"]()
    prior = run_path(str(DIRECTORY / previous["WINDING_REPLAY"]))
    require((prior["KK"], prior["MATCHING_INPUT"], prior["COPIES"], prior["MASS"]) ==
            (2*10**16, 10**3, 9, 10**9), "fixed source inputs")
    exact = prior["exact"]
    family = prior["FAMILY"]
    sm = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    differences = 30*(sm[0] - sm[1]), 6*(sm[1] - sm[2])
    scalar = check_field_table(family, prior["gauge_indices"], differences)
    pi = arb.pi()
    inverse_sq = [1 / Fraction(g)**2 for g in ("0.467453", "0.63811", "1.0583")]
    initial = [4*pi*exact(x) for x in inverse_sq]
    offsets = inverse_sq[0] - inverse_sq[1], inverse_sq[1] - inverse_sq[2]
    boundary = [8*pi**2*exact(s) for s in offsets]
    ell_lo, ell_hi = 10 * arb(10).log(), 12 * arb(10).log()
    theta_tail = previous["flat_tail"](arb(400))
    tail = arb("1e-170")
    require(ell_hi*theta_tail < tail, "uniform massless KK exposure tail")
    require(theta_tail < arb("1e-172"), "derivative error too large")
    lattice = lattice_candidates(boundary, ell_lo, ell_hi, tail, exact, pi)
    ell_center = check_lattice(lattice, offsets, ell_lo, ell_hi, tail, theta_tail, exact, pi)
    check_positivity(ell_center, initial, boundary, sm, scalar, previous, prior, pi)
    check_angle_bounds(scalar, family, prior, previous, pi)


if __name__ == "__main__":
    main()
