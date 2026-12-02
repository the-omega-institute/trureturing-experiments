"""Verify the lattice witnesses and finite proper-time zero-angle bounds."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SCALAR_REPLAY = "ch39-periodic-scalars-zero-wilson-crossing.py"
SOURCES = {
    SCALAR_REPLAY:
        "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-periodic-scalars-zero-wilson-crossing.md":
        "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py":
        "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    "ch39-small-wilson-angle-excludes-all-common-matching-windows.md":
        "7b001ea9acfdfc5a315cf0400b5eaa997287f0f4a2ea8593ef70d2607669ca62",
    "ch39-periodic-scalars-million-height-prefix.md":
        "4b2c05daf654c2fdf97aa36256d2f949498fa8fb7900fb2c502fbf32e4d0bc55",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
}
CENTER_COUPLINGS = ("0.467453", "0.63811", "1.0583")
STANDARD_BETA = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def difference_coordinates(beta):
    return 30 * (beta[0] - beta[1]), 6 * (beta[1] - beta[2])


def check_lattice_witnesses(family_source):
    rows = family_source["FAMILY"]
    gauge_indices = family_source["gauge_indices"]
    indices = [gauge_indices(*row) for row in rows]
    scalar = [difference_coordinates(tuple(index / 3 for index in rep)) for rep in indices]
    require(scalar == [(-14, 1), (8, -1), (2, -1), (-2, 1), (6, 0)], "scalar field table")
    # H is integral in each witness, computed from actual color and weak weights.
    for (charge, color, weak), (t1, t2, t3), (i, j) in zip(rows, indices, scalar):
        colors = (Fraction(0),)
        if color == 3:
            sign = 1 if charge == 1 else -1
            colors = tuple(sign * Fraction(weight, 3) for weight in (1, 1, -2))
        weak_weights = (Fraction(1, 2), Fraction(-1, 2)) if weak == 2 else (Fraction(0),)
        weights = [Fraction(charge, 6) + c + w for c in colors for w in weak_weights]
        require(all(weight.denominator == 1 for weight in weights), "quotient weights")
        require(sum(weight**2 for weight in weights) - 2*t2 - 2*t3 == (i + 2*j)/6,
                "cocharacter trace identity")
        require(j == 2*t2 - 2*t3 and t1 == color * weak * Fraction(charge**2, 60),
                "quadratic index identities")
    require(tuple(map(sum, zip(*scalar))) == (0, 0), "nonnegative witness for inverse generators")
    q, _, _, lepton, e = scalar
    require(lepton == (-2, 1) and e == (6, 0), "basis for the entire scalar lattice")
    baseline = difference_coordinates(STANDARD_BETA)
    require(baseline == (218, 23), "SM coordinates")
    require(tuple(b + 4*(u + v) for b, u, v in zip(baseline, q, e)) == (186, 27),
            "one Dirac Q plus one Dirac E")
    require(tuple(b + 8*d for b, d in zip(baseline, lepton)) == (202, 31),
            "two Dirac lepton doublets")
    print("scalar lattice witness coordinates:", [tuple(map(int, pair)) for pair in scalar])
    return indices


def massless_minimum(d12, d23, pi, ell_min, ell_max, tail):
    tol = arb("0.175")
    a, b = 60*pi*d12, 12*pi*d23
    # If both coordinate residuals are at most tol, bound the two integer slopes.
    i_lo = (a - 60*pi*tol) / (ell_max + tail)
    i_hi = (a + 60*pi*tol + 218*tail) / ell_min
    j_lo = (b - 12*pi*tol) / (ell_max + tail)
    j_hi = (b + 12*pi*tol + 23*tail) / ell_min
    require(i_lo > 180 and i_hi < 220 and j_lo > 26 and j_hi < 33,
            "complete bounds from the two original residuals")
    candidates = [(i, j) for i in range(181, 220) for j in range(27, 33)
                  if (j - 23) % 4 == 0 and (i - 218 + 2*(j - 23)) % 24 == 0]
    require(candidates == [(186, 27), (202, 31), (210, 27)], "all surviving lattice points")

    for i, j in candidates:
        p, q = arb(i)/30, arb(j)/6
        root = 2*pi*(d12 + d23)/(p + q)
        straight_spread = abs((p*d23 - q*d12)/(p + q))
        require(ell_min < root < ell_max, "the two straight-line extreme branches meet in-window")
        # Each pairwise difference changes by less than 10^-170 at all ell.
        correction = arb(abs(i-218))/30 + arb(abs(j-23))/6
        require(correction * tail / (2*pi) < arb("1e-170"), "uniform spread perturbation")
        print(f"  {(i, j)} zero-mode minimax:", straight_spread.str(22))
        if (i, j) != (186, 27):
            require(straight_spread > arb("0.4557"), "separation from the winning point")
            continue

        p_increment, q_increment = arb(i-218)/30, arb(j-23)/6
        root_margin = abs((p_increment+q_increment) * tail / (p+q))
        root_low = root - root_margin
        root_high = root + root_margin
        require(ell_min < root_low and root_high < ell_max, "finite proper-time root window")
        root_ball = root_low.union(root_high)
        eta_ball = arb(0).union(tail)
        x = d12 - (p*root_ball + p_increment*eta_ball)/(2*pi)
        y = d23 - (q*root_ball + q_increment*eta_ball)/(2*pi)
        require(x < 0 < y, "branches attaining the spread and fixing its minimum")
        require(arb("0.17439866617181818") < y < arb("0.17439866617181820"),
                "full finite-window strictly positive minimum")
        print("  full minimum spread:", y.str(23))
        print("  energy for full minimum (GeV):", (1000 * root_ball.exp()).str(23))


def check_matching_witnesses(d12, d23, color_initial, pi, mu0, kk, ell_min,
                             ell_max, tail, old_tail, scalar_source, indices):
    # Both matching witnesses point along the same ray as eight scalar doublets.
    p = arb(2)/5
    ell = 2*pi*(d12 + p*d23)/(arb(44)/5)
    mu = mu0 * ell.exp()
    need_doublets = 6*(2*pi*d23 - (arb(23)/6)*ell)
    require(ell_min < ell < ell_max and 50017863218931 < mu < 50017863218932,
            "the source crossing scale is in the physical window")
    require(arb("173.8524560612") < need_doublets < arb("173.8524560613"),
            "reuse the public required total exposure")
    exposure = scalar_source["exposure"]
    require(exposure(arb("13673.79465"), mu, mu0, ell, tail) > need_doublets/8
            > exposure(arb("13673.79467"), mu, mu0, ell, tail), "two Dirac L mass bracket")
    require(indices[3][2] == 0, "the two L multiplets do not discount color")
    color = color_initial + (7*ell - arb(8)/3*arb(0).union(old_tail))/(2*pi)
    require(arb("38.66617") < color < arb("38.66619"), "positive exact Dirac-L common value")
    print("  two Dirac L exact matching scale (GeV):", mu.str(23))
    print("  two Dirac L positive common inverse coupling:", color.str(19))

    # The source Poisson second-derivative bound controls pairwise differences.
    charges = (1, -4, 2, -3, 6)
    pairs = ((0, 1), (1, 2), (0, 2))
    coefficients = [
        sum(Fraction(16, 3)*q*q*abs(t[i]-t[j]) for q, t in zip(charges, indices))
        + 24*abs(indices[3][i]-indices[3][j])
        for i, j in pairs
    ]
    require(max(coefficients) == Fraction(1048, 5), "maximum pairwise winding coefficient")
    lower, upper = (kk/mu)**2, arb(kk//mu0)**2
    flat_theta = 1 + scalar_source["flat_tail"](lower)
    radius = arb("1e-16")
    spread_bound = (arb(1048)/5)*(upper-lower)*flat_theta*radius**2/(2*pi)
    require(spread_bound < arb("0.000134"), "strict finite angular tolerance")
    gap = arb("0.11")
    require((arb("0.12").sqrt()-6*arb(2).sqrt()*radius)**2 > gap, "old towers stay gapped")
    old_near = 2*(1 + scalar_source["flat_tail"](arb(5))) * (-(lower-5)*gap).exp() / (lower*gap)
    require(old_near < arb("1e-7000"), "old tower near-zero exposure")
    color_lower = color_initial + (7*ell - arb(8)/3*old_near)/(2*pi)
    require(color_lower - spread_bound > arb("38.666"), "positive near-zero inverse couplings")
    print("  two Dirac L angular tolerance spread bound:", spread_bound.str(13))

    # The shared clock prefix gives |d| > 1.28e-7 for every ordinal below 10^6.
    # In the low-angle band, the zero lattice momentum has squared physical
    # mass m^2 + 18 M_KK^2 d^2, and the other momenta still give a uniform tail.
    min_d, max_d = arb("1.28e-7"), arb("0.001")
    require((1 - 3*arb(2).sqrt()*max_d)**2 > arb("0.99"), "shifted L momentum tail")
    shifted_tail = ell * scalar_source["flat_tail"](arb("0.99")*lower)
    light_mass = (arb("13673.79465")**2 + 18*(kk*min_d)**2).sqrt()
    shifted_exposure = exposure(light_mass, mu, mu0, ell, shifted_tail)
    old_gap = (arb("0.12").sqrt()-6*arb(2).sqrt()*max_d)**2
    old_prefix = 2*(1 + scalar_source["flat_tail"](arb(5))) * (-(lower-5)*old_gap).exp()
    old_prefix /= lower*old_gap
    old_difference_weight = sum(Fraction(4, 3)*abs(t2-t3) for _, t2, t3 in indices)
    d23_lower = (arb(4)/3*(need_doublets/8 - shifted_exposure)
                 - arb(old_difference_weight.numerator)
                 / old_difference_weight.denominator * old_prefix) / (2*pi)
    require(d23_lower > arb("2.88"), "million-height low-angle exclusion for two Dirac L")
    print("  two Dirac L low-angle prefix lower bound for A2-A3:", d23_lower.str(15))

    # Doubling Q+E scales its negative Δi and positive Δj by the same factor.
    ell = (60*pi*d12 + 8*(12*pi*d23))/402
    mu = mu0 * ell.exp()
    need = (12*pi*d23 - 23*ell)/8
    require(ell_min < ell < ell_max and 669943233741440 < mu < 669943233741441,
            "tunable Q+E crossing scale")
    require(need > 0 and need < ell, "attainable exposure with positive mass")
    require(exposure(300_000_000, mu, mu0, ell, tail) > need
            > exposure(400_000_000, mu, mu0, ell, tail), "doubled Q+E mass bracket")
    require(need*2 - ell > 1, "one Q+E pair lacks enough common exposure for exact matching")
    color = color_initial + (7*ell - arb(8)/3*(need + arb(0).union(old_tail)))/(2*pi)
    require(arb("35.50001") < color < arb("35.50003"), "positive exact doubled Q+E common value")
    print("  two Dirac Q and two Dirac E exact matching scale (GeV):", mu.str(23))
    print("  common exposure of each field:", need.str(23))


def main():
    ctx.prec = 256
    ctx.threads = 1
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"source mismatch: {name}")
    scalar_source = run_path(str(HERE / SCALAR_REPLAY))
    family_source = run_path(str(HERE / scalar_source["WINDING_REPLAY"]))
    indices = check_lattice_witnesses(family_source)
    kk, mu0 = family_source["KK"], family_source["MATCHING_INPUT"]
    require((kk, mu0) == (2*10**16, 10**3), "fixed KK and input scales")
    ell_min, ell_max = arb(10**10).log(), arb(10**12).log()
    cutoff = arb(kk // 10**15)**2
    flat_tail = scalar_source["flat_tail"]
    tail = ell_max * flat_tail(cutoff)
    require(tail < arb("1e-170"), "full periodic KK exposure bound")
    gap = arb("0.12")
    old_tail = 2*(1 + flat_tail(arb(5))) * (-(cutoff-5)*gap).exp() / (cutoff*gap)
    require(old_tail < arb("1.15e-22"), "original common massive tower exposure")
    pi = arb.pi()
    a1, a2, a3 = [4*pi/arb(g)**2 for g in CENTER_COUPLINGS]
    d12, d23 = a1-a2, a2-a3
    print("uniform new KK / old common exposure bounds:", tail.str(9), old_tail.str(9))
    massless_minimum(d12, d23, pi, ell_min, ell_max, tail)
    check_matching_witnesses(d12, d23, a3, pi, mu0, kk, ell_min, ell_max,
                             tail, old_tail, scalar_source, indices)


if __name__ == "__main__":
    main()
