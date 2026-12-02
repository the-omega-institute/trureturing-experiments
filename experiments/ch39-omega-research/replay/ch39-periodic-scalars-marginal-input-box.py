"""Certify the one-loop scalar crossings over the Table 2 marginal box."""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


HERE = Path(__file__).resolve().parent
MINIMAX = "ch39-massless-periodic-scalar-gauge-minimax.py"
RANK_FIVE = "ch39-rank-five-input-box-two-doublets.py"
SOURCES = {
    MINIMAX: "89cbb940e65630db5c741e7d60775bedd2dafe0b2cc02d45d6cac901604253d8",
    RANK_FIVE: "a6740e7dbf88897d21442e00e5025972bf1b53f5708dffa24fed1756c91c85b6",
}
CENTER = tuple(map(Fraction, ("0.467453", "0.63811", "1.0583")))
WIDTH = tuple(map(Fraction, ("0.000027", "0.00003", "0.0030")))
BOX = tuple((g - w, g + w) for g, w in zip(CENTER, WIDTH))
SM = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
BASE = (218, 23)
SIX = (190, 28)
SEVEN = (204, 30)
TOLERANCE = "0.001"


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def exact(value):
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def inside(value, low, high, description):
    require(arb(low) < value < arb(high), f"{description}: {value}")


def slopes(pair):
    return Fraction(pair[0], 30), Fraction(pair[1], 6)


def offsets(couplings):
    r1, r2, r3 = (g**-2 for g in couplings)
    return r1 - r2, r2 - r3


def show(*values):
    print(*(value.str(25) if isinstance(value, arb) else value for value in values))


def screen_lattice(corners, ell_lo, ell_hi, tail, theta_tail, factor, pi):
    axes = tuple(zip(*(offsets(g) for g in corners.values())))
    candidate_ranges = []
    for k, base, values, low, high in zip((30, 6), BASE, axes, (182, 27), (218, 32)):
        allowance = 2*pi*arb("0.006")
        lo = k * (factor*exact(min(values)) - allowance) / (ell_hi + tail)
        hi = k * (factor*exact(max(values)) + allowance + exact(Fraction(base, k))*tail) / ell_lo
        require(0 < lo and low - 1 < lo < low and high < hi < high + 1,
                "integer screening bounds")
        candidate_ranges.append(range(low, high + 1))
        show("integer screening", lo, hi)

    candidates = [pair for pair in product(*candidate_ranges) if (pair[0] + 2*pair[1]) % 6 == 0]
    require(len(candidates) == 38, "congruence count")
    contenders = []
    nearest_excluded = []
    for pair in candidates:
        p, q = slopes(pair)
        u, v = (k - base for k, base in zip((p, q), slopes(BASE)))
        require(exact(p) + exact(min(u, 0))*theta_tail > 0 and
                exact(q) + exact(min(v, 0))*theta_tail > 0, "strict difference slopes")
        shift = exact(abs(u + v)/(p + q)) * tail
        for g in (corners["+--"], corners["--+"]):
            no_tail_ell = factor*exact(sum(offsets(g))/(p + q))
            require(ell_lo < no_tail_ell - shift and no_tail_ell + shift < ell_hi,
                    f"entire box crossing is interior for {pair}")

        def signed_at(g):
            r12, r23 = offsets(g)
            return 4*pi*exact((q*r12 - p*r23)/(p + q))

        shift = (exact(abs(u))*tail + exact(p)*shift)/(2*pi)
        require(shift < arb("1e-168"), "signed residual tail")
        error = arb("-1e-168").union(arb("1e-168"))
        lo = signed_at(corners["+-+"]) + error
        hi = signed_at(corners["-+-"]) + error
        show(pair, "signed extrema", lo, hi)
        if lo < 0 < hi:
            contenders.append(pair)
        else:
            gap = lo if lo > 0 else -hi
            require(gap > arb(TOLERANCE), f"unclassified lattice point {pair}")
            nearest_excluded.append((pair, gap))

    require(set(contenders) == {SIX, SEVEN}, "full box classification")
    for pair, gap in nearest_excluded:
        if pair == (218, 32):
            inside(gap, "0.00595182", "0.00595183", "nearest excluded slope")
        else:
            require(gap > arb("0.00595183"), f"nearest excluded bound {pair}")


def crossing(couplings, pair, tail, factor):
    r12 = offsets((*couplings, CENTER[2]))[0]
    p, q = slopes(pair)
    u, v = (k - base for k, base in zip((p, q), slopes(BASE)))
    no_tail_ell = factor*exact(r12/p)
    ell = no_tail_ell - exact(u/p)*arb(0).union(tail)
    r3 = exact(couplings[1]**-2) - (exact(q)*ell + exact(v)*arb(0).union(tail))/factor
    require(r3 > 0, "positive strong boundary inverse square")
    return ell, 1/r3.sqrt(), 1000*ell.exp()


def absolute_coupling(g, ell, mu, beta_extra, tail, prior, previous, pi):
    a = (prior["KK"]/mu)**2
    ws = previous["exposure"](prior["MASS"], mu, 1000, ell, tail)
    w0 = ell + arb(0).union(tail)
    theta_five = 1 + previous["flat_tail"](arb(5))
    near_gap = (arb("0.12").sqrt() - exact(Fraction(6, 1000))*arb(2).sqrt())**2
    wh = 2*theta_five*(-(a - 5)*near_gap).exp()/(a*near_gap)
    require(wh < arb("1e-200"), "uniform original-tower exposure near zero")
    first = 4*pi*exact(g**-2)
    return first - (exact(SM[0])*ell + exact(beta_extra)*w0 + 6*ws
                    + exact(Fraction(8, 3))*arb(0).union(wh))/(2*pi)


def check_graphs(ell_lo, ell_hi, tail, factor, prior, previous, scalar, pi):
    limits = {
        SIX: ("1.05750646", "1.05844272", "26.42666", "26.44561", "26.07", "26.13"),
        SEVEN: ("1.05557147", "1.05650121", "24.61307", "24.63072", "28.63", "28.68"),
    }
    for pair, counts in ((SIX, (2, 0, 0, 3, 1)), (SEVEN, (0, 0, 0, 7, 0))):
        extras = tuple(sum(n*row[k] for n, row in zip(counts, scalar)) for k in range(3))
        total = tuple(base + add for base, add in zip(SM, extras))
        require((30*(total[0] - total[1]), 6*(total[1] - total[2])) == pair,
                f"field table realizes {pair}")
        p, _ = slopes(pair)
        u = p - slopes(BASE)[0]
        b_min = factor*exact(offsets((BOX[0][1], BOX[1][0], CENTER[2]))[0])
        b_max = factor*exact(offsets((BOX[0][0], BOX[1][1], CENTER[2]))[0])
        endpoint_error = exact(abs(u))*tail
        require(exact(p)*ell_lo + endpoint_error < b_min and
                b_max < exact(p)*ell_hi - endpoint_error,
                f"electroweak equation brackets every input for {pair}")
        lo, g3_lo, _ = crossing((BOX[0][1], BOX[1][0]), pair, tail, factor)
        hi, g3_hi, _ = crossing((BOX[0][0], BOX[1][1]), pair, tail, factor)
        g_min, g_max, ell_min, ell_max, alpha_min, alpha_max = limits[pair]
        require(exact(BOX[2][0]) < arb(g_min) < g3_lo < g3_hi < arb(g_max) < exact(BOX[2][1]),
                f"entire matching graph inside strong interval {pair}")
        require(arb(ell_min) < lo < hi < arb(ell_max), f"full graph energy for {pair}")
        full_ell = lo.union(hi)
        full_mu = 1000*full_ell.exp()
        # A1 decreases with ell and g1, so enclose its extrema separately
        # instead of feeding dependency-heavy interval arguments into E1.
        low_alpha = absolute_coupling(BOX[0][1], hi, 1000*hi.exp(),
                                      extras[0], tail, prior, previous, pi)
        high_alpha = absolute_coupling(BOX[0][0], lo, 1000*lo.exp(),
                                       extras[0], tail, prior, previous, pi)
        require(arb(alpha_min) < low_alpha < high_alpha < arb(alpha_max),
                f"positive common inverse coupling on graph {pair}: {low_alpha}, {high_alpha}")
        show(pair, "g3 endpoints", g3_lo, g3_hi, "energy range", full_mu,
             "inverse enclosure", low_alpha, high_alpha)
        if pair == SIX:
            ell, g3, mu = crossing(CENTER[:2], pair, tail, factor)
            inside(ell, "26.43613644863418", "26.43613644863420", "central electroweak log")
            inside(g3, "1.057974273263310028516", "1.057974273263310028519", "unique strong input")
            inside(mu, "302738867861491", "302738867861495", "matching scale")
            common = absolute_coupling(CENTER[0], ell, mu, extras[0], tail, prior, previous, pi)
            inside(common, "26.09", "26.11", "central electroweak common inverse")
            show("center g1,g2: ell, g3, mu, A, alpha, gU, signed pull",
                 ell, g3, mu, common, 1/common, (4*pi/common).sqrt(),
                 (g3 - exact(CENTER[2]))/exact(WIDTH[2]))


def check_doublets(corners, tail, theta_tail, rank, factor, prior, previous, pi):
    def target(g):
        r12, r23 = offsets(g)
        t = (5*r12 + 2*r23)/44
        x = 6*r23 - 23*t
        old_v = sum(c/g_i**2 for c, g_i in zip(rank["W_COEFF"], g))
        require(x == 2*old_v, "X=4V exact normalization")
        return factor*exact(t), factor*exact(x)

    require(30 + 7*theta_tail < 132, "capacity excess decreases with B23")
    for label, g in (*corners.items(), ("000", CENTER)):
        ell, x = target(g)
        inside(ell, "24.6114", "24.6598", f"doublet window {label}")
        inside(x, "171.61", "176.08", f"required exposure {label}")
        h0 = 7*ell - x
        h = h0 + 7*arb(0).union(tail)
        predicted_positive = label.endswith("-")
        require(h > 0 if predicted_positive else h < 0, f"capacity sign {label}")
        show(label, "ell, X, 7ell-X", ell, x, h0)

    ell_low, _ = target(corners["+--"])
    ell_high, _ = target(corners["-++"])
    _, x_low = target(corners["-+-"])
    _, x_high = target(corners["+-+"])
    require(6*(ell_high + tail) < x_low and 8*ell_low > x_high,
            "minimum in the identical-doublet class is seven or eight")
    mu_low = 1000*ell_low.exp()
    a_low = (prior["KK"]/(1000*ell_high.exp()))**2
    inside(a_low, 150000, 170000, "doublet proper-time lower endpoint")
    doublet_tail = ell_high*previous["flat_tail"](a_low)
    require(doublet_tail < arb("1e-65000"), "doublet full-window KK tail")
    max_ell, max_x = target(corners["-+-"])
    max_h = 7*(max_ell + doublet_tail) - max_x
    inside(max_h, "0.74704", "0.74705", "maximum seven-copy excess")
    # The missing exposure increases with ell and already exceeds max_h at 500 GeV.
    exposure = previous["exposure"]
    require(7*(ell_low - exposure(500, mu_low, 1000, ell_low, doublet_tail)) > max_h,
            "all common masses for seven are below 500 GeV")
    mu = 1000*max_ell.exp()
    require(7*exposure(474, mu, 1000, max_ell, doublet_tail) > max_x >
            7*exposure(475, mu, 1000, max_ell, doublet_tail), "corner mass bracket")
    ws_min = exposure(prior["MASS"], mu_low, 1000, ell_low, doublet_tail)
    ws_max = exposure(prior["MASS"], 1000*ell_high.exp(), 1000, ell_high, doublet_tail)
    theta_five = 1 + previous["flat_tail"](arb(5))
    wh = 2*theta_five*(-(a_low - 5)*arb("0.12")).exp()/(a_low*arb("0.12"))
    require(wh < arb("1e-7800"), "doublet heavy-tower bound")
    a_common_lo = 4*pi*exact(BOX[2][1]**-2) + (7*ell_low - 6*ws_max - exact(Fraction(8, 3))*wh)/(2*pi)
    a_common_hi = 4*pi*exact(BOX[2][0]**-2) + (7*ell_high - 6*ws_min)/(2*pi)
    require(arb("28.49") < a_common_lo < a_common_hi < arb("28.8"), f"positive doublet common value: {a_common_lo}, {a_common_hi}")
    show("seven feasible masses [0,500) GeV; -+- corner (474,475) GeV",
         "common inverse enclosure", a_common_lo, a_common_hi)


def main():
    for name, digest in SOURCES.items():
        require(sha256((HERE/name).read_bytes()).hexdigest() == digest, f"source digest {name}")
    rank = run_path(str(HERE/RANK_FIVE))
    require((CENTER, WIDTH) == (rank["GC"], rank["WIDTH"]), "Table 2 marginal inputs")
    minimax = run_path(str(HERE/MINIMAX))
    minimax["main"]()
    ctx.prec, ctx.threads = 256, 1
    previous = run_path(str(HERE/minimax["PREVIOUS"]))
    prior = run_path(str(HERE/previous["WINDING_REPLAY"]))
    scalar = minimax["check_field_table"](prior["FAMILY"], prior["gauge_indices"], BASE)
    pi = arb.pi()
    factor = 8*pi**2
    ell_lo, ell_hi = 10*arb(10).log(), 12*arb(10).log()
    theta_tail = previous["flat_tail"](arb(400))
    tail = arb("1e-170")
    require(ell_hi*theta_tail < tail, "full-window theta tail")
    corners = dict(zip(("".join(s) for s in product("-+", repeat=3)), product(*BOX)))
    screen_lattice(corners, ell_lo, ell_hi, tail, theta_tail, factor, pi)
    check_graphs(ell_lo, ell_hi, tail, factor, prior, previous, scalar, pi)
    check_doublets(corners, tail, theta_tail, rank, factor, prior, previous, pi)


if __name__ == "__main__":
    main()
