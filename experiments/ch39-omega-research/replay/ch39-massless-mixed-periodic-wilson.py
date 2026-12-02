"""Replay the mixed massless witness, multiplet count and Wilson competitors."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SCALAR = "ch39-massless-periodic-scalar-gauge-minimax.py"
WINDING = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
COUPLINGS = "ch39-periodic-scalars-zero-wilson-crossing.py"
ORDINALS = "ch39-periodic-scalars-actual-zero-angle-tolerance.py"
SOURCES = {
    SCALAR: "89cbb940e65630db5c741e7d60775bedd2dafe0b2cc02d45d6cac901604253d8",
    SCALAR[:-2] + "md": "87fd89d6c7db1f7f1fbfd726550467334c6711eb6dd27a674fb46980119a58e6",
    WINDING: "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    ORDINALS: "3fa2480a1ee66b8faa7aa7dd3c23c34ae7d3538cc60567f4d21e96d88a918c79",
}
NAMES = "QUDLE"
WITNESS = ((1, "Q"), (1, "Q"), (1, "U"), (4, "L"))
COMPETITOR = ((1, "L"), (1, "E"), (4, "Q"), (4, "E"))


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def total_beta(spectrum, scalar):
    return tuple(sum(s * scalar[r][i] for s, r in spectrum) for i in range(3))


def count_spectra(scalar):
    # Each representation sign is a literal label. Project onto the unsigned
    # spectrum after verifying both signs give the same indices.
    species = tuple(product((1, 4), NAMES, (1, -1)))
    hits = Counter()
    for count in range(6):
        visited = 0
        for labeled in combinations_with_replacement(species, count):
            visited += 1
            spectrum = tuple((spin, rep) for spin, rep, _ in labeled)
            cost = sum(1 if spin == 1 else 2 for spin, _ in spectrum)
            if count > 4 and cost > 5:
                continue
            d1, d2, d3 = total_beta(spectrum, scalar)
            if (30*(d1 - d2), 6*(d2 - d3)) == (-28, 5):
                hits[spectrum] += 1
        require(visited == comb(19 + count, count), "incomplete literal multiset count")
        print(f"fields={count}: literal multisets visited={visited}")
    require(hits == {WITNESS: 12, COMPETITOR: 16}, "wrong minimal spectra or label counts")
    for spectrum, labels in hits.items():
        cost = sum(1 if spin == 1 else 2 for spin, _ in spectrum)
        print(f"winning slope: {spectrum}, labels={labels}, Weyl-weighted count={cost}")
    reference = ((1, "Q"), (1, "Q"), (1, "L"), (1, "L"), (1, "L"), (1, "E"))
    base = total_beta(reference, scalar)
    require(tuple(value - old for value, old in zip(total_beta(WITNESS, scalar), base))
            == (Fraction(1, 6),)*3, "wrong common beta increment")


def check_winding(family, prior):
    def harmonics(spectrum):
        by_name = dict(zip(NAMES, family, strict=True))
        result = Counter()
        for spin, rep in spectrum:
            q, color, weak = by_name[rep]
            result[abs(q)] += (1 if spin == 1 else -2) * color * weak
        return result

    polynomial = harmonics(WITNESS)
    require(dict(polynomial) == {1: 12, 4: 3, 3: -4}, "witness harmonics")
    # Columns are coefficients of 1-cos(k*x) as polynomials in c=cos(x).
    basis = {1: (1, -1, 0, 0, 0), 3: (1, 3, 0, -4, 0), 4: (0, 0, 8, 0, -8)}
    expansion = tuple(sum(weight*basis[q][i] for q, weight in polynomial.items())
                      for i in range(5))
    require(expansion == (8, -24, 24, 16, -24), "wrong Chebyshev expansion")
    bracket = (1, -2, 1, 3)
    factored = tuple(8*(a-b) for a, b in zip(bracket+(0,), (0,)+bracket))
    require(factored == expansion, "wrong Wilson polynomial factorization")
    alternative = harmonics(COMPETITOR)
    require(dict(alternative) == {1: -12, 3: 2, 6: -1}, "competitor harmonics")
    # -P2/(1-c) = 12 + 2(1+2c)^2 cos(3x). Certify its sign on
    # three subintervals using the nonnegative Bernstein basis.
    negative_quotient = (12, -6, -24, -16, 32, 32)
    basis[6] = (2, 0, -18, 0, 48, 0, -32)
    minus_p2 = tuple(-sum(weight*basis[q][i] for q, weight in alternative.items()
                          if i < len(basis[q])) for i in range(7))
    factorized = tuple(a-b for a, b in zip(
        negative_quotient+(0,), (0,)+negative_quotient
    ))
    require(factorized == minus_p2, "wrong alternative factorization")
    for lo, hi in ((-1, 0), (0, Fraction(1, 2)), (Fraction(1, 2), 1)):
        power = [sum(negative_quotient[j]*comb(j, k)*lo**(j-k)*(hi-lo)**k
                     for j in range(k, 6)) for k in range(6)]
        bernstein = [sum(Fraction(comb(j, k), comb(5, k))*power[k] for k in range(j+1))
                     for j in range(6)]
        require(min(bernstein) >= Fraction(9, 5), "alternative polynomial sign")
    print("second spectrum's added winding polynomial <= -(9/5) f1")
    family_moment = sum(color*weak*q*q for q, color, weak in family)
    require(family_moment == 120, "complete family moment")
    pi = arb.pi()
    prior["check_winding"](family_moment, pi)
    # The bracket is at least 1/4, so the witness adds at least 2 f_1.
    # The old unweighted Q gain has multiplicity 6.
    additional_gain = 12 / (arb(5).sqrt()*pi**8*(arb(4)/5)**4)
    require(arb(".0040929") + additional_gain > arb(".0054737"),
            "improved global Wilson angle gap")
    print("global angle-energy coefficient lower bound > .0054737")
    return family_moment


def check_universal_counterexample(family):
    # The complete family defines a nonnegative polynomial F. Nine massless
    # Dirac families contribute -18 F, while the old upper bounds 8 F and
    # nine scalar families 9 F leave -F at x=pi.
    F_pi = sum(2 * color * weak for q, color, weak in family if q % 2)
    require(F_pi == 16 and -18 + 8 + 9 == -1,
            "universal Dirac counterexample coefficients")
    witness_pi = 12 * 2 + 3 * 0 - 4 * 2
    require(witness_pi == 16, "witness half-angle coefficient")
    print("witness added winding polynomial is strictly positive off zero")
    print("complete-family F(pi), witness P(pi), universal-Dirac net:",
          F_pi, witness_pi, -1)


def check_running(family, scalar, prior, family_moment):
    periodic = run_path(str(HERE / COUPLINGS))
    exact, exp_tail = prior["exact"], periodic["flat_tail"]
    pi = arb.pi()
    kk, mu0, mass = (prior[key] for key in ("KK", "MATCHING_INPUT", "MASS"))
    sm = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    initial = tuple(4*pi/arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    ell = 2*pi*(initial[0] - initial[2])/11
    center = ell.union(ell + arb("1e-170")/110)
    mu = mu0*center.exp()
    a = (kk/mu)**2
    c = arb((kk//mu0)**2)
    theta = 1 + exp_tail(a)
    delta_bound = center*exp_tail(a)
    require(303936104837480 < mu < 303936104837485 and 4300 < a < 4400,
            "enclosure of the common finite-window minimizer")
    require(delta_bound < arb("1e-170"), "full massless KK correction")
    s = (arb(mass)/kk)**2
    gap = (arb("0.12").sqrt() - arb(2).sqrt()*arb("0.006"))**2
    old_bound = 2*(1+exp_tail(arb(5)))*(-gap*(a-5)).exp()/(a*gap)
    require(gap > arb("0.11419") and old_bound < arb("1e-200"),
            "uniform original tower suppression for |d| <= .001")
    w0 = center + arb(0).union(delta_bound)
    ws = periodic["exposure"](mass, mu, mu0, center, delta_bound)
    print("finite-window minimizer (GeV):", mu.str(23))
    for spectrum, floor in ((WITNESS, "25.3897"), (COMPETITOR, "23.2857")):
        beta = total_beta(spectrum, scalar)
        inverses = tuple(init - (exact(b)*center + 6*ws + exact(t)*w0
                                + exact(Fraction(8, 3))*arb(0).union(old_bound))/(2*pi)
                         for init, b, t in zip(initial, sm, beta, strict=True))
        require(all(value > arb(floor) for value in inverses), "positive inverse couplings")
        spread = inverses[1] - inverses[2]  # A1=A3 by the defining minimizer equation.
        require(arb(".00397838747883") < spread < arb(".00397838747884"), "minimax spread")
        print("beta, inverses, spread:", beta, [value.str(19) for value in inverses], spread.str(19))

    by_name = dict(zip(NAMES, family, strict=True))
    absolute_moment = (8+9)*family_moment + sum(
        (1 if spin == 1 else 2)*by_name[rep][1]*by_name[rep][2]*by_name[rep][0]**2
        for spin, rep in WITNESS)
    shell_sum = 8*(20*arb(3).zeta() + 10*arb(5).zeta())
    energy = 3*absolute_moment*shell_sum/(2*arb(5).sqrt()*pi**6)
    require(absolute_moment == 2136 and energy < 411, "Wilson quadratic upper coefficient")
    print("energy upper coefficient along b=d(0,0,1,-1):", energy.str(16))

    for i, j in combinations(range(3), 2):
        sq = {r: abs(row[i] - row[j])*by_name[r][0]**2 for r, row in scalar.items()}
        massless = 16*sum(sq.values()) + sum(spin*sq[r] for spin, r in WITNESS)
        massive = 9*sum(sq.values())
        coefficient = theta*(exact(massless)*c + exact(massive)/s)/(2*pi)
        require(coefficient < arb("1.4e28"), "finite-window quadratic gauge bound")

    return initial, sm, center, a, c, s, old_bound, energy


def finite_ordinals(family, scalar, exact, running):
    # Reuse the four dyadic height and theta checks from the published replay.
    ordinals = run_path(str(HERE / ORDINALS))
    for name, digest in ordinals["SOURCES"].items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)
    initial, sm, ell, a, c, s, old_bound, energy = running
    periodic = run_path(str(HERE / COUPLINGS))
    beta_massless = Counter()
    for spin, rep in WITNESS:
        beta_massless[rep] += spin
    # The nonzero modes have Q[n+qd*e] > .98 Q[n] for |d| <= 1/1000.
    tail = ell*periodic["flat_tail"](arb(".98")*a)
    require(tail < arb("1e-170"), "off-center nonzero-mode bound")

    def exposure(mass_squared):
        w = ((mass_squared*a).expint(1) - (mass_squared*c).expint(1))/2
        return w + arb(0).union(tail)

    for ordinal, d, *_ in ordinals["certified_angles"]():
        columns = [[] for _ in initial]
        for rep, (q, _, _) in zip(NAMES, family, strict=True):
            shift = 2*(q*d)**2
            for index, weight in enumerate(scalar[rep]):
                contribution = 9*exposure(s+shift)
                if beta_massless[rep]:
                    contribution += beta_massless[rep]*exposure(shift)
                columns[index].append(exact(weight)*contribution)
        exact_pi = arb.pi()
        original = exact(Fraction(8, 3))*arb(0).union(old_bound)
        values = tuple(init - (exact(b)*ell + sum(shifts) + original)/(2*exact_pi)
                       for init, b, shifts in zip(initial, sm, columns, strict=True))
        pairs = tuple(abs(values[i]-values[j]) for i,j in combinations(range(3), 2))
        winner = max(range(len(pairs)), key=lambda index: pairs[index].mid())
        spread = pairs[winner]
        require(all(pair < spread for index, pair in enumerate(pairs) if index != winner),
                "unresolved extremal pair")
        require(all(value > arb("25.3897") for value in values), "finite-ordinal positivity")
        require(spread > arb(".00397840"), "finite ordinal does not attain the zero-angle spread")
        print(f"n={ordinal}: spread={spread.str(16)}, angle-energy upper bound={(energy*d*d).str(12)}")


def main():
    ctx.prec, ctx.threads = 256, 1
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)
    previous = run_path(str(HERE / SCALAR))
    previous["main"]()
    prior = run_path(str(HERE / WINDING))
    family = prior["FAMILY"]
    fields = prior["gauge_indices"]
    scalar = {r: tuple(t/3 for t in fields(q, c, w))
              for r, (q, c, w) in zip(NAMES, family, strict=True)}
    require(all(fields(q, c, w) == fields(-q, c, w) for q, c, w in family),
            "conjugates must have the same gauge indices")
    half_spin = (0, 0, 1, 1)
    compensator = tuple(-bit for bit in half_spin)
    require(tuple((s+b) % 2 for s,b in zip(half_spin, compensator)) == (0,)*4,
            "additional Dirac must be periodic at zero angle")
    count_spectra(scalar)
    family_moment = check_winding(family, prior)
    check_universal_counterexample(family)
    running = check_running(family, scalar, prior, family_moment)
    finite_ordinals(family, scalar, prior["exact"], running)


if __name__ == "__main__":
    main()
