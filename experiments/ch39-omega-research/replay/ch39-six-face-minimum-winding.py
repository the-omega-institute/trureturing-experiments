"""Certify the first shared integer-winding window for each fixed zero pair."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
# Ordinal, native integer lift, outer dyadic endpoints, signed residual bounds.
ZEROS = (
    (991831665, 3269801, ("369001755.9375", "369001755.953125"),
     ("9.1835922872e-8", "9.1835922875e-8")),
    (1939980794, 6164177, ("695636259.5", "695636259.515625"),
     ("-9.1908832980e-8", "-9.1908832976e-8")),
    (1665780304, 5336817, ("602267490.9375", "602267490.953125"),
     ("-9.3379535541e-8", "-9.3379535538e-8")),
    (2852211511, 8877903, ("1001884150.15625", "1001884150.1875"),
     ("9.3415232594e-8", "9.3415232597e-8")),
)
# In each pair, the first ordinal limits entry and the second limits exit.
WINDOWS = (
    ("pure gauge", 259182, 259330, 5440173, "0.0000023", 259256, "0.00041"),
    ("top input", 254897, 255148, 5352446, "0.0000013", 255022, "0.00071"),
)


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def certified_residuals():
    arithmetic = run_path(str(HERE / "ch39-two-fixed-mass-actual-zeros.py"))
    hardy_sign = arithmetic["hardy_sign"]
    theta724, theta804 = ((1 - arb(s)/1734).acos() for s in (724, 804))
    v = (theta804 - theta724)/(2*arb.pi())
    residuals = []
    for n, lift, endpoints, limits in ZEROS:
        left, right = map(arb, endpoints)
        require(left.is_exact() and right.is_exact(), f"outer dyadics for {n}")
        with ctx.workprec(128):
            counts = tuple(x.zeta_nzeros() for x in (left, right))
            require(all(x.is_exact() for x in counts), f"exact count endpoints for {n}")
            count = tuple(int(x.unique_fmpz()) for x in counts)
            require(count == (n - 1, n), f"total critical-strip counts for {n}")
            signs = tuple(map(hardy_sign, (left, right)))
            require(signs[0] == -signs[1], f"outer Hardy sign change for {n}")
            for _ in range(64):
                midpoint = (left + right)/2
                require(midpoint.is_exact(), f"dyadic bisection for {n}")
                if hardy_sign(midpoint) == signs[0]:
                    left = midpoint
                else:
                    right = midpoint
            require(right - left <= arb(2)**-69, f"isolating width for {n}")

        d = lift - v*left.union(right)
        low, high = map(arb, limits)
        require(low < d < high and abs(d) < arb(1)/2, f"signed nearest lift for {n}: {d.str(21)}")
        residuals.append(d)
        print(f"n={n} N={count} Hardy signs={signs} m={lift} d={d.str(21)}")
    return residuals


def six_face_coefficient(flavor):
    geom = flavor["geom"]
    lengths = {(i, j): s for i, j, s, _ in geom["edges"]}
    pole = (17, 17, 17)
    signs = (1, 1, -1)
    products = Counter()
    for i, j, k in combinations(range(19), 3):
        edges = ((i, j), (j, k), (i, k))
        sides = tuple(lengths.get(edge) for edge in edges)
        if set(sides) != {32, 724, 804}:
            continue
        orientation = signs[sides.index(724)]
        require(signs[sides.index(804)] == -orientation, "clock difference exponents")
        factors = []
        for (a, b), sign in zip(edges, signs, strict=True):
            x, y = geom["sites"][a], geom["sites"][b]
            dot = geom["dot"]
            real = geom["R"] + dot(pole, x) + dot(x, y) + dot(y, pole)
            imag = -orientation*sign*geom["det"](pole, x, y)
            factors.append((real, imag))
        products[tuple(sorted(factors))] += 1

    conjugates = Counter({
        tuple(sorted((real, -imag) for real, imag in factors)): multiplicity
        for factors, multiplicity in products.items()
    })
    require(sum(products.values()) == 6 and products == conjugates, "exact six-face pairing")
    a, b = [flavor["singlet_at"]({724: z, 804: acb(1)})[1]
            for z in (acb(1), acb(0, 1))]
    require(0 < a < arb(".999") and b.contains(0), "six-face amplitude")
    return a


def certify_derivatives(cp, data, polys):
    probabilities = cp["two"]["probabilities"]
    for i in range(512):
        left, right = (arb(j)/256 - 1 for j in (i, i + 1))
        derivative = probabilities(left.union(right), data)[0][1]
        require(arb("-.000914") < derivative < arb("-.000911"), "U derivative")

    for i in range(128):
        left, right = (arb(".987") + arb(".012")*j/128 for j in (i, i + 1))
        derivative = cp["cp_value"](left.union(right), polys, True)[1]
        require(arb("-.0051") < derivative < arb("-.0011"), "J derivative")


def verify():
    ctx.prec, ctx.cap = 384, 3
    residuals = certified_residuals()

    cp = run_path(str(HERE / "ch39-cp-ensemble-test.py"))
    ctx.prec, ctx.cap = 384, 3
    flavor = cp["flavor"]
    amplitude = six_face_coefficient(flavor)
    data = cp["two"]["spectral_data"]()
    matrix = flavor["reference_matrix"]()
    polys = cp["cp_data"](data, matrix)
    phase, reference = flavor["singlet"](11661)

    def readings(c):
        return cp["two"]["probabilities"](c, data)[0][0], cp["cp_value"](c, polys)

    targets = readings(reference)
    ref_probabilities, _, ref_j = cp["matrix_readings"](matrix, phase)
    require(targets[0].overlaps(ref_probabilities[6]) and targets[1].overlaps(ref_j)
            and all(x > 0 for x in targets), "reference U and signed J")
    print(f"A={amplitude.str(18)} B=0 c_ref={reference.str(18)} "
          f"U_ref={targets[0].str(17)} J_ref={targets[1].str(17)}")

    certify_derivatives(cp, data, polys)

    def errors(k, d):
        angle = 2*arb.pi()*k*d
        values = readings(amplitude*angle.cos())
        return tuple(value/target - 1 for value, target in zip(values, targets, strict=True))

    for (n, *_), d in zip(ZEROS, residuals, strict=True):
        u, j = errors(1, d)
        require(arb("-.731653") < u < arb("-.731651"), f"native U deficit for {n}")
        require(arb("-.688107") < j < arb("-.688104"), f"native J deficit for {n}")
        print(f"n={n} native errors U={u.str(14)} J={j.str(14)}")

    tolerance = arb(1)/1000
    for pair_index, (name, start, stop, half_turn, endpoint_margin, witness, margin) in enumerate(WINDOWS):
        pair = residuals[2*pair_index:2*pair_index + 2]
        half_turns = [(1/(2*abs(d))).floor().unique_fmpz() for d in pair]
        require(all(h is not None for h in half_turns), f"half-turn floors for {name}")
        require(min(map(int, half_turns)) == half_turn, f"first half-turn bound for {name}")

        for d in pair:
            last_angle = 2*arb.pi()*(stop + 1)*abs(d)
            require(0 < last_angle < arb.pi() and amplitude*last_angle.cos() > arb(".987"),
                    f"monotonic U and J domain for {name}")
            for k in (start, stop):
                require(all(abs(e) < tolerance - arb(endpoint_margin) for e in errors(k, d)),
                        f"{name} in-window k={k}")
            require(all(abs(e) < tolerance - arb(margin) for e in errors(witness, d)),
                    f"{name} witness margin")

        before = errors(start - 1, pair[0])[0]
        after = errors(stop + 1, pair[1])[0]
        require(before < -tolerance and after > tolerance, f"{name} exterior neighbors")
        for k in (start - 1, start, stop, stop + 1, witness):
            for (n, *_), d in zip(ZEROS[2*pair_index:2*pair_index + 2], pair, strict=True):
                angle = 2*arb.pi()*k*d
                u, j = errors(k, d)
                print(f"{name} k={k} n={n} angle={angle.str(14)} "
                      f"Uerr={u.str(12)} Jerr={j.str(12)}")
        print(f"{name} first window [{start},{stop}] sole through k={half_turn} "
              f"on the first half-turn of both differences")
        print(f"{name} k={witness} common relative margin > {margin}")


if __name__ == "__main__":
    verify()
