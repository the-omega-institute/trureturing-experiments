"""Reproduce the symbolic, exact finite, and rigorously enclosed Cycle 21 results."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt
import json
import sys

import flint
from flint import arb, ctx
import mpmath
import sympy as sp


def check_versions():
    assert sys.version_info[:3] == (3, 12, 13)
    assert (flint.__version__, flint.__FLINT_VERSION__) == ("0.9.0", "3.6.0")
    assert (sp.__version__, mpmath.__version__) == ("1.14.0", "1.3.0")
    ctx.threads = 1


def symbolic_checks():
    u, t, c, theta = sp.symbols("u t c theta", positive=True)
    log2 = sp.log(2)
    f = sp.log(u) / (log2 * sp.sqrt(u))
    assert sp.simplify(sp.diff(f, u) - (2 - sp.log(u)) / (2 * log2 * u**sp.Rational(3, 2))) == 0
    assert sp.solve(sp.diff(f, u), u) == [sp.exp(2)]
    assert sp.limit(f, u, 1, dir="+") == sp.limit(f, u, sp.oo) == 0
    assert f.subs(u, sp.exp(2)) == 2 / (sp.E * log2)
    assert all(sp.simplify(f.subs(u, x)) == 1 for x in (4, 16))
    assert sp.simplify(f.subs(u, sp.exp(2 * t)) - 2 * t * sp.exp(-t) / log2) == 0
    c_of_t = theta * log2 * sp.exp(t) / (2 * t)
    assert sp.simplify(c_of_t.subs(t, 1) - theta * sp.E * log2 / 2) == 0
    assert sp.simplify(-theta * log2 / (2 * c_of_t) + t * sp.exp(-t)) == 0
    assert sp.simplify(2 * c_of_t / sp.diff(c_of_t, t) - 2 * t / (t - 1)) == 0

    a, b, x, y = sp.symbols("a b x y")
    phi_squared = (3 + sp.sqrt(5)) / 2
    smaller_root = (3 - sp.sqrt(5)) / 2
    assert sp.expand((x - phi_squared) * (x - smaller_root)) == x*x - 3*x + 1
    assert smaller_root < 1 < phi_squared < 3
    assert sp.cancel((a*a + b*b - 3*a*b).subs(b, a*x) / a**2) == x*x - 3*x + 1

    # F_k=x and F_{k+1}=y. Advancing k by one flips the quadratic.
    cone_polynomial = lambda a, b: a*a + b*b - 3*a*b
    assert cone_polynomial(1, 2) == -1
    assert sp.expand(cone_polynomial(x, x+y) + cone_polynomial(y, x+2*y)) == 0

    # A positive power of n beats sqrt(log n), with or without the extra log log.
    eta, beta = sp.symbols("eta beta", positive=True)
    assert sp.limit(sp.exp(eta*t) / sp.sqrt(t), t, sp.oo) == sp.oo
    # log N = log alpha + beta log n for N = alpha n**beta.
    alpha, n = sp.symbols("alpha n", positive=True)
    assert sp.expand_log(sp.log(alpha * n**beta)) == sp.log(alpha) + beta * sp.log(n)
    encoded_u = (sp.log(alpha) + beta * sp.log(n)) / log2
    rescaled = c * f.subs(u, sp.log(alpha * n**beta) / log2) * alpha * n**beta / n
    assert sp.simplify(sp.expand_log(rescaled) - c * alpha * n**(beta-1) * f.subs(u, encoded_u)) == 0


COEFFICIENTS = ("0.4", "0.5", "0.6", "0.75", "0.781725", "1.0", "1.25", "1.5", "2.0")


def evaluate_arb(bits):
    with ctx.workprec(bits):
        ln2 = arb(2).log()
        theta = arb(386) / 1000
        f = lambda u: u.log() / (ln2 * u.sqrt())
        e = arb(1).exp()
        peak = e**2
        f266 = f(arb(266))
        crit = theta * e * ln2 / 2
        assert theta > arb(1) / 3 and crit < arb("0.4")
        values = {
            "u_peak": peak,
            "n_peak": (peak * ln2).exp(),
            "f_peak": 2 / (e * ln2),
            "c_crit": crit,
            "f_266": f266,
            "c_horizon_266": theta / f266,
            "phi_squared": (3 + arb(5).sqrt()) / 2,
            "f_558": f(arb(558)),
            "f_559": f(arb(559)),
            "f_560": f(arb(560)),
            "half_f_57": f(arb(57)) / 2,
            "half_f_58": f(arb(58)) / 2,
        }
        assert values["f_558"] > values["f_559"] > theta > values["f_560"]
        assert values["half_f_57"] > theta > values["half_f_58"]
        ceilings = {}
        for c_text in COEFFICIENTS:
            c = arb(c_text)
            assert c > crit
            z = -theta * ln2 / (2 * c)
            assert -1 / e < z < 0
            t = -z.lambertw(-1)
            u = (2 * t).exp()
            assert t > 1 and u > peak
            assert (c * f(u) - theta).contains(0)
            elasticity = 2 * t / (t - 1)
            assert elasticity > 2
            ceiling = int(u.ceil().unique_fmpz())
            assert ceiling - 1 < u < ceiling
            ceilings[c_text] = ceiling
            values[f"cross_{c_text}"] = u
            values[f"log10_n_{c_text}"] = u * ln2 / arb(10).log()
            values[f"elasticity_{c_text}"] = elasticity
        for k in (4, 8, 16, 133):
            # n=2**k, N=n**2, so log2(N)=2k and N/n=2**k.
            values[f"blowup_n2^{k}"] = 2**k * f(arb(2*k))
        return values, ceilings


def exact_endpoints(ball):
    endpoints = (ball.lower(), ball.upper())
    return [list(map(str, endpoint.man_exp())) for endpoint in endpoints]


def verify_intervals():
    low, ceilings = evaluate_arb(256)
    high, high_ceilings = evaluate_arb(320)
    assert ceilings == high_ceilings
    with ctx.workprec(1024):
        # Compare exact outward dyadic endpoints at enough precision to preserve both.
        for key in low:
            assert low[key].lower() < high[key].lower()
            assert high[key].lower() < high[key].upper() < low[key].upper()
        assert 559 < high["cross_1.0"] < 560
        assert 57 < high["cross_0.5"] < 58
        assert 529 < high["cross_1.0"] < 576
        return {
            "endpoint_encoding": "Each endpoint [m,e] means the exact dyadic m * 2^e.",
            "ceilings": ceilings,
            "intervals": {
                key: {
                    "256_bits": exact_endpoints(low[key]),
                    "320_bits": exact_endpoints(high[key]),
                    "decimal": high[key].str(18, radius=False),
                }
                for key in low
            },
        }


def verify_integer_brackets():
    assert 4**2 == 2**4 and 16**4 == 2**16
    assert 23**1000 > 2**4439 and 24**1000 < 2**4632
    brackets = []
    # f(u) compared with p/500. For > use the least upper numerator, and
    # for < use the greatest lower numerator. Every other numerator is weaker.
    for u, p, above, expected in (
        (559, 193, True, (1395, 59)),
        (560, 193, False, (544, 23)),
        (57, 386, True, (68, 9)),
        (58, 386, False, (38, 5)),
    ):
        for b in range(1, 101):
            a = isqrt(u*b*b) + int(above)
            assert (a*a > u*b*b) if above else (a*a < u*b*b)
            g = gcd(500*b, p*a)
            q, r = 500*b // g, p*a // g
            if (u**q > 2**r) if above else (u**q < 2**r):
                assert (a, b) == expected
                brackets.append([u, p, a, b, q, r, ">" if above else "<"])
                break
        else:
            raise AssertionError(f"No integer certificate found at {u}")
    return brackets


def verify_bridge():
    fibonacci = [0, 1]
    for _ in range(21):
        fibonacci.append(sum(fibonacci[-2:]))
    for k in range(1, 21):
        a, b = fibonacci[k], fibonacci[k+2]
        assert a*a + b*b - 3*a*b == (-1)**k

    def classify(a, b, c, d):
        bridge, outer, fourth = 3*a*c, min(a*d, b*c), 3*b*d
        cone = a*a + b*b <= 3*a*b and c*c + d*d <= 3*c*d
        assert fourth >= 3 * max(a*d, b*c) > outer
        assert min(bridge, a*d, b*c, fourth) == min(bridge, outer)
        assert (bridge < outer) == (b > 3*a and d > 3*c)
        assert (bridge == outer) == ((b == 3*a and d >= 3*c) or (d == 3*c and b >= 3*a))
        if cone:
            assert bridge > max(a*d, b*c)
            return "cone"
        if outer < bridge:
            return "outside_outer"
        return "tie" if outer == bridge else "bridge"

    pairs = tuple(combinations_with_replacement(range(1, 13), 2))
    counts = Counter(classify(*left, *right) for left, right in product(pairs, repeat=2))
    assert sum(counts.values()) == len(pairs)**2 == 6084
    assert classify(2, 3, 2, 3) == "cone"
    assert classify(3, 8, 3, 8) == "outside_outer"
    assert classify(1, 3, 1, 4) == "tie"
    assert classify(1, 4, 1, 4) == "bridge"
    return dict(counts)


def verify_tseitin():
    # Literals are signed 1-based variable indices. XOR uses four clauses,
    # AND three. Repeated literals can pad each AND clause to width three.
    def xor_gate(x, y, z):
        return [(x, y, -z), (x, -y, z), (-x, y, z), (-x, -y, -z)]

    def and_gate(x, y, z):
        return [(-x, -y, z), (x, -z), (y, -z)]

    cnf = xor_gate(1, 2, 4) + xor_gate(4, 3, 5) + and_gate(1, 2, 6) + and_gate(4, 3, 7)
    assert len(cnf) == 14 and max(len(clause) for clause in cnf) == 3

    def decode(x1, x2, x3):
        s1 = x1 ^ x2
        return (x1, x2, x3, s1, s1 ^ x3, x1 & x2, s1 & x3)

    sats = [
        bits for bits in product((0, 1), repeat=7)
        if all(any(bits[abs(lit)-1] == int(lit > 0) for lit in clause) for clause in cnf)
    ]
    inputs = list(product((0, 1), repeat=3))
    assert sats == [decode(*bits) for bits in inputs]
    assert [bits[:3] for bits in sats] == inputs
    assert all((bits[5] | bits[6]) == (sum(bits[:3]) >= 2) for bits in sats)
    return {"clauses": cnf, "assignments": sats}


def verify_modes_and_depth():
    threshold = Fraction(1, 4)
    finite_spectra = 0
    for spectrum in product((0, threshold / 2, threshold, 2*threshold), repeat=4):
        count = sum(value >= threshold for value in spectrum)
        assert all(value >= 0 for value in spectrum)
        assert count * threshold <= sum(spectrum)
        finite_spectra += 1
    saturating = (threshold,) * 3 + (0,)
    radius, frequency_measure = sp.pi, sp.Rational(3, 4)
    assert radius * frequency_measure / sp.pi == sum(saturating)
    assert 3 == radius * frequency_measure / (sp.pi * threshold)

    def circuit_depth(n, selected):
        # Sites 0 and n are boundary gates and j in [1,n-1] acts on {j,j+1}.
        supports = [{1}] + [{j, j+1} for j in range(1, n)] + [{n}]
        order = [j for j in range(n, 0, -1) if j not in selected] + [0] + sorted(selected)
        layers = []
        for j in order:
            previous = (layer for i, layer in layers if supports[i] & supports[j])
            layers.append((j, 1 + max(previous, default=0)))
        return max(layer for _, layer in layers)

    depths = {}
    for n in range(2, 13):
        for kappa in range(1, n//2 + 1):
            minimum = min(circuit_depth(n, s) for s in combinations(range(1, n+1), kappa))
            assert minimum == n//(kappa+1) + 1
            depths[f"{n},{kappa}"] = minimum
    return {"spectra": finite_spectra, "saturating_spectrum": ["1/4", "1/4", "1/4", "0"],
            "minimum_depths": depths}


def verify_diagonal():
    catalog = [(0, 1, 2, 3), (1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2)]
    latent = (0, 1, 2, 3)
    twist = tuple((v+1) % 4 for v in range(4))
    assert all(v != twist[v] for v in range(4))
    diagonal = tuple(twist[catalog[i][latent[i]]] for i in range(4))
    for i, row in enumerate(catalog):
        decoded = tuple(row[v] for v in latent)
        assert diagonal[i] != decoded[i]
        assert diagonal != decoded
    return {"latent": latent, "twist": twist, "catalog": catalog, "diagonal": diagonal}


def main():
    check_versions()
    symbolic_checks()
    result = verify_intervals()
    result["integer_brackets"] = verify_integer_brackets()
    result["bridge_counts"] = verify_bridge()
    result["tseitin"] = verify_tseitin()
    result["modes_and_depth"] = verify_modes_and_depth()
    result["diagonal"] = verify_diagonal()
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
