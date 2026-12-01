"""Exact neutral-field certificates and an optional Arb replay of the tenth endpoint."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import comb
from pathlib import Path
from runpy import run_path
from unittest.mock import patch


P = 13
HIGGS = (3, 9, 9, 4)
FERMION = (4, 5, 9, 8)
ANCHOR = (1, 0, 0, 0)
TARGET = (6, 12, 8, 1)  # -FERMION - HIGGS, in the original momentum coordinates


def character_counts(exponents, p):
    counts = Counter(e % p for e in exponents)
    return tuple(counts[j] for j in range(p))


def cyclotomic_key(counts):
    # In Z[C_p], subtract a multiple of 1+z+...+z^(p-1) to get a unique key.
    return tuple(value - counts[-1] for value in counts[:-1])


def fourier_terms(p, chirp):
    terms = {}
    for sign in (1, -1):
        for j in range(p):
            terms[(sign % p, sign * j % p)] = sign * chirp * j * j % p
    return terms


def verify_fibers(p, terms, chirp):
    # Evaluate B independently at the sites in Z[C_p], then group exactly
    # equal real values by their representatives modulo the cyclotomic sum.
    fibers = defaultdict(Counter)
    for s, t in product(range(p), repeat=2):
        value = character_counts((a * s + b * t + e for (a, b), e in terms.items()), p)
        fibers[cyclotomic_key(value)][-t % p] += 1
    weights = sorted(cyclotomic_key(tuple(counts[j] for j in range(p)))
                     for counts in fibers.values())
    if chirp:
        # A nonzero quadratic Gauss sum is real for p=1 (mod 4), and
        # purely imaginary for p=3 (mod 4).  Consequently its real part
        # identifies Q and -Q in the first case, while the sine values are
        # all distinct in the second case.
        fiber_count = (p + 1) // 2 if p % 4 == 1 else p
        assert len(fibers) == fiber_count
        assert not any(any(weight) for weight in weights)
        assert all(len(set(counts.values())) == 1 and len(counts) == p
                   for counts in fibers.values())
    else:
        one = (1,) + (0,) * (p - 2)
        twice = (2,) + (0,) * (p - 2)
        assert weights == sorted([tuple(-p * x for x in one), one] + [twice] * ((p - 1) // 2))
        assert fibers[(0,) * (p - 1)] == Counter({j: p for j in range(1, p)})
    return len(fibers)


def multiply_modes(power, terms, p):
    # First two indices track momentum. The third index tracks the phase exponent.
    result = defaultdict(int)
    for (s, t, e), count in power.items():
        for (a, b), phase in terms.items():
            result[((s + a) % p, (t + b) % p, (e + phase) % p)] += count
    return result


def verify_powers(p, terms, chirp):
    power = {(0, 0, 0): 1}
    second = None
    for m in range(p + 3):
        if m in (2, 4):
            mean = 2 * p if m == 2 else (6 * p**2 if chirp else 6 * p**3)
            zero_mode = tuple(power.get((0, 0, e), 0) for e in range(p))
            assert cyclotomic_key(zero_mode) == (mean,) + (0,) * (p - 2)
        for d in range(1, p):
            counts = tuple(power.get((0, d, e), 0) for e in range(p))
            if chirp:
                # Completing the square makes the field a function of
                # s - t^2/(4c). Each layer contains one site per t.
                # Equal phase counts certify zero at every target (0,d).
                assert len(set(counts)) == 1
            else:
                # For m >= 1 each valid sign assignment has p^(m-1)
                # label assignments with total second coordinate d.
                binomial_sum = sum(comb(m, j) for j in range(m + 1) if (m - 2 * j) % p == 0)
                expected = p ** (m - 1) * binomial_sum if m else 0
                assert counts == (expected,) + (0,) * (p - 1)
                assert bool(expected) == (m > 0 and (m % 2 == 0 or m >= p))
            if m == 2:
                assert counts == ((2,) * p if chirp else (2 * p,) + (0,) * (p - 1))
                second = counts
        power = multiply_modes(power, terms, p)
    return second


def verify_actual_momenta():
    p = P
    assert TARGET == tuple((-f - h) % p for h, f in zip(HIGGS, FERMION))

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b)) % p

    def combine(a, b, i=1, j=1):
        return tuple((i * x + j * y) % p for x, y in zip(a, b))

    momenta = tuple(product(range(p), repeat=4))
    assert set(Counter((dot(ANCHOR, x), dot(TARGET, x)) for x in momenta).values()) == {p * p}
    support = {combine(ANCHOR, TARGET, sign, sign * j)
               for j in range(p) for sign in (-1, 1)}
    assert len(support) == 2 * p
    stabilizer = {x for x in momenta if all(dot(q, x) == 0 for q in support)}
    assert stabilizer == {x for x in momenta if dot(ANCHOR, x) == dot(TARGET, x) == 0}
    assert len(stabilizer) == p * p

    shift = (0, 0, 1, 1)
    assert (dot(HIGGS, shift), dot(FERMION, shift), dot(TARGET, shift)) == (0, 4, 9)
    assert combine(FERMION, HIGGS, 1, -1) not in {
        combine(ANCHOR, TARGET, i, j) for i, j in product(range(p), repeat=2)
    }
    higgs_line = {tuple(j * k % p for k in HIGGS) for j in range(p)}
    assert TARGET not in higgs_line and support.isdisjoint(higgs_line)

    # The free five-step shell consists of the twenty differences of step labels.
    shell = {tuple(((i == a) - (i == b)) % p for i in range(4))
             for a, b in permutations(range(5), 2)}
    assert len(shell) == 20 and support & shell == {ANCHOR, (12, 0, 0, 0)}
    for q in shell:
        assert TARGET not in {combine(h, q, 1, j) for h in higgs_line for j in range(p)}
    coset = {combine(TARGET, h) for h in higgs_line}
    reachable = {(0,) * 4}
    for depth in range(1, 8):
        reachable |= {combine(k, q) for k in reachable for q in shell}
        assert (not coset.isdisjoint(reachable)) == (depth >= 4)
        assert (TARGET in reachable) == (depth >= 7)

    # Sine is injective on this odd grid. Equality of all five phases
    # leaves only k=0 because their sum is zero and 5 is a unit modulo 13.
    assert [k for k in momenta if len(set((*k, -sum(k) % p))) == 1] == [(0,) * 4]
    print("target", TARGET, "support", len(support), "stabilizer", len(stabilizer),
          "shell intersection", sorted(support & shell), "shell lengths", (4, 7))


def verify_integer():
    verify_actual_momenta()
    for p in (3, 5, 7, 11, 13, 17, 19):
        counts = []
        phase_terms = []
        for chirp in ((-10 if p == 13 else 1), 0):
            terms = fourier_terms(p, chirp)
            phase_terms.append(terms)
            assert len(terms) == 2 * p
            assert all(terms[(-s % p, -t % p)] == -e % p for (s, t), e in terms.items())
            assert set(terms) == {(sign % p, j) for sign in (-1, 1) for j in range(p)}
            counts.append(verify_fibers(p, terms, chirp))
            quadratic = verify_powers(p, terms, chirp)
            if p == 13:
                print("quadratic phase counts", chirp, quadratic)
        assert set(phase_terms[0]) == set(phase_terms[1])
        # Each stored coefficient is the phase exponent e of zeta^e,
        # whose squared power is one at every occupied momentum.
        assert all(0 <= e < p for terms in phase_terms for e in terms.values())
        if p == 5:
            # The literal coefficient -10 vanishes modulo 5, so the named
            # B1 and B2 collapse there.  A different nonzero chirp still has
            # the B1 property.
            assert fourier_terms(p, -10) == fourier_terms(p, 0)
        print("prime", p, "distinct values", *counts, "checked powers", (0, p + 2))


def verify_spectrum(replay):
    # Only the optional spectrum replay requires python-flint and NumPy.
    from flint import acb, arb, ctx

    zero = acb.zeta_zero

    def reference_only(index):
        assert index == 35
        return zero(index)

    with patch.object(acb, "zeta_zero", reference_only), patch.object(
        acb, "zeta_zeros", side_effect=AssertionError
    ):
        scan = run_path(str(replay / "ch39-overlap-10995-intermediate-momentum.py"))
    with patch.object(acb, "zeta_zero", side_effect=AssertionError), patch.object(
        acb, "zeta_zeros", side_effect=AssertionError
    ):
        grid = run_path(str(replay / "ch39-holdout64-finite-prime-dyadic-ground.py"))
        hardy = run_path(str(replay / "ch39-prime-hardy-gram-gauge.py"))
        weight = run_path(str(replay / "ch39-first-nine-gw-yukawa-projection.py"))["weight"]
        verify_tenth(scan, grid, hardy, weight, arb, ctx)


def verify_tenth(scan, grid, hardy, weight, arb, ctx):
    ctx.prec = 256
    real = grid["real"]
    prime_logs = {p: arb(p).log() for p in (2, 3, 5, 7, 11, 13)}

    @cache
    def six_prime_sign(t):
        value = hardy["hardy"](real(t), 32, cutoff=14, prime_logs=prime_logs)
        assert not value.contains(0)
        return 1 if value > 0 else -1

    def refine(lo, hi, bits, sign):
        assert sign(lo) == -sign(hi)
        while hi - lo > Fraction(1, 2**bits):
            mid = (lo + hi) / 2
            if sign(mid) == sign(lo):
                lo = mid
            else:
                hi = mid
        assert sign(lo) == -sign(hi) and hi - lo == Fraction(1, 2**bits)
        return lo, hi

    assert (grid["count"](10), grid["count"](51)) == (0, 10)
    depth, brackets = grid["initial_boxes"](10, 51, 10, six_prime_sign)
    assert depth == 0 and len(brackets) == 10
    lo, hi = refine(*brackets[9], 30, six_prime_sign)
    assert (lo * 2**30, hi * 2**30) == (53444245672, 53444245673)
    # Refine only the already isolated tenth root, with the published longer cutoff.
    tight_lo, tight_hi = refine(lo, hi, 145, lambda t: hardy["sign"](real(t)))
    assert tight_lo * 2**145 == 2219987111277836364913121398533154603589652491
    print("isolated root", 10, (int(lo * 2**30), int(hi * 2**30)), 2**30, flush=True)

    trig = [(2 * arb.pi() * j / P).sin_cos() for j in range(P)]
    modes = [(k, (*k, -sum(k) % P)) for k in product(range(P), repeat=4)
             if k <= tuple(-i % P for i in k)]
    assert len(modes) == 14281
    rates = scan["higgs"]["regge"]["native"]
    a, b = rates["a"], rates["b"]
    assert 8 * (a + b) < 8
    label, h, gap, margin, _ = grid["certify"](lo, hi, a, b, trig, modes)
    assert label != "zero" and h == HIGGS
    assert gap > arb(".01163114") and margin > arb(".24225907")
    center, radius = real((lo + hi) / 2), real((hi - lo) / 2)
    best, others = scan["scan"](center, radius, {FERMION}, arb(".099"))
    assert best < arb(".02404") and others > arb(".09899")
    print("all momentum pairs", len(modes), "Higgs", h, gap.str(12), margin.str(12),
          "fermion", FERMION, best.str(12), others.str(12), flush=True)

    height = real(tight_lo).union(real(tight_hi))
    minus_f = tuple(-k % P for k in FERMION)
    source = scan["source"]
    color, condensate, left_gap = weight(HIGGS, height, source, fermion_mode=minus_f)
    terms = source["noncommuting_terms"](height)
    left, _ = source["at_fiber"](minus_f, terms)
    assert not source["positive"](left, arb(".02403662"))
    assert source["positive"](left, arb(".02403568"))
    assert arb(".34806012861") < color < arb(".34806012863")
    assert arb(".24225907728") < condensate < arb(".24225907730")
    assert left_gap > arb("2.48718")
    strength = (2 * P) ** 2 * condensate * color
    assert arb("57.00080") < strength < arb("57.00082")
    print("selected -f left line", minus_f, "color overlap", color.str(14),
          "condensate", condensate.str(14), "square gap", left_gap.str(14),
          "spin-summed strength", strength.str(14), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectrum", type=Path, metavar="REPLAY",
                        help="also replay the tenth endpoint from the pinned public replay directory")
    args = parser.parse_args()
    verify_integer()
    if args.spectrum is not None:
        verify_spectrum(args.spectrum.resolve())
