"""Certify all prime powers, explicit-formula terms and finite reconstructions."""

from fractions import Fraction
import hashlib
import json
from math import isqrt
from pathlib import Path
from struct import Struct

from flint import acb, arb, ctx

from replay import CENTER, CHARGES, CUTS, OUT, SCALE, finite, require

HERE = Path(__file__).resolve().parent
PAIR = Struct(">II")
LINE_LIMIT = 2**40  # Below the published Platt–Trudgian height.


def interval(row):
    lo, hi = row
    return arb(lo + hi, hi - lo) / (2 * OUT)


def endpoints(value):
    require(value.is_finite(), "nonfinite source term")
    v = value * OUT
    return [int(v.lower().floor().unique_fmpz()), int(v.upper().ceil().unique_fmpz())]


def sieve(lower, upper):
    """Segmented Eratosthenes followed by enumeration of all proper powers."""
    root = isqrt(upper)
    small = bytearray(b"\1") * (root + 1)
    small[0:2] = b"\0\0"
    for p in range(2, isqrt(root) + 1):
        if small[p]:
            small[p*p::p] = bytes((root - p*p) // p + 1)
    segment = bytearray(b"\1") * (upper - lower + 1)
    proper = []
    for p in range(2, root + 1):
        if small[p]:
            start = max(p*p, -(-lower // p) * p)
            if start <= upper:
                segment[start-lower::p] = bytes((upper-start) // p + 1)
            power = p*p
            while power <= upper:
                if power >= lower:
                    proper.append((power, p))
                power *= p
    return segment, sorted(proper)


def spline(x, central):
    if central:
        return (32 - 12*x**2 + 3*x**3) / 96
    return (4 - x)**3 / 96


def prime_side(q, dilation, frequency, a):
    center = 19**q
    left = center * (-4*a).exp()
    right = center * (4*a).exp()
    lower = int(left.ceil().unique_fmpz())
    upper = int(right.floor().unique_fmpz())
    require(lower - 1 < left < lower and upper < right < upper + 1,
            "strict frequency-band endpoints")

    segment, proper = sieve(lower, upper)
    digest = hashlib.sha256()
    groups = {name: arb(0) for name in ("principal", "other_primes", "other_proper_powers")}
    stats = dict.fromkeys(("principal_count", "other_primes_count", "other_proper_powers_count",
                           "positive_other_atoms", "negative_other_atoms"), 0)

    def accumulate(n, p, kind):
        digest.update(PAIR.pack(n, p))
        stats[kind + "_count"] += 1
        if n == center:
            require(p == 19 and kind == "principal", "central prime power")
            contribution = -2 * arb(19).log() / (3*a*arb(n).sqrt())
        else:
            logn = arb(n).log()
            x = abs(logn - frequency) / a
            require(x < 4 and (x < 2 or x > 2), "noncentral spline piece")
            contribution = -2 * (8*x).cos() * spline(x, x < 2) / (a * arb(n).sqrt())
            contribution *= logn if n == p else arb(p).log()
            require(contribution > 0 or contribution < 0, f"prime side sign at {n}")
            sign = "positive" if contribution > 0 else "negative"
            stats[sign + "_other_atoms"] += 1
        groups[kind] += contribution

    for offset, is_prime in enumerate(segment):
        if is_prime:
            n = lower + offset
            accumulate(n, n, "principal" if n == center else "other_primes")
    for n, p in proper:
        accumulate(n, p, "principal" if n == center else "other_proper_powers")
    require(stats["principal_count"] == 1, "missing principal power")
    require((stats["other_primes_count"] + stats["other_proper_powers_count"] == 0) == (q == 1),
            "prime-19 isolation")
    stats.update({"integer_band": [lower, upper], "prime_power_pairs_sha256": digest.hexdigest(),
                  "q": q, "window_dilation": dilation})
    return groups, stats


def multiplier(v):
    return (v / 2).exp() / (2 * v.sinh())


def integrate(function, left, right):
    tolerance = arb(2)**-100
    result = acb.integral(function, left, right, abs_tol=tolerance, rel_tol=tolerance)
    require(result.is_finite() and result.imag.contains(0) and result.real.rad() < arb(2)**-85,
            "rigorous archimedean quadrature")
    return result.real


def w_pole(dilation):
    z = acb(0, arb(dilation)/2)
    return (2 * (((z-CENTER)/SCALE).sinc()**4 + ((z+CENTER)/SCALE).sinc()**4)).real


def window_formula(dilation, a):
    mass = 2 / (3*a)
    delta = arb(2)**-40

    def part(central):
        def evaluate(x, _analytic):
            return 4 * multiplier(a*x) * (arb(1)/3 - spline(x, central)*(8*x).cos())
        return evaluate

    small_interval = arb(0, 3000*delta**2)
    compact = integrate(part(True), delta, 2) + integrate(part(False), 2, 4) + small_interval
    y = (-2*a).exp()
    arch = mass * ((arb(1)/4).digamma() - arb.pi().log() + 2*(y.atanh()+y.atan()))
    return w_pole(dilation), arch + compact


def harmonic_arch(a, frequency):
    def part(central):
        def evaluate(x, _analytic):
            kernel = multiplier(frequency + a*x) + multiplier(frequency - a*x)
            return -2 * spline(x, central) * (8*x).cos() * kernel
        return evaluate
    return integrate(part(True), 0, 2) + integrate(part(False), 2, 4)


def real_tail(dilation):
    # The rational bound from the pinned prime-19 experiment, rescaled by dilation.
    exponent = LINE_LIMIT.bit_length() - 1
    log_upper = Fraction(7*exponent, 10)
    count_error = 2 * log_upper / 5 + 10
    moment = ((log_upper - Fraction(17, 12))/18
              + (7*count_error/3 + Fraction(8, 45))/LINE_LIMIT) / LINE_LIMIT**3
    shift = 1 + Fraction(dilation*LINE_LIMIT, dilation*LINE_LIMIT-CENTER)**4
    tail = 2 * Fraction(SCALE, dilation)**4 * shift * moment
    return arb(tail.numerator) / tail.denominator


def verify():
    ctx.prec = 128
    ctx.threads = 1
    finite_data = finite()
    require(json.loads(json.dumps(finite_data)) == json.loads((HERE / "finite.json").read_text()),
            "published finite replay mismatch")
    require(arb(6).log() > arb(7)/4 and arb(2).log() < arb(7)/10 and arb.pi() > 3,
            "zero count tail constants")
    require((arb(max(CHARGES))/64).exp() < 2 and
            (arb(max(CHARGES))/(2*SCALE)).cosh()**4 < 2, "strip and omitted integral bounds")
    require(LINE_LIMIT < 3_000_175_332_800, "published finite critical-line height")

    w_rows = {}
    for dilation in CHARGES:
        a = arb(dilation) / SCALE
        require(4*a < arb(2).log(), "window denominator is free of prime powers")
        pole, arch = window_formula(dilation, a)
        w_rows[dilation] = pole, arch

    results = {}
    for q in CHARGES:
        frequency = q * arb(19).log()
        strip = (frequency/2).cosh()
        for d in sorted({1, q}):
            a = arb(d) / SCALE
            require(frequency > 4*a, "positive band separated from negative band")
            groups, stats = prime_side(q, d, frequency, a)
            pole_w, arch_w = w_rows[d]
            d_full = pole_w + arch_w
            pieces = {"pole": pole_w * strip, "archimedean": harmonic_arch(a, frequency), **groups}
            h_full = sum(pieces.values(), arb(0))
            tail = real_tail(d)
            results[f"q{q}_s{d}"] = {
                **stats,
                "paired_window_full": endpoints(d_full),
                "window_pole": endpoints(pole_w),
                "window_archimedean": endpoints(arch_w),
                "paired_cosine_full": endpoints(h_full),
                "paired_cosine_full_terms": {name: endpoints(value) for name, value in pieces.items()},
                "cutoffs": {},
            }
            other_arithmetic = groups["other_primes"] + groups["other_proper_powers"]
            for cutoff in CUTS:
                row = finite_data["cutoffs"][cutoff]["harmonics"][f"q{q}_s{d}"]
                mass = interval(row["paired_window"])
                cosine = interval(row["paired_cosine"])
                tail_bound = d_full - mass + 2*(1 + strip)*tail
                require(mass > 0 and tail_bound > 0 and abs(cosine - h_full) < tail_bound,
                        f"positive-mass tail check at {cutoff}, q={q}, d={d}")
                fraction = arb(17) / (162*mass)
                base = arb(145)/162
                tail_interval = arb(0, tail_bound.upper())
                reduced = fraction*(h_full - other_arithmetic + tail_interval)
                actual_bias = fraction*cosine
                if q != 1:
                    require(not reduced.overlaps(actual_bias), "detectable other prime powers")
                if q == d and q in (2, 4, 6):
                    require((reduced < 0 < actual_bias) or (actual_bias < 0 < reduced),
                            "sign reversal upon including the other prime powers")
                result = {
                    "constant": endpoints(base),
                    **{name: endpoints(fraction*value) for name, value in pieces.items()},
                    "other_arithmetic_sum": endpoints(fraction*other_arithmetic),
                    "bias_without_other_arithmetic_with_tail_bound": endpoints(reduced),
                    "finite_tail_correction": endpoints(fraction*(cosine - h_full)),
                    "finite_tail_bound": endpoints(fraction*tail_bound),
                    "reconstructed_finite_mean_from_tail_bound": endpoints(
                        base + fraction*(h_full + tail_interval)),
                }
                require(interval(result["reconstructed_finite_mean_from_tail_bound"]).overlaps(
                    interval(row["mean"])), "explicit-formula reconstruction")
                results[f"q{q}_s{d}"]["cutoffs"][cutoff] = result
    return {"units": "1e-12", "verified_line_height_used": LINE_LIMIT, "harmonics": results}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
