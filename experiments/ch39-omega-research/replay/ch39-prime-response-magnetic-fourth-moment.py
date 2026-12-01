"""Replay the fourth-moment reflection contrast on the original Wilson torus."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx, fmpq


HERE = Path(__file__).resolve().parent
DIFFERENCES = {(1, 2): 2, (2, 1): -6, (2, 2): 5, (3, 1): -6, (3, 2): 4}
SQUARE_SPIN = Fraction(-29, 100)
CUTOFF = 32768
CARRIERS = {16: 2, 17: 17, 18: None}


def load(name):
    return run_path(str(HERE / f"ch39-{name}.py"))


def ball(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def clifford_trace(vectors, gram):
    """The trace of a product of Clifford vectors, by adjacent anticommutation."""
    if not vectors:
        return 4
    if len(vectors) % 2:
        return 0
    first, *rest = vectors
    return sum((-1)**k * gram[first, other]
               * clifford_trace(rest[:k] + rest[k+1:], gram)
               for k, other in enumerate(rest))


def spin_replay(model):
    spatial = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1), (0, 0, 0))
    fifth = (-1, -1, -1, -1, 4)
    gram = {}
    for i, j in product(range(5), repeat=2):
        dot = sum(a*b for a, b in zip(spatial[i], spatial[j], strict=True))
        gram[i, j] = (dot + Fraction(fifth[i]*fifth[j], 5))/4
        assert gram[i, j] == (Fraction(4, 5) if i == j else Fraction(-1, 5))

    _, hops = model["spin_coefficients"]()
    directed = {}
    for i, hop in enumerate(hops):
        directed[i, 1] = hop
        directed[i, -1] = hop.conjugate().transpose()
    traces = {}
    for i, j in combinations(range(5), 2):
        signs_checked = []
        for s, t in product((1, -1), repeat=2):
            indices = (i, j, i, j)
            signs = (s, -t, -s, t)
            trace = Fraction(0)
            for selected in product((0, 1), repeat=4):
                factors = []
                coefficient = 1
                for index, sign, use in zip(indices, signs, selected, strict=True):
                    if use:
                        factors.append(index)
                        coefficient *= sign
                trace += Fraction(coefficient * clifford_trace(factors, gram), 16)
            assert trace == SQUARE_SPIN
            square = directed[i, s] * directed[j, t] * directed[i, -s] * directed[j, -t]
            observed = sum(square[k, k] for k in range(4))
            assert observed.real.contains(ball(trace)) and observed.imag.contains(0)
            signs_checked.append(str(trace))
        traces[f"{i+1},{j+1}"] = signs_checked
    return traces


def closed_word_replay(period, steps):
    assert period == 13
    assert steps == [tuple(int(i == j) for i in range(4)) for j in range(4)] + [(-1,)*4]
    displacements = {0: (0,)*4}
    for i, step in enumerate(steps, 1):
        displacements[i] = step
        displacements[-i] = tuple(-x for x in step)

    closed_totals = []
    squares = set()
    for length in range(5):
        count = 0
        for word in product(displacements, repeat=length):
            delta = tuple(sum(displacements[i][axis] for i in word) for axis in range(4))
            if any(d % period for d in delta):
                continue
            assert delta == (0,)*4
            count += 1
            reduced = []
            for hop in word:
                if hop and reduced and reduced[-1] == -hop:
                    reduced.pop()
                elif hop:
                    reduced.append(hop)
            if not reduced:
                continue
            assert length == 4
            i, j, k, l = reduced
            assert (k, l) == (-i, -j) and abs(i) != abs(j)
            squares.add(word)
        closed_totals.append(count)
    assert len(squares) == 80
    return closed_totals, squares


def add_address(left, right):
    return left[0] + right[0], left[1] + right[1]


def square_replay(model):
    closed = model["closed"]
    addresses, support = closed["paths"]()
    period, shift = model["N"], model["shift"]
    steps = [tuple(step) for step in model["STEPS"]]
    words, squares = closed_word_replay(period, steps)
    rows = [(*site, step, p, q) for (site, step), (p, q) in addresses.items()]
    edge_digest = sha256(json.dumps(sorted(rows), separators=(",", ":")).encode("ascii")).hexdigest()
    assert len(addresses) == 425 and len(support) == 259
    assert edge_digest == "ffbad628156065657951b7e462616f085d81dcefcbec026cda8a0360068f2039"

    sites = tuple(product(range(period), repeat=4))
    neighbors = [{site: shift(site, step) for site in sites} for step in steps]
    counts = Counter()
    pair_counts = {}
    for i, j in combinations(range(5), 2):
        word = (i+1, j+1, -i-1, -j-1)
        reverse = tuple(-hop for hop in reversed(word))
        rooted = {w[k:] + w[:k] for w in (word, reverse) for k in range(4)}
        assert len(rooted) == 8 and rooted <= squares
        pair = Counter()
        for site in sites:
            along_i, along_j = neighbors[i][site], neighbors[j][site]
            forward = add_address(addresses.get((site, i), (0, 0)),
                                  addresses.get((along_i, j), (0, 0)))
            backward = add_address(addresses.get((site, j), (0, 0)),
                                   addresses.get((along_j, i), (0, 0)))
            p, q = forward[0]-backward[0], forward[1]-backward[1]
            pair[(p, q) if (p, q) >= (0, 0) else (-p, -q)] += 1
        assert pair.total() == period**4
        pair_counts[f"{i+1},{j+1}"] = [(*mode, n) for mode, n in sorted(pair.items())]
        counts.update(pair)

    assert counts.total() == 285610
    assert sum(n for (p, q), n in counts.items() if not p*q) == 285545
    mixed = {(p, abs(q)) for p, q in counts if p*q}
    differences = {(p, q): counts[p, q] - counts[p, -q] for p, q in sorted(mixed)}
    assert differences == DIFFERENCES
    # Eight rooted paths per square and cos(A+B)-cos(A-B)=-2 sin(A)sin(B).
    amplitude = -16 * SQUARE_SPIN
    fourier = {}
    for (p, q), count in differences.items():
        for s, t in product((1, -1), repeat=2):
            fourier[s*p, t*q] = -s*t*amplitude*count/4
    constant = fourier.get((0, 0), 0)
    square_constant = sum(c * fourier[-p, -q] for (p, q), c in fourier.items())
    assert constant == 0 and square_constant == Fraction(393588, 625)
    assert square_constant == amplitude**2 * sum(n*n for n in differences.values())/4
    quarter_turn_cosine = (1, 0, -1, 0)
    witness = 8 * SQUARE_SPIN * sum(
        n * (quarter_turn_cosine[(p+q) % 4] - quarter_turn_cosine[(p-q) % 4])
        for (p, q), n in counts.items()
    )
    assert witness == Fraction(696, 25)
    return {
        "period": period,
        "single_line_dimension": 4 * period**4,
        "edge_sha256": edge_digest,
        "closed_words_by_length": words,
        "square_words_per_origin": len(squares),
        "square_paths_per_geometric_square": 8,
        "square_address_counts_by_pair": pair_counts,
        "square_address_counts": [(*mode, n) for mode, n in sorted(counts.items())],
        "mixed_address_differences": [(*mode, n) for mode, n in differences.items()],
        "D_sine_amplitude": str(amplitude),
        "CT_D": str(constant),
        "CT_D_squared": str(square_constant),
        "D_at_pi_over_two_pi_over_two": str(witness),
    }, amplitude, square_constant


def clocks():
    theta = {d: (1-arb(d)/1734).acos() for d in (244, 724, 804)}
    return theta[724]-theta[244], theta[804]-theta[244]


def contrast(height, frequencies, amplitude):
    value = derivative = arb(0)
    for p, q, coefficient in frequencies:
        sx, cx = (p*height).sin_cos()
        sy, cy = (q*height).sin_cos()
        value += coefficient*sx*sy
        derivative += coefficient*(p*cx*sy + q*sx*cy)
    return amplitude*value, amplitude*derivative


def index36(certificate, frequencies, amplitude):
    gamma = acb.zeta_zero(36)
    assert gamma.real == arb(1)/2
    lower = ball("114.320220915452712765890936763")
    upper = ball("114.320220915452712765890937591")
    assert lower < gamma.imag < upper
    assert lower.zeta_nzeros() == 35 and upper.zeta_nzeros() == 36
    smooth = load("smooth-count-gauge-control")["smooth"](36)
    assert ball("114.395265010279400396480032461") < smooth < ball("114.395265010279400396480033290")
    height_source = "Arb ordinate with endpoint counts and smooth midpoint equation"
    if certificate is not None:
        density = load("landau-ordinate-density-correction")
        proof = density["height_replay"](certificate)
        height_source = proof["certificate_sha256"]
        rows = [json.loads(line) for line in certificate.read_bytes().splitlines()]
        for kind, height in (("prime_height", gamma.imag), ("smooth_height", smooth)):
            left, right = next(row["height_e27"] for row in rows
                               if row["kind"] == kind and row["index"] == 36)
            assert ball(Fraction(left, 10**27)) < height < ball(Fraction(right, 10**27))
    assert ball("-0.075044094826687631") < gamma.imag-smooth < ball("-0.075044094826687630")

    def witness(h):
        a = contrast(h*gamma.imag, frequencies, amplitude)[0]
        g = contrast(h*smooth, frequencies, amplitude)[0]
        scale = 10**8
        readings = {"actual_D": a, "smooth_D": g, "difference_D": a-g,
                    "actual_D_squared": a*a, "smooth_D_squared": g*g}
        result = {}
        for key, value in readings.items():
            lower = int((scale*value.lower()).floor().unique_fmpz())
            upper = int((scale*value.upper()).ceil().unique_fmpz())
            assert ball(Fraction(lower, scale)) < value < ball(Fraction(upper, scale))
            result[key] = value.str(24)
            result[key + "_e8"] = [lower, upper]
        return result

    return {"height_source": height_source, "gamma": gamma.imag.str(26), "g": smooth.str(26),
            "h=1": witness(1), "h=75": witness(75)}


def finite_prefix(frequencies, amplitude, square_constant):
    receiver = load("height-residual-lcm-receiver")
    with redirect_stdout(sys.stderr):
        actual, smooth, counts = receiver["catalogs"]()
    count = counts[CUTOFF]
    assert count == 39424
    sums = {m: [[acb(0), acb(0), acb(0)] for _ in range(2)] for m in CARRIERS}
    log_m = {m: arb(m).log() for m in CARRIERS}
    for gamma, g in zip(actual[:count], smooth[:count], strict=True):
        d, _ = contrast(gamma, frequencies, amplitude)
        v, dv = contrast(g, frequencies, amplitude)
        displacement = gamma-g
        for m, omega in log_m.items():
            e_gamma, e_g = acb(0, omega*gamma).exp(), acb(0, omega*g).exp()
            for j, (a_value, g_value, derivative) in enumerate(((d, v, dv), (d*d, v*v, 2*v*dv))):
                total = sums[m][j]
                total[0] += e_gamma*a_value
                total[1] += e_g*g_value
                total[2] += displacement*e_g*acb(derivative, omega*g_value)

    carriers = {}
    for m, prime in CARRIERS.items():
        atom = -arb(prime).log()/(2*arb.pi()*arb(m).sqrt()) if prime else arb(0)
        carriers[m] = {}
        for name, total, mean in zip(("D", "D_squared"), sums[m], (0, square_constant), strict=True):
            a, g, linear = (value/CUTOFF for value in total)
            full, main = a-g, atom*ball(mean)
            carriers[m][name] = {key: value.str(16) for key, value in (
                ("actual", a), ("smooth", g), ("difference", full), ("linear", linear),
                ("main_term", main), ("full_minus_main", full-main),
                ("linear_minus_main", linear-main), ("full_minus_linear", full-linear),
            )}
    return {"cutoff": CUTOFF, "count": count, "h": 1, "carriers": carriers}


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the exact and interval checks are enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--height-certificate", type=Path, help="published prime/smooth witness for index 36")
    parser.add_argument("--finite", action="store_true", help="also replay the fixed T=32768 prefix")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    model = load("free-torus-magnetic-cover")["load_magnetic"]()
    result, amplitude, square_constant = square_replay(model)
    result["spin_traces_for_signs_pp_pm_mp_mm"] = spin_replay(model)
    a, b = clocks()
    frequencies = [(p*a, q*b, n) for (p, q), n in DIFFERENCES.items()]
    amplitude = ball(amplitude)
    result["index_36"] = index36(args.height_certificate, frequencies, amplitude)
    if args.finite:
        result["fixed_prefix"] = finite_prefix(frequencies, amplitude, square_constant)
    print(json.dumps(result, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
