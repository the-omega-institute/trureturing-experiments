#!/usr/bin/env python3
"""Cycle 9 interval certificates. Requires Python and python-flint 0.9.0.

Run: /tmp/burnol-cycle8/venv/bin/python -u /tmp/cycle9-arb/verify_cycle9.py
The only arithmetic outside Arb/Acb is exact integer and rational arithmetic.
"""
from dataclasses import dataclass
from fractions import Fraction
from functools import cache, reduce
from itertools import product
from math import gcd, lcm
import platform

import flint
from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq, fmpq_mat, fmpq_poly, fmpz_poly

COEFF = (1, -6, 13, -12, 4)
PAIRS = ((1, 1), (1, 2), (2, 3))
RESULTS = {}


def q(numerator, denominator=1):
    return arb(fmpq(numerator, denominator))


def emit(label, value, group, show=True):
    assert label not in RESULTS and value.is_finite(), (label, value)
    RESULTS[label] = (group, value)
    if show:
        print(f"  {label} = {value}")
    return value


def emit_row(prefix, items, group):
    for name, value in items.items():
        emit(prefix + "." + name, value, group, show=False)
    print(" ", prefix, " ".join(f"{name}={value}" for name, value in items.items()))


def enclosing_error(bound):
    return arb(0, bound.abs_upper())


def check(label, got, expected, group, tolerance=None):
    if tolerance is None:
        tolerance = arb("1e-63")
    difference = got - expected
    assert difference.contains(0) and difference.abs_upper() < tolerance, (label, difference)
    emit_row(label, {"value": got, "residual": difference}, group)


def positive_max(values):
    return reduce(arb.max, values)


def exp(z, *, analytic):
    # acb.exp has no analytic keyword. It is entire on every finite complex box.
    if analytic and not z.is_finite():
        return acb("nan")
    return z.exp()


def cos(z, *, analytic):
    # acb.cos has no analytic keyword. It is entire on every finite complex box.
    if analytic and not z.is_finite():
        return acb("nan")
    return z.cos()


def integrate(callback, left, right):
    tolerance = arb(2) ** (12 - ctx.prec)
    value = acb.integral(callback, left, right, abs_tol=tolerance, rel_tol=tolerance,
                         eval_limit=300000, depth_limit=35)
    assert value.is_finite() and value.imag.contains(0), (left, right, value)
    assert value.real.rad() < arb(2) ** (30 - ctx.prec), (left, right, value)
    return value.real


@cache
def cot_sum(p, q_):
    # Pair k and q-k, whose residues sum to q and cotangents have opposite signs.
    return sum((2 * (k * p % q_) - q_) * q(k, q_).cot_pi()
               for k in range(1, (q_ + 1) // 2)) / q_


@cache
def nb_coprime(a, b):
    constant = (2 * arb.pi()).log() - arb.const_euler()
    if a == b:
        return constant
    return (constant * (a + b) + (a - b) * q(b, a).log()
            - arb.pi() * (cot_sum(a, b) + cot_sum(b, a))) / (2 * a * b)


def nb(a, b):
    d = gcd(a, b)
    return nb_coprime(min(a, b) // d, max(a, b) // d) / d


@cache
def pc_coprime(a, b):
    return sum(cr * cs * nb(a << r, b << s)
               for r, cr in enumerate(COEFF) for s, cs in enumerate(COEFF))


def pc(a, b):
    d = gcd(a, b)
    return pc_coprime(min(a, b) // d, max(a, b) // d) / d


def wave_value(u, a):
    # Sum c_r/(2^r a) = 0, so the affine slope vanishes identically.
    return -sum(c * (u // (a << r)) for r, c in enumerate(COEFF))


def trigamma_gram(a, b, cancelled):
    period = (16 if cancelled else 1) * lcm(a, b)
    cuts = sorted(set(range(0, period + 1, a)) | set(range(0, period + 1, b)))
    total = arb(0)
    panels = 0
    for lo, hi in zip(cuts, cuts[1:]):
        if cancelled:
            weight = wave_value(lo, a) * wave_value(lo, b)
            if weight == 0:
                continue
            assert lo > 0
        else:
            floor_a, floor_b = lo // a, lo // b

        def callback(t, analytic):
            shift = t + int(lo == 0)
            # psi_1(shift) = zeta(2, shift), analytic in Re(shift) > 0.
            if analytic and not shift.real > 0:
                return acb("nan")
            trigamma = acb(2).zeta(shift)
            if cancelled:
                return weight * trigamma
            if lo == 0:
                # Remove the pole at t=0 exactly before calling the integrator.
                return q(period * period, a * b) * (1 + t**2 * trigamma)
            return (q(period, a) * t - floor_a) * (q(period, b) * t - floor_b) * trigamma

        total += integrate(callback, q(lo, period), q(hi, period))
        panels += 1
    return total / period, panels


def mellin_pc(a, b, limit):
    ln2, log_ratio, pi = arb(2).log(), q(b, a).log(), arb.pi()
    imaginary = acb(0, 1)
    normalizer = 2 * pi * arb(a * b).sqrt()
    c = 3 / arb(2).sqrt()

    def callback(t, analytic):
        s_plus = q(1, 2) + imaginary * t
        s_minus = q(1, 2) - imaginary * t
        # The two analytic continuations of the conjugate factors have poles
        # off the real path. Reject every analytic box that could hit either.
        if analytic and (s_plus.contains(1) or s_minus.contains(1)):
            return acb("nan")
        z_plus, z_minus = s_plus.zeta(), s_minus.zeta()
        phase = exp(imaginary * log_ratio * t, analytic=analytic)
        # Complex cosine is entire and its Acb method has no analytic keyword.
        amplitude = (2 * cos(ln2 * t, analytic=analytic) - c)**4
        return phase * amplitude * z_plus * z_minus / (normalizer * s_plus * s_minus)

    # The -t and +t integrals are complex conjugates on the real line.
    # Project to the real part only after each genuinely complex integration.
    tolerance = arb(2) ** (12 - ctx.prec)
    half_integral = acb(0)
    for lo in range(0, limit, 4):
        value = acb.integral(callback, lo, min(lo + 4, limit),
                             abs_tol=tolerance, rel_tol=tolerance,
                             eval_limit=300000, depth_limit=35)
        assert value.is_finite() and value.real.rad() < arb(2) ** (30 - ctx.prec), (lo, value)
        half_integral += value
    return 2 * half_integral.real


def independent_mellin_tail(a, b, limit):
    # For g(y)=e^(-y/2) P(e^y), clip to e^y < N. This makes the variation
    # finite, giving |Fourier(g_clipped)(t)| <= TV/|t|. The omitted L2 norm
    # is <= max|P|/sqrt(N). Triangle inequality in spectral L2 then gives
    # an independent tail bound. Dilation scales its square by 1/a or 1/b.
    maximum = max(abs(wave_value(k, 1)) for k in range(16))
    candidates = []
    for cutoff in (2, 3, 4, 5, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 256):
        variation = arb(0)
        for k in range(1, cutoff):
            current, previous = wave_value(k, 1), wave_value(k - 1, 1)
            left, right = 1 / arb(k).sqrt(), 1 / arb(k + 1).sqrt()
            variation += abs(current - previous) * left + abs(current) * (left - right)
        variation += abs(wave_value(cutoff - 1, 1)) / arb(cutoff).sqrt()
        candidates.append((variation / (arb.pi() * limit).sqrt()
                           + maximum / arb(cutoff).sqrt())**2)
    return reduce(arb.min, candidates) / arb(a * b).sqrt()


def verify_wavelet():
    print("NBB identities, trigamma and Mellin–Plancherel")
    z = fmpz_poly([0, 1])
    polynomial = fmpz_poly(list(COEFF))
    assert polynomial == (1 - z)**2 * (1 - 2*z)**2
    for root in (fmpq(1), fmpq(1, 2)):
        assert polynomial(root) == polynomial.derivative()(root) == 0
    constant = sum(Fraction(c, 2**r) for r, c in enumerate(COEFF))
    logarithm = sum(Fraction(r*c, 2**r) for r, c in enumerate(COEFF))
    assert constant == logarithm == 0
    print("  exact polynomial, double roots, support and integral coefficients all pass")
    ln2, sqrt2 = arb(2).log(), arb(2).sqrt()
    for t in (arb(0), q(1, 2), arb(1), q(-13, 4), arb(25), arb(100), q(25, 24).log()):
        phase = (-acb(0, ln2) * t).exp()
        zz = phase / sqrt2
        lhs = sum(c * zz**r for r, c in enumerate(COEFF))
        rhs = phase**2 * (2 * (t * ln2).cos() - 3 / sqrt2)**2
        # z^-1 + 2z = 2 sqrt(2) cos(t ln 2); (1-z)(1-2z)=z(z^-1+2z-3).
        delta = lhs - rhs
        assert delta.contains(0) and delta.real.abs_upper() + delta.imag.abs_upper() < arb("1e-63")
        emit(f"D2 residual t={t.str(12, radius=False)}", abs(delta), "wavelet")
    c_min = emit("c_min", (3 / sqrt2 - 2)**4, "wavelet")
    c_max = emit("c_max", (3 / sqrt2 + 2)**4, "wavelet")
    assert 3 / sqrt2 > 2
    limit = 128
    for a, b in sorted(set(PAIRS) | {(2, 2), (3, 3)}):
        for cancelled, closed in ((False, nb), (True, pc)):
            integrated, panels = trigamma_gram(a, b, cancelled)
            name = "PC" if cancelled else "NB"
            print(f"  {name} ({a},{b}) nonzero trigamma panels={panels}")
            check(f"{name} trigamma ({a},{b})", integrated, closed(a, b), "trigamma")
    tails = {}
    for a, b in sorted(set(PAIRS) | {(2, 2), (3, 3)}):
        full = pc(a, b)
        finite = mellin_pc(a, b, limit)
        tail = full - finite
        tails[a, b] = tail
        bound = independent_mellin_tail(a, b, limit)
        assert abs(tail) < bound, (a, b, tail, bound)
        if a == b:
            assert tail > 0 and finite > 0, (a, tail, finite)
        emit_row(f"PC Mellin T={limit} ({a},{b})",
                 {"full": full, "window": finite, "signed_tail": tail, "BV_upper": bound}, "Mellin")
    for a, b in PAIRS:
        if a != b:
            bound = (tails[a, a] * tails[b, b]).sqrt()
            assert abs(tails[a, b]) < bound
            emit(f"Mellin tail Cauchy upper ({a},{b})", bound, "Mellin")
    return c_min, c_max


def sch(u):
    return (1 - q(14, 17) * u**2 + q(1, 17) * u**4) * (-u**2 / 4).exp()


def gaussian_tail(power, alpha, x):
    # Upper bound for integral_x^infinity v^power exp(-alpha*v^2) dv.
    core = (-alpha * x**2).exp() / (2 * alpha)
    moment = core / x if power % 2 == 0 else core
    for p in range(2 + power % 2, power + 1, 2):
        moment = x**(p - 1) * core + (p - 1) * moment / (2 * alpha)
    return moment


def verify_schwartz():
    print("Schwartz identities and integrals with Gaussian tails")
    t = fmpq_poly([0, 1])
    moment2, moment4, moment6 = fmpq(1, 2), fmpq(3, 4), fmpq(15, 8)
    mass = moment4 + moment2 / 2 + fmpq(1, 16)
    second = moment6 + moment4 / 2 + moment2 / 16
    assert mass == fmpq(17, 16) and second / mass == fmpq(73, 34)
    # Gaussian Fourier transform using d^2/du^2 and d^4/du^4.
    d2 = t*t/4 - fmpq(1, 2)
    d4 = t**4/16 - 3*t*t/4 + fmpq(3, 4)
    assert (d4 - d2/2 + fmpq(1, 16)) / mass == fmpq_poly([1, 0, fmpq(-14,17), 0, fmpq(1,17)])
    assert (t - 7)**2 - 32 == t*t - 14*t + 17
    assert 1 + fmpq(1, 4) - fmpq(5, 4) == 0
    pi = arb.pi()
    f0 = 17 / (32 * pi.sqrt())
    normalizer = (2 * pi).sqrt()
    emit_row("Schwartz constants", {"F(0)": f0, "variance": q(73, 34)}, "Schwartz")

    def phi(z, *, analytic):
        return (z**2 - q(5, 4)) * exp(-z**2 / 2, analytic=analytic) / normalizer

    for u in (arb(0), q(1, 2), arb(1), arb(2), q(25, 24).log()):
        def inverse_fourier(t, analytic):
            # This whole integrand is entire. Cosine uses Acb's entire method.
            return (t**2 + q(1, 4))**2 * exp(-t**2, analytic=analytic) * cos(t*u, analytic=analytic)

        def convolution(v, analytic):
            return phi(v + u, analytic=analytic) * phi(v, analytic=analytic)

        label = f"u={u.str(12, radius=False)}"
        # (t^2+1/4)^2 <= 2t^4 for t>=16. On the convolution tails set
        # w=v+u/2, so |w|>=23 and |u|/2<=1. The product is <=25 w^4.
        fourier_tail = 4 * gaussian_tail(4, arb(1), arb(16)) / (2*pi*f0)
        convolution_tail = 50 * gaussian_tail(4, arb(1), arb(23)) / (2*pi)
        fourier = integrate(inverse_fourier, -16, 16) / (2*pi*f0)
        conv = integrate(convolution, -24, 24)
        check("Sch Fourier " + label, fourier + enclosing_error(fourier_tail), sch(u), "Schwartz")
        check("Sch convolution " + label, conv + enclosing_error(convolution_tail), f0*sch(u), "Schwartz")
    for sign in (-1, 1):
        def tilted(v, analytic):
            return phi(v, analytic=analytic) * exp(sign * v / 2, analytic=analytic)

        # Complete the square with w=v-sign/2. For |w|>=23.5 the
        # polynomial is bounded by 5w^2 and the exponential by e^(1/8)e^(-w^2/2).
        tail = 10 * q(1, 8).exp() * gaussian_tail(2, q(1, 2), q(47, 2)) / normalizer
        check(f"Sch tilted sign={sign}", integrate(tilted, -24, 24) + enclosing_error(tail),
              arb(0), "Schwartz")
    for inner, outer in product((-1, 1), repeat=2):
        root = outer * (7 + inner * 4 * arb(2).sqrt()).sqrt()
        check(f"Sch zero ({inner},{outer})", sch(root), arb(0), "Schwartz")
        emit(f"Sch root ({inner},{outer})", root, "Schwartz")
    # All real deltas: 1-cos(t delta) <= (t delta)^2/2 against the
    # nonnegative Fourier density. The exact variance was checked above.
    for delta in (arb(0), q(245, 243).log(), q(25, 24).log(), q(1, 2), arb(1), arb(2), arb(8)):
        margin = q(73, 68) * delta**2 - (1 - sch(delta))
        assert margin > 0 or margin.is_zero()
        emit(f"Sch quadratic bound margin delta={delta.str(12, radius=False)}", margin, "Schwartz")


@dataclass(frozen=True)
class Partition:
    label: str
    window: tuple
    eliminated: tuple
    left: tuple
    right: tuple

    def closest(self):
        ratios = [(Fraction(max(a, b), min(a, b)), a, b)
                  for a, b in product(self.left, self.right)]
        gap = min(ratio for ratio, _, _ in ratios)
        return [(a, b) for ratio, a, b in ratios if ratio == gap], q(gap.numerator, gap.denominator).log()


def partitions():
    def make(label, removed, left, right, window=None):
        left, right, removed = set(left), set(right), set(removed)
        assert left and right and removed and not (left & right or left & removed or right & removed)
        used = left | right | removed
        window = used if window is None else set(window)
        assert used <= window
        return Partition(label, tuple(sorted(window)), tuple(sorted(removed)),
                         tuple(sorted(left)), tuple(sorted(right)))

    def box(p, q_, bound=2):
        return {p**a * q_**b for a, b in product(range(bound + 1), repeat=2)} - {1}

    def smooth(p, q_, bound):
        return {n for n in box(p, q_, bound.bit_length()) if n <= bound}

    window27 = {2**a * 3**b * 5**c for a, b, c in product(range(3), repeat=3)}
    pivot = {1, 2, 4}
    left4 = {2**a * 3**b for a in range(3) for b in (1, 2)}
    right4 = {2**a * 5**c for a in range(3) for c in (1, 2)}
    left7, right7 = smooth(2, 3, 256), smooth(5, 7, 256)
    enlarged = set(range(1, 10))
    left8, right8 = smooth(3, 5, 130), smooth(7, 11, 130)
    print(f"  enumerated L7 branches={len(left7)}+{len(right7)}, L8 branches={len(left8)}+{len(right8)}")
    assert (len(left7), len(right7), len(left8), len(right8)) == (27, 8, 10, 5)
    specs = [
        make("L1", {2}, {1}, {3}),
        make("L2", {1}, {2}, {3}),
        make("L3", {1}, box(2, 3), box(5, 7)),
        make("L4", pivot, left4, right4, window27),
        make("L5", pivot, {3}, {n for n in window27 if n > 4}, window27),
        make("L6", {1}, {3**a for a in range(1, 6)}, {2**b for b in range(1, 9)}),
        make("L7a", {1}, left7, right7),
        make("L7b", enlarged, left7-enlarged, right7-enlarged),
        make("L8", {1}, left8, right8),
        make("L9", {1}, {3**a for a in range(1, 13)}, {2**b for b in range(1, 20)}),
    ]
    assert [len(p.window) for p in specs] == [3, 3, 17, 27, 27, 14, 36, 36, 16, 32]
    return specs


def block(matrix, rows, columns, matrix_type=arb_mat):
    return matrix_type([[matrix[i, j] for j in columns] for i in rows])


def symmetric(matrix):
    # The exact matrix is symmetric. Intersect the two independent enclosures.
    n = matrix.nrows()
    return arb_mat([[matrix[i, j].intersection(matrix[j, i]) for j in range(n)] for i in range(n)])


def cholesky(matrix, approximate=False):
    n = matrix.nrows()
    lower = arb_mat(n, n)
    for i in range(n):
        for j in range(i + 1):
            residual = matrix[i, j] - sum(lower[i, k] * lower[j, k] for k in range(j))
            if approximate:
                residual = residual.mid()
            if i == j:
                assert residual > 0, (n, i, residual)
                entry = residual.sqrt()
            else:
                entry = residual / lower[j, j]
            lower[i, j] = entry.mid() if approximate else entry
    return lower


def solve_lower(lower, rhs):
    # Forward substitution preserves the known triangular structure.
    solution = arb_mat(rhs.nrows(), rhs.ncols())
    for i in range(rhs.nrows()):
        for j in range(rhs.ncols()):
            remainder = rhs[i, j] - sum(lower[i, k] * solution[k, j] for k in range(i))
            solution[i, j] = remainder / lower[i, i]
    return solution


def identity(n):
    result = arb_mat(n, n)
    for i in range(n):
        result[i, i] = 1
    return result


def precondition(matrix):
    # Use exact dyadic points for the change of basis. It stays triangular
    # with positive diagonal. All certificates use the original Arb balls
    # transformed by this basis, and thus retain all input uncertainty.
    n = matrix.nrows()
    midpoint = arb_mat([[matrix[i, j].mid() for j in range(n)] for i in range(n)])
    inverse = solve_lower(cholesky(midpoint, approximate=True), identity(n))
    transform = arb_mat([[inverse[i, j].mid() for j in range(n)] for i in range(n)])
    reduced = symmetric(transform * matrix * transform.transpose())
    return transform, cholesky(reduced)


def whiten(aa, cross, bb, preconditioned=False):
    if preconditioned:
        ra, la = precondition(aa)
        rb, lb = precondition(bb)
        cross = ra * cross * rb.transpose()
    else:
        la, lb = cholesky(aa), cholesky(bb)
    return solve_lower(lb, solve_lower(la, cross).transpose()).transpose()


def largest_by_cholesky(matrix):
    # Approximate eigenvectors only propose a Rayleigh witness. The witness
    # gives a rigorous lower bound, and positive definiteness of U I - M
    # gives a rigorous upper bound. This also handles repeated eigenvalues.
    n = matrix.nrows()
    estimates, vectors = acb_mat(matrix).eig(right=True, algorithm="approx")
    column = max(range(n), key=lambda i: estimates[i].real)
    parts = [[getattr(vectors[i, column], part).mid() for i in range(n)]
             for part in ("real", "imag")]
    direction = max(parts, key=lambda v: sum(x*x for x in v).mid())
    v = arb_mat([[x] for x in direction])
    rayleigh = (v.transpose() * matrix * v)[0, 0] / (v.transpose() * v)[0, 0]
    scale = positive_max([arb(1), abs(rayleigh)])
    uncertainty = positive_max([entry.rad() for entry in matrix.entries()])
    step = (max(uncertainty * n, scale * arb(2)**(20 - ctx.prec))).upper()
    for _ in range(ctx.prec // 4):
        upper = (rayleigh.upper() + step).upper()
        shifted = arb_mat(n, n)
        for i in range(n):
            shifted[i, i] = upper
        try:
            cholesky(shifted - matrix)
        except AssertionError:
            step *= 16
        else:
            return rayleigh.lower().union(upper)
    raise ArithmeticError("Unable to certify the largest symmetric eigenvalue")


def eigen_extrema(matrix):
    if matrix.nrows() == 1:
        return matrix[0, 0], matrix[0, 0]
    matrix = symmetric(matrix)
    try:
        roots = acb_mat(matrix).eig(multiple=True)
    except ValueError:
        return -largest_by_cholesky(-matrix), largest_by_cholesky(matrix)
    assert len(roots) == matrix.nrows()
    assert all(root.is_finite() and root.imag.contains(0) for root in roots)
    real = [root.real for root in roots]
    return reduce(arb.min, real), positive_max(real)


def spectral_norm(matrix):
    if matrix.nrows() > matrix.ncols():
        matrix = matrix.transpose()
    gram = matrix * matrix.transpose()
    largest = eigen_extrema(gram)[1]
    assert largest > 0
    return largest.sqrt()


def kernel_matrix(kernel, window, matrix_type=arb_mat):
    pairs = {(a, b): kernel(a, b) for a in window for b in window if a <= b}
    return matrix_type([[pairs[min(a, b), max(a, b)] for b in window] for a in window])


def schur(matrix, partition, exact=False, condition_pivot=False):
    indices = {value: index for index, value in enumerate(partition.window)}
    ii = [indices[value] for value in partition.eliminated]
    pp = [indices[value] for value in partition.left + partition.right]
    matrix_type = fmpq_mat if exact else arb_mat
    pivot = block(matrix, ii, ii, matrix_type)
    cross = block(matrix, pp, ii, matrix_type)
    if condition_pivot:
        transform, _ = precondition(pivot)
        pivot = symmetric(transform * pivot * transform.transpose())
        cross = cross * transform.transpose()
    return block(matrix, pp, pp, matrix_type) - cross * pivot.solve(cross.transpose())


def extracted(s, partition):
    n = len(partition.left)
    aa, bb = range(n), range(n, n + len(partition.right))
    return block(s, aa, aa), block(s, aa, bb), block(s, bb, bb)


def raw_nb_summary(partition, gram):
    raw = symmetric(schur(gram, partition))
    cross = extracted(raw, partition)[1]
    expected = {
        "L1": ((1, 3), "0.034614", "0.034614"),
        "chapter-4": ((2, 6), "0.017307", "0.020354"),
        "L3": ((4, 5), "0.102794", "0.341151"),
        "L4": ((9, 10), "0.036008", "0.112024"),
        "chapter-27": ((9, 10), "0.036008", "0.147307"),
        "L5": ((3, 6), "0.031379", "0.053495"),
    }
    candidates = {(a, b): cross[i, j] for i, a in enumerate(partition.left)
                  for j, b in enumerate(partition.right)}
    best = max(candidates, key=lambda pair: abs(candidates[pair]).mid())
    assert all(abs(candidates[best]) > abs(value) for pair, value in candidates.items() if pair != best)
    norm = spectral_norm(cross)
    if partition.label in expected:
        pair, entry6, norm6 = expected[partition.label]
        assert pair == best
        assert abs(candidates[best] - arb(entry6)) < q(1, 2_000_000)
        assert abs(norm - arb(norm6)) < q(1, 2_000_000)
    if partition.label == "chapter-4":
        other = candidates[1, 6]
        assert abs(other - arb("-0.010712")) < q(1, 2_000_000)
        emit("chapter-4 raw NB S(1,6)", other, "raw NB")
    emit_row(f"{partition.label} raw NB strongest={best}", {"signed": candidates[best], "norm": norm},
             "raw NB")


def verify_ap(name, sigma, partition, cross, left_block, right_block):
    label = partition.label
    prefix = label + " " + name
    values = [abs(value) for value in cross.entries()]
    maximum = positive_max(values)
    if label not in {"L1", "L5"}:
        # Conditioning on the shared prime coordinates factors out the two
        # branch factors. L7b subsequently eliminates nodes within each block.
        assert all(value.contains(0) for value in cross.entries())
        assert maximum.contains(0) and maximum.rad() < arb("1e-70")
        emit_row(prefix, {"max": maximum, "norm": arb(0), "cos": arb(0)}, "AP")
        return
    if label == "L1":
        power = q(1, 3)**sigma
        expected = power * (1 - q(1, 2)**(2*sigma))
        assert (cross[0, 0] - expected).contains(0)
    else:
        def exponents(n):
            for a, b, c in product(range(3), repeat=3):
                if 2**a * 3**b * 5**c == n:
                    return a, b, c
            raise ValueError(n)

        for j, n in enumerate(partition.right):
            a, b, c = exponents(n)
            expected_entry = q(1, 2**a * 5**c)**sigma * (q(1, 3**abs(b-1))**sigma
                                                            - q(1, 3**(b+1))**sigma)
            residual = cross[0, j] - expected_entry
            assert residual.contains(0) and residual.abs_upper() < arb("1e-70"), (n, residual)
        best_index = partition.right.index(6)
        assert all(values[best_index] > value for j, value in enumerate(values) if j != best_index)
        expected = q(1, 2)**sigma * (1 - q(1, 9)**sigma)
    assert maximum > 0 and (maximum - expected).contains(0)
    whitened = whiten(left_block, cross, right_block)
    cosine = spectral_norm(whitened)
    assert 0 < cosine < 1
    emit_row(prefix, {"max": maximum, "exact_formula": expected, "norm": spectral_norm(cross),
                      "cos": cosine}, "AP")


def benchmark(c_min, c_max):
    print("Schur benchmarks and symmetric eigenvalue certificates")
    specs = partitions()
    for partition in specs:
        label, window = partition.label, partition.window
        closest, gap = partition.closest()
        i_outside = set(window) - set(partition.eliminated + partition.left + partition.right)
        print(f"  {label} V={len(window)} I={partition.eliminated} A={partition.left} B={partition.right}"
              f" outside A,I,B={len(i_outside)} closest={closest}")
        emit(f"{label} log gap", gap, "geometry")
        lap_exact = kernel_matrix(lambda a, b: fmpq(a, b), window, fmpq_mat)
        exact_s = schur(lap_exact, partition, exact=True)
        is_lap_zero = all(exact_s[i, len(partition.left) + j] == 0
                          for i, j in product(range(len(partition.left)), range(len(partition.right))))
        kernels = [("Lap", arb_mat(lap_exact)),
                   ("Sch", kernel_matrix(lambda a, b: sch(q(a, b).log()), window))]
        if label != "L9":
            g_nb, g_pc = kernel_matrix(nb, window), kernel_matrix(pc, window)
            lower = cholesky(g_nb)
            quotient = solve_lower(lower, solve_lower(lower, g_pc).transpose()).transpose()
            lo, hi = eigen_extrema(quotient)
            assert c_min < lo and hi < c_max
            if len(window) > 1:
                assert lo < hi
            emit_row(f"{label} Loewner eigenvalues", {"min": lo, "max": hi}, "Loewner")
            raw_nb_summary(partition, g_nb)
            for name, raw in (("NB", g_nb), ("PC", g_pc)):
                factors = [raw[i, i].sqrt() for i in range(len(window))]
                kernels.append((name, arb_mat([[arb(1) if i == j else raw[i, j] / (factors[i] * factors[j])
                                                for j in range(len(window))] for i in range(len(window))])))
        for numerator, denominator in ((3, 4), (1, 2)):
            sigma = q(numerator, denominator)
            matrix = kernel_matrix(lambda a, b: q(gcd(a, b), lcm(a, b))**sigma, window)
            s = symmetric(schur(matrix, partition))
            aa, ab, bb = extracted(s, partition)
            verify_ap(f"AP{numerator}/{denominator}", sigma, partition, ab, aa, bb)

        for name, matrix in kernels:
            s = symmetric(schur(matrix, partition, condition_pivot=(name == "Sch")))
            if name == "Sch":
                precondition(s)
            else:
                cholesky(s)
            aa, ab, bb = extracted(s, partition)
            whitened = whiten(aa, ab, bb, preconditioned=(name == "Sch"))
            if name == "Lap" and is_lap_zero:
                assert all(x.contains(0) for x in ab.entries() + whitened.entries())
                maximum = norm = cosine = arb(0)
            else:
                maximum = positive_max(map(abs, ab.entries()))
                norm, cosine = spectral_norm(ab), spectral_norm(whitened)
                assert cosine > 0, (label, name, cosine)
                # The positive definite joint block was certified above, so
                # the Schur inequality gives strict cos < 1 even if rounding
                # makes the independent eigenvalue ball straddle 1.
                assert not cosine > 1, (label, name, cosine)
                if not cosine < 1:
                    print(f"  {label} {name}: cos < 1 by the positive definite joint block")
            emit_row(f"{label} {name}", {"max": maximum, "norm": norm, "cos": cosine}, "Schur")
            for a, b in closest:
                ia, ib = partition.left.index(a), partition.right.index(b)
                eta_a, eta_b = aa[ia, ia], bb[ib, ib]
                survival = (eta_a * eta_b).sqrt()
                rho = abs(ab[ia, ib]) / survival
                if name == "Lap" and is_lap_zero:
                    assert rho.contains(0)
                    rho = arb(0)
                raw_corr = matrix[window.index(a), window.index(b)]
                bound = 1 - (1 - raw_corr) / survival
                # With P_I the orthogonal projection, the omitted term is
                # ||P_I(v_a-v_b)||^2/2 + (sqrt(eta_a)-sqrt(eta_b))^2/2.
                assert bound < rho or (bound == rho and rho.is_exact()), (label, name, a, b, bound, rho)
                if not (rho < cosine or (rho == cosine and rho.is_exact())):
                    # For one point on each side the canonical angle equals
                    # the pairwise angle by the scalar Cholesky formula.
                    assert len(partition.left) == len(partition.right) == 1 and rho.overlaps(cosine)
                emit_row(f"{label} {name} pair=({a},{b})",
                         {"K": raw_corr, "eta_A": eta_a, "eta_B": eta_b, "rho": rho, "1A": bound},
                         "Theorem 1A")
    window4 = (1, 2, 3, 6)
    extra = Partition("chapter-4", window4, (3,), (1, 2), (6,))
    raw_nb_summary(extra, kernel_matrix(nb, window4))
    window27 = next(p.window for p in specs if p.label == "L4")
    left27 = tuple(n for n in window27 if n not in (1, 2, 4) and n % 5)
    right27 = tuple(n for n in window27 if not n % 5)
    extra = Partition("chapter-27", window27, (1, 2, 4), left27, right27)
    raw_nb_summary(extra, kernel_matrix(nb, window27))


def verify_zigzag():
    print("Continued-fraction zigzag")
    log3, log2 = arb(3).log(), arb(2).log()
    complete_quotient = log3 / log2
    p0, p1, q0, q1 = 0, 1, 1, 0
    convergents = []
    for _ in range(5):
        term = int(complete_quotient.floor().unique_fmpz())
        p0, p1, q0, q1 = p1, term*p1+p0, q1, term*q1+q0
        convergents.append((q1, p1))
        complete_quotient = 1 / (complete_quotient - term)
    assert convergents[-2:] == [(5, 8), (12, 19)], convergents
    print(f"  convergents (denominator,numerator)={convergents}")
    a, b = 5, 8
    first_error, next_error = a*log3 - b*log2, 12*log3 - 19*log2
    assert first_error < 0 < next_error < -first_error < arb("0.05212") < arb("0.06")
    gaps, errors = [], []
    previous_right = None
    for j in range(1, 21):
        x, y = a*log3, b*log2
        error = x - y
        assert error > first_error or j == 1
        assert error < next_error and abs(error) < arb("0.05212")
        magnitude = -first_error if j == 1 else abs(error)
        left, right = x.min(y) - 1, x.max(y) + 1
        fields = {"error": error, "J_left": left, "J_right": right}
        if previous_right is not None:
            gap = left - previous_right
            assert gap > arb("3.3")
            gaps.append(gap)
            fields["corridor_gap"] = gap
        emit_row(f"zigzag {j:02d} pair=({a},{b})", fields, "zigzag")
        previous_right = right
        errors.append(magnitude)
        assert error < 0 or error > 0
        da, db = (12, 19) if error < 0 else (5, 8)
        a, b = a+da, b+db
    emit("zigzag max error", positive_max(errors), "zigzag")
    emit("zigzag min corridor gap", reduce(arb.min, gaps), "zigzag")


def run(precision):
    ctx.prec = precision
    for function in (cot_sum, nb_coprime, pc_coprime):
        function.cache_clear()
    RESULTS.clear()
    print(f"\n=== Arb precision {precision} bits ===", flush=True)
    limits = verify_wavelet()
    verify_schwartz()
    benchmark(*limits)
    verify_zigzag()
    print(f"=== PASS at {precision} bits ({len(RESULTS)} recorded balls) ===", flush=True)
    return dict(RESULTS)


def cross_precision(lower, higher):
    print("\n=== Cross-precision audit (256 vs 320 bits) ===")
    assert lower.keys() == higher.keys()
    totals = {}
    for label, (group, a) in lower.items():
        group_high, b = higher[label]
        assert group == group_high and a.overlaps(b), (label, a, b)
        measures = ((a.mid() - b.mid()).abs_upper(), a.rad(), b.rad())
        for category in (group, "ALL"):
            maxima = totals.setdefault(category, [(arb(0), label)] * len(measures))
            for i, measure in enumerate(measures):
                if measure > maxima[i][0]:
                    maxima[i] = (measure, label)
    for category, maxima in totals.items():
        names = ("midpoint difference upper", "256-bit max radius", "320-bit max radius")
        print(" ", category, " | ".join(f"{kind}={value.str(12, more=True)} ({label})"
                                       for kind, (value, label) in zip(names, maxima)))
    print("PASS all cross-precision enclosures overlap")


if __name__ == "__main__":
    assert __debug__, "Run with assertions enabled."
    assert flint.__version__ == "0.9.0"
    print(f"Python {platform.python_version()}, python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}")
    results_256 = run(256)
    results_320 = run(320)
    cross_precision(results_256, results_320)
