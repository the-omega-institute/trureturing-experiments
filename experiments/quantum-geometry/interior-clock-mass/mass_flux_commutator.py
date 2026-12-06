"""Replay the two-carrier chiral mass commutator in dimensionless units."""
from cmath import exp as cexp
from math import cos, exp, fsum, isclose, pi, sin, sqrt


def window(u):
    """Unit-height smooth bump supported on [-1,1] and its first three derivatives."""
    s = 1 - u * u
    if s <= 0:
        return 0.0, 0.0, 0.0, 0.0
    w = exp(1 - 1 / s)
    h1 = -2 * u / s**2
    h2 = -2 / s**2 - 8 * u**2 / s**3
    h3 = -24 * u / s**3 - 48 * u**3 / s**4
    return w, w * h1, w * (h2 + h1**2), w * (h3 + 3 * h1 * h2 + h1**3)


def quadratures(k, samples, modes):
    width = 2 * pi / samples
    bracket, forward, reverse = [], [], []
    w_squared, slope_squared = [], []
    signals = []
    for j in range(samples):
        u = -pi + (j + 0.5) * width
        if abs(u) >= 1:
            continue
        w, d1, d2, d3 = window(u)
        co, si = cos(k * u), sin(k * u)
        f, g = w * co, w * si
        fp, gp = d1 * co - k * g, d1 * si + k * f
        cosine_part = d3 - 3 * k**2 * d1
        sine_part = k**3 * w - 3 * k * d2
        forward.append((cosine_part * co + sine_part * si) * g)
        reverse.append((cosine_part * si - sine_part * co) * f)
        bracket.append(f * gp - fp * g)
        w_squared.append(w**2)
        slope_squared.append(d1**2)
        signals.append((u, f, g))

    # Only the quadrature interval is made periodic. The bump vanishes near its ends.
    terms = []
    for n in range(1, modes + 1):
        fn = gn = 0j
        for u, f, g in signals:
            phase = cexp(-1j * n * u) / samples
            fn += f * phase
            gn += g * phase
        terms.append(n**3 * (fn * gn.conjugate()).imag)
    return (
        width * fsum(bracket), width * fsum(forward), width * fsum(reverse),
        4 * pi * fsum(terms), width * fsum(w_squared), width * fsum(slope_squared),
    )


def check(actual, expected, tol=2e-10):
    if not isclose(actual, expected, abs_tol=tol, rel_tol=0):
        raise AssertionError(f"observed {actual:.16g}, expected {expected:.16g} within {tol}")


def finite_clock():
    # Diagonal of aa† − a†a from the actual truncated lowering amplitudes.
    links = [0.0] + [sqrt(n) for n in range(1, 8)] + [0.0]
    diagonal = [hi**2 - lo**2 for lo, hi in zip(links, links[1:])]
    for entry in diagonal[:-1]:
        check(entry, 1)
    check(diagonal[-1], -7)
    check(fsum(diagonal), 0)
    print("Eight-level commutator diagonal:", [round(entry) for entry in diagonal])


def main():
    carriers = (1, 3)
    normalized = {0: [], 2: []}
    for k in carriers:
        bracket, cocycle, reverse, fourier, norm, slope = quadratures(k, 4096, 256)
        check(bracket, k * norm)
        check(cocycle, k * (3 * slope + k**2 * norm) / 2)
        check(reverse, -cocycle)
        check(fourier, cocycle, 2e-8)
        print(f"k={k}  bracket={bracket:.12f}  cocycle={cocycle:.12f}"
              f"  Fourier residual={fourier - cocycle:+.2e}")
        for stress, results in normalized.items():
            results.append((stress * bracket + cocycle / (24 * pi)) / k)
    expected = (carriers[1]**2 - carriers[0]**2) * norm / (48 * pi)
    differences = []
    for stress, (low, high) in normalized.items():
        difference = high - low
        check(difference, expected)
        differences.append(difference)
        print(f"<T>={stress}  low={low:.12f}  high={high:.12f}  difference={difference:.12f}")
    check(differences[1] - differences[0], 0)
    finite_clock()


if __name__ == "__main__":
    main()
