"""Replay the three-axis count and risk enclosures in C.8 with python-flint 0.9.0."""

from itertools import product
from math import comb, isqrt

from flint import acb, arb, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def gaussian(u):
    return (-u**2 / 128).exp()


def cosine_moments():
    """Full-spectrum W and phi from the angular-frequency Guinand–Weil formula."""
    pi = arb.pi()
    a, b = arb(2).log() / 2, arb(3).log() / 2
    indices = ((0, 0), (1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2),
               (2, 1), (2, -1), (1, 2), (1, -2), (2, 2), (2, -2))
    gamma_weights = []
    for k in range(96 * 64 + 1):
        u = arb(k) / 64
        weight = gaussian(u) * (acb(arb(1) / 4, u / 2).digamma().real - pi.log())
        gamma_weights.append(weight / 2 if k in (0, 96 * 64) else weight)

    prime_weights = []
    for p in range(2, 405):
        if any(p % divisor == 0 for divisor in range(2, 1 + isqrt(p))):
            continue
        n = p
        while n <= 404:
            prime_weights.append((arb(n).log(), arb(p).log() / arb(n).sqrt()))
            n *= p

    def kernel(u):
        return 8 * (-32 * u * u).exp() / (2 * pi).sqrt()

    readings = {}
    for i, j in indices:
        t = i * a + j * b
        pole = 2 * (arb(1) / 512).exp() * (t / 2).cosh()
        gamma = sum(w * (t * k / 64).cos() for k, w in enumerate(gamma_weights))
        prime = sum(w * (kernel(t - log_n) + kernel(t + log_n))
                    for log_n, w in prime_weights)
        # Covers the analytic truncation and quadrature bounds in C.8.
        readings[i, j] = (pole + gamma / (64 * pi) - prime) / 2 + arb(0, '1e-21')

    mass = readings[0, 0]
    return mass, {key: value / mass for key, value in readings.items()}


def count_laws(phi):
    a, b = phi[1, 0], phi[0, 1]
    c = (phi[1, 1] + phi[1, -1]) / 2
    s = a + b + c
    u = c + (a + b) / 2 + sum(phi[key] for key in ((2, 1), (2, -1), (1, 2), (1, -2))) / 4
    d = (1 + phi[2, 0] + phi[0, 2] + (phi[2, 2] + phi[2, -2]) / 2) / 4

    def cells(u, d):
        return tuple(cell / 8 for cell in (1 - s + u - d, 3 - s - u + 3*d,
                                            3 + s - u - 3*d, 1 + s + u + d))

    return cells(u, d), cells(a*b + (a + b)*c, a*b*c), c - a*b


def spectral_count_laws():
    """Independently sum the eight labelled events on the first 14 ordinates."""
    T = arb(64)
    zeros = [acb.zeta_zero(j).imag for j in range(1, 16)]
    require(zeros[13] < T < zeros[14], "The first 14 zero occurrences must exhaust (0, 64].")
    pi = arb.pi()
    tail = T**2 * gaussian(T) * (
        ((T / (2*pi)).log() + 1) / (2*pi*T)
        + arb('0.28') * (2*T.log() + arb(1)/2) / T**2
    )
    require(tail < arb('4.60e-13'), "Gaussian spectral tail exceeds its enclosure.")
    weights = [gaussian(gamma) for gamma in zeros[:14]]
    mass = sum(weights)
    omitted = arb(0).union(tail)
    a, b = arb(2).log() / 2, arb(3).log() / 2
    probabilities = []
    for gamma in zeros[:14]:
        x, y = (a * gamma).cos(), (b * gamma).cos()
        probabilities.append(((1 + y) / 2, (1 + x) / 2, (1 + x*y) / 2))
    marginal = [(sum(w * ps[j] for w, ps in zip(weights, probabilities)) + omitted)
                / (mass + omitted) for j in range(3)]

    def event(ps, bits):
        value = arb(1)
        for p, bit in zip(ps, bits):
            value *= p if bit else 1 - p
        return value

    shared, redraw = [arb(0) for _ in range(4)], [arb(0) for _ in range(4)]
    for bits in product((0, 1), repeat=3):
        k = sum(bits)
        shared[k] += (sum(w * event(ps, bits) for w, ps in zip(weights, probabilities))
                      + omitted) / (mass + omitted)
        redraw[k] += event(marginal, bits)
    return shared, redraw


def binomial(n, p, low, high):
    """Enclose binomial masses from low through high using positive terms."""
    q = (1 - p)
    odds = p / q
    weight = arb(comb(n, low)) * p**low * q**(n - low)
    masses = [weight]
    for k in range(low, high):
        weight = weight * odds * (n - k) / (k + 1)
        masses.append(weight)
    return masses


def partial_tail(n, p, reverse):
    """Partial sums on an interval containing (np-470, np+470)."""
    mean = n * p
    center = int(float(mean.mid()))
    require(center <= mean and mean < center + 1, "Could not enclose the binomial center.")
    low, high = max(0, center - 470), min(n, center + 470)
    masses = binomial(n, p, low, high)
    sums = [arb(0)]
    for weight in (reversed(masses) if reverse else masses):
        sums.append(sums[-1] + weight)
    return (high, sums) if reverse else (low, sums)


def count_risk(m, p, q):
    # Keep this rectangle of extreme-count multiplicities. The omitted risk
    # is bounded by the average of the two corresponding omitted probabilities.
    left, right = 981, 1935
    bottom, top = 2547, 3905
    omitted = arb(0)
    for law in (p, q):
        for cell, low, high in ((0, left, right), (3, bottom, top)):
            mean = m * law[cell]
            require(low < mean < high, "The rectangle must include each mean.")
            omitted += ((-2*(mean - low)**2/m).exp() + (-2*(high - mean)**2/m).exp()) / 2
    # The interior binomial at each pair has at most m trials.
    omitted += 2 * (-2 * arb(470)**2 / m).exp()
    require(omitted < arb('2e-10'), "Omitted risk exceeds the tail bound.")

    pe, qe = p[0] + p[3], q[0] + q[3]
    e_low, e_high = left + bottom, right + top
    p_extreme = binomial(m, pe, e_low, e_high)
    q_extreme = binomial(m, qe, e_low, e_high)
    logs = [(x / y).log() for x, y in zip(p, q)]
    slope = logs[1] - logs[2]
    require(slope > 0, "Expected positive likelihood slope in the count of K=1.")
    step = (logs[3] - logs[0]) / slope
    risk = arb(0)
    for e, p_e, q_e in zip(range(e_low, e_high + 1), p_extreme, q_extreme):
        low, high = max(left, e - top), min(right, e - bottom)
        mid = m - e
        p_i = binomial(e, p[0] / pe, low, high)
        q_i = binomial(e, q[0] / qe, low, high)
        p_start, p_lower = partial_tail(mid, p[1] / (p[1] + p[2]), False)
        q_end, q_upper = partial_tail(mid, q[1] / (q[1] + q[2]), True)
        p_error, q_error = arb(0), arb(0)
        base = (-e * logs[3] - mid * logs[2]) / slope
        for i, wp, wq in zip(range(low, high + 1), p_i, q_i):
            t = base + i * step
            k = int(float(t.floor().mid()))
            require(k < t < k + 1, f"Likelihood threshold at e={e}, i={i} is ambiguous.")
            p_error += wp * p_lower[min(len(p_lower) - 1, max(0, k + 1 - p_start))]
            q_error += wq * q_upper[min(len(q_upper) - 1, max(0, q_end - k))]
        risk += p_e * p_error + q_e * q_error
    return risk / 2 + arb(0).union(omitted)


def binary_risk(m, p, q):
    # Sum the pointwise smaller mass over all m+1 outcomes.
    return sum(a.min(b) for a, b in zip(binomial(m, p, 0, m), binomial(m, q, 0, m))) / 2


def check_threshold(label, cost, risk, before, at, radius):
    for n, center, comparison in ((cost - 1, before, True), (cost, at, False)):
        value = risk(n)
        require(abs(value - arb(center)) < arb(radius), f"{label} enclosure failed at {n}: {value}")
        require((value > arb(1)/20) if comparison else (value < arb(1)/20),
                f"{label} is on the wrong side of 5% at {n}.")
        print(f"{label}, m={n}: {value}", flush=True)


def main():
    ctx.prec = 160
    mass, phi = cosine_moments()
    require(abs(mass - arb('0.250113858767854421352')) < arb('2e-21'), "Normalization failed.")
    p, q, covariance = count_laws(phi)
    require(abs(covariance - arb('0.0114640582745633')) < arb('1e-16'), "Covariance failed.")
    require(p[0] > q[0] and p[2] < q[2], "The two even counts must favor opposite laws.")
    spectral_p, spectral_q = spectral_count_laws()
    for label, actual, spectral, decimals in (
        ("shared", p, spectral_p, ("0.084772031665472205", "0.319660123176474596",
                                  "0.408753404702090602", "0.186814440455962597")),
        ("redraw", q, spectral_q, ("0.081117231094508716", "0.320399290051266640",
                                  "0.418239472665396980", "0.180244006188827664")),
    ):
        for k, (cell, other, center) in enumerate(zip(actual, spectral, decimals)):
            require(cell in other, f"Prime and spectral enclosures disagree for {label}, K={k}.")
            require(abs(cell - arb(center)) < arb('2e-18'), f"Count enclosure failed for {label}, K={k}.")
            print(f"{label}, K={k}: {cell}", flush=True)
    print(f"Normalization: {mass}. First two signed readings' covariance: {covariance}.", flush=True)

    check_threshold("Gaussian count", 17578, lambda m: count_risk(m, p, q),
                    "0.0500042667934", "0.0499994411656", "1e-7")
    check_threshold("Gaussian all pass", 37562, lambda m: binary_risk(m, p[3], q[3]),
                    "0.0500009605023", "0.0499971745943", "1e-7")
    check_threshold("Gaussian parity", 79561, lambda m: binary_risk(m, p[1]+p[3], q[1]+q[3]),
                    "0.0500008415630", "0.0499993745542", "1e-7")
    check_threshold("Haar parity and count", 169, lambda m: binary_risk(m, arb(5)/8, arb(1)/2),
                    "0.050296794389", "0.049982730732", "1e-11")
    check_threshold("Haar all pass", 1336, lambda m: binary_risk(m, arb(5)/32, arb(1)/8),
                    "0.050014714399", "0.049900402426", "1e-11")


if __name__ == "__main__":
    main()
