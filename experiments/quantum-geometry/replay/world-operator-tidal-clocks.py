"""Reconstruct a stationary quadratic Brinkmann profile from five synthetic clocks."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt

CORNERS = tuple(product((-1, 1), repeat=2))
FIFTH = (1, 0)
HELD_OUT = (0, 1)


def multiply(left, right):
    columns = list(zip(*right))
    return [[sum(a * b for a, b in zip(row, col)) for col in columns] for row in left]


def controlled_matrices(seed, eta):
    # Flat signed seed. The involution acts on the middle bit.
    state = [[(eta * int(i == j) + (1 - eta) * a * b) / 8 for j, b in enumerate(seed)]
             for i, a in enumerate(seed)]
    gate = [[Q(0)] * 8 for _ in seed]
    for i, row in enumerate(gate):
        row[i] = Q(-3 if i & 2 else 3, 5)
        row[i ^ 2] = Q(4, 5)
    rotated = multiply(multiply(gate, state), zip(*gate))
    assert sum(rotated[i][i] for i in range(8)) == 1
    return state, rotated


def bit_zero(rotated):
    return sum(rotated[i][i] for i in (0, 1, 4, 5))


def calibrated_rate(seed):
    _, rotated = controlled_matrices(seed, Q(1, 2))
    return 2 * bit_zero(rotated)


def profile(coefficients, x, y):
    c, d, e, a, b = coefficients
    return c + d*x + e*y + a*(x*x - y*y) + 2*b*x*y


def reconstruct(rates):
    """Only inputs: labeled rates, whose squares set the local metric entries."""
    h = {site: 1 - q*q for site, q in rates.items()}
    c = sum(h[p] for p in CORNERS) / 4
    d = sum(x * h[x, y] for x, y in CORNERS) / 4
    e = sum(y * h[x, y] for x, y in CORNERS) / 4
    b = sum(x*y * h[x, y] for x, y in CORNERS) / 8
    a = h[FIFTH] - c - d
    coefficients = c, d, e, a, b
    assert all(profile(coefficients, *p) == value for p, value in h.items())
    held_out = rates[1, 1]**2 + (rates[-1, 1]**2 + rates[1, -1]**2)/2 - rates[FIFTH]**2
    assert 1 - profile(coefficients, *HELD_OUT) == held_out
    return coefficients


def x_loop(coefficients, width, duration):
    """Compose four exact Levi–Civita transports in (u,v,x,y) coordinates."""
    def screen_edge(start, end):
        shift = (profile(coefficients, end, 0) - profile(coefficients, start, 0)) / 2
        return [[1, 0, 0, 0], [shift, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]

    def time_edge(x, step):
        # Central differences equal the derivatives of this quadratic.
        sx = step * (profile(coefficients, x+1, 0) - profile(coefficients, x-1, 0)) / 4
        sy = step * (profile(coefficients, x, 1) - profile(coefficients, x, -1)) / 4
        return [[1, 0, 0, 0], [(sx*sx + sy*sy)/2, 1, sx, sy],
                [sx, 0, 1, 0], [sy, 0, 0, 1]]

    outward = multiply(time_edge(width, duration), screen_edge(0, width))
    inward = multiply(time_edge(0, -duration), screen_edge(width, 0))
    return multiply(inward, outward)


def check_loop(coefficients):
    width, duration = Q(5, 6), Q(2, 5)
    a, b = coefficients[-2:]
    sx, sy = a * width * duration, b * width * duration
    expected = [[1, 0, 0, 0], [(sx*sx + sy*sy)/2, 1, sx, sy],
                [sx, 0, 1, 0], [sy, 0, 0, 1]]
    assert x_loop(coefficients, width, duration) == expected
    return sx, sy


def check_harmonic_aliases():
    # Re(z^2 - z^6) at integer coordinates; its quadratic term changes the Hessian.
    def alias(x, y):
        return x*x - y*y - (x**6 - 15*x**4*y*y + 15*x*x*y**4 - y**6)

    assert all(alias(*p) == 0 for p in (*CORNERS, FIFTH, HELD_OUT, (0, 0)))

    # Re((z^4 + 4)(z - 1)) agrees at the five inputs and shifts the held-out value.
    def held_out_alias(x, y):
        real = x**4 - 6*x*x*y*y + y**4 + 4
        imag = 4*x*y*(x*x - y*y)
        return real*(x - 1) - imag*y

    assert all(held_out_alias(*p) == 0 for p in (*CORNERS, FIFTH))
    assert held_out_alias(*HELD_OUT) == -5


def compensated_ramsey_port(rate, half_turns):
    """Exact return port at an integer number of half turns relative to rate one."""
    phase = (rate - 1) * half_turns
    assert phase.denominator == 1
    return int(phase.numerator % 2 == 0)


def check_steered_clock(seeds, states, rates, twisted, eta):
    """Derive the remote assemblage and compare two blind Ramsey responses."""
    a = Q(24, 25)
    # Contract |Phi8> with Alice's real basis vector. The unnormalized
    # projector on Bob has entries s_i*s_j/64 and trace 1/8.
    assert all(sum(x*y for x, y in zip(row, col)) == 8 * (i == j)
               for i, row in enumerate(seeds) for j, col in enumerate(seeds))
    plus_probabilities = []
    branch_ports = []
    for seed, state, q in zip(seeds, states, rates):
        for i, j in product(range(8), repeat=2):
            entry = Q(seed[i]*seed[j], 64)
            pinched = entry if i == j else (1 - eta) * entry
            assert state[i][j] == 8 * pinched
        # X_2 connects pairs of basis states differing in the middle bit.
        plus = (1 + sum(state[i][i ^ 2] for i in range(8))) / 2
        assert plus * (1+a) + (1-plus) * (1-a) == q
        plus_probabilities.append(plus)
        if eta == Q(1, 2):
            branch_ports.append(compensated_ramsey_port(q, Q(25, 12)))

    plus_mean = sum(plus_probabilities) / 8
    assert plus_mean == Q(1, 2)
    if eta == Q(1, 2):
        assert sum(branch_ports) / Q(8) == int(twisted)
        local_port = (plus_mean * compensated_ramsey_port(1+a, Q(25, 12))
                      + (1-plus_mean) * compensated_ramsey_port(1-a, Q(25, 12)))
        assert local_port == 1
        print(f"Remote twist={twisted}: deterministic branch Ramsey P+={int(twisted)}, "
              f"local quantum P+={local_port}, local rate variance={a*a}")


def check_ensemble(twisted, eta):
    """Compare single-copy averaging, shared labels and independent labels."""
    bits = tuple(product((0, 1), repeat=3))
    seeds, inputs, outputs, probabilities = [], [], [], []
    delta = 24 * (1 - eta) / 25
    for label in bits:
        seed = []
        for a, b, c in bits:
            parity = label[0]*a + label[1]*b + label[2]*c + twisted*a*b
            seed.append((-1)**parity)
        state, rotated = controlled_matrices(seed, eta)
        seeds.append(seed)
        inputs.append(state)
        outputs.append(rotated)
        p = bit_zero(rotated)
        expected_shift = 0 if twisted else (-1)**label[1] * delta
        assert 2 * p == 1 + expected_shift
        probabilities.append(p)

    for ensemble in (inputs, outputs):
        for i, j in product(range(8), repeat=2):
            # Uniform mean is I/8 entry by entry.
            assert sum(matrix[i][j] for matrix in ensemble) == int(i == j)
    check_steered_clock(seeds, inputs, [2*p for p in probabilities], twisted, eta)
    branch_profile = sum(1 - (2*p)**2 for p in probabilities) / 8
    shared = sum(p*p for p in probabilities) / 8
    independent = sum(p*r for p, r in product(probabilities, repeat=2)) / 64
    assert independent == Q(1, 4)
    assert 1 - 4 * shared == branch_profile == (0 if twisted else -delta**2)
    return branch_profile, shared, independent


def main():
    plus = calibrated_rate((1,) * 8)
    minus = calibrated_rate(tuple(-1 if i & 2 else 1 for i in range(8)))
    neutral = calibrated_rate((1,) * 6 + (-1,) * 2)
    assert (plus, minus, neutral) == (Q(37, 25), Q(13, 25), Q(1))

    for label, high, low in (("original", plus, minus), ("reversed", minus, plus),
                             ("flat", neutral, neutral)):
        rates = {(x, y): high if x*y > 0 else low for x, y in CORNERS}
        rates[FIFTH] = neutral
        fitted = reconstruct(rates)
        delta = high - 1
        assert fitted == (-delta**2, 0, 0, delta**2, -delta)
        sx, sy = check_loop(fitted)
        held_out_square = 1 - profile(fitted, *HELD_OUT)
        assert held_out_square == 1 + 2*delta**2
        if delta:
            assert held_out_square == Q(913, 625)
            assert isqrt(913)**2 < 913 < (isqrt(913) + 1)**2
        print(f"{label}: A={fitted[3]}, B={fitted[4]}, s=({sx}, {sy}), "
              f"held-out q^2={held_out_square}")

    # Exercise independent affine gradients with arbitrary rational input rates.
    rates = dict(zip((*CORNERS, FIFTH), (Q(4, 5), Q(3, 5), Q(7, 5), Q(1, 3), Q(6, 5))))
    fitted = reconstruct(rates)
    assert all(fitted)
    check_loop(fitted)
    blind_sites = (*CORNERS, (0, 0))
    assert all(x*x == y*y for x, y in blind_sites)
    check_harmonic_aliases()
    print("Center fifth site is blind to A. Both harmonic aliases verified.")
    for name, twisted in (("Walsh", False), ("CZ-Walsh", True)):
        # Entries are affine in eta and pair probabilities have degree at most two.
        for eta in (Q(0), Q(1, 2), Q(1)):
            profile_mean, shared, independent = check_ensemble(twisted, eta)
            if eta == Q(1, 2):
                assert shared == (Q(1, 4) if twisted else Q(769, 2500))
                print(f"{name} at half pinching: mean H={profile_mean}, "
                      f"shared-label P00={shared}, independent-label P00={independent}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the exact checks.")
    main()
