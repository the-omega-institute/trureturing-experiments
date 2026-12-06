"""Exact four-state check of phase coupling with two calibrated dephasing channels."""

from fractions import Fraction as Q
from itertools import product
from math import pi

DIM = 4


def density(a, b, cosine, sine):
    # |++> evolved with exp(-i Jt ZZ/4); chi=Jt/2. Store exact real/imaginary parts.
    assert cosine**2 + sine**2 == 1
    parity = (1, -1, -1, 1)
    state = []
    for i in range(DIM):
        row = []
        for j in range(DIM):
            distance = bin(i ^ j).count("1")
            damping = (Q(1), a, b)[distance] / 4
            difference = (parity[j] - parity[i]) // 2
            row.append((damping * (cosine if difference else 1), damping*difference*sine))
        state.append(row)
    return state


def check_pt_spectrum(state, eigenvalues):
    pt = [[state[(i & 2) | (j & 1)][(j & 2) | (i & 1)] for j in range(DIM)]
          for i in range(DIM)]
    # The real block representation of a Hermitian matrix duplicates its spectrum.
    block = []
    for row in pt:
        block.append([z[0] for z in row] + [-z[1] for z in row])
    for row in pt:
        block.append([z[1] for z in row] + [z[0] for z in row])
    assert block == list(map(list, zip(*block)))
    power = block
    columns = list(zip(*block))
    for k in range(1, DIM+1):
        assert sum(power[i][i] for i in range(2*DIM)) == 2*sum(x**k for x in eigenvalues)
        if k < DIM:
            power = [[sum(a*b for a, b in zip(row, col)) for col in columns] for row in power]


def outcome_vector(axis, sign):
    # Integer Gaussian amplitudes. The caller divides by their squared norm.
    if axis == 'Z':
        return (1, 0) if sign == 1 else (0, 1)
    return (1, sign if axis == 'X' else 1j*sign)


def outcomes(state, left, right):
    ports = {}
    for s, t in product((-1, 1), repeat=2):
        v = [complex(x*y) for x in outcome_vector(left, s) for y in outcome_vector(right, t)]
        norm = sum(int((z.conjugate()*z).real) for z in v)
        probability = Q(0)
        for i, j in product(range(DIM), repeat=2):
            # The projector coefficient has components in {-1,0,1}.
            k = v[i].conjugate()*v[j]
            re, im = state[i][j]
            probability += int(k.real)*re - int(k.imag)*im
        ports[s, t] = probability / norm
    assert min(ports.values()) >= 0 and sum(ports.values()) == 1
    return ports


def check(a, b, cosine, sine):
    state = density(a, b, cosine, sine)
    eigenvalues = [(1+b+s*2*a*cosine)/4 for s in (-1, 1)]
    eigenvalues += [(1-b+s*2*a*sine)/4 for s in (-1, 1)]
    check_pt_spectrum(state, eigenvalues)
    correlations = []
    for axes in ('XX', 'YZ', 'ZY'):
        ports = outcomes(state, *axes)
        correlations.append(sum(s*t*p for (s, t), p in ports.items()))
        if axes == 'XX':
            assert sum(s*p for (s, t), p in ports.items()) == a*cosine
    xx, yz, zy = correlations
    assert xx == b and yz == zy == a*sine
    witness = 1 - xx - abs(yz + zy)
    assert (witness < 0) == (min(eigenvalues) < 0)
    return witness



def check_random_direction(c, s, real_bias, imag_bias):
    # cos(u)=c/sqrt(n), sin(u)=s/sqrt(n). Strip the common Kraus denominator.
    n = c*c + s*s
    p = Q(c*c - s*s, n)
    b = p*p
    real = real_bias*p
    imag = imag_bias*(1-b)/2
    assert abs(real_bias) <= 1 and abs(imag_bias) <= 1
    bits = list(product((1, -1), repeat=2))
    symbol = [[(0, 0) for _ in bits] for _ in bits]
    for re_sign, im_sign in bits:
        weight = (1+re_sign*real_bias)*(1+im_sign*imag_bias)*Q(1, 4)
        feedback = -re_sign*im_sign
        for sender in (0, 1):
            completeness = [0]*DIM
            for message in (-1, 1):
                kraus = []
                for i, z in enumerate(bits):
                    twist = 1 if re_sign == 1 else z[0]*z[1]
                    m = twist*(c + message*s*z[sender])
                    alpha, beta = m*c, -m*feedback*message*s*z[1-sender]
                    completeness[i] += alpha**2 + beta**2
                    kraus.append((alpha, beta))
                for i, (a, d) in enumerate(kraus):
                    for j, (g, e) in enumerate(kraus):
                        # K_i conj(K_j), divided by 2n² and averaged over direction.
                        x, y = symbol[i][j]
                        symbol[i][j] = (x + weight*Q(a*g+d*e, 4*n*n),
                                        y + weight*Q(d*g-a*e, 4*n*n))
            assert completeness == [2*n*n]*DIM
    # The zero-message real channel is a mixture of four local Pauli products.
    local_weights = ((1+2*real+b)/4, (1-b)/4, (1-b)/4, (1-2*real+b)/4)
    assert min(local_weights) >= 0 and sum(local_weights) == 1
    for i, j in product(range(DIM), repeat=2):
        distance = bin(i ^ j).count("1")
        expected = ((1, 0), (real, bits[i][0]*bits[i][1]*imag), (b, 0))[distance]
        assert symbol[i][j] == expected
        za, zb = bits[i][0]*bits[j][0], bits[i][1]*bits[j][1]
        local = sum(w*sign for w, sign in zip(local_weights, (1, za, zb, za*zb)))
        commutator = bits[i][0]*bits[i][1] - bits[j][0]*bits[j][1]
        assert symbol[i][j] == (local, imag*commutator/2)


def check_fixed_direction(r_a, r_b, s_a, s_b, cosine, sine):
    # Independent retentions r_i include a trusted final dephasing of strength s_i.
    assert 0 <= r_a <= s_a <= 1 and 0 <= r_b <= s_b <= 1
    assert cosine*cosine + sine*sine == 1
    prior_a = r_a/s_a if s_a else Q(0)
    prior_b = r_b/s_b if s_b else Q(0)
    parity = (1, -1, -1, 1)
    error_on_alice = []
    for i, j in product(range(DIM), repeat=2):
        flip_a, flip_b = bool((i^j) & 2), bool((i^j) & 1)
        difference = (parity[j]-parity[i])//2
        real_phase = cosine if difference else 1
        imag_phase = difference*sine
        total = r_a**flip_a * r_b**flip_b
        target = total*real_phase, total*imag_phase
        # First branch draws I/ZZ. Second measures A and feeds its eigenvalue to B.
        zz_weight = (1-cosine)/2
        real_mixture = (1-zz_weight) + zz_weight*parity[i]*parity[j]
        alice_z = 1 if i < 2 else -1
        bob_z = 1 if i % 2 == 0 else -1
        bob_real = cosine if flip_b else 1
        bob_imag = -alice_z*bob_z*sine if flip_b else 0
        measured_weight = (1-prior_a)*int(not flip_a)
        scale = prior_b**flip_b * s_a**flip_a * s_b**flip_b
        actual = (scale*(prior_a*real_mixture + measured_weight*bob_real),
                  scale*measured_weight*bob_imag)
        residual = (target[0]-actual[0], target[1]-actual[1])
        assert residual == (0, prior_a*s_a**flip_a * r_b**flip_b * imag_phase)
        if i in (0, 1) and j == i+2:
            # Alice's marginal coherence before the input's factor of 1/2.
            error_on_alice.append(target[1])
            assert actual[1] == 0
    assert abs(error_on_alice[0] - error_on_alice[1]) == 2*r_a*abs(sine)


def check_classical_protocols():
    biases = (-1, Q(-1, 3), 0, Q(2, 3), 1)
    for c, s in ((1, 0), (3, 1), (2, 1), (4, 3), (1, 1)):
        for x, y in product(biases, repeat=2):
            check_random_direction(c, s, x, y)
    # The independent-noise example used in the original witness replay.
    check_random_direction(3, 1, Q(143, 145), -Q(4, 5)*Q(24, 145)/Q(9, 50))
    retentions = (Q(0), Q(2, 5), Q(3, 5), Q(1))
    cases = 0
    for r_a, r_b, s_a, s_b in product(retentions, repeat=4):
        if r_a <= s_a and r_b <= s_b:
            for cosine, sine in ((0, 1), (0, -1), (Q(3,5), Q(4,5)), (1, 0)):
                check_fixed_direction(r_a, r_b, s_a, s_b, Q(cosine), Q(sine))
                cases += 1
    print(f"all 16 matrix units: 126 random-direction protocols and {cases} fixed-direction cases")


def main():
    a = Q(4, 5)
    cosine, sine = Q(143, 145), Q(24, 145)
    for label, b in (('global', a), ('independent', a*a)):
        w = check(a, b, cosine, sine)
        assert w == (Q(-47, 725) if label == 'global' else Q(69, 725))
        assert check(a, b, cosine, -sine) == w
        assert check(a, b, Q(1), Q(0)) == 1-b
        print(f"{label}: XX={b}, YZ=ZY={a*sine}, witness={w}")
    # Exact finite-time equality for the global model; also exercise unitary, fully
    # dephased and perfectly correlated phase-flip controls.
    assert check(Q(5, 13), Q(5, 13), Q(3, 5), Q(4, 5)) == 0
    for a, b in ((Q(1), Q(1)), (Q(0), Q(0)), (Q(4, 5), Q(1))):
        check(a, b, Q(0), Q(1))
    check_classical_protocols()
    planck, light_speed, newton = 6.62607015e-34, 299792458, 6.67430e-11
    gap = planck * 430e12
    rate = newton * gap**2 / ((planck/(2*pi)) * light_speed**4 * 0.01)
    print(f"430 THz on each clock, 1 cm separation: |J|={rate:.4g} rad/s")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O to enable exact checks.")
    main()
