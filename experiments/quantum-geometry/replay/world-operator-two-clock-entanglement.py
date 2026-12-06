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
    planck, light_speed, newton = 6.62607015e-34, 299792458, 6.67430e-11
    gap = planck * 430e12
    rate = newton * gap**2 / ((planck/(2*pi)) * light_speed**4 * 0.01)
    print(f"430 THz on each clock, 1 cm separation: |J|={rate:.4g} rad/s")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O to enable exact checks.")
    main()
