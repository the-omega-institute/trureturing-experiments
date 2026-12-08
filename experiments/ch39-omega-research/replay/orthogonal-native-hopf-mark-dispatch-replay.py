from fractions import Fraction
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path


history = run_path(str(Path(__file__).with_name('orthogonal-native-history-record-replay.py')))
action, conjugate, dot, multiply, catalogue = (
    history[name] for name in ('action', 'conjugate', 'dot', 'multiply', 'catalogue')
)
primes = (2, 3, 5, 7, 11, 13)


def address_divisor(index):
    return prod(prime for slot, prime in enumerate(primes) if not index & (1 << (5 - slot)))


def check_guarded_hopf_readout():
    gates = {address_divisor(index): gate for index, gate in enumerate(catalogue)}
    # Three evaluations determine every homogeneous quadratic in w and x.
    for w, x in ((1, 0), (0, 1), (1, 1)):
        lift = (w, x, 0, 0)
        norm, cosine, sine = w*w + x*x, w*w - x*x, 2*w*x
        identities = (
            (30030, cosine, (0, cosine, 0, -sine)),
            (2310, sine, (0, sine, 0, cosine)),
        )
        for divisor, guard_term, hopf in identities:
            target = action(*gates[divisor], lift)
            assert 2 * dot(lift, target) == norm + guard_term
            assert multiply(multiply(target, history['axis_i']), conjugate(target)) == hopf
        assert cosine*cosine + sine*sine == norm*norm
    print('PASS: both guarded cosine readouts as polynomial identities.')


def check_address_and_tags():
    assert len({address_divisor(index) for index in range(64)}) == 64
    for index in range(64):
        divisor = address_divisor(index)
        assert divisor * address_divisor(index ^ 63) == 30030
        for arm in (0, 1):
            program = 64 * arm + index
            remaining = 5**(2 * program) * 7**(255 - 2 * program)
            valuation = 0
            while remaining % 5 == 0:
                valuation += 1
                remaining //= 5
            assert divmod(valuation // 2, 64) == (arm, index)
    print('PASS: all 64 divisor addresses, complements, and both initial program tags.')


def check_symmetric_offset():
    attenuation = Fraction(3, 5)
    for cosine, sine in ((1, 0), (0, 1), (Fraction(3, 5), Fraction(4, 5))):
        detector_cos, detector_sin = Fraction(15, 17), Fraction(8, 17)
        plus = attenuation * (cosine * detector_cos - sine * detector_sin)
        minus = attenuation * (cosine * detector_cos + sine * detector_sin)
        assert (plus + minus) / 2 == attenuation * cosine * detector_cos
    print('PASS: reversal cancels the odd term in the offset.')


def check_rational_even_mountings():
    rows = (
        ((0, 3, -8, -5), (1, 48, -8, 40), (0, 13, -2, 11), (6, 10, 12, 15, 17, 30)),
        ((0, 3, -8, 5), (1, 48, -8, -40), (0, 13, -2, -11), (3, 5, 6, 15, 23, 24)),
        ((3, 0, -8, -5), (48, 1, -8, 40), (13, 0, -2, 11), (0, 15, 23, 27, 29, 30)),
        ((3, 0, -5, 8), (48, 1, 40, 8), (13, 0, 11, 2), (6, 9, 18, 20, 23, 30)),
    )
    seen = set()
    for start, axis, ideal, representatives in rows:
        assert dot(start, start) == 98
        assert dot(axis, axis) == 63**2
        assert dot(ideal, ideal) == 294 and dot(axis, ideal) == 1080
        assert Fraction(1080**2, 63**2 * 294) > Fraction(439, 441)**2
        expected = set(representatives) | {address ^ 63 for address in representatives}
        observed = {}
        for address, gate in enumerate(catalogue):
            endpoint = action(*gate, start)
            overlap = dot(start, endpoint) / 98
            if overlap != Fraction(1, 2):
                assert abs(overlap - Fraction(1, 2)) >= Fraction(1, 98)
                continue
            observed[address] = endpoint[:2]
            profile = tuple(dot(ideal, term) for term in history['pulse_coefficients'](start, *gate))
            assert profile in ((0, 196, 0), (0, -196, 0))
        assert observed.keys() == expected
        min_sq_gap = min(sum((a - b)**2 for a, b in zip(left, right))
                         for left, right in combinations(observed.values(), 2)) / 98
        assert min_sq_gap == Fraction(9, 98)
        seen.update(observed)
    assert seen == {address for address in range(64) if bin(address).count('1') % 2 == 0}
    print('PASS: four rational cleared-normal mountings cover all 32 even addresses inside the regular belt.')


if __name__ == '__main__':
    check_guarded_hopf_readout()
    check_address_and_tags()
    check_symmetric_offset()
    check_rational_even_mountings()
