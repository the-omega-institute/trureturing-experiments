"""Enclose the forward maximum-speed length in the certified parameter box."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from mpmath import iv


source = run_path(str(Path(__file__).with_name('s-arc-asynchronous-dual-clock-replay.py')))
eta, xi = source['box']
length_sum = iv.mpf(0)
for p, q, c, b, h, _, _, _ in source['data']:
    for sign in (-1, 1):
        fiber = p * (eta + sign * xi * q)
        throat_rate = c * fiber + sign * b / 2
        first = h + 3 * fiber ** 2
        second = h + fiber ** 2 + 2 * throat_rate ** 2
        length_sum += iv.sqrt(max(first.b, second.b))

forward = iv.pi * length_sum / (2 * source['cells'])
assert forward.b < iv.mpf('3.1'), forward

# The native pair has length (2*pi/3)*sqrt(5/3)*a in the common max metric.
# Together with the horizontal return it leaves strictly more than 2*a.
assert Fraction(5, 3) < Fraction(13, 10) ** 2
pi_lower = Fraction(157, 50)
gap_coefficient = 3 - Fraction(1, 2) - Fraction(2, 3) * Fraction(13, 10)
assert gap_coefficient * pi_lower - Fraction(31, 10) > 2

# The retained-ordinate Pauli drive extends by the identity on a second qubit.
# Swapping the final two entries gives the complementary signed exposure.
pauli = (1, -1, 1, -1)
swapped_pauli = (*pauli[:2], pauli[3], pauli[2])
assert tuple(Fraction(a + b, 2) for a, b in zip(pauli, swapped_pauli)) == (1, -1, 0, 0)

print('PASS. The forward maximum-speed length is below 3.1a.')
print('Upper enclosure in units of a:', forward.b)
print('The assembled carrier schedule leaves more than 2a for stationary controls.')
print('Two commuting Pauli half pulses give the balanced generator exactly.')
