"""Compare independent clock receivers on the eight gravitational lapse branches."""

from cmath import exp
from math import gcd, isclose, pi, sqrt
from pathlib import Path
from runpy import run_path

LAPSES = run_path(str(Path(__file__).with_name("world-operator-shell-clock.py")))["LAPSES"]
AMPLITUDES = (0.75,) + (0.25,) * 7
PARITY = (1, -1) * 4
HALVES = (1,) * 4 + (-1,) * 4


def clock_states(hold):
    # T ΔE/ħ = 28·2π/8. Remove the same k_0 phase evolution on every branch.
    angle = -2j * pi * 28 * hold / 8
    return [[amp * exp(angle * float(rate - LAPSES[0]) * n)
             for n, amp in enumerate(AMPLITUDES)] for rate in LAPSES]


def receiver(bins):
    # Coherently collect all amplitudes of each energy residue before the DFT.
    weights = [sum(a*a for a in AMPLITUDES[r::bins]) for r in range(bins)]
    return [[amp * exp(-2j*pi*k*n/bins) / sqrt(bins * weights[n % bins])
             for n, amp in enumerate(AMPLITUDES)] for k in range(bins)]


def contrast(states, signs, basis):
    differences = [0.0] * len(basis)
    for state, sign in zip(states, signs):
        probabilities = [
            abs(sum(x.conjugate() * y for x, y in zip(vector, state)))**2
            for vector in basis
        ]
        check(sum(probabilities), 1)
        for k, probability in enumerate(probabilities):
            differences[k] += sign * probability / 4
    return sum(map(abs, differences)) / 2


def projected_weight(states, signs):
    # Each shell amplitude and the projection amplitude contribute 1/sqrt(8).
    return sum(abs(sum(sign*state[n] for sign, state in zip(signs, states))/8)**2
               for n in range(8))


def check(value, expected):
    assert isclose(value, expected, rel_tol=0, abs_tol=2e-12), (value, expected)


def main():
    parity_tv = {1: 3/4, 2: (1+sqrt(5))/4, 4: sqrt(3)/2, 8: 0}
    for hold in (1, 2, 4, 8):
        bins = 8 // gcd(hold, 8)
        states = clock_states(hold)
        pu = projected_weight(states, (1,)*8)
        for name, signs in (("parity", PARITY), ("halves", HALVES)):
            pv = projected_weight(states, signs)
            bound = 1 - (sqrt(pu) - sqrt(pv))**2
            attainable = contrast(states, signs, receiver(bins))
            fixed = contrast(states, signs, receiver(8))
            expected = parity_tv[hold] if name == "parity" or hold == 1 else 0
            check(attainable, expected)
            check(fixed, 3/4 if expected else 0)
            check(pu, 1/2 + 1/(2*bins))
            check(pv, 1/(2*bins) if expected else 0)
            if expected or hold == 8:
                check(attainable, bound)
            else:
                # The complete marker repeats for opposite half labels.
                for left, right in zip(states[:4], states[4:]):
                    check(max(abs(x-y) for x, y in zip(left, right)), 0)
            print(f"{hold}T {name:6s}  p={pu:.6f} q={pv:.6f}  "
                  f"TV bound={bound:.9f}  optimal P={(1+attainable)/2:.9f}  "
                  f"fixed P={(1+fixed)/2:.9f}")


if __name__ == "__main__":
    main()
