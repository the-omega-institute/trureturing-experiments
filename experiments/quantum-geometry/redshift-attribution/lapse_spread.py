"""Seven signed Ramsey harmonics of an equally spaced clock, in radians."""

import cmath
import math

U = math.sqrt(0.5)
TAIL = (3/8, -1/4-U/2, 3/16, (3*U-1)/8, -1/8, (U-1)/8, 1/16)


def reference_law(s):
    """Eight grid phases reproduce moments 1 through 7."""
    return [(j*math.pi/4 if j <= 4 else (j-8)*math.pi/4,
             (1-s)/8 + (s if j == 0 else 0)) for j in range(8)]


def minimal_spread_law(s):
    if s == 1:
        return [(0.0, 1.0)]
    def orthogonal(x):
        angle = math.acos(x)
        kernel = 1 + 2*sum(math.cos(j*angle) for j in range(1, 4))
        return math.cos(4*angle) - s*kernel/(1+6*s)

    cuts = sorted(math.cos(j*math.pi/4) for j in range(5))
    nodes = []
    for lo, hi in zip(cuts, cuts[1:]):
        sign = orthogonal(lo) > 0
        assert (orthogonal(hi) > 0) != sign
        for _ in range(56):
            mid = (lo+hi)/2
            if (orthogonal(mid) > 0) == sign:
                lo = mid
            else:
                hi = mid
        nodes.append((lo+hi)/2)
    law = []
    for i, x in enumerate(nodes):
        others = [y for j, y in enumerate(nodes) if j != i]
        def cardinal(y):
            return math.prod((y-z)/(x-z) for z in others)
        weight = sum(w*cardinal(math.cos(a))**2 for a, w in reference_law(s))
        assert weight > 0
        for sign in (-1, 1):
            law.append((sign*math.acos(x), weight/2))
    return law


def verify_channel(law, target):
    assert abs(sum(w for a, w in law)-1) < 1e-12
    for i in range(8):
        for j in range(8):
            response = sum(w*cmath.exp(1j*(i-j)*a) for a, w in law)
            assert abs(response - (1 if i == j else target)) < 1e-12


def tail_witness(a):
    return sum(v*math.cos(j*a) for j, v in enumerate(TAIL))


def main():
    # Test the trigonometric readout against an independently factored polynomial.
    for i in range(4097):
        x = -1 + i/2048
        value = tail_witness(math.acos(x))
        even = 0.5 + 2*(x*x-0.5)**2*(x*x-1)
        odd = x*(-0.5-U + x*x*(2-U + x*x*(2*U-2)))
        assert abs(value - even - odd) < 2e-15
        assert value <= int(x < 0) + 1e-14
    for s in (0, 3/8, 0.9, 0.999, 1):
        grid, sharp = reference_law(s), minimal_spread_law(s)
        verify_channel(grid, s)
        verify_channel(sharp, s)
        # Grid indices 3, 4 and 5 lie strictly outside a quarter period.
        tail = sum(grid[j][1] for j in (3, 4, 5))
        measured = sum(w*tail_witness(a) for a, w in grid)
        assert abs(tail-measured) < 1e-15
        radius = max(abs(a) for a, w in sharp)
        rms = math.sqrt(sum(w*a*a for a, w in sharp))
        assert rms <= math.sqrt(sum(w*a*a for a, w in grid)) + 1e-14
        print(f"s={s:.3f}  radius={radius:.9f} rad  rms={rms:.9f} rad  tail={tail:.9f}")
        if s == 3/8:
            print(f"radius={radius/math.tau:.9f} cycles, rms={rms/math.tau:.9f} cycles")
            for a, w in sharp:
                if a > 0:
                    print(f"  paired phase ±{a:.9f} rad, weight per sign {w:.9f}")
    loss = sum(abs(v) for v in TAIL[1:])
    assert abs(loss-(5/8+3*U/4)) < 1e-14
    print(f"At s=3/8 and per-harmonic error 0.01, tail >= {15/64-0.01*loss:.9f}")


if __name__ == "__main__":
    main()
