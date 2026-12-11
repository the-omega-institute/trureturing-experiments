"""Exact signed lattice moments and rational enclosures of the #3220 charge phase."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, floor, isqrt


def disk_moments(cap):
    """Signed count and squared-radius moment, including the transverse origin."""
    count = moment = 0
    for a in range(-isqrt(cap), isqrt(cap) + 1):
        b_max = isqrt(cap - a*a)
        count += 2*b_max + 1
        moment += (2*b_max + 1)*a*a + b_max*(b_max + 1)*(2*b_max + 1)//3
    return count, moment


def lattice_cases():
    expected = {
        Q(32): ((3208, 1639000), (3204, 1634904)),
        Q(64): ((12852, 26292488), (12848, 26276104)),
        Q(128): ((51432, 421021680), (51428, 420956144)),
    }
    for radius in (Q(3), Q(17), Q(32), Q(64), Q(257, 4), Q(128)):
        radius2 = radius**2
        caps = floor(radius2), ceil(radius2) - 1
        coordinates = range(-floor(radius), floor(radius) + 1)
        multiplicities = Counter(a*a+b*b for a in coordinates for b in coordinates
                                 if a*a+b*b <= caps[0])
        assert multiplicities[0] == 1
        counts, moments = [0], [0]
        for k in range(caps[0] + 1):
            counts.append(counts[-1] + multiplicities[k])
            moments.append(moments[-1] + k*multiplicities[k])
        plane_cases = []
        for cap, convention in zip(caps, ("inclusive", "strict")):
            plane = counts[cap+1]-1, moments[cap+1]
            disk_count, disk_weight = disk_moments(cap)
            assert plane == (disk_count-1, disk_weight)
            rows = range(1, isqrt(cap)+1)
            off = (2*sum(counts[cap-h*h+1] for h in rows),
                   2*sum(moments[cap-h*h+1] for h in rows))
            assert off == tuple(2*sum(disk_moments(cap-h*h)[j] for h in rows)
                                for j in (0, 1))
            if radius <= 17:
                direct = [0, 0]
                for i in coordinates:
                    for a in coordinates:
                        for b in coordinates:
                            k = a*a+b*b
                            scaled_norm2 = (i*i+k)*radius2.denominator
                            inside = (scaled_norm2 < radius2.numerator
                                      or (convention == "inclusive"
                                          and scaled_norm2 == radius2.numerator))
                            if inside and i != 0:
                                direct[0] += 1
                                direct[1] += k
                assert off == tuple(direct)
            plane_cases.append(plane)
            print(f"R={radius} {convention} plane(N,S)={plane} off(N,S)={off}")
        if radius in expected:
            assert tuple(plane_cases) == expected[radius]
        shell = multiplicities[caps[0]] if radius2.denominator == 1 else 0
        assert (plane_cases[0][0] - plane_cases[1][0],
                plane_cases[0][1] - plane_cases[1][1]) == (shell, caps[0]*shell)


def sqrt_bounds(value):
    scale = 2**140
    root = isqrt(floor(value*scale**2))
    return Q(root, scale), Q(root+1, scale)


def atan_bounds(x, terms):
    assert terms % 2 == 0
    lower = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(terms))
    return lower, lower + x**(2*terms+1)/(2*terms+1)


def phase_bounds(radius, p):
    alpha = 3*p/(2*radius)
    nu = 1-alpha
    root_lo, root_hi = sqrt_bounds(1+3*nu**2)
    z_lo, z_hi = [(root-1)/(root+1) for root in (root_lo, root_hi)]
    assert 0 < alpha < 1 and 0 < z_lo <= z_hi < Q(1, 3)
    order = 80

    def partial(z):
        return sum((k+1)*z**k/(k+alpha) for k in range(order+1))

    tail = 2*z_hi**(order+1)/(1-z_hi)
    return (3*nu*(1-z_hi)**2*partial(z_lo),
            3*nu*(1-z_lo)**2*(partial(z_hi)+tail))


def outward_decimal(value, digits, rounding):
    scale = 10**digits
    scaled = rounding(value*scale)
    sign = "-" if scaled < 0 else ""
    whole, part = divmod(abs(scaled), scale)
    return f"{sign}{whole}.{part:0{digits}d}"


def phase_cases():
    a_lo, a_hi = atan_bounds(Q(1, 5), 28)
    b_lo, b_hi = atan_bounds(Q(1, 239), 16)
    pi_lo, pi_hi = 16*a_lo - 4*b_hi, 16*a_hi - 4*b_lo
    for radius, expected_winding in ((Q(256), 24), (Q(4097, 4), 97), (Q(1048576), 98896)):
        center_lo, center_hi = phase_bounds(radius, Q(3, 2))
        winding = floor(center_lo/(2*pi_hi) + Q(1, 2))
        assert winding == expected_winding
        assert winding == floor(center_hi/(2*pi_lo) + Q(1, 2))
        target_lo, target_hi = 2*winding*pi_lo, 2*winding*pi_hi
        left, right = Q(1), Q(2)
        assert phase_bounds(radius, left)[0] > target_hi
        assert phase_bounds(radius, right)[1] < target_lo

        # Strict analytic monotonicity in p is proved in the companion note.
        # Keep strict bracket signs for the true infinite-series phase.
        for _ in range(90):
            mid = (left+right)/2
            lo, hi = phase_bounds(radius, mid)
            if lo > target_hi:
                left = mid
            elif hi < target_lo:
                right = mid
            else:
                raise AssertionError("increase the enclosure precision")
        gap = radius**-3
        assert 1 < left < right < left+gap < right+gap < 2
        assert phase_bounds(radius, left)[0] > target_hi
        assert phase_bounds(radius, right)[1] < target_lo
        # By monotonicity this encloses Lambda(p_+) - 2*pi*N for the exact p_-.
        delta_lo = phase_bounds(radius, right+gap)[0] - target_hi
        delta_hi = phase_bounds(radius, left+gap)[1] - target_lo
        assert -1 < radius**2*delta_lo <= radius**2*delta_hi < 0
        p_bracket = (outward_decimal(left, 18, floor), outward_decimal(right, 18, ceil))
        phase_bracket = (outward_decimal(radius**2*delta_lo, 8, floor),
                         outward_decimal(radius**2*delta_hi, 8, ceil))
        print(f"R={radius} winding={winding} p_- in [{', '.join(p_bracket)}]"
              f" R^2 detuning(p_+) in [{', '.join(phase_bracket)}]")
    print("Both longitudinal signs use h=|n_1| in the #3220 carrier.")
    print("At h=0 the carrier is exactly 1 and its charge derivative is 0.")


if __name__ == "__main__":
    lattice_cases()
    phase_cases()
