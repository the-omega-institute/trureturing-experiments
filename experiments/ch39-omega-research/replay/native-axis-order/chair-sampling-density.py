"""Exact checks for nested dyadic shell grids and indistinguishable rational masses on integer-indexed shells."""
from fractions import Fraction


def subdivisions(j):
    """Largest power of two at most 2^(j/2)/(j+1)^2, with minimum one."""
    integer_quotient = (1 << j) // (j + 1) ** 4
    return 1 << max(0, (integer_quotient.bit_length() - 1) // 2)


def sample_count(end):
    return sum(subdivisions(j) for j in range(end))


def verify_mesh():
    for j in range(512):
        m = subdivisions(j)
        successor = subdivisions(j + 1)
        assert successor % m == 0 and (1 << j) % m == 0
        assert (2 * m) ** 2 * (j + 1) ** 4 > (1 << j)
        if m > 1:
            assert m ** 2 * (j + 1) ** 4 <= (1 << j)
    for j in (16, 32, 64, 128):
        print('octave', j, 'subdivisions', subdivisions(j), 'earlier samples', sample_count(j))


def verify_relocated_shells():
    left, right = 64, 112
    middle = (left + right) // 2
    baseline = lambda n: Fraction(1, n + 1)
    mass = baseline(left) - baseline(right)
    for destination in (left + 1, right):
        def tail(n):
            if left < n < right:
                return baseline(right) + (mass if n < destination else 0)
            return baseline(n)
        assert all(tail(n) >= tail(n + 1) for n in range(0, 4 * right))
        # No sampled endpoint lies strictly inside the relocated block.
        for n in range(1, 2 * right):
            if any(left < t < right for t in (n, 2 * n, 4 * n)):
                continue
            assert (tail(n) - 3 * tail(2 * n) + 2 * tail(4 * n)
                    == baseline(n) - 3 * baseline(2 * n) + 2 * baseline(4 * n))
        print('relocation to', destination, 'signed midpoint change', tail(middle) - baseline(middle))


if __name__ == '__main__':
    verify_mesh()
    verify_relocated_shells()
