"""Check the integer identities, locked clock, and smooth index witnesses."""

from math import gcd


EM_CHARGES = (2, -1, 0, -3, -2, 1, 3)
HYPERCHARGES = (1, 1, -3, -3, -4, 2, 6)
WEAK_WEIGHTS = (1, -1, 1, -1, 0, 0, 0)
COLOR_DIMENSIONS = (3, 3, 1, 1, 3, 3, 1)
COLOR_CUBIC = (1, 1, 0, 0, -1, -1, 0)
COLOR_QUADRATIC = (1, 1, 0, 0, 1, 1, 0)


def anomalies(record):
    color = sum(n * a for n, a in zip(record, COLOR_CUBIC))
    mixed = sum(n * b * q for n, b, q in zip(record, COLOR_QUADRATIC, EM_CHARGES))
    linear, cubic = (
        sum(n * dim * q**power for n, dim, q in zip(record, COLOR_DIMENSIONS, EM_CHARGES))
        for power in (1, 3)
    )
    return color, mixed, linear, cubic


def totals(record):
    x, y, z, p, u, d, e = record
    return 3 * (x + y), z + p, 3 * u, 3 * d, e


def residuals(indices):
    quark, lepton, up, down, electron = indices
    return electron - up + down, quark - 3 * lepton - 4 * up + 2 * down + 6 * electron


def verify_linear_identities():
    assert tuple((q + 3 * w) // 2 for q, w in zip(HYPERCHARGES, WEAK_WEIGHTS)) == EM_CHARGES
    # Checking every basis vector checks the full identities over Z^7.
    for position in range(7):
        record = tuple(int(i == position) for i in range(7))
        x, y, z, p, u, d, e = record
        color, mixed, linear, cubic = anomalies(record)
        delta, weighted = residuals(totals(record))
        assert (color + mixed, 2 * color - mixed, linear - 3 * mixed) == (
            3 * (x - u), 3 * (y - d), 3 * (e - p),
        )
        assert cubic == 6 * color - 18 * mixed + 9 * linear
        assert weighted == 3 * (delta - z + color + e - p)
    assert tuple(m // gcd(m, 3) for m in (20, 12)) == (20, 4)
    print("Integer identities verified on the seven basis vectors; neutral moduli: 20, 4")


def locked_record(f1, f2, f3, ordering):
    powers = tuple((q + ordering * w) // 2 for q, w in zip(HYPERCHARGES, WEAK_WEIGHTS))
    expected_powers = {
        1: (1, 0, -1, -2, -2, 1, 3),
        -1: (0, 1, -2, -1, -2, 1, 3),
    }
    assert powers == expected_powers[ordering]
    return tuple((0, f1, f2, f3)[abs(power)] for power in powers)


def verify_locked_clock():
    for i in range(3):
        values = tuple(int(j == i) for j in range(3))
        f1, f2, f3 = values
        for ordering, expected in (
            (1, (f1 - f2, -f1, f3 - f2)),
            (-1, (-f2, 0, f3 - f1)),
        ):
            x, y, _, p, u, d, e = locked_record(*values, ordering)
            assert (x - u, y - d, e - p) == expected
    for ordering, expected in ((1, ((-2, 5, 9, -21), 3)), (-1, ((-2, -4, -21, -129), 2))):
        record = locked_record(3, 2, 0, ordering)
        assert (anomalies(record), record[2]) == expected
        assert totals(record) == (9, 5, 6, 9, 0)
        assert residuals(totals(record)) == (3, -12)
        print(f"Clock 38 ordering {ordering:+d}: record={record}, anomalies={anomalies(record)}, Delta=3, D=-12")
    record = locked_record(1, 0, 1, -1)
    assert anomalies(record) == (0, 0, 0, 0)
    assert totals(record) == (3, 1, 0, 3, 1)
    assert residuals(totals(record)) == (4, 12)
    print("Locked reverse anomaly-free family: (F1,F2,F3)=(k,0,k), (z,Delta,D)=(0,4k,12k)")


def verify_anomaly_free_t4_family():
    for a, b in ((1, 0), (0, 1), (-2, 3)):
        record = (a, b, 0, 3 * (a - b), a, b, 3 * (a - b))
        assert anomalies(record) == (0, 0, 0, 0)
        assert residuals(totals(record)) == (0, 0)
    example = (1, 0, 0, 3, 1, 0, 3)
    assert totals(example) == (3, 3, 3, 0, 3)
    print("T4 anomaly-free colored family: (a,b,0,3(a-b),a,b,3(a-b)); example=(1,0,0,3,1,0,3)")


def twisted_totals(a, t, h, b, c, epsilon):
    return (
        3 * a - 2 * b - 3 * c + 6 * t + h,
        a - c + 2 * t - h,
        2 * a - b + 3 * t - 2 * epsilon * h,
        a - b + 3 * t + epsilon * h,
        a + t + epsilon * h,
    )


def reduced_record(charges, n, t, m, epsilon):
    signs = (1, 1, 1, 1, epsilon, epsilon, epsilon)
    return tuple(q * q * n + q * sign * m + t for q, sign in zip(charges, signs))


def verify_reduction_identities():
    for epsilon in (1, -1):
        for n, t, m in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            record = reduced_record(EM_CHARGES, n, t, m, epsilon)
            delta, weighted = residuals(totals(record))
            assert record[2] == t
            assert (delta, weighted) == (t + 12 * epsilon * m, (4 + 16 * epsilon) * 3 * m)
            x, y, _, p, u, d, e = record
            mixed = (1 + epsilon) * m
            assert (x - u, y - d, e - p) == (2 * mixed, -mixed, 3 * mixed)

    # The fixed clock powers and the standard EM circle are different embeddings.
    for ordering in (1, -1):
        powers = tuple((q + ordering * w) // 2 for q, w in zip(HYPERCHARGES, WEAK_WEIGHTS))
        for epsilon in (1, -1):
            differences = []
            for n, m in ((1, 0), (0, 1)):
                x, y, _, p, u, d, e = reduced_record(powers, n, 0, m, epsilon)
                differences.append((x - u, y - d, e - p))
            square_column, mixed_column = differences
            assert any(
                square_column[i] * mixed_column[j] != square_column[j] * mixed_column[i]
                for i, j in ((0, 1), (0, 2), (1, 2))
            )
            assert anomalies(reduced_record(powers, 0, 1, 0, epsilon)) == (0, 0, 0, 0)
    print("Smooth locked circle with either twist: anomaly-free only when n=m=0")


def verify_smooth_examples():
    # The reverse-order k=1 record passes the opposite-sign aggregate image.
    reverse_totals = totals(locked_record(1, 0, 1, -1))
    _, weighted = residuals(reverse_totals)
    assert weighted % 12 == 0 and weighted % 20 != 0
    assert twisted_totals(0, 0, -1, -2, 0, -1) == reverse_totals
    # This same-sign aggregate has t=8 although the nominated neutral index is zero.
    same_sign_record = (0, 0, 0, 20, 0, 0, 20)
    assert anomalies(same_sign_record) == (0, 0, 0, 0)
    assert residuals(totals(same_sign_record)) == (20, 60)
    assert twisted_totals(9, 8, 3, 36, 2, 1) == totals(same_sign_record)
    print("Twisted aggregates: reverse k=1 has D=12; same-sign c2(W)=2 witness has D=60")

    # EM circle: V=A^-1 ⊗ C^3, W=A^3 ⊕ 1. The cup products
    # (n,t,m) are (<c1(A)^2>/2, <c1(B)^2>/2, <c1(A)c1(B)>).
    # Use c1(A)=P1+Q1, c1(B)=m Q1+P2+t Q2 in two hyperbolic planes.
    cases = (
        (1, 0, 0, 1, (4, 1, 0, 9, 4, 1, 9), (0, 0)),
        (1, 1, 0, 1, (5, 2, 1, 10, 5, 2, 10), (1, 0)),
        (1, 1, 1, -1, (7, 1, 1, 7, 7, 1, 7), (-11, -36)),
    )
    for n, t, m, epsilon, expected_record, expected_residuals in cases:
        # Coordinates are (P1,Q1,P2,Q2) with Pi.Qi=1 and cross-pairings zero.
        a_p1, a_q1, a_p2, a_q2 = (1, 1, 0, 0)
        b_p1, b_q1, b_p2, b_q2 = (0, m, 1, t)
        assert n == a_p1 * a_q1 + a_p2 * a_q2
        assert t == b_p1 * b_q1 + b_p2 * b_q2
        assert m == a_p1 * b_q1 + a_q1 * b_p1 + a_p2 * b_q2 + a_q2 * b_p2
        record = reduced_record(EM_CHARGES, n, t, m, epsilon)
        assert record == expected_record
        assert anomalies(record) == (0, 0, 0, 0)
        assert totals(record) == twisted_totals(9 * n, t, 3 * m, 6 * n, 0, epsilon)
        assert residuals(totals(record)) == expected_residuals
        print(f"EM-reduced T4: (n,t,m,epsilon)={(n,t,m,epsilon)}, record={record}, (Delta,D)={expected_residuals}")


if __name__ == "__main__":
    verify_linear_identities()
    verify_locked_clock()
    verify_anomaly_free_t4_family()
    verify_reduction_identities()
    verify_smooth_examples()
