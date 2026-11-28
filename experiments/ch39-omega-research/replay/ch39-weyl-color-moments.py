"""在单代外尔账本中，验证超荷与整数色 Cartan 的前五个正偶矩及十二阶锐界。"""
from math import prod

DIMENSIONS = (6, 3, 3, 2, 1)
CHARGES = (1, -4, 2, -3, 6)
PROFILES = ((2, -1, -1), (3, -1, -2), (4, -1, -3),
            (4, -2, -2), (6, -2, -4), (7, -1, -6))
COUNTS = (280, 5220, 1072, 14955, 7061, 12)


def hyper_trace(f):
    return sum(n*f(q*q) for q, n in zip(CHARGES, DIMENSIONS))


def color_trace(row, f):
    return 3*f(0)+4*sum(f(k*k) for k in row)


def verify():
    total = sum(COUNTS)
    assert total == 28600 and all(count > 0 for count in COUNTS)
    assert all(sum(row) == 0 for row in PROFILES)
    assert hyper_trace(lambda x: x) == 120
    for j in range(7):
        def moment(x):
            return x**j
        hyper = hyper_trace(moment)
        color = sum(n*color_trace(row, moment) for row, n in zip(PROFILES, COUNTS))
        assert color-total*hyper == total*(3048192 if j == 6 else 0)
        print("阶数、超荷迹、色平均迹", 2*j, hyper, color//total)

    def certificate(x):
        return prod(x-k*k for k in (1, 2, 3, 4, 6, 7))
    assert certificate(0) == 1016064 and hyper_trace(certificate) == 0
    assert all(certificate(k*k) >= 0 for k in range(8))
    # |k|>7 时，六个因子均严格为正。
    assert all(color_trace(row, certificate) == 3048192 for row in PROFILES)

    def bounded_certificate(x):
        return -prod(x-k*k for k in (1, 2, 3, 4, 6))
    assert all(bounded_certificate(k*k) >= 0 for k in range(7))
    assert bounded_certificate(0) > 0 and hyper_trace(bounded_certificate) == 0


if __name__ == "__main__":
    verify()
