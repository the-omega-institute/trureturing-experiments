"""在单代外尔账本中，验证超荷与整数色 Cartan 的前五个正偶矩及十二阶锐界。"""
from math import lcm, prod

from flint import fmpq, fmpq_mat, fmpq_poly

DIMENSIONS = (6, 3, 3, 2, 1)
CHARGES = (1, -4, 2, -3, 6)
PROFILES = ((2, -1, -1), (3, -1, -2), (4, -1, -3),
            (4, -2, -2), (6, -2, -4), (7, -1, -6))
COUNTS = (280, 5220, 1072, 14955, 7061, 12)


def hyper_trace(f):
    return sum(n*f(q*q) for q, n in zip(CHARGES, DIMENSIONS))


def color_trace(row, f):
    return 3*f(0)+4*sum(f(k*k) for k in row)


def finite_phase():
    # 十二阶界饱和要求六个非零频率，低阶矩唯一确定其平均占据。
    support = (1, 2, 3, 4, 6, 7)
    system = fmpq_mat([[k**(2*j) for k in support] for j in range(6)])
    target = fmpq_mat([[fmpq(hyper_trace(lambda x: x**j)-3*int(j == 0), 4)]
                        for j in range(6)])
    occupancies = system.solve(target).entries()
    assert all(v > 0 for v in occupancies)
    assert lcm(*(int(v.denominator) for v in occupancies)) == sum(COUNTS)
    x = fmpq_poly([0, 1])
    harmonics = [fmpq_poly([1]), x]
    for _ in range(2, 8):
        harmonics.append(2*x*harmonics[-1]-harmonics[-2])
    contrast = (3+4*sum(n*harmonics[k] for n, k in zip(occupancies, support))
                -sum(n*harmonics[abs(q)] for n, q in zip(DIMENSIONS, CHARGES)))
    assert contrast == fmpq(16, 3575)*(1-x)**6*(24*x+67)
    c = fmpq(299, 301)
    assert contrast(c) == fmpq(27999232, 800279174147639261075)
    print("极小四步原相位的单代实角色差", contrast(c))


def verify():
    finite_phase()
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
