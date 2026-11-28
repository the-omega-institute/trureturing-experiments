"""达到十二阶连续时间质量响应锐界的传播核在荷五上的完整预测。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq

model = run_path(str(Path(__file__).with_name("ch39-cyclic-casimir-semigroups.py")))


def crossing(amplitude_half, reference, multiplier):
    def residual(t):
        return (multiplier * t - amplitude_half) * (t + amplitude_half).sqrt() - reference

    left, right = fmpq(1, 10), fmpq(3, 25)
    assert residual(arb(left)) < 0 < residual(arb(right))
    for _ in range(160):
        middle = (left + right) / 2
        gap = residual(arb(middle))
        if gap < 0:
            left = middle
        else:
            assert gap > 0
            right = middle
    return arb(left).union(arb(right))


def verify():
    ctx.prec = 256
    x = (3 - arb(5).sqrt()) / 2
    amplitude = (1 - x**4) / 2
    c = amplitude / 2
    b = x - amplitude / 3
    V = (-arb(3).sqrt() * x.log()).exp()
    t0 = c * (1 + b) / (V - b)
    T = x**2
    tau = crossing(c, b, V)
    assert 0 < t0 < tau < T
    assert T + c < 1 and t0 + c > b**(arb(4) / 3)
    assert c > T  # 此时 v=(y+c)/t>1，自动满足下界。
    assert V * t0 - c < b / (t0 + c).sqrt()
    assert b / (T + c).sqrt() < V * T - c

    def charge_five(t, y):
        return y - t**2 / (c + y)

    low_end = charge_five(t0, b * (t0 + c))
    minimum = charge_five(T, b * (T + c))
    maximum = (V - 1 / V) * tau - c
    assert minimum < low_end
    assert arb(".02100303662736406") < minimum < arb(".02100303662736408")
    assert arb(".3431294507832791") < maximum < arb(".3431294507832793")

    # 直接从各端点的真实跳率算 Fourier 乘子，零率由稀疏支撑精确落实。
    A = -2 * x.log()
    B = -2 * b.log() / 3
    s = T + c
    v = (c + b * s) / T
    split = v.log() / arb(3).sqrt()
    minimum_rates = ({1: A/2 + split, 5: A/2 - split}, {4: B, 6: -s.log()/2})
    h = -(tau + c).log()/2
    maximum_rates = ({1: A, 6: -(tau/T).log()/2}, {2: h, 4: B-h})
    for (positive, reference), predicted in ((minimum_rates, minimum), (maximum_rates, maximum)):
        assert all(rate > 0 for rate in (*positive.values(), *reference.values()))
        plus = model["eigenvalues"](positive)
        minus = model["eigenvalues"](reference)
        for q, source in ((1, -c), (2, -amplitude/3), (3, c), (4, amplitude/3), (6, 2*amplitude)):
            assert abs(minus[q] - plus[q] - source) < arb("1e-45")
        assert abs(minus[5] - plus[5] - predicted) < arb("1e-45")
        time_two_q1 = minus[1]**2 - plus[1]**2
        time_two_q3 = minus[3]**2 - plus[3]**2
        recovered_y = (-time_two_q1 / c - c) / 2
        recovered_t = (time_two_q3 / c - c) / 2
        assert abs(charge_five(recovered_t, recovered_y) - predicted) < arb("1e-45")
    print("最优传播的荷五响应", minimum.str(18), maximum.str(18), "上界取点", tau.str(18))


if __name__ == "__main__":
    verify()
