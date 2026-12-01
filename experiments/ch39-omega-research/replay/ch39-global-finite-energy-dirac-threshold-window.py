"""有限固有时窗内的全同源环面一圈阈值上界。"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from flint import arb, ctx


ctx.prec = 192
ctx.threads = 1
PI = arb.pi()
SOURCES = {
    "ch39-source-clock-gauge-mismatch-light-mode.md":
        "fd48411db8575694a570fb729b3a492b999ee8cc05b743fbdb6fd7e6d2cd27af",
    "ch39-two-actual-native-dirac-determinant-thresholds.md":
        "31279a47ac2eb0bc22839e2074cd83d1394f6094bd82f2909450080e7dc40a2c",
}


def rational(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def multiply(left, right):
    return tuple(tuple(sum(left[i][k] * right[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))


def phase_matrix(r):
    return ((1 + r, -r), (-r, 1 + r))


def check_spectrum_and_boundary():
    for name, digest in SOURCES.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest

    H = ((F(4, 5), F(-1, 5)), (F(-1, 5), F(4, 5)))
    G = ((F(4, 3), F(1, 3)), (F(1, 3), F(4, 3)))
    assert multiply(H, G) == ((1, 0), (0, 1))
    # 对角方向和反对角方向的本征值，保证 H >= 3/5 I，G >= I。
    assert (H[0][0] + H[0][1], H[0][0] - H[0][1]) == (F(3, 5), 1)
    assert (G[0][0] + G[0][1], G[0][0] - G[0][1]) == (F(5, 3), 1)
    assert H[0][0] * H[1][1] - H[0][1] ** 2 == F(3, 5)
    swap = ((0, 1), (1, 0))
    assert multiply(swap, multiply(G, swap)) == G
    assert multiply(swap, phase_matrix(1)) == phase_matrix(-2)
    assert multiply(phase_matrix(1), phase_matrix(1)) == phase_matrix(4)
    assert tuple(map(abs, (phase_matrix(1)[0][0] + phase_matrix(1)[0][1],
                           phase_matrix(1)[0][0] - phase_matrix(1)[0][1]))) == (1, 3)

    representations = ((3, 2, F(1, 6)), (3, 1, F(-2, 3)),
                       (3, 1, F(1, 3)), (1, 2, F(-1, 2)), (1, 1, F(1)))
    traces = [(F(3, 5) * y**2 * nc * nw,
               F(nc, 2) if nw == 2 else F(0),
               F(nw, 2) if nc == 3 else F(0)) for nc, nw, y in representations]
    assert tuple(map(sum, zip(*traces))) == (2, 2, 2)
    b1, b2, b3 = F(41, 10), F(-19, 6), F(-7)
    b12, b23 = b1 - b2, b2 - b3
    p = [(t1 - t2, t2 - t3) for t1, t2, t3 in traces]
    c = tuple(b23 * p12 - b12 * p23 for p12, p23 in p)
    assert c == (-9, F(67, 10), F(22, 5), F(-22, 5), F(23, 10))
    assert sum(c) == 0
    q, u, d, l, e = c
    assert sum(abs(weight) for weight in (q+d, u, l, e)) == 18
    assert q + d == -F(23, 5) and u + q + d == F(21, 10)
    assert l == -F(22, 5) and e == F(23, 10)
    assert -(q + d + l) == 9

    # 文献 1 TeV 列，中心及独立边际矩形的单调角点。
    couplings = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
    widths = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
    weights = (b23, -(b12 + b23), b12)

    def required(corner):
        return -4 * PI * rational(sum(w / g**2 for w, g in zip(weights, corner)))

    lower_corner = tuple(g - width if weight > 0 else g + width
                         for g, width, weight in zip(couplings, widths, weights))
    upper_corner = tuple(2 * g - low for g, low in zip(couplings, lower_corner))
    center, lower, upper = map(required, (couplings, lower_corner, upper_corner))
    assert arb("40.58190070") < center < arb("40.58190071")
    assert arb("40.06000838") < lower < arb("40.06000839")
    assert arb("41.09986209") < upper < arb("41.09986210")
    return center, lower, upper


def ground_bounds():
    # t <= 1：去掉 Poisson 零频，各壳 8m，p_k >= p0 m²。
    area = PI * rational("3/5").sqrt()
    p0 = rational("3/5") * PI**2
    q = (-p0).exp()
    short_time = 18 * 8 * area * q / (p0 * (1 - q)**2)
    assert short_time < arb("0.16")

    # t >= 1：中心坐标中，每对整数 ±j 的两种距离分别 >= j-1/2、j。
    amplitude = (1 + (-rational("3/4")).exp()
                 + arb(-2).exp() / (1 - arb(-4).exp())
                 + (-rational("15/4")).exp() / (1 - arb(-5).exp()))
    assert amplitude < arb("1.634")

    def e1_upper(a):
        # [a,1] 二次 Taylor 上界，[1,2] 与 [2,∞) 分别用 1/z <= 1,1/2。
        return (-a.log() - (1 - a) + (1 - a*a) / 4
                + arb(-1).exp() - arb(-2).exp() / 2)

    residual = (2 * amplitude * e1_upper(rational("1/4"))
                + amplitude**2 * e1_upper(rational("1/2")))
    assert residual < arb("5.644")
    return short_time, residual


def magnetic_bound():
    area = PI * rational("3/5").sqrt()
    p0 = rational("3/5") * PI**2
    h = arb(3).sqrt() / PI
    beta = rational("12/5")
    assert h > rational("1/2")
    assert PI * rational("3/5").sqrt() > beta
    assert 4 * area / p0 < 2

    # 逐个非零 Fourier 格点、正磁层取正积分的上界。
    modes, levels = 4, 36
    finite = arb(0)
    for i, j in product(range(-modes, modes + 1), repeat=2):
        if i == j == 0:
            continue
        p = PI**2 * rational(F(4*i*i - 2*i*j + 4*j*j, 5))
        for level in range(1, levels + 1):
            z = 2 * (p * level * h).sqrt()
            # sqrt(1+w/(2z)) <= 1+w/(4z) 后积 Gamma 矩。
            finite += (2 * area * (-z).exp() * (PI*z/2).sqrt()
                       * (1 + 3/(8*z)) / p)

    q = (-beta).exp()
    mode_tail = (16 * (1 + 2/beta + 2/beta**2) * q**(modes+1)
                 / ((modes+1) * (1-q)))
    root_levels = arb(levels).sqrt()
    level_tail = (16 * (2*root_levels/beta + 2/beta**2)
                  * q**root_levels / (1-q**root_levels))
    tail = mode_tail + level_tail
    assert tail < arb("0.000095")
    total = finite + tail
    assert total < arb("0.16")
    return finite, tail, total


def main():
    center, lower, upper = check_spectrum_and_boundary()
    short_time, residual = ground_bounds()
    magnetic_finite, magnetic_tail, magnetic = magnetic_bound()
    # M_KK / mu0 <= 10^14：B=(M_KK/mu0)^2 <= 10^28。
    light_mode = rational("23/5") * arb(9).log() + rational("22/5") * 28 * arb(10).log()
    # 磁项对每相位均适用任意子窗，基态余量仅计负权的绝对和 9。
    exact_estimate = (light_mode + short_time + 9*residual + 18*magnetic) / (3*PI)
    rounded_bound = (light_mode + arb("0.16") + 9*arb("5.644")
                     + 18*arb("0.16")) / (3*PI)
    assert exact_estimate < rounded_bound < arb("36.89") < lower
    assert center - arb("36.89") > arb("3.69")
    assert lower - arb("36.89") > arb("3.17")
    assert (lower - arb("36.89")) / rational("111/10") > arb("0.2855")
    print(json.dumps({
        "source_sha256": SOURCES,
        "scheme": "s in [mu^-2,mu0^-2], mu0=1000 GeV",
        "M_KK_GeV": [10**13, 10**17],
        "energy_window_GeV": [10**3, 10**17],
        "required_delta_J_center": center.str(15),
        "required_delta_J_box_endpoints": [lower.str(15), upper.str(15)],
        "ground_short_time_upper": short_time.str(15),
        "ground_excitation_upper_per_phase": residual.str(15),
        "magnetic_finite_upper": magnetic_finite.str(15),
        "magnetic_tail_upper": magnetic_tail.str(15),
        "magnetic_upper_per_phase": magnetic.str(15),
        "light_mode_upper": light_mode.str(15),
        "rounded_delta_J_bound": rounded_bound.str(15),
        "certified_delta_J_strict_upper": "36.89",
        "certified_J_strict_upper_box": "-3.17",
        "crossing_exists": False,
        "all_torus_including_zero_modes": True,
        "proof_energy_domain": "all finite mu >= mu0",
    }, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
