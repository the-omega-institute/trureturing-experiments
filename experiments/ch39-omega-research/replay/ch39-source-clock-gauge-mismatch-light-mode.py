"""复算同源双钟的全 KK 相对行列式、全环面质量界与有限见证。"""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ctx.dps = 60
PI = arb.pi()
POISSON_AREA = arb(15).sqrt() / 5
SHAPE = arb(15).sqrt() / 4
MAGNETIC_STEP = arb(3).sqrt() / PI
GROUND_SCALE = arb(4) / 3
GROUND_CONSTANT = (4 * PI**2 / GROUND_SCALE).log() - PI * SHAPE / 3
KINDS = (1, 4, -2, -3, -6)
NATIVE_CERTIFICATE = "ch39-native-dirac-tower-gauge-threshold-projection.py"
NATIVE_SHA256 = "b1bbd28d1867c0e47dc2476b9a48eddc9d994cb6ed0d9c496051464f306f3d6f"
METRIC_CERTIFICATE = "ch39-three-family-cartan-native-metric-discriminant.py"


def rational(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def assert_between(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def check_native_and_input():
    path = Path(__file__).with_name(NATIVE_CERTIFICATE)
    assert sha256(path.read_bytes()).hexdigest() == NATIVE_SHA256
    native = run_path(str(path))
    metric_path = path.with_name(METRIC_CERTIFICATE)
    assert sha256(metric_path.read_bytes()).hexdigest() == native["SOURCES"][METRIC_CERTIFICATE]
    metric = run_path(str(metric_path))
    gauge = native["check_gauge"](metric["determinant"])
    assert metric["inverse"](((F(4, 5), F(-1, 5)), (F(-1, 5), F(4, 5)))) == (
        (F(4, 3), F(1, 3)), (F(1, 3), F(4, 3)),
    )
    beta12, beta23 = F(109, 15), F(23, 6)
    traces = gauge["dynkin_traces"]
    projection = [
        beta23 * (traces[name][0] - traces[name][1]) - beta12 * (traces[name][1] - traces[name][2])
        for name in ("Q", "u^c", "d^c", "L", "e^c")
    ]
    assert projection == [-9, F(67, 10), F(22, 5), -F(22, 5), F(23, 10)]
    assert sum(projection) == 0

    # Antusch, Hinze, Saad, arXiv:2510.01312v2, 表 2，1 TeV 列。
    couplings = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
    halfwidths = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
    inverse = tuple(4 * PI / rational(g)**2 for g in couplings)
    d12, d23 = inverse[0] - inverse[1], inverse[1] - inverse[2]
    target = rational(beta12) * d23 - rational(beta23) * d12
    assert_between(target, "40.58190070", "40.58190071")
    print("A(1 TeV), D12, D23, required delta J", *(a.str(13) for a in (*inverse, d12, d23, target)))

    # 对每个有固定符号的 1/g_i² 项取单调角点。
    weights = (beta23, -beta23 - beta12, beta12)
    lower_corner = [g - width if weight > 0 else g + width
                    for g, width, weight in zip(couplings, halfwidths, weights)]
    upper_corner = [2 * g - low for g, low in zip(couplings, lower_corner)]
    lower, upper = [
        -4 * PI * rational(sum(w / g**2 for g, w in zip(corner, weights)))
        for corner in (lower_corner, upper_corner)
    ]
    assert_between(lower, "40.06000838", "40.06000839")
    assert_between(upper, "41.09986209", "41.09986210")
    box_target = arb("40.06000838").union(arb("41.09986210"))
    return rational(beta12), d12, d23, target, box_target


def magnetic_coefficients():
    modes, levels = 8, 64
    beta = arb(12) / 5
    q = (-beta).exp()
    assert PI * (arb(3) / 5).sqrt() > beta and MAGNETIC_STEP > arb(1) / 2
    assert 4 * POISSON_AREA / (PI * (arb(3) / 5)) < 2
    mode_tail = 16 * (1 + 2 / beta + 2 / beta**2) * q**(modes + 1) / ((modes + 1) * (1 - q))
    level_tail = (16 * (16 / beta + 2 / beta**2)
                  * q**8 / (1 - q**8))
    assert mode_tail + level_tail < arb("5.17e-7")
    tail = arb(0, "5.17e-7")

    coefficients = []
    for i, j in product(range(-modes, modes + 1), repeat=2):
        if i < 0 or (i == 0 and j <= 0):
            continue
        p = PI**2 * rational(F(4 * i * i - 2 * i * j + 4 * j * j, 5))
        lower = upper = arb(0)
        for level in range(1, levels + 1):
            z = 2 * (p * level * MAGNETIC_STEP).sqrt()
            prefactor = (-z).exp() * (PI * z / 2).sqrt() / p
            cubic = 1 + 3 / (8 * z) - 15 / (128 * z**2) + 105 / (1024 * z**3)
            quartic = cubic - 4725 / (32768 * z**4)
            lower += prefactor * quartic
            upper += prefactor * cubic
        # 只枚举每对 ±(i,j) 的一个代表。
        coefficients.append((i, j, 4 * PI * POISSON_AREA * lower.union(upper)))
    uniform = sum(coefficient for _, _, coefficient in coefficients) + tail
    assert_between(uniform, "0.158", "0.16")
    print("magnetic absolute upper", uniform.upper().str(10))
    return coefficients, tail


def magnetic(a, b, spectrum):
    coefficients, tail = spectrum
    return -sum(coef * (2 * PI * (i * a + j * b)).cos() for i, j, coef in coefficients) + tail


def ground_tail(omega, v):
    q = (-2 * PI * SHAPE).exp()
    assert q < arb(1) / 400
    tail = arb(0)
    for k in range(-8, 9):
        if k:
            amplitude = (-2 * PI * SHAPE * abs(k + v)).exp()
            angle = 2 * PI * (omega + rational(F(k, 4)))
            tail += (1 - 2 * amplitude * angle.cos() + amplitude**2).log()
    assert 4 * q.sqrt() * q**8 / ((1 - q) * (1 - q.sqrt())) < arb("3.3e-22")
    return tail + arb(0, "3.3e-22")


def determinant(a, v, spectrum):
    """返回代表依赖的部分。第二坐标 v 已在 [-1/2,1/2] 内。"""
    omega = a + v / 4
    sine = (PI * omega).sin()
    sinh = (PI * SHAPE * v).sinh()
    ground = -2 * PI * SHAPE * (v**2 + arb(1) / 6) + (4 * (sine**2 + sinh**2)).log()
    return ground + ground_tail(omega, v) + magnetic(a, v, spectrum)


def centered_phase(value):
    return (value + F(1, 2)) % 1 - F(1, 2)


def phases(difference, offset):
    """使用 x=3d+offset, y=2d+offset 的同一对原始钟。"""
    return [
        (rational(centered_phase((3 + r) * difference)) + offset,
         rational(centered_phase((2 - r) * difference)) + offset)
        for r in KINDS
    ]


def certify_global(box_target, spectrum):
    assert -PI * SHAPE / 2 + (4 / PI**2).log() - arb(1) / 4 > arb("-2.68")
    assert arb(1) / 4 + (arb(31) / 15).log() + arb(".16") < arb("1.14")
    assert PI * SHAPE < 6
    universal_constant = (rational("4.6") * arb(9).log()
                          + rational("4.4") * (arb(31) / 48).log() + 36)
    gap = arb("4e-17")
    projection_at_gap = (universal_constant - rational("8.8") * gap.log()) / (3 * PI)
    assert projection_at_gap < arb("39.943") < box_target
    projection_at_1tev = (universal_constant - rational("8.8") * arb("1e-14").log()) / (3 * PI)
    assert projection_at_1tev < arb("34.79")
    origin = (rational("4.6") * (arb(25) / 9).log()
              + rational("6.7") * (arb(81) / 25).log()
              + rational("2.3") * (arb(121) / 25).log() + 36) / (3 * PI)
    assert origin < 6 < box_target

    # 枚举穿孔并固定 L 的四个非共同共振。Q 与 D 的孔皆属于 U。
    punctures = [
        {(F(index, abs(1 + 2 * r)) % 1) for index in range(abs(1 + 2 * r))}
        for r in KINDS
    ]
    assert len(set.union(*punctures)) == 23
    assert {d for d in punctures[3] if sum(d in holes for holes in punctures) == 1} == {
        F(1, 5), F(2, 5), F(3, 5), F(4, 5),
    }
    for difference in (F(1, 5), F(2, 5)):
        for r in (1, 4, -2, -6):
            assert abs(centered_phase((3 + r) * difference)) >= F(1, 5)
            assert abs(centered_phase((2 - r) * difference)) >= F(1, 5)

    # 输入是 L 的短动量，其他各表示离其对应共振点的位移范数至多 (11/5)*gap。
    assert rational("2.2") * gap < arb("1e-16")
    perturbation = arb(0, "1e-16")
    near_l_constant = (GROUND_CONSTANT + ground_tail(perturbation * 5 / 4, perturbation)
                       + magnetic(perturbation, perturbation, spectrum) + arb(0, "1e-28"))
    for numerator in (1, 2):
        q, u, _, _, e = phases(F(numerator, 5), arb(0))
        # 独立区间包围同一扰动的坐标，仅用于估计，约束仍由同一原钟给出。
        fq, fu, fe = [determinant(a + perturbation, v + perturbation, spectrum)
                      for a, v in (q, u, e)]
        log_d2 = ((-rational("4.6") * fq + rational("6.7") * fu + rational("2.3") * fe
                   - 3 * PI * box_target) / rational("4.4") - near_l_constant)
        ratio = (log_d2 / 2).exp()
        assert_between(ratio, "1e-20", "1.84e-19")
        print(f"global matching, L hole d={numerator}/5, mass ratio",
              ratio.lower().str(9), ratio.upper().str(9))
    print("uniform delta J at d_L >= 4e-17 <", projection_at_gap.upper().str(12))
    print("uniform delta J at d_L >= 1e-14 <", projection_at_1tev.upper().str(12))


def certify_witnesses(beta12, d12, d23, target, spectrum):
    inputs = (
        (1, "5.70e-20", "5.75e-20", "5.49e13", "5.50e13", "1.953", "1.955", "-4.556", "-4.553"),
        (2, "1.15e-20", "1.16e-20", "4.55e13", "4.56e13", "1.735", "1.737", "-4.670", "-4.668"),
    )
    for numerator, left, right, mu_lo, mu_hi, s12_lo, s12_hi, s23_lo, s23_hi in inputs:
        difference = F(numerator, 5)
        for epsilon, sign in ((arb(left), 1), (arb(right), -1)):
            q, u, _, light, _ = phases(difference, epsilon)
            fq, fu, fl = [determinant(*phase, spectrum) for phase in (q, u, light)]
            shift = (-rational("4.6") * fq + 9 * fu - rational("4.4") * fl) / (3 * PI)
            assert sign * (shift - target) > arb(".001")
            print(f"witness d={numerator}/5 epsilon={epsilon.str(5)} delta J-target",
                  (shift - target).str(11))

        q, u, _, _, _ = phases(difference, arb(left).union(arb(right)))
        fq, fu = [determinant(*phase, spectrum) for phase in (q, u)]
        # 在已证存在的精确根上用投影等式消去 F_L。
        fl = (-rational("4.6") * fq + 9 * fu - 3 * PI * target) / rational("4.4")
        s12 = (-rational("1.2") * fq + rational("1.4") * fu - fl / 5) / (3 * PI)
        s23 = (fl - fu) / (6 * PI)
        mu = 1000 * (2 * PI * (d12 + s12) / beta12).exp()
        assert (d23 + s23 - rational(F(23, 6)) * (d12 + s12) / beta12).contains(0)
        assert_between(s12, s12_lo, s12_hi)
        assert_between(s23, s23_lo, s23_hi)
        assert_between(mu, mu_lo, mu_hi)
        d_light = rational(F(10, 3)).sqrt() * arb(left).union(arb(right))
        print(f"witness d={numerator}/5: delta D12, delta D23, mu, m_L/M_KK",
              *(value.str(13) for value in (s12, s23, mu, d_light)))


def main():
    if not __debug__:
        raise SystemExit("请用启用 assert 的 Python 运行。")
    beta12, d12, d23, target, box_target = check_native_and_input()
    spectrum = magnetic_coefficients()
    certify_global(box_target, spectrum)
    certify_witnesses(beta12, d12, d23, target, spectrum)


if __name__ == "__main__":
    main()
