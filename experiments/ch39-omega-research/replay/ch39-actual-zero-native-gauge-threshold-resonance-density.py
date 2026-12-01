"""用标准库精确复算原生规范阈值投影、扭点及尾指数。"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from json import dumps
from math import gcd, isqrt, lcm, pi
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
GAUGE = "ch39-native-dirac-tower-gauge-threshold-projection.py"
SOURCES = {
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    GAUGE: "b1bbd28d1867c0e47dc2476b9a48eddc9d994cb6ed0d9c496051464f306f3d6f",
    "ch39-native-dirac-tower-gauge-threshold-projection.md":
        "8c5c37b443e3bbff032869bbe9075072111882a9398945a66a76c13db7b4d5aa",
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def main():
    for name, expected in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected,
                f"固定输入 SHA-256 不符 {name}")
    gauge = run_path(str(HERE / GAUGE))
    fields = gauge["FIELDS"]
    project = gauge["project"]
    names = ("Q", "u^c", "d^c", "L", "e^c")
    beta = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    beta_12, beta_23 = project(beta)
    require(beta_23 / beta_12 == Fraction(115, 218), "标准模型斜率比错误")
    projection = (115, -333, 218)
    require(dot(projection, beta) == sum(projection) == 0, "投影未消去跑动或共同项")

    signed_scaling, determinants, traces, coefficients = {}, {}, {}, {}
    for name in names:
        color, weak, charge, sign = fields[name]
        r = sign * charge
        matrix = ((1 + r, -r), (-r, 1 + r))
        require(tuple(dot(row, (1, 1)) for row in matrix) == (1, 1), "对角方向错误")
        signed_scaling[name] = 1 + 2*r
        determinants[name] = abs(signed_scaling[name])
        require(matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
                == signed_scaling[name], "行列式错误")
        traces[name] = (Fraction(3, 5) * color * weak * Fraction(charge, 6)**2,
                        Fraction(color, 2) * (weak == 2),
                        Fraction(weak, 2) * (color == 3))
        coefficients[name] = dot(projection, traces[name]) / 30

    require(tuple(signed_scaling.values()) == (3, 9, -3, -5, -11), "荷序或味符号错误")
    require(tuple(coefficients.values()) == (-9, Fraction(67, 10), Fraction(22, 5),
                                              Fraction(-22, 5), Fraction(23, 10)),
            "相对规范迹系数错误")
    require(tuple(map(sum, zip(*traces.values(), strict=True))) == (2, 2, 2)
            and sum(coefficients.values()) == 0, "整代共同项未消去")

    denominator = lcm(*determinants.values())
    classes = defaultdict(list)
    for numerator in range(denominator):
        vanishing = tuple(name for name in names
                          if signed_scaling[name] * numerator % denominator == 0)
        if vanishing:
            order = denominator // gcd(denominator, numerator)
            classes[order, vanishing].append(numerator // (denominator // order))

    require(dict(classes) == {(1, names): [0], (3, names[:3]): [1, 2],
                              (5, ("L",)): [1, 2, 3, 4], (9, ("u^c",)): [1, 2, 4, 5, 7, 8],
                              (11, ("e^c",)): list(range(1, 11))}, "扭点分类不一致")
    require(sum(len(numerators) for numerators in classes.values()) == 23, "扭点去重失败")

    rows, rates = [], {"positive": [], "negative": []}
    for (order, vanishing), numerators in sorted(classes.items()):
        coefficient = sum(coefficients[name] for name in vanishing)
        trace_sum = tuple(map(sum, zip(*(traces[name] for name in vanishing), strict=True)))
        tail = "positive" if coefficient < 0 else "negative" if coefficient > 0 else "bounded"
        row = {"order": order, "numerators": numerators, "count": len(numerators),
               "vanishing": vanishing, "c_sum": str(coefficient), "tail": tail,
               "projected_trace": tuple(map(str, project(trace_sum)))}
        if coefficient:
            rate = Fraction(3, abs(coefficient))
            rates[tail].append((rate, order, len(numerators)))
            row["rate_over_pi"] = str(rate)
            row["rate_approx"] = float(rate) * pi
        if len(vanishing) == 1:
            # π/sqrt(det(4π² M_r^T H^-1 M_r)) = sqrt(3/5)/(4π |det M_r|).
            row["ellipse_weight_without_sqrt_3_over_5_over_pi"] = str(
                Fraction(1, 4 * determinants[vanishing[0]]))
        rows.append(row)

    positive, negative = (min(rates[tail]) for tail in ("positive", "negative"))
    require(positive == (Fraction(15, 22), 5, 4) and negative == (Fraction(30, 67), 9, 6),
            "主导尾指数或扭点重数错误")
    require(all(rate > negative[0] * Fraction(3, 2) for rate, order, _ in rates["negative"]
                if order != negative[1]), "负尾余项指数选择错误")

    origin_direction_ratio = Fraction(1)
    for name in names:
        exponent = 10 * coefficients[name]
        require(exponent.denominator == 1, "原点方向检验需要整指数")
        origin_direction_ratio *= Fraction(determinants[name]) ** int(exponent)
    require(origin_direction_ratio == Fraction(3**88 * 11**23, 5**44) > 1,
            "原点的两个轴向极限应不同")

    # 三个钟相位的二次域彼此不同，每个相位都是无限阶。
    real_numerators = tuple(867 - d//2 for d in (244, 724, 804))
    radicands = tuple(867**2 - a*a for a in real_numerators)
    require(radicands == (196664, 496664, 535464), "原钟相位的根式错误")
    for i, (a, b) in enumerate(zip(real_numerators, radicands, strict=True)):
        require(2*a % 867 != 0 and isqrt(b)**2 != b, "原钟相位不是所需无限阶二次元")
        require(all(isqrt(b * other)**2 != b * other for other in radicands[:i]),
                "两个钟相位落在同一个二次域")

    print(dumps({"sources": SOURCES, "modulus": denominator,
                 "c": {name: str(coefficients[name]) for name in names},
                 "signed_antidiagonal_scaling": signed_scaling, "classes": rows,
                 "positive_rate_over_pi": str(positive[0]),
                 "negative_rate_over_pi": str(negative[0]),
                 "origin_antidiagonal_ratio_is_above_one": origin_direction_ratio > 1},
                ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
