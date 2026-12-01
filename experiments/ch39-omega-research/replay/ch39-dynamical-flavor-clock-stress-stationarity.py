"""原五链见证的味和乐驻点复算。"""

import hashlib
import json
import runpy
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from pathlib import Path


REPLAY = Path(__file__).resolve().parent
WITNESS = REPLAY / "ch39-native-five-link-coupled-seven-weight-obstruction.py"
WITNESS_HASH = "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55"


def read_certificate(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"固定证书摘要不符 {path.name}")
    return runpy.run_path(str(path))


def check_witness():
    witness = read_certificate(WITNESS, WITNESS_HASH)
    source = read_certificate(witness["SOURCE"], witness["SOURCE_HASH"])
    metric, inverse, star = witness["check_native_metric"](source)
    original = witness["check_counterexample"](source, metric, inverse, star)
    forms = original["fluxes"]
    assert original["line_indices"] == (0, 0, 3)

    norms = []
    for form in forms:
        scaled_dual = source["apply"](star, form)
        columns = source["transpose"]((form, scaled_dual))
        norms.append(source["flux_gram"](columns)[0][1])
    assert norms == [3, 15, 18]

    stresses = [source["stress"](metric, inverse, form) for form in forms]
    flat_stresses = [sum(tensor, ()) for tensor in stresses]
    assert flat_stresses[1] == tuple(-5 * value for value in flat_stresses[0])
    assert flat_stresses[2] == tuple(-4 * value for value in flat_stresses[0])
    mixed = source["multiply"](inverse, stresses[0])
    square = source["multiply"](mixed, mixed)
    assert sum(square[i][i] for i in range(4)) == norms[0] ** 2
    return tuple(map(int, norms))


def stress_deficit(weights):
    first, second, third = weights
    return 5 * second + 4 * third - first


def check_endpoints(norms):
    deficits = {}
    for bits in product((0, 1), repeat=3):
        if sum(bits) % 2:
            continue
        label = "".join(map(str, bits))
        deficit = stress_deficit(bits)
        deficits[label] = deficit
        if sum(bits):
            energy = sum(norm * weight for norm, weight in zip(norms, bits))
            assert Fraction(deficit, sum(bits)) >= Fraction(3, 2)
            assert Fraction(norms[0] * deficit, energy) >= Fraction(3, 7)

    assert deficits == {"000": 0, "011": 9, "101": 3, "110": 4}
    assert Fraction(deficits["101"], 2) == Fraction(3, 2)
    assert Fraction(norms[0] * deficits["101"], norms[0] + norms[2]) == Fraction(3, 7)
    return deficits


def check_bounds():
    holder_quartic = 1 / (Fraction(1, 5) + Fraction(1, 4))
    assert holder_quartic == Fraction(20, 9)
    assert holder_quartic * 16 == Fraction(320, 9) > 16
    # 边界商对 x 求导的分子，以及判定重根时的判别式。
    a, b, c = 9, -8, 3
    d, e, f = 2, -2, 2
    assert (a * e - b * d, 2 * (a * f - c * d), b * f - c * e) == (-2, 24, -10)
    assert (e**2 - 4 * d * f, -2 * b * e + 4 * (a * f + c * d), b**2 - 4 * a * c) == (
        -12, 64, -44
    )
    assert (8 - 3 * Fraction(82, 100)) ** 2 < 31 < (8 - 3 * Fraction(81, 100)) ** 2
    # p=3、p=4 的严格判定，以及原范数比的导数极值界平方。
    assert 5 > 2**2
    assert max(4, 5) < 2**3
    assert Fraction(7, 4) ** 7 / 4 < 5**2

    with localcontext() as context:
        context.prec = 55
        log_four = Decimal(4).ln()
        log_five = Decimal(5).ln()
        low, high = Decimal(3), Decimal(4)
        for _ in range(130):
            midpoint = (low + high) / 2
            inverse_exponent = 1 / (midpoint - 1)
            holder_sum = (-log_five * inverse_exponent).exp() + (-log_four * inverse_exponent).exp()
            if holder_sum < 1:
                low = midpoint
            else:
                high = midpoint
        threshold = (low + high) / 2
        delta_quartic = (8 - Decimal(31).sqrt()) / 3
        m_four = ((-log_five / 3).exp() + (-log_four / 3).exp()) ** -3
        return {
            "p_star_approx": format(threshold, ".15f"),
            "quartic_arbitrary_positive_c_gap_approx": format(delta_quartic, ".15f"),
            "p4_holder_ratio_infimum_approx": format(m_four, ".15f"),
        }


def check_negative_shift():
    half_angle_cos = Fraction(1, 4)
    s1 = 4 * (1 - half_angle_cos**2)
    s2 = 2 * (1 + half_angle_cos)
    weights = (s1**2, s2**2, s2**2)
    shift = -stress_deficit(weights) / 8
    shifted = tuple(weight + shift for weight in weights)
    assert shift == Fraction(-675, 128)
    assert shifted == tuple(Fraction(value, 128) for value in (1125, 125, 125))
    assert min(shifted) > 0 and stress_deficit(shifted) == 0
    return {"b": str(shift), "weights": list(map(str, shifted))}


def check_polynomial(norms):
    # P(s) = s(9s² - 40s + 52) + s(s - 2)²(s - 4)²。
    def weight(s):
        return s * (9 * s**2 - 40 * s + 52) + s * (s - 2) ** 2 * (s - 4) ** 2

    assert 40**2 - 4 * 9 * 52 == -272
    assert weight(0) == 0
    weights = tuple(map(weight, (4, 2, 2)))
    assert weights == (144, 16, 16) and stress_deficit(weights) == 0

    # 最后一项在 2 和 4 有重根，二阶导数在 2 为 2·2·(2−4)²。
    first_at_two = 27 * 2**2 - 80 * 2 + 52
    first_at_four = 27 * 4**2 - 80 * 4 + 52
    second_at_two = 54 * 2 - 80 + 2 * 2 * (2 - 4) ** 2
    assert first_at_two == 0 and first_at_four == 164 and second_at_two == 44
    # 在 π 和 π/2，s 的一阶导数为 0 和 2，二阶导数为 -2 和 0。
    angular_second = (-2 * first_at_four, 4 * second_at_two, 4 * second_at_two)
    h1, h2, h3 = (norm * slope for norm, slope in zip(norms, angular_second))
    assert (h1, h2, h3) == (-984, 2640, 3168)
    first_minor = h1 + h2
    determinant = first_minor * (h1 + h3) - h1**2
    assert first_minor == 1656 > 0 and determinant == 2648448 > 0
    return {"weights": weights, "restricted_hessian_minors": (first_minor, determinant)}


def main():
    if not __debug__:
        raise SystemExit("请在无 -O 的 Python 中运行复算。")
    norms = check_witness()
    result = {
        "native_flux_norms_squared": norms,
        "zero_multiplier_stress_deficit_over_4_to_p": check_endpoints(norms),
        "native_sharp_gaps": {"weight_normalized": "3/2", "energy_normalized": "3/7"},
        "negative_shared_shift_counterexample": check_negative_shift(),
        "native_polynomial_local_minimum": check_polynomial(norms),
    }
    result.update(check_bounds())
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
