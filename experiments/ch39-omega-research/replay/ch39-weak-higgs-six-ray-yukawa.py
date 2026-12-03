"""Check the magnetic translation characters and enclose the reference mass ratios."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


MODEL_PIN = "4f26411ee64dd6cc647955e9f1d18a0c9eabb567"
MODEL_INPUTS = {
    "ch39-weak-quartic-selection.md": "3aacecea5f29d5c2cf3da01d22cde0d667dbd8af5a4e374a12e17bdaf2dcfc50",
    "ch39-weak-quartic-selection.py": "1a193d17a8783e75f07e2d416e68a7274f064ab05f2d7a83fab338b75e7063df",
    "ch39-weak-quartic-selection.json": "61201f380790fb661d591f9f13017accf6df9ed7e051e12df356001df3fea95b",
    "ch39-central-weak-vortex.md": "3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
    "ch39-matched-neutral-yukawa.md": "c3fd71a1c9e69956b3eb1ee149ba915530fc741041381f2df9cc8f579c41778d",
    "ch39-theta-triple-all-couplings.md": "16d0826971062f93070cddb644d7572dbc55de3423b6e9fbdaab683f41901d25",
}


def checked_rays():
    directory = Path(__file__).resolve().parent
    for name, expected in MODEL_INPUTS.items():
        assert sha256((directory / name).read_bytes()).hexdigest() == expected, name

    stem = directory / "ch39-weak-quartic-selection"
    quartic = run_path(str(stem.with_suffix(".py")))["main"]()
    assert json.dumps(quartic, indent=2) + "\n" == stem.with_suffix(".json").read_text()
    rays = [
        (0, a, (2 * a + b) % 3)
        for a, b in product(range(3), (1, -1))
    ]
    assert set(rays) == set(map(tuple, quartic["phase_exponents_with_first_component_fixed"]))
    return rays, quartic["quartic"]


def translation_groups():
    # Work in thirds of a period. x_1 is zero for all three channel groups.
    theta_generator = (1, 1, 1, 2)
    field_exponents = {"u": 2, "d": -1, "e": -3}
    groups = {}
    for field, exponent in field_exponents.items():
        reference = [
            (0, b, c, d) for b, c, d in product(range(3), repeat=3)
            if (b + exponent * c) % 3 == 0
        ]
        active = [
            entry for entry in reference
            if sum(g * x for g, x in zip(theta_generator, entry, strict=True)) % 3 == 0
        ]
        assert len(reference) == 9 and len(active) == 3
        groups[field] = active
    assert groups["u"] == groups["d"] == [(0, 0, 0, 0), (0, 1, 1, 2), (0, 2, 2, 1)]
    assert groups["e"] == [(0, 0, 0, 0), (0, 0, 1, 1), (0, 0, 2, 2)]
    assert set(groups["u"]) & set(groups["e"]) == {(0, 0, 0, 0)}
    chars = []
    for j in range(3):
        for n in range(-4, 5):
            k = F(1, 4) + F(j, 2) + F(3, 2) * n
            eta = F(1, 4) if (j + n) % 2 == 0 else F(-1, 4)
            assert (k - eta).denominator == 1
            character = 3 * (eta + k / 3)
            assert character.denominator == 1
            assert character % 3 == (1 - j) % 3
        chars.append((1 - j) % 3)
    return groups, chars


def enclosure(value, low, high):
    assert arb(str(low)) < value < arb(str(high)), (value, low, high)
    return [str(low), str(high)]


def gaussian_sum(rho, center):
    # For |ell|>=5 and 0<center<=5/4, |center+3ell|>=2|ell|.
    # Since rho>3/8 and pi>3, the omitted absolute sum is <=
    # 2 sum_{ell>=5} e^{-4 ell^2} <= 2 e^{-100}/(1-e^{-20}).
    assert rho > arb(3) / 8
    tail = arb("1e-42")
    assert 2 * arb(-100).exp() / (1 - arb(-20).exp()) < tail
    total = sum(
        (-1 if ell % 2 else 1) * (-arb.pi() * rho * (center + 3 * ell)**2).exp()
        for ell in range(-4, 5)
    )
    return total + arb(0, tail)


def squared_norm(vector):
    return sum(abs(value)**2 for value in vector)


def direct_column(rho, coeffs, r):
    # Integrate the unfolded Gaussian for each Higgs Fourier frequency before
    # assembling the weak components. For |ell| >= 11, |k| >= |ell|.
    tail = arb("1e-50")
    assert rho > arb(3) / 8
    assert 2 * arb(-121).exp() / (1 - arb(-23).exp()) < tail
    column = [acb(0), acb(0)]
    for j, coeff in enumerate(coeffs):
        for ell in range(-10, 11):
            k = arb(1 + 2*j + 6*ell) / 4
            phase = acb(0, 2 * arb.pi() * k * r / 3).exp()
            column[(j+ell) % 2] += coeff * acb(0, 1)**(ell % 4) * phase * (
                -arb.pi() * rho * k**2
            ).exp()
    remainder = sum(abs(value) for value in coeffs) * tail
    return tuple(value + acb(arb(0, remainder), arb(0, remainder)) for value in column)


def closed_column(profile, coeffs, r, omega):
    first, middle, last = profile
    top, center, bottom = [coeff * omega**(2*r*j) for j, coeff in enumerate(coeffs)]
    i = acb(0, 1)
    phase = acb(0, arb.pi() * r / 6).exp()
    return (
        phase * (first*top - i*middle*center + last*bottom),
        phase * (-1)**r * (-i*last*top + middle*center - i*first*bottom),
    )


def reference_rows(rays):
    ctx.prec = 192
    nu = arb(3) / 2
    parameters = (
        ("u", arb(1) / 2, arb(2), -1),
        ("d", arb(1) / 2, arb(-1), 1),
        ("e", -arb(3) / 2, arb(-3), 1),
    )
    checks = {
        "square": {
            "u": ("0.46158", "0.46161", "0.19479", "0.19482"),
            "d": ("0.45592", "0.45595", "0.19351", "0.19355"),
            "e": ("0.47302", "0.47306", "0.19710", "0.19715"),
        },
        "1:3": dict.fromkeys(("u", "d", "e"),
                             ("0.38489", "0.38491", "0.16914", "0.16919")),
    }
    result = {}
    for shape, s in (("square", arb(1)), ("1:3", 1 / arb(3).sqrt())):
        t = 1 / s
        a, b = 1 / s, 3 / t
        rows = {}
        profiles = {}
        widths = {}
        expected_eigenvalues = {}
        for name, left, right, sign in parameters:
            assert left == right + sign * nu
            length_l = ((a + b)**2 + left**2).sqrt()
            length_r = ((a + b)**2 + right**2).sqrt()
            total = (length_l + length_r) / (a + b)
            width_x, width_y = s * a * total, t * b * total
            phase = (right - left) * b / (a + b)
            denom = width_x + nu * s + phase**2 / width_y
            rho = s / nu + 1 / width_y - (s - sign * phase / width_y)**2 / denom
            if shape == "1:3":
                assert rho.overlaps(2 / (3 * arb(3).sqrt()))
            first, middle, last = (gaussian_sum(rho, arb(i) / 4) for i in (1, 3, 5))
            assert first > middle > last > 0
            split = middle * (first-last) - 2 * first * last
            mean = (2 * (first**2+last**2) + 2 * middle**2) / 3
            profiles[name] = (first, middle, last)
            widths[name] = rho
            lower_sq = mean - split / 3
            upper_sq = mean + 2 * split / 3
            assert upper_sq > lower_sq > arb(1) / 4
            expected_eigenvalues[name] = (lower_sq, upper_sq)
            ratio = (upper_sq / lower_sq).sqrt()
            lo, hi, split_lo, split_hi = checks[shape][name]
            rows[name] = {
                "rho": enclosure(rho, lo, hi),
                "selected_split_numerator": enclosure(split, split_lo, split_hi),
                "selected_largest_over_doublet": enclosure(ratio, "1.10", "1.15"),
            }
        # The common left quark block has independent up and down columns
        # on every selected profile. The up column is the weak J of its vector.
        difference_sq = 2 * sum(
            (u - d) * (u - d) for u, d in zip(profiles["u"], profiles["d"], strict=True)
        )
        assert difference_sq < arb(1) / 2500
        omega = acb(-arb(1)/2, arb(3).sqrt()/2)
        ray_rows = []
        for ray in rays:
            coeffs = tuple(
                phase * omega**exponent / arb(3).sqrt()
                for phase, exponent in zip((1, acb(0, -1), -1), ray, strict=True)
            )
            assert arb("0.999999") < squared_norm(coeffs) < arb("1.000001")
            columns = {
                name: [direct_column(widths[name], coeffs, r) for r in range(3)]
                for name in widths
            }
            upper_residue = {}
            for name in widths:
                lower, upper = expected_eigenvalues[name]
                for r, column in enumerate(columns[name]):
                    closed = closed_column(profiles[name], coeffs, r, omega)
                    assert all(a.overlaps(b) for a, b in zip(column, closed, strict=True))
                # Selected rays put the upper eigenvalue at the residue for
                # which omega**(2*r) times the wraparound phase equals 1.
                top_r = (2 * ray[2]) % 3
                upper_residue[name] = top_r
                for r, column in enumerate(columns[name]):
                    expected = upper if r == top_r else lower
                    actual = squared_norm(column)
                    assert actual.overlaps(expected)
                    assert abs(actual - expected) < arb("1e-40")
                    assert actual > arb(1) / 4

            # The up vector is J_W of the direct Gaussian column. Its
            # determinant alongside the down vector is minus this inner product.
            for up, down in zip(columns["u"], columns["d"], strict=True):
                determinant = sum(a.conjugate() * b for a, b in zip(up, down, strict=True))
                assert abs(determinant) > arb(6) / 25
            ray_rows.append({
                "phase_exponents_in_rephased_basis": list(ray),
                "upper_residue": upper_residue,
            })
        result[shape] = {
            "channels": rows,
            "six_ray_columns": ray_rows,
            "reference_joined_quark_rank_per_color": 6,
            "normalized_joined_block_determinant_strict_lower": "0.24",
        }
    return result


def main():
    groups, chars = translation_groups()
    rays, quartic = checked_rays()
    print(json.dumps({
        "weak_quartic_pin": MODEL_PIN,
        "published_quartic_enclosures": quartic,
        "residual_translations_in_third_periods": groups,
        "H_under_x3_plus_one_third_with_Q": chars,
        "constant_flavor_reference": reference_rows(rays),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
