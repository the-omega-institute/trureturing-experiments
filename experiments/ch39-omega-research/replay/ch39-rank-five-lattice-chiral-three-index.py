"""复算秩五双钟联络在 13^4 四轴 Wilson 格上的 overlap 指标。"""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
RANK_FIVE = "ch39-three-chiral-vectorlike-resonance-extension"
THIRTEEN = "ch39-thirteen-grid-four-axis-native-flavor-index"
SOURCES = {
    RANK_FIVE + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    RANK_FIVE + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    THIRTEEN + ".md": "c119c67828fe8160e683edf46986bc4606b24e641aa3cb5d6067c9ff892252d0",
    THIRTEEN + ".py": "e5537dcf6d5db4046204759065449a28d2883acd0434caeb4c9adb22d464530a",
}
L = 13
LABELS = ("u", "v", "w", "M", "M*")
F = Fraction


def load_sources():
    for name, expected in SOURCES.items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"固定输入的 SHA-256 不符：{name}")
    rank_five = run_path(str(ROOT / (RANK_FIVE + ".py")))
    base = run_path(str(ROOT / (THIRTEEN + ".py")))
    assert base["L"] == L
    load = base["load"]
    clock = load(base["CLOCK"], base["CLOCK_SHA"])
    dependencies = clock["SOURCES"]
    flux_name = "native-three-flavor-flux-orbits-kinetic-gap.py"
    algebra_name = "three-family-cartan-native-metric-discriminant.py"
    hardy_name = "four-high-magnetic-targets.py"
    flux = load("ch39-" + flux_name, dependencies[flux_name])
    algebra = load("ch39-" + algebra_name, dependencies[algebra_name])
    hardy_z = load("ch39-" + hardy_name, dependencies[hardy_name])["hardy_z"]
    return rank_five, base, clock, flux, algebra, hardy_z


def sum_coefficients(forms):
    return tuple(map(sum, zip(*forms)))


def charged_geometry(rank_five, axes, original_flux, original_turns, dot):
    # 同一余切变换搬运六阶扭转和超荷角色。
    kappa = (0, 0, *rank_five["SHIFT"])
    kappa_turns = tuple(dot(kappa, axis) for axis in axes)
    chi = tuple(dot((0, 0, 1, -1), axis) for axis in axes)
    assert kappa_turns == (0, 0, F(1, 6), F(1, 2))
    assert chi == (0, 0, 1, 0)

    u_flux = original_flux[0]
    u_turns = original_turns[0]
    m_turns = tuple((constant + shift, x, y)
                    for (constant, x, y), shift in zip(u_turns, kappa_turns))
    m_dual_turns = tuple(tuple(-coefficient for coefficient in row) for row in m_turns)
    m_dual_flux = tuple(-coefficient for coefficient in u_flux)
    flavor_flux = (*original_flux, u_flux, m_dual_flux)
    flavor_turns = (*original_turns, m_turns, m_dual_turns)
    assert sum_coefficients(flavor_flux) == (0,) * 6
    assert all(sum_coefficients(axis) == (0, 0, 0) for axis in zip(*flavor_turns))

    (name, q, eps), = (field for field in rank_five["FIELDS"] if field[0] == "E")
    assert (name, q, eps) == ("E", 6, -1)
    charged_flux = tuple(tuple(eps * coefficient for coefficient in line) for line in flavor_flux)
    charged_turns = tuple(
        tuple((eps * constant, eps * x + q * h, eps * y - q * h)
              for (constant, x, y), h in zip(line, chi))
        for line in flavor_turns
    )
    assert all(sum_coefficients(axis) == (0, 5 * q * h, -5 * q * h)
               for h, axis in zip(chi, zip(*charged_turns)))
    # u、M、M* 的两条自由轴其线性部分满秩。
    for line, expected in zip((0, 3, 4), (11, 11, 13)):
        (_, a, b), (_, c, d) = charged_turns[line][2:]
        assert abs(a * d - b * c) == expected
    return charged_flux, charged_turns


def finite_certificate(base, algebra, forms):
    curls = [base["exact_curls"](form, algebra["PAIRS"]) for form in forms]
    indices = tuple(a * f - b * e + c * d for a, b, c, d, e, f in forms)
    assert indices == (0, 0, 3, 0, 0)
    r_plus = tuple(2 * L**4 - index for index in indices)
    assert sum(r_plus) == 285607
    max_per_plane = tuple(max(map(abs, plane)) for plane in zip(*forms))
    assert max_per_plane == (1, 1, 0, 0, 0, 3)
    assert arb.pi() < arb(22) / 7
    s_upper = F(2 * 22 * sum(max_per_plane), 7 * L**2)
    gap_square_lower = 1 - 5 * s_upper
    assert gap_square_lower == F(83, 1183) > F(1, 16)
    defects = tuple(2 * (arb.pi() * c / L**2).sin() for c in max_per_plane)
    gap_square = 1 - 5 * sum(defects)
    assert gap_square > arb(70845154429) / 10**12
    return curls, indices, r_plus, defects, gap_square_lower, gap_square


def no_zero_mode_in_four_lines(samples, turns, forms, algebra, clock):
    # Python-flint 积分高度护栏的双钟坐标已经向外取整到 10^-12。
    scale = clock["SCALE"]
    result = []
    for sample in samples:
        x, y = tuple((arb(lo) / scale).union(arb(hi) / scale)
                     for lo, hi in sample["x_y_e12"])
        lines = []
        for line, axis in ((0, 2), (1, 1), (3, 2), (4, 2)):
            assert not any(algebra["skew"](forms[line])[axis])
            constant, x_coeff, y_coeff = turns[line][axis]
            f = clock["ball"](constant) + x_coeff * x + y_coeff * y
            doubled = clock["torus_residue"](2 * f)
            assert 0 < doubled < 1
            distance = clock["enclose_extremum"](min, (doubled, 1 - doubled))
            lower_bound = (arb.pi() * distance / L).sin() / 7
            assert lower_bound > arb(1) / 1000
            lines.append({
                "line": LABELS[line],
                "free_axis": axis + 1,
                "distance_2f_to_integer_e12": clock["interval_ticks"](distance),
                "overlap_singular_value_lower_bound_e12": clock["interval_ticks"](lower_bound)[0],
            })
        result.append({**sample, "rank_two_lines_all_spin_structures": lines})
    return result


def main():
    if not __debug__:
        raise RuntimeError("复算需要启用 Python 断言。")
    rank_five, base, clock, flux, algebra, hardy_z = load_sources()
    rank_five["check_flux_and_phases"]()
    axes, original_flux, original_turns, _, _ = base["geometry"](clock, flux, algebra)
    forms, turns = charged_geometry(rank_five, axes, original_flux, original_turns, flux["dot"])
    ctx.threads = 1
    with ctx.workprec(192):
        curls, indices, r_plus, defects, exact_gap_floor, gap_square = finite_certificate(
            base, algebra, forms
        )
        _, samples = base["interval_evidence"](clock, hardy_z, original_flux)
        sample_checks = no_zero_mode_in_four_lines(samples, turns, forms, algebra, clock)
        ticks = clock["interval_ticks"]
        print(json.dumps({
            "mesh": [L] * 4,
            "lattice_spacing": str(F(1, L)),
            "representation": "dual flavor fundamental, e^c (q=6)",
            "wilson_parameter": 1,
            "negative_kernel_mass": -1,
            "chirality": "Gamma = Z tensor I = -gamma1 gamma2 gamma3 gamma4",
            "source_sha256": SOURCES,
            "lines": LABELS,
            "plane_order": ("12", "13", "14", "23", "24", "34"),
            "charged_plaquette_curls": curls,
            "charged_period_coefficients_1_x_y": [
                [[str(coefficient) for coefficient in row] for row in line] for line in turns
            ],
            "plaquette_defect_e12": [ticks(defect) for defect in defects],
            "rational_lower_bound_for_wilson_square": str(exact_gap_floor),
            "wilson_square_lower_bound_e12": ticks(gap_square)[0],
            "positive_ranks_by_dyadic_refinement_and_adams": r_plus,
            "overlap_indices_by_dyadic_refinement_and_adams": indices,
            "overlap_index_total": sum(indices),
            "actual_zero_samples": sample_checks,
            "overlap_mirror_pairs_on_w": "undetermined",
        }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
