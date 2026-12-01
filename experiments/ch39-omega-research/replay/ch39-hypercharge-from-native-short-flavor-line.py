"""按固定源码复算原生短味线的超荷和乐和首 Landau 层以下的规范阈值。"""

from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
CLOCK = "ch39-real-zero-clock-flat-twists-three-chiral-modes.py"
THRESHOLDS = "ch39-native-dirac-tower-gauge-threshold-projection.py"
WILSON = "ch39-native-plaquette-finite-wilson-flavor-kinetic.py"
SOURCES = {
    CLOCK: "38f6deaebdba50b1f97ca6560451c2c1471fae59a3fb7e5deb582203bf956467",
    THRESHOLDS: "b1bbd28d1867c0e47dc2476b9a48eddc9d994cb6ed0d9c496051464f306f3d6f",
    WILSON: "3cc48a317e085117412dc2f7b4e14677fdc3d8c959f162a70048426c8d707131",
}
V_MODES = ((0, 0), (1, 1), (0, -1), (1, 2))


def check_sources(sources):
    for name, expected in sources.items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"固定输入的 SHA-256 不符：{name}")


def effective_matrix(charge, sign):
    return ((sign + charge, -charge), (-charge, sign + charge))


def geometry(clock, flux, algebra, wilson):
    apply, transpose = algebra["apply"], algebra["transpose"]
    inverse, multiply = algebra["inverse"], algebra["multiply"]
    dot, add, scale = flux["dot"], flux["add"], flux["scale"]
    cycle_phase = algebra["null_cycle_phase"]
    steps, faces = wilson["STEPS"], wilson["FACES"]
    evaluate_face = wilson["evaluate_face"]
    metric = tuple(tuple(Fraction(int(i == j)) - Fraction(1, 5) for j in range(4))
                   for i in range(4))
    short = flux["SHORT"]
    long = apply(algebra["rational_star"](metric), short)
    forms = flux["signed_triplet"](short, long)
    basis_u, basis_v = flux["NULL_BASES"]
    d = add(steps[2], scale(-1, steps[3]))
    ell = apply(metric, d)
    assert d == ell == (0, 0, 1, -1)
    assert dot(ell, d) == 2
    assert tuple(dot(ell, cycle) for cycle in basis_u) == (1, -1)
    assert tuple(dot(ell, cycle) for cycle in basis_v) == (0, 0)
    phase_x, phase_y = clock["FLAT_X"][0], clock["FLAT_Y"][0]
    assert (dot(phase_x, d), dot(phase_y, d)) == (1, -1)
    zero = (0, 0, 0, 0)
    assert cycle_phase(short, zero, d)[:2] == (0, 0)
    for cycle in steps[:4]:
        assert cycle_phase(short, zero, scale(dot(ell, cycle), d))[:2] == (0, 0)

    def endomorphism(direction, covector):
        return tuple(tuple(a * b for b in covector) for a in direction)

    native_map = endomorphism(d, ell)
    orbit = set()
    transfers = 0
    for order in permutations(range(5)):
        if algebra["parity"](order) < 0:
            continue
        tangent = transpose(tuple(steps[i] for i in order[:4]))
        cotangent = transpose(tangent)
        exterior = algebra["exterior_square"](cotangent)
        moved_forms = tuple(apply(exterior, form) for form in forms)
        orbit.add(moved_forms)
        exponents = [tuple(evaluate_face(form, steps[i], steps[j]) for form in moved_forms)
                     for i, j in faces]
        assert tuple(column.count(0) for column in zip(*exponents)) == (7, 3, 0)
        used = {vertex for face, entries in zip(faces, exponents) if entries[0]
                for vertex in face}
        assert len(used) == 3
        first, second = (vertex for vertex in range(5) if vertex not in used)
        complement = add(steps[first], scale(-1, steps[second]))
        carried = apply(inverse(tangent), d)
        assert carried in (complement, scale(-1, complement))
        moved_ell = apply(metric, carried)
        assert all(entry.denominator == 1 for entry in moved_ell)
        assert moved_ell == apply(cotangent, ell)
        assert endomorphism(carried, moved_ell) == multiply(
            multiply(inverse(tangent), native_map), tangent
        )
        bare_correction = flux["pullback_phase"](algebra, short, moved_forms[0], zero,
                                                cotangent)
        assert cycle_phase(moved_forms[0], bare_correction, carried)[1] == 0
        assert tuple(dot(apply(cotangent, phase), carried) for phase in (phase_x, phase_y)
                     ) == (1, -1)
        transfers += 1
    assert (len(orbit), transfers) == (20, 60)

    grams, _, _, _ = clock["geometry_certificate"](flux, algebra)
    assert all(sum(gram[i][i] for i in range(2)) <= 8 for gram in grams)
    assert inverse(grams[0]) == ((Fraction(4, 3), Fraction(1, 3)),
                                 (Fraction(1, 3), Fraction(4, 3)))
    assert inverse(grams[1]) == ((2, -1), (-1, Fraction(2, 3)))
    return {"flux_orbit_size": len(orbit), "A5_pullbacks_checked": transfers,
            "d": d, "ell": tuple(map(int, ell)), "P": tuple(tuple(map(int, row)) for row in native_map),
            "chi_on_Nu": ("x-y", "y-x"), "chi_on_Nv": (0, 0)}


def sub_landau_levels(turns, line, cutoff):
    # [0,1)² 内的角与方盒外的格点至少相差四个单位，动量代价至少 16/8。
    assert all(0 <= turn < 1 for turn in turns)
    assert 0 < cutoff < 2
    levels = {}
    for shift in product(range(-3, 5), repeat=2):
        a, b = (turn - integer for turn, integer in zip(turns, shift))
        if line == "u":
            energy = 5 * (a + b)**2 / 6 + (a - b)**2 / 2
        else:
            energy = 2 * (a - b / 2)**2 + b**2 / 6
        assert 0 < energy
        if energy < cutoff:
            levels[shift] = energy
        else:
            assert energy > cutoff
    return levels


def gauge_steps(gauge, algebra):
    fields = gauge["FIELDS"]
    traces = gauge["check_gauge"](algebra["determinant"])["dynkin_traces"]
    projected = gauge["project"]
    # q 与中心块上的实际表示次数一致。
    center_charges = (-2 + 3, 2 * -2, 2, -3, 2 * 3, 0)
    assert tuple(field[2] for field in fields.values()) == center_charges
    for charge, sign in product(center_charges, (-1, 1)):
        assert algebra["determinant"](effective_matrix(charge, sign)) == sign * (sign + 2 * charge)
        assert sign + 2 * charge != 0
    q_matrix = effective_matrix(*fields["Q"][2:])
    down_matrix = effective_matrix(*fields["d^c"][2:])
    assert down_matrix == tuple(tuple(-entry for entry in row) for row in reversed(q_matrix))
    groups = (tuple(fields), ("e^c",), ("Q", "d^c"), ("N^c",), ("L",), ("u^c",))
    beta = [tuple(Fraction(4, 3) * sum(column) for column in
                  zip(*(traces[field] for field in group))) for group in groups]
    differences = [projected(step) for step in beta]
    assert differences == [(0, 0), (Fraction(4, 5), 0), (Fraction(-8, 5), 0),
                           (0, 0), (Fraction(-4, 15), Fraction(2, 3)),
                           (Fraction(16, 15), Fraction(-2, 3))]
    det2 = gauge["det2"]
    assert det2(differences[1], differences[2]) == 0
    assert det2(differences[1], differences[4]) == Fraction(8, 15)
    assert tuple(map(sum, zip(*differences[1:]))) == (0, 0)
    return groups, beta, differences


def sample(index, cut, signs, clock, hardy_z, frequencies, fields, groups, beta, differences):
    denominator = clock["HEIGHT_SCALE"]
    left, right = (arb(tick) / denominator for tick in (cut, cut + 1))
    counts = tuple(int(endpoint.zeta_nzeros().unique_fmpz()) for endpoint in (left, right))
    assert counts == (index - 1, index)
    assert all(sign * hardy_z(endpoint) > 0 for sign, endpoint in zip(signs, (left, right)))
    height = left.union(right)
    residue, ticks = clock["torus_residue"], clock["interval_ticks"]
    turns = tuple(residue(height * frequency) for frequency in frequencies)
    cutoff = arb(3).sqrt() / arb.pi()

    u_levels = {}
    for name, (_, _, charge, sign) in fields.items():
        effective = tuple(residue(sum(c * t for c, t in zip(row, turns)))
                          for row in effective_matrix(charge, sign))
        levels = sub_landau_levels(effective, "u", cutoff)
        assert tuple(levels) == ((1, 0),)
        u_levels[name] = levels[(1, 0)]
    assert u_levels["d^c"].overlaps(u_levels["Q"])
    # 两角交换并同时反号给出严格同谱，上面的区间重叠仅作复算核对。
    v_turns = (turns[0], residue(turns[1] + arb(1) / 2))
    v_levels = sub_landau_levels(v_turns, "v", cutoff)
    assert v_levels.keys() == set(V_MODES)

    ordered = [(v_levels[V_MODES[0]], 0)]
    for number, group in enumerate(groups[1:], start=1):
        energy = u_levels[group[0]]
        if group == ("Q", "d^c"):
            energy = energy.union(u_levels["d^c"])
        ordered.append((energy, number))
    ordered.extend((v_levels[shift], 0) for shift in V_MODES[1:])
    assert all(first < second for (first, _), (second, _) in zip(ordered, ordered[1:]))

    out = []
    for i, (energy, group_index) in enumerate(ordered):
        inverse_differences = [arb(0), arb(0)]
        # m=2πM√energy，因此 log(m/m_j)=log(energy/energy_j)/2。
        for previous, previous_group in ordered[:i]:
            factor = -(energy / previous).log() / (4 * arb.pi())
            for k, coefficient in enumerate(differences[previous_group]):
                inverse_differences[k] += factor * clock["ball"](coefficient)
        out.append({
            "line": "v" if group_index == 0 else "u",
            "fields": groups[group_index],
            "D2_over_4pi2": ticks(energy),
            "delta_b": tuple(map(str, beta[group_index])),
            "projected_delta_b": tuple(map(str, differences[group_index])),
            "inverse_coupling_differences_at_step": [ticks(a) for a in inverse_differences],
        })
    return {"index": index, "height_guard_numerators": (cut, cut + 1),
            "height_guard_denominator": denominator, "zero_counts": counts,
            "hardy_z_signs": signs, "x_y_turns": [ticks(turn) for turn in turns],
            "chi_turns_coefficient_of_ell": ticks(turns[0] - turns[1]),
            "common_first_landau_cut_D2_over_4pi2": ticks(cutoff),
            "ordered_positive_steps": out}


def main():
    if not __debug__:
        raise RuntimeError("复算需启用 Python 断言。")
    check_sources(SOURCES)
    clock, gauge, wilson = (run_path(str(ROOT / name)) for name in (CLOCK, THRESHOLDS, WILSON))
    dependencies = {f"ch39-{name}": digest for name, digest in clock["SOURCES"].items()}
    check_sources(dependencies)
    flux, algebra, zeta = (run_path(str(ROOT / f"ch39-{name}.py")) for name in (
        "native-three-flavor-flux-orbits-kinetic-gap",
        "three-family-cartan-native-metric-discriminant", "four-high-magnetic-targets",
    ))
    on_torus = geometry(clock, flux, algebra, wilson)
    groups, beta, differences = gauge_steps(gauge, algebra)
    ctx.threads = 1
    with ctx.workprec(192):
        frequencies, radicands = clock["frequency_certificate"]()
        samples = [sample(index, cut, signs, clock, zeta["hardy_z"], frequencies,
                          gauge["FIELDS"], groups, beta, differences)
                   for index, (cut, signs) in clock["HEIGHT_CUTS"].items()]
    print(json.dumps({
        "source_sha256": SOURCES | dependencies,
        "integer_torus": on_torus,
        "clock_radicands": radicands,
        "outward_interval_denominator": clock["SCALE"],
        "det_first_two_nonuniversal_projected_beta_steps": "0",
        "det_first_independent_projected_beta_steps_e_L": "8/15",
        "samples": samples,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
