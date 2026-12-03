"""Certify the fixed closed-star Yukawa matrices and their mixing on two zeta zeros."""
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx


NATIVE = "ch39-native-local-top-overlap.py"
NATIVE_SHA = "4df735861e49197403db04f0f6a52c785a52c5b61bbdafbfffd8541b00e57a07"
FIRST = 2_852_211_511
SECOND = FIRST + 1
CHARGES = (1, -4, 2)
DIGITS = 12
TICKS = 10**DIGITS
CONSTRUCTION_SHA = "4b3875bf20eb3ea641ce6375aee9f8678a0492f7432b9042dadbf38ba5a692f7"
NEXT_DYADICS = ((1211203617868501277371646644414891, -80),
                (1211203617868501277371646644414892, -80))


def identity(size):
    return acb_mat([[int(i == j) for j in range(size)] for i in range(size)])


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def real(value):
    assert value.imag.contains(0)
    return value.real


def ticks(value, denominator=TICKS):
    enclosed = [
        int((value.lower() * denominator).floor().unique_fmpz()),
        int((value.upper() * denominator).ceil().unique_fmpz()),
    ]
    assert enclosed[1] - enclosed[0] <= 2
    return enclosed


def column(values):
    return acb_mat([[value] for value in values])


def diagonal(values):
    return acb_mat([
        [value if i == j else 0 for j in range(len(values))]
        for i, value in enumerate(values)
    ])


def heights(native):
    first, _, _, source = native.arithmetic()
    lo, hi = [arb(m) * arb(2)**e for m, e in NEXT_DYADICS]
    lower, upper = arb(1001884150) + arb(35)/64, arb(1001884150) + arb(36)/64
    assert all(x.is_exact() for x in (lower, lo, hi, upper))
    assert first < lower < lo < hi < upper
    assert (lower.zeta_nzeros(), upper.zeta_nzeros()) == (FIRST, SECOND)
    assert native.hardy_z(lo) > 0 > native.hardy_z(hi)
    return (
        (FIRST, first, source["height_dyadics"],
         ["1001884150.15625", "1001884150.1875"], [-1, 1]),
        (SECOND, lo.union(hi), NEXT_DYADICS,
         ["1001884150.546875", "1001884150.5625"], [1, -1]),
    )


def rotation_audit(native, sites, edges):
    # An oriented edge label uses +/- clock exponent and the signed determinant.
    # Equality of these integer labels proves equality for every real height.
    size = len(sites)
    rotate = [sites.index((y, z, x)) for x, y, z in sites]
    assert all(rotate[rotate[rotate[i]]] == i for i in range(size))
    assert [sites[i] for i in range(size) if rotate[i] == i] == [native.POLE]
    labels = {}
    for i, j, _, soft in edges:
        x, y = sites[i], sites[j]
        chord = 2 * (native.R - native.dot(x, y))
        spoke = native.POLE in (x, y)
        orientation = 0 if spoke or chord not in (724, 804) else 1
        scalar = native.R * (native.R + native.dot(native.POLE, x)
                             + native.dot(x, y) + native.dot(y, native.POLE))
        volume = native.det(native.POLE, x, y)
        assert scalar > 0
        labels[i, j] = (chord, spoke, soft, scalar, volume, orientation)
        labels[j, i] = (chord, spoke, soft, scalar, -volume, -orientation)
    assert all(labels[rotate[i], rotate[j]] == label for (i, j), label in labels.items())
    return rotate, acb_mat([[int(i == rotate[j]) for j in range(size)] for i in range(size)])


def star_rows(size, edges, charge):
    transports = identity(size)
    counts = [1] * size
    for i, j, phase, _ in edges:
        counts[i] += 1
        counts[j] += 1
        transports[i, j] = phase**charge
        transports[j, i] = transports[i, j].conjugate()
    assert sum(counts) == size + 2 * len(edges)
    return diagonal([1/arb(n).sqrt() for n in counts]) * transports, counts


def character(rotation, vector):
    omega = acb(-arb(1)/2, arb(3).sqrt()/2)
    mean = (vector.conjugate().transpose() * rotation * vector)[0, 0]
    candidates = [k for k in range(3) if (mean - omega**k).contains(0)]
    assert len(candidates) == 1
    return candidates[0]


def light_modes(native, rotation, laplacian):
    pairs = native.eigenpairs(laplacian)
    assert all(e < 9 or e > 9 for e, _ in pairs)
    light = [v for e, v in pairs if e < 9]
    assert len(light) == 3
    return native.basis(light), [character(rotation, column(v)) for v in light], [
        ticks(e) for e, _ in pairs[:4]
    ]


def normalized_resolvent(native, laplacian, source):
    system = identity(laplacian.nrows()) + laplacian
    response = system.solve(source)
    assert (system * response - source).contains(acb_mat(source.nrows(), 1))
    return column(native.normalize([response[i, 0] for i in range(response.nrows())]))


def yukawa(left, right, higgs):
    return left.transpose() * diagonal([higgs[i, 0] for i in range(higgs.nrows())]) * right


def gram(y):
    # The coefficients in the all-left-handed Weyl mass term are bilinear.
    return y.conjugate() * y.transpose()


def mass_spectrum(hermitian, identity3):
    spectrum = sorted(
        (real(x) for x in hermitian.eig(algorithm="rump")),
        key=lambda x: float(x.mid()),
    )
    assert 0 < spectrum[0] < spectrum[1] < spectrum[2]
    projectors = []
    for i, value in enumerate(spectrum):
        projector = identity3
        for j, other in enumerate(spectrum):
            if i != j:
                projector = projector * (hermitian - other * identity3) / (value - other)
        projectors.append(projector)
    return spectrum, projectors


def gaps(values):
    first, second, third = values
    return (second - first) * (third - first) * (third - second)


def mixing(masses, projectors, h_up, h_down):
    up, down = projectors
    moduli = [[real(trace(p * q)) for q in down] for p in up]
    assert all(sum(row).contains(1) for row in moduli)
    assert all(sum(col).contains(1) for col in zip(*moduli))
    quartet = trace(up[0] * down[0] * up[1] * down[1])
    determinant = (h_up * h_down - h_down * h_up).det()
    assert determinant.real.contains(0)
    invariant = determinant.imag / (2 * gaps(masses[0]) * gaps(masses[1]))
    assert invariant.overlaps(quartet.imag)
    return moduli, invariant


def gauge_audit(native, edges, delta, l3, basis, rows, left, rights, mark, outcomes, higgs):
    # Powers of a rational unit phase vary the site gauges while preserving exact unitarity.
    size = basis[1].nrows()
    unit = acb(arb(3)/5, arb(4)/5)
    phase = [unit**i for i in range(size)]
    changed = [
        (i, j, phase[i] * link * phase[j].conjugate(), soft)
        for i, j, link, soft in edges
    ]
    gauge = {q: diagonal([g**q for g in phase]) for q in (*CHARGES, 3)}
    for q, original in zip(CHARGES, (left, *rights)):
        transported, _ = star_rows(size, changed, q)
        assert (transported * gauge[q] * basis[q]).overlaps(gauge[q] * original)
        assert transported.overlaps(gauge[q] * rows[q] * native.adjoint(gauge[q]))
    transformed_ground = gauge[3] * higgs[0]
    transformed_l3 = native.laplacian(changed, 3, delta)
    assert transformed_l3.overlaps(gauge[3] * l3 * native.adjoint(gauge[3]))
    transformed_heat = normalized_resolvent(native, transformed_l3, gauge[3] * mark)
    assert transformed_heat.overlaps(gauge[3] * higgs[1])
    for (up, down), scalar in zip(outcomes, (transformed_ground, transformed_heat)):
        assert up.overlaps(yukawa(gauge[1]*left, gauge[-4]*rights[0], scalar))
        assert down.overlaps(yukawa(gauge[1]*left, gauge[2]*rights[1], scalar.conjugate()))


def run_zero(native, ordinal, height, dyadics, outer, signs):
    sites, edges = native.graph(height)
    n = len(sites)
    rotation, rotation_matrix = rotation_audit(native, sites, edges)
    delta = (arb(23)/25)*arb(2)**-20/(height**2+arb(1)/4+30+arb(2)/15)
    basis, characters, spectra, rows = {}, {}, {}, {}
    for q in CHARGES:
        laplacian = native.laplacian(edges, q, delta)
        basis[q], characters[q], spectra[q] = light_modes(native, rotation_matrix, laplacian)
        rows[q], counts = star_rows(n, edges, q)
    assert sorted(characters[1]) == [0, 1, 2]
    l3 = native.laplacian(edges, 3, delta)
    scalar_spectrum = native.eigenpairs(l3)
    ground_level, ground_vector = scalar_spectrum[0]
    next_level = scalar_spectrum[1][0]
    assert ground_level > 0 and next_level > ground_level
    ground = column(ground_vector)
    ground_charge = character(rotation_matrix, ground)
    selected = sites.index(min(sites))
    assert sites[selected] == (1, 5, 29) and rotation[selected] != selected
    mark = column([int(i == selected) for i in range(n)])
    heat = normalized_resolvent(native, l3, mark)
    assert real((native.adjoint(heat) * heat)[0, 0]).contains(1)
    left = rows[1] * basis[1]
    rights = [rows[q] * basis[q] for q in (-4, 2)]
    pole = sites.index(native.POLE)
    pole_probe = [
        (sum(abs(left[pole, i])**2 for i in range(3)) *
         sum(abs(right[pole, i])**2 for i in range(3))).sqrt()
        for right in rights
    ]
    expected_pole_top = (arb("0.96347564"), arb("0.96347565"))
    if ordinal == FIRST:
        assert expected_pole_top[0] < pole_probe[0] < expected_pole_top[1]

    results, computed = {}, []
    i3 = identity(3)
    for source, h in (("ground", ground), ("marked_resolvent", heat)):
        up = yukawa(left, rights[0], h)
        down = yukawa(left, rights[1], h.conjugate())
        computed.append((up, down))
        left_grams = (gram(up), gram(down))
        (m_up, p_up), (m_down, p_down) = [mass_spectrum(g, i3) for g in left_grams]
        moduli, j = mixing((m_up, m_down), (p_up, p_down), *left_grams)
        singular = [[m.sqrt() for m in masses] for masses in (m_up, m_down)]
        charm_top = singular[0][1] / singular[0][2]
        top_bottom = singular[0][2] / singular[1][2]
        assert charm_top > arb(7)/50 and top_bottom < arb(11)/10
        record = {
            "increasing_singular_value_ticks": [[ticks(y) for y in values]
                                                for values in singular],
            "charm_top_ratio_ticks": ticks(charm_top),
            "top_bottom_ratio_ticks": ticks(top_bottom),
            "rank": [3, 3],
        }
        if source == "ground":
            # Exact diagonal form follows from the pure scalar character and
            # multiplicity-free Q band. The interval check assigns mass order.
            for matrix in left_grams:
                assert all(matrix[i, k].contains(0) for i in range(3) for k in range(3) if i != k)
            eigen_order = [
                sorted(range(3), key=lambda i: float(g[i, i].real.mid())) for g in left_grams
            ]
            for g, order in zip(left_grams, eigen_order):
                assert g[order[0], order[0]].real < g[order[1], order[1]].real < g[order[2], order[2]].real
            exact_moduli = [[int(i == k) for k in eigen_order[1]] for i in eigen_order[0]]
            assert all(x.contains(m) for row, exact in zip(moduli, exact_moduli) for x, m in zip(row, exact))
            assert j.contains(0)
            record["mass_order_characters"] = [[characters[1][i] for i in order] for order in eigen_order]
            record["ckm_abs_squared_exact"] = exact_moduli
            record["j_exact"] = 0
        else:
            assert (j > 0 if ordinal == FIRST else j < 0)
            assert moduli[0][2] > arb(1)/10000 and moduli[1][2] < arb(1)/2000
            record["ckm_abs_squared_ticks"] = [[ticks(x) for x in row] for row in moduli]
            record["j_ticks"] = ticks(j)
        record["largest_up_vs_reference"] = None
        results[source] = record

    gauge_audit(native, edges, delta, l3, basis, rows, left, rights, mark, computed, (ground, heat))
    return {
        "ordinal": ordinal,
        "height_ticks_denominator_1e15": ticks(height, 10**15),
        "height_dyadics": dyadics,
        "outer_height_endpoints": outer,
        "outer_strip_counts": [ordinal-1, ordinal],
        "inner_hardy_signs": signs,
        "light_laplacian_levels_and_first_above_cutoff_ticks": spectra,
        "light_characters_in_energy_order": characters,
        "scalar_ground_character": ground_charge,
        "scalar_first_two_energy_ticks": [ticks(ground_level), ticks(next_level)],
        "closed_star_sizes": counts,
        "pole_unit_higgs_single_endpoint_singular_value_ticks": [ticks(x) for x in pole_probe],
        "cases": results,
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable the certificate assertions.")
    ctx.prec = 512
    assert sha256(Path(__file__).with_name(NATIVE).read_bytes()).hexdigest() == NATIVE_SHA
    construction = Path(__file__).with_name(f"{Path(__file__).stem}-construction.md")
    assert sha256(construction.read_bytes()).hexdigest() == CONSTRUCTION_SHA
    native = import_module(Path(NATIVE).stem)
    results = [run_zero(native, *data) for data in heights(native)]
    # Read the published comparison band after evaluating the construction.
    low, high = native.target_band()
    for result in results:
        for record in result["cases"].values():
            a, b = record["increasing_singular_value_ticks"][0][-1]
            if arb(b)/TICKS < low:
                record["largest_up_vs_reference"] = "below"
            else:
                assert arb(a)/TICKS > high
                record["largest_up_vs_reference"] = "above"
    print(json.dumps({
        "source_pin": "b0fed88eb8ad037fad7b0bd88707a13024de046b",
        "construction_sha256": CONSTRUCTION_SHA,
        "interval_tick_denominator": TICKS,
        "gauge_covariance_rational_phase_check": True,
        "edge_labels_cyclic_exact": True,
        "top_reference": ["0.862106278470", "0.862106278474"],
        "zeros": results,
    }, indent=2))


if __name__ == "__main__":
    main()
