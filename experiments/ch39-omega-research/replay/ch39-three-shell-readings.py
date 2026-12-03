"""Replay a three-reading local reconstruction certificate on the original shell."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
ctx.prec = 160
local = run_path(str(HERE / "ch39-shell-local-clock-resolution.py"))
native = local["native"]
ball = local["ball"]
source = HERE / "ch39-outer-actual-zero-exact-gauge.json"
sites = (0, 11)
angles = lambda chord: (1 - arb(chord) / 1734).acos()


def phase(turns):
    return acb(0, 2 * arb.pi() * turns).exp()


def weights(ratios, left, right):
    endpoints = []
    for t in (left, right):
        endpoint = {}
        for chord, ratio in ratios.items():
            v = ball(t) * ratio
            if t:
                w = v / v.sinh()
                f = v * v.cosh() / v.sinh() - 1
            else:
                w, f = arb(1), arb(0)
            endpoint[chord] = (w, f, v.cosh())
        endpoints.append(endpoint)
    return endpoints


def scale_bounds(ratios, returns2, returns3, left, right):
    # F(v) = v coth(v)-1 is increasing, and w(v) = v/sinh(v) decreases.
    start, end = weights(ratios, left, right)
    wlo = {d: end[d][0] for d in ratios}
    whi = {d: start[d][0] for d in ratios}
    # For q=t^2, -dM2/dq = sum_e w_e^2 F(t r_e)/t^2. This includes q=0.
    if left:
        flo = {d: start[d][1] / ball(right)**2 for d in ratios}
        fhi = {d: end[d][1] / ball(left)**2 for d in ratios}
    else:
        # Integrate v cosh(v)-sinh(v) = int_0^v s sinh(s) ds.
        flo = {d: r*r / (3*end[d][2]) for d, r in ratios.items()}
        fhi = {d: r*r * end[d][2] / 3 for d, r in ratios.items()}
    den = sum(count * wlo[d]**2 * flo[d] for d, count in returns2.items())
    assert den > 0
    # For the ratio of derivatives, the factors t^2 can cancel on positive cells.
    if left:
        flo = {d: start[d][1] for d in ratios}
        fhi = {d: end[d][1] for d in ratios}
    den_ratio = 2 * sum(count * wlo[d]**2 * flo[d] for d, count in returns2.items())
    # Include all directed triangles, including zero clock address.
    numerators = [
        sum(count * whi[a]*whi[b]*whi[c] * (fhi[a]+fhi[b]+fhi[c])
            for (a, b, c), count in returns3[i].items())
        for i in sites
    ]
    return den.lower(), [(n / den_ratio).upper() for n in numerators]


def main():
    reference_record = json.loads(source.read_bytes())["actual_zeros"]["2852211511"]["arithmetic"]
    dyadics = reference_record["height_dyadics"]
    lo, hi = (arb(mantissa) * arb(2)**exponent for mantissa, exponent in dyadics)
    height = lo.union(hi)
    u, d = local["reference"](source)
    box_radius = ball(Fraction(1, 100000))
    box_shift = arb(0, box_radius)
    phases = phase(u + box_shift), phase(u - d + 2*box_shift), phase(d + box_shift)
    arc_margin = arb("7.76e-12")
    assert d - arb("93.405e-9") > arc_margin
    assert arb("93.423e-9") - d > arc_margin

    shell = native["shell"]
    points, edges, _ = shell["build"]()
    assert len(points) == 19 and len(edges) == 270
    lengths = {(i, j): 2*(867-shell["dot"](points[i], points[j])) for i, j in edges}
    returns2 = Counter(chord for (i, _), chord in lengths.items() if i == 0)
    returns3 = {}
    for i in sites:
        returns3[i] = Counter(
            tuple(sorted((lengths[i, j], lengths[j, k], lengths[k, i])))
            for j, k in product(range(19), repeat=2)
            if (i, j) in edges and (j, k) in edges and (k, i) in edges
        )
    assert sum(returns2.values()) == 10
    assert [sum(returns3[i].values()) for i in sites] == [90, 166]
    charges = {(0, 0), (1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)}
    for i, j, k in product(sites, range(19), range(19)):
        if (i, j) in edges and (j, k) in edges and (k, i) in edges:
            address, _ = shell["transport"]((i, j, k, i), edges)
            assert address in charges
    ratios = {chord: (angles(chord) / angles(804)).sqrt() for chord in set(lengths.values())}

    # Cross-check the cubic reduction against direct multiplication at positive
    # scales and the zero-scale limit, with both clocks changed.
    sample_phase = phase(u), phase(u-d), phase(d)
    offset_u, offset_d = arb("7e-6"), arb("-8e-6")
    shifted_phase = phase(u+offset_u), phase(u-d+offset_u-offset_d), phase(d+offset_d)
    for t in (0, 5, 13, 20):
        amplitudes, _ = weights(ratios, Fraction(t), Fraction(t))
        moments = []
        for U, V, _ in (sample_phase, shifted_phase):
            W = acb_mat(19, 19)
            for (i, j), (a, b, (x, y)) in edges.items():
                phase_factor = acb(x, arb(3).sqrt()*y) / arb(x*x+3*y*y).sqrt()
                W[i, j] = amplitudes[lengths[i, j]][0] * phase_factor * U**a * V**b
            square = W*W
            cubic = square*W
            assert (square[0, 0].real - sum(
                count * amplitudes[chord][0]**2 for chord, count in returns2.items()
            )).contains(0)
            moments.append([cubic[i, i].real for i in sites])
        C = native["coefficients"](arb(t), arb(t))
        for i, row in enumerate(sites):
            reduced = 2*sum(z*(b-a) for z, a, b in zip(C[row], sample_phase, shifted_phase)).real
            assert (moments[1][i]-moments[0][i]-reduced).contains(0)

    # These exact decimal inequalities are checked below against Arb endpoints.
    # Order: L_u, L_d, lower -dM2/dq, upper |dM3_0/dM2|, upper |dM3_11/dM2|.
    published = [
        ("4e-3", "2e-3", "3e-2", "76"),
        ("6e-7", "2.4e-7", "4.4e-4", "8.8"),
        ("2.6e-11", "9e-12", "8.5e-6", "0.79"),
        ("6.7e-16", "1.8e-16", "1.48e-7", "0.087"),
    ]
    out = []
    for group, set_bounds in enumerate(published):
        minima = [None, None, None]
        maxima = [arb(0), arb(0)]
        for tick in range(group*5000, (group+1)*5000):
            left, right = ball(Fraction(tick, 1000)), ball(Fraction(tick+1, 1000))
            C = native["coefficients"](left, right)
            rows = local["derivatives"](C, *phases)
            ai, bi = rows[0]
            aj, bj = rows[11]
            determinant = ai*bj-aj*bi
            assert determinant < 0, (tick, determinant.str(12))
            det_lower = (-determinant).lower()
            min_bounds = (
                (det_lower / (abs(bi).upper()+abs(bj).upper())).lower(),
                (det_lower / (abs(ai).upper()+abs(aj).upper())).lower(),
            )
            for j, value in enumerate(min_bounds):
                minima[j] = value if minima[j] is None else min(minima[j], value)
        for tick in range(group*200, (group+1)*200):
            lower, upper = scale_bounds(ratios, returns2, returns3,
                                        Fraction(tick, 40), Fraction(tick+1, 40))
            minima[2] = lower if minima[2] is None else min(minima[2], lower)
            maxima = [max(old, new) for old, new in zip(maxima, upper, strict=True)]
        lower_u, lower_d, lower_scale, upper_ratio = [ball(Fraction(s)) for s in set_bounds]
        assert minima[0] > lower_u and minima[1] > lower_d and minima[2] > lower_scale
        assert all(value < upper_ratio for value in maxima)
        out.append(dict(
            scale_interval=[5*group, 5*(group+1)], determinant_sign="negative",
            lower_first_turn=set_bounds[0], lower_difference_turn=set_bounds[1],
            lower_negative_dM2_d_squared_scale=set_bounds[2], upper_cubic_scale_drift=set_bounds[3],
            computed_minima=[x.str(14) for x in minima],
            computed_maxima=[x.str(14) for x in maxima],
        ))
    return dict(
        zero_ordinal=2852211511, first_clock_turns=u.str(24), difference_clock_turns=d.str(24),
        height=height.str(38), height_dyadics=dyadics,
        full_strip_counts_from_source=reference_record["strip_counts"],
        hardy_signs_from_source=reference_record["inner_hardy_signs"],
        direct_matrix_crosscheck_scales=[0, 5, 13, 20],
        input_sha256=sha256(source.read_bytes()).hexdigest(),
        reference_box_radius_turns="1e-5", original_arc_band_turns=["93.405e-9","93.423e-9"],
        reference_arc_band_margin_turns="7.76e-12",
        cubic_sites=sites, scale_site=0, derivative_scale_step="1/1000", scale_ratio_step="1/40",
        return2_chord_counts=dict(sorted(returns2.items())),
        ordered_return3_counts={i: sum(paths.values()) for i, paths in returns3.items()},
        groups=out,
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
