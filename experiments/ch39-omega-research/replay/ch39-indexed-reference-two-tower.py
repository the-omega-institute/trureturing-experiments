"""Certify a moving reference in the nineteen-site gauge and matter model."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, arb, ctx

PREFIX = 256
# First twelve even fixed-reference hits above target #512 in the pinned public catalog.
CATALOG_GRID = (355, 377, 473, 496, 569, 596, 671, 695, 1121, 1229, 1285, 1684)
BITS = 48
CLOCK_EDGES = (724, 804)
HIT = arb(".49196")
SOURCE = Path(__file__).resolve().parent
RADIUS = "0.0000001"
W_MIN, W_MAX = "-.45", "-.40"


def emit(kind, row):
    print(kind, json.dumps(row, ensure_ascii=False, sort_keys=True, separators=(",", ":")),
          flush=True)


def enclosure(value, digits=12):
    scale = 10**digits
    return [int((scale * value.lower().fmpq()).floor()),
            int((scale * value.upper().fmpq()).ceil())]


def hardy_z(height):
    theta = acb(arb(1)/4, height/2).lgamma().imag - height/2 * arb.pi().log()
    value = acb(0, theta).exp() * acb(arb(1)/2, height).zeta()
    assert value.imag.contains(0)
    return value.real


def verify_height(index, candidate):
    scale = 2**BITS
    left = int((candidate.mid() * scale).floor().unique_fmpz())
    a, b = arb(left) / scale, arb(left + 1) / scale
    assert a < candidate < b
    assert [int(t.zeta_nzeros().unique_fmpz()) for t in (a, b)] == [index - 1, index]
    za, zb = (hardy_z(t) for t in (a, b))
    assert za * zb < 0
    return candidate, left


def clock_angles(model, height):
    tau = 2 * arb.pi()
    angles = []
    for edge in CLOCK_EDGES:
        raw = (model["theta"](edge) - model["theta"](244)) * height
        turns = int((raw / tau + arb(1) / 2).mid().floor().unique_fmpz())
        angles.append(raw - turns * tau)
    return tuple(angles)


def phases(angles):
    return dict(zip(CLOCK_EDGES, (acb(0, x).exp() for x in angles), strict=True))


def tables(reference, target):
    rows = [r + 12 * t for r, t in zip(reference, target, strict=True)]
    assert len(rows) == 5 and all(len(row) == 117 for row in rows)
    return rows


def load_model(sources):
    square = run_path(str(sources / "ch39-actual-clock-square-roots.py"))
    decade = square["decade"]
    ctx.prec = 256
    model = decade["charged"]["equal"]["shell"]()[0]
    ctx.prec = 192
    sites = [(i, j, k) for i, j, k in product(range(30), repeat=3)
             if i*i + j*j + k*k == 867]
    assert len(sites) == 19 and set(model["sites"]) == set(sites)
    assert set(CLOCK_EDGES) <= {d for _, _, d, _ in model["edges"]}
    assert decade["charged"]["charges"] == (1, -4, 6, 2, -3)
    return square, decade, model


def root_operators(decade, spectra, w, ell):
    equal, charged = decade["equal"], decade["charged"]
    mass = spectra[0], charged["high"]
    (a, c), (b, d) = equal["transverse"]["sensitivity"](
        mass, w, ell, 1024, species_light=spectra, split_down=True)
    det = a.mid()*d.mid() - b.mid()*c.mid()
    assert not det.contains(0)
    inverse = ((d.mid()/det, -b.mid()/det), (-c.mid()/det, a.mid()/det))
    defect = [(1-u*a-v*c, -u*b-v*d) if i == 0 else (-u*a-v*c, 1-u*b-v*d)
              for i, (u, v) in enumerate(inverse)]
    return inverse, defect


def residual(decade, spectra, w, ell):
    point = decade["equal"]["taylor"]["end"](
        (spectra[0], decade["charged"]["high"]), w, ell,
        species_light=spectra, split_down=True)
    return point[0] - point[1], point[2] - point[1]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def contract(decade, spectra, center, radii):
    box = tuple(x + arb(0, r.upper()) for x, r in zip(center, radii, strict=True))
    assert arb(W_MIN) < box[0] < arb(W_MAX)
    assert arb("1e12").log() < box[1] < arb("1e13").log()
    inverse, defect = root_operators(decade, spectra, *box)
    values = residual(decade, spectra, *center)
    image = []
    for point, radius, row, derivative in zip(center, radii, inverse, defect, strict=True):
        center_shift = dot(row, values)
        error = dot(tuple(map(abs, derivative)), radii)
        assert abs(center_shift) + error < radius
        image.append(point - center_shift + arb(0, error.upper()))
    return box, tuple(image)


def point_gauge(decade, spectra):
    roots = []

    def certify(levels, w, ell):
        box, root = contract(decade, levels, (w.mid(), ell.mid()),
                             (arb("2e-6"), arb("1e-4")))
        assert box[0].contains(w) and box[1].contains(ell)
        roots.append(root)
        return box

    no, yes = decade["classify"](spectra, None, certify_small=certify)
    assert no + yes > 0 and len(roots) == int(bool(yes))
    return root_record(roots, no, yes)


def root_record(roots, no, yes):
    return {"roots": [{"w_e12": enclosure(w), "L_e12": enclosure(ell),
                       "energy_GeV": enclosure(1000 * ell.exp(), 0)}
                      for w, ell in roots], "excluded_boxes": no, "root_boxes": yes}


def sample(sources, square, decade, model, indices, *, catalog=False):
    if catalog:
        heights = {n: verify_height(n, acb.zeta_zero(n).imag)
                   for n in sorted({35, *indices, *(2*n for n in indices)})}
    else:
        heights = {n: verify_height(n, z.imag)
                   for n, z in enumerate(acb.zeta_zeros(1, 2*PREFIX), 1)}
    for n, (_, left) in heights.items():
        emit("HEIGHT", {"index": n, "dyadic_left": left, "denominator_bits": BITS})

    @cache
    def spectrum(n):
        height = heights[n][0]
        angles = clock_angles(model, height)
        try:
            return decade["charged"]["phase_spectra"](model, phases(angles))
        except AssertionError:
            return tower_box(square, model, angles, arb(0))

    actual, baseline = {}, {}
    matter = None
    first_gauge = first_joint = first_separated_roots = None
    for n in indices:
        target = spectrum(2*n)
        actual[n] = point_gauge(decade, tables(spectrum(n), target))
        baseline[n] = point_gauge(decade, tables(spectrum(35), target))
        g, g35 = bool(actual[n]["roots"]), bool(baseline[n]["roots"])
        j = False
        score = None
        if g or g35:
            if matter is None:
                matter = run_path(str(sources / "ch39-full-catalog-gauge-yukawa-replay.py"))
            ctx.prec = 256
            # The archived point checker expects an 80-bit midpoint cell. Use the
            # already-verified height ball in its angle input rather than that cell.
            score = point_matter(matter, clock_angles(model, heights[2*n][0]))
            j = score["positive"]
            ctx.prec = 192
        if g != g35 and first_gauge is None:
            first_gauge = n
        if (g and j) != (g35 and j) and first_joint is None:
            first_joint = n
        if g and g35 and first_separated_roots is None:
            a, b = (row["roots"][0]["energy_GeV"] for row in (actual[n], baseline[n]))
            if a[1] < b[0] or b[1] < a[0]:
                first_separated_roots = n
        emit("PAIR", {"n": n, "target": 2*n, "indexed": actual[n], "reference35": baseline[n],
                      "target_matter": score, "indexed_joint": g and j,
                      "reference35_joint": g35 and j})
    emit("CATALOG_GRID" if catalog else "PREFIX", {"count": len(indices), "distinct_heights": len(heights),
                    "first_gauge_disagreement": first_gauge, "first_joint_disagreement": first_joint,
                    "first_disjoint_root_energies": first_separated_roots,
                    "indexed_gauge_hits": [n for n, row in actual.items() if row["roots"]],
                    "reference35_gauge_hits": [n for n, row in baseline.items() if row["roots"]]})


def point_matter(matter, angles):
    cells, centered, _, trig, modes, indices, sine, cosine = matter["model"]()
    grid, src = cells["fiber"]["grid"], cells["src"]
    hi, hgap, condensate, direction, _ = matter["higgs"](
        grid, angles, trig, modes, indices, sine, cosine, True)
    native = src["ground"]["regge"]["native"]
    with patch.dict(native, dict(zip(("a", "b"), angles, strict=True))):
        terms = src["noncommuting_terms"](arb(1))
    fi, (block, levels, minimum), fgap, _, _ = matter["fermion"](cells, terms, modes, indices)
    matter["arb_check_fermion"](cells, terms, modes, fi, minimum)
    if hi != fi or condensate < 0:
        strength = arb(0)
    elif modes[hi] == (0, 0, 0, 0):
        assert condensate > 0
        strength = (condensate/2).intersection(centered(angles))
    else:
        assert condensate > 0
        eye = src["eye"](2)
        plus, _ = matter["local_projection"](src, block, levels, (eye-direction)/2)
        minus_block, minus_levels, _ = matter["exact_levels"](
            cells, terms, matter["opposite"](modes[hi]))
        minus, _ = matter["local_projection"](src, minus_block, minus_levels, (eye+direction)/2)
        strength = condensate * plus.intersection(minus)
    assert strength > HIT or strength < HIT
    return {"positive": strength > HIT, "J_e12": enclosure(strength),
            "higgs_representative": modes[hi], "fermion_representative": modes[fi],
            "higgs_gap_e12": enclosure(hgap), "fermion_squared_gap_e12": enclosure(fgap)}


def numerical_levels(model, rotors, charge):
    i, j = np.array([(i, j) for i, j, _, _ in model["edges"]]).T
    lengths = np.array([float(model["rho"] * model["theta"](d)) for _, _, d, _ in model["edges"]])
    links = np.array([complex((z * rotors.get(d, 1))**charge)
                      for _, _, d, z in model["edges"]])
    potential = np.array(list(map(float, model["V"])))
    size = len(potential)

    def count(energy):
        x = np.sqrt(energy * lengths)
        on, off = x / np.tan(x), x / np.sin(x)
        diagonal = potential - energy + np.bincount(i, on, minlength=size)
        diagonal += np.bincount(j, on, minlength=size)
        matrix = np.diag(diagonal).astype(complex)
        matrix[i, j] = -links * off
        matrix[j, i] = matrix[i, j].conj()
        return np.count_nonzero(np.linalg.eigvalsh(matrix) < 0)

    for rank in range(9):
        lo, hi = 0., 16.
        for _ in range(33):
            mid = (lo + hi) / 2
            if count(mid) <= rank:
                lo = mid
            else:
                hi = mid
        yield arb((lo + hi) / 2)


def tower_box(square, model, angles, radius):
    center = phases(angles)
    corners = [phases((angles[0] + u * radius, angles[1] + v * radius))
               for u, v in product((-1, 1), repeat=2)] if radius else [center]
    degrees = [0] * 19
    for i, j, edge, _ in model["edges"]:
        if edge in CLOCK_EDGES:
            degrees[i] += 1
            degrees[j] += 1

    def has_subspace(charge, energy, rank, sign):
        return square["sign_subspace"](
            model, center, corners, charge, radius, degrees, energy, rank, sign)

    rows = []
    for charge in square["charged"]["charges"]:
        levels = []
        for j, guess in enumerate(numerical_levels(model, center, charge)):
            bounds = []
            for direction, rank in ((-1, 19-j), (1, j+1)):
                pad = arb("1e-8")
                for _ in range(16):
                    end = guess + direction * pad
                    if end > 0 and has_subspace(charge, end, rank, -direction):
                        bounds.append(end)
                        break
                    pad *= 2
                else:
                    raise AssertionError(("light spectral band", charge, j, direction))
            levels.append(bounds[0].union(bounds[1]))
        assert has_subspace(charge, arb(20000), 9, -1)
        assert has_subspace(charge, arb(20000), 10, 1)
        rows.append([energy.log()/2 - arb(32).log() for energy in levels])
    return rows


def boxes(sources, square, decade, model):
    radius = arb(RADIUS)
    height35, code35 = verify_height(35, acb.zeta_zero(35).imag)
    reference = clock_angles(model, height35)
    center_height = arb("58851.192309") - arb(1)/512
    target = clock_angles(model, center_height)
    target_box = tower_box(square, model, target, radius)
    positive = tables(tower_box(square, model, reference, radius), target_box)
    box, root = contract(decade, positive, (arb("-.44954"), arb("28.82461")),
                         (arb(".0002"), arb(".004")))
    no, yes = decade["classify"](positive, box)
    assert yes > 0
    emit("POSITIVE_BOX", {"reference_index": 35, "reference_height_code": code35,
                          "reference_e12": [enclosure(x) for x in reference],
                          "target_e12": [enclosure(x) for x in target],
                          "target_center_height": "58851.192309-1/512",
                          "radian_halfwidth": RADIUS, **root_record([root], no, yes)})

    index = 4
    height, code = verify_height(index, acb.zeta_zero(index).imag)
    other = clock_angles(model, height)
    spectra = tables(tower_box(square, model, other, radius), target_box)
    no, yes = decade["classify"](spectra, None)
    assert no > 0 and yes == 0
    emit("NEGATIVE_BOX", {"reference_index": index, "reference_height_code": code,
                          "reference_e12": [enclosure(x) for x in other],
                          "target_e12": [enclosure(x) for x in target],
                          "radian_halfwidth": RADIUS, **root_record([], no, yes)})

    box_matter(sources, target, radius)
    volume = (radius/arb.pi())**4
    assert volume > arb("1.02e-30")
    emit("HAAR", {"strict_lower_each": "1.02e-30"})


def box_matter(sources, center, radius):
    ctx.prec = 256
    cells = run_path(str(sources / "ch39-eight-gauge-hit-yukawa-cells.py"))
    grid, src = cells["fiber"]["grid"], cells["src"]
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    modes = [(k, (*k, -sum(k) % 13)) for k in product(range(13), repeat=4)
             if k <= tuple(-i % 13 for i in k)]
    assert len(modes) == (13**4+1)//2
    angles = [v+arb(0, radius.upper()) for v in center]
    label, winner, gap, margin, _ = grid["certify"](
        Fraction(1), Fraction(1), *angles, trig, modes)
    assert label != "zero" and gap > 0 and margin > 0
    motion = 16*radius
    fields = list(grid["words"](arb(1), *center))
    native = src["ground"]["regge"]["native"]
    with patch.dict(native, dict(zip(("a", "b"), center, strict=True))):
        terms = src["noncommuting_terms"](arb(1))
    pair = sorted({winner, tuple(-i % 13 for i in winner)})
    bounds = [cells["local_strength"](k, fields, margin, motion, terms, trig) for k in pair]
    strength = min(j.lower() for j, _ in bounds)
    assert strength > HIT
    cutoff = max(level.upper() for _, level in bounds)
    wilson_floor = arb(20)
    separation = arb("0.000001")
    for k, _ in modes:
        blocks, error, kernel_gap = cells["residual_blocks"](cells["kernel_at"](k, terms), src)
        assert kernel_gap > motion
        wilson_floor = min(wilson_floor, kernel_gap)
        if k != winner:
            threshold = ((cutoff + separation + motion/(kernel_gap-motion))**2 + error).sqrt()
            assert all(src["positive"](block, threshold) for block in blocks), k
    emit("MATTER_BOX", {"representatives": len(modes), "J_floor_e12": enclosure(strength)[0],
                        "winning_momenta": pair, "higgs_gap_lower_e12": enclosure(gap)[0],
                        "wilson_box_gap_lower_e12": enclosure(wilson_floor-motion)[0],
                        "fermion_competitor_singular_gap_lower": "1e-6"})


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=SOURCE)
    parser.add_argument("--part", choices=("all", "prefix", "boxes", "catalog-grid"), default="all")
    args = parser.parse_args()
    if not __debug__:
        parser.error("interval certificates require assertions")
    square, decade, model = load_model(args.sources.resolve())
    if args.part in ("all", "boxes"):
        boxes(args.sources.resolve(), square, decade, model)
    if args.part in ("all", "prefix"):
        ctx.prec = 192
        sample(args.sources.resolve(), square, decade, model, range(1, PREFIX + 1))
    if args.part == "catalog-grid":
        sample(args.sources.resolve(), square, decade, model, CATALOG_GRID, catalog=True)


if __name__ == "__main__":
    main()
