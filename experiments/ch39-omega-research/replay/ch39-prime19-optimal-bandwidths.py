"""Sharp cubic rejection for the two Wilson rows, with a finite-zero certificate."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MODEL_PIN = "de7d814774dcc5446174585051bece69f4ea6b4a"
TAIL = "ch39-two-wilson-finite-zero-cutoff.py"
REFERENCE = "ch39-two-wilson-five-band-finite.json"
MODEL_INPUTS = {
    TAIL: "8776c873ab7cd4daa099024d3b1893a555d0b9dccc6c4f0d429ab1ff2f44bdfa",
    REFERENCE: "330b5effba10a37bd6c96af82f65384de5b1f1de97630cb23026ca15c2f30be2",
}
OFFSETS = (Q(-1), Q(-2, 3), Q(0), Q(2, 3), Q(1))
WEIGHTS = (4, -9, 10, -9, 4)
CENTER = Q(134, 2**20)
RADIUS = Q(64, 2**20)
SCALE = 10**30


def fit_error(x):
    best_fit = (x**3 + x**2)/2 - Q(1, 27)
    return max(x, 0)**3 - best_fit


def contrast(values, weights):
    return sum(value * weight for value, weight in zip(values, weights, strict=True))


def minimax_certificate():
    norm = sum(map(abs, WEIGHTS))
    for degree in range(4):
        assert contrast([x**degree for x in OFFSETS], WEIGHTS) == 0
    assert all(fit_error(x) == Q(1 if w > 0 else -1, 27) for x, w in zip(OFFSETS, WEIGHTS))
    distance = contrast([max(x, 0)**3 for x in OFFSETS], WEIGHTS) / norm
    regular = tuple(Q(i, 2) for i in range(-2, 3))
    regular_distance = contrast([max(x, 0)**3 for x in regular], (1, -4, 6, -4, 1)) / 16
    assert distance == Q(1, 27) and regular_distance == Q(1, 32)
    return {"offsets": list(map(str, OFFSETS)), "weights": list(WEIGHTS),
            "centered_unit_distance": str(distance), "centered_two_tube_radius": str(distance/2),
            "equally_spaced_unit_distance": str(regular_distance),
            "distance_ratio": str(distance / regular_distance)}


def entry_budget(source, k):
    zeros, arch = source["tail_integrals"](k)
    far_zeros, _ = source["tail_integrals"](40)
    return {m: [source["ROOT_BOUNDS"][m] * (u*(384*zeros+64*arch)
                                            +384*source["STRIP_BOUND"]*far_zeros)
                for u in source["LOOP_BOUNDS"]] for m in (16, 17)}


def box(pair):
    return [floor(SCALE*pair[0]), ceil(SCALE*pair[1])]


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256((HERE/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest changed for {name}")
    source = run_path(str(HERE/TAIL))
    reference = json.loads((HERE/REFERENCE).read_text())
    contact_lo, contact_hi = [Q(n, SCALE) for n in reference["positive_B1_1e30"]]
    alpha_lo, alpha_hi = [Q(n, SCALE) for n in reference["positive_branch_coefficient_1e30"]]
    nodes = [CENTER + RADIUS*x for x in OFFSETS]
    assert 0 < nodes[0] < nodes[1] < contact_lo < contact_hi < nodes[2]
    assert nodes[-1] == Q(reference["bandwidths"][-1]) < 2*contact_lo
    c, v = source["loop_vectors"]()
    assert min(*c, *v) > 0
    sample_bounds = [(alpha_lo*max(n-contact_hi, 0)**3, alpha_hi*max(n-contact_lo, 0)**3)
                     for n in nodes]
    norm = sum(map(abs, WEIGHTS))
    low = sum(w*(l if w > 0 else u) for (l, u), w in zip(sample_bounds, WEIGHTS)) / norm
    high = sum(w*(u if w > 0 else l) for (l, u), w in zip(sample_bounds, WEIGHTS)) / norm
    cutoffs = {}
    for k in range(20, 25):
        weighted_entries = entry_budget(source, k)
        total = Q(0)
        for n, w in zip(nodes, WEIGHTS):
            multiplier = 6*(max(n-contact_lo, 0)/n)**3
            columns = {16: [Q(7, 10)*x for x in c],
                       17: [3*x+multiplier*y for x, y in zip(c, v)]}
            entry_errors = {m: [err/n**3 for err in row] for m, row in weighted_entries.items()}
            total += abs(w)*n**3*source["determinant_error"](columns, entry_errors)
        total /= norm
        cutoffs[str(2**k)] = {
            "contrast_error_upper_1e30": ceil(SCALE*total),
            "normalized_finite_contrast_1e30": box((low-total, high+total)),
            "two_tube_radius_lower_1e30": floor(SCALE*max(0, low-total)/2)}
    opt_lower = cutoffs[str(2**23)]["normalized_finite_contrast_1e30"][0]
    old_box = reference["dyadic_exponents"]["23"]["finite_contrast_enclosure_1e30"]
    regular_upper = Q(max(map(abs, old_box)), 16)
    gain = Q(opt_lower) / regular_upper
    assert gain > Q(107, 100)
    return {"model_pin": MODEL_PIN, "exact_design": minimax_certificate(),
            "rational_half_bandwidths": list(map(str, nodes)),
            "normalized_reference_contrast_1e30": box((low, high)), "joint_cutoffs": cutoffs,
            "finite_comparison_at_height_2_23": {
                "regular_distance_upper_1e30": ceil(regular_upper),
                "new_distance_lower_1e30": opt_lower,
                "distance_ratio_lower_1e6": floor(10**6 * gain)}}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable certificate checks.")
    print(json.dumps(main(), indent=2))
