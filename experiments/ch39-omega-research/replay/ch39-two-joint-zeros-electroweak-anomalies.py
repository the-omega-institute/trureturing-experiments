"""Recompute the two Wilson triples and check the Cartan anomaly equations."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import comb
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

REPLAY = Path("experiments/ch39-omega-research/replay")
COMMIT = "f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b"
SOURCES = {
    "free-reference-candidate-magnetic-index": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
    "fifth-root-index-torus": "78c5376530238712db750bb159a6d01de3422c4ad34ac2d91778df73b185f5e5",
    "free-reference-real-zero-candidates": "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
    "closed-five-link-three-clock38": "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "rh-driven-local-index-certificate": "524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80",
    "closed-five-link-three-patches": "f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12",
    "full-index-three-local-patches": "aade421b02533957a698a45f151e6cdd815b9cd246293e5040d53b088e84eedf",
    "rh-driven-local-index-search": "d510f1a2fceb51e51ae926b448ef0a875a53ed4fae023e24e512c2ec60e71f02",
    "weyl-full-clock-endpoint": "81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956",
    "weyl-two-zero-clocks": "e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa",
}

# Exact height cuts (denominator, numerators), with no magnetic data as inputs.
HEIGHT_CUTS = {
    99596: (2**24, (1252427438599, 1252427438600)),
    4194321: (2**41, (4918464076523573853, 4918464076523573855)),
}
FREE_SCHUR_HALF = 518
FULL_HALF = 2 * 13**4
GAP_SCALE = 10**12
ANOMALIES = ("SU3^3", "SU3^2 X", "grav^2 X", "X^3")

# (species, color, q, w), with color +1 for 3, -1 for bar 3, 0 for singlet.
WEIGHTS = (
    ("Q+", 1, 1, 1), ("Q-", 1, 1, -1),
    ("L+", 0, -3, 1), ("L-", 0, -3, -1),
    ("u^c", -1, -4, 0), ("d^c", -1, 2, 0), ("e^c", 0, 6, 0),
)


def signed_power(q, w):
    assert (q + w) % 2 == 0
    return (q + w) // 2


def spectrum(triple):
    return [(name, color, q, w, (0, *triple)[abs(signed_power(q, w))])
            for name, color, q, w in WEIGHTS]


def anomaly_sums(rows, a, b):
    su3 = mixed = linear = cubic = 0
    for _, color, q, w, multiplicity in rows:
        charge = a*q + b*w
        dimension = 3 if color else 1
        su3 += color * multiplicity
        mixed += abs(color) * charge * multiplicity
        linear += dimension * charge * multiplicity
        cubic += dimension * charge**3 * multiplicity
    return su3, mixed, linear, cubic


def solution(triple, a, b):
    first, second, third = triple
    if second:
        return False
    if first:
        return b == -3*a and (a == 0 or third == first)
    return a == 0 or third == 0


def check_algebra():
    # Each list uses the decreasing powers of a in its homogeneous polynomial.
    coefficients = []
    for triple in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        rows = spectrum(triple)
        cubic = [
            comb(3, j) * sum((3 if color else 1)*m*q**(3-j)*w**j
                             for _, color, q, w, m in rows)
            for j in range(4)
        ]
        color, mixed_a, linear_a, _ = anomaly_sums(rows, 1, 0)
        _, mixed_b, linear_b, _ = anomaly_sums(rows, 0, 1)
        coefficients.append([[color], [mixed_a, mixed_b], [linear_a, linear_b], cubic])
    assert coefficients == [
        [[0], [3, 1], [6, 4], [0, 36, 0, 4]],
        [[-1], [-4, 0], [-15, -1], [-219, -27, -9, -1]],
        [[0], [0, 0], [6, 0], [216, 0, 0, 0]],
    ]

    cases = 0
    for triple in product(range(-3, 4), repeat=3):
        rows = spectrum(triple)
        for a, b in product(range(-4, 5), repeat=2):
            assert (not any(anomaly_sums(rows, a, b))) == solution(triple, a, b)
            acts = any(m and a*q + b*w for _, _, q, w, m in rows)
            first, second, third = triple
            assert acts == bool((a or b) and (first or second) or a and third)
            cases += 1
    return {"integer_cases": cases, "anomaly_order": ANOMALIES,
            "coefficients_by_A_B_C": coefficients}


def copy_pinned_sources(repo, directory):
    for name, expected in SOURCES.items():
        filename = f"ch39-{name}.py"
        content = check_output(["git", "-C", str(repo), "show", f"{COMMIT}:{REPLAY / filename}"])
        if sha256(content).hexdigest() != expected:
            raise ValueError(f"Published SHA-256 mismatch for {filename}")
        (directory / filename).write_bytes(content)
    return directory / "ch39-free-reference-candidate-magnetic-index.py"


def certify_height(number, denominator, numerators, acb, arb):
    left, right = (arb(tick) / denominator for tick in numerators)
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (left, right)]
    assert counts == [number - 1, number]
    signs = []
    for height in (left, right):
        theta = acb(arb(1)/4, height/2).lgamma().imag - height*arb.pi().log()/2
        hardy = acb(arb(1)/2, height).zeta() * acb(0, theta).exp()
        assert hardy.imag.contains(0)
        assert hardy.real > 0 or hardy.real < 0
        signs.append(1 if hardy.real > 0 else -1)
    assert signs[0] == -signs[1]
    return left.union(right), {
        "denominator": denominator, "numerators": numerators,
        "critical_strip_counts": counts, "hardy_Z_signs": signs,
    }


def wilson_triples(scanner, acb, arb, ctx):
    ctx.threads = 1
    with ctx.workprec(192):
        angles_244_724_804 = [(1 - arb(d)/1734).acos() for d in (244, 724, 804)]
        reference, *clocks = angles_244_724_804
        slopes = [clock - reference for clock in clocks]
        certificates = {
            n: certify_height(n, denominator, numerators, acb, arb)
            for n, (denominator, numerators) in HEIGHT_CUTS.items()
        }
        target_angles = {
            n: tuple(slope*height for slope in slopes)
            for n, (height, _) in certificates.items()
        }

    with ctx.workprec(128):
        data = scanner["prepare"]()
        for number, angles in target_angles.items():
            lines = []
            for k in (1, 2, 3):
                cert = scanner["certify"](data, tuple(k*angle for angle in angles))
                if cert["status"] != "invertible":
                    raise ValueError(f"Uncertified Wilson line at zero {number}, power {k}")
                index = cert["negative"] - FREE_SCHUR_HALF
                assert index == cert["I"] == FREE_SCHUR_HALF - cert["positive"]
                assert cert["schur_ticks"] > 0 and cert["wilson_ticks"] > 0
                lines.append({
                    "k": k, "index": index,
                    "schur_negative_positive": [cert["negative"], cert["positive"]],
                    "wilson_zero_negative_positive": [0, FULL_HALF+index, FULL_HALF-index],
                    "schur_gap_lower_e12": cert["schur_ticks"],
                    "wilson_gap_lower_e12": cert["wilson_ticks"],
                })
            yield number, certificates[number][1], lines


def actual_spectrum(triple):
    rows = spectrum(triple)
    first, second, third = triple
    assert first > 0 and second == 0 and third > 0
    color = {1: "3", -1: "bar3", 0: "1"}
    charges = {
        name: {
            "color": color[c], "q": q, "w": w, "k": signed_power(q, w),
            "multiplicity": m, "X_at_1_minus3": q - 3*w,
            "Q_em": str(Fraction(q-3*w, 6)),
        }
        for name, c, q, w, m in rows
    }
    counts = Counter({(c, q-3*w): m for _, c, q, w, m in rows if m})
    color_pairs = min(counts[1, -2], counts[-1, 2])
    charged_singlet_pairs = min(counts[0, -6], counts[0, 6])
    assert color_pairs == first and charged_singlet_pairs == min(first, third)
    assert counts.total() - 2*(color_pairs + charged_singlet_pairs) == abs(first-third)

    full = (3*first, first+second, 3*second, 3*first, third)
    iq, il, iu, idown, ie = full
    delta = ie - iu + idown
    hypercharge_sum = iq - 3*il - 4*iu + 2*idown + 6*ie
    candidate = anomaly_sums(rows, 1, -3)
    assert candidate == (0, 0, 6*(third-first), 216*(third-first))
    assert hypercharge_sum == anomaly_sums(rows, 1, 0)[2]
    return {
        "weights": charges, "anomalies_at_1_minus3": candidate,
        "nonzero_anomaly_free_Cartan_exists": solution(triple, 1, -3),
        "pairs_at_1_minus3": {"Q+_d^c": color_pairs, "L+_e^c": charged_singlet_pairs},
        "unpaired_at_1_minus3": {"L+": first-charged_singlet_pairs,
                                 "e^c": third-charged_singlet_pairs},
        "continuum": {"complete_indices": full, "D": hypercharge_sum, "Delta": delta,
                      "closed_spin_G": hypercharge_sum == 0 and delta % 2 == 0,
                      "T4_spin_G": hypercharge_sum == 0 and delta == 0},
    }


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[2],
                        help="public experiment Git checkout with the pinned object")
    parser.add_argument("--scratch", type=Path, required=True, help="existing project cache")
    args = parser.parse_args()
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                     "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[variable] = "1"
    sys.dont_write_bytecode = True
    from flint import acb, arb, ctx

    emit({"kind": "algebra", **check_algebra()})
    emit({"kind": "model", "public_commit": COMMIT, "source_sha256": SOURCES,
          "lattice_period": 13, "wilson_mass": "139/40", "gap_scale": GAP_SCALE,
          "free_schur_negative_positive": [FREE_SCHUR_HALF]*2, "F0": 0})
    with TemporaryDirectory(prefix="ch39-two-joint-", dir=args.scratch) as temporary:
        directory = Path(temporary).resolve()
        scanner_path = copy_pinned_sources(args.repo, directory)
        sys.path.insert(0, str(directory))
        scanner = run_path(str(scanner_path))
        observed = {}
        for number, height, lines in wilson_triples(scanner, acb, arb, ctx):
            triple = tuple(line["index"] for line in lines)
            observed[number] = triple
            emit({"kind": "actual_zero", "zero": number, "height": height,
                  "wilson_lines": lines, "triple": triple, **actual_spectrum(triple)})
    assert observed == {99596: (3, 0, 2), 4194321: (3, 0, 3)}
    emit({"kind": "comparison", "common_nonzero_Cartan_exists":
          all(solution(triple, 1, -3) for triple in observed.values())})


if __name__ == "__main__":
    main()
