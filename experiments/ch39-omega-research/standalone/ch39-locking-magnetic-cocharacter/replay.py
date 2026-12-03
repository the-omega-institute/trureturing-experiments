#!/usr/bin/env python3
"""Check the polynomial matter transport against the pinned signed shell."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
from types import ModuleType

from flint import acb, acb_mat, arb, ctx


PIN = "ad295515918240fc9a79257c8d428bd4bb870049"
BASE = "experiments/ch39-omega-research/standalone"
PIN_PATH = f"{BASE}/ch39-first-zero-common-cubic/replay.py"
PIN_SHA = "696ac397e03aa8af23caf54790a00b405a4e0a9d4bd4db6ff8c2173ecb2327dd"
PAIRS = tuple(combinations(range(5), 2))
SOURCE_WEIGHTS = (-2, -2, -2, 3, 3)
WEDGE_WEIGHTS = tuple(SOURCE_WEIGHTS[i] + SOURCE_WEIGHTS[j] for i, j in PAIRS)
DUAL_WEIGHTS = tuple(-q for q in SOURCE_WEIGHTS)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def diagonal(values):
    values = tuple(values)
    matrix = acb_mat(len(values), len(values))
    for i, v in enumerate(values):
        matrix[i, i] = v
    return matrix


def identity(n):
    return diagonal([1] * n)


def adjoint(matrix):
    return matrix.conjugate().transpose()


def wedge(matrix):
    return acb_mat([
        [matrix[i, k] * matrix[j, l] - matrix[i, l] * matrix[j, k] for k, l in PAIRS]
        for i, j in PAIRS
    ])


def wedge_index(i, j):
    return PAIRS.index((min(i, j), max(i, j)))


def contraction(x):
    gram = adjoint(x) * x
    t = acb_mat(5, 5)
    for i in range(5):
        for j in range(5):
            t[i, j] = sum((1 if (i-k)*(j-k) > 0 else -1) *
                          gram[wedge_index(i, k), wedge_index(j, k)]
                          for k in range(5) if k != i and k != j)
    return t, gram.trace()


def matter_blocks(x, y, u):
    # The identities are homogeneous under rescaling both scalars by the fixed v.
    # The replay works in units v=1.
    t, norm_x_squared = contraction(x)
    p, h = t / 2, norm_x_squared / 3
    l = identity(5) + p * (u**-2 - 1) + (identity(5) * h - p) * (u**3 - 1)
    exterior = wedge(l)
    increment = exterior - identity(10)
    target = identity(10) + x * increment * adjoint(x) + y * increment * adjoint(y)
    return l.conjugate(), exterior, target, target.conjugate()


def expect_equal(left, right, label):
    residual = left - right
    require(all(value.contains(0) and abs(value) < arb("1e-50")
                for value in residual.entries()), label)


def frame(n, i, j, phase):
    matrix = identity(n)
    matrix[i, i] = matrix[j, j] = arb(3) / 5
    matrix[i, j] = phase * (arb(4) / 5)
    matrix[j, i] = -phase.conjugate() * (arb(4) / 5)
    return matrix


def check_frames(x, y, u):
    omega = acb(-1, arb(3).sqrt()) / 2
    amplitude_phase = acb(3, 4) / 5
    a = frame(5, 0, 4, acb(0, 1))
    b = frame(10, 0, 9, amplitude_phase)
    rho = wedge(a)
    frames = (a.conjugate(), rho, b, b.conjugate())
    for scale in (arb(1), arb(2) / 3):
        # Independent polynomial covariance at a non-vacuum sample as well.
        sample_x = x * scale
        sample_y = y * scale + x * (1 - scale)
        original = matter_blocks(sample_x, sample_y, u)
        twisted = matter_blocks(b * sample_x * adjoint(rho) * (omega * amplitude_phase),
                                b * sample_y * adjoint(rho) * amplitude_phase, u)
        backwards = matter_blocks(sample_x, sample_y, u.conjugate())
        for index, gauge in enumerate(frames):
            expect_equal(twisted[index], gauge * original[index] * adjoint(gauge),
                         "continuous gauge frames, C3, and singlet phase")
            expect_equal(backwards[index], adjoint(original[index]), "Hermitian reverse")
            if scale == 1:
                expect_equal(adjoint(original[index]) * original[index],
                             identity(gauge.nrows()), "vacuum unitarity")

    # Express one edge in independent endpoint frames using J_ji = G_j G_i^*.
    target_i = frame(10, 1, 8, acb(0, 1))
    target_j = frame(10, 0, 9, acb(1))
    x_j, y_j = target_j * x, target_j * y
    reference = target_j * adjoint(target_i)
    edge = matter_blocks(x_j, y_j, u)[2] * reference
    expect_equal(edge, target_j * matter_blocks(x, y, u)[2] * adjoint(target_i),
                 "different endpoint frames")


def check_shell(yuk, repo, height, x, y):
    edges, degrees, *_ = yuk.shell_inputs(repo)
    graph = subprocess.check_output(["git", "-C", str(repo), "show", f"{yuk.GEOMETRY}:{yuk.GRAPH}"])
    require(sha256(graph).hexdigest() == yuk.GRAPH_SHA256, "grounded graph bytes")
    source = ModuleType("pinned_graph")
    exec(compile(graph, yuk.GRAPH, "exec"), source.__dict__)
    sites, _, _ = source.build()
    pole = sites.index((17, 17, 17))
    require(degrees[pole] == len(sites) - 1 and
            all((i, pole) in edges and (pole, i) in edges
                for i in degrees if i != pole), "pole is adjacent to every ungrounded site")
    charges = (DUAL_WEIGHTS, WEDGE_WEIGHTS, WEDGE_WEIGHTS, tuple(-q for q in WEDGE_WEIGHTS))
    ref = (1 - arb(244) / 1734).acos()
    clock_steps = [(1 - arb(d) / 1734).acos() - ref for d in (724, 804)]
    comparisons = 0
    for signed_height in (height, -height):
        native = {q: yuk.hopping(edges, degrees, q, signed_height)
                  for q in sorted({q for weights in charges for q in weights})}
        for (i, j), (a, b, (real, imag)) in edges.items():
            if i >= j:
                continue
            berry = acb(real, arb(3).sqrt() * imag) / arb(real*real + 3*imag*imag).sqrt()
            u = berry * acb(0, signed_height * (a*clock_steps[0] + b*clock_steps[1])).exp()
            links = matter_blocks(x, y, u)
            for values, link in zip(charges, links):
                expected = diagonal(-native[q][j, i] for q in values)
                expect_equal(link, expected, "destination-row signed transport")
                expect_equal(adjoint(link), diagonal(-native[q][i, j] for q in values),
                             "reverse-row signed transport")
                comparisons += 2
        for matrix in native.values():
            require(all(matrix[i, i] == d for i, d in degrees.items()), "full degree")
    return len(degrees), len(edges), comparisons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--precision", type=int, default=256)
    args = parser.parse_args()
    ctx.prec = args.precision
    data = subprocess.check_output(["git", "-C", str(args.repo), "show", f"{PIN}:{PIN_PATH}"])
    require(sha256(data).hexdigest() == PIN_SHA, "first-zero replay bytes")
    source = ModuleType("pinned_first_zero")
    exec(compile(data, PIN_PATH, "exec"), source.__dict__)
    gg, yuk = (source.load(args.repo, pin) for pin in (source.GAUGE_GRAVITY, source.YUKAWA))
    height, zero = gg.first_zero()

    x = diagonal(int(j < 3) for _, j in PAIRS)
    y = identity(10) - x
    t, tr = contraction(x)
    expect_equal(t, diagonal((2, 2, 2, 0, 0)), "vacuum contraction")
    require(tr == 3, "vacuum scalar trace")
    check_frames(x, y, acb(3, 4) / 5)
    at_origin = matter_blocks(acb_mat(10, 10), acb_mat(10, 10), acb(0, 1))
    for matrix in at_origin:
        expect_equal(matrix, identity(matrix.nrows()), "regular symmetric origin")
    at_singularity = matter_blocks(x / arb(2).sqrt(), y / arb(2).sqrt(), acb(-1))[0]
    expect_equal(at_singularity, diagonal((1, 1, 1, 0, 0)), "singular dual matrix on the ray")
    sites, edges, comparisons = check_shell(yuk, args.repo, height, x, y)
    require(sites == 19 and edges == 270 and comparisons == 2160, "shell comparison count")
    result = {
        "source_pin": PIN,
        "first_positive_zeta_zero": zero,
        "site_count": sites,
        "oriented_edge_count": edges,
        "matter_matrix_comparisons": comparisons,
        "tested_height_signs": [1, -1],
        "grounded_pole_full_degrees": True,
        "frame_and_phase_covariance": True,
        "hermitian_reverse_and_vacuum_unitarity": True,
        "identity_at_origin": True,
        "dual_rank_on_ray_at_u_minus_one_and_t_squared_one_half": 3,
        "weights_with_multiplicity": {
            "psi_source_dual": DUAL_WEIGHTS,
            "S_source_exterior_square": WEDGE_WEIGHTS,
            "chi_target_fundamental": WEDGE_WEIGHTS,
            "T_target_dual": tuple(-q for q in WEDGE_WEIGHTS),
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
