#!/usr/bin/env python3
"""Certify the seven single anchors for fixed (2,3), including zero amplitudes."""
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from random import Random
from runpy import run_path

from flint import acb, arb, ctx

SOURCES = {
    "ch39-natural-coherent-two-prime-five-zeros.json": "1bbef722d770a9c0b2fea903873a204b32b2af9d665e9940a4933cc4ea34f0b3",
    "ch39-six-actual-gauge-flavor-closure.json": "6cd72f20609ae46d88f0e8d23a45348799585b1fcac3a2524bf893ccefffd9f9",
    "ch39-integer-prime-clock-ckm.py": "1b0f2102c72fe5adaba4a4cdd3a8a1120049d9dd114b66bfa4d56024bb21e61d",
    "ch39-two-prime-schur-ckm.py": "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9",
    "ch39-2852211511-two-prime-ckm.json": "c360bbcde7fca981b7ee9443609e08589474de3b2e832590157221f243f76dd8",
    "ch39-frozen-prime-amplitude-holdouts.py": "a4d54f6380e487a61de383ac00c21e1e0801d7dcfa3c10fe2ca809a44cb8c4e8",
}
SCALE = 10**18
PAIRS = ((0, 1), (0, 2), (1, 2))
FOCAL = 9246927185


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    path = Path(__file__).with_name(name)
    data = path.read_bytes()
    require(sha256(data).hexdigest() == SOURCES[name], f"source digest: {name}")
    return json.loads(data) if path.suffix == ".json" else run_path(str(path))


def ticks(value):
    value *= SCALE
    return (int(value.lower().floor().unique_fmpz()),
            int(value.upper().ceil().unique_fmpz()))


def phase(row):
    # Use the published finite zero isolation, with an explicit count
    # and Hardy-sign check of the provenance fields. Recompute zero 1 here.
    n, record = row["ordinal"], row["zero"]
    if n == 1:
        height = acb.zeta_zero(1).imag
    else:
        lo, hi = (arb(tuple(endpoint)) for endpoint in record["inner"])
        outer = tuple(arb(k) / record["outer_denominator"] for k in record["outer"])
        require(outer[0] <= lo < hi <= outer[1], f"nested isolation {n}")
        require(record["counts"] == [n - 1, n] and record["recounted"]
                and prod(record["hardy_signs"]) == -1, f"published ordinal evidence {n}")
        height = lo.union(hi)
    eta = acb(0, height * (arb(3) / 2).log()).exp()
    return eta


def cover(lo, hi, count):
    lo, hi = arb(lo), arb(hi)
    points = [lo + (hi - lo) * i / count for i in range(count + 1)]
    return [a.union(b) for a, b in zip(points, points[1:])]


def target_bounds(integer, matrix):
    directed = integer["box_bounds"](matrix, 2)
    minors = [arb(lo).union(arb(hi)) / integer["SCALE"] for lo, hi in directed[2:]]
    box = [arb(lo).union(arb(hi)) for lo, hi in integer["BOX"]]
    s12, s23, s13 = (value.sin() for value in box[:3])
    c12, c23, c13 = (value.cos() for value in box[:3])
    j = s12 * s23 * s13 * c12 * c23 * c13**2 * box[3].sin()
    _, _, g = matrix(box)
    diagonals = [g[i][i].real for i in range(3)]
    require(all(d > 0 for d in diagonals), "positive target row norms")
    p = j * box[-1] * (1 - box[-1]) / prod(diagonals)
    require(p > 0, "positive normalized CP")
    return minors, p


def z_cells(count):
    # Exact dyadic boundaries. The range of sqrt(1-z^2) follows from
    # the nearest/farthest endpoints from zero, including the equator.
    endpoints = [arb(2 * i) / count - 1 for i in range(count + 1)]
    cells = []
    for lo, hi in zip(endpoints, endpoints[1:]):
        near = arb(0) if lo <= 0 <= hi else min(abs(lo), abs(hi))
        far = max(abs(lo), abs(hi))
        u = (1 - far**2).sqrt().union((1 - near**2).sqrt())
        cells.append((lo.union(hi), u))
    return cells


def angle_cells(count):
    cells = []
    for angle in cover(0, arb.pi(), count):
        u, z = angle.sin_cos()
        cells.append((z, u))
    return cells


def candidates(cells, eta, minors, p):
    c, s, c2 = eta.real, eta.imag, (eta**2).real
    tables = []
    for (i, j), target in zip(PAIRS, minors, strict=True):
        cosine = c if j - i == 1 else c2
        pairs = [set() for _ in cells]
        for a, b in product(range(len(cells)), repeat=2):
            z, u = cells[a]
            w, v = cells[b]
            if ((1 - z*w - u*v*cosine)/2).overlaps(target):
                pairs[a].add(b)
        tables.append(pairs)
    pairs01, pairs02, pairs12 = tables
    for i in range(len(cells)):
        z0, u0 = cells[i]
        for j in sorted(pairs01[i]):
            z1, u1 = cells[j]
            for k in sorted(pairs02[i] & pairs12[j]):
                z2, u2 = cells[k]
                observed = s*(2*c*u0*u2*z1 - u0*u1*z2 - u1*u2*z0)/4
                if observed.overlaps(p):
                    yield i, j, k


def factor(rows, c):
    (z0, u0), (z1, u1), (z2, u2) = rows
    require(1-z2 > 0, "south chart denominator")
    q, c2 = u2/(1-z2), 2*c*c-1
    return (u2*z0*z1 + u0*u1*c*(q-u2*c2) + z0*u1*c*(1-z2)
            - u0*z1*(z2*c2+2*c*c))


def source_sign(eta, minors, p):
    require(eta.imag > 0, "positive relative-phase sine")
    cells = angle_cells(64)
    kept = list(candidates(cells, eta, minors, p))
    require(kept and all(k > 0 for _, _, k in kept), "north pole excluded")
    lower = min(factor([cells[i] for i in triple], eta.real).lower() for triple in kept)
    require(lower > arb("0.6507"), "strict source factor lower bound")
    # On the closed angular domain u2 >= 0 analytically, even when
    # interval sin(pi) straddles zero. At the south pole E = 0.
    return {"divisions": 64, "survivors": kept, "factor_lower_ticks": ticks(lower)[0]}


def target_sign(eta, box, matrix):
    upper = -arb(1)
    count = 0
    for parameters in product(*(cover(lo, hi, 4) for lo, hi in box)):
        v, vc, h = matrix(parameters)
        z = -vc[0][0]*v[1][0]*h[2][1]*h[0][2]
        value = (eta*z).imag
        require(value < 0, "strict negative target cofactor")
        upper = max(upper, value.upper())
        count += 1
    require(count == 1024 and upper < arb("-6.29e-8"), "whole closed target box")
    return {"divisions": 4, "negative_cells": count, "upper_ticks": ticks(upper)[1]}


def crosscheck():
    # Independent direct Gram products for rational stereographic spinors
    # and unit phases. The proof in the report is algebraic.
    rng = Random(20261203)
    for _ in range(64):
        t = [arb(rng.randint(1, 30))/rng.randint(1, 30) for _ in range(3)]
        x = arb(rng.randint(-30, 30))/rng.randint(1, 30)
        eta = acb((1-x*x)/(1+x*x), 2*x/(1+x*x))
        c, s = eta.real, eta.imag
        spin = [(acb(1/(1+y*y).sqrt()), y/(1+y*y).sqrt()*eta**i) for i, y in enumerate(t)]
        h = [[sum(a*b.conjugate() for a, b in zip(spin[i], spin[j], strict=True))
              for j in range(3)] for i in range(3)]
        rows = [((1-y*y)/(1+y*y), 2*y/(1+y*y)) for y in t]
        z, u = zip(*rows)
        r01, r02, r12 = [z[i]*z[j]+u[i]*u[j]*(eta**(j-i)).real for i, j in PAIRS]
        p = (h[0][1]*h[1][2]*h[2][0]).imag
        n = [(u[i]*(eta**i).real, u[i]*(eta**i).imag, z[i]) for i in range(3)]
        det = sum(n[0][i]*(n[1][(i+1)%3]*n[2][(i+2)%3] -
                           n[1][(i+2)%3]*n[2][(i+1)%3]) for i in range(3))
        e = s*(r01-r02*r12)-4*c*p
        cofactor = (h[1][0]*h[2][2]-h[1][2]*h[2][0])*h[2][1]*h[0][2]
        errors = (det+4*p, e-s*u[2]*factor(rows, c), e-4*(eta*cofactor).imag)
        require(all(abs(error) < arb("1e-40") for error in errors), "oriented identities")
    return 64


def main():
    ctx.prec, ctx.threads = 176, 1
    integer = load("ch39-integer-prime-clock-ckm.py")
    matrix = load("ch39-two-prime-schur-ckm.py")["matrix"]
    holdout = load("ch39-frozen-prime-amplitude-holdouts.py")
    records = (load("ch39-natural-coherent-two-prime-five-zeros.json")["ordinals"]
               + load("ch39-six-actual-gauge-flavor-closure.json")["outer_rows"])
    phases = {row["ordinal"]: phase(row) for row in records}
    minors, p = target_bounds(integer, matrix)
    classified = {}
    for n, divisions in ((1, 32), (11261467729, 8), (17407131733, 16), (1665780304, 16)):
        hits = list(candidates(z_cells(divisions), phases[n], minors, p))
        require(not hits, f"complete minor/CP exclusion {n}")
        classified[n] = {"status": "excluded", "z_divisions": divisions, "survivors": len(hits)}
    classified[FOCAL] = {"status": "excluded",
                         "source": source_sign(phases[FOCAL], minors, p),
                         "target": target_sign(phases[FOCAL], integer["BOX"], matrix)}
    previous = load("ch39-2852211511-two-prime-ckm.json")["minimum_integer_box_fit"]
    for n, a, b in ((8533062591, (10, 50, 342), (11, 107, 2483)),
                    (2852211511, previous["A"], previous["B"])):
        eta = phases[n]
        values = integer["spectral_readout"](a, b, eta)
        rho, j = holdout["observables"](a, b, eta)
        require(all(x > 0 for x in (*a, *b)) and integer["classify"](values) == "inside"
                and rho.overlaps(values[-1]) and j > 0, f"positive witness {n}")
        classified[n] = {"status": "feasible", "A": a, "B": b,
                         "readout_ticks": dict(zip(integer["NAMES"], map(ticks, values), strict=True)),
                         "signed_J_ticks": ticks(j)}
    require(set(classified) == set(phases) and len(phases) == 7, "complete anchor list")
    print(json.dumps({"sources_sha256": SOURCES, "precision_bits": ctx.prec,
                      "tick_denominator": SCALE, "closed_box": dict(zip(integer["NAMES"], integer["BOX"], strict=True)),
                      "relative_phases_ticks": {n: [ticks(e.real), ticks(e.imag)] for n, e in phases.items()},
                      "target_minors_ticks": list(map(ticks, minors)), "target_P_ticks": ticks(p),
                      "identity_crosschecks": crosscheck(), "anchors": classified,
                      "excluded": 5, "feasible": 2, "unresolved": 0,
                      "zero_input": "published counted Hardy brackets; first zero recomputed"},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
