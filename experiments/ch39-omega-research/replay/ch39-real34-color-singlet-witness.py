"""Scan and certify color-line indices on the fixed real-zero-34 Wilson lattice."""

import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "GOTO_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import ctypes
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, ctx


BASE_SHA256 = "905ce50a99b8c6c62f0659e6a2bd097e382ee4ac3a7fde9ea8403f32685d0287"
GEOMETRY = "4806b0e73ab9fd8d27421762cc8401ff10b2ead6"
NAMES = ("Q", "L", "u^c", "d^c", "e^c")
PER_COLOR = (3, 3, 3, 3, 3)
FULL = (9, 3, 9, 9, 3)
TOTAL_THREE = (3, 3, 3, 3, 3)


def prior_source():
    path = Path(__file__).with_name("ch39-real34-curved-color-powers.py")
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != BASE_SHA256:
        raise ValueError(f"Unexpected SHA-256 for {path.name}")
    module = {"__name__": "curved_color_powers", "__file__": str(path)}
    exec(compile(raw, path, "exec"), module)
    return module


def emit(**result):
    print(json.dumps(result, sort_keys=True, allow_nan=False), flush=True)


def geometry(prior):
    ctx.prec = 160
    code, angles = prior["read_clock"]()
    ctx.prec = 128
    edges, sites = prior["addresses"](angles)
    gamma5, hops = prior["spin"]()
    # The exact Pauli coefficients give J conjugate(hop) J^-1 = hop.
    # Interval overlap further checks the implemented spin convention.
    j = acb_mat([[0, 1, 0, 0], [-1, 0, 0, 0],
                 [0, 0, 0, 1], [0, 0, -1, 0]])
    for spin in (gamma5, *hops):
        assert spin.overlaps(j * spin.conjugate() * j.transpose())
    offset = {site: 4 * i for i, site in enumerate(sites)}
    links = [(offset[site], offset[prior["shift"](site, d)], d, p, q)
             for (site, d), (p, q) in edges.items()]
    emit(zero=34, height_code=code, input_sha256=prior["HEIGHT_HASH"],
         previous_script_sha256=BASE_SHA256, geometry_commit=GEOMETRY,
         changed_edges=len(edges), support_sites=len(sites))
    green = prior["free_green"](sites, gamma5, hops)
    base, error = prior["inverse_certificate"](green)
    return angles, hops, links, base, error


def negative_counter(size):
    try:
        from scipy.linalg.lapack import zhetrf
    except ImportError:
        library = ctypes.CDLL("/System/Library/Frameworks/Accelerate.framework/Accelerate")
        hetrf = library.zhetrf_
        pointer = ctypes.c_void_p
        hetrf.argtypes = [ctypes.c_char_p] + [pointer] * 7
        hetrf.restype = None
        n = ctypes.c_int(size)
        n_ptr = ctypes.byref(n)
        pivots = np.empty(size, dtype=np.intc)
        workspace = np.empty(size * 64, dtype=np.complex128)
        lwork = ctypes.c_int(len(workspace))

        def factor(matrix):
            info = ctypes.c_int()
            hetrf(b"L", n_ptr, matrix.ctypes.data, n_ptr, pivots.ctypes.data,
                  workspace.ctypes.data, ctypes.byref(lwork), ctypes.byref(info))
            return matrix, pivots, info.value
    else:
        def factor(matrix):
            return zhetrf(matrix, lower=True, overwrite_a=True)

    def count(matrix):
        factored, pivots, info = factor(matrix)
        if info < 0:
            raise ValueError(f"LAPACK zhetrf rejected argument {-info}")
        if info > 0:
            return None
        diagonal = factored.diagonal().real
        negative = 0
        i = 0
        while i < size:
            if pivots[i] > 0:
                pivot = diagonal[i]
                if not np.isfinite(pivot) or pivot == 0:
                    return None
                negative += int(pivot < 0)
                i += 1
            else:
                assert i + 1 < size and pivots[i] == pivots[i + 1] < 0
                eigenvalues = np.linalg.eigvalsh(
                    [[diagonal[i], factored[i + 1, i].conjugate()],
                     [factored[i + 1, i], diagonal[i + 1]]])
                if not np.all(np.isfinite(eigenvalues)) or np.any(eigenvalues == 0):
                    return None
                negative += int(np.count_nonzero(eigenvalues < 0))
                i += 2
        return negative

    # Known inertia including a 2-by-2 pivot for the lower-triangle convention.
    check = np.eye(size, dtype=complex, order="F")
    check[0, 0] = check[1, 1] = 0
    check[0, 1], check[1, 0], check[2, 2] = 2j, -2j, -1
    assert count(check) == 2
    return count


def scan(bound, geometry_data):
    angles, hops, links, base, _ = geometry_data
    center = np.array(base.tolist(), dtype=complex, order="F")
    hops = np.array([hop.tolist() for hop in hops], dtype=complex)
    addresses = sorted({(d, p, q) for _, _, d, p, q in links})
    address_id = {address: i for i, address in enumerate(addresses)}
    angles = np.array([float(p * angles[0] + q * angles[1]) for d, p, q in addresses])
    directions = np.array([d for d, p, q in addresses])
    rows, columns, coefficients = [], [], []
    for i, j, d, p, q in links:
        for s, t in product(range(4), repeat=2):
            rows.append(i + s)
            columns.append(j + t)
            coefficients.append((address_id[d, p, q], s, t))
    assert len(set(zip(rows, columns))) == len(rows)
    assert set(zip(rows, columns)).isdisjoint(zip(columns, rows))
    a, s, t = np.array(coefficients).T
    count = negative_counter(len(center))
    free = count(center.copy(order="F"))
    assert free == 518
    indices = [0]
    for k in range(1, bound + 3):
        changes = hops[directions] * np.expm1(1j * k * angles)[:, None, None]
        entries = changes[a, s, t]
        matrix = center.copy(order="F")
        matrix[rows, columns] += entries
        matrix[columns, rows] += entries.conjugate()
        negative = count(matrix)
        indices.append(None if negative is None else negative - free)
    return indices


def signed_powers(r):
    return ((r + 1, r), (-1, -2), (-r - 2,), (1 - r,), (3,))


def color(indices, r):
    return tuple(sum(values) if None not in values else None
                 for values in ([indices[abs(k)] for k in powers] for powers in signed_powers(r)))


def totals(rows):
    return (sum(x[0] for x in rows), rows[0][1], sum(x[2] for x in rows),
            sum(x[3] for x in rows), rows[0][4])


def trial_results(indices, bound):
    weights = range(-bound, bound + 1)
    values = {r: color(indices, r) for r in weights}
    paired = [r for r in weights if values[r][2:4] == (3, 3)]
    passing = {r for r in paired if values[r] == PER_COLOR}
    triples, full_only, total_three = [], [], []
    paired_nonzero = [r for r in weights if None not in values[r][2:4]
                      and min(values[r][2:4]) > 0]
    for a in weights:
        for b in range(a, bound + 1):
            c = -a - b
            if not b <= c <= bound:
                continue
            trial = (a, b, c)
            rows = [values[r] for r in trial]
            if all(r in passing for r in trial):
                triples.append(trial)
            elif all(None not in row for row in rows):
                full = totals(rows)
                if full == FULL:
                    full_only.append(trial)
                if full == TOTAL_THREE:
                    total_three.append(trial)
    order = lambda weights: (max(map(abs, weights)), weights)
    triples.sort(key=order)
    full_only.sort(key=order)
    total_three.sort(key=order)
    emit(scan_bound=bound, trial_indices=indices, singlet_candidates=paired,
         all_per_color_candidates=sorted(passing),
         per_color_triple_count=len(triples), first_per_color_triples=triples[:8],
         total_only_triple_count=len(full_only), first_total_only_triples=full_only[:8],
         total_three_triple_count=len(total_three), first_total_three_triples=total_three[:8],
         positive_singlet_pairs=paired_nonzero,
         unresolved_trial_powers=[k for k, v in enumerate(indices) if v is None])


def verify_power(prior, geometry_data, power):
    angles, hops, links, base, error = geometry_data
    matrix = prior["defect"](base, hops, links, angles, power)
    values, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
    proof = prior["shifted_congruence"](matrix, error, values, vectors)
    if proof is None:
        raise ArithmeticError(f"Could not certify the Schur inertia for power {power}")
    return proof


def verify(prior, geometry_data, selected, target):
    angles, _, _, _, error = geometry_data
    free, gap = verify_power(prior, geometry_data, 0)
    assert free == [518, 518] and gap > 0
    index = {0: 0}
    ticks = {0: prior["SCALE"] // 10}
    needed = {abs(k) for r in selected for powers in signed_powers(r) for k in powers}
    emit(free_schur=free, index=0, full_gap_ticks=ticks[0],
         inverse_error_upper=str(error.upper()))
    for k in sorted(needed - {0}):
        schur, gap = verify_power(prior, geometry_data, k)
        index[k] = schur[0] - free[0]
        full_gap = 1 / (10 + 100 * (20 + 400 / gap))
        scale = prior["SCALE"]
        ticks[k] = int((full_gap * scale).lower().fmpq().floor())
        assert ticks[k] > 0 and arb(ticks[k]) / scale < full_gap
        emit(power=k, schur=schur, index=index[k], full_gap_ticks=ticks[k])
    rows = [color(index, r) for r in selected]
    full = totals(rows) if len(selected) == 3 else None
    if target == "singlets":
        assert rows[0][2:4] == (3, 3)
    if target == "positive-singlets":
        assert min(rows[0][2:4]) > 0
    if target == "per-color":
        assert all(row == PER_COLOR for row in rows)
    if target == "total":
        assert full == FULL
    if target == "total-three":
        assert full == TOTAL_THREE

    # Plaquette address (2,0) is fixed by prior["addresses"]. At least one
    # color is nontrivial. Pairwise differences also detect a noncentral loop.
    scale = prior["SCALE"]
    identity_lower = max(abs(acb(0, 2 * r * angles[0]).exp() - 1).lower()
                         for r in selected)
    identity_ticks = int((identity_lower * scale).lower().fmpq().floor())
    assert 0 < arb(identity_ticks) / scale < identity_lower
    noncentral_ticks = None
    if len(selected) == 3:
        assert sum(selected) == 0
        a, b, c = selected
        separation = max(abs(acb(0, 2 * d * angles[0]).exp() - 1).lower()
                         for d in (a-b, a-c, b-c))
        noncentral_ticks = int((separation * scale).lower().fmpq().floor())
        assert 0 < arb(noncentral_ticks) / scale < separation

    emit(certified=True, target=target, selected_colors=selected, representation_order=NAMES,
         signed_line_powers=[signed_powers(r) for r in selected],
         color_rows=rows, full_representation_indices=full,
         full_wilson_gap_ticks=min(ticks.values()), scale=scale,
         plaquette_identity_separation_ticks=identity_ticks,
         plaquette_eigenvalue_separation_ticks=noncentral_ticks,
         per_color_all_three=all(row == PER_COLOR for row in rows))


def main():
    if not __debug__:
        raise RuntimeError("Replay requires interval assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--scan", type=int, metavar="BOUND")
    mode.add_argument("--colors", type=int, nargs="+", metavar="R")
    parser.add_argument("--target", choices=("singlets", "positive-singlets", "per-color",
                                             "total", "total-three"))
    args = parser.parse_args()
    if args.scan is not None:
        if args.scan < 1 or args.target is not None:
            parser.error("--scan requires a positive bound and no --target")
    elif (len(args.colors) not in (1, 3) or (len(args.colors) == 3 and sum(args.colors) != 0)
          or args.target is None
          or (args.target in ("singlets", "positive-singlets") and len(args.colors) != 1)
          or (args.target in ("total", "total-three") and len(args.colors) != 3)):
        parser.error("--colors requires one weight or a sum-zero triple and a matching --target")
    ctx.threads = 1
    prior = prior_source()
    geometry_data = geometry(prior)
    if args.scan is not None:
        indices = scan(args.scan, geometry_data)
        trial_results(indices, args.scan)
    else:
        verify(prior, geometry_data, args.colors, args.target)


if __name__ == "__main__":
    main()
