"""Arb certificates for the second fixed-reference physical window and zero #76291."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from pathlib import Path

import flint
from flint import acb, acb_mat, arb, ctx, fmpq
import numpy as np

ROOT = Path(__file__).resolve().parent
# Transitive model sources at 91ac8e45d244692cd1a3be16bf9346d7332f4317.
MODEL = {
    "ch39-fifth-root-index-torus.py": "78c5376530238712db750bb159a6d01de3422c4ad34ac2d91778df73b185f5e5",
    "ch39-closed-five-link-three-clock38.py": "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "ch39-rh-driven-local-index-certificate.py": "524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80",
    "ch39-closed-five-link-three-patches.py": "f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12",
    "ch39-rh-driven-local-index-search.py": "d510f1a2fceb51e51ae926b448ef0a875a53ed4fae023e24e512c2ec60e71f02",
    "ch39-full-index-three-local-patches.py": "aade421b02533957a698a45f151e6cdd815b9cd246293e5040d53b088e84eedf",
    "ch39-weyl-full-clock-endpoint.py": "81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956",
    "ch39-weyl-two-zero-clocks.py": "e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa",
}
E3 = (Fraction(31595677209597, 536870912), Fraction(31595677211645, 536870912))
E4 = (Fraction(63191588501641, 1073741824), Fraction(63191588501769, 1073741824))
ZERO_LO = Fraction("58851.68439274922311495704746283467607670475")
ZERO_HI = Fraction("58851.68439274922311495704746283467607670476")
HEIGHT = Fraction("58851.68439275")
HALFWIDTH = Fraction(1, 10**8)
FREE_GAP = ("0.14298969010", "0.14298969011")
POINT_SCHUR = {1: "0.27533", 2: "0.63096", 3: "0.16603"}
WILSON_GAPS = {1: ("0.12123", "0.12124"),
               2: ("0.13766", "0.13767"),
               3: ("0.08169", "0.08170")}
WINDOW_CELLS = {1: (1, "0.20"), 2: (1, "0.35"), 3: (3, "0.07")}
REPS = (("Q", 1, (1, -1), 3), ("L", -3, (1, -1), 1),
        ("u^c", -4, (0,), 3), ("d^c", 2, (0,), 3), ("e^c", 6, (0,), 1))


def real(q):
    q = Fraction(q)
    return arb(fmpq(q.numerator, q.denominator))


def emit(kind, **data):
    print(json.dumps({"kind": kind, **data}, ensure_ascii=False), flush=True)


def verify_height():
    for bound, count in ((E3, 76290), (E4, 76291)):
        for height in bound:
            assert real(height).zeta_nzeros() == count
    assert E3[1] < HEIGHT - HALFWIDTH < ZERO_LO < ZERO_HI < HEIGHT + HALFWIDTH < E4[0]
    signs = []
    for height in (ZERO_LO, ZERO_HI):
        t = real(height)
        theta = acb(real("1/4"), t/2).lgamma().imag - t*arb.pi().log()/2
        hardy = ((acb(0, theta)).exp()*acb(real("1/2"), t).zeta()).real
        signs.append(hardy)
    assert signs[0] < 0 < signs[1]
    assert real(ZERO_LO).zeta_nzeros() == 76290
    assert real(ZERO_HI).zeta_nzeros() == 76291
    z = acb.zeta_zero(76291)
    assert z.real == real("1/2") and real(ZERO_LO) < z.imag < real(ZERO_HI)
    emit("zero", index=76291, ball=z.imag.str(55), hardy=[v.str(15) for v in signs],
         counts=[76290, 76291])
    return z.imag


def free_symbols(roots):
    symbols = []
    mass_offset = real("61/40")
    lower_square = real(FREE_GAP[0])**2
    min_square = None
    for k in product(range(13), repeat=4):
        phases = [roots[i % 13] for i in (*k, -sum(k))]
        scalar = mass_offset - sum(z.real for z in phases)
        sines = [z.imag for z in phases]
        total = sum(sines)
        square = scalar*scalar + sum(s*s for s in sines) - total*total/5
        assert square > lower_square, (k, square)
        if min_square is None or square.upper() < min_square.upper():
            min_square = square
        symbols.append((square, scalar, sines))
    assert min_square < real(FREE_GAP[1])**2
    return symbols


def compressed_green(symbols, fourier, spin, sites, lam):
    # (H0(p)-lam I)^-1 = (H0(p)+lam I)/(H0(p)^2-lam^2).
    entries = []
    for square, scalar, sines in symbols:
        denominator = square - lam**2
        assert denominator > 0
        entries.extend(v/denominator for v in (scalar, *sines, lam))
    n = 13
    channels = len(spin)
    for _ in range(4):
        axis = fourier * acb_mat(n, n**3 * channels, entries)
        entries = [axis[a, channels*((b*n+c)*n+d)+j]
                   for b, c, d, a in product(range(n), repeat=4)
                   for j in range(channels)]
    blocks = {}
    size = 4*len(sites)
    green = acb_mat(size, size)
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            delta = tuple((u-v) % n for u, v in zip(x, y))
            if delta not in blocks:
                a, b, c, d = delta
                offset = channels*(((a*n+b)*n+c)*n+d)
                blocks[delta] = sum((s*entries[offset+l] for l, s in enumerate(spin)),
                                    acb_mat(4, 4))
            local = blocks[delta]
            for s, t in product(range(4), repeat=2):
                green[4*i+s, 4*j+t] = local[s, t]
    return green


def defect(links, size, k, height, coeff):
    block = acb_mat(size, size)
    hops = {}
    for i, j, direction, p, q, rate in links:
        label = direction, p, q
        if label not in hops:
            hops[label] = coeff[direction]*(acb(0, k*height*rate).exp()-1)
        hop = hops[label]
        for s, t in product(range(4), repeat=2):
            block[i+s, j+t] += hop[s, t]
            block[j+t, i+s] += hop[s, t].conjugate()
    return block


def derivative_bounds(links, stations):
    linear, quadratic = [arb(0) for _ in range(stations)], [arb(0) for _ in range(stations)]
    for i, j, _, _, _, rate in links:
        for vertex in (i//4, j//4):
            linear[vertex] += abs(rate)
            quadratic[vertex] += rate*rate
    first = max(v.upper() for v in linear)
    second = max(v.upper() for v in quadratic)
    return first, second


def floating(matrix):
    return np.array(matrix.tolist(), dtype=complex)


def strict_form(matrix, cols, sign, gap):
    shifted = sign*matrix
    for i in range(shifted.nrows()):
        shifted[i, i] -= gap
    cert = cols.conjugate().transpose()*(shifted*cols)
    d = cert.ncols()
    assert all(cert[i, i].real > sum(abs(cert[i, j]) for j in range(d) if i != j)
               for i in range(d)), (sign, gap, d)


def count_negative(matrix, margin):
    vals, basis = np.linalg.eigh(floating(matrix))
    for sign in (-1, 1):
        strict_form(matrix, acb_mat(basis[:, sign*vals > 0].tolist()), sign, margin)
    assert np.count_nonzero(vals) == matrix.nrows()
    return int(np.count_nonzero(vals < 0))


def certify_window(base, error, make_defect, curvature):
    # Endpoint positivity on the same subspaces interpolates over each cell.
    start, stop = E3[0], E4[1]
    for k, (parts, gap) in WINDOW_CELLS.items():
        width = (stop-start)/parts
        remainder = curvature*k*k*real(width)**2/8
        margin = real(gap) + error + remainder
        cells = []
        for i in range(parts):
            lo = start + i*width
            hi = lo + width
            middle = base + make_defect(k, real((lo+hi)/2))
            vals, vecs = np.linalg.eigh(floating(middle))
            assert np.count_nonzero(vals < 0) == np.count_nonzero(vals > 0) == 518
            for endpoint in (lo, hi):
                candidate = base + make_defect(k, real(endpoint))
                numerical = floating(candidate)
                for sign in (-1, 1):
                    basis = vecs[:, sign*vals > 0]
                    # Precondition within the same exact complex subspace.
                    reduced = sign*(basis.conj().T @ numerical @ basis)
                    reduced -= float(margin)*(basis.conj().T @ basis)
                    chol = np.linalg.cholesky((reduced + reduced.conj().T)/2)
                    coordinates = np.linalg.solve(chol.conj().T, np.eye(518))
                    # Certify the exact product. Strict positivity proves
                    # its columns span the original 518-dimensional space.
                    v = acb_mat(basis.tolist()) * acb_mat(coordinates.tolist())
                    strict_form(candidate, v, sign, margin)
            cells.append([str(lo), str(hi)])
        full_floor = 1/(7 + 49*(20 + 400/real(gap)))
        emit("window", power=k, cells=cells, schur_lower=gap,
             full_lower_bound=full_floor.lower().str(18),
             interpolation_remainder_upper=remainder.upper().str(18))


def main():
    if not __debug__:
        raise RuntimeError("Replay requires interval assertions")
    ctx.threads = 1
    ctx.prec = 192
    for name, digest in MODEL.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    magnetic = import_module("ch39-fifth-root-index-torus")
    emit("versions", numpy=np.__version__, python_flint=flint.__version__,
         flint=flint.__FLINT_VERSION__)
    height = verify_height()

    theta = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    a, b = (t-theta[0] for t in theta[1:])
    edges, sites = magnetic.closed["paths"]()
    assert len(edges) == 425 and len(sites) == 259
    ids = {x: 4*i for i, x in enumerate(sites)}
    links = [(ids[x], ids[magnetic.shift(x, magnetic.STEPS[j])], j, p, q, p*a+q*b)
             for (x, j), (p, q) in edges.items()]
    slope, curvature = derivative_bounds(links, len(sites))
    emit("geometry", edges=len(edges), sites=len(sites),
         phase_principal=[acb(0, height*v).exp().arg().str(23)
                          for v in (a, b)],
         slope_upper=slope.str(18), curvature_upper=curvature.str(18))

    roots = magnetic.powers(magnetic.primitive13(), 13)
    g5, coeff = magnetic.spin_coefficients()
    spin = [g5] + [(c-c.conjugate().transpose())*acb(0, 1) for c in coeff]
    spin.append(acb_mat(np.eye(4, dtype=int).tolist()))
    symbols = free_symbols(roots)
    fourier = acb_mat([[roots[i*j % 13]/13 for j in range(13)] for i in range(13)])

    def inverse_at(lam):
        green = compressed_green(symbols, fourier, spin, sites, lam)
        return magnetic.inverse_certificate(green)

    base, error = inverse_at(arb(0))
    assert count_negative(base, error) == 518
    emit("free", inertia=[57122, 57122], full_gap=FREE_GAP,
         schur_inertia=[518, 518], reverse_error_upper=error.upper().str(18))

    def make_defect(k, t):
        return defect(links, base.nrows(), k, t, coeff)

    by_power = {}
    for k, (low, high) in WILSON_GAPS.items():
        point = make_defect(k, real(HEIGHT))
        height_error = slope*k*real(HALFWIDTH)
        schur = real(POINT_SCHUR[k])
        minus = count_negative(base + point, error + height_error + schur)
        assert minus == 518
        by_power[k] = minus-518
        emit("point", power=k, schur_inertia=[minus, 1036-minus], index=by_power[k],
             schur_lower=POINT_SCHUR[k])
        for shift, expect in ((-Fraction(low), 0), (Fraction(low), 0), (Fraction(high), 1)):
            approx, inverse_error = inverse_at(real(shift))
            n_free = count_negative(approx, inverse_error)
            n_line = count_negative(approx + point, inverse_error + height_error)
            assert n_line-n_free == expect
            emit("cut", power=k, shift=str(shift), free_schur_negative=n_free,
                 line_schur_negative=n_line, full_negative=57122+n_line-n_free,
                 reverse_error_upper=inverse_error.upper().str(18))
        emit("gap", power=k, free=FREE_GAP, full_gap=[low, high],
             center=str(HEIGHT), height_halfwidth=str(HALFWIDTH))

    certify_window(base, error, make_defect, curvature)
    by_power[0] = 0
    all_gaps = {0: FREE_GAP, **WILSON_GAPS}
    for name, charge, weights, colors in REPS:
        assert all((charge+w) % 2 == 0 for w in weights)
        powers = [(charge+w)//2 for w in weights]
        active = {abs(k) for k in powers}
        choose = min(active, key=lambda k: Fraction(all_gaps[k][0]))
        assert all(Fraction(all_gaps[choose][1]) < Fraction(all_gaps[k][0])
                   for k in active-{choose})
        indices = [by_power[abs(k)] for k in powers]
        emit("representation", name=name, powers=powers, weak_indices=indices,
             per_color=sum(indices), full=colors*sum(indices),
             full_gap=all_gaps[choose])


if __name__ == "__main__":
    main()
