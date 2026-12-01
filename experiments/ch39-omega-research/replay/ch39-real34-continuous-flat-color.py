"""Interval certificate for the full charge -2 Wilson kernel at zero 34."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from pathlib import Path
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np


PERIOD = 13
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,)*4,)
MOMENTA = tuple(product(range(PERIOD), repeat=4))
SPIN_PAIRS = tuple(product(range(4), repeat=2))
HEIGHT_SHA256 = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
# SHA-256 of sorted [site, direction, address] rows, stable JSON without spaces.
TEXTURE_SHA256 = "f8de670f5b5299a343a556d470b56f7ab610763877fbf5c471c8e05f9e1c3a2e"


def add(site, step):
    return tuple(x+y for x, y in zip(site, step))


def texture():
    box = set(product(range(4), range(4), range(3), range(3)))
    edges = {}
    for x in box:
        a, b, c, d = x
        for j, address in enumerate(((-b, 0), (a, 0), (0, d), (0, -c))):
            if address != (0, 0) and add(x, STEPS[j]) in box:
                edges[x, j] = address
    assert len(edges) == 290
    for start in product(*(range(-6, 7) for _ in range(4))):
        x = start
        p = q = 0
        for j in range(4):
            a, b = edges.get((x, j), (0, 0))
            p, q = p+a, q+b
            x = add(x, STEPS[j])
        assert add(x, STEPS[4]) == start
        if p or q:
            edges[x, 4] = -p, -q
    assert len(edges) == 425
    sites = sorted({y for x, j in edges for y in (x, add(x, STEPS[j]))})
    assert len(sites) == 259 and all(-5 <= v <= 5 for x in sites for v in x)

    # Verify every closed word including starts whose lifts cross a periodic seam.
    addresses = {(tuple(v % PERIOD for v in x), j): pq for (x, j), pq in edges.items()}
    rows = [[x, j, addresses[x, j]] for x, j in sorted(addresses)]
    digest = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
    assert digest == TEXTURE_SHA256, digest
    for start in MOMENTA:
        x = start
        p = q = 0
        for j, step in enumerate(STEPS):
            a, b = addresses.get((x, j), (0, 0))
            p, q = p+a, q+b
            x = tuple(v % PERIOD for v in add(x, step))
        assert (x, p, q) == (start, 0, 0)
    return edges, sites


def clock_angles():
    data = Path(__file__).with_name("ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(data).hexdigest() == HEIGHT_SHA256
    code = int.from_bytes(data[12*33:12*34], "big")
    assert code == 134226472257958000429592147
    height = arb(2*code, 1)/2**81
    zero = acb.zeta_zero(34)
    assert zero.real == arb(1)/2 and height.contains(zero.imag)
    reference = (1-arb(244)/1734).acos()
    return tuple(height*((1-arb(d)/1734).acos()-reference) for d in (724, 804))


def spin_operators():
    pauli = (acb_mat([[0, 1], [1, 0]]), acb_mat([[0, -1j], [1j, 0]]),
             acb_mat([[1, 0], [0, -1]]))
    ident = acb_mat(np.eye(4, dtype=int).tolist())
    gamma5 = acb_mat(np.diag([1, 1, -1, -1]).tolist())
    hops = []
    for j, row in enumerate(((1, 1, 1), (1, -1, -1), (-1, 1, -1),
                             (-1, -1, 1), (0, 0, 0))):
        upper = acb_mat([[1, 0], [0, 1]])*((-1 if j < 4 else 4)/(2*arb(5).sqrt()))
        upper += acb(0, 1)*sum((a*p for a, p in zip(row, pauli)), acb_mat(2, 2))/2
        gamma = acb_mat(4, 4)
        for a, b in product(range(2), repeat=2):
            gamma[a, b+2] = upper[a, b]
            gamma[b+2, a] = upper[a, b].conjugate()
        hops.append(gamma5*(gamma-ident)/2)
    spin = [gamma5, *(acb(0, 1)*(a-a.conjugate().transpose()) for a in hops), ident]
    return spin, hops


def defect(edges, sites, hops, angles):
    offsets = {x: 4*i for i, x in enumerate(sites)}
    size = 4*len(sites)
    block = acb_mat(size, size)
    changes = {}
    for (x, step), (p, q) in edges.items():
        key = step, p, q
        if key not in changes:
            phase = acb(0, -2*(p*angles[0]+q*angles[1])).exp()
            changes[key] = (phase-1)*hops[step]
        hop = changes[key]
        i, j = offsets[x], offsets[add(x, STEPS[step])]
        for a, b in SPIN_PAIRS:
            block[i+a, j+b] += hop[a, b]
            block[j+b, i+a] += hop[a, b].conjugate()
    return block


def fourier_fibers(roots, twist):
    axis_phases = [acb(0, t/PERIOD).exp() for t in twist]
    tail_phase = acb(0, -sum(twist)/PERIOD).exp()
    rows = []
    for k in MOMENTA:
        phases = [roots[i]*phase for i, phase in zip(k, axis_phases)]
        phases.append(roots[-sum(k) % PERIOD]*tail_phase)
        scalar = arb(61)/40-sum(z.real for z in phases)
        sines = [z.imag for z in phases]
        square = scalar*scalar+sum(v*v for v in sines)-sum(sines)*sum(sines)/5
        rows.append((square, (scalar, *sines)))
    return rows


def green(fibers, energy, transform, spin, sites, twist):
    entries = []
    for square, numerator in fibers:
        denom = square-energy*energy
        assert denom > 0
        entries.extend(v/denom for v in (*numerator, energy))
    # Positive-exponent DFT with modular displacement, then the exact cut-gauge lift.
    width = len(spin)
    for _ in range(4):
        table = transform*acb_mat(PERIOD, PERIOD**3*width, entries)
        entries = [table[a, width*((b*PERIOD+c)*PERIOD+d)+j]
                   for b, c, d, a in MOMENTA for j in range(width)]
    blocks = {}
    size = 4*len(sites)
    matrix = acb_mat(size, size)
    for i, x in enumerate(sites):
        for j in range(i+1):
            d = tuple(a-b for a, b in zip(x, sites[j]))
            if d not in blocks:
                a, b, c, e = (v % PERIOD for v in d)
                idx = width*(((a*PERIOD+b)*PERIOD+c)*PERIOD+e)
                phase = acb(0, sum(v*t for v, t in zip(d, twist))/PERIOD).exp()
                block = acb_mat(4, 4)
                for k, operator in enumerate(spin):
                    block += operator*entries[idx+k]
                blocks[d] = block*phase
            block = blocks[d]
            for a, b in SPIN_PAIRS:
                matrix[4*i+a, 4*j+b] = block[a, b]
                if i != j:
                    matrix[4*j+b, 4*i+a] = block[a, b].conjugate()
    return matrix


def row_norm(matrix):
    return max(sum(abs(matrix[i, j]) for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))


def certified_inverse(matrix):
    array = np.array(matrix.tolist(), dtype=complex)
    proposal = np.linalg.inv(array)
    inverse = acb_mat(((proposal+proposal.conj().T)/2).tolist())
    residual = -(matrix*inverse)
    for i in range(matrix.nrows()):
        residual[i, i] += 1
    rho = row_norm(residual)
    assert rho < arb("1e-8")
    # The difference is Hermitian, so its infinity bound also bounds its 2-norm.
    error = row_norm(inverse)*rho/(1-rho)
    assert error < arb("1e-6")
    return inverse, error


def balanced_inertia(matrix, gap):
    values, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
    counts = []
    for sign in (-1, 1):
        basis = acb_mat(vectors[:, sign*values > 0].tolist())
        shifted = matrix*sign
        for i in range(matrix.nrows()):
            shifted[i, i] -= gap
        congruence = basis.conjugate().transpose()*(shifted*basis)
        for i in range(congruence.nrows()):
            radius = sum(abs(congruence[i, j]) for j in range(congruence.ncols()) if i != j)
            assert congruence[i, i].real > radius, (i, sign)
        counts.append(basis.ncols())
    assert counts == [518, 518], counts
    return counts


def certify_center(fibers, energy, transform, spin, sites, twist, perturbation):
    g = green(fibers, energy, transform, spin, sites, twist)
    inv, error = certified_inverse(g)
    # Certifying C near G^{-1} also certifies the inertia of G.
    gap = arb(1)/1000
    assert error < gap
    free = balanced_inertia(inv, gap)
    changed = balanced_inertia(inv+perturbation, gap)
    return {"energy": str(energy.mid()), "G_inverse_inertia": free,
            "Schur_inertia": changed, "inverse_error_upper": error.upper().str(6)}


def certify_free_torus():
    # If the free gap is <= eps, all sine coordinates are within eps of their mean.
    # Simultaneous reversal permits a nonnegative mean. Taylor bounds apply on
    # each closed mean interval, with separate exact counts of negative cosines.
    eps = arb(1)/52
    mass = arb(61)/40
    pi = arb.pi()
    interval_count = 2048
    half = arb(1)/(2*interval_count)
    phase_candidates = [2*pi*l for l in range(-2, 5)]
    linear = [2*(arb(m*(5-m))/5).sqrt()*eps for m in range(6)]
    for k in range(interval_count):
        center = (2*k+1)*half
        mean = arb(center, half)
        wide = arb(center, (half+eps).upper())
        lo = max(arb(-1), wide.lower())
        hi = min(arb(1), wide.upper())
        cos_lower = max(arb(0), min((1-lo*lo).lower(), (1-hi*hi).lower())).sqrt().lower()
        max_square = arb(1) if lo <= 0 <= hi else max((1-lo*lo).upper(), (1-hi*hi).upper())
        cos_upper = max_square.sqrt().upper()
        for m in range(6):
            if ((5-m)*cos_upper-m*cos_lower < mass-eps
                    or (5-m)*cos_lower-m*cos_upper > mass+eps):
                continue
            assert cos_lower > 0
            count_difference = 5-2*m
            phase = m*pi+count_difference*mean.asin()
            phase_error = linear[m]/cos_lower + wide.abs_upper()*eps*eps/(2*cos_lower**3)
            for target in phase_candidates:
                if not (phase+arb(0, phase_error.upper())).overlaps(target):
                    continue
                # d/dv of n*sqrt(1-v^2) + v*(m*pi+n*asin(v)-target)
                # equals m*pi+n*asin(v)-target.
                central = count_difference*(1-center*center).sqrt()
                central += center*(m*pi+count_difference*center.asin()-target)
                error = (phase-target).abs_upper()*half + eps + eps*eps/(2*cos_lower)
                assert not (central+arb(0, error.upper())).overlaps(mass), (k, m)
    free_upper = 5*(2*pi/5).cos()-mass
    assert free_upper > eps and free_upper < arb(1)/49
    return {"free_torus_strict_lower": "1/52", "free_torus_strict_upper": "1/49",
            "free_mean_intervals": interval_count}


def certify_circle(roots, transform, spin, sites, perturbation):
    centers = 10
    energy = arb(13)/200
    for i in range(-centers//2, centers//2):
        twist = (2*arb.pi()*i/centers, arb(0), arb(0), arb(0))
        fibers = fourier_fibers(roots, twist)
        for sign in (-1, 1):
            proof = certify_center(fibers, sign*energy, transform, spin, sites, twist, perturbation)
            print(json.dumps({"center_over_2pi": [i, centers], **proof}), flush=True)
    radius = arb(1)/40
    circle_gap = energy-(arb(2)/13)*arb.pi()/centers
    tube_gap = energy-(arb(2)/13)*(arb.pi()/centers+3*radius)
    assert circle_gap > arb(1)/60 and tube_gap > arb(1)/200
    print(json.dumps({"single_character_dimension": 4*PERIOD**4, "center_count": centers,
                      "closed_circle_axis": 1, "transverse_radius": "1/40 radians",
                      "circle_gap_strict_lower": "1/60", "tube_gap_strict_lower": "1/200",
                      "index": 0}), flush=True)


def probe_global_torus(roots, transform, spin, sites, perturbation):
    print(json.dumps(certify_free_torus()), flush=True)
    energy = arb(1)/100
    for sign in (-1, 1):
        twist = (sign*4*arb.pi()/5,)*4
        fibers = fourier_fibers(roots, twist)
        for endpoint in (-energy, energy):
            proof = certify_center(fibers, endpoint, transform, spin, sites, twist, perturbation)
            print(json.dumps({"diagonal_center_over_2pi": [sign*2, 5], **proof}), flush=True)
    # Linear holonomy bound on an L-infinity ball around either off-axis center.
    radius = arb(1)/125
    assert energy-8*radius/PERIOD > arb(1)/200
    print(json.dumps({"diagonal_radius": "1/125 radians",
                      "diagonal_gap_strict_lower": "1/200", "diagonal_index": 0}), flush=True)


def vector_norm(vector):
    bounds = [abs(vector[i, 0]) for i in range(vector.nrows())]
    return sum(v*v for v in bounds).sqrt()


def probe_single_anchor(roots, transform, spin, sites, perturbation):
    # Test the global sufficient condition ||K(I+G_0 K)^-1 (G_theta-G_0)|| < 1.
    # A single rigorously enclosed vector can disprove this condition.
    zero = arb(0)
    origin = (zero,)*4
    twist = (4*arb.pi()/5,)*4
    g0 = green(fourier_fibers(roots, origin), zero, transform, spin, sites, origin)
    gt = green(fourier_fibers(roots, twist), zero, transform, spin, sites, twist)
    diff = gt-g0
    inverse, inverse_error = certified_inverse(g0)
    schur = inverse+perturbation
    gap = arb(3)/20
    balanced_inertia(schur, gap)
    true_gap = gap-inverse_error
    assert true_gap > 0

    approximate_schur = np.array(schur.tolist(), dtype=complex)
    approximate_k = np.array(perturbation.tolist(), dtype=complex)
    approximate_diff = np.array(diff.tolist(), dtype=complex)
    b = approximate_k-approximate_k@np.linalg.solve(approximate_schur, approximate_k)
    test = b@approximate_diff
    vector = np.ones(test.shape[1], dtype=complex)
    for _ in range(24):
        image = test@vector
        vector = test.conj().T@image
        vector /= np.linalg.norm(vector)
    witness = acb_mat([[z] for z in vector])
    rhs = perturbation*(diff*witness)
    candidate = acb_mat([[z] for z in
                         np.linalg.solve(approximate_schur, np.array(rhs.tolist())[:, 0].astype(complex))])
    residual = rhs-schur*candidate
    solve_error = (vector_norm(residual)+inverse_error*vector_norm(candidate))/true_gap
    output = rhs-perturbation*candidate
    lower = vector_norm(output)-row_norm(perturbation)*solve_error
    assert lower > (arb(7)/5)*vector_norm(witness)
    print(json.dumps({"single_anchor": [0, 0, 0, 0], "test_twist_over_2pi": [[2, 5]]*4,
                      "neumann_product_norm_strict_lower": "7/5"}), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("scope", nargs="?", default="all", choices=("all", "circle", "global-probe", "anchor-probe"))
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Interval replay requires assertions")
    ctx.prec = 160
    ctx.threads = 1
    angles = clock_angles()
    ctx.prec = 112
    edges, sites = texture()
    spin, hops = spin_operators()
    perturbation = defect(edges, sites, hops, angles)
    roots = [acb(0, 2*arb.pi()*i/PERIOD).exp() for i in range(PERIOD)]
    transform = acb_mat([[roots[i*j % PERIOD]/PERIOD for j in range(PERIOD)]
                         for i in range(PERIOD)])
    if args.scope in ("all", "circle"):
        certify_circle(roots, transform, spin, sites, perturbation)
    if args.scope in ("all", "global-probe"):
        probe_global_torus(roots, transform, spin, sites, perturbation)
    if args.scope in ("all", "anchor-probe"):
        probe_single_anchor(roots, transform, spin, sites, perturbation)


if __name__ == "__main__":
    main()
