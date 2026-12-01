"""All-amplitude sparse six-site descent with an exactly fixed Wilson matrix.

Run with python3 -B. Requires python-flint and the sibling source scripts
from experiment revision 094757d102fa9130d1137483e5f1458e29a17e38.
The only authority for positivity is the complex ball Sylvester test.
"""
from hashlib import sha1
from itertools import combinations
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, acb_mat, arb, ctx
import numpy as np


FOLDER = Path(__file__).resolve().parent
SOURCE_BLOBS = {
    "ch39-shell-gw-quartic-spectral-action.py": "da26b5f843a197a5351438fdae9d43585be8e716",
    "ch39-shell-gw-higgs-low-band.py": "8e99a40198b4ad78ca1c68b4f387d5b5f81b6d5d",
    "ch39-shell-gw-local-yukawa.py": "86d140a1517fa183b63f407210affd3cdf99fd3a",
    "ch39-shell-gw-selected-zero.py": "e9992044bf470c15d4d433be75fd738d4556def8",
    "ch39-shell-gw-charge-conjugation.py": "97d7ed83c86e0e71d56ee7754754f39284ab8621",
    "ch39-shell-gw-symmetric-links.py": "c57ecc90e9a653842dc628d2151cd6649425ec46",
    "ch39-shell-gw-rh-flavor.py": "9d366f74d9de9475df0dbe5ea8f0040450d1b66e",
    "ch39-shell-gw-chiral-pair.py": "1669f5d4dfe14ddf3b99c6c1aca1f462fa41111e",
    "ch39-shell-gw-face-flux.py": "8d4c91d5480bacf17c2997716a4adea48b1249ac",
    "ch39-shell-local-octahedral-chirality.py": "c6f04e5cca2a10b2a5841a7055a1c7c1d5769832",
    "ch39-shell-berry-rh-matching.py": "a15dece67a58f0b819453b8542569e9ea77babca",
    "ch39-shell-rh-arc-laplacian.py": "a754b8de3c8bc785af38fab86cac690bb254bbc5",
    "ch39-shell-rh-parent-threshold.py": "4606747f3141394709053ed258d3e8a4acec13d1",
    "ch39-shell-gw-sextic-spectral-mode.py": "b711db25445a7ed50bd53939d56ed921b9691a65",
}

# Exact integer numerators, divided by 4096. Each consecutive 18
# coefficients correspond to one station in the ordered pair.
DYADICS = {
    (0, 1): (
        7240, 16524, -601, 2446, -171, -776, 2045, 1703, -1980,
        -1991, 2814, -1242, 505, -4, -81, -521, 2076, -3151,
        -8065, 5335, -266, -2250, 253, 106, 2294, -2473, 1595,
        -371, -1599, -19932, -1384, -2828, 1508, -3603, -2618, 2315,
    ),
    (0, 2): (
        -12074, 22614, 943, -145, -272, 642, -1377, 279, 822,
        -985, -29433, -5512, 3359, 1833, 1374, -1105, 55832, -2777,
        -9819, 3427, 3960, 457, -796, 1442, 1087, 484, 30,
        161, -3270, -21004, 1382, 760, 850, -468, 9487, 13975,
    ),
    (0, 3): (
        -16573, -18890, 1716, 469, 499, -40, -870, -552, 289,
        -204, -17537, -10470, 831, 763, 235, 65, 24475, 19726,
        -28227, -12829, -1308, -1401, 437, 350, 792, 749, -684,
        -248, 23888, -5079, -774, -1215, -418, -667, 7957, 21527,
    ),
    (0, 4): (
        -3270, -21004, 1382, 760, 850, -468, 3960, 457, 796,
        -1442, 9487, 13975, 1087, 484, -30, -161, -9819, 3427,
        -29433, -5512, 3359, 1833, 1374, -1105, 943, -145, 272,
        -642, 55832, -2777, -1377, 279, -822, 985, -12074, 22614,
    ),
    (0, 5): (
        -3630, -642, 76, 121, 99, -697, 1437, 0, 2191,
        -794, -2663, 4174, -237, 210, 299, 105, 11360, 1534,
        -712, 3557, -29, 66, 45, -1074, 220, -68, 1204,
        -423, -4857, -5862, -276, 362, 165, 419, 1009, -2255,
    ),
    (1, 2): (
        1009, -2255, 220, -68, -1204, 423, -276, 362, -165,
        -419, -712, 3557, -29, 66, 45, -1074, -4857, -5862,
        11360, 1534, 1437, 0, -2191, 794, -237, 210, -299,
        -105, -3630, -642, 76, 121, 99, -697, -2663, 4174,
    ),
    (1, 3): (
        -8881, -6707, -172, 28, -120, 358, -310, -97, -385,
        -85, 10329, 33133, -1643, -856, 1546, -830, 18845, -6134,
        -22244, 5145, -874, 279, -393, 1056, 3309, -386, 2072,
        438, 15907, 9748, 57, -114, 718, -91, 7659, -13572,
    ),
    (1, 4): (
        23888, -5079, -774, -1215, -418, -667, -1308, -1401, -437,
        -350, 7957, 21527, 792, 749, 684, 248, -28227, -12829,
        -17537, -10470, 831, 763, 235, 65, 1716, 469, -499,
        40, 24475, 19726, -870, -552, -289, 204, -16573, -18890,
    ),
    (1, 5): (
        15907, 9748, 57, -114, 718, -91, -874, 279, 393,
        -1056, 7659, -13572, 3309, -386, -2072, -438, -22244, 5145,
        10329, 33133, -1643, -856, 1546, -830, -172, 28, 120,
        -358, 18845, -6134, -310, -97, 385, 85, -8881, -6707,
    ),
    (2, 3): (
        2076, -3151, 2045, 1703, 1980, 1991, 505, -4, 81,
        521, 7240, 16524, -601, 2446, -171, -776, 2814, -1242,
        -2618, 2315, 2294, -2473, -1595, 371, -1384, -2828, -1508,
        3603, -8065, 5335, -266, -2250, 253, 106, -1599, -19932,
    ),
    (2, 4): (
        55832, -2777, -1377, 279, -822, 985, 3359, 1833, -1374,
        1105, -12074, 22614, 943, -145, -272, 642, -29433, -5512,
        9487, 13975, 1087, 484, -30, -161, 1382, 760, -850,
        468, -9819, 3427, 3960, 457, -796, 1442, -3270, -21004,
    ),
    (2, 5): (
        24475, 19726, -870, -552, -289, 204, 831, 763, -235,
        -65, -16573, -18890, 1716, 469, 499, -40, -17537, -10470,
        7957, 21527, 792, 749, 684, 248, -774, -1215, 418,
        667, -28227, -12829, -1308, -1401, 437, 350, 23888, -5079,
    ),
    (3, 4): (
        -4857, -5862, -276, 362, 165, 419, -29, 66, -45,
        1074, 1009, -2255, 220, -68, -1204, 423, -712, 3557,
        -2663, 4174, -237, 210, 299, 105, 76, 121, -99,
        697, 11360, 1534, 1437, 0, -2191, 794, -3630, -642,
    ),
    (3, 5): (
        18845, -6134, -310, -97, 385, 85, -1643, -856, -1546,
        830, -8881, -6707, -172, 28, -120, 358, 10329, 33133,
        7659, -13572, 3309, -386, -2072, -438, 57, -114, -718,
        91, -22244, 5145, -874, 279, -393, 1056, 15907, 9748,
    ),
    (4, 5): (
        2814, -1242, 505, -4, -81, -521, -601, 2446, 171,
        776, 2076, -3151, 2045, 1703, 1980, 1991, 7240, 16524,
        -1599, -19932, -1384, -2828, 1508, -3603, -266, -2250, -253,
        -106, -2618, 2315, 2294, -2473, -1595, 371, -8065, 5335,
    ),
}


def adj(matrix):
    return matrix.conjugate().transpose()


def eye(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def sub(matrix, rows, cols):
    return acb_mat([[matrix[i, j] for j in cols] for i in rows])


def zero_enclosure(matrix):
    assert all(z.contains(0) for z in matrix.entries())


def certify_pd(matrix):
    # The exact input is Hermitian by construction; each ball determinant
    # encloses its exact real leading principal minor.
    n = matrix.nrows()
    assert n == matrix.ncols()
    zero_enclosure(matrix - adj(matrix))
    for k in range(1, n + 1):
        minor = sub(matrix, range(k), range(k)).det()
        assert minor.real > 0 and minor.imag.contains(0), (n, k, minor)
    return n


def verify_source():
    for name, expected in SOURCE_BLOBS.items():
        data = (FOLDER / name).read_bytes()
        header = ("blob " + str(len(data))).encode() + bytes([0])
        assert sha1(header + data).hexdigest() == expected, name


def kron(left, right):
    return acb_mat([
        [left[i, j] * right[r, s]
         for j in range(left.ncols()) for s in range(right.ncols())]
        for i in range(left.nrows()) for r in range(right.nrows())
    ])


def multiplier_basis():
    basis = []
    for a in range(3):
        for b in range(a, 3):
            h = acb_mat(3, 3)
            h[a, b] = h[b, a] = 1
            basis.extend((kron(h, eye(3)), kron(eye(3), h.transpose())))
            if a != b:
                h = acb_mat(3, 3)
                h[a, b], h[b, a] = acb(0, 1), acb(0, -1)
                basis.extend((kron(h, eye(3)), kron(eye(3), h.transpose())))
    assert len(basis) == 18
    return basis


def separator(pair, basis):
    coefficients = DYADICS[pair]
    assert len(coefficients) == 36
    blocks = [
        sum((num * h for num, h in zip(
            coefficients[18*t:18*(t+1)], basis, strict=True
        )), acb_mat(9, 9)) / 4096
        for t in range(2)
    ]
    b = acb_mat([
        [blocks[i//9][i%9, j%9] if i//9 == j//9 else 0
         for j in range(18)] for i in range(18)
    ])
    f = eye(18) - acb(0, 1) * b
    f_adj = adj(f)
    return acb_mat([
        [f[i, j-18]/2 if i < 18 <= j else
         f_adj[i-18, j]/2 if j < 18 <= i else 0
         for j in range(36)] for i in range(36)
    ])


def powers(matrix):
    out = [eye(18)]
    for _ in range(4):
        out.append(out[-1]*matrix)
    return out


def operators(lib):
    a, b = lib["hops"]()
    c = -b
    # Exact Hermiticity follows from the transport/reversal formulas.
    zero_enclosure(a-adj(a))
    zero_enclosure(c-adj(c))
    yuk = lib["m"]["yuk"]
    left, right = yuk["zero_basis"](1), yuk["zero_basis"](-1)
    for frame in (left, right):
        zero_enclosure(adj(frame)*frame-eye(3))
    aa, cc = powers(a), powers(c)
    indices = [(3*i+r, 3*i+s)
               for i in range(6) for r in range(3) for s in range(3)]
    q = acb_mat([
        [6*sum(aa[4-k][r,u]*cc[k][v,s] for k in range(5))
         - 48*sum(aa[2-k][r,u]*cc[k][v,s] for k in range(3))
         for u,v in indices] for r,s in indices
    ])
    j = acb_mat([
        [6*a[r,u]*c[v,s] for u,v in indices] for r,s in indices
    ])
    # vec Z, with Z = sum phi_i L_i^T X_i^T R_i.
    z = acb_mat([
        [lib["phases"][u//3]*left[v,i]*right[u,k] for u,v in indices]
        for i in range(3) for k in range(3)
    ])
    return a, b, q, j, z, indices


def site_indices(sites):
    return [j for i in sites for j in range(9*i, 9*i+9)]


def pair_data(q, j, z, pair):
    s = site_indices(pair)
    e = site_indices(i for i in range(6) if i not in pair)
    readout = sub(z, range(9), e)
    gram = readout*adj(readout)
    minors = certify_pd(gram)
    p = eye(len(e)) - adj(readout)*gram.solve(readout)
    zero_enclosure(readout*p)
    zero_enclosure(p-adj(p))
    zero_enclosure(p*p-p)
    pq, pj = p*sub(q,e,s), p*sub(j,e,s)
    m = acb_mat([[pq[i,k] if k < 18 else pj[i,k-18]
                  for k in range(36)] for i in range(36)])
    return s, e, p, readout, m, minors


def norm(column):
    return (adj(column)*column)[0, 0].real.sqrt()


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def trace_derivative(d, variation, power):
    value, derivative = eye(d.nrows()), acb_mat(d.nrows(),d.ncols())
    for _ in range(power):
        derivative = derivative*d + value*variation
        value = value*d
    result = trace(derivative)
    assert result.imag.contains(0)
    return result.real


def control(lib,a,b,q,j,z,indices,occupied):
    pair = (0,1)
    s,e,p,readout,m,_ = pair_data(q,j,z,pair)
    blocks = [
        acb_mat([[acb(7+i+2*r-k, 3*r+2*k-i)/3
                  for k in range(3)] for r in range(3)])
        if i in occupied else acb_mat(3,3) for i in range(6)
    ]
    full_x = lib["diagonal"](blocks)
    cubic = full_x*adj(full_x)*full_x
    x = acb_mat([[full_x[indices[i][0],indices[i][1]]] for i in s])
    y = acb_mat([[cubic[indices[i][0],indices[i][1]]] for i in s])
    assert norm(x) > 1
    w = acb_mat([[v] for v in x.entries()+y.entries()])
    t = separator(pair,multiplier_basis())
    quartic = trace((adj(full_x)*full_x)**2).real
    assert quartic > 0
    assert (adj(w)*t*w)[0,0].real.overlaps(quartic)
    f = m*w
    f_norm = norm(f)
    assert f_norm > norm(x)/256
    eta = -f/f_norm
    zero_enclosure(readout*eta)
    assert norm(eta).contains(1)
    by_index = dict(zip(e,eta.entries(),strict=True))
    dx = lib["diagonal"]([
        acb_mat([[by_index.get(9*i+3*r+k,0) for k in range(3)]
                  for r in range(3)]) for i in range(6)
    ])
    d = lib["full"](a,b,full_x)
    variation = lib["full"](acb_mat(18,18),acb_mat(18,18),dx)
    # Independent derivative of the original trace polynomial.
    assert trace_derivative(d,variation,2).contains(0)
    slope = trace_derivative(d,variation,6)-12*trace_derivative(d,variation,4)
    assert slope.overlaps(-2*f_norm)
    assert slope < -norm(x)/128
    print("control support", occupied, "| norm", norm(x).str(12),
          "| direct slope/norm", (slope/norm(x)).str(12), flush=True)


def main():
    verify_source()
    ctx.prec = 320
    ctx.threads = 1
    lib = run_path(str(FOLDER/"ch39-shell-gw-quartic-spectral-action.py"))
    # The source initializes phases/hops at 288 bits and some precomputed
    # transport entries at 240 bits; their ball radii are retained.
    ctx.prec = 320
    zero = acb.zeta_zero(43)
    lo = arb("129.57870419995605098576803390617997360864095")
    hi = arb("129.57870419995605098576803390617997360864096")
    assert zero.real == arb(1)/2 and lo < zero.imag < hi
    assert [int(v.zeta_nzeros().unique_fmpz()) for v in (lo,hi)] == [42,43]
    assert lib["h"].overlaps(zero.imag)
    print("python-flint", flint.__version__, "| bits", ctx.prec,
          "| actual zero 43, endpoint counts 42,43", flush=True)
    a,b,q,j,z,indices = operators(lib)
    basis = multiplier_basis()
    pairs = list(combinations(range(6),2))
    assert list(DYADICS) == pairs
    minors = [0,0]
    numerical_min = float("inf")
    for pair in pairs:
        _,_,_,_,m,count = pair_data(q,j,z,pair)
        minors[0] += count
        unshifted = 1024*adj(m)*m-separator(pair,basis)
        shifted = unshifted-eye(36)/64
        minors[1] += certify_pd(shifted)
        # Float eigensolver is diagnostic only.
        numeric = np.array([[complex(unshifted[i,k]) for k in range(36)]
                            for i in range(36)])
        approx = float(np.linalg.eigvalsh(numeric)[0])
        numerical_min = min(numerical_min,approx)
        print("pair",pair,"| 9+36 positive ball minors | approximate unshifted min",
              f"{approx:.9g}",flush=True)
    assert minors == [135,540]
    print("positive leading minors",minors,"| numerical minimum",
          f"{numerical_min:.9g}",flush=True)
    control(lib,a,b,q,j,z,indices,(0,))
    control(lib,a,b,q,j,z,indices,(0,1))
    print("CERTIFIED: all 15 pairs; ||projected half-gradient|| > ||X||F/256;"
          " unit slope < -||X||F/128 for all real mu and nonzero support <= 2.",
          flush=True)


if __name__ == "__main__":
    main()
