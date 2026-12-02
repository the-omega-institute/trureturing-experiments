#!/usr/bin/env python3
"""Classify the natural two-prime rank-two CKM source over all real heights."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "ch39-integer-prime-clock-ckm.py"
SOURCE_HASH = "1b0f2102c72fe5adaba4a4cdd3a8a1120049d9dd114b66bfa4d56024bb21e61d"
SCALE = 10**16


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def decimal(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def bounds(value, scale=SCALE):
    scaled = value * scale
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def f(a, b, z, c):
    """Squared td/ud ratio for tan(theta12), tan(theta23), sin(theta13), cos(delta)."""
    return ((a*b-z*c)**2 + z*z*(1-c*c)) / ((1+b*b)*(1-z*z))


def column_squares(a, b, z, c):
    td = f(a, b, z, c)
    cd = (a*a + b*b*z*z + 2*a*b*z*c) / ((1+b*b)*(1-z*z))
    return dict(u=arb(1), c=cd, t=td)


def certify_derivatives(a, b, z, c):
    """Check signs of f, g and f/(f+g) over the entire transformed box."""
    f_num = a*a*b*b + z*z - 2*a*b*z*c
    f_a = a*b*b - b*z*c
    f_b = b*(a*a-z*z) - a*z*c*(1-b*b)
    f_z = (z-a*b*c)*(1-z*z) + z*f_num
    g_b = -f_b
    w = z/a
    h_w = w*(1-b*b) - b*c*(1-w*w)
    h_b = b*(1-w*w) - w*c*(1-b*b)
    require(0 < c and c < 1 and 0 < z and z < 1 and 0 < a and 0 < b,
            "positive monotone trigonometric coordinates and denominators")
    require(f_a > 0 and f_b > 0 and f_z < 0 and g_b < 0 and h_w < 0 and h_b > 0,
            "strict signs for f, g and the light-column fraction")


def extrema(order, axes, signs):
    sign = tuple(signs[order[0]+order[2]])
    lo = [axis[i < 0] for axis, i in zip(axes, sign, strict=True)]
    hi = [axis[i > 0] for axis, i in zip(axes, sign, strict=True)]
    first, _, last = order
    left, right = column_squares(*lo), column_squares(*hi)
    return left[first]/left[last], right[first]/right[last]


def prime_pairs(lo, hi):
    if hi < max(lo, 6):
        return []
    primes = bytearray(b"\x01") * (hi//2 + 1)
    primes[:2] = b"\x00\x00"
    for p in range(2, isqrt(len(primes)-1) + 1):
        if primes[p]:
            primes[p*p::p] = b"\x00" * ((len(primes)-1-p*p)//p + 1)
    return sorted((p, q) for p in range(2, isqrt(hi) + 1) if primes[p]
                  for q in range(max(p+1, -(-lo//p)), hi//p + 1) if primes[q])


def solve_a(t, b, z, c):
    m = t*(1+b*b)
    return (z*c + (m*(1-z*z)-z*z*(1-c*c)).sqrt())/b


def solve_z(t, a, b, c):
    m = t*(1+b*b)
    ab = a*b
    return (ab*c - ((ab*c)**2-(1+m)*(ab*ab-m)).sqrt())/(1+m)


def slice_endpoints(t, axes):
    (a0, a1), (b0, b1), (z0, z1), (c0, c1) = axes
    lower = f(a0, b0, z0, c1)
    upper = f(a0, b1, z0, c0)
    require((t < lower or t > lower) and (t < upper or t > upper),
            "lower corner branch separated")
    if t < lower:
        first = a0, solve_z(t, a0, b0, c1)
    elif t > upper:
        first = solve_a(t, b1, z0, c0), z0
    else:
        first = a0, z0

    lower = f(a1, b0, z1, c1)
    upper = f(a1, b1, z1, c0)
    require((t < lower or t > lower) and (t < upper or t > upper),
            "upper corner branch separated")
    if t > upper:
        last = a1, solve_z(t, a1, b1, c0)
    elif t < lower:
        last = solve_a(t, b0, z1, c1), z1
    else:
        last = a1, z1
    return [((a*a+z*z)/(1-z*z)-t) for a, z in (first, last)]


def candidate_arc(p, q, axes):
    n = p*q
    low, high = slice_endpoints(arb(1)/n, axes)
    base = arb(p+q)/n
    factor = arb(n).sqrt()/2
    c_lo, c_hi = factor*(low-base), factor*(high-base)
    require(c_lo < c_hi, f"ordered cosine range at {(p, q)}")
    if c_lo > 1 or c_hi < -1:
        return None
    require(c_lo < 1 and c_hi > -1, f"strict cosine overlap at {(p, q)}")
    clipped_lo = arb(-1) if c_lo < -1 else c_lo
    clipped_hi = arb(1) if c_hi > 1 else c_hi
    require(clipped_lo < clipped_hi, f"positive angular measure at {(p, q)}")
    return {
        "pair": [p, q], "product": n,
        "unclipped_cosine_endpoints": [bounds(c_lo), bounds(c_hi)],
        "cosine_endpoints": [bounds(clipped_lo), bounds(clipped_hi)],
        "principal_radian_endpoints": [bounds(clipped_hi.acos()), bounds(clipped_lo.acos())],
        "zero_ordinate_density_endpoints": bounds((clipped_lo.acos()-clipped_hi.acos())/arb.pi()),
    }


def adj(matrix):
    return matrix.conjugate().transpose()


def close(matrix, label):
    require(all(entry.contains(0) and abs(entry) < decimal("1e-38")
                for entry in matrix.entries()), label)


def verify_witness(angles, rho, p, q, matrix):
    """Choose interior theta12, theta23, theta13 and invert for delta and height."""
    theta12, theta23, theta13 = [decimal((Fraction(lo)+Fraction(hi))/2)
                                 for lo, hi in angles[:3]]
    a, b, z = theta12.tan(), theta23.tan(), theta13.sin()
    n = p*q
    t = arb(1)/n
    c = (a*a*b*b+z*z-t*(1+b*b)*(1-z*z))/(2*a*b*z)
    delta = c.acos()
    lo, hi = map(decimal, angles[3])
    require(lo < delta and delta < hi, "witness delta strictly inside the input box")
    y2 = (a*a+z*z)/(1-z*z)-t
    phase_cos = (y2-arb(p+q)/n)*arb(n).sqrt()/2
    require(-1 < phase_cos and phase_cos < 1, "witness relative phase is interior")
    phi = phase_cos.acos()
    height = phi / (arb(q)/p).log()
    require(height > 0, "positive real height")
    alpha, beta = [(acb(-arb(1)/2, -height) * arb(r).log()).exp() for r in (p, q)]
    # Source rows are (2,1,0) in physical order u,c,t.
    s = acb_mat([[alpha**i, beta**i] for i in (2, 1, 0)])
    v, _, target = matrix((theta12, theta23, theta13, delta, rho))
    target = acb_mat(target)
    light = [-1, (alpha+beta).conjugate(), -(alpha*beta).conjugate()]
    phases = [light[i]/v[i][0] for i in range(3)]
    phases = [r/abs(r) for r in phases]
    d = acb_mat([[phases[i] if i == j else acb(0) for j in range(3)] for i in range(3)])
    target = d*target*adj(d)
    left_inverse = (adj(s)*s).inv()*adj(s)
    kernel = left_inverse*target*adj(left_inverse)
    close(kernel-adj(kernel), "Hermitian kernel")
    require(kernel[0, 0].real > 0 and kernel.det().real > 0, "positive Sylvester minors")
    h = s*kernel*adj(s)
    close(h-target, "matrix reconstructed by the left inverse")
    trace = h.trace().real
    determinant = (trace**2-(h*h).trace().real)/2
    gap = (trace**2-4*determinant).sqrt()
    high = (trace+gap)/2
    low = determinant/high
    ph = (h*h-h*low)/(high*gap)
    pl = (h*high-h*h)/(low*gap)
    s13 = ph[0, 0].real.sqrt()
    s12 = (pl[0, 0].real/(1-s13*s13)).sqrt()
    s23 = (ph[1, 1].real/(1-s13*s13)).sqrt()
    c12, c23 = ((1-s*s).sqrt() for s in (s12, s23))
    j = (h[0, 1]*h[1, 2]*h[2, 0]).imag/(determinant*gap)
    cd2 = 1-ph[1, 1].real-pl[1, 1].real
    cp_x = (cd2-(s12*c23)**2-(c12*s23*s13)**2)/2
    cp_y = j/(1-s13*s13)
    back = [s12.asin(), s23.asin(), s13.asin(), acb(cp_x, cp_y).arg(), low/high]
    expected = [theta12, theta23, theta13, delta, rho]
    require(all((x-y).contains(0) and abs(x-y) < decimal("1e-38")
                for x, y in zip(back, expected, strict=True)), "complete signed CKM and mass readout")
    return {
        "pair": [p, q], "height": bounds(height), "phase": bounds(phi),
        "readout": dict(zip(("theta12", "theta23", "theta13", "delta", "rho"),
                            map(bounds, back), strict=True)),
        "spectrum": [bounds(low), bounds(high)],
        "J": bounds(j),
        "kernel": [[[bounds(kernel[i, j].real), bounds(kernel[i, j].imag)]
                    for j in range(2)] for i in range(2)],
        "kernel_determinant": bounds(kernel.det().real),
    }


def classify():
    require(sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_HASH, "pinned 658fc331 angle table")
    box = run_path(str(SOURCE))["BOX"]
    a, b, z, delta = [tuple(map(decimal, band)) for band in box[:4]]
    axes = (tuple(x.tan() for x in a), tuple(x.tan() for x in b),
            tuple(x.sin() for x in z), tuple(x.cos() for x in delta[::-1]))
    certify_derivatives(*(lo.union(hi) for lo, hi in axes))
    # For f=td/ud squared, g=cd/ud squared, h=f/(f+g):
    # f: (+,+,-,-), g: (+,-,+,+), h: (+,+,-,-) in (a,b,z,c).
    signs = dict(ut=(-1,-1,1,1), uc=(-1,1,-1,-1), ct=(-1,-1,1,1),
                 tu=(1,1,-1,-1), cu=(1,-1,1,1), tc=(1,1,-1,-1))
    windows, arcs = {}, []
    for order in permutations("uct"):
        name = "".join(order)
        lo, hi = extrema(order, axes, signs)
        lo_floor, hi_floor = (x.floor().unique_fmpz() for x in (lo, hi))
        require(lo_floor is not None and hi_floor is not None, f"integer separation for {name}")
        lo_floor, hi_floor = int(lo_floor), int(hi_floor)
        # An ambiguous exact integer would not certify both adjacent endpoints.
        require(lo_floor < lo and lo < lo_floor+1 and hi_floor < hi and hi < hi_floor+1,
                f"strict endpoint certification for {name}")
        pairs = prime_pairs(lo_floor+1, hi_floor)
        outer = [bounds(lo)[0], bounds(hi)[1]]
        require(arb(outer[0])/SCALE < lo and hi < arb(outer[1])/SCALE,
                f"strict rational product window for {name}")
        case = {"rational_product_window": outer,
                "integers": [lo_floor+1, hi_floor],
                "prime_pairs_in_window": len(pairs)}
        if name == "uct":
            arcs = [arc for p, q in pairs if (arc := candidate_arc(p, q, axes)) is not None]
            case["phase_rejections"] = len(pairs)-len(arcs)
        elif name == "cut":
            a_box, b_box, z_box, c_box = [x.union(y) for x, y in axes]
            g = column_squares(a_box, b_box, z_box, c_box)["c"]
            cap = 1/arb(2).sqrt()+1/arb(3).sqrt()
            require(1/g.sqrt() > cap, "middle u exceeds the triangle upper bound")
            case["phase_rejections"] = len(pairs)
        else:
            require(not pairs, f"empty product window for {name}")
            case["phase_rejections"] = 0
        case["feasible"] = case["prime_pairs_in_window"]-case["phase_rejections"]
        windows[name] = case
    exceptional_cap = 1/arb(2).sqrt()+1/arb(5).sqrt()
    require(exceptional_cap < 2 and 1/arb(2).sqrt()+1/arb(7).sqrt() > 1
            and 1/arb(2).sqrt()+1/arb(11).sqrt() > 1
            and 1/arb(2).sqrt()+1/arb(13).sqrt() < 1
            and 1/arb(3).sqrt()+1/arb(5).sqrt() > 1
            and 1/arb(3).sqrt()+1/arb(7).sqrt() < 1
            and 1/arb(5).sqrt()+1/arb(7).sqrt() < 1, "all triangle caps above one")
    require(exceptional_cap > 1 and 1/arb(2).sqrt()+1/arb(3).sqrt() > 1,
            "remaining two triangle caps above one")
    return box, windows, arcs


def plot_arcs(arcs, path):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams.update({"svg.hashsalt": "ch39-coherent-prime-ckm", "font.size": 10})
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(figsize=(7.6, 4.3), layout="constrained")
    colors = dict(zip((17, 19, 23, 29, 31),
                      ("#315492", "#275c56", "#795016", "#a13f52", "#62488e"), strict=True))
    for arc in arcs:
        p, _ = arc["pair"]
        (left, _), (_, right) = arc["principal_radian_endpoints"]
        axes.vlines(arc["product"], left/SCALE, right/SCALE, color=colors[p], linewidth=1.6)
    for p, color in colors.items():
        axes.plot([], [], color=color, label=f"$p={p}$", linewidth=2)
    axes.set(xlim=(11820, 13060), ylim=(-0.035, 2.24), xlabel="Prime product $pq$",
             ylabel="Principal relative phase (rad)", title="35 feasible phase arcs in the 1 TeV CKM box")
    axes.legend(loc="upper center", ncols=5, frameon=False)
    axes.grid(axis="y", color="#e1e4e8")
    axes.set_axisbelow(True)
    axes.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, metadata={"Date": None})
    plt.close(fig)
    if path.suffix.lower() == ".svg":
        path.write_text("".join(line.rstrip()+"\n" for line in path.read_text().splitlines()),
                        encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path, help="write the principal phase-arc plot")
    args = parser.parse_args()
    ctx.prec = 192
    box, windows, arcs = classify()
    result = {"scale": SCALE, "row_order": "unit,middle,product", "box": box,
              "windows": windows, "feasible_pairs": arcs, "unresolved": []}
    matrix = run_path(str(ROOT / "ch39-two-prime-schur-ckm.py"))["matrix"]
    result["witness"] = verify_witness(box[:4], decimal("0.0004"), 19, 653, matrix)
    if args.figure:
        plot_arcs(arcs, args.figure)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
