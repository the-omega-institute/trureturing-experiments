"""Check the conjugate flavor branches at the same original shell input."""
import json
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
N = 2852211511


def enclose_zero():
    record = json.loads((HERE / "ch39-outer-actual-zero-exact-gauge.json").read_text())
    known = record["actual_zeros"][str(N)]["arithmetic"]
    left, right = (arb(m)*arb(2)**e for m, e in known["height_dyadics"])
    outer_left, outer_right = map(arb, ("1001884150.15625", "1001884150.1875"))
    assert outer_left < left < right < outer_right
    counts = [outer_left.zeta_nzeros(), outer_right.zeta_nzeros()]
    assert all(count.is_exact() for count in counts)
    assert counts == known["strip_counts"] == [N-1, N]

    def hardy_z(t):
        theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
        return (acb(0, theta).exp()*acb(arb(1)/2, t).zeta()).real

    assert hardy_z(left) < 0 < hardy_z(right)
    assert known["inner_hardy_signs"] == [-1, 1]
    neighbor = json.loads((HERE / "ch39-actual-zero-clock-neighbor.json").read_text())
    reference = neighbor["candidates"][0]
    assert reference["ordinal"] == N
    lo, hi = (arb(k)/neighbor["enclosing_tick_denominator"] for k in reference["height_ticks"])
    assert lo < left < right < hi
    return left.union(right), known


def adjoint(matrix):
    return matrix.conjugate().transpose()


def fold(y, identity):
    square = identity - adjoint(y)*y
    x = identity
    for _ in range(4):
        x = (x + square*x.inv())/2
    h = y*(identity+x).inv()
    return 2*h*(identity+adjoint(h)*h).inv()


def observe(flavor, matrix_fn, s, identity):
    y = matrix_fn(s)*arb(4)/(5*arb(".8616"))
    assert sum(abs(entry)**2 for entry in y.entries()) < arb(".64")
    f = fold(y, identity)
    raw_j = flavor["read"](y)[-1]
    folded_j = flavor["read"](f)[-1]
    assert raw_j.overlaps(folded_j)
    return f, folded_j


def check():
    flavor = run_path(str(HERE / "ch39-chiral-neutral-flavor-phase.py"))
    shell = flavor["geom"]
    six_edge = run_path(str(HERE / "ch39-six-edge-algebraic-quark-observables.py"))
    ctx.prec = 256
    ctx.threads = 1
    calibration_height = acb.zeta_zero(11661).imag
    assert arb("11282.45619319082459115659611507693504937") < calibration_height
    assert calibration_height < arb("11282.45619319082459115659611507693504938")
    matrix_fn = flavor["reference_matrix"]()

    height, arithmetic = enclose_zero()
    clocks = shell["phases"](height)
    difference = (clocks[724]/clocks[804]).arg()
    nano = difference * 10**9 / (2*arb.pi())
    assert arb("93.415232595477074") < nano < arb("93.415232595477076")
    _, c = flavor["singlet_at"](clocks)
    c_direct = (arb(221952)/222481).sqrt()*difference.cos()
    assert c.overlaps(c_direct)
    c6 = six_edge["geometric_factor"](shell)*difference.cos()

    m = shell["matrix"](0, clocks)
    m3 = m*m*m
    m4 = m3*m
    assert all(m3[p,p].imag.contains(0) and m4[p,p].imag.contains(0) for p in range(19))
    identity = acb_mat([[int(i==j) for j in range(3)] for i in range(3)])
    inputs = (("printed_six_faces", c, "9.72173072196e-6", "9.72173072197e-6"),
              ("six_edge_gauge_overlap", c6, "3.11530924783e-5", "3.11530924784e-5"))
    rows = {}
    for name, coordinate, lower, upper in inputs:
        beta = coordinate.acos()
        s = acb(0,beta/3).exp()
        f_plus, j_plus = observe(flavor, matrix_fn, s, identity)
        f_minus, j_minus = observe(flavor, matrix_fn, s.conjugate(), identity)
        assert all(a.overlaps(b) for a,b in zip(f_plus.conjugate().entries(), f_minus.entries()))
        assert arb(lower) < j_plus < arb(upper)
        assert -arb(upper) < j_minus < -arb(lower)
        assert (-j_plus).overlaps(j_minus)
        odd = (s**3).imag
        assert odd > 0 and odd.overlaps((1-coordinate**2).sqrt())
        rows[name] = {"coordinate": coordinate.str(19),
                      "strict_abs_J_bounds": [lower, upper],
                      "imag_s_cubed_plus": odd.str(19),
                      "J_plus": j_plus.str(19), "J_minus": j_minus.str(19)}

    return {"ordinal": N, "height": height.str(34),
            "calibration_height": calibration_height.str(42),
            "height_dyadics": arithmetic["height_dyadics"],
            "counts": arithmetic["strip_counts"], "inner_hardy_signs": [-1, 1],
            "difference_nanoturns": nano.str(21), "branches": rows,
            "shared_M0_raw_diagonal_samples": {str(p): [m3[p,p].real.str(19), m4[p,p].real.str(19)]
                                                for p in (0,6,9,11,14)}}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
