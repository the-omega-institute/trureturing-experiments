"""十二条钟边的一阶费米作用与十九站玻色作用的双高度分离不等式。"""

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly

root = Path(__file__).resolve().parent
local = run_path(str(root / "ch39-native-loop-axis-torque.py"))
source = run_path(str(root / "ch39-native-determinant-axis-response.py"))
shell = source["shell"]


def reduced_response(params):
    a, b, p, _, _, _ = params
    z = a*b + p*local["axis"]
    cosines = [arb(k)/(2*arb(259).sqrt()) for k in (32, -13, -19)]
    shifted = arb_poly([4, 1])
    factors = [shifted - 4*v*z for v in cosines]
    denominator = factors[0]*factors[1]*factors[2]
    numerator = 8*p*(4*z*shifted*sum(v*v for v in cosines)
                     + 48*z*z*cosines[0]*cosines[1]*cosines[2])
    assert all(x > 0 for x in denominator.coeffs())
    return denominator, numerator


def verify_incidence(number, params):
    a, b, p, _, _, _ = params
    c = local["axis"]
    phase = shell["phases"](acb.zeta_zero(number).imag)
    ident = acb_mat([[1, 0], [0, 1]])
    z_axis = acb_mat([[1, 0], [0, -1]])
    x_axis = acb_mat([[0, 1], [1, 0]])
    u = a*ident + acb(0, phase[724].imag)*z_axis
    v = b*ident + acb(0, phase[804].imag)*(c*z_axis + (1-c*c).sqrt()*x_axis)
    selected = [(i, j, chord, spin) for i, j, chord, spin in shell["edges"] if chord in (724, 804)]
    edge_matrix = acb_mat(24, 18)
    weights = {724: arb(2), 804: arb(3)}
    for edge, (i, j, chord, spin) in enumerate(selected):
        scale = weights[chord].sqrt()
        link = scale*spin*(u if chord == 724 else v)
        for r in range(2):
            edge_matrix[2*edge+r, 2*i+r] = -scale
            for s in range(2):
                edge_matrix[2*edge+r, 2*j+s] = link[r, s]
    lap = edge_matrix.conjugate().transpose()*edge_matrix
    denominator, _ = reduced_response(params)
    # 两个十八次首一多项式，十九个独立节点核对。
    for x in range(19):
        shifted = acb_mat(lap)
        for i in range(18):
            shifted[i, i] += x
        y = arb(x)*(x+15)/6
        expected = (x+5)**6 * 6**6 * denominator(y)**2
        ratio = shifted.det()/expected
        assert ratio.contains(1) and abs(ratio-1) < arb("1e-48")


def verify():
    source["ctx"].prec = 1792
    src, tests, targets = [], [], []
    for n in (39, 87):
        params = local["torque"](n)
        targets.append(params[-1])
        verify_incidence(n, params)
        tests.append(reduced_response(params))
        det, first, _ = source["polynomials"](n)
        src.append((det, first))

    for family, degree in ((src, 73), (tests, 4)):
        (a, da), (b, db) = family
        polynomial = -11*da*b - 25*db*a
        assert polynomial.degree() == degree
        assert all(x > 0 for x in polynomial.coeffs())
    mismatch = (11*targets[0] + 25*targets[1])/36
    assert arb(".03617023") < mismatch < arb(".03617024")
    print("任意两类非负混合的双高度最坏残差下界", mismatch.lower().str(14))


if __name__ == "__main__":
    verify()
