"""Differentiate the normalized square independently in the eigenvalue chart."""

from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / ".sympy-deps"))
import sympy as s


def normalized_row(row, eta, b, q, t):
    # Evaluate at z=0 after differentiating only in b, q, T.
    p = 1-q
    u = v = p-2*b
    if row == 2:
        v, t = (1-eta)*v, (1-eta)*t
    else:
        e = (-1)**row
        exchange = eta*(p-q)/2
        move = eta*(v-e*t)/2
        p, q = p-exchange, q+exchange
        u, v, t = (1-eta)*u, v-move, t+e*move
    radius2 = (u*u+v*v)/2
    norm = p*p+radius2+q*q+t*t/2
    return s.Matrix([(p-s.sqrt(radius2))**2/(2*norm),
                     (q*q+t*t/2)/norm, 2*q*t/norm])


def main():
    eta, b, q, t = s.symbols("eta b q t", real=True)
    pure = {b: 0, q: 0, t: 0}
    third = s.Rational(3, 16)

    def jet(value, size):
        return s.series(value, eta, 0, size).removeO().expand()

    leading = {}
    for row in range(3):
        reference = normalized_row(row, eta, b, q, t)
        raw = reference.jacobian([b, q, t])
        value = reference.subs(pure).applyfunc(lambda x: jet(x, 3).coeff(eta, 2))
        if row == 2:
            assert tuple(value) == (s.Rational(1, 16), 0, 0)
        else:
            e = (-1)**row
            assert tuple(value) == (s.Rational(1, 64), third, s.Rational(e, 4))
            jac = raw.subs(pure)
            assert jet(jac[0, 0], 2) == eta/4
            assert jet(jac[0, 1], 3) == eta**2/16
            assert jet(jac[0, 2], 3) == -e*eta**2/32
            assert jac[1:, :].applyfunc(lambda x: jet(x, 2)) == eta*s.Matrix([
                [0, s.Rational(1, 2), s.Rational(e, 4)],
                [0, s.Rational(e, 2), s.Rational(1, 2)],
            ])
        leading[str(row)] = list(map(str, value))
    centers = {}
    for e in (1, -1):
        previous_side = {b: eta**2/64, q: third*eta**2, t: e*eta**2/4}
        jac = raw.subs(previous_side, simultaneous=True)
        assert jet(jac[0, 0], 2) == eta/2
        assert jet(jac[0, 1], 3) == jet(jac[0, 2], 3) == 0
        expected = s.Matrix([[0, third, s.Rational(e, 8)], [0, s.Rational(e, 4), third]])
        assert jac[1:, :].applyfunc(lambda x: jet(x, 3)) == eta**2*expected
        centers[str(e)] = [list(map(str, expected.row(i))) for i in range(2)]
    report = json.loads((HERE / "jets" / "stdout").read_bytes())
    for sign in (1, -1):
        vector = s.Matrix([0, 0, s.Rational(sign, 2)])
        for i in range(35):
            e = sign*(-1)**i
            side = s.Matrix([[s.Rational(1, 4), s.Rational(1, 16), s.Rational(-e, 32)],
                             [0, s.Rational(1, 2), s.Rational(e, 4)],
                             [0, s.Rational(e, 2), s.Rational(1, 2)]])
            vector = side * vector
            expected = report["independent_transport"][str(sign)]["after_each_side"][i]
            assert list(map(str, vector)) == expected
    print(json.dumps(dict(sympy=s.__version__, one_row_eta2_masses=leading,
                          center_minus_jacobian_eta2=centers, matching_transport_steps_per_orientation=35),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
