"""Exact coordinate, branch, and finite constants for cubic tip transport."""

from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, Rational, asin, cancel, cos, eye, pi, simplify, sin, sqrt, symbols


def verify_tip_chart():
    v = Matrix(symbols("v1:4", real=True))
    at_tip = dict.fromkeys(v, 0)
    c = 1/sqrt(2)
    a = sqrt(1-v.dot(v))
    for index, sign in ((0, 1), (2, -1), (2, 1)):
        m = sign * eye(3)[:, index]
        r = m.dot(v)
        h = c * (a-r)
        radius = sqrt(1-h**2)
        depth = pi/4-asin(h)
        transverse = c * (v-r*m)/radius
        chart = depth*m+transverse
        assert chart.jacobian(v).subs(at_tip).applyfunc(simplify) == eye(3)
        assert transverse.jacobian(v).subs(at_tip).applyfunc(simplify) == eye(3)-m*m.T

        d, y1, y2 = symbols("d y1 y2", real=True)
        free = [axis for axis in range(3) if axis != index]
        angular = y1*eye(3)[:, free[0]] + y2*eye(3)[:, free[1]]
        height_angle = pi/4-d
        normal_radius = cos(height_angle)
        inverse = normal_radius*angular/c + c*m*(
            normal_radius*sqrt(1-angular.dot(angular)/c**2)-sin(height_angle))
        assert inverse.jacobian([d,y1,y2]).subs({d:0,y1:0,y2:0}).applyfunc(simplify) == Matrix.hstack(
            m, eye(3)[:,free[0]], eye(3)[:,free[1]])


def verify_radial_generator():
    v = Matrix(symbols("v1:4", real=True))
    velocity = Matrix(symbols("dv1:4", real=True))
    height = sqrt(1-v.dot(v))
    frame = (-v.T).col_join(eye(3)-v*v.T/(1+height))
    along_axis = {v[1]:0,v[2]:0}  # Rotational equivariance covers all v.
    frame_derivative = frame.applyfunc(
        lambda value: sum(value.diff(coordinate)*rate for coordinate, rate in zip(v,velocity)))
    w = v.cross(velocity)
    skew = Matrix([[0,-w[2],w[1]],[w[2],0,-w[0]],[-w[1],w[0],0]])
    tensor = frame.T * frame_derivative + skew/(1+height)
    assert tensor.subs(along_axis).applyfunc(simplify) == Matrix.zeros(3)


def verify_branch_center():
    tip = run_path(str(Path(__file__).with_name("native-tip-induced-gap.py")))
    radius, A, B, slope, transverse = (tip[key] for key in ("R","a","b","t","z"))
    first, second, endpoint = tip["equations"](tip["classification"]["CUBIC"])
    assert first == second
    residual = Matrix([first/(-2*radius**2), endpoint/(-radius)])
    residual = residual.subs({slope:-radius**2*A, transverse:radius*B}).applyfunc(cancel)
    center = {A:Rational(1,4), B:Rational(-1,2)}
    derivative = residual.jacobian([A,B]).subs(center).subs(radius,0)
    displacement = derivative.inv()*residual.subs(center)
    bounds = [sum(map(abs,Poly(cancel(entry/radius),radius).all_coeffs())) for entry in displacement]
    assert bounds == [Rational(3461,4096), Rational(4245,4096)]
    assert max(bounds) < 2
    tip["verify_branches"]()


def verify_error_ledger():
    limit = Rational(1, 2**64)
    vertices, speed, pair = 16, 32, 2**10
    remainder, derivative = 2**10, 2**12
    intervals = 8
    generator_remainder = intervals*(remainder*vertices**2*pair + derivative*vertices*pair*speed)
    assert generator_remainder < 2**36
    assert intervals*(vertices*speed/2 + remainder*vertices**2*speed*limit) < 2**14
    linear_pair = intervals*Rational(1,2)*(vertices+speed)*pair
    assert linear_pair+generator_remainder*limit < 2**21
    assert generator_remainder + 2*2**14*2**21*limit < 2**38

    chord_deviation, paired_deviation = 2**18, 2**24
    area_remainder = intervals*(paired_deviation*speed + chord_deviation*pair
                                + chord_deviation*paired_deviation*limit)
    assert area_remainder < 2**40
    assert 2*(2**38+2**40) + 8*2**21 < 2**44
    assert 4*(16+5*64*4*2**10*limit**3) < 2**10
    assert 10*2**10 + 10*64*2**10*limit**2 < 2**15
    assert 2*2**15 + 4*320*2**8 < 2**21
    assert 2**32+2**38+2**40+2**31+2**16 < 2**50
    assert 2**50 * 67 * limit < Rational(1,2)
    assert Rational(1,2) / 8**4 == Rational(1,2**13)


if __name__ == "__main__":
    verify_tip_chart()
    verify_radial_generator()
    verify_branch_center()
    verify_error_ledger()
    print("Verified the tip chart, cubic center residuals, and finite transport error constants.")
