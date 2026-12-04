"""Check the signed endpoint-axis obstruction for one and two right joins."""
from sympy import Rational, simplify, sqrt, symbols

def multiply(first, second):
    a, b, c, d = first
    e, f, g, h = second
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(quaternion):
    return quaternion[0], *(-coordinate for coordinate in quaternion[1:])


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def half_leg(tangent, axis):
    scale = 1/sqrt(1+tangent**2)
    return (scale, *(scale*tangent*value for value in axis))


def direct_half(endpoint):
    denominator = sqrt(2*(1+endpoint[0]))
    return ((1+endpoint[0])/denominator, *(value/denominator for value in endpoint[1:]))


def check_routes(x,y,z):
    first = half_leg(x, (1,0,0))
    middle = half_leg(y, (0,1,0))
    normal = half_leg(z, (0,0,1))

    two_frame = multiply(first,middle)
    two_endpoint = multiply(multiply(first,first),multiply(middle,middle))
    two_relative = multiply(direct_half(two_endpoint),conjugate(two_frame))
    assert simplify(dot(two_relative[1:],two_endpoint[1:])) == 0

    g, h = multiply(first,first), multiply(middle,middle)
    l = multiply(multiply(conjugate(middle),multiply(normal,normal)),middle)
    three_endpoint = multiply(multiply(g,h),l)
    three_frame = multiply(multiply(first,normal),middle)
    H = direct_half(three_endpoint)
    relative = multiply(H,conjugate(three_frame))
    half_sine = sqrt((1-three_endpoint[0])/2)
    triple = x*y*z/sqrt((1+x*x)*(1+y*y)*(1+z*z))
    assert simplify(three_endpoint[0]-g[0]*h[0]*l[0]) == 0
    assert simplify(three_frame[0]-dot(three_frame,three_endpoint)-2*triple) == 0
    assert simplify(dot(relative[1:],three_endpoint[1:])-2*H[0]*triple) == 0
    if x == y and (x == z or x == -z):
        assert simplify(triple**2/half_sine**2-x**4/(3+x**4)) == 0
        assert simplify(relative[0]**2-1/(1+3*x**4)) == 0

    return relative,three_endpoint


def check_skew():
    qw,qx,qy,qz=symbols("qw qx qy qz",real=True)
    q=(qw,qx,qy,qz)
    first=(0,1,0,0)
    second=(0,0,1,0)
    send_first=multiply(multiply(q,first),conjugate(q))
    send_second=multiply(multiply(q,second),conjugate(q))
    assert simplify(send_first[2]-send_second[1]-4*qw*qz) == 0


if __name__ == "__main__":
    t=symbols("t",positive=True)
    check_routes(t,t,t)
    check_routes(Rational(1,3),Rational(1,5),Rational(1,7))
    check_routes(Rational(1,3),Rational(1,5),Rational(-1,7))
    check_skew()
    print("Two-leg vanishing, three-leg axial component, both branch signs and skew observable verified.")
