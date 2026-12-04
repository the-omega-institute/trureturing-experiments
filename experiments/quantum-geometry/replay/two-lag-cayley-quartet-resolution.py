"""Check the equal and fourth-weight quartet defects and the raw chart differential."""
from sympy import I, Matrix, Rational, simplify, symbols


def verify_quartet():
    alpha, gamma = symbols("alpha gamma", real=True)
    base = gamma**2+Rational(1,4)+alpha**2
    product = base**2-alpha**2
    q = gamma**2+Rational(1,4)-alpha**2
    tau = 4*alpha*gamma*q/(q**2-4*alpha**2*gamma**2)
    numerator_cosine = base-Rational(1,2)
    for ratio in (0,tau):
        a = (base*numerator_cosine+ratio*alpha*gamma)/product
        b = ((base**2+alpha**2)*(numerator_cosine**2-gamma**2)
             +4*ratio*alpha*base*numerator_cosine*gamma)/product**2
        expected = 2*(1+ratio**2)*alpha**2*gamma**2/product**2
        assert simplify(2*a*a-1-b-expected) == 0
    derivative = 4*alpha*gamma**2*(base**2-4*alpha**2*base+alpha**2)/product**3
    assert simplify((2*alpha**2*gamma**2/product**2).diff(alpha)-derivative) == 0

    for displacement,height in (
        (Rational(3,14),Rational(2)), (Rational(1,10),Rational(50)), (Rational(1,100),Rational(201)),
    ):
        points = [Rational(1,2)+a*displacement+I*b*height for a in (-1,1) for b in (-1,1)]
        for fourth in (False,True):
            raw = [
                simplify(sum(((z*(1-z))**-2 if fourth else 1)*((z-1)/z)**lag for z in points))
                for lag in range(3)
            ]
            assert all(moment.is_Rational for moment in raw)
            h, first, second = raw
            A, B = first/h, second/h
            g = 2*A*A-1-B
            assert h > 0 and 0 < g < A < 1
            radius = 2*g/(4*A+1+((4*A+1)**2-8*g)**Rational(1,2))
            assert simplify(2*(A-radius)**2-1-(B+radius)) == 0
    print("Exact symbolic defect and three rational weighted and unweighted tests passed.")


def verify_chart():
    a,b,x,y = symbols("a b x y",real=True)
    denominator = 1+a*a+b*b
    p = Matrix([a,b,0])
    dp = Matrix([x,y,0])
    vector = (dp-p.cross(dp))/denominator
    for axis, component in ((Matrix([1,0,0]),y),(Matrix([0,1,0]),x)):
        differential = 2*vector.cross(axis)
        assert simplify(differential.dot(differential)
                        -4*(component**2+(b*x-a*y)**2)/denominator**2) == 0
    assert (-4*(-3)-2)**2 == 10*(max((-3)**2,(-2)**2)+(-3+2)**2)
    print("Both directed differentials and the sharp limiting dual direction passed.")


if __name__ == "__main__":
    verify_quartet()
    verify_chart()
