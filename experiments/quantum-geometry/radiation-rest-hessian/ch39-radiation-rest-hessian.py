"""Exact algebraic rest-point compatibility and a periodic ADM skew witness."""

from fractions import Fraction as Q


def skew_witness(alpha):
    # Flat metric, B=-3 div P; at the origin P=DP=0 and
    # DB=[[0,-3alpha,0],[3alpha,0,0],[0,0,0]].
    # t=-3, Q_metric=I/36 and the Gram target is exactly I/16.
    gram = Q(1,16)
    skew_entry = Q(alpha,6)
    bound_squared = 4*gram
    return skew_entry, bound_squared


def planar_specialization(t0, momentum_fraction, x):
    # At theta=0: t=-y0, B=delta sin(theta), shifted derivative
    # convention chosen as in the exact ADM covector. The completion
    # of the scalar quadratic has a nonnegative discriminant iff
    # 1-(2/3)X*tau*(1-tau)>=0.
    delta = t0*momentum_fraction
    # Dimensionless theta coefficient Q_metric=X/36.
    q = x/36
    db = delta
    v_second = -2*delta*delta
    raw = 2*(-t0)*db-v_second+t0*t0/(12*q)
    gram = q*raw/12
    discriminant_factor = 1-Q(2,3)*x*momentum_fraction*(1-momentum_fraction)
    assert gram == t0*t0*discriminant_factor/144
    return gram


def main():
    for alpha in (2,3,4):
        skew, limit_sq = skew_witness(alpha)
        compatible = skew*skew <= limit_sq
        print(f"alpha={alpha}: skew magnitude={skew}, limit²={limit_sq}, "
              f"algebraic Hessian compatible={compatible}")
        assert compatible == (alpha <= 3)
    # Choose y0=5,delta=4, consistent with y0²=9+delta².
    for x in map(Q, (6,9,10)):
        gram = planar_specialization(Q(5),Q(4,5),x)
        print(f"planar X={x}: scalar Gram value={gram}")
        assert (gram>=0) == (x*Q(4,5)*Q(1,5)<=Q(3,2))


if __name__ == "__main__":
    main()
