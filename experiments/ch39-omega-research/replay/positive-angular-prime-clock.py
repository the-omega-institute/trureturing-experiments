"""Certify the least positive filter degree for the first zero pair of the angular clock.

Run with python-flint 0.8.0 (python3 -m pip install python-flint==0.8.0).
Set theta = 4 alpha. A polynomial in cos(theta) has cosine coefficients in
its Chebyshev basis. An everywhere positive weight has positive mean, so its
constant coefficient can be normalized to one. The program excludes degrees
up to two at cos(theta) = -1. For the cubic it uses a positive constant plus
three nonnegative squared-modulus kernels. Their exact barycentric weights
cancel the first residue by construction. The numerical bounds certify the
strict inequalities and the surviving second residue.

For the normalization of G_k see the angular Hecke inventory in Omega Unification.
"""

import argparse
from math import comb, isqrt
from flint import acb, acb_series, arb, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def shells(k, cutoff):
    """Sum Re((x+iy)^(8k))/4 on each complete nonzero Gaussian norm shell."""
    degree = 8 * k
    coefficients = [0] * (cutoff + 1)
    for x in range(1, isqrt(cutoff) + 1):
        for y in range(min(x, isqrt(cutoff - x*x)) + 1):
            norm = x*x + y*y
            real_part = sum((-1)**j * comb(degree, 2*j) * x**(degree-2*j) * y**(2*j)
                            for j in range(degree//2 + 1))
            # Four points on an axis or diagonal, eight elsewhere.
            coefficients[norm] += real_part * (1 if y == 0 or x == y else 2)
    return coefficients


def residue(s, denominator, k, coefficients):
    """Evaluate the split theta integral, including the constant-mode polar terms."""
    pi = arb.pi()
    order = 4*k
    u, v = s+order, 1-s+order
    value = acb(0) if k else 1/(4*(s-1)) - 1/(4*s)
    for n, a in enumerate(coefficients):
        if a:
            z = acb(pi*n)
            value += a * (z.gamma_upper(u)/z**u + z.gamma_upper(v)/z**v)

    # |a_n| <= 2n^(4k+1). On t>=1, both Mellin powers have modulus <= t^(4k).
    # With m the first omitted shell, successive majorants have ratio
    # at most exp(-pi+(4k+1)/m), since the integral denominators increase.
    m = len(coefficients)
    exponent = order + 1
    ratio = (-pi + arb(exponent)/m).exp()
    require(pi*m > order and ratio < 1, "tail does not contract")
    bound = 4*arb(m)**exponent*(-pi*m).exp() / ((pi*m-order)*(1-ratio))
    error = arb(0, bound)
    return (value+acb(error, error)) * acb(pi)**u / (u.gamma()*denominator)


def row(index, coefficients):
    rho = acb.zeta_zero(index)
    s = rho/2
    derivative = acb_series([rho, 1], 2).zeta()[1]
    require(0 < s.real and s.real < 1, "Mellin strip is undecided")
    denominator = rho*(1+acb(2)**(-s))*derivative
    require(abs(denominator) > 0, "residue denominator includes zero")
    return [residue(s, denominator, k, shell) for k, shell in enumerate(coefficients)]


def area(a, b):
    return a.real*b.imag - a.imag*b.real


def kernel_coefficients(v):
    """Chebyshev coefficients of |sum v_j exp(ij theta)|^2 / sum v_j^2."""
    energy = sum(a*a for a in v)
    return [arb(1)] + [arb(2)*sum(a*b for a, b in zip(v, v[lag:]))/energy
                       for lag in range(1, len(v))]


def linear_reading(coefficients, residues):
    return sum((c*r for c, r in zip(coefficients, residues)), acb(0))


def angular_reading(terms, x):
    """Evaluate a complex cubic in the Chebyshev basis at cos(4 beta)."""
    return terms[0] + x*terms[1] + (2*x*x-1)*terms[2] + x*(4*x*x-3)*terms[3]


def cross(u, v):
    return [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]


def certify_frames(first, second, weights):
    """Certify orientation recovery and check a rational physical rotation."""
    d = [c*r for c,r in zip(weights,first)]
    e = [c*r for c,r in zip(weights,second)]
    _, a, b, c = d
    require(a.imag > arb("0.03262") and b.imag > 0 and c.imag > 0,
            "the imaginary-part lower bound is unresolved")
    # (Z(x)-Z(1))/(x-1) = a + 2b(x+1) + c(2x+1)^2 on [-1,1].
    leakage = abs(a + 4*b + 9*c)/2
    require(arb("0.29175668") < leakage and leakage < arb("0.29175670"),
            "the leakage coefficient is outside its enclosure")

    # For distinct x and y the equations for s=x+y, u=x^2+xy+y^2 are linear.
    det = area(b,c)
    require(abs(det) > 0, "first-residue collision system is singular")
    total = -area(a,c)/(2*det)
    u = (3-area(b,a)/det)/4
    span = (4*u-3*total**2).sqrt()
    left, right = (total-span)/2, (total+span)/2
    require(-1 < left and left < right and right < 1, "unresolved collision roots")
    require((angular_reading(d,left)-angular_reading(d,right)).contains(0),
            "first-residue collision is inconsistent")
    separation = (angular_reading(e,right)-angular_reading(e,left)).real
    require(arb("-0.19069") < separation and separation < arb("-0.19068"),
            "second real channel does not separate the collision")

    # The inverse first row is (column 2 cross column 3) divided by the determinant.
    cols = [(d[k].real, d[k].imag, e[k].real) for k in range(1,4)]
    normal = cross(cols[1], cols[2])
    determinant = sum(i*j for i,j in zip(cols[0],normal))
    require(abs(determinant) > 0, "three-channel calibration is singular")
    inverse_row = [v/determinant for v in normal]
    norm = sum(abs(v) for v in inverse_row)
    require(norm < arb("18.955"), "orientation reconstruction error bound failed")

    def recover_x(x):
        z1, z2 = angular_reading(d,x)-d[0], angular_reading(e,x)-e[0]
        return sum(v*w for v,w in zip(inverse_row,(z1.real,z1.imag,z2.real)))

    # The frame (3+4i)/5 gives cos(4 beta)=-527/625 and sin(4 beta)=-336/625.
    calibration = (acb(3,4)/5)**4
    trial = (acb(5,12)/13)**4
    x = recover_x(trial.real)
    x_shifted = recover_x((trial*calibration).real)
    sine = (x*calibration.real-x_shifted)/calibration.imag
    require(calibration.real.contains(-arb(527)/625) and calibration.imag.contains(-arb(336)/625),
            "the signed physical rotation is inconsistent")
    require(x.overlaps(trial.real) and sine.overlaps(trial.imag),
            "two-setting orientation inversion failed")
    check = abs(angular_reading(d,calibration.real))
    require(arb("0.18333295") < check and check < arb("0.18333296"),
            "rational-frame angular leakage is outside its enclosure")
    print("quadratic leakage coefficient", leakage.str(14))
    print("first-residue collision in cos(4 beta)", left.str(14), right.str(14))
    print("second real-channel separation", separation.str(14))
    print("three-channel determinant", determinant.str(14))
    print("orientation inverse row", *(v.str(14) for v in inverse_row))
    print("rational (3,4,5) frame residue magnitude", check.str(14))
    print("recovered cos and sin for the (5,12,13) frame", x.str(14), sine.str(14))
    return [leakage, left, right, separation, determinant, *inverse_row, check, x, sine]


def certify(bits, frames=False):
    ctx.prec = bits
    cutoff = 28 + bits//4
    coefficients = [shells(k, cutoff) for k in range(4)]
    first, second = (row(j, coefficients) for j in (1, 2))
    det = area(first[1], first[2])
    require(abs(det) > 0, "quadratic linear system is singular")
    c1 = area(-first[0], first[2])/det
    c2 = area(first[1], -first[0])/det
    endpoint = 1-c1+c2
    require(endpoint < 0, "quadratic endpoint does not exclude positivity")

    basis = [kernel_coefficients(v) for v in ((1,0,0,1), (1,1,1,1), (2,1,1,2))]
    points = [linear_reading(b, first) for b in basis]
    a, b, c = points
    floor = arb(1)/100
    target = -floor*first[0]/(1-floor)
    orientation = area(b-a, c-a)
    require(abs(orientation) > 0, "kernel triangle is degenerate")
    # The exact barycentric solution sums to one and maps to target by Cramer's rule.
    weights = [area(y-target,z-target)/orientation for y,z in ((b,c),(c,a),(a,b))]
    require(all(w > 0 for w in weights), "target is not certified interior")
    filt = [arb(1)] + [(1-floor)*sum(w*k[j] for w,k in zip(weights,basis))
                        for j in range(1,4)]
    require(abs(filt[3]) > 0, "cubic leading coefficient includes zero")
    require(linear_reading(filt, first).contains(0), "barycentric identity failed")
    surviving = abs(linear_reading(filt, second))
    require(surviving > 0, "second residue includes zero")
    print(f"{bits} bits, complete norm shells 1 through {cutoff}")
    print("quadratic endpoint", endpoint.str(14))
    print("barycentric weights", *(w.str(14) for w in weights))
    print("positive floor 1/100")
    print("second residue magnitude", surviving.str(14))
    orientation = certify_frames(first, second, filt) if frames else []
    return [*first, *second, endpoint, *weights, *filt, surviving, *orientation]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=160, help="first precision, 128 to 512 bits")
    parser.add_argument("--frames", action="store_true",
                        help="also certify rotation leakage and orientation recovery")
    args = parser.parse_args()
    if not 128 <= args.bits <= 512:
        parser.error("--bits must be between 128 and 512")
    first = certify(args.bits, args.frames)
    second = certify(args.bits+64, args.frames)
    require(all(a.overlaps(b) for a,b in zip(first,second)), "precision runs disagree")


if __name__ == "__main__":
    main()
