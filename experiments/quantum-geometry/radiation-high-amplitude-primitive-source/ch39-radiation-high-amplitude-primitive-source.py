"""Check the primitive stress source algebra and the exponential-scale inequality."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


SOURCES = {
    "radiation-four-standing-energy-asymptotic":
        "79fee4637ebf61e508db03f109a368ea939552a2b2d19f857bd0a4ebf20bd293",
    "radiation-planar-areal-development":
        "75bdd688f916e7c3a6eeaa576f3ca0af53fc24046831ef04302f3a053006b2f1",
    "radiation-planar-marked-development":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    "radiation-curved-volume-clock-obstruction":
        "aabb4952f6f16e403afc0247ab12e3cbe68a5d7d42265be0b1dfee1cc24916b2",
}


def verify_sources(directory, prefix):
    for slug, expected in SOURCES.items():
        source = directory / f"{prefix}{slug}" / "README.md"
        assert sha256(source.read_bytes()).hexdigest() == expected, source
    return len(SOURCES)


def fluid_row(rho, v, k):
    pressure = k * rho
    enthalpy = (1 + k) * rho / (1 - v**2)
    return enthalpy - pressure, enthalpy * v, enthalpy * v**2 + pressure, pressure


def stress_source(energy, momentum, stress, pressure, a, b, p, q):
    return (
        -(a + 2*p)*energy - (2*b + 2*q)*momentum - a*stress - 2*p*pressure,
        -b*energy - (2*a + 2*p)*momentum - (b + 2*q)*stress + 2*q*pressure,
    )


def primitive_source(v, k, a, b, p, q):
    denominator = 1 - k*v**2
    return (
        -(1 + k)*((1 - v**2)*a + 2*(p + v*q))/denominator,
        (-v*(1 - k)*a - denominator*b + 2*k*v*(p + v*q))/denominator,
    )


def fluid_checks():
    checks = 0
    for k in (Q(1, 3), Q(1, 5), Q(2, 3)):
        for rho in (Q(1, 10**12), Q(1), Q(10**9)):
            for v in (Q(-999999, 10**6), Q(-2, 3), Q(0), Q(3, 5),
                      Q(999999, 10**6)):
                energy, momentum, stress, pressure = fluid_row(rho, v, k)
                jacobian = energy*(energy + stress) - 2*momentum**2
                assert jacobian == (1+k)*rho**2*(1-k*v**2)/(1-v**2)
                assert jacobian > 0
                # The two Einstein wave source combinations lose the boost.
                assert energy - stress == (1-k)*rho
                assert -energy + stress - 2*pressure == -(1+k)*rho
                checks += 4
                for geometry in ((1, -2, 3, -4), (-2, 3, Q(1, 5), Q(7, 9)),
                                 (0, 0, 0, 1), (0, 1, 0, 0)):
                    a, b, p, q = map(Q, geometry)
                    t1, t2 = stress_source(energy, momentum, stress, pressure, a, b, p, q)
                    dq, dy = primitive_source(v, k, a, b, p, q)
                    assert energy*dq + 2*momentum*dy == t1
                    assert momentum*dq + (energy+stress)*dy == t2
                    assert (t1-v*t2)/rho == -(1+k)*(a+2*p+v*(b+2*q))
                    # Uniform pointwise bounds directly from 1-k v^2 >= 1-k.
                    assert abs(dq) <= (1+k)/(1-k)*(abs(a)+2*abs(p)+2*abs(q))
                    assert abs(dy) <= abs(a)+abs(b)+2*k/(1-k)*(abs(p)+abs(q))
                    checks += 5
                    for sign in (-1, 1):
                        null_energy = rho*(1+sign*k*v)/(1-sign*v)
                        assert energy + sign*momentum == null_energy > 0
                        log_rate = dq + (
                            sign*k/(1+sign*k*v) + sign/(1-sign*v)
                        )*(1-v*v)*dy
                        assert (t1+sign*t2)/null_energy == log_rate
                        checks += 2
    return checks


def scale_checks():
    # If d=4 sqrt(3)-4, then 3-d=7-4 sqrt(3)>0.
    lower_sqrt3, upper_sqrt3 = Q(1732, 1000), Q(1733, 1000)
    assert lower_sqrt3**2 < 3 < upper_sqrt3**2
    assert 7**2 > 16*3
    assert 7-4*upper_sqrt3 == Q(17, 250) > 0
    assert 0 < 4*lower_sqrt3-4 < 4*upper_sqrt3-4 < 3
    # With b=sqrt(3)/4, the initial logarithmic density and rapidity
    # yield q0+mu/b=(-4+4sqrt(3)) log B+O(1).
    b_squared = Q(3, 16)
    assert 9/b_squared == 16*3
    checks = 5
    # For the shock function F(z)=asinh(2b sinh(z/2)),
    # F'(z)^2=b^2(1+t)/(1+4b^2 t), t=sinh^2(z/2)>=0.
    for t in (Q(0), Q(1, 10**6), Q(1, 3), Q(1), Q(10**6)):
        derivative_squared = b_squared*(1+t)/(1+4*b_squared*t)
        assert b_squared <= derivative_squared <= Q(1, 4)
        checks += 1
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--source-prefix", default="")
    args = parser.parse_args()
    print(f"PASS {verify_sources(args.source_root, args.source_prefix)} pinned source documents")
    print(f"PASS {fluid_checks()} rational stress, primitive source and uniform coefficient checks")
    print(f"PASS {scale_checks()} rational exponent and shock-slope checks")


if __name__ == "__main__":
    main()
