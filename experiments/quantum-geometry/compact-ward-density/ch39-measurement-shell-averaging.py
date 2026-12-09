"""Static Gaussian source along a background Minkowski null line.

Equations 287–289 and the normalization 651–655 of arXiv:2611.24227v1.
Cartesian shell components in equations 225–227 give an independent check.
"""

from dataclasses import dataclass
from math import erfc, exp, fsum, pi, sqrt


SIGMA = 0.05


def integrate(function, lower, upper, segments):
    """Composite Simpson quadrature with an even number of segments."""
    assert segments % 2 == 0
    step = (upper-lower)/segments
    interior = fsum((4 if i % 2 else 2)*function(lower+i*step)
                     for i in range(1,segments))
    return (function(lower)+interior+function(upper))*step/3


def radial_density(radius, direction_z, center_z):
    squared_distance = radius**2+center_z**2-2*radius*center_z*direction_z
    return exp(-squared_distance/(2*SIGMA**2))/(2*pi*SIGMA**2)**1.5


def jump(radius, direction_z, observed):
    return observed*(radial_density(radius,direction_z,0)
                     - radial_density(radius,direction_z,1))/2


def jump_derivative(radius, direction_z, observed):
    return -observed*radius/SIGMA**2*radial_density(radius,direction_z,1)/2


def jump_sphere_laplacian(radius, direction_z, observed):
    k = radius/SIGMA**2
    factor = (1-direction_z**2)*k*k-2*direction_z*k
    return -observed*factor*radial_density(radius,direction_z,1)/2


@dataclass(frozen=True)
class Result:
    crossing_s: float
    crossing_radius: float
    jacobian: float
    mu: float
    current_norm: float
    pressure: float
    shell_mu: float
    shell_current: float
    shell_pressure: float
    bulk: float

    @property
    def shell(self):
        return fsum((self.shell_mu,self.shell_current,self.shell_pressure))

    @property
    def total(self):
        return self.shell+self.bulk


def evaluate(time_offset, y, z, observed=1, segments=4096):
    """Observed = +1 at the origin, −1 at e_z, and 0 for no jump."""
    assert time_offset > 0 and observed in (-1,0,1)
    impact_squared = y*y+z*z
    crossing_s = (impact_squared-time_offset**2)/(2*time_offset)
    radius = crossing_s+time_offset
    direction_x, direction_z = crossing_s/radius,z/radius
    jacobian = time_offset/radius
    assert abs(jacobian-(1-direction_x)) < 1e-15

    mass_integral = integrate(lambda r: r*r*jump(r,direction_z,observed),0,radius,segments)
    laplace_integral = integrate(
        lambda r: r*r*(1-r/radius)*jump_sphere_laplacian(r,direction_z,observed),
        0,radius,segments)
    angular_derivative = integrate(
        lambda r: r**3*jump_derivative(r,direction_z,observed),0,radius,segments)
    mu = -(2*mass_integral+laplace_integral)/radius**2
    current_coefficient = angular_derivative/(2*radius**4)
    # On the unit sphere ∇ω_z·∇ω_x = −ω_z ω_x.
    current_projection = -current_coefficient*direction_z*direction_x
    current_norm = abs(current_coefficient)*sqrt(max(0,1-direction_z**2))
    pressure = -radius*jump(radius,direction_z,observed)/4

    shell_mass = mu*jacobian/2
    shell_current = -2*radius*current_projection
    shell_pressure = 2*pressure*(1-direction_x**2)/jacobian

    # Tensor contraction in Cartesian coordinates, before the delta pullback.
    t00 = mu/2
    t0x = -(mu*direction_x/2+radius*current_projection)
    txx = (mu*direction_x**2/2+2*radius*direction_x*current_projection
           +2*pressure*(1-direction_x**2))
    cartesian_shell = (t00+2*t0x+txx)/jacobian
    assert abs(cartesian_shell-fsum((shell_mass,shell_current,shell_pressure))) < (
        2e-13*max(1,abs(cartesian_shell)))

    origin_column = exp(-(y*y+z*z)/(2*SIGMA**2))/(2*pi*SIGMA**2)
    displaced_column = exp(-(y*y+(z-1)**2)/(2*SIGMA**2))/(2*pi*SIGMA**2)
    late_fraction = erfc(crossing_s/(sqrt(2)*SIGMA))/2
    bulk = (origin_column+displaced_column)/2 + (
        observed*(origin_column-displaced_column)*late_fraction/2)
    return Result(crossing_s,radius,jacobian,mu,current_norm,pressure,
                  shell_mass,shell_current,shell_pressure,bulk)


def verify_bulk_by_quadrature(time_offset, y, z, observed):
    result = evaluate(time_offset,y,z,observed)
    crossing_s = result.crossing_s
    def density(s, center):
        return exp(-(s*s+y*y+(z-center)**2)/(2*SIGMA**2))/(2*pi*SIGMA**2)**1.5

    bound = 14*SIGMA
    before_end = min(bound,max(-bound,crossing_s))
    early = integrate(lambda s: (density(s,0)+density(s,1))/2,
                      -bound,before_end,4096)
    late = integrate(lambda s: ((1+observed)*density(s,0)+(1-observed)*density(s,1))/2,
                     before_end,bound,4096)
    assert abs(result.bulk-(early+late)) < 2e-11*max(1,result.bulk)


def main():
    case = (0.9,0.3,0.0)
    baseline = evaluate(*case)
    assert abs(baseline.crossing_s+0.4) < 1e-15
    assert abs(baseline.crossing_radius-0.5) < 1e-15
    assert abs(baseline.jacobian-1.8) < 1e-15
    assert baseline.total < -0.28 and baseline.bulk > 0
    assert baseline.shell_current == 0 and baseline.current_norm > 0
    print("Requested crossing")
    for name in Result.__dataclass_fields__:
        print(f"{name:18} {getattr(baseline,name): .15e}")
    print(f"{'shell':18} {baseline.shell: .15e}")
    print(f"{'full ANEC':18} {baseline.total: .15e}")

    for steps in (512,1024,2048,4096,8192):
        value = evaluate(*case,segments=steps)
        assert abs(value.total-baseline.total) < 5e-13
        print(f"Quadrature {steps:5d}  {value.total: .15e}")
    verify_bulk_by_quadrature(*case,1)

    print("Impact-sweep full ANEC with time offset 0.9")
    for impact in (0.05,0.08,0.1,0.15,0.2,0.25,0.3,0.35):
        value = evaluate(0.9,impact,0)
        print(f"impact {impact:.2f}  bulk {value.bulk: .9e}  shell {value.shell: .9e}  "
              f"total {value.total: .9e}")
    assert evaluate(0.9,0.1,0).total > 0 and evaluate(0.9,0.3,0).total < 0

    off_axis_case = (1.02,0.015,0.95)
    off_axis = evaluate(*off_axis_case)
    assert abs(off_axis.shell_current) > 1 and abs(off_axis.shell_pressure) > 1
    verify_bulk_by_quadrature(*off_axis_case,1)
    print(f"Off-axis control  current {off_axis.shell_current: .9e}  "
          f"pressure {off_axis.shell_pressure: .9e}  total {off_axis.total: .9e}")

    for line in (case,off_axis_case):
        center, displaced, no_jump = (evaluate(*line,observed=i) for i in (1,-1,0))
        assert no_jump.shell == 0 and no_jump.bulk > 0
        assert abs((center.total+displaced.total)/2-no_jump.total) < 2e-13
    print("Both Born-averaged branches agree with the nonnegative no-jump controls.")


if __name__ == "__main__":
    main()
