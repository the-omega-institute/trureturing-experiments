"""Check the full finite-radius tidal response of actively rotated Ward sources."""

from fractions import Fraction
from itertools import product
from math import comb, cos, fsum, pi, sin, sqrt
from pathlib import Path
from runpy import run_path


def differentiate(symbol, axis):
    return {tuple(power+(i==axis) for i,power in enumerate(powers)): value
            for powers,value in symbol.items()}


def time_derivatives(functions):
    polynomials = [functions["bump_derivative_terms"](k) for k in range(6)]

    def evaluate(t):
        if abs(t) >= 1:
            return (0.0,)*6
        base = 1-t*t
        return tuple(fsum(coefficient*t**power*base**order
                          for coefficient,power,order in polynomial)
                     for polynomial in polynomials)

    return evaluate


def setup(source):
    ward = run_path(str(source/"ch39-compact-ward-density.py"))
    functions = run_path(str(source/"ch39-tracefree-retarded.py"))
    impulse = {(2,0,0,0): 1}
    stress = functions["tracefree_stress"](ward,impulse,differentiate)
    assert all({(i,j) for j in range(1,4)} <= stress.keys() for i in range(1,4))
    assert not ward["add"](*(stress[i,i] for i in range(1,4)))

    for i,j in product(range(1,4),repeat=2):
        if (i,j) in ((2,3),(3,2)):
            assert all(powers[2]%2 == powers[3]%2 == 0 for powers in stress[i,j])
        else:
            assert any(all(powers[axis]%2==1 for powers in stress[i,j]) for axis in (2,3))

    def source_derivatives():
        # Chain rule for the potential phi(t-y1) times the cubical spatial bump.
        for powers in sorted(set().union(*(part.keys() for part in stress.values()))):
            time_order, axial_order, transverse_y, transverse_z = powers
            chain_rule = tuple((time_order+k,axial_order-k,(-1)**k*comb(axial_order,k))
                               for k in range(axial_order+1))
            yield powers, (transverse_y,transverse_z,chain_rule)

    return functions,stress,tuple(source_derivatives()),time_derivatives(functions)


def rotation(angle):
    return ((1,0,0),(0,cos(angle),-sin(angle)),(0,sin(angle),cos(angle)))


def rotate_tensor(tensor, transform):
    return [[fsum(transform[i][k]*tensor[k][l]*transform[j][l]
                  for k,l in product(range(3),repeat=2))
             for j in range(3)] for i in range(3)]


def tide(observer, u, count, angle, functions, stress, symbols, time_jet):
    transform = rotation(angle)
    radius = sqrt(sum(x*x for x in observer))
    cosine, sine = transform[1][1], transform[2][1]
    jet = functions["bump_derivatives"]
    grid = [(x,jet(x)) for index in range(count)
            for x in (-1+2*(index+0.5)/count,)]
    component_samples = {powers: [] for powers,_ in symbols}
    for (x,g),(y,h),(z,k) in product(grid,repeat=3):
        source_point = (x,cosine*y-sine*z,sine*y+cosine*z)
        distance_squared = fsum((a-b)**2 for a,b in zip(observer,source_point))
        distance = sqrt(distance_squared)
        # Rationalize distance-(R-x), the delay for phi(t-y1).
        if observer[1:] == (0,0):
            delay = (y*y+z*z)/(distance+radius-x)
        else:
            delay = distance-(radius-x)
        time = u-delay
        if abs(time) < 1:
            f = time_jet(time)
            factor = -radius/distance
            for powers,(ny,nz,chain) in symbols:
                value = sum(multiplier*f[nt]*g[nx] for nt,nx,multiplier in chain)
                component_samples[powers].append(factor*value*h[ny]*k[nz])
    integrated = {powers: fsum(samples)*(2/count)**3
                  for powers,samples in component_samples.items()}
    tensor = [[fsum(value*integrated[powers] for powers,value in stress[i,j].items())
               for j in range(1,4)] for i in range(1,4)]
    return rotate_tensor(tensor,transform)


def cross_plus(tensor):
    return tensor[1][2], (tensor[1][1]-tensor[2][2])/2


def check_continuum(source):
    certificate = run_path(str(source/"ch39-retarded-continuum-certificate.py"))
    phase_readings = run_path(str(source/"ch39-retarded-shear-phase.py"))
    phases = (Fraction(1,8),Fraction(0),Fraction(-5,16))
    for phase, reading in zip(phases,phase_readings["reading_polynomials"](40,phases,certificate)):
        lower,upper = phase_readings["readout_interval"](reading,Fraction(0),Fraction(0))
        lower,upper = 2*lower,2*upper
        assert 0 < upper-lower < Fraction(1,10**9)
        assert lower*upper > 0
        print(f"R=40 u={float(phase):.5f}, continuum center {float((lower+upper)/2):.12f}, "
              f"rational radius {float((upper-lower)/2):.3g}.")


def main(source):
    args = setup(source)
    print("Tides in units of 2G/R, with c=1 and unit source weight.")
    for radius,u in ((10,1/8),(20,1/8),(40,1/8),(80,1/8),(40,0),(40,-5/16)):
        observer = (radius,0,0)
        ordinary = tide(observer,u,30,0,*args)
        rotated = tide(observer,u,30,-pi/4,*args)
        ordinary_pair, rotated_pair = cross_plus(ordinary), cross_plus(rotated)
        expected = -args[0]["scaled_retarded_cross"](radius,u,30,time_order=2)
        assert abs(ordinary_pair[0]-expected) < 2e-11
        assert abs(ordinary_pair[0]-rotated_pair[1]) < 2e-11
        assert max(abs(ordinary_pair[1]),abs(rotated_pair[0])) < 2e-11
        assert max(abs(ordinary[0][i]) for i in range(3)) < 2e-11
        assert max(abs(rotated[0][i]) for i in range(3)) < 2e-11
        assert abs(sum(ordinary[i][i] for i in range(3))) < 2e-11
        assert abs(ordinary_pair[0]) > 1
        print(f"R={radius:3} u={u: .5f}  unrotated {ordinary_pair}  rotated {rotated_pair}")

    for u in (-1.125,-1.00001,-1):
        for angle in (0,-pi/4):
            assert tide((20,0,0),u,16,angle,*args)==[[0.0]*3 for _ in range(3)]
    print("All six axial causal front controls are exactly zero.")

    # Replaying spatially rotated quadrature away from the axis must agree
    # with rotating the tensor at the inverse-rotated observation point.
    angle = -pi/4
    observer = 16,3,2
    inverse = rotation(-angle)
    backrotated = tuple(fsum(a*b for a,b in zip(row,observer)) for row in inverse)
    local = tide(backrotated,0.125,22,0,*args)
    direct = tide(observer,0.125,22,angle,*args)
    expected = rotate_tensor(local, rotation(angle))
    assert max(abs(a-b) for x,y in zip(direct,expected) for a,b in zip(x,y)) < 1e-10
    print(f"Off-axis rotation verified with both fixed detector channels nonzero: {cross_plus(direct)}.")

    for count in (20,30,40):
        value = cross_plus(tide((40,0,0),1/8,count,0,*args))[0]
        print(f"R=40 u=1/8, grid {count}³, diagonal tide {value:.12f}.")
    check_continuum(source)
    run_path(str(source / "ch39-retarded-continuum-certificate.py"))["main"]()


def check_covariance():
    branches = [
        (mass / 4, first, second, magnitude)
        for mass, magnitude in ((Fraction(3, 4), Fraction(2, 3)), (Fraction(1, 4), Fraction(1)))
        for first, second in product((-1, 1), repeat=2)
    ]
    reference = Fraction(6, 5)
    for error in (Fraction(0), Fraction(1, 50), Fraction(1, 35), Fraction(1, 10), Fraction(1)):
        for linked in (False, True):
            # Keep the common sqrt(1-error²) as a symbolic scale of channel two.
            first_mean = second_mean = second_moment = Fraction(0)
            for weight, first_sign, second_sign, magnitude in branches:
                first = first_sign * magnitude
                second = second_sign * magnitude
                correlation = error * first_sign * second_sign if linked else error
                mixed = first + correlation * second
                first_mean += weight * mixed
                second_mean += weight * second
                second_moment += weight * (mixed**2 + (1 - error**2) * second**2)
            assert first_mean == second_mean == 0
            expected = Fraction(7, 6) * (1 + error if linked else 1)
            assert second_moment == expected
            if linked:
                assert (second_moment < reference) == (error < Fraction(1, 35))
                assert (second_moment == reference) == (error == Fraction(1, 35))
    print("Fixed and record-linked centered traces verified at five rational angle correlations.")


if __name__ == "__main__":
    main(Path(__file__).resolve().parent)
    check_covariance()
