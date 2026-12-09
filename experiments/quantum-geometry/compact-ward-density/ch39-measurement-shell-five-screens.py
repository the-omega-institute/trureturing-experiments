"""Exact rational replay of a five-screen jump estimator."""

from fractions import Fraction as F
from math import exp, pi
from pathlib import Path
from runpy import run_path


COEFFICIENTS = (F(-1, 2), F(2), F(-3), F(2), F(-1, 2))


def estimate(readings, spacing):
    return sum(w*y for w,y in zip(COEFFICIENTS,readings))/spacing


def tent(position, radius):
    return max(F(0),1-abs(position)/radius)


def five_screen_kernel(position, spacing):
    return 2*tent(position,spacing)-tent(position,2*spacing)


def polynomial_integral(coefficients, left, right, power=0):
    return sum(c*(right**(j+power+1)-left**(j+power+1))/(j+power+1)
               for j,c in enumerate(coefficients))


def forward_readings(spacing, regular=(), impulse=F(0), pulse=()):
    """Integrate the curvature source twice, with affine initial data."""
    values = []
    for screen in (-2*spacing,-spacing,F(0),spacing,2*spacing):
        value = 1+F(1,7)*screen+impulse*max(F(0),screen)
        for left,right,curvature in (*regular,*pulse):
            end = min(screen,right)
            if left < end:
                value += (screen*polynomial_integral(curvature,left,end)
                          -polynomial_integral(curvature,left,end,power=1))
        values.append(value)
    return values


def check_polynomial_nuisance():
    for spacing in (F(1,4),F(1,2),F(7,5)):
        width = 2*spacing
        impulse = F(2,7)
        for coefficients in ((F(3),), (F(3),F(-2)), (F(3),F(-2),F(5,2))):
            regular = ((-width,width,coefficients),)
            recovered = estimate(forward_readings(spacing,regular,impulse),spacing)
            second_derivative = 2*coefficients[2] if len(coefficients)==3 else 0
            expected = impulse-second_derivative*spacing**3/2
            assert recovered == expected

        # Distinct constant parts also cancel, since each half-kernel has zero mass.
        left_slope, right_slope = F(7,4), F(-5,6)
        regular = ((-width,0,(F(1,9),left_slope)),(0,width,(F(3,5),right_slope)))
        recovered = estimate(forward_readings(spacing,regular,impulse),spacing)
        kink_bias = -(right_slope-left_slope)*spacing**2/3
        assert recovered-impulse == kink_bias
        print(f"h={spacing}: affine terms cancel, slope-jump bias {kink_bias}.")


def check_indistinguishable():
    for spacing, slope, curvature, noise in (
        (F(1,4), F(0), F(5), F(0)),
        (F(1,3), F(3,2), F(7), F(1,10000)),
        (F(2,3), F(5), F(0), F(1,200)),
    ):
        quartic = curvature/24
        radius = slope*spacing**2/3+curvature*spacing**3/2+8*noise/spacing
        positions = tuple(spacing*k for k in (-2,-1,0,1,2))
        observed = None
        for sign in (-1,1):
            # Log area has the same five readings for either signed shell.
            actual = [1+sign*(quartic*(s**4-7*spacing**2*s*s)
                              +slope*(abs(s)**3/12-spacing*s*s/4)
                              -noise-2*noise*(s/spacing)**2+radius*abs(s)/2)
                      for s in positions]
            assert min(actual) > 0
            errors = [1-value for value in actual]
            assert max(map(abs,errors)) == noise
            readings = [v+e for v,e in zip(actual,errors)]
            assert readings == [1]*5 and estimate(readings,spacing) == 0
            assert estimate(actual,spacing)-sign*radius == -sign*(slope*spacing**2/3+curvature*spacing**3/2)
            assert estimate(readings,spacing)-estimate(actual,spacing) == -sign*8*noise/spacing
            assert observed is None or readings == observed
            observed = readings
        print(f"h={spacing}, D={slope}, M={curvature}, delta={noise}: identical readings, jumps ±{radius}.")


def check_finite_pulses():
    spacing = F(3,5)
    impulse = F(2,7)
    for width in (spacing/100,spacing/4,spacing/2,spacing):
        amplitudes = (
            (
                ((-width,width,(impulse/(2*width),)),),
                width/2,
            ),
            (
                ((-width,0,(impulse/width,impulse/width**2)),
                 (0,width,(impulse/width,-impulse/width**2))),
                width/3,
            ),
            (
                ((0,width,(F(0),2*impulse/width**2)),),
                2*width/3,
            ),
        )
        for pulse,absolute_mean in amplitudes:
            mass = sum(polynomial_integral(c,left,right) for left,right,c in pulse)
            actual = estimate(forward_readings(spacing,pulse=pulse),spacing)
            assert mass == impulse
            assert actual == impulse*(1-3*absolute_mean/(2*spacing))
        box_response = 1-3*width/(4*spacing)
        print(f"w/h={width/spacing}: uniform response {box_response}, "
              "triangular and one-sided ramps verified.")

    # Compare direct finite impulse propagation to each lobe of the kernel.
    for k in range(-40,41):
        offset = spacing*F(k,20)
        readings = [1+impulse*max(F(0),spacing*j-offset) for j in (-2,-1,0,1,2)]
        assert estimate(readings,spacing) == impulse*five_screen_kernel(offset,spacing)


def check_peano_kernel():
    spacing = F(3,5)
    coefficients = (F(1),-3/(2*spacing))
    outer = (F(-1),1/(2*spacing))
    pieces = ((F(0),spacing,coefficients),(spacing,2*spacing,outer))

    def peano(position):
        return sum(polynomial_integral(c,max(left,position),right,1)
                   -position*polynomial_integral(c,max(left,position),right)
                   for left,right,c in pieces if position < right)

    samples = [peano(spacing*F(k,100)) for k in range(201)]
    assert all(a <= b <= 0 for a,b in zip(samples,samples[1:]))
    second_moment = 2*sum(polynomial_integral(c,left,right,2) for left,right,c in pieces)
    assert second_moment == -spacing**3
    print("201 exact Peano samples, 81 offset impulses, and the kernel second moment passed.")


def check_offset_and_width_ambiguity():
    spacing = F(3,5)
    offset, level, slope = spacing/4, F(7,13), F(2,9)
    # This source jumps by level at the displaced shell and changes slope by slope.
    regular = ((offset,2*spacing,(level-slope*offset,slope)),)
    kernel = -spacing**2/3+offset**2/2-offset**3/(4*spacing)
    derivative = offset-3*offset**2/(4*spacing)
    assert estimate(forward_readings(spacing,regular),spacing) == kernel*slope-derivative*level

    mass, width = F(2,7), 2*spacing/3
    thin_mass = mass*(1-3*width/(2*spacing))
    for t in (-2*spacing,-spacing,F(0),spacing,2*spacing):
        split_shell = mass*(abs(t-width)+abs(t+width))/4
        thin_shell = mass*width/2+thin_mass*abs(t)/2+mass*width*t*t/(4*spacing**2)
        assert split_shell == thin_shell
    assert thin_mass == 0
    print("Shifted background jumps and an exactly invisible split pulse verified.")


def check_gaussian():
    source = Path(__file__).with_name("ch39-measurement-shell-averaging.py")
    model = run_path(str(source))
    shell = model["evaluate"](0.9,0.3,0).shell
    spacing = 0.05
    sigma = 0.05
    scale = 8*pi/(2*pi*sigma*sigma)**1.5
    bulk_bound = 4*spacing*scale*exp(-36)/3
    estimate = -8*pi*shell
    assert abs(estimate-7.2) < 1e-12 and bulk_bound < 2e-13
    print(f"Gaussian shell F_h/epsilon {estimate:.12g}, regular Ricci allowance {bulk_bound:.9g}.")


if __name__ == "__main__":
    check_polynomial_nuisance()
    check_indistinguishable()
    check_finite_pulses()
    check_peano_kernel()
    check_offset_and_width_ambiguity()
    check_gaussian()
