"""Recover native orientation by Gaussian-demodulated prime-power readings."""

from math import isqrt

from flint import acb, arb, ctx


ctx.prec = 144
pi = arb.pi()
route_scale = arb(1)/50000
variance = (arb(1)/500000)**2
bandwidth = 1+variance
centers = (arb(418879)/4, arb(837759)/4)
angles = (2*pi/3, 4*pi/3)
half_bracket = arb(1)/4
spectrum_radius = 12
minimum_reference = arb(22)/25
prime_cutoff = 20000


def hardy_z(height):
    theta = acb(arb(1)/4,height/2).lgamma().imag-height*pi.log()/2
    return (acb(0,theta).exp()*acb(arb(1)/2,height).zeta()).real


def certify_spectral_bounds(center, angle):
    lo, hi = center-half_bracket, center+half_bracket
    assert hardy_z(lo) > 0 and hardy_z(hi) < 0
    assert (-variance*hi**2/2-half_bracket**2/2).exp() > minimum_reference
    mass = 2+arb.const_euler()-(4*pi).log()
    assert 0 < mass < arb(1)/20
    # For a discarded ordinate at distance d >= 12 from the center,
    # the polynomial bound times exp(-d^2/2) decreases with d.
    first_moment_tail = (
        mass*((center+spectrum_radius)**2+arb(1)/4)*spectrum_radius
        * arb(-spectrum_radius**2//2).exp()
    )
    assert first_moment_tail/minimum_reference < arb("1e-19")
    mean_error = route_scale*(spectrum_radius+arb("1e-19"))
    assert mean_error+abs(route_scale*center-angle) < arb(1)/4000
    assert 1-2*mean_error > arb(999)/1000


def prime_powers(limit):
    prime = bytearray([1])*(limit+1)
    prime[:2] = b"\0\0"
    for p in range(2,isqrt(limit)+1):
        if prime[p]:
            count = (limit-p*p)//p+1
            prime[p*p::p] = bytes(count)
    for p, flag in enumerate(prime):
        if flag:
            power = p
            while power <= limit:
                yield arb(power).log(), arb(p).log()/arb(power).sqrt()
                power *= p


atoms = tuple(prime_powers(prime_cutoff))


def prime_reading(center, shift):
    """Evaluate C on the arithmetic side of the evenized explicit formula."""
    mean = center/bandwidth
    strength = (-variance*center**2/(2*bandwidth)).exp()

    def test(ordinate):
        offset = ordinate-mean
        return strength*(-bandwidth*offset**2/2+acb(0,1)*ordinate*shift).exp()

    def archimedean(offset, _analytic):
        ordinate = mean+offset
        z = acb(arb(1)/4)
        it = acb(0,arb(1)/2)*ordinate
        gamma_density = ((z+it).digamma()+(z-it).digamma())/2-pi.log()
        return test(ordinate)*gamma_density

    poles = test(acb(0,arb(1)/2))+test(acb(0,-arb(1)/2))
    gamma = acb.integral(archimedean,-12,12,rel_tol=arb("1e-26"),abs_tol=arb("1e-26"))/(2*pi)
    # The digamma series on Re(z)=1/4 bounds the density by 6+3|ordinate|.
    gamma_tail = strength/pi*arb(-72).exp()*((6+3*mean)/12+3)

    def transform_part(log_n):
        difference = shift-log_n
        return (-difference**2/(2*bandwidth)+acb(0,mean*difference)).exp()

    atom_sum = sum(weight*(transform_part(log_n)+transform_part(-log_n))
                   for log_n,weight in atoms)
    prefactor = strength/(2*pi*bandwidth).sqrt()
    arithmetic = prefactor*atom_sum
    # Bound Lambda(n)/sqrt(n) by 1, then use the tangent to the Gaussian
    # exponent at log(prime_cutoff) to dominate the tail by a power sum.
    displacement = arb(prime_cutoff).log()-abs(shift)
    exponent = displacement/bandwidth
    assert exponent > 1
    prime_tail = 2*prefactor*(-displacement**2/(2*bandwidth)).exp()*prime_cutoff/(exponent-1)
    assert prime_tail+gamma_tail < arb("2e-18")
    error = arb(0,prime_tail+gamma_tail)
    return poles+gamma-arithmetic+acb(error,error)


for center,angle in zip(centers,angles):
    certify_spectral_bounds(center,angle)
    reference = prime_reading(center,arb(0))
    assert reference.real > arb(71)/20 and reference.imag.contains(0)
    print(f"Prime-power reference at {center}: {reference.real}")
    for node in (arb(-1),arb(-1)/2,arb(1)/2,arb(1)):
        phase = prime_reading(center,route_scale*node)/reference.real
        assert abs(phase-acb(0,angle*node).exp()) < arb(1)/250000
        print(f"  w={node}: {phase}")

# A complex entry perturbation of at most 1/4000 gives this Frobenius
# bound for two rows with four columns, viewed as a real linear map.
phase_gain = 1-arb(8).sqrt()/4000
first_gain = (arb(129)/1000-4*arb(1)/22000)*phase_gain
second_gain = (arb(247)/1000-4*arb(3)/800)*phase_gain
isolated_gain = arb(243)/1000*(arb(999)/1000)
assert first_gain > arb(16)/125 and second_gain > arb(23)/100
assert isolated_gain > arb(24)/100
assert (arb(71)/20)*first_gain > arb(9)/20
assert (arb(71)/20)*second_gain > arb(41)/50
assert (arb(71)/20)*isolated_gain > arb(43)/50
print("Certified normalized gains >0.128 and >0.23 on the two quadric patches.")
print("One reading has normalized gain >0.24 at the isolated failure.")
print("The unnormalized arithmetic gains exceed 0.45, 0.82 and 0.86, respectively.")
