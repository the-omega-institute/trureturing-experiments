"""Compare coherent time measurement with classical timestamp blur."""
from cmath import exp as phase
from math import erf, exp, isclose, pi, sqrt

from replay import match_probability, round_trip


def density(x, mean, variance):
    return exp(-(x-mean)**2/(2*variance))/sqrt(2*pi*variance)


def integral(function, center, radius, steps=1200):
    step = 2*radius/steps
    return step*sum(function(center-radius+(i+0.5)*step) for i in range(steps))


def check_amplitude(delay, y, omega, sigma, meter):
    total = sigma**2+meter**2
    v = sigma**2*meter**2/total
    mean = (meter**2*delay+sigma**2*y)/total
    def integrand(t):
        return sqrt(density(t, delay, sigma**2)*density(y,t,meter**2)/(2*pi))*phase(-1j*omega*t)

    direct = integral(integrand, mean, 14*sqrt(v))
    factored = sqrt(density(y,delay,total)*density(omega,0,1/(4*v))) * phase(-1j*omega*mean)
    assert abs(direct-factored) < 2e-12


def main():
    sigma, width = 0.4, 1.0
    meter = sqrt(width**2-sigma**2)
    times = [round_trip(0.5+j/28) for j in range(8)]
    for delay in times:
        for offset, omega in ((0,0),(0.7,0.5),(-0.9,-1.3)):
            check_amplitude(delay, delay+offset, omega, sigma, meter)
    for a in times:
        for b in times:
            overlap = integral(lambda y: sqrt(density(y,a,width**2)*density(y,b,width**2)),
                               (a+b)/2, 11*width)
            assert isclose(overlap,exp(-(a-b)**2/(8*width**2)),rel_tol=2e-12)

    coherent = match_probability(times,width)
    classical = match_probability(times,sigma)
    guess = (1+sum(erf((a-b)/(2*sqrt(2)*width)) for a,b in zip(times,times[1:])))/8
    gain = meter**2/width**2
    max_rms = sqrt(1/0.5867626716132336**2-1/width**2)/(2*gain)
    assert classical+25/32 < 9/8 < coherent+25/32
    # A known residual frequency error is Gaussian in angular frequency.
    threshold = (1/width**2+4*(gain*max_rms)**2)**-0.5
    assert isclose(match_probability(times,threshold),11/32,abs_tol=1e-11)
    print(f"Same timestamp width {width:.1f}, same correct radius probability {guess:.8f}")
    print(f"Two-basis sum: {coherent+25/32:.8f} coherent, {classical+25/32:.8f} classical blur")
    print(f"RMS angular-frequency error at witness threshold: {max_rms:.8f}")
    print(f"Clock coherence needed at this corrected width: {32*(1-coherent)/21:.8f}")


if __name__ == "__main__":
    main()
