"""Check the local endpoint expansion and logarithmic occupation term."""

from math import exp, isclose, log, sqrt


def check_future_endpoints():
    # With W=k and d(s)=exp(-s)/k^2, the first mixing integral is explicit.
    time = 2.0
    errors = []
    for momentum in (16, 32, 64, 128):
        coupling = exp(-time)/momentum**2
        exact = -coupling/(1 + 2j*momentum)
        first_endpoint = 1j*coupling/(2*momentum)
        second_endpoint = -coupling/(4*momentum**2)
        assert abs((exact - first_endpoint)/second_endpoint - 1) < 1/momentum
        errors.append(abs(exact - first_endpoint - second_endpoint))
    assert all(31.9 < coarse/fine < 32.1
               for coarse, fine in zip(errors, errors[1:]))
    print("Future integral after two endpoint terms scales as k^-5.")


def check_occupation_logarithm():
    # For d(s)=exp(-s)/k^2, q'(s)=4 exp(-s) in the free high-k symbol.
    time = 2.0
    amplitude = exp(-time)
    constant = amplitude**2/4

    def radial(momentum):
        mode_squared = amplitude**2/(momentum**4*(1+4*momentum**2))
        occupation = 2*mode_squared/(1 + sqrt(1+4*mode_squared))
        return momentum**5*occupation

    def integrate_to(upper, panels=4096):
        step = log(upper)/panels
        values = [radial(exp(j*step))*exp(j*step) for j in range(panels+1)]
        return (values[0] + values[-1] + 4*sum(values[1:-1:2])
                + 2*sum(values[2:-1:2]))*step/3

    integral_128 = integrate_to(128)
    integral_256 = integrate_to(256)
    slope = (integral_256-integral_128)/log(2)
    assert isclose(slope, constant, rel_tol=1e-5)
    print(f"Logarithmic slope {slope:.9g}; endpoint coefficient {constant:.9g}.")


if __name__ == "__main__":
    check_future_endpoints()
    check_occupation_logarithm()
