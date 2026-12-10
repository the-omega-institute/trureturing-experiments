"""Replay moving tail cancellation for the actual radiation Wick recurrence."""

from math import comb

import mpmath as mp


mp.mp.dps = 60
ROWS = ((0, 46656, 149202, -35640), (0, 0, 99792, 16632),
        (0, -75168, -3240, -2160), (0, -6912, -1728, 48),
        (2592, -288, 144, 16))
OMEGA = 1 / mp.sqrt(3)


def wick_coefficients(t):
    # Same normalization as the frozen resolvent averaging replay: N=1, K=1/2.
    b = 1 / (OMEGA*t)
    a = (-2*b-1j) / mp.sqrt(2)
    w = 3*(b+1j) / mp.sqrt(2)
    raw = [-sum(row[k]*t**(2*k) for k in range(4))/(16*93312) for row in ROWS]
    coefficients = [mp.mpc(0) for _ in range(5)]
    for m, factor in enumerate(raw):
        for l in range(5-m):
            for j in range(m+1):
                coefficients[l+j] += (factor*comb(4-m,l)*comb(m,j)*
                                      a**(4-m-l)*mp.conj(a)**l*
                                      w**(m-j)*mp.conj(w)**j)
    return coefficients


def angular_symbol(t, theta):
    return mp.re(sum(4*c*mp.exp(1j*(2-l)*theta)
                     for l,c in enumerate(wick_coefficients(t))))


def angular_derivative(t, theta):
    return mp.diff(lambda angle: angular_symbol(t, angle), theta)


def angle_velocity(t, theta):
    return -mp.diff(lambda time: angular_symbol(time, theta), t)/angular_derivative(t, theta)


def frozen_exponent(t, theta, parity):
    beta = []
    for l,c in enumerate(wick_coefficients(t)):
        offsets = [4-2*l-j for j in range(4-l)] + [-l+j for j in range(1,l+1)]
        beta.append(c*(sum(offsets)+4*parity))
    beta[2] += 2*OMEGA
    q = sum(c*mp.exp(1j*(2-l)*theta) for l,c in enumerate(beta))
    return -mp.re(q)/angular_derivative(t, theta)


def dynamic_exponent(t, theta, parity):
    return frozen_exponent(t, theta, parity)-angle_velocity(t, theta)/angular_derivative(t, theta)


def spatial_ratio(t, theta, parity, k, exponent):
    """Exact spatial action divided by the tail value at k, above the initial mask."""
    gamma = -1+1j*exponent
    n = 2*k+parity
    action = OMEGA*(n+mp.mpf('0.5'))
    for l,c in enumerate(wick_coefficients(t)):
        shift = 2-l
        source = n+2*shift
        intermediate = source-4+l
        factors = [source-r for r in range(4-l)] + [intermediate+r for r in range(1,l+1)]
        action += c*mp.sqrt(mp.fprod(factors))*mp.exp(1j*shift*theta)*(1+mp.mpf(shift)/k)**gamma
    return action


def main():
    t = mp.mpf('.3335')
    for seed in ('2.848', '2.853'):
        theta = mp.findroot(lambda angle: angular_symbol(t, angle), mp.mpf(seed))
        velocity = angle_velocity(t, theta)
        assert abs(angular_symbol(t, theta)) < mp.mpf('1e-50')
        assert abs(velocity) > mp.mpf('.2')
        for parity in (0,1):
            values = {}
            for exponent_function in (frozen_exponent, dynamic_exponent):
                exponent = exponent_function(t, theta, parity)
                # Total derivative along the moving characteristic root.
                derivative = (mp.diff(lambda time: exponent_function(time,theta,parity), t)
                              + velocity*mp.diff(lambda angle: exponent_function(t,angle,parity),theta))
                errors = []
                for k in (10**6,10**7,10**8):
                    # |phi_k|=1/k; i d_t phi / phi = -k theta' - nu' log(k).
                    residual = spatial_ratio(t,theta,parity,k,exponent)+k*velocity+derivative*mp.log(k)
                    errors.append(abs(residual)/k)
                values[exponent_function.__name__] = errors
            frozen = values['frozen_exponent']
            dynamic = values['dynamic_exponent']
            assert abs(frozen[-1]-abs(velocity)) < mp.mpf('.015')
            assert dynamic[-1] < mp.mpf('.01') and dynamic[-1] < dynamic[0]/50
            print(f'angle={float(theta):.9f}, parity={parity}, velocity={float(velocity):.7f}, '
                  f'frozen={float(frozen[-1]):.7f}, dynamic={float(dynamic[-1]):.7g}')
    print('moving-tail cancellation checked on both characteristic roots and parities')


if __name__ == '__main__':
    main()
