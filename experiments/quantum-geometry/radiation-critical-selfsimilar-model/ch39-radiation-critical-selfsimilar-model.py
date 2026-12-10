"""Numerical diagnostics for the exact critical comparison construction."""
from math import exp, log, log1p, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp

A = 1.0
KAPPA = 1.0
C = 16*A/9
INITIAL = 1.0
ASYMPTOTIC = sqrt(KAPPA/C)
ETA_MAX = 1.0e5
POWER = 4/3
B = 7/6


def coefficients(eta,u,log_g,j,d):
    k = 2*(u+KAPPA*eta**2)/(1+sqrt(1+4*C*eta*(u+KAPPA*eta**2)))
    # The u' expression from k is cancellation-free away from zero.
    up = KAPPA*eta-C*k*k if eta<1.0e-5 else (k-u)/eta
    kp = (3*KAPPA*eta-2*C*k*k)/(1+2*C*eta*k)
    numerator = 3*KAPPA*eta-2*C*k*k
    denominator = 1+2*C*eta*k
    kpp = ((3*KAPPA-4*C*k*kp)*denominator
           -numerator*(2*C*(k+eta*kp)))/denominator**2
    v,vp,vpp = 8*A*k/3,8*A*kp/3,8*A*kpp/3
    ell = 1+POWER*eta*v
    ellp = POWER*(v+eta*vp)
    loggp = -(2/3)*eta*vp/ell
    loggpp = -(2/3)*((vp+eta*vpp)*ell-eta*vp*ellp)/ell**2
    jp = v/ell
    dp = (KAPPA-(8/3)*v*d)/ell
    dpp = (-(8/3)*(vp*d+v*dp)-ellp*dp)/ell
    return u,k,up,v,vp,vpp,loggp,loggpp,jp,dp,dpp


def ode(s,y):
    eta = np.expm1(s)
    u,log_g,j,d = y
    _,_,up,_,_,_,loggp,_,jp,dp,_ = coefficients(eta,u,log_g,j,d)
    return (1+eta)*np.array([up,loggp,jp,dp])


def solve_profiles():
    solution = solve_ivp(ode,[0,log1p(ETA_MAX)],[INITIAL,0,0,1],
                         method="DOP853",rtol=2.0e-12,atol=2.0e-14,
                         dense_output=True)
    assert solution.success
    return lambda eta: solution.sol(log1p(eta))


def cutoff(x):
    # A C² endpoint cutoff suffices for this diagnostic of a second-order model.
    if x<=1.25:
        return 0.0,0.0,0.0
    if x>=2:
        return 1.0,0.0,0.0
    t = (x-1.25)/0.75
    value = 6*t**5-15*t**4+10*t**3
    first = (30*t**4-60*t**3+30*t**2)/0.75
    second = (120*t**3-180*t**2+60*t)/0.75**2
    return value,first,second


def check_local(solution):
    max_eikonal,max_transport,max_damping,max_quantum = 0.0,0.0,0.0,0.0
    for time in (0.0,0.001,0.02,0.2):
        for x in (1.1,1.5,2.0,10.0,100.0,1000.0):
            eta = time*x**POWER
            u,log_g,j,d = solution(eta)
            _,k,up,v,vp,_,loggp,loggpp,_,dp,dpp = coefficients(eta,u,log_g,j,d)
            phase_t = -x**(8/3)*up
            phase_x = -POWER*x**(1/3)*k
            eikonal = phase_t+KAPPA*time*x**4-A*x*x*phase_x**2
            scale = abs(phase_t)+KAPPA*time*x**4+A*x*x*phase_x**2
            max_eikonal = max(max_eikonal,abs(eikonal)/max(1.0,scale))

            # A_t + v_phys A_x + v_phys' A/2, divided by
            # x^(4/3) A. The amplitude derivatives are independently assembled.
            amp_log_x = -B+POWER*eta*loggp
            a_transport = loggp+v*amp_log_x+((7/3)*v+POWER*eta*vp)/2
            max_transport = max(max_transport,abs(a_transport)/max(1.0,v))
            d_log_x = 8/3+POWER*eta*dp/d
            d_transport = dp+v*d*d_log_x-KAPPA
            max_damping = max(max_damping,abs(d_transport)/max(1.0,KAPPA,v*d))

            # Compare the full amplitude derivative formula, including the cutoff,
            # with the derivative of the normalized damped amplitude.
            amp_log_derivative = POWER*(loggp+eta*loggpp)
            d_log_derivative = POWER*(dp/d+eta*(dpp/d-(dp/d)**2))
            for delta in (0,1.0e-6,1.0e-3):
                damp = delta*x**(8/3)*d
                amp = x**(-B)*exp(log_g-damp)
                l = amp_log_x-damp*d_log_x
                lprime = (POWER*eta*amp_log_derivative
                          -damp*(d_log_x*d_log_x+POWER*eta*d_log_derivative))
                amp_x = amp*l/x
                amp_xx = amp*(l*l-l+lprime)/x**2
                chi,chip,chipp = cutoff(x)
                full = A*(x*x*(chipp*amp+2*chip*amp_x+chi*amp_xx)
                          +2*x*(chip*amp+chi*amp_x)+chi*amp/2)
                # The uniform analytic estimate is on x^B times the residual.
                assert np.isfinite(full)
                max_quantum = max(max_quantum,abs(full)*x**B)
    assert max_eikonal<2e-9 and max_transport<2e-12 and max_damping<2e-12
    print("relative eikonal, transport, damping errors",
          max_eikonal,max_transport,max_damping)
    print("sample scaled quantum residual maximum",max_quantum)


def main():
    solution = solve_profiles()
    # Check the exact relation G² L = exp((4/3)j), derived from (7).
    for eta in (0,0.1,1,10,100,1000,10000,ETA_MAX):
        u,log_g,j,d = solution(eta)
        _,k,_,v,_,_,_,_,_,_,_ = coefficients(eta,u,log_g,j,d)
        assert u>0 and k>0 and d>0
        assert abs(2*log_g+log1p(POWER*eta*v)-POWER*j)<2e-9
        if eta>=100:
            print("eta",eta,"log coefficient diagnostic",eta*(k-ASYMPTOTIC*sqrt(eta)),
                  "current",v*exp(2*log_g),"d sqrt(eta)",d*sqrt(eta))
    u,log_g,j,d = solution(ETA_MAX)
    _,k,_,v,_,_,_,_,_,_,_ = coefficients(ETA_MAX,u,log_g,j,d)
    assert abs(ETA_MAX*(k-ASYMPTOTIC*sqrt(ETA_MAX))+1/(6*C))<2e-4
    assert abs(d*sqrt(ETA_MAX)-KAPPA/(2*(8*A/3)*ASYMPTOTIC))<1e-4

    j_infinity = v*exp(2*log_g)
    j_zero = 8*A*INITIAL/3
    # The derivative of the norm at the critical source also follows directly
    # by eta=t x^(4/3). The integrand's apparent singularity at zero cancels.
    def norm_integrand(eta):
        if eta<1e-8:
            return (4/3)*(8*A/3)*C*INITIAL**2
        return np.expm1(2*solution(eta)[1])/eta**2
    integral = quad(norm_integrand,0,1,epsabs=2e-9)[0]
    integral += quad(lambda z: norm_integrand(exp(z))*exp(z),
                     0,log(ETA_MAX),epsabs=2e-9)[0]
    integral -= 1/ETA_MAX   # leading far tail, G²-1 tends to -1
    norm_derivative = 3*integral/4
    assert abs(norm_derivative-(j_zero-j_infinity))<2e-6
    print("critical reference norm derivative",norm_derivative,
          "cutoff transport current",j_zero,
          "positive limiting squared-norm loss rate",j_infinity)
    check_local(solution)


if __name__=="__main__":
    main()
