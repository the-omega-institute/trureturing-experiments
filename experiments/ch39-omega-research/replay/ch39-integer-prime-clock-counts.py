"""Certify the twist for prime-square budget labels and critical-line weights."""
import json
from flint import arb, ctx


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def bounds():
    ctx.prec = 160
    pi = arb.pi()
    height = arb(3)*10**11
    y = arb(10)**10
    x = arb(10)**18
    h = arb(1)/40
    a = 1+h
    lorentz = 9+(height+2).log()/2
    vertical = 2*(96+3*(height+2).log())
    zero = (a**(arb(3)/2)+1)*4*lorentz/(3*h*y.sqrt())
    line = (a**(arb(5)/4)+1)*vertical/(h*y**(arb(3)/4))
    # (a^(2+it)-1)/(h(1+it)(2+it)) is an averaged pole.
    pole = (1+h/2)/arb(101).sqrt()
    err = y.log()**2/(8*pi*y.sqrt())
    err_a = a.sqrt()*(a*y).log()**2/(8*pi*y.sqrt())
    prime_bound = (zero+line+pole+h+err_a+3*err)/(1-err)
    check(prime_bound<arb('0.152'), 'log-weighted upper bound')

    # Elementary lower bound for sum_{p<=X} p^(-1/2), divided by sqrt(X)/log X.
    log_x = x.log()
    lower = 2*(1-x**(-arb(1)/4))-(5*log_x**2/(32*pi)+log_x**3/(48*pi))/x.sqrt()
    check(lower>arb('1.9999'), 'real mass lower bound')
    # For integer M>=1, floor(M sqrt(X/p)) >= M sqrt(X/p)/2.
    small_share = 4*log_x*(y/x).sqrt()/lower
    moment = prime_bound+small_share
    check(moment<arb('0.159959'), 'whole normalized prime moment')
    lam = arb(1)/20_000_000
    t_min = arb(29)/21
    curvature_average = arb('18.2125915802')-4*pi**2*lam*moment-3*pi**2*moment**2/t_min
    angle_average = 2*pi*lam*moment/(19*curvature_average)
    angle_trace = 2*pi*lam*moment/(19*arb('1.3457'))
    check(angle_average<arb('0.150e-9') and angle_trace<arb('1.966e-9'),'both models exclude first box')
    return {name:value.str(20) for name,value in (
        ('theta_relative_bound',prime_bound),('prime_mass_lower',lower),('small_label_share_upper',small_share),
        ('moment_upper',moment),('mean_phase_curvature_lower',curvature_average),
        ('mean_phase_angle_upper_turns',angle_average),('joint_trace_angle_upper_turns',angle_trace))}


if __name__=='__main__':
    print(json.dumps(bounds(),indent=2))
