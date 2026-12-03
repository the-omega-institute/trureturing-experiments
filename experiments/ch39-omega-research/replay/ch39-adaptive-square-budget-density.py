"""An explicit finite upper bound for exceptional zeta ordinates in one height block."""
import json
from flint import arb,ctx


def check(test, explanation):
    if not test:
        raise ArithmeticError(explanation)


def certificate():
    ctx.prec=192
    pi=arb.pi()
    # H=2^(2^20) and K=2^216. All computations retain logarithmic sizes.
    u=(2**20)*arb(2).log()
    H=arb(2)**(2**20)
    K=arb(2)**216
    Y=arb(2)**72
    X0=u**12
    Y0=u**4
    check(K<X0 and Y**3==K,'finite cutoff split')
    eps=arb('0.1')
    pole_height=2*H
    P=9+(pole_height+3).log()/2
    I=2*(96+3*(pole_height+2).log())
    h=arb('0.02')
    a=1+h
    def relative_error(y):return y.log()**2/(8*pi*y.sqrt())
    e=relative_error(Y0)
    ea=a.sqrt()*(a*Y0).log()**2/(8*pi*Y0.sqrt())
    c=((a**(arb(3)/2)+1)*4*P/(3*h*Y0.sqrt())+(a**(arb(5)/4)+1)*I/(h*Y0**(arb(3)/4))
       +(a*a+1)/(h*H**2)+h+ea+3*e)/(1-e)
    def short_share(x,y):
        return 2*x.log()*(y/x).sqrt()/(1-relative_error(x))
    far=c+short_share(X0,Y0)
    mid=eps+short_share(K,Y)
    total=arb(0)
    j=72
    while arb(2)**j<=X0:
        B=arb(2)**j
        N=2*B
        count_lower=B*(1-relative_error(B))/B.log()
        total+=(arb(5)/2)*(P/u)*(1+4*N*(1+N.log())/H)*(1+N.log()**2)*(j+2)**2*N/(eps*count_lower)**2
        j+=1
    zero_angle=arb('2.230e-9')*19*arb('1.3457')/(2*pi/20_000_000)
    check(max(mid,far)<zero_angle and total<arb('4.04e-9'),'finite block bound')
    return dict(log2_H=2**20,log2_min_budget=216,first_dyadic_power=72,last_dyadic_power=j-1,
                midpoint_mean_upper=mid.str(15),far_mean_upper=far.str(15),
                necessary_mean_for_first_box=zero_angle.str(15),exception_count_over_H_log_H=total.str(15))


if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
