"""Positive-current tail-averaging check in the exact outgoing transport model."""

from math import exp, sqrt
from scipy.integrate import quad

KAPPA = 2.0


def density(t, ell, delta):
    """Exact outgoing path for initial amplitude exp(-ell)."""
    if ell == 0:
        return 0.0 if delta and t else exp(-2*t)
    return exp(-2*(ell+t)-delta*KAPPA*t/(2*ell*(ell+t)))


def step(value):
    if value <= .5:
        return 0.0
    if value >= 4.0:
        return 1.0
    s=(value-.5)/3.5
    a,b=exp(-1/s),exp(-1/(1-s))
    return a/(a+b)


def norm(t,delta):
    return quad(lambda ell:density(t,ell,delta),0,float("inf"),
                epsabs=2e-11)[0]


def loss(t,delta):
    # Change variable ell=delta/r to resolve the narrow damping layer.
    if not delta:
        return exp(-2*t)
    return (KAPPA/2)*quad(lambda r:density(t,delta/r,delta) if r else 0,
                           0,float("inf"),epsabs=2e-11)[0]


def tail(t,delta,radius):
    # ell=z/R², and physical x=(2 ell)^-1/2.
    def integrand(z):
        if z==0:
            return density(t,0,delta)
        return step(1/sqrt(2*z))*density(t,z/radius**2,delta)
    return quad(integrand,0,2,epsabs=2e-11)[0]/radius**2


def main():
    left,right=.25,.80
    final_delta=1e-5
    for delta in (1e-2,1e-3,1e-4,final_delta):
        integral_loss=quad(lambda t:loss(t,delta),left,right,epsabs=4e-10)[0]
        norm_loss=norm(left,delta)-norm(right,delta)
        assert abs(norm_loss-integral_loss)<2e-8
        point_loss=loss(.5,delta)
        error=abs(point_loss-exp(-1))
        print("delta",delta,"norm balance error",abs(norm_loss-integral_loss),
              "pointwise loss error",error)
        for radius in (4,8,16,32):
            for t in (.25,.50,.65):
                h=.1
                current=tail(t,delta,radius)
                average=quad(lambda a:tail(a,delta,radius),t,t+h,epsabs=2e-10)[0]/h
                future_loss=norm(t,delta)-norm(t+h,delta)
                assert current<=average+future_loss+3e-10
                assert radius**2*current<=2*exp(-2*t)+1e-10
    assert abs(loss(.5,final_delta)-exp(-1))<1e-3
    print("All tail averaging and scaled-tail bounds passed.")


if __name__=="__main__":
    main()
