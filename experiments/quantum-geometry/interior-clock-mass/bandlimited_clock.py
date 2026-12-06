"""An equilibrium shell frequency band forces a fourth clock visibility."""
from decimal import Decimal as D, localcontext
from math import atanh, cos, exp, log, pi, sqrt, tanh

from clock_noise_response import holds, moments
from released_shell_clock import modes


def gibbs_margin(loss, angle, imbalance):
    """Observed left side minus the lower bound, using only four holds."""
    phase_gap = 3*angle[2]-3*angle[1]-angle[3]
    combination = 2*loss[4]-7*loss[3]+5*loss[2]+7*loss[1]
    return phase_gap-2*imbalance*combination/(3*sqrt(3))


def shell_modes(ell, imbalance):
    # Make the ratio of outer to inner squared mass-normalized force correct
    # for relative equilibrium occupations at frequencies in ratio 1:3.
    high = 1 if imbalance == 1 else tanh(3*atanh(imbalance))
    target_ratio = D(8)/27*D(str(imbalance))/D(str(high))
    x = D('0.7')
    y_squared = D('0.745')
    factor = x*x*(1-x)/(32*y_squared)
    outer_root = y_squared.sqrt()*target_ratio/(target_ratio+factor)
    freqs, strengths, frozen = modes(3,outer_root,D('0.05'))
    assert abs(strengths[1]/strengths[0]-float(target_ratio))<1e-14
    gain = ell*high*freqs[0]**3/(3*strengths[0])
    step = pi/freqs[0]
    source = [(w*step,gain*strength/w**3,(1/g-1)/2)
              for w,strength,g in zip(freqs,strengths,(high,imbalance))]
    return float(outer_root), holds(source,4,-gain*frozen*step)


def main():
    ell = -log(3/8)
    tuned = sqrt(3)/(4*ell)
    for g in (1,tuned,0.2):
        root,(loss,angle) = shell_modes(ell,g)
        cs = moments(loss,angle)
        d = [2*v.imag for v in cs[1:]]
        assert max(abs(loss[j]-j*ell) for j in range(4))<1e-13
        assert abs(loss[4]-2*ell)<1e-13 and abs(d[2])<1e-13
        assert max(abs(v-4*ell*g/sqrt(3)) for v in d[:2])<1e-13
        assert abs(gibbs_margin(loss,angle,g))<1e-12
        print(f"outer root {root:.9f}, imbalance {g:.9f}: first curvatures "
              f"{d[0]:.9f}, {d[1]:.9f}, {d[2]:.9f}; V4={exp(-loss[4]):.9f}")
    # Verify all pointwise terms, hence arbitrary positive mixtures, away
    # from the tuned junction as well.
    for tau in (0.02,0.3,1,3,20):
        sources = [(j*pi/128,1,(1/tanh(tau*j*pi/128)-1)/2) for j in range(1,129)]
        for source in sources:
            loss,angle = holds([source],4,0.63)
            assert gibbs_margin(loss,angle,tanh(tau*pi/3)) > -2e-12
    # Difference-branch visibility calibrates relative force signs on the same modes.
    signed = [(0.72,0.6,-0.4),(1.8,0.3,0.5),(pi,0.7,0.18)]
    tau = 0.54
    def signal(weight):
        return holds([(u,weight(fa,fb),(1/tanh(tau*u)-1)/2) for u,fa,fb in signed],4,0)
    averaged_loss,_ = signal(lambda fa,fb:(fa*fa+fb*fb)/2)
    difference_loss,_ = signal(lambda fa,fb:(fa-fb)**2)
    _,cross_angle = signal(lambda fa,fb:fa*fb)
    assert gibbs_margin(averaged_loss,cross_angle,tanh(tau*pi/3)) >= -4*difference_loss[1]

    loss = [k*ell for k in range(5)]
    angle = [0.61*k+k*(k-1)/2 for k in range(5)]
    assert abs(gibbs_margin(loss,angle,tuned)+2/3)<1e-12
    epsilon = 0.02
    necessary = 2*0.4*(4*ell-21*epsilon)/(3*sqrt(3))
    assert 7*epsilon < necessary
    assert 2*pi-1-4*epsilon > 4*(ell+epsilon)
    c, h = 2*ell,0.5
    leak = (sqrt(h*h+c*c)*cos(pi/4)-h)/(3*c)
    print(f"four geometric holds at d=1: required gap >= {2/3:.9f} rad at tuned temperature")
    print(f"with 0.02 errors and imbalance >= 0.4: required >= {necessary:.9f}, measured <= {7*epsilon:.3f}")
    print(f"data require at least {leak:.6f} folded lower-half spectral weight")
    print("checked 640 independent Gibbs modes")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 82
        main()
