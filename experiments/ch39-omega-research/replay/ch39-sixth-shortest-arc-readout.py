"""完整对角壳最短弧的第六谐波，无量纲平移为零的算术判据和有限零点证书。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
geometry = run_path(str(here/"ch39-global-shortest-shell-chord.py"))
prime = run_path(str(here/"ch39-smoothed-prime-unification.py"))
finite = run_path(str(here/"ch39-finite-zero-two-loop-roots.py"))
window = run_path(str(here/"ch39-all-pairs-finite-zero-window.py"))


def tail(cutoff, upper_freq):
    end = 3*cutoff
    sigma = arb(end+1)
    xi = 1/sigma+1/(sigma-1)-arb.pi().log()/2+(sigma/2).digamma()/2
    correction = 1+(1+arb(1)/end)**2
    imag = (arb(1)/768).sinh()**2
    error = (1+imag)**6*correction*end*xi/(arb(end)/384)**12
    previous = window["count_zeros"](cutoff)
    for left in range(cutoff,end,25):
        current = window["count_zeros"](left+25)
        amplitude = abs((arb(left+12.5,12.5)/384).sin()).upper()
        error += 2*(current-previous)*(amplitude**2+imag)**6/(arb(left)/384)**12
        previous = current
    return (error*(upper_freq/2).cosh()).upper()


def sum_zeros(f, ordinates):
    return sum(2*(t/384).sinc()**12*(f*t).cos() for t in ordinates)


def verify():
    ctx.prec = 144
    cutoff, order, width = 700, 12, arb(1)/32
    assert arb(2).sqrt()*arb.pi()/46 < arb(1)/10
    low_freq = 12*(arb(1)/20).asin()
    assert low_freq+width < arb(2).log()
    candidates = {}
    for u in range(1,530,2):
        length = geometry["shortest_above_floor"](u)
        if length is None:
            continue
        freq = 12*((arb(length.numerator)/length.denominator).sqrt()/2).asin()
        assert width < freq < arb("4.1")
        atoms = prime["prime_band"](freq)
        amplitude = sum(arb(prime["prime_base"](v)).log()/arb(v).sqrt()*finite["density"](g,order)
                        for v,(g,_) in atoms.items())
        candidates[u] = freq, amplitude
    assert set(candidates)=={3,5,7,9,11,13,15,17,19,23,41}
    assert all(amp < arb(".002") or amp > arb(13)
               for u,(_,amp) in candidates.items() if u!=17)
    assert arb("1.5172") < candidates[17][1] < arb("1.5173")
    theta = candidates[17][0]/6
    assert 5*theta+width < arb(2).log()
    assert abs(6*theta-arb(2).log()) < width

    error = tail(cutoff,arb("4.1"))
    assert error < arb(".155")
    count = window["count_zeros"](cutoff)
    assert count==414
    zeros = acb.zeta_zeros(1,count)
    assert len(zeros)==count and all(z.real == arb(1)/2 for z in zeros)
    ordinates = [z.imag for z in zeros]
    assert 0<ordinates[0] and ordinates[-1]<cutoff and all(t<s for t,s in zip(ordinates,ordinates[1:]))
    for u,(freq,amplitude) in sorted(candidates.items()):
        observed = window["nonprime"](freq)-sum_zeros(freq,ordinates)
        assert abs(observed-amplitude)<error
        gap = arb(0,error)
        if u==17:
            assert arb(1) < amplitude+gap < arb(2)
            assert arb("1.52041")<observed<arb("1.52042")
        else:
            assert (amplitude+gap<1) or (amplitude+gap>2)
        print("奇对角参数、六次算术权、414枚正零点读数",u,arb(amplitude).str(11),observed.str(11))
    print("所有完整对角壳的统一临界带尾界",error.str(12))
    midpoint = run_path(str(here/"ch39-smooth-midpoints-global-shell.py"))
    ctx.prec = 192
    control = [midpoint["first_midpoint"]()]+[midpoint["control"]["smooth"](n) for n in range(2,416)]
    assert control[-1] < cutoff < midpoint["control"]["smooth"](416)
    freq = candidates[17][0]
    observed = window["nonprime"](freq)-sum_zeros(freq,control)
    linear = (freq/2).exp()*window["hyperbolic_window"](arb(1)/2)
    assert arb("2.7579") < observed < arb("2.7580")
    assert arb("1.4235") < linear < arb("1.4236")
    print("十九点壳换成平滑中点、线性素数主项",observed.str(13),linear.str(13))


if __name__=="__main__":
    verify()
