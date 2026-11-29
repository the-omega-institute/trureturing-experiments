"""低内频的严格连续结点，两个不同汤川味的并谱覆盖五个实际零点窗。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    root = Path(__file__).resolve().parent
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    branches = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    inputs = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    centers = {n:acb.zeta_zero(n).imag for n in range(11428,11435)}
    eps, mass = arb(".005"), arb(".02143")
    low, high = arb(2612342), arb(2640172)
    delta = high-low
    yukawas = [arb(c)+arb(0,arb(w)) for c,w in zip(inputs["CENTERS"][:6],inputs["WIDTHS"][:6],strict=True)]
    ordered = [yukawas[j] for j in (0,3,4,1,5,2)]
    ratio = arb("4.47")
    assert all(b.lower()**2/a.upper()**2 > ratio for a,b in zip(ordered[:-1],ordered[1:],strict=True))
    w_low, w_high = delta/(ratio-1), delta*ratio/(ratio-1)
    assert low-w_low > 0

    def needed(t):
        c,s,labels = branches(modes,t)
        assert not s.contains(0)
        return [(lam-c)/s for lam in labels]

    def reaction(t, heavy):
        spring, weight = (high,w_high) if heavy else (low,w_low)
        base = spring/t-mass*t
        error = weight*300**2/(t*(t-300)*(t+300))
        return base+arb(0).union(error)

    for n,heavy,label in ((11429,True,0),(11430,False,4),(11431,False,5),
                          (11432,True,6),(11433,True,1)):
        h = centers[n]
        left, right = h-eps, h+eps
        a = reaction(left,heavy)-needed(left)[label]
        b = reaction(right,heavy)-needed(right)[label]
        assert a > 0 and b < 0
        print(n,"重味" if heavy else "轻味","两端符号余量",a.lower().str(7),(-b.upper()).str(7))
    # 选 c,t 标定时，另外四味的谱权至多为 8，整个边际盒皆如此。
    largest_light = ordered[-2].upper()
    smallest_top = yukawas[2].lower()
    largest_charm = yukawas[1].upper()
    assert delta*largest_light**2/(smallest_top**2-largest_charm**2) < 8
    for n in (11428,11431,11432,11434):
        lo = centers[n]-eps
        for k in range(32):
            t = (lo+eps*k/16).union(lo+eps*(k+1)/16)
            levels = needed(t)
            if n in (11428,11434):
                for heavy in (False,True):
                    assert all(not reaction(t,heavy).overlaps(level) for level in levels)
                base = low/t-mass*t
                others = base+arb(-8).union(arb(8))/t+arb(0).union(8*300**2/(t*(t-300)*(t+300)))
                assert all(not others.overlaps(level) for level in levels)
            else:
                sign = -1 if n==11431 else 1
                assert all(sign*level>0 for level in levels)
        print(n,"两味留出整窗排除" if n in (11428,11434) else "调用单味单调性的整窗符号已核实")


if __name__ == "__main__":
    verify()
