"""五窗全中所需的内频范围，以及靠近目标频带的一个共同单极构造。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def phase_shift(t, reference, cap):
    # 优化 atan(kx)-atan(x)；极端 k=(reference-cap)/(t-cap)。
    limit = ((reference-t)/(2*((reference-cap)*(t-cap)).sqrt())).atan()
    return arb(0).union(limit)


def data(modes, height, reference, eps, cap):
    pi = arb.pi()
    left, right = height-eps, height+eps
    domain = left.union(right)
    window_shift = phase_shift(domain, reference, cap)

    def folded(offset):
        value = domain + offset
        floor = value.floor().unique_fmpz()
        assert floor is not None
        band = pi*(value-floor)-2*window_shift
        assert 0 < band < pi
        return band

    rows = []
    for k in range(8):
        t = (left + eps*k/4).union(left + eps*(k+1)/4)
        shift = phase_shift(t, reference, cap)
        width = 2*(shift.upper()-shift.lower())
        error = (-width).union(width)
        _, sigmas = modes(t)
        rows.append((2*pi*(t+arb(".5"))-4*shift, error, [s*s for s in sigmas]))
    return folded(arb(".5")), folded(arb(0)), rows


def all_five_possible(windows, s, t, v):
    total = t + v
    for dark, excess, rows in windows:
        if s.overlaps(dark) or t.overlaps(excess):
            continue
        for beta, error, squared in rows:
            first = (beta-total).cos()
            diff = (t-v+error).cos()
            mix = (total-2*s+error).cos()
            if any((first+(1-q)*diff-q*mix).contains(0) for q in squared):
                break
        else:
            return False
    return True


def verify():
    root = Path(__file__).resolve().parent
    degree = run_path(str(root/"ch39-degree-class-resonances.py"))
    uniform = run_path(str(root/"ch39-uniform-port-resonances.py"))
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    centers = {n: acb.zeta_zero(n).imag for n in range(11428, 11435)}
    eps = arb(".005")
    cap = centers[11429] - eps - 20
    windows = [data(modes, centers[n], centers[11431], eps, cap) for n in range(11429,11434)]
    degree["exclude_angle_boxes"](lambda s, t, v: all_five_possible(windows, s, t, v))
    print("全部极点在该高度及以下时排除五窗", cap.str(15))
    pole = arb("11087.98")
    distance = centers[11429] - eps - pole
    assert arb(".1554") < distance < arb(".1555")

    def branches(t):
        x, y = arb("2.3")/(t-pole), arb(".7")/(t-pole)
        c, b, labels = uniform["branch_data"](modes, t)
        dark = (arb.pi()*(t+arb(".5"))-2*y.atan()).sin()
        return [(1-x*y)*c+(x+y)*b-(1+x*y)*l for l in labels] + [dark]

    for n, label in ((11429,2), (11430,1), (11431,7), (11432,0), (11433,4)):
        lo, hi = (branches(t)[label] for t in (centers[n]-eps, centers[n]+eps))
        assert lo*hi < 0
        print(n, "同一分支两端", lo.str(9), hi.str(9))
    for n in (11428, 11434):
        start = centers[n] - eps
        for k in range(16):
            t = (start+eps*k/8).union(start+eps*(k+1)/8)
            assert not (t-pole).contains(0)
            assert all(not r.contains(0) for r in branches(t))
        print(n, "整窗排除")


if __name__ == "__main__":
    verify()
