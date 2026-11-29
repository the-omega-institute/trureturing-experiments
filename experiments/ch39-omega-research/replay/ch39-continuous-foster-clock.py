"""严格结点连续的无耗散公共负载，五窗命中所必需的带内极点数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    root = Path(__file__).resolve().parent
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    branch_data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    centers = {n: acb.zeta_zero(n).imag for n in range(11428,11435)}
    eps = arb(".005")
    poles = ((arb("11090.17"),arb("1.36")), (arb("11088.01"),arb(".32")))
    mass, stiffness = arb(".075"), arb(9216430)
    assert centers[11431]+eps < poles[0][0] < centers[11432]-eps
    assert centers[11428]+eps < poles[1][0] < centers[11429]-eps

    def required(t):
        cosine, sine, labels = branch_data(modes, t)
        assert not sine.contains(0)
        return [(lam-cosine)/sine for lam in labels]

    def residuals(t):
        x = stiffness/t-mass*t
        for pole, weight in poles:
            assert not (t-pole).contains(0)
            x += weight*t/((t-pole)*(t+pole))
        return [x-level for level in required(t)]

    def cells(n, count):
        lo = centers[n] - eps
        return [(lo+2*eps*k/count).union(lo+2*eps*(k+1)/count) for k in range(count)]

    for n, sign in ((11431,-1),(11432,1)):
        for t in cells(n, 16):
            assert all(sign*value>0 for value in required(t))
        print(n, "全窗全部允许的结点反应符号", sign)

    for n, label in ((11429,0),(11430,5),(11431,5),(11432,2),(11433,2)):
        h = centers[n]
        lo, hi = (residuals(t)[label] for t in (h-eps,h+eps))
        assert lo*hi < 0
        print(n, "固定分支窗端残差", lo.str(10), hi.str(10))
    for n in (11428,11434):
        for t in cells(n, 32):
            assert all(not v.contains(0) for v in residuals(t))
        print(n, "整窗排除")


if __name__ == "__main__":
    verify()
