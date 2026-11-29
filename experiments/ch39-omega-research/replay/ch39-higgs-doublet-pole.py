"""同一个 Higgs 顶角产生共同左手极点留数所需的最小右手味条件数。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx


def norm_bounds(a):
    row_floor = max(sum(abs(a[i,j])**2 for j in range(3)).sqrt().lower() for i in range(3))
    col_floor = max(sum(abs(a[i,j])**2 for i in range(3)).sqrt().lower() for j in range(3))
    return max(row_floor,col_floor), sum(abs(x)**2 for x in a.entries()).sqrt().upper()


def norm_center(a):
    roots = (a*a.conjugate().transpose()).eig(algorithm="rump")
    assert all(z.imag.contains(0) and z.real > 0 for z in roots)
    return max(z.real for z in roots).sqrt()


def verify():
    root = Path(__file__).resolve().parent
    ctx.prec = 192
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    ckm = run_path(str(root/"ch39-flavour-symmetry-gap.py"))["ckm"]
    for full_box in (False,True):
        x = [arb(c)+(arb(0,arb(w)) if full_box else 0)
             for c,w in zip(physical["CENTERS"],physical["WIDTHS"],strict=True)]
        up, down = x[:3], x[3:6]
        v = acb_mat(ckm(*(theta.sin() for theta in x[6:9]),x[9]))
        t = acb_mat([[v[i,j]*down[j]/up[i] for j in range(3)] for i in range(3)])
        inverse = acb_mat([[v[j,i].conjugate()*up[j]/down[i] for j in range(3)] for i in range(3)])
        if full_box:
            lo,hi = norm_bounds(t)
            l_inv,h_inv = norm_bounds(inverse)
            assert lo*l_inv > arb("6830.94") and hi*h_inv < arb("8454.08")
            print("十项输入独立边际盒的全域范围", (lo*l_inv).str(11),(hi*h_inv).str(11))
        else:
            best = norm_center(t)*norm_center(inverse)
            assert arb("7661.16713293") < best < arb("7661.16713295")
            print("实测混合中心的锐条件数", best.str(16))
            ratios = [d/u for d,u in zip(down,up,strict=True)]
            assert arb("134.99764") < max(ratios)/min(ratios) < arb("134.99766")


if __name__ == "__main__":
    verify()
