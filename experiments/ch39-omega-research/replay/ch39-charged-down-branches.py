"""在逐荷连续塔上允许右下型阈值逐层开启，认证原窄窗以外的解。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

charged = run_path(str(Path(__file__).with_name("ch39-continuum-charged-running.py")))
equal, flow, q = charged["equal"], charged["flow"], charged["q"]
high = charged["high"]


def same_site_inverse(model, height):
    phases = model["phases"](acb.zeta_zero(height).imag)
    size = len(model["V"])
    matrix = acb_mat(size, size)
    for i in range(size):
        matrix[i,i] = model["V"][i]
    for i,j,d,u in model["edges"]:
        matrix[i,i] += 1
        matrix[j,j] += 1
        matrix[i,j] = -(u*phases.get(d,1))**2
        matrix[j,i] = matrix[i,j].conjugate()
    assert model["sites"][0] == (1,5,29)
    return matrix.inv()[0,0].real


def root_box(tables, w0, l0, expected, *, refine=False):
    masses = (tables[0], high)
    w, ell = q(w0),q(l0)
    rw, rl = q("2e-6"), q("1e-4")
    wb, lb = w+arb(0,rw), ell+arb(0,rl)
    down = [m+flow["mass_shifts"](wb)[3] for m in tables[3]]
    assert all(not v.contains(0) for v in down)
    assert sum(v<0 for v in down) == expected
    (a,c),(b,d) = equal["transverse"]["sensitivity"](masses,wb,lb,4096,
                                                   species_light=tables,split_down=True)
    det = a.mid()*d.mid()-b.mid()*c.mid()
    rows = [(d.mid()/det,-b.mid()/det),(-c.mid()/det,a.mid()/det)]
    values = equal["taylor"]["end"](masses,w,ell,species_light=tables,split_down=True)
    f,g = values[0]-values[1], values[2]-values[1]
    enclosed = []
    for i,(u,v) in enumerate(rows):
        remainder = abs(int(i==0)-u*a-v*c)*rw + abs(int(i==1)-u*b-v*d)*rl
        cost = (abs(u*f+v*g)+remainder)/(rw,rl)[i]
        assert cost < 1
        if refine:
            enclosed.append((w,ell)[i]-u*f-v*g+arb(0,remainder.upper()))
    if refine:
        # 用已覆盖原盒的雅可比反复收紧真根，每步在新的中点重算规范偏差。
        for _ in range(5):
            wb,lb = enclosed
            if wb.rad() < q("1e-10"):
                break
            wm,lm = wb.mid(),lb.mid()
            values = equal["taylor"]["end"](masses,wm,lm,species_light=tables,split_down=True)
            f,g = values[0]-values[1], values[2]-values[1]
            for i,(u,v) in enumerate(rows):
                error = abs(int(i==0)-u*a-v*c)*wb.rad()+abs(int(i==1)-u*b-v*d)*lb.rad()
                new = (wm,lm)[i]-u*f-v*g+arb(0,error.upper())
                enclosed[i] = (wb,lb)[i].intersection(new)
        return tuple(enclosed)
    return wb, lb


def verify():
    model, _, _ = equal["shell"]()
    ref = charged["spectra"](model, 35)
    centers = {36: [("-.26497683","24.5592179",15),("-.2790625","25.1247808",79),
                    ("-.4309725","28.6365238",117)],
               43: [("-.25020127","24.1416711",0)]}
    for h, group in centers.items():
        target = charged["spectra"](model, h)
        tables = [r+12*t for r,t in zip(ref,target)]
        static = same_site_inverse(model, h)
        for w0,l0,expected in group:
            wb, lb = root_box(tables, w0, l0, expected)
            scale = 1000*lb.exp()
            exchange = static*(32/scale*(1+4*wb)/(1-wb))**2
            intervals = {15:("4.54e-27","4.55e-27"), 79:("5.40e-27","5.41e-27"),
                         117:("1.49e-28","1.50e-28"), 0:("1.44e-31","1.51e-31")}
            lo, hi = map(q, intervals[expected])
            assert lo < exchange < hi
            print(h, "开启右下型层数", expected, "质量参数", wb.str(9),
                  "匹配尺度 GeV", scale.str(9), "归一同站色交换系数", exchange.str(6), flush=True)


if __name__ == "__main__":
    verify()
