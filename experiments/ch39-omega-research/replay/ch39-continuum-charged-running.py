"""按各物种的六倍超荷读取连续弧谱，检验原低能参数窗的规范匹配。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

arc = run_path(str(Path(__file__).with_name("ch39-continuum-arc-two-loop.py")))
equal = arc["equal"]
q, flow = equal["q"], equal["flow"]
charges = (1, -4, 6, 2, -3)
high = arb(20000).log()/2-arb(32).log()


def phase_spectra(model, phases, *, radius_text="1e-8"):
    return [[v.log()/2-arb(32).log() for v in
             arc["light_levels"](model, phases, charge=k, scan=(0, 16), heavy_bound=arb(20000),
                                 radius_text=radius_text)]
            for k in charges]


def spectra(model, height, *, radius_text="1e-8"):
    return phase_spectra(model, model["phases"](acb.zeta_zero(height).imag),radius_text=radius_text)


def endpoint(tables, w, length):
    return equal["taylor"]["end"]((tables[0], high), w, length, species_light=tables)


def verify():
    model, _, _ = equal["shell"]()
    reference = spectra(model, 35)
    wbox = flow["hull"]("-.251", "-.249")
    lbox = flow["hull"]("24.15", "24.27")
    rows = equal["transverse"]["crossing"]["projectors"]
    for height in range(36,44):
        target = spectra(model, height)
        tables = [r+12*t for r,t in zip(reference,target)]
        def jacobian(w, ell):
            return equal["transverse"]["sensitivity"]((tables[0], high), w, ell,
                                                       species_light=tables)
        derivatives = jacobian(wbox, lbox)
        (a, c), (b, d) = derivatives
        assert a < 0 and c < 0 and b < 0 and d > 0
        if height in (36,43):
            # 每个真根满足以中点为基点的区间牛顿包围式，两偏差的均值矩阵可分别取行。
            w, ell = wbox, lbox
            for _ in range(5):
                wm, lm = w.mid(), ell.mid()
                values = endpoint(tables, wm, lm)
                f, g = values[0]-values[1], values[2]-values[1]
                (a,c),(b,d) = derivatives if _ == 0 else jacobian(w,ell)
                det = a*d-b*c
                assert det < 0
                wn = wm-(d*f-b*g)/det
                ln = lm-(-c*f+a*g)/det
                if not w.overlaps(wn) or not ell.overlaps(ln):
                    break
                w, ell = w.intersection(wn), ell.intersection(ln)
            else:
                raise AssertionError("未能排除参数窗")
            print(height, "根与窗口分离", wn.str(7), ln.str(8), flush=True)
            continue
        w, ell = q("-.25"), q("24.21")
        for _ in range(6):
            values = endpoint(tables, w, ell)
            dw, dl = [flow["dot"](row, values) for row in rows]
            w, ell = (w-dw).mid(), (ell-dl).mid()
        rw, rl = radius = q("1e-8"), q("4e-7")
        values = endpoint(tables, w, ell)
        for i,row in enumerate(rows):
            norm = sum(abs(int(i==j)-row[0]*u-row[2]*v)*radius[j]/radius[i]
                       for j,(u,v) in enumerate(derivatives))
            assert norm+abs(flow["dot"](row,values))/radius[i] < 1
        wb, lb = w+arb(0,rw), ell+arb(0,rl)
        assert wbox.contains(wb) and lbox.contains(lb)
        assert not (wb+q(".25")).contains(0)
        assert (wb+q(".25") < 0) == (height == 39)
        assert q("3.19e13") < 1000*lb.exp() < q("3.36e13")
        print(height, "逐荷连续弧的窗内唯一根", wb.str(12), (1000*lb.exp()).str(12), flush=True)


if __name__ == "__main__":
    verify()
