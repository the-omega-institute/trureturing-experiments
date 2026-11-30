"""第 36 枚实际零点与相同行列式的双钟相位，在同一端点的两圈交点。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent
taylor = run_path(str(root/"ch39-sharp-gauge-taylor.py"))
transverse = run_path(str(root/"ch39-closed-down-transverse-roots.py"))
flow = taylor["flow"]
native = flow["native"]
q = flow["q"]


def shell():
    ctx.prec = 384
    native["refresh_geometry"]()
    six = native["six"]
    model = six["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    full = model["matrix"](0,{})
    def block(a, rr, cc):
        return type(a)([[a[i,j] for j in cc] for i in rr])
    light, rest = range(9), range(9,19)
    link = block(full,light,rest)
    correction = link*block(full,rest,rest).inv()*link.conjugate().transpose()
    def schur(ph):
        return block(model["matrix"](0,ph),light,light)-correction
    actual = model["phases"](acb.zeta_zero(36).imag)
    return model, schur, actual


def equal_determinant(schur, actual):
    target = schur(actual).det().real
    def phases(u):
        return {724:acb(-1),804:acb(0,arb.pi()*u).exp()}
    def difference(u):
        return schur(phases(u)).det().real-target
    a, b = q(".975"), q(".98")
    left = difference(a)
    assert not left.contains(0)
    increasing = left < 0
    assert (difference(b)>0 if increasing else difference(b)<0)
    for _ in range(120):
        mid = (a+b)/2
        sign = difference(mid)
        assert not sign.contains(0)
        if (sign < 0) == increasing:
            a = mid
        else:
            b = mid
    u = a.union(b)
    other = phases(u)
    assert difference(u).contains(0)
    assert not actual[724].imag.contains(0)
    print("同一行列式、另一相位角除以 π", target.str(16), u.str(17), flush=True)
    local = (schur(other).inv()[0,0]-schur(actual).inv()[0,0]).real
    assert not local.contains(0)
    print("另一相位减原相位的第零站势导数", local.str(15), flush=True)
    return other


def spectra(phases):
    six = native["six"]
    grids = six["grids"](37257,(632,804))+six["grids"](78597,(632,724,804))
    refs = [six["spectrum"](g,35,far) for g,far in grids]
    units = [sum(x.log() for x in row[:9])/9 for row in refs]
    def levels(ph):
        sources = [six["spectrum"](g,36,far,phases=ph) for g,far in grids]
        low = [(x.log()/2-arb(32).log()) for x in refs[4][:9]]
        high = [refs[4][9].log()/2-arb(32).log()]
        for unit,row in zip(units,sources):
            logs = [(x.log()+units[4]-unit)/2-arb(32).log() for x in row]
            low.extend(logs[:9])
            high.extend(logs[9:])
        assert len(low) == 117
        return low, min(x.lower() for x in high)
    return [levels(ph) for ph in phases]


def root_boxes(tables, *, resolution=64, rw_text="1e-12", rl_text="3e-11",
               center=("-.2495402729", "24.2058155715"), iterations=2):
    ctx.prec = 160
    roots = []
    for mass in tables:
        w, length = map(q, center)
        rows = transverse["crossing"]["projectors"]
        for _ in range(iterations):
            end = taylor["end"](mass,w,length,resolution)
            ds = [flow["dot"](row,end) for row in rows]
            w, length = (w-ds[0]).mid(), (length-ds[1]).mid()
        derivatives = transverse["sensitivity"](mass,flow["hull"]("-.251","-.249"),
                                                 flow["hull"]("24.15","24.27"))
        (a,c), (b,d) = derivatives
        assert a < 0 and c < 0 and b < 0 and d > 0
        rw, rl = radius = (q(rw_text), q(rl_text))
        end = taylor["end"](mass,w,length,resolution)
        for i,row in enumerate(rows):
            norm = sum(abs(int(i==j)-row[0]*u-row[2]*v)*radius[j]/radius[i]
                       for j,(u,v) in enumerate(derivatives))
            cost = norm+abs(flow["dot"](row,end))/radius[i]
            assert cost < 1
        wb, lb = w+arb(0,rw), length+arb(0,rl)
        assert q("-.251") < wb < q("-.249") and q("24.15") < lb < q("24.27")
        assert (wb+q(".25"))*(q(center[0])+q(".25")) > 0
        roots.append((wb,lb))
        print("已包围的唯一参数中心",w.str(19),length.str(19),flush=True)
    return roots


def verify():
    _, schur, actual = shell()
    roots = root_boxes(spectra((actual, equal_determinant(schur, actual))))
    dw = roots[1][0]-roots[0][0]
    dl = roots[1][1]-roots[0][1]
    dq = 1000*roots[0][1].exp()*dl.expm1()
    print("参数差、对数尺度差、能标差 GeV", *(flow["edges"](v) for v in (dw,dl,dq)))
    assert dw>q("9e-11") and dq < -5000


if __name__ == "__main__":
    verify()
