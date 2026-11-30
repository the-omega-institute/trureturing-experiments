"""原十九站实际双钟曲率对正质量平移的有理函数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

here = Path(__file__).resolve().parent
ward = run_path(str(here / "ch39-native-clock-ward-curvature.py"))
interpolate = run_path(str(here / "ch39-native-determinant-axis-response.py"))["interpolate"]
shell = ward["shell"]


def polynomials(n, charge):
    t = acb.zeta_zero(n).imag
    def angle(d):
        return (1-arb(d)/(2*shell["R"])).acos()
    clocks = {d:angle(d)-angle(244) for d in (724,804)}
    phases = {d:acb(0,t*v).exp() for d,v in clocks.items()}
    h, current, contact = [acb_mat(19,19) for _ in range(3)]
    for i, p in enumerate(shell["sites"]):
        s = sum(p)
        h[i,i] = 20000*(s-35)*(s-49)**2-6-arb(2)*(s-35)/7
    for i,j,d,_ in shell["edges"]:
        u = shell["unit"](i,j)*(-1 if d==200 else 1)*phases.get(d,1)
        rate = charge*clocks.get(d,0)
        h[i,i] += 1
        h[j,j] += 1
        for a,z in ((h,-u**charge), (current,-acb(0,rate)*u**charge),
                    (contact,rate**2*u**charge)):
            a[i,j], a[j,i] = z, z.conjugate()
    values, firsts, seconds = [], [], []
    for m in range(20):
        a = acb_mat(h)
        for i in range(19):
            a[i,i] += m
        det = a.det()
        assert det.imag.contains(0)
        values.append(det.real)
        if m <= 16:
            g = a.inv()
            b = g*current
            d1 = b.trace()
            d2 = (g*contact-b*b).trace()+d1*d1
            firsts.append((det*d1).real)
            seconds.append((det*d2).real)
    determinant, dt, dtt = map(interpolate,(values,firsts,seconds))
    assert determinant.degree()==19 and all(c>0 for c in determinant.coeffs())
    assert determinant[19].contains(1)
    numerator = determinant*dtt-dt*dt
    assert numerator.degree() == 35
    return numerator, determinant**2


def variations(p):
    signs = []
    for c in p.coeffs():
        assert c>0 or c<0
        signs.append(c>0)
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def curvature(pair, m):
    return pair[0](m)/pair[1](m)


def weighted_sum(row):
    num, den = arb_poly([0]), arb_poly([1])
    for q, weight in zip(ward["charges"], ward["multiplicities"]):
        a, b = row[q]
        num, den = num*b+weight*a*den, den*b
    return num, den


def compare(a, b, ratio):
    return a[0]*b[1]*ratio-b[0]*a[1]


def bracket_zeros(p, bounds):
    assert variations(p) == len(bounds)
    for left, right in bounds:
        assert p(arb(left))*p(arb(right)) < 0


def at_interval(pair, m):
    # 在根盒的中心展开一次，保留换号点附近分子抵消的精度。
    p, d = pair
    c = m.mid()
    value = curvature(pair,c)
    derivative = (p.derivative()*d-p*d.derivative())(m)/d(m)**2
    return value + (m-c)*derivative


def verify():
    ctx.prec = 1024
    ratios = ward["returns"]["expected_ratios"]
    speeds = {n:arb(ratios[n][1],arb(".000001"))**2 if n in ratios else arb(1)
              for n in ward["heights"]}
    table = {}
    for n in ward["heights"]:
        row = {q:polynomials(n,q) for q in ward["charges"]}
        row["gen"] = weighted_sum(row)
        table[n] = row
    source, target = table[36], table[5457]
    source_zeros = {1:[("201285.81","201285.82")], -3:[("206348.47","206348.48")]}
    target_zeros = {1:[("2.9581","2.9582"),("201250.34","201250.35")],
                    6:[(".06071",".06072")], -3:[("2.1455","2.1457"),("206098.76","206098.77")]}
    mass_boxes = {1:("201269.72467","201269.72474"), -3:("206237.87619","206237.87649"),
                  "gen":("1353297","1353368")}
    for q in (*ward["charges"],"gen"):
        a, b = source[q],target[q]
        for pair, roots in ((a,source_zeros),(b,target_zeros)):
            bracket_zeros(pair[0],roots.get(q,[]))
        delta = compare(b,a,speeds[5457])
        # 带目标误差的系数用于 Descartes；直接按两份曲率求端点符号以保留共同目标。
        assert delta[0] < 0 and variations(delta)==int(q in mass_boxes)
        limit = (b[0][b[0].degree()]/b[1][b[1].degree()])/(
            a[0][a[0].degree()]/a[1][a[1].degree()])
        print("表示", q, "高质量相对曲率极限",limit.str(10))
        if q not in mass_boxes:
            assert all(c < 0 for c in delta.coeffs())
            continue
        l, u = map(arb,mass_boxes[q])
        assert speeds[5457]*curvature(b,l)-curvature(a,l) < 0
        assert speeds[5457]*curvature(b,u)-curvature(a,u) > 0
        m = l.union(u)
        base = at_interval(a,m)
        assert base>0 and at_interval(b,m)>0
        results = {n:speeds[n]*at_interval(table[n][q],m)/base for n in ward["heights"]
                   if n not in (36,5457)}
        print("唯一配平质量、参考曲率",mass_boxes[q],base.str(8),
              "其余九处修正平方比",[(n,v.str(7)) for n,v in results.items()],flush=True)
        bounds = {1:("1.0813","1.0815"),-3:("1.0489","1.0492"),"gen":("1.211","1.213")}
        lower,upper = map(arb,bounds[q])
        assert lower < results[6447] < upper
        if q=="gen":
            assert arb(".834") < results[3539] < arb(".836")
    # 直接比较 K_1342 - (233/200) K_3539。
    lo, hi = table[1342]["gen"], table[3539]["gen"]
    sep = lo[0]*hi[1]-arb(233)/200*hi[0]*lo[1]
    assert sep.degree()==377 and all(c>0 for c in sep.coeffs())
    print("共享任意正质量测度，1342 与 3539 的误差下界", (arb(33)/433).str(12))


if __name__=="__main__":
    verify()
