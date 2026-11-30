"""完整弧相对作用在两个真实交点的稳定性与共同裸势的最低次数。"""
from functools import lru_cache
from math import factorial, prod
from pathlib import Path
from runpy import run_path

from flint import arb

full = run_path(str(Path(__file__).with_name("ch39-full-relative-mass-stationarity.py")))
charged, branches, q = full["charged"], full["branches"], full["q"]


def narrow_pair(ref, cur, floor, trace_sum, low, high, need_prime):
    # 围住已认证质量参数导致的小谱参数区间，三点二次插值的余项。
    values, derivs = [], []
    for u in (low,(low+high)/2,high):
        if need_prime:
            a,ap = cur(u,second=True)
            b,bp = ref(u,second=True)
            derivs.append(u*(ap-bp))
        else:
            a,b = cur(u),ref(u)
        values.append(a-b)
    err = 2*trace_sum*((high-low)/(2*(floor+low)))**3
    def bound(v, error):
        coeff = [v[0], 2*v[1]-(v[0]+v[2])/2, v[2]]
        return min(x.lower() for x in coeff).union(max(x.upper() for x in coeff))+arb(0,error.upper())
    return bound(values,err), bound(derivs,7*err) if need_prime else arb(0)


def matched_phase_row(model, reference, current, ref_logs, logs, center, *, refine=False):
    interior = sum(model["rho"]*model["theta"](d)/6 for _,_,d,_ in model["edges"])
    w,_ = branches["root_box"]([a+12*b for a,b in zip(ref_logs,logs)],*center,117,refine=refine)
    shifts = charged["flow"]["mass_shifts"](w)
    slopes = {1:(5/(1+5*w),-25/(1+5*w)**2), 2:(-5/(1-5*w),-25/(1-5*w)**2),
              3:(-1/(1-w)-4/(1+4*w), -1/(1-w)**2+16/(1+4*w)**2)}
    parts = []
    for j,dim in ((1,3),(2,1),(3,3)):
        charge = charged["charges"][j]
        ref = full["trace_reader"](model,reference,charge)
        cur = full["trace_reader"](model,current,charge)
        trace_sum = (cur(arb(0))+ref(arb(0))+2*interior).upper()
        floor = (1024*min(ref_logs[j][0].lower(),logs[j][0].lower()).exp()**2).lower()
        scale = (2*shifts[j]).exp()
        b,db = slopes[j]
        parts.append((ref,cur,floor,trace_sum,scale,dim,b,db))
    return w, parts


def matched_rows(heights=(1649,236), *, refine=False, radius_text="1e-8"):
    model, _, _ = charged["equal"]["shell"]()
    def phases(h):
        return model["phases"](full["acb"].zeta_zero(h).imag)
    ref_logs = charged["spectra"](model,35,radius_text=radius_text)
    rows = []
    centers = {36:("-.4309725","28.6365238"), 236:("-.402443070","28.28389831"),
               1138:("-.425272032","28.56983308"), 1342:("-.443762234","28.77764667"),
               1649:("-.419100887","28.49569335"),2183:("-.411262446","28.39825680"),
               3539:("-.400407363","28.25728634"),4725:("-.4057631815","28.32904687"),
               5457:("-.4091570381","28.36991983"),6447:("-.4399724443","28.73382987"),
               7975:("-.4147667963","28.44110021"),8359:("-.4206680640","28.51197158"),
               8622:("-.4150806984","28.44498829")}
    for h in heights:
        logs = charged["spectra"](model,h,radius_text=radius_text)
        rows.append(matched_phase_row(model, phases(35), phases(h), ref_logs, logs, centers[h], refine=refine))
    return rows


def force_and_slope(parts, s):
    force, slope = arb(0), arb(0)
    for ref,cur,floor,trace_sum,scale,dim,b,db in parts:
        u = s/scale
        f, g = narrow_pair(ref,cur,floor,trace_sum,u.lower(),u.upper(),True)
        force += 2*s*dim*b*f/scale
        slope += 2*s*dim*((db-2*b*b)*f-2*b*b*g)/scale
    return force, slope


def cubic_curvature(rows, s):
    # a = -∂w F, r = -∂w² F。三次势在两个驻点处的总曲率之和已被这四个数固定。
    forces, slopes = zip(*(force_and_slope(parts,s) for _,parts in rows))
    width = rows[1][0]-rows[0][0]
    assert width > 0
    secant = (forces[1]-forces[0])/width
    return secant-(slopes[0]+slopes[1])/2


def negative_on_window(terms):
    def evaluate(s):
        total = arb(0)
        for ref,cur,floor,trace_sum,scale,A,B in terms:
            u = s/scale
            f,g = narrow_pair(ref,cur,floor,trace_sum,u.lower(),u.upper(),not B.is_zero())
            total += A*f+B*g
        return total

    # 全部区间共享边界节点。键是有理数，避免以近似浮点坐标复用。
    @lru_cache(None)
    def point(s):
        return evaluate(arb(s))

    rational = full["fmpq"]
    nodes = full["nodes"]
    lebesgue = rational(0)
    for k in range(256):
        low, high = rational(k,256), rational(k+1,256)
        bound = sum(prod(max(abs(low-v),abs(high-v))/abs(x-v) for v in nodes if v!=x)
                    for x in nodes)
        lebesgue = max(lebesgue,bound)
    assert lebesgue < 10
    cuts = [rational(0),rational(1,100)]
    while cuts[-1] < 1024:
        cuts.append(min(1024,2*cuts[-1]))
    pending = list(zip(cuts,cuts[1:]))
    covered = 0
    order = full["order"]
    while pending:
        a,b = pending.pop()
        values = [point(a+(b-a)*v) for v in full["nodes"]]
        coeff = [sum(w*v.mid() for w,v in zip(row,values)) for row in full["weights"]]
        err = arb(lebesgue)*max(v.rad() for v in values)
        for _,_,floor,trace_sum,scale,A,B in terms:
            radius = arb(b-a)/((order-1)*(scale*floor+arb(a)))
            err += (abs(A)+(2*order+1)*abs(B))*trace_sum*factorial(order-1)*radius**order
        if max(x.upper() for x in coeff)+err < 0:
            covered += 1
            continue
        assert b-a > rational(1,1000000), (float(a),values[0].str(6),max(x.upper() for x in coeff).str(6))
        mid = (a+b)/2
        pending.extend(((a,mid),(mid,b)))
    return covered


def verify():
    rows = matched_rows()
    dw = rows[1][0]-rows[0][0]
    assert dw > 0
    terms = []
    for index,(_,parts) in enumerate(rows):
        for ref,cur,floor,trace_sum,scale,dim,b,db in parts:
            A = -b if index==0 else b-dw*(db-2*b*b)
            B = arb(0) if index==0 else 2*dw*b*b
            terms.append((ref,cur,floor,trace_sum,scale,A*dim/scale,B*dim/scale))
    covered = negative_on_window(terms)
    print("第1649、236枚共用二次裸势时，第236枚的稳定性余量为负；闭区间数",covered,flush=True)
    for s, lower, upper in ((1,"-11.68","-11.00"),(20,".77",".95")):
        margin = cubic_curvature(rows,arb(s))
        assert q(lower) < margin < q(upper), (s,margin)
        print("s =",s,"共同三次势在两交点的平均总曲率位于",lower,upper,flush=True)


if __name__ == "__main__":
    verify()
