"""完整连续弧相对参考行列式对质量参数的导数，覆盖匹配尺度以下的欧氏动量。"""
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, fmpq, fmpq_mat

branches = run_path(str(Path(__file__).with_name("ch39-charged-down-branches.py")))
charged, q = branches["charged"], branches["q"]
order = 8
nodes = [fmpq(i,order-1) for i in range(order)]
bernstein = fmpq_mat([[comb(order-1,k)*t**k*(1-t)**(order-1-k)
                       for k in range(order)] for t in nodes]).inv()
weights = [[arb(bernstein[i,j]) for j in range(order)] for i in range(order)]


def trace_reader(model, phases, charge):
    size = len(model["V"])
    edges = [(i,j,d,(u*phases.get(d,1))**charge) for i,j,d,u in model["edges"]]
    density = {d:model["rho"]*model["theta"](d) for _,_,d,_ in edges}
    def read(u, *, second=False):
        coeff = {}
        for d,h in density.items():
            if u.is_zero():
                coeff[d] = arb(1),arb(1),h/3,-h/6
                if second:
                    coeff[d] += (-2*h*h/45, 7*h*h/180)
            else:
                x = (u*h).sqrt()
                off = x/x.sinh()
                on = off*x.cosh()
                dp,bp = (on-off*off)/(2*u),off*(1-on)/(2*u)
                coeff[d] = on,off,dp,bp
                if second:
                    coeff[d] += ((-dp-2*off*bp)/(2*u), (-(1+on)*bp-off*dp)/(2*u))
        A, D = acb_mat(size,size), acb_mat(size,size)
        if second:
            D2 = acb_mat(size,size)
        for i,v in enumerate(model["V"]):
            A[i,i],D[i,i] = u+v,1
        for i,j,d,link in edges:
            on,off,dp,bp = coeff[d][:4]
            A[i,i] += on
            A[j,j] += on
            D[i,i] += dp
            D[j,j] += dp
            A[i,j] = -off*link
            A[j,i] = A[i,j].conjugate()
            D[i,j] = -bp*link
            D[j,i] = D[i,j].conjugate()
            if second:
                dd,bd = coeff[d][4:]
                D2[i,i] += dd
                D2[j,j] += dd
                D2[i,j] = -bd*link
                D2[j,i] = D2[i,j].conjugate()
        inverse = A.inv()
        product = inverse*D
        value = product.trace()
        assert value.imag.contains(0)
        if second:
            prime = (inverse*D2-product*product).trace()
            assert prime.imag.contains(0)
            return value.real,prime.real
        return value.real
    return read


def shape_enclosure(data, low, high):
    ref, current, floor, trace_sum = data
    width = high-low
    values = []
    for node in nodes:
        u = low+arb(node)*width
        values.append(current(u)-ref(u))
    coeff = [sum(w*v for w,v in zip(row,values)) for row in weights]
    err = trace_sum*factorial(order-1)*(width/((order-1)*(floor+low)))**order
    return min(v.lower() for v in coeff).union(max(v.upper() for v in coeff))+arb(0,err.upper())


def verify():
    model, _, _ = charged["equal"]["shell"]()
    def phases(n):
        return model["phases"](acb.zeta_zero(n).imag)
    reference = charged["spectra"](model,35)
    centers = {36:("-.4309725","28.6365238"), 236:("-.402443070","28.28389831"),
               1138:("-.425272032","28.56983308"),1342:("-.443762234","28.77764667"),
               1649:("-.419100887","28.49569335")}
    interior = sum(model["rho"]*model["theta"](d)/6 for _,_,d,_ in model["edges"])
    readers = {j:trace_reader(model,phases(35),charged["charges"][j]) for j in (1,2,3)}
    for h,center in centers.items():
        target = charged["spectra"](model,h)
        tables = [a+12*b for a,b in zip(reference,target)]
        w,_ = branches["root_box"](tables,*center,117)
        shifts = charged["flow"]["mass_shifts"](w)
        factors = {j:(2*shifts[j]).exp() for j in (1,2,3)}
        slopes = {1:15/(1+5*w), 2:-5/(1-5*w), 3:-3/(1-w)-12/(1+4*w)}
        data = {}
        for j in slopes:
            ref = readers[j]
            cur = trace_reader(model,phases(h),charged["charges"][j])
            floor = 1024*min(reference[j][0].lower(),target[j][0].lower()).exp()**2
            trace_sum = cur(arb(0))+ref(arb(0))+2*interior
            data[j] = ref,cur,floor.lower(),trace_sum.upper()
        pending = [(arb(0),q(".01"))]
        last = q(".01")
        while last < 1024:
            nxt = min(arb(1024), last*2)
            pending.append((last,nxt))
            last = nxt
        covered = 0
        while pending:
            left,right = pending.pop()
            total = arb(0)
            for j, slope in slopes.items():
                lower = (left/factors[j]).lower()
                upper = (right/factors[j]).upper()
                delta = shape_enclosure(data[j],lower,upper)
                total -= slope*delta/factors[j]
            if total < 0:
                covered += 1
                continue
            mid = (left+right)/2
            assert (right-left) > q("1e-7")
            pending.extend(((left,mid),(mid,right)))
        print(h, "全弧相对作用的归一质量导数在零至1024整段严格为负，区间数",covered,flush=True)


if __name__ == "__main__":
    verify()
