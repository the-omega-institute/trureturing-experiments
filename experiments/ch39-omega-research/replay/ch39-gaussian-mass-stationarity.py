"""五个高能交点的有限活跃谱高斯作用在全部非负欧氏动量上的驻点检验。"""
from pathlib import Path
from runpy import run_path

from flint import arb

branches = run_path(str(Path(__file__).with_name("ch39-charged-down-branches.py")))
charged, q = branches["charged"], branches["q"]


def terms(ref, target, w):
    shifts = charged["flow"]["mass_shifts"](w)
    slopes = (5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w))
    curvatures = (-25/(1+5*w)**2, -25/(1-5*w)**2, -1/(1-w)**2+16/(1+4*w)**2)
    for tag, dim, b, db in zip((1,2,3), (3,1,3), slopes, curvatures):
        for row, copies in ((ref,1),(target,12)):
            for ell in row[tag]:
                value = 1024*(2*(ell+shifts[tag])).exp()
                yield value, copies*dim*b/117, copies*dim*db/117, b


def sign_on_interval(data, start, end, sign):
    pending = [(start,end)]
    while pending:
        left,right = pending.pop()
        value = arb(0)
        for mass,weight,_,_ in data:
            # t=s/(1+s)；对固定质量，分母在 t 上为仿射函数。
            den = (mass*(1-left)+left).union(mass*(1-right)+right)
            assert den > 0
            value += weight*mass/den
        if sign*value > 0:
            continue
        mid = (left+right)/2
        assert right-left > q("1e-8")
        pending.extend(((left,mid),(mid,right)))


def verify():
    model, _, _ = charged["equal"]["shell"]()
    ref = charged["spectra"](model, 35)
    centers = {36:("-.4309725","28.6365238"), 236:("-.402443070","28.28389831"),
               1138:("-.425272032","28.56983308"),1342:("-.443762234","28.77764667"),
               1649:("-.419100887","28.49569335")}
    brackets = {36:(".20",".27"),1342:(".73",".91")}
    for h,center in centers.items():
        target = charged["spectra"](model,h)
        tables = [a+12*b for a,b in zip(ref,target)]
        w,_ = branches["root_box"](tables,*center,117)
        data = list(terms(ref,target,w))
        if h not in brackets:
            sign_on_interval(data,arb(0),arb(1),1)
            print(h, "全部非负动量上关于质量参数的导数严格为正", flush=True)
            continue
        low,high = map(q,brackets[h])
        sign_on_interval(data,arb(0),low/(1+low),-1)
        sign_on_interval(data,high/(1+high),arb(1),1)
        for i in range(32):
            s = (low+(high-low)*i/32).union(low+(high-low)*(i+1)/32)
            ds, dw = arb(0),arb(0)
            for mass,weight,curvature,b in data:
                ratio = mass/(mass+s)
                ds -= weight*ratio/(mass+s)
                dw += curvature*ratio+2*b*weight*ratio*s/(mass+s)
            assert ds > 0 and dw > 0
        print(h, "唯一允许平方动量区间与严格局部极小", low.str(5), high.str(5), flush=True)


if __name__ == "__main__":
    verify()
