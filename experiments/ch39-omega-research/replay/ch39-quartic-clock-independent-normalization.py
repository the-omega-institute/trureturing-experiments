"""由第 36、3539 枚给十九站四次系数独立约束，保留五种荷和完整非高斯余项。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

root = Path(__file__).resolve().parent
strong = run_path(str(root/"ch39-strong-quartic-finite-bracket.py"))
shell,ward = strong["shell"],strong["ward"]


def majorant(diagonal, first):
    # 每站径向矩由均值为 1/sqrt(pi) 或 1/(td_i) 的指数律控制。
    n = len(diagonal)
    means = [(1/arb.pi().sqrt()).min(1/(first*d)) if first>0 else 1/arb.pi().sqrt()
             for d in diagonal]
    clock = {724:shell["a"],804:shell["b"]}
    a,j,d2 = [arb_mat(n,n) for _ in range(3)]
    for i,k,length,_ in shell["edges"]:
        f = clock.get(length,0)
        for matrix,ij,ki in ((a,1,1),(j,f,-f),(d2,f*f,f*f)):
            matrix[i,k] = means[i]*ij
            matrix[k,i] = means[k]*ki
    eye = arb_mat([[int(i==k) for k in range(n)] for i in range(n)])
    p, p1, p2 = eye,arb_mat(n,n),arb_mat(n,n)
    traces = []
    coeff, square = [arb(1)],[arb(0)]
    for degree in range(1,17):
        p,p1,p2 = p*a, p1*a+p*j, p2*a+2*p1*j+p*d2
        assert p1.trace().contains(0)
        traces.append((p.trace(),p2.trace()))
        terms = list(zip(reversed(coeff),reversed(square),traces))
        coeff.append(sum(c*tr for c,_,(tr,_) in terms)/degree)
        square.append(sum(s*tr+c*ss for c,s,(tr,ss) in terms)/degree)
        assert square[-1]>=0 or square[-1].contains(0)
    # 非对称正边表与 sqrt(M) A sqrt(M) 相似，后者对重站有更紧的行界。
    row_norm = max(sum((a[i,k]*a[k,i]).sqrt() for k in range(n)).upper() for i in range(n))
    radius = arb(4)/(5*row_norm)
    assert radius*row_norm<1
    return coeff,square,radius,(eye-radius*a).det()**-1


def bound(major,t,q,value):
    coeff,square,r,tail = major
    w = abs(q)*max(shell["a"].upper(),shell["b"].upper())
    def series(j,start,offset):
        if j==0:
            values = coeff
        elif j==1:
            values = [abs(q)*(v*z.abs_upper()).sqrt() for v,z in zip(coeff,square)]
        else:
            values = [q*q*v.abs_upper() for v in square]
        v = sum(values[k]*t**(k-offset) for k in range(start,17))
        ratio = arb(18)**2/17**2*t/r
        assert ratio<1
        return v+(17*w)**j*t**(17-offset)*tail/r**17/(1-ratio)
    return abs(value)*series(0,2,0)+series(2,5,3)+t**3*series(1,3,3)**2


def scaled(model,t,major):
    diagonal,rows = model
    weights = strong["radial_weights"](diagonal,t)
    total = arb(0)
    for q,n,row in zip(ward["charges"],ward["multiplicities"],rows):
        three,four = strong["derivative_terms"](row,weights)
        center = three-t*four
        total += n*(center+arb(0,bound(major,t.upper(),q,center).abs_upper()))
    return total


def strong_exclusion():
    source,target = (strong["kernels"](n) for n in (36,3539))
    cuts = list(map(arb,("0",".000001",".00001",".0001",".001",".01",".025",".04")))
    leaves = 0
    for lo,hi in zip(cuts,cuts[1:]):
        major = majorant(source[0],lo)
        pending = [(lo,hi)]
        while pending:
            left,right = pending.pop()
            t = left.union(right)
            ref = scaled(source,t,major)
            tar = scaled(target,t,major)
            if ref>0 and tar>0 and tar<arb(".97")*ref:
                leaves += 1
                continue
            assert right-left>arb("1e-11"), (left,right)
            middle = ((left+right)/2).mid()
            pending.extend(((left,middle),(middle,right)))
    print("λ≥625 的全部区间、真实平方比界",leaves,"0 < K3539/K36 < 0.97")


def weak_exclusion_and_local_moments():
    weak = run_path(str(root/"ch39-finite-local-quartic-ward.py"))
    data = {n:[weak["gaussian_terms"](acb.zeta_zero(n).imag,q) for q in ward["charges"]]
            for n in (36,3539)}
    interval = arb(0).union(arb(1)/8000)
    reference,target,ratio,_ = weak["enclose"](data,3539,interval,arb(1))
    assert reference>117 and target<0 and ratio<arb("-.16")
    print("0≤λ≤1/8000 的 3539/36 真实平方比",ratio.str(10,more=True))
    _, mean, second, _ = weak["gaussian_terms"](acb.zeta_zero(35).imag,1)
    variance = second[0]-mean[0]**2
    assert arb("1.45404")<mean[0]<arb("1.45405")
    assert arb("1.69117")<variance<arb("1.69118")
    print("第 35 枚荷一高斯端的四次矩及其 λ 右导",mean[0].str(15),(-variance).str(15))


def gauge_example():
    decade = run_path(str(root/"ch39-charged-unification-decade.py"))
    charged = decade["charged"]
    model = charged["equal"]["shell"]()[0]
    ref,target = [charged["spectra"](model,h,radius_text="1e-12") for h in (35,36)]
    tables = [a+12*b for a,b in zip(ref,target)]
    w,length = decade["branches"]["root_box"](tables,"-.4309725","28.6365238",117,refine=True)
    scale = 1000*length.exp()
    assert arb("2.733280920e15")<scale<arb("2.733280924e15")
    print("共用原场二阶核与同一纯规范阈值处方的第 36 枚交点",w.str(13),scale.str(14))


def doublet_constraint():
    # 一个有理正交 SU(2) 元，第一列给原第一基向量的像。
    a,b = Fraction(3,5),Fraction(4,5)
    assert a*a+b*b==1 and a**4+b**4==Fraction(337,625)
    assert 1-(a**4+b**4)==Fraction(288,625)
    print("规范双重态试探下逐分量四次项的差为 288λ/625")


if __name__=="__main__":
    doublet_constraint()
    weak_exclusion_and_local_moments()
    strong_exclusion()
    gauge_example()
