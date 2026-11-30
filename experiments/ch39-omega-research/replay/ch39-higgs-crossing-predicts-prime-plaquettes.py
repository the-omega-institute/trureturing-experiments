"""从物质基态的等能高度定轴，并预测未作输入的两次算术规范读数之比。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent
source = run_path(str(root/"ch39-smooth-prime-interpolation-single-band.py"))
shell = source["native"]["shell"]


def invert(t):
    a,b = shell["a"],shell["b"]
    trig = [(2*arb.pi()*j/13).sin_cos() for j in (3,4)]
    sa, sb = (a*t).sin(), (b*t).sin()
    x = sa*trig[0][0]
    ys = [sb*w[0] for w in trig]
    assert x>0 and ys[0]>ys[1]>0
    def diff(c):
        return (2*(b*t).cos()*(trig[0][1]-trig[1][1])+
                2*((x*x+2*c*x*ys[0]+ys[0]**2).sqrt()-
                   (x*x+2*c*x*ys[1]+ys[1]**2).sqrt()))
    assert diff(arb(0))<0<diff(arb(1))
    # 对整个高度测量区间求公共外包。两次二分分别检验严格负与严格正。
    bounds=[]
    for side in (-1,1):
        l,r=arb(0),arb(1)
        for _ in range(50):
            m=(l+r)/2
            if (diff(m)<0 if side<0 else not diff(m)>0):
                l=m
            else:
                r=m
        bounds.append(l if side<0 else r)
    c=bounds[0].union(bounds[1])
    assert diff(bounds[0])<0<diff(bounds[1])
    return 1-c**2


def gauge_ratio(s):
    a,b=shell["a"],shell["b"]
    half=arb(1)/2
    # 仅保留拍频半宽内的五种素数幂；系数来自同一个中心化规范作用。
    active=((13,2,1,-half,1),(2,2,-1,-half,1),(5,2,0,1,-3*half),
            (3,1,-2,-half,1),(32,2,2,0,-half/2))
    values=[]
    for idx in (35,39):
        t=acb.zeta_zero(idx).imag
        coeff1=coeff2=arb(0)
        for n,i,j,p,q in active:
            z=abs(2*abs(i*a+j*b)-arb(n).log())
            prime=2 if n==32 else n
            w=arb(prime).log()/arb(n).sqrt()*source["axis"]["spline"](z,b-a)*(t*z).cos()
            coeff1+=p*w
            coeff2+=q*w
        values.append(s*(coeff1+coeff2*s))
    return values[1]/values[0],values


def verify():
    ctx.prec=192
    # 高度是物质实验的有限输出，输入端保留小数点后四位及其半格误差。
    measured = arb(107221748)/10000+arb(0,arb(1)/20000)
    s=invert(measured)
    actual=arb(3822025)/12563572
    assert s.contains(actual)
    ratio,_=gauge_ratio(s)
    _,exact,_=source["axis"]["verify"]()
    target=exact[1]/exact[0]
    assert ratio.contains(target)
    # 使用两个读数共有的 s 消去因子，线性分式单调，端点给出更紧界。
    at_l=gauge_ratio(s.lower())[0]
    at_r=gauge_ratio(s.upper())[0]
    tight=at_l.union(at_r)
    assert tight.contains(target) and abs(target-tight)<arb("1e-5")
    assert arb("1.256785")<tight<arb("1.256791")
    assert arb(".3024")<s<arb(".3064")
    print("四位小数换支高度、平方正弦范围与原角",measured.str(16),s.str(12,more=True),actual.str(12))
    print("规范39/35的比例范围，两窗直接算术结果",tight.str(14,more=True),target.str(14))
    print("原有两窗值",*(z.str(14) for z in exact))


if __name__=="__main__":
    verify()
