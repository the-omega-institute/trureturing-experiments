"""从双钟拍频窗在两个真实零点处的五链读数恢复转轴及共同增益。"""
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
native = run_path(str(here / "ch39-five-link-wilson-prime-torque.py"))
integer = run_path(str(here / "ch39-integer-wilson-prime-bands.py"))
g = integer["harmonics"]


def spline(gap, width):
    step = width/6
    x = (width-abs(gap))/step
    last = int(x.floor().unique_fmpz())
    return sum((-1)**j*comb(12,j)*(x-j)**11 for j in range(last+1))/(step*factorial(11))


def recover(first, second, z, t):
    p,q = first
    r,s = second
    ratio = (p*t-r*z)/(s*z-q*t)
    gain = (s*z-q*t)/((p*s-r*q)*ratio)
    return ratio, gain


def verify(indices=(35,39)):
    ctx.prec = 160
    a,b = native["shell"]["a"],native["shell"]["b"]
    width = b-a
    step = width/12
    shape = 1-arb(8741547)/12563572
    reflected = arb(1)/2-shape
    assert 0 < reflected < arb(1)/4 < shape
    assert abs((shape**2-shape/2)-(reflected**2-reflected/2)) < arb("1e-40")
    cutoff = 8000
    heights = native["prior"]["certified_heights"](cutoff)
    modes = []
    for i in range(3):
        for j in range(-2,3):
            if (i,j) <= (0,0):
                continue
            f = 2*abs(i*a+j*b)
            assert width < f < 4 and f+width < arb(44).log()
            p = 16*g(1,i)*g(1,j)+32*(g(2,i)*g(1,j)+g(1,i)*g(2,j))
            q = -64*g(2,i)*g(2,j)
            modes.append((f, arb(p.numerator)/p.denominator, arb(q.numerator)/q.denominator))
    # 输入作用直接由五链读取。常量为两个钟的环面平均。
    inputs = []
    for h in heights:
        x,y = (a*h).sin()**2, (b*h).sin()**2
        inputs.append(8*shape*x*y*(1+2*(x+y)-4*shape*x*y)-(8*shape-9*shape**2/2))
    assert indices[:2] == (35,39)
    rows, readings, centers = [], [], []
    for index in indices:
        center = acb.zeta_zero(index).imag
        assert 0 < center < cutoff
        centers.append(center)
        sigma = arb(cutoff+1)
        xi = 1/sigma+1/(sigma-1)-arb.pi().log()/2+(sigma/2).digamma()/2
        tail = ((1+(1+arb(1)/cutoff)**2)*cutoff*xi*(step/2).cosh()**12
                *arb(2).cosh()/(step*(cutoff-center))**12)
        row = [arb(0), arb(0)]
        arch = norm = arb(0)
        for freq,p,q in modes:
            weight = arb(0)
            for n in range(2,44):
                gap = freq-arb(n).log()
                if abs(gap) > width:
                    continue
                assert abs(gap) < width
                prime = native["band"]["prime"]["prime_base"](n)
                if prime:
                    weight += arb(prime).log()/arb(n).sqrt()*spline(gap,width)*(center*gap).cos()
            row[0] += p*weight
            row[1] += q*weight
            c = p*shape+q*shape**2
            norm += abs(c)
            base = (freq/2).exp()*(acb(center,arb(1)/2)*step).sinc()**12
            for k in range(512):
                v = arb(5)/2+2*k
                base -= (-v*freq).exp()*(acb(center,-v)*step).sinc()**12
            start = arb(5)/2+1024
            remainder = (-start*(freq-width)).exp()/(1-(-2*(freq-width)).exp())
            arch += c*(base.real+arb(0,remainder.upper()))
        observed = arch-sum(z*(((h-center)*step).sinc()**12+((h+center)*step).sinc()**12)
                            for h,z in zip(heights, inputs))
        error = norm*tail
        expected = row[0]*shape+row[1]*shape**2
        difference = expected-(row[0]*reflected+row[1]*reflected**2)
        if index == 35:
            assert arb("-.00001144") < difference < arb("-.00001142")
        elif index == 39:
            assert arb(".000000677") < difference < arb(".000000679")
        assert abs(expected-observed)<error
        assert error < arb("1e-12")
        rows.append(row)
        readings.append(observed+arb(0,error.upper()))
        print(index,"一次、二次系数、有限读数、临界带尾界", *(v.str(14) for v in (*row,observed,error)))
    det = rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    assert abs(det) > arb(".0004")
    inferred, gain = recover(*rows[:2],*readings[:2])
    assert abs(inferred-shape) < arb("1e-7") and abs(gain-1) < arb("1e-6")
    noise = arb(0,arb("1e-9"))
    noisy, gain = recover(*rows[:2],*(v+noise for v in readings[:2]))
    assert abs(noisy-shape) < arb(".000044")
    print("正零点数、系数行列式、恢复平方正弦、每次另加十亿分之一的误差",
          len(heights),det.str(13),inferred.str(13),abs(noisy-shape).upper().str(13))
    # 用纯规范的反演预测独立标量两站读数；直接矩阵复核沿用十三格基态。
    ground = run_path(str(here/"ch39-higgs-first-ground-wave.py"))
    delta = 2*arb.pi()/13
    strength = 2*(1-ground["words"][1][3]**2)*delta.sin()**2
    prediction = 1-strength*inferred
    direct = ground["texture"](delta)
    assert direct.overlaps(prediction) and abs(prediction-direct) < arb("3e-9")
    assert abs((1-strength*noisy)-direct) < arb("1e-6")
    other = 1-strength*reflected
    assert other-direct > arb(".00235")
    print("原轴标量两站半迹、窄窗简并的另一几何及其差",
          direct.str(14),other.str(14),(other-direct).str(14))
    return centers, readings, width


if __name__=="__main__":
    verify()
