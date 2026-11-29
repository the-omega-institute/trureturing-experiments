"""两枚实际正零点分处不同动量分支时的最小相位斜率。"""

from pathlib import Path
from runpy import run_path

from flint import arb

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))


def branch(number, target):
    a0,b0,p,product,_,_ = local["torque"](number)
    phase = local["shell"]["phases"](local["acb"].zeta_zero(number).imag)
    assert phase[724].imag > 0 and phase[804].imag > 0
    a,b = a0.acos(),b0.acos()
    c = local["axis"]
    h = arb.pi()/8
    assert h/2 < a < 3*h/2 and 2*(p*(1-c*c).sqrt()).asin()<h/2
    scores = {}
    for j in range(9):
        for k in range(9):
            u,v = j*h,k*h
            rad = (a.sin()*u.sin())**2+(b.sin()*v.sin())**2+2*c*p*u.sin()*v.sin()
            scores[j,k] = a0*u.cos()+b0*v.cos()+rad.nonnegative_part().sqrt()
    best = scores.pop(target)
    assert best > max(val.upper() for val in scores.values())
    required = arb(0)
    if target == (1,1):
        root = (a.sin()**2+b.sin()**2+2*c*p).sqrt()
        gain = 2*(best-((a-h).cos()+b0))
        radial = 2*best-3-2*product*(1-c*c)
        required = 2*(gain*4*product*c+radial*2*h.sin()*p/root)
    return a,b,required


def verify():
    a,b,t = branch(54382,(1,0))
    x,y,r = branch(6448,(1,1))
    distance = ((x-a)**2+(y-b)**2).sqrt()
    ratio = (r-t)/distance
    assert arb(".18179391545") < r-t < arb(".18179391547")
    assert ratio > arb("16.04900347")
    assert (r-t-distance)/2 > arb(".08523324422")
    print("两枚零点的所需斜率差、两钟相位距离与割线斜率",
          (r-t).str(15), distance.str(15), ratio.str(15))
    print("相位 Lipschitz 常数不超过一时的最坏误差下界", ((r-t-distance)/2).str(15))


if __name__ == "__main__":
    verify()
