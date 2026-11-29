"""在单动量与双动量的横截换支处，所需角斜率的跳跃与连续逼近误差。"""

from pathlib import Path
from runpy import run_path

from flint import arb

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))


def crossing():
    c = local["axis"]
    a, h = arb(1)/4, arb.pi()/8
    def gap(b):
        root = (a.sin()**2+b.sin()**2+2*c*a.sin()*b.sin()).sqrt()
        return (a.cos()+b.cos())*h.cos()+root*h.sin() - ((a-h).cos()+b.cos())
    lo, hi = arb(1)/5, arb(".22")
    assert gap(lo) < 0 < gap(hi)
    interval = lo.union(hi)
    root = (a.sin()**2+interval.sin()**2+2*c*a.sin()*interval.sin()).sqrt()
    derivative = interval.sin()*(1-h.cos())+h.sin()*interval.cos()*(interval.sin()+c*a.sin())/root
    assert derivative > 0
    for _ in range(70):
        mid = (lo+hi)/2
        value = gap(mid)
        if value < 0:
            lo = mid
        else:
            assert value > 0
            hi = mid
    b = lo.union(hi)
    p = a.sin()*b.sin()
    assert 2*(p*(1-c*c).sqrt()).asin() < h/2
    assert 2*a.cos()+2*b.cos()-3-2*p**2 > arb(1)/64
    single = (a-h).cos()+b.cos()
    root = (a.sin()**2+b.sin()**2+2*c*p).sqrt()
    for j in range(9):
        for k in range(9):
            if (j,k) in ((1,0),(1,1)):
                continue
            u, v = j*h,k*h
            rad = (a.sin()*u.sin())**2+(b.sin()*v.sin())**2+2*c*p*u.sin()*v.sin()
            top = a.cos()*u.cos()+b.cos()*v.cos()+rad.nonnegative_part().sqrt()
            assert top < single-arb(".001")
    return a,b,h,c,single,root


def verify():
    a,b,h,c,single,root = crossing()
    p = a.sin()*b.sin()
    y = 2*single-3-2*p*p*(1-c*c)
    jump = 4*y*h.sin()*p/root
    print("两动量相交时的第二钟角、所需力矩跳跃及最坏误差下界",
          b.str(16), jump.str(15), (jump/2).str(15))
    assert arb(".17074742958") < jump < arb(".17074742960")


if __name__ == "__main__":
    verify()
