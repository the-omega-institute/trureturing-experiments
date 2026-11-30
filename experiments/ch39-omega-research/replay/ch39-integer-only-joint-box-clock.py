"""只用整数外向舍入与 isqrt 核验两个相位盒的整数和有理高度见证。"""
from dataclasses import dataclass
from math import isqrt

DEN = 1 << 256
CODES = (16491493, 154265)
HEIGHT = 409428


def ceil_div(x, y):
    assert y > 0
    return -((-x) // y)


@dataclass(frozen=True)
class Interval:
    """表示闭区间 [lo/DEN, hi/DEN]。"""
    lo: int
    hi: int

    def __post_init__(self):
        assert self.lo <= self.hi

    @classmethod
    def rational(cls, n, d=1):
        assert d > 0
        return cls(n * DEN // d, ceil_div(n * DEN, d))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        ends = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(ends)//DEN, ceil_div(max(ends),DEN))

    def __truediv__(self, other):
        assert other.lo > 0
        inv = Interval(DEN**2//other.hi, ceil_div(DEN**2,other.lo))
        return self * inv

    def sqrt(self):
        assert self.lo >= 0
        top = isqrt(self.hi*DEN)
        return Interval(isqrt(self.lo*DEN), top + int(top**2 < self.hi*DEN))


ZERO, ONE, TWO = (Interval.rational(n) for n in (0,1,2))


def conjugate(z):
    return (z[0], -z[1])


def mul(z, w):
    a,b = z
    c,d = w
    return (a*c-b*d, a*d+b*c)


def power(z, n):
    if n < 0:
        return power(conjugate(z), -n)
    result = (ONE,ZERO)
    while n:
        if n % 2:
            result = mul(result,z)
        z = mul(z,z)
        n //= 2
    return result


def positive_half_angle(z):
    # 从单位圆上主角的一半取实部正的解，用原虚部除以两倍余弦。
    cosine = ((ONE+z[0])/TWO).sqrt()
    return (cosine, z[1]/(TWO*cosine))


def source_phase(j):
    return (Interval.rational(1734-j,1734),
            Interval.rational(j*(3468-j)).sqrt()/Interval.rational(1734))


def chord(z, w):
    # 已知精确点模为一，故弦长平方 = 2(1-Re(z conj(w)))。
    return (TWO*(ONE-mul(z,conjugate(w))[0])).sqrt()


def microunits(x):
    return x.lo*10**6//DEN, ceil_div(x.hi*10**6,DEN)


def verify():
    clocks = [mul(source_phase(j), conjugate(source_phase(244))) for j in (724,804)]
    assert all(x.lo>0 and y.lo>0 for x,y in clocks)
    # i 是四次本原单位根。连续 23 次正半角得到 2^25 次本原单位根。
    primitive = (ZERO,ONE)
    for _ in range(23):
        primitive = positive_half_angle(primitive)
    centers = [power(primitive,2*j+1) for j in CODES]
    negatives = [conjugate(z) for z in centers]

    # 若两个连续整数分别在某一对方盒内，第一个钟的一步与中心商相距至多 2r。
    for e in (-2,0,2):
        d = chord(clocks[0],power(centers[0],e))
        assert d.lo > Interval.rational(19,100).hi
        print("第一个钟的一步与中心商的弦距，中心指数、百万分单位外包围",e,microunits(d))

    r = Interval.rational(1,1000)
    inside_cut = r - r*r*r/Interval.rational(24)
    integer_point = [power(z,HEIGHT) for z in clocks]
    fractional_steps = clocks[:]
    for _ in range(10):
        fractional_steps = [positive_half_angle(z) for z in fractional_steps]

    for j in range(-3,3):
        z = [mul(base,power(step,j)) for base,step in zip(integer_point,fractional_steps)]
        distances = [chord(x,c) for x,c in zip(z,centers)]
        if -2<=j<=1:
            assert all(d.hi<inside_cut.lo for d in distances)
        else:
            assert any(d.lo>r.hi for d in distances)
        assert any(chord(x,c).lo>r.hi for x,c in zip(z,negatives))
        print("偏移分子、到正盒中心的两弦距（百万分单位）",j,[microunits(d) for d in distances])
    # 两钟的提升步长属 (0,π/2)，在总长 3/1024 上移动 < 6/1024。
    # 各端点在同一短弧，而相邻两个短弧提升间距 2π-2r > 6-2r。
    assert Interval.rational(6,1024).hi < (Interval.rational(6)-TWO*r).lo


if __name__=="__main__":
    verify()
