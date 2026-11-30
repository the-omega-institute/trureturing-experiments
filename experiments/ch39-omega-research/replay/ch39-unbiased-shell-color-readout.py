"""有限箱内的仿射二值读数，全正欧氏动量上无偏质量舍入的响应误差。"""
from fractions import Fraction

from flint import arb, ctx


def verify():
    ctx.prec = 192
    for bits,limit in ((16,"6.26e-10"),(36,"5.70e-22")):
        q = 1+arb(2)**-bits
        center = (q-1)/q.log()
        assert 1<center<q
        sharp = (center.log()-(center-1)*q.log()/(q-1))/2
        assert 0<sharp<(q-1)**2/16 and 43*sharp<arb(limit)
        # 每个箱上，两端权是对真实能量的仿射二值效应。
        for x in (Fraction(0),Fraction(1,7),Fraction(3,5),Fraction(1)):
            l = Fraction(1)
            u = l+Fraction(1,2**bits)
            z = (1-x)*l+x*u
            assert (z-l)/(u-l)==x
        print("尾数位、单个最宽箱的锐界、任意小大壳配对上界",
              bits,sharp.str(13),(43*sharp).str(13))


if __name__=="__main__":
    verify()
