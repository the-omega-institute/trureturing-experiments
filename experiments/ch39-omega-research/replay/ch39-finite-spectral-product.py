"""有限谱乘积的六味有理证书：五窗增益界之后只需整数与有理数运算。"""
import ast
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def sqrt_upper(x):
    denominator = 10**12
    scaled = x.numerator*denominator**2//x.denominator
    return Q(isqrt(scaled)+1,denominator)


def dyadic_log_upper(x):
    # k 为满足 x^8192 ≤ 2^k 的最小整数。
    precision = 8192
    p,q = pow(x.numerator,precision),pow(x.denominator,precision)
    k = max(0,p.bit_length()-q.bit_length())
    if p>q<<k:
        k += 1
    assert p<=q<<k and (k==0 or p>q<<(k-1))
    return Q(k,precision)


def verify():
    # 由 Machin 公式与 arctan 的交错级数固定圆周率有理下界。
    atan_fifth_low = sum(Q((-1)**k,(2*k+1)*5**(2*k+1)) for k in range(4))
    pi_low = Q(333,106)
    assert 16*atan_fifth_low-Q(4,239)>pi_low
    # log 2 = 2 atanh(1/3)，正项余数以一个几何级数上界控制。
    terms = 8
    log2_hi = Q(693148,1000000)
    partial = sum(Q(2,(2*k+1)*3**(2*k+1)) for k in range(terms))
    tail = Q(2,(2*terms+1)*3**(2*terms+1))*Q(9,8)
    assert partial+tail<log2_hi
    root = Path(__file__).resolve().parent
    # 只读取十进制文本常数，证书的后续算术全为有理数。
    module = ast.parse((root/"ch39-four-site-physical-cap-window.py").read_text())
    inputs = {n.targets[0].id:ast.literal_eval(n.value) for n in module.body
              if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name)
              and n.targets[0].id in ("CENTERS","WIDTHS")}
    order = (0,3,4,1,5,2)
    centers = [Q(inputs["CENTERS"][i]) for i in order]
    widths = [Q(inputs["WIDTHS"][i]) for i in order]
    weights = (44,2,2,44,2,44)
    caps = tuple(map(Q,("2.535","1.392",".757",".457",".0165")))
    for i,cap in enumerate(caps,1):
        total = Q(0)
        for j,(y,dy,w) in enumerate(zip(centers,widths,weights,strict=True)):
            ratio = Q(1) if i==j else (y+dy)/(centers[i]-widths[i])
            x = Q(3,100)*ratio**2
            large = 1+x/2+sqrt_upper(x+x*x/4)
            total += 9*w*dyadic_log_upper(large)
        bound = total*log2_hi/(1332*pi_low)
        assert bound<cap
        print("最重味","udscbt"[i],"严格有理上界",bound,"小于",cap)


if __name__=="__main__":
    verify()
