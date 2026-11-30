"""仅用 Python 标准库的整数/有理数重放：四个局部环到素数13的三窗方差。"""
from fractions import Fraction as F
from hashlib import sha256
from math import floor, isqrt
from pathlib import Path

S = 2**96
COUNT = 7830
ERROR = F(2882, 10**22)
C2 = F(8741547, 12563572)
C = F(isqrt(C2.numerator*S*S//C2.denominator), S)
PAYLOAD = Path(__file__).with_name("ch39-four-wilson-three-windows.bin")
DIGEST = "95fe3de1bacf5041d2e36a6cfdf4b3a20c764fb18ca1522a48f96811fbbff397"


def harmonic(integers):
    t, u, v, uv = [F(z, S) for z in integers]
    e = (1-t)/2
    assert e > 0
    x, y, w = [1-e-(1-r)/(8*e) for r in (u,v,uv)]
    d = 2*(x*y+C2*(1-x)*(1-y)-w)/C
    p, q = 2*x-1, 2*y-1
    return floor(S*((2*p*p-1)*q-2*p*d)+F(1,2))


def variance(intervals):
    (al,ah), (bl,bh), (cl,ch) = intervals
    assert min(al,bl,cl) > 0
    return ((1+cl/ah)/2-(bh/al)**2, (1+ch/al)/2-(bl/ah)**2)


def display(value, digits=18):
    """只改变显示，向下和向上取整到十进制有理数。"""
    lo, hi = value
    factor = 10**digits
    def fixed(integer):
        sign = "-" if integer < 0 else ""
        a, b = divmod(abs(integer), factor)
        return f"{sign}{a}.{b:0{digits}d}"
    return "["+fixed(floor(lo*factor))+", "+fixed(-floor(-hi*factor))+"]"


def main():
    payload = PAYLOAD.read_bytes()
    if len(payload) != 8+13*(6+7*COUNT) or payload[:8] != b"GW13INT1":
        raise ValueError("格式或长度不符")
    if sha256(payload).hexdigest() != DIGEST:
        raise ValueError("三窗定点证书的校验和不符")
    cursor = 8
    def read(signed=True):
        nonlocal cursor
        v = int.from_bytes(payload[cursor:cursor+13], "big", signed=signed)
        cursor += 13
        return v

    arch = [read() for _ in range(3)]
    controls = [read() for _ in range(3)]
    totals, weights = [0]*3, [0]*3
    for _ in range(COUNT):
        out = harmonic([read() for _ in range(4)])
        for i in range(3):
            weight = read(signed=False)
            totals[i] += weight*out
            weights[i] += weight
    assert cursor == len(payload)
    rounding = F(1,2*S)
    moments = []
    for h, a, total, w in zip((0,32,64), arch, totals, weights):
        value = F(a,S)-F(total,S**2)
        # 分解权重与谐波乘积时用真实谐波的模至多1。
        finite_error = ERROR*F(w,S)+(COUNT+1)*rounding
        radius = finite_error+F(3354,10**17)+F(1,10**70)
        moments.append((value-radius,value+radius))
        print("窗心", h, "有理窗权和", display((F(w,S),F(w,S)),8),
              "有限舍入误差上界", display((0,finite_error),20),
              "含尾界读数", display(moments[-1],15))
    band = variance(moments)
    baseline = variance([(F(c,S)-rounding,F(c,S)+rounding) for c in controls])
    assert band[0] <= 0 <= band[1] and max(-band[0],band[1]) < F(1,10**12)
    assert baseline[0] > F(340269,10**8)
    print("素数带方差", display(band), "平滑对照方差", display(baseline))


if __name__ == "__main__":
    main()
