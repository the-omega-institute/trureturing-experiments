"""由四个可缩 Wilson 环的定点半迹恢复单个素数13通带谐波，覆盖高度8000。"""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpq

ROOT = Path(__file__).resolve().parent
BITS = 96
SCALE = 2**BITS
C2 = fmpq(8741547, 12563572)
# floor(2^BITS sqrt(C2)) 的整数平方根，接收器只需要常数 C2。
C = fmpq(isqrt((8741547*SCALE**2)//12563572), SCALE)


def receive(counts):
    """只取四个有符号整数，以有理运算返回定点谐波。"""
    t, u, v, uv = [fmpq(n, SCALE) for n in counts]
    e = (1-t)/2
    if e <= 0:
        raise ValueError("四个闭路的读数落在退化处")
    x, y, w = [1-e-(1-s)/(8*e) for s in (u, v, uv)]
    d = 2*(x*y+C2*(1-x)*(1-y)-w)/C
    p, q = 2*x-1, 2*y-1
    value = (2*p*p-1)*q-2*p*d
    return (SCALE*value+fmpq(1, 2)).floor()


def receiver_box(counts):
    """每个半迹可独立偏离整数格点半个单位。"""
    t, u, v, uv = [(arb(n)+arb(0, arb(1)/2))/SCALE for n in counts]
    e = (1-t)/2
    assert e > 0
    x, y, w = [1-e-(1-s)/(8*e) for s in (u, v, uv)]
    c = arb(C2).sqrt()
    d = 2*(x*y+arb(C2)*(1-x)*(1-y)-w)/c
    p, q = 2*x-1, 2*y-1
    return e, (2*p*p-1)*q-2*p*d


def loop_traces(t, a, b, c):
    # 正向格步按给定的齐次五链相乘，测量端不使用迹反演公式。
    ident = acb_mat([[1, 0], [0, 1]])
    sx = acb_mat([[0, 1], [1, 0]])
    sy = acb_mat([[0, -1j], [1j, 0]])
    sn, cs = (a*t).sin_cos()
    u = cs*ident+acb(0, sn)*sx
    sn, cs = (b*t).sin_cos()
    v = cs*ident+acb(0, sn)*(c*sx+(1-c**2).sqrt()*sy)
    def comm(x, y):
        return x*y*x.transpose().conjugate()*y.transpose().conjugate()
    k = comm(u,v)
    w = k.transpose().conjugate()
    words = (k, comm(u,k), comm(v,w), comm(v*u,w))
    values = [z.trace()/2 for z in words]
    assert all(z.imag.contains(0) for z in values)
    return [z.real for z in values]


def verify():
    ctx.prec = 224
    shell = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    a, b = shell["a"], shell["b"]
    c = arb(C2).sqrt()
    assert C*C <= C2 < (C+fmpq(1,SCALE))**2
    count = int(arb(8000).zeta_nzeros().unique_fmpz())
    assert count == 7830
    minimum_e, worst = arb(1), arb(0)
    min_index, max_index = 0, 0
    digest = sha256()
    last = arb(0)
    for start in range(1, count+1, 256):
        zeros = acb.zeta_zeros(start, min(256,count+1-start))
        for index, zero in enumerate(zeros, start):
            assert zero.real == arb(1)/2 and last < zero.imag < 8000
            last = zero.imag
            readings = loop_traces(last, a, b, c)
            packet = [int((r*SCALE+arb(1)/2).floor().unique_fmpz()) for r in readings]
            for value in packet:
                digest.update(value.to_bytes(13, "big", signed=True))
            output = int(receive(packet))
            e, possible = receiver_box(packet)
            expected = ((4*a+2*b)*last).cos()
            assert (possible-expected).contains(0)
            error = abs(possible-arb(output)/SCALE).upper()
            if e.lower() < minimum_e:
                minimum_e, min_index = e.lower(), index
            if error > worst:
                worst, max_index = error, index
    assert min_index == max_index == 5260 and minimum_e > arb("4.91885e-11")
    assert worst < arb("2.882e-19")
    assert digest.hexdigest() == "ef53f3700eea13dc6cfe525d25672ad8918152df10bd8e8a8c3ad3fa1dad77e9"
    print("正高度数、每项小数位数、定点输入摘要", count, BITS, digest.hexdigest())
    print("最小 E 下界及编号", minimum_e.str(16), min_index)
    print("统一输出误差上界及最大包络编号", worst.str(16), max_index)


if __name__ == "__main__":
    verify()
