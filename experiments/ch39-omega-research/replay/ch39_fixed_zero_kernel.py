"""十二次 sinc 零点项及非素数项的纯整数定点核，证明见同目录中文说明。"""
from functools import lru_cache
from math import factorial

BITS = 192
SCALE = 1 << BITS
TRIVIAL_TERMS = 192
HALF = SCALE >> 1

# 对 |x|≤1/8 使用 x² 的 Horner 形式。三角与双曲函数共用倒阶乘。
_EVEN = tuple((SCALE+factorial(2*j)//2)//factorial(2*j) for j in range(16))
_ODD = tuple((SCALE+factorial(2*j+1)//2)//factorial(2*j+1) for j in range(16))
_EXP = tuple((SCALE+factorial(j)//2)//factorial(j) for j in range(33))


def mul_fixed(a, b):
    """两个 192 位小数的乘积，舍入至最近整数，平局向上。"""
    return (a*b+HALF) >> BITS


def _height(k):
    if not isinstance(k, int) or not 0 <= k <= 56001 << 80:
        raise ValueError("要求整数 0 ≤ k ≤ 56001·2^80")


def _frequency(q):
    if not isinstance(q, int) or q < 1 << 98 or 100*q > 71 << 100:
        raise ValueError("要求整数 q 满足 1/4 ≤ q/2^100 ≤ 71/100")


def _horner(x, coeff):
    value = coeff[-1]
    for j in range(len(coeff)-2, -1, -1):
        value = coeff[j]+mul_fixed(x, value)
    return value


def _reduce(x):
    # 取最少或多一次二分，舍入后的参数始终不超过 1/8。
    steps = max(0, abs(x).bit_length()-(BITS-3))
    tiny = ((x+(1 << (steps-1))) >> steps) if steps else x
    return tiny, steps


def _clip_unit(c):
    return min(SCALE, max(-SCALE, c))


def carrier_cos(k, q):
    """返回 cos((k/2^80)(q/2^100)) 的定点值。"""
    _height(k)
    _frequency(q)
    x, steps = _reduce((k*q) << (BITS-180))
    cosine = _clip_unit(_horner(-mul_fixed(x,x), _EVEN))
    for _ in range(steps):
        cosine = _clip_unit(2*mul_fixed(cosine,cosine)-SCALE)
    return cosine


def _twelfth(x):
    square = mul_fixed(x,x)
    cube = mul_fixed(square,x)
    sixth = mul_fixed(cube,cube)
    return mul_fixed(sixth,sixth)


def zero_weight(k):
    """返回含正负镜像的 2 sinc(t/384)^12，可供同一高度的多个载频复用。"""
    _height(k)
    x = ((k << (BITS-80))+192)//384
    tiny, steps = _reduce(x)
    u = -mul_fixed(tiny,tiny)
    sinc = _clip_unit(_horner(u, _ODD))
    cosine = _clip_unit(_horner(u, _EVEN))
    for _ in range(steps):
        sinc = _clip_unit(mul_fixed(sinc,cosine))
        cosine = _clip_unit(2*mul_fixed(cosine,cosine)-SCALE)
    return 2*_twelfth(sinc)


def zero_term(k, q):
    """返回 2 sinc(t/384)^12 cos(ft) 的定点值，t=k/2^80、f=q/2^100。"""
    return mul_fixed(zero_weight(k), carrier_cos(k,q))


def _exp_nonpositive(x):
    tiny, steps = _reduce(x)
    value = max(0, min(SCALE, _horner(tiny, _EXP)))
    for _ in range(steps):
        value = mul_fixed(value,value)
    return value


@lru_cache(maxsize=TRIVIAL_TERMS+1)
def _imag_window(twice_a):
    # sinh(2x)/(2x) = sinh(x)/x · cosh(x)。
    x = (twice_a*SCALE+384)//768
    tiny, steps = _reduce(x)
    u = mul_fixed(tiny,tiny)
    sinc = _horner(u, _ODD)
    cosine = _horner(u, _EVEN)
    for _ in range(steps):
        sinc = mul_fixed(sinc,cosine)
        cosine = 2*mul_fixed(cosine,cosine)-SCALE
    return _twelfth(sinc)


def nonprime(q):
    """返回 P(f) 极点减去前 192 个平凡零点项的定点值，解析余尾另计。"""
    _frequency(q)
    unit = q << (BITS-101)
    # 极点的正指数由 exp(-f/2) 的倒数给出。
    inverse_pole = _exp_nonpositive(-unit)
    pole = (SCALE*SCALE+inverse_pole//2)//inverse_pole
    total = mul_fixed(pole, _imag_window(1))
    for j in range(TRIVIAL_TERMS):
        twice_a = 5+4*j
        total -= mul_fixed(_exp_nonpositive(-twice_a*unit), _imag_window(twice_a))
    return total


def _flint_check():
    # 导入模块和整数验证器时均不依赖 FLINT，仅直接运行本文件才做此对照。
    from flint import acb, arb, ctx
    from pathlib import Path
    from runpy import run_path

    ctx.prec = 320
    old = run_path(str(Path(__file__).with_name("ch39-all-pairs-finite-zero-window.py")))
    samples = [0, 1, (1 << 80)-1, 384 << 80, (56001 << 80)-1, 56001 << 80]
    for n in (1, 36, 72152):
        samples.append(int((acb.zeta_zero(n).imag*(1 << 80)).floor().unique_fmpz()))
    freqs = [1 << 98, (1 << 99)-1, (arb(2).log()*(1 << 100)).floor().unique_fmpz(),
             (71 << 100)//100]
    zero_error, window_error, pole_error = arb(0), arb(0), arb(0)
    for q in map(int, freqs):
        f = arb(q)/(1 << 100)
        for k in samples:
            t = arb(k)/(1 << 80)
            w = 2*(t/384).sinc()**12
            window_error = window_error.max(abs(arb(zero_weight(k))/SCALE-w))
            actual = arb(zero_term(k,q))/SCALE
            zero_error = zero_error.max(abs(actual-w*(t*f).cos()))
        total = (f/2).exp()*old["hyperbolic_window"](arb(1)/2)
        for j in range(TRIVIAL_TERMS):
            a = arb(5)/2+2*j
            total -= (-a*f).exp()*old["hyperbolic_window"](a)
        fixed = arb(nonprime(q))/SCALE
        pole_error = pole_error.max(abs(total-fixed))
        assert old["nonprime"](f).overlaps(fixed+arb(0,arb("1e-43")))
    assert window_error < arb("1e-47") and zero_error < arb("1e-44")
    assert pole_error < arb("1e-43")
    first = arb(773)/2
    upper_window = (first**2/(6*384**2)*12).exp()
    assert upper_window < 8
    tail = 8*(-first/4).exp()/(1-(-arb(7)/16).exp())
    assert tail < arb("2.5e-41")
    for k,q in [(-1,1 << 98), ((56001 << 80)+1,1 << 98), (0,(1 << 98)-1),
                (0,(71 << 100)//100+1)]:
        try:
            zero_term(k,q)
        except ValueError:
            continue
        raise AssertionError("越界输入未被发现")
    print("36 个给定二进输入的零点项、窗权及四个非素数有限和的最大绝对差",
          zero_error.str(6), window_error.str(6), pole_error.str(6))


if __name__ == "__main__":
    _flint_check()
