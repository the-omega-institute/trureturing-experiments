"""十二重 sinc 窗含零频时的 Guinand–Weil 极点、无穷位和临界带尾界。"""
from concurrent.futures import ProcessPoolExecutor
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpq, fmpq_poly

ROOT = Path(__file__).resolve().parent
B = fmpq(1, 32)
STEP = B/6
DEGREE = 40
X = fmpq_poly([0, 1])


def density_piece(offset, midpoint):
    """在给定半开单元内部，用精确有理多项式表示 F(u+offset)。"""
    if abs(midpoint+offset) >= B:
        return fmpq_poly([])
    poly = fmpq_poly([])
    for j in range(13):
        origin = B+offset-j*STEP
        if midpoint+origin > 0:
            poly += (-1)**j*comb(12, j)*(X+origin)**11
    return poly/(factorial(11)*STEP**12)


def kernel_polynomial():
    # e^(u/2) 除以 sinh(u)/u 的有理幂级数。
    coeffs = []
    for n in range(DEGREE+1):
        coeff = fmpq(1, 2**n*factorial(n))
        coeff -= sum(coeffs[n-2*k]/factorial(2*k+1) for k in range(1, n//2+1))
        coeffs.append(coeff)
    return fmpq_poly(coeffs)


def nonprime(frequency):
    """精确有理输入 0≤f≤B，两项分别带向外舍入。"""
    assert 0 <= frequency <= B
    end = B+frequency
    knots = {fmpq(0), end}
    for offset in (-frequency, frequency):
        knots.update(t for j in range(13) if 0 < (t := -offset-B+j*STEP) < end)
    knots = sorted(knots)
    kernel = kernel_polynomial()
    integral = arb(0)
    at_origin = None
    for lo, hi in zip(knots, knots[1:]):
        middle = (lo+hi)/2
        local = (density_piece(frequency, middle)+density_piece(-frequency, middle))/2
        if lo == 0:
            at_origin = local[0]
        quotient, remainder = divmod((at_origin-local)*kernel, X)
        anti = quotient.integral()
        integral += arb(anti(hi)-anti(lo))
        if not remainder.is_zero():
            assert lo > 0
            integral += arb(remainder[0])*arb(hi/lo).log()

    # |Q|<2 在单位圆上成立；G 的 Lipschitz 常数至多为 2/step²。
    error = arb(2)*arb(end)**(DEGREE+1)/(1-arb(end))*arb(end)*2/arb(STEP)**2
    assert error < arb("5e-46")
    v = (-arb(end)/2).exp()
    arch = integral+arb(at_origin)*((arb(1)/4).digamma()-arb.pi().log()
                                    +2*(v.atanh()+v.atan()))+arb(0, error.upper())
    z = arb(1)/768
    pole = 2*(z.sinh()/z)**12*(arb(frequency)/2).cosh()
    return pole, arch


def nonprime_interval(frequency):
    """给真实几何载频选精确二进有理中点；用统一 Lipschitz 常数包住输入误差。"""
    assert frequency.is_finite() and frequency >= 0 and frequency <= arb(B)
    multiplier = 2**176
    reference = int((frequency.mid()*multiplier).floor().unique_fmpz())
    reference = fmpq(reference, multiplier)
    pole, arch = nonprime(reference)
    # M'' ≤ 4/step³ 控制 (G_f(0)-G_f(u))/u 对 f 的导数。
    g_slope = 2/arb(STEP)**2
    g_second = 4/arb(STEP)**3
    v = (-arb(B)/2).exp()
    constant = abs((arb(1)/4).digamma()-arb.pi().log())+2*(v.atanh()+v.atan())
    # 把积分和解析尾项都截在同一固定 U=2B，从而不必移动端点。
    lipschitz = (constant*g_slope+4*arb(B)*g_second+1).upper()
    assert lipschitz < 9000000
    err = lipschitz*abs(frequency-arb(reference))
    return pole+arch+arb(0, err.upper())


def zero_block(block):
    ctx.prec = 160
    start, count = block
    zeros = acb.zeta_zeros(start, count)
    assert all(v.real == arb(1)/2 for v in zeros)
    assert all(a.imag < b.imag for a, b in zip(zeros, zeros[1:]))
    assert 0 < zeros[0].imag and zeros[-1].imag < 56000
    sums = [arb(0), arb(0)]
    for z in zeros:
        t = z.imag
        w = 2*(t/384).sinc()**12
        sums[0] += w
        sums[1] += w*(t*arb(B)).cos()
    return [v.str(55, more=True) for v in (zeros[0].imag, zeros[-1].imag, *sums)]


def verify():
    ctx.prec = 256
    assert (arb(1)/2).exp()/(2-arb(1).sinh()) < 2
    strip = run_path(str(ROOT / "ch39-prime-two-finite-critical-strip.py"))
    tail = sum(strip["strip_tail"]())
    assert tail < arb("4.8140e-23") and 2*arb(B) < arb(2).log()
    frequencies = (fmpq(0), B/3, B/2, B)
    results = []
    for f in frequencies:
        pole, arch = nonprime(f)
        result = pole+arch
        assert result.rad() < arb("5.1e-46")
        results.append(result)
        print("载频、极点项、无穷位项、零点和", f, pole.str(18), arch.str(18), result.str(18))

    # 在支撑刚接触零的 f=B 处，以平凡零点级数及严格的幂衰减尾界交叉检验。
    f = arb(B)
    z = arb(1)/768
    value = (f/2).exp()*(z.sinh()/z)**12
    for j in range(10000):
        a = arb(5)/2+2*j
        w = a/384
        value -= (-f*a).exp()*(w.sinh()/w)**12
    # 在端点级数的残差有一项 (192/a)^12，粗界仅随阶数衰减。
    start = arb(5)/2+20000
    bound = 192**12*(start**-12+start**-11/22)
    assert bound < arb("6e-22") and (value+arb(0, bound.upper())).overlaps(results[-1])
    # 用一个非有理几何载频检验可直接接收球壳读数的入口。
    geometric = 6*(1-arb(1)/1000000).acos()
    assert nonprime_interval(geometric).rad() < arb("2e-46")

    count = int(arb(56000).zeta_nzeros().unique_fmpz())
    assert count == 72152
    sums, previous = [arb(0), arb(0)], arb(0)
    blocks = [(start, min(256, count+1-start)) for start in range(1, count+1, 256)]
    with ProcessPoolExecutor(4) as pool:
        for first, last, zero, edge in pool.map(zero_block, blocks):
            assert previous < arb(first)
            previous = arb(last)
            sums[0] += arb(zero)
            sums[1] += arb(edge)
    for full, truncated in zip((results[0], results[-1]), sums):
        assert abs(full-truncated) < tail
        print("低频端点的实际有限零点和", truncated.str(35))
    print("截止56000低频零点尾界", tail.str(12))


if __name__ == "__main__":
    verify()
