"""RH 下由显式公式计算四步闭路的平滑正强度及其规范匹配能力。"""
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

here = Path(__file__).parent
window = run_path(str(here/"ch39-shell-local-prime.py"))
returns = run_path(str(here/"ch39-negative-clock-return-sources.py"))


def prime_base(n):
    for p in range(2,isqrt(n)+1):
        if n % p == 0:
            while n % p == 0:
                n //= p
            return p if n == 1 else None
    return n


def prime_band(freq):
    B = window["B"]
    lo, hi = (freq-B).exp(),(freq+B).exp()
    start = max(2,int(lo.lower().floor().unique_fmpz()))
    stop = int(hi.upper().ceil().unique_fmpz())
    out = {}
    for n in range(start,stop+1):
        gap = freq-arb(n).log()
        if abs(gap)>B:
            continue
        assert abs(gap)<B
        p = prime_base(n)
        if p is not None:
            assert abs(gap) < 2*window["a"] or abs(gap) > 2*window["a"]
            weight = arb(p).log()/arb(n).sqrt()*window["density"](abs(gap),abs(gap)<2*window["a"])
            out[n] = gap, weight
    return out


def frequencies(degree):
    model = returns["source"]["pair"]["charged"]["equal"]["shell"]()[0]
    theta = model["theta"]
    nu = 2*theta(724)-theta(804)-theta(244)
    assert nu > window["B"]
    return [(k*nu,prime_band(k*nu)) for k in range(1,degree+1)]


def moments(height,bands):
    T = acb.zeta_zero(height).imag
    D = window["denominator"](T)
    assert D > 0
    full, primes = [acb(1)], [acb(0)]
    kernel, density = window["kernel"],window["density"]
    for freq, terms in bands:
        main = window["integrate"](lambda v,i: density(v,i)*(kernel(freq+v)+kernel(freq-v))*(T*v).cos())
        imag = window["integrate"](lambda v,i: density(v,i)*(kernel(freq-v)-kernel(freq+v))*(T*v).sin())
        prime = -sum((b*acb(0,T*g).exp() for g,b in terms.values()),acb(0))
        full.append((acb(main,imag)+prime)/D)
        primes.append(prime/D)
    return full, primes


def toeplitz(coeffs, degree):
    return acb_mat([[coeffs[j-i] if j>=i else coeffs[i-j].conjugate() for j in range(degree+1)]
                    for i in range(degree+1)])


def upper_ratio(base, current, degree):
    A, C = toeplitz(base,degree),toeplitz(current,degree)
    # A 是归一零点权得到的 Gram 矩阵，广义本征值实且为正。
    assert all(z.real > 0 for z in A.eig(algorithm="rump"))
    values = (A.inv()*C).eig(algorithm="rump")
    return max(v.real.lower() for v in values).union(max(v.real.upper() for v in values))


def verify():
    bands = frequencies(15)
    assert [list(v) for _,v in bands[:5]] == [[],[2],[3],[],[]]
    assert list(bands[8][1]) == [25] and list(bands[12][1]) == [101,103]
    ctx.prec = 128
    base,p0 = moments(36,bands)
    for h,degree in ((5457,15),(6447,9),(7975,13)):
        current,p1 = moments(h,bands)
        bound = upper_ratio(base,current,5)
        rate = arb(returns["expected_ratios"][h][1],arb(".000001"))
        target = 1/rate**2
        previous,chosen = upper_ratio(base,current,degree-1),upper_ratio(base,current,degree)
        assert bound < arb("1.037") and previous < target < chosen
        print(h,"所需倍率、五阶最多、可达最低阶及届时上界",
              target.str(7),bound.str(8),degree,chosen.str(8),flush=True)
        if h in (6447,7975):
            base_without,other_without = base[:],current[:]
            base_without[degree] -= p0[degree]
            other_without[degree] -= p1[degree]
            missing = upper_ratio(base_without,other_without,degree)
            assert missing < target
            print("按显式公式扣去新增频带的素数幂后，最高倍率",missing.str(8),flush=True)


if __name__ == "__main__":
    verify()
