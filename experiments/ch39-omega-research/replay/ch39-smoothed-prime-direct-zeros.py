"""从有符号零点一侧独立围住规范平滑读数的三个复谐波。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

gw = run_path(str(Path(__file__).with_name("ch39-smoothed-prime-unification.py")))


def verify():
    bands = gw["frequencies"](13)
    ctx.prec = 100
    a = gw["window"]["a"]
    centers = (36,6447)
    heights = [acb.zeta_zero(h).imag for h in centers]
    ranks = (2,9,13)
    sums = [[acb(0) for _ in ranks] for _ in centers]
    masses = [arb(0) for _ in centers]
    cutoff = arb(12000)
    n = int(cutoff.zeta_nzeros().unique_fmpz())
    for lo in range(1,n+1,128):
        for zero in acb.zeta_zeros(lo,min(128,n-lo+1)):
            t = zero.imag
            assert t < cutoff
            phase = acb(0,t*bands[0][0]).exp()
            powers = [phase**k for k in ranks]
            for i,T in enumerate(heights):
                plus,minus = (a*(t-T)).sinc()**4,(a*(t+T)).sinc()**4
                masses[i] += plus+minus
                for j,z in enumerate(powers):
                    sums[i][j] += plus*z+minus*z.conjugate()
    s = cutoff+arb(1)/2
    bound = 1/s+1/(s-1)-arb.pi().log()/2+(s/2).digamma()/2
    for i,(h,T) in enumerate(zip(centers,heights)):
        assert cutoff > T
        tail = (2*cutoff*bound/(a**4*(cutoff-T)**4)).upper()
        D = gw["window"]["denominator"](T)
        assert (masses[i]+arb(0).union(tail)).contains(D)
        exact = gw["moments"](h,bands)[0]
        for j,k in enumerate(ranks):
            assert abs(sums[i][j]-D*exact[k]) < tail
        assert tail/D < arb(".0003")
        print(h,"独立计算正负零点，正零点数",n,"第2、9、13个复谐波的归一遗漏上界",(tail/D).str(6))


if __name__ == "__main__":
    verify()
