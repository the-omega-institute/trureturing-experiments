"""以有限的平坦内站势改变曲率符号，同时保留零场处全部作用导数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

inner = run_path(str(Path(__file__).with_name("ch39-inner-radial-quartic-crossing.py")))
ward = inner["ward"]
dimension = inner["dimension"]


def integral_bounds(k, flat):
    a = arb(dimension+k)/2
    if flat:
        return a.gamma()/2, arb(1)/(dimension+k)+a.exp()*a.gamma()/2
    # 对所有整数 p≥2，单位球内 exp(-x^p)≥exp(-1)，单位球外 ≤ exp(-x²)。
    return arb(-1).exp()/(dimension+k), arb(1)/(dimension+k)+a.gamma()/2


def verify():
    delta = arb(1)/2**160
    mean_quartic = (arb(dimension+1)/2).gamma()/(arb(dimension)/2).gamma()
    for flat in (True, False):
        bounds = [integral_bounds(k,flat) for k in (0,1,2)]
        mean = bounds[1][1]/bounds[0][0]
        second_over_first = bounds[2][1]/bounds[1][0]
        curvatures = []
        for n in (36,3539):
            coefficients,(l,j,b),_ = inner["moments"](n)
            normalized_trace = coefficients[1][2]/mean_quartic
            denom = 1-delta*l*mean
            assert denom > arb(".99")
            error = delta*(2*l*b+j**2)*second_over_first/denom
            assert error < arb("1e-19")
            curvatures.append(normalized_trace+arb(0,error.upper()))
        ratio = curvatures[1]/curvatures[0]
        assert min(curvatures) > 0 and arb("1.06419") < ratio < arb("1.06420")
        print("平坦势" if flat else "所有整数 p≥2 的幂势",
              "第3539对36的真实比与有限尺度",ratio.str(13),delta.str(5))
    free = []
    for n in (36,3539):
        h = acb.zeta_zero(n).imag
        free.append(sum(d*ward["clock_curvature"](h,q)[2]
                        for q,d in zip(ward["charges"],ward["multiplicities"])))
    assert free[0]>0 and arb("-.217") < free[1]/free[0] < arb("-.216")
    print("共用裸核的高斯基准", (free[1]/free[0]).str(12))


if __name__ == "__main__":
    verify()
