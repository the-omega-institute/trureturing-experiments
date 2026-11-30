"""以单站四次势的单位球最大值控制十一处真实曲率的有限强度扰动。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_poly, arb

weak = run_path(str(Path(__file__).with_name("ch39-finite-local-quartic-ward.py")))
ward = weak["ward"]
trace = weak["tr"]
dimension = 19


def marginal_bounds(jets):
    """站内高斯边缘分布的一、二阶导数与总平方模矩。"""
    local_norms = [arb(0), arb(0)]
    p_l4 = arb(0)
    for station in jets:
        powers = [arb(0) for _ in range(9)]
        v = k4 = vb = mixed = arb(0)
        for copies, jet in station:
            a, first, second = weak["real_jet"](jet)
            x = -first/a
            y = 2*x*x-second/a
            v += copies*x*x
            k4 += copies*x**4
            vb += copies*y*y
            mixed += copies*x*x*y
            for j in range(1, 9):
                powers[j] += copies*a**j
        coeff = [arb(1)]
        for k in range(1, 9):
            coeff.append(sum(powers[j]*coeff[k-j] for j in range(1, k+1))/k)
        local_p = (factorial(4)*coeff[4]).sqrt()
        local_norms[0] += local_p*v.sqrt()
        local_norms[1] += local_p*(6*k4+2*v*v+vb-4*mixed).sqrt()
        p_l4 += (factorial(8)*coeff[8]).sqrt().sqrt()
    return local_norms, p_l4**2


def gaussian_data(h):
    height = acb.zeta_zero(h).imag
    blocks = []
    site_sum = [acb_poly([0]) for _ in range(dimension)]
    site_squares = acb_poly([0])
    jets = [[] for _ in range(dimension)]
    curvature = variance_a = fourth_a = variance_b = mixed = arb(0)
    for q, copies in zip(ward["charges"], ward["multiplicities"]):
        kernel, first, second = ward["clock_kernel_and_derivatives"](height, q)
        green = kernel.inv()
        x, y = green*first, green*second
        x2 = x*x
        curvature += copies*trace(y-x2)
        variance_a += copies*trace(x2)
        fourth_a += copies*trace(x2*x2)
        variance_b += copies*trace(y*y)
        mixed += copies*trace(x2*y)
        derivative, second_derivative = -x*green, (2*x2-y)*green
        for i in range(dimension):
            jet = acb_poly([green[i,i], derivative[i,i], second_derivative[i,i]/2])
            jets[i].append((copies, jet))
            site_sum[i] += copies*jet
            site_squares += copies*jet**2
        matrix_jets = [[acb_poly([green[i,j], derivative[i,j], second_derivative[i,j]/2])
                        for j in range(dimension)] for i in range(dimension)]
        blocks.append((copies, matrix_jets))
    mean_jet = site_squares+sum(v**2 for v in site_sum)
    mean_p, first_p, second_p = weak["real_jet"](mean_jet)
    # E[P²]=E[P]²+Σᵢⱼ Cov(uᵢ²,uⱼ²)，uᵢ 为该站所有分量的总平方模。
    variance_p = acb_poly([0])
    for i in range(dimension):
        for j in range(i+1):
            c = ca = cb = cab = cc = acb_poly([0])
            for copies, matrix in blocks:
                a, b = matrix[i][i], matrix[j][j]
                k = matrix[i][j]*matrix[j][i]
                c += copies*k
                ca += copies*k*a
                cb += copies*k*b
                cab += copies*k*a*b
                cc += copies*k*k
            covariance = (4*(site_sum[i]*site_sum[j]*c + site_sum[i]*cb + site_sum[j]*ca + cab)
                          + 2*(c*c+cc))
            variance_p += (1 if i == j else 2)*covariance
    mean_p2, first_p2, second_p2 = weak["real_jet"](mean_jet**2+variance_p)
    p_norm = mean_p2.sqrt()
    score2 = (6*fourth_a + 2*variance_a**2 + variance_b - 4*mixed).sqrt()
    norms = (p_norm*variance_a.sqrt(), p_norm*score2)
    assert abs(first_p) < norms[0] and abs(second_p) < norms[1]
    local, p2_norm = marginal_bounds(jets)
    remainder = (p2_norm*variance_a.sqrt(), p2_norm*score2)
    assert abs(first_p) < local[0] and abs(second_p) < local[1]
    assert abs(first_p2) < remainder[0] and abs(second_p2) < remainder[1]
    return curvature, mean_p, (first_p, second_p), norms, local, (first_p2, second_p2), remainder


def bounds(data, strength):
    curvature, mean_p, slopes, global_norms, local, second_slopes, remainder = data
    lo, hi = [], []
    for slope, norm, marginal, second_slope, tail in zip(slopes, global_norms, local, second_slopes, remainder):
        direct_lo, direct_hi = strength*(slope-norm)/2, strength*(slope+norm)/2
        local_lo = strength*(slope-marginal)/2-strength**2*(second_slope+tail)/4
        local_hi = strength*(slope+marginal)/2-strength**2*(second_slope-tail)/4
        lo.append(direct_lo.max(local_lo))
        hi.append(direct_hi.min(local_hi))
    inverse_partition = (strength*mean_p).exp()
    lower = curvature + lo[1]*inverse_partition
    upper = curvature + hi[1]*inverse_partition + (abs(lo[0]).max(hi[0])*inverse_partition)**2
    return lower.lower().union(upper.upper())


def verify():
    table = {h: gaussian_data(h) for h in ward["heights"]}
    for h, data in table.items():
        assert bounds(data, arb(0)).contains(data[0])
        print(h, "高斯曲率", data[0].str(11), "总四次上包络均值", data[1].str(11))
    rates = ward["returns"]["expected_ratios"]
    rate = arb(rates[5457][1], arb("1e-6"))**2
    for strength, ratio_upper in (("1e-5", ".03937"), ("8e-5", ".537")):
        real = {h: bounds(table[h], arb(strength)) for h in (36,3539,5457)}
        assert real[36] > arb("40.45") and real[3539] < arb("-3.02")
        ratio = rate*real[5457]/real[36]
        assert ratio < arb(ratio_upper)
        if strength == "1e-5":
            assert ratio > arb(".02459")
            assert all(bounds(table[h], arb(strength)) < 0 for h in (4725,7975))
        print("强度上限", strength, "36、3539 真曲率及 5457 归一平方比",
              *[x.str(9, more=True) for x in (real[36], real[3539], ratio)])
    for strength, h, threshold in (("1e-4",1649,".754"), (".00012",2183,".245")):
        assert h not in rates and 3539 not in rates
        lower = bounds(table[h], arb(strength)).lower()
        upper = bounds(table[3539], arb(strength)).upper()
        error = (lower-upper)/(lower+upper)
        assert lower > upper > 0 and error > arb(threshold)
        print("强度上限", strength, "较大曲率下界", h, lower.str(10),
              "3539 曲率上界", upper.str(10), "任意公共正倍率的最坏误差下界", error.str(10))


if __name__ == "__main__":
    verify()
