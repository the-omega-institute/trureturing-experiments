"""复算四次静态传播下，六个匹配根所需的最少相干站数。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, fmpq

source = run_path(str(Path(__file__).with_name("ch39-four-resolvent-site-source.py")))
heights = (1342, 36, 1138, 1649, 2183, 236)
dual = (1062, -1412, 654, 43523, -100000, 55167)

# 每行给站序与高斯整数振幅。各行的整体尺度并入相应的正源强度。
rays = (
    ((0,), ((1, 0),)),
    ((3, 8, 9, 10), ((-17752541, -6226698), (-42804424, 419053987),
                      (10**15, 0), (-986304799452341, -134552155618868))),
    ((2, 4, 13, 16), ((-24017288, 286778842), (4895379, 253187090),
                      (10**15, 0), (-997071596808630, 1252090830251))),
    ((3, 8, 9, 10), ((-22061147, -2589139), (-45298741, 418929887),
                      (10**15, 0), (-985342736850052, -135039336084961))),
    ((1, 2, 11, 12), ((1954485259, -146194484), (-1954485260, 146194485),
                       (10**15, 0), (-999999999848662, -198894))),
    ((0, 3, 6, 7), ((-44236908303927, -250793224464089),
                     (44236905856624, 250793215824602), (10**15, 0),
                     (-999999996865502, 8480592))),
)


def moments_and_scales():
    rows = source["pair"]["matched_rows"](heights, refine=True, radius_text="1e-12")
    model = source["pair"]["charged"]["equal"]["shell"]()[0]
    moments, scales = [], []
    for height, (w, parts) in zip(heights, rows):
        force, slope = source["ball"]["radial_force_and_slope"](parts)
        assert force > 0 and -40*force/(1+5*w)-slope > arb(".012")
        scales.append(25/((1+5*w)**16*force**2))
        moments.append(source["inverse_moment"](model, height, -4, 6))
    return moments, scales


def check_diagonal(moments, scales):
    responses = [[s*M[i,i].real for i in range(19)] for M, s in zip(moments, scales)]
    for first, last in zip(responses, responses[1:]):
        assert all(a > b > 0 for a, b in zip(first, last))
    low, high = fmpq(97806,100000), fmpq(97808,100000)
    for a, b in zip(responses[0], responses[-1]):
        assert (a-b)/(a+b) > low
    a, b = responses[0][1], responses[-1][1]
    assert (a-b)/(a+b) < high
    print("十九站对角制备的最优最大平方谱力误差在 97.806% 至 97.808% 之间")


def certificate_matrix(moments, scales, weights):
    # 每个逆矩半正定。先取整个实系数的下端，可保持同一矩阵各元素之间的相关性。
    return sum((M*(s*y).lower() for M, s, y in zip(moments, scales, weights)), acb_mat(19,19))


def check_three(moments, scales):
    certificate = certificate_matrix(moments, scales, dual)
    for size in (1, 2, 3):
        for sites in combinations(range(19), size):
            block = acb_mat([[certificate[i,j] for j in sites] for i in sites])
            assert block.det().real > 0, sites
    assert -sum(dual) == 1006 and sum(map(abs, dual)) == 201818
    print("十九站的全部 969 个三站主块正定，三站混合的相对误差大于 1006/201818")


def response(moment, ray):
    sites, coordinates = ray
    values = [acb(re, im) for re, im in coordinates]
    return sum(v.conjugate()*moment[i,j]*u for i, v in zip(sites, values)
               for j, u in zip(sites, values)).real


def positive_weights(moments, scales, source_rays):
    column_values = [[s*response(M, ray) for ray in source_rays] for M, s in zip(moments, scales)]
    factors = [sum(column).mid() for column in zip(*column_values)]
    assert all(f > 0 for f in factors)
    system = arb_mat([[x/f for x, f in zip(row, factors)] for row in column_values])
    weights = system.solve(arb_mat([[1]]*6)).entries()
    assert all(w > 0 for w in weights), weights
    return weights


def check_four(moments, scales):
    weights = positive_weights(moments, scales, rays)
    print("六个至多四站的源分量共同稳定六处，归一后的正系数", [w.str(6) for w in weights])


if __name__ == "__main__":
    moments, scales = moments_and_scales()
    check_diagonal(moments, scales)
    check_three(moments, scales)
    check_four(moments, scales)
