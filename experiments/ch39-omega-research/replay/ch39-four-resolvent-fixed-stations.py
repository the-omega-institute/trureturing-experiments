"""固定源端时六处匹配的最少站数，以及与四站相干下界同时取等的构造。"""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb_mat

coherence = run_path(str(Path(__file__).with_name("ch39-four-resolvent-coherence.py")))
duals = (
    coherence["dual"],
    (4874, 6326, -1202, -35222, 100000, -74903),
    (20947, 46699, 41110, -100000, -70199, 61298),
    (46965, -100000, 25558, -22375, -20543, 64918),
    (3387, 20316, 7633, -100000, 79969, -11582),
    (60759, 60931, 2209, -100000, -92333, 65202),
    (19531, 2160, -100000, -10782, 14333, 74568),
)
rays = (
    ((0, 5, 6, 16), ((-172070535, -24571482), (-226864682, -16406997),
                        (-312693250, 15601805), (10**14, 0))),
    ((0, 6, 13, 16), ((-2732205, -249632), (-5026209, 42276990),
                        (-98387562565992, -13555523798295), (10**14, 0))),
    ((0, 5, 6, 13), ((-204251622, 13074869), (-200625643, 11327972),
                        (-307476280, 2768785), (10**14, 0))),
    ((0, 5, 6, 13), ((-199947534, 9161684), (-200695988, 18340009),
                        (-311493260, -26991), (10**14, 0))),
    ((0, 5, 6, 13), ((-200853482, 9128559), (-199991013, 16936748),
                        (-311241378, 1339739), (10**14, 0))),
    ((0, 5, 13, 16), ((677285, 27494436), (-851732, 27560739),
                        (10**14, 0), (-99975712221713, -16053877880))),
)


def exclusions(moments, scales):
    remaining = set(combinations(range(19), 4))
    for weights in duals:
        assert -sum(weights)*100000 > 42*sum(map(abs, weights))
        matrix = coherence["certificate_matrix"](moments, scales, weights)

        @lru_cache(maxsize=None)
        def positive_leading_minors(sites):
            if not sites:
                return True
            block = acb_mat([[matrix[i,j] for j in sites] for i in sites])
            return positive_leading_minors(sites[:-1]) and block.det().real > 0

        remaining = {s for s in remaining if not positive_leading_minors(s)}
    assert not remaining, sorted(remaining)
    print("3876 组固定四站的最大平方谱力相对误差均大于 0.042%")


def verify():
    moments, scales = coherence["moments_and_scales"]()
    exclusions(moments, scales)
    assert {s for sites, _ in rays for s in sites} == {0,5,6,13,16}
    assert all(len(sites) == len(set(sites)) == len(v) == 4 for sites, v in rays)
    weights = coherence["positive_weights"](moments, scales, rays)
    print("共用固定五站，每次相干四站，六处稳定的归一正权", [v.str(5) for v in weights])


if __name__ == "__main__":
    verify()
