"""两种连续弧谱都允许任意非负整数重数时，分类窄窗的全部匹配。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

count = run_path(str(Path(__file__).with_name("ch39-continuum-tower-count.py")))
equal, arc = count["equal"], count["arc"]


def root(masses):
    rows = equal["transverse"]["crossing"]["projectors"]
    q = equal["q"]
    w, ell = q("-.2497"), q("24.21")
    for _ in range(3):
        end = equal["taylor"]["end"](masses, w, ell, resolution=32)
        dw, dl = [equal["flow"]["dot"](r, end) for r in rows]
        w, ell = (w-dw).mid(), (ell-dl).mid()
    center = (str(float(w)), str(float(ell)))
    return equal["root_boxes"]([masses], center=center, iterations=3,
                               rw_text="1e-8", rl_text="4e-7")[0]


def verify():
    model, _, _ = equal["shell"]()
    def logs(height):
        ctx.prec = 384
        phase = model["phases"](acb.zeta_zero(height).imag)
        return [v.log()/2-arb(32).log() for v in arc["light_levels"](model, phase)]

    high = arb(200000).log()/2-arb(32).log()
    reference = logs(35)
    pure = root((13*reference, high))
    by_height = {}
    for height in range(36, 44):
        target = logs(height)
        worst = max(count["difference_upper"](a*reference+(total-a)*target, high)
                    for total in range(13) for a in range(total+1))
        assert worst < 0
        margin = min(count["large_counts"](((reference, a), (target, 14-a)))
                     for a in range(15))
        assert margin > 0
        solutions = [pure]
        for n in range(1, 14):
            solutions.append(root(((13-n)*reference+n*target, high)))
        by_height[height] = solutions
        gaps = [v[0]-u[0] for u, v in zip(solutions, solutions[1:])]
        minimum = equal["q"]("3e-6")
        assert all(x > minimum for x in gaps) or all(x < -minimum for x in gaps)
        print(height, "至多十二座的最大超弱差上界", float(worst),
              "至少十四座的最小正流缺口", float(margin),
              "总数十三的可行分配数", len(solutions),
              "相邻分配的质量参数最小间距下界", float(min(abs(x).lower() for x in gaps)),
              flush=True)

    assert all(w > pure[0] for w, _ in by_height[36][1:])
    assert all(w < pure[0] for w, _ in by_height[41][1:])
    gap = min(w.lower() for w, _ in by_height[36][1:])-max(
        w.upper() for w, _ in by_height[41][1:])
    assert gap > equal["q"](".000047")
    print("两高度均使用当前谱时的质量参数间距下界", float(gap), flush=True)


if __name__ == "__main__":
    verify()
