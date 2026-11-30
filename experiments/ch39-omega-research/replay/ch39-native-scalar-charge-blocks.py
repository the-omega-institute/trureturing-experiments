"""以固定标量表示直和原壳质量矩阵，同时生成各网格的色响应与共同引力读数。"""
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def verify():
    data = source["endpoints"]()
    reference = [1/x for baseline, _ in data for x in baseline]
    live = [1/x for _, target in data for x in target]
    assert len(live) == len(reference) == 468
    for grid,(ref, target) in enumerate(data):
        charged = ref+[x for k,(_,row) in enumerate(data) if k!=grid for x in row]
        neutral = target+[x for k,(row,_) in enumerate(data) if k!=grid for x in row]
        assert len(charged) == len(neutral) == 468
        # 用有重数模式身份核对直和，不依赖区间对象的精确相等比较。
        assert sorted(map(id,charged+neutral)) == sorted(id(x) for pair in data for row in pair for x in row)
    def diff(f):
        return sum(f(v) for v in live)-sum(f(v) for v in reference)
    fourth = diff(lambda y:y**4)
    vacuum = -diff(lambda y:y*y*y.log())/2
    assert arb("-1079066.25") < fourth < arb("-1079066.24")
    assert arb(".66723748") < vacuum < arb(".66723749")
    print("35 到 36 的四阶矩、去截止有限真空差",fourth.str(15),vacuum.str(15))
    for p in (2,3):
        delta = diff(lambda y:y.expint(p))
        lower = arb(".48516645" if p==2 else ".22023701")
        assert lower < delta < lower+arb("1e-8")
        print("单位截止上的引力核阶次和差",p,delta.str(15))
    assert all(diff(lambda y:y**k).contains(0) for k in range(1,4))


if __name__ == "__main__":
    verify()
