"""固定电荷分解的连续质量路径，计算最少穿越数和总谱漂移。"""
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("ch39-gravity-across-zero-heights.py")))


def verify():
    coordinates, references, targets = source["geometry"]()
    order = sorted(range(len(coordinates)), key=lambda j: coordinates[j].mid())
    z = [coordinates[j].log() for j in order]
    assert len(z) == 4212 and all(a < b for a,b in zip(z,z[1:]))
    gaps = [b-a for a,b in zip(z,z[1:])]
    records = []
    for grid, ref in enumerate(references):
        neutral_reference = set.union(*references)-ref
        for h in range(36,43):
            left = neutral_reference | targets[h][grid]
            right = neutral_reference | targets[h+1][grid]
            difference = 0
            swaps = 0
            active = []
            for j,index in enumerate(order):
                difference += int(index in left)-int(index in right)
                swaps += abs(difference)
                if difference:
                    active.append(j)
            assert difference == 0 and len(left) == len(right) == 468
            moves = max(gaps[j] for j in active)/2
            # 分别在两个固定电荷子空间按位置排序配对。
            action = 0
            for neutral in (True,False):
                i_left = [j for j,index in enumerate(order) if (index in left)==neutral]
                i_right = [j for j,index in enumerate(order) if (index in right)==neutral]
                action += sum((z[a]-z[b])**2 for a,b in zip(i_left,i_right) if a!=b)
            records.append((grid,h,swaps,moves,action))
    assert len(records) == 84
    assert min(r[2] for r in records) == 272 and max(r[2] for r in records) == 604
    for title,j in (("最小最大对数漂移",3),("最小平方速度积分",4)):
        low = min(r[j] for r in records)
        high = max(r[j] for r in records)
        assert low > 0 and high.is_finite()
        print(title,low.str(14),high.str(14))
    print("各网格连续七段的最少简单交叉数",
          [sum(r[2] for r in records if r[0]==g) for g in range(12)])


if __name__ == "__main__":
    verify()
