"""十九个不同能级嵌入三代规范纤维时，枚举可用的三阶混合规范元素。"""
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

COLUMNS = run_path(str(Path(__file__).with_name("ch39-weyl-higgs-cyclic-readout.py")))["columns"]


def assignment(a,b):
    species = COLUMNS(a,b)
    # 每个不可约副本至多承载一个可见能量。三代外尔、一个 H、三个无荷单态用尽十九个副本。
    blocks = [weights for weights in species[:5] for _ in range(3)]+[species[5]]+[[0]]*3
    states = {(0,0,0):()}
    for weights in blocks:
        following = {}
        for counts,choices in states.items():
            for k in sorted({v%3 for v in weights}):
                new = tuple(c+int(j==k) for j,c in enumerate(counts))
                if all(x<=y for x,y in zip(new,(7,6,6))):
                    following.setdefault(new,(*choices,k))
        states = following
    return states.get((7,6,6))


def verify():
    all_classes,working = [],[]
    for a in combinations_with_replacement(range(3),2):
        for b in combinations_with_replacement(range(3),3):
            if (sum(a)+sum(b))%3 or not any((*a,*b)):
                continue
            all_classes.append((a,b))
            allocation = assignment(a,b)
            if allocation is not None:
                working.append((a,b))
                print("可行的二块、三块对角指数以及所选扇区",a,b,allocation,flush=True)
    assert len(all_classes)==19 and len(working)==11
    assert all(len(set(b))>1 for a,b in working)
    assert sum(len(set(a))>1 for a,b in working)==7
    assert ((1,2),(0,1,2)) in working and ((1,2),(0,0,0)) not in working
    print("三阶共轭类数、可承载十九站的类数",len(all_classes),len(working),flush=True)


if __name__=="__main__":
    verify()
