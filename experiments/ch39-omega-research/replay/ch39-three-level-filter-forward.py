"""两次取值的共同单峰谱权排除；三次取值的达到与前向预测。"""
from pathlib import Path
from runpy import run_path

from flint import arb

ROOT = Path(__file__).resolve().parent
SOURCE_PAIR = (2346136,2346144)
TARGETS = tuple(range(2346148,2346171,2))


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def sharp_counts(tables,group_levels):
    pairs = set()
    for rows in tables.values():
        prefix = [(0,0)]
        for _,(a,b) in group_levels(rows):
            x,y = prefix[-1]
            prefix.append((x+a,y+b))
        pairs.update((u-x,v-y) for i,(x,y) in enumerate(prefix) for u,v in prefix[i:])
    assert max(x-y for x,y in pairs)==5
    assert {(x,y) for x,y in pairs if x-y==5}=={(7,2),(15,10),(16,11)}
    # q_A>0.480、q_B<0.256。若 f=a+b*1_I，则 b/19*(X-Y)=q_A-q_B。
    gap = arb(".480")-arb(".256")
    bmin = 19*gap/5
    assert 19*gap>4
    assert 1-bmin*(1-arb(7)/19)<arb(".480")
    assert bmin*10/19>arb(".256")


def priors(rows):
    result = []
    for row in rows:
        edges = (arb(10),arb(39),arb(2751)/16)
        assert all(x<t or x>t for x in row for t in edges)
        narrow = sum(edges[0]<x<edges[1] for x in row)
        wide = sum(edges[0]<x<edges[2] for x in row)
        result.append(arb(3*narrow+wide)/76)
    return result


def verify():
    monotone = load("two-spectra-monotone-priors")
    assert monotone["probabilities"]()>arb(".2239")
    spectra = load("common-spectral-band-minima")
    tables = spectra["spectra"](SOURCE_PAIR)
    sharp_counts(tables,spectra["level_groups"])
    key = (1,"折叠谱","原单位")
    train = dict(zip(SOURCE_PAIR,priors(tables[key]),strict=True))
    assert train[SOURCE_PAIR[0]].contains(arb(37)/76) and train[SOURCE_PAIR[1]].contains(arb(1)/4)
    compare = load("two-band-count-forward")["compare"]
    selected,available = compare(train)
    assert selected==available==list(SOURCE_PAIR)
    predictions = dict(zip(TARGETS,priors(spectra["spectra"](TARGETS)[key]),strict=True))
    print("冻结三值函数的新参考概率之76倍",[(n,(76*p).str(8)) for n,p in predictions.items()],flush=True)
    assert all(p.contains(arb(k)/76) for p,k in zip(predictions.values(), [19]*7+[20]+[31]*4,strict=True))
    selected,available = compare(predictions)
    assert not selected and available==[2346162]
    print("三值规则选中、全部可行、漏选",selected,available,sorted(set(available)-set(selected)),flush=True)


if __name__=="__main__":
    verify()
