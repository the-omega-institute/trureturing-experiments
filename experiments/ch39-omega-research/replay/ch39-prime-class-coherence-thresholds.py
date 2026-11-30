"""由同素数幂相干转到同模十三旋转特征相干的最少权重。"""
from pathlib import Path
from runpy import run_path

from flint import arb

waves = run_path(str(Path(__file__).with_name("ch39-prime-cubic-coordinate-waves.py")))


def threshold(a,b):
    if a>0:
        return arb(0)
    assert a<0
    if b<0:
        return None
    assert b>0
    return -a/(b-a)


def verify():
    rates = waves["joint"]["gw"]["returns"]["expected_ratios"]
    heights = (36,*rates)
    atom = waves["spectra_at"](heights)
    character = waves["spectra_at"](heights,shared_character=True)
    bounds = {(h,mode):[] for h in rates for mode in ("前缀","单层")}
    for (order,A,L),(same,B,K) in zip(atom,character,strict=True):
        assert order==same
        for h,(_,raw) in rates.items():
            target = 1/arb(raw,arb(".000001"))**2
            for mode,old,new in (("前缀",A,B),("单层",L,K)):
                for o,base,n,ref in zip(old[h],old[36],new[h],new[36],strict=True):
                    v = threshold(o-target*base,n-target*ref)
                    if v is not None:
                        bounds[h,mode].append(v)
    expected = {(5457,"前缀"):(".26383",".26387"),(6447,"前缀"):(".08059",".08061"),
                (7975,"前缀"):(".30757",".30762"),(5457,"单层"):(".12183",".12188")}
    for key,all_values in bounds.items():
        smallest = min(v.lower() for v in all_values).union(min(v.upper() for v in all_values))
        if key in expected:
            lo,hi = map(arb,expected[key])
            assert lo<smallest<hi
        else:
            assert smallest.is_zero()
        print(*key,"最小同特征相干份额",smallest.str(7))


if __name__ == "__main__":
    verify()
