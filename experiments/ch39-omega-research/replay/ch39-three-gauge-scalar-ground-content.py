"""原三支标量系数的等引力质量组：最小维数和非阿贝尔表示唯一性。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parent
packet = run_path(str(root/"ch39-electroweak-charge-packets.py"))
source = run_path(str(root/"ch39-six-threshold-count.py"))


def representations(limit):
    rep = packet["representation"]
    p = 0
    while rep(p,0)[0] <= limit:
        for q in range(p+1):
            d,i = rep(p,q)
            for w in range(1,limit//d+1):
                yield (p,q,w),d*w,i*w,d*w*(w*w-1)//6
        p += 1


def verify():
    hyper, weak, color = [Fraction(v,15) for v in source["SCALAR"]]
    target = (6*color,6*weak,5*hyper)
    assert target == (2,4,Fraction(2,3))
    limit = 8
    states = [{} for _ in range(limit+1)]
    states[0][(0,0)]=[()]
    for rep,size,color,weak in representations(limit):
        for n in range(size,limit+1):
            for (c,w),words in states[n-size].items():
                matches=states[n].setdefault((c+color,w+weak),[])
                matches.extend(word+(rep,) for word in words)
    pairs=[(n,low,high) for n,row in enumerate(states) for (c,w),lows in row.items()
           for low in lows for high in row.get((c+2,w+4),())]
    assert pairs==[(8,((0,0,1),)*8,((0,0,2),(1,0,2)))]
    assert 6*Fraction(1,6)**2+2*Fraction(1,2)**2==target[2]
    assert packet["representation"](2,0)==(6,5)
    assert packet["representation"](1,0)==(3,1)
    assert 6*Fraction(1,3)**2==2*3*Fraction(1,3)**2
    print("底本要求的色与弱两倍指标、超荷平方迹",target)
    print("第36枚、八个目标高度共用引力谱时的最少复标量分量",936*8,4212*8)
    print("单高度同时最小的非阿贝尔指标、超荷平方迹",468*2,468*4,468*target[2])


if __name__=="__main__":
    verify()
