"""单位色阈值的标准模型商群约束及无色单态时最小的等维表示组。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def representation(p, q):
    d = (p+1)*(q+1)*(p+q+2)//2
    index, rem = divmod(d*(p*p+p*q+q*q+3*p+3*q),12)
    assert rem == 0
    return d,index


def verify():
    # I/d >= 1/3，所以 I<=16 的表示组维数至多48。
    limit = 48
    indices = [set() for _ in range(limit+1)]
    indices[0].add(0)
    p = 1
    while representation(p,0)[0] <= limit:
        for q in range(p+1):
            d,i = representation(p,q)
            for n in range(d,limit+1):
                indices[n].update(w+i for w in indices[n-d])
        p += 1
    pairs = [(d,i) for d,row in enumerate(indices) for i in row if i+1 in row]
    assert min(d for d,i in pairs) == 24 and min(i for d,i in pairs)==17
    low = [(1,0,Fraction(-4,3)), (1,0,Fraction(-1,3))] + [(2,0,Fraction(1,3))]*3
    high = [(1,1,Fraction(1)), (1,1,Fraction(0)), (1,1,Fraction(0))]
    def number(packet):
        dim = color = hyper = 0
        for p,q,y in packet:
            d,i = representation(p,q)
            assert (y+Fraction(p-q,3)).denominator==1
            dim += d
            color += i
            hyper += d*y*y
        return dim,color,hyper
    assert number(low) == (24,17,Fraction(23,3))
    assert number(high) == (24,18,Fraction(8))
    data = source["endpoints"]()
    all_positions = sorted((v for pair in data for row in pair for v in row),key=lambda x:x.mid())
    assert len(all_positions)==936 and all(a<b for a,b in zip(all_positions,all_positions[1:]))
    for small in data[:4]:
        for large in data[4:]:
            positive = len(small[0])+len(large[1])
            negative = len(small[1])+len(large[0])
            assert (positive,negative)==(80,80)
    print("低、高表示组的维数、两倍色指标、弱单态超荷平方迹", number(low),number(high))
    print("逐对超荷标量阈值差总变差下界",Fraction(160,6),"固定弱曲线时",Fraction(160,3))
    print("仅用非平凡颜色表示的每端最少颜色分量与总指标",936*24,936*17+468)


if __name__=="__main__":
    verify()
