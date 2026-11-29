"""十八条定向大圆中途允许固定酉散射后的零点覆盖界与局域换线实例。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def nearest_integer(x):
    k = (x+arb(".5")).floor().unique_fmpz()
    assert k is not None
    return abs(x-arb(k))


def verify():
    directory = Path(__file__).parent
    spin = run_path(str(directory/"ch39-spin-clock-return-arcs.py"))
    geo = run_path(str(directory/"ch39-arc-relative-determinant.py"))
    ctx.prec = 160
    sites, pi = geo["sites"], arb.pi()
    segments, next_segment = {}, {}
    for i in range(6):
        for j in (6,7,8):
            d = sum((a-b)**2 for a,b in zip(sites[i],sites[j],strict=True))
            short = geo["theta"](d)
            berry = spin["transport"](sites[i],sites[j])
            segments[i,j] = (short,berry)
            segments[j,i] = (2*pi-short,-berry.conjugate())
            next_segment[i,j] = (j,i)
            next_segment[j,i] = (i,j)
    assert len(segments) == 36 and sum(t for t,z in segments.values()).overlaps(36*pi)
    corners = (0,7,2,8)
    for idx,v in enumerate(corners):
        a,b = corners[idx-1],corners[(idx+1)%4]
        next_segment[a,v],next_segment[b,v] = next_segment[b,v],next_segment[a,v]
    unseen = set(segments)
    loops = []
    while unseen:
        start = min(unseen)
        edge = start
        length,phase,number = arb(0),acb(1),0
        while edge in unseen:
            unseen.remove(edge)
            t,z = segments[edge]
            length += t
            phase *= z
            number += 1
            edge = next_segment[edge]
        assert edge == start
        loops.append((length/(2*pi),phase,number))
    assert Counter(n for l,z,n in loops) == {2:14,4:2}
    for a,z,n in loops:
        if n == 2:
            assert a.overlaps(arb(1)) and z.overlaps(acb(-1))
    split = sorted([(a,z) for a,z,n in loops if n == 4],key=lambda x:float(x[0]))
    c = (geo["theta"](804)-geo["theta"](724))/pi
    assert split[0][0].overlaps(2-c) and split[1][0].overlaps(2+c)
    assert (split[0][1]*split[1][1]).overlaps(acb(1))
    eps = arb(".005")
    predicted = 10*eps - (28-3*c*c)*eps**2
    assert arb(".04930002") < predicted < arb(".04930003")
    count = [0,0]
    N = 1024
    for zero in acb.zeta_zeros(1,N):
        h = zero.imag
        distances = [nearest_integer(h-arb(".5"))]
        for a,z in split:
            distances.append(nearest_integer(a*h+z.arg()/(2*pi))/a)
        grid = nearest_integer(18*h)/18
        for j,values in enumerate((distances,[grid])):
            assert all(x < eps or x > eps for x in values)
            count[j] += any(x < eps for x in values)
    assert count == [69,187]
    print("局域换线两类新圈长除以 2π", [a.str(14) for a,z in split])
    print("容差 0.005 的换线图极限比例、全类最佳极限比例", predicted.str(14),36*eps)
    print("前 1024 枚中的换线图与均匀频移图命中数", count)


if __name__ == "__main__":
    verify()
