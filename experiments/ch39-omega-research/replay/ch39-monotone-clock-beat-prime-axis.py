"""用两钟拍频定窗，有限有理数核验全部中心单峰频率权的极小轴角与首个可达半宽。"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("ch39-integer-wilson-prime-bands.py")))
plus, times, absolute, arc, harmonics = [base[k] for k in ("plus","times","absolute","arc","harmonics")]


def multiply(a,b):
    vals = [x*y for x in a for y in b]
    return min(vals), max(vals)


def reciprocal(a):
    assert 0 < a[0]
    return 1/a[1], 1/a[0]


def logn(n):
    k = n.bit_length()-1
    return plus(times(k,base["log_unit"](Q(2))),base["log_unit"](Q(n,1<<k)))


def verify():
    ref = arc(244)
    a,b = [plus(arc(d),times(-1,ref)) for d in (724,804)]
    beat = plus(b,times(-1,a))
    s0 = Q(3822025,12563572)
    cap = Q(135,1000)
    rows = []
    for i in range(3):
        for j in range(-2,3):
            if (i,j) <= (0,0):
                continue
            freq = times(2,absolute(plus(times(i,a),times(j,b))))
            assert freq[1]+cap < logn(43)[0]
            g = harmonics
            p = 16*g(1,i)*g(1,j)+32*(g(2,i)*g(1,j)+g(1,i)*g(2,j))
            q = -64*g(2,i)*g(2,j)
            for n in range(2,43):
                if not base["prime_power"](n):
                    continue
                center = logn(n)
                gap = absolute(plus(freq,times(-1,center)))
                assert freq[0]+center[0] > cap
                if gap[0]>cap:
                    continue
                assert gap[1]<cap
                prime = next(v for v in range(2,n+1) if n%v==0)
                scale = 1<<40
                k = isqrt(n*scale**2)
                mass = multiply(logn(prime),(Q(scale,k+1), Q(scale,k)))
                rows.append((gap,n,p,q,mass))
    rows.sort()
    assert all(v[0][1]<w[0][0] for v,w in zip(rows,rows[1:]))
    assert [n for _,n,_,_,_ in rows] == [13,2,5,3,32,7,16,31,37,13,2]
    assert rows[4][0][1] < beat[0] <= beat[1] < rows[5][0][0]
    first = second = triangular_p = triangular_q = (Q(0), Q(0))
    for k,(gap,n,p,q,mass) in enumerate(rows):
        first = plus(first,times(p,mass))
        second = plus(second,times(q,mass))
        slope = plus(first,times(2*s0,second))
        if k < 10:
            assert slope[0]>0
        else:
            assert slope[1]<0 and second[0]>0
        if k<5:
            assert second[0]>0
            # 在 s=1/4 的导数，头两项逐项严格等于零。
            if k<2:
                assert p+q/2==0
            else:
                assert plus(first,times(Q(1,2),second))[0]>0
            taper = plus((Q(1),Q(1)),times(-1,multiply(gap,reciprocal(beat))))
            triangular_p = plus(triangular_p, times(p,multiply(mass,taper)))
            triangular_q = plus(triangular_q, times(q,multiply(mass,taper)))
        if k==2:
            assert first[0]>0
    root = times(Q(-1,2),multiply(triangular_p,reciprocal(triangular_q)))
    assert Q(19716527,10**8) < root[0] < root[1] < Q(19716530,10**8)
    gl,gr = rows[-1][0]
    assert Q(13106880,10**8) < gl <= gr < Q(13106882,10**8)
    print("给定钟差半宽的单峰窗极小平方正弦全域",0,Q(1,4))
    print("三角窗极小平方正弦 ×10^8 的整数包围",19716527,19716530)
    print("单峰窗首次可实现原角的半宽 ×10^8 的整数包围",13106880,13106882)


if __name__ == "__main__":
    verify()
