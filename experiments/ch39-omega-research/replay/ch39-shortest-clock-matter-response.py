"""最短三弦接入独立相位后，原五荷曲率在任意相位偏置下的区间包围。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

prior = run_path(str(Path(__file__).with_name("ch39-heavy-shell-interaction-all-strengths.py")))
ward, block = prior["ward"],prior["block"]
shell = ward["shell"]


def curvatures(index):
    height = acb.zeta_zero(index).imag
    rate = 6*shell["theta"](12)
    other, heavy = list(range(9)),list(range(9,19))
    total, actual = arb(0),arb(0)
    adjoint = lambda m: m.conjugate().transpose()
    for q,n in zip(ward["charges"],ward["multiplicities"]):
        h,j,b = ward["clock_kernel_and_derivatives"](height,q)
        assert all(z.is_zero() for m in (j,b) for z in block(m,heavy,heavy).entries())
        inv = block(h,heavy,heavy).inv()
        def value(phase):
            for i,k,d,z in shell["edges"]:
                if d != 12:
                    continue
                assert i in other and k in heavy
                h[i,k] = -z**q*phase
                j[i,k] = acb(0,q*rate)*h[i,k]
                b[i,k] = -(q*rate)**2*h[i,k]
                h[k,i],j[k,i],b[k,i] = [m[i,k].conjugate() for m in (h,j,b)]
            l,l1,l2 = [block(m,other,heavy) for m in (h,j,b)]
            a = block(h,other,other)-l*inv*adjoint(l)
            a1 = block(j,other,other)-l1*inv*adjoint(l)-l*inv*adjoint(l1)
            a2 = block(b,other,other)-l2*inv*adjoint(l)-2*l1*inv*adjoint(l1)-l*inv*adjoint(l2)
            # 不确定相位下也认证光谱正性，重块是已证正定的主子式。
            for k in range(1,10):
                assert block(a,range(k),range(k)).det().real>0
            g = a.inv()
            return ward["trace_real"](g*a2-g*a1*g*a1)
        measured = value(acb(0,q*rate*height).exp())
        any_bias = value(acb(arb(0,1),arb(0,1)))
        actual += n*measured
        total += n*any_bias
    return actual,total


def verify():
    values = {}
    for n in (36,3539,5457):
        direct, bound = curvatures(n)
        assert bound.contains(direct)
        print(n,"原始最短六次钟相位、每条短边可独立取偏置的曲率", direct.str(15),bound.str(12,more=True))
        values[n] = bound
    assert arb(129) < values[36] < arb(147)
    assert arb(-33) < values[3539] < arb(-27)
    assert arb(2) < values[5457] < arb(8)


if __name__=="__main__":
    verify()
