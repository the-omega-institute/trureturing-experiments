"""五种荷各有独立正质量谱时，十一处平方谱力的连续质量对偶及有限正权上界。"""
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import arb, arb_poly, ctx

mass = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-mass.py")))
ward = mass["ward"]
polynomials = cache(mass["polynomials"])
cases = (
    (False, (1138,1342,3539,5457,6447),
     (1956271786078,-3016829041052,1069937081449,1718036177352,-1708628456241),
     ((1,603880,7143516203494293504), (1,604520,305048197266575936),
      (-3,618280,250633474890346784), (-3,618920,80255102497780320))),
    (True, (36,1342,3539,5457,6447),
     (2768756201942,-3976752864501,1219567721489,2085758072087,-2074142630051),
     ((1,602920,326646272405392768), (1,603880,14963901688849553408),
      (-3,617640,26828512056343144), (-3,618280,162815509629812352))),
)


def positive_on_half_line(poly):
    assert poly.degree()==187
    cuts = (0,10,10000,180000,197000,200000,202500,205000,207500,215000,270000,500000,2000000)
    for a,b in zip(cuts,cuts[1:]):
        # m=b+(a-b)/(1+t) 把 t>=0 映到 [a,b)，乘 (1+t)^187 后检查系数。
        local = poly(arb_poly([b,a-b]))
        reversed_poly = arb_poly(list(reversed(local.coeffs())))
        transformed = reversed_poly(arb_poly([1,1]))
        assert transformed.degree()==187 and all(c>0 for c in transformed.coeffs()), (a,b)
    tail = poly(arb_poly([cuts[-1],1]))
    assert all(c>0 for c in tail.coeffs())


def separate(heights, coeffs):
    for charge in ward["charges"]:
        rows = [polynomials(n,charge) for n in heights]
        numerator = arb_poly([0])
        for i, (weight, (p,_)) in enumerate(zip(coeffs,rows)):
            term = -p*weight
            for j,(_,den) in enumerate(rows):
                if j!=i:
                    term *= den
            numerator += term
        positive_on_half_line(numerator)


def response(n, atoms):
    assert all(weight>0 and triple_mass>=0 for _,triple_mass,weight in atoms)
    return sum(weight*mass["curvature"](polynomials(n,q),arb(triple_mass)/3)
               for q,triple_mass,weight in atoms)


def verify():
    ctx.prec = 1536
    original = ward["returns"]["expected_ratios"]
    rates = {n:arb(original[n][1],arb(".000001"))**2 if n in original else arb(1)
             for n in ward["heights"]}
    # 第 9931 枚的原速度比来自已发布的同一九次源留出复算。
    rates[9931] = arb(".92415").union(arb(".92417"))**2
    for anchored, heights, coeffs, atoms in cases:
        separate(heights,coeffs)
        y = [arb(z)/rates[n] for n,z in zip(heights,coeffs)]
        norm = sum(abs(v) for n,v in zip(heights,y) if not (anchored and n==36))
        lower = sum(y)/norm
        scale = 1/response(36,atoms) if anchored else arb(1)
        assert scale>0
        values = {n:r*scale*response(n,atoms) for n,r in rates.items()}
        assert all(v>0 for v in values.values())
        upper = max(abs(values[n]-1).upper() for n in ward["heights"])
        left,right = (".02056813",".02057136") if anchored else (".01690905",".01691209")
        assert arb(left) < lower < upper < arb(right)
        h_lo, h_hi = ("1.0050","1.0052") if anchored else ("1.0117","1.0119")
        assert arb(h_lo) < values[9931] < arb(h_hi)
        print("第 36 枚精确归一",anchored,"最优最坏误差的下、上界",
              lower.str(10),upper.str(10),"四原子在第 36 枚及第 9931 枚的修正平方比",
              values[36].str(11),values[9931].str(10),flush=True)


if __name__=="__main__":
    verify()
