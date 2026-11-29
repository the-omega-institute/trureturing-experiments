"""全频端点响应相同的六环及双三角，和隐藏重模的有限阈值差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpq


def hidden_block(cycles,gain):
    matrix = acb_mat(6,6)
    for i in range(6):
        matrix[i,i] = 3
    for cycle in cycles:
        for i,j in zip(cycle,cycle[1:]+cycle[:1],strict=True):
            matrix[i,j] -= gain
            matrix[j,i] -= gain.conjugate()
    return matrix


def verify():
    ctx.prec = 224
    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    geo,model = chiral["geo"],chiral["model"]
    R = (geo["theta"](804)/geo["theta"](12))**2
    u = chiral["arc"]["first_arc"]()
    reference = R*(model["mz"]/arb("1e13"))**2
    _,_,d,z = next(edge for edge in geo["edges"] if edge[:2]==(0,7))
    assert d==724
    six,triangles = ((0,1,2,3,4,5),),((0,1,2),(3,4,5))
    root = acb(0,arb.pi()/3).exp()
    ones = acb_mat([[1] for _ in range(6)])
    eye = acb_mat([[int(i==j) for j in range(6)] for i in range(6)])
    def proj(row):
        return -(115*row[0]-333*row[1]+218*row[2])/arb(218)
    p = [proj(row) for row in model["weyl"]]
    a = [row[1]-row[0] for row in model["weyl"]]
    r = sum(x for x in a if x>0)/sum(x for x in p if x>0)
    t = arb(21)/25
    matter_weights = [((1-r*t)*x+t*y)/arb.pi() for x,y in zip(p,a,strict=True)]
    H = model["higgs"]
    h = ((1-r*t)*proj(H)+t*(H[1]-H[0]))/(2*arb.pi())
    v = ((1-r*t)*7*proj((0,2,3))+t*14)/(4*arb.pi())

    for cycles,expected in ((six,fmpq(13,45)),(triangles,fmpq(3,10))):
        diagonal = (hidden_block(cycles,acb(1))+eye).inv()[0,0]
        assert abs(diagonal-arb(expected))<arb("1e-40")
    assert fmpq(3,10)-fmpq(13,45)==fmpq(1,90)
    cases = ((1,".084534247","-.098023561"),(35,".227230636","-.051407279"),
             (11431,".168397400","-.002356738"),(2346312,"-.179572948","-.082001453"))
    for n,fermion_expected,total_expected in cases:
        clock = geo["phases"](acb.zeta_zero(n).imag)[d]
        increments = {}
        for q in (0,*model["charges"]):
            gain = (z*clock)**q
            levels = [3-2*(gain*root**j).real for j in range(6)]
            b = arb(9)/5
            b6 = hidden_block(six,gain)+b*eye
            b3 = hidden_block(triangles,gain)+b*eye
            response = 6/(b+levels[0])
            for block in (b6,b3):
                assert abs((ones.transpose()*block.inv()*ones)[0,0]-response)<arb("1e-35")
            A = (3+b)**3-3*(3+b)
            hol = (gain**3).real
            assert abs(b3.det()/b6.det()-(A-2*hol)/(A+2*hol))<arb("1e-35")

            def diff(kind):
                scale = 1/u if q in (1,3) else u
                masses = [scale*(s if kind=="V" else s*s) for s in levels]
                def finite(mass):
                    raw = model["scalar"](mass,R) if kind=="H" else model["sheet"](mass,R,kind=="V")
                    return raw-arb(0).union((reference/(8*mass)).upper())
                reads = [finite(mass) for mass in masses]
                return sum(reads[::2])-sum(reads[1::2])
            increments[q] = diff("V" if q==0 else "F")
            if q==3:
                scalar = diff("H")
        total = sum(w*increments[q] for w,q in zip(matter_weights,model["charges"],strict=True))
        total += h*scalar-v*increments[0]
        assert abs(increments[1]-arb(fermion_expected))<arb("5e-10")
        assert abs(total-arb(total_expected))<arb("5e-10")
        print(n,"荷一费米阈值差、全场联合投影差", increments[1].str(13),total.str(13))


if __name__=="__main__":
    verify()
