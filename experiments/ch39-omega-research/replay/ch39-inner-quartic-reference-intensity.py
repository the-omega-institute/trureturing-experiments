"""用第35枚的独立四点强度区分三内站共同四次势与全部中心高斯混合。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb

model = run_path(str(Path(__file__).with_name("ch39-inner-radial-quartic-crossing.py")))


def verify():
    coefficients, (norm, _, _), _ = model["moments"](35)
    dimension, order = model["dimension"], model["order"]
    t = arb(".00115974305430").union(arb(".00115974305433"))
    radial = [((arb(dimension+k)/2).gamma()/(arb(dimension)/2).gamma())
              for k in range(order+6)]
    unnormalized = []
    for j in range(5):
        value = arb(0)
        for k in range(order,-1,-1):
            value = coefficients[k][0]*radial[k+j]/radial[k]-t*value
        remainder = radial[order+1+j]*(t.upper()*norm)**(order+1)/factorial(order+1)
        unnormalized.append(value+arb(0,remainder.upper()))
    z = unnormalized[0]
    assert z > 0
    m1,m2,_,m4 = [t**k*unnormalized[k]/z for k in range(1,5)]
    ratio = m2/m1**2
    slope = -(m4-m2**2)
    assert arb("1.01117619") < ratio < arb("1.01117621") < 1+arb(1)/dimension
    assert arb("-4.066e-11") < slope < arb("-4.065e-11")
    print("第35枚独立参考读数 E[X], E[X²], E[X²]/E[X]², dE[X²]/dλ",
          m1.str(13),m2.str(13),ratio.str(13),slope.str(13))


if __name__ == "__main__":
    verify()
