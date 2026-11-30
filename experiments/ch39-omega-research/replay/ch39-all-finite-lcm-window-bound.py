"""算出对任意整数上限都足够的高度与舍入格，并用 2 至 16 的实际零点和复核。"""
from math import comb, factorial, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT/"ch39-yukawa-loop-prime-square.py"))


def correction(f, d, order):
    def hyper(y):
        z = y*d
        return (z.sinh()/z)**order
    total = (f/2).exp()*hyper(arb(1)/2)
    for j in range(32):
        r = arb(5)/2+2*j
        total -= (-r*f).exp()*hyper(r)
    width = order*d
    tail = (-(arb(5)/2+64)*(f-width)).exp()/(1-(-2*(f-width)).exp())
    return total+arb(0,tail.upper())


def check_range(x, order, height):
    width = arb(1)/(2*x)
    d = width/order
    half = order//2
    # 中心为分段多项式的整节点，交错部分全部用精确整数。
    density = sum((-1)**j*comb(order,j)*(half-j)**(order-1)
                  for j in range(half))/(2*d*factorial(order-1))
    assert density >= x
    zeros = source["certified_heights"](height)
    count = len(zeros)
    bits = ((64*count*x*(x+1))-1).bit_length()
    scale = 2**bits
    rounded = []
    for t in zeros:
        j = (t*scale+arb(1)/2).floor().unique_fmpz()
        assert j is not None
        midpoint = arb(j)/scale
        rounded.append((midpoint, 2*(d*midpoint).sinc()**order))
    err_tail = 2*arb(height)**2/(d*height)**order
    err_round = arb(count)*(x+1)/scale
    assert err_tail < arb(1)/(64*x) and err_round <= arb(1)/(64*x)
    running = 1
    for n in range(2, x+1):
        f = arb(n).log()
        spectral = correction(f,d,order)-sum(w*(f*t).cos() for t,w in rounded)
        delta = (err_tail+err_round).upper()
        value = ((spectral+arb(0,delta))*arb(n).sqrt()/density).exp()
        result = (value+arb(1)/2).floor().unique_fmpz()
        updated = lcm(running,n)
        assert result is not None and result == updated//running
        running = updated
    print("上限、窗阶、高度、零点数、小数位数、末项最小公倍数",x,order,height,count,bits,running)


def verify():
    ctx.prec = 192
    assert (2*arb.pi()).log() > 1 and arb.pi() > 3
    assert 24**12 < 64**10
    check_range(16, 12, 64*16**2)
    x = 64
    order = 8*((x-1).bit_length()+3)
    check_range(x, order, 4*x*order)


if __name__ == "__main__":
    verify()
