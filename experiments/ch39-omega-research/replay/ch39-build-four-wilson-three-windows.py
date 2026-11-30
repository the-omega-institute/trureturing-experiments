"""生成或校验 Wilson 四环三窗定点输入，区间认证依赖 python-flint。"""
import argparse
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
PAYLOAD = ROOT / "ch39-four-wilson-three-windows.bin"
S = 2**96
integer = run_path(str(ROOT / "ch39-four-wilson-integer-receiver.py"))
single = run_path(str(ROOT / "ch39-smooth-prime-interpolation-single-band.py"))


def encoded(value, size=13, signed=True):
    n = int((value*S+arb(1)/2).floor().unique_fmpz())
    return n.to_bytes(size, "big", signed=signed)


def generate():
    ctx.prec = 224
    native = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    ctx.prec = 224
    a,b = native["a"],native["b"]
    shape = arb(integer["C2"]).sqrt()
    f, width = 4*a+2*b, b-a
    assert (f-width).exp() > 12 and (f+width).exp() < 15 and abs(f-arb(13).log()) < width
    assert single["native"]["band"]["prime"]["prime_base"](14) is None
    step = width/12
    count = int(arb(8000).zeta_nzeros().unique_fmpz())
    assert count == 7830
    data = bytearray(b"GW13INT1")
    sigma = arb(8001)
    upper = 1/sigma+1/(sigma-1)-arb.pi().log()/2+(sigma/2).digamma()/2
    for h in (0,32,64):
        value = (f/2).exp()*single["smooth_window"](h,width).real
        for j in range(32):
            r = arb(5)/2+2*j
            value -= (-r*f).exp()*((acb(h,-r)*step).sinc()**12).real
        r = arb(5)/2+64
        arch_error = (-r*(f-width)).exp()/(1-(-2*(f-width)).exp())
        tail = ((1+(1+arb(1)/8000)**2)*8000*upper*(step/2).cosh()**12
                *(f/2).exp()/(step*(8000-h))**12)
        assert arch_error < arb("1e-70") and tail < arb("3.354e-14")
        data.extend(encoded(value))
    for h in (0,32,64):
        data.extend(encoded(single["smooth_window"](h,width).real))

    previous = arb(0)
    rings = sha256()
    for start in range(1,count+1,256):
        zeros = acb.zeta_zeros(start,min(256,count+1-start))
        for zero in zeros:
            t = zero.imag
            assert zero.real == arb(1)/2 and previous < t < 8000
            previous = t
            parts = [encoded(r) for r in integer["loop_traces"](t,a,b,shape)]
            counts = [int.from_bytes(part,"big",signed=True) for part in parts]
            _, possible = integer["receiver_box"](counts)
            output = arb(int(integer["receive"](counts)))/S
            assert possible.contains((f*t).cos()) and abs(possible-output) < arb("2.882e-19")
            codes = b"".join(parts)
            rings.update(codes)
            data.extend(codes)
            for h in (0,32,64):
                weight = ((t-h)*step).sinc()**12+((t+h)*step).sinc()**12
                data.extend(encoded(weight, signed=False))
    assert rings.hexdigest() == "ef53f3700eea13dc6cfe525d25672ad8918152df10bd8e8a8c3ad3fa1dad77e9"
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="写入重建的定点输入")
    args = parser.parse_args()
    data = generate()
    if args.write:
        PAYLOAD.write_bytes(data)
    assert PAYLOAD.read_bytes() == data
    print(len(data), sha256(data).hexdigest())
