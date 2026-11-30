"""以每个高度八十位二进小数的整数表重放全壳素数二窗口，并证统一舍入界。"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
base = run_path(str(here/"ch39-all-pairs-finite-zero-window.py"))
height_limit = base["HEIGHT"]
scale = 2**80


def quantize(block):
    ctx.prec = 160
    first, count = block
    result = bytearray()
    for zero in acb.zeta_zeros(first, count):
        assert 0 < zero.imag < height_limit
        nearest = (zero.imag*scale+arb(1)/2).floor().unique_fmpz()
        assert nearest is not None and abs(zero.imag-nearest/arb(scale)) < arb(1)/(2*scale)
        result.extend(int(nearest).to_bytes(12, "big"))
    return bytes(result)


def uniform_bound():
    # 每个区间由实零点到网格中心的整段在左右各放宽一单位后的区间内。
    total, previous = arb(0), 0
    for left in range(0, height_limit, 10):
        current = base["count_zeros"](left+10)
        if left == 0:
            amplitude = arb(1)
        else:
            x = arb(left+5, 6)/384
            amplitude = arb(1).min(abs(x.sin()).upper()*384/(left-1))
        total += 2*(current-previous)*(amplitude**11/64+arb(2).log()*amplitude**12)
        previous = current
    assert previous == 72152 and total < 207
    return total/(2*scale)


def verify(workers):
    ctx.prec = 160
    rounding_error = uniform_bound()
    tail = base["tail_bound"]()
    budget = tail + rounding_error
    assert rounding_error < arb("8.54e-23") and budget < arb("1.38e-22")
    s_low, s_high = arb(7)/60, arb(19)/160
    min_small = (1-arb(4)/675).acos()
    min_target = 2*(arb(1)/17).asin()
    target = 3*base["edge_weight"](min_target, s_high)/171
    small = base["edge_weight"](min_small,s_low)/(1152*1151//2)
    assert budget < arb("1.6e-22") < target-budget
    assert target+budget < arb("1e-16") < small-budget
    model = run_path(str(here/"ch39-arc-relative-determinant.py"))
    counts = Counter(sum((x-y)**2 for x,y in zip(p,q))
                     for p,q in combinations(model["sites"],2))
    rows = [(arb(2).log()-arb(5)*model["theta"](d)/19, n) for d,n in counts.items()]
    result = sum(base["nonprime"](f)*n for f,n in rows)
    blocks = [(first,min(256,72153-first)) for first in range(1,72153,256)]
    checksum = sha256()
    last = 0
    with ProcessPoolExecutor(workers) as pool:
        for data in pool.map(quantize, blocks):
            checksum.update(data)
            for index in range(0,len(data),12):
                numerator = int.from_bytes(data[index:index+12],"big")
                assert numerator > last
                last = numerator
                t = arb(numerator)/scale
                w = 2*(t/384).sinc()**12
                result -= w*sum(n*(t*f).cos() for f,n in rows)
    reading = result/171
    assert arb("1.6e-22") < reading < arb("1e-16")
    print("每个高度的二进小数位、整表字节和 SHA-256",80,12*72152,checksum.hexdigest())
    print("任意候选壳上统一舍入界",rounding_error.str(12),"原壳整数表读数",reading.str(18))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    verify(parser.parse_args().workers)
