"""从固定的有限整数输入重算十九点壳的素数 2 单窗；只依赖标准库。"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import ch39_fixed_zero_kernel as fixed

here = Path(__file__).resolve().parent
zero_digest = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"


def zero_sum(task):
    block, rows = task
    total = 0
    for pos in range(0,len(block),12):
        k = int.from_bytes(block[pos:pos+12],"big")
        weight = fixed.zero_weight(k)
        for _,count,q in rows:
            total += count*fixed.mul_fixed(weight,fixed.carrier_cos(k,q))
    return total


def verify(workers):
    data = (here/"ch39-prime-two-zero-heights.u96be").read_bytes()
    assert len(data)==72152*12 and sha256(data).hexdigest()==zero_digest
    frequencies = (here/"ch39-prime-two-frequencies.json").read_bytes()
    assert sha256(frequencies).hexdigest() == "1ad9bb2435816cac41dd29c1d986c54929042a91a490255dbe53455bd038a420"
    rows = json.loads(frequencies)
    assert len(rows)==30 and sum(n for _,n,_ in rows)==171
    assert all(0 < d and n > 0 and 2**98 <= q <= 71*2**100//100 for d,n,q in rows)
    width = 12*256
    blocks = ((data[i:i+width],rows) for i in range(0,len(data),width))
    denominator = 171*fixed.SCALE
    numerator = sum(n*fixed.nonprime(q) for _,n,q in rows)
    with ProcessPoolExecutor(workers) as pool:
        numerator -= sum(pool.map(zero_sum,blocks))
    assert 32*denominator < numerator*10**23 < 35*denominator
    assert 16*denominator < numerator*10**23 and numerator*10**16 < denominator
    print("有限整数读数（分子、分母）", numerator, denominator)
    print("读数乘 10^27 后的向下取整",numerator*10**27//denominator)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    verify(parser.parse_args().workers)
