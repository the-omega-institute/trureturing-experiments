"""重新认证零点整数表与原壳三十个定点载频，核对随证书分发的输入文件。"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
zero_input = run_path(str(here/"ch39-dyadic-global-zero-table.py"))
count_expected = 72152
digest = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"


def frequency_error_bound():
    # 对每段高度的总导数给最坏上界，含最近网格点的舍入移动。
    previous = 0
    # 非素数项的一阶载频导数，用等比级数及其一阶矩估计。
    b = arb(1)/32
    c = arb(".30")-b
    ratio = (-2*c).exp()
    derivative = ((arb(".70")+b)/2).exp()/2 + (-arb(5)*c/2).exp()*(
        arb(5)/(2*(1-ratio))+2*ratio/(1-ratio)**2)
    assert derivative < 10
    bound = arb(10)
    for left in range(0,56000,100):
        count = zero_input["base"]["count_zeros"](left+100)
        amplitude = arb(1) if left<=384 else arb(384)/(left-1)
        bound += 2*(count-previous)*(left+101)*amplitude**12
        previous = count
    assert previous==count_expected and bound/2**101 < arb("1e-24")
    return bound/2**101


def verify(workers, write):
    ctx.prec = 192
    model = run_path(str(here/"ch39-arc-relative-determinant.py"))
    lengths = Counter(sum((x-y)**2 for x,y in zip(p,q))
                      for p,q in combinations(model["sites"],2))
    rows = []
    for d,n in sorted(lengths.items()):
        frequency = arb(2).log() - 5*model["theta"](d)/19
        code = (2**100*frequency+arb(1)/2).floor().unique_fmpz()
        assert code is not None and abs(frequency-arb(code)/2**100)<arb(1)/2**101
        assert arb(".30") < arb(code)/2**100 < arb(".70")
        rows.append([d,n,int(code)])
    assert len(rows)==30 and sum(n for _,n,_ in rows)==171
    filenames = ("ch39-prime-two-zero-heights.u96be", "ch39-prime-two-frequencies.json")
    blocks = [(i,min(256,count_expected+1-i)) for i in range(1,count_expected+1,256)]
    # 工作进程从本模块导入可序列化的顶层函数。
    with ProcessPoolExecutor(workers) as pool:
        data = b"".join(pool.map(build_block,blocks))
    assert len(data)==count_expected*12 and sha256(data).hexdigest()==digest
    payloads = (data,(json.dumps(rows,indent=2)+"\n").encode())
    for name, payload in zip(filenames,payloads):
        path = here/name
        if write:
            path.write_bytes(payload)
        else:
            assert path.read_bytes()==payload
    print("正零点整数数、载频数与校验和",count_expected,len(rows),digest)
    print("定点载频的全窗误差上界",frequency_error_bound().str(12))


def build_block(block):
    return zero_input["quantize"](block)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--write",action="store_true",help="生成两份整数输入")
    args = parser.parse_args()
    verify(args.workers,args.write)
