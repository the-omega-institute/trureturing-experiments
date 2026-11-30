"""为各真字符格给出有根及无根的配对方盒，控制均匀相位的误判面积。"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from itertools import chain
from pathlib import Path
from runpy import run_path

from flint import acb, arb

odd = run_path(str(Path(__file__).with_name("ch39-odd-clock-period-obstruction.py")))
square = odd["square"]
half_width = arb(1)/2048


def check_box(model, ref, phase, positive):
    tables = square["tables_for"](model,ref,phase,half_width)
    box = square["root_region"](tables) if positive else None
    _, inside = square["decade"]["classify"](tables,box)
    assert bool(inside) == positive


def small_box(task):
    p, i, j = task
    model, ref, center = odd["inputs"]()
    phase = square["angles_at"](center,2*arb.pi()*i/p,2*arb.pi()*j/p)
    check_box(model,ref,phase,False)


def half_turns():
    model, ref, actual = odd["inputs"]()
    pos = model["phases"](acb.zeta_zero(36).imag)
    check_box(model,ref,pos,True)
    for key in square["keys"]:
        change = dict(pos)
        change[key] = -change[key]
        check_box(model,ref,change,False)
    base = square["angles_at"](actual,arb("-.015"),arb("-.015"))
    check_box(model,ref,base,False)
    check_box(model,ref,{k:-v for k,v in base.items()},True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    assert half_width < arb(".008") and half_width + arb.pi()/74 < arb.pi()/64
    half_turns()
    tasks = []
    for p in odd["small_primes"]:
        k = (p+2)//4
        tasks.extend((p,i,j) for i,j in chain(((k,j) for j in range(p)),((0,k),)))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(small_box,tasks))
    print("小奇素数阶的无根方盒",len(tasks),"公共半宽",half_width.str(12),
          "归一相位面积下界",(half_width/arb.pi())**2,flush=True)
