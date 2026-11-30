"""原规范闭窗根覆盖上，认证全部磁单线 Schur 块均可逆且净指数为零。"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import ctx

ROOT = Path(__file__).resolve().parent
area = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
# 三元组为原点格号 i,j 与边长。其余已证规范根覆盖盒各等分为四个闭盒。
WHOLE = {
    (0,0,8), (0,248,8), (0,8,8), (8,0,8), (8,8,8),
    (0,116,4), (0,136,4), (4,136,4), (4,140,4), (8,124,4), (8,136,4),
    (12,136,4), (124,0,4), (124,252,4), (0,140,4), (0,244,4), (8,252,4),
    (4,116,4), (8,120,4), (0,58,2), (0,114,2),
}


def covering():
    parents = {(i,j,w) for w, origins in area["BOXES"].items() for i,j in origins}
    assert len(parents) == 90 and len(WHOLE) == 21 and WHOLE <= parents
    boxes = sorted(WHOLE)
    for i,j,w in sorted(parents-WHOLE):
        assert w%2 == 0
        side = w//2
        boxes.extend((i+a,j+b,side) for a,b in product((0,side),repeat=2))
    assert len(boxes) == 297
    return boxes


def verify(workers=1):
    boxes = covering()
    # 除已认证的合同正定性外，原下界矩阵还预扣了这段统一谱裕量。
    spare = Fraction(1,256) - Fraction(1,10**6) - Fraction(1036+80,area["SCALE"])
    assert spare > Fraction(28,10000)
    with ctx.workprec(128):
        data = area["certificate_data"]()
        tasks = [(i,j,w,sign) for i,j,w in boxes for sign in (-1,1)]
        margins = {-1:Fraction(1), 1:Fraction(1)}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for start in range(0,len(tasks),workers):
                batch = []
                for i,j,w,sign in tasks[start:start+workers]:
                    # 球运算只在主线程组装，子线程只处理只读整数矩阵。
                    real,imag = area["lower_matrix"](data,i,j,w,sign)
                    batch.append((sign,pool.submit(area["positive_directions"],real,imag,518)))
                for sign,result in batch:
                    margins[sign] = min(margins[sign], result.result())
        assert min(margins.values()) > 0
    print("代表母盒、复算闭盒、已证整数合同数",90,len(boxes),len(tasks),flush=True)
    print("负侧与正侧合同的最小裕量", *(float(margins[sign]) for sign in (-1,1)),flush=True)
    print("真实 Schur 谱隙的统一下界",spare,float(spare),"全格净指数",0,flush=True)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    verify(parser.parse_args().workers)
