"""所有闭窗规范根上，双侧 Schur 谱隙给出的单位荷净零质量带。"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
zero = run_path(str(ROOT / "ch39-unit-gauge-root-index-range-zero.py"))
area = zero["area"]
np, ctx = area["np"], area["ctx"]
# 为使真实 Schur 谱留出 1/32 的附加余量，单独四分的母盒。
REFINE = {
    (4,140,4), (8,136,4), (12,136,4), (116,240,2), (118,240,2),
    (120,240,2), (124,0,4), (124,252,4), (0,140,4), (6,192,2),
    (6,194,2), (4,116,4), (6,196,2), (6,198,2),
}


def covering():
    parents = set(zero["covering"]())
    assert len(parents) == 297 and len(REFINE) == 14 and REFINE <= parents
    boxes = sorted(parents-REFINE)
    for i,j,w in sorted(REFINE):
        assert w%2 == 0
        half = w//2
        boxes.extend((i+a,j+b,half) for a,b in product((0,half),repeat=2))
    assert len(boxes) == 339
    return boxes


def verify(workers=1):
    boxes = covering()
    scale = area["SCALE"]
    reserve = F(1,32) + F(1,256) - F(1116,scale) - F(1,10**6)
    step = F(17,12500)
    # 质量漂移三个上界来自同一自由 Fourier 压缩的有理范围。
    z,t2,c = map(F,("16.806109","56.637006","91.202307"))
    assert step*c < 1 and 7*step < 1
    movement = step*z + t2*step**2*c/(1-step*c)
    assert movement < reserve
    with ctx.workprec(128):
        data = area["certificate_data"]()
        tasks = [(i,j,w,sign) for i,j,w in boxes for sign in (-1,1)]
        margins = {-1:F(1), 1:F(1)}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for start in range(0,len(tasks),workers):
                batch = []
                for i,j,w,sign in tasks[start:start+workers]:
                    real,imag = area["lower_matrix"](data,i,j,w,sign)
                    real[np.diag_indices_from(real)] -= scale//32
                    batch.append((sign,pool.submit(area["positive_directions"],real,imag,518)))
                for sign,result in batch:
                    margins[sign] = min(margins[sign],result.result())
    assert min(margins.values()) > 0
    print("代表闭盒、整数合同数、负侧与正侧的最小合同行和余量",
          len(boxes),len(tasks),*(float(margins[k]) for k in (-1,1)),flush=True)
    print("中心 Schur 谱隙下界、最大质量漂移、净零质量闭区间",float(reserve),float(movement),
          (F(139,40)-step,F(139,40)+step),flush=True)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    verify(parser.parse_args().workers)
