"""每枚真实零点等权，逐个有限前缀核查三角与四边面作用的色制备。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

root = Path(__file__).resolve().parent
face = run_path(str(root/"ch39-clock-face-color-threshold.py"))
cutoff = run_path(str(root/"ch39-actual-clock-face-cutoff.py"))


def verify():
    ctx.prec = 160
    rows, vertices = face["mixed"]["sharp"]["admissible_vertices"]()
    oriented = rows+[tuple(-k for k in r) for r in rows]
    # 每次只计算84个频率；几何系数与颜色谱型都在读取高度之前确定。
    vectors = cutoff["frequency_vectors"]()
    index = {v: i for i, v in enumerate(vectors)}
    def position(i, j):
        if (i,j) >= (0,0):
            return index[i,j], 1
        return index[-i,-j], -1
    maps = []
    for length in (3,4):
        coeff = face["fourier_means"](length)
        terms = []
        for (i,j), block in coeff.items():
            if i or j:
                for k in range(1,12):
                    n, sign = position(k*i,k*j)
                    terms.append((k,n,block[k].real,-sign*block[k].imag))
        const = [c.real for c in coeff[0,0]]
        const[0] = arb(1)
        maps.append((const,terms))
    success = [[], []]
    accum = [arb(0)]*168
    for count, coord in enumerate(cutoff["coordinates"](1500), 1):
        accum = [x+y for x,y in zip(accum,coord)]
        for length_id,(initial,terms) in enumerate(maps):
            c = [v*count for v in initial]
            for k,i,a,b in terms:
                c[k] += a*accum[i]+b*accum[i+84]
            scores = face["scores"](c, oriented)
            assert all(not a.overlaps(b) for a,b in zip(scores,scores[8:]))
            signed = [i if a>b else i+8 for i,(a,b) in enumerate(zip(scores,scores[8:]))]
            vals = [sum(arb(p)*scores[i] for p,i in zip(v,signed)) for v in vertices]
            orientation_matches = all(i == (j+8 if j==3 else j)
                                      for j,(p,i) in enumerate(zip(vertices[3],signed)) if p)
            matches = orientation_matches and all(vals[3] > v for v in vals[:3])
            if orientation_matches and not matches:
                assert any(v > vals[3] for v in vals[:3]), (count, length_id)
            success[length_id].append(matches)
        if count in (14,275):
            residual = max(abs(v) for v in accum)/count
            assert residual > arb(".01")
            print("等权零点数与真实钟谐波最大实坐标残差", count, residual.str(12))
    for length, values in zip((3,4), success):
        first = values.index(True)+1
        last_failure = max(i for i, state in enumerate(values,1) if not state)
        assert (first,last_failure) == {3:(14,155),4:(13,146)}[length]
        print("环长、首次命中、至1500范围内最后失配", length, first, last_failure)
    both = [x and y for x,y in zip(*success)]
    assert both.index(True)+1 == 14 and all(both[155:])


if __name__ == "__main__":
    verify()
