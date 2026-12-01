"""第五批两个计数直方图的精确平方增益和第76290枚的规范窗边穿越。"""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib import import_module
import json
import re
from pathlib import Path
from unittest.mock import patch

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
FIRST, LAST, TARGET = 76153, 77152, 76290
S = 2**80
STEP = S//16
DEN = 2**20
LEFT, RIGHT = 945*1024, 946*1024
EDGE = "-0.45"


def outward(x, denom=10**12):
    return [int((x.lower()*denom).floor().unique_fmpz()), int((x.upper()*denom).ceil().unique_fmpz())]


def gain(rows=False):
    forecast = import_module("ch39-prime-square-fifth-thousand-forecast")
    verified = import_module("ch39-prime-sum-third-thousand-verification")
    old = import_module("ch39-rational-prime-grid-height-block")
    read = import_module("ch39-catalog-smooth-gauge-comparison-count")
    with patch.multiple(verified, FIRST=FIRST, LAST=LAST):
        actual, header = verified.actual_heights(False)
    assert header["height_i128be_sha256"] == "7360b11514a025125635e6c18cef7832ed15df1efb7f70b3133e23b60aaa247e"
    columns, _ = forecast.published_heights()
    report = []
    for filename, _, _ in forecast.TABLES.values():
        raw = read.manifest(filename)["grid"]
        report.append((raw["min_count"], old.unpack(raw)))
    (m, h0), (other_min, h1) = report
    assert m == other_min and len(h0) == len(h1)
    prefix = sum(v-u for u,v in zip(h0[:FIRST-m], h1[:FIRST-m]))
    groups, stream = {}, sha256()
    sums = [0,0]
    for name, codes in columns.items():
        digest = sha256(b"".join(v.to_bytes(16, "big", signed=True) for v in codes)).hexdigest()
        target = {"base": "c254e6b084345005048f4565e48d25fdb600204fe3ea84c13928585e7a611fac",
                  "square": "b8e747356ce41bb2ecd2c18ea178093aa6cd04f7ef22bd4608008128cf980163"}
        assert digest == target[name]
    for n, a, b, z in zip(range(FIRST,LAST+1), columns["base"], columns["square"], actual, strict=True):
        assert b-a == prefix*STEP
        e = z-a
        d = b-a
        improve = 2*e*d - d*d
        assert improve == e*e-(e-d)**2
        assert d == 0 or abs(improve) > abs(d)
        assert abs(e) > 1 and abs(e-d) > 1
        block = groups.setdefault(prefix, {"n":0, "old_low":0, "new_low":0, "toward":0,
            "improved":0, "worsened":0, "tied":0, "linear":0, "penalty":0, "gain":0, "uncertainty":0})
        block["n"] += 1
        block["old_low"] += e>0
        block["new_low"] += e-d>0
        block["toward"] += e*d>0
        key = "improved" if improve>0 else "worsened" if improve<0 else "tied"
        block[key] += 1
        block["linear"] += 2*e*d
        block["penalty"] += d*d
        block["gain"] += improve
        block["uncertainty"] += abs(d)
        sums[0] += e*e
        sums[1] += (e-d)**2
        line = f"{n}\t{prefix}\t{e}\t{d}\t{2*e*d}\t{d*d}\t{improve}\n"
        stream.update(line.encode("ascii"))
        if rows:
            print(line,end="")
        prefix += h1[n-m]-h0[n-m]
    totals = {k:sum(g[k] for g in groups.values()) for k in next(iter(groups.values()))}
    assert sums[0]-sums[1] == totals["gain"] == totals["linear"]-totals["penalty"]
    assert totals["improved"] + totals["worsened"] + totals["tied"] == 1000
    ctx.prec = 224
    for g in (*groups.values(),totals):
        c,delta = g["gain"],g["uncertainty"]
        g["true_sum_gain_1e12"] = outward(arb(c,delta)/S**2)
        for name in ("linear","penalty","gain","uncertainty"):
            g[name]=str(g[name])
    return {"groups":[[k,groups[k]] for k in sorted(groups)],"total":totals,
            "squared_sums_codes":[str(x) for x in sums],"rows_sha256":stream.hexdigest()}


def initialize():
    global theory, model, experiment, decade
    theory=import_module("ch39-smooth-actual-gauge-homotopy")
    prior=import_module("ch39-prime-sum-third-thousand-verification")
    prior.initialize()
    solver=import_module("ch39-decoded-catalog-gauge-first-hit-census")
    decade,model,reference=solver.NATIVE
    ctx.prec=192
    # 两个理性网格端点替换已有同伦的起点与终点，建模仅用第35枚参考塔。
    with patch.dict(theory.control, {"smooth":lambda n: arb(235405)/4}), \
         patch.dict(theory.hardy, {"bracket":lambda n: arb(941619)/16}):
        experiment=theory.Homotopy(model,reference,TARGET)
    assert experiment.drift == -arb(1)/16


def prepare():
    cells = [(i*DEN//8,(i+1)*DEN//8,"out") for i in range(7)]
    def tile(a,b,kind):
        if a==b:
            return
        # 比窗边包围更远处可用较大参数单元。
        distance = LEFT-a if kind=="out" else b-RIGHT
        if b-a <= max(distance//2,8):
            cells.append((a,b,kind))
        else:
            mid=(a+b)//2
            tile(a,mid,kind)
            tile(mid,b,kind)
    tile(7*DEN//8,LEFT,"out")
    cells.extend((i,i+16,"edge") for i in range(LEFT,RIGHT,16))
    tile(RIGHT,DEN,"in")
    return sorted(cells)


def cell(job):
    a,b,kind=job
    lo,hi=arb(a)/DEN,arb(b)/DEN
    mid=(lo+hi)/2
    tables,_=experiment.levels(lo,hi)
    central,_=experiment.levels(mid)
    center=theory.search_center(central,(arb("-.45"),arb("28.84")))
    radius=arb(".0025")
    broad=tuple(p+theory.pad(r) for p,r in zip(center,(radius,20*radius)))
    tube=theory.root_tube(tables,center,(radius,20*radius),central_tables=central)
    can_accept=tube is not None
    if can_accept:
        w,L=tube
        can_accept = w < arb("-.4") and arb("1e12").log() < L < arb("1e13").log()
    if can_accept and kind!="edge":
        can_accept = (w<arb(EDGE) if kind=="out" else w>arb(EDGE))
        if not can_accept:
            # 收紧收缩盒本身，同时保留成功的Krawczyk唯一性域。
            for scale in (".0002",".00002",".000002"):
                radius=arb(scale)
                refined=theory.root_tube(tables,center,(radius,20*radius),central_tables=central)
                if refined is not None:
                    w,L=refined
                    if (w<arb(EDGE) if kind=="out" else w>arb(EDGE)):
                        can_accept=True
                        break
    slope=None
    if can_accept and kind=="edge":
        try:
            derivative_tables,rates=experiment.levels(lo,hi,slopes=True)
            adjoint=theory.Adjoint(derivative_tables,w,L,steps=512)
            jac=adjoint.w_derivative(derivative_tables),adjoint.ell_derivative
            slope=-theory.dot(theory.inverse(jac)[0],adjoint.mass_derivative(derivative_tables,rates))
            can_accept=slope>0
        except AssertionError:
            can_accept=False
    if not can_accept:
        assert b-a>1,(job,tube,slope)
        cut=(a+b)//2
        return cell((a,cut,kind))+cell((cut,b,kind))
    # 每个原闭窗候选均须落在已证明存在唯一根的宽收缩盒里。
    excluded,contained=decade["classify"](tables,broad)
    assert excluded+contained>0
    if kind=="in":
        assert contained>0
    if kind=="edge":
        # 所有跨边单元共享一个较小内盒，落入彼此的唯一性域，拼成同一连续支。
        common=(arb("-.45")+arb(0,arb(".0001")),arb("28.8294")+arb(0,arb(".002")))
        assert all(box.contains(inner) and inner.contains(small) for box,inner,small in zip(broad,common,(w,L)))
    return [[a,b,kind,outward(w),outward(L),outward(slope) if slope is not None else None]]


def crossing(task_count):
    with ProcessPoolExecutor(max_workers=task_count,initializer=initialize) as pool:
        parts=list(pool.map(cell,prepare(),chunksize=1))
    rows=sorted(row for part in parts for row in part)
    assert rows[0][0]==0 and rows[-1][1]==DEN and all(p[1]==q[0] for p,q in zip(rows,rows[1:]))
    initialize()
    # 一端严格在左窗之外，另一端严格进入，配合中段导数正界唯一隔离。
    l,r=967894,967905
    ends=[]
    for t,sgn in ((l,-1),(r,1)):
        tables,_=experiment.levels(arb(t)/DEN)
        center=theory.search_center(tables,(arb(EDGE),arb("28.8294")))
        tube=theory.root_tube(tables,center,(arb(".0000001"),arb(".000002")))
        assert tube and sgn*(tube[0]-arb(EDGE))>0
        assert (arb(EDGE)+arb(0,arb(".0001"))).contains(tube[0])
        assert (arb("28.8294")+arb(0,arb(".002"))).contains(tube[1])
        ends.append([outward(x) for x in tube])
    near=[v for v in rows if v[2]=="edge" and v[0]<=r and v[1]>=l]
    L=arb(min(v[4][0] for v in near)).union(arb(max(v[4][1] for v in near)))/10**12
    u=arb(l).union(arb(r))/DEN
    px=experiment.smooth+u*experiment.drift
    return {"u_ticks_2pow20":[l,r],"height_1e12":outward(px),"w_edge":EDGE,"ell_1e12":outward(L),
            "GeV_1e0":outward(1000*L.exp(),1),"endpoint_w_ell_1e12":ends,
            "cover_count":dict(Counter(v[2] for v in rows)),
            "edge_slope_1e12":[min(v[5][0] for v in rows if v[5]),max(v[5][1] for v in rows if v[5])],
            "cover_sha256":sha256(json.dumps(rows,separators=(",",":")).encode()).hexdigest()}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--scope",choices=("all","gain","crossing"),default="all")
    p.add_argument("--workers",default=1,type=int)
    p.add_argument("--rows",action="store_true")
    p.add_argument("--audit",action="store_true",help="重算并与报告两份冻结的完整输出逐项比对")
    args=p.parse_args()
    assert __debug__ and args.workers>0
    if args.audit:
        assert args.scope=="all" and not args.rows
        doc=Path(__file__).with_suffix(".md").read_text()
        assert sha256(Path(__file__).read_bytes()).hexdigest() in doc
        expected=dict((tag,json.loads(s)) for tag,s in re.findall(r"^(GAIN|CROSSING) (.+)$",doc,re.MULTILINE))
        assert set(expected)=={"GAIN","CROSSING"}
        assert gain()==expected["GAIN"]
        assert crossing(args.workers)==expected["CROSSING"]
        print("1000行整数增益、分组符号和全部连续窗边覆盖与报告一致")
        return
    if args.scope!="crossing":
        print("GAIN",json.dumps(gain(args.rows),separators=(",",":")),flush=True)
    if args.scope!="gain":
        print("CROSSING",json.dumps(crossing(args.workers),separators=(",",":")),flush=True)


if __name__=="__main__":
    main()
