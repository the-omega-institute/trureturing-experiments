"""独立生成匿名输入，或在冻结解码结果后才按实际相位与完整格谱评分。"""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, acb, ctx

ROOT=Path(__file__).resolve().parent
FIRST,LAST=12189,12204
COLUMNS=("D_code","p0_code","p1_code")
shell=run_path(str(ROOT/"ch39-arc-relative-determinant.py"))


def observation(n):
    for bits in (224,320,512):
        ctx.prec=bits
        h=acb.zeta_zero(n)
        assert h.real==arb(1)/2
        angles=[h.imag*shell[k] for k in ("a","b")]
        phases={k:acb(0,z).exp() for k,z in zip((724,804),angles)}
        matrix=shell["matrix"](0,phases)
        inv=matrix.inv()
        assert matrix.det().real>0 and all(inv[i,i].real>0 for i in (0,1))
        values=(matrix.det().real.log()-shell["logdet"](0,{}),
                1/inv[0,0].real,1/inv[1,1].real)
        codes=[(v*2**26+arb(1)/2).floor().unique_fmpz() for v in values]
        if all(k is not None for k in codes):
            return tuple(map(int,codes)),angles
    raise ArithmeticError("整数取整未获证，应保留该行并披露失败")


def inputs(indices):
    writer=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
    writer.writerow(COLUMNS)
    for codes in sorted(observation(n)[0] for n in indices):
        writer.writerow(codes)


def score(file,digest):
    data=file.read_bytes()
    assert sha256(data).hexdigest()==digest
    reader=csv.DictReader(data.decode().splitlines(),delimiter="\t")
    assert tuple(reader.fieldnames)==(*COLUMNS,"decision")
    calls={}
    actual_counts=Counter()
    for row in reader:
        codes=tuple(int(row[k]) for k in COLUMNS)
        decision=row["decision"]
        assert decision in ("zero","positive","abstain")
        actual_counts[codes]+=1
        assert calls.setdefault(codes,decision)==decision
    rows=[(n,*observation(n)) for n in range(FIRST,LAST+1)]
    assert Counter(codes for _,codes,_ in rows)==actual_counts
    fiber=run_path(str(ROOT/"ch39-two-readout-fiber.py"))
    ctx.prec=320
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
           if k<=tuple(-v%13 for v in k)]
    trig=[(2*arb.pi()*v/13).sin_cos() for v in range(13)]
    counts=Counter()
    writer=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
    writer.writerow(("index",*COLUMNS,"decision","truth","score"))
    for n,codes,angles in rows:
        try:
            ground=fiber["grid"]["certify"](Fraction(1),Fraction(1),*angles,trig,modes)
            if ground is None:
                raise ArithmeticError("实际高度的希格斯基态尚未分离")
            if ground[0]=="zero":
                label="zero"
            else:
                h,f,j,_=fiber["matter"](angles)
                assert (h!=f and j.is_zero()) or (h==f and j>0)
                label="zero" if j.is_zero() else "positive"
        except (AssertionError,ArithmeticError,ValueError,RuntimeError,TypeError):
            label="unresolved"
        call=calls[codes]
        grade="abstain" if call=="abstain" else "unresolved" if label=="unresolved" else "hit" if label==call else "wrong"
        counts[grade]+=1
        writer.writerow((n,*codes,call,label,grade))
    assert sum(counts.values())==16
    print("以16行为分母",dict(counts),file=sys.stderr)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    sub=cli.add_subparsers(dest="stage",required=True)
    sub.add_parser("inputs")
    sub.add_parser("old-controls")
    stage=sub.add_parser("score")
    stage.add_argument("predictions",type=Path)
    stage.add_argument("--sha256",required=True)
    args=cli.parse_args()
    if args.stage=="inputs":
        inputs(range(FIRST,LAST+1))
    elif args.stage=="old-controls":
        inputs((12182,53255))
    else:
        score(args.predictions,args.sha256)
