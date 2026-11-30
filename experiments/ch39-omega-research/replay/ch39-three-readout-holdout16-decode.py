"""只从三个量化整数认证零动量 J 的零／正；输入不含编号或高度。"""
import csv
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

from flint import arb, acb, arb_mat, ctx

ROOT=Path(__file__).resolve().parent
COLUMNS=("D_code","p0_code","p1_code")
EPS=arb(1)/2**27
DEPTH=24
NODE_LIMIT=180000
GROUP_LIMIT=12
def load(filename):
    return run_path(str(ROOT/filename))


class Decoder:
    def __init__(self):
        self.atlas=load("ch39-global-schur-two-reading-fibers.py")
        self.density=load("ch39-two-readout-zero-density.py")
        _,schur,_=self.atlas["equal"]["shell"]()
        ctx.prec=256
        self.model=load("ch39-global-12182-three-readout-zero-strength.py")
        self.functions=self.atlas["fourier"](schur,{},sites=(0,1))
        inverse=schur({}).inv()
        self.pivots=[1/inverse[i,i].real for i in (0,1)]
        self.modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
                    if k<=tuple(-v%13 for v in k)]
        self.trig=[(2*arb.pi()*i/13).sin_cos() for i in range(13)]
        assert len(self.modes)==14281

    def faces(self,codes):
        d,p0,p1=[arb(k)/2**26+arb(0,EPS) for k in codes]
        if p0.contains(0) or p1.contains(0):
            return None
        det=d.exp()
        targets=(det-1,det*(self.pivots[0]/p0-1),det*(self.pivots[1]/p1-1))
        stack=[(0,0,0)]
        groups={}
        visited=0
        while stack:
            lev,i,j=stack.pop()
            visited+=1
            if visited>NODE_LIMIT:
                return None
            r=arb(1)/2**lev
            center=[(2*u+1)*r for u in (i,j)]
            values,jac=self.atlas["evaluate"](self.functions,center)
            separate=False
            for s,target in enumerate(targets):
                error=r*(abs(jac[s,0])+abs(jac[s,1]))+self.functions[s][2]*r*r/2
                if not (values[s]+arb(0,error.upper())).overlaps(target):
                    separate=True
                    break
            if separate:
                continue
            if lev<DEPTH:
                stack.extend((lev+1,2*i+a,2*j+b) for a,b in product(range(2),repeat=2))
                continue
            key=(i>>(DEPTH-6),j>>(DEPTH-6))
            if key not in groups:
                groups[key]=[i,i,j,j]
            else:
                a,b,c,d=groups[key]
                groups[key]=[min(a,i),max(b,i),min(c,j),max(d,j)]
            if len(groups)>GROUP_LIMIT:
                return None
        result=[]
        for a,b,c,d in groups.values():
            result.append([((arb(lo)/2**(DEPTH-1)).union(arb(hi+1)/2**(DEPTH-1)))*arb.pi()
                           for lo,hi in ((a,b),(c,d))])
        return result

    def contract(self,box,codes):
        shell=self.density["shell"]
        for _ in range(3):
            center=[u.mid() for u in box]
            phase={k:acb(0,t).exp() for k,t in zip((724,804),center)}
            matrix=shell["matrix"](0,phase)
            inverse=matrix.inv()
            value=(matrix.det().real.log()-shell["logdet"](0,{}),1/inverse[0,0].real,1/inverse[1,1].real)
            difference=[arb(k)/2**26+arb(0,EPS)-v for k,v in zip(codes,value)]
            jac=self.model["jacobian"](*box)
            point=self.model["jacobian"](*center)
            displacement=arb_mat([[u-c] for u,c in zip(box,center)])
            for rows in combinations(range(3),2):
                pre=self.model["selected"](point,rows).inv()
                remainder=arb_mat([[1,0],[0,1]])-pre*self.model["selected"](jac,rows)
                shift=pre*arb_mat([[difference[i]] for i in rows])+remainder*displacement
                for i in (0,1):
                    candidate=center[i]+shift[i,0]
                    if not box[i].overlaps(candidate):
                        return None
                    box[i]=box[i].intersection(candidate)
        return box

    def classify_box(self,box):
        one=Fraction(1)
        center=[v.mid() for v in box]
        radius=max(abs(v-c).upper() for v,c in zip(box,center))
        grid=self.density["grid"]
        hi=grid["certify"](one,one,*box,self.trig,self.modes)
        if hi is None:
            return "abstain"
        label,h,_,_,_=hi
        if label=="zero":
            return "zero"
        fiber=self.density["fiber"]
        geom=fiber["geom"]
        src=geom["scan"]["source"]
        with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
            def floor(t,modes):
                f,mid=geom["approximate_lowest"](t,modes)
                _,upper=src["bracket"](src["at_fiber"](f,src["noncommuting_terms"](t)))
                return f,upper+arb("1.85")*(mid-upper)
            f,gap,g=fiber["wilson"](arb(1),radius,self.modes,floor,src,arb(16))
            assert gap>0
            if h!=f:
                return "zero"
            _,_,_,_,hgap=grid["certify"](one,one,*center,self.trig,self.modes)
            projector=self.density["projector_motion"]
            h_loss=projector(8*radius,hgap/2)
            free,terms=src["noncommuting_terms"](arb(1))
            for k in sorted({h,tuple(-v%13 for v in h)}):
                kernel=free
                for row,i in zip(terms,(*k,-sum(k)%13)):
                    hop=row[i]
                    kernel=kernel+hop+src["adj"](hop)
                local_kernel_gap=min(abs(v).lower() for v in kernel.eig(multiple=True))
                assert local_kernel_gap>16*radius
                block_loss=32*radius/(local_kernel_gap-16*radius)
                b,m,local_gap=fiber["weight"](k,arb(1),src)
                # 在中心归一最低费米线上用 Rayleigh 商：平方投影分数的移动界。
                if not (m>8*radius and b>2*projector(block_loss,local_gap)+h_loss):
                    return "abstain"
            return "positive"

    def split_certificate(self,box):
        # 证书不足时以相同规则二分两坐标；结论须覆盖原盒四个子盒。
        halves=[(v.lower().union(v.mid()),v.mid().union(v.upper())) for v in box]
        answers=set()
        for child in product(*halves):
            answers.add(self.classify_box(child))
            if len(answers)>1 or "abstain" in answers:
                return "abstain"
        return answers.pop()

    def classify(self,codes):
        boxes=self.faces(codes)
        if not boxes:
            return "abstain"
        answers=set()
        for box in boxes:
            try:
                box=self.contract(box,codes)
                if box is None:
                    continue
                try:
                    label=self.classify_box(box)
                except (AssertionError,ArithmeticError,ValueError,RuntimeError,TypeError):
                    label="abstain"
                if label=="abstain":
                    label=self.split_certificate(box)
                answers.add(label)
            except (AssertionError,ArithmeticError,ValueError,RuntimeError,TypeError):
                return "abstain"
            if len(answers)>1 or "abstain" in answers:
                return "abstain"
        return answers.pop() if answers else "abstain"


def decode(stream,out):
    # 公共辅助代码初始化使用第35、36枚作为固有旧参照；从入口禁止访问其他编号。
    original=acb.zeta_zero
    def old_reference(n):
        if n not in (35,36):
            raise RuntimeError("解码器仅可载入既有模型参照")
        return original(n)
    reader=csv.DictReader(stream,delimiter="\t")
    if tuple(reader.fieldnames or ())!=COLUMNS:
        raise ValueError("输入必须恰有三列量化整数")
    with patch.object(acb,"zeta_zero",old_reference),patch.object(acb,"zeta_zeros",side_effect=AssertionError),patch.object(arb,"zeta_nzeros",side_effect=AssertionError):
        decoder=Decoder()
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow((*COLUMNS,"decision"))
        for row in reader:
            codes=tuple(int(row[k]) for k in COLUMNS)
            writer.writerow((*codes,decoder.classify(codes)))
            out.flush()


if __name__=="__main__":
    decode(sys.stdin,sys.stdout)
