"""第 12182 枚的不同希格斯、费米反号对及全右手顶角的三档平方强度。"""
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
spin = run_path(str(ROOT/"ch39-eight-gauge-hits-right-spin-spectrum.py"))
fiber = spin["cells"]["fiber"]
src = spin["src"]
adj = src["adj"]


def neg(k):
    return tuple(-i%13 for i in k)


def unit_line(projector):
    i=max(range(projector.nrows()),key=lambda j:float(projector[j,j].real.mid()))
    norm=projector[i,i].real.sqrt()
    assert norm>0
    return [projector[j,i]/norm for j in range(projector.nrows())]


def tiny(z):
    return z.contains(0) and abs(z)<arb("1e-26")


def verify():
    ctx.prec=288
    truth=ROOT/"ch39-yukawa-strength-holdout16-results.tsv"
    assert sha256(truth.read_bytes()).hexdigest()=="ee89a141ba60bd45ab482a531a8e6553846f8bd73cef9038f1cd2e75ebececcf"
    with truth.open() as stream:
        row=next(v for v in csv.DictReader(stream,delimiter="\t") if v["index"]=="12182")
    lo,hi=[Fraction(row[k]) for k in ("height_lo","height_hi")]
    grid=fiber["grid"]
    real=grid["real"]
    t=real(lo).union(real(hi))
    rates=[fiber["shell"][k] for k in ("a","b")]
    modes=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4) if k<=neg(k)]
    trig=[(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    assert len(modes)==14281
    label,h,hgap,margin,_=grid["certify"](lo,hi,*rates,trig,modes)
    f,fgap,_=fiber["wilson"](real((lo+hi)/2),real((hi-lo)/2),modes,
                               fiber["geom"]["approximate_lowest"],src,8*sum(rates))
    assert h==(6,8,7,5) and f==(6,7,7,6) and label!="zero" and margin>0
    assert (h[0]*f[1]-h[1]*f[0])%13!=0
    fields=list(grid["words"](t,*rates))
    colors=[spin["color_projection"](k,fields,trig) for k in (h,neg(h))]
    assert all(tiny(z) for z in (colors[0]+colors[1]-src["eye"](2)).entries())
    vectors=[unit_line(c) for c in colors]
    fs=(f,neg(f))
    shifts=[tuple((x-y)%13 for x,y in zip(l,k)) for l in fs for k in (h,neg(h))]
    assert len(set(shifts))==4 and (0,0,0,0) not in shifts
    rows=[]
    smallest=arb(4)
    terms=src["noncommuting_terms"](t)
    for s,l in enumerate(fs):
        M=src["at_fiber"](l,terms)[0]
        eig=sorted((z.real for z in M.eig(multiple=True)),key=lambda u:float(u.mid()))
        assert 0<eig[0]<eig[1]<eig[2]<eig[3]<4
        smallest=smallest.min((eig[1]-eig[0]).lower())
        left=unit_line(spin["lowest_projector"](M))
        for b,color in enumerate(vectors):
            p=2*s+b
            row=[acb(0)]*8
            for i in (0,1):
                row[2*p+i]=sum(left[2*i+c].conjugate()*color[c] for c in (0,1))
            rows.append(row)
    vertex=acb_mat(rows)
    gram=vertex*adj(vertex)
    b=gram[0,0].real
    weights=(b,1-b,1-b,b)
    assert all(tiny(gram[i,j]-(weights[i] if i==j else 0)) for i,j in product(range(4),repeat=2))
    assert arb(".8694198619")<b<arb(".8694198620")
    for tag,a,c in (("三档",b,acb(0)),("四档",arb(1)/3,acb(0)),("含非对角相干",arb(3)/5,acb(1,1)/5),
                    ("最大单值",arb(1),acb(0))):
        rho=acb_mat([[a,c],[c.conjugate(),1-a]])
        mixer=acb_mat([[rho[i%2,j%2] if i//2==j//2 else 0 for j in range(4)] for i in range(4)])
        normal=adj(vertex)*mixer*vertex
        det=b*(1-b)*rho.det().real
        tau=a*b+(1-a)*(1-b)
        expected=[0]*4+[det**2,-det,tau*(1-tau)+2*det,-1,1]
        assert all(tiny(z-v) for z,v in zip(normal.charpoly().coeffs(),expected,strict=True))
        if tag=="四档":
            v=sorted((a*b,(1-a)*(1-b),a*(1-b),(1-a)*b),key=lambda x:float(x.mid()))
            assert all(x<y for x,y in zip(v,v[1:]))
    assert hgap>arb(".03832") and fgap>arb(".00387") and smallest>arb(".01580")
    print("实际盒、模13动量偏移",lo,hi,shifts)
    print("H、F 全局动量对间隔及两点首隙",hgap.str(12),fgap.str(12),smallest.str(12))
    print("归一最大强度及三档相对平方强度",b.str(16),*[v.str(16) for v in ((1-b)**2,b*(1-b),b*b)])


if __name__=="__main__":
    verify()
