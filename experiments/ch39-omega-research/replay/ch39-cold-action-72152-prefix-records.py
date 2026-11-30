"""在原十三格上穷举认证高度表的全部前缀，检验零温背景名次。"""
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb,ctx

root = Path(__file__).resolve().parent
fixed = run_path(str(root/"ch39-gauge-higgs-zero-temperature-7830.py"))
prefix = 7830
cut = arb(394)/10**6


def heights():
    data = (root/"ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(data).hexdigest()=="73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
    codes = [int.from_bytes(data[i:i+12],"big") for i in range(0,len(data),12)]
    assert len(data)==12*72152 and all(x<y for x,y in zip(codes,codes[1:]))
    values = [(arb(x)/2**80+arb(0,arb(1)/2**81)) for x in codes]
    assert values[prefix-1]<8000<values[prefix] and values[-1]<56000
    assert arb(56000).zeta_nzeros().unique_fmpz()==len(values)
    print("高度表末项的编号、整数、严格包围",len(values),codes[-1],values[-1].str(23))
    return values


def eigenpeak(t,trig,momenta):
    words,_ = fixed["spectrum"]["links"](t)
    table = [[(a*c,*(i*s for i in v)) for s,c in trig] for a,v in words]
    scores = []
    for k,idx in momenta:
        sc,x,y,z = map(sum,zip(*(u[j] for u,j in zip(table,idx))))
        radius = (x*x+y*y+z*z).nonnegative_part().sqrt()
        scores.append((k,sc+radius,radius))
    k,top,rad = max(scores,key=lambda e:float(e[1].mid()))
    other = max(s.upper() for kk,s,_ in scores if kk!=k)
    assert top>4 and top>other
    assert k==(0,0,0,0) or rad>0
    return top,k


def ranked(entries):
    ordered = sorted(entries,key=lambda e:float(e[1].mid()))
    assert all(a[1]<b[1] for a,b in zip(ordered,ordered[1:]))
    return ordered


def report(name,entries,temp_end):
    prior = ranked([v for v in entries if v[0]<=prefix])[:2]
    assert len(prior)==2 and prior[1][1]<cut
    print(name,"原截断",[(r[0],r[1].str(15),r[2]) for r in prior])
    least_gap = (prior[1][1]-prior[0][1]).lower()
    records = []
    for value in entries:
        n,energy,_ = value
        if n<=prefix:
            continue
        if energy<prior[1][1]:
            new = ranked([*prior,value])[:2]
            transition = new[0][0]!=prior[0][0]
            records.append((n,new[0][0],new[1][0],transition))
            print(name,"首名或次名改变",n,[(r[0],r[1].str(15),r[2]) for r in new],
                  "间隔",(new[1][1]-new[0][1]).str(14))
            least_gap = min(least_gap,(new[1][1]-new[0][1]).lower())
            prior = new
        else:
            assert prior[1][1]<energy
    entropy = temp_end*(4+2*(11/(arb.pi()*temp_end)).log())+6*temp_end**2/121
    assert least_gap>entropy
    print(name,"所有前缀共同的最小零温间隔与正温范围",least_gap.str(16),temp_end.str(7))
    return records


def verify():
    ctx.prec=192
    heights_table = heights()
    a,b=[fixed["native"]["shell"][key] for key in ("a","b")]
    step=2*arb.pi()/13
    trig=[(step*i).sin_cos() for i in range(13)]
    momenta=[(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k<=tuple(-j%13 for j in k)]
    assert len(momenta)==14281
    static,free = [],[]
    for n,t in enumerate(heights_table,1):
        g,floor = fixed["gauge_and_cap"](t,trig[:7])
        if not floor>cut:
            top,k=eigenpeak(t,trig,momenta)
            static.append((n,g+1-(top-4)**2,k))
        phases = a*t,b*t
        ia,ib=[(p/step+arb(1)/2).floor().unique_fmpz() for p in phases]
        assert ia is not None and ib is not None
        da,db=phases[0]-step*ia,phases[1]-step*ib
        assert abs(da)<step/2 and abs(db)<step/2
        assert not any(p.sin().contains(0) for p in phases)
        top=1+2*(da.cos()+db.cos())
        assert top>4
        energy=1-(top-4)**2
        if not energy>cut:
            k=(int(ia)%13,int(ib)%13,-int(ia)%13,-int(ib)%13)
            free.append((n,energy,k))
    print("固定轴全谱复核数、可交换下方候选数",len(static),len(free))
    first=report("固定轴",static,arb("0.0000008"))
    second=report("可交换轴",free,arb("0.000000005"))
    assert len(static)==15 and len(free)==191
    assert [(n,a,b) for n,a,b,_ in first]==[(12433,6342,12433),(24362,24362,6342),(60119,60119,24362)]
    assert [(n,a,b) for n,a,b,_ in second]==[(8490,8490,7529),(13786,13786,8490),
            (14634,13786,14634),(31142,31142,13786),(37964,31142,37964)]
    print("固定轴新首名",[(n,r) for n,r,_,changed in first if changed])
    print("可交换轴新首名",[(n,r) for n,r,_,changed in second if changed])


if __name__=="__main__":
    verify()
