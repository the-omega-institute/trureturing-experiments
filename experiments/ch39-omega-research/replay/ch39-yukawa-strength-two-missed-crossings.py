"""回溯两处已揭盲误判，逐个认证八个全格基态换支盒及另一算子的支。"""
import csv
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT=Path(__file__).resolve().parent
src=lambda name:run_path(str(ROOT/name))
raw=acb.zeta_zero
def reference(n):
    assert n==35
    return raw(n)
with patch.object(acb,"zeta_zero",reference),patch.object(acb,"zeta_zeros",side_effect=AssertionError):
    source=src("ch39-selected-overlap-dirac-singular-gap.py")
kernel=source["kernel"]
eye,adj,kron=(source[x] for x in ("eye","adj","kron"))
grid=src("ch39-holdout64-finite-prime-dyadic-ground.py")
prior=src("ch39-higgs-prime-phase-holdout64.py")
ctx.prec=224
a,b=[source["ground"]["regge"]["native"][z] for z in ("a","b")]
sx,sy,sz=acb_mat([[0,1],[1,0]]),acb_mat([[0,-1j],[1j,0]]),acb_mat([[1,0],[0,-1]])
axis=(arb(8741547)/12563572).sqrt()
phases=[acb(0,2*arb.pi()*i/13).exp() for i in range(13)]
modes=[k for k in product(range(13),repeat=4) if k<=tuple(-v%13 for v in k)]
indices=np.array([(*k,-sum(k)%13) for k in modes])
assert len(modes)==14281
A,B,C,D=(4,1,9,11),(4,2,9,11),(4,2,8,11),(5,2,8,11)
E,F,G,I=(6,8,7,5),(6,7,7,6),(5,8,8,5),(5,7,8,6)
EVENTS={
    12177:[("11714.2593266175","F",A,B,B),("11714.3373804302","F",B,C,B),
           ("11714.3893492238","H",B,C,C),("11714.5120846591","F",C,D,C)],
    12182:[("11718.0212984049","F",E,F,E),("11718.1383401773","H",E,G,F),
           ("11718.1468782530","H",G,I,F),("11718.2730559830","F",F,I,I)]}
AT_HEIGHT={12177:((B,A),(C,D),(C,C)),12182:((I,I),(E,E),(E,F))}


def differentiated_links(t):
    def clock(rate,direction):
        s,c=(rate*t).sin_cos()
        return c*eye(2)+acb(0,s)*direction,rate*(-s*eye(2)+acb(0,c)*direction)
    u,du=clock(a,sx)
    v,dv=clock(b,axis*sx+(1-axis**2).sqrt()*sy)
    ua,va=adj(u),adj(v)
    comm=u*v*ua*va
    dc=du*v*ua*va+u*dv*ua*va+u*v*adj(du)*va+u*v*ua*adj(dv)
    return (u,v,ua,va,adj(comm)),(du,dv,adj(du),adj(dv),adj(dc))


def projected_branch(t,k,kind):
    links,derivatives=differentiated_links(t)
    ids=(*k,-sum(k)%13)
    if kind=="H":
        def symbol(words):
            m=sum((phases[i]*w for i,w in zip(ids,words)),acb_mat(2,2))
            return (m+adj(m))/2
        block,slope=symbol(links),symbol(derivatives)
        # 将最大希格斯得分取负，统一按最小值比较。
        block,slope=-block,-slope
    else:
        free,hops=kernel["transport"](None)
        def symbol(words):
            m=sum((phases[i]*hop*kron(eye(4),w) for i,hop,w in zip(ids,hops,words)),acb_mat(8,8))
            return m+adj(m)
        h,dh=free+symbol(links),symbol(derivatives)
        sign,ds=kernel["matrix_sign"](h,[dh],arb(11).sqrt(),8)
        block=2*(eye(4)+kernel["submatrix"](sign,0,0))
        slope=2*kernel["submatrix"](ds[0],0,0)
    ev=sorted((x.real for x in block.eig(multiple=True)),key=lambda z:float(z.mid()))
    assert all(x<y for x,y in zip(ev,ev[1:]))
    ident=eye(len(ev))
    p=ident
    for y in ev[1:]:
        p=p*(block-y*ident)/(ev[0]-y)
    der=(p*slope).trace()
    assert der.imag.contains(0)
    return ev[0],der.real,p


def rootbox(event):
    seed,kind,l,r,_=event
    def diff(t):
        x,dx,_=projected_branch(t,l,kind)
        y,dy,_=projected_branch(t,r,kind)
        return x-y,dx-dy
    # 先点 Newton 精化，窄盒的存在性和唯一性由两端异号及整盒导数认证。
    t=arb(seed)
    for _ in range(2):
        v,d=diff(t)
        t=(t-v/d).mid()
    scale=10**21
    p=int((scale*t).floor().unique_fmpz())
    lo,hi=arb(p-1)/scale,arb(p+2)/scale
    assert diff(lo)[0]<0<diff(hi)[0]
    # 当算符差分的区间传播较宽时，将包围细分再取导数下界。
    assert diff(lo.union(hi))[1]>0
    return p-1,p+2


def as_array(matrix):
    return np.array([[complex(z) for z in row] for row in matrix.tolist()])


def all_fibers(t,radius,higgs,fermions):
    """中心用精确的 Arb 矩阵元和可核查的双精度残差，运动按全格核隙控制。"""
    quat=list(grid["words"](t,a,b))
    w=np.array([[float(x.mid()) for x in row] for row in quat])
    assert all(abs(x-float(x.mid()))<arb("1e-13") for row in quat for x in row)
    wave=np.array([complex(z) for z in phases])
    assert all(abs(z-complex(z))<arb("1e-14") for z in phases)
    phase=wave[indices]
    score=phase.real@w[:,0]+np.linalg.norm(phase.imag@w[:,1:],axis=1)
    hset={modes.index(k) for k in higgs}
    fset={modes.index(k) for k in fermions}
    sway=float((4*(a+b)*radius).upper())+1e-10
    assert min(score[i] for i in hset)>4+sway
    assert min(score[i] for i in hset)-max(x for i,x in enumerate(score) if i not in hset)>2*sway

    free,terms=source["noncommuting_terms"](t)
    def rounded(m):
        z=as_array(m)
        assert np.max(np.abs(z))<2
        assert all(abs(m[i,j]-complex(z[i,j]))<arb("1e-13") for i in range(8) for j in range(8))
        return z
    mat=rounded(free)[None,:,:]
    for j,row in enumerate(terms):
        hop=np.array([rounded(m) for m in row])[indices[:,j]]
        mat=mat+hop+hop.conj().transpose(0,2,1)
    assert np.max(np.abs(mat))<10
    eig,q=np.linalg.eigh(mat)
    assert np.max(np.abs(q))<1.0001 and np.max(np.abs(eig))<12
    qa=q.conj().transpose(0,2,1)
    assert np.max(np.abs(qa@q-np.eye(8)))<1e-12
    assert np.max(np.abs(mat@q-q*eig[:,None,:]))<1e-12
    # 以下常数包含 8 项复点积、至多 11 个输入项及归一性误差；见回溯说明。
    delta=1e-8
    emin=np.min(abs(eig)); assert emin>.01
    dsign=delta/(emin-delta)+1e-8
    sign=(q[:,:4,:]*np.sign(eig)[:,None,:])@q[:,:4,:].conj().transpose(0,2,1)
    block=2*(np.eye(4)+sign)
    v,u=np.linalg.eigh(block)
    ua=u.conj().transpose(0,2,1)
    assert np.max(abs(u))<1.0001 and np.max(abs(v))<5
    assert np.max(abs(ua@u-np.eye(4)))<1e-12 and np.max(abs(block@u-u*v[:,None,:]))<1e-12
    motion=float((8*(a+b)*radius).upper())+1e-15
    assert motion<emin-delta
    err=2*dsign+1e-8+2*motion/(emin-delta-motion)
    gap=min(x for i,x in enumerate(v[:,0]) if i not in fset)-max(v[i,0] for i in fset)
    assert gap>2*err,(gap,err)


def positive_common(t,k):
    scalar,_,color=projected_branch(t,k,"H")
    _,_,fermi=projected_branch(t,k,"F")
    contribution=(-scalar-4)*(fermi*kron(eye(2),color)).trace()
    assert contribution.imag.contains(0) and contribution.real>0
    return contribution.real


def run():
    table=ROOT/"ch39-yukawa-strength-holdout16-results.tsv"
    assert sha256(table.read_bytes()).hexdigest()=="ee89a141ba60bd45ab482a531a8e6553846f8bd73cef9038f1cd2e75ebececcf"
    with table.open() as stream:
        truth={int(row["index"]):row for row in csv.DictReader(stream,delimiter="\t")}
    for n,events in EVENTS.items():
        smooth=prior["mid_height"](n)
        secant=prior["first_correction"](n,smooth)
        lo,hi=[grid["real"](Fraction(truth[n][k])) for k in ("height_lo","height_hi")]
        actual=lo.union(hi)
        heights=(smooth,secant,actual)
        for t,(h,f) in zip(heights,AT_HEIGHT[n]):
            all_fibers(t.mid(),t.rad(),{h},{f})
            if h==f:
                assert positive_common(t,h)>0
        roots=[]
        for event in events:
            low,high=rootbox(event)
            mid=arb(low+high)/(2*10**21)
            radius=arb(high-low)/(2*10**21)
            seed,kind,l,r,other=event
            groups=({l,r},{other}) if kind=="H" else ({other},{l,r})
            all_fibers(mid,radius,*groups)
            box=mid+arb(0,radius.upper())
            for k in groups[0]&groups[1]:
                assert positive_common(box,k)>0
            roots.append(box)
            print(n,kind,Decimal(low)/10**21,Decimal(high)/10**21,l,r,other,flush=True)
        x,y,z,w=roots
        if n==12177:
            assert smooth<x<y<z<actual<w<secant
        else:
            assert secant<x<actual<y<z<w<smooth


if __name__=="__main__":
    run()
